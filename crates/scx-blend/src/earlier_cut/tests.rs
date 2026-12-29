// Written for solidcorex. Apache-2.0.
//! What a later pass is told of the edges the passes before it cut short, and what that costs.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_brep::{Document, Origins, Split};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::blend::Section;

use super::*;
use crate::insert::{blend_after, blend_once};
use crate::plan::Earlier;
use crate::{BlendOptions, Chamfer, Size};

fn ask(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-9
}

/// The edge of `b` whose two ends pass `on`.
fn edge(b: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let ends = |e: scx_brep::Edge<'_>| on(e.start().point()) && on(e.end().point());
    b.edges().find(|e| ends(*e)).unwrap().id()
}

/// A block of 20 and its least corner.
fn block() -> (Brep, Point3) {
    let doc = Document::default();
    let side = [Length::from_mm(20.0); 3];
    let made = scx_testkit::bodies::made::block(&Frame::WORLD, side, &doc).unwrap();
    let points = made.body.vertices().map(scx_brep::Vertex::point);
    let low = points.fold(Point3::ORIGIN, |a, b| {
        Point3::new(a.x.min(b.x), a.y.min(b.y), a.z.min(b.z))
    });
    (made.body, low)
}

fn rounded(b: &Brep, edge: EdgeId, r: f64) -> Blended {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    crate::blend(b, &[ask(&[edge], r)], &mut cx).unwrap()
}

/// The block with an upright rounded 2.5001, then with one top edge beside it rounded 2.5, and the other
/// top edge beside it, which starts at the stub of the lid's arc.
struct Stub {
    start: Brep,
    one: Blended,
    second: EdgeId,
    low: Point3,
}

fn stub() -> Stub {
    let (block, low) = block();
    let top = low.z + 20.0;
    let up = edge(&block, |p| near(p.x, low.x) && near(p.y, low.y));
    let start = rounded(&block, up, 2.5001).done.body;
    let first = edge(&start, |p| near(p.x, low.x) && near(p.z, top));
    let second = edge(&start, |p| near(p.y, low.y) && near(p.z, top));
    let one = rounded(&start, first, 2.5);
    Stub {
        start,
        one,
        second,
        low,
    }
}

/// `walk` at every grant under its cost, at it, and stopped. Its cost.
fn paid_for<T>(what: &str, walk: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>) -> u64 {
    let mut all = Budget::unlimited();
    walk(&mut all, &Stop::new()).unwrap();
    let cost = all.used();
    let halted = |mut budget: Budget, stop: &Stop| walk(&mut budget, stop).err().map(|e| e.kind());
    for grant in (0..cost).step_by((cost as usize / 200).max(1)) {
        let kind = halted(Budget::new(grant), &Stop::new());
        assert_eq!(
            kind,
            Some(ErrorKind::Exhausted),
            "{what}: {grant} of {cost}"
        );
    }
    let last = halted(Budget::new(cost - 1), &Stop::new());
    assert_eq!(last, Some(ErrorKind::Exhausted), "{what}");
    assert_eq!(halted(Budget::new(cost), &Stop::new()), None, "{what}");
    let stop = Stop::new();
    stop.set();
    let kind = halted(Budget::unlimited(), &stop);
    assert_eq!(kind, Some(ErrorKind::Cancelled), "{what}");
    cost
}

/// At the second top edge's end the arc of the lid is 1e-4 long, and is told by the chord it had,
/// `2.5001 sqrt(2)`. The second pass's own cuts add to those of the passes before the first.
#[test]
fn a_stub_of_an_arc_is_told_by_the_chord_it_had() {
    let s = stub();
    let asks = [ask(&[s.second], 2.5)];
    let walk = |known: &CutEdges, budget: &mut Budget, stop: &Stop| {
        within(
            &s.start,
            &s.one.done.changes,
            &s.one.done.body,
            &asks,
            known,
            budget,
            stop,
        )
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let cut = walk(CutEdges::none(), &mut budget, &stop).unwrap().0;
    let cut = Vec::from_iter(cut.unwrap().iter().map(|(&at, &reach)| (at, reach)));
    let &[((arc, from), reach)] = cut.as_slice() else {
        panic!("one edge: {cut:?}")
    };
    assert!((reach - 2.5001 * 2.0_f64.sqrt()).abs() < 1e-9, "{reach}");
    let left = s.one.done.body.edge(arc).unwrap();
    let length = (left.start().point() - left.end().point()).length();
    assert!((length - 1e-4).abs() < 1e-8, "{length}");
    let (low, top) = (s.low, s.low.z + 20.0);
    let foot = Point3::new(low.x + 2.5001, low.y, top);
    assert!(s.one.done.body.vertex(from).unwrap().point().distance(foot) < 1e-9);
    // the same arc, known to have been longer still before
    let was = edge(&s.start, |p| {
        near(p.z, top) && near((p.x - low.x) + (p.y - low.y), 2.5001)
    });
    let known = CutEdges::of(Reaches::from([((was, from), 7.0)]));
    let cut = walk(&known, &mut budget, &stop).unwrap();
    assert_eq!(cut, CutEdges::of(Reaches::from([((arc, from), 7.0)])));
    paid_for("the walk", |b, s| walk(CutEdges::none(), b, s));
}

/// However many edges are asked after, the pieces are read once, a piece at a time.
#[test]
fn the_pieces_are_read_once() {
    const N: u32 = 1000;
    let id = EdgeId::from_raw;
    let split = |from: u32, pieces: core::ops::Range<u32>| Split {
        from: id(from),
        pieces: pieces.map(id).collect(),
    };
    let mut many = Changes::default();
    many.edges.split = (0..N).map(|k| split(k, N + 2 * k..N + 2 * k + 2)).collect();
    let mut long = Changes::default();
    long.edges.split = vec![split(0, 0..3 * N)];
    for (what, changes, read) in [
        ("many splits", &many, u64::from(3 * N)),
        ("a long split", &long, u64::from(3 * N) + 1),
    ] {
        let last = id(3 * N - 1);
        let cost = paid_for(what, |b, s| {
            let mut split = None;
            // the last piece, then as many edges that are no piece
            let found = made_of(changes, last, &mut split, b, s)?;
            assert_eq!(found, changes.edges.split.last().map(|s| s.from));
            for miss in 3 * N..6 * N {
                assert_eq!(made_of(changes, id(miss), &mut split, b, s)?, None);
            }
            Ok(())
        });
        assert_eq!(cost, read, "{what}");
    }
    // an edge made again from one
    let mut again = Changes::default();
    again.edges.created = vec![(id(9), Origins::new(vec![Origin::Edge(id(4))]))];
    let mut budget = Budget::unlimited();
    let found = made_of(&again, id(9), &mut None, &mut budget, &Stop::new()).unwrap();
    assert_eq!(found, Some(id(4)));
}

/// The table on a body whose edges were split: a step for each piece and one for each edge in it.
#[test]
fn the_table_goes_onto_the_pieces_in_one_pass() {
    const N: u32 = 1000;
    let (id, v) = (EdgeId::from_raw, VertexId::from_raw);
    let table = CutEdges::of((0..N).map(|k| ((id(k), v(k)), f64::from(k))).collect());
    // half the edges are in pieces, and as many that are not in the table
    let pieces: PieceAt = (N / 2..3 * N / 2)
        .map(|k| ((id(k), v(k)), id(k + 5 * N)))
        .collect();
    let cost = paid_for("the table", |b, s| table.on_pieces(&pieces, b, s));
    assert_eq!(cost, u64::from(N));
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let on = table.on_pieces(&pieces, &mut budget, &stop).unwrap();
    assert_eq!(on.reach(id(3), v(3)), Some(3.0));
    assert_eq!(on.reach(id(700), v(700)), None);
    assert_eq!(on.reach(id(700 + 5 * N), v(700)), Some(700.0));

    let (block, _) = block();
    let e = block.edges().next().unwrap();
    let mut back: BTreeMap<EdgeId, EdgeId> = (0..N).map(|k| (id(k + 100), id(3))).collect();
    back.insert(e.id(), id(4));
    let cost = paid_for("the pieces", |b, s| pieces_at(&block, &back, b, s));
    assert_eq!(cost, u64::from(N) + 1);
    let at = pieces_at(&block, &back, &mut budget, &stop).unwrap();
    let ends = e.ends().map(|x| ((id(4), x), e.id()));
    assert_eq!(at, PieceAt::from(ends));
}

/// Every run of a plan holds the plan's own table, not a copy.
#[test]
fn the_runs_share_one_table() {
    let (block, _) = block();
    let known = CutEdges::of(Reaches::from([(
        (EdgeId::from_raw(900), VertexId::from_raw(900)),
        1.0,
    )]));
    let asks: Vec<BlendAsk> = block.edges().map(|e| ask(&[e.id()], 1.0)).collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let plan = crate::insert::checked_plan(
        &block,
        &asks,
        &BlendOptions::default(),
        Earlier::default().cutting(&known),
        doc.resolution().approx(),
        &cx,
        &mut Budget::unlimited(),
    )
    .unwrap();
    let mut runs = 0;
    for run in (plan.chains().iter()).flat_map(|c| c.trace().unwrap().runs()) {
        assert!(Arc::ptr_eq(
            known.0.as_ref().unwrap(),
            run.cut().0.as_ref().unwrap()
        ));
        runs += 1;
    }
    assert_eq!(runs, 12);
}

/// `run` with `grant` to spend: what it answers, and what a meter round it reads.
fn metered<T>(
    grant: u64,
    run: impl FnOnce(&mut Cx<'_>) -> Result<T, InsertError>,
) -> (Result<T, InsertError>, u64) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut budget = Budget::new(grant);
    let made = cx.metered(&mut budget, run);
    (made, budget.used())
}

fn kind<T>(made: &Result<T, InsertError>) -> Option<ErrorKind> {
    made.as_ref().err().map(InsertError::kind)
}

/// The least grant of `0..=enough` that `run` finishes on.
fn least(enough: u64, run: impl Fn(u64) -> bool) -> u64 {
    let (mut low, mut high) = (0, enough);
    while low < high {
        let middle = low + (high - low) / 2;
        if run(middle) {
            high = middle;
        } else {
            low = middle + 1;
        }
    }
    low
}

/// The walk and its pass draw on one allowance: a grant that ends in the walk never starts the pass, one
/// that is short of the two ends the pass, and a refusal of the pass has cost both.
#[test]
fn the_walk_and_the_pass_draw_on_one_allowance() {
    let s = stub();
    let run = |r: f64, grant: u64| {
        let asks = [ask(&[s.second], r)];
        let mut started = false;
        let (body, none) = (&s.start, CutEdges::none());
        let (made, used) = metered(grant, |cx| {
            told(
                body,
                &s.one.done.changes,
                &s.one.done.body,
                &asks,
                none,
                cx,
                |cut, cx| {
                    started = true;
                    assert!(!cut.is_empty());
                    let earlier = Earlier::default().cutting(cut);
                    blend_after(
                        &s.one.done.body,
                        &asks,
                        &BlendOptions::default(),
                        earlier,
                        cx,
                    )
                },
            )
        });
        (made, used, started)
    };
    let asks = [ask(&[s.second], 2.5)];
    let walk = paid_for("the walk", |b, stop| {
        let (at, none) = (&s.one.done.body, CutEdges::none());
        within(&s.start, &s.one.done.changes, at, &asks, none, b, stop)
    });
    let (made, cost, _) = run(2.5, u64::MAX);
    assert_eq!(made.unwrap().done.report.work, cost);
    assert!(cost > walk);
    for grant in 0..walk {
        let (made, _, started) = run(2.5, grant);
        assert_eq!(
            (kind(&made), started),
            (Some(ErrorKind::Exhausted), false),
            "{grant} of {walk}"
        );
    }
    // what the pass needs by itself, told the same
    let cut = {
        let (at, none) = (&s.one.done.body, CutEdges::none());
        let (mut all, stop) = (Budget::unlimited(), Stop::new());
        within(
            &s.start,
            &s.one.done.changes,
            at,
            &asks,
            none,
            &mut all,
            &stop,
        )
        .unwrap()
    };
    let pass = least(cost, |grant| {
        let (made, _) = metered(grant, |cx| {
            let earlier = Earlier::default().cutting(&cut);
            let options = BlendOptions::default();
            blend_after(&s.one.done.body, &asks, &options, earlier, cx)
        });
        made.is_ok()
    });
    assert!(pass > walk);
    for grant in [walk, walk + 1, pass, walk + pass - 1] {
        let (made, _, started) = run(2.5, grant);
        assert_eq!(
            (kind(&made), started),
            (Some(ErrorKind::Exhausted), true),
            "{grant} of {walk} and {pass}"
        );
    }
    assert!(run(2.5, walk + pass).0.is_ok());

    // a round too large for the part
    let (made, cost, started) = run(30.0, u64::MAX);
    assert_eq!((kind(&made), started), (Some(ErrorKind::Refused), true));
    let (_, alone) = metered(u64::MAX, |cx| {
        let asks = [ask(&[s.second], 30.0)];
        let earlier = Earlier::default().cutting(&cut);
        let options = BlendOptions::default();
        blend_after(&s.one.done.body, &asks, &options, earlier, cx)
    });
    assert_eq!(cost, walk + alone);
}

/// The same through the passes of a corner of rounds and a chamfer: the chamfers first, then the rounds
/// as a request of their own, one of them beside a stub (`tests/arc_stub.rs` has the body's volume).
#[test]
fn the_passes_of_a_corner_draw_on_one_allowance() {
    let (block, low) = block();
    let top = low.z + 20.0;
    let up = edge(&block, |p| near(p.x, low.x) && near(p.y, low.y));
    let part = rounded(&block, up, 2.0001).done.body;
    let far = |at: f64, low: f64| near(at, low + 20.0);
    let chamfered = [
        edge(&part, |p| near(p.z, top) && near(p.y, low.y)),
        edge(&part, |p| near(p.z, top) && far(p.x, low.x)),
        edge(&part, |p| near(p.z, top) && far(p.y, low.y)),
    ];
    let chamfers = BlendAsk {
        edges: chamfered.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(2.0))),
        section: Section::Chord,
    };
    let along = edge(&part, |p| near(p.z, top) && near(p.x, low.x));
    let upright = edge(&part, |p| near(p.x, low.x) && far(p.y, low.y));
    let asks = [chamfers, ask(&[along], 1.5), ask(&[upright], 1.0)];
    let run = |grant| {
        metered(grant, |cx| {
            blend_once(&part, &asks, &BlendOptions::default(), cx)
        })
    };
    // the rounds' bands cross too, so they are tried together before they go in turns, which the
    // meter reads and the report leaves out
    let (made, cost) = run(u64::MAX);
    assert!(made.unwrap().done.report.work <= cost);
    let enough = least(cost, |grant| run(grant).0.is_ok());
    for grant in (0..enough)
        .step_by((enough as usize / 40).max(1))
        .chain([enough - 1])
    {
        let (made, _) = run(grant);
        assert_eq!(
            kind(&made),
            Some(ErrorKind::Exhausted),
            "{grant} of {enough}"
        );
    }
    assert!(run(enough).0.is_ok());
}
