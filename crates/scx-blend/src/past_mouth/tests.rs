// Written for solidcorex. Apache-2.0.
//! The work and the stop of a blend past an open end, and what its warnings are said of.

#![allow(clippy::unwrap_used, clippy::panic)] // test

use std::sync::{Mutex, PoisonError};

use scx_brep::Document;
use scx_brep::op::{MarginFold, NoTrace, Scratch, Settings};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

use super::*;

/// Where a stop is set.
#[derive(Clone, Copy, PartialEq, Eq)]
enum At {
    /// After so many payments of this module's.
    Payment(u64),
    /// As a later mouth's history is about to be joined to those before.
    Composing,
}

/// The stops (by address) to be set, and where.
static STOPS: Mutex<Vec<(usize, At)>> = Mutex::new(Vec::new());

fn reached(stop: &Stop, mut there: impl FnMut(&mut At) -> bool) {
    let mut all = STOPS.lock().unwrap_or_else(PoisonError::into_inner);
    let key = core::ptr::from_ref(stop).addr();
    if all.iter_mut().any(|(k, at)| *k == key && there(at)) {
        stop.set();
    }
}

/// A payment is made.
pub(super) fn paid(stop: &Stop) {
    reached(stop, |at| match at {
        At::Payment(0) => true,
        At::Payment(n) => {
            *n -= 1;
            false
        }
        At::Composing => false,
    });
}

/// Two histories are about to be joined.
pub(super) fn composes(stop: &Stop) {
    reached(stop, |at| *at == At::Composing);
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Half a pipe of the radii 12 and 17 bent about the y axis by 40, both its ends in z = 0, and the inner rims
/// of the two.
fn bent_pipe() -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let y = Vec3::new(0.0, 1.0, 0.0);
    let start = Vec3::new(fmath::cos(0.6131), 0.0, fmath::sin(0.6131));
    let about = Frame::new(Point3::new(0.0, 0.0, 0.0), y, start).unwrap();
    let mut ring = |r| {
        scx_make::torus(&about, mm(40.0), mm(r), &mut cx)
            .unwrap()
            .body
    };
    let (whole, bore) = (ring(17.0), ring(12.0));
    let tube = boolean(&whole, &bore, BooleanOp::Subtract, &mut cx).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let at = Point3::new(-100.0, -100.0, -100.0);
    let low = Frame::new(at, up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let below = made::block(&low, [mm(200.0), mm(200.0), mm(100.0)], &doc).unwrap();
    let half = boolean(&tube.body, &below.body, BooleanOp::Intersect, &mut cx).unwrap();
    let body = half.body;
    let mut rims = Vec::new();
    for e in body.edges() {
        let Some(p) = crate::past_opening::edge_middle(&body, e.id()) else {
            continue;
        };
        let off = fmath::hypot(p.x.abs() - 40.0, p.y);
        if p.z.abs() < 1e-6 && (off - 12.0).abs() < 1e-6 {
            rims.push(e.id());
        }
    }
    assert!(rims.len() >= 2, "{rims:?}");
    (body, rims)
}

/// The inner rims of both ends chamfered by 6 on `grant` units under `stop`: what came of it, and what the
/// scratch was told the call spent.
fn chamfered(grant: u64, proofs: Proofs, stop: &Stop) -> (Result<u64, InsertError>, u64) {
    let (made, spent, _) = chamfered_by(6.0, grant, proofs, stop);
    (made, spent)
}

/// The same by `d`, and what the scratch holds as in no report.
fn chamfered_by(
    d: f64,
    grant: u64,
    proofs: Proofs,
    stop: &Stop,
) -> (Result<u64, InsertError>, u64, u64) {
    let (body, edges) = bent_pipe();
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let settings = Settings::new().with_proofs(proofs).with_budget(grant);
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let made = crate::blend(&body, &[ask], &mut cx);
    let (spent, lost) = (cx.scratch.charged(), cx.scratch.unreported());
    (made.map(|b| b.done.report.work), spent, lost)
}

/// Every Boolean on the block and on the part is the caller's work: eight of them, over 300,000 units, for
/// which a grant of 110,000 was enough as long as each had the whole of it.
#[test]
fn all_the_work_past_a_mouth_is_the_callers() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (made, spent) = chamfered(u64::MAX, proofs, &Stop::new());
        let work = made.unwrap();
        assert!(work > 300_000, "{proofs:?}: {work}");
        assert_eq!(work, spent, "{proofs:?}");
        chamfered(work, proofs, &Stop::new()).0.unwrap();
        // no more is held back as in no report than by a chamfer that fits the end
        let lost = |d| chamfered_by(d, u64::MAX, proofs, &Stop::new()).2;
        assert_eq!(lost(6.0), lost(4.0), "{proofs:?}");
        // in the first mouth, between the two, in the second, and at the last unit
        for grant in [18_979, 110_000, work / 2, work / 2 + 5_000, work - 1] {
            let (made, spent) = chamfered(grant, proofs, &Stop::new());
            let e = made.unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{proofs:?} {grant}: {e:?}");
            // a Boolean ends as soon as a part of it asks for more than its share, some units short
            assert!(spent > grant - grant / 20, "{proofs:?}: {spent} of {grant}");
        }
    }
}

/// A stop comes out as one wherever it is set: at the first step, on the way, and as the second mouth's
/// history is joined to the first's.
#[test]
fn a_stop_past_a_mouth_is_a_stop() {
    let full = chamfered(u64::MAX, Proofs::Sample, &Stop::new()).0.unwrap();
    for at in [
        At::Payment(0),
        At::Payment(40),
        At::Payment(400),
        At::Composing,
    ] {
        let stop = Stop::new();
        let key = core::ptr::from_ref(&stop).addr();
        STOPS.lock().unwrap().push((key, at));
        let (made, spent) = chamfered(u64::MAX, Proofs::Sample, &stop);
        STOPS.lock().unwrap().retain(|(k, _)| *k != key);
        assert_eq!(made.unwrap_err().kind(), ErrorKind::Cancelled);
        assert!(spent < full, "{spent} of {full}");
    }
}

/// What the blend on the block warns of is said of the part: a pick, a vertex and a wall by the part's own
/// names, a face of the blend by its pieces, and nothing the part has not.
#[test]
fn a_warning_on_the_block_is_said_of_the_part() {
    let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX));
    let (edge, face) = (EdgeId::from_raw, FaceId::from_raw);
    let vertex = VertexId::from_raw;
    let names = BTreeMap::from([
        (Entity::Edge(edge(3)), Some(Entity::Edge(edge(30)))),
        (Entity::Face(face(4)), Some(Entity::Face(face(40)))),
        (Entity::Vertex(vertex(5)), Some(Entity::Vertex(vertex(50)))),
        (Entity::Face(face(10)), None),
    ]);
    let mut region = Went::default();
    let pieces = BTreeSet::from([Entity::Face(face(8)), Entity::Face(face(9))]);
    region.to.insert((TOOL, Entity::Face(face(7))), pieces);
    let mut ask = |w| told(w, &names, &region, &mut budget, &stop).unwrap();

    let ran = |end| WarningKind::BlendRanPastEnd { end, by: None };
    let said = ask(Warning {
        entity: Entity::Edge(edge(3)),
        kind: ran(vertex(5)),
    });
    let said = said.unwrap();
    assert!(matches!(
        said[..],
        [Said { about: About::Part(Entity::Edge(e)), kind: WarningKind::BlendRanPastEnd { end, .. } }]
            if e == edge(30) && end == vertex(50)
    ));
    let folds = WarningKind::MarginFolds {
        why: MarginFold::StillFolds,
    };
    let said = ask(Warning {
        entity: Entity::Face(face(7)),
        kind: folds,
    });
    let on: Vec<FaceId> = (said.unwrap().iter())
        .filter_map(|s| match s.about {
            About::Region(f) => Some(f),
            _ => None,
        })
        .collect();
    assert_eq!(on, [face(8), face(9)]);
    // the block's own floor
    let said = ask(Warning {
        entity: Entity::Face(face(6)),
        kind: folds,
    });
    assert!(matches!(
        said.unwrap()[..],
        [Said {
            about: About::Blend,
            ..
        }]
    ));
    let of_the_block = ask(Warning {
        entity: Entity::Edge(edge(3)),
        kind: ran(vertex(6)),
    });
    assert!(of_the_block.is_none());
    // a face of the part's and of something else besides
    let of_several = ask(Warning {
        entity: Entity::Face(face(10)),
        kind: folds,
    });
    assert!(of_several.is_none());
}

/// A box from `lo` to `hi` along the axes.
fn a_box(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let at = Point3::new(lo[0], lo[1], lo[2]);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(at, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let size = [0, 1, 2].map(|k| mm(hi[k] - lo[k]));
    made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

/// The box of side 10 with `cuts` taken out one after the other: the body before the last, its tool, and the
/// last cut.
fn notched(cuts: &[([f64; 3], [f64; 3])]) -> (Brep, Brep, Done<NoItems>) {
    let doc = Document::default();
    let (settings, stop, mut scratch) = (Settings::new(), Stop::new(), Scratch::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut at = a_box([0.0; 3], [10.0; 3]);
    let (last, before) = cuts.split_last().unwrap();
    for (lo, hi) in before {
        let cut = boolean(&at, &a_box(*lo, *hi), BooleanOp::Subtract, &mut cx);
        at = cut.unwrap().body;
    }
    let tool = a_box(last.0, last.1);
    let done = boolean(&at, &tool, BooleanOp::Subtract, &mut cx).unwrap();
    (at, tool, done)
}

/// Holds this module's two readers of `c` against the ordinary ones for every entity of a kind, of the body
/// (`ours`) and of the tool (`theirs`): how many of each lived on under another's id alone.
fn read_alike<I: Tracked + core::fmt::Debug>(
    c: &EntityChanges<I>,
    went: &Went,
    ours: Vec<I>,
    theirs: Vec<I>,
    live: impl Fn(I) -> bool + Copy,
) -> (usize, usize) {
    let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX));
    let kept = c.kept_index(|n| pay(n, &mut budget, &stop)).unwrap();
    let new = |x: &I| c.origins(*x).is_some();
    let (mut absorbed, mut taken) = (0, 0);
    for x in ours {
        let now = own(&kept, &BTreeSet::from([x]), live, &mut budget, &stop).unwrap();
        let as_kept: BTreeSet<I> = c.kept(x).into_iter().collect();
        assert_eq!(now, as_kept, "{x:?}");
        let other = !now.is_empty() && now.iter().all(|y| *y != x && !new(y));
        absorbed += usize::from(other);
    }
    for x in theirs {
        let now: BTreeSet<Entity> = (went.to.get(&(TOOL, x.into())).into_iter())
            .flatten()
            .copied()
            .collect();
        let from: BTreeSet<Entity> = c.from_operand(TOOL, x).map(Into::into).collect();
        assert_eq!(now, from, "{x:?}");
        for y in now {
            let y = I::of(y).unwrap();
            assert!(live(y), "{x:?}");
            // the body's own as well: no one source
            if !new(&y) {
                taken += 1;
                assert_eq!(went.of.get(&y.into()), Some(&None), "{x:?}");
            }
        }
    }
    (absorbed, taken)
}

/// A piece that lives on under another's id is found: the last of three notches joins the two before it, whose
/// back walls and rims run together, and the tool's back with them; a notch made longer takes in the tool's
/// back alone. (Both were lost by a reader of what is new.)
#[test]
fn a_piece_under_another_id_is_found() {
    let single = ([6.0, 6.0, -1.0], [12.0, 12.0, 11.0]);
    let three = [
        ([6.0, 6.0, -1.0], [9.0, 12.0, 11.0]),
        ([1.0, 6.0, -1.0], [3.0, 12.0, 11.0]),
        ([2.0, 6.0, -1.0], [7.0, 12.0, 11.0]),
    ];
    let longer = [single, ([3.0, 6.0, -1.0], [7.0, 12.0, 11.0])];
    for (cuts, want) in [
        (&three[..], [(1, 1), (2, 0)]),
        (&longer[..], [(0, 1), (0, 0)]),
    ] {
        let (before, tool, done) = notched(cuts);
        let (out, c) = (&done.body, &done.changes);
        let (stop, mut budget) = (Stop::new(), Budget::new(u64::MAX));
        let went = Went::read(c, &mut budget, &stop).unwrap();
        let faces = |b: &Brep| b.faces().map(scx_brep::Face::id).collect();
        let edges = |b: &Brep| b.edges().map(scx_brep::Edge::id).collect();
        let ids = |b: &Brep| b.vertices().map(scx_brep::Vertex::id).collect();
        let on_faces = read_alike(&c.faces, &went, faces(&before), faces(&tool), |f| {
            out.face(f).is_some()
        });
        let on_edges = read_alike(&c.edges, &went, edges(&before), edges(&tool), |e| {
            out.edge(e).is_some()
        });
        read_alike(&c.vertices, &went, ids(&before), ids(&tool), |v| {
            out.vertex(v).is_some()
        });
        assert_eq!([on_faces, on_edges], want);
        // the history is paid for before it is read, to the unit
        let all = budget.used();
        Went::read(c, &mut Budget::new(all), &stop).unwrap();
        let short = Went::read(c, &mut Budget::new(all - 1), &stop);
        assert!(matches!(short, Err(InsertError::Exhausted(_))));
        stop.set();
        let halted = Went::read(c, &mut Budget::new(all), &stop);
        assert!(matches!(halted, Err(InsertError::Stopped)));
    }
}
