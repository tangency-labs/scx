// Written for solidcorex. Apache-2.0.
//! `split_touching_edge` and `join_touching_edges` judged by closed forms, on two blocks that
//! share the line `x = y = 1` as an edge of four faces:
//!
//! - the split gives each block its own edge and corners and keeps the volume; the join puts the
//!   one edge back;
//! - where one side's edge was cut since, the join shares each piece;
//! - two pockets touching along a line come apart across the space;
//! - an edge of two faces is left, and edges on two lines do not join;
//! - each is paid for: a grant one short of the work, or none, ends it, and so does a stop.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use common::{doc, mm, with_cx};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, EdgeId, EdgeShape, Fin};
use scx_check::{Class, Scope};
use scx_local::{
    FanRefusal, LocalError, LocalRefusal, TouchSide, join_touching_edges, split_touching_edge,
    split_touching_edge_keeping,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};

fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let at = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::block(&at, size.map(mm), &mut PlainCx::new().cx(&doc()))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, o, cx)).unwrap().body
}

/// Two unit blocks that share the line `x = y = 1`.
fn blocks() -> Brep {
    blocks_at(0.0)
}

/// [`blocks`] moved up by `z`.
fn blocks_at(z: f64) -> Brep {
    let (a, b) = (
        block([0.0, 0.0, z], [1.0; 3]),
        block([1.0, 1.0, z], [1.0; 3]),
    );
    op(&a, &b, BooleanOp::Union)
}

/// The edges on the line `x = y = 1`.
fn on_line(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].iter().all(|&t| {
                    (curve.point(t) - Point3::new(1.0, 1.0, curve.point(t).z)).length() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The faces, edges and vertices of `b`.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn vol(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-12).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
    volume(b, rel, &mut Scratch::new(), budget, &stop)
        .unwrap()
        .value
}

fn clean(b: &Brep) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
}

#[test]
fn a_line_two_blocks_share_splits_into_one_for_each_and_joins_again() {
    let body = blocks();
    assert_eq!(counts(&body), [12, 23, 14]);
    let line = on_line(&body);
    assert_eq!(line.len(), 1);
    let split = with_cx(|cx| split_touching_edge(&body, line[0], TouchSide::Material, cx))
        .unwrap()
        .unwrap();
    assert_eq!((split.edges.len(), split.made.len()), (2, 2));
    let apart = &split.done.body;
    assert_eq!(counts(apart), [12, 24, 16]);
    assert!(apart.edges().all(|e| e.fins().len() == 2));
    assert!((vol(apart) - 2.0).abs() < 1e-12);
    let back = with_cx(|cx| join_touching_edges(apart, &split.edges, cx))
        .unwrap()
        .unwrap()
        .body;
    assert_eq!(counts(&back), counts(&body));
    assert_eq!(back.edge(line[0]).unwrap().fins().len(), 4);
    clean(&back);
    assert!((vol(&back) - 2.0).abs() < 1e-12);
}

#[test]
fn a_side_cut_since_is_shared_piece_by_piece() {
    let body = blocks();
    let split =
        with_cx(|cx| split_touching_edge(&body, on_line(&body)[0], TouchSide::Material, cx))
            .unwrap()
            .unwrap();
    let apart = &split.done.body;
    let EdgeShape::Curve { interval, .. } = apart.edge(split.edges[1]).unwrap().shape() else {
        panic!("a line");
    };
    let mut draft = apart.edit();
    let t = interval.min() + 0.25 * (interval.max() - interval.min());
    draft.split_edge_at(split.edges[1], &[t]).unwrap();
    let cut = draft.finish(&doc()).unwrap().0;
    let back = with_cx(|cx| join_touching_edges(&cut, &on_line(&cut), cx))
        .unwrap()
        .unwrap()
        .body;
    let line = on_line(&back);
    assert_eq!(line.len(), 2);
    assert!(
        line.iter()
            .all(|&e| back.edge(e).unwrap().fins().len() == 4)
    );
    assert_eq!(counts(&back), [12, 24, 15]);
    clean(&back);
}

#[test]
fn two_pockets_come_apart_across_the_space() {
    // the blocks sunk from the top of a plate, so the line is where the pockets touch
    let plate = block([-1.0, -1.0, -1.0], [4.0, 4.0, 2.0]);
    let body = op(&plate, &blocks(), BooleanOp::Subtract);
    let line = on_line(&body);
    assert_eq!(body.edge(line[0]).unwrap().fins().len(), 4);
    let split = with_cx(|cx| split_touching_edge(&body, line[0], TouchSide::Void, cx))
        .unwrap()
        .unwrap();
    let apart = &split.done.body;
    assert!(apart.edges().all(|e| e.fins().len() == 2));
    assert!((vol(apart) - vol(&body)).abs() < 1e-10);
    let back = with_cx(|cx| join_touching_edges(apart, &split.edges, cx))
        .unwrap()
        .unwrap()
        .body;
    assert_eq!(counts(&back), counts(&body));
    clean(&back);
}

#[test]
fn what_is_no_touch_is_left() {
    let body = block([0.0; 3], [1.0; 3]);
    let two: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).take(2).collect();
    let split = with_cx(|cx| split_touching_edge(&body, two[0], TouchSide::Material, cx)).unwrap();
    assert!(split.is_none());
    assert_eq!(
        with_cx(|cx| join_touching_edges(&body, &two, cx)).unwrap_err(),
        LocalError::Refused(LocalRefusal::Fans(FanRefusal::Curves))
    );
    assert!(
        with_cx(|cx| join_touching_edges(&body, &two[..1], cx))
            .unwrap()
            .is_none()
    );
}

/// `body` with the edge `e` cut at the shares `at` of its interval.
fn cut_at(body: &Brep, e: EdgeId, at: &[f64]) -> Brep {
    let EdgeShape::Curve { interval, .. } = body.edge(e).unwrap().shape() else {
        panic!("a line");
    };
    let at: Vec<f64> = (at.iter())
        .map(|t| interval.min() + t * (interval.max() - interval.min()))
        .collect();
    let mut draft = body.edit();
    draft.split_edge_at(e, &at).unwrap();
    draft.finish(&doc()).unwrap().0
}

/// The blocks apart, with the edge of each on the line.
fn apart() -> (Brep, Vec<EdgeId>) {
    apart_at(0.0)
}

/// [`apart`] moved up by `z`.
fn apart_at(z: f64) -> (Brep, Vec<EdgeId>) {
    let body = blocks_at(z);
    let line = on_line(&body)[0];
    let split = with_cx(|cx| split_touching_edge(&body, line, TouchSide::Material, cx));
    let split = split.unwrap().unwrap();
    (split.done.body, split.edges)
}

#[test]
fn sides_cut_at_other_places_share_every_piece() {
    let (body, sides) = apart();
    let body = cut_at(&body, sides[0], &[0.25, 0.7]);
    let body = cut_at(&body, sides[1], &[0.4, 0.55]);
    let back = with_cx(|cx| join_touching_edges(&body, &on_line(&body), cx));
    let back = back.unwrap().unwrap().body;
    let mut long: Vec<f64> = (on_line(&back).into_iter())
        .map(|e| {
            let e = back.edge(e).unwrap();
            assert_eq!(e.fins().len(), 4);
            e.start().point().distance(e.end().point())
        })
        .collect();
    long.sort_by(f64::total_cmp);
    for (got, want) in long.iter().zip([0.15, 0.15, 0.15, 0.25, 0.3]) {
        assert!((got - want).abs() < 1e-12, "{long:?}");
    }
    // the 23 edges and 14 vertices of the blocks, and one of each for every cut
    assert_eq!(counts(&back), [12, 27, 18]);
    clean(&back);
    assert!((vol(&back) - 2.0).abs() < 1e-12);
}

#[test]
fn cuts_within_the_zone_are_one_and_a_longer_run_is_refused() {
    let (body, sides) = apart();
    let near = cut_at(&cut_at(&body, sides[0], &[0.25]), sides[1], &[0.250_005]);
    let back = with_cx(|cx| join_touching_edges(&near, &on_line(&near), cx));
    let back = back.unwrap().unwrap().body;
    assert_eq!(counts(&back), [12, 24, 15]);
    clean(&back);
    // 9e-6 and then 2e-6 apart, 1.1e-5 in all
    let run = cut_at(
        &cut_at(&body, sides[0], &[0.25, 0.250_011]),
        sides[1],
        &[0.250_009],
    );
    assert_eq!(
        with_cx(|cx| join_touching_edges(&run, &on_line(&run), cx)).unwrap_err(),
        LocalError::Refused(LocalRefusal::Fans(FanRefusal::Order))
    );
}

/// Cuts on the two sides `d` apart, on blocks moved up by `z`: far from the origin a point's rounding
/// may store the two a little further apart than the curve is long between them. They are one place, two,
/// or refused, and never an edge shorter than the zone.
#[test]
fn cuts_about_the_zone_apart_leave_no_short_edge_far_from_the_origin() {
    let far = f64::from(1_u32 << 28);
    for (d, z, want) in [
        (5e-6, 0.0, Some(2)),
        (5e-6, 65536.0, Some(2)),
        (5e-6, far, Some(2)),
        (9.99e-6, 0.0, Some(2)),
        (9.99e-6, 65536.0, Some(2)),
        (9.99e-6, far, None),
        (9.999_999e-6, 0.0, Some(2)),
        (9.999_999e-6, 65536.0, None),
        (9.999_999e-6, far, None),
        (12e-6, 0.0, Some(3)),
        (12e-6, 65536.0, Some(3)),
        (12e-6, far, Some(3)),
    ] {
        let (body, sides) = apart_at(z);
        let near = cut_at(&cut_at(&body, sides[0], &[0.25]), sides[1], &[0.25 + d]);
        let line = on_line(&near);
        assert_eq!(line.len(), 4, "{d} at {z}");
        let back = with_cx(|cx| join_touching_edges(&near, &line, cx));
        let Some(want) = want else {
            let order = LocalError::Refused(LocalRefusal::Fans(FanRefusal::Order));
            assert_eq!(back.unwrap_err(), order, "{d} at {z}");
            continue;
        };
        let back = back.unwrap().unwrap().body;
        assert_eq!(on_line(&back).len(), want, "{d} at {z}");
        let found = with_cx(|cx| scx_check::check(&back, cx, Scope::Full)).unwrap();
        assert!(found.list.is_empty(), "{d} at {z}: {found:?}");
    }
}

/// The pair of the use named keeps the edge, whichever of the pair is named. A use that is not on the edge,
/// of another face or of one of its own the other way, is declined and not taken for none named.
#[test]
fn the_pair_of_the_use_named_keeps_the_edge() {
    let body = blocks();
    let line = on_line(&body)[0];
    let on: Vec<Fin> = body.edge(line).unwrap().fins().collect();
    let split = |kept| {
        with_cx(|cx| split_touching_edge_keeping(&body, line, TouchSide::Material, kept, cx))
            .unwrap()
    };
    let held = |b: &Brep, e: EdgeId| b.edge(e).unwrap().fins().collect::<Vec<Fin>>();
    let mut pairs = Vec::new();
    for &kept in &on {
        let made = split(kept).unwrap();
        assert_eq!(made.edges[0], line);
        let [own, other] = [0, 1].map(|i| held(&made.done.body, made.edges[i]));
        assert!(own.contains(&kept) && own.len() == 2 && other.len() == 2);
        assert!(own.iter().all(|f| !other.contains(f)));
        let mut own: Vec<_> = own.iter().map(|f| f.face).collect();
        own.sort_unstable();
        pairs.push(own);
    }
    pairs.sort_unstable();
    pairs.dedup();
    assert_eq!(pairs.len(), 2, "each block's pair kept it in its turn");
    let senses = [Sense::Forward, Sense::Reversed];
    let all = (body.faces().map(scx_brep::Face::id))
        .flat_map(|face| senses.map(|sense| Fin { face, sense }));
    let absent: Vec<Fin> = all.filter(|f| !on.contains(f)).collect();
    assert_eq!(absent.len(), 2 * 12 - 4);
    assert!(absent.into_iter().all(|kept| split(kept).is_none()));
    // with none named it splits as before
    let made = with_cx(|cx| split_touching_edge(&body, line, TouchSide::Material, cx));
    assert_eq!(made.unwrap().unwrap().edges[0], line);
}

/// `f` on a grant of `limit` units, with what its scratch was charged.
fn granted<T>(
    limit: u64,
    f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> Result<Option<T>, LocalError>,
) -> (Result<Option<T>, LocalError>, u64) {
    let d = doc();
    let mut plain = PlainCx::with_budget(limit);
    let got = f(&mut plain.cx(&d));
    (got, plain.charged())
}

/// `f` builds on the grant `work` it reports, and on every grant tried below it runs out.
fn paid_for<T>(work: u64, f: impl Fn(&mut scx_brep::op::Cx<'_>) -> Result<Option<T>, LocalError>) {
    let (got, charged) = granted(work, &f);
    assert!(got.unwrap().is_some());
    assert_eq!(charged, work);
    let short = [0, 1, work / 4, work / 2, work - 2, work - 1];
    for grant in short {
        let (got, charged) = granted(grant, &f);
        let Err(e) = got else {
            panic!("built on {grant} of {work}");
        };
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant} of {work}");
        assert!(charged > grant, "{charged} on {grant}");
    }
}

#[test]
fn the_split_and_the_join_are_paid_for() {
    let body = blocks();
    let line = on_line(&body)[0];
    let split =
        |cx: &mut scx_brep::op::Cx<'_>| split_touching_edge(&body, line, TouchSide::Material, cx);
    let work = with_cx(split).unwrap().unwrap().done.report.work;
    paid_for(work, split);

    let (body, sides) = apart();
    let mut works = Vec::new();
    for n in [20_u32, 40, 80] {
        let at: Vec<f64> = (1..=n).map(|k| f64::from(k) / f64::from(n + 1)).collect();
        let cut = cut_at(&body, sides[0], &at);
        let line = on_line(&cut);
        let join = |cx: &mut scx_brep::op::Cx<'_>| join_touching_edges(&cut, &line, cx);
        let done = with_cx(join).unwrap().unwrap();
        assert_eq!(on_line(&done.body).len(), at.len() + 1);
        paid_for(done.report.work, join);
        works.push(done.report.work as f64);
    }
    // twice the cuts cost about twice the work, not four times
    assert!(works[1] / works[0] < 2.5, "{works:?}");
    assert!(works[2] / works[1] < 2.5, "{works:?}");
}
