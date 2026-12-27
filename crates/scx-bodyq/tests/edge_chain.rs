// Written for solidcorex. Apache-2.0.
//! [`scx_bodyq::tangent_edge_chain`] and [`scx_bodyq::curve_chain`] on extrusions whose
//! chains are known: the pin's ops `tangent_chain` tests that need no Boolean.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use crate::along_common::{between, deg, doc, extrude_polygon, stadium};
use scx_bodyq::{
    BodyqError, BodyqRefusal, ChainAngles, ChainWalk, EdgeChain, curve_chain, tangent_edge_chain,
};
use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_testkit::bodies::made::{block, cylinder};

/// SolidCraft's smooth-edge angle, the caller's: half a degree.
const ANGLE: f64 = 0.5 * std::f64::consts::PI / 180.0;

fn chain(body: &Brep, edges: &[EdgeId], passed: &[EdgeId], angle: f64) -> EdgeChain {
    tangent_edge_chain(
        body,
        edges,
        passed,
        ChainAngles::one(angle),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn curves(body: &Brep, edges: &[EdgeId], angle: f64) -> Vec<EdgeId> {
    curve_chain(body, edges, angle, &Stop::new()).unwrap()
}

/// The edge between the cap `cap` and wall `wall`.
fn rim(body: &Brep, cap: FaceId, wall: FaceId) -> EdgeId {
    let e = between(body, cap, wall);
    assert_eq!(e.len(), 1, "{e:?}");
    e[0]
}

fn sorted(mut v: Vec<EdgeId>) -> Vec<EdgeId> {
    v.sort();
    v
}

/// The pin's `a_stadium_s_top_outline_is_one_chain` and
/// `a_curve_chain_follows_the_stadium_s_top_outline`.
#[test]
fn a_stadium_s_top_outline_is_one_chain() {
    let (body, f) = stadium();
    let top: Vec<EdgeId> = f.walls[0].iter().map(|&w| rim(&body, f.end, w)).collect();
    let got = chain(&body, &[top[0]], &[], ANGLE);
    assert!(got.undecided.is_empty(), "{got:?}");
    assert_eq!(got.edges[0], top[0]);
    assert_eq!(sorted(got.edges), sorted(top.clone()));
    let got = curves(&body, &[top[0]], ANGLE);
    assert_eq!(got[0], top[0]);
    assert_eq!(sorted(got), sorted(top));
}

/// The pin's `a_passed_over_edge_stops_the_chain`.
#[test]
fn a_passed_over_edge_stops_the_chain() {
    let (body, f) = stadium();
    let top: Vec<EdgeId> = f.walls[0].iter().map(|&w| rim(&body, f.end, w)).collect();
    let got = chain(&body, &[top[0]], &[top[2]], ANGLE);
    assert_eq!(got.edges.len(), 3, "{got:?}");
    assert!(!got.edges.contains(&top[2]));
}

/// The walk an edge at a time gives the chain's edges in the chain's order, and reads the edges it
/// is to pass over once.
#[test]
fn the_walk_an_edge_at_a_time_is_the_chain() {
    let (body, f) = stadium();
    let top: Vec<EdgeId> = f.walls[0].iter().map(|&w| rim(&body, f.end, w)).collect();
    for passed in [&[][..], &top[2..3]] {
        let mut walk = ChainWalk::new(&body, passed, ChainAngles::one(ANGLE)).unwrap();
        assert_eq!(walk.read(), passed.len() as u64);
        for start in [top[0], top[1]] {
            let before = walk.read();
            let mut got = vec![start];
            let mut next = 0;
            while let Some(&e) = got.get(next) {
                next += 1;
                let seen: BTreeSet<EdgeId> = got.iter().copied().collect();
                let on = walk
                    .on_from(e, &seen, &mut Budget::unlimited(), &Stop::new())
                    .unwrap();
                assert!(on.undecided.is_empty());
                got.extend(on.edges);
            }
            // three edges at each end of each
            assert_eq!(walk.read() - before, 6 * got.len() as u64);
            assert_eq!(got, chain(&body, &[start], passed, ANGLE).edges);
        }
    }
}

/// The pin's `a_box_edge_chains_alone`, both walks.
#[test]
fn a_box_edge_chains_alone() {
    let mm = Length::from_mm;
    let b = block(&Frame::WORLD, [mm(10.0), mm(6.0), mm(4.0)], &doc()).unwrap();
    let e = rim(&b.body, b.faces.top, b.faces.sides[0]);
    let got = chain(&b.body, &[e], &[], ANGLE);
    assert_eq!(got.edges, vec![e]);
    assert!(got.undecided.is_empty());
    assert_eq!(curves(&b.body, &[e], ANGLE), vec![e]);
}

/// Two walls 0.3 degrees apart: their top edges continue one another within half a degree,
/// not within a fifth of one.
#[test]
fn the_angle_decides_a_kink() {
    let k = deg(0.3);
    let (body, f) = extrude_polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [20.0, 10.0 * fmath::tan(k)],
            [20.0, 10.0],
            [0.0, 10.0],
        ],
        2.0,
    );
    let w = &f.walls[0];
    let (a, b) = (rim(&body, f.end, w[0]), rim(&body, f.end, w[1]));
    assert_eq!(chain(&body, &[a], &[], ANGLE).edges, vec![a, b]);
    assert_eq!(chain(&body, &[b], &[], ANGLE).edges, vec![b, a]);
    assert_eq!(chain(&body, &[a], &[], deg(0.2)).edges, vec![a]);
    assert_eq!(curves(&body, &[a], ANGLE), vec![a, b]);
    assert_eq!(curves(&body, &[a], deg(0.2)), vec![a]);
}

/// The pin's `a_curve_chain_refuses_bad_picks`, less no picks: none is an empty chain, as
/// `tangent_face_chain_ordered` answers no faces.
#[test]
fn bad_picks_and_angles_are_refused() {
    let (body, f) = stadium();
    let e = rim(&body, f.end, f.walls[0][0]);
    let gone = EdgeId::from_raw(999);
    for angle in [f64::NAN, 0.0, 2.0, -ANGLE] {
        let want = BodyqError::Refused(BodyqRefusal::Tolerance);
        assert_eq!(curve_chain(&body, &[e], angle, &Stop::new()), Err(want));
        let got = tangent_edge_chain(
            &body,
            &[e],
            &[],
            ChainAngles::one(angle),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(got, Err(want));
    }
    assert!(matches!(
        curve_chain(&body, &[gone], ANGLE, &Stop::new()),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
    assert!(matches!(
        tangent_edge_chain(
            &body,
            &[e],
            &[gone],
            ChainAngles::one(ANGLE),
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
    assert!(curves(&body, &[], ANGLE).is_empty());
    assert_eq!(chain(&body, &[], &[], ANGLE), EdgeChain::default());
    // a pick given twice is taken once
    assert_eq!(chain(&body, &[e, e], &[], ANGLE).edges.len(), 4);
}

/// A walk from an edge the body does not have is refused, not read as an edge with nothing past it.
#[test]
fn a_walk_from_no_edge_is_refused() {
    let (body, _) = stadium();
    let gone = EdgeId::from_raw(999);
    let mut walk = ChainWalk::new(&body, &[], ChainAngles::one(ANGLE)).unwrap();
    let got = walk.on_from(
        gone,
        &BTreeSet::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let entity = Entity::Edge(gone);
    assert_eq!(
        got,
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { entity }))
    );
}

/// A closed rim meets itself at its one vertex, tangent there: it does not go on into itself,
/// whether or not the caller names it as seen. The meeting is counted all the same.
#[test]
fn a_closed_rim_does_not_go_on_into_itself() {
    let mm = Length::from_mm;
    let c = cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &doc()).unwrap();
    let body = &c.body;
    let closed: Vec<EdgeId> = body
        .edges()
        .filter(|e| e.start().id() == e.end().id())
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(closed.len(), 2);
    for e in closed {
        for seen in [BTreeSet::new(), BTreeSet::from([e])] {
            let mut walk = ChainWalk::new(body, &[], ChainAngles::one(ANGLE)).unwrap();
            let on = walk
                .on_from(e, &seen, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            assert_eq!(on, EdgeChain::default(), "seen {seen:?}");
            assert!(walk.read() > 0);
        }
    }
}
