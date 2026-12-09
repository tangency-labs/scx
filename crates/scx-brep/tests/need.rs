// Written for solidcorex. Apache-2.0.
//! [`scx_brep::need`] (row `PF2298`): what an edge or a vertex measurably needs on its stored
//! geometry, against closed forms on a 10 mm block. Exact, every edge's face gap is within
//! the zone and every need is the zone. With the top face's plane lifted `d` off its edges
//! (their accuracies stated wide enough to finish), a top edge's face gap is the lift, `d`,
//! to the width searched; a corner moved `d` off its edges' ends needs `d` less the edges'
//! reach (09 §3: the reaches add).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::need::{edge_need, face_gap, reach, vertex_need};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Point3;
use scx_surface::{Plane, Surface};

const SIDE: f64 = 10.0;

fn doc() -> Document {
    Document::default()
}

fn block() -> Brep {
    scx_testkit::bodies::made::block(&Frame::WORLD, [Length::from_mm(SIDE); 3], &doc())
        .unwrap()
        .body
}

fn stated(mm: f64) -> Arc<Recorded> {
    Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Stated,
    })
}

fn zone(b: &Brep) -> f64 {
    b.resolution().zone().mm()
}

/// Whether every point of edge `e` of `b` lies at height `z`.
fn at_height(b: &Brep, e: EdgeId, z: f64) -> bool {
    let [s, t] = b.edge(e).unwrap().ends();
    [s, t]
        .iter()
        .all(|&v| (b.vertex(v).unwrap().point().z - z).abs() < 1e-9)
}

#[test]
fn an_exact_block_needs_the_zone_everywhere() {
    let b = block();
    let z = zone(&b);
    for e in b.edges() {
        let gap = face_gap(e, z, 0.0, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        assert!((0.0..=z).contains(&gap), "{gap}");
        let need = edge_need(e, b.resolution(), z, &mut Budget::unlimited(), &Stop::new());
        assert_eq!(need, Ok(Some(z)));
    }
    for v in b.vertices() {
        assert_eq!(vertex_need(&b, v.id()), Some(z));
    }
}

/// The top face's plane lifted `d` (1e-3) off its four edges, which with their vertices are
/// stated at 2e-3 (and the top face's use bounds) so the body finishes: each top edge's gap from the top face is `d` (a line
/// parallel to the plane, the whole surface's and the use's lift's gap alike), to the zone
/// searched; each side edge is still on its faces.
#[test]
fn an_edge_off_its_face_needs_the_gap() {
    let b = block();
    let z = zone(&b);
    let d = 1e-3;
    let top = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - SIDE).abs() < 1e-9))
        .unwrap()
        .id();
    let mut draft = b.edit();
    draft
        .edit_face(top, |r| {
            let Surface::Plane(p) = r.surface else {
                panic!("the top face is a plane");
            };
            let f = p.frame();
            let lifted = Frame::new(f.origin() + *f.z() * d, *f.z(), *f.x()).unwrap();
            r.surface = Surface::Plane(Plane::new(lifted));
            for u in r.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                u.bound = Some(stated(2.0 * d));
            }
        })
        .unwrap();
    let tops: Vec<EdgeId> = b
        .edges()
        .filter(|e| at_height(&b, e.id(), SIDE))
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(tops.len(), 4);
    for &e in &tops {
        draft.edge_mut(e).unwrap().accuracy = Some(stated(2.0 * d));
    }
    let lifted = draft.finish(&doc()).unwrap().0;
    for e in lifted.edges() {
        let gap = face_gap(e, z, 0.0, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        if tops.contains(&e.id()) {
            // The lift as the plane holds it: its origin `SIDE + d` rounded, 5.5e-16 under
            // `d` (exact: within a factor of two of `SIDE`, Sterbenz). The gap's closed form
            // reads it to its last digits (PF2235), so the bar is the lift made, not asked.
            let made = (SIDE + d) - SIDE;
            assert!(gap >= made && gap <= made + z, "{gap}");
            let need = edge_need(
                e,
                lifted.resolution(),
                z,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            assert_eq!(need, gap);
            floor_moves_only_what_is_under_it(e, z, gap);
        } else {
            assert!(gap <= z, "{gap}");
        }
    }
}

/// Row `PF2325`: `face_gap` with a floor under the gap answers exactly as with none, and
/// one over it answers the floor having run fewer searches (a face whose lift is under the
/// floor is not searched on its whole surface).
fn floor_moves_only_what_is_under_it(e: scx_brep::Edge<'_>, z: f64, gap: f64) {
    let run = |floor: f64| {
        let mut budget = Budget::unlimited();
        let got = face_gap(e, z, floor, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        (got, budget.used())
    };
    let (none, all) = run(0.0);
    assert_eq!(none, gap);
    assert_eq!(run(0.5 * gap).0, gap);
    let (over, fewer) = run(2.0 * gap);
    assert_eq!(over, 2.0 * gap);
    assert!(fewer < all, "{fewer} of {all}");
}

/// A corner moved `d` (1e-3) off its three edges' ends, stated at 2e-3 so the body finishes:
/// it needs `d` less its edges' reach (the zone), and each of those edges, its ends held by
/// the corner's stated reach, needs only the zone.
#[test]
fn a_vertex_off_its_edges_ends_needs_the_gap_past_their_reach() {
    let b = block();
    let z = zone(&b);
    let d = 1e-3;
    let corner = b
        .vertices()
        .find(|v| v.point() == Point3::new(0.0, 0.0, 0.0))
        .unwrap()
        .id();
    let mut draft = b.edit();
    let v = draft.vertex_mut(corner).unwrap();
    v.point = Point3::new(d, 0.0, 0.0);
    v.accuracy = Some(stated(2.0 * d));
    let moved = draft.finish(&doc()).unwrap().0;
    let need = vertex_need(&moved, corner).unwrap();
    assert!((need - (d - z)).abs() <= 1e-12, "{need}");
    let vx = moved.vertex(corner).unwrap();
    assert_eq!(reach(vx.accuracy(), moved.resolution()), 2.0 * d);
    for e in vx.edges() {
        let need = edge_need(
            e,
            moved.resolution(),
            z,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert_eq!(need, Ok(Some(z)));
    }
}
