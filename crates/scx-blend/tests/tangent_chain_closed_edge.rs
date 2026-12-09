// Written for solidcorex. Apache-2.0.
//! Row PF2209: [`scx_bodyq::tangent_edge_chain`] runs on into a closed edge through a vertex
//! of the chain. The body is SolidCraft #26813's: a cone of radius 100 at z 0 and 50 at
//! z 100, cut by the upright flat y = 50, which touches the top rim at (0, 50, 100) only.
//! The flat's outline is a hyperbola in two edges meeting there, and leaves along the rim.
//! The pin's Boolean splits the rim at that point, and its walk (ops `tangent::edge_walk`)
//! runs on into both pieces; scx's Boolean leaves the rim one closed edge through it, which
//! leaves the vertex both ways and so joins the chain whole.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_bodyq::{ChainAngles, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

/// The cone cut by the flat y = 50 touching its top rim at (0, 50, 100).
fn cone_with_a_flat_touching_its_rim() -> Brep {
    let doc = Document::default();
    let cone = made::cone(&Frame::WORLD, [mm(100.0), mm(50.0)], mm(100.0), &doc)
        .unwrap()
        .body;
    let frame = Frame::new(Point3::new(-150.0, 50.0, -10.0), Vec3::Z, Vec3::X).unwrap();
    let beyond = made::block(&frame, [mm(300.0), mm(200.0), mm(120.0)], &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&cone, &beyond, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body
}

fn chain(body: &Brep, pick: EdgeId) -> Vec<EdgeId> {
    let got = tangent_edge_chain(
        body,
        &[pick],
        &[],
        ChainAngles::one(0.5_f64.to_radians()),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(got.undecided.is_empty(), "{:?}", got.undecided);
    assert_eq!(got.edges[0], pick);
    let mut edges = got.edges;
    edges.sort_unstable();
    edges
}

/// The chain of the flat's outline is the outline and the rim, from either pick: both halves
/// of the hyperbola and the closed rim, and not the flat's foot or the cone's base.
#[test]
fn a_tangent_chain_runs_on_into_a_closed_rim_through_its_vertex() {
    let body = cone_with_a_flat_touching_its_rim();
    let left = edge_at(&body, [-(3125.0_f64.sqrt()), 50.0, 50.0]);
    let right = edge_at(&body, [3125.0_f64.sqrt(), 50.0, 50.0]);
    let rim = edge_at(&body, [-50.0, 0.0, 100.0]);
    let [s, t] = body.edge(rim).unwrap().ends();
    assert_eq!(s, t, "the rim is one closed edge");
    let mut want = vec![left, right, rim];
    want.sort_unstable();
    want.dedup();
    assert_eq!(want.len(), 3);
    assert_eq!(chain(&body, right), want);
    assert_eq!(chain(&body, left), want);
    assert_eq!(chain(&body, rim), want);
}

/// The pin's topology: the rim split in two, both pieces running from the touch point
/// (scx's closed rim cut at the middle of its interval, so each piece ends at the vertex the
/// outline meets it at). The chain is the outline and both pieces, from any of the four, as
/// the pin's walk gives it: the closed rim's chain with the rim in its two pieces, and so
/// the chain does not depend on whether the Boolean split the rim.
#[test]
fn a_tangent_chain_runs_on_into_a_rim_split_at_its_vertex() {
    let whole = cone_with_a_flat_touching_its_rim();
    let rim = edge_at(&whole, [-50.0, 0.0, 100.0]);
    let EdgeShape::Curve { interval, .. } = whole.edge(rim).unwrap().shape() else {
        panic!("the rim has a curve");
    };
    let t = interval.mid();
    let body = scx_local::split_edge(&whole, rim, t, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .done
        .body;
    let left = edge_at(&body, [-(3125.0_f64.sqrt()), 50.0, 50.0]);
    let right = edge_at(&body, [3125.0_f64.sqrt(), 50.0, 50.0]);
    let pieces: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.25, 0.5, 0.75].iter().all(|&s| {
                let p = curve.point(interval.evaluate(s));
                (p.z - 100.0).abs() < 1e-6 && ((p.x * p.x + p.y * p.y).sqrt() - 50.0).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(pieces.len(), 2, "the rim is in two pieces");
    let at_touch = body.edge(left).unwrap().ends();
    for &p in &pieces {
        let [s, t] = body.edge(p).unwrap().ends();
        assert_ne!(s, t, "a piece has two ends");
        assert!(
            [s, t].iter().any(|v| at_touch.contains(v)),
            "each piece ends where the outline meets the rim"
        );
    }
    let mut want = vec![left, right, pieces[0], pieces[1]];
    want.sort_unstable();
    want.dedup();
    assert_eq!(want.len(), 4);
    for pick in [left, right, pieces[0], pieces[1]] {
        assert_eq!(chain(&body, pick), want);
    }
}

/// A closed edge that meets no edge tangentially at its vertex joins nothing: the whole
/// cone's top rim, which meets only its seam there, square, chains alone.
#[test]
fn a_closed_edge_meeting_nothing_tangentially_chains_alone() {
    let body = made::cone(
        &Frame::WORLD,
        [mm(100.0), mm(50.0)],
        mm(100.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let rim = edge_at(&body, [-50.0, 0.0, 100.0]);
    let [s, t] = body.edge(rim).unwrap().ends();
    assert_eq!(s, t, "the rim is one closed edge");
    assert_eq!(chain(&body, rim), vec![rim]);
}
