// Written for solidcorex. Apache-2.0.
//! A hole that touches a drum's wall from inside along a whole ruling, through a rim round that
//! leaves the wall with the wall's own curvature (row `PF8568`): the drum r 20, h 20, its top rim
//! rounded 6 with a G2 section, a hole r 3 through it about `(0, y)`.
//!
//! At `y = 17` the ruling ends on the round's rim at `(0, 20, 14)`, where the hole's edge on the
//! round splits into two curves tangent to each other. Both proofs modes refused it, as the
//! intersector had no end for the two. A micron past it the body was right and the check read two
//! crossings that are not there: the two rim points `2.7e-3` either side of the ruling are one
//! vertex, whose record was the allowance of every pair of faces near it.
//!
//! Truths: discs of the round's section less circle lenses, summed over the height from the
//! section's formula and the closed form of a lens; no kernel in them.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Finding, Findings, Scope};
use scx_make::cylinder;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_surface::{Cylinder, Surface};

/// The drum with its rim rounded and no hole.
const DRUM: f64 = 24_226.311_113_102;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The rounded drum, and it less the hole about `(0, y)`.
fn holed(y: f64, proofs: Proofs) -> (Brep, Result<Brep, BooleanError>) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let made = |z: f64, y: f64, r: f64, h: f64| {
        cylinder(
            &up(Point3::new(0.0, y, z)),
            mm(r),
            mm(h),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    };
    let (drum, tool) = (made(0.0, 0.0, 20.0, 20.0), made(-20.0, y, 3.0, 60.0));
    let rim = (drum.edges())
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.min()).z - 20.0).abs() < 1e-9
                    && (curve.point(interval.max()).z - 20.0).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let round = blend_with(
        &drum,
        &[BlendAsk {
            edges: rim,
            size: Size::Radius(mm(6.0)),
            section: Section::Smooth {
                order: SmoothOrder::G2,
                fullness: Fullness::EqualArea,
            },
        }],
        &BlendOptions::default(),
        &mut cx,
    )
    .unwrap()
    .done
    .body;
    let cut = boolean(&round, &tool, BooleanOp::Subtract, &mut cx).map(|d| d.body);
    (round, cut)
}

fn full(body: &Brep) -> Findings {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(body, &mut cx, Scope::Full).unwrap()
}

/// The widest record of a vertex.
fn loosest(body: &Brep) -> f64 {
    body.vertices()
        .filter_map(scx_brep::Vertex::accuracy)
        .fold(0.0, |m, r| m.max(r.acc.length().mm()))
}

/// The hole builds at the touch and a hair past it, its Full check empty, and it takes the volume
/// it should. The round itself is sampled and `1.7e-3` small in all (row `PF8822`); the hole takes
/// a part of the round's miss with it, so its own volume is held to `2e-4`.
#[test]
fn the_hole_touching_the_wall_builds() {
    for (y, truth) in [
        (17.0, 23_694.905_119_996),
        (17.000_001, 23_694.905_142_295),
        (17.000_1, 23_694.907_395_416),
    ] {
        let (round, body) = holed(y, Proofs::Sample);
        let body = body.unwrap_or_else(|e| panic!("y {y}: {e}"));
        let found = full(&body);
        assert!(found.list.is_empty(), "y {y}: {:?}", found.list);
        assert!(found.undecided.is_empty(), "y {y}: {:?}", found.undecided);
        let (took, should) = (vol(&round) - vol(&body), DRUM - truth);
        assert!(
            (took - should).abs() < 2e-4,
            "y {y}: took {took}, not {should}"
        );
    }
}

/// The touch is not proved: where every span is, the hole is refused.
#[test]
fn the_touch_is_refused_under_prove() {
    assert!(holed(17.0, Proofs::Prove).1.is_err());
}

/// A real crossing near a loose vertex is still found. The body at `y = 17.000001`, its loose vertex
/// recording `2.7e-3` as the wall's edges do here, with the hole's wall moved out `1.2e-3`: its edges
/// stay within their records of it, but it now meets the round along two curves that cross the rim at `x = +-0.092`, about
/// `0.09` inside both faces. (`m x^2 / 2 = 1.2e-3` with `m = 1/3 - 1/20`.)
#[test]
fn a_crossing_beside_a_loose_vertex_is_found() {
    let body = holed(17.000_001, Proofs::Sample).1.unwrap();
    assert!(
        (2.6e-3..2.7e-3).contains(&loosest(&body)),
        "{}",
        loosest(&body)
    );
    let wall: Vec<FaceId> = (body.faces())
        .filter(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() < 4.0))
        .map(scx_brep::Face::id)
        .collect();
    let [wall] = wall[..] else {
        panic!("one hole wall")
    };
    let mut d = body.clone().into_draft();
    // Every edge of the wall, its ends and the wall's own uses record the loose vertex's own distance, which holds the
    // move.
    let record = (body.vertices())
        .filter_map(scx_brep::Vertex::accuracy)
        .max_by(|a, b| a.acc.length().mm().total_cmp(&b.acc.length().mm()))
        .map(|r| Arc::new(*r));
    for u in body.face(wall).unwrap().uses() {
        d.edge_mut(u.edge().id()).unwrap().accuracy = record.clone();
        for v in u.edge().ends() {
            d.vertex_mut(v).unwrap().accuracy = record.clone();
        }
    }
    let face = d.face_mut(wall).unwrap();
    for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
        u.bound = record.clone();
    }
    let Surface::Cylinder(c) = &face.surface else {
        panic!("a cylinder")
    };
    let f = c.frame();
    let o = f.origin() + Vec3::new(0.0, 1.2e-3, 0.0);
    let frame = Frame::new(o, f.z().as_vec(), f.x().as_vec()).unwrap();
    let sense: Sense = c.sense();
    face.surface = Surface::Cylinder(Cylinder::new(frame, c.radius(), sense).unwrap());
    let moved = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let rounds: Vec<FaceId> = (moved.faces())
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .map(scx_brep::Face::id)
        .collect();
    let found = full(&moved);
    for r in rounds {
        assert!(
            found
                .list
                .iter()
                .any(|x| matches!(x, Finding::FacesCross { a, b, .. }
                if [*a, *b].contains(&r) && [*a, *b].contains(&wall))),
            "round {r}: {:?} {:?}",
            found.list,
            found.undecided
        );
    }
}
