// Written for solidcorex. Apache-2.0.
//! `contact` where a rod is sunk a little into a plate (PF3010): the boundaries cross at a
//! shallow angle, so the overlap is a thin lens along the rod's lowest line, narrower than
//! the probes beside the witness step. Its middle, half way between the rod's deepest
//! point and its foot on the plate, is classified inside both: the interiors overlap. The
//! rod is stored as its analytic form and as its rational NURBS image, at three scales,
//! asked either way round, and far from the origin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_bodyq::{Contact, Interiors, contact};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Aim, Surface};
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A plate `20 r` square and `r` thick whose top is the plane `z = at.z`.
fn plate(r: f64, at: Point3) -> Brep {
    let f = Frame::new(
        at + Vec3::new(-10.0 * r, -10.0 * r, -r),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&f, [mm(20.0 * r), mm(20.0 * r), mm(r)], &doc())
        .unwrap()
        .body
}

/// A rod of radius `r` and length `8 r` along `(1, 0, tilt)` from `x = at.x - 4 r`, its
/// axis `r - sink` over the plate's top there; with `nurbs`, its wall is stored as the
/// wall's rational NURBS image.
fn rod(r: f64, sink: f64, nurbs: bool, at: Point3, tilt: f64) -> Brep {
    let f = Frame::new(
        at + Vec3::new(-4.0 * r, 0.0, r - sink),
        Vec3::new(1.0, 0.0, tilt),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let made = cylinder(&f, mm(r), mm(8.0 * r), &doc()).unwrap();
    if !nurbs {
        return made.body;
    }
    let wall = made.body.face(made.faces.wall).unwrap();
    let image = wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap();
    let mut draft = made.body.clone().into_draft();
    draft.face_mut(made.faces.wall).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft.finish(&doc()).map_err(|u| u.cause).unwrap().0
}

/// The most work any of these takes (4,717 units as built).
const MOST: u64 = 10_000;

/// The contact at `Against(1e-9)`, its work asserted under [`MOST`].
fn run(a: &Brep, b: &Brep) -> Contact {
    let mut budget = Budget::new(1_000_000);
    let c = contact(a, b, Aim::Against(1e-9), &mut budget, &Stop::new()).unwrap();
    assert!(budget.used() < MOST, "{} units: {c:?}", budget.used());
    c
}

/// The rod sunk `sink` into the plate overlaps it, asked either way round.
fn sunk(r: f64, sink: f64, nurbs: bool, at: Point3, tilt: f64) {
    let (p, c) = (plate(r, at), rod(r, sink, nurbs, at, tilt));
    for (a, b) in [(&p, &c), (&c, &p)] {
        let got = run(a, b);
        assert_eq!(
            got.interiors,
            Interiors::Overlap,
            "r {r} sink {sink} nurbs {nurbs}: {got:?}"
        );
        assert_eq!(got.meets(1e-9), Some(true), "{got:?}");
    }
}

#[test]
fn a_rod_sunk_into_a_plate_overlaps_it() {
    for sink in [5e-5, 1e-4] {
        sunk(1.0, sink, false, Point3::ORIGIN, 0.0);
        sunk(1.0, sink, true, Point3::ORIGIN, 0.0);
    }
}

#[test]
fn a_rod_sunk_into_a_plate_overlaps_it_at_any_scale() {
    for r in [1e-3, 1e3] {
        for sink in [5e-5, 1e-4] {
            sunk(r, sink, false, Point3::ORIGIN, 0.0);
            sunk(r, sink, true, Point3::ORIGIN, 0.0);
        }
    }
}

/// Far out (a few ulps of rounding in every coordinate), and tilted by 1e-9; the tilted
/// wall has no NURBS image there (its uv box starts a few ulps before the turn's start, a
/// testkit finding), so the NURBS rod lies level.
#[test]
fn a_rod_sunk_into_a_plate_far_out_overlaps_it() {
    let at = Point3::new(1e5, -3e4, 2e5);
    sunk(1.0, 5e-5, false, at, -1e-9);
    sunk(1.0, 5e-5, false, at, 0.0);
    sunk(1.0, 5e-5, true, at, 0.0);
}

/// Sunk by no more than twice the coincidence (`1e-5`), no point of the lens is more than
/// the coincidence from both boundaries, so the classification cannot prove one inside
/// both: the interiors stay undecided, never disjoint, and the bodies still meet.
#[test]
fn a_rod_sunk_into_a_plate_by_twice_the_coincidence_is_not_disjoint() {
    let (p, c) = (
        plate(1.0, Point3::ORIGIN),
        rod(1.0, 1.2e-5, false, Point3::ORIGIN, 0.0),
    );
    for (a, b) in [(&p, &c), (&c, &p)] {
        let got = run(a, b);
        assert_ne!(got.interiors, Interiors::Disjoint, "{got:?}");
        assert_eq!(got.meets(1e-9), Some(true), "{got:?}");
    }
}
