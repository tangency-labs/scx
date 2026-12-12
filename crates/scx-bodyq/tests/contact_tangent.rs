// Written for solidcorex. Apache-2.0.
//! `contact` where a cylinder lies on a plate along a line (PF2999, SolidCraft's tangent
//! repro): the boundaries are tangent along the cylinder's lowest line, so the gap is the
//! rod's height over the plate less its radius, exactly; the cylinder is stored as its
//! analytic form and as its rational NURBS image, at three scales.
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

/// A plate `20 r` square and `r` thick whose top is the plane `z = 0`.
fn plate(r: f64) -> Brep {
    let f = Frame::new(
        Point3::new(-10.0 * r, -10.0 * r, -r),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&f, [mm(20.0 * r), mm(20.0 * r), mm(r)], &doc())
        .unwrap()
        .body
}

/// A rod of radius `r` and length `8 r` along the x axis, its axis `r + lift` over the
/// plane `z = 0`; with `nurbs`, its wall is stored as the wall's rational NURBS image.
fn rod(r: f64, lift: f64, nurbs: bool) -> Brep {
    let f = Frame::new(
        Point3::new(-4.0 * r, 0.0, r + lift),
        Vec3::new(1.0, 0.0, 0.0),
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
    let body = draft.finish(&doc()).map_err(|u| u.cause).unwrap().0;
    assert!(
        body.faces()
            .any(|f| matches!(f.surface(), Surface::Nurbs(_))),
        "the wall is NURBS"
    );
    body
}

/// The most work any of these takes: the search from a plate cell's centre crawled toward
/// the line for about 100,000 units before the crawl took the line search (PF2999).
const MOST: u64 = 10_000;

/// The contact at `aim`, its work asserted under [`MOST`].
fn run(a: &Brep, b: &Brep, aim: Aim) -> Contact {
    let mut budget = Budget::new(1_000_000);
    let c = contact(a, b, aim, &mut budget, &Stop::new()).unwrap();
    assert!(budget.used() < MOST, "{} units: {c:?}", budget.used());
    c
}

/// The rod lying on the plate (`lift` 0) or `lift` over it, asked either way round: at
/// `Against(1e-9)` they meet exactly when the lift is 0, with interiors disjoint; at
/// `Width(1e-9)` the bracket holds the lift and its witness is two boundary points no
/// farther apart than its upper end.
fn lies_on(r: f64, lift: f64, nurbs: bool) {
    let (p, c) = (plate(r), rod(r, lift, nurbs));
    // the gap as the coordinates hold it
    let lift = (r + lift) - r;
    for (a, b) in [(&p, &c), (&c, &p)] {
        let got = run(a, b, Aim::Against(1e-9));
        assert_eq!(got.meets(1e-9), Some(lift <= 1e-9), "{got:?}");
        assert_eq!(got.interiors, Interiors::Disjoint, "{got:?}");
        let got = run(a, b, Aim::Width(1e-9));
        let g = got.closest.gap;
        assert!(
            g.lower() <= lift && lift <= g.upper() && g.width() <= 1e-9,
            "{lift} not in {got:?}"
        );
        let w = got.closest.witness.expect("a witness");
        assert!(
            w.a.point.distance(w.b.point) <= g.upper() * (1.0 + 1e-12) + 1e-15,
            "{got:?}"
        );
    }
}

#[test]
fn a_rod_lying_on_a_plate_meets_it_along_a_line() {
    lies_on(1.0, 0.0, false);
}

#[test]
fn a_nurbs_rod_lying_on_a_plate_meets_it_along_a_line() {
    lies_on(1.0, 0.0, true);
}

#[test]
fn a_rod_lying_on_a_plate_meets_it_at_any_scale() {
    for r in [1e-3, 1e3] {
        lies_on(r, 0.0, false);
        lies_on(r, 0.0, true);
    }
}

#[test]
fn a_rod_a_micron_over_a_plate_is_a_micron_from_it() {
    lies_on(1.0, 1e-6, false);
    lies_on(1.0, 1e-6, true);
}
