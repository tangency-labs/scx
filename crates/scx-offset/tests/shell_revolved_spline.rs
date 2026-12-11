// Written for solidcorex. Apache-2.0.
//! The pin's `shell_a_body_revolved_from_one_spline_from_the_axis_back_to_it` (#28697, row
//! PF3015): the degree-5 Bezier `(0, 0), (10, 0), (24, 30), (26, 90), (10, 150), (0, 180)`
//! revolved a whole turn about the axis as one face, from a smooth nose at `y = 0` to a sharp
//! tip at `y = 180`, shelled closed with walls 2 and 0.5. The cavity is the offset profile
//! from `(0, d)` to where it crosses the axis short of the tip; the expected walls are the
//! body less the cavity, each `pi ∫ r^2 dy`, by adaptive quadrature to 1e-13 (the pin PR's
//! table). The pin measured within 2.7e-8 of them; scx within 5e-10 (the meridian's fit).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Turn;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// The Bezier and the axis back, turned about the profile's `y` axis.
fn spindle() -> Brep {
    let d = Document::default();
    let pts = [
        (0.0, 0.0),
        (10.0, 0.0),
        (24.0, 30.0),
        (26.0, 90.0),
        (10.0, 150.0),
        (0.0, 180.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let profile = vec![
        Segment::bezier(&pts).unwrap(),
        Segment::line(Point2::new(0.0, 180.0), Point2::new(0.0, 0.0)),
    ];
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(profile, vec![], d.resolution()).unwrap();
    scx_make::revolve(&region, &frame, Turn::Full, &mut PlainCx::new().cx(&d))
        .unwrap()
        .body
}

#[test]
fn a_body_revolved_from_one_spline_from_the_axis_back_to_it_shells() {
    let b = spindle();
    assert_eq!(b.faces().len(), 1);
    // The body, pi ∫ r^2 dy along the Bezier (the pin PR's 114905.08514808).
    let body = vol(&b);
    assert!((body - 114_905.085_148_08).abs() <= 1e-9 * body, "{body}");
    assert!(PI * 26.0 * 26.0 * 180.0 > body);
    for (wall, want) in [(2.0, 28_161.276_840_144_725), (0.5, 7_487.506_530_504_761)] {
        let made = with_cx(|cx| shell(&b, &[], Length::from_mm(-wall), Join::Extend, cx))
            .unwrap()
            .body;
        let v = vol(&made);
        assert!(
            (v - want).abs() <= 1e-8 * want,
            "wall {wall}: {v} != {want} ({:e})",
            (v - want) / want
        );
        assert_eq!(made.faces().len(), 2, "wall {wall}");
        let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "wall {wall}");
    }
}
