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

/// Raises a Bezier's degree by one (`Segment::bezier` takes degree 4 and up).
fn elevate(p: &[Point2]) -> Vec<Point2> {
    let n = p.len() - 1;
    let mut q = vec![p[0]];
    for i in 1..=n {
        let a = i as f64 / (n + 1) as f64;
        q.push(Point2::new(
            a * p[i - 1].x + (1.0 - a) * p[i].x,
            a * p[i - 1].y + (1.0 - a) * p[i].y,
        ));
    }
    q.push(p[n]);
    q
}

/// The Bezier through `pts`, from the axis back to it, and the axis back, turned about the
/// profile's `y` axis.
fn revolved(pts: &[(f64, f64)]) -> Brep {
    let d = Document::default();
    let mut pts: Vec<Point2> = pts.iter().map(|&(x, y)| Point2::new(x, y)).collect();
    while pts.len() < 5 {
        pts = elevate(&pts);
    }
    let (first, last) = (pts[0], pts[pts.len() - 1]);
    let profile = vec![Segment::bezier(&pts).unwrap(), Segment::line(last, first)];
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

/// The pin PR's spindle.
fn spindle() -> Brep {
    revolved(&[
        (0.0, 0.0),
        (10.0, 0.0),
        (24.0, 30.0),
        (26.0, 90.0),
        (10.0, 150.0),
        (0.0, 180.0),
    ])
}

/// Shells `b` closed inward by each wall and checks the walls' volumes against `want`, two
/// faces, Full check Solid.
fn shells_to(b: &Brep, walls: &[(f64, f64)]) {
    assert_eq!(b.faces().len(), 1);
    for &(wall, want) in walls {
        let made = with_cx(|cx| shell(b, &[], Length::from_mm(-wall), Join::Extend, cx))
            .unwrap_or_else(|e| panic!("wall {wall}: {e:?}"))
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

#[test]
fn a_body_revolved_from_one_spline_from_the_axis_back_to_it_shells() {
    let b = spindle();
    assert_eq!(b.faces().len(), 1);
    // The body, pi ∫ r^2 dy along the Bezier (the pin PR's 114905.08514808).
    let body = vol(&b);
    assert!((body - 114_905.085_148_08).abs() <= 1e-9 * body, "{body}");
    assert!(PI * 26.0 * 26.0 * 180.0 > body);
    shells_to(
        &b,
        &[(2.0, 28_161.276_840_144_725), (0.5, 7_487.506_530_504_761)],
    );
}

// shell-review-1 F1: the side of a new surface is never read at a pole. Each of these was
// reversed inside out when the side was read at the tip, where the cut offset's pole stands
// a cut's gap off the axis and its normal is noise. The walls are the body less the cavity,
// `pi ∫ r^2 dy` by Gauss-Legendre quadrature (20 points x 3000 panels) on the exact offset.

/// The spindle with a blunter nose, `P1 = (20, 0)`.
#[test]
fn a_blunt_nosed_spindle_shells_with_its_side_read_off_the_poles() {
    let b = revolved(&[
        (0.0, 0.0),
        (20.0, 0.0),
        (24.0, 30.0),
        (26.0, 90.0),
        (10.0, 150.0),
        (0.0, 180.0),
    ]);
    shells_to(&b, &[(2.0, 31_505.005_073_504), (3.0, 45_459.759_136_817)]);
}

/// A degree-7 spindle with a waist.
#[test]
fn a_waisted_spindle_shells_with_its_side_read_off_the_poles() {
    let b = revolved(&[
        (0.0, 0.0),
        (12.0, 0.0),
        (12.0, 40.0),
        (2.0, 70.0),
        (2.0, 110.0),
        (12.0, 140.0),
        (12.0, 170.0),
        (0.0, 180.0),
    ]);
    shells_to(&b, &[(1.0, 7_334.181_581_384)]);
}

/// A lemon, a cubic from a sharp apex to a sharp apex: its offset is cut short of both.
#[test]
fn a_lemon_from_an_apex_to_an_apex_shells() {
    let b = revolved(&[(0.0, 0.0), (20.0, 40.0), (20.0, 140.0), (0.0, 180.0)]);
    shells_to(&b, &[(2.0, 22_079.756_993_221), (0.5, 5_951.157_518_711)]);
}
