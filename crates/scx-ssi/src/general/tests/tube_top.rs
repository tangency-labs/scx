// Written for solidcorex. Apache-2.0.
//! A boss's side against a rim round's tube, the crossing rising to the tube's top (row
//! PF1556): the round runs about a drum's top edge (a torus of major radius 49.5, minor 0.5,
//! its top at z = 40) beside a boss of radius 5.5 flush with the drum's top, so the boss's
//! side crosses the tube and touches its top circle where it meets the drum's top. On the
//! torus's NURBS image the top is the `v` knot line 0.25, where the image is only once
//! differentiable, and the crossing's `v` is greatest there. The surfaces and boxes are
//! those of `16654-fillet-drum-rim-beside-a-boss-flush-with-its-top-r0-5` call 12.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface, Torus};

use scx_nurbs::Approach;

use super::super::{CurveBound, OnSurface, Traced, in_closed_form, intersect};

fn tube() -> Surface {
    let frame = Frame::new(
        Point3::new(0.0, -1.0658141036401503e-14, 39.49999999999999),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Surface::Torus(
        Torus::new(
            frame,
            Length::from_mm(49.50000000000001),
            Length::from_mm(0.5),
            Sense::Forward,
        )
        .unwrap(),
    )
}

fn boss() -> Surface {
    let frame = Frame::new(
        Point3::new(19.629557382875255, 51.37782086613257, 28.000000000000004),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.8178681931579775, 0.5754056122601736, -0.0),
    )
    .unwrap();
    Surface::Cylinder(
        Cylinder::new(frame, Length::from_mm(5.499999999999999), Sense::Forward).unwrap(),
    )
}

/// The crossing of the tube over `ae` and the boss over `be`, traced at the round's
/// resolution and approximation bound.
fn traced(ae: Extent2d, be: Extent2d) -> Traced {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let t = intersect(
        &tube(),
        &ae,
        &boss(),
        &be,
        [Accuracy::ZERO; 2],
        res,
        Length::from_mm(5e-6),
        &mut budget,
        &stop,
    )
    .unwrap();
    assert!(!t.branches.is_empty());
    t
}

/// The certificates' largest bound.
fn bound(t: &Traced) -> f64 {
    t.branches
        .iter()
        .map(|b| {
            let CurveBound::ToIntersection(c) = b.certificate.curve else {
                panic!("a traced curve")
            };
            b.certificate
                .on_surface
                .iter()
                .map(|o| match o {
                    OnSurface::Within(l) => l.mm(),
                    OnSurface::Exact => 0.0,
                })
                .fold(c.mm(), f64::max)
        })
        .fold(0.0, f64::max)
}

fn bx(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The boss's side's box on face 5.
fn side() -> Extent2d {
    bx(
        17.099106800757845,
        -3.0000010000000055,
        38.04920246723374,
        15.000001000000005,
    )
}

/// The crossing touches the knot line at its greatest `v`: a vertex is put at the touch
/// (on the tube's top circle, z = 40), where main limited the velocity of the vertex next to it to
/// none, whose tangent defect (`1.6e-2`) the residual's end terms carried into every span it
/// ended. Over the round's last three tenths by face 5 the certificate is within the
/// approximation bound.
#[test]
fn a_crossing_touching_a_knot_line_at_its_extreme_has_a_vertex_there() {
    let t = traced(
        bx(
            0.1490439595857578,
            -0.06250102086645137,
            0.19746286542302974,
            0.3125011043322719,
        ),
        side(),
    );
    // The angle about the tube's circle from its top.
    let off_top = |p: [f64; 3]| {
        let rho = scx_num::fmath::hypot(p[0], p[1]);
        (scx_num::fmath::atan2(p[2] - 39.49999999999999, rho - 49.50000000000001)
            - core::f64::consts::FRAC_PI_2)
            .abs()
    };
    let nearest = t
        .branches
        .iter()
        .flat_map(|b| {
            b.curve
                .knot_vector()
                .breakpoints()
                .map(|(s, _)| b.curve.point(s, Approach::Above).unwrap())
                .collect::<Vec<_>>()
        })
        .map(off_top)
        .fold(f64::INFINITY, f64::min);
    assert!(nearest <= 1e-9, "no vertex on the top: nearest {nearest:e}");
    let b = bound(&t);
    assert!(b <= 5e-6, "bound {b:e}");
}

/// The march aims its spans at the caller's bound (`within`, 5e-6) rather than its own bar
/// (4 coincidences, 4e-5), so the certificate is within the bound whatever box the crossing
/// is traced over (row PF1556). Before, depth-0 spans over the face's last tenth and over
/// face 3's box were kept at 2.05e-5 and 2.34e-5, and which spans passed depended on where
/// the seeds fell.
#[test]
fn a_crossing_s_certificate_is_within_the_callers_bound_in_any_box() {
    let (v0, v1) = (-0.06250102086645137, 0.3125011043322719);
    let other = bx(
        -5.14769841298678,
        -3.0000010000000055,
        25.738488064933822,
        15.000001000000005,
    );
    for (ae, be) in [
        // the round's last tenth by face 5, its box, and its last three tenths
        (bx(0.17013429969072086, v0, 0.19324479740203712, v1), side()),
        (bx(0.07632303935091597, v0, 0.2120070494699981, v1), side()),
        (bx(0.1490439595857578, v0, 0.19746286542302974, v1), side()),
        // by face 3
        (
            bx(
                0.14416504512079084,
                -0.06250102643261568,
                1.1441650451207908,
                0.3125011321631086,
            ),
            other,
        ),
    ] {
        let b = bound(&traced(ae, be));
        assert!(b <= 5e-6, "box {ae:?}: bound {b:e}");
    }
}

/// The tube and the boss beside it, on parallel axes off the tube's, are a pair the
/// intersector answers in closed form either way round (row PF1826: the check asks such a
/// pair whole); a cylinder on the tube's own axis is not this form's, nor is a plane.
#[test]
fn a_tube_and_a_cylinder_beside_it_are_in_closed_form() {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let within = Length::from_mm(6.25e-7);
    let all = bx(0.0, 0.0, 1.0, 1.0);
    assert!(in_closed_form(&tube(), &all, &boss(), &all, res, within));
    assert!(in_closed_form(&boss(), &all, &tube(), &all, res, within));
    let drum = Surface::Cylinder(
        Cylinder::new(
            Frame::new(
                Point3::ORIGIN,
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            Length::from_mm(50.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    assert!(!in_closed_form(&tube(), &all, &drum, &all, res, within));
    let top = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
    assert!(!in_closed_form(&tube(), &all, &top, &all, res, within));
}
