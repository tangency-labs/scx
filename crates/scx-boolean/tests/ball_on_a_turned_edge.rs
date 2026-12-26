// Written for solidcorex. Apache-2.0.
//! A ball centred on a cube's edge, the cube turned by a hair about the edge's lower end.
//!
//! The ball has radius 1 and its centre at (0, 0, 1). The cube has side 2 and a corner at the
//! origin, so the ball's centre is the middle of the cube's edge along z, and the ball touches the
//! cube's bottom and top planes at the ends of that edge. The cube is then turned by a small angle
//! `a` about an axis `k` through the origin.
//!
//! The volumes are judged against a closed form. Unturned, the two share a quarter of the ball,
//! pi/3. For `k` in the plane z = 0, turning the cube moves the ball's centre, seen from the cube,
//! by `a (-ky, kx)` in x and y to first order. Each of the two side faces cuts the ball in half a
//! disc of area pi/2, so the shared volume grows by `a (kx - ky) pi/2`. What is left out is under
//! `2 a^2`: the product of the two shifts, at most `a^2 / 2`, counted over a chord of length 2,
//! and terms of higher order (the caps cut by the bottom and top planes are of order `a^4`).
#![allow(
    clippy::disallowed_methods, // the closed form and the turn; the tested paths use fmath
    clippy::unwrap_used,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, check};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

/// The ball's frame, which places its poles and its seam.
#[derive(Clone, Copy, Debug)]
enum Poles {
    /// Both poles away from every face of the cube.
    Open,
    /// The poles at the ends of the cube's edge, the seam in the cube's side face y = 0.
    OnTheEdge,
}

fn ball(poles: Poles) -> Brep {
    let (z, x) = match poles {
        Poles::Open => (Vec3::new(0.36, 0.48, 0.8), Vec3::new(0.8, -0.6, 0.0)),
        Poles::OnTheEdge => (Vec3::Z, Vec3::X),
    };
    let at = Frame::new(Point3::new(0.0, 0.0, 1.0), z, x).unwrap();
    made::sphere(&at, Length::from_mm(1.0), &Document::default())
        .unwrap()
        .body
}

/// The cube turned by `a` about the unit axis `(kx, ky, 0)`.
fn cube([kx, ky]: [f64; 2], a: f64) -> Brep {
    let (s, c) = a.sin_cos();
    // Rodrigues' formula for the images of z and x.
    let z = Vec3::new(ky * s, -kx * s, c);
    let x = Vec3::new(c + kx * kx * (1.0 - c), kx * ky * (1.0 - c), -ky * s);
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), z, x).unwrap();
    made::block(&at, [Length::from_mm(2.0); 3], &Document::default())
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Union, intersection and cube less ball are each one solid of the closed form's volume. All
/// three are tried before the test fails, so its message names each one that does not hold.
fn all_three_hold(poles: Poles, axis: [f64; 2], a: f64) {
    judge(poles, axis, a, false);
}

/// [`all_three_hold`], and the full check finds nothing in any of the three.
fn all_three_hold_and_check_clean(poles: Poles, axis: [f64; 2], a: f64) {
    judge(poles, axis, a, true);
}

fn judge(poles: Poles, axis: [f64; 2], a: f64, checked: bool) {
    let (cube, ball) = (cube(axis, a), ball(poles));
    let shared = PI / 3.0 + a * (axis[0] - axis[1]) * PI / 2.0;
    let slack = 2.0 * a * a + 1e-9;
    let mut wrong = Vec::new();
    for (op, want) in [
        (BooleanOp::Union, 8.0 + 4.0 * PI / 3.0 - shared),
        (BooleanOp::Intersect, shared),
        (BooleanOp::Subtract, 8.0 - shared),
    ] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match boolean(&cube, &ball, op, &mut cx) {
            Err(e) => wrong.push(format!("{op:?}: {e:?}")),
            Ok(done) => {
                let solids = done.body.regions().filter(|r| r.is_solid()).count();
                let got = volume(&done.body);
                if solids != 1 || !got.is_finite() || (got - want).abs() > slack {
                    wrong.push(format!(
                        "{op:?}: {solids} solids, volume {got}, want {want}"
                    ));
                }
                if checked {
                    let found = check(&done.body, &mut cx, Scope::Full).unwrap();
                    if !found.is_clean() {
                        wrong.push(format!("{op:?}: {:?} {:?}", found.list, found.undecided));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "poles {poles:?}, axis {axis:?}, angle {a:e}:\n{}",
        wrong.join("\n")
    );
}

/// The control: the same pairs unturned, and three turned ones that none of the defects reaches.
#[test]
fn a_ball_on_the_edge_of_a_cube_that_is_square_to_it_or_nearly_so_combines_with_it() {
    all_three_hold(Poles::Open, [1.0, 0.0], 0.0);
    all_three_hold(Poles::OnTheEdge, [1.0, 0.0], 0.0);
    all_three_hold(Poles::Open, [1.0, 0.0], 1e-6);
    all_three_hold(Poles::Open, [0.6, 0.8], 1e-6);
    all_three_hold(Poles::OnTheEdge, [-0.6, -0.8], 1e-9);
}

/// The cube's bottom plane cuts a cap about `a^2 / 2` deep from the ball, far below the
/// coincidence, and the pair is answered as one touch with no section. The bottom edge through
/// that cap still crosses the ball twice: the stretch between the crossings lies on the ball, and
/// parts the pieces inside it from those outside. Where it did not, all three were `Defect(Seeds)`.
#[test]
fn a_cube_turned_until_its_bottom_cuts_a_cap_thinner_than_the_resolution_combines_with_the_ball() {
    all_three_hold(Poles::Open, [1.0, 0.0], 1e-3);
}

/// The same with the touch off the cube's bottom face, so that the pair of faces keeps
/// neither a section nor a touch.
#[test]
fn a_cube_turned_until_its_bottom_plane_touches_the_ball_beside_the_face_combines_with_the_ball() {
    all_three_hold(Poles::Open, [0.6, 0.8], 1e-4);
}

/// The ball's seam lies in the cube's side face y = 0 and its poles are at the ends of the edge.
/// Which way the cube is turned says on which side of the cube's corner the ball touches the bottom
/// plane, by a billionth: inside the face, past one of its edges, or past both. The touch is at the
/// corner each time, so no wall is opened there (`mouth`). Past both edges it was, by a circle that
/// cut the seam 4.5e-3 from the pole beside the bottom's edge, and the subtraction ended in
/// `Defect(Piece)`.
#[test]
fn a_cube_turned_by_a_billionth_combines_with_a_ball_whose_seam_lies_in_its_face() {
    for axis in [[-0.6, 0.8], [-0.6, -0.8], [0.6, 0.8], [0.6, -0.8]] {
        for a in [1e-9, 1e-8, 1e-7, 1e-6, 3e-6] {
            all_three_hold_and_check_clean(Poles::OnTheEdge, axis, a);
        }
    }
}

/// The cube's upper corner stands 2e-5 from the ball's upper pole: past the coincidence, so the
/// merge keeps the two apart, but the sections that end at the corner pass 1.2e-5 and 1.6e-5 beside
/// the pole. A circle that close is within the edge's reach and the zone of a meridian
/// (`near_form`), but as one its end lifts to a point 1.6e-5 from the corner and at another angle
/// round the pole: the ball's loop, closed in space, would be open in uv
/// (`pcurve_pole_needs_edge`). The writer fits such a circle instead.
#[test]
fn a_cube_turned_by_the_resolution_combines_with_a_ball_whose_poles_are_on_its_edge() {
    all_three_hold(Poles::OnTheEdge, [-0.6, -0.8], 1e-5);
}

/// The same pair under the full check, which asks a radius of at least 1.1e-4 of the spline fitted
/// in the meridian's place, on its way round the pole and where it leaves the opposite one.
#[test]
fn a_cube_turned_by_the_resolution_and_a_ball_whose_poles_are_on_its_edge_check_clean() {
    all_three_hold_and_check_clean(Poles::OnTheEdge, [-0.6, -0.8], 1e-5);
}

/// The cube's upper corner stands near enough to the ball's upper pole for the merge to take the
/// two for one vertex, halfway between them. The sections that end there stop short of the pole,
/// one of them outside the coincidence, yet they end at the pole's vertex: each is written as the
/// meridian that ends on the pole, and the collapsed edge there closes the loop. A circle fitted
/// in its place would stop beside the pole and leave the loop open.
#[test]
fn a_cube_whose_corner_is_merged_with_the_balls_pole_combines_with_the_ball() {
    all_three_hold_and_check_clean(Poles::OnTheEdge, [0.6, 0.8], 6e-6);
}

/// The pair turned by the resolution with the ball's seam towards -y and -x, near the origin and 1e4 off
/// it, under both proof modes and with either body first: the closed form's volume, and clean.
#[test]
fn the_turned_cube_combines_with_the_balls_seam_outside_it_and_far_from_the_origin() {
    use scx_brep::op::Proofs;
    let (kx, ky, a) = (-0.6, -0.8, 1e-5_f64);
    let shared = PI / 3.0 + a * (kx - ky) * PI / 2.0;
    let ball_volume = 4.0 * PI / 3.0;
    for (seam, off, proofs) in [
        (-Vec3::Y, 0.0, Proofs::Sample),
        (-Vec3::X, 1e4, Proofs::Prove),
    ] {
        let doc = Document::default();
        let at = |x, z| Point3::new(off + x, 0.0, z);
        let (s, c) = a.sin_cos();
        let z = Vec3::new(ky * s, -kx * s, c);
        let x = Vec3::new(c + kx * kx * (1.0 - c), kx * ky * (1.0 - c), -ky * s);
        let mm = Length::from_mm;
        let low = Frame::new(at(0.0, 0.0), z, x).unwrap();
        let cube = made::block(&low, [mm(2.0); 3], &doc).unwrap().body;
        let middle = Frame::new(at(0.0, 1.0), Vec3::Z, seam).unwrap();
        let ball = made::sphere(&middle, mm(1.0), &doc).unwrap().body;
        for (first, second, op, want) in [
            (&cube, &ball, BooleanOp::Union, 8.0 + ball_volume - shared),
            (&ball, &cube, BooleanOp::Intersect, shared),
            (&cube, &ball, BooleanOp::Subtract, 8.0 - shared),
            (&ball, &cube, BooleanOp::Subtract, ball_volume - shared),
        ] {
            let mut settings = Settings::new();
            settings.proofs = proofs;
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let case = format!("seam {seam:?}, {off} off, {op:?}");
            let body = boolean(first, second, op, &mut cx)
                .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                .body;
            let report = check(&body, &mut cx, Scope::Full).unwrap();
            assert!(
                report.is_clean() && report.undecided.is_empty(),
                "{case}: {:?} {:?}",
                report.list,
                report.undecided
            );
            let got = scx_mass::volume(
                &body,
                RelAccuracy::new(1e-9).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &stop,
            )
            .unwrap()
            .value;
            assert!((got - want).abs() < 1e-7, "{case}: {got} for {want}");
        }
    }
}

/// The cube turned by a hundredth and the ball held as a net, with either body first and under both
/// proof modes: right and clean. The cube's low face cuts a cap a hundredth in radius off the ball,
/// and its circle, a traced curve here, runs into the pole at a slant, so the trim there turns from
/// the meridian it is held to onto the circle. Cut at the traced curve's first knot past the pole,
/// it had 4e-6 to 5e-6 of a parameter for that turn, and the check called it sharp: at the first
/// seam where the two pieces met at a corner there, at the others where they were held to one
/// direction.
///
/// The volumes shared are integrals over the ball's sections square to the cube's upright edge.
#[test]
fn a_cube_turned_by_a_hundredth_combines_with_a_ball_held_as_a_net() {
    use scx_brep::op::Proofs;
    let doc = Document::default();
    let mm = Length::from_mm;
    let ball_volume = 4.0 * PI / 3.0;
    let slant = Vec3::new(f64::cos(3.5), f64::sin(3.5), 0.0);
    for (axis, seam, shared) in [
        ([-0.6, -0.8], slant, 1.050_242_940_7),
        ([-0.6, -0.8], Vec3::X, 1.050_242_940_7),
        ([0.6, 0.8], Vec3::Y, 1.043_960_170_6),
    ] {
        let cube = cube(axis, 1e-2);
        let middle = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, seam).unwrap();
        let ball = made::sphere(&middle, mm(1.0), &doc).unwrap().body;
        let ball = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (first, second, op, want) in [
                (&cube, &ball, BooleanOp::Union, 8.0 + ball_volume - shared),
                (&ball, &cube, BooleanOp::Union, 8.0 + ball_volume - shared),
                (&cube, &ball, BooleanOp::Intersect, shared),
                (&ball, &cube, BooleanOp::Intersect, shared),
                (&cube, &ball, BooleanOp::Subtract, 8.0 - shared),
                (&ball, &cube, BooleanOp::Subtract, ball_volume - shared),
            ] {
                let mut settings = Settings::new();
                settings.proofs = proofs;
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let case = format!("axis {axis:?} seam {seam:?} {proofs:?} {op:?}");
                let body = boolean(first, second, op, &mut cx)
                    .unwrap_or_else(|e| panic!("{case}: {e:?}"))
                    .body;
                let report = check(&body, &mut cx, Scope::Full).unwrap();
                assert!(
                    report.is_clean() && report.undecided.is_empty(),
                    "{case}: {:?} {:?}",
                    report.list,
                    report.undecided
                );
                let got = volume(&body);
                assert!((got - want).abs() < 1e-8, "{case}: {got} for {want}");
            }
        }
    }
}
