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
//!
//! The ignored tests are refused today with two different defects. No turned pair was seen to
//! give a wrong volume.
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
                if solids != 1 || (got - want).abs() > slack {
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
/// that cap still crosses the ball twice, and the stretch between the crossings is not recorded as
/// lying on the ball (`crossing_runs`), so the pieces inside and outside the ball are joined across
/// it.
#[test]
#[ignore = "BO-defect: Defect(Seeds), an edge through a cap reduced to a touch is not read as lying on the ball"]
fn a_cube_turned_until_its_bottom_cuts_a_cap_thinner_than_the_resolution_combines_with_the_ball() {
    all_three_hold(Poles::Open, [1.0, 0.0], 1e-3);
}

/// The same defect with the touch off the cube's bottom face, so that the pair of faces keeps
/// neither a section nor a touch.
#[test]
#[ignore = "BO-defect: Defect(Seeds), as the cap above, with the touch outside the cube's face"]
fn a_cube_turned_until_its_bottom_plane_touches_the_ball_beside_the_face_combines_with_the_ball() {
    all_three_hold(Poles::Open, [0.6, 0.8], 1e-4);
}

/// The ball's seam lies in the cube's side face y = 0 and its poles are at the ends of the edge.
/// Only the subtraction fails. It opens the touch with the bottom plane into a circle where the
/// two part by the zone (`mouth`), and that circle cuts the seam 4.5e-3 from the pole. The stretch
/// of the seam from the pole to the cut is read as running along the cube's bottom edge, as its far
/// end is within the coincidence of that edge (`on_rim`), but the merge holds that end on the bottom
/// face alone. The edge is not cut there, so it has no piece between the same two points
/// (`Build::shared`). With the stretch not read along the edge the subtraction ends in
/// `Defect(Build)` instead: a second fault stands behind this one.
#[test]
#[ignore = "BO-defect: Defect(Piece) in the subtraction, a seam's stretch read along an edge that is not cut at its end"]
fn a_cube_turned_by_a_billionth_combines_with_a_ball_whose_seam_lies_in_its_face() {
    all_three_hold(Poles::OnTheEdge, [-0.6, 0.8], 1e-9);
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

/// The same pair under the full check. The spline fitted in the meridian's place keeps its
/// distance from the circle but bends too tightly on its way round the pole: a radius of 3e-6
/// where the check asks 1.1e-4.
#[test]
#[ignore = "BO-defect: TrimShape Sharp, a circle fitted beside the ball's pole bends too tightly there"]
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
