// Written for solidcorex. Apache-2.0.
//! SolidCraft's sheet-metal cut tests (PF3018 batch B7), restated as the booleans under them.
//! SolidCraft cuts a sheet "as its shadow": the boolean on the folded body, read back as a
//! cut-out of the flat, then refolded, so its tests weigh what the flat loses. That reading
//! is the app's; the kernel's part is the boolean itself, and here each is judged against
//! its own truth: the volume the tool and the sheet share, by a quadrature of a closed form
//! (smooth after substitution, to about 1e-12), and a Full check. The bodies are SolidCraft's:
//! a 100 x 60 x 2 plate, a half roll (r 48 to 50, 40 long), the plate with a 30 high flange
//! on an inside radius 10 (`wide_bend`), and a 2.5 plate with a 20 high flange on an inside
//! radius 2.5 (`plate_with_flange`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};
use scx_num::fmath;

use scx_boolean::BooleanOp;
use scx_brep::Brep;
use scx_num::frame::{Frame, Sense};
use scx_testkit::bodies::made::Segment;

use crate::sc::{clean, cuboid, frame, near, p, prism, quad, rod, run, volume};

/// The sheets' thickness in `sheet_surface_cut_tests.rs`.
const T: f64 = 2.0;

/// `f(t)` over `t` from `-pi/2` to `pi/2`, with breaks at `extra` (ascending, inside).
fn over_half_turn(f: impl Fn(f64) -> f64, extra: &[f64]) -> f64 {
    let mut breaks = vec![-FRAC_PI_2];
    breaks.extend_from_slice(extra);
    breaks.push(FRAC_PI_2);
    quad(f, &breaks, 400)
}

/// `body` less `tool`: one solid, Full-clean; the volume it lost.
fn removed(body: &Brep, tool: &Brep, what: &str) -> f64 {
    let res = run(body, tool, BooleanOp::Subtract);
    clean(&res, 1, what);
    volume(body) - volume(&res)
}

/// The half roll: the annulus r 48 to 50 over y >= 0, z 0 to 40.
fn half_roll() -> Brep {
    let o = p(0.0, 0.0);
    let roll = prism(
        vec![
            Segment::arc(o, p(50.0, 0.0), p(-50.0, 0.0), Sense::Forward),
            Segment::line(p(-50.0, 0.0), p(-48.0, 0.0)),
            Segment::arc(o, p(-48.0, 0.0), p(48.0, 0.0), Sense::Reversed),
            Segment::line(p(48.0, 0.0), p(50.0, 0.0)),
        ],
        vec![],
        &Frame::WORLD,
        0.0,
        40.0,
    );
    let v = PI * (50.0 * 50.0 - 48.0 * 48.0) / 2.0 * 40.0;
    near(volume(&roll), v, 1e-10, "half roll");
    roll
}

/// The area two discs share: radii `a` and `b`, centres `d` apart.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    if a <= 0.0 || d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b) * a.min(b);
    }
    let ca = ((d * d + a * a - b * b) / (2.0 * d * a)).clamp(-1.0, 1.0);
    let cb = ((d * d + b * b - a * a) / (2.0 * d * b)).clamp(-1.0, 1.0);
    let k = ((-d + a + b) * (d + a - b) * (d - a + b) * (d + a + b))
        .max(0.0)
        .sqrt();
    a * a * fmath::acos(ca) + b * b * fmath::acos(cb) - 0.5 * k
}

/// The volume a ball of radius `r` shares with the roll's metal (the axis is the roll's, the
/// centre `d` from it, square to it): by heights `z = r sin t`, the lens of its section
/// with the r 50 disc less the lens with the r 48 disc.
fn ball_in_roll(r: f64, d: f64) -> f64 {
    let kinks: Vec<f64> = [(d - 50.0).abs(), (d - 48.0).abs()]
        .iter()
        .filter(|&&k| k > 0.0 && k < r)
        .flat_map(|&k| {
            let t = fmath::acos(k / r);
            [-t, t]
        })
        .collect();
    let mut kinks = kinks;
    kinks.sort_by(f64::total_cmp);
    over_half_turn(
        |t| {
            let rho = r * fmath::cos(t);
            (lens(rho, 50.0, d) - lens(rho, 48.0, d)) * r * fmath::cos(t)
        },
        &kinks,
    )
}

fn ball_through_roll(d: f64) {
    let roll = half_roll();
    let ball = scx_testkit::bodies::made::sphere(
        &frame([0.0, d, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        crate::sc::mm(6.0),
        &scx_brep::Document::default(),
    )
    .unwrap()
    .body;
    let what = format!("ball {d} from the axis");
    let want = ball_in_roll(6.0, d);
    near(removed(&roll, &ball, &what), want, 1e-8, &what);
}

/// SolidCraft's `a_ball_through_a_roll_is_cut_where_it_turns_edge_on`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`): a ball (r 6) centred 49 from the
/// half roll's axis, in its metal, crossing both faces.
#[test]
fn a_ball_through_a_roll_is_cut_where_it_turns_edge_on() {
    ball_through_roll(49.0);
}

/// SolidCraft's `a_ball_centred_on_a_rolls_face_is_cut_where_it_turns_edge_on`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`): the ball centred on the roll's
/// outside face.
#[test]
#[ignore = "PF3054: Full check leaves two radial orders undecided (volume exact)"]
fn a_ball_centred_on_a_rolls_face_is_cut_where_it_turns_edge_on() {
    ball_through_roll(50.0);
}

/// SolidCraft's `a_ball_stepped_through_a_rolls_face_is_cut_alike_either_side`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`): the ball's centre stepped through
/// the outside face, 2e-4 and 1e-4 inside it, on it and 1e-2 outside (SolidCraft notes the
/// pin's boolean refuses one of these steps). On the face is the test above; 2e-4 inside is
/// the one below.
#[test]
fn a_ball_stepped_through_a_rolls_face_is_cut_alike_either_side() {
    for off in [-1e-4, 1e-2] {
        ball_through_roll(50.0 + off);
    }
}

/// The step 2e-4 inside the face of the test above. The loop of the ball's edge closes
/// where a refitted arc's solved end meets a traced arc's node 3.1e-7 apart; closed at the
/// short piece's start it read a 4 degree kink once turned to start at the seam vertex there
/// (row PF3055).
#[test]
fn a_ball_just_inside_a_rolls_face_is_cut_alike() {
    ball_through_roll(50.0 - 2e-4);
}

/// SolidCraft's `a_hole_drilled_through_a_roll_is_cut_as_its_shadow`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`): a drill (r 5) along y through the
/// top of the half roll, about x 0, z 20: at each x across it the metal runs from
/// sqrt(48^2 - x^2) to sqrt(50^2 - x^2), over the drill's chord.
#[test]
fn a_hole_drilled_through_a_roll_is_cut_as_its_shadow() {
    let r = 5.0;
    let want = over_half_turn(
        |t| {
            let x = r * fmath::sin(t);
            let chord = 2.0 * r * fmath::cos(t);
            chord * ((2500.0 - x * x).sqrt() - (2304.0 - x * x).sqrt()) * r * fmath::cos(t)
        },
        &[],
    );
    let drill = rod([0.0, 40.0, 20.0], [0.0, 1.0, 0.0], r, 20.0);
    near(removed(&half_roll(), &drill, "drill"), want, 1e-9, "drill");
}

/// SolidCraft's `a_hole_at_a_slant_is_cut_from_the_flat_as_its_shadow`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`): a drill (r 4) tilted 30 degrees
/// through the 2 thick plate takes the oblique cylinder pi r^2 T / cos 30 (the flat's
/// shadow, the hull of its two ellipses, is the app's).
#[test]
fn a_hole_at_a_slant_is_cut_from_the_flat_as_its_shadow() {
    let plate = cuboid([0.0; 3], [100.0, 60.0, T]);
    let (r, tilt) = (4.0, 30f64.to_radians());
    let axis = [fmath::sin(tilt), 0.0, fmath::cos(tilt)];
    let base = [50.0 - 10.0 * axis[0], 30.0, 1.0 - 10.0 * axis[2]];
    let want = PI * r * r * T / fmath::cos(tilt);
    near(
        removed(&plate, &rod(base, axis, r, 20.0), "slant"),
        want,
        1e-9,
        "slant",
    );
}

/// The plate (z 0 to 2, y from 12 to 60) with a flange up at y 0 to 2 (z 12 to 30) on a bend
/// of inside radius 10 about the line y 12, z 12, all 100 along x: SolidCraft's `wide_bend`.
fn wide_bend() -> Brep {
    let c = p(12.0, 12.0);
    let section = vec![
        Segment::line(p(60.0, 0.0), p(60.0, 2.0)),
        Segment::line(p(60.0, 2.0), p(12.0, 2.0)),
        Segment::arc(c, p(12.0, 2.0), p(2.0, 12.0), Sense::Reversed),
        Segment::line(p(2.0, 12.0), p(2.0, 30.0)),
        Segment::line(p(2.0, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 12.0)),
        Segment::arc(c, p(0.0, 12.0), p(12.0, 0.0), Sense::Forward),
        Segment::line(p(12.0, 0.0), p(60.0, 0.0)),
    ];
    // The section on y, z, extruded along x.
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let body = prism(section, vec![], &f, 0.0, 100.0);
    let v = (48.0 * T + PI / 4.0 * (144.0 - 100.0) + 18.0 * T) * 100.0;
    near(volume(&body), v, 1e-10, "wide bend");
    body
}

/// SolidCraft's `a_drill_through_a_bend_is_cut_as_its_shadow`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`): a drill (r 2) from the bend's axis
/// out through its middle, square to it: at `w` across the drill the metal runs from
/// sqrt(10^2 - w^2) to sqrt(12^2 - w^2) along it, over the drill's chord.
#[test]
fn a_drill_through_a_bend_is_cut_as_its_shadow() {
    let r = 2.0;
    let want = over_half_turn(
        |t| {
            let w = r * fmath::sin(t);
            2.0 * r
                * fmath::cos(t)
                * ((144.0 - w * w).sqrt() - (100.0 - w * w).sqrt())
                * r
                * fmath::cos(t)
        },
        &[],
    );
    let d = FRAC_1_SQRT_2;
    let drill = rod([50.0, 12.0, 12.0], [0.0, -d, -d], r, 20.0);
    near(removed(&wide_bend(), &drill, "drill"), want, 1e-9, "drill");
}

/// SolidCraft's `a_drill_that_stops_inside_a_bend_is_refused`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`): the drill coming in from outside
/// and stopping 11 from the axis, inside the metal. SolidCraft refuses it as a sheet cut
/// (it does not run through); the boolean under it is a blind hole: at `w` across, the
/// metal from 11 to sqrt(12^2 - w^2).
#[test]
fn a_drill_that_stops_inside_a_bend_is_refused() {
    let r = 2.0;
    let want = over_half_turn(
        |t| {
            let w = r * fmath::sin(t);
            2.0 * r * fmath::cos(t) * ((144.0 - w * w).sqrt() - 11.0) * r * fmath::cos(t)
        },
        &[],
    );
    let d = FRAC_1_SQRT_2;
    let drill = rod(
        [50.0, 12.0 - 20.0 * d, 12.0 - 20.0 * d],
        [0.0, d, d],
        r,
        9.0,
    );
    near(removed(&wide_bend(), &drill, "blind"), want, 1e-9, "blind");
}

/// SolidCraft's `a_hole_through_a_plate_that_runs_into_its_bend_is_cut_from_both`
/// (`crates/engine/src/cmd/sheet_surface_cut_tests.rs`): a drill (r 3) square through the
/// plate, its centre 1 in from the tangent line y 12, runs on into the bend: at each y the
/// metal is 2 deep on the plate and sqrt(12^2 - h^2) - sqrt(10^2 - h^2) in the bend (`h` the
/// distance in from the tangent line), over the drill's chord.
#[test]
fn a_hole_through_a_plate_that_runs_into_its_bend_is_cut_from_both() {
    let r = 3.0;
    let depth = |y: f64| {
        if y >= 12.0 {
            T
        } else {
            let h = 12.0 - y;
            (144.0 - h * h).sqrt() - (100.0 - h * h).sqrt()
        }
    };
    let want = over_half_turn(
        |t| {
            let y = 13.0 + r * fmath::sin(t);
            2.0 * r * fmath::cos(t) * depth(y) * r * fmath::cos(t)
        },
        &[fmath::asin(-1.0f64 / 3.0)],
    );
    let drill = rod([50.0, 13.0, -5.0], [0.0, 0.0, 1.0], r, 30.0);
    near(removed(&wide_bend(), &drill, "drill"), want, 1e-9, "drill");
}

/// SolidCraft's
/// `a_cut_grazing_a_bend_near_its_edge_takes_every_fiber_it_meets_and_one_clear_of_it_cuts_the_base`
/// (`crates/engine/src/cmd/sheet_tests.rs`): the 2.5 plate with its flange on a bend of
/// inside radius 2.5 about y 5, z 5, less a 20 wide slot through all from y 4.9 to 15 (0.1
/// into the bend) and from y 5.1 (clear of it). The boolean takes the base's 20 x 10 x 2.5
/// and of the bend 20 times the integral of sqrt(25 - u^2) - sqrt(6.25 - u^2) over u 0 to
/// 0.1 (SolidCraft's comment: 5.001); clear, 20 x 9.9 x 2.5. (What the sheet loses, the
/// whole fibers, is the app's.)
#[test]
fn a_cut_grazing_a_bend_near_its_edge_takes_every_fiber_it_meets_and_one_clear_of_it_cuts_the_base()
{
    let t = 2.5;
    let c = p(5.0, 5.0);
    let section = vec![
        Segment::line(p(60.0, 0.0), p(60.0, t)),
        Segment::line(p(60.0, t), p(5.0, t)),
        Segment::arc(c, p(5.0, t), p(t, 5.0), Sense::Reversed),
        Segment::line(p(t, 5.0), p(t, 20.0)),
        Segment::line(p(t, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 5.0)),
        Segment::arc(c, p(0.0, 5.0), p(5.0, 0.0), Sense::Forward),
        Segment::line(p(5.0, 0.0), p(60.0, 0.0)),
    ];
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let body = prism(section, vec![], &f, 0.0, 100.0);
    // SolidCraft's `base_and_edge_flange_follow_the_k_factor` has 18972.622.
    near(volume(&body), 18_972.622, 1e-7, "plate with flange");
    let bend = 20.0
        * quad(
            |u| (25.0 - u * u).sqrt() - (6.25 - u * u).sqrt(),
            &[0.0, 0.1],
            20,
        );
    near(bend, 5.001, 1e-3, "SolidCraft's figure");
    for (y0, want) in [(4.9, 20.0 * 10.0 * t + bend), (5.1, 20.0 * 9.9 * t)] {
        let slot = cuboid([40.0, y0, -50.0], [60.0, 15.0, 50.0]);
        let what = format!("slot from y {y0}");
        near(removed(&body, &slot, &what), want, 1e-9, &what);
    }
}
