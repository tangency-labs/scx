// Written for solidcorex. Apache-2.0.
//! SolidCraft tests that failed against scx in its reruns (PF3018 batch B1), restated as the
//! booleans they call, each judged against a closed form:
//!
//! - a hole touching both rims of a stepped boss from inside (`pinch_tests.rs`);
//! - two extrudes "to" a face (`engine/src/extent_tests.rs`): what the app's extent keeps is
//!   the extruded profile less the solid beyond the face it ends on, so the kernel's part is
//!   that subtraction (the pick of the face is the app's own).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone, cylinder, sphere};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The frame at `o` along `z`, its x axis `x`.
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(Point3::from(o), Vec3::from(z), Vec3::from(x)).unwrap()
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    boolean(a, b, op, &mut PlainCx::new().cx(&Document::default()))
        .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
        .body
}

fn volume(b: &Brep) -> f64 {
    let (mut s, mut budget, stop) = (Scratch::new(), Budget::unlimited(), Stop::new());
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut s,
        &mut budget,
        &stop,
    )
    .unwrap()
    .value
}

/// `b` checks (Full) as one solid of one shell with nothing found.
fn one_clean_solid(b: &Brep, what: &str) {
    let doc = Document::default();
    let r = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(r.class, Class::Solid, "{what}: {r:?}");
    assert!(r.list.is_empty() && r.undecided.is_empty(), "{what}: {r:?}");
    let shells: usize = b
        .regions()
        .filter(|g| g.is_solid())
        .map(|g| g.shells().count())
        .sum();
    assert_eq!(shells, 1, "{what}: shells");
}

/// The upright cylinder of radius `r` about `(x, y)` from `z0` to `z1`, its seam along `seam`.
fn post(x: f64, y: f64, r: f64, z0: f64, z1: f64, seam: [f64; 3]) -> Brep {
    let f = frame([x, y, z0], [0.0, 0.0, 1.0], seam);
    cylinder(&f, mm(r), mm(z1 - z0), &Document::default())
        .unwrap()
        .body
}

/// SolidCraft's `hole_tangent_inside_a_stepped_boss_cuts_exactly` (`crates/kernel-solidcore/
/// src/pinch_tests.rs`, PF3018 batch B1): a 40 across base (z 0 to 5) with a 20 across boss
/// on it (z 5 to 15) touching its rim from inside at `(20, 0)`, and a 10 across hole at
/// `(15, 0)` touching both rims there, so the material either side of the hole meets along
/// the line `x = 20, y = 0` only. The hole cut through both, the boss only and the base only:
/// `pi (2000 + 1000 - 25 h)` for the `h` of material the hole crosses; one solid of one shell,
/// Full-clean. Then all of it turned 30 degrees and mirrored (the mirror as the seams'
/// direction reversed: a circle's mirror is itself, its seam the image of the turned seam).
#[test]
fn hole_tangent_inside_a_stepped_boss_cuts_exactly() {
    for (turn, flip) in [(0.0f64, 1.0f64), (PI / 6.0, 1.0), (0.0, -1.0)] {
        let (s, c) = fmath::sin_cos(turn);
        let at = |x: f64| (x * c, x * s);
        let seam = [c, flip * s, 0.0];
        let disc = |x: f64, r: f64, z0: f64, z1: f64| {
            let (px, py) = at(x);
            post(px, py, r, z0, z1, seam)
        };
        let base = disc(0.0, 20.0, 0.0, 5.0);
        let boss = disc(10.0, 10.0, 5.0, 15.0);
        let stepped = run(&base, &boss, BooleanOp::Union);
        for (z0, z1, h) in [(-1.0, 20.0, 15.0), (6.0, 20.0, 9.0), (-1.0, 4.0, 4.0)] {
            let what = format!("hole z {z0}..{z1}, turned {turn}, flip {flip}");
            let hole = disc(15.0, 5.0, z0, z1);
            let res = run(&stepped, &hole, BooleanOp::Subtract);
            let want = PI * (2000.0 + 1000.0 - 25.0 * h);
            let v = volume(&res);
            assert!(
                (v - want).abs() <= want * 1e-5,
                "{what}: volume {v} vs {want}"
            );
            one_clean_solid(&res, &what);
        }
    }
}

/// `f` over `[x0, x1] x [y0, y1]` by Simpson's rule on `n x n` panels (`n` even).
fn simpson(f: impl Fn(f64, f64) -> f64, [x0, x1]: [f64; 2], [y0, y1]: [f64; 2], n: u32) -> f64 {
    let w = |i: u32| match i {
        0 => 1.0,
        i if i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let (hx, hy) = ((x1 - x0) / f64::from(n), (y1 - y0) / f64::from(n));
    let mut sum = 0.0;
    for i in 0..=n {
        for j in 0..=n {
            let (x, y) = (x0 + hx * f64::from(i), y0 + hy * f64::from(j));
            sum += w(i) * w(j) * f(x, y);
        }
    }
    sum * hx * hy / 9.0
}

/// SolidCraft's `to_on_the_edge_of_a_wall_along_the_extrusion_ends_on_the_face_that_ends_the_cut`
/// (`crates/engine/src/extent_tests.rs`, PF3018 batch B1): a 2 x 1 post from `z = 10` down
/// "to" the cone `z = 2 - r` of a turned part keeps the post above the cone, the integral of
/// `10 - (2 - r)` over the post's plan (Simpson on 100 x 100 panels, its error far below the
/// bound). Restated: the post (from `z = -10`) less the solid cone under that cone (apex
/// `(0, 0, 2)`, 45 degrees, down to `z = -10`), on either side of the axis.
#[test]
fn to_on_the_edge_of_a_wall_along_the_extrusion_ends_on_the_face_that_ends_the_cut() {
    let want = simpson(
        |x, y| 8.0 + fmath::hypot(x, y),
        [3.0, 5.0],
        [-0.5, 0.5],
        100,
    );
    let doc = Document::default();
    let under = cone(
        &frame([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [mm(12.0), mm(0.0)],
        mm(12.0),
        &doc,
    )
    .unwrap()
    .body;
    for x0 in [3.0, -5.0] {
        let bar = block(
            &frame([x0, -0.5, -10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [mm(2.0), mm(1.0), mm(20.0)],
            &doc,
        )
        .unwrap()
        .body;
        let kept = run(&bar, &under, BooleanOp::Subtract);
        let v = volume(&kept);
        assert!(
            (v - want).abs() <= want * 1e-6,
            "post at x {x0}: {v} vs {want}"
        );
        one_clean_solid(&kept, &format!("post at x {x0}"));
    }
}

/// SolidCraft's `extrude_to_a_sphere_follows_it` (`crates/engine/src/extent_tests.rs`, PF3018
/// batch B1): a radius 5 post from `z = 0` up "to" the ball of radius 15 about `(0, 0, 40)`
/// stops on the ball's underside: its top `40 - sqrt(200)` and its volume
/// `int_0^5 2 pi r (40 - sqrt(225 - r^2)) dr = 1000 pi - (2 pi / 3)(225^1.5 - 200^1.5)`.
/// Restated: the post to the ball's centre less the ball.
#[test]
fn extrude_to_a_sphere_follows_it() {
    let doc = Document::default();
    let ball = sphere(
        &frame([0.0, 0.0, 40.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(15.0),
        &doc,
    )
    .unwrap()
    .body;
    let rod = post(0.0, 0.0, 5.0, 0.0, 40.0, [1.0, 0.0, 0.0]);
    let kept = run(&rod, &ball, BooleanOp::Subtract);
    let want = 1000.0 * PI - 2.0 * PI / 3.0 * (fmath::powf(225.0, 1.5) - fmath::powf(200.0, 1.5));
    let v = volume(&kept);
    assert!((v - want).abs() <= want * 1e-6, "{v} vs {want}");
    one_clean_solid(&kept, "post to the ball");
    let top = kept
        .vertices()
        .map(|p| p.point().z)
        .fold(f64::NEG_INFINITY, f64::max);
    assert!((top - (40.0 - 200.0f64.sqrt())).abs() < 1e-9, "top {top}");
}
