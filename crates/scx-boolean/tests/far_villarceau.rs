// Written for solidcorex. Apache-2.0.
//! A ring torus halved by a plane through its centre, tilted to within 2e-5 of the bitangent plane
//! whose section is two Villarceau circles (issue #774). At 51 m across, the rounding of a place
//! some of its sizes out reached the proof of the section: the cut took ten times the work it takes
//! at the origin, or was refused. The torus is its own image through its centre, so either side
//! of the plane is half of it, `pi^2 R r^2`, whatever the tilt.
//!
//! A pipe through a ball 40 m across, the pipe's wall 2e-5 inside or outside the ball's widest
//! circle, was refused 10 km out for the same reason.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The torus of major radius `20 k` about z at `c`, its minor radius `g` short of touching the
/// plane of normal `(sin, 0, cos)`, less the side that normal points to: how many faces it has and
/// the work it took.
fn halved(k: f64, [sin, cos]: [f64; 2], g: f64, c: Point3) -> (usize, u64) {
    let what = format!("{k} {sin} {g} {c:?}");
    let doc = Document::default();
    let up = Frame::new(c, Vec3::Z, Vec3::X).unwrap();
    let (big, small) = (20.0 * k, 20.0 * k * sin - g);
    let ring = made::torus(&up, mm(big), mm(small), &doc).unwrap().body;
    let along = Frame::new(c, Vec3::new(sin, 0.0, cos), Vec3::new(cos, 0.0, -sin)).unwrap();
    let post = made::cylinder(&along, mm(40.0 * k), mm(40.0 * k), &doc);
    let post = post.unwrap().body;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(&ring, &post, BooleanOp::Subtract, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let volume = scx_mass::volume(
        &done.body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    );
    let (volume, want) = (volume.unwrap().value, PI * PI * big * small * small);
    assert!(
        (volume - want).abs() <= 1e-9 * want,
        "{what}: {volume} for {want}"
    );
    (done.body.faces().count(), done.report.work)
}

/// Far out the cut gives the faces it gives at the origin, for the same work.
#[test]
fn a_large_torus_cut_beside_its_bitangent_plane_takes_no_more_work_far_out() {
    for tilt in [[0.28, 0.96], [0.6, 0.8]] {
        for (g, faces) in [(-2e-5, 2), (0.0, 3), (2e-5, 3)] {
            let (here, work) = halved(1000.0, tilt, g, Point3::new(0.0, 0.0, 0.0));
            assert_eq!(here, faces, "{tilt:?} {g}");
            for c in [[1e5, -2e5, 5e4], [2e6, 0.0, 0.0]] {
                let (far, spent) = halved(1000.0, tilt, g, Point3::from(c));
                println!("{tilt:?} {g} {c:?}: {work} at the origin, {spent} there");
                assert_eq!(far, faces, "{tilt:?} {g} {c:?}");
                assert!(
                    spent <= work + work / 4,
                    "{tilt:?} {g} {c:?}: {spent} against {work} at the origin"
                );
            }
        }
    }
}

/// The ball of radius 20,000 at `c` and the pipe of radius 8,000 along z whose wall passes the
/// ball's widest circle by `past`, as the common part (either way round) and the ball without the
/// pipe: each volume, and the ball's own.
fn piped(past: f64, c: Point3) -> ([f64; 3], f64) {
    let doc = Document::default();
    let ball = made::sphere(&Frame::new(c, Vec3::Z, Vec3::X).unwrap(), mm(2e4), &doc);
    let ball = ball.unwrap().body;
    let foot = Point3::new(c.x + 12_000.0 + past, c.y, c.z - 24_000.0);
    let pipe = Frame::new(foot, Vec3::Z, Vec3::X).unwrap();
    let pipe = made::cylinder(&pipe, mm(8e3), mm(48e3), &doc).unwrap().body;
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let stop = Stop::new();
    let volume = |body: &Brep| {
        let mut budget = Budget::unlimited();
        let within = RelAccuracy::new(1e-10).unwrap();
        let v = scx_mass::volume(body, within, &mut Scratch::new(), &mut budget, &stop);
        v.unwrap().value
    };
    let cut = |a: &Brep, b: &Brep, op: BooleanOp| {
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{past} {c:?}: {e:?}"));
        volume(&done.body)
    };
    let parts = [
        cut(&ball, &pipe, BooleanOp::Intersect),
        cut(&pipe, &ball, BooleanOp::Intersect),
        cut(&ball, &pipe, BooleanOp::Subtract),
    ];
    (parts, 4.0 / 3.0 * PI * 8e12)
}

/// 10 km out the cut builds as it does at the origin, in either order of the bodies.
#[test]
fn a_large_ball_and_a_pipe_a_hair_from_tangent_are_cut_far_out() {
    for past in [-2e-5, 2e-5] {
        let (here, whole) = piped(past, Point3::new(0.0, 0.0, 0.0));
        let (far, _) = piped(past, Point3::new(1e7 + 0.7, -4e6 - 0.3, 2e6 + 0.1));
        let [want, ..] = here;
        for [a, b, rest] in [here, far] {
            assert!(
                (a + rest - whole).abs() <= 1e-9 * whole,
                "{past}: {a} {rest}"
            );
            assert!((a - b).abs() <= 1e-9 * whole, "{past}: {a} {b}");
            assert!((a - want).abs() <= 1e-9 * whole, "{past}: {a} {want}");
        }
    }
}
