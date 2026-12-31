// Written for solidcorex. Apache-2.0.
//! PF8326 (solidcraft#36166): a tube lofted between two circles of radius 1, 20 apart along x and
//! both leaning about z, joined to the ball of radius 1 at its far end's centre.
//!
//! With `p` the unit vector from the end's centre to a point of its circle, the wall is
//! `p + t x`, `t <= 0`, and it is on the ball where `t (t + 2 p . x) = 0`: on the end's own
//! circle, and on that circle's mirror image in the plane through the centre square to x. Both
//! are great circles of the ball, and they cross at `(20, 0, 1)` and `(20, 0, -1)`, where the
//! wall touches the ball.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Scope, Undecided, check};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::sphere;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, Sense};
use scx_ssi::SsiError;
use scx_surface::Surface;

/// Of the volume.
const TOL: f64 = 1e-9;

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn tube(deg: f64) -> Brep {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let end = |x: f64| {
        let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::new(c, s, 0.0), Vec3::Z).unwrap();
        Section::new(
            f,
            vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        )
    };
    let doc = Document::default();
    loft(
        &[end(0.0), end(20.0)],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The ball at the tube's far end, its poles along `pole`.
fn ball(pole: Vec3) -> Brep {
    let across = if pole.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
    let f = Frame::new(Point3::new(20.0, 0.0, 0.0), pole, across).unwrap();
    let doc = Document::default();
    sphere(&f, Length::from_mm(1.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The tube's volume and the ball's less what they share. A point of the tube is
/// `rho p + t x`, `rho <= 1`, `t <= 0` from its far end; with `q = p . x` it is in the ball
/// where `t^2 + 2 rho t q + rho^2 <= 1`, a length of `sqrt(1 - rho^2 (1 - q^2)) + rho q`. The
/// second term adds to nothing over a turn; with the volume element `cos(deg) rho` the first
/// gives `cos(deg) (1 - |q|^3) / (3 (1 - q^2))` at each angle, `|q| = sin(deg) |sin h|`.
fn joined(deg: f64) -> f64 {
    let (s, c) = fmath::sin_cos(deg.to_radians());
    let n = 4000_u32;
    let h = TAU / f64::from(n);
    let shared: f64 = (0..n)
        .map(|i| {
            let q = (s * fmath::sin(f64::from(i) * h)).abs();
            c * (1.0 + q + q * q) / (3.0 * (1.0 + q)) * h
        })
        .sum();
    20.0 * PI * c + 4.0 * PI / 3.0 - shared
}

/// The joins of the tube leaning `deg` with the ball, in either order, by `proofs`.
fn join(deg: f64, pole: Vec3, proofs: Proofs) {
    let doc = Document::default();
    let want = joined(deg);
    let (t, b) = (tube(deg), ball(pole));
    for (order, x, y) in [("tube first", &t, &b), ("ball first", &b, &t)] {
        let what = format!("{deg} {pole:?} {proofs:?} {order}");
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = boolean(x, y, BooleanOp::Union, cx).unwrap_or_else(|e| panic!("{what}: {e}"));
        let got = volume(&done.body);
        assert!((got - want).abs() < TOL * want, "{what}: {got}, not {want}");
        // The near end, the wall and the ball outside it.
        assert_eq!(done.body.faces().len(), 3, "{what}");
        let found = check(&done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
        assert!(found.list.is_empty(), "{what}: {found:?}");
        // Decided whole at 10 degrees. Where the wall leaves the ball more slowly, the check
        // may leave that one pair undecided, and only at a point where the two are tangent.
        assert!(found.undecided.len() <= 1, "{what}: {found:?}");
        for u in &found.undecided {
            let Undecided::SsiRefused {
                a,
                b,
                cause: SsiError::Unresolved { at, .. },
            } = u
            else {
                panic!("{what}: {u:?}");
            };
            let kinds = [a, b].map(|f| {
                let s = done.body.face(*f).unwrap().surface().clone();
                (
                    matches!(s, Surface::Nurbs(_)),
                    matches!(s, Surface::Sphere(_)),
                )
            });
            assert!(
                matches!(kinds, [(true, _), (_, true)] | [(_, true), (true, _)]),
                "{what}: not the wall and the ball: {u:?}"
            );
            let touch = Point3::new(20.0, 0.0, 1.0_f64.copysign(at.z));
            assert!(deg <= 5.0 && at.distance(touch) < 1e-4, "{what}: {u:?}");
        }
    }
}

/// Under Sample, at 3, 5 and 10 degrees; the ball's poles where the wall touches it (z), along
/// the tube (x) and clear of both.
#[test]
fn a_leaning_tube_joins_the_ball_at_its_end_sampled() {
    for deg in [3.0, 5.0, 10.0] {
        for pole in [Vec3::Z, Vec3::X, Vec3::new(1.0, 2.0, 0.5)] {
            join(deg, pole, Proofs::Sample);
        }
    }
}

/// Proved, at 3 and 10 degrees and at 2, which the pin refuses.
#[test]
fn a_leaning_tube_joins_the_ball_at_its_end_proved() {
    for deg in [2.0, 3.0, 10.0] {
        for pole in [Vec3::Z, Vec3::X, Vec3::new(1.0, 2.0, 0.5)] {
            join(deg, pole, Proofs::Prove);
        }
    }
}
