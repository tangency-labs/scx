// Written for solidcorex. Apache-2.0.
//! Two cylinders crossed at right angles with offset axes, the section one closed curve that
//! swings round a cylinder's wall by more than half a turn and back. Where its angles there span
//! under three quarters of a turn about a line its pcurve is exact (row `PF10324`); past that it
//! is fitted, on one copy of the angle throughout. The Booleans build either way.
//!
//! **Truth.** `a`, radius `ra`, runs along `z`; `b`, radius `rb`, along `x`, its axis at
//! `y = d`. The slice at `y` that they share is a rectangle of sides `2 sqrt(ra^2 - y^2)` and
//! `2 sqrt(rb^2 - (y - d)^2)`. It exists between `lo = max(-ra, d - rb)` and
//! `hi = min(ra, d + rb)`, and with `y = m - h cos t` (`m` and `h` the range's middle and half)
//! both roots are smooth in `t`, so Simpson's rule converges fast.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, Face, Loop, UseGeom};
use scx_check::Contacts;
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

/// The length of each cylinder, longer than the other is wide.
const L: f64 = 12.0;

fn can(o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64) -> Brep {
    let at = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap();
    cylinder(
        &at,
        Length::from_mm(r),
        Length::from_mm(L),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The volume the cylinders share (module docs).
fn common(ra: f64, rb: f64, d: f64) -> f64 {
    let (lo, hi) = ((-ra).max(d - rb), ra.min(d + rb));
    let (m, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
    let f = |t: f64| {
        let y = m - h * fmath::cos(t);
        let p = (ra * ra - y * y).max(0.0).sqrt();
        let q = (rb * rb - (y - d) * (y - d)).max(0.0).sqrt();
        4.0 * p * q * h * fmath::sin(t)
    };
    let n = 4096;
    let dt = PI / f64::from(n);
    let inner: f64 = (1..n)
        .map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * f(dt * f64::from(k)))
        .sum();
    (f(0.0) + f(PI) + inner) * dt / 3.0
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, what: &str) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .body
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_section_that_swings_round_a_wall_and_back_builds() {
    use BooleanOp::{Intersect, Subtract, Union};
    let (ra, rb, d) = (
        1.486_146_445_066_390_2,
        1.744_284_271_531_013_2,
        0.397_632_397_863_726,
    );
    let half = 0.5 * L;
    let b = can([-half, d, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], rb);
    let (va, vb, i) = (PI * ra * ra * L, PI * rb * rb * L, common(ra, rb, d));
    // On `a` the section runs from 65 degrees below x round to 65 below -x. Its seam at x leaves a
    // piece that goes 0.68 of a turn and back, 60 degrees below x one of 0.85.
    for (seam, fits) in [
        ([1.0, 0.0, 0.0], false),
        ([1.0, -1.732_050_807_568_877_2, 0.0], true),
    ] {
        let a = can([0.0, 0.0, -half], [0.0, 0.0, 1.0], seam, ra);
        for (what, x, y, op, want) in [
            ("a + b", &a, &b, Union, va + vb - i),
            ("b + a", &b, &a, Union, va + vb - i),
            ("a & b", &a, &b, Intersect, i),
            ("b & a", &b, &a, Intersect, i),
            ("a - b", &a, &b, Subtract, va - i),
            ("b - a", &b, &a, Subtract, vb - i),
        ] {
            let body = run(x, y, op, what);
            let got = volume(&body);
            assert!(
                (got - want).abs() <= 1e-6 * want,
                "{what}: {got} against {want}"
            );
            // A fitted pcurve is never exact: its use says by how much.
            let fitted = body
                .faces()
                .flat_map(Face::loops)
                .flat_map(Loop::uses)
                .filter(|u| {
                    matches!(
                        &u.record().geom,
                        UseGeom::Pcurve {
                            curve: Curve2::Nurbs(_),
                            ..
                        }
                    )
                })
                .inspect(|u| assert!(u.record().bound.is_some(), "{what}: {:?}", u.record().edge))
                .count();
            assert_eq!(fitted > 0, fits, "{what}: {fitted} fitted pcurves");
        }
        let doc = Document::default();
        scx_check::contract(
            &run(&a, &b, Union, "a + b"),
            &mut PlainCx::new().cx(&doc),
            Contacts::Refused,
        )
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    }
}
