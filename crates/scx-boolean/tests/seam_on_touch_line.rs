// Written for solidcorex. Apache-2.0.
//! A cylinder's seam on the line where two bodies touch, or beside it: the solid is the same
//! wherever the seam lies, and so is its volume (issue #1269).

#![allow(clippy::unwrap_used, clippy::panic)]
// The operands' places and the closed forms the tests check against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

const X: [f64; 3] = [1.0, 0.0, 0.0];
const Y: [f64; 3] = [0.0, 1.0, 0.0];
const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// The cylinder from `o` along `axis`, its seam turned `deg` degrees from `top` towards `side`.
fn rod(
    o: [f64; 3],
    axis: [f64; 3],
    [top, side]: [[f64; 3]; 2],
    deg: f64,
    [r, h]: [f64; 2],
) -> Brep {
    let v = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
    let (sin, cos) = deg.to_radians().sin_cos();
    let f = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        v(axis),
        v(top) * cos + v(side) * sin,
    )
    .unwrap();
    let mm = Length::from_mm;
    cylinder(&f, mm(r), mm(h), &Document::default())
        .unwrap()
        .body
}

fn cuboid(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// `a` with `b`, without a finding in the full check.
fn made(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, what: &str) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .body;
    let found = scx_check::check(&body, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{what}: {:?}", found.list);
    body
}

/// [`made`], of the volume `want` within `off`.
fn makes(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, [want, off]: [f64; 2], what: &str) {
    let v = scx_mass::volume(
        &made(a, b, op, proofs, what),
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - want).abs() <= off, "{what}: {v} for {want}");
}

/// Three bores in a cube of 40: radius 9 and, beside it, radius 4 along x, then radius 4 along y
/// 5e-6 lower than the second. The last one's seam dips through the second one's crown and out
/// again, 0.013 mm on: on the top, a hair beside it, and away from it. `51522.1382` is the integral
/// of the bores' level slices, without a kernel.
#[test]
fn a_third_bore_a_hair_low_is_cut_wherever_its_seam_lies() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for deg in [0.0, 0.001, 1.0, 90.0] {
            let what = format!("{proofs:?} seam {deg}");
            let mut body = cuboid([-20.0; 3], [40.0; 3]);
            for (y, r) in [(0.0, 9.0), (-10.0, 4.0)] {
                let bore = rod([-21.0, y, 0.0], X, [Z, Y], 0.0, [r, 42.0]);
                body = made(&body, &bore, BooleanOp::Subtract, proofs, &what);
            }
            let bore = rod([-10.0, -21.0, -5e-6], Y, [Z, X], deg, [4.0, 42.0]);
            let want = [51_522.138_2, 1e-3];
            makes(&body, &bore, BooleanOp::Subtract, proofs, want, &what);
        }
    }
}

/// A rod of radius 5 lying on a block, a dip `d` into its top: joined and cut, with the seam on the
/// lowest line, 1 degree beside it and on top. The common part is a segment of the circle along the
/// rod: `r^2 acos(1 - d / r) - (r - d) sqrt(2 r d - d^2)`, 30 long.
#[test]
fn a_rod_dipping_into_a_face_joins_wherever_its_seam_lies() {
    let block = cuboid([-20.0, -20.0, -20.0], [40.0, 40.0, 20.0]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for d in [1e-4_f64, 0.5] {
            let h = (d * (10.0 - d)).sqrt();
            let common = (25.0 * h.atan2(5.0 - d) - (5.0 - d) * h) * 30.0;
            for deg in [0.0, 1.0, 180.0] {
                let what = format!("{proofs:?} dip {d} seam {deg}");
                let down = [0.0, 0.0, -1.0];
                let rod = rod([-15.0, 0.0, 5.0 - d], X, [down, Y], deg, [5.0, 30.0]);
                let both = 32_000.0 + 750.0 * PI;
                makes(
                    &block,
                    &rod,
                    BooleanOp::Union,
                    proofs,
                    [both - common, 1e-6],
                    &what,
                );
                makes(
                    &block,
                    &rod,
                    BooleanOp::Subtract,
                    proofs,
                    [32_000.0 - common, 1e-6],
                    &what,
                );
                makes(
                    &block,
                    &rod,
                    BooleanOp::Intersect,
                    proofs,
                    [common, 1e-6],
                    &what,
                );
            }
        }
    }
}
