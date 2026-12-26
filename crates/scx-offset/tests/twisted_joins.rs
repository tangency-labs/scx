// Written for solidcorex. Apache-2.0.
//! A ruled sheet with a quarter turn, made solid on one side, joined to, cut by and met with
//! itself turned a quarter turn about its axis (row `PF8784`).
//!
//! The sheet runs from a 50 mm line along x at `z = 0` to one along y at `z = h`:
//! `S(s, v) = (s (1 - v), s v, h v)`, `s` over `[-25, 25]`, `v` over `[0, 1]`. The two solids
//! cross along the axis, and their ends' lines meet in its two ends.
//!
//! **Truth**: `S_s x S_v = (h v, -h (1 - v), s)`, of length `W`, and the sheet's Gauss curvature
//! is `-h^2 / W^4`; a half turn about the axis takes the sheet to itself with its sides swapped,
//! so its mean curvature comes to zero over it, and the solid `t` thick holds
//! `t` times the integral of `W` less `t^3 / 3` times that of `h^2 / W^3`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_make::PatchSide;
use scx_make::loft::{Leave, loft_sheet};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Thicken, thicken};

/// Half the length of the sheet's end lines, in mm.
const HALF: f64 = 25.0;

fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn line(a: [f64; 3], b: [f64; 3]) -> Vec<PatchSide> {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    let c = Curve::Line(Line::new(a, b - a).unwrap());
    vec![PatchSide::new(c, Extent1d::new(0.0, 1.0).unwrap())]
}

/// The sheet `h` high made solid.
fn twisted(h: f64, how: Thicken, proofs: Proofs) -> Brep {
    let ends = [
        line([HALF, 0.0, 0.0], [-HALF, 0.0, 0.0]),
        line([0.0, HALF, h], [0.0, -HALF, h]),
    ];
    under(proofs, |cx| {
        let sheet = loft_sheet(&ends, 1, [Leave::default(); 2], cx)
            .unwrap()
            .body;
        thicken(&sheet, how, Join::Extend, cx).unwrap().body
    })
}

/// `b` turned a quarter turn about the z axis.
fn quarter(b: &Brep) -> Brep {
    let doc = Document::default();
    let turn = -core::f64::consts::FRAC_PI_2;
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), turn).unwrap();
    let mut d = b.edit();
    d.transform(&turn, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-9).unwrap();
    volume(b, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// The solid's volume (module docs), by Simpson's rule in 200 by 200 pieces.
fn truth(h: f64, t: f64) -> f64 {
    const N: u32 = 200;
    let weight = |i: u32| match i {
        0 | N => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let mut sum = 0.0;
    for i in 0..=N {
        let s = HALF * (2.0 * f64::from(i) / f64::from(N) - 1.0);
        for j in 0..=N {
            let v = f64::from(j) / f64::from(N);
            let w = (h * h * (v * v + (1.0 - v) * (1.0 - v)) + s * s).sqrt();
            sum += weight(i) * weight(j) * (t * w - t * t * t / 3.0 * h * h / (w * w * w));
        }
    }
    sum * 2.0 * HALF / (9.0 * f64::from(N) * f64::from(N))
}

/// The two solids joined, one less the other and what they share, `h` high and `t` thick, on
/// either side of the sheet: refused, as the end line that runs along the other solid's end wall
/// was undecided where it leaves the wall (row `PF8784`). `both` is what the two share, recorded:
/// solidcore builds the same to 7e-7 of it.
fn joined(h: f64, t: f64, both: f64, proofs: Proofs) {
    let one = truth(h, t);
    // perf: proved, the wall 200 high and 2 thick on the sheet's inner side takes minutes for one
    // Boolean (364 s for the join, before row `PF8784` too), its mirror image under a second
    let slow = proofs == Proofs::Prove && h == 200.0 && t == 2.0;
    let sides = [
        Thicken::Out(Length::from_mm(t)),
        Thicken::In(Length::from_mm(t)),
    ];
    for how in sides.into_iter().take(if slow { 1 } else { 2 }) {
        let a = twisted(h, how, proofs);
        let b = quarter(&a);
        let made = [
            (BooleanOp::Union, 2.0 * one - both, 18),
            (BooleanOp::Subtract, one - both, 13),
            (BooleanOp::Intersect, both, 6),
        ];
        for (op, want, faces) in made {
            let say = format!("{h} high, {t} thick, {how:?}, {op:?}, {proofs:?}");
            let x = under(proofs, |cx| boolean(&a, &b, op, cx))
                .unwrap_or_else(|e| panic!("{say}: {e}"))
                .body;
            let class = under(Proofs::Prove, |cx| scx_check::check(&x, cx, Scope::Import));
            assert_eq!(class.unwrap().class, Class::Solid, "{say}");
            assert_eq!(x.faces().len(), faces, "{say}");
            // the walls are fitted to the sheet's offsets, within 1e-6 of the volume
            let got = vol(&x);
            assert!((got - want).abs() <= 1e-6 * one, "{say}: {got}, not {want}");
        }
    }
}

#[test]
fn a_twisted_wall_is_joined_to_its_quarter_turn() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        joined(100.0, 5.0, 2502.2867, proofs);
        joined(100.0, 2.0, 400.0573, proofs);
    }
}

#[test]
fn a_low_twisted_wall_is_joined_to_its_quarter_turn() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        joined(60.0, 5.0, 1503.9839, proofs);
        joined(60.0, 2.0, 240.0961, proofs);
    }
}

#[test]
fn a_high_twisted_wall_is_joined_to_its_quarter_turn() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        joined(200.0, 5.0, 5001.1217, proofs);
        joined(200.0, 2.0, 800.0284, proofs);
    }
}
