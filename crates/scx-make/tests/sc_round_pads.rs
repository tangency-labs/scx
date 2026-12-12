// Written for solidcorex. Apache-2.0.
//! SolidCraft's `tests.rs::round_pads_crossing_a_shallow_fall` (`crates/kernel-solidcore/src/tests.rs`,
//! row PF3018) as an scx library test: round pads joined on floors that fall 1 and 2 degrees,
//! held to the material each adds above the floor, in closed form. (Listed with the blend
//! tests, it is Booleans alone; it sits here as scx-make, which builds its operands, is above
//! scx-boolean.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

/// SolidCraft's primitive cylinders' seam angle from their frame's x axis.
const SEAM_ANGLE: f64 = 0.6131;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    let out = with_cx(|cx| boolean(a, b, how, cx).unwrap().body);
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{report:?}"
    );
    out
}

/// SolidCraft's `solid.box`: the box from the origin to `hi`.
fn block(hi: [f64; 3]) -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        scx_make::block(&f, [mm(hi[0]), mm(hi[1]), mm(hi[2])], cx)
            .unwrap()
            .body
    })
}

/// SolidCraft's upright `solid.cylinder` from `base`, its seam [`SEAM_ANGLE`] from x.
fn pad(base: [f64; 3], r: f64, h: f64) -> Brep {
    let f = Frame::new(
        Point3::new(base[0], base[1], base[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(SEAM_ANGLE), fmath::sin(SEAM_ANGLE), 0.0),
    )
    .unwrap();
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
}

/// The half-space `n . p <= n . at`.
fn hs(n: [f64; 3], at: [f64; 3]) -> (Vec3, f64) {
    let n = Vec3::new(n[0], n[1], n[2]);
    let n = n * (1.0 / n.length());
    (n, n.dot(Vec3::new(at[0], at[1], at[2])))
}

/// The bounded convex polyhedron of the half-spaces `(n, d)`, `n . p <= d` (SolidCraft's
/// `convex_polyhedron`): its corners are the meets of three planes inside every half-space,
/// each face the corners on its plane in turn about their centre.
fn convex_polyhedron(h: &[(Vec3, f64)]) -> Brep {
    let mut corners: Vec<Point3> = Vec::new();
    for i in 0..h.len() {
        for j in i + 1..h.len() {
            for k in j + 1..h.len() {
                let [(a, da), (b, db), (c, dc)] = [h[i], h[j], h[k]];
                let det = a.dot(b.cross(c));
                if det.abs() < 1e-9 {
                    continue;
                }
                let p = (b.cross(c) * da + c.cross(a) * db + a.cross(b) * dc) * (1.0 / det);
                let inside = h.iter().all(|(n, d)| n.dot(p) <= d + 1e-9);
                let p = Point3::new(p.x, p.y, p.z);
                if inside && corners.iter().all(|q| (*q - p).length() > 1e-9) {
                    corners.push(p);
                }
            }
        }
    }
    let rings: Vec<Vec<usize>> = h
        .iter()
        .map(|&(n, d)| {
            let on: Vec<usize> = (0..corners.len())
                .filter(|&i| {
                    let p = corners[i];
                    (n.dot(Vec3::new(p.x, p.y, p.z)) - d).abs() < 1e-9
                })
                .collect();
            let mid = on.iter().fold(Vec3::new(0.0, 0.0, 0.0), |s, &i| {
                let p = corners[i];
                s + Vec3::new(p.x, p.y, p.z)
            }) * (1.0 / on.len() as f64);
            let u = {
                let p = corners[on[0]];
                Vec3::new(p.x, p.y, p.z) - mid
            };
            let v = n.cross(u);
            let mut ring = on;
            ring.sort_by(|&a, &b| {
                let ang = |i: usize| {
                    let p = corners[i];
                    let w = Vec3::new(p.x, p.y, p.z) - mid;
                    fmath::atan2(w.dot(v), w.dot(u))
                };
                ang(a).total_cmp(&ang(b))
            });
            ring
        })
        .collect();
    with_cx(|cx| scx_make::polyhedron(&corners, &rings, cx).unwrap().body)
}

/// The cavity's walls x 10..290, y 10..140, up to z = 90, over `floor`.
fn walls(floor: &[(Vec3, f64)]) -> Brep {
    let mut h = vec![
        hs([1.0, 0.0, 0.0], [290.0, 0.0, 0.0]),
        hs([-1.0, 0.0, 0.0], [10.0, 0.0, 0.0]),
        hs([0.0, 1.0, 0.0], [0.0, 140.0, 0.0]),
        hs([0.0, -1.0, 0.0], [0.0, 10.0, 0.0]),
        hs([0.0, 0.0, 1.0], [0.0, 0.0, 90.0]),
    ];
    h.extend_from_slice(floor);
    convex_polyhedron(&h)
}

/// `∫ (5 - t max(|x - 240|, a)) dx` from `x0` to `x1`: the hopper's pad height above its
/// floor along a line of fixed y, `a = |y - 110|` (piecewise linear, integrated exactly).
fn row(t: f64, a: f64, x0: f64, x1: f64) -> f64 {
    let g = |x: f64| -> f64 {
        // an antiderivative of max(|x - 240|, a)
        let u = x - 240.0;
        if u < -a {
            -(u * u) / 2.0 - a * a / 2.0
        } else if u <= a {
            a * u
        } else {
            u * u / 2.0 + a * a / 2.0
        }
    };
    5.0 * (x1 - x0) - t * (g(x1) - g(x0))
}

/// `tests.rs::round_pads_crossing_a_shallow_fall`: a 300 x 150 x 80 block with a cavity whose
/// floor falls 1 degree along x (z = 8 + t (x - 10)); a pad of radius 15 from z = 9 to 12 at
/// x = 100, where the floor under it lies above 9 everywhere, adds `225 π (12 - floor(x))`; at
/// x = 60, where it does not, something between nothing and the whole pad. A hopper of four
/// faces falling 2 degrees to (240, 110, 8) with a pad of radius 25 from z = 8 to 13 at
/// (270, 70), crossing its valley and the wall x = 290: the pad adds its height above the
/// floor, integrated over the disc inside the wall (about 6517).
#[test]
fn round_pads_crossing_a_shallow_fall() {
    let blk = block([300.0, 150.0, 80.0]);
    let t = fmath::tan(1f64.to_radians());
    let fall = op(
        &blk,
        &walls(&[hs([t, 0.0, -1.0], [10.0, 0.0, 8.0])]),
        BooleanOp::Subtract,
    );
    let v0 = vol(&fall);
    let floor = |x: f64| 8.0 + t * (x - 10.0);
    for x in [60.0, 100.0] {
        let u = op(&fall, &pad([x, 75.0, 9.0], 15.0, 3.0), BooleanOp::Union);
        let v = vol(&u);
        if floor(x - 15.0) >= 9.0 {
            let want = v0 + PI * 225.0 * (12.0 - floor(x));
            assert!(
                (v - want).abs() < 1e-9 * want,
                "pad at x {x}: {v} vs {want}"
            );
        } else {
            assert!(v > v0 && v < v0 + PI * 225.0 * 3.0, "pad at x {x}: {v}");
        }
    }
    let t2 = fmath::tan(2f64.to_radians());
    let d = [240.0, 110.0, 8.0];
    let hopper = walls(&[
        hs([t2, 0.0, -1.0], d),
        hs([-t2, 0.0, -1.0], d),
        hs([0.0, t2, -1.0], d),
        hs([0.0, -t2, -1.0], d),
    ]);
    let trough = op(&blk, &hopper, BooleanOp::Subtract);
    let u = op(
        &trough,
        &pad([270.0, 70.0, 8.0], 25.0, 5.0),
        BooleanOp::Union,
    );
    let gain = vol(&u) - vol(&trough);
    // Simpson over the disc's rows, y = 70 + 25 sin θ (smooth at the disc's ends), of each
    // row's exact integral across the disc inside x <= 290
    let n = 20_000;
    let h = PI / f64::from(n);
    let want: f64 = (0..=n)
        .map(|i| {
            let th = -PI / 2.0 + f64::from(i) * h;
            let y = 70.0 + 25.0 * fmath::sin(th);
            let half = 25.0 * fmath::cos(th);
            let (x0, x1) = (270.0 - half, (270.0 + half).min(290.0));
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 0 {
                2.0
            } else {
                4.0
            };
            w * row(t2, (y - 110.0).abs(), x0, x1) * 25.0 * fmath::cos(th)
        })
        .sum::<f64>()
        * h
        / 3.0;
    assert!((want - 6517.0).abs() < 10.0, "the closed form {want}");
    assert!((gain - want).abs() < 1e-6 * want, "{gain} vs {want}");
}
