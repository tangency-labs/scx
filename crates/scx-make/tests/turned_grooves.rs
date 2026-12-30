// Written for solidcorex. Apache-2.0.
//! A groove or a ridge turned round a part on the part's own axis, its section an ellipse or a
//! curve that is no line or circle (row PF12005): the two meet in whole circles. The volumes are
//! the sections' turned about the axis (Pappus), by a quadrature that knows no kernel.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp::Subtract;
use scx_make::Turn;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_planar::Segment;

use crate::issue_kit::{BOTH, Kit, Wrong, X, Z, frame, p};

/// The half-plane of the world's z axis at `deg` about it: `x` the way out, `y` the height.
fn meridian(deg: f64) -> Frame {
    let a = deg.to_radians();
    frame([0.0; 3], [sin(a), -cos(a), 0.0], [cos(a), sin(a), 0.0])
}

/// `2 pi` times the integral of `f` over `[lo, hi]`, where `f` may end like a root: Simpson's rule
/// over 4096 steps of the angle whose cosine runs over the stretch, which such an `f` is smooth in.
fn around(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 4096;
    let (m, h) = (0.5 * (lo + hi), 0.5 * (hi - lo));
    let step = PI / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let t = f64::from(i) * step;
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * f(m - h * cos(t)) * sin(t)
        })
        .sum();
    2.0 * PI * h * step / 3.0 * sum
}

/// The volume an ellipse about `(rho, 0)` shares with the bar of radius `r` that is longer than it.
fn shared(rho: f64, [b, a]: [f64; 2], r: f64) -> f64 {
    let w = |z: f64| b * (1.0 - (z / a) * (z / a)).max(0.0).sqrt();
    let ring = |lo: f64, hi: f64| 0.5 * (hi * hi - lo * lo).max(0.0);
    let d = (r - rho) / b;
    let whole = |lo, hi| around(lo, hi, |z| ring(rho - w(z), rho + w(z)));
    let cut = |lo, hi| around(lo, hi, |z| ring((rho - w(z)).min(r), r));
    if d.abs() >= 1.0 {
        return if d > 0.0 { whole(-a, a) } else { 0.0 };
    }
    let z = a * (1.0 - d * d).sqrt();
    if d >= 0.0 {
        whole(-a, -z) + cut(-z, z) + whole(z, a)
    } else {
        cut(-z, z)
    }
}

/// The bar's radius and half length, and the groove's half axes out from the axis and along it.
const BAR: [f64; 2] = [20.0, 16.0];
const SECTION: [f64; 2] = [5.0, 11.0];

/// An ellipse drawn as one curve from a tip of its longer axis round to it, turned as one wall with
/// or without its joint kept, the tips on the bar's wall: the rim at the joint is the start of one
/// part of the wall and the end of the other. Either way round, and where the joint is on the
/// shorter axis instead.
#[test]
fn a_groove_of_one_wall_is_cut_with_its_joint_on_the_wall() {
    let [r, h] = BAR;
    let [b, a] = SECTION;
    let w = 0.5_f64.sqrt();
    let tips = [p(r, a), p(r - b, 0.0), p(r, -a), p(r + b, 0.0)];
    let corners = [p(r - b, a), p(r - b, -a), p(r + b, -a), p(r + b, a)];
    let want = PI * r * r * 2.0 * h - shared(r, SECTION, r);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (from, back) in [(0, false), (0, true), (1, false), (3, true)] {
            let quarter = |i: usize| {
                let (q, c) = if back {
                    ([(from + 4 - i) % 4, (from + 3 - i) % 4], (from + 3 - i) % 4)
                } else {
                    ([(from + i) % 4, (from + i + 1) % 4], (from + i) % 4)
                };
                Segment::conic(tips[q[0]], corners[c], tips[q[1]], w).unwrap()
            };
            for closed in [false, true] {
                let region = k.region((0..4).map(quarter).collect());
                let joins = [vec![closed, true, true, true]];
                let ring = k.cx(|cx| {
                    scx_make::revolve_joined(&region, &joins, &meridian(0.0), Turn::Full, cx)
                        .unwrap()
                        .body
                });
                let rod = k.rod(&frame([0.0, 0.0, -h], Z, X), r, 2.0 * h);
                let what = format!("from {from}, back {back}, closed {closed}");
                wrong.solid(
                    (&what, k),
                    k.join(&rod, &ring, Subtract),
                    (want, 1e-9),
                    None,
                );
            }
        }
    }
    wrong.done();
}
