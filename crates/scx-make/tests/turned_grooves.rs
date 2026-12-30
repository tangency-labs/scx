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

use scx_boolean::BooleanOp::{self, Intersect, Subtract, Union};
use scx_brep::Brep;
use scx_make::Turn;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Vec2;
use scx_planar::Segment;

use crate::issue_kit::{BOTH, Kit, Wrong, X, Z, frame, p};

/// The half-plane of the world's z axis at `deg` about it: `x` the way out, `y` the height.
fn meridian(deg: f64) -> Frame {
    let a = deg.to_radians();
    frame([0.0; 3], [sin(a), -cos(a), 0.0], [cos(a), sin(a), 0.0])
}

/// An ellipse about `(rho, z)`, half axes `b` out from the axis and `a` along it, in two arcs from
/// one end of the longer axis (`tips`) or of the shorter to the other.
fn ellipse([rho, z]: [f64; 2], [b, a]: [f64; 2], tips: bool) -> Vec<Segment> {
    let c = p(rho, z);
    let (q, r) = if tips {
        (p(rho, z + a), p(rho, z - a))
    } else {
        (p(rho + b, z), p(rho - b, z))
    };
    let arc = |ends| Segment::ellipse(c, Vec2::new(0.0, a), b / a, ends, Sense::Forward);
    vec![arc([q, r]), arc([r, q])]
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

fn whole(rho: f64, [b, a]: [f64; 2]) -> f64 {
    2.0 * PI * rho * PI * a * b
}

/// The bar's radius and half length, and the groove's half axes out from the axis and along it.
const BAR: [f64; 2] = [20.0, 16.0];
const SECTION: [f64; 2] = [5.0, 11.0];

/// A bar less, with and in common with an elliptic ring round it, the ring's centre on the bar's
/// wall, inside and outside it and all but clear of it, wherever either one's seam is and whether
/// or not the section's own joints lie on the wall.
#[test]
fn a_bar_and_an_elliptic_ring_round_it_meet_in_circles() {
    let [r, h] = BAR;
    let bar = PI * r * r * 2.0 * h;
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for rho in [15.5, 18.0, 20.0, 22.0, 24.9] {
            for (seam, tips) in [(0.0, true), (0.6131, false), (90.0, true), (180.0, false)] {
                let rod = k.rod(&frame([0.0, 0.0, -h], Z, X), r, 2.0 * h);
                let ring = k.turned(&meridian(seam), ellipse([rho, 0.0], SECTION, tips));
                let (ring_size, both) = (whole(rho, SECTION), shared(rho, SECTION, r));
                let ops: [(BooleanOp, f64); 3] = [
                    (Subtract, bar - both),
                    (Union, bar + ring_size - both),
                    (Intersect, both),
                ];
                for (op, want) in ops {
                    let what = format!("{op:?}, {rho} out, seam {seam}");
                    wrong.solid((&what, k), k.join(&rod, &ring, op), (want, 1e-9), None);
                }
            }
        }
    }
    wrong.done();
}

/// The same groove inside a bore.
#[test]
fn an_elliptic_groove_is_cut_in_a_bore() {
    let [r, h] = BAR;
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for rho in [18.0, 20.0, 22.0] {
            let tube = k.cut(
                &k.rod(&frame([0.0, 0.0, -h], Z, X), 2.0 * r, 2.0 * h),
                &k.rod(&frame([0.0, 0.0, -2.0 * h], Z, X), r, 4.0 * h),
            );
            let ring = k.turned(&meridian(0.6131), ellipse([rho, 0.0], SECTION, true));
            let gone = whole(rho, SECTION) - shared(rho, SECTION, r);
            let want = 3.0 * PI * r * r * 2.0 * h - gone;
            let what = format!("{rho} out");
            wrong.solid(
                (&what, k),
                k.join(&tube, &ring, Subtract),
                (want, 1e-9),
                None,
            );
        }
    }
    wrong.done();
}

/// An ellipse about `(rho, 0)` drawn as one curve from its end `from` (its upper tip, the inner end,
/// the lower tip, the outer end) round to it, backwards or not, and turned as one wall, its joint
/// kept or `closed`.
fn one_wall(k: Kit, rho: f64, (from, back): (usize, bool), closed: bool) -> Brep {
    let [b, a] = SECTION;
    let w = 0.5_f64.sqrt();
    let tips = [p(rho, a), p(rho - b, 0.0), p(rho, -a), p(rho + b, 0.0)];
    let corners = [p(rho - b, a), p(rho - b, -a), p(rho + b, -a), p(rho + b, a)];
    let quarter = |i: usize| {
        let (q, c) = if back {
            ([(from + 4 - i) % 4, (from + 3 - i) % 4], (from + 3 - i) % 4)
        } else {
            ([(from + i) % 4, (from + i + 1) % 4], (from + i) % 4)
        };
        Segment::conic(tips[q[0]], corners[c], tips[q[1]], w).unwrap()
    };
    let region = k.region((0..4).map(quarter).collect());
    let joins = [vec![closed, true, true, true]];
    k.cx(|cx| {
        scx_make::revolve_joined(&region, &joins, &meridian(0.0), Turn::Full, cx)
            .unwrap()
            .body
    })
}

/// An ellipse drawn as one curve from a tip of its longer axis round to it, turned as one wall with
/// or without its joint kept, the tips on the bar's wall: the rim at the joint is the start of one
/// part of the wall and the end of the other. Either way round, and where the joint is on the
/// shorter axis instead.
#[test]
fn a_groove_of_one_wall_is_cut_with_its_joint_on_the_wall() {
    let [r, h] = BAR;
    let want = PI * r * r * 2.0 * h - shared(r, SECTION, r);
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for (from, back) in [(0, false), (0, true), (1, false), (3, true)] {
            for closed in [false, true] {
                let ring = one_wall(k, r, (from, back), closed);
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

/// A ring that dips into the bar's wall from outside, or out of it from inside, by hardly more than
/// the resolution: it stays, however little more it is. The first three depths are nearer the
/// resolution than the rounding of the closed form tells and are the traced route's (row PF12190),
/// the last is past it.
#[test]
fn a_dip_hardly_deeper_than_the_resolution_stays() {
    let [r, h] = BAR;
    let [b, _] = SECTION;
    let bar = PI * r * r * 2.0 * h;
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        for past in [1e-12, 3e-12, 1e-11, 1e-10] {
            let dip = 1e-5 + past;
            for rho in [r + b - dip, r - b + dip] {
                let ring = one_wall(k, rho, (0, false), true);
                let rod = k.rod(&frame([0.0, 0.0, -h], Z, X), r, 2.0 * h);
                let (size, both) = (whole(rho, SECTION), shared(rho, SECTION, r));
                let ops: [(BooleanOp, f64); 3] = [
                    (Subtract, bar - both),
                    (Union, bar + size - both),
                    (Intersect, both),
                ];
                for (op, want) in ops {
                    let what = format!("{op:?}, {rho} out, {past:e} past the resolution");
                    wrong.solid((&what, k), k.join(&rod, &ring, op), (want, 1e-8), None);
                }
            }
        }
    }
    wrong.done();
}
