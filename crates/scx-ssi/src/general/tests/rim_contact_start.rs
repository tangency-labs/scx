// Written for solidcorex. Apache-2.0.
//! Two drafted walls that touch along a side they share, both feet in one plane (row PF7882).
//! The walls: a quarter of the ellipse of semi-axes 10 and 15 about the origin, and of the
//! ellipse of semi-axes 20 and 7.5 about (0, 7.5), each leaning by one slope, as nets fitted
//! within 1e-6. The ellipses touch at (0, 15) with one normal, so the walls touch along the line
//! `(0, 15 - slope z, z)`; they cross at `y = 1` alone, below the second quarter, which starts at
//! `y = 7.5`, so the walls meet nowhere else.
//!
//! Beside the touch each foot stays within the resolution of the other wall for about a
//! hundredth of a millimetre. The far end of that way was taken for the start of a crossing
//! curve, its march stalled, and the pair was refused. Most of the pairs of nets also cross
//! 1e-5 to 1e-4 beside the touch, their slopes 1e-6 apart there: the fits' doing, and left out only
//! where the caller says how far each net may stand from its wall.

#![allow(clippy::unwrap_used)]

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_curve::{Curve, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{DraftWall, Procedural, Surface};

use super::super::rim_curves::first_touch_is_whole;
use super::super::{SsiError, Traced, intersect_crossing_under};

const RES: f64 = 1e-5;
const HIGH: f64 = 20.0;

/// The net of the wall raised `high` along `z` from the quarter of the ellipse about `(0, c)`
/// from its semi-axis `a` in `x` to `b` in `y`, leaning by `slope`, with the fit's stated bound.
fn wall(c: f64, [a, b]: [f64; 2], slope: f64, high: f64) -> (Surface, Extent2d, Length) {
    let mm = Length::from_mm;
    let z = Vec3::new(0.0, 0.0, 1.0);
    let at = Frame::new(Point3::new(0.0, c, 0.0), z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let oval = Curve::Ellipse(Ellipse::new(at, mm(a), mm(b), Sense::Forward).unwrap());
    let quarter = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    let tall = Extent1d::new(0.0, high).unwrap();
    let w = DraftWall::new(&oval, quarter, z, slope, tall, mm(0.1 * RES)).unwrap();
    let made = Procedural::new(w).unwrap();
    let net = made.net().clone();
    let e = net.domain();
    (Surface::Nurbs(Arc::new(net)), e, mm(made.bound()))
}

fn asked(
    [p, q]: [&(Surface, Extent2d, Length); 2],
    gaps: [Length; 2],
    proofs: Proofs,
) -> Result<Traced, SsiError> {
    intersect_crossing_under(
        &p.0,
        &p.1,
        &q.0,
        &q.1,
        [Accuracy::new(Length::from_mm(RES)).unwrap(); 2],
        gaps,
        &[],
        Resolution::new(Length::from_mm(RES)).unwrap(),
        Length::from_mm(1e-3),
        true,
        proofs,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|d| d.settle_with(|_| {}).0)
    .map_err(|e| e.error)
}

fn slope(deg: f64) -> f64 {
    scx_num::fmath::tan(deg.to_radians())
}

/// Whether the nets, read at height `z`, cross farther beside their touch than the resolution:
/// wall `a` past wall `b` in `y` at one `x`, somewhere from [`RES`] to twenty times it. The walls
/// themselves never do: there the second ellipse stands outside the first. The nets do or do not
/// by the errors of their fits, each within its bound, so no lean or height tells it beforehand. A
/// witness for these pairs: read on a grid, it is no proof that other nets do not cross.
fn nets_cross_beside(
    a: &(Surface, Extent2d, Length),
    b: &(Surface, Extent2d, Length),
    z: f64,
) -> bool {
    let y_at = |w: &(Surface, Extent2d, Length), x: f64| {
        // `x` falls from the semi-axis to 0 at the touch
        let (mut lo, mut hi) = (w.1.min().x, w.1.max().x);
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if w.0.point(Point2::new(mid, z)).x > x {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        w.0.point(Point2::new(0.5 * (lo + hi), z)).y
    };
    // 1e-13: over the rounding of a `y` near 15, under the 1e-11 such a crossing is deep
    (11..=200).any(|k| {
        let x = 0.1 * RES * f64::from(k);
        y_at(b, x) - y_at(a, x) < -1e-13
    })
}

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The touch is the whole answer, one curve from the bottom to the lower top: at both leans,
/// whichever wall is higher, in both modes and orders. Where the nets' own crossing beside it is
/// left out for the fits, the answer says so, and only there: where they cross farther from the
/// touch than the resolution at an end of the shared side. Nearer, the two lines are one.
#[test]
fn walls_that_touch_along_their_shared_side_meet_there() {
    let heights = [[HIGH, HIGH], [0.5 * HIGH, HIGH], [1.25 * HIGH, HIGH]];
    let mut seen = [false; 2];
    for deg in [5.0, -5.0] {
        let lean = slope(deg);
        for [ha, hb] in heights {
            let a = wall(0.0, [10.0, 15.0], lean, ha);
            let b = wall(7.5, [20.0, 7.5], lean, hb);
            let left_out = [0.0, ha.min(hb)]
                .iter()
                .any(|&z| nets_cross_beside(&a, &b, z));
            seen[usize::from(left_out)] = true;
            for [p, q] in [[&a, &b], [&b, &a]] {
                for proofs in MODES {
                    let what = format!("{deg} {ha} {hb} {proofs:?}");
                    let t = asked([p, q], [p.2, q.2], proofs)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    assert!(t.touches.is_empty() && t.coincident.is_empty(), "{what}");
                    let [c] = t.branches.as_slice() else {
                        panic!("{what}: {} curves", t.branches.len());
                    };
                    let (lo, hi) = c.curve.knot_vector().ends();
                    let c = Curve::Nurbs(Arc::clone(&c.curve));
                    let [p, m, q] = [lo, 0.5 * (lo + hi), hi].map(|at| c.point(at));
                    let far = |p: Point3| p.x.abs().max((p.y - 15.0 + lean * p.z).abs());
                    assert!([p, m, q].map(far).into_iter().all(|d| d <= RES), "{what}");
                    let z = [p.z.min(q.z), p.z.max(q.z)];
                    let top = ha.min(hb);
                    let ends = z[0].abs().max((z[1] - top).abs());
                    assert!(ends <= RES, "{what} {z:?}");
                    assert_eq!(t.by_fits, left_out, "{what}");
                }
            }
        }
    }
    assert_eq!(seen, [true; 2], "pairs of both kinds");
}

/// The debt of a meeting left out is stated beside whatever else the answer owes: neither hides
/// the other, and it is stated once.
#[test]
fn a_meeting_left_out_is_owed_beside_another_debt() {
    let of = |owed, by_fits| {
        let t = Traced {
            owed,
            by_fits,
            ..Traced::default()
        };
        t.debts().collect::<Vec<_>>()
    };
    let (retry, strip) = (Owed::ScxRetry, Owed::RimStripWidth);
    assert_eq!(of(Some(retry), true), [retry, strip]);
    assert_eq!(of(None, true), [strip]);
    assert_eq!(of(Some(strip), true), [strip]);
    assert_eq!(of(Some(retry), false), [retry]);
}

/// The control: the same two nets leaning in, asked as surfaces of their own. Then they really
/// cross some 3e-5 beside the line, over the resolution, and no answer may hold the line alone: the
/// pair is refused, as before.
#[test]
fn nets_that_stand_for_nothing_else_keep_the_crossing_beside_their_touch() {
    let a = wall(0.0, [10.0, 15.0], slope(5.0), HIGH);
    let b = wall(7.5, [20.0, 7.5], slope(5.0), HIGH);
    for pair in [[&a, &b], [&b, &a]] {
        for proofs in MODES {
            let got = asked(pair, [Length::from_mm(0.0); 2], proofs);
            // refused at the crossing's start, not answered with the line alone
            assert!(
                matches!(got, Err(SsiError::Unresolved { .. })),
                "{proofs:?}: {got:?}"
            );
        }
    }
}

/// Two exact nets, `x = s`, `y = c s (s - off) + s z / 200` for one and `y = s z / 200` for the
/// other, cross along `s = 0` and `s = off` and stand `c off^2 / 4` apart between, at most 1.7e-8,
/// far under the resolution. Told of no fits, neither line is dropped for the other: both are
/// answered whole, at their places, with nothing owed for fits. The twist keeps the nets from
/// being extrusions, which have a method of their own.
#[test]
fn exact_nets_that_cross_twice_within_the_resolution_keep_both_lines() {
    let r = 10.0;
    for off in [2e-5, 1e-3] {
        let sheet = |c: f64| {
            let row = |z: f64| {
                let y = |s: f64| s * z / 200.0;
                let y = [y(0.5 * r) - 0.5 * c * off * r, y(r) + c * r * (r - off)];
                [[0.0, 0.0, z], [0.5 * r, y[0], z], [r, y[1], z]]
            };
            ruled(2, &row(0.0), &row(HIGH))
        };
        let (a, b) = (sheet(0.0656), sheet(0.0));
        for pair in [[&a, &b], [&b, &a]] {
            for proofs in MODES {
                let t = asked(pair, [Length::ZERO; 2], proofs)
                    .unwrap_or_else(|e| panic!("{off} {proofs:?}: {e:?}"));
                let mut across: Vec<f64> = t
                    .branches
                    .iter()
                    .map(|b| {
                        let (lo, hi) = b.curve.knot_vector().ends();
                        let c = Curve::Nurbs(Arc::clone(&b.curve));
                        let [x0, x, x1] = [lo, 0.5 * (lo + hi), hi].map(|t| c.point(t).x);
                        assert!((x0 - x).abs() < 1e-12 && (x1 - x).abs() < 1e-12);
                        x
                    })
                    .collect();
                across.sort_by(f64::total_cmp);
                let [near, far] = across[..] else {
                    panic!("{off} {proofs:?}: {across:?}");
                };
                assert!(
                    near.abs() < 1e-12 && (far - off).abs() < 1e-12,
                    "{off} {proofs:?}: {across:?}"
                );
                assert!(!t.by_fits, "{off} {proofs:?}");
            }
        }
    }
}

/// The net of degree 1 or 2 along its rows `low` (at `v = 0`) and `top` (at `v = 1`).
fn ruled(degree: usize, low: &[[f64; 3]], top: &[[f64; 3]]) -> (Surface, Extent2d, Length) {
    let pts = low.iter().zip(top).flat_map(|(l, t)| [*l, *t]).collect();
    let spans = u32::try_from(low.len() - degree).unwrap();
    let mut knots = vec![0.0; degree];
    knots.extend((0..=spans).map(f64::from));
    knots.extend(vec![f64::from(spans); degree]);
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let across = KnotVector::new(degree, knots).unwrap();
    let net = Net::new(low.len(), 2, pts).unwrap();
    let n = NurbsSurface::new(across, up, net, None).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e, Length::from_mm(1e-6))
}

/// Two tapered walls, both narrowing to the point `(0, 0, 2)`: a flat one, and one of a folded
/// foot whose first and last spans cross it 0.006 apart, over the heights 0 to 0.1 and 0.075 to
/// 0.17125 (the middle one crosses its plane above it). The meetings' heights overlap and their
/// ends differ: both are answered over their whole heights.
#[test]
fn tapered_walls_that_cross_twice_at_overlapping_heights_keep_both() {
    let to_apex = |foot: &[[f64; 3]], by: f64| -> Vec<[f64; 3]> {
        let at = |p: &[f64; 3]| [p[0] * by, p[1] * by, 2.0 - (2.0 - p[2]) * by];
        foot.iter().map(at).collect()
    };
    let flat = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    let fold = [
        [-0.004, -0.02, -0.4],
        [-0.002, 0.02, 0.4],
        [0.002, -0.02, 0.4],
        [0.004, 0.02, -0.25],
    ];
    let a = ruled(1, &flat, &to_apex(&flat, 0.9));
    let b = ruled(1, &fold, &to_apex(&fold, 0.95));
    for [p, q] in [[&a, &b], [&b, &a]] {
        for gaps in [[Length::ZERO; 2], [p.2, q.2]] {
            for proofs in MODES {
                let got = asked([p, q], gaps, proofs);
                let t = got.unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
                for (x, z0, z1) in [(-0.003, 0.0, 0.1), (0.003, 0.075, 0.17125)] {
                    let on = |z: f64| Point3::new(x * (2.0 - z) / (2.0 - z0), 0.0, z);
                    let held = t.branches.iter().any(|b| {
                        let (lo, hi) = b.curve.knot_vector().ends();
                        let c = Curve::Nurbs(Arc::clone(&b.curve));
                        let ends = [c.point(lo), c.point(hi)];
                        [z0, z1]
                            .iter()
                            .all(|&z| ends.iter().any(|e| (*e - on(z)).length() <= 2.0 * RES))
                    });
                    assert!(held, "{proofs:?} {gaps:?}: no whole curve at {x}");
                }
            }
        }
    }
}

/// `x = s`, `y = c s (s - g(z))` and the plane `y = 0`, `g` from 2e-5 at the foot to 0.05 at the
/// top, told as nets fitted within 1e-6: they touch along `s = 0`, and cross along `s = g(z)`. At
/// the foot the crossing is within the fits' errors of the touch; further up the walls between
/// stand 4e-5 apart, forty times the fits. Its start says nothing of the whole curve: both are
/// answered, and nothing is owed for the fits.
#[test]
fn a_crossing_that_starts_within_the_fits_and_leaves_the_touch_is_kept() {
    let (c, r) = (0.0656, 10.0);
    let row = |off: f64, z: f64| {
        [
            [0.0, 0.0, z],
            [0.5 * r, -0.5 * c * off * r, z],
            [r, c * r * (r - off), z],
        ]
    };
    let a = ruled(2, &row(2e-5, 0.0), &row(0.05, HIGH));
    let flat = |z: f64| [[0.0, 0.0, z], [0.5 * r, 0.0, z], [r, 0.0, z]];
    let b = ruled(2, &flat(0.0), &flat(HIGH));
    for [p, q] in [[&a, &b], [&b, &a]] {
        for proofs in MODES {
            let got = asked([p, q], [p.2, q.2], proofs);
            let t = got.unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
            let on = t.branches.iter().any(|b| {
                let (lo, hi) = b.curve.knot_vector().ends();
                let c = Curve::Nurbs(Arc::clone(&b.curve));
                [lo, hi]
                    .iter()
                    .any(|&u| (c.point(u) - Point3::new(0.05, 0.0, HIGH)).length() <= 10.0 * RES)
            });
            assert!(on, "{proofs:?}: the crossing is lost");
            assert!(t.branches.len() == 2 && !t.by_fits, "{proofs:?}");
        }
    }
}

/// `x = s`, `y = c s (s - g(z))` over `0 <= s <= wide`, `g` a hair, `near`, but for a rise to
/// `high` and back over the heights 10.02 to 10.29, a quartic there with one tangent at its ends.
fn sheet_with_a_rise([near, high]: [f64; 2], wide: f64) -> (Surface, Extent2d, Length) {
    let (c, from, to) = (0.0656, 10.02, 10.29);
    let rise = 16.0 / 6.0 * (high - near);
    let part = |lo: f64, hi: f64, i: u32| lo + (hi - lo) * 0.25 * f64::from(i);
    let heights = (0..4).map(|i| part(0.0, from, i));
    let heights = heights.chain((1..4).map(|i| part(from, to, i)));
    let heights = heights.chain((1..=4).map(|i| part(to, HIGH, i)));
    let rows: Vec<(f64, f64)> = heights
        .enumerate()
        .map(|(i, z)| (z, if i == 5 { near + rise } else { near }))
        .collect();
    let pts = [0_u32, 1, 2]
        .iter()
        .flat_map(|i| {
            let row = |&(z, g): &(f64, f64)| match i {
                0 => [0.0, 0.0, z],
                1 => [0.5 * wide, -0.5 * c * g * wide, z],
                _ => [wide, c * wide * (wide - g), z],
            };
            rows.iter().map(row).collect::<Vec<_>>()
        })
        .collect();
    let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, wide, wide, wide]).unwrap();
    let up = [vec![0.0; 5], vec![from; 3], vec![to; 3], vec![HIGH; 5]].concat();
    let up = KnotVector::new(4, up).unwrap();
    let net = Net::new(3, rows.len(), pts).unwrap();
    let n = NurbsSurface::new(across, up, net, None).unwrap();
    let e = n.domain();
    (Surface::Nurbs(Arc::new(n)), e, Length::from_mm(1e-6))
}

/// A touch is one only where no second line leaves it, over a short span of one wall too. The
/// line runs 2e-5 or 1e-3 beside the touch and leaves it to 0.05 away and back over 0.27 of its
/// 20 of height, the walls 4e-5 apart between: past the fits' errors and past the coincidence.
/// None of 65 even heights is in that span. Without the rise the same nets touch whole. Alone the
/// touch is only where no line runs beside it at all: 2e-5 is past the coincidence across, though
/// the walls between are far within it.
#[test]
fn a_line_that_leaves_the_touch_over_a_short_span_is_seen() {
    let mm = Length::from_mm;
    let even = |i: u32| HIGH * f64::from(i) / 64.0;
    assert!((0..=64).all(|i| !(10.02..=10.29).contains(&even(i))));
    let acc = [Accuracy::new(mm(RES)).unwrap(); 2];
    let res = Resolution::new(mm(RES)).unwrap();
    for wide in [10.0, 0.12] {
        let flat = |z: f64| [[0.0, 0.0, z], [0.5 * wide, 0.0, z], [wide, 0.0, z]];
        let b = ruled(2, &flat(0.0), &flat(HIGH));
        for near in [0.0, 2e-5, 1e-3] {
            for (high, whole) in [(near, true), (0.05, false)] {
                let alone = near == 0.0 && whole;
                let a = sheet_with_a_rise([near, high], wide);
                for [p, q] in [[&a, &b], [&b, &a]] {
                    for band in [Some(2e-6), None] {
                        let got = first_touch_is_whole([&p.0, &q.0], [&p.1, &q.1], acc, res, band);
                        let want = Some([whole, alone]);
                        assert_eq!(got, want, "{wide} {near:e} {high} {band:?}");
                    }
                }
            }
        }
    }
}
