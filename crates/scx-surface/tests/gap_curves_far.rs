// Written for solidcorex. Apache-2.0.
//! The distance between two curves far from the origin (#4074): the same as at the origin, for the
//! same search, and an end to it where a width is below what rounding lets anything be read to.
//!
//! The control points stand on a grid of 2^-20 mm, so a move by whole millimetres is exact at
//! every place here and the moved pair's distance is the pair's own.
//!
//! Past its knots a spline runs on along its end piece, where its control points bound nothing.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    reason = "fixtures of known-good values; a failure fails the test"
)]

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{
    Aim, Bracket, GapError, Plane, Short, Surface, curve_curve_gap, pcurve_edge_gap,
};

const GRID: f64 = 1_048_576.0;

fn cubic(knots: &[f64], points: &[[f64; 3]], by: [f64; 3]) -> Curve {
    let mut all = vec![0.0; 4];
    all.extend(knots);
    all.extend([1.0; 4]);
    let at = |p: &[f64; 3]| [p[0] + by[0], p[1] + by[1], p[2] + by[2]];
    let points = points.iter().map(at).collect();
    let n = NurbsCurve::new(KnotVector::new(3, all).unwrap(), points, None).unwrap();
    Curve::Nurbs(Arc::new(n))
}

/// Two fits of one curve about 8 long: their knots differ by a hundredth, their points by up to
/// 11 grid steps (1e-5).
fn fits(by: [f64; 3]) -> [Curve; 2] {
    let p = [
        [0.0, 0.5, -0.25],
        [1.5, 1.25, 0.5],
        [3.0, -0.75, 1.0],
        [5.0, 0.25, -0.5],
        [6.5, 1.0, 0.75],
        [8.0, 0.0, 0.25],
    ];
    let off = [
        [3.0, -7.0, 2.0],
        [-9.0, 4.0, 11.0],
        [5.0, 8.0, -6.0],
        [-2.0, -10.0, 7.0],
        [10.0, 1.0, -4.0],
        [-6.0, 9.0, 3.0],
    ];
    let mut q = p;
    for (q, o) in q.iter_mut().zip(off) {
        for (q, o) in q.iter_mut().zip(o) {
            *q += o / GRID;
        }
    }
    [cubic(&[0.25, 0.6], &p, by), cubic(&[0.26, 0.59], &q, by)]
}

fn unit() -> Extent1d {
    Extent1d::new(0.0, 1.0).unwrap()
}

fn gap(a: &Curve, b: &Curve, aim: Aim, m: &mut Budget, s: &Stop) -> Result<Bracket, GapError> {
    curve_curve_gap(a, &unit(), b, &unit(), aim, m, s)
}

/// The places tried, each a move by whole millimetres.
const PLACES: [[f64; 3]; 5] = [
    [1000.0, -700.0, 400.0],
    [1500.0, -1050.0, 600.0],
    [0.0, 10_000.0, 0.0],
    [-7000.0, 4900.0, 10_000.0],
    [1e6, -7e5, 4e5],
];

/// Asked to 1e-9, as a stitch asks, or against an allowance.
#[test]
fn two_fits_of_one_curve_are_read_alike_wherever_they_stand() {
    let [a, b] = fits([0.0; 3]);
    for aim in [Aim::Width(1e-9), Aim::near(1e-5), Aim::Against(1e-5)] {
        for swapped in [false, true] {
            let ask = |a: &Curve, b: &Curve| {
                let mut m = Budget::new(20_000);
                let (a, b) = if swapped { (b, a) } else { (a, b) };
                let got = gap(a, b, aim, &mut m, &Stop::new());
                (got.unwrap_or_else(|e| panic!("{aim:?}: {e:?}")), m.used())
            };
            let (home, work) = ask(&a, &b);
            for by in PLACES {
                let [a, b] = fits(by);
                let (got, used) = ask(&a, &b);
                assert!(aim.met(got), "{aim:?} {by:?}: {got:?}");
                // both hold the one distance
                assert!(
                    got.lower() <= home.upper() && home.lower() <= got.upper(),
                    "{aim:?} {by:?}: {got:?} and {home:?}"
                );
                assert_eq!(got.exceeds(1e-5), home.exceeds(1e-5), "{aim:?} {by:?}");
                assert!(
                    used <= work + work / 20 + 8,
                    "{aim:?} {by:?}: {used} and {work}"
                );
            }
        }
    }
}

/// The grant it needs is enough, one less is run out, and a stop is a stop.
#[test]
fn a_far_pair_pays_for_its_move_and_stops() {
    let [a, b] = fits(PLACES[1]);
    let aim = Aim::Width(1e-9);
    let mut m = Budget::unlimited();
    let whole = gap(&a, &b, aim, &mut m, &Stop::new()).unwrap();
    let need = m.used();
    let mut exact = Budget::new(need);
    assert_eq!(gap(&a, &b, aim, &mut exact, &Stop::new()), Ok(whole));
    // short of the last unit, after the move's own two, within them, and of any
    for grant in [need - 1, 2, 1, 0] {
        let mut m = Budget::new(grant);
        match gap(&a, &b, aim, &mut m, &Stop::new()) {
            Err(GapError::Undecided {
                why: Short::Exhausted(e),
                reached,
            }) => {
                assert_eq!(e.limit, grant);
                assert!(reached.lower() <= whole.upper() && whole.lower() <= reached.upper());
            }
            other => panic!("{grant}: {other:?}"),
        }
    }
    let stop = Stop::new();
    stop.set();
    let mut m = Budget::unlimited();
    assert!(matches!(
        gap(&a, &b, aim, &mut m, &stop),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        })
    ));
    assert_eq!(m.used(), 0);
}

/// A long curve is moved over the stretch asked alone: four times the knots, the same work.
#[test]
fn the_move_takes_no_more_than_the_stretch_asked() {
    let wave = |n: u32, by: f64, off: f64| {
        let knots: Vec<f64> = (1..n).map(|i| f64::from(i) / f64::from(n)).collect();
        let at = |i: u32| {
            let y = f64::from(i % 5) / 8.0 + off * f64::from(i % 3) / GRID;
            [by + f64::from(i), y, 0.0]
        };
        cubic(&knots, &(0..n + 3).map(at).collect::<Vec<_>>(), [0.0; 3])
    };
    let work = [512_u32, 2048].map(|n| {
        let (a, b) = (wave(n, 1e5, 0.0), wave(n, 1e5, 5.0));
        // spans 8 to 12 of the one, 7 to 13 of the other
        let part = |lo: u32, hi: u32| {
            Extent1d::new(f64::from(lo) / f64::from(n), f64::from(hi) / f64::from(n)).unwrap()
        };
        let (ao, bo) = (part(8, 12), part(7, 13));
        let mut m = Budget::new(100_000);
        let aim = Aim::Width(1e-9);
        curve_curve_gap(&a, &ao, &b, &bo, aim, &mut m, &Stop::new()).unwrap();
        m.used()
    });
    assert!(work[1] <= work[0] + work[0] / 10, "{work:?}");
}

/// `points` on the knots 0, 0, 1, 2, 2: two straight pieces, each running on past its end.
fn bent(points: [[f64; 3]; 3]) -> Curve {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
    ))
}

/// Both one-sided gaps of `a` and `b` over `over` hold `truth`, and tell it from 1e-5.
fn both_hold(a: &Curve, b: &Curve, over: [f64; 2], truth: f64, what: &str) {
    let over = Extent1d::new(over[0], over[1]).unwrap();
    for (a, b) in [(a, b), (b, a)] {
        let mut m = Budget::new(20_000);
        let aim = Aim::Against(1e-5);
        let got = curve_curve_gap(a, &over, b, &over, aim, &mut m, &Stop::new());
        let got = got.unwrap_or_else(|e| panic!("{what} {over:?}: {e:?}"));
        // the way back is shorter than `truth` by 2e-12 of it
        let near = truth * (1.0 - 1e-11);
        assert!(
            got.lower() <= truth && near <= got.upper(),
            "{what} {over:?}: {got:?}"
        );
        assert_eq!(
            got.exceeds(1e-5),
            Some(truth > 1e-5),
            "{what} {over:?}: {got:?}"
        );
    }
}

/// Two lines that leave one another by 2e-6 a unit from the middle knot on, asked nine units past
/// the last knot and, run backwards, before the first: 2e-5 apart there and 2e-6 within the knots.
/// The far first pole is not among those moved, and the others stand 2e-6 apart at most.
#[test]
fn a_spline_past_its_knots_is_not_held_by_its_points() {
    for x in [0.0, 1e5] {
        let line = |z: f64| [[x - 1.0, 0.0, 1e5 * z], [x, 0.0, 0.0], [x + 1.0, 0.0, z]];
        let back = |z: f64| {
            let [p, q, r] = line(z);
            [r, q, p]
        };
        let ahead = [0.0, 2e-6].map(|z| bent(line(z)));
        let before = [0.0, 2e-6].map(|z| bent(back(z)));
        for (over, truth) in [([1.0, 11.0], 2e-5), ([1.0, 5.0], 8e-6), ([1.0, 2.0], 2e-6)] {
            both_hold(&ahead[0], &ahead[1], over, truth, "past the last");
            let over = [2.0 - over[1], 2.0 - over[0]];
            both_hold(&before[0], &before[1], over, truth, "before the first");
        }
    }
}

/// The same where every pole of the one stands within 2e-6 of the other's, so that the whole nets,
/// not moved, are read alike too: at the origin the bound of the poles stated 2e-6 for 3.8e-5.
#[test]
fn near_poles_do_not_hold_two_splines_past_their_knots() {
    for x in [0.0, 1e5] {
        let line = |z: f64| [[x - 1.0, 0.0, 0.0], [x, 0.0, -z], [x + 1.0, 0.0, z]];
        let [a, b] = [0.0, 2e-6].map(|z| bent(line(z)));
        both_hold(&a, &b, [1.0, 11.0], 3.8e-5, "past the last");
        both_hold(&a, &b, [1.0, 2.0], 2e-6, "within");
        let [a, b] = [0.0, 2e-6].map(|z| {
            let [p, q, r] = line(z);
            bent([r, q, p])
        });
        both_hold(&a, &b, [-9.0, 1.0], 3.8e-5, "before the first");
        both_hold(&a, &b, [0.0, 1.0], 2e-6, "within");
    }
}

/// A curve of degree 2 over `knots` with its control points in the plane at `x`.
fn flat(knots: &[f64], points: &[[f64; 2]], x: f64) -> Curve {
    let points = points.iter().map(|p| [x + p[0], p[1], 0.0]).collect();
    let knots = KnotVector::new(2, knots.to_vec()).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// Two curves of like control points, the one run backwards, with two knots `u` and `v` beside an
/// end of the window [0, 1]. Where `1 - u` and `1 - v` are exact they are copies. Where they are
/// rounded the first spans are not in one proportion and the curves stand over 0.04 apart, though
/// each knot is the other's reflection to the last digit. Whole, the second has two poles more,
/// which the move leaves out: only what is moved looks alike. Cut to the window by hand it looks so
/// at once, and at the origin.
#[test]
fn a_reflection_of_rounded_knots_is_no_copy() {
    let poles = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0].map(|x| [x, f64::from(u8::from(x == 1.0))]);
    let back = [4, 3, 2, 1, 0].map(|i: usize| poles[i]);
    let ulp = f64::EPSILON;
    for (u, v, copies) in [(0.8e-16, 2.5e-16, false), (0.5 * ulp, ulp, true)] {
        let whole = [0.0, 0.0, 0.0, u, v, 1.0, 1.0, 2.0, 2.0, 2.0];
        let knots = [-1.0, 0.0, 0.0, 1.0 - v, 1.0 - u, 1.0, 1.0, 1.0];
        for (x, cut) in [(1e5, false), (0.0, false), (0.0, true), (1e5, true)] {
            let a = flat(&knots, &back, x);
            let b = if cut {
                flat(&whole[..8], &poles[..5], x)
            } else {
                flat(&whole, &poles, x)
            };
            for (a, b) in [(&a, &b), (&b, &a)] {
                let mut m = Budget::new(20_000);
                let got = gap(a, b, Aim::Against(1e-5), &mut m, &Stop::new());
                let what = format!("{u:e} at {x}, cut {cut}: {got:?}");
                let (Ok(g) | Err(GapError::Undecided { reached: g, .. })) = got else {
                    panic!("{what}");
                };
                if copies {
                    assert!(g.lower() <= 1e-15, "{what}");
                    // whole at the origin nothing is moved, and a search need not decide it
                    assert!(g.upper() <= 1e-5 || (x == 0.0 && !cut), "{what}");
                } else {
                    assert!(g.upper() > 0.04, "{what}");
                }
            }
        }
    }
}

/// Two rational curves whose control points round to the same numbers and whose stored `w P` do
/// not: they are evaluated from those, so they are not at no distance.
#[test]
fn rational_curves_are_bounded_by_their_stored_numerators() {
    let w = 1.98;
    let (h, next) = (0..100)
        .map(|i| 130_000.0 + f64::from(i))
        .map(|h: f64| (h, h.next_up()))
        .find(|(h, next)| h / w == next / w)
        .unwrap();
    let curve = |h: f64| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[h, 0.0, 0.0], [130_200.0, 0.0, 0.0]];
        let n = NurbsCurve::from_homogeneous(knots, points, vec![w; 2]).unwrap();
        Curve::Nurbs(Arc::new(n))
    };
    let (a, b) = (curve(h), curve(next));
    let mut m = Budget::new(1_000);
    let got = gap(&a, &b, Aim::Against(1e-5), &mut m, &Stop::new()).unwrap();
    let apart = (next - h) / w;
    assert!(
        got.upper() >= apart * (1.0 - 1e-12),
        "{got:?} and {apart:e}"
    );
    assert!(got.upper() <= 1e-5, "{got:?}");
}

/// Two curves too large to be read to the width asked: the search ends by itself, says that
/// rounding held it, and its bracket still holds the distance.
#[test]
fn a_width_below_rounding_ends_the_search() {
    let large = |by: f64| {
        let p = [
            [0.0, by, 0.0],
            [3e6, 1e6, by],
            [6e6, -1e6, 0.0],
            [9e6, by, 0.0],
        ];
        cubic(&[], &p, [0.0; 3])
    };
    let (a, b) = (large(0.0), large(4.0));
    let mut m = Budget::new(2_000_000);
    match gap(&a, &b, Aim::Width(1e-12), &mut m, &Stop::new()) {
        Err(GapError::Undecided {
            why: Short::Precision,
            reached,
        }) => {
            // at the start the two stand 4 apart, and no point is moved by more than 4
            assert!(reached.upper() > 0.0 && reached.lower() <= 4.0 + 1e-6);
            assert!(reached.width() < 1e-6, "{reached:?}");
        }
        other => panic!("{other:?} after {}", m.used()),
    }
    assert!(m.used() < 500_000, "{}", m.used());
}

/// The same end for a surface's side (#1607): a flat spline face 10,000 wide standing 100,000 out,
/// asked to 1e-9 how far a line 3e-7 off lies from its side.
#[test]
fn a_far_flat_spline_side_ends_its_search() {
    let from = Point3::new(1e5 + 0.3, 1e5 - 0.7, 1e5 + 0.1);
    let z = Vec3::new(0.3, -0.5, 0.8).normalized();
    let frame = Frame::new(from, z.unwrap().as_vec(), Vec3::new(1.0, 0.2, 0.0)).unwrap();
    let size = Extent2d::from_bounds(0.0, 0.0, 1e4, 1e4).unwrap();
    let flat = Surface::from(Plane::new(frame));
    let side = Surface::Nurbs(Arc::new(flat.to_nurbs(&size).unwrap()));
    let [a, b] = [0.0, 1e4].map(|x| side.point(Point2::new(x, 0.0)));
    let off = frame.z().as_vec() * 3e-7;
    let run = (b - a) * 1e-4;
    let line = Curve::from(Line::new(a + off, run).unwrap());
    let along = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
    let over = Extent1d::new(0.0, 1e4).unwrap();
    let mut m = Budget::new(1_000_000);
    let got = pcurve_edge_gap(
        &side,
        &Curve2::Line(along),
        &line,
        &over,
        Aim::Width(1e-9),
        &mut m,
        &Stop::new(),
    );
    let reached = match got {
        Ok(b)
        | Err(GapError::Undecided {
            reached: b,
            why: Short::Precision,
        }) => b,
        other => panic!("{other:?}"),
    };
    assert!(reached.lower() <= 3e-7 + 1e-9 && reached.upper() >= 3e-7 - 1e-9);
    assert!(m.used() < 40_000, "{}", m.used());
}
