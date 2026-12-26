// Written for solidcorex. Apache-2.0.
//! The pin's five `fillet_law/arc_length.rs` unit tests (#34847), and t2's rational line of
//! weights 1 and 3 (review 1218zzGN: half its length at `t = 0.25`).
#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::interval::Ivl;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::*;
use crate::blend::{Law, LawRound, Measure};

fn node(t: f64) -> Node {
    // s = t^5 / 5 + t: an exact quintic, reproduced exactly
    let slopes = Slopes {
        ds: t * t * t * t + 1.0,
        dds: 4.0 * t * t * t,
    };
    Node {
        t,
        s: t * t * t * t * t / 5.0 + t,
        below: slopes,
        above: slopes,
    }
}

/// The half circle of radius 5 about `(0, 0, 6)` from `-y` to `+y` through `+x`: two
/// rational quadratic quarters, knots `0, 0.5, 1` (the pin's `Ellipse::arc` of the same
/// arc). Its parameter does not run with its angle.
fn half_circle() -> Curve {
    let w = FRAC_1_SQRT_2;
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, -5.0, 6.0],
        [5.0, -5.0, 6.0],
        [5.0, 0.0, 6.0],
        [5.0, 5.0, 6.0],
        [0.0, 5.0, 6.0],
    ];
    let c = NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0, w, 1.0])).unwrap();
    Curve::Nurbs(Arc::new(c))
}

/// A straight edge from `0` to `x = 1` as a rational line of weights `w0` and `w1`.
fn rational_line(w0: f64, w1: f64) -> Curve {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points, Some(vec![w0, w1])).unwrap(),
    ))
}

#[test]
fn hermite_reproduces_a_quintic_and_its_derivatives() {
    let (n0, n1) = (node(0.3), node(1.1));
    for i in 0..=10 {
        let t = 0.3 + 0.08 * f64::from(i);
        let [s, ds, dds] = hermite(n0, n1, t);
        let e = node(t);
        assert!((s - e.s).abs() < 1e-14, "{t}: {s} {}", e.s);
        assert!((ds - e.below.ds).abs() < 1e-13, "{t}: {ds} {}", e.below.ds);
        assert!(
            (dds - e.below.dds).abs() < 1e-12,
            "{t}: {dds} {}",
            e.below.dds
        );
        // the ring's form is the same polynomial (its coefficients taken about the middle
        // in f64, so to their rounding: the map is sampled, Owed::LawArcLength), and an
        // interval of it holds the point
        let [sr, dsr] = hermite_over(n0, n1, Ivl::new(t, t + 1e-9));
        assert!(sr.lo - 1e-14 <= s && s <= sr.hi + 1e-14, "{t}: {sr:?} {s}");
        assert!(
            dsr.lo - 1e-12 <= ds && ds <= dsr.hi + 1e-12,
            "{t}: {dsr:?} {ds}"
        );
        // across the whole piece the enclosure stays near the lengths' rise, not their sum
        let [whole, _] = hermite_over(n0, n1, Ivl::new(0.3, 1.1));
        assert!(
            whole.lo >= n0.s - 0.5 && whole.hi <= n1.s + 0.5,
            "{whole:?}"
        );
    }
}

/// On a half circle of radius 5 (a rational curve), `u` runs with the angle: the share of
/// the interval `u` has come is the share of the half turn, on the arc and a quarter of
/// its interval past each end, and `u'` and `u''` are the map's own slopes.
#[test]
fn a_half_circle_maps_to_its_angle() {
    let curve = half_circle();
    let (t0, t1) = (0.0, 1.0);
    let map = ArcLengthMap::for_edge(&curve, [t0, t1], 1.0).unwrap();
    let angle = |t: f64| {
        let p = curve.point(t);
        scx_num::fmath::atan2(p.y, p.x)
    };
    let mut worst: (f64, f64) = (0.0, 0.0);
    for i in 0..=60 {
        let t = t0 + (t1 - t0) * (-0.25 + 1.5 * f64::from(i) / 60.0);
        let share = (map.map(t) - t0) / (t1 - t0);
        let want = (angle(t) + PI / 2.0) / PI;
        if (share - want).abs() > worst.0 {
            worst = ((share - want).abs(), t);
        }
        let h = 1e-5 * (t1 - t0);
        // (finite differences only off the knots, where u'' has two values)
        if [t0, 0.5 * (t0 + t1), t1]
            .iter()
            .any(|&knot| (t - knot).abs() < 2.0 * h)
        {
            continue;
        }
        let [_, du, ddu] = map.values(t, Approach::Above);
        let fd = (map.map(t + h) - map.map(t - h)) / (2.0 * h);
        let fdd = (map.map(t + h) - 2.0 * map.map(t) + map.map(t - h)) / (h * h);
        assert!((du - fd).abs() < 1e-7 * (1.0 + du.abs()), "{t}: {du} {fd}");
        assert!(
            (ddu - fdd).abs() < 1e-3 * (1.0 + ddu.abs()),
            "{t}: {ddu} {fdd}"
        );
        // the ring's value and slope are the point's
        let [u, du_r] = map.over(t);
        assert!((u - map.map(t)).abs() < 1e-15 && (du_r - du).abs() < 1e-12);
    }
    assert!(worst.0 < 1e-11, "{worst:?} on [{t0}, {t1}]");
    assert!((map.map(t0) - t0).abs() < 1e-14 && (map.map(t1) - t1).abs() < 1e-12);
}

/// A linear law from 1 to 2 along the same half circle, both ways round, read as the
/// station reads it: at each point the radius is 1 plus the share of the half turn come
/// from the law's start, its slope by the parameter that share's, to `1e-11`; and an
/// interval of parameters across the map's nodes encloses every point's value.
#[test]
fn a_linear_law_runs_with_the_angle_of_a_half_circle() {
    let curve = half_circle();
    let (t0, t1) = (0.0, 1.0);
    let map = Arc::new(ArcLengthMap::for_edge(&curve, [t0, t1], 0.5).unwrap());
    let angle = |t: f64| {
        let p = curve.point(t);
        scx_num::fmath::atan2(p.y, p.x)
    };
    for reverse in [false, true] {
        let (origin, scale) = if reverse { (t1, -1.0) } else { (t0, 1.0) };
        let law = Law::new(
            Measure::Radius,
            LawRound::CrossSection,
            &[1.0, 2.0],
            origin,
            scale,
        )
        .unwrap()
        .along(Arc::clone(&map));
        for i in -10..=50 {
            let t = t0 + (t1 - t0) * f64::from(i) / 40.0;
            let share = (angle(t) + PI / 2.0) / PI;
            // (past the ends: on round the circle)
            let share = if i < 0 && share > 0.5 {
                share - 2.0
            } else {
                share
            };
            let share = if i > 40 && share < 0.5 {
                share + 2.0
            } else {
                share
            };
            let share = if reverse { 1.0 - share } else { share };
            let r = law.at(t);
            assert!(
                (r - (1.0 + share)).abs() < 1e-11,
                "{reverse} {t}: {r} {share}"
            );
            if i == -10 || i == 50 {
                continue;
            }
            let h = 1e-6;
            let fd = ((angle(t + h) - angle(t - h)) / (2.0 * h)) / PI;
            let fd = if reverse { -fd } else { fd };
            let dr = law.rate(t);
            assert!(
                (dr - fd).abs() < 1e-6 * (1.0 + fd.abs()),
                "{reverse} {t}: {dr} {fd}"
            );
        }
        // an interval across the knot at 0.5 and many table nodes holds every point's value
        let (a, b) = (0.3, 0.7);
        let e = law.at(Ivl::new(a, b));
        let rate = law.rate(Ivl::new(a, b));
        for k in 0..=200 {
            let t = a + (b - a) * f64::from(k) / 200.0;
            let (v, dv) = (law.at(t), law.rate(t));
            assert!(e.lo <= v && v <= e.hi, "{reverse} {t}: {v} {e:?}");
            assert!(
                rate.lo <= dv && dv <= rate.hi,
                "{reverse} {t}: {dv} {rate:?}"
            );
        }
        // and the law's certified-range reader through it
        let range = law.range(a, b).unwrap();
        assert!(range.lo <= law.at(a).min(law.at(b)) && range.hi >= law.at(a).max(law.at(b)));
    }
}

/// A straight edge as a rational line whose weights are 0.001 and 1: its point is
/// `x(t) = t / (0.001 (1 - t) + t)` along it, so the share of its length `x(t)` has come
/// is that, rising from 0 to 1. The map, where it is made, follows it to `1e-9` and never
/// runs backward; a linear law along the edge then reads 1 + x(t), never below 1.
#[test]
fn a_rational_line_of_uneven_weights_maps_forward_or_not_at_all() {
    let curve = rational_line(0.001, 1.0);
    let x = |t: f64| t / (0.001 * (1.0 - t) + t);
    let Ok(map) = ArcLengthMap::for_edge(&curve, [0.0, 1.0], 0.5) else {
        return;
    };
    let mut last = f64::NEG_INFINITY;
    for i in 0..=400 {
        let t = f64::from(i) / 400.0;
        let u = map.map(t);
        assert!(u >= last, "{t}: {u} after {last}");
        assert!((u - x(t)).abs() < 1e-9, "{t}: {u} vs {}", x(t));
        last = u;
    }
    let law = Law::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[1.0, 2.0],
        0.0,
        1.0,
    )
    .unwrap()
    .along(Arc::new(map));
    for i in 0..=400 {
        let t = f64::from(i) / 400.0;
        let r = law.at(t);
        assert!((r - (1.0 + x(t))).abs() < 1e-9, "{t}: {r}");
    }
}

/// t2's check (review 1218zzGN): a rational line of weights 1 and 3 comes `3t / (1 + 2t)`
/// of its length by `t`, so half its length at `t = 0.25`; a linear law 1 to 2 reads 1.5
/// there, either way along, and the inverse finds 0.25 from the middle of the interval. The
/// table holds the length to `1e-12` only at the points it checks; between them it is off
/// by up to some `2e-11` of the length here (measured), so the checks are to `1e-10`.
#[test]
fn a_rational_line_of_weights_one_and_three_is_half_way_at_a_quarter() {
    let curve = rational_line(1.0, 3.0);
    let share = |t: f64| 3.0 * t / (1.0 + 2.0 * t);
    let map = Arc::new(ArcLengthMap::for_edge(&curve, [0.0, 1.0], 0.5).unwrap());
    for i in 0..=100 {
        let t = f64::from(i) / 100.0;
        assert!(
            (map.map(t) - share(t)).abs() < 1e-10,
            "{t}: {} vs {}",
            map.map(t),
            share(t)
        );
    }
    assert!((map.map(0.25) - 0.5).abs() < 1e-10);
    assert!((map.inverse(0.5) - 0.25).abs() < 1e-10);
    let forward = Law::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[1.0, 2.0],
        0.0,
        1.0,
    )
    .unwrap()
    .along(Arc::clone(&map));
    let back = Law::new(
        Measure::Radius,
        LawRound::CrossSection,
        &[1.0, 2.0],
        1.0,
        -1.0,
    )
    .unwrap()
    .along(Arc::clone(&map));
    assert!((forward.at(0.25) - 1.5).abs() < 1e-10);
    assert!((back.at(0.25) - 1.5).abs() < 1e-10);
    // the slope: d/dt (1 + 3t/(1+2t)) = 3 / (1 + 2t)^2
    assert!((forward.rate(0.25) - 3.0 / 2.25).abs() < 1e-9);
    assert!((back.rate(0.25) + 3.0 / 2.25).abs() < 1e-9);
    // the ends are kept
    assert_eq!(map.interval(), [0.0, 1.0]);
    assert!(map.map(0.0).abs() < 1e-15 && (map.map(1.0) - 1.0).abs() < 1e-14);
}

/// An edge that stands still at its start (its first two control points one) has no speed to
/// invert there: no map, and named so.
#[test]
fn a_curve_that_stands_still_takes_no_map() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![[0.0; 3], [0.0; 3], [10.0, 0.0, 0.0]];
    let still = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let made = ArcLengthMap::for_edge(&still, [0.0, 1.0], 0.0);
    assert_eq!(made, Err(Unmapped::NoSpeed));
}

/// A line and a circle run with their length: no map ([`Unmapped::ConstantSpeed`]), so a
/// law on them reads the edge's parameter as before.
#[test]
fn constant_speed_curves_take_no_map() {
    let even = rational_line(2.0, 2.0);
    assert_eq!(
        ArcLengthMap::for_edge(&even, [0.0, 1.0], 0.5),
        Err(Unmapped::ConstantSpeed)
    );
    assert_eq!(
        ArcLengthMap::for_edge(&even, [1.0, 1.0], 0.5),
        Err(Unmapped::Interval)
    );
}

#[test]
fn inverse_undoes_the_map() {
    let nodes: Vec<Node> = (0..=8).map(|i| node(-0.5 + 0.25 * f64::from(i))).collect();
    let map = ArcLengthMap {
        interval: [0.0, 1.0],
        s0: node(0.0).s,
        scale: 1.0 / (node(1.0).s - node(0.0).s),
        nodes,
    };
    assert!(map.map(0.0).abs() < 1e-15 && (map.map(1.0) - 1.0).abs() < 1e-15);
    for t in [-0.7, -0.5, -0.1, 0.0, 0.2, 0.5, 0.77, 1.0, 1.5, 1.9] {
        let back = map.inverse(map.map(t));
        assert!((back - t).abs() < 1e-12, "{t}: {back}");
    }
}

/// t2's rows (zzHY): each piece between two nodes must be proved increasing, and the table
/// must take the interval's ends to themselves.
#[test]
fn a_table_that_turns_back_or_misses_its_interval_is_refused() {
    let rows = |q: f64| [[0.0, 0.0, q, 0.0, q, 0.0], [1.0, 1.0, q, 0.0, q, 0.0]];
    let made = |q, normal| ArcLengthMap::from_table([0.0, 1.0], &rows(q), normal);
    // slope 1.875 - 0.875 q at the middle: -6.875 for q = 10
    assert_eq!(made(10.0, [0.0, 1.0]), Err(Unmapped::Table));
    // just past turning (q = 15 / 7), and just before
    assert_eq!(made(2.15, [0.0, 1.0]), Err(Unmapped::Table));
    assert!(made(2.1, [0.0, 1.0]).is_ok());
    // the end taken to 2, the start off zero, and an interval past the table
    assert_eq!(made(1.0, [0.0, 2.0]), Err(Unmapped::Table));
    assert_eq!(made(1.0, [0.5, 1.0]), Err(Unmapped::Table));
    let long = ArcLengthMap::from_table([0.0, 2.0], &rows(1.0), [0.0, 1.0]);
    assert_eq!(long, Err(Unmapped::Table));
}

/// The rate at a point's own interval holds the slope there (0.1 exactly at the end), and a
/// closed interval ending at a kink holds both slopes.
#[test]
fn an_interval_holds_the_point_and_both_sides_of_a_kink() {
    let rows = [
        [0.0, 0.0, 0.1, 0.0, 0.1, 0.0],
        [1.0, 1.0, 0.1, 0.0, 0.1, 0.0],
    ];
    let map = ArcLengthMap::from_table([0.0, 1.0], &rows, [0.0, 1.0]).unwrap();
    let [u, du] = map.over(Ivl::from(1.0));
    assert!(du.lo <= 0.1 && 0.1 <= du.hi, "{du:?}");
    assert!(u.lo <= 1.0 && 1.0 <= u.hi, "{u:?}");
    // lengths 0, 0.25, 1 at 0, 0.5, 1: slopes 0.5 then 1.5
    let rows = [
        [0.0, 0.0, 0.5, 0.0, 0.5, 0.0],
        [0.5, 0.25, 0.5, 0.0, 1.5, 0.0],
        [1.0, 1.0, 1.5, 0.0, 1.5, 0.0],
    ];
    let map = ArcLengthMap::from_table([0.0, 1.0], &rows, [0.0, 1.0]).unwrap();
    for i in [Ivl::new(0.49, 0.5), Ivl::new(0.5, 0.51), Ivl::from(0.5)] {
        let [_, du] = map.over(i);
        assert!(du.lo <= 0.5 && du.hi >= 1.5, "{i:?}: {du:?}");
    }
    // away from the kink neither side leaks in
    let [_, du] = map.over(Ivl::new(0.1, 0.4));
    assert!((du.lo - 0.5).abs() < 1e-12 && (du.hi - 0.5).abs() < 1e-12);
}

/// A closed curve whose speeds differ at its closing point (1 to 2): a law's slope
/// along the length is the law's own slope over the length at both ends, whatever the speeds,
/// so a law smooth where the edge closes stays smooth there.
#[test]
fn a_law_smooth_where_an_edge_closes_is_smooth_along_its_length() {
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts =
        [(0.0, 0.0), (1.0, 0.0), (2.0, 3.0), (-2.0, 0.0), (0.0, 0.0)].map(|(x, y)| [x, y, 0.0]);
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts.to_vec(), None).unwrap()));
    let map = Arc::new(ArcLengthMap::for_edge(&c, [0.0, 1.0], 0.0).unwrap());
    // rises and falls back: slope 2 at the start, -2 at the end; reversed in sign alone
    let law = Law::new(
        Measure::Radius,
        LawRound::RollingBall,
        &[1.0, 2.0, 1.0],
        0.0,
        1.0,
    )
    .unwrap()
    .along(map);
    let speed = |t: f64, s: Approach| c.jet::<1>(t, s).d[0].length();
    let (v0, v1) = (speed(0.0, Approach::Above), speed(1.0, Approach::Below));
    assert!((v1 / v0 - 2.0).abs() < 1e-9, "{v0} {v1}");
    let (a, b) = (law.rate(0.0) / v0, law.rate(1.0) / v1);
    assert!((a + b).abs() < 1e-11 * a.abs(), "{a} {b}");
}

/// An ellipse by its angle (semi-axes 8 and 5): the eighth turn lies at this share of the
/// quarter's length (Simpson's rule outside the kernel), and the quarter's ends stay.
#[test]
fn an_ellipse_by_its_angle_maps_to_its_length() {
    let mm = scx_num::units::Length::from_mm;
    let e = scx_curve::Ellipse::new(
        scx_num::frame::Frame::WORLD,
        mm(8.0),
        mm(5.0),
        scx_num::frame::Sense::Forward,
    );
    let c = Curve::Ellipse(e.unwrap());
    let map = ArcLengthMap::for_edge(&c, [0.0, 0.5 * PI], LAW_RUN_ON).unwrap();
    assert!((map.map(0.25 * PI) / (0.5 * PI) - 0.42815399477408594).abs() < 1e-11);
    assert!(map.map(0.0).abs() < 1e-14 && (map.map(0.5 * PI) - 0.5 * PI).abs() < 1e-14);
}

/// A straight edge of length 2 along x whose speed is 1 but for a span `2^-50` wide in the
/// parameter that holds half of it, just past `from` (t2's edge, review 1227F).
fn fast_span(from: f64) -> Curve {
    let h = scx_num::fmath::powi(2.0, -50);
    let (a, b) = (from + h, from + 2.0 * h);
    let knots = vec![0.0, 0.0, a, b, 1.0, 1.0];
    let points = vec![
        [0.0; 3],
        [a, 0.0, 0.0],
        [1.0 + b, 0.0, 0.0],
        [2.0, 0.0, 0.0],
    ];
    let knots = KnotVector::new(1, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// However short its span in the parameter, a stretch of the edge counts by its length: three
/// quarters of the edge lie before its middle, and a radius running 1 to 2 is 1.75 there, 1.25
/// the other way. So it is with the span beside the edge's start, where the parameter resolves
/// it finely, and at 0.25, where it is eight floats wide.
#[test]
fn a_span_of_hardly_any_parameter_counts_by_its_length() {
    for from in [0.0, 0.25] {
        let c = fast_span(from);
        let map = Arc::new(ArcLengthMap::for_edge(&c, [0.0, 1.0], LAW_RUN_ON).unwrap());
        assert!((map.length() - 2.0).abs() < 1e-11, "{}", map.length());
        assert!((map.map(0.5) - 0.75).abs() < 1e-12, "{}", map.map(0.5));
        assert!((map.inverse(0.75) - 0.5).abs() < 1e-12);
        for (origin, scale, want) in [(0.0, 1.0, 1.75), (1.0, -1.0, 1.25)] {
            let (measure, round) = (Measure::Radius, LawRound::CrossSection);
            let law = Law::new(measure, round, &[1.0, 2.0], origin, scale).unwrap();
            let r = law.along(Arc::clone(&map)).at(0.5);
            assert!((r - want).abs() < 1e-12, "{from} {origin}: {r}");
        }
    }
}

/// An edge cut off at a knot whose end lies a rounding off it, on either side: the knot is the
/// edge's end, and the map has no piece from the one to the other, whose derivatives would be past
/// any bound. The slopes are those of the quarters on both sides.
#[test]
fn a_knot_a_rounding_off_an_end_of_the_edge_is_that_end() {
    let c = half_circle();
    let whole = ArcLengthMap::for_edge(&c, [0.0, 0.5], LAW_RUN_ON).unwrap();
    for off in [-4e-13, -8e-16, 0.0, 8e-16, 4e-13] {
        let end = 0.5 + off;
        for interval in [[0.0, end], [end, 1.0]] {
            let map = ArcLengthMap::for_edge(&c, interval, LAW_RUN_ON).unwrap();
            let nodes: Vec<f64> = map.node_parameters().collect();
            assert!(nodes.contains(&end), "{off:e}");
            assert!(nodes.windows(2).all(|w| w[1] - w[0] > 1e-6), "{off:e}");
        }
        let map = ArcLengthMap::for_edge(&c, [0.0, end], LAW_RUN_ON).unwrap();
        for t in [0.1, 0.25, 0.4, 0.6] {
            assert!((map.map(t) - whole.map(t)).abs() < 1e-11, "{off:e} {t}");
        }
    }
}

/// A span of a few floats over which the speed changes by more than the table holds has no
/// place to read it at: no map, and named so.
#[test]
fn a_span_too_short_to_read_is_no_map() {
    let b = 0.5 + 4.0 * f64::EPSILON;
    let knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, b, b, 1.0, 1.0, 1.0];
    let x = [0.0, 0.25, 0.5, 0.5 + 1e-3, 1.0, 1.25, 1.5];
    let points = x.map(|x| [x, 0.0, 0.0]).to_vec();
    let knots = KnotVector::new(2, knots).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    let made = ArcLengthMap::for_edge(&c, [0.0, 1.0], LAW_RUN_ON);
    assert_eq!(made, Err(Unmapped::NotRefined));
}

/// A curve is known to run with its length by a proof, not by its nodes: a line held as an even
/// cubic is, whatever its knots, and a curve whose speed at the nodes alone is one is not.
#[test]
fn constant_speed_is_proved_not_sampled() {
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.3, 1.0, 1.0, 1.0, 1.0];
    // the Greville abscissae: the line at speed 3
    let points = [0.0, 0.1, 13.0 / 30.0, 23.0 / 30.0, 1.0].map(|t| [3.0 * t, 1.0, 0.0]);
    let knots = KnotVector::new(3, knots).unwrap();
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
    ));
    let made = ArcLengthMap::for_edge(&c, [0.0, 1.0], LAW_RUN_ON);
    assert_eq!(made, Err(Unmapped::ConstantSpeed));
    let mut calls = 0_u32;
    let mut pay = || {
        calls += 1;
        Ok::<(), Infallible>(())
    };
    let cuts = [0.0, 1.0];
    assert_eq!(even(&rational_line(1.0, 1.1), &cuts, &mut pay), Ok(false));
    assert_eq!(calls, 1);
}

/// The first nodes are paid for span by span: a caller out of budget stops there.
#[test]
fn the_first_nodes_are_paid_for() {
    let mut left = 2;
    let mut pay = || {
        left -= 1;
        if left < 0 { Err(()) } else { Ok(()) }
    };
    let made = ArcLengthMap::for_edge_paid(&half_circle(), [0.0, 1.0], LAW_RUN_ON, &mut pay);
    assert_eq!(made, Err(()));
}

/// t2's shifted rows (review 1227F): a scale that takes the end past the interval's is refused
/// however far the parameter's origin lies, and the identity there is taken.
#[test]
fn a_bad_scale_is_refused_far_from_the_origin() {
    for a in [0.0, scx_num::fmath::powi(2.0, 40)] {
        let rows = [
            [a, 0.0, 1.0, 0.0, 1.0, 0.0],
            [a + 1.0, 1.0, 1.0, 0.0, 1.0, 0.0],
        ];
        let made = |normal| ArcLengthMap::from_table([a, a + 1.0], &rows, normal);
        assert!(made([0.0, 1.0]).is_ok(), "{a}");
        for bad in [
            [0.0, 2.0],
            [0.0, 1.0 + 1e-9],
            [1e-9, 1.0],
            [1e300, 1.0],
            [0.0, 1e308],
        ] {
            assert_eq!(made(bad), Err(Unmapped::Table), "{a} {bad:?}");
        }
        // the edge's length lost beside the table's
        let far = rows.map(|[t, s, r @ ..]| {
            let [b, c, d, e] = r;
            [t, s + 1e13, b, c, d, e]
        });
        let made = ArcLengthMap::from_table([a, a + 1.0], &far, [1e13, 1.0]);
        assert_eq!(made, Err(Unmapped::Table), "{a}");
    }
}
