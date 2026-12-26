// Written for solidcorex. Apache-2.0.
//! Curve-to-curve and point-to-curve gap brackets and curve enclosures against closed forms
//! (TP-src-a, research 81 §50): the pin's `heal/stitch/bounds.rs` cases that scx-curve's kinds
//! can pose. Every truth is a closed form (a crest of a rational arc, concentric circles, a
//! sub-range of a segment) or a dense sample the enclosure must hold; no pin number is used.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::{Aim, Bracket, GapError, curve_curve_gap, point_curve_gap, vertex_curve_gap};

const W: f64 = 1e-10;

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn nurbs(degree: usize, knots: &[f64], p: &[(f64, f64)], w: Option<Vec<f64>>) -> Curve {
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(degree, knots.to_vec()).unwrap(),
            p.iter().map(|&(x, y)| [x, y, 0.0]).collect(),
            w,
        )
        .unwrap(),
    ))
}

fn seg(a: [f64; 3], b: [f64; 3]) -> Curve {
    Curve::Line(
        Line::through(Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2])).unwrap(),
    )
}

/// One-sided gap of `a` over `ao` from `b` over `bo`, to a width of `W`.
fn gap(a: &Curve, ao: Extent1d, b: &Curve, bo: Extent1d) -> Bracket {
    let mut budget = Budget::new(5_000_000);
    curve_curve_gap(a, &ao, b, &bo, Aim::Width(W), &mut budget, &Stop::new()).unwrap()
}

fn holds(b: Bracket, truth: f64) {
    let slack = 1e-12 * (1.0 + truth.abs());
    assert!(
        b.lower() <= truth + slack && truth <= b.upper() + slack,
        "{b:?} does not hold {truth}"
    );
    assert!(b.width() <= W, "{b:?} wider than {W}");
}

/// A rational quadratic on weights 1, 2, 1 has `y(t) = 4t(1-t) / (1 + 2t(1-t))`, crest 2/3 at
/// `t = 1/2` over a chord whose `x` stays in [0, 1]: its gap from the x-axis segment is the
/// crest, and from itself nothing. The weights are in the curve, not replaced by a polynomial.
#[test]
fn a_rational_arc_over_its_chord_has_the_crest_as_its_gap() {
    let arc = nurbs(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[(0.0, 0.0), (0.5, 1.0), (1.0, 0.0)],
        Some(vec![1.0, 2.0, 1.0]),
    );
    let chord = seg([0.0; 3], [1.0, 0.0, 0.0]);
    holds(gap(&arc, over(0.0, 1.0), &chord, over(0.0, 1.0)), 2.0 / 3.0);
    let b = gap(&arc, over(0.0, 1.0), &arc, over(0.0, 1.0));
    assert!(b.lower() == 0.0 && b.upper() <= W, "{b:?}");
    // The point at the middle is the crest's distance from the chord's end (closed form).
    let mid = arc.point(0.5);
    assert!((mid.y - 2.0 / 3.0).abs() < 1e-14, "{mid:?}");
}

/// A segment over a sub-range against its own reversal: the points are the same set, so one
/// way the gap is zero; the whole reversed segment against the sub-range misses the two end
/// pieces, by the length of the longer one (a closed form).
#[test]
fn a_reversed_segment_and_a_sub_range_cover_the_same_points() {
    let forward = seg([0.0; 3], [1.0, 0.0, 0.0]);
    let reverse = seg([1.0, 0.0, 0.0], [0.0; 3]);
    let sub = gap(&forward, over(0.25, 0.75), &reverse, over(0.25, 0.75));
    assert!(sub.lower() == 0.0 && sub.upper() <= W, "{sub:?}");
    let whole = gap(&forward, over(0.0, 1.0), &reverse, over(0.25, 0.75));
    holds(whole, 0.25);
    let inside = gap(&forward, over(0.25, 0.75), &reverse, over(0.0, 1.0));
    assert!(inside.lower() == 0.0 && inside.upper() <= W, "{inside:?}");
}

fn circle(r: f64) -> Curve {
    Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
}

fn ellipse(a: f64, b: f64) -> Curve {
    Curve::Ellipse(
        Ellipse::new(
            Frame::WORLD,
            Length::from_mm(a),
            Length::from_mm(b),
            Sense::Forward,
        )
        .unwrap(),
    )
}

/// Concentric circles of radii `r` and `r + d` are `d` apart each way, and a conic is no
/// distance from itself. For the two ellipses of semi-axes `(2, 1)` and `(2 + d, 1)` the
/// point at angle `t` moves by `d |cos t| <= d`, and the vertex on the major axis by `d` and
/// no nearer: their gap is `d` each way.
#[test]
fn two_conics_of_one_kind_are_as_far_apart_as_their_coefficients_say() {
    let d = 1.0 / 8_388_608.0;
    let (c0, c1) = (circle(1.0), circle(1.0 + d));
    holds(gap(&c0, over(0.0, TAU), &c1, over(0.0, TAU)), d);
    holds(gap(&c1, over(0.0, TAU), &c0, over(0.0, TAU)), d);
    let (e0, e1) = (ellipse(2.0, 1.0), ellipse(2.0 + d, 1.0));
    holds(gap(&e0, over(0.0, TAU), &e1, over(0.0, TAU)), d);
    holds(gap(&e1, over(0.0, TAU), &e0, over(0.0, TAU)), d);
    for e in [&c0, &e0, &e1] {
        let b = gap(e, over(0.0, TAU), e, over(0.0, TAU));
        assert!(b.lower() == 0.0 && b.upper() <= W, "{b:?}");
    }
}

/// The enclosure of every kind over a cell holds the point at every parameter of the cell, on
/// a tilted frame and across cells that straddle zero.
#[test]
fn the_enclosure_of_a_conic_holds_its_point_at_every_parameter_of_every_cell() {
    let frame = Frame::new(
        Point3::new(3.0, -1.0, 0.5),
        Vec3::new(0.3, -0.2, 0.9),
        Vec3::new(1.0, 0.1, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    let curves: Vec<(Curve, f64, f64)> = vec![
        (
            Curve::Ellipse(Ellipse::new(frame, mm(2.0), mm(0.5), Sense::Forward).unwrap()),
            -1.0,
            7.0,
        ),
        (
            Curve::Hyperbola(Hyperbola::new(frame, mm(2.0), mm(0.5), Sense::Forward).unwrap()),
            -2.0,
            2.0,
        ),
        (
            Curve::Hyperbola(Hyperbola::new(frame, mm(0.5), mm(2.0), Sense::Reversed).unwrap()),
            -2.0,
            2.0,
        ),
        (
            Curve::Parabola(Parabola::new(frame, mm(0.5), Sense::Forward).unwrap()),
            -5.0,
            5.0,
        ),
        (
            Curve::Line(Line::new(Point3::new(3.0, -1.0, 0.5), Vec3::new(2.0, 0.5, -1.0)).unwrap()),
            -5.0,
            5.0,
        ),
    ];
    let cells = 37;
    for (c, lo, hi) in &curves {
        for i in 0..cells {
            let a = lo + (hi - lo) * f64::from(i) / f64::from(cells);
            let b = lo + (hi - lo) * f64::from(i + 1) / f64::from(cells);
            let e = c.point_over(Ivl::new(a, b));
            for j in 0..=20 {
                let t = a + (b - a) * f64::from(j) / 20.0;
                let p = c.point(t);
                for (v, iv) in [(p.x, e.x), (p.y, e.y), (p.z, e.z)] {
                    assert!(iv.lo <= v && v <= iv.hi, "{c:?} at {t}: {v} not in {iv:?}");
                }
            }
        }
    }
}

/// A point at a distance that is tiny (`1e-200`, the least subnormal) or huge (`1e300`) from a
/// line is that far, never zero or lost; a point that is no number is refused.
#[test]
fn a_point_curve_gap_neither_underflows_nor_accepts_a_non_number() {
    let line = seg([0.0; 3], [1.0, 0.0, 0.0]);
    let run = |y: f64, aim: f64| {
        let mut budget = Budget::new(1_000_000);
        point_curve_gap(
            Point3::new(0.5, y, 0.0),
            &line,
            &over(0.0, 1.0),
            Aim::Width(aim),
            &mut budget,
            &Stop::new(),
        )
    };
    for tiny in [1e-200, f64::from_bits(1)] {
        let b = match run(tiny, 1e-9) {
            Ok(b) => b,
            Err(GapError::Undecided { reached, .. }) => reached,
            Err(e) => panic!("{e:?}"),
        };
        assert!(b.lower() <= tiny && tiny <= b.upper(), "{b:?} for {tiny:e}");
        assert!(b.upper().is_finite());
    }
    let b = match run(1e300, 1e290) {
        Ok(b) => b,
        Err(GapError::Undecided { reached, .. }) => reached,
        Err(e) => panic!("{e:?}"),
    };
    assert!(b.lower() <= 1e300 && 1e300 <= b.upper(), "{b:?}");
    let b = vertex_curve_gap(Point3::new(0.5, 0.0, 0.0), &line, 0.5).unwrap();
    assert!(b.lower() == 0.0 && b.upper() < 1e-15, "{b:?}");
    assert!(run(f64::NAN, 1e-9).is_err());
    assert!(run(f64::INFINITY, 1e-9).is_err());
}

/// A line of any direction speed and origin, over a sub-range or run backwards, is the degree-1
/// NURBS through its two ends: the gap each way is rounding only.
#[test]
fn a_line_over_any_range_is_the_nurbs_segment_through_its_ends() {
    let lines = [
        Line::through(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 2.0, 3.0)).unwrap(),
        Line::new(Point3::new(1.0, -2.0, 0.5), Vec3::new(3.0, 4.0, 0.0)).unwrap(),
        Line::new(Point3::new(1.0, -2.0, 0.5), Vec3::new(-0.003, 0.004, 1e-3)).unwrap(),
    ];
    for l in lines {
        let line = Curve::Line(l);
        for (lo, hi) in [(-1.0, 4.0), (0.2, 0.7), (-3.0, 5.0)] {
            let (p, q) = (line.point(lo), line.point(hi));
            for (s, e) in [(p, q), (q, p)] {
                let h = nurbs3(s, e);
                let tol = 1e-12 * (1.0 + p.x.abs().max(q.x.abs()));
                let ab = gap(&h, over(0.0, 1.0), &line, over(lo, hi));
                let ba = gap(&line, over(lo, hi), &h, over(0.0, 1.0));
                assert!(
                    ab.lower() == 0.0 && ab.upper() <= tol + W,
                    "{l:?} {lo}..{hi}: {ab:?}"
                );
                assert!(
                    ba.lower() == 0.0 && ba.upper() <= tol + W,
                    "{l:?} {lo}..{hi}: {ba:?}"
                );
            }
        }
    }
}

fn nurbs3(a: Point3, b: Point3) -> Curve {
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            vec![[a.x, a.y, a.z], [b.x, b.y, b.z]],
            None,
        )
        .unwrap(),
    ))
}

/// A curve on unclamped knots has its enclosure hold the curve's own points over ranges inside
/// its domain and at both ends, and is no distance from itself over a sub-range.
#[test]
fn an_unclamped_quadratic_is_enclosed_to_its_ends() {
    let knots = [0.0, 0.1, 0.2, 0.5, 0.8, 0.9, 1.0];
    let c = nurbs(
        2,
        &knots,
        &[(0.1, 0.2), (0.5, 0.9), (0.9, 0.3), (0.6, 0.1)],
        None,
    );
    let Curve::Nurbs(n) = &c else { unreachable!() };
    let (lo, hi) = (n.domain().min(), n.domain().max());
    assert!((lo - 0.2).abs() < 1e-15 && (hi - 0.8).abs() < 1e-15);
    for (a, b) in [(lo, lo), (hi, hi), (0.21, 0.79), (0.3, 0.6), (lo, hi)] {
        let e = c.point_over(Ivl::new(a, b));
        for j in 0..=40 {
            let t = a + (b - a) * f64::from(j) / 40.0;
            let p = n.point(t, Approach::Above).unwrap();
            for (v, iv) in [(p[0], e.x), (p[1], e.y), (p[2], e.z)] {
                assert!(iv.lo <= v && v <= iv.hi, "t {t}: {v} not in {iv:?}");
            }
        }
    }
    // Cox-de Boor on the unclamped knots, written out, is the truth for the points.
    let pts = [[0.1, 0.2], [0.5, 0.9], [0.9, 0.3], [0.6, 0.1]];
    let deboor = |u: f64| {
        let k = knots.iter().rposition(|&t| t <= u).unwrap().min(3);
        let mut d: Vec<[f64; 2]> = (k - 2..=k).map(|j| pts[j]).collect();
        for r in 1..=2 {
            for j in (r..=2).rev() {
                let i = k - 2 + j;
                let a = (u - knots[i]) / (knots[i + 3 - r] - knots[i]);
                for c in 0..2 {
                    d[j][c] = (1.0 - a) * d[j - 1][c] + a * d[j][c];
                }
            }
        }
        d[2]
    };
    for u in [lo, 0.25, 0.35, 0.5, 0.65, 0.75, hi - 1e-12] {
        let got = n.point(u, Approach::Above).unwrap();
        let want = deboor(u);
        assert!(
            (got[0] - want[0]).abs() < 1e-9 && (got[1] - want[1]).abs() < 1e-9,
            "{u}: {got:?} {want:?}"
        );
    }
    let b = gap(&c, over(0.3, 0.6), &c, over(lo, hi));
    assert!(b.lower() == 0.0 && b.upper() <= W, "{b:?}");
}

/// Weights that are not positive finite numbers, knot vectors that cannot make a curve, and a
/// break in the curve (a doubled interior knot at degree 1) are refused where the curve is
/// built, each with its own cause, so no enclosure or gap ever sees them.
#[test]
fn malformed_weights_knots_and_a_break_are_refused_at_construction() {
    let two = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
    for weight in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        assert!(
            NurbsCurve::new(k, two.clone(), Some(vec![weight, 1.0])).is_err(),
            "{weight}"
        );
    }
    for (degree, knots) in [
        (1, vec![0.0, 1.0]),
        (1, vec![0.0; 4]),
        (1, vec![0.0, 1.0, 0.0, 1.0]),
        (usize::MAX, vec![0.0, 0.0, 1.0, 1.0]),
    ] {
        let made =
            KnotVector::new(degree, knots).and_then(|k| NurbsCurve::new(k, two.clone(), None));
        assert!(made.is_err(), "degree {degree}");
    }
    // The jump: four points on knots 0 0 .5 .5 1 1 at degree 1.
    let jump = KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.5, 1.0, 1.0]).and_then(|k| {
        NurbsCurve::new(
            k,
            vec![
                [0.1, 0.1, 0.0],
                [0.3, 0.3, 0.0],
                [0.7, 0.2, 0.0],
                [0.9, 0.9, 0.0],
            ],
            None,
        )
    });
    assert!(jump.is_err());
    // A quadratic that jumps (a knot of multiplicity three, past its degree) between two arcs.
    let pts: Vec<[f64; 3]> = (0..6)
        .map(|i| [f64::from(i), f64::from(i % 2), 0.0])
        .collect();
    let two_arcs = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0])
        .and_then(|k| NurbsCurve::new(k, pts, None));
    assert!(two_arcs.is_err());
    assert!(
        vertex_curve_gap(
            Point3::new(f64::NAN, 0.0, 0.0),
            &seg([0.0; 3], [1.0, 0.0, 0.0]),
            0.5
        )
        .is_err()
    );
}

/// The quarter arc (1, 0) to (0, 1) about the origin, a rational quadratic with weights
/// `(1, c w, c^2)`, `w = sqrt(2) / 2`: every `c > 0` is the same arc, at the parameter
/// `t -> t / (t + c (1 - t))` of `c = 1`'s.
fn arc(c: f64) -> Curve {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    nurbs(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
        Some(vec![1.0, c * w, c * c]),
    )
}

#[test]
fn one_arc_at_two_parameters_is_no_gap_apart_within_a_few_thousand_points() {
    // The gap is zero (one point set); its bracket to 1e-9 is the stitch's tightened join
    // (ST1b). A correspondence linear in the parameters misses the reparameterisation at
    // second order, so it cut the range ~1e5 times; the cubic one (with the nearest's
    // slopes) and the seeded inner search keep it to a few thousand points.
    let o = over(0.0, 1.0);
    for c in [1.6, 0.4] {
        let (a, b) = (arc(1.0), arc(c));
        for (x, y) in [(&a, &b), (&b, &a)] {
            let mut budget = Budget::new(5_000_000);
            let r =
                curve_curve_gap(x, &o, y, &o, Aim::Width(1e-9), &mut budget, &Stop::new()).unwrap();
            assert!(r.upper() <= 1e-9, "{r:?}");
            assert!(budget.used() < 100_000, "{} points", budget.used());
        }
    }
}

/// A straight cubic, optionally reparameterised by unequal weights.
/// Its nearest point is interior at distance exactly one.
#[test]
fn a_distant_spline_keeps_a_tight_point_distance() {
    for x in [0., 630_000., -1_000_000.] {
        for weights in [None, Some(vec![1., 0.5, 0.5, 1.])] {
            let y = -x;
            let c = nurbs(
                3,
                &[0., 0., 0., 0., 1., 1., 1., 1.],
                &[(x, y), (x + 1., y), (x + 2., y), (x + 3., y)],
                weights,
            );
            let width = 2.5e-9;
            let gap = point_curve_gap(
                Point3::new(x + 1.15, y + 1., 0.),
                &c,
                &over(0., 1.),
                Aim::Width(width),
                &mut Budget::new(256),
                &Stop::new(),
            )
            .unwrap();
            assert!(gap.lower() <= 1. && 1. <= gap.upper());
            assert!(gap.upper() - gap.lower() <= width);
        }
    }
}

/// The parabola `y = x^2` over `x` in `[-2, 2]`, moved by `(far, -far, far)`, in `spans` pieces:
/// its control points `((a + b) / 2, a b)` over consecutive knots are exact in floats.
/// `rational` is the same curve in one piece under unequal weights.
fn parabola(far: f64, spans: i32, rational: bool) -> Curve {
    let knot = |i: i32| -2.0 + 4.0 * f64::from(i.clamp(0, spans)) / f64::from(spans);
    let at = |x: f64, y: f64| [x + far, y - far, far];
    let (points, weights) = if rational {
        // Weights 1, w, w^2 only reparameterise.
        let p = vec![at(-2.0, 4.0), at(0.0, -4.0), at(2.0, 4.0)];
        (p, Some(vec![1.0, 0.75, 0.5625]))
    } else {
        let p = (0..spans + 2)
            .map(|i| (knot(i - 1), knot(i)))
            .map(|(a, b)| at(f64::midpoint(a, b), a * b))
            .collect();
        (p, None)
    };
    let knots = (-2..=spans + 2).map(knot).collect();
    let knots = KnotVector::new(2, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, weights).unwrap()))
}

/// Near the origin and far from it, a point's distance from a spline is bracketed as asked in
/// few points: `(0, 5/4)` is exactly 1 from `y = x^2` (`d^2 = c - 1/4`), the feet inside, and
/// `(-2, 4)` is on its end, where the distance is nothing.
#[test]
fn a_far_spline_is_as_quick_to_measure_from_as_a_near_one() {
    let width = 2.5e-9;
    for far in [0.0, 1e3, 1e5, 1e6] {
        for (spans, rational) in [(1, false), (1, true), (7, false), (300, false)] {
            let c = parabola(far, spans, rational);
            for (p, truth) in [([0.0, 1.25], 1.0), ([-2.0, 4.0], 0.0)] {
                let mut budget = Budget::new(1500);
                let gap = point_curve_gap(
                    Point3::new(p[0] + far, p[1] - far, far),
                    &c,
                    &over(-2.0, 2.0),
                    Aim::Width(width),
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("{far} {spans} {rational} {p:?}: {e:?}"));
                assert!(gap.lower() <= truth && truth <= gap.upper(), "{gap:?}");
                assert!(gap.upper() - gap.lower() <= width, "{gap:?}");
            }
        }
    }
}

/// A closed, unclamped spline (a uniform quadratic on a square's corners) comes nearest its
/// centre at its joints, its start and end among them, at distance exactly 1.
#[test]
fn a_far_closed_spline_is_measured_across_its_seam() {
    for far in [0.0, 1e3, 1e5, 1e6] {
        let corners = [(1.0, 1.0), (-1.0, 1.0), (-1.0, -1.0), (1.0, -1.0)];
        let points: Vec<_> = (0..6)
            .map(|i| corners[i % 4])
            .map(|(x, y)| (x + far, y - far))
            .collect();
        let knots: Vec<f64> = (-2..=6).map(f64::from).collect();
        for weights in [None, Some(vec![0.7; 6])] {
            let c = nurbs(2, &knots, &points, weights);
            let gap = point_curve_gap(
                Point3::new(far, -far, 0.0),
                &c,
                &over(0.0, 4.0),
                Aim::Width(2.5e-9),
                &mut Budget::new(1500),
                &Stop::new(),
            )
            .unwrap();
            assert!(gap.lower() <= 1.0 && 1.0 <= gap.upper(), "{gap:?}");
            assert!(gap.upper() - gap.lower() <= 2.5e-9, "{gap:?}");
        }
    }
}

/// A rational curve is its stored homogeneous points, which are rounded, and past its end the
/// basis magnifies the rounding. A line at `x = b = 2^20 + 2^-32` with weights 11/8 and 1 stores
/// its first numerator `3 2^-35` low, and at `t = 3.5`, where the basis is `(-5/2, 7/2)` and the
/// weights sum to 1/16, it stands at `x = b + 15 2^-32`: 3.5e-9 off, and farther on. The distance
/// holds that both for a point on the control points' line and for one on the stored curve. The
/// basis magnifies every other rounding there too: a bracket closes to 2e-5, no nearer.
#[test]
fn a_far_rational_line_past_its_end_is_measured_as_it_is_stored() {
    let d = 1.0 / 4_294_967_296.0;
    let b = 1_048_576.0 + d;
    let c = nurbs(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[(b, 0.0), (b, 1.0)],
        Some(vec![1.375, 1.0]),
    );
    for (x, truth) in [(b, 15.0 * d), (b + 15.0 * d, 0.0)] {
        for width in [1e-9, 1e-8, 1e-5, 1e-4] {
            let got = point_curve_gap(
                Point3::new(x, 56.0, 0.0),
                &c,
                &over(3.5, 3.51),
                Aim::Width(width),
                &mut Budget::new(2000),
                &Stop::new(),
            );
            let gap = match got {
                Ok(gap) => gap,
                Err(GapError::Undecided { reached, .. }) if width < 1e-4 => reached,
                Err(e) => panic!("{x} {width}: {e:?}"),
            };
            assert!(
                gap.lower() <= truth && truth <= gap.upper(),
                "{x} {width}: {gap:?}"
            );
            assert!(gap.upper().is_finite(), "{x} {width}: {gap:?}");
        }
    }
}

/// A range that runs past an end of the curve is measured on the curve continued there, however
/// many spans it has: the line `y = 0` is exactly 1 from `(42, 1)` at its foot past the end, and
/// `(3, 9)` lies on the parabola `y = x^2` past its end at 2.
#[test]
fn a_range_past_a_curves_end_is_measured_however_many_spans_it_has() {
    let holds = |p: [f64; 3], c: &Curve, r: (f64, f64), truth: f64| {
        for width in [1e-12, 1e-9, 1e-6] {
            let got = point_curve_gap(
                Point3::new(p[0], p[1], p[2]),
                c,
                &over(r.0, r.1),
                Aim::Width(width),
                &mut Budget::new(20_000),
                &Stop::new(),
            );
            let gap = match got {
                Ok(gap) => gap,
                Err(GapError::Undecided { reached, .. }) if width < 1e-6 => reached,
                Err(e) => panic!("{p:?} {r:?} {width}: {e:?}"),
            };
            assert!(
                gap.lower() <= truth && truth <= gap.upper(),
                "{p:?} {r:?} {width}: {gap:?}"
            );
        }
    };
    for spans in [4_i32, 40] {
        let n = f64::from(spans);
        let knots: Vec<f64> = (-1..=spans + 1)
            .map(|i| f64::from(i.clamp(0, spans)))
            .collect();
        let up: Vec<(f64, f64)> = (0..=spans).map(|i| (f64::from(i), 0.0)).collect();
        let down: Vec<(f64, f64)> = up.iter().rev().copied().collect();
        let (up, down) = (nurbs(1, &knots, &up, None), nurbs(1, &knots, &down, None));
        let p = [n + 2.0, 1.0, 0.0];
        // Over the end, wholly past it, and over the whole curve and both its ends.
        for (a, b) in [(n - 1.0, n + 3.0), (n + 1.0, n + 3.0), (-3.0, n + 3.0)] {
            holds(p, &up, (a, b), 1.0);
            holds(p, &down, (n - b, n - a), 1.0);
        }
        // Short of the foot: the nearest is the range's own end, sqrt 2 away.
        holds(p, &up, (n - 1.0, n + 1.0), 2.0_f64.sqrt());
        holds(p, &down, (-1.0, 1.0), 2.0_f64.sqrt());
    }
    for spans in [4, 300] {
        let c = parabola(0.0, spans, false);
        holds([3.0, 9.0, 0.0], &c, (1.5, 3.5), 0.0);
        holds([-3.0, 9.0, 0.0], &c, (-3.5, -1.5), 0.0);
    }
}
