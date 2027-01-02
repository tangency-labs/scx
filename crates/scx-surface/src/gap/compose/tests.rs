// Written for solidcorex. Apache-2.0.
//! The closed form's own parts: the distance of a curve from the polynomial it is read as,
//! against double-double; the pieces of the edge's curve against the curve; and the gap
//! over several cells, across knot lines and by whole periods, against the gap sampled.

use std::f64::consts::{PI, SQRT_2, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Ellipse, OnChart};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::Net;
use scx_testkit::dd::Dd;

use super::super::nurbs::{NetPad, kept_in};
use super::*;

/// A fixed sequence of values in `[0, 1)`.
struct Seq(u64);

impl Seq {
    fn next(&mut self) -> f64 {
        // SplitMix64.
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }

    fn below(&mut self, n: usize) -> usize {
        ((self.next() * n as f64) as usize).min(n - 1)
    }
}

/// A curve of degree `p` with `n` points, its knots unevenly spaced, its points the Greville
/// points of a helix about a far centre: near a polynomial over a few spans.
fn traced(p: usize, n: usize, seq: &mut Seq) -> NurbsCurve<3> {
    let mut knots = vec![0.0; p + 1];
    let mut t = 0.0;
    for _ in p + 1..n {
        t += 0.2 + seq.next();
        knots.push(t);
    }
    t += 0.7;
    knots.extend(vec![t; p + 1]);
    let (far, rate) = (1e3 * seq.next(), 20.0 * (seq.next() + 0.1) / t);
    let points = (0..n)
        .map(|i| {
            let g: f64 = knots[i + 1..=i + p].iter().sum::<f64>() / p as f64;
            let (s, c) = fmath::sin_cos(rate * g);
            [far + 30.0 * c, 30.0 * s - far, 0.1 * g]
        })
        .collect();
    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap()
}

/// The largest control point of the curve less `q` over the spans, in double-double: the
/// distance [`apart`] rounds.
fn truly_apart(
    n: &NurbsCurve<3>,
    (s, e): (usize, usize),
    (m, h): (f64, f64),
    c: &[[f64; 3]],
) -> Dd {
    let p = n.degree();
    let zero = Dd::from(0.0);
    let mut most = zero;
    for i in s - p..=e {
        let mut sym = [Dd::from(1.0), zero, zero, zero];
        for &k in &n.knots()[i + 1..=i + p] {
            let x = Dd::diff(k, m) / h;
            for j in (1..4).rev() {
                sym[j] = sym[j] + sym[j - 1] * x;
            }
        }
        let mut sq = zero;
        for axis in 0..3 {
            let mut d = Dd::from(n.points()[i][axis]);
            for (k, ck) in c.iter().enumerate() {
                d = d - sym[k] * ck[axis] / binomial(p, k).unwrap();
            }
            sq = sq + d * d;
        }
        let d = sq.sqrt();
        if (d - most).to_f64() > 0.0 {
            most = d;
        }
    }
    most
}

/// The bound holds the true distance on random spans, on curves of up to 20,000 points, and
/// needs its rounding: without it the computed distance is often too small.
#[test]
fn a_curve_is_within_the_bound_of_the_polynomial_it_is_read_as() {
    let mut seq = Seq(524);
    let (mut short, mut tight) = (0, f64::INFINITY);
    let small = (0..60).map(|i| (1 + i % 5, 40 + i, 40));
    for (p, points, tries) in small.chain([2, 3, 4].map(|p| (p, 20_000, 400))) {
        let n = traced(p, points, &mut seq);
        let curve = Curve::Nurbs(Arc::new(n.clone()));
        let (lo, hi) = n.knot_vector().ends();
        for k in 0..tries {
            // From a fraction of a span to a good part of the curve.
            let len = (hi - lo) * 0.5 * fmath::powf(1e-4, seq.next());
            let a = lo + (hi - lo - len) * seq.next();
            let (m, h) = (a + 0.5 * len, 0.5 * len);
            let mut c = interpolant(&curve, (m, h), p.min(READ)).unwrap();
            // And a polynomial that is not the interpolant: none is assumed.
            if k % 7 == 0 {
                c[0][seq.below(3)] += 1e-9;
            }
            let at = spans(n.knots(), p, a, a + len).unwrap();
            let (off, rounding) = apart(&n, at, (m, h), &c).unwrap();
            let truth = truly_apart(&n, at, (m, h), &c);
            assert!(
                (truth - Dd::from(off) - Dd::from(rounding)).to_f64() <= 0.0,
                "degree {p}, {at:?}: {} above {off} + {rounding}",
                truth.to_f64()
            );
            let missed = (truth - Dd::from(off)).to_f64();
            if missed > 0.0 {
                short += 1;
                tight = tight.min(rounding / missed);
            }
        }
    }
    assert!(
        short > 500,
        "the computed distance was too small {short} times"
    );
    assert!(
        tight < 60.0,
        "the rounding is {tight} times what was needed at most"
    );
}

/// A value of a piece from its Bernstein coefficients at `x` in `[0, 1]`.
fn value(c: &[[Ivl; 3]], x: f64) -> [Ivl; 3] {
    let mut d = c.to_vec();
    let (x, y) = (Ivl::from(x), one() - Ivl::from(x));
    for r in (1..d.len()).rev() {
        for i in 0..r {
            let next = d[i + 1];
            for (a, b) in d[i].iter_mut().zip(next) {
                *a = *a * y + b * x;
            }
        }
    }
    d[0]
}

/// The largest lower bound of the distance between the curve and its piece, sampled.
fn sampled(curve: &Curve, (a, b): (f64, f64), c: &CurvePiece) -> f64 {
    (0..=64)
        .map(|i| {
            let x = f64::from(i) / 64.0;
            let t = Ivl::from(a) + (Ivl::from(b) - Ivl::from(a)) * Ivl::from(x);
            let p = curve.point_over(t);
            let q = value(&c.points, x);
            norm([p.x - q[0], p.y - q[1], p.z - q[2]]).lo
        })
        .fold(0.0, f64::max)
}

/// A circle and an ellipse are within the remainder of their Taylor polynomials, and not
/// far within it, from a tiny arc to a full turn.
#[test]
fn a_circle_and_an_ellipse_are_within_the_remainder_of_their_polynomials() {
    let frame = Frame::new(
        Point3::new(1.0, 2.0, -3.0),
        Vec3::new(0.3, -0.2, 0.9),
        Vec3::new(1.0, 0.1, 0.0),
    )
    .unwrap();
    let mm = Length::from_mm;
    let circle = Curve::Circle(Circle::new(frame, mm(7.0), Sense::Forward).unwrap());
    let ellipse = Curve::Ellipse(Ellipse::new(frame, mm(9.0), mm(2.0), Sense::Forward).unwrap());
    for (curve, size) in [(&circle, 7.0), (&ellipse, 9.0)] {
        for arc in [TAU, PI, 1.0, 0.1, 1e-3, 1e-9] {
            for start in [0.0, 0.4, -2.0, 5.9] {
                let ab = (start, start + arc);
                let c = curve_piece(curve, (Ivl::from(ab.0), Ivl::from(ab.1))).unwrap();
                let far = sampled(curve, ab, &c);
                assert!(far <= c.off, "{start} + {arc}: {far} above {}", c.off);
                let h: f64 = 0.5 * arc;
                let least = 2.0 * size * fmath::powi(h, 6) / 720.0;
                assert!(
                    c.off <= least * 1.001 + 1e-300,
                    "{arc}: {} of {least}",
                    c.off
                );
                // The sixth derivative is the remainder's first term: the bound is of it.
                if (0.1..=1.0).contains(&arc) {
                    assert!(far > 0.05 * c.off, "{arc}: {far} far below {}", c.off);
                }
            }
        }
    }
}

/// The whole piece of a spline read across its knots, and one of a single span exactly.
#[test]
fn a_spline_piece_holds_the_curve() {
    let mut seq = Seq(8);
    for p in 1..=5 {
        let n = traced(p, 60, &mut seq);
        let curve = Curve::Nurbs(Arc::new(n.clone()));
        let (lo, hi) = n.knot_vector().ends();
        for _ in 0..50 {
            let len = (hi - lo) * 0.3 * seq.next();
            let a = lo + (hi - lo - len) * seq.next();
            let ab = (a, a + len);
            let c = curve_piece(&curve, (Ivl::from(ab.0), Ivl::from(ab.1))).unwrap();
            let far = sampled(&curve, ab, &c);
            assert!(far <= c.off, "degree {p}, {ab:?}: {far} above {}", c.off);
            assert!(c.off < 200.0, "degree {p}, {ab:?}: {}", c.off);
        }
    }
}

/// A surface of degree `p` along `u` and `q` along `v` over `[0, 4] x [0, 3]`, each inner knot
/// of `u` repeated `mu` times and of `v` `mv` times, so it is `C^(p - mu)` across `u`'s lines.
fn net_over((p, mu): (usize, usize), (q, mv): (usize, usize), rational: bool) -> NurbsSurface<3> {
    use scx_nurbs_surface::Net;
    let knots = |p: usize, m: usize, spans: usize| {
        let mut k = vec![0.0; p + 1];
        for i in 1..spans {
            k.extend(vec![i as f64; m]);
        }
        k.extend(vec![spans as f64; p + 1]);
        KnotVector::new(p, k).unwrap()
    };
    let (u, v) = (knots(p, mu, 4), knots(q, mv, 3));
    let (rows, cols) = (u.knots().len() - p - 1, v.knots().len() - q - 1);
    let mut seq = Seq(3);
    let points = (0..rows * cols)
        .map(|k| {
            let (i, j) = (k / cols, k % cols);
            let (x, y) = (4.0 * i as f64 / rows as f64, 3.0 * j as f64 / cols as f64);
            [x, y, 0.6 * seq.next()]
        })
        .collect();
    let weights = rational.then(|| {
        let w = (0..rows * cols).map(|_| 0.7 + 0.6 * seq.next()).collect();
        Net::new(rows, cols, w).unwrap()
    });
    NurbsSurface::new(u, v, Net::new(rows, cols, points).unwrap(), weights).unwrap()
}

fn on(n: &NurbsSurface<3>, uv: [f64; 2]) -> Point3 {
    Point3::from_array(n.point(uv, [Approach::Above; 2]).unwrap())
}

/// A pcurve over `[0, 1]` through uv control points.
fn uv_curve(points: Vec<[f64; 2]>) -> Curve2 {
    let p = points.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap(),
    ))
}

/// The gap in closed form alone, nothing left to the search, to a width of `1e-7`: checked
/// to hold the gap at 4001 parameters and to be no more than the samples' spacing over it.
/// The pcurve's points are read at `home`, which takes them into the domain.
fn checked(
    n: &NurbsSurface<3>,
    pcurve: &Curve2,
    curve: &Curve,
    home: impl Fn([f64; 2]) -> [f64; 2],
) -> Bracket {
    let field = PcurveOnNurbs {
        n,
        pcurve,
        curve,
        net: None,
        kept: kept_in(n, pcurve, false),
        past: None,
    };
    let cells = PcurveOnCells(&field);
    assert!(cells.composes());
    let mut budget = Budget::new(20_000);
    let aim = Aim::Width(1e-7);
    let found = cells
        .gap(
            &[0.0, 1.0],
            aim,
            &mut Nets::new(),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert!(
        found.left.is_empty(),
        "{} left, {budget:?}",
        found.left.len()
    );
    let b = found.bracket;
    let most = (0..=4000)
        .map(|i| {
            let t = f64::from(i) / 4000.0;
            let q = pcurve.point(t);
            let s = on(n, home([q.x, q.y]));
            (s - curve.point(t)).length()
        })
        .fold(0.0, f64::max);
    assert!(b.upper - b.lower <= 1e-7, "{b:?}");
    assert!(most <= b.upper, "{most} above {b:?}");
    assert!(b.upper - most < 1e-4, "{most} far below {b:?}");
    b
}

/// The line between two points of the surface, over `[0, 1]`: not the pcurve's curve, so the
/// gap is one of size, wherever along the edge it is.
fn chord(a: Point3, b: Point3) -> Curve {
    let mid = a + (b - a) * 0.4 + Vec3::new(0.0, 0.0, 0.1);
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = [a, mid, b].map(Point3::to_array).to_vec();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// Along a cell line, beside it, wavering over it, through a corner of four cells and across
/// lines in both directions: on surfaces that are C2, C1 and C0 across the lines, polynomial
/// and rational, each cell's polynomial counts only where the pcurve is in the cell.
#[test]
fn a_pcurve_over_several_cells_is_bounded_on_each() {
    let pcurves = [
        // Along the line u = 2, wholly on it.
        vec![[2.0, 0.2], [2.0, 2.7]],
        // Along it and one rounding off it, inside and out.
        vec![[2.0_f64.next_up(), 0.2], [2.0_f64.next_down(), 0.8]],
        // Wavering over it.
        vec![[2.1, 1.1], [1.7, 1.4], [2.3, 1.6], [1.9, 1.9]],
        // Through the corner (2, 1) of four cells.
        vec![[1.5, 0.5], [2.5, 1.5]],
        vec![[1.6, 1.3], [2.0, 1.0], [2.4, 0.7]],
        // Across every line of both directions.
        vec![[0.1, 0.2], [1.3, 2.0], [3.0, 0.4], [3.9, 2.9]],
        // Touching a line from one side.
        vec![[2.5, 0.3], [1.5, 0.5], [2.5, 0.7]],
    ];
    for u in [(3, 1), (3, 2), (2, 1), (2, 2), (1, 1)] {
        for v in [(1, 1), (2, 1), (3, 3)] {
            for rational in [false, true] {
                let n = net_over(u, v, rational);
                for p in &pcurves {
                    let ends = [p[0], p[p.len() - 1]].map(|q| on(&n, q));
                    checked(&n, &uv_curve(p.clone()), &chord(ends[0], ends[1]), |q| q);
                }
            }
        }
    }
}

/// A surface with a period read by whole periods either way, and across its seam: the gap is
/// the one at home, and a pcurve on the cut keeps to its side.
#[test]
fn a_pcurve_is_read_by_whole_periods_and_across_the_seam() {
    use scx_num::extent2d::Extent2d;
    let frame = Frame::new(
        Point3::new(1.0, 2.0, -3.0),
        Vec3::new(0.3, -0.2, 0.9),
        Vec3::new(1.0, 0.1, 0.0),
    )
    .unwrap();
    let cylinder = crate::Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
    let period = cylinder.arcs().length();
    let box_ = Extent2d::from_bounds(0.0, -1.0, period, 2.0).unwrap();
    let n = crate::Surface::Cylinder(cylinder)
        .to_nurbs(&box_)
        .unwrap()
        .with_periods();
    assert_eq!(n.period(ParamAxis::U), Some(period));
    let into = |[u, v]: [f64; 2]| [u.rem_euclid(period), v];
    let base = [[0.2, -0.5], [0.5, 0.1], [0.9, 0.2], [1.2, 1.3]];
    let edge = |p: &[[f64; 2]; 4]| {
        let at = |q| on(&n, into(q));
        chord(at(p[0]), at(p[3]))
    };
    let home = checked(&n, &uv_curve(base.to_vec()), &edge(&base), into);
    for k in [-3.0, -1.0, 1.0, 2.0] {
        let moved = base.map(|[u, v]| [u + k * period, v]);
        let b = checked(&n, &uv_curve(moved.to_vec()), &edge(&base), into);
        assert!((b.upper - home.upper).abs() < 2e-7, "{k}: {b:?}, {home:?}");
    }
    // Across the seam, at both of its ends and a period on, rising and falling.
    for k in [-1.0, 0.0, 1.0, 2.0] {
        let over = base.map(|[u, v]| [u - 0.7 + k * period, v]);
        checked(&n, &uv_curve(over.to_vec()), &edge(&over), into);
        let mut back = over;
        back.reverse();
        checked(&n, &uv_curve(back.to_vec()), &edge(&back), into);
    }
    // On the cut, to the rounding of a parameter past either end of the domain.
    for (end, at) in [(0.0, -1e-16), (0.0, 0.0), (period, 0.0), (period, 1e-15)] {
        let p = uv_curve(vec![[end + at, -0.5], [end, 1.5]]);
        let ends = [-0.5, 1.5].map(|v| on(&n, [0.0, v]));
        let side = |[_, v]: [f64; 2]| [end, v];
        checked(&n, &p, &chord(ends[0], ends[1]), side);
    }
}

/// A line pcurve constant along a periodic direction at a value in the domain (a seam's
/// pcurve on the cut, an iso line) keeps to the domain there, as a NURBS pcurve whose poles do:
/// its interval values are that value widened by rounding, and are not taken round to the
/// other side of the cut (PF1166). A line that moves along the direction, or sits past the end
/// by more than the rounding, is not kept.
#[test]
fn a_line_pcurve_on_the_cut_keeps_to_its_side() {
    use scx_curve::Line2;
    use scx_num::extent2d::Extent2d;
    use scx_num::vector2d::{Point2, Vec2};
    let frame = Frame::new(
        Point3::new(1.0, 2.0, -3.0),
        Vec3::new(0.3, -0.2, 0.9),
        Vec3::new(1.0, 0.1, 0.0),
    )
    .unwrap();
    let cylinder = crate::Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
    let period = cylinder.arcs().length();
    let box_ = Extent2d::from_bounds(0.0, -1.0, period, 2.0).unwrap();
    let n = crate::Surface::Cylinder(cylinder)
        .to_nurbs(&box_)
        .unwrap()
        .with_periods();
    assert_eq!(n.period(ParamAxis::U), Some(period));
    let line = |u: f64, du: f64| {
        Curve2::Line(Line2::new(Point2::new(u, -0.5), Vec2::new(du, 2.0)).unwrap())
    };
    let home = Some(Ivl::new(0.0, period));
    for u in [0.0, -1e-16, 0.4, period, period + 1e-15] {
        assert_eq!(kept_in(&n, &line(u, 0.0), false), [home, None], "{u}");
    }
    for (u, du) in [
        (period, 1e-9),
        (0.4, 0.1),
        (period + 1e-6, 0.0),
        (-1e-6, 0.0),
    ] {
        assert_eq!(kept_in(&n, &line(u, du), false), [None, None], "{u} {du}");
    }
    // The gap of the seam's edge, read on its side of the cut, at both ends of the domain.
    for end in [0.0, period] {
        let ends = [-0.5, 1.5].map(|v| on(&n, [0.0, v]));
        checked(&n, &line(end, 0.0), &chord(ends[0], ends[1]), |[_, v]| {
            [end, v]
        });
    }
}

/// An edge of a few wide spans that bends at its knots, C2, C1 and C0 there: a part smaller
/// than the spans is far from any one polynomial across a knot, and is cut at it.
#[test]
fn an_edge_is_cut_at_the_knots_it_bends_at() {
    let n = net_over((3, 1), (2, 1), false);
    let pcurve = uv_curve(vec![[0.1, 0.2], [1.3, 2.0], [3.0, 0.4], [3.9, 2.9]]);
    let mut seq = Seq(11);
    for (p, times) in [(3, 1), (3, 2), (3, 3), (2, 1), (5, 2)] {
        let mut knots = vec![0.0; p + 1];
        for k in [0.2, 0.3, 0.701] {
            knots.extend(vec![k; times]);
        }
        knots.extend(vec![1.0; p + 1]);
        let points = (0..knots.len() - p - 1)
            .map(|i| [i as f64, 3.0 * seq.next(), 3.0 * seq.next()])
            .collect();
        let curve = NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, None).unwrap();
        checked(&n, &pcurve, &Curve::Nurbs(Arc::new(curve)), |q| q);
    }
}

/// A bound that decides for the allowance is the one recorded, so it is narrowed on, with what
/// is left of the budget: a budget that decides is never overdrawn by it.
#[test]
fn a_bound_under_the_allowance_is_narrowed_within_the_budget() {
    let n = net_over((3, 1), (2, 1), false);
    let pcurve = uv_curve(vec![[0.1, 0.2], [1.3, 2.0], [3.0, 0.4], [3.9, 2.9]]);
    let curve = chord(on(&n, [0.1, 0.2]), on(&n, [3.9, 2.9]));
    let field = PcurveOnNurbs {
        n: &n,
        pcurve: &pcurve,
        curve: &curve,
        net: None,
        kept: kept_in(&n, &pcurve, false),
        past: None,
    };
    let run = |aim, limit| {
        let mut budget = Budget::new(limit);
        let found = PcurveOnCells(&field).gap(
            &[0.0, 1.0],
            aim,
            &mut Nets::new(),
            &mut budget,
            &Stop::new(),
        );
        (found.ok().map(|c| c.bracket), budget.used())
    };
    let (tight, _) = run(Aim::Width(1e-9), 20_000);
    let gap = tight.unwrap().upper;
    for over in [1.2, 2.0, 5.0] {
        let allowance = over * gap;
        let (least, used) = run(Aim::Against(allowance), 20_000);
        let aim = Aim::Decide {
            allowance,
            width: allowance / 8.0,
        };
        let (b, all) = run(aim, 20_000);
        let (b, least) = (b.unwrap(), least.unwrap());
        assert!(
            b.upper <= least.upper && b.upper >= gap - 1e-9,
            "{over}: {b:?} {least:?}"
        );
        for limit in used..=all {
            let (b, spent) = run(aim, limit);
            assert!(
                b.unwrap().upper <= allowance && spent <= limit,
                "{over} {limit}"
            );
        }
    }
}

/// A pcurve along a side of the box its surface's net is read within a bound over: its poles
/// are on the side, so it is held there however far its pieces' enclosures round past it, and
/// its gap is the net's and the bound, over every piece.
#[test]
fn a_pcurve_along_a_padded_nets_side_is_held_by_its_poles() {
    let side = 0.999_99;
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 200.0, 200.0]).unwrap(),
        KnotVector::new(1, vec![side, side, 3.0, 3.0]).unwrap(),
        Net::new(
            2,
            2,
            vec![
                [0.0, side, 0.0],
                [0.0, 3.0, 0.0],
                [200.0, side, 0.0],
                [200.0, 3.0, 0.0],
            ],
        )
        .unwrap(),
        None,
    )
    .unwrap();
    // uneven knots, and poles at their Greville points: `u(t) = t`
    let mut knots = vec![0.0; 4];
    knots.extend((1..60).map(|i| 200.0 * fmath::powi(f64::from(i) / 60.0, 2)));
    knots.extend([200.0; 4]);
    let us: Vec<f64> = (0..knots.len() - 4)
        .map(|i| (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0)
        .collect();
    let kv = KnotVector::new(3, knots.clone()).unwrap();
    let poles = us.iter().map(|&u| [u.min(200.0), side]).collect();
    let pcurve = Curve2::Nurbs(Arc::new(NurbsCurve::new(kv.clone(), poles, None).unwrap()));
    let points = us.iter().map(|&u| [u, side, 1e-6]).collect();
    let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()));
    knots.dedup();
    let pad = NetPad {
        bound: 1e-5,
        box_: n.domain(),
        periods: [None; 2],
    };
    let gap = |kept| {
        let f = PcurveOnNurbs {
            n: &n,
            pcurve: &pcurve,
            curve: &curve,
            net: Some(pad),
            kept,
            past: None,
        };
        let aim = Aim::Width(2.5e-5);
        let mut budget = Budget::new(10_000);
        PcurveOnCells(&f)
            .gap(&knots, aim, &mut Nets::new(), &mut budget, &Stop::new())
            .map(|c| (c.bracket, c.left.len()))
    };
    // by their enclosures alone some pieces are off the box, and have no bound
    assert!(!matches!(gap([None, None]), Ok((_, 0))));
    let (b, left) = gap(kept_in(&n, &pcurve, true)).unwrap();
    assert_eq!(left, 0);
    assert!((1.1e-5..1.2e-5).contains(&b.upper()), "{b:?}");
    assert_eq!(kept_in(&n, &pcurve, false), [None, None]);
    // one pole past the side: on it by a parameter's rounding there, else its values are not
    // proved on the box
    let Curve2::Nurbs(c) = &pcurve else {
        unreachable!()
    };
    let moved = |to: f64| {
        let mut poles = c.points().to_vec();
        poles[5][1] = to;
        let c = NurbsCurve::new(c.knot_vector().clone(), poles, None).unwrap();
        kept_in(&n, &Curve2::Nurbs(Arc::new(c)), true)
    };
    assert!(moved(side).iter().all(Option::is_some));
    assert!(moved(side.next_up()).iter().all(Option::is_some));
    assert!(moved(side.next_down()).iter().all(Option::is_some));
    let rounding = 8.0 * f64::EPSILON * side.abs().max(1.0);
    assert_eq!(moved(side - 2.0 * rounding)[1], None);
}

// ---------------------------------------------------------------------------------------
// TG2 (PF109): which edges take the closed form, and the composed bound on rational sheets
// under circle and ellipse edges.

fn field<'a>(n: &'a NurbsSurface<3>, pcurve: &'a Curve2, curve: &'a Curve) -> PcurveOnNurbs<'a> {
    PcurveOnNurbs {
        n,
        pcurve,
        curve,
        net: None,
        kept: kept_in(n, pcurve, false),
        past: None,
    }
}

/// Issue #1855: the mitre of two rounds that match curvature, a quintic edge with a quintic pcurve
/// on a rational net of degrees 3 and 7, composes at degree 55: the bound holds the gap, along one
/// cell, across lines and both ways round, with nothing left to the search.
#[test]
fn a_quintic_mitre_on_a_net_of_degrees_3_and_7_composes() {
    let n = net_over((3, 3), (7, 7), true);
    let uvs = [
        [
            [0.1, 0.1],
            [0.3, 0.2],
            [0.4, 0.5],
            [0.6, 0.6],
            [0.7, 0.8],
            [0.9, 0.9],
        ],
        [
            [0.5, 0.2],
            [0.8, 0.5],
            [1.1, 0.7],
            [1.3, 1.1],
            [1.6, 1.3],
            [1.8, 1.7],
        ],
    ];
    for mut uv in uvs {
        for _ in 0..2 {
            let pcurve = uv_curve(uv.to_vec());
            let [a, b] = [uv[0], uv[5]].map(|q| on(&n, q));
            let along = |k: u32| a + (b - a) * (f64::from(k) / 5.0);
            let points = (0..6).map(|k| along(k).to_array()).collect();
            let knots = [[0.0; 6], [1.0; 6]].concat();
            let knots = KnotVector::new(5, knots).unwrap();
            let edge = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
            checked(&n, &pcurve, &edge, |q| q);
            uv.reverse();
        }
    }
}

/// A circle, an ellipse, a line and a spline edge compose over a polynomial pcurve; a parabola or
/// a hyperbola, and a difference past degree `MOST` do not (they go to the search). A rational
/// pcurve composes.
#[test]
fn only_the_edges_with_a_polynomial_form_compose() {
    let mm = Length::from_mm;
    let frame = Frame::new(
        Point3::new(1.0, 2.0, 0.3),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let n = net_over((3, 1), (3, 1), true);
    let line = uv_curve(vec![[0.5, 0.5], [2.0, 1.5]]);
    let on_line = |c: &Curve| PcurveOnCells(&field(&n, &line, c)).composes();
    let spline = chord(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0));
    assert!(on_line(&Curve::Circle(
        Circle::new(frame, mm(1.0), Sense::Forward).unwrap()
    )));
    assert!(on_line(&Curve::Ellipse(
        Ellipse::new(frame, mm(2.0), mm(1.0), Sense::Forward).unwrap()
    )));
    assert!(on_line(&spline));
    let parabola =
        Curve::Parabola(scx_curve::Parabola::new(frame, mm(1.0), Sense::Forward).unwrap());
    assert!(!on_line(&parabola));
    let hyperbola = Curve::Hyperbola(
        scx_curve::Hyperbola::new(frame, mm(2.0), mm(1.0), Sense::Forward).unwrap(),
    );
    assert!(!on_line(&hyperbola));

    // A rational pcurve (a quarter circle in the parameter plane as weighted poles, PF7047).
    let w = FRAC_1_SQRT_2;
    let rational = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[1.0, 0.5], [2.0, 0.5], [2.0, 1.5]],
            Some(vec![1.0, w, 1.0]),
        )
        .unwrap(),
    ));
    assert!(PcurveOnCells(&field(&n, &rational, &spline)).composes());

    // On a bicubic under a line: a pcurve of degree 10 makes 10 * 6 + 1, past the limit, one of
    // degree 9 makes 55.
    let high = uv_curve(
        (0..11)
            .map(|i| [0.3 * f64::from(i), 0.2 * f64::from(i)])
            .collect(),
    );
    assert!(!PcurveOnCells(&field(&n, &high, &spline)).composes());
    let near = uv_curve(
        (0..10)
            .map(|i| [0.3 * f64::from(i), 0.2 * f64::from(i)])
            .collect(),
    );
    assert!(PcurveOnCells(&field(&n, &near, &spline)).composes());
}

/// Circle and ellipse edges over polynomial and rational sheets: the composed bound holds the gap
/// at 4001 parameters and is tight (`checked`), on a seeded sweep of frames, sizes and pcurves.
#[test]
fn a_circle_or_ellipse_edge_on_a_rational_sheet_is_bounded() {
    let mm = Length::from_mm;
    let mut seq = Seq(109);
    for case in 0..24 {
        let rational = case % 2 == 1;
        let n = net_over(
            [(3, 1), (2, 1), (3, 2)][case % 3],
            [(3, 1), (1, 1), (2, 1)][case % 3],
            rational,
        );
        let normal = Vec3::new(seq.next() - 0.5, seq.next() - 0.5, 1.0);
        let frame = Frame::new(
            Point3::new(1.0 + 2.0 * seq.next(), 1.0 + seq.next(), 0.3 * seq.next()),
            normal,
            Vec3::new(1.0, 0.2 * seq.next(), 0.0),
        )
        .unwrap();
        let curve = if case % 4 < 2 {
            Curve::Circle(Circle::new(frame, mm(0.5 + seq.next()), Sense::Forward).unwrap())
        } else {
            Curve::Ellipse(
                Ellipse::new(
                    frame,
                    mm(1.0 + seq.next()),
                    mm(0.3 + 0.3 * seq.next()),
                    Sense::Forward,
                )
                .unwrap(),
            )
        };
        let points: Vec<[f64; 2]> = (0..2 + case % 3)
            .map(|_| [0.3 + 3.4 * seq.next(), 0.3 + 2.4 * seq.next()])
            .collect();
        checked(&n, &uv_curve(points), &curve, |q| q);
    }
}

/// A curve in 3-D over `[0, 1]` (one span) whose control points are `O + u x + v y + h z`
/// in `frame`, each `[u, v, h, w]` (`w` its weight where `rational`).
fn over_plane(frame: &Frame, points: &[[f64; 4]], rational: bool) -> Curve {
    let p = points.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![1.0; p + 1]);
    let (o, x, y, z) = (
        frame.origin(),
        frame.x().as_vec(),
        frame.y().as_vec(),
        frame.z().as_vec(),
    );
    let pts = points
        .iter()
        .map(|&[u, v, h, _]| (o + x * u + y * v + z * h).to_array())
        .collect();
    let weights = rational.then(|| points.iter().map(|q| q[3]).collect());
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), pts, weights).unwrap(),
    ))
}

/// The pcurve of `curve` through the plane chart of `frame` (the pin's pcurve of an edge on
/// a fill whose parameters are its plane's coordinates, `scx_repair::patch_loop`).
fn plane_pcurve(frame: Frame, curve: &Curve) -> Curve2 {
    let chart = scx_curve::Chart::new(frame, Sense::Forward, ChartKind::Plane).unwrap();
    let ends = [0.0, 1.0].map(|t| chart.inverse(curve.point(t)));
    Curve2::OnChart(Arc::new(
        OnChart::new(
            curve.clone(),
            chart,
            scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
            ends,
        )
        .unwrap(),
    ))
}

/// Row SD237: a pcurve through a plane's chart of a line, a polynomial or a rational spline
/// composes as the affine image of the curve's homogeneous Bernstein coefficients, the
/// rational one with the curve's weights, on polynomial and rational sheets, across cell
/// lines: the composed bound holds the gap at 4001 parameters and is tight (`checked`).
#[test]
fn a_plane_charts_pcurve_composes_rational_or_not() {
    let frame = Frame::new(
        Point3::new(0.3, -0.2, 0.5),
        Vec3::new(0.2, -0.1, 1.0),
        Vec3::new(1.0, 0.3, 0.0),
    )
    .unwrap();
    let mut seq = Seq(237);
    for case in 0..24 {
        let rational = case % 2 == 1;
        let n = net_over(
            [(3, 1), (2, 1), (3, 2)][case % 3],
            [(3, 1), (1, 1), (2, 1)][case % 3],
            case % 4 >= 2,
        );
        // degree 1 to 5, inside the sheet's domain [0, 4] x [0, 3], off it by up to 0.4
        let points: Vec<[f64; 4]> = (0..2 + case % 5)
            .map(|_| {
                [
                    0.3 + 3.4 * seq.next(),
                    0.3 + 2.4 * seq.next(),
                    0.4 * seq.next() - 0.2,
                    0.5 + seq.next(),
                ]
            })
            .collect();
        let curve = over_plane(&frame, &points, rational);
        let pcurve = plane_pcurve(frame, &curve);
        checked(&n, &pcurve, &curve, |q| q);
        // A line through the same chart.
        let line =
            Curve::Line(scx_curve::Line::through(curve.point(0.0), curve.point(1.0)).unwrap());
        if case % 4 == 0 {
            let pl = plane_pcurve(frame, &line);
            checked(&n, &pl, &line, |q| q);
        }
    }
}

/// Only a plane's chart composes: a cylinder's chart of the same curve goes to the search.
#[test]
fn only_a_plane_charts_pcurve_composes() {
    let frame = Frame::new(
        Point3::new(0.3, -0.2, 0.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let n = net_over((3, 1), (3, 1), false);
    let curve = over_plane(
        &frame,
        &[
            [0.5, 0.5, 0.0, 1.0],
            [1.5, 2.0, 0.1, 0.7],
            [3.0, 1.0, 0.0, 1.0],
        ],
        true,
    );
    let plane = plane_pcurve(frame, &curve);
    assert!(PcurveOnCells(&field(&n, &plane, &curve)).composes());
    let cylinder = scx_curve::Chart::new(
        frame,
        Sense::Forward,
        ChartKind::Cylinder {
            radius: Length::from_mm(2.0),
        },
    )
    .unwrap();
    let ends = [0.0, 1.0].map(|t| cylinder.inverse(curve.point(t)));
    let on_cylinder = Curve2::OnChart(Arc::new(
        OnChart::new(
            curve.clone(),
            cylinder,
            scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
            ends,
        )
        .unwrap(),
    ));
    assert!(!PcurveOnCells(&field(&n, &on_cylinder, &curve)).composes());
}

// ---------------------------------------------------------------------------------------
// PF7047: a NURBS pcurve with weights.

/// The curve over `[0, end]` (one span) of these control points and weights.
fn weighted<const D: usize>(points: Vec<[f64; D]>, w: Vec<f64>, end: f64) -> NurbsCurve<D> {
    let p = points.len() - 1;
    let mut knots = vec![0.0; p + 1];
    knots.extend(vec![end; p + 1]);
    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, Some(w)).unwrap()
}

/// The plane `z = 0` as a net whose parameters are `x` and `y`, over `[0, 4] x [0, 3]`.
fn flat() -> NurbsSurface<3> {
    let k = |b: f64| KnotVector::new(1, vec![0.0, 0.0, b, b]).unwrap();
    let points = vec![[0.0; 3], [0.0, 3.0, 0.0], [4.0, 0.0, 0.0], [4.0, 3.0, 0.0]];
    NurbsSurface::new(k(4.0), k(3.0), Net::new(2, 2, points).unwrap(), None).unwrap()
}

/// `count` control points inside the domain, and weights from 1 to `spread`, both met, the
/// others spread evenly in size.
fn spread_curve(seq: &mut Seq, count: usize, spread: f64) -> (Vec<[f64; 2]>, Vec<f64>) {
    let points = (0..count)
        .map(|_| [0.3 + 3.4 * seq.next(), 0.3 + 2.4 * seq.next()])
        .collect();
    let mut w: Vec<f64> = (0..count)
        .map(|_| fmath::powf(spread, seq.next()))
        .collect();
    let i = seq.below(count);
    w[i] = 1.0;
    w[(i + 1 + seq.below(count - 1)) % count] = spread;
    (points, w)
}

/// The largest `|S(p(t)) - C(t)|` at 8001 parameters over `[0, end]`, spread evenly in
/// `log(t / (end - t))`: a curve whose weights differ by a factor turns from one control
/// point to the next where that ratio is of the factor's size, however near an end.
fn sampled_gap(n: &NurbsSurface<3>, pcurve: &Curve2, curve: &Curve, end: f64) -> f64 {
    (-4000..=4000)
        .map(|i| {
            let t = end / (1.0 + fmath::powf(2.0, -f64::from(i) / 100.0));
            let q = pcurve.point(t);
            (on(n, [q.x, q.y]) - curve.point(t)).length()
        })
        .fold(0.0, f64::max)
}

/// The closed form alone over `[0, end]`, nothing left to the search.
fn closed(
    (n, pcurve, curve): (&NurbsSurface<3>, &Curve2, &Curve),
    end: f64,
    aim: Aim,
    budget: &mut Budget,
) -> Bracket {
    let field = field(n, pcurve, curve);
    let cells = PcurveOnCells(&field);
    assert!(cells.composes());
    let found = cells
        .gap(&[0.0, end], aim, &mut Nets::new(), budget, &Stop::new())
        .unwrap();
    assert!(found.left.is_empty(), "{:?} left", found.left);
    found.bracket
}

fn reversed<const D: usize>(c: &NurbsCurve<D>) -> NurbsCurve<D> {
    let (mut p, mut w) = (c.points().to_vec(), c.weights().unwrap().to_vec());
    p.reverse();
    w.reverse();
    weighted(p, w, 1.0)
}

/// The bound holds the gap sampled and is the width asked above it, on polynomial and
/// rational nets across their cell lines, for weights alike and up to 256 apart (past about
/// 1000 a part may cross more cells than are composed, and is left to the search), and the
/// same edge run backwards has the same gap.
#[test]
fn a_weighted_pcurves_bound_holds_the_gap() {
    let mut seq = Seq(7047);
    for spread in [1.0, 2.0, 16.0, 256.0] {
        for case in 0..12 {
            let (uv, w) = spread_curve(&mut seq, 3 + case % 4, spread);
            let n = net_over(
                [(3, 1), (2, 1), (3, 2)][case % 3],
                [(3, 1), (1, 1), (2, 1)][case % 3],
                case % 2 == 1,
            );
            let ends = [on(&n, uv[0]), on(&n, uv[uv.len() - 1])];
            let p = weighted(uv, w, 1.0);
            let back = Curve2::Nurbs(Arc::new(reversed(&p)));
            let p = Curve2::Nurbs(Arc::new(p));
            let c = Curve::Nurbs(Arc::new(weighted(
                vec![ends[0].to_array(), [2.0, 1.5, 0.4], ends[1].to_array()],
                vec![1.0, spread, 1.0],
                1.0,
            )));
            let Curve::Nurbs(c3) = &c else { unreachable!() };
            let c_back = Curve::Nurbs(Arc::new(reversed(c3)));
            let aim = Aim::Width(1e-6);
            let b = closed((&n, &p, &c), 1.0, aim, &mut Budget::new(20_000));
            let most = sampled_gap(&n, &p, &c, 1.0);
            assert!(b.upper - b.lower <= 1e-6, "{spread} {case}: {b:?}");
            assert!(most <= b.upper, "{spread} {case}: {most} above {b:?}");
            assert!(b.upper - most < 1e-3, "{spread} {case}: {most} under {b:?}");
            let r = closed((&n, &back, &c_back), 1.0, aim, &mut Budget::new(20_000));
            assert!(
                r.lower <= b.upper && b.lower <= r.upper,
                "{spread} {case}: {b:?} backwards {r:?}"
            );
        }
    }
}

/// A curve over the plane at the height `d`, above or below, on its pcurve's own weights,
/// has the gap `|d|` exactly: it is within an allowance just over that and proved past one
/// just under it (by a millionth and the enclosures' width), in the units of one piece and no search, forwards and backwards.
#[test]
fn a_weighted_pcurve_just_outside_the_allowance_is_refused() {
    let n = flat();
    let mut seq = Seq(47);
    for spread in [1.0, 3.0, SPREAD] {
        // The enclosures of a piece are about `eps` times the spread of the points' size wide.
        let blur = 64.0 * f64::EPSILON * spread * 4.0;
        for d in [1e-5, -1e-5, 1e-2, -1e-2] {
            let (uv, w) = spread_curve(&mut seq, 4, spread);
            let p = weighted(uv.clone(), w.clone(), 1.0);
            let c = weighted(uv.iter().map(|q| [q[0], q[1], d]).collect(), w, 1.0);
            for (p, c) in [(reversed(&p), reversed(&c)), (p, c)] {
                let (p, c) = (Curve2::Nurbs(Arc::new(p)), Curve::Nurbs(Arc::new(c)));
                for (side, past) in [(1.0, false), (-1.0, true)] {
                    let allowance = d.abs() + side * (1e-6 * d.abs() + blur);
                    let mut budget = Budget::new(4);
                    let b = closed((&n, &p, &c), 1.0, Aim::Against(allowance), &mut budget);
                    assert_eq!(b.exceeds(allowance), Some(past), "{spread} {d}: {b:?}");
                }
            }
        }
    }
}

/// A quarter circle's rational quadratic in the plane, weights `1, cos 45, 1`: on the same
/// arc its gap is rounding, and off the circle at its own angle the gap is that of the two
/// angles, `2 r sin(|phi(t) - t| / 2)`, whose largest value is read in closed form of `t`.
#[test]
fn a_weighted_arc_is_bounded_against_its_circle() {
    let (n, r) = (flat(), 1.5);
    let w = vec![1.0, FRAC_1_SQRT_2, 1.0];
    let uv = vec![[0.5 + r, 0.5], [0.5 + r, 0.5 + r], [0.5, 0.5 + r]];
    let p = Curve2::Nurbs(Arc::new(weighted(uv.clone(), w.clone(), PI / 2.0)));
    let same = uv.iter().map(|q| [q[0], q[1], 0.0]).collect();
    let same = Curve::Nurbs(Arc::new(weighted(same, w, PI / 2.0)));
    let aim = Aim::Against(1e-12);
    let b = closed((&n, &p, &same), PI / 2.0, aim, &mut Budget::new(4));
    assert!(b.upper <= 1e-12, "{b:?}");

    let frame = Frame::new(
        Point3::new(0.5, 0.5, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle = Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap());
    let aim = Aim::Width(1e-9);
    let b = closed((&n, &p, &circle), PI / 2.0, aim, &mut Budget::new(20_000));
    // The rational quarter at `s = 2 t / pi`: `tan(phi / 2)` is `s / (s + sqrt 2 (1 - s))`.
    let most = (0..=20_000)
        .map(|i| {
            let s = f64::from(i) / 20_000.0;
            let phi = 2.0 * fmath::atan2(s, s + SQRT_2 * (1.0 - s));
            2.0 * r * fmath::sin((phi - s * PI / 2.0).abs() / 2.0)
        })
        .fold(0.0, f64::max);
    assert!(most > 1e-3, "{most}");
    assert!((b.upper - most).abs() < 2e-9 + 1e-8, "{b:?} {most}");
    assert!(most <= b.upper, "{b:?} {most}");
}

/// PF7047's cost: an edge on its own weights over a net is proved from its pieces, a unit
/// each, where the search needs many times that. Past [`SPREAD`] the edge is the search's.
#[test]
fn a_weighted_pcurve_needs_no_search() {
    let n = flat();
    let mut seq = Seq(4);
    for ulp in [0.0, f64::EPSILON] {
        let (uv, _) = spread_curve(&mut seq, 4, 1.0);
        let w = vec![1.0, 1.0 + ulp, 1.0, 1.0 - ulp / 2.0];
        let c = uv.iter().map(|q| [q[0], q[1], 0.0]).collect();
        let c = Curve::Nurbs(Arc::new(weighted(c, w.clone(), 1.0)));
        let p = Curve2::Nurbs(Arc::new(weighted(uv, w, 1.0)));
        let aim = Aim::Against(1e-9);
        let mut few = Budget::new(4);
        let b = super::super::pcurve_edge_gap(
            &crate::Surface::Nurbs(Arc::new(n.clone())),
            &p,
            &c,
            &scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
            aim,
            &mut few,
            &Stop::new(),
        )
        .unwrap();
        assert!(b.upper <= 1e-9 && few.used() <= 2, "{b:?} {few:?}");
        let mut same = Budget::new(4);
        let f = field(&n, &p, &c);
        assert!(super::super::search(&f, &[0.0, 1.0], aim, &mut same, &Stop::new()).is_err());
    }
    let (uv, w) = spread_curve(&mut seq, 4, 2.0 * SPREAD);
    let c = chord(on(&n, uv[0]), on(&n, uv[3]));
    let p = Curve2::Nurbs(Arc::new(weighted(uv, w, 1.0)));
    assert!(!PcurveOnCells(&field(&n, &p, &c)).composes());
}

/// Weights [`SPREAD`] apart over a net of several cells: whatever is left to the search, the
/// bracket holds the gap.
#[test]
fn a_widely_weighted_pcurve_is_bounded_with_the_searchs_help() {
    let mut seq = Seq(24);
    for case in 0..6 {
        let (uv, w) = spread_curve(&mut seq, 3 + case % 3, SPREAD);
        let n = net_over((2, 1), (2, 1), case % 2 == 1);
        let c = chord(on(&n, uv[0]), on(&n, uv[uv.len() - 1]));
        let p = Curve2::Nurbs(Arc::new(weighted(uv, w, 1.0)));
        assert!(PcurveOnCells(&field(&n, &p, &c)).composes());
        let b = super::super::pcurve_edge_gap(
            &crate::Surface::Nurbs(Arc::new(n.clone())),
            &p,
            &c,
            &scx_num::extent1d::Extent1d::new(0.0, 1.0).unwrap(),
            Aim::Width(1e-4),
            &mut Budget::new(20_000),
            &Stop::new(),
        )
        .unwrap();
        let most = sampled_gap(&n, &p, &c, 1.0);
        assert!(
            most <= b.upper && b.upper - b.lower <= 1e-4,
            "{case}: {most} {b:?}"
        );
    }
}

#[test]
fn only_a_point_argument_at_a_knot_selects_one_control() {
    let knots = [1., 1., 2., 2.];
    let pts = [[Ivl::from(2.)], [Ivl::from(6.)]];
    let at = |x| blossom(&knots, 1, 1, &pts, &[x]).unwrap()[0];
    assert_eq!(at(Ivl::from(1.)), pts[0][0]);
    assert_eq!(at(Ivl::from(2.)), pts[1][0]);
    let left = at(Ivl::new(1., 1.25));
    let right = at(Ivl::new(1.75, 2.));
    assert!(left.lo <= 2. && left.hi >= 3.);
    assert!(right.lo <= 5. && right.hi >= 6.);
    let inside = at(Ivl::from(1.125));
    assert!(inside.lo <= 2.5 && inside.hi >= 2.5);
}

/// [`pcurve_pair_bound`] on work without a limit.
fn bounded(nets: [&NurbsSurface<3>; 2], trims: [&Curve2; 2], span: (f64, f64)) -> Option<f64> {
    pcurve_pair_bound(nets, trims, span, &mut Budget::unlimited(), &Stop::new())
}

/// The bound must hold even when both trims are weighted and either can
/// cross a knot line. Compare independent nets, in both orders.
#[test]
fn the_two_images_are_bounded_on_every_cell_pair() {
    let weighted = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
            vec![[1.9, 0.9], [2.05, 0.95], [2.1, 1.05]],
            Some(vec![1., 0.85, 1.]),
        )
        .unwrap(),
    ));
    let cubic = uv_curve(vec![[1.8, 1.1], [1.95, 1.01], [2.05, 0.97], [2.15, 0.92]]);
    for rat in [false, true] {
        let a = net_over((2, 2), (1, 1), rat);
        let b = net_over((3, 1), (2, 2), !rat);
        for p in [&weighted, &cubic] {
            for q in [&weighted, &cubic] {
                for (lo, hi) in [(0., 1.), (0.25, 0.35), (0.55, 0.9)] {
                    let bound = bounded([&a, &b], [p, q], (lo, hi))
                        .unwrap()
                        .min(bounded([&b, &a], [q, p], (lo, hi)).unwrap());
                    let at = |n, c: &Curve2, t| {
                        let uv = c.point(t);
                        on(n, [uv.x, uv.y])
                    };
                    for i in 0..=256 {
                        let t = lo + (hi - lo) * f64::from(i) / 256.;
                        assert!((at(&a, p, t) - at(&b, q, t)).length() <= bound);
                    }
                }
            }
        }
    }
}

/// Crossing a trim knot or exceeding the degree limit must not silently
/// substitute the polynomial on just one side.
#[test]
fn a_pair_without_a_single_piece_gets_no_bound() {
    let n = net_over((3, 1), (3, 1), true);
    let p = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(1, vec![0., 0., 0.4, 1., 1.]).unwrap(),
            vec![[0., 0.], [0.2, 0.2], [0.3, 0.1]],
            None,
        )
        .unwrap(),
    ));
    let high = uv_curve(vec![[0.1, 0.1]; 8]);
    let pair = |c| bounded([&n, &n], [&p, c], (0., 0.4));
    assert!(pair(&p).unwrap() < 1e-10);
    assert!(pair(&high).is_none());
    for ab in [(0., 1.), (0., 0.), (1., 0.), (0., f64::INFINITY)] {
        assert!(bounded([&n, &n], [&p, &p], ab).is_none());
    }
}

/// One pair of cells takes no unit, and a stop that is set is heard all the same.
#[test]
fn a_single_pair_of_cells_hears_the_stop() {
    let sheet = |z: f64| {
        let knots = || KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let at = vec![[0., 0., z], [0., 1., z], [1., 0., z], [1., 1., z]];
        NurbsSurface::new(knots(), knots(), Net::new(2, 2, at).unwrap(), None).unwrap()
    };
    let (a, b) = (sheet(0.), sheet(2e-6));
    let trim = uv_curve(vec![[0., 0.], [1., 1.]]);
    let (mut budget, stop) = (Budget::new(0), Stop::new());
    let mut run = || {
        let trims = [&trim, &trim];
        pcurve_pair_bound([&a, &b], trims, (0., 1.), &mut budget, &stop)
    };
    assert!(run().is_some_and(|g| (2e-6..2.1e-6).contains(&g)));
    stop.set();
    assert!(run().is_none());
    assert_eq!(budget.used(), 0);
}

/// Swapping the sides changes no bit, a trim that leaves a cell is measured by the
/// cells it meets alone, and each further pair of cells is paid for before it is read.
#[test]
fn a_pair_is_bounded_alike_from_either_side_and_paid_by_the_cells() {
    let (a, b) = (
        net_over((2, 2), (1, 1), true),
        net_over((3, 1), (2, 2), false),
    );
    let p = uv_curve(vec![[1.8, 1.1], [1.95, 1.01], [2.05, 0.97], [2.15, 0.92]]);
    let q = uv_curve(vec![[1.9, 0.9], [2.05, 0.95], [2.1, 1.05]]);
    for span in [(0., 1.), (0.25, 0.35), (0.55, 0.9)] {
        let run = |nets, trims, work, stop: &Stop| {
            let mut budget = Budget::new(work);
            (
                pcurve_pair_bound(nets, trims, span, &mut budget, stop),
                budget.used(),
            )
        };
        let (one, units) = run([&a, &b], [&p, &q], 100, &Stop::new());
        let (other, same) = run([&b, &a], [&q, &p], 100, &Stop::new());
        assert_eq!(one.unwrap().to_bits(), other.unwrap().to_bits());
        assert_eq!(units, same);
        assert_eq!(run([&a, &b], [&p, &q], units, &Stop::new()), (one, units));
        if units > 0 {
            assert_eq!(
                run([&a, &b], [&p, &q], units - 1, &Stop::new()),
                (None, units)
            );
        }
        // Heard on entry, so also where the one pair of cells takes no unit.
        let stop = Stop::new();
        stop.set();
        assert_eq!(run([&a, &b], [&p, &q], 100, &stop), (None, 0));
    }
}
