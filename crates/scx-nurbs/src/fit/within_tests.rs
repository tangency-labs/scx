// Written for solidcorex. Apache-2.0.
//! FT3's tests (77 §8): every bound is judged against the closed form (the distance from the
//! analytic source, or from a B-spline source's own exact evaluation), never against the pin's
//! output. The pin's `within.rs` tests are ported; the analytic sources are new.

use super::within::{Cap, Memo, Plug, Source, Unplugged, Work, search, search_by, weighed};
use super::*;
use crate::{Approach, KnotVector, NurbsCurve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::trig::Trig;

/// A closed-form curve: `f` over any scalar with sine and cosine.
struct Analytic<F> {
    lo: f64,
    hi: f64,
    f: F,
}

/// The closed form's own evaluator: `f64`, [`Ivl`] and [`Jet2`] run the same code.
trait Form {
    fn at<T: Trig>(&self, t: T) -> [T; 3];
}

impl<F: Form> CurveFn<3> for Analytic<F> {
    fn domain(&self) -> Extent1d {
        Extent1d::new(self.lo, self.hi).expect("a finite domain")
    }
    fn breaks(&self) -> &[f64] {
        &[]
    }
    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        self.f.at(t)
    }
}

fn k<T: Trig>(x: f64) -> T {
    T::lift(x)
}

/// A circle of radius 10 in the plane z = 0.
struct Circle;
impl Form for Circle {
    fn at<T: Trig>(&self, t: T) -> [T; 3] {
        let (s, c) = t.sin_cos();
        [k::<T>(10.0) * c, k::<T>(10.0) * s, k(0.0)]
    }
}

/// An ellipse of semi-axes 10 and 4.
struct Ellipse;
impl Form for Ellipse {
    fn at<T: Trig>(&self, t: T) -> [T; 3] {
        let (s, c) = t.sin_cos();
        [k::<T>(10.0) * c, k::<T>(4.0) * s, k(0.0)]
    }
}

/// A helix of radius 5 rising 2 a radian.
struct Helix;
impl Form for Helix {
    fn at<T: Trig>(&self, t: T) -> [T; 3] {
        let (s, c) = t.sin_cos();
        [k::<T>(5.0) * c, k::<T>(5.0) * s, k::<T>(2.0) * t]
    }
}

/// The involute of the circle of radius 10.
struct Involute;
impl Form for Involute {
    fn at<T: Trig>(&self, t: T) -> [T; 3] {
        let (s, c) = t.sin_cos();
        let r = k::<T>(10.0);
        [r * (c + t * s), r * (s - t * c), k(0.0)]
    }
}

/// The parabola `(t, t^2 / 4)`.
struct Parabola;
impl Form for Parabola {
    fn at<T: Trig>(&self, t: T) -> [T; 3] {
        [t, k::<T>(0.25) * t.sqr(), k(0.0)]
    }
}

fn analytic<F: Form>(f: F, lo: f64, hi: f64) -> Analytic<F> {
    Analytic { lo, hi, f }
}

fn fit<const D: usize>(
    source: &impl CurveFn<D>,
    within: f64,
    degree: usize,
    start: Option<[f64; D]>,
    end: Option<[f64; D]>,
) -> Result<Fitted<D>, FitError> {
    let aim = FitAim {
        within,
        degree,
        start,
        end,
    };
    fit_within(source, &aim, &mut Budget::unlimited(), &Stop::new())
}

fn sub<const D: usize>(a: [f64; D], b: [f64; D]) -> [f64; D] {
    core::array::from_fn(|i| a[i] - b[i])
}

fn length<const D: usize>(a: [f64; D]) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// The largest absolute coordinate of `c`'s control points.
fn size<const D: usize>(c: &NurbsCurve<D>) -> f64 {
    c.points()
        .iter()
        .flatten()
        .fold(0.0_f64, |m, x| m.max(x.abs()))
}

/// The legs `P1 - P0` and `Pn - P(n-1)` of `c`.
fn end_legs<const D: usize>(c: &NurbsCurve<D>) -> ([f64; D], [f64; D]) {
    let p = c.points();
    let n = p.len();
    (sub(p[1], p[0]), sub(p[n - 1], p[n - 2]))
}

/// Checks the fit's structure (clamped on the source's domain, simple interior knots, the
/// degree, one span bound per span on its breaks) and every span's bound against the
/// closed-form distance `|source(t) - fit(t)|` at 64 points of the span and its ends. The
/// largest distance found is returned.
fn holds<const D: usize>(source: &impl CurveFn<D>, fitted: &Fitted<D>, p: usize) -> f64 {
    let c = &fitted.curve;
    let knots = c.knots();
    assert_eq!(c.degree(), p);
    assert!(!c.is_rational());
    let (lo, hi) = (source.domain().min(), source.domain().max());
    let tail = knots.len() - p - 1;
    assert!(knots[..=p].iter().all(|&k| k == lo), "{knots:?}");
    assert!(knots[tail..].iter().all(|&k| k == hi), "{knots:?}");
    let mut breaks = knots.to_vec();
    breaks.dedup();
    assert!(breaks.windows(2).all(|w| w[0] < w[1]), "{knots:?}");
    assert_eq!(fitted.spans.len(), breaks.len() - 1);
    let mut worst = 0.0_f64;
    for (s, w) in fitted.spans.iter().zip(breaks.windows(2)) {
        assert_eq!((s.span.min(), s.span.max()), (w[0], w[1]));
        assert!(s.bound >= 0.0 && s.bound <= fitted.bound);
        for i in 0..=64 {
            let t = w[0] + (w[1] - w[0]) * f64::from(i) / 64.0;
            let a = source.eval(t);
            let b = c.point(t, Approach::Above).unwrap();
            let gap = length(sub(a, b));
            worst = worst.max(gap);
            assert!(gap <= s.bound, "at {t}: {gap} past {}", s.bound);
        }
    }
    assert_eq!(c.point(lo, Approach::Above).unwrap(), source.eval(lo));
    assert_eq!(c.point(hi, Approach::Below).unwrap(), source.eval(hi));
    worst
}

fn curve3(points: &[[f64; 3]], p: usize, knots: Vec<f64>) -> NurbsCurve<3> {
    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points.to_vec(), None).unwrap()
}

/// The chord-length cubic through `count + 1` points of `f` at even steps over `[t0, t1]`.
fn through(f: &impl CurveFn<3>, count: u32) -> NurbsCurve<3> {
    let (t0, t1) = (f.domain().min(), f.domain().max());
    let points: Vec<[f64; 3]> = (0..=count)
        .map(|i| f.eval(t0 + (t1 - t0) * f64::from(i) / f64::from(count)))
        .collect();
    let t = parameters(&points, Param::ChordLength).unwrap();
    interpolate(&points, &t, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap()
}

fn pin_sources() -> Vec<NurbsCurve<3>> {
    vec![
        through(&analytic(Involute, 0.0, 1.5), 30),
        through(&analytic(Circle, 0.0, 2.0), 30),
        through(&analytic(Parabola, -3.0, 3.0), 30),
    ]
}

/// Checks a ladder of aims on `source`: each fit within its aim, its reaches positive, its
/// bounds holding the closed-form distance, the counts of control points not falling as the
/// aim tightens, and every knot of a looser fit a knot of the tighter one, to the bit.
fn ladder<const D: usize>(
    source: &impl CurveFn<D>,
    aims: &[f64],
    start: Option<[f64; D]>,
    end: Option<[f64; D]>,
) {
    let mut counts = Vec::new();
    let mut knots: Vec<Vec<f64>> = Vec::new();
    for &within in aims {
        let f = fit(source, within, 3, start, end).unwrap();
        assert_eq!(f.ended, Ended::Within, "{within}");
        assert!(f.bound <= within, "{} past {within}", f.bound);
        assert!(f.spans.iter().all(|s| s.bound <= within));
        assert_eq!(f.start.is_some(), start.is_some());
        assert_eq!(f.end.is_some(), end.is_some());
        for h in [f.start, f.end].into_iter().flatten() {
            assert!(h.reach > 0.0 && h.turn < 1e-12, "{h:?}");
        }
        holds(source, &f, 3);
        counts.push(f.curve.points().len());
        knots.push(f.curve.knots().to_vec());
    }
    assert!(counts.windows(2).all(|w| w[0] <= w[1]), "{counts:?}");
    for w in knots.windows(2) {
        assert!(w[0].iter().all(|k| w[1].contains(k)), "{w:?}");
    }
}

/// A Bezier cubic on `[2, 5]` as a closed form, no B-spline for FT1.
struct Cubic([[f64; 3]; 4]);
impl CurveFn<3> for Cubic {
    fn domain(&self) -> Extent1d {
        Extent1d::new(2.0, 5.0).expect("a finite domain")
    }
    fn breaks(&self) -> &[f64] {
        &[]
    }
    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let u = (t - T::lift(2.0)) / T::lift(3.0);
        let v = T::lift(1.0) - u;
        let b = [
            v * v * v,
            T::lift(3.0) * u * v * v,
            T::lift(3.0) * u * u * v,
            u * u * u,
        ];
        core::array::from_fn(|i| {
            b.iter()
                .zip(&self.0)
                .fold(T::lift(0.0), |a, (&w, p)| a + w * T::lift(p[i]))
        })
    }
}

/// Pin :554. A source of one cubic span (on [2, 5]) is in the fit's own space: the first fit
/// gives it back, within a million roundings of its size, free, with its own legs as the
/// directions (their reaches the legs' lengths), and with either alone.
#[test]
fn a_source_of_one_cubic_span_is_given_back_in_one_fit() {
    let bezier = [
        [0.0, 0.0, 0.0],
        [1.0, 3.0, 0.0],
        [4.0, 3.0, 1.0],
        [5.0, 0.0, 0.0],
    ];
    let knots = vec![2.0, 2.0, 2.0, 2.0, 5.0, 5.0, 5.0, 5.0];
    let source = curve3(&bezier, 3, knots.clone());
    let rounding = 1e6 * f64::EPSILON * size(&source);
    let free = fit(&source, rounding, 3, None, None).unwrap();
    assert_eq!((free.fits, free.ended), (1, Ended::Within));
    assert!(free.bound <= rounding, "{}", free.bound);
    assert_eq!((free.start, free.end), (None, None));
    assert_eq!(free.curve.knots(), &knots[..]);
    holds(&source, &free, 3);
    let (s, e) = (sub(bezier[1], bezier[0]), sub(bezier[3], bezier[2]));
    let held = fit(&source, rounding, 3, Some(s), Some(e)).unwrap();
    assert_eq!(held.fits, 1);
    assert!(held.bound <= rounding, "{}", held.bound);
    let (hs, he) = (held.start.unwrap(), held.end.unwrap());
    assert!((hs.reach - length(s)).abs() <= rounding, "{hs:?}");
    assert!((he.reach - length(e)).abs() <= rounding, "{he:?}");
    holds(&source, &held, 3);
    let start = fit(&source, rounding, 3, Some(s), None).unwrap();
    assert_eq!((start.fits, start.end), (1, None));
    assert!(start.bound <= rounding, "{}", start.bound);
    let end = fit(&source, rounding, 3, None, Some(e)).unwrap();
    assert_eq!((end.fits, end.start), (1, None));
    assert!(end.bound <= rounding, "{}", end.bound);
    // The same span as a closed form, with no exact certificate: the branch and bound proves a
    // few 1e-7 on the one span of width 3 (its floor falls as the cube of the width), so an aim
    // of 1e-6 is met in one fit.
    let closed = fit(&Cubic(bezier), 1e-6, 3, None, None).unwrap();
    assert_eq!(
        (closed.fits, closed.ended),
        (1, Ended::Within),
        "{closed:?}"
    );
    holds(&Cubic(bezier), &closed, 3);
}

/// Pin :595. The pin's three interpolated sources, refitted for a ladder of aims, free and
/// with their own end legs as directions.
#[test]
fn pin_sources_are_refitted_within_a_ladder_of_aims() {
    for source in pin_sources() {
        let (s, e) = end_legs(&source);
        ladder(&source, &[1e-2, 1e-4, 1e-6], None, None);
        ladder(&source, &[1e-2, 1e-4, 1e-6], Some(s), Some(e));
    }
}

/// 77's test row on the closed forms themselves: the circle, the ellipse and the helix (and the
/// pin's involute and parabola), free and with their own tangents held, each bound holding the
/// closed-form distance and within its aim, the looser aim's knots among the tighter's.
#[test]
fn closed_forms_are_refitted_within_a_ladder_of_aims() {
    let aims = [1e-2, 1e-4, 1e-6];
    macro_rules! both {
        ($form:expr, $lo:expr, $hi:expr) => {{
            let src = analytic($form, $lo, $hi);
            ladder(&src, &aims, None, None);
            let (s, e) = (tangent(&src, $lo), tangent(&src, $hi));
            ladder(&src, &aims, Some(s), Some(e));
        }};
    }
    both!(Circle, 0.0, 2.0);
    both!(Ellipse, -1.0, 2.5);
    both!(Helix, 0.0, 6.0);
    // Off the involute's cusp at 0, where its tangent vanishes.
    both!(Involute, 0.5, 2.0);
    both!(Parabola, -3.0, 3.0);
}

/// A B-spline seen only through [`CurveFn`]: no `as_nurbs`, so the branch and bound certifies
/// it, cut at its knots.
struct Opaque(NurbsCurve<3>);
impl CurveFn<3> for Opaque {
    fn domain(&self) -> Extent1d {
        self.0.domain()
    }
    fn breaks(&self) -> &[f64] {
        self.0.knots()
    }
    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        self.0.point_over(t, Approach::Above)
    }
}

/// The search that works out only what each round's verdict needs gives the same fit,
/// bounds, count of fits and ending, to the bit, as the one that certifies every span every
/// round, for no more evaluations; on every kind of certificate (FT1's alone, FT1's tightened
/// for a rational source, the branch and bound alone, with and without breaks), free and held.
#[test]
fn the_verdicts_search_is_every_spans_to_the_bit() {
    fn same<const D: usize>(
        source: &impl CurveFn<D>,
        aims: &[f64],
        start: Option<[f64; D]>,
        end: Option<[f64; D]>,
        most: usize,
    ) {
        for &within in aims {
            let aim = FitAim {
                within,
                degree: 3,
                start,
                end,
            };
            let run = |work| {
                let mut budget = Budget::unlimited();
                let none = Plug::<Unplugged>::None;
                let f = search_by(
                    source,
                    &aim,
                    Cap::All(most),
                    work,
                    none,
                    &mut budget,
                    &Stop::new(),
                );
                let f = f.unwrap();
                (format!("{f:?}"), budget.used())
            };
            let ((every, every_used), (verdict, verdict_used)) =
                (run(Work::Every), run(Work::Verdict));
            assert_eq!(verdict, every, "{within}");
            assert!(
                verdict_used <= every_used,
                "{within}: {verdict_used} > {every_used}"
            );
        }
    }
    let aims = [1e-2, 1e-4, 1e-6];
    let circle = analytic(Circle, 0.0, 2.0);
    let helix = analytic(Helix, 0.0, 6.0);
    same(&circle, &aims, None, None, MAX_CONTROL_POINTS);
    same(&helix, &aims, None, None, MAX_CONTROL_POINTS);
    let ends = (tangent(&circle, 0.0), tangent(&circle, circle.hi));
    same(
        &circle,
        &aims,
        Some(ends.0),
        Some(ends.1),
        MAX_CONTROL_POINTS,
    );
    let ends = (tangent(&helix, 0.0), tangent(&helix, helix.hi));
    same(
        &helix,
        &aims,
        Some(ends.0),
        Some(ends.1),
        MAX_CONTROL_POINTS,
    );
    same(&analytic(Involute, 0.5, 2.0), &aims, None, None, 12);
    for c in pin_sources() {
        same(&c, &aims, None, None, MAX_CONTROL_POINTS);
        same(&Opaque(c), &aims[..2], None, None, MAX_CONTROL_POINTS);
    }
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let r = 10.0;
    let half = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        vec![
            [r, 0.0, 0.0],
            [r, r, 0.0],
            [0.0, r, 0.0],
            [-r, r, 0.0],
            [-r, 0.0, 0.0],
        ],
        Some(vec![1.0, h, 1.0, h, 1.0]),
    )
    .unwrap();
    same(
        &half,
        &[1e-2, 1e-4, 1e-6, 1e-8],
        None,
        None,
        MAX_CONTROL_POINTS,
    );
    // Under the floor: one fit, its every span still given.
    same(
        &analytic(Circle, 0.0, 2.0),
        &[1e-17],
        None,
        None,
        MAX_CONTROL_POINTS,
    );
}

/// The source's tangent at `t`, from its jet at the point.
fn tangent(src: &impl CurveFn<3>, t: f64) -> [f64; 3] {
    src.eval(Jet2::variable(Ivl::from(t))).map(|j| j.d1.mid())
}

/// Pin :639. One arc cut in two at 45 degrees (the join the same bits in both halves: one
/// closed form). Refitted with the arc's tangent at the join held by both, the fits' legs at
/// the join are parallel within rounding: `4 eps (size + reach) / reach` of sine per leg, and a
/// few `eps` more for the cross product and the norms (16 allowed). Refitted free, the same
/// measure is larger.
#[test]
fn two_halves_of_an_arc_refitted_with_the_shared_tangent_meet_g1() {
    let join = core::f64::consts::FRAC_PI_4;
    let first = analytic(Circle, 0.0, join);
    let second = analytic(Circle, join, 2.0 * join);
    assert_eq!(first.eval(join), second.eval(join));
    let (sin, cos) = scx_num::fmath::sin_cos(join);
    let tangent = [-sin, cos, 0.0];
    let within = 1e-4;
    let a = fit(&first, within, 3, None, Some(tangent)).unwrap();
    let b = fit(&second, within, 3, Some(tangent), None).unwrap();
    assert!(a.bound <= within && b.bound <= within, "{a:?} {b:?}");
    holds(&first, &a, 3);
    holds(&second, &b, 3);
    let (_, la) = end_legs(&a.curve);
    let (lb, _) = end_legs(&b.curve);
    let (ea, sb) = (a.end.unwrap().reach, b.start.unwrap().reach);
    assert!(ea > 0.0 && sb > 0.0, "{ea} {sb}");
    let at_join = size(&a.curve).max(size(&b.curve));
    let allowed =
        4.0 * f64::EPSILON * ((at_join + ea) / ea + (at_join + sb) / sb) + 16.0 * f64::EPSILON;
    let held = sine(la, lb);
    assert!(held <= allowed, "{held} past {allowed}");
    let a = fit(&first, within, 3, None, None).unwrap();
    let b = fit(&second, within, 3, None, None).unwrap();
    let (_, la) = end_legs(&a.curve);
    let (lb, _) = end_legs(&b.curve);
    let free = sine(la, lb);
    assert!(free > held, "{free} not above {held}");
}

fn sine(a: [f64; 3], b: [f64; 3]) -> f64 {
    let c = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    length(c) / (length(a) * length(b))
}

/// Pin :674. Too few control points allowed for the aim: the search stops at the last fit the
/// cap holds, past the aim. Four control points of a cubic make one span and a second needs
/// five, so a cap of 4 makes one fit; the involute is no cubic.
#[test]
fn the_cap_gives_the_last_fit_past_the_aim() {
    let aim = FitAim {
        within: 1e-9,
        degree: 3,
        start: None,
        end: None,
    };
    let bspline = through(&analytic(Involute, 0.0, 1.5), 30);
    let closed = analytic(Involute, 0.0, 1.5);
    let on_bspline =
        |most: usize| search(&bspline, &aim, most, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let on_closed =
        |most: usize| search(&closed, &aim, most, &mut Budget::unlimited(), &Stop::new()).unwrap();
    for one in [on_bspline(4), on_closed(4)] {
        assert_eq!((one.fits, one.ended), (1, Ended::Cap));
        assert_eq!(one.curve.points().len(), 4);
        assert!(one.bound > 1e-9, "{}", one.bound);
    }
    let few = on_bspline(9);
    assert!(few.curve.points().len() <= 9 && few.ended == Ended::Cap);
    assert!(few.bound > 1e-9, "{}", few.bound);
    holds(&bspline, &few, 3);
    let few = on_closed(9);
    assert!(few.curve.points().len() <= 9 && few.ended == Ended::Cap);
    holds(&closed, &few, 3);
}

/// Pin :689. Degree 2 with both directions starts on two spans: it is refitted, its reaches
/// positive; a cap of three control points cannot hold the first fit.
#[test]
fn a_quadratic_with_both_directions_starts_on_two_spans() {
    let source = through(&analytic(Circle, 0.0, 2.0), 30);
    let (s, e) = end_legs(&source);
    let f = fit(&source, 1e-3, 2, Some(s), Some(e)).unwrap();
    assert!(f.bound <= 1e-3, "{}", f.bound);
    assert!(f.curve.points().len() >= 4);
    assert!(f.start.unwrap().reach > 0.0 && f.end.unwrap().reach > 0.0);
    holds(&source, &f, 2);
    let aim = FitAim {
        within: 1e-3,
        degree: 2,
        start: Some(s),
        end: Some(e),
    };
    assert_eq!(
        search(&source, &aim, 3, &mut Budget::unlimited(), &Stop::new()),
        Err(FitError::TooFewControlPoints {
            count: 3,
            needed: 4
        })
    );
}

/// Pin :711. A direction of any finite length is read as its unit. The source leaves its start
/// along (1, -2, 0) and reaches its end along (2, 1, 0); the largest directions against either
/// are refused, and along them directions of that size give the fit of their units, to the bit.
#[test]
fn a_direction_of_any_finite_length_is_read_as_its_unit() {
    let source = curve3(
        &[
            [0.0, 0.0, 0.0],
            [1.0, -2.0, 0.0],
            [3.0, -3.0, 0.0],
            [5.0, -2.0, 0.0],
        ],
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
    );
    let big = f64::MAX;
    assert_eq!(
        fit(&source, 1e-3, 3, Some([big, big, 0.0]), None),
        Err(FitError::StartAgainst)
    );
    assert_eq!(
        fit(&source, 1e-3, 3, None, Some([-big, big, 0.0])),
        Err(FitError::EndAgainst)
    );
    let small = fit(
        &source,
        1e-3,
        3,
        Some([1.0, -2.0, 0.0]),
        Some([2.0, 1.0, 0.0]),
    )
    .unwrap();
    let large = fit(
        &source,
        1e-3,
        3,
        Some([0.5 * big, -big, 0.0]),
        Some([big, 0.5 * big, 0.0]),
    )
    .unwrap();
    assert_eq!(small, large);
    assert!(
        small.bound <= 1e-3 && small.ended == Ended::Within,
        "{small:?}"
    );
    for h in [small.start, small.end].into_iter().flatten() {
        assert!(h.reach > 0.0 && h.turn < 1e-12, "{h:?}");
    }
}

/// Pin's floor test: an aim under what FT1's rounding comes to for a polynomial source stops
/// after the first fit, its bound not below the floor.
#[test]
fn an_aim_below_the_floor_stops_after_one_fit() {
    for source in pin_sources() {
        let floor = crate::deviation::distance_floor(&source).unwrap();
        assert!(floor > 0.0);
        for within in [f64::MIN_POSITIVE, 1e-300, 0.5 * floor] {
            let f = fit(&source, within, 3, None, None).unwrap();
            assert_eq!((f.fits, f.ended), (1, Ended::Floor), "{within}");
            assert!(f.bound >= floor && f.bound > within);
            holds(&source, &f, 3);
        }
    }
    // A closed form: the search runs until the rounding of the evaluation is reached.
    let circle = analytic(Circle, 0.0, 2.0);
    let f = fit(&circle, f64::MIN_POSITIVE, 3, None, None).unwrap();
    assert!(
        matches!(f.ended, Ended::Floor | Ended::Cap),
        "{:?}",
        f.ended
    );
    holds(&circle, &f, 3);
}

/// A rational source: the quarter circles of a full circle of radius 10 as a rational quadratic.
/// FT1's rational bound, tightened by the branch and bound, holds the distance from the true
/// circle (whose closed form the rational curve is) and comes within each aim.
#[test]
fn a_rational_circle_is_refitted_within_its_aims() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let r = 10.0;
    let pts = [
        [r, 0.0, 0.0],
        [r, r, 0.0],
        [0.0, r, 0.0],
        [-r, r, 0.0],
        [-r, 0.0, 0.0],
    ];
    let weights = vec![1.0, h, 1.0, h, 1.0];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    let half = NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        pts.to_vec(),
        Some(weights),
    )
    .unwrap();
    assert!(half.is_rational());
    for within in [1e-2, 1e-4, 1e-6] {
        let f = fit(&half, within, 3, None, None).unwrap();
        assert_eq!(f.ended, Ended::Within, "{within}");
        holds(&half, &f, 3);
        // The truth: the rational curve's points lie on the circle of radius 10.
        for i in 0..=200 {
            let t = 2.0 * f64::from(i) / 200.0;
            let q = f.curve.point(t, Approach::Above).unwrap();
            let c = half.point(t, Approach::Above).unwrap();
            assert!((length(c) - r).abs() <= 1e-12);
            assert!(length(sub(q, c)) <= f.bound);
        }
    }
}

/// The jets of a B-spline over an interval ([`Jet2`] through `point_over`) enclose its first
/// two derivatives at points of the interval, rational or not, across a knot.
#[test]
fn jets_of_a_bspline_over_an_interval_enclose_its_derivatives() {
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let pts = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0];
    for weights in [None, Some(vec![1.0, h, 1.0, h, 1.0])] {
        let c = NurbsCurve::new(
            KnotVector::new(2, knots.clone()).unwrap(),
            pts.to_vec(),
            weights,
        )
        .unwrap();
        for (lo, hi) in [(0.1, 0.7), (0.0, 1.0), (0.5, 1.5)] {
            let j = c.point_over(Jet2::variable(Ivl::new(lo, hi)), Approach::Above);
            for i in 0..=20 {
                let t = lo + (hi - lo) * f64::from(i) / 20.0;
                for side in [Approach::Below, Approach::Above] {
                    let d = c.derivs::<3>(t, side).unwrap();
                    for (x, jx) in j.iter().enumerate() {
                        let inside = |v: f64, i: Ivl| i.lo <= v && v <= i.hi;
                        assert!(inside(d[0][x], jx.f), "{t}");
                        assert!(inside(d[1][x], jx.d1), "{t}");
                        assert!(inside(d[2][x], jx.d2), "{t}");
                    }
                }
            }
        }
    }
}

/// [`least_squares_along`] on exact data of a cubic with its own end legs' directions gives its
/// control points back, the reaches the legs' lengths; with no direction it is
/// [`least_squares`] with the end points held.
#[test]
fn least_squares_along_gives_a_cubic_back() {
    let pts = [
        [0.0, 0.0],
        [1.0, 2.0],
        [2.5, 2.5],
        [4.0, 1.0],
        [5.0, -1.0],
        [6.0, 0.0],
    ];
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let c = NurbsCurve::new(kv.clone(), pts.to_vec(), None).unwrap();
    let t: Vec<f64> = (0..=24).map(|i| f64::from(i) / 24.0).collect();
    let data: Vec<[f64; 2]> = t
        .iter()
        .map(|&u| c.point(u, Approach::Above).unwrap())
        .collect();
    let s = sub(pts[1], pts[0]);
    let e = sub(pts[5], pts[4]);
    for (start, end) in [
        (Some(s), Some(e)),
        (Some(s), None),
        (None, Some(e)),
        (None, None),
    ] {
        let d = least_squares_along(&kv, &data, &t, start, end).unwrap();
        for (a, b) in d.spline.points().iter().zip(&pts) {
            assert!(length(sub(*a, *b)) <= 1e-13, "{a:?} {b:?}");
        }
        assert_eq!(d.start_reach.is_some(), start.is_some());
        if let Some(r) = d.start_reach {
            assert!((r - length(s)).abs() <= 1e-13, "{r}");
        }
        if let Some(r) = d.end_reach {
            assert!((r - length(e)).abs() <= 1e-13, "{r}");
        }
    }
    let plain = least_squares(&kv, &data, &t, &End::Point, &End::Point).unwrap();
    let along = least_squares_along(&kv, &data, &t, None, None).unwrap();
    for (a, b) in plain.points().iter().zip(along.spline.points()) {
        assert!(length(sub(*a, *b)) <= 1e-13);
    }
    // Directions on degree 1, of no length, and too few control points for both.
    let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let two = [[0.0, 0.0], [1.0, 1.0]];
    assert_eq!(
        least_squares_along(&line, &two, &[0.0, 1.0], Some([1.0, 1.0]), None),
        Err(FitError::Directions { degree: 1 })
    );
    assert_eq!(
        least_squares_along(&kv, &data, &t, Some([0.0, 0.0]), None),
        Err(FitError::Direction)
    );
    let one = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let quad: Vec<[f64; 2]> = t.iter().map(|&u| [u, u * u]).collect();
    assert_eq!(
        least_squares_along(&one, &quad, &t, Some([1.0, 0.0]), Some([1.0, 2.0])),
        Err(FitError::TooFewControlPoints {
            count: 3,
            needed: 4
        })
    );
}

/// A source that is not finite.
struct Wild;
impl Form for Wild {
    fn at<T: Trig>(&self, t: T) -> [T; 3] {
        [t, T::lift(f64::NAN), T::lift(0.0)]
    }
}

/// Hostile aims and sources are refused with a typed cause, never a panic; the budget and the
/// stop flag end the search with their own errors.
#[test]
fn hostile_input_is_refused_never_a_panic() {
    let source = through(&analytic(Circle, 0.0, 2.0), 30);
    for within in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let r = fit(&source, within, 3, None, None);
        assert!(matches!(r, Err(FitError::Aim { .. })), "{within}: {r:?}");
    }
    for degree in [0, crate::MAX_DEGREE + 1, usize::MAX] {
        assert_eq!(
            fit(&source, 1e-3, degree, None, None),
            Err(FitError::Degree { degree })
        );
    }
    let d = [0.0, 1.0, 0.0];
    assert_eq!(
        fit(&source, 1e-3, 1, Some(d), None),
        Err(FitError::Directions { degree: 1 })
    );
    for bad in [
        [0.0; 3],
        [f64::NAN, 0.0, 0.0],
        [0.0, f64::INFINITY, 0.0],
        [0.0, 0.0, f64::NEG_INFINITY],
    ] {
        assert_eq!(
            fit(&source, 1e-3, 3, Some(bad), None),
            Err(FitError::Direction)
        );
        assert_eq!(
            fit(&source, 1e-3, 3, None, Some(bad)),
            Err(FitError::Direction)
        );
    }
    let (s, e) = end_legs(&source);
    assert_eq!(
        fit(&source, 1e-3, 3, Some(s.map(|x| -x)), None),
        Err(FitError::StartAgainst)
    );
    assert_eq!(
        fit(&source, 1e-3, 3, None, Some(e.map(|x| -x))),
        Err(FitError::EndAgainst)
    );
    // A domain of no length, or too short to sample.
    let next = f64::from_bits(1.0_f64.to_bits() + 1);
    for (lo, hi) in [(1.0, 1.0), (1.0, next)] {
        let r = fit(&analytic(Circle, lo, hi), 1e-3, 3, None, None);
        assert!(matches!(r, Err(FitError::Domain { .. })), "{r:?}");
    }
    // A source not finite.
    assert!(matches!(
        fit(&analytic(Wild, 0.0, 1.0), 1e-3, 3, None, None),
        Err(FitError::SourceNotFinite { .. })
    ));
    // The budget and the stop flag.
    let aim = FitAim {
        within: 1e-9,
        degree: 3,
        start: None,
        end: None,
    };
    let circle = analytic(Circle, 0.0, 2.0);
    let r = fit_within(&circle, &aim, &mut Budget::new(100), &Stop::new());
    assert_eq!(
        r,
        Err(FitError::Exhausted(scx_num::budget::Exhausted {
            limit: 100
        }))
    );
    let stop = Stop::new();
    stop.set();
    let r = fit_within(&circle, &aim, &mut Budget::unlimited(), &stop);
    assert!(matches!(r, Err(FitError::Stopped(_))), "{r:?}");
    // The ends of the range: any bound is within the largest aim, so one fit.
    let loose = fit(&source, f64::MAX, 3, None, None).unwrap();
    assert_eq!((loose.fits, loose.ended), (1, Ended::Within));
    for e in [
        FitError::Aim { within: 0.0 },
        FitError::Reaches,
        FitError::Direction,
    ] {
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
        assert!(!e.name().is_empty() && !e.to_string().is_empty());
    }
}

/// FT1's hull bound as a caller's certificate: the same distance the search takes for a
/// polynomial source, so the plugged search makes the same fits.
struct Hull<'a>(&'a NurbsCurve<3>);

impl SpanCertificate<3> for Hull<'_> {
    type Error = FitError;

    fn certify(
        &mut self,
        fit: &NurbsCurve<3>,
        spans: &[Extent1d],
        _: f64,
        _: &mut Budget,
        _: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        let by = crate::deviation::distance_by_span(self.0, fit)?;
        Ok(spans
            .iter()
            .map(|s| Certified {
                bound: by
                    .iter()
                    .filter(|d| d.from >= s.min() && d.to <= s.max())
                    .fold(0.0, |m: f64, d| m.max(d.bound)),
                lower: 0.0,
                method: scx_num::cert::Method::Bernstein,
                floor: false,
            })
            .collect())
    }
}

/// FT1's hull bound, but a round with a span past the aim left unproved: each span's bound
/// infinite, its hull bound standing in for what it is known to reach (as FT5's sampled
/// first look).
struct LooseHull<'a>(Hull<'a>);

impl SpanCertificate<3> for LooseHull<'_> {
    type Error = FitError;

    fn certify(
        &mut self,
        fit: &NurbsCurve<3>,
        spans: &[Extent1d],
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        let mut out = self.0.certify(fit, spans, within, budget, stop)?;
        if out.iter().any(|c| c.bound > within) {
            for c in &mut out {
                (c.lower, c.bound) = (c.bound, f64::INFINITY);
            }
        }
        Ok(out)
    }
}

/// FT1's hull bound, but a round with a span past the aim left unproved, no span known to reach
/// anything, and the hull bounds given as priorities.
struct Ranked<'a>(Hull<'a>, Option<Vec<f64>>);

impl SpanCertificate<3> for Ranked<'_> {
    type Error = FitError;

    fn certify(
        &mut self,
        fit: &NurbsCurve<3>,
        spans: &[Extent1d],
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        let mut out = self.0.certify(fit, spans, within, budget, stop)?;
        self.1 = None;
        if out.iter().any(|c| c.bound > within) {
            self.1 = Some(out.iter().map(|c| c.bound).collect());
            for c in &mut out {
                (c.lower, c.bound) = (0.0, f64::INFINITY);
            }
        }
        Ok(out)
    }

    fn priorities(&mut self) -> Option<Vec<f64>> {
        self.1.take()
    }
}

/// Row PF7719: a round turned down with priorities and no known distance is halved where the
/// priority is largest: the same fits as the proved search, the same last fit.
#[test]
fn a_round_turned_down_ranks_by_its_priorities() {
    let source = through(&analytic(Circle, 0.0, 2.0), 30);
    let aim = FitAim {
        within: 1e-5,
        degree: 3,
        start: None,
        end: None,
    };
    let stop = Stop::new();
    let own = fit_within(&source, &aim, &mut Budget::unlimited(), &stop).unwrap();
    let mut ranked = Ranked(Hull(&source), None);
    let plugged =
        fit_within_by(&source, &aim, &mut ranked, &mut Budget::unlimited(), &stop).unwrap();
    assert!(own.fits > 1);
    assert_eq!(plugged.curve, own.curve);
    assert_eq!((plugged.fits, plugged.ended), (own.fits, Ended::Within));
    assert_eq!(plugged.spans, own.spans);
}

/// A round left unproved once a span is known past the aim ranks by what each span is known
/// to reach: the same fits as the proved search, the same last fit.
#[test]
fn a_round_known_past_ranks_by_what_spans_reach() {
    let source = through(&analytic(Circle, 0.0, 2.0), 30);
    let aim = FitAim {
        within: 1e-5,
        degree: 3,
        start: None,
        end: None,
    };
    let own = fit_within(&source, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut loose = LooseHull(Hull(&source));
    let plugged = fit_within_by(
        &source,
        &aim,
        &mut loose,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(plugged.curve, own.curve);
    assert_eq!((plugged.fits, plugged.ended), (own.fits, Ended::Within));
    assert_eq!(plugged.spans, own.spans);
}

/// FT1's hull bound, but a round with a span past the aim leaves that span unproved (bound
/// infinite) with a sampled look below the aim standing in for what it reaches, ordered as
/// the hull bounds are, while the spans proved within keep a reach near their bound: as
/// FT5's pcurve gap on an edge off its face (PF1837).
struct SeenLow<'a>(Hull<'a>);

impl SpanCertificate<3> for SeenLow<'_> {
    type Error = FitError;

    fn certify(
        &mut self,
        fit: &NurbsCurve<3>,
        spans: &[Extent1d],
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        let mut out = self.0.certify(fit, spans, within, budget, stop)?;
        let most = out.iter().fold(0.0, |m: f64, c| m.max(c.bound));
        for c in &mut out {
            if c.bound > within {
                (c.lower, c.bound) = (0.25 * within * c.bound / most, f64::INFINITY);
            } else {
                c.lower = c.bound;
            }
        }
        Ok(out)
    }
}

/// A span proved within the aim is never halved while another is not proved, however far it
/// is known to reach: the search halves the unproved spans as the proved search does, and
/// makes the same fits (it used to halve a proved span to the rounding, PF1837).
#[test]
fn a_span_proved_within_is_not_halved_while_another_is_unproved() {
    let source = through(&analytic(Circle, 0.0, 2.0), 30);
    let aim = FitAim {
        within: 1e-5,
        degree: 3,
        start: None,
        end: None,
    };
    let own = fit_within(&source, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut seen = SeenLow(Hull(&source));
    let plugged = fit_within_by(
        &source,
        &aim,
        &mut seen,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!((plugged.fits, plugged.ended), (own.fits, Ended::Within));
    assert_eq!(plugged.curve, own.curve);
    assert_eq!(plugged.spans, own.spans);
}

/// A certificate that answers `count` bounds of `bound`, each a floor or not.
struct Fixed {
    count: Option<usize>,
    bound: f64,
    floor: bool,
}

impl SpanCertificate<3> for Fixed {
    type Error = FitError;

    fn certify(
        &mut self,
        _: &NurbsCurve<3>,
        spans: &[Extent1d],
        _: f64,
        _: &mut Budget,
        _: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        let c = Certified {
            bound: self.bound,
            lower: 0.0,
            method: scx_num::cert::Method::Interval,
            floor: self.floor,
        };
        Ok(vec![c; self.count.unwrap_or(spans.len())])
    }
}

/// FT5's plug: a caller's certificate in place of the source's distance. FT1's own bound,
/// plugged, gives the same fits as the search's; a floor ends the search at once; a wrong
/// count of bounds or a negative one is refused as a defect.
#[test]
fn a_plugged_certificate_drives_the_same_search() {
    let source = through(&analytic(Circle, 0.0, 2.0), 30);
    let aim = FitAim {
        within: 1e-5,
        degree: 3,
        start: None,
        end: None,
    };
    let own = fit_within(&source, &aim, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let mut hull = Hull(&source);
    let plugged = fit_within_by(
        &source,
        &aim,
        &mut hull,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(plugged.curve, own.curve);
    assert_eq!((plugged.fits, plugged.ended), (own.fits, Ended::Within));
    assert_eq!(plugged.spans, own.spans);
    let fit_by =
        |c: &mut Fixed| fit_within_by(&source, &aim, c, &mut Budget::unlimited(), &Stop::new());
    let floored = fit_by(&mut Fixed {
        count: None,
        bound: 1.0,
        floor: true,
    })
    .unwrap();
    assert_eq!((floored.fits, floored.ended), (1, Ended::Floor));
    for (count, bound) in [(Some(0), 0.0), (None, -1.0), (None, f64::NAN)] {
        let e = fit_by(&mut Fixed {
            count,
            bound,
            floor: false,
        })
        .unwrap_err();
        assert!(matches!(e, FitError::Defect { .. }), "{e:?}");
    }
}

/// A source that counts how often it is asked: its own evaluations, in any scalar.
struct Counted<F> {
    inner: Analytic<F>,
    asked: std::sync::atomic::AtomicUsize,
}

impl<F: Form> CurveFn<3> for Counted<F> {
    fn domain(&self) -> Extent1d {
        self.inner.domain()
    }
    fn breaks(&self) -> &[f64] {
        &[]
    }
    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        self.asked
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        self.inner.eval(t)
    }
}

/// A memo hit is the enclosure a recompute gives, bit for bit, and a hit does not ask the
/// source again: points and jets over a piece, repeated and in another order.
#[test]
fn a_memo_hit_equals_a_recompute() {
    let src = Counted {
        inner: Analytic {
            lo: 0.0,
            hi: 3.0,
            f: Involute,
        },
        asked: std::sync::atomic::AtomicUsize::new(0),
    };
    let asked = || src.asked.load(std::sync::atomic::Ordering::Relaxed);
    let bits = |j: &[Jet2; 3]| format!("{j:?}");
    let ibits = |v: &[Ivl; 3]| v.map(|x| (x.lo.to_bits(), x.hi.to_bits()));
    let pieces = [(0.0, 1.5), (0.25, 0.5), (1.5, 3.0), (0.0, 1.5), (0.25, 0.5)];
    let points = [0.0, 0.7, 1.5, 0.7, 3.0, 0.0];
    let mut memo = Memo::new();
    let mut hot = Source {
        curve: &src,
        homogeneous: None,
        memo: &mut memo,
    };
    for (a, b) in pieces {
        // A recompute: a source with a memo of its own, never filled before.
        let mut fresh_memo = Memo::new();
        let mut fresh = Source {
            curve: &src,
            homogeneous: None,
            memo: &mut fresh_memo,
        };
        assert_eq!(bits(&hot.over(a, b)), bits(&fresh.over(a, b)), "[{a}, {b}]");
    }
    for t in points {
        let mut fresh_memo = Memo::new();
        let mut fresh = Source {
            curve: &src,
            homogeneous: None,
            memo: &mut fresh_memo,
        };
        assert_eq!(ibits(&hot.at(t)), ibits(&fresh.at(t)), "t = {t}");
    }
    // A repeat asks the source nothing.
    let before = asked();
    for (a, b) in pieces {
        hot.over(a, b);
    }
    for t in points {
        hot.at(t);
    }
    assert_eq!(asked(), before, "a hit asks the source again");
    // A neighbouring parameter is its own key, not the same entry.
    assert_ne!(ibits(&hot.at(0.7)), ibits(&hot.at(0.7000000000000001)));
}

/// Row PF2480 (research 99, fast mode): [`fit_within_under`] under [`Proofs::Prove`] is
/// [`fit_within`], to the bit and for the same evaluations, and says nothing was deferred.
#[test]
fn a_fit_under_prove_is_the_certified_search_to_the_bit() {
    use scx_num::cert::Proofs;
    let run = |src: &dyn Fn(&mut Budget) -> (Fitted<3>, Fitted<3>)| {
        let mut budget = Budget::unlimited();
        let (a, b) = src(&mut budget);
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        assert_eq!(a.deferred, None);
    };
    for within in [1e-2, 1e-4, 1e-6] {
        let aim = FitAim {
            within,
            degree: 3,
            start: None,
            end: None,
        };
        let circle = analytic(Circle, 0.0, 2.0);
        let opaque = Opaque(pin_sources().remove(0));
        run(&|b| {
            let a = fit_within(&circle, &aim, b, &Stop::new()).unwrap();
            let u = fit_within_under(&circle, &aim, Proofs::Prove, b, &Stop::new()).unwrap();
            (a, u)
        });
        run(&|b| {
            let a = fit_within(&opaque, &aim, b, &Stop::new()).unwrap();
            let u = fit_within_under(&opaque, &aim, Proofs::Prove, b, &Stop::new()).unwrap();
            (a, u)
        });
    }
}

/// Row PF2480: under [`Proofs::Defer`] the same search halves by each span's sampled estimate
/// and ends within the aim, marked deferred (`Basis::Deferred` owing `FitWithin`). Judged
/// against the closed form: the fit is within the aim of the source at 64 points of every span
/// (the estimate is no bound, but on these smooth sources twice what is seen covers the
/// distance). Twice what is seen is above a tight certificate, so a deferred fit can take
/// more spans than the certified one (up to twice on the helix at 1e-6), each round for less
/// work. A polynomial B-spline source keeps FT1's certificate: the certified search.
#[test]
fn a_deferred_fit_is_marked_and_within_its_aim_of_the_closed_form() {
    use scx_num::cert::{Basis, Owed, Proofs};
    fn check<const D: usize>(source: &impl CurveFn<D>, within: f64, held: bool, what: &str) {
        let (start, end) = if held {
            let t = |at: f64| {
                let j = source.eval(Jet2::variable(Ivl::from(at)));
                j.map(|c| c.d1.mid())
            };
            let d = source.domain();
            (Some(t(d.min())), Some(t(d.max())))
        } else {
            (None, None)
        };
        let aim = FitAim {
            within,
            degree: 3,
            start,
            end,
        };
        let (mut proved_used, mut deferred_used) = (Budget::unlimited(), Budget::unlimited());
        let proved = fit_within(source, &aim, &mut proved_used, &Stop::new()).unwrap();
        let fast = fit_within_under(
            source,
            &aim,
            Proofs::Defer,
            &mut deferred_used,
            &Stop::new(),
        )
        .unwrap();
        let at = format!("{what} at {within}, held {held}");
        assert_eq!(fast.ended, Ended::Within, "{at}");
        if source.as_nurbs().is_some_and(|c| !c.is_rational()) {
            // FT1's hull is kept: the certified search, to the bit
            assert_eq!(format!("{fast:?}"), format!("{proved:?}"), "{at}");
            assert_eq!(deferred_used.used(), proved_used.used(), "{at}");
            return;
        }
        assert_eq!(
            fast.deferred,
            Some(Basis::Deferred {
                owed: Owed::FitWithin
            }),
            "{at}"
        );
        assert!(fast.bound <= within, "{at}: estimate {}", fast.bound);
        let c = &fast.curve;
        for s in &fast.spans {
            let (a, b) = (s.span.min(), s.span.max());
            for i in 0..=64 {
                let t = a + (b - a) * f64::from(i) / 64.0;
                let gap = length(sub(source.eval(t), c.point(t, Approach::Above).unwrap()));
                assert!(gap <= within, "{at}: {gap} at {t}");
            }
        }
        let (lo, hi) = (source.domain().min(), source.domain().max());
        assert_eq!(
            c.point(lo, Approach::Above).unwrap(),
            source.eval(lo),
            "{at}"
        );
        assert_eq!(
            c.point(hi, Approach::Below).unwrap(),
            source.eval(hi),
            "{at}"
        );
    }
    for within in [1e-2, 1e-4, 1e-6] {
        for held in [false, true] {
            check(&analytic(Circle, 0.0, 2.0), within, held, "circle");
            check(&analytic(Ellipse, -1.0, 2.5), within, held, "ellipse");
            check(&analytic(Helix, 0.0, 6.0), within, held, "helix");
            check(&analytic(Involute, 0.5, 2.0), within, held, "involute");
            check(&analytic(Parabola, -3.0, 3.0), within, held, "parabola");
            for (i, s) in pin_sources().into_iter().enumerate() {
                check(
                    &Opaque(s.clone()),
                    within,
                    held,
                    &format!("opaque pin source {i}"),
                );
                check(&s, within, held, &format!("pin source {i}"));
            }
        }
    }
}

/// Row PF2480: under [`Proofs::Defer`] an aim under the source's rounding (half its widest
/// enclosure at an end) stops after one fit, [`Ended::Floor`], as the certified search does:
/// the floor is the source's, the same in both.
#[test]
fn a_deferred_fit_below_the_floor_stops_after_one_fit() {
    use scx_num::cert::Proofs;
    for source in pin_sources() {
        let source = Opaque(source);
        let aim = FitAim {
            within: f64::MIN_POSITIVE,
            degree: 3,
            start: None,
            end: None,
        };
        for proofs in [Proofs::Prove, Proofs::Defer] {
            let f = fit_within_under(
                &source,
                &aim,
                proofs,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            assert_eq!((f.fits, f.ended), (1, Ended::Floor), "{proofs:?}");
        }
    }
}

/// Row PF3300: until a site samples (PF3301), [`Proofs::Sample`] defers as [`Proofs::Defer`]
/// does, to the bit and for the same work; and a set stop refuses `Stopped` under every mode
/// (proof-later-review-1 R9), never a partial or unproved fit.
#[test]
fn a_fit_under_sample_is_the_deferred_fit_and_a_stop_stops_every_mode() {
    use scx_num::cert::Proofs;
    fn run(src: &impl CurveFn<3>, aim: &FitAim<3>, proofs: Proofs) -> (String, u64) {
        let mut b = Budget::unlimited();
        let f = fit_within_under(src, aim, proofs, &mut b, &Stop::new()).unwrap();
        (format!("{f:?}"), b.used())
    }
    let aim = FitAim {
        within: 1e-6,
        degree: 3,
        start: None,
        end: None,
    };
    let circle = analytic(Circle, 0.0, 2.0);
    let opaque = Opaque(pin_sources().remove(0));
    assert_eq!(
        run(&circle, &aim, Proofs::Sample),
        run(&circle, &aim, Proofs::Defer)
    );
    assert_eq!(
        run(&opaque, &aim, Proofs::Sample),
        run(&opaque, &aim, Proofs::Defer)
    );
    let stop = Stop::new();
    stop.set();
    for proofs in [Proofs::Prove, Proofs::Defer, Proofs::Sample] {
        let r = fit_within_under(&circle, &aim, proofs, &mut Budget::unlimited(), &stop);
        assert!(matches!(r, Err(FitError::Stopped(_))), "{proofs:?}: {r:?}");
    }
}

/// A source that keeps every parameter it is sampled at (`f64` only).
struct Taken<'a, S> {
    source: &'a S,
    at: std::sync::Mutex<Vec<u64>>,
}

impl<S: CurveFn<3>> CurveFn<3> for Taken<'_, S> {
    fn domain(&self) -> Extent1d {
        self.source.domain()
    }
    fn breaks(&self) -> &[f64] {
        self.source.breaks()
    }
    fn eval<T: Trig>(&self, t: T) -> [T; 3] {
        let (a, _) = t.ends();
        if core::any::type_name::<T>() == "f64" {
            self.at.lock().expect("not poisoned").push(a.to_bits());
        }
        self.source.eval(t)
    }
}

/// A search over many rounds samples each parameter once: a halving leaves every other
/// span's samples where they were, and those are kept from the round before.
#[test]
fn each_sample_is_taken_once_across_rounds() {
    let helix = analytic(Helix, 0.0, 6.0);
    let counted = Taken {
        source: &helix,
        at: std::sync::Mutex::new(Vec::new()),
    };
    let aim = FitAim {
        within: 1e-6,
        degree: 3,
        start: None,
        end: None,
    };
    let mut budget = Budget::unlimited();
    let none = Plug::<Unplugged>::None;
    let f = search_by(
        &counted,
        &aim,
        Cap::All(MAX_CONTROL_POINTS),
        Work::Verdict,
        none,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(f.fits > 4, "{}", f.fits);
    let mut at = counted.at.into_inner().expect("not poisoned");
    let taken = at.len();
    at.sort_unstable();
    at.dedup();
    assert_eq!(taken, at.len());
}

/// Row `PF6493`: a curve that touches the side `y = 0` it keeps above, `(t, (1 - cos t)
/// (1 + c t))`, fitted free and held there ([`CurveFn::keeps_to`]).
struct Touching {
    c: f64,
    kept: bool,
}
impl CurveFn<2> for Touching {
    fn domain(&self) -> Extent1d {
        Extent1d::new(0.0, 2.0).unwrap()
    }
    fn breaks(&self) -> &[f64] {
        &[]
    }
    fn eval<T: Trig>(&self, t: T) -> [T; 2] {
        let (_, c) = t.sin_cos();
        [t, (k::<T>(1.0) - c) * (k::<T>(1.0) + k::<T>(self.c) * t)]
    }
    fn keeps_to(&self) -> [Option<Extent1d>; 2] {
        [None, self.kept.then(|| Extent1d::new(0.0, 10.0).unwrap())]
    }
}

/// Row `PF6493`: the fit's own error puts a pole past a side the curve touches; held, every
/// pole is in the range the curve keeps to and the fit is still proved within its aim.
#[test]
fn a_fit_keeps_to_the_range_its_curve_keeps_to() {
    let mut past = 0;
    for c in [-0.4, 0.0, 0.7, 3.0] {
        for within in [1e-2, 1e-4, 1e-6] {
            let below = |kept: bool| {
                let fitted = fit(&Touching { c, kept }, within, 3, None, None).unwrap();
                assert_eq!(fitted.ended, Ended::Within, "{c} {within} {kept}");
                assert!(fitted.bound <= within, "{c} {within} {kept}");
                fitted.curve.points().iter().filter(|p| p[1] < 0.0).count()
            };
            past += below(false);
            assert_eq!(below(true), 0, "{c} {within}");
        }
    }
    assert!(past > 0, "no free fit ran past the side");
}

/// Row `PF6493`: a line whose weight falls by `2^64` over it, evenly in the exponent.
struct Fading;
impl CurveFn<2> for Fading {
    fn domain(&self) -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
    }
    fn breaks(&self) -> &[f64] {
        &[]
    }
    fn eval<T: Trig>(&self, t: T) -> [T; 2] {
        [t, k::<T>(0.0)]
    }
    fn weight(&self, t: f64) -> Option<f64> {
        Some(scx_num::fmath::exp2(-64.0 * t))
    }
}

/// Row `PF6493`: starting spans are halved until the weight changes by no more than 16 over
/// each: sixteen even spans for `2^64`, fifteen halvings, each one unit of the budget.
#[test]
fn the_halvings_by_weight_are_paid_for() {
    let cut = |limit| {
        let mut budget = Budget::new(limit);
        weighed(&Fading, &[0.0, 1.0], 100, &mut budget, &Stop::new()).map(|b| (b, budget.used()))
    };
    let (breaks, used) = cut(15).unwrap();
    let even: Vec<f64> = (0..=16).map(|i| f64::from(i) / 16.0).collect();
    assert_eq!((breaks, used), (even, 15));
    let limit = 14;
    assert_eq!(
        cut(limit).unwrap_err(),
        FitError::Exhausted(scx_num::budget::Exhausted { limit })
    );
}

/// A curve that says its knots are joints ([`CurveFn::joints`]).
struct Jointed {
    curve: NurbsCurve<2>,
    joints: Vec<Joint>,
}

impl CurveFn<2> for Jointed {
    fn domain(&self) -> Extent1d {
        self.curve.domain()
    }

    fn breaks(&self) -> &[f64] {
        self.curve.breaks()
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 2] {
        CurveFn::eval(&self.curve, t)
    }

    fn joints(&self) -> &[Joint] {
        &self.joints
    }
}

/// The certificate of a fit of [`Jointed`]: the largest distance at 17 parameters of a span.
struct Seen17<'a>(&'a NurbsCurve<2>);

impl SpanCertificate<2> for Seen17<'_> {
    type Error = FitError;

    fn certify(
        &mut self,
        fit: &NurbsCurve<2>,
        spans: &[Extent1d],
        _within: f64,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        let seen = |s: &Extent1d| {
            (0..17).fold(0.0, |most: f64, i| {
                let t = s.min() + (s.max() - s.min()) * f64::from(i) / 16.0;
                let [p, q] = [fit, self.0].map(|c| CurveFn::eval(c, t));
                most.max((p[0] - q[0]).abs().max((p[1] - q[1]).abs()))
            })
        };
        let of = |d: f64| Certified {
            bound: d,
            lower: d,
            method: scx_num::cert::Method::Interval,
            floor: false,
        };
        Ok(spans.iter().map(|s| of(seen(s))).collect())
    }
}

/// Row PF8096: a fit that ends within 64 rounds is bit for bit the one of a source with no
/// joints; one that needs more knots than that is cut at the joints from there on, and takes few
/// more rounds where halving alone takes one a cut. Joints a rounding below where halvings cut
/// leave no room for samples beside them: with those alone the long fit is met all the same.
#[test]
fn a_fit_of_up_to_64_rounds_is_the_same_with_joints_and_without() {
    let mut rng = scx_base::hash::Rng::new(8_096);
    let mut share = move || rng.next_f64();
    for (spans, long) in [(1, false), (4, false), (9, false), (400, true)] {
        // Gaps within a factor 4 of each other.
        let mut inner = vec![0.0];
        let mut total = 0.0;
        for _ in 0..spans {
            total += 1.0 + 3.0 * share();
            inner.push(total);
        }
        for t in &mut inner {
            *t /= total;
        }
        let mut knots = vec![0.0; 3];
        knots.extend(&inner);
        knots.extend([1.0; 3]);
        let points = (0..spans + 3)
            .map(|i| [i as f64 / (spans + 2) as f64, 1e-3 * share()])
            .collect();
        let curve = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        let joints: Vec<Joint> = inner[1..spans]
            .iter()
            .map(|&at| Joint { at, times: 1 })
            .collect();
        let aim = FitAim {
            within: 5e-5,
            degree: 3,
            start: None,
            end: None,
        };
        let fit = |joints: &[Joint]| {
            let source = Jointed {
                curve: curve.clone(),
                joints: joints.to_vec(),
            };
            let (mut seen, mut budget) = (Seen17(&curve), Budget::unlimited());
            fit_within_by(&source, &aim, &mut seen, &mut budget, &Stop::new()).unwrap()
        };
        let (own, plain) = (fit(&joints), fit(&[]));
        assert_eq!(own.ended, Ended::Within, "{spans}");
        assert!(own.bound <= aim.within, "{spans}: {}", own.bound);
        if long {
            assert!(own.fits > 64 && own.fits <= 64 + 40, "{} rounds", own.fits);
            assert!(plain.fits > 2 * own.fits, "{} rounds", plain.fits);
            let beside: Vec<Joint> = (1..64)
                .map(|i| (f64::from(i) / 64.0).next_down())
                .map(|at| Joint { at, times: 1 })
                .collect();
            let halved = fit(&beside);
            assert_eq!(halved.ended, Ended::Within);
            assert!(halved.bound <= aim.within, "{}", halved.bound);
        } else {
            assert!(own.fits <= 64, "{spans}: {} rounds", own.fits);
            assert_eq!(own.fits, plain.fits, "{spans}");
            assert_eq!(own.bound.to_bits(), plain.bound.to_bits(), "{spans}");
            let bits = |c: &NurbsCurve<2>| -> Vec<u64> {
                let points = c.points().iter().flatten();
                points.chain(c.knots()).map(|x| x.to_bits()).collect()
            };
            assert_eq!(bits(&own.curve), bits(&plain.curve), "{spans}");
        }
    }
}

/// The certificate that keeps a search at work for 64 fits, each time failing the widest span (the
/// first of equals), so that the 64th has 64 even spans; then fails the one span that holds `at`,
/// and then none.
struct Failing {
    fits: usize,
    at: f64,
}

impl SpanCertificate<2> for Failing {
    type Error = FitError;

    fn certify(
        &mut self,
        _fit: &NurbsCurve<2>,
        spans: &[Extent1d],
        _within: f64,
        _budget: &mut Budget,
        _stop: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        self.fits += 1;
        let width = |s: &Extent1d| s.max() - s.min();
        let failed = match self.fits {
            ..64 => (1..spans.len()).fold(0, |w, j| {
                if width(&spans[j]) > width(&spans[w]) {
                    j
                } else {
                    w
                }
            }),
            64 => spans
                .iter()
                .position(|s| s.min() < self.at && self.at < s.max())
                .unwrap(),
            _ => spans.len(),
        };
        let of = |j: usize| Certified {
            bound: if j == failed { 1.0 } else { 0.0 },
            lower: if j == failed { 1.0 } else { 0.0 },
            method: scx_num::cert::Method::Interval,
            floor: false,
        };
        Ok((0..spans.len()).map(of).collect())
    }
}

/// Row PF8096: a search's cap leaves out only the knots its fit has at joints, each as many times
/// as it is there. After 64 fits a cubic has 67 control points: a failing span with no joint is
/// not halved past a cap of 67 however many joints the source names elsewhere, one with a double
/// knot is cut at it, and a cap that counts every point ends there either way.
#[test]
fn only_the_joints_a_fit_has_are_left_out_of_its_cap() {
    let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let curve = NurbsCurve::new(line, vec![[0.0, 0.0], [1.0, 0.0]], None).unwrap();
    let aim = FitAim {
        within: 0.5,
        degree: 3,
        start: None,
        end: None,
    };
    let third = 1.0 / 3.0;
    let run = |joints: &[Joint], at: f64, cap: Cap| {
        let source = Jointed {
            curve: curve.clone(),
            joints: joints.to_vec(),
        };
        let mut failing = Failing { fits: 0, at };
        let plug = Plug::Caller(&mut failing);
        let mut budget = Budget::unlimited();
        search_by(
            &source,
            &aim,
            cap,
            Work::Verdict,
            plug,
            &mut budget,
            &Stop::new(),
        )
    };
    let ended = |joints: &[Joint], at: f64, cap: Cap| {
        let fit = run(joints, at, cap).unwrap();
        let double = fit.curve.knots().iter().filter(|&&k| k == third).count();
        (fit.ended, fit.fits, fit.curve.points().len(), double)
    };
    let one = [Joint {
        at: third,
        times: 2,
    }];
    // Joints in every span but the first, which fails.
    let many: Vec<Joint> = (1..64)
        .flat_map(|i| [0.3, 0.6].map(|x| (f64::from(i) + x) / 64.0))
        .map(|at| Joint { at, times: 2 })
        .collect();
    let (besides, all) = (Cap::BesidesJoints, Cap::All);
    for joints in [&one[..], &many] {
        let first = 0.5 / 64.0;
        assert_eq!(ended(joints, first, besides(67)), (Ended::Cap, 64, 67, 0));
        assert_eq!(
            ended(joints, first, besides(68)),
            (Ended::Within, 65, 68, 0)
        );
        assert_eq!(ended(joints, first, all(67)), (Ended::Cap, 64, 67, 0));
    }
    assert_eq!(ended(&one, third, besides(67)), (Ended::Within, 65, 69, 2));
    for (most, want) in [
        (67, (Ended::Cap, 64, 67, 0)),
        (68, (Ended::Cap, 64, 67, 0)),
        (69, (Ended::Within, 65, 69, 2)),
    ] {
        assert_eq!(ended(&one, third, all(most)), want, "{most}");
        let source = Jointed {
            curve: curve.clone(),
            joints: one.to_vec(),
        };
        let mut failing = Failing { fits: 0, at: third };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let fit =
            fit_within_most_by(&source, &aim, most, &mut failing, &mut budget, &stop).unwrap();
        assert_eq!((fit.ended, fit.curve.points().len()), (want.0, want.2));
    }
    // A joint a fit cannot be cut at is refused before a knot is made of it.
    let at = |at: f64, times: usize| Joint { at, times };
    for (joints, index) in [
        (vec![at(third, 0)], 0),
        (vec![at(0.2, 1), at(third, 3)], 1),
        (vec![at(third, usize::MAX)], 0),
        (vec![at(third, 1), at(third, 1)], 1),
        (vec![at(0.5, 1), at(third, 1)], 1),
        (vec![at(f64::NAN, 1)], 0),
    ] {
        let refused = run(&joints, third, besides(4_096)).unwrap_err();
        assert_eq!(refused, FitError::Joint { index });
    }
}
