// Written for solidcorex. Apache-2.0.
//! Truth oracles for the extents, the scaled zero and the periodic extent, run on edge and
//! seeded inputs without the pin (research 83, TV13; 02 §8.5).
//!
//! Each oracle is a short formula over the inputs, written here without scx: the extremes
//! of the operands that are not NaN ([`most`], [`least`]), the hull of a set of values, a
//! bound moved out by a distance, the image of an interval under a scale, and
//! `EFF_ZERO (1 + m)` for the scaled zero. Nothing is read from the pin's output. The
//! oracles are total: each is checked on every input drawn, not only where an older kernel
//! disagreed.
//!
//! Inputs are a fixed list of edge values (zero, tiny, the zone and `EFF_ZERO` thresholds
//! and an ulp either side, `±BIG_DOUBLE`, huge, infinities, NaN) plus seeded draws, so
//! every run sees the same cases.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::type_complexity
)]

use scx_base::hash::Rng;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent1d::{Extent1d, Hull1d};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::math::{BIG_DOUBLE, EFF_ZERO};
use scx_num::periodic_extent1d::PeriodicExtent1d;
use scx_num::tol::{ScaledZero, scaled_zero};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};

type I = [f64; 2];

/// The values every operand is drawn from.
fn pool(rng: &mut Rng) -> Vec<f64> {
    let mut v = vec![
        0.0,
        -0.0,
        f64::from_bits(1),
        -f64::from_bits(1),
        f64::MIN_POSITIVE,
        1.0e-300,
        1.0e-13,
        1.0e-12,
        -1.0e-12,
        1.0e-6,
        0.5,
        1.0,
        -1.0,
        2.0,
        3.0,
        -2.5,
        core::f64::consts::PI,
        10.0,
        1000.0,
        1234567.0,
        -1234567.0,
        BIG_DOUBLE,
        -BIG_DOUBLE,
        1.0e300,
        -1.0e300,
        f64::MAX,
        f64::MIN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        EFF_ZERO,
        EFF_ZERO * 11.0,
        ZONE_DEFAULT,
        -ZONE_DEFAULT,
    ];
    for t in [EFF_ZERO, ZONE_DEFAULT, BIG_DOUBLE] {
        v.extend([t.next_down(), t.next_up(), -t.next_down(), -t.next_up()]);
    }
    for _ in 0..8 {
        v.push(rng.next_signed_unit() * 10.0);
    }
    v
}

const CASES: usize = 6000;

/// `n` operands drawn from the pool, the whole pool crossed with itself first when `n` is 2.
fn draws<const N: usize>(seed: u64) -> Vec<[f64; N]> {
    let mut rng = Rng::new(seed);
    let p = pool(&mut rng);
    let mut out = Vec::new();
    if N == 2 {
        for &a in &p {
            for &b in &p {
                let mut x = [0.0; N];
                x[0] = a;
                x[1] = b;
                out.push(x);
            }
        }
    }
    for _ in 0..CASES {
        out.push(core::array::from_fn(|_| {
            p[(rng.next_u64() % p.len() as u64) as usize]
        }));
    }
    out
}

fn pick<T: Copy>(rng: &mut Rng, v: &[T]) -> T {
    v[(rng.next_u64() % v.len() as u64) as usize]
}

/// Equal values, or both NaN; `-0` and `0` are equal.
fn same(a: f64, b: f64) -> bool {
    a == b || (a.is_nan() && b.is_nan())
}

fn same_all(a: &Option<Vec<f64>>, b: &Option<Vec<f64>>) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(a), Some(b)) => a.len() == b.len() && a.iter().zip(b).all(|(x, y)| same(*x, *y)),
        _ => false,
    }
}

fn check<A: core::fmt::Debug>(
    what: &str,
    input: &A,
    got: Option<Vec<f64>>,
    want: Option<Vec<f64>>,
) {
    assert!(
        same_all(&got, &want),
        "{what} {input:?}: scx {got:?}, truth {want:?}"
    );
}

// --- the oracles

/// The largest operand that is not NaN; NaN when all are.
fn most(v: &[f64]) -> f64 {
    v.iter()
        .copied()
        .filter(|x| !x.is_nan())
        .fold(f64::NAN, |m, x| if m.is_nan() || x > m { x } else { m })
}

/// The smallest operand that is not NaN; NaN when all are.
fn least(v: &[f64]) -> f64 {
    v.iter()
        .copied()
        .filter(|x| !x.is_nan())
        .fold(f64::NAN, |m, x| if m.is_nan() || x < m { x } else { m })
}

/// The interval when both its ends are finite.
fn finite(e: I) -> Option<I> {
    (e[0].is_finite() && e[1].is_finite()).then_some(e)
}

fn finite_n<const N: usize>(e: [I; N]) -> Option<[I; N]> {
    e.iter().all(|x| finite(*x).is_some()).then_some(e)
}

/// The smallest interval holding the values that are not NaN; `None` when none is, or an
/// end is infinite.
fn hull(v: &[f64]) -> Option<I> {
    finite([least(v), most(v)])
}

/// The interval `a` when it is finite and not inverted.
fn ivl(a: I) -> Option<I> {
    (a[0].is_finite() && a[1].is_finite() && a[0] <= a[1]).then_some(a)
}

/// The box with corners `a[..N]` and `a[N..]`, one interval per axis.
fn axes<const N: usize, const M: usize>(a: [f64; M]) -> Option<[I; N]> {
    let mut e = [[0.0; 2]; N];
    for (i, x) in e.iter_mut().enumerate() {
        *x = ivl([a[i], a[i + N]])?;
    }
    Some(e)
}

fn moved_out(e: I, d: f64) -> I {
    [e[0] - d, e[1] + d]
}

/// Grown by `d`; a `d` that is not above zero moves nothing.
fn expanded(e: I, d: f64) -> I {
    if d > 0.0 { moved_out(e, d) } else { e }
}

/// Grown by `f` of its length; an `f` that is not above zero moves nothing.
fn expanded_relative(e: I, f: f64) -> I {
    if f > 0.0 {
        moved_out(e, (e[1] - e[0]) * f)
    } else {
        e
    }
}

/// The image under `x -> s x`, ordered.
fn scaled(e: I, s: f64) -> I {
    let (a, b) = (e[0] * s, e[1] * s);
    if a > b { [b, a] } else { [a, b] }
}

fn hull_value(e: I, v: f64) -> Option<I> {
    finite([least(&[e[0], v]), most(&[e[1], v])])
}

fn hull_point<const N: usize>(e: [I; N], p: [f64; N]) -> Option<[I; N]> {
    let mut r = [[0.0; 2]; N];
    for (i, x) in r.iter_mut().enumerate() {
        *x = hull_value(e[i], p[i])?;
    }
    Some(r)
}

fn hull_two<const N: usize>(a: [f64; N], b: [f64; N]) -> Option<[I; N]> {
    let mut r = [[0.0; 2]; N];
    for (i, x) in r.iter_mut().enumerate() {
        *x = hull(&[a[i], b[i]])?;
    }
    Some(r)
}

// --- scx's results, flattened to one interval after another

fn f1(e: Option<Extent1d>) -> Option<Vec<f64>> {
    e.map(|e| vec![e.min(), e.max()])
}

fn f2(e: Option<Extent2d>) -> Option<Vec<f64>> {
    e.map(|e| {
        let (x, y) = (e.x_interval(), e.y_interval());
        vec![x.min(), x.max(), y.min(), y.max()]
    })
}

fn f3(e: Option<Extent3d>) -> Option<Vec<f64>> {
    e.map(|e| {
        let (x, y, z) = (e.x_interval(), e.y_interval(), e.z_interval());
        vec![x.min(), x.max(), y.min(), y.max(), z.min(), z.max()]
    })
}

fn t1(e: Option<I>) -> Option<Vec<f64>> {
    e.map(|e| e.to_vec())
}

fn tn<const N: usize>(e: Option<[I; N]>) -> Option<Vec<f64>> {
    e.map(|e| e.iter().flatten().copied().collect())
}

fn p2(a: [f64; 2]) -> Point2 {
    Point2::new(a[0], a[1])
}

fn p3(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

/// The box of `a` as scx builds it from its two corners.
fn x2(a: [f64; 4]) -> Option<Extent2d> {
    Extent2d::from_corners(p2([a[0], a[1]]), p2([a[2], a[3]]))
}

fn x3(a: [f64; 6]) -> Option<Extent3d> {
    Extent3d::from_corners(p3([a[0], a[1], a[2]]), p3([a[3], a[4], a[5]]))
}

/// A seeded list of `n`-operand cases drawn from one pool.
fn cases<const N: usize>(seed: u64) -> Vec<[f64; N]> {
    let mut rng = Rng::new(seed);
    let p = pool(&mut rng);
    (0..CASES)
        .map(|_| core::array::from_fn(|_| pick(&mut rng, &p)))
        .collect()
}

// --- math: the extremes of two to four numbers

/// `f64::max` and `f64::min` skip a NaN operand, as every extent and tolerance routine of
/// the kernel relies on; the oracle skips NaN explicitly and is NaN only when all are.
#[test]
fn extremes_skip_nan() {
    for [a, b] in draws::<2>(1) {
        assert!(same(a.max(b), most(&[a, b])), "max {a} {b}");
        assert!(same(a.min(b), least(&[a, b])), "min {a} {b}");
    }
    for [a, b, c] in draws::<3>(2) {
        assert!(same(a.max(b).max(c), most(&[a, b, c])), "max {a} {b} {c}");
        assert!(same(a.min(b).min(c), least(&[a, b, c])), "min {a} {b} {c}");
    }
    for [a, b, c, d] in draws::<4>(3) {
        assert!(
            same(a.max(b).max(c.max(d)), most(&[a, b, c, d])),
            "max {a} {b} {c} {d}"
        );
        assert!(
            same(a.min(b).min(c.min(d)), least(&[a, b, c, d])),
            "min {a} {b} {c} {d}"
        );
    }
}

// --- tol: the scaled zero `EFF_ZERO (1 + m)`, `m` the largest magnitude of the operands

/// The scaled zero of the numbers `v`.
fn sz(v: &[f64]) -> f64 {
    let m: Vec<f64> = v.iter().map(|x| x.abs()).collect();
    EFF_ZERO * (1.0 + most(&m).max(0.0))
}

fn sz_matches(what: &str, got: f64, want: f64) {
    assert!(same(got, want), "{what}: scx {got:e}, truth {want:e}");
}

#[test]
fn scaled_zero_of_each_kind() {
    for [a, b0, b1, c0, c1, c2, d0, d1] in cases::<8>(10) {
        sz_matches("f64", a.scaled_zero(), sz(&[a]));
        sz_matches("Vec2", Vec2::new(b0, b1).scaled_zero(), sz(&[b0, b1]));
        sz_matches(
            "Vec3",
            Vec3::new(c0, c1, c2).scaled_zero(),
            sz(&[c0, c1, c2]),
        );
        if let Some(e) = Extent1d::new(d0, d1) {
            sz_matches("Extent1d", e.scaled_zero(), sz(&[d0, d1]));
        }
    }
}

#[test]
fn scaled_zero_over_magnitudes() {
    for [a, b0, b1, b2, c0, c1, d0, d1] in cases::<8>(11) {
        let all = [a, b0, b1, b2, c0, c1, d0, d1];
        for n in 0..=all.len() {
            sz_matches(
                "scaled_zero",
                scaled_zero(all[..n].iter().copied()),
                sz(&all[..n]),
            );
        }
    }
    // A box's scaled zero is its largest absolute coordinate's.
    for a in cases::<6>(12) {
        if let (Some(e), Some(_)) = (x3(a), axes::<3, 6>(a)) {
            sz_matches("Extent3d", e.scaled_zero(), sz(&a));
        }
    }
}

// --- Extent1d

#[test]
fn e1_hull_is_the_hull_of_the_non_nan_values() {
    for [a, b] in draws::<2>(20) {
        check(
            "hull",
            &[a, b],
            f1(Extent1d::hull([a, b])),
            t1(hull(&[a, b])),
        );
    }
}

#[test]
fn e1_expanded_moves_each_bound_by_the_distance() {
    for [a0, a1, v] in cases::<3>(21) {
        let Some(e) = Extent1d::new(a0, a1) else {
            continue;
        };
        let Some(t) = ivl([a0, a1]) else { continue };
        check(
            "expanded",
            &[a0, a1, v],
            f1(e.expanded(v.abs())),
            t1(finite(expanded(t, v.abs()))),
        );
        check(
            "expanded_relative",
            &[a0, a1, v],
            f1(e.expanded_relative(v.abs())),
            t1(finite(expanded_relative(t, v.abs()))),
        );
    }
}

#[test]
fn e1_hull_of_an_extent_and_a_value() {
    for [a0, a1, v] in cases::<3>(22) {
        let Some(e) = Extent1d::new(a0, a1) else {
            continue;
        };
        let mut h = Hull1d::EMPTY;
        h.add_extent(e);
        let u = h.union([v].into_iter().collect());
        h.add(v);
        let want = t1(hull_value([a0, a1], v));
        check("add", &[a0, a1, v], f1(h.finish()), want.clone());
        check("union", &[a0, a1, v], f1(u.finish()), want);
    }
}

// --- Extent2d

#[test]
fn e2_hull_is_the_hull_of_the_non_nan_coordinates() {
    for [a0, a1, b0, b1] in cases::<4>(30) {
        check(
            "hull",
            &[a0, a1, b0, b1],
            f2(Extent2d::hull([p2([a0, a1]), p2([b0, b1])])),
            tn(hull_two([a0, a1], [b0, b1])),
        );
    }
}

#[test]
fn e2_hull_of_a_box_and_a_point() {
    for [a0, a1, a2, a3, p0, p1] in cases::<6>(31) {
        let a = [a0, a1, a2, a3];
        let Some(e) = x2(a) else { continue };
        let p = p2([p0, p1]);
        let mut h = scx_num::extent2d::Hull2d::EMPTY;
        h.add_extent(e);
        let u = h.union([p].into_iter().collect());
        h.add(p);
        let want = tn(axes::<2, 4>(a).and_then(|b| hull_point(b, [p0, p1])));
        check(
            "add",
            &[a0, a1, a2, a3, p0, p1],
            f2(h.finish()),
            want.clone(),
        );
        check("union", &[a0, a1, a2, a3, p0, p1], f2(u.finish()), want);
    }
}

#[test]
fn e2_expand_and_scale() {
    for [a0, a1, a2, a3, d, w] in cases::<6>(32) {
        let a = [a0, a1, a2, a3];
        let (Some(e), Some(b)) = (x2(a), axes::<2, 4>(a)) else {
            continue;
        };
        let inp = [a0, a1, a2, a3, d, w];
        check(
            "expanded",
            &inp,
            f2(e.expanded(d.abs())),
            tn(finite_n(b.map(|x| expanded(x, d.abs())))),
        );
        check(
            "expanded_relative",
            &inp,
            f2(e.expanded_relative(d.abs())),
            tn(finite_n(b.map(|x| expanded_relative(x, d.abs())))),
        );
        check(
            "scaled",
            &inp,
            f2(e.scaled(d)),
            tn(finite_n([scaled(b[0], d), scaled(b[1], d)])),
        );
        check(
            "scaled_xy",
            &inp,
            f2(e.scaled_xy(d, w)),
            tn(finite_n([scaled(b[0], d), scaled(b[1], w)])),
        );
    }
}

#[test]
fn e2_expanded_by_a_vector() {
    for [a0, a1, a2, a3, d0, d1] in cases::<6>(33) {
        let a = [a0, a1, a2, a3];
        let (Some(e), Some(b)) = (x2(a), axes::<2, 4>(a)) else {
            continue;
        };
        check(
            "expanded_vec",
            &[a0, a1, a2, a3, d0, d1],
            f2(e.expanded_vec(Vec2::new(d0.abs(), d1.abs()))),
            tn(finite_n([
                expanded(b[0], d0.abs()),
                expanded(b[1], d1.abs()),
            ])),
        );
    }
}

/// The parameters of the line `p + s v` inside the box grown by `tu` across x and `tv`
/// across y (defaults `100 EFF_ZERO` and `tu`): where it crosses each side's line (when not
/// parallel to it to `EFF_ZERO`) within the grown other axis, and then all between. `None`
/// when it crosses none, or the crossing is no longer than `-max(tu, tv)`.
fn line_truth(e: [I; 2], p: [f64; 2], v: [f64; 2], tu: Option<f64>, tv: Option<f64>) -> Option<I> {
    let tu = tu.unwrap_or(EFF_ZERO * 100.0);
    let tol = [tu, tv.unwrap_or(tu)];
    let mut prm = Vec::new();
    for (i, j) in [(0, 1), (1, 0)] {
        if v[i].abs() > EFF_ZERO {
            for bound in e[i] {
                let s = (bound - p[i]) / v[i];
                let at = p[j] + s * v[j];
                if at >= e[j][0] - tol[j] && at <= e[j][1] + tol[j] {
                    prm.push(s);
                }
            }
        }
    }
    hull(&prm).filter(|h| h[1] - h[0] > -tol[0].max(tol[1]))
}

#[test]
fn e2_infinite_line_crosses_where_the_sides_do() {
    let mut rng = Rng::new(34);
    let p = pool(&mut rng);
    let opt = |rng: &mut Rng| {
        let x = pick(rng, &p);
        (!rng.next_u64().is_multiple_of(3)).then_some(x)
    };
    for _ in 0..CASES * 2 {
        let a: [f64; 4] = core::array::from_fn(|_| pick(&mut rng, &p));
        let (pt, v): ([f64; 2], [f64; 2]) = (
            core::array::from_fn(|_| pick(&mut rng, &p)),
            core::array::from_fn(|_| pick(&mut rng, &p)),
        );
        let (tu, tv) = (opt(&mut rng), opt(&mut rng));
        let (Some(e), Some(b)) = (x2(a), axes::<2, 4>(a)) else {
            continue;
        };
        check(
            "intersect_with_infinite_line",
            &(a, pt, v, tu, tv),
            f1(e.intersect_with_infinite_line(p2(pt), Vec2::new(v[0], v[1]), tu, tv)),
            t1(line_truth(b, pt, v, tu, tv)),
        );
    }
}

/// Lines through the middle of a large box cross it at one point or two, within the
/// tolerance, wherever the rounding of the last sum falls.
#[test]
fn e2_infinite_line_across_a_large_box() {
    for k in 0..40 {
        let big = scx_num::fmath::powi(10.0, k % 20 + 1);
        let a = [-big, -big, big, big];
        let (Some(e), Some(b)) = (x2(a), axes::<2, 4>(a)) else {
            continue;
        };
        for (pt, v) in [
            ([0.0, 0.0], [1.0, 0.5]),
            ([big, 0.0], [0.0, 1.0]),
            ([big, big], [1.0, -1.0]),
            ([-big, -big], [1.0, 1.0]),
            ([0.0, big], [1.0, 0.0]),
        ] {
            check(
                "large box",
                &(a, pt, v),
                f1(e.intersect_with_infinite_line(p2(pt), Vec2::new(v[0], v[1]), None, None)),
                t1(line_truth(b, pt, v, None, None)),
            );
        }
    }
}

// --- Extent3d

#[test]
fn e3_hull_is_the_hull_of_the_non_nan_coordinates() {
    for [a0, a1, a2, b0, b1, b2] in cases::<6>(40) {
        check(
            "hull",
            &[a0, a1, a2, b0, b1, b2],
            f3(Extent3d::hull([p3([a0, a1, a2]), p3([b0, b1, b2])])),
            tn(hull_two([a0, a1, a2], [b0, b1, b2])),
        );
    }
}

#[test]
fn e3_hull_of_a_box_and_a_point() {
    for [a0, a1, a2, a3, a4, a5, p0, p1, p2_] in cases::<9>(41) {
        let a = [a0, a1, a2, a3, a4, a5];
        let Some(e) = x3(a) else { continue };
        let p = p3([p0, p1, p2_]);
        let mut h = scx_num::extent3d::Hull3d::EMPTY;
        h.add_extent(e);
        let u = h.union([p].into_iter().collect());
        h.add(p);
        let want = tn(axes::<3, 6>(a).and_then(|b| hull_point(b, [p0, p1, p2_])));
        check("add", &(a, p), f3(h.finish()), want.clone());
        check("union", &(a, p), f3(u.finish()), want);
    }
}

#[test]
fn e3_expand_moves_each_bound() {
    for [a0, a1, a2, a3, a4, a5, d] in cases::<7>(42) {
        let a = [a0, a1, a2, a3, a4, a5];
        let (Some(e), Some(b)) = (x3(a), axes::<3, 6>(a)) else {
            continue;
        };
        check(
            "expanded_relative",
            &(a, d),
            f3(e.expanded_relative(d.abs())),
            tn(finite_n(b.map(|x| expanded_relative(x, d.abs())))),
        );
        check(
            "expanded",
            &(a, d),
            f3(e.expanded(d.abs())),
            tn(finite_n(b.map(|x| expanded(x, d.abs())))),
        );
    }
}

// --- PeriodicExtent1d with a NaN period. Its scaled zero is `EFF_ZERO` (the NaN gives no
// magnitude), the same as period 0's. `contains_value`, `is_contained_by` and
// `are_disjoint` use the period only through that scaled zero, so their truth is the same
// call with 0 for the NaN period. `normalize_value` and `set_min_max` also use the period
// itself; their truth is their definition, written out here.

fn zero_nan_period(a: [f64; 3]) -> [f64; 3] {
    [a[0], a[1], if a[2].is_nan() { 0.0 } else { a[2] }]
}

/// `value` mapped into `[0, period]` by at most one period, after snapping values within
/// the period's scaled zero of `0` or `period` onto them; `0` for the empty extent.
fn normalize(a: [f64; 3], v: f64) -> f64 {
    let (p, z) = (a[2], sz(&[a[2]]));
    let v = if v.abs() < z {
        0.0
    } else if (v - p).abs() < z {
        p
    } else {
        v
    };
    if a[0] == BIG_DOUBLE && a[1] == -BIG_DOUBLE {
        0.0
    } else if v < 0.0 {
        v + p
    } else if v > p {
        v - p
    } else {
        v
    }
}

fn pe(a: [f64; 3], full: bool) -> PeriodicExtent1d {
    PeriodicExtent1d::from_parts(a[0], a[1], a[2], full)
}

/// A periodic extent as its fields.
fn pf(e: &PeriodicExtent1d) -> [f64; 4] {
    [
        e.min(),
        e.max(),
        e.period(),
        f64::from(u8::from(e.is_full_period())),
    ]
}

/// The periods drawn for the periodic tests: the NaN period often.
fn pe_cases<const N: usize>(seed: u64) -> Vec<[f64; N]> {
    let mut rng = Rng::new(seed);
    let p = pool(&mut rng);
    (0..CASES)
        .map(|i| {
            let mut a: [f64; N] = core::array::from_fn(|_| pick(&mut rng, &p));
            if i % 2 == 0 {
                a[2] = f64::NAN;
            }
            a
        })
        .collect()
}

#[test]
fn pe_values_follow_the_definition() {
    for [a0, a1, a2, v, f] in pe_cases::<5>(50) {
        let a = [a0, a1, a2];
        let full = f.to_bits() & 1 == 1;
        let e = pe(a, full);
        let n = normalize(a, v);
        assert!(same(e.normalize_value(v), n), "normalize {a:?} {v}");
        assert!(same(e.map_value(v), n), "map {a:?} {v}");
        assert_eq!(
            e.contains_value(v),
            pe(zero_nan_period(a), full).contains_value(v),
            "contains_value {a:?} {full} {v}"
        );
    }
}

#[test]
fn pe_set_min_max_follows_the_definition() {
    for [a0, a1, a2, x, y, q, f] in pe_cases::<7>(51) {
        let a = [a0, a1, a2];
        let full = f.to_bits() & 1 == 1;
        let single = f.to_bits() & 2 == 2;
        let period = (f.to_bits() & 4 == 4).then_some(q);
        let mut e = pe(a, full);
        let r = e.set_min_max(x, y, period, single);

        let p = period.unwrap_or(a[2]);
        let z = sz(&[p]);
        let want = if (y - x).abs() < z {
            if single {
                // a point, its ends in order
                pe([x.min(y), x.max(y), p], false)
            } else {
                pe([0.0, p, p], true)
            }
        } else {
            pe([x, y, p], p - (y - x) < z)
        };
        let bad = x < 0.0 || x > p || y < 0.0 || y > p;
        let (g, w) = (pf(&e), pf(&want));
        assert!(
            g.iter().zip(w).all(|(g, w)| same(*g, w)),
            "set_min_max {a:?} {x} {y} {period:?} {single}: scx {g:?}, truth {w:?}"
        );
        assert_eq!(
            r.is_err(),
            bad,
            "set_min_max error {a:?} {x} {y} {period:?}"
        );
    }
}

#[test]
fn pe_pair_relations_follow_a_zero_period() {
    for c in pe_cases::<8>(52) {
        let (a, b) = ([c[0], c[1], c[2]], [c[3], c[4], c[5]]);
        let (f, g) = (c[6].to_bits() & 1 == 1, c[7].to_bits() & 1 == 1);
        let (e, h) = (pe(a, f), pe(b, g));
        let (e0, h0) = (pe(zero_nan_period(a), f), pe(zero_nan_period(b), g));
        assert_eq!(
            e.is_contained_by(&h),
            e0.is_contained_by(&h0),
            "contained {c:?}"
        );
        assert_eq!(e.are_disjoint(&h), e0.are_disjoint(&h0), "disjoint {c:?}");
    }
}
