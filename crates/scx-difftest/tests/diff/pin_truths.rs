// Written for solidcorex. Apache-2.0.
//! Pin defects judged by an oracle ([`TruthDefect`]), one per test: results whose true value
//! is a short formula over the inputs, recomputed here without scx. The catalogue
//! (`docs/12-solidcore-bugs.md`) describes them: `bug:nan-depends-on-argument-order`,
//! `bug:box-sentinels-lose-far-coordinates`, `bug:crossing-of-a-large-box-lost` and
//! `bug:periodic-extent-wrong-at-its-ends`.
//!
//! Nearly all are NaN operands. scx takes extremes with `f64::max` and `f64::min`, which
//! skip a NaN operand; the pin's `a > b ? a : b` answers NaN or not by the operands' order.
//! The truth here skips NaN explicitly ([`most`], [`least`]) and is NaN only when every
//! operand is. A NaN distance or factor moves no bound (scx's `d > 0` guards; the pin moves
//! by NaN). The rest: the pin's empty hull starts at `[1e20, -1e20]`, so a value of that
//! size or more is lost ([`hull`]); a negative scale leaves the pin's interval inverted,
//! where the true image is ordered; and a line crossing a large box at one point, whose
//! tolerance the pin's last check loses to rounding.
//!
//! Each truth applies where scx and the pin disagree (`Applies::Disagreeing`), and is a
//! total oracle: it gives the true value on every input of its test.

use crate::harness::{Applies, Out, TruthDefect, want};
use scx_num::math::{BIG_DOUBLE, EFF_ZERO};

type I = [f64; 2];
type R = [f64; 4];
type B = [f64; 6];
type V = [f64; 3];
type P = [f64; 2];
type LineArgs = (R, P, P, Option<f64>, Option<f64>);

const NAN_OPERAND: &str = "the pin's a > b ? a : b answers by operand order on a NaN; scx skips it";
const NAN_MOVE: &str = "the pin moves bounds by a NaN distance or keeps a negative scale's \
                        inverted image; scx moves none and orders the image";
const NAN_PERIOD: &str = "the pin's scaled zero of a NaN period is NaN, so no tolerance \
                          holds; scx's is EFF_ZERO, the NaN skipped";
const SEAM_START: &str = "the pin leaves the start of an extent across the seam out of it; and \
                          the scaled zero of a NaN period (`NAN_PERIOD`)";
const SEAM_PAIR: &str = "the pin leaves the start of an extent across the seam out of it, and \
                         puts nothing, or the whole period, in the wrong extents; and the \
                         scaled zero of a NaN period (`NAN_PERIOD`)";
const HULL_START: &str = "the pin's empty hull [1e20, -1e20] loses values of that size; \
                          scx's hull skips NaN";

fn on_disagreement<A>(reason: &'static str, truth: fn(&A) -> Out) -> TruthDefect<A> {
    TruthDefect {
        reason,
        applies: Applies::Disagreeing,
        truth,
    }
}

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

/// The smallest interval holding the values that are not NaN; `None` when none is, or when
/// an end is infinite (an extent's ends are finite).
fn hull(v: &[f64]) -> Option<I> {
    finite([least(v), most(v)])
}

/// The interval when both its ends are finite.
fn finite(e: I) -> Option<I> {
    (e[0].is_finite() && e[1].is_finite()).then_some(e)
}

/// The box when every end is finite.
fn finite_n<const N: usize>(e: [I; N]) -> Option<[I; N]> {
    e.iter().all(|x| finite(*x).is_some()).then_some(e)
}

/// The interval `[a0, a1]` as the diffs build it: `None` when inverted or an end is not a
/// plain finite value ([`crate::facade::plain_ends`]).
fn ivl(a: I) -> Option<I> {
    (crate::facade::plain_ends(&a) && a[0] <= a[1]).then_some(a)
}

/// The box with corners `a[..N]` and `a[N..]`, as one interval per axis.
fn axes<const N: usize, const M: usize>(a: [f64; M]) -> Option<[I; N]> {
    let mut e = [[0.0; 2]; N];
    for (i, x) in e.iter_mut().enumerate() {
        *x = ivl([a[i], a[i + N]])?;
    }
    Some(e)
}

/// An interval fingerprinted as an `Extent1d`: its min, then its max.
fn e1(e: I) -> (f64, f64) {
    (e[0], e[1])
}

/// A box fingerprinted as an `Extent2d`: its min corner, then its max corner.
fn e2(e: [I; 2]) -> ((f64, f64), (f64, f64)) {
    ((e[0][0], e[1][0]), (e[0][1], e[1][1]))
}

/// A box fingerprinted as an `Extent3d`.
fn e3(e: [I; 3]) -> ((f64, f64, f64), (f64, f64, f64)) {
    ((e[0][0], e[1][0], e[2][0]), (e[0][1], e[1][1], e[2][1]))
}

/// Each bound moved out by `d` (in by `-d`).
fn moved_out(e: I, d: f64) -> I {
    [e[0] - d, e[1] + d]
}

/// The interval grown by `d`; a `d` that is not above zero moves nothing.
fn expanded(e: I, d: f64) -> I {
    if d > 0.0 { moved_out(e, d) } else { e }
}

/// The interval grown by `f` of its length; an `f` that is not above zero moves nothing.
fn expanded_relative(e: I, f: f64) -> I {
    if f > 0.0 {
        moved_out(e, (e[1] - e[0]) * f)
    } else {
        e
    }
}

/// The image of the interval under `x -> s x`, ordered.
fn scaled(e: I, s: f64) -> I {
    let (a, b) = (e[0] * s, e[1] * s);
    if a > b { [b, a] } else { [a, b] }
}

/// The hull of an interval and a value, bound by bound: the least of its min and the value,
/// and the most of its max and the value, a NaN skipped; `None` when a bound is not finite.
fn hull_value(e: I, v: f64) -> Option<I> {
    finite([least(&[e[0], v]), most(&[e[1], v])])
}

/// The hull of a box and a point, axis by axis ([`hull_value`]).
fn hull_point<const N: usize>(e: [I; N], p: [f64; N]) -> Option<[I; N]> {
    let mut r = [[0.0; 2]; N];
    for (i, x) in r.iter_mut().enumerate() {
        *x = hull_value(e[i], p[i])?;
    }
    Some(r)
}

/// The hull of two points, axis by axis.
fn hull_two<const N: usize>(a: [f64; N], b: [f64; N]) -> Option<[I; N]> {
    let mut r = [[0.0; 2]; N];
    for (i, x) in r.iter_mut().enumerate() {
        *x = hull(&[a[i], b[i]])?;
    }
    Some(r)
}

// --- math: the extremes of two to four numbers.
pub fn max2() -> TruthDefect<(f64, f64)> {
    on_disagreement(NAN_OPERAND, |&(a, b)| want(most(&[a, b])))
}
pub fn min2() -> TruthDefect<(f64, f64)> {
    on_disagreement(NAN_OPERAND, |&(a, b)| want(least(&[a, b])))
}
pub fn max3() -> TruthDefect<(f64, f64, f64)> {
    on_disagreement(NAN_OPERAND, |&(a, b, c)| want(most(&[a, b, c])))
}
pub fn min3() -> TruthDefect<(f64, f64, f64)> {
    on_disagreement(NAN_OPERAND, |&(a, b, c)| want(least(&[a, b, c])))
}
pub fn max4() -> TruthDefect<(f64, f64, f64, f64)> {
    on_disagreement(NAN_OPERAND, |&(a, b, c, d)| want(most(&[a, b, c, d])))
}
pub fn min4() -> TruthDefect<(f64, f64, f64, f64)> {
    on_disagreement(NAN_OPERAND, |&(a, b, c, d)| want(least(&[a, b, c, d])))
}

// --- tol: the scaled zero `EFF_ZERO (1 + m)`, `m` the largest magnitude of the operands
// (the absolute value of a number, the largest absolute coordinate of a vector or box). A
// NaN coordinate gives no magnitude, so with no other the scaled zero is `EFF_ZERO`.

/// The scaled zero of the numbers `v`, with its square and square root.
fn scaled_zero(v: &[f64]) -> (f64, f64, f64) {
    let m: Vec<f64> = v.iter().map(|x| x.abs()).collect();
    let z = EFF_ZERO * (1.0 + most(&m).max(0.0));
    (z, z * z, z.sqrt())
}

pub fn scaled_zero_of_each() -> TruthDefect<(f64, P, V, I)> {
    on_disagreement(NAN_OPERAND, |&(a, b, c, d)| {
        want(ivl(d).map(|d| {
            let z = |v: &[f64]| scaled_zero(v);
            (
                [z(&[a]).0, z(&b).0, z(&c).0, z(&d).0],
                [z(&[a]).1, z(&c).2],
                [z(&b).1, z(&d).2],
            )
        }))
    })
}

pub fn scaled_zero_n() -> TruthDefect<(f64, V, I, B)> {
    on_disagreement(NAN_OPERAND, |&(a, b, c, d)| {
        want(ivl(c).zip(axes::<3, 6>(d)).map(|_| {
            let z = |parts: &[&[f64]]| scaled_zero(&parts.concat());
            let (a, b, c, d) = (&[a][..], &b[..], &c[..], &d[..]);
            (
                [z(&[a, b]).0, z(&[b, c]).1, z(&[c, d]).2],
                [z(&[a, b, c]).0, z(&[b, c, d]).1, z(&[a, c, d]).2],
                [z(&[a, b, c, d]).0, z(&[a, b, c, d]).1, z(&[a, b, c, d]).2],
            )
        }))
    })
}

// --- Extent1d
pub fn e1_hull() -> TruthDefect<(f64, f64)> {
    on_disagreement(HULL_START, |&(a, b)| want(hull(&[a, b]).map(e1)))
}
pub fn e1_expanded() -> TruthDefect<(I, f64)> {
    on_disagreement(NAN_MOVE, |&(a, v)| {
        want(ivl(a).map(|e| {
            (
                finite(expanded(e, v.abs())).map(e1),
                finite(expanded_relative(e, v.abs())).map(e1),
            )
        }))
    })
}
pub fn e1_hull_value() -> TruthDefect<(I, f64)> {
    on_disagreement(HULL_START, |&(a, v)| {
        want(ivl(a).map(|e| {
            let h = hull_value(e, v).map(e1);
            (h, h)
        }))
    })
}

// --- Extent2d
pub fn e2_hull() -> TruthDefect<(P, P)> {
    on_disagreement(HULL_START, |&(a, b)| want(hull_two(a, b).map(e2)))
}
pub fn e2_hull_point() -> TruthDefect<(R, P)> {
    on_disagreement(HULL_START, |&(a, p)| {
        want(axes::<2, 4>(a).map(|e| {
            let h = hull_point(e, p).map(e2);
            (h, h)
        }))
    })
}
pub fn e2_expand_scale() -> TruthDefect<(R, f64, Option<f64>)> {
    on_disagreement(NAN_MOVE, |&(a, d, w)| {
        want(axes::<2, 4>(a).map(|e| {
            let (sx, sy) = (d, w.unwrap_or(d));
            (
                finite_n(e.map(|x| expanded(x, d.abs()))).map(e2),
                finite_n(e.map(|x| expanded_relative(x, d.abs()))).map(e2),
                finite_n([scaled(e[0], sx), scaled(e[1], sy)]).map(e2),
            )
        }))
    })
}
pub fn e2_expanded_vec() -> TruthDefect<(R, P)> {
    on_disagreement(NAN_MOVE, |&(a, d)| {
        want(
            axes::<2, 4>(a).map(|e| {
                finite_n([expanded(e[0], d[0].abs()), expanded(e[1], d[1].abs())]).map(e2)
            }),
        )
    })
}
/// The parameters of the line `p + s v` inside the box grown by `tu` across x and `tv`
/// across y (defaults `100 EFF_ZERO` and `tu`): where it crosses each side's line (when
/// not parallel to it to `EFF_ZERO`) within the grown other axis, and then all between.
/// `None` when it crosses none, or the crossing is not longer than `-max(tu, tv)` (only a
/// negative tolerance refuses a crossing).
pub fn e2_intersect_with_infinite_line() -> TruthDefect<LineArgs> {
    on_disagreement(
        "the pin's empty hull [1e20, -1e20] loses crossings of that size, and its \
         max > min - tol check loses tol to rounding at a single crossing of a large box",
        |&(a, p, v, tu, tv)| {
            want(axes::<2, 4>(a).map(|e| {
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
                hull(&prm)
                    .filter(|h| h[1] - h[0] > -tol[0].max(tol[1]))
                    .map(e1)
            }))
        },
    )
}

// --- Extent3d
pub fn e3_hull() -> TruthDefect<(V, V)> {
    on_disagreement(HULL_START, |&(a, b)| want(hull_two(a, b).map(e3)))
}
pub fn e3_hull_point() -> TruthDefect<(B, V)> {
    on_disagreement(HULL_START, |&(a, p)| {
        want(axes::<3, 6>(a).map(|e| {
            let h = hull_point(e, p).map(e3);
            (h, h)
        }))
    })
}
pub fn e3_expand() -> TruthDefect<(B, f64)> {
    on_disagreement(NAN_MOVE, |&(a, d)| {
        want(axes::<3, 6>(a).map(|e| {
            (
                finite_n(e.map(|x| expanded_relative(x, d.abs()))).map(e3),
                finite_n(e.map(|x| expanded(x, d.abs()))).map(e3),
            )
        }))
    })
}

// --- PeriodicExtent1d with a NaN period. Its scaled zero is `EFF_ZERO` ([`scaled_zero`]:
// the NaN gives no magnitude), the same as period 0's. `contains_value`, `is_contained_by`
// and `are_disjoint` use the period only through that scaled zero, so their truth is the
// same extent with 0 for the NaN period (scx's own, since QK14: the difftest builds without
// the pin; the period-0 answers are compared with the pin's on their own rows). `normalize_value` and `set_min_max` also use
// the period itself; their truth is their definition, written out here.

/// The extent `a` (min, max, period) with 0 for a NaN period.
/// The stored form of the empty extent.
fn nothing(a: V) -> bool {
    a[0] == BIG_DOUBLE && a[1] == -BIG_DOUBLE
}

/// Whether the extent `a`, the whole period when `full`, holds `v`: each end reaches out by the
/// period's scaled zero, also where the extent crosses the seam.
fn held(a: V, full: bool, v: f64) -> bool {
    let sz = scaled_zero(&[a[2]]).0;
    if full || nothing(a) {
        full
    } else if (a[0] - a[1]).abs() < sz {
        (a[0] - v).abs() < sz || (a[1] - v).abs() < sz
    } else if a[0] < a[1] {
        v > a[0] - sz && v < a[1] + sz
    } else {
        v > a[0] - sz || v < a[1] + sz
    }
}

/// Whether `a` lies in `b`: nothing lies in everything, and the whole period only in itself.
fn within((a, f): (V, bool), (b, g): (V, bool)) -> bool {
    let sz = scaled_zero(&[a[2]]).0;
    if g || nothing(a) {
        return true;
    }
    if f || nothing(b) {
        return false;
    }
    let crosses = |e: V| e[1] < e[0];
    match (crosses(a), crosses(b)) {
        (true, true) => a[1] < b[1] + sz && a[0] > b[0] - sz,
        (true, false) => false,
        (false, true) => {
            a[..2].iter().all(|&v| v < b[1] + sz) || a[..2].iter().all(|&v| v > b[0] - sz)
        }
        (false, false) => a[..2].iter().all(|&v| held(b, g, v)),
    }
}

/// `value` mapped into `[0, period]` by at most one period, after snapping values within
/// the period's scaled zero of `0` or `period` onto them; `0` for the empty extent.
fn normalize(a: V, v: f64) -> f64 {
    let (p, sz) = (a[2], scaled_zero(&[a[2]]).0);
    let v = if v.abs() < sz {
        0.0
    } else if (v - p).abs() < sz {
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

pub fn pe_values() -> TruthDefect<(V, bool, f64)> {
    on_disagreement(SEAM_START, |&(a, f, v)| {
        let n = normalize(a, v);
        want((n, n, held(a, f, v)))
    })
}

/// `[x, y]` with period `p` (the extent's own when `None`): the full period when the ends
/// agree to its scaled zero and not `sp`, else `[x, y]`, full when its length is the
/// period's to the scaled zero; refused (but set) when an end is outside `[0, period]`.
pub fn pe_set_min_max() -> TruthDefect<(V, bool, f64, f64, Option<f64>, bool)> {
    on_disagreement(NAN_PERIOD, |&(a, _, x, y, p, sp)| {
        use scx_num::periodic_extent1d::PeriodicExtent1d;
        let p = p.unwrap_or(a[2]);
        let sz = scaled_zero(&[p]).0;
        let e = if (y - x).abs() < sz {
            if sp {
                // a point, its ends in order
                PeriodicExtent1d::from_parts(x.min(y), x.max(y), p, false)
            } else {
                PeriodicExtent1d::from_parts(0.0, p, p, true)
            }
        } else {
            PeriodicExtent1d::from_parts(x, y, p, p - (y - x) < sz)
        };
        let r = if x < 0.0 || x > p || y < 0.0 || y > p {
            Err(scx_num::NumError::InvalidInput {
                operation: "geom::periodic_extent1d::PeriodicExtent1d::set_min_max",
                reason: scx_num::error::Invalid::OutsidePeriod,
            })
        } else {
            Ok(())
        };
        want((r, e))
    })
}

pub fn pe_pair() -> TruthDefect<(V, bool, V, bool)> {
    on_disagreement(SEAM_PAIR, |&(a, f, b, g)| {
        let apart = !(f || g)
            && (nothing(a)
                || nothing(b)
                || !(a[..2].iter().any(|&v| held(b, g, v))
                    || b[..2].iter().any(|&v| held(a, f, v))
                    || within((b, g), (a, f))));
        want((within((a, f), (b, g)), apart))
    })
}
