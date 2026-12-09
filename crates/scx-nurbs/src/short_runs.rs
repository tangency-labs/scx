// Written for solidcorex. Apache-2.0.
//! A run of short spans of a polynomial curve collapsed into one C0 joint (the pin's
//! `intersect::trace_refit`, `short_run` and `collapse_run`, #28389; solidcore-native): the
//! curve-level step of a traced family's compact refit (`scx_surface::trace_refit`).
//!
//! | solidcore at the pin (`intersect::trace_refit`) | here |
//! |---|---|
//! | `short_run` | [`short_run`] |
//! | `collapse_run`, one member | [`collapse_run`]: the curve, its bound in its own coordinates, the parameters it moves over and the box of the points the bound reads |
//! | `collapse_run`'s family loop and the UV image bound | `scx_surface::trace_refit` |
//! | `up` | [`up`] |
//!
//! **The collapse.** For a maximal run `[a, b]` of spans under a floor, the curve holds `a`,
//! `b` and the next knot past the run (`d`) `p` times (knot insertion, exact). The run's
//! control points are dropped and the piece after it is moved onto `[a, d]` by an affine map,
//! its first point replaced by the curve's point at `a`. At the curve's end (`b` its last
//! knot) the piece before it is moved instead, onto `[d, b]`, so both ends stay exact.
//!
//! **The bound.** One control point moved by `m` moves the curve by at most `m` (the basis is
//! nonnegative and sums to one); the map moves a parameter by at most `b - a`; over `[a, b]`
//! the source lies in the hull of the run's points. So at every parameter the collapsed curve
//! is within `D + L (b - a)` of the source, `D` the largest distance from the joint's point to
//! a point of the run and `L` a bound of the piece's first derivative (its derivative's control
//! points, before and after the point is replaced), plus the rounding of the insertion (a few
//! units in the last place of the largest coordinate). The collapse moves the curve over
//! `[a, d]` only (`[d, b]` at the end), and keeps its points at both ends of that to the bit.
//!
//! Only a polynomial curve is collapsed (a rational one whose weights are all 1 counts as
//! one): the bound reads control points as points of the curve's space.
//!
//! Numerics: the bound is rounded up at each step ([`up`]); the points and knots are plain
//! floating point and are what the bound covers.

use crate::{KnotVector, NurbsCurve};

/// `x` rounded up by a few units in its last place: a product's or a square root's rounding
/// (the pin's `trace_refit::up`).
#[must_use]
pub fn up(x: f64) -> f64 {
    x * (1.0 + 4.0 * f64::EPSILON)
}

/// The first maximal run `[a, b]` of spans shorter than `min_span` of the clamped knot vector
/// `knots`, starting at `from` or later; `None` for none, or for a run that is the whole
/// domain (the pin's `short_run`).
#[must_use]
pub fn short_run(knots: &KnotVector, min_span: f64, from: f64) -> Option<[f64; 2]> {
    let breaks: Vec<f64> = knots.breakpoints().map(|(k, _)| k).collect();
    let (&lo, &hi) = (breaks.first()?, breaks.last()?);
    let mut run: Option<[f64; 2]> = None;
    for w in breaks.windows(2) {
        let [a, b] = *w else {
            continue;
        };
        if a < from {
            continue;
        }
        if b - a < min_span {
            run = Some(match run {
                Some([x, _]) => [x, b],
                None => [a, b],
            });
        } else if run.is_some() {
            break;
        }
    }
    run.filter(|r| !(r[0] == lo && r[1] == hi))
}

/// A curve with one run collapsed ([`collapse_run`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct CollapsedRun<const D: usize> {
    /// The curve, on the source's domain, its ends the source's to the bit.
    pub curve: NurbsCurve<D>,
    /// A bound, in the curve's own coordinates, of how far it is from the source at every
    /// parameter (module docs).
    pub moved: f64,
    /// The parameters it is moved over: `[a, d]`, or `[d, b]` at the curve's end. Outside
    /// them it is the source to the bit.
    pub over: [f64; 2],
    /// The box of the run's and the moved piece's control points, `[lo, hi]` per coordinate:
    /// both the source and the collapsed curve lie in it over `over`.
    pub hull: [[f64; 2]; D],
}

/// The clamped polynomial curve `c` with the run `[a, b]` of its knots collapsed into one C0
/// joint at `a` (module docs). `None` where `[a, b]` is not a run of `c`'s domain with a knot
/// past it (or before it at the end), `c` is rational with a weight other than 1 or of degree
/// 0, or the bound is not finite.
#[must_use]
pub fn collapse_run<const D: usize>(
    c: &NurbsCurve<D>,
    [a, b]: [f64; 2],
) -> Option<CollapsedRun<D>> {
    if c.weights().is_some_and(|w| w.iter().any(|&x| x != 1.0)) {
        return None;
    }
    let kv = c.knot_vector();
    let p = c.degree();
    if !kv.is_clamped() || p == 0 {
        return None;
    }
    let knots = c.knots();
    let (&lo, &hi) = (knots.first()?, knots.last()?);
    if !(lo <= a && a < b && b <= hi) {
        return None;
    }
    // into the piece after the run, or at the curve's end the one before it
    let right = b < hi;
    if !right && a <= lo {
        return None;
    }
    // the piece's far joint: the next knot past the run (or before it at the end), held p
    // times after the insertion below, so the collapse moves the curve over the run and one
    // span only
    let far = if right {
        knots.iter().copied().find(|&q| q > b)?
    } else {
        knots.iter().rev().copied().find(|&q| q < a)?
    };
    // (a polynomial curve: the weights, all 1, are dropped)
    let mut r = NurbsCurve::new(kv.clone(), c.points().to_vec(), None).ok()?;
    for x in [a, b, far] {
        if x > lo && x < hi {
            let times = p.saturating_sub(kv.multiplicity(x));
            r = r.insert_knot(x, times).ok()?;
        }
    }
    let (rk, rp) = (r.knots(), r.points());
    let last = rp.len().checked_sub(1)?;
    // the point at a knot held p times (the one before its first copy), or at an end
    let at = |x: f64| -> Option<usize> {
        if x == lo {
            Some(0)
        } else if x == hi {
            Some(last)
        } else {
            rk.iter().position(|&q| q == x)?.checked_sub(1)
        }
    };
    let (ja, jb, jf) = (at(a)?, at(b)?, at(far)?);
    let dist = |x: &[f64; D], y: &[f64; D]| {
        x.iter()
            .zip(y)
            .fold(0.0_f64, |s, (u, v)| scx_num::fmath::hypot(s, u - v))
    };
    // the joint's point, the point it replaces, and the piece's points (old parameters)
    let (keep, gone, piece) = if right {
        (*rp.get(ja)?, jb, (jb, jf))
    } else {
        (*rp.get(jb)?, ja, (jf, ja))
    };
    // D: the run's image lies in the hull of its points
    let run_size = rp
        .get(ja..=jb)?
        .iter()
        .map(|q| dist(q, &keep))
        .fold(0.0_f64, f64::max);
    // L: the piece's derivative's control points, with the point replaced and without
    #[allow(clippy::cast_precision_loss)]
    let pf = p as f64;
    let mut speed = 0.0_f64;
    for j in piece.0..piece.1 {
        let (q0, q1) = (rp.get(j)?, rp.get(j + 1)?);
        let s0 = if j == gone { &keep } else { q0 };
        let s1 = if j + 1 == gone { &keep } else { q1 };
        let h = rk.get(j + p + 1)? - rk.get(j + 1)?;
        if !(h > 0.0 && h.is_finite()) {
            return None;
        }
        speed = speed.max(up(pf * dist(q0, q1).max(dist(s0, s1)) / h));
    }
    // (the points' rounding in the insertion and the moved knots: a few units in the last
    // place of the largest coordinate)
    let scale = rp
        .iter()
        .flat_map(|q| q.iter())
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let moved = up(run_size + up(speed * (b - a)) + 64.0 * f64::EPSILON * scale);
    if !moved.is_finite() {
        return None;
    }
    let (pts, new_knots): (Vec<[f64; D]>, Vec<f64>) = if right {
        let mut pts = rp.get(..=ja)?.to_vec();
        pts.extend_from_slice(rp.get(jb + 1..)?);
        let s = (far - a) / (far - b);
        let mut out: Vec<f64> = rk.iter().copied().filter(|&q| q <= a).collect();
        out.extend(
            rk.iter()
                .copied()
                .filter(|&q| q > b)
                .map(|q| if q >= far { q } else { a + (q - b) * s }),
        );
        (pts, out)
    } else {
        let mut pts = rp.get(..ja)?.to_vec();
        pts.extend_from_slice(rp.get(jb..)?);
        let s = (b - far) / (a - far);
        let mut out: Vec<f64> = rk
            .iter()
            .copied()
            .filter(|&q| q < a)
            .map(|q| if q <= far { q } else { far + (q - far) * s })
            .collect();
        out.extend(rk.iter().copied().filter(|&q| q >= b));
        (pts, out)
    };
    if !new_knots.windows(2).all(|w| matches!(w, [x, y] if x <= y)) {
        return None;
    }
    let curve = NurbsCurve::new(KnotVector::new(p, new_knots).ok()?, pts, None).ok()?;
    // the box of the run's and the piece's points: the source over `over` lies in their hull,
    // the collapsed curve over it in the hull of a part of them
    let span = rp.get(ja.min(jf)..=jb.max(jf))?;
    let mut hull = [[f64::INFINITY, f64::NEG_INFINITY]; D];
    for q in span {
        for (h, &x) in hull.iter_mut().zip(q) {
            h[0] = h[0].min(x);
            h[1] = h[1].max(x);
        }
    }
    let over = if right { [a, far] } else { [far, b] };
    Some(CollapsedRun {
        curve,
        moved,
        over,
        hull,
    })
}
