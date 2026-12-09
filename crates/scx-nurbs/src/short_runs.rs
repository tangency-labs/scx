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

/// `a x + y`, coordinate by coordinate.
fn axpy<const D: usize>(a: f64, x: &[f64; D], y: &[f64; D]) -> [f64; D] {
    let mut out = *y;
    for (o, &v) in out.iter_mut().zip(x) {
        *o += a * v;
    }
    out
}

/// A curve with one window refitted smooth ([`smooth_window`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct SmoothedWindow<const D: usize> {
    /// The curve, on the source's domain, its ends the source's to the bit.
    pub curve: NurbsCurve<D>,
    /// A certified bound, in the curve's own coordinates, of how far it is from the source at
    /// every parameter, every rounding counted ([`crate::deviation::distance_within`]).
    pub moved: f64,
    /// The parameters over which it may differ from the source: the window and the spans
    /// the knot insertions at its ends recompute. Outside them it is the source to the bit.
    pub over: [f64; 2],
    /// The box of the source's and the curve's control points over `over`, `[lo, hi]` per
    /// coordinate: both curves lie in it there.
    pub hull: [[f64; 2]; D],
}

/// The clamped polynomial curve `c` with its window `[s, e]` replaced by one smooth piece: the
/// Bezier of `c`'s degree `p` through `C(s)` and `C(e)` (PF2478, 12-09 ruling). At an end
/// inside the domain its first derivative is `c`'s from the piece kept (from below at `s`,
/// from above at `e`), so the curve is `C^1` there (the derivatives agree to rounding; the
/// end is held `p` times). At a domain end it is free: the derivative a parabola through both
/// points with the other end's derivative has there, the least curvature that end allows (a
/// trace's end direction inside a run of spans under its floor is not one the march
/// determined: it ends in a node or a rim the march halved into). The inner control points
/// lie on the segment between the second and the second-to-last. Every C0 joint and short
/// span inside the window is gone. The bound is the certified distance to the source over
/// [`SmoothedWindow::over`].
///
/// `None` where `c` is rational with a weight other than 1, not clamped, of degree under 3
/// (no Bezier meets two tangents), `[s, e]` is not inside its domain and in order or is the
/// whole domain, or a step fails to evaluate or bound.
#[must_use]
pub fn smooth_window<const D: usize>(
    c: &NurbsCurve<D>,
    [s, e]: [f64; 2],
) -> Option<SmoothedWindow<D>> {
    use crate::Approach;
    if c.weights().is_some_and(|w| w.iter().any(|&x| x != 1.0)) {
        return None;
    }
    let kv = c.knot_vector();
    let p = c.degree();
    if !kv.is_clamped() || p < 3 {
        return None;
    }
    let knots = c.knots();
    let (&lo, &hi) = (knots.first()?, knots.last()?);
    if !(lo <= s && s < e && e <= hi) {
        return None;
    }
    // (a polynomial curve: the weights, all 1, are dropped)
    let src = NurbsCurve::new(kv.clone(), c.points().to_vec(), None).ok()?;
    // both ends at the domain's: the whole curve, not a window
    if s == lo && e == hi {
        return None;
    }
    let mut r = src.clone();
    for x in [s, e] {
        if x > lo && x < hi {
            let times = p.saturating_sub(r.knot_vector().multiplicity(x));
            r = r.insert_knot(x, times).ok()?;
        }
    }
    let (rk, rp) = (r.knots(), r.points());
    let last = rp.len().checked_sub(1)?;
    let at = |x: f64| -> Option<usize> {
        if x == lo {
            Some(0)
        } else if x == hi {
            Some(last)
        } else {
            rk.iter().position(|&q| q == x)?.checked_sub(1)
        }
    };
    let (js, je) = (at(s)?, at(e)?);
    // the Bezier: its ends the source's points at s and e after the insertions (shared with
    // the pieces kept, and at a domain end the source's end to the bit), its legs along the
    // derivatives
    #[allow(clippy::cast_precision_loss)]
    let pf = p as f64;
    let h = e - s;
    let (start, end) = (*rp.get(js)?, *rp.get(je)?);
    // a kept end's derivative from the piece kept; a domain end's free: the one a parabola
    // through both points with the other end's derivative has there (its least curvature)
    let kept = |x: f64, side: Approach| -> Option<[f64; D]> {
        let [_, d] = src.derivs::<2>(x, side).ok()?;
        Some(d)
    };
    let free = |d: [f64; D]| -> [f64; D] {
        axpy(-1.0, &d, &axpy(-1.0, &start, &end).map(|x| 2.0 * x / h))
    };
    let (d0, d1) = if s == lo {
        let d1 = kept(e, Approach::Above)?;
        (free(d1), d1)
    } else if e == hi {
        let d0 = kept(s, Approach::Below)?;
        (d0, free(d0))
    } else {
        (kept(s, Approach::Below)?, kept(e, Approach::Above)?)
    };
    if !d0.iter().chain(&d1).all(|x| x.is_finite()) {
        return None;
    }
    let q1 = axpy(h / pf, &d0, &start);
    let q2 = axpy(-h / pf, &d1, &end);
    let mut bez = Vec::with_capacity(p + 1);
    bez.push(start);
    for k in 1..p {
        // (k = 1 and k = p - 1 the legs; between them on the segment)
        #[allow(clippy::cast_precision_loss)]
        let w = (k - 1) as f64 / (p - 2) as f64;
        bez.push(axpy(w, &axpy(-1.0, &q1, &q2), &q1));
    }
    bez.push(end);
    let mut pts = rp.get(..js)?.to_vec();
    pts.extend_from_slice(&bez);
    pts.extend_from_slice(rp.get(je + 1..)?);
    let mut new_knots: Vec<f64> = rk.iter().copied().filter(|&q| q <= s).collect();
    new_knots.extend(rk.iter().copied().filter(|&q| q >= e));
    let curve = NurbsCurve::new(KnotVector::new(p, new_knots).ok()?, pts, None).ok()?;
    // where the curves may differ: the window and the p spans either side whose points the
    // insertions recompute
    let breaks: Vec<f64> = knots
        .iter()
        .copied()
        .fold(Vec::new(), |mut v: Vec<f64>, k| {
            if v.last() != Some(&k) {
                v.push(k);
            }
            v
        });
    // (an end already held p times, or the domain's, is inserted nowhere: the points before
    // it are copied as they are)
    let held = |x: f64| x == lo || x == hi || kv.multiplicity(x) >= p;
    let below = if held(s) {
        Some(s)
    } else {
        breaks.iter().rev().filter(|&&k| k < s).nth(p - 1).copied()
    };
    let above = if held(e) {
        Some(e)
    } else {
        breaks.iter().filter(|&&k| k > e).nth(p - 1).copied()
    };
    let over = [below.unwrap_or(lo), above.unwrap_or(hi)];
    let moved = crate::deviation::distance_within(&src, &curve, over).ok()?;
    if !moved.is_finite() {
        return None;
    }
    // the box: the source's control points whose basis meets `over`, and the curve's
    let mut hull = [[f64::INFINITY, f64::NEG_INFINITY]; D];
    let mut grow = |c: &NurbsCurve<D>| -> Option<()> {
        let ks = c.knots();
        let first = ks.iter().position(|&q| q > over[0])?.saturating_sub(p + 1);
        let n = c.points().len();
        let end = ks
            .iter()
            .rposition(|&q| q < over[1])
            .map_or(n, |i| (i + 1).min(n));
        for q in c.points().get(first..end)? {
            for (b, &x) in hull.iter_mut().zip(q) {
                b[0] = b[0].min(x);
                b[1] = b[1].max(x);
            }
        }
        Some(())
    };
    grow(&src)?;
    grow(&curve)?;
    Some(SmoothedWindow {
        curve,
        moved,
        over,
        hull,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::float_cmp, clippy::indexing_slicing)]

    use super::smooth_window;
    use crate::{Approach, KnotVector, NurbsCurve};

    /// Two straight cubic pieces meeting in a right-angled corner at `t = 0.5`, cut at
    /// `0.25` and `0.75` (C0 there, straight on).
    fn corner() -> NurbsCurve<2> {
        let line = |a: [f64; 2], b: [f64; 2]| {
            [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0]
                .map(|s| [a[0] + (b[0] - a[0]) * s, a[1] + (b[1] - a[1]) * s])
        };
        let mut pts = Vec::new();
        for (a, b) in [
            ([0.0, 0.0], [0.5, 0.0]),
            ([0.5, 0.0], [1.0, 0.0]),
            ([1.0, 0.0], [1.0, 0.5]),
            ([1.0, 0.5], [1.0, 1.0]),
        ] {
            let l = line(a, b);
            if pts.is_empty() {
                pts.push(l[0]);
            }
            pts.extend_from_slice(&l[1..]);
        }
        let mut k = vec![0.0; 4];
        for x in [0.25, 0.5, 0.75] {
            k.extend([x; 3]);
        }
        k.extend([1.0; 4]);
        NurbsCurve::new(KnotVector::new(3, k).unwrap(), pts, None).unwrap()
    }

    fn turn(c: &NurbsCurve<2>, k: f64) -> f64 {
        let [_, l] = c.derivs::<2>(k, Approach::Below).unwrap();
        let [_, r] = c.derivs::<2>(k, Approach::Above).unwrap();
        scx_num::fmath::atan2(l[0] * r[1] - l[1] * r[0], l[0] * r[0] + l[1] * r[1]).abs()
    }

    /// Row PF2478: a corner's window is one smooth piece between the kept pieces' derivatives
    /// (C1 at both ends, no corner left), the curve within its certified bound of the source
    /// everywhere and the source's to the bit outside [`super::SmoothedWindow::over`]; at the
    /// domain's end the window's end is free and its end point kept to the bit; the whole
    /// domain, a degree under 3 and a rational weight are refused.
    #[test]
    fn a_corner_s_window_is_one_smooth_piece_within_its_bound() {
        let c = corner();
        assert!(turn(&c, 0.5) > 1.5);
        let w = smooth_window(&c, [0.25, 0.75]).unwrap();
        for k in [0.25, 0.75] {
            assert!(turn(&w.curve, k) < 1e-12, "{k}");
        }
        assert!(!w.curve.knots().contains(&0.5));
        for i in 0..=1000 {
            let t = f64::from(i) / 1000.0;
            let (p, q) = (
                w.curve
                    .point(t, Approach::Above)
                    .or_else(|_| w.curve.point(t, Approach::Below))
                    .unwrap(),
                c.point(t, Approach::Above)
                    .or_else(|_| c.point(t, Approach::Below))
                    .unwrap(),
            );
            let d = scx_num::fmath::hypot(p[0] - q[0], p[1] - q[1]);
            assert!(d <= w.moved, "{t}: {d} > {}", w.moved);
            if t < w.over[0] || t > w.over[1] {
                assert_eq!(p, q, "{t}");
            }
        }
        // (the right-angled corner cut by a cubic over half the curve: a few tenths)
        assert!(w.moved > 0.05 && w.moved < 0.5, "{}", w.moved);
        // both curves lie in the box over `over` (to the evaluation's rounding)
        assert_eq!(w.over, [0.25, 0.75]);
        for i in 0..=100 {
            let t = 0.25 + 0.5 * f64::from(i) / 100.0;
            for q in [
                w.curve.point(t, Approach::Below).unwrap(),
                c.point(t, Approach::Below).unwrap(),
            ] {
                assert!(
                    w.hull
                        .iter()
                        .zip(q)
                        .all(|(h, x)| h[0] - 1e-12 <= x && x <= h[1] + 1e-12),
                    "{t} {q:?} {:?}",
                    w.hull
                );
            }
        }
        let e = smooth_window(&c, [0.5, 1.0]).unwrap();
        assert!(turn(&e.curve, 0.5) < 1e-12);
        assert_eq!(e.curve.points().last(), c.points().last());
        assert_eq!(smooth_window(&c, [0.0, 1.0]), None);
        let quad = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap(),
            vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [2.0, 1.0]],
            None,
        )
        .unwrap();
        assert_eq!(smooth_window(&quad, [0.25, 0.75]), None);
    }
}
