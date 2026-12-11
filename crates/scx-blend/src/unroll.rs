// Written for solidcorex. Apache-2.0.
//! A NURBS support that closes on itself across its own seam, unrolled for a rail that runs
//! on across it (research 80, row `BL45f`).
//!
//! A surface whose first and last rows of control points along an axis are the same, on a
//! knot vector clamped at both ends, closes exactly there: `S(a, v) = S(b, v)` for its domain
//! `[a, b]`. A rail beside a closed edge on such a face crosses that seam once per lap. The
//! surface is unrolled into three copies of itself, translated by `-L`, `0` and `+L`
//! (`L = b - a`), joined `C0` at `a` and `b` (each joint a knot of multiplicity `p`). Over
//! each copy the unrolled surface is the face's surface translated in its parameter, so the
//! seam is an interior knot line, which the march crosses with a [`scx_surface::RailJoint`]
//! as any other.
//!
//! The end rows are compared bit for bit (weights included) and `L` and the outer ends are
//! proved exact sums, so the middle copy is the face's own surface. The outer copies' inner
//! knots `k -+ L` may round; [`copy_gap`] bounds how far such a copy lies from the face
//! moved by `L`, and a rail piece named on the face across the seam owes that gap in its
//! pcurve's bound (research 80, `BL45g`). A surface that does not close exactly is not
//! unrolled, and the trace's seam refusal stands.

use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Definition;
use scx_surface::Surface;

/// `x + y` when the sum is exact in floating point (Knuth's two-sum error is zero).
fn exact_sum(x: f64, y: f64) -> Option<f64> {
    let s = x + y;
    let yv = s - x;
    let err = (x - (s - yv)) + (y - yv);
    (s.is_finite() && err == 0.0).then_some(s)
}

/// The axis along which a NURBS surface closes exactly across its domain's ends, with that
/// domain's length ([`scx_nurbs_surface::closure::closed_exactly_axis`], the one test the
/// check reads too).
pub(crate) use scx_nurbs_surface::closure::closed_exactly_axis as closed_axis;

/// Whole lengths moved per axis, with the lengths ([`scx_brep::pcurve::shifted`]'s `m` and
/// `periods`).
pub(crate) type Moves = ([f64; 2], [Option<f64>; 2]);

/// `uv` on `s` moved by whole lengths into `s`'s domain along the axis `s` closes on
/// ([`closed_on`]), with the moves `m` and lengths that take it there (for
/// [`scx_brep::pcurve::shifted`]); `uv` itself and `None` where it is inside or `s` does
/// not close.
pub(crate) fn home(s: &Surface, uv: Point2) -> (Point2, Option<Moves>) {
    let Some((axis, l, d)) = closed_on(s) else {
        return (uv, None);
    };
    let x = match axis {
        ParamAxis::U => uv.x,
        ParamAxis::V => uv.y,
    };
    let k = if x > d.max() {
        -((x - d.min()) / l).floor()
    } else if x < d.min() {
        ((d.max() - x) / l).floor()
    } else {
        0.0
    };
    if k == 0.0 || !k.is_finite() {
        return (uv, None);
    }
    let moved = x + k * l;
    match axis {
        ParamAxis::U => (Point2::new(moved, uv.y), Some(([k, 0.0], [Some(l), None]))),
        ParamAxis::V => (Point2::new(uv.x, moved), Some(([0.0, k], [None, Some(l)]))),
    }
}

/// The axis `s` closes on, its length and its domain along it: a NURBS face's that closes
/// exactly ([`closed_axis`]), or an offset's whose definition has a period along one axis
/// (its base closing smoothly, research 88 `PF960`), where a closed chamfer's support was
/// a net of it unrolled ([`crate::trace`]).
fn closed_on(s: &Surface) -> Option<(ParamAxis, f64, Extent1d)> {
    match s {
        Surface::Nurbs(n) => {
            let (axis, l) = closed_axis(n)?;
            Some((axis, l, n.knot_vector(axis).domain()))
        }
        Surface::Procedural(p) if matches!(p.definition(), Definition::Offset(_)) => {
            let d = p.domain();
            let (axis, period, base) = match (d.u, d.v) {
                (ParamDomain::Periodic { period, base, .. }, v) if v.period().is_none() => {
                    (ParamAxis::U, period, base)
                }
                (u, ParamDomain::Periodic { period, base, .. }) if u.period().is_none() => {
                    (ParamAxis::V, period, base)
                }
                _ => return None,
            };
            Some((axis, period, Extent1d::new(base, base + period)?))
        }
        _ => None,
    }
}

/// A bound on the distance between an outer copy of `n` unrolled along `axis` (length
/// `l`, [`unrolled`]) at `u` and the face's surface at `u -+ L`; `0` where every shifted
/// knot is exact, `None` where a knot span is too short for the bound below.
///
/// Each shifted knot `k + L` is stored as `fl(k + L) = k + L + d` with `|d| <= e`, `e` the
/// largest two-sum error. Translating every knot by `L` moves the spline by `L` exactly, so
/// it is the stored knots against the knots `K + L` with the same homogeneous control
/// points `Q = (w P, w)`. At fixed `v` the `u` curve's points are convex combinations of
/// the rows, so the maxima below over the whole net hold for it. For `u` in span `mu` of
/// the stored knots, take `x` in the closure of span `mu` of `K + L`, `|x - u| <= e`.
/// De Boor's algorithm runs on span `mu` for both with every `alpha = A / D` in `[0, 1]`;
/// `A` moves by at most `2e` and `D >= h - 2e` (the shortest non-empty span `h`) by at
/// most `2e`, so `|d alpha| <= 4e / (h - 2e)`. Each of the `p` levels adds at most
/// `|d alpha|` times the net's diameter `2M` (`M` the largest `|Q|`), so the homogeneous
/// points differ by `E = 8 p e M / (h - 2e)`, and the points by `E (1 + R) / w_min` (`R`
/// the largest `|P|`, the weight at least `w_min`). Moving `x` back to `u` adds `e` times
/// the speed, at most `p D (1 + R) / (h w_min)` with `D` the largest step `|Q_i+1 - Q_i|`
/// along `axis` (the derivative's control points over spans at least `h`). The sum is
/// rounded outward by a relative `2^-40`, far above its few roundings.
pub(crate) fn copy_gap(n: &NurbsSurface<3>, axis: ParamAxis, l: f64) -> Option<f64> {
    let kv = n.knot_vector(axis);
    let d = kv.domain();
    let mut e = 0.0_f64;
    for &k in kv.knots().iter().filter(|k| d.min() < **k && **k < d.max()) {
        for y in [l, -l] {
            let s = k + y;
            let yv = s - k;
            let err = (k - (s - yv)) + (y - yv);
            e = e.max(err.abs());
        }
    }
    if e == 0.0 {
        return Some(0.0);
    }
    let shrink = 1.0 - fmath_tiny();
    let h = kv
        .knots()
        .windows(2)
        .filter_map(|w| match w {
            [a, b] if b > a => Some((b - a) * shrink),
            _ => None,
        })
        .fold(f64::INFINITY, f64::min);
    let gap = h - 2.0 * e;
    if gap.is_nan() || gap <= 2.0 * e {
        return None;
    }
    let p = f64::from(u32::try_from(kv.degree()).ok()?);
    let weight = |i: usize| {
        n.weights()
            .map_or(Some(1.0), |w| w.points().get(i).copied())
    };
    let pts = n.points().points();
    let (mut m, mut r, mut w_min) = (0.0_f64, 0.0_f64, f64::INFINITY);
    let mut hom = Vec::with_capacity(pts.len());
    for (i, q) in pts.iter().enumerate() {
        let w = weight(i)?;
        let h4 = [w * q[0], w * q[1], w * q[2], w];
        m = m.max(norm(&h4));
        r = r.max(norm(q));
        w_min = w_min.min(w);
        hom.push(h4);
    }
    if w_min.is_nan() || w_min <= 0.0 {
        return None;
    }
    let net = Net::new(n.points().nrows(), n.points().ncols(), hom).ok()?;
    let mut step = 0.0_f64;
    for i in 1..line_count(n, axis) {
        let (a, b) = (line(&net, axis, i - 1)?, line(&net, axis, i)?);
        for (x, y) in a.iter().zip(&b) {
            step = step.max(norm(&core::array::from_fn::<f64, 4, _>(|c| {
                y.get(c).copied().unwrap_or(0.0) - x.get(c).copied().unwrap_or(0.0)
            })));
        }
    }
    let homog = 8.0 * p * e * m / gap;
    let moved = e * p * step * (1.0 + r) / (h * w_min);
    let total = (homog * (1.0 + r) / w_min + moved) * (1.0 + fmath_tiny());
    total.is_finite().then_some(total)
}

/// The relative widening (`2^-40`) that covers a bound's few roundings.
fn fmath_tiny() -> f64 {
    1.0 / 1_099_511_627_776.0
}

/// The Euclidean length of `v`, rounded up by a relative `2^-40` above its own roundings.
fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt() * (1.0 + fmath_tiny())
}

/// [`copy_gap`] of the face surface `s` across the axis it closes on ([`closed_axis`]), `0`
/// for an offset closed by its definition ([`closed_on`]); `None` where `s` does not close or
/// the gap is not bounded.
pub(crate) fn home_gap(s: &Surface) -> Option<f64> {
    match s {
        Surface::Nurbs(n) => {
            let (axis, l) = closed_axis(n)?;
            copy_gap(n, axis, l)
        }
        // the face is read by its definition, whose period is exact: the copy the rail was
        // traced on is its support's, whose gap the rail's bound carries already
        // (`crate::trace`, research 88 `PF960`)
        Surface::Procedural(_) => closed_on(s).map(|_| 0.0),
        _ => None,
    }
}

/// The number of control lines across `axis`: rows for `U`, columns for `V`.
fn line_count(n: &NurbsSurface<3>, axis: ParamAxis) -> usize {
    match axis {
        ParamAxis::U => n.points().nrows(),
        ParamAxis::V => n.points().ncols(),
    }
}

/// Control line `i` across `axis` of `net`.
fn line<P: Copy>(net: &Net<P>, axis: ParamAxis, i: usize) -> Option<Vec<P>> {
    match axis {
        ParamAxis::U => net.row(i).map(<[P]>::to_vec),
        ParamAxis::V => net.column(i).map(|c| c.copied().collect()),
    }
}

/// `n` unrolled along `axis` (which closes exactly, with domain length `l`) into three
/// copies over `[a - L, b + L]`; `None` where an outer end is not exact or the surface
/// refuses the data.
pub(crate) fn unrolled(n: &NurbsSurface<3>, axis: ParamAxis, l: f64) -> Option<NurbsSurface<3>> {
    let kv = n.knot_vector(axis);
    let p = kv.degree();
    let d = kv.domain();
    let (a, b) = (d.min(), d.max());
    let inner: Vec<f64> = kv
        .knots()
        .iter()
        .copied()
        .filter(|k| a < *k && *k < b)
        .collect();
    let mut knots = Vec::with_capacity(3 * inner.len() + 4 * p + 2);
    knots.extend(core::iter::repeat_n(exact_sum(a, -l)?, p + 1));
    for k in &inner {
        knots.push(*k - l);
    }
    knots.extend(core::iter::repeat_n(a, p));
    knots.extend(inner.iter().copied());
    knots.extend(core::iter::repeat_n(b, p));
    for k in &inner {
        knots.push(*k + l);
    }
    knots.extend(core::iter::repeat_n(exact_sum(b, l)?, p + 1));
    let knots = KnotVector::new(p, knots).ok()?;
    copy_gap(n, axis, l)?;
    let count = line_count(n, axis);
    // copy -1's lines, then copy 0's and copy 1's without their first (the joint's line,
    // the same as the line before it)
    let order: Vec<usize> = (0..count).chain(1..count).chain(1..count).collect();
    let points = tile(n.points(), axis, &order)?;
    let weights = match n.weights() {
        Some(w) => Some(tile(w, axis, &order)?),
        None => None,
    };
    let (u, v) = match axis {
        ParamAxis::U => (knots, n.knot_vector(ParamAxis::V).clone()),
        ParamAxis::V => (n.knot_vector(ParamAxis::U).clone(), knots),
    };
    NurbsSurface::new(u, v, points, weights).ok()
}

/// `net`'s lines across `axis` taken in `order`.
fn tile<P: Copy>(net: &Net<P>, axis: ParamAxis, order: &[usize]) -> Option<Net<P>> {
    let (rows, cols) = (net.nrows(), net.ncols());
    match axis {
        ParamAxis::U => {
            let mut out = Vec::with_capacity(order.len() * cols);
            for &i in order {
                out.extend_from_slice(net.row(i)?);
            }
            Net::new(order.len(), cols, out).ok()
        }
        ParamAxis::V => {
            let mut out = Vec::with_capacity(rows * order.len());
            for i in 0..rows {
                let row = net.row(i)?;
                for &j in order {
                    out.push(*row.get(j)?);
                }
            }
            Net::new(rows, order.len(), out).ok()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::Approach;

    /// A bicubic tube: a closed u ring of control rows (the last the first), two v rows.
    fn ring(shift: f64) -> NurbsSurface<3> {
        let ring = [
            [5.0, 0.0],
            [5.0, 5.0],
            [-5.0, 5.0],
            [-5.0, 0.0],
            [-5.0, -5.0],
            [5.0, -5.0],
            [5.0, 0.0],
        ];
        let mut pts = Vec::new();
        for [x, y] in ring {
            for z in [0.0, 4.0] {
                pts.push([x, y, z]);
            }
        }
        let u = KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0]
                .into_iter()
                .map(|k| k + shift)
                .collect(),
        )
        .unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(u, v, Net::new(7, 2, pts).unwrap(), None).unwrap()
    }

    #[test]
    fn an_unrolled_ring_is_the_ring_translated_by_its_length_on_each_copy() {
        let n = ring(0.0);
        let (axis, l) = closed_axis(&n).unwrap();
        assert_eq!((axis, l), (ParamAxis::U, 4.0));
        let w = unrolled(&n, axis, l).unwrap();
        assert_eq!(w.knot_vector(ParamAxis::U).domain().min(), -4.0);
        assert_eq!(w.knot_vector(ParamAxis::U).domain().max(), 8.0);
        for i in 0..=32 {
            let u = 0.125 * f64::from(i);
            for v in [0.0, 0.3, 1.0] {
                let at = n.point([u, v], [Approach::Above; 2]).unwrap();
                for c in [-4.0, 0.0, 4.0] {
                    let got = w.point([u + c, v], [Approach::Above; 2]).unwrap();
                    // `u + c` itself rounds, so the points agree to rounding only
                    let gap = (0..3).map(|i| (got[i] - at[i]).abs()).fold(0.0, f64::max);
                    assert!(gap < 1e-12, "u {u} copy {c}: {gap}");
                }
            }
        }
    }

    #[test]
    fn a_ring_open_by_a_bit_is_not_unrolled() {
        let n = ring(0.0);
        let mut pts = n.points().points().to_vec();
        if let Some(p) = pts.last_mut() {
            p[0] = f64::from_bits(p[0].to_bits() + 1);
        }
        let open = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            Net::new(7, 2, pts).unwrap(),
            None,
        )
        .unwrap();
        assert!(closed_axis(&open).is_none());
    }

    #[test]
    fn a_ring_whose_length_rounds_is_not_unrolled() {
        // the domain [0.1, 4.1] has a length that is not an exact difference
        let n = ring(0.1);
        assert!(closed_axis(&n).is_none());
    }

    /// A ring on knots whose moves by its length round (thirds of a turn of length `l`).
    fn thirds(l: f64) -> NurbsSurface<3> {
        let n = ring(0.0);
        let k = [
            0.0,
            0.0,
            0.0,
            0.0,
            l / 3.0,
            0.5 * l,
            2.0 * l / 3.0,
            l,
            l,
            l,
            l,
        ];
        NurbsSurface::new(
            KnotVector::new(3, k.to_vec()).unwrap(),
            n.knot_vector(ParamAxis::V).clone(),
            n.points().clone(),
            None,
        )
        .unwrap()
    }

    #[test]
    fn a_ring_whose_knots_round_when_moved_is_unrolled_within_its_copy_gap() {
        let l = 2.0 * core::f64::consts::PI;
        let n = thirds(l);
        let (axis, len) = closed_axis(&n).unwrap();
        assert_eq!(len, l);
        let gap = copy_gap(&n, axis, len).unwrap();
        // a knot rounds when moved, so the gap is not zero, yet it is at rounding level
        assert!(gap > 0.0 && gap < 1e-11, "{gap}");
        let w = unrolled(&n, axis, len).unwrap();
        for i in 0..=64 {
            let u = l * f64::from(i) / 64.0;
            for v in [0.0, 0.5, 1.0] {
                let at = n.point([u, v], [Approach::Above; 2]).unwrap();
                for c in [-len, len] {
                    let got = w.point([u + c, v], [Approach::Above; 2]).unwrap();
                    let d = (0..3)
                        .map(|i| (got[i] - at[i]) * (got[i] - at[i]))
                        .sum::<f64>()
                        .sqrt();
                    // the gap, the move `u + c`'s own rounding (times the speed) and the
                    // two evaluations' rounding
                    assert!(d <= gap + 1e-12, "u {u} copy {c}: {d} > {gap}");
                }
            }
        }
    }

    #[test]
    fn a_ring_on_exact_knots_has_no_copy_gap() {
        let n = ring(0.0);
        assert_eq!(copy_gap(&n, ParamAxis::U, 4.0), Some(0.0));
    }
}
