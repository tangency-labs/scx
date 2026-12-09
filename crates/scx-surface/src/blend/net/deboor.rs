// Written for solidcorex. Apache-2.0.
//! A NURBS support's point over a ring, by de Boor's triangle in difference form: each
//! step `d[i-1] + alpha (d[i] - d[i-1])`, along `v` for each row of the piece's net, then
//! along `u`, in homogeneous points, divided by the weight at the end.
//!
//! The series certificate needs it ([`super::surface_series`]). The basis-sum form
//! (`Σ N_i(u) Σ_j N_j(v) P_ij`, `NurbsSurface::point_over`) encloses each basis function
//! apart, so over a run whose parameters sweep a share `s` of the span the sum of the
//! basis values holds `[1 - 2s, 1 + 2s]` where it is 1: the enclosure widens by the
//! points' size times that share, wherever the piece lies, and a support far from the
//! origin, or a rational one (whose weight sum widens apart from its points'), loses its
//! normal. In difference form the width is the share times the points' differences, the
//! piece's own variation: equal points (a ruled or extruded direction, an equal weight)
//! give no width at all (research 80, `BL8n` decision 2).

use scx_num::ring::Ring;

use super::ser::{D1, Ser};

/// The two operations of de Boor's triangle: the ratio of a parameter on a knot interval
/// and the step between two points. A plain number takes the ring's; series duals keep
/// their exact zero partials exact ([`D1::ratio`], [`D1::lerp`], row SD4).
pub(super) trait Triangle: Ring {
    /// `(t - lo) / (hi - lo)`.
    fn ratio(t: Self, lo: f64, hi: f64) -> Self {
        (t - Self::lift(lo)) / (Self::lift(hi) - Self::lift(lo))
    }

    /// `b + alpha (c - b)`.
    fn lerp(b: Self, alpha: Self, c: Self) -> Self {
        b + alpha * (c - b)
    }
}

impl Triangle for f64 {}

impl Triangle for D1<Ser> {
    fn ratio(t: Self, lo: f64, hi: f64) -> Self {
        D1::ratio(t, lo, hi)
    }

    fn lerp(b: Self, alpha: Self, c: Self) -> Self {
        D1::lerp(b, alpha, c)
    }
}
use scx_num::vector2d::Point2;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// de Boor's ratios on span `span` of `kv` at `t`, in the order [`de_boor`] reads them: one
/// set serves every row of a net.
fn ratios<T: Triangle>(kv: &KnotVector, span: usize, t: T) -> Option<Vec<T>> {
    let p = kv.degree();
    let k = kv.knots();
    let first = span.checked_sub(p)?;
    let mut out = Vec::with_capacity(p * (p + 1) / 2);
    for r in 1..=p {
        for i in (r..=p).rev() {
            let lo = *k.get(first + i)?;
            let hi = *k.get(span + 1 + i - r)?;
            out.push(T::ratio(t, lo, hi));
        }
    }
    Some(out)
}

/// de Boor's triangle of degree `p` over the points `d` (the span's `p + 1`, overwritten)
/// with the parameter's [`ratios`], in difference form: the point there.
fn de_boor<T: Triangle, const N: usize>(
    p: usize,
    ratios: &[T],
    d: &mut [[T; N]],
) -> Option<[T; N]> {
    let mut ratio = ratios.iter();
    for r in 1..=p {
        for i in (r..=p).rev() {
            let alpha = *ratio.next()?;
            let prev = *d.get(i - 1)?;
            let cur = d.get_mut(i)?;
            for (c, &b) in cur.iter_mut().zip(&prev) {
                *c = T::lerp(b, alpha, *c);
            }
        }
    }
    d.get(p).copied()
}

/// The point of `n`'s piece holding `home` at `(u, v)`, the piece's polynomial continued
/// past it; `None` where the net does not hold the piece's points.
///
/// The triangle runs about the piece's point at `home`, `c` (`w (P - c)`, formed in the
/// ring, and `c` added back to the quotient): a rational piece's quotient `x / w` over a
/// range encloses each coordinate with the weight's width times the coordinate's size, so
/// about the world's origin a piece far from it was enclosed that many times wider than its
/// own variation, and every coefficient of a series through it more so (row `SD1b`).
pub(super) fn point<T: Triangle>(n: &NurbsSurface<3>, home: Point2, u: T, v: T) -> Option<[T; 3]> {
    let c = point_about::<f64>(n, home, home.x, home.y, [0.0; 3])?;
    point_about(n, home, u, v, c)
}

/// [`point`] with the triangle run about `c`.
fn point_about<T: Triangle>(
    n: &NurbsSurface<3>,
    home: Point2,
    u: T,
    v: T,
    c: [f64; 3],
) -> Option<[T; 3]> {
    let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
    let su = ku.span(home.x, Approach::Above).ok()?;
    let sv = kv.span(home.y, Approach::Above).ok()?;
    let (p, q) = (ku.degree(), kv.degree());
    let (i0, j0) = (su.checked_sub(p)?, sv.checked_sub(q)?);
    let (ru, rv) = (ratios(ku, su, u)?, ratios(kv, sv, v)?);
    let about = |xyz: &[f64; 3], w: T| -> [T; 3] {
        core::array::from_fn(|k| {
            T::lift(xyz.get(k).copied().unwrap_or(f64::NAN))
                - w * T::lift(c.get(k).copied().unwrap_or(f64::NAN))
        })
    };
    let [cx, cy, cz] = c.map(T::lift);
    if let (Some(wp), Some(ws)) = (n.weighted_points(), n.weights()) {
        let [x, y, z, w] = net_point((p, &ru), (q, &rv), |i, j| {
            let w = T::lift(*ws.get(i0 + i, j0 + j)?);
            let [x, y, z] = about(wp.get(i0 + i, j0 + j)?, w);
            Some([x, y, z, w])
        })?;
        return Some([x / w + cx, y / w + cy, z / w + cz]);
    }
    // a polynomial piece's weight is one throughout: no coordinate carries it
    let one = T::lift(1.0);
    let [x, y, z] = net_point((p, &ru), (q, &rv), |i, j| {
        Some(about(n.points().get(i0 + i, j0 + j)?, one))
    })?;
    Some([x + cx, y + cy, z + cz])
}

/// The triangles over the piece's net `at(i, j)`: along `v` for each row, then along `u`,
/// each axis as its degree and [`ratios`].
fn net_point<T: Triangle, const N: usize>(
    (p, ru): (usize, &[T]),
    (q, rv): (usize, &[T]),
    at: impl Fn(usize, usize) -> Option<[T; N]>,
) -> Option<[T; N]> {
    let mut rows = Vec::with_capacity(p + 1);
    let mut column = Vec::with_capacity(q + 1);
    for i in 0..=p {
        column.clear();
        for j in 0..=q {
            column.push(at(i, j)?);
        }
        rows.push(de_boor(q, rv, &mut column)?);
    }
    de_boor(p, ru, &mut rows)
}
