// Written for solidcorex. Apache-2.0.
//! The check of a stated [`Fact::TangentAlong`](crate::Fact::TangentAlong) or
//! [`Fact::CrossesAlong`](crate::Fact::CrossesAlong) in stage 4 (rows AR-24 and SD7): a plane
//! and a NURBS net that touches it along one rim, or crosses it there, meet nowhere else, so
//! the pair has no branch but the rim, which stage 2's edge-face tests already answer.
//!
//! # The proof
//!
//! Write `h(x) = n . (x - p0)` for the plane (unit normal `n`, through `p0`). The net's points
//! are `P_ij`, weights `w_ij`, with `j` the index across the rim. The direction across is
//! clamped, of degree `p >= 2`, and its end span at the rim a Bézier piece (its inner knot of
//! multiplicity `p` or more, or a single span): there its B-splines are the Bernstein
//! polynomials `B_j^p(x)`, `x` the parameter across from the rim scaled to `[0, 1]` over the
//! end span, and rows 0 and 1 have no support past it (a circular section split into
//! quadratic arcs at double knots, as a blend's net is, is such a direction). At a point of
//! the net, `h = Σ R_ij h(P_ij)`, with `R_ij` the rational basis.
//!
//! - The rim row and the row next to it (`j = 0, 1`: a surface tangent to the plane along its
//!   rim has both in the plane) have `|h| <= e`. Every other point of the whole net (every
//!   span along the rim, not only those over the face) has `s h >= m > 0` for one sign `s`.
//! - Then `s h >= -e + m W`, where `W = Σ_{j >= 2} R_ij` is the rational share of the rows
//!   off the plane. Past the end span `W = 1`, so `h` has no zero there. On it, with `r` the
//!   least weight over the greatest, `W >= r Σ_{j >= 2} B_j^p(x) = r P(X >= 2)` for
//!   `X ~ Bin(p, x)`. That tail grows with `p` and is `x^2` at `p = 2`, so `W >= r x^2`.
//! - A point of both surfaces has `h = 0`, so `x^2 <= e / (m r)`: it lies within
//!   `ρ = sqrt(e / (m r))` of the end span's length from the rim, within
//!   `δ = ρ L max |S_across|` of it in space (`L` the end span's length, the partial enclosed
//!   over the strip and the face's range along).
//! - **Crossing** ([`Contact::Crossing`], SD7: a ruled face standing on the plane along
//!   its rim, as a blend region's side face on a support): only the rim row has `|h| <= e`,
//!   every other point `s h >= m`, and the degree across is 1 or more. Then
//!   `W = Σ_{j >= 1} R_ij >= r (1 - B_0^p(x)) = r (1 - (1 - x)^p) >= r x`, so a common point
//!   has `x <= ρ = e / (m r)`, and `δ` is as above.
//! - `δ` at most a quarter of the pair's coincidence (the strip bar of the boundary plane
//!   test, row PF693): every point the pair could trace lies along the rim within the reach,
//!   that is along the net face's rim edges, which lie on the plane and which stage 2 tests
//!   against the plane face. So stage 4 has nothing to add, and the pair is skipped.
//!
//! The signs are read from every control point of the net, not only those over the faces'
//! boxes: a branch outside the face boxes is no branch of the pair, and one inside cannot be
//! hidden by a clip. Everything is in `Ivl`, the net's points and the plane's frame as
//! stored; the net read for a procedural face is the surface stage 4 reads (its bound is held
//! in the pair's accuracy, as for the general intersector).

use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

/// How a net stands on the plane along its rim: the rows from the rim that lie in it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Contact {
    /// Tangent along the rim: the rim row and the next in the plane (degree 2 or more across).
    Tangent,
    /// Crossing the plane along the rim: the rim row alone in it (degree 1 or more across).
    Crossing,
}

impl Contact {
    /// The rows from the rim that lie in the plane.
    const fn rows(self) -> usize {
        match self {
            Self::Tangent => 2,
            Self::Crossing => 1,
        }
    }
}

/// What the check of a contact along a rim found.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Tangent {
    /// The pair meets only along the net's rim, within `delta` of it.
    Proved {
        /// The bound in space on a common point's distance from the rim.
        delta: f64,
    },
    /// The net does not stand on the plane as the contact (a row off the plane on both
    /// sides, or no rim with its rows in it), or the strip is wider than the bar.
    Not,
    /// No proof here for these surfaces: a support that is not a plane, a net whose end span
    /// across is not a Bézier piece, or of degree across below the contact's rows.
    NoProof,
    /// The net stands on the plane as the contact along this rim, but its partial across
    /// could not be enclosed over the strip (a rational form not proved positive there):
    /// neither proved nor refuted. [`meets_along`] reports it as [`Tangent::NoProof`], never
    /// as [`Tangent::Not`] (PF2736: a stated fact not refuted is no false fact).
    Unread,
}

/// Whether `plane` and `net` (the net face's box `uv`), tangent along a rim of the net, meet
/// only along it, to within a quarter of `reach` (module docs).
#[cfg(test)]
pub(crate) fn tangent_along(plane: &Surface, net: &Surface, uv: &Extent2d, reach: f64) -> Tangent {
    meets_along(plane, net, uv, reach, Contact::Tangent)
}

/// Whether `plane` and `net` (the net face's box `uv`), standing on each other as `contact`
/// along a rim of the net, meet only along it, to within a quarter of `reach` (module docs).
pub(crate) fn meets_along(
    plane: &Surface,
    net: &Surface,
    uv: &Extent2d,
    reach: f64,
    contact: Contact,
) -> Tangent {
    let (Surface::Plane(plane), Surface::Nurbs(net)) = (plane, net) else {
        return Tangent::NoProof;
    };
    let frame = plane.frame();
    let (o, z) = (frame.origin(), *frame.z());
    // A common point lies on the plane: `h = 0`.
    let on_plane = |_: f64| Some(0.0);
    // A rim that stands as the contact but could not be read outranks the others' refusals:
    // the fact may hold there, so it is unsupported, not false (PF2736).
    let (mut any_shape, mut unread) = (false, false);
    for axis in [ParamAxis::U, ParamAxis::V] {
        for high in [false, true] {
            match side((o, z), net, uv, axis, high, reach, contact, &on_plane) {
                Tangent::Proved { delta } => return Tangent::Proved { delta },
                Tangent::Not => any_shape = true,
                Tangent::Unread => unread = true,
                Tangent::NoProof => {}
            }
        }
    }
    if any_shape && !unread {
        Tangent::Not
    } else {
        Tangent::NoProof
    }
}

/// The proof for the rim where the parameter `axis` crosses (the index across) is at its
/// least (`high` false) or greatest, against the plane through `o` with normal `z` (any
/// length). `beyond(s)`, given the sign `s` of the rows off the plane, bounds `s h` over
/// every point the net could share (zero for a point on the plane; the other face's reach
/// past the plane for [`stands_clear`]): `None` when it cannot be bounded.
#[allow(clippy::too_many_arguments)] // the rim, the plane and the bar
fn side(
    (o, z): (Point3, Vec3),
    net: &NurbsSurface<3>,
    uv: &Extent2d,
    axis: ParamAxis,
    high: bool,
    reach: f64,
    contact: Contact,
    beyond: &dyn Fn(f64) -> Option<f64>,
) -> Tangent {
    let across = net.knot_vector(axis);
    let p = across.degree();
    let n_across = across.point_count();
    let rows = contact.rows();
    // The end span at the rim a Bézier piece across, of degree at least the rows in the plane
    // (module docs).
    let Some(end) = end_span(across.knots(), p, high).filter(|_| p >= rows && across.is_clamped())
    else {
        return Tangent::NoProof;
    };
    let nv = net.knot_vector(ParamAxis::V).point_count();
    let n_along = net
        .knot_vector(match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        })
        .point_count();
    let points = net.points().points();
    let weights = net.weights().map(scx_nurbs_surface::Net::points);
    let h = |q: [f64; 3]| {
        (Ivl::from(q[0]) - Ivl::from(o.x)) * Ivl::from(z.x)
            + (Ivl::from(q[1]) - Ivl::from(o.y)) * Ivl::from(z.y)
            + (Ivl::from(q[2]) - Ivl::from(o.z)) * Ivl::from(z.z)
    };
    // The normal is the frame's z, a unit vector as stored: its length is enclosed so that
    // `h` is a distance to within that rounding.
    let len = (Ivl::from(z.x) * Ivl::from(z.x)
        + Ivl::from(z.y) * Ivl::from(z.y)
        + Ivl::from(z.z) * Ivl::from(z.z))
    .sqrt();
    let (mut e, mut m, mut sign) = (0.0_f64, f64::INFINITY, 0.0_f64);
    let (mut wlo, mut whi) = (f64::INFINITY, 0.0_f64);
    for c in 0..n_across {
        // Rows counted from the rim.
        let from_rim = if high { n_across - 1 - c } else { c };
        for a in 0..n_along {
            let (i, j) = match axis {
                ParamAxis::U => (c, a),
                ParamAxis::V => (a, c),
            };
            let k = i * nv + j;
            let (Some(&q), w) = (
                points.get(k),
                weights.map_or(Some(1.0), |w| w.get(k).copied()),
            ) else {
                return Tangent::NoProof;
            };
            let Some(w) = w else {
                return Tangent::NoProof;
            };
            wlo = wlo.min(w);
            whi = whi.max(w);
            let d = h(q) / len;
            if from_rim < rows {
                e = e.max(d.mag());
                continue;
            }
            let (s, mag) = if d.lo > 0.0 {
                (1.0, d.lo)
            } else if d.hi < 0.0 {
                (-1.0, -d.hi)
            } else {
                return Tangent::Not;
            };
            // One sign over every span along the rim, not each span its own.
            if sign != 0.0 && s != sign {
                return Tangent::Not;
            }
            sign = s;
            m = m.min(mag);
        }
    }
    if !(sign != 0.0 && m > 0.0 && m.is_finite() && e.is_finite() && wlo > 0.0) {
        return Tangent::Not;
    }
    // The weights' share, a lower bound: the rational basis off the rim rows is at least
    // `ratio` times the polynomial one.
    let ratio = (Ivl::from(wlo) / Ivl::from(whi)).lo;
    // Tangent: `x^2 <= e / (m ratio)`; crossing: `x <= e / (m ratio)`.
    // A common point has `s h <= past` (zero on the plane): `m W <= e + past`.
    let Some(past) = beyond(sign).filter(|p| p.is_finite() && *p >= 0.0) else {
        return Tangent::Not;
    };
    let bound = (Ivl::from(e) + Ivl::from(past)) / (Ivl::from(m) * Ivl::from(ratio));
    let rho = match contact {
        Contact::Tangent => bound.sqrt().hi,
        Contact::Crossing => bound.hi,
    };
    if !(rho.is_finite() && rho < 1.0) {
        return Tangent::Not;
    }
    let d = net.domain();
    let (lo, hi) = end;
    let span = (Ivl::from(hi) - Ivl::from(lo)).hi;
    let width = (Ivl::from(rho) * Ivl::from(span)).hi;
    let strip = if high {
        Ivl::new((hi - width).max(lo), hi)
    } else {
        Ivl::new(lo, (lo + width).min(hi))
    };
    // Along: the face's box within the net's domain.
    let (alo, ahi, dlo, dhi) = match axis {
        ParamAxis::U => (
            uv.y_min(),
            uv.y_max(),
            d.y_interval().min(),
            d.y_interval().max(),
        ),
        ParamAxis::V => (
            uv.x_min(),
            uv.x_max(),
            d.x_interval().min(),
            d.x_interval().max(),
        ),
    };
    // A net periodic along the rim keeps the face box as it is (PF2733): it may run past the
    // cut or be a period or more wide, and `partials_over_copies` reads it copy for copy
    // (PF2736). Clamped, the wrapped part was never enclosed and `delta` bounded only the
    // rest. With no period the net ends at its domain, and the box is clamped to it.
    let along_axis = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let along = if net.period(along_axis).is_some() {
        Ivl::new(alo, ahi)
    } else {
        Ivl::new(alo.max(dlo), ahi.min(dhi))
    };
    if along.lo.is_nan() || along.hi.is_nan() || along.lo > along.hi {
        return Tangent::Not;
    }
    let b = match axis {
        ParamAxis::U => [strip, along],
        ParamAxis::V => [along, strip],
    };
    // Values only: `delta` is the strip's width times the most |S_across| at any point of
    // the strip, a mean-value form across (inside the domain, as `strip` is), none along.
    let Ok(jet) = net.partials_over_copies::<1>(b, About::Middle) else {
        return Tangent::Unread;
    };
    let partial = match axis {
        ParamAxis::U => jet.get(1, 0),
        ParamAxis::V => jet.get(0, 1),
    };
    let Some(s) = partial else {
        return Tangent::Unread;
    };
    let speed = Vec3::new(s[0], s[1], s[2]).norm().hi;
    let delta = (Ivl::from(width) * Ivl::from(speed)).hi;
    if !delta.is_finite() {
        return Tangent::Unread;
    }
    if delta <= 0.25 * reach {
        Tangent::Proved { delta }
    } else {
        Tangent::Not
    }
}

/// The bound `delta` in space on a common point's distance from a rim of `net` (a NURBS
/// face's surface, its box `uv`), where `net` and `other` (the other face's surface over its
/// box `other_uv`) are proved to meet only along that rim, to within a quarter of `reach`
/// (PF2714); `None` where no rim gives the proof: the net stands on the plane of one of its rim rows (crossing it, or
/// tangent to it, as [`meets_along`] proves for a plane face), and `other` lies on the far
/// side of that plane over its whole box, within `past` of it. A common point then has
/// `s h <= past`, and the proof of the module docs bounds it as before with `e + past` for
/// `e`. The plane is the rim row's own (its Newell normal, through its first point): any
/// plane would do, the proof checks it. A loft standing on a cylinder's end rim, whose
/// wall leaves the rim upward (square or tangent to the cylinder), meets the cylinder only
/// along the rim, which stage 2's edge-face tests answer.
pub(crate) fn stands_clear(
    net: &Surface,
    uv: &Extent2d,
    other: &Surface,
    other_uv: Extent2d,
    reach: f64,
) -> Option<f64> {
    let Surface::Nurbs(n) = net else {
        return None;
    };
    // perf: one certified box per knot piece of the other face, read once and only after a
    // rim passed `side`'s sign test, for a pair the general intersector would otherwise
    // trace (PF2714).
    let boxes: std::cell::OnceCell<Option<Vec<Extent3d>>> = std::cell::OnceCell::new();
    let d = n.domain();
    for axis in [ParamAxis::U, ParamAxis::V] {
        for high in [false, true] {
            // The face reaches the rim: its boundary runs along it, so the rim is its edge
            // there and stage 2 answers it (no stated edge here, unlike `meets_along`).
            let (box_lo, box_hi, dom) = match axis {
                ParamAxis::U => (uv.x_min(), uv.x_max(), d.x_interval()),
                ParamAxis::V => (uv.y_min(), uv.y_max(), d.y_interval()),
            };
            let reaches = if high {
                box_hi >= dom.max()
            } else {
                box_lo <= dom.min()
            };
            if !reaches {
                continue;
            }
            let Some((o, z)) = rim_plane(n, axis, high) else {
                continue;
            };
            let beyond = |s: f64| {
                let b = boxes.get_or_init(|| other.piece_boxes(other_uv));
                past(b.as_deref()?, o, z, s)
            };
            for contact in [Contact::Crossing, Contact::Tangent] {
                if let Tangent::Proved { delta } =
                    side((o, z), n, uv, axis, high, reach, contact, &beyond)
                {
                    return Some(delta);
                }
            }
        }
    }
    None
}

/// The plane of the net's rim row where `axis` (the index across) is at its least (`high`
/// false) or greatest: through its first point, normal the row's Newell normal (the
/// polygon closed back to its first point). `None` for a row with no area (a pole, a
/// straight row).
fn rim_plane(net: &NurbsSurface<3>, axis: ParamAxis, high: bool) -> Option<(Point3, Vec3)> {
    let nu = net.knot_vector(ParamAxis::U).point_count();
    let nv = net.knot_vector(ParamAxis::V).point_count();
    let points = net.points().points();
    let row: Vec<Vec3> = match axis {
        ParamAxis::U => {
            let i = if high { nu.checked_sub(1)? } else { 0 };
            (0..nv)
                .map(|j| points.get(i * nv + j).copied())
                .collect::<Option<Vec<_>>>()?
        }
        ParamAxis::V => {
            let j = if high { nv.checked_sub(1)? } else { 0 };
            (0..nu)
                .map(|i| points.get(i * nv + j).copied())
                .collect::<Option<Vec<_>>>()?
        }
    }
    .into_iter()
    .map(|[x, y, z]| Vec3::new(x, y, z))
    .collect();
    let first = *row.first()?;
    let normal = row
        .iter()
        .zip(row.iter().cycle().skip(1))
        .fold(Vec3::ZERO, |n, (a, b)| n + (*a - first).cross(*b - first));
    // A row whose polygon has no area has no plane of its own; a nearly flat one's rounding
    // is held by `side`, which divides by the normal's enclosed length.
    let len = normal.length();
    (len > 0.0 && len.is_finite()).then(|| (Point3::new(first.x, first.y, first.z), normal))
}

/// The most `s h` over the corners of `boxes` (a box's points are within its corners'
/// range of the linear `h`), at least zero: how far past the plane through `o` with normal
/// `z` (any length) on the side `s` the other face reaches. `None` when not finite.
fn past(boxes: &[Extent3d], o: Point3, z: Vec3, s: f64) -> Option<f64> {
    let len = (Ivl::from(z.x) * Ivl::from(z.x)
        + Ivl::from(z.y) * Ivl::from(z.y)
        + Ivl::from(z.z) * Ivl::from(z.z))
    .sqrt();
    let mut most = 0.0_f64;
    for b in boxes {
        for q in b.corners() {
            let h = ((Ivl::from(q.x) - Ivl::from(o.x)) * Ivl::from(z.x)
                + (Ivl::from(q.y) - Ivl::from(o.y)) * Ivl::from(z.y)
                + (Ivl::from(q.z) - Ivl::from(o.z)) * Ivl::from(z.z))
                / len;
            let v = if s > 0.0 { h.hi } else { -h.lo };
            if !v.is_finite() {
                return None;
            }
            most = most.max(v);
        }
    }
    Some(most)
}

/// The end span across at the rim (its parameter range), when it is a Bézier piece: its
/// inner knot of multiplicity `p` or more (or the domain's other end), so that its B-splines
/// are the Bernstein polynomials and the rows 0 and 1 from the rim have no support past it.
fn end_span(k: &[f64], p: usize, high: bool) -> Option<(f64, f64)> {
    let n = k.len();
    if high {
        let b = *k.get(n.checked_sub(p + 1)?)?;
        let a = *k.get(n.checked_sub(p + 2)?)?;
        let inner = k.iter().filter(|&&x| x == a).count();
        let first = *k.first()?;
        (a < b && (a == first || inner >= p)).then_some((a, b))
    } else {
        let a = *k.get(p)?;
        let b = *k.get(p + 1)?;
        let inner = k.iter().filter(|&&x| x == b).count();
        let last = *k.last()?;
        (a < b && (b == last || inner >= p)).then_some((a, b))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Plane;

    /// The plane `z = h`.
    fn plane(h: f64) -> Surface {
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, h),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        ))
    }

    /// A net linear along `u` (x from 0 to 10) and of degree `p` across `v`, its row `j`
    /// across at `y = j`, `z = height(j)`; rational with the weight `w` on row 2.
    fn net(p: usize, height: impl Fn(usize) -> f64, w: Option<f64>) -> Surface {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let mut k = vec![0.0; p + 1];
        k.extend(vec![1.0; p + 1]);
        let across = KnotVector::new(p, k).unwrap();
        let points: Vec<[f64; 3]> = [0.0, 10.0]
            .iter()
            .flat_map(|&x| (0..=p).map(move |j| (x, j)))
            .map(|(x, j)| [x, j as f64, height(j)])
            .collect();
        let weights = w.map(|w| {
            let ws = (0..2)
                .flat_map(|_| (0..=p).map(move |j| if j == 2 { w } else { 1.0 }))
                .collect();
            Net::new(2, p + 1, ws).unwrap()
        });
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(2, p + 1, points).unwrap(), weights).unwrap(),
        ))
    }

    /// Five rows across on `knots` of degree `p` (linear along), row `j` at `z = height(j)`.
    fn on_knots(p: usize, knots: Vec<f64>, height: impl Fn(usize) -> f64) -> Surface {
        let along = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(p, knots).unwrap();
        let points: Vec<[f64; 3]> = [0.0, 10.0]
            .iter()
            .flat_map(|&x| (0..5).map(move |j| (x, j)))
            .map(|(x, j)| [x, j as f64, height(j)])
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(2, 5, points).unwrap(), None).unwrap(),
        ))
    }

    fn split(height: impl Fn(usize) -> f64) -> Surface {
        on_knots(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0], height)
    }

    fn simple(height: impl Fn(usize) -> f64) -> Surface {
        on_knots(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0], height)
    }

    fn whole() -> Extent2d {
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap()
    }

    const REACH: f64 = 1e-5;

    /// Proved with a strip of 0 up to outward rounding (subnormal-scale).
    fn nil(t: Tangent) -> bool {
        matches!(t, Tangent::Proved { delta } if (0.0..1e-100).contains(&delta))
    }

    /// A net whose rim row and the next lie on the plane and whose other rows stand above it
    /// meets it only along the rim: exactly on the plane, `δ` is 0 up to the bound's outward
    /// rounding; rows a rounding off it
    /// give a strip of `sqrt(e / m)`, under the bar.
    #[test]
    fn a_net_tangent_to_a_plane_along_its_rim_meets_it_only_there() {
        let up = |j: usize| [0.0, 0.0, 1.0, 3.0, 6.0][j];
        for p in [2, 3, 4] {
            assert!(nil(tangent_along(
                &plane(0.0),
                &net(p, up, None),
                &whole(),
                REACH
            )));
        }
        // Rows 0 and 1 1e-15 off the plane: a strip about sqrt(1e-15) of the span wide.
        let off = |j: usize| if j < 2 { 1e-15 } else { up(j) };
        let Tangent::Proved { delta } =
            tangent_along(&plane(0.0), &net(4, off, None), &whole(), REACH)
        else {
            panic!("not proved");
        };
        assert!(delta > 0.0 && delta <= 0.25 * REACH, "delta {delta}");
        // The other rim, below the plane: the same.
        let down = |j: usize| -[6.0, 3.0, 1.0, 0.0, 0.0][j];
        assert!(matches!(
            tangent_along(&plane(0.0), &net(4, down, None), &whole(), REACH),
            Tangent::Proved { .. }
        ));
        // Two quadratic spans across at a double knot (a blend's split arc): the end span's
        // rows 0..2 are the piece's, rows 3 and 4 the far span's.
        assert!(nil(tangent_along(&plane(0.0), &split(up), &whole(), REACH)));
        // A single interior knot (multiplicity 1 < p): rows 0 and 1 reach past the end span.
        assert_eq!(
            tangent_along(&plane(0.0), &simple(up), &whole(), REACH),
            Tangent::NoProof
        );
        // Rational: the weights' ratio enters the bound (a weight of 4 on row 2 still proves).
        let Tangent::Proved { delta: dw } =
            tangent_along(&plane(0.0), &net(4, off, Some(4.0)), &whole(), REACH)
        else {
            panic!("rational not proved");
        };
        assert!(dw >= delta, "the ratio widens the strip: {dw} < {delta}");
    }

    /// A net standing on the plane along its rim, crossing it (its rim row on the plane, the
    /// others on one side: a blend region's ruled side face on its support, SD7), meets it
    /// only there, degree 1 to 3 across; rows a rounding off it give a strip of `e / m`. Its
    /// next row on the plane too, or a row through it, is not a crossing contact.
    #[test]
    fn a_net_crossing_a_plane_along_its_rim_meets_it_only_there() {
        let up = |j: usize| [0.0, 1.0, 3.0, 6.0][j];
        let cross =
            |n: &Surface, h: f64| meets_along(&plane(h), n, &whole(), REACH, Contact::Crossing);
        for p in [1, 2, 3] {
            assert!(nil(cross(&net(p, up, None), 0.0)), "degree {p}");
        }
        let off = |j: usize| if j == 0 { 1e-15 } else { up(j) };
        let Tangent::Proved { delta } = cross(&net(3, off, Some(4.0)), 0.0) else {
            panic!("not proved");
        };
        assert!(delta > 0.0 && delta <= 0.25 * REACH, "delta {delta}");
        // A ruled face (degree 1 across) moved off by ten times the bar either way.
        for h in [10.0 * 0.25 * REACH, -10.0 * 0.25 * REACH, 0.5] {
            assert_eq!(cross(&net(1, up, None), h), Tangent::Not, "plane at {h}");
        }
        // The next row on the plane too: a tangent contact, not a crossing one; a row below.
        let flat = |j: usize| [0.0, 0.0, 3.0, 6.0][j];
        assert_eq!(cross(&net(3, flat, None), 0.0), Tangent::Not);
        assert!(nil(meets_along(
            &plane(0.0),
            &net(3, flat, None),
            &whole(),
            REACH,
            Contact::Tangent
        )));
        let both = |j: usize| [0.0, 1.0, -1.0, 6.0][j];
        assert_eq!(cross(&net(3, both, None), 0.0), Tangent::Not);
        // A crossing proof is no tangent one: a ruled face is not tangent along its rim.
        assert_eq!(
            meets_along(
                &plane(0.0),
                &net(1, up, None),
                &whole(),
                REACH,
                Contact::Tangent
            ),
            Tangent::NoProof
        );
    }

    /// The plane moved off the tangent rows by ten times the bar's strip, through the net, or
    /// a row off it on both sides: not a tangent contact. Surfaces this has no proof for are
    /// told apart.
    #[test]
    fn a_plane_off_the_rim_or_through_the_net_is_not_a_tangent_contact() {
        let up = |j: usize| [0.0, 0.0, 1.0, 3.0, 6.0][j];
        let n = net(4, up, None);
        for h in [10.0 * 0.25 * REACH, -10.0 * 0.25 * REACH, 0.5, 2.0] {
            assert_eq!(
                tangent_along(&plane(h), &n, &whole(), REACH),
                Tangent::Not,
                "plane at {h}"
            );
        }
        let both = |j: usize| [0.0, 0.0, 1.0, -1.0, 6.0][j];
        assert_eq!(
            tangent_along(&plane(0.0), &net(4, both, None), &whole(), REACH),
            Tangent::Not
        );
        // Not a plane, not a net, or a net of degree 1 across.
        assert_eq!(tangent_along(&n, &n, &whole(), REACH), Tangent::NoProof);
        assert_eq!(
            tangent_along(&plane(0.0), &plane(1.0), &whole(), REACH),
            Tangent::NoProof
        );
        assert_eq!(
            tangent_along(&plane(0.0), &net(1, |j| j as f64, None), &whole(), REACH),
            Tangent::NoProof
        );
    }

    /// A net of degree 2 along `u` (x = 0, 5, 10, its middle column bowed to y - 2, so each
    /// row across is a plane curve with area) and of degree `p` across `v`, row `j` at
    /// `y = j`, `z = height(j)`: its rim row `v = 0` lies in the plane `z = height(0)`.
    fn bowed(p: usize, height: impl Fn(usize) -> f64) -> Surface {
        let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut k = vec![0.0; p + 1];
        k.extend(vec![1.0; p + 1]);
        let across = KnotVector::new(p, k).unwrap();
        let points: Vec<[f64; 3]> = [(0.0, 0.0), (5.0, -2.0), (10.0, 0.0)]
            .iter()
            .flat_map(|&(x, bow)| (0..=p).map(move |j| (x, bow, j)))
            .map(|(x, bow, j)| [x, j as f64 + bow, height(j)])
            .collect();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(along, across, Net::new(3, p + 1, points).unwrap(), None).unwrap(),
        ))
    }

    /// The plane through `o` with normal `z` (any direction not along x, for its frame).
    fn plane_at(o: [f64; 3], z: [f64; 3]) -> Surface {
        let x = if z[0].abs() > 0.5 {
            [0.0, 1.0, 0.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(o[0], o[1], o[2]),
                Vec3::new(z[0], z[1], z[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap(),
        ))
    }

    /// A plane face's box: 20 x 20 about its origin.
    fn square() -> Extent2d {
        Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap()
    }

    /// The wall rising off its rim plane `z = 0`.
    fn rising() -> Surface {
        bowed(2, |j| j as f64)
    }

    #[test]
    fn a_net_standing_on_its_rim_plane_over_a_face_below_meets_it_only_there() {
        // Crossing the rim plane, the other face a plane below it.
        let below = plane_at([5.0, 0.0, -1.0], [0.0, 0.0, 1.0]);
        let d = stands_clear(&rising(), &whole(), &below, square(), REACH);
        assert!(d.is_some_and(|d| d < 1e-12), "{d:?}");
        // Tangent to it (rows 0 and 1 in it), the other face touching it from below.
        let tangent = bowed(3, |j| if j < 2 { 0.0 } else { j as f64 });
        let touching = plane_at([5.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
        assert!(stands_clear(&tangent, &whole(), &touching, square(), REACH).is_some());
        // A face of the net stopping short of the rim: its boundary is not the rim.
        let short = Extent2d::from_bounds(0.0, 0.1, 1.0, 1.0).unwrap();
        assert_eq!(
            stands_clear(&rising(), &short, &below, square(), REACH),
            None
        );
        // Not a NURBS net: no proof.
        assert!(stands_clear(&below, &square(), &rising(), whole(), REACH).is_none());
    }

    #[test]
    fn a_box_straddling_the_rim_plane_is_no_proof() {
        // The upright plane x = 5 reaches 10 past z = 0 (and past the planes x = 0, x = 10
        // of the net's other rims), so no rim bounds the common points.
        let upright = plane_at([5.0, 0.0, 0.0], [1.0, 0.0, 0.0]);
        assert_eq!(
            stands_clear(&rising(), &whole(), &upright, square(), REACH),
            None
        );
        // A plane below but tilted, its box crossing z = 0.
        let tilted = plane_at([5.0, 0.0, -1.0], [0.0, 0.5, 1.0]);
        assert_eq!(
            stands_clear(&rising(), &whole(), &tilted, square(), REACH),
            None
        );
    }

    #[test]
    fn a_net_leaving_its_rim_plane_on_both_sides_is_no_proof() {
        // Row 1 dips below the rim plane, row 2 rises above it.
        let dipping = bowed(2, |j| [0.0, -1.0, 2.0][j]);
        let below = plane_at([5.0, 0.0, -5.0], [0.0, 0.0, 1.0]);
        assert_eq!(
            stands_clear(&dipping, &whole(), &below, square(), REACH),
            None
        );
        // Falling from its rim to the far rim z = -2, through the other face at z = -1.5:
        // on the far side of neither rim's plane.
        let down = bowed(2, |j| -(j as f64));
        let between = plane_at([5.0, 0.0, -1.5], [0.0, 0.0, 1.0]);
        assert_eq!(
            stands_clear(&down, &whole(), &between, square(), REACH),
            None
        );
    }

    #[test]
    fn the_strip_past_a_quarter_of_the_reach_is_no_proof() {
        // The other face reaches 1e-7 past the rim plane, so a common point may lie a strip
        // off the rim: proved only where that strip is within a quarter of the reach.
        let past = plane_at([5.0, 0.0, 1e-7], [0.0, 0.0, 1.0]);
        let d = stands_clear(&rising(), &whole(), &past, square(), 1.0).unwrap();
        assert!(d > 1e-8 && d < 1e-6, "{d}");
        let bar = 4.0 * d;
        assert!(stands_clear(&rising(), &whole(), &past, square(), bar * (1.0 + 1e-9)).is_some());
        assert_eq!(
            stands_clear(&rising(), &whole(), &past, square(), bar * (1.0 - 1e-9)),
            None
        );
    }

    /// sa-review-1's ring (PF2733): a closed square wall of degree 1 along `u` (period 1,
    /// corners at u = 0, 0.25, 0.5, 0.75) and degree 2 across `v`, rows at z = 0, 1, 2; the
    /// column at `lean` leans out 1000 in x per row.
    fn ring(lean: usize) -> Surface {
        let corners = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ];
        let along = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points: Vec<[f64; 3]> = corners
            .iter()
            .enumerate()
            .flat_map(|(i, &(x, y))| (0..3_u8).map(move |j| (i, x, y, j)))
            .map(|(i, x, y, j)| {
                let out = if i % 4 == lean {
                    1000.0 * f64::from(j)
                } else {
                    0.0
                };
                [x + out, y, f64::from(j)]
            })
            .collect();
        let n = NurbsSurface::new(along, across, Net::new(5, 3, points).unwrap(), None)
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
        Surface::Nurbs(std::sync::Arc::new(n))
    }

    #[test]
    fn a_face_box_past_a_periodic_nets_cut_is_enclosed_whole() {
        // The other face 1e-6 above the rim plane z = 0: the true crossing runs 1.4e-3 off
        // the rim at the leaning column. The face boxes reach it only past the cut.
        let above = plane_at([0.0, 0.0, 1e-6], [0.0, 0.0, 1.0]);
        let big = Extent2d::from_bounds(-1e4, -1e4, 1e4, 1e4).unwrap();
        let reach = 2e-5;
        let past_cut = Extent2d::from_bounds(0.5, 0.0, 1.3, 1.0).unwrap();
        assert_eq!(stands_clear(&ring(1), &past_cut, &above, big, reach), None);
        let before_cut = Extent2d::from_bounds(-0.3, 0.0, 0.2, 1.0).unwrap();
        assert_eq!(
            stands_clear(&ring(3), &before_cut, &above, big, reach),
            None
        );
        // The control: the lean inside the domain's box was always seen.
        let inside = Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0).unwrap();
        assert_eq!(stands_clear(&ring(1), &inside, &above, big, reach), None);
        // The AR-24/SD7 path reads the same strip: a plane 1e-6 off the rim is no proof
        // past the cut either.
        let crossing =
            |uv: &Extent2d, lean| meets_along(&above, &ring(lean), uv, reach, Contact::Crossing);
        assert!(!matches!(crossing(&past_cut, 1), Tangent::Proved { .. }));
        assert!(!matches!(crossing(&before_cut, 3), Tangent::Proved { .. }));
        // A box wholly on the next copy, away from the lean (at u = 0.5), is read on its own
        // copy and proved: no blanket refusal of a box off the domain.
        let next_copy = Extent2d::from_bounds(1.05, 0.0, 1.2, 1.0).unwrap();
        assert!(stands_clear(&ring(2), &next_copy, &above, big, reach).is_some());
    }

    /// PF2736: a face box straddling the cut of a net periodic along the rim, or a period
    /// or more wide, is read copy for copy: the ring without a lean is proved on both, and
    /// a lean anywhere in the wrapped part is seen (the strip past the bar: not the contact).
    /// Before, both boxes were refused (the enclosure of a box across the cut) and the other
    /// rims' refutations made the stated fact a false one.
    #[test]
    fn a_face_box_across_a_periodic_nets_cut_or_a_period_wide_is_decided() {
        let above = plane_at([0.0, 0.0, 1e-6], [0.0, 0.0, 1.0]);
        let big = Extent2d::from_bounds(-1e4, -1e4, 1e4, 1e4).unwrap();
        let reach = 2e-5;
        // No column leans (4 is no index mod 4).
        let upright = 4;
        let crossing =
            |uv: &Extent2d, lean| meets_along(&above, &ring(lean), uv, reach, Contact::Crossing);
        let straddling = Extent2d::from_bounds(-0.2, 0.0, 0.2, 1.0).unwrap();
        let period_wide = Extent2d::from_bounds(-0.4, 0.0, 0.7, 1.0).unwrap();
        let twice = Extent2d::from_bounds(-1.5, 0.0, 1.5, 1.0).unwrap();
        for uv in [&straddling, &period_wide, &twice] {
            let Tangent::Proved { delta } = crossing(uv, upright) else {
                panic!("{uv:?}: {:?}", crossing(uv, upright));
            };
            // |S_v| about 2 over a strip about 1e-6 wide.
            assert!(
                delta > 1e-6 && delta <= 0.25 * reach,
                "{uv:?}: delta {delta}"
            );
            assert!(stands_clear(&ring(upright), uv, &above, big, reach).is_some());
        }
        // The lean at u = 0.75, on the copy before the cut: seen in the straddling box.
        assert_eq!(crossing(&straddling, 3), Tangent::Not);
        assert_eq!(crossing(&sa_review_past_cut(), 1), Tangent::Not);
        // Every lean is inside a box a period or more wide, the cut's column too.
        for lean in 0..4 {
            assert_eq!(crossing(&period_wide, lean), Tangent::Not, "lean {lean}");
            assert_eq!(crossing(&twice, lean), Tangent::Not, "lean {lean}");
        }
        // A lean whose column's support (u in [0.25, 0.75]) misses the box leaves it proved.
        assert!(matches!(crossing(&straddling, 2), Tangent::Proved { .. }));
    }

    /// sa-review-1's box past the cut: u in [0.5, 1.3].
    fn sa_review_past_cut() -> Extent2d {
        Extent2d::from_bounds(0.5, 0.0, 1.3, 1.0).unwrap()
    }

    /// PF2736: a rim that stands as the contact but whose partial across is not enclosed
    /// over the strip (a rational form over the whole face not proved positive) is no
    /// proof, even where every other rim is refuted: the stated fact is unsupported, not
    /// false. Degree 9 along `u` with weights 1000 at the ends and 0.001 between (the
    /// enclosure tests' `weights_not_proved_positive`), degree 2 across, rows at z = 0, 1, 2.
    #[test]
    fn a_rim_whose_partial_is_not_enclosed_is_no_proof_not_a_false_fact() {
        let along = KnotVector::new(9, [vec![0.0; 10], vec![1.0; 10]].concat()).unwrap();
        let across = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points: Vec<[f64; 3]> = (0..10_u8)
            .flat_map(|i| (0..3_u8).map(move |j| [f64::from(i), f64::from(j), f64::from(j)]))
            .collect();
        let weights: Vec<f64> = (0..10)
            .flat_map(|i| {
                let w = if i == 0 || i == 9 { 1000.0 } else { 0.001 };
                [w; 3]
            })
            .collect();
        let n = Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(
                along,
                across,
                Net::new(10, 3, points).unwrap(),
                Some(Net::new(10, 3, weights).unwrap()),
            )
            .unwrap(),
        ));
        assert_eq!(
            meets_along(&plane(0.0), &n, &whole(), REACH, Contact::Crossing),
            Tangent::NoProof
        );
        // A narrow face box along the rim is enclosed, and proved.
        let narrow = Extent2d::from_bounds(0.5, 0.0, 0.5, 1.0).unwrap();
        assert!(nil(meets_along(
            &plane(0.0),
            &n,
            &narrow,
            REACH,
            Contact::Crossing
        )));
    }

    /// The ring of degree 1 along (period 0.7) and degree 1 across: row 0 at z = -e (the
    /// rim, a rounding below the plane z = 0), row 1 = row 0 + (0, -1, 1 + e); the end
    /// column's row 1 moved by `gap` in -y (closed only to the stated scale).
    fn ring_of_period_0_7(e: f64, gap: f64) -> NurbsSurface<3> {
        use scx_nurbs_surface::ParamAxis;
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.175, 0.35, 0.525, 0.7, 0.7]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let cols = [(5.0, 0.0), (10.0, 0.0), (5.0, 10.0), (0.0, 0.0), (5.0, 0.0)];
        let mut points = Vec::new();
        for (i, &(x, y)) in cols.iter().enumerate() {
            let g = if i == 4 { gap } else { 0.0 };
            points.push([x, y, -e]);
            points.push([x, y - 1.0 - g, 1.0]);
        }
        NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None)
            .unwrap()
            .with_stated_period(ParamAxis::U)
            .unwrap()
    }

    /// PF2736 review (oc-review-1): a face box starting 1.8e-16 below copy 5's cut of a ring
    /// closed only to its stated scale (where lo / 0.7 rounds to 5). With the end side of
    /// the box dropped, the crossing was Proved with a bar the face's own common point at
    /// u = lo passed by 4.8e-8 of it. Whatever comes back, a proof must hold that point.
    #[test]
    fn a_box_just_below_a_copys_cut_proves_no_strip_its_face_passes() {
        use scx_nurbs::Approach;
        let n = ring_of_period_0_7(1e-9, 1e-7);
        let s = Surface::Nurbs(std::sync::Arc::new(n.clone()));
        let lo = 3.499_999_999_999_999_6_f64;
        assert!(lo < 3.5 && (lo / 0.7).floor() == 5.0);
        let uv = Extent2d::from_bounds(lo, 0.0, 3.6, 1.0).unwrap();
        // The face meets the plane at u = lo (read on the end side, as the evaluator reads
        // it) where the ruled column crosses z = 0; its distance from the rim there.
        let a = [Approach::Above, Approach::Above];
        let at = |p: [f64; 2]| n.point(p, a).unwrap();
        let (rim, top) = (at([lo, 0.0]), at([lo, 1.0]));
        let hit = at([lo, -rim[2] / (top[2] - rim[2])]);
        let dist = (0..3)
            .map(|c| (hit[c] - rim[c]) * (hit[c] - rim[c]))
            .sum::<f64>()
            .sqrt();
        // Bars a little above and below the true distance (a wide bar first gives the
        // scale): no proof may come back with a bar the face passes.
        let Tangent::Proved { delta } = meets_along(&plane(0.0), &s, &uv, 1.0, Contact::Crossing)
        else {
            panic!("no proof at a wide bar");
        };
        for reach in [
            4.0 * delta * (1.0 + 1e-9),
            4.0 * dist * (1.0 - 1e-9),
            4.0 * dist,
        ] {
            let got = meets_along(&plane(0.0), &s, &uv, reach, Contact::Crossing);
            assert!(
                !(matches!(got, Tangent::Proved { .. }) && dist > 0.25 * reach),
                "Proved {got:?} with bar {:e}, but the face meets the plane at u = {lo:?} \
                 {dist:e} from the rim",
                0.25 * reach
            );
        }
    }
}
