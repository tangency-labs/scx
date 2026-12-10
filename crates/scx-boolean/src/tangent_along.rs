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
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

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
    let mut any_shape = false;
    for axis in [ParamAxis::U, ParamAxis::V] {
        for high in [false, true] {
            match side(plane, net, uv, axis, high, reach, contact) {
                Tangent::Proved { delta } => return Tangent::Proved { delta },
                Tangent::Not => any_shape = true,
                Tangent::NoProof => {}
            }
        }
    }
    if any_shape {
        Tangent::Not
    } else {
        Tangent::NoProof
    }
}

/// The proof for the rim where the parameter `axis` crosses (the index across) is at its
/// least (`high` false) or greatest.
fn side(
    plane: &Plane,
    net: &NurbsSurface<3>,
    uv: &Extent2d,
    axis: ParamAxis,
    high: bool,
    reach: f64,
    contact: Contact,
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
    let frame = plane.frame();
    let (o, z) = (frame.origin(), *frame.z());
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
    let bound = Ivl::from(e) / (Ivl::from(m) * Ivl::from(ratio));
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
    let along = Ivl::new(alo.max(dlo), ahi.min(dhi));
    if along.lo.is_nan() || along.hi.is_nan() || along.lo > along.hi {
        return Tangent::Not;
    }
    let b = match axis {
        ParamAxis::U => [strip, along],
        ParamAxis::V => [along, strip],
    };
    let Ok(jet) = net.partials_over::<1>(b, 0, About::Middle) else {
        return Tangent::NoProof;
    };
    let partial = match axis {
        ParamAxis::U => jet.get(1, 0),
        ParamAxis::V => jet.get(0, 1),
    };
    let Some(s) = partial else {
        return Tangent::NoProof;
    };
    let speed = Vec3::new(s[0], s[1], s[2]).norm().hi;
    let delta = (Ivl::from(width) * Ivl::from(speed)).hi;
    if delta.is_finite() && delta <= 0.25 * reach {
        Tangent::Proved { delta }
    } else {
        Tangent::Not
    }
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
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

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
}
