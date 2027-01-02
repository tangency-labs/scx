// Written for solidcorex. Apache-2.0.
//! The convexity certificate of an order-2 fill at a corner of one convexity (PF911; the pin's
//! `blend_setback/certify.rs`, `sm_SbFundamentals`, `sm_SbSidesOnPlanes` and
//! `sm_SbCertifiedConvex`, and the axis of its `blend_setback.rs` `fill_hole_with`).
//!
//! **What it proves.** For a patch `S = H / w` of homogeneous net `H = (x w, y w, z w, w)`,
//! `l = det(H, Hu, Hv, Huu)`, `m = det(H, Hu, Hv, Huv)` and `n = det(H, Hu, Hv, Hvv)` are
//! `-w^4 (S_u x S_v) . S_..`, the second fundamental form times a positive factor, and
//! `o = det(H, Hu, Hv, (e, 0))` is `-w^3 (S_u x S_v) . e`. Where `o` has one sign `s` over the
//! patch, `s l >= 0`, `s n >= 0` and `l n - m^2 >= 0` make the form semidefinite on the side
//! of `e`: the patch bends one way, away from `e`. Each is decided from Bernstein coefficients
//! on pieces halved each way up to [`DEPTH`] times, to `1e-12` of the polynomial's largest
//! coefficient or the bound of its own rounding where that is larger ([`Bounded::nonneg`]): a
//! decision inside its own rounding is no certificate.
//!
//! **The axis.** `e` is the faces' outward normals summed, into the material at a convex corner
//! and out of it at a concave one; a corner whose rounds' sections lie on both sides of their
//! faces has no axis and asks no shape ([`axis`]).
//!
//! **Sides on planes.** A setback patch's side whose first two columns lie on its face's plane
//! (to [`PLANE_SIDE_ROUNDING`] of their size, the construction's own rounding) has the plane's
//! normal along it, so `l` and `m` vanish there identically: their coefficients on that side
//! are set to 0 rather than read from rounding ([`sides_on_planes`]).
//!
//! **At a sharp edge's end (row `PF8521`).** A setback patch whose section is one point `C*`
//! and whose second row lies on the edge's line through it is `S = C* + f(u, v) c + u^2 Q(u, v)`,
//! `f` of order `u`, `c` the edge's direction. So `S_u x S_v` is of order `u^2` and `l`, `m`, `n`
//! and `o` are of order [`POINT_ORDERS`] in `u` whatever `Q` is: each is that power of `u` times
//! a polynomial, and the form is semidefinite for `u > 0` just where the one of the quotients
//! is (its second direction stretched by `u`). The quotients are what is decided there
//! ([`off_point`]): undivided, `m^2` and `l n` fall off alike and no fixed direction bounds the form.
//!
//! The algebra is the pin's, operation for operation ([`Bernstein2::det4_minors`],
//! [`Bernstein2::det4_along`], [`Bernstein2::mul`]); the one difference is that the binomials
//! of a product past `2^53` are Pascal's sums (scx-algo's one table) where the pin multiplies
//! them out, so a product of degree above 56 may differ in its last bits.

use scx_algo::bernstein::{Bernstein2, Bounded, Nonneg, binomial};
use scx_num::vector3d::{Point3, Vec3};

use super::{FillSide, HomNet, Work, algebra};
use crate::fill::FillError;

/// How many times a piece is halved each way (the pin's call, `certified_convex(.., 6)`).
const DEPTH: usize = 6;

/// The construction's rounding a side's columns may stand off its plane, relative to
/// `1 + |x| + |face point|` (the pin's `PLANE_SIDE_ROUNDING`, #13775).
const PLANE_SIDE_ROUNDING: f64 = 1.0e-14;

/// The certificate's axis (module docs): the faces' outward normals summed, negated at a
/// corner whose every round's section middle lies inside its first face; unnegated where every
/// one lies outside; `None` for a corner of both, or a sum of no direction. A sharp edge's
/// point ([`FillSide::section`]) has no middle and says nothing.
pub(crate) fn axis(sides: &[FillSide]) -> Option<Vec3> {
    let mut sum = Vec3::ZERO;
    let mut convex = None;
    for side in sides {
        sum += side.face.normal;
        if side.section.len() == 1 {
            continue;
        }
        let q = side.section.len().checked_sub(1)?;
        // 2^-q, exact
        let half = (0..q).fold(1.0, |h, _| h * 0.5);
        let mut mid = [0.0; 4];
        for (c, h) in side.section.iter().enumerate() {
            let s = binomial(q, c) * half;
            for (m, x) in mid.iter_mut().zip(h) {
                *m += s * x;
            }
        }
        let [x, y, z, w] = mid;
        let inside = side.face.distance(Point3::new(x / w, y / w, z / w)) < 0.0;
        if convex.is_some_and(|c| c != inside) {
            return None;
        }
        convex = Some(inside);
    }
    let sum = if convex? { -sum } else { sum };
    sum.normalized().map(scx_num::math::UnitVec3::as_vec)
}

/// The powers of `u` that `l`, `m`, `n` and `o` have as factors on a setback patch that ends in
/// a sharp edge's point (module docs).
pub(crate) const POINT_ORDERS: [usize; 4] = [2, 3, 4, 2];

/// `f` over `u^k`, where `f` has that factor (module docs), and the largest coefficient left
/// out: those of its first `k` rows, 0 but for the rounding `f` was made with.
pub(crate) fn off_point(f: &Bernstein2, k: usize) -> Result<(Bernstein2, f64), FillError> {
    let (p, q) = f.degrees();
    if p < k {
        // no such factor but in 0
        return Ok((Bernstein2::constant(0.0), f.max_abs_coefficient()));
    }
    let (zero, rest) = f
        .coefficients()
        .split_at_checked(k * (q + 1))
        .ok_or(crate::fill::defect("a net's factor"))?;
    let left = zero.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    // B_i^p = u^k B_(i-k)^(p-k) C(p, i) / C(p - k, i - k)
    let c = rest
        .chunks(q + 1)
        .enumerate()
        .flat_map(|(i, row)| {
            let s = binomial(p, i + k) / binomial(p - k, i);
            row.iter().map(move |x| x * s)
        })
        .collect();
    let f = Bernstein2::new(p - k, q, c).map_err(algebra)?;
    Ok((f, left))
}

/// [`off_point`] with its bound; `None` where the rows left out are more than rounding.
fn bounded_off_point(f: &Bounded, k: usize) -> Result<Option<Bounded>, FillError> {
    let (p, _) = f.f.degrees();
    let (g, left) = off_point(&f.f, k)?;
    let within = left <= (1.0e-12 * f.f.max_abs_coefficient()).max(f.err);
    // the largest factor is the first row's, C(p, k); its products round once
    let err = f.err * binomial(p, k.min(p)) + 4.0 * f64::EPSILON * g.max_abs_coefficient();
    Ok(within.then_some(Bounded { f: g, err }))
}

/// For each net of the fill of `sides` (the setback patches, then the interior parts), whether
/// its side `v = 0` and its side `v = 1` lie on their faces' planes with their cross
/// derivatives: two flags a net, set only for a setback patch whose first (last) two columns
/// all lie on the plane of `sides[m]` (`sides[m + 1]`) to [`PLANE_SIDE_ROUNDING`].
pub(crate) fn sides_on_planes(sides: &[FillSide], nets: &[HomNet]) -> Vec<bool> {
    let mut on = vec![false; 2 * nets.len()];
    let next = sides.iter().cycle().skip(1);
    for (m, ((side, after), net)) in sides.iter().zip(next).zip(nets).enumerate() {
        if net.q < 1 {
            continue;
        }
        for (e, face) in [side.face, after.face].into_iter().enumerate() {
            let mut is_on = true;
            'rows: for i in 0..=net.p {
                for jj in 0..2 {
                    let j = if e == 0 { jj } else { net.q - jj };
                    let Some(&[x, y, z, w]) = net.pts.get(i * (net.q + 1) + j) else {
                        is_on = false;
                        break 'rows;
                    };
                    if w == 0.0 || w.is_nan() {
                        is_on = false;
                        break 'rows;
                    }
                    let x = Vec3::new(x / w, y / w, z / w);
                    let o = face.point - Point3::ORIGIN;
                    let scale = 1.0 + x.length() + o.length();
                    is_on = (x - o).dot(face.normal).abs() <= PLANE_SIDE_ROUNDING * scale;
                    if !is_on {
                        break 'rows;
                    }
                }
            }
            if let Some(slot) = on.get_mut(2 * m + e) {
                *slot = is_on;
            }
        }
    }
    on
}

/// `l`, `m`, `n` and `o` of a net about `e` (module docs; the pin's `sm_SbFundamentals`): the
/// minors of `H, Hu, Hv` once, then each determinant along its last row, each with the bound
/// of its rounding ([`Bounded`]; the polynomials are the pin's bit for bit).
pub(crate) fn fundamentals(net: &HomNet, e: Vec3) -> Result<[Bounded; 4], FillError> {
    let (x, w) = net.polynomials()?;
    let h = [x.x, x.y, x.z, w].map(Bounded::exact);
    let du = |r: &[Bounded; 4]| r.each_ref().map(Bounded::deriv_u);
    let dv = |r: &[Bounded; 4]| r.each_ref().map(Bounded::deriv_v);
    let (hu, hv) = (du(&h), dv(&h));
    let (huu, huv, hvv) = (du(&hu), dv(&hu), dv(&hv));
    let one = [e.x, e.y, e.z, 0.0].map(|c| Bounded::exact(Bernstein2::constant(c)));
    let minors = Bounded::det4_minors([&h, &hu, &hv]).map_err(algebra)?;
    let along =
        |[a, b, c, d]: &[Bounded; 4]| Bounded::det4_along([a, b, c, d], &minors).map_err(algebra);
    Ok([along(&huu)?, along(&huv)?, along(&hvv)?, along(&one)?])
}

/// Whether every net of the fill is certified to bend one way, away from `e` (module docs; the
/// pin's `sm_SbCertifiedConvex`), `plane_sides` marking the sides on planes
/// ([`sides_on_planes`]). Each net is one unit of `work`.
pub(crate) fn certified_convex(
    nets: &[HomNet],
    plane_sides: &[bool],
    e: Vec3,
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    certified_convex_ending(nets, plane_sides, &[], e, work)
}

/// [`certified_convex`] of a fill some of whose setback patches (`points`, by net) end in a
/// sharp edge's point (module docs).
pub(crate) fn certified_convex_ending(
    nets: &[HomNet],
    plane_sides: &[bool],
    points: &[bool],
    e: Vec3,
    work: &mut Work<'_>,
) -> Result<bool, FillError> {
    for (p, net) in nets.iter().enumerate() {
        work.unit()?;
        let [mut l, mut m, mut n, mut o] = fundamentals(net, e)?;
        for side in 0..2 {
            if !plane_sides.get(2 * p + side).copied().unwrap_or(false) {
                continue;
            }
            // a side on its plane: the normal is the plane's along it, so l = m = 0 there
            for t in [&mut l, &mut m] {
                *t = zero_column(t, side == 1)?;
            }
        }
        if points.get(p).copied().unwrap_or(false) {
            for (t, k) in [&mut l, &mut m, &mut n, &mut o]
                .into_iter()
                .zip(POINT_ORDERS)
            {
                let Some(off) = bounded_off_point(t, k)? else {
                    return Ok(false);
                };
                *t = off;
            }
        }
        let scale = o.f.max_abs_coefficient();
        let sign = if o.nonneg(1.0e-12 * scale, DEPTH) == Nonneg::Proved {
            1.0
        } else if o.scale(-1.0).nonneg(1.0e-12 * scale, DEPTH) == Nonneg::Proved {
            -1.0
        } else {
            return Ok(false);
        };
        for check in [l.scale(sign), n.scale(sign)] {
            let eps = 1.0e-12 * check.f.max_abs_coefficient();
            if check.nonneg(eps, DEPTH) != Nonneg::Proved {
                return Ok(false);
            }
        }
        let disc = l
            .mul(&n)
            .and_then(|ln| ln.add_scaled(&m.mul(&m)?, -1.0))
            .map_err(algebra)?;
        let eps = 1.0e-12 * disc.f.max_abs_coefficient();
        if disc.nonneg(eps, DEPTH) != Nonneg::Proved {
            return Ok(false);
        }
    }
    Ok(true)
}

/// `f` with its coefficients on the side `v = 0` (or `v = 1` where `last`) set to 0, where
/// they are 0 exactly: its bound still holds.
fn zero_column(f: &Bounded, last: bool) -> Result<Bounded, FillError> {
    let (p, q) = f.f.degrees();
    let mut c = f.f.coefficients().to_vec();
    for row in c.chunks_mut(q + 1) {
        let slot = if last {
            row.last_mut()
        } else {
            row.first_mut()
        };
        if let Some(x) = slot {
            *x = 0.0;
        }
    }
    let zeroed = Bernstein2::new(p, q, c).map_err(algebra)?;
    Ok(Bounded {
        f: zeroed,
        err: f.err,
    })
}

#[cfg(test)]
mod tests;
