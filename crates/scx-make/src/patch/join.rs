// Written for solidcorex. Apache-2.0.
//! The tangency across an n-sided patch's inner side, proved: the Bernstein coefficients of
//! the normals' cross product along the side where each piece is a whole span of both
//! patches, a second-order Taylor form of it by interval enclosures elsewhere.

use core::cmp::Ordering;

use scx_algo::bernstein::{Bernstein2, Bounded, Bounded3, Half, Poly3};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::jet::SurfaceJet;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, BernsteinForm, NurbsSurface, ParamAxis};

use super::rolling::Rolling;
use super::{Neighbour, PatchError, Tangency};

/// The angle (radians) within which two faces' normals across an inner side are tangent:
/// the parallel angle, half a degree ([`scx_num::consts::PARALLEL_ANGLE_RAD`]).
pub const G1_ANGLE: f64 = scx_num::consts::PARALLEL_ANGLE_RAD;

/// How many times a piece of the side is halved before its enclosure is given up.
const MAX_DEPTH: u32 = 10;

/// A piece of the side under proof: `[a, b]` of `t`, halved `depth` times, with the two
/// normals' exact polynomial forms over it where it has them ([`exact_normals`]).
struct Piece {
    a: f64,
    b: f64,
    depth: u32,
    normals: Option<[Bounded3; 2]>,
}

/// The tangency across the side `this(0, t) = before(1 - t, 1)`, `t` in `[0, 1]`: the side
/// cut at both patches' knots and each piece's sine of the normals' angle bounded, from
/// the Bernstein coefficients of the normals' cross product where the piece is a whole
/// span of both patches whose ends map exactly ([`bernstein_bound`]), otherwise by a
/// second-order Taylor form ([`certify`]); a piece whose bound is past [`G1_ANGLE`] is
/// halved, at most [`MAX_DEPTH`] times. Each piece is one unit of `budget` and polls
/// `stop`; the normals' angle at its middle is measured first, and one past [`G1_ANGLE`]
/// ends the search as [`Tangency::Unproven`].
pub(super) fn tangency(
    this: &NurbsSurface<3>,
    before: &NurbsSurface<3>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Tangency, PatchError> {
    let mut cuts: Vec<f64> = vec![0.0, 1.0];
    cuts.extend(this.knots(ParamAxis::V).iter().copied());
    cuts.extend(before.knots(ParamAxis::U).iter().map(|&k| 1.0 - k));
    cuts.retain(|&t| (0.0..=1.0).contains(&t));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut pieces = Vec::with_capacity(cuts.len());
    for w in cuts.windows(2).rev() {
        if let [a, b] = *w
            && a < b
        {
            pieces.push(Piece {
                a,
                b,
                depth: 0,
                normals: exact_normals(this, before, a, b)?,
            });
        }
    }
    let (mut proved, mut sampled, mut open) = (0.0_f64, 0.0_f64, false);
    while let Some(Piece {
        a,
        b,
        depth,
        normals,
    }) = pieces.pop()
    {
        budget.charge(1).map_err(PatchError::Exhausted)?;
        if stop.is_set() {
            return Err(PatchError::Stopped);
        }
        let m = 0.5 * (a + b);
        let at = measured(this, before, m)?;
        sampled = sampled.max(at);
        if at > G1_ANGLE {
            return Ok(Tangency::Unproven { sampled });
        }
        let bound = match &normals {
            Some([p, q]) => bernstein_bound(p, q)?,
            None => certify(this, before, a, b)?,
        };
        match bound {
            Some(angle) if angle <= G1_ANGLE => proved = proved.max(angle),
            _ if depth < MAX_DEPTH && a < m && m < b => {
                let (lower, upper) = match normals {
                    Some([p, q]) => {
                        let [pl, pu] = halves(&p);
                        let [ql, qu] = halves(&q);
                        (Some([pl, ql]), Some([pu, qu]))
                    }
                    None => (None, None),
                };
                pieces.push(Piece {
                    a: m,
                    b,
                    depth: depth + 1,
                    normals: upper,
                });
                pieces.push(Piece {
                    a,
                    b: m,
                    depth: depth + 1,
                    normals: lower,
                });
            }
            _ => open = true,
        }
    }
    Ok(if open {
        Tangency::Unproven { sampled }
    } else {
        Tangency::Within { angle: proved }
    })
}

/// What a patch's outer side is proved tangent to, along one half of the side.
#[derive(Clone, Copy)]
pub(super) enum Beside<'a> {
    /// A neighbour whose normal is read at the patch's own point: any but a ball.
    Kind(&'a Neighbour),
    /// A ball's field along the side as given, the half's parameter `s` standing for `from + s / 2`
    /// of the side's.
    Rolling {
        /// The field.
        field: &'a Rolling,
        /// Where the half starts, 0 or 1/2.
        from: f64,
    },
}

/// The tangency along an outer side of `patch` (its `Bottom`, `t = 0` over `s`, or its
/// `Right`, `s = 1` over `t`) to `neighbour`, against the neighbour's normal (negated where
/// `flipped`): the side cut at the patch's knots and each piece, a whole span along it and
/// the span next to it across, bounded from the Bernstein coefficients of the patch's normal
/// and the neighbour's closed-form normal at the patch's own point ([`neighbour_normal`])
/// ([`bernstein_bound`]); a piece past [`G1_ANGLE`] is halved, at most [`MAX_DEPTH`] times.
/// Each piece is one unit of `budget` and polls `stop`; the angle at its middle is measured
/// first, and one past [`G1_ANGLE`] ends the search as [`Tangency::Unproven`].
pub(super) fn outer_tangency(
    patch: &NurbsSurface<3>,
    edge: Edge,
    neighbour: Beside<'_>,
    flipped: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Tangency, PatchError> {
    let (along, across, first) = match edge {
        Edge::Bottom => (ParamAxis::U, ParamAxis::V, true),
        Edge::Right => (ParamAxis::V, ParamAxis::U, false),
        Edge::Start | Edge::Top => return Err(super::defect("an outer side's edge")),
    };
    let d = patch.domain();
    let (lo, hi) = match along {
        ParamAxis::U => (d.x_min(), d.x_max()),
        ParamAxis::V => (d.y_min(), d.y_max()),
    };
    let Some([c0, c1]) = end_span(patch, across, first) else {
        return Err(super::defect("an outer side's span across"));
    };
    let mut cuts: Vec<f64> = vec![lo, hi];
    cuts.extend(patch.knots(along).iter().copied());
    cuts.retain(|&t| (lo..=hi).contains(&t));
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let at = |t: f64| match edge {
        Edge::Bottom => [t, c0],
        _ => [c1, t],
    };
    let mut pieces = Vec::with_capacity(cuts.len());
    for w in cuts.windows(2).rev() {
        if let [a, b] = *w
            && a < b
        {
            let boxed = match edge {
                Edge::Bottom => Extent2d::from_bounds(a, c0, b, c1),
                _ => Extent2d::from_bounds(c0, a, c1, b),
            }
            .ok_or(super::defect("a span's box"))?;
            let form = patch.bernstein_over(&boxed).map_err(PatchError::Surface)?;
            let side = edge_form(&form, edge)?;
            let theirs = match neighbour {
                Beside::Kind(nb) => neighbour_normal(nb, &side, flipped)?,
                Beside::Rolling { field, from } => {
                    let n = field.over(from + 0.5 * a, from + 0.5 * b)?;
                    n.map(|c| c.scale(if flipped { -1.0 } else { 1.0 }))
                }
            };
            pieces.push(Piece {
                a,
                b,
                depth: 0,
                normals: Some([side.normal, theirs]),
            });
        }
    }
    let (mut proved, mut sampled, mut open) = (0.0_f64, 0.0_f64, false);
    while let Some(Piece {
        a,
        b,
        depth,
        normals,
    }) = pieces.pop()
    {
        budget.charge(1).map_err(PatchError::Exhausted)?;
        if stop.is_set() {
            return Err(PatchError::Stopped);
        }
        let m = 0.5 * (a + b);
        let measured = measured_outer(patch, at(m), edge, neighbour, flipped)?;
        sampled = sampled.max(measured);
        if measured > G1_ANGLE {
            return Ok(Tangency::Unproven { sampled });
        }
        let Some([p, q]) = normals else {
            return Err(super::defect("an outer piece's normals"));
        };
        match bernstein_bound(&p, &q)? {
            Some(angle) if angle <= G1_ANGLE => proved = proved.max(angle),
            _ if depth < MAX_DEPTH && a < m && m < b => {
                let [pl, pu] = halves(&p);
                let [ql, qu] = halves(&q);
                pieces.push(Piece {
                    a: m,
                    b,
                    depth: depth + 1,
                    normals: Some([pu, qu]),
                });
                pieces.push(Piece {
                    a,
                    b: m,
                    depth: depth + 1,
                    normals: Some([pl, ql]),
                });
            }
            _ => open = true,
        }
    }
    Ok(if open {
        Tangency::Unproven { sampled }
    } else {
        Tangency::Within { angle: proved }
    })
}

/// Whether the patch's normal at `uv`, a point of its side `edge`, faces against
/// `neighbour`'s outward normal at the patch's point there (their dot product negative).
pub(super) fn facing_against(
    patch: &NurbsSurface<3>,
    uv: [f64; 2],
    edge: Edge,
    neighbour: Beside<'_>,
) -> Result<bool, PatchError> {
    let (ours, theirs) = normals_at(patch, uv, edge, neighbour)?;
    Ok(ours.dot(theirs) < 0.0)
}

/// The patch's normal at `uv` and `neighbour`'s outward normal at the patch's point there,
/// a point of the patch's side `edge` (`Bottom` runs in `u`, the others in `v`: a sweep's
/// normal is taken against the side's tangent); a ball's at the given side's own point.
fn normals_at(
    patch: &NurbsSurface<3>,
    uv: [f64; 2],
    edge: Edge,
    neighbour: Beside<'_>,
) -> Result<(Vec3, Vec3), PatchError> {
    let j = patch
        .jet::<1>(uv, [side(uv[0]), side(uv[1])])
        .map_err(PatchError::Surface)?;
    let (Some(p), Some(su), Some(sv)) = (j.get(0, 0), j.get(1, 0), j.get(0, 1)) else {
        return Err(super::defect("a point's partials"));
    };
    let ours = Vec3::from_array(su).cross(Vec3::from_array(sv));
    let along = if edge == Edge::Bottom { uv[0] } else { uv[1] };
    let neighbour = match neighbour {
        Beside::Kind(nb) => nb,
        Beside::Rolling { field, from } => return Ok((ours, field.at(from + 0.5 * along)?)),
    };
    let theirs = match *neighbour {
        Neighbour::Plane { normal } => normal,
        Neighbour::Cylinder { origin, axis } => {
            let y = Vec3::from_array(p) - Vec3::new(origin.x, origin.y, origin.z);
            axis.cross(y.cross(axis))
        }
        Neighbour::Sweep { axis } => {
            let t = if edge == Edge::Bottom { su } else { sv };
            axis.cross(Vec3::from_array(t))
        }
        // `surface_normal` is `Some` for every cone and sphere, so this defect is never
        // reached; the normal is not zero on the side either, which is held off a cone's apex
        // (`PatchUnsupported::ConeApex`) and lies on a sphere away from its centre
        Neighbour::Cone { .. } | Neighbour::Sphere { .. } | Neighbour::Ball { .. } => neighbour
            .normal_on_side(Point3::from_array(p), along)
            .ok_or(super::defect("a curved neighbour's normal"))?,
    };
    Ok((ours, theirs))
}

/// The angle between the patch's normal at `uv` and the neighbour's (negated where
/// `flipped`).
fn measured_outer(
    patch: &NurbsSurface<3>,
    uv: [f64; 2],
    edge: Edge,
    neighbour: Beside<'_>,
    flipped: bool,
) -> Result<f64, PatchError> {
    let (p, q) = normals_at(patch, uv, edge, neighbour)?;
    let q = if flipped { -q } else { q };
    Ok(scx_num::fmath::atan2(p.cross(q).length(), p.dot(q)))
}

/// `neighbour`'s outward normal at the point `X / w` of a patch's side, as a polynomial in
/// the side's variable with its rounding bound, negated where `flipped`: a plane's normal as
/// given, constant; a cylinder's `a x (Y x a)` with `Y = X - w O` (`O` its origin, `a` its
/// axis), `|a|^2 w` times the radial vector from the axis to the point, a positive multiple
/// where `w` is positive (the patch's weights are proved so when it is made). Only exact
/// products and sums of the coordinates, each rounding counted, so the polynomial's direction
/// is the true normal's. A sweep's `a x (w X' - w' X)` (`a x X'` where not rational), `w^2`
/// times `a x S'`, `S'` the side's tangent in its own variable, a positive multiple of the
/// tangent along the side. A ball's is not read here ([`Beside::Rolling`]).
fn neighbour_normal(
    neighbour: &Neighbour,
    side: &EdgeForm,
    flipped: bool,
) -> Result<Bounded3, PatchError> {
    let (x, w) = (&side.point, side.weight.as_ref());
    let constant = |v: Vec3| {
        Poly3::new(
            Bounded::exact(Bernstein2::constant(v.x)),
            Bounded::exact(Bernstein2::constant(v.y)),
            Bounded::exact(Bernstein2::constant(v.z)),
        )
    };
    let sign = if flipped { -1.0 } else { 1.0 };
    let n = match *neighbour {
        Neighbour::Plane { normal } => constant(normal),
        Neighbour::Cylinder { origin, axis } => {
            let o = constant(Vec3::new(origin.x, origin.y, origin.z));
            let wo = match w {
                Some(w) => o.mul_each(w).map_err(bern)?,
                None => o,
            };
            let y = x.sub(&wo).map_err(bern)?;
            let a = constant(axis);
            a.cross(&y.cross(&a).map_err(bern)?).map_err(bern)?
        }
        Neighbour::Sweep { axis } => {
            let t = match (w, side.weight_tangent.as_ref()) {
                (Some(w), Some(wt)) => side
                    .tangent
                    .mul_each(w)
                    .map_err(bern)?
                    .sub(&x.mul_each(wt).map_err(bern)?)
                    .map_err(bern)?,
                _ => side.tangent.clone(),
            };
            constant(axis).cross(&t).map_err(bern)?
        }
        Neighbour::Cone {
            origin,
            axis,
            radius,
            slope,
        } => {
            // Y - ((1 + k^2) (Y . a) + k r w) a, Y = X - w O; the two constants are rounded
            // (two roundings and one), their errors carried into the terms they scale
            let o = constant(Vec3::new(origin.x, origin.y, origin.z));
            let one = Bounded::exact(Bernstein2::constant(1.0));
            let w = w.unwrap_or(&one);
            let wo = o.mul_each(w).map_err(bern)?;
            let kr = slope * radius;
            let mut rw = w.scale(kr);
            rw.err = up(rw.err + gamma(1) * kr.abs() * w.f.max_abs_coefficient());
            let y = x.sub(&wo).map_err(bern)?;
            let a = constant(axis);
            let h = y.dot(&a).map_err(bern)?;
            let c = 1.0 + slope * slope;
            let mut ch = h.scale(c);
            ch.err = up(ch.err + gamma(2) * c * h.f.max_abs_coefficient());
            let along = ch.add(&rw).map_err(bern)?;
            y.sub(&a.mul_each(&along).map_err(bern)?).map_err(bern)?
        }
        Neighbour::Sphere { centre } => {
            let c = constant(Vec3::new(centre.x, centre.y, centre.z));
            let wc = match w {
                Some(w) => c.mul_each(w).map_err(bern)?,
                None => c,
            };
            x.sub(&wc).map_err(bern)?
        }
        // its normal is the given side's, not the patch's ([`Beside::Rolling`])
        Neighbour::Ball { .. } => return Err(super::defect("a ball's field")),
    };
    Ok(n.map(|c| c.scale(sign)))
}

/// The lower and upper halves of a polynomial vector in one variable (de Casteljau at
/// 1/2, its rounding counted).
fn halves(p: &Bounded3) -> [Bounded3; 2] {
    [Half::Lower, Half::Upper].map(|h| p.map(|c| c.quarter(Half::Lower, h)))
}

/// The span `[lo, hi]` of `axis` whose end is `at` (`first`: the first span, starting
/// there; otherwise the last, ending there).
fn end_span(s: &NurbsSurface<3>, axis: ParamAxis, first: bool) -> Option<[f64; 2]> {
    let d = s.domain();
    let (lo, hi) = match axis {
        ParamAxis::U => (d.x_min(), d.x_max()),
        ParamAxis::V => (d.y_min(), d.y_max()),
    };
    let knots = s.knots(axis);
    if first {
        let next = knots.iter().copied().find(|&k| k > lo)?;
        Some([lo, next.min(hi)])
    } else {
        let prev = knots.iter().rev().copied().find(|&k| k < hi)?;
        Some([prev.max(lo), hi])
    }
}

/// `1 - x`, where it is exact.
fn one_minus(x: f64) -> Option<f64> {
    let (r, e) = scx_num::eft::two_sum(1.0, -x);
    (e == 0.0).then_some(r)
}

/// The normals of `this` along `(0, t)` and of `before` along `(1 - t, 1)` over `t` in
/// `[a, b]`, as polynomials in the piece's own parameter with their rounding bounds
/// ([`edge_normal`]), where `[a, b]` is a whole span of `this` in `v` and `[1 - b, 1 - a]`,
/// computed exactly, one of `before` in `u`: there each patch's Bernstein form over the
/// span next to the side is its control points, exact. `None` elsewhere.
fn exact_normals(
    this: &NurbsSurface<3>,
    before: &NurbsSurface<3>,
    a: f64,
    b: f64,
) -> Result<Option<[Bounded3; 2]>, PatchError> {
    let is_span = |s: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64| {
        let k = s.knots(axis);
        k.contains(&lo) && k.contains(&hi) && !k.iter().any(|&x| lo < x && x < hi)
    };
    let (Some(u_lo), Some(u_hi)) = (one_minus(b), one_minus(a)) else {
        return Ok(None);
    };
    if !(is_span(this, ParamAxis::V, a, b) && is_span(before, ParamAxis::U, u_lo, u_hi)) {
        return Ok(None);
    }
    let (Some([s0, s1]), Some([t0, t1])) = (
        end_span(this, ParamAxis::U, true),
        end_span(before, ParamAxis::V, false),
    ) else {
        return Ok(None);
    };
    let boxed = |x0: f64, x1: f64, y0: f64, y1: f64| {
        Extent2d::from_bounds(x0, y0, x1, y1).ok_or(super::defect("a span's box"))
    };
    let p = this
        .bernstein_over(&boxed(s0, s1, a, b)?)
        .map_err(PatchError::Surface)?;
    let q = before
        .bernstein_over(&boxed(u_lo, u_hi, t0, t1)?)
        .map_err(PatchError::Surface)?;
    Ok(Some([
        edge_normal(&p, Edge::Start)?,
        edge_normal(&q, Edge::Top)?,
    ]))
}

/// Which side of a patch piece's unit square a normal is taken along.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Edge {
    /// `s = 0`, in `t`.
    Start,
    /// `t = 1`, in `1 - s`.
    Top,
    /// `t = 0`, in `s`.
    Bottom,
    /// `s = 1`, in `t`.
    Right,
}

/// A patch piece's polynomials along one side of its unit square, in one variable running
/// with the side ([`edge_form`]).
struct EdgeForm {
    /// A positive multiple of the normal ([`edge_normal`]).
    normal: Bounded3,
    /// The homogeneous coordinates `X` (`w P`, or `P`).
    point: Bounded3,
    /// The weight `w`, for a rational piece.
    weight: Option<Bounded>,
    /// The derivative `X'` of the homogeneous coordinates along the side (`Bottom`, `Right`
    /// only: `Start` and `Top` are taken for their normals).
    tangent: Bounded3,
    /// The weight's derivative `w'` along the side, for a rational piece.
    weight_tangent: Option<Bounded>,
}

/// The polynomial `w X_u x X_v + w_v X x X_u + w_u X_v x X` (`X` the homogeneous
/// coordinates, `w` the weight) along `edge` of `form`, a positive multiple of the normal
/// `S_u x S_v` of `S = X / w` (the cross product of `w X_u - w_u X` and `w X_v - w_v X` is `w`
/// times it), in one variable running with the side's `t`: along `Start` it is `t`, along
/// `Top` the coefficients are reversed, `1 - s`. Each derivative is of the unit square's
/// parameters, positive multiples of the patch's, so the direction is the normal's.
fn edge_normal(form: &BernsteinForm<3>, edge: Edge) -> Result<Bounded3, PatchError> {
    Ok(edge_form(form, edge)?.normal)
}

/// [`edge_normal`] along `edge`, with the side's homogeneous coordinates and weight (in the
/// same variable; `Top` is only taken for its normal, so its others are not reversed).
fn edge_form(form: &BernsteinForm<3>, edge: Edge) -> Result<EdgeForm, PatchError> {
    let (p, q) = form.degrees();
    // The value and the cross derivative along the edge, as polynomials in one variable.
    let along = |c: &Bernstein2| -> Result<[Bounded; 3], PatchError> {
        let k = c.coefficients();
        let pick = |at: &dyn Fn(usize) -> usize, len: usize| -> Result<Bernstein2, PatchError> {
            let v: Option<Vec<f64>> = (0..len).map(|i| k.get(at(i)).copied()).collect();
            Bernstein2::new(
                0,
                len - 1,
                v.ok_or(super::defect("an edge's coefficients"))?,
            )
            .map_err(|_| super::defect("an edge's polynomial"))
        };
        // The edge's row, the row next to it and the degree across; whether the row next
        // to it lies after the edge in the parameter across.
        let (edge0, edge1, n, inward_after) = match edge {
            Edge::Start => (pick(&|j| j, q + 1)?, pick(&|j| q + 1 + j, q + 1)?, p, true),
            Edge::Top => (
                pick(&|i| i * (q + 1) + q, p + 1)?,
                pick(&|i| (i * (q + 1) + q).wrapping_sub(1), p + 1)?,
                q,
                false,
            ),
            Edge::Bottom => (
                pick(&|i| i * (q + 1), p + 1)?,
                pick(&|i| i * (q + 1) + 1, p + 1)?,
                q,
                true,
            ),
            Edge::Right => (
                pick(&|j| p * (q + 1) + j, q + 1)?,
                pick(&|j| (p * (q + 1) + j).wrapping_sub(q + 1), q + 1)?,
                p,
                false,
            ),
        };
        let value = Bounded::exact(edge0.clone());
        let tangent = value.deriv_v();
        // Across: n (edge1 - edge0) where the next row is after the edge (`Start`,
        // `Bottom`); where the edge is the last row, n (edge0 - edge1).
        let across = if inward_after {
            Bounded::exact(edge1).sub(&value).map_err(bern)?
        } else {
            value.sub(&Bounded::exact(edge1)).map_err(bern)?
        };
        #[allow(clippy::cast_precision_loss)] // a degree, at most `MAX_DEGREE`
        let across = across.scale(n as f64);
        Ok([value, tangent, across])
    };
    if p == 0 || q == 0 {
        return Err(super::defect("a patch of degree 0"));
    }
    let coords = form.coordinates();
    let (Some(cx), Some(cy), Some(cz)) = (coords.first(), coords.get(1), coords.get(2)) else {
        return Err(super::defect("a patch's coordinates"));
    };
    let [xx, xt, xa] = along(cx)?;
    let [yx, yt, ya] = along(cy)?;
    let [zx, zt, za] = along(cz)?;
    let x = Poly3::new(xx, yx, zx);
    let tangent = Poly3::new(xt, yt, zt);
    let across = Poly3::new(xa, ya, za);
    // The patch's (X_u, X_v): the edges at fixed s run along v, the others along u.
    let u_across = matches!(edge, Edge::Start | Edge::Right);
    let (xu, xv) = if u_across {
        (across, tangent)
    } else {
        (tangent, across)
    };
    let mut n = xu.cross(&xv).map_err(bern)?;
    let (mut weight, mut weight_tangent) = (None, None);
    if let Some(w) = form.weight() {
        let [w0, wt, wa] = along(w)?;
        let (wu, wv) = if u_across { (wa, wt) } else { (wt, wa) };
        n = n.mul_each(&w0).map_err(bern)?;
        n = add3(
            &n,
            &x.cross(&xu).map_err(bern)?.mul_each(&wv).map_err(bern)?,
        )?;
        n = add3(
            &n,
            &xv.cross(&x).map_err(bern)?.mul_each(&wu).map_err(bern)?,
        )?;
        weight = Some(w0);
        weight_tangent = Some(if u_across { wv } else { wu });
    }
    let normal = match edge {
        Edge::Top => Poly3::new(reversed(&n.x)?, reversed(&n.y)?, reversed(&n.z)?),
        _ => n,
    };
    Ok(EdgeForm {
        normal,
        point: x,
        weight,
        tangent: if u_across { xv } else { xu },
        weight_tangent,
    })
}

/// A polynomial in one variable `s` as one in `1 - s`: the coefficients reversed, exactly.
fn reversed(c: &Bounded) -> Result<Bounded, PatchError> {
    let mut k = c.f.coefficients().to_vec();
    k.reverse();
    let (du, dv) = c.f.degrees();
    Ok(Bounded {
        f: Bernstein2::new(du, dv, k).map_err(bern)?,
        err: c.err,
    })
}

/// `a + b`, componentwise.
fn add3(a: &Bounded3, b: &Bounded3) -> Result<Bounded3, PatchError> {
    Ok(Poly3::new(
        a.x.add(&b.x).map_err(bern)?,
        a.y.add(&b.y).map_err(bern)?,
        a.z.add(&b.z).map_err(bern)?,
    ))
}

/// A Bernstein operation's refusal: only a degree past its bound or mismatched sizes, neither
/// of which these forms reach. A patch is of degree at most [`scx_nurbs::MAX_DEGREE`] (31) each
/// way, so an edge's normal is of degree at most `3 * 31 - 1 = 92` (the rational form's
/// `w (X_u x X_v)` and its two weight terms) and every product in [`edge_form`] and
/// [`neighbour_normal`] stays within [`scx_algo::bernstein::MAX_DEGREE`] (128); the two
/// normals' products in [`bernstein_bound`], to degree 184, are taken wide (up to
/// [`scx_algo::bernstein::MAX_WIDE_DEGREE`], 512).
fn bern(_: scx_num::NumError) -> PatchError {
    super::defect("a Bernstein operation")
}

/// `x` raised past a few roundings of nonnegative terms and past underflow.
fn up(x: f64) -> f64 {
    x * (1.0 + gamma(16)) + f64::MIN_POSITIVE
}

/// `x` lowered past a few roundings, for a lower bound of a positive quantity.
fn down(x: f64) -> f64 {
    x * (1.0 - gamma(16)) - f64::MIN_POSITIVE
}

/// A bound of the angle between `p` and `q` at every point of the piece, from the Bernstein
/// coefficients: `|p x q|` is at most the length of the vector of its components' largest
/// coefficient magnitudes (each widened by its rounding bound), `|p|^2` and `|q|^2` at least
/// their least coefficients (narrowed by theirs), and `p . q` must be positive. `None`
/// where those do not prove it below a right angle. Where the two normals are parallel
/// (G1) the cross product's coefficients are roundings, so one piece proves an angle near
/// rounding.
fn bernstein_bound(p: &Bounded3, q: &Bounded3) -> Result<Option<f64>, PatchError> {
    let lower = |b: &Bounded| down(b.f.min_coefficient() - up(b.err));
    if lower(&p.dot_wide(q).map_err(bern)?).partial_cmp(&0.0) != Some(Ordering::Greater) {
        return Ok(None);
    }
    let (pp, qq) = (
        lower(&p.dot_wide(p).map_err(bern)?),
        lower(&q.dot_wide(q).map_err(bern)?),
    );
    if !(pp > 0.0 && qq > 0.0) {
        return Ok(None);
    }
    let f = p.cross_wide(q).map_err(bern)?;
    let mut sum = 0.0;
    for c in [&f.x, &f.y, &f.z] {
        if !c.is_finite() {
            return Ok(None);
        }
        let m = up(c.f.max_abs_coefficient() + c.err);
        sum += m * m;
    }
    let sine2 = up(up(sum) / down(pp * qq));
    let sine = up(sine2.sqrt());
    if sine.partial_cmp(&1.0) != Some(Ordering::Less) {
        return Ok(None);
    }
    // asin to within a few ulps; widened past that.
    let angle = scx_num::fmath::asin(sine);
    Ok(Some(angle * (1.0 + 1e-12) + f64::MIN_POSITIVE))
}

/// The side of the parameter an evaluation at `t` reads: from inside the domain.
fn side(t: f64) -> Approach {
    if t >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The normal `S_u x S_v` at `uv`.
fn normal(s: &NurbsSurface<3>, uv: [f64; 2]) -> Result<Vec3, PatchError> {
    let j = s
        .jet::<1>(uv, [side(uv[0]), side(uv[1])])
        .map_err(PatchError::Surface)?;
    let (Some(su), Some(sv)) = (j.get(1, 0), j.get(0, 1)) else {
        return Err(super::defect("a first partial"));
    };
    Ok(Vec3::from_array(su).cross(Vec3::from_array(sv)))
}

/// The angle between the two normals at `t`.
fn measured(this: &NurbsSurface<3>, before: &NurbsSurface<3>, t: f64) -> Result<f64, PatchError> {
    let (p, q) = (normal(this, [0.0, t])?, normal(before, [1.0 - t, 1.0])?);
    Ok(scx_num::fmath::atan2(p.cross(q).length(), p.dot(q)))
}

/// A surface's normal `n = S_u x S_v` along the side and its first two derivatives in the
/// side's parameter `t`, enclosed.
type NormalJet = [Vec3<Ivl>; 3];

/// The partials of `s` over `uv`, enclosed, to order 3.
fn partials(s: &NurbsSurface<3>, uv: [Ivl; 2]) -> Result<SurfaceJet<[Ivl; 3], 3>, PatchError> {
    s.partials_over::<3>(uv, 0, About::Middle)
        .map_err(PatchError::Surface)
}

/// The partial `S^(a,b)` of an enclosed jet.
fn partial(j: &SurfaceJet<[Ivl; 3], 3>, a: usize, b: usize) -> Result<Vec3<Ivl>, PatchError> {
    j.get(a, b)
        .map(Vec3::from_array)
        .ok_or(super::defect("a partial's enclosure"))
}

/// `n`, `n'` and `n''` along `this(0, t)` over `v` in `t`: `d/dt` is `d/dv`, so
/// `n' = S_uv x S_v + S_u x S_vv` and `n'' = S_uvv x S_v + 2 S_uv x S_vv + S_u x S_vvv`.
fn along_v(s: &NurbsSurface<3>, t: Ivl) -> Result<NormalJet, PatchError> {
    let j = partials(s, [Ivl::new(0.0, 0.0), t])?;
    let [su, sv, suv, svv, suvv, svvv] = [
        partial(&j, 1, 0)?,
        partial(&j, 0, 1)?,
        partial(&j, 1, 1)?,
        partial(&j, 0, 2)?,
        partial(&j, 1, 2)?,
        partial(&j, 0, 3)?,
    ];
    let two = Ivl::new(2.0, 2.0);
    Ok([
        su.cross(sv),
        add(suv.cross(sv), su.cross(svv)),
        add(
            add(suvv.cross(sv), suv.cross(svv).map(|x| two * x)),
            su.cross(svvv),
        ),
    ])
}

/// `n`, `n'` and `n''` along `before(1 - t, 1)` over `u` in `1 - t`: `d/dt` is `-d/du`, so
/// `n' = -(S_uu x S_v + S_u x S_uv)` and `n'' = S_uuu x S_v + 2 S_uu x S_uv + S_u x S_uuv`.
fn along_u(s: &NurbsSurface<3>, t: Ivl) -> Result<NormalJet, PatchError> {
    let one = Ivl::new(1.0, 1.0);
    let back = one - t;
    let back = Ivl::new(back.lo.max(0.0), back.hi.min(1.0));
    let j = partials(s, [back, one])?;
    let [su, sv, suu, suv, suuu, suuv] = [
        partial(&j, 1, 0)?,
        partial(&j, 0, 1)?,
        partial(&j, 2, 0)?,
        partial(&j, 1, 1)?,
        partial(&j, 3, 0)?,
        partial(&j, 2, 1)?,
    ];
    let two = Ivl::new(2.0, 2.0);
    Ok([
        su.cross(sv),
        add(suu.cross(sv), su.cross(suv)).map(|x| Ivl::new(0.0, 0.0) - x),
        add(
            add(suuu.cross(sv), suu.cross(suv).map(|x| two * x)),
            su.cross(suuv),
        ),
    ])
}

/// `a + b`, enclosed.
fn add(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}

/// A bound of the angle between the normals of `this` at `(0, t)` and `before` at
/// `(1 - t, 1)`, at every `t` in `[a, b]` (each against its own, at the same `t`); `None`
/// where the enclosures do not prove it below a right angle.
///
/// With `f = n_this x n_before`, `|f|` over the piece is at most
/// `|f(m)| + |f'(m)| h / 2 + sup |f''| h^2 / 8` (Taylor about the middle `m`, `h = b - a`,
/// the remainder's `f''` enclosed over the piece, `f(m)` and `f'(m)` at the point), and the
/// sine of the angle at most that over the least `|n_this| |n_before|` on the piece. Where
/// the normals agree (G1) `f` and `f'` vanish, so the bound falls with the square of the
/// piece where an enclosure of the normals alone would fall with its length. Each piece is
/// within both patches' knots, so `f` is a polynomial over it.
fn certify(
    this: &NurbsSurface<3>,
    before: &NurbsSurface<3>,
    a: f64,
    b: f64,
) -> Result<Option<f64>, PatchError> {
    let (whole, mid) = (Ivl::new(a, b), 0.5 * (a + b));
    let point = Ivl::new(mid, mid);
    let [p, dp, ddp] = along_v(this, whole)?;
    let [q, dq, ddq] = along_u(before, whole)?;
    let [pm, dpm, _] = along_v(this, point)?;
    let [qm, dqm, _] = along_u(before, point)?;
    if p.dot(q).lo.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return Ok(None);
    }
    let two = Ivl::new(2.0, 2.0);
    let f = pm.cross(qm).norm();
    let df = add(dpm.cross(qm), pm.cross(dqm)).norm();
    let ddf = add(
        add(ddp.cross(q), dp.cross(dq).map(|x| two * x)),
        p.cross(ddq),
    )
    .norm();
    let h = Ivl::new(b, b) - Ivl::new(a, a);
    let half = Ivl::new(0.5, 0.5) * h;
    let eighth = Ivl::new(0.125, 0.125) * h * h;
    let cross = f + df * half + ddf * eighth;
    let den = p.norm() * q.norm();
    if !(den.lo > 0.0 && cross.is_finite()) {
        return Ok(None);
    }
    let sine = (Ivl::new(cross.hi, cross.hi) / den).hi;
    if sine.partial_cmp(&1.0) != Some(Ordering::Less) {
        return Ok(None);
    }
    // asin to within a few ulps; widened past that.
    let angle = scx_num::fmath::asin(sine);
    Ok(Some(angle * (1.0 + 1e-12) + f64::MIN_POSITIVE))
}
