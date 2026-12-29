// Written for solidcorex. Apache-2.0.
//! Reconcile exact spline representations before testing a divider.
use super::{
    Brep, EdgeId, FaceRecord, Joint, KnotVector, ParamAxis, Strip, Surface, U, V, combine,
    transfer_scaled,
};
use scx_nurbs_surface::CompatibleSurfaces;

pub(super) fn eligible(n: &Strip) -> bool {
    std::ptr::eq(n, n.formula())
        && [U, V]
            .into_iter()
            .all(|a| n.period(a).is_none() && n.knot_vector(a).is_clamped())
}

// Each strip needs at most three changes (transverse compatibility,
// degree, then cut or common row). Even with accumulated rounding they
// must stay inside the existing zone/16 geometric budget. Only algebraic
// operations are proposed, never a fit to samples.
pub(super) fn change(n: &Strip, axis: ParamAxis, next: Strip, zone: f64) -> Option<Strip> {
    (n.distance_along(&next, axis).ok()? < zone / 64.).then_some(next)
}

fn compatible([a, b]: [Strip; 2], axis: ParamAxis, zone: f64) -> Option<[Strip; 2]> {
    if a.knot_vector(axis) == b.knot_vector(axis) && a.is_rational() == b.is_rational() {
        return Some([a, b]);
    }
    if a.knot_vector(axis).ends() != b.knot_vector(axis).ends() {
        return None;
    }
    let pair = [a, b];
    let [x, y] = CompatibleSurfaces::from_surfaces(axis, &pair)
        .ok()?
        .into_surfaces()
        .try_into()
        .ok()?;
    Some([
        change(&pair[0], axis, x, zone)?,
        change(&pair[1], axis, y, zone)?,
    ])
}

pub(super) fn raised(n: Strip, d: usize, zone: f64) -> Option<Strip> {
    if n.degree(U) == d {
        return Some(n);
    }
    change(&n, U, n.elevate(U, d - n.degree(U)).ok()?, zone)
}

fn at(n: Strip, t: f64, zone: f64) -> Option<Strip> {
    let d = n.degree(U);
    let count = n.knots(U).iter().filter(|&&k| k == t).count();
    if count == d {
        return Some(n);
    }
    change(
        &n,
        U,
        n.insert_knot(U, t, d.checked_sub(count)?).ok()?,
        zone,
    )
}

// Map the transverse domain onto the first one, and translate the cut.
// Require exact images of every knot, including all interior knots.
fn mapped(n: &Strip, scale: f64, shift: [f64; 2]) -> Option<Strip> {
    use scx_num::eft::{two_prod, two_sum};
    if scale == 1. && shift == [0.; 2] {
        return Some(n.clone());
    }
    let knots = |axis, s, t| {
        let values = n
            .knots(axis)
            .iter()
            .map(|&x| {
                let (y, e) = two_prod(x, s);
                let (z, f) = two_sum(y, t);
                (e == 0. && f == 0.).then_some(z)
            })
            .collect::<Option<Vec<_>>>()?;
        KnotVector::new(n.degree(axis), values).ok()
    };
    let (u, v) = (knots(U, 1., shift[0])?, knots(V, scale, shift[1])?);
    let sides = *n.side_origins();
    match (n.weighted_points(), n.weights()) {
        (Some(p), Some(w)) => Strip::remade_homogeneous(u, v, p.clone(), w.clone(), sides),
        (None, None) => Strip::remade(u, v, n.points().clone(), None, sides),
        _ => return None,
    }
    .ok()
}

// Two different orders of refinement can round the common row
// differently. Require *both original rows* to be exact forward images
// of the very same spatial edge before considering either refined row.
pub(super) fn edge_image(edge: &scx_nurbs::NurbsCurve<3>, n: &Strip, at: f64) -> Option<()> {
    let row = n.iso(U, at).ok()?;
    let mut image = edge
        .elevate(row.degree().checked_sub(edge.degree())?)
        .ok()?;
    for (x, m) in row.knot_vector().interior_breakpoints() {
        let old = image.knots().iter().filter(|&&k| k == x).count();
        if m > old {
            image = image.insert_knot(x, m - old).ok()?;
        }
    }
    (image.knot_vector() == row.knot_vector()
        && image.weights() == row.weights()
        && image.weighted_points().unwrap_or_else(|| image.points())
            == row.weighted_points().unwrap_or_else(|| row.points()))
    .then_some(())
}

fn shared_row(
    body: &Brep,
    edge: EdgeId,
    original: [&Strip; 2],
    l: Strip,
    r: &Strip,
    zone: f64,
) -> Option<Strip> {
    let last = l.points().nrows() - 1;
    let left = l.weighted_points().unwrap_or_else(|| l.points());
    let right = r.weighted_points().unwrap_or_else(|| r.points());
    if left.row(last)? == right.row(0)?
        && l.weights().and_then(|w| w.row(last)) == r.weights().and_then(|w| w.row(0))
    {
        return Some(l);
    }
    let [a, b] = original;
    if a.knot_vector(V) == b.knot_vector(V) {
        return None;
    }
    let super::EdgeShape::Curve {
        curve: scx_curve::Curve::Nurbs(curve),
        ..
    } = body.edge(edge)?.shape()
    else {
        return None;
    };
    edge_image(curve, a, a.knot_vector(U).ends().1)?;
    edge_image(curve, b, b.knot_vector(U).ends().0)?;
    let mut points = left.clone();
    points.row_mut(last)?.copy_from_slice(right.row(0)?);
    let (u, v, sides) = (
        l.knot_vector(U).clone(),
        l.knot_vector(V).clone(),
        *l.side_origins(),
    );
    let next = if let Some(mut w) = l.weights().cloned() {
        w.row_mut(last)?.copy_from_slice(r.weights()?.row(0)?);
        Strip::remade_homogeneous(u, v, points, w, sides)
    } else {
        Strip::remade(u, v, points, None, sides)
    }
    .ok()?;
    change(&l, U, next, zone)
}

pub(super) fn pair(
    body: &Brep,
    [x, y]: [&FaceRecord; 2],
    axis: ParamAxis,
    [a, b]: [&Strip; 2],
    [s, t]: [f64; 2],
    edge: EdgeId,
) -> Option<([FaceRecord; 2], Option<Joint>)> {
    if !eligible(a) || !eligible(b) {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let (p, q) = a.knot_vector(U).ends();
    let (r, h) = b.knot_vector(U).ends();
    if !(p < s && s <= q && r <= t && t < h) {
        return None;
    }
    let abutting = q == s && r == t;
    let full = a.domain() == b.domain() && s == t;
    if !abutting && (s != t || super::end(a, s).is_some() && super::end(b, t).is_some()) {
        return None;
    }
    if full
        && [U, V]
            .into_iter()
            .all(|dir| a.knot_vector(dir) == b.knot_vector(dir))
    {
        return None;
    }
    let (lo, hi) = a.knot_vector(V).ends();
    let (j, k) = b.knot_vector(V).ends();
    let scale = (hi - lo) / (k - j);
    let mut shift = [s - t, lo - j * scale];
    if !(scale > 0. && scale.is_finite()) {
        return None;
    }
    let other = mapped(b, scale, shift)?;
    if abutting && other.knot_vector(U).ends().0 != s {
        return None;
    }
    let [l, r] = compatible([a.clone(), other], V, zone)?;
    let (net, joined) = if full {
        let [l, r] = compatible([l, r], U, zone)?;
        if l.weighted_points().unwrap_or_else(|| l.points())
            != r.weighted_points().unwrap_or_else(|| r.points())
            || l.weights() != r.weights()
        {
            return None;
        }
        (a.clone(), false)
    } else {
        let d = l.degree(U).max(r.degree(U));
        let mut l = raised(l, d, zone)?;
        let mut r = raised(r, d, zone)?;
        if abutting {
            l = shared_row(body, edge, [a, b], l, &r, zone)?;
        } else {
            l = at(l, s, zone)?;
            r = at(r, s, zone)?;
        }
        (combine(&l, &r, s, s, zone)?.0, true)
    };
    let mut factors = [1., scale];
    let support = if axis == V {
        shift.swap(0, 1);
        factors.swap(0, 1);
        net.swapped()
    } else {
        net
    };
    let proof = Joint {
        edge,
        support: support.into(),
        axis,
        at: s,
    };
    let target = Surface::Nurbs(proof.support.clone());
    Some((
        [
            super::transfer(body, x, &target, [0.; 2])?,
            transfer_scaled(body, y, &target, shift, factors)?,
        ],
        joined.then_some(proof),
    ))
}
