// Written for solidcorex. Apache-2.0.
//! The Coons patch of four curves and its net (module docs of `patch`).

use scx_brep::op::Cx;
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_nurbs_surface::coons::{self, lerp};

use super::{
    ArcForm, CoonsFaces, H, PatchError, PatchSide, defect, held, lift, looped, project, side_bound,
    target, with_ends,
};
use crate::Made;
use crate::face::{Bound, face};

/// The Coons patch bounded by the four `sides`, which meet end to end round one loop in
/// the order given, each running either way: one face over the whole of a NURBS surface
/// whose sides are the curves (module docs of the `patch` module), and for each curve the
/// proved bound of its distance from the patch.
///
/// The patch's `v = 0` side is `sides[0]`, its `u = 1` side `sides[1]`, its `v = 1` side
/// `sides[2]` and its `u = 0` side `sides[3]`.
///
/// # Errors
///
/// [`PatchError::Refused`] for a gap between two sides past the zone (with the join and its
/// distance), a side whose ends meet, or an interval not finite or past its curve;
/// [`PatchError::Unsupported`] for a side with no exact NURBS form, or rational sides whose
/// blended weights are not all positive; [`PatchError::Compatible`] where the forms cannot be
/// made compatible exactly; [`PatchError::Exhausted`] and [`PatchError::Stopped`] from the
/// certificates; [`PatchError::Make`] where the face's constructor refuses.
pub fn coons(sides: &[PatchSide; 4], cx: &mut Cx<'_>) -> Result<Made<CoonsFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = coons_within(sides, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`coons`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn coons_within(
    sides: &[PatchSide; 4],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<CoonsFaces>, PatchError> {
    let stop = cx.stop;
    patch(sides, None, cx, budget, stop)
}

/// A chamfer's Coons patch of the four `sides` (the pin's `coons_chamfer`, its Mixed
/// corner's faces): [`coons`], except where `sides[1]` and `sides[2]` lie in one plane `W`
/// (every homogeneous control point within `wall` of it), the wall the corner's face runs
/// into, and the patch's corner `(0, 0)` is off `W` by more than `wall`. There the patch is
/// blended across `v` by `phi(v)`, `sides[3]`'s homogeneous distance from `W` over the
/// corner's, in place of `1 - v`, so its homogeneous distance from `W` is `phi(v)` times
/// `sides[0]`'s (to the sides' distance from `W`): the patch stays on the corner's side of
/// `W` where `sides[0]` and `sides[3]` do, read off their control points.
///
/// # Errors
///
/// As [`coons`].
pub fn coons_chamfer(
    sides: &[PatchSide; 4],
    wall: Length,
    cx: &mut Cx<'_>,
) -> Result<Made<CoonsFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = coons_chamfer_within(sides, wall, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`coons_chamfer`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn coons_chamfer_within(
    sides: &[PatchSide; 4],
    wall: Length,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<CoonsFaces>, PatchError> {
    let stop = cx.stop;
    patch(sides, Some(wall.mm()), cx, budget, stop)
}

/// [`coons`], or [`coons_chamfer`] with its wall's tolerance.
fn patch(
    sides: &[PatchSide; 4],
    wall: Option<f64>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<CoonsFaces>, PatchError> {
    let doc = *cx.doc;
    let zone = doc.resolution().zone().mm();
    let work = looped(sides, zone, ArcForm::Exact, false)?;
    let [s0, s1, s2, s3] = work.as_slice() else {
        return Err(defect("four sides"));
    };
    let (b, r) = (&s0.work, &s1.work);
    let (mut t, mut l) = (s2.back()?, s3.back()?);
    // Opposite arcs whose divisions differ by rounding alone are written on one.
    let [g0, g1, g2, g3] = sides;
    if let Some(c) = on_one_division(&(g0, b, s0.turned), &(g2, &t, !s2.turned))? {
        t = c;
    }
    if let Some(c) = on_one_division(&(g1, r, s1.turned), &(g3, &l, !s3.turned))? {
        l = c;
    }
    let w = match wall {
        Some(tol) => plane_of(b, r, &t, &l, tol)?,
        None => None,
    };
    let surface = match w {
        Some(w) => net_toward(b, r, &t, &l, &w)?,
        None => net(b, r, &t, &l)?,
    };
    let accuracy = target(doc)?;
    let corners = [
        Point2::new(0.0, 0.0),
        Point2::new(1.0, 0.0),
        Point2::new(1.0, 1.0),
        Point2::new(0.0, 1.0),
    ];
    let mut bounds = Vec::with_capacity(4);
    for (k, side) in work.iter().enumerate() {
        let (Some(&a), Some(&b)) = (corners.get(k), corners.get((k + 1) % 4)) else {
            return Err(defect("a side's corners"));
        };
        bounds.push(side_bound(
            &surface,
            side,
            [0.0, 1.0],
            [a, b],
            accuracy,
            budget,
            stop,
        )?);
    }
    let sides: [_; 4] = bounds.try_into().map_err(|_| defect("four certificates"))?;
    let domain = surface.domain();
    let made = face(&held(surface), &Bound::Box(domain), cx)?;
    Ok(Made {
        body: made.body,
        faces: CoonsFaces {
            face: made.faces,
            sides,
        },
    })
}

/// How many ulps of its angles (of a whole turn at least) an arc's division carries by rounding:
/// as many as [`scx_curve`]'s quarter arcs allow an end past a break.
const ANGLE_ULPS: f64 = 64.0;

/// `other`'s working curve written on `one`'s division, for two opposite sides that are arcs
/// divided alike but for the rounding of their angles; `None` for any other pair, and where the
/// two knot vectors are equal already.
///
/// An arc is divided at its circle's quarters. Two congruent arcs opposite each other (the ends
/// of a cylinder's piece) are divided at the same shares, but each share is read from the arc's
/// own angles, so they came out a few ulps apart, and the pair held both: a span `1.7e-16` wide,
/// where the net has no direction to enclose (row PF7472). Where an arc is divided is no part of
/// its shape. So `other` is made once more, as `one` turned and scaled onto the other circle,
/// start on start: the same weights and, bit for bit, the same knots, each control point where
/// that arc of the circle has it. No curve's knot is moved under it. The side's distance from
/// the patch is proved against its own curve as every side's is ([`side_bound`]).
///
/// Each side is given with its working curve and whether that runs against the curve as given.
fn on_one_division(
    one: &(&PatchSide, &NurbsCurve<4>, bool),
    other: &(&PatchSide, &NurbsCurve<4>, bool),
) -> Result<Option<NurbsCurve<4>>, PatchError> {
    let (a, b) = (one.1, other.1);
    let (Curve::Circle(from), Curve::Circle(onto)) = (&one.0.curve, &other.0.curve) else {
        return Ok(None);
    };
    let (ka, kb) = (a.knots(), b.knots());
    if ka == kb || a.degree() != b.degree() || ka.len() != kb.len() {
        return Ok(None);
    }
    let (over, under) = (one.0.interval, other.0.interval);
    let sweep = over.max() - over.min();
    let largest = [over.min(), over.max(), under.min(), under.max()]
        .into_iter()
        .fold(core::f64::consts::TAU, |m, t| m.max(t.abs()));
    let near = ANGLE_ULPS * f64::EPSILON * largest;
    let alike = (under.max() - under.min() - sweep).abs() <= near
        && ka
            .iter()
            .zip(kb)
            .all(|(x, y)| (x - y).abs() * sweep <= near);
    if !alike {
        return Ok(None);
    }
    // the directions out from the centre at the arc's start and on along it
    let axes = |c: &Circle, over: Extent1d, turned: bool| {
        let (x, y) = (c.frame().x().as_vec(), c.frame().y().as_vec());
        let y = y * c.sense().sign();
        let (at, way) = if turned {
            (over.max(), -1.0)
        } else {
            (over.min(), 1.0)
        };
        let (sin, cos) = (fmath::sin(at), fmath::cos(at));
        (x * cos + y * sin, (y * cos - x * sin) * way)
    };
    let (out, along) = axes(from, over, one.2);
    let (new_out, new_along) = axes(onto, under, other.2);
    let (o, new_o) = (from.frame().origin(), onto.frame().origin());
    let scale = onto.radius().mm() / from.radius().mm();
    let points = a
        .points()
        .iter()
        .map(|&h| {
            let v = project(h) - o;
            let p = new_o + (new_out * v.dot(out) + new_along * v.dot(along)) * scale;
            lift(p, h[3])
        })
        .collect();
    let (Some(&start), Some(&end)) = (b.points().first(), b.points().last()) else {
        return Err(defect("a curve without points"));
    };
    let c =
        NurbsCurve::new(a.knot_vector().clone(), points, None).map_err(PatchError::Compatible)?;
    with_ends(&c, start, end).map(Some)
}

/// The Greville abscissae of a knot vector ([`scx_nurbs_surface::coons::greville`]).
fn greville(kv: &KnotVector) -> Result<Vec<f64>, PatchError> {
    coons::greville(kv).map_err(|_| defect("a Greville abscissa's knots"))
}

/// The two curves compatible: their shared knot vector and each one's control points.
pub(super) fn pair(
    a: &NurbsCurve<4>,
    b: &NurbsCurve<4>,
) -> Result<(KnotVector, [Vec<H>; 2]), PatchError> {
    let both =
        CompatibleCurves::from_curves(&[a.clone(), b.clone()]).map_err(PatchError::Compatible)?;
    let (kv, mut points, _) = both.into_parts();
    let n = kv.point_count();
    if points.len() != 2 * n {
        return Err(defect("two compatible curves' points"));
    }
    let second = points.split_off(n);
    Ok((kv, [points, second]))
}

/// The wall `W` of [`coons_chamfer`] as the homogeneous distance from it over the corner
/// `(0, 0)`'s, where `t` and `r` lie in it within `tol` and that corner is off it by more:
/// the plane through `t`'s ends and `b`'s end.
fn plane_of(
    b: &NurbsCurve<4>,
    r: &NurbsCurve<4>,
    t: &NurbsCurve<4>,
    l: &NurbsCurve<4>,
    tol: f64,
) -> Result<Option<impl Fn(H) -> f64>, PatchError> {
    let first = |c: &NurbsCurve<4>| c.points().first().copied();
    let last = |c: &NurbsCurve<4>| c.points().last().copied();
    let (Some(a), Some(v), Some(p), Some(x)) = (last(b), first(t), last(t), first(l)) else {
        return Err(defect("the sides' ends"));
    };
    let o = project(p);
    let n = (project(v) - o).cross(project(a) - o);
    let len = n.length();
    let h = move |q: H| {
        (n.x * (q[0] - q[3] * o.x) + n.y * (q[1] - q[3] * o.y) + n.z * (q[2] - q[3] * o.z)) / len
    };
    let on = |c: &NurbsCurve<4>| {
        c.points()
            .iter()
            .all(|q| q[3] > 0.0 && (h(*q) / q[3]).abs() <= tol)
    };
    let hx = h(x);
    if !(len > 0.0 && on(t) && on(r) && (hx / x[3]).abs() > tol) {
        return Ok(None);
    }
    Ok(Some(move |q: H| h(q) / hx))
}

/// [`net`] blended across `v` by `phi`, `l`'s homogeneous distance from the wall over the
/// corner's (`phi` of a homogeneous point; [`coons_chamfer`]): `phi (b - its chord) +
/// (1 - phi) (t - its chord) + (1 - u) l + u r`. `phi` is linear in `l`'s homogeneous points,
/// so its coefficients on the shared basis are `phi` of `l`'s points there; its last is 0
/// exactly, so the patch keeps `t`.
fn net_toward(
    b: &NurbsCurve<4>,
    r: &NurbsCurve<4>,
    t: &NurbsCurve<4>,
    l: &NurbsCurve<4>,
    phi: &impl Fn(H) -> f64,
) -> Result<NurbsSurface<3>, PatchError> {
    let (ku, [bp, tp]) = pair(b, t)?;
    let (kv, [lp, rp]) = pair(l, r)?;
    let eta = greville(&ku)?;
    let (Some(&b0), Some(&b1), Some(&t0), Some(&t1)) =
        (bp.first(), bp.last(), tp.first(), tp.last())
    else {
        return Err(defect("the sides' ends"));
    };
    let mut f: Vec<f64> = lp.iter().map(|&q| phi(q)).collect();
    if let Some(e) = f.last_mut() {
        *e = 0.0;
    }
    let (nu, nv) = (eta.len(), lp.len());
    let mut homogeneous = Vec::with_capacity(nu * nv);
    for ((&bi, &ti), &e) in bp.iter().zip(&tp).zip(&eta) {
        let (cb, ct) = (lerp(b0, b1, e), lerp(t0, t1, e));
        for ((&lj, &rj), &fj) in lp.iter().zip(&rp).zip(&f) {
            let mut h = [0.0; 4];
            for k in 0..4 {
                let (Some(o), Some(bk), Some(cbk), Some(tk), Some(ctk), Some(lk), Some(rk)) = (
                    h.get_mut(k),
                    bi.get(k),
                    cb.get(k),
                    ti.get(k),
                    ct.get(k),
                    lj.get(k),
                    rj.get(k),
                ) else {
                    return Err(defect("a homogeneous coordinate"));
                };
                *o = fj * (bk - cbk) + (1.0 - fj) * (tk - ctk) + (1.0 - e) * lk + e * rk;
            }
            homogeneous.push(h);
        }
    }
    super::from_net(ku, kv, nu, nv, &homogeneous)
}

/// The Coons patch of the homogeneous curves on `[0, 1]`: `b` its `v = 0` side and `t` its
/// `v = 1` side, both running in `u`, `l` its `u = 0` side and `r` its `u = 1` side, both
/// running in `v`, meeting at the corners exactly (module docs of the `patch` module): the
/// shared blend [`scx_nurbs_surface::coons::coons_net`] on the curves made compatible.
pub(super) fn net(
    b: &NurbsCurve<4>,
    r: &NurbsCurve<4>,
    t: &NurbsCurve<4>,
    l: &NurbsCurve<4>,
) -> Result<NurbsSurface<3>, PatchError> {
    let (ku, [bottom, top]) = pair(b, t)?;
    let (kv, [left, right]) = pair(l, r)?;
    let rows = coons::Rows {
        bottom: &bottom,
        top: &top,
        left: &left,
        right: &right,
    };
    let homogeneous = coons::coons_net(&ku, &kv, rows).map_err(|e| match e {
        coons::CoonsError::Domain => defect("a Greville abscissa's knots"),
        _ => defect("the net's rows"),
    })?;
    let (nu, nv) = (ku.point_count(), kv.point_count());
    super::from_net(ku, kv, nu, nv, &homogeneous)
}
