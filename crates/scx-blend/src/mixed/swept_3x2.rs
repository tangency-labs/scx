// Written for solidcorex. Apache-2.0.
//! Fusion-style swept 4-sided 3x2 mixed-convexity corner (`CornerRoute::ThreeTwo`).
//!
//! At an orthogonal planar 3-edge corner where two straight rounds of opposite convexity
//! (`cross` and `extended`) meet an unblended edge `Eu` (e.g. a vertical convex fillet meeting
//! a horizontal concave fillet at a tower step, or the dual concave-vertical / convex-horizontal
//! step corner), instead of cutting oblique ribs to a degenerate 3-sided pole on `Eu`, we:
//!
//! 1. Trim both rounds squarely at pure iso-sections through their shared-face rail crossing `fv1`:
//!    - `C_cross(u)` on `u in [0, 1]` from `p_cross0` (on `rc.side`) to `fv1` (on `T`),
//!    - `C_ext(v)` on `v in [0, 1]` from `fv1` (on `T`) to `p_ext1` (on `re.side`).
//! 2. Form the exact rational tensor-product swept surface
//!    `S(u, v) = C_cross(u) + s(u) * (C_ext(v) - fv1)`,
//!    where `s(u) = 1 + ((fv1 - C_cross(u)) · n_T) / w_ext >= 1`.
//!    - Along `v = 0`, `S(u, 0) = C_cross(u)` with `S_v(u, 0) = s(u) * C_ext'(0)` collinear with
//!      `rc`'s ruling (exact G1 for G1 rounds, exact G2 for G2 rounds).
//!    - Along `u = 1`, `S(1, v) = C_ext(v)` with `s'(1) = 0` (and `s''(1) = 0` for G2), so
//!      `S_u(1, v) = C_cross'(1)` is collinear with `re`'s ruling (exact G1 for G1, exact G2 for G2).
//!    - Along `u = 0`, `S(0, v)` lies identically in `rc.side` and is trimmed at its unique
//!      intersection `p_eu = S(0, v_star_0)` with `re.side` (which lies strictly on `Eu`).
//! 3. Trim `S(u, v)` cleanly by `re.side` along the smooth intersection curve
//!    `u -> S(u, v*(u))` from `p_ext1` `(1, 1)` to `p_eu` `(0, v_star_0)`, forming a
//!    non-degenerate 4-sided corner face (`pole: false`) with two contacts (`re.side` and `rc.side`).

use std::sync::Arc;

use scx_brep::{Brep, FaceId, VertexId};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface, pcurve_of};

use super::round::to_curve;
use super::three_two::{RibOf, Round, ThreeTwoStep, on_round, refuse, rib_feet, rib_from};
use super::{Solved, trim_to, trim_traced};
use crate::corner::{Contact, CornerError, CornerFace, SidesFrom};
use crate::pole_fault::over_pole;
use crate::{FaceEnd, MixedPatch, Plan, Rib};

/// Tolerance for checking plane orthogonality and curve-in-plane alignment.
const ORTHO_TOL: f64 = 1.0e-6;

/// Attempts to build the Fusion-style swept 4-sided 3x2 corner when the corner is an
/// orthogonal planar 3-face corner with straight rounds (`G1` circular or `G2` smooth).
///
/// Returns `Ok(None)` when the geometry is outside the orthogonal planar swept precondition
/// (e.g. non-planar faces, curved rails, oblique walls, or insufficient rail room), allowing
/// the caller to fall back cleanly to the general 3x2 corner builder.
#[allow(clippy::too_many_arguments)]
pub(super) fn try_swept_three_two(
    body: &Brep,
    plan: &Plan,
    asks: &[crate::BlendAsk],
    all: &mut [Vec<crate::BlendFace>],
    v: VertexId,
    top: FaceId,
    rc: &Round,
    re: &Round,
    vp: Point3,
    eu_dir: Vec3,
    eu_length: f64,
    fv1: Point3,
    tol: f64,
    res: Resolution,
    patch: MixedPatch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Solved>, CornerError> {
    // 1. Require all three corner faces (T, rc.side, re.side) to be planes.
    let (Some(top_plane), Some(rc_plane), Some(re_plane)) = (
        face_plane(body, top),
        face_plane(body, rc.side),
        face_plane(body, re.side),
    ) else {
        return Ok(None);
    };

    // 2. Require straight rails on both rounds.
    let (Some((rc_side_o, rc_side_d)), Some((_, rc_top_d))) = (
        crate::flat::line_of(&rc.rails[0].0, rc.rails[0].1, tol),
        crate::flat::line_of(&rc.rails[1].0, rc.rails[1].1, tol),
    ) else {
        return Ok(None);
    };
    let (Some((re_side_o, re_side_d)), Some((_, re_top_d))) = (
        crate::flat::line_of(&re.rails[0].0, re.rails[0].1, tol),
        crate::flat::line_of(&re.rails[1].0, re.rails[1].1, tol),
    ) else {
        return Ok(None);
    };

    // 3. Require orthogonal planar geometry:
    //    - `rc` rails perpendicular to `re` rails,
    //    - `rc.side` normal parallel to `re` rail direction (so `C_ext` sweeps parallel to `rc.side`),
    //    - `re.side` normal parallel to `rc` rail direction (so `C_cross` lies parallel to `re.side`).
    if rc_top_d.dot(re_top_d).abs() > ORTHO_TOL {
        return Ok(None);
    }
    let n_rc_raw = rc_plane.normal(Point2::ORIGIN).as_vec();
    let n_re_raw = re_plane.normal(Point2::ORIGIN).as_vec();
    let n_top_raw = top_plane.normal(Point2::ORIGIN).as_vec();
    if n_rc_raw.dot(re_top_d).abs() < 1.0 - ORTHO_TOL
        || n_re_raw.dot(rc_top_d).abs() < 1.0 - ORTHO_TOL
        || n_top_raw.dot(rc_top_d).abs() > ORTHO_TOL
        || n_top_raw.dot(re_top_d).abs() > ORTHO_TOL
    {
        return Ok(None);
    }

    // 4. Orthogonal projections of `fv1` onto each side rail (square iso-section endpoints).
    let p_cross0 = rc_side_o + rc_side_d * (fv1 - rc_side_o).dot(rc_side_d);
    let p_ext1 = re_side_o + re_side_d * (fv1 - re_side_o).dot(re_side_d);
    if !point_on_straight_rail(&rc.rails[0].0, rc.rails[0].1, p_cross0, tol)
        || !point_on_straight_rail(&re.rails[0].0, re.rails[0].1, p_ext1, tol)
    {
        return Ok(None);
    }

    // 5. Orient `n_t` toward `p_ext1` and `n_re` toward `fv1`.
    let n_t = if (p_ext1 - fv1).dot(n_top_raw) >= 0.0 {
        n_top_raw
    } else {
        -n_top_raw
    };
    let w_ext = (p_ext1 - fv1).dot(n_t);
    let w_cross = (fv1 - p_cross0).dot(n_t);
    if !(w_ext > tol && w_cross > tol) {
        return Ok(None);
    }

    let n_re = if (fv1 - p_ext1).dot(n_re_raw) >= 0.0 {
        n_re_raw
    } else {
        -n_re_raw
    };
    let h_ext = (fv1 - p_ext1).dot(n_re);
    if !(h_ext > tol) {
        return Ok(None);
    }

    // 6. Extract the two exact pure iso-sections through `fv1`:
    //    - On NURBS / Procedural rounds (G2/G3), slice `net.iso(...)` directly so we preserve the
    //      exact rational degree-7 section curve (zero fitting error, exact G2 continuity).
    //    - On analytic Cylinder rounds (G1), use `rib_from` (exact rational quadratic circle arc).
    let (nurbs_c_from_fv1, rec_c, on_c) = exact_iso_section(
        plan,
        asks,
        RibOf::Cross,
        patch,
        rc,
        p_cross0,
        fv1,
        tol,
        res,
        budget,
        stop,
    )?;
    let (nurbs_e_from_fv1, rec_e, on_e) = exact_iso_section(
        plan,
        asks,
        RibOf::Extended,
        patch,
        re,
        p_ext1,
        fv1,
        tol,
        res,
        budget,
        stop,
    )?;

    // Normalize both curves onto `[0, 1]`; reverse `C_cross` so `u = 0` is `p_cross0` and
    // `u = 1` is `fv1`, while `C_ext` has `v = 0` at `fv1` and `v = 1` at `p_ext1`.
    let Some(c_cross) = normalize_curve(&nurbs_c_from_fv1, true) else {
        return Ok(None);
    };
    let Some(c_ext) = normalize_curve(&nurbs_e_from_fv1, false) else {
        return Ok(None);
    };

    // Verify `C_ext` lies parallel to `rc.side` (required by `Swept3x2.swept_u0_in_cross_plane`)
    // and every control point of `C_cross` stays strictly on the `fv1` side of `re.side`
    // (`h_cross(u) > tol`, required by `Swept3x2.swept_deck_plane_eq`).
    let scale_ref = w_ext.max(w_cross).max(h_ext);
    for &pt in c_ext.points() {
        let p = Point3::new(pt[0], pt[1], pt[2]);
        if (p - fv1).dot(n_rc_raw).abs() > ORTHO_TOL * scale_ref {
            return Ok(None);
        }
    }
    for &pt in c_cross.points() {
        let p = Point3::new(pt[0], pt[1], pt[2]);
        if (p - p_ext1).dot(n_re) <= tol {
            return Ok(None);
        }
    }

    // 7. Build the exact rational tensor-product swept surface `S(u, v)`.
    let Some(swept_nurbs) = build_swept_surface(&c_cross, &c_ext, fv1, n_t, w_ext) else {
        return Ok(None);
    };

    // Solve `s(0) * beta(v_star_0) = h_cross(0)` (`Swept3x2.swept_deck_plane_eq`).
    let s0 = 1.0 + w_cross / w_ext;
    let h_cross_0 = (p_cross0 - p_ext1).dot(n_re);
    let Some(v_star_0) = solve_v_star(&c_ext, fv1, n_re, h_cross_0 / s0) else {
        return Ok(None);
    };
    if !(v_star_0 > 1.0e-6 && v_star_0 < 1.0 - 1.0e-6) {
        return Ok(None);
    }

    let Some(p_eu_raw) = eval_surface(&swept_nurbs, 0.0, v_star_0) else {
        return Ok(None);
    };
    // Project `p_eu` onto the exact unblended edge line `Eu` (exact for any dihedral angle).
    let eu_s = (p_eu_raw - vp).dot(eu_dir);
    let p_eu = vp + eu_dir * eu_s;
    if !(eu_s > tol && eu_s < eu_length - tol) || (p_eu - p_eu_raw).length() > tol {
        return Ok(None);
    }

    // 8. Build `contact_cross` (exact iso-curve `u = 0`, `v in [0, v_star_0]`, lying on `rc.side`).
    let Some(curve_cross_nurbs) = build_u0_trimmed_curve(&c_ext, p_cross0, fv1, s0, v_star_0)
    else {
        return Ok(None);
    };
    let over_cross = Extent1d::new(0.0, v_star_0).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?;
    let curve_cross = Curve::Nurbs(Arc::new(curve_cross_nurbs));
    let on_corner_cross = Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0))
        .map(Curve2::Line)
        .map_err(|_| refuse(ThreeTwoStep::NoRoom))?;
    let rc_side_surf = body
        .face(rc.side)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    let on_face_cross = pcurve_of(&curve_cross, &rc_side_surf, over_cross, res)
        .map_err(|e| over_pole(&rc_side_surf, &curve_cross, res, e))?;

    // 9. Build `contact_ext` (intersection of `S(u, v)` with `re.side` from `p_ext1` to `p_eu`).
    let Some((curve_ext_nurbs, on_corner_ext_nurbs)) = fit_deck_intersection(
        &swept_nurbs,
        &c_cross,
        &c_ext,
        &re_plane,
        fv1,
        p_ext1,
        p_eu,
        n_t,
        n_re,
        w_ext,
        v_star_0,
        tol,
    ) else {
        return Ok(None);
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?;
    let curve_ext = Curve::Nurbs(Arc::new(curve_ext_nurbs));
    let on_corner_ext = Curve2::Nurbs(Arc::new(on_corner_ext_nurbs));
    let re_side_surf = body
        .face(re.side)
        .ok_or(CornerError::Faces)?
        .surface()
        .clone();
    let on_face_ext = pcurve_of(&curve_ext, &re_side_surf, unit, res)
        .map_err(|e| over_pole(&re_side_surf, &curve_ext, res, e))?;

    // 10. Trim both rounds' rails: on `top` to `fv1`, on `rc.side` to `p_cross0`, on `re.side` to `p_ext1`.
    for (r, to) in [(rc, p_cross0), (re, p_ext1)] {
        let f = all
            .get_mut(r.at.0)
            .and_then(|v| v.get_mut(r.at.1))
            .ok_or(CornerError::Faces)?;
        let (s, edge) = (f.surface.clone(), f.lead());
        for rail in &mut f.rails {
            let p = if rail.face == top {
                fv1
            } else if rail.face == r.side {
                to
            } else {
                return Err(CornerError::Faces);
            };
            if let Curve::Nurbs(_) = rail.curve {
                trim_traced(rail, r.at.2, p, tol, edge, budget, stop)?;
            } else {
                trim_to(body, &s, rail, r.at.2, p, res, tol, edge)?;
            }
        }
    }

    // 11. Attach the two exact iso-section ribs and build the 4-sided `CornerFace`.
    let iso = |a: [f64; 2], b: [f64; 2]| -> Result<Curve2, CornerError> {
        Line2::new(Point2::new(a[0], a[1]), Vec2::new(b[0] - a[0], b[1] - a[1]))
            .map(Curve2::Line)
            .map_err(|_| refuse(ThreeTwoStep::NoRoom))
    };
    let curve_c = Curve::Nurbs(Arc::new(
        normalize_curve(&nurbs_c_from_fv1, false).ok_or_else(|| refuse(ThreeTwoStep::NoRoom))?,
    ));
    let curve_e = Curve::Nurbs(Arc::new(c_ext));

    let mut on_corner = Vec::with_capacity(2);
    for (slot, (r, rec, curve, on, uv)) in [
        (rc, rec_c, curve_c, on_c, iso([1.0, 0.0], [0.0, 0.0])?),
        (re, rec_e, curve_e, on_e, iso([1.0, 0.0], [1.0, 1.0])?),
    ]
    .into_iter()
    .enumerate()
    {
        let f = all
            .get_mut(r.at.0)
            .and_then(|v| v.get_mut(r.at.1))
            .ok_or(CornerError::Faces)?;
        let on_blend = on_round(&curve, &f.surface, on, unit, res)?;
        if let Some(end) = f.ends.get_mut(r.at.2) {
            *end = FaceEnd::Rounded {
                vertex: v,
                slot,
                rib: Rib {
                    curve,
                    over: unit,
                    on_blend,
                    on_face: None,
                    sampled: rec,
                    grown: None,
                    stands: None,
                    standoff: None,
                    corner: None,
                },
            };
        }
        on_corner.push((slot, uv));
    }

    let contact_ext = Contact {
        on_face_stands: None,
        face: re.side,
        on_corner: on_corner_ext,
        on_face: on_face_ext,
        curve: curve_ext,
        over: unit,
    };
    let contact_cross = Contact {
        on_face_stands: None,
        face: rc.side,
        on_corner: on_corner_cross,
        on_face: on_face_cross,
        curve: curve_cross,
        over: over_cross,
    };

    Ok(Some(Solved {
        shape: crate::made_corner::CornerShape::MixedPatch,
        faces: vec![CornerFace {
            vertex: v,
            surface: Surface::Nurbs(Arc::new(swept_nurbs)),
            ribs: on_corner,
            like: rc.at,
            sides: SidesFrom::Rib,
            contacts: vec![contact_ext, contact_cross],
            seams: Vec::new(),
            pole: false,
        }],
        points: vec![
            (p_eu, vec![rc.side, re.side]),
            (p_cross0, vec![rc.side]),
            (p_ext1, vec![re.side]),
            (fv1, vec![top]),
        ],
    }))
}

fn point_on_straight_rail(curve: &Curve, over: Extent1d, p: Point3, tol: f64) -> bool {
    let a = curve.point(over.min());
    let b = curve.point(over.max());
    let ab = b - a;
    let len = ab.length();
    if !(len > tol) {
        return false;
    }
    let dir = ab * (1.0 / len);
    let s = (p - a).dot(dir);
    let perp = (p - (a + dir * s)).length();
    perp <= tol && s >= -tol && s <= len + tol
}

fn face_plane(body: &Brep, face: FaceId) -> Option<Plane> {
    match body.face(face)?.surface() {
        Surface::Plane(p) => Some(*p),
        _ => None,
    }
}

/// Extracts the exact iso-section curve of `r` from `fv1` (t = 0) to `end` (t = 1).
///
/// For procedural / NURBS rounds (`r.surface.net()` is `Some`), slices the exact iso-curve via
/// `NurbsSurface::iso` so degree-7 G2 sections are preserved without cubic refitting. Falls back
/// to `rib_from` for analytic cylinders.
#[allow(clippy::too_many_arguments)]
fn exact_iso_section(
    plan: &Plan,
    asks: &[crate::BlendAsk],
    of: RibOf,
    patch: MixedPatch,
    r: &Round,
    end: Point3,
    fv1: Point3,
    tol: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<
    (
        NurbsCurve<3>,
        Option<Arc<scx_num::cert::Recorded>>,
        Option<Curve2>,
    ),
    CornerError,
> {
    if let Some(net) = r.surface.net()
        && let Ok([uv_end, uv_fv1]) = rib_feet(r, [end, fv1], tol, budget, stop)
    {
        let du = (uv_end.x - uv_fv1.x).abs();
        let dv = (uv_end.y - uv_fv1.y).abs();
        let extracted = if du <= 1.0e-6 && dv > 1.0e-6 {
            let u0 = 0.5 * (uv_end.x + uv_fv1.x);
            let lo = uv_fv1.y.min(uv_end.y);
            let hi = uv_fv1.y.max(uv_end.y);
            let rev = uv_fv1.y > uv_end.y;
            net.iso(ParamAxis::U, u0)
                .ok()
                .and_then(|iso| Extent1d::new(lo, hi).and_then(|ext| iso.trimmed(ext).ok()))
                .and_then(|trimmed| normalize_curve(&trimmed, rev))
                .and_then(|crv| {
                    let pc = Line2::new(uv_fv1, uv_end - uv_fv1).ok().map(Curve2::Line)?;
                    Some((crv, pc))
                })
        } else if dv <= 1.0e-6 && du > 1.0e-6 {
            let v0 = 0.5 * (uv_end.y + uv_fv1.y);
            let lo = uv_fv1.x.min(uv_end.x);
            let hi = uv_fv1.x.max(uv_end.x);
            let rev = uv_fv1.x > uv_end.x;
            net.iso(ParamAxis::V, v0)
                .ok()
                .and_then(|iso| Extent1d::new(lo, hi).and_then(|ext| iso.trimmed(ext).ok()))
                .and_then(|trimmed| normalize_curve(&trimmed, rev))
                .and_then(|crv| {
                    let pc = Line2::new(uv_fv1, uv_end - uv_fv1).ok().map(Curve2::Line)?;
                    Some((crv, pc))
                })
        } else {
            None
        };
        if let Some((crv, pc)) = extracted {
            let p0 = eval_curve(&crv, 0.0);
            let p1 = eval_curve(&crv, 1.0);
            if p0.is_some_and(|p| (p - fv1).length() <= tol)
                && p1.is_some_and(|p| (p - end).length() <= tol)
            {
                return Ok((crv, None, Some(pc)));
            }
        }
    }
    let (side, rec, on) = rib_from(plan, asks, of, patch, r, end, fv1, tol, res, budget, stop)?;
    let nurbs = to_curve(&side).map_err(CornerError::Mixed)?;
    Ok((nurbs, rec, on))
}

fn project_to_plane(p: Point3, plane: &Plane) -> Point3 {
    let n = plane.normal(Point2::ORIGIN).as_vec();
    let d = (p - plane.frame().origin()).dot(n);
    p - n * d
}

fn normalize_curve(c: &NurbsCurve<3>, reverse: bool) -> Option<NurbsCurve<3>> {
    let deg = c.knots().len().checked_sub(c.points().len() + 1)?;
    let dom = c.domain();
    let (lo, hi) = (dom.min(), dom.max());
    let span = hi - lo;
    if !(span > 0.0 && span.is_finite()) {
        return None;
    }
    let mut knots: Vec<f64> = if reverse {
        c.knots().iter().rev().map(|&k| (hi - k) / span).collect()
    } else {
        c.knots().iter().map(|&k| (k - lo) / span).collect()
    };
    // Pin exact endpoints to 0.0 and 1.0 to avoid floating-point drift.
    for k in knots.iter_mut().take(deg + 1) {
        *k = 0.0;
    }
    let len = knots.len();
    for k in knots.iter_mut().skip(len - (deg + 1)) {
        *k = 1.0;
    }
    let kv = KnotVector::new(deg, knots).ok()?;
    let mut points = c.points().to_vec();
    let mut weights = c.weights().map(<[f64]>::to_vec);
    if reverse {
        points.reverse();
        if let Some(w) = &mut weights {
            w.reverse();
        }
    }
    NurbsCurve::new(kv, points, weights).ok()
}

fn build_swept_surface(
    c_cross: &NurbsCurve<3>,
    c_ext: &NurbsCurve<3>,
    fv1: Point3,
    n_t: Vec3,
    w_ext: f64,
) -> Option<NurbsSurface<3>> {
    let deg_u = c_cross
        .knots()
        .len()
        .checked_sub(c_cross.points().len() + 1)?;
    let deg_v = c_ext.knots().len().checked_sub(c_ext.points().len() + 1)?;
    let kv_u = KnotVector::new(deg_u, c_cross.knots().to_vec()).ok()?;
    let kv_v = KnotVector::new(deg_v, c_ext.knots().to_vec()).ok()?;

    let pts_u = c_cross.points();
    let pts_v = c_ext.points();
    let w_u = c_cross.weights();
    let w_v = c_ext.weights();
    let nu = pts_u.len();
    let nv = pts_v.len();

    let mut grid_pts = Vec::with_capacity(nu * nv);
    let mut grid_w = Vec::with_capacity(nu * nv);
    let is_rat = w_u.is_some() || w_v.is_some();

    for i in 0..nu {
        let pi = Point3::new(pts_u[i][0], pts_u[i][1], pts_u[i][2]);
        let wi = w_u.map_or(1.0, |w| w[i]);
        let delta_i = (fv1 - pi).dot(n_t);
        if delta_i < -1.0e-6 * w_ext {
            return None;
        }
        let s_i = 1.0 + delta_i / w_ext;
        for j in 0..nv {
            let qj = Point3::new(pts_v[j][0], pts_v[j][1], pts_v[j][2]);
            let wj = w_v.map_or(1.0, |w| w[j]);
            let rij = pi + (qj - fv1) * s_i;
            grid_pts.push([rij.x, rij.y, rij.z]);
            grid_w.push(wi * wj);
        }
    }

    let pts_net = Net::new(nu, nv, grid_pts).ok()?;
    let w_net = if is_rat {
        Some(Net::new(nu, nv, grid_w).ok()?)
    } else {
        None
    };
    NurbsSurface::new(kv_u, kv_v, pts_net, w_net).ok()
}

fn eval_curve(c: &NurbsCurve<3>, t: f64) -> Option<Point3> {
    let p = c.point(t, Approach::Above).ok()?;
    Some(Point3::new(p[0], p[1], p[2]))
}

fn eval_surface(s: &NurbsSurface<3>, u: f64, v: f64) -> Option<Point3> {
    let p = s.point([u, v], [Approach::Above, Approach::Above]).ok()?;
    Some(Point3::new(p[0], p[1], p[2]))
}

/// Solves `(fv1 - C_ext(v)) · n_re = target` for `v in [0, 1]` by monotone bisection.
fn solve_v_star(c_ext: &NurbsCurve<3>, fv1: Point3, n_re: Vec3, target: f64) -> Option<f64> {
    let beta = |v: f64| -> Option<f64> { Some((fv1 - eval_curve(c_ext, v)?).dot(n_re)) };
    let b0 = beta(0.0)?;
    let b1 = beta(1.0)?;
    if target <= b0 + 1.0e-15 {
        return Some(0.0);
    }
    if target >= b1 - 1.0e-15 {
        return Some(1.0);
    }
    if !(b1 > b0) {
        return None;
    }
    let mut lo = 0.0_f64;
    let mut hi = 1.0_f64;
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if beta(mid)? < target {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo <= 1.0e-14 {
            break;
        }
    }
    Some(0.5 * (lo + hi))
}

fn build_u0_trimmed_curve(
    c_ext: &NurbsCurve<3>,
    p_cross0: Point3,
    fv1: Point3,
    s0: f64,
    v_star_0: f64,
) -> Option<NurbsCurve<3>> {
    let deg = c_ext.knots().len().checked_sub(c_ext.points().len() + 1)?;
    let kv = KnotVector::new(deg, c_ext.knots().to_vec()).ok()?;
    let pts: Vec<[f64; 3]> = c_ext
        .points()
        .iter()
        .map(|&q| {
            let p = p_cross0 + (Point3::new(q[0], q[1], q[2]) - fv1) * s0;
            [p.x, p.y, p.z]
        })
        .collect();
    let weights = c_ext.weights().map(<[f64]>::to_vec);
    let full = NurbsCurve::new(kv, pts, weights).ok()?;
    let range = Extent1d::new(0.0, v_star_0)?;
    full.trimmed(range).ok()
}

#[allow(clippy::too_many_arguments)]
fn fit_deck_intersection(
    surf: &NurbsSurface<3>,
    c_cross: &NurbsCurve<3>,
    c_ext: &NurbsCurve<3>,
    re_plane: &Plane,
    fv1: Point3,
    p_ext1: Point3,
    p_eu: Point3,
    n_t: Vec3,
    n_re: Vec3,
    w_ext: f64,
    v_star_0: f64,
    tol: f64,
) -> Option<(NurbsCurve<3>, NurbsCurve<2>)> {
    let target_err = (0.05 * tol).clamp(1.0e-9, 1.0e-6);
    for n in [24_usize, 48, 96] {
        let mut uvs = Vec::with_capacity(n + 1);
        let mut xyzs = Vec::with_capacity(n + 1);
        for k in 0..=n {
            // Quadratic clustering toward `u = 1` (`p_ext1`) keeps both `du/ds` and `dv/ds`
            // well-resolved even for mixed G1+G2 corners where `1 - v ~ (1 - u)^(2/3)`.
            let frac = k as f64 / n as f64;
            let u = 1.0 - frac * frac;
            let (uv, xyz) = if k == 0 {
                ([1.0, 1.0], [p_ext1.x, p_ext1.y, p_ext1.z])
            } else if k == n {
                ([0.0, v_star_0], [p_eu.x, p_eu.y, p_eu.z])
            } else {
                let pc = eval_curve(c_cross, u)?;
                let s_u = 1.0 + (fv1 - pc).dot(n_t) / w_ext;
                let h_u = (pc - p_ext1).dot(n_re);
                let v = solve_v_star(c_ext, fv1, n_re, h_u / s_u)?;
                let p3 = project_to_plane(eval_surface(surf, u, v)?, re_plane);
                ([u, v], [p3.x, p3.y, p3.z])
            };
            uvs.push(uv);
            xyzs.push(xyz);
        }
        // Cumulative 3D chord-length parameterization normalized to `[0, 1]` keeps both
        // `du/dt` and `dv/dt` bounded everywhere regardless of the G1/G2 contact-order ratio.
        let mut ts = Vec::with_capacity(n + 1);
        ts.push(0.0);
        let mut total = 0.0_f64;
        for k in 1..=n {
            let a = xyzs[k - 1];
            let b = xyzs[k];
            let d = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt();
            total += d.max(1.0e-12);
            ts.push(total);
        }
        if !(total > 0.0 && total.is_finite()) {
            return None;
        }
        for t in &mut ts {
            *t /= total;
        }
        ts[0] = 0.0;
        ts[n] = 1.0;

        let crv_uv = interpolate(&uvs, &ts, 3, &End::Point, &End::Point)
            .ok()?
            .into_curve()
            .ok()?;
        let crv_3d = interpolate(&xyzs, &ts, 3, &End::Point, &End::Point)
            .ok()?
            .into_curve()
            .ok()?;

        // Verify midpoint agreement between `S(crv_uv(t))` and `crv_3d(t)`.
        let mut max_err = 0.0_f64;
        for k in 0..n {
            let tm = 0.5 * (ts[k] + ts[k + 1]);
            let uv = crv_uv.point(tm, Approach::Above).ok()?;
            let p_surf = eval_surface(surf, uv[0].clamp(0.0, 1.0), uv[1].clamp(0.0, 1.0))?;
            let p_crv = crv_3d.point(tm, Approach::Above).ok()?;
            let err = (p_surf - Point3::new(p_crv[0], p_crv[1], p_crv[2])).length();
            max_err = max_err.max(err);
        }
        if max_err <= target_err || n == 96 {
            return Some((crv_3d, crv_uv));
        }
    }
    None
}
