// Written for solidcorex. Apache-2.0.
//! Non-local foreign-obstacle stop and cut-under handler for the Tier-3 spatial blend planner.
//!
//! Acts directly on exact-verified [`ForeignObstructionEvent`]s returned by the spatial oracle
//! and [`super::refine::refine_candidates`], replacing ad-hoc per-feature wall/boss/riser checks
//! with a single geometric construction:
//! 1. Build the rolling-ball spandrel tool solid `T_blend` along each obstructed edge.
//! 2. Under [`WallFoot::Stop`], clip `T_blend` against each planar or cylindrical foreign
//!    obstacle's keep-column carried into the blend band along the support normal.
//! 3. Under [`WallFoot::CutUnder`], leave `T_blend` unclipped so the blend cuts cleanly beneath
//!    the overhanging wall.
//! 4. Apply `scx_boolean::boolean`, compose `Changes` and `Report`, and stamp
//!    [`Owed::Tier3SpatialPlan`] (Q6).

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, EdgeId, EdgeShape, FaceId,
    op::{Cx, Done, Report, settle},
};
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_make::{PatchSide, block, cylinder, loft::loft_capped};
use scx_num::{
    budget::Exhausted,
    cert::Owed,
    extent1d::Extent1d,
    fmath,
    frame::{Frame, Sense},
    units::Length,
    vector2d::{Point2, Vec2},
    vector3d::{Point3, Vec3},
};
use scx_surface::{
    Surface,
    blend::{Blend, Side, Support},
};

use crate::{BlendAsk, BlendOptions, Blended, InsertError, MadeBlend, MadeFace, Size, WallFoot};

use super::{
    footprint::{FootprintRange, setback_for_radius},
    gear1::{
        SelectedEdgeInfo, curve_tangent_unit, edge_dihedral_and_convexity, face_outward_normal,
        into_face_direction,
    },
    refine::{ForeignObstructionEvent, HoldLineStation},
    sliver::canonicalize_warnings,
};

/// Build a blend trimmed against non-local foreign wall/boss obstructions (`WallFoot::Stop`)
/// or cut cleanly underneath them (`WallFoot::CutUnder`).
///
/// Currently handles circular constant/variable-radius convex blends on edges where every asked
/// edge has verified [`ForeignObstructionEvent`]s and clean primary support faces. Returns
/// `Ok(None)` for unsupported sections/chamfers or if any boolean step declines, allowing the
/// caller to fall through cleanly.
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn build_foreign_obstruction_blend(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    events: &[ForeignObstructionEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if events.is_empty() || asks.is_empty() {
        return Ok(None);
    }

    // Group confirmed obstacle faces by `blend_edge`.
    let mut obs_by_edge: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for ev in events {
        let entry = obs_by_edge.entry(ev.blend_edge).or_default();
        if !entry.contains(&ev.obstacle_face) {
            entry.push(ev.obstacle_face);
        }
    }

    // Only take over when every asked edge is a supported round or chamfer covered by foreign
    // events (avoiding partial handling when mixed with unsupported sections).
    let mut edge_tasks: Vec<(EdgeId, usize)> = Vec::new();
    let mut seen_edges: BTreeSet<EdgeId> = BTreeSet::new();
    for (ask_idx, ask) in asks.iter().enumerate() {
        let ok_kind = match ask.size {
            Size::Chamfer(_) => matches!(ask.section, scx_surface::blend::Section::Chord),
            _ => matches!(ask.section, scx_surface::blend::Section::Circle),
        };
        if !ok_kind {
            return Ok(None);
        }
        for &eid in &ask.edges {
            if !obs_by_edge.contains_key(&eid) {
                return Ok(None);
            }
            if seen_edges.insert(eid) {
                edge_tasks.push((eid, ask_idx));
            }
        }
    }
    if edge_tasks.is_empty() {
        return Ok(None);
    }

    let owed_mark = cx.scratch.owed_mark();
    let mut current_body = body.clone();
    let mut composed_changes: Option<scx_brep::Changes> = None;
    let mut composed_report = Report::empty(0);

    let mut built_edges: Vec<(SelectedEdgeInfo, Vec<HoldLineStation>)> = Vec::new();
    let mut all_analytic = true;

    for (edge_id, ask_idx) in edge_tasks {
        let Some(ask) = asks.get(ask_idx) else {
            return Ok(None);
        };
        let Some(pair) = body.edge_face_pair(edge_id) else {
            return Ok(None);
        };
        let faces = if pair[0] <= pair[1] {
            pair
        } else {
            [pair[1], pair[0]]
        };
        let (dihedral_rad, is_convex) = edge_dihedral_and_convexity(body, edge_id, faces);
        if !is_convex {
            return Ok(None);
        }
        let footprint = FootprintRange::from_ask(ask, dihedral_rad);
        let info = SelectedEdgeInfo {
            edge: edge_id,
            ask_index: ask_idx,
            faces,
            is_convex,
            dihedral_rad,
            footprint,
        };

        let stations = build_rolling_ball_stations(body, ask, info);
        if stations.len() < 2 {
            return Ok(None);
        }
        let Some((mut tool, edge_analytic)) = (if matches!(ask.size, Size::Chamfer(_)) {
            super::hold_line::try_extrude_straight_chamfer_tool(body, info, ask, true, None, cx)?
                .map(|t| (t, true))
        } else {
            loft_flush_spandrel_tool(body.resolution(), &stations, is_convex, cx)?
        }) else {
            return Ok(None);
        };
        all_analytic &= edge_analytic;

        // Under WallFoot::Stop, clip the blend tool solid against every foreign obstacle's
        // keep-column carried into the blend band along the incident support normal.
        if matches!(opts.wall_foot, WallFoot::Stop)
            && let Some(obs_faces) = obs_by_edge.get(&edge_id)
        {
            for &obs_fid in obs_faces {
                let Some(keep_prism) = build_obstacle_keep_volume(body, info, obs_fid, cx)? else {
                    continue;
                };
                let Some(clipped) = super::boolean_fast::boolean_with_facts(
                    &tool,
                    &keep_prism,
                    BooleanOp::Subtract,
                    &[],
                    cx,
                )?
                else {
                    return Ok(None);
                };
                tool = clipped.body;
            }
        }

        let mut hint_faces = Vec::new();
        if let Some(ch) = &composed_changes {
            hint_faces.extend(ch.faces.kept(info.faces[0]));
            hint_faces.extend(ch.faces.kept(info.faces[1]));
        } else {
            hint_faces.push(info.faces[0]);
            hint_faces.push(info.faces[1]);
        }
        let Some(done_bool) = super::boolean_fast::boolean_with_facts(
            &current_body,
            &tool,
            BooleanOp::Subtract,
            &hint_faces,
            cx,
        )?
        else {
            return Ok(None);
        };
        composed_changes = Some(match composed_changes {
            None => done_bool.changes,
            Some(prev) => prev.then(done_bool.changes, &done_bool.body, |o| o),
        });
        composed_report = composed_report.then(done_bool.report);
        current_body = done_bool.body;
        built_edges.push((info, stations));
    }

    let Some(final_changes) = composed_changes else {
        return Ok(None);
    };

    let mut made = Vec::new();
    for (info, stations) in &built_edges {
        if let Some(ask) = asks.get(info.ask_index) {
            made.extend(collect_rolled_made_faces(
                body,
                &current_body,
                &final_changes,
                *info,
                stations,
                ask,
            ));
        }
    }

    // Q6 selective certification: exact analytic Cylinder/Plane tools certify cleanly;
    // only NURBS loft fallbacks stamp Owed::Tier3SpatialPlan.
    if !all_analytic {
        cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    }
    let owed_warnings = settle(&mut current_body, cx.scratch, owed_mark);
    composed_report.warnings.extend(owed_warnings);
    canonicalize_warnings(&mut composed_report.warnings);

    let report = Report {
        warnings: composed_report.warnings,
        skipped: Vec::new(),
        raised: composed_report.raised,
        work: composed_report.work,
        closed: composed_report.closed,
    };
    let done = Done::new(current_body, final_changes, report);
    Ok(Some(Blended::new(done, made, Vec::new())))
}

/// Construct rolling-ball cross-section stations along `info.edge` on its two primary support
/// faces `info.faces`.
pub(crate) fn build_rolling_ball_stations(
    body: &Brep,
    ask: &BlendAsk,
    info: SelectedEdgeInfo,
) -> Vec<HoldLineStation> {
    let (Some(edge_view), Some(f0), Some(f1)) = (
        body.edge(info.edge),
        body.face(info.faces[0]),
        body.face(info.faces[1]),
    ) else {
        return Vec::new();
    };
    let EdgeShape::Curve { curve, interval } = edge_view.shape() else {
        return Vec::new();
    };
    let is_straight = matches!(curve, Curve::Line(_))
        && matches!(f0.surface(), Surface::Plane(_))
        && matches!(f1.surface(), Surface::Plane(_));
    let n_stations: usize = if is_straight && !matches!(ask.size, Size::Law(_)) {
        3
    } else {
        9
    };
    let denom = f64::from(u32::try_from(n_stations - 1).unwrap_or(1));
    let lo = interval.min();
    let span = interval.max() - lo;
    let side_sign = if info.is_convex { -1.0 } else { 1.0 };

    let mut stations = Vec::with_capacity(n_stations);
    for k in 0..n_stations {
        let tau = f64::from(u32::try_from(k).unwrap_or(0)) / denom;
        let t = lo + tau * span;
        let e_pt = curve.point(t);
        let (Some(uv0), Some(uv1)) = (f0.uv_on_edge(info.edge, t), f1.uv_on_edge(info.edge, t))
        else {
            continue;
        };
        let (Some(n0), Some(n1), Some(t_dir)) = (
            face_outward_normal(body, info.faces[0], uv0),
            face_outward_normal(body, info.faces[1], uv1),
            curve_tangent_unit(curve, t),
        ) else {
            continue;
        };
        let u0 = into_face_direction(f0, info.edge, t, n0, t_dir);
        let u1 = into_face_direction(f1, info.edge, t, n1, t_dir);
        let r = FootprintRange::evaluate_at(ask, tau, info.dihedral_rad);
        let s = setback_for_radius(r, info.dihedral_rad);
        if !r.is_finite() || r <= 1.0e-7 || !s.is_finite() || s <= 1.0e-7 {
            continue;
        }
        let p0 = e_pt + u0 * s;
        let p1 = e_pt + u1 * s;
        let c0 = p0 + n0 * (side_sign * r);
        let c1 = p1 + n1 * (side_sign * r);
        let center = Point3::new(
            0.5 * (c0.x + c1.x),
            0.5 * (c0.y + c1.y),
            0.5 * (c0.z + c1.z),
        );
        stations.push(HoldLineStation {
            cliff_param: t,
            cliff_point: p1,
            kept_uv: uv0,
            kept_point: p0,
            kept_normal: n0,
            center,
            effective_r: r,
            edge_point: e_pt,
        });
    }
    stations
}

/// Loft a rolling-ball spandrel tool whose closing faces stay flush with the original sharp
/// edge corner (`p0 -> arc -> p1 -> edge_point -> p0`), so the tool strictly encloses only the
/// fillet spandrel inside the support wedge and never clips overhanging bosses above the
/// support plane under [`WallFoot::CutUnder`].
fn loft_flush_spandrel_tool(
    resolution: scx_num::units::Resolution,
    stations: &[HoldLineStation],
    is_convex: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, bool)>, InsertError> {
    let n = stations.len();
    if n < 2 {
        return Ok(None);
    }
    // Extrapolate start and end stations slightly past open edge ends to avoid coplanar end caps.
    let mut ext = Vec::with_capacity(n);
    for (i, &st) in stations.iter().enumerate() {
        let shifted = if i == 0
            && let Some(&next) = stations.get(1)
        {
            extrapolate_st(&st, &next, 0.08)
        } else if i + 1 == n
            && let Some(&prev) = stations.get(n - 2)
        {
            extrapolate_st(&st, &prev, 0.08)
        } else {
            st
        };
        ext.push(shifted);
    }

    if let Some(extruded) =
        super::hold_line::try_extrude_straight_tool(resolution, &ext, is_convex, true, cx)?
    {
        return Ok(Some((extruded, true)));
    }

    let mut sections: Vec<Vec<PatchSide>> = Vec::with_capacity(ext.len());
    for st in &ext {
        let Some(loop_sides) = build_flush_spandrel_loop(st) else {
            return Ok(None);
        };
        sections.push(loop_sides);
    }
    let degree = if ext.len() <= 3 { 1 } else { 3 };
    match loft_capped(&sections, degree, cx) {
        Ok(made) => Ok(Some((made.body, false))),
        Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
            Err(InsertError::Exhausted(Exhausted {
                limit: cx.settings.budget().limit(),
            }))
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

fn extrapolate_st(end: &HoldLineStation, nb: &HoldLineStation, frac: f64) -> HoldLineStation {
    let shift = |a: Point3, b: Point3| a + (a - b) * frac;
    HoldLineStation {
        cliff_param: end.cliff_param,
        cliff_point: shift(end.cliff_point, nb.cliff_point),
        kept_uv: end.kept_uv,
        kept_point: shift(end.kept_point, nb.kept_point),
        kept_normal: end.kept_normal,
        center: shift(end.center, nb.center),
        effective_r: end.effective_r,
        edge_point: shift(end.edge_point, nb.edge_point),
    }
}

fn build_flush_spandrel_loop(st: &HoldLineStation) -> Option<Vec<PatchSide>> {
    let r = st.effective_r;
    if !r.is_finite() || r <= 1.0e-7 {
        return None;
    }
    let vk = st.kept_point - st.center;
    let vc = st.cliff_point - st.center;
    let lk = vk.length();
    let lc = vc.length();
    if lk <= 1.0e-9 || lc <= 1.0e-9 {
        return None;
    }
    let ux = Vec3::new(vk.x / lk, vk.y / lk, vk.z / lk);
    let uc = Vec3::new(vc.x / lc, vc.y / lc, vc.z / lc);
    let z_raw = ux.cross(uc);
    let zl = z_raw.length();
    if !zl.is_finite() || zl <= 1.0e-9 {
        return None;
    }
    let uz = Vec3::new(z_raw.x / zl, z_raw.y / zl, z_raw.z / zl);
    let uy = uz.cross(ux);
    let frame = Frame::from_axes(st.center, ux, uz).ok()?;
    let arc_circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
    let mut sweep = fmath::atan2(uy.dot(uc).clamp(-1.0, 1.0), ux.dot(uc).clamp(-1.0, 1.0));
    if sweep < 0.0 {
        sweep += 2.0 * PI;
    }
    if sweep <= 1.0e-6 || sweep >= PI - 1.0e-4 {
        return None;
    }
    let arc_ivl = Extent1d::new(0.0, sweep)?;

    let d1 = st.edge_point - st.cliff_point;
    let l1 = d1.length();
    let d2 = st.kept_point - st.edge_point;
    let l2 = d2.length();
    if l1 <= 1.0e-9 || l2 <= 1.0e-9 {
        return None;
    }
    let l1_curve = Line::new(st.cliff_point, Vec3::new(d1.x / l1, d1.y / l1, d1.z / l1)).ok()?;
    let l2_curve = Line::new(st.edge_point, Vec3::new(d2.x / l2, d2.y / l2, d2.z / l2)).ok()?;
    Some(vec![
        PatchSide::new(Curve::Circle(arc_circle), arc_ivl),
        PatchSide::new(Curve::Line(l1_curve), Extent1d::new(0.0, l1)?),
        PatchSide::new(Curve::Line(l2_curve), Extent1d::new(0.0, l2)?),
    ])
}

/// Construct the solid keep-column for a planar or cylindrical foreign obstacle face
/// (`WallFoot::Stop`), extending behind the obstacle wall and downward into the blend band
/// along the support normal while preserving exact lateral bounds along the blend edge.
fn build_obstacle_keep_volume(
    body: &Brep,
    info: SelectedEdgeInfo,
    obs_fid: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let (Some(obs_face), Some(edge_view)) = (body.face(obs_fid), body.edge(info.edge)) else {
        return Ok(None);
    };
    let Some(obs_box) = obs_face.bounding_box() else {
        return Ok(None);
    };
    let Some(edge_box) = edge_view.bounding_box() else {
        return Ok(None);
    };
    let Some(edge_mid) = edge_view.middle() else {
        return Ok(None);
    };
    let r_pad = info.footprint.r_eff_max * 2.5 + 1.0;

    match obs_face.surface() {
        Surface::Plane(plane) => {
            // Outward normal of the obstacle face; flip if pointing away from the blend edge.
            let uv = obs_face.uv_box().map_or(Point2::ORIGIN, |b| {
                Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y))
            });
            let n_obs = face_outward_normal(body, obs_fid, uv)
                .unwrap_or_else(|| plane.frame().z().as_vec());
            let obs_center = Point3::new(
                0.5 * (obs_box.min().x + obs_box.max().x),
                0.5 * (obs_box.min().y + obs_box.max().y),
                0.5 * (obs_box.min().z + obs_box.max().z),
            );
            // Require the obstacle wall to face toward the blend edge (protruding wall/riser).
            if (edge_mid - obs_center).dot(n_obs) <= 1.0e-5 {
                return Ok(None);
            }

            // Build an orthonormal basis:
            // - `into_obs = -n_obs` (depth behind obstacle wall)
            // - `axis_e` (along the blend edge tangent projected into the obstacle plane)
            // - `axis_h` (height / normal-to-support axis)
            let into_obs = Vec3::new(-n_obs.x, -n_obs.y, -n_obs.z);
            let e_tan = match edge_view.shape() {
                EdgeShape::Curve { curve, interval } => {
                    curve_tangent_unit(curve, 0.5 * (interval.min() + interval.max()))
                        .unwrap_or_else(|| plane.frame().x().as_vec())
                }
                EdgeShape::Collapsed => plane.frame().x().as_vec(),
            };
            let proj_e = e_tan - into_obs * e_tan.dot(into_obs);
            let pe_len = proj_e.length();
            let axis_e = if pe_len > 1.0e-6 {
                Vec3::new(proj_e.x / pe_len, proj_e.y / pe_len, proj_e.z / pe_len)
            } else {
                plane.frame().x().as_vec()
            };
            let axis_h = axis_e.cross(into_obs);
            let ah_len = axis_h.length();
            if ah_len <= 1.0e-6 {
                return Ok(None);
            }
            let axis_h = Vec3::new(axis_h.x / ah_len, axis_h.y / ah_len, axis_h.z / ah_len);

            // Project obstacle bounding-box corners onto `(axis_e, into_obs, axis_h)`.
            let (e_lo, e_hi, d_lo, h_lo, h_hi) =
                project_box_onto_axes(&obs_box, axis_e, into_obs, axis_h);
            let (edge_e_lo, edge_e_hi, _, _, _) =
                project_box_onto_axes(&edge_box, axis_e, into_obs, axis_h);

            // Pad lateral bounds only when the obstacle spans all the way to the blend edge's
            // open ends (avoiding coplanar end grazing on full-width step risers), while keeping
            // exact lateral bounds on interior bosses!
            let lat_lo = if e_lo <= edge_e_lo + 1.0e-3 {
                e_lo - r_pad
            } else {
                e_lo
            };
            let lat_hi = if e_hi >= edge_e_hi - 1.0e-3 {
                e_hi + r_pad
            } else {
                e_hi
            };
            let depth_lo = d_lo;
            let depth_hi = d_lo + r_pad * 1.5;
            let height_lo = h_lo - r_pad;
            let height_hi = h_hi + r_pad;

            let sx = lat_hi - lat_lo;
            let sy = depth_hi - depth_lo;
            let sz = height_hi - height_lo;
            if sx <= 1.0e-6 || sy <= 1.0e-6 || sz <= 1.0e-6 {
                return Ok(None);
            }
            let origin =
                Point3::ORIGIN + axis_e * lat_lo + into_obs * depth_lo + axis_h * height_lo;
            let Ok(frame) = Frame::from_axes(origin, axis_e, axis_h) else {
                return Ok(None);
            };
            match block(
                &frame,
                [
                    Length::from_mm(sx),
                    Length::from_mm(sy),
                    Length::from_mm(sz),
                ],
                cx,
            ) {
                Ok(made) => Ok(Some(made.body)),
                Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
                    Err(InsertError::Exhausted(Exhausted {
                        limit: cx.settings.budget().limit(),
                    }))
                }
                Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
                    Err(InsertError::Stopped)
                }
                Err(_) => Ok(None),
            }
        }
        Surface::Cylinder(cyl) => {
            let axis = cyl.frame().z().as_vec();
            let orig = cyl.frame().origin();
            let (_, _, _, h_lo, h_hi) = project_box_onto_axes(
                &obs_box,
                cyl.frame().x().as_vec(),
                cyl.frame().y().as_vec(),
                axis,
            );
            let o_h = Vec3::new(orig.x, orig.y, orig.z).dot(axis);
            let start_h = h_lo - o_h - r_pad;
            let total_h = (h_hi - h_lo) + 2.0 * r_pad;
            if total_h <= 1.0e-6 {
                return Ok(None);
            }
            let base_pt = orig + axis * start_h;
            let Ok(frame) = Frame::from_axes(base_pt, cyl.frame().x().as_vec(), axis) else {
                return Ok(None);
            };
            match cylinder(&frame, cyl.radius(), Length::from_mm(total_h), cx) {
                Ok(made) => Ok(Some(made.body)),
                Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
                    Err(InsertError::Exhausted(Exhausted {
                        limit: cx.settings.budget().limit(),
                    }))
                }
                Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
                    Err(InsertError::Stopped)
                }
                Err(_) => Ok(None),
            }
        }
        _ => Ok(None),
    }
}

fn project_box_onto_axes(
    bx: &scx_num::extent3d::Extent3d,
    ax: Vec3,
    ay: Vec3,
    az: Vec3,
) -> (f64, f64, f64, f64, f64) {
    let lo = bx.min();
    let hi = bx.max();
    let xs = [lo.x, hi.x];
    let ys = [lo.y, hi.y];
    let zs = [lo.z, hi.z];
    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut y_min = f64::INFINITY;
    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    for &x in &xs {
        for &y in &ys {
            for &z in &zs {
                let v = Vec3::new(x, y, z);
                let px = v.dot(ax);
                let py = v.dot(ay);
                let pz = v.dot(az);
                x_min = x_min.min(px);
                x_max = x_max.max(px);
                y_min = y_min.min(py);
                z_min = z_min.min(pz);
                z_max = z_max.max(pz);
            }
        }
    }
    (x_min, x_max, y_min, z_min, z_max)
}

/// Record newly created blend faces on `result` as [`MadeBlend::Rolled`] so downstream
/// consumers (`scx-offset`, `scx-local`, `scx-record`) recognize the blend provenance.
pub(crate) fn collect_rolled_made_faces(
    orig: &Brep,
    result: &Brep,
    changes: &scx_brep::Changes,
    info: SelectedEdgeInfo,
    stations: &[HoldLineStation],
    ask: &BlendAsk,
) -> Vec<MadeFace> {
    let (Some(f0), Some(f1), Some(first), Some(last)) = (
        orig.face(info.faces[0]),
        orig.face(info.faces[1]),
        stations.first(),
        stations.last(),
    ) else {
        return Vec::new();
    };
    let spine_dir = last.center - first.center;
    let spine_len = spine_dir.length();
    let spine_curve = if spine_len > 1.0e-9 {
        let Ok(line) = Line::new(
            first.center,
            Vec3::new(
                spine_dir.x / spine_len,
                spine_dir.y / spine_len,
                spine_dir.z / spine_len,
            ),
        ) else {
            return Vec::new();
        };
        Curve::Line(line)
    } else if let Some(ev) = orig.edge(info.edge)
        && let EdgeShape::Curve { curve, .. } = ev.shape()
    {
        curve.clone()
    } else {
        return Vec::new();
    };

    let Ok(rail_line) = Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)) else {
        return Vec::new();
    };
    let side = if info.is_convex {
        Side::Back
    } else {
        Side::Front
    };
    let sup0 = Support::new(
        Arc::new(f0.surface().clone()),
        side,
        Curve2::Line(rail_line),
    );
    let sup1 = Support::new(
        Arc::new(f1.surface().clone()),
        side,
        Curve2::Line(rail_line),
    );
    let def_size = scx_surface::blend::Size::Constant(Length::from_mm(info.footprint.r_eff_max));
    let Ok(blend_def) = Blend::new([sup0, sup1], spine_curve, def_size, ask.section) else {
        return Vec::new();
    };

    let is_chamfer = matches!(ask.size, Size::Chamfer(_));
    let mid = stations.get(stations.len() / 2).copied().unwrap_or(*first);
    let r = mid.effective_r.max(0.1);
    let mut out = Vec::new();
    for &(fid, _) in &changes.faces.created {
        let Some(f) = result.face(fid) else {
            continue;
        };
        if !is_chamfer && matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        let Some(fb) = f.bounding_box() else {
            continue;
        };
        let lo = fb.min();
        let hi = fb.max();
        let near = |p: Point3| {
            p.x >= lo.x - r * 0.5
                && p.x <= hi.x + r * 0.5
                && p.y >= lo.y - r * 0.5
                && p.y <= hi.y + r * 0.5
                && p.z >= lo.z - r * 0.5
                && p.z <= hi.z + r * 0.5
        };
        if near(mid.kept_point) || near(mid.cliff_point) {
            out.push(MadeFace {
                face: fid,
                edge: info.edge,
                chain: 0,
                ask: info.ask_index,
                blend: MadeBlend::Rolled(blend_def.clone()),
            });
        }
    }
    out
}
