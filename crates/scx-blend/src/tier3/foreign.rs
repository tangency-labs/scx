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
use scx_make::{PatchSide, block, cone, cylinder, extrude, loft::loft_capped, sphere, torus};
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
    blend::{Blend, Section, Side, Support},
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

/// Build a blend trimmed against non-local foreign wall/boss/hole obstructions
/// (`WallFoot::Stop`) or cut cleanly underneath them (`WallFoot::CutUnder`).
///
/// Handles both convex (`BooleanOp::Subtract`) and concave (`BooleanOp::Union`) edges across
/// `Circle`, `Conic`, `Smooth` (G2), and `Chamfer` sections, including:
/// - Convex blend + Boss (`WallFoot::Stop`): clips `T_blend` against boss keep-volume
///   (exact inner-loop prism extrusion, Cylinder, Cone, Sphere, Torus, or planar wall).
/// - Convex blend + Hole/Pocket: leaves `T_blend` unclipped so subtraction naturally trims the void.
/// - Concave blend + Boss: leaves `T_blend` unclipped so union keeps the boss standing through.
/// - Concave blend + Hole/Pocket: clips `T_blend` against the hole mouth's straight-up void column.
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
            Size::Chamfer(_) => matches!(ask.section, Section::Chord),
            _ => matches!(
                ask.section,
                Section::Circle | Section::Conic(_) | Section::Smooth { .. }
            ),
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
        let footprint = FootprintRange::from_ask(ask, dihedral_rad);
        let info = SelectedEdgeInfo {
            edge: edge_id,
            ask_index: ask_idx,
            faces,
            is_convex,
            dihedral_rad,
            footprint,
        };

        // Avoid attempting a coarse lofted spandrel boolean along strongly curved/twisted
        // non-analytic double-NURBS edges (e.g. `twisted_bar`) where there is no interior
        // boss/hole loop on a planar support face.
        let both_nurbs = body
            .face(faces[0])
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
            && body
                .face(faces[1])
                .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
        if both_nurbs {
            let has_inner_loop = body.face(faces[0]).is_some_and(|f| f.loops().len() > 1)
                || body.face(faces[1]).is_some_and(|f| f.loops().len() > 1);
            if !has_inner_loop {
                return Ok(None);
            }
        }

        // If an endpoint of this open blend edge sits directly on a non-planar/curved opening
        // wall (e.g. a single picked span of an edge parted by a hole in `step_edge_pocket` /
        // `one_piece_past_opening`), or meets a slanted planar end face that requires exact
        // slanted-plane end trimming, decline rather than emitting an unclipped square cap.
        if endpoint_meets_non_planar_face(body, edge_id, faces)
            || super::hold_line::slanted_end_plane(body, edge_id, faces, true).is_some()
            || super::hold_line::slanted_end_plane(body, edge_id, faces, false).is_some()
        {
            return Ok(None);
        }

        let stations = build_rolling_ball_stations(body, ask, info);
        if !matches!(ask.size, Size::Chamfer(_)) && stations.len() < 2 {
            return Ok(None);
        }
        let Some((mut tool, edge_analytic)) =
            build_foreign_spandrel_tool(body, info, ask, &stations, cx)?
        else {
            return Ok(None);
        };
        all_analytic &= edge_analytic;

        // Symmetric clipping rule:
        // - Convex + WallFoot::Stop: clip against protruding Boss keep-volumes (leave Holes unclipped).
        // - Concave: clip against recessed Void/Hole mouth columns (leave Bosses unclipped).
        let need_clip = !is_convex || matches!(opts.wall_foot, WallFoot::Stop);
        if need_clip && let Some(obs_faces) = obs_by_edge.get(&edge_id) {
            let mut extruded_loops: BTreeSet<(FaceId, usize)> = BTreeSet::new();
            for &obs_fid in obs_faces {
                let kind = classify_obstacle_kind(body, info, obs_fid);
                let should_clip = matches!(
                    (is_convex, kind),
                    (true, ObstacleKind::Boss) | (false, ObstacleKind::Void)
                );
                if !should_clip {
                    continue;
                }
                let keep_prism = match try_build_inner_loop_column(
                    body,
                    info,
                    obs_fid,
                    is_convex,
                    &extruded_loops,
                    cx,
                )? {
                    InnerLoopColumn::Built(sup_f, loop_idx, loop_solid) => {
                        extruded_loops.insert((sup_f, loop_idx));
                        Some(loop_solid)
                    }
                    InnerLoopColumn::AlreadyHandled => continue,
                    InnerLoopColumn::NotApplicable => {
                        build_obstacle_keep_volume(body, info, obs_fid, is_convex, cx)?
                    }
                };
                // Never silently skip an obstacle whose keep volume could not be built — decline
                // cleanly so a blend under WallFoot::Stop never cuts under a boss/cone/sphere.
                let Some(keep_prism) = keep_prism else {
                    return Ok(None);
                };
                let Some(clipped_tool) =
                    clip_tool_by_keep_volume(body, &tool, &keep_prism, obs_fid, is_convex, cx)?
                else {
                    return Ok(None);
                };
                tool = clipped_tool;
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
        let bool_op = if is_convex {
            BooleanOp::Subtract
        } else {
            BooleanOp::Union
        };
        let Some(done_bool) = super::boolean_fast::boolean_with_facts(
            &current_body,
            &tool,
            bool_op,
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

/// Construct exact rolling-ball cross-section stations along `info.edge` on its two primary
/// support faces `info.faces`, solving analytic offset intersections for `Plane + Cylinder`,
/// `Plane + Sphere`, and `Plane + Torus` pairs in addition to `Plane + Plane`.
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
        && matches!(
            (f0.surface(), f1.surface()),
            (Surface::Plane(_), Surface::Plane(_) | Surface::Cylinder(_))
                | (Surface::Cylinder(_), Surface::Plane(_))
        );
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

        // Exact analytic rolling-ball contact when a planar support meets a Cylinder, Sphere,
        // or Torus (critical for curved-wall RollPast in cylinder_cliff / sphere_cliff).
        if let Some(exact) = solve_analytic_plane_curved_station(
            f0.surface(),
            f1.surface(),
            e_pt,
            uv0,
            n0,
            n1,
            u0,
            u1,
            side_sign,
            r,
            t,
        ) {
            stations.push(exact);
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

/// Exact closed-form rolling-ball station between a `Surface::Plane` and an analytic curved
/// support (`Cylinder`, `Sphere`, or `Torus`) at edge point `e_pt`.
#[allow(clippy::too_many_arguments)]
fn solve_analytic_plane_curved_station(
    s0: &Surface,
    s1: &Surface,
    e_pt: Point3,
    uv0: Point2,
    n0: Vec3,
    n1: Vec3,
    u0: Vec3,
    u1: Vec3,
    side_sign: f64,
    r: f64,
    t: f64,
) -> Option<HoldLineStation> {
    let (plane_is_0, n_p, u_p, n_c, curved) = match (s0, s1) {
        (Surface::Plane(_), Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Torus(_)) => {
            (true, n0, u0, n1, s1)
        }
        (Surface::Cylinder(_) | Surface::Sphere(_) | Surface::Torus(_), Surface::Plane(_)) => {
            (false, n1, u1, n0, s0)
        }
        _ => return None,
    };

    // Plane offset point: ball center lies on the plane `P_off` shifted by `side_sign * r * n_p`.
    let p_off = e_pt + n_p * (side_sign * r);

    // Find the curved surface's local circle of curvature center `c_curv` and radius `r_curv`
    // in the cross-section plane through `e_pt` spanned by `(u_p, n_p)`.
    let (c_curv, r_curv, wall_convex) = match curved {
        Surface::Cylinder(cyl) => {
            let axis = cyl.frame().z().as_vec();
            let orig = cyl.frame().origin();
            // Require cylinder axis roughly parallel to the cross-section normal (perpendicular to u_p & n_p)
            // OR axis perpendicular to plane (axisymmetric boss/bore: handled by standard tangent formula).
            if axis.dot(n_p).abs() > 0.5 {
                return None;
            }
            let v = e_pt - orig;
            let c_ax = orig + axis * v.dot(axis);
            let rad_out = e_pt - c_ax;
            let wall_convex = n_c.dot(rad_out) >= 0.0;
            (c_ax, cyl.radius().mm(), wall_convex)
        }
        Surface::Sphere(sph) => {
            let c_sph = sph.frame().origin();
            let rad_out = e_pt - c_sph;
            let wall_convex = n_c.dot(rad_out) >= 0.0;
            (c_sph, sph.radius().mm(), wall_convex)
        }
        Surface::Torus(tor) => {
            let axis = tor.frame().z().as_vec();
            let orig = tor.frame().origin();
            let v = e_pt - orig;
            let rad = v - axis * v.dot(axis);
            let rl = rad.length();
            if rl <= 1.0e-9 {
                return None;
            }
            let c_tube = orig + Vec3::new(rad.x / rl, rad.y / rl, rad.z / rl) * tor.major().mm();
            let wall_convex = n_c.dot(e_pt - c_tube) >= 0.0;
            (c_tube, tor.minor().mm(), wall_convex)
        }
        _ => return None,
    };

    // Offset radius from `c_curv` to ball center:
    // - If ball moves inside the curved surface (`side_sign * wall_convex < 0` for convex blend on convex wall):
    //   `r_off = r_curv - r`
    // - Otherwise `r_off = r_curv + r`.
    let into_curv = if wall_convex { side_sign } else { -side_sign };
    let r_off = r_curv + into_curv * r;
    if !r_off.is_finite() || r_off <= 1.0e-7 {
        return None;
    }

    // Solve `|(p_off + s * u_p) - c_curv|^2 = r_off^2` for `s > 0` (choosing root closest to `e_pt`
    // moving along `u_p` into the planar face).
    let d0 = p_off - c_curv;
    let b = d0.dot(u_p);
    let c = d0.dot(d0) - r_off * r_off;
    let disc = b * b - c;
    if !disc.is_finite() || disc < 0.0 {
        return None;
    }
    let root = disc.sqrt();
    let s1_cand = -b - root;
    let s2_cand = -b + root;
    let s = match (s1_cand > 1.0e-7, s2_cand > 1.0e-7) {
        (true, true) => s1_cand.min(s2_cand),
        (true, false) => s1_cand,
        (false, true) => s2_cand,
        (false, false) => return None,
    };

    let center = p_off + u_p * s;
    let p_plane = e_pt + u_p * s;
    let vc = center - c_curv;
    let vcl = vc.length();
    if !vcl.is_finite() || vcl <= 1.0e-9 {
        return None;
    }
    let p_curved = c_curv + Vec3::new(vc.x / vcl, vc.y / vcl, vc.z / vcl) * r_curv;

    let (kept_point, cliff_point, kept_normal) = if plane_is_0 {
        (p_plane, p_curved, n_p)
    } else {
        (p_curved, p_plane, n_c)
    };
    Some(HoldLineStation {
        cliff_param: t,
        cliff_point,
        kept_uv: uv0,
        kept_point,
        kept_normal,
        center,
        effective_r: r,
        edge_point: e_pt,
    })
}

/// Loft a rolling-ball spandrel tool whose closing faces stay flush with the original sharp
/// edge corner (`p0 -> arc -> p1 -> edge_point -> p0`), so the tool strictly encloses only the
/// fillet spandrel inside the support wedge and never clips overhanging bosses above the
/// support plane under [`WallFoot::CutUnder`].
fn loft_flush_spandrel_tool(
    resolution: scx_num::units::Resolution,
    stations: &[HoldLineStation],
    is_convex: bool,
    ext_start: bool,
    ext_end: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, bool)>, InsertError> {
    let n = stations.len();
    if n < 2 {
        return Ok(None);
    }
    // Extrapolate start/end stations slightly past free open ends (never past lips/walls).
    let mut ext = Vec::with_capacity(n);
    for (i, &st) in stations.iter().enumerate() {
        let shifted = if i == 0
            && ext_start
            && let Some(&next) = stations.get(1)
        {
            extrapolate_st(&st, &next, 0.08)
        } else if i + 1 == n
            && ext_end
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
    match loft_capped(
        &sections,
        degree,
        scx_make::loft::LoftRules::for_new_loft(),
        cx,
    ) {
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

/// Build the spandrel tool solid for a foreign-obstructed edge (supports chamfers, analytic
/// straight Circle/Conic/Smooth extrusions, revolved circular rim rounds, and variable-law lofts).
fn build_foreign_spandrel_tool(
    body: &Brep,
    info: SelectedEdgeInfo,
    ask: &BlendAsk,
    stations: &[HoldLineStation],
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, bool)>, InsertError> {
    if matches!(ask.size, Size::Chamfer(_)) {
        return Ok(super::hold_line::try_extrude_straight_chamfer_tool(
            body,
            info,
            ask,
            info.is_convex,
            None,
            cx,
        )?
        .map(|t| (t, true)));
    }
    let ext_start = super::hold_line::can_extrapolate_past_end(body, info.edge, info.faces, true);
    let ext_end = super::hold_line::can_extrapolate_past_end(body, info.edge, info.faces, false);
    if !matches!(ask.section, Section::Circle) {
        let mut ext = Vec::with_capacity(stations.len());
        let n = stations.len();
        for (i, &st) in stations.iter().enumerate() {
            let shifted = if i == 0
                && ext_start
                && let Some(&next) = stations.get(1)
            {
                extrapolate_st(&st, &next, 0.08)
            } else if i + 1 == n
                && ext_end
                && let Some(&prev) = stations.get(n - 2)
            {
                extrapolate_st(&st, &prev, 0.08)
            } else {
                st
            };
            ext.push(shifted);
        }
        return Ok(super::hold_line::try_extrude_straight_tool_with_section(
            body.resolution(),
            &ext,
            ask.section,
            info.is_convex,
            info.is_convex,
            cx,
        )?
        .map(|t| (t, false)));
    }
    if let Some((revolved, analytic)) = try_revolve_foreign_rim_tool(body, info, stations, cx)? {
        return Ok(Some((revolved, analytic)));
    }
    loft_flush_spandrel_tool(
        body.resolution(),
        stations,
        info.is_convex,
        ext_start,
        ext_end,
        cx,
    )
}

/// Revolve an exact analytic torus spandrel solid when `info.edge` is a circular rim (`Curve::Circle`)
/// with constant-radius axisymmetric stations.
fn try_revolve_foreign_rim_tool(
    body: &Brep,
    info: SelectedEdgeInfo,
    stations: &[HoldLineStation],
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, bool)>, InsertError> {
    let Some(ev) = body.edge(info.edge) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(circ),
        interval,
    } = ev.shape()
    else {
        return Ok(None);
    };
    let Some(st0) = stations.first() else {
        return Ok(None);
    };
    let orig = circ.frame().origin();
    let axis = circ.frame().z().as_vec();
    let project_rz = |p: Point3| -> (f64, f64) {
        let v = p - orig;
        let h = v.dot(axis);
        let radial = v - axis * h;
        (radial.length(), h)
    };
    let (rk0, hk0) = project_rz(st0.kept_point);
    let (rc0, hc0) = project_rz(st0.cliff_point);
    let (ro0, ho0) = project_rz(st0.center);
    let (re0, he0) = project_rz(st0.edge_point);
    for st in stations {
        if (st.effective_r - st0.effective_r).abs() > 1.0e-4 * st0.effective_r.max(1.0) {
            return Ok(None);
        }
        let (rk, hk) = project_rz(st.kept_point);
        let (rc, hc) = project_rz(st.cliff_point);
        if (rk - rk0).abs() > 1.0e-4
            || (hk - hk0).abs() > 1.0e-4
            || (rc - rc0).abs() > 1.0e-4
            || (hc - hc0).abs() > 1.0e-4
        {
            return Ok(None);
        }
    }
    if rk0 <= 1.0e-4 || rc0 <= 1.0e-4 || re0 <= 1.0e-4 {
        return Ok(None);
    }

    let p_kept = Point2::new(rk0, hk0);
    let p_cliff = Point2::new(rc0, hc0);
    let p_center = Point2::new(ro0, ho0);
    let p_edge = Point2::new(re0, he0);

    let area2 = (p_cliff.x - p_kept.x) * (p_edge.y - p_kept.y)
        - (p_cliff.y - p_kept.y) * (p_edge.x - p_kept.x);
    if !area2.is_finite() || area2.abs() <= 1.0e-9 {
        return Ok(None);
    }
    let (arc_start, arc_end) = if area2 >= 0.0 {
        (p_kept, p_cliff)
    } else {
        (p_cliff, p_kept)
    };
    let v1 = arc_start - p_center;
    let v2 = arc_end - p_center;
    let cross = v1.x * v2.y - v1.y * v2.x;
    if !cross.is_finite() || cross.abs() <= 1.0e-9 {
        return Ok(None);
    }
    let sense = if cross >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    let segs = vec![
        scx_planar::Segment::Arc {
            centre: p_center,
            start: arc_start,
            end: arc_end,
            sense,
        },
        scx_planar::Segment::Line {
            start: arc_end,
            end: p_edge,
        },
        scx_planar::Segment::Line {
            start: p_edge,
            end: arc_start,
        },
    ];
    let Ok(region) = scx_planar::Region::new(segs, Vec::new(), body.resolution()) else {
        return Ok(None);
    };

    let span = (interval.max() - interval.min()).abs();
    let (rx, turn) = if span >= core::f64::consts::TAU - 1.0e-3 {
        (circ.frame().x().as_vec(), scx_make::Turn::Full)
    } else if span > 1.0e-4 {
        let p_start = circ.point(interval.min());
        let r_s = (p_start - orig) - axis * (p_start - orig).dot(axis);
        let r_l = r_s.length();
        if r_l <= 1.0e-6 {
            return Ok(None);
        }
        let rx_s = Vec3::new(r_s.x / r_l, r_s.y / r_l, r_s.z / r_l);
        let p_mid = circ.point(interval.mid());
        let r_m = (p_mid - orig) - axis * (p_mid - orig).dot(axis);
        let sign = if r_m.dot(axis.cross(rx_s)) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let pad = (span * 0.04).min(0.05);
        let (from, to) = if sign >= 0.0 {
            (-pad, span + pad)
        } else {
            (-span - pad, pad)
        };
        if to - from >= core::f64::consts::TAU - 1.0e-3 {
            return Ok(None);
        }
        (rx_s, scx_make::Turn::Partial { from, to })
    } else {
        return Ok(None);
    };

    let rz = rx.cross(axis);
    let Ok(rev_frame) = Frame::from_axes(orig, rx, rz) else {
        return Ok(None);
    };
    match scx_make::revolve(&region, &rev_frame, turn, cx) {
        Ok(made) => Ok(Some((made.body, true))),
        Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
            Err(InsertError::Exhausted(Exhausted {
                limit: cx.settings.budget().limit(),
            }))
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Classification of a non-incident foreign obstacle face relative to the blend's support faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ObstacleKind {
    /// Protruding solid feature (boss, wall, riser, sphere/torus/cone protrusion).
    Boss,
    /// Recessed void feature (drilled/tapered hole, pocket, slot, dimple cavity).
    Void,
    /// Cap or floor face parallel to the support face (top of boss / bottom of blind pocket).
    CapOrBottom,
}

fn classify_obstacle_kind(body: &Brep, info: SelectedEdgeInfo, obs_fid: FaceId) -> ObstacleKind {
    let Some(obs_face) = body.face(obs_fid) else {
        return ObstacleKind::CapOrBottom;
    };
    let uv = obs_face.uv_box().map_or(Point2::ORIGIN, |b| {
        Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y))
    });
    let p_mid = obs_face.surface().point(uv);
    let Some(n_obs) = face_outward_normal(body, obs_fid, uv) else {
        return ObstacleKind::CapOrBottom;
    };

    match obs_face.surface() {
        Surface::Cylinder(cyl) => {
            let axis = cyl.frame().z().as_vec();
            let v = p_mid - cyl.frame().origin();
            let radial = v - axis * v.dot(axis);
            if n_obs.dot(radial) >= 0.0 {
                ObstacleKind::Boss
            } else {
                ObstacleKind::Void
            }
        }
        Surface::Cone(cn) => {
            let axis = cn.frame().z().as_vec();
            let v = p_mid - cn.frame().origin();
            let radial = v - axis * v.dot(axis);
            if n_obs.dot(radial) >= 0.0 {
                ObstacleKind::Boss
            } else {
                ObstacleKind::Void
            }
        }
        Surface::Sphere(sph) => {
            let radial = p_mid - sph.frame().origin();
            if n_obs.dot(radial) >= 0.0 {
                ObstacleKind::Boss
            } else {
                ObstacleKind::Void
            }
        }
        Surface::Torus(tor) => {
            let axis = tor.frame().z().as_vec();
            let v = p_mid - tor.frame().origin();
            let rad = v - axis * v.dot(axis);
            let rl = rad.length();
            if rl <= 1.0e-9 {
                return ObstacleKind::Boss;
            }
            let c_tube = tor.frame().origin()
                + Vec3::new(rad.x / rl, rad.y / rl, rad.z / rl) * tor.major().mm();
            if n_obs.dot(p_mid - c_tube) >= 0.0 {
                ObstacleKind::Boss
            } else {
                ObstacleKind::Void
            }
        }
        _ => {
            // Check height of `obs_face` relative to whichever planar support face it borders
            // (or is closest to).
            let Some(obs_box) = obs_face.bounding_box() else {
                return ObstacleKind::CapOrBottom;
            };
            let obs_center = Point3::new(
                0.5 * (obs_box.min().x + obs_box.max().x),
                0.5 * (obs_box.min().y + obs_box.max().y),
                0.5 * (obs_box.min().z + obs_box.max().z),
            );
            for &sup_fid in &info.faces {
                let Some(sup_f) = body.face(sup_fid) else {
                    continue;
                };
                let Surface::Plane(sup_plane) = sup_f.surface() else {
                    continue;
                };
                // Check if `obs_fid` directly shares an edge with `sup_fid`.
                let shares_edge = sup_f.uses().any(|u| {
                    body.edge_face_pair(u.edge().id())
                        .is_some_and(|[a, b]| a == obs_fid || b == obs_fid)
                });
                if !shares_edge {
                    continue;
                }
                let sup_uv = sup_f.uv_box().map_or(Point2::ORIGIN, |b| {
                    Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y))
                });
                let sup_n = face_outward_normal(body, sup_fid, sup_uv)
                    .unwrap_or_else(|| sup_plane.frame().z().as_vec());
                if n_obs.dot(sup_n).abs() > 0.98 {
                    return ObstacleKind::CapOrBottom;
                }
                let h = (obs_center - sup_plane.frame().origin()).dot(sup_n);
                return if h >= 1.0e-4 {
                    ObstacleKind::Boss
                } else {
                    ObstacleKind::Void
                };
            }
            // Fallback for non-adjacent planar obstacles (e.g. step risers): treat as Boss if
            // above any support plane, otherwise Void.
            for &sup_fid in &info.faces {
                if let Some(sup_f) = body.face(sup_fid)
                    && let Surface::Plane(sup_plane) = sup_f.surface()
                {
                    let sup_uv = sup_f.uv_box().map_or(Point2::ORIGIN, |b| {
                        Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y))
                    });
                    let sup_n = face_outward_normal(body, sup_fid, sup_uv)
                        .unwrap_or_else(|| sup_plane.frame().z().as_vec());
                    if n_obs.dot(sup_n).abs() > 0.98 {
                        continue;
                    }
                    if (obs_center - sup_plane.frame().origin()).dot(sup_n) >= 1.0e-4 {
                        return ObstacleKind::Boss;
                    }
                }
            }
            ObstacleKind::Void
        }
    }
}

enum InnerLoopColumn {
    Built(FaceId, usize, Brep),
    AlreadyHandled,
    NotApplicable,
}

/// Subtract `keep_prism` from `tool`, discarding any disconnected lower re-emergence lump of
/// `tool ∩ keep_prism` that does not touch the obstacle face (`boss_out_twice`, row `PF9565`).
fn clip_tool_by_keep_volume(
    body: &Brep,
    tool: &Brep,
    keep_prism: &Brep,
    obs_fid: FaceId,
    is_convex: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    if is_convex
        && let Some(obs_f) = body.face(obs_fid)
        && !matches!(obs_f.surface(), Surface::Cylinder(_))
        && let Some(obs_box) = obs_f.bounding_box()
        && let Some(inter) = super::boolean_fast::boolean_with_facts(
            tool,
            keep_prism,
            BooleanOp::Intersect,
            &[],
            cx,
        )?
    {
        let lumps: Vec<scx_brep::RegionId> = inter.body.lumps().collect();
        if lumps.len() > 1 {
            let tol = body.resolution().zone().mm().max(1.0e-3) * 10.0;
            let olo = obs_box.min();
            let ohi = obs_box.max();
            let mut connected = Vec::new();
            for &rid in &lumps {
                let Some(reg) = inter.body.region(rid) else {
                    continue;
                };
                let mut r_touches = false;
                for sh in reg.shells() {
                    for (f, _) in sh.faces() {
                        if let Some(fb) = f.bounding_box() {
                            let flo = fb.min();
                            let fhi = fb.max();
                            if flo.x <= ohi.x + tol
                                && fhi.x >= olo.x - tol
                                && flo.y <= ohi.y + tol
                                && fhi.y >= olo.y - tol
                                && flo.z <= ohi.z + tol
                                && fhi.z >= olo.z - tol
                            {
                                r_touches = true;
                                break;
                            }
                        }
                    }
                    if r_touches {
                        break;
                    }
                }
                if r_touches {
                    connected.push(rid);
                }
            }
            if !connected.is_empty()
                && connected.len() < lumps.len()
                && let Ok((connected_keep, _)) = inter.body.part(&connected, cx.doc)
            {
                let Some(clipped) = super::boolean_fast::boolean_with_facts(
                    tool,
                    &connected_keep,
                    BooleanOp::Subtract,
                    &[],
                    cx,
                )?
                else {
                    return Ok(None);
                };
                return Ok(Some(clipped.body));
            }
        }
    }

    let Some(clipped) =
        super::boolean_fast::boolean_with_facts(tool, keep_prism, BooleanOp::Subtract, &[], cx)?
    else {
        return Ok(None);
    };
    Ok(Some(clipped.body))
}

/// If `obs_fid` borders an inner loop on a planar support face of `info`, build the exact solid
/// keep-column for that entire inner loop (extruded vertically for upright bosses or any hole
/// mouth, or intersected wall half-spaces for convex leaning planar frustum bosses).
fn try_build_inner_loop_column(
    body: &Brep,
    info: SelectedEdgeInfo,
    obs_fid: FaceId,
    is_convex: bool,
    already_extruded: &BTreeSet<(FaceId, usize)>,
    cx: &mut Cx<'_>,
) -> Result<InnerLoopColumn, InsertError> {
    let r_pad = info.footprint.r_eff_max * 2.5 + 1.0;
    for &sup_fid in &info.faces {
        let Some(sup_f) = body.face(sup_fid) else {
            continue;
        };
        let Surface::Plane(plane) = sup_f.surface() else {
            continue;
        };
        let plane_frame = *plane.frame();
        let sup_uv = sup_f.uv_box().map_or(Point2::ORIGIN, |b| {
            Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y))
        });
        let sup_n =
            face_outward_normal(body, sup_fid, sup_uv).unwrap_or_else(|| plane_frame.z().as_vec());

        for (li, lp) in sup_f.loops().enumerate() {
            if li == 0 {
                continue;
            }
            let touches_obs = lp.uses().any(|u| {
                body.edge_face_pair(u.edge().id())
                    .is_some_and(|[a, b]| a == obs_fid || b == obs_fid)
            });
            if !touches_obs {
                continue;
            }
            if already_extruded.contains(&(sup_fid, li)) {
                return Ok(InnerLoopColumn::AlreadyHandled);
            }

            // For convex blends (keeping a protruding boss), check whether every wall around the
            // inner loop is upright (extrude footprint) or leaning planar (intersect half-spaces).
            // Cones, spheres, tori, and NURBS walls follow their own surfaces via
            // `build_obstacle_keep_volume`.
            // For concave blends (keeping a hole open straight up from its mouth), ANY hole
            // mouth extrudes straight up along `sup_n`!
            if is_convex {
                let mut wall_faces: Vec<FaceId> = Vec::new();
                let mut all_upright = true;
                let mut all_planar = true;
                for u in lp.uses() {
                    let Some([a, b]) = body.edge_face_pair(u.edge().id()) else {
                        all_upright = false;
                        all_planar = false;
                        break;
                    };
                    let other = if a == sup_fid { b } else { a };
                    if !wall_faces.contains(&other) {
                        wall_faces.push(other);
                    }
                    let Some(of) = body.face(other) else {
                        all_upright = false;
                        all_planar = false;
                        break;
                    };
                    match of.surface() {
                        Surface::Plane(_) => {
                            let ouv = of.uv_box().map_or(Point2::ORIGIN, |bx| {
                                Point2::new(
                                    0.5 * (bx.min().x + bx.max().x),
                                    0.5 * (bx.min().y + bx.max().y),
                                )
                            });
                            if !face_outward_normal(body, other, ouv)
                                .is_some_and(|n| n.dot(sup_n).abs() <= 1.0e-3)
                            {
                                all_upright = false;
                            }
                        }
                        Surface::Cylinder(_) => {
                            all_planar = false;
                            let ouv = of.uv_box().map_or(Point2::ORIGIN, |bx| {
                                Point2::new(
                                    0.5 * (bx.min().x + bx.max().x),
                                    0.5 * (bx.min().y + bx.max().y),
                                )
                            });
                            if !face_outward_normal(body, other, ouv)
                                .is_some_and(|n| n.dot(sup_n).abs() <= 1.0e-3)
                            {
                                all_upright = false;
                            }
                        }
                        _ => {
                            all_upright = false;
                            all_planar = false;
                        }
                    }
                }
                if !all_upright {
                    if all_planar
                        && wall_faces.len() >= 3
                        && let Some(frustum) = build_leaning_planar_boss_intersection(
                            body,
                            info,
                            &wall_faces,
                            sup_n,
                            r_pad,
                            cx,
                        )?
                    {
                        return Ok(InnerLoopColumn::Built(sup_fid, li, frustum));
                    }
                    return Ok(InnerLoopColumn::NotApplicable);
                }
            }

            let to_2d = |p: Point3| -> Point2 {
                let v = p - plane_frame.origin();
                Point2::new(
                    v.dot(plane_frame.x().as_vec()),
                    v.dot(plane_frame.y().as_vec()),
                )
            };

            let mut segs: Vec<scx_planar::Segment> = Vec::new();
            let mut sample_pts: Vec<Point2> = Vec::new();
            let mut ok = true;
            for u in lp.uses() {
                let ev = u.edge();
                let EdgeShape::Curve { curve, interval } = ev.shape() else {
                    ok = false;
                    break;
                };
                let (t0, t1) = match u.sense() {
                    Sense::Forward => (interval.min(), interval.max()),
                    Sense::Reversed => (interval.max(), interval.min()),
                };
                let p0 = to_2d(curve.point(t0));
                let p1 = to_2d(curve.point(t1));
                let pm = to_2d(curve.point(0.5 * (t0 + t1)));
                sample_pts.push(p0);
                sample_pts.push(pm);
                match curve {
                    Curve::Line(_) => {
                        if p0.distance(p1) <= 1.0e-7 {
                            continue;
                        }
                        segs.push(scx_planar::Segment::Line { start: p0, end: p1 });
                    }
                    Curve::Circle(c) => {
                        let centre = to_2d(c.frame().origin());
                        let span = (interval.max() - interval.min()).abs();
                        if span >= core::f64::consts::TAU - 1.0e-4 {
                            let Some(seg) = scx_planar::Segment::circle_seamed_at(
                                centre,
                                c.radius().mm(),
                                p0,
                                Sense::Forward,
                            ) else {
                                ok = false;
                                break;
                            };
                            segs.push(seg);
                        } else {
                            let cross =
                                (pm.x - p0.x) * (p1.y - p0.y) - (pm.y - p0.y) * (p1.x - p0.x);
                            let sense = if cross >= 0.0 {
                                Sense::Reversed
                            } else {
                                Sense::Forward
                            };
                            segs.push(scx_planar::Segment::Arc {
                                centre,
                                start: p0,
                                end: p1,
                                sense,
                            });
                        }
                    }
                    _ => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok || segs.is_empty() {
                return Ok(InnerLoopColumn::NotApplicable);
            }
            if segs.len() > 1 {
                let mut area2 = 0.0;
                let m = sample_pts.len();
                for i in 0..m {
                    if let (Some(&a), Some(&b)) = (sample_pts.get(i), sample_pts.get((i + 1) % m)) {
                        area2 += a.x * b.y - b.x * a.y;
                    }
                }
                if area2 < 0.0 {
                    segs = segs.into_iter().rev().map(|s| s.reversed()).collect();
                }
            }
            let Ok(region) = scx_planar::Region::new(segs, Vec::new(), body.resolution()) else {
                return Ok(InnerLoopColumn::NotApplicable);
            };
            let span = scx_make::Span::new(Length::from_mm(-r_pad), Length::from_mm(r_pad));
            match extrude(&region, &plane_frame, span, cx) {
                Ok(made) => return Ok(InnerLoopColumn::Built(sup_fid, li, made.body)),
                Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
                    return Err(InsertError::Exhausted(Exhausted {
                        limit: cx.settings.budget().limit(),
                    }));
                }
                Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
                    return Err(InsertError::Stopped);
                }
                Err(_) => return Ok(InnerLoopColumn::NotApplicable),
            }
        }
    }
    Ok(InnerLoopColumn::NotApplicable)
}

/// Build the exact extended convex frustum solid for a multi-face leaning planar boss by
/// intersecting the inward half-spaces of all its planar walls inside a padded bounding box.
fn build_leaning_planar_boss_intersection(
    body: &Brep,
    info: SelectedEdgeInfo,
    wall_faces: &[FaceId],
    _sup_n: Vec3,
    r_pad: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut planes: Vec<(Point3, Vec3)> = Vec::with_capacity(wall_faces.len());
    for &wf in wall_faces {
        let Some(f) = body.face(wf) else {
            return Ok(None);
        };
        let Surface::Plane(pl) = f.surface() else {
            return Ok(None);
        };
        let Some(bx) = f.bounding_box() else {
            return Ok(None);
        };
        lo = Point3::new(
            lo.x.min(bx.min().x),
            lo.y.min(bx.min().y),
            lo.z.min(bx.min().z),
        );
        hi = Point3::new(
            hi.x.max(bx.max().x),
            hi.y.max(bx.max().y),
            hi.z.max(bx.max().z),
        );
        let uv = f.uv_box().map_or(Point2::ORIGIN, |b| {
            Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y))
        });
        let n_out = face_outward_normal(body, wf, uv).unwrap_or_else(|| pl.frame().z().as_vec());
        planes.push((pl.frame().origin(), n_out));
    }
    let pad = r_pad * 2.0 + 4.0;
    let origin = Point3::new(lo.x - pad, lo.y - pad, lo.z - pad);
    let size = [
        Length::from_mm((hi.x - lo.x) + 2.0 * pad),
        Length::from_mm((hi.y - lo.y) + 2.0 * pad),
        Length::from_mm((hi.z - lo.z) + 2.0 * pad),
    ];
    let Ok(frame) = Frame::from_axes(origin, Vec3::X, Vec3::Z) else {
        return Ok(None);
    };
    let mut solid = match block(&frame, size, cx) {
        Ok(made) => made.body,
        Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
            return Err(InsertError::Exhausted(Exhausted {
                limit: cx.settings.budget().limit(),
            }));
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => {
            return Err(InsertError::Stopped);
        }
        Err(_) => return Ok(None),
    };
    for (pt, n_out) in planes {
        let Some(clipped) = super::hold_line::clip_tool_to_plane(
            &solid,
            pt,
            n_out,
            info.footprint.r_eff_max + pad,
            cx,
        )?
        else {
            return Ok(None);
        };
        solid = clipped;
    }
    Ok(Some(solid))
}

/// Construct the solid keep-column for a planar, cylindrical, conical, spherical, or toroidal
/// foreign obstacle face, extending along the obstacle's own surface into the blend band.
fn build_obstacle_keep_volume(
    body: &Brep,
    info: SelectedEdgeInfo,
    obs_fid: FaceId,
    is_convex: bool,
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
            if !is_convex {
                return Ok(None);
            }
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

            // Project actual boundary vertices of `obs_face` onto `(axis_e, into_obs, axis_h)`
            // rather than the world-axis AABB so rotated posts (e.g. along `(0.8, 0.6)`) keep
            // exact lateral bounds with zero AABB bloat.
            let (e_lo, e_hi, h_lo, h_hi) =
                project_face_vertices_onto_axes(obs_face, &obs_box, axis_e, axis_h);
            let (edge_e_lo, edge_e_hi, _, _, _) =
                project_box_onto_axes(&edge_box, axis_e, into_obs, axis_h);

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
            let po = plane.frame().origin();
            let depth_lo = Vec3::new(po.x, po.y, po.z).dot(into_obs);
            let depth_hi = depth_lo + r_pad * 1.5;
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
        Surface::Cone(cn) => {
            let axis = cn.frame().z().as_vec();
            let orig = cn.frame().origin();
            let (_, _, _, h_lo, h_hi) = project_box_onto_axes(
                &obs_box,
                cn.frame().x().as_vec(),
                cn.frame().y().as_vec(),
                axis,
            );
            let o_h = Vec3::new(orig.x, orig.y, orig.z).dot(axis);
            let slope = cn.slope_along_z();
            let r_at = |z: f64| cn.radius().mm() + z * slope;
            let eps_r = body.resolution().zone().mm() * 4.0;
            // Extend downward (into the plate) by `r_pad` and slightly past the top without
            // needlessly pinching to a singular apex pole when the cone already ends cleanly.
            let mut z0 = h_lo - o_h - r_pad;
            let mut z1 = h_hi - o_h + 0.5_f64.min(r_pad);
            if r_at(z0) <= eps_r && slope > 1.0e-9 {
                z0 = (-cn.radius().mm() + eps_r * 2.0) / slope;
            }
            if r_at(z1) <= eps_r && slope < -1.0e-9 {
                z1 = (h_hi - o_h).min((-cn.radius().mm() + eps_r * 2.0) / slope);
            }
            let r0 = r_at(z0).max(0.0);
            let r1 = r_at(z1).max(0.0);
            let height = z1 - z0;
            if height <= 1.0e-5 || (r0 <= eps_r && r1 <= eps_r) {
                return Ok(None);
            }
            let base_pt = orig + axis * z0;
            let Ok(frame) = Frame::from_axes(base_pt, cn.frame().x().as_vec(), axis) else {
                return Ok(None);
            };
            let len0 = if r0 <= eps_r {
                Length::from_mm(0.0)
            } else {
                Length::from_mm(r0)
            };
            let len1 = if r1 <= eps_r {
                Length::from_mm(0.0)
            } else {
                Length::from_mm(r1)
            };
            match cone(&frame, [len0, len1], Length::from_mm(height), cx) {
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
        Surface::Sphere(sph) => match sphere(sph.frame(), sph.radius(), cx) {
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
        },
        Surface::Torus(tor) => match torus(tor.frame(), tor.major(), tor.minor(), cx) {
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
        },
        _ => Ok(None),
    }
}

/// Returns `true` when either end vertex of open `edge_id` touches a non-planar face outside
/// `faces` (such as a cylindrical hole wall parting an edge in `one_piece_past_opening` /
/// `step_edge_pocket`).
pub(crate) fn endpoint_meets_non_planar_face(
    body: &Brep,
    edge_id: EdgeId,
    faces: [FaceId; 2],
) -> bool {
    let Some(ev) = body.edge(edge_id) else {
        return false;
    };
    let [v0, v1] = ev.ends();
    if v0 == v1 {
        return false;
    }
    for f in body.faces() {
        let fid = f.id();
        if fid == faces[0] || fid == faces[1] {
            continue;
        }
        if matches!(f.surface(), Surface::Plane(_)) {
            continue;
        }
        if f.uses().any(|u| {
            let [a, b] = u.edge().ends();
            a == v0 || b == v0 || a == v1 || b == v1
        }) {
            return true;
        }
    }
    false
}

fn project_face_vertices_onto_axes(
    face: scx_brep::Face<'_>,
    fallback_box: &scx_num::extent3d::Extent3d,
    axis_e: Vec3,
    axis_h: Vec3,
) -> (f64, f64, f64, f64) {
    let mut e_min = f64::INFINITY;
    let mut e_max = f64::NEG_INFINITY;
    let mut h_min = f64::INFINITY;
    let mut h_max = f64::NEG_INFINITY;
    for u in face.uses() {
        if let EdgeShape::Curve { curve, interval } = u.edge().shape() {
            for t in [interval.min(), interval.mid(), interval.max()] {
                let p = curve.point(t);
                let v = Vec3::new(p.x, p.y, p.z);
                let pe = v.dot(axis_e);
                let ph = v.dot(axis_h);
                e_min = e_min.min(pe);
                e_max = e_max.max(pe);
                h_min = h_min.min(ph);
                h_max = h_max.max(ph);
            }
        }
    }
    if e_min.is_finite() && e_max.is_finite() && h_min.is_finite() && h_max.is_finite() {
        (e_min, e_max, h_min, h_max)
    } else {
        let (x0, x1, _, z0, z1) = project_box_onto_axes(fallback_box, axis_e, Vec3::Z, axis_h);
        (x0, x1, z0, z1)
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
                wedge: None,
            });
        }
    }
    out
}
