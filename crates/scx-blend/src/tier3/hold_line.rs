// Written for solidcorex. Apache-2.0.
//! Mode B sharp cliff-edge hold-line (`Edge-Face`) procedural blend builder (Milestone 2, `D4`).
//!
//! # First-Class `Definition::Blend` Hold-Line Semantics (Q5 Option B)
//!
//! Analytic straight/revolved Mode B hold-line faces remain exact `Surface::Cylinder`,
//! `Surface::Torus`, or `Surface::Plane` surfaces carrying [`MadeBlend::OnEdge`] with their
//! exact [`ExactRound`]. Non-analytic curved/NURBS Mode B hold-line faces are promoted in-place
//! into first-class [`scx_surface::Definition::Blend`] (`Surface::Procedural` wrapping a
//! [`BlendSurface`] whose [`Blend`] carries [`HoldLine`] metadata) and recorded as
//! [`MadeBlend::Rolled`], enabling `scx-record` (`SurfaceKind::BlendHoldLine`) round-tripping
//! and exact on-demand station evaluation via [`Blend::hold_line_station`].

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, EdgeId, EdgeShape, Entity, FaceId,
    op::{Cx, Done, Mm, NotHonoured, Report, Warning, WarningKind, settle},
};
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_make::{PatchSide, loft::loft_capped};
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
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    BlendSurface, Definition, Procedural, Surface,
    blend::{Blend, BlendNet, ExactRound, HoldLine, Section, Side, Support},
};

use crate::{
    BlendAsk, BlendOptions, Blended, Chamfer, EdgeOverflow, EdgeRoll, InsertError, MadeBlend,
    MadeFace, Size, WallFoot,
};

use super::{
    footprint::FootprintRange,
    gear1::{
        SelectedEdgeInfo, edge_dihedral_and_convexity, estimate_edge_to_edge_distance,
        face_outward_normal, into_face_direction,
    },
    refine::{CliffHoldLineEvent, HoldLineStation},
    sliver::canonicalize_warnings,
};

/// Build a Mode B sharp cliff-edge hold-line blend directly from refined exact `f64`
/// [`HoldLineStation`]s by lofting a watertight rolling-ball tool solid (`scx_make::loft::loft_capped`)
/// and subtracting (convex) or uniting (concave) it against `body` (`scx_boolean::boolean`).
///
/// Stamps [`Owed::Tier3SpatialPlan`] (Q6), records [`MadeBlend::OnEdge`] on the new blend
/// face(s), and emits [`WarningKind::ClampedAtCliffEdge`] (plus
/// [`WarningKind::FaceCollapsedToBoundary`] when the cliff face collapses `< eps_res`, D190).
///
/// Returns `Ok(None)` if the lofted tool solid cannot be constructed cleanly for this case.
/// Build a single Mode B sharp cliff-edge hold-line blend directly from refined exact `f64`
/// [`HoldLineStation`]s.
///
/// Convenience wrapper around [`build_cliff_hold_line_blends`] for a single event.
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn build_cliff_hold_line_blend(
    body: &Brep,
    asks: &[BlendAsk],
    event: &CliffHoldLineEvent,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    build_cliff_hold_line_blends(body, asks, core::slice::from_ref(event), cx)
}

/// Build one or more Mode B sharp cliff-edge hold-line blends (open edges, closed periodic
/// curved rings via two overlapping lofted halves, or multi-edge cliff corners) directly from
/// refined exact `f64` [`HoldLineStation`]s using `scx_make::loft::loft_capped` and
/// `scx_boolean::boolean`.
///
/// Stamps [`Owed::Tier3SpatialPlan`] (Q6), records [`MadeBlend::OnEdge`] on the new blend
/// face(s), and emits [`WarningKind::ClampedAtCliffEdge`] (plus
/// [`WarningKind::FaceCollapsedToBoundary`] when any cliff face collapses `< eps_res`, D190).
///
/// Returns `Ok(None)` if any lofted tool solid or boolean cannot be constructed cleanly.
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn build_cliff_hold_line_blends(
    body: &Brep,
    asks: &[BlendAsk],
    events: &[CliffHoldLineEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    build_cliff_hold_line_blends_with_options(body, asks, &BlendOptions::default(), events, cx)
}

/// Build one or more Mode B sharp cliff-edge hold-line or [`EdgeOverflow::RollPast`] blends
/// (rounds and chamfers) with explicit [`BlendOptions`].
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn build_cliff_hold_line_blends_with_options(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    events: &[CliffHoldLineEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if events.is_empty() {
        return Ok(None);
    }
    let owed_mark = cx.scratch.owed_mark();

    let mut current_body = body.clone();
    let mut composed_changes: Option<scx_brep::Changes> = None;
    let mut composed_report = Report::empty(0);
    let mut all_analytic = true;

    for event in events {
        let Some(ask) = asks.get(event.ask_index) else {
            return Ok(None);
        };
        if !matches!(ask.size, Size::Chamfer(_)) && event.stations.len() < 2 {
            return Ok(None);
        }
        let tools = build_event_tools(body, ask, opts, event, cx)?;
        let Some((tools, event_analytic)) = tools else {
            return Ok(None);
        };
        all_analytic &= event_analytic;
        let bool_op = if event.is_convex {
            BooleanOp::Subtract
        } else {
            BooleanOp::Union
        };

        for tool in &tools {
            let mut hint_faces = Vec::new();
            let add_mapped = |orig_f: FaceId, out: &mut Vec<FaceId>| {
                if let Some(ch) = &composed_changes {
                    for kept in ch.faces.kept(orig_f) {
                        if !out.contains(&kept) {
                            out.push(kept);
                        }
                    }
                } else if !out.contains(&orig_f) {
                    out.push(orig_f);
                }
            };
            add_mapped(event.kept_face, &mut hint_faces);
            add_mapped(event.cliff_face, &mut hint_faces);
            // Also include immediate active-band planar neighbors sharing an edge with kept/cliff
            // faces (such as cap/end faces clipped by the tool) so `boolean_given` gets full
            // local coplanar hints without scanning distant faces.
            for &seed_f in &[event.kept_face, event.cliff_face] {
                if let Some(fv) = body.face(seed_f) {
                    for u in fv.uses() {
                        if let Some(pair) = body.edge_face_pair(u.edge().id()) {
                            let nb = if pair[0] == seed_f { pair[1] } else { pair[0] };
                            if body
                                .face(nb)
                                .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
                            {
                                add_mapped(nb, &mut hint_faces);
                            }
                        }
                    }
                }
            }
            let Some(done_bool) = super::boolean_fast::boolean_with_facts(
                &current_body,
                tool,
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
        }
    }

    let Some(mut final_changes) = composed_changes else {
        return Ok(None);
    };

    // Q5 Option B: promote newly created non-analytic Mode B NURBS strip faces in-place into
    // first-class `Surface::Procedural(Definition::Blend(BlendSurface))` carrying `HoldLine`.
    promote_nurbs_hold_line_faces(
        body,
        &mut current_body,
        &mut final_changes,
        events,
        asks,
        cx,
    );

    // Identify newly created hold-line blend face(s) and emit structured warnings per event.
    let mut made = Vec::new();
    for event in events {
        let ask_opt = asks.get(event.ask_index);
        if let Some(ask) = ask_opt {
            made.extend(collect_edge_roll_made_faces(
                body,
                &current_body,
                &final_changes,
                event,
                ask,
            ));
        }

        let is_cut_under_foot =
            !event.cliff_edge_is_convex && matches!(opts.wall_foot, WallFoot::CutUnder);
        if let Some(ask) = ask_opt
            && matches!(ask.size, Size::Chamfer(_))
        {
            match classify_chamfer_cliff_mode(ask, opts, event) {
                ChamferCliffMode::StopAtFoot => {
                    composed_report.warnings.push(Warning {
                        entity: Entity::Edge(event.blend_edge),
                        kind: WarningKind::PickNotHonoured {
                            why: NotHonoured::DistanceStopsAtEdge {
                                edge: event.cliff_edge,
                            },
                        },
                    });
                    composed_report.warnings.push(Warning {
                        entity: Entity::Edge(event.blend_edge),
                        kind: WarningKind::ClampedAtCliffEdge {
                            cliff_edge: event.cliff_edge,
                            requested_r: Mm::new(event.requested_r),
                            min_effective_r: Mm::new(event.min_effective_r),
                        },
                    });
                }
                ChamferCliffMode::RollPast { .. } => {
                    if matches!(opts.edge_overflow, EdgeOverflow::KeepEdges) {
                        composed_report.warnings.push(Warning {
                            entity: Entity::Edge(event.blend_edge),
                            kind: WarningKind::PickNotHonoured {
                                why: NotHonoured::EdgeRolledPast,
                            },
                        });
                    }
                }
                ChamferCliffMode::CutUnder => {}
            }
        } else if matches!(opts.edge_overflow, EdgeOverflow::KeepEdges) && !is_cut_under_foot {
            if curved_wall_requires_roll_past(body, event) {
                composed_report.warnings.push(Warning {
                    entity: Entity::Edge(event.blend_edge),
                    kind: WarningKind::PickNotHonoured {
                        why: NotHonoured::EdgeRolledPast,
                    },
                });
            } else {
                composed_report.warnings.push(Warning {
                    entity: Entity::Edge(event.blend_edge),
                    kind: WarningKind::ClampedAtCliffEdge {
                        cliff_edge: event.cliff_edge,
                        requested_r: Mm::new(event.requested_r),
                        min_effective_r: Mm::new(event.min_effective_r),
                    },
                });
            }
        }

        let cliff_survived = final_changes
            .faces
            .kept(event.cliff_face)
            .into_iter()
            .any(|fid| current_body.face(fid).is_some());
        if event.cliff_face_collapsed && !cliff_survived {
            let surviving_edge = final_changes
                .edges
                .kept(event.cliff_edge)
                .into_iter()
                .find(|&eid| current_body.edge(eid).is_some())
                .unwrap_or(event.cliff_edge);
            composed_report.warnings.push(Warning {
                entity: Entity::Face(event.cliff_face),
                kind: WarningKind::FaceCollapsedToBoundary {
                    surviving_boundary_edge: surviving_edge,
                },
            });
        }
    }

    // Q6 selective certification: exact analytic Cylinder/Torus/Plane tools certify cleanly via
    // scx_make + scx_boolean; only NURBS loft fallbacks stamp Owed::Tier3SpatialPlan.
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

/// Whether `event.cliff_face` curves in cross-section (`Sphere`, `Torus`, or `Cylinder` whose axis
/// is parallel to a planar `kept_face`, as in `cylinder_cliff` / `sphere_cliff`), where a Mode B
/// hold-line ball touching the far edge would cut into or bulge away from the curved wall instead
/// of rolling tangent onto the continued analytic surface (`EdgeOverflow::KeepEdges` "cutting neither").
fn curved_wall_requires_roll_past(body: &Brep, event: &CliffHoldLineEvent) -> bool {
    let (Some(cf), Some(kf)) = (body.face(event.cliff_face), body.face(event.kept_face)) else {
        return false;
    };
    match (cf.surface(), kf.surface()) {
        (Surface::Sphere(_) | Surface::Torus(_), Surface::Plane(_)) => true,
        (Surface::Cylinder(cyl), Surface::Plane(plane)) => {
            // Axisymmetric boss/bore cylinders have `axis` parallel to `plane.z()` (dot ~ 1);
            // side-curving bar walls (`cylinder_cliff`) have `axis` perpendicular to `plane.z()` (dot ~ 0).
            cyl.frame()
                .z()
                .as_vec()
                .dot(plane.frame().z().as_vec())
                .abs()
                < 0.5
        }
        _ => false,
    }
}

/// Geometric rule for a chamfer meeting a cliff edge (SCX D134–D136 / `kept_far_edge`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ChamferCliffMode {
    /// Hold a concave foot edge (`!cliff_edge_is_convex`) under `KeepEdges` + `WallFoot::Stop`
    /// for Equal / Distances chamfers: clamp cliff-side distance to face width, keep other exact.
    StopAtFoot,
    /// Roll past at the exact requested distances/angle. When `truncate_at_foot` is true (a
    /// concave wall foot under `WallFoot::Stop`), clip the tool at the foot plane so it rolls
    /// onto the floor without cutting underneath it.
    RollPast { truncate_at_foot: bool },
    /// Cut beneath a concave wall foot taking the full chamfer triangle (`WallFoot::CutUnder`).
    CutUnder,
}

fn classify_chamfer_cliff_mode(
    ask: &BlendAsk,
    opts: &BlendOptions,
    event: &CliffHoldLineEvent,
) -> ChamferCliffMode {
    if !event.cliff_edge_is_convex && matches!(opts.wall_foot, WallFoot::CutUnder) {
        return ChamferCliffMode::CutUnder;
    }
    let is_typed_angle = matches!(ask.size, Size::Chamfer(Chamfer::DistanceAngle { .. }));
    if matches!(opts.edge_overflow, EdgeOverflow::RollPast)
        || event.cliff_edge_is_convex
        || is_typed_angle
    {
        ChamferCliffMode::RollPast {
            truncate_at_foot: !event.cliff_edge_is_convex,
        }
    } else {
        ChamferCliffMode::StopAtFoot
    }
}

/// Build one exact revolved ring tool solid (for closed axisymmetric circular cliffs), one
/// analytic extruded prism/cylinder (for straight rounds or chamfers), or lofted tool(s) for
/// general curved cliffs. Also handles [`EdgeOverflow::RollPast`] and [`WallFoot::CutUnder`].
fn build_event_tools(
    body: &Brep,
    ask: &BlendAsk,
    opts: &BlendOptions,
    event: &CliffHoldLineEvent,
    cx: &mut Cx<'_>,
) -> Result<Option<(Vec<Brep>, bool)>, InsertError> {
    if matches!(ask.size, Size::Chamfer(_)) {
        if !matches!(ask.section, Section::Chord) {
            return Ok(None);
        }
        let Some(pair) = body.edge_face_pair(event.blend_edge) else {
            return Ok(None);
        };
        let faces = if pair[0] <= pair[1] {
            pair
        } else {
            [pair[1], pair[0]]
        };
        let (dihedral_rad, is_convex) = edge_dihedral_and_convexity(body, event.blend_edge, faces);
        let footprint = FootprintRange::from_ask(ask, dihedral_rad);
        let info = SelectedEdgeInfo {
            edge: event.blend_edge,
            ask_index: event.ask_index,
            faces,
            is_convex,
            dihedral_rad,
            footprint,
        };
        let cliff_width = estimate_edge_to_edge_distance(body, event.blend_edge, event.cliff_edge);
        let mode = classify_chamfer_cliff_mode(ask, opts, event);
        let clamp = match mode {
            ChamferCliffMode::StopAtFoot => Some((event.cliff_face, cliff_width, false)),
            ChamferCliffMode::RollPast {
                truncate_at_foot: true,
            } => Some((event.cliff_face, cliff_width, true)),
            ChamferCliffMode::RollPast {
                truncate_at_foot: false,
            }
            | ChamferCliffMode::CutUnder => None,
        };
        let flush = matches!(
            mode,
            ChamferCliffMode::StopAtFoot
                | ChamferCliffMode::CutUnder
                | ChamferCliffMode::RollPast {
                    truncate_at_foot: true,
                }
        );
        if let Some(tool) = try_extrude_straight_chamfer_tool(body, info, ask, flush, clamp, cx)? {
            return Ok(Some((vec![tool], true)));
        }
        if let Some(tool) = try_revolve_circular_chamfer_tool(body, info, ask, event, mode, cx)? {
            return Ok(Some((vec![tool], true)));
        }
        return Ok(None);
    }

    let is_unclamped_round = matches!(opts.edge_overflow, EdgeOverflow::RollPast)
        || (!event.cliff_edge_is_convex && matches!(opts.wall_foot, WallFoot::CutUnder))
        || curved_wall_requires_roll_past(body, event);
    if is_unclamped_round {
        if !matches!(
            ask.section,
            Section::Circle | Section::Conic(_) | Section::Smooth { .. }
        ) {
            return Ok(None);
        }
        let Some(pair) = body.edge_face_pair(event.blend_edge) else {
            return Ok(None);
        };
        let faces = if pair[0] <= pair[1] {
            pair
        } else {
            [pair[1], pair[0]]
        };
        let (dihedral_rad, is_convex) = edge_dihedral_and_convexity(body, event.blend_edge, faces);
        let footprint = FootprintRange::from_ask(ask, dihedral_rad);
        let info = SelectedEdgeInfo {
            edge: event.blend_edge,
            ask_index: event.ask_index,
            faces,
            is_convex,
            dihedral_rad,
            footprint,
        };
        let full_stations = super::foreign::build_rolling_ball_stations(body, ask, info);
        if full_stations.len() < 2 {
            return Ok(None);
        }
        let mut full_event = event.clone();
        full_event.stations.clone_from(&full_stations);
        let closed = is_closed_station_loop(&event.stations);
        if let Some((revolved, analytic)) =
            try_revolve_circular_cliff_tool(body, ask.section, &full_event, closed, cx)?
        {
            return Ok(Some((vec![revolved], analytic)));
        }
        let ext_start = can_extrapolate_past_end(body, info.edge, info.faces, true);
        let ext_end = can_extrapolate_past_end(body, info.edge, info.faces, false);
        let full_used = extend_end_stations_sides(&full_stations, ext_start, ext_end);
        if !matches!(ask.section, Section::Circle) {
            if let Some(extruded) = try_extrude_straight_tool_with_section(
                body.resolution(),
                &full_used,
                ask.section,
                is_convex,
                false,
                cx,
            )? {
                return Ok(Some((vec![extruded], false)));
            }
            return Ok(None);
        }
        let Some((tool, analytic)) =
            loft_station_arc(body.resolution(), &full_used, is_convex, false, cx)?
        else {
            return Ok(None);
        };
        return Ok(Some((vec![tool], analytic)));
    }

    if is_closed_station_loop(&event.stations) {
        if let Some((revolved, analytic)) =
            try_revolve_circular_cliff_tool(body, ask.section, event, true, cx)?
        {
            return Ok(Some((vec![revolved], analytic)));
        }
        let n = event.stations.len();
        // Station `n - 1` coincides with station `0`; keep the unique ring `0..n-1`.
        let ring_len = n - 1;
        if ring_len < 6 {
            return Ok(None);
        }
        let half = ring_len / 2;
        let mut arc0 = Vec::with_capacity(half + 3);
        for k in 0..=(half + 1) {
            if let Some(&st) = event.stations.get(k % ring_len) {
                arc0.push(st);
            }
        }
        let mut arc1 = Vec::with_capacity(ring_len - half + 3);
        for k in (half.saturating_sub(1))..=(ring_len + 1) {
            if let Some(&st) = event.stations.get(k % ring_len) {
                arc1.push(st);
            }
        }
        let Some((t0, a0)) =
            loft_station_arc(body.resolution(), &arc0, event.is_convex, false, cx)?
        else {
            return Ok(None);
        };
        let Some((t1, a1)) =
            loft_station_arc(body.resolution(), &arc1, event.is_convex, false, cx)?
        else {
            return Ok(None);
        };
        Ok(Some((vec![t0, t1], a0 && a1)))
    } else {
        if let Some((revolved, analytic)) =
            try_revolve_circular_cliff_tool(body, ask.section, event, false, cx)?
        {
            return Ok(Some((vec![revolved], analytic)));
        }
        let faces = [event.kept_face, event.cliff_face];
        let ext_start = can_extrapolate_past_end(body, event.blend_edge, faces, true);
        let ext_end = can_extrapolate_past_end(body, event.blend_edge, faces, false);
        let used = extend_end_stations_sides(&event.stations, ext_start, ext_end);
        if !matches!(ask.section, Section::Circle) {
            if let Some(extruded) = try_extrude_straight_tool_with_section(
                body.resolution(),
                &used,
                ask.section,
                event.is_convex,
                false,
                cx,
            )? {
                return Ok(Some((vec![extruded], false)));
            }
            return Ok(None);
        }
        let Some((t, analytic)) =
            loft_station_arc(body.resolution(), &used, event.is_convex, false, cx)?
        else {
            return Ok(None);
        };
        Ok(Some((vec![t], analytic)))
    }
}

/// Resolve chamfer setbacks `[d0, d1]` along `faces[0]` and `faces[1]` for a `Size::Chamfer`.
pub(crate) fn chamfer_setbacks(
    size: &Size,
    faces: [FaceId; 2],
    dihedral_rad: f64,
) -> Option<[f64; 2]> {
    let Size::Chamfer(ch) = size else {
        return None;
    };
    match *ch {
        Chamfer::Equal(d) => {
            let v = d.mm();
            (v.is_finite() && v > 1.0e-7).then_some([v, v])
        }
        Chamfer::Distances {
            first,
            second,
            along,
        } => {
            let (a, b) = (first.mm(), second.mm());
            if !a.is_finite() || !b.is_finite() || a <= 1.0e-7 || b <= 1.0e-7 {
                return None;
            }
            if along == faces[0] {
                Some([a, b])
            } else if along == faces[1] {
                Some([b, a])
            } else {
                None
            }
        }
        Chamfer::DistanceAngle {
            distance,
            angle,
            along,
        } => {
            let d = distance.mm();
            let opp = PI - dihedral_rad - angle;
            if !d.is_finite() || d <= 1.0e-7 || opp <= 1.0e-4 || angle <= 1.0e-4 {
                return None;
            }
            let other = d * fmath::sin(angle) / fmath::sin(opp);
            if !other.is_finite() || other <= 1.0e-7 {
                return None;
            }
            if along == faces[0] {
                Some([d, other])
            } else if along == faces[1] {
                Some([other, d])
            } else {
                None
            }
        }
        Chamfer::Offsets { .. } => None,
    }
}

/// Extrude an exact analytic planar-bevel chamfer tool solid along a straight edge between two
/// planar support faces via `scx_make::extrude`.
///
/// - When `clamp_cliff` is `None`: builds the full `[d0, d1]` chamfer triangle (for `CutUnder`,
///   `RollPast`, or full-size foreign-obstructed chamfers).
/// - When `clamp_cliff` is `Some((cliff_face, width, false))` (concave wall-foot under
///   `WallFoot::Stop`): truncates the full chamfer triangle at `width` along `cliff_face`,
///   emitting the exact 4-vertex trapezoid (`g - g^2 / (2 d)` area).
/// - When `clamp_cliff` is `Some((cliff_face, width, true))` (convex outer cliff under
///   `EdgeOverflow::KeepEdges`): connects `(width, 0)` on `cliff_face` to `(0, d_kept)` on the
///   kept face.
pub(crate) fn try_extrude_straight_chamfer_tool(
    body: &Brep,
    info: SelectedEdgeInfo,
    ask: &BlendAsk,
    flush_corner: bool,
    clamp_cliff: Option<(FaceId, f64, bool)>,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Some([d0, d1]) = chamfer_setbacks(&ask.size, info.faces, info.dihedral_rad) else {
        return Ok(None);
    };
    let (Some(edge_view), Some(f0), Some(f1)) = (
        body.edge(info.edge),
        body.face(info.faces[0]),
        body.face(info.faces[1]),
    ) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = edge_view.shape()
    else {
        return Ok(None);
    };
    if !matches!(f0.surface(), Surface::Plane(_)) || !matches!(f1.surface(), Surface::Plane(_)) {
        return Ok(None);
    }

    let lo = interval.min();
    let hi = interval.max();
    let p_start = line.point(lo);
    let p_end = line.point(hi);
    let chord = p_end - p_start;
    let raw_len = chord.length();
    if !raw_len.is_finite() || raw_len <= 1.0e-6 {
        return Ok(None);
    }
    let ez = Vec3::new(chord.x / raw_len, chord.y / raw_len, chord.z / raw_len);
    let reach = d0.max(d1);
    let ext_pad = (raw_len * 0.04).clamp(0.05, 0.5);
    let slant_start = slanted_end_plane(body, info.edge, info.faces, true);
    let slant_end = slanted_end_plane(body, info.edge, info.faces, false);
    let ext_start = if let Some((_, n_away)) = slant_start {
        let cos_a = n_away.dot(ez).abs().max(0.2);
        (reach / cos_a) + 0.5
    } else if can_extrapolate_past_end(body, info.edge, info.faces, true) {
        ext_pad
    } else {
        0.0
    };
    let ext_end = if let Some((_, n_away)) = slant_end {
        let cos_a = n_away.dot(ez).abs().max(0.2);
        (reach / cos_a) + 0.5
    } else if can_extrapolate_past_end(body, info.edge, info.faces, false) {
        ext_pad
    } else {
        0.0
    };
    let t_mid = 0.5 * (lo + hi);
    let (Some(uv0), Some(uv1)) = (
        f0.uv_on_edge(info.edge, t_mid),
        f1.uv_on_edge(info.edge, t_mid),
    ) else {
        return Ok(None);
    };
    let (Some(n0), Some(n1)) = (
        face_outward_normal(body, info.faces[0], uv0),
        face_outward_normal(body, info.faces[1], uv1),
    ) else {
        return Ok(None);
    };
    let u0 = into_face_direction(f0, info.edge, t_mid, n0, ez);
    let u1 = into_face_direction(f1, info.edge, t_mid, n1, ez);

    let origin = p_start - ez * ext_start;
    let span_len = raw_len + ext_start + ext_end;
    let ex = {
        let raw = u0 - ez * u0.dot(ez);
        let l = raw.length();
        if l <= 1.0e-7 {
            return Ok(None);
        }
        Vec3::new(raw.x / l, raw.y / l, raw.z / l)
    };
    let ey = ez.cross(ex);
    let proj2 = |v: Vec3| Point2::new(v.dot(ex), v.dot(ey));

    let push = (d0.min(d1) * 0.25).max(0.05);
    let p_edge = Point2::ORIGIN;
    let p_out = if flush_corner {
        p_edge
    } else {
        let bisect = {
            let b = u0 + u1;
            let bl = b.length();
            if bl <= 1.0e-7 {
                return Ok(None);
            }
            let sign = if info.is_convex { -1.0 } else { 1.0 };
            Vec3::new(sign * b.x / bl, sign * b.y / bl, sign * b.z / bl)
        };
        proj2(bisect * push)
    };

    let mut poly: Vec<Point2> = match clamp_cliff {
        Some((cliff_fid, width, truncate_roll_past)) if width > 1.0e-6 => {
            let (u_c, u_k, d_c, d_k) = if cliff_fid == info.faces[0] {
                (u0, u1, d0, d1)
            } else if cliff_fid == info.faces[1] {
                (u1, u0, d1, d0)
            } else {
                return Ok(None);
            };
            if truncate_roll_past && width < d_c - 1.0e-7 {
                // Concave wall-foot RollPast (WallFoot::Stop): keep exact bevel angle/distances,
                // truncating cleanly at `s = width` on the floor plane (4-vertex trapezoid).
                let t_foot = d_k * (1.0 - width / d_c);
                let v0 = proj2(u_k * d_k);
                let v1 = proj2(u_k * t_foot + u_c * width);
                let v2 = proj2(u_c * width - u_k * push);
                let v3 = proj2(-u_k * push - u_c * push);
                vec![v0, v1, v2, v3]
            } else {
                // StopAtFoot (`DistanceStopsAtEdge`): clamp cliff-side setback to `width` while
                // keeping `d_k` exact on the kept face.
                let e_c = d_c.min(width);
                let v_out = proj2(-u_k * push - u_c * push);
                vec![proj2(u_k * d_k), proj2(u_c * e_c), v_out]
            }
        }
        _ => vec![proj2(u0 * d0), proj2(u1 * d1), p_out],
    };

    // Orient polygon CCW (`signed_area > 0`) for `Region::new`.
    let mut area2 = 0.0;
    let n_poly = poly.len();
    for i in 0..n_poly {
        let (Some(&a), Some(&b)) = (poly.get(i), poly.get((i + 1) % n_poly)) else {
            return Ok(None);
        };
        area2 += a.x * b.y - b.x * a.y;
    }
    if !area2.is_finite() || area2.abs() <= 1.0e-9 {
        return Ok(None);
    }
    if area2 < 0.0 {
        poly.reverse();
    }

    let mut segs = Vec::with_capacity(n_poly);
    for i in 0..n_poly {
        let (Some(&start), Some(&end)) = (poly.get(i), poly.get((i + 1) % n_poly)) else {
            return Ok(None);
        };
        if start.distance(end) <= 1.0e-7 {
            return Ok(None);
        }
        segs.push(scx_planar::Segment::Line { start, end });
    }
    let Ok(region) = scx_planar::Region::new(segs, Vec::new(), body.resolution()) else {
        return Ok(None);
    };
    let Ok(frame) = Frame::from_axes(origin, ex, ez) else {
        return Ok(None);
    };
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(span_len));
    let mut tool = match scx_make::extrude(&region, &frame, span, cx) {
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
    for slant in [slant_start, slant_end].into_iter().flatten() {
        let Some(clipped) = clip_tool_to_plane(&tool, slant.0, slant.1, reach, cx)? else {
            return Ok(None);
        };
        tool = clipped;
    }
    Ok(Some(tool))
}

/// Revolve an exact analytic conical chamfer tool solid (`Surface::Cone`) around an axisymmetric
/// circular boss, bore, or disc rim (`Curve::Circle`) under [`ChamferCliffMode`].
fn try_revolve_circular_chamfer_tool(
    body: &Brep,
    info: SelectedEdgeInfo,
    ask: &BlendAsk,
    event: &CliffHoldLineEvent,
    mode: ChamferCliffMode,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Some([d0, d1]) = chamfer_setbacks(&ask.size, info.faces, info.dihedral_rad) else {
        return Ok(None);
    };
    let (Some(edge_view), Some(f0), Some(f1)) = (
        body.edge(info.edge),
        body.face(info.faces[0]),
        body.face(info.faces[1]),
    ) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(circ),
        interval,
    } = edge_view.shape()
    else {
        return Ok(None);
    };
    let (d_c, d_k, cliff_face_v, kept_face_v) = if event.cliff_face == info.faces[0] {
        (d0, d1, f0, f1)
    } else if event.cliff_face == info.faces[1] {
        (d1, d0, f1, f0)
    } else {
        return Ok(None);
    };
    // Require axisymmetric planar + cylindrical supports.
    let ok_surf = |s: &Surface| matches!(s, Surface::Plane(_) | Surface::Cylinder(_));
    if !ok_surf(cliff_face_v.surface()) || !ok_surf(kept_face_v.surface()) {
        return Ok(None);
    }

    let orig = circ.frame().origin();
    let axis = circ.frame().z().as_vec();
    let t_mid = interval.mid();
    let e_pt = circ.point(t_mid);
    let (Some(uv_c), Some(uv_k)) = (
        cliff_face_v.uv_on_edge(info.edge, t_mid),
        kept_face_v.uv_on_edge(info.edge, t_mid),
    ) else {
        return Ok(None);
    };
    let (Some(n_c), Some(n_k), Some(t_dir)) = (
        face_outward_normal(body, event.cliff_face, uv_c),
        face_outward_normal(body, event.kept_face, uv_k),
        super::gear1::curve_tangent_unit(&Curve::Circle(*circ), t_mid),
    ) else {
        return Ok(None);
    };
    let u_c = into_face_direction(cliff_face_v, info.edge, t_mid, n_c, t_dir);
    let u_k = into_face_direction(kept_face_v, info.edge, t_mid, n_k, t_dir);

    let rad_vec = {
        let v = e_pt - orig;
        let r = v - axis * v.dot(axis);
        let l = r.length();
        if l <= 1.0e-7 {
            return Ok(None);
        }
        Vec3::new(r.x / l, r.y / l, r.z / l)
    };
    let to_rz = |p: Point3| -> Point2 {
        let v = p - orig;
        Point2::new(v.dot(rad_vec), v.dot(axis))
    };

    let width = estimate_edge_to_edge_distance(body, event.blend_edge, event.cliff_edge);
    if !width.is_finite() || width <= 1.0e-6 {
        return Ok(None);
    }
    let axis_eps = (body.resolution().zone().mm() * 10.0).max(1.0e-3);
    let push = (d_c.min(d_k) * 0.25).max(0.05);

    let clamp_r = |p: Point2| Point2::new(p.x.max(axis_eps), p.y);
    let mut poly: Vec<Point2> = match mode {
        ChamferCliffMode::StopAtFoot => {
            let e_c = d_c.min(width);
            let p_k = to_rz(e_pt + u_k * d_k);
            let p_c = to_rz(e_pt + u_c * e_c);
            // If kept setback crosses the revolution axis (`p_k.x < axis_eps`), clip the bevel
            // line onto `r = axis_eps`.
            let p_k_use = if p_k.x < axis_eps && p_c.x > axis_eps + 1.0e-6 {
                let frac = (axis_eps - p_c.x) / (p_k.x - p_c.x);
                Point2::new(axis_eps, p_c.y + frac * (p_k.y - p_c.y))
            } else {
                p_k
            };
            let p_out = clamp_r(to_rz(e_pt - u_k * push - u_c * push));
            vec![p_k_use, p_c, p_out]
        }
        ChamferCliffMode::RollPast {
            truncate_at_foot: true,
        } if width < d_c - 1.0e-7 => {
            let t_foot = d_k * (1.0 - width / d_c);
            let p_k = to_rz(e_pt + u_k * d_k);
            let p_f = to_rz(e_pt + u_k * t_foot + u_c * width);
            let p_air_f = clamp_r(to_rz(e_pt + u_c * width - u_k * push));
            let p_air_o = clamp_r(to_rz(e_pt - u_k * push - u_c * push));
            if p_k.x < axis_eps || p_f.x < axis_eps {
                return Ok(None);
            }
            vec![p_k, p_f, p_air_f, p_air_o]
        }
        ChamferCliffMode::RollPast { .. } | ChamferCliffMode::CutUnder => {
            let p_k = to_rz(e_pt + u_k * d_k);
            let p_c = to_rz(e_pt + u_c * d_c);
            let p_k_use = if p_k.x < axis_eps && p_c.x > axis_eps + 1.0e-6 {
                let frac = (axis_eps - p_c.x) / (p_k.x - p_c.x);
                Point2::new(axis_eps, p_c.y + frac * (p_k.y - p_c.y))
            } else {
                p_k
            };
            let p_out = clamp_r(to_rz(e_pt - u_k * push - u_c * push));
            vec![p_k_use, p_c, p_out]
        }
    };

    if poly.iter().any(|p| p.x <= 1.0e-5) {
        return Ok(None);
    }

    // Orient CCW for `Region::new`.
    let mut area2 = 0.0;
    let n_poly = poly.len();
    for i in 0..n_poly {
        let (Some(&a), Some(&b)) = (poly.get(i), poly.get((i + 1) % n_poly)) else {
            return Ok(None);
        };
        area2 += a.x * b.y - b.x * a.y;
    }
    if !area2.is_finite() || area2.abs() <= 1.0e-9 {
        return Ok(None);
    }
    if area2 < 0.0 {
        poly.reverse();
    }

    let mut segs = Vec::with_capacity(n_poly);
    for i in 0..n_poly {
        let (Some(&start), Some(&end)) = (poly.get(i), poly.get((i + 1) % n_poly)) else {
            return Ok(None);
        };
        if start.distance(end) <= 1.0e-7 {
            return Ok(None);
        }
        segs.push(scx_planar::Segment::Line { start, end });
    }
    let Ok(region) = scx_planar::Region::new(segs, Vec::new(), body.resolution()) else {
        return Ok(None);
    };

    let span = (interval.max() - interval.min()).abs();
    let (rx, turn) = if span >= core::f64::consts::TAU - 1.0e-3 {
        (rad_vec, scx_make::Turn::Full)
    } else if span > 1.0e-4 {
        let p_start = circ.point(interval.min());
        let r_s = (p_start - orig) - axis * (p_start - orig).dot(axis);
        let r_l = r_s.length();
        if r_l <= 1.0e-6 {
            return Ok(None);
        }
        let rx_s = Vec3::new(r_s.x / r_l, r_s.y / r_l, r_s.z / r_l);
        let r_m = (e_pt - orig) - axis * (e_pt - orig).dot(axis);
        let sign = if r_m.dot(axis.cross(rx_s)) >= 0.0 {
            1.0
        } else {
            -1.0
        };
        let pad = (span * 0.05).min(0.05);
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
        Ok(made) => Ok(Some(made.body)),
        Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
            Err(InsertError::Exhausted(Exhausted {
                limit: cx.settings.budget().limit(),
            }))
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// When a closed or open circular cliff arc lies on an exact `Curve::Circle` with axisymmetric
/// station cross-sections (e.g., cylinder/disc/cone/tube rim or curved pad arc), revolve the
/// exact 2D profile via `scx_make::revolve` (`Turn::Full` or `Turn::Partial`) into an exact
/// analytic `Surface::Torus` (or Conic/G2 revolved surface) tool solid.
///
/// Also supports spindle-torus / horn-torus apple-band clipping when a small disc's blend
/// overflows past its revolution axis (`r_min <= axis_eps`).
fn try_revolve_circular_cliff_tool(
    body: &Brep,
    section: Section,
    event: &CliffHoldLineEvent,
    closed_loop: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, bool)>, InsertError> {
    if !matches!(
        section,
        Section::Circle | Section::Conic(_) | Section::Smooth { .. }
    ) {
        return Ok(None);
    }
    let Some(cliff_edge) = body.edge(event.cliff_edge) else {
        return Ok(None);
    };
    let EdgeShape::Curve {
        curve: Curve::Circle(circ),
        interval,
    } = cliff_edge.shape()
    else {
        return Ok(None);
    };
    let Some(st0) = event.stations.first() else {
        return Ok(None);
    };
    let orig = circ.frame().origin();
    let axis = circ.frame().z().as_vec();

    // Verify all stations are axisymmetric around `circ`'s axis with matching effective radius.
    let project_rz = |p: Point3| -> (f64, f64) {
        let v = p - orig;
        let h = v.dot(axis);
        let radial = v - axis * h;
        (radial.length(), h)
    };
    let (mut rk0, mut hk0) = project_rz(st0.kept_point);
    let (rc0, hc0) = project_rz(st0.cliff_point);
    let (ro0, ho0) = project_rz(st0.center);
    let (re0, he0) = project_rz(st0.edge_point);
    for st in &event.stations {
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

    // Spindle/horn-torus axis guard: if the inner kept contact reaches or crosses the revolution
    // axis (`rk0 <= axis_eps`, e.g. small disc rim overflow), clip cleanly onto the axis ring
    // `r = axis_eps` at the exact ball-circle height `ho0 ± sqrt(r^2 - (axis_eps - ro0)^2)`.
    let axis_eps = (body.resolution().zone().mm() * 10.0).max(1.0e-3);
    if rk0 <= axis_eps && rc0 > axis_eps * 2.0 {
        let dr_ax = axis_eps - ro0;
        let disc = st0.effective_r * st0.effective_r - dr_ax * dr_ax;
        if disc <= 1.0e-12 {
            return Ok(None);
        }
        let dh = disc.sqrt();
        let h_cand_hi = ho0 + dh;
        let h_cand_lo = ho0 - dh;
        hk0 = if (h_cand_hi - hk0).abs() <= (h_cand_lo - hk0).abs() {
            h_cand_hi
        } else {
            h_cand_lo
        };
        rk0 = axis_eps;
    }

    let push = (st0.effective_r * 0.35).max(0.05);
    let (dr, dh) = if event.is_convex {
        (re0 - ro0, he0 - ho0)
    } else {
        (ro0 - re0, ho0 - he0)
    };
    let dlen = fmath::hypot(dr, dh).max(1.0e-9);
    let r_out = (re0 + (dr / dlen) * push).max(axis_eps);
    let h_out = he0 + (dh / dlen) * push;
    if rk0 <= 1.0e-4 || rc0 <= 1.0e-4 || r_out <= 1.0e-4 {
        return Ok(None);
    }

    let p_kept = Point2::new(rk0, hk0);
    let p_cliff = Point2::new(rc0, hc0);
    let p_center = Point2::new(ro0, ho0);
    let p_out = Point2::new(r_out, h_out);
    let p_edge = Point2::new(re0, he0);

    // Orient the 3-segment 2D loop CCW (`area2 > 0`) for `Region::new`.
    let area2 = (p_cliff.x - p_kept.x) * (p_out.y - p_kept.y)
        - (p_cliff.y - p_kept.y) * (p_out.x - p_kept.x);
    if !area2.is_finite() || area2.abs() <= 1.0e-9 {
        return Ok(None);
    }
    let (arc_start, arc_end) = if area2 >= 0.0 {
        (p_kept, p_cliff)
    } else {
        (p_cliff, p_kept)
    };
    let Some((profile_seg, is_analytic)) =
        build_section_profile_segment(section, arc_start, arc_end, p_center, p_edge)
    else {
        return Ok(None);
    };

    let segs = vec![
        profile_seg,
        scx_planar::Segment::Line {
            start: arc_end,
            end: p_out,
        },
        scx_planar::Segment::Line {
            start: p_out,
            end: arc_start,
        },
    ];
    let Ok(region) = scx_planar::Region::new(segs, Vec::new(), body.resolution()) else {
        return Ok(None);
    };

    // Determine revolve turn (`Turn::Full` for closed rings, `Turn::Partial` for open circular arcs).
    let (rx, turn) = if closed_loop {
        (circ.frame().x().as_vec(), scx_make::Turn::Full)
    } else {
        let span = (interval.max() - interval.min()).abs();
        if span <= 1.0e-4 || span >= core::f64::consts::TAU - 1.0e-3 {
            (circ.frame().x().as_vec(), scx_make::Turn::Full)
        } else {
            let p_start = circ.point(interval.min());
            let r_start_v = (p_start - orig) - axis * (p_start - orig).dot(axis);
            let r_len = r_start_v.length();
            if r_len <= 1.0e-6 {
                return Ok(None);
            }
            let rx_start = Vec3::new(
                r_start_v.x / r_len,
                r_start_v.y / r_len,
                r_start_v.z / r_len,
            );
            let p_mid = circ.point(interval.mid());
            let r_mid_v = (p_mid - orig) - axis * (p_mid - orig).dot(axis);
            let ry_ref = axis.cross(rx_start);
            let sign = if r_mid_v.dot(ry_ref) >= 0.0 {
                1.0
            } else {
                -1.0
            };
            let pad = (span * 0.05).min(0.05);
            let (from, to) = if sign >= 0.0 {
                (-pad, span + pad)
            } else {
                (-span - pad, pad)
            };
            if to - from >= core::f64::consts::TAU - 1.0e-3 {
                return Ok(None);
            }
            (rx_start, scx_make::Turn::Partial { from, to })
        }
    };

    // `scx_make::revolve` revolves `(x, y)` in the frame's XY plane about the frame's Y axis.
    let rz = rx.cross(axis);
    let Ok(rev_frame) = Frame::from_axes(orig, rx, rz) else {
        return Ok(None);
    };
    match scx_make::revolve(&region, &rev_frame, turn, cx) {
        Ok(made) => Ok(Some((made.body, is_analytic))),
        Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
            Err(InsertError::Exhausted(Exhausted {
                limit: cx.settings.budget().limit(),
            }))
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Build the 2D profile curve segment from `arc_start` to `arc_end` for `Section::Circle`,
/// `Section::Conic(rho)`, or `Section::Smooth { order, fullness }` (G2 degree-5 Bézier with
/// zero endpoint curvature for `LeadIn` / `EqualArea` / `Unimodal`), returning `(segment,
/// is_analytic)`.
fn build_section_profile_segment(
    section: Section,
    arc_start: Point2,
    arc_end: Point2,
    p_center: Point2,
    p_apex: Point2,
) -> Option<(scx_planar::Segment, bool)> {
    match section {
        Section::Circle => {
            let v1 = arc_start - p_center;
            let v2 = arc_end - p_center;
            let cross = v1.x * v2.y - v1.y * v2.x;
            if !cross.is_finite() || cross.abs() <= 1.0e-9 {
                return None;
            }
            let sense = if cross >= 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Some((
                scx_planar::Segment::Arc {
                    centre: p_center,
                    start: arc_start,
                    end: arc_end,
                    sense,
                },
                true,
            ))
        }
        Section::Conic(rho) => {
            let r = rho.get();
            if !r.is_finite() || r <= 1.0e-4 || r >= 1.0 - 1.0e-4 {
                return None;
            }
            let w = r / (1.0 - r);
            if (w - 1.0).abs() <= 1.0e-6 {
                // Exact parabola (`rho == 0.5`) degree-raised to a cubic Bézier.
                let c1 = Point2::new(
                    arc_start.x + (2.0 / 3.0) * (p_apex.x - arc_start.x),
                    arc_start.y + (2.0 / 3.0) * (p_apex.y - arc_start.y),
                );
                let c2 = Point2::new(
                    arc_end.x + (2.0 / 3.0) * (p_apex.x - arc_end.x),
                    arc_end.y + (2.0 / 3.0) * (p_apex.y - arc_end.y),
                );
                Some((
                    scx_planar::Segment::Cubic {
                        start: arc_start,
                        c1,
                        c2,
                        end: arc_end,
                    },
                    false,
                ))
            } else {
                scx_planar::Segment::conic(arc_start, p_apex, arc_end, w).map(|s| (s, false))
            }
        }
        Section::Smooth { fullness, .. } => {
            // Symmetric degree-5 G2 Bézier `[P0, P1, P2, P3, P4, P5]` with `P0, P1, P2` collinear
            // along `arc_start -> p_apex` and `P5, P4, P3` collinear along `arc_end -> p_apex`,
            // guaranteeing exact G1 tangency AND zero end curvature (`kappa(0) = kappa(1) = 0`)
            // against flat supports.
            let (alpha, beta) = match fullness {
                scx_surface::blend::Fullness::Unimodal => (0.28, 0.58),
                scx_surface::blend::Fullness::LeadIn(li) => {
                    let f = (li.reach() * 0.15).clamp(0.18, 0.42);
                    (f, (f * 2.1).clamp(0.45, 0.85))
                }
                _ => (0.34, 0.68),
            };
            let lerp = |a: Point2, b: Point2, t: f64| {
                Point2::new(a.x + t * (b.x - a.x), a.y + t * (b.y - a.y))
            };
            let p0 = arc_start;
            let p1 = lerp(arc_start, p_apex, alpha);
            let p2 = lerp(arc_start, p_apex, beta);
            let p3 = lerp(arc_end, p_apex, beta);
            let p4 = lerp(arc_end, p_apex, alpha);
            let p5 = arc_end;
            scx_planar::Segment::bezier(&[p0, p1, p2, p3, p4, p5]).map(|s| (s, false))
        }
        Section::Chord | _ => None,
    }
}

/// When all stations translate rigidly along a straight spine with constant radius and
/// cross-section, extrude the exact 2D `Segment::Arc + 2 Segment::Line` spandrel profile via
/// `scx_make::extrude` so the tool solid carries an exact analytic `Surface::Cylinder` wall
/// instead of a NURBS loft (dramatically faster boolean and certification checks).
pub(crate) fn try_extrude_straight_tool(
    resolution: scx_num::units::Resolution,
    stations: &[HoldLineStation],
    is_convex: bool,
    flush_corner: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    try_extrude_straight_tool_with_section(
        resolution,
        stations,
        Section::Circle,
        is_convex,
        flush_corner,
        cx,
    )
}

/// Extrude a straight constant-section spandrel solid with arbitrary [`Section`] profile
/// (`Circle`, `Conic`, or `Smooth` G2 Bézier).
pub(crate) fn try_extrude_straight_tool_with_section(
    resolution: scx_num::units::Resolution,
    stations: &[HoldLineStation],
    section: Section,
    is_convex: bool,
    flush_corner: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    if stations.len() < 2 || !stations_are_straight(stations) {
        return Ok(None);
    }
    let (Some(first), Some(last)) = (stations.first(), stations.last()) else {
        return Ok(None);
    };
    let r = first.effective_r;
    if !r.is_finite() || r <= 1.0e-7 {
        return Ok(None);
    }
    let chord = last.center - first.center;
    let span_len = chord.length();
    if !span_len.is_finite() || span_len <= 1.0e-6 {
        return Ok(None);
    }
    let ez = Vec3::new(chord.x / span_len, chord.y / span_len, chord.z / span_len);

    // Cross-section must lie strictly perpendicular to `ez`.
    let v_kept = first.kept_point - first.center;
    let v_cliff = first.cliff_point - first.center;
    let perp_tol = 1.0e-4 * r.max(1.0);
    if v_kept.dot(ez).abs() > perp_tol || v_cliff.dot(ez).abs() > perp_tol {
        return Ok(None);
    }
    let vk_perp = v_kept - ez * v_kept.dot(ez);
    let lk = vk_perp.length();
    if !lk.is_finite() || lk <= 1.0e-7 {
        return Ok(None);
    }
    let ex = Vec3::new(vk_perp.x / lk, vk_perp.y / lk, vk_perp.z / lk);
    let ey = ez.cross(ex);

    let proj2 = |p: Point3| -> Point2 {
        let d = p - first.center;
        Point2::new(d.dot(ex), d.dot(ey))
    };

    let p_center = Point2::new(0.0, 0.0);
    let p_kept = proj2(first.kept_point);
    let p_cliff = proj2(first.cliff_point);
    let p_edge = proj2(first.edge_point);

    // Verify every station has the exact same 2D cross-section projected onto `(ex, ey)`.
    let cross_tol = 1.0e-4 * r.max(1.0);
    for st in stations {
        let pc = proj2(st.center);
        let pk = proj2(st.kept_point);
        let pf = proj2(st.cliff_point);
        let pe = proj2(st.edge_point);
        if pc.distance(p_center) > cross_tol
            || pk.distance(p_kept) > cross_tol
            || pf.distance(p_cliff) > cross_tol
            || pe.distance(p_edge) > cross_tol
        {
            return Ok(None);
        }
    }

    let p_out = if flush_corner {
        p_edge
    } else {
        let chord_mid = Point3::new(
            0.5 * (first.kept_point.x + first.cliff_point.x),
            0.5 * (first.kept_point.y + first.cliff_point.y),
            0.5 * (first.kept_point.z + first.cliff_point.z),
        );
        let out_dir = {
            let raw = if is_convex {
                first.edge_point - first.center
            } else {
                first.center - first.edge_point
            };
            let l = raw.length();
            if l > 1.0e-9 {
                Vec3::new(raw.x / l, raw.y / l, raw.z / l)
            } else {
                let fallback = chord_mid - first.center;
                let fl = fallback.length().max(1.0e-9);
                Vec3::new(fallback.x / fl, fallback.y / fl, fallback.z / fl)
            }
        };
        let push = (r * 0.35).max(0.05);
        proj2(first.edge_point + out_dir * push)
    };

    // Orient the 3-segment 2D loop CCW (`area2 > 0`) for `Region::new`.
    let area2 = (p_cliff.x - p_kept.x) * (p_out.y - p_kept.y)
        - (p_cliff.y - p_kept.y) * (p_out.x - p_kept.x);
    if !area2.is_finite() || area2.abs() <= 1.0e-9 {
        return Ok(None);
    }
    let (arc_start, arc_end) = if area2 >= 0.0 {
        (p_kept, p_cliff)
    } else {
        (p_cliff, p_kept)
    };
    let Some((profile_seg, _)) =
        build_section_profile_segment(section, arc_start, arc_end, p_center, p_edge)
    else {
        return Ok(None);
    };

    let segs = vec![
        profile_seg,
        scx_planar::Segment::Line {
            start: arc_end,
            end: p_out,
        },
        scx_planar::Segment::Line {
            start: p_out,
            end: arc_start,
        },
    ];
    let Ok(region) = scx_planar::Region::new(segs, Vec::new(), resolution) else {
        return Ok(None);
    };
    let Ok(frame) = Frame::from_axes(first.center, ex, ez) else {
        return Ok(None);
    };
    let span = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(span_len));
    match scx_make::extrude(&region, &frame, span, cx) {
        Ok(made) => Ok(Some(made.body)),
        Err(e) if e.kind() == scx_base::error::ErrorKind::Exhausted => {
            Err(InsertError::Exhausted(Exhausted {
                limit: cx.settings.budget().limit(),
            }))
        }
        Err(e) if e.kind() == scx_base::error::ErrorKind::Cancelled => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

fn is_closed_station_loop(stations: &[HoldLineStation]) -> bool {
    if stations.len() < 8 {
        return false;
    }
    let (Some(first), Some(last)) = (stations.first(), stations.last()) else {
        return false;
    };
    first.cliff_point.distance(last.cliff_point) <= 1.0e-4
        && first.kept_point.distance(last.kept_point) <= 1.0e-4
}

/// Whether all stations lie on a straight collinear spine with linearly varying radius (so a
/// degree-1 ruled/conical loft represents the exact cone/ruled surface without cubic overshoot).
fn stations_are_linear_cone_run(stations: &[HoldLineStation]) -> bool {
    if stations.len() < 2 || !stations_are_straight(stations) {
        return false;
    }
    let (Some(first), Some(last)) = (stations.first(), stations.last()) else {
        return false;
    };
    let chord = last.edge_point - first.edge_point;
    let len = chord.length();
    if len <= 1.0e-6 {
        return false;
    }
    let dir = Vec3::new(chord.x / len, chord.y / len, chord.z / len);
    for st in stations {
        let s = ((st.edge_point - first.edge_point).dot(dir) / len).clamp(0.0, 1.0);
        let expected_r = first.effective_r + s * (last.effective_r - first.effective_r);
        if (st.effective_r - expected_r).abs() > 1.0e-3 * expected_r.max(1.0) {
            return false;
        }
    }
    true
}

pub(crate) fn loft_station_arc(
    resolution: scx_num::units::Resolution,
    stations: &[HoldLineStation],
    is_convex: bool,
    extend_ends: bool,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, bool)>, InsertError> {
    let used = if extend_ends {
        extend_end_stations(stations)
    } else {
        stations.to_vec()
    };
    if let Some(extruded) = try_extrude_straight_tool(resolution, &used, is_convex, false, cx)? {
        return Ok(Some((extruded, true)));
    }
    let mut sections: Vec<Vec<PatchSide>> = Vec::with_capacity(used.len());
    for st in &used {
        let Some(section_loop) = build_station_wedge_loop(st, is_convex) else {
            return Ok(None);
        };
        sections.push(section_loop);
    }
    let degree = if stations_are_straight(&used) || stations_are_linear_cone_run(&used) {
        1
    } else {
        3.min(sections.len().saturating_sub(1)).max(1)
    };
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

/// Build the 3-curve closed cross-section loop for one hold-line rolling-ball station:
/// 1. Circular arc from `kept_point` to `cliff_point` centered at `center` (radius `effective_r`)
/// 2. Straight closing edge from `cliff_point` to `corner_out` (pushed past the original corner)
/// 3. Straight closing edge from `corner_out` back to `kept_point`
pub(crate) fn build_station_wedge_loop(
    st: &HoldLineStation,
    is_convex: bool,
) -> Option<Vec<PatchSide>> {
    let r = st.effective_r;
    if !r.is_finite() || r <= 1.0e-7 {
        return None;
    }
    let v_kept = st.kept_point - st.center;
    let v_cliff = st.cliff_point - st.center;
    let lk = v_kept.length();
    let lc = v_cliff.length();
    if lk <= 1.0e-9 || lc <= 1.0e-9 {
        return None;
    }
    let ux = Vec3::new(v_kept.x / lk, v_kept.y / lk, v_kept.z / lk);
    let uc = Vec3::new(v_cliff.x / lc, v_cliff.y / lc, v_cliff.z / lc);
    let z_raw = ux.cross(uc);
    let z_len = z_raw.length();
    if !z_len.is_finite() || z_len <= 1.0e-9 {
        return None;
    }
    let uz = Vec3::new(z_raw.x / z_len, z_raw.y / z_len, z_raw.z / z_len);
    let uy = uz.cross(ux);
    let frame = Frame::from_axes(st.center, ux, uz).ok()?;
    let arc_circle = Circle::new(frame, Length::from_mm(r), Sense::Forward).ok()?;
    let cos_ang = ux.dot(uc).clamp(-1.0, 1.0);
    let sin_ang = uy.dot(uc).clamp(-1.0, 1.0);
    let mut sweep = fmath::atan2(sin_ang, cos_ang);
    if sweep < 0.0 {
        sweep += 2.0 * PI;
    }
    if sweep <= 1.0e-6 || sweep >= PI - 1.0e-4 {
        return None;
    }
    let arc_ivl = Extent1d::new(0.0, sweep)?;

    // Place the exterior corner vertex slightly outside the original sharp edge so the wedge
    // encloses the material to remove (convex) or add (concave) cleanly without grazing.
    let chord_mid = Point3::new(
        0.5 * (st.kept_point.x + st.cliff_point.x),
        0.5 * (st.kept_point.y + st.cliff_point.y),
        0.5 * (st.kept_point.z + st.cliff_point.z),
    );
    let out_dir = {
        let raw = if is_convex {
            st.edge_point - st.center
        } else {
            st.center - st.edge_point
        };
        let l = raw.length();
        if l > 1.0e-9 {
            Vec3::new(raw.x / l, raw.y / l, raw.z / l)
        } else {
            let fallback = chord_mid - st.center;
            let fl = fallback.length().max(1.0e-9);
            Vec3::new(fallback.x / fl, fallback.y / fl, fallback.z / fl)
        }
    };
    let push = (r * 0.35).max(0.05);
    let corner_out = st.edge_point + out_dir * push;

    // Closing segment 1: cliff_point -> corner_out.
    let d1 = corner_out - st.cliff_point;
    let l1 = d1.length();
    if l1 <= 1.0e-9 {
        return None;
    }
    let l1_curve = Line::new(st.cliff_point, Vec3::new(d1.x / l1, d1.y / l1, d1.z / l1)).ok()?;
    let l1_ivl = Extent1d::new(0.0, l1)?;

    // Closing segment 2: corner_out -> kept_point.
    let d2 = st.kept_point - corner_out;
    let l2 = d2.length();
    if l2 <= 1.0e-9 {
        return None;
    }
    let l2_curve = Line::new(corner_out, Vec3::new(d2.x / l2, d2.y / l2, d2.z / l2)).ok()?;
    let l2_ivl = Extent1d::new(0.0, l2)?;

    Some(vec![
        PatchSide::new(Curve::Circle(arc_circle), arc_ivl),
        PatchSide::new(Curve::Line(l1_curve), l1_ivl),
        PatchSide::new(Curve::Line(l2_curve), l2_ivl),
    ])
}

/// Whether a blend tool solid along `edge_id` may safely extrapolate slightly past its start
/// (`at_start = true`) or end (`at_start = false`) vertex into open air.
///
/// Returns `false` (requiring flush termination at the vertex) whenever either primary support
/// face continues past the vertex along the outward edge tangent or any non-support face at the
/// vertex blocks that direction (e.g. notch lips in `rail_rests_on_edge` or window side walls in
/// `chamfer_past_slivers`).
pub(crate) fn can_extrapolate_past_end(
    body: &Brep,
    edge_id: EdgeId,
    faces: [FaceId; 2],
    at_start: bool,
) -> bool {
    let Some(ev) = body.edge(edge_id) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return false;
    };
    let [v_start, v_end] = ev.ends();
    if v_start == v_end {
        return false;
    }
    let (v_pt, t_out) = if at_start {
        let Some(t) = super::gear1::curve_tangent_unit(curve, interval.min()) else {
            return false;
        };
        (curve.point(interval.min()), Vec3::new(-t.x, -t.y, -t.z))
    } else {
        let Some(t) = super::gear1::curve_tangent_unit(curve, interval.max()) else {
            return false;
        };
        (curve.point(interval.max()), t)
    };
    let v_proj = Vec3::new(v_pt.x, v_pt.y, v_pt.z).dot(t_out);
    for &fid in &faces {
        if let Some(f) = body.face(fid)
            && let Some(bx) = f.bounding_box()
        {
            let lo = bx.min();
            let hi = bx.max();
            let max_proj = (if t_out.x >= 0.0 { hi.x } else { lo.x }) * t_out.x
                + (if t_out.y >= 0.0 { hi.y } else { lo.y }) * t_out.y
                + (if t_out.z >= 0.0 { hi.z } else { lo.z }) * t_out.z;
            if max_proj > v_proj + 1.0e-3 {
                return false;
            }
        }
    }
    let p_s = body.vertex(v_start).map(scx_brep::Vertex::point);
    let p_e = body.vertex(v_end).map(scx_brep::Vertex::point);
    let target_v = match (p_s, p_e) {
        (Some(ps), Some(pe)) if ps.distance(v_pt) <= pe.distance(v_pt) => v_start,
        (Some(_), Some(_)) => v_end,
        _ if at_start => v_start,
        _ => v_end,
    };
    for f in body.faces() {
        let fid = f.id();
        if fid == faces[0] || fid == faces[1] {
            continue;
        }
        let uses_v = f.uses().any(|u| {
            let [a, b] = u.edge().ends();
            a == target_v || b == target_v
        });
        if !uses_v {
            continue;
        }
        if let Some(uv) = f
            .uv_box()
            .map(|b| Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y)))
            && let Some(n_out) = face_outward_normal(body, fid, uv)
            && n_out.dot(t_out) < -0.1
        {
            return false;
        }
    }
    true
}

/// If the end vertex of `edge_id` meets a slanted planar end face (e.g., flared/narrowing window
/// side walls in `chamfer_past_slivers` or leaning plate ends in `kept_far_edge`), return
/// `(vertex_point, unit_normal_pointing_away_from_edge_midpoint)`.
pub(crate) fn slanted_end_plane(
    body: &Brep,
    edge_id: EdgeId,
    faces: [FaceId; 2],
    at_start: bool,
) -> Option<(Point3, Vec3)> {
    let ev = body.edge(edge_id)?;
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = ev.shape()
    else {
        return None;
    };
    let [v_start, v_end] = ev.ends();
    if v_start == v_end {
        return None;
    }
    let dir = line.direction();
    let dir_len = dir.length();
    if !dir_len.is_finite() || dir_len <= 1.0e-12 {
        return None;
    }
    let ez = Vec3::new(dir.x / dir_len, dir.y / dir_len, dir.z / dir_len);
    let v_pt = line.point(if at_start {
        interval.min()
    } else {
        interval.max()
    });
    let mid_pt = line.point(interval.mid());
    let p_s = body.vertex(v_start).map(scx_brep::Vertex::point);
    let p_e = body.vertex(v_end).map(scx_brep::Vertex::point);
    let target_v = match (p_s, p_e) {
        (Some(ps), Some(pe)) if ps.distance(v_pt) <= pe.distance(v_pt) => v_start,
        (Some(_), Some(_)) => v_end,
        _ if at_start => v_start,
        _ => v_end,
    };

    let mut found: Option<Vec3> = None;
    for f in body.faces() {
        let fid = f.id();
        if fid == faces[0] || fid == faces[1] {
            continue;
        }
        let uses_v = f.uses().any(|u| {
            let [a, b] = u.edge().ends();
            a == target_v || b == target_v
        });
        if !uses_v {
            continue;
        }
        let Surface::Plane(plane) = f.surface() else {
            return None;
        };
        let n_raw = plane.frame().z().as_vec();
        let align = n_raw.dot(ez).abs();
        // Skip coplanar/parallel faces; only capture genuinely slanted end planes.
        if align <= 0.15 || align >= 1.0 - 1.0e-5 {
            continue;
        }
        let n_away = if (mid_pt - v_pt).dot(n_raw) > 0.0 {
            Vec3::new(-n_raw.x, -n_raw.y, -n_raw.z)
        } else {
            n_raw
        };
        if found.is_some() {
            // Multiple distinct slanted planes at one vertex: let native corner engine handle it.
            return None;
        }
        found = Some(n_away);
    }
    found.map(|n| (v_pt, n))
}

/// Subtract the half-space `{ p : (p - plane_pt) · n_away >= 0 }` from `tool` so `tool` ends
/// flush on the exact slanted end plane.
pub(crate) fn clip_tool_to_plane(
    tool: &Brep,
    plane_pt: Point3,
    n_away: Vec3,
    reach: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let Some(tb) = tool.bounding_box() else {
        return Ok(None);
    };
    let span_diag = (tb.max() - tb.min()).length().max(reach * 4.0) + 4.0;
    let ref_v = if n_away.x.abs() < 0.8 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let ax_raw = ref_v - n_away * ref_v.dot(n_away);
    let ax_len = ax_raw.length();
    if ax_len <= 1.0e-9 {
        return Ok(None);
    }
    let ax = Vec3::new(ax_raw.x / ax_len, ax_raw.y / ax_len, ax_raw.z / ax_len);
    let ay = n_away.cross(ax);
    let origin = plane_pt - ax * span_diag - ay * span_diag;
    let Ok(frame) = Frame::from_axes(origin, ax, n_away) else {
        return Ok(None);
    };
    let side = Length::from_mm(2.0 * span_diag);
    let depth = Length::from_mm(span_diag);
    let half_space = match scx_make::block(&frame, [side, side, depth], cx) {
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
    Ok(
        super::boolean_fast::boolean_with_facts(tool, &half_space, BooleanOp::Subtract, &[], cx)?
            .map(|d| d.body),
    )
}

/// Extrapolate start and end stations slightly past the edge ends to avoid coplanar end caps.
fn extend_end_stations(stations: &[HoldLineStation]) -> Vec<HoldLineStation> {
    extend_end_stations_sides(stations, true, true)
}

/// Extrapolate only the open ends approved by [`can_extrapolate_past_end`].
fn extend_end_stations_sides(
    stations: &[HoldLineStation],
    ext_start: bool,
    ext_end: bool,
) -> Vec<HoldLineStation> {
    let n = stations.len();
    if n < 2 || (!ext_start && !ext_end) {
        return stations.to_vec();
    }
    let mut out = Vec::with_capacity(n);
    for (i, &st) in stations.iter().enumerate() {
        if i == 0 && ext_start {
            if let Some(&next) = stations.get(1) {
                out.push(extrapolate_station(&st, &next, 0.08));
            } else {
                out.push(st);
            }
        } else if i + 1 == n && ext_end {
            if let Some(&prev) = stations.get(n - 2) {
                out.push(extrapolate_station(&st, &prev, 0.08));
            } else {
                out.push(st);
            }
        } else {
            out.push(st);
        }
    }
    out
}

fn extrapolate_station(
    end: &HoldLineStation,
    neighbor: &HoldLineStation,
    frac: f64,
) -> HoldLineStation {
    let shift = |a: Point3, b: Point3| a + (a - b) * frac;
    HoldLineStation {
        cliff_param: end.cliff_param,
        cliff_point: shift(end.cliff_point, neighbor.cliff_point),
        kept_uv: end.kept_uv,
        kept_point: shift(end.kept_point, neighbor.kept_point),
        kept_normal: end.kept_normal,
        center: shift(end.center, neighbor.center),
        effective_r: end.effective_r,
        edge_point: shift(end.edge_point, neighbor.edge_point),
    }
}

fn stations_are_straight(stations: &[HoldLineStation]) -> bool {
    let (Some(first), Some(last)) = (stations.first(), stations.last()) else {
        return true;
    };
    let chord = last.center - first.center;
    let len = chord.length();
    if len <= 1.0e-9 {
        return true;
    }
    let dir = Vec3::new(chord.x / len, chord.y / len, chord.z / len);
    for st in stations {
        let v = st.center - first.center;
        let proj = v.dot(dir);
        let perp = v - dir * proj;
        if perp.length() > 1.0e-5 * len.max(1.0) {
            return false;
        }
        if (st.effective_r - first.effective_r).abs() > 1.0e-5 * first.effective_r.max(1.0) {
            return false;
        }
    }
    true
}

/// Build a first-class [`Blend`] carrying [`HoldLine`] metadata (Q5 Option B) for a Mode B
/// sharp cliff-edge hold-line event.
fn build_hold_line_blend(orig: &Brep, event: &CliffHoldLineEvent, ask: &BlendAsk) -> Option<Blend> {
    let kept_surface = orig.face(event.kept_face)?.surface().clone();
    let cliff_surface = orig.face(event.cliff_face)?.surface().clone();
    let cliff_edge_view = orig.edge(event.cliff_edge)?;
    let EdgeShape::Curve {
        curve: rim_curve, ..
    } = cliff_edge_view.shape()
    else {
        return None;
    };
    if event.stations.len() < 2 {
        return None;
    }

    // Order stations by monotonically increasing `cliff_param` so the UV rail matches `rim_curve`.
    let mut ordered = event.stations.clone();
    if ordered.first()?.cliff_param > ordered.last()?.cliff_param {
        ordered.reverse();
    }
    let t0 = ordered.first()?.cliff_param;
    let t1 = ordered.last()?.cliff_param;
    if !(t0.is_finite() && t1.is_finite() && t1 > t0) {
        return None;
    }

    // Determine the exact ball-side normal sense on the kept support surface.
    let mid = ordered.get(ordered.len() / 2)?;
    let jet = kept_surface.jet::<1>(mid.kept_uv, [Approach::Above; 2]);
    let kept_side = if let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) {
        if (mid.center - mid.kept_point).dot(su.cross(sv)) >= 0.0 {
            Side::Front
        } else {
            Side::Back
        }
    } else {
        Side::Front
    };

    let kept_rail = build_uv_rail_from_stations(&ordered)?;
    let fallback_cliff_rail = Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).ok()?);

    let kept_support = Support::new(Arc::new(kept_surface), kept_side, kept_rail);
    let cliff_support = Support::new(Arc::new(cliff_surface), Side::Front, fallback_cliff_rail);
    let nominal_r = event.requested_r.max(event.min_effective_r).max(1.0e-6);
    let size = scx_surface::blend::Size::Constant(Length::from_mm(nominal_r));
    let blend = Blend::new(
        [kept_support, cliff_support],
        rim_curve.clone(),
        size,
        ask.section,
    )
    .ok()?;
    Some(blend.with_hold_line(HoldLine {
        kept_support: 0,
        cliff_curve: rim_curve.clone(),
        cliff_span: [t0, t1],
        min_effective_r: Length::from_mm(event.min_effective_r.max(1.0e-9)),
    }))
}

/// Build a 2D UV rail `Curve2` mapping `cliff_param` directly to each station's `kept_uv`.
///
/// Uses an exact `Curve2::Line` when all stations lie collinearly in UV, and a clamped degree-1
/// `Curve2::Nurbs` interpolating every station knot `(cliff_param, kept_uv)` otherwise.
fn build_uv_rail_from_stations(ordered: &[HoldLineStation]) -> Option<Curve2> {
    let first = ordered.first()?;
    let last = ordered.last()?;
    let dt = last.cliff_param - first.cliff_param;
    if !(dt.is_finite() && dt > 1.0e-12) {
        return None;
    }
    let duv = last.kept_uv - first.kept_uv;
    let vel = Vec2::new(duv.x / dt, duv.y / dt);
    let origin = first.kept_uv - vel * first.cliff_param;
    let collinear = vel.length() > 1.0e-12
        && ordered.iter().all(|st| {
            let pred = origin + vel * st.cliff_param;
            (st.kept_uv - pred).length() <= 1.0e-6
        });
    if collinear && let Ok(line) = Line2::new(origin, vel) {
        return Some(Curve2::Line(line));
    }

    // Deduplicate non-increasing parameters and build a clamped degree-1 NURBS UV polyline.
    let mut ts = Vec::with_capacity(ordered.len());
    let mut pts = Vec::with_capacity(ordered.len());
    for st in ordered {
        if ts
            .last()
            .is_none_or(|&prev| st.cliff_param > prev + 1.0e-12)
        {
            ts.push(st.cliff_param);
            pts.push([st.kept_uv.x, st.kept_uv.y]);
        }
    }
    if ts.len() >= 2 {
        let mut knots = Vec::with_capacity(ts.len() + 2);
        if let Some(&first_t) = ts.first() {
            knots.push(first_t);
        }
        knots.extend_from_slice(&ts);
        if let Some(&last_t) = ts.last() {
            knots.push(last_t);
        }
        if let Ok(kv) = KnotVector::new(1, knots)
            && let Ok(nc) = NurbsCurve::new(kv, pts, None)
        {
            return Some(Curve2::Nurbs(Arc::new(nc)));
        }
    }
    Line2::new(first.kept_uv, Vec2::new(1.0, 0.0))
        .ok()
        .map(Curve2::Line)
}

/// Promote newly created non-analytic Mode B NURBS strip faces in-place into first-class
/// `Surface::Procedural(Definition::Blend(BlendSurface))` carrying [`HoldLine`] metadata
/// (Q5 Option B).
fn promote_nurbs_hold_line_faces(
    orig: &Brep,
    current_body: &mut Brep,
    final_changes: &mut scx_brep::Changes,
    events: &[CliffHoldLineEvent],
    asks: &[BlendAsk],
    cx: &Cx<'_>,
) {
    let mut promotions: Vec<(FaceId, Surface)> = Vec::new();
    let tol = current_body.resolution().zone().mm().max(1.0e-6);

    for event in events {
        let Some(ask) = asks.get(event.ask_index) else {
            continue;
        };
        let Some(blend) = build_hold_line_blend(orig, event, ask) else {
            continue;
        };
        let cliff_span = blend.hold_line().map(|hl| hl.cliff_span);
        for &(fid, _) in &final_changes.faces.created {
            if promotions.iter().any(|(existing, _)| *existing == fid) {
                continue;
            }
            let Some(face_view) = current_body.face(fid) else {
                continue;
            };
            if !is_blend_strip_face(face_view, &event.stations) {
                continue;
            }
            let Surface::Nurbs(nurbs_arc) = face_view.surface() else {
                continue;
            };
            let along = cliff_span
                .and_then(|[a, b]| Extent1d::new(a, b))
                .unwrap_or_else(|| nurbs_arc.knot_vector(ParamAxis::U).domain());
            let Ok(blend_net) =
                BlendNet::from_hold_line(blend.clone(), along, tol, (**nurbs_arc).clone())
            else {
                continue;
            };
            let blend_surface = BlendSurface::from(blend_net);
            let Ok(proc_surface) = Procedural::new(blend_surface) else {
                continue;
            };
            promotions.push((fid, Surface::Procedural(Arc::new(proc_surface))));
        }
    }

    if promotions.is_empty() {
        return;
    }

    let prev_body = current_body.clone();
    let mut draft = current_body.clone().into_draft();
    for (fid, surface) in promotions {
        if let Some(fr) = draft.face_mut(fid) {
            fr.surface = surface;
        }
    }
    if let Ok((promoted, promo_changes)) = draft.finish_sides_carried(cx.doc, &[&prev_body]) {
        let prev_changes = core::mem::take(final_changes);
        *final_changes = prev_changes.then(promo_changes, &promoted, |o| o);
        *current_body = promoted;
    }
}

fn exact_round_of_surface(surface: &Surface) -> Option<ExactRound> {
    match surface {
        Surface::Plane(p) => Some(ExactRound::Plane(*p)),
        Surface::Cylinder(c) => Some(ExactRound::Cylinder(*c)),
        Surface::Cone(c) => Some(ExactRound::Cone(*c)),
        Surface::Sphere(s) => Some(ExactRound::Sphere(*s)),
        Surface::Torus(t) => Some(ExactRound::Torus(*t)),
        _ => None,
    }
}

fn collect_edge_roll_made_faces(
    orig: &Brep,
    result: &Brep,
    changes: &scx_brep::Changes,
    event: &CliffHoldLineEvent,
    ask: &BlendAsk,
) -> Vec<MadeFace> {
    let Some(kept_face_view) = orig.face(event.kept_face) else {
        return Vec::new();
    };
    let Some(cliff_edge_view) = orig.edge(event.cliff_edge) else {
        return Vec::new();
    };
    let EdgeShape::Curve {
        curve: rim_curve, ..
    } = cliff_edge_view.shape()
    else {
        return Vec::new();
    };

    let (Some(first), Some(last)) = (event.stations.first(), event.stations.last()) else {
        return Vec::new();
    };
    let spine_dir = last.center - first.center;
    let spine_len = spine_dir.length();
    let spine_curve = if spine_len > 1.0e-9 {
        Line::new(
            first.center,
            Vec3::new(
                spine_dir.x / spine_len,
                spine_dir.y / spine_len,
                spine_dir.z / spine_len,
            ),
        )
        .map_or_else(|_| rim_curve.clone(), Curve::Line)
    } else {
        rim_curve.clone()
    };

    let uv_dir = last.kept_uv - first.kept_uv;
    let uv_dir_norm = if uv_dir.length() > 1.0e-12 {
        uv_dir
    } else {
        Vec2::new(1.0, 0.0)
    };
    let Ok(rail_line) = Line2::new(first.kept_uv, uv_dir_norm) else {
        return Vec::new();
    };
    let support = Support::new(
        Arc::new(kept_face_view.surface().clone()),
        Side::Front,
        Curve2::Line(rail_line),
    );
    let base_edge_roll = EdgeRoll {
        support,
        rim: event.cliff_edge,
        rim_curve: rim_curve.clone(),
        spine: spine_curve,
        size: scx_surface::blend::Size::Constant(Length::from_mm(event.requested_r)),
        section: ask.section,
        round: None,
    };

    // Promoted `Definition::Blend` hold-line faces carry `MadeBlend::Rolled(blend)`; analytic
    // Mode B faces carry `MadeBlend::OnEdge` with their exact `ExactRound`.
    let mut out = Vec::new();
    for &(fid, _) in &changes.faces.created {
        let Some(f) = result.face(fid) else {
            continue;
        };
        if !is_blend_strip_face(f, &event.stations) {
            continue;
        }
        let blend = match f.surface() {
            Surface::Procedural(p) => match p.definition() {
                Definition::Blend(bs) if bs.base().blend().hold_line().is_some() => {
                    MadeBlend::Rolled(bs.base().blend().clone())
                }
                _ => MadeBlend::OnEdge(base_edge_roll.clone()),
            },
            other => {
                let mut er = base_edge_roll.clone();
                er.round = exact_round_of_surface(other);
                MadeBlend::OnEdge(er)
            }
        };
        out.push(MadeFace {
            face: fid,
            edge: event.blend_edge,
            chain: 0,
            ask: event.ask_index,
            blend,
            wedge: None,
        });
    }
    out
}

fn is_blend_strip_face(face: scx_brep::Face<'_>, stations: &[HoldLineStation]) -> bool {
    let Some(mid) = stations.get(stations.len() / 2) else {
        return false;
    };
    let Some(fb) = face.bounding_box() else {
        return false;
    };
    let r = mid.effective_r;
    let lo = fb.min();
    let hi = fb.max();
    let near = |p: Point3| {
        p.x >= lo.x - r * 0.25
            && p.x <= hi.x + r * 0.25
            && p.y >= lo.y - r * 0.25
            && p.y <= hi.y + r * 0.25
            && p.z >= lo.z - r * 0.25
            && p.z <= hi.z + r * 0.25
    };
    near(mid.kept_point) && near(mid.cliff_point)
}
