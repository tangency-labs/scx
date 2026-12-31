// Written for solidcorex. Apache-2.0.
//! Analytic concave boss-foot revolved torus handler and collinear/pocket/hole concave bridge
//! handler for the Tier-3 spatial blend planner.
//!
//! 1. **Axisymmetric concave boss feet** (`try_build_concave_boss_revolve`):
//!    Handles full-circle, split-arc, and overhanging partial-arc circular concave edges where a
//!    coaxial `Cylinder` or `Cone` boss meets a planar floor (including split-line floors as in
//!    `foot_over_split_lines`, overhanging plate edges as in `boss_over_edge` and
//!    `two_bosses_on_plate`, and sequential or simultaneous colliding boss rings). Revolves the
//!    exact 2D concave rolling-ball spandrel `360°` via `scx_make::revolve` into an exact analytic
//!    `Surface::Torus` ring solid, clips to the extruded planar floor footprint when overhanging,
//!    unions onto `body` via [`super::boolean_fast::boolean_with_facts`], and merges co-toroidal
//!    faces across split cone seams via `scx_stitch::merge_faces`.
//! 2. **Concave slot, pocket, hole & bored-pin bridges** (`try_build_collinear_slot_bridge`):
//!    Handles collinear straight concave edges parted by a rectangular slot or cylindrical pocket
//!    (`step_edge_pocket` `slot`/`pocket`), as well as single straight concave edges with
//!    cylindrical holes or bored pins inside the blend band (`step_edge_pocket` `hole`/`bored pin`,
//!    for both `Size::Radius` and `Size::Chamfer` and arbitrary wall `lean` angles). Extrudes one
//!    analytic concave `Surface::Cylinder` or `Surface::Plane` spandrel, subtracts exact keep-void
//!    slot blocks and/or hole/pocket cylinders, and unions onto `body`.

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, EdgeId, EdgeShape, FaceId,
    op::{Cx, Done, Report, settle},
};
use scx_curve::Curve;
use scx_make::{Span, block, cylinder, extrude};
use scx_num::{
    budget::{Budget, Exhausted, Stop},
    frame::{Frame, Sense},
    units::Length,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_stitch::StitchError;
use scx_surface::{Surface, blend::Section};

use crate::{BlendAsk, Blended, InsertError, Size};

use super::{
    footprint::FootprintRange,
    gear1::{
        SelectedEdgeInfo, curve_tangent_unit, edge_dihedral_and_convexity, face_outward_normal,
        into_face_direction,
    },
    refine::HoldLineStation,
    sliver::canonicalize_warnings,
};

/// Build concave axisymmetric boss-foot fillets (circular or partial-arc edge between a planar
/// floor and a coaxial cylinder or cone boss) via exact analytic `scx_make::revolve`
/// (`Surface::Torus`), optional floor-footprint clipping (`BooleanOp::Intersect`), and
/// `BooleanOp::Union`.
///
/// Supports:
/// - Full 360° circular boss feet (single edge or split across coplanar sketch lines / split
///   cone faces, merging split torus faces back into a single `Surface::Torus`).
/// - Overhanging boss feet whose outer fillet ring `rc` runs past the plate's outer walls
///   (`two_bosses_on_plate`, `foot_over_split_lines` large `r`) or whose boss itself overhangs
///   the plate's edge (`boss_over_edge`).
/// - Sequential and simultaneous colliding boss rings on the same planar floor (intersecting in
///   a sharp ridge).
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn try_build_concave_boss_revolve(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if asks.is_empty() {
        return Ok(None);
    }
    let Some(body_box) = body.bounding_box() else {
        return Ok(None);
    };

    let mut budget = cx.budget();

    // Validate that every asked edge is a concave constant-radius circular arc/circle on a
    // planar floor + coaxial cylinder/cone boss, and group coaxial arcs into boss-foot specs.
    let mut specs: Vec<BossFootSpec> = Vec::new();
    let mut group_spans: Vec<f64> = Vec::new();
    let mut seen = BTreeSet::new();
    for (ask_idx, ask) in asks.iter().enumerate() {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let Size::Radius(rad_len) = ask.size else {
            return Ok(None);
        };
        if !matches!(ask.section, Section::Circle) {
            return Ok(None);
        }
        let r_ball = rad_len.mm();
        if !r_ball.is_finite() || r_ball <= 1.0e-6 {
            return Ok(None);
        }
        for &eid in &ask.edges {
            cx.stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            if !seen.insert(eid) {
                continue;
            }
            let Some((spec, arc_span)) =
                inspect_boss_foot_arc(body, eid, ask_idx, r_ball, &body_box)
            else {
                return Ok(None);
            };
            // Merge into an existing coaxial group if matching origin, floor normal, and foot radius.
            let mut merged = false;
            for (existing, span_acc) in specs.iter_mut().zip(group_spans.iter_mut()) {
                if existing.orig.distance(spec.orig) <= 1.0e-4
                    && existing.n_floor.dot(spec.n_floor) > 1.0 - 1.0e-5
                    && (existing.r_foot - spec.r_foot).abs() <= 1.0e-4
                    && (existing.rc - spec.rc).abs() <= 1.0e-4
                {
                    *span_acc += arc_span;
                    existing.overhangs_box |= spec.overhangs_box;
                    if !existing.floor_faces.contains(&spec.floor_face) {
                        existing.floor_faces.push(spec.floor_face);
                    }
                    if !existing.wall_faces.contains(&spec.wall_face) {
                        existing.wall_faces.push(spec.wall_face);
                    }
                    merged = true;
                    break;
                }
            }
            if !merged {
                specs.push(spec);
                group_spans.push(arc_span);
            }
        }
    }
    if specs.is_empty() {
        return Ok(None);
    }

    // Verify each boss group is either a full 360° loop or an overhanging partial arc bounded
    // by the plate's outer perimeter, and classify clearance against obstacles above the floor.
    let mut needs_clip: Vec<bool> = Vec::with_capacity(specs.len());
    for (spec, &span) in specs.iter().zip(group_spans.iter()) {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let is_full_circle = (span - core::f64::consts::TAU).abs() <= 1.0e-3;
        if !is_full_circle && span < 0.25 {
            return Ok(None);
        }
        match verify_ring_clearance(body, spec, is_full_circle, &mut budget, cx.stop)? {
            RingClearance::Blocked => return Ok(None),
            RingClearance::InsideFloor => needs_clip.push(false),
            RingClearance::OverhangsFloor => needs_clip.push(true),
        }
    }

    let owed_mark = cx.scratch.owed_mark();
    let mut current_body = body.clone();
    let mut composed_changes: Option<scx_brep::Changes> = None;
    let mut composed_report = Report::empty(0);
    let mut built_info: Vec<(SelectedEdgeInfo, HoldLineStation)> = Vec::new();

    for (spec, clip_to_floor) in specs.iter().zip(needs_clip) {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let Some(mut ring) = build_boss_revolve_ring(body.resolution(), spec, cx)? else {
            return Ok(None);
        };
        if clip_to_floor {
            let Some(floor_prism) =
                build_floor_footprint_prism(&current_body, spec, &mut budget, cx)?
            else {
                return Ok(None);
            };
            let Some(clipped) = super::boolean_fast::boolean_with_facts(
                &ring,
                &floor_prism,
                BooleanOp::Intersect,
                &[],
                cx,
            )?
            else {
                return Ok(None);
            };
            ring = clipped.body;
        }

        let mut hint_faces = Vec::new();
        for &ff in &spec.floor_faces {
            if let Some(ch) = &composed_changes {
                hint_faces.extend(ch.faces.kept(ff));
            } else {
                hint_faces.push(ff);
            }
        }
        let Some(done_bool) = super::boolean_fast::boolean_with_facts(
            &current_body,
            &ring,
            BooleanOp::Union,
            &hint_faces,
            cx,
        )?
        else {
            return Ok(None);
        };
        let _ = done_bool.changes.faces.created.len();
        composed_changes = Some(match composed_changes {
            None => done_bool.changes,
            Some(prev) => prev.then(done_bool.changes, &done_bool.body, |o| o),
        });
        composed_report = composed_report.then(done_bool.report);
        current_body = done_bool.body;

        // When a circular boss wall or floor was split across multiple faces (e.g.
        // `foot_over_split_lines`), merge all co-toroidal faces belonging to this revolved ring
        // back into a single periodic `Surface::Torus` face.
        let mut torus_faces: Vec<FaceId> = Vec::new();
        for f in current_body.faces() {
            cx.stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let Surface::Torus(tor) = f.surface() else {
                continue;
            };
            let tor_axis = tor.frame().z().as_vec();
            if tor_axis.dot(spec.n_floor).abs() <= 1.0 - 1.0e-5 {
                continue;
            }
            let dv = tor.frame().origin() - spec.orig;
            let radial_off = (dv - spec.n_floor * dv.dot(spec.n_floor)).length();
            if radial_off <= 1.0e-3
                && (tor.major().mm() - spec.rc).abs() <= 1.0e-3
                && (tor.minor().mm() - spec.hc).abs() <= 1.0e-3
            {
                torus_faces.push(f.id());
            }
        }
        torus_faces.sort_unstable();
        torus_faces.dedup();
        if torus_faces.len() > 1 {
            match scx_stitch::merge_faces(&current_body, &torus_faces, cx) {
                Ok(merged) => {
                    composed_changes = Some(match composed_changes {
                        None => merged.done.changes,
                        Some(prev) => prev.then(merged.done.changes, &merged.done.body, |o| o),
                    });
                    composed_report.warnings.extend(merged.done.report.warnings);
                    composed_report.work =
                        composed_report.work.saturating_add(merged.done.report.work);
                    current_body = merged.done.body;
                }
                Err(StitchError::Exhausted { limit }) => {
                    return Err(InsertError::Exhausted(Exhausted { limit }));
                }
                Err(StitchError::Cancelled) => return Err(InsertError::Stopped),
                Err(_) => {
                    // Keep the valid split torus faces if stitch declines to merge.
                }
            }
        }

        built_info.push((spec.info, spec.sample_station));
    }

    let Some(final_changes) = composed_changes else {
        return Ok(None);
    };

    let mut made = Vec::new();
    for (info, st) in &built_info {
        if let Some(ask) = asks.get(info.ask_index) {
            made.extend(super::foreign::collect_rolled_made_faces(
                body,
                &current_body,
                &final_changes,
                *info,
                &[*st, *st],
                ask,
            ));
        }
    }

    // Exact analytic revolved `Surface::Torus` + `scx_boolean` certifies cleanly without stamping
    // `Owed::Tier3SpatialPlan`; settle any debt owed by `scx_make`/`scx_boolean` directly.
    let owed_warnings = settle(&mut current_body, cx.scratch, owed_mark);
    composed_report.warnings.extend(owed_warnings);
    canonicalize_warnings(&mut composed_report.warnings);

    let report = Report {
        warnings: composed_report.warnings,
        skipped: Vec::new(),
        raised: composed_report.raised,
        work: composed_report.work.saturating_add(budget.used()),
        closed: composed_report.closed,
    };
    let done = Done::new(current_body, final_changes, report);
    Ok(Some(Blended::new(done, made, Vec::new())))
}

struct BossFootSpec {
    info: SelectedEdgeInfo,
    floor_face: FaceId,
    wall_face: FaceId,
    floor_faces: Vec<FaceId>,
    wall_faces: Vec<FaceId>,
    orig: Point3,
    rx: Vec3,
    n_floor: Vec3,
    r_foot: f64,
    rc: f64,
    hc: f64,
    p_wall_r: f64,
    p_wall_h: f64,
    overhangs_box: bool,
    sample_station: HoldLineStation,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RingClearance {
    InsideFloor,
    OverhangsFloor,
    Blocked,
}

fn inspect_boss_foot_arc(
    body: &Brep,
    eid: EdgeId,
    ask_index: usize,
    r_ball: f64,
    body_box: &scx_num::extent3d::Extent3d,
) -> Option<(BossFootSpec, f64)> {
    let ev = body.edge(eid)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(circ),
        interval,
    } = ev.shape()
    else {
        return None;
    };
    let arc_span = (interval.max() - interval.min()).abs();
    if !arc_span.is_finite() || arc_span <= 1.0e-4 || arc_span > core::f64::consts::TAU + 1.0e-3 {
        return None;
    }
    let pair = body.edge_face_pair(eid)?;
    let faces = if pair[0] <= pair[1] {
        pair
    } else {
        [pair[1], pair[0]]
    };
    let (dihedral_rad, is_convex) = edge_dihedral_and_convexity(body, eid, faces);
    if is_convex {
        return None;
    }
    let f0 = body.face(faces[0])?;
    let f1 = body.face(faces[1])?;
    let (floor_fid, wall_fid) = match (f0.surface(), f1.surface()) {
        (Surface::Plane(_), Surface::Cylinder(_) | Surface::Cone(_)) => (faces[0], faces[1]),
        (Surface::Cylinder(_) | Surface::Cone(_), Surface::Plane(_)) => (faces[1], faces[0]),
        _ => return None,
    };

    let t_mid = 0.5 * (interval.min() + interval.max());
    let p_edge = circ.point(t_mid);
    let uv_floor = body.face(floor_fid)?.uv_on_edge(eid, t_mid)?;
    let uv_wall = body.face(wall_fid)?.uv_on_edge(eid, t_mid)?;
    let n_floor = face_outward_normal(body, floor_fid, uv_floor)?;
    let n_wall = face_outward_normal(body, wall_fid, uv_wall)?;

    let orig = circ.frame().origin();
    let circ_axis = circ.frame().z().as_vec();
    if circ_axis.dot(n_floor).abs() < 1.0 - 1.0e-5 {
        return None;
    }

    // Verify boss wall is strictly coaxial with the circle around `orig` + `n_floor`.
    let wall_face = body.face(wall_fid)?;
    match wall_face.surface() {
        Surface::Cylinder(cyl) => {
            if cyl.frame().z().as_vec().dot(n_floor).abs() < 1.0 - 1.0e-5 {
                return None;
            }
            let d = cyl.frame().origin() - orig;
            if (d - n_floor * d.dot(n_floor)).length() > 1.0e-4 {
                return None;
            }
        }
        Surface::Cone(cone) => {
            if cone.frame().z().as_vec().dot(n_floor).abs() < 1.0 - 1.0e-5 {
                return None;
            }
            let d = cone.frame().origin() - orig;
            if (d - n_floor * d.dot(n_floor)).length() > 1.0e-4 {
                return None;
            }
        }
        _ => return None,
    }

    let r_vec = (p_edge - orig) - n_floor * (p_edge - orig).dot(n_floor);
    let r_foot = r_vec.length();
    if r_foot <= 1.0e-5 {
        return None;
    }
    let rx = Vec3::new(r_vec.x / r_foot, r_vec.y / r_foot, r_vec.z / r_foot);
    let nw_r = n_wall.dot(rx);
    let nw_h = n_wall.dot(n_floor);
    // Exterior boss wall must face outward radially (`nw_r > 0.1`).
    if nw_r <= 0.1 {
        return None;
    }

    let hc = r_ball;
    let rc = r_foot + r_ball * (1.0 - nw_h) / nw_r;
    let p_wall_r = rc - r_ball * nw_r;
    let p_wall_h = hc - r_ball * nw_h;
    if p_wall_r <= 1.0e-4 || p_wall_h <= 1.0e-5 || rc <= r_foot + 1.0e-5 {
        return None;
    }

    // Ensure the boss wall is tall enough to hold `p_wall_h` without overflowing the boss top.
    let wall_box = wall_face.bounding_box()?;
    let wall_max_h = max_box_height_above(&wall_box, orig, n_floor);
    if p_wall_h >= wall_max_h - 1.0e-3 {
        return None;
    }

    // Record whether the outer fillet ring approaches or overhangs `body_box`.
    let bmin = body_box.min();
    let bmax = body_box.max();
    let ry = n_floor.cross(rx);
    let mut overhangs_box = false;
    for dir in [
        rx,
        Vec3::new(-rx.x, -rx.y, -rx.z),
        ry,
        Vec3::new(-ry.x, -ry.y, -ry.z),
    ] {
        let p = orig + dir * (rc + 1.0e-3);
        if p.x < bmin.x - 1.0e-5
            || p.x > bmax.x + 1.0e-5
            || p.y < bmin.y - 1.0e-5
            || p.y > bmax.y + 1.0e-5
            || p.z < bmin.z - 1.0e-5
            || p.z > bmax.z + 1.0e-5
        {
            overhangs_box = true;
            break;
        }
    }

    let ask_dummy = BlendAsk {
        edges: vec![eid],
        size: Size::Radius(Length::from_mm(r_ball)),
        section: Section::Circle,
    };
    let footprint = FootprintRange::from_ask(&ask_dummy, dihedral_rad);
    let info = SelectedEdgeInfo {
        edge: eid,
        ask_index,
        faces,
        is_convex: false,
        dihedral_rad,
        footprint,
    };
    let sample_station = HoldLineStation {
        cliff_param: t_mid,
        cliff_point: orig + rx * p_wall_r + n_floor * p_wall_h,
        kept_uv: uv_floor,
        kept_point: orig + rx * rc,
        kept_normal: n_floor,
        center: orig + rx * rc + n_floor * hc,
        effective_r: r_ball,
        edge_point: p_edge,
    };

    Some((
        BossFootSpec {
            info,
            floor_face: floor_fid,
            wall_face: wall_fid,
            floor_faces: vec![floor_fid],
            wall_faces: vec![wall_fid],
            orig,
            rx,
            n_floor,
            r_foot,
            rc,
            hc,
            p_wall_r,
            p_wall_h,
            overhangs_box,
            sample_station,
        },
        arc_span,
    ))
}

/// Classify whether the complete revolved boss-foot ring stays strictly inside the planar floor,
/// overhangs the floor's outer walls (requiring floor-footprint clipping), or is blocked by a
/// non-torus solid obstacle rising above the floor plane.
fn verify_ring_clearance(
    body: &Brep,
    spec: &BossFootSpec,
    is_full_circle: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RingClearance, InsertError> {
    let ring_margin = 1.0e-3;
    let mut ring_min = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut ring_max = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let ry = spec.n_floor.cross(spec.rx);
    for &(cr, ch) in &[
        (spec.rc + ring_margin, 0.0),
        (spec.rc + ring_margin, spec.p_wall_h + ring_margin),
    ] {
        for &(sx, sy) in &[(-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
            let p = spec.orig + spec.rx * (sx * cr) + ry * (sy * cr) + spec.n_floor * ch;
            ring_min.x = ring_min.x.min(p.x);
            ring_min.y = ring_min.y.min(p.y);
            ring_min.z = ring_min.z.min(p.z);
            ring_max.x = ring_max.x.max(p.x);
            ring_max.y = ring_max.y.max(p.y);
            ring_max.z = ring_max.z.max(p.z);
        }
    }
    let Some(ring_ext) = scx_num::extent3d::Extent3d::from_corners(ring_min, ring_max) else {
        return Ok(RingClearance::Blocked);
    };

    let mut overhangs = spec.overhangs_box || !is_full_circle;
    for f in body.faces_meeting(ring_ext) {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let fid = f.id();
        if spec.wall_faces.contains(&fid) || spec.floor_faces.contains(&fid) {
            continue;
        }
        // Coplanar split-line faces on the exact floor plane are allowed (and swallowed cleanly).
        if let Surface::Plane(pl) = f.surface() {
            let pn = pl.frame().z().as_vec();
            if pn.dot(spec.n_floor).abs() > 1.0 - 1.0e-6
                && (pl.frame().origin() - spec.orig).dot(spec.n_floor).abs() <= 1.0e-4
            {
                continue;
            }
        }
        // An existing revolved torus boss-foot face on the same floor (sequential colliding bosses
        // like `two_bosses_on_plate`) is allowed: unioning produces their exact sharp ridge.
        if matches!(f.surface(), Surface::Torus(_)) {
            continue;
        }
        if let Some(fb) = f.bounding_box() {
            let fh_min = min_box_height_above(&fb, spec.orig, spec.n_floor);
            let fh_max = max_box_height_above(&fb, spec.orig, spec.n_floor);
            let d_rad = min_radial_box_distance(&fb, spec.orig, spec.n_floor);
            if fh_min < -1.0e-3 {
                // Face extends below the floor plane: it is a plate outer side wall (even if an
                // earlier overhanging boss torus merged upward onto its upper edge).
                if d_rad < spec.rc + 1.0e-3 && fh_max > -1.0e-3 {
                    overhangs = true;
                }
            } else if fh_max > 1.0e-4 && d_rad < spec.rc + 1.0e-3 {
                return Ok(RingClearance::Blocked);
            }
        }
    }

    if overhangs {
        Ok(RingClearance::OverhangsFloor)
    } else {
        Ok(RingClearance::InsideFloor)
    }
}

/// Build the vertical extrusion prism covering the planar floor plate's outer footprint from
/// `z_floor - 0.1` to `z_floor + spec.hc + 0.5`.
///
/// Handles:
/// - Single planar floor with straight & circular-arc outer edges (`two_bosses_on_plate`).
/// - Partitioned coplanar floor faces split by sketch lines (`foot_over_split_lines`).
/// - Overhanging boss whose wall cuts the plate's outer edge (`boss_over_edge`): replaces the
///   contiguous boss-wall arc on the outer perimeter with its straight chord.
/// - Sequential colliding bosses where an earlier `Surface::Torus` cut the top floor face
///   (`two_bosses_on_plate` step 2): falls back cleanly to the plate's intact opposite bottom face
///   so the second boss ring clips only at the plate's outer walls and intersects the first torus
///   cleanly.
fn build_floor_footprint_prism(
    body: &Brep,
    spec: &BossFootSpec,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let coplanar = collect_coplanar_floor_faces(body, spec.orig, spec.n_floor, budget, cx.stop)?;
    if coplanar.is_empty() {
        return Ok(None);
    }

    // Check if any boundary edge of the top coplanar floor borders an existing `Surface::Torus`
    // face above the floor (meaning an earlier boss fillet already cut across the top face).
    let borders_earlier_torus = coplanar.iter().any(|&fid| {
        body.face(fid).is_some_and(|f| {
            f.uses().any(|u| {
                body.edge_face_pair(u.edge().id()).is_some_and(|pair| {
                    let other = if pair[0] == fid { pair[1] } else { pair[0] };
                    !coplanar.contains(&other)
                        && body
                            .face(other)
                            .is_some_and(|of| matches!(of.surface(), Surface::Torus(_)))
                })
            })
        })
    });

    // If an earlier torus cut the top face, try to recover the complete outer loop from the
    // plate's intact parallel opposite (bottom) face first.
    let segs = if borders_earlier_torus {
        match extract_opposite_plate_outer_segments(body, spec, budget, cx.stop)? {
            Some(s) => Some(s),
            None => extract_coplanar_outer_segments(body, &coplanar, spec, budget, cx.stop)?,
        }
    } else {
        extract_coplanar_outer_segments(body, &coplanar, spec, budget, cx.stop)?
    };

    let Some(segs) = segs else {
        return Ok(None);
    };
    let Ok(region) = scx_planar::Region::new(segs, Vec::new(), body.resolution()) else {
        return Ok(None);
    };
    let start_origin = spec.orig - spec.n_floor * 0.1;
    let Ok(ext_frame) = Frame::from_axes(start_origin, spec.rx, spec.n_floor) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(spec.hc + 0.7));
    match extrude(&region, &ext_frame, span, cx) {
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

fn collect_coplanar_floor_faces(
    body: &Brep,
    orig: Point3,
    n_floor: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, InsertError> {
    let mut set = BTreeSet::new();
    for f in body.faces() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Surface::Plane(pl) = f.surface() else {
            continue;
        };
        let pn = pl.frame().z().as_vec();
        if pn.dot(n_floor).abs() <= 1.0 - 1.0e-5 {
            continue;
        }
        if (pl.frame().origin() - orig).dot(n_floor).abs() > 1.0e-4 {
            continue;
        }
        // Confirm outward normal points in the same direction as `n_floor`.
        let uv_ok = f
            .uses()
            .next()
            .and_then(|u| {
                let eid = u.edge().id();
                let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                    return None;
                };
                f.uv_on_edge(eid, interval.mid())
            })
            .and_then(|uv| face_outward_normal(body, f.id(), uv))
            .is_some_and(|n| n.dot(n_floor) > 0.99);
        if uv_ok {
            set.insert(f.id());
        }
    }
    Ok(set)
}

fn extract_opposite_plate_outer_segments(
    body: &Brep,
    spec: &BossFootSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<scx_planar::Segment>>, InsertError> {
    // Find the planar face below `spec.orig` with outward normal `-spec.n_floor` and largest
    // bounding-box area (the intact underside of the plate).
    let mut best_face: Option<(FaceId, f64)> = None;
    for f in body.faces() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Surface::Plane(pl) = f.surface() else {
            continue;
        };
        let pn = pl.frame().z().as_vec();
        if pn.dot(spec.n_floor).abs() <= 1.0 - 1.0e-5 {
            continue;
        }
        let h = (pl.frame().origin() - spec.orig).dot(spec.n_floor);
        if h >= -1.0e-3 {
            continue;
        }
        let uv_ok = f
            .uses()
            .next()
            .and_then(|u| {
                let eid = u.edge().id();
                let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                    return None;
                };
                f.uv_on_edge(eid, interval.mid())
            })
            .and_then(|uv| face_outward_normal(body, f.id(), uv))
            .is_some_and(|n| n.dot(spec.n_floor) < -0.99);
        if !uv_ok {
            continue;
        }
        let Some(bb) = f.bounding_box() else {
            continue;
        };
        let d = bb.max() - bb.min();
        let area = d.x * d.y + d.y * d.z + d.z * d.x;
        if best_face.is_none_or(|(_, ba)| area > ba) {
            best_face = Some((f.id(), area));
        }
    }
    let Some((bot_fid, _)) = best_face else {
        return Ok(None);
    };
    let mut set = BTreeSet::new();
    set.insert(bot_fid);
    extract_coplanar_outer_segments(body, &set, spec, budget, stop)
}

#[derive(Clone)]
struct ProjectedEdge {
    p0: Point2,
    p1: Point2,
    mid: Point2,
    circle_center: Option<Point2>,
    is_boss_wall: bool,
}

fn extract_coplanar_outer_segments(
    body: &Brep,
    coplanar: &BTreeSet<FaceId>,
    spec: &BossFootSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<scx_planar::Segment>>, InsertError> {
    let ry = spec.n_floor.cross(spec.rx);
    let project2 = |p: Point3| -> Point2 {
        let v = p - spec.orig;
        Point2::new(v.dot(spec.rx), v.dot(ry))
    };

    // Collect every unique boundary edge of the coplanar face union.
    let mut seen_edges = BTreeSet::new();
    let mut edges: Vec<ProjectedEdge> = Vec::new();
    for &fid in coplanar {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Some(face) = body.face(fid) else {
            continue;
        };
        for u in face.uses() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let eid = u.edge().id();
            if !seen_edges.insert(eid) {
                continue;
            }
            let Some(pair) = body.edge_face_pair(eid) else {
                continue;
            };
            let other = if pair[0] == fid { pair[1] } else { pair[0] };
            if coplanar.contains(&other) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
                continue;
            };
            let p0_3d = curve.point(interval.min());
            let p1_3d = curve.point(interval.max());
            let pm_3d = curve.point(interval.mid());
            let p0 = project2(p0_3d);
            let p1 = project2(p1_3d);
            let mid = project2(pm_3d);
            let circle_center = match curve {
                Curve::Line(_) => None,
                Curve::Circle(circ) => Some(project2(circ.frame().origin())),
                _ => return Ok(None),
            };
            let is_boss_wall = spec.wall_faces.contains(&other);
            edges.push(ProjectedEdge {
                p0,
                p1,
                mid,
                circle_center,
                is_boss_wall,
            });
        }
    }
    if edges.is_empty() {
        return Ok(None);
    }

    // Chain undirected projected edges into closed loops.
    let mut used = vec![false; edges.len()];
    let mut loops: Vec<Vec<ProjectedEdge>> = Vec::new();
    let tol = 1.0e-4;

    for start_idx in 0..edges.len() {
        if used.get(start_idx).copied().unwrap_or(true) {
            continue;
        }
        let Some(first) = edges.get(start_idx).cloned() else {
            continue;
        };
        if let Some(slot) = used.get_mut(start_idx) {
            *slot = true;
        }
        let start_pt = first.p0;
        let mut cur_pt = first.p1;
        let mut chain = vec![first];

        // Handle single closed circular loop immediately.
        if start_pt.distance(cur_pt) <= tol {
            loops.push(chain);
            continue;
        }

        for _ in 0..edges.len() {
            if cur_pt.distance(start_pt) <= tol {
                break;
            }
            let mut next_match: Option<(usize, bool)> = None;
            for (j, e) in edges.iter().enumerate() {
                if used.get(j).copied().unwrap_or(true) {
                    continue;
                }
                if e.p0.distance(cur_pt) <= tol {
                    next_match = Some((j, false));
                    break;
                }
                if e.p1.distance(cur_pt) <= tol {
                    next_match = Some((j, true));
                    break;
                }
            }
            let Some((j, rev)) = next_match else {
                break;
            };
            if let Some(slot) = used.get_mut(j) {
                *slot = true;
            }
            let Some(mut e) = edges.get(j).cloned() else {
                break;
            };
            if rev {
                core::mem::swap(&mut e.p0, &mut e.p1);
            }
            cur_pt = e.p1;
            chain.push(e);
        }

        if cur_pt.distance(start_pt) <= tol && !chain.is_empty() {
            loops.push(chain);
        }
    }

    // Pick the outermost closed loop (largest polygon/sample area).
    let Some(best_loop) = loops.into_iter().max_by(|a, b| {
        loop_signed_area(a)
            .abs()
            .total_cmp(&loop_signed_area(b).abs())
    }) else {
        return Ok(None);
    };

    // Replace any contiguous run of boss-wall arcs on the outer loop with a straight chord
    // (recovers the un-bossed plate perimeter on overhanging bosses like `boss_over_edge`).
    let mut simplified: Vec<ProjectedEdge> = Vec::with_capacity(best_loop.len());
    let n = best_loop.len();
    // Rotate so index 0 is NOT a boss-wall edge (if any non-boss edge exists).
    let Some(start_rot) = best_loop.iter().position(|e| !e.is_boss_wall) else {
        return Ok(None);
    };
    let mut k = 0;
    while k < n {
        let Some(e) = best_loop.get((start_rot + k) % n) else {
            break;
        };
        if e.is_boss_wall {
            let chord_start = e.p0;
            let mut chord_end = e.p1;
            k += 1;
            while k < n {
                let Some(en) = best_loop.get((start_rot + k) % n) else {
                    break;
                };
                if !en.is_boss_wall {
                    break;
                }
                chord_end = en.p1;
                k += 1;
            }
            if chord_start.distance(chord_end) > 1.0e-5 {
                simplified.push(ProjectedEdge {
                    p0: chord_start,
                    p1: chord_end,
                    mid: Point2::new(
                        0.5 * (chord_start.x + chord_end.x),
                        0.5 * (chord_start.y + chord_end.y),
                    ),
                    circle_center: None,
                    is_boss_wall: false,
                });
            }
        } else {
            simplified.push(e.clone());
            k += 1;
        }
    }
    if simplified.len() < 3 {
        return Ok(None);
    }

    // Ensure CCW orientation (`area > 0`) for `scx_planar::Region`.
    if loop_signed_area(&simplified) < 0.0 {
        simplified.reverse();
        for e in &mut simplified {
            core::mem::swap(&mut e.p0, &mut e.p1);
        }
    }

    // Convert to `scx_planar::Segment`s (merging consecutive collinear line segments).
    let mut segs: Vec<scx_planar::Segment> = Vec::with_capacity(simplified.len());
    for e in simplified {
        if let Some(c) = e.circle_center {
            let v0 = e.p0 - c;
            let vm = e.mid - c;
            let cross = v0.x * vm.y - v0.y * vm.x;
            let sense = if cross >= 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            segs.push(scx_planar::Segment::Arc {
                centre: c,
                start: e.p0,
                end: e.p1,
                sense,
            });
        } else {
            segs.push(scx_planar::Segment::Line {
                start: e.p0,
                end: e.p1,
            });
        }
    }
    Ok(Some(segs))
}

fn loop_signed_area(edges: &[ProjectedEdge]) -> f64 {
    let mut area2 = 0.0;
    for e in edges {
        // Use midpoint too so curved arcs contribute accurate signed area.
        area2 += e.p0.x * e.mid.y - e.mid.x * e.p0.y;
        area2 += e.mid.x * e.p1.y - e.p1.x * e.mid.y;
    }
    0.5 * area2
}

fn build_boss_revolve_ring(
    resolution: scx_num::units::Resolution,
    spec: &BossFootSpec,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let p_floor = Point2::new(spec.rc, 0.0);
    let p_wall = Point2::new(spec.p_wall_r, spec.p_wall_h);
    let p_center = Point2::new(spec.rc, spec.hc);
    let p_foot = Point2::new(spec.r_foot, 0.0);

    // Orient 3-segment spandrel CCW (`area2 > 0`) for `Region::new`.
    let area2 = (p_wall.x - p_floor.x) * (p_foot.y - p_floor.y)
        - (p_wall.y - p_floor.y) * (p_foot.x - p_floor.x);
    if !area2.is_finite() || area2.abs() <= 1.0e-9 {
        return Ok(None);
    }
    let (arc_start, arc_end) = if area2 >= 0.0 {
        (p_floor, p_wall)
    } else {
        (p_wall, p_floor)
    };
    let v1 = arc_start - p_center;
    let v2 = arc_end - p_center;
    let arc_sense = if v1.x * v2.y - v1.y * v2.x >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };

    let segs = vec![
        scx_planar::Segment::Arc {
            centre: p_center,
            start: arc_start,
            end: arc_end,
            sense: arc_sense,
        },
        scx_planar::Segment::Line {
            start: arc_end,
            end: p_foot,
        },
        scx_planar::Segment::Line {
            start: p_foot,
            end: arc_start,
        },
    ];
    let Ok(region) = scx_planar::Region::new(segs, Vec::new(), resolution) else {
        return Ok(None);
    };
    // `scx_make::revolve` revolves `(x, y)` in the frame's XY plane about the frame's Y axis.
    let rz = spec.rx.cross(spec.n_floor);
    let Ok(rev_frame) = Frame::from_axes(spec.orig, spec.rx, rz) else {
        return Ok(None);
    };
    match scx_make::revolve(&region, &rev_frame, scx_make::Turn::Full, cx) {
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

fn min_box_height_above(bx: &scx_num::extent3d::Extent3d, orig: Point3, n_floor: Vec3) -> f64 {
    let lo = bx.min();
    let hi = bx.max();
    let mut best = f64::INFINITY;
    for &x in &[lo.x, hi.x] {
        for &y in &[lo.y, hi.y] {
            for &z in &[lo.z, hi.z] {
                let h = (Point3::new(x, y, z) - orig).dot(n_floor);
                best = best.min(h);
            }
        }
    }
    best
}

fn max_box_height_above(bx: &scx_num::extent3d::Extent3d, orig: Point3, n_floor: Vec3) -> f64 {
    let lo = bx.min();
    let hi = bx.max();
    let mut best = f64::NEG_INFINITY;
    for &x in &[lo.x, hi.x] {
        for &y in &[lo.y, hi.y] {
            for &z in &[lo.z, hi.z] {
                let h = (Point3::new(x, y, z) - orig).dot(n_floor);
                best = best.max(h);
            }
        }
    }
    best
}

fn min_radial_box_distance(bx: &scx_num::extent3d::Extent3d, orig: Point3, n_floor: Vec3) -> f64 {
    let lo = bx.min();
    let hi = bx.max();
    // Closest point on the AABB to `orig` projected perpendicular to `n_floor` (conservative lower bound).
    let cx = orig.x.clamp(lo.x, hi.x);
    let cy = orig.y.clamp(lo.y, hi.y);
    let cz = orig.z.clamp(lo.z, hi.z);
    let v = Point3::new(cx, cy, cz) - orig;
    (v - n_floor * v.dot(n_floor)).length()
}

/// Bridge straight concave edge(s) across a rectangular slot, cylindrical pocket, floor hole, or
/// bored pin on planar support faces (e.g. `step_edge_pocket` with `feature` in `{"slot",
/// "pocket", "hole", "bored pin"}`, both `round` and `chamfer`, and arbitrary wall `lean`).
///
/// Extrudes one analytic concave `Surface::Cylinder` (or `Surface::Plane` chamfer) spandrel across
/// the merged span, subtracts the exact keep-void columns standing over open slot/pocket/hole/bore
/// mouths, and unions the resulting tool solid onto `body`.
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn try_build_collinear_slot_bridge(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if asks.len() != 1 {
        return Ok(None);
    }
    let Some(ask) = asks.first() else {
        return Ok(None);
    };
    let is_chamfer = match (&ask.size, ask.section) {
        (Size::Radius(rad_len), Section::Circle) => {
            let r = rad_len.mm();
            if !r.is_finite() || r <= 1.0e-6 {
                return Ok(None);
            }
            false
        }
        (Size::Chamfer(_), Section::Chord) => true,
        _ => return Ok(None),
    };
    if ask.edges.is_empty() {
        return Ok(None);
    }

    let mut budget = cx.budget();

    // Verify all asked edges are collinear concave lines lying on the same two infinite planes
    // (allowing either plane to be parted into multiple coplanar FaceIds by a slot/pocket cut).
    let mut shared_faces: Option<[FaceId; 2]> = None;
    let mut all_support_faces: Vec<FaceId> = Vec::new();
    let mut line_origin = Point3::ORIGIN;
    let mut line_dir = Vec3::ZERO;
    let mut spans: Vec<(f64, f64, EdgeId)> = Vec::new();
    let mut dihedral = 0.0;

    for &eid in &ask.edges {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Some(ev) = body.edge(eid) else {
            return Ok(None);
        };
        let EdgeShape::Curve {
            curve: Curve::Line(ln),
            interval,
        } = ev.shape()
        else {
            return Ok(None);
        };
        let Some(pair) = body.edge_face_pair(eid) else {
            return Ok(None);
        };
        let ordered = if pair[0] <= pair[1] {
            pair
        } else {
            [pair[1], pair[0]]
        };
        let (theta, is_convex) = edge_dihedral_and_convexity(body, eid, ordered);
        if is_convex {
            return Ok(None);
        }
        let (Some(f0), Some(f1)) = (body.face(ordered[0]), body.face(ordered[1])) else {
            return Ok(None);
        };
        let (Surface::Plane(_), Surface::Plane(_)) = (f0.surface(), f1.surface()) else {
            return Ok(None);
        };
        let p0 = ln.point(interval.min());
        let p1 = ln.point(interval.max());
        let chord = p1 - p0;
        let clen = chord.length();
        if !clen.is_finite() || clen <= 1.0e-6 {
            return Ok(None);
        }
        let d_unit = Vec3::new(chord.x / clen, chord.y / clen, chord.z / clen);

        if let Some(sf) = shared_faces {
            if !planes_match_pair(body, sf, ordered) {
                return Ok(None);
            }
            if d_unit.dot(line_dir).abs() < 1.0 - 1.0e-6 {
                return Ok(None);
            }
            let p_mid = ln.point(0.5 * (interval.min() + interval.max()));
            let off = p_mid - line_origin;
            if (off - line_dir * off.dot(line_dir)).length() > 1.0e-4 {
                return Ok(None);
            }
        } else {
            shared_faces = Some(ordered);
            line_origin = p0;
            line_dir = d_unit;
            dihedral = theta;
        }
        for fid in ordered {
            if !all_support_faces.contains(&fid) {
                all_support_faces.push(fid);
            }
        }
        let s0 = (p0 - line_origin).dot(line_dir);
        let s1 = (p1 - line_origin).dot(line_dir);
        spans.push((s0.min(s1), s0.max(s1), eid));
    }

    if shared_faces.is_none() {
        return Ok(None);
    }
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));

    // Identify gaps between consecutive collinear spans.
    let mut gaps: Vec<(f64, f64)> = Vec::new();
    for win in spans.windows(2) {
        let (Some(a), Some(b)) = (win.first(), win.get(1)) else {
            continue;
        };
        if b.0 - a.1 > 1.0e-4 {
            gaps.push((a.1, b.0));
        }
    }

    let (Some(first_span), Some(last_span)) = (spans.first(), spans.last()) else {
        return Ok(None);
    };
    let s_lo = first_span.0;
    let s_hi = last_span.1;
    let first_eid = first_span.2;
    let last_eid = last_span.2;

    // Look up the actual face pair incident to `first_eid` (which may differ from `ask.edges[0]`'s
    // split coplanar face ID after `spans.sort_by`).
    let Some(first_pair) = body.edge_face_pair(first_eid) else {
        return Ok(None);
    };
    let faces = if first_pair[0] <= first_pair[1] {
        first_pair
    } else {
        [first_pair[1], first_pair[0]]
    };
    let Some(last_pair) = body.edge_face_pair(last_eid) else {
        return Ok(None);
    };
    let last_faces = if last_pair[0] <= last_pair[1] {
        last_pair
    } else {
        [last_pair[1], last_pair[0]]
    };

    // If an open single-piece edge terminates on a curved hole/pocket wall (e.g. a hole overlapping
    // the edge and splitting it into two pieces when only one piece is picked), decline so the
    // dedicated single-piece opening continuation path owns it instead of capping square.
    if gaps.is_empty()
        && (super::foreign::endpoint_meets_non_planar_face(body, first_eid, faces)
            || super::foreign::endpoint_meets_non_planar_face(body, last_eid, last_faces))
    {
        return Ok(None);
    }

    // Build support basis `(u0, u1, n0, n1)` at the first edge's midpoint.
    let Some(ev0) = body.edge(first_eid) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = ev0.shape() else {
        return Ok(None);
    };
    let t_mid = 0.5 * (interval.min() + interval.max());
    let (Some(f0), Some(f1)) = (body.face(faces[0]), body.face(faces[1])) else {
        return Ok(None);
    };
    let (Some(uv0), Some(uv1)) = (
        f0.uv_on_edge(first_eid, t_mid),
        f1.uv_on_edge(first_eid, t_mid),
    ) else {
        return Ok(None);
    };
    let (Some(n0), Some(n1), Some(t_dir)) = (
        face_outward_normal(body, faces[0], uv0),
        face_outward_normal(body, faces[1], uv1),
        curve_tangent_unit(curve, t_mid),
    ) else {
        return Ok(None);
    };
    let u0 = into_face_direction(f0, first_eid, t_mid, n0, t_dir);
    let u1 = into_face_direction(f1, first_eid, t_mid, n1, t_dir);

    let (setback0, setback1, max_reach, tool_h) = if is_chamfer {
        let Some([d0, d1]) = super::hold_line::chamfer_setbacks(&ask.size, faces, dihedral) else {
            return Ok(None);
        };
        let reach = d0.max(d1);
        (d0, d1, reach, reach * 1.5)
    } else {
        let Size::Radius(rad_len) = ask.size else {
            return Ok(None);
        };
        let r = rad_len.mm();
        let sb = super::footprint::setback_for_radius(r, dihedral);
        (sb, sb, sb.max(r), (r + sb) * 1.5)
    };

    // Detect cylindrical holes/bores strictly inside `[s_lo, s_hi]` overlapping either support band.
    let band_holes = detect_cylindrical_holes_in_band(
        body,
        &all_support_faces,
        line_origin,
        line_dir,
        s_lo,
        s_hi,
        &[(u0, n0, setback0), (u1, n1, setback1)],
        &mut budget,
        cx.stop,
    )?;

    // Require at least one gap (slot/pocket) OR at least one interior cylindrical hole/bore
    // obstructing the band (so plain single edges stay on the normal Gear-1/standard path).
    if gaps.is_empty() && band_holes.is_empty() {
        return Ok(None);
    }

    // Detect slanted planar end faces at `s_lo` (`first_eid`) and `s_hi` (`last_eid`). When an
    // end face is slanted relative to `line_dir`, extrude past the slanted plane and trim the
    // tool flush onto the exact slanted plane via `clip_tool_to_plane`.
    let endpoint_at_start = |eid: EdgeId, target_s: f64| -> Option<bool> {
        let ev = body.edge(eid)?;
        let EdgeShape::Curve {
            curve: Curve::Line(ln),
            interval: iv,
        } = ev.shape()
        else {
            return None;
        };
        let s_start = (ln.point(iv.min()) - line_origin).dot(line_dir);
        let s_end = (ln.point(iv.max()) - line_origin).dot(line_dir);
        Some((s_start - target_s).abs() <= (s_end - target_s).abs())
    };
    let Some(first_at_start) = endpoint_at_start(first_eid, s_lo) else {
        return Ok(None);
    };
    let Some(last_at_start) = endpoint_at_start(last_eid, s_hi) else {
        return Ok(None);
    };
    let start_slant = super::hold_line::slanted_end_plane(body, first_eid, faces, first_at_start);
    let end_slant = super::hold_line::slanted_end_plane(body, last_eid, last_faces, last_at_start);
    let ext_lo = start_slant.map_or(0.0, |(_, n)| {
        max_reach / n.dot(line_dir).abs().max(0.15) + 0.5
    });
    let ext_hi = end_slant.map_or(0.0, |(_, n)| {
        max_reach / n.dot(line_dir).abs().max(0.15) + 0.5
    });
    let build_lo = s_lo - ext_lo;
    let build_hi = s_hi + ext_hi;

    // Build merged flush concave tool solid (`Surface::Cylinder` for round, `Surface::Plane` for chamfer).
    let (mut tool, stations) = if is_chamfer {
        let Some(t) = extrude_concave_chamfer_span(
            body.resolution(),
            line_origin,
            line_dir,
            build_lo,
            build_hi,
            u0,
            u1,
            setback0,
            setback1,
            cx,
        )?
        else {
            return Ok(None);
        };
        let ep0 = line_origin + line_dir * s_lo;
        let ep1 = line_origin + line_dir * s_hi;
        let mk = |ep: Point3, s: f64| HoldLineStation {
            cliff_param: s,
            cliff_point: ep + u1 * setback1,
            kept_uv: uv0,
            kept_point: ep + u0 * setback0,
            kept_normal: n0,
            center: ep,
            effective_r: max_reach,
            edge_point: ep,
        };
        (t, vec![mk(ep0, s_lo), mk(ep1, s_hi)])
    } else {
        let Size::Radius(rad_len) = ask.size else {
            return Ok(None);
        };
        let r = rad_len.mm();
        let make_st = |s: f64| -> HoldLineStation {
            let ep = line_origin + line_dir * s;
            let p0 = ep + u0 * setback0;
            let p1 = ep + u1 * setback1;
            let c0 = p0 + n0 * r;
            let c1 = p1 + n1 * r;
            let center = Point3::new(
                0.5 * (c0.x + c1.x),
                0.5 * (c0.y + c1.y),
                0.5 * (c0.z + c1.z),
            );
            HoldLineStation {
                cliff_param: s,
                cliff_point: p1,
                kept_uv: uv0,
                kept_point: p0,
                kept_normal: n0,
                center,
                effective_r: r,
                edge_point: ep,
            }
        };
        let build_sts = vec![
            make_st(build_lo),
            make_st(0.5 * (build_lo + build_hi)),
            make_st(build_hi),
        ];
        let Some(t) = super::hold_line::try_extrude_straight_tool(
            body.resolution(),
            &build_sts,
            false,
            true,
            cx,
        )?
        else {
            return Ok(None);
        };
        let sts = vec![make_st(s_lo), make_st(0.5 * (s_lo + s_hi)), make_st(s_hi)];
        (t, sts)
    };

    // 1. Subtract rectangular slot or cylindrical pocket keep-void volumes for every multi-span gap.
    let asked_set: BTreeSet<EdgeId> = ask.edges.iter().copied().collect();
    let mut subtracted_cyls: Vec<(Point3, Vec3, f64)> = Vec::new();
    for &(g_lo, g_hi) in &gaps {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let mut clipped_any = false;
        // 1a. Rectangular slot mouth.
        for &(fid, u_into, n_out, sb) in
            &[(faces[0], u0, n0, setback0), (faces[1], u1, n1, setback1)]
        {
            let Some(slot_depth) = measure_rectangular_slot_depth(
                body,
                fid,
                &asked_set,
                line_origin,
                line_dir,
                u_into,
                g_lo,
                g_hi,
                sb,
                &mut budget,
                cx.stop,
            )?
            else {
                continue;
            };
            let s_len = g_hi - g_lo;
            let d_start = -0.1;
            let d_len = slot_depth + 0.1;
            let h_start = -0.1;
            let h_len = tool_h + 0.6;
            if s_len <= 1.0e-6 || d_len <= 1.0e-6 || h_len <= 1.0e-6 {
                continue;
            }
            let ax = u_into;
            let ay = n_out.cross(ax);
            let ay_len = ay.length();
            if ay_len <= 1.0e-6 {
                continue;
            }
            let ay = Vec3::new(ay.x / ay_len, ay.y / ay_len, ay.z / ay_len);
            let s_sign = ay.dot(line_dir);
            let (y_lo, y_len) = if s_sign >= 0.0 {
                (g_lo, s_len)
            } else {
                (-g_hi, s_len)
            };
            let origin = line_origin + ax * d_start + ay * y_lo + n_out * h_start;
            let Ok(frame) = Frame::from_axes(origin, ax, n_out) else {
                continue;
            };
            let void_box = match block(
                &frame,
                [
                    Length::from_mm(d_len),
                    Length::from_mm(y_len),
                    Length::from_mm(h_len),
                ],
                cx,
            ) {
                Ok(m) => m.body,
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
            let Some(clipped) = super::boolean_fast::boolean_with_facts(
                &tool,
                &void_box,
                BooleanOp::Subtract,
                &[],
                cx,
            )?
            else {
                return Ok(None);
            };
            tool = clipped.body;
            clipped_any = true;
        }

        // 1b. Cylindrical pocket crossing the gap.
        if !clipped_any {
            for &(n_out, sb) in &[(n0, setback0), (n1, setback1)] {
                if let Some((cyl_orig, cyl_r)) = detect_cylindrical_pocket_in_gap(
                    body,
                    &all_support_faces,
                    line_origin,
                    line_dir,
                    n_out,
                    g_lo,
                    g_hi,
                    sb,
                    &mut budget,
                    cx.stop,
                )? {
                    let Some(next_tool) =
                        subtract_void_cylinder(&tool, cyl_orig, n_out, cyl_r, tool_h + 0.6, cx)?
                    else {
                        return Ok(None);
                    };
                    tool = next_tool;
                    subtracted_cyls.push((cyl_orig, n_out, cyl_r));
                    clipped_any = true;
                    break;
                }
            }
        }

        if !clipped_any {
            return Ok(None);
        }
    }

    // 2. Subtract interior cylindrical hole/bore keep-void columns standing inside the blend band.
    for (cyl_orig, cyl_axis, cyl_r) in band_holes {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let already = subtracted_cyls.iter().any(|&(po, ax, pr)| {
            (pr - cyl_r).abs() <= 1.0e-4 && ax.dot(cyl_axis).abs() > 1.0 - 1.0e-5 && {
                let dv = po - cyl_orig;
                (dv - cyl_axis * dv.dot(cyl_axis)).length() <= 1.0e-4
            }
        });
        if already {
            continue;
        }
        let Some(next_tool) =
            subtract_void_cylinder(&tool, cyl_orig, cyl_axis, cyl_r, tool_h + 0.6, cx)?
        else {
            return Ok(None);
        };
        tool = next_tool;
        subtracted_cyls.push((cyl_orig, cyl_axis, cyl_r));
    }

    // 3. Clip the tool flush onto any slanted end planes detected at `s_lo` / `s_hi`.
    if let Some((plane_pt, n_away)) = start_slant {
        let Some(clipped) =
            super::hold_line::clip_tool_to_plane(&tool, plane_pt, n_away, max_reach, cx)?
        else {
            return Ok(None);
        };
        tool = clipped;
    }
    if let Some((plane_pt, n_away)) = end_slant {
        let Some(clipped) =
            super::hold_line::clip_tool_to_plane(&tool, plane_pt, n_away, max_reach, cx)?
        else {
            return Ok(None);
        };
        tool = clipped;
    }

    let owed_mark = cx.scratch.owed_mark();
    let Some(done_bool) = super::boolean_fast::boolean_with_facts(
        body,
        &tool,
        BooleanOp::Union,
        &all_support_faces,
        cx,
    )?
    else {
        return Ok(None);
    };
    let mut final_body = done_bool.body;
    let mut report = done_bool.report;

    let footprint = FootprintRange::from_ask(ask, dihedral);
    let info = SelectedEdgeInfo {
        edge: first_eid,
        ask_index: 0,
        faces,
        is_convex: false,
        dihedral_rad: dihedral,
        footprint,
    };
    let made = super::foreign::collect_rolled_made_faces(
        body,
        &final_body,
        &done_bool.changes,
        info,
        &stations,
        ask,
    );

    // Exact analytic extruded `Surface::Cylinder` / `Surface::Plane` + `scx_boolean` certifies
    // cleanly without stamping `Owed::Tier3SpatialPlan`.
    let owed_warnings = settle(&mut final_body, cx.scratch, owed_mark);
    report.warnings.extend(owed_warnings);
    canonicalize_warnings(&mut report.warnings);

    let done = Done::new(
        final_body,
        done_bool.changes,
        Report {
            warnings: report.warnings,
            skipped: Vec::new(),
            raised: report.raised,
            work: report.work.saturating_add(budget.used()),
            closed: report.closed,
        },
    );
    Ok(Some(Blended::new(done, made, Vec::new())))
}

#[allow(clippy::too_many_arguments)]
fn extrude_concave_chamfer_span(
    resolution: scx_num::units::Resolution,
    line_origin: Point3,
    line_dir: Vec3,
    s_lo: f64,
    s_hi: f64,
    u0: Vec3,
    u1: Vec3,
    d0: f64,
    d1: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    let span_len = s_hi - s_lo;
    if !span_len.is_finite() || span_len <= 1.0e-6 {
        return Ok(None);
    }
    let ux = u0;
    let uz = line_dir;
    let uy_raw = uz.cross(ux);
    let uy_len = uy_raw.length();
    if uy_len <= 1.0e-9 {
        return Ok(None);
    }
    let uy = Vec3::new(uy_raw.x / uy_len, uy_raw.y / uy_len, uy_raw.z / uy_len);
    let p_edge = Point2::new(0.0, 0.0);
    let p0 = Point2::new(d0, 0.0);
    let p1 = Point2::new((u1 * d1).dot(ux), (u1 * d1).dot(uy));
    let area2 = (p0.x - p_edge.x) * (p1.y - p_edge.y) - (p0.y - p_edge.y) * (p1.x - p_edge.x);
    if !area2.is_finite() || area2.abs() <= 1.0e-9 {
        return Ok(None);
    }
    let (v1, v2) = if area2 > 0.0 { (p0, p1) } else { (p1, p0) };
    let segs = vec![
        scx_planar::Segment::Line {
            start: p_edge,
            end: v1,
        },
        scx_planar::Segment::Line { start: v1, end: v2 },
        scx_planar::Segment::Line {
            start: v2,
            end: p_edge,
        },
    ];
    let Ok(region) = scx_planar::Region::new(segs, Vec::new(), resolution) else {
        return Ok(None);
    };
    let start_origin = line_origin + line_dir * s_lo;
    let Ok(frame) = Frame::from_axes(start_origin, ux, uz) else {
        return Ok(None);
    };
    match extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(span_len)),
        cx,
    ) {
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

fn subtract_void_cylinder(
    tool: &Brep,
    cyl_orig_on_floor: Point3,
    n_out: Vec3,
    cyl_r: f64,
    height: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, InsertError> {
    if !cyl_r.is_finite() || cyl_r <= 1.0e-5 || !height.is_finite() || height <= 1.0e-5 {
        return Ok(None);
    }
    let ref_vec = if n_out.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let ax_raw = n_out.cross(ref_vec);
    let ax_len = ax_raw.length();
    if ax_len <= 1.0e-9 {
        return Ok(None);
    }
    let ax = Vec3::new(ax_raw.x / ax_len, ax_raw.y / ax_len, ax_raw.z / ax_len);
    let base = cyl_orig_on_floor - n_out * 0.2;
    let Ok(frame) = Frame::from_axes(base, ax, n_out) else {
        return Ok(None);
    };
    let void_cyl = match cylinder(
        &frame,
        Length::from_mm(cyl_r),
        Length::from_mm(height + 0.4),
        cx,
    ) {
        Ok(m) => m.body,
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
    let Some(clipped) =
        super::boolean_fast::boolean_with_facts(tool, &void_cyl, BooleanOp::Subtract, &[], cx)?
    else {
        return Ok(None);
    };
    Ok(Some(clipped.body))
}

#[allow(clippy::too_many_arguments)]
fn detect_cylindrical_pocket_in_gap(
    body: &Brep,
    support_faces: &[FaceId],
    line_origin: Point3,
    line_dir: Vec3,
    n_out: Vec3,
    g_lo: f64,
    g_hi: f64,
    setback: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, f64)>, InsertError> {
    let g_mid = 0.5 * (g_lo + g_hi);
    for f in body.faces() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if support_faces.contains(&f.id()) {
            continue;
        }
        let Surface::Cylinder(cyl) = f.surface() else {
            continue;
        };
        let axis = cyl.frame().z().as_vec();
        if axis.dot(n_out).abs() < 1.0 - 1.0e-5 {
            continue;
        }
        // Must be an inward-facing cylindrical pocket/hole wall (outward solid normal points
        // toward the cylinder axis).
        if !cylinder_face_is_inward_hole(body, f.id(), cyl) {
            continue;
        }
        let cyl_r = cyl.radius().mm();
        let co = cyl.frame().origin();
        // Project cylinder origin onto the floor plane passing through `line_origin`.
        let on_floor = co - n_out * (co - line_origin).dot(n_out);
        let s = (on_floor - line_origin).dot(line_dir);
        if (s - g_mid).abs() > cyl_r + (g_hi - g_lo) * 0.5 + 1.0e-3 {
            continue;
        }
        // Check radial distance from cylinder axis to the line.
        let v = on_floor - (line_origin + line_dir * s);
        let dist = v.length();
        if dist < cyl_r + setback + 1.0e-3 {
            return Ok(Some((on_floor, cyl_r)));
        }
    }
    Ok(None)
}

/// Find inward-facing cylindrical holes/bores strictly inside `(s_lo, s_hi)` whose circle
/// overlaps the blend band on either planar support face.
#[allow(clippy::too_many_arguments)]
fn detect_cylindrical_holes_in_band(
    body: &Brep,
    support_faces: &[FaceId],
    line_origin: Point3,
    line_dir: Vec3,
    s_lo: f64,
    s_hi: f64,
    supports: &[(Vec3, Vec3, f64)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(Point3, Vec3, f64)>, InsertError> {
    let mut holes: Vec<(Point3, Vec3, f64)> = Vec::new();
    for f in body.faces() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if support_faces.contains(&f.id()) {
            continue;
        }
        let Surface::Cylinder(cyl) = f.surface() else {
            continue;
        };
        if !cylinder_face_is_inward_hole(body, f.id(), cyl) {
            continue;
        }
        let axis = cyl.frame().z().as_vec();
        let cyl_r = cyl.radius().mm();
        let co = cyl.frame().origin();

        for &(u_into, n_out, sb) in supports {
            if axis.dot(n_out).abs() < 1.0 - 1.0e-5 {
                continue;
            }
            let on_floor = co - n_out * (co - line_origin).dot(n_out);
            let s = (on_floor - line_origin).dot(line_dir);
            // Strictly inside the span `(s_lo, s_hi)` so open-end pockets (like `spans="one"`)
            // are not falsely treated as interior holes.
            if s <= s_lo + 1.0e-3 || s >= s_hi - 1.0e-3 {
                continue;
            }
            let d_into = (on_floor - line_origin).dot(u_into);
            if d_into + cyl_r <= 1.0e-4 || d_into - cyl_r >= sb - 1.0e-4 {
                continue;
            }
            let dup = holes.iter().any(|&(po, ax, pr)| {
                (pr - cyl_r).abs() <= 1.0e-4 && ax.dot(n_out).abs() > 1.0 - 1.0e-5 && {
                    let dv = po - on_floor;
                    (dv - n_out * dv.dot(n_out)).length() <= 1.0e-4
                }
            });
            if !dup {
                holes.push((on_floor, n_out, cyl_r));
            }
        }
    }
    Ok(holes)
}

fn cylinder_face_is_inward_hole(body: &Brep, fid: FaceId, cyl: &scx_surface::Cylinder) -> bool {
    let Some(face) = body.face(fid) else {
        return false;
    };
    let axis = cyl.frame().z().as_vec();
    let orig = cyl.frame().origin();
    for u in face.uses() {
        let eid = u.edge().id();
        let EdgeShape::Curve { interval, .. } = u.edge().shape() else {
            continue;
        };
        let Some(uv) = face.uv_on_edge(eid, interval.mid()) else {
            continue;
        };
        let Some(n_out) = face_outward_normal(body, fid, uv) else {
            continue;
        };
        let p = face.surface().point(uv);
        let radial = (p - orig) - axis * (p - orig).dot(axis);
        if radial.length() > 1.0e-6 {
            return n_out.dot(radial) < 0.0;
        }
    }
    false
}

fn same_plane_face(body: &Brep, a: FaceId, b: FaceId) -> bool {
    if a == b {
        return true;
    }
    let (Some(fa), Some(fb)) = (body.face(a), body.face(b)) else {
        return false;
    };
    let (Surface::Plane(pa), Surface::Plane(pb)) = (fa.surface(), fb.surface()) else {
        return false;
    };
    let na = pa.frame().z().as_vec();
    let nb = pb.frame().z().as_vec();
    na.dot(nb).abs() > 1.0 - 1.0e-6
        && (pb.frame().origin() - pa.frame().origin()).dot(na).abs() <= 1.0e-4
}

fn planes_match_pair(body: &Brep, a: [FaceId; 2], b: [FaceId; 2]) -> bool {
    (same_plane_face(body, a[0], b[0]) && same_plane_face(body, a[1], b[1]))
        || (same_plane_face(body, a[0], b[1]) && same_plane_face(body, a[1], b[0]))
}

/// Detect a straight slot back-edge on planar face `fid` running parallel to `line_dir` across
/// `[g_lo, g_hi]` at constant depth `d > 0` along `u_into` (returns `Some(d)` only for a clean
/// rectangular slot mouth so round pockets fall through to cylindrical pocket detection).
#[allow(clippy::too_many_arguments)]
fn measure_rectangular_slot_depth(
    body: &Brep,
    fid: FaceId,
    asked_set: &BTreeSet<EdgeId>,
    line_origin: Point3,
    line_dir: Vec3,
    u_into: Vec3,
    g_lo: f64,
    g_hi: f64,
    max_reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, InsertError> {
    let Some(face) = body.face(fid) else {
        return Ok(None);
    };
    let mut back_depth: Option<f64> = None;
    let mut found_curved_in_gap = false;

    for lp in face.loops() {
        for edge_use in lp.uses() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let eid = edge_use.edge().id();
            if asked_set.contains(&eid) {
                continue;
            }
            let EdgeShape::Curve { curve, interval } = edge_use.edge().shape() else {
                continue;
            };
            let p0 = curve.point(interval.min());
            let p1 = curve.point(interval.max());
            let s0 = (p0 - line_origin).dot(line_dir);
            let s1 = (p1 - line_origin).dot(line_dir);
            let s_min = s0.min(s1);
            let s_max = s0.max(s1);
            if s_max < g_lo - 1.0e-3 || s_min > g_hi + 1.0e-3 {
                continue;
            }
            if !matches!(curve, Curve::Line(_)) {
                found_curved_in_gap = true;
                continue;
            }
            let d0 = (p0 - line_origin).dot(u_into);
            let d1 = (p1 - line_origin).dot(u_into);
            // Look for the slot back edge parallel to `line_dir` spanning `[g_lo, g_hi]`.
            if (d0 - d1).abs() <= 1.0e-4
                && d0 > 1.0e-4
                && d0 < max_reach * 4.0
                && (s_min - g_lo).abs() <= 1.0e-3
                && (s_max - g_hi).abs() <= 1.0e-3
            {
                if let Some(prev) = back_depth {
                    if (d0 - prev).abs() > 1.0e-4 {
                        return Ok(None);
                    }
                } else {
                    back_depth = Some(d0);
                }
            }
        }
    }

    if found_curved_in_gap {
        return Ok(None);
    }
    Ok(back_depth)
}
