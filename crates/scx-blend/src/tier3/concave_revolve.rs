// Written for solidcorex. Apache-2.0.
//! Analytic concave boss-foot revolved torus handler and collinear concave slot-bridging
//! handler for the Tier-3 spatial blend planner.
//!
//! 1. **Axisymmetric concave boss feet** (`try_build_concave_boss_revolve`):
//!    Handles closed circular concave edges where a coaxial `Cylinder` or `Cone` boss meets
//!    a planar floor (even when the floor is partitioned by coplanar sketch split-lines, as in
//!    `foot_over_split_lines` or `two_bosses_on_plate`). Revolves the exact 2D concave
//!    rolling-ball spandrel `360°` via `scx_make::revolve` into an exact analytic `Surface::Torus`
//!    ring solid and unions it onto `body` via [`super::boolean_fast::boolean_with_facts`].
//! 2. **Collinear concave slot/opening bridges** (`try_build_collinear_slot_bridge`):
//!    Handles collinear straight concave edges sharing the same pair of planar support faces
//!    across a rectangular slot/opening (as in `step_edge_pocket`). Extrudes a single analytic
//!    concave `Surface::Cylinder` spandrel across the full merged span, clips out the open
//!    slot-mouth column, and unions it onto `body`.

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, EdgeId, EdgeShape, FaceId,
    op::{Cx, Done, Report, settle},
};
use scx_curve::Curve;
use scx_make::block;
use scx_num::{
    budget::Exhausted,
    cert::Owed,
    frame::{Frame, Sense},
    units::Length,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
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

/// Build concave axisymmetric boss-foot fillets (circular edge between a planar floor and a
/// coaxial cylinder or cone boss) via exact analytic `scx_make::revolve` (`Surface::Torus`)
/// and `BooleanOp::Union`.
///
/// Only activates when every asked edge is a closed circular concave constant-radius round on
/// a planar floor whose fillet footprint stays inside the floor's outer boundary and clear of
/// non-coplanar foreign obstacles (so colliding/overhanging boss cases fall through cleanly).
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

    // Validate that every asked edge is a concave constant-radius circular arc/circle on a
    // planar floor + coaxial cylinder/cone boss, and group coaxial arcs summing to 2π into one
    // full axisymmetric boss foot (handles split-circle boss feet like `foot_over_split_lines`).
    let mut specs: Vec<BossFootSpec> = Vec::new();
    let mut group_spans: Vec<f64> = Vec::new();
    let mut seen = BTreeSet::new();
    for (ask_idx, ask) in asks.iter().enumerate() {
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
    // Every coaxial boss-foot group must close a full 360° circle (`2π`).
    for &span in &group_spans {
        if (span - core::f64::consts::TAU).abs() > 1.0e-3 {
            return Ok(None);
        }
    }
    // Verify each complete boss ring stays clear of non-coplanar obstacles other than its own wall faces.
    for spec in &specs {
        if !verify_ring_clearance(body, spec) {
            return Ok(None);
        }
    }

    // Ensure multiple boss fillets do not collide with each other.
    for i in 0..specs.len() {
        let Some(a) = specs.get(i) else {
            continue;
        };
        for j in (i + 1)..specs.len() {
            let Some(b) = specs.get(j) else {
                continue;
            };
            // Measure horizontal center distance perpendicular to `a.n_floor`.
            let d = b.orig - a.orig;
            let dh = d.dot(a.n_floor);
            let horiz = (d - a.n_floor * dh).length();
            if horiz <= a.rc + b.rc + 1.0e-3 {
                return Ok(None);
            }
        }
    }

    let owed_mark = cx.scratch.owed_mark();
    let mut current_body = body.clone();
    let mut composed_changes: Option<scx_brep::Changes> = None;
    let mut composed_report = Report::empty(0);
    let mut built_info: Vec<(SelectedEdgeInfo, HoldLineStation)> = Vec::new();

    for spec in &specs {
        let Some(ring) = build_boss_revolve_ring(body.resolution(), spec, cx)? else {
            return Ok(None);
        };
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
        composed_changes = Some(match composed_changes {
            None => done_bool.changes,
            Some(prev) => prev.then(done_bool.changes, &done_bool.body, |o| o),
        });
        composed_report = composed_report.then(done_bool.report);
        current_body = done_bool.body;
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

    cx.scratch.owe(Owed::Tier3SpatialPlan, None);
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
    sample_station: HoldLineStation,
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

    // Verify the outer fillet ring stays strictly inside the body's lateral footprint and clear
    // of any non-coplanar obstacles within the fillet's 3D bounding box.
    let bmin = body_box.min();
    let bmax = body_box.max();
    let ry = n_floor.cross(rx);
    // Check that the 4 cardinal points of the outer ring `rc` stay strictly inside `body_box`.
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
            return None;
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
            sample_station,
        },
        arc_span,
    ))
}

/// Verify that the complete revolved boss-foot ring stays clear of non-coplanar obstacles
/// (allowing all split wall faces belonging to the boss and all coplanar floor split faces).
fn verify_ring_clearance(body: &Brep, spec: &BossFootSpec) -> bool {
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
        return false;
    };
    for f in body.faces_meeting(ring_ext) {
        let fid = f.id();
        if spec.wall_faces.contains(&fid) || spec.floor_faces.contains(&fid) {
            continue;
        }
        // Coplanar split-line faces on the exact floor plane are allowed (and swallowed cleanly!).
        if let Surface::Plane(pl) = f.surface() {
            let pn = pl.frame().z().as_vec();
            if pn.dot(spec.n_floor).abs() > 1.0 - 1.0e-6
                && (pl.frame().origin() - spec.orig).dot(spec.n_floor).abs() <= 1.0e-4
            {
                continue;
            }
        }
        if let Some(fb) = f.bounding_box() {
            let fh_max = max_box_height_above(&fb, spec.orig, spec.n_floor);
            let d_rad = min_radial_box_distance(&fb, spec.orig, spec.n_floor);
            if fh_max > 1.0e-4 {
                if d_rad < spec.rc + 1.0e-3 {
                    return false;
                }
            } else if d_rad < spec.rc + 1.0e-3 && fh_max > -1.0e-3 {
                return false;
            }
        }
    }
    true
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

/// Bridge collinear straight concave edges separated by a rectangular slot/opening on the same
/// pair of planar support faces (e.g. `step_edge_pocket` with `feature = "slot"`).
///
/// Extrudes a single analytic concave `Surface::Cylinder` spandrel across the full merged span,
/// subtracts the vertical keep-void column standing over the open slot mouth, and unions the
/// resulting tool solid onto `body`.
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
    let Size::Radius(rad_len) = ask.size else {
        return Ok(None);
    };
    if !matches!(ask.section, Section::Circle) || ask.edges.len() < 2 {
        return Ok(None);
    }
    let r = rad_len.mm();
    if !r.is_finite() || r <= 1.0e-6 {
        return Ok(None);
    }

    // Verify all asked edges are collinear concave lines lying on the same two infinite planes
    // (allowing either plane to be parted into multiple coplanar FaceIds by the slot cut).
    let mut shared_faces: Option<[FaceId; 2]> = None;
    let mut all_support_faces: Vec<FaceId> = Vec::new();
    let mut line_origin = Point3::ORIGIN;
    let mut line_dir = Vec3::ZERO;
    let mut spans: Vec<(f64, f64, EdgeId)> = Vec::new();
    let mut dihedral = 0.0;

    for &eid in &ask.edges {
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

    let Some(faces) = shared_faces else {
        return Ok(None);
    };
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
    if gaps.is_empty() {
        return Ok(None);
    }

    let (Some(first_span), Some(last_span)) = (spans.first(), spans.last()) else {
        return Ok(None);
    };
    let s_lo = first_span.0;
    let s_hi = last_span.1;
    let first_eid = first_span.2;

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
    let setback = super::footprint::setback_for_radius(r, dihedral);

    // Build merged flush concave rolling-ball stations along `[s_lo, s_hi]`.
    let make_st = |s: f64| -> HoldLineStation {
        let ep = line_origin + line_dir * s;
        let p0 = ep + u0 * setback;
        let p1 = ep + u1 * setback;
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
    let stations = vec![make_st(s_lo), make_st(0.5 * (s_lo + s_hi)), make_st(s_hi)];
    let Some(mut tool) =
        super::hold_line::try_extrude_straight_tool(body.resolution(), &stations, false, true, cx)?
    else {
        return Ok(None);
    };

    // For each gap `[g_lo, g_hi]`, measure the rectangular slot depth into `f0` and/or `f1`
    // from the non-selected boundary edges of `f0` / `f1` spanning `(g_lo, g_hi)` and subtract
    // the open-mouth keep-void column from `tool`.
    let asked_set: BTreeSet<EdgeId> = ask.edges.iter().copied().collect();
    for &(g_lo, g_hi) in &gaps {
        let mut clipped_any = false;
        for &(fid, u_into, n_out) in &[(faces[0], u0, n0), (faces[1], u1, n1)] {
            let Some(slot_depth) = measure_rectangular_slot_depth(
                body,
                fid,
                &asked_set,
                line_origin,
                line_dir,
                u_into,
                g_lo,
                g_hi,
                setback,
            ) else {
                continue;
            };
            // Build keep-void box covering `[g_lo, g_hi]` along `line_dir`, `[0, slot_depth]`
            // along `u_into`, and `[-0.1, r + 0.5]` along `n_out`.
            let eps_side = 0.0;
            let s_start = g_lo - eps_side;
            let s_len = (g_hi - g_lo) + 2.0 * eps_side;
            let d_start = -0.1;
            let d_len = slot_depth + 0.1;
            let h_start = -0.1;
            let h_len = r + 0.6;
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
                (s_start, s_len)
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
        if !clipped_any {
            return Ok(None);
        }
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

    cx.scratch.owe(Owed::Tier3SpatialPlan, None);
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
            work: report.work,
            closed: report.closed,
        },
    );
    Ok(Some(Blended::new(done, made, Vec::new())))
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
/// rectangular slot mouth so round pockets fall through safely).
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
) -> Option<f64> {
    let face = body.face(fid)?;
    let mut back_depth: Option<f64> = None;
    let mut found_curved_in_gap = false;

    for lp in face.loops() {
        for edge_use in lp.uses() {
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
                        return None;
                    }
                } else {
                    back_depth = Some(d0);
                }
            }
        }
    }

    if found_curved_in_gap {
        return None;
    }
    back_depth
}
