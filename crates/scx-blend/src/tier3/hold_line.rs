// Written for solidcorex. Apache-2.0.
//! Mode B sharp cliff-edge hold-line (`Edge-Face`) procedural blend builder (Milestone 2, `D4`).
//!
//! # Pre-Merge Architectural Note (Q5: Option A -> Option B)
//!
//! In this prototype, procedural curved/NURBS Mode B hold-line blends are represented using
//! [`MadeBlend::OnEdge`] ([`EdgeRoll`] with `round: None`) backed by a `Surface::Nurbs` face
//! on the `Brep` (Option A), avoiding cross-crate schema churn across `scx-surface` and
//! `scx-record` during Tier-3 validation.
//!
//! **STRONG PRE-MERGE REQUIREMENT:** Before merging Tier-3 to `main` for production use,
//! promote procedural Edge-Face hold-line blends into [`scx_surface::Definition::Blend`] /
//! [`scx_surface::blend::Blend`] (Option B) so `scx-record`, `scx-local` (fillet removal),
//! `scx-offset` (reblending), and `scx-step` hold first-class procedural Edge-Face semantics
//! and exact on-demand station/jet evaluation.

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::{
    Brep, EdgeShape, Entity,
    op::{Cx, Done, Mm, Report, Warning, WarningKind, settle},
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
    vector2d::Vec2,
    vector3d::{Point3, Vec3},
};
use scx_surface::blend::{Side, Support};

use crate::{BlendAsk, Blended, EdgeRoll, InsertError, MadeBlend, MadeFace};

use super::{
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
    if event.stations.len() < 2 {
        return Ok(None);
    }
    let Some(ask) = asks.get(event.ask_index) else {
        return Ok(None);
    };

    let owed_mark = cx.scratch.owed_mark();

    // Extend the start and end stations slightly past the open edge ends so the lofted tool
    // solid cleanly clears the end-cap planes without coplanar grazing.
    let ext_stations = extend_end_stations(&event.stations);
    let mut sections: Vec<Vec<PatchSide>> = Vec::with_capacity(ext_stations.len());

    for st in &ext_stations {
        let Some(section_loop) = build_station_wedge_loop(st, event.is_convex) else {
            return Ok(None);
        };
        sections.push(section_loop);
    }

    // Use degree 1 (ruled) when all stations are collinear/straight, else cubic degree 3.
    let degree = if stations_are_straight(&ext_stations) {
        1
    } else {
        3.min(sections.len().saturating_sub(1)).max(1)
    };

    let tool = match loft_capped(&sections, degree, cx) {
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

    let bool_op = if event.is_convex {
        BooleanOp::Subtract
    } else {
        BooleanOp::Union
    };

    let mut done_bool = match boolean(body, &tool, bool_op, cx) {
        Ok(done) => done,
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

    // Identify the newly created hold-line blend face(s) from the Boolean result.
    let made = collect_edge_roll_made_faces(body, &done_bool.body, &done_bool.changes, event, ask);

    // Stamp Owed::Tier3SpatialPlan (Q6) on the result body (using `None` because the input
    // blend edge was replaced by the hold-line face) and attach structured Mode B warnings.
    cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    done_bool.report.warnings.push(Warning {
        entity: Entity::Edge(event.blend_edge),
        kind: WarningKind::ClampedAtCliffEdge {
            cliff_edge: event.cliff_edge,
            requested_r: Mm::new(event.requested_r),
            min_effective_r: Mm::new(event.min_effective_r),
        },
    });

    // Check D190 (< eps_res) face collapse on `cliff_face`.
    let cliff_survived = done_bool
        .changes
        .faces
        .kept(event.cliff_face)
        .into_iter()
        .any(|fid| done_bool.body.face(fid).is_some());
    if event.cliff_face_collapsed && !cliff_survived {
        let surviving_edge = done_bool
            .changes
            .edges
            .kept(event.cliff_edge)
            .into_iter()
            .find(|&eid| done_bool.body.edge(eid).is_some())
            .unwrap_or(event.cliff_edge);
        done_bool.report.warnings.push(Warning {
            entity: Entity::Face(event.cliff_face),
            kind: WarningKind::FaceCollapsedToBoundary {
                surviving_boundary_edge: surviving_edge,
            },
        });
    }

    let owed_warnings = settle(&mut done_bool.body, cx.scratch, owed_mark);
    done_bool.report.warnings.extend(owed_warnings);
    canonicalize_warnings(&mut done_bool.report.warnings);

    let report = Report {
        warnings: done_bool.report.warnings,
        skipped: Vec::new(),
        raised: done_bool.report.raised,
        work: done_bool.report.work,
        closed: done_bool.report.closed,
    };
    let done = Done::new(done_bool.body, done_bool.changes, report);
    Ok(Some(Blended::new(done, made, Vec::new())))
}

/// Build the 3-curve closed cross-section loop for one hold-line rolling-ball station:
/// 1. Circular arc from `kept_point` to `cliff_point` centered at `center` (radius `effective_r`)
/// 2. Straight closing edge from `cliff_point` to `corner_out` (pushed past the original corner)
/// 3. Straight closing edge from `corner_out` back to `kept_point`
fn build_station_wedge_loop(st: &HoldLineStation, is_convex: bool) -> Option<Vec<PatchSide>> {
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

/// Extrapolate start and end stations slightly past the edge ends to avoid coplanar end caps.
fn extend_end_stations(stations: &[HoldLineStation]) -> Vec<HoldLineStation> {
    let n = stations.len();
    if n < 2 {
        return stations.to_vec();
    }
    let mut out = Vec::with_capacity(n);
    for (i, &st) in stations.iter().enumerate() {
        if i == 0 {
            if let Some(&next) = stations.get(1) {
                out.push(extrapolate_station(&st, &next, 0.08));
            } else {
                out.push(st);
            }
        } else if i + 1 == n {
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
    let edge_roll = EdgeRoll {
        support,
        rim: event.cliff_edge,
        rim_curve: rim_curve.clone(),
        spine: spine_curve,
        size: scx_surface::blend::Size::Constant(Length::from_mm(event.requested_r)),
        section: ask.section,
        round: None,
    };

    // Every newly created face from operand 1 (the tool) whose surface is closest to the
    // solved arc midpoints is recorded as `MadeBlend::OnEdge(edge_roll)`.
    let mut out = Vec::new();
    for &(fid, _) in &changes.faces.created {
        if result.face(fid).is_none() {
            continue;
        }
        // Filter out any cap faces by checking proximity to the middle station's arc point.
        if let Some(f) = result.face(fid)
            && is_blend_strip_face(f, &event.stations)
        {
            out.push(MadeFace {
                face: fid,
                edge: event.blend_edge,
                chain: 0,
                ask: event.ask_index,
                blend: MadeBlend::OnEdge(edge_roll.clone()),
            });
        }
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
