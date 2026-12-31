// Written for solidcorex. Apache-2.0.
//! Smooth ($G^1$) micro-sliver absorption (`D4`), non-coplanar curved smooth-sliver rolling
//! (Wave 2), and D190 (`< Document::resolution()`) zero-width face collapse handling (`D5`).

use std::collections::BTreeSet;

use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, EdgeId, EdgeShape, Entity, FaceId,
    op::{Cx, Done, Report, Warning, WarningKind, settle},
};
use scx_num::{
    cert::Owed,
    vector3d::{Point3, Vec3},
};

use crate::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};

use super::{
    footprint::FootprintRange,
    gear1::{
        SelectedEdgeInfo, curve_tangent_unit, edge_dihedral_and_convexity, face_outward_normal,
        into_face_direction, project_point_onto_surface_fast,
    },
    refine::{CollapsedFaceEvent, HoldLineStation, SmoothSliverEvent},
};

/// Absorb confirmed smooth ($G^1$) micro-sliver chains before blending (`D4`, Option A1),
/// with Wave-2 rolling-ball tool fallback for curved non-coplanar smooth continuations where
/// `scx_local::delete_picks_alone` cannot heal the gap directly.
///
/// # Errors
///
/// Propagates [`InsertError::Exhausted`] and [`InsertError::Stopped`].
pub fn absorb_smooth_slivers(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    slivers: &[SmoothSliverEvent],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if slivers.is_empty() {
        return Ok(None);
    }

    let mut to_delete: Vec<FaceId> = Vec::new();
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    for ev in slivers {
        for &fid in &ev.consumed_slivers {
            if seen.insert(fid) {
                to_delete.push(fid);
            }
        }
    }
    if to_delete.is_empty() {
        return Ok(None);
    }

    let owed_mark = cx.scratch.owed_mark();
    let Ok(deleted) = scx_local::delete_picks_alone(body, &to_delete, cx) else {
        // Non-coplanar or curved G1 sliver chain (e.g. plane -> tangent cylinder sliver -> angled
        // plane): roll the ball directly across the sliver chain onto each event's `target_face`.
        return roll_across_noncoplanar_slivers(body, asks, slivers, &to_delete, cx);
    };

    // Remap every BlendAsk edge from `body` to `deleted.body` via Changes::edges.
    let mut remapped_asks: Vec<BlendAsk> = Vec::with_capacity(asks.len());
    for ask in asks {
        let mut new_edges: Vec<EdgeId> = Vec::new();
        for &e in &ask.edges {
            let mapped: Vec<EdgeId> = deleted
                .changes
                .edges
                .kept(e)
                .into_iter()
                .filter(|&id| deleted.body.edge(id).is_some())
                .collect();
            if mapped.is_empty() {
                if let Some(ev) = slivers.iter().find(|s| s.blend_edge == e)
                    && let Some(orig_pair) = body.edge_face_pair(e)
                {
                    let other_orig = if ev.consumed_slivers.contains(&orig_pair[0]) {
                        orig_pair[1]
                    } else {
                        orig_pair[0]
                    };
                    let other_new = deleted.changes.faces.kept(other_orig);
                    let target_new = deleted.changes.faces.kept(ev.target_face);
                    for edge_view in deleted.body.edges() {
                        let eid = edge_view.id();
                        if let Some([fa, fb]) = deleted.body.edge_face_pair(eid)
                            && ((other_new.contains(&fa) && target_new.contains(&fb))
                                || (other_new.contains(&fb) && target_new.contains(&fa)))
                        {
                            new_edges.push(eid);
                        }
                    }
                }
            } else {
                new_edges.extend(mapped);
            }
        }
        new_edges.sort_unstable();
        new_edges.dedup();
        if new_edges.is_empty() {
            return roll_across_noncoplanar_slivers(body, asks, slivers, &to_delete, cx);
        }
        remapped_asks.push(BlendAsk {
            edges: new_edges,
            size: ask.size.clone(),
            section: ask.section,
        });
    }

    let mut blended = match blend_with(&deleted.body, &remapped_asks, opts, cx) {
        Ok(b) => b,
        Err(InsertError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
        Err(InsertError::Stopped) => return Err(InsertError::Stopped),
        Err(_) => {
            return roll_across_noncoplanar_slivers(body, asks, slivers, &to_delete, cx);
        }
    };

    // Compose lineage & reports cleanly from `body -> deleted.body -> blended.done.body`.
    blended.done.changes = deleted
        .changes
        .then(blended.done.changes, &blended.done.body, |o| o);
    blended.done.report.work = blended.done.report.work.saturating_add(deleted.report.work);

    cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    for &fid in &to_delete {
        blended.done.report.warnings.push(Warning {
            entity: Entity::Face(fid),
            kind: WarningKind::SmoothSliverConsumed,
        });
    }
    let owed_warnings = settle(&mut blended.done.body, cx.scratch, owed_mark);
    blended.done.report.warnings.extend(owed_warnings);
    canonicalize_warnings(&mut blended.done.report.warnings);

    Ok(Some(blended))
}

/// Roll a constant/variable-radius ball directly across non-coplanar curved smooth ($G^1$)
/// sliver chains onto `ev.target_face`, building the swept tool solid and applying it via
/// [`super::boolean_fast::boolean_with_facts`] without requiring `scx_local::delete_picks_alone`.
fn roll_across_noncoplanar_slivers(
    body: &Brep,
    asks: &[BlendAsk],
    slivers: &[SmoothSliverEvent],
    to_delete: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    // Only handle requests where every asked edge has a SmoothSliverEvent (disjoint partial mixes
    // fall back safely).
    let mut asked_edges: BTreeSet<EdgeId> = BTreeSet::new();
    for ask in asks {
        for &e in &ask.edges {
            asked_edges.insert(e);
        }
    }
    let covered: BTreeSet<EdgeId> = slivers.iter().map(|s| s.blend_edge).collect();
    if asked_edges.is_empty() || asked_edges != covered {
        return Ok(None);
    }

    let owed_mark = cx.scratch.owed_mark();
    let mut current_body = body.clone();
    let mut composed_changes: Option<scx_brep::Changes> = None;
    let mut composed_report = Report::empty(0);
    let mut built_edges: Vec<(SelectedEdgeInfo, Vec<HoldLineStation>, usize)> = Vec::new();
    let mut all_analytic = true;

    for ev in slivers {
        let Some((ask_idx, ask)) = asks
            .iter()
            .enumerate()
            .find(|(_, a)| a.edges.contains(&ev.blend_edge))
        else {
            return Ok(None);
        };
        let Size::Radius(rad_len) = ask.size else {
            return Ok(None);
        };
        let r = rad_len.mm();
        if !r.is_finite() || r <= 1.0e-6 {
            return Ok(None);
        }
        let Some(pair) = body.edge_face_pair(ev.blend_edge) else {
            return Ok(None);
        };
        let faces = if pair[0] <= pair[1] {
            pair
        } else {
            [pair[1], pair[0]]
        };
        let (dihedral, is_convex) = edge_dihedral_and_convexity(body, ev.blend_edge, faces);
        let kept_face = if ev.consumed_slivers.contains(&faces[0]) {
            faces[1]
        } else {
            faces[0]
        };
        let target_face = ev.target_face;
        // Guard against rolling convexly inside a tighter concave rim cylinder/torus (fold!).
        if is_convex && let Some(tf) = body.face(target_face) {
            let fold_r = match tf.surface() {
                scx_surface::Surface::Cylinder(c) => Some(c.radius().mm()),
                scx_surface::Surface::Torus(tor) => Some(tor.minor().mm()),
                _ => None,
            };
            if let Some(rr) = fold_r
                && rr <= r + 1.0e-6
                && let Some(uv) = tf.uv_box().map(|b| {
                    scx_num::vector2d::Point2::new(
                        0.5 * (b.min().x + b.max().x),
                        0.5 * (b.min().y + b.max().y),
                    )
                })
                && let Some(n_out) = face_outward_normal(body, target_face, uv)
            {
                let p = tf.surface().point(uv);
                let is_concave_wall = match tf.surface() {
                    scx_surface::Surface::Cylinder(c) => {
                        let ax = c.frame().z().as_vec();
                        let v = p - c.frame().origin();
                        let rad = v - ax * v.dot(ax);
                        n_out.dot(rad) < 0.0
                    }
                    scx_surface::Surface::Torus(tor) => {
                        let ax = tor.frame().z().as_vec();
                        let v = p - tor.frame().origin();
                        let rad = v - ax * v.dot(ax);
                        let rl = rad.length();
                        if rl > 1.0e-9 {
                            let c_tube = tor.frame().origin()
                                + Vec3::new(rad.x / rl, rad.y / rl, rad.z / rl) * tor.major().mm();
                            n_out.dot(p - c_tube) < 0.0
                        } else {
                            false
                        }
                    }
                    _ => false,
                };
                if is_concave_wall {
                    return Ok(None);
                }
            }
        }
        let stations = solve_noncoplanar_rolling_stations(
            body,
            ev.blend_edge,
            kept_face,
            target_face,
            r,
            is_convex,
        );
        if stations.len() < 2 {
            return Ok(None);
        }
        let Some((tool, analytic)) =
            super::hold_line::loft_station_arc(body.resolution(), &stations, is_convex, true, cx)?
        else {
            return Ok(None);
        };
        all_analytic &= analytic;

        let op = if is_convex {
            BooleanOp::Subtract
        } else {
            BooleanOp::Union
        };
        let mut hints = Vec::new();
        if let Some(ch) = &composed_changes {
            hints.extend(ch.faces.kept(kept_face));
            hints.extend(ch.faces.kept(target_face));
        } else {
            hints.push(kept_face);
            hints.push(target_face);
        }
        let Some(done_bool) =
            super::boolean_fast::boolean_with_facts(&current_body, &tool, op, &hints, cx)?
        else {
            return Ok(None);
        };
        composed_changes = Some(match composed_changes {
            None => done_bool.changes,
            Some(prev) => prev.then(done_bool.changes, &done_bool.body, |o| o),
        });
        composed_report = composed_report.then(done_bool.report);
        current_body = done_bool.body;

        let info = SelectedEdgeInfo {
            edge: ev.blend_edge,
            ask_index: ask_idx,
            faces,
            is_convex,
            dihedral_rad: dihedral,
            footprint: FootprintRange::from_ask(ask, dihedral),
        };
        built_edges.push((info, stations, ask_idx));
    }

    let Some(final_changes) = composed_changes else {
        return Ok(None);
    };

    let mut made = Vec::new();
    for (info, stations, ask_idx) in &built_edges {
        if let Some(ask) = asks.get(*ask_idx) {
            made.extend(super::foreign::collect_rolled_made_faces(
                body,
                &current_body,
                &final_changes,
                *info,
                stations,
                ask,
            ));
        }
    }

    if !all_analytic {
        cx.scratch.owe(Owed::Tier3SpatialPlan, None);
    }
    for &fid in to_delete {
        composed_report.warnings.push(Warning {
            entity: Entity::Face(fid),
            kind: WarningKind::SmoothSliverConsumed,
        });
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

/// Solve rolling-ball tangency stations jumping across consumed smooth sliver(s) from
/// `kept_face` directly onto `target_face` via damped iterative offset projection.
fn solve_noncoplanar_rolling_stations(
    body: &Brep,
    edge: EdgeId,
    kept_face: FaceId,
    target_face: FaceId,
    r: f64,
    is_convex: bool,
) -> Vec<HoldLineStation> {
    let (Some(ev), Some(fk), Some(ft)) = (
        body.edge(edge),
        body.face(kept_face),
        body.face(target_face),
    ) else {
        return Vec::new();
    };
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return Vec::new();
    };
    let Some(ft_seed_uv) = ft.uses().next().and_then(|u| {
        let EdgeShape::Curve {
            interval: u_ivl, ..
        } = u.edge().shape()
        else {
            return None;
        };
        ft.uv_on_edge(u.edge().id(), u_ivl.mid())
    }) else {
        return Vec::new();
    };

    let sign = if is_convex { -1.0 } else { 1.0 };
    let n_samples = 9_usize;
    let lo = interval.min();
    let span = interval.max() - lo;
    let mut stations = Vec::with_capacity(n_samples);

    for i in 0..n_samples {
        let frac = f64::from(u32::try_from(i).unwrap_or(0))
            / f64::from(u32::try_from(n_samples - 1).unwrap_or(1));
        let t = lo + frac * span;
        let ep = curve.point(t);
        let Some(uv_k0) = fk.uv_on_edge(edge, t) else {
            continue;
        };
        let Some(nk0) = face_outward_normal(body, kept_face, uv_k0) else {
            continue;
        };
        let Some(t_dir) = curve_tangent_unit(curve, t) else {
            continue;
        };
        let u_into_k = into_face_direction(fk, edge, t, nk0, t_dir);

        // Initialize candidate ball center at offset `r` from `ep + u_into_k * r` inside `kept_face`.
        let mut pk = ep + u_into_k * r;
        let mut uv_k = project_point_onto_surface_fast(fk.surface(), pk, uv_k0).unwrap_or(uv_k0);
        let mut uv_t =
            project_point_onto_surface_fast(ft.surface(), ep, ft_seed_uv).unwrap_or(ft_seed_uv);
        let mut center = pk + nk0 * (sign * r);

        // Fixed-point / alternating tangent projection onto `kept_face` and `target_face` inside
        // the normal section plane perpendicular to `t_dir`.
        let mut converged = false;
        for _ in 0..24 {
            let Some(nk) = face_outward_normal(body, kept_face, uv_k) else {
                break;
            };
            let Some(nt) = face_outward_normal(body, target_face, uv_t) else {
                break;
            };
            pk = fk.surface().point(uv_k);
            let pt = ft.surface().point(uv_t);
            // Solve for center `c` lying on both tangent offset planes:
            //   (c - pk) · nk = sign * r
            //   (c - pt) · nt = sign * r
            //   (c - ep) · t_dir = 0
            let rhs_k = pk.to_vec().dot(nk) + sign * r;
            let rhs_t = pt.to_vec().dot(nt) + sign * r;
            let rhs_s = ep.to_vec().dot(t_dir);
            let Some(c_new) = solve_3x3_planes(nk, rhs_k, nt, rhs_t, t_dir, rhs_s) else {
                break;
            };
            let step = c_new.distance(center);
            center = c_new;
            let Some(next_uv_k) = project_point_onto_surface_fast(fk.surface(), center, uv_k)
            else {
                break;
            };
            let Some(next_uv_t) = project_point_onto_surface_fast(ft.surface(), center, uv_t)
            else {
                break;
            };
            uv_k = next_uv_k;
            uv_t = next_uv_t;
            if step <= 1.0e-7 {
                converged = true;
                break;
            }
        }
        if !converged {
            continue;
        }
        let pk_final = fk.surface().point(uv_k);
        let pt_final = ft.surface().point(uv_t);
        let Some(nk_final) = face_outward_normal(body, kept_face, uv_k) else {
            continue;
        };
        if (center.distance(pk_final) - r).abs() > 1.0e-3
            || (center.distance(pt_final) - r).abs() > 1.0e-3
        {
            continue;
        }
        stations.push(HoldLineStation {
            cliff_param: t,
            cliff_point: pt_final,
            kept_uv: uv_k,
            kept_point: pk_final,
            kept_normal: nk_final,
            center,
            effective_r: r,
            edge_point: ep,
        });
    }

    stations
}

fn solve_3x3_planes(n0: Vec3, d0: f64, n1: Vec3, d1: f64, n2: Vec3, d2: f64) -> Option<Point3> {
    let c12 = n1.cross(n2);
    let det = n0.dot(c12);
    if !det.is_finite() || det.abs() <= 1.0e-12 {
        return None;
    }
    let c20 = n2.cross(n0);
    let c01 = n0.cross(n1);
    let p = (c12 * d0 + c20 * d1 + c01 * d2) * (1.0 / det);
    (p.x.is_finite() && p.y.is_finite() && p.z.is_finite()).then_some(Point3::new(p.x, p.y, p.z))
}

/// Inspect a completed [`Blended`] result against confirmed `< Document::resolution()` (D190)
/// [`CollapsedFaceEvent`]s and emit [`WarningKind::FaceCollapsedToBoundary`] for every
/// collapsed face that was deleted cleanly into its surviving outer boundary edge (`D5`).
pub fn annotate_collapsed_faces(blended: &mut Blended, collapsed: &[CollapsedFaceEvent], res: f64) {
    if collapsed.is_empty() {
        return;
    }

    for ev in collapsed {
        // Ruling D190: strictly `< res` collapses; width `== res` stays.
        if ev.max_remaining_width >= res {
            continue;
        }
        let face_survived = blended
            .done
            .changes
            .faces
            .kept(ev.consumed_face)
            .into_iter()
            .any(|fid| blended.done.body.face(fid).is_some());
        if face_survived {
            continue;
        }
        let surviving_edge = blended
            .done
            .changes
            .edges
            .kept(ev.surviving_boundary_edge)
            .into_iter()
            .find(|&eid| blended.done.body.edge(eid).is_some())
            .unwrap_or(ev.surviving_boundary_edge);
        blended.done.report.warnings.push(Warning {
            entity: Entity::Face(ev.consumed_face),
            kind: WarningKind::FaceCollapsedToBoundary {
                surviving_boundary_edge: surviving_edge,
            },
        });
    }
    canonicalize_warnings(&mut blended.done.report.warnings);
}

/// Sort and deduplicate warnings in canonical `(entity, kind)` order.
pub(crate) fn canonicalize_warnings(warnings: &mut Vec<Warning>) {
    warnings.sort_by(|a, b| a.entity.cmp(&b.entity).then_with(|| a.kind.cmp(&b.kind)));
    warnings.dedup();
}
