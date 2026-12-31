// Written for solidcorex. Apache-2.0.
//! Gear-1 fast-path room and `BoxTree` pre-check (`D2`), plus shared edge/face geometric
//! neighborhood utilities used across the Tier-3 spatial planner.
//!
//! When every selected edge stays strictly inside its two support faces with margin
//! `> Document::resolution()` (ruling D190), remains curvature-fold-free, and clears all
//! foreign non-incident faces and competing selected blend bands, Gear 1 answers
//! [`Gear1Verdict::Clear`] in microseconds so Tier 3 is never invoked on clean models.

use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{Convexity, convex_at_param, outward_normal};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::{
    budget::Stop,
    extent3d::Extent3d,
    fmath,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;

use crate::{BlendAsk, InsertError};

use super::footprint::FootprintRange;

/// Angular tangency threshold (radians, ~2 degrees) separating smooth ($G^1$) unselected
/// seams from sharp unselected cliff/hold-line edges (`D4`).
pub const SMOOTH_G1_ANGLE_RAD: f64 = 0.035;

/// Above-approach constant used for surface evaluations.
pub(crate) const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// Local geometric summary of one selected edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SelectedEdgeInfo {
    /// Selected edge on the input body.
    pub edge: EdgeId,
    /// Index of the originating [`BlendAsk`].
    pub ask_index: usize,
    /// The two faces incident to `edge` in canonical `(FaceId::min, FaceId::max)` order.
    pub faces: [FaceId; 2],
    /// Whether the blend is convex (`true`: removes material, ball inside solid)
    /// or concave (`false`: adds material, ball outside solid).
    pub is_convex: bool,
    /// Local interior dihedral angle in radians (`0..PI`).
    pub dihedral_rad: f64,
    /// Effective footprint range `R_eff` (including variable-R and $G^2$ flare).
    pub footprint: FootprintRange,
}

/// Specific reason Gear 1 flagged an edge neighborhood for Tier-3 escalation.
#[derive(Debug, Clone, PartialEq)]
pub enum Gear1Flag {
    /// The blend rail approaches or crosses an unselected boundary edge of a support face.
    BoundaryOverflow {
        /// Selected blend edge.
        edge: EdgeId,
        /// Support face whose boundary is reached.
        face: FaceId,
        /// Unselected boundary edge reached by the rail.
        boundary_edge: EdgeId,
        /// Whether `boundary_edge` is a smooth ($G^1$) seam (`true`) or sharp cliff (`false`).
        is_smooth_seam: bool,
        /// Estimated remaining strip width between the rail and `boundary_edge` (negative if past).
        remaining_width: f64,
    },
    /// Support surface curvature folds tighter than the effective blend radius (swallowtail risk).
    CurvatureFold {
        /// Selected blend edge.
        edge: EdgeId,
        /// Support face exhibiting tight curvature toward the rolling ball.
        face: FaceId,
        /// Minimum local radius of curvature `1 / kappa` toward the ball.
        min_curvature_radius: f64,
        /// Maximum effective blend radius `R_eff`.
        requested_r: f64,
    },
    /// Two selected blends share a narrow face whose width is smaller than their combined reach.
    CompetingBlendCollision {
        /// First selected edge (`edge_a < edge_b`).
        edge_a: EdgeId,
        /// Second selected edge.
        edge_b: EdgeId,
        /// Shared narrow face between `edge_a` and `edge_b`.
        shared_face: FaceId,
        /// Sum of both blends' setbacks on `shared_face`.
        combined_reach: f64,
        /// Estimated distance between `edge_a` and `edge_b` across `shared_face`.
        face_width: f64,
    },
    /// A non-incident foreign face (boss, opposite pocket wall, distant obstacle) overlaps
    /// the blend band's spatial envelope.
    ForeignInterference {
        /// Selected blend edge.
        edge: EdgeId,
        /// Non-incident foreign face overlapping the band box.
        foreign_face: FaceId,
    },
}

/// Outcome of the lightweight Gear-1 fast-path check (`D2`).
#[derive(Debug, Clone, PartialEq)]
pub enum Gear1Verdict {
    /// All selected rails stay strictly inside their support faces with margin `> eps_res`,
    /// stay curvature-fold-free, and clear all foreign faces and competing blend bands.
    Clear,
    /// At least one edge neighborhood requires Tier-3 spatial overflow planning.
    Escalate {
        /// Selected edges analyzed in canonical ID order.
        edges: Vec<SelectedEdgeInfo>,
        /// Flags triggering Tier-3 escalation, in deterministic order.
        flags: Vec<Gear1Flag>,
    },
}

impl Gear1Verdict {
    /// Whether Gear 1 cleared the model for the fast path (Tier 3 skipped).
    #[must_use]
    pub const fn is_clear(&self) -> bool {
        matches!(self, Self::Clear)
    }

    /// Flags raised by Gear 1 (empty when [`Self::Clear`]).
    #[must_use]
    pub fn flags(&self) -> &[Gear1Flag] {
        match self {
            Self::Clear => &[],
            Self::Escalate { flags, .. } => flags,
        }
    }
}

/// Run the fast Gear-1 room and `BoxTree` pre-check over `asks` (`D2`).
///
/// # Errors
///
/// Returns [`InsertError::Stopped`] if `stop` is triggered during inspection.
pub fn check_gear1(
    body: &Brep,
    asks: &[BlendAsk],
    stop: &Stop,
) -> Result<Gear1Verdict, InsertError> {
    let (verdict, _) = check_gear1_with_isolation(body, asks, None, stop)?;
    Ok(verdict)
}

/// Run the fast Gear-1 pre-check using [`scx_brep::op::Scratch::memo`] to cache per-edge
/// dihedral/convexity and smoothness summaries across repeated calls on the same immutable body
/// (e.g. `fit_search` retries), and also return whether every selected edge's swept AABB is
/// strictly disjoint from all non-support, non-end-vertex faces (`aabb_isolated`).
///
/// # Errors
///
/// Returns [`InsertError::Stopped`] if `cx.stop` is triggered during inspection.
pub(crate) fn check_gear1_cached(
    body: &Brep,
    asks: &[BlendAsk],
    cx: &mut scx_brep::op::Cx<'_>,
) -> Result<(Gear1Verdict, bool), InsertError> {
    let fp = body_fingerprint(body);
    check_gear1_with_isolation(body, asks, Some((fp, cx.scratch)), cx.stop)
}

/// Compact O(1) fingerprint of an immutable `Brep` for per-edge `Scratch::memo` lookups.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct BodyFingerprint {
    faces: usize,
    edges: usize,
    vertices: usize,
    res_bits: u64,
    bbox_bits: [u64; 6],
}

/// Per-edge cache key stored in [`scx_brep::op::Scratch::memo`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct EdgeMemoKey {
    body: BodyFingerprint,
    edge: EdgeId,
    faces: [FaceId; 2],
}

impl scx_brep::op::Weigh for EdgeMemoKey {
    fn heap_bytes(&self) -> usize {
        0
    }
}

/// Cached per-edge dihedral angle, convexity, and smooth-seam classification.
#[derive(Debug, Clone, Copy)]
struct EdgeMemoVal {
    dihedral_rad: f64,
    is_convex: bool,
    is_smooth: bool,
}

impl scx_brep::op::Weigh for EdgeMemoVal {
    fn heap_bytes(&self) -> usize {
        0
    }
}

fn body_fingerprint(body: &Brep) -> BodyFingerprint {
    let bbox_bits = body.bounding_box().map_or([0_u64; 6], |b| {
        let lo = b.min();
        let hi = b.max();
        [
            lo.x.to_bits(),
            lo.y.to_bits(),
            lo.z.to_bits(),
            hi.x.to_bits(),
            hi.y.to_bits(),
            hi.z.to_bits(),
        ]
    });
    BodyFingerprint {
        faces: body.faces().count(),
        edges: body.edges().count(),
        vertices: body.vertices().count(),
        res_bits: body.resolution().zone().mm().to_bits(),
        bbox_bits,
    }
}

fn lookup_edge_memo(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    memo: &mut Option<(BodyFingerprint, &mut scx_brep::op::Scratch)>,
) -> EdgeMemoVal {
    if let Some((fp, scratch)) = memo.as_mut() {
        let key_data = EdgeMemoKey {
            body: *fp,
            edge,
            faces,
        };
        let hash_key = u64::from(edge.raw()).wrapping_mul(0x9e37_79b9_7f4a_7c15)
            ^ (u64::from(faces[0].raw()) << 32)
            ^ u64::from(faces[1].raw())
            ^ fp.bbox_bits[0].rotate_left(13)
            ^ fp.bbox_bits[5].rotate_left(29)
            ^ (fp.faces as u64).rotate_left(7);
        match scratch.memo::<EdgeMemoKey, EdgeMemoVal>(hash_key, key_data) {
            scx_brep::op::Memo::Hit(hit) => {
                if let Ok(val) = hit.charge(|_| Ok::<(), ()>(())) {
                    return val;
                }
            }
            scx_brep::op::Memo::Miss(miss) => {
                let (dihedral_rad, is_convex) = edge_dihedral_and_convexity(body, edge, faces);
                let is_smooth = is_smooth_seam(body, edge, SMOOTH_G1_ANGLE_RAD);
                let val = EdgeMemoVal {
                    dihedral_rad,
                    is_convex,
                    is_smooth,
                };
                miss.keep(scratch, val, 1);
                return val;
            }
        }
    }
    let (dihedral_rad, is_convex) = edge_dihedral_and_convexity(body, edge, faces);
    let is_smooth = is_smooth_seam(body, edge, SMOOTH_G1_ANGLE_RAD);
    EdgeMemoVal {
        dihedral_rad,
        is_convex,
        is_smooth,
    }
}

/// Core Gear-1 pre-check returning `(verdict, aabb_isolated)`.
///
/// `aabb_isolated` is `true` only when every selected edge's conservative swept box
/// `ebox.expanded(reach + res)` meets ONLY its own two support faces and faces sharing one of its
/// end vertices, AND no two non-vertex-sharing selected edges have overlapping swept boxes.
fn check_gear1_with_isolation(
    body: &Brep,
    asks: &[BlendAsk],
    mut memo: Option<(BodyFingerprint, &mut scx_brep::op::Scratch)>,
    stop: &Stop,
) -> Result<(Gear1Verdict, bool), InsertError> {
    let res = body.resolution().zone().mm();
    let edges = collect_selected_edges_with_memo(body, asks, &mut memo, stop)?;
    if edges.is_empty() {
        return Ok((Gear1Verdict::Clear, false));
    }

    let selected_set: BTreeSet<EdgeId> = edges.iter().map(|e| e.edge).collect();
    let mut flags: Vec<Gear1Flag> = Vec::new();
    let mut aabb_isolated = true;
    let mut swept_boxes: Vec<(EdgeId, Extent3d)> = Vec::with_capacity(edges.len());

    // Index selected edges by the support faces they touch to catch competing blends across
    // a shared narrow rib/saddle in O(E).
    let mut face_to_selected: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (idx, info) in edges.iter().enumerate() {
        for f in info.faces {
            face_to_selected.entry(f).or_default().push(idx);
        }
    }

    // 1. Check competing selected blends sharing a support face.
    for (&shared_face, edge_indices) in &face_to_selected {
        if edge_indices.len() < 2 {
            continue;
        }
        for (i, &ia) in edge_indices.iter().enumerate() {
            let Some(ea) = edges.get(ia) else {
                continue;
            };
            let Some(tail) = edge_indices.get(i + 1..) else {
                continue;
            };
            for &ib in tail {
                let Some(eb) = edges.get(ib) else {
                    continue;
                };
                if shares_vertex(body, ea.edge, eb.edge) {
                    // Edges meeting at a corner are handled by corner solvers, not rib collision.
                    continue;
                }
                let width = estimate_edge_to_edge_distance(body, ea.edge, eb.edge);
                let combined = ea.footprint.setback_reach + eb.footprint.setback_reach;
                // Strictly `< res` remaining gap or overlap triggers collision (D190 / D6).
                if width - combined < res {
                    let (a_id, b_id) = if ea.edge <= eb.edge {
                        (ea.edge, eb.edge)
                    } else {
                        (eb.edge, ea.edge)
                    };
                    flags.push(Gear1Flag::CompetingBlendCollision {
                        edge_a: a_id,
                        edge_b: b_id,
                        shared_face,
                        combined_reach: combined,
                        face_width: width,
                    });
                }
            }
        }
    }

    // 2. Per-edge boundary margin, curvature-fold, and BoxTree foreign-face checks.
    for info in &edges {
        stop.check().map_err(|_| InsertError::Stopped)?;
        let Some(e_view) = body.edge(info.edge) else {
            aabb_isolated = false;
            continue;
        };
        let end_verts = e_view.ends();

        // 2a. Support face boundary margin & curvature checks.
        for &face_id in &info.faces {
            check_support_boundary_and_curvature(
                body,
                info,
                face_id,
                end_verts,
                &selected_set,
                &mut memo,
                res,
                &mut flags,
            );
        }

        // 2b. Lightweight BoxTree check against non-incident foreign faces.
        if let Some(ebox) = e_view.bounding_box() {
            // Only faces within the swept ball reach (not merely touching an end vertex)
            // represent non-local boss/wall obstructions.
            let reach = info.footprint.setback_reach.max(info.footprint.r_eff_max);
            if let Some(query_box) = ebox.expanded(reach + res) {
                swept_boxes.push((info.edge, query_box));
                let incident_verts: BTreeSet<VertexId> = end_verts.into_iter().collect();
                let mut neighbor_faces: BTreeSet<FaceId> = BTreeSet::new();
                neighbor_faces.insert(info.faces[0]);
                neighbor_faces.insert(info.faces[1]);
                // Faces sharing a terminal vertex are end-cap faces (role 4: ExemptEndFace),
                // not non-local foreign obstacles.
                for f in body.faces_meeting(query_box) {
                    let fid = f.id();
                    if neighbor_faces.contains(&fid) {
                        continue;
                    }
                    if face_uses_any_vertex(body, fid, &incident_verts) {
                        continue;
                    }
                    // Any non-support, non-end-vertex face overlapping the conservative swept box
                    // disqualifies strict AABB isolation (even if it shares an edge with a support).
                    aabb_isolated = false;
                    // Also exempt immediate smooth-continuation or sharp-boundary neighbors
                    // that share an edge with either support face: those are handled by
                    // boundary-overflow checks above (2a), not foreign-obstacle checks.
                    if faces_share_edge(body, fid, info.faces[0])
                        || faces_share_edge(body, fid, info.faces[1])
                    {
                        continue;
                    }
                    // Check true minimum point-to-box distance from edge samples to this face's box.
                    if let Some(fbox) = f.bounding_box() {
                        let min_d = edge_to_box_min_distance(body, info.edge, &fbox);
                        if min_d < reach + res {
                            flags.push(Gear1Flag::ForeignInterference {
                                edge: info.edge,
                                foreign_face: fid,
                            });
                        }
                    }
                }
            } else {
                aabb_isolated = false;
            }
        } else {
            aabb_isolated = false;
        }
    }

    // Also require non-vertex-sharing selected edges' swept boxes to be pairwise disjoint for
    // strict AABB isolation (so two new blend faces cannot break through each other).
    if aabb_isolated && swept_boxes.len() > 1 {
        'outer: for (i, &(ea, ba)) in swept_boxes.iter().enumerate() {
            let amin = ba.min();
            let amax = ba.max();
            if let Some(tail) = swept_boxes.get(i + 1..) {
                for &(eb, bb) in tail {
                    let bmin = bb.min();
                    let bmax = bb.max();
                    let overlaps = amin.x <= bmax.x
                        && amax.x >= bmin.x
                        && amin.y <= bmax.y
                        && amax.y >= bmin.y
                        && amin.z <= bmax.z
                        && amax.z >= bmin.z;
                    if !shares_vertex(body, ea, eb) && overlaps {
                        aabb_isolated = false;
                        break 'outer;
                    }
                }
            }
        }
    }

    if flags.is_empty() {
        Ok((Gear1Verdict::Clear, aabb_isolated))
    } else {
        Ok((Gear1Verdict::Escalate { edges, flags }, false))
    }
}

/// Gather canonical [`SelectedEdgeInfo`] records sorted by `EdgeId`.
///
/// # Errors
///
/// Returns [`InsertError::Stopped`] if `stop` is triggered.
pub fn collect_selected_edges(
    body: &Brep,
    asks: &[BlendAsk],
    stop: &Stop,
) -> Result<Vec<SelectedEdgeInfo>, InsertError> {
    let mut none = None;
    collect_selected_edges_with_memo(body, asks, &mut none, stop)
}

fn collect_selected_edges_with_memo(
    body: &Brep,
    asks: &[BlendAsk],
    memo: &mut Option<(BodyFingerprint, &mut scx_brep::op::Scratch)>,
    stop: &Stop,
) -> Result<Vec<SelectedEdgeInfo>, InsertError> {
    let mut by_edge: BTreeMap<EdgeId, SelectedEdgeInfo> = BTreeMap::new();
    for (ask_index, ask) in asks.iter().enumerate() {
        for &edge in &ask.edges {
            stop.check().map_err(|_| InsertError::Stopped)?;
            if by_edge.contains_key(&edge) {
                continue;
            }
            let Some(pair) = body.edge_face_pair(edge) else {
                continue;
            };
            let faces = if pair[0] <= pair[1] {
                pair
            } else {
                [pair[1], pair[0]]
            };
            let em = lookup_edge_memo(body, edge, faces, memo);
            let footprint = FootprintRange::from_ask(ask, em.dihedral_rad);
            by_edge.insert(
                edge,
                SelectedEdgeInfo {
                    edge,
                    ask_index,
                    faces,
                    is_convex: em.is_convex,
                    dihedral_rad: em.dihedral_rad,
                    footprint,
                },
            );
        }
    }
    Ok(by_edge.into_values().collect())
}

#[allow(clippy::too_many_arguments)]
fn check_support_boundary_and_curvature(
    body: &Brep,
    info: &SelectedEdgeInfo,
    face_id: FaceId,
    end_verts: [VertexId; 2],
    selected_set: &BTreeSet<EdgeId>,
    memo: &mut Option<(BodyFingerprint, &mut scx_brep::op::Scratch)>,
    res: f64,
    flags: &mut Vec<Gear1Flag>,
) {
    let Some(face) = body.face(face_id) else {
        return;
    };
    let Some(e_view) = body.edge(info.edge) else {
        return;
    };
    let EdgeShape::Curve { curve, interval } = e_view.shape() else {
        return;
    };

    // Sample 5 interior stations along the edge for fast, deterministic checks.
    let samples = [0.1, 0.25, 0.5, 0.75, 0.9];
    let mut min_curvature_radius = f64::INFINITY;
    let mut rail_points: Vec<Point3> = Vec::with_capacity(samples.len());
    let mut rail_outside_uv = false;

    for &s in &samples {
        let t = interval.min() + s * (interval.max() - interval.min());
        let p = curve.point(t);
        let Some(uv) = face.uv_on_edge(info.edge, t) else {
            continue;
        };
        let Some(n_out) = face_outward_normal(body, face_id, uv) else {
            continue;
        };
        let jet = curve.jet::<1>(t, Approach::Above);
        let tang = jet.d[0];
        let t_len = tang.length();
        if t_len <= 1.0e-12 {
            continue;
        }
        let t_unit = Vec3::new(tang.x / t_len, tang.y / t_len, tang.z / t_len);
        let into = into_face_direction(face, info.edge, t, n_out, t_unit);

        // Curvature check (swallowtail risk when surface bends toward the rolling ball).
        if let Some(bend) = face.surface().normal_curvature(uv, ABOVE, into) {
            let k_mag = bend.largest.abs();
            if k_mag > 1.0e-9 {
                // Determine whether surface curves toward the ball center.
                let ball_side_sign = if info.is_convex { -1.0 } else { 1.0 };
                let surface_sign = surface_normal_to_outward_sign(body, face_id);
                let k_toward_ball = bend.along * surface_sign * ball_side_sign;
                if k_toward_ball > 1.0e-9 {
                    min_curvature_radius = min_curvature_radius.min(1.0 / k_toward_ball);
                }
            }
        }

        let rail_pt = p + into * info.footprint.setback_reach;
        rail_points.push(rail_pt);

        // Quick UV trim-loop containment check for analytic/plane faces.
        if let Some(rail_uv) = project_point_onto_surface_fast(face.surface(), rail_pt, uv)
            && matches!(face.contains_uv(rail_uv), Some(UvSide::Outside))
        {
            rail_outside_uv = true;
        }
    }

    // Curvature fold check: if `1 - R_eff * kappa <= 0.05`, flag swallowtail risk.
    if min_curvature_radius.is_finite() && info.footprint.r_eff_max >= 0.95 * min_curvature_radius {
        flags.push(Gear1Flag::CurvatureFold {
            edge: info.edge,
            face: face_id,
            min_curvature_radius,
            requested_r: info.footprint.r_eff_max,
        });
    }

    // Boundary edge distance check across all non-selected edges of `face_id` that do not
    // share an end vertex with `info.edge` (i.e., far/opposite/hole boundary edges).
    let mut seen_edges: BTreeSet<EdgeId> = BTreeSet::new();
    for u in face.uses() {
        let be = u.edge().id();
        if be == info.edge || !seen_edges.insert(be) || selected_set.contains(&be) {
            continue;
        }
        let be_ends = u.edge().ends();
        let shares_end = be_ends[0] == end_verts[0]
            || be_ends[0] == end_verts[1]
            || be_ends[1] == end_verts[0]
            || be_ends[1] == end_verts[1];
        if shares_end {
            continue;
        }

        let edge_to_boundary = estimate_edge_to_edge_distance(body, info.edge, be);
        let remaining = edge_to_boundary - info.footprint.setback_reach;
        // D190: strictly `< res` collapses; also flag if rail is outside UV loop.
        if remaining < res || rail_outside_uv {
            let is_smooth = if let Some(pair) = body.edge_face_pair(be) {
                let ordered = if pair[0] <= pair[1] {
                    pair
                } else {
                    [pair[1], pair[0]]
                };
                lookup_edge_memo(body, be, ordered, memo).is_smooth
            } else {
                is_smooth_seam(body, be, SMOOTH_G1_ANGLE_RAD)
            };
            flags.push(Gear1Flag::BoundaryOverflow {
                edge: info.edge,
                face: face_id,
                boundary_edge: be,
                is_smooth_seam: is_smooth,
                remaining_width: remaining,
            });
        }
    }
}

/// Compute the local interior dihedral angle (radians, `0..PI`) and convexity (`true` = convex)
/// at the midpoint of `edge` between `faces`.
#[must_use]
pub fn edge_dihedral_and_convexity(body: &Brep, edge: EdgeId, faces: [FaceId; 2]) -> (f64, bool) {
    let Some(e_view) = body.edge(edge) else {
        return (0.5 * PI, true);
    };
    let EdgeShape::Curve { interval, .. } = e_view.shape() else {
        return (0.5 * PI, true);
    };
    let mid = interval.mid();

    let is_convex = !matches!(
        convex_at_param(body, edge, mid, SMOOTH_G1_ANGLE_RAD),
        Ok(Convexity::Concave)
    );

    let n0 = body
        .face(faces[0])
        .and_then(|f| f.uv_on_edge(edge, mid))
        .and_then(|uv| face_outward_normal(body, faces[0], uv));
    let n1 = body
        .face(faces[1])
        .and_then(|f| f.uv_on_edge(edge, mid))
        .and_then(|uv| face_outward_normal(body, faces[1], uv));

    let dihedral = match (n0, n1) {
        (Some(a), Some(b)) => {
            // Exterior angle between outward normals is acos(a · b);
            // interior wedge angle is PI - acos(a · b).
            let dot = a.dot(b).clamp(-1.0, 1.0);
            (PI - fmath::acos(dot)).clamp(0.01, PI - 0.01)
        }
        _ => 0.5 * PI,
    };

    (dihedral, is_convex)
}

/// Whether `edge` is a smooth ($G^1$) seam whose two incident faces have outward normal jump
/// `<= angle_tol` across sample stations along the edge.
#[must_use]
pub fn is_smooth_seam(body: &Brep, edge: EdgeId, angle_tol: f64) -> bool {
    let Some([fa, fb]) = body.edge_face_pair(edge) else {
        return false;
    };
    if fa == fb {
        // Periodic seam of a single smooth surface is G1 everywhere.
        return true;
    }
    let Some(e_view) = body.edge(edge) else {
        return false;
    };
    let EdgeShape::Curve { interval, .. } = e_view.shape() else {
        return false;
    };
    let (Some(face_a), Some(face_b)) = (body.face(fa), body.face(fb)) else {
        return false;
    };
    let cos_thresh = fmath::cos(angle_tol.clamp(1.0e-6, 0.5 * PI));
    for &frac in &[0.15, 0.5, 0.85] {
        let t = interval.min() + frac * (interval.max() - interval.min());
        let (Some(uva), Some(uvb)) = (face_a.uv_on_edge(edge, t), face_b.uv_on_edge(edge, t))
        else {
            return false;
        };
        let (Some(na), Some(nb)) = (
            face_outward_normal(body, fa, uva),
            face_outward_normal(body, fb, uvb),
        ) else {
            return false;
        };
        if na.dot(nb) < cos_thresh {
            return false;
        }
    }
    true
}

/// Outward unit normal of `face` at `uv` (pointing out of the solid region).
#[must_use]
pub fn face_outward_normal(body: &Brep, face: FaceId, uv: Point2) -> Option<Vec3> {
    outward_normal(body, face, uv).ok().flatten()
}

/// Sign multiplier (`+1.0` or `-1.0`) converting `Surface::normal` to outward solid normal.
#[must_use]
pub fn surface_normal_to_outward_sign(body: &Brep, face: FaceId) -> f64 {
    let Some(f) = body.face(face) else {
        return 1.0;
    };
    let front_solid = f.shell(FaceSide::Front).region().is_solid();
    if front_solid { -1.0 } else { 1.0 }
}

/// Unit tangent vector lying in `face` at `(edge, t)` pointing *into* the face interior.
#[must_use]
pub fn into_face_direction(
    face: scx_brep::Face<'_>,
    edge: EdgeId,
    t: f64,
    n_out: Vec3,
    t_edge_unit: Vec3,
) -> Vec3 {
    // Try both candidates ±(n_out × t_edge) and pick the one whose small step stays inside
    // the face's UV trim region (or falls back to edge-use orientation).
    let c0 = n_out.cross(t_edge_unit);
    let len = c0.length();
    if len <= 1.0e-12 {
        return Vec3::new(0.0, 0.0, 0.0);
    }
    let dir0 = Vec3::new(c0.x / len, c0.y / len, c0.z / len);
    let dir1 = Vec3::new(-dir0.x, -dir0.y, -dir0.z);

    if let Some(uv) = face.uv_on_edge(edge, t) {
        let p = face.surface().point(uv);
        let step = face.bounding_box().map_or(1.0e-3, |b| {
            let d = (b.max() - b.min()).length();
            (d * 1.0e-3).clamp(1.0e-5, 0.1)
        });
        let in0 = project_point_onto_surface_fast(face.surface(), p + dir0 * step, uv)
            .and_then(|u| face.contains_uv(u))
            .is_some_and(|s| !matches!(s, UvSide::Outside));
        let in1 = project_point_onto_surface_fast(face.surface(), p + dir1 * step, uv)
            .and_then(|u| face.contains_uv(u))
            .is_some_and(|s| !matches!(s, UvSide::Outside));
        if in0 && !in1 {
            return dir0;
        }
        if in1 && !in0 {
            return dir1;
        }
    }
    dir0
}

/// Fast local projection of `p` onto `surface` near `seed_uv` via a few damped Gauss-Newton steps.
#[must_use]
pub fn project_point_onto_surface_fast(
    surface: &scx_surface::Surface,
    p: Point3,
    seed_uv: Point2,
) -> Option<Point2> {
    let mut uv = seed_uv;
    for _ in 0..8 {
        let jet = surface.jet::<1>(uv, ABOVE);
        let jp = jet.point();
        let r = p - Point3::new(jp.x, jp.y, jp.z);
        let su = jet.get(1, 0)?;
        let sv = jet.get(0, 1)?;
        let a = su.dot(su);
        let b = su.dot(sv);
        let c = sv.dot(sv);
        let det = a * c - b * b;
        if !det.is_finite() || det.abs() <= 1.0e-20 {
            break;
        }
        let rhs_u = r.dot(su);
        let rhs_v = r.dot(sv);
        let du = (c * rhs_u - b * rhs_v) / det;
        let dv = (a * rhs_v - b * rhs_u) / det;
        if !du.is_finite() || !dv.is_finite() {
            return None;
        }
        uv = Point2::new(uv.x + du, uv.y + dv);
        if du * du + dv * dv <= 1.0e-24 {
            break;
        }
    }
    (uv.x.is_finite() && uv.y.is_finite()).then_some(uv)
}

/// Estimate minimum 3D distance between two edges by sampling stations along both curves.
#[must_use]
pub fn estimate_edge_to_edge_distance(body: &Brep, a: EdgeId, b: EdgeId) -> f64 {
    let pts_a = sample_edge_points(body, a, 9);
    let pts_b = sample_edge_points(body, b, 9);
    let mut best = f64::INFINITY;
    for &pa in &pts_a {
        for &pb in &pts_b {
            let d = (pa - pb).length();
            if d < best {
                best = d;
            }
        }
    }
    best
}

/// Sample `n` evenly spaced points along an edge curve (or its vertex if collapsed).
#[must_use]
pub fn sample_edge_points(body: &Brep, edge: EdgeId, n: usize) -> Vec<Point3> {
    let Some(e_view) = body.edge(edge) else {
        return Vec::new();
    };
    match e_view.shape() {
        EdgeShape::Curve { curve, interval } => {
            let count = n.max(2);
            let mut out = Vec::with_capacity(count);
            let lo = interval.min();
            let span = interval.max() - lo;
            let denom = f64::from(u32::try_from(count - 1).unwrap_or(1));
            for i in 0..count {
                let frac = f64::from(u32::try_from(i).unwrap_or(0)) / denom;
                out.push(curve.point(lo + frac * span));
            }
            out
        }
        EdgeShape::Collapsed => vec![e_view.start().point()],
    }
}

fn edge_to_box_min_distance(body: &Brep, edge: EdgeId, fbox: &Extent3d) -> f64 {
    let pts = sample_edge_points(body, edge, 5);
    let lo = fbox.min();
    let hi = fbox.max();
    let mut best = f64::INFINITY;
    for p in pts {
        let dx = if p.x < lo.x {
            lo.x - p.x
        } else if p.x > hi.x {
            p.x - hi.x
        } else {
            0.0
        };
        let dy = if p.y < lo.y {
            lo.y - p.y
        } else if p.y > hi.y {
            p.y - hi.y
        } else {
            0.0
        };
        let dz = if p.z < lo.z {
            lo.z - p.z
        } else if p.z > hi.z {
            p.z - hi.z
        } else {
            0.0
        };
        let d = (dx * dx + dy * dy + dz * dz).sqrt();
        if d < best {
            best = d;
        }
    }
    best
}

/// Whether two edges share at least one endpoint vertex.
#[must_use]
pub fn shares_vertex(body: &Brep, a: EdgeId, b: EdgeId) -> bool {
    let (Some(ea), Some(eb)) = (body.edge(a), body.edge(b)) else {
        return false;
    };
    let [a0, a1] = ea.ends();
    let [b0, b1] = eb.ends();
    a0 == b0 || a0 == b1 || a1 == b0 || a1 == b1
}

/// Whether `face` touches any vertex in `verts`.
#[must_use]
pub fn face_uses_any_vertex(body: &Brep, face: FaceId, verts: &BTreeSet<VertexId>) -> bool {
    let Some(f) = body.face(face) else {
        return false;
    };
    for u in f.uses() {
        let [v0, v1] = u.edge().ends();
        if verts.contains(&v0) || verts.contains(&v1) {
            return true;
        }
    }
    false
}

/// Whether two faces share at least one edge.
#[must_use]
pub fn faces_share_edge(body: &Brep, fa: FaceId, fb: FaceId) -> bool {
    let (Some(a), Some(b)) = (body.face(fa), body.face(fb)) else {
        return false;
    };
    let edges_a: BTreeSet<EdgeId> = a.uses().map(|u| u.edge().id()).collect();
    b.uses().any(|u| edges_a.contains(&u.edge().id()))
}

/// Approximate 3D curve evaluation helper for `Curve`.
#[must_use]
pub fn curve_tangent_unit(curve: &Curve, t: f64) -> Option<Vec3> {
    let jet = curve.jet::<1>(t, Approach::Above);
    let d1 = jet.d[0];
    let len = d1.length();
    if !len.is_finite() || len <= 1.0e-12 {
        None
    } else {
        Some(Vec3::new(d1.x / len, d1.y / len, d1.z / len))
    }
}
