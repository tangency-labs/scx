// Written for solidcorex. Apache-2.0.
//! Gear-1 fast-path room and `BoxTree` pre-check (`D2`), plus shared edge/face geometric
//! neighborhood utilities used across the Tier-3 spatial planner.
//!
//! When every selected edge stays strictly inside its two support faces with proved lower-bound
//! margin `> Document::resolution()` (ruling D190), remains curvature-fold-free, has all
//! required geometric facts readable, and clears all foreign non-incident faces and competing
//! selected blend bands, Gear 1 answers [`Gear1Verdict::Clear`] in microseconds so Tier 3 is
//! never invoked on clean models.

use core::f64::consts::PI;
use std::collections::{BTreeMap, BTreeSet};

use scx_bodyq::{Convexity, convex_at_param, outward_normal};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    extent3d::Extent3d,
    fmath,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::{BlendAsk, InsertError};

use super::footprint::FootprintRange;

/// Angular tangency threshold (radians, ~2 degrees) separating smooth ($G^1$) unselected
/// seams from sharp unselected cliff/hold-line edges (`D4`).
pub const SMOOTH_G1_ANGLE_RAD: f64 = 0.035;

/// Above-approach constant used for surface evaluations.
pub(crate) const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// Per-end outward run-on summary for one end (`start` or `end`) of a selected blend edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SingleEndExtension {
    /// Non-negative distance the blend can run past this end vertex along its outward tangent
    /// due to an outward-leaning end face (`0.0` for square, inward-leaning, or smoothly
    /// continued picked ends).
    pub run_on: f64,
    /// Non-negative angular run-on in radians past this end along the same `Curve::Circle`
    /// (`0.0` for non-circle edges or non-extending ends).
    pub circle_angle_run_on: f64,
    /// Exact outward-facing planar end half-space `(vertex_point, unit_outward_normal)` when a
    /// single planar end face terminates the edge at this vertex with
    /// `unit_outward_normal · out_t > 1e-6`. Points inside the solid satisfy
    /// `(q - vertex_point) · unit_outward_normal <= tol`.
    pub end_plane: Option<(Point3, Vec3)>,
    /// True when the end leans outward along a curved/non-planar end face, non-circle curved
    /// spine, or grazing angle without a proved finite bound (requires conservative escalation /
    /// `Undecided`).
    pub unbounded: bool,
}

impl SingleEndExtension {
    /// Zero-extension end (square, inward-leaning, or smoothly continued picked end).
    pub const ZERO: Self = Self {
        run_on: 0.0,
        circle_angle_run_on: 0.0,
        end_plane: None,
        unbounded: false,
    };
}

/// Outward-leaning end-extension bounds for both ends (`start = t_min`, `end = t_max`) of a
/// selected blend edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeEndExtension {
    /// Extension past `interval.min()` along `-tangent(t_min)`.
    pub start: SingleEndExtension,
    /// Extension past `interval.max()` along `+tangent(t_max)`.
    pub end: SingleEndExtension,
}

impl EdgeEndExtension {
    /// Zero extension at both ends.
    pub const ZERO: Self = Self {
        start: SingleEndExtension::ZERO,
        end: SingleEndExtension::ZERO,
    };

    /// Whether either end extends outward past the edge's perpendicular end plane.
    #[must_use]
    pub fn has_extension(&self) -> bool {
        self.start.run_on > 0.0
            || self.end.run_on > 0.0
            || self.start.circle_angle_run_on > 0.0
            || self.end.circle_angle_run_on > 0.0
            || self.is_unbounded()
    }

    /// Whether either end has an unproved curved/grazing outward extension.
    #[must_use]
    pub const fn is_unbounded(&self) -> bool {
        self.start.unbounded || self.end.unbounded
    }
}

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
    /// Effective footprint range `R_eff` (including variable-R, face-specific chamfers, and $G^2$ flare).
    pub footprint: FootprintRange,
    /// Outward-leaning end-extension bounds at `interval.min()` and `interval.max()`.
    pub end_extension: EdgeEndExtension,
}

/// Specific reason a required B-Rep geometric fact could not be read without guessing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnreadReason {
    /// The requested edge ID does not exist in the body or does not have two incident faces.
    MissingEdge,
    /// The edge is collapsed to a vertex rather than carrying a 3D curve.
    CollapsedEdge,
    /// The edge's convexity or outward support normals could not be read/proved.
    UnreadDihedralOrConvexity,
    /// A required 3D bounding box or UV trim box could not be read.
    MissingBounds,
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
        /// Proved lower-bound remaining strip width between the rail and `boundary_edge`
        /// (negative if the rail reaches past it).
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
        /// Sum of both blends' face-specific setbacks on `shared_face`.
        combined_reach: f64,
        /// Proved lower-bound distance between `edge_a` and `edge_b` across `shared_face`.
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
    /// The picked edge itself curves inward on a support face tighter than the face setback
    /// (`face_setback * k_in_face > 1`, e.g. rounding a `R = 3` circle with `r = 4`).
    TightEdgeCurvature {
        /// Selected blend edge.
        edge: EdgeId,
        /// Support face in which the edge curves inward.
        face: FaceId,
        /// Maximum in-face inward curvature `kappa_in_face` along the edge.
        edge_in_face_curvature: f64,
        /// Requested contact setback on `face`.
        face_setback: f64,
    },
    /// A curved non-analytic support face (e.g. `Surface::Nurbs` or `Surface::Procedural`)
    /// could not be proved curvature-fold-free across the whole edge from finite samples.
    UnprovedSupportFold {
        /// Selected blend edge.
        edge: EdgeId,
        /// Support face whose whole-edge fold freedom was not proved.
        face: FaceId,
    },
    /// One or both ends of the edge lean outward along a curved/grazing end without a proved
    /// finite run-on bound.
    UnboundedEndExtension {
        /// Selected blend edge.
        edge: EdgeId,
    },
    /// The dihedral angle varies along the edge and has no proved whole-edge lower bound.
    VariableDihedral {
        /// Selected blend edge.
        edge: EdgeId,
    },
    /// The picked edge is curved and its in-face geodesic curvature could not be proved safe
    /// over the entire edge length without sampling.
    UnprovedEdgeCurvature {
        /// Selected blend edge.
        edge: EdgeId,
        /// Support face on which the edge's in-face curvature was not proved bounded.
        face: FaceId,
    },
    /// A support face curves toward the rolling ball in the cross-section without a proved
    /// closed-form reach bound (where the actual contact setback exceeds `r / tan(theta / 2)`).
    CurvedSupportReach {
        /// Selected blend edge.
        edge: EdgeId,
        /// Curved support face bending toward the rolling ball.
        face: FaceId,
    },
    /// A required geometric fact (dihedral, convexity, curve, or bounding box) could not be read;
    /// Gear 1 escalates rather than coercing an unread value.
    UnreadGeometry {
        /// Selected blend edge where the fact could not be read.
        edge: EdgeId,
        /// Which required geometric fact was unreadable.
        reason: UnreadReason,
    },
}

/// Outcome of the lightweight Gear-1 fast-path check (`D2`).
#[derive(Debug, Clone, PartialEq)]
pub enum Gear1Verdict {
    /// All selected edge bands are proved free of support overflows, curvature folds, competing
    /// strip collisions, and foreign obstacles with readable geometric facts.
    ///
    /// Like `PlanVerdict::ProvedClear`, this certifies only the edge-band spatial neighborhood:
    /// it does not certify whether shared corner construction succeeds (e.g. high-valence
    /// `blend_corner` or variable-radius `blend_via_setback`), nor does it check minimum radius
    /// or model-resolution thresholds (`trace_size` / `blend_too_small`).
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
/// Returns [`InsertError::Exhausted`] if `budget` runs out or [`InsertError::Stopped`] if
/// `stop` is triggered during inspection.
pub fn check_gear1(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Gear1Verdict, InsertError> {
    let (verdict, _) = check_gear1_with_isolation(body, asks, budget, stop)?;
    Ok(verdict)
}

/// Core Gear-1 pre-check returning `(verdict, aabb_isolated)`.
///
/// `aabb_isolated` is `true` only when every selected edge's conservative swept box
/// `ebox.expanded(reach + res)` meets ONLY its own two support faces and faces sharing one of its
/// end vertices, AND no two non-vertex-sharing selected edges have overlapping swept boxes.
fn check_gear1_with_isolation(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Gear1Verdict, bool), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;

    let res = body.resolution().zone().mm();
    let mut flags: Vec<Gear1Flag> = Vec::new();
    let edges = collect_selected_edges_with_flags(body, asks, &mut flags, budget, stop)?;
    if edges.is_empty() {
        return if flags.is_empty() {
            Ok((Gear1Verdict::Clear, false))
        } else {
            Ok((Gear1Verdict::Escalate { edges, flags }, false))
        };
    }

    let selected_set: BTreeSet<EdgeId> = edges.iter().map(|e| e.edge).collect();
    let mut aabb_isolated = flags.is_empty();
    let mut swept_boxes: Vec<(EdgeId, Extent3d)> = Vec::with_capacity(edges.len());

    // Index selected edges by the support faces they touch to catch competing blends across
    // a shared narrow rib/saddle in O(E).
    let mut face_to_selected: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
    for (idx, info) in edges.iter().enumerate() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        for f in info.faces {
            face_to_selected.entry(f).or_default().push(idx);
        }
    }

    // 1. Check competing selected blends sharing a support face using proved lower bounds.
    for (&shared_face, edge_indices) in &face_to_selected {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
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
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let Some(eb) = edges.get(ib) else {
                    continue;
                };
                if shares_vertex(body, ea.edge, eb.edge) {
                    // Edges meeting at a corner are handled by corner solvers, not rib collision.
                    continue;
                }
                let combined = ea.footprint.setback_for_face(shared_face, ea.faces)
                    + eb.footprint.setback_for_face(shared_face, eb.faces);
                let Some(width_lb) = extended_edge_to_edge_lower_bound(body, ea, eb) else {
                    flags.push(Gear1Flag::UnreadGeometry {
                        edge: ea.edge,
                        reason: UnreadReason::MissingBounds,
                    });
                    continue;
                };
                // Strictly `< res` remaining gap or overlap triggers collision (D190 / D6).
                if width_lb - combined < res {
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
                        face_width: width_lb,
                    });
                }
            }
        }
    }

    // 2. Per-edge boundary margin, curvature-fold, and BoxTree foreign-face checks.
    for info in &edges {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Some(e_view) = body.edge(info.edge) else {
            aabb_isolated = false;
            flags.push(Gear1Flag::UnreadGeometry {
                edge: info.edge,
                reason: UnreadReason::MissingEdge,
            });
            continue;
        };
        let end_verts = e_view.ends();

        // 2a. Support face boundary margin & curvature checks.
        let ask = asks.get(info.ask_index);
        for &face_id in &info.faces {
            check_support_boundary_and_curvature(
                body,
                info,
                ask,
                face_id,
                end_verts,
                &selected_set,
                res,
                &mut flags,
                budget,
                stop,
            )?;
        }

        // Unconditionally flag any edge whose end leans outward without a proved finite bound
        // so Gear 1 never returns Clear (even if no foreign face meets the bounded query box).
        if info.end_extension.is_unbounded() {
            aabb_isolated = false;
            flags.push(Gear1Flag::UnboundedEndExtension { edge: info.edge });
        }

        // 2b. Lightweight BoxTree check against non-incident foreign faces using proved lower bounds
        //     (including any outward-leaning end run-on extension).
        if let Some(ebox) = extended_edge_bounding_box(body, info) {
            let reach = info.footprint.setback_reach.max(info.footprint.r_eff_max);
            if let Some(query_box) = ebox.expanded(reach + res) {
                swept_boxes.push((info.edge, query_box));
                let incident_verts: BTreeSet<VertexId> = end_verts.into_iter().collect();
                let mut neighbor_faces: BTreeSet<FaceId> = BTreeSet::new();
                neighbor_faces.insert(info.faces[0]);
                neighbor_faces.insert(info.faces[1]);
                for f in body.faces_meeting(query_box) {
                    stop.check().map_err(|_| InsertError::Stopped)?;
                    budget.charge(1).map_err(InsertError::Exhausted)?;
                    let fid = f.id();
                    if neighbor_faces.contains(&fid) {
                        continue;
                    }
                    if face_uses_any_vertex(body, fid, &incident_verts) {
                        continue;
                    }
                    // Any non-support, non-end-vertex face overlapping the conservative swept box
                    // disqualifies strict AABB isolation. Do NOT skip faces that share a boundary
                    // edge with a support face: a slit mouth or undercut face can start outside
                    // `reach` on the support face and plunge under the blend rail inside `reach`.
                    aabb_isolated = false;
                    let Some(min_d) = super::refine::obstacle_clearance_bounds_extended_budgeted(
                        body, *info, fid, budget, stop,
                    )?
                    .map(|b| b.lower_bound) else {
                        flags.push(Gear1Flag::UnreadGeometry {
                            edge: info.edge,
                            reason: UnreadReason::MissingBounds,
                        });
                        continue;
                    };
                    if min_d < reach + res || info.end_extension.is_unbounded() {
                        flags.push(Gear1Flag::ForeignInterference {
                            edge: info.edge,
                            foreign_face: fid,
                        });
                    }
                }
            } else {
                aabb_isolated = false;
                flags.push(Gear1Flag::UnreadGeometry {
                    edge: info.edge,
                    reason: UnreadReason::MissingBounds,
                });
            }
        } else {
            aabb_isolated = false;
            flags.push(Gear1Flag::UnreadGeometry {
                edge: info.edge,
                reason: UnreadReason::MissingBounds,
            });
        }
    }

    // Also require non-vertex-sharing selected edges' swept boxes to be pairwise disjoint for
    // strict AABB isolation.
    if aabb_isolated && swept_boxes.len() > 1 {
        'outer: for (i, &(ea, ba)) in swept_boxes.iter().enumerate() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            let amin = ba.min();
            let amax = ba.max();
            if let Some(tail) = swept_boxes.get(i + 1..) {
                for &(eb, bb) in tail {
                    budget.charge(1).map_err(InsertError::Exhausted)?;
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
/// Returns [`InsertError::Exhausted`] if `budget` runs out or [`InsertError::Stopped`] if
/// `stop` is triggered.
pub fn collect_selected_edges(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SelectedEdgeInfo>, InsertError> {
    let mut flags = Vec::new();
    collect_selected_edges_with_flags(body, asks, &mut flags, budget, stop)
}

fn collect_selected_edges_with_flags(
    body: &Brep,
    asks: &[BlendAsk],
    flags: &mut Vec<Gear1Flag>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SelectedEdgeInfo>, InsertError> {
    let mut all_selected: BTreeSet<EdgeId> = BTreeSet::new();
    for ask in asks {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        for &edge in &ask.edges {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            all_selected.insert(edge);
        }
    }
    let mut by_edge: BTreeMap<EdgeId, SelectedEdgeInfo> = BTreeMap::new();
    let mut seen_edges: BTreeSet<EdgeId> = BTreeSet::new();
    for (ask_index, ask) in asks.iter().enumerate() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        for &edge in &ask.edges {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            if !seen_edges.insert(edge) {
                continue;
            }
            let Some(e_view) = body.edge(edge) else {
                flags.push(Gear1Flag::UnreadGeometry {
                    edge,
                    reason: UnreadReason::MissingEdge,
                });
                continue;
            };
            if matches!(e_view.shape(), EdgeShape::Collapsed) {
                flags.push(Gear1Flag::UnreadGeometry {
                    edge,
                    reason: UnreadReason::CollapsedEdge,
                });
                continue;
            }
            let Some(pair) = body.edge_face_pair(edge) else {
                flags.push(Gear1Flag::UnreadGeometry {
                    edge,
                    reason: UnreadReason::MissingEdge,
                });
                continue;
            };
            let faces = if pair[0] <= pair[1] {
                pair
            } else {
                [pair[1], pair[0]]
            };
            let res_body = body.resolution().zone().mm().max(1.0e-5);
            let Some(dihedral_info) = dihedral_bounds_for_edge(body, edge, faces, res_body) else {
                flags.push(Gear1Flag::UnreadGeometry {
                    edge,
                    reason: UnreadReason::UnreadDihedralOrConvexity,
                });
                continue;
            };
            if !dihedral_info.is_proved_bounded {
                flags.push(Gear1Flag::VariableDihedral { edge });
            }
            if matches!(ask.size, crate::Size::Chamfer(_))
                && (super::footprint::chamfer_setbacks(
                    &ask.size,
                    faces,
                    dihedral_info.dihedral_min,
                )
                .is_none()
                    || super::footprint::chamfer_setbacks(
                        &ask.size,
                        faces,
                        dihedral_info.dihedral_max,
                    )
                    .is_none())
            {
                flags.push(Gear1Flag::UnreadGeometry {
                    edge,
                    reason: UnreadReason::UnreadDihedralOrConvexity,
                });
                continue;
            }
            let dihedral_rad = dihedral_info.dihedral_mid;
            let is_convex = dihedral_info.is_convex;
            let mut footprint = FootprintRange::from_ask_for_dihedral_range(
                ask,
                faces,
                dihedral_info.dihedral_min,
                dihedral_info.dihedral_max,
            );
            let is_chamfer = matches!(ask.size, crate::Size::Chamfer(_));
            if !is_chamfer
                && let Some(roll_res) =
                    coaxial_plane_sphere_roll(body, edge, faces, is_convex, footprint.r_eff_max)
            {
                match roll_res {
                    Ok(roll) => {
                        let s_plane = roll.plane_setback;
                        let s_sphere = roll.sphere_chord_setback;
                        let (f0_s, f1_s) = if faces[0] == roll.sphere_face {
                            (
                                footprint.face_setbacks[0].max(s_sphere),
                                footprint.face_setbacks[1].max(s_plane),
                            )
                        } else {
                            (
                                footprint.face_setbacks[0].max(s_plane),
                                footprint.face_setbacks[1].max(s_sphere),
                            )
                        };
                        footprint.face_setbacks = [f0_s, f1_s];
                        footprint.setback_reach = footprint.setback_reach.max(f0_s).max(f1_s);
                    }
                    Err(sphere_face) => {
                        flags.push(Gear1Flag::CurvedSupportReach {
                            edge,
                            face: sphere_face,
                        });
                    }
                }
            }
            let mut end_extension = compute_edge_end_extension(
                body,
                edge,
                faces,
                is_convex,
                footprint,
                is_chamfer,
                &all_selected,
                budget,
                stop,
            )?;
            // A non-constant `Size::Law` keeps evolving past an outward-leaning end; do not clamp
            // the law to `[0, 1]` and declare `ProvedClear` over the run-on stretch.
            if matches!(ask.size, crate::Size::Law(_)) && footprint.is_variable() {
                if end_extension.start.run_on > 1.0e-9 {
                    end_extension.start.unbounded = true;
                }
                if end_extension.end.run_on > 1.0e-9 {
                    end_extension.end.unbounded = true;
                }
            }
            by_edge.insert(
                edge,
                SelectedEdgeInfo {
                    edge,
                    ask_index,
                    faces,
                    is_convex,
                    dihedral_rad,
                    footprint,
                    end_extension,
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
    ask: Option<&BlendAsk>,
    face_id: FaceId,
    end_verts: [VertexId; 2],
    selected_set: &BTreeSet<EdgeId>,
    res: f64,
    flags: &mut Vec<Gear1Flag>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;

    let Some(face) = body.face(face_id) else {
        flags.push(Gear1Flag::UnreadGeometry {
            edge: info.edge,
            reason: UnreadReason::MissingEdge,
        });
        return Ok(());
    };
    let Some(e_view) = body.edge(info.edge) else {
        flags.push(Gear1Flag::UnreadGeometry {
            edge: info.edge,
            reason: UnreadReason::MissingEdge,
        });
        return Ok(());
    };
    let EdgeShape::Curve { curve, interval } = e_view.shape() else {
        flags.push(Gear1Flag::UnreadGeometry {
            edge: info.edge,
            reason: UnreadReason::CollapsedEdge,
        });
        return Ok(());
    };

    let face_reach = info.footprint.setback_for_face(face_id, info.faces);
    let law_map = ask.map(|a| super::footprint::EdgeLawMapping::resolve(body, a, info.edge));

    // Sample interior stations along the edge for support curvature, in-face edge curvature, and
    // UV rail-containment checks.
    let samples = [0.1, 0.25, 0.5, 0.75, 0.9];
    let other_face = if info.faces[0] == face_id {
        info.faces[1]
    } else {
        info.faces[0]
    };
    let mut confirmed_fold: Option<(f64, f64)> = None;
    let mut max_in_face_edge_curvature = 0.0_f64;
    let mut curves_toward_ball = false;
    let mut rail_outside_uv = false;
    let mut readable_stations = 0_usize;

    for &s in &samples {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let t = interval.min() + s * (interval.max() - interval.min());
        let p = curve.point(t);
        let Some(uv) = face.uv_on_edge(info.edge, t) else {
            continue;
        };
        let Some(n_out) = face_outward_normal(body, face_id, uv) else {
            continue;
        };
        let jet = curve.jet::<2>(t, Approach::Above);
        let tang = jet.d[0];
        let t_len = tang.length();
        if t_len <= 1.0e-12 {
            continue;
        }
        readable_stations += 1;
        let t_unit = Vec3::new(tang.x / t_len, tang.y / t_len, tang.z / t_len);
        let into = into_face_direction(face, info.edge, t, n_out, t_unit);

        // In-face (geodesic) curvature of the picked edge itself toward `into`.
        // Catches rounds larger than the circular/curved edge they run along (e.g. `r = 4` on
        // an `R = 3` cylinder rim, blind hole floor, or lone plate corner) while keeping `r == R`
        // domes allowed.
        let k_in_face = match curve {
            Curve::Line(_) => 0.0,
            Curve::Circle(circ) => {
                let r = circ.radius().mm();
                if r.is_finite() && r > 1.0e-12 {
                    ((circ.frame().origin() - p) * (1.0 / (r * r))).dot(into)
                } else {
                    0.0
                }
            }
            _ => {
                let v2 = t_len * t_len;
                if v2 > 1.0e-24 {
                    jet.d[1].dot(into) / v2
                } else {
                    0.0
                }
            }
        };
        if k_in_face.is_finite() && k_in_face > max_in_face_edge_curvature {
            max_in_face_edge_curvature = k_in_face;
        }

        // Local dihedral & effective radius at the same station `t` (never pairing a remote max
        // law or chord-width radius with narrow-end curvature to emit a false CurvatureFold).
        let local_dihedral = body
            .face(other_face)
            .and_then(|of| of.uv_on_edge(info.edge, t))
            .and_then(|ouv| face_outward_normal(body, other_face, ouv))
            .map_or(info.dihedral_rad, |n_other| {
                (PI - fmath::acos(n_out.dot(n_other).clamp(-1.0, 1.0))).clamp(1.0e-5, PI - 1.0e-5)
            });
        let local_r = match (ask, &law_map) {
            (Some(a), Some(m)) => m.eval_radius_at(a, t, local_dihedral),
            _ => info.footprint.r_eff_max,
        };

        // Support surface normal curvature check (swallowtail risk + curved-support reach growth
        // when the support surface bends toward the rolling ball in the cross-section).
        if let Some(bend) = face.surface().normal_curvature(uv, ABOVE, into) {
            let k_mag = bend.largest.abs();
            if k_mag > 1.0e-9 {
                let ball_side_sign = if info.is_convex { -1.0 } else { 1.0 };
                let surface_sign = surface_normal_to_outward_sign(body, face_id);
                let k_toward_ball = bend.along * surface_sign * ball_side_sign;
                if k_toward_ball > 1.0e-7 {
                    curves_toward_ball = true;
                }
                if k_toward_ball > 1.0e-9 {
                    let curv_r = 1.0 / k_toward_ball;
                    if curv_r.is_finite() && local_r >= 0.95 * curv_r {
                        let replace = confirmed_fold.is_none_or(|(best_r, _)| curv_r < best_r);
                        if replace {
                            confirmed_fold = Some((curv_r, local_r));
                        }
                    }
                }
            }
        }

        let rail_pt = p + into * face_reach;
        if let Some(rail_uv) = project_point_onto_surface_fast(face.surface(), rail_pt, uv)
            && matches!(face.contains_uv(rail_uv), Some(UvSide::Outside))
        {
            rail_outside_uv = true;
        }
    }

    if curves_toward_ball {
        let exact_sphere_plane_ok = ask.is_some_and(|a| !matches!(a.size, crate::Size::Chamfer(_)))
            && matches!(
                coaxial_plane_sphere_roll(
                    body,
                    info.edge,
                    info.faces,
                    info.is_convex,
                    info.footprint.r_eff_max,
                ),
                Some(Ok(_))
            );
        if !exact_sphere_plane_ok {
            flags.push(Gear1Flag::CurvedSupportReach {
                edge: info.edge,
                face: face_id,
            });
        }
    }

    if readable_stations == 0 {
        flags.push(Gear1Flag::UnreadGeometry {
            edge: info.edge,
            reason: UnreadReason::UnreadDihedralOrConvexity,
        });
    }

    // In-face edge curvature check: strictly `face_reach * k_in_face > 1 + 1e-6` flags swallowtail
    // / self-crossing risk while leaving exact `r == R` domes allowed. For curved edges without a
    // proved whole-edge curvature bound (e.g. ellipses with `face_reach * a / b^2 > 1` or general
    // NURBS), escalate conservatively as `UnprovedEdgeCurvature` rather than clearing from 5
    // samples.
    if max_in_face_edge_curvature.is_finite()
        && face_reach * max_in_face_edge_curvature > 1.0 + 1.0e-6
    {
        flags.push(Gear1Flag::TightEdgeCurvature {
            edge: info.edge,
            face: face_id,
            edge_in_face_curvature: max_in_face_edge_curvature,
            face_setback: face_reach,
        });
    } else if !edge_in_face_curvature_proved_clear(
        body,
        face,
        curve,
        face_reach,
        max_in_face_edge_curvature,
        res,
    ) {
        flags.push(Gear1Flag::UnprovedEdgeCurvature {
            edge: info.edge,
            face: face_id,
        });
    }

    // Support curvature fold check: only emit concrete `CurvatureFold` when local radius exceeds
    // 0.95 * local curvature radius at the same station; otherwise verify whole-edge fold freedom
    // analytically and escalate conservatively as `UnprovedSupportFold`.
    if let Some((min_curvature_radius, requested_r)) = confirmed_fold {
        flags.push(Gear1Flag::CurvatureFold {
            edge: info.edge,
            face: face_id,
            min_curvature_radius,
            requested_r,
        });
    } else if !support_fold_proved_clear(body, face, info, curve, res) {
        flags.push(Gear1Flag::UnprovedSupportFold {
            edge: info.edge,
            face: face_id,
        });
    }

    // Check proved lower-bound distance to ALL non-selected boundary edges of `face_id` that do
    // not share an end vertex with `info.edge` (outer far edges AND inner-loop hole/boss edges).
    let mut seen_edges: BTreeSet<EdgeId> = BTreeSet::new();
    let mut flagged_face_boundary = false;
    let mut fallback_corner_edge: Option<EdgeId> = None;
    let mut other_vertices: BTreeMap<VertexId, EdgeId> = BTreeMap::new();

    for u in face.uses() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let be = u.edge().id();
        if be == info.edge || !seen_edges.insert(be) || selected_set.contains(&be) {
            continue;
        }
        if body.edge_face_pair(be).is_some_and(|[fa, fb]| fa == fb) {
            // Periodic seam of the same smooth surface is internal, not a face boundary.
            continue;
        }
        let be_ends = u.edge().ends();
        for &v in &be_ends {
            if v != end_verts[0] && v != end_verts[1] {
                other_vertices.entry(v).or_insert(be);
            }
        }
        let shares_end = be_ends[0] == end_verts[0]
            || be_ends[0] == end_verts[1]
            || be_ends[1] == end_verts[0]
            || be_ends[1] == end_verts[1];
        if shares_end {
            fallback_corner_edge.get_or_insert(be);
            if shares_end_edge_encroaches(
                body, info.edge, be, end_verts, face_reach, res, budget, stop,
            )? {
                let is_smooth = is_smooth_seam(body, be, SMOOTH_G1_ANGLE_RAD);
                flags.push(Gear1Flag::BoundaryOverflow {
                    edge: info.edge,
                    face: face_id,
                    boundary_edge: be,
                    is_smooth_seam: is_smooth,
                    remaining_width: -res,
                });
                flagged_face_boundary = true;
            }
            continue;
        }

        let Some(mut edge_to_boundary_lb) = edge_to_edge_lower_bound(body, info.edge, be) else {
            flags.push(Gear1Flag::UnreadGeometry {
                edge: info.edge,
                reason: UnreadReason::MissingBounds,
            });
            flagged_face_boundary = true;
            continue;
        };
        if info.end_extension.has_extension() {
            if let Some((circ, ext_min, ext_max)) = extended_circle_interval(body, info) {
                let Some(ext_lb) =
                    circle_arc_to_edge_lower_bound(body, &circ, ext_min, ext_max, be)
                else {
                    flags.push(Gear1Flag::UnreadGeometry {
                        edge: info.edge,
                        reason: UnreadReason::MissingBounds,
                    });
                    flagged_face_boundary = true;
                    continue;
                };
                edge_to_boundary_lb = edge_to_boundary_lb.min(ext_lb);
            } else {
                for (t0, t1) in extended_tangent_tails(body, info) {
                    let Some(tail_lb) = segment_to_edge_lower_bound(body, t0, t1, be) else {
                        flags.push(Gear1Flag::UnreadGeometry {
                            edge: info.edge,
                            reason: UnreadReason::MissingBounds,
                        });
                        flagged_face_boundary = true;
                        break;
                    };
                    edge_to_boundary_lb = edge_to_boundary_lb.min(tail_lb);
                }
            }
        }
        let remaining = edge_to_boundary_lb - face_reach;
        // D190: strictly `< res` collapses; rail-outside-UV fallback is handled after the loop
        // only when no boundary edge itself is within `res`.
        if remaining < res {
            let is_smooth = is_smooth_seam(body, be, SMOOTH_G1_ANGLE_RAD);
            flags.push(Gear1Flag::BoundaryOverflow {
                edge: info.edge,
                face: face_id,
                boundary_edge: be,
                is_smooth_seam: is_smooth,
                remaining_width: remaining,
            });
            flagged_face_boundary = true;
        }
    }

    // Unconditionally check non-incident vertices of `face_id` (e.g. the opposite apex of a
    // 3-sided / triangular face where every other boundary edge shares a corner with `info.edge`).
    if !flagged_face_boundary {
        for (vid, incident_edge) in other_vertices {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let Some(v) = body.vertex(vid) else {
                continue;
            };
            let Some(dist_lb) = point_to_edge_lower_bound(body, info.edge, v.point()) else {
                flags.push(Gear1Flag::UnreadGeometry {
                    edge: info.edge,
                    reason: UnreadReason::MissingBounds,
                });
                flagged_face_boundary = true;
                break;
            };
            let remaining = dist_lb - face_reach;
            if remaining < res {
                let is_smooth = is_smooth_seam(body, incident_edge, SMOOTH_G1_ANGLE_RAD);
                flags.push(Gear1Flag::BoundaryOverflow {
                    edge: info.edge,
                    face: face_id,
                    boundary_edge: incident_edge,
                    is_smooth_seam: is_smooth,
                    remaining_width: remaining,
                });
                flagged_face_boundary = true;
                break;
            }
        }
    }

    // Unconditionally escalate if any sampled rail point fell outside `face`'s UV trim region
    // even when every other boundary edge shares an endpoint with `info.edge` (e.g. 3-sided face
    // or lens-shaped 2-edge face).
    if rail_outside_uv && !flagged_face_boundary {
        let be = fallback_corner_edge.unwrap_or(info.edge);
        let is_smooth = if be == info.edge {
            false
        } else {
            is_smooth_seam(body, be, SMOOTH_G1_ANGLE_RAD)
        };
        flags.push(Gear1Flag::BoundaryOverflow {
            edge: info.edge,
            face: face_id,
            boundary_edge: be,
            is_smooth_seam: is_smooth,
            remaining_width: -face_reach.max(res),
        });
    }

    Ok(())
}

/// Whole-edge analytic curvature-fold freedom proof for a support face.
///
/// Analytic surfaces (`Plane`, `Sphere`, `Cylinder`, `Cone`, `Torus`) and provably planar
/// `Surface::Nurbs` patches are proved fold-free across the entire face/edge without relying on
/// finite sample stations. Curved `Surface::Nurbs` and `Surface::Procedural` supports return
/// `false` so Gear 1 escalates conservatively instead of claiming `Clear` from 5 samples.
fn support_fold_proved_clear(
    body: &Brep,
    face: scx_brep::Face<'_>,
    info: &SelectedEdgeInfo,
    edge_curve: &Curve,
    res: f64,
) -> bool {
    let r_req = info.footprint.r_eff_max;
    let ball_side_sign = if info.is_convex { -1.0 } else { 1.0 };
    let surf_sign = surface_normal_to_outward_sign(body, face.id());

    let is_coaxial_circle = |origin: Point3, axis: Vec3, scale: f64| -> bool {
        let Curve::Circle(circ) = edge_curve else {
            return false;
        };
        let c_ax = circ.frame().z().as_vec();
        if c_ax.dot(axis).abs() < 1.0 - 1.0e-9 {
            return false;
        }
        let v = circ.frame().origin() - origin;
        let perp = (v - axis * v.dot(axis)).length();
        perp <= 1.0e-6 * scale.max(1.0)
    };

    match face.surface() {
        Surface::Plane(_) => true,
        Surface::Sphere(sp) => {
            let r = sp.radius().mm();
            let uv0 = Point2::new(0.0, 0.0);
            let rad = sp.point(uv0) - sp.frame().origin();
            let n_out = sp.normal(uv0).as_vec() * surf_sign;
            let bends_toward_ball = ball_side_sign * n_out.dot(rad) < 0.0;
            !bends_toward_ball || r_req < 0.95 * r
        }
        Surface::Cylinder(cy) => {
            let r = cy.radius().mm();
            let f = cy.frame();
            let ax = f.z().as_vec();
            let uv0 = Point2::new(0.0, 0.0);
            let v = cy.point(uv0) - f.origin();
            let rad = v - ax * v.dot(ax);
            let n_out = cy.normal(uv0).as_vec() * surf_sign;
            let bends_toward_ball = ball_side_sign * n_out.dot(rad) < 0.0;
            !bends_toward_ball || r_req < 0.95 * r || is_coaxial_circle(f.origin(), ax, r)
        }
        Surface::Cone(co) => {
            let f = co.frame();
            let ax = f.z().as_vec();
            let cos_half = fmath::cos(co.half_angle().abs()).max(1.0e-9);
            let Some(uvb) = face.uv_box() else {
                return false;
            };
            let v_lo = uvb.min().y;
            let v_hi = uvb.max().y;
            let rad_at = |v: f64| -> f64 {
                let dv = co.point(Point2::new(0.0, v)) - f.origin();
                (dv - ax * dv.dot(ax)).length()
            };
            let r_lo = rad_at(v_lo);
            let r_hi = rad_at(v_hi);
            let r_mid = rad_at(0.5 * (v_lo + v_hi));
            // Check whether cone bends away from the ball using an interior non-apex point.
            let v_test = if r_mid > 1.0e-9 {
                0.5 * (v_lo + v_hi)
            } else if r_lo > r_hi {
                v_lo
            } else {
                v_hi
            };
            let uv_test = Point2::new(0.0, v_test);
            let Some(n_surf) = co.normal(uv_test) else {
                return false;
            };
            let dv = co.point(uv_test) - f.origin();
            let rad = dv - ax * dv.dot(ax);
            let n_out = n_surf.as_vec() * surf_sign;
            let bends_toward_ball = ball_side_sign * n_out.dot(rad) < 0.0;
            if !bends_toward_ball || is_coaxial_circle(f.origin(), ax, r_lo.max(r_hi)) {
                return true;
            }
            // Linear cone radius can only dip below min(r_lo, r_hi) if the apex lies inside [v_lo, v_hi].
            let slope = co.slope_along_z();
            let apex_inside = if slope.abs() > 1.0e-12 {
                let h_apex = -co.radius().mm() / slope;
                let h_lo = (co.point(Point2::new(0.0, v_lo)) - f.origin()).dot(ax);
                let h_hi = (co.point(Point2::new(0.0, v_hi)) - f.origin()).dot(ax);
                h_apex >= h_lo.min(h_hi) - res && h_apex <= h_lo.max(h_hi) + res
            } else {
                false
            };
            let r_min = if apex_inside { 0.0 } else { r_lo.min(r_hi) };
            r_req < 0.95 * (r_min / cos_half)
        }
        Surface::Torus(to) => {
            let major = to.major().mm();
            let minor = to.minor().mm();
            if major <= minor + 1.0e-9 {
                return false;
            }
            let min_r_global = minor.min(major - minor);
            if r_req < 0.95 * min_r_global {
                return true;
            }
            let f = to.frame();
            is_coaxial_circle(f.origin(), f.z().as_vec(), major) && r_req < 0.95 * minor
        }
        Surface::Nurbs(n) => n.is_planar(res),
        Surface::Procedural(_) | _ => false,
    }
}

/// Certified whole-edge dihedral summary for a selected edge.
struct EdgeDihedralInfo {
    dihedral_mid: f64,
    dihedral_min: f64,
    dihedral_max: f64,
    is_convex: bool,
    is_proved_bounded: bool,
}

fn plane_normal_of_face(body: &Brep, face: scx_brep::Face<'_>, res: f64) -> Option<Vec3> {
    match face.surface() {
        Surface::Plane(pl) => Some(pl.frame().z().as_vec()),
        Surface::Nurbs(n) if n.is_planar(res) => face.uv_box().and_then(|uvb| {
            let mid_uv = Point2::new(
                0.5 * (uvb.min().x + uvb.max().x),
                0.5 * (uvb.min().y + uvb.max().y),
            );
            face_outward_normal(body, face.id(), mid_uv)
        }),
        _ => None,
    }
}

fn face_is_coaxial_with_circle(
    body: &Brep,
    face: scx_brep::Face<'_>,
    circ: &scx_curve::Circle,
    res: f64,
) -> bool {
    let c_ax = circ.frame().z().as_vec();
    let c_o = circ.frame().origin();
    let axis_matches = |origin: Point3, axis: Vec3, scale: f64| -> bool {
        if c_ax.dot(axis).abs() < 1.0 - 1.0e-9 {
            return false;
        }
        let v = c_o - origin;
        let perp = (v - axis * v.dot(axis)).length();
        perp <= 1.0e-6 * scale.max(1.0)
    };
    match face.surface() {
        Surface::Plane(pl) => pl.frame().z().as_vec().dot(c_ax).abs() >= 1.0 - 1.0e-9,
        Surface::Nurbs(n) if n.is_planar(res) => plane_normal_of_face(body, face, res)
            .is_some_and(|np| np.dot(c_ax).abs() >= 1.0 - 1.0e-9),
        Surface::Cylinder(cy) => axis_matches(
            cy.frame().origin(),
            cy.frame().z().as_vec(),
            cy.radius().mm(),
        ),
        Surface::Cone(co) => axis_matches(
            co.frame().origin(),
            co.frame().z().as_vec(),
            co.radius().mm().max(circ.radius().mm()),
        ),
        Surface::Torus(to) => axis_matches(
            to.frame().origin(),
            to.frame().z().as_vec(),
            to.major().mm(),
        ),
        Surface::Sphere(sp) => {
            let v = c_o - sp.frame().origin();
            let perp = (v - c_ax * v.dot(c_ax)).length();
            perp <= 1.0e-6 * sp.radius().mm().max(1.0)
        }
        _ => false,
    }
}

/// Whole-edge in-face edge curvature clearance proof (never clearing curved edges from 5 samples).
fn edge_in_face_curvature_proved_clear(
    body: &Brep,
    face: scx_brep::Face<'_>,
    curve: &Curve,
    face_reach: f64,
    max_sampled_k: f64,
    res: f64,
) -> bool {
    let line_tol = res.min(1.0e-7);
    match curve {
        Curve::Line(_) => true,
        Curve::Nurbs(nc) if nc.is_line(line_tol) => true,
        Curve::Circle(circ) => {
            let r = circ.radius().mm();
            if !r.is_finite() || r <= 1.0e-12 {
                return false;
            }
            if face_reach / r <= 1.0 + 1.0e-6 {
                return true;
            }
            face_is_coaxial_with_circle(body, face, circ, res)
                && max_sampled_k.is_finite()
                && face_reach * max_sampled_k <= 1.0 + 1.0e-6
        }
        Curve::Ellipse(el) => {
            let sx = el.semi_x().mm();
            let sy = el.semi_y().mm();
            let a = sx.max(sy);
            let b = sx.min(sy);
            if !a.is_finite() || !b.is_finite() || b <= 1.0e-12 {
                return false;
            }
            let k_max = a / (b * b);
            k_max.is_finite() && face_reach * k_max <= 1.0 + 1.0e-6
        }
        _ => false,
    }
}

/// Compute whole-edge dihedral bounds and certification for `edge` between `faces`.
///
/// Exact constant dihedral is certified only for straight lines between planar faces and circles
/// coaxial with both analytic/planar faces of revolution. Oblique plane-cylinder intersections
/// receive exact seam-invariant dihedral bounds `[asin(|n_p . a|), pi - asin(|n_p . a|)]`; all
/// other variable-dihedral edges are marked unproved so Gear 1 escalates conservatively.
fn dihedral_bounds_for_edge(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    res: f64,
) -> Option<EdgeDihedralInfo> {
    let (dihedral_mid, is_convex) = edge_dihedral_and_convexity(body, edge, faces)?;
    let e_view = body.edge(edge)?;
    let EdgeShape::Curve { curve, .. } = e_view.shape() else {
        return None;
    };
    let f0 = body.face(faces[0])?;
    let f1 = body.face(faces[1])?;
    let line_tol = res.min(1.0e-7);

    let is_straight = match curve {
        Curve::Line(_) => true,
        Curve::Nurbs(nc) => nc.is_line(line_tol),
        _ => false,
    };
    let p0 = plane_normal_of_face(body, f0, res);
    let p1 = plane_normal_of_face(body, f1, res);
    if is_straight && p0.is_some() && p1.is_some() {
        return Some(EdgeDihedralInfo {
            dihedral_mid,
            dihedral_min: dihedral_mid,
            dihedral_max: dihedral_mid,
            is_convex,
            is_proved_bounded: true,
        });
    }
    if let Curve::Circle(circ) = curve
        && face_is_coaxial_with_circle(body, f0, circ, res)
        && face_is_coaxial_with_circle(body, f1, circ, res)
    {
        return Some(EdgeDihedralInfo {
            dihedral_mid,
            dihedral_min: dihedral_mid,
            dihedral_max: dihedral_mid,
            is_convex,
            is_proved_bounded: true,
        });
    }
    // Exact seam-invariant dihedral envelope for an oblique plane cutting a cylinder:
    // n_p . n_c(phi) sweeps [-sin(psi), +sin(psi)] where cos(psi) = |n_p . cyl_axis|, so
    // theta(phi) = pi - acos(n_p . n_c) lies in [asin(|n_p . cyl_axis|), pi - asin(|n_p . cyl_axis|)].
    let cyl_plane_dot = match (f0.surface(), f1.surface(), p0, p1) {
        (Surface::Cylinder(cy), _, _, Some(np)) | (_, Surface::Cylinder(cy), Some(np), _) => {
            Some(np.dot(cy.frame().z().as_vec()).abs())
        }
        _ => None,
    };
    if let Some(abs_dot) = cyl_plane_dot
        && abs_dot.is_finite()
        && abs_dot > 1.0e-5
    {
        let theta_min = fmath::asin(abs_dot.min(1.0)).clamp(1.0e-5, 0.5 * PI);
        let theta_max = (PI - theta_min).clamp(0.5 * PI, PI - 1.0e-5);
        return Some(EdgeDihedralInfo {
            dihedral_mid,
            dihedral_min: theta_min.min(dihedral_mid),
            dihedral_max: theta_max.max(dihedral_mid),
            is_convex,
            is_proved_bounded: true,
        });
    }
    Some(EdgeDihedralInfo {
        dihedral_mid,
        dihedral_min: dihedral_mid,
        dihedral_max: dihedral_mid,
        is_convex,
        is_proved_bounded: false,
    })
}

/// Compute the local interior dihedral angle (radians, `0..PI`) and convexity (`true` = convex)
/// at the midpoint of `edge` between `faces`.
///
/// Returns `None` if the edge, its curve, its proved convexity (`Convex` or `Concave`), or either
/// support outward normal cannot be read — never guesses `(PI/2, true)`.
#[must_use]
pub fn edge_dihedral_and_convexity(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
) -> Option<(f64, bool)> {
    let e_view = body.edge(edge)?;
    let EdgeShape::Curve { interval, .. } = e_view.shape() else {
        return None;
    };
    let mid = interval.mid();

    let is_convex = match convex_at_param(body, edge, mid, SMOOTH_G1_ANGLE_RAD) {
        Ok(Convexity::Convex) => true,
        Ok(Convexity::Concave) => false,
        Ok(_) | Err(_) => {
            return None;
        }
    };

    let n0 = body
        .face(faces[0])
        .and_then(|f| f.uv_on_edge(edge, mid))
        .and_then(|uv| face_outward_normal(body, faces[0], uv))?;
    let n1 = body
        .face(faces[1])
        .and_then(|f| f.uv_on_edge(edge, mid))
        .and_then(|uv| face_outward_normal(body, faces[1], uv))?;

    let dot = n0.dot(n1).clamp(-1.0, 1.0);
    let dihedral = (PI - fmath::acos(dot)).clamp(1.0e-5, PI - 1.0e-5);
    dihedral.is_finite().then_some((dihedral, is_convex))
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
    let c0 = n_out.cross(t_edge_unit);
    let len = c0.length();
    if len <= 1.0e-12 {
        return Vec3::new(0.0, 0.0, 0.0);
    }
    let dir0 = Vec3::new(c0.x / len, c0.y / len, c0.z / len);
    let dir1 = Vec3::new(-dir0.x, -dir0.y, -dir0.z);

    if let Some(uv) = face.uv_on_edge(edge, t) {
        let step = face.bounding_box().map_or(1.0e-3, |b| {
            let d = (b.max() - b.min()).length();
            (d * 1.0e-3).clamp(1.0e-5, 0.1)
        });
        // When `t` sits at or near an open edge endpoint, shift the test point slightly inward
        // along the edge toward its midpoint so the probe does not straddle a perpendicular
        // end boundary (which can round to `UvSide::Outside` far from the origin).
        let along_inward =
            face.uses()
                .find(|u| u.edge().id() == edge)
                .and_then(|u| match u.geom() {
                    scx_brep::UseGeom::Pcurve { interval, .. } => {
                        let span = interval.max() - interval.min();
                        if span.abs() <= 1.0e-12 {
                            return None;
                        }
                        let tau = (t - interval.min()) / span;
                        if tau <= 0.05 {
                            Some(t_edge_unit)
                        } else if tau >= 0.95 {
                            Some(Vec3::new(-t_edge_unit.x, -t_edge_unit.y, -t_edge_unit.z))
                        } else {
                            None
                        }
                    }
                    scx_brep::UseGeom::Point(_) => None,
                });
        let probe_uv = |dir: Vec3| -> Option<Point2> {
            let disp = match along_inward {
                Some(inw) => dir * step + inw * step,
                None => dir * step,
            };
            if let Some(raw) = tangent_uv_step_unclamped(face.surface(), uv, disp) {
                if let Surface::Nurbs(n) = face.surface() {
                    let dom = n.domain();
                    let span_u = (dom.max().x - dom.min().x).abs();
                    let span_v = (dom.max().y - dom.min().y).abs();
                    let tol = 1.0e-12 * (1.0 + span_u.max(span_v));
                    if raw.x < dom.min().x - tol
                        || raw.x > dom.max().x + tol
                        || raw.y < dom.min().y - tol
                        || raw.y > dom.max().y + tol
                    {
                        // Strictly outside the NURBS patch domain: definitely not inward.
                        return None;
                    }
                    return Some(Point2::new(
                        raw.x.clamp(dom.min().x, dom.max().x),
                        raw.y.clamp(dom.min().y, dom.max().y),
                    ));
                }
                return Some(raw);
            }
            let p = face.surface().point(uv);
            project_point_onto_surface_fast(face.surface(), p + disp, uv)
        };
        let in0 = probe_uv(dir0)
            .and_then(|u| face.contains_uv(u))
            .is_some_and(|s| !matches!(s, UvSide::Outside));
        let in1 = probe_uv(dir1)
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

/// Unclamped first-order UV step `(du, dv)` matching a small 3D tangent displacement `disp` on
/// `surface` at `uv`, solving `(su, sv) · (du, dv) = disp` locally without world-origin arithmetic.
#[must_use]
pub fn tangent_uv_step_unclamped(surface: &Surface, uv: Point2, disp: Vec3) -> Option<Point2> {
    let jet = surface.jet::<1>(uv, ABOVE);
    let su = jet.get(1, 0)?;
    let sv = jet.get(0, 1)?;
    let a = su.dot(su);
    let b = su.dot(sv);
    let c = sv.dot(sv);
    let det = a * c - b * b;
    if !det.is_finite() || det.abs() <= 1.0e-20 {
        return None;
    }
    let rhs_u = disp.dot(su);
    let rhs_v = disp.dot(sv);
    let du = (c * rhs_u - b * rhs_v) / det;
    let dv = (a * rhs_v - b * rhs_u) / det;
    if !du.is_finite() || !dv.is_finite() {
        return None;
    }
    Some(Point2::new(uv.x + du, uv.y + dv))
}

/// First-order UV step `(du, dv)` matching a small 3D tangent displacement `disp` on `surface`
/// at `uv`, clamped to the knot domain for bounded `Surface::Nurbs`.
#[must_use]
pub fn tangent_uv_step(surface: &Surface, uv: Point2, disp: Vec3) -> Option<Point2> {
    let raw = tangent_uv_step_unclamped(surface, uv, disp)?;
    if let Surface::Nurbs(n) = surface {
        let dom = n.domain();
        Some(Point2::new(
            raw.x.clamp(dom.min().x, dom.max().x),
            raw.y.clamp(dom.min().y, dom.max().y),
        ))
    } else {
        Some(raw)
    }
}

/// Fast local projection of `p` onto `surface` near `seed_uv` via damped Gauss-Newton steps.
///
/// For bounded-domain `Surface::Nurbs`, clamps iterates to the exact knot domain so steps near
/// boundaries never diverge outside the valid parameter range.
#[must_use]
pub fn project_point_onto_surface_fast(
    surface: &Surface,
    p: Point3,
    seed_uv: Point2,
) -> Option<Point2> {
    let nurbs_dom = match surface {
        Surface::Nurbs(n) => Some(n.domain()),
        _ => None,
    };
    let clamp_uv = |q: Point2| -> Point2 {
        if let Some(dom) = nurbs_dom {
            Point2::new(
                q.x.clamp(dom.min().x, dom.max().x),
                q.y.clamp(dom.min().y, dom.max().y),
            )
        } else {
            q
        }
    };

    let coord_scale = p.x.abs().max(p.y.abs()).max(p.z.abs()).max(1.0);
    let tol_1d = 64.0 * f64::EPSILON * coord_scale;
    let r2_tol = 1.0e-18 + tol_1d * tol_1d;

    let mut uv = clamp_uv(seed_uv);
    for _ in 0..12 {
        let jet = surface.jet::<1>(uv, ABOVE);
        let jp = jet.point();
        let r = p - Point3::new(jp.x, jp.y, jp.z);
        let r2 = r.length_squared();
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
        let mut alpha = 1.0;
        let mut moved = false;
        for _ in 0..6 {
            let cand = clamp_uv(Point2::new(uv.x + alpha * du, uv.y + alpha * dv));
            let cp = surface.point(cand);
            let cr2 = (p - cp).length_squared();
            if cr2 <= r2 + r2_tol {
                let step2 = (cand.x - uv.x) * (cand.x - uv.x) + (cand.y - uv.y) * (cand.y - uv.y);
                uv = cand;
                moved = step2 > 1.0e-24;
                break;
            }
            alpha *= 0.5;
        }
        if !moved {
            break;
        }
    }
    (uv.x.is_finite() && uv.y.is_finite()).then_some(uv)
}

/// Proved lower bound on the minimum 3D Euclidean distance between edges `a` and `b`.
///
/// - Line-Line: exact 3D segment-to-segment distance.
/// - Circle-Circle: exact coaxial/parallel plane+radial lower bound combined with certified AABBs.
/// - Line-Curve: exact 3D segment-to-AABB distance against the curved edge's certified `bounding_box`.
/// - Curve-Curve: exact `f64` AABB-to-AABB distance between their certified `bounding_box`es.
///
/// Never relies on point sampling; returns `None` if a required curve or bounding box cannot be read.
#[must_use]
pub fn edge_to_edge_lower_bound(body: &Brep, a: EdgeId, b: EdgeId) -> Option<f64> {
    let ea = body.edge(a)?;
    let eb = body.edge(b)?;
    let base = match (line_segment_with_pad_of(ea), line_segment_with_pad_of(eb)) {
        (Some((a0, a1, pa)), Some((b0, b1, pb))) => {
            (segment_to_segment_distance(a0, a1, b0, b1) - pa - pb).max(0.0)
        }
        (Some((a0, a1, pa)), None) => {
            (segment_to_box_distance(a0, a1, &eb.bounding_box()?) - pa).max(0.0)
        }
        (None, Some((b0, b1, pb))) => {
            (segment_to_box_distance(b0, b1, &ea.bounding_box()?) - pb).max(0.0)
        }
        (None, None) => extent3d_to_extent3d_distance(&ea.bounding_box()?, &eb.bounding_box()?),
    };
    let mut lb = base;
    if let (
        EdgeShape::Curve {
            curve: ca,
            interval: ia,
        },
        EdgeShape::Curve {
            curve: cb,
            interval: ib,
        },
    ) = (ea.shape(), eb.shape())
    {
        match (ca, cb) {
            (Curve::Circle(cca), Curve::Circle(ccb)) => {
                if let Some(circ_lb) = circle_to_circle_lower_bound(cca, ccb) {
                    lb = lb.max(circ_lb);
                }
            }
            (Curve::Circle(cca), Curve::Line(lb_line)) => {
                let b0 = lb_line.point(ib.min());
                let b1 = lb_line.point(ib.max());
                if let Some(arc_lb) =
                    circle_arc_to_segment_lower_bound(cca, ia.min(), ia.max(), b0, b1)
                {
                    lb = lb.max(arc_lb);
                }
            }
            (Curve::Line(la_line), Curve::Circle(ccb)) => {
                let a0 = la_line.point(ia.min());
                let a1 = la_line.point(ia.max());
                if let Some(arc_lb) =
                    circle_arc_to_segment_lower_bound(ccb, ib.min(), ib.max(), a0, a1)
                {
                    lb = lb.max(arc_lb);
                }
            }
            (Curve::Circle(cca), other) => {
                if let Some(circ_lb) = curve_to_circle_lower_bound(other, ib.min(), ib.max(), cca) {
                    lb = lb.max(circ_lb);
                }
            }
            (other, Curve::Circle(ccb)) => {
                if let Some(circ_lb) = curve_to_circle_lower_bound(other, ia.min(), ia.max(), ccb) {
                    lb = lb.max(circ_lb);
                }
            }
            _ => {}
        }
    } else if let (
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        },
        EdgeShape::Collapsed,
    ) = (ea.shape(), eb.shape())
        && let Some(v) = body.vertex(eb.ends()[0])
    {
        lb = lb.max(point_to_circle_distance(v.point(), c));
    } else if let (
        EdgeShape::Collapsed,
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        },
    ) = (ea.shape(), eb.shape())
        && let Some(v) = body.vertex(ea.ends()[0])
    {
        lb = lb.max(point_to_circle_distance(v.point(), c));
    }
    Some(lb)
}

/// Exact 3D Euclidean distance from point `p` to the full circle `c` (1-Lipschitz in `p`,
/// rotation- and translation-invariant).
fn point_to_circle_distance(p: Point3, c: &scx_curve::Circle) -> f64 {
    let o = c.frame().origin();
    let n = c.frame().z().as_vec();
    let r = c.radius().mm();
    let v = p - o;
    let d_ax = v.dot(n);
    let r_p = (v - n * d_ax).length();
    fmath::hypot(d_ax, (r_p - r).abs())
}

/// Exact O(1), rotation- and translation-invariant 3D Euclidean distance from point `p` to the
/// finite circular arc `c([t0, t1])`.
#[must_use]
pub(crate) fn point_to_circle_arc_distance(
    p: Point3,
    c: &scx_curve::Circle,
    t0: f64,
    t1: f64,
) -> f64 {
    let r = c.radius().mm();
    let span = t1 - t0;
    let tau = 2.0 * PI;
    if !r.is_finite() || r <= 1.0e-12 || span >= tau - 1.0e-12 {
        return point_to_circle_distance(p, c);
    }
    let o = c.frame().origin();
    let u_x = (c.point(0.0) - o) * (1.0 / r);
    let u_y = (c.point(0.5 * PI) - o) * (1.0 / r);
    let v = p - o;
    let vx = v.dot(u_x);
    let vy = v.dot(u_y);
    if fmath::hypot(vx, vy) <= 1.0e-15 {
        return point_to_circle_distance(p, c);
    }
    let phi = fmath::atan2(vy, vx);
    let rel = (phi - t0).rem_euclid(tau);
    if rel <= span + 1.0e-12 {
        point_to_circle_distance(p, c)
    } else {
        p.distance(c.point(t0)).min(p.distance(c.point(t1)))
    }
}

/// Proved, rotation- and translation-invariant lower bound on the minimum 3D Euclidean distance
/// between the finite circular arc `circ([t0, t1])` and the 3D segment `[s0, s1]`, via
/// best-first 1-Lipschitz branch-and-bound using the exact arc half-chord `2 R sin(dt / 4)`.
#[must_use]
pub(crate) fn circle_arc_to_segment_lower_bound(
    circ: &scx_curve::Circle,
    t0: f64,
    t1: f64,
    s0: Point3,
    s1: Point3,
) -> Option<f64> {
    let r = circ.radius().mm();
    if !t0.is_finite() || !t1.is_finite() || t1 < t0 || !r.is_finite() || r <= 0.0 {
        return None;
    }
    let eval = |a: f64, b: f64| -> Option<(f64, f64)> {
        let mid_t = 0.5 * (a + b);
        let mid_p = circ.point(mid_t);
        let ub = point_to_segment_distance(mid_p, s0, s1);
        let dt = (b - a).abs();
        let half_rad = if dt >= 2.0 * PI {
            2.0 * r
        } else {
            2.0 * r * fmath::sin(0.25 * dt)
        };
        let lb = (ub - half_rad).max(0.0);
        (lb.is_finite() && ub.is_finite()).then_some((lb, ub))
    };
    let (init_lb, init_ub) = eval(t0, t1)?;
    let mut best_ub = init_ub
        .min(point_to_segment_distance(circ.point(t0), s0, s1))
        .min(point_to_segment_distance(circ.point(t1), s0, s1));
    let mut nodes: Vec<(f64, f64, f64)> = Vec::with_capacity(96);
    nodes.push((init_lb, t0, t1));
    for _ in 0..96 {
        let Some((min_idx, &(cur_lb, a, b))) = nodes
            .iter()
            .enumerate()
            .min_by(|(_, x), (_, y)| x.0.total_cmp(&y.0))
        else {
            break;
        };
        if best_ub - cur_lb <= 1.0e-5 || (b - a).abs() <= 1.0e-12 {
            return Some(cur_lb);
        }
        nodes.swap_remove(min_idx);
        let m = 0.5 * (a + b);
        for (sa, sb) in [(a, m), (m, b)] {
            let Some((lb, ub)) = eval(sa, sb) else {
                return Some(cur_lb);
            };
            if ub < best_ub {
                best_ub = ub;
            }
            if lb < best_ub {
                nodes.push((lb, sa, sb));
            }
        }
    }
    let final_lb = nodes.iter().map(|n| n.0).fold(best_ub, f64::min).max(0.0);
    final_lb.is_finite().then_some(final_lb)
}

/// Proved, rotation- and translation-invariant lower bound on the minimum 3D Euclidean distance
/// between a curve restricted to `[a0, b0]` and the full circle `circ`, using best-first
/// 1-Lipschitz branch-and-bound over certified `curve.enclose_over(a, b)` boxes (or exact line
/// sub-segments).
fn curve_to_circle_lower_bound(
    curve: &Curve,
    a0: f64,
    b0: f64,
    circ: &scx_curve::Circle,
) -> Option<f64> {
    if !a0.is_finite() || !b0.is_finite() || b0 < a0 {
        return None;
    }

    let eval_interval = |a: f64, b: f64| -> Option<(f64, f64)> {
        let mid_t = 0.5 * (a + b);
        let mid_p = curve.point(mid_t);
        let ub = point_to_circle_distance(mid_p, circ);
        if !ub.is_finite() {
            return None;
        }
        let (center, half_rad) = if let Curve::Line(_) = curve {
            let pa = curve.point(a);
            let pb = curve.point(b);
            (mid_p, 0.5 * (pb - pa).length())
        } else {
            let enc = curve.enclose_over(a, b);
            let lo = Point3::new(enc.x.lo, enc.y.lo, enc.z.lo);
            let hi = Point3::new(enc.x.hi, enc.y.hi, enc.z.hi);
            let c = Point3::new(
                0.5 * (lo.x + hi.x),
                0.5 * (lo.y + hi.y),
                0.5 * (lo.z + hi.z),
            );
            let h = 0.5 * (hi - lo).length();
            (c, h)
        };
        if !half_rad.is_finite() {
            return None;
        }
        let lb = (point_to_circle_distance(center, circ) - half_rad).max(0.0);
        lb.is_finite().then_some((lb, ub))
    };

    let (init_lb, init_ub) = eval_interval(a0, b0)?;
    let mut best_ub = init_ub;
    let mut nodes: Vec<(f64, f64, f64)> = Vec::with_capacity(96);
    nodes.push((init_lb, a0, b0));

    for _ in 0..96 {
        let Some((min_idx, &(cur_lb, a, b))) = nodes
            .iter()
            .enumerate()
            .min_by(|(_, x), (_, y)| x.0.total_cmp(&y.0))
        else {
            break;
        };
        if best_ub - cur_lb <= 1.0e-5 || (b - a).abs() <= 1.0e-12 {
            return Some(cur_lb);
        }
        nodes.swap_remove(min_idx);
        let m = 0.5 * (a + b);
        for (sa, sb) in [(a, m), (m, b)] {
            let Some((lb, ub)) = eval_interval(sa, sb) else {
                return Some(cur_lb);
            };
            if ub < best_ub {
                best_ub = ub;
            }
            if lb < best_ub {
                nodes.push((lb, sa, sb));
            }
        }
    }

    let final_lb = nodes.iter().map(|n| n.0).fold(best_ub, f64::min).max(0.0);
    final_lb.is_finite().then_some(final_lb)
}

/// Proved lower bound on the minimum 3D Euclidean distance between two circles (exact for
/// concentric/coaxial and parallel circles, rotation- and translation-invariant).
fn circle_to_circle_lower_bound(ca: &scx_curve::Circle, cb: &scx_curve::Circle) -> Option<f64> {
    let oa = ca.frame().origin();
    let ob = cb.frame().origin();
    let na = ca.frame().z().as_vec();
    let nb = cb.frame().z().as_vec();
    let ra = ca.radius().mm();
    let rb = cb.radius().mm();
    let d_centers = (ob - oa).length();
    let mut lb = (d_centers - ra - rb)
        .max((ra - rb).abs() - d_centers)
        .max(0.0);
    let dot = na.dot(nb).abs().min(1.0);
    if dot >= 1.0 - 1.0e-12 {
        // Parallel (or near-parallel) circle planes: orthogonal axial and in-plane radial
        // separation, minus certified tilt error `rb * sin(theta)` so slight normal tilt never
        // overestimates the lower bound.
        let v = ob - oa;
        let d_ax = v.dot(na);
        let d_rad_o = (v - na * d_ax).length();
        let d_rad_lb = (d_rad_o - ra - rb).max((ra - rb).abs() - d_rad_o).max(0.0);
        let tilt_err = rb * (1.0 - dot * dot).max(0.0).sqrt()
            + 64.0 * f64::EPSILON * (ra + rb + d_centers).max(1.0);
        lb = lb.max((fmath::hypot(d_ax, d_rad_lb) - tilt_err).max(0.0));
    }
    lb.is_finite().then_some(lb)
}

/// Proved lower bound on the minimum 3D Euclidean distance from `edge` to face `face_id`,
/// combining certified AABB bounds with exact analytic/hull surface lower bounds.
#[must_use]
pub fn edge_to_face_lower_bound(body: &Brep, edge: EdgeId, face_id: FaceId) -> Option<f64> {
    super::refine::obstacle_clearance_bounds(body, edge, face_id).map(|b| b.lower_bound)
}

/// Proved lower bound on the minimum 3D Euclidean distance from `edge` to axis-aligned box `fbox`.
///
/// - For `Curve::Line`: exact 3D segment-to-AABB distance.
/// - For curved edges: exact `f64` AABB-to-AABB distance against `edge.bounding_box()`.
#[must_use]
pub fn edge_to_box_lower_bound(body: &Brep, edge: EdgeId, fbox: &Extent3d) -> Option<f64> {
    let ev = body.edge(edge)?;
    if let Some((p0, p1)) = line_segment_of(ev) {
        return Some(segment_to_box_distance(p0, p1, fbox));
    }
    let mut lb = extent3d_to_extent3d_distance(&ev.bounding_box()?, fbox);
    if let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = ev.shape()
    {
        let lo = fbox.min();
        let hi = fbox.max();
        let center = Point3::new(
            0.5 * (lo.x + hi.x),
            0.5 * (lo.y + hi.y),
            0.5 * (lo.z + hi.z),
        );
        let half_diag = 0.5 * (hi - lo).length();
        let circ_lb = (point_to_circle_arc_distance(center, c, interval.min(), interval.max())
            - half_diag)
            .max(0.0);
        if circ_lb.is_finite() {
            lb = lb.max(circ_lb);
        }
    }
    Some(lb)
}

/// Proved lower bound on the minimum 3D Euclidean distance from point `p` to `edge`.
#[must_use]
pub fn point_to_edge_lower_bound(body: &Brep, edge: EdgeId, p: Point3) -> Option<f64> {
    let ev = body.edge(edge)?;
    if let Some((p0, p1)) = line_segment_of(ev) {
        return Some(point_to_segment_distance(p, p0, p1));
    }
    let b = ev.bounding_box()?;
    let mut lb = point_to_box_distance(p, &b);
    if let EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = ev.shape()
    {
        lb = lb.max(point_to_circle_arc_distance(
            p,
            c,
            interval.min(),
            interval.max(),
        ));
    }
    Some(lb)
}

/// Continuous interval branch-and-bound check deciding whether a boundary edge `be` that shares
/// one or both end vertices with `blend_edge` can encroach into the interior strip of `blend_edge`
/// within `face_reach + res` (e.g. a 3-sided triangular face or a cubic Bézier side that curves
/// back toward the picked edge between sample stations).
///
/// Clean perpendicular or obtuse straight end edges — including single-shared-end straight edges
/// and both-ends-shared chord/diameter edges of arcs spanning `<= pi` — return `Ok(false)` in O(1)
/// without false positives; any edge whose clearance cannot be continuously proved returns `Ok(true)`.
#[allow(clippy::too_many_arguments)]
fn shares_end_edge_encroaches(
    body: &Brep,
    blend_edge: EdgeId,
    be: EdgeId,
    end_verts: [VertexId; 2],
    face_reach: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;

    let (Some(ev), Some(bv)) = (body.edge(blend_edge), body.edge(be)) else {
        return Ok(true);
    };
    let (
        EdgeShape::Curve {
            curve: e_curve,
            interval: e_ivl,
        },
        EdgeShape::Curve {
            curve: b_curve,
            interval: b_ivl,
        },
    ) = (ev.shape(), bv.shape())
    else {
        return Ok(true);
    };

    let is_straight_blend = matches!(e_curve, Curve::Line(_));
    let blend_enc = (!is_straight_blend).then(|| e_curve.enclose_over(e_ivl.min(), e_ivl.max()));

    let b_ends = bv.ends();
    let mut shared_ends: Vec<(Point3, Vec3, bool)> = Vec::with_capacity(2);
    let e0 = e_curve.point(e_ivl.min());
    let e1 = e_curve.point(e_ivl.max());
    for &sv in &end_verts {
        if b_ends[0] != sv && b_ends[1] != sv {
            continue;
        }
        let Some(vp) = body.vertex(sv).map(scx_brep::Vertex::point) else {
            return Ok(true);
        };
        let at_min = vp.distance(e0) <= vp.distance(e1);
        let t_at = if at_min { e_ivl.min() } else { e_ivl.max() };
        let jet = e_curve.jet::<1>(t_at, Approach::Above);
        let d1 = jet.d[0];
        let d1_len = d1.length();
        if !d1_len.is_finite() || d1_len <= 1.0e-12 {
            return Ok(true);
        }
        let sign = if at_min { 1.0 } else { -1.0 };
        let u_in = Vec3::new(
            sign * d1.x / d1_len,
            sign * d1.y / d1_len,
            sign * d1.z / d1_len,
        );
        // Proved half-space check: does the entire `blend_edge` lie in `(p - vp) · u_in >= -res`?
        // Always true for straight lines, and true for circular arcs of sweep <= pi (e.g. half-disc).
        let blend_on_pos_side = if is_straight_blend {
            true
        } else if let Curve::Circle(circ) = e_curve {
            let sweep = (e_ivl.max() - e_ivl.min()).abs();
            // For any circular arc of sweep <= pi, every point on the arc lies on the `u_in`
            // side of the end-tangent hyperplane at either endpoint (exact, rotation-invariant).
            let _ = circ;
            sweep <= PI + 1.0e-9
        } else if let Some(enc) = blend_enc {
            let cx = 0.5 * (enc.x.lo + enc.x.hi);
            let cy = 0.5 * (enc.y.lo + enc.y.hi);
            let cz = 0.5 * (enc.z.lo + enc.z.hi);
            let hx = 0.5 * (enc.x.hi - enc.x.lo).abs();
            let hy = 0.5 * (enc.y.hi - enc.y.lo).abs();
            let hz = 0.5 * (enc.z.hi - enc.z.lo).abs();
            let min_dot = (Point3::new(cx, cy, cz) - vp).dot(u_in)
                - (hx * u_in.x.abs() + hy * u_in.y.abs() + hz * u_in.z.abs());
            min_dot >= -res
        } else {
            false
        };
        if shared_ends
            .iter()
            .all(|(p, _, _)| p.distance(vp) > res.max(1.0e-9))
        {
            shared_ends.push((vp, u_in, blend_on_pos_side));
        }
    }
    if shared_ends.is_empty() {
        return Ok(true);
    }

    // O(1) fast proof for straight perpendicular/obtuse end edges (including straight NURBS
    // twins and half-disc diameters) lying entirely behind a proved end plane.
    let line_pad = match b_curve {
        Curve::Line(_) => Some(0.0),
        Curve::Nurbs(nc) if nc.is_line(res * 0.25) => Some(res * 0.25),
        _ => None,
    };
    if let Some(pad) = line_pad {
        let q0 = b_curve.point(b_ivl.min());
        let q1 = b_curve.point(b_ivl.max());
        for &(vp, u_in, blend_on_pos_side) in &shared_ends {
            if blend_on_pos_side {
                let s_max = (q0 - vp).dot(u_in).max((q1 - vp).dot(u_in));
                if s_max + pad <= res {
                    return Ok(false);
                }
            }
        }
    }

    // Adaptive interval branch-and-bound over `be`'s parameter domain using certified
    // `b_curve.enclose_over(a, b)` boxes.
    let mut stack: Vec<(f64, f64, u32)> = Vec::with_capacity(32);
    stack.push((b_ivl.min(), b_ivl.max(), 0));
    let threshold = face_reach + res;
    let max_depth = 12_u32;

    while let Some((a, b, depth)) = stack.pop() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;

        let enc = b_curve.enclose_over(a, b);
        let lo = Point3::new(enc.x.lo, enc.y.lo, enc.z.lo);
        let hi = Point3::new(enc.x.hi, enc.y.hi, enc.z.hi);
        let Some(enc_box) = Extent3d::from_corners(lo, hi) else {
            return Ok(true);
        };

        // 1. Proved safe: every point in `[a, b]` is >= `face_reach + res` from `blend_edge`.
        let Some(d_edge_lb) = edge_to_box_lower_bound(body, blend_edge, &enc_box) else {
            return Ok(true);
        };
        if d_edge_lb >= threshold {
            continue;
        }

        // 2. Proved safe: entire sub-interval sits within `res` of a shared corner vertex or
        //    behind a proved end-tangent hyperplane.
        let mut inside_shared_corner = false;
        let mut behind_end_plane = false;
        let c = Point3::new(
            0.5 * (lo.x + hi.x),
            0.5 * (lo.y + hi.y),
            0.5 * (lo.z + hi.z),
        );
        let hx = 0.5 * (hi.x - lo.x).abs();
        let hy = 0.5 * (hi.y - lo.y).abs();
        let hz = 0.5 * (hi.z - lo.z).abs();
        for &(vp, u_in, blend_on_pos_side) in &shared_ends {
            let max_dx = (lo.x - vp.x).abs().max((hi.x - vp.x).abs());
            let max_dy = (lo.y - vp.y).abs().max((hi.y - vp.y).abs());
            let max_dz = (lo.z - vp.z).abs().max((hi.z - vp.z).abs());
            let d_corner_ub = (max_dx * max_dx + max_dy * max_dy + max_dz * max_dz).sqrt();
            if d_corner_ub <= res * 2.0 {
                inside_shared_corner = true;
                break;
            }
            if blend_on_pos_side {
                let s_ub =
                    (c - vp).dot(u_in) + hx * u_in.x.abs() + hy * u_in.y.abs() + hz * u_in.z.abs();
                if s_ub <= res {
                    behind_end_plane = true;
                    break;
                }
            }
        }
        if inside_shared_corner || behind_end_plane {
            continue;
        }

        // 3. Early confirmed encroachment witness at midpoint of `[a, b]`.
        let mid = 0.5 * (a + b);
        let pm = b_curve.point(mid);
        if let Some(dm) = point_to_edge_lower_bound(body, blend_edge, pm)
            && dm < threshold
        {
            let away_from_corners = shared_ends.iter().all(|&(vp, u_in, blend_on_pos_side)| {
                pm.distance(vp) > res * 4.0
                    && (!blend_on_pos_side || (pm - vp).dot(u_in) > res * 4.0)
            });
            if away_from_corners {
                return Ok(true);
            }
        }

        // 4. Subdivide until proved clear or max depth reached (fail conservative -> escalate).
        if depth >= max_depth || (b - a).abs() <= 1.0e-12 {
            return Ok(true);
        }
        stack.push((mid, b, depth + 1));
        stack.push((a, mid, depth + 1));
    }

    Ok(false)
}

fn line_segment_of(ev: scx_brep::Edge<'_>) -> Option<(Point3, Point3)> {
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = ev.shape()
    else {
        return None;
    };
    Some((line.point(interval.min()), line.point(interval.max())))
}

/// Certified straight-segment enclosure `(p0, p1, pad)` for `Curve::Line` (`pad = 0`) and
/// provably linear `Curve::Nurbs` (`pad = 1e-7`), keeping lower bounds rotation-invariant.
fn line_segment_with_pad_of(ev: scx_brep::Edge<'_>) -> Option<(Point3, Point3, f64)> {
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return None;
    };
    match curve {
        Curve::Line(line) => Some((line.point(interval.min()), line.point(interval.max()), 0.0)),
        Curve::Nurbs(nc) if nc.is_line(1.0e-7) => Some((
            curve.point(interval.min()),
            curve.point(interval.max()),
            1.0e-7,
        )),
        _ => None,
    }
}

/// Exact Euclidean distance from point `p` to closed line segment `[a, b]`.
#[must_use]
pub fn point_to_segment_distance(p: Point3, a: Point3, b: Point3) -> f64 {
    let ab = b - a;
    let d2 = ab.length_squared();
    if d2 <= 1.0e-24 {
        return (p - a).length();
    }
    let t = ((p - a).dot(ab) / d2).clamp(0.0, 1.0);
    (p - (a + ab * t)).length()
}

/// Exact `f64` Euclidean distance from point `p` to axis-aligned box `b`.
#[must_use]
pub fn point_to_box_distance(p: Point3, b: &Extent3d) -> f64 {
    let lo = b.min();
    let hi = b.max();
    let dx = axis_point_gap(p.x, lo.x, hi.x);
    let dy = axis_point_gap(p.y, lo.y, hi.y);
    let dz = axis_point_gap(p.z, lo.z, hi.z);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Exact `f64` minimum Euclidean distance between two axis-aligned boxes.
#[must_use]
pub fn extent3d_to_extent3d_distance(a: &Extent3d, b: &Extent3d) -> f64 {
    let alo = a.min();
    let ahi = a.max();
    let blo = b.min();
    let bhi = b.max();
    let dx = axis_interval_gap(alo.x, ahi.x, blo.x, bhi.x);
    let dy = axis_interval_gap(alo.y, ahi.y, blo.y, bhi.y);
    let dz = axis_interval_gap(alo.z, ahi.z, blo.z, bhi.z);
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Exact `f64` minimum Euclidean distance between 3D closed segment `[p0, p1]` and axis-aligned
/// box `b`.
///
/// The squared distance `f(t) = sum_i max(0, lo_i - p_i(t), p_i(t) - hi_i)^2` on `t in [0, 1]`
/// is convex and piecewise quadratic with breakpoints only where `p_i(t)` crosses `lo_i` or
/// `hi_i` (at most 6 interior breakpoints). Evaluating the closed-form quadratic minimizer on
/// every subinterval between consecutive sorted breakpoints yields the exact global minimum.
#[must_use]
pub fn segment_to_box_distance(p0: Point3, p1: Point3, b: &Extent3d) -> f64 {
    let lo = b.min();
    let hi = b.max();
    let d = p1 - p0;
    let axes = [
        (p0.x, d.x, lo.x, hi.x),
        (p0.y, d.y, lo.y, hi.y),
        (p0.z, d.z, lo.z, hi.z),
    ];

    let mut breaks = [0.0_f64, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
    let mut n = 2_usize;
    for &(p_a, d_a, lo_a, hi_a) in &axes {
        if d_a.abs() > 1.0e-18 {
            for bound in [lo_a, hi_a] {
                let t = (bound - p_a) / d_a;
                if t > 0.0
                    && t < 1.0
                    && let Some(slot) = breaks.get_mut(n)
                {
                    *slot = t;
                    n += 1;
                }
            }
        }
    }
    let slice = breaks.get_mut(..n).unwrap_or(&mut []);
    slice.sort_by(f64::total_cmp);

    let eval_sq = |t: f64| -> f64 {
        let x = p0.x + d.x * t;
        let y = p0.y + d.y * t;
        let z = p0.z + d.z * t;
        let gx = axis_point_gap(x, lo.x, hi.x);
        let gy = axis_point_gap(y, lo.y, hi.y);
        let gz = axis_point_gap(z, lo.z, hi.z);
        gx * gx + gy * gy + gz * gz
    };

    let mut best_sq = eval_sq(0.0).min(eval_sq(1.0));
    for win in slice.windows(2) {
        let (Some(&t0), Some(&t1)) = (win.first(), win.get(1)) else {
            continue;
        };
        best_sq = best_sq.min(eval_sq(t0)).min(eval_sq(t1));
        if t1 - t0 <= 1.0e-15 {
            continue;
        }
        let tm = 0.5 * (t0 + t1);
        // Active axes outside `[lo, hi]` on `(t0, t1)` have constant sign; minimize the resulting
        // pure quadratic `sum_{active} (p0_i + d_i t - bound_i)^2`.
        let mut qa = 0.0_f64;
        let mut qb = 0.0_f64;
        for &(p_a, d_a, lo_a, hi_a) in &axes {
            let pm = p_a + d_a * tm;
            let bound = if pm < lo_a {
                Some(lo_a)
            } else if pm > hi_a {
                Some(hi_a)
            } else {
                None
            };
            if let Some(bnd) = bound {
                qa += d_a * d_a;
                qb += (p_a - bnd) * d_a;
            }
        }
        if qa > 1.0e-24 {
            let t_star = (-qb / qa).clamp(t0, t1);
            best_sq = best_sq.min(eval_sq(t_star));
        }
    }
    best_sq.max(0.0).sqrt()
}

/// Minimum Euclidean distance (proved lower bound) between two 3D closed segments `[a0, a1]` and
/// `[b0, b1]`.
///
/// Exact whenever the angle between segments is `> 1e-6` rad or exactly `0`; for near-parallel
/// segments with `0 < sin(angle) <= 1e-6`, returns the proved lower bound
/// `max(0, min_endpoint_dist - max(|a1 - a0|, |b1 - b0|) * sin(angle))` so nearly parallel
/// crossing segments can never overstate their true separation.
#[must_use]
pub fn segment_to_segment_distance(a0: Point3, a1: Point3, b0: Point3, b1: Point3) -> f64 {
    let u = a1 - a0;
    let v = b1 - b0;
    let w = a0 - b0;
    let a = u.dot(u);
    let b = u.dot(v);
    let c = v.dot(v);
    if a <= 1.0e-30 {
        return point_to_segment_distance(a0, b0, b1);
    }
    if c <= 1.0e-30 {
        return point_to_segment_distance(b0, a0, a1);
    }
    let len_a = a.sqrt();
    let len_b = c.sqrt();
    let cross_len = u.cross(v).length();
    let sin_angle = (cross_len / (len_a * len_b)).clamp(0.0, 1.0);
    if sin_angle <= 1.0e-6 {
        let ep_min = point_to_segment_distance(a0, b0, b1)
            .min(point_to_segment_distance(a1, b0, b1))
            .min(point_to_segment_distance(b0, a0, a1))
            .min(point_to_segment_distance(b1, a0, a1));
        return (ep_min - len_a.max(len_b) * sin_angle).max(0.0);
    }

    let d = u.dot(w);
    let e = v.dot(w);
    let denom = cross_len * cross_len;

    let (mut sc, mut s_denom) = (b * e - c * d, denom);
    let mut tc = a * e - b * d;
    let mut t_denom = denom;
    if sc < 0.0 {
        sc = 0.0;
        tc = e;
        t_denom = c;
    } else if sc > s_denom {
        sc = s_denom;
        tc = e + b;
        t_denom = c;
    }

    if tc < 0.0 {
        tc = 0.0;
        if -d < 0.0 {
            sc = 0.0;
        } else if -d > a {
            sc = s_denom;
        } else {
            sc = -d;
            s_denom = a;
        }
    } else if tc > t_denom {
        tc = t_denom;
        if (-d + b) < 0.0 {
            sc = 0.0;
        } else if (-d + b) > a {
            sc = s_denom;
        } else {
            sc = -d + b;
            s_denom = a;
        }
    }

    let s = if s_denom.abs() <= 1.0e-24 {
        0.0
    } else {
        (sc / s_denom).clamp(0.0, 1.0)
    };
    let t = if t_denom.abs() <= 1.0e-24 {
        0.0
    } else {
        (tc / t_denom).clamp(0.0, 1.0)
    };
    let dp = w + u * s - v * t;
    dp.length()
}

/// Exact rolling-ball contact geometry for a circular edge coaxial with a planar face and a
/// spherical face.
#[derive(Debug, Clone, Copy)]
pub(crate) struct CoaxialPlaneSphereRoll {
    pub sphere_face: FaceId,
    pub sphere_center: Point3,
    pub sphere_radius: f64,
    /// `+1.0` when the sphere's outward normal points away from `sphere_center`, `-1.0` when toward.
    pub sphere_sign: f64,
    /// `-1.0` for a convex edge (ball inside solid), `+1.0` for a concave edge (ball outside).
    pub ball_side_sign: f64,
    /// Unit axis from the cut plane toward the rolling ball (`ball_side_sign * n_plane_out`).
    pub axis: Vec3,
    /// Signed height of the cut plane along `axis` relative to `sphere_center`.
    pub h: f64,
    /// Ball-center radial offset from `axis` through `sphere_center`.
    pub rho_b: f64,
    /// Ball-center signed axial height `h + ball_r` along `axis` relative to `sphere_center`.
    pub z_b: f64,
    /// Rim circle radius `sqrt(R^2 - h^2)`.
    pub rho_rim: f64,
    /// Rolling ball radius `r`.
    pub ball_r: f64,
    /// Exact contact setback along the flat plane (`|rho_rim - rho_b|`).
    pub plane_setback: f64,
    /// Exact Euclidean chord setback from the rim to the sphere contact circle.
    pub sphere_chord_setback: f64,
}

impl CoaxialPlaneSphereRoll {
    /// True iff 3D point `q` lies inside the exact swept rolling-ball crescent between the cut
    /// plane, the sphere, and the rolling ball arc of radius `ball_r`.
    pub(crate) fn contains_point(&self, q: Point3, tol: f64) -> bool {
        let rel = q - self.sphere_center;
        let z = rel.dot(self.axis);
        let rho = (rel - self.axis * z).length();
        // 1. Active side of the cut plane (`z >= h`).
        if z < self.h - tol {
            return false;
        }
        // 2. Active side of the sphere (`r_q <= R` for solid sphere convex rim / cavity concave rim).
        let r_q = fmath::hypot(rho, z);
        if self.ball_side_sign * self.sphere_sign * (r_q - self.sphere_radius) < -tol {
            return false;
        }
        // 3. Rim side of the plane contact ray (`rho` between `rho_b` and `rho_rim`).
        let rho_dir = if self.rho_rim >= self.rho_b {
            1.0
        } else {
            -1.0
        };
        if (rho - self.rho_b) * rho_dir < -tol {
            return false;
        }
        // 4. Rim side of the sphere contact ray from `C_b = (rho_b, z_b)` to `K_sph`.
        let r_b = fmath::hypot(self.rho_b, self.z_b).max(1.0);
        let rim_cross = (self.rho_rim - self.rho_b) * self.z_b - (self.h - self.z_b) * self.rho_b;
        let rim_sign = if rim_cross >= 0.0 { 1.0 } else { -1.0 };
        let q_cross = (rho - self.rho_b) * self.z_b - (z - self.z_b) * self.rho_b;
        if rim_sign * q_cross < -tol * r_b {
            return false;
        }
        // 5. Outside the uncut rolling-ball core.
        fmath::hypot(rho - self.rho_b, z - self.z_b) >= self.ball_r - tol
    }
}

/// Exact rolling-ball reach for a coaxial `Plane + Sphere` circular rim.
///
/// Returns:
/// - `None` if the edge is not a coaxial `Plane + Sphere` circular rim;
/// - `Some(Ok(roll))` with exact plane and sphere contact setbacks when the ball fits;
/// - `Some(Err(sphere_face))` when the requested radius `ball_r` cannot fit between the sphere
///   and the plane (e.g. `R - r <= |h + r|`).
pub(crate) fn coaxial_plane_sphere_roll(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    is_convex: bool,
    ball_r: f64,
) -> Option<Result<CoaxialPlaneSphereRoll, FaceId>> {
    if !ball_r.is_finite() || ball_r <= 1.0e-12 {
        return None;
    }
    let e_view = body.edge(edge)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(circ),
        ..
    } = e_view.shape()
    else {
        return None;
    };
    let f0 = body.face(faces[0])?;
    let f1 = body.face(faces[1])?;
    let res = body.resolution().zone().mm().max(1.0e-5);
    if !face_is_coaxial_with_circle(body, f0, circ, res)
        || !face_is_coaxial_with_circle(body, f1, circ, res)
    {
        return None;
    }
    let (sphere_face, sp, plane_face, plane_f) = match (f0.surface(), f1.surface()) {
        (Surface::Sphere(sp), _) if plane_normal_of_face(body, f1, res).is_some() => {
            (faces[0], sp, faces[1], f1)
        }
        (_, Surface::Sphere(sp)) if plane_normal_of_face(body, f0, res).is_some() => {
            (faces[1], sp, faces[0], f0)
        }
        _ => return None,
    };

    let r_sph = sp.radius().mm();
    if !r_sph.is_finite() || r_sph <= 1.0e-9 {
        return Some(Err(sphere_face));
    }
    let sphere_center = sp.frame().origin();
    let uv0 = Point2::new(0.0, 0.0);
    let rad0 = sp.point(uv0) - sphere_center;
    let sp_n_out = sp.normal(uv0).as_vec() * surface_normal_to_outward_sign(body, sphere_face);
    let sphere_sign = if sp_n_out.dot(rad0) >= 0.0 { 1.0 } else { -1.0 };

    let n_plane_out = match plane_f.surface() {
        Surface::Plane(pl) => {
            pl.frame().z().as_vec() * surface_normal_to_outward_sign(body, plane_face)
        }
        _ => plane_normal_of_face(body, plane_f, res)?,
    };
    let n_len = n_plane_out.length();
    if !n_len.is_finite() || n_len <= 1.0e-12 {
        return Some(Err(sphere_face));
    }
    let n_plane_unit = n_plane_out * (1.0 / n_len);
    let ball_side_sign = if is_convex { -1.0 } else { 1.0 };
    let axis = n_plane_unit * ball_side_sign;

    let h = (circ.frame().origin() - sphere_center).dot(axis);
    let r_b = r_sph + sphere_sign * ball_side_sign * ball_r;
    let z_b = h + ball_r;
    let rho_b_sq = r_b * r_b - z_b * z_b;
    if !r_b.is_finite() || r_b <= 1.0e-9 || !rho_b_sq.is_finite() || rho_b_sq <= 1.0e-12 {
        return Some(Err(sphere_face));
    }
    let rho_b = rho_b_sq.sqrt();
    let rho_rim = (r_sph * r_sph - h * h).max(0.0).sqrt();
    let plane_setback = (rho_rim - rho_b).abs();
    let rho_k = (r_sph / r_b) * rho_b;
    let z_k = (r_sph / r_b) * z_b;
    let sphere_chord_setback = fmath::hypot(rho_rim - rho_k, z_k - h);

    Some(Ok(CoaxialPlaneSphereRoll {
        sphere_face,
        sphere_center,
        sphere_radius: r_sph,
        sphere_sign,
        ball_side_sign,
        axis,
        h,
        rho_b,
        z_b,
        rho_rim,
        ball_r,
        plane_setback,
        sphere_chord_setback,
    }))
}

/// Proved lower-bound Euclidean distance between two selected edges including any outward-leaning
/// end run-on extensions along their support faces.
pub(crate) fn extended_edge_to_edge_lower_bound(
    body: &Brep,
    ea: &SelectedEdgeInfo,
    eb: &SelectedEdgeInfo,
) -> Option<f64> {
    if ea.end_extension.is_unbounded() || eb.end_extension.is_unbounded() {
        return Some(0.0);
    }
    let ext_line = |info: &SelectedEdgeInfo| -> Option<(Point3, Point3)> {
        let (p0, p1) = body.edge(info.edge).and_then(line_segment_of)?;
        let d = p1 - p0;
        let len = d.length();
        if !len.is_finite() || len <= 1.0e-12 {
            return Some((p0, p1));
        }
        let t = d * (1.0 / len);
        Some((
            p0 - t * info.end_extension.start.run_on,
            p1 + t * info.end_extension.end.run_on,
        ))
    };
    if let (Some((a0, a1)), Some((b0, b1))) = (ext_line(ea), ext_line(eb)) {
        return Some(segment_to_segment_distance(a0, a1, b0, b1));
    }
    let base = edge_to_edge_lower_bound(body, ea.edge, eb.edge)?;
    let ext_a = ea
        .end_extension
        .start
        .run_on
        .max(ea.end_extension.end.run_on);
    let ext_b = eb
        .end_extension
        .start
        .run_on
        .max(eb.end_extension.end.run_on);
    Some((base - ext_a - ext_b).max(0.0))
}

fn axis_point_gap(v: f64, lo: f64, hi: f64) -> f64 {
    if v < lo {
        lo - v
    } else if v > hi {
        v - hi
    } else {
        0.0
    }
}

fn axis_interval_gap(alo: f64, ahi: f64, blo: f64, bhi: f64) -> f64 {
    if ahi < blo {
        blo - ahi
    } else if bhi < alo {
        alo - bhi
    } else {
        0.0
    }
}

/// Estimate minimum 3D distance between two edges by sampling stations along both curves.
#[must_use]
pub fn estimate_edge_to_edge_distance(body: &Brep, a: EdgeId, b: EdgeId) -> f64 {
    if let Some((a0, a1)) = body.edge(a).and_then(line_segment_of)
        && let Some((b0, b1)) = body.edge(b).and_then(line_segment_of)
    {
        return segment_to_segment_distance(a0, a1, b0, b1);
    }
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

/// Maximum projection `(q - vp) · dir` over all points `q` in axis-aligned box `ext`, clamped `>= 0`.
fn box_projection_past(ext: &Extent3d, vp: Point3, dir: Vec3) -> f64 {
    let lo = ext.min();
    let hi = ext.max();
    let corner = Point3::new(
        if dir.x >= 0.0 { hi.x } else { lo.x },
        if dir.y >= 0.0 { hi.y } else { lo.y },
        if dir.z >= 0.0 { hi.z } else { lo.z },
    );
    let d = (corner - vp).dot(dir);
    if d.is_finite() { d.max(0.0) } else { 0.0 }
}

/// Compute outward-leaning end extensions for both ends (`interval.min()`, `interval.max()`) of a
/// selected edge, accounting for smooth continuation onto another picked edge, face-specific
/// setbacks (rounds and chamfers), compound-angle flat end faces, exact circular-arc continuation,
/// and curved/grazing end faces.
///
/// Walks only edges incident to each end vertex (never scanning whole faces), charging `budget`
/// and polling `stop`.
///
/// # Errors
///
/// Returns [`InsertError::Exhausted`] if `budget` runs out or [`InsertError::Stopped`] if
/// `stop` is triggered.
#[allow(clippy::too_many_arguments)]
pub fn compute_edge_end_extension(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    is_convex: bool,
    footprint: FootprintRange,
    is_chamfer: bool,
    selected_set: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<EdgeEndExtension, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let Some(ev) = body.edge(edge) else {
        return Ok(EdgeEndExtension::ZERO);
    };
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return Ok(EdgeEndExtension::ZERO);
    };
    let [v0, v1] = ev.ends();
    if v0 == v1 {
        // Closed edge (e.g. full circle) has no terminal end faces.
        return Ok(EdgeEndExtension::ZERO);
    }
    let p_min = curve.point(interval.min());
    let p_max = curve.point(interval.max());
    let (v_start, v_end) = match (body.vertex(v0), body.vertex(v1)) {
        (Some(va), Some(vb)) => {
            if va.point().distance(p_min) <= vb.point().distance(p_min) {
                (v0, v1)
            } else {
                (v1, v0)
            }
        }
        _ => return Ok(EdgeEndExtension::ZERO),
    };
    let Some(t_min_unit) = curve_tangent_unit(curve, interval.min()) else {
        return Ok(EdgeEndExtension::ZERO);
    };
    let Some(t_max_unit) = curve_tangent_unit(curve, interval.max()) else {
        return Ok(EdgeEndExtension::ZERO);
    };
    let out_start = Vec3::new(-t_min_unit.x, -t_min_unit.y, -t_min_unit.z);
    let out_end = t_max_unit;

    let start = compute_single_end_extension(
        body,
        edge,
        curve,
        faces,
        is_convex,
        footprint,
        is_chamfer,
        interval.min(),
        -1.0,
        t_min_unit,
        out_start,
        v_start,
        p_min,
        selected_set,
        budget,
        stop,
    )?;
    let end = compute_single_end_extension(
        body,
        edge,
        curve,
        faces,
        is_convex,
        footprint,
        is_chamfer,
        interval.max(),
        1.0,
        t_max_unit,
        out_end,
        v_end,
        p_max,
        selected_set,
        budget,
        stop,
    )?;
    Ok(EdgeEndExtension { start, end })
}

/// Exact angular run-on (in radians) past `t_at` moving in parameter direction `dt_sign`
/// (`-1.0` at `interval.min()`, `+1.0` at `interval.max()`) along `circ` until the cross-section
/// envelope bounded by `wedge_corners` clears the flat end plane `(q - vp) · n_end = 0`.
///
/// Returns `(theta_ext, unbounded)`: if the circle stays within the envelope of the end plane for
/// `>= PI` or never exits the plane, returns `(conservative_theta, true)`.
fn circle_plane_angular_run_on(
    circ: &scx_curve::Circle,
    t_at: f64,
    dt_sign: f64,
    vp: Point3,
    n_end: Vec3,
    wedge_corners: &[Vec3],
) -> (f64, bool) {
    let o = circ.frame().origin();
    let r = circ.radius().mm();
    if !r.is_finite() || r <= 1.0e-12 {
        return (0.0, true);
    }
    let u_x = (circ.point(0.0) - o) * (1.0 / r);
    let u_y = (circ.point(0.5 * PI) - o) * (1.0 / r);
    let rot_axis = u_x.cross(u_y);
    let ax_len = rot_axis.length();
    if !ax_len.is_finite() || ax_len <= 1.0e-12 {
        return (0.0, true);
    }
    let rot_axis = Vec3::new(
        rot_axis.x / ax_len,
        rot_axis.y / ax_len,
        rot_axis.z / ax_len,
    );

    let n_ax = n_end.dot(rot_axis).abs();
    let n_rad = (n_end - rot_axis * n_end.dot(rot_axis)).length();
    let mut m_exact = 0.0_f64;
    for &vc in wedge_corners {
        let vc_ax = vc.dot(rot_axis).abs();
        let vc_rad = (vc - rot_axis * vc.dot(rot_axis)).length();
        m_exact = m_exact.max(vc_rad * n_rad + vc_ax * n_ax);
    }

    let c_0 = (o - vp).dot(n_end);
    let c_x = r * u_x.dot(n_end);
    let c_y = r * u_y.dot(n_end);
    let amp = fmath::hypot(c_x, c_y);
    if !amp.is_finite() || amp <= 1.0e-12 {
        return if c_0 <= m_exact {
            (PI, true)
        } else {
            (0.0, false)
        };
    }
    let rhs = (m_exact - c_0) / amp;
    if rhs >= 1.0 - 1.0e-9 {
        // Circle never reaches `+m_exact` past the end plane (tangent or enclosed).
        return (PI, true);
    }
    if rhs <= -1.0 {
        return (0.0, false);
    }
    let phi = fmath::atan2(c_y, c_x);
    let alpha = fmath::acos(rhs);
    let tau = 2.0 * PI;
    let mut best_theta = f64::INFINITY;
    for t_cross in [phi + alpha, phi - alpha] {
        // Derivative of `c_0 + amp * cos(t - phi)` along `dt_sign`:
        let deriv = -dt_sign * amp * fmath::sin(t_cross - phi);
        if deriv <= 1.0e-12 {
            continue;
        }
        let step = (dt_sign * (t_cross - t_at)).rem_euclid(tau);
        if step > 1.0e-12 && step < best_theta {
            best_theta = step;
        }
    }
    if !best_theta.is_finite() || best_theta >= PI {
        (PI, true)
    } else {
        (best_theta, false)
    }
}

#[allow(clippy::too_many_arguments)]
fn compute_single_end_extension(
    body: &Brep,
    edge: EdgeId,
    edge_curve: &Curve,
    faces: [FaceId; 2],
    is_convex: bool,
    footprint: FootprintRange,
    is_chamfer: bool,
    t_at: f64,
    dt_sign: f64,
    t_unit: Vec3,
    out_t: Vec3,
    v_id: VertexId,
    vp: Point3,
    selected_set: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SingleEndExtension, InsertError> {
    stop.check().map_err(|_| InsertError::Stopped)?;
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let Some(v_view) = body.vertex(v_id) else {
        return Ok(SingleEndExtension::ZERO);
    };

    // 0. Check in O(vertex degree) whether another picked edge leaves `v_id` smoothly
    //    (G1-tangent along `+out_t`, e.g. a rounded-corner plate rim where lines meet corner
    //    arcs). When the blend continues smoothly onto another picked edge, there is no end-cap
    //    run-on past `v_id`.
    let smooth_cos = fmath::cos(SMOOTH_G1_ANGLE_RAD);
    let mut end_faces: BTreeSet<FaceId> = BTreeSet::new();
    let mut support_inc_edges: Vec<(EdgeId, usize)> = Vec::new();
    let mut seen_inc: BTreeSet<EdgeId> = BTreeSet::new();

    for inc_edge in v_view.edges() {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let inc_id = inc_edge.id();
        if inc_id == edge || !seen_inc.insert(inc_id) {
            continue;
        }
        let mut bounds_f0 = false;
        let mut bounds_f1 = false;
        for fin in inc_edge.fins() {
            if fin.face == faces[0] {
                bounds_f0 = true;
            } else if fin.face == faces[1] {
                bounds_f1 = true;
            } else {
                end_faces.insert(fin.face);
            }
        }

        if selected_set.contains(&inc_id)
            && let EdgeShape::Curve {
                curve: next_curve,
                interval: next_ivl,
            } = inc_edge.shape()
        {
            let p0 = next_curve.point(next_ivl.min());
            let p1 = next_curve.point(next_ivl.max());
            let at_min = vp.distance(p0) <= vp.distance(p1);
            let tb = if at_min {
                next_ivl.min()
            } else {
                next_ivl.max()
            };
            let sign = if at_min { 1.0 } else { -1.0 };
            if let Some(raw_t) = curve_tangent_unit(next_curve, tb) {
                let d_next = Vec3::new(sign * raw_t.x, sign * raw_t.y, sign * raw_t.z);
                if d_next.dot(out_t) >= smooth_cos {
                    return Ok(SingleEndExtension::ZERO);
                }
            }
        }

        if body.edge_face_pair(inc_id).is_some_and(|[fa, fb]| fa == fb) {
            continue;
        }
        if bounds_f0 {
            support_inc_edges.push((inc_id, 0));
        }
        if bounds_f1 {
            support_inc_edges.push((inc_id, 1));
        }
    }

    let mut run_on = 0.0_f64;
    let mut circle_angle_run_on = 0.0_f64;
    let mut unbounded = false;

    // 1. Evaluate support face normals and inward directions at `t_at`.
    let mut sup_normals = [None::<Vec3>; 2];
    let mut sup_intos = [None::<Vec3>; 2];
    for (s_idx, &fid) in faces.iter().enumerate() {
        let Some(f_view) = body.face(fid) else {
            continue;
        };
        let Some(uv) = f_view.uv_on_edge(edge, t_at) else {
            continue;
        };
        let Some(n_out) = face_outward_normal(body, fid, uv) else {
            continue;
        };
        let in_dir = into_face_direction(f_view, edge, t_at, n_out, t_unit);
        if let Some(slot) = sup_normals.get_mut(s_idx) {
            *slot = Some(n_out);
        }
        if let Some(slot) = sup_intos.get_mut(s_idx)
            && in_dir.length() > 1.0e-9
        {
            *slot = Some(in_dir);
        }
    }

    let res = body.resolution().zone().mm().max(1.0e-5);
    let line_tol = res.min(1.0e-7);

    // Check only the O(vertex degree) support-face boundary edges incident to `v_id`.
    for (be_id, s_idx) in support_inc_edges {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Some(in_dir) = sup_intos.get(s_idx).copied().flatten() else {
            continue;
        };
        let Some(be_view) = body.edge(be_id) else {
            continue;
        };
        let EdgeShape::Curve {
            curve: b_curve,
            interval: b_ivl,
        } = be_view.shape()
        else {
            continue;
        };
        let p0 = b_curve.point(b_ivl.min());
        let p1 = b_curve.point(b_ivl.max());
        let at_min = vp.distance(p0) <= vp.distance(p1);
        let tb = if at_min { b_ivl.min() } else { b_ivl.max() };
        let sign = if at_min { 1.0 } else { -1.0 };
        let Some(raw_t) = curve_tangent_unit(b_curve, tb) else {
            continue;
        };
        let d_b = Vec3::new(sign * raw_t.x, sign * raw_t.y, sign * raw_t.z);
        let out_comp = d_b.dot(out_t);
        let in_comp = d_b.dot(in_dir);
        let box_ext = be_view
            .bounding_box()
            .map_or(0.0, |b| box_projection_past(&b, vp, out_t));
        let Some(support_face) = faces.get(s_idx).copied() else {
            continue;
        };
        let w_s = footprint.setback_for_face(support_face, faces);

        let is_straight_line = match b_curve {
            Curve::Line(_) => true,
            Curve::Nurbs(nc) => nc.is_line(line_tol),
            _ => false,
        };
        if is_straight_line {
            if out_comp > 1.0e-9 {
                if in_comp > 1.0e-6 {
                    let linear_ext = w_s * (out_comp / in_comp);
                    if linear_ext.is_finite() && linear_ext > 0.0 {
                        run_on = run_on.max(linear_ext);
                    }
                } else {
                    unbounded = true;
                    run_on = run_on.max(box_ext);
                }
            }
        } else if box_ext > 1.0e-9 || out_comp > 1.0e-9 {
            unbounded = true;
            run_on = run_on.max(box_ext);
        }
    }

    // 2. Cross-section wedge corner vectors for exact compound-angle flat end-plane run-on.
    let mut wedge_corners: Vec<Vec3> = Vec::with_capacity(3);
    if let Some(in0) = sup_intos[0] {
        wedge_corners.push(in0 * footprint.face_setbacks[0]);
    }
    if let Some(in1) = sup_intos[1] {
        wedge_corners.push(in1 * footprint.face_setbacks[1]);
    }
    if !is_chamfer && let (Some(n0), Some(n1)) = (sup_normals[0], sup_normals[1]) {
        let denom = 1.0 + n0.dot(n1);
        if denom.is_finite() && denom > 1.0e-6 {
            let s = if is_convex { -1.0 } else { 1.0 };
            wedge_corners.push((n0 + n1) * (s * footprint.r_eff_max / denom));
        }
    }

    // 3. Inspect every non-support end face incident to `v_id`.
    let mut single_end_plane: Option<(Point3, Vec3)> = None;
    for &ef_id in &end_faces {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Some(ef) = body.face(ef_id) else {
            continue;
        };
        let ef_box_ext = ef
            .bounding_box()
            .map_or(0.0, |b| box_projection_past(&b, vp, out_t));
        let flat_end_normal = match ef.surface() {
            Surface::Plane(pl) => {
                let uv_ef = pl.invert(vp, None).foot().at;
                face_outward_normal(body, ef_id, uv_ef)
            }
            Surface::Nurbs(n) if n.is_planar(res) => ef.uv_box().and_then(|uvb| {
                let mid_uv = Point2::new(
                    0.5 * (uvb.min().x + uvb.max().x),
                    0.5 * (uvb.min().y + uvb.max().y),
                );
                face_outward_normal(body, ef_id, mid_uv)
            }),
            _ => None,
        };
        if let Some(n_end) = flat_end_normal {
            let denom = n_end.dot(out_t);
            if denom > 1.0e-6 {
                let mut plane_ext = 0.0_f64;
                for &vc in &wedge_corners {
                    let ext_k = -vc.dot(n_end) / denom;
                    if ext_k.is_finite() && ext_k > 1.0e-9 {
                        plane_ext = plane_ext.max(ext_k);
                    }
                }
                run_on = run_on.max(plane_ext);
                if let Curve::Circle(circ) = edge_curve
                    && (plane_ext > 0.0 || run_on > 0.0)
                {
                    let (theta_ext, circ_unbounded) =
                        circle_plane_angular_run_on(circ, t_at, dt_sign, vp, n_end, &wedge_corners);
                    circle_angle_run_on = circle_angle_run_on.max(theta_ext);
                    run_on = run_on.max(theta_ext * circ.radius().mm());
                    if circ_unbounded {
                        unbounded = true;
                    }
                }
                if end_faces.len() == 1 {
                    single_end_plane = Some((vp, n_end));
                }
            } else if ef_box_ext > 1.0e-9 {
                unbounded = true;
                run_on = run_on.max(ef_box_ext);
            }
        } else if ef_box_ext > 1.0e-9 {
            unbounded = true;
            run_on = run_on.max(ef_box_ext);
        }
    }

    // 4. For curved edges that lean outward:
    //    - Circle: ensure `circle_angle_run_on` covers at least `run_on / R` (capped at PI).
    //    - Any non-Line, non-Circle curve: mark `unbounded = true` conservatively.
    if run_on > 0.0 {
        match edge_curve {
            Curve::Line(_) => {}
            Curve::Nurbs(nc) if nc.is_line(line_tol) => {}
            Curve::Circle(circ) => {
                let r = circ.radius().mm();
                if r.is_finite() && r > 1.0e-12 {
                    circle_angle_run_on = circle_angle_run_on.max((run_on / r).min(PI));
                } else {
                    unbounded = true;
                }
            }
            _ => {
                unbounded = true;
            }
        }
    }

    let end_plane = if unbounded { None } else { single_end_plane };
    Ok(SingleEndExtension {
        run_on: if run_on.is_finite() {
            run_on.max(0.0)
        } else {
            0.0
        },
        circle_angle_run_on: if circle_angle_run_on.is_finite() {
            circle_angle_run_on.clamp(0.0, PI)
        } else {
            0.0
        },
        end_plane,
        unbounded,
    })
}

/// Extended circular parameter interval `(circle, ext_min, ext_max)` for a `Curve::Circle` edge
/// whose start and/or end leans outward. Returns `None` for non-circles or non-extending edges.
#[must_use]
pub fn extended_circle_interval(
    body: &Brep,
    info: &SelectedEdgeInfo,
) -> Option<(scx_curve::Circle, f64, f64)> {
    let ev = body.edge(info.edge)?;
    let EdgeShape::Curve {
        curve: Curve::Circle(circ),
        interval,
    } = ev.shape()
    else {
        return None;
    };
    let a_ext = info.end_extension.start.circle_angle_run_on;
    let b_ext = info.end_extension.end.circle_angle_run_on;
    if a_ext <= 0.0 && b_ext <= 0.0 {
        return None;
    }
    let ext_min = interval.min() - a_ext;
    let ext_max = interval.max() + b_ext;
    let max_span = 2.0 * PI;
    let (lo, hi) = if ext_max - ext_min > max_span {
        (interval.min(), interval.min() + max_span)
    } else {
        (ext_min, ext_max)
    };
    Some((*circ, lo, hi))
}

/// Outward tangent tail segments `(endpoint, extended_tip)` past each outward-leaning end of
/// `info.edge`. Empty for square/inward-leaning ends and closed edges.
#[must_use]
pub fn extended_tangent_tails(body: &Brep, info: &SelectedEdgeInfo) -> Vec<(Point3, Point3)> {
    let mut tails = Vec::new();
    if !info.end_extension.has_extension() {
        return tails;
    }
    let Some(ev) = body.edge(info.edge) else {
        return tails;
    };
    let EdgeShape::Curve { curve, interval } = ev.shape() else {
        return tails;
    };
    if info.end_extension.start.run_on > 0.0
        && let Some(t0) = curve_tangent_unit(curve, interval.min())
    {
        let p0 = curve.point(interval.min());
        let tip = p0 - t0 * info.end_extension.start.run_on;
        tails.push((p0, tip));
    }
    if info.end_extension.end.run_on > 0.0
        && let Some(t1) = curve_tangent_unit(curve, interval.max())
    {
        let p1 = curve.point(interval.max());
        let tip = p1 + t1 * info.end_extension.end.run_on;
        tails.push((p1, tip));
    }
    tails
}

/// Edge 3D bounding box extended to include any outward-leaning end continuation (exact arc
/// enclosure for `Curve::Circle`, tangent tails for `Curve::Line` / general curves).
#[must_use]
pub fn extended_edge_bounding_box(body: &Brep, info: &SelectedEdgeInfo) -> Option<Extent3d> {
    let ev = body.edge(info.edge)?;
    let eb = ev.bounding_box()?;
    if !info.end_extension.has_extension() {
        return Some(eb);
    }
    let mut lo = eb.min();
    let mut hi = eb.max();
    if let Some((circ, ext_min, ext_max)) = extended_circle_interval(body, info) {
        let enc = Curve::Circle(circ).enclose_over(ext_min, ext_max);
        lo = Point3::new(lo.x.min(enc.x.lo), lo.y.min(enc.y.lo), lo.z.min(enc.z.lo));
        hi = Point3::new(hi.x.max(enc.x.hi), hi.y.max(enc.y.hi), hi.z.max(enc.z.hi));
        return Extent3d::from_corners(lo, hi);
    }
    for (p0, p1) in extended_tangent_tails(body, info) {
        for p in [p0, p1] {
            lo = Point3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Point3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
    }
    Extent3d::from_corners(lo, hi)
}

/// Proved lower bound on the minimum 3D Euclidean distance between circular arc `circ` on
/// `[ext_min, ext_max]` and edge `be`.
#[must_use]
pub fn circle_arc_to_edge_lower_bound(
    body: &Brep,
    circ: &scx_curve::Circle,
    ext_min: f64,
    ext_max: f64,
    be: EdgeId,
) -> Option<f64> {
    let eb = body.edge(be)?;
    let enc = Curve::Circle(*circ).enclose_over(ext_min, ext_max);
    let arc_box = Extent3d::from_corners(
        Point3::new(enc.x.lo, enc.y.lo, enc.z.lo),
        Point3::new(enc.x.hi, enc.y.hi, enc.z.hi),
    )?;
    let mut lb = if let Some((b0, b1)) = line_segment_of(eb) {
        let box_lb = segment_to_box_distance(b0, b1, &arc_box);
        if let Some(arc_lb) = circle_arc_to_segment_lower_bound(circ, ext_min, ext_max, b0, b1) {
            box_lb.max(arc_lb)
        } else {
            box_lb
        }
    } else {
        extent3d_to_extent3d_distance(&arc_box, &eb.bounding_box()?)
    };
    if let EdgeShape::Curve {
        curve: b_curve,
        interval: b_ivl,
    } = eb.shape()
    {
        match b_curve {
            Curve::Circle(ccb) => {
                if let Some(circ_lb) = circle_to_circle_lower_bound(circ, ccb) {
                    lb = lb.max(circ_lb);
                }
            }
            Curve::Line(_) => {}
            other => {
                if let Some(circ_lb) =
                    curve_to_circle_lower_bound(other, b_ivl.min(), b_ivl.max(), circ)
                {
                    lb = lb.max(circ_lb);
                }
            }
        }
    }
    lb.is_finite().then_some(lb)
}

/// Proved lower bound on the minimum 3D Euclidean distance between 3D line segment `[p0, p1]` and
/// edge `be`.
#[must_use]
pub fn segment_to_edge_lower_bound(body: &Brep, p0: Point3, p1: Point3, be: EdgeId) -> Option<f64> {
    let eb = body.edge(be)?;
    if let Some((b0, b1)) = line_segment_of(eb) {
        return Some(segment_to_segment_distance(p0, p1, b0, b1));
    }
    let mut lb = segment_to_box_distance(p0, p1, &eb.bounding_box()?);
    if let EdgeShape::Curve {
        curve: Curve::Circle(circ),
        ..
    } = eb.shape()
        && let Some(circ_lb) = segment_to_circle_lower_bound(p0, p1, circ)
    {
        lb = lb.max(circ_lb);
    }
    Some(lb)
}

/// Proved 1-Lipschitz branch-and-bound lower bound between 3D segment `[p0, p1]` and `circ`.
fn segment_to_circle_lower_bound(p0: Point3, p1: Point3, circ: &scx_curve::Circle) -> Option<f64> {
    let eval = |u0: f64, u1: f64| -> Option<(f64, f64)> {
        let pa = p0 + (p1 - p0) * u0;
        let pb = p0 + (p1 - p0) * u1;
        let mid = Point3::new(
            0.5 * (pa.x + pb.x),
            0.5 * (pa.y + pb.y),
            0.5 * (pa.z + pb.z),
        );
        let ub = point_to_circle_distance(mid, circ);
        let half = 0.5 * (pb - pa).length();
        let lb = (ub - half).max(0.0);
        (lb.is_finite() && ub.is_finite()).then_some((lb, ub))
    };
    let (init_lb, init_ub) = eval(0.0, 1.0)?;
    let mut best_ub = init_ub;
    let mut nodes: Vec<(f64, f64, f64)> = Vec::with_capacity(64);
    nodes.push((init_lb, 0.0, 1.0));
    for _ in 0..64 {
        let Some((idx, &(cur_lb, a, b))) = nodes
            .iter()
            .enumerate()
            .min_by(|(_, x), (_, y)| x.0.total_cmp(&y.0))
        else {
            break;
        };
        if best_ub - cur_lb <= 1.0e-5 || (b - a).abs() <= 1.0e-12 {
            return Some(cur_lb);
        }
        nodes.swap_remove(idx);
        let m = 0.5 * (a + b);
        for (sa, sb) in [(a, m), (m, b)] {
            let Some((lb, ub)) = eval(sa, sb) else {
                return Some(cur_lb);
            };
            if ub < best_ub {
                best_ub = ub;
            }
            if lb < best_ub {
                nodes.push((lb, sa, sb));
            }
        }
    }
    let final_lb = nodes.iter().map(|n| n.0).fold(best_ub, f64::min).max(0.0);
    final_lb.is_finite().then_some(final_lb)
}

/// Proved lower bound on distance from `info.edge` (including any outward-leaning end
/// extensions) to `face_id`.
#[must_use]
pub fn extended_edge_to_face_lower_bound(
    body: &Brep,
    info: &SelectedEdgeInfo,
    face_id: FaceId,
) -> Option<f64> {
    super::refine::obstacle_clearance_bounds_extended(body, *info, face_id).map(|b| b.lower_bound)
}
