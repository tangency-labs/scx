// Written for solidcorex. Apache-2.0.
//! Narrow-band flat `#[repr(C)]` [`SpatialBandSnapshot`] construction (`D1`, `D4`, `D7`, `D10`).
//!
//! Classifies neighborhood B-Rep entities around flagged blend edges into the five
//! explicit Tier-3 roles (§4.1):
//! 1. [`SiteRole::PrimarySupport`] — initial left/right faces of each selected edge.
//! 2. [`SiteRole::SmoothContinuation`] — multi-hop BFS across unselected smooth ($G^1$) seams.
//! 3. [`SiteRole::HoldLineEdge`] — unselected sharp boundary edges ($\Delta\theta > \theta_{G^1}$).
//! 4. [`SiteRole::ExemptEndFace`] — unselected faces incident to terminal corner vertices.
//! 5. [`SiteRole::ForeignObstacle`] — non-incident bosses/walls within `2.5 * max(R_eff)`.
//!
//! Analytic surfaces encode directly into [`FlatAnalyticSite`]. `Surface::Nurbs` and
//! `Surface::Procedural` faces encode via chord-bounded [`FlatProxyTri`] meshes indexed
//! by a flat BVH (`ADR-01`: `[d - delta, d + delta]`).

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_algo::spatial::{
    AnalyticKind, FlatAnalyticSite, FlatProxyTri, SITE_FLAG_CONCAVE, SITE_FLAG_EDGE_1D,
    SITE_FLAG_HAS_PROXY_TRIS, SiteMeta, SiteRole, SpatialBandSnapshot, build_flat_bvh,
    f32_ulp_margin, f64_to_f32_down, f64_to_f32_up,
};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::{
    budget::{Budget, Stop},
    extent3d::Extent3d,
    fmath,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_surface::Surface;

use crate::InsertError;

use super::gear1::{
    SMOOTH_G1_ANGLE_RAD, SelectedEdgeInfo, face_uses_any_vertex, is_smooth_seam, sample_edge_points,
};

/// Maximum BFS hops across smooth ($G^1$) seams from a primary support face.
const MAX_SMOOTH_HOPS: usize = 8;

/// UV grid resolution per axis for chord-bounded proxy triangulation of NURBS/procedural faces.
const PROXY_GRID_N: usize = 6;

/// Polyline subdivision count for curved non-circle 1D hold-line edges.
const CURVED_HOLD_LINE_SEGS: usize = 12;

/// Reverse mapping from a dense `site_id` in [`SpatialBandSnapshot`] back to its B-Rep entity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SiteEntity {
    /// A B-Rep face site.
    Face(FaceId),
    /// A 1D B-Rep edge hold-line barrier site.
    Edge(EdgeId),
}

/// One smooth support group: a primary support face plus all smooth ($G^1$) continuation
/// faces reachable from it without crossing a sharp edge.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SmoothGroup {
    /// Group identifier stored in [`SiteMeta::group_id`].
    pub group_id: u32,
    /// Selected edge this support group belongs to.
    pub blend_edge: EdgeId,
    /// Primary support face directly incident to `blend_edge`.
    pub primary_face: FaceId,
    /// Ordered chain of smooth ($G^1$) continuation faces discovered via BFS, together with
    /// the smooth seam edge crossed to reach each continuation face.
    pub continuations: Vec<(FaceId, EdgeId)>,
    /// Unselected sharp boundary edges bounding this support group (Mode B hold-line candidates).
    pub sharp_boundaries: Vec<(EdgeId, FaceId)>,
}

/// Complete Tier-3 narrow-band scene pairing the GPU-ready [`SpatialBandSnapshot`] with
/// CPU B-Rep provenance tables.
#[derive(Debug, Clone)]
pub struct Tier3Scene {
    /// Flat `#[repr(C)]` `SoA` snapshot uploaded to any [`scx_algo::spatial::SpatialSiteOracle`].
    pub snapshot: SpatialBandSnapshot,
    /// Reverse lookup `site_id -> SiteEntity`.
    pub site_entities: Vec<SiteEntity>,
    /// Forward lookup `FaceId -> site_id`.
    pub face_sites: BTreeMap<FaceId, u32>,
    /// Forward lookup `EdgeId -> site_id` (for 1D hold-line sites).
    pub edge_sites: BTreeMap<EdgeId, u32>,
    /// Smooth support groups built around each flagged edge.
    pub smooth_groups: Vec<SmoothGroup>,
    /// Terminal incident end-cap faces exempted from empty-sphere gouge pruning.
    pub exempt_end_faces: BTreeSet<FaceId>,
    /// Non-incident foreign obstacle faces included in the `2.5 * max(R_eff)` band.
    pub foreign_obstacles: Vec<FaceId>,
    /// Selected edges represented in this snapshot.
    pub selected_edges: Vec<SelectedEdgeInfo>,
}

/// Build a narrow-band [`Tier3Scene`] covering `~2.5 * max(R_eff)` around `selected_edges`.
///
/// # Errors
///
/// Returns [`InsertError::Exhausted`] if `budget` is exceeded or [`InsertError::Stopped`] if
/// `stop` is triggered during snapshot construction.
pub fn build_tier3_scene(
    body: &Brep,
    selected_edges: &[SelectedEdgeInfo],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Tier3Scene, InsertError> {
    let selected_set: BTreeSet<EdgeId> = selected_edges.iter().map(|e| e.edge).collect();
    let max_r_eff = selected_edges
        .iter()
        .map(|e| e.footprint.r_eff_max.max(e.footprint.setback_reach))
        .fold(0.0_f64, f64::max)
        .max(body.resolution().zone().mm() * 10.0);
    let band_radius = 2.5 * max_r_eff;

    // 1. Collect active band boxes and terminal vertices of selected edges.
    let mut active_band_boxes: Vec<[f32; 6]> = Vec::new();
    let mut root_lo = [f64::INFINITY; 3];
    let mut root_hi = [f64::NEG_INFINITY; 3];
    let mut vert_valence: BTreeMap<VertexId, usize> = BTreeMap::new();

    for info in selected_edges {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if let Some(e_view) = body.edge(info.edge) {
            for v in e_view.ends() {
                *vert_valence.entry(v).or_insert(0) += 1;
            }
            if let Some(eb) = e_view.bounding_box()
                && let Some(grown) = eb.expanded(band_radius)
            {
                let lo = grown.min();
                let hi = grown.max();
                active_band_boxes.push([
                    f64_to_f32_down(lo.x),
                    f64_to_f32_down(lo.y),
                    f64_to_f32_down(lo.z),
                    f64_to_f32_up(hi.x),
                    f64_to_f32_up(hi.y),
                    f64_to_f32_up(hi.z),
                ]);
                expand_minmax(&mut root_lo, &mut root_hi, lo, hi);
            }
        }
    }

    // Terminal vertices (valence == 1 among selected edges) define exempt end-cap faces (§4.1 role 4).
    let terminal_verts: BTreeSet<VertexId> = vert_valence
        .iter()
        .filter_map(|(&v, &deg)| (deg == 1).then_some(v))
        .collect();

    let mut primary_face_set: BTreeSet<FaceId> = BTreeSet::new();
    for info in selected_edges {
        primary_face_set.insert(info.faces[0]);
        primary_face_set.insert(info.faces[1]);
    }

    // 2. Discover smooth G1 continuation chains and sharp 1D hold-line boundaries per primary face.
    let mut smooth_groups: Vec<SmoothGroup> = Vec::new();
    let mut continuation_faces: BTreeMap<FaceId, (u32, SelectedEdgeInfo)> = BTreeMap::new();
    let mut hold_line_edges: BTreeMap<EdgeId, SelectedEdgeInfo> = BTreeMap::new();

    for info in selected_edges {
        stop.check().map_err(|_| InsertError::Stopped)?;
        for &primary_face in &info.faces {
            let group_id = u32::try_from(smooth_groups.len()).unwrap_or(u32::MAX - 1);
            let mut visited: BTreeSet<FaceId> = BTreeSet::new();
            visited.insert(primary_face);
            let mut queue: VecDeque<(FaceId, usize)> = VecDeque::new();
            queue.push_back((primary_face, 0));

            let mut continuations: Vec<(FaceId, EdgeId)> = Vec::new();
            let mut sharp_boundaries: Vec<(EdgeId, FaceId)> = Vec::new();
            let mut seen_sharp: BTreeSet<EdgeId> = BTreeSet::new();

            let blend_edge_is_closed = body.edge(info.edge).is_some_and(|ev| {
                let [v0, v1] = ev.ends();
                v0 == v1
            });

            while let Some((cur_face, depth)) = queue.pop_front() {
                stop.check().map_err(|_| InsertError::Stopped)?;
                budget.charge(1).map_err(InsertError::Exhausted)?;
                let Some(f_view) = body.face(cur_face) else {
                    continue;
                };
                // Track loop membership: edges on inner loops (boss/hole footprints inside an
                // open blend edge's support face) belong to local foreign obstacles, never
                // full-span Mode B outer cliff hold-lines.
                let mut blend_loop_idx: Option<usize> = None;
                let mut edge_loop_idx: BTreeMap<EdgeId, usize> = BTreeMap::new();
                for (li, lp) in f_view.loops().enumerate() {
                    for u in lp.uses() {
                        let eid = u.edge().id();
                        if eid == info.edge {
                            blend_loop_idx = Some(li);
                        }
                        edge_loop_idx.entry(eid).or_insert(li);
                    }
                }
                for (be, be_loop) in edge_loop_idx {
                    if selected_set.contains(&be) {
                        continue;
                    }
                    let Some([fa, fb]) = body.edge_face_pair(be) else {
                        continue;
                    };
                    let other_face = if fa == cur_face { fb } else { fa };
                    if other_face == cur_face {
                        // Periodic seam of the same face: keep going seamlessly.
                        continue;
                    }
                    if is_smooth_seam(body, be, SMOOTH_G1_ANGLE_RAD) {
                        if depth < MAX_SMOOTH_HOPS && visited.insert(other_face) {
                            continuations.push((other_face, be));
                            continuation_faces
                                .entry(other_face)
                                .or_insert((group_id, *info));
                            queue.push_back((other_face, depth + 1));
                        }
                    } else if seen_sharp.insert(be) {
                        // An inner-loop edge (hole or boss island sitting inside a support face)
                        // is never a Mode B cliff for an open blend edge on the outer loop.
                        let is_inner_island = !blend_edge_is_closed
                            && cur_face == primary_face
                            && blend_loop_idx == Some(0)
                            && be_loop > 0;
                        if is_inner_island {
                            continue;
                        }
                        // Exclude edges solely incident to terminal end caps perpendicular to spine.
                        let be_ends = body.edge(be).map(scx_brep::Edge::ends);
                        let is_end_rib = be_ends.is_some_and(|[v0, v1]| {
                            let e_ends =
                                body.edge(info.edge).map_or([v0, v1], scx_brep::Edge::ends);
                            v0 == e_ends[0] || v0 == e_ends[1] || v1 == e_ends[0] || v1 == e_ends[1]
                        });
                        if !is_end_rib {
                            sharp_boundaries.push((be, cur_face));
                            hold_line_edges.entry(be).or_insert(*info);
                        }
                    }
                }
            }

            smooth_groups.push(SmoothGroup {
                group_id,
                blend_edge: info.edge,
                primary_face,
                continuations,
                sharp_boundaries,
            });
        }
    }

    // 3. Classify remaining faces in the 2.5 * max(R_eff) narrow band into ExemptEndFace vs ForeignObstacle.
    let mut exempt_end_faces: BTreeSet<FaceId> = BTreeSet::new();
    let mut foreign_obstacles: BTreeSet<FaceId> = BTreeSet::new();

    if let (Some(lo_pt), Some(hi_pt)) = (finite_point(root_lo), finite_point(root_hi))
        && let Some(band_ext) = Extent3d::from_corners(lo_pt, hi_pt)
    {
        for f in body.faces_meeting(band_ext) {
            stop.check().map_err(|_| InsertError::Stopped)?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            let fid = f.id();
            if primary_face_set.contains(&fid) || continuation_faces.contains_key(&fid) {
                continue;
            }
            if face_uses_any_vertex(body, fid, &terminal_verts) {
                exempt_end_faces.insert(fid);
            } else {
                foreign_obstacles.insert(fid);
            }
        }
    }

    // 4. Populate flat SoA arrays deterministically (Primary -> Continuation -> HoldLine -> Exempt -> Obstacle).
    let mut sites: Vec<SiteMeta> = Vec::new();
    let mut site_entities: Vec<SiteEntity> = Vec::new();
    let mut face_sites: BTreeMap<FaceId, u32> = BTreeMap::new();
    let mut edge_sites: BTreeMap<EdgeId, u32> = BTreeMap::new();
    let mut primitives: Vec<FlatAnalyticSite> = Vec::new();
    let mut tris: Vec<FlatProxyTri> = Vec::new();

    // Map primary face -> (group_id, SelectedEdgeInfo) cleanly in FaceId order.
    let mut primary_info: BTreeMap<FaceId, (u32, SelectedEdgeInfo)> = BTreeMap::new();
    for g in &smooth_groups {
        if let Some(info) = selected_edges.iter().find(|e| e.edge == g.blend_edge) {
            primary_info
                .entry(g.primary_face)
                .or_insert((g.group_id, *info));
        }
    }

    // 4a. Primary support faces.
    for (&fid, &(group_id, info)) in &primary_info {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let flags = if info.is_convex { 0 } else { SITE_FLAG_CONCAVE };
        add_face_site(
            body,
            fid,
            SiteRole::PrimarySupport,
            flags,
            info.footprint.r_eff_min,
            info.footprint.r_eff_max,
            group_id,
            &mut sites,
            &mut site_entities,
            &mut face_sites,
            &mut primitives,
            &mut tris,
            &mut root_lo,
            &mut root_hi,
        );
    }

    // 4b. Smooth G1 continuation faces.
    for (&fid, &(group_id, info)) in &continuation_faces {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if face_sites.contains_key(&fid) {
            continue;
        }
        let flags = if info.is_convex { 0 } else { SITE_FLAG_CONCAVE };
        add_face_site(
            body,
            fid,
            SiteRole::SmoothContinuation,
            flags,
            info.footprint.r_eff_min,
            info.footprint.r_eff_max,
            group_id,
            &mut sites,
            &mut site_entities,
            &mut face_sites,
            &mut primitives,
            &mut tris,
            &mut root_lo,
            &mut root_hi,
        );
    }

    // 4c. Sharp 1D hold-line barrier edges.
    for (&eid, &info) in &hold_line_edges {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let flags = SITE_FLAG_EDGE_1D | if info.is_convex { 0 } else { SITE_FLAG_CONCAVE };
        add_edge_site(
            body,
            eid,
            SiteRole::HoldLineEdge,
            flags,
            info.footprint.r_eff_min,
            info.footprint.r_eff_max,
            &mut sites,
            &mut site_entities,
            &mut edge_sites,
            &mut primitives,
        );
    }

    // 4d. Exempt end faces (stored with ExemptEndFace role so oracle ignores them for gouging).
    for &fid in &exempt_end_faces {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if face_sites.contains_key(&fid) {
            continue;
        }
        add_face_site(
            body,
            fid,
            SiteRole::ExemptEndFace,
            0,
            0.0,
            0.0,
            u32::MAX,
            &mut sites,
            &mut site_entities,
            &mut face_sites,
            &mut primitives,
            &mut tris,
            &mut root_lo,
            &mut root_hi,
        );
    }

    // 4e. Foreign obstacle faces.
    let foreign_vec: Vec<FaceId> = foreign_obstacles.into_iter().collect();
    for &fid in &foreign_vec {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)?;
        if face_sites.contains_key(&fid) {
            continue;
        }
        add_face_site(
            body,
            fid,
            SiteRole::ForeignObstacle,
            0,
            0.0,
            max_r_eff,
            u32::MAX,
            &mut sites,
            &mut site_entities,
            &mut face_sites,
            &mut primitives,
            &mut tris,
            &mut root_lo,
            &mut root_hi,
        );
    }

    // 5. Build deterministic flat BVH over all chord-bounded NURBS/procedural proxy triangles.
    let nodes = build_flat_bvh(&mut tris);

    let (root_min, root_size) =
        if root_lo.iter().all(|v| v.is_finite()) && root_hi.iter().all(|v| v.is_finite()) {
            let pad = max_r_eff.max(1.0e-2);
            let lo = [root_lo[0] - pad, root_lo[1] - pad, root_lo[2] - pad];
            let span = (root_hi[0] - root_lo[0])
                .max(root_hi[1] - root_lo[1])
                .max(root_hi[2] - root_lo[2])
                + 2.0 * pad;
            (lo, span.max(1.0e-3))
        } else {
            ([-1.0, -1.0, -1.0], 2.0)
        };

    let snapshot = SpatialBandSnapshot {
        root_min,
        root_size,
        max_r_eff,
        nodes,
        tris,
        primitives,
        sites,
        active_band_boxes,
    };

    Ok(Tier3Scene {
        snapshot,
        site_entities,
        face_sites,
        edge_sites,
        smooth_groups,
        exempt_end_faces,
        foreign_obstacles: foreign_vec,
        selected_edges: selected_edges.to_vec(),
    })
}

#[allow(clippy::too_many_arguments)]
fn add_face_site(
    body: &Brep,
    fid: FaceId,
    role: SiteRole,
    base_flags: u32,
    r_eff_min: f64,
    r_eff_max: f64,
    group_id: u32,
    sites: &mut Vec<SiteMeta>,
    site_entities: &mut Vec<SiteEntity>,
    face_sites: &mut BTreeMap<FaceId, u32>,
    primitives: &mut Vec<FlatAnalyticSite>,
    tris: &mut Vec<FlatProxyTri>,
    root_lo: &mut [f64; 3],
    root_hi: &mut [f64; 3],
) {
    let Some(face) = body.face(fid) else {
        return;
    };
    let site_id = u32::try_from(sites.len()).unwrap_or(u32::MAX);
    let entity_raw = fid.raw();
    let mut flags = base_flags;
    let mut chord_margin = 0.0_f64;

    if let Some(fb) = face.bounding_box() {
        expand_minmax(root_lo, root_hi, fb.min(), fb.max());
    }

    match face.surface() {
        Surface::Plane(pl) => {
            let f = pl.frame();
            let o = f.origin();
            let n = f.z().as_vec();
            primitives.push(FlatAnalyticSite {
                a: [
                    f64_to_f32_down(o.x),
                    f64_to_f32_down(o.y),
                    f64_to_f32_down(o.z),
                    0.0,
                ],
                b: [
                    f64_to_f32_down(n.x),
                    f64_to_f32_down(n.y),
                    f64_to_f32_down(n.z),
                    0.0,
                ],
                c: [
                    0.0,
                    f64_to_f32_down(r_eff_min),
                    f64_to_f32_up(r_eff_max),
                    0.0,
                ],
                site_id,
                entity_raw,
                kind: AnalyticKind::Plane.as_raw(),
                role_and_flags: role.as_raw() | flags,
            });
        }
        Surface::Cylinder(cy) => {
            let f = cy.frame();
            let o = f.origin();
            let ax = f.z().as_vec();
            primitives.push(FlatAnalyticSite {
                a: [
                    f64_to_f32_down(o.x),
                    f64_to_f32_down(o.y),
                    f64_to_f32_down(o.z),
                    f64_to_f32_up(cy.radius().mm()),
                ],
                b: [
                    f64_to_f32_down(ax.x),
                    f64_to_f32_down(ax.y),
                    f64_to_f32_down(ax.z),
                    0.0,
                ],
                c: [
                    0.0,
                    f64_to_f32_down(r_eff_min),
                    f64_to_f32_up(r_eff_max),
                    0.0,
                ],
                site_id,
                entity_raw,
                kind: AnalyticKind::Cylinder.as_raw(),
                role_and_flags: role.as_raw() | flags,
            });
        }
        Surface::Cone(co) => {
            let f = co.frame();
            let ax = f.z().as_vec();
            let half = co.half_angle().abs();
            let sin_a = fmath::sin(half);
            let cos_a = fmath::cos(half);
            // Compute apex position along the frame's z axis:
            // radius(h) = r0 + slope_along_z * h = 0 (handles mirrored sense cleanly).
            let slope = co.slope_along_z();
            let v_apex = if slope.abs() > 1.0e-12 {
                -co.radius().mm() / slope
            } else {
                0.0
            };
            let apex = f.origin() + ax * v_apex;
            let dir = if slope >= 0.0 {
                ax
            } else {
                Vec3::new(-ax.x, -ax.y, -ax.z)
            };
            primitives.push(FlatAnalyticSite {
                a: [
                    f64_to_f32_down(apex.x),
                    f64_to_f32_down(apex.y),
                    f64_to_f32_down(apex.z),
                    f64_to_f32_up(sin_a),
                ],
                b: [
                    f64_to_f32_down(dir.x),
                    f64_to_f32_down(dir.y),
                    f64_to_f32_down(dir.z),
                    f64_to_f32_up(cos_a),
                ],
                c: [
                    0.0,
                    f64_to_f32_down(r_eff_min),
                    f64_to_f32_up(r_eff_max),
                    0.0,
                ],
                site_id,
                entity_raw,
                kind: AnalyticKind::Cone.as_raw(),
                role_and_flags: role.as_raw() | flags,
            });
        }
        Surface::Sphere(sp) => {
            let o = sp.frame().origin();
            primitives.push(FlatAnalyticSite {
                a: [
                    f64_to_f32_down(o.x),
                    f64_to_f32_down(o.y),
                    f64_to_f32_down(o.z),
                    f64_to_f32_up(sp.radius().mm()),
                ],
                b: [0.0; 4],
                c: [
                    0.0,
                    f64_to_f32_down(r_eff_min),
                    f64_to_f32_up(r_eff_max),
                    0.0,
                ],
                site_id,
                entity_raw,
                kind: AnalyticKind::Sphere.as_raw(),
                role_and_flags: role.as_raw() | flags,
            });
        }
        Surface::Torus(to) => {
            let f = to.frame();
            let o = f.origin();
            let ax = f.z().as_vec();
            primitives.push(FlatAnalyticSite {
                a: [
                    f64_to_f32_down(o.x),
                    f64_to_f32_down(o.y),
                    f64_to_f32_down(o.z),
                    f64_to_f32_up(to.major().mm()),
                ],
                b: [
                    f64_to_f32_down(ax.x),
                    f64_to_f32_down(ax.y),
                    f64_to_f32_down(ax.z),
                    f64_to_f32_up(to.minor().mm()),
                ],
                c: [
                    0.0,
                    f64_to_f32_down(r_eff_min),
                    f64_to_f32_up(r_eff_max),
                    0.0,
                ],
                site_id,
                entity_raw,
                kind: AnalyticKind::Torus.as_raw(),
                role_and_flags: role.as_raw() | flags,
            });
        }
        Surface::Nurbs(_) | Surface::Procedural(_) | _ => {
            // ADR-01: chord-bounded proxy triangulation inflated rigorously by `[d - delta, d + delta]`.
            flags |= SITE_FLAG_HAS_PROXY_TRIS;
            chord_margin = tessellate_surface_proxy(face, site_id, entity_raw, tris);
        }
    }

    sites.push(SiteMeta {
        site_id,
        entity_raw,
        role: role.as_raw(),
        flags,
        r_eff_min: f64_to_f32_down(r_eff_min),
        r_eff_max: f64_to_f32_up(r_eff_max),
        chord_margin: f64_to_f32_up(chord_margin),
        group_id,
    });
    site_entities.push(SiteEntity::Face(fid));
    face_sites.insert(fid, site_id);
}

#[allow(clippy::too_many_arguments)]
fn add_edge_site(
    body: &Brep,
    eid: EdgeId,
    role: SiteRole,
    flags: u32,
    r_eff_min: f64,
    r_eff_max: f64,
    sites: &mut Vec<SiteMeta>,
    site_entities: &mut Vec<SiteEntity>,
    edge_sites: &mut BTreeMap<EdgeId, u32>,
    primitives: &mut Vec<FlatAnalyticSite>,
) {
    let Some(e_view) = body.edge(eid) else {
        return;
    };
    let EdgeShape::Curve { curve, interval } = e_view.shape() else {
        return;
    };
    let site_id = u32::try_from(sites.len()).unwrap_or(u32::MAX);
    let entity_raw = eid.raw();
    let mut chord_margin = 0.0_f64;

    match curve {
        Curve::Line(_) => {
            let p0 = curve.point(interval.min());
            let p1 = curve.point(interval.max());
            primitives.push(FlatAnalyticSite {
                a: [
                    f64_to_f32_down(p0.x),
                    f64_to_f32_down(p0.y),
                    f64_to_f32_down(p0.z),
                    0.0,
                ],
                b: [
                    f64_to_f32_down(p1.x),
                    f64_to_f32_down(p1.y),
                    f64_to_f32_down(p1.z),
                    0.0,
                ],
                c: [
                    0.0,
                    f64_to_f32_down(r_eff_min),
                    f64_to_f32_up(r_eff_max),
                    0.0,
                ],
                site_id,
                entity_raw,
                kind: AnalyticKind::LineSeg.as_raw(),
                role_and_flags: role.as_raw() | flags,
            });
        }
        Curve::Circle(circ) => {
            let f = circ.frame();
            let c = f.origin();
            let ax = f.z().as_vec();
            primitives.push(FlatAnalyticSite {
                a: [
                    f64_to_f32_down(c.x),
                    f64_to_f32_down(c.y),
                    f64_to_f32_down(c.z),
                    f64_to_f32_up(circ.radius().mm()),
                ],
                b: [
                    f64_to_f32_down(ax.x),
                    f64_to_f32_down(ax.y),
                    f64_to_f32_down(ax.z),
                    0.0,
                ],
                c: [
                    0.0,
                    f64_to_f32_down(r_eff_min),
                    f64_to_f32_up(r_eff_max),
                    0.0,
                ],
                site_id,
                entity_raw,
                kind: AnalyticKind::ArcSeg.as_raw(),
                role_and_flags: role.as_raw() | flags,
            });
        }
        _ => {
            // Chord-bounded polyline segments for NURBS/ellipse/parabola/hyperbola hold-lines.
            let pts = sample_edge_points(body, eid, CURVED_HOLD_LINE_SEGS + 1);
            let lo = interval.min();
            let span = interval.max() - lo;
            let denom = f64::from(u32::try_from(CURVED_HOLD_LINE_SEGS).unwrap_or(1));
            let mut max_sag = 0.0_f64;
            for i in 0..CURVED_HOLD_LINE_SEGS {
                let Some(&p0) = pts.get(i) else { continue };
                let Some(&p1) = pts.get(i + 1) else { continue };
                let mid_t = lo + ((f64::from(u32::try_from(i).unwrap_or(0)) + 0.5) / denom) * span;
                let pm = curve.point(mid_t);
                let lin_mid = Point3::new(
                    0.5 * (p0.x + p1.x),
                    0.5 * (p0.y + p1.y),
                    0.5 * (p0.z + p1.z),
                );
                let sag = (pm - lin_mid).length() * 2.0
                    + f32_ulp_margin(pm.x.abs().max(pm.y.abs()).max(pm.z.abs()));
                if sag > max_sag {
                    max_sag = sag;
                }
                primitives.push(FlatAnalyticSite {
                    a: [
                        f64_to_f32_down(p0.x),
                        f64_to_f32_down(p0.y),
                        f64_to_f32_down(p0.z),
                        0.0,
                    ],
                    b: [
                        f64_to_f32_down(p1.x),
                        f64_to_f32_down(p1.y),
                        f64_to_f32_down(p1.z),
                        0.0,
                    ],
                    c: [
                        f64_to_f32_up(sag),
                        f64_to_f32_down(r_eff_min),
                        f64_to_f32_up(r_eff_max),
                        0.0,
                    ],
                    site_id,
                    entity_raw,
                    kind: AnalyticKind::LineSeg.as_raw(),
                    role_and_flags: role.as_raw() | flags,
                });
            }
            chord_margin = max_sag;
        }
    }

    sites.push(SiteMeta {
        site_id,
        entity_raw,
        role: role.as_raw(),
        flags,
        r_eff_min: f64_to_f32_down(r_eff_min),
        r_eff_max: f64_to_f32_up(r_eff_max),
        chord_margin: f64_to_f32_up(chord_margin),
        group_id: u32::MAX,
    });
    site_entities.push(SiteEntity::Edge(eid));
    edge_sites.insert(eid, site_id);
}

/// Build deterministic proxy triangles with mathematically certified deviation bounds for a
/// `Surface::Nurbs` or `Surface::Procedural` face (`ADR-01`), returning the maximum certified
/// inflation `delta`.
///
/// For `Surface::Nurbs` and `Definition::Blend` procedural nets, iterates the exact cached
/// Bézier control-net convex hulls ([`scx_nurbs_surface::NurbsSurface::visit_hulls_over`]).
/// Because Euclidean distance `x -> dist(x, Δ)` to a single convex triangle `Δ` is convex, its
/// supremum over each certified patch enclosure `hull.bbox()` is attained at the 8 corners of
/// `hull.bbox()` — guaranteeing zero false-negative pruning without heuristic multipliers.
fn tessellate_surface_proxy(
    face: scx_brep::Face<'_>,
    site_id: u32,
    entity_raw: u32,
    out: &mut Vec<FlatProxyTri>,
) -> f64 {
    let Some(uv_box) = face.uv_box() else {
        return 0.0;
    };
    let u_lo = uv_box.min().x;
    let u_hi = uv_box.max().x;
    let v_lo = uv_box.min().y;
    let v_hi = uv_box.max().y;
    let surf = face.surface();

    let mut max_delta = 0.0_f64;
    let start_len = out.len();

    // Prefer exact cached Bézier patch hulls for NURBS and BlendNet procedural surfaces.
    let nurbs_with_pad: Option<(&scx_nurbs_surface::NurbsSurface<3>, f64)> = match surf {
        Surface::Nurbs(n) => Some((n.as_ref(), 0.0)),
        Surface::Procedural(p) => match p.definition() {
            scx_surface::Definition::Blend(b) => Some((b.base().hermite(), b.base().tolerance())),
            _ => None,
        },
        _ => None,
    };

    if let Some((nurbs, extra_pad)) = nurbs_with_pad {
        let mut patch_count = 0_usize;
        let max_patches = PROXY_GRID_N * PROXY_GRID_N * 4;
        let ok = nurbs.visit_hulls_over(&uv_box, |hull| {
            patch_count += 1;
            if patch_count > max_patches {
                return None;
            }
            let bbox = hull.bbox()?;
            let huv = hull.uv();
            let pu0 = huv.min().x.clamp(u_lo, u_hi);
            let pu1 = huv.max().x.clamp(u_lo, u_hi);
            let pv0 = huv.min().y.clamp(v_lo, v_hi);
            let pv1 = huv.max().y.clamp(v_lo, v_hi);
            let p00 = surf.point(Point2::new(pu0, pv0));
            let p10 = surf.point(Point2::new(pu1, pv0));
            let p11 = surf.point(Point2::new(pu1, pv1));
            let p01 = surf.point(Point2::new(pu0, pv1));
            let d = emit_certified_box_quad(
                out, site_id, entity_raw, p00, p10, p11, p01, bbox, extra_pad,
            );
            max_delta = max_delta.max(d);
            Some(())
        });
        if ok.is_some() && out.len() > start_len {
            return max_delta;
        }
        // If the surface had too many patches or an unboxed patch, fall back to a single
        // certified face-level AABB enclosure below (clearing partial patches first).
        out.truncate(start_len);
        max_delta = 0.0;
    }

    // Certified face-level AABB enclosure fallback (guaranteed conservative for any procedural
    // or very dense NURBS surface).
    if let Some(bbox) = face.bounding_box() {
        let bmin = bbox.min();
        let bmax = bbox.max();
        let p00 = Point3::new(bmin.x, bmin.y, bmin.z);
        let p10 = Point3::new(bmax.x, bmin.y, bmin.z);
        let p11 = Point3::new(bmax.x, bmax.y, bmax.z);
        let p01 = Point3::new(bmin.x, bmax.y, bmax.z);
        max_delta =
            emit_certified_box_quad(out, site_id, entity_raw, p00, p10, p11, p01, bbox, 0.0);
    }
    max_delta
}

#[allow(clippy::too_many_arguments)]
fn emit_certified_box_quad(
    out: &mut Vec<FlatProxyTri>,
    site_id: u32,
    entity_raw: u32,
    p00: Point3,
    p10: Point3,
    p11: Point3,
    p01: Point3,
    bbox: Extent3d,
    extra_pad: f64,
) -> f64 {
    let bmin = bbox.min();
    let bmax = bbox.max();
    let corners = [
        Point3::new(bmin.x, bmin.y, bmin.z),
        Point3::new(bmax.x, bmin.y, bmin.z),
        Point3::new(bmin.x, bmax.y, bmin.z),
        Point3::new(bmax.x, bmax.y, bmin.z),
        Point3::new(bmin.x, bmin.y, bmax.z),
        Point3::new(bmax.x, bmin.y, bmax.z),
        Point3::new(bmin.x, bmax.y, bmax.z),
        Point3::new(bmax.x, bmax.y, bmax.z),
    ];
    let scale = bmin
        .x
        .abs()
        .max(bmin.y.abs())
        .max(bmin.z.abs())
        .max(bmax.x.abs())
        .max(bmax.y.abs())
        .max(bmax.z.abs())
        .max(1.0);
    let ulp = f32_ulp_margin(scale);
    let to_arr = |p: Point3| {
        [
            f64_to_f32_down(p.x),
            f64_to_f32_down(p.y),
            f64_to_f32_down(p.z),
        ]
    };

    let d_tri0 = corners
        .iter()
        .map(|&c| point_to_triangle_distance(c, p00, p10, p11))
        .fold(0.0_f64, f64::max)
        + extra_pad
        + ulp;
    let d_tri1 = corners
        .iter()
        .map(|&c| point_to_triangle_distance(c, p00, p11, p01))
        .fold(0.0_f64, f64::max)
        + extra_pad
        + ulp;

    out.push(FlatProxyTri {
        v0: to_arr(p00),
        site_id,
        v1: to_arr(p10),
        entity_raw,
        v2: to_arr(p11),
        chord_margin: f64_to_f32_up(d_tri0),
    });
    out.push(FlatProxyTri {
        v0: to_arr(p00),
        site_id,
        v1: to_arr(p11),
        entity_raw,
        v2: to_arr(p01),
        chord_margin: f64_to_f32_up(d_tri1),
    });
    d_tri0.max(d_tri1)
}

/// Exact Euclidean distance from point `p` to closed triangle `(a, b, c)`.
fn point_to_triangle_distance(p: Point3, a: Point3, b: Point3, c: Point3) -> f64 {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(ap);
    let d2 = ac.dot(ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return (p - a).length();
    }
    let bp = p - b;
    let d3 = ab.dot(bp);
    let d4 = ac.dot(bp);
    if d3 >= 0.0 && d4 <= d3 {
        return (p - b).length();
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        let q = a + ab * v;
        return (p - q).length();
    }
    let cp = p - c;
    let d5 = ab.dot(cp);
    let d6 = ac.dot(cp);
    if d6 >= 0.0 && d5 <= d6 {
        return (p - c).length();
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        let q = a + ac * w;
        return (p - q).length();
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        let q = b + (c - b) * w;
        return (p - q).length();
    }
    let denom = va + vb + vc;
    if denom.abs() <= 1.0e-18 {
        return (p - a).length().min((p - b).length()).min((p - c).length());
    }
    let v = vb / denom;
    let w = vc / denom;
    let q = a + ab * v + ac * w;
    (p - q).length()
}

fn expand_minmax(lo: &mut [f64; 3], hi: &mut [f64; 3], a: Point3, b: Point3) {
    lo[0] = lo[0].min(a.x).min(b.x);
    lo[1] = lo[1].min(a.y).min(b.y);
    lo[2] = lo[2].min(a.z).min(b.z);
    hi[0] = hi[0].max(a.x).max(b.x);
    hi[1] = hi[1].max(a.y).max(b.y);
    hi[2] = hi[2].max(a.z).max(b.z);
}

fn finite_point(coords: [f64; 3]) -> Option<Point3> {
    if coords.iter().all(|v| v.is_finite()) {
        Some(Point3::new(coords[0], coords[1], coords[2]))
    } else {
        None
    }
}
