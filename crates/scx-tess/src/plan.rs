// Written for solidcorex. Apache-2.0.
//! A body's display plan ([`display_plan`], research 94): the plan types are scx-tess-model's
//! ([`TessPlan`]); this makes one from the very run that makes [`crate::plan`]'s mesh, which
//! the plan holds whole as its CPU fallback.

use std::sync::Arc;

use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_tess_model::{FaceIndex, FacePlan, PoleNode, PoleRule, SHADER_AGREEMENT, TessPlan};

use crate::curved::{CornerPole, TriCorners};
use crate::error::{TessDefect, TessError};
use crate::face::{Capture, flipped, plan_run};
use crate::form::form_of;
use crate::ids::{face_id, face_index};
use crate::sampled::Quality;
use crate::{Mesh, PlanStats, TessSpec};

/// The display plan of `body` under `spec`: [`crate::plan`]'s mesh, bit for bit, and each
/// face's nodes and form, with [`crate::plan`]'s stats and the forms' (`unformed`,
/// `approximated`, `sampled_forms`).
///
/// # Errors
///
/// As [`crate::plan`]; [`TessDefect::Triangulation`] where a triangle's corners were not
/// kept (never a skipped triangle). A face [`crate::plan`] leaves out is not an error: the
/// plan names it, with why, in [`TessPlan::unmeshed`] (as the stats do), so the rest of the
/// body is still drawn and the caller sees the hole.
///
/// **Proofs** (research 99, PF2835). Under [`Proofs::Prove`] the mesh is [`crate::plan`]'s,
/// bit for bit. Under [`Proofs::Defer`] it is [`crate::display_mesh`]'s: the NURBS and
/// procedural faces are held to the chord by the sag measured at sample points, so the
/// proof of their chord bound, which only sets how far a display mesh is refined, is
/// skipped. Each such face is named in [`PlanStats::deferred_sag`]
/// ([`Owed::SampledDisplayMesh`](scx_num::cert::Owed::SampledDisplayMesh)); its [`Mesh::chord_bound`](crate::Mesh) entry is the sag
/// measured, not a bound. Edges and planes are meshed as under [`Proofs::Prove`], and the
/// analytic curved faces keep their proved bounds (their lattice is spaced at the pin's
/// display size, as [`crate::display_mesh`]'s); no proof that decides the mesh's shape (a
/// mend, a crossing) is skipped. Such a plan is for drawing only: an export, a mass or a
/// check takes [`crate::plan`]'s proved mesh.
pub fn display_plan(
    body: &Brep,
    spec: &TessSpec,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(TessPlan, PlanStats), TessError> {
    let capture = Capture {
        written: false,
        corners: true,
    };
    let quality = match proofs {
        Proofs::Prove => Quality::Proved,
        Proofs::Defer => Quality::Sampled,
    };
    let (mesh, mut stats, captured) =
        plan_run(body, spec, &[], &[], capture, quality, budget, stop)?;
    if quality == Quality::Sampled {
        stats.deferred_sag = sampled_faces(body, &mesh);
    }
    let plan = emit(body, mesh, &captured.corners, spec, &mut stats)?;
    Ok((plan, stats))
}

/// The faces of `mesh` a sampled run held to the chord by measured sag: its NURBS and
/// procedural faces with triangles ([`crate::grid`]'s `Grid::sampled`), in face order.
fn sampled_faces(body: &Brep, mesh: &Mesh) -> Vec<FaceIndex> {
    let mut faces: Vec<FaceIndex> = mesh
        .chord_bound
        .iter()
        .map(|(f, _)| *f)
        .filter(|f| {
            body.face(face_id(*f)).is_some_and(|face| {
                matches!(
                    face.surface(),
                    scx_surface::Surface::Nurbs(_) | scx_surface::Surface::Procedural(_)
                )
            })
        })
        .collect();
    faces.sort_unstable();
    faces.dedup();
    faces
}

/// A node's key in a face: its mesh index and `uv` bits (and, for a face with no form, its
/// normal's: the given normals are per node).
type Key = (u32, [u64; 2], [u64; 3]);

/// The plan of `mesh`, whose `n`th triangle's corners are `corners[n]`.
// perf: per corner a lookup by mesh index; per face one form; a twin evaluation per split
// pole copy (display_plan over plan: see the WG-J slice reports).
fn emit(
    body: &Brep,
    mesh: Mesh,
    corners: &[TriCorners],
    spec: &TessSpec,
    stats: &mut PlanStats,
) -> Result<TessPlan, TessError> {
    let lost = |face: FaceIndex| TessError::Defect(TessDefect::Triangulation { face });
    if corners.len() != mesh.triangles.len() {
        let at = mesh.face_of.get(corners.len().min(mesh.triangles.len()));
        return Err(lost(
            at.or_else(|| mesh.face_of.last())
                .copied()
                .unwrap_or(FaceIndex::new(0)),
        ));
    }
    let mut on_edge = vec![false; mesh.positions.len()];
    for line in &mesh.edges {
        for &i in &line.points {
            if let Some(f) = on_edge.get_mut(i as usize) {
                *f = true;
            }
        }
    }
    for f in on_edge.iter_mut().take(body.vertices().len()) {
        *f = true;
    }
    let reach = spec.resolution().zone().mm();
    let chord = spec.chord().mm();
    let mut surfaces = Vec::new();
    let mut faces = Vec::new();
    let mut first = vec![usize::MAX; mesh.positions.len()];
    let mut from = 0;
    while from < mesh.face_of.len() {
        let id = *mesh
            .face_of
            .get(from)
            .ok_or_else(|| lost(FaceIndex::new(0)))?;
        let to = from
            + mesh
                .face_of
                .iter()
                .skip(from)
                .take_while(|f| **f == id)
                .count();
        let face = body.face(face_id(id)).ok_or_else(|| lost(id))?;
        let tris = mesh.triangles.get(from..to).ok_or_else(|| lost(id))?;
        let normals = mesh.normals.get(from..to).ok_or_else(|| lost(id))?;
        let kept = corners.get(from..to).ok_or_else(|| lost(id))?;
        // A corner's node `uv`: a limit pole's foot, else the corner's own.
        let node_uv = |uv: Point2, pole: CornerPole| match pole {
            CornerPole::Limit { foot, .. } => foot,
            _ => uv,
        };
        let over = Extent2d::hull(
            kept.iter()
                .flat_map(|c| c.uv.into_iter().zip(c.pole).map(|(uv, p)| node_uv(uv, p))),
        )
        .ok_or_else(|| lost(id))?;
        let form = form_of(face.surface(), &over, chord);
        let formed = form.as_ref().ok();
        // The nodes, by first appearance; fixed ones first.
        // `first[i]` is the newest node at mesh index `i` in this face, `chain` each node's
        // previous one there: a lookup by index, then by `uv` among the few at one index (a
        // seam's two, a pole's copies).
        let mut chain: Vec<usize> = Vec::new();
        let mut order: Vec<(Key, bool, Point2, Vec3, CornerPole)> = Vec::new();
        let mut local = Vec::with_capacity(tris.len());
        for ((t, n), c) in tris.iter().zip(normals).zip(kept) {
            let mut at = [0usize; 3];
            for ((((slot, &i), &normal), &pole), &corner) in
                at.iter_mut().zip(t).zip(n).zip(&c.pole).zip(&c.uv)
            {
                let uv = node_uv(corner, pole);
                let bits = if formed.is_some() {
                    [0; 3]
                } else {
                    [normal.x, normal.y, normal.z].map(f64::to_bits)
                };
                // An averaged pole is one node, whichever corner `uv` comes first (the pin's).
                let at = if pole == CornerPole::Averaged {
                    [u64::MAX; 2]
                } else {
                    [uv.x.to_bits(), uv.y.to_bits()]
                };
                let key = (i, at, bits);
                let head = first.get_mut(i as usize).ok_or_else(|| lost(id))?;
                let mut node = *head;
                while let Some(o) = order.get(node) {
                    if o.0 == key {
                        break;
                    }
                    node = chain.get(node).copied().unwrap_or(usize::MAX);
                }
                if node == usize::MAX {
                    let fixed = pole != CornerPole::Off
                        || on_edge.get(i as usize).copied().unwrap_or(false);
                    chain.push(*head);
                    order.push((key, fixed, uv, normal, pole));
                    node = order.len() - 1;
                    *head = node;
                }
                *slot = node;
            }
            local.push(at);
        }
        for o in &order {
            if let Some(h) = first.get_mut(o.0.0 as usize) {
                *h = usize::MAX;
            }
        }
        let mut renumber = vec![0u32; order.len()];
        let mut next = 0u32;
        for pass in [true, false] {
            for (k, o) in order.iter().enumerate() {
                if o.1 == pass {
                    if let Some(r) = renumber.get_mut(k) {
                        *r = next;
                    }
                    next += 1;
                }
            }
        }
        let count = order.len();
        let mut plan = FacePlan {
            face: id,
            surface: None,
            uv: vec![Point2::ORIGIN; count],
            index: vec![0; count],
            fixed: Vec::new(),
            normals: Vec::new(),
            flip: flipped(face),
            triangles: Vec::with_capacity(local.len()),
            poles: Vec::new(),
            gap: Length::from_mm(0.0),
        };
        // Every slot is written below: `renumber` is a permutation of `0..count`.
        let mut given = vec![Vec3::ZERO; count];
        let mut kinds = vec![CornerPole::Off; count];
        for (k, (key, _, uv, normal, pole)) in order.iter().enumerate() {
            let r = *renumber.get(k).ok_or_else(|| lost(id))? as usize;
            *plan.uv.get_mut(r).ok_or_else(|| lost(id))? = *uv;
            *plan.index.get_mut(r).ok_or_else(|| lost(id))? = key.0;
            *given.get_mut(r).ok_or_else(|| lost(id))? = *normal;
            *kinds.get_mut(r).ok_or_else(|| lost(id))? = *pole;
        }
        let fixed = order.iter().filter(|o| o.1).count();
        for &i in plan.index.iter().take(fixed) {
            plan.fixed
                .push(*mesh.positions.get(i as usize).ok_or_else(|| lost(id))?);
        }
        for t in &local {
            let [a, b, c] = t.map(|k| renumber.get(k).copied());
            let (Some(a), Some(b), Some(c)) = (a, b, c) else {
                return Err(lost(id));
            };
            plan.triangles.push([a, b, c]);
        }
        match form {
            Ok(form) => {
                // The orientation from the mesh: the form's normal against a corner's off a
                // pole.
                let sign = (0..count).find_map(|k| {
                    let (uv, n) = (plan.uv.get(k)?, given.get(k)?);
                    if *kinds.get(k)? != CornerPole::Off {
                        return None;
                    }
                    let (_, m) = form.surface.point_normal(*uv)?;
                    let d = m.dot(*n);
                    (d != 0.0).then_some(d < 0.0)
                });
                if let Some(flip) = sign {
                    plan.flip = flip;
                }
                for k in 0..count {
                    let rule = match kinds.get(k) {
                        Some(CornerPole::Limit { order, .. }) => {
                            let uv = *plan.uv.get(k).ok_or_else(|| lost(id))?;
                            let shown = form
                                .surface
                                .shader_normal(uv)
                                .map(|m| if plan.flip { -m } else { m });
                            let agrees = shown.zip(given.get(k)).is_some_and(|(m, n)| {
                                n.normalized()
                                    .is_some_and(|n| (m - n.as_vec()).length() <= SHADER_AGREEMENT)
                            });
                            (*order > 1 || !agrees).then(|| PoleRule::Limit {
                                along: along(face.surface(), uv),
                                reach,
                            })
                        }
                        Some(CornerPole::Averaged) => Some(PoleRule::Averaged),
                        Some(CornerPole::Middle) => Some(PoleRule::Middle),
                        _ => None,
                    };
                    if let Some(rule) = rule {
                        plan.poles.push(PoleNode {
                            node: u32::try_from(k).map_err(|_| lost(id))?,
                            rule,
                        });
                    }
                }
                if let Some(owed) = form.owed {
                    stats.sampled_forms.push((id, form.gap));
                    stats.owed.get_or_insert(owed);
                } else if form.gap > 0.0 {
                    stats.approximated.push((id, Length::from_mm(form.gap)));
                }
                plan.gap = Length::from_mm(form.gap);
                plan.surface = Some(u32::try_from(surfaces.len()).map_err(|_| lost(id))?);
                surfaces.push(form.surface);
            }
            Err(why) => {
                stats.unformed.push((id, why));
                plan.normals = given;
                plan.fixed.clear();
                for &i in &plan.index {
                    plan.fixed
                        .push(*mesh.positions.get(i as usize).ok_or_else(|| lost(id))?);
                }
                // Every node fixed: the nodes keep their order, fixed first already.
            }
        }
        faces.push(plan);
        from = to;
    }
    let mut edge_faces = vec![Vec::new(); body.edge_slots()];
    for edge in body.edges() {
        if let Some(slot) = edge_faces.get_mut(edge.id().index()) {
            let mut fs: Vec<FaceIndex> = edge.fins().map(|f| face_index(f.face)).collect();
            fs.sort_unstable();
            fs.dedup();
            *slot = fs;
        }
    }
    Ok(TessPlan {
        mesh: Arc::new(mesh),
        edge_faces,
        surfaces,
        faces,
        unmeshed: stats.unmeshed.clone(),
    })
}

/// The parameter a split pole copy at `uv` is collapsed along: the one whose partial at the
/// pole is the shorter (the mesher's own rule on an analytic pole; on a net the collapse's).
fn along(surface: &scx_surface::Surface, uv: Point2) -> ParamAxis {
    let j = surface.jet::<1>(uv, [scx_nurbs::Approach::Above; 2]);
    match (j.get(1, 0), j.get(0, 1)) {
        (Some(su), Some(sv)) if su.length_squared() > sv.length_squared() => ParamAxis::V,
        _ => ParamAxis::U,
    }
}
