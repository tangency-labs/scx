// Written for solidcorex. Apache-2.0.
//! [`tessellate`]: a body's faces triangulated on its [`wireframe`](crate::wireframe)
//! (research 72 TS2, TS3).
//!
//! A planar face is a constrained Delaunay triangulation ([`crate::cdt`]) of its loops'
//! edge polylines in the plane's `uv`, with no point added. A cylinder, cone, sphere or
//! torus face is triangulated in its own `uv` with interior points, refined until every
//! triangle is within the chord ([`crate::curved`]). Either way every triangle side on the
//! boundary is a polyline segment, so two faces meeting at an edge use the same indices
//! and a closed body gives a closed mesh by construction. NURBS and procedural faces are
//! meshed through their nets with a proved bound ([`crate::grid`]).

mod forecast;
mod look;

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeShape, Face, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::frame::Sense;
use scx_num::interval::round_up;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, SurfaceKind};
use scx_tess_model::{EdgeIndex, FaceIndex};

use crate::boundary::{Cut, Reach, faulty, from_low, hopeful, mendable, repair};
use crate::cdt::{CdtError, Lenient, Refine};
use crate::chart::Chart;
pub(crate) use crate::curved::Written;
use crate::curved::{
    Capping, CornerPole, Corners, Held, Lines, Miss, Points, Rules, SLACK, Split, TriCorners,
    curved_face, folds, gather, is_strip, refine, side_folds, side_key,
};
use crate::edge::{place_of, station_slack};
use crate::error::{TessDefect, TessError, TessRefusal, TessUnsupported};
use crate::grid::{Grid, Grids};
use crate::guided::FaceGuides;
use crate::ids::{edge_id, edge_index, face_id, face_index};
use crate::mesh::{EdgePolyline, Mesh};
use crate::parts::Parts;
use crate::sampled::Quality;
use crate::spec::{Ask, PlanarFaces, SpecAsk as _, TessSpec};
use crate::stats::{
    AveragedPole, OverChord, PinchedSide, PlanStats, RefineCap, RefusedFace, Unshaped,
};
use crate::wire::{wire, wire_for, wire_levels_for};

/// The mesh of every face of `body` under `spec`: [`wireframe`](crate::wireframe)'s points
/// and polylines, then each face's triangles in face id order. The budget charges
/// are those of [`tessellate_faces`].
///
/// # Errors
///
/// As [`tessellate_faces`] over every face.
pub fn tessellate(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let faces: Vec<FaceId> = body.faces().map(Face::id).collect();
    tessellate_faces(body, spec, &faces, budget, stop)
}

/// The mesh of the listed faces of `body`: the whole [`wireframe`](crate::wireframe), then
/// the triangles of each listed face in face id order, whatever the list's order or repeats.
///
/// Each triangle is counter-clockwise seen from outside the solid (from the face's front
/// when neither or both sides are solid). A plane's normals are the plane's on that side; a
/// curved face's are the surface's at each corner: on a pole or apex its limit along the
/// triangle's way in (on a net to order three; past it the mean of its triangles' normals
/// there, named in [`PlanStats::averaged_poles`]), on a NURBS face's C0 knot line its
/// triangle's side's.
///
/// On top of the wireframe, triangulation charges one unit of `budget` per point
/// inserted and per flip, including each new triangulation during refinement.
/// A cylinder strip, or a round to a point joined in whole sections, instead charges one
/// unit per initial triangle. Preparing the sections of a round to a point charges a unit per
/// boundary point, per point of its two long sides and per point of its end for each knot line
/// down it. All its sections take at most 2^20 units a face, whatever `budget` allows: a round
/// that needs more is refused ([`TessUnsupported::FaceKind`]). Refining
/// an uncapped strip in place also charges one unit per
/// triangle indexed, per queue entry taken, per neighbour examined while
/// propagating a split and per triangle in the final scan. These scans cost
/// work even when no point is inserted.
///
/// # Errors
///
/// [`TessRefusal::NoFace`] for an id that is not a live face; [`TessUnsupported::FaceKind`]
/// for a listed NURBS or procedural face with no bound (no net over it, second partials
/// that cannot be enclosed, or under an angle bound a pole's turn not proved or a C0 knot
/// line not kept as triangle sides) and for a round to a point past its 2^20 units; [`TessRefusal::FaceTooFine`] when a curved face would need more
/// points than a mesh indexes; [`TessDefect::Crossing`] when two of a face's polyline
/// segments cross: on a plane, two edges not proved apart, or still crossing after the most
/// rounds of points put between; on a curved face, two edges closer than their chords
/// allow; [`TessDefect::Duplicate`]
/// when two of a face's points coincide in `uv`, or a plane's triangle is flat to rounding;
/// [`TessDefect::Refinement`] when a curved
/// face still has a triangle outside its bound after the most rounds;
/// [`TessDefect::Folded`] when two triangles still fold back on each other after the most rounds
/// of mending and of halving the edge segments they lean on; [`TessDefect::Doubled`] when two faces' triangles still share a chord off every edge after
/// one of them was meshed again with a point on it; otherwise as
/// [`wireframe`](crate::wireframe).
pub fn tessellate_faces(
    body: &Brep,
    spec: &TessSpec,
    faces: &[FaceId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let mut ids = faces.to_vec();
    ids.sort_unstable();
    ids.dedup();
    let grids = Grids::new(body);
    let mut jobs = Vec::with_capacity(ids.len());
    for &id in &ids {
        let face = body.face(id).ok_or_else(|| {
            TessError::Refused(TessRefusal::NoFace {
                face: face_index(id),
            })
        })?;
        let work = work_of(face, spec, &grids).ok_or_else(|| unsupported(face))?;
        jobs.push((face, work));
    }
    let mut on = wire(body, spec, &grids, budget, stop)?;
    let points = on.0.positions.len();
    let first = match mesh_all(body, spec, &ids, &jobs, &mut on, budget, stop) {
        Err(e) if mendable(body, &e) => e,
        done => return done,
    };
    let on = if on.0.edges.is_empty() {
        // Shaping cut an edge of it, or a whole mesh was refused and went with it.
        wire(body, spec, &grids, budget, stop)?
    } else {
        // The wireframe, with the faces before the refused one on it.
        on.0.positions.truncate(points);
        on.0.triangles.clear();
        on.0.normals.clear();
        on.0.face_of.clear();
        on.0.chord_bound.clear();
        on
    };
    match mend_edges(body, spec, &ids, faulty(&first), on, budget, stop)? {
        Some(mut on) => mesh_all(body, spec, &ids, &jobs, &mut on, budget, stop),
        None => Err(first),
    }
}

/// A wireframe and its sample parameters, as [`wire`] gives them.
type Wire = (Mesh, Vec<Vec<f64>>);

/// The mesh of the faces `ids` (their `jobs`) on the wireframe `on`.
fn mesh_all(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    jobs: &[(Face<'_>, Work<'_>)],
    on: &mut Wire,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh, TessError> {
    let mut scratch = FaceScratch::default();
    let meshed = |mesh: &mut Mesh,
                  lines: &Lines<'_>,
                  points: &mut Points,
                  parts: &mut Parts,
                  budget: &mut Budget| {
        for (face, work) in jobs {
            stop.check()?;
            parts.face(mesh, points, face.id(), budget, |mesh, points, budget| {
                mesh_face(
                    mesh,
                    lines,
                    *face,
                    work,
                    &mut scratch,
                    points,
                    spec,
                    budget,
                    stop,
                )
            })?;
        }
        Ok(())
    };
    let met = |run: &mut Run<()>, budget: &mut Budget| {
        if let Some(&face) = run.points.flat.first() {
            return Err(TessError::Defect(TessDefect::Duplicate {
                face: face_index(face),
            }));
        }
        let met = meet(body, spec, ids, jobs, false, run, budget, stop, None);
        whole(run, met)
    };
    Ok(rounds(body, spec, Capture::default(), on, budget, meshed, met)?.mesh)
}

/// [`meet`]'s answer `met` for a strict run, which meshes every face or none: a face whose
/// mend refused ([`mend`] took it out of the mesh, into [`Points::refused`]) refuses the run
/// with its reason, as it would have in its own round. [`plan_run`] names such a face among the
/// unmeshed instead. A budget or a stop from `meet` ends the run first.
fn whole<T>(run: &mut Run<T>, met: Result<Vec<Again>, TessError>) -> Result<Vec<Again>, TessError> {
    match met {
        Err(e) if e.ends_run() => Err(e),
        met => match core::mem::take(&mut run.points.refused).into_iter().next() {
            Some(refused) => Err(refused.reason),
            None => met,
        },
    }
}

/// The wireframe `on` with its polylines [`repair`]ed, `None` for nothing to mend.
#[cold]
fn mend_edges(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    must: Option<FaceId>,
    mut on: Wire,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Wire>, TessError> {
    let line_of = lines_of(body, &on.0);
    let put =
        |on: &mut Wire, cuts: &[Cut]| cut_edges(body, &mut on.0, &mut on.1, cuts).map(|p| p.any);
    Ok(repair(
        body,
        Reach::of(spec),
        ids,
        must,
        &mut on,
        &line_of,
        put,
        budget,
        stop,
    )?
    .then_some(on))
}

/// A display plan of `body` under `spec`: the mesh of every face that can be meshed, and
/// [`PlanStats`] naming how each was meshed and what was left out.
///
/// As [`tessellate`], but a face or edge that cannot be meshed is left out and named, not
/// the end of the run, so a viewport still draws the rest (the pin's `plan`): a face of a
/// kind with no bound, its edges then sampled for their other faces alone; an edge that
/// cannot be sampled, with no polyline in the mesh's `edges`, and its faces; a face whose
/// own triangulation fails, with no triangles. Nothing is substituted for what is left
/// out: every face and polyline in the mesh holds `spec` as [`tessellate`]'s do, and the
/// mesh of a body with nothing left out is [`tessellate`]'s, bit for bit.
///
/// # Errors
///
/// [`TessRefusal::Resolution`] for a body of another resolution than the spec's;
/// [`TessError::Exhausted`], [`TessError::Cancelled`]; [`TessDefect::Crack`] when the faces
/// meshed do not meet along an edge.
pub fn plan(
    body: &Brep,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats), TessError> {
    plan_with(body, spec, &[], &[], budget, stop)
}

/// [`plan`] with `stations[e]` made samples of the edge of slot `e`, and each of `guides`
/// (sorted by face) held as triangle sides of its face, its points written to it (the pin's
/// `plan_with_stations`, [`crate::guided`]). A guided face meshed by another rule than the
/// grid's is refused.
pub(crate) fn plan_with(
    body: &Brep,
    spec: &TessSpec,
    stations: &[Vec<f64>],
    guides: &[FaceGuides],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats), TessError> {
    let (mesh, stats, _) = plan_run(
        body,
        spec,
        stations,
        guides,
        Capture::default(),
        Quality::Proved,
        Proofs::Prove,
        None,
        budget,
        stop,
    )?;
    Ok((mesh, stats))
}

/// What a run captured of its triangles for `uv` (empty when not asked): each written
/// triangle's record (the display isoparms, [`crate::isoparms`]) and each final mesh
/// triangle's corners, one per triangle of the mesh (a display plan, [`crate::plan`]).
#[derive(Debug, Default)]
pub(crate) struct Captured {
    pub(crate) written: Vec<Written>,
    pub(crate) corners: Vec<TriCorners>,
}

/// What a run keeps of its triangles' `uv`, beside the mesh ([`Captured`]).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Capture {
    /// The triangles the faces' meshing wrote ([`Written`]).
    pub(crate) written: bool,
    /// The final mesh's triangles' corners ([`TriCorners`]).
    pub(crate) corners: bool,
}

/// [`plan_with`], its NURBS faces held to the chord as `quality` asks ([`Quality`]), its sites
/// under the mode `proofs`: its NURBS edges sampled where it takes their bound site (each named
/// in [`PlanStats::sampled_edges`]), a crowded face's turning bound relaxed where it takes that
/// decision site ([`wire_levels_for`]), and with
/// `uv` what [`Capture`] asks: the triangles the faces' meshing wrote,
/// each with its corners' `uv` ([`Written`]), for the display isoparm lines
/// ([`crate::isoparms`]); each mesh triangle's corners, for a display plan ([`crate::plan`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn plan_run(
    body: &Brep,
    spec: &TessSpec,
    stations: &[Vec<f64>],
    guides: &[FaceGuides],
    uv: Capture,
    quality: Quality,
    proofs: Proofs,
    cache: Option<&mut crate::DisplayCache>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats, Captured), TessError> {
    plan_using(
        body, spec, stations, guides, uv, quality, proofs, cache, budget, stop, None,
    )
}
#[allow(clippy::too_many_arguments)]
pub(crate) fn plan_using(
    body: &Brep,
    spec: &TessSpec,
    stations: &[Vec<f64>],
    guides: &[FaceGuides],
    uv: Capture,
    quality: Quality,
    proofs: Proofs,
    mut cache: Option<&mut crate::DisplayCache>,
    budget: &mut Budget,
    stop: &Stop,
    executor: Option<&dyn scx_algo::executor::Executor>,
) -> Result<(Mesh, PlanStats, Captured), TessError> {
    let mut stats = PlanStats::default();
    let mut keep = vec![false; body.face_slots()];
    let grids = Grids::of_quality(body, spec, quality, proofs);
    let mut jobs = Vec::with_capacity(body.faces().len());
    let mut prepare = cache
        .as_deref_mut()
        .map(|c| c.plan_grids(body, spec, &grids, executor));
    for face in body.faces() {
        if let Some(plan) = &mut prepare {
            plan(face);
        }
        let guided = guides
            .binary_search_by_key(&face.id(), FaceGuides::face)
            .ok()
            .and_then(|k| guides.get(k));
        let work = match (work_of(face, spec, &grids), guided) {
            (Some(Work::Grid(grid, None)), Some(g)) => Some(Work::Grid(grid, Some(g))),
            (_, Some(_)) => None,
            (work, None) => work,
        };
        match work {
            Some(work) => {
                if let Some(k) = keep.get_mut(face.id().index()) {
                    *k = true;
                }
                jobs.push((face, work));
            }
            None => stats.unmeshed.push(RefusedFace {
                face: face_index(face.id()),
                reason: unsupported(face),
            }),
        }
    }
    drop(prepare);
    let kept = |keep: &[bool], f: FaceId| keep.get(f.index()).copied().unwrap_or(false);
    let wired = wire_levels_for(
        executor,
        body,
        spec,
        |f| kept(&keep, f),
        &grids,
        stations,
        Some(&mut stats.unsampled_edges),
        proofs,
        cache.as_deref_mut(),
        budget,
        stop,
    )?;
    stats.relaxed_faces = relax_jobs(&mut jobs, &wired.levels, spec, &grids);
    stats.relaxed_basis = wired.relaxed_basis;
    stats.sampled_edges = wired.sampled_edges;
    stats.short_edges = wired.short_edges;
    stats.edges_basis = wired.edges_basis;
    let mut on = (wired.mesh, wired.params);
    for refused in &stats.unsampled_edges {
        let Some(edge) = body.edge(edge_id(refused.edge)) else {
            continue;
        };
        for u in edge.uses() {
            let f = u.face().id();
            if let Some(k) = keep.get_mut(f.index())
                && *k
            {
                *k = false;
                stats.unmeshed.push(RefusedFace {
                    face: face_index(f),
                    reason: refused.reason,
                });
            }
        }
    }
    let display = grids.most().is_finite();
    let mut made = plan_all(
        executor,
        body,
        spec,
        &jobs,
        display,
        false,
        &keep,
        uv,
        Lenient::No,
        cache.and_then(|c| {
            if stats.relaxed_faces.is_empty() {
                Some((c, grids.most()))
            } else {
                // A relaxed face may have different effective rules even at the same spec.
                *c = crate::DisplayCache::default();
                None
            }
        }),
        &mut on,
        budget,
        stop,
    );
    // Any face refused for its edges' polylines, or a crack: mended, the whole is meshed once
    // more.
    let amiss = match &made {
        Ok((_, round, ..)) => round.unmeshed.iter().any(|r| mendable(body, &r.reason)),
        Err(e) => mendable(body, e),
    };
    if amiss {
        let ids: Vec<FaceId> = jobs.iter().map(|(face, _)| face.id()).collect();
        let on_again = match &made {
            // The wireframe is the mesh's first points and its polylines, as a fold's cuts left
            // it: unshaped, nothing else cuts it.
            Ok((mesh, _, _, points)) if spec.min_angle().is_none() => {
                let wire = Mesh {
                    positions: mesh.positions.iter().take(*points).copied().collect(),
                    edges: mesh.edges.clone(),
                    ..Mesh::default()
                };
                // perf: the parameters are copied, not taken, so a lenient fill after an
                // unmended plan still has them (on a body with a face to mend only).
                (wire, on.1.clone())
            }
            _ => wire_for(
                body,
                spec,
                |f| ids.binary_search(&f).is_ok(),
                &grids,
                stations,
                Some(&mut Vec::new()),
                budget,
                stop,
            )?,
        };
        let ids: Vec<FaceId> = ids.into_iter().filter(|f| kept(&keep, *f)).collect();
        let hope = match &made {
            Ok((_, round, ..)) => {
                let refused = round.unmeshed.iter().filter(|r| mendable(body, &r.reason));
                let line_of = lines_of(body, &on_again.0);
                hopeful(
                    body,
                    Reach::of(spec),
                    refused.map(|r| face_id(r.face)),
                    &on_again,
                    &line_of,
                    budget,
                    stop,
                )?
            }
            Err(_) => true,
        };
        if hope && let Some(mended) = mend_edges(body, spec, &ids, None, on_again, budget, stop)? {
            on = mended;
            made = plan_all(
                None,
                body,
                spec,
                &jobs,
                display,
                false,
                &keep,
                uv,
                Lenient::No,
                None,
                &mut on,
                budget,
                stop,
            );
        }
    }
    // A face whose boundary still crosses itself is filled leniently (the pin's
    // `plan_or_fill`), the whole planned once more on the wireframe the last plan met.
    let crossed = |round: &PlanStats| {
        round
            .unmeshed
            .iter()
            .any(|r| matches!(r.reason, TessError::Defect(TessDefect::Crossing { .. })))
    };
    if let Ok((mesh, round, _, points)) = &made
        && crossed(round)
    {
        // perf: a second plan of the whole body, only where a face crossed itself (0 of the
        // 1367 rig bodies, PF1475).
        let mut on = if spec.min_angle().is_none() {
            let wire = Mesh {
                positions: mesh.positions.iter().take(*points).copied().collect(),
                edges: mesh.edges.clone(),
                ..Mesh::default()
            };
            (wire, core::mem::take(&mut on.1))
        } else {
            wire_for(
                body,
                spec,
                |f| kept(&keep, f),
                &grids,
                stations,
                Some(&mut Vec::new()),
                budget,
                stop,
            )?
        };
        made = plan_all(
            None,
            body,
            spec,
            &jobs,
            display,
            false,
            &keep,
            uv,
            Lenient::Yes,
            None,
            &mut on,
            budget,
            stop,
        );
    }
    // If matched stations still leave a fold, try independent
    // visibility cuts, also on corners outside the cusp strips.
    // Accept only a completely verified replacement on a common wire.
    if display
        && guides.is_empty()
        && spec.size_field().is_none()
        && spec.min_angle().is_none()
        && !uv.corners
        && !uv.written
        && stats.unsampled_edges.is_empty()
        && let Ok((_, round, ..)) = &made
        && !round.unmeshed.is_empty()
        && jobs
            .iter()
            .any(|(_, w)| matches!(w, Work::Grid(g, None) if !g.creases.is_empty()))
        && stats.relaxed_faces.is_empty()
        && round.unmeshed.iter().all(|r| {
            let folded = match &r.reason {
                TessError::Defect(TessDefect::Refinement { cell, .. }) => {
                    matches!(cell.check, crate::error::RefinementCheck::Fold)
                }
                TessError::Defect(TessDefect::Folded { .. }) => true,
                _ => false,
            };
            folded
                && body
                    .face(face_id(r.face))
                    .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
        })
    {
        let other = wire_levels_for(
            executor,
            body,
            spec,
            |f| kept(&keep, f),
            &grids,
            stations,
            None,
            proofs,
            None,
            budget,
            stop,
        )?;
        let mut wire = (other.mesh, other.params);
        let candidate = plan_all(
            executor,
            body,
            spec,
            &jobs,
            display,
            true,
            &keep,
            uv,
            Lenient::No,
            None,
            &mut wire,
            budget,
            stop,
        );
        match candidate {
            Ok(valid) if valid.1.unmeshed.is_empty() => made = Ok(valid),
            Err(e) if e.ends_run() => return Err(e),
            _ => {}
        }
    }
    let (mut mesh, round, written, _) = made?;
    // A collapsed edge (a sphere's or a cone's pole) is not drawn: a display mesh has no
    // polyline for it, as the pin's plan has none (PF4707). It stays in the topology, and its
    // vertex is the mesh's point all the same.
    mesh.edges.retain(|line| {
        body.edge(edge_id(line.edge))
            .is_none_or(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
    });
    stats.planar = round.planar;
    stats.curved = round.curved;
    stats.grid = round.grid;
    stats.unmeshed.extend(round.unmeshed);
    stats.lenient = round.lenient;
    stats.owed = round.owed;
    stats.unshaped = round.unshaped;
    stats.over_chord = round.over_chord;
    stats.over_chord_basis = round.over_chord_basis;
    stats.side_middle_basis = round.side_middle_basis;
    stats.folds_held = round.folds_held;
    stats.folds_held.sort_unstable();
    stats.folds_held.dedup();
    stats.folds_basis = stats.folds_held.first().and_then(|_| grids.folds());
    stats.searched = round.searched;
    stats.averaged_poles = round.averaged_poles;
    stats.pinched = round.pinched;
    stats.unmeshed.sort_unstable_by_key(|r| r.face);
    // As drawn: a round's cut of a short edge gives it a point.
    stats.short_edges.retain(|e| {
        let line = mesh.edges.iter().find(|l| l.edge == *e);
        line.is_some_and(|l| l.points.len() < 3)
    });
    Ok((mesh, stats, written))
}

/// A sampled corner on a narrow strip. `near` lies across the short
/// side, `chord` runs away from that side, and `split` is the proposed
/// visibility cut, possibly on the opposite rail.
#[derive(Clone, Copy)]
struct TipChord {
    near: usize,
    chord: [usize; 2],
    ends: [u32; 2],
    split: Option<Split>,
}

/// Match the station of one cusp rail on its neighbour. Project only
/// along a common advancing parameter. This is a proposal, not a
/// certificate: the cutter evaluates the actual 3D curves, merges
/// requests and checks spacing before either face is triangulated.
fn paired_station(uv: &[Point2], a: TipChord, b: TipChord) -> Option<Split> {
    let station = a.split?;
    if a.chord[0] == b.chord[0]
        || (a.near != b.near && a.near != b.chord[0] && b.near != a.chord[0])
    {
        return None;
    }
    let (from, to) = if station.ends == a.ends {
        (a, b)
    } else if station.ends == b.ends {
        (b, a)
    } else {
        return None;
    };
    let [a, b] = from.chord;
    let [p, q] = [*uv.get(a)?, *uv.get(b)?];
    let [a, b] = to.chord;
    let [s, t] = [*uv.get(a)?, *uv.get(b)?];
    let horizontal = (q.x - p.x).abs() > (q.y - p.y).abs();
    let axis = |u: Point2| if horizontal { u.x } else { u.y };
    let stride = axis(q) - axis(p);
    let extent = axis(t) - axis(s);
    if stride.signum() != extent.signum() || extent == 0. || stride == 0. {
        return None;
    }
    let at = (axis(p) + stride * station.at - axis(s)) / extent;
    (0. < at && at < 1.).then_some(Split { ends: to.ends, at })
}

/// The mesh of those of `jobs` that are kept and can be meshed on the wireframe `on`, how each
/// was meshed or why not, and the count of the mesh's first points that are the wireframe's.
/// Leaves the mesh's polylines' parameters in `on`.
fn plan_all(
    executor: Option<&dyn scx_algo::executor::Executor>,
    body: &Brep,
    spec: &TessSpec,
    jobs: &[(Face<'_>, Work<'_>)],
    display: bool,
    repair: bool,
    keep: &[bool],
    uv: Capture,
    lenient: Lenient,
    mut cache: Option<(&mut crate::DisplayCache, f64)>,
    on: &mut Wire,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Mesh, PlanStats, Captured, usize), TessError> {
    let mut scratch = FaceScratch::default();
    let mut forecast = true;
    let mut unsolved = Vec::new();
    let mut try_corner = true;
    let mut seq = look::Sequence::default();
    let concurrent = std::sync::atomic::AtomicBool::new(false);
    let future = std::sync::Mutex::new(look::Sequence::default());
    let mut narrow = Vec::new();
    let mut revised = Vec::new();
    let meshed = |mesh: &mut Mesh,
                  lines: &Lines<'_>,
                  points: &mut Points,
                  parts: &mut Parts,
                  budget: &mut Budget| {
        if points.walk.is_none()
            && display
            && spec.size_field().is_none()
            && spec.min_angle().is_none()
            && jobs.iter().any(|(_, work)| {
                matches!(work, Work::Grid(g, None) if g.is_sampled() && !g.creases.is_empty())
            })
        {
            points.walk = Some(std::sync::Arc::default());
        }
        // A station on a cusp strip is determined by the two chains
        // alone. Ask for these wire cuts before tessellating independent
        // spans, which would otherwise be immediately discarded. Keep
        // the normal route for shaped and guided runs.
        if core::mem::take(&mut forecast)
            && display
            && points.cut_folds
            && spec.size_field().is_none()
            && spec.min_angle().is_none()
            && !uv.corners
            && !uv.written
            && jobs
                .iter()
                .any(|(_, w)| matches!(w,Work::Grid(g,None) if !g.creases.is_empty()))
        {
            let mut probe = Points::default();
            probe.vertices = points.vertices;
            probe.tol = points.tol;
            let mut pending = Vec::new();
            let mut tips = Vec::new();
            for &(f, ref job) in jobs {
                let Work::Grid(grid, None) = job else {
                    continue;
                };
                if keep.get(f.id().index()) != Some(&true)
                    || !matches!(f.surface(), Surface::Nurbs(_))
                    || !grid.creases.is_empty()
                {
                    continue;
                }
                stop.check()?;
                if let Err(e) = gather(
                    mesh,
                    lines,
                    f,
                    &mut probe,
                    grid.zone,
                    &|a, b| grid.pole_steps(a, b),
                    budget,
                    stop,
                ) {
                    if e.ends_run() {
                        return Err(e);
                    }
                    continue;
                }
                probe.unresolved.extend(crate::curved::unresolved(&probe));
                probe.unresolved.sort_unstable();
                probe.unresolved.dedup();
                if !probe.strips.is_empty()
                    || f.uses()
                        .any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
                    || probe.segments.iter().any(|&[a, b]| {
                        let (Some(&x), Some(&y)) =
                            (probe.at.get(a as usize), probe.at.get(b as usize))
                        else {
                            return false;
                        };
                        (x - y).length() < grid.zone * 2. * crate::shape::SHORTEST
                    })
                {
                    narrow.push(f.id());
                }
                // At a cusp a long chord meeting a transverse side
                // too short to divide can tilt a corner triangle past
                // the same lean test used by the join. Subdivide the
                // long side together with a station on the other rail.
                let requests = tips.len();
                let mut chords = Vec::new();
                if repair || !probe.strips.is_empty() {
                    for (&[a, b], &[d, c]) in probe
                        .segments
                        .iter()
                        .zip(probe.segments.iter().cycle().skip(1))
                    {
                        stop.check()?;
                        budget.charge(1)?;
                        if b != d {
                            continue;
                        }
                        let (p, v, q) = (a as usize, b as usize, c as usize);
                        let (Some(&x), Some(&y), Some(&z), Some(&uv)) = (
                            probe.at.get(p),
                            probe.at.get(v),
                            probe.at.get(q),
                            probe.uv.get(v),
                        ) else {
                            continue;
                        };
                        let (e, h) = (x - y, z - y);
                        let (other, small, large) = if e.length_squared() > h.length_squared() {
                            (p, h, e)
                        } else {
                            (q, e, h)
                        };
                        let shortest = grid.zone * crate::shape::SHORTEST;
                        let usual = !probe.strips.is_empty()
                            && small.length() <= shortest
                            && large.length() > probe.tol.max(2. * shortest);
                        let extra = small.length() <= probe.tol && large.length() > 4. * shortest;
                        if !usual && !extra {
                            continue;
                        }
                        let Some(m) = f.surface().normal(uv, [scx_nurbs::Approach::Above; 2])
                        else {
                            continue;
                        };
                        let normal = small.cross(large);
                        let regular = usual
                            && normal.length_squared() > 0.
                            && crate::curved::leans(normal.dot(m.as_vec()), normal);
                        if (regular || extra)
                            && let (Some(&Some(a)), Some(&Some(b))) =
                                (probe.mesh.get(v), probe.mesh.get(other))
                        {
                            let far = if other == p { q } else { p };
                            let station = crate::curved::biased_tip(
                                &probe,
                                f.surface(),
                                [v, far, other],
                                grid.zone,
                                budget,
                                stop,
                            )?;
                            if !repair {
                                chords.push(TipChord {
                                    near: far,
                                    chord: [v, other],
                                    ends: [a, b],
                                    split: station,
                                });
                            }
                            if regular || station.is_some() {
                                tips.extend(station);
                                tips.push(Split {
                                    ends: [a, b],
                                    at: 0.5,
                                });
                            }
                        }
                    }
                }
                // Two blind bisections with no visible station can be
                // the start of many successive boundary refinements.
                if tips.len() - requests >= 2 && chords.iter().all(|tip| tip.split.is_none()) {
                    unsolved.push(f.id());
                }
                for &a in &chords {
                    if a.split.is_some() {
                        tips.extend(
                            chords
                                .iter()
                                .filter_map(|&b| paired_station(&probe.uv, a, b)),
                        );
                    }
                }
                pending.extend(crate::curved::stations(&probe, grid.zone));
            }
            // A station on another face cannot improve the visibility
            // of a cusp on this edge. Carry all requested stations to
            // the normal wire cutter. It orders the fractions, rejects
            // points too close together and acts on both uses.
            pending.extend(tips);
            if !pending.is_empty() {
                points.unresolved = probe.unresolved;
                points.stations = pending;
                drop_unresolved(mesh, points);
                if !points.stations.is_empty() {
                    return Ok((Vec::new(), PlanStats::default()));
                }
            }
        }
        // Use the final station layout once, before the first full
        // triangulation. A recursive forecast could fan a true fold.
        if !narrow.is_empty() && points.cut_folds {
            let ids = core::mem::take(&mut narrow);
            let hits = forecast::initial(
                jobs, keep, &ids, mesh, lines, points, budget, stop, executor,
            );
            // A forecast may fail to decide. Its completed work still counts.
            budget.charge(0)?;
            stop.check()?;
            if let Some(hits) = hits
                && !hits.is_empty()
            {
                if !points.unresolved.is_empty() {
                    revised = ids;
                }
                points.splits = hits;
                return Ok((Vec::new(), PlanStats::default()));
            }
        }
        // The revised wire can expose another unresolved section
        // inside a narrow strip. Record its exact forbidden chords
        // before any face reads them, so a later cut need not discard
        // a whole round merely because a late face extended the set.
        if !revised.is_empty() {
            let ids = core::mem::take(&mut revised);
            let mut probe = Points::default();
            probe.vertices = points.vertices;
            probe.tol = points.tol;
            for &(f, ref work) in jobs {
                if !ids.contains(&f.id()) {
                    continue;
                }
                let Work::Grid(grid, None) = work else {
                    continue;
                };
                stop.check()?;
                if let Err(e) = gather(
                    mesh,
                    lines,
                    f,
                    &mut probe,
                    grid.zone,
                    &|a, b| grid.pole_steps(a, b),
                    budget,
                    stop,
                ) {
                    if e.ends_run() {
                        return Err(e);
                    }
                    continue;
                }
                points.unresolved.extend(crate::curved::unresolved(&probe));
            }
            points.unresolved.sort_unstable();
            points.unresolved.dedup();
        }
        // Visibility can be inconclusive on both rails of a narrow
        // chart. Let that chart request its necessary boundary samples
        // before generating the adjacent large surfaces. The usual
        // checks still run on the resulting wire in the complete pass.
        if !unsolved.is_empty() && points.cut_folds {
            let mut probe = Points::default();
            probe.vertices = points.vertices;
            probe.tol = points.tol;
            probe.fan = points.fan;
            probe.cut_folds = true;
            probe.unresolved.clone_from(&points.unresolved);
            let mut wire = mesh.clone();
            for id in core::mem::take(&mut unsolved) {
                stop.check()?;
                let Some((face, work)) = jobs.iter().find(|(f, _)| f.id() == id) else {
                    continue;
                };
                match mesh_face(
                    &mut wire,
                    lines,
                    *face,
                    work,
                    &mut scratch,
                    &mut probe,
                    spec,
                    budget,
                    stop,
                ) {
                    Err(e) if e.ends_run() => return Err(e),
                    Err(_) => {
                        probe.awaiting.clear();
                        break;
                    }
                    Ok(()) => {}
                }
            }
            if !probe.awaiting.is_empty()
                && probe.unresolved == points.unresolved
                && probe.splits.iter().chain(&probe.stations).all(|s| {
                    s.ends
                        .iter()
                        .all(|&id| (id as usize) < mesh.positions.len())
                })
            {
                drop_unresolved(mesh, &mut probe);
                if !probe.splits.is_empty() || !probe.stations.is_empty() {
                    unsolved = probe.awaiting;
                    points.splits = probe.splits;
                    points.stations = probe.stations;
                    return Ok((Vec::new(), PlanStats::default()));
                }
            }
        }
        // Do not consume the display cache until the complete pass.
        let mut first = cache.take();
        let wire = mesh.positions.len();
        if let Some((c, most)) = first.as_mut() {
            c.begin(body, spec, *most, mesh, lines, parts);
        }

        let mut delayed = Vec::new();
        let defer_cuts = first.is_some();
        let mut spare;
        if let Some(exec) = executor
            && display
            && budget.limit() == u64::MAX
            && spec.size_field().is_none()
            && spec.min_angle().is_none()
            && !uv.corners
            && !uv.written
            && !stop.is_set()
        {
            let cache = if let Some((c, _)) = first.as_mut() {
                &mut **c
            } else {
                spare = crate::DisplayCache::default();
                if concurrent.load(std::sync::atomic::Ordering::Relaxed) {
                    future
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner)
                        .get(
                            body, spec, mesh, lines, points, jobs, parts, &mut spare, keep, exec,
                            stop,
                        );
                    seq.get(
                        body, spec, mesh, lines, points, jobs, parts, &mut spare, keep, exec, stop,
                    );
                }
                &mut spare
            };
            // Prioritize long boundaries first, bounding duplicate wire
            // storage independently of the face count. Results are put
            // back into the original order before consuming any cache.
            let mut pending: Vec<_> = jobs
                .iter()
                .filter(|(face, work)| {
                    keep.get(face.id().index()) == Some(&true)
                        && !parts.ready(face.id())
                        && !matches!(work, Work::Grid(_, Some(_)))
                })
                .map(|job| {
                    let count = job
                        .0
                        .uses()
                        .filter_map(|u| {
                            let line = *lines.line_of.get(u.edge().id().index())?;
                            // Parameters count the interior samples only. Even
                            // a short edge contributes its corner to the ring.
                            Some(lines.params.get(line)?.len().saturating_add(1))
                        })
                        .sum::<usize>();
                    let net = job
                        .0
                        .surface()
                        .exact_net()
                        .map_or(0, |n| n.points().points().len() / 8);
                    (std::cmp::Reverse(count.saturating_add(net)), job)
                })
                .collect();
            let cap = (262144 / mesh.positions.len().max(1)).min(16);
            pending.sort_by_key(|x| x.0);
            if pending.len() >= 2 && cap >= 2 {
                use std::sync::atomic::{AtomicUsize, Ordering};
                // Bound concurrent copies of the wire independently of
                // the job count. The executor may run serially or omit
                // work. Only complete parts can replace a normal job.
                let assists: Vec<_> = pending
                    .iter()
                    .enumerate()
                    .filter_map(|(i, (_, job))| {
                        let (face, work) = *job;
                        let surface = face.surface();
                        let eligible = match (surface, work) {
                            (Surface::Nurbs(n), Work::Grid(grid, None)) => {
                                grid.is_sampled()
                                    && !grid.ask().is_set()
                                    && (n.points().points().len() >= 512
                                        || grid.lattice_sites() >= 384)
                            }
                            (Surface::Torus(t), Work::Curved(rules)) => {
                                t.pole().is_none() && rules.is_apart()
                            }
                            _ => false,
                        };
                        eligible.then(|| {
                            (
                                i,
                                surface,
                                work,
                                std::sync::Arc::new(crate::curved::Assist::default()),
                            )
                        })
                    })
                    .take(4)
                    .collect();
                let cursor = AtomicUsize::new(0);
                let outputs: Vec<_> = pending.iter().map(|_| std::sync::OnceLock::new()).collect();
                let limit = budget.remaining();
                let cut = points.cut_folds;
                let slots = if assists.is_empty() {
                    pending.len()
                } else {
                    pending.len().saturating_add(assists.len() * 2)
                };
                // Executor also admits serial, single-worker, and threadless targets.
                // Only prepare future wires if face workers actually overlapped.
                let busy = AtomicUsize::new(0);
                let overlap = std::sync::atomic::AtomicBool::new(false);
                exec.scope(cap.min(slots), &|_| {
                    if busy.fetch_add(1, Ordering::Relaxed) != 0 {
                        overlap.store(true, Ordering::Relaxed);
                    }
                    let mut reusable = None;
                    loop {
                        if !stop.is_set()
                            && assists.iter().any(|(_, surface, work, h)| match work {
                                Work::Grid(grid, None) => h.help(surface, grid),
                                Work::Curved(rules) => h.help_round(surface, rules),
                                _ => false,
                            })
                        {
                            continue;
                        }
                        let i = cursor.fetch_add(1, Ordering::Relaxed);
                        if stop.is_set() {
                            break;
                        }
                        if i >= pending.len() {
                            // Only an already-running independent face can be
                            // awaited. The owner never calls the executor or
                            // waits for a helper, including on early return.
                            if assists.iter().any(|(_, _, _, h)| h.await_job()) {
                                continue;
                            }
                            break;
                        }
                        let owner = assists.iter().find(|e| e.0 == i).map(|e| &e.3);
                        let _pending = owner.map(|h| h.begin());

                        // Each successful part only appends vertices, triangles and
                        // their attributes. Restore the worker's immutable wire prefix
                        // between jobs, exactly as for a serial face rollback.
                        let m = reusable.get_or_insert_with(|| mesh.clone());
                        m.positions.truncate(mesh.positions.len());
                        m.triangles.truncate(mesh.triangles.len());
                        m.normals.truncate(mesh.normals.len());
                        m.face_of.truncate(mesh.face_of.len());
                        m.chord_bound.truncate(mesh.chord_bound.len());
                        let mut p = Points::default();
                        p.assist = owner.cloned();
                        p.walk.clone_from(&points.walk);
                        p.unresolved.clone_from(&points.unresolved);
                        p.fan = spec.pole_angle();
                        p.cut_folds = cut;
                        p.tol = spec.chord().mm();
                        p.vertices = body.vertices().len();
                        let Some((_, (face, work))) = pending.get(i).copied() else {
                            break;
                        };
                        let mut local = Parts::default();
                        let mut left = Budget::new(limit);
                        cache.prepare_interior(*face, &mut p);
                        let mut scratch = FaceScratch::default();
                        if local
                            .face(m, &mut p, face.id(), &mut left, |mesh, points, budget| {
                                mesh_face(
                                    mesh,
                                    lines,
                                    *face,
                                    work,
                                    &mut scratch,
                                    points,
                                    spec,
                                    budget,
                                    stop,
                                )
                            })
                            .is_ok()
                        {
                            if let Some(data) = local.prepare(m, &p)
                                && let Some(slot) = outputs.get(i)
                            {
                                slot.set(data).ok();
                            }
                        } else {
                            reusable = None;
                        }
                    }
                    busy.fetch_sub(1, Ordering::Relaxed);
                });
                if overlap.into_inner() {
                    concurrent.store(true, Ordering::Relaxed);
                }
                let mut ordered: Vec<_> = pending.into_iter().zip(outputs).collect();
                ordered.sort_by_key(|((_, job), _)| job.0.id().index());
                for ((_, (face, _)), out) in ordered {
                    if let Some(built) = out.into_inner() {
                        if defer_cuts && built.awaiting_cut() {
                            // A pending face formerly ran in the serial walk.
                            // Charge its cache allowance at the same point.
                            let index = face.id().index();
                            if delayed.len() <= index {
                                delayed.resize_with(index + 1, || None);
                            }
                            if let Some(slot) = delayed.get_mut(index) {
                                *slot = Some(built);
                            }
                        } else {
                            parts.adopt(built, cache);
                        }
                    }
                }
            }
        }
        parts.reserve_prepared(mesh);
        let mut round = PlanStats::default();
        let mut ids = Vec::with_capacity(jobs.len());
        for (face, work) in jobs {
            if !keep.get(face.id().index()).copied().unwrap_or(false) {
                continue;
            }
            stop.check()?;
            let at = [
                mesh.positions.len(),
                mesh.triangles.len(),
                mesh.chord_bound.len(),
            ];
            let back = |mesh: &mut Mesh, points: &mut Points| {
                // Back to the mesh before the face: its points and triangles go with it.
                let [p, t, c] = at;
                mesh.positions.truncate(p);
                mesh.triangles.truncate(t);
                mesh.normals.truncate(t);
                if let Some(k) = points.corners.as_mut() {
                    k.truncate(t);
                }
                mesh.face_of.truncate(t);
                mesh.chord_bound.truncate(c);
            };
            if let Some(item) = delayed.get_mut(face.id().index()).and_then(Option::take)
                && let Some((c, _)) = first.as_mut()
                && item.fits_walk(points, c, budget)
            {
                parts.adopt(item, c);
            }
            let mut made = parts.face(mesh, points, face.id(), budget, |mesh, points, budget| {
                points.interior = crate::curved::Interior::default();
                if let Some((c, _)) = first.as_ref() {
                    c.prepare_interior(*face, points);
                }
                let result = mesh_face(
                    mesh,
                    lines,
                    *face,
                    work,
                    &mut scratch,
                    points,
                    spec,
                    budget,
                    stop,
                );
                if let Some((c, _)) = first.as_mut() {
                    c.charge_interior(points);
                }
                result
            });
            // The pin's last resort (`plan_or_fill`): a face whose boundary still crosses
            // itself once the edges are mended is filled leniently, and named with its first
            // refusal.
            if lenient == Lenient::Yes
                && let Err(first @ TessError::Defect(TessDefect::Crossing { .. })) = made
            {
                back(mesh, points);
                points.lenient = Lenient::Yes;
                let again = mesh_face(
                    mesh,
                    lines,
                    *face,
                    work,
                    &mut scratch,
                    points,
                    spec,
                    budget,
                    stop,
                );
                points.lenient = Lenient::No;
                made = match again {
                    Ok(()) => {
                        round.lenient.push(RefusedFace {
                            face: face_index(face.id()),
                            reason: first,
                        });
                        round.owed = Some(Owed::LenientFill);
                        Ok(())
                    }
                    Err(e) if e.ends_run() => Err(e),
                    Err(_) => {
                        back(mesh, points);
                        Err(first)
                    }
                };
            }
            match made {
                Ok(()) => {
                    ids.push(face.id());
                    match work {
                        Work::Plane(..) => round.planar += 1,
                        Work::Curved(_) => round.curved += 1,
                        Work::Grid(..) => round.grid += 1,
                    }
                    FaceRecord::read(*face, work, points, spec).put(&mut round);
                }
                Err(e) if e.ends_run() => return Err(e),
                Err(reason) => {
                    back(mesh, points);
                    round.unmeshed.push(RefusedFace {
                        face: face_index(face.id()),
                        reason,
                    });
                }
            }
        }
        if let Some((c, most)) = first {
            c.finish(body, spec, most, wire, mesh, lines, points, parts);
        }
        if display
            && points.cut_folds
            && points.awaiting.is_empty()
            && points.splits.is_empty()
            && points.stations.is_empty()
            && points.flat.is_empty()
            && !points.beside.is_empty()
        {
            let folds = folded(mesh, points);
            // If both splines flag the very same chord, asking either
            // to move interior points first can repeat a long sequence
            // of refinements against the old chord. Split their common
            // boundary in the ordinary wire pass, then check both faces.
            // Predict only once. Repeating this step can multiply folded
            // elements before a local repair can move interior points.
            if try_corner
                && !folds.is_empty()
                && folds.len() <= 64
                && folds.iter().all(|a| {
                    a.side.iter().all(|&i| (i as usize) < wire)
                        && {
                            let [i, j] = a.side;
                            let (Some(&p), Some(&q)) = (
                                mesh.positions.get(i as usize),
                                mesh.positions.get(j as usize),
                            ) else {
                                return false;
                            };
                            points.unresolved.binary_search(&side_key(p, q)).is_err()
                                && (p - q).length()
                                    > crate::shape::SHORTEST * spec.resolution().zone().mm()
                        }
                        && body
                            .face(a.face)
                            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
                        && folds.iter().any(|b| b.face != a.face && b.side == a.side)
                })
            {
                try_corner = false;
                points.splits.extend(folds.iter().map(|f| Split {
                    ends: f.side,
                    at: 0.5,
                }));
            }
        }
        if concurrent.load(std::sync::atomic::Ordering::Relaxed) {
            seq.note(points);
        }
        Ok((ids, round))
    };
    let met = |run: &mut Run<(Vec<FaceId>, PlanStats)>, budget: &mut Budget| {
        let (ids, round) = &mut run.out;
        for face in core::mem::take(&mut run.points.flat) {
            // Out of the finished mesh, as a face that failed is out of its round's.
            let kept = run.points.corners.as_mut().map(core::mem::take);
            let span = replace(&mut run.mesh, body.vertices().len(), face, |mesh| {
                mesh.chord_bound
                    .push((face_index(face), Length::from_mm(0.0)));
                Ok(())
            })?;
            splice(&mut run.points.corners, kept, span, face)?;
            run.mesh.chord_bound.retain(|c| c.0 != face_index(face));
            ids.retain(|f| *f != face);
            forget(round, face_index(face));
            round.planar -= 1;
            round.unmeshed.push(RefusedFace {
                face: face_index(face),
                reason: TessError::Defect(TessDefect::Duplicate {
                    face: face_index(face),
                }),
            });
        }
        let ids = core::mem::take(&mut run.out.0);
        // A face filled leniently does not hold its boundary's sides: its edges are met by
        // its neighbours alone, as a face left out's are.
        let lenient = &run.out.1.lenient;
        let held: Vec<FaceId> = ids
            .iter()
            .copied()
            .filter(|f| lenient.iter().all(|l| l.face != face_index(*f)))
            .collect();
        let mender = executor
            .filter(|_| display && concurrent.load(std::sync::atomic::Ordering::Relaxed))
            .map(|e| (e, &future));
        let met = meet(body, spec, &held, jobs, display, run, budget, stop, mender);
        let (_, round) = &mut run.out;
        // A face whose mend refused is out of the mesh already ([`mend`]): out of the round's
        // faces too, named as a face that failed in its round is.
        let mut ids = ids;
        // A face meshed again is named by what stands in the mesh, not by what it replaced.
        for again in core::mem::take(&mut run.points.replaced) {
            again.replace(round);
        }
        for refused in core::mem::take(&mut run.points.refused) {
            let face = refused.face;
            if !ids.contains(&face_id(face)) {
                continue;
            }
            ids.retain(|f| *f != face_id(face));
            forget(round, face);
            match jobs
                .iter()
                .find(|(f, _)| f.id() == face_id(face))
                .map(|(_, w)| w)
            {
                Some(Work::Plane(..)) => round.planar -= 1,
                Some(Work::Curved(_)) => round.curved -= 1,
                Some(Work::Grid(..)) => round.grid -= 1,
                None => {}
            }
            round.unmeshed.push(refused);
        }
        run.out.0 = ids;
        met
    };
    let mut run = rounds(body, spec, uv, on, budget, meshed, met)?;
    let (_, mut round) = core::mem::take(&mut run.out);
    round.pinched = run.pinched;
    let mut searched = core::mem::take(&mut run.points.searched);
    searched.sort_unstable();
    searched.dedup();
    if !searched.is_empty() {
        round.owed.get_or_insert(Owed::UvGridStart);
    }
    round.searched = searched;
    on.1 = run.params;
    Ok((
        run.mesh,
        round,
        Captured {
            written: run.points.written.take().unwrap_or_default(),
            corners: run.points.corners.take().unwrap_or_default(),
        },
        run.wire_points,
    ))
}

/// What a plan names of one meshed face ([`PlanStats`]), read off its meshing's [`Points`].
pub(crate) struct FaceRecord {
    face: FaceIndex,
    /// Its sag where its lattice was thinned or its refinement stopped short, and the cap's basis.
    over: Option<(OverChord, Option<Basis>)>,
    /// It kept a triangle facing away.
    folded: bool,
    /// The side middle's basis, where its sides were read at their middles alone.
    side_middle: Option<Basis>,
    unshaped: Option<Unshaped>,
    averaged: Vec<AveragedPole>,
}

impl FaceRecord {
    /// The record of `face`, just meshed as `work` into `points`.
    fn read(face: Face<'_>, work: &Work<'_>, points: &mut Points, spec: &TessSpec) -> Self {
        let face = face_index(face.id());
        // A capped face's sag: a sampled grid's, or (PF4476) an analytic face's sampled bound's.
        let thinned = match work {
            Work::Grid(grid, _) => grid.thinned(),
            _ => None,
        };
        // Named where the face's lattice was thinned or its refinement stopped short; a sampled
        // face that met the chord within the cap is as any other.
        let over = match (points.over, work) {
            (Some(o), Work::Grid(..) | Work::Curved(_)) if o.capped || thinned.is_some() => {
                let named = OverChord {
                    face,
                    sag: Length::from_mm(o.sag),
                    within: o.unmeasured == 0 && o.sag <= spec.chord().mm() * (1.0 + SLACK),
                    caps: thinned
                        .into_iter()
                        .chain(o.capped.then_some(RefineCap::Refine))
                        .collect(),
                };
                Some((named, o.basis))
            }
            _ => None,
        };
        // The display fold's decision site (PF4501): a face that kept a triangle facing away,
        // held by its sag under the site's Sample arm.
        let keeps_folds = match work {
            Work::Curved(rules) => rules.folds,
            Work::Grid(grid, _) => grid.folds().is_some(),
            Work::Plane(..) => false,
        };
        // The side middle's bound site (PF4310 (b)): a sampled grid's sides read at their
        // middles alone where the mode takes the site.
        let side_middle = match work {
            Work::Grid(grid, _) if grid.is_sampled() => grid.side_reads().1,
            _ => None,
        };
        Self {
            face,
            over,
            folded: points.folded && keeps_folds,
            side_middle,
            unshaped: points.unshaped.map(|angle| Unshaped {
                face,
                angle,
                limits: points.limits.clone(),
            }),
            averaged: points
                .averaged
                .drain(..)
                .map(|a| AveragedPole {
                    face,
                    point: a.point,
                    uv: a.uv,
                    reason: a.reason,
                })
                .collect(),
        }
    }

    /// Adds the record to `round`'s.
    fn put(self, round: &mut PlanStats) {
        if let Some((over, basis)) = self.over {
            round.over_chord.push(over);
            if basis.is_some() {
                round.over_chord_basis = basis;
            }
        }
        if self.folded {
            round.folds_held.push(self.face);
        }
        if self.side_middle.is_some() {
            round.side_middle_basis = self.side_middle;
        }
        round.unshaped.extend(self.unshaped);
        round.averaged_poles.extend(self.averaged);
    }

    /// Puts the record in the place of the face's old one in `round`, a face meshed again.
    fn replace(self, round: &mut PlanStats) {
        forget(round, self.face);
        self.put(round);
        // In the faces' order, as a round names them.
        round.over_chord.sort_by_key(|o| o.face);
        round.unshaped.sort_by_key(|u| u.face);
        round.averaged_poles.sort_by_key(|a| a.face);
    }
}

/// Takes what `round` names of `face` out: the face is out of its mesh, or meshed again.
fn forget(round: &mut PlanStats, face: FaceIndex) {
    round.over_chord.retain(|o| o.face != face);
    if round.over_chord.is_empty() {
        round.over_chord_basis = None;
    }
    round.folds_held.retain(|f| *f != face);
    round.unshaped.retain(|u| u.face != face);
    round.averaged_poles.retain(|a| a.face != face);
}

/// How `face` is triangulated under `spec`, or `None` for a kind with no bound.
fn work_of<'b>(face: Face<'b>, spec: &TessSpec, grids: &'b Grids) -> Option<Work<'b>> {
    let surface = face.surface();
    if let Surface::Plane(plane) = surface {
        Some(Work::Plane(plane, grids.plane_fill()))
    } else if let Some(rules) = if grids.most().is_finite() {
        Rules::for_display(face, spec)
    } else {
        Rules::for_face(face, spec)
    } {
        // perf: a display mesh spaces the lattice at the pin's size (PF2607): fewer triangles
        // and less work on most bodies, but the notched block's rounds
        // (`rails_run_along_each_other`) take +40% instructions for 774 triangles, not 1454.
        Some(Work::Curved(
            rules
                .with_most(grids.most())
                .with_cap(grids.refine_cap())
                .with_folds(grids.folds().is_some()),
        ))
    } else {
        grids.of(face, spec).map(|g| Work::Grid(g, None))
    }
}

/// Each curved face a crowded face's relaxing reached ([`wire_levels_for`], the Sample arm)
/// held to the turning bound relaxed to its edges' level ([`TessSpec::relaxed`]), as the pin's
/// face keeps the nodes its relaxed edges got: otherwise its triangles would cut those edges
/// back to the full bound. A plane has no turning bound; a NURBS face keeps its grid (the pin
/// relaxes only edges). Gives every face with a level, relaxed, in face order.
fn relax_jobs<'b>(
    jobs: &mut [(Face<'b>, Work<'b>)],
    levels: &[u8],
    spec: &TessSpec,
    grids: &'b Grids,
) -> Vec<FaceIndex> {
    let mut relaxed = Vec::new();
    for (face, work) in jobs {
        let level = levels.get(face.id().index()).copied().unwrap_or(0);
        if level == 0 {
            continue;
        }
        relaxed.push(face_index(face.id()));
        if matches!(work, Work::Curved(_))
            && let Some(rules) = Rules::of(face.surface(), &spec.relaxed(level))
        {
            *work = Work::Curved(
                rules
                    .with_most(grids.most())
                    .with_cap(grids.refine_cap())
                    .with_folds(grids.folds().is_some()),
            );
        }
    }
    relaxed.sort_unstable();
    relaxed
}

fn unsupported(face: Face<'_>) -> TessError {
    TessError::Unsupported(TessUnsupported::FaceKind {
        face: face_index(face.id()),
        kind: SurfaceKind::of(face.surface()),
    })
}

/// Each edge slot's place in `mesh.edges`, `usize::MAX` for none.
pub(crate) fn lines_of(body: &Brep, mesh: &Mesh) -> Vec<usize> {
    let mut line_of = vec![usize::MAX; body.edge_slots()];
    for (i, line) in mesh.edges.iter().enumerate() {
        if let Some(slot) = line_of.get_mut(line.edge.index()) {
            *slot = i;
        }
    }
    line_of
}

/// The most rounds of edge cuts shaping asks for ([`crate::shape`]) before what is left
/// sharper is named.
pub(crate) const CUT_ROUNDS: usize = 16;

/// A meshed body before its faces are checked to meet.
struct Run<T> {
    mesh: Mesh,
    /// The wireframe's sample parameters, as [`wire`] gives them, edge cuts included.
    params: Vec<Vec<f64>>,
    points: Points,
    /// What the faces' closure returned.
    out: T,
    /// The count of the mesh's first points that are the wireframe's.
    wire_points: usize,
    /// The edge segments where the faces touch ([`pinch`]), as [`meet`] last found them.
    pinched: Vec<PinchedSide>,
}

/// Meshes the faces by `run` onto the wireframe `on`, taken out of it, and checks them by
/// `finish`, which answers the triangles still folded back on another face's ([`meet`]).
/// While a shaped face asks for an edge cut, or a fold is left, and [`CUT_ROUNDS`] allow, cuts
/// those edges and runs again from the wireframe. A fold left after the mend leans on an edge
/// segment, which is halved: a long segment of a curved edge leaves the triangle on its chord
/// nearly flat where its face narrows to a wedge against the next face, and a shorter one sags
/// less than the wedge is wide. A face `finish` meshes again may ask for a cut as well, and is
/// meshed on it in another round. A face left unfinished for a cut ([`Points::awaiting`]) is
/// always meshed again, on the wire as it is if the cut is not made: at the last round it is
/// finished without one or refused. A fold left at the last round is [`TessDefect::Folded`].
/// Unshaped, the first run is on `wire` itself. An error leaves the wireframe in `on`, unshaped
/// with what was added to it, unless an edge of it was cut or the faces were meshed.
fn rounds<T>(
    body: &Brep,
    spec: &TessSpec,
    uv: Capture,
    on: &mut Wire,
    budget: &mut Budget,
    mut run: impl FnMut(
        &mut Mesh,
        &Lines<'_>,
        &mut Points,
        &mut Parts,
        &mut Budget,
    ) -> Result<T, TessError>,
    mut finish: impl FnMut(&mut Run<T>, &mut Budget) -> Result<Vec<Again>, TessError>,
) -> Result<Run<T>, TessError> {
    let line_of = lines_of(body, &on.0);
    let mut points = Points::default();
    // Read by each face as its kind is shaped ([`mesh_face`]).
    points.shape = None;
    points.fan = spec.pole_angle();
    points.tol = spec.chord().mm();
    points.vertices = body.vertices().len();
    points.written = uv.written.then(Vec::new);
    points.corners = uv.corners.then(Vec::new);
    let (mut wire, mut params) = core::mem::take(on);
    let mut parts = Parts::default();
    let mut cuts = 0;
    loop {
        // Unshaped and uncut, the faces are meshed onto the wireframe itself: it is the mesh's
        // first points and its polylines.
        let first = spec.min_angle().is_none() && cuts == 0;
        let mut mesh = if first {
            core::mem::take(&mut wire)
        } else {
            wire.clone()
        };
        let wire_points = mesh.positions.len();
        let lines = Lines {
            line_of: &line_of,
            params: &params,
        };
        points.cut_folds = cuts < CUT_ROUNDS;
        let known = points.unresolved.len();
        points.awaiting.clear();
        points.beside.clear();
        points.flat.clear();
        points.refused.clear();
        points.replaced.clear();
        if let Some(w) = points.written.as_mut() {
            w.clear();
        }
        if let Some(k) = points.corners.as_mut() {
            k.clear();
        }
        let out = match run(&mut mesh, &lines, &mut points, &mut parts, budget) {
            Ok(out) => out,
            Err(e) => {
                if cuts == 0 {
                    *on = (if first { mesh } else { wire }, params);
                }
                return Err(e);
            }
        };
        let mut done = Run {
            mesh,
            params,
            points,
            out,
            wire_points,
            pinched: Vec::new(),
        };
        // A face meshed before a cusp strip's face in this round may have asked a cut of the
        // strip's unresolved part ([`crate::curved::Points::unresolved`]): it is not made.
        // Its face is unfinished all the same ([`Points::awaiting`]) and is meshed again, with
        // every such part known.
        drop_unresolved(&done.mesh, &mut done.points);
        let none = |p: &Points| p.splits.is_empty() && p.stations.is_empty();
        let asked = !(none(&done.points) && done.points.awaiting.is_empty());
        if !asked || cuts >= CUT_ROUNDS {
            // The mend may mesh faces again in place: every face is meshed in the next round.
            parts.clear();
            let folds = finish(&mut done, budget)?;
            let leaned = folds.iter().map(|f| Split {
                ends: f.side,
                at: 0.5,
            });
            let leaned = leaned.filter(|s| s.ends.iter().all(|&i| (i as usize) < wire_points));
            done.points.splits.extend(leaned);
            // Nor is a cut of that part made that a face meshed again by `finish` asked, or a
            // fold left leans on.
            drop_unresolved(&done.mesh, &mut done.points);
            let last = cuts >= CUT_ROUNDS;
            // A face `finish` meshed again can be unfinished with no fold left on another face:
            // that mesh is never given out.
            let awaiting = done.points.awaiting.first().copied();
            if let Some(face) = folds.first().map(|f| f.face).or(awaiting) {
                if last || (none(&done.points) && awaiting.is_none()) {
                    return Err(TessError::Defect(TessDefect::Folded {
                        face: face_index(face),
                    }));
                }
            } else if last || none(&done.points) {
                return Ok(done);
            }
        }
        let Run {
            mut mesh,
            params: p,
            points: q,
            ..
        } = done;
        (params, points) = (p, q);
        if first {
            wire = Mesh {
                positions: mesh
                    .positions
                    .get(..wire_points)
                    .unwrap_or_default()
                    .to_vec(),
                edges: core::mem::take(&mut mesh.edges),
                ..Mesh::default()
            };
        }
        let halves = halves(&wire, &mut points.splits, &mut points.stations);
        let put = cut_edges(body, &mut wire, &mut params, &halves)?;
        // Only the faces of the edges cut are meshed again (the pin's `again`); a cut keeps
        // each polyline's place and edge.
        parts.keep(
            body,
            &mesh,
            &points,
            &wire.edges,
            halves.iter().map(|c| c.line),
            &put.moved,
            wire.positions.len(),
        );
        // With nothing put in, another round would ask the same: what is left is named now.
        // Not so where every cut asked was taken out for a part found unresolved since the
        // round began: a face meshed before it may ask another.
        let found = halves.is_empty() && points.unresolved.len() > known;
        cuts = if put.any || found {
            cuts + 1
        } else {
            CUT_ROUNDS
        };
    }
}

/// Takes out of the cuts asked those of a cusp strip's unresolved part
/// ([`crate::curved::Points::unresolved`]), which none is made of.
fn drop_unresolved(mesh: &Mesh, points: &mut Points) {
    let unresolved = &points.unresolved;
    if unresolved.is_empty() {
        return;
    }
    let at = |i: u32| mesh.positions.get(i as usize).copied();
    let kept = |c: &Split| match (at(c.ends[0]), at(c.ends[1])) {
        (Some(p), Some(q)) => unresolved.binary_search(&side_key(p, q)).is_err(),
        _ => true,
    };
    points.splits.retain(kept);
    points.stations.retain(kept);
}

/// The wireframe segments named in `splits` and `stations` (both emptied), each cut, read the
/// way its polyline runs: a segment with stations at each of them (once each, whichever end
/// it is read from), in order along it, else at the first fraction `splits` asks of it.
fn halves(wire: &Mesh, splits: &mut Vec<Split>, stations: &mut Vec<Split>) -> Vec<Cut> {
    let key = |s: &Split| (s.ends[0].min(s.ends[1]), s.ends[0].max(s.ends[1]));
    splits.sort_by_key(key);
    splits.dedup_by_key(|s| key(s));
    // Each station read from its smaller end, so one asked from either end is one cut.
    for s in stations.iter_mut() {
        if s.ends[0] > s.ends[1] {
            *s = Split {
                ends: [s.ends[1], s.ends[0]],
                at: 1.0 - s.at,
            };
        }
    }
    stations.sort_by(|a, b| a.ends.cmp(&b.ends).then(a.at.total_cmp(&b.at)));
    stations.dedup_by(|a, b| a.ends == b.ends && a.at.to_bits() == b.at.to_bits());
    let mut cuts = Vec::with_capacity(splits.len() + stations.len());
    for (line, l) in wire.edges.iter().enumerate() {
        for (segment, w) in l.points.windows(2).enumerate() {
            let [p, q] = *w else { continue };
            let k = (p.min(q), p.max(q));
            let from = stations.partition_point(|s| key(s) < k);
            let mine: Vec<Split> = stations
                .iter()
                .skip(from)
                .take_while(|s| key(s) == k)
                .copied()
                .collect();
            let asked = if mine.is_empty() {
                splits
                    .binary_search_by_key(&k, key)
                    .ok()
                    .and_then(|i| splits.get(i))
                    .map_or_else(Vec::new, |s| vec![*s])
            } else {
                mine
            };
            let first = cuts.len();
            for split in asked {
                let at = if split.ends == [p, q] {
                    split.at
                } else {
                    1.0 - split.at
                };
                cuts.push(Cut {
                    line,
                    segment,
                    at,
                    place: from_low(split.ends, split.at),
                    vertex: None,
                });
            }
            if let Some(mine) = cuts.get_mut(first..) {
                mine.sort_by(|a, b| a.at.total_cmp(&b.at));
            }
        }
    }
    splits.clear();
    stations.clear();
    cuts
}

/// Puts the points of `cuts` ([`Cut::order`]) into `wire`'s polylines, keeping its layout (the
/// vertices, then each edge's samples in order). A segment's parts keep the edge's chord bound:
/// every curve's bound grows with the step. A vertex put in adds its distance from the curve.
/// A cut at its segment's end makes that end, a sample, its vertex, wherever the sample is.
///
/// Two straight edges with one segment between the same points (one runs back along the other)
/// keep one: a place asked of both ([`Cut::place`]) is put in on both, at the first one's point,
/// or on neither ([`straight_places`]).
///
/// A point of the curve that is a place the edge has already is not put in, by the rule of every
/// other sample ([`crate::edge::place_of`]): at a vertex of the edge a second point would leave
/// the faces beside it out (PF7205). A node named ([`Cut::vertex`]) is another polyline's, put
/// in wherever it is.
fn cut_edges(
    body: &Brep,
    wire: &mut Mesh,
    params: &mut [Vec<f64>],
    cuts: &[Cut],
) -> Result<Put, TessError> {
    let vertices = body.vertices().len();
    let zone = body.resolution().zone().mm();
    let mut any = false;
    let mut positions: Vec<Point3> = wire.positions.get(..vertices).unwrap_or_default().to_vec();
    // The new index of each sample.
    let mut moved: Vec<Option<u32>> = vec![None; wire.positions.len()];
    // The point of each place put into straight segments, and its index once it has one.
    let mut shared = straight_places(body, wire, params, cuts, zone);
    // A sample a cut at its segment's end names (a touch at a node) is that node, of lower
    // index, so a chain of names ends.
    let mut named: BTreeMap<u32, u32> = BTreeMap::new();
    for cut in cuts.iter().filter(|c| c.at >= 1.0) {
        let end = wire
            .edges
            .get(cut.line)
            .and_then(|l| l.points.get(cut.segment + 1));
        if let (Some((v, _)), Some(&q)) = (cut.vertex, end)
            && v < q
        {
            named.entry(q).or_insert(v);
        }
    }
    let node = |mut v: u32| {
        while let Some(&w) = named.get(&v) {
            v = w;
        }
        v
    };
    // A node of one polyline put into another ([`crate::boundary`]'s pinch) keeps one index
    // for both.
    for cut in cuts {
        let Some(v) = cut
            .vertex
            .map(|v| node(v.0))
            .filter(|&v| v as usize >= vertices)
        else {
            continue;
        };
        // A cut off every polyline is never made.
        let Some(edge) = wire.edges.get(cut.line).map(|l| l.edge) else {
            continue;
        };
        let lost = || TessError::Defect(TessDefect::Unindexed { edge });
        let slot = moved.get_mut(v as usize).ok_or_else(lost)?;
        if slot.is_none() {
            let p = *wire.positions.get(v as usize).ok_or_else(lost)?;
            *slot = Some(index(positions.len(), edge_id(edge))?);
            positions.push(p);
        }
    }
    for (&q, &v) in &named {
        let v = node(v);
        let to = if (v as usize) < vertices {
            Some(v)
        } else {
            moved.get(v as usize).copied().flatten()
        };
        if let Some(slot) = moved.get_mut(q as usize) {
            *slot = to;
        }
    }
    let mut cuts = cuts.iter().peekable();
    for (at, (line, inner)) in wire.edges.iter_mut().zip(params.iter_mut()).enumerate() {
        let edge = line.edge;
        let lost = || TessError::Defect(TessDefect::Unindexed { edge });
        let shape = body.edge(edge_id(edge)).map(scx_brep::Edge::shape);
        let Some(EdgeShape::Curve { curve, interval }) = shape else {
            continue;
        };
        if line.points.len() != inner.len() + 2 {
            return Err(lost());
        }
        let ts: Vec<f64> = core::iter::once(interval.min())
            .chain(inner.iter().copied())
            .chain(core::iter::once(interval.max()))
            .collect();
        let mut new_points = Vec::with_capacity(line.points.len());
        let mut new_inner = Vec::with_capacity(inner.len());
        let last = line.points.len() - 1;
        let mut off: f64 = 0.0;
        let near = cuts
            .peek()
            .filter(|c| c.line == at && !matches!(curve, Curve::Line(_)))
            .map(|_| crate::edge::Beside {
                slack: station_slack(curve, interval.min(), interval.max(), zone),
                zone,
            });
        let place = |k: usize| {
            let i = *line.points.get(k)?;
            wire.positions.get(i as usize).copied()
        };
        new_points.extend(line.points.first().copied());
        for k in 0..last {
            let (Some(&p), Some(&q), Some(&t), Some(&u)) = (
                line.points.get(k),
                line.points.get(k + 1),
                ts.get(k),
                ts.get(k + 1),
            ) else {
                return Err(lost());
            };
            // The point last put into this segment, and its parameter.
            let mut put: Option<(f64, Point3)> = None;
            // The point of the curve last put into it.
            let mut own: Option<u32> = None;
            while let Some(cut) = cuts.next_if(|c| (c.line, c.segment) == (at, k)) {
                // At the segment's end: the end is the node named, put in below.
                if let Some((_, d)) = cut.vertex.filter(|_| cut.at >= 1.0) {
                    any = true;
                    off = off.max(d);
                    continue;
                }
                let t = (1.0 - cut.at) * t + cut.at * u;
                let i = if let Some((vertex, d)) = cut.vertex {
                    off = off.max(d);
                    put = wire.positions.get(vertex as usize).map(|&p| (t, p));
                    match moved.get(vertex as usize).copied().flatten() {
                        Some(i) => i,
                        None => vertex,
                    }
                } else {
                    let i = if matches!(curve, Curve::Line(_)) {
                        let Some((here, i)) = shared.get_mut(&place_key([p, q], cut)) else {
                            continue;
                        };
                        if let Some(i) = *i {
                            i
                        } else {
                            let new = index(positions.len(), edge_id(edge))?;
                            positions.push(*here);
                            *i = Some(new);
                            new
                        }
                    } else {
                        let here = curve.point(t);
                        let ends = [interval.min(), interval.max()];
                        if near.is_some_and(|near| {
                            put.is_some_and(|(s, q)| t - s <= near.slack || q == here)
                                || place_of((t, here), ends, inner, place, near).is_some()
                        }) {
                            continue;
                        }
                        let i = index(positions.len(), edge_id(edge))?;
                        positions.push(here);
                        i
                    };
                    // Asked twice of this line, one place by its name.
                    if own.replace(i) == Some(i) {
                        continue;
                    }
                    put = positions.get(i as usize).map(|&p| (t, p));
                    i
                };
                any = true;
                new_points.push(i);
                new_inner.push(t);
            }
            if k + 1 == last {
                new_points.push(q);
            } else {
                let i = if (q as usize) < vertices {
                    q
                } else {
                    let slot = moved.get_mut(q as usize).ok_or_else(lost)?;
                    if let Some(i) = *slot {
                        i
                    } else {
                        let i = index(positions.len(), edge_id(edge))?;
                        positions.push(*wire.positions.get(q as usize).ok_or_else(lost)?);
                        *slot = Some(i);
                        i
                    }
                };
                new_points.push(i);
                new_inner.push(u);
            }
        }
        line.points = new_points;
        *inner = new_inner;
        if off > 0.0 {
            line.chord = Length::from_mm(round_up(line.chord.mm() + off));
        }
    }
    wire.positions = positions;
    Ok(Put { moved, any })
}

/// The name of a cut's place on every straight edge with the segment `ends`.
fn place_key([p, q]: [u32; 2], cut: &Cut) -> ([u32; 2], u64) {
    ([p.min(q), p.max(q)], cut.place.to_bits())
}

/// A straight segment of a polyline that [`straight_places`] puts places into.
struct Straight {
    /// What it has so far, in order along it: the fraction, the parameter and the point.
    has: Vec<(f64, f64, Point3)>,
    /// How far its ends' points are from the curve's there.
    gap: f64,
}

impl Straight {
    /// Where among what it has the parameter `t` at fraction `at` goes, for the point `here`:
    /// strictly between its neighbours' parameters, and past the zone of their points.
    fn slot(&self, at: f64, t: f64, here: Point3, zone: f64) -> Option<usize> {
        let k = self.has.partition_point(|h| h.0 < at);
        let (before, after) = (self.has.get(k.checked_sub(1)?)?, self.has.get(k)?);
        let clear = [before, after].iter().all(|h| {
            let d = here - h.2;
            d.dot(d) > zone * zone
        });
        (before.1 < t && t < after.1 && clear).then_some(k)
    }
}

/// The places of `cuts` that are put into straight segments, each with its point (no index yet).
///
/// Straight edges back to back have one segment between the same points, each with parameters of
/// its own. A place asked of several is put into all of them or none: each must have a parameter
/// for it strictly between those either side, whose point is the common one, and the common point
/// must be past the zone of the points either side. Far from its origin an edge's parameters
/// may be too coarse for that where another's are not. The common point is the first line's;
/// another line's may be off by what the two lines' ends are off their curves, and the zone.
///
/// Places are taken from the segment's end of lower index up, and every line reads the one answer.
/// The common point is the first line's, so near the zone the answer may hang on which is first.
fn straight_places(
    body: &Brep,
    wire: &Mesh,
    params: &[Vec<f64>],
    cuts: &[Cut],
    zone: f64,
) -> BTreeMap<([u32; 2], u64), (Point3, Option<u32>)> {
    let mut segments: Vec<Straight> = Vec::new();
    // Each place's segments, with the fraction, the parameter and the curve's point on each.
    let mut asked: BTreeMap<_, Vec<(usize, f64, f64, Point3)>> = BTreeMap::new();
    for own in cuts.chunk_by(|a, b| (a.line, a.segment) == (b.line, b.segment)) {
        let Some(&Cut { line, segment, .. }) = own.first() else {
            continue;
        };
        let (Some(l), Some(inner)) = (wire.edges.get(line), params.get(line)) else {
            continue;
        };
        let shape = body.edge(edge_id(l.edge)).map(scx_brep::Edge::shape);
        let Some(EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        }) = shape
        else {
            continue;
        };
        let at = |k: usize| match k.checked_sub(1) {
            None => interval.min(),
            Some(k) => inner.get(k).copied().unwrap_or_else(|| interval.max()),
        };
        let point = |i: u32| wire.positions.get(i as usize).copied();
        let Some(&[p, q]) = l.points.get(segment..segment + 2) else {
            continue;
        };
        let (Some(a), Some(b)) = (point(p), point(q)) else {
            continue;
        };
        let (t, u) = (at(segment), at(segment + 1));
        let off = |t: f64, p: Point3| (curve.point(t) - p).length();
        let mut has = vec![(0.0, t, a)];
        for cut in own {
            let s = (1.0 - cut.at) * t + cut.at * u;
            if let Some((v, _)) = cut.vertex {
                has.extend(point(v).filter(|_| cut.at < 1.0).map(|v| (cut.at, s, v)));
                continue;
            }
            let to = asked.entry(place_key([p, q], cut)).or_default();
            // Asked twice of this line, one place by its name.
            if to.last().is_none_or(|l| l.0 != segments.len()) {
                to.push((segments.len(), cut.at, s, curve.point(s)));
            }
        }
        has.push((1.0, u, b));
        segments.push(Straight {
            has,
            gap: off(t, a).max(off(u, b)),
        });
    }
    let mut put = BTreeMap::new();
    for (key, on) in asked {
        let Some(&(first, .., here)) = on.first() else {
            continue;
        };
        let gap = segments.get(first).map_or(0.0, |s| s.gap);
        let slots: Option<Vec<usize>> = on
            .iter()
            .map(|&(i, at, t, own)| {
                let s = segments.get(i)?;
                let one = i == first || (own - here).length() <= zone + gap + s.gap;
                s.slot(at, t, here, zone).filter(|_| one)
            })
            .collect();
        let Some(slots) = slots else { continue };
        for (&(i, at, t, _), k) in on.iter().zip(slots) {
            if let Some(s) = segments.get_mut(i) {
                s.has.insert(k, (at, t, here));
            }
        }
        put.insert(key, (here, None));
    }
    put
}

/// What [`cut_edges`] did.
struct Put {
    /// Each old point's new index (`None` for a vertex, which keeps its own, and for a point on
    /// no polyline of a curve, which is dropped).
    moved: Vec<Option<u32>>,
    /// Whether any cut was made: with none the polylines are as they were.
    any: bool,
}

/// The index of the point after `count`, refused past what a mesh indexes.
fn index(count: usize, edge: scx_brep::EdgeId) -> Result<u32, TessError> {
    u32::try_from(count).map_err(|_| {
        TessError::Refused(TessRefusal::TooFine {
            edge: edge_index(edge),
            needed: count as f64,
        })
    })
}

/// Whether `face`'s triangles are turned over: the solid is on its front alone.
pub(crate) fn flipped(face: Face<'_>) -> bool {
    let solid = |side| face.shell(side).region().is_solid();
    solid(FaceSide::Front) && !solid(FaceSide::Back)
}

/// Triangulates `face` onto `mesh` by `work`.
#[allow(clippy::too_many_arguments)]
fn mesh_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    work: &Work<'_>,
    scratch: &mut FaceScratch,
    points: &mut Points,
    spec: &TessSpec,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    points.flat_areas = None;
    points.structured = None;
    match work {
        Work::Plane(plane, fill) => {
            points.shape = spec.planar_min_angle();
            let compact = spec.faces().planar == PlanarFaces::Compact;
            let from = mesh.triangles.len();
            if !compact && (points.shape.is_some() || spec.size_field().is_some()) {
                shaped_plane_face(
                    mesh,
                    lines.line_of,
                    face,
                    plane,
                    scratch,
                    points,
                    &spec.ask(),
                    spec.resolution().zone().mm(),
                    budget,
                    stop,
                )?;
            } else {
                plane_face(
                    mesh,
                    lines.line_of,
                    face,
                    plane,
                    scratch,
                    &mut points.written,
                    &mut points.corners,
                    points.lenient,
                    // Compact, the boundary alone (the pin's `!compact` on its flat fill).
                    (
                        if compact { PlaneFill::Boundary } else { *fill },
                        spec.chord().mm(),
                    ),
                    &mut points.flat_areas,
                    &mut points.interior,
                    budget,
                )?;
            }
            if !flat(mesh, from, face.id())? {
                return Ok(());
            }
            // A later round's cuts of the edges can take the flat triangle away.
            if spec.min_angle().is_some() {
                points.flat.push(face.id());
                return Ok(());
            }
            Err(TessError::Defect(TessDefect::Duplicate {
                face: face_index(face.id()),
            }))
        }
        Work::Curved(rules) => {
            points.shape = spec.curved_min_angle();
            curved_face(mesh, lines, face, rules, points, budget, stop)
        }
        Work::Grid(grid, guides) => {
            points.shape = spec.curved_min_angle();
            grid_face(mesh, lines, face, grid, *guides, points, budget, stop)
        }
    }
}

/// The height of a planar face's triangle over its longest side, at the least: a flatter one is
/// three points of a line, rounded, and a side that short joins one point to itself. Far below what points within the resolution of each other
/// leave, which are a triangle with a normal of its own.
pub(crate) const LEAST_HEIGHT: f64 = 1e-9;

/// Whether a triangle of the planar `face`, `mesh`'s from `from`, is flat ([`LEAST_HEIGHT`]):
/// two of its edges touch where the body has no vertex for both, and the triangle between their
/// samples there, two at one point or one on the other edge, has no normal. Three points of one
/// straight edge leave none: the circle through them holds the rest of the face.
///
/// # Errors
///
/// [`TessDefect::Duplicate`] for two at one point: no cut of an edge takes them apart, so no
/// later round is run for it.
fn flat(mesh: &Mesh, from: usize, face: FaceId) -> Result<bool, TessError> {
    const LEAST: f64 = LEAST_HEIGHT * LEAST_HEIGHT;
    let lost = || {
        TessError::Defect(TessDefect::Triangulation {
            face: face_index(face),
        })
    };
    let mut found = false;
    for &[a, b, c] in mesh.triangles.get(from..).unwrap_or_default() {
        let at = |i: u32| mesh.positions.get(i as usize).copied().ok_or_else(lost);
        let (a, b, c) = (at(a)?, at(b)?, at(c)?);
        let (ab, bc, ca) = (b - a, c - b, a - c);
        let n = ab.cross(bc);
        let sides = [ab.dot(ab), bc.dot(bc), ca.dot(ca)];
        let [x, y, z] = sides;
        // Twice the area is the height times the longest side, whose square is at most the sum:
        // the longest is looked for only where that does not settle it.
        let (area, sum) = (n.dot(n), x + y + z);
        if area <= LEAST * sum * sum {
            let longest = x.max(y).max(z);
            if area > LEAST * longest * longest {
                continue;
            }
            if sides.iter().any(|s| *s <= LEAST * longest) {
                return Err(TessError::Defect(TessDefect::Duplicate {
                    face: face_index(face),
                }));
            }
            found = true;
        }
    }
    Ok(found)
}

/// How many times [`meet`] mends the folds of a torus bounded apart in a display: one mended
/// can leave the triangle beside it folded, where its edge runs along a face nearly tangent to
/// the ring (PF8585), and cutting the edge there only makes more of them.
const FOLD_ROUNDS: usize = 4;

/// Checks that the meshed faces `ids` meet ([`cracks`]) and that no triangle folds back on
/// another face's ([`folded`]), and mends them by meshing one face again, so only its own
/// triangles change: the chords until none is shared, the folds, then any chord that left
/// shared.
///
/// Where two faces each cut the same corner of the edge between them, both have the triangle on
/// that corner's three points, one on the other, and the chord across it is a side of four
/// triangles. One of the two, a curved one, gets a point of its surface at the chord's middle.
/// Splitting one may lay the face on another shared chord, split in turn (a coarse mesh, whose
/// corners are few, meets several); one still shared after its rounds, or that comes back, is
/// [`TessDefect::Doubled`]. A folded triangle's face gets the normal it folds back on
/// ([`Points::across`]); those still folded then are answered, for [`rounds`] to cut the edge
/// segments they lean on. A face meshed again that refuses leaves the mesh ([`mend`]) and the
/// faces met are those left.
///
/// A proved mesh has [`CUT_ROUNDS`] rounds for its chords, a face meshed again asked all its
/// earlier ones too, and one round for its folds. In a `display` that holds for a chord with a
/// torus bounded apart on it, which is held to the proved bound there too ([`Rules::with_most`]),
/// and such a torus's folds have [`FOLD_ROUNDS`]. Any other chord or fold of a display, of the
/// same body too, has the first round alone and is not asked again: on faces held by their sag
/// at a few points more took minutes (a ring of hole 1.2 of its tube, less a block, over 100 s,
/// for a refusal in 5 ms).
#[allow(clippy::too_many_arguments)]
fn meet<T>(
    body: &Brep,
    spec: &TessSpec,
    ids: &[FaceId],
    jobs: &[(Face<'_>, Work<'_>)],
    display: bool,
    run: &mut Run<T>,
    budget: &mut Budget,
    stop: &Stop,
    executor: Option<look::Mender<'_>>,
) -> Result<Vec<Again>, TessError> {
    // A point in a plane would leave its two triangles where they were: curved faces alone.
    let curved = |face: &FaceId| {
        let work = jobs.iter().find(|(f, _)| f.id() == *face);
        work.is_some_and(|(_, w)| !matches!(w, Work::Plane(..)))
    };
    // A display's tori bounded apart.
    let narrow = |(f, w): &(Face<'_>, Work<'_>)| {
        let apart = matches!(w, Work::Curved(rules) if rules.is_apart());
        (display && apart).then_some(f.id())
    };
    let rings: Vec<FaceId> = jobs.iter().filter_map(narrow).collect();
    // Whether a chord is split over again and stays asked: any of a proved mesh, and in a
    // display one with a triangle of such a torus on it.
    let lasts = |mesh: &Mesh, side: [u32; 2]| {
        !display || !rings.is_empty() && faces_on(mesh, side).any(|f| rings.contains(&f))
    };
    // Every ask so far, and whether it lasts: a face meshed again starts afresh, so it is asked
    // those that do.
    let mut asks: Vec<(Again, bool)> = Vec::new();
    let mut unfolded = 0;
    for round in 1.. {
        let ids = kept(ids, &run.points.refused);
        let met = cracks(body, &run.mesh, &ids)?;
        run.pinched = met.pinched;
        // A chord split before that comes back, or one left after its rounds, is refused.
        let old = |side: &[u32; 2]| {
            let place = place_of_side(&run.mesh, *side);
            let split = |(a, _): &(Again, bool)| a.across.is_none() && a.place == place;
            round > CUT_ROUNDS || round > 1 && !lasts(&run.mesh, *side) || asks.iter().any(split)
        };
        if met.along.iter().any(|a| old(&a.side)) || met.doubled.iter().any(old) {
            run.pinched = meets(body, &run.mesh, &ids)?;
        }
        let from = asks.len();
        // A chord along an edge is split in its face, as a chord two faces share is (below); in
        // a plane it is a crack.
        for a in met.along {
            if !curved(&a.face) {
                return Err(TessError::Defect(TessDefect::Crack { edge: a.edge }));
            }
            asks.push((
                Again::split(&run.mesh, a.face, a.side),
                lasts(&run.mesh, a.side),
            ));
        }
        for &side in &met.doubled {
            // The first curved one held to its edges: a face filled leniently may have the side
            // too, and splitting it there would leave the two that share it.
            let held = |f: &FaceId| ids.binary_search(f).is_ok() && curved(f);
            if let Some(face) = faces_on(&run.mesh, side).find(held) {
                asks.push((Again::split(&run.mesh, face, side), lasts(&run.mesh, side)));
            }
        }
        if asks.len() == from {
            if !met.doubled.is_empty() {
                // Between planes alone: no point splits it.
                run.pinched = meets(body, &run.mesh, &ids)?;
            }
            // After the chords: two triangles on one chord fold on each other too.
            let folds = folded(&run.mesh, &run.points);
            // The first time all of them, then those of a display's tori bounded apart.
            let on_ring = |a: &Again| rings.contains(&a.face);
            let mended = |a: &&Again| unfolded == 0 || unfolded < FOLD_ROUNDS && on_ring(a);
            asks.extend(
                folds
                    .iter()
                    .filter(mended)
                    .map(|a| (*a, !display || on_ring(a))),
            );
            if asks.len() == from {
                return Ok(folds);
            }
            unfolded += 1;
        }
        // perf: a face meshed again only where a chord lies on an edge, two faces share one, or
        // two fold on each other.
        let again = asked(&asks, from);
        mend(body, spec, again, jobs, run, budget, stop, executor)?;
    }
    Ok(Vec::new())
}

/// What the faces of `all`'s asks from `from` on are asked in all: those and the earlier ones
/// that last.
fn asked(all: &[(Again, bool)], from: usize) -> Vec<Again> {
    let new = all.get(from..).unwrap_or_default();
    let again = |a: &Again| new.iter().any(|(n, _)| n.face == a.face);
    let mut asks = Vec::new();
    for (i, (a, lasts)) in all.iter().enumerate() {
        if i >= from || *lasts && again(a) {
            asks.push(*a);
        }
    }
    asks
}

/// The faces of `ids` not among those whose mend refused (`refused`).
fn kept(ids: &[FaceId], refused: &[RefusedFace]) -> Vec<FaceId> {
    let out = |f: &FaceId| refused.iter().any(|r| r.face == face_index(*f));
    ids.iter().copied().filter(|f| !out(f)).collect()
}

/// Refuses a chord two of the meshed faces `ids` still share inside; the edge segments where
/// they touch.
fn meets(body: &Brep, mesh: &Mesh, ids: &[FaceId]) -> Result<Vec<PinchedSide>, TessError> {
    let Met {
        doubled,
        pinched,
        along,
    } = cracks(body, mesh, ids)?;
    if let Some(a) = along.first() {
        return Err(TessError::Defect(TessDefect::Crack { edge: a.edge }));
    }
    match doubled.first().and_then(|c| faces_on(mesh, *c).next()) {
        None => Ok(pinched),
        Some(face) => Err(TessError::Defect(TessDefect::Doubled {
            face: face_index(face),
        })),
    }
}

/// A face to mesh again for one triangle side.
#[derive(Clone, Copy)]
struct Again {
    face: FaceId,
    side: [u32; 2],
    /// The side by its ends' places ([`side_key`]): a point inside the face has another index
    /// once the face is meshed again.
    place: [[u64; 3]; 2],
    /// The normal of the triangle across the side that the face's own folds back on; `None` to
    /// split the side.
    across: Option<Vec3>,
}

impl Again {
    /// `face` meshed again with `side` of `mesh` split.
    fn split(mesh: &Mesh, face: FaceId, side: [u32; 2]) -> Self {
        Self {
            face,
            side,
            place: place_of_side(mesh, side),
            across: None,
        }
    }
}

/// The places of the ends of `side` of `mesh` ([`side_key`]). The side is a triangle's of it.
fn place_of_side(mesh: &Mesh, side: [u32; 2]) -> [[u64; 3]; 2] {
    let [p, q] = side.map(|i| mesh.positions.get(i as usize).copied());
    match (p, q) {
        (Some(p), Some(q)) => side_key(p, q),
        // No triangle has it, so no side is split for it.
        _ => [[u64::MAX; 3]; 2],
    }
}

/// The leaning triangles that fold back on another face's across an edge.
fn folded(mesh: &Mesh, points: &Points) -> Vec<Again> {
    const NONE: usize = usize::MAX;
    let mut found = Vec::new();
    if points.beside.is_empty() {
        return found;
    }
    // Each sample's first side of those kept by it, and each side's next of the same sample.
    let mut first = vec![NONE; mesh.positions.len()];
    let mut next = vec![NONE; points.beside.len()];
    for ((k, b), next) in points.beside.iter().enumerate().zip(&mut next) {
        if let Some(first) = points.sample(b.side).and_then(|i| first.get_mut(i)) {
            *next = core::mem::replace(first, k);
        }
    }
    let kept = |i: usize| first.get(i).copied().unwrap_or(NONE);
    // The kept sides more than two triangles have (an edge more than two faces use), found the
    // first time a pair runs one the same way.
    let mut crowded: Option<Vec<[u32; 2]>> = None;
    for (&[a, b, c], face) in mesh.triangles.iter().zip(&mesh.face_of) {
        // The sample of a side is one of its ends: all NONE, and no side of the triangle is kept.
        if kept(a as usize) & kept(b as usize) & kept(c as usize) == NONE {
            continue;
        }
        for (p, q) in [(a, b), (b, c), (c, a)] {
            let side = [p.min(q), p.max(q)];
            let mut k = points.sample(side).map_or(NONE, kept);
            while let Some(lean) = points.beside.get(k) {
                k = next.get(k).copied().unwrap_or(NONE);
                let at = |i: u32| mesh.positions.get(i as usize).copied();
                if lean.side != side || lean.face == face_id(*face) {
                    continue;
                }
                // Two triangles running a side the same way, where more than two have it, are
                // not beside each other about its edge: each is across from one running it the
                // other way, and two faces that only touch along the edge (two bosses meeting
                // along a line, PF3144) stand back to back across it, a fold in no mesh.
                if lean.up == (p < q)
                    && crowded
                        .get_or_insert_with(|| crowded_sides(mesh, points))
                        .binary_search(&side)
                        .is_ok()
                {
                    continue;
                }
                if let (Some(a), Some(b), Some(c)) = (at(a), at(b), at(c)) {
                    let n = (b - a).cross(c - a);
                    // A neighbour that folds against the leaning face's own surface at the
                    // triangle's middle, not only against the triangle, meets it at a knife
                    // edge the surfaces make at the mesh's scale (a ribbon thinner than the
                    // chord, its rim turning within a triangle): no point or cut mends it, and
                    // halving the edge only fans the fold, twice as many each round (PF4030).
                    if folds(n, lean.normal) && !lean.surface.is_some_and(|m| folds(n, m)) {
                        found.push(Again {
                            face: lean.face,
                            side,
                            place: place_of_side(mesh, side),
                            across: Some(n),
                        });
                    }
                }
            }
        }
    }
    found
}

/// The sides of `points.beside`, sorted, that more than two triangles of `mesh` have.
#[cold]
fn crowded_sides(mesh: &Mesh, points: &Points) -> Vec<[u32; 2]> {
    let mut sides: Vec<[u32; 2]> = points.beside.iter().map(|b| b.side).collect();
    sides.sort_unstable();
    sides.dedup();
    let mut count = vec![0usize; sides.len()];
    for &[a, b, c] in &mesh.triangles {
        for (p, q) in [(a, b), (b, c), (c, a)] {
            if let Ok(k) = sides.binary_search(&[p.min(q), p.max(q)])
                && let Some(n) = count.get_mut(k)
            {
                *n += 1;
            }
        }
    }
    let mut more = count.iter().map(|&n| n > 2);
    sides.retain(|_| more.next().unwrap_or(false));
    sides
}

/// The face of each triangle of `mesh` with the side `[a, b]`, in either direction.
fn faces_on(mesh: &Mesh, [a, b]: [u32; 2]) -> impl Iterator<Item = FaceId> + '_ {
    mesh.triangles
        .iter()
        .zip(&mesh.face_of)
        .filter(move |(t, _)| t.contains(&a) && t.contains(&b))
        .map(|(_, f)| face_id(*f))
}

/// Meshes the faces of `again` again, each once. A face that refuses (but for the budget or a
/// stop, which end the run) is taken out of the mesh and kept in [`Points::refused`], to be
/// named among the round's unmeshed faces: the wireframe's points, which its neighbours share,
/// stay as they were (PF1587).
#[cold]
fn mend<T>(
    body: &Brep,
    spec: &TessSpec,
    mut again: Vec<Again>,
    jobs: &[(Face<'_>, Work<'_>)],
    run: &mut Run<T>,
    budget: &mut Budget,
    stop: &Stop,
    executor: Option<look::Mender<'_>>,
) -> Result<(), TessError> {
    // The last face first: a face's place in the mesh moves only those after it.
    again.sort_by_key(|a| (a.face, a.side));
    let line_of = lines_of(body, &run.mesh);
    let lines = Lines {
        line_of: &line_of,
        params: &run.params,
    };
    // Interior is scratch for a *single* face. A repair has its own
    // triangulation and does not publish an initial display history.
    // The last ordinary job may even belong to an unrelated surface.
    // Its site allowance and cached reads must not affect repair order
    // or select a different algorithm in the parallel and serial paths.
    run.points.interior = crate::curved::Interior::default();
    let mut ready = Parts::default();
    if let Some((exec, future)) = executor
        && budget.limit() == u64::MAX
        && run.points.cut_folds
        && run.points.corners.is_none()
        && run.points.written.is_none()
        && spec.size_field().is_none()
        && spec.min_angle().is_none()
        && !stop.is_set()
    {
        look::repairs(
            body,
            spec,
            &again,
            jobs,
            &lines,
            &run.mesh,
            run.wire_points,
            &run.points,
            &mut ready,
            exec,
            stop,
            &mut future
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner),
        );
    }
    let mut scratch = FaceScratch::default();
    for group in again.chunk_by(|a, b| a.face == b.face).rev() {
        let Some((face, work)) = group
            .first()
            .and_then(|a| jobs.iter().find(|(face, _)| face.id() == a.face))
        else {
            continue;
        };
        stop.check()?;
        // Keep cuts requested by every successful repair in this
        // round. A refused face alone loses its requests.
        let pending = (run.points.splits.len(), run.points.stations.len());
        run.points.awaiting.retain(|f| *f != face.id());
        run.points.apart.clear();
        run.points.across.clear();
        let flip = flipped(*face);
        for &Again {
            side,
            place,
            across,
            ..
        } in group
        {
            match across {
                None => run.points.apart.push(place),
                Some(n) => run.points.across.push((side, if flip { -n } else { n })),
            }
        }
        run.points.beside.retain(|b| b.face != face.id());
        let kept = run.points.corners.as_mut().map(core::mem::take);
        let mut refused = None;
        let id = face.id();
        let span = replace(&mut run.mesh, body.vertices().len(), id, |mesh| {
            let at = [
                mesh.positions.len(),
                mesh.triangles.len(),
                mesh.chord_bound.len(),
            ];
            let mut compute = |mesh: &mut Mesh, points: &mut Points, budget: &mut Budget| {
                mesh_face(
                    mesh,
                    &lines,
                    *face,
                    work,
                    &mut scratch,
                    points,
                    spec,
                    budget,
                    stop,
                )
            };
            let made = if ready.ready(id) {
                run.points.folded = false;
                run.points.flat_areas = None;
                run.points.structured = None;
                ready.face(mesh, &mut run.points, id, budget, compute)
            } else {
                compute(mesh, &mut run.points, budget)
            };
            match made {
                Err(e) if !e.ends_run() => {
                    // Out of the mesh, as a face that fails in its round is: its points and
                    // triangles go, the wireframe's points its neighbours share stay as they
                    // are. A bound of none stands for it till it is taken out below.
                    let [p, t, c] = at;
                    mesh.positions.truncate(p);
                    mesh.triangles.truncate(t);
                    mesh.normals.truncate(t);
                    mesh.face_of.truncate(t);
                    mesh.chord_bound.truncate(c);
                    if let Some(k) = run.points.corners.as_mut() {
                        k.clear();
                    }
                    mesh.chord_bound
                        .push((face_index(id), Length::from_mm(0.0)));
                    refused = Some(e);
                    Ok(())
                }
                made => made,
            }
        })?;
        splice(&mut run.points.corners, kept, span, id)?;
        run.points.apart.clear();
        run.points.across.clear();
        // The last meshing of the face is the one in the mesh.
        run.points.replaced.retain(|r| r.face != face_index(id));
        if refused.is_none() {
            let record = FaceRecord::read(*face, work, &mut run.points, spec);
            run.points.replaced.push(record);
        }
        if let Some(reason) = refused {
            run.points.splits.truncate(pending.0);
            run.points.stations.truncate(pending.1);
            run.mesh.chord_bound.retain(|c| c.0 != face_index(id));
            run.points.refused.push(RefusedFace {
                face: face_index(id),
                reason,
            });
        }
    }
    Ok(())
}

/// Puts the corners [`replace`] wrote for a face (in `slot`, begun empty) in the place of its
/// old ones in `kept`, the whole mesh's taken out of `slot` before it: `span` is where the
/// face's old triangles were, as [`replace`] returns it. Nothing where no plan asked.
fn splice(
    slot: &mut Option<Vec<TriCorners>>,
    kept: Option<Vec<TriCorners>>,
    [from, count]: [usize; 2],
    face: FaceId,
) -> Result<(), TessError> {
    let (Some(new), Some(mut kept)) = (slot.take(), kept) else {
        return Ok(());
    };
    if kept.len() < from + count {
        return Err(TessError::Defect(TessDefect::Triangulation {
            face: face_index(face),
        }));
    }
    let tail = kept.split_off(from + count);
    kept.truncate(from);
    kept.extend(new);
    kept.extend(tail);
    *slot = Some(kept);
    Ok(())
}

/// Takes `face`'s triangles, inner points and chord bound out of `mesh`, runs `again` to mesh
/// it anew, and puts what it wrote in their place, so the mesh keeps its order. `vertices` is
/// the body's count of them, the mesh's first points. Returns where the face's old triangles
/// were: the first and how many.
fn replace(
    mesh: &mut Mesh,
    vertices: usize,
    face: FaceId,
    again: impl FnOnce(&mut Mesh) -> Result<(), TessError>,
) -> Result<[usize; 2], TessError> {
    let lost = || {
        TessError::Defect(TessDefect::Triangulation {
            face: face_index(face),
        })
    };
    // Its triangles are one run; its inner points too, the points no other face names past
    // the wireframe's.
    let from = mesh
        .face_of
        .iter()
        .position(|f| *f == face_index(face))
        .ok_or_else(lost)?;
    let count = mesh
        .face_of
        .iter()
        .filter(|f| **f == face_index(face))
        .count();
    let last_wire = mesh.edges.iter().flat_map(|l| &l.points).copied().max();
    let wire = last_wire.map_or(0, |m| m as usize + 1).max(vertices);
    let before = mesh.triangles.get(..from).ok_or_else(lost)?;
    let first = before.iter().flatten().map(|&i| i as usize + 1).max();
    let first = first.map_or(wire, |m| m.max(wire));
    let own = mesh.triangles.get(from..from + count).ok_or_else(lost)?;
    let end = own.iter().flatten().map(|&i| i as usize + 1).max();
    let end = end.map_or(first, |m| m.max(first));

    let points = mesh.positions.split_off(end);
    let triangles = mesh.triangles.split_off(from + count);
    let normals = mesh.normals.split_off(from + count);
    let face_of = mesh.face_of.split_off(from + count);
    mesh.positions.truncate(first);
    mesh.triangles.truncate(from);
    mesh.normals.truncate(from);
    mesh.face_of.truncate(from);
    again(mesh)?;

    let slot = mesh
        .chord_bound
        .iter()
        .position(|c| c.0 == face_index(face));
    let new = mesh.chord_bound.pop().ok_or_else(lost)?;
    *slot
        .and_then(|k| mesh.chord_bound.get_mut(k))
        .ok_or_else(lost)? = new;
    let now = mesh.positions.len();
    let moved = |i: u32| {
        let i = i as usize;
        if i < end {
            Ok(i as u32)
        } else {
            u32::try_from(i - end + now).map_err(|_| {
                TessError::Refused(TessRefusal::FaceTooFine {
                    face: face_index(face),
                    needed: (i - end + now) as f64,
                })
            })
        }
    };
    mesh.positions.extend(points);
    for [a, b, c] in triangles {
        mesh.triangles.push([moved(a)?, moved(b)?, moved(c)?]);
    }
    mesh.normals.extend(normals);
    mesh.face_of.extend(face_of);
    Ok([from, count])
}

/// What [`cracks`] finds of meshed faces that meet.
#[derive(Debug, Default, PartialEq)]
struct Met {
    /// The chords that are a side more than once the same way round, each as its lower index
    /// first: a side inside two faces (or twice inside one), not one on an edge.
    doubled: Vec<[u32; 2]>,
    /// The edge segments where the body touches itself ([`pinch`]).
    pinched: Vec<PinchedSide>,
    /// The edge segments a third face's triangles also have as a side inside it ([`along`]).
    along: Vec<Along>,
}

/// An edge segment `side` (mesh indices, the lower first) of `edge`'s polyline that `face`, not
/// one of the edge's faces, has as a side of two of its triangles (one each way round): a chord
/// of `face` between two of its boundary nodes, as straight as the edge there and so the same
/// segment of the mesh. Splitting the chord at its `uv` middle in `face` takes it off the edge.
#[derive(Debug, PartialEq)]
struct Along {
    edge: EdgeIndex,
    face: FaceId,
    side: [u32; 2],
}

// Partition directed sides by their start before sorting. The usual
// row has only a handful of ends, and edge probes visit just that row.
// Keep full keys even for sparse indices: any overflow shares the last
// row, so concatenation still gives the original global order.
struct DirectedSides {
    starts: Vec<usize>,
    keys: Vec<u64>,
}

impl DirectedSides {
    fn new(vertices: usize, triangles: impl Iterator<Item = [u32; 3]> + Clone) -> Self {
        let rows = vertices.min(triangles.size_hint().1.unwrap_or(vertices));
        let mut starts = vec![0usize; rows + 2];
        for t in triangles.clone() {
            for p in t {
                if let Some(end) = starts.get_mut((p as usize).min(rows)) {
                    *end += 1;
                }
            }
        }
        let mut total = 0;
        for end in &mut starts {
            total += *end;
            *end = total;
        }
        let mut keys = vec![0u64; total];
        for [a, b, c] in triangles {
            for (p, q) in [(a, b), (b, c), (c, a)] {
                if let Some(i) = starts.get_mut((p as usize).min(rows)) {
                    *i -= 1;
                    if let Some(slot) = keys.get_mut(*i) {
                        *slot = Self::key(p, q);
                    }
                }
            }
        }
        for pair in starts.windows(2) {
            if let &[a, b] = pair
                && let Some(s) = keys.get_mut(a..b)
            {
                s.sort_unstable();
            }
        }
        Self { starts, keys }
    }
    fn key(p: u32, q: u32) -> u64 {
        u64::from(p) << 32 | u64::from(q)
    }
    fn count(&self, p: u32, q: u32, most: usize) -> usize {
        let i = (p as usize).min(self.starts.len() - 2);
        let Some(&[a, b]) = self.starts.get(i..i + 2) else {
            return 0;
        };
        let Some(row) = self.keys.get(a..b) else {
            return 0;
        };
        let key = Self::key(p, q);
        let from = row.partition_point(|s| *s < key);
        row.iter()
            .skip(from)
            .take(most)
            .take_while(|s| **s == key)
            .count()
    }
}

/// The crack statement, checked: each segment of each edge's polyline is a triangle side
/// once on each of its listed faces, the two (an edge with two) the opposite way round (the
/// same way where the faces' fins and sides say they run the same way, a sheet turned over on
/// one face), or is a [`pinch`]. An edge with more than two uses (non-manifold) is checked for their number,
/// not direction.
fn cracks(body: &Brep, mesh: &Mesh, ids: &[FaceId]) -> Result<Met, TessError> {
    let mut found = Vec::new();
    // Only the triangles of `ids`: a face filled leniently ([`PlanStats::lenient`]) has
    // triangles and is not held to its edges.
    // perf: one slot lookup per triangle, where every triangle was counted.
    let slots = body.face_slots();
    let mut held = vec![false; slots];
    for f in ids {
        if let Some(h) = held.get_mut(f.index()) {
            *h = true;
        }
    }
    let sides = DirectedSides::new(
        mesh.positions.len(),
        mesh.triangles
            .iter()
            .zip(&mesh.face_of)
            .filter_map(|(t, f)| held.get(f.index()).copied().unwrap_or(false).then_some(*t)),
    );
    let mut pinched = Vec::new();
    for line in &mesh.edges {
        let Some(edge) = body.edge(edge_id(line.edge)) else {
            continue;
        };
        // A fin already has the face and sense. Following it to the use
        // would search the face's loops once per edge of the wireframe.
        let fins = || {
            edge.fins()
                .filter(|fin| held.get(fin.face.index()).copied().unwrap_or(false))
        };
        let uses = fins().count();
        if uses == 0 {
            continue;
        }
        // The two faces' triangles running the edge the same way: each runs it as its fin
        // does, turned back on a face whose triangles are turned over ([`flipped`]). On a
        // sheet with one face turned over (the pin's `turn_over_listed`) they do.
        let same_way = uses == 2 && {
            let mut s = fins().map(|fin| {
                (fin.sense == Sense::Forward) != body.face(fin.face).is_some_and(flipped)
            });
            s.next() == s.next()
        };
        for w in line.points.windows(2) {
            let (p, q) = match *w {
                [p, q] if p != q => (p, q),
                _ => continue,
            };
            let most = uses.max(2);
            let (f, r) = (sides.count(p, q, most), sides.count(q, p, most));
            let ok = match uses {
                2 if f == 2 && r == 2 && pinch(body, mesh, ids, edge, [p, q]) => {
                    pinched.push(PinchedSide {
                        edge: line.edge,
                        ends: [p, q],
                    });
                    true
                }
                2 if same_way => (f, r) == (2, 0) || (f, r) == (0, 2),
                2 => f == 1 && r == 1,
                1 => f + r == 1,
                _ => {
                    f + r == uses || {
                        let all = |p, q| sides.count(p, q, usize::MAX);
                        shared_uses(body, mesh, ids, [p, q]) == Some(all(p, q) + all(q, p))
                    }
                }
            };
            if ok {
                continue;
            }
            if uses == 2
                && let Some(face) = along(body, mesh, ids, edge, [p, q], same_way)
            {
                found.push(Along {
                    edge: line.edge,
                    face,
                    side: [p.min(q), p.max(q)],
                });
                continue;
            }
            return Err(TessError::Defect(TessDefect::Crack { edge: line.edge }));
        }
    }
    let mut doubled = Vec::new();
    for w in sides.keys.windows(2) {
        if let [p, q] = w
            && p == q
        {
            let (a, b) = ((p >> 32) as u32, *p as u32);
            doubled.push([a.min(b), a.max(b)]);
        }
    }
    if !doubled.is_empty() {
        off_edges(mesh, &mut doubled);
    }
    Ok(Met {
        doubled,
        pinched,
        along: found,
    })
}

/// The face, not one of `edge`'s two, whose triangles have the segment `pq` of `edge`'s
/// polyline as a side once each way round, where `edge`'s faces have it as their own
/// (one each, the opposite way round, or the same way where `same_way`): a chord of that
/// face lying on the edge ([`Along`]). `None` for any other count, a crack.
#[cold]
fn along(
    body: &Brep,
    mesh: &Mesh,
    ids: &[FaceId],
    edge: scx_brep::Edge<'_>,
    [p, q]: [u32; 2],
    same_way: bool,
) -> Option<FaceId> {
    let own: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
    // Each held triangle on the side: its face and whether it runs `p` to `q`.
    let mut on = Vec::new();
    for (&[a, b, c], f) in mesh.triangles.iter().zip(&mesh.face_of) {
        let f = face_id(*f);
        if ids.binary_search(&f).is_err() {
            continue;
        }
        for (x, y) in [(a, b), (b, c), (c, a)] {
            if (x, y) == (p, q) || (x, y) == (q, p) {
                on.push((f, x == p));
            }
        }
    }
    if on.len() != 4 {
        return None;
    }
    let (mine, other): (Vec<_>, Vec<_>) = on.into_iter().partition(|(f, _)| own.contains(f));
    let [(f0, d0), (f1, d1)] = *mine.as_slice() else {
        return None;
    };
    let [(g0, e0), (g1, e1)] = *other.as_slice() else {
        return None;
    };
    let edge_ok = f0 != f1 && (d0 == d1) == same_way;
    // The other face's two triangles on the side: one each way round, as at a chord inside it.
    let chord = g0 == g1 && e0 != e1 && body.face(g0).is_some();
    (edge_ok && chord).then_some(g0)
}

/// Whether the segment `pq` of `edge`'s polyline, a side of two triangles each way round
/// where it should be one, is where the body touches itself at the spec's resolution (the
/// pin meshes it so, a side of four triangles): two lobes meeting along the edge. Each of the
/// edge's two faces has one triangle on it, the two the opposite way round, as at any edge;
/// the other two are of one more face, one each way round, which runs across the edge from
/// one of its ends to the other; and each end is a pinch node of that face: a node inside the
/// polyline of one of its edges that bounds a plane too, put there where the edge's chord met
/// another edge's end ([`crate::boundary`]'s pinch, the pin's `snap_touches`). Anything else,
/// a third triangle on a side or two the same way round on one face, is still a crack.
#[cold]
fn pinch(
    body: &Brep,
    mesh: &Mesh,
    ids: &[FaceId],
    edge: scx_brep::Edge<'_>,
    [p, q]: [u32; 2],
) -> bool {
    let mut own: Vec<FaceId> = edge
        .uses()
        .map(|u| u.face().id())
        .filter(|f| ids.binary_search(f).is_ok())
        .collect();
    own.sort_unstable();
    if own.len() != 2 || own.first() == own.last() {
        return false;
    }
    // Each triangle on the side: its face, and whether it runs it from `p`.
    let mut on = Vec::new();
    for (&[a, b, c], &face) in mesh.triangles.iter().zip(&mesh.face_of) {
        for (x, y) in [(a, b), (b, c), (c, a)] {
            if [x, y] == [p, q] || [x, y] == [q, p] {
                on.push((face_id(face), x == p));
            }
        }
    }
    let one_each_way = |of: &[(FaceId, bool)]| matches!(of, [(_, a), (_, b)] if a != b);
    let (mine, other): (Vec<_>, Vec<_>) = on.iter().partition(|(f, _)| own.contains(f));
    let lobe = match other.as_slice() {
        [(f, _), (g, _)] if f == g => *f,
        _ => return false,
    };
    let mine_once = own
        .iter()
        .all(|f| mine.iter().filter(|m| m.0 == *f).count() == 1);
    if !(one_each_way(&mine) && mine_once && one_each_way(&other)) {
        return false;
    }
    let Some(face) = body.face(face_id(face_index(lobe))) else {
        return false;
    };
    let edges: Vec<_> = face
        .loops()
        .flat_map(|l| l.uses().map(scx_brep::Use::edge))
        .collect();
    let pinch_node = |i: u32| {
        edges.iter().any(|e| {
            let planar = e
                .uses()
                .any(|u| matches!(u.face().surface(), Surface::Plane(_)));
            let line = mesh.edges.iter().find(|l| l.edge == edge_index(e.id()));
            let inside = line.is_some_and(|l| {
                let n = l.points.len();
                l.points
                    .iter()
                    .skip(1)
                    .take(n.saturating_sub(2))
                    .any(|&k| k == i)
            });
            planar && inside
        })
    };
    pinch_node(p) && pinch_node(q)
}

/// How many triangle sides the segment `pq` of several edges' polylines is, each one's faces
/// meeting along it: none of a face on two of them, which runs back along itself there. `None`
/// for a segment of one edge.
#[cold]
fn shared_uses(body: &Brep, mesh: &Mesh, ids: &[FaceId], [p, q]: [u32; 2]) -> Option<usize> {
    let on = |l: &&EdgePolyline| {
        let mut sides = l.points.windows(2);
        sides.any(|w| *w == [p, q] || *w == [q, p])
    };
    let mut lines = 0;
    let mut faces = Vec::new();
    for edge in mesh
        .edges
        .iter()
        .filter(on)
        .filter_map(|l| body.edge(edge_id(l.edge)))
    {
        lines += 1;
        let uses = edge.uses().map(|u| u.face().id());
        faces.extend(
            uses.filter(|f| ids.binary_search(f).is_ok())
                .map(|f| (f, edge.id())),
        );
    }
    faces.sort_unstable();
    let back = faces
        .windows(2)
        .filter(|w| matches!(w, [a, b] if a.0 == b.0 && a.1 != b.1));
    (lines > 1).then(|| faces.len().saturating_sub(2 * back.count()))
}

/// Sorts `chords`, each kept once, without those on an edge's polyline (an edge with more
/// than two uses).
#[cold]
fn off_edges(mesh: &Mesh, chords: &mut Vec<[u32; 2]>) {
    chords.sort_unstable();
    chords.dedup();
    let mut on_edge = vec![false; chords.len()];
    for line in &mesh.edges {
        for w in line.points.windows(2) {
            if let [p, q] = *w
                && let Ok(k) = chords.binary_search(&[p.min(q), p.max(q)])
                && let Some(on) = on_edge.get_mut(k)
            {
                *on = true;
            }
        }
    }
    let mut on_edge = on_edge.into_iter();
    chords.retain(|_| !on_edge.next().unwrap_or(false));
}

/// How one face is triangulated.
enum Work<'b> {
    Plane(&'b Plane, PlaneFill),
    Curved(Rules),
    /// Under its grid, with the display guides it holds.
    Grid(&'b Grid, Option<&'b FaceGuides>),
}

/// The whole sections of a round to a point with the `creases` down it held, and the stations
/// its rails still ask of the wire; `None` where it has none. Refused by name where
/// this or the pass it leads to goes past the face's own share of the work
/// ([`crate::curved::Share`]).
#[allow(
    clippy::too_many_arguments,
    reason = "one face's wire, creases and points, and the caller's budget and stop"
)]
fn whole_sections(
    mesh: &Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    zone: f64,
    creases: &[(f64, f64)],
    s: &mut Points,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(crate::curved::Sections, Vec<Split>)>, TessError> {
    let check = || Ok(stop.check()?);
    let mut poll = crate::curved::Poll::new(&check);
    s.on_share(face, budget, |s, share| {
        let found = crate::curved::Sections::on_wire(face, mesh, lines, s, zone, share, &mut poll)?;
        let Some((mut r, cuts)) = found else {
            return Ok(None);
        };
        if !r.hold(s, creases, share, &mut poll)? {
            return Ok(None);
        }
        let mut ends: Vec<_> = cuts
            .iter()
            .map(|c| [c.ends[0].min(c.ends[1]), c.ends[0].max(c.ends[1])])
            .collect();
        ends.sort_unstable();
        share.allows(r.next_pass(s, &ends, &mut poll)?)?;
        Ok(Some((r, cuts)))
    })
}

/// Triangulates the NURBS (or procedural) `face` onto `mesh` under `grid`.
#[allow(clippy::too_many_arguments)]
fn grid_face(
    mesh: &mut Mesh,
    lines: &Lines<'_>,
    face: Face<'_>,
    grid: &Grid,
    guides: Option<&FaceGuides>,
    s: &mut Points,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let id = face.id();
    let surface = face.surface();
    let chord = gather(
        mesh,
        lines,
        face,
        s,
        grid.zone,
        &|a, b| grid.pole_steps(a, b),
        budget,
        stop,
    )?;
    let first = s.uv.len();
    let on = grid.on_face(surface);
    let shaping = s.shape.is_some();
    let walk = s.walk.clone();
    let reuse = walk
        .as_ref()
        .filter(|_| !shaping && grid.is_sampled() && !grid.creases.is_empty() && guides.is_none())
        .and_then(|walk| walk.for_face(id.index()));
    let plain = |c: &Corners| match &reuse {
        Some(table) => table.check(c, &on.tests, || on.check_for(c, shaping)),
        None => on.check_for(c, shaping),
    };
    let sized = |c: &Corners| {
        if let Some(over) = grid.ask().long_corners(c.at, SLACK) {
            Err(Miss::field(over))
        } else {
            on.check_for(c, shaping)
        }
    };
    let bound: &dyn Fn(&Corners) -> Result<Held, Miss> =
        if grid.ask().is_set() { &sized } else { &plain };
    // perf: a wall swept along a line is its two rims joined, with no point inside (the pin's
    // `grid::strip`), where the lattice is refined all over a narrow bump (PF7808).
    let chart = grid.chart(surface);
    let bare = guides.is_none() && grid.creases.is_empty();
    let mut whole = false;
    if guides.is_none()
        && !grid.is_sampled()
        && s.pole.contains(&true)
        && crate::curved::flat_tip(surface)
        && let Some(creases) = grid.creases_down()
        && let Some((r, cuts)) =
            whole_sections(mesh, lines, face, grid.zone, &creases, s, budget, stop)?
    {
        if cuts.is_empty() {
            let needed = r.needed();
            if needed > crate::grid::MAX_POINTS {
                return Err(crate::grid::too_many(face_index(id), needed, budget));
            }
            s.sections = Some(Box::new(r));
            s.sided = !creases.is_empty();
            whole = true;
        } else if s.cut_folds {
            s.stations.extend(cuts);
            s.awaiting.push(id);
            return Ok(());
        }
    }
    // Under a flat tip's turn bound only whole sections come to an end: the general fill adds
    // points toward the tip until the budget is gone. So the face is refused here by name.
    if !whole && grid.has_flat_tip() {
        return Err(TessError::Unsupported(TessUnsupported::FaceKind {
            face: face_index(id),
            kind: SurfaceKind::of(surface),
        }));
    }
    if !(whole || bare && is_strip(s, surface, &chart, &|c| bound(c).ok())) {
        grid.lattice(surface, s, budget)
            .map_err(|needed| crate::grid::too_many(face_index(id), needed, budget))?;
    }
    // A crease not kept as edges leaves both bounds unproved across it: the chord's Taylor
    // form needs the surface C1 along a triangle, the angle its normal continuous. After the
    // lattice, so the lattice's points on a crease become its stops.
    if !whole && grid.constrain(surface, s).is_err() {
        return Err(TessError::Unsupported(TessUnsupported::FaceKind {
            face: face_index(id),
            kind: SurfaceKind::of(surface),
        }));
    }
    // Display guides: placed as constraints after the crease lines, so a crossing of one
    // splits both, then read back off the triangles.
    if let Some(g) = guides {
        g.place(mesh, lines, face, s, grid, budget, stop)?;
    } else {
        grid.remember_lattice(surface, s, first);
    }
    let from = mesh.triangles.len();
    let side = |c: &Corners, i: usize, j: usize| side_folds(surface, c, i, j);
    // The refinement cap's bound site (PF4324, PF4476): a sampled lattice, thinned or not, is
    // refined by at most the pin's `MAX_REFINE` points where the mode takes the site.
    let (most, basis) = grid.refine_cap();
    // A disk with V vertices and B boundary sides has 3V-2B-3
    // interior sides. Cap the estimate conservatively for other trims.
    // The table may still grow; no decision depends on its capacity.
    let sites = s.uv.len();
    let boundary = s.segments.len().min(sites);
    on.prepare_sides(sites.saturating_sub(boundary.saturating_mul(2) / 3));
    let measure = |c: &Corners| on.measured(c);
    let cap = most.map(|most| Capping {
        most,
        measure: &measure,
    });
    refine(
        mesh,
        face,
        s,
        &chart,
        chord,
        bound,
        &side,
        grid.is_sampled().then_some(&on.tests),
        grid.is_sampled(),
        grid.zone,
        None,
        None,
        cap.as_ref(),
        grid.folds().is_some(),
        budget,
        stop,
    )?;
    if let Some(o) = s.over.as_mut() {
        o.basis = basis;
    }
    guides.map_or(Ok(()), |g| g.collect(mesh, from, face.id(), s))
}

/// Buffers reused from face to face.
#[derive(Default)]
struct FaceScratch {
    /// Each loop's ring of mesh indices, one after another.
    ring: Vec<u32>,
    /// Where each loop's ring starts in `ring`.
    starts: Vec<usize>,
    /// The face's distinct mesh indices, sorted: a local index is a place in it.
    locals: Vec<u32>,
    uv: Vec<Point2>,
    segments: Vec<[u32; 2]>,
}

/// Gathers the planar `face`'s boundary into `s`: its distinct mesh indices (`locals`),
/// their `uv` in the plane, and its segments between them. Returns the largest chord of its
/// edges' polylines.
fn plane_boundary(
    mesh: &Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
) -> Result<Length, TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    s.ring.clear();
    s.starts.clear();
    let mut chord = Length::ZERO;
    for lp in face.loops() {
        s.starts.push(s.ring.len());
        for u in lp.uses() {
            let edge = u.edge().id();
            let line = line_of
                .get(edge.index())
                .and_then(|&i| mesh.edges.get(i))
                .ok_or_else(|| {
                    defect(TessDefect::Unindexed {
                        edge: edge_index(edge),
                    })
                })?;
            chord = chord.max(line.chord);
            // Each use's points but its last, which is the next use's first.
            let pts = line.points.get(..line.points.len().saturating_sub(1));
            match u.sense() {
                Sense::Forward => s.ring.extend_from_slice(pts.unwrap_or_default()),
                Sense::Reversed => s.ring.extend(line.points.iter().skip(1).rev().copied()),
            }
        }
    }
    s.starts.push(s.ring.len());

    s.locals.clear();
    s.locals.extend_from_slice(&s.ring);
    s.locals.sort_unstable();
    s.locals.dedup();
    let frame = plane.frame();
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    s.uv.clear();
    for &i in &s.locals {
        let d = *mesh.positions.get(i as usize).ok_or_else(|| {
            defect(TessDefect::Triangulation {
                face: face_index(id),
            })
        })? - o;
        s.uv.push(Point2::new(d.dot(x), d.dot(y)));
    }
    let local = |i: u32| s.locals.binary_search(&i).map(|l| l as u32);
    s.segments.clear();
    for w in s.starts.windows(2) {
        let ring = match *w {
            [from, to] => s.ring.get(from..to).unwrap_or_default(),
            _ => &[],
        };
        // Each point to the next, the last back to the first.
        let next = ring.iter().cycle().skip(1);
        for (&a, &b) in ring.iter().zip(next) {
            if let (Ok(a), Ok(b)) = (local(a), local(b)) {
                s.segments.push([a, b]);
            }
        }
    }

    Ok(chord)
}

/// The planar `face` triangulated with inner points, shaped to `points.shape`
/// ([`crate::shape`]): its boundary as [`plane_face`]'s, a plane's triangles holding any chord.
#[allow(clippy::too_many_arguments)]
fn shaped_plane_face(
    mesh: &mut Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
    points: &mut Points,
    ask: &Ask,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), TessError> {
    let chord = plane_boundary(mesh, line_of, face, plane, s)?;
    let lost = || {
        TessError::Defect(TessDefect::Triangulation {
            face: face_index(face.id()),
        })
    };
    let at = s
        .locals
        .iter()
        .map(|&i| mesh.positions.get(i as usize).copied())
        .collect::<Option<Vec<Point3>>>()
        .ok_or_else(lost)?;
    // Each loop's points as local indices, in order.
    let local = |i: u32| {
        s.locals
            .binary_search(&i)
            .ok()
            .and_then(|l| u32::try_from(l).ok())
    };
    let loops: Vec<Vec<u32>> = s
        .starts
        .windows(2)
        .map(|w| match *w {
            [from, to] => s
                .ring
                .get(from..to)
                .unwrap_or_default()
                .iter()
                .filter_map(|&i| local(i))
                .collect(),
            _ => Vec::new(),
        })
        .collect();
    points.load(
        &s.uv,
        &at,
        &s.locals,
        &s.segments,
        loops.iter().map(Vec::as_slice),
    );
    let plain = |_: &Corners| Ok(Held::FLAT);
    let sized = |t: &Corners| {
        if let Some(over) = ask.long_corners(t.at, SLACK) {
            Err(Miss::field(over))
        } else {
            Ok(Held::FLAT)
        }
    };
    let bound: &dyn Fn(&Corners) -> Result<Held, Miss> = if ask.is_set() { &sized } else { &plain };
    refine(
        mesh,
        face,
        points,
        &Chart::Scaled(1.0, 1.0),
        chord,
        // A plane holds any chord; a side longer than the size field asks at its middle
        // gets a point.
        bound,
        &|_, _, _| false,
        None,
        false,
        zone,
        None,
        None,
        None,
        false,
        budget,
        stop,
    )
}

/// How a display plan fills a planar face with no size asked of it ([`plane_face`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PlaneFill {
    /// The constrained Delaunay triangulation of its boundary alone (a certified mesh, and a
    /// proved display plan).
    Boundary,
    /// That triangulation refined to [`FLAT_MIN_ANGLE`] with its boundary kept whole, at most
    /// as many points added as it has boundary points, triangles under
    /// [`flat_least_area`] left as they are: the pin's flat fill of a sampled display plan
    /// (`solidcore_tess::mesher::plan_face`, `cdt::Flat`, spade's refinement). A plane's
    /// triangles are exact whatever their points, so no proof is owed: only the placement
    /// is the pin's.
    Flat,
}

/// The smallest angle (degrees) the pin's flat fill keeps where the boundary allows (its
/// `FLAT_MIN_ANGLE_DEG`).
const FLAT_MIN_ANGLE: f64 = 15.0;

/// The smallest triangle (mm²) the flat fill still refines: a side a thousandth of the chord,
/// squared (the pin's `cdt::smallest_area`).
fn flat_least_area(chord: f64) -> f64 {
    if chord.is_finite() && chord > 0.0 {
        let side = 1e-3 * chord;
        side * side
    } else {
        0.0
    }
}

/// A flat display fill reads the chord only through the lower area
/// limit. A new limit must still reject all skipped areas and accept
/// every admitted area. The strict comparison matters at equality.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FlatAreas {
    skipped: f64,
    admitted: f64,
}

impl FlatAreas {
    pub(crate) fn accepts(self, chord: f64) -> bool {
        let least = flat_least_area(chord);
        self.skipped < least && least <= self.admitted
    }
}

#[allow(clippy::too_many_arguments)]
fn plane_face(
    mesh: &mut Mesh,
    line_of: &[usize],
    face: Face<'_>,
    plane: &Plane,
    s: &mut FaceScratch,
    written: &mut Option<Vec<Written>>,
    captured: &mut Option<Vec<TriCorners>>,
    lenient: Lenient,
    (fill, tol): (PlaneFill, f64),
    areas: &mut Option<FlatAreas>,
    interior: &mut crate::curved::Interior,
    budget: &mut Budget,
) -> Result<(), TessError> {
    let id = face.id();
    let defect = |d: TessDefect| TessError::Defect(d);
    let chord = plane_boundary(mesh, line_of, face, plane, s)?;

    let made = interior
        .initial_flat(&s.uv, &s.segments, lenient, budget)
        .and_then(|mut t| {
            // The pin's flat fill, not on a lenient fill (its `lenient == Lenient::No`).
            if fill == PlaneFill::Flat && lenient == Lenient::No {
                let rule = Refine {
                    angle: FLAT_MIN_ANGLE.to_radians(),
                    least_area: flat_least_area(tol),
                    most: s.ring.len(),
                };
                if interior.allowance == 0 {
                    t.refine_kept(&rule, budget)?;
                } else {
                    let mut range = FlatAreas {
                        skipped: f64::NEG_INFINITY,
                        admitted: f64::INFINITY,
                    };
                    t.refine_kept_observing(&rule, budget, |area| {
                        if area < rule.least_area {
                            range.skipped = range.skipped.max(area);
                        } else {
                            range.admitted = range.admitted.min(area);
                        }
                    })?;
                    *areas = Some(range);
                }
            }
            let tris = t.triangles()?;
            Ok((tris, t))
        });
    let (tris, t) = made.map_err(|f| match f {
        CdtError::Duplicate { .. } => defect(TessDefect::Duplicate {
            face: face_index(id),
        }),
        CdtError::Crossing => defect(TessDefect::Crossing {
            face: face_index(id),
        }),
        CdtError::Exhausted(e) => e.into(),
        // The mesher's own points and segments are finite and in range: as before the
        // entry was public, any other cause (`Lost`, `Parity`, `NotFinite`, `TooFar`, `TooLarge`,
        // `NoSuchPoint`) is the triangulation's fault.
        _ => defect(TessDefect::Triangulation {
            face: face_index(id),
        }),
    })?;
    // The points the fill added, after the boundary's: their places on the plane, their
    // mesh indices after the mesh's.
    let frame = plane.frame();
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let uv = t.points();
    for q in uv.get(s.uv.len()..).unwrap_or_default() {
        let at = u32::try_from(mesh.positions.len()).map_err(|_| {
            TessError::Refused(TessRefusal::FaceTooFine {
                face: face_index(id),
                needed: (mesh.positions.len() + uv.len() - s.uv.len()) as f64,
            })
        })?;
        s.locals.push(at);
        mesh.positions.push(o + x * q.x + y * q.y);
    }

    let flip = flipped(face);
    let n: Vec3 = plane.normal(Point2::new(0.0, 0.0)).as_vec();
    let n = if flip { -n } else { n };
    mesh.triangles.reserve(tris.len());
    for tri in tris {
        let mut corners = [0; 3];
        for (m, l) in corners.iter_mut().zip(tri) {
            *m = *s.locals.get(l as usize).ok_or_else(|| {
                defect(TessDefect::Triangulation {
                    face: face_index(id),
                })
            })?;
        }
        let [a, b, c] = corners;
        mesh.triangles
            .push(if flip { [a, c, b] } else { [a, b, c] });
        mesh.normals.push([n; 3]);
        mesh.face_of.push(face_index(id));
        if let Some(k) = captured.as_mut() {
            let local = tri.map(|l| uv.get(l as usize).copied());
            let [Some(p), Some(q), Some(r)] = local else {
                return Err(defect(TessDefect::Triangulation {
                    face: face_index(id),
                }));
            };
            k.push(TriCorners {
                uv: if flip { [p, r, q] } else { [p, q, r] },
                pole: [CornerPole::Off; 3],
            });
        }
        if let Some(w) = written.as_mut() {
            let local = tri.map(|l| uv.get(l as usize).copied());
            let [Some(p), Some(q), Some(r)] = local else {
                return Err(defect(TessDefect::Triangulation {
                    face: face_index(id),
                }));
            };
            let at = |i: u32| mesh.positions.get(i as usize).copied();
            let (Some(x), Some(y), Some(z)) = (at(a), at(b), at(c)) else {
                return Err(defect(TessDefect::Triangulation {
                    face: face_index(id),
                }));
            };
            w.push(if flip {
                Written::new(id, [x, z, y], [p, r, q], [false; 3])
            } else {
                Written::new(id, [x, y, z], [p, q, r], [false; 3])
            });
        }
    }
    mesh.chord_bound.push((face_index(id), chord));
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::block;

    use super::*;

    #[test]
    fn cusp_station_uses_the_same_parameter_on_unequal_rails() {
        let uv = [
            Point2::new(0., 4.),
            Point2::new(0., 2.),
            Point2::new(1., 4.),
            Point2::new(1., 3.),
        ];
        let a = TipChord {
            near: 2,
            chord: [0, 1],
            ends: [4, 5],
            split: Some(Split {
                ends: [4, 5],
                at: 0.25,
            }),
        };
        let b = TipChord {
            near: 0,
            chord: [2, 3],
            ends: [7, 9],
            split: None,
        };
        let paired = Split {
            ends: [7, 9],
            at: 0.5,
        };
        assert_eq!(paired_station(&uv, a, b), Some(paired));
        let other = TipChord {
            split: Some(paired),
            ..a
        };
        assert_eq!(paired_station(&uv, other, b), a.split);
        let transpose = uv.map(|p| Point2::new(p.y, p.x));
        assert_eq!(paired_station(&transpose, a, b), Some(paired));
        // A station must be interior to the neighbour's own segment.
        let mut shorter = uv;
        shorter[3].y = 3.5;
        assert_eq!(paired_station(&shorter, a, b), None);
        shorter[3].y = 4.;
        assert_eq!(paired_station(&shorter, a, b), None);
        // No companion request on the same side or an unrelated rail.
        assert_eq!(paired_station(&uv, a, a), None);
        let distant = TipChord { near: 3, ..a };
        let unrelated = TipChord { near: 1, ..b };
        assert_eq!(paired_station(&uv, distant, unrelated), None);
    }

    use crate::curved::Beside;

    #[test]
    fn directed_rows_match_the_full_side_order_and_multiplicities() {
        let cases = [
            vec![],
            vec![[0, 1, 2], [1, 0, 3], [0, 1, 2], [0, 1, 3], [3, 0, 2]],
            vec![[2, 2, u32::MAX], [u32::MAX, 2, 2], [77, 4, 0]],
            (0..256).rev().map(|n| [0, n + 1, n + 2]).collect(),
        ];
        for tris in cases {
            let mut sorted = Vec::new();
            for &[a, b, c] in &tris {
                sorted.extend([(a, b), (b, c), (c, a)]);
            }
            sorted.sort_unstable();
            let keys: Vec<_> = sorted
                .iter()
                .map(|&(p, q)| DirectedSides::key(p, q))
                .collect();
            for vertices in [0, 1, 3, 1024] {
                let sides = DirectedSides::new(vertices, tris.iter().copied());
                assert_eq!(sides.keys, keys);
                for (p, q) in [
                    (0, 1),
                    (1, 0),
                    (2, 2),
                    (0, 128),
                    (77, 4),
                    (2, u32::MAX),
                    (u32::MAX, 2),
                    (17, 18),
                ] {
                    let n = sorted.iter().filter(|&&s| s == (p, q)).count();
                    for limit in [0, 1, 2, usize::MAX] {
                        assert_eq!(sides.count(p, q, limit), n.min(limit));
                    }
                }
            }
        }
    }

    /// A chord of a third face lying on an edge segment (two of its triangles on the segment,
    /// one each way round: PF3640's ball strip over a box corner) is found as [`Along`] that
    /// face, not a crack; a third triangle of it there, or two the same way round, is a crack.
    #[test]
    fn a_chord_of_another_face_on_an_edge_is_along_not_a_crack() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mut base = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let mut ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        ids.sort_unstable();
        let line = base.edges[0].clone();
        let (p, q) = (line.points[0], line.points[1]);
        let edge = body.edge(edge_id(line.edge)).unwrap();
        let own: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        let third = ids.iter().copied().find(|f| !own.contains(f)).unwrap();
        // A point of the mesh on no polyline: the chord's triangles' third corner.
        let x = u32::try_from(base.positions.len()).unwrap();
        base.positions.push(Point3::new(5.0, 5.0, 5.0));
        let with = |tris: &[[u32; 3]]| {
            let mut m = base.clone();
            for t in tris {
                m.triangles.push(*t);
                m.face_of.push(face_index(third));
            }
            m
        };
        let met = cracks(&body, &with(&[[p, q, x], [q, p, x]]), &ids).unwrap();
        assert_eq!(
            met.along,
            vec![Along {
                edge: line.edge,
                face: third,
                side: [p.min(q), p.max(q)],
            }]
        );
        for bad in [
            with(&[[p, q, x], [q, p, x], [p, q, x]]),
            with(&[[p, q, x], [p, q, x]]),
        ] {
            assert!(matches!(
                cracks(&body, &bad, &ids),
                Err(TessError::Defect(TessDefect::Crack { .. }))
            ));
        }
    }

    /// A cut whose point is a place its edge has already is not made (PF7312): at an end's
    /// vertex it would be a second point there, which no face triangulates, and leave both
    /// faces of the edge out (PF7205's fault, by way of a mend). Anywhere else it is made.
    #[test]
    fn a_cut_at_a_place_the_edge_has_adds_no_point() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let zone = spec.resolution().zone().mm();
        // The wireframe alone: a block's points are its vertices, its edges one segment each.
        let bare = Mesh {
            positions: mesh.positions[..body.vertices().len()].to_vec(),
            edges: mesh.edges.clone(),
            ..Mesh::default()
        };
        assert!(bare.edges.iter().all(|l| l.points.len() == 2));
        let cut = |segment, at| Cut {
            line: 0,
            segment,
            at,
            place: at,
            vertex: None,
        };
        // The inner points of edge 0 after each list of cuts, one after another.
        let after = |rounds: &[&[Cut]]| -> Vec<Point3> {
            let mut wire = bare.clone();
            let mut params = vec![Vec::new(); wire.edges.len()];
            for cuts in rounds {
                cut_edges(&body, &mut wire, &mut params, cuts).unwrap();
            }
            let points = &wire.edges[0].points;
            assert_eq!(params[0].len() + 2, points.len());
            points[1..points.len() - 1]
                .iter()
                .map(|&i| wire.positions[i as usize])
                .collect()
        };
        let near = 0.5 * zone / 10.0;
        for at in [near, 1.0 - near] {
            assert_eq!(after(&[&[cut(0, at)]]), [], "{at}");
        }
        // Past the zone of the vertex the point is one of its own.
        assert_eq!(after(&[&[cut(0, 4.0 * near)]]).len(), 1);
        let half = after(&[&[cut(0, 0.5)]]);
        assert_eq!(half.len(), 1);
        // Beside a sample, from either side, and beside a point just put in, by a rounding.
        let ulp = f64::EPSILON;
        assert_eq!(after(&[&[cut(0, 0.5)], &[cut(0, 1.0 - ulp)]]), half);
        assert_eq!(after(&[&[cut(0, 0.5)], &[cut(1, ulp)]]), half);
        assert_eq!(after(&[&[cut(0, 0.5), cut(0, 0.5 + ulp)]]), half);
    }

    /// Two straight edges along one segment, one each way, share every point put into it, in
    /// either order of the two: also where two stations are one place but for a rounding, which
    /// the turn round makes one number (0.1 and the next double are both 0.9 from the other end).
    #[test]
    fn two_edges_back_to_back_share_each_point_put_in() {
        use scx_brep::{Draft, EdgeGeom, RegionId, ShellRecord, VertexRecord};
        use scx_num::extent1d::Extent1d;

        let doc = scx_brep::Document::default();
        let ends = [Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 0.0, 0.0)];
        let (near, next) = (0.5e-6, 0.1_f64.next_up());
        assert_eq!((1.0_f64 - 0.1).to_bits(), (1.0 - next).to_bits());
        for turned in [false, true] {
            let mut draft = Draft::new();
            let v = ends.map(|p| draft.add_vertex(VertexRecord::new(p)).unwrap());
            let mut shell = ShellRecord::new(RegionId::OUTSIDE);
            for [a, b] in if turned {
                [[1, 0], [0, 1]]
            } else {
                [[0, 1], [1, 0]]
            } {
                let line = scx_curve::Line::new(ends[a], ends[b] - ends[a]).unwrap();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                let edge = draft.add_edge(EdgeGeom::new(shape, [v[a], v[b]])).unwrap();
                shell.wires.push(edge);
            }
            draft.add_shell(shell).unwrap();
            let (body, _) = draft.finish(&doc).unwrap();
            let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
            let (bare, bare_params) = wire(
                &body,
                &spec,
                &Grids::new(&body),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            let sides: Vec<_> = bare.edges.iter().map(|l| l.points.clone()).collect();
            let want = if turned {
                [[1, 0], [0, 1]]
            } else {
                [[0, 1], [1, 0]]
            };
            assert_eq!(sides, want);
            let after = |asked: &[([u32; 2], f64)]| {
                let (mut wire, mut params) = (bare.clone(), bare_params.clone());
                let mut stations: Vec<Split> =
                    asked.iter().map(|&(ends, at)| Split { ends, at }).collect();
                let cuts = halves(&wire, &mut Vec::new(), &mut stations);
                cut_edges(&body, &mut wire, &mut params, &cuts).unwrap();
                (wire, params)
            };
            for asked in [
                &[([0, 1], 0.1)][..],
                &[([0, 1], 0.1), ([0, 1], next)],
                &[([0, 1], 0.1), ([1, 0], 0.9)],
            ] {
                let (wire, params) = after(asked);
                assert_eq!(wire.positions.len(), 3, "{asked:?}");
                for (line, inner) in wire.edges.iter().zip(&params) {
                    assert_eq!(line.points[1..line.points.len() - 1], [2], "{asked:?}");
                    assert_eq!(inner.len(), 1);
                    assert!(0.0 < inner[0] && inner[0] < 1.0);
                }
            }
            // Two places, in order along each.
            let (wire, params) = after(&[([0, 1], 0.1), ([0, 1], 0.6)]);
            assert_eq!(wire.positions.len(), 4);
            let [a, b] = [0, 1].map(|k| wire.edges[k].points.clone());
            assert_eq!(a, b.into_iter().rev().collect::<Vec<_>>());
            assert!(params.iter().all(|p| p.len() == 2 && p[0] < p[1]));
            // Two fractions of the line run from the upper end, one place by its name.
            let line = usize::from(!turned);
            let twice = [0.1, next].map(|at| Cut {
                line,
                segment: 0,
                at,
                place: from_low([1, 0], at),
                vertex: None,
            });
            assert_eq!(twice[0].place.to_bits(), twice[1].place.to_bits());
            let (mut wire, mut params) = (bare.clone(), bare_params.clone());
            cut_edges(&body, &mut wire, &mut params, &twice).unwrap();
            assert_eq!(wire.edges[line].points, [1, 2, 0]);
            // At the ends alone neither changes.
            let (wire, params) = after(&[([0, 1], near), ([1, 0], near)]);
            assert_eq!(wire.positions.len(), 2);
            assert_eq!(wire.edges, bare.edges);
            assert_eq!(params, bare_params);
        }
    }

    /// A place two straight edges share is put into both or neither: far from its origin an edge
    /// has no parameter for a place that the other, near its own, has (PF7312). In either order
    /// of the two.
    #[test]
    fn a_place_one_of_two_edges_has_no_parameter_for_is_put_into_neither() {
        use scx_brep::{Draft, EdgeGeom, RegionId, ShellRecord, VertexRecord};
        use scx_num::extent1d::Extent1d;

        let doc = scx_brep::Document::default();
        let far = scx_num::fmath::powi(2.0, 40);
        let ends = [Point3::new(0.0, 0.0, 0.0), Point3::new(8.0, 0.0, 0.0)];
        let x = Vec3::new(8.0, 0.0, 0.0);
        // x = 8 t on [0, 1], and x = 8 (T + 1) - 8 t on [T, T + 1]: both exact at their ends.
        let up = (ends[0], x, [0.0, 1.0], [0, 1]);
        let down = (
            Point3::new(8.0 * (far + 1.0), 0.0, 0.0),
            -x,
            [far, far + 1.0],
            [1, 0],
        );
        // The steps of the parameters by T are 2^-12: a quarter of one is the end's own, one and
        // a half is inside but another point, and an eighth of the edge is exact.
        let step = scx_num::fmath::powi(2.0, -12);
        let quarter = 0.25 * step;
        assert_eq!(quarter * far + (1.0 - quarter) * (far + 1.0), far + 1.0);
        for lines in [[up, down], [down, up]] {
            let mut draft = Draft::new();
            let v = ends.map(|p| draft.add_vertex(VertexRecord::new(p)).unwrap());
            let mut shell = ShellRecord::new(RegionId::OUTSIDE);
            for (origin, along, [lo, hi], [a, b]) in lines {
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(scx_curve::Line::new(origin, along).unwrap()),
                    interval: Extent1d::new(lo, hi).unwrap(),
                };
                let edge = draft.add_edge(EdgeGeom::new(shape, [v[a], v[b]])).unwrap();
                shell.wires.push(edge);
            }
            draft.add_shell(shell).unwrap();
            let (body, _) = draft.finish(&doc).unwrap();
            let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
            let (bare, bare_params) = wire(
                &body,
                &spec,
                &Grids::new(&body),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            for (line, (.., [a, b])) in bare.edges.iter().zip(lines) {
                assert_eq!(line.points, [a, b].map(|i| u32::try_from(i).unwrap()));
            }
            let after = |asked: &[f64]| {
                let (mut wire, mut params) = (bare.clone(), bare_params.clone());
                let mut stations: Vec<Split> =
                    asked.iter().map(|&at| Split { ends: [0, 1], at }).collect();
                let cuts = halves(&wire, &mut Vec::new(), &mut stations);
                let put = cut_edges(&body, &mut wire, &mut params, &cuts).unwrap();
                (wire, params, put.any)
            };
            for at in [quarter, 1.5 * step] {
                let (wire, params, any) = after(&[at]);
                assert!(!any, "{at}");
                assert_eq!(wire.positions, bare.positions);
                assert_eq!(wire.edges, bare.edges);
                assert_eq!(params, bare_params);
            }
            // What both have goes into both, beside one they do not, and beside a place that is
            // the same parameter there.
            for asked in [&[0.125][..], &[quarter, 0.125], &[0.125, 0.125 + quarter]] {
                let (wire, params, any) = after(asked);
                assert!(any);
                assert_eq!(wire.positions[2..], [Point3::new(1.0, 0.0, 0.0)]);
                for ((line, inner), (.., [lo, hi], [a, _])) in
                    wire.edges.iter().zip(&params).zip(lines)
                {
                    assert_eq!(line.points[1..line.points.len() - 1], [2], "{asked:?}");
                    let want = if a == 0 { lo + 0.125 } else { hi - 0.125 };
                    assert_eq!(inner[..], [want]);
                }
            }
        }
    }

    /// A face whose mend refused is out of the mesh ([`mend`], PF1587): the check of the faces
    /// kept passes the mesh with its hole, so the strict run refuses with the mend's reason
    /// ([`whole`], tess-review-1 F1); a budget or a stop from the check ends the run first, and
    /// with no face refused the check's answer stands.
    #[test]
    fn a_face_whose_mend_refused_refuses_the_strict_run() {
        /// `v` without the entries `keep` does not hold.
        fn pick<X>(v: &mut Vec<X>, keep: &[bool]) {
            let mut k = keep.iter();
            v.retain(|_| *k.next().unwrap());
        }

        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mut mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        let gone = face_index(ids[0]);
        // Out of the mesh as `mend` takes a face whose re-mesh refused.
        let keep: Vec<bool> = mesh.face_of.iter().map(|f| *f != gone).collect();
        pick(&mut mesh.triangles, &keep);
        pick(&mut mesh.normals, &keep);
        pick(&mut mesh.face_of, &keep);
        mesh.chord_bound.retain(|c| c.0 != gone);
        let reason = TessError::Defect(TessDefect::Refinement {
            face: gone,
            cell: crate::RefinementCell {
                uv: [[0., 0.], [1., 0.], [0., 1.]],
                check: crate::RefinementCheck::Fold,
                reading: None,
            },
        });
        let mut run = Run {
            mesh,
            params: Vec::new(),
            points: Points::default(),
            out: (),
            wire_points: 0,
            pinched: Vec::new(),
        };
        run.points.refused.push(RefusedFace { face: gone, reason });
        // The faces kept meet: the hole alone would pass.
        let kept_ids = kept(&ids, &run.points.refused);
        assert_eq!(kept_ids.len(), ids.len() - 1);
        assert!(meets(&body, &run.mesh, &kept_ids).is_ok());
        assert_eq!(whole(&mut run, Ok(Vec::new())).err(), Some(reason));
        // Taken: a second answer has nothing refused left.
        assert!(whole(&mut run, Ok(Vec::new())).is_ok());
        run.points.refused.push(RefusedFace { face: gone, reason });
        assert_eq!(
            whole(&mut run, Err(TessError::Cancelled)).err(),
            Some(TessError::Cancelled)
        );
    }

    /// A face meshed again, twice, is named by its last meshing: the fold it keeps, where the
    /// round named none of the meshing replaced, and no fold where the round named one the
    /// replacement has not. The other faces' names stay. SolidCraft's `issue_851` under Sample:
    /// its round (face 11, tube 0.001 on a ring of 21) keeps triangles facing away, its other
    /// curved faces none.
    #[test]
    fn a_face_meshed_again_is_named_as_it_stands() {
        let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../scx-difftest/tests/data/sc-calls/bodies");
        let path = std::fs::read_dir(dir)
            .unwrap()
            .map(|e| e.unwrap().path())
            .find(|p| {
                let name = p.file_name().unwrap();
                name.to_string_lossy().starts_with("022aedaea180")
            })
            .unwrap();
        let (bytes, doc) = (std::fs::read(path).unwrap(), scx_brep::Document::default());
        let body = scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap();
        let spec = TessSpec::new(Length::from_mm(0.066_375), body.resolution())
            .and_then(|s| s.with_angle(20f64.to_radians()))
            .unwrap();
        let grids = Grids::of_quality(&body, &spec, Quality::Sampled, Proofs::Sample);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut seen = [0, 0];
        for face in body.faces() {
            let id = face.id();
            let jobs = match work_of(face, &spec, &grids) {
                Some(work @ Work::Curved(_)) => [(face, work)],
                _ => continue,
            };
            let (mut mesh, params) = wire(&body, &spec, &grids, &mut budget, &stop).unwrap();
            let line_of = lines_of(&body, &mesh);
            let lines = Lines {
                line_of: &line_of,
                params: &params,
            };
            let mut points = Points::default();
            points.tol = spec.chord().mm();
            points.vertices = body.vertices().len();
            let wire_points = mesh.positions.len();
            let [(_, work)] = &jobs;
            mesh_face(
                &mut mesh,
                &lines,
                face,
                work,
                &mut FaceScratch::default(),
                &mut points,
                &spec,
                &mut budget,
                &stop,
            )
            .unwrap();
            let mut run = Run {
                mesh,
                params,
                points,
                out: (),
                wire_points,
                pinched: Vec::new(),
            };
            for _ in 0..2 {
                let [a, b, _] = run.mesh.triangles[0];
                let ask = vec![Again::split(&run.mesh, id, [a.min(b), a.max(b)])];
                mend(&body, &spec, ask, &jobs, &mut run, &mut budget, &stop, None).unwrap();
            }
            // Read off the mesh that stands: a triangle against its surface's normal, at its
            // corners' own.
            let folds = run
                .mesh
                .triangles
                .iter()
                .zip(&run.mesh.normals)
                .any(|(t, n)| {
                    let [a, b, c] = t.map(|i| run.mesh.positions[i as usize]);
                    (b - a).cross(c - a).dot(n[0] + n[1] + n[2]) <= 0.0
                });
            assert_eq!(folds, id.index() == 11, "{id:?}");
            seen[usize::from(folds)] += 1;

            let (own, other) = (face_index(id), face_index(FaceId::from_raw(1000)));
            let over = |face| OverChord {
                face,
                sag: spec.chord(),
                within: false,
                caps: vec![RefineCap::Refine],
            };
            for stale in [false, true] {
                let mut round = PlanStats::default();
                round.folds_held.push(other);
                round.over_chord.push(over(other));
                if stale {
                    round.folds_held.push(own);
                    round.over_chord.push(over(own));
                }
                let [again] =
                    <[FaceRecord; 1]>::try_from(core::mem::take(&mut run.points.replaced))
                        .map_err(|r| r.len())
                        .unwrap();
                again.replace(&mut round);
                assert_eq!(round.folds_held.contains(&own), folds, "{id:?} {stale}");
                assert!(round.folds_held.contains(&other));
                assert_eq!(round.over_chord, [over(other)], "{id:?} {stale}");
                let ask = vec![Again::split(&run.mesh, id, [0, 1])];
                mend(&body, &spec, ask, &jobs, &mut run, &mut budget, &stop, None).unwrap();
            }
        }
        assert!(seen[0] > 0 && seen[1] == 1, "{seen:?}");
    }

    /// What a scripted face does when it is meshed ([`script`]).
    #[derive(Clone, Copy, PartialEq)]
    enum Does {
        /// Finds the shared segment in a cusp strip's unresolved part.
        Finds,
        /// Leaves a provisional mesh and asks a cut of the shared segment while cuts may be
        /// asked, as a face whose boundary side fails does; past that it is finished.
        Asks,
        /// The same, but past the cuts it is refused.
        Stuck,
    }

    /// Runs [`rounds`] on a block's wireframe with two faces on one edge meshed in the order
    /// `order`, first in the check after the first round if `mended`. `fold` leaves a fold on the
    /// edge's segment in that check while it is whole. Gives the bound of the face that asked (1 while
    /// provisional, 0.1 finished) and the points of the edge.
    fn script(
        order: [Option<Does>; 2],
        mended: bool,
        fold: bool,
    ) -> Result<(f64, usize), TessError> {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let grids = Grids::new(&body);
        let mut on = wire(&body, &spec, &grids, budget, &stop).unwrap();
        let line = on.0.edges[0].clone();
        let edge = body.edge(edge_id(line.edge)).unwrap();
        let ids: Vec<FaceId> = edge.uses().map(|u| u.face().id()).collect();
        let does = |mesh: &mut Mesh, points: &mut Points, id: FaceId, what: Does| {
            let l = &mesh.edges[0].points;
            let ends = [l[0], l[1]];
            let at = ends.map(|i| mesh.positions[i as usize]);
            let mut bound = 0.1;
            match what {
                Does::Finds => {
                    // The segment is the strip's only while it is whole.
                    if l.len() == 2 {
                        points.unresolved.push(side_key(at[0], at[1]));
                        points.unresolved.sort_unstable();
                        points.unresolved.dedup();
                    }
                }
                Does::Asks | Does::Stuck if points.cut_folds && l.len() == 2 => {
                    points.splits.push(Split { ends, at: 0.5 });
                    points.awaiting.push(id);
                    bound = 1.0;
                }
                Does::Stuck if l.len() == 2 => {
                    return Err(TessError::Defect(TessDefect::Refinement {
                        face: face_index(id),
                        cell: crate::RefinementCell {
                            uv: [[0., 0.], [1., 0.], [0., 1.]],
                            check: crate::RefinementCheck::Fold,
                            reading: None,
                        },
                    }));
                }
                Does::Asks | Does::Stuck => {}
            }
            mesh.chord_bound.retain(|c| c.0 != face_index(id));
            mesh.chord_bound
                .push((face_index(id), Length::from_mm(bound)));
            Ok(())
        };
        // The rounds begun, and whether the check is still to mesh the faces again.
        let (mut round, mut once) = (0, mended);
        let done = rounds(
            &body,
            &spec,
            Capture::default(),
            &mut on,
            budget,
            |mesh, _, points, parts, budget| {
                round += 1;
                for (&id, what) in ids.iter().zip(order) {
                    // Before the check meshes the two again, both are plain.
                    let what = what.filter(|_| !mended || round > 1);
                    parts.face(mesh, points, id, budget, |mesh, points, _| {
                        what.map_or(Ok(()), |w| does(mesh, points, id, w))
                    })?;
                }
                Ok(())
            },
            |run, _| {
                if core::mem::take(&mut once) {
                    for (&id, what) in ids.iter().zip(order) {
                        what.map_or(Ok(()), |w| does(&mut run.mesh, &mut run.points, id, w))?;
                    }
                }
                let l = &run.mesh.edges[0].points;
                Ok(if fold && l.len() == 2 {
                    vec![Again {
                        face: ids[0],
                        side: [l[0], l[1]],
                        place: place_of_side(&run.mesh, [l[0], l[1]]),
                        across: None,
                    }]
                } else {
                    Vec::new()
                })
            },
        )?;
        let asks = order
            .iter()
            .position(|w| matches!(w, Some(Does::Asks | Does::Stuck)));
        let id = face_index(ids[asks.unwrap_or(0)]);
        let bound = done.mesh.chord_bound.iter().find(|c| c.0 == id);
        Ok((
            bound.map_or(0.0, |c| c.1.mm()),
            done.mesh.edges[0].points.len(),
        ))
    }

    /// A face that left its meshing for a cut of a shared segment is never given out as it was
    /// left, where its neighbour finds the segment in a cusp strip's unresolved part and the cut
    /// is not made: it is meshed again, and finished or refused. Whichever of the two is meshed
    /// first, in the round or in the check after it.
    #[test]
    fn a_face_whose_cut_is_not_made_is_meshed_again_or_refused() {
        use Does::{Asks, Finds, Stuck};
        for mended in [false, true] {
            for order in [[Asks, Finds], [Finds, Asks]] {
                let got = script(order.map(Some), mended, false);
                assert_eq!(got, Ok((0.1, 2)), "{mended}");
            }
            for order in [[Stuck, Finds], [Finds, Stuck]] {
                let got = script(order.map(Some), mended, false);
                assert!(
                    matches!(got, Err(TessError::Defect(TessDefect::Refinement { .. }))),
                    "{mended} {got:?}"
                );
            }
            // With no strip there the cut is made, and the face finished on it.
            for order in [[Some(Stuck), None], [None, Some(Stuck)]] {
                assert_eq!(script(order, mended, false), Ok((0.1, 3)), "{mended}");
            }
        }
    }

    /// The segment a fold left between two faces leans on is halved, but not one of a cusp
    /// strip's unresolved part: the fold is refused there.
    #[test]
    fn a_fold_left_on_an_unresolved_segment_does_not_cut_it() {
        assert_eq!(script([None, None], false, true), Ok((0.0, 3)));
        let got = script([Some(Does::Finds), None], false, true);
        assert!(
            matches!(got, Err(TessError::Defect(TessDefect::Folded { .. }))),
            "{got:?}"
        );
    }

    /// A block's mesh passes the crack check; the same mesh with one triangle turned over
    /// is a crack on the edges along that triangle.
    #[test]
    fn a_triangle_turned_over_is_a_crack() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mut mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        assert_eq!(cracks(&body, &mesh, &ids), Ok(Met::default()));
        let [a, b, c] = mesh.triangles[0];
        mesh.triangles[0] = [a, c, b];
        assert!(matches!(
            cracks(&body, &mesh, &ids),
            Err(TessError::Defect(TessDefect::Crack { .. }))
        ));
    }

    /// A quarter disc of radius 10 with a notch cut from below, its corners at the arc's start
    /// standing 4 zones inside it, extruded 4 mm, and read into a document whose resolution
    /// is twice that gap: each cap is pinched at those corners (`tests/mend.rs`'s `notched`).
    fn touching() -> Brep {
        use scx_num::units::Resolution;
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::{Span, extrude};
        let mm = Length::from_mm;
        let gap = 4.0 * Resolution::DEFAULT.zone().mm();
        let doc = scx_brep::Document::default();
        let at = Point2::new;
        let t = 0.025;
        let r = (10.0 - gap) / (1.0 + t * t);
        let corner = at(r * (1.0 - t * t), r * 2.0 * t);
        let ends = [
            at(10.0, 0.0),
            at(0.0, 10.0),
            at(0.0, 0.0),
            at(4.0, 0.0),
            at(4.0, corner.y),
            corner,
            at(corner.x, 0.0),
        ];
        let mut ring = vec![Segment::arc(ends[2], ends[0], ends[1], Sense::Forward)];
        ring.extend((1..7).map(|k| Segment::line(ends[k], ends[(k + 1) % 7])));
        let region = Region::new(ring, vec![], doc.resolution()).unwrap();
        let z = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let made = extrude(&region, &frame, Span::new(mm(0.0), mm(4.0)), &doc)
            .unwrap()
            .body;
        let text = scx_record::write_text(&made).unwrap();
        let coarse = scx_brep::Document::with_resolution(Resolution::new(mm(gap / 0.5)).unwrap());
        scx_record::read_text(&text, &coarse, scx_record::Limits::default()).unwrap()
    }

    /// Where the body touches itself along an upright edge at a pinched corner, a side of the
    /// edge's two walls' triangles (one each way round) and two of the round wall's (one each
    /// way round) is a pinch, not a crack. A fifth triangle there, the round wall's two the
    /// same way round, or the two of two faces, is still a crack; and a chord doubled beside
    /// the pinch is still found.
    #[test]
    fn a_touch_along_an_edge_is_a_pinch_and_nothing_beside_it_is() {
        let body = touching();
        let spec = TessSpec::new(Length::from_mm(0.5), body.resolution()).unwrap();
        let mut mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let mut ids: Vec<FaceId> = body.faces().map(Face::id).collect();
        ids.sort_unstable();
        assert_eq!(cracks(&body, &mesh, &ids), Ok(Met::default()));
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let cap = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id();
        let on_wall: Vec<&EdgePolyline> = wall
            .loops()
            .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .filter_map(|e| mesh.edges.iter().find(|l| l.edge == edge_index(e)))
            .collect();
        let inside = |i: u32| {
            on_wall.iter().any(|l| {
                let n = l.points.len();
                l.points[1..n - 1].contains(&i)
            })
        };
        // An upright edge at a pinched corner: one segment, its ends inside the two arcs'
        // chords (not both inside one: a cap's edge between two pinched corners).
        let apart = |p: u32, q: u32| {
            !on_wall
                .iter()
                .any(|l| l.points.contains(&p) && l.points.contains(&q))
        };
        let upright = mesh
            .edges
            .iter()
            .find(|l| {
                matches!(l.points.as_slice(),
                    [p, q] if inside(*p) && inside(*q) && apart(*p, *q))
            })
            .unwrap();
        let (edge, [p, q]) = (upright.edge, [upright.points[0], upright.points[1]]);
        // A node of the wall on no polyline, so the sides to it are inside the wall.
        let polylines: Vec<u32> = mesh.edges.iter().flat_map(|l| l.points.clone()).collect();
        let free = |i: &u32| !polylines.contains(i);
        let wall_nodes = mesh.triangles.iter().zip(&mesh.face_of);
        let mut nodes = wall_nodes
            .filter(|(_, f)| **f == face_index(wall.id()))
            .flat_map(|(t, _)| *t);
        let x = nodes.find(free).unwrap();
        let y = nodes.find(|i| free(i) && *i != x).unwrap();
        let push = |mesh: &mut Mesh, t: [u32; 3], face: FaceId| {
            mesh.triangles.push(t);
            mesh.face_of.push(face_index(face));
        };
        let base = mesh.clone();
        push(&mut mesh, [p, q, x], wall.id());
        push(&mut mesh, [q, p, x], wall.id());
        let pinched = vec![PinchedSide { edge, ends: [p, q] }];
        let met = cracks(&body, &mesh, &ids).unwrap();
        assert_eq!(met.pinched, pinched);
        let crack = |m: &Mesh| {
            matches!(
                cracks(&body, m, &ids),
                Err(TessError::Defect(TessDefect::Crack { edge: e })) if e == edge
            )
        };
        // A fifth triangle on the side.
        let mut fifth = mesh.clone();
        push(&mut fifth, [p, q, y], wall.id());
        assert!(crack(&fifth));
        // The round wall's two the same way round.
        let mut same = base.clone();
        push(&mut same, [p, q, x], wall.id());
        push(&mut same, [p, q, y], wall.id());
        assert!(crack(&same));
        // The two of two faces.
        let mut two = base.clone();
        push(&mut two, [p, q, x], wall.id());
        push(&mut two, [q, p, x], cap);
        assert!(crack(&two));
        // A chord doubled beside the pinch: the side `q x` of `p q x` again the same way round.
        let mut doubled = mesh.clone();
        push(&mut doubled, [q, x, y], wall.id());
        let met = cracks(&body, &doubled, &ids).unwrap();
        assert_eq!(met.pinched, pinched);
        assert!(met.doubled.contains(&[q.min(x), q.max(x)]));
    }

    /// A side on two faces of a block is a fold only for a normal opposite the other face's
    /// triangle there, and never against a face's own triangles.
    #[test]
    fn a_fold_across_an_edge_is_found_against_the_other_face_alone() {
        let doc = scx_brep::Document::default();
        let body = block(&Frame::WORLD, [Length::from_mm(10.0); 3], &doc)
            .unwrap()
            .body;
        let spec = TessSpec::new(Length::from_mm(0.1), doc.resolution()).unwrap();
        let mesh = tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let normal = |k: usize| {
            let [a, b, c] = mesh.triangles[k].map(|i| mesh.positions[i as usize]);
            (b - a).cross(c - a)
        };
        // The first triangle's side on an edge, and the other face's triangle there.
        let [a, b, c] = mesh.triangles[0];
        let (side, other, up) = [[a, b], [b, c], [c, a]]
            .into_iter()
            .find_map(|[p, q]| {
                let back = |t: &[u32; 3]| t.contains(&p) && t.contains(&q);
                let other = (1..mesh.triangles.len()).find(|&k| back(&mesh.triangles[k]))?;
                (mesh.face_of[other] != mesh.face_of[0]).then_some((
                    [p.min(q), p.max(q)],
                    other,
                    p < q,
                ))
            })
            .unwrap();
        let found_on = |normal: Vec3, face: FaceId, surface: Option<Vec3>| {
            let mut points = Points::default();
            points.vertices = body.vertices().len();
            points.beside.push(Beside {
                side,
                normal,
                face,
                up,
                surface,
            });
            let found = folded(&mesh, &points);
            let found = found.iter().map(|f| (f.face, f.side, f.across));
            found.collect::<Vec<_>>()
        };
        let found = |normal: Vec3, face: FaceId| found_on(normal, face, None);
        let (mine, n) = (mesh.face_of[0], normal(other));
        assert_eq!(
            found(-n, face_id(mine)),
            vec![(face_id(mine), side, Some(n))]
        );
        assert_eq!(found(normal(0), face_id(mine)), vec![]);
        assert_eq!(found(-normal(0), face_id(mesh.face_of[0])), vec![]);
        // PF4030: where the leaning face's own surface folds against the neighbour too, the
        // two meet at a knife edge finer than the mesh, which no cut mends: no fold. Where the
        // surface turns with the neighbour, the triangle alone folds: still one.
        assert_eq!(found_on(-n, face_id(mine), Some(-n)), vec![]);
        assert_eq!(
            found_on(-n, face_id(mine), Some(n)),
            vec![(face_id(mine), side, Some(n))]
        );
    }
}
