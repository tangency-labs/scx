// Written for solidcorex. Apache-2.0.
//! Lamina slivers, removed from each sheet before the stitch (the pin's
//! `remove_laminar_slivers`, which its public `stitch_faces` sets).
//!
//! A **lamina sliver** is a sheet face whose every curve edge is open (one fin: the pin's
//! lamina edge) and lies within coincidence of the face's other edges all along it (the
//! pin's `SmFace::IsDegenerate`). The face encloses nothing, and its edges would offer the
//! neighbouring sheets two partners along one line, which the edge stage leaves open as
//! [`Left::Ambiguous`](crate::Left::Ambiguous). The stitch takes it out first, with the
//! edges and vertices only it used, and names it in
//! [`StitchReport::removed`](crate::StitchReport::removed).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `face::p3::is_lamina`: every edge lamina | every edge of the face with a curve has one fin; a seam (two fins of the face) is not lamina |
//! | `face::p3::is_degenerate`'s quick check: a point stepped `2 tol` into the face classified inside proves it a face | none: the coincidence test below decides alone |
//! | `is_degenerate`'s pairs: `GlobalCoincidenceChecker` of each two edges, the solutions inserted into each edge's curve classification, an edge done once `IsCoincident` over its interval | each edge cut at the face's vertices within coincidence of its inside (proved by [`point_curve_gap`]), each piece proved within coincidence of one other edge by the one-sided Hausdorff distance ([`curve_curve_gap`]) |
//! | a failing coincidence check: not degenerate (the least harm) | a gap search left open, or a foot not found: not proved, the face kept |
//! | `is_closed_surface_with_vertex_loops`: a closed surface bounded by vertex loops is not degenerate | a face with no curve edge is kept |
//! | `edit_delete_face(.., true, true)`: the face, then its edges and vertices left unused | [`Draft::remove_face`], then the face's edges and the vertices no other edge ends at; a shell left with no face is removed, one left in pieces is split |
//!
//! The coincidence is each pair's wider reach, as the stitch's joins take it. A face whose
//! shell holds wires or lone vertices, or that sides two shells, is kept.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{
    Brep, Changes, Document, EdgeId, EdgeShape, Entity, FaceId, Operand, ShellId, ShellRecord,
    VertexId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::invert::Inversion;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, curve_curve_gap, point_curve_gap};

use crate::edges::{Test, foot, larger, on_share, share, test};
use crate::error::{StitchDefect, StitchError, too_large};
use crate::single::find;

/// Work charged per face looked at.
const UNIT: u64 = 1;

/// An edge of the face with a curve.
struct Side<'a> {
    id: EdgeId,
    curve: &'a Curve,
    interval: Extent1d,
    reach: f64,
    ends: [VertexId; 2],
    /// Holds every point within the edge's reach.
    bx: Extent3d,
}

/// The lamina slivers of `sheet` (operand `operand`), in id order. `zone` is the
/// resolution's zone (mm), the least reach.
pub(crate) fn slivers(
    sheet: &Brep,
    operand: Operand,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, StitchError> {
    let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.reveal_length().mm().max(zone));
    let loose: BTreeSet<ShellId> = sheet
        .shells()
        .filter(|s| {
            let rec = s.record();
            !rec.wires.is_empty() || !rec.lone_vertices.is_empty()
        })
        .map(scx_brep::Shell::id)
        .collect();
    let mut found = Vec::new();
    let mut candidates = Vec::new();
    for f in sheet.faces() {
        budget.charge(UNIT)?;
        let [front, back] = f.record().sides;
        if front != back || loose.contains(&front) {
            continue;
        }
        let mut ids: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
        ids.sort_unstable();
        ids.dedup();
        let mut sides = Vec::with_capacity(ids.len());
        let mut lamina = true;
        for id in ids {
            let e = sheet.edge(id).ok_or_else(|| {
                StitchError::Defect(StitchDefect::Query {
                    operand,
                    at: Entity::Face(f.id()),
                })
            })?;
            let EdgeShape::Curve { curve, interval } = &e.geometry().shape else {
                continue;
            };
            if e.fins().len() != 1 {
                lamina = false;
                break;
            }
            let bx = e
                .bounding_box()
                .ok_or(StitchError::Defect(StitchDefect::Query {
                    operand,
                    at: Entity::Edge(id),
                }))?;
            sides.push(Side {
                id,
                curve,
                interval: *interval,
                reach: reach(e.accuracy()),
                ends: e.ends(),
                bx,
            });
        }
        if lamina && !sides.is_empty() {
            candidates.push((f.id(), sides));
        }
    }
    let each = share(budget, candidates.len());
    for (face, sides) in &candidates {
        stop.check()?;
        let mut mine = Budget::new(each);
        if covered(sheet, operand, sides, &reach, &mut mine, budget, stop)? {
            found.push(*face);
        }
    }
    Ok(found)
}

/// Whether every edge of `sides` is proved within coincidence of the others all along it.
fn covered(
    sheet: &Brep,
    operand: Operand,
    sides: &[Side<'_>],
    reach: &impl Fn(Option<&Recorded>) -> f64,
    mine: &mut Budget,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, StitchError> {
    // Every point of an edge lies on a piece that one other edge must hold, so a point
    // (an end or the midpoint) outside every other edge's box grown by its reach leaves its
    // piece unheld: not a sliver, with no gap search (a ring's circles are decided here).
    for (i, s) in sides.iter().enumerate() {
        let (lo, hi) = (s.interval.min(), s.interval.max());
        let unheld = [lo, 0.5 * (lo + hi), hi]
            .map(|t| s.curve.point(t))
            .iter()
            .any(|&q| {
                !sides
                    .iter()
                    .enumerate()
                    .any(|(j, o)| j != i && o.bx.contains_point(q, s.reach))
            });
        if unheld {
            return Ok(false);
        }
    }
    let mut corners: BTreeMap<VertexId, (Point3, f64)> = BTreeMap::new();
    for s in sides {
        for v in s.ends {
            let vx = sheet
                .vertex(v)
                .ok_or(StitchError::Defect(StitchDefect::Query {
                    operand,
                    at: Entity::Vertex(v),
                }))?;
            corners.insert(v, (vx.point(), reach(vx.accuracy())));
        }
    }
    for (i, s) in sides.iter().enumerate() {
        let at = Entity::Edge(s.id);
        let (lo, hi) = (s.interval.min(), s.interval.max());
        // The face's corners on this edge's inside: where its partner may change.
        let mut cuts = vec![lo, hi];
        for (v, &(p, r)) in &corners {
            // The box holds every point within the edge's reach, and the allowance is
            // within the two reaches' sum: a corner outside it grown by its own is beyond.
            if s.ends.contains(v) || !s.bx.contains_point(p, r) {
                continue;
            }
            let allowance = r.max(s.reach);
            let g = on_share(mine, budget, |m| {
                point_curve_gap(p, s.curve, &s.interval, Aim::Against(allowance), m, stop)
            })?;
            match test(g, allowance, operand, at)? {
                Test::Beyond => {}
                Test::Open(..) => return Ok(false),
                Test::Within(_) => match foot(s.curve, p, &s.interval, mine, budget, stop)? {
                    Ok(Inversion::Inside(foot)) if foot.at > lo && foot.at < hi => {
                        cuts.push(foot.at);
                    }
                    Ok(_) => {}
                    Err(_) => return Ok(false),
                },
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        for w in cuts.windows(2) {
            let (Some(&a), Some(&b)) = (w.first(), w.get(1)) else {
                continue;
            };
            let piece = Extent1d::new(a, b).ok_or(StitchError::Defect(StitchDefect::Draft))?;
            let mut held = false;
            for (j, o) in sides.iter().enumerate() {
                // Both ends of the piece, and its midpoint, must lie within the allowance of
                // `o`: the piece strays at least as far as any of its points.
                let ends = [a, 0.5 * (a + b), b].map(|t| s.curve.point(t));
                if j == i || !ends.iter().all(|&q| o.bx.contains_point(q, s.reach)) {
                    continue;
                }
                if let Test::Within(_) = strays(s, &piece, o, operand, mine, budget, stop)? {
                    held = true;
                    break;
                }
            }
            if !held {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// How far `s` over `piece` strays from `o`, tested against the pair's wider reach.
fn strays(
    s: &Side<'_>,
    piece: &Extent1d,
    o: &Side<'_>,
    operand: Operand,
    mine: &mut Budget,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Test, StitchError> {
    let allowance = s.reach.max(o.reach);
    let aim = Aim::Against(allowance);
    let at = Entity::Edge(s.id);
    if let (Curve::Line(_), Curve::Line(_)) = (s.curve, o.curve) {
        // A point's distance from a segment is convex along another segment, so the
        // piece strays farthest at one of its ends.
        let mut t = Test::Within(0.0);
        for p in [s.curve.point(piece.min()), s.curve.point(piece.max())] {
            let g = on_share(mine, budget, |m| {
                point_curve_gap(p, o.curve, &o.interval, aim, m, stop)
            })?;
            t = larger(t, test(g, allowance, operand, at)?);
        }
        return Ok(t);
    }
    let g = on_share(mine, budget, |m| {
        curve_curve_gap(s.curve, piece, o.curve, &o.interval, aim, m, stop)
    })?;
    test(g, allowance, operand, at)
}

/// `sheet` without `faces`: each face removed, then its edges (every one was open, so it
/// is left with no fin) and the vertices no remaining edge ends at. A shell left with no
/// face is removed; one whose remaining faces fall apart (they met only through a removed
/// face's vertices) keeps the piece with its lowest face and gives each other piece a new
/// shell in its region. With the edit's changes.
pub(crate) fn without(
    sheet: &Brep,
    faces: &[FaceId],
    doc: Document,
) -> Result<(Brep, Changes), StitchError> {
    let defect = || StitchError::Defect(StitchDefect::Draft);
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    let mut shells: BTreeSet<ShellId> = BTreeSet::new();
    for &f in faces {
        let face = sheet.face(f).ok_or_else(defect)?;
        edges.extend(face.uses().map(|u| u.record().edge));
        shells.extend(face.record().sides);
    }
    let mut kept_ends: BTreeSet<VertexId> = BTreeSet::new();
    let mut dropped_ends: BTreeSet<VertexId> = BTreeSet::new();
    for e in sheet.edges() {
        if edges.contains(&e.id()) {
            dropped_ends.extend(e.ends());
        } else {
            kept_ends.extend(e.ends());
        }
    }
    let mut d = sheet.edit();
    for &f in faces {
        d.remove_face(f).ok_or_else(defect)?;
    }
    for &e in &edges {
        d.remove_edge(e).ok_or_else(defect)?;
    }
    for &v in dropped_ends.difference(&kept_ends) {
        d.remove_vertex(v).ok_or_else(defect)?;
    }
    for &s in &shells {
        let rest: Vec<FaceId> = sheet
            .faces()
            .filter(|f| !gone.contains(&f.id()) && f.record().sides.contains(&s))
            .map(scx_brep::Face::id)
            .collect();
        if rest.is_empty() {
            d.remove_shell(s).ok_or_else(defect)?;
            continue;
        }
        let region = sheet.shell(s).ok_or_else(defect)?.record().region;
        for piece in pieces(sheet, &rest).iter().skip(1) {
            let x = d.add_shell(ShellRecord::new(region)).map_err(too_large)?;
            for &f in piece {
                d.face_mut(f).ok_or_else(defect)?.sides = [x, x];
            }
        }
    }
    d.finish(&doc)
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))
}

/// `faces` of `sheet` in sets joined across their edges' vertices, each in id order, the
/// sets by their lowest face.
fn pieces(sheet: &Brep, faces: &[FaceId]) -> Vec<Vec<FaceId>> {
    let mut parent: Vec<usize> = (0..faces.len()).collect();
    let mut first: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (i, &f) in faces.iter().enumerate() {
        let Some(face) = sheet.face(f) else { continue };
        for u in face.uses() {
            let Some(edge) = sheet.edge(u.record().edge) else {
                continue;
            };
            for v in edge.ends() {
                match first.get(&v) {
                    Some(&j) => {
                        let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                        if let Some(slot) = parent.get_mut(a.max(b)) {
                            *slot = a.min(b);
                        }
                    }
                    None => {
                        first.insert(v, i);
                    }
                }
            }
        }
    }
    let mut sets: BTreeMap<usize, Vec<FaceId>> = BTreeMap::new();
    for (i, &f) in faces.iter().enumerate() {
        sets.entry(find(&mut parent, i)).or_default().push(f);
    }
    sets.into_values().collect()
}
