// Written for solidcorex. Apache-2.0.
//! The corners where a plane face of one operand is taken as one with a plane face of the other.
//!
//! Two plane faces within coincidence of each other are one place, and the result keeps the plane
//! of one of them. What the other bounded with comes along: its corners, where its own planes met,
//! and the lines of its edges. Each is off the plane kept by no more than the reach, but where two
//! of the faces at a corner are such, the corner is off the line of the two planes kept by more:
//! `sqrt(2)` of it at a right angle, and a straight edge along that line then ends past the
//! resolution from its vertex.
//!
//! So a corner of plane faces and straight edges goes where the planes kept there meet: the one
//! point of three planes, the nearest point of the line of two (a place where an edge runs on), of
//! the plane of one. One construction: along the normal of each plane in turn, less its part along
//! the normals before it, which keeps to the planes already met. Each straight edge that ended off
//! such a corner is the line between its vertices.
//!
//! A corner stays where it stands off a plane of no such pair, where its planes do not meet in one
//! place, where a step to a plane passes the reach of its pair (a plane at a shallow angle to the
//! others), and where one of its edges runs to a place off the edge's planes (beside a curved face).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{carry_debts, rewrite};
use scx_brep::{Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::cert::Recorded;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Absorbed, Kept, defect};
use crate::error::BooleanError;
use crate::faceface::Coincidence;
use crate::geom::{Operands, Side, recorded};
use crate::imprint::{Imprint, loops_error};

/// A plane by a point and its unit normal, and how far a corner may go to it.
type Flat = (Point3, Vec3, f64);

/// Puts the corners of the kept faces that are one with a face of the other operand, on another
/// plane, and the straight edges ending there, on the planes the result keeps (the module's doc).
/// A corner moved past its coincidence records how far.
pub(super) fn settle(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
    coincident: &[Coincidence],
    doc: Document,
) -> Result<(), BooleanError> {
    let rounding = rounding_of_copies(ops.size()).mm();
    // The operand faces of a pair on two planes, each with the reach the pair was read at.
    let mut of_pair: BTreeMap<(Side, FaceId), f64> = BTreeMap::new();
    let overlap = coincident
        .iter()
        .map(|c| [(Side::A, c.faces[0]), (Side::B, c.faces[1])]);
    let merged = absorbed
        .values()
        .filter_map(|&(s, side, of)| Some([kept.get(&s).map(|k| (k.side, k.of))?, (side, of)]));
    for pair in overlap.chain(merged) {
        let [Some(f), Some(g)] = pair.map(|(side, of)| ops.of(side).face(of)) else {
            continue;
        };
        if f.surface() == g.surface()
            || !matches!(
                (f.surface(), g.surface()),
                (Surface::Plane(_), Surface::Plane(_))
            )
        {
            continue;
        }
        let reach = ops.closed_form_tol(f.accuracy(), g.accuracy())?;
        for x in pair {
            let r = of_pair.entry(x).or_insert(reach);
            *r = r.max(reach);
        }
    }
    let paired: BTreeMap<FaceId, f64> = kept
        .iter()
        .filter(|(f, _)| m.draft.face(**f).is_some())
        .filter_map(|(&f, k)| Some((f, *of_pair.get(&(k.side, k.of))?)))
        .collect();
    // The edges at each corner of those faces.
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &f in paired.keys() {
        let face = m.draft.face(f).ok_or_else(defect)?;
        for u in face.uses() {
            let e = m.draft.edge(u.record().edge).ok_or_else(defect)?;
            at.extend(e.ends().map(|v| (v, Vec::new())));
        }
    }
    if at.is_empty() {
        return Ok(());
    }
    for e in m.draft.edges() {
        for v in e.ends() {
            if let Some(es) = at.get_mut(&v) {
                es.push(e.id());
            }
        }
    }
    let mut placed: BTreeMap<VertexId, Point3> = BTreeMap::new();
    for (&v, es) in &at {
        let from = m.draft.vertex(v).ok_or_else(defect)?.point();
        if let Some(p) = corner(m, v, es, &paired, rounding)
            && from.distance(p) > rounding
        {
            placed.insert(v, p);
        }
    }
    // An edge has its line on its planes where both its ends are on them: a corner with an edge to
    // a place off its planes stays, and with it those that count on it.
    loop {
        let stays: Vec<VertexId> = (placed.keys())
            .filter(|v| {
                let mut es = at.get(v).into_iter().flatten();
                !es.all(|&e| on_its_planes(m, e, &placed, rounding))
            })
            .copied()
            .collect();
        if stays.is_empty() {
            break;
        }
        for v in stays {
            placed.remove(&v);
        }
    }
    for (&v, &p) in &placed {
        let rec = m.draft.vertex_mut(v).ok_or_else(defect)?;
        let by = rec.point.distance(p);
        rec.point = p;
        if by > ops.coincidence(recorded(rec.accuracy.as_deref()), None) {
            let bound = Recorded::measured(Length::from_mm(by)).ok_or_else(defect)?;
            rewrite(&mut rec.accuracy, Some(Arc::new(bound)));
        }
    }
    let edges: BTreeSet<EdgeId> = (placed.keys())
        .filter_map(|v| at.get(v))
        .flatten()
        .copied()
        .collect();
    straighten(m, &edges, rounding, doc)
}

/// Whether both ends of `e`, those of `placed` where they go, are on the plane of every face it
/// bounds.
fn on_its_planes(
    m: &Imprint,
    e: EdgeId,
    placed: &BTreeMap<VertexId, Point3>,
    rounding: f64,
) -> bool {
    let Some(edge) = m.draft.edge(e) else {
        return false;
    };
    let ends = edge.ends().map(|v| {
        let stands = || m.draft.vertex(v).map(scx_brep::Vertex::point);
        placed.get(&v).copied().or_else(stands)
    });
    edge.fins().all(|f| {
        let Some(Surface::Plane(p)) = m.draft.face(f.face).map(scx_brep::Face::surface) else {
            return false;
        };
        let flat = (p.frame().origin(), p.frame().z().as_vec(), rounding);
        (ends.iter()).all(|p| p.is_some_and(|p| height(flat, p).abs() <= rounding))
    })
}

/// Where the planes kept at `v`, a corner of the edges `es`, meet; `None` for a corner that is not
/// of plane faces and straight edges alone, or that this step leaves.
fn corner(
    m: &Imprint,
    v: VertexId,
    es: &[EdgeId],
    paired: &BTreeMap<FaceId, f64>,
    rounding: f64,
) -> Option<Point3> {
    let mut faces = BTreeSet::new();
    for &e in es {
        let edge = m.draft.edge(e)?;
        let Some(EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }) = edge.shape()
        else {
            return None;
        };
        faces.extend(edge.fins().map(|f| f.face));
    }
    let from = m.draft.vertex(v)?.point();
    let mut planes: Vec<Flat> = Vec::with_capacity(faces.len());
    for f in faces {
        let Surface::Plane(p) = m.draft.face(f)?.surface() else {
            return None;
        };
        let reach = paired.get(&f).map_or(rounding, |r| r.max(rounding));
        planes.push((p.frame().origin(), p.frame().z().as_vec(), reach));
    }
    // Twice: the second takes off what the first's rounding left.
    let p = meeting(&planes, meeting(&planes, from)?)?;
    (planes.iter().all(|&q| height(q, p).abs() <= rounding)).then_some(p)
}

fn height((o, n, _): Flat, p: Point3) -> f64 {
    n.dot(p - o)
}

/// The point nearest `p` on the planes: on each in turn, the one farthest from parallel to those
/// before it first, along its normal less its part along theirs. `None` past a plane's reach.
fn meeting(planes: &[Flat], mut p: Point3) -> Option<Point3> {
    let least = fmath::sin(PARALLEL_ANGLE_RAD);
    let mut along: Vec<Vec3> = Vec::with_capacity(3);
    // Three directions are all there are.
    while along.len() < 3 {
        let part = |n: Vec3| along.iter().fold(n, |w, &u| w - u * w.dot(u));
        let next = planes
            .iter()
            .map(|&q| (q, part(q.1)))
            .max_by(|a, b| a.1.length().total_cmp(&b.1.length()));
        let Some((q, w)) = next.filter(|x| x.1.length() > least) else {
            break;
        };
        let u = w * (1.0 / w.length());
        let step = height(q, p) / q.1.dot(u);
        let within = step.abs() <= q.2;
        if !within {
            return None;
        }
        p -= u * step;
        along.push(u);
    }
    Some(p)
}

/// Makes each of the straight `edges` that ends off a vertex of its own the line between the two,
/// and writes the faces it bounds on it.
fn straighten(
    m: &mut Imprint,
    edges: &BTreeSet<EdgeId>,
    rounding: f64,
    doc: Document,
) -> Result<(), BooleanError> {
    let mut lines: BTreeMap<EdgeId, EdgeShape> = BTreeMap::new();
    let mut faces: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for &e in edges {
        let edge = m.draft.edge(e).ok_or_else(defect)?;
        let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
            continue;
        };
        let [v, w] = edge.ends();
        let place = |v| Some(m.draft.vertex(v)?.point());
        let (p, q) = (place(v).ok_or_else(defect)?, place(w).ok_or_else(defect)?);
        let off = |t: f64, p: Point3| curve.point(t).distance(p);
        if off(interval.min(), p) <= rounding && off(interval.max(), q) <= rounding {
            continue;
        }
        let (Ok(line), Some(interval)) = (Line::new(p, q - p), Extent1d::new(0.0, 1.0)) else {
            continue;
        };
        for f in edge.fins() {
            faces.entry(f.face).or_default().push(e);
        }
        let curve = Curve::Line(line);
        lines.insert(e, EdgeShape::Curve { curve, interval });
    }
    let mut kept = BTreeMap::new();
    for (&f, es) in &faces {
        let mut uses = m.draft.kept_uses(f, &doc).ok_or_else(defect)?;
        for &e in es {
            // Taken out and let go: it is written anew on its new line.
            drop(uses.take(e));
        }
        kept.insert(f, uses);
    }
    for (e, shape) in lines {
        m.draft.edge_mut(e).ok_or_else(defect)?.shape = shape;
    }
    for (f, mut uses) in kept {
        let view = m.draft.face(f).ok_or_else(defect)?;
        let held = &view.record().loops;
        let loops: Vec<Vec<(EdgeId, Sense)>> = (held.iter())
            .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
            .collect();
        let was: Vec<_> = (held.iter().flat_map(|l| &l.uses))
            .filter_map(|u| Some((u.edge, u.sense, u.bound.clone()?)))
            .collect();
        let mut written = m
            .draft
            .exact_loops_kept(view.surface(), &loops, &doc, &mut uses)
            .map_err(|e| loops_error(&e, Side::A.operand(), f))?;
        carry_debts(&was, &mut written);
        m.draft
            .edit_face(f, |r| {
                for (l, w) in r.loops.iter_mut().zip(written) {
                    for (u, w) in l.uses.iter_mut().zip(w.uses) {
                        u.geom = w.geom;
                        u.bound = w.bound;
                    }
                }
            })
            .ok_or_else(defect)?;
    }
    Ok(())
}
