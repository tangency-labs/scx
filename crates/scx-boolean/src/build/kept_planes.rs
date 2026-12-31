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
//!
//! Where a plane's frame has its origin says nothing about the faces: planes are compared over the
//! box of the operands ([`apart`]), and at a corner read from their point nearest it ([`near`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{carry_debts, rewrite};
use scx_brep::{Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::tol::rounding_of_copies;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::whole::Pace;
use super::{Absorbed, Kept, defect};
use crate::error::BooleanError;
use crate::faceface::Coincidence;
use crate::geom::{Operands, Side, pay, recorded};
use crate::imprint::{Imprint, loops_error};

/// A plane by a point and its unit normal, and how far a corner may go to it.
type Flat = (Point3, Vec3, f64);

/// The middle of the box about both operands, and half its size each way.
type Reach = (Point3, Vec3);

/// The box about both operands, one that has none (it reaches infinity) left out as
/// [`Operands::size`] does; `None` where neither has one.
fn reach_of(ops: Operands<'_>) -> Option<Reach> {
    let boxes = [ops.a, ops.b]
        .into_iter()
        .filter_map(scx_brep::Brep::bounding_box);
    let b = boxes.reduce(scx_num::extent3d::Extent3d::union)?;
    let half = (b.max() - b.min()) * 0.5;
    Some((b.min() + half, half))
}

/// A bound on how far the planes `p` and `q`, turned one way, are from each other along their
/// normals at any place of the box: the difference of the two heights is linear, so it is that at
/// the middle and at most what the normals differ by times half the box each way. The heights are
/// exact sums, so no origin far off along its plane adds to them or hides in them.
fn apart(p: &Plane, q: &Plane, (c, half): Reach) -> f64 {
    let (n, m) = (p.frame().z().as_vec(), q.frame().z().as_vec());
    let m = if n.dot(m) < 0.0 { -m } else { m };
    let (o, w) = (p.frame().origin(), q.frame().origin());
    let turn = n - m;
    if turn == Vec3::new(0.0, 0.0, 0.0) {
        return Expansion::height(o, n, w).mag();
    }
    let at = Expansion::height(o, n, c) - Expansion::height(w, m, c);
    at.mag() + turn.x.abs() * half.x + turn.y.abs() * half.y + turn.z.abs() * half.z
}

/// The plane `p` by its point nearest `c`.
fn near(p: &Plane, c: Point3) -> (Point3, Vec3) {
    let n = p.frame().z().as_vec();
    let h = Expansion::height(p.frame().origin(), n, c).mid();
    (c - n * h, n)
}

/// Puts the corners of the kept faces that are one with a face of the other operand, on another
/// plane, and the straight edges ending there, on the planes the result keeps (the module's doc).
/// A corner moved past its coincidence records how far.
///
/// A unit is paid for each kept face and edge slot, each corner and each edge read at one, and each
/// use of a face written anew. The bare looks (at the pairs, which their search paid for, at the uses
/// of an edge or a face, at a corner's planes) are one unit each 64. The stop is asked in blocks.
/// Where no such pair is, nothing is read past the pairs.
pub(super) fn settle(
    ops: Operands<'_>,
    m: &mut Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    absorbed: &Absorbed,
    coincident: &[Coincidence],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let rounding = rounding_of_copies(ops.size()).mm();
    let Some(reach_of_both) = reach_of(ops) else {
        return Ok(());
    };
    // The operand faces of a pair on two planes, each with the reach the pair was read at.
    let mut of_pair: BTreeMap<(Side, FaceId), f64> = BTreeMap::new();
    let overlap = coincident
        .iter()
        .map(|c| [(Side::A, c.faces[0]), (Side::B, c.faces[1])]);
    let merged = absorbed
        .values()
        .filter_map(|&(s, side, of)| Some([kept.get(&s).map(|k| (k.side, k.of))?, (side, of)]));
    let mut pace = Pace::new(budget, stop);
    for pair in overlap.chain(merged) {
        pace.look()?;
        let [Some(f), Some(g)] = pair.map(|(side, of)| ops.of(side).face(of)) else {
            continue;
        };
        let (Surface::Plane(p), Surface::Plane(q)) = (f.surface(), g.surface()) else {
            continue;
        };
        // On one plane to the rounding: no corner is off it, and faces drawn flush pay no more.
        if apart(p, q, reach_of_both) <= rounding {
            continue;
        }
        let reach = ops.closed_form_tol(f.accuracy(), g.accuracy())?;
        for x in pair {
            let r = of_pair.entry(x).or_insert(reach);
            *r = r.max(reach);
        }
    }
    if of_pair.is_empty() {
        return Ok(());
    }
    let mut paired: BTreeMap<FaceId, f64> = BTreeMap::new();
    for (&f, k) in kept {
        pace.step()?;
        if let Some(&reach) = of_pair.get(&(k.side, k.of))
            && m.draft.face(f).is_some()
        {
            paired.insert(f, reach);
        }
    }
    // The edges at each corner of those faces.
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &f in paired.keys() {
        let face = m.draft.face(f).ok_or_else(defect)?;
        for u in face.uses() {
            pace.look()?;
            let e = m.draft.edge(u.record().edge).ok_or_else(defect)?;
            at.extend(e.ends().map(|v| (v, Vec::new())));
        }
    }
    if at.is_empty() {
        return Ok(());
    }
    // The slots, deleted edges' too, are what a pass over the edges walks.
    for slot in (0_u32..).take(m.draft.edge_slots()) {
        pace.step()?;
        let Some(e) = m.draft.edge(EdgeId::from_raw(slot)) else {
            continue;
        };
        for v in e.ends() {
            if let Some(es) = at.get_mut(&v) {
                es.push(e.id());
            }
        }
    }
    let mut placed: BTreeMap<VertexId, Point3> = BTreeMap::new();
    for (&v, es) in &at {
        pace.step()?;
        let from = m.draft.vertex(v).ok_or_else(defect)?.point();
        if let Some(p) = corner(m, (v, es), &paired, rounding, &mut pace)?
            && from.distance(p) > rounding
        {
            placed.insert(v, p);
        }
    }
    // An edge has its line on its planes where both its ends are on them: a corner with an edge to
    // a place off its planes stays, and with it those that count on it.
    let mut look: Vec<VertexId> = placed.keys().copied().collect();
    while let Some(v) = look.pop() {
        if !placed.contains_key(&v) {
            continue;
        }
        pace.step()?;
        let es = at.get(&v).map_or(&[][..], Vec::as_slice);
        let mut stays = false;
        for &e in es {
            if !on_its_planes(m, e, &placed, rounding, &mut pace)? {
                stays = true;
                break;
            }
        }
        if !stays {
            continue;
        }
        placed.remove(&v);
        for &e in es {
            pace.look()?;
            let ends = m.draft.edge(e).ok_or_else(defect)?.ends();
            look.extend(ends.into_iter().filter(|w| *w != v));
        }
    }
    for (&v, &p) in &placed {
        pace.look()?;
        let rec = m.draft.vertex_mut(v).ok_or_else(defect)?;
        let by = rec.point.distance(p);
        rec.point = p;
        if by > ops.coincidence(recorded(rec.accuracy.as_deref()), None) {
            let bound = Recorded::measured(Length::from_mm(by)).ok_or_else(defect)?;
            rewrite(&mut rec.accuracy, Some(Arc::new(bound)));
        }
    }
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for e in placed.keys().filter_map(|v| at.get(v)).flatten() {
        pace.look()?;
        edges.insert(*e);
    }
    straighten(m, &edges, rounding, doc, budget, stop)
}

/// Whether both ends of `e`, those of `placed` where they go, are on the plane of every face it
/// bounds. A unit, and a look a use.
fn on_its_planes(
    m: &Imprint,
    e: EdgeId,
    placed: &BTreeMap<VertexId, Point3>,
    rounding: f64,
    pace: &mut Pace<'_>,
) -> Result<bool, BooleanError> {
    pace.step()?;
    let edge = m.draft.edge(e).ok_or_else(defect)?;
    let ends = edge.ends().map(|v| {
        let stands = || m.draft.vertex(v).map(scx_brep::Vertex::point);
        placed.get(&v).copied().or_else(stands)
    });
    for f in edge.fins() {
        pace.look()?;
        let Some(Surface::Plane(p)) = m.draft.face(f.face).map(scx_brep::Face::surface) else {
            return Ok(false);
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        let on =
            |q: &Option<Point3>| q.is_some_and(|q| Expansion::height(o, n, q).mag() <= rounding);
        if !ends.iter().all(on) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Where the planes kept at `v`, a corner of the edges `es`, meet; `None` for a corner that is not
/// of plane faces and straight edges alone, or that this step leaves. A unit an edge, a look a use,
/// and a look a plane each time.
fn corner(
    m: &Imprint,
    (v, es): (VertexId, &[EdgeId]),
    paired: &BTreeMap<FaceId, f64>,
    rounding: f64,
    pace: &mut Pace<'_>,
) -> Result<Option<Point3>, BooleanError> {
    let mut faces = BTreeSet::new();
    for &e in es {
        pace.step()?;
        let edge = m.draft.edge(e).ok_or_else(defect)?;
        let Some(EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }) = edge.shape()
        else {
            return Ok(None);
        };
        for f in edge.fins() {
            pace.look()?;
            faces.insert(f.face);
        }
    }
    let from = m.draft.vertex(v).ok_or_else(defect)?.point();
    let mut flats: Vec<Flat> = Vec::with_capacity(faces.len());
    for f in faces {
        let Surface::Plane(p) = m.draft.face(f).ok_or_else(defect)?.surface() else {
            return Ok(None);
        };
        let (o, n) = near(p, from);
        let reach = paired.get(&f).map_or(rounding, |r| r.max(rounding));
        flats.push((o, n, reach));
    }
    // Twice: the second takes off what the first's rounding left.
    let Some(p) = meeting(&flats, from, pace)? else {
        return Ok(None);
    };
    let Some(p) = meeting(&flats, p, pace)? else {
        return Ok(None);
    };
    Ok((flats.iter().all(|&q| height(q, p).abs() <= rounding)).then_some(p))
}

fn height((o, n, _): Flat, p: Point3) -> f64 {
    n.dot(p - o)
}

/// The point nearest `p` on the planes: on each in turn, the one farthest from parallel to those
/// before it first, along its normal less its part along theirs. `None` past a plane's reach.
fn meeting(
    planes: &[Flat],
    mut p: Point3,
    pace: &mut Pace<'_>,
) -> Result<Option<Point3>, BooleanError> {
    let least = fmath::sin(PARALLEL_ANGLE_RAD);
    let mut along: Vec<Vec3> = Vec::with_capacity(3);
    // Three directions are all there are.
    while along.len() < 3 {
        let part = |n: Vec3| along.iter().fold(n, |w, &u| w - u * w.dot(u));
        let mut next: Option<(Flat, Vec3)> = None;
        for &q in planes {
            pace.look()?;
            let w = part(q.1);
            // the last of equals
            if next.is_none_or(|(_, far)| w.length() >= far.length()) {
                next = Some((q, w));
            }
        }
        let Some((q, w)) = next.filter(|x| x.1.length() > least) else {
            break;
        };
        let u = w * (1.0 / w.length());
        let step = height(q, p) / q.1.dot(u);
        let within = step.abs() <= q.2;
        if !within {
            return Ok(None);
        }
        p -= u * step;
        along.push(u);
    }
    Ok(Some(p))
}

/// Makes each of the straight `edges` that ends off a vertex of its own the line between the two,
/// and writes the faces it bounds on it.
fn straighten(
    m: &mut Imprint,
    edges: &BTreeSet<EdgeId>,
    rounding: f64,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let mut lines: BTreeMap<EdgeId, EdgeShape> = BTreeMap::new();
    let mut faces: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    let mut pace = Pace::new(budget, stop);
    for &e in edges {
        pace.look()?;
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
            pace.look()?;
            faces.entry(f.face).or_default().push(e);
        }
        let curve = Curve::Line(line);
        lines.insert(e, EdgeShape::Curve { curve, interval });
    }
    let mut kept = BTreeMap::new();
    for (&f, es) in &faces {
        // a loop knows how many uses it has: no walk before they are paid for
        for l in &m.draft.face(f).ok_or_else(defect)?.record().loops {
            pay(l.uses.len() as u64, budget, stop)?;
        }
        let mut uses = m.draft.kept_uses(f, &doc).ok_or_else(defect)?;
        for &e in es {
            // Taken out and let go: it is written anew on its new line. (A look was paid for it.)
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
