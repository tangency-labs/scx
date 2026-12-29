// Written for solidcorex. Apache-2.0.
//! A cylinder face's seam taken off a smooth section the Boolean cut it on (row PF5460, Brett's
//! `cylinder_intersect`; beyond the pin, which leaves the section in two edges).
//!
//! A face that wraps its cylinder's axis keeps one seam edge, a ruling from a closed rim about
//! the axis to the face's other boundary. Where a cut takes the top of the wall away, the
//! seam's ruling ends wherever the cut's section crosses it: a post cut across by a cylinder
//! whose lowest point lies on the post's seam line has its one smooth section split there
//! into two edges, the vertex holding only the seam and the two pieces. The split is the
//! surface's parameterisation, not a feature of the body (#2864): a pick on the section names
//! half of it, and a round along it is two faces meeting across a cross edge.
//!
//! **The class** (t2's ruling A, 12-18; nothing else is touched). The face is on a cylinder
//! and has one seam edge, a ruling, from a closed circle about the axis (its rim) to a vertex
//! `v` that holds the seam and exactly two other edges. Those two are pieces of the build's
//! sections ([`Imprint::cuts`], no lying piece and no fold), between the face and one other
//! face, and leave `v` in opposite directions (their tangents antiparallel within
//! [`PARALLEL_ANGLE_RAD`]): `v` is no node, corner or crease of the body. Past either piece's
//! far end the section is followed on while that vertex holds only it and another piece of a
//! section between the same faces running on (where an operand's seam crossed the section
//! twice, the seam's other piece taken out: a post seam at 85 degrees here); those vertices
//! are joined with `v`, and the section's far ends are the ends of that run. None of the
//! face, the other face, the pieces or those vertices is named by a warning or a raise of
//! the build (a lens,
//! wafer, film, bridge or reach repair), and no piece is a run along a boundary
//! ([`Imprint::runs`]) or a bridged span.
//!
//! **The route, chosen up front from the geometry.** The seam is put on a ruling in the
//! middle third of the widest certified free gap of the face's features
//! ([`seam_room_in_draft`]): its end leaves `v` along the ruling for the face's other rim, a
//! plain circular arc, which is split there (the seam's new end vertex). Where there is no
//! such gap, the face keeps its valid split. The seam is never turned through the section's
//! far ends, though they are existing vertices: each is where the section meets the cap, so
//! each is the End of any round or chamfer along the section, and a seam there crowds that
//! End (a fourth edge at it) and runs into the blend's band. The pin itself refuses the round
//! there (`TrimLeaks`, row `PF5460`'s probe of the pin's open shaft with its seam through the
//! flat's foot), where it builds it with the seam on a free ruling.
//!
//! **Atomic.** The turn and the join are one edit: it stands only where it did what the class
//! asks (the section's pieces joined into one between its far ends, `v` and the vertices
//! past it gone, the face's one seam running from its rim to the arc's new vertex, the arc
//! split into two circular arcs), else the draft is put
//! back as it was. A budget or stop refusal is the Boolean's. The edit runs after every stage
//! that reads the draft's edge ids (films, bridges, reaches, sampled records), just before the
//! draft is finished, so no reference goes stale; the finish records the join and the split
//! in the result's changes.

use scx_brep::op::{Raise, Trace, Warning};
use std::collections::BTreeMap;

use scx_brep::seam::{SeamError, SeamRoom, Turned, lift_seam_fitting, or_left, seam_room_in_draft};
use scx_brep::{Document, EdgeId, EdgeShape, Entity, FaceId, Refusal, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::BooleanError;
use crate::imprint::Imprint;

/// One face's seam in the class (module docs).
#[derive(Debug, Clone, PartialEq, Eq)]
struct Plan {
    face: FaceId,
    /// The vertex on the seam's rim.
    rim: VertexId,
    /// The vertex the seam ends at on the section, then each vertex past it where the
    /// section runs on between two of its pieces and nothing else: the vertices joined.
    inner: Vec<VertexId>,
    /// The section's pieces between its far ends.
    pieces: Vec<EdgeId>,
    /// The section's far ends.
    far: [VertexId; 2],
}

/// Turns, in `m`'s draft, each cylinder face's seam that ends on a smooth section (module
/// docs) off it, the section's pieces joined. `warnings` and `raised` are the build's so far.
/// Returns the faces turned.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] / [`BooleanError::Cancelled`] from a turn's fits.
pub(super) fn turn_off_curves(
    m: &mut Imprint,
    doc: Document,
    warnings: &[Warning],
    raised: &[Raise],
    budget: &mut Budget,
    stop: &Stop,
    trace: &dyn Trace,
) -> Result<Vec<FaceId>, BooleanError> {
    let named: Vec<Entity> = warnings
        .iter()
        .map(|w| w.entity)
        .chain(raised.iter().map(|r| r.entity))
        .collect();
    let faces: Vec<FaceId> = m
        .draft
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let mut turned = Vec::new();
    for f in faces {
        stop.check()?;
        // Planned on the draft as it stands: an earlier turn may have moved this face's
        // neighbours.
        let Some(p) = plan(m, f, &named) else {
            continue;
        };
        let Some(room) = route(m, &p, doc, trace) else {
            continue;
        };
        let backup = m.draft.clone();
        let done = or_left(
            lift_seam_fitting(&mut m.draft, f, &room, &doc, budget, stop),
            trace,
        );
        // The section's pieces, traced curves, joined at `v` and the vertices past it into
        // one: the pin's `DeleteTopologicalVertex` for curves that are not coincident
        // ([`scx_brep::Draft::join_curves_at_kept`]). A refused join puts the draft back.
        let mut kept = BTreeMap::new();
        let mut joined = done.is_ok();
        for &w in &p.inner {
            if !joined {
                break;
            }
            match (m.draft).join_curves_at_kept(w, &doc, m.proofs, &mut kept, budget) {
                Ok(_) => {}
                Err(Refusal::Exhausted(x)) => {
                    return Err(BooleanError::Exhausted { limit: x.limit });
                }
                Err(_) => joined = false,
            }
        }
        match done {
            Ok(t) if joined && holds(m, &p, &t) => turned.push(f),
            // Atomic (module docs): the edit did not do what the class asks.
            Ok(_) => m.draft = backup,
            Err(e) => {
                // A refused turn leaves the draft unchanged; the face keeps its valid split.
                m.draft = backup;
                refused(&e, budget)?;
            }
        }
    }
    Ok(turned)
}

/// A turn's refusal that is the Boolean's: the budget's or the stop's.
fn refused(e: &SeamError, budget: &Budget) -> Result<(), BooleanError> {
    match e.kind() {
        ErrorKind::Exhausted => Err(BooleanError::Exhausted {
            limit: budget.limit(),
        }),
        ErrorKind::Cancelled => Err(BooleanError::Cancelled),
        _ => Ok(()),
    }
}

/// The face's seam where it is in the class (module docs).
fn plan(m: &Imprint, f: FaceId, named: &[Entity]) -> Option<Plan> {
    let d = &m.draft;
    let face = d.face(f)?;
    let Surface::Cylinder(cyl) = face.surface() else {
        return None;
    };
    let frame = cyl.frame();
    let uses: Vec<EdgeId> = face
        .record()
        .loops
        .iter()
        .flat_map(|l| l.uses.iter().map(|u| u.edge))
        .collect();
    let held = |e: EdgeId| uses.iter().filter(|&&x| x == e).count();
    let mut seams = uses.iter().copied().filter(|&e| held(e) == 2);
    let seam = seams.next()?;
    if seams.any(|e| e != seam) {
        return None;
    }
    let sg = d.edge(seam)?.shape()?.clone();
    if !matches!(
        sg,
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    ) {
        return None;
    }
    let ends = d.edge(seam)?.ends();
    let at = |v: VertexId| -> Vec<EdgeId> {
        d.vertex(v)
            .map_or_else(Vec::new, |x| x.edges().map(scx_brep::Edge::id).collect())
    };
    let axis: Vec3 = frame.z().into();
    // A closed circle about the axis: the rim a seam end may lie on.
    let rim = |e: EdgeId| {
        d.edge(e).is_some_and(|x| {
            let [a, b] = x.ends();
            a == b
                && matches!(x.shape(), Some(EdgeShape::Curve { curve: Curve::Circle(c), .. })
                    if c.frame().z().as_vec().cross(axis).length() <= PARALLEL_ANGLE_RAD)
        })
    };
    let [a, b] = ends;
    let (v, rim_v) = match (at(a).iter().any(|&e| rim(e)), at(b).iter().any(|&e| rim(e))) {
        (true, false) => (b, a),
        (false, true) => (a, b),
        _ => return None,
    };
    let pieces: Vec<EdgeId> = at(v).into_iter().filter(|&e| e != seam).collect();
    let &[p, q] = pieces.as_slice() else {
        return None;
    };
    // Pieces of the build's sections: no lying piece, fold, run or bridged span.
    let section = |e: EdgeId| {
        m.cuts.contains(&e)
            && !m.lying.contains(&Some(e))
            && !m.folded.contains(&e)
            && !m.runs.contains(&e)
            && !m.bridged.iter().any(|(es, ..)| es.contains(&e))
    };
    if !section(p) || !section(q) {
        return None;
    }
    let faces_of = |e: EdgeId| -> Option<Vec<FaceId>> {
        let mut on: Vec<FaceId> = d.edge(e)?.fins().map(|x| x.face).collect();
        on.sort_unstable();
        Some(on)
    };
    let (fp, fq) = (faces_of(p)?, faces_of(q)?);
    if fp != fq || fp.len() != 2 || !fp.contains(&f) {
        return None;
    }
    let g = *fp.iter().find(|&&x| x != f)?;
    // A piece's direction leaving `w`, and its other end.
    let leaving = |e: EdgeId, w: VertexId| -> Option<(Vec3, VertexId)> {
        let x = d.edge(e)?;
        let [s, t] = x.ends();
        let Some(EdgeShape::Curve { curve, interval }) = x.shape() else {
            return None;
        };
        let (at, side, sign, other) = if s == w {
            (interval.min(), Approach::Above, 1.0, t)
        } else {
            (interval.max(), Approach::Below, -1.0, s)
        };
        let d: Vec3 = curve.jet::<1>(at, side).d[0].normalized()?.into();
        Some((d * sign, other))
    };
    // Two pieces running on through `w`: leaving it in opposite directions.
    let runs_on = |a: EdgeId, b: EdgeId, w: VertexId| -> Option<(VertexId, VertexId)> {
        let ((ta, wa), (tb, wb)) = (leaving(a, w)?, leaving(b, w)?);
        (ta.dot(tb) <= -fmath::cos(PARALLEL_ANGLE_RAD) && wa != w && wb != w).then_some((wa, wb))
    };
    let (wp, wq) = runs_on(p, q, v)?;
    // The section runs on past each far end that holds only it, another piece of a section
    // between the same two faces running on there (the vertex an operand's seam left on
    // it, the seam taken out: the 85 degree seam): those vertices go with `v`.
    let mut pieces = vec![p, q];
    let mut inner = vec![v];
    let mut far = [wp, wq];
    for (w, mut e) in far.iter_mut().zip([p, q]) {
        loop {
            let at_w = at(*w);
            let &[a, b] = at_w.as_slice() else { break };
            let next = if a == e { b } else { a };
            if pieces.contains(&next) || !section(next) || faces_of(next)? != fp {
                break;
            }
            let Some((_, on)) = runs_on(e, next, *w) else {
                break;
            };
            pieces.push(next);
            inner.push(*w);
            *w = on;
            e = next;
        }
    }
    let [w0, w1] = far;
    if w0 == w1 || inner.contains(&w0) || inner.contains(&w1) {
        return None;
    }
    // An open section between genuine trim ends: at each far end it meets a plain circular
    // arc of `f` about the axis on a plane cap (the one cap at both ends), and no other edge
    // between `f` and `g` takes it on. A closed section (a circle of the two walls, cut only
    // where it crosses another face's seam) or a section ending on anything else is not the
    // class (t2's ruling: one closed coaxial rim, a surviving plain circular cap arc).
    let origin = frame.origin();
    let coaxial = |c: &scx_curve::Circle| {
        let o: Vec3 = c.frame().origin() - origin;
        c.frame().z().as_vec().cross(axis).length() <= PARALLEL_ANGLE_RAD
            && o.cross(axis).length() <= PARALLEL_ANGLE_RAD * (1.0 + c.radius().mm())
    };
    let mut cap = None;
    for w in far {
        let mut on_cap = None;
        for e in at(w) {
            let on = faces_of(e)?;
            if on == fp && !pieces.contains(&e) {
                return None;
            }
            if !on.contains(&f) || on == fp || on.len() != 2 {
                continue;
            }
            let c = *on.iter().find(|&&x| x != f)?;
            let x = d.edge(e)?;
            let arc = x.ends()[0] != x.ends()[1]
                && matches!(x.shape(), Some(EdgeShape::Curve { curve: Curve::Circle(k), .. }) if coaxial(k));
            let plane = d
                .face(c)
                .is_some_and(|y| matches!(y.surface(), Surface::Plane(_)));
            if arc && plane {
                on_cap = Some(c);
            }
        }
        let c = on_cap?;
        if *cap.get_or_insert(c) != c {
            return None;
        }
    }
    let touched: Vec<Entity> = [Entity::Face(f), Entity::Face(g), Entity::Edge(seam)]
        .into_iter()
        .chain(pieces.iter().map(|&e| Entity::Edge(e)))
        .chain(inner.iter().map(|&w| Entity::Vertex(w)))
        .collect();
    if named.iter().any(|x| touched.contains(x))
        || inner
            .iter()
            .any(|&w| m.reached.iter().any(|&(x, _)| x == w))
    {
        return None;
    }
    Some(Plan {
        face: f,
        rim: rim_v,
        inner,
        pieces,
        far,
    })
}

/// The route for `p`, chosen from the geometry before anything is written (module docs).
fn route(m: &Imprint, p: &Plan, doc: Document, trace: &dyn Trace) -> Option<SeamRoom> {
    match or_left(seam_room_in_draft(&m.draft, p.face, &doc), trace) {
        Ok(room @ SeamRoom::Turn { .. }) => Some(room),
        _ => None,
    }
}

/// Whether turn `t` did what the class asks (module docs).
fn holds(m: &Imprint, p: &Plan, t: &Turned) -> bool {
    let d = &m.draft;
    // One piece left, running between the two far ends; the joined vertices gone.
    let live: Vec<EdgeId> = p
        .pieces
        .iter()
        .copied()
        .filter(|&e| d.edge(e).is_some())
        .collect();
    let joined = matches!(live.as_slice(), &[e] if d.edge(e).is_some_and(|x| {
        let [s, t] = x.ends();
        (s, t) == (p.far[0], p.far[1]) || (t, s) == (p.far[0], p.far[1])
    }));
    if !joined
        || p.inner
            .iter()
            .any(|&w| d.vertex(w).is_some_and(|x| x.edges().next().is_some()))
    {
        return false;
    }
    let Some(face) = d.face(p.face) else {
        return false;
    };
    let uses: Vec<EdgeId> = face
        .record()
        .loops
        .iter()
        .flat_map(|l| l.uses.iter().map(|u| u.edge))
        .collect();
    let seams: Vec<EdgeId> = {
        let mut s: Vec<EdgeId> = uses
            .iter()
            .copied()
            .filter(|&e| uses.iter().filter(|&&x| x == e).count() == 2)
            .collect();
        s.sort_unstable();
        s.dedup();
        s
    };
    let &[seam] = seams.as_slice() else {
        return false;
    };
    let Some(ends) = d.edge(seam).map(scx_brep::Edge::ends) else {
        return false;
    };
    let circle = |e: EdgeId| {
        d.edge(e).is_some_and(|x| {
            matches!(
                x.shape(),
                Some(EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                })
            )
        })
    };
    let rim = |w: VertexId| {
        d.vertex(w).is_some_and(|x| {
            x.edges()
                .any(|e| e.ends()[0] == e.ends()[1] && circle(e.id()))
        })
    };
    if !ends.contains(&p.rim) || !rim(p.rim) {
        return false;
    }
    let Some([arc, piece]) = t.split_arc() else {
        return false;
    };
    let landed = d.edge(arc).map(scx_brep::Edge::ends).and_then(|[s, e]| {
        d.edge(piece)
            .map(scx_brep::Edge::ends)
            .and_then(|ys| [s, e].into_iter().find(|w| ys.contains(w)))
    });
    circle(arc) && circle(piece) && landed.is_some_and(|w| ends.contains(&w))
}
