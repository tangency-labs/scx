// Written for solidcorex. Apache-2.0.
//! A net edit's moved faces against the rest of the body (rows PF5257, PF6870): a point of a
//! face moved through another face leaves a body that passes through itself, which bounds no
//! solid. The pin runs its solid check on the edit's result (`surface_cvs::stays_solid`) and
//! refuses a solid that no longer passes it, kinks allowed. So does this, by scx's check of
//! what the edit could have changed ([`stays_solid`]), after two faults of the moved records
//! that no body can be written with, each asked against the body as it was:
//!
//! 1. **Vertices** ([`vertices_apart`]): a moved vertex comes within the zone of another it
//!    was apart from (a box's top corner moved down onto the bottom's: the edge between them
//!    is no edge). Asked before that edge is given its line.
//! 2. **Loops** ([`loops_hold`]): a planar face whose edges moved no longer bounds a region
//!    of its plane, its loops crossing or touching themselves or each other or a hole left
//!    outside (the side of a box whose top corner has passed its bottom one). Exact, in the
//!    plane; asked on the draft, since a loop that crosses itself has no side to finish.
//!
//! A refusal needs the fault proved and the body before proved free of it; what is not settled
//! leaves the body standing, owing [`Owed::EditPairs`].

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Draft, Entity, FaceId, VertexId};
use scx_check::{CheckError, Finding, Findings, Scope, Undecided, check, check_since};
use scx_curve::{CurveError, ShapeTest};
use scx_num::budget::{Budget, Exhausted};
use scx_num::cert::{Owed, Proofs};
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_planar::{PlanarError, Segment};
use scx_surface::Flaw;

use super::NetRefusal;
use crate::error::LocalError;
use crate::loops::{draft_region_loops, face_region, loops_apart, plane_frame, plane_region_spans};
use crate::replace::LOOP_BOX_PAD;

/// Refuses a vertex of `shifted` (each with its new place) that comes within `tol` of a
/// vertex it was farther from in `body`.
// perf: every vertex of the body against each shifted one, a distance each (PF5257).
pub(super) fn vertices_apart(
    body: &Brep,
    shifted: &BTreeMap<VertexId, [f64; 3]>,
    tol: f64,
) -> Result<(), LocalError> {
    let now = |v: VertexId, was: Point3| shifted.get(&v).map_or(was, |&p| Point3::from_array(p));
    for &vertex in shifted.keys() {
        let Some(was) = body.vertex(vertex).map(scx_brep::Vertex::point) else {
            continue;
        };
        let at = now(vertex, was);
        for o in body.vertices() {
            let (other, stood) = (o.id(), o.point());
            if other != vertex && at.distance(now(other, stood)) <= tol && was.distance(stood) > tol
            {
                return Err(NetRefusal::VerticesMeet { vertex, other }.into());
            }
        }
    }
    Ok(())
}

/// Whether the loops `loops` (outer first) of a face in the plane of `frame` bound a region: `None` where that is not
/// read.
fn bound_region(
    frame: Option<&Frame>,
    loops: Option<Vec<Vec<Segment>>>,
    res: Resolution,
) -> Option<bool> {
    let mut loops = loops.filter(|l| !l.is_empty())?;
    if loops_apart(&loops, LOOP_BOX_PAD * res.zone().mm()) {
        return Some(true);
    }
    let outer = loops.remove(0);
    match face_region(frame?, outer, loops, res) {
        Ok(_) => Some(true),
        Err(
            PlanarError::Crossing { .. }
            | PlanarError::Touching { .. }
            | PlanarError::HoleOutside { .. }
            | PlanarError::HoleInHole { .. },
        ) => Some(false),
        Err(_) => None,
    }
}

/// Refuses a planar face of `faces` whose loops bounded a region of its plane in `body` and
/// bound none on `draft`; owes a face whose loops bound none now where whether they did before
/// is not read. A face with an edge the plane's segments do not read (a rational spline, one of
/// degree above 3) is not judged here: the moved face the edge bounds is asked by
/// [`stays_solid`].
pub(super) fn loops_hold(
    body: &Brep,
    draft: &Draft,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    let res = body.resolution();
    for &face in faces {
        let now = draft.face(face);
        let frame = now.and_then(plane_frame);
        if bound_region(frame, now.and_then(draft_region_loops), res) != Some(false) {
            continue;
        }
        let was = body.face(face);
        let frame = was.and_then(plane_frame);
        match bound_region(frame, was.and_then(plane_region_spans), res) {
            Some(true) => return Err(NetRefusal::LoopsCross { face }.into()),
            Some(false) => {}
            None => cx.scratch.owe(Owed::EditPairs, None),
        }
    }
    Ok(())
}

/// Whether the check's `f` is a kink: a face creased across a knot of its net, or an edge's
/// curve kinked at one, a shape a control-point edit makes and a solid may have (the pin's
/// `KINKS`).
const fn is_kink(f: &Finding) -> bool {
    matches!(
        f,
        Finding::SurfaceFlaw {
            flaw: Flaw::Crease { .. },
            ..
        } | Finding::CurveShape {
            test: ShapeTest::Kink,
            ..
        }
    )
}

/// The refusal for the check's fault `f`.
fn refusal(f: &Finding) -> NetRefusal {
    match *f {
        Finding::FacesCross { a, b, .. } => NetRefusal::FacesCross { face: a, other: b },
        Finding::RadialOrder { edge, .. } => NetRefusal::EdgeCrossed { edge },
        Finding::FaceFolds { face, .. }
        | Finding::SurfaceFlaw {
            face,
            flaw: Flaw::Folds,
            ..
        } => NetRefusal::FaceFolds { face },
        ref other => NetRefusal::Unsound {
            at: other.sites().0,
        },
    }
}

/// `ask` run proving, on what `budget` has left, and charged to it: out of work where the
/// budget, or any question's share of it, ran out, whatever else was found.
fn asked(
    budget: &mut Budget,
    cx: &mut Cx<'_>,
    ask: impl FnOnce(&mut Cx<'_>) -> Result<Findings, CheckError>,
) -> Result<Findings, LocalError> {
    let limit = budget.limit();
    let found = cx
        .metered(budget, |cx| {
            let proving = cx.settings.with_proofs(Proofs::Prove);
            ask(&mut Cx::new(
                cx.doc, &proving, cx.scratch, cx.stop, cx.trace,
            ))
        })
        .map_err(|e| match e {
            CheckError::Exhausted { .. } => spent(limit),
            _ => LocalError::Stopped,
        })?;
    if found.ran_short() || budget.used() > limit {
        return Err(spent(limit));
    }
    Ok(found)
}

/// The error for work past `limit`.
fn spent(limit: u64) -> LocalError {
    CurveError::Exhausted(Exhausted { limit }).into()
}

/// The faces a question at `sites` is about: the faces it names and those at its edges.
fn faces_at(body: &Brep, (first, second): (Entity, Option<Entity>)) -> BTreeSet<FaceId> {
    let mut faces = BTreeSet::new();
    for at in [Some(first), second].into_iter().flatten() {
        match at {
            Entity::Face(f) => faces.extend([f]),
            Entity::Edge(e) => faces.extend(body.edge_faces(e)),
            Entity::Vertex(v) => faces.extend(
                body.vertex(v)
                    .into_iter()
                    .flat_map(scx_brep::Vertex::edges)
                    .flat_map(|e| body.edge_faces(e.id())),
            ),
            _ => {}
        }
    }
    faces
}

/// Whether the check of the body before, `before`, settled the question the fault `f` answers.
/// Two faces that cross each other show at their edge's order, at the pair or in a loop, so an
/// open question of any of these about the same faces leaves the fault's open too; any other
/// fault's question is the one at its own place.
fn settled_before(body: &Brep, before: &Findings, f: &Finding) -> bool {
    let crossing = matches!(
        f,
        Finding::FacesCross { .. } | Finding::RadialOrder { .. } | Finding::LoopsCross { .. }
    );
    let faces = faces_at(body, f.sites());
    !before.undecided.iter().any(|u| {
        u.sites() == f.sites()
            || crossing
                && matches!(
                    u,
                    Undecided::FacesCross { .. }
                        | Undecided::ShellsTouch { .. }
                        | Undecided::SsiRefused { .. }
                        | Undecided::FacesTangent { .. }
                        | Undecided::RadialOrder { .. }
                        | Undecided::LoopsCross { .. }
                )
                && faces.is_subset(&faces_at(body, u.sites()))
    })
}

/// Refuses `made`, the edit's result, where `body` was a solid that passes the full check and
/// `made` is one no more, naming the first fault: the check's questions
/// ([`scx_check::check_since`]), the gaps and the face pairs asked only of what the edit could
/// have changed. They are asked proving in every mode, so that a refusal never stands on a
/// sample (the faces' order at an edge read at one point of it) and nothing open is filed out
/// of sight. A kink ([`is_kink`]) is no fault. A body that is no solid, or that failed before,
/// is not judged, as the pin judges none. Two faces that only touch pass, as in the pin.
///
/// The body stands, owing [`Owed::EditPairs`], where a question about a face of the edit is not
/// settled, and where the result has a fault that the check of the body before does not settle
/// it was free of ([`settled_before`]). A pair that `body`'s own check left undecided, both of it as it was, is not
/// asked again: that debt belongs to the feature that made the pair and stays noted on the body, and
/// [`Scope::Full`] lists the pair. Either check cut short by the budget ends the edit as
/// out of work, before any fault is named. The work is charged to `budget`, the edit's.
// perf: a proving check of the result for each net edit of a solid (PF5257, PF6870), as the pin
// runs two, of the body and of its result; the body's own only where the result has a fault.
pub(super) fn stays_solid(
    body: &Brep,
    made: &Brep,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    if !body.regions().any(scx_brep::Region::is_solid) {
        return Ok(());
    }
    let found = asked(budget, cx, |cx| {
        check_since(made, body, None, &[], cx, Scope::Feature)
    })?;
    let mut faults = found.list.iter().filter(|f| !is_kink(f)).peekable();
    let mut open = false;
    if faults.peek().is_some() {
        let before = asked(budget, cx, |cx| check(body, cx, Scope::Full))?;
        if before.list.iter().all(is_kink) {
            if let Some(f) = faults.find(|f| settled_before(body, &before, f)) {
                return Err(refusal(f).into());
            }
            open = true;
        }
    }
    let touched: BTreeSet<FaceId> = scx_check::faces_since(made, body).into_iter().collect();
    open |= found
        .undecided
        .iter()
        .any(|u| !faces_at(made, u.sites()).is_disjoint(&touched));
    if open {
        cx.scratch.owe(Owed::EditPairs, None);
    }
    Ok(())
}
