// Written for solidcorex. Apache-2.0.
//! Procedural faces put on their nets for a face-by-face edit, and back after it (rows `PF1050`,
//! `PF8753`; the pin's `OffsetExecutive::replace_implicit_offsets`, which its offset and its
//! `transform_face` both run first).
//!
//! The edits meet NURBS and closed-form surfaces, never a procedural definition. A face to be met
//! whose surface is a procedural sweep, revolution, extrusion, surface in a volume, offset or
//! draft wall is put on its net (the definition's NURBS image, [`Procedural::net_over`] over the
//! face's `uv` box: the same `uv`, so its pcurves stand) and the edit is made on that body, as the
//! pin's B-spline subclasses are their nets. Which faces are read is the caller's: `scx-offset`
//! reads the faces asked and those beside them, a face's move only those beside it.
//!
//! **Which nets.** Only a net whose certificate came within its aim ([`NetProof::Certified`]),
//! but for one the caller takes on its estimate ([`Pick::estimated`]).
//!
//! **Run on.** A wall turned from a conic other than an arc, or on the extrusion of a conic, whose flat end moves outward is
//! read from its definition run on to there ([`run_on`]), and put back on that. A turned arc's net goes on round it by itself,
//! and one on any other curve goes on along its end tangent.
//!
//! **After.** A kept face whose net is the definition's closed form (a revolution or an
//! extrusion of a line or conic, a screw with no approximation: the net is the definition to
//! the rounding of its control data) is put back on its procedural surface, unless the edit took the
//! face past the end of what that surface is defined over (row `PF12664`, [`runs_past`]): it keeps
//! the net, which was carried on and is as exact there. A fitted net (a
//! sweep along a path, a screw's approximation, a surface in a volume, an offset, a draft
//! wall) is within [`Procedural::bound`] of the definition, not on it: the face keeps the net,
//! as the pin's B-spline does, and the operation owes [`Owed::FitNetRead`] (the proof that the
//! result's faces on such a net lie within the resolution of the definition the caller made).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, WallsOn};
use scx_brep::{Brep, Changes, Edge, Entity, Face, FaceId, FinishCause};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_surface::{Definition, Generator, Motion, NetProof, Plane, Procedural, Surface};

use crate::replace::{GapCause, ReplaceRefusal};

mod conic;
mod run_on;

use conic::Conic;
use run_on::RunOn;

use crate::{LocalDefect, LocalError};

/// A face to read on its net.
#[derive(Debug, Clone, Copy)]
pub struct Pick {
    /// The face; one not on a procedural surface is left as it is.
    pub face: FaceId,
    /// Whether a net with no certificate is taken on its sampled bound, owing as a fitted one
    /// does (a chamfer held along its faces' sections, row `PF1992`).
    pub estimated: bool,
}

/// A body with procedural faces put on their nets, and what to put back.
#[derive(Debug)]
pub struct Read {
    /// The body read, every id kept.
    pub body: Brep,
    /// Each face read, with its own surface.
    pub own: BTreeMap<FaceId, Surface>,
    /// The faces read on fitted nets, which keep them; the others' nets are their definitions'
    /// closed forms, and they are put back on their own surfaces.
    fitted: BTreeSet<FaceId>,
    /// The faces read on their definition run on past their end ([`run_on`]), which they are put
    /// back on.
    run: BTreeMap<FaceId, Surface>,
    /// The read's changes: surfaces replaced, every id kept.
    changes: Changes,
}

/// Whether `p`'s net is a fit of its definition rather than its closed form.
fn fitted(p: &Procedural) -> bool {
    match p.definition() {
        Definition::Revolution(_) | Definition::Extrusion(_) | Definition::Blend(_) => false,
        Definition::Sweep(s) => match s.motion() {
            Motion::Screw(screw) => screw.approx() > 0.0,
            // A path's sweep, and any motion added later: a fit.
            _ => true,
        },
        _ => true,
    }
}

/// Whether `face`, an edit of a face on `own`'s net, runs past a side of what `own` is defined over
/// (a barrel's wall whose end was moved out: the arc turned ends where it was drawn). By more than
/// the extent is read to ([`scx_brep::Face::uv_enclosure_within`], a thousandth of [`READ`]): a side
/// that stayed is the domain's own, to its rounding.
///
/// The work charged is the extent's search, a cell a unit.
///
/// # Errors
///
/// [`CurveError::Exhausted`] and [`CurveError::Stopped`] from `budget` and `stop`.
fn runs_past(
    own: &Surface,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CurveError> {
    /// Of the greater of 1 and the domain's largest parameter.
    const READ: f64 = 1e-9;
    let Some(over) = face.uv_enclosure_within(budget, stop)? else {
        return Ok(false);
    };
    let past = |d: ParamDomain, e: Extent1d| match d {
        ParamDomain::Bounded(b) => {
            let read = READ * b.min().abs().max(b.max().abs()).max(1.0);
            e.min() < b.min() - read || e.max() > b.max() + read
        }
        _ => false,
    };
    let d = own.domain();
    Ok(past(d.u, over.x_interval()) || past(d.v, over.y_interval()))
}

/// `picks` put on their nets; `None` where none is on a procedural surface, or one has a net that
/// does not cover its face or is unproven (the edit then refuses it by name).
///
/// # Errors
///
/// Why the body with the nets did not finish.
pub fn read(
    body: &Brep,
    picks: impl IntoIterator<Item = Pick>,
    cx: &Cx<'_>,
) -> Result<Option<Read>, FinishCause> {
    read_run(body, picks, BTreeMap::new(), cx)
}

/// [`read`] for an edit that moves flat faces to the planes `onto`: a wall that `stands` beside one is read as far as it
/// ([`run_on`]), unless walls go on straight ([`WallsOn::Straight`]). One that the edit moves too goes on along its end
/// tangents (D84), as its net is continued.
///
/// # Errors
///
/// [`ReplaceRefusal::GapDoesNotClose`] where a wall's own curve ends before the plane beside it
/// ([`GapCause::WallEnds`]), of several walls the one that reaches least far; why the body with the nets did not finish; [`LocalError::Stopped`], asked
/// before each wall.
pub fn read_onto(
    body: &Brep,
    picks: impl IntoIterator<Item = Pick>,
    onto: &[(FaceId, Plane)],
    stands: impl Fn(FaceId) -> bool,
    cx: &Cx<'_>,
) -> Result<Option<Read>, LocalError> {
    let picks: Vec<Pick> = picks.into_iter().collect();
    let onto: BTreeMap<FaceId, Plane> = onto.iter().copied().collect();
    let mut run = BTreeMap::new();
    let mut ends: Option<Short> = None;
    let along = cx.settings.walls_on == WallsOn::AlongConic;
    for f in picks.iter().map(|p| p.face).filter(|&f| along && stands(f)) {
        let Some(face) = body.face(f) else { continue };
        let Surface::Procedural(p) = face.surface() else {
            continue;
        };
        // A fit stays on its net, which goes on along its end tangents.
        if fitted(p) || !matches!(p.proof(), NetProof::Certified { .. }) {
            continue;
        }
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        match run_past(body, face, p, &onto) {
            Ok(Some(p)) => {
                run.insert(f, p);
            }
            Ok(None) => {}
            Err(e) => keep_least(&mut ends, e),
        }
    }
    if let Some((_, e)) = ends {
        return Err(e);
    }
    Ok(read_run(body, picks, run, cx).map_err(LocalDefect::Finish)?)
}

/// [`read`], with the walls `run` read on those longer ones.
fn read_run(
    body: &Brep,
    picks: impl IntoIterator<Item = Pick>,
    run: BTreeMap<FaceId, Arc<Procedural>>,
    cx: &Cx<'_>,
) -> Result<Option<Read>, FinishCause> {
    let mut nets: Vec<(FaceId, Surface, bool)> = Vec::new();
    for Pick { face: f, estimated } in picks {
        let Some(face) = body.face(f) else { continue };
        let Surface::Procedural(p) = face.surface() else {
            continue;
        };
        // a held chamfer's sampled spans claim no bound, so its proof is never one to its aim
        let certified = matches!(p.proof(), NetProof::Certified { .. });
        if !certified && !estimated {
            return Ok(None);
        }
        let is_fit = !certified || fitted(p);
        let p = run.get(&f).unwrap_or(p);
        // The face's box is a rounded-out enclosure: a face running to the profile's ends
        // has one a few ulps past the net's knots, cut back to the domain as every reader
        // of a procedural face cuts it ([`scx_surface::one_period`], row `PF1737`).
        let window = face
            .uv_box()
            .map(|uv| scx_surface::one_period(face.surface(), uv));
        let Some((net, _)) = window.and_then(|uv| p.net_over(&uv)) else {
            return Ok(None);
        };
        nets.push((f, Surface::Nurbs(Arc::clone(net)), is_fit));
    }
    if nets.is_empty() {
        return Ok(None);
    }
    let mut draft = body.edit();
    let mut own = BTreeMap::new();
    let mut fit = BTreeSet::new();
    for (f, net, is_fit) in nets {
        let was = draft.edit_face(f, |r| std::mem::replace(&mut r.surface, net));
        let Some(was) = was else { return Ok(None) };
        own.insert(f, was);
        if is_fit {
            fit.insert(f);
        }
    }
    let (read, changes) = draft.finish(cx.doc).map_err(|un| un.cause)?;
    // An edit of surfaces alone keeps every id.
    let f = &changes.faces;
    if !(f.removed.is_empty() && f.split.is_empty() && f.created.is_empty()) {
        return Ok(None);
    }
    Ok(Some(Read {
        body: read,
        own,
        fitted: fit,
        run: (run.into_iter())
            .map(|(f, p)| (f, Surface::Procedural(p)))
            .collect(),
        changes,
    }))
}

/// Whether `p` is a line or an arc turned: its net already goes on as that surface past its end (a cone; row `PF12664`,
/// [`scx_surface::extend_turned_arc`]), and nothing is to be read farther.
fn goes_on_as_itself(p: &Procedural, tol: f64) -> bool {
    let Definition::Revolution(r) = p.definition() else {
        return false;
    };
    matches!(r.generator(), Generator::Line { .. })
        || r.generator_nurbs().is_some_and(|g| {
            let over = g.domain();
            Curve::Nurbs(Arc::new(g)).as_arc(over, tol).is_some()
        })
}

/// The refusal of a move past the end of a wall, and the largest move that wall reaches, in thousandths of a millimetre;
/// `None` where none is known.
type Short = (Option<u32>, LocalError);

/// Puts `new` in `least` where its wall reaches less far. One whose largest move isn't known comes first, so that no
/// move is named that another wall can't keep.
fn keep_least(least: &mut Option<Short>, new: Short) {
    if least.as_ref().is_none_or(|(most, _)| new.0 < *most) {
        *least = Some(new);
    }
}

/// The wall of `face`, on `p`, run on to each plane of `onto` whose face it ends on, by an edge within the zone of its
/// end; `None` where it reaches them all as it is. Refused where its own curve ends before one, with the farthest move that
/// all of its ends reach.
fn run_past(
    body: &Brep,
    face: Face<'_>,
    p: &Arc<Procedural>,
    onto: &BTreeMap<FaceId, Plane>,
) -> Result<Option<Arc<Procedural>>, Short> {
    let zone = body.resolution().zone().mm();
    if goes_on_as_itself(p, zone) {
        return Ok(None);
    }
    let Some(conic) = Conic::of(p) else {
        return Ok(None);
    };
    // The edges with each moved face beside the wall, so that a wall reads its own edges alone.
    let mut beside: BTreeMap<FaceId, Vec<Edge<'_>>> = BTreeMap::new();
    for edge in face.uses().map(scx_brep::Use::edge) {
        let mut others = edge.fins().map(|x| x.face).filter(|&f| f != face.id());
        if let Some(moved) = others.find(|f| onto.contains_key(f)) {
            beside.entry(moved).or_default().push(edge);
        }
    }
    let mut on: Option<Arc<Procedural>> = None;
    let mut ends = None;
    for (moved, shared) in &beside {
        let Some(plane) = onto.get(moved) else {
            continue;
        };
        match run_on::onto(
            face,
            (on.as_ref().unwrap_or(p), conic),
            (plane, shared),
            zone,
        ) {
            RunOn::AsItIs => {}
            RunOn::To(longer) => on = Some(longer),
            RunOn::Ends(end) => {
                let most = body
                    .face(*moved)
                    .and_then(|f| moved_by(f.surface(), plane))
                    .and_then(|by| thousandths(by - end.short));
                let faces = vec![*moved, face.id()];
                let (wall, end) = (face.id(), end.at);
                let cause = GapCause::WallEnds {
                    moved: *moved,
                    wall,
                    end,
                    most,
                };
                let e = ReplaceRefusal::GapDoesNotClose { faces, cause };
                keep_least(&mut ends, (most, e.into()));
            }
        }
    }
    ends.map_or(Ok(on), Err)
}

/// How far the flat face `was` has moved to lie on `now`; `None` where it has turned.
fn moved_by(was: &Surface, now: &Plane) -> Option<f64> {
    let Surface::Plane(was) = was else {
        return None;
    };
    let (was, now) = (was.frame(), now.frame());
    let n = was.z().as_vec();
    let turned = n.cross(now.z().as_vec()).length() > 1e-12;
    (!turned).then(|| (now.origin() - was.origin()).dot(n).abs())
}

/// `mm` in thousandths of a millimetre, a thousandth to two less than it, so that a move by it stays clear of the place
/// where the wall ends; `None` where that leaves nothing.
fn thousandths(mm: f64) -> Option<u32> {
    let whole = (mm * 1000.0).floor() - 1.0;
    // (a move of kilometres is named by the largest number there is)
    (whole >= 1.0).then(|| whole.min(f64::from(u32::MAX)) as u32)
}

impl Read {
    /// [`Read::body`] itself, for an edit that works on the nets and puts none back:
    /// [`Owed::FitNetRead`] is recorded for each face on a fitted one.
    #[must_use]
    pub fn kept(self, cx: &mut Cx<'_>) -> Brep {
        // sampled: as in [`Read::back`] (Owed::FitNetRead).
        for &f in &self.fitted {
            cx.scratch.owe(Owed::FitNetRead, Some(Entity::Face(f)));
        }
        self.body
    }

    /// `done`, the edit of [`Read::body`], with the faces not `asked` put back on their own
    /// surfaces where their nets were closed forms and the face ends within them, and [`Owed::FitNetRead`] recorded where a
    /// fitted net stays. Every id of `done` stands; some surfaces change. What each such face covers is
    /// read on a budget of its own, and that work is added to its report.
    ///
    /// # Errors
    ///
    /// Why the body with the surfaces put back did not finish
    /// ([`LocalDefect::Finish`](crate::LocalDefect::Finish)); [`LocalError::Stopped`], and the budget's exhaustion, of that kind.
    pub fn back<K>(
        self,
        asked: impl Fn(FaceId) -> bool,
        done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, LocalError> {
        let mark = cx.scratch.owed_mark();
        let faces = &done.changes.faces;
        let mut draft = done.body.edit();
        let mut run = self.run;
        let read = cx.own_budget(|budget, cx| {
            for (f, own) in self.own {
                let gone = faces.split_of(f).is_some() || faces.removed.binary_search(&f).is_ok();
                if gone || asked(f) || self.fitted.contains(&f) {
                    continue;
                }
                let Some(face) = done.body.face(f) else {
                    continue;
                };
                let own = run.remove(&f).unwrap_or(own);
                if !runs_past(&own, face, budget, cx.stop)? {
                    draft.edit_face(f, |r| r.surface = own);
                }
            }
            Ok::<_, LocalError>(budget.used())
        })?;
        let (body, changes) = (draft.finish(cx.doc)).map_err(|un| LocalDefect::Finish(un.cause))?;
        // sampled: a face on a fitted net is within its bound of the definition, not on it
        // (Owed::FitNetRead; the pin's B-spline base is its net).
        for &f in &self.fitted {
            if done.body.face(f).is_some() {
                cx.scratch.owe(Owed::FitNetRead, Some(Entity::Face(f)));
            }
        }
        let changes =
            self.changes
                .then(done.changes, &done.body, |o| o)
                .then(changes, &body, |o| o);
        let mut out = Done::new(body, changes, done.report);
        out.report.work += read;
        out.settle(cx.scratch, mark);
        Ok(out)
    }
}
