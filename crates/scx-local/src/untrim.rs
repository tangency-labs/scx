// Written for solidcorex. Apache-2.0.
//! [`untrim`]: a face's holes taken away, and its outer loop put back on the natural
//! boundary of its surface (research 78 LO7; the pin's `untrim_face`, `O/untrim.rs:232`).
//!
//! **What is built.** One [`Draft`] of the input body, with no copy:
//!
//! - **Kept holes are not rebuilt.** Their loops are carried into the face record as they
//!   are: the same edges (the same ids), vertices and pcurves. The pin rebuilds them because
//!   it works on a mapped copy; here nothing is copied, so nothing is lost.
//! - **The outer loop** ([`Untrim::Outer`]) is replaced by the boundary of the surface's
//!   natural box, made by `scx_make::face`: iso-lines, exact on every kind (MK15, `MK15b`),
//!   with their exact pcurves, grafted into the draft as new edges and vertices. The box is
//!   a NURBS surface's own domain, and for an analytic surface the box of the old outer
//!   loop in uv (the union of its trims' boxes, as the pin takes it).
//! - **The whole surface** ([`Untrim::Whole`]) is the same with a larger box: where the surface
//!   closes on itself the box takes a full period, from where the old one starts, so a hole
//!   that stays lies in it as it did, and on a sphere it goes to both poles. A direction that
//!   does not close keeps the old box: the length of a cylinder, a cone, whose apex is an end
//!   on one side only, a plane.
//! - **Holes taken away** go with their edges, unless another face uses an edge, and with
//!   the vertices only those edges ended at.
//! - **The rest of the body is not touched.** Only the face's record is written.
//!
//! **A face of a solid** cannot be edited in place: its edges are the neighbours' too. It is
//! copied out as the pin does: the other faces are taken away as in [`remove_faces`]
//! (`Removed` below), and the face, now a sheet of its own, is untrimmed. [`Untrimmed`] says
//! so. The face keeps its id.
//!
//! **A sheet's face** is edited where it is. Replacing its outer loop needs that no other face
//! uses an old outer edge ([`LocalCause::SharedBoundary`]): the sheet would come apart.
//!
//! [`remove_faces`]: crate::remove_faces

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, Draft, EdgeId, EdgeUse, Face, FaceId, LoopRecord, VertexId, Voids};
use scx_make::{Bound, face};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_surface::Surface;

use crate::error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
use crate::remove::NoItems;

/// A loop of a face, by its place among the face's loops: `0` is the outer loop, so a hole's
/// is one or more. An id names a loop of the body it was read from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct LoopId(usize);

impl LoopId {
    /// The loop at `index` of its face.
    #[must_use]
    pub const fn new(index: usize) -> Self {
        Self(index)
    }

    /// The place among the face's loops.
    #[must_use]
    pub const fn index(self) -> usize {
        self.0
    }

    /// The holes of `face`: every loop after the outer one, in order. `None` for a face the
    /// body does not hold.
    #[must_use]
    pub fn holes_of(body: &Brep, face: FaceId) -> Option<Vec<Self>> {
        let n = body.face(face)?.record().loops.len();
        Some((1..n).map(Self).collect())
    }
}

/// Which holes stay.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Holes {
    /// Every hole goes.
    All,
    /// These holes stay and every other goes; none of them is the outer loop.
    Kept(Vec<LoopId>),
}

/// What to untrim.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Untrim {
    /// The outer loop goes back to the surface's natural boundary, and the holes are taken
    /// away or kept as given.
    Outer {
        /// The holes.
        holes: Holes,
    },
    /// As [`Untrim::Outer`], and on a surface that closes on itself all of it: a piece of a
    /// cylinder or cone goes all the way round over its own length, one of a sphere or a torus
    /// becomes the whole of it. A torus whose tube touches its own axis is refused.
    Whole {
        /// The holes.
        holes: Holes,
    },
    /// The holes are taken away or kept as given; the outer loop stays.
    Holes(Holes),
}

/// The face untrimmed.
#[derive(Debug, Clone)]
pub struct Untrimmed {
    /// The body (the face's record written, the rest as it was), what changed and the work.
    pub done: Done<NoItems>,
    /// The face (the input's id).
    pub face: FaceId,
    /// The input's holes that were taken away, ascending.
    pub removed: Vec<LoopId>,
    /// The input's holes that stayed, ascending. They are the result's loops `1..` in this
    /// order.
    pub kept: Vec<LoopId>,
    /// Whether the face was a solid's and was copied out as a sheet.
    pub copied_out: bool,
}

impl Outcome for Untrimmed {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// `face` of `body` untrimmed as `what` says, built in `body.edit()`.
///
/// # Errors
///
/// - [`LocalRefusal::OtherDocument`]; [`LocalRefusal::NoFace`]; [`LocalRefusal::NoOuterLoop`]
///   for a face whose loops are not an outer boundary with holes;
///   [`LocalRefusal::NotAHole`] for a kept loop that is the outer loop or not a loop of the
///   face; [`LocalRefusal::NothingToUntrim`] for [`Untrim::Holes`] that takes no hole away.
/// - [`LocalCause::WholeThroughPole`] for all of a torus whose tube touches its axis;
/// - [`LocalCause::Boundary`] when the natural boundary is not made, [`LocalCause::NoUvBox`]
///   when the face has no uv extent, and [`LocalCause::SharedBoundary`] as above.
/// - A [`LocalDefect`] when the result does not finish, or an id table is full.
pub fn untrim(
    body: &Brep,
    face: FaceId,
    what: Untrim,
    cx: &mut Cx<'_>,
) -> Result<Untrimmed, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalError::Refused(LocalRefusal::OtherDocument));
    }
    let view = body
        .face(face)
        .ok_or(LocalError::Refused(LocalRefusal::NoFace(face)))?;
    let rec = view.record();
    if rec.is_bounded_region() != Some(true) {
        return Err(LocalError::Refused(LocalRefusal::NoOuterLoop(face)));
    }
    let (outer, all_of_it, holes) = match what {
        Untrim::Outer { holes } => (true, false, holes),
        Untrim::Whole { holes } => (true, true, holes),
        Untrim::Holes(holes) => (false, false, holes),
    };
    let n = rec.loops.len();
    let mut stay = BTreeSet::new();
    if let Holes::Kept(ids) = &holes {
        for &hole in ids {
            if hole.0 == 0 || hole.0 >= n {
                return Err(LocalError::Refused(LocalRefusal::NotAHole { face, hole }));
            }
            stay.insert(hole.0);
        }
    }
    let kept: Vec<LoopId> = stay.iter().map(|&i| LoopId(i)).collect();
    let removed: Vec<LoopId> = (1..n).filter(|i| !stay.contains(i)).map(LoopId).collect();
    if !outer && removed.is_empty() {
        return Err(LocalError::Refused(LocalRefusal::NothingToUntrim(face)));
    }

    // The outer boundary to put back, made before the draft is written.
    let natural = if outer {
        let natural = match view.surface() {
            Surface::Nurbs(s) => s.domain(),
            _ => view
                .uv_extent()
                .ok_or(LocalError::Unsupported(LocalCause::NoUvBox(face)))?,
        };
        let natural = if all_of_it {
            if matches!(view.surface(), Surface::Torus(t) if t.pole().is_some()) {
                return Err(LocalError::Unsupported(LocalCause::WholeThroughPole(face)));
            }
            closed_out(view.surface(), natural)
                .ok_or(LocalError::Unsupported(LocalCause::NoUvBox(face)))?
        } else {
            natural
        };
        Some(face_on(view.surface(), natural, cx)?)
    } else {
        None
    };

    let copied_out = rec.sides[0] != rec.sides[1];
    if outer && !copied_out {
        let shared = rec
            .loops
            .first()
            .into_iter()
            .flat_map(|l| &l.uses)
            .find(|u| {
                body.edge(u.edge)
                    .is_some_and(|e| e.fins().any(|fin| fin.face != face))
            });
        if let Some(u) = shared {
            return Err(LocalError::Unsupported(LocalCause::SharedBoundary {
                face,
                edge: u.edge,
            }));
        }
    }

    let mut draft = body.edit();
    if copied_out {
        let others: BTreeSet<FaceId> = body.faces().map(Face::id).filter(|&f| f != face).collect();
        draft.remove_faces(&others, &BTreeSet::new(), &BTreeSet::new(), Voids::Joined)?;
    }
    let mut loops: Vec<LoopRecord> = Vec::with_capacity(1 + stay.len());
    let mut dropped: BTreeSet<EdgeId> = BTreeSet::new();
    match &natural {
        Some(made) => {
            loops.push(graft(&mut draft, made)?);
            dropped.extend(
                rec.loops
                    .first()
                    .into_iter()
                    .flat_map(|l| &l.uses)
                    .map(|u| u.edge),
            );
        }
        None => loops.extend(rec.loops.first().cloned()),
    }
    for (i, l) in rec.loops.iter().enumerate().skip(1) {
        if stay.contains(&i) {
            loops.push(l.clone());
        } else {
            dropped.extend(l.uses.iter().map(|u| u.edge));
        }
    }
    draft
        .edit_face(face, |r| r.loops = loops)
        .ok_or_else(|| scx_brep::Absent {
            entity: face.into(),
        })?;
    // What no face uses now goes, and the vertices only those edges ended at.
    let mut ends: BTreeSet<VertexId> = BTreeSet::new();
    for &e in &dropped {
        if let Some(edge) = draft.edge(e)
            && edge.is_wire()
        {
            ends.extend(edge.ends());
            draft.remove_edge(e);
        }
    }
    for v in ends {
        if draft.vertex(v).is_some_and(|v| v.edges().next().is_none()) {
            draft.remove_vertex(v);
        }
    }
    let (result, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(Untrimmed {
        done: Done::new(result, changes, Report::empty(0)),
        face,
        removed,
        kept,
        copied_out,
    })
}

/// The box `span` of a face on `surface`, taken over a full period where the surface closes on itself and
/// to both poles of a sphere.
fn closed_out(surface: &Surface, span: Extent2d) -> Option<Extent2d> {
    let domain = surface.domain();
    let to = |d: ParamDomain, from: f64, to: f64| match (d, surface) {
        (ParamDomain::Periodic { period, .. }, _) => [from, from + period],
        (ParamDomain::Bounded(all), Surface::Sphere(_)) => [all.min(), all.max()],
        _ => [from, to],
    };
    let (lo, hi) = (span.min(), span.max());
    let ([u0, u1], [v0, v1]) = (to(domain.u, lo.x, hi.x), to(domain.v, lo.y, hi.y));
    Extent2d::from_bounds(u0, v0, u1, v1)
}

/// The sheet of one face on `surface` over `natural`, from `scx_make::face`.
fn face_on(
    surface: &Surface,
    natural: Extent2d,
    cx: &mut Cx<'_>,
) -> Result<(Brep, FaceId), LocalError> {
    match face(surface, &Bound::Box(natural), cx) {
        Ok(made) => Ok((made.body, made.faces)),
        Err(e) => match e.kind() {
            ErrorKind::Refused | ErrorKind::Unsupported => {
                Err(LocalError::Unsupported(LocalCause::Boundary(e)))
            }
            _ => Err(LocalError::Defect(LocalDefect::Make(e))),
        },
    }
}

/// The outer loop of the made face, its vertices and edges added to `draft` as new ones.
fn graft(draft: &mut Draft, (made, face): &(Brep, FaceId)) -> Result<LoopRecord, LocalError> {
    let defect = || LocalError::Defect(LocalDefect::Boundary);
    let rec = made.face(*face).ok_or_else(defect)?.record();
    let [outer] = rec.loops.as_slice() else {
        return Err(defect());
    };
    let mut vertices: BTreeMap<VertexId, VertexId> = BTreeMap::new();
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut uses = Vec::with_capacity(outer.uses.len());
    for u in &outer.uses {
        let new = if let Some(&e) = edges.get(&u.edge) {
            e
        } else {
            let edge = made.edge(u.edge).ok_or_else(defect)?;
            let mut geom = edge.geometry().clone();
            for end in &mut geom.ends {
                *end = if let Some(&v) = vertices.get(end) {
                    v
                } else {
                    let record = made.vertex(*end).ok_or_else(defect)?.record().clone();
                    let v = draft.add_vertex(record)?;
                    vertices.insert(*end, v);
                    v
                };
            }
            let e = draft.add_edge(geom)?;
            edges.insert(u.edge, e);
            e
        };
        let mut used = EdgeUse::new(new, u.sense, u.geom.clone());
        used.bound.clone_from(&u.bound);
        uses.push(used);
    }
    Ok(LoopRecord::new(uses))
}
