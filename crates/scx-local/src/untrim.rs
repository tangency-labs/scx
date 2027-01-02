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
//!   closes on itself the box takes a full period, and on a sphere it goes to both poles. The
//!   seam is where the old box starts. A face that winds round further than once can have a
//!   hole there; the seam is then in the widest stretch clear of the holes that stay
//!   ([`LocalCause::NoUvBox`] where there is none). A direction that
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
use scx_brep::{
    Brep, Changes, Draft, EdgeId, EdgeUse, Face, FaceId, LoopRecord, UseGeom, VertexId, Voids,
};
use scx_curve::CurveError;
use scx_make::{Bound, face};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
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
    ///
    /// The holes are the face's inner loops ([`LoopId::holes_of`]). A hole that the face's own seam or
    /// a pole lies on is part of its outer loop, so it goes with that, as with [`Untrim::Outer`].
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
///   when the face has no uv extent or no seam is clear of the holes that stay, and [`LocalCause::SharedBoundary`] as above.
/// - A [`LocalDefect`] when the result does not finish, or an id table is full.
pub fn untrim(
    body: &Brep,
    face: FaceId,
    what: Untrim,
    cx: &mut Cx<'_>,
) -> Result<Untrimmed, LocalError> {
    cx.own_budget(|budget, cx| untrim_on(body, face, what, budget, cx))
}

/// [`untrim`] on `budget`.
fn untrim_on(
    body: &Brep,
    face: FaceId,
    what: Untrim,
    budget: &mut Budget,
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
            let holes = rec.loops.iter().enumerate();
            let holes = holes.filter(|(i, _)| stay.contains(i)).map(|(_, l)| l);
            closed_out(view.surface(), natural, holes, budget, cx)?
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
        done: Done::new(result, changes, Report::empty(budget.used())),
        face,
        removed,
        kept,
        copied_out,
    })
}

/// The box `span` of a face on `surface`, taken over a full period where the surface closes on itself and
/// to both poles of a sphere. The `holes` stay in the face, and the new seam runs clear of them. `None`
/// where no seam does.
fn closed_out<'a>(
    surface: &Surface,
    span: Extent2d,
    holes: impl Iterator<Item = &'a LoopRecord>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Extent2d>, CurveError> {
    let domain = surface.domain();
    let (lo, hi) = (span.min(), span.max());
    // A hole lies inside the outline, so the seam can meet one only where the outline winds round further
    // than once: at the place the old box starts, a turn on.
    let winds = |d: ParamDomain, from: f64, to: f64| d.period().is_some_and(|p| to - from > p);
    let boxes = if winds(domain.u, lo.x, hi.x) || winds(domain.v, lo.y, hi.y) {
        hole_boxes(surface, holes, budget, cx.stop)?
    } else {
        Some(Vec::new())
    };
    let Some(boxes) = boxes else {
        return Ok(None);
    };
    let tol = cx.doc.resolution().zone().mm();
    let mut side = |d: ParamDomain, axis: ParamAxis, from: f64, to: f64| match d {
        ParamDomain::Periodic { period, .. } => {
            let start = seam_start(surface, axis, [from, period], &boxes, tol, budget, cx.stop)?;
            Ok::<_, CurveError>(start.map(|at| [at, at + period]))
        }
        ParamDomain::Bounded(all) if matches!(surface, Surface::Sphere(_)) => {
            Ok(Some([all.min(), all.max()]))
        }
        _ => Ok(Some([from, to])),
    };
    let u = side(domain.u, ParamAxis::U, lo.x, hi.x)?;
    let v = side(domain.v, ParamAxis::V, lo.y, hi.y)?;
    Ok(u.zip(v)
        .and_then(|([u0, u1], [v0, v1])| Extent2d::from_bounds(u0, v0, u1, v1)))
}

/// The uv box of each of the `holes`: a unit for each use, and for each cell of a search along its pcurve.
/// `None` where a pcurve has no box.
fn hole_boxes<'a>(
    surface: &Surface,
    holes: impl Iterator<Item = &'a LoopRecord>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Extent2d>>, CurveError> {
    let domain = surface.domain();
    let turn = |d: ParamDomain| d.period().unwrap_or(1.0);
    let tol = 1e-12 * turn(domain.u).min(turn(domain.v));
    let mut out = Vec::new();
    for hole in holes {
        let mut all: Option<Extent2d> = None;
        for used in &hole.uses {
            stop.check()?;
            budget.charge(1)?;
            let part = match &used.geom {
                UseGeom::Pcurve { curve, interval } => {
                    curve.extent_over_within(interval.min(), interval.max(), tol, budget, stop)?
                }
                UseGeom::Point(p) => Extent2d::from_bounds(p.x, p.y, p.x, p.y),
            };
            let Some(part) = part else {
                return Ok(None);
            };
            all = Some(all.map_or(part, |a| a.union(part)));
        }
        out.extend(all);
    }
    Ok(Some(out))
}

/// Where the new seam of a face starts on `axis`, which repeats every `period`: at `from`, the start of
/// the old box, where that is clear of each of the `holes` by the resolution, and else in the middle of
/// the widest stretch no hole reaches. `None` where the holes leave none. Two units for each hole.
fn seam_start(
    surface: &Surface,
    axis: ParamAxis,
    [from, period]: [f64; 2],
    holes: &[Extent2d],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    // each hole's stretch from `from` on, the resolution added at both ends
    let mut taken = Vec::with_capacity(holes.len());
    for hole in holes {
        stop.check()?;
        budget.charge(2)?;
        let (lo, hi) = (hole.min(), hole.max());
        let ([a, b], across) = match axis {
            ParamAxis::U => ([lo.x, hi.x], [lo.y, 0.5 * (lo.y + hi.y), hi.y]),
            ParamAxis::V => ([lo.y, hi.y], [lo.x, 0.5 * (lo.x + hi.x), hi.x]),
        };
        // half a turn on is a diameter away: `tol` in the parameter at a third of the turn's mean speed
        let wide = across.map(|c| {
            let at = |t: f64| {
                surface.point(match axis {
                    ParamAxis::U => Point2::new(t, c),
                    ParamAxis::V => Point2::new(c, t),
                })
            };
            (at(a) - at(a + 0.5 * period)).length()
        });
        let pad = tol * period / wide.into_iter().fold(f64::INFINITY, f64::min);
        let long = b - a + 2.0 * pad;
        // a pole on the hole gives no finite pad
        if !long.is_finite() || long >= period {
            return Ok(None);
        }
        let start = (a - pad - from).rem_euclid(period);
        taken.push([start, start + long]);
    }
    // the seam at `from` is at 0 and, a turn on, at `period`
    if taken
        .iter()
        .all(|&[start, end]| start > 0.0 && end < period)
    {
        return Ok(Some(from));
    }
    taken.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    let Some(&[first, _]) = taken.first() else {
        return Ok(Some(from));
    };
    // the furthest stretch may run on past the first, a turn on
    let furthest = taken.iter().map(|t| t[1]).fold(first, f64::max);
    let mut reached = first.max(furthest - period);
    let mut widest: Option<[f64; 2]> = None;
    for start in taken
        .iter()
        .map(|t| t[0])
        .skip(1)
        .chain([first + period])
        .zip(&taken)
    {
        let (next, &[_, end]) = start;
        reached = reached.max(end);
        if next > reached && widest.is_none_or(|[a, b]| next - reached > b - a) {
            widest = Some([reached, next]);
        }
    }
    Ok(widest.map(|[a, b]| from + 0.5 * (a + b)))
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

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::frame::{Frame, Sense};
    use scx_num::math::TWO_PI;
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    /// On a cylinder of radius 10, `u` in mm round it: the seam stays at 0 where no hole is over it, and
    /// else goes to the middle of the widest free stretch, in whichever order and on whichever turn the
    /// holes are written. Holes all the way round leave none.
    #[test]
    fn the_seam_is_clear_of_the_holes_that_stay() {
        let round = Cylinder::new(Frame::WORLD, Length::from_mm(10.0), Sense::Forward);
        let surface = Surface::Cylinder(round.unwrap());
        let turn = 10.0 * TWO_PI;
        let start = |holes: &[[f64; 2]], limit: u64| {
            let holes: Vec<Extent2d> = holes
                .iter()
                .map(|&[a, b]| Extent2d::from_bounds(a, 4.0, b, 6.0).unwrap())
                .collect();
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let over = [0.0, turn];
            seam_start(
                &surface,
                ParamAxis::U,
                over,
                &holes,
                1e-5,
                &mut budget,
                &stop,
            )
        };
        let at = |holes: &[[f64; 2]]| start(holes, u64::MAX).unwrap();
        let near = |got: Option<f64>, want: f64| {
            let off = (got.unwrap() - want).rem_euclid(turn);
            assert!(off.min(turn - off) < 1e-9, "{got:?} for {want}");
        };
        assert_eq!(at(&[]), Some(0.0));
        assert_eq!(at(&[[1.0, 5.0], [20.0, turn - 1.0]]), Some(0.0));
        for on in [-turn, 0.0, turn] {
            near(at(&[[on - 2.0, on + 4.0]]), 1.0 + 0.5 * turn);
            // free from 4 to 10 and from 20 to turn - 2
            let two = [[on - 2.0, on + 4.0], [10.0, 20.0]];
            near(at(&two), 9.0 + 0.5 * turn);
            near(at(&[two[1], two[0]]), 9.0 + 0.5 * turn);
        }
        // the second runs on over the start of the first
        near(at(&[[3.0, 6.0], [30.0, turn + 20.0]]), 25.0);
        assert_eq!(at(&[[-2.0, 40.0], [39.0, turn - 1.0]]), None);
        assert_eq!(at(&[[0.0, turn]]), None);
        // two units a hole
        assert!(start(&[[-2.0, 4.0], [10.0, 20.0]], 4).is_ok());
        let short = start(&[[-2.0, 4.0], [10.0, 20.0]], 3);
        assert!(matches!(short, Err(CurveError::Exhausted(_))));
    }
}
