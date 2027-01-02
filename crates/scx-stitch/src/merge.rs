// Written for solidcorex. Apache-2.0.
//! [`merge_faces`]: faces proved to lie on one surface become one face (74 §4.3 step 7,
//! ST5).
//!
//! `scx-brep`'s [`Draft::merge_faces`] and [`Draft::join_edges`] merge faces and join edges
//! whose surfaces and curves are *equal* (`==`: the same kind, frame and numbers), which
//! the faces of one cut face are. Faces that come from different places (two boxes laid
//! side by side, a body split by sheets) lie on the same plane with different frames and
//! are not `==`. This module proves them one surface *within the resolution*, makes them
//! `==`, and hands them to the draft's merge:
//!
//! 1. **Candidates.** Each edge of exactly two fins whose faces are both asked for, are two
//!    different faces, lie on the same shells and are used in opposite senses, and whose
//!    surfaces are not `==`: one test of the pair, near-linear in the edges. A pair whose
//!    surfaces are `==` needs no proof.
//! 2. **Proof (planes).** Face `a` lies on face `b`'s plane when their normals agree in
//!    sense and `|f(q)| + sin(angle) * R` is at most `Resolution::approx` (half the
//!    zone): `q` the face's box centre moved onto its own plane, `f` its signed distance
//!    from `b`'s plane, `R` the box's half diagonal. That bounds the distance of every
//!    point of `a`'s box from `b`'s plane.
//!
//!    **Proof (other kinds, row `PT65b`).** A pair that is not two planes is proved by the
//!    pin's drop grid ([`Surface::covers`], `cover_coincident_surface_inner`) each way: the
//!    middle, the corners and a 6 x 6 grid of the face's uv box dropped onto the other's
//!    surface, every foot within `Resolution::approx`, inside the surface's domain, and the
//!    normals agreeing in sense at the middle; the surface is grown past its domain where its
//!    kind allows and the drops need it ([`Surface::covers_grown`], the pin's domain growth),
//!    a continuation that folds refused ([`NotOneSurface::Folds`]). It is [`Basis::Sampled`], owed
//!    [`Owed::SurfaceCover`](scx_num::cert::Owed::SurfaceCover): the samples are proved, the
//!    surface between them is not. A pair whose middle already misses (a crease) is not
//!    reported, as for planes. A face whose drops land past the other's reach is left
//!    ([`NotOneSurface::Outside`]). A plane and another kind, and another analytic surface and a
//!    general one (a net or a procedural surface), are compared only where geometry promotion is
//!    on ([`Settings::promotes`](scx_brep::op::Settings::promotes)); so with it off no group of
//!    step 3 holds both.
//! 3. **Groups.** Pairs that pass, and those that need no proof, are joined in a union-find.
//!    From the face whose surface the group takes on, each member beside one that has it is
//!    proved against that surface alone, so a chain of small differences never adds up. A
//!    member that passes gets that surface and
//!    its pcurves written afresh (all or nothing; a face the writer refuses keeps its
//!    surface and is left). A group with a plane takes its least plane by geometry; a group
//!    with no plane takes its first analytic surface, else its first face's, by face id.
//!    A member is proved against it as a pair is (step 2): a plane against a plane by the
//!    bound, any other by the drop grid. One proved by the grid has its pcurves projected
//!    ([`Draft::write_pcurves_projecting`], each gap certified) and is reported
//!    [`MergeReport::covered`]. Before a face goes onto a plane its distance from it is also
//!    enclosed over its whole uv box, not only at the samples; where that does not settle it
//!    within `approx`, the face is left. On a plane there is no seam and no pole, so a face
//!    with either is left ([`NotOneSurface::SeamOrPole`]). Where the group has no plane, its
//!    surface is first grown over the feet of every member
//!    proved ([`Surface::grown_over`], the pin's `adjust_step_uv_domain` to the union), and
//!    the faces on it as it was take the grown one with their pcurves as they are; where the
//!    growth over them all folds, the members that needed it are left
//!    ([`NotOneSurface::Folds`]). The members left, and those behind them, are grouped again
//!    among themselves, over the same pairs, until none is left; a pair of which one has the
//!    group's surface and the other not is reported.
//! 4. **Merge.** The draft merges every pair of `==` faces whose edges are not protected;
//!    an edge with a fin on a face that was not asked for is protected, so such a face is
//!    never touched.
//! 5. **Edges.** Two lines meeting at a vertex nothing else ends at, bound by the same
//!    faces, which run the same way and whose far end of the second lies within
//!    `Resolution::approx` of the first's line, are made one curve (the second takes the
//!    first's line over the interval that runs on, its faces' pcurves written afresh) and
//!    joined by the draft. Other curves are joined only when `==`.
//!
//! The solid is unchanged to within the resolution: a face moves by at most `approx` onto
//! its group's surface (zero for planes that are the same to the bit), and an edge by at
//! most `approx` onto its neighbour's line. Nothing is merged that is not proved.

use std::borrow::Cow;
use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_base::union_find::Sets;
use scx_bodyq::BodyqError;
use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeId, EdgeJoin, EdgeShape, Entity, FaceId, FaceMerge,
    FaceRecord, PcurveWriteError, Refusal, VertexId, Why,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Growth, NotNear, Plane, Surface, plane_bound};

use crate::error::{StitchDefect, StitchError, StitchRefusal};
use crate::report::NoItems;
use crate::stitch::same_document;

/// Work charged per edge and per surface or curve test.
const UNIT: u64 = 1;

/// How many parts of a face are read at most to tell whether it lies on a plane ([`on_plane`]).
const PARTS: usize = 1024;

/// A merge's result: the body, and what was merged and what was left.
#[derive(Debug, Clone)]
pub struct Merged {
    /// The body and its [`Changes`](scx_brep::Changes): each absorbed face and edge is a
    /// merge of the lineage, onto its survivor.
    pub done: Done<NoItems>,
    /// What was merged and left.
    pub report: MergeReport,
}

impl Outcome for Merged {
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

/// What a [`merge_faces`] did.
#[derive(Debug, Clone, Default, PartialEq)]
#[non_exhaustive]
pub struct MergeReport {
    /// The face merges, in the order made: the absorbed face, the survivor (the lowest face
    /// of the group) and the edges removed.
    pub faces: Vec<FaceMerge>,
    /// The edge joins, in the order made.
    pub edges: Vec<EdgeJoin>,
    /// The candidates left as they are, with why.
    pub left: Vec<MergeLeft>,
    /// The faces moved onto a group's surface by the drop grid, in the order made: all but a
    /// plane moved onto a plane.
    pub covered: Vec<Covered>,
}

/// A face [`merge_faces`] moved onto another face's surface, the two not both planes.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Covered {
    /// The face moved.
    pub face: FaceId,
    /// The face whose surface it took.
    pub onto: FaceId,
    /// On a plane, a distance no point of the face is farther from it than, enclosed over the
    /// whole face. On another surface, the largest found between the face's samples and it.
    pub max: Length,
    /// [`Basis::Sampled`], owed [`Owed::SurfaceCover`](scx_num::cert::Owed::SurfaceCover): on a
    /// plane for the side the face turns to it between the samples, not for the distance.
    pub basis: Basis,
}

/// A candidate [`merge_faces`] left as it is.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MergeLeft {
    /// The two faces across `edge` are not proved on one surface, or they are, but one of
    /// them not on that of the group the other went with.
    Surfaces {
        /// An edge between them in the body that was given.
        edge: EdgeId,
        /// Why not.
        why: NotOneSurface,
    },
    /// The draft left them: two faces on one surface that `Draft::merge_faces` would not
    /// merge, or two edges `Draft::join_edges_at` would not join.
    Kept {
        /// The edge between the faces, or the vertex between the edges.
        at: Entity,
        /// Why.
        why: Why,
    },
    /// Two lines at `vertex` that lie on one line but that could not be made one curve.
    Lines {
        /// The vertex between them.
        vertex: VertexId,
        /// Why.
        why: NotOneLine,
    },
}

/// Why two faces are not proved to lie on one surface.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NotOneSurface {
    /// Two planes that meet at a crease, or two surfaces whose middles already lie apart:
    /// no near miss, not reported.
    Kind,
    /// Two planes whose normals point against each other: they would merge only by turning
    /// one face over.
    Opposite,
    /// Two planes that differ by more than `approx` somewhere on the face; the least
    /// bound proved on the farther one.
    Apart(Length),
    /// A face reaches infinity or cannot be boxed, so its extent is not known.
    NoBox,
    /// The face's pcurves could not be written on the other's surface.
    Pcurves(PcurveWriteError),
    /// A drop from the face lands outside the other surface's domain grown to its reach.
    Outside,
    /// The other surface grown over the domain the face needs folds past its own domain, or
    /// that is not proved (the pin's fold rule).
    Folds,
    /// The nearest-point search of a drop failed inside, or the face's distance from the plane
    /// of its group could not be enclosed well enough to tell.
    Undecided,
    /// The group's surface is a plane, and the face has this edge, which no face on a plane
    /// has: a seam, a slit there, or one collapsed at a pole.
    SeamOrPole(EdgeId),
}

/// Why two lines that meet are not made one curve.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NotOneLine {
    /// They run against each other, or both away from the vertex: joining them would turn
    /// an edge over.
    Direction,
    /// The second's far end lies more than `approx` from the first's line.
    Apart(Length),
    /// A face of the second edge has no exact pcurve on the first's curve.
    Pcurves(PcurveWriteError),
}

fn defect() -> StitchError {
    StitchError::Defect(StitchDefect::Draft)
}

/// The faces `faces` of `body` merged where they are proved to lie on one surface, as the
/// [module](self) says; the other faces are not touched.
///
/// Pass the faces a merge may take in: a face left out is never merged, and keeps every
/// edge it has, so naming all but one face of a split keeps that split. Faces on a shared
/// surface across an edge of three or more fins (a partition between two solids) are not
/// merged: they are bound by different shells.
///
/// # Errors
///
/// [`StitchRefusal::OtherDocument`] for a body finished under another resolution than
/// `cx.doc`'s; [`StitchRefusal::NoSuchFace`] for a face the body does not hold;
/// [`StitchError::Exhausted`] and [`StitchError::Cancelled`] from `cx`; and
/// [`StitchError::Defect`] for the method's own failure (the merged draft did not finish).
///
/// What a merge that fails had spent is noted in the scratch
/// ([`Scratch::unreported`](scx_brep::op::Scratch::unreported)).
pub fn merge_faces(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Merged, StitchError> {
    cx.own_budget(|budget, cx| merged_on(body, faces, budget, cx))
}

/// [`merge_faces`] on `budget`.
fn merged_on(
    body: &Brep,
    faces: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Merged, StitchError> {
    same_document(&[body], cx)?;
    let mut set: BTreeSet<FaceId> = BTreeSet::new();
    for &f in faces {
        body.face(f)
            .ok_or(StitchError::Refused(StitchRefusal::NoSuchFace { face: f }))?;
        set.insert(f);
    }
    let doc = *cx.doc;
    let approx = doc.resolution().approx().mm();
    let mut report = MergeReport::default();
    let mut draft = body.edit();
    // An edge with a fin on a face that was not asked for is protected.
    let mut protected: BTreeSet<EdgeId> = BTreeSet::new();
    for e in body.edges() {
        budget.charge(UNIT)?;
        if e.fins().any(|f| !set.contains(&f.face)) {
            protected.insert(e.id());
        }
    }
    // 1. Candidates.
    let mut pairs: BTreeMap<(FaceId, FaceId), EdgeId> = BTreeMap::new();
    let mut equal: BTreeMap<(FaceId, FaceId), EdgeId> = BTreeMap::new();
    for e in body.edges() {
        budget.charge(UNIT)?;
        if !matches!(e.shape(), EdgeShape::Curve { .. }) || protected.contains(&e.id()) {
            continue;
        }
        let [f0, f1] = match e.fins().collect::<Vec<_>>().as_slice() {
            [a, b] => [*a, *b],
            _ => continue,
        };
        if f0.face == f1.face || f0.sense == f1.sense {
            continue;
        }
        let (a, b) = (f0.face.min(f1.face), f0.face.max(f1.face));
        let (Some(fa), Some(fb)) = (body.face(a), body.face(b)) else {
            continue;
        };
        if fa.record().sides != fb.record().sides {
            continue;
        }
        let id = e.id();
        if fa.surface() == fb.surface() {
            equal.entry((a, b)).or_insert(id);
        } else {
            pairs.entry((a, b)).or_insert(id);
        }
    }
    // 2. Proof, pair by pair, then 3. groups by union-find on the proved pairs.
    let mut boxes: BTreeMap<FaceId, Option<Extent3d>> = BTreeMap::new();
    // The pairs on one surface; one on equal surfaces needs no proof. Without those a face on
    // the very surface of one that is moved would stay, and the two come apart.
    let mut joined: Vec<([FaceId; 2], EdgeId)> = Vec::new();
    for (&(a, b), &edge) in &pairs {
        budget.charge(UNIT)?;
        cx.stop.check()?;
        let by_grid = match [a, b].map(|f| class(body, f)) {
            [Some(Class::Plane), Some(Class::Plane)] => false,
            [of_a, of_b] => of_a == of_b || cx.promotes(),
        };
        let proved = match plane_pair(body, a, b, approx, &mut boxes) {
            Err(NotOneSurface::Kind) if by_grid => {
                cover_pair(body, a, b, approx, budget, cx.stop)?.map(|_| ())
            }
            r => r,
        };
        match proved {
            Ok(()) => joined.push(([a, b], edge)),
            Err(NotOneSurface::Kind) => {}
            Err(why) => report.left.push(MergeLeft::Surfaces { edge, why }),
        }
    }
    joined.extend(equal.iter().map(|(&(a, b), &edge)| ([a, b], edge)));
    // Each round settles at least the face whose surface a group takes, and goes on with the
    // members it left.
    while !joined.is_empty() {
        cx.stop.check()?;
        budget.charge(UNIT * joined.len() as u64)?;
        let mut sets: Sets<FaceId> = Sets::default();
        let mut round = Round::default();
        for &([a, b], _) in &joined {
            sets.join(a, b);
            round.near.entry(a).or_default().push(b);
            round.near.entry(b).or_default().push(a);
        }
        for members in sets.groups() {
            settle(
                &mut draft,
                body,
                &members,
                &mut round,
                approx,
                doc,
                &mut boxes,
                budget,
                cx.stop,
                &mut report,
            )?;
        }
        joined.retain(|&([a, b], edge)| {
            let out = match [a, b].map(|f| round.settled.contains(&f)) {
                [true, true] => return false,
                [false, false] => return true,
                [false, true] => a,
                [true, false] => b,
            };
            let why = round.left.get(&out).copied();
            report.left.push(MergeLeft::Surfaces {
                edge,
                why: why.unwrap_or(NotOneSurface::Undecided),
            });
            false
        });
    }
    // 4. The draft's face merge, on every pair now `==` that no protected edge holds.
    let healed = draft.merge_faces(&protected, &doc).map_err(|_| defect())?;
    report.faces = healed.faces;
    for l in healed.left {
        if !matches!(l.at, Entity::Edge(e) if protected.contains(&e)) {
            report.left.push(MergeLeft::Kept {
                at: l.at,
                why: l.why,
            });
        }
    }
    // 5. Edges: runs of lines made one, then equal curves joined.
    protected.retain(|&e| draft.edge(e).is_some());
    join_edges(
        &mut draft,
        &protected,
        approx,
        doc,
        budget,
        cx.stop,
        &mut report,
    )?;
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?;
    Ok(Merged {
        done: Done::new(body, changes, Report::empty(budget.used())),
        report,
    })
}

/// The edges of `body` joined where they meet at a vertex nothing else ends at: step 5 of
/// [`merge_faces`] alone, on every edge, with no face merged. For a body built from pieces
/// (a union of prisms) that leaves a side edge split in two, where the count of edges should
/// not depend on where the pieces met.
///
/// # Errors
///
/// As [`merge_faces`].
pub fn join_lines(body: &Brep, cx: &mut Cx<'_>) -> Result<Merged, StitchError> {
    same_document(&[body], cx)?;
    let mut budget = cx.budget();
    let doc = *cx.doc;
    let approx = doc.resolution().approx().mm();
    let mut report = MergeReport::default();
    let mut draft = body.edit();
    join_edges(
        &mut draft,
        &BTreeSet::new(),
        approx,
        doc,
        &mut budget,
        cx.stop,
        &mut report,
    )?;
    let (body, changes) = draft
        .finish(cx.doc)
        .map_err(|u| StitchError::Defect(StitchDefect::Finish(Box::new(u.cause))))?;
    Ok(Merged {
        done: Done::new(body, changes, Report::empty(budget.used())),
        report,
    })
}

/// The face's box, once.
fn face_box(
    body: &Brep,
    f: FaceId,
    boxes: &mut BTreeMap<FaceId, Option<Extent3d>>,
) -> Option<Extent3d> {
    *boxes
        .entry(f)
        .or_insert_with(|| body.face(f).and_then(scx_brep::Face::bounding_box))
}

/// Whether faces `a` and `b` lie on one plane, each against the other's.
fn plane_pair(
    body: &Brep,
    a: FaceId,
    b: FaceId,
    approx: f64,
    boxes: &mut BTreeMap<FaceId, Option<Extent3d>>,
) -> Result<(), NotOneSurface> {
    let sb = body
        .face(b)
        .map(|f| f.surface().clone())
        .ok_or(NotOneSurface::NoBox)?;
    plane_against(body, a, &sb, approx, boxes)?;
    let sa = body
        .face(a)
        .map(|f| f.surface().clone())
        .ok_or(NotOneSurface::NoBox)?;
    plane_against(body, b, &sa, approx, boxes)
}

/// Whether face `f`, over its box, lies within `approx` of `onto`, a plane with its normal
/// the same way.
fn plane_against(
    body: &Brep,
    f: FaceId,
    onto: &Surface,
    approx: f64,
    boxes: &mut BTreeMap<FaceId, Option<Extent3d>>,
) -> Result<(), NotOneSurface> {
    let own = body.face(f).map(|x| x.surface().clone());
    let (Some(Surface::Plane(a)), Surface::Plane(b)) = (own, onto) else {
        return Err(NotOneSurface::Kind);
    };
    let bx = face_box(body, f, boxes).ok_or(NotOneSurface::NoBox)?;
    // A crease between faces that are not near parallel is no near miss: not reported.
    let dev = plane_bound(&a, b, &bx).map_err(|e| match e {
        NotNear::Opposite => NotOneSurface::Opposite,
        _ => NotOneSurface::Kind,
    })?;
    if dev <= approx {
        Ok(())
    } else {
        Err(NotOneSurface::Apart(Length::from_mm(dev)))
    }
}

/// What a face is stored on. Reading it as of another class is geometry promotion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Class {
    Plane,
    /// A cylinder, cone, sphere or torus.
    Analytic,
    /// A net or a procedural surface.
    General,
}

fn class(body: &Brep, f: FaceId) -> Option<Class> {
    body.face(f).map(|f| match f.surface() {
        Surface::Plane(_) => Class::Plane,
        Surface::Nurbs(_) | Surface::Procedural(_) => Class::General,
        _ => Class::Analytic,
    })
}

/// Whether faces `a` and `b` lie on one surface by the drop grid, each against the other's
/// (step 2, other kinds): the larger distance found.
fn cover_pair(
    body: &Brep,
    a: FaceId,
    b: FaceId,
    approx: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<f64, NotOneSurface>, StitchError> {
    let sb = body
        .face(b)
        .map(|f| f.surface().clone())
        .ok_or(NotOneSurface::NoBox);
    let sa = body
        .face(a)
        .map(|f| f.surface().clone())
        .ok_or(NotOneSurface::NoBox);
    let (sa, sb) = match (sa, sb) {
        (Ok(sa), Ok(sb)) => (sa, sb),
        (Err(e), _) | (_, Err(e)) => return Ok(Err(e)),
    };
    let ab = match cover_against(body, a, &sb, approx, budget, stop)? {
        Ok((d, _)) => d,
        Err(e) => return Ok(Err(e)),
    };
    Ok(cover_against(body, b, &sa, approx, budget, stop)?.map(|(d, _)| d.max(ab)))
}

/// Whether face `f`'s uv box lies on `onto` within `approx` by the drop grid, `onto` grown
/// past its domain where its kind allows ([`scx_bodyq::face_covers_grown`]): the largest
/// distance found and the box of the feet on `onto`.
fn cover_against(
    body: &Brep,
    f: FaceId,
    onto: &Surface,
    approx: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<(f64, Extent2d), NotOneSurface>, StitchError> {
    use scx_bodyq::NotOneSurface as Not;
    match scx_bodyq::face_covers_grown(body, f, onto, approx, budget, stop) {
        Ok(Ok(d)) => Ok(Ok(d)),
        Ok(Err(why)) => Ok(Err(match why {
            Not::Kind | Not::Crease => NotOneSurface::Kind,
            Not::Opposite => NotOneSurface::Opposite,
            Not::Apart(l) => NotOneSurface::Apart(l),
            Not::NoBox => NotOneSurface::NoBox,
            Not::Outside => NotOneSurface::Outside,
            Not::Folds => NotOneSurface::Folds,
            _ => NotOneSurface::Undecided,
        })),
        Err(BodyqError::Exhausted { limit }) => Err(StitchError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => Err(StitchError::Cancelled),
        Err(_) => Ok(Err(NotOneSurface::Undecided)),
    }
}

/// [`on_plane`] over a box that holds all of face `f` ([`scx_brep::Face::uv_reach_by`]). The uv box
/// [`cover_against`] samples is cut to the surface's domain, and a face may run on past an open end,
/// or past the cut of a closed net, by less than is told from rounding.
fn face_on_plane(
    body: &Brep,
    f: FaceId,
    plane: &Plane,
    approx: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<f64, NotOneSurface>, StitchError> {
    let Some(face) = body.face(f) else {
        return Ok(Err(NotOneSurface::NoBox));
    };
    let mut paid = |n| {
        stop.check()?;
        budget.charge(n)?;
        Ok::<_, StitchError>(())
    };
    // The boundary is paid for first: the reach reads it untold.
    if face.uv_box_by(&mut paid)?.is_none() {
        return Ok(Err(NotOneSurface::NoBox));
    }
    match face.uv_reach_by(paid)? {
        Some(uv) => on_plane(face.surface(), uv, plane, approx, budget, stop),
        None => Ok(Err(NotOneSurface::NoBox)),
    }
}

/// Whether every point of `surface` over `uv` is within `approx` of `plane`: no point is farther
/// than the distance given. The height over the plane is enclosed ([`Surface::range_along`]), never
/// sampled; a part whose enclosure does not settle it is halved, its two directions in turn.
/// [`NotOneSurface::Apart`] where a whole part is proved farther, [`NotOneSurface::Undecided`]
/// where [`PARTS`] parts do not settle it.
///
/// Each part is paid by what it reads ([`Surface::box_work`]) before it is read.
fn on_plane(
    surface: &Surface,
    uv: Extent2d,
    plane: &Plane,
    approx: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<f64, NotOneSurface>, StitchError> {
    let (o, n) = (plane.frame().origin(), plane.frame().z().as_vec());
    let foot = Ivl::from(n.x) * Ivl::from(o.x)
        + Ivl::from(n.y) * Ivl::from(o.y)
        + Ivl::from(n.z) * Ivl::from(o.z);
    // The unit normal's own rounding.
    let (within, past) = (
        approx * (1.0 - 8.0 * f64::EPSILON),
        approx * (1.0 + 8.0 * f64::EPSILON),
    );
    let mut most = 0.0_f64;
    // The widest first: where the face passes the limit, the parts along that line never settle, and
    // one wholly past it is found before they are gone into.
    let mut parts = VecDeque::from([(uv, true)]);
    let mut read = 0;
    while let Some((part, across_u)) = parts.pop_front() {
        stop.check()?;
        budget.charge(UNIT)?;
        if read == PARTS {
            return Ok(Err(NotOneSurface::Undecided));
        }
        read += 1;
        budget.charge(surface.box_work(part) as u64)?;
        if let Some(height) = surface.range_along(n, part).map(|r| r - foot) {
            if height.mag() <= within {
                most = most.max(height.mag());
                continue;
            }
            if height.mig() > past {
                return Ok(Err(NotOneSurface::Apart(Length::from_mm(height.mig()))));
            }
        }
        let Some([a, b]) = halves(part, across_u).or_else(|| halves(part, !across_u)) else {
            return Ok(Err(NotOneSurface::Undecided));
        };
        parts.extend([(a, !across_u), (b, !across_u)]);
    }
    Ok(Ok(most))
}

/// `part` in two at its middle in u, or in v; `None` where no number lies between its ends.
fn halves(part: Extent2d, across_u: bool) -> Option<[Extent2d; 2]> {
    let (lo, hi) = (part.min(), part.max());
    let (from, to) = if across_u { (lo.x, hi.x) } else { (lo.y, hi.y) };
    let mid = from.midpoint(to);
    if !(from < mid && mid < to) {
        return None;
    }
    Some(if across_u {
        [
            Extent2d::from_bounds(lo.x, lo.y, mid, hi.y)?,
            Extent2d::from_bounds(mid, lo.y, hi.x, hi.y)?,
        ]
    } else {
        [
            Extent2d::from_bounds(lo.x, lo.y, hi.x, mid)?,
            Extent2d::from_bounds(lo.x, mid, hi.x, hi.y)?,
        ]
    })
}

/// One round of step 3.
#[derive(Default)]
struct Round {
    /// Each face with those it is joined to.
    near: BTreeMap<FaceId, Vec<FaceId>>,
    /// The faces on their group's surface.
    settled: BTreeSet<FaceId>,
    /// The faces beside a settled one that cannot be on its surface, with why.
    left: BTreeMap<FaceId, NotOneSurface>,
}

impl Round {
    /// The faces `take` takes, from `start` on: each is asked for once, beside one that is
    /// taken. So each face taken has a way to `start` over faces that are taken. `stop` is
    /// read before each is asked for.
    fn spread(
        near: &BTreeMap<FaceId, Vec<FaceId>>,
        start: FaceId,
        stop: &Stop,
        mut take: impl FnMut(FaceId) -> Result<bool, StitchError>,
    ) -> Result<BTreeSet<FaceId>, StitchError> {
        let mut taken = BTreeSet::from([start]);
        let mut asked = taken.clone();
        let mut next = vec![start];
        while let Some(f) = next.pop() {
            for &m in near.get(&f).into_iter().flatten() {
                if !asked.insert(m) {
                    continue;
                }
                stop.check()?;
                if take(m)? {
                    taken.insert(m);
                    next.push(m);
                }
            }
        }
        Ok(taken)
    }
}

/// The first edge of face `f` that no face on a plane has: one it uses both ways (a seam), or a
/// collapsed one. A unit of the budget for each use, paid before it is read.
fn seam_or_pole(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, StitchError> {
    let mut met = BTreeSet::new();
    for used in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
        budget.charge(UNIT)?;
        stop.check()?;
        let e = used.edge();
        if !met.insert(e.id()) || matches!(e.shape(), EdgeShape::Collapsed) {
            return Ok(Some(e.id()));
        }
    }
    Ok(None)
}

/// Step 3 for one group: each member moved onto the group's surface where it is proved on it
/// and beside one that is there, else left. A group with a plane takes its least plane by
/// geometry (not by id, so the result does not depend on the order the body was built in),
/// whatever its other members are: a plane has no end, so it is never grown.
#[allow(clippy::too_many_arguments)]
fn settle(
    draft: &mut Draft,
    body: &Brep,
    members: &[FaceId],
    round: &mut Round,
    approx: f64,
    doc: Document,
    boxes: &mut BTreeMap<FaceId, Option<Extent3d>>,
    budget: &mut Budget,
    stop: &Stop,
    report: &mut MergeReport,
) -> Result<(), StitchError> {
    let planes = members
        .iter()
        .filter_map(|&m| match body.face(m).map(scx_brep::Face::surface) {
            Some(&Surface::Plane(p)) => Some((m, p)),
            _ => None,
        });
    let least = planes.min_by(|(_, p), (_, q)| {
        plane_key(p)
            .iter()
            .zip(plane_key(q))
            .map(|(a, b)| a.total_cmp(&b))
            .find(|o| o.is_ne())
            .unwrap_or(core::cmp::Ordering::Equal)
    });
    let Some((rep_id, rep)) = least else {
        return cover_group(
            draft, body, members, round, approx, doc, budget, stop, report,
        );
    };
    let rep_surface = Surface::Plane(rep);
    let settled = Round::spread(&round.near, rep_id, stop, |m| {
        budget.charge(UNIT)?;
        let own = body.face(m).map(scx_brep::Face::surface);
        if own == Some(&rep_surface) {
            return Ok(true);
        }
        if !matches!(own, Some(Surface::Plane(_))) {
            let proved = match seam_or_pole(body, m, budget, stop)? {
                Some(edge) => Err(NotOneSurface::SeamOrPole(edge)),
                None => match cover_against(body, m, &rep_surface, approx, budget, stop)? {
                    // The samples say nothing of the face between them: a net of short spans
                    // rises there and comes back.
                    Ok(_) => face_on_plane(body, m, &rep, approx, budget, stop)?,
                    Err(why) => Err(why),
                },
            };
            let moved = match proved {
                Ok(max) => {
                    let on = (&rep_surface, rep_id, max);
                    move_covered(draft, m, on, approx, doc, budget, stop, report)?
                }
                Err(why) => Err(why),
            };
            if let Err(why) = moved {
                round.left.insert(m, why);
            }
            return Ok(moved.is_ok());
        }
        if let Err(why) = plane_against(body, m, &rep_surface, approx, boxes) {
            round.left.insert(m, why);
            return Ok(false);
        }
        let old = draft.face(m).ok_or_else(defect)?.surface().clone();
        draft.edit_face(m, |rec| rec.surface = rep_surface.clone());
        if let Err(e) = draft.write_pcurves(m, &doc) {
            draft.edit_face(m, |rec| rec.surface = old);
            round.left.insert(m, NotOneSurface::Pcurves(e));
            return Ok(false);
        }
        Ok(true)
    })?;
    round.settled.extend(settled);
    Ok(())
}

/// Step 3 for a group with no plane: each member proved against the group's surface (its
/// first analytic surface, else its first face's, by face id) and moved onto it, its
/// pcurves projected. All or nothing a member; one that fails is left, and so is one that only
/// such members lead to.
#[allow(clippy::too_many_arguments)]
fn cover_group(
    draft: &mut Draft,
    body: &Brep,
    members: &[FaceId],
    round: &mut Round,
    approx: f64,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
    report: &mut MergeReport,
) -> Result<(), StitchError> {
    let surface = |m: FaceId| body.face(m).map(|f| f.surface().clone());
    let Some(rep_id) = members
        .iter()
        .find(|&&m| class(body, m) == Some(Class::Analytic))
        .or_else(|| members.first())
        .copied()
    else {
        return Ok(());
    };
    let Some(rep_surface) = surface(rep_id) else {
        return Ok(());
    };
    // Each member proved against the group's surface, grown where it must be; the feet of
    // every member that passes, the domain the surface takes.
    let same = |m: FaceId| surface(m).as_ref() == Some(&rep_surface);
    let mut proved: BTreeMap<FaceId, (f64, Extent2d)> = BTreeMap::new();
    let mut feet: Option<Extent2d> = None;
    Round::spread(&round.near, rep_id, stop, |m| {
        budget.charge(UNIT)?;
        if same(m) {
            return Ok(true);
        }
        match cover_against(body, m, &rep_surface, approx, budget, stop)? {
            Ok((max, reached)) => {
                feet = Some(feet.map_or(reached, |f| f.union(reached)));
                proved.insert(m, (max, reached));
                Ok(true)
            }
            Err(why) => {
                round.left.insert(m, why);
                Ok(false)
            }
        }
    })?;
    // The surface over every member's feet (the pin's domain growth, `Surface::grown_over`):
    // where that folds, only the members the surface holds as it is are moved.
    let onto =
        if let Some(Ok(Growth::Over { surface, .. })) = feet.map(|f| rep_surface.grown_over(f)) {
            surface
        } else {
            let unchanged = |reached: &Extent2d| {
                matches!(
                    rep_surface.grown_over(*reached),
                    Ok(Growth::Over { ref surface, .. }) if *surface == rep_surface
                )
            };
            proved.retain(|&m, (_, reached)| {
                let keep = unchanged(reached);
                if !keep {
                    round.left.insert(m, NotOneSurface::Folds);
                }
                keep
            });
            rep_surface.clone()
        };
    let mut moved = false;
    let settled = Round::spread(&round.near, rep_id, stop, |m| {
        if same(m) {
            return Ok(true);
        }
        let Some(&(max, _)) = proved.get(&m) else {
            return Ok(false);
        };
        let on = (&onto, rep_id, max);
        if let Err(why) = move_covered(draft, m, on, approx, doc, budget, stop, report)? {
            round.left.insert(m, why);
            return Ok(false);
        }
        moved = true;
        Ok(true)
    })?;
    // The group's surface grown, once a face is moved onto it: the faces on it as it was
    // take the grown one, their pcurves as they are (the same parameters; the surface over
    // its old domain is unchanged).
    if moved && onto != rep_surface {
        for &m in settled.iter().filter(|&&m| same(m)) {
            draft.edit_face(m, |rec| rec.surface = onto.clone());
        }
    }
    round.settled.extend(settled);
    Ok(())
}

/// Face `m` moved onto a surface it is proved on ([`cover_against`], on a plane [`on_plane`] too),
/// given with the face it is of and the distance to report: its pcurves projected, the move reported. All or nothing: a
/// face the writer refuses stays as it was, with why.
#[allow(clippy::too_many_arguments)]
fn move_covered(
    draft: &mut Draft,
    m: FaceId,
    (surface, onto, max): (&Surface, FaceId, f64),
    approx: f64,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
    report: &mut MergeReport,
) -> Result<Result<(), NotOneSurface>, StitchError> {
    budget.charge(UNIT)?;
    let old = draft.face(m).ok_or_else(defect)?.surface().clone();
    draft.edit_face(m, |rec| rec.surface = surface.clone());
    if let Err(e) = draft.write_pcurves_projecting(m, &doc, Length::from_mm(approx), budget, stop) {
        draft.edit_face(m, |rec| rec.surface = old);
        return Ok(Err(NotOneSurface::Pcurves(e)));
    }
    report.covered.push(Covered {
        face: m,
        onto,
        max: Length::from_mm(max),
        basis: Basis::Sampled {
            owed: scx_num::cert::Owed::SurfaceCover,
        },
    });
    Ok(Ok(()))
}

/// A key that orders planes by their frame.
fn plane_key(p: &Plane) -> [f64; 9] {
    let f = p.frame();
    let (o, z, x) = (f.origin(), f.z(), f.x());
    [o.x, o.y, o.z, z.x, z.y, z.z, x.x, x.y, x.z]
}

/// A line edge of two faces that can be one edge with its neighbours.
struct Seg {
    line: scx_curve::Line,
    ends: [VertexId; 2],
    faces: [FaceId; 2],
}

fn seg(draft: &Draft, e: EdgeId, protected: &BTreeSet<EdgeId>) -> Option<Seg> {
    if protected.contains(&e) {
        return None;
    }
    let edge = draft.edge(e)?;
    let g = edge.geometry();
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        ..
    } = &g.shape
    else {
        return None;
    };
    let fins: Vec<_> = edge.fins().collect();
    let [f0, f1] = fins.as_slice() else {
        return None;
    };
    // A seam (both fins on one face, in opposite senses) is a run's edge like any other.
    if (f0.face == f1.face && f0.sense == f1.sense) || g.ends[0] == g.ends[1] {
        return None;
    }
    let mut faces = [f0.face, f1.face];
    faces.sort_unstable();
    Some(Seg {
        line: *line,
        ends: g.ends,
        faces,
    })
}

/// The runs of line edges that meet at vertices nothing else ends at, bound by the same two
/// faces and lying on one line within `approx`, made one curve and joined; then every pair
/// of equal curves meeting so, joined. Each join is the draft's.
fn join_edges(
    draft: &mut Draft,
    protected: &BTreeSet<EdgeId>,
    approx: f64,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
    report: &mut MergeReport,
) -> Result<(), StitchError> {
    let mut star: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    let ids: Vec<EdgeId> = draft.edges().map(scx_brep::Edge::id).collect();
    for &e in &ids {
        budget.charge(UNIT)?;
        let ends = draft.edge(e).ok_or_else(defect)?.geometry().ends;
        star.entry(ends[0]).or_default().push(e);
        if ends[1] != ends[0] {
            star.entry(ends[1]).or_default().push(e);
        }
    }
    let other =
        |star: &BTreeMap<VertexId, Vec<EdgeId>>, v: VertexId, e: EdgeId| -> Option<EdgeId> {
            match star.get(&v)?.as_slice() {
                [a, b] if *a == e => Some(*b),
                [a, b] if *b == e => Some(*a),
                _ => None,
            }
        };
    let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
    let mut interior: BTreeSet<VertexId> = BTreeSet::new();
    for &e in &ids {
        stop.check()?;
        if seen.contains(&e) {
            continue;
        }
        let Some(first) = seg(draft, e, protected) else {
            continue;
        };
        seen.insert(e);
        // Grow the run through free vertices both ways.
        let mut edges: VecDeque<EdgeId> = VecDeque::from([e]);
        let mut verts: VecDeque<VertexId> = VecDeque::from(first.ends);
        for back in [true, false] {
            loop {
                budget.charge(UNIT)?;
                let (Some(&v), Some(&last)) = (
                    if back { verts.back() } else { verts.front() },
                    if back { edges.back() } else { edges.front() },
                ) else {
                    break;
                };
                let Some(next) = other(&star, v, last) else {
                    break;
                };
                let Some(s) = seg(draft, next, protected) else {
                    break;
                };
                if seen.contains(&next) || s.faces != first.faces {
                    break;
                }
                let far = if s.ends[0] == v { s.ends[1] } else { s.ends[0] };
                if (s.ends[0] != v && s.ends[1] != v) || verts.contains(&far) {
                    break;
                }
                seen.insert(next);
                if back {
                    edges.push_back(next);
                    verts.push_back(far);
                } else {
                    edges.push_front(next);
                    verts.push_front(far);
                }
            }
        }
        if edges.len() < 2 {
            continue;
        }
        let edges: Vec<EdgeId> = edges.into();
        let verts: Vec<VertexId> = verts.into();
        match one_run(draft, &edges, &verts, approx, doc)? {
            Ok(()) => {}
            Err(why) => {
                report.left.push(MergeLeft::Lines {
                    vertex: verts.get(1).copied().ok_or_else(defect)?,
                    why,
                });
                continue;
            }
        }
        for &v in verts.iter().skip(1).take(edges.len() - 1) {
            interior.insert(v);
            join_at(draft, v, protected, report, doc);
        }
    }
    // Equal curves that are not lines (two arcs of one circle).
    for (&v, es) in &star {
        budget.charge(UNIT)?;
        let [e1, e2] = es.as_slice() else { continue };
        if interior.contains(&v) || protected.contains(e1) || protected.contains(e2) {
            continue;
        }
        let (Some(a), Some(b)) = (draft.edge(*e1), draft.edge(*e2)) else {
            continue;
        };
        if matches!(&a.geometry().shape, EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)))
            && matches!((&a.geometry().shape, &b.geometry().shape), (EdgeShape::Curve { curve: c, .. }, EdgeShape::Curve { curve: d, .. }) if c == d)
        {
            join_at(draft, v, protected, report, doc);
        }
    }
    Ok(())
}

fn join_at(
    draft: &mut Draft,
    v: VertexId,
    protected: &BTreeSet<EdgeId>,
    report: &mut MergeReport,
    doc: Document,
) {
    match draft.join_edges_at(v, protected, &doc) {
        Ok(j) => report.edges.push(j),
        Err(Refusal::Left(why)) => report.left.push(MergeLeft::Kept {
            at: Entity::Vertex(v),
            why,
        }),
        Err(_) => {}
    }
}

/// One run of line edges `edges` (each between its two neighbours' vertices, `verts[j]` to
/// `verts[j + 1]`) put on one line: oriented so the run starts at its least end, on the
/// line of the first edge, each edge over the span that runs on from the one before, and
/// their faces' pcurves written afresh. All or nothing.
fn one_run(
    draft: &mut Draft,
    edges: &[EdgeId],
    verts: &[VertexId],
    approx: f64,
    doc: Document,
) -> Result<Result<(), NotOneLine>, StitchError> {
    let point =
        |d: &Draft, v: VertexId| d.vertex(v).map(scx_brep::Vertex::point).ok_or_else(defect);
    let mut edges = edges.to_vec();
    let mut verts = verts.to_vec();
    let (p0, pk) = (
        point(draft, *verts.first().ok_or_else(defect)?)?,
        point(draft, *verts.last().ok_or_else(defect)?)?,
    );
    let lexicographic = |a: Point3, b: Point3| {
        a.x.total_cmp(&b.x)
            .then(a.y.total_cmp(&b.y))
            .then(a.z.total_cmp(&b.z))
    };
    if lexicographic(p0, pk).is_gt() {
        edges.reverse();
        verts.reverse();
    }
    let first = edges.first().copied().ok_or_else(defect)?;
    let Some(s0) = seg(draft, first, &BTreeSet::new()) else {
        return Err(defect());
    };
    // The canonical line: the first edge's, run the way the run runs.
    let start = verts.first().copied().ok_or_else(defect)?;
    let line = if s0.ends[0] == start {
        s0.line
    } else {
        s0.line.reversed()
    };
    let d = line.direction();
    let t_of = |p: Point3| (p - line.origin()).dot(d) / d.length_squared();
    let mut ts = Vec::with_capacity(verts.len());
    let mut prev = f64::NEG_INFINITY;
    for &v in &verts {
        let p = point(draft, v)?;
        if p.distance(line.point(t_of(p))) > approx {
            return Ok(Err(NotOneLine::Apart(Length::from_mm(
                p.distance(line.point(t_of(p))),
            ))));
        }
        let t = t_of(p);
        if t <= prev {
            return Ok(Err(NotOneLine::Direction));
        }
        prev = t;
        ts.push(t);
    }
    // The edges and the faces as they are, to put back: whole records, for the exact writer
    // need not give again what a face came with (a fitted pcurve, a recorded bound).
    let mut edges_were = Vec::new();
    let mut faces_were: BTreeMap<FaceId, FaceRecord> = BTreeMap::new();
    for (j, &e) in edges.iter().enumerate() {
        let (Some(&a), Some(&b), Some(&lo), Some(&hi)) =
            (verts.get(j), verts.get(j + 1), ts.get(j), ts.get(j + 1))
        else {
            return Err(defect());
        };
        let lo = if j == 0 {
            lo
        } else {
            ts.get(j).copied().unwrap_or(lo)
        };
        let (old_geom, fins) = {
            let edge = draft.edge(e).ok_or_else(defect)?;
            (edge.geometry().clone(), edge.fins().collect::<Vec<_>>())
        };
        let flip = old_geom.ends != [a, b];
        let new_shape = EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: Extent1d::new(lo, hi).ok_or_else(defect)?,
        };
        if new_shape == old_geom.shape && !flip {
            continue;
        }
        // each face once, in the order of the fins (a seam has two on one face)
        let mut met = BTreeSet::new();
        let faces: Vec<FaceId> = fins
            .iter()
            .map(|f| f.face)
            .filter(|&f| met.insert(f))
            .collect();
        for &face in &faces {
            if let Entry::Vacant(slot) = faces_were.entry(face) {
                slot.insert(draft.face(face).ok_or_else(defect)?.record().clone());
            }
        }
        edges_were.push((e, old_geom.shape, old_geom.ends, fins));
        if let Some(g) = draft.edge_mut(e) {
            g.shape = new_shape;
            g.ends = [a, b];
        }
        if flip {
            flip_edge_uses(draft, e, &faces);
        }
    }
    let mut failed = None;
    for &f in faces_were.keys() {
        if let Err(e) = draft.write_pcurves(f, &doc) {
            failed = Some(e);
            break;
        }
    }
    if let Some(e) = failed {
        for (face, was) in faces_were {
            draft.edit_face(face, |rec| *rec = was);
        }
        for (edge, shape, ends, fins) in edges_were {
            if let Some(g) = draft.edge_mut(edge) {
                g.shape = shape;
                g.ends = ends;
            }
            // the faces' edits above move a turned fin to the end
            if let Some(adj) = draft.adjacency_mut(edge) {
                adj.fins = fins;
            }
        }
        return Ok(Err(NotOneLine::Pcurves(e)));
    }
    Ok(Ok(()))
}

/// Reverses every loop use of `edge` on `faces`, each of its faces given once.
///
/// A seam edge has two fins on one face, in opposite senses: one visit of the face turns both
/// uses over, a second would turn them back.
fn flip_edge_uses(draft: &mut Draft, edge: EdgeId, faces: &[FaceId]) {
    for &face in faces {
        draft.edit_face(face, |rec| {
            for u in rec.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                if u.edge == edge {
                    u.sense = u.sense.reversed();
                }
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use scx_num::frame::Frame;
    use scx_testkit::bodies::made;

    use super::*;

    /// A bar's wall has a seam and a ball a seam and two poles; a bar's caps have neither.
    #[test]
    fn a_face_with_a_seam_or_a_pole_is_told_from_one_without() {
        let (doc, one) = (Document::default(), Length::from_mm(1.0));
        let bar = made::cylinder(&Frame::WORLD, one, one, &doc).unwrap().body;
        let ball = made::sphere(&Frame::WORLD, one, &doc).unwrap().body;
        let found = |b: &Brep| -> Vec<(bool, Option<bool>)> {
            let of = |f: scx_brep::Face<'_>| {
                let edge = seam_or_pole(b, f.id(), &mut Budget::unlimited(), &Stop::new());
                let edge = edge.unwrap().and_then(|e| b.edge(e));
                let collapsed = edge.map(|e| matches!(e.shape(), EdgeShape::Collapsed));
                (matches!(f.surface(), Surface::Plane(_)), collapsed)
            };
            b.faces().map(of).collect()
        };
        let mut of_bar = found(&bar);
        of_bar.sort_unstable();
        assert_eq!(of_bar, [(false, Some(false)), (true, None), (true, None)]);
        assert_eq!(found(&ball), [(false, Some(true))]);
    }

    /// Each use read for a seam is paid for first, and the stop is read at each.
    #[test]
    fn the_look_for_a_seam_pays_for_each_use() {
        let (doc, one) = (Document::default(), Length::from_mm(1.0));
        let bar = made::cylinder(&Frame::WORLD, one, one, &doc).unwrap().body;
        let flat = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_));
        for f in bar.faces() {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let seam = seam_or_pole(&bar, f.id(), &mut budget, &stop).unwrap();
            assert_eq!(seam.is_none(), flat(&f));
            let used = budget.used();
            assert!(used >= if flat(&f) { f.uses().count() as u64 } else { 2 });
            let exact = seam_or_pole(&bar, f.id(), &mut Budget::new(used), &stop);
            assert_eq!(exact.unwrap(), seam);
            let short = seam_or_pole(&bar, f.id(), &mut Budget::new(used - 1), &stop);
            assert!(matches!(short, Err(StitchError::Exhausted { .. })));
            stop.set();
            let stopped = seam_or_pole(&bar, f.id(), &mut Budget::unlimited(), &stop);
            assert!(matches!(stopped, Err(StitchError::Cancelled)));
        }
    }

    /// The level net over x and y in 0..1 with `spans` spans each way, at the height `at(i, j)` of each point.
    fn heights(spans: usize, at: impl Fn(usize, usize) -> f64) -> Surface {
        use scx_nurbs_surface::{Net, NurbsSurface};
        let step = |k: usize| k as f64 / spans as f64;
        let inner = (1..spans).map(step);
        let knots: Vec<f64> = [0.0; 2].into_iter().chain(inner).chain([1.0; 2]).collect();
        let knots = || scx_nurbs::KnotVector::new(1, knots.clone()).unwrap();
        let n = spans + 1;
        let points = (0..n * n).map(|k| [step(k / n), step(k % n), at(k / n, k % n)]);
        let points = Net::new(n, n, points.collect()).unwrap();
        let net = NurbsSurface::new(knots(), knots(), points, None).unwrap();
        Surface::Nurbs(std::sync::Arc::new(net))
    }

    /// One point of a net is off the plane by 3/4, 5/4 or all of what is allowed, wherever it is in the net.
    #[test]
    fn the_distance_from_a_plane_is_told_wherever_a_net_leaves_it() {
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let plane = Plane::new(Frame::WORLD);
        let approx = 1e-5;
        for up in [1.0, -1.0] {
            for place in [[0, 0], [3, 2], [7, 8], [8, 8]] {
                let told = |part: f64| {
                    let high = up * part * approx;
                    let s = heights(8, |i, j| if [i, j] == place { high } else { 0.0 });
                    let budget = &mut Budget::unlimited();
                    on_plane(&s, uv, &plane, approx, budget, &Stop::new()).unwrap()
                };
                let near = told(0.75).unwrap();
                assert!((0.75 * approx..=approx).contains(&near), "{near}");
                let far = told(1.25);
                let Err(NotOneSurface::Apart(d)) = far else {
                    panic!("{place:?}: {far:?}");
                };
                assert!(d.mm() > approx && d.mm() <= 1.25 * approx, "{d:?}");
                // no reading tells which side of the limit it is on, so the parts run out
                assert_eq!(told(1.0), Err(NotOneSurface::Undecided));
            }
        }
    }

    /// The flat ring from a quarter of its turn to 1/64 past the cut of its net, which rises by `rise` on that 1/64, its
    /// knots from `base` on.
    fn ring_past_its_cut(base: f64, rise: f64) -> (Brep, FaceId) {
        use scx_brep::iso_face::{box_loops, iso_sheet};
        use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
        use std::sync::Arc;
        let net = |knots: &[f64], ring: &[[f64; 3]]| {
            let (first, last) = (knots[0], knots[knots.len() - 1]);
            let u = [&[first], knots, &[last]].concat();
            let u = scx_nurbs::KnotVector::new(1, u).unwrap();
            let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let across = |&[x, y, z]: &[f64; 3]| [1.0, 2.0].map(|r| [r * x, r * y, z]);
            let points = Net::new(ring.len(), 2, ring.iter().flat_map(across).collect()).unwrap();
            NurbsSurface::new(u, v, points, None).unwrap()
        };
        let past = 1.0 / 64.0;
        let [e, n, w, s] =
            [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]].map(|[x, y]| [x, y, 0.0]);
        let out = [1.0, 0.1, rise];
        let at = |t: f64| base + t;
        let held = net(
            &[0.25, 0.5, 0.75, 1.0, 1.0 + past].map(at),
            &[n, w, s, e, out],
        );
        let wall = net(
            &[0.0, past, 0.25, 0.5, 0.75, 1.0].map(at),
            &[e, out, n, w, s, e],
        );
        let wall = wall.with_period(ParamAxis::U).unwrap();
        let (doc, budget) = (Document::default(), &mut Budget::unlimited());
        let over = Extent2d::from_bounds(at(0.25), 0.0, at(1.0 + past), 1.0).unwrap();
        let on = Surface::Nurbs(Arc::new(held.clone()));
        let (sheet, id) =
            iso_sheet(&on, &held, box_loops(&over).unwrap(), false, budget, doc).unwrap();
        let mut d = sheet.into_draft();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(wall));
        (d.finish(&doc).map_err(|u| u.cause).unwrap().0, id)
    }

    /// With the knots at 2^45 the uv box takes the 1/64 past the cut for a rounding. The distance from the plane is
    /// told of it all the same, paid for and with the stop asked.
    #[test]
    fn what_a_face_has_past_the_cut_of_a_closed_net_counts() {
        let plane = Plane::new(Frame::WORLD);
        for base in [0.0, f64::from(1 << 15) * f64::from(1 << 30)] {
            // in parts of what is allowed: the strip read to its middle alone would pass the last, and tell half of
            // the second
            for part in [0.0, 0.5, 1.2] {
                let rise = part * 1e-5;
                let (body, f) = ring_past_its_cut(base, rise);
                let ask = |budget: &mut Budget, stop: &Stop| {
                    face_on_plane(&body, f, &plane, 1e-5, budget, stop)
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let told = ask(&mut budget, &stop).unwrap();
                match told {
                    Ok(most) => assert!(part < 1.0 && most >= rise, "{base}, {part}: {most}"),
                    Err(_) => assert!(part > 1.0, "{base}, {part}: {told:?}"),
                }
                let face = body.face(f).unwrap();
                let end = face.uv_box().unwrap().x_max();
                assert_eq!(end < base + 1.0 + 1.0 / 64.0, base > 0.0, "{end}");
                let used = budget.used();
                assert_eq!(ask(&mut Budget::new(used), &stop).unwrap(), told);
                for short in [0, 1, used / 2, used - 1] {
                    let got = ask(&mut Budget::new(short), &stop);
                    assert!(matches!(got, Err(StitchError::Exhausted { .. })), "{short}");
                }
                stop.set();
                let got = ask(&mut Budget::unlimited(), &stop);
                assert!(matches!(got, Err(StitchError::Cancelled)), "{got:?}");
            }
        }
    }

    /// Each part read is paid for first and the stop is read at each. A net of four times the spans each way pays
    /// for its own numbers, not for more parts.
    #[test]
    fn the_distance_from_a_plane_is_paid_for() {
        let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let plane = Plane::new(Frame::WORLD);
        let ask = |s: &Surface, budget: &mut Budget, stop: &Stop| {
            on_plane(s, uv, &plane, 1e-5, budget, stop)
        };
        for spans in [8, 32] {
            let flat = heights(spans, |_, _| 0.0);
            let mut budget = Budget::unlimited();
            let most = ask(&flat, &mut budget, &Stop::new()).unwrap().unwrap();
            assert!(most < 1e-15, "{most}");
            assert_eq!(budget.used(), 1 + flat.box_work(uv) as u64);
        }
        let s = heights(8, |i, j| if [i, j] == [3, 2] { 1.01e-5 } else { 0.0 });
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let whole = ask(&s, &mut budget, &stop).unwrap();
        assert!(matches!(whole, Err(NotOneSurface::Apart(_))), "{whole:?}");
        let used = budget.used();
        assert!(used > 3 * s.box_work(uv) as u64, "{used}");
        assert_eq!(ask(&s, &mut Budget::new(used), &stop).unwrap(), whole);
        for short in [used - 1, used / 2, 0] {
            let got = ask(&s, &mut Budget::new(short), &stop);
            assert!(
                matches!(got, Err(StitchError::Exhausted { .. })),
                "{short}: {got:?}"
            );
        }
        stop.set();
        let mut budget = Budget::unlimited();
        let got = ask(&s, &mut budget, &stop);
        assert!(matches!(got, Err(StitchError::Cancelled)), "{got:?}");
        assert_eq!(budget.used(), 0);
    }

    /// A stop set while one member is proved ends the walk before the next is asked for.
    #[test]
    fn a_stop_in_the_middle_of_a_group_ends_its_walk() {
        let id = FaceId::from_raw;
        let mut near: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
        for k in 0..9 {
            near.entry(id(k)).or_default().push(id(k + 1));
            near.entry(id(k + 1)).or_default().push(id(k));
        }
        let stop = Stop::new();
        let mut asked = 0;
        let all = Round::spread(&near, id(0), &stop, |_| {
            asked += 1;
            Ok(true)
        });
        assert_eq!((all.map(|t| t.len()).ok(), asked), (Some(10), 9));
        asked = 0;
        let got = Round::spread(&near, id(0), &stop, |_| {
            asked += 1;
            if asked == 4 {
                stop.set();
            }
            Ok(true)
        });
        assert!(matches!(got, Err(StitchError::Cancelled)), "{got:?}");
        assert_eq!(asked, 4);
    }
}
