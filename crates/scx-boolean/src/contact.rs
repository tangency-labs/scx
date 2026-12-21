// Written for solidcorex. Apache-2.0.
//! Stage 2: the interferences, every place an entity of one operand meets one of the other
//! within coincidence.
//!
//! The candidates come from the face pairs: for a pair `(fa, fb)`, each vertex of one face
//! against each vertex, edge and the face of the other, and each edge of one face against
//! the other face. They are deduplicated and sorted before any is tested, so a vertex or
//! edge shared by many pairs is tested once, and the order (and work) does not depend on
//! how the pairs named it.
//!
//! An edge against a face is a curve-surface intersection. A point hit within coincidence
//! of a boundary vertex of the face is left to the vertex-edge test; one within
//! coincidence of boundary edges is an edge-edge contact with each such edge; otherwise one
//! `Inside` the face is an edge-face contact. A hit `Near` the boundary with no boundary
//! entity within coincidence is a defect: `Near` is a few rounding errors wide. A stretch
//! where the edge lies on the surface is a [`Span`], left to BO2 and BO3.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, Face, FaceId, UvSide, VertexId};
use scx_curve::circle_gap::one_circle;
use scx_curve::{Curve, Line, PairEquations, PropertyError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Decision, DecisionSite, Mark, MarkSampled, Owed, Proofs, Site};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::tol::rounding_of_copies;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs::deviation::distance_within;
use scx_surface::{
    Contact as HitContact, CurveSurfaceHit, KNOT_RANGE_SLACK, OnSurface, Surface, curve_on_surface,
    grown_by, intersect_curve_apart, intersect_curve_ranged, read_as,
};

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};
use crate::geom::{EdgeFoot, Operands, Side, edge_foot, face_foot, recorded, surface_foot};
use crate::given::{Given, Lies, false_fact, of_edge_face};
use crate::reading::Readings;
use crate::sampled;

/// `b` within `s`'s domain where an end of it is bounded; a periodic or unbounded direction
/// as it is (`grown_by` grows a repeating one to one period at most). `None` where nothing
/// is left.
fn within(s: &Surface, b: Extent2d) -> Option<Extent2d> {
    let d = s.domain();
    let side = |e: Extent1d, p: &ParamDomain| match *p {
        ParamDomain::Bounded(k) => Extent1d::new(e.min().max(k.min()), e.max().min(k.max())),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(e.min().max(from), e.max()),
        ParamDomain::AtMost { to, .. } => Extent1d::new(e.min(), e.max().min(to)),
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => Some(e),
    };
    Some(Extent2d::from_intervals(
        side(b.x_interval(), &d.u)?,
        side(b.y_interval(), &d.v)?,
    ))
}

/// An overlap and the largest gap it was bridged over with the parameter there ([`bridged`]).
type Bridged = (CurveSurfaceHit, Option<(f64, f64)>);

/// `hits` with the overlaps that one overlap of `wide` covers taken as one, from the first
/// one's start to the last one's end, each gap between two of them bridged only where `gap`
/// measures it (the edge's distance from the face over the gap, and the parameter where it
/// is largest) below `limit`; other hits as they are. Each overlap comes with the largest gap
/// it bridged and where (`None` where none).
fn bridged<E>(
    hits: Vec<CurveSurfaceHit>,
    wide: &[CurveSurfaceHit],
    limit: f64,
    mut gap: impl FnMut(Extent1d) -> Result<(f64, f64), E>,
) -> Result<Vec<Bridged>, E> {
    let runs: Vec<Extent1d> = wide
        .iter()
        .filter_map(|h| match h {
            CurveSurfaceHit::Overlap { t } => Some(*t),
            CurveSurfaceHit::Point { .. } => None,
        })
        .collect();
    let mut out: Vec<Bridged> = Vec::with_capacity(hits.len());
    // For each run, the last overlap it holds in `out`: its index and span.
    let mut joined: Vec<Option<(usize, Extent1d)>> = vec![None; runs.len()];
    for h in hits {
        let CurveSurfaceHit::Overlap { t } = h else {
            out.push((h, None));
            continue;
        };
        let Some(k) = runs
            .iter()
            .position(|r| r.min() <= t.min() && t.max() <= r.max())
        else {
            out.push((h, None));
            continue;
        };
        let Some(slot) = joined.get_mut(k) else {
            out.push((h, None));
            continue;
        };
        if let Some((at, span)) = slot {
            // Pieces that meet or overlap join with no gap.
            let g = match Extent1d::new(span.max(), t.min()) {
                Some(between) => gap(between)?,
                None => (0.0, t.min()),
            };
            if g.0 < limit {
                *span = span.union(t);
                if let Some((CurveSurfaceHit::Overlap { t: o }, most)) = out.get_mut(*at) {
                    *o = *span;
                    if most.is_none_or(|m| m.0 < g.0) {
                        *most = Some(g);
                    }
                }
                continue;
            }
        }
        *slot = Some((out.len(), t));
        out.push((h, None));
    }
    Ok(out)
}

/// Where on its operand a member of a contact lies.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum On {
    /// At a vertex.
    Vertex(VertexId),
    /// On an edge, inside it, at curve parameter `t`.
    Edge {
        /// The edge.
        edge: EdgeId,
        /// The parameter.
        t: f64,
    },
    /// On a face, inside it, at `uv`.
    Face {
        /// The face.
        face: FaceId,
        /// The surface parameters.
        uv: Point2,
    },
}

impl On {
    /// The order key: lowest dimension first, then id.
    pub(crate) const fn key(&self) -> (u8, u32) {
        match *self {
            Self::Vertex(v) => (0, v.raw()),
            Self::Edge { edge, .. } => (1, edge.raw()),
            Self::Face { face, .. } => (2, face.raw()),
        }
    }
}

/// One side of a contact: the entity and its own point there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Member {
    /// The entity.
    pub(crate) on: On,
    /// Its point: the vertex's, or the foot or hit on the edge or face.
    pub(crate) point: Point3,
}

/// An entity of `a` and one of `b` within coincidence of each other.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Contact {
    /// `a`'s member, then `b`'s.
    pub(crate) members: [Member; 2],
    /// The coincidence distance of the two entities, in mm.
    pub(crate) reach: f64,
    /// Whether an edge touches a surface here without crossing it.
    pub(crate) tangent: bool,
    /// `a`'s, then `b`'s curved NURBS edge a member was placed on through its foot, or
    /// that touches the other side's face here, where one was: what the contact builds
    /// owes [`Owed::NurbsEdgeFoot`] (80 `BO23k` and `BO41` as built).
    pub(crate) sampled: [Option<EdgeId>; 2],
    /// Whether a vertex member is held on the other side's face past its own coincidence,
    /// at its measured distance, because both lie in a plane band (`vf`, PF3261, PF3262).
    pub(crate) banded: bool,
}

impl Contact {
    /// The contact with `mine` on `side` and `theirs` on the other.
    const fn of(side: Side, mine: Member, theirs: Member, reach: f64, tangent: bool) -> Self {
        let members = match side {
            Side::A => [mine, theirs],
            Side::B => [theirs, mine],
        };
        Self {
            members,
            reach,
            tangent,
            sampled: [None, None],
            banded: false,
        }
    }

    /// The contact, held in a plane band where `banded` (see its `banded`).
    const fn in_band(mut self, banded: bool) -> Self {
        self.banded = banded;
        self
    }

    /// The contact, its member on `edge` of `side` placed there through a foot owing
    /// `owed` (none leaves it as it is).
    const fn owing(mut self, owed: Option<Owed>, side: Side, edge: EdgeId) -> Self {
        if owed.is_some() {
            let [a, b] = &mut self.sampled;
            *match side {
                Side::A => a,
                Side::B => b,
            } = Some(edge);
        }
        self
    }

    /// The curved NURBS edges the contact's members owe [`Owed::NurbsEdgeFoot`] on, by side.
    pub(crate) fn feet(&self) -> impl Iterator<Item = (Side, EdgeId)> + '_ {
        [Side::A, Side::B]
            .into_iter()
            .zip(self.sampled)
            .filter_map(|(side, e)| Some((side, e?)))
    }

    /// The midpoint of the two members' points.
    pub(crate) fn mid(&self) -> Point3 {
        let [p, q] = self.members;
        p.point + (q.point - p.point) * 0.5
    }
}

/// An edge of `side` lying on a face of the other side over a parameter range: the curve
/// stays within coincidence of the face's surface there. The range is of the surface's
/// uv box, not trimmed to the face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Span {
    /// The edge's side.
    pub(crate) side: Side,
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The face, of the other side.
    pub(crate) face: FaceId,
    /// The edge's parameters.
    pub(crate) t: Extent1d,
    /// Whether the span is a stretch the pin's coincident drop reads, sampled
    /// ([`Owed::CoincidentRange`], 80 `BO23m`).
    pub(crate) ranged: bool,
    /// The distance from the face it was read at: the coincidence distance, and the gap of
    /// the net a procedural face is read through ([`read_as`]). Only an open end of the span
    /// is judged by it (`faceface::left_at_rim`, `PF745`).
    pub(crate) read: f64,
    /// The largest gap between two overlap pieces the span was bridged over ([`ef`],
    /// PF2989, PF3002), and the edge's point there: the edge's measured distance from the
    /// face, below the coincidence. The result records it ([`crate::build`]).
    pub(crate) bridged: Option<(f64, Point3)>,
}

/// What stage 2 found: contacts and spans, each in candidate order.
#[derive(Debug, Default)]
pub(crate) struct Found {
    /// The contacts.
    pub(crate) contacts: Vec<Contact>,
    /// The spans.
    pub(crate) spans: Vec<Span>,
    /// The faces the pairs name, with their parts.
    pub(crate) touched: Touched,
    /// The NURBS faces read as the plane or cylinder they are ([`ef`], PF2242).
    pub(crate) readings: Readings,
    /// The crossings of an edge with a face read as the touch of an end vertex of the edge
    /// and left out of `contacts` ([`crate::points::face_touch_of_vertex`], PF3279).
    pub(crate) touches: Vec<crate::points::VertexTouch>,
}

/// A stage-2 decision whose sampled arm ran (row PF3627), with the faces a later check asks
/// again to prove or refute it: the face of one operand the vertex's foot or the edge's
/// coincidence was read on, and the faces of the other about that vertex or along that edge.
/// The answer taken is the result's topology: whether the vertex or edge lies on the face's
/// pieces (a contact, imprinted) or not.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Taken {
    pub(crate) mark: Mark,
    pub(crate) faces: Vec<(Side, FaceId)>,
}

/// Stage 2's decision sites (row PF3627): the mode, the marks of the sampled arms that ran,
/// one per site, and the sites whose sampled arm refused. The stage has no `Cx`, so the
/// operation that holds one makes this, lends it to the stage, and records what it holds:
/// on its result where it builds one ([`crate::boolean::record_sampled`]), at body level in
/// its context where a stage refuses ([`Sampling::refused`]), so a caller that catches the
/// refusal and builds on still owes the decisions. Under [`Proofs::Sample`] a vertex's foot
/// on a NURBS face ([`DecisionSite::SurfaceFoot`], [`vf`]) and the coincidence check of an
/// edge against one ([`DecisionSite::CoincidenceCheck`], [`ef`]) take the pin's seeds and
/// Newton; under Prove and Defer the certified search.
#[derive(Debug)]
pub(crate) struct Sampling {
    proofs: Proofs,
    taken: Vec<Taken>,
    refused: Vec<Site>,
}

impl Sampling {
    /// The mode the stage's decision sites run under.
    pub(crate) const fn proofs(&self) -> Proofs {
        self.proofs
    }

    pub(crate) const fn new(proofs: Proofs) -> Self {
        Self {
            proofs,
            taken: Vec::new(),
            refused: Vec::new(),
        }
    }

    /// The answer of a decision `d` of this stage's mode: where its sampled arm ran, the
    /// decision is kept with the faces `at` names ([`Taken`]); where it refused, its site is
    /// kept and the inner refusal goes on.
    pub(crate) fn keep<T>(
        &mut self,
        d: Result<Decision<T>, Refusal>,
        at: impl FnOnce() -> Vec<(Side, FaceId)>,
    ) -> Result<T, BooleanError> {
        let d = d.map_err(|r| {
            self.refused.extend(r.site);
            r.inner
        })?;
        Ok(d.settle_with(|mark| {
            self.taken.push(Taken { mark, faces: at() });
        }))
    }

    /// The mark of a decision forked inside another's sampled arm (row PF3756: the
    /// curve-surface search inside the coincidence check's), settled there and carried out
    /// with its value, kept as [`Self::keep`] keeps one.
    fn keep_mark(&mut self, mark: Option<Mark>, at: impl FnOnce() -> Vec<(Side, FaceId)>) {
        if let Some(mark) = mark {
            self.taken.push(Taken { mark, faces: at() });
        }
    }

    /// The decisions taken so far, for the operation to record on its result.
    pub(crate) fn take(&mut self) -> Vec<Taken> {
        core::mem::take(&mut self.taken)
    }

    /// `e`, a refusal of a stage this lent itself to, after every decision taken and every
    /// sampled refusal is noted at body level in `cx` ([`Cx::settle_mark`], [`Cx::settle_err`]):
    /// nothing is built to carry them, but a caller that catches `e` and builds on records
    /// them on its own result.
    pub(crate) fn refused(&mut self, cx: &mut Cx<'_>, e: BooleanError) -> BooleanError {
        let mut e = e;
        for site in core::mem::take(&mut self.refused) {
            e = cx.settle_err(Refusal::sampled(site, Refusal::of(e))).inner;
        }
        note_taken(cx, &self.take(), e)
    }
}

/// `e`, a refusal of a stage after stage 2, after the decisions `taken` there are noted at
/// body level in `cx` ([`Sampling::refused`]).
pub(crate) fn note_taken(cx: &mut Cx<'_>, taken: &[Taken], e: BooleanError) -> BooleanError {
    for t in taken {
        cx.settle_mark(t.mark, None);
    }
    e
}

/// A stage-2 arm's refusal: the inner refusal, and the site whose sampled arm it came from,
/// if one (R3: a Cx-less decision site's refusal is wrapped, so no catch in the stage takes
/// it for a Prove refusal). Both sites' sampled arms refuse only as their Prove arms do (the
/// budget, the stop, a surface's defect); [`Sampling::keep`] keeps the site for the operation
/// to note.
pub(crate) struct Refusal {
    inner: BooleanError,
    site: Option<Site>,
}

impl Refusal {
    /// A Prove arm's (or a gate's) refusal.
    pub(crate) const fn of(inner: BooleanError) -> Self {
        Self { inner, site: None }
    }

    /// The error, its site's mark dropped: for a sampled arm whose only refusals are its
    /// Prove arm's (the budget, the stop, a defect), which refuse the operation alike.
    pub(crate) fn into_inner(self) -> BooleanError {
        self.inner
    }
}

impl MarkSampled for Refusal {
    fn sampled(site: Site, inner: Self) -> Self {
        Self {
            inner: inner.inner,
            site: Some(site),
        }
    }

    fn unmark(self) -> Result<(Site, Self), Self> {
        match self.site {
            Some(site) => Ok((site, Self::of(self.inner))),
            None => Err(self),
        }
    }
}

/// A test to run. `side` is the side of the first entity named; the second is of the other.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Candidate {
    /// A vertex of `a` and a vertex of `b`.
    Vv(VertexId, VertexId),
    /// A vertex and an edge.
    Ve(Side, VertexId, EdgeId),
    /// A vertex and a face.
    Vf(Side, VertexId, FaceId),
    /// An edge and a face.
    Ef(Side, EdgeId, FaceId),
}

/// What the tests read of a face, read once: its vertices and edges, each once in id
/// order, its accuracy, its accuracy away from its vertices and recorded edges, the vertices
/// and edges recorded wider than that, and its box (each derived in time linear in the
/// face's uses).
///
/// PF1745: a vertex's accuracy is a ball about its point (09 §3; the pin's vertex
/// tolerance, read by `object_zone_tol_3d` at that vertex only), so it holds the face only
/// within that ball. Away from its vertices the face is held by its edges and uses
/// (`accuracy`); an entity of the other operand reads the face at a wider vertex's accuracy
/// only where it comes within that vertex's coincidence ([`Parts::accuracy_by`]). Read at
/// the face's whole accuracy ([`Parts::accuracy`]), a corner of 0.01 on a face whose edges
/// are 0.005 made an edge 0.0075 off the face's middle, 0.011 from the corner, coincident
/// with the whole face, and the span it made met nothing at its ends.
///
/// PF2329 S3 (research 98: a record counts where it is): an edge's record is a tube about
/// its curve, as a vertex's is a ball, so it holds the face only near that edge. Away from
/// its rim the face is held by its uses' pcurve bounds ([`Parts::off_vertices`]); a wider
/// edge counts only where the other entity comes within that edge's box (its curve grown by
/// its own record and the resolution).
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Parts {
    pub(crate) vertices: Vec<VertexId>,
    pub(crate) edges: Vec<EdgeId>,
    /// The face's rim accuracy ([`Face::rim_accuracy`]: its uses' pcurve bounds, its edges'
    /// and their end vertices' records), read only where the other side's entity is missing.
    pub(crate) accuracy: Option<Accuracy>,
    /// The largest pcurve bound of the face's uses ([`Face::accuracy`]): its accuracy away
    /// from its vertices and recorded edges.
    pub(crate) off_vertices: Option<Accuracy>,
    /// The face's vertices whose accuracy is past [`Parts::off_vertices`], each once, in
    /// id order, with that accuracy.
    pub(crate) wide: Vec<(VertexId, Accuracy)>,
    /// The face's edges whose record is past [`Parts::off_vertices`], each once, widest
    /// first, with that record and the edge's box (`None` for an edge that cannot be boxed,
    /// read as near everything).
    pub(crate) wide_edges: Vec<(EdgeId, Accuracy, Option<Extent3d>)>,
    pub(crate) at: Option<Extent3d>,
}

/// A wider rim entity of a face that [`Parts::accuracy_by`] asks about.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Held<'a> {
    /// A vertex.
    Vertex(VertexId),
    /// An edge, by its box grown by its own record and the resolution (`None`: it could
    /// not be boxed).
    Edge(Option<&'a Extent3d>),
}

/// Whether two boxes, either missing (read as everywhere), may hold points within `slack`
/// of each other.
fn boxes_meet(a: Option<&Extent3d>, b: Option<&Extent3d>, slack: f64) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => !a.are_disjoint(b, slack),
        _ => true,
    }
}

impl Parts {
    pub(crate) fn of(face: Face<'_>) -> Self {
        let mut vertices: Vec<VertexId> = Vec::new();
        let mut edges: Vec<EdgeId> = Vec::new();
        let off = face.accuracy();
        let mut records = Vec::new();
        let mut ends = Vec::new();
        for u in face.uses() {
            let ed = u.edge();
            vertices.push(u.start().id());
            edges.push(ed.id());
            records.extend(recorded(ed.accuracy()).map(|a| (ed.id(), a, ed)));
            for v in [ed.start(), ed.end()] {
                ends.extend(recorded(v.accuracy()).map(|a| (v.id(), a)));
            }
        }
        vertices.sort_unstable();
        vertices.dedup();
        edges.sort_unstable();
        edges.dedup();
        ends.retain(|&(_, a)| off.is_none_or(|b| a > b));
        ends.sort_unstable_by_key(|&(v, _)| v);
        ends.dedup_by_key(|&mut (v, _)| v);
        records.retain(|&(_, a, _)| off.is_none_or(|b| a > b));
        records.sort_unstable_by_key(|&(e, _, _)| e);
        records.dedup_by_key(|&mut (e, _, _)| e);
        // Widest first (ties by id), so the first one near decides and the narrower are
        // skipped. An edge is boxed only once it is wide.
        records.sort_by(|x, y| y.1.partial_cmp(&x.1).unwrap_or(core::cmp::Ordering::Equal));
        let wide_edges = records
            .into_iter()
            .map(|(e, a, ed)| (e, a, ed.bounding_box()))
            .collect();
        Self {
            vertices,
            edges,
            accuracy: face.rim_accuracy(),
            off_vertices: off,
            wide: ends,
            wide_edges,
            at: face.bounding_box(),
        }
    }

    /// The face's accuracy for an entity of the other operand: [`Parts::off_vertices`],
    /// widened to each wider edge's and vertex's record where `near` says the entity comes
    /// within that edge's or vertex's coincidence (the edges first, the cheaper test, widest
    /// first). Equal to [`Parts::accuracy`] for an entity near every wide entity, never
    /// past it.
    ///
    /// # Errors
    ///
    /// `near`'s.
    pub(crate) fn accuracy_by(
        &self,
        mut near: impl FnMut(Held<'_>, Accuracy) -> Result<bool, BooleanError>,
    ) -> Result<Option<Accuracy>, BooleanError> {
        let mut acc = self.off_vertices;
        let edges = self
            .wide_edges
            .iter()
            .map(|(_, a, b)| (Held::Edge(b.as_ref()), *a));
        let vertices = self.wide.iter().map(|&(v, a)| (Held::Vertex(v), a));
        for (held, a) in edges.chain(vertices) {
            if acc.is_some_and(|b| b >= a) {
                continue;
            }
            if near(held, a)? {
                acc = Some(a);
            }
        }
        Ok(acc)
    }

    /// Whether the face has a rim entity recorded past its pcurve bounds.
    pub(crate) fn has_wide(&self) -> bool {
        !self.wide.is_empty() || !self.wide_edges.is_empty()
    }

    /// The face's accuracy at the point `p` for a test at most `slack` from it: its
    /// pcurve bounds, widened to each wider edge whose box holds `p` within `slack` (an
    /// unboxed edge, everywhere). Its wider vertices are not read: the caller's own test
    /// at `p` reads them (as [`pair_accuracy`] reads the other face's).
    pub(crate) fn edges_at(&self, p: Point3, slack: f64) -> Option<Accuracy> {
        let mut acc = self.off_vertices;
        for &(_, a, ref b) in &self.wide_edges {
            if acc.is_some_and(|w| w >= a) {
                continue;
            }
            if b.as_ref().is_none_or(|b| b.contains_point(p, slack)) {
                acc = Some(a);
            }
        }
        acc
    }
}

/// The accuracies of A's face `fa` (its `pa`) and B's face `fb` (its `pb`) read where the
/// two meet ([`Parts::accuracy_by`]): a wider vertex of one counts where it lies within
/// coincidence of the other face (its foot not outside it), a wider edge where its box meets
/// the other face's (PF2329 S3; the cross check's pair reach, rulings 12-08). Read alike by
/// stage 4's face pairs and the classifier's sides along a section (PF1745).
///
/// # Errors
///
/// [`face_foot`]'s.
pub(crate) fn pair_accuracy(
    ops: Operands<'_>,
    faces: [(Face<'_>, &Parts); 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<Accuracy>; 2], BooleanError> {
    let mut out = [None; 2];
    let copies = rounding_of_copies(ops.size()).mm();
    for (i, side) in Side::BOTH.into_iter().enumerate() {
        let (Some(&(_, mine)), Some(&(other, theirs))) = (faces.get(i), faces.get(1 - i)) else {
            continue;
        };
        let acc = mine.accuracy_by(|held, a| {
            // An edge's box is grown by its own record and the resolution, the other
            // face's by its rim's: boxes apart (past the rounding of copies) are near
            // nothing. A face with no box is read in full.
            let v = match held {
                Held::Edge(eb) => return Ok(boxes_meet(eb, theirs.at.as_ref(), copies)),
                Held::Vertex(v) => v,
            };
            let Some(w) = ops.of(side).vertex(v) else {
                return Ok(false);
            };
            let p = w.point();
            let slack0 = a.length().mm() + rounding_of_copies(size_of(&[p])).mm();
            let reach = ops.coincidence(Some(a), theirs.edges_at(p, slack0));
            // The face's box holds the face and its rim, grown by its accuracy: a vertex
            // further than `reach` (and the rounding of copies, as `vf`) from it is near
            // neither, so the surface foot is not sought (SD136). A face with no box is
            // read in full.
            let slack = reach + rounding_of_copies(size_of(&[p])).mm();
            if theirs.at.is_some_and(|b| !b.contains_point(p, slack)) {
                return Ok(false);
            }
            near_face(other, side.other(), p, reach, budget, stop)
        })?;
        if let Some(slot) = out.get_mut(i) {
            *slot = acc;
        }
    }
    Ok(out)
}

/// The accuracy of `fside`'s face (its `parts`) for the other side's edge `e`
/// ([`Parts::accuracy_by`]): a wider vertex of the face counts where it lies within
/// coincidence of the edge, inside it ([`vertex_on_edge`]) or at an end vertex; a wider
/// edge of the face where its box meets `e`'s (PF2329 S3).
/// Read alike by stage 2's edge-face test and stage 4's lying pieces (whose samples read it
/// where they are, [`face_accuracy_by_place`]).
///
/// # Errors
///
/// [`vertex_on_edge`]'s.
pub(crate) fn face_accuracy_for_edge(
    ops: Operands<'_>,
    parts: &Parts,
    fside: Side,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Accuracy>, BooleanError> {
    if !parts.has_wide() {
        return Ok(parts.off_vertices);
    }
    let Some(ed) = ops.of(fside.other()).edge(e) else {
        return Ok(parts.accuracy);
    };
    let copies = rounding_of_copies(ops.size()).mm();
    let mut eb: Option<Option<Extent3d>> = None;
    parts.accuracy_by(|held, a| {
        // Both boxes are grown by their own records and the resolution.
        let v = match held {
            Held::Edge(fb) => {
                let eb = eb.get_or_insert_with(|| ed.bounding_box());
                return Ok(boxes_meet(fb, eb.as_ref(), copies));
            }
            Held::Vertex(v) => v,
        };
        vertex_counts_for_edge(ops, fside, v, a, ed, budget, stop)
    })
}

/// Whether `fside`'s wider vertex `v` (recording `a`) counts for the other side's edge `ed`
/// ([`face_accuracy_for_edge`]): it lies within coincidence of an end vertex of `ed`, or of
/// `ed` inside it ([`vertex_on_edge`]).
fn vertex_counts_for_edge(
    ops: Operands<'_>,
    fside: Side,
    v: VertexId,
    a: Accuracy,
    ed: Edge<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(w) = ops.of(fside).vertex(v) else {
        return Ok(false);
    };
    let at_end = ed.ends().iter().any(|&t| {
        ops.of(fside.other()).vertex(t).is_some_and(|x| {
            x.point().distance(w.point()) <= ops.coincidence(recorded(x.accuracy()), Some(a))
        })
    });
    Ok(at_end || vertex_on_edge(ops, fside, v, ed.id(), budget, stop)?.is_some())
}

/// [`face_accuracy_for_edge`] read where a point of the edge is: a record counts where it is
/// (research 98). `away` is the face's accuracy for the edge with its wider vertices left out;
/// each wider vertex that counts for the edge widens it only within its own ball, the
/// coincidence of its record and the edge's ([`ByPlace::at`]). Equal to
/// [`face_accuracy_for_edge`] in every vertex's ball that counts, never past it.
///
/// # Errors
///
/// [`vertex_on_edge`]'s.
pub(crate) fn face_accuracy_by_place(
    ops: Operands<'_>,
    parts: &Parts,
    fside: Side,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByPlace, BooleanError> {
    let Some(ed) = ops.of(fside.other()).edge(e) else {
        return Ok(ByPlace {
            away: parts.accuracy,
            edge: None,
            balls: Vec::new(),
        });
    };
    let edge = recorded(ed.accuracy());
    if !parts.has_wide() {
        return Ok(ByPlace {
            away: parts.off_vertices,
            edge,
            balls: Vec::new(),
        });
    }
    let copies = rounding_of_copies(ops.size()).mm();
    let eb = ed.bounding_box();
    let away = parts.accuracy_by(|held, _| match held {
        Held::Edge(fb) => Ok(boxes_meet(fb, eb.as_ref(), copies)),
        Held::Vertex(_) => Ok(false),
    })?;
    let mut balls = Vec::new();
    for &(v, a) in &parts.wide {
        if away.is_some_and(|w| w >= a) {
            continue;
        }
        if vertex_counts_for_edge(ops, fside, v, a, ed, budget, stop)?
            && let Some(w) = ops.of(fside).vertex(v)
        {
            balls.push((w.point(), a));
        }
    }
    Ok(ByPlace { away, edge, balls })
}

/// A face's accuracy for an edge of the other side, by where on the edge it is read
/// ([`face_accuracy_by_place`]).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ByPlace {
    /// Away from every ball.
    away: Option<Accuracy>,
    /// The edge's own record.
    edge: Option<Accuracy>,
    /// The wider vertices that count for the edge, each with its record.
    balls: Vec<(Point3, Accuracy)>,
}

impl ByPlace {
    /// The face's accuracy at `p`: [`ByPlace::away`], widened to each vertex whose ball (the
    /// coincidence of its record and the edge's) holds `p`.
    pub(crate) fn at(&self, ops: Operands<'_>, p: Point3) -> Option<Accuracy> {
        let mut acc = self.away;
        for &(w, a) in &self.balls {
            if acc.is_some_and(|b| b >= a) {
                continue;
            }
            if p.distance(w) <= ops.coincidence(Some(a), self.edge) {
                acc = Some(a);
            }
        }
        acc
    }

    /// The face's accuracy for the whole edge ([`face_accuracy_for_edge`]): the widest of
    /// [`ByPlace::away`] and every ball's record.
    pub(crate) fn widest(&self) -> Option<Accuracy> {
        self.balls.iter().fold(self.away, |w, &(_, a)| {
            if w.is_some_and(|w| w >= a) {
                w
            } else {
                Some(a)
            }
        })
    }

    /// The worse of the edge's own record and the face's accuracy at `p` ([`ByPlace::at`]):
    /// what a sample of the edge at `p` is read at.
    pub(crate) fn worst_at(&self, ops: Operands<'_>, p: Point3) -> Option<Accuracy> {
        let f = self.at(ops, p);
        if self.edge >= f { self.edge } else { f }
    }

    /// Whether `p` lies in the ball of a vertex that widens the face's accuracy past
    /// [`ByPlace::away`].
    pub(crate) fn in_ball(&self, ops: Operands<'_>, p: Point3) -> bool {
        self.at(ops, p) > self.away
    }
}

/// The faces the pairs name on each side, with their parts: built once, read by every
/// test and by the merge.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Touched([BTreeMap<FaceId, Parts>; 2], RimMemo);

/// Each plane pair's rims ([`crate::geom::rims`]) once read, by the pair's face of `a` and of
/// `b`: stage 2's band tests, stage 4's closed form and the merge's coincident corners all
/// read the same pair's rims, whose `within` is a planar subtraction (PF3261, PF3262).
/// A memo of what the operands decide, so no part of what [`Touched`] answers.
#[derive(Debug, Default)]
struct RimMemo(std::sync::Mutex<BTreeMap<(FaceId, FaceId), scx_ssi::analytic::Rims>>);

impl RimMemo {
    fn read(
        &self,
    ) -> std::sync::MutexGuard<'_, BTreeMap<(FaceId, FaceId), scx_ssi::analytic::Rims>> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

impl Clone for RimMemo {
    fn clone(&self) -> Self {
        Self(std::sync::Mutex::new(self.read().clone()))
    }
}

impl PartialEq for RimMemo {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl Touched {
    /// The rims of `own`, a face of `side`, and `other`, a face of the other side, in that
    /// order ([`crate::geom::rims`]), read once per pair for the whole operation.
    // perf: one map lookup per ask; the rims (two boundary walks, and where the pair may have
    // a band two planar subtractions) once per plane pair rather than at each of stage 2's
    // band tests, stage 4's closed form and the coincident corners.
    pub(crate) fn rims(
        &self,
        ops: Operands<'_>,
        side: Side,
        own: Face<'_>,
        other: Face<'_>,
    ) -> scx_ssi::analytic::Rims {
        let (a, b) = match side {
            Side::A => (own, other),
            Side::B => (other, own),
        };
        let key = (a.id(), b.id());
        let cached = self.1.read().get(&key).copied();
        let rims = cached.unwrap_or_else(|| {
            let r = crate::geom::rims([a, b], ops.a.resolution());
            self.1.read().insert(key, r);
            r
        });
        match side {
            Side::A => rims,
            Side::B => rims.swapped(),
        }
    }

    /// The faces of `pairs` and their parts.
    pub(crate) fn of(ops: Operands<'_>, pairs: &[(FaceId, FaceId)]) -> Self {
        let mut t = Self::default();
        let [pa, pb] = &mut t.0;
        for &(fa, fb) in pairs {
            if let Some(f) = ops.a.face(fa) {
                pa.entry(fa).or_insert_with(|| Parts::of(f));
            }
            if let Some(f) = ops.b.face(fb) {
                pb.entry(fb).or_insert_with(|| Parts::of(f));
            }
        }
        t
    }

    /// The faces `faces` of `side` and their parts, nothing on the other side: the faces a
    /// wire edge of the other side is tested against (PT60).
    pub(crate) fn of_side(ops: Operands<'_>, side: Side, faces: &[FaceId]) -> Self {
        let mut t = Self::default();
        let [pa, pb] = &mut t.0;
        let map = match side {
            Side::A => pa,
            Side::B => pb,
        };
        for &f in faces {
            if let Some(face) = ops.of(side).face(f) {
                map.entry(f).or_insert_with(|| Parts::of(face));
            }
        }
        t
    }

    /// The faces of `side`, in id order.
    pub(crate) const fn faces(&self, side: Side) -> &BTreeMap<FaceId, Parts> {
        let [pa, pb] = &self.0;
        match side {
            Side::A => pa,
            Side::B => pb,
        }
    }

    /// The parts of `face` of `side`; a face not touched has none.
    pub(crate) fn parts(&self, side: Side, face: FaceId) -> Option<&Parts> {
        self.faces(side).get(&face)
    }
}

/// An entity of one side, for the sweep.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Ent {
    Vertex(VertexId),
    Edge(EdgeId),
    Face(FaceId),
}

impl Ent {
    const fn dim(self) -> u8 {
        match self {
            Self::Vertex(_) => 0,
            Self::Edge(_) => 1,
            Self::Face(_) => 2,
        }
    }
}

/// An entity and its box: a vertex's is its point grown by its coincidence, an edge's
/// and a face's their own (grown by accuracy and resolution). Two entities within
/// coincidence of each other have boxes that meet.
#[derive(Debug, Clone, Copy)]
struct Boxed {
    side: Side,
    ent: Ent,
    at: Extent3d,
}

/// The touched faces of both sides and their edges and vertices, each once, with boxes.
fn boxed(ops: Operands<'_>, touched: &Touched) -> Vec<Boxed> {
    let mut out = Vec::new();
    for side in Side::BOTH {
        let body = ops.of(side);
        let faces = touched.faces(side);
        let mut vertices: Vec<VertexId> = faces.values().flat_map(|p| p.vertices.clone()).collect();
        let mut edges: Vec<EdgeId> = faces.values().flat_map(|p| p.edges.clone()).collect();
        vertices.sort_unstable();
        vertices.dedup();
        edges.sort_unstable();
        edges.dedup();
        let vb = vertices.into_iter().filter_map(|v| {
            let vx = body.vertex(v)?;
            let c = ops.coincidence(recorded(vx.accuracy()), None);
            let at = Extent3d::from_point(vx.point())?.expanded(c)?;
            Some(Boxed {
                side,
                ent: Ent::Vertex(v),
                at,
            })
        });
        out.extend(vb);
        out.extend(edges.into_iter().filter_map(|e| {
            Some(Boxed {
                side,
                ent: Ent::Edge(e),
                at: body.edge(e)?.bounding_box()?,
            })
        }));
        out.extend(faces.iter().filter_map(|(&f, p)| {
            Some(Boxed {
                side,
                ent: Ent::Face(f),
                at: p.at?,
            })
        }));
    }
    out
}

/// The test two entities of opposite sides whose boxes meet call for: a vertex against
/// anything, an edge against a face. Edge against edge is found by edge against face (at
/// a hit near the face's boundary); face against face is BO2's.
const fn candidate(p: Boxed, q: Boxed) -> Option<Candidate> {
    let (p, q) = if p.ent.dim() <= q.ent.dim() {
        (p, q)
    } else {
        (q, p)
    };
    match (p.ent, q.ent) {
        (Ent::Vertex(v), Ent::Vertex(w)) => Some(match p.side {
            Side::A => Candidate::Vv(v, w),
            Side::B => Candidate::Vv(w, v),
        }),
        (Ent::Vertex(v), Ent::Edge(e)) => Some(Candidate::Ve(p.side, v, e)),
        (Ent::Vertex(v), Ent::Face(f)) => Some(Candidate::Vf(p.side, v, f)),
        (Ent::Edge(e), Ent::Face(f)) => Some(Candidate::Ef(p.side, e, f)),
        _ => None,
    }
}

/// The candidates among the touched entities: every opposite-side pair whose boxes meet,
/// by a sweep along x, deduplicated and sorted.
fn candidates(ops: Operands<'_>, touched: &Touched) -> Vec<Candidate> {
    let mut items = boxed(ops, touched);
    items.sort_by(|p, q| {
        p.at.x_min()
            .total_cmp(&q.at.x_min())
            .then((p.side, p.ent).cmp(&(q.side, q.ent)))
    });
    let mut out = Vec::new();
    let mut active: [Vec<Boxed>; 2] = [Vec::new(), Vec::new()];
    for &it in &items {
        let [aa, ab] = &mut active;
        aa.retain(|j| j.at.x_max() >= it.at.x_min());
        ab.retain(|j| j.at.x_max() >= it.at.x_min());
        let (mine, theirs) = match it.side {
            Side::A => (aa, &*ab),
            Side::B => (ab, &*aa),
        };
        out.extend(
            theirs
                .iter()
                .filter(|j| !j.at.are_disjoint(&it.at, 0.0))
                .filter_map(|&j| candidate(it, j)),
        );
        mine.push(it);
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Stage 2 over `pairs` (from [`crate::pairs::face_pairs`]).
///
/// # Errors
///
/// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`]; a NURBS face or edge where
/// the operands meet is [`BooleanError::Unsupported`]; a surface's or boundary test's
/// failure on valid operands is [`BooleanError::Defect`].
pub(crate) fn interferences(
    ops: Operands<'_>,
    pairs: &[(FaceId, FaceId)],
    given: &Given,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, BooleanError> {
    let touched = Touched::of(ops, pairs);
    let mut found = Found::default();
    let mut readings = Readings::default();
    let mut run = |found: &mut Found| -> Result<(), BooleanError> {
        for c in candidates(ops, &touched) {
            stop.check()?;
            match c {
                Candidate::Vv(va, vb) => found.contacts.extend(vv(ops, va, vb)),
                Candidate::Ve(s, v, e) => found.contacts.extend(ve(ops, s, v, e, budget, stop)?),
                Candidate::Vf(s, v, f) => {
                    found
                        .contacts
                        .extend(vf(ops, &touched, s, v, f, sampling, budget, stop)?);
                }
                Candidate::Ef(s, e, f) => {
                    let (contacts, spans) = ef(
                        ops,
                        &touched,
                        given,
                        &mut readings,
                        sampling,
                        s,
                        e,
                        f,
                        budget,
                        stop,
                    )?;
                    found.contacts.extend(contacts);
                    found.spans.extend(spans);
                }
            }
        }
        let unnamed = unnamed_crossings(ops, &touched, found, budget, stop)?;
        found.contacts.extend(unnamed);
        let on_lying = touches_on_lying(ops, found, budget, stop)?;
        found.contacts.extend(on_lying);
        // PF3279: a crossing that is an end vertex's touch on the face is that vertex's.
        let held: BTreeSet<(Side, VertexId)> = found
            .contacts
            .iter()
            .flat_map(|c| {
                Side::BOTH
                    .into_iter()
                    .zip(c.members)
                    .filter_map(|(side, m)| match m.on {
                        On::Vertex(v) => Some((side, v)),
                        _ => None,
                    })
            })
            .collect();
        let mut touches = Vec::new();
        for (i, c) in found.contacts.iter().enumerate() {
            stop.check()?;
            let touch = crate::points::face_touch_of_vertex(
                ops,
                &touched,
                &found.contacts,
                &held,
                c,
                budget,
                stop,
            )?;
            touches.extend(touch.map(|t| (i, t)));
        }
        // rod-review-4 item 3: a crossing stage 3 merges into its vertex anyway is no reading
        // (nothing is cut, so nothing is removed or warned)
        if !touches.is_empty() {
            let absorbed =
                crate::points::absorbed_by_vertex(ops, &found.contacts, &touches, budget, stop)?;
            touches = touches
                .into_iter()
                .zip(absorbed)
                .filter(|&(_, a)| !a)
                .map(|(t, _)| t)
                .collect();
        }
        let gone: BTreeSet<usize> = touches.iter().map(|&(i, _)| i).collect();
        found.touches.extend(touches.into_iter().map(|(_, t)| t));
        let mut i = 0_usize;
        found.contacts.retain(|_| {
            let kept = !gone.contains(&i);
            i += 1;
            kept
        });
        Ok(())
    };
    if let Err(e) = run(&mut found) {
        // the work past a sampled range is not bounded by what the stages read of it: the
        // call is refused at that edge, as it was before the range answered (80 `BO23m`)
        return Err(match (e, found.spans.iter().find(|s| s.ranged)) {
            (BooleanError::Exhausted { .. }, Some(s)) => {
                crate::geom::nurbs_at(s.edge, s.side, NurbsSite::Ranged)
            }
            (e, _) => e,
        });
    }
    found.touched = touched;
    found.readings = readings;
    Ok(found)
}

/// A touch of an edge on a face within coincidence of another edge of the same side lying on
/// that face (PF4608): the touch is on that edge too, as the pin classifies the point against
/// its own body's topology (`IIREdgeBrep`, an `Edge` point within the edge's tolerance) and
/// splits the edge there. A tangent hit of `e` (side `s`) inside face `f` (the other side)
/// within coincidence of a stage-2 span of `g` (side `s`, `g` not `e`) on `f` adds a touching
/// contact of `g`, at the hit's foot on it, with `f`; stage 3 merges it with the hit, so `g`'s
/// lying piece is cut at the touch and the touch is on the kept pieces' boundary. A pocket's
/// chamfer edge rising to the rim it is chamfered up to, `6.5e-7` under the band the rim lies
/// on: the touch on the band was on the chamfer edge alone, inside the rim's lying piece, and
/// the build refused it as no lone point (`NonManifold`).
///
/// perf: a pass over the tangent edge-face contacts; per such contact, one foot per span of its
/// side on its face.
fn touches_on_lying(
    ops: Operands<'_>,
    found: &Found,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let mut out = Vec::new();
    for c in found.contacts.iter().filter(|c| c.tangent) {
        for (side, [mine, theirs]) in [
            (Side::A, c.members),
            (Side::B, [c.members[1], c.members[0]]),
        ] {
            let (On::Edge { edge: e, .. }, On::Face { face: f, .. }) = (mine.on, theirs.on) else {
                continue;
            };
            let Some(ed) = ops.of(side).edge(e) else {
                continue;
            };
            for s in found
                .spans
                .iter()
                .filter(|s| s.side == side && s.face == f && s.edge != e)
            {
                stop.check()?;
                let Some(gd) = ops.of(side).edge(s.edge) else {
                    continue;
                };
                let reach = ops.coincidence(recorded(gd.accuracy()), recorded(ed.accuracy()));
                let Some(foot) = edge_foot(gd, side, mine.point, reach, budget, stop)? else {
                    continue;
                };
                if foot.distance > reach || !(s.t.min() <= foot.t && foot.t <= s.t.max()) {
                    continue;
                }
                let on = Member {
                    on: On::Edge {
                        edge: s.edge,
                        t: foot.t,
                    },
                    point: foot.point,
                };
                out.push(Contact::of(side, on, theirs, reach, true).owing(foot.owed, side, s.edge));
            }
        }
    }
    Ok(out)
}

/// The crossings no edge-face hit names (PF1876): an edge `e` lying on a face `f` of the other
/// side over a span whose end is on `f`'s boundary inside a boundary edge `g`, where `g` lies
/// along every face of `e` there and `e` along every face of `g`. Two pairs of coplanar faces,
/// each pair's common edge crossing the other's (the seams between two welds' square and
/// tapered bottoms in one floor): every face of either edge holds the other edge, so neither
/// edge crosses a face and no hit is made, though the two edges cross. Each such end is an
/// edge-edge contact of `e` and `g`, as a hit near the boundary makes in [`ef`], unless a
/// contact of the two names that place already. Anywhere an edge has a face no span of the
/// other side lies on, the edge-face test of that face names the crossing, and nothing is
/// added.
///
/// A span with an end near no boundary entity (PF2074 (2)) may run on past a crossing at a
/// small angle, over the band where the two edges are within reach: its edge's crossings
/// with each boundary edge `g` of the face that lies along the edge's faces are searched by
/// [`band_crossings`].
fn unnamed_crossings(
    ops: Operands<'_>,
    touched: &Touched,
    found: &Found,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let mut out: Vec<Contact> = Vec::new();
    // perf: a pass over the spans; boundary feet only at the ends of an edge whose every face
    // holds a span of the other side; one crossing search (`band_crossings`) per boundary edge
    // of the face where such an end is near none of it (PF2074)
    let lain: BTreeSet<(Side, FaceId)> = found
        .spans
        .iter()
        .map(|s| (s.side.other(), s.face))
        .collect();
    let all_lain = |side: Side, edge: EdgeId| {
        ops.of(side).edge(edge).is_some_and(|ed| {
            ed.fins().len() > 0 && ed.fins().all(|fin| lain.contains(&(side, fin.face)))
        })
    };
    // Whether `edge` of `side` (its point `at` at parameter `t`) lies on every face of
    // `other` (of the other side) by a span of stage 2 holding `t`, or ending within `reach`.
    let along_all = |side: Side, edge: EdgeId, t: f64, at: Point3, other: EdgeId, reach: f64| {
        let (Some(ed), Some(og)) = (ops.of(side).edge(edge), ops.of(side.other()).edge(other))
        else {
            return false;
        };
        let EdgeShape::Curve { curve, .. } = ed.shape() else {
            return false;
        };
        og.fins().len() > 0
            && og.fins().all(|fin| {
                found.spans.iter().any(|s| {
                    s.side == side
                        && s.edge == edge
                        && s.face == fin.face
                        && ((s.t.min() <= t && t <= s.t.max())
                            || [s.t.min(), s.t.max()]
                                .into_iter()
                                .any(|x| curve.point(x).distance(at) <= reach))
                })
            })
    };
    for s in &found.spans {
        stop.check()?;
        if !all_lain(s.side, s.edge) {
            continue;
        }
        let fside = s.side.other();
        let Some(ed) = ops.of(s.side).edge(s.edge) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = ed.shape() else {
            continue;
        };
        let acc = recorded(ed.accuracy());
        let coincidence = ops.coincidence(acc, None);
        let mut loose = false;
        for end in [s.t.min(), s.t.max()] {
            let p = curve.point(end);
            // an end of the edge is its vertex's
            if [interval.min(), interval.max()]
                .into_iter()
                .any(|x| curve.point(x).distance(p) <= coincidence)
            {
                continue;
            }
            let near = match boundary_near(ops, touched, fside, s.face, p, acc, None, budget, stop)?
            {
                Near::Edges(near) => near,
                Near::Clear => {
                    loose = true;
                    continue;
                }
                Near::Vertex(..) => continue,
            };
            for (g, t2, foot, r, owed) in near {
                if !all_lain(fside, g)
                    || !along_all(fside, g, t2, foot, s.edge, r)
                    || !along_all(s.side, s.edge, end, p, g, r)
                {
                    continue;
                }
                let named = found.contacts.iter().chain(&out).any(|c| {
                    let [ma, mb] = c.members;
                    let (mine, theirs) = match s.side {
                        Side::A => (ma, mb),
                        Side::B => (mb, ma),
                    };
                    matches!(mine.on, On::Edge { edge, .. } if edge == s.edge)
                        && matches!(theirs.on, On::Edge { edge, .. } if edge == g)
                        && c.mid().distance(p) <= r
                });
                if named {
                    continue;
                }
                let held: Vec<&Contact> = found.contacts.iter().chain(&out).collect();
                if crate::points::touch_of_vertex(
                    ops,
                    &held,
                    s.side,
                    s.edge,
                    (g, t2),
                    r,
                    budget,
                    stop,
                )? {
                    continue;
                }
                out.push(
                    Contact::of(
                        s.side,
                        Member {
                            on: On::Edge {
                                edge: s.edge,
                                t: end,
                            },
                            point: p,
                        },
                        Member {
                            on: On::Edge { edge: g, t: t2 },
                            point: foot,
                        },
                        r,
                        false,
                    )
                    .owing(owed, fside, g),
                );
            }
        }
        if loose {
            let edges: &[EdgeId] = match touched.parts(fside, s.face) {
                Some(parts) => &parts.edges,
                None => &[],
            };
            for &g in edges.iter().filter(|&&g| all_lain(fside, g)) {
                let made = band_crossings(ops, found, &out, s, g, &along_all, budget, stop)?;
                out.extend(made);
            }
        }
    }
    Ok(out)
}

/// The crossings of edge `s.edge` (over the span `s`) with `g`, a boundary edge of the span's
/// face, where both lie on one plane within their coincidence and cross at so small an angle
/// that the span runs on past the crossing for the band where the two are within reach of
/// each other (PF2074 (2), the cubic strip w 3 h 1 r 3: W's top rail crosses the body's
/// inner top edge at about 3e-4 rad, and the span of either on the other's faces ends where
/// the band ends, at the reach from the other edge, so [`boundary_near`] finds no edge there
/// and no contact names the crossing).
///
/// The view is the normal of a plane face of one edge that the other lies on by a span: the
/// two edges meet where they meet seen along it (`PairEquations::Crossing`). The search runs
/// first to the edges' coincidence `r`, which answers the band as a stretch:
/// - a stretch or a point that is part of a touch at a vertex of either edge (the piece of one
///   edge from it to the vertex within reach of the other, [`crate::points::touch_of_vertex`])
///   is that vertex's, as is a point within reach of an end;
/// - a stretch whose two ends lie on one side of the other edge in the plane is a touch, and
///   no contact is made; the sides are the signs of `(g′ × (e − g))·n`, evaluated in interval
///   arithmetic, so each is certified;
/// - a stretch whose ends lie on opposite sides holds a crossing. It is found by the same
///   search over the stretch's ranges to the rounding of copies, which must answer exactly
///   one point, proved the only one there by the Krawczyk test: the crossing, a contact of
///   the two edges with reach `r` where its two points are within `r`;
/// - an end side that is not certified, a stretch with more than one crossing or none
///   proved, an unproved point, or a search that fails: undecided, and no contact is made
///   there, as before this search ran. A loose span that needed the crossing is still
///   reported by the later checks.
///
/// Two lines are not searched: where they meet is closed form, and stage 2 places it. A
/// NURBS curve whose control points all lie on the line through its ends within the
/// rounding of copies (`Curve::line_within`: straight as far as the kernel can tell, as a
/// degree 1 curve of two points or a cubic recorded along a line) is a line here too. Two
/// such collinear edges meet all along their overlap, where the exact curves differ by
/// rounding only, so the search halved that whole run down to the coincidence and did not
/// end (`t_booleans` wedges less the grooved target, two degree 1 edges of one line; the
/// pin test of one weld's beads, a line edge of the tee along a straight cubic edge of the
/// bead over 6 mm).
///
/// Two circles that are one circle within the rounding of copies over the ranges searched
/// ([`one_circle`]) are not searched either, for the same reason: they meet all along their
/// overlap, a line of answers up to rounding, so no crossing there is isolated. Every answer
/// is then part of that band: a stretch or point ending at an end of `g`'s arc, which is
/// `g`'s vertex; or, where `g`'s arc covers the whole span, a stretch whose ends lie on
/// `g` up to rounding, whose sides are no crossing (the refining search over one circle
/// answers a stretch again, never one proved point). No contact can come of it, and the
/// search was costly on a long overlap (`ladder/02-booleans/025-flush-chord-layers-joined`:
/// two layered discs whose rims are arcs of one circle of radius 37, four searches of 12 to
/// 17 ms each, all answered by `g`'s vertices; SD283).
///
/// Every boundary edge that the premise of [`unnamed_crossings`] holds for is tried, so there
/// is no nearest edge to choose and no tie. No distance is compared but the coincidence.
/// Decided up front: the second search refines the stretch the first answered, and runs only
/// where the first found a crossing; nothing is tried again after an undecided stretch.
#[allow(clippy::too_many_arguments)]
fn band_crossings(
    ops: Operands<'_>,
    found: &Found,
    out: &[Contact],
    s: &Span,
    g: EdgeId,
    along_all: &dyn Fn(Side, EdgeId, f64, Point3, EdgeId, f64) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Contact>, BooleanError> {
    let (side, fside, e) = (s.side, s.side.other(), s.edge);
    let (Some(ee), Some(ge)) = (ops.of(side).edge(e), ops.of(fside).edge(g)) else {
        return Ok(Vec::new());
    };
    let (
        EdgeShape::Curve {
            curve: ec,
            interval: ei,
        },
        EdgeShape::Curve {
            curve: gc,
            interval: gi,
        },
    ) = (ee.shape(), ge.shape())
    else {
        return Ok(Vec::new());
    };
    let straight = rounding_of_copies(ops.size()).mm();
    if ec.line_within(*ei, straight).is_some() && gc.line_within(*gi, straight).is_some() {
        return Ok(Vec::new());
    }
    if let (Curve::Circle(a), Curve::Circle(b)) = (ec, gc)
        && one_circle(a, s.t, b, *gi, straight)
    {
        return Ok(Vec::new());
    }
    // the plane both edges lie on: a plane face of one edge the other lies on by a span
    let on_plane = |me: Side, edge: Edge<'_>, other: EdgeId| {
        edge.fins().find_map(|fin| {
            let fc = ops.of(me).face(fin.face)?;
            let Surface::Plane(pl) = fc.surface() else {
                return None;
            };
            found
                .spans
                .iter()
                .any(|x| x.side == me.other() && x.edge == other && x.face == fin.face)
                .then(|| *pl.frame().z())
        })
    };
    let Some(n) = on_plane(side, ee, g).or_else(|| on_plane(fside, ge, e)) else {
        return Ok(Vec::new());
    };
    let r = ops.coincidence(recorded(ee.accuracy()), recorded(ge.accuracy()));
    let search = |over: [Extent1d; 2], tol: f64, budget: &mut Budget| {
        ec.pair_zeros(
            over[0],
            gc,
            over[1],
            PairEquations::Crossing { view: n },
            tol,
            budget,
            stop,
        )
        .or_else(|x| match x {
            PropertyError::Exhausted(x) => Err(BooleanError::of_budget(x)),
            PropertyError::Stopped => Err(BooleanError::Cancelled),
            _ => Ok(Vec::new()),
        })
    };
    // the side of `g` (in the plane) that `e(t)` lies on, certified, or `None`
    let side_of = |[t, u]: [f64; 2]| -> Option<bool> {
        let p = ec.point_over(Ivl::from(t));
        let jet = gc.jet_over::<Ivl, 1>(Ivl::from(u), Approach::Above);
        let sigma = jet.d[0].cross(p - jet.point).dot(n.map(Ivl::from));
        if sigma.lo > 0.0 {
            Some(true)
        } else if sigma.hi < 0.0 {
            Some(false)
        } else {
            None
        }
    };
    let mut made: Vec<Contact> = Vec::new();
    for z in search([s.t, *gi], r, budget)? {
        stop.check()?;
        let ends = [Some(z.at), z.to].into_iter().flatten();
        let held: Vec<&Contact> = found.contacts.iter().chain(out).chain(&made).collect();
        let mut vertex = false;
        for [t, u] in ends.clone() {
            let (pe, pg) = (ec.point(t), gc.point(u));
            vertex = vertex
                || [ei.min(), ei.max()]
                    .into_iter()
                    .any(|x| ec.point(x).distance(pe) <= r)
                || [gi.min(), gi.max()]
                    .into_iter()
                    .any(|x| gc.point(x).distance(pg) <= r)
                || crate::points::touch_of_vertex(ops, &held, side, e, (g, u), r, budget, stop)?
                || crate::points::touch_of_vertex(ops, &held, fside, g, (e, t), r, budget, stop)?;
            if vertex {
                break;
            }
        }
        if vertex {
            continue;
        }
        let [t, u] = match z.to {
            None if z.proved => z.at,
            None => continue,
            Some(to) => match (side_of(z.at), side_of(to)) {
                (Some(a), Some(b)) if a == b => continue,
                (Some(_), Some(_)) => {
                    match search(z.within, rounding_of_copies(ops.size()).mm(), budget)?[..] {
                        [one] if one.proved && one.to.is_none() => one.at,
                        _ => continue,
                    }
                }
                _ => continue,
            },
        };
        let (pe, pg) = (ec.point(t), gc.point(u));
        if pe.distance(pg) > r
            || !along_all(fside, g, u, pg, e, r)
            || !along_all(side, e, t, pe, g, r)
        {
            continue;
        }
        let named = found.contacts.iter().chain(out).chain(&made).any(|c| {
            let [ma, mb] = c.members;
            let (mine, theirs) = match side {
                Side::A => (ma, mb),
                Side::B => (mb, ma),
            };
            matches!(mine.on, On::Edge { edge, .. } if edge == e)
                && matches!(theirs.on, On::Edge { edge, .. } if edge == g)
                && c.mid().distance(pe) <= r
        });
        if named {
            continue;
        }
        made.push(Contact::of(
            side,
            Member {
                on: On::Edge { edge: e, t },
                point: pe,
            },
            Member {
                on: On::Edge { edge: g, t: u },
                point: pg,
            },
            r,
            false,
        ));
    }
    Ok(made)
}

/// The parameters where the wire edge `e` of `side`, which no face of its body uses, meets
/// the other operand: each place it meets a face, an edge or a vertex of a face of the other
/// within coincidence, and the ends of each stretch where it lies on a face (PT60; the pin's
/// `sm_IntersectWireLaminaEdges`, `topology_intersector/p1.rs`). Sorted, each once. The tests
/// are the stage 2 tests of an edge of a face pair, so a wire is cut where a face edge would be.
///
/// # Errors
///
/// As [`interferences`].
pub(crate) fn wire_cuts(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, BooleanError> {
    let Some(ed) = ops.of(side).edge(e) else {
        return Ok(Vec::new());
    };
    let Some(eb) = ed.bounding_box() else {
        return Ok(Vec::new());
    };
    let reach = ops.coincidence(recorded(ed.accuracy()), None);
    let other = side.other();
    let faces: Vec<FaceId> = ops
        .of(other)
        .faces_meeting(eb.expanded(reach).unwrap_or(eb))
        .map(Face::id)
        .collect();
    let touched = Touched::of_side(ops, other, &faces);
    let at = |c: &Contact| {
        let [ma, mb] = &c.members;
        match (match side {
            Side::A => ma,
            Side::B => mb,
        })
        .on
        {
            On::Edge { edge, t } if edge == e => Some(t),
            _ => None,
        }
    };
    let mut ts: Vec<f64> = Vec::new();
    let mut readings = Readings::default();
    for &f in &faces {
        stop.check()?;
        let (contacts, spans) = ef(
            ops,
            &touched,
            &Given::NONE,
            &mut readings,
            &mut Sampling::new(Proofs::Prove),
            side,
            e,
            f,
            budget,
            stop,
        )?;
        ts.extend(contacts.iter().filter_map(at));
        for s in spans {
            ts.extend([s.t.min(), s.t.max()]);
        }
    }
    let vertices: BTreeSet<VertexId> = touched
        .faces(other)
        .values()
        .flat_map(|p| p.vertices.iter().copied())
        .collect();
    for v in vertices {
        stop.check()?;
        if let Some(c) = ve(ops, other, v, e, budget, stop)? {
            ts.extend(at(&c));
        }
    }
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    Ok(ts)
}

/// PF605 step 1: where `d` (the distances of one run's ends, each measured once) are the
/// same gap read at several points, rounded each its own way: they spread by no more than
/// the rounding of copies at the run's size. The run is then within coincidence `reach` as
/// a whole when any end reads within it, as a tie within that rounding counts as touching
/// (the pin builds every tie: 88 "PF605, the design to start from"). `None` where the ends
/// spread wider: the edge is not parallel to what it is measured against, and each pair
/// keeps its own measure.
fn run_within(d: &[f64], size: f64, reach: f64) -> Option<bool> {
    let (lo, hi) = d
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
            (lo.min(x), hi.max(x))
        });
    // written so that a NaN distance reads no run
    (hi - lo <= rounding_of_copies(size).mm()).then_some(lo <= reach)
}

/// The largest coordinate of `ps`.
pub(crate) fn size_of(ps: &[Point3]) -> f64 {
    ps.iter()
        .flat_map(|p| [p.x, p.y, p.z])
        .fold(0.0, |m: f64, x| m.max(x.abs()))
}

/// The ends of a straight edge: its line and the points at its interval's ends.
fn line_ends(ed: Edge<'_>) -> Option<(&Line, [Point3; 2])> {
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = ed.shape()
    else {
        return None;
    };
    Some((l, [l.point(interval.min()), l.point(interval.max())]))
}

/// The distance of `p` from the whole line `l`.
fn off_line(l: &Line, p: Point3) -> f64 {
    let d = l.direction();
    (p - l.origin()).cross(d).length() / d.length()
}

/// The reads of the pair of straight edges `e` of `side` and `g` of the other: each edge's
/// ends against the other's line, the ends themselves, and the pair's coincidence. `None`
/// where either is not straight.
fn line_reads(
    ops: Operands<'_>,
    side: Side,
    e: EdgeId,
    g: EdgeId,
) -> Option<([f64; 4], [Point3; 4], f64)> {
    let (ed, gd) = (ops.of(side).edge(e)?, ops.of(side.other()).edge(g)?);
    let ((l, [p, q]), (m, [r, s])) = (line_ends(ed)?, line_ends(gd)?);
    let reach = ops.coincidence(recorded(ed.accuracy()), recorded(gd.accuracy()));
    Some((
        [
            off_line(m, p),
            off_line(m, q),
            off_line(l, r),
            off_line(l, s),
        ],
        [p, q, r, s],
        reach,
    ))
}

/// PF605 step 1: whether the straight edge `e` of `side` and the straight edge `g` of the
/// other run along each other within coincidence, the verdict taken once over the whole run
/// and passed to the vertices at its ends: a vertex reads it in [`vertex_on_edge`] and
/// [`vv`]. One gap is read by every run that meets this one end to end with the same gap
/// (the edges of two parallel faces' rims, each pair of edges a rounding apart from the
/// next): the runs joined at their ends whose reads, with this one's, spread no wider than
/// the rounding of copies. They are one run, and one verdict ([`run_within`]) over all of
/// their reads, so no corner of it answers apart from another.
fn line_run(ops: Operands<'_>, side: Side, e: EdgeId, g: EdgeId) -> bool {
    let Some((d, pts, reach)) = line_reads(ops, side, e, g) else {
        return false;
    };
    let (mut reads, mut at) = (d.to_vec(), pts.to_vec());
    if run_within(&reads, size_of(&at), reach).is_none() {
        return false;
    }
    let ends = |s: Side, x: EdgeId| -> Vec<EdgeId> {
        let body = ops.of(s);
        body.edge(x).map_or_else(Vec::new, |ed| {
            ed.ends()
                .into_iter()
                .filter_map(|v| body.vertex(v))
                .flat_map(|v| v.edges().map(Edge::id))
                .collect()
        })
    };
    let mut seen = BTreeSet::from([(e, g)]);
    let mut next = vec![(e, g)];
    while let Some((x, y)) = next.pop() {
        let other = ends(side.other(), y);
        for x2 in ends(side, x) {
            for &y2 in &other {
                if !seen.insert((x2, y2)) {
                    continue;
                }
                let Some((d2, p2, _)) = line_reads(ops, side, x2, y2) else {
                    continue;
                };
                let (mut r, mut a) = (reads.clone(), at.clone());
                r.extend(d2);
                a.extend(p2);
                if run_within(&r, size_of(&a), reach).is_some() {
                    (reads, at) = (r, a);
                    next.push((x2, y2));
                }
            }
        }
    }
    run_within(&reads, size_of(&at), reach) == Some(true)
}

/// PF605 step 1: whether the straight edge `e` of `side` runs along the plane of the other
/// side's face `f` within coincidence, the verdict taken once over the whole edge (both
/// ends against the plane, [`run_within`]) and passed to its end vertices ([`vf`]).
fn plane_run(ops: Operands<'_>, side: Side, e: EdgeId, f: FaceId) -> bool {
    let (Some(ed), Some(fc)) = (ops.of(side).edge(e), ops.of(side.other()).face(f)) else {
        return false;
    };
    let (Some((_, [p, q])), Surface::Plane(pl)) = (line_ends(ed), fc.surface()) else {
        return false;
    };
    let (o, n) = (pl.frame().origin(), pl.frame().z());
    let reach = ops.coincidence(recorded(ed.accuracy()), fc.accuracy());
    let d = [(p - o).dot(*n).abs(), (q - o).dot(*n).abs()];
    run_within(&d, size_of(&[p, q, o]), reach) == Some(true)
}

/// PF605 step 1: the gap of the straight `line` over `interval` from the plane `surface`,
/// where the earlier stages matched the line to the plane and it is one run: its ends and
/// `miss` (the same gap read once more, by the pcurve writer's sample) spread no wider than
/// the rounding of copies, and the nearest is within `reach` by no more than that rounding,
/// a tie the contact stage counted as touching ([`run_within`]). The gap is the farthest of
/// the three reads. `None` for another surface, or a line that is not such a run.
pub(crate) fn plane_run_gap(
    line: &Line,
    interval: &Extent1d,
    surface: &Surface,
    miss: f64,
    reach: f64,
) -> Option<f64> {
    let Surface::Plane(pl) = surface else {
        return None;
    };
    let (p, q) = (line.point(interval.min()), line.point(interval.max()));
    let (o, n) = (pl.frame().origin(), pl.frame().z());
    let d = [(p - o).dot(*n).abs(), (q - o).dot(*n).abs(), miss];
    let rounding = rounding_of_copies(size_of(&[p, q, o])).mm();
    (run_within(&d, size_of(&[p, q, o]), reach + rounding) == Some(true))
        .then(|| d.into_iter().fold(0.0, f64::max))
}

/// Whether an edge at the vertex `v` of `side` runs along `theirs` (a straight run, as
/// `run` decides it for that edge).
fn at_run(ops: Operands<'_>, side: Side, v: VertexId, run: impl Fn(EdgeId) -> bool) -> bool {
    ops.of(side)
        .vertex(v)
        .is_some_and(|vx| vx.edges().any(|e| run(e.id())))
}

/// Whether `p` stands off a cone face that the line edge `ed` (of `side`) bounds by a radii
/// gap past `reach`: its distance from the cone's axis differs from the cone's radius at its
/// height (either nappe) by more than the reach and the rounding of copies.
fn off_cone_ruling(ops: Operands<'_>, side: Side, ed: Edge<'_>, p: Point3, reach: f64) -> bool {
    if !matches!(
        ed.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    ) {
        return false;
    }
    let rounding = rounding_of_copies(size_of(&[p])).mm();
    ed.fins().any(|fin| {
        let Some(face) = ops.of(side).face(fin.face) else {
            return false;
        };
        let Surface::Cone(n) = face.surface() else {
            return false;
        };
        let o = n.frame().origin();
        let z = *n.frame().z() * n.sense().sign();
        let h = (p - o).dot(z);
        let radial = ((p - o) - z * h).length();
        let rho = (n.radius().mm() + n.slope() * h).abs();
        (radial - rho).abs() > reach + rounding
    })
}

/// A vertex of `a` against a vertex of `b`: a distance, no work charged.
fn vv(ops: Operands<'_>, va: VertexId, vb: VertexId) -> Option<Contact> {
    let (p, q) = (ops.a.vertex(va)?, ops.b.vertex(vb)?);
    let reach = ops.coincidence(recorded(p.accuracy()), recorded(q.accuracy()));
    let d = p.point().distance(q.point());
    // PF605 step 1: two ends of a run, apart across it (not along it), read its verdict,
    // within the rounding of copies
    let rounding = rounding_of_copies(size_of(&[p.point(), q.point()])).mm();
    let across = |e: EdgeId| {
        ops.a.edge(e).and_then(line_ends).is_some_and(|(l, _)| {
            let dir = l.direction();
            ((q.point() - p.point()).dot(dir) / dir.length()).abs() <= rounding
        })
    };
    let on = d <= reach
        || (d <= reach + rounding
            && at_run(ops, Side::A, va, |e| {
                across(e) && q.edges().any(|g| line_run(ops, Side::A, e, g.id()))
            }));
    on.then(|| {
        Contact::of(
            Side::A,
            Member {
                on: On::Vertex(va),
                point: p.point(),
            },
            Member {
                on: On::Vertex(vb),
                point: q.point(),
            },
            reach,
            false,
        )
    })
}

/// Whether the vertex `mine` of `side` and the vertex `theirs` of the other coincide ([`vv`]).
fn meet(ops: Operands<'_>, side: Side, mine: VertexId, theirs: VertexId) -> bool {
    let (va, vb) = match side {
        Side::A => (mine, theirs),
        Side::B => (theirs, mine),
    };
    vv(ops, va, vb).is_some()
}

/// PF605: the one verdict on the pair of `side`'s vertex `v` and the other's edge `e`: the
/// edge's foot and the coincidence distance where the vertex is on the edge, else `None`.
/// Every stage that asks whether that vertex is on that edge reads this answer (the vertex
/// test [`ve`], and [`boundary_near`] at a point that is the vertex), so none measures the
/// pair again from a point of its own a rounding away.
fn vertex_on_edge(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(EdgeFoot, f64)>, BooleanError> {
    let (Some(vx), Some(ed)) = (ops.of(side).vertex(v), ops.of(side.other()).edge(e)) else {
        return Ok(None);
    };
    let p = vx.point();
    let reach = ops.coincidence(recorded(vx.accuracy()), recorded(ed.accuracy()));
    let slack = reach + rounding_of_copies(size_of(&[p])).mm();
    if !ed
        .bounding_box()
        .is_some_and(|b| b.contains_point(p, slack))
    {
        return Ok(None);
    }
    // PF605 step 1: a vertex at the end of a straight run along the edge reads the run's
    // verdict, so both ends of the run answer alike.
    let run = || at_run(ops, side, v, |x| line_run(ops, side, x, e));
    // On a curved NURBS edge the vertex is placed through the edge's foot, as the pin's
    // `drop_point` does, and the contact owes `NurbsEdgeFoot` for it.
    let Some(foot) = edge_foot(ed, side.other(), p, reach, budget, stop)?
        .filter(|f| f.distance <= reach || (f.distance <= slack && run()))
    else {
        return Ok(None);
    };
    // PF5236: against a ruling of a cone (a line edge of a cone face), a vertex is on the edge
    // only where its radius at its height is the cone's within the reach: the radii gap that
    // tells two coaxial cones apart (the pin's `coaxial_cones_agree`) and a rim or ruling off
    // a cone (`scx_surface::intersect_curve`). An inner cone's base corner a radii gap past
    // the resolution from the outer one's is not cut into the outer seam, though it stands
    // `w cos a` from it; the pin builds the wall between them whole.
    if off_cone_ruling(ops, side.other(), ed, p, reach) {
        return Ok(None);
    }
    // PF2882: a sphere's pole apart from a face the edge lies on is apart from the edge.
    for fin in ed.fins() {
        if let Some(g) = ops.of(side.other()).face(fin.face)
            && pole_apart(ops, side, v, g, None, reach, budget, stop)?
        {
            return Ok(None);
        }
    }
    Ok(Some((foot, reach)))
}

/// A vertex of `side` against an edge of the other: the edge's foot, inside the edge.
fn ve(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    let Some(vx) = ops.of(side).vertex(v) else {
        return Ok(None);
    };
    let p = vx.point();
    let Some((
        EdgeFoot {
            t,
            point: foot,
            owed,
            ..
        },
        reach,
    )) = vertex_on_edge(ops, side, v, e, budget, stop)?
    else {
        return Ok(None);
    };
    Ok(Some({
        Contact::of(
            side,
            Member {
                on: On::Vertex(v),
                point: p,
            },
            Member {
                on: On::Edge { edge: e, t },
                point: foot,
            },
            reach,
            false,
        )
        .owing(owed, side.other(), e)
    }))
}

/// A vertex of `side` against a face of the other: the face's foot, inside the face. A
/// foot `Near` the boundary is left to the vertex-vertex and vertex-edge tests, which
/// must then find a boundary entity within coincidence. On a NURBS face the foot is the
/// decision site [`DecisionSite::SurfaceFoot`] ([`Sampling`]).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn vf(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    v: VertexId,
    f: FaceId,
    sampling: &mut Sampling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    let (Some(vx), Some(fc), Some(parts)) = (
        ops.of(side).vertex(v),
        ops.of(side.other()).face(f),
        touched.parts(side.other(), f),
    ) else {
        return Ok(None);
    };
    let p = vx.point();
    let acc = recorded(vx.accuracy());
    // PF1745: a wider vertex of the face holds it only within its coincidence of `p`.
    // PF2329 S3: a wider edge only where its box holds `p` within the vertex's record.
    let copies = rounding_of_copies(size_of(&[p])).mm();
    let face_acc = parts.accuracy_by(|held, a| {
        Ok(match held {
            Held::Edge(b) => {
                let slack = acc.map_or(0.0, |x| x.length().mm()) + copies;
                b.is_none_or(|b| b.contains_point(p, slack))
            }
            Held::Vertex(w) => ops
                .of(side.other())
                .vertex(w)
                .is_some_and(|w| w.point().distance(p) <= ops.coincidence(acc, Some(a))),
        })
    })?;
    let reach = ops.coincidence(acc, face_acc);
    let slack = reach + rounding_of_copies(size_of(&[p])).mm();
    if !parts.at.is_some_and(|b| b.contains_point(p, slack)) {
        return Ok(None);
    }
    let about = || {
        let mut at = vec![(side.other(), f)];
        at.extend(vx.edges().flat_map(Edge::fins).map(|fin| (side, fin.face)));
        at.sort();
        at.dedup();
        at
    };
    // A route chosen up front, never a retry: every kind but NURBS answers by its closed
    // form or the certified search alike.
    let nurbs = matches!(fc.surface(), Surface::Nurbs(_));
    // The fork's state is its own, made for the call (vet V2): the budget and stop lent.
    let foot = sampling.proofs.fork_decision_when(
        DecisionSite::SurfaceFoot,
        &mut (&mut *budget, stop),
        (),
        |_, ()| Ok(nurbs),
        |run, ()| face_foot(fc, side.other(), p, run.0, run.1).map_err(Refusal::of),
        |run, l, ()| sampled::face_foot(l, fc, side.other(), p, reach, run.0, run.1),
    );
    let foot = sampling.keep(foot, about)?;
    // A vertex past the reach inside a plane band of one of its own plane faces with the
    // face (PF3261, PF3262: a cap's corner in a gap narrower than the tolerance past the
    // band, folded in) is on the face: the band is one place of the two. Its contact holds
    // it at its measured distance (the merge records it on the vertex, `imprint`), and its
    // walls are not read apart (they lie in the band, cap-review-5 FIX 4).
    // perf: the band's closed form per plane wall, only for a vertex past the reach of a
    // plane face.
    let banded = foot.distance > reach
        && fc.uv_box().is_some_and(|oe| {
            walls_at(ops.of(side), v).into_iter().any(|w| {
                ops.of(side)
                    .face(w)
                    .is_some_and(|own| in_plane_band((ops, side, touched), own, fc, &oe, p, reach))
            })
        });
    let reach = if banded {
        foot.distance + rounding_of_copies(size_of(&[p])).mm()
    } else {
        reach
    };
    // PF605 step 1: a vertex at the end of a straight run along the face's plane reads the
    // run's verdict, within the rounding of copies.
    if foot.distance > reach
        && !(foot.distance <= slack && at_run(ops, side, v, |e| plane_run(ops, side, e, f)))
    {
        return Ok(None);
    }
    // PF2882: a sphere's pole whose sphere crosses the face beyond the reach is apart.
    if pole_apart(ops, side, v, fc, Some(foot.uv), reach, budget, stop)? {
        return Ok(None);
    }
    // PF1745: a vertex whose own wall crosses the face's plane beyond the reach is apart.
    // perf: the walls' feet only where the reach is wider than the resolution.
    if !banded
        && wider_than_resolution(ops, reach)
        && apart_by_own_wall(
            ops,
            side,
            walls_at(ops.of(side), v),
            p,
            fc,
            reach,
            budget,
            stop,
        )?
    {
        return Ok(None);
    }
    let fside = side.other();
    match foot.side {
        None => Err(undecided(fc, fside, f)),
        Some(UvSide::Outside) => Ok(None),
        Some(s) => {
            let near = boundary_near(
                ops,
                touched,
                fside,
                f,
                foot.point,
                acc,
                Some(v),
                budget,
                stop,
            )?;
            match near {
                Near::Clear if s == UvSide::Inside => Ok(Some(
                    Contact::of(
                        side,
                        Member {
                            on: On::Vertex(v),
                            point: p,
                        },
                        Member {
                            on: On::Face {
                                face: f,
                                uv: foot.uv,
                            },
                            point: foot.point,
                        },
                        reach,
                        false,
                    )
                    .in_band(banded),
                )),
                // PF605: the foot reads on the rim, but the vertex's one verdict against
                // the rim's vertices and edges says apart. The face's nearest point there is
                // its rim, so the vertex is apart from the face as from the rim: its foot
                // distance and its rim distance are one length rounded twice (19699: a draft
                // cylinder's vertex 1e-5 out from a turned pad's rim read 9.9999999996e-6
                // from the face and 1.0000000007e-5 from the rim). A rim with no entity at
                // the foot itself is still the defect.
                Near::Clear => {
                    let rim =
                        boundary_near(ops, touched, fside, f, foot.point, acc, None, budget, stop)?;
                    match rim {
                        Near::Clear => Err(near_without(fside, f)),
                        Near::Vertex(..) | Near::Edges(_) => Ok(None),
                    }
                }
                Near::Vertex(..) | Near::Edges(_) => Ok(None),
            }
        }
    }
}

/// Whether `point`, where edge `ed` crosses the surface `other` (its extent `oe`), lies in a
/// band of `other` with the wall of one of `ed`'s own faces ([`scx_ssi::analytic::in_band`],
/// the one decision stage 4 makes its bands by): the edge lies on its own wall, and over the
/// band that wall is within the tolerance of `other`, so the whole stretch of the edge there
/// lies in the band.
fn in_band_of(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    oe: &Extent2d,
    point: Point3,
    tol: f64,
) -> bool {
    ed.fins().any(|fin| {
        ops.of(side).face(fin.face).is_some_and(|own| {
            own.uv_box().is_some_and(|ue| {
                scx_ssi::analytic::in_band(
                    (own.surface(), &ue),
                    (other.surface(), oe),
                    point,
                    Length::from_mm(tol),
                    ops.a.resolution().zone(),
                    // The faces read as stage 4 reads them (`geom::rims`).
                    touched.rims(ops, side, own, other),
                )
            })
        })
    })
}

/// PF3410: where the circle edge `ed`, touching the face `other` (its extent `oe`) at `t`, meets
/// the generator one of `ed`'s own faces shares with `other` where the pair is one touch along
/// it across the crescent beside it ([`scx_ssi::analytic::crescent_generator`]). The
/// intersector reads the edge's two crossings with `other`, on the generator and on the rest
/// of the pair's quartic, as one touch between them (the edge lies in the crescent there,
/// within a few 1e-11 of `other`), but the pair's answer, the generator, ends where it
/// meets the edge, so the touch is placed there: the generator's crossing with the circle's
/// plane, on the circle within `reach`, at its angle nearest `t` inside `interval`. `None`
/// for any other edge or pair.
// perf: the pair's class and the rest's spans, once per tangent hit of a circle edge on a cone
// or cylinder.
#[allow(clippy::too_many_arguments)]
fn on_crescent_generator(
    (ops, side): (Operands<'_>, Side),
    ed: Edge<'_>,
    other: Face<'_>,
    oe: &Extent2d,
    (curve, interval): (&Curve, Extent1d),
    t: f64,
    reach: f64,
    over: &Extent2d,
) -> Option<CurveSurfaceHit> {
    let Curve::Circle(c) = curve else {
        return None;
    };
    if !matches!(other.surface(), Surface::Cone(_) | Surface::Cylinder(_)) {
        return None;
    }
    let (apex, d, _) = ed.fins().find_map(|fin| {
        let own = ops.of(side).face(fin.face)?;
        let ue = own.uv_box()?;
        scx_ssi::analytic::crescent_generator(
            (own.surface(), &ue),
            (other.surface(), oe),
            Length::from_mm(reach),
        )
    })?;
    let f = c.frame();
    let (o, z) = (f.origin(), *f.z());
    let den = d.dot(z);
    if den == 0.0 {
        return None;
    }
    let x = apex + d * ((o - apex).dot(z) / den);
    let w = x - o;
    let angle = fmath::atan2(w.dot(*f.y()) * c.sense().sign(), w.dot(*f.x()));
    let turn =
        (angle - t + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU) - std::f64::consts::PI;
    let s = t + turn;
    if !(interval.min() <= s && s <= interval.max()) {
        return None;
    }
    let point = c.point(s);
    if point.distance(x) > reach {
        return None;
    }
    let uv = match other.surface() {
        Surface::Cone(k) => k.invert(point, Some(over)).foot().at,
        Surface::Cylinder(k) => k.invert(point, Some(over)).foot().at,
        _ => return None,
    };
    Some(CurveSurfaceHit::Point {
        t: s,
        uv,
        point,
        contact: HitContact::Tangent,
    })
}

/// Whether `point`, where the line edge `ed` crosses the plane face `other` (its extent `oe`),
/// lies in the band about the crossing of `other` with one of `ed`'s own plane faces, and so
/// do both ends of the edge (PF3261, PF3262): the band is convex in that face's plane, so the
/// whole edge lies in it.
fn in_plane_band_end_to_end(
    at: (Operands<'_>, Side, &Touched),
    ed: Edge<'_>,
    other: Face<'_>,
    oe: &Extent2d,
    point: Point3,
    tol: f64,
) -> bool {
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return false;
    };
    let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
    ed.fins().any(|fin| {
        at.0.of(at.1).face(fin.face).is_some_and(|own| {
            [point, ends[0], ends[1]]
                .into_iter()
                .all(|p| in_plane_band(at, own, other, oe, p, tol))
        })
    })
}

/// Whether `p` lies in the band about the crossing of the plane faces `own` (of `side`) and
/// `other` (its extent `oe`), as stage 4 reads it ([`scx_ssi::analytic::in_band`] with the
/// faces' rims, `geom::rims`). `false` unless both are planes.
fn in_plane_band(
    (ops, side, touched): (Operands<'_>, Side, &Touched),
    own: Face<'_>,
    other: Face<'_>,
    oe: &Extent2d,
    p: Point3,
    tol: f64,
) -> bool {
    matches!(
        (own.surface(), other.surface()),
        (Surface::Plane(_), Surface::Plane(_))
    ) && own.uv_box().is_some_and(|ue| {
        scx_ssi::analytic::in_band(
            (own.surface(), &ue),
            (other.surface(), oe),
            p,
            Length::from_mm(tol),
            ops.a.resolution().zone(),
            touched.rims(ops, side, own, other),
        )
    })
}

/// Whether `p` lies within `reach` of `face` of `side`: its foot on the surface within
/// `reach` and inside the face's region, or, off the region, the face's rim within `reach`
/// (a rim vertex, or a foot on a rim edge).
///
/// # Errors
///
/// [`face_foot`]'s and [`edge_foot`]'s.
pub(crate) fn near_face(
    face: Face<'_>,
    side: Side,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let foot = face_foot(face, side, p, budget, stop)?;
    if foot.distance > reach {
        return Ok(false);
    }
    if foot.side != Some(UvSide::Outside) {
        return Ok(true);
    }
    // The foot is off the face's region: the ball meets the face only at its rim.
    for u in face.uses() {
        let ed = u.edge();
        if [ed.start(), ed.end()]
            .iter()
            .any(|q| q.point().distance(p) <= reach)
        {
            return Ok(true);
        }
        if edge_foot(ed, side, p, reach, budget, stop)?.is_some_and(|f| f.distance <= reach) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The faces at vertex `v` of `body`, each once, in id order.
fn walls_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut faces: Vec<FaceId> = body
        .vertex(v)
        .into_iter()
        .flat_map(scx_brep::Vertex::edges)
        .flat_map(|e| e.fins().map(|fin| fin.face))
        .collect();
    faces.sort_unstable();
    faces.dedup();
    faces
}

/// PF2882: whether the vertex `v` of `side`, a pole of the sphere its faces lie on, is apart
/// from `other` (a face of the other side): its sphere meets `other` nowhere within `reach`
/// of the pole, and the pole is within `reach` of `other` only because the two surfaces
/// cross farther on at a small angle.
///
/// A pole is no corner: the sphere is smooth there, and its vertex is where the uv
/// collapses, not a place of the shape. A point of a smooth surface lies on another surface
/// only where the two surfaces meet, and that meeting is the sections' (stage 4); a pole in
/// the band of a shallow crossing (two equal balls whose centres are `d` apart square to
/// their axes: each pole stands `d^2 / 2r` from the other ball while the crossing circle
/// passes `d / 2` from it) is no more on the other face than any point of that band.
///
/// Read to second order from the pole: the pole's height `h` over `other` at its foot, the
/// angle `a` between the two normals, and the bend of both surfaces (the sphere's `1 / r`,
/// `other`'s greatest curvature `k` near the foot, [`bend_bound`]). Within `reach` of the
/// pole the gap between the two surfaces closes by at most about `sin a * reach` from the
/// tilt and `(1 / r + k) * reach^2 / 2` from the bend (bounded with the higher orders and
/// the arc against its chord in the code). Apart only where what is left of `|h|` is beyond
/// the rounding of the pole's coordinates:
/// a pole on the face to within that rounding (a ball inscribed in a cylinder's end touches
/// its wall at the pole) meets it there, and a gap that a bend may close within `reach` (a
/// ball resting on another, PF2882's review counter-case) is no proof of apart. A NURBS or
/// procedural `other` has no bound read here: never apart. The crossing the band belongs to
/// must also be found, to first order (`s = |h| / sin a` along the sphere's steepest way
/// towards `other`, pushed back onto the sphere, within `reach` of `other`, [`near_face`]),
/// so stage 4 reads that meeting as a section of its own, as [`apart_by_own_wall`] reads a
/// planar wall's; this only narrows. A cone's apex and a torus's pole are not smooth: not
/// asked. A pole the gap does not keep apart is still apart where it stands between `other`
/// and a face of the same side on its far side, the two more than the reach apart
/// ([`between_faces`], PF6219).
///
/// # Errors
///
/// [`face_foot`]'s and [`near_face`]'s.
// perf: one foot (and one more near the crossing) per sphere pole within reach of an
// analytic face, edge or edge end of the other side; nothing for any other vertex.
fn pole_apart(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    other: Face<'_>,
    known: Option<Point2>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if matches!(other.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Ok(false);
    }
    let body = ops.of(side);
    let Some(vx) = body.vertex(v) else {
        return Ok(false);
    };
    if !vx
        .edges()
        .any(|e| matches!(e.shape(), EdgeShape::Collapsed))
    {
        return Ok(false);
    }
    let walls = walls_at(body, v);
    let mut spheres = walls.iter().map(|&g| body.face(g).map(Face::surface));
    let Some(Some(Surface::Sphere(k))) = spheres.next() else {
        return Ok(false);
    };
    if !spheres.all(|w| matches!(w, Some(Surface::Sphere(x)) if x == k)) {
        return Ok(false);
    }
    let p = vx.point();
    // The foot the caller holds (the vertex's, or an end hit's uv on the face itself), else
    // one more.
    let (uv, at) = if let Some(uv) = known {
        (uv, other.surface().point(uv))
    } else {
        let f = face_foot(other, side.other(), p, budget, stop)?;
        (f.uv, f.point)
    };
    if p.distance(at) > reach {
        return Ok(false);
    }
    let Some(ng) = other.surface().normal(uv, [Approach::Above; 2]) else {
        return Ok(false);
    };
    let c = k.frame().origin();
    let Some(no) = (p - c).normalized() else {
        return Ok(false);
    };
    let h = (p - at).dot(*ng);
    let w = *ng - *no * ng.dot(*no);
    let sin = w.length();
    if sin <= 0.0 {
        return Ok(false);
    }
    let r = k.radius().mm();
    // The arc from the pole that holds every point of the sphere within `reach` of it (a
    // chord `c` is an arc of at most `c (1 + (c / r)^2)` while `c / r` is at most a half).
    let x = reach / r;
    if x > 0.5 {
        return Ok(false);
    }
    let arc = reach * (1.0 + x * x);
    // How far from the foot, across `other`'s normal, those points stand: the pole's own
    // offset (none for an exact foot) and the arc.
    let across = ((p - at) - *ng * h).length() + arc;
    // Those points of `other` stand within `across` of the foot across its normal and, while
    // `y` below is at most a half, rise at most `0.27 * across` along it: all within
    // `2 * across` of the foot.
    let Some(bend) = bend_bound(other.surface(), at, 2.0 * across) else {
        return Ok(false);
    };
    let y = bend * across;
    if y > 0.5 {
        return Ok(false);
    }
    // The gap along `other`'s normal closes by at most: the tilt, `sin a` per unit of the
    // sphere's tangent step (at most the arc); the sphere's fall from its tangent plane,
    // `r (1 - cos(arc / r))`, at most `arc^2 / 2r`; `other`'s rise from its tangent plane at
    // the foot, `(1 - sqrt(1 - y^2)) / bend`, at most `bend across^2 / 2 (1 + y^2)` for `y`
    // at most a half.
    let left =
        h.abs() - sin * arc - arc * arc / (2.0 * r) - bend * across * across / 2.0 * (1.0 + y * y);
    if left <= rounding_of_copies(size_of(&[p])).mm() {
        return between_faces(ops, side, v, other, reach, budget, stop);
    }
    let s = h.abs() / sin;
    // The first-order step holds only for a crossing within the arc's reading (`s / r` at
    // most a half, as `x` above): a step farther (two surfaces tangent at the pole to within
    // rounding, `sin` a few ulps: PF4414's ball inscribed in a torus's tube, its pole on the
    // meridian of contact) finds no crossing there, and the gap may close along a tangent
    // section instead: not proved apart.
    if s > 0.5 * r {
        return Ok(false);
    }
    let Some(dir) = ((p + w * (-h.signum() * s / sin)) - c).normalized() else {
        return Ok(false);
    };
    let q = c + *dir * r;
    near_face(other, side.other(), q, reach, budget, stop)
}

/// [`between_faces`]'s witness on a face: the pole's foot, its height off the face where
/// known exactly ([`clearance`]), the normal turned to the pole, and the bend bound.
type Witness = (Point3, Option<f64>, Vec3, f64);

/// PF6219: whether the pole `v`, within `reach` of `other` and not proved apart from it,
/// stands between `other` and a second face of the same side that passes on its far side,
/// the two more than `reach` apart there. Coincidence is not transitive: the pole cannot be
/// on two faces that are not on each other, and taken onto both it pinches the result at
/// one vertex (a ball less a strip narrower than twice the reach across its pole).
///
/// The witnesses: each face's foot of the pole on the face's own region (inside or on its
/// boundary, never where the region test cannot tell), each face's surface normal there
/// turned towards the pole, the normals opposed, and each foot beyond `reach` from the
/// other face's tangent plane along that normal, less what either face may bend towards
/// the other within twice the reach of its foot ([`bend_bound`]). A pole on one face (no
/// height off it), or by two faces that close about it (a wedge's edge: the normals not
/// opposed, or a foot within the reach of the other's plane), is not between them. A NURBS
/// or procedural face has no bound read: never between.
///
/// Between two such faces, the pole is on neither only where it stands, proved, at least
/// the zone (the resolution) from both ([`clearance`]): it goes with the gap, and a rim crossing the sphere's
/// seam within the resolution of the pole keeps the pole as that crossing, the other rim
/// the zone from it (the strip `|x| < d`, `d` the resolution: two clean caps). Nearer to
/// either face, the seam's crossing and the other rim come within the zone of each other
/// at the pole, which no placement of the two caps keeps apart: refused,
/// [`BooleanUnsupported::PoleBetweenFaces`], located at the pole.
///
/// # Errors
///
/// [`face_foot`]'s; [`BooleanUnsupported::PoleBetweenFaces`] as above.
// perf: one foot on `other` and one per analytic face of the other side whose box holds
// the pole within the reach, only for a pole within the reach of `other` and not proved
// apart from it.
fn between_faces(
    ops: Operands<'_>,
    side: Side,
    v: VertexId,
    other: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(p) = ops.of(side).vertex(v).map(scx_brep::Vertex::point) else {
        return Ok(false);
    };
    let fside = side.other();
    // A witness on `face`: its foot on the face's region, the pole's height off the face
    // where known exactly ([`clearance`]), the normal turned towards the pole, and its bend
    // bound.
    let witness = |face: Face<'_>, budget: &mut Budget| -> Result<Option<Witness>, BooleanError> {
        if matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
            || !face
                .bounding_box()
                .is_some_and(|b| b.contains_point(p, reach))
        {
            return Ok(None);
        }
        let foot = face_foot(face, fside, p, budget, stop)?;
        if foot.distance > reach || !matches!(foot.side, Some(UvSide::Inside | UvSide::Near)) {
            return Ok(None);
        }
        let Some(n) = face.surface().normal(foot.uv, [Approach::Above; 2]) else {
            return Ok(None);
        };
        let h = (p - foot.point).dot(*n);
        if h == 0.0 {
            return Ok(None);
        }
        let Some(k) = bend_bound(face.surface(), foot.point, 2.0 * reach) else {
            return Ok(None);
        };
        Ok(Some((
            foot.point,
            clearance(face.surface(), p),
            *n * h.signum(),
            k,
        )))
    };
    let Some((at, h, n, k)) = witness(other, budget)? else {
        return Ok(false);
    };
    // The other rim stands at least its foot's height from the pole kept as a seam
    // crossing: clean only where that height, known exactly ([`clearance`]), is at least what
    // the result's check allows two vertices to be apart and still one: the zone, or the
    // pole's recorded accuracy where wider. No rounding of copies is spent as clearance
    // (review zzRC: it grew with the cutter's size and admitted strips a hair narrower).
    let acc = ops
        .of(side)
        .vertex(v)
        .and_then(|x| recorded(x.accuracy()))
        .map_or(0.0, |a| a.length().mm());
    let clear = ops.a.resolution().zone().mm().max(acc);
    for g in ops.of(fside).faces() {
        if g.id() == other.id() {
            continue;
        }
        let Some((gat, gh, gn, gk)) = witness(g, budget)? else {
            continue;
        };
        if n.dot(gn) >= 0.0 {
            continue;
        }
        let bent = (k + gk) * (2.0 * reach) * (2.0 * reach);
        if (gat - at).dot(n) - bent <= reach || (at - gat).dot(gn) - bent <= reach {
            continue;
        }
        if h.zip(gh).is_some_and(|(h, gh)| h.min(gh) >= clear) {
            return Ok(true);
        }
        return Err(BooleanError::Unsupported(
            BooleanUnsupported::PoleBetweenFaces {
                operand: side.operand(),
                vertex: v,
            },
        ));
    }
    Ok(false)
}

/// PF6219: the height of `p` off the surface `s`, where it is known exactly: off a plane
/// square to an axis, the actual coordinate offset of `p` from the plane's origin along that
/// axis, exact under Sterbenz's lemma (the two coordinates within a factor of two of each
/// other, or either zero), so a pole exactly the zone off the plane reads the zone. `None`
/// elsewhere: a height read through the surface's frame carries the rounding of the foot's
/// reconstruction, which grows with the frame's distance (review zzRF: a tilted wall whose
/// origin lies 1e4 away read 1.0000000076e-5 low for a pole 9.9999996671e-6 off it), and no
/// bound of it is read here, so no clearance is claimed (the caller refuses).
fn clearance(s: &Surface, p: Point3) -> Option<f64> {
    let Surface::Plane(pl) = s else {
        return None;
    };
    let (n, o) = (*pl.frame().z(), pl.frame().origin());
    let axes = [(n.x, p.x, o.x), (n.y, p.y, o.y), (n.z, p.z, o.z)];
    if axes.iter().filter(|(c, _, _)| *c == 0.0).count() != 2 {
        return None;
    }
    let &(_, a, b) = axes.iter().find(|(c, _, _)| c.abs() == 1.0)?;
    let exact = a == 0.0
        || b == 0.0
        || (a.signum() == b.signum() && a.abs() <= 2.0 * b.abs() && b.abs() <= 2.0 * a.abs());
    exact.then(|| (a - b).abs())
}

/// PF2882: the greatest curvature of the analytic surface `s` within `span` of its point
/// `at`, or `None` where none is read: a plane's 0, a cylinder's or sphere's
/// `1 / radius`, a torus's `max(1 / minor, 1 / (major - minor))` (none for a horn torus), a
/// cone's `cos a / rho` at the least distance `rho` from its axis there (none where that
/// reaches the apex), none for a NURBS or procedural surface.
fn bend_bound(s: &Surface, at: Point3, span: f64) -> Option<f64> {
    let k = match s {
        Surface::Plane(_) => 0.0,
        Surface::Cylinder(c) => 1.0 / c.radius().mm(),
        Surface::Sphere(c) => 1.0 / c.radius().mm(),
        Surface::Torus(t) => {
            let (major, minor) = (t.major().mm(), t.minor().mm());
            if minor >= major {
                return None;
            }
            (1.0 / minor).max(1.0 / (major - minor))
        }
        Surface::Cone(c) => {
            let (o, z) = (c.frame().origin(), *c.frame().z());
            let off = at - o;
            let rho = (off - z * off.dot(z)).length() - span;
            if rho <= 0.0 {
                return None;
            }
            fmath::cos(c.half_angle()).abs() / rho
        }
        _ => return None,
    };
    k.is_finite().then_some(k)
}

/// PF1745: whether `p`, a point of an edge or vertex of `side` within `reach` of the planar
/// face `other` (of the other side) or of its rim, is apart from it by a planar wall of its
/// own (one of `walls`): the wall's section with `other`'s plane, at the foot `q` of `p`'s
/// steepest way along the wall to that plane, lies farther than `reach` from `p`, and `q`
/// is within `reach` of both faces, so stage 4 reads that section as a crossing of its own.
/// The entity is then as near `other` as it is only because its wall crosses `other` close
/// by: it does not lie on `other` or on its rim. The pin builds that crossing, its entities
/// apart (#24029's pair lowered 0.0043 to 0.005: the small block's edge and corner stay
/// off the face `z = 0` and its rim, and the section of its turned face, 0.0051 or more
/// from them, is the crossing; at 0.0042 and under the section is within the faces'
/// 0.005 and all three are one).
///
/// Only a reach wider than the bodies' resolution, from a recorded accuracy of the entity
/// or of the face's rim, can hold an entity on a face that its exact wall crosses beyond
/// it. Within the resolution the section is the entity's own: a corner a resolution from a
/// face that its wall crosses at a small angle is on it (`strip_cubes`' notched box, the
/// pin's `wr_614`, PF1074), as is a cube's top under a plane a millionth steep
/// (`thin_lens`).
///
/// # Errors
///
/// [`near_face`]'s.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn apart_by_own_wall(
    ops: Operands<'_>,
    side: Side,
    walls: impl IntoIterator<Item = FaceId>,
    p: Point3,
    other: Face<'_>,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    if !wider_than_resolution(ops, reach) {
        return Ok(false);
    }
    let Surface::Plane(pf) = other.surface() else {
        return Ok(false);
    };
    let nf = *pf.frame().z();
    let height = (p - pf.frame().origin()).dot(nf);
    for g in walls {
        let Some(wall) = ops.of(side).face(g) else {
            continue;
        };
        let Surface::Plane(pg) = wall.surface() else {
            continue;
        };
        let ng = *pg.frame().z();
        // The wall's steepest way towards `other`'s plane: none where the two are parallel.
        let Some(w) = (nf - ng * nf.dot(ng)).normalized() else {
            continue;
        };
        let t = -height / w.dot(nf);
        if t.abs() <= reach {
            continue;
        }
        let q = p + *w * t;
        // The section is the other face's own where `q` is on that face (inside or on its
        // rim), and the wall's where `q` is within `reach` of the wall.
        let on_other = face_foot(other, side.other(), q, budget, stop)?
            .side
            .is_some_and(|x| x != UvSide::Outside);
        if on_other && near_face(wall, side, q, reach, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `reach` is wider than the bodies' own coincidence: only then may an entity's own
/// wall keep it apart from a face or rim within `reach` ([`apart_by_own_wall`]).
fn wider_than_resolution(ops: Operands<'_>, reach: f64) -> bool {
    reach > ops.coincidence(None, None)
}

/// PF2234: whether the other side's straight edge `x` is, at `t`, inside the ball of a
/// sphere the edge `ed` lies on (a face of `ed`'s), farther than `reach` from both its
/// crossings with that sphere ([`crate::faceface::deep_between_crossings`], the closed-form
/// roots). A point of `ed` is on the sphere, so it is not on `x` there however near: `x`
/// meets the sphere at its crossings only (the pin: a block edge grazing a small sphere has
/// no vertex where the sphere's seam passes over it). Near a crossing the point may be that
/// crossing's, so it is kept.
// perf: one closed-form root pair per sphere face of `ed`, only where a straight edge is near.
fn inside_own_ball(
    ops: Operands<'_>,
    side: Side,
    ed: Edge<'_>,
    x: EdgeId,
    t: f64,
    reach: f64,
) -> bool {
    let Some(xe) = ops.of(side.other()).edge(x) else {
        return false;
    };
    let EdgeShape::Curve { curve, .. } = xe.shape() else {
        return false;
    };
    if !matches!(curve, Curve::Line(_)) {
        return false;
    }
    ed.fins().any(|fin| {
        ops.of(side)
            .face(fin.face)
            .is_some_and(|w| crate::faceface::deep_between_crossings(curve, t, w.surface(), reach))
    })
}

/// PF3553: whether the other side's straight edge `x` at `t` stands inside the ball of a
/// sphere the edge `ed` lies on by less than the resolution's zone, past the rounding of
/// copies at its coordinates: the closed-form depth `R - |q - c|`. `false` for any other
/// curve or surface.
// perf: one distance per sphere face of `ed`, only where a tangent hit's rim edge is inside
// that ball between its crossings.
fn shallow_in_own_ball(ops: Operands<'_>, side: Side, ed: Edge<'_>, x: EdgeId, t: f64) -> bool {
    let Some(xe) = ops.of(side.other()).edge(x) else {
        return false;
    };
    let EdgeShape::Curve { curve, .. } = xe.shape() else {
        return false;
    };
    if !matches!(curve, Curve::Line(_)) {
        return false;
    }
    let q = curve.point(t);
    let zone = ops.a.resolution().zone().mm();
    ed.fins().any(|fin| {
        ops.of(side).face(fin.face).is_some_and(|w| {
            let Surface::Sphere(k) = w.surface() else {
                return false;
            };
            let c = k.frame().origin();
            let depth = k.radius().mm() - q.distance(c);
            depth + rounding_of_copies(size_of(&[q, c])).mm() < zone
        })
    })
}

/// PF1745: whether the other side's straight edge `x`, within `reach` of `p` (a point of an
/// edge or vertex of `side` whose planar walls are `walls`), crosses one of those walls
/// inside it, at a point of `x` farther than `reach` from `p`. The edge then meets the
/// entity's body there, not at `p`: `p` is as near `x` as it is only because its wall
/// crosses `x` close by (#24029's pair lowered 0.0043 to 0.005: the small block's edge
/// passes under the unit block's rim within 0.005, and its turned face crosses that rim
/// 0.0089 or more away, where the pin puts the one vertex). Within the bodies' resolution
/// never, as in [`apart_by_own_wall`].
fn pierces_apart(
    ops: Operands<'_>,
    side: Side,
    walls: &[FaceId],
    p: Point3,
    x: EdgeId,
    reach: f64,
) -> bool {
    if !wider_than_resolution(ops, reach) {
        return false;
    }
    let Some(xe) = ops.of(side.other()).edge(x) else {
        return false;
    };
    let EdgeShape::Curve {
        curve: Curve::Line(line),
        interval,
    } = xe.shape()
    else {
        return false;
    };
    walls.iter().any(|&g| {
        let Some(wall) = ops.of(side).face(g) else {
            return false;
        };
        let Surface::Plane(pg) = wall.surface() else {
            return false;
        };
        let ng = *pg.frame().z();
        let rate = line.direction().dot(ng);
        if rate == 0.0 {
            return false;
        }
        let t = (pg.frame().origin() - line.origin()).dot(ng) / rate;
        if !(interval.min() <= t && t <= interval.max()) {
            return false;
        }
        let at = line.point(t);
        if at.distance(p) <= reach {
            return false;
        }
        let d = at - pg.frame().origin();
        let uv = Point2::new(d.dot(*pg.frame().x()), d.dot(*pg.frame().y()));
        wall.contains_uv(uv).is_some_and(|s| s != UvSide::Outside)
    })
}

/// The contacts and spans of an edge of `side` against a face of the other: where a fact
/// covers the pair, read through [`curve_on_surface`] (the same hits; a stated fact the
/// edge leaves is refused).
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn ef(
    ops: Operands<'_>,
    touched: &Touched,
    given: &Given,
    readings: &mut Readings,
    sampling: &mut Sampling,
    side: Side,
    e: EdgeId,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Contact>, Vec<Span>), BooleanError> {
    let mut contacts = Vec::new();
    let mut spans = Vec::new();
    let fside = side.other();
    let (Some(ed), Some(fc), Some(parts)) = (
        ops.of(side).edge(e),
        ops.of(fside).face(f),
        touched.parts(fside, f),
    ) else {
        return Ok((contacts, spans));
    };
    let EdgeShape::Curve { curve, interval } = ed.shape() else {
        return Ok((contacts, spans));
    };
    let acc = recorded(ed.accuracy());
    let face_acc = face_accuracy_for_edge(ops, parts, fside, e, budget, stop)?;
    let reach = ops.coincidence(acc, face_acc);
    let (Some(eb), Some(fb)) = (ed.bounding_box(), parts.at) else {
        return Ok((contacts, spans));
    };
    if eb.are_disjoint(&fb, reach) {
        return Ok((contacts, spans));
    }
    let operand = fside.operand();
    let uv_box = fc
        .uv_box()
        .ok_or(BooleanError::Defect(BooleanDefect::NoUvBox {
            operand,
            face: f,
        }))?;
    // A procedural face is read through its net, the reach widened by its bound (BO32),
    // unless the intersector reads it by its own closed form (a turned line's hyperboloid,
    // BB2): the exact quadric decides an edge lying on it, where the net leaves it undecided;
    // and for a circle on a revolution's axis in a plane through it (a ball's seam), the
    // generator against the circle's sphere (PF1551). The route is asked at the operation's
    // resolution, at most the reach the face is then read at: a circle the generator is an
    // arc of within it (PF3573) is one within the reach too. A NURBS face proved a plane, a
    // cylinder (PF907) or a torus is read as that, the reach widened by the proved bound, as stage 4
    // reads it (PF2242: a twisted skin within 4e-8 of a cylinder, where the general
    // curve-net intersector refuses); its hits' uv are then the net's feet.
    // perf: the face is read once per operation, shared with stage 4; stage 2 reads every
    // NURBS face an edge reaches (booleans corpus +6.5% instructions, PF2242).
    let reading = readings.of(ops, fside, fc, budget, stop)?;
    let (surface, gap, over) = if let Some(r) = reading {
        (std::borrow::Cow::Borrowed(r.surface()), r.gap, *r.over())
    } else if scx_surface::reads_exactly_along(curve, interval, fc.surface(), ops.a.resolution()) {
        (std::borrow::Cow::Borrowed(fc.surface()), 0.0, uv_box)
    } else {
        let (s, g) = read_as(fc.surface(), &uv_box, ops.a.resolution().zone().mm());
        (s, g, uv_box)
    };
    let is_read = reading.is_some();
    let res = Resolution::new(Length::from_mm(reach + gap)).unwrap_or_else(|| ops.a.resolution());
    let on_surface = |x| of_edge_face(x, side, e, curve, f);
    let own = || own_edge(ops.of(fside), parts, curve, interval, reach);
    // The coincidence check on a NURBS surface is the decision site
    // `DecisionSite::CoincidenceCheck` ([`Sampling`]); a line takes no check (the pin answers
    // it by its line intersector), so no sampled arm. A NURBS curve that is straight, and a
    // curve decided before the check is reached, is still marked: over-marking is safe.
    let nurbs = matches!(&*surface, Surface::Nurbs(_)) && !matches!(curve, Curve::Line(_));
    let mut read = |uv_box: &Extent2d,
                    budget: &mut Budget|
     -> Result<(Vec<CurveSurfaceHit>, bool), BooleanError> {
        Ok(match given.edge(side, e, f) {
            None if let Some(t) = own() => (vec![CurveSurfaceHit::Overlap { t }], false),
            None => {
                let proofs = sampling.proofs;
                let d = proofs.fork_decision_when(
                    DecisionSite::CoincidenceCheck,
                    &mut (&mut *budget, stop),
                    (curve, interval, &*surface, uv_box),
                    |_, _| Ok(nurbs),
                    |run, (c, ce, s, se)| {
                        intersect_curve_ranged(c, ce, s, se, res, run.0, run.1)
                            .map(|found| (found, None))
                            .map_err(|x| Refusal::of(on_surface(x)))
                    },
                    // The search after the check is the decision site
                    // `DecisionSite::CurveSurfaceSeeds` (row PF3756), forked inside the
                    // check's sampled arm; its mark rides out with the value.
                    |run, l, at| sampled::checked_then_seeded(proofs, l, run, at, res, on_surface),
                );
                let faces = || {
                    let mut at = vec![(fside, f)];
                    at.extend(ed.fins().map(|fin| (side, fin.face)));
                    at
                };
                let (found, seeds) = sampling.keep(d, faces)?;
                sampling.keep_mark(seeds, faces);
                found
            }
            Some(lies) => {
                let hits =
                    match curve_on_surface(curve, interval, &surface, uv_box, res, budget, stop)
                        .map_err(on_surface)?
                    {
                        OnSurface::Proved(t) | OnSurface::Isolated(t) => t
                            .into_iter()
                            .map(|t| CurveSurfaceHit::Overlap { t })
                            .collect(),
                        OnSurface::Leaves(hits) => match lies {
                            Lies::Stated(fact) => return Err(false_fact(fact)),
                            Lies::Implied => hits,
                        },
                    };
                (hits, false)
            }
        })
    };
    let (mut hits, ranged) = read(&over, budget)?;
    // PF2882: an end of the edge at a sphere's pole apart from the face (its sphere crosses
    // the face beyond the reach, `pole_apart`) stands for no crossing: the run's root is the
    // crossing, and the end is no hit (a ball's seam from a pole in the band of a shallow
    // crossing with a ball beside it, the crossing 5e-3 on). Read again with such ends.
    // perf: the poles' feet only where a hit is at an end; a second read only where an end
    // is such a pole.
    if given.edge(side, e, f).is_none() && !matches!(&*surface, Surface::Nurbs(_)) {
        // An end hit's uv is on the face itself where the surface is the face's own.
        let at = |t: f64| {
            hits.iter().find_map(|h| match h {
                CurveSurfaceHit::Point { t: x, uv, .. } if *x == t => {
                    Some((!is_read).then_some(*uv))
                }
                _ => None,
            })
        };
        let [v0, v1] = ed.ends();
        let apart = [
            match at(interval.min()) {
                Some(uv) => pole_apart(ops, side, v0, fc, uv, reach, budget, stop)?,
                None => false,
            },
            match at(interval.max()) {
                Some(uv) => pole_apart(ops, side, v1, fc, uv, reach, budget, stop)?,
                None => false,
            },
        ];
        if apart.contains(&true) {
            hits =
                intersect_curve_apart(curve, interval, &surface, &over, res, apart, budget, stop)
                    .map_err(on_surface)?;
        }
    }
    // Two copies of one curve, the edge's and the face's, may be apart by their recorded
    // accuracies, and by the contact tolerance (the resolution) where nothing larger is
    // recorded: two places closer than that are one place (12-10 sub-resolution ruling (a)).
    // The face's box is where its own copy reaches, so the edge's copy may pass that box's
    // side by as much where the curve turns along it (a hole's edge at its lowest point;
    // PF2989: a rod's end circle moved `1e-14` off a thread's start rim passes the end disc's
    // box by that much for `2e-7` mm of the rim; PF3002: a pocket's top `1.5e-6` under a
    // bored block's end face, the bore's end circle passing the pocket's sides' boxes by
    // that much), and the overlap read in the exact box breaks there into pieces whose inner
    // ends meet no point (where stage 2 then made an edge-edge contact of the two rims, at an
    // arbitrary place along them, which held the march's end `1.2e-6` from it; or left the
    // pocket's span loose, `LooseSpan`). Where one run read over the box grown by that much
    // and the rounding of copies covers several pieces, they are one overlap, each gap
    // bridged only where the edge's normal distance from the face's surface over it, measured, is below the
    // coincidence by more than the rounding of copies: nothing at or above the resolution is
    // closed (ruling (e)). Only the gaps are bridged: the ends stay the exact box's, as at a
    // corner where the edge leaves the face a grown run would go on past the corner's point.
    // The span records the largest gap it bridged, raised onto the edge's pieces as a
    // sampled accuracy owing BridgeGap, with a warning (ruling (d), [`Span::bridged`]).
    // perf: one more read of the edge over the grown box, and three feet on the face per gap,
    // only where the exact box's read gave more than one overlap (before PF2989, only where
    // an accuracy was recorded).
    let rounding = rounding_of_copies(ops.size()).mm();
    let coincide = acc
        .zip(face_acc)
        .map(|(p, q)| p.sum(q))
        .or_else(|| acc.or(face_acc).map(Accuracy::length))
        .map_or(0.0, Length::mm)
        .max(ops.a.resolution().contact().mm());
    let pieces = hits
        .iter()
        .filter(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
        .count();
    let mut bridges: Vec<(Extent1d, f64, Point3)> = Vec::new();
    if pieces > 1
        && let Some(grown) = within(&surface, grown_by(&surface, over, coincide + rounding))
    {
        let (wide, _) = read(&grown, budget)?;
        // The edge's distance from the face's surface over a gap: its normal distance, the
        // foot sought over the whole surface (not only the face's exact box, so a lateral
        // pass beyond the box is not counted), measured at the gap's quarter points
        // (sampled, not a bound; between the samples the gap is bounded only by the wide
        // read): the bridge choice owes Owed::BridgeGap, recorded on the bridged edges
        // (`build::record_bridged`).
        let off = |between: Extent1d| -> Result<(f64, f64), BooleanError> {
            let mut most = (0.0_f64, between.mid());
            for k in 1..4_u8 {
                let t = between.min() + between.length() * f64::from(k) / 4.0;
                let foot = surface
                    .invert(curve.point(t), None, Some(&over), budget, stop)
                    .map_err(|x| BooleanError::of_surface(x, operand, f, NurbsSite::SurfaceFoot))?
                    .into_foot();
                if foot.distance > most.0 {
                    most = (foot.distance, t);
                }
            }
            Ok(most)
        };
        hits = bridged(hits, &wide, coincide - rounding, off)?
            .into_iter()
            .map(|(h, g)| {
                // A gap within the rounding of copies (pieces that met or overlapped, at
                // 0) closed nothing two copies may not already be apart by: not recorded.
                if let (CurveSurfaceHit::Overlap { t }, Some((g, at))) = (&h, g)
                    && g > rounding
                {
                    bridges.push((*t, g, curve.point(at)));
                }
                h
            })
            .collect();
    }
    if let Curve::Line(line) = curve
        && hits
            .iter()
            .any(|h| matches!(h, CurveSurfaceHit::Overlap { .. }))
        && apart_by_own_wall(
            ops,
            side,
            ed.fins().map(|fin| fin.face),
            line.point(interval.mid()),
            fc,
            reach,
            budget,
            stop,
        )?
    {
        hits.retain(|h| !matches!(h, CurveSurfaceHit::Overlap { .. }));
    }
    // PF2234: a line edge proved to cross a sphere twice, its crossings farther apart than the
    // reach (the closed-form roots), is inside the ball between them. The intersector reads a
    // dip shallower than the reach as one touch at the nearest approach; the edge meets the
    // face at its two crossings instead, each placed as any crossing.
    // PF3258: the same for a cylinder, where the edge's faces are planes each of which the
    // plane section reads as crossing the cylinder (`plane_crosses_cylinder`, at the pair's
    // own reach as stage 4 reads it, PF3288): there the face's section with the cylinder
    // crosses the edge at the two roots, and the edge must meet it there (a hole tilted 1e-6
    // into a block's side, 1e-6 past it at the bottom and 1.1e-5 at the top: the side's section
    // is the exact conic, but the bottom edge read one touch, the posts pinched at one vertex).
    // Where a face reads the touch (a pocket a hair into a bore, the touch strip) or no section
    // at all (a plane no deeper than the tolerance into the cylinder over its height, standing
    // off it past the tolerance at one end, PF3288), the touch stands.
    // perf: one closed-form root pair per tangent hit of a line on a sphere; for a cylinder,
    // the root pair, and once per edge-face pair with a tangent hit, the pair accuracy and one
    // plane section per plane face of the edge.
    let planes_cross = if let (Curve::Line(_), Surface::Cylinder(k)) = (curve, fc.surface())
        && hits.iter().any(|h| {
            matches!(
                h,
                CurveSurfaceHit::Point {
                    contact: HitContact::Tangent,
                    ..
                }
            )
        }) {
        let mut all = true;
        for fin in ed.fins() {
            let Some(g) = ops.of(side).face(fin.face) else {
                all = false;
                break;
            };
            let (Surface::Plane(p), Some(pe)) = (g.surface(), g.uv_box()) else {
                all = false;
                break;
            };
            // The pair's reach, as stage 4 reads the pair ([`pair_accuracy`]); a plane face
            // stage 2 has not reached is read at its own accuracy.
            let [pa, pb] = match touched.parts(side, fin.face) {
                Some(pg) => {
                    let faces = match side {
                        Side::A => [(g, pg), (fc, parts)],
                        Side::B => [(fc, parts), (g, pg)],
                    };
                    pair_accuracy(ops, faces, budget, stop)?
                }
                None => match side {
                    Side::A => [g.accuracy(), fc.accuracy()],
                    Side::B => [fc.accuracy(), g.accuracy()],
                },
            };
            let tol = Length::from_mm(ops.coincidence(pa, pb));
            if !scx_ssi::analytic::plane_crosses_cylinder(k, &uv_box, p, &pe, tol) {
                all = false;
                break;
            }
        }
        all
    } else {
        false
    };
    let cylinder_crossings = |t: f64| -> Option<[f64; 2]> {
        let (Curve::Line(l), Surface::Cylinder(k)) = (curve, fc.surface()) else {
            return None;
        };
        if !planes_cross {
            return None;
        }
        crate::faceface::proved_cylinder_crossings(l, *interval, k, t, reach)
    };
    // PF3434: the same for a line on a NURBS face (not read as an analytic kind): the two
    // crossings either side of the tangent hit, each proved by the curve-net solve
    // ([`crate::faceface::net_line_crossings`]), farther apart than the reach; or the one
    // crossing inside the edge where the dip runs past its end.
    let mut net_crossings: Vec<(f64, Vec<scx_surface::NetCrossing>)> = Vec::new();
    if let (Curve::Line(l), Surface::Nurbs(_), false) = (curve, fc.surface(), is_read) {
        for h in &hits {
            if let CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } = *h
                && let Some(x) = crate::faceface::net_line_crossings(
                    l,
                    *interval,
                    fc.surface(),
                    t,
                    reach,
                    budget,
                    stop,
                )
                .map_err(|x| BooleanError::of_surface(x, operand, f, NurbsSite::EdgeSurface))?
            {
                net_crossings.push((t, x.crossings()));
            }
        }
    }
    let hits: Vec<CurveSurfaceHit> = hits
        .into_iter()
        .flat_map(|h| match h {
            CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } if let Some((_, xs)) = net_crossings.iter().find(|(at, _)| *at == t) => xs
                .iter()
                .map(|x| CurveSurfaceHit::Point {
                    t: x.t,
                    uv: x.uv,
                    point: x.point,
                    contact: HitContact::Crossing,
                })
                .collect(),
            CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } if let Some(ts) =
                crate::faceface::proved_crossings(curve, *interval, fc.surface(), t, reach)
                    .or_else(|| cylinder_crossings(t)) =>
            {
                ts.into_iter()
                    .filter_map(|t| {
                        let point = curve.point(t);
                        let uv = match fc.surface() {
                            Surface::Sphere(k) => k.invert(point, Some(&over)).foot().at,
                            Surface::Cylinder(k) => k.invert(point, Some(&over)).foot().at,
                            _ => return None,
                        };
                        Some(CurveSurfaceHit::Point {
                            t,
                            uv,
                            point,
                            contact: HitContact::Crossing,
                        })
                    })
                    .collect()
            }
            // PF3410: a circle edge of a cone or cylinder touching the other across the
            // crescent the pair is one touch over meets it where it meets their generator.
            CurveSurfaceHit::Point {
                t,
                contact: HitContact::Tangent,
                ..
            } if let Some(at) = on_crescent_generator(
                (ops, side),
                ed,
                fc,
                &uv_box,
                (curve, *interval),
                t,
                reach,
                &over,
            ) =>
            {
                vec![at]
            }
            h => vec![h],
        })
        .collect();
    for h in hits {
        match h {
            CurveSurfaceHit::Point {
                t,
                uv,
                point,
                contact,
            } => {
                // A hit on a read face is only located by the reading: a crossing is refined
                // onto the net by the certified curve-net solve from the reading's `t` and the
                // net's foot there (PF2242 ruling: hits left on the read cylinder lay up to
                // its bound off the net, and the loops built on them crossed); one proved
                // within roundings of an end of the edge is at that end. A hit at an end of
                // the edge (the vertex, on the read face within its gap, places it) and a
                // tangent hit (no crossing to prove) keep their point; their uv is the net's
                // foot. The route is the hit's kind, decided before any solve; an unproved
                // crossing is refused by name. A hit whose net foot (certified, over the whole
                // net) is farther than the reach and the reading's bound is no point of the
                // face: the surface read runs on past the net's image (a half-turn net is read
                // over the whole turn, `reading::placed`), the net does not pass there, and the
                // hit is dropped before any solve (pt-9feda7b8: an edge across a boss's
                // half-cylinder meets the read cylinder on its far side too, 5.4 off the net).
                // perf: one foot per hit, and one Newton + Krawczyk solve per crossing, on a
                // read face.
                let (t, uv, point) = match fc.surface() {
                    Surface::Nurbs(net) if is_read => {
                        let (foot, _, d) = surface_foot(fc, fside, point, budget, stop)?;
                        if d > reach + gap {
                            continue;
                        }
                        if contact == HitContact::Crossing
                            && t != interval.min()
                            && t != interval.max()
                        {
                            budget.charge(1)?;
                            let x = scx_surface::net_crossing(curve, *interval, net, t, foot)
                                .ok_or(BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                                    operand,
                                    at: Entity::Face(f),
                                    site: NurbsSite::EdgeSurface,
                                }))?;
                            (x.t, x.uv, x.point)
                        } else {
                            (t, foot, point)
                        }
                    }
                    _ => (t, uv, point),
                };
                // PF670 edge-level R2 (the coordinator's 12-06 ruling for boolean48's slice
                // 2): an edge of a wall crossing the other wall inside their band, where the
                // two walls are one surface to within the band's bound, meets it at no
                // determined place; it lies on that wall over the band (an overlap), and the
                // band's own pieces and ruling ends (stage 4) place it. No contact is made.
                if contact == HitContact::Crossing
                    && in_band_of((ops, side, touched), ed, fc, &uv_box, point, reach)
                {
                    // A straight rim of a plane face inside a plane band end to end (PF3261,
                    // PF3262: a cap's band taking the whole cap, a gap narrower than the
                    // tolerance past it folded in) lies on the other face over its whole
                    // length: the band is one place of the two faces, and no band-end line
                    // crosses the rim to place it (cap-review-5 FIX 4: the cap's side rims
                    // were placed nowhere, the face it lies on kept whole over the cap).
                    if let Curve::Line(_) = curve
                        && in_plane_band_end_to_end(
                            (ops, side, touched),
                            ed,
                            fc,
                            &uv_box,
                            point,
                            reach,
                        )
                    {
                        spans.push(Span {
                            side,
                            edge: e,
                            face: f,
                            t: *interval,
                            ranged,
                            read: reach + gap,
                            bridged: None,
                        });
                    }
                    continue;
                }
                let s = fc.contains_uv(uv).ok_or_else(|| undecided(fc, fside, f))?;
                // The boundary first, as stage 4 places a sample (`faceface::place`): a
                // point within coincidence of a boundary edge or vertex is on it, whatever
                // the rounding of the uv test says. A crossing at a face's rim in a tilted
                // frame reads a hair outside the region and was dropped (BO-tilt, 81 §34).
                // PF605: a hit at an end of the edge is the edge's vertex there, on the
                // boundary as that vertex is.
                let end = if t == interval.min() {
                    Some(ed.ends()[0])
                } else if t == interval.max() {
                    Some(ed.ends()[1])
                } else {
                    None
                };
                // PF1745: the point's own walls (the edge's faces, or at an end every face at
                // its vertex) may keep it apart from the face, as at the vertex itself (`vf`).
                // perf: only where the reach is wider than the resolution (recorded accuracy).
                // PF2882: an end at a sphere's pole whose sphere crosses the face beyond the
                // reach is apart from it, as at the pole itself (`vf`).
                if let Some(v) = end
                    && pole_apart(
                        ops,
                        side,
                        v,
                        fc,
                        (!is_read).then_some(uv),
                        reach,
                        budget,
                        stop,
                    )?
                {
                    continue;
                }
                let walls = match end {
                    _ if !wider_than_resolution(ops, reach) => Vec::new(),
                    Some(v) => walls_at(ops.of(side), v),
                    None => ed.fins().map(|g| g.face).collect(),
                };
                if apart_by_own_wall(
                    ops,
                    side,
                    walls.iter().copied(),
                    point,
                    fc,
                    reach,
                    budget,
                    stop,
                )? {
                    continue;
                }
                let mut near =
                    boundary_near(ops, touched, fside, f, point, acc, end, budget, stop)?;
                // PF1745: a straight rim edge that crosses one of the point's own planar
                // walls inside it farther than the reach from the point is apart from it there.
                // PF2234: a rim edge inside the ball of a sphere the hit's edge lies on, between
                // its two crossings, is not met there: the crossings' contacts answer for it.
                // The hit, on that rim by the boundary-first reading, is then no contact with
                // the face either, however the rounding of the uv test reads it (PF4075 fix: a
                // ball's seam over a block's edge turned off the axes read `Inside` 4.8e-13
                // from the rim, a face contact the lying run's pieces never hold; `Near` on
                // the axes, dropped).
                let mut own_ball = false;
                if let Near::Edges(list) = &mut near {
                    list.retain(|x| !pierces_apart(ops, side, &walls, point, x.0, reach));
                    // PF3553: but for a tangent hit on a rim edge dipping surely under the
                    // resolution into the ball. The depth rule reads the edge's pass through the
                    // face no deeper than the coincidence as one touch at its deepest point;
                    // within the coincidence of a rim edge that the edge runs along there (a
                    // sphere's seam 3e-6 over a block's rim edge, which dips 3e-6 into the ball),
                    // the touch is the rim's, as for any hit there (module docs), so the merge
                    // cuts the rim where it cuts the seam. Dropped, the touch was the face's
                    // alone, the seam's run along the rim was cut at it and the rim's was not
                    // (`imprint_piece`). A rim at the resolution's depth or deeper is dropped as
                    // before (12-10 (e)).
                    let tangent = contact == HitContact::Tangent;
                    let rim = list.len();
                    list.retain(|x| {
                        !inside_own_ball(ops, side, ed, x.0, x.1, reach)
                            || (tangent && shallow_in_own_ball(ops, side, ed, x.0, x.1))
                    });
                    own_ball = rim > 0 && list.is_empty();
                }
                if own_ball {
                    continue;
                }
                if matches!(&near, Near::Edges(list) if list.is_empty()) {
                    near = Near::Clear;
                }
                if s == UvSide::Outside && matches!(near, Near::Clear) {
                    continue;
                }
                let tangent = contact == HitContact::Tangent;
                // A curved NURBS edge touching the face (a lofted or swept rim grazing it) is
                // built as the pin builds any curve's tangent hit: a touching contact, which
                // owes the proof that imprint's topology there is right (80 `BO41` as built).
                let touch = (tangent && matches!(curve, Curve::Nurbs(n) if n.degree() > 1))
                    .then_some(Owed::NurbsEdgeFoot);
                let mine = Member {
                    on: On::Edge { edge: e, t },
                    point,
                };
                match near {
                    // The vertex tests answer there, and say nothing of a touch: a tangent
                    // hit at the vertex is a touching contact with it, so the merged point
                    // there is a touch (PF46: two parallel cylinders' rims touching at
                    // their seam vertices). Where the edge ends at that vertex, the two
                    // vertices place the point and nothing is read on the edge, so a curved
                    // NURBS edge owes no `NurbsEdgeFoot` there (PF660).
                    Near::Vertex(v, at, r) => {
                        if tangent {
                            let placed = touch.is_some()
                                && ed.ends().into_iter().any(|w| meet(ops, side, w, v));
                            contacts.push(
                                Contact::of(
                                    side,
                                    mine,
                                    Member {
                                        on: On::Vertex(v),
                                        point: at,
                                    },
                                    r,
                                    true,
                                )
                                .owing(
                                    touch.filter(|_| !placed),
                                    side,
                                    e,
                                ),
                            );
                        }
                    }
                    Near::Edges(near) => {
                        contacts.extend(near.into_iter().map(|(edge, t2, foot, r, owed)| {
                            Contact::of(
                                side,
                                mine,
                                Member {
                                    on: On::Edge { edge, t: t2 },
                                    point: foot,
                                },
                                r,
                                tangent,
                            )
                            .owing(owed, fside, edge)
                            .owing(touch, side, e)
                        }));
                    }
                    Near::Clear if s == UvSide::Inside => contacts.push(
                        Contact::of(
                            side,
                            mine,
                            Member {
                                on: On::Face { face: f, uv },
                                point: fc.surface().point(uv),
                            },
                            reach,
                            tangent,
                        )
                        .owing(touch, side, e),
                    ),
                    // A hit past the face's uv box by up to the reach has its uv clamped
                    // onto the box's side (`intersect_curve`), which reads `Near` the rim
                    // there. Where `surface(uv)` then lies farther from the hit than the
                    // reach, the hit is past the face, not on its boundary, and no boundary
                    // entity is near for that reason (research 74 §78, PF941: a box edge
                    // 1.00025e-5 past a near-coincident face's corner, just beyond reach).
                    Near::Clear if point.distance(fc.surface().point(uv)) > reach + gap => {}
                    // A hit on the rim (its foot within rounding of a rim vertex or edge) that
                    // is farther than the coincidence from every rim entity is not on the
                    // boundary, as the vertex and edge tests decide there: no contact. The hit
                    // is within the reach of the face's point and a hair past that of the rim
                    // entity at the same place, by the rounding between the two (#18301: a
                    // hole's rim 1e-5 inside a cone's top rim, the two seams lined up).
                    Near::Clear => {
                        let foot = fc.surface().point(uv);
                        let rim =
                            boundary_near(ops, touched, fside, f, foot, acc, None, budget, stop)?;
                        if matches!(rim, Near::Clear) {
                            return Err(near_without(fside, f));
                        }
                    }
                }
            }
            CurveSurfaceHit::Overlap { t } => {
                for end in [t.min(), t.max()] {
                    if let Some(c) = inner_end(
                        ops,
                        touched,
                        side,
                        e,
                        f,
                        (curve, interval),
                        end,
                        (acc, reach + gap),
                        budget,
                        stop,
                    )? {
                        contacts.push(c);
                    }
                }
                spans.push(Span {
                    side,
                    edge: e,
                    face: f,
                    t,
                    ranged,
                    read: reach + gap,
                    bridged: bridges.iter().find(|b| b.0 == t).map(|b| (b.1, b.2)),
                });
            }
        }
    }
    Ok((contacts, spans))
}

/// The contact at the end `t` of a span of edge `e` (of `side`) on face `f` of the other side,
/// where that end lies inside the face, clear of its boundary, and is no end of the edge: the
/// edge leaves the face's surface there (a crease of a ruled sheet, PF1075), so the span's end
/// is a point where edge and face meet, as a crossing is (the pin's range solution ends are
/// points of the classification). An end on the face's boundary is the boundary's own contact,
/// and an end of the edge its vertex's ([`vf`]). `reach` is the span's reading distance.
#[expect(clippy::too_many_arguments, reason = "the stage's read-only context")]
fn inner_end(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    e: EdgeId,
    f: FaceId,
    (curve, interval): (&Curve, &Extent1d),
    t: f64,
    (acc, reach): (Option<Accuracy>, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Contact>, BooleanError> {
    let fside = side.other();
    let Some(fc) = ops.of(fside).face(f) else {
        return Ok(None);
    };
    let p = curve.point(t);
    // An end of the edge (by its point: a span end is read a rounding off the interval's)
    let coincidence = ops.coincidence(acc, None);
    if [interval.min(), interval.max()]
        .into_iter()
        .any(|x| curve.point(x).distance(p) <= coincidence)
    {
        return Ok(None);
    }
    let foot = face_foot(fc, fside, p, budget, stop)?;
    if !(foot.distance <= reach && foot.side == Some(UvSide::Inside)) {
        return Ok(None);
    }
    let near = boundary_near(ops, touched, fside, f, foot.point, acc, None, budget, stop)?;
    if !matches!(near, Near::Clear) {
        return Ok(None);
    }
    Ok(Some(Contact::of(
        side,
        Member {
            on: On::Edge { edge: e, t },
            point: p,
        },
        Member {
            on: On::Face {
                face: f,
                uv: foot.uv,
            },
            point: foot.point,
        },
        reach,
        false,
    )))
}

/// The part of the NURBS edge `curve` over `interval` along which it is a boundary edge of a
/// face with `parts` in `body`: the whole edge but for rounding at its ends. `None` where no
/// boundary edge is the same curve, and the caller searches.
///
/// Two halves of one cut each carry the cut's traced curve, so joining them meets a traced
/// edge of one half with a face of the other that the same trace bounds. The
/// pin drops the edge to the surface by tracing it (`surface_drop_curve`).
///
/// Certificate: the two curves are within `reach` of each other at every shared parameter
/// ([`distance_within`]), and a face's boundary edge lies on its closed face, so the edge lies
/// on the face there as far as any point of it near the boundary does ([`boundary_near`]).
/// Nothing is sampled. The nets are compared first, so another curve costs a few flops.
pub(crate) fn own_edge(
    body: &Brep,
    parts: &Parts,
    curve: &Curve,
    interval: &Extent1d,
    reach: f64,
) -> Option<Extent1d> {
    let Curve::Nurbs(k) = curve else {
        return None;
    };
    parts.edges.iter().find_map(|&o| {
        let EdgeShape::Curve {
            curve: Curve::Nurbs(m),
            interval: oi,
        } = body.edge(o)?.shape()
        else {
            return None;
        };
        let alike = k.degree() == m.degree()
            && k.points().len() == m.points().len()
            && k.points()
                .iter()
                .zip(m.points())
                .all(|(p, q)| Point3::from(*p).distance(Point3::from(*q)) <= reach);
        if !alike {
            return None;
        }
        let t = interval.intersect(*oi)?;
        // Each end may fall short of the interval's by the rounding of a parameter there: the
        // knot rounding, KNOT_RANGE_SLACK (64 ulps) times max(|end|, 1). Two cuts' parameters
        // for one point differ by no more.
        let ends = |x: f64| KNOT_RANGE_SLACK * x.abs().max(1.0);
        let whole = t.min() - interval.min() <= ends(interval.min())
            && interval.max() - t.max() <= ends(interval.max());
        (whole && distance_within(k, m, [t.min(), t.max()]).is_ok_and(|d| d <= reach)).then_some(t)
    })
}

/// What of a face's boundary lies within coincidence of a point.
enum Near {
    /// A boundary vertex, its point and the coincidence distance: the vertex tests answer
    /// there.
    Vertex(VertexId, Point3, f64),
    /// Boundary edges, inside them, and no vertex: each edge, its parameter, foot, the
    /// coincidence distance, and the proof the foot owes.
    Edges(Vec<(EdgeId, f64, Point3, f64, Option<Owed>)>),
    /// Nothing.
    Clear,
}

/// The boundary of `face` of `side` near `p`, a point on an entity of the other side with
/// accuracy `acc`.
fn boundary_near(
    ops: Operands<'_>,
    touched: &Touched,
    side: Side,
    face: FaceId,
    p: Point3,
    acc: Option<Accuracy>,
    at: Option<VertexId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Near, BooleanError> {
    let Some(parts) = touched.parts(side, face) else {
        return Ok(Near::Clear);
    };
    let body = ops.of(side);
    // PF605: a point that is the other side's vertex `at` is on a boundary vertex or edge
    // as that vertex is, by the pair's one verdict ([`vv`], [`vertex_on_edge`]).
    let mine = side.other();
    for v in parts.vertices.iter().filter_map(|&v| body.vertex(v)) {
        let reach = ops.coincidence(recorded(v.accuracy()), acc);
        let on = match at {
            Some(w) => meet(ops, mine, w, v.id()),
            None => v.point().distance(p) <= reach,
        };
        if on {
            return Ok(Near::Vertex(v.id(), v.point(), reach));
        }
    }
    let mut near = Vec::new();
    if let Some(w) = at {
        for &e in &parts.edges {
            if let Some((f, reach)) = vertex_on_edge(ops, mine, w, e, budget, stop)? {
                near.push((e, f.t, f.point, reach, f.owed));
            }
        }
        return Ok(if near.is_empty() {
            Near::Clear
        } else {
            Near::Edges(near)
        });
    }
    for ed in parts.edges.iter().filter_map(|&e| body.edge(e)) {
        let reach = ops.coincidence(recorded(ed.accuracy()), acc);
        if !ed
            .bounding_box()
            .is_some_and(|b| b.contains_point(p, reach))
        {
            continue;
        }
        if let Some(f) = edge_foot(ed, side, p, reach, budget, stop)?
            && f.distance <= reach
        {
            near.push((ed.id(), f.t, f.point, reach, f.owed));
        }
    }
    Ok(if near.is_empty() {
        Near::Clear
    } else {
        Near::Edges(near)
    })
}

/// The boundary test of face `face` of `side` could not place a point. A face bounded by a
/// NURBS edge (a traced intersection, 73 §25) is the step 5 work [`BooleanUnsupported::Nurbs`]
/// names, refused at that edge; otherwise the method failed.
fn undecided(fc: Face<'_>, side: Side, face: FaceId) -> BooleanError {
    let nurbs = fc.uses().map(scx_brep::Use::edge).find(|e| {
        matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Nurbs(_),
                ..
            }
        )
    });
    match nurbs {
        Some(e) => BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: side.operand(),
            at: Entity::Edge(e.id()),
            site: NurbsSite::PointInFace,
        }),
        None => BooleanError::Defect(BooleanDefect::UvUndecided {
            operand: side.operand(),
            face,
        }),
    }
}

const fn near_without(side: Side, face: FaceId) -> BooleanError {
    BooleanError::Defect(BooleanDefect::NearWithoutBoundary {
        operand: side.operand(),
        face,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod parts_tests {
    use std::sync::Arc;

    use scx_brep::{Brep, Document, EdgeId, FaceId};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::{Made, block};

    use super::{Parts, face_accuracy_for_edge, pair_accuracy};
    use crate::geom::{Operands, Side};

    /// The top edge of a block's `top` face whose ends both have `y`.
    fn top_edge(body: &Brep, top: FaceId, y: f64) -> EdgeId {
        body.face(top)
            .unwrap()
            .uses()
            .find(|u| {
                let e = u.edge();
                (e.start().point().y - y).abs() + (e.end().point().y - y).abs() < 1e-9
            })
            .unwrap()
            .edge()
            .id()
    }

    /// A block of side `s` at `(x, y, z)`.
    fn at(
        x: f64,
        y: f64,
        z: f64,
        s: f64,
        doc: Document,
    ) -> Made<scx_testkit::bodies::made::BlockFaces> {
        let frame = Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        block(&frame, [Length::from_mm(s); 3], &doc).unwrap()
    }

    /// The unit block B with its top edge on y = 1 recorded 1e-3, and its top face.
    fn recorded_b(doc: Document) -> (Brep, FaceId) {
        let made = at(0.0, 0.0, 0.0, 1.0, doc);
        let far = top_edge(&made.body, made.faces.top, 1.0);
        let mut d = made.body.edit();
        d.edge_mut(far).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        (
            d.finish(&doc).map_err(|u| u.cause).unwrap().0,
            made.faces.top,
        )
    }

    /// Research 98 (PF2329 S3, `Parts`): a face's edge record counts only near that edge.
    /// B's top edge on y = 1 records 1e-3 (B's pcurves are exact). A 0.2 block standing on
    /// B's top at y 0.1..0.3 meets it within the resolution's reach (every edge record of
    /// the face made it 1e-3); one at y 0.8..1.0, on the recorded edge, within its record.
    #[test]
    fn a_face_pair_reads_an_edge_record_only_near_that_edge() {
        let doc = Document::default();
        let (b, top) = recorded_b(doc);
        let gb = b.face(top).unwrap();
        let pb = Parts::of(gb);
        assert_eq!(pb.off_vertices, None);
        assert_eq!(pb.wide_edges.len(), 1);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let reach = |y: f64, budget: &mut Budget| {
            let a = at(0.4, y, 0.8, 0.2, doc);
            let fa = a.body.face(a.faces.top).unwrap();
            let pa = Parts::of(fa);
            let ops = Operands { a: &a.body, b: &b };
            let [_, acc] = pair_accuracy(ops, [(fa, &pa), (gb, &pb)], budget, &stop).unwrap();
            acc
        };
        assert_eq!(reach(0.1, &mut budget), None);
        let at_edge = reach(0.8, &mut budget).unwrap();
        assert!(at_edge.length().mm() >= 1e-3, "{at_edge:?}");
    }

    /// Research 98 (PF2329 S3, `face_accuracy_for_edge`): the other side's edge reads a
    /// face's edge record only where it comes near that edge. A's top edge on y = 0.1 reads
    /// B's top at its pcurve bounds; A's top edge on y = 1.0 reads B's edge's 1e-3.
    #[test]
    fn an_edge_reads_a_face_edge_record_only_near_that_edge() {
        let doc = Document::default();
        let (b, top) = recorded_b(doc);
        let pb = Parts::of(b.face(top).unwrap());
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let read = |y0: f64, y: f64, budget: &mut Budget| {
            let a = at(0.4, y0, 0.8, 0.2, doc);
            let e = top_edge(&a.body, a.faces.top, y);
            let ops = Operands { a: &a.body, b: &b };
            face_accuracy_for_edge(ops, &pb, Side::B, e, budget, &stop).unwrap()
        };
        assert_eq!(read(0.1, 0.1, &mut budget), None);
        let at_edge = read(0.8, 1.0, &mut budget).unwrap();
        assert!(at_edge.length().mm() >= 1e-3, "{at_edge:?}");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod pole_tests {
    use scx_brep::{Brep, Document};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::Surface;
    use scx_testkit::bodies::made::{block, sphere};

    use super::pole_apart;
    use crate::geom::{Operands, Side};

    fn ball(c: Point3, doc: Document) -> Brep {
        let at = Frame::new(c, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        sphere(&at, Length::from_mm(5.0), &doc).unwrap().body
    }

    /// Whether A's north pole (at (0, 0, 10)) is read apart from B's one face.
    fn north_pole_apart(b: Point3) -> bool {
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
        let (a, b) = (ball(Point3::new(0.0, 0.0, 5.0), doc), ball(b, doc));
        let ops = Operands { a: &a, b: &b };
        let pole = a
            .vertices()
            .find(|v| v.point().distance(Point3::new(0.0, 0.0, 10.0)) < 1e-9)
            .expect("north pole")
            .id();
        let face = b.faces().next().expect("one face");
        let reach = ops.coincidence(None, None);
        pole_apart(
            ops,
            Side::A,
            pole,
            face,
            None,
            reach,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// PF6219: A's north pole against two walls of B, the block at `corner` of `size`, each
    /// the plane where coordinate `axis` (0 x, 1 y) is `at` (resolution 1e-5): whether it is
    /// read apart from each.
    fn north_pole_by_walls(corner: Point3, size: [f64; 3], walls: [(usize, f64); 2]) -> [bool; 2] {
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
        let a = ball(Point3::new(0.0, 0.0, 5.0), doc);
        let at = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
        let b = block(&at, size.map(Length::from_mm), &doc).unwrap().body;
        let ops = Operands { a: &a, b: &b };
        let pole = a
            .vertices()
            .find(|v| v.point().distance(Point3::new(0.0, 0.0, 10.0)) < 1e-9)
            .expect("north pole")
            .id();
        let reach = ops.coincidence(None, None);
        walls.map(|(axis, at)| {
            let wall = b
                .faces()
                .find(|f| match f.surface() {
                    Surface::Plane(pl) => {
                        let (o, n) = (pl.frame().origin(), *pl.frame().z());
                        let [oa, na] = [[o.x, o.y, o.z][axis], [n.x, n.y, n.z][axis]];
                        (oa - at).abs() < 1e-12 && na.abs() > 0.5
                    }
                    _ => false,
                })
                .expect("the wall");
            pole_apart(
                ops,
                Side::A,
                pole,
                wall,
                None,
                reach,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        })
    }

    /// PF6219: the strip `|x| < d`, `d` the resolution: the pole stands the reach from each
    /// wall, the walls `2d` apart (beyond the reach): it is between them, on neither.
    #[test]
    fn a_pole_between_two_walls_beyond_the_reach_apart_is_apart_from_both() {
        let d = 1e-5;
        let got = north_pole_by_walls(
            Point3::new(-d, -20.0, -20.0),
            [2.0 * d, 40.0, 40.0],
            [(0, -d), (0, d)],
        );
        assert_eq!(got, [true; 2]);
    }

    /// PF6219: two walls meeting at an edge by the pole (a block's corner `x, y >= -d`): the
    /// pole is within the reach of both, but they close about it (the edge is within the
    /// reach too), so it is between neither pair: not apart.
    #[test]
    fn a_pole_by_two_walls_meeting_at_an_edge_is_not_apart() {
        let d = 1e-5;
        let got = north_pole_by_walls(
            Point3::new(-d, -d, -20.0),
            [40.0, 40.0, 40.0],
            [(0, -d), (1, -d)],
        );
        assert_eq!(got, [false; 2]);
    }

    /// PF6219 review (zzRF): walls one zone each side of both poles of a ball (radius 10 at
    /// the origin), tilted (normal (0.6, 0.8, 0)) and placed from a corner 1e4 away: the
    /// pole's height off them is not known exactly, so no clearance is claimed: refused at
    /// each pole, against either wall.
    #[test]
    fn both_poles_between_tilted_walls_placed_from_far_are_refused() {
        let doc = Document::with_resolution(Resolution::new(Length::from_mm(1e-5)).unwrap());
        let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let a = sphere(&at, Length::from_mm(10.0), &doc).unwrap().body;
        let z = 1e-5;
        let n = Vec3::new(0.6, 0.8, 0.0);
        let along = Vec3::new(-0.8, 0.6, 0.0);
        let corner = Point3::ORIGIN - n * z - along * 1e4 - Vec3::Z * 20.0;
        let frame = Frame::new(corner, Vec3::Z, n).unwrap();
        let b = block(&frame, [2.0 * z, 2e4, 40.0].map(Length::from_mm), &doc)
            .unwrap()
            .body;
        let ops = Operands { a: &a, b: &b };
        let reach = ops.coincidence(None, None);
        let walls: Vec<_> = b
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(pl) => pl.frame().z().dot(n).abs() > 0.99,
                _ => false,
            })
            .collect();
        assert_eq!(walls.len(), 2);
        for pole in [Point3::new(0.0, 0.0, 10.0), Point3::new(0.0, 0.0, -10.0)] {
            let v = a
                .vertices()
                .find(|v| v.point().distance(pole) < 1e-9)
                .expect("the pole")
                .id();
            for &wall in &walls {
                let got = pole_apart(
                    ops,
                    Side::A,
                    v,
                    wall,
                    None,
                    reach,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert!(
                    matches!(
                        got,
                        Err(crate::BooleanError::Unsupported(
                            crate::BooleanUnsupported::PoleBetweenFaces { vertex, .. }
                        )) if vertex == v
                    ),
                    "{pole:?}: {got:?}"
                );
            }
        }
    }

    /// PF2882: in the band of a shallow crossing (B 4e-3 aside, square to the axes) the pole
    /// stands 1.6e-6 from B, its crossing 2e-3 on: apart.
    #[test]
    fn a_pole_in_a_shallow_crossings_band_is_apart() {
        assert!(north_pole_apart(Point3::new(4e-3, 0.0, 5.0)));
    }

    /// PF2882 review counter-case: B resting on A's pole, 1e-11 into it and 1e-6 aside. To
    /// first order (height 1e-11, normals 2e-7 apart) the crossing is 5e-5 on, beyond the
    /// reach; but both balls bend, and the true section is a circle of radius 7.07e-6 about
    /// a point 5e-7 from the pole, all within the reach. Not apart.
    #[test]
    fn a_pole_a_ball_rests_on_is_not_apart() {
        assert!(!north_pole_apart(Point3::new(1e-6, 0.0, 15.0 - 1e-11)));
    }
}
