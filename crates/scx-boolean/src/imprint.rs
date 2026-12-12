// Written for solidcorex. Apache-2.0.
//! Stage 5: imprint (BO3, 72 §14.26).
//!
//! Into `a.edit()`: every face of both operands split by the sections and lying pieces
//! stage 4 found, every new edge with its exact pcurve on each face it bounds, and a copy
//! of `b`'s faces sharing the new edges and vertices with `a`'s. Nothing is classified or
//! removed: the draft holds both operands whole, cut where they meet, for BO4.
//!
//! - **Vertices.** Each merged point is one draft vertex: `a`'s vertex when it is one (a
//!   `b` vertex there is recorded `coincident` onto it), a copy of `b`'s when only `b` has
//!   one, else a new vertex at the point, `Measured` by its gap when above the zone. Every
//!   other vertex of `b` is copied.
//! - **Edges.** Each operand edge is cut at the merged points inside it, in parameter
//!   order. An edge of `a` keeps its id for the first piece; the others are new, from it.
//!   Every piece of `b`'s is new, except one that runs along a piece of `a`'s (a lying
//!   piece `along` an edge): that piece is `a`'s, `b`'s edge recorded `coincident` onto
//!   it. Each section is a new edge between its merged points (a closed one no point lies
//!   on gets a new vertex at its start), from both faces. An edge whose curve ends farther
//!   from its vertex than the two reaches allow records the gap as its accuracy.
//! - **Faces.** A face with no cut keeps its loops; a use of a split edge becomes the
//!   pieces' uses with the same pcurve over each piece's interval, so the bits stay (72 §9
//!   row 5). A use of a piece shared with `a` gets the exact pcurve on the face.
//!   A face with cuts is traced: each boundary piece and each cut, both ways, is a
//!   half-edge, and at each vertex the next half-edge is the first one clockwise from the
//!   way back, about the surface's normal there (`S_u x S_v`, so the face lies on the
//!   left as its uv loops run counter-clockwise). Each cycle is written alone by
//!   [`Draft::fitted_loops_alone`]: exact pcurves where they exist, and otherwise a
//!   B-spline fitted to D10's aim, accepted only when certified within D10's sum (BO24,
//!   [`certified`]); a counter-clockwise one in uv bounds a piece, a clockwise one
//!   is a hole of the smallest piece around it. A pole the cycle passes gets the face's
//!   collapsed edge there, and each further pass of it a new collapsed edge (a face uses
//!   an edge once per sense). `a`'s piece holding the face's first boundary use keeps its
//!   id.
//! - **Lineage** (72 §5.6). `derive` from the face or edge cut for each new piece of `a`,
//!   from `b`'s entity (as operand 1) for each copy, and from both faces for a section;
//!   a new vertex from every entity through its point.
//!
//! Not here: a seam the cut faces' pieces cross stays an edge between two pieces (BO4's
//! merge joins them), and an edge with more than two fins keeps them in the order they
//! were added (BO4 removes faces before the body is finished).

use core::f64::consts::TAU;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::owing;
use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, ExactLoop, FaceId, FaceRecord,
    FitCause, FittedUse, Given, LoopRecord, Origin, PcurveWriteError, RegionId, ShellId,
    ShellRecord, UseGeom, UvSide, VertexId, VertexRecord,
};
use scx_curve::{Curve, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Proofs, Reads, Recorded};
use scx_num::certified::gamma;
use scx_num::domain::Clamp;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::atan2;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::CurveBound;
use scx_surface::{Aim, Bracket, GapError, Short, Surface, curve_surface_gap_then};

use crate::boolean::Interference;
use crate::contact::On;
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::faceface::FaceFace;
use crate::geom::{Operands, Side, accuracy_near};
use scx_curve::circle_gap::distance_range;

/// Two directions closer than this, in radians, are one: the chords decide.
const TIE: f64 = 1e-7;

/// The fraction of a half-edge its chord runs over, for ties.
const CHORD: f64 = 1.0 / 64.0;

/// The fraction of a half-edge from its end over which [`next`] reads where two tied
/// curves part: half, so the chord's length still rises along it (an arc's to its
/// diameter).
const REACH: f64 = 0.5;

/// A half-edge's end and its chord from there ([`Build::chord_at`]).
type Chord = Option<(Point3, Vec3)>;

/// What the imprint built: the draft, and where each operand face went.
#[derive(Debug, Clone)]
pub(crate) struct Imprint {
    /// `a.edit()`, cut, with `b`'s faces copied in.
    pub(crate) draft: Draft,
    /// Each operand face's pieces in the draft, by side and face, ascending.
    pub(crate) pieces: BTreeMap<(Side, FaceId), Vec<FaceId>>,
    /// The new edges where the operands cross: the sections and the lying pieces inside a
    /// face, ascending. BO4's classification starts from them.
    pub(crate) cuts: Vec<EdgeId>,
    /// Each stage-4 section's edge, in the sections' order: it runs along the section's
    /// curve over its span, so a use of it in its own sense runs along the curve.
    pub(crate) sections: Vec<EdgeId>,
    /// Each stage-3 merged point's draft vertex, in the points' order.
    pub(crate) points: Vec<VertexId>,
    /// Each stage-4 lying piece's draft edge, in the pieces' order, where it is a cut
    /// (inside the face, `along` none).
    pub(crate) lying: Vec<Option<EdgeId>>,
    /// The lying pieces' edges that a crossing section was folded into
    /// ([`Build::doubled`], `PF2794`), ascending: each stands for that section, a crossing of
    /// the face it lies on with the operand's own faces, not a contact along it.
    pub(crate) folded: Vec<EdgeId>,
    /// The draft edges that are pieces of a curved NURBS operand edge a sample or contact
    /// was placed on through its foot ([`FaceFace::feet`]), ascending: the result records
    /// them [`Basis::Sampled`] ([`Imprint::record_sampled`]).
    pub(crate) sampled: Vec<(EdgeId, bool)>,
    /// The draft edges that are pieces of a boundary edge a piece was read as running along
    /// by its samples alone ([`FaceFace::runs`]), ascending: the result records them
    /// [`Basis::Sampled`] owing [`Owed::RunAlongSampled`].
    pub(crate) runs: Vec<EdgeId>,
    /// The draft edges that are pieces of a boundary edge a piece was proved along only by
    /// the pin's retry ([`FaceFace::retried`]), ascending: the result records them
    /// [`Basis::Sampled`] owing [`Owed::PinRetry`] (RD1), where they owe nothing else.
    pub(crate) retried: Vec<EdgeId>,
    /// For each face pair of [`FaceFace::sampled`], the proof it owes and the draft edges to
    /// record it on, the nearest to the answer first: the pair's sections, then the pieces of
    /// the two faces' boundary edges. Then, for each edge of [`FaceFace::undecided`],
    /// [`Owed::ScxRetry`] and that edge's pieces: recorded once each, on the whole draft
    /// where none of them is left.
    pub(crate) pairs: Vec<(Owed, Vec<EdgeId>)>,
    /// The edges of each merged face the build wrote only after its first splice walk was
    /// refused (`build::splice`'s chain: seams kept, the run-on, slits), to record owing
    /// [`Owed::ScxRetry`] (PF1251), one edge per face as a pair's.
    pub(crate) spliced_late: Vec<Vec<EdgeId>>,
    /// Each stage-2 span bridged across a gap ([`Span::bridged`](crate::contact::Span::bridged),
    /// PF3002): the draft pieces of its edge over the span, the gap, and the edge's point
    /// there. The result records the gap as a sampled accuracy owing `BridgeGap`, with a
    /// warning (12-10 sub-resolution ruling (d), [`crate::build`]).
    pub(crate) bridged: Vec<(Vec<EdgeId>, f64, Point3)>,
    /// The caller's proofs (`cx.settings.proofs`), for the pcurve writer (PF2481): under
    /// [`Proofs::Defer`] a fit or given trim seen well within its aim is not proved.
    pub(crate) proofs: Proofs,
    /// The face pairs stage 4 answered by their opened mouth ([`FaceFace::opened`]): a piece
    /// of one between the mouth's edges lies within the zone of the other (PF2786).
    pub(crate) opened: BTreeSet<[FaceId; 2]>,
}

impl Imprint {
    /// Records each of [`Imprint::sampled`] the draft still holds as
    /// [`Basis::Sampled`] owing [`Owed::NurbsEdgeFoot`], its accuracy kept (none is zero,
    /// the same reach): the result was built from a point placed on it unproven, as the pin
    /// builds it (80 `BO23k` as built). Run last, just before the draft is finished, so no
    /// test of the operation reads the records. Then each of [`Imprint::pairs`], on one edge.
    pub(crate) fn record_sampled(&mut self) {
        for &(id, ranged) in &self.sampled {
            let Some(e) = self.draft.edge_mut(id) else {
                continue;
            };
            let sampled = if ranged {
                Basis::Sampled {
                    owed: Owed::CoincidentRange,
                }
            } else {
                Basis::Sampled {
                    owed: Owed::NurbsEdgeFoot,
                }
            };
            e.accuracy = Some(owing(sampled, e.accuracy.as_deref()));
        }
        for &id in &self.runs {
            if let Some(e) = self.draft.edge_mut(id) {
                let sampled = Basis::Sampled {
                    owed: Owed::RunAlongSampled,
                };
                e.accuracy = Some(owing(sampled, e.accuracy.as_deref()));
            }
        }
        for (owed, edges) in &self.pairs {
            record_pair(&mut self.draft, *owed, edges);
        }
        for edges in &self.spliced_late {
            record_pair(&mut self.draft, Owed::ScxRetry, edges);
        }
        // An edge keeps one owed proof: one already owing (an unproved run along, a sampled
        // foot) owes more than the retry that proved it.
        for &id in &self.retried {
            if let Some(e) = self.draft.edge_mut(id)
                && e.accuracy.as_ref().is_none_or(|r| r.basis.owed().is_none())
            {
                let retry = Basis::Sampled {
                    owed: Owed::PinRetry,
                };
                e.accuracy = Some(owing(retry, e.accuracy.as_deref()));
            }
        }
    }
}

/// Records a sampled face pair's `owed` on the first of `edges` the draft still holds, or
/// of the whole draft where it holds none. An edge keeps one owed proof, so one that owes
/// another is passed over while there is an edge that owes none; a pair one of `edges`
/// already records is left as it is.
fn record_pair(draft: &mut Draft, owed: Owed, edges: &[EdgeId]) {
    let of = |id: EdgeId| {
        let e = draft.edge(id)?;
        Some((id, e.accuracy().and_then(|r| r.basis.owed())))
    };
    let near: Vec<_> = edges.iter().copied().filter_map(of).collect();
    if near.iter().any(|&(_, o)| o == Some(owed)) {
        return;
    }
    let all = || draft.edges().filter_map(|e| of(e.id()));
    let free = |o: &(EdgeId, Option<Owed>)| o.1.is_none();
    let Some((id, _)) = near
        .iter()
        .copied()
        .find(free)
        .or_else(|| all().find(free))
        .or_else(|| near.first().copied())
        .or_else(|| all().next())
    else {
        return;
    };
    if let Some(e) = draft.edge_mut(id) {
        e.accuracy = Some(owing(Basis::Sampled { owed }, e.accuracy.as_deref()));
    }
}

/// `b`'s pieces that run along `a`'s, by `b`'s edge and piece index: `a`'s draft edge,
/// and whether it runs against `b`'s.
type Shared = BTreeMap<(EdgeId, usize), (EdgeId, bool)>;

/// A traced cycle: its loop as written alone, whether it runs counter-clockwise in uv
/// (proved), and it alone as a face (for its point test).
type Ring = (ExactLoop, bool, FaceRecord);

/// One piece of an operand edge in the draft.
#[derive(Debug, Clone, Copy)]
struct Piece {
    /// The draft edge.
    edge: EdgeId,
    /// Whether the draft edge runs against the operand edge (a piece of `b` shared with
    /// `a`).
    reversed: bool,
    /// Whether it is `b`'s piece written as one of `a`'s.
    shared: bool,
    /// The operand edge's parameters over the piece; `None` for a collapsed edge.
    t: Option<Extent1d>,
    /// The draft vertices at the piece's start and end, along the operand edge.
    ends: [VertexId; 2],
}

/// Stage 5 over `ops`, from stages 1 to 4.
pub(crate) fn imprint(
    ops: Operands<'_>,
    found: &Interference,
    ff: &FaceFace,
    doc: Document,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Imprint, BooleanError> {
    let mut b = Build::new(ops, doc, proofs);
    b.at.reserve(found.points.len());
    b.vertices(found)?;
    b.split(found)?;
    b.sections(ff)?;
    b.lying(ff)?;
    b.doubled(ff)?;
    b.alike()?;
    b.reach()?;
    let shells = b.shells()?;
    for side in Side::BOTH {
        for face in ops.of(side).faces() {
            stop.check()?;
            b.face(side, face.id(), &shells, budget, stop)?;
        }
    }
    let mut pairs: Vec<(Owed, Vec<EdgeId>)> = ff
        .sampled
        .iter()
        .map(|&(faces, owed)| (owed, b.near_pair(ff, faces)))
        .collect();
    pairs.extend(ff.undecided.iter().map(|k| {
        let pieces = b.edges.get(k).into_iter().flatten().map(|p| p.edge);
        (Owed::ScxRetry, pieces.collect())
    }));
    let mut cuts = b.cuts;
    cuts.sort_unstable();
    cuts.dedup();
    // An edge a stretch of which lies on a face by a sampled range owes that; any other
    // point placed on a curved NURBS edge owes its foot.
    let mut sampled: Vec<(EdgeId, bool)> = ff
        .feet
        .iter()
        .filter_map(|k| {
            let ranged = ff.ranged.contains(k);
            Some(b.edges.get(k)?.iter().map(move |p| (p.edge, ranged)))
        })
        .flatten()
        .collect();
    sampled.sort_unstable();
    sampled.dedup();
    let mut runs: Vec<EdgeId> = ff
        .runs
        .iter()
        .filter_map(|k| b.edges.get(k))
        .flatten()
        .map(|p| p.edge)
        .collect();
    runs.sort_unstable();
    runs.dedup();
    let mut retried: Vec<EdgeId> = ff
        .retried
        .iter()
        .filter_map(|k| b.edges.get(k))
        .flatten()
        .map(|p| p.edge)
        .collect();
    retried.sort_unstable();
    retried.dedup();
    // The pieces of a bridged span's edge over the span.
    let bridged = found
        .spans
        .iter()
        .filter_map(|span| {
            let (gap, at) = span.bridged?;
            let pieces = b.edges.get(&(span.side, span.edge)).into_iter().flatten();
            let over = pieces
                .filter(|p| {
                    p.t.is_none_or(|t| t.min() <= span.t.max() && span.t.min() <= t.max())
                })
                .map(|p| p.edge)
                .collect();
            Some((over, gap, at))
        })
        .collect();
    Ok(Imprint {
        bridged,
        sampled,
        runs,
        retried,
        pairs,
        spliced_late: Vec::new(),
        proofs: b.proofs,
        opened: ff.opened.clone(),
        draft: b.draft,
        pieces: b.pieces,
        cuts,
        sections: b.sections,
        points: b.at,
        lying: b.lying,
        folded: b.folded,
    })
}

/// The draft's own failure: an id table full, or a lineage call refused.
pub(crate) fn draft_defect<E>(_: E) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Draft)
}

/// The refusal of a bound that is no accuracy ([`BooleanUnsupported::Unbounded`]).
pub(crate) const fn unbounded() -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Unbounded)
}

/// A `Measured` record of `mm`, or `None` where `mm` is no accuracy (NaN, infinite or
/// negative). Callers refuse or take another route on `None`; it never stands for an exact
/// record (PF1570).
pub(crate) fn measured(mm: f64) -> Option<Arc<Recorded>> {
    Accuracy::new(Length::from_mm(mm)).map(|acc| {
        Arc::new(Recorded {
            acc,
            basis: Basis::Measured,
        })
    })
}

/// The `Certified` record of `cert`.
///
/// # Errors
///
/// [`BooleanUnsupported::Unbounded`] where its bound is no accuracy (NaN or infinite):
/// never an exact record in its place (PF1570).
fn stated_record(cert: Cert) -> Result<Arc<Recorded>, BooleanError> {
    let acc = Accuracy::new(cert.bound).ok_or_else(unbounded)?;
    Ok(Arc::new(Recorded {
        acc,
        basis: Basis::Certified(cert),
    }))
}

/// What a closed form proves of a curve the section stands within `near` of
/// ([`scx_ssi::analytic::IntersectionCurve::near`]), by interval arithmetic.
const fn near_cert(near: Length) -> Cert {
    Cert {
        claim: Claim::CurveToIntersection,
        bound: near,
        method: Method::Interval,
        reads: Reads::NONE,
    }
}

/// The origin an entity of `side` stands for in the draft's lineage.
const fn origin(side: Side, on: &On) -> Origin {
    let entity = match *on {
        On::Vertex(v) => Entity::Vertex(v),
        On::Edge { edge, .. } => Entity::Edge(edge),
        On::Face { face, .. } => Entity::Face(face),
    };
    match (side, entity) {
        (Side::A, Entity::Edge(e)) => Origin::Edge(e),
        (Side::A, Entity::Face(f)) => Origin::Face(f),
        (Side::A, Entity::Vertex(v)) => Origin::Vertex(v),
        (_, e) => Origin::Operand(side.operand(), e),
    }
}

struct Build<'a> {
    ops: Operands<'a>,
    doc: Document,
    draft: Draft,
    /// The draft vertex of each merged point.
    at: Vec<VertexId>,
    /// `b`'s vertices in the draft.
    bv: BTreeMap<VertexId, VertexId>,
    /// Each operand edge's pieces, along it.
    edges: BTreeMap<(Side, EdgeId), Vec<Piece>>,
    /// The cuts of each operand face: draft edges inside it.
    cut: BTreeMap<(Side, FaceId), Vec<EdgeId>>,
    /// Every cut.
    cuts: Vec<EdgeId>,
    /// Each section's edge, in order.
    sections: Vec<EdgeId>,
    /// Each lying piece's edge where it is a cut, in order.
    lying: Vec<Option<EdgeId>>,
    /// The lying pieces' edges a section was folded into, ascending ([`Build::doubled`]).
    folded: Vec<EdgeId>,
    /// The draft edges made or rewritten here, whose ends `reach` checks.
    made: Vec<EdgeId>,
    pieces: BTreeMap<(Side, FaceId), Vec<FaceId>>,
    /// The pcurves the general intersector traced for each operand face's sections, in
    /// both senses (`BO23c`): the pcurve writer takes them in place of a fit.
    given: BTreeMap<(Side, FaceId), Vec<Given>>,
    /// The caller's proofs (`cx.settings.proofs`), for the pcurve writer (PF2481).
    proofs: Proofs,
}

impl<'a> Build<'a> {
    /// An imprint of `ops` not yet started: `a`'s draft with nothing found.
    fn new(ops: Operands<'a>, doc: Document, proofs: Proofs) -> Self {
        Self {
            ops,
            doc,
            draft: ops.a.edit(),
            at: Vec::new(),
            bv: BTreeMap::new(),
            edges: BTreeMap::new(),
            cut: BTreeMap::new(),
            cuts: Vec::new(),
            sections: Vec::new(),
            lying: Vec::new(),
            folded: Vec::new(),
            made: Vec::new(),
            pieces: BTreeMap::new(),
            given: BTreeMap::new(),
            proofs,
        }
    }
}

impl Build<'_> {
    /// The draft edges of the sections of `faces`, then of the two faces' boundary edges.
    fn near_pair(&self, ff: &FaceFace, faces: [FaceId; 2]) -> Vec<EdgeId> {
        let sections = ff.sections.iter().zip(&self.sections);
        let mut out: Vec<EdgeId> = sections
            .filter(|(s, _)| s.faces == faces)
            .map(|(_, &e)| e)
            .collect();
        for (side, face) in Side::BOTH.into_iter().zip(faces) {
            let Some(face) = self.ops.of(side).face(face) else {
                continue;
            };
            let uses = face.loops().flat_map(scx_brep::Loop::uses);
            let pieces = uses.filter_map(|u| self.edges.get(&(side, u.record().edge)));
            out.extend(pieces.flatten().map(|p| p.edge));
        }
        out
    }

    /// The draft vertex of each merged point, and a copy of each other vertex of `b`.
    fn vertices(&mut self, found: &Interference) -> Result<(), BooleanError> {
        let one = Side::B.operand();
        for p in &found.points {
            let [on_a, on_b] = &p.on;
            let v = match p.anchor {
                Some((Side::A, va)) => {
                    for on in on_b {
                        if let On::Vertex(vb) = *on {
                            self.draft.coincident(one, vb, va).map_err(draft_defect)?;
                            self.bv.insert(vb, va);
                        }
                    }
                    va
                }
                Some((Side::B, vb)) => {
                    let rec = self
                        .ops
                        .b
                        .vertex(vb)
                        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
                        .record()
                        .clone();
                    let v = self.draft.add_vertex(rec).map_err(draft_defect)?;
                    self.bv.insert(vb, v);
                    v
                }
                None => {
                    let mut rec = VertexRecord::new(p.at);
                    // Inside the zone too (01 §2.1), but not for the meeting points' rounding.
                    let size = p.at.x.abs().max(p.at.y.abs()).max(p.at.z.abs());
                    // A NaN gap is recorded (refused), never left exact (PF1570).
                    if p.gap.is_nan() || p.gap > gamma(64) * size {
                        rec.accuracy = Some(measured(p.gap).ok_or_else(unbounded)?);
                    }
                    self.draft.add_vertex(rec).map_err(draft_defect)?
                }
            };
            if !matches!(p.anchor, Some((Side::A, _))) {
                for (side, on) in [(Side::A, on_a), (Side::B, on_b)] {
                    for o in on {
                        self.draft
                            .derive(v, origin(side, o))
                            .map_err(draft_defect)?;
                    }
                }
            }
            self.at.push(v);
        }
        for vb in self.ops.b.vertices() {
            if self.bv.contains_key(&vb.id()) {
                continue;
            }
            let v = self
                .draft
                .add_vertex(vb.record().clone())
                .map_err(draft_defect)?;
            self.draft
                .derive(
                    v,
                    Origin::Operand(Side::B.operand(), Entity::Vertex(vb.id())),
                )
                .map_err(draft_defect)?;
            self.bv.insert(vb.id(), v);
        }
        Ok(())
    }

    /// The draft vertex of `side`'s vertex `v`.
    fn vertex(&self, side: Side, v: VertexId) -> Result<VertexId, BooleanError> {
        match side {
            Side::A => Ok(v),
            Side::B => self
                .bv
                .get(&v)
                .copied()
                .ok_or(BooleanError::Defect(BooleanDefect::Draft)),
        }
    }

    /// Cuts every operand edge at the merged points inside it: `a`'s in the draft, `b`'s
    /// as copies, sharing `a`'s pieces where a lying piece runs along one.
    fn split(&mut self, found: &Interference) -> Result<(), BooleanError> {
        let mut inside: [BTreeMap<EdgeId, Vec<(f64, usize)>>; 2] = Default::default();
        for (i, p) in found.points.iter().enumerate() {
            for (k, on) in inside.iter_mut().zip(&p.on) {
                for o in on {
                    if let On::Edge { edge, t } = *o {
                        k.entry(edge).or_default().push((t, i));
                    }
                }
            }
        }
        for k in &mut inside {
            for cuts in k.values_mut() {
                cuts.sort_by(|p, q| p.0.total_cmp(&q.0).then(p.1.cmp(&q.1)));
            }
        }
        let [in_a, in_b] = inside;
        for side in Side::BOTH {
            let k = if side == Side::A { &in_a } else { &in_b };
            for edge in self.ops.of(side).edges() {
                let cuts = k.get(&edge.id()).map_or(&[][..], Vec::as_slice);
                let planned = self.plan(side, edge.geometry(), cuts)?;
                self.edges.insert((side, edge.id()), planned);
            }
        }
        Ok(())
    }

    /// The pieces of an edge of `side` with geometry `g` cut at `cuts`, with no draft
    /// edge yet for `b` (its id is a placeholder until `b_edges`); `a`'s are written.
    fn plan(
        &mut self,
        side: Side,
        g: &EdgeGeom,
        cuts: &[(f64, usize)],
    ) -> Result<Vec<Piece>, BooleanError> {
        let ends = [self.vertex(side, g.ends[0])?, self.vertex(side, g.ends[1])?];
        let EdgeShape::Curve { interval, .. } = g.shape else {
            return Ok(vec![Piece {
                edge: EdgeId::from_raw(u32::MAX),
                reversed: false,
                shared: false,
                t: None,
                ends,
            }]);
        };
        let mut out = Vec::with_capacity(cuts.len() + 1);
        let mut from = (interval.min(), ends[0]);
        for &(t, i) in cuts {
            let v = *self
                .at
                .get(i)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
            if let Some(span) = Extent1d::new(from.0, t).filter(|s| s.length() > 0.0) {
                out.push(Piece {
                    edge: EdgeId::from_raw(u32::MAX),
                    reversed: false,
                    shared: false,
                    t: Some(span),
                    ends: [from.1, v],
                });
                from = (t, v);
            }
        }
        let last = Extent1d::new(from.0, interval.max())
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        out.push(Piece {
            edge: EdgeId::from_raw(u32::MAX),
            reversed: false,
            shared: false,
            t: Some(last),
            ends: [from.1, ends[1]],
        });
        Ok(out)
    }

    /// Writes `a`'s pieces and copies `b`'s, after the shared pieces are known.
    fn write_edges(&mut self, side: Side, shared: &Shared) -> Result<(), BooleanError> {
        let one = Side::B.operand();
        let body = self.ops.of(side);
        for edge in body.edges() {
            let id = edge.id();
            let g = edge.geometry();
            let Some(planned) = self.edges.get(&(side, id)).cloned() else {
                continue;
            };
            let mut done = Vec::with_capacity(planned.len());
            for (k, mut p) in planned.into_iter().enumerate() {
                let shape = match (&g.shape, p.t) {
                    (EdgeShape::Curve { curve, .. }, Some(t)) => EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: t,
                    },
                    _ => EdgeShape::Collapsed,
                };
                match side {
                    Side::A if k == 0 => {
                        p.edge = id;
                        if p.t.is_some() && p.t != interval_of(g) {
                            let e = self
                                .draft
                                .edge_mut(id)
                                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
                            e.shape = shape;
                            e.ends = p.ends;
                            self.made.push(id);
                        }
                    }
                    Side::A => {
                        let mut e = EdgeGeom::new(shape, p.ends);
                        e.accuracy.clone_from(&g.accuracy);
                        p.edge = self.draft.add_edge(e).map_err(draft_defect)?;
                        self.draft
                            .derive(p.edge, Origin::Edge(id))
                            .map_err(draft_defect)?;
                        self.made.push(p.edge);
                    }
                    Side::B => {
                        if let Some(&(onto, reversed)) = shared.get(&(id, k)) {
                            p.edge = onto;
                            p.reversed = reversed;
                            p.shared = true;
                            self.draft.coincident(one, id, onto).map_err(draft_defect)?;
                        } else {
                            let mut e = EdgeGeom::new(shape, p.ends);
                            e.accuracy.clone_from(&g.accuracy);
                            p.edge = self.draft.add_edge(e).map_err(draft_defect)?;
                            self.draft
                                .derive(p.edge, Origin::Operand(one, Entity::Edge(id)))
                                .map_err(draft_defect)?;
                            self.made.push(p.edge);
                        }
                    }
                }
                done.push(p);
            }
            self.edges.insert((side, id), done);
        }
        Ok(())
    }

    /// The piece of `side`'s `edge` holding the parameter `t`, by index.
    fn piece_at(&self, side: Side, edge: EdgeId, t: f64) -> Result<(usize, Piece), BooleanError> {
        let pieces = self.edges.get(&(side, edge)).ok_or_else(|| {
            BooleanError::Defect(BooleanDefect::NoEdge {
                operand: side.operand(),
                edge,
            })
        })?;
        pieces
            .iter()
            .enumerate()
            .find(|(_, p)| p.t.is_none_or(|s| s.min() <= t && t <= s.max()))
            .map(|(k, p)| (k, *p))
            .ok_or_else(|| {
                BooleanError::Defect(BooleanDefect::Piece {
                    operand: side.operand(),
                    edge,
                })
            })
    }

    /// A point of `side`'s `edge` at `t`.
    fn edge_point(&self, side: Side, edge: EdgeId, t: f64) -> Option<Point3> {
        match self.ops.of(side).edge(edge)?.shape() {
            EdgeShape::Curve { curve, .. } => Some(curve.point(t)),
            EdgeShape::Collapsed => None,
        }
    }

    /// The sections as new edges, from both faces; and, before them, the operand edges'
    /// pieces in the draft, `b`'s sharing `a`'s along each lying piece `along` an edge.
    fn sections(&mut self, ff: &FaceFace) -> Result<(), BooleanError> {
        self.write_edges(Side::A, &BTreeMap::new())?;
        let shared = self.shared(ff)?;
        self.write_edges(Side::B, &shared)?;
        let one = Side::B.operand();
        for s in &ff.sections {
            let [fa, fb] = s.faces;
            let ends = if let Some([i, j]) = s.ends {
                [i, j].map(|k| self.at.get(k).copied())
            } else {
                let v = self
                    .draft
                    .add_vertex(VertexRecord::new(s.curve.point(s.t.min())))
                    .map_err(draft_defect)?;
                self.draft
                    .derive(v, Origin::Face(fa))
                    .map_err(draft_defect)?;
                self.draft
                    .derive(v, Origin::Operand(one, Entity::Face(fb)))
                    .map_err(draft_defect)?;
                [Some(v); 2]
            };
            let [Some(v0), Some(v1)] = ends else {
                return Err(BooleanError::Defect(BooleanDefect::Draft));
            };
            // A traced curve records what its certificate states (QK3c): on the edge, its
            // distance from the true intersection, or from each surface where they touch; and each side's pcurve's from the curve on
            // its use, so that whatever reads the body (its mass, its checks) reads the
            // trim at its own accuracy. A curve taken by the pin's sampled span test (BO40)
            // records its Sampled deviation on the edge instead, and a closed form's curve that
            // answers a near pair its proved distance from the section (PF895).
            let mut geom = EdgeGeom::new(
                EdgeShape::Curve {
                    curve: s.curve.clone(),
                    interval: s.t,
                },
                [v0, v1],
            );
            geom.accuracy = match &s.sampled {
                Some(r) => Some(Arc::clone(r)),
                None => s
                    .stated
                    .map(|st| st.curve.cert(Reads::NONE))
                    .or_else(|| (s.near > Length::ZERO).then(|| near_cert(s.near)))
                    .map(stated_record)
                    .transpose()?,
            };
            // A section traced on a procedural face's net states its bounds against the net
            // (PF2656). Where each side's gap from its face's surface is a certified bound, a
            // crossing the march proved with the gaps over every piece the section meets
            // records its distance from the surfaces' own crossing (`Stated::definitions`),
            // and a contact (within its bound of each net) records that bound plus the larger
            // gap; each pcurve's bound takes its side's gap (below). Any other section's
            // record owes the proof (Sampled, `Owed::NetGap`): a contact's (tangent by the
            // section's `contact`, or where the sampled span test found the surfaces touch,
            // `Owed::TangentContact`) widened by the larger gap, a crossing's by the gaps' shift of the crossing at the faces'
            // angle, sampled along it ([`Self::net_shift`]; docs/09 §3), never by the larger
            // gap alone, which falls short at an angle. An edge keeps one owed proof, so one
            // the sampled span test took keeps the lower code's.
            let mut gaps = [0.0; 2];
            if let Some(&[ga, gb]) = ff.nets.get(&s.faces) {
                let held = ga.certified && gb.certified;
                if held {
                    gaps = [ga.gap, gb.gap];
                }
                let e = ga.gap.max(gb.gap);
                let proved = match (held, &s.sampled, s.stated) {
                    (true, None, Some(st)) => match (st.curve, st.definitions) {
                        (CurveBound::ToIntersection(_), Some(d)) if d.is_finite() => {
                            Some(CurveBound::ToIntersection(Length::from_mm(d)))
                        }
                        (CurveBound::ToSurfaces(l), _) => {
                            Some(CurveBound::ToSurfaces(l + Length::from_mm(e)))
                        }
                        (CurveBound::ToIntersection(_), _) => None,
                    },
                    _ => None,
                };
                geom.accuracy = if let Some(curve) = proved {
                    Some(stated_record(curve.cert(Reads::NONE))?)
                } else {
                    let net = Basis::Sampled { owed: Owed::NetGap };
                    // A contact's curve is held to each surface, not to a crossing: the
                    // gap moves it off each by the gap alone (the angle form would divide
                    // by the vanishing sine there).
                    let touch = Basis::Sampled {
                        owed: Owed::TangentContact,
                    };
                    let contact = s.contact != scx_ssi::analytic::Contact::Transversal
                        || s.sampled.as_deref().is_some_and(|r| r.basis == touch);
                    let shift = if contact {
                        e
                    } else {
                        self.net_shift(s, [ga.gap, gb.gap]).ok_or_else(unbounded)?
                    };
                    let wide = match geom.accuracy.as_deref() {
                        Some(r) => Recorded {
                            acc: Accuracy::new(r.acc.length() + Length::from_mm(shift))
                                .ok_or_else(unbounded)?,
                            basis: r.basis,
                        },
                        None => Recorded {
                            acc: Accuracy::new(Length::from_mm(shift)).ok_or_else(unbounded)?,
                            basis: net,
                        },
                    };
                    Some(owing(net, Some(&wide)))
                };
            }
            let e = self.draft.add_edge(geom).map_err(draft_defect)?;
            self.draft
                .derive(e, Origin::Face(fa))
                .map_err(draft_defect)?;
            // A cut with no tool face (BO13b's curves on one face) has no second origin.
            if self.ops.b.face(fb).is_some() {
                self.draft
                    .derive(e, Origin::Operand(one, Entity::Face(fb)))
                    .map_err(draft_defect)?;
            }
            self.made.push(e);
            self.cuts.push(e);
            self.sections.push(e);
            self.cut.entry((Side::A, fa)).or_default().push(e);
            self.cut.entry((Side::B, fb)).or_default().push(e);
            // Each traced pcurve's bound: its certified residual, or for the chart's inverse
            // (or a join of one) the chart's gap of the curve's distance from the surface.
            for (k, (side, face, pc)) in
                [(Side::A, fa, &s.pcurves[0]), (Side::B, fb, &s.pcurves[1])]
                    .into_iter()
                    .enumerate()
            {
                let Some(pc) = pc else { continue };
                // A Sampled curve's record is on its edge alone (its deviation covers both
                // pcurve images, BO40a).
                let stated = s.stated.filter(|_| s.sampled.is_none());
                let bound = stated
                    .map(|st| {
                        // The pcurve's image on the net, plus the net's gap from the face's
                        // surface at the same uv (PF2656; 0 for a side read as itself).
                        let on = st.on_surface.get(k).copied().unwrap_or(0.0)
                            + gaps.get(k).copied().unwrap_or(0.0);
                        let chart = self
                            .ops
                            .of(side)
                            .face(face)
                            .and_then(|f| scx_brep::chart_gap(f.surface(), st.curve.to_surfaces()))
                            .map_or(0.0, Length::mm);
                        // A NaN side stays NaN (refused), never dropped by `max` (PF1570).
                        let worst = if on.is_nan() { on } else { on.max(chart) };
                        stated_record(Cert {
                            claim: Claim::PcurveOnSurface,
                            bound: Length::from_mm(worst),
                            method: Method::Interval,
                            reads: Reads::NONE,
                        })
                    })
                    .transpose()?;
                // A closed form's given pcurve states its own gap.
                let bound = match (bound, s.gaps.get(k).copied().flatten()) {
                    (None, Some(gap)) => Some(stated_record(Cert {
                        claim: Claim::PcurveOnSurface,
                        bound: gap,
                        method: Method::Interval,
                        reads: Reads::NONE,
                    })?),
                    (bound, _) => bound,
                };
                for sense in [Sense::Forward, Sense::Reversed] {
                    self.given.entry((side, face)).or_default().push(Given {
                        edge: e,
                        sense,
                        pcurve: pc.clone(),
                        interval: s.t,
                        bound: bound.clone(),
                    });
                }
            }
        }
        Ok(())
    }

    /// How far the gaps `g` of a section's two nets (row PF2656) may move the crossing of the
    /// faces' surfaces from the nets', sampled along the section: at each sample, the faces'
    /// normals at its pcurves' uv (each net's uv is its surface's) meet at an angle `theta`,
    /// and two planes moved by `g_a` and `g_b` move their line by
    /// `sqrt(g_a^2 + g_b^2 + 2 |cos theta| g_a g_b) / sin theta`; the largest. Samples as the
    /// pin's sampled span test takes them (`SPAN_SAMPLES` points inside each knot span, and
    /// the knots), each at the pcurves' uv (a side with none at the curve point's foot).
    /// Sampled, not a bound (the least angle may fall between samples); proof owed by
    /// `Owed::NetGap`. `None` where no sample has both normals, or the faces are parallel at
    /// one (no shift is bounded there).
    // perf: per net section without a proved bound, two pcurve points and two normals per
    // sample (seven per knot span); an inversion per sample for a side with no pcurve.
    fn net_shift(&self, s: &crate::faceface::Section, g: [f64; 2]) -> Option<f64> {
        let [fa, fb] = s.faces;
        let surf = [
            self.ops.a.face(fa)?.surface(),
            self.ops.b.face(fb)?.surface(),
        ];
        // A side with no pcurve (one that jumps across a seam) reads the curve's foot on its
        // surface, on a budget of its own (the stage holds none here).
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        let mut uv = |k: usize, t: f64| -> Option<Point2> {
            match s.pcurves.get(k)? {
                Some(pc) => Some(pc.point(t)),
                None => surf
                    .get(k)?
                    .invert(s.curve.point(t), None, None, &mut budget, &stop)
                    .ok()
                    .map(|inv| inv.foot().at),
            }
        };
        let Curve::Nurbs(n) = &s.curve else {
            return None;
        };
        let (lo, hi) = (s.t.min(), s.t.max());
        let mut knots: Vec<f64> = n
            .knots()
            .iter()
            .copied()
            .filter(|k| *k > lo && *k < hi)
            .collect();
        knots.dedup();
        let cuts: Vec<f64> = core::iter::once(lo)
            .chain(knots)
            .chain(core::iter::once(hi))
            .collect();
        let k = scx_ssi::general::SPAN_SAMPLES;
        let [ga, gb] = g;
        let mut worst: Option<f64> = None;
        for (&t0, &t1) in cuts.iter().zip(cuts.iter().skip(1)) {
            for i in 0..=k + 1 {
                let t = t0 + (t1 - t0) * f64::from(i) / f64::from(k + 1);
                let [Some(na), Some(nb)] = [0, 1].map(|k| {
                    let at = uv(k, t)?;
                    surf.get(k)?.normal(at, [Approach::Below; 2])
                }) else {
                    continue;
                };
                let (na, nb) = (na.as_vec(), nb.as_vec());
                let sin = na.cross(nb).length();
                let cos = na.dot(nb).abs();
                let q = (ga * ga + gb * gb + 2.0 * cos * ga * gb).sqrt() / sin;
                if !q.is_finite() {
                    return None;
                }
                worst = Some(worst.map_or(q, |x| x.max(q)));
            }
        }
        worst
    }

    /// `b`'s pieces that run along `a`'s, by `b`'s edge and piece index: `a`'s draft edge,
    /// and whether it runs against `b`'s.
    fn shared(&self, ff: &FaceFace) -> Result<Shared, BooleanError> {
        let mut out = BTreeMap::new();
        for l in &ff.lying {
            let Some(along) = l.along else { continue };
            let (k, lp) = self.piece_at(l.side, l.edge, l.t.mid())?;
            let other = l.side.other();
            let mid = self.edge_point(l.side, l.edge, l.t.mid()).ok_or_else(|| {
                BooleanError::Defect(BooleanDefect::Piece {
                    operand: l.side.operand(),
                    edge: l.edge,
                })
            })?;
            // The other edge's piece between the same two vertices, nearest the middle.
            let pieces = self.edges.get(&(other, along)).ok_or_else(|| {
                BooleanError::Defect(BooleanDefect::NoEdge {
                    operand: other.operand(),
                    edge: along,
                })
            })?;
            let mut lens = lp.ends;
            lens.sort_unstable();
            let mut best: Option<(f64, usize, bool)> = None;
            for (j, q) in pieces.iter().enumerate() {
                let mut qe = q.ends;
                qe.sort_unstable();
                if qe != lens {
                    continue;
                }
                let Some(t) = q.t else { continue };
                let Some(qm) = self.edge_point(other, along, t.mid()) else {
                    continue;
                };
                let d = qm.distance(mid);
                let reversed = if lp.ends[0] == lp.ends[1] {
                    // A closed piece: the directions at the middles decide.
                    let (Some(da), Some(db)) = (
                        self.tangent(l.side, l.edge, l.t.mid()),
                        self.tangent(other, along, t.mid()),
                    ) else {
                        continue;
                    };
                    da.dot(db) < 0.0
                } else {
                    q.ends[0] != lp.ends[0]
                };
                if best.is_none_or(|(bd, _, _)| d < bd) {
                    best = Some((d, j, reversed));
                }
            }
            let Some((_, j, reversed)) = best else {
                return Err(BooleanError::Defect(BooleanDefect::Piece {
                    operand: l.side.operand(),
                    edge: l.edge,
                }));
            };
            let (key, onto) = match l.side {
                Side::A => ((along, j), lp.edge),
                Side::B => {
                    let q = pieces
                        .get(j)
                        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
                    ((l.edge, k), q.edge)
                }
            };
            out.entry(key).or_insert((onto, reversed));
        }
        Ok(out)
    }

    /// The unit tangent of `side`'s `edge` at `t`.
    fn tangent(&self, side: Side, edge: EdgeId, t: f64) -> Option<Vec3> {
        match self.ops.of(side).edge(edge)?.shape() {
            EdgeShape::Curve { curve, .. } => {
                curve.tangent_dir(t, Approach::Above).map(UnitVec3::as_vec)
            }
            EdgeShape::Collapsed => None,
        }
    }

    /// `write`'s loops of `operand`'s face `f` on `surface`. An edge the writer finds off the
    /// surface by more than its accuracy, and by no more than the coincidence of the two
    /// entities, meets the face there by the operands' own accuracies: how far it lies off is
    /// recorded as its accuracy (PF606) and the loops are written again. The distance is
    /// certified, and no entity is matched by it. An edge is refused as off the face only
    /// when that certified distance is past the coincidence (PF1022).
    fn write_loops<T>(
        &mut self,
        surface: &Surface,
        operand: scx_brep::Operand,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
        write: impl Fn(&Draft, &Document, &mut Budget) -> Result<T, PcurveWriteError>,
    ) -> Result<T, BooleanError> {
        let mut recorded: Vec<EdgeId> = Vec::new();
        loop {
            let e = match write(&self.draft, &self.doc, budget) {
                Ok(written) => return Ok(written),
                Err(e) => e,
            };
            let PcurveWriteError::OffSurface { edge, miss, .. } = e else {
                return Err(loops_error(&e, operand, f));
            };
            let within = self.met(edge, operand, f);
            let refused =
                BooleanError::Unsupported(BooleanUnsupported::Pcurve { operand, face: f });
            if recorded.contains(&edge) {
                return Err(if miss > within {
                    loops_error(&e, operand, f)
                } else {
                    refused
                });
            }
            if record_plane_run(&mut self.draft, edge, miss, surface, within)? {
                recorded.push(edge);
                continue;
            }
            let shape = self.draft.edge(edge).map(|v| v.geometry().shape.clone());
            let gap = match shape {
                Some(EdgeShape::Curve { curve, interval }) => {
                    let aim = Aim::Width(self.doc.resolution().zone().mm() / 64.0);
                    // A bracket that still straddles the coincidence at that width is carried
                    // on in the same search until it decides it (PF2681: a hole's rim circle
                    // on a pin's wall whose axis is the zone itself off, 1e-5 to the float,
                    // its first bracket 2.3e-15 over a reach the rounding of copies sets
                    // 3.6e-14 past the zone). One search, not a second one.
                    // perf: only a bracket straddling `within` searches on.
                    let straddles = |b: Bracket| b.lower() <= within && b.upper() > within;
                    match curve_surface_gap_then(
                        &curve,
                        &interval,
                        surface,
                        aim,
                        Aim::Against(within),
                        straddles,
                        budget,
                        stop,
                    ) {
                        Ok((first, then)) => Some(then.unwrap_or(first)),
                        Err(GapError::Undecided {
                            why: Short::Stopped,
                            ..
                        }) => return Err(BooleanError::Cancelled),
                        Err(GapError::Undecided { reached, .. }) => Some(reached),
                        Err(_) => None,
                    }
                }
                _ => None,
            };
            // The writer's `miss` is one sample, rounded: a few units in the last place past
            // the coincidence it cannot tell which side the edge lies (`PF1022`: two straight
            // edges a hair under one zone apart, run along each other by
            // `faceface::line_on_line`, the one read 7.3e-16 past it off the other's face).
            // The edge is off the face, a defect of the stage that put it there, only where
            // its certified distance is past the coincidence too. Where that distance
            // straddles it, the edge's bound is unproven, as for any gap past it below.
            if miss > within && gap.is_none_or(|g| g.lower() > within) {
                return Err(loops_error(&e, operand, f));
            }
            let Some(gap) = gap else {
                return Err(refused);
            };
            if gap.upper().is_nan() || gap.upper() > within {
                return Err(refused);
            }
            // The writer's `miss` is its own rounded reading of a distance the bracket holds,
            // so it may stand a few units in the last place above a bracket held to its own
            // last digits (a line's closed form, PF2235: 8.6e-17 over on `pt-08fb8142`).
            // The record takes the larger where the reading is within the coincidence: still
            // a bound on the edge's distance, and the writer's next reading is within it.
            let mm = if miss <= within {
                gap.upper().max(miss)
            } else {
                gap.upper()
            };
            self.record_gap(edge, mm)?;
            recorded.push(edge);
        }
    }

    /// The coincidence of the draft's `edge` with `operand`'s face `f` ([`met`]).
    fn met(&self, edge: EdgeId, operand: scx_brep::Operand, f: FaceId) -> f64 {
        met(self.ops, &self.draft, edge, operand, f)
    }

    /// Records the measured distance `mm` as `edge`'s accuracy ([`record_gap`]).
    fn record_gap(&mut self, edge: EdgeId, mm: f64) -> Result<(), BooleanError> {
        record_gap(&mut self.draft, edge, mm)
    }

    /// The pcurve a use `u` of `b`'s piece `p`, written as `a`'s edge, has on that edge's
    /// parameter: `u`'s own, moved by the affine map of `a`'s interval onto the piece's. Its
    /// gap is `u`'s plus how far the two edges' curves stand apart under that map, recorded
    /// where they do. `None` where that distance is past the edge's reach and the zone
    /// (D10's sum), or the curves are neither lines nor equal.
    ///
    /// Two rows of screw walls of one helix (PF1684) are neither: the face's own writer
    /// ([`Build::phased`]) writes the use there, decided from the kinds up front.
    fn carried(&self, p: &Piece, sense: Sense, u: &EdgeUse, on: &Surface) -> Option<Given> {
        let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
            return None;
        };
        let onto = self.draft.edge(p.edge)?.geometry();
        let EdgeShape::Curve { curve: a, interval } = &onto.shape else {
            return None;
        };
        let b_edge = self.ops.b.edge(u.edge)?.geometry();
        let EdgeShape::Curve { curve: b, .. } = &b_edge.shape else {
            return None;
        };
        if let (Curve::Nurbs(_), Curve::Nurbs(_), Surface::Procedural(wall)) = (a, b, on)
            && a != b
            && a.reversed() != *b
        {
            let acc = [onto.accuracy.as_deref(), b_edge.accuracy.as_deref()];
            return self.phased(p, sense, u, pc, wall, *interval, acc);
        }
        let t = p.t?;
        let (pc, b, from) = if p.reversed {
            let t = Extent1d::new(-t.max(), -t.min())?;
            (pc.reversed(), b.reversed(), t)
        } else {
            (pc.clone(), b.clone(), t)
        };
        let shift = if from == *interval {
            ParamShift::NONE
        } else {
            let stretch = (from.max() - from.min()) / (interval.max() - interval.min());
            ParamShift::try_affine(interval.min() * stretch - from.min(), stretch)?
        };
        let apart = if shift == ParamShift::NONE && *a == b {
            0.0
        } else {
            lines_apart(a, &b, *interval, shift)?
        };
        let zone = self.doc.resolution().zone().mm();
        let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
        // A NaN distance is not within reach either: not carried (PF1570).
        if apart.is_nan() || apart > reach(onto.accuracy.as_deref()) + zone {
            return None;
        }
        let bound = if apart == 0.0 {
            u.bound.clone()
        } else {
            let basis = u
                .bound
                .as_ref()
                .map_or(Basis::Measured, |r| Basis::Measured.join(r.basis));
            // `None` (no accuracy) carries nothing, never an exact bound (PF1570).
            let r = measured(reach(u.bound.as_deref()) + apart)?;
            Some(Arc::new(Recorded { basis, ..*r }))
        };
        Some(Given {
            edge: p.edge,
            sense,
            pcurve: if shift == ParamShift::NONE {
                pc
            } else {
                pc.reparametrized(shift)?
            },
            interval: *interval,
            bound,
        })
    }

    /// The pcurve on `b`'s screw wall `wall` of `b`'s piece `p` written as `a`'s edge, where
    /// the two edges are rows of screw walls of one helix up to a phase (PF1684; two threads
    /// on one helix, the second turned and raised): the nets are two approximations of the
    /// one helix half a span apart, not copies, so no span-by-span bound holds. The wall's
    /// own writer ([`scx_surface::phased_row`]) maps `a`'s edge onto it exactly from the
    /// definitions, through a screw wall of `a`'s at that edge. The lift is the helix at the
    /// angle `a`'s edge reads, so the gap is at most `a`'s edge's from its definition plus
    /// `b`'s (`acc`, each at least the zone: the edges' recorded accuracies against the one
    /// helix the faces' proven coincidence shares) plus how far the two definitions' helices
    /// stand apart, and the use's own bound as [`Build::carried`] adds it. `None` where no
    /// wall of `a`'s at the edge gives that map or the helices stand more than the zone apart.
    #[allow(clippy::too_many_arguments)]
    fn phased(
        &self,
        p: &Piece,
        sense: Sense,
        u: &EdgeUse,
        at: &scx_curve::Curve2,
        wall: &scx_surface::Procedural,
        interval: Extent1d,
        acc: [Option<&Recorded>; 2],
    ) -> Option<Given> {
        let ea = self.edges.iter().find_map(|(&(side, e), ps)| {
            (side == Side::A && ps.iter().any(|q| q.edge == p.edge && !q.shared)).then_some(e)
        })?;
        let zone = self.doc.resolution().zone().mm();
        let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
        let ends = reach(acc[0]) + reach(acc[1]);
        let row = self.ops.a.edge(ea)?.uses().find_map(|ua| {
            let UseGeom::Pcurve { curve: row, .. } = ua.geom() else {
                return None;
            };
            let Surface::Procedural(from) = ua.face().surface() else {
                return None;
            };
            scx_surface::phased_row(from, row, wall, at, interval, ends)
        })?;
        // Two helices further apart than the zone are not the one the faces share.
        if row.apart.is_nan() || row.apart > zone {
            return None;
        }
        let apart = reach(acc[0]) + reach(acc[1]) + row.apart;
        let basis = [u.bound.as_deref(), acc[0], acc[1]]
            .into_iter()
            .flatten()
            .fold(Basis::Measured, |b, r| b.join(r.basis));
        let r = measured(reach(u.bound.as_deref()) + apart)?;
        Some(Given {
            edge: p.edge,
            sense,
            pcurve: row.pcurve,
            interval,
            bound: Some(Arc::new(Recorded { basis, ..*r })),
        })
    }

    /// The lying pieces inside a face, as cuts of that face.
    fn lying(&mut self, ff: &FaceFace) -> Result<(), BooleanError> {
        for l in &ff.lying {
            if l.along.is_some() {
                self.lying.push(None);
                continue;
            }
            let (_, p) = self.piece_at(l.side, l.edge, l.t.mid())?;
            self.lying.push(Some(p.edge));
            self.cuts.push(p.edge);
            self.cut
                .entry((l.side.other(), l.face))
                .or_default()
                .push(p.edge);
            if let Some(g) = self.twin_lying(l, &p) {
                let at = self.given.entry((l.side.other(), l.face)).or_default();
                for sense in [Sense::Forward, Sense::Reversed] {
                    at.push(Given { sense, ..g.clone() });
                }
            }
        }
        for c in self.cut.values_mut() {
            c.sort_unstable();
            c.dedup();
        }
        Ok(())
    }

    /// The pcurve of a piece `p` of an edge lying inside a screw wall (`l`), from the edge's
    /// own pcurve on a wall of the same screw, exact, decided from the two walls' kinds (no
    /// fit is tried first):
    /// - a twin of that wall (one line swept by one screw, as the two prisms' walls of a fine
    ///   thread's split edge, BB2): [`scx_surface::twin_pcurve`] writes the edge's own pcurve
    ///   on it with `v` mapped;
    /// - any other line's sweep, where the edge is a row of its wall (a corner path of one
    ///   prism lying inside the next one's wall, BB2): [`scx_surface::row_on_wall`] writes the
    ///   helix's row there.
    ///
    /// Its gap is the use's own (at least the zone) plus how far the two carriers stand
    /// apart. `None` for any other face, or carriers further apart than the zone; the writer
    /// then fits as before.
    // perf: added work (BB2): per lying piece in a procedural face, one record comparison per
    // use of its edge on a procedural wall, and on a row a closed-form read of the row's
    // height; it saves a fit (2-3 s each on the 3-turn fine thread).
    fn twin_lying(&self, l: &crate::faceface::Lying, p: &Piece) -> Option<Given> {
        let t = p.t.filter(|_| !p.reversed && !p.shared)?;
        let Surface::Procedural(onto) = self.ops.of(l.side.other()).face(l.face)?.surface() else {
            return None;
        };
        let zone = self.doc.resolution().zone().mm();
        let (row, own) = self.ops.of(l.side).edge(l.edge)?.uses().find_map(|u| {
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return None;
            };
            let Surface::Procedural(from) = u.face().surface() else {
                return None;
            };
            let own = u.bound().copied();
            let reach = own.as_ref().map_or(zone, |r| r.acc.length().mm().max(zone));
            // One carrier (a twin) or a row of another: both read from the walls up front.
            let row = match scx_surface::twin_pcurve(from, curve, onto) {
                Some(twin) if twin.apart <= zone => twin,
                _ => scx_surface::row_on_wall(from, curve, onto, t, reach, zone)?,
            };
            (row.apart <= zone).then_some((row, own))
        })?;
        let reach = own.as_ref().map_or(zone, |r| r.acc.length().mm().max(zone));
        let basis = own
            .as_ref()
            .map_or(Basis::Measured, |r| Basis::Measured.join(r.basis));
        let r = measured(reach + row.apart)?;
        Some(Given {
            edge: p.edge,
            sense: Sense::Forward,
            pcurve: row.pcurve,
            interval: t,
            bound: Some(Arc::new(Recorded { basis, ..*r })),
        })
    }

    /// Folds together two pieces of one operand's split edges that join the same two draft
    /// vertices beside an uncut face of both, where one stays within coincidence of the other
    /// over its whole length (`PF991` for a line and a curve, `PF1012` for two curves): they
    /// are one edge, the straighter one, and the face between them is no face. A round's arc
    /// leaving a cap's line at a
    /// tangent, both cut 1e-4 from the tangent point, leaves a cusp between the cuts at most
    /// 1.7e-9 wide, which the pinch split would otherwise keep as a face of its own: one no
    /// later operation can find a point inside of away from its rim. The bound is in closed
    /// form ([`Build::within`]), and the reach is the two edges' coincidence. Pieces another
    /// edge shares keep theirs.
    fn alike(&mut self) -> Result<(), BooleanError> {
        let mut by_ends: Vec<(Side, [VertexId; 2], EdgeId, usize)> = self
            .edges
            .iter()
            .filter(|(_, ps)| ps.len() > 1)
            .flat_map(|(&(side, e), ps)| {
                ps.iter().enumerate().filter_map(move |(k, p)| {
                    let mut v = p.ends;
                    v.sort_unstable();
                    (p.t.is_some() && v[0] != v[1] && !p.shared).then_some((side, v, e, k))
                })
            })
            .collect();
        by_ends.sort_unstable();
        let pairs: Vec<_> = by_ends
            .chunk_by(|p, q| p.0 == q.0 && p.1 == q.1)
            .filter_map(|run| match *run {
                [(side, _, e, k), (_, _, f, j)] if e != f => Some((side, (e, k), (f, j))),
                _ => None,
            })
            .collect();
        for (side, p, q) in pairs {
            let body = self.ops.of(side);
            let (Some(ep), Some(eq)) = (body.edge(p.0), body.edge(q.0)) else {
                continue;
            };
            let beside = ep.fins().any(|x| {
                !self.cut.contains_key(&(side, x.face)) && eq.fins().any(|y| y.face == x.face)
            });
            if !beside {
                continue;
            }
            let (Some(pp), Some(pq)) = (self.piece(side, p), self.piece(side, q)) else {
                continue;
            };
            // The piece kept is the straighter one (`PF1012`): a line, else the one that
            // stands less far off its own chord; the first on a tie.
            let (keep, other) = match (self.bow(side, p.0, pp), self.bow(side, q.0, pq)) {
                (Some(bp), Some(bq)) if bq < bp => (q, p),
                (Some(_), Some(_)) => (p, q),
                _ => continue,
            };
            let (Some(lp), Some(op)) = (self.piece(side, keep), self.piece(side, other)) else {
                continue;
            };
            let reach = self.ops.coincidence(
                crate::geom::recorded(ep.accuracy()),
                crate::geom::recorded(eq.accuracy()),
            );
            if !self.within(side, (keep.0, lp), (other.0, op), reach) {
                continue;
            }
            // The kept piece's draft edge runs from its start, or its end where it runs
            // against its operand edge.
            let [s0, s1] = lp.ends;
            let start = if lp.reversed { s1 } else { s0 };
            self.draft
                .merge_edge(op.edge, lp.edge)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
            if let Some(o) = self
                .edges
                .get_mut(&(side, other.0))
                .and_then(|ps| ps.get_mut(other.1))
            {
                o.edge = lp.edge;
                o.reversed = op.ends[0] != start;
                o.shared = true;
            }
        }
        Ok(())
    }

    /// `side`'s piece `(edge, index)`.
    fn piece(&self, side: Side, (edge, k): (EdgeId, usize)) -> Option<Piece> {
        self.edges.get(&(side, edge))?.get(k).copied()
    }

    /// The curve of `side`'s edge `e`.
    fn curve_of(&self, side: Side, e: EdgeId) -> Option<&Curve> {
        match self.ops.of(side).edge(e).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { curve, .. }) => Some(curve),
            _ => None,
        }
    }

    /// How far the piece `p` of `side`'s edge `e` stands off the chord between its ends
    /// ([`ChordFrame`]'s bound, [`chord_frame`]): 0 for a line, `None` where it has no closed form.
    fn bow(&self, side: Side, e: EdgeId, p: Piece) -> Option<f64> {
        let (c, t) = (self.curve_of(side, e)?, p.t?);
        let f = chord_frame(c, t)?;
        Some(f.spread(c, t)?.1)
    }

    /// Whether every point of the piece `other` of `side` is within `reach` of the piece
    /// `keep`, bounded in closed form on `keep`'s chord frame ([`distance_range`]: exact for
    /// a line, a circle and an ellipse). A point of `other` whose place along the chord lies
    /// within `keep`'s range has a point of `keep` at the same place, at most the two pieces'
    /// distances off the chord apart; past that range, add how far past (`PF991`, `PF1012`).
    /// For a straight `keep` this is how far `other` stands off it across and past its ends.
    fn within(
        &self,
        side: Side,
        keep: (EdgeId, Piece),
        other: (EdgeId, Piece),
        reach: f64,
    ) -> bool {
        let (Some(kc), Some(oc), Some(tk), Some(to)) = (
            self.curve_of(side, keep.0),
            self.curve_of(side, other.0),
            keep.1.t,
            other.1.t,
        ) else {
            return false;
        };
        let Some(f) = chord_frame(kc, tk) else {
            return false;
        };
        let (Some((ka, kx)), Some((oa, ox))) = (f.spread(kc, tk), f.spread(oc, to)) else {
            return false;
        };
        let past = (ka.0 - oa.0).max(oa.1 - ka.1).max(0.0);
        let x = kx + ox;
        x * x + past * past <= reach * reach
    }

    /// Records as an edge's accuracy how far its curve ends from a vertex, where that is
    /// beyond the two reaches.
    fn reach(&mut self) -> Result<(), BooleanError> {
        let zone = self.doc.resolution().zone().mm();
        let reach = |r: Option<&Recorded>| r.map_or(zone, |r| r.acc.length().mm().max(zone));
        let mut made = core::mem::take(&mut self.made);
        made.sort_unstable();
        made.dedup();
        for &e in &made {
            let Some(view) = self.draft.edge(e) else {
                continue;
            };
            let g = view.geometry();
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                continue;
            };
            let re = reach(g.accuracy.as_deref());
            let mut need: f64 = 0.0;
            for (v, t) in g.ends.iter().zip([interval.min(), interval.max()]) {
                let Some(vv) = self.draft.vertex(*v) else {
                    continue;
                };
                let gap = curve.point(t).distance(vv.point());
                if gap > re + reach(vv.accuracy()) {
                    need = need.max(gap);
                }
            }
            if need > 0.0 {
                self.record_gap(e, need)?;
            }
        }
        self.made = made;
        Ok(())
    }

    /// A shell in the draft for each of `b`'s, in a region for each of `b`'s solid ones.
    fn shells(&mut self) -> Result<BTreeMap<ShellId, ShellId>, BooleanError> {
        let mut regions: BTreeMap<RegionId, RegionId> = BTreeMap::new();
        regions.insert(RegionId::OUTSIDE, RegionId::OUTSIDE);
        let mut out = BTreeMap::new();
        for s in self.ops.b.shells() {
            let r = s.record().region;
            let region = if let Some(&x) = regions.get(&r) {
                x
            } else {
                let solid = self.ops.b.regions().any(|g| g.id() == r && g.is_solid());
                let x = self.draft.add_region(solid).map_err(draft_defect)?;
                regions.insert(r, x);
                x
            };
            let id = self
                .draft
                .add_shell(ShellRecord::new(region))
                .map_err(draft_defect)?;
            out.insert(s.id(), id);
        }
        Ok(out)
    }

    /// The draft uses of an operand use: its edge's pieces in its sense.
    fn uses_of(
        &self,
        side: Side,
        edge: EdgeId,
        sense: Sense,
    ) -> Result<Vec<(Piece, Sense)>, BooleanError> {
        let pieces = self.edges.get(&(side, edge)).ok_or_else(|| {
            BooleanError::Defect(BooleanDefect::NoEdge {
                operand: side.operand(),
                edge,
            })
        })?;
        let mut out: Vec<(Piece, Sense)> = pieces
            .iter()
            .map(|p| (*p, if p.reversed { sense.reversed() } else { sense }))
            .collect();
        if sense == Sense::Reversed {
            out.reverse();
        }
        Ok(out)
    }

    /// `e` for `side`'s face `f` (record `rec`, cut by `cuts`), or, where `e` is a trace or
    /// fit defect and the face meets a NURBS curve the operands carry, a refusal by name: at
    /// a NURBS edge bounding the face, else at the face when a traced section cuts it and an
    /// operand has a NURBS edge. Before `edge_foot`'s search such calls stopped at that
    /// operand's NURBS edge (80 `BO23h` as built); how imprint reads a NURBS rim or a cut
    /// beside one there is not yet settled. Runs on the error path only.
    fn on_rim(
        &self,
        e: BooleanError,
        side: Side,
        f: FaceId,
        rec: &FaceRecord,
        cuts: &[EdgeId],
    ) -> BooleanError {
        if !matches!(
            e,
            BooleanError::Defect(BooleanDefect::Trace { .. } | BooleanDefect::Loops { .. })
        ) {
            return e;
        }
        let nurbs = |s: &EdgeShape| {
            matches!(
                s,
                EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                }
            )
        };
        let operand = side.operand();
        let refuse = |at| {
            BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                operand,
                at,
                site: crate::error::NurbsSite::Imprint,
            })
        };
        if let Some(u) = rec.loops.iter().flat_map(|l| &l.uses).find(|u| {
            self.ops
                .of(side)
                .edge(u.edge)
                .is_some_and(|x| nurbs(x.shape()))
        }) {
            return refuse(Entity::Edge(u.edge));
        }
        let traced_cut = cuts.iter().any(|&c| {
            self.draft
                .edge(c)
                .is_some_and(|v| nurbs(&v.geometry().shape))
        });
        let nurbs_operand = [Side::A, Side::B]
            .iter()
            .any(|&s| self.ops.of(s).edges().any(|x| nurbs(x.shape())));
        if traced_cut && nurbs_operand {
            return refuse(Entity::Face(f));
        }
        e
    }

    /// Imprints `side`'s face `f`.
    fn face(
        &mut self,
        side: Side,
        f: FaceId,
        shells: &BTreeMap<ShellId, ShellId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let operand = side.operand();
        let view = self
            .ops
            .of(side)
            .face(f)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        let rec = view.record();
        let sides = match side {
            Side::A => rec.sides,
            Side::B => {
                let map = |s: ShellId| {
                    shells
                        .get(&s)
                        .copied()
                        .ok_or(BooleanError::Defect(BooleanDefect::Draft))
                };
                [map(rec.sides[0])?, map(rec.sides[1])?]
            }
        };
        let cuts = self.cut.get(&(side, f)).cloned().unwrap_or_default();
        // The face's uses in the draft, per loop.
        let mut loops: Vec<Vec<(Piece, Sense, &EdgeUse)>> = Vec::with_capacity(rec.loops.len());
        let mut changed = side == Side::B;
        let mut shared = false;
        // With no cut, each draft vertex a use's piece starts at, the operand edge, and
        // whether the piece starts inside its edge (a cut point). Pieces of two edges starting
        // at a cut point make a loop that passes it twice: a pinch. A seam's two uses pass
        // their cut points twice by the one edge, and are no pinch.
        let mut starts: Vec<(VertexId, EdgeId, bool)> = Vec::new();
        for l in &rec.loops {
            let mut out = Vec::with_capacity(l.uses.len());
            for u in &l.uses {
                let ps = self.uses_of(side, u.edge, u.sense)?;
                if cuts.is_empty() {
                    for (k, (p, _)) in ps.iter().enumerate() {
                        if p.t.is_some() {
                            let from = if u.sense == Sense::Forward {
                                p.ends[0]
                            } else {
                                p.ends[1]
                            };
                            starts.push((from, u.edge, k > 0));
                        }
                    }
                }
                changed |= ps.len() > 1 || ps.iter().any(|(p, _)| p.edge != u.edge);
                shared |= ps.iter().any(|(p, _)| p.shared);
                out.extend(ps.into_iter().map(|(p, s)| (p, s, u)));
            }
            loops.push(out);
        }
        if cuts.is_empty() && !changed {
            self.pieces.insert((side, f), vec![f]);
            return Ok(());
        }
        budget.charge(1)?;
        // The pcurves the writer takes in place of a fit: the sections' traced ones, and on a
        // NURBS face each boundary piece's own from the operand (its uv is the operand's: a
        // seam's two uses stand a span apart, which no period of a bounded `u` moves). A
        // procedural face has no chart for the fitter either, so its pieces keep theirs too
        // (BO32). A piece shared with one of `a`'s edges is written on that edge's parameter
        // (PF661), on a NURBS face too: two halves of one traced cut carry the same traced
        // edges as their nets' boundary, which no fit on the net reproduces (PF1749).
        let mut given = self.given.get(&(side, f)).cloned().unwrap_or_default();
        if matches!(view.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
            for (p, s, u) in loops.iter().flatten() {
                if p.shared {
                    given.extend(self.carried(p, *s, u, view.surface()));
                    continue;
                }
                if let UseGeom::Pcurve { curve, interval } = restricted(p, *s, u).geom {
                    given.push(Given {
                        edge: p.edge,
                        sense: *s,
                        pcurve: curve,
                        interval,
                        bound: u.bound.clone(),
                    });
                }
            }
        }
        let mut pinches: BTreeSet<VertexId> = BTreeSet::new();
        if starts.iter().any(|s| s.2) {
            starts.sort_unstable();
            for run in starts.chunk_by(|p, q| p.0 == q.0) {
                let cut = run.iter().any(|s| s.2);
                if cut && run.windows(2).any(|w| matches!(w, [p, q] if p.1 != q.1)) {
                    pinches.extend(run.first().map(|s| s.0));
                }
            }
        }
        let written: Vec<(Vec<LoopRecord>, bool)> = if cuts.is_empty() && pinches.is_empty() {
            let lr = if shared {
                let seq: Vec<Vec<(EdgeId, Sense)>> = loops
                    .iter()
                    .map(|l| l.iter().map(|(p, s, _)| (p.edge, *s)).collect())
                    .collect();
                let proofs = self.proofs;
                let (lr, fitted) = self
                    .write_loops(
                        view.surface(),
                        operand,
                        f,
                        budget,
                        stop,
                        |d, doc, budget| {
                            d.fitted_loops(view.surface(), &seq, &given, doc, proofs, budget, stop)
                        },
                    )
                    .map_err(|e| self.on_rim(e, side, f, rec, &cuts))?;
                certified(&fitted, operand, f)?;
                lr
            } else {
                loops
                    .iter()
                    .map(|l| {
                        LoopRecord::new(l.iter().map(|(p, s, u)| restricted(p, *s, u)).collect())
                    })
                    .collect()
            };
            vec![(lr, true)]
        } else {
            let mut poles = BTreeMap::new();
            for l in &loops {
                for (p, s, _) in l {
                    // Two collapsed edges at one vertex (a horn torus's pole): the loop's
                    // use of the vertex is not named by the vertex alone.
                    if p.t.is_none() && poles.insert(p.ends[0], (p.edge, *s)).is_some() {
                        return Err(BooleanError::Unsupported(BooleanUnsupported::HornPole {
                            operand,
                            face: f,
                        }));
                    }
                }
            }
            // A pole's own pcurve runs its whole collapsed line, the face's while it was
            // whole. A cut that ends at the pole splits that line: each traced cycle there
            // holds only the part between where it arrives and where it leaves, which the
            // writer places from the uses either side (a net's pole by its collapsed side,
            // `open_pole`). Given, the whole line would leave the cycle jumping along the
            // side, PF2813's PoleNeedsEdge (PF3166: a reflected ellipsoid cut through its
            // net's poles). A pole no cut reaches keeps its own pcurve.
            let cut_at: BTreeSet<VertexId> = cuts
                .iter()
                .filter_map(|&c| self.geometry(c))
                .flat_map(|g| g.ends)
                .collect();
            given.retain(|g| {
                !poles
                    .iter()
                    .any(|(v, &(e, _))| e == g.edge && cut_at.contains(v))
            });
            let boundary: Vec<(EdgeId, Sense)> = loops
                .iter()
                .flatten()
                .filter(|(p, _, _)| p.t.is_some())
                .map(|(p, s, _)| (p.edge, *s))
                .collect();
            self.trace(
                view.surface(),
                &boundary,
                &cuts,
                &pinches,
                &poles,
                &given,
                operand,
                f,
                budget,
                stop,
            )
            .map_err(|e| self.on_rim(e, side, f, rec, &cuts))?
        };
        let surface = view.surface().clone();
        let mut ids = Vec::with_capacity(written.len());
        for (lr, keeps) in written {
            let id = if side == Side::A && keeps {
                self.draft
                    .edit_face(f, |r| r.loops = lr)
                    .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
                f
            } else {
                let id = self
                    .draft
                    .add_face(FaceRecord::new(surface.clone(), sides, lr))
                    .map_err(draft_defect)?;
                let from = match side {
                    Side::A => Origin::Face(f),
                    Side::B => Origin::Operand(operand, Entity::Face(f)),
                };
                self.draft.derive(id, from).map_err(draft_defect)?;
                id
            };
            ids.push(id);
        }
        ids.sort_unstable();
        self.pieces.insert((side, f), ids);
        Ok(())
    }

    /// The pieces of a face on `surface` whose boundary runs through `boundary`'s uses
    /// (the first the face's first) and whose cuts are `cuts`, each with whether it holds
    /// the first boundary use.
    #[expect(clippy::too_many_arguments, reason = "the face's read-only context")]
    fn trace(
        &mut self,
        surface: &Surface,
        boundary: &[(EdgeId, Sense)],
        cuts: &[EdgeId],
        pinches: &BTreeSet<VertexId>,
        poles: &BTreeMap<VertexId, (EdgeId, Sense)>,
        given: &[Given],
        operand: scx_brep::Operand,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(Vec<LoopRecord>, bool)>, BooleanError> {
        let trace_err = || BooleanError::Defect(BooleanDefect::Trace { operand, face: f });
        // Cuts that dangle (an end no other half-edge reaches) bound nothing: dropped.
        let mut live: Vec<EdgeId> = cuts
            .iter()
            .copied()
            .filter(|c| !boundary.iter().any(|(e, _)| e == c))
            .collect();
        loop {
            let mut degree: BTreeMap<VertexId, usize> = BTreeMap::new();
            for &(e, s) in boundary {
                let g = self.geometry(e).ok_or_else(trace_err)?;
                *degree.entry(g.start(s)).or_default() += 1;
                *degree.entry(g.end(s)).or_default() += 1;
            }
            for &c in &live {
                let g = self.geometry(c).ok_or_else(trace_err)?;
                *degree.entry(g.ends[0]).or_default() += 1;
                *degree.entry(g.ends[1]).or_default() += 1;
            }
            let before = live.len();
            live.retain(|&c| {
                self.geometry(c).is_some_and(|g| {
                    g.ends
                        .iter()
                        .all(|v| degree.get(v).copied().unwrap_or(0) > 1)
                })
            });
            if live.len() == before {
                break;
            }
        }
        let mut halves = Vec::with_capacity(boundary.len() + 2 * live.len());
        for &(e, s) in boundary {
            halves.push(self.half(e, s).ok_or_else(trace_err)?);
        }
        for &c in &live {
            for s in [Sense::Forward, Sense::Reversed] {
                halves.push(self.half(c, s).ok_or_else(trace_err)?);
            }
        }
        // The cycles. With no cut, a boundary that passes a cut point twice (a pinch: two of
        // the face's edges meet within the zone there) is split at it by its own order, each
        // part a cycle: the parts may cross at the pinch by up to the zone, where no angle
        // orders them.
        let cycles = if live.is_empty() && !pinches.is_empty() {
            pinched_cycles(&halves, pinches)
        } else {
            self.walked_cycles(surface, &halves, poles, operand, f, budget, stop)?
        }
        .ok_or_else(trace_err)?;
        // Each cycle in uv: its uses (a pole it passes gets the face's collapsed edge, a
        // pole it passes again a new one: [`pole_use`]).
        let mut seqs: Vec<Vec<(EdgeId, Sense)>> = Vec::with_capacity(cycles.len());
        for cycle in &cycles {
            let mut uses = Vec::with_capacity(cycle.len() + 1);
            let mut passed = BTreeSet::new();
            for &h in cycle {
                let x = halves.get(h).ok_or_else(trace_err)?;
                uses.push((x.edge, x.sense));
                if let Some(&(edge, sense)) = poles.get(&x.to) {
                    uses.push((pole_use(&mut self.draft, &mut passed, edge, sense)?, sense));
                }
            }
            seqs.push(uses);
        }
        // Each cycle written alone, a cut with no exact pcurve fitted once for both of its
        // cycles (BO24).
        let proofs = self.proofs;
        let (alone, fitted) =
            self.write_loops(surface, operand, f, budget, stop, |d, doc, budget| {
                d.fitted_loops_alone(surface, &seqs, given, doc, proofs, budget, stop)
            })?;
        certified(&fitted, operand, f)?;
        // Each cycle alone as a face: whether it runs counter-clockwise (a piece) or
        // clockwise (a hole), proved by the certified signed area (EC2: a sampled polygon's
        // area turns where a chord's sag outweighs a thin loop's area), and the point test
        // of a piece, filled on first read.
        let sides = [ShellId::from_raw(0); 2]; // unread by the area and the uv test
        let mut rings: Vec<Ring> = Vec::with_capacity(alone.len());
        for lr in alone {
            let rec = FaceRecord::new(surface.clone(), sides, vec![lr.record().clone()]);
            let outer = rec.is_bounded_region().ok_or(BooleanError::Unsupported(
                BooleanUnsupported::LoopSense { operand, face: f },
            ))?;
            rings.push((lr, outer, rec));
        }
        // Pieces: the counter-clockwise cycles; each clockwise one is a hole of the
        // innermost piece holding a point on its own exact curve (as the pin nests a loop by
        // a point on it), judged against the piece's exact pcurves: a sampled polygon, or a
        // point a set step off the hole, misses a hole within that step of its piece's rim.
        let mut holes: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, (_, outer, _)) in rings.iter().enumerate() {
            if *outer {
                holes.entry(i).or_default();
            }
        }
        // Where `q`s, points on one loop, lie against `rec`'s region: the first they show.
        let side_of = |rec: &FaceRecord, qs: &[Point2]| {
            qs.iter().find_map(|&q| match rec.contains_uv(q) {
                Some(s @ (UvSide::Inside | UvSide::Outside)) => Some(s),
                _ => None,
            })
        };
        for (i, (lr, outer, _)) in rings.iter().enumerate() {
            if *outer {
                continue;
            }
            let on = on_loop(lr.record());
            let edges: BTreeSet<EdgeId> = lr.record().uses.iter().map(|u| u.edge).collect();
            let mut around: Vec<usize> = Vec::new();
            for (j, (piece, is_piece, rec)) in rings.iter().enumerate() {
                // A piece along the hole's own edges (a cut's other side) lies beside it,
                // never around it.
                if !is_piece || piece.record().uses.iter().any(|u| edges.contains(&u.edge)) {
                    continue;
                }
                if side_of(rec, &on).ok_or_else(trace_err)? == UvSide::Inside {
                    around.push(j);
                }
            }
            // Pieces around the hole nest one in another: the hole's is the innermost, the
            // one inside every other (by a point on it against each other's exact pcurves,
            // in place of comparing sampled areas).
            let mut inner = None;
            for &j in &around {
                let (piece, _, _) = rings.get(j).ok_or_else(trace_err)?;
                let at = on_loop(piece.record());
                let mut within = true;
                for &k in around.iter().filter(|&&k| k != j) {
                    let (_, _, rec) = rings.get(k).ok_or_else(trace_err)?;
                    if side_of(rec, &at).ok_or_else(trace_err)? != UvSide::Inside {
                        within = false;
                        break;
                    }
                }
                if within {
                    inner = Some(j);
                    break;
                }
            }
            let around = inner.ok_or_else(trace_err)?;
            holes.entry(around).or_default().push(i);
        }
        // Each cycle is in one piece, as its outer loop or a hole: each loop is taken once.
        let mut loops: Vec<Option<ExactLoop>> = rings.into_iter().map(|r| Some(r.0)).collect();
        let mut take = |i: usize| {
            loops
                .get_mut(i)
                .and_then(Option::take)
                .ok_or_else(trace_err)
        };
        let mut pieces = Vec::with_capacity(holes.len());
        for (outer, inner) in holes {
            let keeps = outer == 0 || inner.contains(&0);
            // A piece with no hole is its cycle's loop as written.
            if inner.is_empty() {
                pieces.push((vec![take(outer)?.into_record()], keeps));
                continue;
            }
            // Each cycle was written alone above; the piece's loops are those, placed.
            let seq: Vec<ExactLoop> = core::iter::once(outer)
                .chain(inner)
                .map(&mut take)
                .collect::<Result<_, _>>()?;
            let lr =
                scx_brep::pcurve::placed(surface, seq).map_err(|e| loops_error(&e, operand, f))?;
            pieces.push((lr, keeps));
        }
        Ok(pieces)
    }

    /// The cycles of `halves`, walked from each unused one by the turn at each vertex
    /// ([`next`], or [`fan_next`] where the surface has no normal); `None` where a walk does
    /// not close.
    #[expect(clippy::too_many_arguments, reason = "the face's read-only context")]
    fn walked_cycles(
        &self,
        surface: &Surface,
        halves: &[Half],
        poles: &BTreeMap<VertexId, (EdgeId, Sense)>,
        operand: scx_brep::Operand,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Vec<usize>>>, BooleanError> {
        let mut out: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (i, h) in halves.iter().enumerate() {
            out.entry(h.from).or_default().push(i);
        }
        let mut foot = |q: Point3| -> Result<Point2, BooleanError> {
            budget.charge(1)?;
            Ok(surface
                .invert(q, None, None, budget, stop)
                .map_err(|e| {
                    BooleanError::of_surface(e, operand, f, crate::error::NurbsSite::SurfaceFoot)
                })?
                .into_foot()
                .at)
        };
        // Each vertex's view: the surface's normal there, else (a pole of the face, a point
        // where the surface has no normal) the order of its half-edges in uv.
        let mut normals: BTreeMap<VertexId, Vec3> = BTreeMap::new();
        let mut fans: BTreeMap<VertexId, Fan> = BTreeMap::new();
        for (&v, leaving) in &out {
            let p = self
                .draft
                .vertex(v)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
                .point();
            let at = foot(p)?;
            // At a pole of the face, only a normal proved over the whole pole line (a
            // sphere's) orders the half-edges: the foot of a cone's apex has the normal along
            // one generator.
            let pole = poles.contains_key(&v);
            let n = if pole {
                pole_normal(surface, p)
            } else {
                surface
                    .normal(at, [Approach::Above; 2])
                    .map(UnitVec3::as_vec)
            };
            if let Some(n) = n {
                normals.insert(v, n);
                continue;
            }
            let first = leaving.first().and_then(|&h| halves.get(h));
            let off = first.map(|h| foot(p + h.out_chord)).transpose()?;
            fans.insert(v, Fan::new(surface, p, at, pole, off));
        }
        // Each half-edge's place in the fan at either end it has one: along its tangent and
        // at its chord's end.
        let mut lead: Vec<Option<[f64; 2]>> = vec![None; halves.len()];
        let mut trail: Vec<Option<[f64; 2]>> = vec![None; halves.len()];
        for (i, h) in halves.iter().enumerate() {
            for (end, dir, chord, slot) in [
                (h.from, h.out, h.out_chord, lead.get_mut(i)),
                (h.to, h.back, h.back_chord, trail.get_mut(i)),
            ] {
                let (Some(fan), Some(slot)) = (fans.get(&end), slot) else {
                    continue;
                };
                let tan = fan.place(foot(fan.point + dir * chord.length())?);
                *slot = Some([tan, fan.place(foot(fan.point + chord)?)]);
            }
        }
        // The cycles.
        let zone = self.doc.resolution().zone().mm();
        let mut used = vec![false; halves.len()];
        let mut cycles: Vec<Vec<usize>> = Vec::new();
        for start in 0..halves.len() {
            if used.get(start).copied().unwrap_or(true) {
                continue;
            }
            let mut cycle = Vec::new();
            let mut h = start;
            loop {
                match used.get_mut(h) {
                    Some(u) if !*u => *u = true,
                    Some(_) if h == start => break,
                    _ => return Ok(None),
                }
                cycle.push(h);
                let Some(at) = halves.get(h) else {
                    return Ok(None);
                };
                let Some(cand) = out.get(&at.to) else {
                    return Ok(None);
                };
                let nh = match (normals.get(&at.to), fans.get(&at.to)) {
                    (Some(&n), _) => next(halves, h, cand, n, zone, &|x, out, d, within| {
                        self.chord_at(x, out, d, within)
                    }),
                    (None, Some(fan)) => fan_next(halves, h, cand, &lead, &trail, fan),
                    (None, None) => None,
                };
                let Some(nh) = nh else {
                    return Ok(None);
                };
                h = nh;
                if cycle.len() > halves.len() {
                    return Ok(None);
                }
            }
            cycles.push(cycle);
        }
        Ok(Some(cycles))
    }

    /// The end of half-edge `h` (its `from` when `out`, else its `to`), and from it to the
    /// point of it `d` away, along the half-edge: a chord of one common length for every
    /// half-edge at a vertex, where [`next`]'s chords decide, searched over the fraction
    /// `within` of the half-edge ([`CHORD`] or [`REACH`]). `None` where the half-edge is not a
    /// curve or its chord over `within` is shorter than `d`.
    fn chord_at(&self, h: &Half, out: bool, d: f64, within: f64) -> Chord {
        let g = self.geometry(h.edge)?;
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return None;
        };
        let (s0, s1) = (interval.min(), interval.max());
        let step = interval.length() * within;
        // Leaving the low end runs up the parameter, leaving the high end down.
        let low = out == (h.sense == Sense::Forward);
        let (a, b) = if low {
            (s0, s0 + step)
        } else {
            (s1, s1 - step)
        };
        let p = curve.point(a);
        let off = |t: f64| curve.point(t) - p;
        if off(b).length() < d {
            return None;
        }
        // The chord's length rises from 0 at the end to at least `d` at the CHORD point:
        // bisect for `d`.
        let (mut lo, mut hi) = (a, b);
        for _ in 0..64 {
            let mid = 0.5 * (lo + hi);
            if mid == lo || mid == hi {
                break;
            }
            if off(mid).length() < d {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Some((p, off(hi)))
    }

    fn geometry(&self, e: EdgeId) -> Option<&EdgeGeom> {
        self.draft.edge(e).map(scx_brep::Edge::geometry)
    }

    /// The half-edge of draft edge `e` in `sense`.
    fn half(&self, e: EdgeId, sense: Sense) -> Option<Half> {
        let g = self.geometry(e)?;
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return None;
        };
        let (s0, s1) = (interval.min(), interval.max());
        let step = interval.length() * CHORD;
        let dir = |t: f64, side: Approach| curve.tangent_dir(t, side).map(UnitVec3::as_vec);
        let (d0, d1) = (dir(s0, Approach::Above)?, dir(s1, Approach::Below)?);
        let (p0, p1) = (curve.point(s0), curve.point(s1));
        let (c0, c1) = (curve.point(s0 + step) - p0, curve.point(s1 - step) - p1);
        // The first two derivatives at each end, in the direction of travel away from it
        // (reversing a parameter negates `C'` and keeps `C''`).
        let j0 = curve.jet::<2>(s0, Approach::Above).d;
        let j1 = curve.jet::<2>(s1, Approach::Below).d;
        let (k0, k1) = ([j0[0], j0[1]], [-j1[0], j1[1]]);
        let zone = self.doc.resolution().zone().mm();
        let (l0, l1) = (
            curve.direction_slack(s0, s1, zone),
            curve.direction_slack(s1, s0, zone),
        );
        Some(match sense {
            Sense::Forward => Half {
                edge: e,
                sense,
                from: g.ends[0],
                to: g.ends[1],
                out: d0,
                out_chord: c0,
                out_jet: k0,
                out_slack: l0,
                back: -d1,
                back_chord: c1,
                back_jet: k1,
                back_slack: l1,
            },
            Sense::Reversed => Half {
                edge: e,
                sense,
                from: g.ends[1],
                to: g.ends[0],
                out: -d1,
                out_chord: c1,
                out_jet: k1,
                out_slack: l1,
                back: d0,
                back_chord: c0,
                back_jet: k0,
                back_slack: l0,
            },
        })
    }
}

/// A use of piece `p` in `sense` with the operand use `u`'s pcurve over the piece.
fn restricted(p: &Piece, sense: Sense, u: &EdgeUse) -> EdgeUse {
    let geom = match (&u.geom, p.t) {
        (UseGeom::Pcurve { curve, .. }, Some(t)) => UseGeom::Pcurve {
            curve: curve.clone(),
            interval: t,
        },
        (g, _) => g.clone(),
    };
    let mut out = EdgeUse::new(p.edge, sense, geom);
    out.bound.clone_from(&u.bound);
    out
}

/// The largest distance `|a(s) - b(shift.unapply(s))|` over `over` for two lines: their
/// difference is affine in `s`, so it is the larger of the two ends', rounded up. `None` for
/// any other kinds.
fn lines_apart(a: &Curve, b: &Curve, over: Extent1d, shift: ParamShift) -> Option<f64> {
    let (Curve::Line(a), Curve::Line(b)) = (a, b) else {
        return None;
    };
    let end = |s: f64| {
        let s = Ivl::from(s);
        let t = s * Ivl::from(shift.stretch()) - Ivl::from(shift.by());
        (a.point_over(s) - b.point_over(t)).norm().hi
    };
    Some(end(over.min()).max(end(over.max())))
}

/// The interval of a curve edge.
fn interval_of(g: &EdgeGeom) -> Option<Extent1d> {
    match g.shape {
        EdgeShape::Curve { interval, .. } => Some(interval),
        EdgeShape::Collapsed => None,
    }
}

/// The error the pcurve writer's refusal of kind `kind` is at `operand`'s face `face`.
/// The edge a face's use of the collapsed edge `edge` in `sense` takes, `seen` holding the
/// face's uses of collapsed edges so far (each edge with whether it runs forward): `edge` the first time, a new collapsed edge at its
/// vertex (derived from `edge`) each time after. A face passing a pole twice (the piece
/// round a pole that sections end at, the face's seam between the passes) cannot use one
/// edge twice in one sense: its two fins could not be told apart.
pub(crate) fn pole_use(
    draft: &mut Draft,
    seen: &mut BTreeSet<(EdgeId, bool)>,
    edge: EdgeId,
    sense: Sense,
) -> Result<EdgeId, BooleanError> {
    let forward = sense == Sense::Forward;
    if seen.insert((edge, forward)) {
        return Ok(edge);
    }
    let v = draft
        .edge(edge)
        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
        .geometry()
        .ends[0];
    let again = draft
        .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
        .map_err(draft_defect)?;
    draft
        .derive(again, Origin::Edge(edge))
        .map_err(draft_defect)?;
    seen.insert((again, forward));
    Ok(again)
}

/// PF605 step 1: where the writer found the draft's `edge` off `surface` by `miss`, and
/// it is a straight edge along a plane, one run, its verdict read once from both ends
/// (`contact::plane_run_gap`) as the contact stage matched it: within `within` as a whole
/// when an end is, its ends' spread no wider than the rounding of copies. Its gap, the
/// farther end's distance, is recorded as its accuracy; whether it was. Read by the loops
/// writer (`Build::write_loops`) and by `build`'s splice of a merged face, so an
/// edge both stages met is recorded alike.
pub(crate) fn record_plane_run(
    draft: &mut Draft,
    edge: EdgeId,
    miss: f64,
    surface: &Surface,
    within: f64,
) -> Result<bool, BooleanError> {
    let shape = draft.edge(edge).map(|v| v.geometry().shape.clone());
    let Some(EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    }) = &shape
    else {
        return Ok(false);
    };
    let Some(gap) = crate::contact::plane_run_gap(l, interval, surface, miss, within) else {
        return Ok(false);
    };
    record_gap(draft, edge, gap)?;
    Ok(true)
}

/// The coincidence of the draft's `edge` with `operand`'s face `f`, widened by the gap its
/// end vertices record ([`ends_gap`]). The face reads its own accuracy with the records of
/// its rim entities about the edge ([`accuracy_near`] over the edge's box grown by its own
/// record and its ends' gap): a record counts where it is (research 98, PF2329 S3). An edge
/// that cannot be boxed reads the whole rim.
pub(crate) fn met(
    ops: Operands<'_>,
    draft: &Draft,
    edge: EdgeId,
    operand: scx_brep::Operand,
    f: FaceId,
) -> f64 {
    let view = draft.edge(edge);
    let acc = view.and_then(|v| crate::geom::recorded(v.accuracy()));
    let ends = ends_gap(draft, [edge]);
    let side = if operand == Side::A.operand() {
        Side::A
    } else {
        Side::B
    };
    let grow = acc.map_or(0.0, |a| a.length().mm()) + ends;
    let at = view
        .and_then(|v| match &v.geometry().shape {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.enclose_over(interval.min(), interval.max());
                Extent3d::from_corners(
                    Point3::new(p.x.lo, p.y.lo, p.z.lo),
                    Point3::new(p.x.hi, p.y.hi, p.z.hi),
                )
            }
            EdgeShape::Collapsed => None,
        })
        .and_then(|b| b.expanded(grow));
    let face = ops.of(side).face(f).and_then(|face| match at {
        Some(b) => accuracy_near(face, &b),
        None => face.rim_accuracy(),
    });
    ops.coincidence(acc, face) + ends
}

/// Records the measured distance `mm` as `edge`'s accuracy. A Sampled edge stays Sampled
/// (its gap joins the record it has).
fn record_gap(draft: &mut Draft, edge: EdgeId, mm: f64) -> Result<(), BooleanError> {
    let g = draft
        .edge_mut(edge)
        .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
    let basis = g
        .accuracy
        .as_ref()
        .map_or(Basis::Measured, |r| Basis::Measured.join(r.basis));
    let r = measured(mm).ok_or_else(unbounded)?;
    g.accuracy = Some(Arc::new(Recorded { basis, ..*r }));
    Ok(())
}

/// The largest gap the end vertices of the draft's `edges` record. A merged point's gap is
/// how far its places stand from its vertex, so a piece of the draft between merged points
/// lies on a face within the coincidence plus that gap, as stage 4 reads such a piece
/// (`faceface`'s window spans, `reach + gap`). The loop writer (`Build::met`) and the
/// lone-piece test (`classify::lies_on`) hold it to the same reach (PF1156: a screw edge's
/// end merged with a block's corner 1.000001e-5 off, the vertex 5e-6 from each, so the piece
/// between runs out to 1.0000005e-5 from the block's face).
pub(crate) fn ends_gap(draft: &Draft, edges: impl IntoIterator<Item = EdgeId>) -> f64 {
    edges
        .into_iter()
        .filter_map(|e| draft.edge(e))
        .flat_map(|v| v.geometry().ends)
        .filter_map(|x| crate::geom::recorded(draft.vertex(x)?.accuracy()))
        .map(|a| a.length().mm())
        .fold(0.0, f64::max)
}

/// A fit's budget running out is the Boolean's, and a stop its cancel; a refusal of kind
/// Unsupported is [`BooleanUnsupported::Pcurve`]; anything else a defect.
pub(crate) const fn loops_error(
    e: &PcurveWriteError,
    operand: scx_brep::Operand,
    face: FaceId,
) -> BooleanError {
    match e {
        PcurveWriteError::Fit {
            cause: FitCause::Exhausted(x),
            ..
        } => BooleanError::of_budget(*x),
        PcurveWriteError::Fit {
            cause: FitCause::Stopped,
            ..
        } => BooleanError::Cancelled,
        _ => match e.kind() {
            scx_num::error::ErrorKind::Unsupported => {
                BooleanError::Unsupported(BooleanUnsupported::Pcurve { operand, face })
            }
            _ => BooleanError::Defect(BooleanDefect::Loops { operand, face }),
        },
    }
}

/// The fitted pcurves of `operand`'s face `face` (BO24), each accepted only when its
/// certified gap is within D10's sum, so no edge's accuracy is raised: a fit whose bound
/// is unproven, or past the edge's reach plus the zone, is
/// [`BooleanUnsupported::Pcurve`], as before the fitter.
pub(crate) fn certified(
    fitted: &[FittedUse],
    operand: scx_brep::Operand,
    face: FaceId,
) -> Result<(), BooleanError> {
    if fitted.iter().any(|u| !u.proved || u.raise.is_some()) {
        return Err(BooleanError::Unsupported(BooleanUnsupported::Pcurve {
            operand,
            face,
        }));
    }
    Ok(())
}

/// A half-edge: a draft edge in one sense, with its directions at both ends.
#[derive(Debug, Clone, Copy)]
struct Half {
    edge: EdgeId,
    sense: Sense,
    from: VertexId,
    to: VertexId,
    /// The unit direction leaving `from`.
    out: Vec3,
    /// From `from` to the point `CHORD` of the way along.
    out_chord: Vec3,
    /// The unit direction back along the half-edge at `to`.
    back: Vec3,
    /// From `to` to the point `CHORD` of the way back.
    back_chord: Vec3,
    /// `C'` and `C''` at `from`, in the direction of travel.
    out_jet: [Vec3; 2],
    /// `C'` and `C''` at `to`, in the direction back along the half-edge.
    back_jet: [Vec3; 2],
    /// How far `out` may stand from the true direction, in radians, beyond rounding:
    /// [`Curve::direction_slack`].
    out_slack: f64,
    /// How far `back` may stand from the true direction: [`Curve::direction_slack`].
    back_slack: f64,
}

/// The clockwise angle about `n` from `r` to `x`, in `(0, 2 pi]`; `None` when either has
/// no direction across `n`.
fn clockwise(n: Vec3, r: Vec3, x: Vec3) -> Option<f64> {
    let flat = |v: Vec3| v - n * v.dot(n);
    let e1 = flat(r).normalized()?.as_vec();
    let e2 = n.cross(e1);
    let xf = flat(x);
    if xf.length() == 0.0 {
        return None;
    }
    let ccw = atan2(xf.dot(e2), xf.dot(e1));
    let ccw = if ccw < 0.0 { ccw + TAU } else { ccw };
    Some(if ccw <= 0.0 { TAU } else { TAU - ccw })
}

/// The signed curvature about `n` of a curve leaving a point with derivatives `jet`, as it
/// shows in the plane normal to `n`: positive turning counter-clockwise. `None` where the
/// first derivative has no length in that plane.
fn turn(n: Vec3, jet: [Vec3; 2]) -> Option<f64> {
    let [d1, d2] = jet;
    let flat = d1 - n * d1.dot(n);
    let speed = flat.length();
    let k = d1.cross(d2).dot(n) / (speed * speed * speed);
    (speed > 0.0 && k.is_finite()).then_some(k)
}

/// Two turns closer than this, relative to the larger, are one: the chords decide.
const TURN_TIE: f64 = 1e-9;

/// Whether turns `a` and `b` are one, within [`TURN_TIE`].
fn turn_tie(a: f64, b: f64) -> bool {
    (a - b).abs() <= TURN_TIE * a.abs().max(b.abs())
}

/// Whether two curves leaving one vertex at directions `angle` apart, with curvatures
/// `a` and `b` about the normal, are one touch: where they cross again, the lens between
/// stands no deeper than `zone` (about `angle^2 / (2 |a - b|)`; research 04 SS4's depth
/// rule), so the curvatures order them, as they do two tangent curves. Where the
/// curvatures agree with the directions the order is the same either way. A plane's trace
/// on a rim leaves a vertex a hair off the tangent of the rim's arc there (the pocket
/// grazing a slanted face).
fn lens_touch(angle: f64, a: Option<f64>, b: Option<f64>, zone: f64) -> bool {
    let (Some(a), Some(b)) = (a, b) else {
        return false;
    };
    !turn_tie(a, b) && angle * angle <= 2.0 * zone * (a - b).abs()
}

/// The cycles of a boundary with no cut, `halves` in its loops' order, split at each of
/// `pinches` it passes twice: from the second pass back to the first is a cycle of its own.
/// `None` where the halves do not chain into closed loops.
fn pinched_cycles(halves: &[Half], pinches: &BTreeSet<VertexId>) -> Option<Vec<Vec<usize>>> {
    let mut cycles = Vec::new();
    let mut path: Vec<usize> = Vec::new();
    for (i, h) in halves.iter().enumerate() {
        if let Some(&last) = path.last()
            && halves.get(last)?.to != h.from
        {
            return None;
        }
        path.push(i);
        let first = halves.get(*path.first()?)?.from;
        if h.to == first {
            cycles.push(core::mem::take(&mut path));
            continue;
        }
        if pinches.contains(&h.to) {
            let mut k = None;
            for (j, &q) in path.iter().enumerate().skip(1) {
                if halves.get(q)?.from == h.to {
                    k = Some(j);
                    break;
                }
            }
            if let Some(k) = k {
                cycles.push(path.split_off(k));
            }
        }
    }
    // A part that runs out along one edge and back (two pieces folded into one,
    // [`Build::alike`]) bounds nothing.
    cycles.retain(|c| {
        !matches!(c.as_slice(), [p, q] if halves.get(*p).zip(halves.get(*q)).is_some_and(|(x, y)| x.edge == y.edge && x.sense != y.sense))
    });
    path.is_empty().then_some(cycles)
}

/// The best candidate so far in [`next`]: its index, angle, curvature (if defined), chord
/// angle (once a tie has asked for it) and slack.
type Best = (usize, f64, Option<f64>, Option<f64>, f64);

/// The half-edge after `h` among `cand` (leaving `h`'s end), about the normal `n` there:
/// the first clockwise from the way back, its twin only when it is the only one.
///
/// Directions that tie (closer than [`TIE`] plus their [`slack`]s) are ordered by the
/// next term of the angle at a common small distance `s` from the vertex. A curve leaving
/// along `t` with curvature `k` about `n` runs at `s` as `t + (k s / 2) (n x t)` to second
/// order, so the clockwise angle from the way back to a candidate is
/// `tan + (k_back - k_out) s / 2`: the larger `k_out`, the smaller the angle, and along the
/// way back (`tan` 0 or a full turn) the sign of `k_back - k_out` says on which side of the
/// way back the candidate leaves. Only where the curvatures tie too, or one is not to be
/// trusted (a cusp, a curve leaving along `n`, a NURBS curve's), do the chords decide. A
/// chord over a fixed fraction of each half-edge cannot order two tangent arcs alone: two
/// circles' arcs of equal sweep have chords at equal angles whatever their radii. So the
/// chords run one common length `d` from the vertex (`chord_at`; the shortest of the
/// half-edges' [`CHORD`] chords there): two curves in second-order contact (a G2 round
/// leaving its body's rim) part by their third-order terms at a common distance, while
/// chords over each half-edge's own fraction differ by the curvature times the difference
/// of the lengths, and so would order them by length.
fn next(
    halves: &[Half],
    h: usize,
    cand: &[usize],
    n: Vec3,
    zone: f64,
    chord_at: &dyn Fn(&Half, bool, f64, f64) -> Chord,
) -> Option<usize> {
    let at = halves.get(h)?;
    let twin = |c: &Half| c.edge == at.edge && c.sense != at.sense;
    let d = cand
        .iter()
        .filter_map(|&c| halves.get(c))
        .filter(|x| !twin(x))
        .map(|x| x.out_chord.length())
        .fold(at.back_chord.length(), f64::min);
    // The chords cost a search each: found only where a tie asks for them.
    let back_chord = core::cell::OnceCell::new();
    let back = || *back_chord.get_or_init(|| chord_at(at, false, d, CHORD));
    let way_back = || back().map_or(at.back_chord, |(_, c)| c);
    // Main's reading: each chord from its own end, at `d`.
    let chord_of = |x: &Half| {
        let out = chord_at(x, true, d, CHORD).map_or(x.out_chord, |(_, c)| c);
        clockwise(n, way_back(), out).unwrap_or(TAU)
    };
    // Where two tied curves part by more than the zone, their side is read there
    // (`PF1114`): at the first of `2d`, `4d`, ... within both curves' reach where the one's
    // point stands farther than the zone across the other's chord, and has moved across it by
    // more than the zone since `d`. Each point is the curve's own point at that distance from
    // its own end, and both are seen from `r`'s end, so the offset between ends the merge put
    // at one vertex a little apart is kept. Close in, that offset (up to the zone) and the
    // directions' difference (within their slacks) can disagree, and only where the curves
    // part is the side theirs: #25023's section leaves the torus's vertex 7.5e-6 off the
    // seam meridian, tangent to it, turns towards it without crossing and parts on the
    // offset's side; pf48's notch rim leaves 8.4e-6 off the line it ties with, 1.5e-4 rad off
    // its direction, crosses it at 0.056 and parts on the direction's side. Curves that
    // never part within their reach (two parallel lines a merge apart) keep main's reading.
    // Returns `x`'s point and `r`'s, from `r`'s end.
    let parted = |x: (&Half, bool), r: (&Half, bool)| -> Option<(Vec3, Vec3)> {
        let at_s = |s: f64| {
            let (xe, xc) = chord_at(x.0, x.1, s, REACH)?;
            let (re, rc) = chord_at(r.0, r.1, s, REACH)?;
            let xs = (xe + xc) - re;
            let gap = xs.dot(n.cross(rc.normalized()?.as_vec()));
            Some((xs, rc, gap))
        };
        let (_, _, g0) = at_s(d)?;
        let mut s = 2.0 * d;
        while let Some((xs, rs, g)) = at_s(s) {
            if g.abs() > zone && (g - g0).abs() > zone {
                return Some((xs, rs));
            }
            s *= 2.0;
        }
        None
    };
    // A direction with slack has no trustworthy curvature either.
    let back_turn = (at.back_slack == 0.0)
        .then(|| turn(n, at.back_jet))
        .flatten();
    // The candidate, its angle, its curvature (if defined), its chord angle and its slack.
    let mut best: Option<Best> = None;
    for &c in cand {
        let x = halves.get(c)?;
        if twin(x) {
            continue;
        }
        let tan = clockwise(n, at.back, x.out).unwrap_or(TAU);
        let mut chord = None;
        let out_turn = (x.out_slack == 0.0).then(|| turn(n, x.out_jet)).flatten();
        let tie = TIE + at.back_slack + x.out_slack;
        // Along the way back, the tangent decides nothing: the sign of `k_back - k_out`
        // (else the chord) says on which side of it the candidate leaves.
        let tan = if tan < tie
            || tan > TAU - tie
            || lens_touch(tan.min(TAU - tan), back_turn, out_turn, zone)
        {
            match back_turn.zip(out_turn) {
                Some((b, o)) if !turn_tie(b, o) && b > o => 0.0,
                Some((b, o)) if !turn_tie(b, o) => TAU,
                _ => match parted((x, true), (at, false)) {
                    Some((xs, rs)) => clockwise(n, rs, xs).unwrap_or(TAU),
                    None => *chord.insert(chord_of(x)),
                },
            }
        } else {
            tan
        };
        // Among tied directions, the more a candidate turns counter-clockwise, the smaller
        // its clockwise angle.
        let better = match best {
            None => true,
            Some((bi, bt, bo, bc, bs))
                if (tan - bt).abs() < TIE + x.out_slack + bs
                    || lens_touch(tan - bt, out_turn, bo, zone) =>
            {
                match (out_turn, bo) {
                    (Some(o), Some(bo)) if !turn_tie(o, bo) => o > bo,
                    _ => {
                        let b = halves.get(bi)?;
                        if let Some((xs, bs)) = parted((x, true), (b, true)) {
                            let r = way_back();
                            clockwise(n, r, xs).unwrap_or(TAU) < clockwise(n, r, bs).unwrap_or(TAU)
                        } else {
                            let bc = match bc {
                                Some(v) => v,
                                None => chord_of(b),
                            };
                            if let Some((_, _, _, slot, _)) = best.as_mut() {
                                *slot = Some(bc);
                            }
                            *chord.get_or_insert_with(|| chord_of(x)) < bc
                        }
                    }
                }
            }
            Some((_, bt, _, _, _)) => tan < bt,
        };
        if better {
            best = Some((c, tan, out_turn, chord, x.out_slack));
        }
    }
    best.map(|(c, _, _, _, _)| c).or_else(|| {
        cand.iter()
            .copied()
            .find(|&c| halves.get(c).is_some_and(twin))
    })
}

/// The normal at the surface's pole line nearest `p`, where one cone is proved to hold the
/// normal along the whole line ([`Surface::normal_cone_over`]): its axis. `None` where the
/// surface lists no pole line or the line has no proved normal (a cone's apex).
fn pole_normal(surface: &Surface, p: Point3) -> Option<Vec3> {
    let line = surface
        .pole_lines()
        .into_iter()
        .flatten()
        .min_by(|a, b| (a.point - p).length().total_cmp(&(b.point - p).length()))?;
    let u = surface.domain().u.working(Clamp::Sample);
    let uv = Extent2d::from_intervals(u, Extent1d::point(line.v)?);
    let (axis, _) = surface.normal_cone_over(uv)?;
    axis.normalized().map(UnitVec3::as_vec)
}

/// How the half-edges round a vertex where the surface has no normal are ordered: by where
/// each lies in uv, as the pin's uv sector orders them (`vertexuse::compute_uv_sector`).
///
/// At a pole of the face (a collapsed iso line: a cone's apex) each half-edge leaves the
/// pole line at its own place along it, the parameter that runs along the line; the pin
/// steps each edge's uv point onto the pole line along its tangent
/// (`find_degen_param_for_direction`), and here each half-edge is placed by the foot of a
/// point along its tangent. No view along one normal orders them: a cone steeper than 45
/// degrees folds along any one generator's normal. Elsewhere (a point the chart passes
/// regularly but where the surface has no normal) they are ordered by their angle about the
/// vertex's uv point.
#[derive(Debug, Clone, Copy)]
struct Fan {
    /// The vertex.
    point: Point3,
    /// The vertex's uv point.
    at: Point2,
    /// The parameter that places a half-edge: `Some(0)` u (a pole line at constant v),
    /// `Some(1)` v, `None` the angle about `at`.
    along: Option<usize>,
    /// `1` where the place grows clockwise about the normal `S_u x S_v`, `-1` where it
    /// shrinks.
    sign: f64,
    /// The period of the place, if it wraps.
    period: Option<f64>,
    /// The periods of u and v, to bring a point across a seam beside `at`.
    seams: [Option<f64>; 2],
}

impl Fan {
    /// The fan at `point`, whose uv point is `at`, at a pole of the face (`pole`) or
    /// elsewhere, `off` the uv point of some point a little along a half-edge leaving it.
    fn new(surface: &Surface, point: Point3, at: Point2, pole: bool, off: Option<Point2>) -> Self {
        let domain = surface.domain();
        let seams = [domain.u.period(), domain.v.period()];
        let mut fan = Self {
            point,
            at,
            along: None,
            // The angle grows counter-clockwise in uv, so about `S_u x S_v`.
            sign: -1.0,
            period: Some(TAU),
            seams,
        };
        if !pole {
            return fan;
        }
        // The pole line runs along the parameter whose partial vanishes there. Near it, a
        // point stands off the line along the other partial, `S_r` times its step `dr`, so
        // the place grows about the normal as `(S_r dr) x S_along` does: for u along,
        // `S_v x S_u` is the normal reversed, clockwise for `dv > 0`; for v along,
        // `S_u x S_v` is the normal, counter-clockwise for `du > 0`.
        let j = surface.jet::<1>(at, [Approach::Above; 2]);
        let size = |i: usize, k: usize| j.get(i, k).map_or(0.0, Vec3::length);
        let along_u = size(1, 0) <= size(0, 1);
        let step = off.map(|q| {
            let q = fan.beside(q);
            if along_u { q.y - at.y } else { q.x - at.x }
        });
        fan.along = Some(usize::from(!along_u));
        fan.period = if along_u { seams[0] } else { seams[1] };
        fan.sign = match (along_u, step.is_some_and(|d| d > 0.0)) {
            (true, true) | (false, false) => 1.0,
            (true, false) | (false, true) => -1.0,
        };
        fan
    }

    /// `q`, moved by whole periods to lie beside `at` across any seam.
    fn beside(&self, q: Point2) -> Point2 {
        let near = |x: f64, to: f64, period: Option<f64>| match period {
            Some(p) if p > 0.0 => x - p * ((x - to) / p).round(),
            _ => x,
        };
        let [pu, pv] = self.seams;
        Point2::new(near(q.x, self.at.x, pu), near(q.y, self.at.y, pv))
    }

    /// The place of the uv point `q` in the fan.
    fn place(&self, q: Point2) -> f64 {
        match self.along {
            Some(0) => q.x,
            Some(_) => q.y,
            None => {
                let q = self.beside(q);
                atan2(q.y - self.at.y, q.x - self.at.x)
            }
        }
    }

    /// How far clockwise place `a` lies from place `b`, as a key that sorts the nearest
    /// first: within one period where the place wraps, else the places after `b` before
    /// those at or before it.
    fn key(&self, a: f64, b: f64) -> FanKey {
        let d = self.sign * (a - b);
        match self.period {
            Some(p) => {
                let r = d.rem_euclid(p);
                (false, if r > 0.0 { r } else { p })
            }
            None => (d <= 0.0, d),
        }
    }
}

/// How far clockwise one place lies from another in a fan ([`Fan::key`]): whether it
/// wraps past the other, then the distance.
type FanKey = (bool, f64);

/// The half-edge after `h` among `cand` (leaving `h`'s end) at a vertex with fan `fan`:
/// the first clockwise from the way back by its place, its twin only when it is the only
/// one. `lead` and `trail` hold each half-edge's places at its start and end, along its
/// tangent and at its chord's end. Directions that tie (closer than [`TIE`] plus their
/// [`slack`]s, as [`next`] ties them) are ordered by their chords' places.
fn fan_next(
    halves: &[Half],
    h: usize,
    cand: &[usize],
    lead: &[Option<[f64; 2]>],
    trail: &[Option<[f64; 2]>],
    fan: &Fan,
) -> Option<usize> {
    let at = halves.get(h)?;
    let [b_tan, b_chord] = (*trail.get(h)?)?;
    let twin = |c: &Half| c.edge == at.edge && c.sense != at.sense;
    let angle = |a: Vec3, b: Vec3| atan2(a.cross(b).length(), a.dot(b));
    // The candidate, its key, its chord's key, its direction and its slack.
    let mut best: Option<(usize, FanKey, FanKey, Vec3, f64)> = None;
    for &c in cand {
        let x = halves.get(c)?;
        if twin(x) {
            continue;
        }
        let [x_tan, x_chord] = (*lead.get(c)?)?;
        let chord = fan.key(x_chord, b_chord);
        // Along the way back, the tangent decides nothing: the chord does.
        let tan = if angle(at.back, x.out) < TIE + at.back_slack + x.out_slack {
            chord
        } else {
            fan.key(x_tan, b_tan)
        };
        let better = match best {
            None => true,
            Some((_, _, bc, bo, bs)) if angle(bo, x.out) < TIE + bs + x.out_slack => chord < bc,
            Some((_, bt, ..)) => tan < bt,
        };
        if better {
            best = Some((c, tan, chord, x.out, x.out_slack));
        }
    }
    best.map(|(c, ..)| c).or_else(|| {
        cand.iter()
            .copied()
            .find(|&c| halves.get(c).is_some_and(twin))
    })
}

/// Points on `lp`'s exact pcurves in uv: each use's middle, then its quarters, so a test
/// one cannot settle (it lies on another loop) has others to try.
pub(crate) fn on_loop(lp: &LoopRecord) -> Vec<Point2> {
    let mut out = Vec::with_capacity(lp.uses.len() * 3);
    for f in [0.5, 0.25, 0.75] {
        for u in &lp.uses {
            if let UseGeom::Pcurve { curve, interval } = &u.geom {
                out.push(curve.point(interval.min() + f * interval.length()));
            }
        }
    }
    out
}

/// A frame on the chord of `curve` over `t`: its start, and unit vectors along the chord and
/// across it.
struct ChordFrame {
    o: Point3,
    along: Vec3,
    across: [Vec3; 2],
}

/// [`ChordFrame`] on the chord of `curve` over `t`; `None` where its ends meet.
fn chord_frame(curve: &Curve, t: Extent1d) -> Option<ChordFrame> {
    let o = curve.point(t.min());
    let (_, u) = (curve.point(t.max()) - o).length_and_unit()?;
    let [_, y, z] = u.as_vec().make_unit_ortho_vectors(None).ok()?;
    Some(ChordFrame {
        o,
        along: u.as_vec(),
        across: [y.as_vec(), z.as_vec()],
    })
}

impl ChordFrame {
    /// The range of `curve` over `t` along the chord, and a bound on how far it stands off
    /// the chord's line (the two across ranges' largest sizes, combined): in closed form by
    /// [`distance_range`], `None` for a kind it does not take.
    fn spread(&self, curve: &Curve, t: Extent1d) -> Option<((f64, f64), f64)> {
        let far = |n: Vec3| distance_range(curve, t, self.o, n);
        let off = |(lo, hi): (f64, f64)| lo.abs().max(hi.abs());
        let along = far(self.along)?;
        let (h1, h2) = (off(far(self.across[0])?), off(far(self.across[1])?));
        Some((along, (h1 * h1 + h2 * h2).sqrt()))
    }
}

mod doubled;

#[cfg(test)]
mod next_tests;

#[cfg(test)]
mod unbounded_tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::cert::{Cert, Claim, Method, Reads};
    use scx_num::units::Length;

    use super::{measured, stated_record};
    use crate::error::{BooleanError, BooleanUnsupported};

    fn cert(mm: f64) -> Cert {
        Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(mm),
            method: Method::Interval,
            reads: Reads::NONE,
        }
    }

    /// PF1570: a stated bound that is no accuracy refuses typed, never records exact; a
    /// measured distance that is none gives no record for the caller to refuse on.
    #[test]
    fn a_non_finite_bound_is_no_record() {
        for mm in [f64::NAN, f64::INFINITY] {
            assert_eq!(
                stated_record(cert(mm)).err(),
                Some(BooleanError::Unsupported(BooleanUnsupported::Unbounded))
            );
            assert!(measured(mm).is_none());
        }
        assert_eq!(stated_record(cert(0.5)).unwrap().acc.length().mm(), 0.5);
        assert_eq!(measured(0.5).unwrap().acc.length().mm(), 0.5);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used)]
mod met_tests {
    use std::sync::Arc;

    use scx_brep::{Brep, Document, EdgeId};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::frame::Frame;
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use super::met;
    use crate::geom::{Operands, Side};

    /// The unit block's top edge whose ends both have `y`.
    fn top_edge(body: &Brep, top: scx_brep::FaceId, y: f64) -> EdgeId {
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

    /// Research 98 (PF2329 S3, `met`): an edge meets the other's face within the face's own
    /// accuracy, and within a rim record of that face only near the recorded entity. Two unit
    /// blocks; B's top edge on y = 1 records 1e-3. A's top edge on y = 0 meets B's top within
    /// the resolution's reach (the whole rim's record made it 1e-3), A's on y = 1 within
    /// B's edge's record.
    #[test]
    fn an_edge_meets_a_face_by_the_rim_records_near_it() {
        let doc = Document::default();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let a = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
        let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
        let far = top_edge(&made.body, made.faces.top, 1.0);
        let mut d = made.body.edit();
        d.edge_mut(far).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(1e-3)).unwrap(),
            basis: Basis::Measured,
        }));
        let b: Brep = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let ops = Operands { a: &a.body, b: &b };
        let draft = a.body.edit();
        let none = ops.coincidence(None, None);
        let near = met(
            ops,
            &draft,
            top_edge(&a.body, a.faces.top, 0.0),
            Side::B.operand(),
            made.faces.top,
        );
        assert!(near <= none && near < 1e-3, "{near} against {none}");
        let at = met(
            ops,
            &draft,
            top_edge(&a.body, a.faces.top, 1.0),
            Side::B.operand(),
            made.faces.top,
        );
        assert!(at >= 1e-3, "{at}");
    }
}
