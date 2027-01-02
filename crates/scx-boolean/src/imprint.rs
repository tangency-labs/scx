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

use scx_algo::box_tree::{BoxTree, Overlaps};
use scx_bodyq::face_surface;
use scx_brep::op::{Removal, Removed, Warning, WarningKind, carry_debts, owing};
use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, ExactLoop, FaceId, FaceRecord,
    FitCause, FittedUse, Given, LoopRecord, Origin, PcurveWriteError, RegionId, ShellId,
    ShellRecord, UseGeom, UvSide, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, CurveError, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Proofs, Reads, Recorded};
use scx_num::certified::gamma;
use scx_num::domain::Clamp;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath::{acos, atan2, cos};
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, round_up};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_ssi::analytic::Contact;
use scx_ssi::general::CurveBound;
use scx_surface::{
    Aim, Bracket, GapError, Plane, Short, Surface, curve_surface_gap, curve_surface_gap_then,
};

use self::creased::{Creases, Seen, Stand};
use self::fitted_off::{Allowed, Stands};
use crate::ball_ring::{SeamAtPlane, dip_clears, seam_at_plane, seam_surface};
use crate::boolean::Interference;
use crate::contact::On;
use crate::covered::Outline;
use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::faceface::{FaceFace, Section};
use crate::geom::{Operands, Side, accuracy_near_paid, recorded};
use crate::node_runs::{self, Ended};
use crate::own_crossing::OwnCrossings;
use crate::standing;
use pole_pass::Poles;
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
    /// The edges whose record [`reaching`] raised.
    pub(crate) ends_raised: EndsRaised,
    /// `a.edit()`, cut, with `b`'s faces copied in.
    pub(crate) draft: Draft,
    /// Each operand face's pieces in the draft, by side and face, ascending.
    pub(crate) pieces: BTreeMap<(Side, FaceId), Vec<FaceId>>,
    /// The faces of `b` that were cut, inside or along an edge.
    pub(crate) cut_b: BTreeSet<FaceId>,
    /// The new edges where the operands cross: the sections and the lying pieces inside a
    /// face, ascending. BO4's classification starts from them.
    pub(crate) cuts: Vec<EdgeId>,
    /// Each stage-4 section's edge, in the sections' order: it runs along the section's
    /// curve over its span, so a use of it in its own sense runs along the curve.
    pub(crate) sections: Vec<EdgeId>,
    /// Each stage-3 merged point's draft vertex, in the points' order.
    pub(crate) points: Vec<VertexId>,
    /// What of the operands each merged point was found on, whether or not its vertex is left.
    pub(crate) merged: BTreeSet<(Side, Entity)>,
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
    /// For each face pair of [`FaceFace::decided`] (the march's sampled arm took its general
    /// intersection, PF3302), the draft edges to record [`Basis::Decided`] owing
    /// [`Owed::MarchCert`] on, the nearest first as [`Imprint::pairs`]': the mark is kept even
    /// where the pair built no section (the faces read as not crossing). Then the folds of
    /// the decision site `WallsOrder` ([`Build::paired`], PF3976), on their kept edges. Then,
    /// for each edge of [`FaceFace::coincided`] (PF4447), its pieces.
    pub(crate) decided: Vec<(Basis, Vec<EdgeId>)>,
    /// The edges of each merged face the build wrote only after its first splice walk was
    /// refused (`build::splice`'s chain: seams kept, the run-on, slits), to record owing
    /// [`Owed::ScxRetry`] (PF1251), one edge per face as a pair's.
    pub(crate) spliced_late: Vec<Vec<EdgeId>>,
    /// Each stage-2 span bridged across a gap ([`Span::bridged`](crate::contact::Span::bridged),
    /// PF3002): the draft pieces of its edge over the span, the gap, and the edge's point
    /// there. The result records the gap as a sampled accuracy owing `BridgeGap`, with a
    /// warning (12-10 sub-resolution ruling (d), [`crate::build`]).
    pub(crate) bridged: Vec<(Vec<EdgeId>, f64, Point3)>,
    /// Each vertex [`Build::reach`] widened to a made edge's curve end standing off it, with
    /// its widened record: the merged point stands for the region the curve ends in, a
    /// sliver under the resolution, recorded removed at its disc with a warning by the build
    /// (`PF3406`; the 12-13 `PF3545` ruling: a vertex held wider than the zone records at
    /// least its disc).
    pub(crate) reached: Vec<(VertexId, f64)>,
    /// Each corner sliver [`Build::fold_spurs`] took out of a face's loop (`PF4177`): the
    /// ends of the draft edge its two sides were folded onto, the sliver's area bound and its
    /// width. The build records it removed with a warning ([`Imprint::record_reached`]).
    pub(crate) spurs: Vec<([VertexId; 2], f64, f64)>,
    /// The caller's proofs (`cx.settings.proofs`), for the pcurve writer (PF2481): under
    /// [`Proofs::Defer`] a fit or given trim seen well within its aim is not proved.
    pub(crate) proofs: Proofs,
    /// The face pairs stage 4 answered by their opened mouth ([`FaceFace::opened`]): a piece
    /// of one between the mouth's edges lies within the zone of the other (PF2786).
    pub(crate) opened: BTreeSet<[FaceId; 2]>,
    /// Whether a cut of one of `a`'s faces was dropped as dangling ([`Dangling::Dropped`]).
    pub(crate) dangled: bool,
}

/// The faces of `pieces` whose uv box holds one of `uvs`, in their order; every one where some
/// of `uvs` is in no box, as nothing then says which piece that place is on.
pub(crate) fn boxes_holding(pieces: &[(FaceId, Option<Extent2d>)], uvs: &[Point2]) -> Vec<FaceId> {
    let holds = |b: &Option<Extent2d>, uv: Point2| b.is_some_and(|b| b.contains_point(uv, 0.0));
    let all = uvs
        .iter()
        .any(|&uv| !pieces.iter().any(|(_, b)| holds(b, uv)));
    pieces
        .iter()
        .filter(|(_, b)| all || uvs.iter().any(|&uv| holds(b, uv)))
        .map(|&(f, _)| f)
        .collect()
}

impl Imprint {
    /// The pieces of `side`'s operand face `of` that hold its places `uvs` ([`boxes_holding`]).
    pub(crate) fn holding(&self, side: Side, of: FaceId, uvs: &[Point2]) -> Vec<FaceId> {
        let pieces: Vec<(FaceId, Option<Extent2d>)> = self
            .pieces
            .get(&(side, of))
            .into_iter()
            .flatten()
            .map(|&p| (p, self.draft.face(p).and_then(scx_brep::Face::uv_box)))
            .collect();
        boxes_holding(&pieces, uvs)
    }

    /// Records each of [`Imprint::sampled`] the draft still holds as
    /// [`Basis::Sampled`] owing [`Owed::NurbsEdgeFoot`], its accuracy kept (none is zero,
    /// the same reach): the result was built from a point placed on it unproven, as the pin
    /// builds it (80 `BO23k` as built). Run last, just before the draft is finished, so no
    /// test of the operation reads the records. Then each of [`Imprint::pairs`], on one edge.
    /// None goes on an edge of `apart`, those of the solids that take no part (row `PF9998`), which
    /// keep their records: it is recorded as a pair's that has no edge. The body then keeps the kind
    /// of each as well: moved, two can meet on one edge, which keeps one, or on a solid removed later.
    pub(crate) fn record_sampled(&mut self, apart: &BTreeSet<EdgeId>) {
        let mut moved: Vec<Owed> = Vec::new();
        for &(id, ranged) in &self.sampled {
            let sampled = if ranged {
                Basis::Sampled {
                    owed: Owed::CoincidentRange,
                }
            } else {
                Basis::Sampled {
                    owed: Owed::NurbsEdgeFoot,
                }
            };
            if apart.contains(&id) {
                moved.extend(sampled.owed());
                continue;
            }
            let Some(e) = self.draft.edge_mut(id) else {
                continue;
            };
            e.accuracy = Some(owing(sampled, e.accuracy.as_deref()));
        }
        for &id in &self.runs {
            if apart.contains(&id) {
                moved.push(Owed::RunAlongSampled);
            } else if let Some(e) = self.draft.edge_mut(id) {
                let sampled = Basis::Sampled {
                    owed: Owed::RunAlongSampled,
                };
                e.accuracy = Some(owing(sampled, e.accuracy.as_deref()));
            }
        }
        for (owed, edges) in &self.pairs {
            record_pair(&mut self.draft, *owed, edges, apart);
        }
        for (basis, edges) in &self.decided {
            record_decided(&mut self.draft, *basis, edges, apart);
        }
        for edges in &self.spliced_late {
            record_pair(&mut self.draft, Owed::ScxRetry, edges, apart);
        }
        // An edge keeps one owed proof: one already owing (an unproved run along, a sampled
        // foot) owes more than the retry that proved it.
        for &id in &self.retried {
            if apart.contains(&id) {
                moved.push(Owed::PinRetry);
            } else if let Some(e) = self.draft.edge_mut(id)
                && e.accuracy.as_ref().is_none_or(|r| r.basis.owed().is_none())
            {
                let retry = Basis::Sampled {
                    owed: Owed::PinRetry,
                };
                e.accuracy = Some(owing(retry, e.accuracy.as_deref()));
            }
        }
        for owed in moved {
            record_pair(&mut self.draft, owed, &[], apart);
        }
        if apart.is_empty() {
            return;
        }
        let owing = |owed| Basis::Sampled { owed };
        for &(_, ranged) in &self.sampled {
            self.draft.note(owing(if ranged {
                Owed::CoincidentRange
            } else {
                Owed::NurbsEdgeFoot
            }));
        }
        let kinds = (self.runs.iter().map(|_| Owed::RunAlongSampled))
            .chain(self.pairs.iter().map(|&(owed, _)| owed))
            .chain(self.spliced_late.iter().map(|_| Owed::ScxRetry))
            .chain(self.retried.iter().map(|_| Owed::PinRetry));
        for owed in kinds {
            self.draft.note(owing(owed));
        }
        for &(basis, _) in &self.decided {
            self.draft.note(basis);
        }
    }

    /// `PF3406`: each vertex stage 5 widened to a made edge's curve end standing off it
    /// ([`Imprint::reached`]) stands for the region the curve ends in, under the resolution
    /// (an oblique cut held within the capture distance, the pin's crossing region): the sliver
    /// it removes is recorded at the vertex's disc, as a tangent point's dip lens is, and named
    /// on the faces round the vertex with a [`WarningKind::FeatureRemoved`] warning, never
    /// silent. A vertex the draft no longer holds removes nothing. Every caller of
    /// [`imprint`] runs it on the draft it keeps, just before the draft is finished: the
    /// Boolean on its selected faces, and [`crate::imprint_op::finish_target`] (the imprint,
    /// split and curve-imprint operations) on the target's, so every path through
    /// [`Build::reach`] warns and records (12-13 `PF3406` review).
    ///
    /// Its work is a scan of the draft's faces' uses per widened vertex (none on most runs).
    pub(crate) fn record_reached(&mut self, doc: Document, warnings: &mut Vec<Warning>) {
        let zone = doc.resolution().zone().mm();
        for &(v, gap) in &self.reached {
            if self.draft.vertex(v).is_none() {
                continue;
            }
            let named: Vec<FaceId> = self
                .draft
                .faces()
                .filter(|f| {
                    f.uses().any(|u| {
                        self.draft
                            .edge(u.record().edge)
                            .is_some_and(|e| e.geometry().ends.contains(&v))
                    })
                })
                .map(scx_brep::Face::id)
                .collect();
            warnings.extend(named.into_iter().map(|p| Warning {
                entity: Entity::Face(p),
                kind: WarningKind::FeatureRemoved {
                    how: Removal::Collapsed,
                },
            }));
            self.draft.note_removed(ball_removed(gap, zone));
        }
        // PF4177: each corner sliver folded out of a face's loop, named on the faces with an
        // edge at the sliver's corner or at its other end (the edge its sides were folded
        // onto may be gone with the faces the operation dropped), else on the vertex.
        for &(ends, area, width) in &self.spurs {
            let at = |e: EdgeId| {
                self.draft
                    .edge(e)
                    .is_some_and(|e| e.geometry().ends.iter().any(|v| ends.contains(v)))
            };
            let named: Vec<Entity> = self
                .draft
                .faces()
                .filter(|f| f.uses().any(|u| at(u.record().edge)))
                .map(|f| Entity::Face(f.id()))
                .collect();
            let named = if named.is_empty() {
                vec![Entity::Vertex(ends[0])]
            } else {
                named
            };
            warnings.extend(named.into_iter().map(|entity| Warning {
                entity,
                kind: WarningKind::FeatureRemoved {
                    how: Removal::Collapsed,
                },
            }));
            self.draft.note_removed(Removed {
                how: Removal::Collapsed,
                area,
                bound: area * width,
                owed: None,
            });
        }
    }
}

/// Records a sampled face pair's `owed` on the first of `edges` the draft still holds, or
/// of the whole draft where it holds none. An edge keeps one owed proof, so one that owes
/// another is passed over while there is an edge that owes none; a pair one of `edges`
/// already records is left as it is. An edge of `apart` ([`Imprint::record_sampled`]) is passed
/// over always: a draft of no other edge has it at body level, by the caller.
fn record_pair(draft: &mut Draft, owed: Owed, edges: &[EdgeId], apart: &BTreeSet<EdgeId>) {
    let of = |id: EdgeId| {
        if apart.contains(&id) {
            return None;
        }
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

/// Records a decision's `basis` (the march's sampled arm, `Basis::Decided` owing
/// `Owed::MarchCert`, PF3302) for a face pair among `edges` (the pair's, nearest first), unless
/// one of them records that decision already (a section traced from the pair). As
/// [`record_pair`] and `Brep::owe` place a note: on the first of `edges` that owes nothing, else
/// the draft's first edge that owes nothing, so a debt already recorded keeps its name and the
/// decision sits beside it (PF3627 D); only where every edge owes one does the decision join
/// over the first of `edges` (or of the draft), as a decision is never dropped. Among the
/// edges that owe nothing, one whose record is not an importer's statement goes first
/// ([`scx_brep::Brep::owe`] alike, row PF5119): joined over a `Stated` record the mark would
/// erase it, and the check would read the import's own record as a raise of the
/// construction's (`LooseEdge`). An edge of `apart` is passed over as [`record_pair`] does.
fn record_decided(draft: &mut Draft, basis: Basis, edges: &[EdgeId], apart: &BTreeSet<EdgeId>) {
    let of = |id: EdgeId| {
        if apart.contains(&id) {
            return None;
        }
        let e = draft.edge(id)?;
        let r = e.accuracy().map(|r| r.basis);
        let stated = matches!(r, Some(Basis::Stated));
        Some((
            id,
            r.and_then(|b| b.owes()),
            r.and_then(|b| b.decided()),
            stated,
        ))
    };
    let near: Vec<_> = edges.iter().copied().filter_map(of).collect();
    if near
        .iter()
        .any(|&(_, _, d, _)| d.is_some() && d == basis.decided())
    {
        return;
    }
    let all = || draft.edges().filter_map(|e| of(e.id()));
    let free = |o: &(EdgeId, Option<Owed>, Option<Owed>, bool)| o.1.is_none();
    let made = |o: &(EdgeId, Option<Owed>, Option<Owed>, bool)| o.1.is_none() && !o.3;
    let Some((id, ..)) = near
        .iter()
        .copied()
        .find(made)
        .or_else(|| all().find(made))
        .or_else(|| near.iter().copied().find(free))
        .or_else(|| all().find(free))
        .or_else(|| near.first().copied())
        .or_else(|| all().next())
    else {
        return;
    };
    if let Some(e) = draft.edge_mut(id) {
        e.accuracy = Some(owing(basis, e.accuracy.as_deref()));
    }
}

/// `b`'s pieces that run along `a`'s, by `b`'s edge and piece index: `a`'s draft edge,
/// and whether it runs against `b`'s.
type Shared = BTreeMap<(EdgeId, usize), (EdgeId, bool)>;

/// A bound on how far any place of either piece stands from the other piece, within `reach`, by a proof each
/// way ([`near_one_way`]). One way alone says nothing of the rest of the longer piece: a short edge that
/// closes a rim is near the whole rim. `None` where either is not proved.
fn all_near(
    one: (&Curve, Extent1d),
    other: (&Curve, Extent1d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    let Some(there) = near_one_way(one, other, reach, budget, stop)? else {
        return Ok(None);
    };
    let back = near_one_way(other, one, reach, budget, stop)?;
    Ok(back.map(|back| there.max(back)))
}

/// A bound on how far any place of the piece `other` stands from the piece `keep`, within `reach`: with a
/// NURBS curve in the pair by the certified nearness proof, else in closed form ([`near`]). A closed form
/// reads a NURBS piece by its hull off the chord, too wide for a piece a small part of its span long.
/// It says nothing of how far `keep` goes from `other`. `None` where it is not proved.
fn near_one_way(
    keep: (&Curve, Extent1d),
    other: (&Curve, Extent1d),
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, CurveError> {
    let ((kc, kt), (oc, ot)) = (keep, other);
    if matches!(kc, Curve::Nurbs(_)) || matches!(oc, Curve::Nurbs(_)) {
        let proved = oc.proved_near(&ot, kc, &kt, reach, &[], budget, stop)?;
        return Ok(proved.then_some(reach));
    }
    near(kc, kt, oc, ot, reach, &[], reach, budget, stop)
}

/// A piece of `a` between the places of another that a piece of `b` runs along ([`Build::twin_pieces`]).
struct Twin {
    /// The piece: its edge and index.
    of: (EdgeId, usize),
    /// The draft edges of the others between its two places, and where each starts.
    others: Vec<(EdgeId, VertexId)>,
    /// Where the piece starts.
    from: VertexId,
}

/// A traced cycle: its loop as written alone, whether it runs counter-clockwise in uv
/// (proved), and it alone as a face (for its point test). A hole that nothing reached
/// ([`kept_holes`]) is its record as the operand has it.
type Ring = (ExactLoop, bool, FaceRecord);

/// A face's boundary in the draft, as [`Build::trace`] takes it.
struct Boundary {
    /// The uses to trace, in the loops' order, each with its loop's index in the face.
    uses: Vec<(EdgeId, Sense)>,
    of: Vec<usize>,
    /// The loops kept as they are, by index, ascending.
    kept: Vec<(usize, ExactLoop)>,
}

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

/// What stage 5 does with a cut of a face of `a` that dangles: one end (or both) inside the
/// face, reached by no other edge there, so that it bounds nothing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Dangling {
    /// Dropped: the face is traced without it (a boolean, whose result faces a dangling
    /// section bounds no part of).
    Dropped,
    /// Kept as a slit (PF5179): the face's loop runs out along it and back, each edge used
    /// both ways, and the face is not split by it. The pin's imprint places every edge the
    /// tool meets the body along, a section that ends inside a face too (SMLib's
    /// `BooleanOperation::Imprint` under the pin's `boolean::imprint_edges`, solidcore#3563),
    /// so a sheet that ends inside an extension is seen where it meets it
    /// (`stop::faces_met_first`).
    Slits,
    /// Dropped as [`Self::Dropped`] is, but where neither operand has a free edge, a crossing of
    /// two faces dropped from both refuses the operation ([`BooleanUnsupported::OpenSection`],
    /// PF8419). Such a crossing ends inside a face only where the other body goes on from one face
    /// to the next, and is met along that one too: an end nothing reaches is a join this crate
    /// missed, and with the crossing on neither face both are read as wholly in or out. A sheet's
    /// own end (its free edge) leaves a true one open. One dropped from a single face still bounds
    /// a piece of the other, which the result's shells must close on: its rest may lie along a
    /// face within the resolution of the one it left (a tip thinner than that, PF7049).
    Refused,
}

/// How many sections [`far_faces`] pays for at once.
const FAR_BLOCK: usize = 64;

/// The faces of `a`, then of `b`, with a section that stands more than `half` (half the
/// coincidence) off one of its two walls and stands for their crossing: a side of one of them
/// ([`FaceFace::far_sides`]), or the circle of two walls of revolution on nearly one axis, which
/// states how far it stands off them (its `near_faces`, row PF10961). No other near section
/// is read: a touch's line and a crossing's other curves keep the caller's proofs.
///
/// The stop is asked at each, and every full block of [`FAR_BLOCK`] is paid for before it is read.
// perf: what is left over, fewer than one block, is read unpaid: a look at each.
fn far_faces(
    ff: &FaceFace,
    half: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[BTreeSet<FaceId>; 2], BooleanError> {
    let circle = |s: &Section| {
        s.contact == Contact::Transversal
            && s.near_faces
            && s.near > half
            && matches!(s.curve, Curve::Circle(_))
    };
    let mut far = [BTreeSet::new(), BTreeSet::new()];
    let mut left = ff.far_sides.len() + ff.sections.len();
    // a side's faces, or a section whose predicate is asked once it is paid for
    let sides = ff.far_sides.iter().map(|&faces| Ok(faces));
    let sections = ff.sections.iter().map(Err);
    for (i, entry) in sides.chain(sections).enumerate() {
        stop.check()?;
        if i % FAR_BLOCK == 0 && left >= FAR_BLOCK {
            budget.charge(FAR_BLOCK as u64)?;
            left -= FAR_BLOCK;
        }
        let faces = match entry {
            Ok(faces) => Some(faces),
            Err(section) => circle(section).then_some(section.faces),
        };
        if let Some([a, b]) = faces {
            let [of_a, of_b] = &mut far;
            of_a.insert(a);
            of_b.insert(b);
        }
    }
    Ok(far)
}

/// Stage 5 over `ops`, from stages 1 to 4; the dangling cuts of `a`'s faces as `dangling`
/// says (`b`'s are always dropped: no result keeps `b`'s faces as traced here with a slit).
#[expect(
    clippy::too_many_arguments,
    reason = "the stages' outputs and the caller's context"
)]
pub(crate) fn imprint(
    ops: Operands<'_>,
    found: &Interference,
    ff: &FaceFace,
    doc: Document,
    proofs: Proofs,
    dangling: Dangling,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Imprint, BooleanError> {
    let mut b = Build::new(ops, doc, proofs);
    b.dangling = dangling;
    b.opened.clone_from(&ff.opened);
    b.crossed.clone_from(&ff.crossed);
    b.helped.clone_from(&ff.helped);
    b.far_faces = far_faces(ff, doc.resolution().approx(), budget, stop)?;
    b.walls = Some(&ff.crossings);
    b.at.reserve(found.points.len());
    b.vertices(found, budget, stop)?;
    b.split(found)?;
    b.sections(ff, budget, stop)?;
    b.lying(ff)?;
    // Each new edge's curve end standing off its vertex past the two reaches is held by the
    // vertex, widened (PF3406; the edge keeps its record), before a section is matched
    // against a lying piece by the two edges' coincidence and the shared vertices' records
    // (PF3671, `doubled`'s end balls).
    b.reach()?;
    b.doubled(ff, budget, stop)?;
    b.paired(ff, found.pinch, budget, stop)?;
    b.alike()?;
    b.restate(budget, stop)?;
    let shells = b.shells()?;
    for side in Side::BOTH {
        for face in ops.of(side).faces() {
            stop.check()?;
            b.face(side, face.id(), &shells, budget, stop)?;
        }
    }
    b.none_lost()?;
    b.past_rims(ff, stop)?;
    b.note_node_runs(ff, budget, stop)?;
    let mut pairs: Vec<(Owed, Vec<EdgeId>)> = ff
        .sampled
        .iter()
        .map(|&(faces, owed)| (owed, b.near_pair(ff, faces)))
        .collect();
    pairs.extend(ff.undecided.iter().map(|k| {
        let pieces = b.edges.get(k).into_iter().flatten().map(|p| p.edge);
        (Owed::ScxRetry, pieces.collect())
    }));
    let mut decided: Vec<(Basis, Vec<EdgeId>)> = ff
        .decided
        .iter()
        .map(|&(faces, basis)| (basis, b.near_pair(ff, faces)))
        .collect();
    decided.append(&mut b.decided);
    // The edges a piece was read along at the pin's samples (PF4447): the decision is
    // recorded on one of each edge's pieces, as a pair's.
    decided.extend(ff.coincided.iter().map(|(k, &basis)| {
        let pieces = b.edges.get(k).into_iter().flatten().map(|p| p.edge);
        (basis, pieces.collect())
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
        ends_raised: b.ends_raised,
        bridged,
        reached: core::mem::take(&mut b.reached),
        spurs: core::mem::take(&mut b.spurs),
        dangled: b.dropped.iter().any(|&(_, s)| s == Side::A.operand()),
        sampled,
        runs,
        retried,
        pairs,
        decided,
        spliced_late: Vec::new(),
        proofs: b.proofs,
        opened: ff.opened.clone(),
        draft: b.draft,
        pieces: b.pieces,
        cut_b: b.cut_b,
        cuts,
        sections: b.sections,
        points: b.at,
        merged: (found.points.iter())
            .flat_map(crate::points::Point::entities)
            .collect(),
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

/// What a vertex that records `gap` stands for, removed: it lies in the ball round the vertex, which holds
/// more than its disc the resolution (`zone`) thick from a gap of 3/4 of that on (PF7598).
pub(crate) fn ball_removed(gap: f64, zone: f64) -> Removed {
    let area = core::f64::consts::PI * gap * gap;
    Removed {
        how: Removal::Collapsed,
        area,
        bound: area * zone.max(4.0 / 3.0 * gap),
        owed: None,
    }
}

/// The record of a piece `shape` of an operand edge recorded `had`, from `ends[0]` to
/// `ends[1]` in `draft`: `had`, raised where an end at a merged point stands off the piece's
/// curve past the zone (PF3538). An edge cut at a merged point ends at that point's vertex,
/// and its pcurves run to it, so where the point stands off the curve (a closed crevice's
/// mouth line ending on a face's boundary edge, the zone off it by construction) the edge
/// lies no nearer its faces than that: it records the distance plus the meeting points'
/// rounding (as [`Build::vertices`] reads it), `Measured`, as the vertex does. Within the
/// zone the piece keeps `had` (a cut at an ordinary crossing, its point on the curve to
/// rounding).
///
/// Only an end at a merged point is read (`merged`: each merged point's vertex and the
/// merge's own reach, its gap or a crossing it holds, `points::Point::crossed`, PF4150), and
/// only within the zone past the smaller of that reach and the vertex's own record: a merged
/// point stands for members within its gap, each on its curve to the zone, and its vertex
/// records what it holds (PF3575). An end at any other vertex (an operand's own, uncut) is no
/// merge's: the piece keeps its own fit bound there, whatever that vertex records (PF3564).
/// An end past the reach is no merge's either: the curve does not run to its vertex (a
/// traced fragment past a seam's crossing, PF3575), and a record there would hide the defect
/// from the build and the check, so that end keeps `had`. So the raise is at most the zone
/// plus the merge's reach plus rounding: a vertex recording more than its merge (an
/// operand's vertex record) widens no edge through it past the merge, and the build reads
/// any end beyond that as it is.
///
/// Its work is one map lookup per end of a piece, and a curve point at each end at a merged
/// point.
fn reaching(
    draft: &Draft,
    merged: &BTreeMap<VertexId, f64>,
    had: Option<&Arc<Recorded>>,
    shape: &EdgeShape,
    ends: [VertexId; 2],
    zone: f64,
) -> Option<Arc<Recorded>> {
    let EdgeShape::Curve { curve, interval } = shape else {
        return had.cloned();
    };
    let mut need = 0.0_f64;
    for (v, t) in ends.into_iter().zip([interval.min(), interval.max()]) {
        // Only at a merged point; a NaN reach reads no end.
        let Some(&held) = merged.get(&v).filter(|g| !g.is_nan()) else {
            continue;
        };
        let Some(vertex) = draft.vertex(v) else {
            continue;
        };
        let p = vertex.point();
        let off = p.distance(curve.point(t));
        let own = vertex.accuracy().map_or(0.0, |r| r.acc.length().mm());
        if off.is_nan() || off > zone + own.min(held) {
            continue;
        }
        let size = p.x.abs().max(p.y.abs()).max(p.z.abs());
        need = need.max(off + gamma(64) * size);
    }
    let kept = had.map_or(0.0, |r| r.acc.length().mm());
    if !(need > zone && need > kept) {
        return had.cloned();
    }
    let basis = had.map_or(Basis::Measured, |r| Basis::Measured.join(r.basis));
    Accuracy::new(Length::from_mm(need))
        .map(|acc| Arc::new(Recorded { acc, basis }))
        .or_else(|| had.cloned())
}

/// Each edge whose record [`reaching`] raised to its merged end vertex, with the record it had
/// and the raised one: a build that gives the end a vertex of its own puts the first back.
pub(crate) type EndsRaised = BTreeMap<EdgeId, (Option<Arc<Recorded>>, Arc<Recorded>)>;

/// Notes in `raised` that `e`'s record `had` became `now`, where [`reaching`] changed it.
fn note_raise(
    raised: &mut EndsRaised,
    e: EdgeId,
    had: Option<&Arc<Recorded>>,
    now: Option<Arc<Recorded>>,
) {
    if let Some(now) = now
        && had.is_none_or(|h| !Arc::ptr_eq(h, &now))
    {
        raised.insert(e, (had.cloned(), now));
    }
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
/// ([`scx_ssi::analytic::IntersectionCurve::near`]), by interval arithmetic: with `faces`, only
/// that the curve is so near each of them.
const fn near_cert(near: Length, faces: bool) -> Cert {
    Cert {
        claim: if faces {
            Claim::CurveOnSurfaces
        } else {
            Claim::CurveToIntersection
        },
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
    /// The edges whose record [`reaching`] raised ([`Imprint::ends_raised`]).
    ends_raised: EndsRaised,
    /// Each merged point's draft vertex, with the merge's own reach there: the farthest any
    /// member, or a crossing the point holds, stands from it ([`reaching`]).
    merged: BTreeMap<VertexId, f64>,
    /// The edges recorded farther off a face than was allowed before PF10078: beside a merged end
    /// ([`Allowed::ends`]), or as a fit left them ([`Stands::Off`]).
    off_raised: BTreeSet<EdgeId>,
    /// `b`'s vertices in the draft.
    bv: BTreeMap<VertexId, VertexId>,
    /// Each operand edge's pieces, along it.
    edges: BTreeMap<(Side, EdgeId), Vec<Piece>>,
    /// The cuts of each operand face: draft edges inside it.
    cut: BTreeMap<(Side, FaceId), Vec<EdgeId>>,
    /// The faces of `b` that were cut ([`Imprint::cut_b`]).
    cut_b: BTreeSet<FaceId>,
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
    /// The vertices [`Self::reach`] widened, with their records ([`Imprint::reached`]).
    reached: Vec<(VertexId, f64)>,
    /// The faces two edges that run along each other were given places in ([`FaceFace::helped`]).
    helped: BTreeSet<(Side, FaceId)>,
    /// The corner slivers [`Self::fold_spurs`] took out ([`Imprint::spurs`]).
    spurs: Vec<([VertexId; 2], f64, f64)>,
    pieces: BTreeMap<(Side, FaceId), Vec<FaceId>>,
    /// The pcurves the general intersector traced for each operand face's sections, in
    /// both senses (`BO23c`): the pcurve writer takes them in place of a fit.
    given: BTreeMap<(Side, FaceId), Vec<Given>>,
    /// The caller's proofs (`cx.settings.proofs`), for the pcurve writer (PF2481).
    proofs: Proofs,
    /// What [`Build::trace`] does with a cut of `a`'s face that dangles ([`Dangling`]).
    dangling: Dangling,
    /// The two faces of each section that crosses them ([`Contact::Transversal`]), `a`'s first,
    /// kept under [`Dangling::Refused`] alone.
    crossings: BTreeMap<EdgeId, [FaceId; 2]>,
    /// The cuts [`Build::trace`] dropped as dangling, by the operand whose face it was.
    dropped: BTreeSet<(EdgeId, scx_brep::Operand)>,
    /// The face pairs stage 4 answered by their opened mouth ([`FaceFace::opened`]), `a`'s
    /// face first: [`Build::crevice_walls`] reads them.
    opened: BTreeSet<[FaceId; 2]>,
    /// The pairs of leaning cylinders kept as their crossing ([`FaceFace::crossed`]), `a`'s
    /// face first: [`Build::crevice_walls`] reads them as it reads [`Self::opened`].
    crossed: BTreeSet<[FaceId; 2]>,
    /// `a`'s faces, then `b`'s, with a section that stands past half the coincidence off a wall
    /// ([`far_faces`]): [`Build::fit_proofs`] asks for them.
    far_faces: [BTreeSet<FaceId>; 2],
    /// The walls decided to cross in two lines: [`Build::lens_apart`] reads the curves they close on.
    walls: Option<&'a OwnCrossings>,
    /// The folds of the decision site `WallsOrder`'s sampled arm ([`Build::paired`]): its
    /// basis and the kept edges, for [`Imprint::decided`].
    decided: Vec<(Basis, Vec<EdgeId>)>,
}

impl<'a> Build<'a> {
    /// An imprint of `ops` not yet started: `a`'s draft with nothing found.
    fn new(ops: Operands<'a>, doc: Document, proofs: Proofs) -> Self {
        Self {
            ops,
            doc,
            draft: ops.a.edit(),
            at: Vec::new(),
            ends_raised: EndsRaised::new(),
            merged: BTreeMap::new(),
            off_raised: BTreeSet::new(),
            bv: BTreeMap::new(),
            edges: BTreeMap::new(),
            cut: BTreeMap::new(),
            cut_b: BTreeSet::new(),
            cuts: Vec::new(),
            sections: Vec::new(),
            lying: Vec::new(),
            folded: Vec::new(),
            helped: BTreeSet::new(),
            made: Vec::new(),
            reached: Vec::new(),
            spurs: Vec::new(),
            pieces: BTreeMap::new(),
            given: BTreeMap::new(),
            proofs,
            dangling: Dangling::Dropped,
            crossings: BTreeMap::new(),
            dropped: BTreeSet::new(),
            opened: BTreeSet::new(),
            crossed: BTreeSet::new(),
            far_faces: [BTreeSet::new(), BTreeSet::new()],
            walls: None,
            decided: Vec::new(),
        }
    }
}

/// The uv of the surface's nearest point to `p`, the next sample of a section, `last` the uv
/// of the sample before, which it replaces ([`Surface::invert_along`]).
fn next_foot(
    on: &Surface,
    p: Point3,
    last: &mut Option<Point2>,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Point2> {
    *last = on.invert_along(p, *last, budget, stop).ok();
    *last
}

/// The sampled shift of a section (`Build::net_shift`): `curve` over `over`, its `pcurves` on
/// the faces' surfaces `surf`, the walls touching where they are within `reach`.
// perf: per net section without a proved bound, two pcurve points and two normals per
// sample (seven per knot span); an inversion per sample for a side with no pcurve. The
// strip's half-width (four interval Hessians, two balls) only at a sample whose angle form
// passes the largest shift so far (row PF3006).
fn sampled_shift(
    surf: [&Surface; 2],
    curve: &Curve,
    over: Extent1d,
    pcurves: &[Option<Curve2>; 2],
    g: [f64; 2],
    walls: Option<[&Surface; 2]>,
    reach: f64,
) -> Option<f64> {
    // A side with no pcurve (one that jumps across a seam) reads the curve's foot on its
    // surface, on a budget of its own (the stage holds none here).
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    // perf: a proof about the last sample's foot, a search only where it fails (PF7134).
    let mut last: [Option<Point2>; 2] = [None; 2];
    let mut uv = |k: usize, t: f64| -> Option<Point2> {
        match pcurves.get(k)? {
            Some(pc) => Some(pc.point(t)),
            None => next_foot(
                surf.get(k)?,
                curve.point(t),
                last.get_mut(k)?,
                &mut budget,
                &stop,
            ),
        }
    };
    let Curve::Nurbs(n) = curve else {
        return None;
    };
    let (lo, hi) = (over.min(), over.max());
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
            let [Some(pa), Some(pb)] = [0, 1].map(|k| uv(k, t)) else {
                continue;
            };
            // perf: two certified point boxes per sample (PF3455).
            if walls_within(surf, [pa, pb], reach) {
                let q = ga.max(gb);
                worst = Some(worst.map_or(q, |x| x.max(q)));
                continue;
            }
            let [Some(na), Some(nb)] =
                [(0, pa), (1, pb)].map(|(k, at)| surf.get(k)?.normal(at, [Approach::Below; 2]))
            else {
                continue;
            };
            let (na, nb) = (na.as_vec(), nb.as_vec());
            let sin = na.cross(nb).length();
            let cos = na.dot(nb).abs();
            let angle = (ga * ga + gb * gb + 2.0 * cos * ga * gb).sqrt() / sin;
            // The strip's half-width only where it could set the largest shift.
            let q = if worst.is_some_and(|w| angle <= w) {
                angle
            } else {
                let strip = walls.and_then(|w| {
                    let along = curve.tangent_dir(t, Approach::Above)?.as_vec();
                    scx_ssi::general::crossing_reach(w, [pa, pb], along, ga + gb)
                });
                match strip {
                    Some(w) if w < angle || angle.is_nan() => w,
                    _ => angle,
                }
            };
            if !q.is_finite() {
                return None;
            }
            worst = Some(worst.map_or(q, |x| x.max(q)));
        }
    }
    worst
}

/// How far the line of two planes with the stored normals `m` and `n` moves, at most, where each
/// plane moves by up to its bound: to the far corner of the two strips' parallelogram,
/// `sqrt(a^2 |n|^2 + b^2 |m|^2 + 2 a b |m.n|) / |m x n|` (docs/09 §3), `a` and `b` the bounds times
/// the normals' lengths, or the bounds where a length is under 1, so it holds of a distance and of
/// a residual against the stored normal. Rounded outward: the three dot products and
/// `|m x n|^2 = |m|^2 |n|^2 - (m.n)^2` are exact before they are read, since at a shallow
/// crossing the floating cross product loses more than any factor near 1 gives back. `None` where
/// the planes are parallel or the figure is past the doubles.
pub(crate) fn planes_shift([m, n]: [Vec3; 2], [a, b]: [f64; 2]) -> Option<f64> {
    let dot = |u: Vec3, v: Vec3| {
        [(u.x, v.x), (u.y, v.y), (u.z, v.z)]
            .into_iter()
            .fold(Expansion::default(), |sum, (p, q)| {
                sum.add(&Expansion::of(p).mul(&Expansion::of(q)))
            })
    };
    let (mm, nn, mn) = (dot(m, m), dot(n, n), dot(m, n));
    let across = mm.mul(&nn).sub(&mn.mul(&mn));
    if across.sign() <= 0 {
        return None;
    }
    let [mm, nn, mn] = [mm, nn, mn].map(|e| Ivl::from(e.enclosure().mag()));
    let reach = |g: f64, len2: Ivl| Ivl::from(g).mul_ulp(Ivl::from(len2.hi.max(1.0)).sqrt_ulp());
    let (a, b) = (reach(a, mm), reach(b, nn));
    let far = a
        .mul_ulp(a)
        .mul_ulp(nn)
        .add_ulp(b.mul_ulp(b).mul_ulp(mm))
        .add_ulp(Ivl::from(2.0).mul_ulp(a).mul_ulp(b).mul_ulp(mn))
        .sqrt_ulp()
        .div_ulp(across.enclosure().sqrt_ulp())
        .hi;
    far.is_finite().then_some(far)
}

/// The evaluations [`off_net`] may spend on one curve and net ([`Build::past_rims`]), apart from the
/// operation's own budget.
const RIM_GAP: u64 = 100_000;

/// The share of the resolution a gap proved within it is asked to be bracketed to by [`off_net`]: a
/// target, which a large part's coordinates widen and a search that runs out does not reach. On a curved net
/// the bound falls as slowly as the evaluations rise: a finer share would cost in proportion.
const RIM_SHARE: f64 = 0.5;

/// The share of that width the figure an edge already states must stand over the gap for
/// [`off_net`] to go on until the figure is proved or not.
const RIM_ROOM: f64 = 0.0625;

/// Whether the image of a use is proved to stay within each end `surface` has: its enclosure over
/// the edge's interval does.
///
/// A use's bound is of the distance to `S(p(t))`, and a net's first and last spans are evaluated on
/// past its ends: where `p` runs a hair over one, as the body check allows, the bound is to that
/// continuation and says nothing of the surface (t2 1294F).
fn on_domain(geom: &UseGeom, surface: &Surface) -> bool {
    let at = match geom {
        UseGeom::Pcurve { curve, interval } => {
            curve.enclose_held_over(interval.min(), interval.max())
        }
        UseGeom::Point(p) => Point2::new(Ivl::from(p.x), Ivl::from(p.y)),
    };
    let dom = surface.domain();
    [(dom.u, at.x), (dom.v, at.y)]
        .iter()
        .all(|(d, x)| d.holds(x.lo) && d.holds(x.hi))
}

/// How far the bound of `u` proves its edge to stay within of `surface`: infinite for one that is not
/// certified, or whose image is not proved to stay on the surface ([`on_domain`]).
fn certified_on(u: &EdgeUse, surface: &Surface) -> f64 {
    match u.bound.as_deref() {
        Some(r) if matches!(r.basis, Basis::Certified(_)) && on_domain(&u.geom, surface) => {
            r.acc.length().mm()
        }
        _ => f64::INFINITY,
    }
}

/// A proved bound of how far `curve` over `interval` stands off `net`, the whole of it and its rim
/// included, where the edge states `had` and the curve's uses there `own` (infinite for none
/// certified): `own` where it is within the width the gap search asks, else the less of `own` and the
/// search's upper end, which bounds the gap wherever the search ends. `None` where no use states a
/// bound and the search ends past `zone`: that says how far the search got, not where the curve lies.
///
/// Bracketed to that width, the gap may still be within `had`. Where the points read leave room for
/// it ([`RIM_ROOM`]) the same search goes on until that is decided, or its evaluations are spent.
///
/// No piece is let off by where it lies against the rim: that the face's part of the net is one with
/// the surface read says nothing of the net past the face's box, where a point's foot may be (t2 1283N).
fn off_net(
    (curve, interval): (&Curve, &Extent1d),
    net: &Surface,
    [had, own, zone]: [f64; 3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let size = [interval.min(), interval.max()]
        .map(|t| curve.point(t))
        .iter()
        .fold(0.0_f64, |m, p| {
            m.max(p.x.abs()).max(p.y.abs()).max(p.z.abs())
        });
    // never as fine as a net's own points are read ([`Aim::finest`]), where the search may not end
    let width = (RIM_SHARE * zone).max(1e-11 * (1.0 + size));
    // the use's own bound brackets the gap to that width already
    if own <= width {
        return Ok(Some(own));
    }
    let first = Aim::Bound {
        allowance: zone,
        width,
    };
    let room = |b: Bracket| b.upper() > had && had - b.lower() > RIM_ROOM * width;
    let then = Aim::near(had);
    let far = match curve_surface_gap_then(curve, interval, net, first, then, room, budget, stop) {
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => return Err(BooleanError::Cancelled),
        Ok((a, b)) => b.unwrap_or(a).upper(),
        Err(GapError::Undecided { reached, .. }) => reached.upper(),
        Err(_) => f64::INFINITY,
    };
    Ok(if own.is_finite() {
        Some(own.min(far))
    } else {
        Some(far).filter(|&d| d <= zone)
    })
}

/// The record of a section, `basis` before, that lies within `most` of each net: certified as it was,
/// or the figure with the debt it had; no figure and the debt where nothing bounds it.
fn net_record(basis: Basis, most: Option<f64>) -> Result<Arc<Recorded>, BooleanError> {
    let net = Basis::Sampled { owed: Owed::NetGap };
    let Some(mm) = most else {
        return Ok(owing(net, None));
    };
    if !matches!(basis, Basis::Certified(_)) {
        let acc = Accuracy::new(Length::from_mm(mm));
        return Ok(acc.map_or_else(|| owing(net, None), |acc| Arc::new(Recorded { acc, basis })));
    }
    stated_record(Cert {
        claim: Claim::CurveOnSurfaces,
        bound: Length::from_mm(mm),
        method: Method::Interval,
        reads: Reads::NONE,
    })
}

/// The unit gradients of the signed distance from `s` at the points of the box `x`, each side of
/// `s` alike, enclosed: `None` where the box may reach a point the distance has no gradient at, or
/// for a kind with no closed form of it (a cone's points all on its nappe opening along the axis;
/// a torus that meets itself nowhere, or only where its hole has just closed).
///
/// `g` is the farthest from `s` a point asked about lies: a cone is read only where its other
/// nappe is farther off than that.
fn gradients(s: &Surface, x: Point3<Ivl>, g: f64) -> Option<Vec3<Ivl>> {
    let of = |p: Point3| p.map(Ivl::from);
    // stored axes are of unit length but for their rounding
    let axis = |f: &Frame| Vec3::from(f.z()).map(Ivl::from).unit();
    // from the axis through `o` along `z`: the direction out from it, the distance, the height
    let about = |o: Point3, z: Vec3<Ivl>| {
        let d = x - of(o);
        let h = d.dot(z);
        let out = d - z * h;
        Some((out.unit()?, out.norm(), h))
    };
    match s {
        Surface::Plane(p) => axis(p.frame()),
        Surface::Cylinder(c) => Some(about(c.frame().origin(), axis(c.frame())?)?.0),
        Surface::Sphere(b) => (x - of(b.frame().origin())).unit(),
        Surface::Torus(t) => {
            let (far, near) = (t.major().mm(), t.minor().mm());
            // Off the axis the half of the tube on a point's own side is as near as the other
            // half or nearer: with `d` and `e` the point's distances from their two circles' points in
            // its plane through the axis, `d + e >= 2 far >= 2 near`. One whose hole has just
            // closed is read too, and no spindle.
            if near > far {
                return None;
            }
            let z = axis(t.frame())?;
            let (out, w, h) = about(t.frame().origin(), z)?;
            (out * (w - Ivl::from(far)) + z * h).unit()
        }
        Surface::Cone(c) => {
            // a cone's heights run along its frame's axis turned by its sense (`Cone::point`), the
            // one kind here that is not the same set of points both ways
            let z = axis(c.frame())? * Ivl::from(c.sense().sign());
            let (out, w, h) = about(c.frame().origin(), z)?;
            let k = Ivl::from(c.slope());
            // the other nappe's distance, in the plane through the axis
            let other =
                (w + Ivl::from(c.radius().mm()) + k * h) / (Ivl::from(1.0) + k.square()).sqrt();
            if other.lo <= g {
                return None;
            }
            (out - z * k).unit()
        }
        _ => None,
    }
}

/// How far a point `q` may lie from `c`, a point of `curve` over the parameters `t`, where `q - c` is
/// square to the curve and within `reach`, and going from `c` to `q` moves the signed distance from
/// each of `walls` by up to its `g`.
///
/// Along the segment each distance changes by its mean gradient there dotted with `v = q - c`, and
/// a mean of vectors of a box is in the box. So with `m` and `n` in the two boxes of
/// [`gradients`] over the curve's points widened by `reach`, and `d` in the box of its tangents,
/// `m.v = a`, `n.v = b`, `d.v = 0`, or `v = (a n x d + b d x m) / m.(n x d)`, `|a|` and `|b|`
/// within `g`. In outward intervals; `None` where they do not part the determinant from zero.
fn crossing_moved(
    walls: [&Surface; 2],
    curve: &Curve,
    t: Ivl,
    reach: f64,
    g: [f64; 2],
) -> Option<f64> {
    // the shift is a share of the larger bound, so nothing is squared at its own size
    let most = g[0].max(g[1]);
    if most == 0.0 {
        return Some(0.0);
    }
    let [a, b] = g.map(|g| Ivl::from(g) / Ivl::from(most));
    let jet = curve.enclose_derivs_over::<1>(t);
    let x = jet.point.map(|c| c + Ivl::new(-reach, reach));
    let [d] = jet.d;
    let m = gradients(walls[0], x, g[0])?;
    let n = gradients(walls[1], x, g[1])?;
    let (u, v) = (n.cross(d), d.cross(m));
    let two = Ivl::from(2.0) * a * b * Ivl::from(u.dot(v).mag());
    let far = (a.square() * u.norm_squared() + b.square() * v.norm_squared() + two).sqrt();
    let across = m.dot(u).mig();
    if across <= 0.0 {
        return None;
    }
    let far = (far / Ivl::from(across) * Ivl::from(most)).hi;
    far.is_finite().then_some(far)
}

/// How far the crossing of two faces may lie, at most, from `curve` over `over`, the crossing of
/// the closed forms `walls` they are read as, each face within its `g` of its form (row PF8483).
///
/// The curve's own distance from each form (its rounding, or the near section it stands for) is
/// bounded by the gap search and added to that form's `g`: a point of the faces' crossing is
/// within `g` of the form, so the signed distance changes by no more than the sum on the way from
/// the curve to it. [`crossing_moved`] bounds that way over a stretch of the curve for every point
/// within a reach of it, and the stretch is halved until the figure is within a tenth or so of
/// the largest read at a point, or of its own middle's over the whole reach where that is more (a
/// wall that turns much within the reach: halving takes nothing off it). It is less than the reach, so the two strips' common part about the
/// curve ends inside the reach, and the faces' crossing in it lies within the figure.
///
/// It speaks of the crossing beside the piece: square to the curve at one of its points.
///
/// `None` where that is not shown: the forms touch on the piece, or run so near one another that
/// the faces may cross anywhere along their strip, or not at all (two equal tubes, each within
/// `d` of its cylinder, touch where their two ellipses meet, and the faces' crossing passes
/// `sqrt(2 d r)` from there); a form with no gradient read; or the search ends first.
// perf: PF8483: two gap searches, then two gradient boxes a stretch, some hundred stretches for a
// circle at a right angle and more at a shallow one, 4096 at most; only for a crossing with a net
// read as a cylinder or a torus on it.
fn forms_shift(walls: [&Surface; 2], curve: &Curve, over: Extent1d, g: [f64; 2]) -> Option<f64> {
    /// The most stretches read: past it the forms are nearly along one another somewhere.
    const STRETCHES: usize = 4096;
    /// The points a curve's distance from a form is searched at, at most.
    const POINTS: u64 = 4096;
    // no finer than a rounding of a part's size, which a reading's bound may be itself
    let aim = Aim::Width((g[0].max(g[1]) / 1024.0).max(1e-12));
    let own = |wall: &Surface| {
        let mut budget = Budget::new(POINTS);
        match curve_surface_gap(curve, &over, wall, aim, &mut budget, &Stop::new()) {
            Ok(b) | Err(GapError::Undecided { reached: b, .. }) => Some(b.upper()),
            Err(_) => None,
        }
    };
    let g = [
        round_up(g[0] + own(walls[0])?),
        round_up(g[1] + own(walls[1])?),
    ];
    let at = |t: f64, reach: f64| crossing_moved(walls, curve, Ivl::from(t), reach, g);
    // The largest figure at a point: it sets the reach, and is no part of the proof.
    let mut most = 0.0_f64;
    for k in 0..=16 {
        most = most.max(at(over.min() + over.length() * f64::from(k) / 16.0, 0.0)?);
    }
    let mut left = vec![(over.min(), over.max())];
    let mut worst = 0.0_f64;
    for _ in 0..STRETCHES {
        let Some((lo, hi)) = left.pop() else {
            return Some(worst);
        };
        let t = 0.5 * (lo + hi);
        let here = at(t, 0.0)?;
        if here > 1.05 * most {
            // a larger one: every stretch is read again at its reach
            most = here;
            worst = 0.0;
            left = vec![(over.min(), over.max())];
            continue;
        }
        let reach = 2.0 * most;
        // any figure less than the reach is proved; how near the least one it is, is a choice
        let far = crossing_moved(walls, curve, Ivl::new(lo, hi), reach, g).filter(|f| *f < reach);
        if let Some(far) = far.filter(|f| *f <= 1.1 * most) {
            worst = worst.max(far);
            continue;
        }
        let middle = at(t, reach)?;
        if let Some(far) = far.filter(|f| *f <= 1.1 * middle) {
            worst = worst.max(far);
            continue;
        }
        // no stretch is short enough where its middle alone is not
        if t <= lo || t >= hi || middle >= reach {
            return None;
        }
        left.extend([(lo, t), (t, hi)]);
    }
    left.is_empty().then_some(worst)
}

/// What the readings of two faces' nets say of how far the faces' own crossing lies from the
/// section of their forms ([`Build::read_shift`]).
#[derive(Clone, Copy, Debug)]
enum Shift {
    /// No farther than this.
    Within(Accuracy),
    /// No bound is proved, and the edge states no figure.
    Unknown,
    /// No bound is proved: the edge keeps its distance from each face, which is no bound of this
    /// one, and owes it.
    EachFace,
}

/// The record of a crossing whose curve `r` states within its bound of each face
/// ([`Claim::CurveOnSurfaces`]), or of the crossing of the forms they are read as
/// ([`Claim::CurveToIntersection`]), where the faces' own crossing lies up to `shift` from it: the
/// certificate at the larger of the two figures, which either claim holds of. Any other record is
/// left as it is. With no shift proved the edge owes that proof ([`Owed::NetGap`]), so
/// the figure it may keep is never read as a proved distance from the crossing, whatever becomes
/// of the edge later.
fn crossing_within(r: Option<Arc<Recorded>>, shift: Shift) -> Option<Arc<Recorded>> {
    let net = Basis::Sampled { owed: Owed::NetGap };
    let acc = match shift {
        Shift::Within(acc) => acc,
        Shift::Unknown => return Some(owing(net, None)),
        Shift::EachFace => return Some(owing(net, r.as_deref())),
    };
    match r.as_deref() {
        Some(&Recorded {
            acc: had,
            basis: Basis::Certified(c),
        }) if had < acc => Some(Arc::new(Recorded {
            acc,
            basis: Basis::Certified(Cert {
                bound: acc.length(),
                ..c
            }),
        })),
        _ => r,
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
    ///
    /// The runs of crossings noted at the operands' vertices come along (#652): `a`'s and a
    /// copied vertex's with its record, and those of a vertex of `b` joined to one of `a`'s by
    /// hand, a unit for each run looked at.
    fn vertices(
        &mut self,
        found: &Interference,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let one = Side::B.operand();
        for p in &found.points {
            let [on_a, on_b] = &p.on;
            let v = match p.anchor {
                Some((Side::A, va)) => {
                    // A point joining two operands' vertices across a section
                    // (`faceface::joins`, PF3559) stands between them: `a`'s vertex moves to
                    // it, recording the members' spread, as a vertex made at a merged point
                    // records its gap. Each joined vertex stood within its own accuracy of
                    // its place, so the record also bounds each one's accuracy plus its
                    // move (PF3617). Every other anchored point is at its vertex, which
                    // still records the accuracy of each `b` vertex joined to it where that
                    // is past its own coincidence (PF5141: a column's rim vertex recording `1.84e-5` met
                    // exactly by a revolved tool's pole vertex: the edges kept from `b`
                    // ending there carry that accuracy, loose at an exact vertex).
                    let accuracy =
                        |r: &VertexRecord| r.accuracy.as_ref().map_or(0.0, |a| a.acc.length().mm());
                    let joined_b = on_b.iter().filter_map(|on| match *on {
                        On::Vertex(vb) => self.ops.b.vertex(vb),
                        _ => None,
                    });
                    let b_bound = joined_b
                        .map(|v| accuracy(v.record()) + v.record().point.distance(p.at))
                        .fold(0.0, f64::max);
                    if let Some(rec) = self.draft.vertex_mut(va)
                        && (rec.point != p.at
                            || b_bound
                                > self
                                    .ops
                                    .coincidence(recorded(rec.accuracy.as_deref()), None))
                    {
                        let bound = if rec.point == p.at {
                            b_bound
                        } else {
                            p.gap
                                .max(accuracy(rec) + rec.point.distance(p.at))
                                .max(b_bound)
                        };
                        rec.point = p.at;
                        let size = p.at.x.abs().max(p.at.y.abs()).max(p.at.z.abs());
                        // A NaN gap is recorded (refused), never left exact (PF1570).
                        if p.gap.is_nan() || bound > gamma(64) * size {
                            let bound = if p.gap.is_nan() { p.gap } else { bound };
                            scx_brep::op::rewrite(
                                &mut rec.accuracy,
                                Some(
                                    Recorded::measured(Length::from_mm(bound))
                                        .map(Arc::new)
                                        .ok_or_else(unbounded)?,
                                ),
                            );
                        }
                    }
                    for on in on_b {
                        if let On::Vertex(vb) = *on {
                            self.draft.coincident(one, vb, va).map_err(draft_defect)?;
                            self.bv.insert(vb, va);
                            let more = self.ops.b.vertex(vb).map_or(&[][..], |v| v.crossing_runs());
                            let had = self.draft.vertex(va);
                            let had = had.map_or(&[][..], |v| v.crossing_runs());
                            let runs = node_runs::joined(had, more, p.at, &mut || {
                                stop.check()?;
                                Ok(budget.charge(1)?)
                            })?;
                            if let Some(runs) = runs
                                && let Some(rec) = self.draft.vertex_mut(va)
                            {
                                rec.set_crossing_runs(runs);
                            }
                        }
                    }
                    va
                }
                // Two merged points at one of `b`'s vertices share its draft vertex, as two at
                // one of `a`'s share that vertex above (PF4471: a weld's circle cut at a
                // ball's pole, the touch's point and the pole's mark both at the pole's
                // vertex; with `b`'s vertex copied once per point, the circle's section ran
                // between two copies and closed no loop in one operand order).
                Some((Side::B, vb)) if self.bv.contains_key(&vb) => self
                    .bv
                    .get(&vb)
                    .copied()
                    .ok_or(BooleanError::Defect(BooleanDefect::Draft))?,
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
                        rec.accuracy = Some(
                            Recorded::measured(Length::from_mm(p.gap))
                                .map(Arc::new)
                                .ok_or_else(unbounded)?,
                        );
                    }
                    self.draft.add_vertex(rec).map_err(draft_defect)?
                }
            };
            // A point at an operand's vertex held on a face past that vertex's own
            // coincidence (a cap's corner in a plane band, at its measured distance:
            // `contact::vf`, PF3261, PF3262) records how far: the face's loops are written
            // to it ([`met`]'s ends gap), as at an unanchored point. A lens a lone touch
            // holds at the point is recorded the same way (PF3383: a rim's seam vertex at a
            // dip's lowest point, whose gap `faceface`'s lone lens raised to the lens's
            // extent), and so is a crossing merged into the vertex past its coincidence
            // (PF4150: `points::merge`'s `crossed`; unbanded too, as a cube's corner
            // dipping under a top that its edge crosses further along: that crossing's
            // distance alone). Elsewhere the gap is within the vertex's record, which it
            // keeps.
            if p.anchor.is_some() && (p.banded || p.crossed > 0.0) {
                let rec = self
                    .draft
                    .vertex_mut(v)
                    .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
                let held = self
                    .ops
                    .coincidence(recorded(rec.accuracy.as_deref()), None);
                // A NaN gap stays NaN (recorded, refused).
                let gap = if !p.banded {
                    p.crossed
                } else if p.gap.is_nan() {
                    p.gap
                } else {
                    p.gap.max(p.crossed)
                };
                if gap.is_nan() || gap > held {
                    scx_brep::op::rewrite(
                        &mut rec.accuracy,
                        Some(
                            Recorded::measured(Length::from_mm(gap))
                                .map(Arc::new)
                                .ok_or_else(unbounded)?,
                        ),
                    );
                }
            }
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
            // The merge's own reach: the farthest a member, or a crossing it holds (PF4150),
            // stands from the point. A NaN gap stays NaN (no end is read there).
            let held = if p.gap.is_nan() {
                p.gap
            } else {
                p.gap.max(p.crossed)
            };
            let reach = self.merged.entry(v).or_insert(0.0);
            if !reach.is_nan() {
                *reach = if held.is_nan() { held } else { reach.max(held) };
            }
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
        let zone = self.doc.resolution().zone().mm();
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
                            let accuracy = reaching(
                                &self.draft,
                                &self.merged,
                                g.accuracy.as_ref(),
                                &shape,
                                p.ends,
                                zone,
                            );
                            let e = self
                                .draft
                                .edge_mut(id)
                                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
                            e.shape = shape;
                            e.ends = p.ends;
                            e.accuracy.clone_from(&accuracy);
                            note_raise(&mut self.ends_raised, id, g.accuracy.as_ref(), accuracy);
                            self.made.push(id);
                        }
                    }
                    Side::A => {
                        let accuracy = reaching(
                            &self.draft,
                            &self.merged,
                            g.accuracy.as_ref(),
                            &shape,
                            p.ends,
                            zone,
                        );
                        let mut e = EdgeGeom::new(shape, p.ends);
                        e.accuracy.clone_from(&accuracy);
                        p.edge = self.draft.add_edge(e).map_err(draft_defect)?;
                        note_raise(&mut self.ends_raised, p.edge, g.accuracy.as_ref(), accuracy);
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
                            let accuracy = reaching(
                                &self.draft,
                                &self.merged,
                                g.accuracy.as_ref(),
                                &shape,
                                p.ends,
                                zone,
                            );
                            let mut e = EdgeGeom::new(shape, p.ends);
                            e.accuracy.clone_from(&accuracy);
                            p.edge = self.draft.add_edge(e).map_err(draft_defect)?;
                            note_raise(
                                &mut self.ends_raised,
                                p.edge,
                                g.accuracy.as_ref(),
                                accuracy,
                            );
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

    /// Note the run of a tangent crossing at the common end of its sections (#652), with the two
    /// walls it is of. The vertex's own accuracy says nothing of it, so the run joins no
    /// separate cut and is no tolerance of the vertex. A run within the resolution is none.
    /// Without one a later check has to prove the crossing itself.
    ///
    /// A unit for each section, before it is read, each run looked at for an end of it and each run
    /// a vertex had.
    fn note_node_runs(
        &mut self,
        ff: &FaceFace,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        if ff.node_runs.is_empty() {
            return Ok(());
        }
        let zone = self.doc.resolution().zone().mm();
        let resolve = |s: &Section| {
            let (Contact::Transversal, Some(ends), Some(runs)) =
                (s.contact, s.ends, ff.node_runs.get(&s.faces))
            else {
                return None;
            };
            let [fa, fb] = s.faces;
            let (Surface::Cylinder(a), Surface::Cylinder(b)) = (
                self.ops.a.face(fa)?.surface(),
                self.ops.b.face(fb)?.surface(),
            ) else {
                return None;
            };
            let ends = ends.map(|i| {
                let &id = self.at.get(i)?;
                Some((id, self.draft.vertex(id)?.point()))
            });
            let walls = [*a, *b];
            Some(Ended { walls, ends, runs })
        };
        let had = |v| self.draft.vertex(v).map_or(&[][..], |v| v.crossing_runs());
        let noted = node_runs::noted(&ff.sections, resolve, had, zone, &mut || {
            stop.check()?;
            Ok(budget.charge(1)?)
        })?;
        for (v, runs) in noted {
            if let Some(rec) = self.draft.vertex_mut(v) {
                rec.set_crossing_runs(runs);
            }
        }
        Ok(())
    }

    /// The sections as new edges, from both faces; and, before them, the operand edges'
    /// pieces in the draft, `b`'s sharing `a`'s along each lying piece `along` an edge.
    fn sections(
        &mut self,
        ff: &FaceFace,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        self.write_edges(Side::A, &BTreeMap::new())?;
        let shared = self.shared(ff)?;
        self.twin_pieces(&shared, budget, stop)?;
        self.corner_twins(Side::A, budget, stop)?;
        self.write_edges(Side::B, &shared)?;
        self.corner_twins(Side::B, budget, stop)?;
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
                    .or_else(|| (s.near > Length::ZERO).then(|| near_cert(s.near, s.near_faces)))
                    .map(stated_record)
                    .transpose()?,
            };
            if let Some(shift) = Self::read_shift(ff, s) {
                geom.accuracy = crossing_within(geom.accuracy.take(), shift);
            }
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
                        // a side they cross along: how far it is from the crossing is owed
                        (CurveBound::ToSurfaces(_), _) if st.side => None,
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
                    let contact = s.contact != Contact::Transversal
                        || s.sampled.as_deref().is_some_and(|r| r.basis == touch);
                    let shift = if contact {
                        e
                    } else {
                        let walls = ff.net_reads.get(&s.faces).map(|[a, b]| [a, b]);
                        self.net_shift(s, [ga.gap, gb.gap], walls)
                            .ok_or_else(unbounded)?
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
            // A section ending at a merged point that stands off it (a mouth line's end on a
            // face beside the crevice's plane, the zone off it by construction) records that
            // distance as a cut operand edge does (PF3538).
            let had = geom.accuracy.take();
            let accuracy = reaching(
                &self.draft,
                &self.merged,
                had.as_ref(),
                &geom.shape,
                geom.ends,
                self.doc.resolution().zone().mm(),
            );
            geom.accuracy.clone_from(&accuracy);
            let e = self.draft.add_edge(geom).map_err(draft_defect)?;
            note_raise(&mut self.ends_raised, e, had.as_ref(), accuracy);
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
            if self.dangling == Dangling::Refused && s.contact == Contact::Transversal {
                self.crossings.insert(e, s.faces);
            }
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
                // A curve the march's sampled arm took (PF3302) records its pcurves' readings on
                // the decision's basis, as its edge: the trace a later check proves or refutes
                // (scx-check's gaps), not a search here that would prove it now.
                let decided = s
                    .sampled
                    .as_deref()
                    .map(|r| r.basis)
                    .filter(|b| b.decided().is_some());
                let stated = s
                    .stated
                    .filter(|_| s.sampled.is_none() || decided.is_some());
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
                        if let Some(basis) = decided {
                            let acc =
                                Accuracy::new(Length::from_mm(worst)).ok_or_else(unbounded)?;
                            return Ok(Arc::new(Recorded { acc, basis }));
                        }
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

    /// How far a crossing the closed forms gave of two faces, one of them a net read as the plane,
    /// cylinder or torus it is, may lie from the faces' own crossing: the readings' bounds move it
    /// by [`planes_shift`] between planes (row PF8316) and by [`forms_shift`] otherwise (row
    /// PF8483), where the larger bound alone is its distance from the farther face. A net `2.04e-6`
    /// off its plane and one `0.21e-6` off its own, square to one another, cross `2.051e-6` from
    /// the planes' line. The bounds are over the whole faces, so the figure may be larger than the
    /// distance along this section.
    ///
    /// Where none is proved, planes have no figure to keep. Any other crossing, through or beside a
    /// touch above all, keeps its distance from each face ([`Shift::EachFace`]): a touch of the
    /// readings fixes no one place where the faces cross. `None` for a section with no net read,
    /// and for a contact, which is held to each face and to no crossing.
    fn read_shift(ff: &FaceFace, s: &Section) -> Option<Shift> {
        if s.contact != Contact::Transversal || s.sampled.is_some() {
            return None;
        }
        let ([a, b], g) = ff.readings.get(&s.faces)?;
        let within = |d: f64| Accuracy::new(Length::from_mm(d)).map(Shift::Within);
        Some(if let (Surface::Plane(a), Surface::Plane(b)) = (a, b) {
            planes_shift([a, b].map(|p| p.frame().z().into()), *g)
                .and_then(|d| within(round_up(d + s.near.mm())))
                .unwrap_or(Shift::Unknown)
        } else {
            forms_shift([a, b], &s.curve, s.t, *g)
                .and_then(within)
                .unwrap_or(Shift::EachFace)
        })
    }

    /// How far the gaps `g` of a section's two nets (row PF2656) may move the crossing of the
    /// faces' surfaces from the nets', sampled along the section: at each sample, the faces'
    /// normals at its pcurves' uv (each net's uv is its surface's) meet at an angle `theta`,
    /// and two planes moved by `g_a` and `g_b` move their line by
    /// `sqrt(g_a^2 + g_b^2 + 2 |cos theta| g_a g_b) / sin theta`; the largest. Samples as the
    /// pin's sampled span test takes them (`SPAN_SAMPLES` points inside each knot span, and
    /// the knots), each at the pcurves' uv (a side with none at the curve point's foot).
    /// Where the faces meet at a vanishing angle (a section running into a touch, row PF3006,
    /// coordinator 12-12 "`net_shift` at a section end inside the touch") the angle form blows
    /// up, while the moved crossing stays within the strip about the section where the walls
    /// the section was traced on (`walls`, the nets) stand within the gaps of each other: a
    /// sample's shift is the smaller of the angle form and that strip's half-width, read to
    /// second order from the walls' certified bend ([`scx_ssi::general::crossing_reach`]).
    /// Sampled, not a bound (the least angle may fall between samples); proof owed by
    /// `Owed::NetGap`. `None` where no sample has both normals, or the faces are parallel at
    /// one and no strip bound is read there (no shift is bounded there).
    fn net_shift(&self, s: &Section, g: [f64; 2], walls: Option<[&Surface; 2]>) -> Option<f64> {
        let [fa, fb] = s.faces;
        let surf = [
            self.ops.a.face(fa)?.surface(),
            self.ops.b.face(fb)?.surface(),
        ];
        // PF3455: where the two walls are proved within the coincidence at a sample, the
        // section there is a contact, whatever the sampled span test found: the edge's record
        // is its distance from each face, and a point within its bound of one net is within
        // that bound plus the net's gap of its face, so the contact form (the larger gap) holds
        // there, and the angle form, dividing by a sine the near-tangent walls drive to zero,
        // does not apply. Decided here from a certified distance, once, so the record does not
        // depend on the frame the sampled test met the touch in.
        let reach = self.ops.coincidence(
            self.ops.a.face(fa).and_then(scx_brep::Face::accuracy),
            self.ops.b.face(fb).and_then(scx_brep::Face::accuracy),
        );
        sampled_shift(surf, &s.curve, s.t, &s.pcurves, g, walls, reach)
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

    /// Makes one edge of two pieces of `a` that join the same two places, where a piece of `b` runs along
    /// the one and the other is proved nearer than the resolution to that one all along
    /// ([`all_near`], `PF13477`). Two root edges of a crossed thread meet in the plane of the rod's end; the first
    /// groove's flank and root meet that plane in curves which leave the root edge at a corner 0.06
    /// wide, so over the first `5e-5` all three run along the other groove's root edge. Kept apart, the
    /// flank has two edges between the same two places, `1e-6` from each other, and the walk round it
    /// can't tell which comes first (`Defect(Trace)`). As one, the loop runs out along it and back, and
    /// the corner goes ([`Self::fold_spurs`]). What is not proved is left as it is.
    // perf: where a piece of `b` runs along one of `a`, one pass over `a`'s pieces, and a nearness proof
    // for each other piece between the same two places.
    fn twin_pieces(
        &mut self,
        shared: &Shared,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        if shared.is_empty() || self.helped.is_empty() {
            return Ok(());
        }
        let mut walk = crate::passing_edge::Walk::default();
        walk.on(2 * shared.len(), budget, stop)?;
        // the pieces a piece of `b` is written on, which stay, by the places they join
        let stands: BTreeSet<EdgeId> = shared.values().map(|&(e, _)| e).collect();
        let mut between: BTreeMap<[VertexId; 2], Vec<(EdgeId, VertexId)>> = BTreeMap::new();
        for &e in &stands {
            let Some([from, to]) = self.geometry(e).map(|g| g.ends) else {
                continue;
            };
            if from != to {
                let pair = [from.min(to), from.max(to)];
                between.entry(pair).or_default().push((e, from));
            }
        }
        let mut twins = Vec::new();
        for (&(side, edge), pieces) in &self.edges {
            walk.on(1, budget, stop)?;
            if side != Side::A || !self.beside_helped(side, edge) {
                continue;
            }
            walk.on(pieces.len(), budget, stop)?;
            for (k, p) in pieces.iter().enumerate() {
                let [from, to] = p.ends;
                if let Some(others) = between.get(&[from.min(to), from.max(to)])
                    && p.t.is_some()
                    && !stands.contains(&p.edge)
                {
                    walk.on(others.len(), budget, stop)?;
                    twins.push(Twin {
                        of: (edge, k),
                        others: others.clone(),
                        from,
                    });
                }
            }
        }
        for t in twins {
            let mut found = Vec::new();
            for &(keep, start) in &t.others {
                stop.check()?;
                budget.charge(1)?;
                if let Some(held) = self.twin_of((Side::A, t.of), keep, budget, stop)? {
                    found.push((keep, start, held));
                }
            }
            // near two of them, it is neither's alone
            let [(keep, start, held)] = found[..] else {
                continue;
            };
            record_gap(&mut self.draft, keep, held)?;
            self.draft
                .coincident(Side::A.operand(), t.of.0, keep)
                .map_err(draft_defect)?;
            if let Some(q) =
                (self.edges.get_mut(&(Side::A, t.of.0))).and_then(|v| v.get_mut(t.of.1))
            {
                q.edge = keep;
                q.reversed = t.from != start;
                q.shared = true;
            }
        }
        Ok(())
    }

    /// Makes one edge of the first pieces of two of `side`'s edges that leave a corner and are cut at the
    /// same next place, where the two are proved nearer than the resolution all along (`PF13477`). The
    /// crest edge of a thread's groove and its flank's curve in the rod's end leave their corner at a slant,
    /// and the other groove's flank crosses both within `2.4e-5` of it. The flank between the two would
    /// have a corner no walk orders; as one edge it goes ([`Self::fold_spurs`]). Exactly the resolution
    /// stays, and so do three that join the same two places.
    // perf: one look at each cut edge, and a nearness proof for each two of its end pieces that join the same
    // two places.
    fn corner_twins(
        &mut self,
        side: Side,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        if self.helped.is_empty() {
            return Ok(());
        }
        let mut walk = crate::passing_edge::Walk::default();
        let mut between: BTreeMap<[VertexId; 2], Vec<(EdgeId, usize)>> = BTreeMap::new();
        for (&(of, edge), pieces) in &self.edges {
            walk.on(1, budget, stop)?;
            if of != side || pieces.len() < 2 || !self.beside_helped(side, edge) {
                continue;
            }
            for k in [0, pieces.len() - 1] {
                if let Some(p) = pieces.get(k).filter(|p| p.t.is_some() && !p.shared) {
                    let [from, to] = p.ends;
                    if from != to {
                        let pair = [from.min(to), from.max(to)];
                        between.entry(pair).or_default().push((edge, k));
                    }
                }
            }
        }
        for two in between.into_values() {
            walk.on(1, budget, stop)?;
            let [one, other] = two[..] else { continue };
            let (Some(p), Some(q)) = (self.piece(side, one), self.piece(side, other)) else {
                continue;
            };
            if one.0 == other.0 || p.edge == q.edge {
                continue;
            }
            stop.check()?;
            budget.charge(1)?;
            let Some(held) = self.twin_of((side, other), p.edge, budget, stop)? else {
                continue;
            };
            record_gap(&mut self.draft, p.edge, held)?;
            self.draft
                .coincident(side.operand(), other.0, p.edge)
                .map_err(draft_defect)?;
            // how the kept one runs against its own draft edge, and the other against it
            let reversed = p.reversed != (p.ends[0] != q.ends[0]);
            if let Some(q) = (self.edges.get_mut(&(side, other.0))).and_then(|v| v.get_mut(other.1))
            {
                q.edge = p.edge;
                q.reversed = reversed;
                q.shared = true;
            }
            if let Some(p) = (self.edges.get_mut(&(side, one.0))).and_then(|v| v.get_mut(one.1)) {
                p.shared = true;
            }
        }
        Ok(())
    }

    /// Whether an edge of `side` bounds a face that [`FaceFace::helped`] names.
    fn beside_helped(&self, side: Side, edge: EdgeId) -> bool {
        let e = self.ops.of(side).edge(edge);
        e.is_some_and(|e| e.fins().any(|f| self.helped.contains(&(side, f.face))))
    }

    /// A bound on how far the piece `of` of a side stands from the draft edge `keep`, below the resolution:
    /// exactly that stays. `None` where it is not proved ([`all_near`]).
    fn twin_of(
        &self,
        (side, of): (Side, (EdgeId, usize)),
        keep: EdgeId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BooleanError> {
        let other = self.piece(side, of).and_then(|p| self.geometry(p.edge));
        let (Some(keep), Some(other)) = (self.geometry(keep), other) else {
            return Ok(None);
        };
        let (
            EdgeShape::Curve {
                curve: kc,
                interval: kt,
            },
            EdgeShape::Curve {
                curve: oc,
                interval: ot,
            },
        ) = (&keep.shape, &other.shape)
        else {
            return Ok(None);
        };
        let under = self.doc.resolution().zone().mm().next_down();
        all_near((kc, *kt), (oc, *ot), under, budget, stop)
            .map_err(|e| crate::faceface::curve_failed(e, of.0, side))
    }

    /// Ends `edge` at its curve's parameter `at`, where the writer found it passing a pole of the
    /// face's surface (`PcurveWriteError::CrossesPole`), when that pass is within one end
    /// vertex's reach of the vertex and not within the other's: the curve runs a hair past the
    /// pole the vertex stands at (PF3103: a ball's seam from its pole, 5.623e-6 from the other
    /// ball's pole, passes that ball's axis 3.4e-6 along, and its pcurve on that ball would turn
    /// half a period about the pole there). The piece between the end and the pole lies within
    /// the vertex's reach, so the vertex covers the edge's new end, as the pin's vertex use
    /// covers a trim that ends on a pole's singular side (`uv_on_singular_side`, #27264) and
    /// the STEP read ends such an edge at the pole (`scx_step` `split_at_poles`). Every use of
    /// the edge already written keeps its pcurve over the new interval (a pcurve runs over its
    /// edge's own interval). `false`, the draft unchanged, where neither or both ends hold the
    /// pass.
    fn end_at_pole(&mut self, edge: EdgeId, at: f64) -> bool {
        let Some(view) = self.draft.edge(edge) else {
            return false;
        };
        let g = view.geometry();
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            return false;
        };
        let (lo, hi) = (interval.min(), interval.max());
        if !(at > lo && at < hi) {
            return false;
        }
        let zone = self.doc.resolution().zone().mm();
        let pole = curve.point(at);
        let holds = |v: VertexId| {
            self.draft.vertex(v).is_some_and(|x| {
                let reach = zone + recorded(x.accuracy()).map_or(0.0, |a| a.length().mm());
                (pole - x.point()).length() <= reach
            })
        };
        let new = match (holds(g.ends[0]), holds(g.ends[1])) {
            (true, false) => Extent1d::new(at, hi),
            (false, true) => Extent1d::new(lo, at),
            _ => None,
        };
        let Some(new) = new else {
            return false;
        };
        let curve = curve.clone();
        let Some(m) = self.draft.edge_mut(edge) else {
            return false;
        };
        m.shape = EdgeShape::Curve {
            curve,
            interval: new,
        };
        let faces: Vec<FaceId> = self.draft.faces().map(scx_brep::Face::id).collect();
        for fid in faces {
            let Some(r) = self.draft.face_mut(fid) else {
                continue;
            };
            for u in r.loops.iter_mut().flat_map(|l| &mut l.uses) {
                if u.edge == edge
                    && let UseGeom::Pcurve { interval, .. } = &mut u.geom
                {
                    *interval = new;
                }
            }
        }
        true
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

    /// How the pcurves fitted on `operand`'s face `f` are proved: the caller's way, but whole where
    /// a section of `f` stands past half the coincidence off a wall ([`far_faces`]). A fit made on
    /// its samples states twice the farthest it saw, which for such an edge is more than the sum it
    /// is held to ([`certified`]; row PF7452: a loft's circle 1e-5 off a cone, its fit within
    /// 2.5e-5 stated 4.3e-5 and the cone refused).
    // perf: those faces' fits pay their spans' proofs under Sample too.
    fn fit_proofs(&self, operand: scx_brep::Operand, f: FaceId) -> Proofs {
        let [a, b] = &self.far_faces;
        let of = if operand == Side::A.operand() { a } else { b };
        if of.contains(&f) {
            Proofs::Prove
        } else {
            self.proofs
        }
    }

    /// `write`'s loops of `operand`'s face `f` on `surface`. An edge the writer finds off the
    /// surface by more than its accuracy, and by no more than the coincidence of the two
    /// entities, meets the face there by the operands' own accuracies: how far it lies off is
    /// recorded as its accuracy (PF606) and the loops are written again. The distance is
    /// certified, and no entity is matched by it. An edge is refused as off the face only
    /// when that certified distance is past the coincidence (PF1022).
    ///
    /// An edge the writer finds passing the surface's pole inside its interval, within its end
    /// vertex's reach of that end, ends at the pole ([`Imprint::end_at_pole`]) and the loops are
    /// written again (PF3103), once per edge.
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
        let mut ended: Vec<EdgeId> = Vec::new();
        loop {
            let e = match write(&self.draft, &self.doc, budget) {
                Ok(written) => return Ok(written),
                Err(e) => e,
            };
            if let PcurveWriteError::CrossesPole { edge, at } = e
                && !ended.contains(&edge)
                && self.end_at_pole(edge, at)
            {
                ended.push(edge);
                continue;
            }
            let Some((edge, miss)) = found_off(&e) else {
                return Err(loops_error(&e, operand, f));
            };
            let allowed = self.allowed(edge, operand, f, budget, stop)?;
            let within = allowed.most();
            let refused =
                BooleanError::Unsupported(BooleanUnsupported::Pcurve { operand, face: f });
            if recorded.contains(&edge) {
                return Err(if miss > within {
                    loops_error(&e, operand, f)
                } else {
                    refused
                });
            }
            if record_plane_run(&mut self.draft, edge, miss, surface, allowed.within)? {
                recorded.push(edge);
                continue;
            }
            let shape = self.draft.edge(edge).map(|v| v.geometry().shape.clone());
            let Some(EdgeShape::Curve { curve, interval }) = shape else {
                return Err(if miss > within {
                    loops_error(&e, operand, f)
                } else {
                    refused
                });
            };
            let zone = self.doc.resolution().zone().mm();
            let aim = Aim::Width(zone / 64.0);
            // A bracket that still straddles the coincidence at that width is carried on in
            // the same search until it decides it (PF2681: a hole's rim circle on a pin's
            // wall whose axis is the zone itself off, 1e-5 to the float, its first bracket
            // 2.3e-15 over a reach the rounding of copies sets 3.6e-14 past the zone). So is
            // one that straddles the zone (PF3550): its upper end, recorded, would state the
            // zone raised by up to that width (a torus seam's piece across a drill's dip,
            // 1e-5 + 1e-17 off the wall, recorded 1.0039e-5), so the search runs on to the
            // bound's own resolution at the edge's scale ([`Aim::bound_at`]), which decides
            // the coincidence as `Aim::Against` does: where that resolution is finer than
            // `aim` and the surface's distance reaches it (an analytic kind's). One search,
            // not a second one.
            // perf: only a bracket straddling `within`, or the zone where it is bound,
            // searches on.
            let scale = [interval.min(), interval.max()]
                .map(|t| curve.point(t))
                .iter()
                .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
                .fold(0.0, f64::max);
            let bound = Aim::bound_at(within, scale, surface, zone / 64.0);
            let straddles = |b: Bracket, at: f64| b.lower() <= at && b.upper() > at;
            let (gap, carried) = match curve_surface_gap_then(
                &curve,
                &interval,
                surface,
                aim,
                bound.unwrap_or(Aim::Against(within)),
                |b| straddles(b, within) || (bound.is_some() && straddles(b, zone)),
                budget,
                stop,
            ) {
                // Both brackets hold the gap, so their common part does: the carried one is
                // the first bracket that met `then`, which may have been met on the way, before
                // `first` was, and be the wider at an end.
                Ok((first, Some(then))) => (
                    Bracket::new(
                        first.lower().max(then.lower()),
                        first.upper().min(then.upper()),
                    ),
                    bound.is_some(),
                ),
                Ok((first, None)) => (Some(first), false),
                // a bracket the budget or a stop cut short is no measurement
                Err(GapError::Undecided { reached, why }) => {
                    (Some(reached_by(edge, reached, why)?), false)
                }
                Err(_) => (None, false),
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
            // more than the coincidence is given beside a merged end alone
            match allowed
                .holds((&curve, interval), surface, gap, budget, stop)
                .map_err(|e| search_ended(edge, e))?
            {
                Some(true) => {}
                Some(false) => return Err(off_surface(operand, f)),
                None => return Err(refused),
            }
            // The writer's `miss` is its own rounded reading of a distance the bracket holds,
            // so it may stand a few units in the last place above a bracket held to its own
            // last digits (a line's closed form, PF2235: 8.6e-17 over on `pt-08fb8142`).
            // The record takes the larger where the reading is within the coincidence: still
            // a bound on the edge's distance, and the writer's next reading is within it.
            // A gap carried on and proved past the zone is stated to the first search's width, as one
            // that never straddled it is: the body check's own search stops wider than the carried
            // bracket, and could not confirm a bound that near the gap (PF8346: a rim 1.0003e-5
            // off the plane it runs along).
            let held = carried && gap.lower() <= zone;
            let upper = if carried && !held {
                (gap.upper() + zone / 64.0).min(within)
            } else {
                gap.upper()
            };
            let mm = if miss <= within {
                upper.max(miss)
            } else {
                upper
            };
            match self.on_own_faces(edge, &curve, interval, mm, held, budget, stop)? {
                Some(cert) => self.record_cert(edge, cert)?,
                None => self.record_gap(edge, mm)?,
            }
            // the record as written, not the bracket: its width, or the writer's reading, may put it past
            if mm > allowed.within {
                self.off_raised.insert(edge);
            }
            recorded.push(edge);
        }
    }

    /// [`record_left_off`], a gap no search tells from the edge's reach recorded with the
    /// certificate the loops writer gives such a one ([`Build::on_own_faces`]). Of the edges written
    /// on `operand`'s face `f`, those fitted whose use states no bound within their reach are asked how
    /// far off it they stand first ([`fitted_off::stands`], PF10078).
    ///
    /// # Errors
    ///
    /// As [`left_off`], and where one of those stands past what is allowed, or is not proved
    /// within it ([`Stands::Unproved`]), as [`Build::write_loops`] names the two. No record is
    /// written then.
    fn record_left<'u>(
        &mut self,
        (operand, f): (scx_brep::Operand, FaceId),
        uses: impl IntoIterator<Item = &'u EdgeUse> + Clone,
        fitted: &[FittedUse],
        surface: &Surface,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        let zone = self.doc.resolution().zone().mm();
        let mut stood: BTreeMap<EdgeId, Option<f64>> = BTreeMap::new();
        let mut untold = Vec::new();
        // the edges fitted here: none is asked on a plane
        let mut own = BTreeSet::new();
        if !matches!(surface, Surface::Plane(_)) {
            for x in fitted {
                stop.check()?;
                budget.charge(1)?;
                if x.fits > 0 {
                    own.insert(x.edge);
                }
            }
        }
        for u in uses.clone().into_iter().filter(|u| own.contains(&u.edge)) {
            let Some(g) = self.draft.edge(u.edge).map(scx_brep::Edge::geometry) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                continue;
            };
            if stood.contains_key(&u.edge) {
                continue;
            }
            let reach = recorded(g.accuracy.as_deref()).map_or(zone, |a| a.length().mm().max(zone));
            // what a use states, proved or owed, is read as before
            let stated = (u.bound.as_deref())
                .is_some_and(|b| b.acc.length().mm() <= reach && on_domain(&u.geom, surface));
            if stated {
                continue;
            }
            stop.check()?;
            let found = fitted_off::stands(
                (curve, *interval),
                surface,
                (reach, certified_on(u, surface)),
                &self.allowed(u.edge, operand, f, budget, stop)?,
                zone / 64.0,
                budget,
                stop,
            )
            .map_err(|e| search_ended(u.edge, e))?;
            let off = match found {
                Stands::Within => None,
                Stands::Left => {
                    untold.push(u.edge);
                    None
                }
                Stands::Off(mm) => Some(mm),
                Stands::Past => return Err(off_surface(operand, f)),
                Stands::Unproved => {
                    return Err(BooleanError::Unsupported(BooleanUnsupported::Pcurve {
                        operand,
                        face: f,
                    }));
                }
            };
            stood.insert(u.edge, off);
        }
        let mut left = left_off(&self.draft, uses, fitted, surface, zone, budget, stop)?;
        left.retain(|l| !stood.contains_key(&l.edge));
        // every certificate is sought before the first record is written
        let mut certs = Vec::with_capacity(left.len());
        for l in &left {
            let shape = self.draft.edge(l.edge).map(|v| v.geometry().shape.clone());
            let Some(EdgeShape::Curve { curve, interval }) = shape else {
                continue;
            };
            let cert = self.on_own_faces(l.edge, &curve, interval, l.mm, l.held, budget, stop)?;
            certs.push((l, cert));
        }
        for edge in untold {
            if let Some(e) = self.draft.edge_mut(edge) {
                e.accuracy = Some(owing(
                    Basis::Sampled {
                        owed: Owed::OtherWallGap,
                    },
                    e.accuracy.as_deref(),
                ));
            }
        }
        for (edge, off) in stood {
            if let Some(mm) = off {
                self.record_gap(edge, mm)?;
                self.off_raised.insert(edge);
            }
        }
        for (l, cert) in certs {
            match cert {
                Some(cert) => self.record_cert(l.edge, cert)?,
                None => self.record_gap(l.edge, l.mm)?,
            }
        }
        Ok(())
    }

    /// The certificate of a draft `edge` the loops writer found `mm` off a face, its bracket
    /// `held`: carried on to the search's own resolution, from the zone or under it
    /// ([`Build::write_loops`], PF3550). [`Claim::CurveOnSurfaces`] at `mm`, where the
    /// curve's certified gap from the surface of each face of each operand edge it is a
    /// piece of is proved within `mm` too ([`Aim::Against`]: those faces are the edge's own,
    /// its gap from them a few units of rounding, decided by the first brackets; a width
    /// asked of a gap that small on a NURBS face ran the budget out, `pt-4d096c8568aa7860`),
    /// as the mouth's corners record theirs (`build::record_mouth_corners`, PF3159). `None`
    /// (the gap recorded `Measured`, as before) where the bracket was not carried on, the
    /// edge has a record of its own, it is no piece of an operand edge, or a gap is not
    /// proved within `mm`.
    // perf: one certified curve-surface gap per face of the operand edge, only for an edge
    // the writer found off a face the zone to the search's width (PF3550).
    #[allow(clippy::too_many_arguments)]
    fn on_own_faces(
        &self,
        edge: EdgeId,
        curve: &Curve,
        interval: Extent1d,
        mm: f64,
        held: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Cert>, BooleanError> {
        if !held || self.draft.edge(edge).is_none_or(|g| g.accuracy().is_some()) {
            return Ok(None);
        }
        let mut faces: Vec<&Surface> = Vec::new();
        for (&(side, e), ps) in &self.edges {
            if !ps.iter().any(|p| p.edge == edge) {
                continue;
            }
            let Some(own) = self.ops.of(side).edge(e) else {
                return Ok(None);
            };
            for fin in own.fins() {
                let Some(face) = self.ops.of(side).face(fin.face) else {
                    return Ok(None);
                };
                faces.push(face.surface());
            }
        }
        if faces.is_empty() {
            return Ok(None);
        }
        for s in faces {
            let gap = match curve_surface_gap(curve, &interval, s, Aim::Against(mm), budget, stop) {
                Ok(gap) => gap,
                Err(GapError::Undecided { reached, why }) => reached_by(edge, reached, why)?,
                Err(_) => return Ok(None),
            };
            if gap.exceeds(mm) != Some(false) {
                return Ok(None);
            }
        }
        Ok(Some(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: Length::from_mm(mm),
            method: Method::Interval,
            reads: Reads::NONE,
        }))
    }

    /// Records `cert` as the draft `edge`'s accuracy ([`stated_record`]).
    fn record_cert(&mut self, edge: EdgeId, cert: Cert) -> Result<(), BooleanError> {
        let r = stated_record(cert)?;
        let g = self
            .draft
            .edge_mut(edge)
            .ok_or(BooleanError::Defect(BooleanDefect::Draft))?;
        g.accuracy = Some(r);
        Ok(())
    }

    /// How far the draft's `edge` may stand off `operand`'s face `f`: the coincidence of the two
    /// ([`met`]), and beside an end at a merged point what the curve ends off its vertex by.
    ///
    /// PF10078: an end at a merged point is on `f` by its vertex, which stands within the
    /// coincidence of it, and the curve may end off that vertex by its own error: the edge then
    /// stands off `f` by the two together. So the curve's distance from the vertex counts there
    /// where it is more than the gap the vertices record; a merge's gap within the zone is not
    /// recorded, and an edge ending at such a vertex was refused where one ending at a wider merge
    /// was not. (Two bores of radius 4 crossing `1e-5` off, where two of radius 9 meet: the corner
    /// `9.0e-6` off the last bore's wall, the traced curve ending `1.8e-6` off the corner, `1.08e-5`
    /// off the wall; how far it ends off it depends on where the bores' seams lie.)
    ///
    /// # Errors
    ///
    /// As [`met`].
    fn allowed(
        &self,
        edge: EdgeId,
        operand: scx_brep::Operand,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Allowed, BooleanError> {
        let zone = self.doc.resolution().zone().mm();
        let gap = ends_gap(&self.draft, [edge]);
        let off = off_merged_ends(&self.draft, &self.merged, edge, zone);
        Ok(Allowed {
            within: met(self.ops, &self.draft, edge, (operand, f), budget, stop)?,
            ends: off.map(|off| if off > gap { round_up(off - gap) } else { 0.0 }),
            raised: self.off_raised.contains(&edge),
        })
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
            let r = Recorded::measured(Length::from_mm(reach(u.bound.as_deref()) + apart))?;
            Some(Arc::new(Recorded { basis, ..r }))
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
        at: &Curve2,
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
        let r = Recorded::measured(Length::from_mm(reach(u.bound.as_deref()) + apart))?;
        Some(Given {
            edge: p.edge,
            sense,
            pcurve: row.pcurve,
            interval,
            bound: Some(Arc::new(Recorded { basis, ..r })),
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
        let r = Recorded::measured(Length::from_mm(reach + row.apart))?;
        Some(Given {
            edge: p.edge,
            sense: Sense::Forward,
            pcurve: row.pcurve,
            interval: t,
            bound: Some(Arc::new(Recorded { basis, ..r })),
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
            let reach = self
                .ops
                .coincidence(recorded(ep.accuracy()), recorded(eq.accuracy()));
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

    /// Makes what a piece of an operand's edge states hold on each face of the other edges it stands
    /// for, and on each face it cuts (row PF8592): a record is of the walls its own operand gave the
    /// edge, and another face may stand up to the coincidence from it. Before any face is written, so
    /// the uses read it.
    // perf: one gap search ([`standing::restate`]) for each such face of an edge that states a length.
    fn restate(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), BooleanError> {
        let ops = self.ops;
        let zone = self.doc.resolution().zone().mm();
        let mut own: BTreeSet<EdgeId> = BTreeSet::new();
        let mut on: BTreeSet<(EdgeId, Side, FaceId)> = BTreeSet::new();
        for (&(side, e), pieces) in &self.edges {
            for p in pieces {
                if p.shared {
                    let fins = ops
                        .of(side)
                        .edge(e)
                        .into_iter()
                        .flat_map(scx_brep::Edge::fins);
                    on.extend(fins.map(|x| (p.edge, side, x.face)));
                } else {
                    own.insert(p.edge);
                }
            }
        }
        for (&(side, f), cuts) in &self.cut {
            on.extend(
                cuts.iter()
                    .filter(|e| own.contains(e))
                    .map(|&e| (e, side, f)),
            );
        }
        for (e, side, f) in on {
            if let Some(face) = ops.of(side).face(f) {
                standing::restate(&mut self.draft, e, face.surface(), zone, budget, stop)?;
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

    /// Records at a vertex how far a made edge's curve ends from it, where that is past what the
    /// vertex states (the resolution where it states nothing): the vertex is the merged point
    /// standing for the curve's end there, and its ball covers every edge end the merge moves
    /// (09 §3, merged points), `Measured`. The edge keeps its own record: raised to the gap, its
    /// tube would cover the end only by a raise of a constructed edge (09 §6), and every gap the
    /// check reads against it would be excused by that width (`PF3406`: a rod's wall section
    /// ending `1.25e-4` below a thread's rim touch recorded `1.25e-4` on a `7e-6` section, and
    /// passed). Each vertex takes the widest gap of the edges ending at it, every one read
    /// against the record the vertex came with, whichever edge is read first. A debt the vertex
    /// carries stays on it ([`scx_brep::op::rewrite`]).
    ///
    /// The vertex's record is read as stated, and alone: finish and the body check allow an end
    /// the vertex's reach and the edge's together, each at least the resolution, which bounds
    /// what a valid body may hold and records nothing. An end between the two passed both unsaid
    /// (`PF7510`: 1.25e-5 off a vertex with no record; `PF7514`: 4.6e-6 off one stating less than
    /// 2.1e-6). Only an end past what finish allows (an oblique cut, the pin's crossing region,
    /// held no farther than the capture distance) removes a region: the build records that
    /// vertex's disc removed, with a warning ([`Imprint::reached`]).
    ///
    /// Its work is two curve points per made edge, and an enclosure of each.
    fn reach(&mut self) -> Result<(), BooleanError> {
        let zone = self.doc.resolution().zone().mm();
        let mut made = core::mem::take(&mut self.made);
        made.sort_unstable();
        made.dedup();
        self.reached = ends_off::widen(&mut self.draft, &made, zone)?;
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
    /// Takes out of a face's loop `l` each corner sliver folded into a spur (`PF4177`): two
    /// uses next to each other, of two different operand edges, whose pieces were both
    /// written as one draft edge (each lies along the same edge of the other operand), so
    /// the loop runs out along that edge and straight back. The face's corner between the two
    /// edges is a sliver whose sides stand within the resolution of each other all along: a
    /// triangle 800 wide and 1.5 high swept by sides round a bend, its base corners 0.0037
    /// rad sharp, where a leg's end plane cuts the base 1.3e-3 from the run's corner and the
    /// side stands 4.7e-6 off the base there. Kept, the walk round the face takes the spur
    /// for a lens and the other half-edge twice (`Defect(Trace)`). Under the resolution it
    /// is gone (Brett 12-12): both uses leave the loop, and the sliver is recorded removed
    /// with a warning ([`Imprint::spurs`]). For two straight pieces, whose
    /// distance apart is linear along each, the widest is at an end: the sliver's width
    /// is the most an end of one stands off the other's line, its area at most the longer
    /// piece's length times that width. Any other two, in a face [`FaceFace::helped`] names, have to be proved nearer than the resolution
    /// all along ([`all_near`], PF13477), and the area is bounded by a piece's length ([`Self::curved_sliver`]). A pair as wide as the
    /// resolution or wider is left as it is. Returns whether it took any out.
    // perf: one pass over the loop's uses for each pair folded and one more, and for a pair two line
    // readings or a nearness proof.
    fn fold_spurs(
        &mut self,
        (side, face): (Side, FaceId),
        l: &mut Vec<(Piece, Sense, &EdgeUse)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let zone = self.doc.resolution().zone().mm();
        let mut taken = false;
        let curved = self.helped.contains(&(side, face));
        let mut walk = crate::passing_edge::Walk::default();
        while l.len() >= 4 {
            let n = l.len();
            if curved {
                walk.on(n, budget, stop)?;
            }
            let mut found = None;
            for i in 0..n {
                let j = (i + 1) % n;
                let (Some((a, sa, ua)), Some((b, sb, ub))) = (l.get(i), l.get(j)) else {
                    continue;
                };
                if a.edge != b.edge || sa == sb || ua.edge == ub.edge {
                    continue;
                }
                let (Some(ta), Some(tb)) = (a.t, b.t) else {
                    continue;
                };
                let (a, b) = ((ua.edge, ta), (ub.edge, tb));
                let sliver = match self.sliver(side, a, b) {
                    Some(s) => Some(s),
                    None if curved => self.curved_sliver(side, a, b, zone, budget, stop)?,
                    None => None,
                };
                if let Some((width, length)) = sliver.filter(|&(width, _)| width < zone) {
                    found = Some((i, j, width, length));
                    break;
                }
            }
            let Some((i, j, width, length)) = found else {
                break;
            };
            let Some(ends) = l
                .get(i)
                .and_then(|x| self.draft.edge(x.0.edge))
                .map(|e| e.geometry().ends)
            else {
                break;
            };
            for k in [i.max(j), i.min(j)] {
                l.remove(k);
            }
            self.spurs.push((ends, length * width, width));
            taken = true;
        }
        Ok(taken)
    }

    /// For two pieces of `side`'s edges that are not both lines: a bound on how far the one stands off
    /// the other, below `zone`, and a length whose product with it bounds the sliver's area. All within a
    /// width `w` of a plane curve `L` long has an area of `2 L w + pi w^2` at most, and a sliver whose sides
    /// are that near each other lies in there, where the piece does not come back to within `2 w` of itself.
    /// Its face is read as plane over it. `None` where the nearness
    /// is not proved.
    fn curved_sliver(
        &self,
        side: Side,
        (ea, ta): (EdgeId, Extent1d),
        (eb, tb): (EdgeId, Extent1d),
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(f64, f64)>, BooleanError> {
        let (Some(a), Some(b)) = (self.curve_of(side, ea), self.curve_of(side, eb)) else {
            return Ok(None);
        };
        stop.check()?;
        budget.charge(1)?;
        // exactly the resolution stays
        let under = zone.next_down();
        let failed = |e| crate::faceface::curve_failed(e, eb, side);
        let Some(width) = all_near((a, ta), (b, tb), under, budget, stop).map_err(failed)? else {
            return Ok(None);
        };
        let long = a
            .length_up_to(ta, f64::MAX, zone, budget, stop)
            .map_err(failed)?;
        // the last factor is for the rounding
        let bound = |l: f64| (2.0 * l + core::f64::consts::PI * width) * (1.0 + 8.0 * f64::EPSILON);
        Ok(long.map(|long| (width, bound(long.upper))))
    }

    /// For two straight pieces of `side`'s edges (each an edge and its parameters over the
    /// piece): the most an end of one stands off the other's line, and the longer one's
    /// length. `None` where either is no line.
    fn sliver(
        &self,
        side: Side,
        a: (EdgeId, Extent1d),
        b: (EdgeId, Extent1d),
    ) -> Option<(f64, f64)> {
        let ends = |(e, t): (EdgeId, Extent1d)| match self.ops.of(side).edge(e)?.shape() {
            EdgeShape::Curve {
                curve: Curve::Line(line),
                ..
            } => Some([line.point(t.min()), line.point(t.max())]),
            _ => None,
        };
        let (pa, pb) = (ends(a)?, ends(b)?);
        let off = |p: Point3, [q0, q1]: [Point3; 2]| {
            let d = (q1 - q0).normalized()?.as_vec();
            let v = p - q0;
            Some((v - d * v.dot(d)).length())
        };
        let mut width: f64 = 0.0;
        for p in pa {
            width = width.max(off(p, pb)?);
        }
        for p in pb {
            width = width.max(off(p, pa)?);
        }
        let length = pa[0].distance(pa[1]).max(pb[0].distance(pb[1]));
        Some((width, length))
    }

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
    /// beside one there is not yet settled. The refusal holds the defect ([`at_nurbs`]). Runs
    /// on the error path only.
    fn on_rim(
        &self,
        e: BooleanError,
        side: Side,
        f: FaceId,
        rec: &FaceRecord,
        cuts: &[EdgeId],
    ) -> BooleanError {
        let BooleanError::Defect(
            defect @ (BooleanDefect::Trace { .. } | BooleanDefect::Loops { .. }),
        ) = e
        else {
            return e;
        };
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
        let refuse = |at| at_nurbs(operand, at, defect);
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
        let mut cut = !cuts.is_empty();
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
                cut |= ps.len() > 1;
                changed |= ps.len() > 1 || ps.iter().any(|(p, _)| p.edge != u.edge);
                shared |= ps.iter().any(|(p, _)| p.shared);
                out.extend(ps.into_iter().map(|(p, s)| (p, s, u)));
            }
            changed |= self.fold_spurs((side, f), &mut out, budget, stop)?;
            loops.push(out);
        }
        if cuts.is_empty() && !changed {
            self.pieces.insert((side, f), vec![f]);
            return Ok(());
        }
        if cut && side == Side::B {
            self.cut_b.insert(f);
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
        let mut written: Vec<(Vec<LoopRecord>, bool)> = if cuts.is_empty() && pinches.is_empty() {
            let lr = if shared {
                let seq: Vec<Vec<(EdgeId, Sense)>> = loops
                    .iter()
                    .map(|l| l.iter().map(|(p, s, _)| (p.edge, *s)).collect())
                    .collect();
                let proofs = self.fit_proofs(operand, f);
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
                let uses = lr.iter().flat_map(|l| &l.uses);
                self.record_left((operand, f), uses, &fitted, view.surface(), budget, stop)?;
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
            // Collapsed edges on two sides of the chart at one vertex (a horn torus's pole): the
            // loop's use of the vertex is not named by the vertex alone. On one side they are
            // passes of one pole (a ball cut through its pole, its seam between the two:
            // PF7889), and each cycle takes the pass its own uses stand beside ([`Poles::pass`]).
            let poles = Poles::of(view.surface(), &loops).ok_or(BooleanError::Unsupported(
                BooleanUnsupported::HornPole { operand, face: f },
            ))?;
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
            given.retain(|g| poles.vertex(g.edge).is_none_or(|v| !cut_at.contains(&v)));
            let ends = |e: EdgeId, s: Sense| {
                let g = self.geometry(e)?;
                Some([g.start(s), g.end(s)])
            };
            let mut kept = kept_holes(
                view.surface(),
                &loops,
                ends,
                &cut_at,
                &pinches,
                budget,
                stop,
            )?;
            // A loop starts at a pinch where it has one: started elsewhere, at a vertex the loop
            // passes twice itself (two bores' rims touching inside, the wider one's seam on the
            // touch line), the walk is back at its start with pinches still open, and
            // [`pinched_cycles`] leaves them unsplit.
            let mut boundary = Boundary {
                uses: Vec::new(),
                of: Vec::new(),
                kept: Vec::new(),
            };
            for (i, l) in loops.iter().enumerate() {
                if let Some(l) = kept.remove(&i) {
                    boundary.kept.push((i, l));
                    continue;
                }
                let mut uses: Vec<(EdgeId, Sense)> = l
                    .iter()
                    .filter(|(p, _, _)| p.t.is_some())
                    .map(|(p, s, _)| (p.edge, *s))
                    .collect();
                if let Some(k) = uses.iter().position(|&(e, s)| {
                    self.geometry(e)
                        .is_some_and(|g| pinches.contains(&g.start(s)))
                }) {
                    uses.rotate_left(k);
                }
                boundary.of.resize(boundary.uses.len() + uses.len(), i);
                boundary.uses.extend(uses);
            }
            self.trace(
                view.surface(),
                boundary,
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
        // A boundary piece owes what its use did, on any surface: only on a net or a procedural
        // face is that use's record given to the writer above (row PF8524).
        let was: Vec<_> = (loops.iter().flatten())
            .filter_map(|(p, s, u)| Some((p.edge, *s, u.bound.clone()?)))
            .collect();
        for (made, _) in &mut written {
            carry_debts(&was, made);
        }
        let surface = view.surface().clone();
        // A piece of `b`'s face keeps the box that face was made over, as the draft's finish keeps it
        // for `a`'s (row PF12617): a pipe's bend united into a plate keeps its whole tube. A cut face
        // that keeps none is read once its pieces are selected ([`Imprint::cut_b`]).
        let made = match side {
            Side::A => None,
            Side::B => rec.made_box(),
        };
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
                    .add_face(FaceRecord::new(surface.clone(), sides, lr).made_on(made))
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

    /// Refuses a crossing of two faces that both were traced without ([`Dangling::Refused`]). The
    /// operands' edges are read only where one was.
    fn none_lost(&self) -> Result<(), BooleanError> {
        let gone = |e: &EdgeId| {
            Side::BOTH
                .iter()
                .all(|s| self.dropped.contains(&(*e, s.operand())))
        };
        let mut lost = self.dropped.iter().map(|(e, _)| e).filter(|e| gone(e));
        let Some(&faces) = lost.find_map(|e| self.crossings.get(e)) else {
            return Ok(());
        };
        let free = |b: &scx_brep::Brep| {
            b.edges()
                .any(|e| e.fins().len() == 1 && matches!(e.shape(), EdgeShape::Curve { .. }))
        };
        if free(self.ops.a) || free(self.ops.b) {
            return Ok(());
        }
        Err(BooleanError::Unsupported(BooleanUnsupported::OpenSection {
            faces,
        }))
    }

    /// Raises the record of each section of a net read as the plane, cylinder or torus it is
    /// ([`crate::reading`]) to how far the section stands off the net itself (row PF8605). The
    /// reading's bound is of the surface read, which runs on past the net's rim. A section ends at
    /// its merged points, and one of those may stand past the rim by up to the coincidence: the
    /// curve there is that far from the face's surface, though it lies on the plane read. By the
    /// reading alone a line `3.4e-6` past a rim stated `2e-13`.
    ///
    /// The record is of the distance to the whole of each net, over its own domain. That is less than is
    /// said of a face's part of it: nothing of its trims, a hole, or which sheet is near.
    ///
    /// The uses' own certified bounds on the net prove the record where they are within it and the
    /// use's image is proved to stay on the net ([`certified_on`]).
    /// Elsewhere, of a net read as a plane, the outline of its box tells how far the curve is from it
    /// ([`Outline::within`]); on any other, and near a bowed side, the curve's gap from the net is
    /// searched ([`off_net`]). A certified [`Claim::CurveOnSurfaces`] is raised, and a distance from
    /// each face kept beside the debt of the crossing ([`Shift::EachFace`]), which it goes on owing.
    /// One neither the search nor a use bounds states no figure and owes it ([`Owed::NetGap`]), as
    /// [`crossing_within`]'s.
    // perf: PF8605: a pass over the uses of the faces read, and for each section whose use there
    // states no bound, or more than the section does, a look at the net's outline or one gap search a
    // net ([`RIM_GAP`]).
    fn past_rims(&mut self, ff: &FaceFace, stop: &Stop) -> Result<(), BooleanError> {
        let mut raised: Vec<(EdgeId, Basis, Option<f64>)> = Vec::new();
        let mut outlines: BTreeMap<(Side, FaceId), Option<Outline>> = BTreeMap::new();
        for (s, &e) in ff.sections.iter().zip(&self.sections) {
            let Some((walls, gaps)) = ff.readings.get(&s.faces) else {
                continue;
            };
            let Some(g) = self.draft.edge(e) else {
                continue;
            };
            let (Some(record), Some(EdgeShape::Curve { curve, interval })) =
                (g.accuracy(), g.shape())
            else {
                continue;
            };
            let basis = record.basis;
            let read = match basis {
                Basis::Certified(c) => c.claim == Claim::CurveOnSurfaces,
                Basis::Sampled { owed } => owed == Owed::NetGap,
                Basis::Several(d) => d.debts().sampled().any(|owed| owed == Owed::NetGap),
                Basis::Measured
                | Basis::Unproven(_)
                | Basis::Stated
                | Basis::Deferred { .. }
                | Basis::Decided { .. } => false,
            };
            if !read || record.stated().is_none() {
                continue;
            }
            let had = record.acc.length().mm();
            let zone = self.doc.resolution().zone().mm();
            let mut most = Some(had);
            for (k, (side, face)) in Side::BOTH.into_iter().zip(s.faces).enumerate() {
                let Some(f) = self.ops.of(side).face(face) else {
                    continue;
                };
                if !matches!(f.surface(), Surface::Nurbs(_)) {
                    continue;
                }
                let own = self.use_bound(side, face, e, f.surface());
                let Some(own) = own.filter(|&own| own > had) else {
                    continue;
                };
                let outline = outlines.entry((side, face)).or_insert_with(|| {
                    let (Surface::Plane(p), &gap) = walls.get(k).zip(gaps.get(k))? else {
                        return None;
                    };
                    self.outline(side, face, p, gap, zone)
                });
                let over = outline
                    .as_ref()
                    .and_then(|o| o.within(curve, interval, stop));
                let far = if let Some(d) = over {
                    Some(own.min(d))
                } else {
                    let budget = &mut Budget::new(RIM_GAP);
                    off_net(
                        (curve, interval),
                        f.surface(),
                        [had, own, zone],
                        budget,
                        stop,
                    )?
                };
                most = most.zip(far).map(|(m, d)| m.max(d));
            }
            if most != Some(had) {
                raised.push((e, basis, most));
            }
        }
        for (e, basis, most) in raised {
            let record = net_record(basis, most)?;
            if let Some(g) = self.draft.edge_mut(e) {
                g.accuracy = Some(record);
            }
        }
        Ok(())
    }

    /// The outline of `face`'s net on `plane`, which it is read as within `gap`, its curved sides
    /// drawn to `zone`.
    fn outline(
        &self,
        side: Side,
        face: FaceId,
        plane: &Plane,
        gap: f64,
        zone: f64,
    ) -> Option<Outline> {
        let view = face_surface(self.ops.of(side), face).ok()?;
        let Surface::Nurbs(net) = view.surface() else {
            return None;
        };
        Outline::new(net, &view.box_read().ok()?, plane, gap, zone)
    }

    /// The largest bound the uses of `edge` on `side`'s `face` prove of its distance from `net`, the
    /// face's surface ([`certified_on`]); `None` where the face's pieces do not use it.
    fn use_bound(&self, side: Side, face: FaceId, edge: EdgeId, net: &Surface) -> Option<f64> {
        let pieces = self.pieces.get(&(side, face))?;
        pieces
            .iter()
            .filter_map(|&f| self.draft.face(f))
            .flat_map(scx_brep::Face::uses)
            .filter(|u| u.record().edge == edge)
            .map(|u| certified_on(u.record(), net))
            .reduce(f64::max)
    }

    /// The pieces of a face on `surface` whose boundary runs through `boundary`'s uses
    /// (the first the face's first) and whose cuts are `cuts`, each with whether it holds
    /// the first boundary use. The loops `boundary` keeps are holes as they are, in the order the
    /// face has them among the traced ones.
    #[expect(clippy::too_many_arguments, reason = "the face's read-only context")]
    fn trace(
        &mut self,
        surface: &Surface,
        boundary: Boundary,
        cuts: &[EdgeId],
        pinches: &BTreeSet<VertexId>,
        poles: &Poles,
        given: &[Given],
        operand: scx_brep::Operand,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<(Vec<LoopRecord>, bool)>, BooleanError> {
        let trace_err = || BooleanError::Defect(BooleanDefect::Trace { operand, face: f });
        let Boundary { uses, of, kept } = boundary;
        let boundary = uses.as_slice();
        // Cuts that dangle (an end no other half-edge reaches) bound nothing: dropped, or on
        // `a`'s faces kept as slits where asked ([`Dangling::Slits`]): the walk turns back at
        // a dangling end (its twin, the only half-edge leaving there: [`next`]), so the
        // cycle runs out along the slit and back.
        let mut live: Vec<EdgeId> = cuts
            .iter()
            .copied()
            .filter(|c| !boundary.iter().any(|(e, _)| e == c))
            .collect();
        let slits = self.dangling == Dangling::Slits && operand == Side::A.operand();
        if !slits {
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
                let held = |c: &EdgeId| {
                    self.geometry(*c).is_some_and(|g| {
                        g.ends
                            .iter()
                            .all(|v| degree.get(v).copied().unwrap_or(0) > 1)
                    })
                };
                let (kept, open): (Vec<EdgeId>, Vec<EdgeId>) = live.iter().partition(|&c| held(c));
                if open.is_empty() {
                    break;
                }
                self.dropped.extend(open.into_iter().map(|e| (e, operand)));
                live = kept;
            }
        }
        let mut halves = Vec::with_capacity(boundary.len() + 2 * live.len());
        for &(e, s) in boundary {
            let role = if boundary.iter().filter(|(x, _)| *x == e).count() > 1 {
                Role::Seam
            } else {
                Role::Rim
            };
            halves.push(self.half(e, s, role).ok_or_else(trace_err)?);
        }
        for &c in &live {
            for s in [Sense::Forward, Sense::Reversed] {
                halves.push(self.half(c, s, Role::Cut).ok_or_else(trace_err)?);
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
        // Each cycle in uv: its uses (a pole it passes gets the face's collapsed edge
        // there, one it has already a new one: [`pole_use`]).
        let mut seqs: Vec<Vec<(EdgeId, Sense)>> = Vec::with_capacity(cycles.len());
        for cycle in &cycles {
            let mut uses = Vec::with_capacity(cycle.len() + 1);
            let mut passed = BTreeSet::new();
            let after = cycle.iter().cycle().skip(1);
            for (&h, &next) in cycle.iter().zip(after) {
                let x = halves.get(h).ok_or_else(trace_err)?;
                let y = halves.get(next).ok_or_else(trace_err)?;
                uses.push((x.edge, x.sense));
                let pass = poles.pass(x.to, (x.edge, x.sense), (y.edge, y.sense));
                if let Some((edge, sense)) = pass {
                    uses.push((pole_use(&mut self.draft, &mut passed, edge, sense)?, sense));
                }
            }
            seqs.push(uses);
        }
        let alone = self.written_alone(surface, &seqs, given, (operand, f), budget, stop)?;
        // Each cycle alone as a face: whether it runs counter-clockwise (a piece) or
        // clockwise (a hole), proved by the certified signed area (EC2: a sampled polygon's
        // area turns where a chord's sag outweighs a thin loop's area), and the point test
        // of a piece, filled on first read.
        let sides = [ShellId::from_raw(0); 2]; // unread by the area and the uv test
        // Each ring by the loop it starts on, a cut's own last. The traced ones run in the loops'
        // order, those of one loop in the order they were split in, which stands.
        let mut placed: Vec<(usize, Ring)> = Vec::with_capacity(alone.len() + kept.len());
        for (lr, cycle) in alone.into_iter().zip(&cycles) {
            let start = *cycle.first().ok_or_else(trace_err)?;
            let place = of.get(start).copied().unwrap_or(usize::MAX);
            let rec = FaceRecord::new(surface.clone(), sides, vec![lr.record().clone()]);
            // A slit (PF3945): a cycle that runs out along its edges and back, each edge used
            // both ways (a tangent contact kept inside a piece, `build::slit`, BO31b),
            // bounds no area, so no sign shows. It is no piece: it goes into the piece it
            // lies in, as a hole does, and stays a slit there.
            let outer = if is_slit(lr.record()) {
                false
            } else {
                rec.is_bounded_region().ok_or(BooleanError::Unsupported(
                    BooleanUnsupported::LoopSense { operand, face: f },
                ))?
            };
            placed.push((place, (lr, outer, rec)));
        }
        for (i, l) in kept {
            let rec = FaceRecord::new(surface.clone(), sides, vec![l.record().clone()]);
            placed.push((i, (l, false, rec)));
        }
        placed.sort_by_key(|(place, _)| *place);
        let rings: Vec<Ring> = placed.into_iter().map(|(_, ring)| ring).collect();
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
        // Many holes in one face would test every hole against every piece.
        // Index only for repeated searches. A periodic face or a missing box
        // keeps the full scan, as does a hole with no finite first probe.
        let index = if holes.len() > 1 && rings.len() - holes.len() > 1 {
            let pieces: Vec<_> = holes.keys().copied().collect();
            pieces
                .iter()
                .map(|&i| rings.get(i)?.2.containment_box())
                .collect::<Option<Vec<_>>>()
                .map(|boxes| (pieces, BoxTree::new(&boxes)))
        } else {
            None
        };
        let mut space = Overlaps::new();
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
            let mut consider = |j: usize| -> Result<(), BooleanError> {
                let (piece, _, rec) = rings.get(j).ok_or_else(trace_err)?;
                // A piece along the hole's own edges (a cut's other side) lies beside it,
                // never around it.
                if piece.record().uses.iter().any(|u| edges.contains(&u.edge)) {
                    return Ok(());
                }
                if side_of(rec, &on).ok_or_else(trace_err)? == UvSide::Inside {
                    around.push(j);
                }
                Ok(())
            };
            // Strictly outside the box, the first point alone settles side_of.
            // Keep touching boxes and test the candidates in the original order.
            let probe = on.first().copied().and_then(Extent2d::from_point);
            if let Some(((pieces, tree), p)) = index.as_ref().zip(probe) {
                for &k in tree.overlapping_in(&p, 0.0, &mut space) {
                    consider(*pieces.get(k).ok_or_else(trace_err)?)?;
                }
            } else {
                for &j in holes.keys() {
                    consider(j)?;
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
            // Each cycle was written alone above; the piece's loops are those, placed. A hole kept as
            // it is that cannot be moved beside its piece with a proof is written now, as it is
            // where a cut reaches it.
            let first = take(outer)?;
            let mut holes = Vec::with_capacity(inner.len());
            for i in inner {
                let hole = match take(i)?.beside(surface, &first) {
                    Ok(l) => l,
                    Err(l) => {
                        let run = l.record().uses.iter().map(|u| (u.edge, u.sense)).collect();
                        let mut again =
                            self.written_alone(surface, &[run], given, (operand, f), budget, stop)?;
                        again.pop().ok_or_else(trace_err)?
                    }
                };
                holes.push(hole);
            }
            let seq = core::iter::once(first).chain(holes).collect();
            let lr =
                scx_brep::pcurve::placed(surface, seq).map_err(|e| loops_error(&e, operand, f))?;
            pieces.push((lr, keeps));
        }
        Ok(pieces)
    }

    /// The cycles `seqs` of `operand`'s face `f`, each written alone, a cut with no exact pcurve
    /// fitted once for both of its cycles (BO24).
    fn written_alone(
        &mut self,
        surface: &Surface,
        seqs: &[Vec<(EdgeId, Sense)>],
        given: &[Given],
        (operand, f): (scx_brep::Operand, FaceId),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<ExactLoop>, BooleanError> {
        let proofs = self.fit_proofs(operand, f);
        let (alone, fitted) =
            self.write_loops(surface, operand, f, budget, stop, |d, doc, budget| {
                d.fitted_loops_alone(surface, seqs, given, doc, proofs, budget, stop)
            })?;
        certified(&fitted, operand, f)?;
        let uses = alone.iter().flat_map(|l| &l.record().uses);
        self.record_left((operand, f), uses, &fitted, surface, budget, stop)?;
        Ok(alone)
    }

    /// The cycles of `halves`, walked from each unused one by the turn at each vertex
    /// ([`next`], or [`fan_next`] where the surface has no normal); `None` where a walk does
    /// not close.
    #[expect(clippy::too_many_arguments, reason = "the face's read-only context")]
    fn walked_cycles(
        &self,
        surface: &Surface,
        halves: &[Half],
        poles: &Poles,
        operand: scx_brep::Operand,
        f: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Vec<usize>>>, BooleanError> {
        let mut out: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
        for (i, h) in halves.iter().enumerate() {
            out.entry(h.from).or_default().push(i);
        }
        let foot = |q: Point3, budget: &mut Budget| -> Result<Point2, BooleanError> {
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
        // On a crease of the surface, the direction every side of it faces ([`Creases`]).
        let mut creases = Creases::of(surface);
        let zone = self.doc.resolution().zone().mm();
        let mut normals: BTreeMap<VertexId, Vec3> = BTreeMap::new();
        let mut fans: BTreeMap<VertexId, Fan> = BTreeMap::new();
        for (&v, leaving) in &out {
            let p = self
                .draft
                .vertex(v)
                .ok_or(BooleanError::Defect(BooleanDefect::Draft))?
                .point();
            let at = foot(p, budget)?;
            // At a pole of the face, only a normal proved over the whole pole line (a
            // sphere's) orders the half-edges: the foot of a cone's apex has the normal along
            // one generator.
            let pole = poles.stands_at(v);
            let n = if pole {
                pole_normal(surface, p)
            } else {
                match creases.seen(&Stand { p, at, zone }, &mut |units| {
                    stop.check()?;
                    Ok(budget.charge(units)?)
                })? {
                    Seen::Smooth => surface
                        .normal(at, [Approach::Above; 2])
                        .map(UnitVec3::as_vec),
                    Seen::Along(n) => Some(n),
                    Seen::Untold => None,
                }
            };
            if let Some(n) = n {
                normals.insert(v, n);
                continue;
            }
            let first = leaving.first().and_then(|&h| halves.get(h));
            let off = first.map(|h| foot(p + h.out_chord, budget)).transpose()?;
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
                let tan = fan.place(foot(fan.point + dir * chord.length(), budget)?);
                *slot = Some([tan, fan.place(foot(fan.point + chord, budget)?)]);
            }
        }
        // The cycles.
        let plane = matches!(surface, Surface::Plane(_));
        // A plane's normal, the same everywhere: a line on the face then bounds the plane
        // through it square to the face ([`Build::lens_apart`]).
        let flat = match surface {
            Surface::Plane(p) => Some(p.frame().z().as_vec()),
            _ => None,
        };
        let apart = self.lenses_apart(halves, &normals, zone, stop)?;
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
                    (Some(&n), _) => next(
                        halves,
                        h,
                        cand,
                        n,
                        zone,
                        &|x, out, d, within| self.chord_at(x, out, d, within),
                        &|p, q| {
                            apart.contains(&if p < q { [p, q] } else { [q, p] })
                                || self.crevice_walls(p, q)
                        },
                        &|x, r, tied| {
                            let closing = self.closing_side(x, r);
                            let apart = || self.lens_apart(x, r, flat, zone);
                            closing.or_else(|| tied.then(apart).flatten())
                        },
                        &|x, r| !plane && self.crosses_once(x, r, zone),
                        &|x, r, n| {
                            if plane {
                                self.lines_lens(x, r, n)
                            } else {
                                None
                            }
                        },
                        &Close {
                            pay: &|looks, budget| {
                                stop.check()?;
                                Ok(budget.charge(looks)?)
                            },
                            step: &|x, out, s| self.step_at(x, out, s),
                            stands: &|x, r, out, budget| {
                                self.stands((surface, n), (x, r, out), zone, budget, stop)
                            },
                        },
                        budget,
                    )?,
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

    /// The pairs of edges among `halves` that bound a lens whose two sides never cross
    /// (`PF3671`, [`next`]'s lens rule), each pair ascending: they join the same two vertices,
    /// their own end points stand apart by more than the zone across each one's direction at
    /// both vertices (across, not only along), each on one side of the other at both (about
    /// each vertex's normal), and
    /// their curves are proved farther apart than the edges' reach ([`Curve::proved_apart`]). Each
    /// then keeps to that side of the other all along the lens, so the side their end points stand
    /// on at either vertex is the side they lie on beyond it: one order at both ends. Curves that
    /// only share no point keep no side: an edge lies off its face by up to its reach, and there
    /// one passes over the other without meeting it. A merge that
    /// joined two curves apart by more than the zone at both ends leaves such a pair
    /// (`TvcMountC`'s face 60: a section `3e-5` to `4.3e-5` beside a NURBS edge between the
    /// edge's two vertices, its direction a hair across the edge's at one end and not at the
    /// other). Two disjoint curves whose ends stand on opposite sides (one passes the other's
    /// end, as a short section past a corner does) are no lens, nor are curves that meet.
    // perf: added work (PF3671): per pair of edges joining the same two vertices in a traced
    // face (a lens; few), four dot products, and where the sides agree one disjointness proof,
    // which halves box pairs up to its own depth and piece limits.
    fn lenses_apart(
        &self,
        halves: &[Half],
        normals: &BTreeMap<VertexId, Vec3>,
        zone: f64,
        stop: &Stop,
    ) -> Result<BTreeSet<[EdgeId; 2]>, BooleanError> {
        // Each edge once, by its two vertices `[a, b]` ascending, as it runs from `a` to `b`:
        // its own point and direction leaving `a`, its point and direction arriving at `b`.
        let mut by_ends: BTreeMap<[VertexId; 2], Vec<Run>> = BTreeMap::new();
        for h in halves {
            let run = match h.from.cmp(&h.to) {
                core::cmp::Ordering::Less => Run {
                    edge: h.edge,
                    a: h.start,
                    leave: h.out,
                    b: h.end,
                    arrive: -h.back,
                },
                core::cmp::Ordering::Greater => Run {
                    edge: h.edge,
                    a: h.end,
                    leave: h.back,
                    b: h.start,
                    arrive: -h.out,
                },
                core::cmp::Ordering::Equal => continue,
            };
            let at = by_ends
                .entry([h.from.min(h.to), h.from.max(h.to)])
                .or_default();
            if !at.iter().any(|x| x.edge == h.edge) {
                at.push(run);
            }
        }
        let mut out = BTreeSet::new();
        for (&[a, b], hs) in by_ends.iter().filter(|(_, hs)| hs.len() > 1) {
            let (Some(&na), Some(&nb)) = (normals.get(&a), normals.get(&b)) else {
                continue;
            };
            for (i, p) in hs.iter().enumerate() {
                for q in hs.iter().skip(i + 1) {
                    // How far `q`'s own end point stands across `p` leaving `a` and arriving at
                    // `b`, about each vertex's normal.
                    let across = |n: Vec3, dir: Vec3, at: Point3, other: Point3| {
                        n.cross(dir)
                            .normalized()
                            .map(|c| (other - at).dot(c.as_vec()))
                    };
                    let (Some(ga), Some(gb)) = (
                        across(na, p.leave, p.a, q.a),
                        across(nb, p.arrive, p.b, q.b),
                    ) else {
                        continue;
                    };
                    if ga.abs() <= zone || gb.abs() <= zone || (ga > 0.0) != (gb > 0.0) {
                        continue;
                    }
                    // And `p`'s across `q`, on the other side: the ends stand apart across both
                    // directions, not along them. An arc and its chord meeting at a wide angle,
                    // their ends a merge apart along the chord, are no lens: across the arc's
                    // direction that offset reads as a side, across the chord's it does not
                    // (cap-review-8's cap rim and crossing line in `near_touch_tilt`).
                    let (Some(ha), Some(hb)) = (
                        across(na, q.leave, q.a, p.a),
                        across(nb, q.arrive, q.b, p.b),
                    ) else {
                        continue;
                    };
                    if ha.abs() <= zone
                        || hb.abs() <= zone
                        || (ha > 0.0) == (ga > 0.0)
                        || (hb > 0.0) == (gb > 0.0)
                    {
                        continue;
                    }
                    let (Some(gp), Some(gq)) = (self.geometry(p.edge), self.geometry(q.edge))
                    else {
                        continue;
                    };
                    let (
                        EdgeShape::Curve {
                            curve: cp,
                            interval: tp,
                        },
                        EdgeShape::Curve {
                            curve: cq,
                            interval: tq,
                        },
                    ) = (&gp.shape, &gq.shape)
                    else {
                        continue;
                    };
                    // A proof that fails otherwise proves nothing: no lens.
                    let held = |e| self.draft.edge(e).and_then(|e| recorded(e.accuracy()));
                    let reach = self.ops.coincidence(held(p.edge), held(q.edge));
                    let reach = Length::from_mm(reach);
                    let apart = match cp.proved_apart(*tp, cq, *tq, reach, stop) {
                        Ok(d) => d,
                        Err(CurveError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
                        Err(CurveError::Stopped) => return Err(BooleanError::Cancelled),
                        Err(_) => false,
                    };
                    if apart {
                        let (x, y) = (p.edge, q.edge);
                        out.insert(if x < y { [x, y] } else { [y, x] });
                    }
                }
            }
        }
        Ok(out)
    }

    /// The operand faces the draft edge `e` lies on: the faces a section or lying cut was
    /// made on, and the faces either side of the operand edges it is a piece of.
    fn lies_on(&self, e: EdgeId) -> Vec<(Side, FaceId)> {
        let mut on: Vec<(Side, FaceId)> = self
            .cut
            .iter()
            .filter(|(_, es)| es.contains(&e))
            .map(|(&k, _)| k)
            .collect();
        for (&(side, oe), ps) in &self.edges {
            if ps.iter().any(|p| p.edge == e)
                && let Some(edge) = self.ops.of(side).edge(oe)
            {
                on.extend(edge.fins().map(|x| (side, x.face)));
            }
        }
        on
    }

    /// Whether draft edges `p` and `q` are proved not to cross between two vertices they
    /// share ([`next`]'s lens rule, the 12-12 ruling on PF2995's tilt band): one lies on a
    /// face of one operand and the other on a face of the other operand, and stage 4
    /// answered that pair of faces by its opened mouth ([`FaceFace::opened`], [`crate::mouth`]),
    /// or, for two leaning cylinders a union keeps the lens of, by its two crossings
    /// ([`FaceFace::crossed`], PF4183).
    ///
    /// The proof. An opened pair is a tangent contact within the depth `(-zone, tol]`: the
    /// two surfaces meet only along their contact (a line, or a point) or, where they overlap,
    /// along the crossings either side of it, which `scx_ssi::analytic::opened` and the
    /// closed form behind it state. A point where `p` and `q` meet lies on both surfaces, so
    /// on one of those; there `p`, an edge of one face of the pair (or a section on it),
    /// meets the other face, which stage 3's interference finds as a merged point and the
    /// split cuts every piece at (`Build::split`, and stage 4's sections end at such points).
    /// So two pieces running between the same two vertices with no cut between them, one on
    /// each face of the pair, have no point in common between those vertices: they bound a
    /// lens, and either stays on one side of the other all along it. A crossed pair is the
    /// same: its surfaces meet only along the two crossings (the closed form's, the lens kept),
    /// and the proof reads on as above (PF4183: two cylinders leaning 1e-6 rad, the lens 6e-6
    /// deep at a rim and closing to a touch at the other, its two crossings and the lying seam
    /// between them leaving the rim's tangent point 8.7e-3 apart across their directions, which
    /// cross; read by the directions the walk took the lens's far crossing first in one frame
    /// and the near one in another, and the face's pieces wrapped, `Defect(Build)`).
    // perf: a scan of the face cuts and operand pieces per edge, only where `next` meets a
    // lens whose ends' offset and directions disagree (none in the corpora seen).
    fn crevice_walls(&self, p: EdgeId, q: EdgeId) -> bool {
        if self.opened.is_empty() && self.crossed.is_empty() {
            return false;
        }
        let proved =
            |pair: [FaceId; 2]| self.opened.contains(&pair) || self.crossed.contains(&pair);
        let (on_p, on_q) = (self.lies_on(p), self.lies_on(q));
        on_p.iter().any(|&(s, f)| {
            on_q.iter().any(|&(t, g)| match (s, t) {
                (Side::A, Side::B) => proved([f, g]),
                (Side::B, Side::A) => proved([g, f]),
                _ => false,
            })
        })
    }

    /// Whether the edges of `x` and `r`, leaving or reaching one vertex, are proved to share no point
    /// but that one: one is a conic and the other runs straight across the conic's plane, meets it within
    /// `zone` of the vertex and ends more than `zone` off it. It meets the plane once, so between the
    /// two there is no lens for [`lens_touch`] to read, whatever the conic's curvature: their
    /// directions order them (PF9275: a cone's seam and the ellipse a plane cuts beside the apex,
    /// whose radius is about the zone; the point where the curvatures have them meet again is on the
    /// cone's far side). `false` where rounding leaves it open. Asked on a curved face only: on a plane
    /// one a conic in another plane is no section of the face but lies near it, as a ball's seam along
    /// a wall does (PF8331), and meets the line again as the face sees them.
    ///
    /// The straight edge is read as it is stored, from its end at the vertex and by its own first
    /// derivative enclosed over all of it. A net is not read as a line: that is a promotion an
    /// operation may have turned off (docs/research/112), and the line's origin, at parameter zero, may be
    /// too far out to carry a height of the zone's size.
    // perf: one derivative enclosure and two points, where the curvatures alone read a touch.
    fn crosses_once(&self, x: &Half, r: &Half, zone: f64) -> bool {
        // the vertex itself: each curve's own point there may stand its own way off it
        let Some(at) = self.draft.vertex(x.from).map(scx_brep::Vertex::point) else {
            return false;
        };
        let once = |line: &EdgeGeom, conic: &EdgeGeom| {
            let EdgeShape::Curve { curve, interval } = &line.shape else {
                return None;
            };
            let EdgeShape::Curve { curve: conic, .. } = &conic.shape else {
                return None;
            };
            if !matches!(curve, Curve::Line(_) | Curve::Nurbs(_)) {
                return None;
            }
            let frame = match conic {
                Curve::Circle(c) => c.frame(),
                Curve::Ellipse(c) => c.frame(),
                Curve::Hyperbola(c) => c.frame(),
                Curve::Parabola(c) => c.frame(),
                _ => return None,
            };
            let over = |p: Point3| p.map(Ivl::from);
            let (o, n) = (over(frame.origin()), frame.z().as_vec().map(Ivl::from));
            // the conic's own points stand off its plane by their rounding
            let slack = crate::guard::coordinate_rounding(at.distance(frame.origin()));
            let height = |p: Point3<Ivl>| (p - o).dot(n) + Ivl::new(-slack, slack);

            let [lo, hi] = [interval.min(), interval.max()];
            let off = |t: f64| curve.point(t).distance(at);
            let (near, far) = if off(lo) <= off(hi) {
                (lo, hi)
            } else {
                (hi, lo)
            };
            let [first] = curve.enclose_derivs_over::<1>(Ivl::new(lo, hi)).d;
            let rate = first.dot(n);
            // no farther than this off the straight line it starts along
            let wide = first.map(|c| (Ivl::from(c.hi) - Ivl::from(c.lo)).mag());
            let long = Ivl::from(hi) - Ivl::from(lo);
            let bent = (wide.map(Ivl::from).norm() * long).hi;
            if rate.mig() <= 0.0 || bent > 0.5 * zone {
                return None;
            }

            let from = curve.point_over(Ivl::from(near));
            let hit = from + first * (-height(from) / rate);
            let past = height(curve.point_over(Ivl::from(far))).mig() > zone;
            Some(past && (hit - over(at)).norm().hi <= zone)
        };
        let Some((gx, gr)) = self.geometry(x.edge).zip(self.geometry(r.edge)) else {
            return false;
        };
        once(gx, gr).or_else(|| once(gr, gx)).unwrap_or(false)
    }

    /// Where the half-edges `x` and `r` join the same two vertices along two edges (the two
    /// bound a lens) and one of the two is proved wholly off the plane the other lies in,
    /// reaching past the zone there, so that they cannot meet between their ends (a rim past
    /// a plane band, PF3331: its ends on the band's end lines, within rounding of the zone off
    /// the other face's plane, its middle past it):
    /// `x`'s point and `r`'s at their middles, from `x`'s start, where [`next`] reads the lens's
    /// side. The plane is a circle's or an ellipse's own (exact); the height a line's or an
    /// arc's ([`crate::guard::plane_heights`], exact, with its rounding). `None` otherwise.
    // perf: two closed-form height reads per lens tie at a vertex.
    fn lens_apart(&self, x: &Half, r: &Half, flat: Option<Vec3>, zone: f64) -> Middles {
        let ends = |h: &Half| (h.from.min(h.to), h.from.max(h.to));
        if x.from == x.to || ends(x) != ends(r) || x.edge == r.edge {
            return None;
        }
        let (gx, gr) = (self.geometry(x.edge)?, self.geometry(r.edge)?);
        // A plane holding the curve: a conic's own; on a plane face, a line's square to the
        // face (PF4075: a weld's arc beside a block's edge, in a plane `gap` off the face,
        // proved wholly to one side of the edge's within the face).
        let plane = |g: &EdgeGeom| match &g.shape {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => Some((c.frame().origin(), c.frame().z().as_vec())),
            EdgeShape::Curve {
                curve: Curve::Ellipse(e),
                ..
            } => Some((e.frame().origin(), e.frame().z().as_vec())),
            EdgeShape::Curve { curve, .. } => {
                let line = curve.as_line()?;
                let across = flat?.cross(line.direction()).normalized()?;
                Some((line.origin(), across.as_vec()))
            }
            EdgeShape::Collapsed => None,
        };
        let past = |on: &EdgeGeom, g: &EdgeGeom| {
            plane(on).and_then(|(origin, normal)| {
                let h = crate::guard::plane_heights(
                    origin,
                    normal,
                    None,
                    core::iter::once(Some(&g.shape)),
                )?;
                let rounding = h.rounding();
                // Wholly on one side, past rounding (it cannot meet the plane, so neither
                // the curve in it), and reaching past the zone: past the band.
                Some((h.lo > rounding && h.hi >= zone) || (h.hi < -rounding && h.lo <= -zone))
            }) == Some(true)
        };
        if !past(gx, gr)
            && !past(gr, gx)
            && !self.line_circle_apart(x, gx, gr, zone)
            && !self.seam_apart((x.edge, gx), (r.edge, gr), zone)
            && !self.seam_apart((r.edge, gr), (x.edge, gx), zone)
        {
            return None;
        }
        let middle = |g: &EdgeGeom| match &g.shape {
            EdgeShape::Curve { curve, interval } => {
                Some(curve.point(0.5 * (interval.min() + interval.max())))
            }
            EdgeShape::Collapsed => None,
        };
        let end = self.draft.vertex(x.from)?.point();
        Some((middle(gx)? - end, middle(gr)? - end))
    }

    /// Whether the edge `e` is a piece of a ball's or a ring's seam between the seam's two crossings
    /// with a plane face that `q` lies on ([`seam_at_plane`], PF8672), and meets `q` nowhere but within
    /// the zone of its ends. A circle meets a plane in two points at most, so the piece leaves the
    /// plane between them; `q`, a section fitted to it or an edge counted on it, stays as near it
    /// all along as its own curve is bounded to ([`dip_clears`]). The vertex a ring's two seams
    /// meet in may end the piece between the two crossings, within the reach of the plane and held on it:
    /// the section of the two faces then leaves that vertex from up to the reach beside the seam, in a
    /// direction that may cross the seam's.
    // perf: a scan of the operand pieces and one closed form per lens tie at a traced vertex, only
    // where no reading above has decided; `q`'s control points once.
    fn seam_apart(
        &self,
        (e, g): (EdgeId, &EdgeGeom),
        (q, on): (EdgeId, &EdgeGeom),
        zone: f64,
    ) -> bool {
        let EdgeShape::Curve { curve: other, .. } = &on.shape else {
            return false;
        };
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = &g.shape
        else {
            return false;
        };
        let mut own = self
            .edges
            .iter()
            .filter(|(_, ps)| ps.iter().any(|p| p.edge == e));
        own.any(|(&(side, seam), _)| {
            let body = self.ops.of(side);
            let Some(ed) = body.edge(seam) else {
                return false;
            };
            let Some(k) = seam_surface(body, ed) else {
                return false;
            };
            let reach = self.ops.coincidence(recorded(ed.accuracy()), None);
            let slack = reach / c.radius().mm();
            self.lies_on(q).into_iter().any(|(s, f)| {
                let theirs = self.ops.of(side.other()).face(f);
                let (true, Some(Surface::Plane(plane))) =
                    (s != side, theirs.map(scx_brep::Face::surface))
                else {
                    return false;
                };
                matches!(
                    seam_at_plane((k, 0.0), c, (plane, 0.0), interval.mid(), (reach, zone)),
                    Some(SeamAtPlane::Crosses([lo, hi]))
                        if lo - slack <= interval.min()
                            && interval.max() <= hi + slack
                            && dip_clears((c, *interval), [lo, hi], plane, other, zone)
                )
            })
        })
    }

    /// Where the half-edges `x`, leaving a vertex, and `r`, leaving it or arriving, are pieces of a rim
    /// and of the curve a lens closes on past it ([`Self::closes_past`]): `x`'s point and `r`'s at one
    /// distance from their own ends there, from `r`'s end, a quarter as far as the shorter reaches. The curve
    /// is on one side of the rim between the lens's two corners, so the side read anywhere is its side
    /// all along. The directions at the vertex do not say it: the merge put on one point a corner of the
    /// rim and the curve's crossing beside it, up to the resolution apart, and from there on to the
    /// lens's corner the two draw together.
    fn closing_side(&self, x: &Half, r: &Half) -> Middles {
        if x.edge == r.edge || !self.closes_past(x.edge, r.edge) {
            return None;
        }
        let d = 0.25 * (x.end - x.start).length().min((r.end - r.start).length());
        let (xe, xc) = self.chord_at(x, true, d, REACH)?;
        let (re, rc) = self.chord_at(r, r.from == x.from, d, REACH)?;
        let xs = (xe + xc) - re;
        // Running opposite ways from the vertex, they are told apart by their directions.
        (xs.dot(rc) > 0.0).then_some((xs, rc))
    }

    /// Whether one of the draft edges `p` and `q` is a piece of a wall's rim and the other a piece of
    /// the curve the lens of that wall and another closes on past the rim, proved to stand on its far
    /// side all along ([`OwnCrossings::closes_past`], PF7022).
    // perf: only where two walls cross in two lines with something past a rim; a scan of the face cuts and
    // operand pieces for each two edges at a traced vertex.
    fn closes_past(&self, p: EdgeId, q: EdgeId) -> bool {
        let Some(walls) = self.walls.filter(|w| w.closes()) else {
            return false;
        };
        let past = |rim: EdgeId, curve: EdgeId| {
            let on = self.lies_on(curve);
            let of = |side: Side| on.iter().filter(move |x| x.0 == side).map(|x| x.1);
            self.edges
                .iter()
                .filter(|(_, ps)| ps.iter().any(|p| p.edge == rim))
                .any(|(&(side, e), _)| {
                    of(Side::A).any(|f| of(Side::B).any(|g| walls.closes_past(side, e, [f, g])))
                })
        };
        past(p, q) || past(q, p)
    }

    /// Whether a line and a circle joining the same two vertices (`x`'s, the edges `gx` and
    /// `gr` in either role) are proved to share no point between them, other than within
    /// the zone of either vertex (PF3536: a rim dipping a hair under a top, the cap's section
    /// chord cut at the rim's tangent point, the merge leaving the chord's end there `1e-5`
    /// inside the rim: the arc and the chord meet exactly at the crossing and stand apart at
    /// the tangent vertex, their directions there along one line and their curvatures putting
    /// the chord outside the rim). A line meets a circle's plane projection in at most two
    /// points, the roots of one quadratic (closed form): every common point of the two curves
    /// projects to one of them. Each root must lie past the line edge's own span (past its
    /// rounding) or within the zone of a vertex of the lens. A root a hair either side of a
    /// tangency (the discriminant within its rounding) proves nothing. `false` otherwise:
    /// neither is a line and the other a circle, or a root falls inside the lens.
    // perf: added work (PF3536): one quadratic per lens tie at a traced vertex whose two
    // edges are a line and a circle, only where the plane-band reading has not decided.
    fn line_circle_apart(&self, x: &Half, gx: &EdgeGeom, gr: &EdgeGeom, zone: f64) -> bool {
        let line_and_circle = |a: &EdgeGeom, b: &EdgeGeom| match (&a.shape, &b.shape) {
            (
                EdgeShape::Curve {
                    curve: Curve::Line(l),
                    interval,
                },
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                },
            ) => Some((*l, *interval, *c)),
            _ => None,
        };
        let Some((line, span, circle)) =
            line_and_circle(gx, gr).or_else(|| line_and_circle(gr, gx))
        else {
            return false;
        };
        let (Some(here), Some(far)) = (self.draft.vertex(x.from), self.draft.vertex(x.to)) else {
            return false;
        };
        let (here, far) = (here.point(), far.point());
        let frame = circle.frame();
        let r = circle.radius().mm();
        let o = frame.to_local(line.origin());
        let d = frame.dir_to_local(line.direction());
        // |o + t d|^2 = r^2 in the circle's plane: a t^2 + b t + c = 0.
        let a = d.x * d.x + d.y * d.y;
        let b = 2.0 * (o.x * d.x + o.y * d.y);
        let c = o.x * o.x + o.y * o.y - r * r;
        // The rounding of the terms (a few dozen units in the last place of the squares).
        let size = o.x.abs().max(o.y.abs()).max(r);
        let dlen = d.x.abs().max(d.y.abs());
        if !(a > 0.0 && size.is_finite() && dlen > 0.0) {
            return false;
        }
        let disc = b * b - 4.0 * a * c;
        let disc_rounding = gamma(64) * 16.0 * (size * dlen) * (size * dlen);
        if disc < -disc_rounding {
            // No point of the line's projection on the circle: no common point.
            return true;
        }
        if disc <= disc_rounding {
            return false;
        }
        let q = -0.5 * (b + b.signum() * disc.sqrt());
        let roots = [q / a, c / q];
        // The line edge's span, past its rounding in `t` (a point's rounding over the speed).
        let speed = line.direction().length();
        let slack = gamma(64)
            * (size
                + frame
                    .origin()
                    .x
                    .abs()
                    .max(frame.origin().y.abs())
                    .max(frame.origin().z.abs()))
            / speed;
        roots.iter().all(|&t| {
            if !t.is_finite() {
                return false;
            }
            if t < span.min() - slack || t > span.max() + slack {
                return true;
            }
            let p = line.point(t);
            (p - here).length() <= zone || (p - far).length() <= zone
        })
    }

    /// Whether the line `x`, leaving its vertex, stands counter-clockwise of the line `r`
    /// about the plane's normal `n`, where the two join the same two vertices (a lens) and
    /// `x` is proved not to cross `r` between them ([`next`]'s lens rule, PF4064): `x`'s
    /// offset across `r`'s line is linear along `x`, so where its two ends' offsets (its own
    /// end points, past their rounding) do not have opposite signs, `x` keeps to one side of
    /// `r` all along the lens, the side of its middle. Two straight edges of a face meeting
    /// at a corner at a small angle, a merged point near the corner held on both, lie within
    /// the zone of each other at that point: their directions there cross by the corner's
    /// angle while their offset there is under the zone, so neither reads the side; the
    /// corner itself, where they meet exactly, fixes it (a triangle 800 wide and 1.5 high
    /// swept by sides, its base corners 0.0037 rad sharp, a cone section ending on its base
    /// 1.3e-3 from a corner and 4.7e-6 from its slanted side). `None` otherwise: either is no
    /// line, the two are no lens, or they cross or touch past rounding.
    // perf: two dot products per pair of lines joining the same two vertices at a traced
    // vertex of a plane face; most candidates leave at the first vertex test.
    fn lines_lens(&self, x: &Half, r: &Half, n: Vec3) -> Option<bool> {
        let (here, far) = (x.from, x.to);
        if x.edge == r.edge || here == far {
            return None;
        }
        let (r_here, r_far) = if r.from == here && r.to == far {
            (r.start, r.end)
        } else if r.to == here && r.from == far {
            (r.end, r.start)
        } else {
            return None;
        };
        let line = |e: EdgeId| {
            self.geometry(e).is_some_and(|g| {
                matches!(
                    g.shape,
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            })
        };
        if !line(x.edge) || !line(r.edge) {
            return None;
        }
        let across = n.cross(r_far - r_here).normalized()?.as_vec();
        let (o0, o1) = ((x.start - r_here).dot(across), (x.end - r_here).dot(across));
        // The rounding of the offsets, not a tolerance: each is a difference of points (one
        // rounding per coordinate, up to twice the largest coordinate `size` across three
        // coordinates) dotted with a rounded unit vector (a few roundings of its own), so
        // within a few dozen units in the last place of `size`; 32 bounds them.
        let size = [x.start, x.end, r_here, r_far]
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0, f64::max);
        let rounding = gamma(32) * size;
        if (o0 < -rounding && o1 > rounding) || (o0 > rounding && o1 < -rounding) {
            return None;
        }
        let mid = 0.5 * (o0 + o1);
        (mid.abs() > rounding).then_some(mid > 0.0)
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

    /// As [`Self::chord_at`], with the point about `s` away read from the speed at the end and not
    /// searched for: enough where `s` is so short that only the side it stands on counts.
    fn step_at(&self, h: &Half, out: bool, s: f64) -> Chord {
        let EdgeShape::Curve { curve, interval } = &self.geometry(h.edge)?.shape else {
            return None;
        };
        let speed = if out { h.out_jet[0] } else { h.back_jet[0] }.length();
        let dt = s / speed;
        if !dt.is_finite() || dt > interval.length() * REACH {
            return None;
        }
        let low = out == (h.sense == Sense::Forward);
        let (a, b) = if low {
            (interval.min(), interval.min() + dt)
        } else {
            (interval.max(), interval.max() - dt)
        };
        let p = curve.point(a);
        Some((p, curve.point(b) - p))
    }

    /// Whether the cut `x`, leaving a vertex, stands counter-clockwise of the cut `r`, leaving it too (`out`)
    /// or arriving, about `n`, the normal of `surface` there: read where a point of the one, an eighth, two
    /// eighths ... of its length from the vertex, first stands more than `zone` off the other, if that is
    /// proved to be the side on which the two part at the vertex.
    ///
    /// The proof: seen along `n`, all the tangents of both, from the vertex to the place read, lie within
    /// [`FORWARD`] of one direction ([`Curve::tangent_cone`], hulls and no samples), so each is a graph over
    /// that direction; and the face is seen along `n` with no two of their places over each other
    /// ([`seen_once`]). Two cuts of one face share no point between their vertices, so the difference of the two
    /// graphs has no zero and one sign all along. How far the place read on the other is past level, times the
    /// slope it may have there, and the points' rounding are taken off the difference first, and what is left
    /// must be more than `zone`. A cut that goes round the end of the other and comes back on its other side is
    /// no graph, and is not read there. `None` where nothing is proved.
    // perf: up to 16 places level with a point of the other cut, each a bisection of it; the two hulls only
    // at a place more than the zone off.
    fn stands(
        &self,
        (surface, n): (&Surface, Vec3),
        (x, r, out): (&Half, &Half, bool),
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, BooleanError> {
        if x.edge == r.edge {
            return Ok(None);
        }
        let (Some(gx), Some(gr), Some(n)) = (
            self.geometry(x.edge),
            self.geometry(r.edge),
            n.normalized().map(UnitVec3::as_vec),
        ) else {
            return Ok(None);
        };
        let (
            EdgeShape::Curve {
                curve: cx,
                interval: tx,
            },
            EdgeShape::Curve {
                curve: cr,
                interval: tr,
            },
        ) = (&gx.shape, &gr.shape)
        else {
            return Ok(None);
        };
        // Each from the vertex on.
        let x_side = Leaving::new(cx, *tx, x.sense == Sense::Forward);
        let r_side = Leaving::new(cr, *tr, out == (r.sense == Sense::Forward));
        let lens = x.to == if out { r.to } else { r.from };
        let slope = scx_num::fmath::tan;
        let size = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
        let start = size(x_side.point(0.0)).max(size(r_side.point(0.0)));
        for eighths in 1..=if lens { 7_u8 } else { 8 } {
            let part = f64::from(eighths) / 8.0;
            for (of, on, ccw) in [(&x_side, &r_side, true), (&r_side, &x_side, false)] {
                stop.check()?;
                budget.charge(1)?;
                let p = of.point(part);
                let ahead = p - of.point(0.0);
                let Some(ahead) = (ahead - n * ahead.dot(n)).normalized() else {
                    continue;
                };
                let ahead = ahead.as_vec();
                let Some(level) = on.level_with(p, ahead, budget, stop)? else {
                    continue;
                };
                let q = on.point(level);
                let g = (p - q).dot(n.cross(ahead));
                if g.abs() <= zone {
                    continue;
                }
                let (Some(lean), Some(steep)) = (
                    of.forward(part, (surface, n, ahead), zone, budget, stop)?,
                    on.forward(level, (surface, n, ahead), zone, budget, stop)?,
                ) else {
                    continue;
                };
                // The other is level with `p` a little before `q`: one step of its parameter can be a
                // long way, as with knots far from zero. Over that way it climbs by no more than its
                // lean allows, and each point is off by its rounding.
                let off = crate::guard::coordinate_rounding(start.max(size(p)).max(size(q)));
                let short = (q - p).dot(ahead).abs() + 2.0 * off;
                let sure = g.abs() - short * slope(steep) - 2.0 * off * (1.0 + slope(lean));
                // No place of the other is nearer than this.
                if sure * cos(steep) > zone {
                    return Ok(Some((g > 0.0) == ccw));
                }
            }
        }
        Ok(None)
    }

    fn geometry(&self, e: EdgeId) -> Option<&EdgeGeom> {
        self.draft.edge(e).map(scx_brep::Edge::geometry)
    }

    /// The half-edge of draft edge `e` in `sense`, playing `role` in the face being traced.
    fn half(&self, e: EdgeId, sense: Sense, role: Role) -> Option<Half> {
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
                start: p0,
                end: p1,
                role,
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
                start: p1,
                end: p0,
                role,
            },
        })
    }
}

/// The holes of a face on `surface`, by the index of their loop in `loops`, that the cuts do not
/// reach (#2478): a loop after the first, the outer one, whose edges are whole, each once and its own,
/// not one of the other operand's, and at whose vertices no cut ends (`cut_at`), no other loop
/// passes and no pinch stands. `ends` are a draft edge's vertices as a use runs it.
///
/// The walk could only go round it as it runs, so the operand's record of it stands, as it does on
/// a face with no cut, and it is a hole still. Which piece it is a hole of is asked as of any other ([`Build::trace`]). That it runs as a hole does is not
/// asked again: no body finishes with a later loop that does not (`LoopOrientation`).
///
/// One that winds round the surface (a wall's other rim, a hole round a pole) is no hole of its
/// chart and is traced ([`ExactLoop::kept`]).
///
/// # Errors
///
/// The budget's and the stop's.
// perf: two walks over the pieces the uses were cut into, one for a map of their vertices and one
// that asks each loop and copies the kept ones: a unit and a look at the stop for each 64 pieces
// visited. What it saves is each such loop's pcurves, its signed area and its walk.
fn kept_holes(
    surface: &Surface,
    loops: &[Vec<(Piece, Sense, &EdgeUse)>],
    ends: impl Fn(EdgeId, Sense) -> Option<[VertexId; 2]>,
    cut_at: &BTreeSet<VertexId>,
    pinches: &BTreeSet<VertexId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<usize, ExactLoop>, BooleanError> {
    let mut kept = BTreeMap::new();
    if loops.len() < 2 {
        return Ok(kept);
    }
    let mut visited = 0_usize;
    let mut visit = || -> Result<(), BooleanError> {
        visited += 1;
        if visited.is_multiple_of(64) {
            stop.check()?;
            budget.charge(1)?;
        }
        Ok(())
    };
    let mut passes: BTreeMap<VertexId, usize> = BTreeMap::new();
    for (p, s, _) in loops.iter().flatten() {
        visit()?;
        if let Some([from, _]) = ends(p.edge, *s) {
            *passes.entry(from).or_default() += 1;
        }
    }
    let alone =
        |v: VertexId| passes.get(&v) == Some(&1) && !cut_at.contains(&v) && !pinches.contains(&v);
    for (i, l) in loops.iter().enumerate().skip(1) {
        let mut uses = Vec::new();
        for ((p, s, u), (q, t, _)) in l.iter().zip(l.iter().cycle().skip(1)) {
            visit()?;
            let whole = !p.shared
                && matches!((&u.geom, p.t), (UseGeom::Pcurve { interval, .. }, Some(t)) if *interval == t);
            let on = matches!((ends(p.edge, *s), ends(q.edge, *t)), (Some([a, b]), Some([c, _])) if b == c && alone(a));
            if !(whole && on) {
                break;
            }
            uses.push(restricted(p, *s, u));
        }
        if uses.len() == l.len()
            && let Some(l) = ExactLoop::kept(surface, LoopRecord::new(uses))
        {
            kept.insert(i, l);
        }
    }
    Ok(kept)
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

/// The edge a loops writer found off its face's surface past the edge's own reach, and a distance
/// it is no nearer than: the exact writer's farthest sample, or, on a surface with no exact
/// pcurve (a net), the lower end of the fitter's certified bracket. The two say one thing of the
/// edge, so what is decided from it does not depend on the surface's kind (PF11658: a weld's toe,
/// fitted to 0.01 mm, runs beside a straight pass's edge 5.6e-4 off, one edge by its record; the
/// line kept for both stands 4e-4 off the rounded end's net).
pub(crate) const fn found_off(e: &PcurveWriteError) -> Option<(EdgeId, f64)> {
    match e {
        PcurveWriteError::OffSurface { edge, miss, .. } => Some((*edge, *miss)),
        PcurveWriteError::Fit {
            edge,
            cause: FitCause::OffSurface { bracket },
        } => Some((*edge, bracket.lower())),
        _ => None,
    }
}

/// Where a writer found the draft's `edge` off `surface`, `on`'s operand face, by `miss`
/// within the coincidence of the two ([`met`]): its distance from the surface, certified as
/// the loops writer searches it (to a 64th of the `zone`, carried on to the bound's own
/// resolution where the bracket straddles the coincidence or the zone, PF3550, so a gap a
/// hair past the zone is not recorded a 64th of it wider), recorded as its accuracy where
/// that is proved within the coincidence too ([`Build::write_loops`], PF606), a straight run
/// along a plane as [`record_plane_run`] reads it. The larger of that bound and `miss`, the
/// writer's own rounded reading, so the writer's next reading is within it. Whether it was.
///
/// # Errors
///
/// A search ended by the budget, a stop or its own fault ([`reached_by`]).
// perf: one certified curve-surface gap, only for an edge a writer refused off its face.
#[allow(clippy::too_many_arguments)]
pub(crate) fn record_off(
    ops: Operands<'_>,
    draft: &mut Draft,
    (edge, miss): (EdgeId, f64),
    surface: &Surface,
    (operand, f): (scx_brep::Operand, FaceId),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let within = met(ops, draft, edge, (operand, f), budget, stop)?;
    if miss.is_nan() || miss > within {
        return Ok(false);
    }
    if record_plane_run(draft, edge, miss, surface, within)? {
        return Ok(true);
    }
    let shape = draft.edge(edge).map(|v| v.geometry().shape.clone());
    let Some(EdgeShape::Curve { curve, interval }) = shape else {
        return Ok(false);
    };
    let scale = [interval.min(), interval.max()]
        .map(|t| curve.point(t))
        .iter()
        .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
        .fold(0.0, f64::max);
    let bound = Aim::bound_at(within, scale, surface, zone / 64.0);
    let straddles = |b: Bracket, at: f64| b.lower() <= at && b.upper() > at;
    let gap = match curve_surface_gap_then(
        &curve,
        &interval,
        surface,
        Aim::Width(zone / 64.0),
        bound.unwrap_or(Aim::Against(within)),
        |b| straddles(b, within) || (bound.is_some() && straddles(b, zone)),
        budget,
        stop,
    ) {
        Ok((first, Some(then))) => Bracket::new(
            first.lower().max(then.lower()),
            first.upper().min(then.upper()),
        ),
        Ok((first, None)) => Some(first),
        Err(GapError::Undecided { reached, why }) => Some(reached_by(edge, reached, why)?),
        Err(_) => None,
    };
    match gap {
        Some(g) if g.exceeds(within) == Some(false) => {
            record_gap(draft, edge, g.upper().max(miss))?;
            Ok(true)
        }
        _ => Ok(false),
    }
}

/// Whether the surfaces `surf` at `uv` (each side's own) are proved within `reach` of each
/// other: the two points' certified boxes ([`Surface::box_over`] of each uv) are no farther
/// apart, at their farthest, than `reach`, enclosed in intervals rounded outward (PF3455).
/// `false` where a box cannot be enclosed.
fn walls_within(surf: [&Surface; 2], uv: [Point2; 2], reach: f64) -> bool {
    let boxed = |s: &Surface, p: Point2| Extent2d::from_point(p).and_then(|e| s.box_over(e));
    let ([sa, sb], [ua, ub]) = (surf, uv);
    let (Some(a), Some(b)) = (boxed(sa, ua), boxed(sb, ub)) else {
        return false;
    };
    let (a0, a1, b0, b1) = (a.min(), a.max(), b.min(), b.max());
    let d = |p0: f64, p1: f64, q0: f64, q1: f64| {
        let d = Ivl::new(p0, p1).sub_ulp(Ivl::new(q0, q1));
        d.mul_ulp(d)
    };
    let sq = d(a0.x, a1.x, b0.x, b1.x)
        .add_ulp(d(a0.y, a1.y, b0.y, b1.y))
        .add_ulp(d(a0.z, a1.z, b0.z, b1.z));
    sq.is_finite() && sq.hi <= scx_num::interval::round_down(reach * reach)
}

/// The coincidence of the draft's `edge` with `operand`'s face `f`, widened by the gap its
/// end vertices record ([`ends_gap`]). The face reads its own accuracy with the records of
/// its rim entities about the edge ([`crate::geom::accuracy_near`] over the edge's box grown by its own
/// record and its ends' gap): a record counts where it is (research 98, PF2329 S3). An edge
/// that cannot be boxed reads the whole rim. A unit for each of a NURBS edge's control points, and for each
/// use of the rim, before it is read.
///
/// # Errors
///
/// The budget spent or a stop asked.
pub(crate) fn met(
    ops: Operands<'_>,
    draft: &Draft,
    edge: EdgeId,
    (operand, f): (scx_brep::Operand, FaceId),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    stop.check()?;
    let view = draft.edge(edge);
    let acc = view.and_then(|v| recorded(v.accuracy()));
    let ends = ends_gap(draft, [edge]);
    let side = if operand == Side::A.operand() {
        Side::A
    } else {
        Side::B
    };
    let grow = acc.map_or(0.0, |a| a.length().mm()) + ends;
    if let Some(EdgeShape::Curve {
        curve: Curve::Nurbs(n),
        ..
    }) = view.map(|v| &v.geometry().shape)
    {
        budget.charge(n.points().len() as u64)?;
    }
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
    let mut pay = || -> Result<(), BooleanError> {
        stop.check()?;
        Ok(budget.charge(1)?)
    };
    let face = match (ops.of(side).face(f), at) {
        (Some(face), Some(b)) => accuracy_near_paid(face, &b, pay)?,
        (Some(face), None) => {
            for _ in face.uses() {
                pay()?;
            }
            face.rim_accuracy()
        }
        (None, _) => None,
    };
    Ok(ops.coincidence(acc, face) + ends)
}

/// How far the draft's `edge` ends from a merged point's vertex at each end (`merged`: each
/// merged point's vertex and the merge's own reach), in mm: upper bounds, the curve enclosed at
/// its end and the distance rounded outward. An end is read as [`reaching`] reads it, only where
/// that is within the `zone` past the smaller of the merge's reach and the vertex's record:
/// farther off, the curve does not run to its vertex, and the edge gets nothing for it. Zero for
/// an edge with no such end.
fn off_merged_ends(
    draft: &Draft,
    merged: &BTreeMap<VertexId, f64>,
    edge: EdgeId,
    zone: f64,
) -> [f64; 2] {
    let Some(g) = draft.edge(edge).map(scx_brep::Edge::geometry) else {
        return [0.0; 2];
    };
    let EdgeShape::Curve { curve, interval } = &g.shape else {
        return [0.0; 2];
    };
    let mut found = [0.0; 2];
    let ends = g.ends.into_iter().zip([interval.min(), interval.max()]);
    for (most, (v, t)) in found.iter_mut().zip(ends) {
        let (Some(&held), Some(vertex)) = (merged.get(&v), draft.vertex(v)) else {
            continue;
        };
        let (p, q) = (vertex.point(), curve.enclose_over(t, t));
        let sq = [(p.x, q.x), (p.y, q.y), (p.z, q.z)]
            .into_iter()
            .map(|(a, b)| {
                let d = Ivl::new(a, a).sub_ulp(b);
                d.mul_ulp(d)
            })
            .fold(Ivl::new(0.0, 0.0), Ivl::add_ulp);
        let off = sq.sqrt_ulp().hi;
        let own = vertex.accuracy().map_or(0.0, |r| r.acc.length().mm());
        // a NaN reach or distance reads no end
        if !held.is_nan() && off <= zone + own.min(held) {
            *most = off;
        }
    }
    found
}

/// The defect of an edge off `operand`'s face `f`, as the loops writer names it.
const fn off_surface(operand: scx_brep::Operand, face: FaceId) -> BooleanError {
    BooleanError::Defect(BooleanDefect::Loops {
        operand,
        face,
        cause: "pcurve_off_surface",
    })
}

/// What ended a gap search of `edge` that has no answer ([`reached_by`]).
fn search_ended(edge: EdgeId, e: GapError) -> BooleanError {
    match e {
        GapError::Undecided { reached, why } => match reached_by(edge, reached, why) {
            Err(e) => e,
            Ok(_) => BooleanError::Defect(BooleanDefect::EdgeGap {
                edge,
                cause: "a search ended by precision has a bracket",
            }),
        },
        _ => BooleanError::Defect(BooleanDefect::EdgeGap {
            edge,
            cause: "the search has no input to ask of",
        }),
    }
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
    let r = Recorded::measured(Length::from_mm(mm)).ok_or_else(unbounded)?;
    g.accuracy = Some(Arc::new(Recorded { basis, ..r }));
    Ok(())
}

/// What a gap search that ended before its aim says of `edge`: the bracket it `reached` where
/// floating point ended it, a sound one that no more work narrows.
///
/// # Errors
///
/// The budget's exhaustion, a stop's cancel, and the search's own fault as
/// [`BooleanDefect::EdgeGap`]: none of them is a measurement.
pub(crate) const fn reached_by(
    edge: EdgeId,
    reached: Bracket,
    why: Short,
) -> Result<Bracket, BooleanError> {
    match why {
        Short::Precision => Ok(reached),
        Short::Exhausted(e) => Err(BooleanError::of_budget(e)),
        Short::Stopped => Err(BooleanError::Cancelled),
        Short::Defect(cause) => Err(BooleanError::Defect(BooleanDefect::EdgeGap { edge, cause })),
        _ => Err(BooleanError::Defect(BooleanDefect::EdgeGap {
            edge,
            cause: "the search ended for a reason of another query",
        })),
    }
}

/// An edge a fitting writer left farther off a face than the edge's reach says ([`left_off`]).
pub(crate) struct LeftOff {
    edge: EdgeId,
    /// A bound on how far off it stands (mm).
    mm: f64,
    /// Whether the gap is the reach itself as far as the search can tell, `mm` its upper end at
    /// the search's own resolution; else it is proved past the reach.
    held: bool,
}

/// The edges of the `uses` just written on `surface` that are not proved within their reach
/// (their accuracy, at least the `zone`) of it, each with what it should record. The exact
/// writer hands an edge off the surface to the fitting one where its own rounded reading is
/// within that reach, so a gap a rounding past it is stated on the use alone, and the Full check
/// finds the edge off its face (PF8515: a wall's rim left 1.0000000000011e-5 off the leaning wall
/// it runs along, read 9.999999999843e-6). A use whose bound is within the reach says the edge
/// is; of the others, those on a plane and those on the curve's exact projection (`fitted` with
/// no fits, its bound the gap itself) are asked.
///
/// A gap told from the reach is stated as the loops writer states one ([`Build::write_loops`]):
/// to its search's width, which the check's own search can confirm, or as the use's certified
/// bound where that is less.
///
/// # Errors
///
/// A search ended by the budget, a stop or its own fault ([`reached_by`]).
// perf: one certified curve-surface gap for each such use, whose bound is past the edge's reach.
pub(crate) fn left_off<'u>(
    draft: &Draft,
    uses: impl IntoIterator<Item = &'u EdgeUse>,
    fitted: &[FittedUse],
    surface: &Surface,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<LeftOff>, BooleanError> {
    let mut left: Vec<LeftOff> = Vec::new();
    for u in uses {
        let Some(stated) = u.bound.as_deref() else {
            continue;
        };
        let Some(g) = draft.edge(u.edge).map(scx_brep::Edge::geometry) else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = &g.shape else {
            continue;
        };
        let reach = recorded(g.accuracy.as_deref()).map_or(zone, |a| a.length().mm().max(zone));
        // a bound to the surface's continuation past its end says nothing of the surface
        let bound = if on_domain(&u.geom, surface) {
            stated.acc.length().mm()
        } else {
            f64::INFINITY
        };
        let projected = || fitted.iter().any(|f| f.edge == u.edge && f.fits == 0);
        if bound <= reach
            || !(matches!(surface, Surface::Plane(_)) || projected())
            || left.iter().any(|l| l.edge == u.edge)
        {
            continue;
        }
        let scale = [interval.min(), interval.max()]
            .map(|t| curve.point(t))
            .iter()
            .map(|p| p.x.abs().max(p.y.abs()).max(p.z.abs()))
            .fold(0.0, f64::max);
        // a short search asks the stop nowhere itself
        stop.check()?;
        let aim = Aim::finest(scale);
        let gap = match curve_surface_gap(curve, interval, surface, aim, budget, stop) {
            Ok(gap) => gap,
            Err(GapError::Undecided { reached, why }) => reached_by(u.edge, reached, why)?,
            Err(_) => continue,
        };
        let held = match gap.exceeds(reach) {
            Some(false) => continue,
            Some(true) => false,
            None => true,
        };
        let upper = if held {
            gap.upper()
        } else {
            gap.upper() + zone / 64.0
        };
        // the use's certified bound holds the gap too, also where the search has no upper end
        let mm = if matches!(stated.basis, Basis::Certified(_)) {
            upper.min(bound)
        } else {
            upper
        };
        if mm.is_finite() {
            left.push(LeftOff {
                edge: u.edge,
                mm,
                held,
            });
        }
    }
    Ok(left)
}

/// Records on each edge [`left_off`] finds how far it stands off `surface`, `Measured`, a debt the
/// edge has kept. Every search ends before the first record is written.
///
/// # Errors
///
/// As [`left_off`], the draft unchanged.
pub(crate) fn record_left_off<'u>(
    draft: &mut Draft,
    uses: impl IntoIterator<Item = &'u EdgeUse>,
    fitted: &[FittedUse],
    surface: &Surface,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    for l in left_off(draft, uses, fitted, surface, zone, budget, stop)? {
        record_gap(draft, l.edge, l.mm)?;
    }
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
        .filter_map(|x| recorded(draft.vertex(x)?.accuracy()))
        .map(|a| a.length().mm())
        .fold(0.0, f64::max)
}

/// The refusal at the NURBS edge or cut face `at` of `operand` that stands for `defect`, a
/// trace or a loop the imprint could not make there, and holds it.
const fn at_nurbs(operand: scx_brep::Operand, at: Entity, defect: BooleanDefect) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Nurbs {
        operand,
        at,
        site: crate::error::NurbsSite::Imprint(defect),
    })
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
            _ => BooleanError::Defect(BooleanDefect::Loops {
                operand,
                face,
                cause: e.name(),
            }),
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

/// An edge as it runs from the lower of its two vertices to the higher ([`Build::lenses_apart`]):
/// its own end points there and its unit directions leaving the first and arriving at the
/// second.
#[derive(Debug, Clone, Copy)]
struct Run {
    edge: EdgeId,
    a: Point3,
    leave: Vec3,
    b: Point3,
    arrive: Vec3,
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
    /// The curve's own point at `from` (a merge may have put `from` a little off it).
    start: Point3,
    /// The curve's own point at `to`.
    end: Point3,
    /// What the half-edge is in the face being traced.
    role: Role,
}

/// What a half-edge is in the face [`Build::trace`] walks.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Role {
    /// A use of the face's boundary by an edge the face uses once: the face lies on its
    /// left (counter-clockwise about the surface's normal), along its whole length.
    Rim,
    /// A use of an edge the face uses twice (its seam): the face lies on both sides.
    Seam,
    /// A cut across the face (a section or a lying piece): it lies in the face.
    Cut,
}

/// Whether one of `p` and `q` is a cut and the other a rim: where nothing [`next`] reads
/// parts them (no proved lens, curvature or parting), the cut is taken on the rim's face
/// side. Only then: a cut may run past its face's rim by up to the zone, and a proved
/// reading of where the two stand (a crevice's walls, line-join-12) holds over it.
fn cut_and_rim(p: &Half, q: &Half) -> bool {
    matches!(
        (p.role, q.role),
        (Role::Cut, Role::Rim) | (Role::Rim, Role::Cut)
    )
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
///
/// Only two curves leaving within a right angle of each other (`cos(angle) > 0`) share a
/// direction the curvatures can order them about: the reading is the second-order term of
/// the angle about that common direction. Two leaving apart past it are ordered by their
/// directions, however sharply they turn (PF3316: a tilted hole's section of a block's side
/// is an ellipse whose tip, radius of curvature 3e-6, sits on the bottom edge; its two
/// branches leave the tip along the edge both ways, `angle` pi, and turn up into the face
/// within the zone; read as one touch, the curvatures ordered the branch leaving the other
/// way round as the next one, and the walk of the side's pieces crossed the slot,
/// `Defect(Trace)`).
fn lens_touch(angle: f64, a: Option<f64>, b: Option<f64>, zone: f64) -> bool {
    let (Some(a), Some(b)) = (a, b) else {
        return false;
    };
    cos(angle) > 0.0 && !turn_tie(a, b) && angle * angle <= 2.0 * zone * (a - b).abs()
}

/// The cycles of a boundary with no cut, `halves` in its loops' order, split at each of
/// `pinches` it passes twice: from the second pass back to the first is a cycle of its own.
/// Each loop with a pinch must start at one of them: a path back at its start is closed there.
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

/// Two half-edges' middles, from the first's start, where [`Build::lens_apart`] proves their
/// lens's side is read there.
type Middles = Option<(Vec3, Vec3)>;

/// How far the tangents of a cut may turn from one direction for [`Build::stands`] to read it as a graph over
/// that direction: 60 degrees, so that a side read across it is at least half as far off as it looks.
const FORWARD: f64 = core::f64::consts::FRAC_PI_3;

/// A cut from one of its ends on, its places told by the part of its parameter range passed since.
struct Leaving<'a> {
    curve: &'a Curve,
    t: Extent1d,
    /// Whether it starts at the low end.
    low: bool,
}

impl<'a> Leaving<'a> {
    const fn new(curve: &'a Curve, t: Extent1d, low: bool) -> Self {
        Self { curve, t, low }
    }

    /// The parameter `part` of the way along.
    fn at(&self, part: f64) -> f64 {
        match (self.low, part >= 1.0) {
            (true, true) => self.t.max(),
            (false, true) => self.t.min(),
            (true, false) => self.t.min() + part * self.t.length(),
            (false, false) => self.t.max() - part * self.t.length(),
        }
    }

    fn point(&self, part: f64) -> Point3 {
        self.curve.point(self.at(part))
    }

    /// A part of the way at which this cut is past `p` along `ahead`, as little as its parameter tells, before
    /// the first of its eighths that is past it; `None` where it starts past `p` or no eighth is.
    fn level_with(
        &self,
        p: Point3,
        ahead: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BooleanError> {
        let past = |part: f64| (self.point(part) - p).dot(ahead) >= 0.0;
        budget.charge(1)?;
        if past(0.0) {
            return Ok(None);
        }
        let mut lo = 0.0;
        for eighths in 1..=8_u8 {
            let mut hi = f64::from(eighths) / 8.0;
            stop.check()?;
            budget.charge(1)?;
            if !past(hi) {
                lo = hi;
                continue;
            }
            for _ in 0..f64::MANTISSA_DIGITS {
                let mid = 0.5 * (lo + hi);
                stop.check()?;
                budget.charge(1)?;
                if past(mid) {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            return Ok(Some(hi));
        }
        Ok(None)
    }

    /// The most the tangents of this cut, from its start to `part`, lean from `ahead`, seen along `n`, if that
    /// is proved under [`FORWARD`] and all of the piece proved to be seen once ([`seen_once`]).
    fn forward(
        &self,
        part: f64,
        (surface, n, ahead): (&Surface, Vec3, Vec3),
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BooleanError> {
        let (a, b) = (self.at(0.0), self.at(part));
        let (a, b) = (a.min(b), a.max(b));
        let knots = match self.curve {
            Curve::Nurbs(c) => {
                let knots = c.knots();
                knots.partition_point(|&k| k < b) - knots.partition_point(|&k| k <= a)
            }
            _ => 0,
        };
        stop.check()?;
        budget.charge(scx_curve::enclosure_units(self.curve).saturating_mul(knots as u64 + 1))?;
        let Some(cone) = self.curve.tangent_cone(a, b) else {
            return Ok(None);
        };
        let axis = if self.low { cone.axis } else { -cone.axis };
        // Seen along `n`, a tangent leans from `ahead` by no more than in space: `ahead` is square to `n`.
        let lean = acos(axis.dot(ahead).clamp(-1.0, 1.0)) + cone.half_angle;
        if lean.is_nan() || lean >= FORWARD {
            return Ok(None);
        }
        Ok(seen_once(surface, n, self.curve, [a, b], zone).then_some(lean))
    }
}

/// Whether `curve` over `[a, b]`, which lies in `surface`, is proved to lie where no two places of the surface
/// are over each other along `n`, its normal at one of them: all of a plane, the half of a cylinder or a ball
/// that faces `n`, by the curve's hull. `false` on any other surface.
fn seen_once(surface: &Surface, n: Vec3, curve: &Curve, [a, b]: [f64; 2], zone: f64) -> bool {
    let middle = match surface {
        Surface::Plane(_) => return true,
        Surface::Cylinder(c) => c.frame().origin(),
        Surface::Sphere(c) => c.frame().origin(),
        _ => return false,
    };
    let Some((hull, rounding)) = curve.hull_points(a, b) else {
        return false;
    };
    let clear = zone + 2.0 * rounding;
    let height = |p: &Point3| (*p - middle).dot(n);
    // The normal points out of the one and into the other of two faces.
    hull.iter().all(|p| height(p) > clear) || hull.iter().all(|p| height(p) < -clear)
}

/// Whether the first half-edge, leaving a vertex, stands counter-clockwise of the second, leaving it too or
/// arriving; `None` where that is not told.
type TellSide<'a> =
    dyn Fn(&Half, &Half, bool, &mut Budget) -> Result<Option<bool>, BooleanError> + 'a;

/// What [`next`] asks of two half-edges that leave a vertex close together, where their directions
/// there do not say on which side of each other they go on.
struct Close<'a> {
    /// Pays for so many looks at the two and asks the stop.
    pay: &'a dyn Fn(u64, &mut Budget) -> Result<(), BooleanError>,
    /// [`Build::step_at`].
    step: &'a dyn Fn(&Half, bool, f64) -> Chord,
    /// [`Build::stands`].
    stands: &'a TellSide<'a>,
}

/// The best candidate so far in [`next`]: its index, its angles, its curvature (if defined), its chord
/// angle (once a tie has asked for it) and its slack.
type Best = (usize, Angles, Option<f64>, Option<f64>, f64);

/// A candidate's clockwise angle from the way back in [`next`].
///
/// One that is tied with the way back is told from the others tied with it by the place where
/// it parts from the way back. That place may lie far round from where the curve leaves: a
/// plane a hair inside a round's waist cuts it in the two branches of a hyperbola, along each
/// other at the rim and 130 degrees apart a sixty-fourth of the way on (#4374). So against a
/// candidate that is not tied, which is measured by its direction here, the place says only on
/// which side of the way back the tied one leaves.
#[derive(Debug, Clone, Copy)]
struct Angles {
    /// Whether the candidate is tied with the way back.
    tied: bool,
    /// Its angle, read where the two part if it is tied.
    parted: f64,
    /// Its angle by its direction at the corner, put on the side it leaves on.
    here: f64,
}

impl Angles {
    /// The two angles to compare `self` and `other` by.
    fn against(self, other: Self) -> (f64, f64) {
        if self.tied == other.tied {
            (self.parted, other.parted)
        } else {
            (self.here, other.here)
        }
    }
}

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
///
/// A lens (the 12-12 ruling on PF2995's tilt band): two half-edges that leave the vertex and
/// meet again at one far vertex, whose own end points here a merge left more than the zone
/// apart across their direction. Where their directions put them on the sides their end
/// points stand on, they are ordered as above. Where the directions cross (two walls of a
/// closed crevice converging to its touch, leaving a mouth's foot at +-0.0156 rad, 1.3 zones
/// apart), they are ordered by where they stand only where `crevice_walls` proves they do
/// not cross between the two vertices ([`Build::crevice_walls`]): then either keeps to one
/// side of the other all along the lens, so the side their end points stand on here is the
/// side they lie on beyond the vertex, whatever their directions. No reading of the gap
/// decides it without that proof (it closes to a double root at the touch: a knife edge,
/// ruled out). An unproved pair keeps the directions' order: refusing it by name would
/// refuse built cases whose two curves cross close to the vertex, where the directions are
/// right (a box face beside a sphere's poles, a hole's rim a hair inside a top rim, a drill
/// grazing a cut ball's seam vertex: six tests of the scx-boolean program).
///
/// A touch is read from the curvatures only where the two may meet again: not where
/// `crosses_once` ([`Build::crosses_once`]).
///
/// A merge puts the ends of two curves at one vertex up to the zone apart, and a direction can lead
/// across that offset while the curve turns back before it is there (#4954). The curvatures tell that of
/// two conics (`lens_touch`). Where one of two cuts is a spline, whose curvature is not to be trusted, the
/// directions order them only where their points at four zones over the angle stand as the directions
/// say, and else by the side [`Build::stands`] proves. Two cuts that do not part within half their length are
/// asked that too, before the chords. Where it proves nothing the directions, or the chords, decide.
///
/// Where just one of two candidates is tied with the way back, they are compared by their directions here
/// ([`Angles`]), and where those are within a right angle of each other, by the same look at where the two
/// go, a cut and a rim as well: a place where the one parts from the way back says nothing of which of two
/// close departures runs inside the other.
///
/// # Errors
///
/// The budget's and the stop's, from the readings of `close`.
fn next(
    halves: &[Half],
    h: usize,
    cand: &[usize],
    n: Vec3,
    zone: f64,
    chord_at: &dyn Fn(&Half, bool, f64, f64) -> Chord,
    crevice_walls: &dyn Fn(EdgeId, EdgeId) -> bool,
    lens_apart: &dyn Fn(&Half, &Half, bool) -> Middles,
    crosses_once: &dyn Fn(&Half, &Half) -> bool,
    lines_lens: &dyn Fn(&Half, &Half, Vec3) -> Option<bool>,
    close: &Close<'_>,
    budget: &mut Budget,
) -> Result<Option<usize>, BooleanError> {
    let Some(at) = halves.get(h) else {
        return Ok(None);
    };
    // Whether `x` (leaving here) stands counter-clockwise of the curve `r_edge` (its own
    // point here `r_at`, leaving along `dir`, its far end `r_far`), where the two are a lens
    // parted here by more than the zone across `dir`.
    let lens_ccw = |x: &Half, r_edge: EdgeId, r_far: VertexId, r_at: Point3, dir: Vec3| {
        if x.edge == r_edge || x.to != r_far {
            return None;
        }
        let across = n.cross(dir).normalized()?.as_vec();
        let g = (x.start - r_at).dot(across);
        (g.abs() > zone).then_some(g > 0.0)
    };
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
    let cuts = |p: &Half, q: &Half| p.role == Role::Cut && q.role == Role::Cut;
    // Whether the cut `x` stands counter-clockwise of the cut `r`, where the directions, `turn`
    // from `r`'s to `x`'s counter-clockwise, do not bear themselves out; `None` where they do, or
    // where nothing tells. Where just one of the two is `tied` with the way back, a cut and a rim
    // and two conics as well: the one's end may stand off the other's by the zone across them.
    // perf: two points for each two cuts within a right angle of each other, one of them a
    // spline; only where those contradict the directions, `Build::stands`.
    let strays = |x: &Half,
                  (r, out): (&Half, bool),
                  turn: f64,
                  tied: bool,
                  budget: &mut Budget|
     -> Result<Option<bool>, BooleanError> {
        let slack = x.out_slack + if out { r.out_slack } else { r.back_slack };
        let asked = tied || cuts(x, r) && slack != 0.0;
        if !asked || turn == 0.0 || turn.abs() >= core::f64::consts::FRAC_PI_2 {
            return Ok(None);
        }
        (close.pay)(1, budget)?;
        let s = 4.0 * zone / turn.abs();
        let steps = (close.step)(x, true, s).zip((close.step)(r, out, s));
        let stood = steps.and_then(|((xe, xc), (re, rc))| {
            let gap = ((xe + xc) - re).dot(n.cross(rc.normalized()?.as_vec()));
            (gap.abs() > zone).then_some(gap > 0.0)
        });
        if stood == Some(turn > 0.0) {
            return Ok(None);
        }
        (close.stands)(x, r, out, budget)
    };
    // The angle from `a` to `b` counter-clockwise, in `(-pi, pi]`.
    let ccw_turn = |a: Vec3, b: Vec3| {
        let cw = clockwise(n, a, b)?;
        Some(if cw >= core::f64::consts::PI {
            TAU - cw
        } else {
            -cw
        })
    };
    // Whether two cuts leave within a right angle of each other, however far their directions are off
    // (`slack`), so that one has a side of the other to stand on: not two that go opposite ways from a touch,
    // and not a spline whose direction there is not known, which ties with cuts square to it.
    let beside = |x: &Half, r: &Half, way: Vec3, slack: f64| {
        let turn = ccw_turn(way, x.out).filter(|_| cuts(x, r));
        turn.is_some_and(|a| a.abs() + slack < core::f64::consts::FRAC_PI_2)
    };
    // Whether `x`, seen at `xs` where it parts from `b` at `bs`, comes first clockwise from the way back. Two cuts
    // that tie leave on one side of the way back, and where that runs beside them too, a turn read from it
    // can go round past it: they are read from each other. Not where the way back runs between them, which
    // `past`, how far clockwise of `b` the one leaves, tells.
    let sooner = |x: &Half, b: &Half, past: f64, xs: Vec3, bs: Vec3| {
        let turn = ccw_turn(bs, xs).filter(|a| a.abs() < core::f64::consts::FRAC_PI_2);
        let one_side = past.abs() < core::f64::consts::PI;
        if let Some(turn) = turn.filter(|_| one_side && cuts(x, b)) {
            return turn > 0.0;
        }
        let r = way_back();
        clockwise(n, r, xs).unwrap_or(TAU) < clockwise(n, r, bs).unwrap_or(TAU)
    };
    // A direction with slack has no trustworthy curvature either.
    let back_turn = (at.back_slack == 0.0)
        .then(|| turn(n, at.back_jet))
        .flatten();
    // The candidate, its angle, its curvature (if defined), its chord angle and its slack.
    let mut best: Option<Best> = None;
    for &c in cand {
        let Some(x) = halves.get(c) else {
            return Ok(None);
        };
        if twin(x) {
            continue;
        }
        let raw = clockwise(n, at.back, x.out).unwrap_or(TAU);
        let tan = raw;
        let mut chord = None;
        let out_turn = (x.out_slack == 0.0).then(|| turn(n, x.out_jet)).flatten();
        let tie = TIE + at.back_slack + x.out_slack;
        // Along the way back, the tangent decides nothing: the sign of `k_back - k_out`
        // (else the chord) says on which side of it the candidate leaves.
        let along = tan < tie || tan > TAU - tie;
        let tied = along
            || lens_touch(tan.min(TAU - tan), back_turn, out_turn, zone) && !crosses_once(x, at);
        // A lens whose curves are proved apart between its ends (PF3331): its side is the
        // one its middles stand on, not the end jets' (whose curvatures read it as a touch
        // that crosses back, putting the trace outside its rim).
        // A rim and the curve a lens closes on past it are read there tied or not (PF7022).
        let apart = lens_apart(x, at, tied);
        // Directions apart but read as a touch by the curvatures alone (`lens_touch`): the
        // touch is that the curves cross again within the zone, which only the curvatures
        // being constant that far makes so. Where they part past the zone, they are read
        // there first (PF3393: an ellipse's branch leaving its vertex square to a rod's seam,
        // its curvature 1.7e5 there, bends round within 6e-6 to run beside the seam, never
        // crossing it; read by the curvatures, the walk was sent round the seam's far side).
        let parted_first = || {
            (!along)
                .then(|| parted((x, true), (at, false)))
                .flatten()
                .map(|(xs, rs)| clockwise(n, rs, xs).unwrap_or(TAU))
        };
        // A cut tied with a rim on the way back by their curvatures alone, the cut leaving on
        // the face's side of the way back by its direction (PF3844's side): the cut lies in
        // the face, so the curvatures, a reading within the zone, do not put it past the rim
        // (PF4075 fix, with the tie between candidates below).
        let inward = !along && cut_and_rim(x, at) && tan < core::f64::consts::PI;
        // The side of the way back an angle read where the two part is on, by the direction here.
        let on_side = |t: f64| {
            let first = t < core::f64::consts::PI;
            match (first, tan < core::f64::consts::PI) {
                (true, false) => 0.0,
                (false, true) => TAU,
                _ => tan,
            }
        };
        let mut here = None;
        let mut read = |t: f64| {
            here = Some(on_side(t));
            t
        };
        let tan = if let Some((xs, rs)) = apart {
            clockwise(n, rs, xs).unwrap_or(TAU)
        } else if tied {
            match (parted_first(), back_turn.zip(out_turn)) {
                (Some(t), _) => read(t),
                (None, Some((b, o))) if !turn_tie(b, o) && b > o => 0.0,
                (None, Some((b, o))) if !turn_tie(b, o) && inward => tan,
                (None, Some((b, o))) if !turn_tie(b, o) => TAU,
                _ => match parted((x, true), (at, false)) {
                    Some((xs, rs)) => read(clockwise(n, rs, xs).unwrap_or(TAU)),
                    // A cut tied with a rim that nothing above parts (PF3844): the cut
                    // lies in the face, so on the rim's face side, its left. Arriving along
                    // a rim, the face is clockwise of the way back, so a cut leaving along
                    // it comes first; arriving along a cut, a rim leaving along it has the
                    // cut on its left, so it stands clockwise of the way back and comes
                    // first. The chords are not asked: two curves no reading above parts
                    // lie within the zone of each other, and their chords at a common
                    // distance read the side by rounding.
                    None if cut_and_rim(x, at) => 0.0,
                    None => match beside(x, at, at.back, x.out_slack + at.back_slack)
                        .then(|| (close.stands)(x, at, false, budget))
                        .transpose()?
                        .flatten()
                    {
                        Some(true) => TAU,
                        Some(false) => 0.0,
                        None => *chord.insert(chord_of(x)),
                    },
                },
            }
        } else {
            match strays(
                x,
                (at, false),
                ccw_turn(at.back, x.out).unwrap_or(0.0),
                false,
                budget,
            )? {
                Some(true) => TAU,
                Some(false) => 0.0,
                None => tan,
            }
        };
        // A lens with the way back whose directions cross: by where they stand, if proved
        // (by the crevice's mouth, or, for two lines, by where they stand all along it).
        let crossed = |ccw: bool| (tan < core::f64::consts::PI) == ccw;
        let side = match lens_ccw(x, at.edge, at.from, at.end, at.back) {
            Some(ccw) if crossed(ccw) && crevice_walls(x.edge, at.edge) => Some(ccw),
            _ => lines_lens(x, at, n).filter(|&ccw| crossed(ccw)),
        };
        let tan = match side {
            Some(true) => TAU,
            Some(false) => 0.0,
            None => tan,
        };
        let angles = Angles {
            tied,
            parted: tan,
            here: side.map_or(here, |_| None).unwrap_or(tan),
        };
        // Whether just one of the best so far and this one is tied with the way back.
        let mixed = best.is_some_and(|(_, b, ..)| b.tied != tied);
        // This one's angle and the best so far's, as the two are compared.
        let (tan, bt) = best.map_or((tan, tan), |(_, b, ..)| angles.against(b));
        // Among tied directions, the more a candidate turns counter-clockwise, the smaller
        // its clockwise angle.
        let closing = best
            .and_then(|(bi, ..)| lens_apart(x, halves.get(bi)?, false))
            .map(|(xs, bs)| {
                let r = way_back();
                clockwise(n, r, xs).unwrap_or(TAU) < clockwise(n, r, bs).unwrap_or(TAU)
            });
        // How far clockwise of the best so far `x` leaves. Two cuts on one side of the way back, one of
        // them put there by a reading and not by its direction, by their own directions; any two of
        // which just one is tied with the way back too.
        let past = best.map_or(0.0, |(bi, ba, ..)| {
            let own = || {
                let b = halves.get(bi).filter(|b| mixed || cuts(x, b))?;
                let moved = mixed
                    || angles.parted != raw
                    || Some(ba.parted) != clockwise(n, at.back, b.out);
                let one_side = (tan - bt).abs() < core::f64::consts::PI;
                let own = (moved && one_side).then(|| ccw_turn(b.out, x.out))??;
                // Two that leave opposite ways, as at a touch, are told apart by the way back.
                (own.abs() < core::f64::consts::FRAC_PI_2).then_some(-own)
            };
            own().unwrap_or(tan - bt)
        });
        let better = match best {
            _ if closing.is_some() => closing == Some(true),
            None => true,
            Some((bi, _, bo, bc, bs))
                if past.abs() < TIE + x.out_slack + bs
                    || lens_touch(past, out_turn, bo, zone)
                        && !halves.get(bi).is_some_and(|b| crosses_once(x, b)) =>
            {
                let Some(b) = halves.get(bi) else {
                    return Ok(None);
                };
                let along = past.abs() < TIE + x.out_slack + bs;
                // Two candidates bounding a lens proved apart (PF3331): by their middles.
                // Where the two are read as a touch by their curvatures alone, by where they
                // part past the zone first, as against the way back above (PF3393).
                let sides = lens_apart(x, b, true)
                    .or_else(|| (!along).then(|| parted((x, true), (b, true))).flatten());
                if let Some((xs, bs)) = sides {
                    sooner(x, b, past, xs, bs)
                } else {
                    match (out_turn, bo) {
                        // A cut and a rim read as a touch by their curvatures alone, the cut
                        // first clockwise by its direction (on the rim's face side, as PF3844
                        // takes it): the cut lies in the face, and the curvatures, a reading
                        // within the zone, do not put it past the rim (PF4075 fix: a weld's
                        // arc beside a block's edge, its lens with the edge as wide as the
                        // zone, was read off the face in one frame and the walk failed).
                        (Some(o), Some(bo))
                            if !turn_tie(o, bo)
                                && !along
                                && cut_and_rim(x, b)
                                && (past < 0.0) == (x.role == Role::Cut) =>
                        {
                            past < 0.0
                        }
                        (Some(o), Some(bo)) if !turn_tie(o, bo) => o > bo,
                        _ => {
                            if let Some((xs, bs)) = parted((x, true), (b, true)) {
                                sooner(x, b, past, xs, bs)
                            } else if cut_and_rim(x, b) {
                                // A cut tied with a rim leaving here that nothing above
                                // parts (PF3844): the cut lies on the rim's left,
                                // counter-clockwise of it, so first clockwise.
                                x.role == Role::Cut
                            } else if let Some(ccw) = beside(x, b, b.out, x.out_slack + b.out_slack)
                                .then(|| (close.stands)(x, b, true, budget))
                                .transpose()?
                                .flatten()
                            {
                                ccw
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
            }
            // Apart by their directions, on one side of the way back: as they go on.
            Some((bi, ..)) => halves
                .get(bi)
                .map(|b| strays(x, (b, true), -past, mixed, budget))
                .transpose()?
                .flatten()
                .unwrap_or(past < 0.0),
        };
        // A lens with the best so far, both on one side of the way back, whose directions
        // cross: the one counter-clockwise of the other comes first clockwise, if proved.
        let better = match best.and_then(|(bi, ..)| halves.get(bi)) {
            Some(b) if (tan - bt).abs() < core::f64::consts::PI => {
                match lens_ccw(x, b.edge, b.to, b.start, b.out) {
                    Some(ccw) if ccw != better && crevice_walls(x.edge, b.edge) => ccw,
                    _ => match lines_lens(x, b, n) {
                        Some(ccw) if ccw != better => ccw,
                        _ => better,
                    },
                }
            }
            _ => better,
        };
        if better {
            best = Some((c, angles, out_turn, chord, x.out_slack));
        }
    }
    Ok(best.map(|(c, _, _, _, _)| c).or_else(|| {
        cand.iter()
            .copied()
            .find(|&c| halves.get(c).is_some_and(twin))
    }))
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
        // A net that closes across its ends without recording a period has a seam all the same:
        // a curve tangent to it at the pole has its tangent's place at one end of the domain
        // and its chord's at the other (row PF4788, a ball's net).
        // perf: such a net's closure is proved once more for each such vertex.
        let net = match surface {
            Surface::Nurbs(net) => Some(&**net),
            Surface::Procedural(p) => p.exact_net(),
            _ => None,
        };
        let closed = |axis| {
            let net = net.filter(|n| n.closes(axis))?;
            let (a, b) = net.knot_vector(axis).ends();
            Some(b - a)
        };
        let seams = [
            domain.u.period().or_else(|| closed(ParamAxis::U)),
            domain.v.period().or_else(|| closed(ParamAxis::V)),
        ];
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
/// Whether `lp` is a slit: each edge it uses, used once each way at one place in uv
/// (`build::slit`'s loop of its own, or a tree of such edges), so it encloses nothing. A
/// seam's two uses lie a period apart: a loop of seams (a whole torus) is no slit.
fn is_slit(lp: &LoopRecord) -> bool {
    let mid = |g: &UseGeom| match g {
        UseGeom::Pcurve { curve, interval } => {
            curve.point(interval.min() + 0.5 * interval.length())
        }
        UseGeom::Point(p) => *p,
    };
    let mut ways: BTreeMap<EdgeId, [Option<Point2>; 2]> = BTreeMap::new();
    for u in &lp.uses {
        let w = ways.entry(u.edge).or_default();
        let slot = match u.sense {
            Sense::Forward => &mut w[0],
            Sense::Reversed => &mut w[1],
        };
        if slot.replace(mid(&u.geom)).is_some() {
            return false;
        }
    }
    !ways.is_empty()
        && ways.values().all(|w| match *w {
            [Some(a), Some(b)] => (a - b).length() <= crate::build::SAME_UV,
            _ => false,
        })
}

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

mod creased;
mod doubled;
pub(crate) use doubled::near;
mod ends_off;
mod fitted_off;
mod paired;
mod pole_pass;

#[cfg(test)]
mod left_off_tests;

#[cfg(test)]
mod far_faces_tests;

#[cfg(test)]
mod raised_tests;

#[cfg(test)]
mod record_off_tests;

#[cfg(test)]
mod lens_tests;

#[cfg(test)]
mod next_tests;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod next_foot_tests {
    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::vector3d::Point3;
    use scx_nurbs::{Approach, KnotVector};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Surface;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::NurbsCurve;
    use scx_surface::Plane;

    use super::{next_foot, sampled_shift};

    /// PF7134: the shift of a section with no pcurve, sampled along the crossing of the trough
    /// `z = (x - 1/2)^2` with the plane `x + y = 4097`, from `x = 1/2` to 9/10. The walls' angle
    /// is least at the far end, where the trough's normal is `(-0.8, 0, 1)`: the shift is that
    /// end's. The trough is `2^13` tall, and its `v` as long, or `2^50`, where Newton's step in
    /// `u` was once dropped beside it and the normal read off the section. (On a trough 1 tall
    /// and `2^50` long the partials' product is under the length a normal is read from.)
    #[test]
    fn a_section_with_no_pcurve_shifts_by_the_angle_at_its_own_feet() {
        let quadratic = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        // z = 0.16 t^2, x = 0.5 + 0.4 t, y = 4097 - x
        let section = NurbsCurve::new(
            quadratic(),
            vec![[0.5, 4096.5, 0.0], [0.7, 4096.3, 0.0], [0.9, 4096.1, 0.16]],
            None,
        )
        .unwrap();
        let section = Curve::Nurbs(Arc::new(section));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let at = Point3::new(1.0, 4096.0, 0.0);
        let frame = Frame::new(at, Vec3::new(1.0, 1.0, 0.0), Vec3::Z).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        let (ga, gb) = (3e-6, 2e-6);
        let cos = 0.8 / (1.64_f64 * 2.0).sqrt();
        let want = ((ga * ga + gb * gb + 2.0 * cos * ga * gb) / (1.0 - cos * cos)).sqrt();
        for long in [8192.0, 1_125_899_906_842_624.0] {
            let across = KnotVector::new(1, vec![0.0, 0.0, long, long]).unwrap();
            let points = [[0.0, 0.25], [0.5, -0.25], [1.0, 0.25]]
                .iter()
                .flat_map(|&[x, z]| [[x, 0.0, z], [x, 8192.0, z]])
                .collect();
            let net = Net::new(3, 2, points).unwrap();
            let trough = Surface::Nurbs(Arc::new(
                NurbsSurface::new(quadratic(), across, net, None).unwrap(),
            ));
            let surf = [&trough, &plane];
            // no reach: every sample reads its angle
            let got = sampled_shift(surf, &section, over, &[None, None], [ga, gb], None, 0.0);
            let got = got.unwrap();
            assert!((got - want).abs() < 1e-8 * want, "{long}: {got} for {want}");
        }
    }

    /// PF7134: two samples running on the two legs of a hairpin 3.2e-6 apart, nearer than the
    /// coincidence: the shift of a section reads the wall's normal at each, so each foot must be
    /// on the sample's own leg, whose normals point apart.
    #[test]
    fn a_sections_feet_keep_to_the_samples_leg_of_a_narrow_fold() {
        let rows = [[0.0, 10.0], [2e-6, -10.0], [4e-6, 10.0]];
        let points = rows
            .iter()
            .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let around = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(3, 2, points).unwrap();
        let fold = Surface::Nurbs(Arc::new(
            NurbsSurface::new(around, across, net, None).unwrap(),
        ));
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let mut last = None;
        let mut normals = Vec::new();
        for (x, leg) in [(4e-7, 0.1), (3.6e-6, 0.9), (4e-7, 0.1)] {
            let p = Point3::new(x, 0.5, 6.4);
            let at = next_foot(&fold, p, &mut last, budget, &stop).unwrap();
            assert!((at.x - leg).abs() < 1e-6, "{at:?}, want {leg}");
            normals.push(fold.normal(at, [Approach::Below; 2]).unwrap().as_vec());
        }
        assert!(normals[0].dot(normals[1]) < -0.999, "{normals:?}");
        assert!(normals[0].dot(normals[2]) > 0.999, "{normals:?}");
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod off_net_tests {
    use std::sync::Arc;

    use scx_brep::{EdgeId, EdgeUse, UseGeom};
    use scx_curve::{Circle, Curve, Curve2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};

    use super::{
        BooleanError, Outline, RIM_GAP, RIM_SHARE, certified_on, net_record, off_net, stated_record,
    };

    const ZONE: f64 = 1e-5;

    /// The net `(u, v, 1e-4 max(0, u - 1 - 1e-7))` over `0..2` by `0..1`: flat over the unit square,
    /// a face's trim, and turned up a hair past it.
    fn creased() -> Surface {
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0 + 1e-7, 2.0, 2.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [[0.0, 0.0], [1.0 + 1e-7, 0.0], [2.0, 1e-4 * (1.0 - 1e-7)]]
            .iter()
            .flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        let net = Net::new(3, 2, points).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// The unit circle in the square's plane about `(3e-6, 1/2, 0)`, a millionth of a turn about its
    /// point `(1 + 3e-6, 1/2, 0)`: past the crease all along.
    fn arc() -> (Curve, Extent1d) {
        let f = Frame::new(Point3::new(3e-6, 0.5, 0.0), Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(f, Length::from_mm(1.0), Sense::Forward).unwrap();
        (Curve::Circle(c), Extent1d::new(-5e-7, 5e-7).unwrap())
    }

    fn asked(own: f64, evaluations: u64) -> Option<f64> {
        let (c, over) = arc();
        let budget = &mut Budget::new(evaluations);
        off_net(
            (&c, &over),
            &creased(),
            [0.0, own, ZONE],
            budget,
            &Stop::new(),
        )
        .unwrap()
    }

    /// Row PF8605 (t2 1283N): a curve past a face's box stands off the net there, though the face's
    /// part of the net is flat to the bit and the net's foot is `2.9e-10` away. The middle is
    /// `1e-4 (2.9e-6)` over the net's slope, square to it.
    #[test]
    fn a_curve_past_the_box_is_bounded_from_the_net_it_stands_over() {
        let slope = 1e-4_f64;
        let least = slope * 2.9e-6 / (1.0 + slope * slope).sqrt();
        let got = asked(f64::INFINITY, RIM_GAP).unwrap();
        assert!(got >= least * (1.0 - 1e-6), "{got:e} under {least:e}");
        // and no farther than the search's own width
        assert!(got <= least + RIM_SHARE * ZONE, "{got:e}");
    }

    /// The unit square's net `(u, v, 0)`, a line of it at `u = x` from `v = 0.2` to `0.8`, and the
    /// line's use on the net, its image the same line and its bound `1e-12`.
    fn beside(x: f64) -> (Arc<NurbsSurface<3>>, (Curve, Extent1d), EdgeUse) {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]];
        let net = Net::new(2, 2, points.map(|[x, y]| [x, y, 0.0]).to_vec()).unwrap();
        let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let line = NurbsCurve::new(knots(), vec![[x, 0.2, 0.0], [x, 0.8, 0.0]], None).unwrap();
        let image = NurbsCurve::new(knots(), vec![[x, 0.2], [x, 0.8]], None).unwrap();
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(image)),
            interval,
        };
        let mut u = EdgeUse::new(EdgeId::from_raw(1), Sense::Forward, geom);
        let sure = stated_record(Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(1e-12),
            method: Method::Interval,
            reads: Reads::NONE,
        });
        u.bound = Some(sure.unwrap());
        (Arc::new(net), (Curve::Nurbs(Arc::new(line)), interval), u)
    }

    /// Row PF8605 (t2 1294F): a use whose image runs past the end of its net is certified against the
    /// net's continuation, and proves nothing of the net: not the figure the edge has, larger or
    /// smaller than the use's, nor one where the search may do no work. On the net and at its very end
    /// the use's bound stands, whatever the search may do.
    #[test]
    fn a_use_past_the_end_of_its_net_proves_nothing_of_it() {
        let (net, (line, over), u) = beside(1.0 + 3e-6);
        let surface = Surface::Nurbs(Arc::clone(&net));
        let own = certified_on(&u, &surface);
        assert_eq!(own, f64::INFINITY);
        // the figure is the line's distance from the square's side
        let true_to = |d: f64| (d - 3e-6).abs() < 1e-9;
        let flat = Plane::new(Frame::WORLD);
        let outline = Outline::new(&net, &net.domain(), &flat, 0.0, ZONE).unwrap();
        let d = outline.within(&line, &over, &Stop::new()).unwrap();
        assert!(true_to(own.min(d)), "{d:e}");
        for had in [1e-11, 1e-12, 1e-14] {
            assert!(own > had, "the use is not taken to prove {had:e}");
            let asked = |evaluations: u64| {
                let budget = &mut Budget::new(evaluations);
                let states = [had, own, ZONE];
                off_net((&line, &over), &surface, states, budget, &Stop::new()).unwrap()
            };
            let got = asked(RIM_GAP).unwrap();
            assert!(got >= 3e-6 * (1.0 - 1e-9), "{got:e} with {had:e}");
            assert!(got <= 3e-6 + RIM_SHARE * ZONE, "{got:e} with {had:e}");
            let none = asked(0);
            assert!(none.is_none_or(|d| d >= 3e-6 * (1.0 - 1e-9)), "{none:?}");
        }
        for x in [1.0 - 3e-6, 1.0] {
            let (net, (line, over), u) = beside(x);
            let surface = Surface::Nurbs(net);
            let own = certified_on(&u, &surface);
            assert_eq!(own, 1e-12);
            let states = [1e-14, own, ZONE];
            let none = &mut Budget::new(0);
            let got = off_net((&line, &over), &surface, states, none, &Stop::new());
            assert_eq!(got.unwrap(), Some(1e-12));
        }
    }

    /// A search stopped at once leaves the use's certified bound, or, with none, no figure and the
    /// debt. A stop asked for is the caller's.
    #[test]
    fn a_search_cut_short_keeps_the_uses_bound_or_owes_the_proof() {
        assert_eq!(asked(6e-6, 0), Some(6e-6));
        let none = asked(f64::INFINITY, 0);
        assert_eq!(none, None);
        let sure = Basis::Certified(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: Length::ZERO,
            method: Method::Interval,
            reads: Reads::NONE,
        });
        let record = net_record(sure, none).unwrap();
        assert!(record.stated().is_none(), "{record:?}");
        assert_eq!(record.basis, Basis::Sampled { owed: Owed::NetGap });
        let kept = net_record(sure, Some(3e-6)).unwrap();
        assert_eq!(kept.stated().unwrap().length().mm(), 3e-6);
        assert!(matches!(kept.basis, Basis::Certified(_)));
        // a figure beside a debt is raised and the debt kept
        let owed = net_record(record.basis, Some(3e-6)).unwrap();
        assert_eq!(owed.stated().unwrap().length().mm(), 3e-6);
        assert_eq!(owed.basis, record.basis);

        let (stop, (c, over)) = (Stop::new(), arc());
        stop.set();
        let budget = &mut Budget::new(RIM_GAP);
        let stopped = off_net((&c, &over), &creased(), [0.0, 6e-6, ZONE], budget, &stop);
        assert!(matches!(stopped, Err(BooleanError::Cancelled)));
    }
}

#[cfg(test)]
mod slant_shift_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::Point3;

    /// The figure holds of points taken on a moved plane and a moved wall, and is reached where the
    /// plane is square to the axis or leans (row PF8537; [`forms_shift`] since row PF8483).
    /// By the coincidence and by a hundred times it, a thousandth of the radius: at the steepest lean
    /// the ellipse turns on a sixth of the radius, and the figure's own reach is about a twelfth of that.
    #[test]
    fn a_leaning_plane_moves_its_ellipse_by_no_more() {
        let (axis, r) = (Vec3::new(0.0, 0.0, 1.0), 1.0_f64);
        for lean in [0.0_f64, 0.5, 1.0, 1.4] {
            let (sin, cos) = scx_num::fmath::sin_cos(lean);
            let n = Vec3::new(sin, 0.0, cos);
            let mm = Length::from_mm;
            let frame = |z: Vec3, x: Vec3| Frame::new(Point3::ORIGIN, z, x).unwrap();
            let long = Vec3::new(cos, 0.0, -sin);
            let plane = Surface::Plane(Plane::new(frame(n, long)));
            let wall_of = scx_surface::Cylinder::new(frame(axis, Vec3::X), mm(r), Sense::Forward);
            let round = Surface::Cylinder(wall_of.unwrap());
            let curve = if lean == 0.0 {
                let c = scx_curve::Circle::new(frame(n, long), mm(r), Sense::Forward);
                Curve::Circle(c.unwrap())
            } else {
                let at = frame(n, long);
                let e = scx_curve::Ellipse::new(at, mm(r / cos), mm(r), Sense::Forward);
                Curve::Ellipse(e.unwrap())
            };
            let over = Extent1d::new(0.0, TAU).unwrap();
            for [flat, wall] in [
                [0.0, 1e-5],
                [1e-5, 0.0],
                [2e-6, 1e-5],
                [0.0, 1e-3],
                [1e-3, 0.0],
                [2e-4, 1e-3],
            ] {
                let step = 0.05 * f64::max(flat, wall);
                let far = forms_shift([&plane, &round], &curve, over, [flat, wall]).unwrap();
                let mut most = 0.0_f64;
                for (e, d) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                    for k in 0..64 {
                        let u = f64::from(k) * TAU / 64.0;
                        let at = |r: f64, h: f64, u: f64| {
                            let (su, cu) = scx_num::fmath::sin_cos(u);
                            let x = r * cu;
                            Vec3::new(x, r * su, (h - x * sin) / cos)
                        };
                        let q = at(r + e * wall, d * flat, u);
                        let near = (-400..=400)
                            .map(|j| (q - at(r, 0.0, u + f64::from(j) * step)).length())
                            .fold(f64::INFINITY, f64::min);
                        // The samples' own rounding.
                        assert!(
                            near <= far + 1e-14,
                            "{lean} {flat} {wall}: {near:e} > {far:e}"
                        );
                        most = most.max(near);
                    }
                }
                assert!(
                    most >= 0.6 * far,
                    "{lean} {flat} {wall}: {most:e} of {far:e}"
                );
            }
        }
    }
}

#[cfg(test)]
mod planes_shift_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::fmath;
    use scx_num::frame::Frame;

    /// Row PF8316: two planes, each up to its own bound from the face it stands for, move their line
    /// to the far corner of the parallelogram the two strips share; parallel ones have none.
    #[test]
    fn two_planes_bounds_move_their_line_to_the_strips_far_corner() {
        let floor = Vec3::new(0.0, 0.0, 1.0);
        for [a, b] in [[6.8e-7, 0.7e-7], [1e-6, 1e-6], [0.0, 2e-6]] {
            for degrees in [90.0_f64, 96.0, 150.0, 20.0] {
                let (sin, cos) = fmath::sin_cos(degrees.to_radians());
                // the corner solved for: z = a, and y sin + z cos = -b or b
                let far = [-b, b]
                    .map(|d| fmath::hypot((d - a * cos) / sin, a))
                    .into_iter()
                    .fold(0.0, f64::max);
                let got = planes_shift([floor, Vec3::new(0.0, sin, cos)], [a, b]).unwrap();
                // `far` is itself rounded: a few parts in 1e16 of it
                assert!(
                    got > far * (1.0 - 1e-14) && got < far * (1.0 + 1e-12),
                    "{degrees}: {got} for {far}"
                );
            }
        }
        assert_eq!(planes_shift([floor, -floor], [1e-6, 1e-6]), None);
    }

    /// Where the products of the determinant cancel, the figure is no less than the exact one: two
    /// directions turned in their plane and 2e-4 apart, whose floating determinant is 5.55e-14 of
    /// itself too large. Compared exactly, squared and multiplied out.
    #[test]
    fn a_shallow_crossing_of_turned_planes_is_not_understated() {
        let (m, n) = (
            [0.6, 0.8],
            [0.599_839_988_001_066_7, 0.800_119_983_999_200_1],
        );
        let g = 1e-6;
        let normals = [m, n].map(|[x, y]| Vec3::new(x, y, 0.0));
        let got = planes_shift(normals, [g, g]).unwrap();
        let of = Expansion::of;
        let dot = |u: [f64; 2], v: [f64; 2]| of(u[0]).mul(&of(v[0])).add(&of(u[1]).mul(&of(v[1])));
        let det = of(m[0]).mul(&of(n[1])).sub(&of(m[1]).mul(&of(n[0])));
        let sum = dot(m, m).add(&dot(n, n)).add(&of(2.0).mul(&dot(m, n)));
        let least = of(g).mul(&of(g)).mul(&sum);
        let square = |x: f64| of(x).mul(&of(x)).mul(&det).mul(&det);
        assert!(square(got).sub(&least).sign() >= 0, "{got}");
        assert!(square(got * (1.0 - 1e-14)).sub(&least).sign() < 0, "{got}");
        // the floating form the figure had, short of it
        let (cross, along) = (
            normals[0].cross(normals[1]).length(),
            normals[0].dot(normals[1]),
        );
        let short = (2.0 * g * g * (1.0 + along)).sqrt() / cross * (1.0 + gamma(16));
        assert!(square(short).sub(&least).sign() < 0, "{short}");
    }

    /// A crossing with no bound proved states no figure and names the debt; one with a bound keeps
    /// its certificate at the larger figure.
    #[test]
    fn a_crossing_with_no_bound_proved_states_none_and_owes_it() {
        let on = |d: f64| CurveBound::ToSurfaces(Length::from_mm(d)).cert(Reads::NONE);
        let had = || Some(stated_record(on(1e-6)).unwrap());
        let owes = crossing_within(had(), Shift::Unknown).unwrap();
        assert_eq!(owes.basis, Basis::Sampled { owed: Owed::NetGap });
        assert_eq!(owes.stated(), None);
        let acc = Accuracy::new(Length::from_mm(2e-6)).unwrap();
        assert_eq!(
            crossing_within(had(), Shift::Within(acc)),
            Some(stated_record(on(2e-6)).unwrap())
        );
        // one that speaks of the forms' crossing says no less of the faces'
        let to = |d: f64| CurveBound::ToIntersection(Length::from_mm(d)).cert(Reads::NONE);
        assert_eq!(
            crossing_within(Some(stated_record(to(1e-7)).unwrap()), Shift::Within(acc)),
            Some(stated_record(to(2e-6)).unwrap())
        );
        // the distance from each face kept: no certificate, and the crossing's owed
        let kept = crossing_within(had(), Shift::EachFace).unwrap();
        assert_eq!(kept.basis, owes.basis);
        assert_eq!(kept.stated(), had().unwrap().stated());
    }

    /// Row PF8483: a plane `deep` from the axis of a cylinder of radius 5 cuts it in a line. The
    /// cylinder grown and the plane moved, each by up to its own bound, cut in a line no farther
    /// from it than the shift, and nearly that far. A plane that all but touches has no bound, nor
    /// have two equal cylinders whose axes cross, where their ellipses meet.
    #[test]
    fn a_plane_and_a_cylinders_bounds_move_their_line_no_farther_than_the_shift() {
        let frame = |z: Vec3, x: Vec3| Frame::new(Point3::ORIGIN, z, x).unwrap();
        let tube = |z: Vec3, x: Vec3| {
            let r = Length::from_mm(5.0);
            Surface::from(scx_surface::Cylinder::new(frame(z, x), r, Sense::Forward).unwrap())
        };
        let up = tube(Vec3::Z, Vec3::X);
        let over = Extent1d::new(-3.0, 4.0).unwrap();
        let line = |deep: f64| {
            let y = (25.0 - deep * deep).sqrt();
            Curve::Line(scx_curve::Line::new(Point3::new(deep, y, 0.0), Vec3::Z).unwrap())
        };
        let wall = |deep: f64| {
            let at = Frame::new(Point3::new(deep, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
            Surface::from(Plane::new(at))
        };
        for deep in [0.0_f64, 3.0, 4.9, 4.999] {
            for [a, b] in [[4e-6, 3e-6], [0.0, 5e-6], [5e-6, 0.0]] {
                let got = forms_shift([&up, &wall(deep)], &line(deep), over, [a, b]).unwrap();
                let far = [[a, b], [a, -b], [-a, b], [-a, -b]]
                    .map(|[a, b]| {
                        let y = ((5.0 + a) * (5.0 + a) - (deep + b) * (deep + b)).sqrt();
                        fmath::hypot(y - (25.0 - deep * deep).sqrt(), b)
                    })
                    .into_iter()
                    .fold(0.0, f64::max);
                assert!(
                    far <= got && got < 1.3 * far,
                    "{deep} {a} {b}: {got} for {far}"
                );
            }
        }
        // bounds that turn the cylinder's normal within the reach by more than the piece is long
        for (deep, [a, b]) in [(0.0_f64, [0.02, 0.015]), (3.0, [0.02, 0.015])] {
            let short = Extent1d::new(0.0, 1e-3).unwrap();
            let got = forms_shift([&up, &wall(deep)], &line(deep), short, [a, b]).unwrap();
            let y = ((5.0 - a) * (5.0 - a) - (deep + b) * (deep + b)).sqrt();
            let far = fmath::hypot(y - (25.0 - deep * deep).sqrt(), b);
            assert!(far <= got && got < 1.3 * far, "{deep}: {got} for {far}");
        }
        // a bound whose square is under the doubles
        let g = [1e-200, 0.0];
        let tiny = crossing_moved([&up, &wall(3.0)], &line(3.0), Ivl::new(0.0, 1.0), 0.0, g);
        assert!(
            tiny.is_some_and(|d| (1.25e-200..1.3e-200).contains(&d)),
            "{tiny:?}"
        );
        // A cone whose heights run against its frame's axis, `r = 5 - z`, met at a slant: normals
        // `(1, 0, 1)` and `(1, 0, 0.2)`, the plane alone off by `g`. Along the cone `dx = -dz`, and
        // `|dx + 0.2 dz| = sqrt(1.04) g`. The other way round, `r = 5 + z`, it is met steeper.
        let slant = {
            let normal = Vec3::new(1.0, 0.0, 0.2);
            let at = Frame::new(Point3::new(5.0, 0.0, 0.0), normal, Vec3::Y).unwrap();
            Surface::from(Plane::new(at))
        };
        let quarter = core::f64::consts::FRAC_PI_4;
        let cone = |half_angle: f64, sense: Sense| {
            let (at, r) = (frame(Vec3::Z, Vec3::X), Length::from_mm(5.0));
            Surface::from(scx_surface::Cone::new(at, r, half_angle, sense).unwrap())
        };
        let across = scx_curve::Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::Y).unwrap();
        let (across, short) = (Curve::Line(across), Extent1d::new(-1e-6, 1e-6).unwrap());
        let g = 1e-6;
        for (cones, by) in [
            (
                [(quarter, Sense::Reversed), (-quarter, Sense::Forward)],
                0.8,
            ),
            (
                [(quarter, Sense::Forward), (-quarter, Sense::Reversed)],
                1.2,
            ),
        ] {
            let far = 2.08_f64.sqrt() * g / by;
            let got = cones.map(|(half_angle, sense)| {
                let cone = cone(half_angle, sense);
                [
                    forms_shift([&cone, &slant], &across, short, [0.0, g]).unwrap(),
                    forms_shift([&slant, &cone], &across, short, [g, 0.0]).unwrap(),
                ]
            });
            for got in got.into_iter().flatten() {
                assert!(far <= got && got < 1.12 * far, "{by}: {got:e} for {far:e}");
            }
        }
        let near = 5.0 - 1e-6;
        assert_eq!(
            forms_shift([&up, &wall(near)], &line(near), over, [4e-6, 3e-6]),
            None
        );
        // the ellipse of two equal cylinders about z and about x, in the plane x = z
        let across = tube(Vec3::X, Vec3::Y);
        let slant = Vec3::new(0.5_f64.sqrt(), 0.0, 0.5_f64.sqrt());
        let [long, short] = [50.0_f64.sqrt(), 5.0].map(Length::from_mm);
        let normal = slant.cross(Vec3::Y);
        let ellipse = scx_curve::Ellipse::new(frame(normal, slant), long, short, Sense::Forward);
        let ellipse = Curve::Ellipse(ellipse.unwrap());
        let half = Extent1d::new(0.0, core::f64::consts::PI).unwrap();
        assert_eq!(
            forms_shift([&up, &across], &ellipse, half, [4e-6, 3e-6]),
            None
        );
    }
}

#[cfg(test)]
mod kept_holes_tests {
    #![allow(clippy::unwrap_used)]

    use std::collections::BTreeSet;

    use scx_brep::{EdgeId, EdgeUse, UseGeom, VertexId};
    use scx_curve::{Curve2, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_surface::{Plane, Surface};

    use super::{Piece, kept_holes};
    use crate::BooleanError;

    /// A hole of a thousand sides in a square: the walks that find it kept visit each side twice, the
    /// square's once, and pay a unit and ask the stop at every 64 of them, not once before they start.
    /// So a stop or the end of a budget is heard within a large face, one hole though it has.
    #[test]
    fn the_walk_over_a_large_hole_is_paid_for_in_blocks() {
        const HOLE: u32 = 1000;
        let wall = Surface::Plane(Plane::new(Frame::WORLD));
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        // edges 0 to 3 round the square, then the hole's
        let uses: Vec<EdgeUse> = (0..4 + HOLE)
            .map(|k| {
                let line = Line2::new(Point2::new(f64::from(k), 0.0), Vec2::new(1.0, 0.0));
                let geom = UseGeom::Pcurve {
                    curve: Curve2::Line(line.unwrap()),
                    interval: unit,
                };
                EdgeUse::new(EdgeId::from_raw(k), Sense::Forward, geom)
            })
            .collect();
        let run = |of: &[u32]| -> Vec<_> {
            (of.iter())
                .map(|&k| {
                    let edge = EdgeId::from_raw(k);
                    let piece = Piece {
                        edge,
                        reversed: false,
                        shared: false,
                        t: Some(unit),
                        ends: [VertexId::from_raw(k); 2],
                    };
                    (piece, Sense::Forward, &uses[k as usize])
                })
                .collect()
        };
        let [square, hole]: [Vec<u32>; 2] = [(0..4).collect(), (4..4 + HOLE).collect()];
        let loops = [run(&square), run(&hole)];
        let ends = |e: EdgeId, _: Sense| {
            let k = (0..4 + HOLE).find(|&k| EdgeId::from_raw(k) == e)?;
            let next = match k {
                3 => 0,
                k if k == 3 + HOLE => 4,
                k => k + 1,
            };
            Some([k, next].map(VertexId::from_raw))
        };
        let none = BTreeSet::new();
        let walk = |budget: &mut Budget, stop: &Stop| {
            kept_holes(&wall, &loops, ends, &none, &none, budget, stop)
        };
        let mut budget = Budget::unlimited();
        let kept = walk(&mut budget, &Stop::new()).unwrap();
        assert_eq!(kept.keys().copied().collect::<Vec<_>>(), [1]);
        assert_eq!(budget.used(), u64::from(4 + 2 * HOLE) / 64);
        for short in 0..budget.used() {
            let got = walk(&mut Budget::new(short), &Stop::new());
            assert!(
                matches!(got, Err(BooleanError::Exhausted { .. })),
                "{short}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let mut paid = Budget::unlimited();
        assert!(matches!(
            walk(&mut paid, &stop),
            Err(BooleanError::Cancelled)
        ));
        assert_eq!(paid.used(), 0, "heard at the first block");
    }
}

#[cfg(test)]
mod gradients_tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use scx_num::fmath;

    /// Row PF8483: over a box beside each kind of form, the way from the nearest point of the form
    /// to a point of the box is in the box of gradients, one way or the other; and no box is read
    /// where the distance has no gradient, or a cone's other nappe is as near.
    #[test]
    fn a_box_of_gradients_holds_the_way_from_the_form_at_each_of_its_points() {
        let mm = Length::from_mm;
        let at = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, -0.4, 0.8),
            Vec3::new(0.7, 0.2, 0.1),
        )
        .unwrap();
        let out = Sense::Forward;
        let forms = [
            Surface::from(Plane::new(at)),
            scx_surface::Cylinder::new(at, mm(5.0), out).unwrap().into(),
            scx_surface::Sphere::new(at, mm(5.0), out).unwrap().into(),
            scx_surface::Torus::new(at, mm(5.0), mm(2.0), out)
                .unwrap()
                .into(),
            scx_surface::Torus::horn(at, mm(5.0), out).unwrap().into(),
            scx_surface::Cone::new(at, mm(5.0), 0.4, out)
                .unwrap()
                .into(),
            scx_surface::Cone::new(at, mm(5.0), 0.4, Sense::Reversed)
                .unwrap()
                .into(),
            scx_surface::Cone::new(at, mm(5.0), -0.4, Sense::Reversed)
                .unwrap()
                .into(),
            scx_surface::Cone::new(at, mm(5.0), -0.4, out)
                .unwrap()
                .into(),
        ];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for s in &forms {
            let c = s.point(Point2::new(0.2, 0.7));
            for half in [1e-6, 0.05, 0.4] {
                let x = c.map(|c| Ivl::new(c - half, c + half));
                let held = gradients(s, x, half).unwrap_or_else(|| panic!("{half} {s:?}"));
                for k in 0..125_i32 {
                    let step = |k: i32| half * (0.5 * f64::from(k) - 0.99);
                    let q = c + Vec3::new(step(k % 5), step(k / 5 % 5), step(k / 25));
                    let foot = s.point(s.invert_along(q, None, &mut budget, &stop).unwrap());
                    let way = q - foot;
                    if way.length() < 1e-3 * half {
                        continue;
                    }
                    // the foot and the point are rounded at the part's size
                    let slack = 1e-14 / way.length();
                    let way = way * (1.0 / way.length());
                    let holds = |w: Vec3| {
                        [(w.x, held.x), (w.y, held.y), (w.z, held.z)]
                            .iter()
                            .all(|(w, h)| h.lo - slack <= *w && *w <= h.hi + slack)
                    };
                    assert!(
                        holds(way) || holds(-way),
                        "{half} {s:?}: {way:?} in {held:?}"
                    );
                }
            }
            let whole = c.map(|c| Ivl::new(c - 20.0, c + 20.0));
            assert_eq!(
                gradients(s, whole, 0.0).is_some(),
                matches!(s, Surface::Plane(_))
            );
        }
        // beside a cone's apex the other nappe is as near
        let cone = &forms[5];
        let apex = at.origin() + at.z().as_vec() * (-5.0 / fmath::tan(0.4));
        let beside = (apex + at.x().as_vec() * 1e-6).map(Ivl::from);
        assert_eq!(gradients(cone, beside, 1e-5), None);
    }
}

#[cfg(test)]
mod unbounded_tests {
    #![allow(clippy::unwrap_used)]

    use scx_num::cert::{Cert, Claim, Method, Reads, Recorded};
    use scx_num::units::Length;

    use super::stated_record;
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
            assert!(Recorded::measured(Length::from_mm(mm)).is_none());
        }
        assert_eq!(stated_record(cert(0.5)).unwrap().acc.length().mm(), 0.5);
        assert_eq!(
            Recorded::measured(Length::from_mm(0.5))
                .unwrap()
                .acc
                .length()
                .mm(),
            0.5
        );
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
            (Side::B.operand(), made.faces.top),
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        assert!(near <= none && near < 1e-3, "{near} against {none}");
        let at = met(
            ops,
            &draft,
            top_edge(&a.body, a.faces.top, 1.0),
            (Side::B.operand(), made.faces.top),
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        assert!(at >= 1e-3, "{at}");
    }

    /// PF10078: how far an edge ends off a merged point's vertex counts for that edge only, only
    /// at an end the merge holds, and only while the curve still runs to its vertex. A unit
    /// block's top edge, its start vertex moved off the line's end.
    #[test]
    fn an_edges_end_off_its_merged_vertex_counts_only_within_the_zone() {
        let doc = Document::default();
        let zone = doc.resolution().zone().mm();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let made = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap();
        let edge = top_edge(&made.body, made.faces.top, 0.0);
        let other = top_edge(&made.body, made.faces.top, 1.0);
        let read = |by: f64, edge: EdgeId, held: Option<f64>| {
            let mut d = made.body.edit();
            let v = made
                .body
                .edge(top_edge(&made.body, made.faces.top, 0.0))
                .unwrap()
                .start()
                .id();
            d.vertex_mut(v).unwrap().point.y -= by;
            let merged = held.map(|h| (v, h)).into_iter().collect();
            let [low, high] = super::off_merged_ends(&d, &merged, edge, zone);
            assert!(high <= 0.0, "the other end: {high:e}");
            low
        };
        let off = read(1.8e-6, edge, Some(9.0e-6));
        assert!((1.8e-6..1.8001e-6).contains(&off), "{off:e}");
        // farther than its vertex explains: nothing, so the writer's refusal stands
        assert!(read(1.1e-5, edge, Some(9.0e-6)) <= 0.0);
        assert!(read(1.8e-6, edge, Some(f64::NAN)) <= 0.0);
        // no merge there, and an edge that does not end there
        assert!(read(1.8e-6, edge, None) <= 0.0);
        assert!(read(1.8e-6, other, Some(9.0e-6)) <= 0.0);
    }
}

#[cfg(test)]
mod pair_tests {
    use std::collections::BTreeSet;

    use scx_brep::{Document, EdgeId};
    use scx_num::cert::{Basis, Debts, Owed};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_testkit::bodies::made::block;

    use super::{record_decided, record_pair};

    /// A debt never goes on an edge of a solid that takes no part (row `PF9998`), though it is the
    /// pair's own: another edge takes it, and with none left no edge does.
    #[test]
    fn a_solid_apart_is_given_no_debt() {
        let doc = Document::default();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap().body;
        let ids: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        let decided = Basis::Decided {
            owed: Owed::MarchCert,
        };
        for left in [1, 0] {
            let apart: BTreeSet<EdgeId> = ids.iter().copied().skip(left).collect();
            let mut draft = body.edit();
            record_pair(&mut draft, Owed::TraceMargin, &ids[1..], &apart);
            record_decided(&mut draft, decided, &ids[1..], &apart);
            let marked = draft.edges().filter(|e| e.accuracy().is_some());
            let marked: Vec<EdgeId> = marked.map(scx_brep::Edge::id).collect();
            assert_eq!(marked, ids[..left]);
        }
    }

    /// What a face pair's answer owed, the start it does not hold (row PF7637) and the march's
    /// decision are each on the body, whether the pair has one edge or every edge.
    #[test]
    fn every_debt_of_a_pair_is_recorded() {
        let doc = Document::default();
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let body = block(&frame, [Length::from_mm(1.0); 3], &doc).unwrap().body;
        let ids: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
        let owed = Owed::MarchCert;
        for near in [&ids[..1], &ids[..]] {
            let mut draft = body.edit();
            record_decided(&mut draft, Basis::Decided { owed }, near, &BTreeSet::new());
            for owed in [Owed::SampledNode, Owed::StartUnheld] {
                record_pair(&mut draft, owed, near, &BTreeSet::new());
            }
            let on = draft.edges().filter_map(scx_brep::Edge::accuracy);
            let all = on.fold(Debts::default(), |d, r| d.with(Debts::of(r.basis)));
            assert!(all.decided().eq([owed]), "{all:?}");
            let mut sampled: Vec<_> = all.sampled().collect();
            sampled.sort_unstable();
            let mut wants = [Owed::SampledNode, Owed::StartUnheld];
            wants.sort_unstable();
            assert_eq!(sampled, wants);
        }
    }
}

#[cfg(test)]
mod loops_error_tests {
    use std::collections::BTreeSet;

    use scx_brep::{EdgeId, Entity, FaceId, PcurveWriteError};

    use super::{at_nurbs, loops_error};
    use crate::boolean::Interference;
    use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported, NurbsSite};
    use crate::faceface::FaceFace;
    use crate::geom::Side;

    /// A refusal after a foot says where the foot is and, inside, the defect it stands for:
    /// the face whose loop the writer refused and the writer's reason (PF5102: a pipe's corner
    /// after an arc, whose rim stands 1.4e-5 off the next run's cylinder, said only "after a
    /// foot"). Both stages that refuse so are asked.
    #[test]
    fn a_refusal_after_a_foot_holds_the_loop_the_writer_refused() {
        let (foot, face) = (EdgeId::from_raw(20), FaceId::from_raw(3));
        let written = PcurveWriteError::OffSurface {
            edge: EdgeId::from_raw(21),
            at: 1.75,
            miss: 1.4e-5,
        };
        let defect = loops_error(&written, Side::B.operand(), face);
        let feet = BTreeSet::from([(Side::A, foot)]);
        let ff = FaceFace {
            feet: feet.clone(),
            ..FaceFace::default()
        };
        let found = Interference {
            cuts: Vec::new(),
            pairs: Vec::new(),
            points: Vec::new(),
            spans: Vec::new(),
            apart: Vec::new(),
            touched: crate::contact::Touched::default(),
            feet,
            ranged: BTreeSet::new(),
            readings: crate::reading::Readings::default(),
            tangent: Vec::new(),
            pinch: None,
            links: None,
            touches: Vec::new(),
            shortened: Vec::new(),
            shut: Vec::new(),
        };
        for e in [ff.after_feet(defect), found.after_feet(defect)] {
            assert_eq!(
                e,
                BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                    operand: Side::A.operand(),
                    at: Entity::Edge(foot),
                    site: NurbsSite::AfterFoot(BooleanDefect::Loops {
                        operand: Side::B.operand(),
                        face,
                        cause: "pcurve_off_surface",
                    }),
                })
            );
            let said = e.to_string();
            assert!(said.contains("pcurve_off_surface"), "{said}");
            assert!(said.contains(&face.to_string()), "{said}");
        }
    }

    /// A refusal at a NURBS edge or cut face says, inside, the defect it stands for, a lost
    /// walk or a refused loop, with that defect's own face; its text names both places.
    #[test]
    fn a_refusal_at_a_nurbs_rim_holds_its_defect() {
        let (rim, face) = (Entity::Edge(EdgeId::from_raw(20)), FaceId::from_raw(3));
        let operand = Side::A.operand();
        let written = PcurveWriteError::OffSurface {
            edge: EdgeId::from_raw(21),
            at: 1.75,
            miss: 1.4e-5,
        };
        let BooleanError::Defect(refused) = loops_error(&written, operand, face) else {
            panic!("a refused loop is a defect")
        };
        for (defect, cause) in [
            (refused, "pcurve_off_surface"),
            (BooleanDefect::Trace { operand, face }, "lost its way"),
        ] {
            for at in [rim, Entity::Face(face)] {
                let e = at_nurbs(operand, at, defect);
                assert_eq!(
                    e,
                    BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                        operand,
                        at,
                        site: NurbsSite::Imprint(defect),
                    })
                );
                let said = e.to_string();
                for part in [at.to_string(), face.to_string(), cause.to_owned()] {
                    assert!(said.contains(&part), "{said}");
                }
            }
        }
    }
}

#[cfg(test)]
mod pole_fans {
    use scx_num::vector2d::Point2;
    use scx_num::vector3d::Point3;
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::Surface;

    use super::Fan;

    /// A closed double cone's half on a net, apex at the origin: a square of side 2 at `z = 1`
    /// drawn to a point, closed across `u` with no period recorded.
    fn tent() -> Surface {
        let ring = [
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
        ];
        let points = ring
            .iter()
            .flat_map(|&[x, y]| [[0.0, 0.0, 0.0], [x, y, 1.0]])
            .collect();
        let u = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(5, 2, points).unwrap(), None).unwrap();
        assert!(net.period(ParamAxis::U).is_none(), "no period is recorded");
        Surface::from(net)
    }

    /// Places either side of the seam of a net that closes without a period are near each other
    /// round the pole: a curve tangent to the seam has its tangent's place at one end of the
    /// domain and its chord's at the other.
    #[test]
    fn a_closed_nets_places_wrap_at_its_seam() {
        let fan = Fan::new(
            &tent(),
            Point3::ORIGIN,
            Point2::ORIGIN,
            true,
            Some(Point2::new(0.0, 0.1)),
        );
        assert_eq!(fan.period, Some(1.0));
        let (past, before) = (fan.key(0.004, 0.996).1, fan.key(0.996, 0.004).1);
        let (near, far) = (past.min(before), past.max(before));
        assert!(
            (near - 0.008).abs() < 1e-12 && (far - 0.992).abs() < 1e-12,
            "{near} {far}"
        );
    }
}
