// Written for solidcorex. Apache-2.0.
//! The certified gaps of a body (research 74 §28, `CF2a`): each edge against its faces, its
//! uses and its vertices, its own extent, and (under [`Scope::Full`]) the ratio limit.
//!
//! **The allowances are finish's** (09 §3: a vertex is a ball, an edge a tube, distances
//! add), with the reach of a recorded accuracy `max(acc, zone)`:
//!
//! | question | measured | allowed |
//! |---|---|---|
//! | the edge lies on the face | the curve's largest distance from the kind's whole surface | `re` |
//! | the use follows the edge | the pcurve's lift against the curve at the same parameter | `rb` |
//! | a collapsed edge's use | the lift against the vertex | `rb + re + rv` |
//! | the edge ends at its vertex | the curve's end against the vertex | `re + rv` |
//! | the edge is not degenerate | the curve's diameter | above `re` |
//!
//! **Edge against face, without a trimmed gap.** The face's own gap (from the trimmed face)
//! is bounded below by the whole surface's ([`scx_surface::curve_surface_gap`]) and above by
//! the pcurve's ([`scx_surface::pcurve_edge_gap`]: the lift lies in the face). The edge is
//! taken to lie on its face when one of the two upper bounds is within `re`; a finding needs
//! the surface's lower bound past `re`. What neither decides is [`Undecided::EdgeOffFace`]:
//! no trim-restricted gap is built (74 §28 argues why the check does not need one).
//!
//! **A recorded certificate** (04 SP2, 74 §35): under [`Scope::Import`] and
//! [`Scope::Stitched`], a gap the body records with a [`Cert`](scx_num::cert::Cert) of the question's claim whose
//! bound is within the question's allowance is taken as decided, not proved again: a use's
//! [`Claim::PcurveOnSurface`] answers the use (and the face, within `re`), an edge's
//! [`Claim::CurveToIntersection`] or [`Claim::CurveOnSurfaces`] answers its faces. Any other basis, another claim or a
//! bound past the allowance is proved as before. [`Scope::Full`] proves everything.
//!
//! **A builder's proof** (`PF107`): under the same scopes, a use with no recorded bound is
//! taken as decided by a [`UseProof`] its builder handed in ([`crate::check_proved`]) whose
//! values are exactly the use's (its pcurve, the edge's curve and interval, the face's
//! surface) and whose bound is within the zone. The proof answers the use and, as a
//! recorded one does, the face. Only a pcurve writer makes one, of a pcurve it computed, so
//! a pcurve read from a file is always proved here.
//!
//! **A deferred record** (row `PF3242`, notes fast-check-1 D1): a check of an operation's own
//! result ([`Scope::Feature`], [`Scope::Full`]) run in a [`Cx`](scx_brep::op::Cx) under
//! [`Proofs::Defer`](scx_num::cert::Proofs::Defer) ([`DeferredRecords::TakeStated`]) takes a
//! use whose record is [`Basis::Deferred`] with its accuracy within `min(rb, re)` as stated,
//! `[0, acc]`, and lists it with the proof it owes in [`Found::unchecked`] (the pin's
//! `unchecked_faces`): the operation skipped that same refinement-only proof, and proving it
//! here would pay it back. The use is screened first ([`scx_surface::pcurve_seen_gap`]): an
//! image seen farther than the stated accuracy is proved as under Prove, so a gross fault keeps
//! its certified finding. The route is chosen before any proof runs. Where every use of an
//! edge is answered clean, an edge recorded [`Basis::Deferred`] settles its faces the same
//! way. Every other question, and every other basis, is proved in both modes.
//!
//! **Budget** (74 R6): each edge in id order gets an equal share of what is left; what it
//! does not spend passes on. An edge whose share runs out lists what it reached.

use core::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Entity, FaceId, Fin, Use, UseGeom, UseProof};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{Aim, Bracket, GapError, Short, Surface};

use crate::error::CheckError;
use crate::findings::{Finding, Scope, Undecided, VanishingTouch, Why};

/// A bracket that straddles its allowance ends as undecided ([`Why::AtAllowance`]) once it
/// is at most this times the allowance wide: the surface crate's share, one constant.
pub(crate) use scx_surface::NEAR;

/// Pieces a degenerate edge's diameter is first bounded over; doubled twice at most.
const DIAMETER_PIECES: usize = 16;

/// Points a curve's diameter is bounded below by.
const DIAMETER_SAMPLES: usize = 9;

/// The gaps' findings and what they left undecided.
#[derive(Default)]
pub(crate) struct Found {
    pub(crate) list: Vec<Finding>,
    pub(crate) undecided: Vec<Undecided>,
    /// The shared regions read as a touch at a vanishing face's vertex ([`VanishingTouch`]):
    /// the face pairs' alone.
    pub(crate) touches: Vec<VanishingTouch>,
    /// The edges whose gap was taken from a [`Basis::Deferred`] record unproved
    /// ([`DeferredRecords::TakeStated`]), with the proof each owes: one entry per use or edge
    /// record so taken.
    pub(crate) unchecked: Vec<(EdgeId, Owed)>,
}

/// How [`run`] answers a gap whose record is [`Basis::Deferred`] (module doc).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum DeferredRecords {
    /// Proved as every other record is: a check under [`Proofs::Prove`](scx_num::cert::Proofs),
    /// or of a body that is not the operation's own result.
    Prove,
    /// Taken as stated where within its allowance and screened, listed in
    /// [`Found::unchecked`]: a check of an operation's own result under
    /// [`Proofs::Defer`](scx_num::cert::Proofs::Defer).
    TakeStated,
}

/// What a record states, in mm: its accuracy as given, and the zone where there is none
/// (row `PF2744`). The one reading of an entity's record in the check: an edge, a vertex or
/// a use with no record lies within the body's resolution (`scx_brep::Edge::accuracy`), not
/// on its geometry exactly, so `None` is never read as 0. A proof that bounds a distance by
/// records reads them so ([`trim_bound`]); an allowance floors them at the zone too
/// ([`reach`]).
pub(crate) fn stated(recorded: Option<&Recorded>, zone: f64) -> f64 {
    recorded.map_or(zone, |r| r.acc.length().mm())
}

/// The reach of a recorded accuracy: finish's rule, [`stated`] and at least the zone.
pub(crate) fn reach(recorded: Option<&Recorded>, res: Resolution) -> f64 {
    reach_mm(recorded, res.zone().mm())
}

/// [`reach`] with the zone in mm, for readers handed the zone alone.
pub(crate) fn reach_mm(recorded: Option<&Recorded>, zone: f64) -> f64 {
    stated(recorded, zone).max(zone)
}

/// The allowance [`run`] proves use `u`'s lift within, in mm (module doc's table): the
/// pcurve's image against its edge's curve at the same parameter within the use's reach
/// `rb`; a collapsed edge's use against its point within `rb + re + rv`. The certified
/// bound on a trim's distance from its edge wherever the body passes its gaps (a cross
/// proof reads the gaps as holding, as it reads every record), whatever the records say:
/// a record under it (one smaller than the zone, or an edge's where the use's bound is
/// larger) is not proved (row `PF2744`).
pub(crate) fn allowance(u: Use<'_>, zone: f64) -> f64 {
    let rb = reach_mm(u.bound(), zone);
    let e = u.edge();
    match e.shape() {
        EdgeShape::Curve { .. } => rb,
        EdgeShape::Collapsed => {
            rb + reach_mm(e.accuracy(), zone) + reach_mm(e.start().accuracy(), zone)
        }
    }
}

/// A certified bound, in mm, on how far use `u`'s trim (its pcurve's image) lies from its
/// edge's curve at the same parameter (a collapsed edge's: from its point), raised to the
/// largest of the `records` a reader takes the distance at (row `PF2744`). The certified
/// part is the gaps' [`allowance`], or the lift measured ([`lift`]) where smaller: no
/// record caps it, since none is proved under the allowance. The records only raise it:
/// any value past a bound is one too, and a band laid at the records' width keeps the reach
/// it had (rig 1207's corner rims, 26766's shell corner). The lift is measured only where
/// the records' largest is under the allowance, decided up front by the records alone, not
/// after a failure. `None` where the bound is not finite.
// perf: one lift search per use whose records are under its allowance (any term missing,
// a record under the zone, or an edge record under a larger use bound), at every banded
// edge, edge ball and half-space rim (most made bodies). Figures in docs/research/88
// "edge-acc-1 slice 1" and "edge-acc-2 slice 1".
pub(crate) fn trim_bound<'r>(
    u: Use<'_>,
    records: impl IntoIterator<Item = Option<&'r Recorded>>,
    zone: f64,
) -> Option<f64> {
    let given = records
        .into_iter()
        .fold(0.0f64, |g, r| g.max(r.map_or(0.0, |r| r.acc.length().mm())));
    let allowed = allowance(u, zone);
    let b = if given >= allowed {
        given
    } else {
        given.max(lift(u, zone).map_or(allowed, |g| g.min(allowed)))
    };
    Some(b).filter(|b| b.is_finite())
}

/// How much work [`lift`] may spend on one use: a bound on the work, not a tolerance.
const LIFT_WORK: u64 = 100_000;

/// The share of the zone [`lift`] narrows its bracket to: a choice of method (the bound
/// holds at any width), not a tolerance. A lift within a quarter of the zone leaves a band's
/// least bound, `2 acc + acc'` (`band::least_of`), at three quarters of it, under the
/// allowance. A thousandth of the zone cost up to four times the check of a NURBS pair for no
/// verdict gained (docs/research/88 "edge-acc-1 slice 1").
const LIFT_WIDTH: f64 = 0.25;

/// A certified bound, in mm, on how far use `u`'s pcurve image lies from its edge's curve at
/// the same parameter (the lift [`run`] proves within the use's reach), searched until its
/// bracket is [`LIFT_WIDTH`] of the zone wide: where a proof needs the distance and the body
/// states only that it is within the zone ([`trim_bound`]). A collapsed edge's use is
/// measured against its point. `None` for a curve edge's use with no pcurve, or a search
/// that does not end in its work.
pub(crate) fn lift(u: Use<'_>, zone: f64) -> Option<f64> {
    let mut budget = Budget::new(LIFT_WORK);
    let stop = Stop::new();
    let surface = u.face().surface();
    let r = match u.edge().shape() {
        EdgeShape::Curve { curve, interval } => {
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                return None;
            };
            scx_surface::pcurve_edge_gap(
                surface,
                pc,
                curve,
                interval,
                Aim::Width(LIFT_WIDTH * zone),
                &mut budget,
                &stop,
            )
        }
        // A collapsed edge's use against its point, decided at the same width.
        EdgeShape::Collapsed => lift_gap(
            surface,
            lift_of(u),
            Target::Point(u.edge().start().point()),
            LIFT_WIDTH * zone,
            &mut budget,
            &stop,
        ),
    };
    Some(r.ok()?.upper()).filter(|b| b.is_finite())
}

/// Every gap of `body`, the edges sharing what is left of `budget`: of every edge, or under
/// [`Scope::Feature`] with `only` of the edges `only` names alone (an edit's, `check_since`),
/// with the ratio limit of every edge and vertex either way.
pub(crate) fn run(
    body: &Brep,
    scope: Scope,
    proved: &[UseProof],
    only: Option<&[EdgeId]>,
    deferred: DeferredRecords,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let res = body.resolution();
    let mut out = Found::default();
    if scope.own_result() {
        wide(body, res, &mut out);
    }
    let mut by_edge: BTreeMap<EdgeId, Vec<&UseProof>> = BTreeMap::new();
    if !scope.own_result() {
        for p in proved {
            by_edge.entry(p.edge()).or_default().push(p);
        }
    }
    let edges: Vec<Edge<'_>> = match only {
        Some(ids) => ids.iter().filter_map(|&e| body.edge(e)).collect(),
        None => body.edges().collect(),
    };
    // Only an operation's own result takes a deferred record as stated.
    let deferred = if scope.own_result() {
        deferred
    } else {
        DeferredRecords::Prove
    };
    each_edge(
        edges, res, scope, &by_edge, deferred, budget, stop, &mut out,
    )?;
    Ok(out)
}

/// The gaps of the edges `only` alone ([`run`]'s per-edge questions under [`Scope::Full`],
/// no ratio limit), the edges sharing what is left of `budget`.
pub(crate) fn run_on(
    body: &Brep,
    only: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Found, CheckError> {
    let mut out = Found::default();
    let edges: Vec<Edge<'_>> = only.iter().filter_map(|&e| body.edge(e)).collect();
    let none = BTreeMap::new();
    each_edge(
        edges,
        body.resolution(),
        Scope::Full,
        &none,
        DeferredRecords::Prove,
        budget,
        stop,
        &mut out,
    )?;
    Ok(out)
}

/// `edges`' questions in order, each getting an equal share of what is left of `budget`.
#[allow(clippy::too_many_arguments)]
fn each_edge(
    edges: Vec<Edge<'_>>,
    res: Resolution,
    scope: Scope,
    by_edge: &BTreeMap<EdgeId, Vec<&UseProof>>,
    deferred: DeferredRecords,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let n = edges.len();
    for (i, edge) in edges.into_iter().enumerate() {
        stop.check().map_err(|_| CheckError::Cancelled)?;
        let share = budget.remaining() / (n - i) as u64;
        let mut sub = Budget::new(share);
        let proofs = by_edge.get(&edge.id()).map_or(&[][..], Vec::as_slice);
        edge_gaps(edge, res, scope, proofs, deferred, &mut sub, stop, out)?;
        // A share is at most what is left, so this charge fits.
        let _ = budget.charge(sub.used().min(share));
    }
    Ok(())
}

/// The ratio limit (09 §6), free: an edge's recorded accuracy at or past 1000 zones, a
/// vertex's past twice that (the pin's Test #82 with `GROWTH_PAST_RATIO`; from once to twice
/// it the vertex is held by its clearance, [`crate::tube`]).
fn wide(body: &Brep, res: Resolution, out: &mut Found) {
    let limit = crate::tube::limit(res);
    let over = |r: Option<&Recorded>| {
        r.map(|r| r.acc.length())
            .filter(|acc| acc.mm().partial_cmp(&limit) != Some(Ordering::Less))
    };
    let past = crate::tube::PAST_RATIO * limit;
    for v in body.vertices() {
        if let Some(accuracy) = v.accuracy().map(|r| r.acc.length())
            && accuracy.mm() > past
        {
            out.list.push(Finding::WideVertex {
                vertex: v.id(),
                accuracy,
                limit: Length::from_mm(past),
            });
        }
    }
    for e in body.edges() {
        if let Some(accuracy) = over(e.accuracy()) {
            out.list.push(Finding::WideEdge {
                edge: e.id(),
                accuracy,
                limit: Length::from_mm(limit),
            });
        }
    }
}

/// How a bracket stands against its allowance.
#[derive(Clone, Copy)]
enum Verdict {
    Clean(Bracket),
    Over(Bracket),
    Open(Bracket, Why),
    Procedural,
    NotFinite,
}

impl Verdict {
    /// The best upper bound known, where there is one.
    fn upper(self) -> Option<f64> {
        match self {
            Self::Clean(b) | Self::Over(b) | Self::Open(b, _) => Some(b.upper()),
            Self::Procedural | Self::NotFinite => None,
        }
    }
}

/// `b` against `allowed`, `why` when it straddles.
fn against(b: Bracket, allowed: f64, why: Why) -> Verdict {
    match b.exceeds(allowed) {
        Some(true) => Verdict::Over(b),
        Some(false) => Verdict::Clean(b),
        None => Verdict::Open(b, why),
    }
}

/// A gap search's result against `allowed`; a reached bracket still counts.
fn verdict(r: Result<Bracket, GapError>, allowed: f64) -> Result<Verdict, CheckError> {
    match r {
        Ok(b) => Ok(against(b, allowed, Why::AtAllowance)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(CheckError::Cancelled),
        Err(GapError::Undecided { reached, why }) => Ok(against(
            reached,
            allowed,
            match why {
                Short::Exhausted(_) => Why::Exhausted,
                _ => Why::Precision,
            },
        )),
        Err(GapError::Procedural) => Ok(Verdict::Procedural),
        Err(_) => Ok(Verdict::NotFinite),
    }
}

/// Whether `claim`, of an edge use, bounds its pcurve's lift from the edge's curve.
const fn on_edge(claim: Claim) -> bool {
    match claim {
        Claim::PcurveOnSurface => true,
        Claim::CurveToIntersection
        | Claim::CurveOnSurfaces
        | Claim::NetToDefinition
        | Claim::EndsAtVertex(_)
        | Claim::Outward
        | Claim::BackwardTangent
        | Claim::CutAtBoundary => false,
    }
}

/// Whether `claim`, of an edge, bounds its curve's distance from each of its faces.
const fn on_faces(claim: Claim) -> bool {
    match claim {
        Claim::CurveToIntersection | Claim::CurveOnSurfaces => true,
        Claim::PcurveOnSurface
        | Claim::NetToDefinition
        | Claim::EndsAtVertex(_)
        | Claim::Outward
        | Claim::BackwardTangent
        | Claim::CutAtBoundary => false,
    }
}

/// The bracket `[0, bound]` of a recorded certificate of `claim` whose bound is within
/// `allowed`, where `scope` takes one as decided; `None` when the question must be proved.
fn certified(
    recorded: Option<&Recorded>,
    answers: fn(Claim) -> bool,
    allowed: f64,
    scope: Scope,
) -> Option<Bracket> {
    if scope.own_result() {
        return None;
    }
    let Basis::Certified(cert) = recorded?.basis else {
        return None;
    };
    let bound = cert.bound.mm();
    (answers(cert.claim) && bound <= allowed)
        .then(|| Bracket::new(0.0, bound))
        .flatten()
}

/// The bracket `[0, bound]` of the builder's proof of `u`, a use with no recorded bound:
/// one of `proofs` of exactly the use's values, with a bound within the zone. `proofs` are
/// only ever given under [`Scope::Import`] and [`Scope::Stitched`].
fn builder_proved(
    proofs: &[&UseProof],
    u: Use<'_>,
    surface: &Surface,
    curve: &Curve,
    interval: &Extent1d,
    res: Resolution,
) -> Option<Bracket> {
    if proofs.is_empty() || u.bound().is_some() {
        return None;
    }
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        return None;
    };
    let cert = proofs
        .iter()
        .find_map(|p| p.cert_for(surface, curve, interval, pc))?;
    let bound = cert.bound.mm();
    (on_edge(cert.claim) && bound <= res.zone().mm())
        .then(|| Bracket::new(0.0, bound))
        .flatten()
}

const fn decide(allowance: f64) -> Aim {
    Aim::Decide {
        allowance,
        width: NEAR * allowance,
    }
}

#[allow(clippy::too_many_arguments)]
fn edge_gaps(
    edge: Edge<'_>,
    res: Resolution,
    scope: Scope,
    proofs: &[&UseProof],
    deferred: DeferredRecords,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Found,
) -> Result<(), CheckError> {
    let id = edge.id();
    let re = reach(edge.accuracy(), res);
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        let v = edge.start();
        let (p, rv) = (v.point(), reach(v.accuracy(), res));
        for u in edge.uses() {
            let rb = reach(u.bound(), res);
            let allowed = rb + re + rv;
            let lift = lift_of(u);
            let r = lift_gap(
                u.face().surface(),
                lift,
                Target::Point(p),
                allowed,
                budget,
                stop,
            );
            use_verdict(id, u.fin(), allowed, verdict(r, allowed)?, out);
        }
        return Ok(());
    };
    // The ends against their vertices.
    for (v, at) in [(edge.start(), interval.min()), (edge.end(), interval.max())] {
        let allowed = re + reach(v.accuracy(), res);
        let _ = budget.charge(1);
        match scx_surface::vertex_curve_gap(v.point(), curve, at) {
            Ok(gap) => match gap.exceeds(allowed) {
                Some(true) => out.list.push(Finding::VertexOffEdge {
                    vertex: v.id(),
                    edge: id,
                    at,
                    gap,
                    allowed: Length::from_mm(allowed),
                }),
                Some(false) => {}
                None => out.undecided.push(Undecided::VertexOffEdge {
                    vertex: v.id(),
                    edge: id,
                    at,
                    gap,
                    allowed: Length::from_mm(allowed),
                    why: Why::Precision,
                }),
            },
            Err(_) => out.undecided.push(Undecided::NotFinite {
                edge: id,
                face: None,
            }),
        }
    }
    // The uses, and through them the faces; a seam's two uses share their face's answer.
    let mut faces: Vec<(FaceId, Option<f64>)> = Vec::new();
    let mut uses_clean = true;
    for u in edge.uses() {
        let surface = u.face().surface();
        let rb = reach(u.bound(), res);
        let stated = match deferred {
            DeferredRecords::TakeStated => stated_deferred(u, surface, curve, interval, rb.min(re)),
            DeferredRecords::Prove => None,
        };
        let p = if let Some((b, owed)) = stated {
            out.unchecked.push((id, owed));
            Verdict::Clean(b)
        } else {
            match certified(u.bound(), on_edge, rb, scope)
                .or_else(|| builder_proved(proofs, u, surface, curve, interval, res))
            {
                Some(b) => Verdict::Clean(b),
                None => use_gap(surface, u, curve, interval, rb, re, budget, stop)?,
            }
        };
        uses_clean &= matches!(p, Verdict::Clean(_));
        use_verdict(id, u.fin(), rb, p, out);
        let face = u.face().id();
        let best = p.upper();
        match faces.iter_mut().find(|(f, _)| *f == face) {
            Some((_, b)) => *b = min_opt(*b, best),
            None => faces.push((face, best)),
        }
    }
    let by_record = certified(edge.accuracy(), on_faces, re, scope).is_some();
    // An edge recorded Deferred states its distance from its faces within `re` (its reach is
    // at least its accuracy): taken for a face no use settled, where the uses left no fault
    // to look into, and listed once it settles one.
    let edge_stated = match deferred {
        DeferredRecords::TakeStated if uses_clean => {
            edge.accuracy().and_then(|r| r.basis.deferred())
        }
        _ => None,
    };
    for (face, through_use) in faces {
        if by_record || through_use.is_some_and(|b| b <= re) {
            continue;
        }
        if let Some(owed) = edge_stated {
            out.unchecked.push((id, owed));
            continue;
        }
        let Some(surface) = edge
            .uses()
            .find(|u| u.face().id() == face)
            .map(|u| u.face().surface())
        else {
            continue;
        };
        let r = scx_surface::curve_surface_gap(curve, interval, surface, decide(re), budget, stop);
        let allowed = Length::from_mm(re);
        match verdict(r, re)? {
            Verdict::Clean(_) => {}
            Verdict::Over(gap) => out.list.push(Finding::EdgeOffFace {
                edge: id,
                face,
                gap,
                allowed,
            }),
            Verdict::Open(gap, why) => out.undecided.push(Undecided::EdgeOffFace {
                edge: id,
                face,
                gap,
                allowed,
                why,
            }),
            Verdict::Procedural => out.undecided.push(Undecided::Procedural { edge: id, face }),
            Verdict::NotFinite => out.undecided.push(Undecided::NotFinite {
                edge: id,
                face: Some(face),
            }),
        }
    }
    degenerate(id, curve, interval, re, budget, out);
    Ok(())
}

/// The bracket `[0, acc]` of use `u`'s record where it is [`Basis::Deferred`] with its accuracy
/// within `allowed` (`min(rb, re)`: a stated bound between `re` and `rb` would leave the face's
/// question open and buy a curve-to-surface search instead), and the proof the record owes;
/// `None` where the use is proved. Screened first: a pcurve image seen
/// ([`scx_surface::pcurve_seen_gap`]) farther from the curve than the stated accuracy, or one
/// the screen cannot read, is proved, so a fault keeps its certified finding. The screen picks
/// the route before any proof runs; it decides no finding.
// perf: the screen's 16 point evaluations a span, on each Deferred use read under Defer
// (PF3242 figures in docs/research/88 "fast-check-2").
fn stated_deferred(
    u: Use<'_>,
    surface: &Surface,
    curve: &Curve,
    interval: &Extent1d,
    allowed: f64,
) -> Option<(Bracket, Owed)> {
    let r = u.bound()?;
    let owed = r.basis.deferred()?;
    let acc = r.acc.length().mm();
    if acc > allowed {
        return None;
    }
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        return None;
    };
    let seen = scx_surface::pcurve_seen_gap(surface, pc, curve, interval)?;
    if seen.mm() > acc {
        return None;
    }
    Some((Bracket::new(0.0, acc)?, owed))
}

fn min_opt(a: Option<f64>, b: Option<f64>) -> Option<f64> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// A curve edge's use against the edge, to `rb`. Where the use's bound is wider than the
/// edge's, the search aims at the edge's reach first: a lift within it settles the face too.
#[allow(clippy::too_many_arguments)]
fn use_gap(
    surface: &Surface,
    u: Use<'_>,
    curve: &Curve,
    interval: &Extent1d,
    rb: f64,
    re: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Verdict, CheckError> {
    let run = |a: f64, budget: &mut Budget| -> Result<Bracket, GapError> {
        match u.geom() {
            UseGeom::Pcurve { curve: pc, .. } => {
                scx_surface::pcurve_edge_gap(surface, pc, curve, interval, decide(a), budget, stop)
            }
            UseGeom::Point(p) => lift_gap(
                surface,
                Lift::Point(*p),
                Target::Curve(curve, interval),
                a,
                budget,
                stop,
            ),
        }
    };
    let first = rb.min(re);
    let v = verdict(run(first, budget), rb)?;
    if first < rb
        && let Verdict::Open(..) = v
    {
        return verdict(run(rb, budget), rb);
    }
    Ok(v)
}

fn use_verdict(edge: EdgeId, fin: Fin, allowed: f64, v: Verdict, out: &mut Found) {
    let allowed = Length::from_mm(allowed);
    match v {
        Verdict::Clean(_) => {}
        Verdict::Over(gap) => out.list.push(Finding::PcurveOffEdge {
            edge,
            fin,
            gap,
            allowed,
        }),
        Verdict::Open(gap, why) => out.undecided.push(Undecided::PcurveOffEdge {
            edge,
            fin,
            gap,
            allowed,
            why,
        }),
        Verdict::Procedural => out.undecided.push(Undecided::Procedural {
            edge,
            face: fin.face,
        }),
        Verdict::NotFinite => out.undecided.push(Undecided::NotFinite {
            edge,
            face: Some(fin.face),
        }),
    }
}

/// What a use lifts from its face.
#[derive(Clone, Copy)]
enum Lift<'a> {
    Pcurve(&'a Curve2, Extent1d),
    Point(Point2),
}

fn lift_of(u: Use<'_>) -> Lift<'_> {
    match u.geom() {
        UseGeom::Pcurve { curve, interval } => Lift::Pcurve(curve, *interval),
        UseGeom::Point(p) => Lift::Point(*p),
    }
}

/// What the lift is measured against.
#[derive(Clone, Copy)]
enum Target<'a> {
    Point(Point3),
    Curve(&'a Curve, &'a Extent1d),
}

/// A piece of a lift search: its range and the upper bound over it.
struct Piece {
    a: f64,
    b: f64,
    upper: f64,
    /// The distance's lower bound at the piece's middle.
    low: f64,
}

impl PartialEq for Piece {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for Piece {}
impl PartialOrd for Piece {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for Piece {
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper
            .total_cmp(&o.upper)
            .then_with(|| o.a.total_cmp(&self.a))
    }
}

fn ivl_box(e: Option<scx_num::extent3d::Extent3d>) -> Option<[Ivl; 3]> {
    e.map(|e| {
        let (lo, hi) = (e.min(), e.max());
        [
            Ivl::new(lo.x, hi.x),
            Ivl::new(lo.y, hi.y),
            Ivl::new(lo.z, hi.z),
        ]
    })
}

fn norm(v: [Ivl; 3]) -> Ivl {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// The pcurve's points over `t`. A line's coordinate that is constant, or the parameter
/// itself or its negative, is exact: a collapsed side's pcurve runs on the surface's domain
/// from corner to corner, and outward rounding would take it past the net there, where the
/// surface has no control hull to bound it by.
fn image_over(pc: &Curve2, t: Ivl) -> Point2<Ivl> {
    let p = pc.point_over(t);
    let Curve2::Line(l) = pc else { return p };
    let (o, d) = (l.origin(), l.direction());
    let exact = |o: f64, d: f64, rounded: Ivl| match (o, d) {
        (_, 0.0) => Ivl::from(o),
        (0.0, 1.0) => t,
        (0.0, -1.0) => -t,
        _ => rounded,
    };
    Point2::new(exact(o.x, d.x, p.x), exact(o.y, d.y, p.y))
}

/// The enclosed distance between the lift and the target over `t`.
fn lift_at(surface: &Surface, lift: Lift<'_>, target: Target<'_>, t: Ivl) -> Option<Ivl> {
    let uv = match lift {
        Lift::Pcurve(pc, _) => image_over(pc, t),
        Lift::Point(p) => Point2::new(Ivl::from(p.x), Ivl::from(p.y)),
    };
    let s = ivl_box(
        Extent2d::from_corners(Point2::new(uv.x.lo, uv.y.lo), Point2::new(uv.x.hi, uv.y.hi))
            .and_then(|e| surface.box_over(e)),
    )?;
    let c = match target {
        Target::Point(p) => [Ivl::from(p.x), Ivl::from(p.y), Ivl::from(p.z)],
        Target::Curve(c, _) => {
            let p = c.point_over(t);
            [p.x, p.y, p.z]
        }
    };
    let d = norm([s[0] - c[0], s[1] - c[1], s[2] - c[2]]);
    (d.lo.is_finite() && d.hi.is_finite()).then_some(d)
}

/// The largest distance of a use's lift from `target`, by branch and bound on the direct
/// enclosure (first order: these are short, or constant, lifts), to
/// [`decide`]`(allowed)`, one budget unit per piece.
fn lift_gap(
    surface: &Surface,
    lift: Lift<'_>,
    target: Target<'_>,
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Bracket, GapError> {
    let range = match (lift, target) {
        (Lift::Pcurve(_, i), _) | (Lift::Point(_), Target::Curve(_, &i)) => (i.min(), i.max()),
        (Lift::Point(_), Target::Point(_)) => (0.0, 0.0),
    };
    let width = NEAR * allowed;
    let mut lower = 0.0_f64;
    let mut heap = BinaryHeap::new();
    // A piece's evaluation fails short (`Some`) or not finite (`None`).
    let eval = |a: f64, b: f64, budget: &mut Budget| -> Result<Piece, Option<Short>> {
        budget.charge(1).map_err(|e| Some(Short::Exhausted(e)))?;
        let at = lift_at(surface, lift, target, Ivl::from(0.5 * (a + b))).ok_or(None)?;
        let over = lift_at(surface, lift, target, Ivl::new(a, b)).ok_or(None)?;
        Ok(Piece {
            a,
            b,
            upper: over.hi,
            low: at.lo.max(0.0),
        })
    };
    let short = |reached: Option<Bracket>, why: Option<Short>| match (reached, why) {
        (Some(reached), Some(why)) => GapError::Undecided { reached, why },
        _ => GapError::NotFinite,
    };
    let first = eval(range.0, range.1, budget)
        .map_err(|why| short(Bracket::new(0.0, f64::INFINITY), why))?;
    lower = lower.max(first.low);
    heap.push(first);
    loop {
        let upper = heap.peek().map_or(0.0, |p| p.upper).max(lower);
        let reached = Bracket::new(lower, upper).ok_or(GapError::NotFinite)?;
        if reached.exceeds(allowed).is_some() || reached.width() <= width {
            return Ok(reached);
        }
        if stop.is_set() {
            return Err(short(Some(reached), Some(Short::Stopped)));
        }
        let Some(top) = heap.pop() else {
            return Ok(reached);
        };
        let m = 0.5 * (top.a + top.b);
        if !(top.a < m && m < top.b) {
            return Err(short(Some(reached), Some(Short::Precision)));
        }
        for (a, b) in [(top.a, m), (m, top.b)] {
            let p = eval(a, b, budget).map_err(|why| short(Some(reached), why))?;
            lower = lower.max(p.low);
            heap.push(p);
        }
    }
}

/// A curve edge no wider than its reach (74 Q5). Its diameter is bounded below by points and
/// above by the farthest pair of piece boxes; a lower bound past the reach (every real edge)
/// ends it at once.
fn degenerate(
    edge: EdgeId,
    curve: &Curve,
    interval: &Extent1d,
    re: f64,
    budget: &mut Budget,
    out: &mut Found,
) {
    let (lo, hi) = (interval.min(), interval.max());
    let at = |k: usize, n: usize| lo + (hi - lo) * (k as f64 / n as f64);
    let point = |t: Ivl| {
        let p = curve.point_over(t);
        [p.x, p.y, p.z]
    };
    let samples: Vec<[Ivl; 3]> = (0..DIAMETER_SAMPLES)
        .map(|k| point(Ivl::from(at(k, DIAMETER_SAMPLES - 1))))
        .collect();
    let _ = budget.charge(DIAMETER_SAMPLES as u64);
    let mut lower = 0.0_f64;
    for p in [samples.first(), samples.get(DIAMETER_SAMPLES / 2)]
        .into_iter()
        .flatten()
    {
        for q in &samples {
            let d = norm([p[0] - q[0], p[1] - q[1], p[2] - q[2]]);
            if d.lo.is_finite() {
                lower = lower.max(d.lo);
            }
        }
    }
    if lower > re {
        return;
    }
    let allowed = Length::from_mm(re);
    let mut upper = f64::INFINITY;
    let mut n = DIAMETER_PIECES;
    for _ in 0..3 {
        if budget.charge(n as u64).is_err() {
            break;
        }
        let boxes: Vec<[Ivl; 3]> = (0..n)
            .map(|k| point(Ivl::new(at(k, n), at(k + 1, n))))
            .collect();
        let mut far = 0.0_f64;
        for (i, a) in boxes.iter().enumerate() {
            for b in boxes.iter().skip(i) {
                // The farthest two points of the boxes: per axis the larger end difference.
                let axis = |a: Ivl, b: Ivl| {
                    let x = (b - Ivl::from(a.lo)).hi.max((a - Ivl::from(b.lo)).hi);
                    Ivl::from(x.max(0.0))
                };
                far = far.max(norm([axis(a[0], b[0]), axis(a[1], b[1]), axis(a[2], b[2])]).hi);
            }
        }
        upper = upper.min(if far.is_nan() { f64::INFINITY } else { far });
        if upper <= re {
            break;
        }
        n *= 2;
    }
    match Bracket::new(lower, upper.max(lower)) {
        Some(extent) if upper <= re => out.list.push(Finding::DegenerateEdge {
            edge,
            extent,
            allowed,
        }),
        Some(extent) => out.undecided.push(Undecided::DegenerateEdge {
            edge,
            extent,
            allowed,
            why: if upper.is_finite() {
                Why::Enclosure
            } else {
                Why::Exhausted
            },
        }),
        None => out
            .undecided
            .push(Undecided::NotFinite { edge, face: None }),
    }
}

/// The sort key of a finding: kind, then the entities it names, then the parameter.
pub(crate) fn finding_key(f: &Finding) -> (u8, Entity, Option<Entity>, u8, u64) {
    let fin = |fin: &Fin| (Some(Entity::Face(fin.face)), fin.sense as u8);
    match f {
        Finding::VertexNotManifold { vertex, .. } => (0, Entity::Vertex(*vertex), None, 0, 0),
        Finding::NotSolid { shell } => (1, Entity::Shell(*shell), None, 0, 0),
        Finding::EdgeOffFace { edge, face, .. } => {
            (2, Entity::Edge(*edge), Some(Entity::Face(*face)), 0, 0)
        }
        Finding::PcurveOffEdge { edge, fin: f, .. } => {
            let (face, sense) = fin(f);
            (3, Entity::Edge(*edge), face, sense, 0)
        }
        Finding::VertexOffEdge {
            vertex, edge, at, ..
        } => (
            4,
            Entity::Edge(*edge),
            Some(Entity::Vertex(*vertex)),
            0,
            at.to_bits(),
        ),
        Finding::DegenerateEdge { edge, .. } => (5, Entity::Edge(*edge), None, 0, 0),
        Finding::WideVertex { vertex, .. } => (6, Entity::Vertex(*vertex), None, 0, 0),
        Finding::WideEdge { edge, .. } => (7, Entity::Edge(*edge), None, 0, 0),
        Finding::VerticesWithinCoincidence { a, b, .. } => {
            (10, Entity::Vertex(*a), Some(Entity::Vertex(*b)), 0, 0)
        }
        Finding::EdgesWithinCoincidence { a, b, .. } => {
            (22, Entity::Edge(*a), Some(Entity::Edge(*b)), 0, 0)
        }
        Finding::EdgeAlongChain { edge, chain, .. } => chain_key(*edge, *chain),
        Finding::OddEuler { face, .. } => (23, Entity::Face(*face), None, 0, 0),
        Finding::TubeNotClear {
            entity, reaches, ..
        } => (15, *entity, Some(*reaches), 0, 0),
        Finding::FacesCross { a, b, .. } => (11, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Finding::ShellsTouch { a, b, .. } => (21, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Finding::RadialOrder { edge, at, .. } => {
            (14, Entity::Edge(*edge), None, 0, at.lo.to_bits())
        }
        Finding::LoopsCross { face, a, b, .. } => loops_key(18, *face, *a, *b),
        Finding::EdgesOverlap { face, a, b, .. } => loops_key(19, *face, *a, *b),
        Finding::SurfaceFlaw { face, .. } => (16, Entity::Face(*face), None, 0, 0),
        Finding::FaceFolds { face, .. } => (26, Entity::Face(*face), None, 0, 0),
        Finding::LoopNotNested { face, inner, .. } => {
            (20, Entity::Face(*face), None, 0, *inner as u64)
        }
        Finding::TrimShape {
            face,
            edge,
            fault,
            at,
            ..
        } => (
            17,
            Entity::Face(*face),
            Some(Entity::Edge(*edge)),
            *fault as u8,
            at.to_bits(),
        ),
        Finding::CurveShape { edge, test, at } => {
            (24, Entity::Edge(*edge), None, test.pin_test(), at.to_bits())
        }
    }
}

/// Two edges of a face; two crossings of one pair stay in the order they were found.
/// The sort key of an edge along a chain (`PF2767`): the edge, the chain's first edge, then
/// its second.
fn chain_key(edge: EdgeId, [a, b]: [EdgeId; 2]) -> (u8, Entity, Option<Entity>, u8, u64) {
    (
        25,
        Entity::Edge(edge),
        Some(Entity::Edge(a)),
        0,
        u64::from(b.raw()),
    )
}

fn loops_key(
    kind: u8,
    face: FaceId,
    a: EdgeId,
    b: EdgeId,
) -> (u8, Entity, Option<Entity>, u8, u64) {
    let b = u64::from(b.raw());
    (kind, Entity::Face(face), Some(Entity::Edge(a)), 0, b)
}

/// The sort key of an undecided question, as [`finding_key`].
pub(crate) fn undecided_key(u: &Undecided) -> (u8, Entity, Option<Entity>, u8, u64) {
    match u {
        Undecided::EdgeOffFace { edge, face, .. } => {
            (2, Entity::Edge(*edge), Some(Entity::Face(*face)), 0, 0)
        }
        Undecided::PcurveOffEdge { edge, fin, .. } => (
            3,
            Entity::Edge(*edge),
            Some(Entity::Face(fin.face)),
            fin.sense as u8,
            0,
        ),
        Undecided::VertexOffEdge {
            vertex, edge, at, ..
        } => (
            4,
            Entity::Edge(*edge),
            Some(Entity::Vertex(*vertex)),
            0,
            at.to_bits(),
        ),
        Undecided::DegenerateEdge { edge, .. } => (5, Entity::Edge(*edge), None, 0, 0),
        Undecided::Procedural { edge, face } => {
            (8, Entity::Edge(*edge), Some(Entity::Face(*face)), 0, 0)
        }
        Undecided::NotFinite { edge, face } => {
            (9, Entity::Edge(*edge), face.map(Entity::Face), 0, 0)
        }
        Undecided::VerticesWithinCoincidence { a, b, .. } => {
            (10, Entity::Vertex(*a), Some(Entity::Vertex(*b)), 0, 0)
        }
        Undecided::EdgesWithinCoincidence { a, b, .. } => {
            (22, Entity::Edge(*a), Some(Entity::Edge(*b)), 0, 0)
        }
        Undecided::EdgeAlongChain { edge, chain, .. } => chain_key(*edge, *chain),
        Undecided::TubeNotClear {
            entity, reaches, ..
        } => (15, *entity, Some(*reaches), 0, 0),
        Undecided::FacesCross { a, b, .. } => (11, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Undecided::ShellsTouch { a, b, .. } => (21, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Undecided::SsiRefused { a, b, .. } => (12, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0),
        Undecided::FacesTangent { a, b, .. } => {
            (13, Entity::Face(*a), Some(Entity::Face(*b)), 0, 0)
        }
        Undecided::LoopsCross { face, a, b, .. } => loops_key(18, *face, *a, *b),
        Undecided::RadialOrder { edge, at, .. } => {
            (14, Entity::Edge(*edge), None, 0, at.lo.to_bits())
        }
        Undecided::CurveShape { edge, .. } => (24, Entity::Edge(*edge), None, 0, 0),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_curve::Circle;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector3d::Vec3;
    use scx_surface::Sphere;

    use super::*;

    fn circle(r: f64) -> Curve {
        Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
    }

    fn degenerate_of(r: f64, re: f64, budget: &mut Budget) -> Found {
        let mut out = Found::default();
        let turn = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        degenerate(EdgeId::from_raw(0), &circle(r), &turn, re, budget, &mut out);
        out
    }

    use scx_brep::EdgeId;

    /// A whole circle's diameter is `2 r`: one of radius `r` in `(re / 6.1, re / 2]` passes
    /// finish's 8-segment length test (`6.12 r > re`) and is degenerate; one of `0.6 re` is
    /// not, and is ended by its samples alone.
    #[test]
    fn a_circle_within_its_reach_is_degenerate() {
        let re = 1e-5;
        for r in [0.2 * re, 0.4 * re, 0.45 * re] {
            let out = degenerate_of(r, re, &mut Budget::unlimited());
            let [
                Finding::DegenerateEdge {
                    extent, allowed, ..
                },
            ] = out.list[..]
            else {
                panic!("{r}: {:?} {:?}", out.list, out.undecided);
            };
            assert!(extent.lower() <= 2.0 * r && 2.0 * r <= extent.upper());
            assert_eq!(allowed.mm(), re);
        }
        for r in [0.6 * re, 1.0, 100.0] {
            let mut b = Budget::unlimited();
            let out = degenerate_of(r, re, &mut b);
            assert!(out.list.is_empty() && out.undecided.is_empty(), "{r}");
            assert_eq!(b.used(), DIAMETER_SAMPLES as u64);
        }
        // At the allowance the boxes cannot decide: undecided, never a finding.
        let out = degenerate_of(0.5 * re, re, &mut Budget::unlimited());
        assert!(out.list.is_empty(), "{:?}", out.list);
        // Out of budget: undecided with why.
        let out = degenerate_of(0.2 * re, re, &mut Budget::new(10));
        assert!(matches!(
            out.undecided[..],
            [Undecided::DegenerateEdge {
                why: Why::Exhausted,
                ..
            }]
        ));
    }

    fn sphere() -> Surface {
        Surface::Sphere(Sphere::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward).unwrap())
    }

    /// A pole's lift against its vertex: a point use and a pcurve along the pole's line are
    /// the pole, to rounding; a vertex moved `d` off is `d` off.
    #[test]
    fn a_pole_lift_is_bracketed_against_its_vertex() {
        let s = sphere();
        let pole = Point3::new(0.0, 0.0, 2.0);
        let line = Curve2::Line(
            scx_curve::Line2::new(
                Point2::new(0.0, 1.0),
                scx_num::vector2d::Vec2::new(1.0, 0.0),
            )
            .unwrap(),
        );
        let lifts = [
            Lift::Point(Point2::new(0.3, 1.0)),
            Lift::Pcurve(&line, Extent1d::new(0.0, 0.9).unwrap()),
        ];
        for lift in lifts {
            for (d, allowed, over) in [(0.0, 1e-9, false), (1e-4, 1e-5, true), (1e-6, 1e-5, false)]
            {
                let target = pole + Vec3::new(0.0, d, 0.0);
                let mut budget = Budget::unlimited();
                let b = lift_gap(
                    &s,
                    lift,
                    Target::Point(target),
                    allowed,
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap();
                assert!(b.lower() <= d && d <= b.upper() + 1e-15, "{d}: {b:?}");
                assert_eq!(b.exceeds(allowed), Some(over), "{d}: {b:?}");
                assert!(budget.used() < 1000, "{}", budget.used());
            }
        }
    }

    /// The collapsed side of a net (a round that closes to a point) is its vertex whichever
    /// way its pcurve runs, and is read at the side's own control points: no subdivision.
    #[test]
    fn a_nets_collapsed_side_is_its_vertex() {
        let knots = |p: usize| {
            let k = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
            scx_nurbs::KnotVector::new(p, k).unwrap()
        };
        let pts = (0..3)
            .flat_map(|i| {
                let x = f64::from(i);
                [[x, 0.0, 1.0], [x, x, 1.0], [x, x, 1.0 + x]]
            })
            .collect();
        let net = scx_nurbs_surface::Net::new(3, 3, pts).unwrap();
        let net = scx_nurbs_surface::NurbsSurface::new(knots(2), knots(2), net, None).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(net));
        for (dir, over) in [(1.0, (0.0, 1.0)), (-1.0, (-1.0, 0.0))] {
            let line = scx_curve::Line2::new(
                Point2::new(0.0, 0.0),
                scx_num::vector2d::Vec2::new(0.0, dir),
            );
            let line = Curve2::Line(line.unwrap());
            let over = Extent1d::new(over.0, over.1).unwrap();
            let mut budget = Budget::unlimited();
            let b = lift_gap(
                &s,
                Lift::Pcurve(&line, over),
                Target::Point(Point3::new(0.0, 0.0, 1.0)),
                1e-5,
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(b.exceeds(1e-5), Some(false), "{b:?}");
            assert!(budget.used() < 100, "{}", budget.used());
        }
    }
}

/// Row `PF2744` (ea-review-1's F1-F3): [`trim_bound`] as its callers read it is a bound on
/// the trim's true distance from its edge wherever the body passes its gaps, whatever the
/// records say. Each body passes [`run`] at [`Scope::Full`]; the true lift is read from
/// below by points of the use's image (each a lower bound on its largest distance).
#[cfg(test)]
mod trim_tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
    use std::sync::Arc;

    use scx_brep::{Document, Draft};
    use scx_curve::Line2;
    use scx_num::units::Accuracy;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_testkit::bodies::{Kind, generate};

    use super::*;

    fn rec(mm: f64) -> Arc<Recorded> {
        Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
            basis: Basis::Measured,
        })
    }

    fn fin(d: Draft) -> Brep {
        d.finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap()
            .0
    }

    fn zone() -> f64 {
        Document::default().resolution().zone().mm()
    }

    /// The gaps pass, at every scope's strictest.
    fn passes(body: &Brep) {
        let g = run(
            body,
            Scope::Full,
            &[],
            None,
            DeferredRecords::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            g.list.is_empty() && g.undecided.is_empty(),
            "{:?} {:?}",
            g.list,
            g.undecided
        );
    }

    /// The largest distance, at 65 parameters, of `u`'s image from its edge (a curve edge's
    /// point at the same parameter, a collapsed edge's point): a lower bound on the lift.
    fn sampled(u: Use<'_>) -> f64 {
        let s = u.face().surface();
        let UseGeom::Pcurve {
            curve: pc,
            interval,
        } = u.geom()
        else {
            panic!("a pcurve use")
        };
        (0..=64)
            .map(|i| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                let x = s.point(pc.point(t));
                let on = match u.edge().shape() {
                    EdgeShape::Curve { curve, .. } => curve.point(t),
                    EdgeShape::Collapsed => u.edge().start().point(),
                };
                (x - on).length()
            })
            .fold(0.0, f64::max)
    }

    /// A block's first face's first use bumped `off` across its line in uv at one knot, its
    /// bound recorded `bound`; the use's edge and its ends recorded `edge` where given.
    fn bumped_block(off: f64, bound: f64, edge: Option<f64>) -> (Brep, FaceId, EdgeId) {
        let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
        let f = d.faces().next().unwrap().id();
        let u = &mut d.face_mut(f).unwrap().loops[0].uses[0];
        let UseGeom::Pcurve {
            curve: Curve2::Line(l),
            interval,
        } = &u.geom
        else {
            panic!("a block's use is a line")
        };
        let (a, b) = (interval.min(), interval.max());
        let h = (b - a) / 8.0;
        let dir = l.direction();
        let side = Vec2::new(-dir.y, dir.x) * (off / scx_num::fmath::hypot(dir.x, dir.y));
        let at = [a, a + h, a + 2.0 * h, a + 3.0 * h, b];
        let pts = at
            .iter()
            .enumerate()
            .map(|(i, &t)| l.point(t) + if i == 2 { side } else { Vec2::new(0.0, 0.0) })
            .map(|p| [p.x, p.y])
            .collect();
        let mut knots = vec![a];
        knots.extend(at);
        knots.push(b);
        let knots = KnotVector::new(1, knots).unwrap();
        let bumped = NurbsCurve::<2>::new(knots, pts, None).unwrap();
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(bumped)),
            interval: *interval,
        };
        u.bound = Some(rec(bound));
        let id = u.edge;
        if let Some(acc) = edge {
            let g = d.edge_mut(id).unwrap();
            g.accuracy = Some(rec(acc));
            for v in g.ends {
                d.vertex_mut(v).unwrap().accuracy = Some(rec(acc));
            }
        }
        (fin(d), f, id)
    }

    /// F1: the use's bound recorded at 100 zones and its lift 50, the edge unrecorded. The
    /// half-space rim and the edge ball pass the edge's record alone: that read the zone.
    #[test]
    fn a_use_bound_past_an_unrecorded_edge_bounds_its_trim() {
        let z = zone();
        let (body, f, id) = bumped_block(50.0 * z, 100.0 * z, None);
        passes(&body);
        let e = body.edge(id).unwrap();
        assert!(e.accuracy().is_none());
        let u = e.uses().find(|x| x.face().id() == f).unwrap();
        let truth = sampled(u);
        assert!(truth > 40.0 * z, "{truth:e}");
        let b = trim_bound(u, [e.accuracy()], z).unwrap();
        assert!(b >= truth && b <= allowance(u, z), "{b:e} vs {truth:e}");
    }

    /// F3: every record (the use's, the edge's, its ends') at 1e-9 mm, far under the zone,
    /// and the lift half a zone: the gaps prove only the zone, so no record caps the bound.
    #[test]
    fn records_under_the_zone_do_not_cap_a_trim() {
        let z = zone();
        let (body, f, id) = bumped_block(0.5 * z, 1e-9, Some(1e-9));
        passes(&body);
        let e = body.edge(id).unwrap();
        let u = e.uses().find(|x| x.face().id() == f).unwrap();
        let truth = sampled(u);
        assert!(truth > 0.4 * z, "{truth:e}");
        for b in [
            trim_bound(u, [e.accuracy()], z),
            trim_bound(
                u,
                [
                    e.accuracy(),
                    e.start().accuracy(),
                    e.end().accuracy(),
                    u.bound(),
                ],
                z,
            ),
        ] {
            let b = b.unwrap();
            assert!(b >= truth && b <= z, "{b:e} vs {truth:e}");
        }
    }

    /// F2: a cone's apex use (a collapsed edge, nothing recorded) moved two zones off the
    /// apex: the gaps allow `rb + re + rv`, three zones, and the half-space rim reads the
    /// use's distance from the apex.
    #[test]
    fn a_collapsed_use_off_its_point_within_its_allowance_bounds_its_trim() {
        let z = zone();
        let mut d = generate(Kind::Cone, 0, 1).unwrap().draft;
        let b0 = fin(d.clone());
        let (fid, eid) = b0
            .faces()
            .find_map(|f| {
                f.uses()
                    .find(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
                    .map(|u| (f.id(), u.edge().id()))
            })
            .unwrap();
        let surf = b0.face(fid).unwrap().surface().clone();
        let apex = b0.edge(eid).unwrap().start().point();
        let u = d
            .face_mut(fid)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| l.uses.iter_mut())
            .find(|u| u.edge == eid)
            .unwrap();
        let UseGeom::Pcurve {
            curve: Curve2::Line(l),
            interval,
        } = &u.geom
        else {
            panic!("the apex use is a line")
        };
        let (l, interval) = (*l, *interval);
        let p0 = l.point(0.5 * (interval.min() + interval.max()));
        // The step along -v that takes the image two zones from the apex.
        let off = |s: f64| (surf.point(p0 + Vec2::new(0.0, -s)) - apex).length();
        let mut hi = 1e-9;
        while off(hi) <= 2.0 * z {
            hi *= 1.5;
        }
        let mut lo = 0.0;
        for _ in 0..60 {
            let m = 0.5 * (lo + hi);
            if off(m) > 2.0 * z { hi = m } else { lo = m }
        }
        let moved = Line2::new(l.origin() + Vec2::new(0.0, -lo), l.direction()).unwrap();
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Line(moved),
            interval,
        };
        let body = fin(d);
        passes(&body);
        let e = body.edge(eid).unwrap();
        let u = e.uses().find(|x| x.face().id() == fid).unwrap();
        let truth = sampled(u);
        assert!(truth > 1.5 * z, "{truth:e}");
        let b = trim_bound(u, [e.accuracy()], z).unwrap();
        assert!(b >= truth && b <= 3.0 * z, "{b:e} vs {truth:e}");
    }
}
