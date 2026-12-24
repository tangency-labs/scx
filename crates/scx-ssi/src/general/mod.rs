// Written for solidcorex. Apache-2.0.
//! The general surface-surface intersector (research 73, step 5): every pair the closed
//! forms answer [`Closed::General`](scx_surface::Closed) for.
//!
//! [`intersect`] takes a pair as [`analytic::intersect`](crate::analytic::intersect) does,
//! plus the caller's [`Budget`] and [`Stop`] as `scx_algo::global_solve::solve` takes them,
//! and answers [`Traced`] or a typed [`SsiError`]. It never answers an empty result in
//! place of a refusal: an empty [`Traced`] is a proof that the surfaces do not meet within
//! the extents.
//!
//! # The pipeline (73 §4.1), by builder row (73 §7, `SM` and the number)
//!
//! | stage | row | until it lands |
//! |---|---|---|
//! | Bézier pieces, `BoxTree::pairs`, pairs dropped only by proof ([`Candidates`]) | 4 | |
//! | loop-free pairs (normal cones, Sederberg-Meyers, the critical-point solve), boundary seeds, splitting to `Unresolved` ([`Survey`]) | 5 | |
//! | the field path when a side has an implicit form; critical cells, valleys, poles | 6a, 6b, 6c | 6a and 6b landed (6b: valleys of the survey refused by name before its solve, a contact of order 2 [`SsiError::Untraced`], above 2 `Singular`); 6c: the field path's touch cells (to `g`'s rounding), saddle node cells and pole cuts; nodes whose saddle cells within `g`'s rounding span more than the coincidence, and curves along the extent's rim, stay `Unresolved` |
//! | the march for NURBS against NURBS, [`SsiError::Stalled`] | 7 | |
//! | one knot vector, certification per span, [`SsiError::Uncertified`] | 8 | |
//!
//! # The answer
//!
//! A [`Traced`] holds [`Branch`]es (curves), [`Node`]s (points where branch ends meet)
//! and [`Touch`]es (isolated points). Topology is claimed up to the coincidence, as the
//! closed forms' depth rule claims it (04 R73, Q3): two branches passing within it are a
//! node, and a loop or a gap within it is a touch.
//!
//! Each branch is three B-splines on one parameter: its 3D curve and a pcurve on each
//! surface, with the [`Certificate`] that bounds them (73 §4.7, §4.8). The 3D curve is
//! stored on an edge as `Curve::Nurbs` with a `Basis::Certified` record (04 R73, Q1).
//!
//! # Termination and determinism (73 §4.9)
//!
//! - Every unit of work is charged to `budget`, one unit per pair of pieces and per
//!   marching step, and `stop` is polled per pair after the budget, as the global solver
//!   does. There is no fixed cap: running out is [`SsiError::Budget`], a set flag
//!   [`SsiError::Stopped`]. A call that finishes gives the same bits whatever the limit.
//! - Pairs, seeds, branches, nodes and touches are in a fixed order (by pair of piece
//!   indices, then boundary side, then parameter), with no hash-order iteration and only
//!   `fmath` functions. Each pair's answer depends only on the pair, so the output is
//!   bit-identical across runs and platforms.

mod algebraic;
pub mod axial;
mod closed_walk;
mod coincide;
mod compact;
mod field;
mod flat;
mod form_runs;
mod implicit;
mod interior;
mod lens;
mod local;
mod loops;
mod march;
pub(crate) use march::node_direction;
mod net;
mod patch;
mod pieces;
mod plane;
mod region;
mod rim_curves;
mod rim_point;
mod rims;
mod ring_pair;
mod same_place;
mod sampled;
pub(crate) use sampled::PIN_SPAN_TURN;
mod shared;
mod solve;
mod tacnode;
mod tangent;
mod touch_end;
mod traced;
mod tube;
mod valley;
mod zeros;

pub use implicit::Implicit;
pub use loops::{Critical, CriticalKind, Loops, Plan, SURVEY_WORK, Seed, Side, Site, Survey};
pub use pieces::{Candidates, Piece, PiecePair};
pub use rim_curves::crossing_reach;
pub use sampled::{
    SPAN_SAMPLES, Taken, ends_at_touch, held_as_traced, refit, refit_keeping, runs_along_seam,
    sampled_deviation, shared_side_ends,
};
pub use traced::{
    Away, Branch, Certificate, CurveBound, Definitions, End, Ends, Node, NodeKind, OnSurface,
    Reading, Rim, SharedRegion, Strip, Touch, Traced, WallSpans,
};
pub use zeros::{
    Interrupted, RimSide, Stall, StallWhy, ZeroChain, ZeroRim, ZeroTrace, trace_zeros,
    trace_zeros_on_rim,
};

use std::marker::PhantomData;
use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Decision, DecisionSite, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::Surface;

use crate::error::{Refusal, SingularKind, SsiError};
use march::Rule;
pub(crate) use march::solve4;
use pieces::{CellStore, Keep, SideId, turned};
use tacnode::Tacnode;
use touch_end::{TouchEnd, touch_end};
pub use touch_end::{ball_box, height_hessian, height_hessian_over, tangency};
pub use tube::{TouchingLoop, touching_loop};

/// Where `a` over `ae` meets `b` over `be`, by the general method (module docs). The
/// extents are in each surface's uv (research 63 D13); the tolerance is
/// `coincident(res, acc[0], acc[1])`, as [`analytic::intersect`](crate::analytic::intersect)'s.
///
/// It answers any pair, the closed-form ones included, but is meant for those the closed
/// forms answer `General` for: [`crate::intersect`] tries the closed forms first.
///
/// When a side has an implicit form (an analytic kind) the field path traces the pair
/// (row SM6a): branches of degree-1 curves, coincident pieces, or a refusal. Otherwise the
/// survey's seeds and nodes (row SM5) are marched (row SM7): branches of degree-1 curves
/// through them, the nodes their ends meet at, and the touches; a pair with no seed and no
/// node holds touches only. The march runs in one order of the operands (by their extents,
/// then their points), so either order gives the same bits.
///
/// `within` is the bound the caller needs of each branch's [`Certificate`]: the field path
/// places its vertices so the chords' sag is within half of it (half the coincidence when
/// `within` is larger). The certificate states what was proved, and the march's is what its
/// test proves (looser beside a node): the caller judges it.
///
/// # Errors
///
/// [`SsiError::Unresolved`], [`SsiError::Stalled`], [`SsiError::Singular`],
/// [`SsiError::Uncertified`] or [`SsiError::Untraced`] where the method cannot finish the
/// pair, each naming the place; [`SsiError::Procedural`] at once for a procedural operand
/// (in the caller's order); [`SsiError::Budget`] when `budget` runs out;
/// [`SsiError::Stopped`] when `stop` is set. A valley in a candidate pair
/// ([`Survey::valleys`]) refuses the pair before any plan: `Singular` at the least flat one,
/// else `Untraced` at the least one. A singular contact is `Singular` at the least such
/// point (by x, then y, then z), whatever the operands' order.
///
/// The pair is worked in its own frame (74 §85.2): moved exactly near the origin when it
/// sits far from it, and the answer moved back with the rounding of that move added to its
/// bounds, so a pair certifies alike wherever it is placed.
///
/// Never a sampled answer: [`intersect_sampled`] is the one that may give one.
pub fn intersect(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    moved(
        a,
        ae,
        b,
        be,
        acc,
        None,
        &[],
        res,
        within,
        false,
        false,
        None,
        Rule::CERTIFIED,
        budget,
        stop,
    )
    .map(|(t, _)| t)
}

/// [`intersect`], each surface's cells over its extent and the box tree over them kept in
/// `kept` for the caller's later pairs on the same surface over the same extent, and taken
/// from it where an earlier pair kept them (row PF3428: a body's check asks each face in many
/// pairs). The cells depend on the surface and the extent alone, so the answer is the same
/// bits as [`intersect`]'s, its work charged to `budget` alike, unit for unit. The march is
/// `kept`'s ([`KeptCells::marched`]); [`intersect`]'s where it was made by [`KeptCells::new`].
///
/// # Errors
///
/// As [`intersect`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_kept<'s>(
    a: &'s Surface,
    ae: &Extent2d,
    b: &'s Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    kept: &mut KeptCells<'s>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let rule = kept.march.0;
    moved(
        a,
        ae,
        b,
        be,
        acc,
        None,
        &[],
        res,
        within,
        false,
        false,
        Some(&mut kept.store),
        rule,
        budget,
        stop,
    )
    .map(|(t, _)| t)
}

/// How [`intersect_kept`] and [`intersect_marched`] take a branch's spans, for a caller outside
/// this crate that forks its own decision on the answer: [`March::PROVED`] (every span proved,
/// [`intersect`]'s), or [`March::sampled`], the march's sampled arm (each span taken by the
/// pin's span test, as the decision site `DecisionSite::MarchCert`'s sampled arm takes it),
/// made only with a fork's licence. A caller that takes a sampled march's answer records its own
/// site's mark on what it decides from it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct March(Rule);

impl March {
    /// Every span proved: [`intersect`]'s march.
    pub const PROVED: Self = Self(Rule::CERTIFIED);

    /// The pin's sampled march (`SurfaceIntersector::trace_curve`, no span proved), for the
    /// sampled arm of the caller's fork that holds `lic`. Its answer is only read, never
    /// written into a body: the branches are left as traced, not compacted (the pin collapses
    /// a trace's short spans where it writes the edge use, not in its intersector).
    #[must_use]
    pub const fn sampled(lic: &scx_num::cert::Licence<'_>) -> Self {
        Self(Rule::queried(lic))
    }

    /// Whether spans are taken by the pin's samples.
    #[must_use]
    pub const fn samples(self) -> bool {
        self.0.samples()
    }
}

impl Default for March {
    fn default() -> Self {
        Self::PROVED
    }
}

/// [`intersect`] with the march `march`: [`intersect`]'s answer, bit for bit, under
/// [`March::PROVED`]. Under [`March::sampled`] a branch's [`Certificate`] states what the pin's
/// span test read, not a proof.
///
/// # Errors
///
/// As [`intersect`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_marched(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    march: March,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    moved(
        a,
        ae,
        b,
        be,
        acc,
        None,
        &[],
        res,
        within,
        false,
        false,
        None,
        march.0,
        budget,
        stop,
    )
    .map(|(t, _)| t)
}

/// What [`intersect_kept`] keeps of each surface it is asked about, for the caller's later
/// pairs: its cells over each extent asked and their box tree, by the surface (borrowed for
/// as long as this lives) and the extent. One for a set of pairs on the same surfaces, such
/// as a body's check; empty at first.
#[derive(Debug, Default)]
pub struct KeptCells<'s> {
    store: CellStore,
    march: March,
    surfaces: PhantomData<&'s Surface>,
}

impl KeptCells<'_> {
    /// An empty store, its pairs marched with every span proved.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// An empty store whose pairs [`intersect_kept`] marches by `march`. The cells depend on
    /// the surface and the extent alone, so either march keeps the same ones.
    #[must_use]
    pub fn marched(march: March) -> Self {
        Self {
            march,
            ..Self::default()
        }
    }

    /// The march its pairs are asked with.
    #[must_use]
    pub const fn march(&self) -> March {
        self.march
    }

    /// How many surface-and-extent entries are kept.
    #[cfg(test)]
    fn len(&self) -> usize {
        self.store.len()
    }
}

/// [`intersect`] for a caller that refuses every branch whose [`Certificate`] is past
/// `within`: a crossing branch whose claim is past it is returned as traced, its runs of
/// short spans not refitted (`compact`). A refit only adds its move to that claim, so the
/// branch is past `within` either way; the same branches and certificates as [`intersect`]
/// otherwise. A blend's rib cut takes no such branch and marches the rib instead (row SD293:
/// the refit's whole-branch re-proof of a loose branch was most of the cut's cost).
///
/// # Errors
///
/// As [`intersect`].
pub fn intersect_within(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    within_by(
        [a, b],
        [ae, be],
        acc,
        (res, within),
        Rule::CERTIFIED,
        budget,
        stop,
    )
}

/// [`intersect_within`] with the march's `rule`.
fn within_by(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    (res, within): (Resolution, Length),
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    moved(
        a,
        ae,
        b,
        be,
        acc,
        None,
        &[],
        res,
        within,
        false,
        true,
        None,
        rule,
        budget,
        stop,
    )
    .map(|(t, _)| t)
}

/// [`intersect_within`] under the caller's `proofs`: the decision site
/// [`DecisionSite::MarchCert`] at a blend's rib cut (row PF3784; the Boolean's is
/// [`intersect_crossing_under`], PF3302). Under [`Proofs::Sample`] the march takes each span by
/// the pin's span test instead of its proof (the march's `Rule`; the pin cuts a round by its end
/// face with the same marcher, `SurfaceIntersector::trace_curve`, which proves no span), and the
/// answer comes back marked: the caller records `Basis::Decided` owing [`Owed::MarchCert`] on
/// what it builds from it. Under [`Proofs::Prove`] and [`Proofs::Defer`] it is
/// [`intersect_within`]'s answer, unmarked, bit for bit.
///
/// # Errors
///
/// As [`intersect_within`], the sampled arm's marked as its ([`Refusal::sampled`]).
#[allow(clippy::too_many_arguments)]
pub fn intersect_within_under(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decision<Traced>, Refusal> {
    let ask = |rule: Rule, budget: &mut Budget| {
        within_by([a, b], [ae, be], acc, (res, within), rule, budget, stop).map_err(Refusal::from)
    };
    march_cert(proofs, budget, ask)
}

/// Whether [`intersect`] answers the pair `a`, `b` in closed form wherever its general
/// method does not: a ring torus and a cylinder on parallel axes off the torus's axis, or on
/// square axes of the tube's radius (the `tube` module, research 80 `BL15s`, PF1723), or two
/// ring tori of one size on parallel axes with level centres (the `ring_pair` module, PF2205). The
/// form holds the whole curves, so such a pair is answered over any extents, a crease's
/// coincident strip included; asked at the tolerances [`intersect`] reads (`res`, `within`).
/// Decided from the surfaces alone.
#[must_use]
pub fn in_closed_form(a: &Surface, b: &Surface, res: Resolution, within: Length) -> bool {
    let bar = within.mm().min(res.approx().mm());
    tube::tangent(a, b, res.approx().mm(), bar).is_some() || ring_pair::tangent(a, b)
}

/// [`intersect`], and where that refuses two NURBS patches, the pin's boundary-curve step (row
/// PF693): the sides that lie along the other patch, the points where a side only touches it,
/// and the survey's method away from both.
///
/// A pair [`intersect`] answers is answered alike, with `None`. With `Some` the answer is
/// sampled, and what is missing to prove it is the [`Owed`]'s:
///
/// - an empty field of [`Traced`] is no proof that there is nothing of that kind;
/// - whether the surfaces cross or touch along a curve ([`Branch::contact`]) is read at one
///   point of it;
/// - the [`Certificate`] of a side that lies along the other patch bounds its distance from
///   the surfaces, [`CurveBound::ToIntersection`] too, not from their intersection.
///
/// The caller must record the [`Owed`] with whatever it builds on the answer, an empty one
/// included; one with no place to record it calls [`intersect`].
///
/// # Errors
///
/// As [`intersect`], whose refusal it keeps where the step gives no answer.
pub fn intersect_sampled(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, Option<Owed>), SsiError> {
    moved(
        a,
        ae,
        b,
        be,
        acc,
        None,
        &[],
        res,
        within,
        true,
        false,
        None,
        Rule::CERTIFIED,
        budget,
        stop,
    )
}

/// [`intersect`], or [`intersect_sampled`] when `sampled`, for sides read through nets that
/// stand for other surfaces (a procedural face's net, row PF2656): `gaps` holds each side's
/// bound on its distance from the surface it stands for at the same uv, over its extent
/// (0 for a side that is its surface). The answer is the same as without them; each branch
/// the march proves span by span with the Krawczyk test also states
/// [`Certificate::definitions`], its distance from a crossing of the surfaces stood for.
/// A gap that is no bound (an estimate) must not be given: such a side's caller calls
/// [`intersect`] or [`intersect_sampled`].
///
/// # Errors
///
/// As [`intersect`] (or [`intersect_sampled`]).
pub fn intersect_read(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: [Length; 2],
    res: Resolution,
    within: Length,
    sampled: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, Option<Owed>), SsiError> {
    let gaps = gaps.map(Length::mm);
    let gaps = gaps.iter().any(|g| *g != 0.0).then_some(gaps);
    moved(
        a,
        ae,
        b,
        be,
        acc,
        gaps,
        &[],
        res,
        within,
        sampled,
        false,
        None,
        Rule::CERTIFIED,
        budget,
        stop,
    )
}

/// A point where the boundary of the other side's face crosses one side's surface, proved
/// by the caller (a Boolean's edge-face stage: an edge of one face crossing the other face's
/// surface), at `uv` on side `side` (0 for `a`, 1 for `b`, in the order given to
/// [`intersect_crossing`]). Such a point is a zero of both surfaces, so a closed curve of
/// them through it crosses the other face's rim there: it is not one point.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum RimCrossing {
    /// The other side's rim crosses this side's surface.
    Through {
        /// The side whose surface the crossing is on, at `uv`.
        side: usize,
        /// Where on that side's surface.
        uv: Point2,
    },
    /// Two rims cross where both faces are tangent to one support: the contact lines of two
    /// rounds on a face (row PF6586). The surfaces' own curves cross there, and nets that stand
    /// `d` off the surfaces pass the point by at up to `sqrt(2 r d)` and turn beside it (4e-5 mm
    /// at a radius of 7 for 1.6e-10). Where the nets are proved to touch there, crossing
    /// ([`touch_end`]), the march ends its branches at the point.
    Node {
        /// The point.
        at: Point3,
    },
}

/// [`intersect_read`] (and so [`intersect`] or [`intersect_sampled`], with no gaps), told the
/// caller's proved crossings of the faces' rims with the surfaces (`crossings`, row PF3434):
/// a closed loop of the field path that holds one is traced as the curve it is, never read
/// as a shallow lens's touch (the `lens` module), so the face's piece of it runs between the
/// crossings. Two crossings stage 3 proved more than the reach apart are two places, and the
/// loop that joins them is no one point, whatever the frame's rounding makes of its depth.
/// With no crossings the same answer as [`intersect_read`]'s.
///
/// # Errors
///
/// As [`intersect_read`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_crossing(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: [Length; 2],
    crossings: &[RimCrossing],
    res: Resolution,
    within: Length,
    sampled: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, Option<Owed>), SsiError> {
    crossing_by(
        [a, b],
        [ae, be],
        acc,
        gaps,
        crossings,
        (res, within),
        sampled,
        None,
        Rule::CERTIFIED,
        budget,
        stop,
    )
}

/// [`intersect_crossing`] under the caller's `proofs`: the decision site
/// [`DecisionSite::MarchCert`] in the Boolean (row PF3302, research 105 §8.1). Under [`Proofs::Sample`] the
/// march takes each span by the pin's span test instead of its proof (the march's `Rule`; the
/// pin's marcher proves no span, `SurfaceIntersector::trace_curve`), and the answer comes back
/// marked: a caller records `Basis::Decided` owing [`Owed::MarchCert`] on what it builds from
/// it, the face pair included where nothing is left of it. Under [`Proofs::Prove`] and
/// [`Proofs::Defer`] (a decision runs as under Prove there) it is [`intersect_crossing`]'s
/// answer, unmarked, bit for bit.
///
/// # Errors
///
/// As [`intersect_crossing`], the sampled arm's marked as its ([`Refusal::sampled`]).
#[allow(clippy::too_many_arguments)]
pub fn intersect_crossing_under(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: [Length; 2],
    crossings: &[RimCrossing],
    res: Resolution,
    within: Length,
    sampled: bool,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decision<(Traced, Option<Owed>)>, Refusal> {
    let ask = |rule: Rule, budget: &mut Budget| {
        crossing_by(
            [a, b],
            [ae, be],
            acc,
            gaps,
            crossings,
            (res, within),
            sampled,
            None,
            rule,
            budget,
            stop,
        )
        .map_err(Refusal::from)
    };
    march_cert(proofs, budget, ask)
}

/// [`intersect_crossing_under`], each surface's cells over its extent, their box tree, its
/// extent on its knots and its move into the pair's frame kept in `kept` for the caller's
/// later pairs on the same surface over the same extent, and taken from it where an earlier
/// pair kept them (row PF4814: a Boolean's face-face stage asks each face in many pairs; the
/// pin keeps one cache a face for the whole stage, `solve_with_face_caches`). What is kept
/// depends on the surface, the extent and the frame alone, so the answer is the same bits as
/// [`intersect_crossing_under`]'s, its work charged to `budget` alike, unit for unit
/// ([`intersect_kept`]). `kept`'s own march is not read: the march is `proofs`'.
///
/// # Errors
///
/// As [`intersect_crossing_under`].
#[allow(clippy::too_many_arguments)]
pub fn intersect_crossing_kept<'s>(
    a: &'s Surface,
    ae: &Extent2d,
    b: &'s Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: [Length; 2],
    crossings: &[RimCrossing],
    res: Resolution,
    within: Length,
    sampled: bool,
    proofs: Proofs,
    kept: &mut KeptCells<'s>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decision<(Traced, Option<Owed>)>, Refusal> {
    let ask = |rule: Rule, (budget, store): &mut (&mut Budget, &mut CellStore)| {
        crossing_by(
            [a, b],
            [ae, be],
            acc,
            gaps,
            crossings,
            (res, within),
            sampled,
            Some(&mut **store),
            rule,
            budget,
            stop,
        )
        .map_err(Refusal::from)
    };
    march_cert(proofs, &mut (budget, &mut kept.store), ask)
}

/// The one fork of the decision site [`DecisionSite::MarchCert`] (rows PF3302, PF3784): `ask`
/// with the certified march under [`Proofs::Prove`] and [`Proofs::Defer`], with the pin's span
/// test under [`Proofs::Sample`] ([`sampled::march_spans`]), the answer marked so.
///
/// `cx` is what the arm that runs reads besides the rule: the budget, and the kept cells where
/// the caller keeps them ([`intersect_crossing_kept`]).
fn march_cert<C, T>(
    proofs: Proofs,
    cx: &mut C,
    ask: impl Fn(Rule, &mut C) -> Result<T, Refusal>,
) -> Result<Decision<T>, Refusal> {
    proofs.fork_decision(
        DecisionSite::MarchCert,
        cx,
        (),
        |cx, ()| ask(Rule::CERTIFIED.under(proofs), cx),
        |cx, lic, ()| sampled::march_spans(lic, |rule| ask(rule.under(proofs), cx)),
    )
}

/// [`intersect_crossing`] with the march's `rule`.
#[allow(clippy::too_many_arguments)]
fn crossing_by(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    gaps: [Length; 2],
    crossings: &[RimCrossing],
    (res, within): (Resolution, Length),
    sampled: bool,
    store: Option<&mut CellStore>,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, Option<Owed>), SsiError> {
    let gaps = gaps.map(Length::mm);
    let gaps = gaps.iter().any(|g| *g != 0.0).then_some(gaps);
    moved(
        a, ae, b, be, acc, gaps, crossings, res, within, sampled, false, store, rule, budget, stop,
    )
}

/// [`intersect`], or [`intersect_sampled`] when `sampled`, in the pair's own frame.
fn moved(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: Option<[f64; 2]>,
    crossings: &[RimCrossing],
    res: Resolution,
    within: Length,
    sampled: bool,
    refuses_loose: bool,
    store: Option<&mut CellStore>,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, Option<Owed>), SsiError> {
    let mut store = store;
    let (ae, be) = (
        &pieces::kept_onto_knots(store.as_deref_mut(), a, ae, acc[0]),
        &pieces::kept_onto_knots(store.as_deref_mut(), b, be, acc[1]),
    );
    // The sides as the store keys them: the surfaces given, in the frame they are asked in.
    let id = |s: &Surface, frame: [u64; 3]| SideId {
        at: std::ptr::from_ref(s).addr(),
        frame,
    };
    // Each surface's move into the frame is kept with the store for the pair's other asks
    // and later pairs in the same frame (row PF3625).
    let mut moved_in = |l: &local::Local, s: &Surface| -> Option<Arc<Surface>> {
        match store.as_deref_mut() {
            Some(st) => st
                .moved
                .entry(id(s, l.bits()))
                .or_insert_with(|| l.surface(s).map(|(s, _)| Arc::new(s)))
                .clone(),
            None => l.surface(s).map(|(s, _)| Arc::new(s)),
        }
    };
    let local =
        local::Local::of(a, ae, b, be).and_then(|l| Some((l, moved_in(&l, a)?, moved_in(&l, b)?)));
    let frame = local.as_ref().map_or([0; 3], |(l, _, _)| l.bits());
    let mut keep: Keep<'_> = store.map(|st| (st, [id(a, frame), id(b, frame)]));
    let mut here = |a: &Surface, b: &Surface| {
        // A rim stretch with a touch on it is answered by the along reading, decided before
        // the survey from the sides alone (row PF3007, `rim_curves::rim_stretch`): never
        // traced as crossing curves through the touch's near-node. Where the along reading
        // gives no answer the pair is refused there, not marched. What it read of a pair that
        // holds none is kept for the along reading below.
        // perf: a pair whose sides may touch (`rims::sides_touch`, certified boxes and normal
        // cones) pays the search of those sides before the survey, rim stretch or not; every
        // sampled pair pays the closed forms' images and that test (PF3007's declared cost).
        let mut kept = None;
        if sampled {
            match rim_curves::rim_stretch([a, b], [ae, be], acc, res, rule, budget, stop)? {
                Ok(Ok((t, owed))) => return Ok((t, Some(owed))),
                Ok(Err(at)) => {
                    return Err(SsiError::Unresolved {
                        at,
                        size: res.zone(),
                    });
                }
                Err(sides) => kept = Some(sides),
            }
        }
        let keep = keep.take();
        match intersect_here(
            a, ae, b, be, acc, gaps, crossings, res, within, keep, rule, budget, stop,
        ) {
            Ok(t) => Ok((t, None)),
            // A crossing found and not placed is not asked of the readings below, which may
            // answer without it, or as a touch (row PF7015).
            Err(e @ (SsiError::Budget(_) | SsiError::Stopped | SsiError::Refuted { .. })) => Err(e),
            Err(e) if sampled => {
                // The pin's order: two NURBS patches traced against an implicit form fitted to
                // one of them (`intersect_bodies` with its forms), then the curves along the
                // sides with the marcher's, then its tangent curve pass where the march refused
                // at a valley, a stall or an undecided pair.
                let tangent = matches!(
                    e,
                    SsiError::Untraced { .. }
                        | SsiError::Singular { .. }
                        | SsiError::Unresolved { .. }
                        | SsiError::Stalled { .. }
                );
                // A fitted form is sampled (a side proved planar is the field side up front, row
                // PF2114, and never comes here).
                // A fitted form that finds nothing on a pair the survey could not part may be
                // two patches that are one surface over a region (a patch cut from the other,
                // its net rounded), which the pin's `CoincidenceCheck` answers before any form
                // (PF4718). The sides' reading ([`rim_curves::trace`], which finds such a
                // region) is asked next, and the form's empty answer stands only where that
                // reading has none and leaves no start (PF7324). So is an answer of touches
                // alone: the form's touches stand where the sides give no curve or region and
                // each start they leave is at one of them.
                // perf: a pair whose form gives touches alone pays the sides' reading.
                // A crossing of the form's that its own patch refutes (row PF7015: a form fitted
                // to a helicoid, its curve 1.4e-5 off the patch beside a side the faces share)
                // is placed by the sides' reading alone, and only where that holds every run
                // the form's trace found (`form_runs`); no other answer stands for it.
                let (fitted, refuted) = match algebraic::trace(
                    [a, b],
                    [ae, be],
                    acc,
                    res,
                    within,
                    tangent,
                    budget,
                    stop,
                )? {
                    Some(algebraic::Formed::Whole(t)) => (Some(t), None),
                    Some(algebraic::Formed::Refuted(r)) => (None, Some(r)),
                    None => (None, None),
                };
                let fitted = match fitted {
                    Some(t) if !(t.branches.is_empty() && t.coincident.is_empty()) => {
                        return Ok((t, Some(Owed::FittedForm)));
                    }
                    pointed => pointed,
                };
                let touches = fitted.as_ref().is_some_and(|t| !t.touches.is_empty());
                let left = match rim_curves::trace([a, b], [ae, be], acc, res, kept, budget, stop)?
                {
                    Ok((t, _)) if touches && t.branches.is_empty() && t.coincident.is_empty() => {
                        rim_curves::Left::new()
                    }
                    Ok((t, owed)) => {
                        if let Some(r) = &refuted
                            && !form_runs::held_by(
                                r,
                                &t,
                                [a, b],
                                [ae, be],
                                res,
                                within,
                                budget,
                                stop,
                            )?
                        {
                            return Err(r.error());
                        }
                        return Ok((t, Some(owed)));
                    }
                    Err(left) => left,
                };
                if let Some(r) = refuted {
                    return Err(r.error());
                }
                // A start the sides found is a meeting of the surfaces: an answer below with
                // no curve or region, and no touch at each of them, has lost one, and the pair
                // keeps its refusal (row PF7324: a crossing a quarter of the resolution off a
                // flat patch's side, whose march from the start stalled, was answered as no
                // intersection).
                let tol = coincident(res, acc[0], acc[1]).mm();
                let loses = |t: &Traced| rim_curves::loses(t, &left, tol);
                if let Some(t) = fitted {
                    return if loses(&t) {
                        Err(e)
                    } else {
                        Ok((t, Some(Owed::FittedForm)))
                    };
                }
                if tangent
                    && let Some((t, owed)) =
                        tangent::trace([a, b], [ae, be], acc, res, budget, stop)?
                    && !loses(&t)
                {
                    return Ok((t, Some(owed)));
                }
                // Last, where pairs of pieces were left undecided: the pin's interior start
                // points (`find_interior_curves_from_node_pairs`), each such pair searched from
                // its middles and the march seeded where the search lands (rows PF3638, PF4230).
                if matches!(e, SsiError::Unresolved { .. })
                    && let Some((t, owed)) =
                        searched([a, b], [ae, be], acc, res, within, rule, budget, stop)?
                    && !loses(&t)
                {
                    return Ok((t, Some(owed)));
                }
                Err(e)
            }
            Err(e) => Err(e),
        }
    };
    // Each branch's runs of short spans collapsed where it is finished, before any consumer
    // writes it (PF2150, `compact`).
    // An answer only read is left as traced (`Rule::queried`).
    let bar = within.mm().min(res.approx().mm());
    let need = refuses_loose.then_some(within.mm());
    let compacted = |t: Traced, s: [&Surface; 2], budget: &mut Budget| {
        if rule.compacts() {
            compact::compacted(t, s, bar, need, budget, stop)
        } else {
            t
        }
    };
    if let Some((l, la, lb)) = local {
        let (t, owed) = here(&la, &lb).map_err(|e| l.error(e))?;
        Ok((l.traced(compacted(t, [&*la, &*lb], budget))?, owed))
    } else {
        let (t, owed) = here(a, b)?;
        Ok((compacted(t, [a, b], budget), owed))
    }
}

/// [`intersect`] in the frame the surfaces are given in.
fn intersect_here(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: Option<[f64; 2]>,
    crossings: &[RimCrossing],
    res: Resolution,
    within: Length,
    keep: Keep<'_>,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    // No patch enclosure reads a procedural surface's net yet (75 §13.27): refuse before any
    // work rather than subdivide to the budget.
    if let Some(operand) = [a, b]
        .iter()
        .position(|s| matches!(s, Surface::Procedural(_)))
    {
        return Err(SsiError::Procedural { operand });
    }
    // A ring torus and a cylinder on parallel (or square, PF1723) axes: the closed form, split at its tangent
    // nodes (80 BL15s as built). Where the curves meet no tangency the general method
    // answers first, with far fewer vertices, and the closed form only where it refuses
    // (80 BL15s-perf as built).
    let bar = within.mm().min(res.approx().mm());
    // Two ring tori of one size on parallel axes, centres level (PF2205): the closed form,
    // its four tangent nodes refuse the general method.
    if ring_pair::tangent(a, b)
        && let Some(t) = ring_pair::closed(a, ae, b, be, bar)?
    {
        return Ok(t);
    }
    let closed = || tube::closed(a, ae, b, be, res.approx().mm(), bar);
    match tube::tangent(a, b, res.approx().mm(), bar) {
        Some(true) => match closed()? {
            Some(t) => Ok(t),
            None => traced_here(
                a, ae, b, be, acc, gaps, crossings, res, within, keep, rule, budget, stop,
            ),
        },
        Some(false) => {
            match traced_here(
                a, ae, b, be, acc, gaps, crossings, res, within, keep, rule, budget, stop,
            ) {
                Err(e) if !matches!(e, SsiError::Stopped) => closed()?.ok_or(e),
                other => other,
            }
        }
        None => traced_here(
            a, ae, b, be, acc, gaps, crossings, res, within, keep, rule, budget, stop,
        ),
    }
}

/// [`intersect_here`] by the general method: the field path, shared rims, or the survey's
/// plans traced, which also run where the field path cannot resolve a square.
fn traced_here(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    acc: [Accuracy; 2],
    gaps: Option<[f64; 2]>,
    crossings: &[RimCrossing],
    res: Resolution,
    within: Length,
    mut keep: Keep<'_>,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    // NURBS against NURBS is traced in one order of the operands, by the march or by the
    // field path over a planar side (once row PF2114 routes one there; until then such a
    // pair has no field side), and turned back, so that either order gives
    // the same bits mirrored. The field path's choice of side does not depend on the order,
    // but its run's direction does (`n_a x n_b`), and the march's thinning of the run starts
    // at its first vertex. With an analytic side, the field path takes the operands as given.
    let nurbs = matches!((a, b), (Surface::Nurbs(_), Surface::Nurbs(_)));
    // The room check's sampled march (`Rule::by_leaves`) takes every pair in the march's one
    // order, as a NURBS pair.
    let swap = (rule.by_leaves() || nurbs || field::field_side([a, b], [ae, be], 0.0).is_none())
        && key(b, be) < key(a, ae);
    let [acc_a, acc_b] = acc;
    let (a, ae, b, be, acc) = if swap {
        (b, be, a, ae, [acc_b, acc_a])
    } else {
        (a, ae, b, be, acc)
    };
    let gaps = gaps.map(|[ga, gb]| if swap { [gb, ga] } else { [ga, gb] });
    let crossings: Vec<RimCrossing> = crossings
        .iter()
        .map(|c| match *c {
            RimCrossing::Through { side, uv } if swap => {
                RimCrossing::Through { side: 1 - side, uv }
            }
            c => c,
        })
        .collect();
    if swap {
        keep = turned(keep);
    }
    // Two NURBS patches on opposite sides of the plane of a rim each has in it meet only along
    // those rims, when the proof of the pin's boundary plane test closes (row PF693): the
    // route is taken from the nets, before the survey, as the pin asks it first.
    let tol = coincident(res, acc[0], acc[1]).mm();
    let planes = keep.as_mut().map(|(st, ids)| (&mut **st, *ids));
    if let Some(t) = plane::boundary_plane([a, b], [ae, be], tol, swap, planes, budget, stop)? {
        return Ok(t);
    }
    let survey = Survey::new_kept(
        a,
        ae,
        b,
        be,
        acc,
        res,
        keep.as_mut().map(|(st, ids)| (&mut **st, *ids)),
        budget,
        stop,
    )?;
    if rule.by_leaves() {
        return leaves_marched(
            [a, b],
            [ae, be],
            &survey,
            swap,
            &[],
            (within, gaps),
            rule,
            budget,
            stop,
        );
    }
    let found = survey.candidates();
    // The nodes the caller states, each taken only where the two surfaces are proved to touch,
    // crossing, within the resolution of it, which is then the node's own reach. Any other is
    // left out and the pair answered as if it were not stated. Decided before any trace.
    let mut given: Vec<TouchEnd> = Vec::new();
    for c in &crossings {
        let &RimCrossing::Node { at } = c else {
            continue;
        };
        let floor = found.floor();
        if let Some((t, touch_end::Contact::Crossing)) =
            touch_end([a, b], [ae, be], at, 0.0, floor, budget, stop)?
            && (t.point - at).length() <= floor
        {
            given.push(t);
        }
    }
    let field = match given.first() {
        Some(t) => Err(SsiError::Unresolved {
            at: t.point,
            size: Length::from_mm(t.err),
        }),
        None => field::trace_by(
            found,
            [a, b],
            [ae, be],
            (found.floor(), within.mm()),
            &crossings,
            rule,
            budget,
            stop,
        ),
    };
    match field {
        // A pcurve of a branch over a NURBS patch is a B-spline, which turns.
        Ok(Some(t)) if swap => {
            return t.turned().ok_or_else(|| SsiError::Uncertified {
                at: a.point(ae.mid()),
            });
        }
        Ok(Some(t)) => return Ok(t),
        Ok(None) => {}
        // Where the field path cannot resolve a square, the pin's method, its march from
        // the survey's seeds, may still trace the pair: march it, in the one order of the
        // operands the march takes, and keep the field path's refusal where the march
        // refuses too (row PT13). As the pin skips a pair whose normals lie within 5 degrees
        // at its seed, a square where the surfaces touch (a tangent node or touch, which the
        // field path refuses where it lies) keeps its refusal unmarched. The march spends
        // the caller's budget; its own bounds are the pin's trace limits (`march`).
        //
        // Where the surfaces touch at the square (normals within the 5 degrees), the march
        // still runs from the survey's transverse seeds, as the pin's per-seed skip does,
        // once the point is proved a common tangency whose relative curvature is certified
        // indefinite: a crossing node, which the branches arriving from both sides join
        // (`touch_end`, row PF1102). Every other node the survey cannot resolve is
        // classified the same way before the march (`settled`). A definite or undecided
        // contact, or none, keeps the refusal.
        Err(e @ SsiError::Unresolved { at, size }) => {
            let tacnode = Tacnode::of(a, b, tol).filter(|t| t.holds(at, size.mm()));
            let ends: Vec<TouchEnd> = if !given.is_empty() {
                given
            } else if crosses_at(a, ae, b, be, at, budget, stop) {
                Vec::new()
            } else if let Some(end) = match tacnode {
                // The pin's torus/cylinder tacnode (#30927): its contact, where the four
                // half-branches end ([`tacnode`]), is the march's touch end.
                Some(t) => t.end([a, b], [ae, be], tol, budget, stop)?,
                None => None,
            } {
                vec![end]
            } else {
                let res = found.floor();
                match touch_end([a, b], [ae, be], at, size.mm(), res, budget, stop)? {
                    Some((t, touch_end::Contact::Crossing)) => vec![t],
                    // A NURBS pair the march traced whole before its planar side had a form
                    // (row PF2114) is marched as it was, touch and all: the march reads a
                    // touch it meets (row PF1072), as the pin's survey of such a pair does.
                    _ if nurbs => Vec::new(),
                    _ => return Err(e),
                }
            };
            // The Sample arm of the tacnode's march (row PF5166): the pin's route, its march
            // from its start points (`Survey::leaf_seeds`; no critical-point survey) with the
            // contact a touch end the half-branches stop at, as the pin's march stops at it
            // (`step_on_torus_cylinder_tacnode`, `TacnodeStep::StopAtContact`). Prove keeps the
            // survey's plans, each pair's critical points proved.
            let by_leaves =
                rule.samples() && tacnode.is_some_and(|c| ends.iter().any(|t| t.point == c.star()));
            // Operands the field path took swapped into the march's order (`swap`) are marched
            // so and turned back.
            let marched = if key(b, be) < key(a, ae) {
                let [acc_a, acc_b] = acc;
                let back: Vec<TouchEnd> = ends.iter().map(|t| t.swapped()).collect();
                let keep = turned(keep);
                Survey::new_kept(b, be, a, ae, [acc_b, acc_a], res, keep, budget, stop).and_then(
                    |s| {
                        let gaps = gaps.map(|[ga, gb]| [gb, ga]);
                        if by_leaves {
                            return leaves_marched(
                                [b, a],
                                [be, ae],
                                &s,
                                true,
                                &back,
                                (within, gaps),
                                rule,
                                budget,
                                stop,
                            );
                        }
                        marched(
                            b,
                            be,
                            a,
                            ae,
                            &s,
                            true,
                            &back,
                            Some(within),
                            gaps,
                            rule,
                            budget,
                            stop,
                        )
                    },
                )
            } else if by_leaves {
                leaves_marched(
                    [a, b],
                    [ae, be],
                    &survey,
                    swap,
                    &ends,
                    (within, gaps),
                    rule,
                    budget,
                    stop,
                )
            } else {
                marched(
                    a,
                    ae,
                    b,
                    be,
                    &survey,
                    swap,
                    &ends,
                    Some(within),
                    gaps,
                    rule,
                    budget,
                    stop,
                )
            };
            // A tacnode's contact on a rim of either face (a vertex of both; row PF5124): the
            // face pair may hold none of the four half-branches, which then leave across the
            // rims at once into the neighbouring faces, and the march, from the survey's seeds
            // elsewhere on the pair, rightly finds no branch. The pair meets at the contact
            // alone: answered as that touch, not as a crossing node whose branches were lost.
            let rim = ends.first().filter(|t| {
                tacnode.is_some_and(|c| c.star() == t.point) && !off_rims([a, b], [ae, be], t)
            });
            if let Some(&end) = rim {
                let marched = marched.map(|mut traced| {
                    if traced.branches.is_empty() && traced.touches.is_empty() {
                        traced.touches.push(Touch {
                            point: end.point,
                            uv: end.uv,
                        });
                    }
                    traced
                });
                return kept(false, marched, e);
            }
            return kept(!ends.is_empty(), marched, e);
        }
        Err(e) => return Err(e),
    }
    marched(
        a,
        ae,
        b,
        be,
        &survey,
        swap,
        &[],
        Some(within),
        gaps,
        rule,
        budget,
        stop,
    )
}

/// The pin's route for the room check's sampled march (row PF3955, `Rule::by_leaves`): no
/// field path and no critical solve. Shared rims as [`marched`] answers them; else the march
/// from the pin's start points on the candidate pairs (`Survey::leaf_seeds`: each rim side's
/// local solve, `find_boundary_start_points_under`, and each pair's local solve from its
/// middles, `find_interior_curves`), none where no solve lands. The answer is only read
/// (`Rule::queried`), and owes `Owed::InteriorStart` where pairs were left to seed. Marched
/// [`Rule::at_starts`] but not held to its starts ([`march::Marched::accounted`]): a start that
/// gave no curve is refused here only where no start gave a curve, node or touch (row PF7324).
#[allow(clippy::too_many_arguments)]
fn leaves_marched(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    survey: &Survey,
    swap: bool,
    touch: &[TouchEnd],
    (within, gaps): (Length, Option<[f64; 2]>),
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let found = survey.candidates();
    let tol = found.tolerance();
    if let Some(t) = shared::shared_rims([a, b], [ae, be], tol, swap, budget, stop)? {
        return Ok(t);
    }
    let seeds = survey.leaf_seeds(budget, stop)?;
    if seeds.is_empty() {
        return Ok(Traced {
            owed: sampled_seeds(None, rule, false, found),
            ..Traced::default()
        });
    }
    let m = march::march(
        [a, b],
        [ae, be],
        &seeds,
        &[],
        &[],
        touch,
        tol,
        found.floor(),
        Some(within),
        gaps,
        swap,
        rule.at_starts(),
        budget,
        stop,
    )?;
    // As in [`settled`]: seeds with no curve, node or touch from them are a lost answer.
    if m.branches.is_empty()
        && m.nodes.is_empty()
        && m.grazed.is_empty()
        && let Some(s) = seeds.first()
    {
        return Err(SsiError::Unresolved {
            at: s.point,
            size: Length::from_mm(tol),
        });
    }
    Ok(Traced {
        branches: m.branches,
        nodes: m.nodes,
        touches: m.grazed,
        coincident: Vec::new(),
        owed: sampled_seeds(m.owed, rule, false, found),
        strips: Vec::new(),
    })
}

/// Whether touch end `t` lies off every rim of both extents, by more than its reach
/// (`march::NEAR` times its error) in space: strictly inside each in uv, and each side line
/// through its uv farther than the reach from it.
fn off_rims([a, b]: [&Surface; 2], [ae, be]: [&Extent2d; 2], t: &TouchEnd) -> bool {
    let reach = march::NEAR * t.err;
    let off = |s: &Surface, e: &Extent2d, p: Point2| {
        let strictly = p.x > e.x_min() && p.x < e.x_max() && p.y > e.y_min() && p.y < e.y_max();
        strictly
            && [
                Point2::new(e.x_min(), p.y),
                Point2::new(e.x_max(), p.y),
                Point2::new(p.x, e.y_min()),
                Point2::new(p.x, e.y_max()),
            ]
            .iter()
            .all(|q| (s.point(*q) - t.point).length() > reach)
    };
    off(a, ae, t.uv[0]) && off(b, be, t.uv[1])
}

/// The answer of the march run where the field path refused with `e`: a cut (stop or
/// budget) passes through, any other march refusal keeps `e`. Where the march ran from
/// proved crossing nodes (`crossing`), the nodes have branches through them: a march that
/// finds none has lost them, and keeps `e` too, never an empty answer.
fn kept(
    crossing: bool,
    marched: Result<Traced, SsiError>,
    e: SsiError,
) -> Result<Traced, SsiError> {
    match marched {
        Err(cut @ (SsiError::Stopped | SsiError::Budget(_))) => Err(cut),
        Err(_) => Err(e),
        Ok(t) if crossing && t.branches.is_empty() => Err(e),
        ok => ok,
    }
}

/// The pin's seed test for its march: whether the surfaces' normals at their feet of `at`
/// lie more than 5 degrees apart. A foot that cannot be found, or a point with no normal,
/// does not cross.
fn crosses_at(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    at: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> bool {
    let mut normal = |s: &Surface, e: &Extent2d| {
        let uv = s
            .invert(at, None, Some(e), budget, stop)
            .ok()?
            .into_foot()
            .at;
        s.normal(uv, [Approach::Above; 2])
    };
    match (normal(a, ae), normal(b, be)) {
        (Some(na), Some(nb)) => !na.is_parallel_to(*nb, 5.0f64.to_radians()),
        _ => false,
    }
}

/// The survey's plans traced: the pair's answer where no side has an implicit form, and where
/// the field path refuses a square it cannot resolve.
fn marched(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    survey: &Survey,
    swap: bool,
    touch: &[TouchEnd],
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let tol = survey.candidates().tolerance();
    // Two patches on one basis whose rims are shared meet along the rims alone, when the
    // proof of 73 §36 closes; the survey would refuse at their corners.
    if let Some(t) = shared::shared_rims([a, b], [ae, be], tol, swap, budget, stop)? {
        return Ok(t);
    }
    surveyed(
        a, ae, b, be, survey, swap, touch, aim, gaps, rule, budget, stop,
    )
}

/// The survey's pairs settled, and the curves through its seeds and nodes marched.
fn surveyed(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    survey: &Survey,
    swap: bool,
    touch: &[TouchEnd],
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    settled(
        [a, b],
        [ae, be],
        survey,
        swap,
        false,
        touch,
        aim,
        gaps,
        rule,
        &[],
        None,
        budget,
        stop,
    )
    .map(|(t, _)| t)
}

/// [`surveyed`]; with `search`, the pairs the survey leaves undecided are searched from their
/// middles instead of refusing it ([`interior`], row PF1053 step 2), each point that
/// converges a seed of the march. The flag says whether any pair was so searched: the answer
/// then rests on the search. The pairs searched skip those near `rims` too: curves found
/// before the search, as the pin's boundary curves (row PF3638). Under a sampled `rule`
/// with `search` (the Sample arm of `DecisionSite::MarchCert`, row PF4337) no pair's plan is
/// proved: every pair is searched from its middles, and a start `known` says was found before
/// the search is passed over, as the pin's `is_point_on_curve` passes a start on a curve
/// found. With `known` (the rest beside the curves the along reading found, under that arm)
/// no valley is sought either, unless the answer is only read ([`Rule::by_leaves`]): the pin's search of its leaf pairs away from the curves found
/// (`find_interior_curves_from_node_pairs`, `AdvSurfaceIntersector::find_interior_curves`)
/// solves each pair from its middles and has no critical-point survey (row PF4518).
fn settled(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    survey: &Survey,
    swap: bool,
    search: bool,
    touch: &[TouchEnd],
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    rule: Rule,
    rims: &[(Curve, Extent1d)],
    mut known: Option<&mut Known<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, bool), SsiError> {
    let found = survey.candidates();
    let tol = found.tolerance();
    // A valley refuses the whole intersection: its least point, a contact of order above 2
    // (singular) before one of order 2 (a curve to trace). Beside the curves found (`known`)
    // under that arm the pin's route seeks none (row PF4518): its leaf pairs are each
    // solved from their middles, and a valley there is owed as `Owed::BoundaryCurve` owes
    // what the search of the rest does not see. In the rotated far frame of the rod run into
    // a thread the valleys' solves over 1303 pairs found none and were 0.59G of the op.
    // `known` comes only with a sampled rule, made only in a fork's sampled arm; an answer
    // only read (`Rule::queried`, the room check's arm) still seeks them, as do Prove and
    // Defer, whose rule is the certified one.
    let valleys = if known.is_some() && !rule.by_leaves() {
        Vec::new()
    } else {
        survey.valleys(budget, stop)?
    };
    // The Sample arm (row PF3963): a valley of order 2 whose form at its point is indefinite
    // is a crossing node, where the pin's traces pass through and are split
    // (`split_curves_at_singular_points`), and the march traces its four arms
    // (`Owed::SampledNode`). Prove keeps the refusal.
    let mut sampled_nodes: Vec<Critical> = Vec::new();
    let add_node = |c: &Critical, into: &mut Vec<Critical>| -> bool {
        let Some(n) = c.sampled_node().filter(|_| search) else {
            return false;
        };
        if !into.iter().any(|o| (o.point - n.point).length() <= tol) {
            into.push(n);
        }
        true
    };
    // A valley within a tacnode's reach is the contact's, as a plan's critical point is
    // (below; row PF5124): the branches there lie within the coincidence of each other and of
    // the cylinder's generator through the contact, and the march joins them at it.
    let tacnode = Tacnode::of(a, b, tol);
    let valleys: Vec<&Critical> = valleys
        .iter()
        .filter(|c| !tacnode.is_some_and(|t| t.owns(touch, c.point)))
        .filter(|c| !add_node(c, &mut sampled_nodes))
        .collect();
    let flat = valleys
        .iter()
        .filter(|c| c.kind == CriticalKind::Valley { flat: true })
        .map(|c| c.point)
        .reduce(|p, q| if less(q, p) { q } else { p });
    if let Some(at) = flat {
        return Err(SsiError::Singular {
            at,
            kind: SingularKind::DegenerateForm,
        });
    }
    if let Some(at) = valleys
        .iter()
        .map(|c| c.point)
        .reduce(|p, q| if less(q, p) { q } else { p })
    {
        return Err(SsiError::Untraced { at });
    }
    let mut touches = Vec::new();
    let mut lenses = Vec::new();
    let mut seeds: Vec<Seed> = Vec::new();
    let mut nodes: Vec<&Critical> = Vec::new();
    // The refusal names the least point (x, then y, then z), so it does not depend on the
    // order of the operands.
    let mut singular: Option<(Point3, SingularKind)> = None;
    let mut untraced: Option<Point3> = None;
    // Every node the survey cannot resolve is classified here, before the march: a proved
    // crossing joins the touch ends, anything else keeps the survey's refusal (row PF1102;
    // on every route since PF1256: where neither side has an implicit form, a piece edge
    // through a tangent crossing, a double root its seed solve cannot isolate, refused the
    // NURBS pair outright, where the pin reports the crossing and traces the branches
    // through it).
    let mut ends: Vec<TouchEnd> = touch.to_vec();
    let (plans, aside) = if search && rule.samples() {
        // The Sample arm (row PF4337): every pair is set aside and searched from its middles,
        // as the pin searches its leaf pairs (`find_interior_curves_from_node_pairs`) once its
        // boundary curves are traced; no plan is proved.
        (Vec::new(), found.pairs().to_vec())
    } else if search {
        survey.plans_beside(budget, stop)?
    } else {
        let res = found.floor();
        // The judge answers only yes or no; the budget or the stop running out in it ends
        // the survey with that error (the answer never depends on the budget).
        let mut ended: Option<SsiError> = None;
        let planned = {
            let mut node = |at: Point3, size: f64, budget: &mut Budget| {
                // A refusal beside a proved corner end, where the nets are proved within the
                // resolution of each other (row PF2542).
                if ends
                    .iter()
                    .any(|o| touch_end::covered([a, b], o, at, size, res))
                {
                    return true;
                }
                // The pin's torus/cylinder tacnode (#30927): a square about its contact is
                // the contact's, a touch end the four half-branches arrive at ([`tacnode`]).
                if let Some(t) = tacnode.filter(|t| t.holds(at, size)) {
                    match t.end([a, b], [ae, be], tol, budget, stop) {
                        Ok(Some(t)) => {
                            if !ends
                                .iter()
                                .any(|o| (o.point - t.point).length() <= o.err.max(t.err))
                            {
                                ends.push(t);
                            }
                            return true;
                        }
                        Ok(None) => {}
                        Err(e) => {
                            ended.get_or_insert(e);
                            return false;
                        }
                    }
                }
                match touch_end([a, b], [ae, be], at, size, res, budget, stop) {
                    Ok(Some((t, touch_end::Contact::Crossing))) => {
                        if !ends
                            .iter()
                            .any(|o| (o.point - t.point).length() <= o.err.max(t.err))
                        {
                            ends.push(t);
                        }
                        true
                    }
                    // A refusal beside a corner end the survey has not met yet: that corner,
                    // found from the knots, proved and kept as the node is when the survey
                    // meets it, so the verdict does not depend on which of the two the survey
                    // meets first (row PF2567).
                    Ok(_) => match touch_end::covering_corner([a, b], [ae, be], at, size, res) {
                        Some(t) => {
                            if !ends
                                .iter()
                                .any(|o| (o.point - t.point).length() <= o.err.max(t.err))
                            {
                                ends.push(t);
                            }
                            true
                        }
                        None => false,
                    },
                    Err(e) => {
                        ended.get_or_insert(e);
                        false
                    }
                }
            };
            survey.plans_with(&mut node, loops::Seeding::of(rule), budget, stop)
        };
        match ended {
            // The judge ran on the survey's own share of the budget: whose limit ended it, the
            // caller's or the survey's, is what the survey says.
            Some(e @ SsiError::Budget(_)) => return Err(planned.err().unwrap_or(e)),
            Some(e) => return Err(e),
            None => {}
        }
        (planned?, Vec::new())
    };
    // The pin's order again: its start points on the faces' own sides
    // (`find_boundary_start_points_under`) are traced before any pair is searched from its
    // middles, so a short curve that crosses a side is found though no middle's solve lands on
    // it (row PF6453: two ring rounds whose windows end at their crossing node answered no
    // curve at all). Beside the curves found (`known`) the caller has traced the sides.
    // perf: up to eight local solves a pair on the extents' sides, only where the survey
    // refused and the sampled search answers (PF6453).
    let mut starts: Vec<Seed> = Vec::new();
    if search && rule.samples() && known.is_none() {
        for pair in &aside {
            budget.charge(1)?;
            stop.check()?;
            if !interior::passed_rims(pair, rims, tol, budget, stop)? {
                starts.extend(survey.rim_starts(pair));
            }
        }
        // A start where the surfaces are tangent is classified as the survey's refusals are: no
        // walk can step off a crossing node there, and the branches arrive at it from the other
        // starts. One such node reached by none refuses the answer, as below.
        // perf: a foot on each surface a start, and the node's proof where they are tangent.
        for s in &starts {
            let at = s.point;
            if ends
                .iter()
                .any(|t| (t.point - at).length() <= march::NEAR * t.err)
                || crosses_at(a, ae, b, be, at, budget, stop)
            {
                continue;
            }
            if let Some((t, touch_end::Contact::Crossing)) =
                touch_end([a, b], [ae, be], at, tol, found.floor(), budget, stop)?
            {
                ends.push(t);
            }
        }
    }
    let touch = ends.as_slice();
    let mut add = |s: &Seed| {
        if !seeds.iter().any(|o| o.same_as(s, tol)) {
            seeds.push(*s);
        }
    };
    for plan in &plans {
        if let Loops::Critical { points, .. } = &plan.loops {
            for c in points {
                // A critical point within a tacnode's reach is the contact's: the branches
                // there are not told apart at the coincidence, and the march joins them at it.
                if tacnode.is_some_and(|t| t.owns(touch, c.point)) {
                    continue;
                }
                match c.kind {
                    CriticalKind::Singular(kind) => {
                        if singular.is_none_or(|(p, _)| less(c.point, p)) {
                            singular = Some((c.point, kind));
                        }
                    }
                    CriticalKind::Touch => {
                        lenses.push(c.lens());
                        touches.push(Touch {
                            point: c.point,
                            uv: if swap { [c.uv[1], c.uv[0]] } else { c.uv },
                        });
                    }
                    CriticalKind::Node => nodes.push(c),
                    // A contact of order above 2: an isolated touch and a curve of them are
                    // not told apart.
                    CriticalKind::Valley { flat: true } => {
                        let kind = SingularKind::DegenerateForm;
                        if singular.is_none_or(|(p, _)| less(c.point, p)) {
                            singular = Some((c.point, kind));
                        }
                    }
                    CriticalKind::Valley { flat: false } if !add_node(c, &mut sampled_nodes) => {
                        least(&mut untraced, c.point);
                    }
                    _ => {}
                }
                c.ray.iter().for_each(&mut add);
            }
        }
        plan.seeds.iter().for_each(&mut add);
    }
    starts.iter().for_each(&mut add);
    nodes.extend(sampled_nodes.iter());
    let searched = !aside.is_empty() || !sampled_nodes.is_empty();
    // Under the sampled seeding every plan's pair is searched from its middles after the
    // march, as the pin searches its leaf pairs (`find_interior_curves_from_node_pairs`):
    // one at a time, each passed over where a curve found so far runs through it (row
    // PF4331; seeding every pair up front marched thousands of seeds along one curve).
    // `search` sets pairs aside under the proved seeding only, so at most one list is filled.
    let inner_pairs: Vec<PiecePair> =
        if loops::Seeding::of(rule) == loops::Seeding::Sampled && !search {
            plans.iter().map(|p| p.pair).collect()
        } else {
            Vec::new()
        };
    if let Some((at, kind)) = singular {
        return Err(SsiError::Singular { at, kind });
    }
    if let Some(at) = untraced {
        return Err(SsiError::Untraced { at });
    }
    if seeds.is_empty()
        && nodes.is_empty()
        && aside.is_empty()
        && inner_pairs.is_empty()
        && touch.is_empty()
    {
        return Ok((
            Traced {
                touches,
                owed: sampled_seeds(None, rule, search, found),
                ..Traced::default()
            },
            searched,
        ));
    }
    // The search's rim seeds are the pin's start points; the survey's are proved.
    let traced_by = if search { rule.at_starts() } else { rule };
    let marched = |seeds: &[Seed], budget: &mut Budget| {
        if seeds.is_empty() && nodes.is_empty() {
            return Ok(march::Marched {
                branches: Vec::new(),
                nodes: Vec::new(),
                grazed: Vec::new(),
                owed: None,
                fruitless: Vec::new(),
            });
        }
        let floor = found.floor();
        march::march(
            [a, b],
            [ae, be],
            seeds,
            &nodes,
            &[],
            touch,
            tol,
            floor,
            aim,
            gaps,
            swap,
            traced_by,
            budget,
            stop,
        )
    };
    let undecided = |at: Point3| SsiError::Unresolved {
        at,
        size: Length::from_mm(tol),
    };
    let mut m = marched(&seeds, budget)?;
    // The pin's order (`find_interior_curves_from_node_pairs`, after the boundary traces):
    // each pair set aside, unless a curve found so far (or a rim found before) passes its
    // boxes, is searched from its middles; a point that converges off every curve found seeds
    // the march again.
    for pair in aside.iter().chain(&inner_pairs) {
        budget.charge(1)?;
        stop.check()?;
        if interior::passed(pair, &m.branches, tol, budget, stop)?
            || interior::passed_rims(pair, rims, tol, budget, stop)?
        {
            continue;
        }
        let Some((point, uv)) = interior::start([a, b], [ae, be], pair, tol) else {
            continue;
        };
        match rim_curves::on_branch(point, &m.branches, tol, budget, stop) {
            Ok(false) => {}
            // The pin's point on a curve already found.
            Ok(true) => continue,
            // Neither on a curve found nor off them all: it may start one the answer would miss.
            Err(rims::Cut::Undecided) => return Err(undecided(point)),
            Err(rims::Cut::End(e)) => return Err(e),
        }
        // A start the caller knows for found before the search (the Sample arm in
        // `rim_curves`, row PF4337): the pin's point on a curve already found, its
        // `out.curves_3d` holding its boundary curves too.
        if let Some(known) = known.as_deref_mut() {
            match known(point, uv, budget, stop) {
                Ok(false) => {}
                Ok(true) => continue,
                Err(rims::Cut::Undecided) => return Err(undecided(point)),
                Err(rims::Cut::End(e)) => return Err(e),
            }
        }
        seeds.push(Seed::found(point, uv, Site::Interior));
        m = marched(&seeds, budget)?;
    }
    // A proved crossing node has branches through it, which the march reaches from the
    // seeds of the other pairs (row PF1102). One it reached by none has lost them: every
    // pair around it was taken whole for the node, seeds on their edges too (PF72, #24307:
    // a thickened twisted strip's end faces turned 60 degrees, whose four branches lie in
    // the four pairs about the node). The survey's refusal there stands, as [`kept`]
    // keeps it for a given node, never an answer without the branches.
    // perf: SD48, where this fires the pair is surveyed again on the sampled route, and the
    // survey's interval enclosures of nearly tangent faces cost up to 2.8x the pin's op.
    let inside = |t: &TouchEnd| off_rims([a, b], [ae, be], t);
    // A tacnode's contact on a rim of either face (a vertex of both, where the face pair
    // holds only some of its half-branches, which leave across the rims at once) is not
    // reached by the march: its branches there are the faces' sides (row PF5124).
    let rim_tacnode = |t: &TouchEnd| tacnode.is_some_and(|c| c.star() == t.point) && !inside(t);
    if let Some(t) = touch.iter().find(|t| !m.reaches(t) && !rim_tacnode(t)) {
        return Err(SsiError::Unresolved {
            at: t.point,
            size: Length::from_mm(t.err),
        });
    }
    // A proved crossing node away from the nets' rims is two branches crossing (the relative
    // curvature certified indefinite: its zero set there is two transversal curves), so four
    // arms leave it. A march that reached it by fewer has lost the others (row PF3656: a
    // saddle node on a knot line, the pairs about it taken whole for the node, the seeds of
    // three of its arms with them). It is refused there as an unreached node is, never
    // answered with the arms it found. A node within its reach of a rim may have arms that
    // leave across the rim at once (a tangent node at a face's side, row PF2451), and a
    // crossing corner of both nets has its own arms ([`touch_end::arms`]): neither is
    // counted. The reach is read at each side level with the node's uv.
    if let Some(t) = touch
        .iter()
        .find(|t| inside(t) && touch_end::arms([a, b], t).is_empty() && m.arms_at(t) != 4)
    {
        return Err(SsiError::Unresolved {
            at: t.point,
            size: Length::from_mm(t.err),
        });
    }
    // A thin lens's touch inside a traced loop: the loop left the pair whose proof bounds
    // the lens's depth, so it is answered as traced (module docs of `loops`).
    let mut touches: Vec<Touch> = touches
        .into_iter()
        .zip(lenses)
        .filter(|(t, lens)| !lens || !m.branches.iter().any(|b| surrounds(b, t.uv[0])))
        .map(|(t, _)| t)
        .collect();
    // A curve that only grazes a corner of the extents meets them at its seed alone (row
    // PF1073): that point is the intersection there, as the pin's boundary plane test answers
    // it, not nothing.
    for &g in &m.grazed {
        if !touches.iter().any(|t| (t.point - g.point).length() <= tol) {
            touches.push(g);
        }
    }
    // A start is a meeting of the two surfaces: where the sampled search landed on one that is
    // not shown to lie on a curve, node or touch of the answer, the answer may have lost it,
    // whatever else it found (rows PF6719, PF6772).
    // perf: each start that gave nothing is measured against every branch, only in the search.
    if search {
        m.accounted(&touches, tol, budget, stop)?;
    }
    // A start is a meeting of the two surfaces: where the survey or the search landed on one
    // and the march came back with no curve, node or touch, the answer has lost it, and is no
    // answer without curves (rows PF6719, PF7324).
    if m.branches.is_empty()
        && m.nodes.is_empty()
        && touches.is_empty()
        && let Some(s) = seeds.first()
    {
        return Err(SsiError::Unresolved {
            at: s.point,
            size: Length::from_mm(tol),
        });
    }
    Ok((
        Traced {
            branches: m.branches,
            nodes: m.nodes,
            touches,
            coincident: Vec::new(),
            owed: sampled_seeds(m.owed, rule, search, found)
                .into_iter()
                .chain((!sampled_nodes.is_empty()).then_some(Owed::SampledNode))
                .min(),
            strips: Vec::new(),
        },
        searched,
    ))
}

/// Whether a start the search of [`settled`] lands on (its point, and its parameters in the
/// order the pair is worked in) was found before the search, told the budget and the stop.
type Known<'k> = dyn FnMut(Point3, [Point2; 2], &mut Budget, &Stop) -> Result<bool, rims::Cut> + 'k;

/// What an answer [`settled`] marches owes: the march's own debt, and `Owed::InteriorStart`
/// where its pairs were seeded by the sampled arm ([`loops::Seeding::Sampled`], row PF3757),
/// the lesser kind where both are owed (one record per answer, for determinism).
fn sampled_seeds(
    marched: Option<Owed>,
    rule: Rule,
    search: bool,
    found: &Candidates<'_>,
) -> Option<Owed> {
    let seeded =
        (!search && rule.samples() && !found.pairs().is_empty()).then_some(Owed::InteriorStart);
    match (marched, seeded) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// Whether closed branch `b`'s pcurve on the first surface (a polyline: the march's are of
/// degree 1) winds around `uv`, by the crossings of a ray along `u`.
fn surrounds(b: &Branch, uv: Point2) -> bool {
    let (Ends::Closed, Curve2::Nurbs(c)) = (b.ends, &b.pcurves[0]) else {
        return false;
    };
    let pts = c.points();
    let mut inside = false;
    for (p, q) in pts.iter().zip(pts.iter().cycle().skip(1)) {
        let ([px, py], [qx, qy]) = (*p, *q);
        if (py > uv.y) != (qy > uv.y) && uv.x < px + (uv.y - py) / (qy - py) * (qx - px) {
            inside = !inside;
        }
    }
    inside
}

/// The Sample arm where the general method refuses [`SsiError::Unresolved`] (PF3638, PF4230): the
/// survey's plans traced as [`marched`] traces them, but each pair of pieces the survey leaves
/// undecided is set aside and searched from its middles instead of refusing
/// ([`settled`] with its search, the pin's `find_interior_curves_from_node_pairs` with
/// `Surface::local_surface_intersect`, as [`rim_curves`] searches the rest of two patches met
/// along their sides). A pair near a side of one patch that lies along the other is passed over,
/// as the pin passes over those near its boundary curves, the sides read even where one is
/// undecided ([`rim_curves::rim_stretches`]). The march's spans are proved; what is sampled is
/// that a pair the search passes over holds no curve, and that a curve it seeds is all the pair holds: the answer owes
/// `Owed::InteriorStart`. `rule` is the march's, the sampled arm of `DecisionSite::MarchCert`
/// this is asked under: the sides are met and the pairs searched as that arm meets and searches
/// them (row PF4388; under it the survey proves no plan and every pair is searched from its
/// middles, the pin's route, [`settled`]). `None` where no pair was undecided (the refusal came from elsewhere)
/// or the survey or the march refuses: the caller keeps its refusal. Operands in the march's one
/// order ([`key`]), turned back.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`].
fn searched(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    within: Length,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Traced, Owed)>, SsiError> {
    let swap = key(b, be) < key(a, ae);
    let (a, ae, b, be, acc) = if swap {
        (b, be, a, ae, [acc[1], acc[0]])
    } else {
        (a, ae, b, be, acc)
    };
    let answer = Survey::new_kept(a, ae, b, be, acc, res, None, budget, stop).and_then(|survey| {
        let tol = survey.candidates().tolerance();
        if shared::shared_rims([a, b], [ae, be], tol, swap, budget, stop)?.is_some() {
            // Shared rims are [`marched`]'s answer, which refused: nothing to search.
            return Ok(None);
        }
        // The sides that lie along the other patch: the pin's boundary curves, near which it
        // passes over the pairs it searches (row PF3638).
        let rims = rim_curves::rim_stretches([a, b], [ae, be], acc, res, rule, budget, stop)?;
        settled(
            [a, b],
            [ae, be],
            &survey,
            swap,
            true,
            &[],
            Some(within),
            None,
            rule,
            &rims,
            None,
            budget,
            stop,
        )
        .map(|(t, searched)| searched.then_some(t))
    });
    match answer {
        Err(cut @ (SsiError::Budget(_) | SsiError::Stopped)) => Err(cut),
        Err(_) => Ok(None),
        // Owed whatever was found, no curve included: no solve landing is no proof that the pairs
        // searched hold none. The lesser kind where the march also owes (a sampled node, PF3963).
        Ok(t) => Ok(t.map(|t| {
            let owed = t
                .owed
                .map_or(Owed::InteriorStart, |o| o.min(Owed::InteriorStart));
            (t, owed)
        })),
    }
}

/// The order key of an operand: its extent's bits, then its points' at a 3 x 3 grid.
fn key(s: &Surface, e: &Extent2d) -> Vec<u64> {
    let mut k = vec![
        e.x_min().to_bits(),
        e.x_max().to_bits(),
        e.y_min().to_bits(),
        e.y_max().to_bits(),
    ];
    for i in 0..3 {
        for j in 0..3 {
            let (fu, fv) = (f64::from(i) / 2.0, f64::from(j) / 2.0);
            let uv = Point2::new(
                e.x_min() + (e.x_max() - e.x_min()) * fu,
                e.y_min() + (e.y_max() - e.y_min()) * fv,
            );
            k.extend(s.point(uv).to_array().map(f64::to_bits));
        }
    }
    k
}

/// Keeps in `slot` the least point (x, then y, then z) of those offered.
fn least(slot: &mut Option<Point3>, p: Point3) {
    if slot.is_none_or(|q| less(p, q)) {
        *slot = Some(p);
    }
}

/// Whether `a` is before `b`, by x, then y, then z.
fn less(a: Point3, b: Point3) -> bool {
    a.x.total_cmp(&b.x)
        .then(a.y.total_cmp(&b.y))
        .then(a.z.total_cmp(&b.z))
        .is_lt()
}

#[cfg(test)]
mod tests;
