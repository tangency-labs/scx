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
mod cover;
mod difference;
mod feet;
mod field;
mod flat;
mod form_runs;
mod implicit;
mod interior;
mod lens;
mod local;
mod loops;
mod march;
mod mirror_rings;
pub(crate) use march::node_branches;
mod near;
mod net;
mod patch;
mod spindle_arc;
mod spindle_edge;
pub(crate) use patch::lift;
mod pieces;
mod plane;
mod region;
mod restated;
mod rim_curves;
mod rim_point;
mod rims;
mod ring_joint;
mod ring_pair;
mod same_place;
mod sampled;
pub(crate) use sampled::{PIN_SPAN_TURN, record};
mod shared;
mod solve;
mod tacnode;
mod tangent;
mod touch_end;
mod traced;
mod tube;
mod valley;
mod zeros;

pub use difference::{SpindlePair, Touch as SpindleTouch};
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
    Reading, Rim, SharedRegion, Strip, Touch, Traced, WallSpans, Withheld,
};
pub use zeros::{
    Interrupted, RimSide, Stall, StallWhy, ZeroChain, ZeroRim, ZeroTrace, trace_zeros,
    trace_zeros_on_rim,
};

use std::cmp::Ordering;
use std::marker::PhantomData;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Decision, DecisionSite, Owed, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::round_up;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_surface::{Surface, SurfaceError};

use crate::analytic::{self, Contact};
use crate::error::{Refusal, SingularKind, SsiError};
pub use cover::{ball_cover, image_slack};
use loops::Judged;
use march::Rule;
pub(crate) use march::solve4;
use pieces::{CellStore, Keep, SideId, turned};
use tacnode::Tacnode;
use touch_end::{AtRim, TouchEnd, touch_end};
pub use touch_end::{
    ball_box, height_hessian, height_hessian_over, height_rounding, neck_is_corner, tangency,
};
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
    march_cert(
        asked_under(proofs, [a, b], [ae, be], res, within),
        budget,
        ask,
    )
}

/// Whether [`intersect`] answers the pair `a`, `b` in closed form wherever its general
/// method does not: a ring torus and a cylinder on parallel axes off the torus's axis, or on
/// square axes of the tube's radius (the `tube` module, research 80 `BL15s`, PF1723), two ring
/// tori of one size on parallel axes with level centres (the `ring_pair` module, PF2205), two that
/// share a tube circle (the `ring_joint` module, PF12532), or two of one size that mirror each
/// other and nearly touch, over extents whose whole crossing lies in the mirror plane (the
/// `mirror_rings` module, PF8508). The form holds the whole curves, so such a pair is
/// answered with a crease's coincident strip included; asked at the tolerances [`intersect`]
/// reads (`res`, `within`). Decided from the surfaces, and from the extents only for the mirrored
/// pair and where a pair is the form's to its numbers' rounding at one crossing of its axes and
/// not at the other (PF7390): any smaller extents are then answered so too.
#[must_use]
pub fn in_closed_form(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    res: Resolution,
    within: Length,
) -> bool {
    let bar = within.mm().min(res.approx().mm());
    let stored = tube::stored(a, b);
    tube::tangent(a, ae, b, be, (res.approx().mm(), stored), bar).is_some()
        || ring_pair::tangent(a, b, stored, bar)
        || mirror_rings::takes(a, ae, b, be, res.zone().mm(), bar)
        || ring_joint::tangent(a, b, stored, bar)
}

/// Whether `a` and `b` are two ring tori that share a tube circle (the `ring_joint` module,
/// PF12532): alike in both orders, and read from the surfaces alone. It says nothing of which method
/// answered the pair: [`intersect`] may have traced it by another closed form (two rings that also
/// mirror each other) or by its general method, and the bounds of the branches are their
/// certificates' to tell.
///
/// Where such rings cross they part from the circle at an angle that grows from nothing, 1e-7 of a
/// radian at a fiftieth of the tube's radius. A curve within the tolerance of both may stand past it
/// from their crossing there, so a re-trace judged by the distance to both walls
/// ([`refit_keeping`]) can lose what a branch had, whoever traced it.
#[must_use]
pub fn share_a_circle([a, b]: [&Surface; 2], res: Resolution) -> bool {
    ring_joint::tangent(a, b, tube::stored(a, b), res.approx().mm())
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
///   the surfaces ([`CurveBound::ToSurfaces`]), not from their intersection.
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
        /// Whether the caller has decided that the curves part here: that this is a crossing of its own
        /// beside a neck, and no part of a node in it (row `PF9974`). Two such crossings beside a touch
        /// are not asked again how the curves bend there.
        parted: bool,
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
    /// The surfaces are known to touch at a point, whether or not the caller's edges end there: the
    /// offsets of two walls that run on into each other at a vertex (row PF9740). Nothing is asked
    /// of it unless the pair is left undecided: where it is then proved, with all four of its
    /// arms in the extents, and is by the undecided square, the one march is told of it as
    /// of a [`Self::Node`]
    /// ([`told_beside`]). A pair answered without it is answered as if it were not stated.
    Touch {
        /// The point.
        at: Point3,
    },
    /// No point, but what the caller's operation does with a lens no deeper than the tolerance that
    /// a rim cuts open (row PF11532): it leaves the lens out, so the lens is one touch on that rim, as
    /// a closed one is one touch (the `lens` module). Not said, the lens is the surfaces' crossing.
    Gone,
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

/// How far off the other surface a surface's side may stand, along its whole length, and be the
/// curve the two cross in (a stretch of `rims`, row PF7452).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SideReach {
    /// Half the coincidence: past it the section beside the side is traced.
    Half,
    /// The whole coincidence: the side is on both surfaces to there, and stands for the section
    /// beside it. What lies between the two is then left thinner than the coincidence, for a
    /// caller whose result has no such part on its own.
    Whole,
}

/// [`intersect_crossing`] under the caller's `proofs`: the decision site
/// [`DecisionSite::MarchCert`] in the Boolean (row PF3302, research 105 §8.1). Under [`Proofs::Sample`] the
/// march takes each span by the pin's span test instead of its proof (the march's `Rule`; the
/// pin's marcher proves no span, `SurfaceIntersector::trace_curve`), and the answer comes back
/// marked: a caller records `Basis::Decided` owing [`Owed::MarchCert`] on what it builds from
/// it, the face pair included where nothing is left of it. Under [`Proofs::Prove`] and
/// [`Proofs::Defer`] (a decision runs as under Prove there) it is [`intersect_crossing`]'s
/// answer, unmarked, bit for bit. `sides` is how near the other surface a side has to be to
/// stand for the section beside it, for the sampled march alone: the proved one asks
/// [`SideReach::Half`], as [`intersect_crossing`] does.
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
    sides: SideReach,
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
            rule.with_sides(sides),
            budget,
            stop,
        )
        .map_err(Refusal::from)
    };
    march_cert(
        asked_under(proofs, [a, b], [ae, be], res, within),
        budget,
        ask,
    )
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
    sides: SideReach,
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
            rule.with_sides(sides),
            budget,
            stop,
        )
        .map_err(Refusal::from)
    };
    march_cert(
        asked_under(proofs, [a, b], [ae, be], res, within),
        &mut (budget, &mut kept.store),
        ask,
    )
}

/// The proofs the march is asked under: the caller's, and [`Proofs::Prove`] for two tori the
/// mirrored form answers (the `mirror_rings` module, PF8508). Nothing is marched there and each
/// span is proved, so there is no sampled arm to take and no debt to record.
fn asked_under(
    proofs: Proofs,
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    res: Resolution,
    within: Length,
) -> Proofs {
    let bar = within.mm().min(res.approx().mm());
    if mirror_rings::takes(a, ae, b, be, res.zone().mm(), bar) {
        Proofs::Prove
    } else {
        proofs
    }
}

/// Where two parts of spindle tori meet (rows PF7135, PF7136): `a` and `b` are the nets the two
/// faces are read through and `pair` the tori they are recorded on, in the same order. It is the
/// one general method for such a pair, at any angle and for any radii and centres: the zero set,
/// over one part, of the difference of the two tori's forms, which stays as well known as the
/// numbers it is made of however near the two are. The side traced depends on the two
/// definitions alone, so either order of the operands gives the same bits mirrored.
///
/// `None` where the two are one torus: there is no crossing to trace, and the caller reads the
/// two as one surface. A refusal is final; no other method is tried after it.
///
/// # Errors
///
/// As [`intersect_crossing_under`], for this method's own causes.
#[allow(clippy::too_many_arguments)]
pub fn intersect_spindles(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    pair: &SpindlePair,
    acc: [Accuracy; 2],
    crossings: &[RimCrossing],
    res: Resolution,
    within: Length,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Decision<Option<Traced>>, Refusal> {
    let ask = |rule: Rule, budget: &mut Budget| {
        spindles_by(
            [a, b],
            [ae, be],
            pair,
            acc,
            crossings,
            (res, within),
            rule,
            budget,
            stop,
        )
        .map_err(Refusal::from)
    };
    march_cert(proofs, budget, ask)
}

/// [`intersect_spindles`] with the march's `rule` for the branches it proves.
#[allow(clippy::too_many_arguments)]
fn spindles_by(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    pair: &SpindlePair,
    acc: [Accuracy; 2],
    crossings: &[RimCrossing],
    (res, within): (Resolution, Length),
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    if let Some(operand) = [a, b]
        .iter()
        .position(|s| matches!(s, Surface::Procedural(_)))
    {
        return Err(SsiError::Procedural { operand });
    }
    if !pair.in_order() {
        let turned: Vec<RimCrossing> = crossings
            .iter()
            .map(|c| match *c {
                RimCrossing::Through { side, uv, parted } => RimCrossing::Through {
                    side: 1 - side,
                    uv,
                    parted,
                },
                // The form finds its own nodes.
                c @ (RimCrossing::Node { .. } | RimCrossing::Touch { .. } | RimCrossing::Gone) => c,
            })
            .collect();
        let [acc_a, acc_b] = acc;
        let traced = spindles_by(
            [b, a],
            [be, ae],
            &pair.turned(),
            [acc_b, acc_a],
            &turned,
            (res, within),
            rule,
            budget,
            stop,
        )?;
        return match traced {
            None => Ok(None),
            Some(t) => t.turned().map(Some).ok_or_else(|| SsiError::Uncertified {
                at: a.point(ae.mid()),
            }),
        };
    }
    let (ae, be) = (
        &pieces::kept_onto_knots(None, a, ae, acc[0]),
        &pieces::kept_onto_knots(None, b, be, acc[1]),
    );
    let bar = within.mm().min(res.approx().mm());
    let tol = coincident(res, acc[0], acc[1]).mm();
    let mut here = |a: &Surface, b: &Surface, pair: &SpindlePair| {
        let survey = Survey::new(a, ae, b, be, acc, res, budget, stop)?;
        let found = survey.candidates();
        let t = field::trace_spindles(
            found,
            [a, b],
            [ae, be],
            pair,
            (found.floor(), within.mm()),
            crossings,
            rule,
            budget,
            stop,
        )?;
        Ok(t.map(|t| {
            if rule.compacts() {
                compact::compacted(t, [a, b], bar, None, budget, stop)
            } else {
                t
            }
        }))
    };
    let local = local::Local::of(a, ae, b, be, tol, &[])
        .and_then(|l| Some((l, l.surface(a)?, l.surface(b)?)));
    let mut found = match local {
        Some((l, (la, ra), (lb, rb))) => here(&la, &lb, &pair.framed(l.shift(), [ra, rb]))
            .map_err(|e| l.error(e))?
            .map(|t| l.traced(t))
            .transpose(),
        None => here(a, b, pair),
    }?;
    if let Some(t) = &mut found {
        over_cuts(t, [a, b], [ae, be]);
    }
    Ok(found)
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

/// `s`, kept as `id`, moved into the frame `l`: kept with the store for the pair's other asks and
/// later pairs in the same frame (row PF3625).
fn moved_into(
    store: Option<&mut CellStore>,
    id: SideId,
    l: &local::Local,
    s: &Surface,
) -> Option<local::Asked> {
    match store {
        Some(st) => st.moved.entry(id).or_insert_with(|| l.asked(s)).clone(),
        None => l.asked(s),
    }
}

/// [`moved_in`]'s answer, owing [`Owed::BesideTangent`] where it is tangent curves alone for a wall
/// along a plane that may meet the plane beside them (PF7402): a tangent curve claims to be near both
/// surfaces, not that no crossing is beyond the coincidence from it ([`CurveBound::ToSurfaces`]), and
/// the wall's own heights tell where one may be ([`analytic::beside_tangents`]). What the tracing owes
/// too stays beside it ([`Traced::may_meet_beside`]).
///
/// [`CurveBound::ToSurfaces`]: traced::CurveBound::ToSurfaces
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
    // two level tubes that touch by less than they are off being level, the touch within both extents
    // (issue #636): the survey would halve the gap there down to its limit, a minute, and tell no more
    let size = coincident(res, acc[0], acc[1]);
    if let Some(at) = analytic::unresolved_touch([a, b], [ae, be], size) {
        stop.check()?;
        return Err(SsiError::Unresolved { at, size });
    }
    let (mut t, owed) = moved_in(
        a,
        ae,
        b,
        be,
        acc,
        gaps,
        crossings,
        res,
        within,
        sampled,
        refuses_loose,
        store,
        rule,
        budget,
        stop,
    )?;
    over_cuts(&mut t, [a, b], [ae, be]);
    let tangent = |b: &Branch| b.contact() == Contact::Tangent;
    if !t.branches.is_empty()
        && t.coincident.is_empty()
        && t.branches.iter().all(tangent)
        && analytic::beside_tangents([a, b], [ae, be], size, &t.branches).is_some()
    {
        t.may_meet_beside();
    }
    Ok((t, owed))
}

/// Leaves each crossing of `t` that meets a cut of a closed net whose two rows are apart the claim
/// of its distance from both surfaces ([`Withheld::Cut`], row PF9189): the curve runs on through the
/// step, where the surfaces may have no point on the plane across it. Told once of the finished
/// answer, whichever method traced the branch.
fn over_cuts(t: &mut Traced, s: [&Surface; 2], e: [&Extent2d; 2]) {
    for b in &mut t.branches {
        let CurveBound::ToIntersection(d) = b.certificate.curve else {
            continue;
        };
        let mut sides = s.into_iter().zip(e).zip(&b.pcurves);
        if sides.any(|((s, e), p)| march::over_torn(s, e, p)) {
            let c = &mut b.certificate;
            c.curve = CurveBound::ToSurfaces(d);
            c.away = None;
            c.definitions = None;
            c.walls = Some(WallSpans::from(Vec::new()));
            c.at_cut = true;
        }
    }
}

/// [`intersect`], or [`intersect_sampled`] when `sampled`, in the pair's own frame.
fn moved_in(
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
    let into = |store: &mut Option<&mut CellStore>, l: &local::Local| {
        let [a, b] = [a, b].map(|s| moved_into(store.as_deref_mut(), id(s, l.bits()), l, s));
        Some([a?, b?])
    };
    let exact = |[la, lb]: &[local::Asked; 2]| la.off == 0.0 && lb.off == 0.0;
    let tol = coincident(res, acc[0], acc[1]).mm();
    let boxes = pieces::kept_box(store.as_deref_mut(), a, ae)
        .and_then(|x| Some([x, pieces::kept_box(store.as_deref_mut(), b, be)?]));
    let frame_by = |rooms: &[local::Room]| local::Local::in_boxes([a, b], boxes?, tol, rooms);
    let first = frame_by(&[]).and_then(|l| Some((l, into(&mut store, &l)?)));
    // Both surfaces move into the frame exactly, so what is proved in it is proved of the
    // surfaces given (row PF7345): into the first where they do, else into the finest they do.
    // But where a side kept a point stands off its stored place, both surfaces' displacements are
    // in what is asked and answered (row PF7605): in the accuracies, in the gaps the definitions
    // are proved with, and in every bound of the answer (`restated`). An accuracy that cannot hold
    // its own declines that move.
    let kept = first.as_ref().and_then(|(l, at)| {
        let [la, lb] = at;
        let off = if exact(at) {
            [0.0; 2]
        } else if la.pole || lb.pole {
            [la.off, lb.off]
        } else {
            return None;
        };
        let wide = restated::accuracies(acc, off)?;
        Some((*l, at.clone().map(|x| x.surface), off, wide))
    });
    let local = match (kept, first) {
        (Some(kept), _) => Some(kept),
        (None, None) => None,
        // perf: each stored number of a surface is read once for its room, and moved once more, for
        // a pair the first frame rounds; per ask with no store.
        (None, Some(_)) => {
            let mut room = |s: &Surface| match store.as_deref_mut() {
                Some(st) => *(st.rooms)
                    .entry(std::ptr::from_ref(s).addr())
                    .or_insert_with(|| local::Room::of(s)),
                None => local::Room::of(s),
            };
            let rooms = room(a).zip(room(b));
            let l = rooms.and_then(|(ra, rb)| frame_by(&[ra, rb]));
            l.and_then(|l| {
                let at = into(&mut store, &l)?;
                exact(&at).then(|| (l, at.map(|x| x.surface), [0.0; 2], acc))
            })
        }
    };
    let frame = local.as_ref().map_or([0; 3], |(l, ..)| l.bits());
    let (acc, gaps) = match &local {
        Some((_, _, off, wide)) => {
            let [oa, ob] = *off;
            let with = |[ga, gb]: [f64; 2]| {
                if *off == [0.0; 2] {
                    [ga, gb]
                } else {
                    [round_up(ga + oa), round_up(gb + ob)]
                }
            };
            (*wide, gaps.map(with))
        }
        None => (acc, gaps),
    };
    // A stated point goes into the frame with the surfaces it is on; a crossing given by its uv is
    // the same there.
    let crossings: Vec<RimCrossing> = (crossings.iter())
        .map(|&c| match (c, &local) {
            (RimCrossing::Node { at }, Some((l, ..))) => RimCrossing::Node { at: l.point_in(at) },
            (RimCrossing::Touch { at }, Some((l, ..))) => RimCrossing::Touch { at: l.point_in(at) },
            _ => c,
        })
        .collect();
    let mut keep: Keep<'_> = store.map(|st| (st, [id(a, frame), id(b, frame)]));
    let stored = tube::stored(a, b);
    // The stated node whose arms the march could not match with the curves that end there.
    let mut unmatched: Option<Point3> = None;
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
            match rim_curves::rim_stretch([a, b], [ae, be], acc, gaps, res, rule, budget, stop)? {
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
            a, ae, b, be, stored, acc, gaps, &crossings, res, within, keep, rule, budget, stop,
        ) {
            Ok(t) => Ok((t, None)),
            // A crossing found and not placed is not asked of the readings below, which may
            // answer without it, or as a touch (row PF7015).
            Err(e @ (SsiError::Budget(_) | SsiError::Stopped | SsiError::Refuted { .. })) => Err(e),
            Err(e) if sampled => {
                if let SsiError::NodeArms { at } = e {
                    unmatched = Some(at);
                }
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
                        | SsiError::NodeArms { .. }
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
                let tol = coincident(res, acc[0], acc[1]).mm();
                let joined = |start: &rim_curves::Start,
                              branches: &[Branch],
                              budget: &mut Budget| {
                    rim_curves::joined([a, b], [ae, be], (res, tol), start, branches, budget, stop)
                };
                let fitted = match fitted {
                    Some(t) if !t.coincident.is_empty() => {
                        return Ok((t, Some(Owed::FittedForm)));
                    }
                    // An answer with a curve is held to the sides' starts: a form fitted to a
                    // patch may give one of two curves (row PF7637).
                    Some(t) if !t.branches.is_empty() => {
                        let left =
                            rim_curves::starts([a, b], [ae, be], acc, res, kept, budget, stop)?;
                        return rim_curves::held(t, &left, tol, joined, budget, stop)?
                            .map(|t| (t, Some(Owed::FittedForm)))
                            .ok_or(e);
                    }
                    pointed => pointed,
                };
                let touches = fitted.as_ref().is_some_and(|t| !t.touches.is_empty());
                let left = match rim_curves::trace(
                    [a, b],
                    [ae, be],
                    acc,
                    gaps,
                    res,
                    kept,
                    budget,
                    stop,
                )? {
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
                // An answer below that has lost a start the sides found is none, and the pair
                // keeps its refusal (rows PF7324, PF7637: a crossing a quarter of the resolution
                // off a flat patch's side, whose march from the start stalled, was answered as no
                // intersection).
                let held = |t: Traced, budget: &mut Budget| {
                    rim_curves::held(t, &left, tol, joined, budget, stop)
                };
                if let Some(t) = fitted {
                    return held(t, budget)?
                        .map(|t| (t, Some(Owed::FittedForm)))
                        .ok_or(e);
                }
                if tangent
                    && let Some((t, owed)) =
                        tangent::trace([a, b], [ae, be], acc, res, rule.proofs(), budget, stop)?
                    && let Some(t) = held(t, budget)?
                {
                    return Ok((t, Some(owed)));
                }
                // Last, where pairs of pieces were left undecided: the pin's interior start
                // points (`find_interior_curves_from_node_pairs`), each such pair searched from
                // its middles and the march seeded where the search lands (rows PF3638, PF4230).
                let met = met_at([a, b], &crossings);
                if matches!(e, SsiError::Unresolved { .. } | SsiError::NodeArms { .. })
                    && let Some((t, owed)) =
                        searched([a, b], [ae, be], acc, res, within, rule, &met, budget, stop)?
                    && let Some(t) = held(t, budget)?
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
    if let Some((l, [la, lb], off, _)) = local {
        let s = [&*la, &*lb];
        let (t, owed) = here(&la, &lb).map_err(|e| l.error(e))?;
        // held to its arms where it was read, before its bounds are restated
        if let Some(at) = unmatched {
            by_arms(&t, at, &crossings, s, [ae, be], res, budget, stop).map_err(|e| l.error(e))?;
        }
        let t = compacted(t, s, budget);
        let t = restated::restated(t, s, off, budget, stop)?;
        Ok((l.traced(t)?, owed))
    } else {
        let (t, owed) = here(a, b)?;
        if let Some(at) = unmatched {
            by_arms(&t, at, &crossings, [a, b], [ae, be], res, budget, stop)?;
        }
        Ok((compacted(t, [a, b], budget), owed))
    }
}

/// The march's touch ends for a pair left undecided at the square of middle `at` and size `size`, where
/// the caller tells of touches of the pair ([`RimCrossing::Touch`]): those of them proved at the
/// resolution `res` with all four arms in the extents and a disc wider than that resolution
/// ([`touch_end::stated_touch`]), all of them, since
/// the march meets them all. `None` where none of them is near the square: the pair is then read
/// as if none were stated. Decided before any walk, which is the only one.
///
/// This selects candidate ends and proves nothing of the square: that it lies by one of them, or is
/// solved to the same crossing, does not account for it. What does is the survey's own test of a
/// square against an end ([`TouchEnd::takes`]), by both charts and both boxes in space, with the arms
/// the march is then held to; a square no end takes is halved or refused as any other.
// perf: one proof per point told, and a touch looked for where the square is off their discs, only
// for a pair left undecided.
fn told_beside(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    crossings: &[RimCrossing],
    (at, size): (Point3, Length),
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<TouchEnd>>, SsiError> {
    // a crossing met twice is one end
    let at_one = |t: &TouchEnd, p: Point3| (t.point - p).length() <= t.held.max(t.err);
    // One with fewer arms in the extents is not told: the curves pass it on one side or end there,
    // and the pair is read as if it were not stated.
    // Nor is one whose proved disc is no wider than the resolution: a point of a walk is known to
    // that alone and no step is shorter, so none can be put inside the rim or on an arm across it
    // (4.4e-6 about the corners of a round 0.8 wide on a notch's mouth, at a resolution of 1e-5).
    // perf: one pass over the crossings stated, for a pair left undecided.
    budget.charge(crossings.len() as u64)?;
    stop.check()?;
    let places: Vec<Point3> = (crossings.iter())
        .filter_map(|c| match *c {
            RimCrossing::Node { at } | RimCrossing::Touch { at } => Some(at),
            _ => None,
        })
        .collect();
    let whole = |at: Point3, budget: &mut Budget| -> Result<Option<TouchEnd>, SsiError> {
        let Some(t) = touch_end::stated_touch(s, e, at, res, &places, budget, stop)? else {
            return Ok(None);
        };
        let through = t.held > res && march::crossed_through(s, e, &t, res, budget, stop)?;
        Ok(through.then_some(t))
    };
    let mut told: Vec<TouchEnd> = Vec::new();
    for c in crossings {
        if let &RimCrossing::Touch { at } = c {
            budget.charge(1)?;
            stop.check()?;
            if !told.iter().any(|t| at_one(t, at)) {
                told.extend(whole(at, budget)?);
            }
        }
    }
    let beside = |t: &TouchEnd| (t.point - at).length() <= size.mm() + t.by.max(t.held);
    if told.is_empty() {
        return Ok(None);
    }
    if told.iter().any(beside) {
        return Ok(Some(told));
    }
    // The square may stand off the disc of the very crossing it belongs to.
    let own = touch_end(s, e, at, size.mm(), res, budget, stop)?;
    let theirs = own.is_some_and(|(own, _)| told.iter().any(|t| at_one(t, own.point)));
    Ok(theirs.then_some(told))
}

/// Whether `t`, read after the pair was refused with the arms of the stated node at `at` still owed, may
/// be answered, that node and every other stated one with a disc being held to it:
/// only where its curves cross the rim of the node's proved disc once by each arm that leads into
/// the extents ([`march::by_each_arm`]), and have as many ends inside the disc as the surfaces' own are
/// proved to have there ([`all_ends`]). One that misses an arm, has two curves by one, or leaves out a
/// piece between two sides, does not account for the crossings refused; nor is one taken where
/// that count is not proved.
// perf: the node's proof and its arms again, only after such a refusal.
///
/// # Errors
///
/// The refusal, [`SsiError::NodeArms`], where it does not; [`SsiError::Budget`] and
/// [`SsiError::Stopped`].
fn by_arms(
    t: &Traced,
    at: Point3,
    crossings: &[RimCrossing],
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SsiError> {
    let zone = res.zone().mm();
    let mut met = false;
    for c in crossings {
        let (RimCrossing::Node { at: stated } | RimCrossing::Touch { at: stated }) = *c else {
            continue;
        };
        let Some(end) = touch_end::stated_node(s, e, stated, zone, budget, stop)? else {
            continue;
        };
        let named = (end.point - at).length() <= zone;
        if end.held == 0.0 && !named {
            continue;
        }
        let rims: Option<Vec<Vec<AtRim>>> = (t.branches.iter())
            .map(|b| b.crosses_rim(s, &end, false))
            .collect();
        let whole = match rims.filter(|rims| all_ends(t, s, &end, rims, zone)) {
            Some(rims) => march::by_each_arm(s, e, &end, &rims.concat(), zone, budget, stop)?,
            None => false,
        };
        if !whole {
            return Err(SsiError::NodeArms { at: end.point });
        }
        met |= named;
    }
    if met {
        return Ok(());
    }
    Err(SsiError::NodeArms { at })
}

/// Whether the curves of `t`, whose crossings of the rim of the stated end `end`'s disc are `rims`,
/// have all the ends inside the disc that the surfaces' own have, and no others
/// ([`TouchEnd::crossed`]). Each is on a side, no two of them at one place (each is known to the
/// resolution `zone`, so two at one place are within twice that). A curve from outside the disc may end
/// at the node only where the surfaces' curves have no end on a side there: at the node nothing says
/// which of those ends it stands for, nor that it stands for one at all, and a piece between two sides
/// would go missing behind two such. The march, which cuts its curves at the sides before it carries
/// them on ([`march`]), counts them there. An end on another sheet that comes back there is none of
/// these. No reading that comes here is told of the node.
fn all_ends(t: &Traced, s: [&Surface; 2], end: &TouchEnd, rims: &[Vec<AtRim>], zone: f64) -> bool {
    if end.chart.is_none() {
        return false;
    }
    let near = march::NEAR * zone;
    let mut on_sides = Vec::new();
    for (b, rim) in t.branches.iter().zip(rims) {
        let Ends::Open { start, end: last } = b.ends else {
            continue;
        };
        let ps = b.curve.points();
        let (Some(&[x, y, z]), Some(&[p, q, r])) = (ps.first(), ps.last()) else {
            return false;
        };
        let (lo, hi) = b.curve.knot_vector().ends();
        for (to, p, at) in [
            (start, Point3::new(x, y, z), lo),
            (last, Point3::new(p, q, r), hi),
        ] {
            let far = (p - end.point).length();
            if far > end.held || !end.is_over(s, b.uv_at(at, false)) {
                continue;
            }
            match to {
                End::Node(_) if end.crossed == 0 && far <= near && !rim.is_empty() => {}
                End::Rim(_)
                    if on_sides
                        .iter()
                        .all(|o: &Point3| (*o - p).length() > 2.0 * zone) =>
                {
                    on_sides.push(p);
                }
                End::Node(_) | End::Rim(_) => return false,
            }
        }
    }
    on_sides.len() == end.crossed
}

/// [`intersect`] in the frame the surfaces are given in; `stored` is the rounding of the
/// numbers they were first given in ([`tube::stored`]).
fn intersect_here(
    a: &Surface,
    ae: &Extent2d,
    b: &Surface,
    be: &Extent2d,
    stored: f64,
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
    // nodes (80 BL15s as built). Where the curves come near no tangency the general method
    // answers first, with far fewer vertices, and the closed form only where it refuses
    // (80 BL15s-perf as built).
    let bar = within.mm().min(res.approx().mm());
    // Two ring tori of one size on parallel axes, centres level (PF2205): the closed form,
    // its four tangent nodes refuse the general method.
    if ring_pair::tangent(a, b, stored, bar)
        && let Some(t) = ring_pair::closed(a, ae, b, be, stored, bar, budget, stop)?
    {
        return Ok(t);
    }
    // Two ring tori that mirror each other (PF8508): cut in the mirror plane, however nearly they
    // touch along it, where the extents are proved to hold no other crossing.
    if let Some(t) = mirror_rings::closed(a, ae, b, be, res.zone().mm(), bar, budget, stop)? {
        return Ok(t);
    }
    // Two ring tori that share a tube circle (PF12532): they touch along it and cross from two
    // of its points, where the general method can prove nothing. The closed form, asked after the
    // mirrored pair's, which proves its crossing up to the touch.
    if let Some(t) = ring_joint::closed(a, ae, b, be, stored, bar, budget, stop)? {
        return Ok(t);
    }
    let near = (res.approx().mm(), stored);
    let closed = |budget: &mut Budget| tube::closed(a, ae, b, be, near, bar, budget, stop);
    match tube::tangent(a, ae, b, be, near, bar) {
        Some(true) => match closed(budget)? {
            Some(t) => Ok(t),
            None => traced_here(
                a, ae, b, be, acc, gaps, crossings, res, within, keep, rule, budget, stop,
            ),
        },
        Some(false) => {
            // The general method can spend all it is given on such a pair and still miss, so it has
            // a most of its own. That is one number, not a share of what is left: a grant that pays
            // for the answer gives the same one at the same work (row PF6291).
            let most = budget.remaining().min(closed_walk::GENERAL_FIRST);
            let caller = most < closed_walk::GENERAL_FIRST;
            let mut own = budget.part(most);
            let found = traced_here(
                a, ae, b, be, acc, gaps, crossings, res, within, keep, rule, &mut own, stop,
            );
            budget.record(own.used().min(most));
            let ended = if caller {
                SsiError::Budget(Exhausted {
                    limit: budget.limit(),
                })
            } else {
                tube::ceiling(a, b)
            };
            or_closed(found, (caller, ended), || closed(budget))
        }
        None => traced_here(
            a, ae, b, be, acc, gaps, crossings, res, within, keep, rule, budget, stop,
        ),
    }
}

/// What the general method `found`, or the closed form's answer where it refused. A stop goes
/// straight back, and so does the budget where it was the `caller`'s that ended it. Where it was the
/// method's own most and the closed form declines the pair, the caller may have any amount left:
/// that is no exhausted budget but the methods' own limit. `ended` is the refusal of either.
fn or_closed(
    found: Result<Traced, SsiError>,
    (caller, ended): (bool, SsiError),
    closed: impl FnOnce() -> Result<Option<Traced>, SsiError>,
) -> Result<Traced, SsiError> {
    match found {
        Ok(t) => Ok(t),
        Err(SsiError::Stopped) => Err(SsiError::Stopped),
        Err(SsiError::Budget(_)) if caller => Err(ended),
        Err(e) => closed()?.ok_or(if matches!(e, SsiError::Budget(_)) {
            ended
        } else {
            e
        }),
    }
}

/// [`traced_over`] the extents without the strips that are a knot line to the pair
/// ([`field::off_rounding`]), where the answer has a representative for all they may hold
/// ([`field::represented`]), else over the extents as they are (row PF8496).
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
    let tol = coincident(res, acc[0], acc[1]).mm();
    let [ca, cb] = if in_turn(a, ae, b, be, rule) {
        let mut kept = turned(keep.as_mut().map(|(st, ids)| (&mut **st, *ids)));
        let [cb, ca] = field::off_rounding([b, a], [be, ae], tol, &mut kept);
        [ca, cb]
    } else {
        field::off_rounding([a, b], [ae, be], tol, &mut keep)
    };
    if ca != *ae || cb != *be {
        let kept = keep.as_mut().map(|(st, ids)| (&mut **st, *ids));
        let t = traced_over(
            a, &ca, b, &cb, acc, gaps, crossings, res, within, kept, rule, budget, stop,
        )?;
        if field::represented([a, b], [ae, be], [&ca, &cb], &t, tol) {
            return Ok(t);
        }
    }
    traced_over(
        a, ae, b, be, acc, gaps, crossings, res, within, keep, rule, budget, stop,
    )
}

/// Whether [`traced_over`] takes the operands in the other order than given.
fn in_turn(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d, rule: Rule) -> bool {
    let nurbs = matches!((a, b), (Surface::Nurbs(_), Surface::Nurbs(_)));
    (rule.by_leaves() || nurbs || field::field_side([a, b], [ae, be], 0.0).is_none())
        && before(b, be, a, ae)
}

/// [`intersect_here`] by the general method: the field path, shared rims, or the survey's
/// plans traced, which also run where the field path cannot resolve a square.
fn traced_over(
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
    let swap = in_turn(a, ae, b, be, rule);
    let [acc_a, acc_b] = acc;
    let (a, ae, b, be, acc) = if swap {
        (b, be, a, ae, [acc_b, acc_a])
    } else {
        (a, ae, b, be, acc)
    };
    let tol = coincident(res, acc[0], acc[1]).mm();
    let gaps = gaps.map(|[ga, gb]| if swap { [gb, ga] } else { [ga, gb] });
    let crossings: Vec<RimCrossing> = crossings
        .iter()
        .map(|c| match *c {
            RimCrossing::Through { side, uv, parted } if swap => RimCrossing::Through {
                side: 1 - side,
                uv,
                parted,
            },
            c => c,
        })
        .collect();
    if swap {
        keep = turned(keep);
    }
    // Two NURBS patches on opposite sides of the plane of a rim each has in it meet only along
    // those rims, when the proof of the pin's boundary plane test closes (row PF693): the
    // route is taken from the nets, before the survey, as the pin asks it first.
    let planes = keep.as_mut().map(|(st, ids)| (&mut **st, *ids));
    if let Some(t) = plane::boundary_plane([a, b], [ae, be], tol, swap, planes, budget, stop)? {
        return Ok(t);
    }
    let side = if rule.by_leaves() {
        None
    } else {
        field::field_side_kept([a, b], [ae, be], tol, &mut keep)
    };
    // Against a sheet so small that it is a plane only within its points' rounding, the net side
    // is asked over the part of it that can come near the sheet (row PF7345, [`near`]): the plane's
    // zeros over the rest are none of the sheet's. The part's own sides stand clear of the sheet,
    // so a curve on the sheet ends where it ended.
    // perf: the same answer over fewer squares; other forms are traced over the whole extent.
    let part = match &side {
        Some((f, form)) if form.by_rounding() => {
            let (net, sheet) = if *f == 0 {
                ((b, be), (a, ae))
            } else {
                ((a, ae), (b, be))
            };
            match near::near(net, sheet, tol, budget, stop)? {
                near::Near::Apart => return Ok(Traced::default()),
                near::Near::Part(uv) => Some((1 - f, uv)),
                near::Near::Whole => None,
            }
        }
        _ => None,
    };
    let (ae, be) = match &part {
        Some((0, uv)) => (uv, be),
        Some((_, uv)) => (ae, uv),
        None => (ae, be),
    };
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
    // perf: a point of a surface per proved crossing.
    let met = met_at([a, b], &crossings);
    let found = survey.candidates();
    // The nodes the caller states, each taken only where the two surfaces are proved to touch
    // there, crossing, at the resolution ([`touch_end::stated_node`]). Any other is left out and
    // the pair answered as if it were not stated. Decided before any trace.
    let mut given: Vec<TouchEnd> = Vec::new();
    for c in &crossings {
        let &RimCrossing::Node { at } = c else {
            continue;
        };
        let node = touch_end::stated_node([a, b], [ae, be], at, found.floor(), budget, stop)?;
        given.extend(node);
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
            side,
            (found.floor(), within.mm()),
            &crossings,
            rule,
            keep.as_mut().map(|(st, ids)| (&mut **st, *ids)),
            budget,
            stop,
        ),
    };
    match field {
        // The trace answers in places it can name. Where the next parameter of a net stands
        // farther off than the coincidence, a crossing between two of them is on neither, and
        // finding none proves nothing (row PF7345).
        // perf: one reading of each net for a pair the survey left open and the trace found
        // nothing in.
        Ok(Some(t))
            if t.branches.is_empty()
                && t.nodes.is_empty()
                && t.touches.is_empty()
                && t.coincident.is_empty()
                && !found.pairs().is_empty()
                && [(a, ae), (b, be)].into_iter().any(|(s, e)| match s {
                    Surface::Nurbs(n) => net::grain(n, e).is_none_or(|g| g > tol),
                    _ => false,
                }) =>
        {
            return Err(pieces::whole_pair(a, ae, b, be));
        }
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
            let (mut parting, mut many) = (false, 0);
            let ends: Vec<TouchEnd> = if !given.is_empty() {
                given
            } else if let Some(told) = told_beside(
                [a, b],
                [ae, be],
                &crossings,
                (at, size),
                found.floor(),
                budget,
                stop,
            )? {
                many = told.len();
                told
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
                let found = touch_end([a, b], [ae, be], at, size.mm(), res, budget, stop)?;
                // Two curves that leave a side of an extent along one line (row PF8568): the
                // Sample arm of `Owed::RimParting`. Prove keeps the refusal.
                let parted = match &found {
                    Some((t, touch_end::Contact::Undecided)) if rule.samples() => {
                        touch_end::parting([a, b], [ae, be], t, tol, budget, stop)?
                    }
                    _ => None,
                };
                parting = parted.is_some();
                match found {
                    _ if let Some(t) = parted => vec![t],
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
            let by_leaves = parting
                || rule.samples()
                    && tacnode.is_some_and(|c| ends.iter().any(|t| t.point == c.star()));
            // Operands the field path took swapped into the march's order (`swap`) are marched
            // so and turned back.
            let marched = if before(b, be, a, ae) {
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
                            Near {
                                ends: &back,
                                met: &met,
                            },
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
                    Near {
                        ends: &ends,
                        met: &met,
                    },
                    Some(within),
                    gaps,
                    rule,
                    budget,
                    stop,
                )
            };
            // Told of a proved touch, the march is the pair's only one: where it gives nothing, an
            // answer read in its place is held to the arms of the ends told ([`by_arms`]).
            let e = touch_end::owing(e, ends.iter().take(many).filter(|t| t.held > 0.0));
            // Both curves of a parting end at the one node there, or the pair is refused.
            let marched = match (marched, ends.first()) {
                (Ok(mut t), Some(end)) if parting => {
                    if !touch_end::both_part(&t, end, tol) {
                        return Err(e);
                    }
                    t.owe(Owed::RimParting);
                    Ok(t)
                }
                (m, _) => m,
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
        Near {
            ends: &[],
            met: &met,
        },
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
    let seeds = survey.leaf_seeds(touch, budget, stop)?;
    if seeds.is_empty() {
        return Ok(Traced {
            owed: sampled_seeds(None, rule, false, false, found),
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
        owed: sampled_seeds(m.owed, rule, false, false, found),
        also: Vec::new(),
        beside: false,
        start_unheld: false,
        arm_unread: m.arm_unread,
        found_end: m.found_end,
        strips: Vec::new(),
        by_fits: false,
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
        // which curves end at a stated node is not decided: said as such
        Err(cut @ (SsiError::Stopped | SsiError::Budget(_) | SsiError::NodeArms { .. })) => {
            Err(cut)
        }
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

/// The parts a side of a patch is cut into where [`cross_inside`] looks for a crossing.
const CROSS_GRID: u16 = 8;

/// Whether one patch is seen on sampled points to pass through the other away from the other's
/// sides: along a row or a column of a grid over the one, two places stand more than `tol` off
/// the other surface on opposite sides of it with nothing between them but places within `tol` of
/// it, each over the inside of its extent, and so does the place between them where the side
/// changes, found by halving. A sample only, either way: `false` says that no two places show a
/// crossing (one narrower than the grid shows none), and a side read at two feet far apart may
/// change with no crossing between them, so `true` is a reason to keep a refusal and proves no curve.
///
/// perf: a foot per grid point (162 in all) and up to 40 halvings for each two places that part,
/// until one shows a crossing; only under Sample, where the search of undecided pairs answers nothing.
fn cross_inside(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    for (from, to) in [(0, 1), (1, 0)] {
        let (Some((&p, &pe)), Some((&q, &qe))) =
            (s.get(from).zip(e.get(from)), s.get(to).zip(e.get(to)))
        else {
            continue;
        };
        // How far `p`'s point at `uv` stands off `q` along `q`'s normal at its foot; `None` over
        // a side of `q`'s extent, or where there is no foot or normal.
        let mut off = |uv: Point2| -> Result<Option<f64>, SsiError> {
            budget.charge(1)?;
            stop.check()?;
            let at = p.point(uv);
            let foot = match q.invert(at, None, Some(qe), budget, stop) {
                Ok(inv) => inv.into_foot().at,
                Err(SurfaceError::Exhausted(x)) => return Err(x.into()),
                Err(SurfaceError::Stopped) => return Err(SsiError::Stopped),
                Err(_) => return Ok(None),
            };
            let inside = qe.x_min() < foot.x
                && foot.x < qe.x_max()
                && qe.y_min() < foot.y
                && foot.y < qe.y_max();
            Ok(q.normal(foot, [Approach::Above; 2])
                .filter(|_| inside)
                .map(|n| (at - q.point(foot)).dot(*n)))
        };
        let node = |i: u16, j: u16| {
            let f = |k: u16| f64::from(k) / f64::from(CROSS_GRID);
            Point2::new(
                pe.x_min() + f(i) * (pe.x_max() - pe.x_min()),
                pe.y_min() + f(j) * (pe.y_max() - pe.y_min()),
            )
        };
        // The last place off the other surface on each column, and on the row: a place within
        // `tol` of it is on neither side and is passed over (a crossing on a grid line).
        let mut columns: [Option<(Point2, f64)>; CROSS_GRID as usize + 1] = Default::default();
        for i in 0..=CROSS_GRID {
            let mut row: Option<(Point2, f64)> = None;
            for (j, column) in (0..=CROSS_GRID).zip(&mut columns) {
                let at = node(i, j);
                let Some(now) = off(at)? else {
                    (*column, row) = (None, None);
                    continue;
                };
                if now.abs() <= tol {
                    continue;
                }
                for (from, was) in [*column, row].into_iter().flatten() {
                    if (was > 0.0) == (now > 0.0) {
                        continue;
                    }
                    let (mut lo, mut hi) = (from, at);
                    for _ in 0..40 {
                        let mid = lo + (hi - lo) * 0.5;
                        match off(mid)? {
                            Some(d) if d.abs() <= tol => return Ok(true),
                            Some(d) if (d > 0.0) == (was > 0.0) => lo = mid,
                            Some(_) => hi = mid,
                            None => break,
                        }
                    }
                }
                (*column, row) = (Some((at, now)), Some((at, now)));
            }
        }
    }
    Ok(false)
}

/// Whether the search of a pair's undecided pieces ([`searched`]) that landed on nothing is an
/// answer: no curve and no touch. Under a sampled `rule` it is, a sampled one
/// (`Owed::InteriorStart`), unless a crossing is `seen` on a grid. Under the certified
/// rule (Prove, Defer) that no start was found excludes no curve, so the pair's own refusal
/// stands, unless the one patch is proved to keep to one side of the other
/// ([`Candidates::one_sided`]).
fn empty_stands(
    rule: Rule,
    seen: impl FnOnce(&mut Budget) -> Result<bool, SsiError>,
    one_sided: impl FnOnce(&mut Budget) -> Result<bool, SsiError>,
    budget: &mut Budget,
) -> Result<bool, SsiError> {
    if rule.samples() {
        Ok(!seen(budget)?)
    } else {
        one_sided(budget)
    }
}

/// What the survey is told of the places where the two surfaces come together.
#[derive(Clone, Copy, Default)]
struct Near<'a> {
    /// Common tangencies proved before it, where branches end.
    ends: &'a [TouchEnd],
    /// The caller's proved crossings of the faces' edges with the other surface
    /// ([`RimCrossing::Through`]): two of them beside a touch say that the curves go by it
    /// ([`TouchEnd::is_between`]).
    met: &'a [(Point3, bool)],
}

/// The points of the crossings `crossings` proves on the surfaces `s`.
fn met_at(s: [&Surface; 2], crossings: &[RimCrossing]) -> Vec<(Point3, bool)> {
    let [a, b] = s;
    (crossings.iter())
        .filter_map(|c| match *c {
            RimCrossing::Through { side, uv, parted } => {
                Some((if side == 0 { a } else { b }.point(uv), parted))
            }
            RimCrossing::Node { .. } | RimCrossing::Touch { .. } | RimCrossing::Gone => None,
        })
        .collect()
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
    touch: Near<'_>,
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
    touch: Near<'_>,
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
///
/// # Errors
///
/// A refusal of a pair some of whose squares were left to a stated end is [`SsiError::NodeArms`] at it
/// ([`touch_end::owing`]).
fn settled(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    survey: &Survey,
    swap: bool,
    search: bool,
    touch: Near<'_>,
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    rule: Rule,
    rims: &[(Curve, Extent1d)],
    known: Option<&mut Known<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, bool), SsiError> {
    let mut ends = touch.ends.to_vec();
    settled_to(
        [a, b],
        [ae, be],
        survey,
        swap,
        search,
        touch,
        &mut ends,
        aim,
        gaps,
        rule,
        rims,
        known,
        budget,
        stop,
    )
    .map_err(|e| touch_end::owing(e, ends.iter().filter(|t| t.owes)))
}

/// [`settled`], `ends` the touch ends as the survey leaves them: `touch` at first, then those it meets
/// itself, and each that squares were left to marked so ([`TouchEnd::owes`]).
#[expect(
    clippy::too_many_lines,
    reason = "one survey settled: its nodes are classified, the march runs, and its misses are judged"
)]
fn settled_to(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    survey: &Survey,
    swap: bool,
    search: bool,
    touch: Near<'_>,
    ends: &mut Vec<TouchEnd>,
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    rule: Rule,
    rims: &[(Curve, Extent1d)],
    mut known: Option<&mut Known<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Traced, bool), SsiError> {
    let Near { ends: touch, met } = touch;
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
        let is_it = |o: &Critical| {
            let (p, q) = ((o.point, o.uv), (n.point, n.uv));
            (o.point - n.point).length() <= tol && touch_end::on_one_sheet([a, b], touch, p, q)
        };
        if !into.iter().any(is_it) {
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
    //
    // The named site `Owed::NodeNotCrossing` again, for a touch the surfaces only come near each
    // other at (row PF7890: a plane 5e-7 off the edge a twisted wall leans out from, whose curves
    // pass the point 0.02 off on either side and were joined there). Prove arm: the contact as
    // proved, an end. Sample arm: a touch a curve goes by ([`TouchEnd::is_passed_by`]) is none, and
    // the curves are walked from the seeds past it, as the pin's trace, which has no crossing nodes,
    // walks them.
    // In both arms a touch between two crossings the caller has proved is none ([`TouchEnd::is_between`],
    // row PF9974).
    let mut missed: Option<Point3> = None;
    let mut is_end = |t: &TouchEnd| {
        let past =
            t.is_between(met, tol) || (rule.samples() && t.is_passed_by([a, b], [ae, be], tol));
        if past {
            missed.get_or_insert(t.point);
        }
        !past
    };
    ends.retain(&mut is_end);
    // Whether a part beside a crossing was passed over with no proof (row PF7255), and the balls
    // about crossings no seed was sought in.
    let mut passed = false;
    let mut unread: Vec<(Point3, f64)> = Vec::new();
    let mut own: Vec<loops::Proved> = Vec::new();
    let (mut plans, aside) = if search && rule.samples() {
        // The Sample arm (row PF4337): every pair is set aside and searched from its middles,
        // as the pin searches its leaf pairs (`find_interior_curves_from_node_pairs`) once its
        // boundary curves are traced; no plan is proved.
        (Vec::new(), found.pairs().to_vec())
    } else if search {
        survey.plans_beside(budget, stop)?
    } else {
        let res = found.floor();
        // The judge answers what stands there; the budget or the stop running out in it ends
        // the survey with that error (the answer never depends on the budget).
        let mut ended: Option<SsiError> = None;
        let stated: Vec<TouchEnd> = (ends.iter().filter(|t| t.sheets.is_some()))
            .copied()
            .collect();
        let planned = {
            let mut node = |pair: &PiecePair, at: Point3, size: f64, budget: &mut Budget| {
                // A refusal at a stated end's place on another sheet is none of that end's, and the
                // tests below, which know the place alone, cannot say whose it is.
                let off = |t: &TouchEnd| {
                    (t.point - at).length() <= t.reach() && t.is_off([a, b], [pair.a.uv, pair.b.uv])
                };
                if stated.iter().any(off) {
                    return Judged::Refused;
                }
                // A refusal beside a proved corner end, where the nets are proved within the
                // resolution of each other (row PF2542).
                if ends
                    .iter()
                    .any(|o| touch_end::covered([a, b], o, at, size, res))
                {
                    return Judged::Node;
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
                            return Judged::Node;
                        }
                        Ok(None) => {}
                        Err(e) => {
                            ended.get_or_insert(e);
                            return Judged::Refused;
                        }
                    }
                }
                // A square over a stated node's disc is the node's once its pair is, which then owes
                // the march's finding each of its arms ([`TouchEnd::takes`]).
                let (uv, space) = ([pair.a.uv, pair.b.uv], [pair.a.bbox, pair.b.bbox]);
                for t in &mut *ends {
                    match t.takes([a, b], uv, space, at, size) {
                        Judged::Refused => {}
                        Judged::Node => {
                            t.owes = true;
                            return Judged::Node;
                        }
                        more => return more,
                    }
                }
                match touch_end([a, b], [ae, be], at, size, res, budget, stop) {
                    Ok(Some((mut t, touch_end::Contact::Crossing))) if is_end(&t) => {
                        // Two crossings at one place on two sheets are not told apart from here on.
                        if stated.iter().any(|o| o.is_beside([a, b], t.uv, t.point)) {
                            return Judged::Refused;
                        }
                        // One met again at a stated end's place is that end, on its sheets.
                        t.sheets = (stated.iter())
                            .find(|o| (o.point - t.point).length() <= o.reach())
                            .and_then(|o| o.sheets);
                        if !ends
                            .iter()
                            .any(|o| (o.point - t.point).length() <= o.err.max(t.err))
                        {
                            ends.push(t);
                        }
                        // A crease corner of both nets has arms of its own.
                        if touch_end::arms([a, b], &t).is_empty() {
                            Judged::About(Box::new(t))
                        } else {
                            Judged::Node
                        }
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
                            Judged::Node
                        }
                        None => Judged::Refused,
                    },
                    Err(e) => {
                        ended.get_or_insert(e);
                        Judged::Refused
                    }
                }
            };
            survey.plans_with(&mut node, &stated, loops::Seeding::of(rule), budget, stop)
        };
        match ended {
            // The judge ran on the survey's own share of the budget: whose limit ended it, the
            // caller's or the survey's, is what the survey says.
            Some(e @ SsiError::Budget(_)) => return Err(planned.err().unwrap_or(e)),
            Some(e) => return Err(e),
            None => {}
        }
        let (plans, beside) = planned?;
        unread = beside.unread;
        own = beside.proved;
        // A part passed over with no proof is owed by an ask under Sample
        // (`Owed::InteriorStart`, `sampled_seeds`); Prove says it is undecided.
        if let Some(p) = beside.passed {
            if !rule.owes_passed() {
                return Err(SsiError::Unresolved {
                    at: p.at,
                    size: p.size,
                });
            }
            passed = true;
        }
        (plans, Vec::new())
    };
    // The pin's order again: its start points on the faces' own sides
    // (`find_boundary_start_points_under`) are traced before any pair is searched from its
    // middles, so a short curve that crosses a side is found though no middle's solve lands on
    // it (row PF6453: two ring rounds whose windows end at their crossing node answered no
    // curve at all). Beside the curves found (`known`) the caller has traced the sides.
    // perf: up to eight local solves a pair on the extents' sides, only where the survey
    // refused and the sampled search answers (PF6453).
    let mut starts: Vec<Seed> = Vec::new();
    // What the rest of the pairs a crossing node holds has: asked of the answer below.
    let about: Vec<Plan> = plans.extract_if(.., |p| p.about).collect();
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
            // One at a stated end's place on another sheet is not that end's: read at its own
            // parameters, it is walked where the surfaces cross there and refused where they touch.
            if ends.iter().any(|t| t.is_beside([a, b], s.uv, at)) {
                let [ua, ub] = s.uv;
                let normals = a
                    .normal(ua, [Approach::Above; 2])
                    .zip(b.normal(ub, [Approach::Above; 2]));
                if normals.is_some_and(|(na, nb)| !na.is_parallel_to(*nb, 5.0_f64.to_radians())) {
                    continue;
                }
                return Err(SsiError::Unresolved {
                    at,
                    size: Length::from_mm(tol),
                });
            }
            if ends
                .iter()
                .any(|t| (t.point - at).length() <= march::NEAR * t.err)
                || crosses_at(a, ae, b, be, at, budget, stop)
            {
                continue;
            }
            if let Some((t, touch_end::Contact::Crossing)) =
                touch_end([a, b], [ae, be], at, tol, found.floor(), budget, stop)?
                && is_end(&t)
            {
                ends.push(t);
            }
        }
    }
    // A loop about a common normal of the surfaces crosses no side, and no middle's solve need land
    // on it: where another curve is found it was left out with nothing said (row PF9780). Its
    // starts are taken here, before the march, as a pair with a plan has them. One on a curve
    // found before the search is that curve's.
    if search && rule.samples() {
        for pair in &aside {
            budget.charge(1)?;
            stop.check()?;
            if interior::passed_rims(pair, rims, tol, budget, stop)? {
                continue;
            }
            for s in survey.loop_starts(pair, budget, stop)? {
                let on_known = match known.as_deref_mut() {
                    Some(known) => known(s.point, s.uv, budget, stop),
                    None => Ok(false),
                };
                match on_known {
                    Ok(false) => starts.push(s),
                    Ok(true) => {}
                    Err(rims::Cut::Undecided) => {
                        return Err(SsiError::Unresolved {
                            at: s.point,
                            size: Length::from_mm(tol),
                        });
                    }
                    Err(rims::Cut::End(e)) => return Err(e),
                }
            }
        }
    }
    let touch = ends.as_slice();
    let mut add = |s: &Seed| {
        if !(seeds.iter()).any(|o| o.is_one_with(s, [a, b], touch, tol)) {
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
            // Those beside a crossing too: a loop there surrounds no node.
            plans.iter().chain(&about).map(|p| p.pair).collect()
        } else {
            Vec::new()
        };
    if let Some((at, kind)) = singular {
        return Err(SsiError::Singular { at, kind });
    }
    if let Some(at) = untraced {
        return Err(SsiError::Untraced { at });
    }
    let undecided = |at: Point3| SsiError::Unresolved {
        at,
        size: Length::from_mm(tol),
    };
    if seeds.is_empty()
        && nodes.is_empty()
        && aside.is_empty()
        && inner_pairs.is_empty()
        && touch.is_empty()
    {
        // The curves beside a touch left out are walked from their seeds: with none they are lost.
        if let Some(at) = missed {
            return Err(undecided(at));
        }
        return Ok((
            Traced {
                touches,
                owed: sampled_seeds(None, rule, search, passed, found),
                ..Traced::default()
            },
            searched,
        ));
    }
    // The search's rim seeds are the pin's start points; the survey's are proved.
    let traced_by = if search { rule.at_starts() } else { rule };
    let nothing = || march::Marched {
        branches: Vec::new(),
        nodes: Vec::new(),
        grazed: Vec::new(),
        owed: None,
        arm_unread: false,
        found_end: false,
        by_each: Vec::new(),
        ways: Vec::new(),
        fruitless: Vec::new(),
        swapped: swap,
    };
    let marched = |seeds: &[Seed],
                   nodes: &[&Critical],
                   from: Option<march::Going<'_>>,
                   keep: bool,
                   budget: &mut Budget| {
        if seeds.is_empty() && nodes.is_empty() && from.is_none() {
            return Ok((nothing(), None));
        }
        let floor = found.floor();
        march::search(
            [a, b],
            [ae, be],
            seeds,
            nodes,
            &[],
            touch,
            tol,
            floor,
            aim,
            gaps,
            swap,
            traced_by,
            from,
            &unread,
            keep,
            budget,
            stop,
        )
    };
    // A node away from the nets' rims is counted by its four arms, below. One within its reach
    // of a rim is not: some of its arms leave there at once, and each other must be on the
    // answer (row PF7767: a node on a window's edge answered with one of its two branches). A
    // tacnode's contact on a rim is not reached by the march: its branches there are the faces'
    // sides (row PF5124).
    let inside = |t: &TouchEnd| off_rims([a, b], [ae, be], t);
    let rim_tacnode = |t: &TouchEnd| tacnode.is_some_and(|c| c.star() == t.point) && !inside(t);
    // perf: per such node a few Newton solves an arm and a proof for one that leaves.
    let by_rim: Vec<(TouchEnd, Option<Vec<march::ArmSight>>)> = touch
        .iter()
        .filter(|t| !inside(t) && !rim_tacnode(t))
        .map(|t| (*t, march::arms_of([a, b], [ae, be], t, tol)))
        .collect();
    let (mut m, mut walked) = marched(
        &seeds,
        &nodes,
        None,
        !by_rim.is_empty() || !about.is_empty(),
        budget,
    )?;
    // The search goes on, its curves kept, from each start found off all of them, as the pin's
    // `find_interior_curves_from_node_pairs` does: what the rest of a pair that a crossing node
    // holds has, and the places found on the node's arms (row PF7767: one of a node's two
    // branches had every seed in the pairs passed over for the node). At most one start an arm a
    // round.
    // perf: a distance to the branches per seed about the node, and per place on an arm.
    let mut states = arms_held([a, b], &m, &by_rim, tol, known.as_deref_mut(), budget, stop)?;
    let mut further: Vec<&Critical> = Vec::new();
    // Whether a start about a node was left as the node's own: owed whatever is marched after.
    let mut passed_beside = false;
    for round in 0..=4 * by_rim.len() {
        let settled: Vec<Point3> = touch
            .iter()
            .filter(|t| {
                let state = states.iter().find(|(o, _)| o.point == t.point);
                state.is_none_or(|(_, s)| *s == march::Unmet::default())
            })
            .map(|t| t.point)
            .collect();
        let mut lacking = if round == 0 {
            m.lacks([a, b], &about, &touches, touch, &settled, tol, budget, stop)?
        } else {
            march::Lacking::default()
        };
        for c in core::mem::take(&mut lacking.points) {
            match c.kind {
                CriticalKind::Singular(kind) => {
                    return Err(SsiError::Singular { at: c.point, kind });
                }
                CriticalKind::Valley { flat: true } => {
                    let kind = SingularKind::DegenerateForm;
                    return Err(SsiError::Singular { at: c.point, kind });
                }
                CriticalKind::Valley { flat: false } => {
                    return Err(SsiError::Untraced { at: c.point });
                }
                CriticalKind::Touch => {
                    lenses.push(c.lens());
                    touches.push(Touch {
                        point: c.point,
                        uv: if swap { [c.uv[1], c.uv[0]] } else { c.uv },
                    });
                }
                // A curve found that runs through a node is not cut at it: the node's other
                // branch has no end there.
                _ => match rim_curves::on_branch(c.point, &m.branches, tol, budget, stop) {
                    Ok(false) => further.push(c),
                    Ok(true) | Err(rims::Cut::Undecided) => return Err(undecided(c.point)),
                    Err(rims::Cut::End(e)) => return Err(e),
                },
            }
        }
        let lost: Vec<Seed> = (states.iter().flat_map(|(_, s)| &s.lost))
            .map(|&(point, uv)| Seed::found(point, uv, Site::Interior))
            .collect();
        let on_arms: Vec<Point3> = lost.iter().map(|s| s.point).collect();
        lacking.seeds.extend(lost);
        if lacking.seeds.is_empty() && further.is_empty() {
            passed_beside = !lacking.beside.is_empty();
            break;
        }
        lacking.seeds.append(&mut lacking.beside);
        // The farthest from the nodes first: a walk can stall where two branches are close, and
        // a start there lies on the curve a farther one of its arm has given.
        let clear = |s: &Seed| {
            let far = touch.iter().map(|t| (t.point - s.point).length());
            far.fold(f64::INFINITY, f64::min)
        };
        lacking.seeds.sort_by(|x, y| clear(y).total_cmp(&clear(x)));
        let was = states;
        let from = march::Going {
            walked: walked.take().unwrap_or_default(),
            marched: core::mem::replace(&mut m, nothing()),
            held: &lacking.held,
            within: &lacking.within,
            lost: &on_arms,
        };
        (m, walked) = marched(&lacking.seeds, &further, Some(from), true, budget)?;
        seeds.append(&mut lacking.seeds);
        nodes.append(&mut further);
        states = arms_held([a, b], &m, &by_rim, tol, known.as_deref_mut(), budget, stop)?;
        if states == was {
            break;
        }
    }
    // The pin's order (`find_interior_curves_from_node_pairs`, after the boundary traces):
    // each pair set aside, unless a curve found so far (or a rim found before) passes its
    // boxes, is searched from its middles; a point that converges off every curve found seeds
    // the march again.
    let mut remarched = false;
    for pair in aside.iter().chain(&inner_pairs) {
        budget.charge(1)?;
        stop.check()?;
        // One at a stated end's place on another sheet is not passed over for the end's own curves.
        let off = |t: &TouchEnd| {
            let near = |x: &Extent3d| {
                (x.expanded(t.reach())).is_some_and(|x| x.contains_point(t.point, 0.0))
            };
            t.is_off([a, b], [pair.a.uv, pair.b.uv]) && near(&pair.a.bbox) && near(&pair.b.bbox)
        };
        let off = touch.iter().any(off);
        if !off && interior::passed(pair, &m.branches, tol, budget, stop)?
            || interior::passed_rims(pair, rims, tol, budget, stop)?
        {
            continue;
        }
        let Some((point, uv)) = interior::start([a, b], [ae, be], pair, tol) else {
            continue;
        };
        // In a crossing's own ball it is on one of the four arms, which are asked for by their
        // places (`arms_held`, `Marched::arms_at`): beside the crossing it may stand off the curve by
        // more than the resolution, and a march from it loses the branch it was on.
        if own.iter().any(|b| b.holds(point, uv)) {
            continue;
        }
        // Nor is one beside a stated end on another sheet on the curves that end there.
        let beside = touch.iter().any(|t| t.is_beside([a, b], uv, point));
        let on = |budget: &mut Budget| rim_curves::on_branch(point, &m.branches, tol, budget, stop);
        match if beside { Ok(false) } else { on(budget) } {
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
        (m, _) = marched(&seeds, &nodes, None, false, budget)?;
        remarched = true;
    }
    // So with the curves beside a touch left out, whatever pairs were searched: no start landed on
    // one, or none gave a curve.
    if let Some(at) = missed.filter(|_| m.branches.is_empty()) {
        return Err(undecided(at));
    }
    // A proved crossing node has branches through it, which the march reaches from the
    // seeds of the other pairs (row PF1102). One it reached by none has lost them: every
    // pair around it was taken whole for the node, seeds on their edges too (PF72, #24307:
    // a thickened twisted strip's end faces turned 60 degrees, whose four branches lie in
    // the four pairs about the node). The survey's refusal there stands, as [`kept`]
    // keeps it for a given node, never an answer without the branches.
    // perf: SD48, where this fires the pair is surveyed again on the sampled route, and the
    // survey's interval enclosures of nearly tangent faces cost up to 2.8x the pin's op.
    if let Some(t) = touch
        .iter()
        .find(|t| !m.reaches([a, b], t) && !rim_tacnode(t))
    {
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
        .find(|t| inside(t) && touch_end::arms([a, b], t).is_empty() && m.arms_at([a, b], t) != 4)
    {
        return Err(SsiError::Unresolved {
            at: t.point,
            size: Length::from_mm(t.err),
        });
    }
    // The arms of a node by a rim: a place of one on no branch is a branch lost. One neither met,
    // nor proved to leave, nor found to run on is owed.
    if remarched {
        states = arms_held([a, b], &m, &by_rim, tol, known, budget, stop)?;
    }
    if passed_beside {
        m.owe_found_end();
    }
    m.settle_arms(&states, rule)?;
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
    let mut traced = m.traced(touches, None);
    // Each site its own debt, beside the march's.
    let sites = [
        sampled_seeds(None, rule, search, passed, found),
        (!sampled_nodes.is_empty()).then_some(Owed::SampledNode),
        missed.map(|_| Owed::NodeNotCrossing),
    ];
    for owed in sites.into_iter().flatten() {
        traced.owe(owed);
    }
    Ok((traced, searched))
}

/// What the answer `m` lacks of the arms of each node in `by_rim` ([`march::Marched::unmet`]); a
/// node whose form gives no arms is not read.
fn arms_held(
    surfaces: [&Surface; 2],
    m: &march::Marched,
    by_rim: &[(TouchEnd, Option<Vec<march::ArmSight>>)],
    tol: f64,
    mut known: Option<&mut Known<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(TouchEnd, march::Unmet)>, SsiError> {
    by_rim
        .iter()
        .map(|(t, arms)| {
            let state = match arms {
                Some(arms) => {
                    m.unmet(surfaces, t, arms, tol, known.as_deref_mut(), budget, stop)?
                }
                None => march::Unmet {
                    unread: true,
                    ..march::Unmet::default()
                },
            };
            Ok((*t, state))
        })
        .collect()
}

/// Whether a start the search of [`settled`] lands on (its point, and its parameters in the
/// order the pair is worked in) was found before the search, told the budget and the stop.
type Known<'k> = dyn FnMut(Point3, [Point2; 2], &mut Budget, &Stop) -> Result<bool, rims::Cut> + 'k;

/// What an answer [`settled`] marches owes: the march's own debt, and `Owed::InteriorStart`
/// where its pairs were seeded by the sampled arm ([`loops::Seeding::Sampled`], row PF3757) or
/// a part beside a crossing was `passed` over with no proof ([`loops::Passed`], row PF7255), the
/// lesser kind where both are owed (one record per answer, for determinism).
fn sampled_seeds(
    marched: Option<Owed>,
    rule: Rule,
    search: bool,
    passed: bool,
    found: &Candidates<'_>,
) -> Option<Owed> {
    let seeded = !search && rule.samples() && !found.pairs().is_empty();
    let seeded = (seeded || passed).then_some(Owed::InteriorStart);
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
/// or the survey or the march refuses: the caller keeps its refusal. So does it where the search finds
/// nothing and that is no answer ([`empty_stands`]; row PF4788: a NURBS ball centred on a
/// cylinder's wall, whose cut was lost and the uncut cylinder answered). Operands in the march's one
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
    met: &[(Point3, bool)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Traced, Owed)>, SsiError> {
    let swap = before(b, be, a, ae);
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
        let (t, searched) = settled(
            [a, b],
            [ae, be],
            &survey,
            swap,
            true,
            Near { ends: &[], met },
            Some(within),
            None,
            rule,
            &rims,
            None,
            budget,
            stop,
        )?;
        if !searched {
            return Ok(None);
        }
        let none = t.branches.is_empty() && t.touches.is_empty() && t.nodes.is_empty();
        if none
            && !empty_stands(
                rule,
                |budget| cross_inside([a, b], [ae, be], tol, budget, stop),
                |budget| survey.candidates().one_sided(budget, stop),
                budget,
            )?
        {
            return Ok(None);
        }
        Ok(Some(t))
    });
    match answer {
        Err(cut @ (SsiError::Budget(_) | SsiError::Stopped)) => Err(cut),
        Err(_) => Ok(None),
        // Owed whatever was found, no curve included: no solve landing is no proof that the pairs
        // searched hold none. The lesser kind where the march also owes (a sampled node, PF3963).
        // What else it owes stays in its own debts.
        Ok(t) => Ok(t.map(|t| {
            let owed = t
                .owed
                .map_or(Owed::InteriorStart, |o| o.min(Owed::InteriorStart));
            (t, owed)
        })),
    }
}

/// Whether `a` over `ae` comes before `b` over `be` by [`key`]. The extents alone tell it unless
/// they are the same, so the surfaces are read only then.
fn before(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> bool {
    let bits = |e: &Extent2d| [e.x_min(), e.x_max(), e.y_min(), e.y_max()].map(f64::to_bits);
    match bits(ae).cmp(&bits(be)) {
        Ordering::Equal => key(a, ae) < key(b, be),
        order => order == Ordering::Less,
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
