// Written for solidcorex. Apache-2.0.
//! The march (research 73 §4.5, rows SM7 and SM8): NURBS against NURBS, from the survey's
//! seeds and nodes to certified [`Branch`]es.
//!
//! # The step
//!
//! From a point `x` of the intersection (the middle of `S_A(u, v)` and `S_B(s, t)`), the
//! predictor moves `h` along the tangent `T = n_A x n_B / |n_A x n_B|`. The corrector is
//! Newton on the four unknowns `(u, v, s, t)` of
//!
//! ```text
//! S_A(u, v) - S_B(s, t) = 0,    (m - x0) . T = 0,
//! ```
//!
//! `m` the middle of the two points and `x0 = x + h T`: the plane across the curve at the
//! step. It is converged when the gap `|S_A - S_B|` is within a quarter of the coincidence
//! times `sin(angle(n_A, n_B))` (the conditioning bound: the point is then within a quarter
//! of the coincidence of the curve) or within the rounding of the points' size, and the plane
//! within a quarter of the coincidence. It iterates while each correction is at most half the
//! last after the first two, with no fixed count: a correction that stops contracting fails
//! the step.
//!
//! `h` is the least of three analytic bounds at `x` (73 §4.5, §24), from the curve's
//! curvature `kappa`: the normal curvatures `k_A`, `k_B` of the two surfaces along `T` give
//! the curvature vector `k = a n_A + b n_B` with `k . n_A = k_A`, `k . n_B = k_B`:
//!
//! 1. turn: `h kappa <= THETA_MAX`;
//! 2. the Hermite span's deviation: `kappa^3 h^4 / 384 <= FIT tol`, an eighth of the
//!    coincidence (a cubic Hermite span through two points of a circle with their tangents
//!    leaves it by about that; the step is the span, and the room left is the residual
//!    enclosure's overestimate, so fewer spans are split);
//! 3. a tenth of the extents' size (a plane against a plane has no curvature to bound it);
//!
//! and at most twice the last step taken. A step is rejected and halved when the corrector
//! fails, when it travels less than a quarter or more than twice `h`, when the tangent
//! turns by more than `2 THETA_MAX`, or when a seed lies beside its span, nearer than a 64th
//! of the chord but not on it (below): the span is off the curve by more than its bound
//! allowed, and would pass the seed; below the resolution the march is
//! [`SsiError::Stalled`] there. One unit of the budget is charged per step tried, and the
//! stop polled after it.
//!
//! The march is bounded as the pin bounds its traces, whatever the budget: a walk takes at
//! most [`MAX_WALK_STEPS`] steps (the pin's `MAX_TRACE_POINTS`) and the march tries at most
//! [`MAX_MARCH_TRIES`] steps over all its walks for each started 50 seeds (the pin's
//! `MAX_START_LOOP_TRACE_STEPS`, grown with the start points since pin #32816);
//! past either it is `Stalled` where it got to. A walk moved across a seam that leaves by
//! the same seam again at once, short of a quarter step, has run into a pole on the seam
//! (the tangent's uv velocity points out of the extent on both sides): it is `Stalled`
//! there, as the pin's trace ends at a singular point, rather than hop from side to side.
//!
//! # Where an arc ends (linking by identity)
//!
//! Every curve of the intersection within the extents meets a seed (73 §4.4): it ends on the
//! extents' rim at a seed, or crosses a piece edge or a ray at one. The seeds are the
//! survey's, in its order, kept once (`Seed::same_as`). Each step's span (the cubic Hermite
//! of its ends' points and tangents, the output's span) is matched against them: a seed
//! within four times the coincidence of the span, with its uv between the step's ends on
//! both surfaces, is on it and is used (a seed is never a vertex). An arc ends
//!
//! - at the extents' rim: the step whose prediction leaves an extent is solved on that edge
//!   (the fourth equation fixing the coordinate) and must meet a seed there, or the march is
//!   `Stalled` (it has left the curve it was on). A curve the answer already holds along the
//!   rim ([`Along`], a stretch of one patch's side on the other) is as certain as a seed: an
//!   exit within four coincidences of it, at its own parameters on both surfaces, ends there
//!   at a [`NodeKind::Stretch`] node, where the caller splits the stretch. A step whose
//!   predicted exit already lies on such a curve ends at its touch, not solved on the edge
//!   (`March::along_exit`, PF3008): the rim is all intersection there, so the edge solve
//!   fixes no point of it;
//! - at a periodic seam (an extent edge whose two sides are one curve of points): the arc is
//!   cut at a [`NodeKind::Seam`] node and continues from the other side;
//! - at a node ([`CriticalKind::Node`](super::CriticalKind::Node)): when the node is within
//!   two steps ahead, a step halfway to it if it is farther than one, then one span to it,
//!   the seeds on that span used as a step's are;
//! - at its start seed: a closed loop.
//!
//! A used seed met again (other than the one just passed and the start) is a curve traced
//! twice: `Stalled` there, never a duplicate branch.
//!
//! # The order
//!
//! Arcs leave each node along the four null directions of the relative form (the difference
//! of the two second fundamental forms in the common tangent plane: two crossing branches),
//! node by node; then each unused rim seed at an end of its curve, inward, those on the very edge
//! the curve crosses first (a seed whose curve only grazes a corner,
//! entering one extent and leaving another within the coincidence, is no arc: it is the
//! answer's touch there, row PF1073); then each unused seed left, which is on a
//! closed loop (or, if the march from it reaches an end, on an arc marched both ways and
//! joined). A rim seed more than the coincidence short of the edge its curve leaves by is one of
//! those left, and so is one not proved within it: an arc started from it inward would lose the
//! piece behind it (row PF6573). Each branch is oriented along `n_A x n_B` at its middle chord.
//!
//! # The answer
//!
//! A branch is a C1 cubic B-spline, and each pcurve is one on the same knot vector: per span
//! the cubic Hermite of its ends' points with their tangents (the 3D curve's the unit `T`,
//! each pcurve's the uv velocity of `T`), on a parameter of the span's length estimated
//! from its chord and turn (`span_length`), every inner knot twice. On a knot line across
//! which a NURBS surface is only continuous (the knot's multiplicity is its degree) the
//! curve may turn: a vertex there takes each span's tangent from the piece that span lies
//! on, and keeps a triple knot where they differ (C0). Where a pcurve's span
//! would leave its extent, or cross a knot line its ends do not straddle where the surface
//! is less than three times differentiable, its ends' velocity components on that axis are
//! cut by Fritsch-Carlson's rule, so it is monotone between them there. A closed branch
//! ends at its first vertex again; where that vertex is on a periodic seam, on the seam's
//! side nearer the last one, so no pcurve span crosses the whole period.
//!
//! Every span is then proved (`certify`, 73 §24):
//!
//! - its residual on each surface, `e(t) = S(p(t)) - c(t)`: the Hermite interpolant of the
//!   ends' `e` and `e'` (enclosed at the points) is at most `max |e_i| + 4 delta (|e_0'| +
//!   |e_1'|) / 27`, and the rest at most `delta^4 / 384 sup |e''''|`, `e''''` the
//!   composition's fourth derivative enclosed from the surface's partials to order four
//!   over the span's uv box and the pcurve's Bézier derivatives (where a knot line inside
//!   the box leaves the surface less than three times differentiable, the order-two form
//!   `delta^2 / 8 (sup |e''| + sup |H''|)`); a knot line the ends straddle is first cut by a
//!   vertex solved on it, which takes the place of one so near that its own place would
//!   bend the span between them (`March::sliver`);
//! - its distance to the intersection: a parametric Krawczyk test on the four offsets of
//!   the pcurves' points, `S_A - S_B = 0` and `n . ((S_A + S_B) / 2 - c(t)) = 0` (`n` the
//!   chord's direction, or the ends' tangents' where the chord is too short to have one),
//!   from the residuals and the Jacobian enclosed over the uv boxes widened by the test's
//!   radius: when it closes, each `c(t)` has a unique intersection point on its plane
//!   within the residual plus the Jacobian times the radius.
//!   Where it does not close, a rational side's Jacobian is enclosed again about the box's
//!   middle, which does not widen with a straight span's length, before the span is split.
//!
//! A span whose residual exceeds the coincidence, or whose distance exceeds four of them,
//! is split at a vertex solved on the plane across its middle; below the resolution, one
//! with no bound at all is [`SsiError::Uncertified`]. Beside a crossing node the normals
//! agree, so the bound loosens there: the vertices' own coincidence over the angle between
//! the surfaces, which no split shrinks, and at the node the test fails. A span split six
//! times keeps the looser bound the test still proves, or else the node's own bound plus
//! the span's reach from it (always so for a span ending at a node): once within a quarter
//! of a thousand coincidences (or the rounding's square root at the points' size), or
//! within the reach of a touch, the square root of the coincidence times the points' size,
//! once the span is no longer than its distance to the node (no split halves the bound;
//! where the test ran, after one more split, whose halves it may close on) or the
//! resolution stops splitting it, or within twice the node's error, where a gap between the
//! surfaces within the coincidence leaves no point of the curve to split at.
//! Where the caller gives an aim, a span beside a node whose bound by the node is past it is
//! split on until the resolution or the corrector stops it, and the bound of the spans with
//! no node end is kept with balls about the nodes that hold the others
//! ([`Away`](super::Away), row PF2451): a crossing is then bounded tightly up to a ball
//! about its node of a few resolutions.
//! One unit of the budget is charged per refinement pass, per span tested and per vertex
//! solved; a knot cut that adds no vertex is taken at most once per end and line family of
//! a span (row PF3168), so no pass repeats a cut that adds nothing forever. The
//! [`Certificate`] holds the greatest bounds, plus the rounding of the points' size.
//!
//! # Through traced points
//!
//! [`through`] writes and proves a branch through points another trace found (the field
//! path's, row PF968), in place of a walk: from the first point, the next kept is the
//! farthest within the step bound at the last kept one along the points' chords; each is
//! solved onto both surfaces on the plane across the points' chord there, and may move by
//! at most eight coincidences. An open arc's ends are the traced points themselves, as the
//! cubic keeps them: the edges and vertices they meet were placed there. Each span's
//! Hermite arc is then measured against the curve at its thirds, solved there on the planes
//! across it to the step's share of the coincidence ([`FIT`]), and cut at them while it is
//! off by more and cutting still brings it nearer (row PF1170 c): the step bound reads the curvature at one end only, and where
//! it grows along the span the arc stood several times that share off the curve. The vertices
//! are then proved as the march's own are. A point that will not solve or a span that will
//! not prove gives no branch.

use std::cell::OnceCell;
use std::collections::BTreeMap;
use std::sync::Arc;

use scx_curve::{Curve, Curve2, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Hull3d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::patch::{Jet, Patch};

use super::SideReach;

use super::Known;
use super::loops::{Critical, CriticalKind, Loops, Plan, Seed, Side as RimSide};
use super::net::up;
use super::rim_curves::{band, on_branch, stands_for, strip_foot, within_of_branch};
use super::rims;
use super::sampled;
use super::touch_end::{self, Arm, AtRim, Clear, Corner, Hairpin, Strip, TouchEnd};
use super::traced::{
    Branch, Certificate, End, Ends, Node, NodeKind, OnSurface, Rim, Touch, Traced,
};
use crate::error::SsiError;
use held::Held;

mod certify;
mod cone;
mod held;

pub(super) use certify::{
    inv4, jacobian, over_torn, radius, reach, rounding_floor, span_residuals,
};

/// How the march takes a branch's spans: the decision site
/// [`DecisionSite::MarchCert`](scx_num::cert::DecisionSite::MarchCert) (row PF3302, research 104
/// SP-S3, research 99 §9.1a option (c)). [`Rule::CERTIFIED`] (the Prove arm): every span proved
/// (`certify`, module docs, "The answer"). [`Rule::sampled`] (the sampled arm, under
/// [`Proofs::Sample`](scx_num::cert::Proofs::Sample) only): the marched vertices, the turn cuts
/// and the velocity limits as under Prove, the knot-line cuts only where a net may crease (row
/// PF3760, `certify`'s `cuts_at`), but a span is taken where the pin's span test passes on it
/// (`SurfaceIntersector::test_span_accuracy`, its samples within the bars and its tangent turn
/// within 20 degrees) and halved where it fails, as the pin's `SurfaceIntersector::trace_curve`
/// halves a step: no residual enclosure, no Krawczyk test, no bracket. The certificate then
/// states what the samples read, and the caller records the branch `Basis::Decided` owing
/// `Owed::MarchCert`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Rule {
    sampled: bool,
    /// Whether the answer is only read, never written into a body ([`Rule::queried`]).
    queried: bool,
    /// Whether the rim seeds are the pin's start points ([`Rule::at_starts`]).
    starts: bool,
    /// The mode the pair is asked under ([`Rule::under`]), for the sites the march's caller
    /// asks on the way (the sides' meetings, `rims`, row PF4388).
    proofs: Proofs,
    /// How many points the search of a span over a face's corner places at most
    /// ([`Rule::corner_tries`]).
    corner_tries: usize,
    /// How far off the other surface a side may stand and be a stretch on it.
    sides: SideReach,
}

/// [`Rule::corner_tries`], but in a test that sets it. Each halving of the stretch nearest the face
/// places a point, and a stretch of 10 mm is down to rounding after some 45: enough to follow two.
const CORNER_TRIES: usize = 128;

impl Rule {
    /// The sampled arm, for this module's tests (no licence).
    #[cfg(test)]
    pub(crate) const SAMPLED: Self = Self {
        sampled: true,
        queried: false,
        starts: false,
        proofs: Proofs::Prove,
        corner_tries: CORNER_TRIES,
        sides: SideReach::Half,
    };

    /// Every span proved: the Prove arm.
    pub(crate) const CERTIFIED: Self = Self {
        sampled: false,
        queried: false,
        starts: false,
        proofs: Proofs::Prove,
        corner_tries: CORNER_TRIES,
        sides: SideReach::Half,
    };

    /// The sampled arm, made only with the fork's licence (research 105 §3.1).
    pub(crate) const fn sampled(_: &scx_num::cert::Licence<'_>) -> Self {
        Self {
            sampled: true,
            queried: false,
            starts: false,
            proofs: Proofs::Prove,
            corner_tries: CORNER_TRIES,
            sides: SideReach::Half,
        }
    }

    /// [`Rule::sampled`] for a caller that only reads the answer (a check's crossing test, the
    /// room check's sampled arm) and never writes a branch into a body: its branches are left
    /// as traced, not compacted (`compact`, the writer's step: the pin collapses a trace's
    /// short spans where it writes the edge use, `topology::edgeuse::p3`, not in its
    /// intersector).
    pub(crate) const fn queried(lic: &scx_num::cert::Licence<'_>) -> Self {
        Self {
            queried: true,
            ..Self::sampled(lic)
        }
    }

    /// Whether spans are taken by the pin's samples.
    pub(crate) const fn samples(self) -> bool {
        self.sampled
    }

    /// This sampled rule for a march whose rim seeds are the pin's start points, one a local
    /// solve lands on (`Survey::rim_starts`): a crossing of a rim may have none, so an arc that
    /// leaves there ends there (row PF6719). Every other march, the sampled ones among them, is
    /// seeded at every crossing of a rim, proved, and an arc that leaves at none has lost its
    /// curve (row PF6772).
    pub(crate) const fn at_starts(self) -> Self {
        Self {
            starts: self.sampled,
            ..self
        }
    }

    /// This rule, the pair asked under `proofs` (the mode of the fork that made it): what the
    /// sites on the way are asked under ([`Rule::proofs`]).
    pub(crate) const fn under(self, proofs: Proofs) -> Self {
        Self { proofs, ..self }
    }

    /// This rule with its search of a corner cut off after `tries` points, for a test of what is
    /// owed then: no input is known to use them up.
    #[cfg(test)]
    pub(crate) const fn cut_off_at(self, tries: usize) -> Self {
        Self {
            corner_tries: tries,
            ..self
        }
    }

    /// How many points the search of a span over a face's corner places at most
    /// (`field::nearest_cross`).
    pub(crate) const fn corner_tries(self) -> usize {
        self.corner_tries
    }

    /// This sampled rule, a side a stretch on the other surface up to `sides` off it. A proved
    /// one keeps [`SideReach::Half`]: where such a side ends in the inside, the walls' second
    /// curve ends at a touch beside it, and only the sampled arm takes its last span at its
    /// distance from the walls (row PF7452: the cone 1.3e-5 aside of the loft at a tenth of the
    /// size, `Uncertified` so, whose crossings are proved without it).
    pub(crate) const fn with_sides(self, sides: SideReach) -> Self {
        if self.sampled {
            Self { sides, ..self }
        } else {
            self
        }
    }

    /// How far off the other surface a side is still a stretch on it: [`SideReach::Half`]
    /// unless set by [`Rule::with_sides`].
    pub(crate) const fn sides(self) -> SideReach {
        self.sides
    }

    /// Whether a part of the survey passed over without a proof, or an arm the answer is short of, may be owed: the sampled arm's
    /// asks, and the certified ones a sampled pass makes on the way in an ask under
    /// [`Proofs::Sample`] (the tangent curve pass surveys what is left of the pair, row PF7255).
    pub(crate) const fn owes_passed(self) -> bool {
        self.sampled || matches!(self.proofs, Proofs::Sample)
    }

    /// The mode the pair is asked under: [`Proofs::Prove`] unless set by [`Rule::under`].
    pub(crate) const fn proofs(self) -> Proofs {
        self.proofs
    }

    /// Whether the march is seeded at the pin's start points, with no critical solve, and the
    /// field path left out: the pin's route for an answer only read ([`Rule::queried`], the
    /// room check's sampled arm, row PF3955; `Survey::leaf_seeds`).
    pub(crate) const fn by_leaves(self) -> bool {
        self.queried
    }

    /// Whether a finished branch is compacted (`compact`): not for an answer only read
    /// ([`Rule::queried`]).
    pub(crate) const fn compacts(self) -> bool {
        !self.queried
    }
}

/// The largest turn of the tangent over one step (radians), as the pin's (`max_turn`).
pub(super) const THETA_MAX: f64 = 0.06;

/// `cos(2 THETA_MAX)`: a step whose tangent turns by more is rejected.
const COS_TURN: f64 = 0.992_808_635_853_866_3;

/// The cosine of the pin's span turn bound (20 degrees,
/// [`PIN_SPAN_TURN`](super::sampled::PIN_SPAN_TURN)): the turn an edge-exit step may make
/// ([`March::step`], row PF4347).
const COS_PIN_SPAN_TURN: f64 = 0.939_692_620_785_908_4;

/// The extents' size over this is the longest step.
const LONGEST: f64 = 10.0;

/// The part of a step in a tight turn its end is solved to ([`March::correct_step`]).
const STEP_SHARE: f64 = 1.0 / 128.0;

/// A turn of a radius below this many coincidences is a tight one ([`March::correct_step`]): there
/// the turn's own bound ([`THETA_MAX`]) keeps a step within four. Measured, not proved: the way into
/// such a tip needs it from 35 on, and a blend's trim that turns by 100 is taken as it was.
const TIGHT: f64 = 64.0;

/// The fraction of the coincidence a step's Hermite span is sized for: its deviation is
/// about `kappa^3 h^4 / 384` (module docs).
pub(super) const FIT: f64 = 0.125;

/// A traced point [`through`] solves may move by this many coincidences: the trace's own
/// bound on a point (its sag at a seam cut) is within the bar, eight of them.
const THROUGH_MOVE: f64 = 8.0;

/// The work [`through`] may spend a traced point: a kept point's solve onto both surfaces
/// and its span's two solves at the thirds, each one unit (every point may be kept); what
/// thinning leaves of it goes to the proof. Plus [`THROUGH_BASE`] a run.
const THROUGH_WORK: u64 = 3;
/// See [`THROUGH_WORK`].
const THROUGH_BASE: u64 = 64;

/// A seed within this many coincidences of a step's span is on it.
pub(super) const NEAR: f64 = 4.0;

/// The pin's widest reach of a point on a curve, in coincidences: `is_point_on_curve` takes a
/// point within ten times `this_approx_tol_3d` of a found curve as on it where the surfaces do
/// not part between the two ([`March::on_found`]). Under the sampled rule a survey node whose
/// curve passes further off than this is not a crossing (`Owed::NodeNotCrossing`).
pub(super) const PIN_ON_CURVE: f64 = 10.0;

/// The steps to either side of an exit on a stretch over which the point where the surfaces
/// touch is bracketed ([`March::stretch_touch`]): the step's length in as many parts.
const TOUCH_SCAN: u32 = 16;

/// The most steps one walk takes, as the pin's trace (`MAX_TRACE_POINTS`: upstream fails a
/// trace on its 5000th point, "the tolerance is too small or a surface is poorly defined").
/// A walk past it is [`SsiError::Stalled`] where it got to.
const MAX_WALK_STEPS: usize = 5000;

/// The most steps the march tries over all its walks, as the pin bounds the traces of one
/// start-point loop together (`MAX_START_LOOP_TRACE_STEPS`, HANG-52: 95 times the most it
/// measured over its SSI corpus). A march past it is [`SsiError::Stalled`] where it got to.
const MAX_MARCH_TRIES: u64 = 50_000;

/// The seeds one [`MAX_MARCH_TRIES`] is for, as the pin's `START_POINTS_PER_TRACE_BUDGET`
/// (#32635, pin #32816): a march from more seeds has the bound once more for each further
/// group of this many, 1000 steps a seed. A coil of 120 turns cut from a cylinder has hundreds
/// of seeds whose walks are short and sound, and the fixed bound stopped it; the marches the
/// bound was measured on (40-odd seeds) keep it as it was.
const SEEDS_PER_MARCH_BOUND: u64 = 50;

/// The most steps a march from `seeds` seeds tries over all its walks: [`MAX_MARCH_TRIES`] once
/// for each started [`SEEDS_PER_MARCH_BOUND`] seeds, and at least once (the pin's
/// `set_trace_budget`).
fn march_tries_bound(seeds: usize) -> u64 {
    let seeds = u64::try_from(seeds).unwrap_or(u64::MAX);
    MAX_MARCH_TRIES.saturating_mul(seeds.div_ceil(SEEDS_PER_MARCH_BOUND).max(1))
}

/// The march's answer: branches and the nodes their ends name.
pub(crate) struct Marched {
    pub branches: Vec<Branch>,
    pub nodes: Vec<Node>,
    /// The rim seeds whose curve only grazes a corner: the one point of it within the
    /// extents, in the caller's order of the surfaces.
    pub grazed: Vec<Touch>,
    /// What the answer owes: [`Owed::KnotRayStrand`] where the walk went on past a crossing
    /// corner across a wedge whose hairpin is sampled ([`Hairpin::Sampled`], row PF2533);
    /// [`Owed::FoundCurveEnd`] where a leftover seed was taken as a point of a crossing
    /// node's branches ([`reaches_found_end`], row PF3905); [`Owed::RimStripWidth`] where an arc
    /// was ended at a touch it turned aside at ([`March::passed_touch`], row PF7392). The lowest
    /// code where several.
    pub owed: Option<Owed>,
    /// Whether an arm of a crossing node by a side is not accounted for ([`Unmet::unread`]), which
    /// the answer owes beside [`Self::owed`] ([`Traced::arm_unread`]).
    pub arm_unread: bool,
    /// Whether the answer owes [`Owed::FoundCurveEnd`], whatever lower code [`Self::owed`] holds
    /// ([`Traced::found_end`]).
    pub found_end: bool,
    /// The stated ends whose arms the march has matched one to one with its curves
    /// ([`March::tie`]).
    pub by_each: Vec<Point3>,
    /// The strips along which such an end's arcs were carried on into its disc, by the end's point
    /// ([`March::join_by`]).
    pub ways: Vec<(Point3, Strip)>,
    /// The starts that gave the answer nothing: of an arc dropped whole at its first step, whose
    /// next point lies on a curve already found (`Owed::TraceOnFoundCurve`), and of one no longer
    /// than the resolution.
    pub fruitless: Vec<Point3>,
    /// Whether the parameters of its nodes and branches are written for the operands the other way
    /// round than they were marched in ([`search`]'s `swap`).
    pub swapped: bool,
}

/// What a held pair's plans found, against an answer ([`Marched::lacks`]).
#[derive(Default)]
pub(crate) struct Lacking<'p> {
    /// The seeds the answer has no curve through.
    pub seeds: Vec<Seed>,
    /// Those not told from a found end beside them: a walk may pass them, and an answer that
    /// walks none owes [`Owed::FoundCurveEnd`].
    pub beside: Vec<Seed>,
    /// Those on a branch by its bound alone, off its curve: a walk may pass them or end there, and
    /// none starts from them.
    pub within: Vec<Seed>,
    /// The others.
    pub held: Vec<Seed>,
    /// The contacts and nodes it has no point at.
    pub points: Vec<&'p Critical>,
}

impl Marched {
    /// Holds the answer to its starts (row PF6772): every [`Self::fruitless`] one is shown to lie
    /// on a branch, node or grazed corner of it or on one of `touches`. One that is not, or whose
    /// distances decide nothing, is a meeting of the surfaces the answer may have lost.
    ///
    /// # Errors
    ///
    /// [`SsiError::Unresolved`] at the first such start; the budget's and the stop's, from the
    /// distances to the branches.
    pub(crate) fn accounted(
        &self,
        touches: &[Touch],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), SsiError> {
        let points = self
            .nodes
            .iter()
            .map(|n| n.point)
            .chain(self.grazed.iter().chain(touches).map(|t| t.point));
        for &p in &self.fruitless {
            if points.clone().any(|q| (q - p).length() <= NEAR * tol) {
                continue;
            }
            match on_branch(p, &self.branches, tol, budget, stop) {
                Ok(true) => {}
                Ok(false) | Err(rims::Cut::Undecided) => {
                    return Err(SsiError::Unresolved {
                        at: p,
                        size: Length::from_mm(tol),
                    });
                }
                Err(rims::Cut::End(e)) => return Err(e),
            }
        }
        Ok(())
    }

    /// What `plans` found and the answer lacks: a seed on no branch, at no node or one of
    /// `touches` and no end of `ends`' own; a contact or node at no point of it. A seed whose
    /// distance to the branches decides nothing is lacking. One on a branch by its bound alone is
    /// not lacking, and not held as walked ([`Lacking::within`]). One beside an end of `settled` that
    /// the march's own leftover seeds are taken for a point of ([`reaches_found_end`]) is not
    /// told apart from it, and is set aside.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from the distances to the branches.
    pub(crate) fn lacks<'p>(
        &mut self,
        [a, b]: [&Surface; 2],
        plans: &'p [Plan],
        touches: &[Touch],
        ends: &[TouchEnd],
        settled: &[Point3],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Lacking<'p>, SsiError> {
        let mut out = Lacking::default();
        let at_point = |p: Point3| {
            let marks = self.nodes.iter().map(|n| n.point);
            let marks = marks.chain(self.grazed.iter().chain(touches).map(|t| t.point));
            ends.iter().any(|t| (t.point - p).length() <= NEAR * t.err)
                || marks.into_iter().any(|q| (q - p).length() <= NEAR * tol)
        };
        let mut seeds: Vec<&Seed> = Vec::new();
        for plan in plans {
            seeds.extend(&plan.seeds);
            if let Loops::Critical { points, .. } = &plan.loops {
                for c in points {
                    let point = matches!(
                        c.kind,
                        CriticalKind::Touch
                            | CriticalKind::Node
                            | CriticalKind::Singular(_)
                            | CriticalKind::Valley { .. }
                    );
                    // As for a seed below: its place in space does not make it the end's.
                    let beside = ends.iter().any(|t| t.is_beside([a, b], c.uv, c.point));
                    if point && (beside || !at_point(c.point)) {
                        out.points.push(c);
                    }
                    seeds.extend(&c.ray);
                }
            }
        }
        for s in seeds {
            let p = s.point;
            // One beside an end on another sheet ([`TouchEnd::is_beside`]) is not told by its place
            // from the end nor from the curves that end there: it is walked.
            let into = if ends.iter().any(|t| t.is_beside([a, b], s.uv, p)) {
                &mut out.seeds
            } else if at_point(p) {
                &mut out.held
            } else {
                match on_branch(p, &self.branches, tol, budget, stop) {
                    // A branch's bound is its worst, beside a node as wide as the node's reach:
                    // a seed within it and off the curve may be another arm's, which stalls at
                    // a seed taken for one walked.
                    // perf: a second distance a seed about a node.
                    Ok(true) => {
                        let near = |_: &Branch| NEAR * tol;
                        match within_of_branch(p, &self.branches, near, tol, budget, stop) {
                            Ok(true) => &mut out.held,
                            Ok(false) | Err(rims::Cut::Undecided) => &mut out.within,
                            Err(rims::Cut::End(e)) => return Err(e),
                        }
                    }
                    Ok(false) | Err(rims::Cut::Undecided) => {
                        let inner = [Approach::Above; 2];
                        let normal =
                            |s: &Surface, uv| Eval::of(s, uv, inner).and_then(|j| j.normal());
                        let normals = [normal(a, s.uv[0]), normal(b, s.uv[1])];
                        if reaches_found_end(tol, p, normals, settled.iter().copied()) {
                            &mut out.beside
                        } else {
                            &mut out.seeds
                        }
                    }
                    Err(rims::Cut::End(e)) => return Err(e),
                }
            };
            if !into.iter().any(|o| o.is_one_with(s, [a, b], ends, tol)) {
                into.push(*s);
            }
        }
        Ok(out)
    }

    /// Whether the march reached touch end `t`: a node of its branches lies within the
    /// end's reach, as an arc arriving there makes one ([`March::touch_vert`]).
    pub(crate) fn reaches(&self, surfaces: [&Surface; 2], t: &TouchEnd) -> bool {
        (0..self.nodes.len()).any(|k| self.is_at(k, surfaces, t))
    }

    /// Whether the node `k` lies within the reach of touch end `t`, on the sheets of a stated one.
    fn is_at(&self, k: usize, surfaces: [&Surface; 2], t: &TouchEnd) -> bool {
        self.nodes.get(k).is_some_and(|n| {
            let [a, b] = n.uv;
            let uv = if self.swapped { [b, a] } else { [a, b] };
            (n.point - t.point).length() <= NEAR * t.err && !t.is_beside(surfaces, uv, n.point)
        })
    }

    /// The answer took a curve within a found end's reach for a point of that end
    /// ([`reaches_found_end`]). Owed by itself: [`Self::owed`] holds one debt, the lowest.
    pub(crate) fn owe_found_end(&mut self) {
        self.found_end = true;
        self.owed = [self.owed, Some(Owed::FoundCurveEnd)]
            .into_iter()
            .flatten()
            .min();
    }

    /// Holds the answer to the arms of its crossing nodes by a side, each end with what the
    /// answer lacks of its own: a meeting on no branch refuses it. What is not told apart from
    /// the end is owed ([`Owed::FoundCurveEnd`]), and so is an arm not accounted for
    /// ([`Self::arm_unread`]), each by itself; but one that runs into both extents ([`Unmet::short`])
    /// is lost, and refuses the answer where `rule` does not let it be owed ([`Rule::owes_passed`]).
    ///
    /// # Errors
    ///
    /// [`SsiError::Unresolved`] at a node with a meeting on no branch, or short of an arm.
    pub(crate) fn settle_arms(
        &mut self,
        states: &[(TouchEnd, Unmet)],
        rule: Rule,
    ) -> Result<(), SsiError> {
        for (t, state) in states {
            let short = state.short && !rule.owes_passed();
            if short || !state.lost.is_empty() {
                return Err(SsiError::Unresolved {
                    at: t.point,
                    size: Length::from_mm(t.err),
                });
            }
            if state.beside {
                self.owe_found_end();
            }
            self.arm_unread |= state.unread;
        }
        Ok(())
    }

    /// The march as the pair's answer, with its `touches` and what else it owes.
    pub(crate) fn traced(
        self,
        touches: Vec<Touch>,
        owed: impl IntoIterator<Item = Owed>,
    ) -> Traced {
        Traced {
            branches: self.branches,
            nodes: self.nodes,
            touches,
            owed: self.owed.into_iter().chain(owed).min(),
            arm_unread: self.arm_unread,
            found_end: self.found_end,
            ..Traced::default()
        }
    }

    /// What the answer lacks of `arms`, touch end `t`'s ([`arms_of`]). A branch ending at a node
    /// within the end's reach leaves it along the arm of the four its way out lies nearest: that
    /// settles that the arm leaves, not how far it is held. So every place found on an arm has to
    /// lie on a branch, or on a curve `known` found before, whichever branch leaves along it. One
    /// on none is lost, however near the end. One whose distances decide nothing is the end's own
    /// by [`reaches_found_end`] alone, which is owed, or else is not accounted for. A stated end
    /// whose arms are matched one to one ([`Self::by_each`]) has each of them leave its proved disc:
    /// that settles the departures, and the places inside the disc, where the curve may pass the
    /// end by and is carried on to it. An arc is carried on from a vertex outside the disc, over a
    /// strip proved to hold one curve alone ([`Self::ways`]): a place over it is on the curve that
    /// span stands for, where a branch does reach the strip's start. Either holds for the sheets it
    /// was proved on, by their uv boxes, and not for another that comes back there. Nothing is said of how far a
    /// branch is held beyond, so every other place is asked for as at any end.
    ///
    /// A place on a branch does not say whose the branch is: two arms that part slowly both lie on
    /// one of them by the node. So the arms that run in ([`ArmSight::inward`]) are accounted for one
    /// to one besides ([`Self::one_each`]).
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from the distances to the branches.
    pub(super) fn unmet(
        &self,
        surfaces: [&Surface; 2],
        t: &TouchEnd,
        arms: &[ArmSight],
        tol: f64,
        mut known: Option<&mut Known<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unmet, SsiError> {
        let matched = self.by_each.contains(&t.point);
        let at = |e: &End| matches!(e, End::Node(k) if self.is_at(*k, surfaces, t));
        let mut left = vec![false; arms.len()];
        let mut slots: Vec<Slot> = Vec::new();
        let mut others: Vec<&Branch> = Vec::new();
        for b in &self.branches {
            if !matches!(&b.ends, Ends::Open { start, end } if at(start) || at(end)) {
                others.push(b);
            }
            let Ends::Open { start, end } = &b.ends else {
                continue;
            };
            // One that stays within the end's reach is the node's own place, no arm of it.
            let near = |q: &[f64; 3]| (Point3::from(*q) - t.point).length() <= NEAR * t.err;
            let pts = b.curve.points();
            if pts.iter().all(near) {
                continue;
            }
            // The end spans' first legs of any length lie along the curve's tangents there.
            let first = |mut pts: core::slice::Iter<'_, [f64; 3]>, back: bool| {
                let p = if back { pts.next_back() } else { pts.next() }?;
                let off = |q: &&[f64; 3]| *q != p;
                let q = if back { pts.rfind(off) } else { pts.find(off) }?;
                Some(Point3::from(*q) - Point3::from(*p))
            };
            let legs = [
                (start, first(pts.iter(), false)),
                (end, first(pts.iter(), true)),
            ];
            for (_, leg) in legs.into_iter().filter(|(e, _)| at(e)) {
                let Some(d) = leg.and_then(Vec3::normalized).map(Vec3::from) else {
                    continue;
                };
                let slot = Slot::of_leg(d, arms);
                for (m, own) in left.iter_mut().zip(&slot.own) {
                    *m |= own;
                }
                slots.push(slot);
            }
        }
        let mut ways: Vec<Strip> = Vec::new();
        for (_, way) in self.ways.iter().filter(|(at, _)| matched && *at == t.point) {
            match on_branch(way.start(), &self.branches, tol, budget, stop) {
                Ok(true) => ways.push(*way),
                Ok(false) | Err(rims::Cut::Undecided) => {}
                Err(rims::Cut::End(e)) => return Err(e),
            }
        }
        let mut out = Unmet::default();
        // The arms that have to be on the answer, each by a curve of its own.
        let required: Vec<bool> = (arms.iter())
            .map(|a| !matched && a.inward && !a.gone)
            .collect();
        // Those with a place on a curve found before the march.
        let mut before = vec![false; arms.len()];
        for ((arm, &left), before) in arms.iter().zip(&left).zip(&mut before) {
            let unread = !matched && !left && !arm.gone && arm.places.is_empty();
            out.unread |= unread;
            out.short |= unread && arm.inward;
            // The first miss past what the end may take for its own, else the farthest: a walk from
            // a start nearer the end can stall where the branches are close.
            let mut miss: Option<&ArmPlace> = None;
            let settled = |p: &&ArmPlace| {
                matched
                    && (t.holds(surfaces, p.uv, p.point)
                        || ways.iter().any(|w| w.holds(surfaces, p.uv, p.point)))
            };
            for place in arm.places.iter().filter(|p| !settled(p)) {
                let mut held = on_branch(place.point, &self.branches, tol, budget, stop);
                if !matches!(held, Ok(true) | Err(rims::Cut::End(_)))
                    && let Some(known) = known.as_deref_mut()
                {
                    match known(place.point, place.uv, budget, stop) {
                        Ok(false) => {}
                        found => {
                            *before |= matches!(found, Ok(true));
                            held = found;
                        }
                    }
                }
                match held {
                    Ok(true) => {}
                    Err(rims::Cut::End(e)) => return Err(e),
                    Err(rims::Cut::Undecided) if place.beside => out.beside = true,
                    // The arm leaves, and its distance there decides nothing.
                    Err(rims::Cut::Undecided) if left => out.unread = true,
                    Ok(false) | Err(rims::Cut::Undecided) => {
                        miss = Some(place);
                        if !place.beside {
                            break;
                        }
                    }
                }
            }
            out.lost.extend(miss.map(|p| (p.point, p.uv)));
        }
        if before.contains(&true) {
            slots.extend(Slot::uncut(before, usize::MAX));
        }
        // An arm with no place, taken above to leave by a heading that may lie as near another arm's,
        // has to have an end of its own too, or is not told.
        let wanted: Vec<bool> = (arms.iter().zip(&left).zip(&required))
            .map(|((a, l), r)| *r || (*l && !matched && !a.gone && a.places.is_empty()))
            .collect();
        let mut one_each =
            |of: &[bool]| Self::one_each(arms, of, slots.clone(), &others, tol, &mut *budget, stop);
        if wanted.contains(&true) && !one_each(&wanted)? {
            out.unread = true;
            out.short |= required.contains(&true) && !one_each(&required)?;
        }
        Ok(out)
    }

    /// Whether every arm of `required` has a curve of its own: `slots`, the branch ends at the node,
    /// stand for one arm each, and one of the `others`, that does not end there, for an arm with a
    /// place on it, or for two that leave to opposite sides where it runs by the node. No arm that is a
    /// branch end's own goes without, so an end stands for another only where a second one shares its
    /// own. What is asked is whether such a choice exists, which is the same in any order of arms and
    /// branches. The `others` can only add to it, so they are read where `slots` alone give none.
    ///
    /// # Errors
    ///
    /// The budget's and the stop's, from the distances to the branches.
    fn one_each(
        arms: &[ArmSight],
        required: &[bool],
        mut slots: Vec<Slot>,
        others: &[&Branch],
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SsiError> {
        let filled =
            |slots: &[Slot]| Slot::fill(slots, arms, required, &mut vec![None; arms.len()], 0);
        if filled(&slots) {
            return Ok(true);
        }
        // perf: a distance a place to each branch not ending at the node.
        for (k, b) in others.iter().enumerate() {
            let allowance = |b: &Branch| tol + b.certificate.curve.to_surfaces().mm();
            let mut on = Vec::with_capacity(arms.len());
            for arm in arms {
                let mut any = false;
                for p in &arm.places {
                    match within_of_branch(
                        p.point,
                        core::slice::from_ref(*b),
                        allowance,
                        tol,
                        budget,
                        stop,
                    ) {
                        Ok(true) => {
                            any = true;
                            break;
                        }
                        Ok(false) | Err(rims::Cut::Undecided) => {}
                        Err(rims::Cut::End(e)) => return Err(e),
                    }
                }
                on.push(any);
            }
            if on.contains(&true) {
                slots.extend(Slot::uncut(on, k));
            }
        }
        Ok(filled(&slots))
    }

    /// How many branch ends meet touch end `t`: the ends at the nodes within its reach
    /// ([`Self::reaches`]), a branch from such a node back to one counted twice.
    pub(crate) fn arms_at(&self, surfaces: [&Surface; 2], t: &TouchEnd) -> usize {
        let at = |k: usize| self.is_at(k, surfaces, t);
        self.branches
            .iter()
            .map(|b| match b.ends {
                Ends::Open { start, end } => [start, end]
                    .iter()
                    .filter(|e| matches!(e, End::Node(k) if at(*k)))
                    .count(),
                Ends::Closed => 0,
            })
            .sum()
    }
}

/// What can stand for one arm of a crossing node ([`Marched::one_each`]).
#[derive(Clone, Debug)]
struct Slot {
    /// The arm its heading lies nearest, more than one only where they tie; none for a branch that
    /// does not end at the node.
    own: Vec<bool>,
    /// The arms it may stand for.
    may: Vec<bool>,
    /// The curve that does not end at the node, which has two slots.
    by: Option<usize>,
}

impl Slot {
    /// A branch end that leaves the node along the unit `d`. A second one with the same arm nearest may
    /// stand for one it is no farther off than a step may turn ([`COS_TURN`]).
    fn of_leg(d: Vec3, arms: &[ArmSight]) -> Self {
        let near: Vec<f64> = arms.iter().map(|a| a.way.dot(d)).collect();
        let most = near.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let own: Vec<bool> = near.iter().map(|x| *x >= most).collect();
        let may = near.iter().map(|x| *x >= most || *x >= COS_TURN).collect();
        Self { own, may, by: None }
    }

    /// The two of a curve by the node with no end there, on a place of each arm in `on`. The curves found
    /// before the march count for one: which of them holds a place is not said.
    fn uncut(on: Vec<bool>, by: usize) -> [Self; 2] {
        let slot = Self {
            own: Vec::new(),
            may: on,
            by: Some(by),
        };
        [slot.clone(), slot]
    }

    /// Whether `slots` can be given out from arm `k` on, `taken` naming each arm's so far.
    fn fill(
        slots: &[Self],
        arms: &[ArmSight],
        required: &[bool],
        taken: &mut [Option<usize>],
        k: usize,
    ) -> bool {
        let has = |v: &[bool], k: usize| v.get(k).copied().unwrap_or(false);
        let Some(arm) = arms.get(k) else {
            // No branch end's own arm goes without.
            return slots.iter().all(|s| {
                let mut own = s.own.iter().zip(&*taken).filter(|(own, _)| **own);
                s.own.is_empty() || own.any(|(_, by)| by.is_some())
            });
        };
        for (i, s) in slots.iter().enumerate() {
            let free = taken.iter().zip(arms).all(|(by, other)| {
                let Some(j) = *by else { return true };
                let one = s.by.is_some() && slots.get(j).is_some_and(|o| o.by == s.by);
                j != i && (!one || other.way.dot(arm.way) < 0.0)
            });
            if !has(&s.may, k) || !free {
                continue;
            }
            if let Some(by) = taken.get_mut(k) {
                *by = Some(i);
            }
            if Self::fill(slots, arms, required, taken, k + 1) {
                return true;
            }
            if let Some(by) = taken.get_mut(k) {
                *by = None;
            }
        }
        !has(required, k) && Self::fill(slots, arms, required, taken, k + 1)
    }
}

/// Which way a curve leaves a rim seed into the extents ([`March::inward`]).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    /// Along this sign of `n_A x n_B`.
    In(f64),
    /// Neither: the curve enters one extent and leaves another within the coincidence, the
    /// whole way from edge to edge, so the seed is its one point within both (a grazed corner).
    Corner,
    /// Both: the curve runs on past the coincidence either way before any edge it leaves by, or
    /// is longer than that between two edges it is nearer to, so the seed is inside an arc, not at
    /// its end.
    Inside,
    /// Neither can be told: the seed is on an edge the curve runs along there.
    Along,
}

fn iv(x: f64) -> Ivl {
    Ivl::from(x)
}

/// One surface as the march reads it.
struct Side<'a> {
    s: &'a Surface,
    /// The surface's NURBS form, for the certificate's enclosures.
    n: Option<Arc<NurbsSurface<3>>>,
    /// How far the surface may be from `n`, and where alone ([`certify::Form`]).
    gap: f64,
    apart: Option<certify::Apart>,
    /// Whether arcs may be held by `n`'s partials ([`certify::Form`]).
    exact: bool,
    /// `n` joined by the other row at each cut ([`certify::Above`]), until the march's points say
    /// which it is proved on ([`March::joined_by`]).
    above: Option<certify::Above>,
    /// The cuts the surface jumps at ([`certify::Torn`]).
    torn: Vec<certify::Torn>,
    /// The extent's ends the form is carried on over ([`certify::Strip`]).
    strips: Vec<certify::Strip>,
    /// How the gap grows past the surface's open ends ([`certify::PastEnd`]).
    past: Vec<certify::PastEnd>,
    e: Extent2d,
    /// Whether the extent's `u` (then `v`) edges are one curve of points: a periodic seam.
    seam: [bool; 2],
    /// The NURBS form repeated once each way across its seams ([`Self::net_over`]), made at the
    /// first box that passes one.
    around: OnceCell<Option<NurbsSurface<3>>>,
}

impl<'a> Side<'a> {
    /// Errs only when the budget or the stop cuts the form ([`certify::nurbs`]); without a form for any
    /// other cause nothing is shown over the extent.
    fn new(
        s: &'a Surface,
        e: &Extent2d,
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, SsiError> {
        let form = certify::nurbs(s, e, budget, stop)?;
        let (n, gap, apart, exact, above, torn, strips, past) = match form {
            Some(f) => (
                Some(f.n),
                f.gap,
                f.apart,
                f.exact,
                f.above,
                f.torn,
                f.strips,
                f.past,
            ),
            None => (
                None,
                0.0,
                None,
                true,
                None,
                Vec::new(),
                Vec::new(),
                Vec::new(),
            ),
        };
        Ok(Self {
            s,
            n,
            gap,
            apart,
            exact,
            above,
            torn,
            strips,
            past,
            e: *e,
            seam: [seam(s, e, 0, tol), seam(s, e, 1, tol)],
            around: OnceCell::new(),
        })
    }

    /// How far the surface may be from the NURBS form over the box `uv`. A joined net's gap is bounded
    /// over the net's own domain; past an open end the two part further ([`certify::PastEnd`]).
    fn gap_over(&self, uv: [Ivl; 2]) -> f64 {
        let of_rows = match self.apart {
            _ if self.gap == 0.0 => 0.0,
            Some(a) if !a.meets(uv) => 0.0,
            _ => up(self.gap * self.run_on(uv).unwrap_or(f64::INFINITY)),
        };
        let met = self.strips.iter().filter(|s| s.meets(uv));
        met.fold(of_rows, |g, s| up(g + s.off_over(uv)))
    }

    /// What the gap over the net's domain is taken times over the box `uv`: more than 1 past an open
    /// end; `None` where that has no bound.
    fn run_on(&self, uv: [Ivl; 2]) -> Option<f64> {
        (self.past.iter()).try_fold(1.0_f64, |m, p| Some(m.max(p.grown(uv)?)))
    }

    /// The most [`Self::gap_over`] is over any box that keeps to the net's open ends.
    fn gap_at_most(&self) -> f64 {
        self.strips.iter().fold(up(self.gap), |g, s| up(g + s.off))
    }

    /// What is counted for the gap in a proof over boxes about `uv`, which may come out a little
    /// larger: more than over any box within the open ends, and half as much again as over `uv` where
    /// that is past one.
    fn gap_counted(&self, uv: [Ivl; 2]) -> f64 {
        let (over, most) = (self.gap_over(uv), self.gap_at_most());
        if over > most { up(1.5 * over) } else { most }
    }

    /// Whether the surface jumps in the box `uv`, or a rounding beside it.
    fn jumps_in(&self, uv: [Ivl; 2]) -> bool {
        self.torn.iter().any(|t| t.meets(uv))
    }

    /// The NURBS form where it is the surface itself over the box `uv`, partials too: what an arc
    /// may be held by.
    fn held_by(&self, uv: [Ivl; 2]) -> Option<&NurbsSurface<3>> {
        let itself = self.exact && self.gap_over(uv) == 0.0 && !self.jumps_in(uv);
        self.n.as_deref().filter(|_| itself)
    }

    /// The NURBS form to enclose the surface over the box `uv` by. A box that passes a seam holds
    /// points of the piece on the seam's other side, and the end piece continued says nothing of
    /// them: there it is the net repeated across the seam, one continuous surface whose cut is a
    /// knot line like another. `None` where there is no NURBS form, or the box passes a seam the
    /// net does not repeat across exactly ([`Self::repeated`]), or by more than the seam's period,
    /// or the form is not the surface itself there ([`Self::held_by`]): nothing is shown over it.
    fn net_over(&self, uv: [Ivl; 2]) -> Option<&NurbsSurface<3>> {
        let n = self.held_by(uv)?;
        let mut past = false;
        for (axis, t) in uv.into_iter().enumerate() {
            let (lo, hi) = (self.lo(axis), self.hi(axis));
            if self.seam.get(axis).copied().unwrap_or(false) && (t.lo < lo || t.hi > hi) {
                let most = hi - lo;
                if !(lo - t.lo < most && t.hi - hi < most) {
                    return None;
                }
                past = true;
            }
        }
        if !past {
            return Some(n);
        }
        self.around.get_or_init(|| self.repeated(n)).as_ref()
    }

    /// `n` repeated once each way across each seam, where that is the surface itself: `None` where
    /// an extent's seam is not the end of the net's domain, the net's two end rows are not equal to
    /// the bit, or a knot moved by a period is rounded. A row or a knot moved by no more than
    /// rounding is no small thing to the partials the arcs are held by: over a narrow span the row's
    /// move is divided by the span, and a crease moved past a point gives the piece on its other
    /// side ([`scx_nurbs_surface::closure::Repeated`]).
    ///
    /// perf: nine copies of a net closed both ways, three of one closed one way, once a surface.
    fn repeated(&self, n: &NurbsSurface<3>) -> Option<NurbsSurface<3>> {
        let mut net = n.clone();
        for (axis, along) in [ParamAxis::U, ParamAxis::V].into_iter().enumerate() {
            if !self.seam.get(axis).copied().unwrap_or(false) {
                continue;
            }
            if n.knot_vector(along).ends() != (self.lo(axis), self.hi(axis)) {
                return None;
            }
            if net.period(along).is_none() {
                net = net.with_period(along).ok()?;
            }
            let long = net.repeated(along, -1..=1)?;
            let [by_u, by_v] = long.slopes;
            if [long.gap, by_u, by_v, long.twist, long.shift] != [0.0; 5] {
                return None;
            }
            net = long.surface;
        }
        Some(net)
    }

    /// `uv` moved into the extent by whole turns across a seam it is past.
    fn wrapped(&self, uv: Point2) -> Point2 {
        let [x, y] = [(uv.x, 0), (uv.y, 1)].map(|(x, axis)| {
            let (lo, hi) = (self.lo(axis), self.hi(axis));
            let past = self.seam.get(axis).copied().unwrap_or(false) && !(lo..=hi).contains(&x);
            if past {
                lo + (x - lo).rem_euclid(hi - lo)
            } else {
                x
            }
        });
        Point2::new(x, y)
    }

    fn lo(&self, axis: usize) -> f64 {
        if axis == 0 {
            self.e.x_min()
        } else {
            self.e.y_min()
        }
    }

    fn hi(&self, axis: usize) -> f64 {
        if axis == 0 {
            self.e.x_max()
        } else {
            self.e.y_max()
        }
    }

    /// The second-order jet at `uv`, from the span inside the extent at its upper ends.
    fn eval(&self, uv: Point2) -> Option<Eval> {
        self.eval_from(uv, self.sides_at(uv))
    }

    /// The pieces [`Self::eval`] reads at `uv`: the one above on each axis, inside the
    /// extent at its upper ends.
    fn sides_at(&self, uv: Point2) -> [Approach; 2] {
        [
            if uv.x >= self.e.x_max() {
                Approach::Below
            } else {
                Approach::Above
            },
            if uv.y >= self.e.y_max() {
                Approach::Below
            } else {
                Approach::Above
            },
        ]
    }

    /// The second-order jet at `uv`, from the pieces `side` names on each axis.
    fn eval_from(&self, uv: Point2, side: [Approach; 2]) -> Option<Eval> {
        Eval::of(self.s, uv, side)
    }
}

/// Whether the extent's two edges across `axis` are one curve of points within `tol`.
pub(super) fn seam(s: &Surface, e: &Extent2d, axis: usize, tol: f64) -> bool {
    (0..=4).all(|i| {
        let f = f64::from(i) / 4.0;
        let (lo, hi) = if axis == 0 {
            let v = e.y_min() + (e.y_max() - e.y_min()) * f;
            (Point2::new(e.x_min(), v), Point2::new(e.x_max(), v))
        } else {
            let u = e.x_min() + (e.x_max() - e.x_min()) * f;
            (Point2::new(u, e.y_min()), Point2::new(u, e.y_max()))
        };
        (s.point(lo) - s.point(hi)).length() <= tol
    })
}

#[derive(Clone, Copy, Debug)]
struct Eval {
    p: Point3,
    su: Vec3,
    sv: Vec3,
    suu: Vec3,
    suv: Vec3,
    svv: Vec3,
}

impl Eval {
    /// The second-order jet of `s` at `uv`, from the pieces `side` names on each axis.
    fn of(s: &Surface, uv: Point2, side: [Approach; 2]) -> Option<Self> {
        let j = s.jet::<2>(uv, side);
        let e = Self {
            p: j.point().to_point(),
            su: j.get(1, 0)?,
            sv: j.get(0, 1)?,
            suu: j.get(2, 0)?,
            suv: j.get(1, 1)?,
            svv: j.get(0, 2)?,
        };
        let ok = e.p.is_finite()
            && [e.su, e.sv, e.suu, e.suv, e.svv]
                .iter()
                .all(|v| v.is_finite());
        ok.then_some(e)
    }

    /// The uv velocity of the unit tangent `t` (least squares on `[S_u S_v]`).
    fn velocity(&self, t: Vec3) -> Option<Vec2> {
        let (a, b, c) = (
            self.su.dot(self.su),
            self.su.dot(self.sv),
            self.sv.dot(self.sv),
        );
        let (r, s) = (self.su.dot(t), self.sv.dot(t));
        let det = a * c - b * b;
        (det > 0.0 && det.is_finite())
            .then(|| Vec2::new((c * r - b * s) / det, (a * s - b * r) / det))
    }

    /// The second derivative along the uv direction `w`.
    fn second(&self, w: Vec2) -> Vec3 {
        self.suu * (w.x * w.x) + self.suv * (2.0 * w.x * w.y) + self.svv * (w.y * w.y)
    }

    /// The size of the terms [`Self::second`] adds along `w`, which its rounding goes by.
    fn second_size(&self, w: Vec2) -> f64 {
        self.suu.length() * (w.x * w.x)
            + self.suv.length() * (2.0 * w.x * w.y).abs()
            + self.svv.length() * (w.y * w.y)
    }

    fn normal(&self) -> Option<Vec3> {
        self.su.cross(self.sv).normalized().map(Vec3::from)
    }
}

/// A point of the intersection: the two surfaces' uv and jets.
#[derive(Clone, Copy, Debug)]
struct State {
    uv: [Point2; 2],
    j: [Eval; 2],
    /// The middle of the two points.
    p: Point3,
    /// `|S_A - S_B|`.
    gap: f64,
}

impl State {
    fn new(uv: [Point2; 2], j: &[Eval; 2]) -> Self {
        let [ja, jb] = *j;
        Self {
            uv,
            j: *j,
            p: ja.p.midpoint(jb.p),
            gap: (ja.p - jb.p).length(),
        }
    }
}

/// The curve's local frame at a [`State`].
#[derive(Clone, Copy, Debug)]
struct Frame {
    /// `n_A x n_B`, unit.
    t: Vec3,
    /// The curvature.
    kappa: f64,
    /// The uv velocities of `t`.
    vel: [Vec2; 2],
}

fn frame(st: &State) -> Option<Frame> {
    let [ja, jb] = st.j;
    let (na, nb) = (ja.normal()?, jb.normal()?);
    let c = na.cross(nb);
    let sin = c.length();
    if sin.partial_cmp(&1e-12) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let t = c * (1.0 / sin);
    let (va, vb) = (ja.velocity(t)?, jb.velocity(t)?);
    let (ka, kb) = (na.dot(ja.second(va)), nb.dot(jb.second(vb)));
    // |k|^2 = (a + b)^2 (1 + c) / 2 + (a - b)^2 (1 - c) / 2 with a + b = (k_A + k_B) / (1 + c)
    // and a - b = (k_A - k_B) (1 + c) / sin^2: no cancellation as the normals close up
    // near a node (`n_B` taken as `-n_B` when they point apart).
    let (kb, cos) = if na.dot(nb) < 0.0 {
        (-kb, -na.dot(nb))
    } else {
        (kb, na.dot(nb))
    };
    let (sum, diff) = (ka + kb, ka - kb);
    let k2 = sum * sum / (2.0 * (1.0 + cos)) + diff * diff * (1.0 + cos) / (2.0 * sin * sin);
    let kappa = k2.max(0.0).sqrt();
    kappa.is_finite().then_some(Frame {
        t,
        kappa,
        vel: [va, vb],
    })
}

/// The uv accelerations along the curve at `st` (per unit length squared), one per surface:
/// the curvature vector `C''` lies in the normal plane, with `C'' . n_A = k_A` and
/// `C'' . n_B = k_B` (each surface's normal curvature along `t`), so
/// `C'' = ((k_A - c k_B) n_A + (k_B - c k_A) n_B) / s^2` for `c = n_A . n_B` and
/// `s^2 = 1 - c^2`; on each surface `S_u u'' + S_v v'' = C'' - S''(w)`, solved as the
/// velocity is (least squares on `[S_u S_v]`).
fn uv_accel(st: &State, fr: &Frame) -> Option<[Vec2; 2]> {
    let [ja, jb] = st.j;
    let (na, nb) = (ja.normal()?, jb.normal()?);
    let [va, vb] = fr.vel;
    let (ka, kb) = (na.dot(ja.second(va)), nb.dot(jb.second(vb)));
    let c = na.dot(nb);
    let s2 = na.cross(nb).length_squared();
    if s2.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let cc = na * ((ka - c * kb) / s2) + nb * ((kb - c * ka) / s2);
    let aa = ja.velocity(cc - ja.second(va))?;
    let ab = jb.velocity(cc - jb.second(vb))?;
    [aa.x, aa.y, ab.x, ab.y]
        .iter()
        .all(|x| x.is_finite())
        .then_some([aa, ab])
}

/// `at` moved `h` along the uv velocities `vel`.
fn ahead(at: &[Point2; 2], vel: &[Vec2; 2], h: f64) -> [Point2; 2] {
    let ([a, b], [va, vb]) = (at, vel);
    [*a + *va * h, *b + *vb * h]
}

/// Where an arc from a node runs beside an edge of the extents ([`March::beside_edge`]).
enum Beside {
    /// Within them: its first point, its sense there and the step.
    In(Box<State>, f64, f64),
    /// Outside: no arm.
    Out,
    /// Across a seam the node lies on: the node's uv on the other side.
    Across([Point2; 2]),
}

/// The corrector's fourth equation.
#[derive(Clone, Copy, Debug)]
enum Fix {
    /// `(m - x0) . n = 0`.
    Plane { x0: Point3, n: Vec3 },
    /// As `Plane`, past the extents too: where the curve goes, not where the answer may.
    Free { x0: Point3, n: Vec3 },
    /// Coordinate `axis` of surface `k` is `at`.
    Edge { k: usize, axis: usize, at: f64 },
}

enum Corr {
    Done(Box<State>),
    /// An iterate left surface `k`'s extent across `axis`, at the edge `at`.
    Left {
        k: usize,
        axis: usize,
        at: f64,
        uv: [Point2; 2],
    },
    Failed,
}

/// `x` of the 4 x 4 system `[m | r]`, by Gaussian elimination with partial pivoting.
pub(crate) fn solve4(mut m: [[f64; 5]; 4]) -> Option<[f64; 4]> {
    for c in 0..4 {
        let (pr, _) = m
            .iter()
            .enumerate()
            .skip(c)
            .map(|(r, row)| (r, row.get(c).map_or(0.0, |x| x.abs())))
            .fold(None, |best: Option<(usize, f64)>, (r, x)| match best {
                Some((_, b)) if b >= x => best,
                _ => Some((r, x)),
            })?;
        m.swap(c, pr);
        let (top, rest) = m.split_at_mut(c + 1);
        let piv = top.last()?;
        let p = *piv.get(c)?;
        if !(p.abs() > 0.0 && p.is_finite()) {
            return None;
        }
        for row in rest.iter_mut() {
            let f = *row.get(c)? / p;
            for (x, y) in row.iter_mut().zip(piv.iter()) {
                *x -= f * y;
            }
        }
    }
    let mut x = [0.0; 4];
    for c in (0..4).rev() {
        let row = m.get(c)?;
        let mut s = *row.get(4)?;
        for (j, xj) in x.iter().enumerate().skip(c + 1) {
            s -= row.get(j)? * xj;
        }
        *x.get_mut(c)? = s / row.get(c)?;
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

fn coord(uv: &[Point2; 2], k: usize, axis: usize) -> f64 {
    let [a, b] = uv;
    let p = if k == 0 { a } else { b };
    if axis == 0 { p.x } else { p.y }
}

fn set_coord(uv: &mut [Point2; 2], k: usize, axis: usize, x: f64) {
    let [a, b] = uv;
    let p = if k == 0 { a } else { b };
    if axis == 0 {
        p.x = x;
    } else {
        p.y = x;
    }
}

/// A vertex of an arc: a point of the intersection with its tangent, the Hermite data of
/// the output's spans either side.
#[derive(Clone, Copy, Debug)]
struct Vert {
    p: Point3,
    uv: [Point2; 2],
    /// The unit tangent, oriented along the march.
    t: Vec3,
    /// The uv velocities of `t` on each surface.
    vel: [Vec2; 2],
    /// At a crossing node: the node's distance to the intersection (`NodeRec::err`).
    node: Option<f64>,
    /// On a knot line across which a surface's first partials may jump (its knot's
    /// multiplicity is the degree): the unit tangent and uv velocities the curve arrives
    /// with, from the side the span before lies on, where they differ from `t` and `vel`
    /// (the side the span after lies on). The output keeps the vertex, a triple knot.
    arrive: Option<(Vec3, [Vec2; 2])>,
    /// Whether `t`, `vel` and `arrive` were taken from the sides of the spans either side
    /// (`certify`'s `sided`); cleared where the vertex moves.
    sided: bool,
    /// Where `certify`'s `limit` cut `vel` (and `arrive`'s velocities) for a span the vertex
    /// ends: the velocities it had before, in that `certify`'s list. A span it ends that is
    /// later cut gives them back, so the cut is decided again for the shorter spans (row
    /// PF2137: a cut kept after its span was split left a pcurve's velocity 27% short between
    /// two spans that did not need it, a kink of image radius 9.4e-5 in a trim whose exact
    /// curve has radius 1.7).
    limited: Option<CutAt>,
}

/// An index into `certify`'s list of the velocities vertices had before `limit` cut them
/// ([`Vert::limited`]); four bytes, so `Vert` keeps its size.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct CutAt(core::num::NonZeroU32);

impl CutAt {
    /// The `i`th entry; `None` past `u32::MAX - 1` entries.
    fn at(i: usize) -> Option<Self> {
        let n = u32::try_from(i).ok()?.checked_add(1)?;
        core::num::NonZeroU32::new(n).map(Self)
    }

    /// The entry's index.
    fn index(self) -> Option<usize> {
        usize::try_from(self.0.get() - 1).ok()
    }
}

impl Vert {
    /// The vertex for the march the other way.
    fn reversed(self) -> Self {
        let [a, b] = self.vel;
        match self.arrive {
            Some((t, [c, d])) => Self {
                t: -t,
                vel: [-c, -d],
                arrive: Some((-self.t, [-a, -b])),
                ..self
            },
            None => Self {
                t: -self.t,
                vel: [-a, -b],
                ..self
            },
        }
    }

    /// The vertex as the span ending at it reads it: with the tangent it arrives with.
    fn arriving(self) -> Self {
        match self.arrive {
            Some((t, vel)) => Self {
                t,
                vel,
                arrive: None,
                ..self
            },
            None => self,
        }
    }
}

/// The cubic Hermite span between two points with unit tangents, on a parameter of the arc
/// length's estimate [`span_length`], as Bézier control points over `[0, 1]`.
#[derive(Clone, Copy, Debug)]
struct Hermite {
    b: [Point3; 4],
}

/// The parameter length of the span from `p0` to `p1` with unit tangents `t0`, `t1`: the
/// chord times `1 + |t1 - t0|^2 / 24`, a circular arc's length over its chord to the fourth
/// order in the turn, so unit tangents are the curve's derivatives to that order.
pub(super) fn span_length(p0: Point3, t0: Vec3, p1: Point3, t1: Vec3) -> f64 {
    let d = t1 - t0;
    (p1 - p0).length() * (1.0 + d.dot(d) / 24.0)
}

impl Hermite {
    fn new(p0: Point3, t0: Vec3, p1: Point3, t1: Vec3) -> Self {
        let h = span_length(p0, t0, p1, t1) / 3.0;
        Self {
            b: [p0, p0 + t0 * h, p1 - t1 * h, p1],
        }
    }

    fn point(&self, s: f64) -> Point3 {
        let [b0, b1, b2, b3] = self.b;
        let r = 1.0 - s;
        let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
        let o = Point3::new(0.0, 0.0, 0.0);
        o + (b0 - o) * w[0] + (b1 - o) * w[1] + (b2 - o) * w[2] + (b3 - o) * w[3]
    }

    /// The first and second derivatives in `s`.
    fn derivs(&self, s: f64) -> (Vec3, Vec3) {
        let [b0, b1, b2, b3] = self.b;
        let (d0, d1, d2) = (b1 - b0, b2 - b1, b3 - b2);
        let r = 1.0 - s;
        let first = (d0 * (r * r) + d1 * (2.0 * r * s) + d2 * (s * s)) * 3.0;
        let second = ((d1 - d0) * r + (d2 - d1) * s) * 6.0;
        (first, second)
    }

    /// The least and greatest `x` of the control points, which bound the span's.
    fn x_range(&self) -> (f64, f64) {
        self.b
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
                (l.min(p.x), h.max(p.x))
            })
    }

    /// The parameter in `[0, 1]` of the span's point nearest `q`: from the chord's, four
    /// Newton steps on `(c - q) . c' = 0`.
    fn nearest(&self, q: Point3) -> f64 {
        let [b0, .., b3] = self.b;
        let (_, mut s) = scx_num::line::nearest_on_segment(q, b0, b3);
        for _ in 0..4 {
            let (c1, c2) = self.derivs(s);
            let e = self.point(s) - q;
            let g = e.dot(c1);
            let dg = c1.dot(c1) + e.dot(c2);
            if dg > 0.0 && dg.is_finite() {
                s = (s - g / dg).clamp(0.0, 1.0);
            }
        }
        s
    }
}

/// How an arc ends.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Cut {
    Rim(Rim),
    Node(usize),
    /// The seed the march started from (an interior one), to be joined.
    Start,
}

#[derive(Clone)]
struct Run {
    verts: Vec<Vert>,
    start: Cut,
    end: Cut,
}

impl Run {
    /// The same arc walked the other way.
    fn turn_round(&mut self) {
        self.verts.reverse();
        for v in &mut self.verts {
            *v = v.reversed();
        }
        core::mem::swap(&mut self.start, &mut self.end);
    }
}

/// A curve the answer already holds along the extents' rim: a stretch of one patch's side
/// on the other, over `over` of its parameter, with its pcurves in the march's order.
pub(super) struct Along<'c> {
    pub(super) curve: &'c Curve,
    pub(super) over: Extent1d,
    pub(super) pcurves: &'c [Curve2; 2],
    /// Where the walls cross along it (a crossing stretch, row PF3006): the surface whose side
    /// it is (0 or 1) and the side. A walk whose section enters the curve's coincidence strip
    /// there ends on the curve ([`March::strip_end`]).
    pub(super) strip: Option<(usize, RimSide)>,
    /// The bound the caller needs of a span proved against the walls inside that strip (in
    /// mm; ruling 12-12 "PF3006 slice 2 strip spans above the refit bar", option (i)): such a
    /// span proved looser is split at wall points until it is within it, as a Krawczyk bound
    /// looser than [`March::aim`] is. Inside the strip only; the march's `aim` elsewhere.
    /// `None`: the march's own bar there too.
    pub(super) aim: Option<f64>,
}

/// A seed as the march uses it.
struct SeedRec {
    point: Point3,
    uv: [Point2; 2],
    rim: Option<Rim>,
    /// On the very edge the curve leaves by there ([`March::at_edge`]).
    end: bool,
    used: bool,
    /// Used by no walk, but set aside beside a crossing node a branch ended at
    /// ([`reaches_found_end`]): a walk that comes to it all the same shows it on a curve of its
    /// own, and takes it (row PF8658).
    aside: bool,
}

impl SeedRec {
    /// Whether an arc the march has made holds the seed: a walk that meets it is on that arc.
    const fn taken(&self) -> bool {
        self.used && !self.aside
    }
}

/// A node the survey proved: the four directions its branches leave along.
struct NodeRec {
    point: Point3,
    uv: [Point2; 2],
    slots: [(Vec3, bool); 4],
    /// The node's distance to the intersection (`Node::err`).
    err: f64,
    /// The first step of an arc from it was read, not proved (`Owed::NodeArmRead`).
    read: bool,
}

/// The marcher's state across arcs.
pub(super) struct March<'a, 'b> {
    sides: [Side<'a>; 2],
    tol: f64,
    res: f64,
    /// The bound the caller needs of each branch's certificate (`within` of
    /// [`super::intersect`]): a span proved only to the march's own bar but looser than this
    /// is split until it is within it, or keeps its bound where the split cannot shorten it.
    /// `None`: the march's own bar.
    aim: Option<f64>,
    hmax: f64,
    seeds: Vec<SeedRec>,
    /// Seed indices by x.
    by_x: Vec<usize>,
    nodes: Vec<NodeRec>,
    /// The nodes made on the way (seams, stretches), after the crossing nodes.
    made: Vec<Node>,
    /// The curves an exit may end on ([`Along`]).
    along: &'b [Along<'b>],
    /// The proved crossing nodes where the surfaces touch, which a branch arriving within two
    /// steps joins ([`TouchEnd`], row PF1102).
    touch: &'b [TouchEnd],
    /// The arms of each touch end that is a crossing corner of both nets, in `touch`'s
    /// order (empty for any other end): the directions its branches arrive along (row
    /// PF2546).
    arms: Vec<Vec<Arm>>,
    /// The rim seeds inside a stated end's proved disc ([`TouchEnd::held`]), each with the end's
    /// index in [`Self::touch`]: where the curve passes the end ([`Self::tie`]).
    tied: Vec<(usize, usize)>,
    /// The strips proved to hold one curve alone into a stated end's disc, by the end's index in
    /// [`Self::touch`] ([`Self::join_by`]).
    alone: Vec<(usize, Strip)>,
    /// The stated ends whose arms each have one of the curves answered ([`Self::all_by_each`]).
    accounted: Vec<usize>,
    /// The balls the survey left to crossing nodes ([`search`]).
    unread: Vec<(Point3, f64)>,
    /// The wedges about each such end proved clear of the curve within its node bound's
    /// reach, in `touch`'s order (row PF2533): no arc joins the end across one.
    clear: Vec<Vec<Clear>>,
    /// Each such end's corner pair with its node bound's reach, in `touch`'s order (`None`
    /// for any other end): the spans beside it are bracketed there (row PF2533,
    /// [`Corner::bracket`]).
    corners: Vec<Option<(Corner<'a>, f64)>>,
    /// The walk went on past a crossing corner across a sampled hairpin (row PF2533): the
    /// answer owes [`Owed::KnotRayStrand`].
    sampled_hairpin: bool,
    /// A leftover seed was taken as a point of a crossing node's branches by the pin's
    /// reach ([`reaches_found_end`], #31822): the answer owes [`Owed::FoundCurveEnd`].
    found_curve_end: bool,
    /// What the march's sampled arms took (row PF2941): a trace not walked because its start
    /// or first step lies on a run already found ([`March::on_found`], the pin's
    /// `trace_curve_with`), [`Owed::TraceOnFoundCurve`]; a survey node left out as no crossing
    /// (the curve passes it further off than [`PIN_ON_CURVE`] coincidences),
    /// [`Owed::NodeNotCrossing`]; an arc ended at a touch it turned aside at
    /// ([`March::passed_touch`]), [`Owed::RimStripWidth`].
    /// The pin's torus/cylinder tacnode among the touch ends, where one is
    /// ([`super::tacnode`]).
    tacnode: Option<super::tacnode::Tacnode>,
    sampled_owed: Vec<Owed>,
    budget: &'b mut Budget,
    stop: &'b Stop,
    /// The rim seeds the chords of the arc being walked met inside the extents (row PF2811), the
    /// first from a node included, and the seed it is walked both ways from, if it is.
    met: Vec<usize>,
    /// The seeds an arc dropped at its first step from a node had passed
    /// ([`Marched::fruitless`]).
    dropped: Vec<Point3>,
    /// The steps tried so far, against [`march_tries_bound`].
    tries: u64,
    /// The certificate's vertex terms (`certify::March::ends`), by the vertex's bits: a vertex
    /// is an end of the spans either side of it, at every depth they are split to.
    ends: BTreeMap<[u64; 12], (f64, f64)>,
    /// Each side's stated gap from the surface it stands for, in the march's order (row
    /// PF2656, [`super::intersect_read`]): where given, each span the Krawczyk test proves is
    /// proved again with its residuals widened by the gaps, for
    /// [`Certificate::definitions`]. `None`: no gap stated.
    gaps: Option<[f64; 2]>,
    /// How the spans are taken ([`Rule`]).
    rule: Rule,
    /// [`Self::strip_at`]'s answers by the bits of the uv asked (row PF3957): a vertex is an end
    /// of the spans either side of it, each asked at every test round and again for the
    /// certificate's walls, and each answer reads both walls' Hessians enclosed over balls
    /// ([`strip_foot`]). The march's sides, coincidence and `along` are fixed for its life, so a
    /// kept answer is the one asked afresh, bit for bit.
    strips: BTreeMap<[u64; 4], Option<(usize, Option<f64>)>>,
}

impl<'a, 'b> March<'a, 'b> {
    fn new(
        surfaces: [&'a Surface; 2],
        extents: [&Extent2d; 2],
        along: &'b [Along<'b>],
        tol: f64,
        res: f64,
        aim: Option<Length>,
        budget: &'b mut Budget,
        stop: &'b Stop,
    ) -> Result<Self, SsiError> {
        let [sa, sb] = surfaces;
        let [ea, eb] = extents;
        let sides = [
            Side::new(sa, ea, tol, budget, stop)?,
            Side::new(sb, eb, tol, budget, stop)?,
        ];
        Ok(March {
            hmax: longest(&sides),
            sides,
            tol,
            res,
            aim: aim.map(Length::mm),
            seeds: Vec::new(),
            by_x: Vec::new(),
            nodes: Vec::new(),
            made: Vec::new(),
            along,
            touch: &[],
            arms: Vec::new(),
            tied: Vec::new(),
            alone: Vec::new(),
            accounted: Vec::new(),
            unread: Vec::new(),
            clear: Vec::new(),
            corners: Vec::new(),
            sampled_hairpin: false,
            found_curve_end: false,
            tacnode: None,
            sampled_owed: Vec::new(),
            gaps: None,
            rule: Rule::CERTIFIED,
            budget,
            stop,
            met: Vec::new(),
            dropped: Vec::new(),
            tries: 0,
            ends: BTreeMap::new(),
            strips: BTreeMap::new(),
        })
    }

    /// Proves the march on the join of each closed net's cuts that is the surface beside them where
    /// the points `at` of its curves are nearest one ([`certify::Above`]): asked before any proof.
    fn joined_by<I: Iterator<Item = [Point2; 2]>>(&mut self, at: impl Fn() -> I) {
        for (k, sd) in self.sides.iter_mut().enumerate() {
            if let Some(above) = sd.above.take()
                && above.nearest(at().filter_map(|uv| uv.get(k).copied()))
            {
                sd.n = Some(above.n);
                sd.apart = Some(above.apart);
            }
        }
    }
}

/// The point of the intersection on the periodic seam line `uv` lies on (one coordinate of
/// one side at its extent's edge, exactly): solved there from `uv` as [`through`] solves an
/// arc's end on a seam (PF1528), at the coincidence `tol`. Its uv on both surfaces, its
/// point and the surfaces' gap there; `None` where `uv` is on no seam, will not solve, or
/// solves further from the traced point `p` than [`through`] lets a point move: the march's
/// own [`THROUGH_MOVE`] coincidences (a traced point's sag at a seam cut is within the bar,
/// eight of them), the limit `through` puts on a proved arc's end solved on the seam. A
/// decision rule, not a retry: the end either moves once or stays as traced.
/// Solved once for a seam node, the arcs on its two sides end at the same bits (row PF970).
#[allow(clippy::too_many_arguments)]
pub(super) fn seam_point(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    uv: [Point2; 2],
    p: Point3,
    tol: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([Point2; 2], Point3, f64)>, SsiError> {
    budget.charge(1)?;
    stop.check()?;
    let m = March::new(surfaces, extents, &[], tol, res, None, budget, stop)?;
    let Some(fix) = m.on_seam(&uv) else {
        return Ok(None);
    };
    Ok(match m.correct(uv, fix) {
        Corr::Done(st) if (st.p - p).length() <= THROUGH_MOVE * tol => Some((st.uv, st.p, st.gap)),
        _ => None,
    })
}

/// The point of the intersection on the plane across the chord from `a` to `b` at its middle
/// (each its uv on both surfaces and its point), solved from the middle of their uvs, to the
/// rounding of its size where the corrections get there and at least to the coincidence `tol`:
/// its uv on both surfaces. Held to the coincidence alone, a short chord's own middle passes
/// where the surfaces cross at a small angle, and the point is left on the chord, not the curve
/// (row PF11281). `None` where it will not solve, or solves no nearer the chord's middle than a
/// quarter of the chord (another stretch of the curve). A unit of the budget, and what a net's
/// copies cost where its extent is off its own knots.
#[allow(clippy::too_many_arguments)]
pub(super) fn middle_point(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    [a, b]: [([Point2; 2], Point3); 2],
    tol: f64,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, SsiError> {
    budget.charge(1)?;
    stop.check()?;
    let chord = b.1 - a.1;
    let Some(n) = chord.normalized().map(Vec3::from) else {
        return Ok(None);
    };
    let x0 = a.1 + chord * 0.5;
    let ([ua, va], [ub, vb]) = (a.0, b.0);
    let uv = [ua + (ub - ua) * 0.5, va + (vb - va) * 0.5];
    let m = March::new(surfaces, extents, &[], tol, res, None, budget, stop)?;
    let mut at = uv;
    let mut found = None;
    // nearer in turn, each from the last: the corrections may stall on their own rounding short
    // of the points', where the last point that solved stands
    for part in [1.0, 1.0 / 256.0, 1.0 / 65_536.0, 0.0] {
        let Corr::Done(st) = m.correct_to(at, Fix::Plane { x0, n }, tol, part * tol) else {
            break;
        };
        at = st.uv;
        found = Some(st);
    }
    Ok(found
        .filter(|st| (st.p - x0).length() <= 0.25 * chord.length())
        .map(|st| st.uv))
}

/// A march over `surfaces` that only reads: what [`span_residuals`] asks its enclosures of.
pub(super) fn reader<'a, 'b>(
    surfaces: [&'a Surface; 2],
    extents: [&Extent2d; 2],
    tol: f64,
    budget: &'b mut Budget,
    stop: &'b Stop,
) -> Result<March<'a, 'b>, SsiError> {
    March::new(surfaces, extents, &[], tol, tol, None, budget, stop)
}

/// The branch through `pts`, points of one arc of the intersection in order (each with its
/// uv on both surfaces), as the march writes and proves its own at the coincidence `tol`
/// and resolution `res` (module docs, "Through traced points"): `None` where a point will
/// not solve or a span will not prove. `closed`: the last point is the first, and the branch
/// is a loop. Errs only when the budget or the stop cuts it.
#[allow(clippy::too_many_arguments)]
pub(super) fn through(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    pts: &[([Point2; 2], Point3)],
    closed: bool,
    tol: f64,
    res: f64,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Branch>, SsiError> {
    let n = pts.len();
    if n < 2 || (closed && n < 4) {
        return Ok(None);
    }
    // The run may cost at most the work its rules allow (a branch that will not prove, as
    // along a crease, gives up there): a few units a traced point for thinning, what it
    // leaves going to the proof, and the certifier's refinement of each kept span to
    // `NODE_DEPTH`, where a span keeps the looser bound it has (PF5322: a 313 mm run of 51,381
    // traced points kept 1,302 vertices whose spans, loose beside a graze, all split six
    // times, about 190 units a span; two units a traced point ran out one unit short at the
    // sixth pass). The refinement's units are set from the kept vertices, so they do not
    // depend on how densely the other trace sampled the curve; the points' units still go to
    // a run of few spans proved deeper (a single span refined to depth eight).
    let thin = THROUGH_WORK * n as u64 + THROUGH_BASE;
    let (verts, spent) = on_share(budget, thin, |own| {
        let mut m = March::new(surfaces, extents, &[], tol, res, None, own, stop)?;
        m.rule = rule;
        m.joined_by(|| pts.iter().map(|(uv, _)| *uv));
        thinned(&mut m, pts, closed)
    })?;
    let Some(verts) = verts else {
        return Ok(None);
    };
    let spans = verts.len().saturating_sub(1) as u64;
    let prove = certify::refine_work(spans).saturating_add(thin.saturating_sub(spent));
    let (b, _) = on_share(budget, prove, |own| {
        let mut m = March::new(surfaces, extents, &[], tol, res, None, own, stop)?;
        m.rule = rule;
        m.joined_by(|| pts.iter().map(|(uv, _)| *uv));
        proved_through(&mut m, verts, pts, closed)
    })?;
    Ok(b)
}

/// `work` on its own budget of `share` units, charged to the caller's `budget` either way,
/// and the units it spent. Where the caller's remainder is the smaller, or what its payer has
/// ([`Budget::part`]), running out is the caller's: the answer must not depend on how much budget
/// was left, so it is the caller's exhaustion, not a fallback; running out of the share itself is
/// `None`.
fn on_share<T>(
    budget: &mut Budget,
    share: u64,
    work: impl FnOnce(&mut Budget) -> Result<Option<T>, SsiError>,
) -> Result<(Option<T>, u64), SsiError> {
    let mut own = budget.part(share);
    let got = work(&mut own);
    // A charge that failed on what the caller had left fails on the caller's budget too.
    let spent = own.charged().min(share);
    budget.charge(spent)?;
    match got {
        Err(SsiError::Budget(_)) => Ok((None, spent)),
        other => other.map(|g| (g, spent)),
    }
}

/// [`through`]'s vertices: the traced points `pts` thinned to the march's step, each kept
/// one solved onto both surfaces, and the spans cut at their thirds (module docs, "Through
/// traced points"). `None` where a point will not solve.
fn thinned(
    m: &mut March<'_, '_>,
    pts: &[([Point2; 2], Point3)],
    closed: bool,
) -> Result<Option<Vec<Vert>>, SsiError> {
    let n = pts.len();
    let Some((first, mut fr)) = m.through_vert(pts, 0, closed)? else {
        return Ok(None);
    };
    let mut verts = vec![first];
    let mut i = 0;
    while i + 1 < n {
        // The farthest point within the step the curve allows at the last kept one,
        // along the points' chords; at least the next point.
        let h = m.bound(&fr);
        let mut j = i + 1;
        let mut run = pts
            .get(i)
            .zip(pts.get(j))
            .map_or(0.0, |(a, b)| (b.1 - a.1).length());
        while let (Some(a), Some(b)) = (pts.get(j), pts.get(j + 1)) {
            let d = (b.1 - a.1).length();
            if run + d > h {
                break;
            }
            run += d;
            j += 1;
        }
        // A loop's last point is its first: the branch closes it.
        if closed && j + 1 == n {
            break;
        }
        let Some((v, f)) = m.through_vert(pts, j, closed)? else {
            return Ok(None);
        };
        // The step bound reads the curvature at the last kept vertex alone; where the curve
        // bends more along the span, its Hermite arc leaves the curve by more than the step
        // was sized for. The arc is measured against the curve at its thirds and the span cut
        // there while it is off by more than that share of the coincidence (row PF1170 c).
        // perf: two corrector solves per kept span, and the cut spans' own (case-cost total
        // 1.035x; up to 5.3x on a small boolean, SD rows).
        if let Some(&last) = verts.last() {
            let Some(between) = m.through_thirds(last, v, f64::INFINITY)? else {
                return Ok(None);
            };
            verts.extend(between);
        }
        verts.push(v);
        fr = f;
        i = j;
    }
    Ok(Some(verts))
}

/// [`through`]'s branch on the vertices `verts` [`thinned`] kept from `pts`: proved as the
/// march proves its own. `None` where a span will not prove.
fn proved_through(
    m: &mut March<'_, '_>,
    verts: Vec<Vert>,
    pts: &[([Point2; 2], Point3)],
    closed: bool,
) -> Result<Option<Branch>, SsiError> {
    let cut = if closed {
        Cut::Start
    } else {
        Cut::Rim(Rim::Both)
    };
    let run = Run {
        verts,
        start: cut,
        end: cut,
    };
    let b = match m.branch(run, 0, false) {
        Ok(Some(b)) => b,
        Err(e @ (SsiError::Stopped | SsiError::Budget(_))) => return Err(e),
        // The proof's refusal is handed up as `None`: the field path then writes its dense
        // cubic, scx's own fallback, and its answer owes `Owed::ScxRetry` (PF1216, tagged at
        // `field::proved`'s caller).
        Ok(None) | Err(_) => return Ok(None),
    };
    // The march orients a branch as the points are oriented; where it turned an open one
    // round (a middle chord across the normals' turn), its ends are not the points' ends.
    // The ends are told apart in both charts, not in space: a run cut at a periodic seam
    // at both ends (a closed curve the seam crosses once) starts and ends at one point,
    // each end on its own side of the seam, and in space rounding alone told them apart
    // (PF1528).
    if !closed {
        let t0 = b.curve.knots().first().copied();
        let (Some(t0), Some(a), Some(z)) = (t0, pts.first(), pts.last()) else {
            return Ok(None);
        };
        let off = |uv: &[Point2; 2]| {
            b.pcurves
                .iter()
                .zip(uv)
                .map(|(c, q)| (c.point(t0) - *q).length())
                .fold(0.0, f64::max)
        };
        if off(&a.0) > off(&z.0) {
            return Ok(None);
        }
    }
    Ok(Some(b))
}

/// How far along `dir` a way that has the stated end `t` at `d` ahead of it comes inside the rim of
/// the end's proved disc ([`TouchEnd::held`]), a twentieth of its size in; 0 from inside that.
/// `None` where it passes the disc by, or leads away.
fn into_disc(t: &TouchEnd, d: Vec3, dir: Vec3) -> Option<f64> {
    let rim = 0.95 * t.held;
    let along = d.dot(dir);
    let aside = (d - dir * along).length();
    (along > 0.0 && aside < rim).then(|| (along - ((rim - aside) * (rim + aside)).sqrt()).max(0.0))
}

/// The reaches of a node's bound for points of size `reach` (module docs, "The answer"):
/// `near`, a quarter of a thousand coincidences or the rounding's square root at that size,
/// and the cap, the larger of `near` and the square root of the coincidence times the size
/// (a touch's reach).
pub(super) fn node_reach(tol: f64, reach: f64) -> (f64, f64) {
    let near = (256.0 * tol).max(2.0 * gamma(64).sqrt() * reach);
    (near, near.max((tol * reach).sqrt()))
}

fn stalled(at: Point3, h: f64) -> SsiError {
    SsiError::Stalled {
        at,
        step: Length::from_mm(h.max(0.0)),
    }
}

/// Branches through `seeds` and `nodes` (in the survey's order) of `surfaces` over
/// `extents`, at the coincidence `tol` and resolution `res` (module docs). With `swap`, the
/// answer is for the operands the other way round: pcurves and rims swapped and every
/// branch reversed, from the same points, so it is the same bits either way.
pub(crate) fn march(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    seeds: &[Seed],
    nodes: &[&Critical],
    along: &[Along<'_>],
    touch: &[TouchEnd],
    tol: f64,
    res: f64,
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    swap: bool,
    rule: Rule,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Marched, SsiError> {
    search(
        surfaces,
        extents,
        seeds,
        nodes,
        along,
        touch,
        tol,
        res,
        aim,
        gaps,
        swap,
        rule,
        None,
        &[],
        false,
        budget,
        stop,
    )
    .map(|(m, _)| m)
}

/// What a march has walked, for [`search`] to go on from: its arcs, nodes and starts, all of
/// them used.
#[derive(Default)]
pub(crate) struct Walked {
    runs: Vec<Run>,
    nodes: Vec<NodeRec>,
    made: Vec<Node>,
    seeds: Vec<SeedRec>,
    tries: u64,
    /// The stated ends already held to their arms ([`March::accounted`]).
    accounted: Vec<usize>,
}

/// A march to go on with ([`search`]).
pub(crate) struct Going<'s> {
    /// Its answer so far, whose branches stay as they are.
    pub marched: Marched,
    pub walked: Walked,
    /// Starts the answer holds: an arc may end at one, and none is walked.
    pub held: &'s [Seed],
    /// Those within a branch's bound and off its curve ([`Lacking::within`]).
    pub within: &'s [Seed],
    /// Those of the further seeds shown to be on no branch and on a node's arm: each is walked,
    /// however near the node.
    pub lost: &'s [Point3],
}

/// [`march`], or one gone on with: `seeds` and `nodes` are then the further ones, walked after
/// the arcs already found as a leftover seed is, each passed over where it lies on one of them.
/// With `keep`, also what was walked, to go on from again. `unread` are the balls about crossing
/// nodes that the survey left to them ([`super::loops::LeftOut::unread`], their middles and radii):
/// where an arc leaves the extents in one, no seed was sought.
pub(crate) fn search(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    seeds: &[Seed],
    nodes: &[&Critical],
    along: &[Along<'_>],
    touch: &[TouchEnd],
    tol: f64,
    res: f64,
    aim: Option<Length>,
    gaps: Option<[f64; 2]>,
    swap: bool,
    rule: Rule,
    from: Option<Going<'_>>,
    unread: &[(Point3, f64)],
    keep: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Marched, Option<Walked>), SsiError> {
    let [sa, sb] = surfaces;
    let [ea, eb] = extents;
    let mut m = March::new([sa, sb], [ea, eb], along, tol, res, aim, budget, stop)?;
    m.gaps = gaps;
    m.rule = rule;
    m.touch = touch;
    m.unread = unread.to_vec();
    m.joined_by(|| {
        let known = from.iter().flat_map(|g| g.held.iter().chain(g.within));
        let walked = from
            .iter()
            .flat_map(|g| g.walked.seeds.iter().map(|s| s.uv));
        let new = (seeds.iter().chain(known).map(|s| s.uv)).chain(nodes.iter().map(|c| c.uv));
        new.chain(walked)
    });
    // The pin's torus/cylinder tacnode among the touch ends (row PF5124): its contact is
    // taken from the pin's closed form, not proved, and the spans beside it by the pin's span
    // test (`Owed::TacnodeSpan`; Prove arm pending, so every mode's answer owes it).
    m.tacnode = super::tacnode::Tacnode::of(sa, sb, tol)
        .filter(|t| touch.iter().any(|e| e.point == t.star()));
    if m.tacnode.is_some() {
        m.sampled_owed.push(Owed::TacnodeSpan);
    }
    m.arms = touch.iter().map(|t| touch_end::arms([sa, sb], t)).collect();
    // perf: per crossing-corner touch end, its lobes' first- and second-order terms over
    // pieces of at most 0.01 rad (a Hessian enclosure per held quadrant per piece).
    m.corners = touch
        .iter()
        .map(|t| touch_end::corner_of([sa, sb], t).map(|k| (k, m.touch_cap(t))))
        .collect();
    m.clear = m
        .corners
        .iter()
        .map(|k| {
            k.as_ref()
                .map_or_else(Vec::new, |(k, cap)| k.clear(*cap, m.res))
        })
        .collect();
    let mut runs: Vec<Run> = Vec::new();
    let mut branches: Vec<Branch> = Vec::new();
    let mut grazed = Vec::new();
    let mut fruitless = Vec::new();
    let mut ways = Vec::new();
    let (mut held, mut within): (&[Seed], &[Seed]) = (&[], &[]);
    let mut lost: &[Point3] = &[];
    if let Some(going) = from {
        let (old, walked) = (going.marched, going.walked);
        (branches, grazed, fruitless) = (old.branches, old.grazed, old.fruitless);
        ways = old.ways;
        m.sampled_owed.extend(old.owed);
        m.found_curve_end = old.found_end;
        m.accounted = walked.accounted;
        runs = walked.runs;
        (m.nodes, m.made, m.seeds) = (walked.nodes, walked.made, walked.seeds);
        m.tries = walked.tries;
        (held, within, lost) = (going.held, going.within, going.lost);
    }
    let (old_runs, old_nodes, old_seeds) = (runs.len(), m.nodes.len(), m.seeds.len());
    let first_start = old_seeds + held.len() + within.len();
    let known = held.iter().map(|s| (s, true));
    for (s, walked) in known.chain(within.iter().chain(seeds).map(|s| (s, false))) {
        // A seed within a touch end's reach is the end itself: the curve has no tangent
        // there to march along, and the branches through it arrive from the others
        // ([`March::owns`]).
        // One in the disc of an end whose arms are all answered is on one of those curves.
        let answered = (m.accounted.iter())
            .filter_map(|&k| touch.get(k))
            .any(|t| m.in_disc(t, s.uv, s.point));
        let at_touch = answered || touch.iter().any(|t| m.owns(t, s.uv, s.point));
        // A seed off its extent by rounding (a corner of a torus's two seams) is put on
        // its edge, where the walk from it starts inside (row PF1165).
        let uv = m.clamp(s.uv);
        let st = m.state(uv).ok_or_else(|| stalled(s.point, 0.0))?;
        let rim = m.seed_rim(&st);
        let end = rim.is_some() && m.at_edge(&st);
        m.seeds.push(SeedRec {
            point: s.point,
            uv,
            rim,
            end,
            used: at_touch || walked,
            aside: false,
        });
    }
    let mut by_x: Vec<usize> = (0..m.seeds.len()).collect();
    by_x.sort_by(|&i, &j| {
        let x = |k: usize| m.seeds.get(k).map_or(0.0, |s| s.point.x);
        x(i).total_cmp(&x(j)).then(i.cmp(&j))
    });
    m.by_x = by_x;
    for c in nodes {
        let st = m.state(c.uv).ok_or_else(|| stalled(c.point, 0.0))?;
        let (dirs, least) = null_directions(&st).ok_or_else(|| stalled(c.point, 0.0))?;
        // The surfaces part as `gap + D(x) |x|^2 / 2` about the node, so the curve passes
        // within `sqrt(2 gap / |lambda|)` of it, `lambda` the form's eigenvalue of the
        // other sign: at most the least in size. A gap within the rounding of the points
        // is no gap: an exact crossing, through the node.
        let reach = st.j[0].p.max_dimension().max(st.j[1].p.max_dimension());
        let gap = (st.gap - 64.0 * 16.0 * f64::EPSILON * reach).max(0.0);
        let off = (2.0 * gap / least).sqrt();
        // The named site `Owed::NodeNotCrossing` (row PF2941; Prove arm pending, so Prove
        // takes the sampled arm too and its answer owes the code): the pin's trace has no
        // crossing nodes, only start points, and follows a curve through a near-tangent
        // saddle where the surfaces part as above. Sample arm: a node whose curve passes
        // further off than the pin's widest on-curve reach is not a crossing; its curves are
        // walked from the seeds, through the saddle, as the pin traces them.
        if off.is_finite() && off > PIN_ON_CURVE * m.tol {
            m.sampled_owed.push(Owed::NodeNotCrossing);
            continue;
        }
        // A node within a touch end's reach is that end: no arc leaves it (the curve has
        // no direction to step along there), and the branches through it arrive from the
        // seeds (row PF1102).
        // One on another sheet of a net that comes back there is a second crossing at the same place.
        // Which of the two an arc that ends there belongs to is told by its parameters alone, and no
        // walk is held to that: the pair is left open.
        if touch.iter().any(|t| t.is_beside([sa, sb], c.uv, c.point)) {
            return Err(SsiError::Unresolved {
                at: c.point,
                size: Length::from_mm(tol),
            });
        }
        let at_touch = touch
            .iter()
            .any(|t| (t.point - c.point).length() <= NEAR * t.err);
        m.nodes.push(NodeRec {
            point: c.point,
            uv: c.uv,
            slots: dirs.map(|d| (d, at_touch)),
            err: if off.is_finite() {
                m.tol.max(up(1.01 * off))
            } else {
                f64::INFINITY
            },
            read: false,
        });
    }
    m.tied = m.crossings_by_ends();
    // The nodes made on the way are numbered after the crossing ones.
    let more = m.nodes.len() - old_nodes;
    if more > 0 {
        let moved = |n: usize| if n >= old_nodes { n + more } else { n };
        for c in runs.iter_mut().flat_map(|r| [&mut r.start, &mut r.end]) {
            if let Cut::Node(n) = c {
                *n = moved(*n);
            }
        }
        for b in &mut branches {
            if let Ends::Open { start, end } = &mut b.ends {
                for e in [start, end] {
                    if let End::Node(n) = e {
                        *n = moved(*n);
                    }
                }
            }
        }
    }
    // Arcs from the nodes, slot by slot.
    for n in old_nodes..m.nodes.len() {
        for slot in 0..4 {
            let Some(&(d, used)) = m.nodes.get(n).and_then(|r| r.slots.get(slot)) else {
                continue;
            };
            if used {
                continue;
            }
            m.use_slot(n, slot);
            runs.extend(m.leave_node(n, d, &runs)?);
        }
    }
    // Arcs from the rim, inward; a seed at a grazed corner is a point of the intersection.
    // The seeds on the edge the curve crosses go first, as the pin starts from its boundary
    // points before its interior ones. A seed up to `NEAR` coincidences inside that edge (on a
    // piece's knot line, or where the curve touches another edge) reads as on the rim too, but
    // an arc started from it would end there, short of the edge: it is left to the walks that
    // pass it, or to the last loop, which walks it both ways to the edges (row PF6573).
    let (ends, inside): (Vec<usize>, Vec<usize>) =
        (first_start..m.seeds.len()).partition(|&i| m.seeds.get(i).is_some_and(|s| s.end));
    for i in ends.into_iter().chain(inside) {
        let Some(s) = m.seeds.get(i) else { continue };
        let (Some(rim), false) = (s.rim, s.used) else {
            continue;
        };
        let (point, uv) = (s.point, s.uv);
        let st = m.state(uv).ok_or_else(|| stalled(point, 0.0))?;
        // A start point on a curve already found is not traced (`Owed::TraceOnFoundCurve`'s
        // Sample arm, taken under every rule while its Prove arm is pending; the pin's
        // `is_point_on_curve` test of each start point).
        if m.on_found(&st, &runs)? {
            m.use_seed(i);
            m.sampled_owed.push(Owed::TraceOnFoundCurve);
            continue;
        }
        match m.inward(&st, point)? {
            Way::In(sign) => {
                m.use_seed(i);
                let arcs = m.walk(st, sign, Cut::Rim(rim), Some(i), None, &runs)?;
                if arcs.is_empty() {
                    fruitless.push(point);
                }
                runs.extend(arcs);
            }
            Way::Corner => {
                m.use_seed(i);
                grazed.push(Touch {
                    point,
                    uv: if swap { [uv[1], uv[0]] } else { uv },
                });
            }
            Way::Inside | Way::Along => {}
        }
    }
    // The seeds left: closed loops (or arcs between nodes, marched both ways).
    for i in first_start..m.seeds.len() {
        let Some(s) = m.seeds.get(i) else { continue };
        if s.used {
            continue;
        }
        let (point, uv, s_rim) = (s.point, s.uv, s.rim.is_some());
        m.use_seed(i);
        let st = m.state(uv).ok_or_else(|| stalled(point, 0.0))?;
        if m.on_found(&st, &runs)? {
            m.sampled_owed.push(Owed::TraceOnFoundCurve);
            continue;
        }
        // A seed beside a crossing node that branches have reached, where the surfaces are
        // near tangent, is a point of those branches' ends there (the pin's
        // `reaches_found_curve_end`, #31822, Owed::FoundCurveEnd): no walk leaves it.
        let normals = [st.j[0].normal(), st.j[1].normal()];
        let reached = runs.iter().filter_map(|r: &Run| match r.end {
            Cut::Node(n) => m.node_point(n),
            _ => None,
        });
        // An end is none of what reached a place beside it on another sheet.
        let reached = reached.filter(|p| {
            let at = |t: &TouchEnd| (t.point - *p).length() <= NEAR * t.err;
            !(touch.iter()).any(|t| at(t) && t.is_beside([sa, sb], uv, point))
        });
        if !lost.contains(&point) && reaches_found_end(m.tol, point, normals, reached) {
            // Owed from here on, whatever walk comes to the seed later: it is taken on a chord
            // that may yet be cut back, before any branch is made of it.
            m.found_curve_end = true;
            if let Some(s) = m.seeds.get_mut(i) {
                s.aside = true;
            }
            continue;
        }
        if s_rim && matches!(m.inward(&st, point)?, Way::Along) {
            return Err(stalled(point, 0.0));
        }
        // Both walks are one arc's: the seed itself, and a rim seed the first one met, may be
        // where the second one ends.
        m.met = vec![i];
        let fwd = m.walk(st, 1.0, Cut::Start, Some(i), None, &runs)?;
        if fwd.is_empty() {
            // Dropped at its first step, on a curve already found
            // (`Owed::TraceOnFoundCurve`): the pin's trace from that start point is empty.
            fruitless.push(point);
            continue;
        }
        if fwd.last().is_some_and(|r| r.end == Cut::Start) {
            runs.extend(m.close(fwd));
        } else {
            let bwd = m.walk(st, -1.0, Cut::Start, Some(i), None, &runs)?;
            if bwd.last().is_some_and(|r| r.end == Cut::Start) {
                return Err(stalled(point, 0.0));
            }
            runs.extend(join(bwd, fwd));
        }
    }
    // The arms of the stated ends that no arc has taken: an arc from one such end to another
    // that meets no side of the extents has no seed of its own (row PF9740).
    for t in touch {
        for d in m.arms_to_walk(t) {
            let Some(st) = m.on_arm(t, d)? else { continue };
            // Sampled, as a start's own test is, yet nothing rests on it: the end is held to one
            // curve by each of its four arms ([`March::tie`], [`March::all_by_each`]), so an arm
            // passed over here for another curve's point refuses the answer. No debt is owed.
            if m.on_found(&st, &runs)? {
                continue;
            }
            m.met.clear();
            let point = st.p;
            let fwd = m.walk(st, 1.0, Cut::Start, None, None, &runs)?;
            if fwd.is_empty() {
                continue;
            }
            if fwd.last().is_some_and(|r| r.end == Cut::Start) {
                return Err(stalled(point, 0.0));
            }
            let bwd = m.walk(st, -1.0, Cut::Start, None, None, &runs)?;
            if bwd.last().is_some_and(|r| r.end == Cut::Start) {
                return Err(stalled(point, 0.0));
            }
            runs.extend(join(bwd, fwd));
        }
    }
    if let Err(e) = m.tie(runs.get_mut(old_runs..).unwrap_or_default()) {
        return Err(m.still_owing(e));
    }
    let mut out_nodes: Vec<Node> = m
        .nodes
        .iter()
        .map(|n| Node {
            point: n.point,
            uv: n.uv,
            kind: NodeKind::Crossing,
            owed: n.read.then_some(Owed::NodeArmRead),
        })
        .collect();
    let crossing = out_nodes.len();
    out_nodes.extend(m.made.iter().copied());
    fruitless.append(&mut m.dropped);
    let fresh = runs.split_off(old_runs);
    // perf: the arcs' vertices copied once, only where the caller may go on.
    let walked = keep.then(|| Walked {
        runs: runs.into_iter().chain(fresh.iter().cloned()).collect(),
        nodes: core::mem::take(&mut m.nodes),
        made: m.made.clone(),
        seeds: core::mem::take(&mut m.seeds),
        tries: m.tries,
        accounted: m.accounted.clone(),
    });
    for r in fresh {
        let first = r.verts.first().map(|v| v.p);
        match m.branch(r, crossing, swap).map_err(|e| m.still_owing(e))? {
            Some(b) => branches.push(b),
            // No longer than the resolution: every point of it stands for its start.
            None => fruitless.extend(first),
        }
    }
    for t in m.accounted.iter().filter_map(|&k| m.touch.get(k)) {
        if !m.all_by_each(t, &branches, swap) {
            return Err(SsiError::NodeArms { at: t.point });
        }
    }
    if swap {
        for n in &mut out_nodes {
            n.uv.swap(0, 1);
        }
    }
    let new = m.alone.iter().filter_map(|(k, way)| {
        let t = m.touch.get(*k)?;
        Some((t.point, *way))
    });
    ways.extend(new);
    let marched = Marched {
        branches,
        nodes: out_nodes,
        grazed,
        owed: [
            m.sampled_hairpin.then_some(Owed::KnotRayStrand),
            m.found_curve_end.then_some(Owed::FoundCurveEnd),
        ]
        .into_iter()
        .flatten()
        .chain(m.sampled_owed.iter().copied())
        .min(),
        arm_unread: false,
        found_end: m.found_curve_end,
        by_each: (m.accounted.iter())
            .filter_map(|&k| m.touch.get(k))
            .map(|t| t.point)
            .collect(),
        ways,
        fruitless,
        swapped: swap,
    };
    Ok((marched, walked))
}

/// Whether the points `rim`, from the stated end `t`, where an answer's curves cross the rim of its
/// proved disc, are one by each arm of its touch that leads into the extents, and no more
/// ([`March::one_by_each`]).
pub(super) fn by_each_arm(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    t: &TouchEnd,
    rim: &[AtRim],
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let m = March::new(surfaces, extents, &[], res, res, None, budget, stop)?;
    Ok(t.held > 0.0
        && m.arms_inside(t)
            .is_some_and(|inside| !inside.is_empty() && m.one_by_each(t, &inside, rim)))
}

/// Whether all four arms of the stated end `t` lead into the extents, two curves crossing in its proved
/// disc ([`March::crossed_through`]).
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn crossed_through(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    t: &TouchEnd,
    res: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let m = March::new(surfaces, extents, &[], res, res, None, budget, stop)?;
    Ok(m.crossed_through(t))
}

/// Whether a leftover seed at `point`, with the two surfaces' normals there, has reached one
/// of the crossing nodes `ends` that branches ended at, at the coincidence `tol`: the pin's
/// `reaches_found_curve_end` (#31822) read at the seed. There a near-tangent trace (normals
/// within 1 degree) that passes within `max(10 tol, sqrt(tol (1 + size)))` of a found
/// curve's free end has reached it; `size` is the largest coordinate of the point. A fitted
/// net turns the exact crossing at a saddle junction into two hyperbola branches that miss
/// the node, and the survey's seeds where they cross a seam are then left over beside it,
/// on no arm the march traced: the pin's trace from such a point is on the junction it
/// has already found. Sampled: nothing proves the seed's curve is an arm already traced
/// (`Owed::FoundCurveEnd`, pending).
pub(super) fn reaches_found_end(
    tol: f64,
    point: Point3,
    normals: [Option<Vec3>; 2],
    ends: impl IntoIterator<Item = Point3>,
) -> bool {
    let [Some(na), Some(nb)] = normals else {
        return false;
    };
    if !na.is_parallel_to(nb, 1.0_f64.to_radians()) {
        return false;
    }
    let reach = (10.0 * tol).max((tol * (1.0 + point.max_dimension())).sqrt());
    ends.into_iter().any(|e| (e - point).length() < reach)
}

/// A tenth of the size of the extents' images (sampled), the longest step.
fn longest(sides: &[Side<'_>; 2]) -> f64 {
    let mut hull = Hull3d::EMPTY;
    for sd in sides {
        for i in 0..=4 {
            for j in 0..=4 {
                let (fu, fv) = (f64::from(i) / 4.0, f64::from(j) / 4.0);
                let uv = Point2::new(
                    sd.e.x_min() + (sd.e.x_max() - sd.e.x_min()) * fu,
                    sd.e.y_min() + (sd.e.y_max() - sd.e.y_min()) * fv,
                );
                hull.add(sd.s.point(uv));
            }
        }
    }
    let d = hull.finish().map_or(0.0, |b| b.max_length());
    if d.is_finite() && d > 0.0 {
        d / LONGEST
    } else {
        1.0
    }
}

/// The two branches that cross where two surfaces are tangent ([`branches`]).
#[derive(Clone, Copy, Debug)]
struct Branches {
    /// Each branch's direction, unit.
    dirs: [Vec3; 2],
    /// The least eigenvalue, in size, of the difference of the second fundamental forms.
    least: f64,
    /// How far the difference is known: the rounding of the two forms it is taken of, and
    /// what the angle between the surfaces' normals makes of them.
    noise: f64,
    /// How far each direction is known at that `noise`, in radians.
    off: f64,
}

/// The four directions two branches leave a node along ([`branches`]), each both ways, and the
/// least eigenvalue of the form in size.
fn null_directions(st: &State) -> Option<([Vec3; 4], f64)> {
    let b = branches(st)?;
    let [d1, d2] = b.dirs;
    Some(([d1, -d1, d2, -d2], b.least))
}

/// The null direction nearest `d` at the touch `st`, the one a section arriving along `d` crosses
/// there by; `d` where the touch has none.
fn across_touch(st: &State, d: Vec3) -> Vec3 {
    null_directions(st)
        .and_then(|(dirs, _)| {
            dirs.into_iter()
                .filter(|w| w.dot(d) > 0.0)
                .max_by(|x, y| x.dot(d).total_cmp(&y.dot(d)))
        })
        .unwrap_or(d)
}

/// One of the four arms of a touch end ([`arms_of`]).
#[derive(Clone, Debug)]
pub(crate) struct ArmSight {
    /// The unit direction it leaves along.
    pub(super) way: Vec3,
    /// Proved out of an extent within the end's own reach ([`way_out`]).
    gone: bool,
    /// Whether it runs into both extents: from each side the end is not already clear of by its own
    /// reach (`NEAR` times its error), it turns in by enough to be past that reach at a touch's
    /// ([`node_reach`]), over which it bends by no more than about the coincidence. A guard, no proof
    /// of the whole curve between. An arm along a side is not told.
    pub(super) inward: bool,
    /// Meetings of the surfaces found on it inside both extents.
    pub(super) places: Vec<ArmPlace>,
}

/// A meeting of the two surfaces on an arm of a touch end.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ArmPlace {
    pub(super) point: Point3,
    pub(super) uv: [Point2; 2],
    /// Where the march takes a leftover seed for the end's own ([`reaches_found_end`]).
    beside: bool,
}

/// What an answer lacks of a touch end's arms ([`Marched::unmet`]): nothing where each arm is
/// held as far as it was read, or proved to leave at once.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Unmet {
    /// A meeting of the surfaces inside both extents and on no branch, one an arm.
    pub lost: Vec<(Point3, [Point2; 2])>,
    /// A place on an arm is the end's own by [`reaches_found_end`] alone: its distance to the
    /// branches decides nothing.
    pub beside: bool,
    /// An arm is not accounted for: no branch leaves along it, it is not proved to leave the
    /// extents and no place was found on it; or a place's distance to the branches decides
    /// nothing.
    pub unread: bool,
    /// An arm that runs into both extents ([`ArmSight::inward`]) has no curve of its own
    /// ([`Marched::one_each`]): the answer has lost it.
    pub short: bool,
}

/// The most places sought on an arm, each twice as far out as the one before ([`arms_of`]).
const ARM_PLACES: usize = 12;

/// The four arms of touch end `t` ([`null_directions`]): each proved to leave an extent at once,
/// or with the meetings of the surfaces found on it inside both. The places are solved, from
/// twice the seeds' distance ([`NEAR`]) out, each on the plane across the arm: an arm at a
/// slight angle to a side the end lies on is inside as surely as a steep one, only by less.
/// `None` where the end has no such directions; a corner of both nets has its own arms.
pub(crate) fn arms_of(
    surfaces: [&Surface; 2],
    extents: [&Extent2d; 2],
    t: &TouchEnd,
    tol: f64,
) -> Option<Vec<ArmSight>> {
    if !touch_end::arms(surfaces, t).is_empty() {
        return Some(Vec::new());
    }
    let [a, b] = surfaces;
    let [ae, be] = extents;
    let near = NEAR * t.err;
    // A point past the extent's middle is read from below, so that one on its side is read
    // from inside it.
    let eval = |uv: [Point2; 2]| {
        let of = |s: &Surface, e: &Extent2d, p: Point2| {
            let side = |x: f64, lo: f64, hi: f64| {
                if x > 0.5 * (lo + hi) {
                    Approach::Below
                } else {
                    Approach::Above
                }
            };
            let sides = [
                side(p.x, e.x_min(), e.x_max()),
                side(p.y, e.y_min(), e.y_max()),
            ];
            Eval::of(s, p, sides)
        };
        let [ua, ub] = uv;
        Some(State::new(uv, &[of(a, ae, ua)?, of(b, be, ub)?]))
    };
    let st = eval(t.uv)?;
    let (dirs, _) = null_directions(&st)?;
    let told = branches(&st).filter(|b| b.least > b.noise);
    let touch = node_reach(tol, t.point.max_dimension()).1;
    // No certificate is made here: the NURBS forms are not built.
    let side = |s, e: &Extent2d| Side {
        s,
        n: None,
        gap: 0.0,
        apart: None,
        exact: true,
        above: None,
        torn: Vec::new(),
        strips: Vec::new(),
        past: Vec::new(),
        e: *e,
        seam: [seam(s, e, 0, tol), seam(s, e, 1, tol)],
        around: OnceCell::new(),
    };
    let sides = [side(a, ae), side(b, be)];
    let longest = longest(&sides);
    // How far inside the side `(axis, upper)` of extent `k` a state is, in the parameter, and the
    // speed there; `None` at a seam, which is no side.
    let rooms = |st: &State| {
        let mut out: Vec<(usize, usize, f64, f64, f64)> = Vec::new();
        for (k, (sd, j)) in sides.iter().zip(&st.j).enumerate() {
            for axis in 0..2 {
                if sd.seam.get(axis).copied().unwrap_or(false) {
                    continue;
                }
                let x = coord(&st.uv, k, axis);
                let speed = if axis == 0 { j.su } else { j.sv }.length();
                out.push((k, axis, -1.0, x - sd.lo(axis), speed));
                out.push((k, axis, 1.0, sd.hi(axis) - x, speed));
            }
        }
        out
    };
    let at_end = rooms(&st);
    let arm = |way: Vec3| {
        let gone = at_end.iter().any(|&(k, axis, sign, room, speed)| {
            let edge = Edge {
                k,
                axis,
                sign,
                room: up(room),
                clear: up(NEAR * tol / speed),
            };
            speed > 0.0
                && room * speed <= near
                && way_out(surfaces, &st, way, &edge, Start::Node, [near, longest]).unwrap_or(false)
        });
        let inward = told.as_ref().is_some_and(|b| {
            at_end.iter().all(|&(k, axis, sign, room, speed)| {
                let velocity = st.j.get(k).and_then(|j| j.velocity(way));
                velocity.is_some_and(|v| {
                    let rate = if axis == 0 { v.x } else { v.y };
                    let turn = -sign * rate * speed;
                    let from = room * speed;
                    from > near + touch || from.min(0.0) + (turn - b.off) * touch > near
                })
            })
        });
        let mut places = Vec::new();
        let mut far = 2.0 * near;
        for _ in 0..if gone { 0 } else { ARM_PLACES } {
            if far > longest {
                break;
            }
            let Some(at) = place(&eval, &st, way, far, tol) else {
                far *= 2.0;
                continue;
            };
            let rooms = rooms(&at);
            // Steeply out: farther out is not sought. No proof that nothing of it is inside.
            if rooms
                .iter()
                .any(|(.., room, speed)| room * speed < -0.25 * far)
            {
                break;
            }
            if rooms
                .iter()
                .all(|(.., room, speed)| room * speed >= 2.0 * tol)
            {
                let mut uv = at.uv;
                for (p, sd) in uv.iter_mut().zip(&sides) {
                    *p = sd.wrapped(*p);
                }
                let normals = [at.j[0].normal(), at.j[1].normal()];
                places.push(ArmPlace {
                    point: at.p,
                    uv,
                    beside: reaches_found_end(tol, at.p, normals, [t.point]),
                });
            }
            far *= 2.0;
        }
        ArmSight {
            way,
            gone,
            inward,
            places,
        }
    };
    Some(dirs.map(arm).into_iter().collect())
}

/// The meeting of the two surfaces on the plane across `way` that lies `far` along it from the
/// node `st`, by Newton from the arm's tangent; `None` where it does not settle within a quarter
/// of that way of it.
fn place(
    eval: &impl Fn([Point2; 2]) -> Option<State>,
    st: &State,
    way: Vec3,
    far: f64,
    tol: f64,
) -> Option<State> {
    let [ja, jb] = st.j;
    let [ua, ub] = st.uv;
    let to = st.p + way * far;
    let mut at = eval([ua + ja.velocity(way)? * far, ub + jb.velocity(way)? * far])?;
    let mut last = f64::INFINITY;
    for _ in 0..16 {
        let [ja, jb] = at.j;
        let gap = ja.p - jb.p;
        let off = (at.p - to).dot(way);
        let row = |x: fn(Vec3) -> f64| [x(ja.su), x(ja.sv), -x(jb.su), -x(jb.sv), -x(gap)];
        let half = |v: Vec3| 0.5 * v.dot(way);
        let [du, dv, ds, dt] = solve4([
            row(|v| v.x),
            row(|v| v.y),
            row(|v| v.z),
            [half(ja.su), half(ja.sv), half(jb.su), half(jb.sv), -off],
        ])?;
        let step = (ja.su * du + ja.sv * dv).length();
        if step >= 0.5 * last {
            break;
        }
        last = step;
        let [pa, pb] = at.uv;
        at = eval([
            Point2::new(pa.x + du, pa.y + dv),
            Point2::new(pb.x + ds, pb.y + dt),
        ])?;
    }
    let settled = last <= 1e-3 * far && at.gap <= 1e-3 * tol;
    (settled && (at.p - to).length() <= 0.25 * far).then_some(at)
}

/// The branches through a node: the null directions of the difference of the surfaces' second
/// fundamental forms (both along `n_A`) in the common tangent plane; `None` where it has none
/// (it is not indefinite as computed; [`Branches::noise`] says how far that is known).
fn branches(st: &State) -> Option<Branches> {
    let [ja, jb] = st.j;
    let n = ja.normal()?;
    let e1 = ja.su.normalized().map(Vec3::from)?;
    let e2 = n.cross(e1);
    let form = |j: &Eval, w: Vec3| -> Option<f64> { Some(n.dot(j.second(j.velocity(w)?))) };
    let w = (e1 + e2) * core::f64::consts::FRAC_1_SQRT_2;
    let (a1, a2, a12) = (form(&ja, e1)?, form(&ja, e2)?, form(&ja, w)?);
    let (b1, b2, b12) = (form(&jb, e1)?, form(&jb, e2)?, form(&jb, w)?);
    // D(x e1 + y e2) = a x^2 + 2 b x y + c y^2; D(w) = (a + 2 b + c) / 2. Read over its
    // largest coefficient, so that no square leaves the range of the numbers.
    let a = a1 - b1;
    let c = a2 - b2;
    let b = (a12 - b12) - 0.5 * (a + c);
    let size = a.abs().max(b.abs()).max(c.abs());
    if !(size > 0.0 && size.is_finite()) {
        return None;
    }
    let (a, b, c) = (a / size, b / size, c / size);
    let disc = b * b - a * c;
    if disc.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let r = disc.sqrt();
    // The eigenvalues' product is `-disc`: the least in size is `disc` over the greatest.
    let least = size * disc / (0.5 * (a + c).abs() + (0.25 * (a - c) * (a - c) + b * b).sqrt());
    // The roots `(x, y)` are `(q, a)` and `(c, q)`, by the stable pair: `q` is not 0 (it is at
    // least `r` in size), so neither vanishes, whichever of `a` and `c` do. Each is turned to
    // the side of the axis across the larger of `a` and `c`.
    let q = -(b + b.signum() * r);
    let dir = |x: f64, y: f64| (e1 * x + e2 * y).normalized().map(Vec3::from);
    let dirs = if a.abs() >= c.abs() {
        [dir(q * a.signum(), a.abs())?, dir(c * q.signum(), q.abs())?]
    } else {
        [dir(c.abs(), q * c.signum())?, dir(q.abs(), a * q.signum())?]
    };
    if !dirs.iter().all(|d| d.is_finite()) {
        return None;
    }
    // Each form is the normal part of a second derivative, tangential part and all: it is
    // rounded at the size of the whole, and read along `n_A` where B's own normal stands off
    // it by the sine of their angle.
    let nb = jb.normal()?;
    let whole = |j: &Eval, w: Vec3| -> Option<f64> { Some(j.second_size(j.velocity(w)?)) };
    let mut forms: f64 = 0.0;
    for j in [&ja, &jb] {
        for t in [e1, e2, w] {
            forms = forms.max(whole(j, t)?);
        }
    }
    let noise = (64.0 * f64::EPSILON + n.cross(nb).length()) * forms;
    // The form turns through its null direction at the rate `2 r size` per radian.
    let off = noise / (2.0 * r * size);
    Some(Branches {
        dirs,
        least,
        noise,
        off,
    })
}

/// The unit directions of the two branches that cross where the surfaces `s` are tangent, at
/// their parameters `uv` ([`branches`]), each surface read from the pieces `sides` names. `None`
/// where the relative form is not indefinite beyond what the two forms it is the difference of
/// are known to, or a surface has no second-order jet there.
pub(crate) fn node_branches(
    s: [&Surface; 2],
    uv: [Point2; 2],
    sides: [[Approach; 2]; 2],
) -> Option<[Vec3; 2]> {
    let j = [
        Eval::of(s[0], uv[0], sides[0])?,
        Eval::of(s[1], uv[1], sides[1])?,
    ];
    let b = branches(&State::new(uv, &j))?;
    (b.least > b.noise).then_some(b.dirs)
}

/// A march both ways from one seed, as runs in one direction: `bwd` reversed, then `fwd`,
/// the two joined at the seed.
fn join(bwd: Vec<Run>, fwd: Vec<Run>) -> Vec<Run> {
    let mut out: Vec<Run> = bwd
        .into_iter()
        .rev()
        .map(|r| {
            let verts = r.verts.into_iter().rev().map(Vert::reversed).collect();
            Run {
                verts,
                start: r.end,
                end: r.start,
            }
        })
        .collect();
    let mut fwd = fwd.into_iter();
    if let (Some(last), Some(f0)) = (out.last_mut(), fwd.next()) {
        last.verts.extend(f0.verts.into_iter().skip(1));
        last.end = f0.end;
    }
    out.extend(fwd);
    out
}

impl March<'_, '_> {
    /// The vertex at point `i` of `pts` ([`through`]) and its frame, solved onto both
    /// surfaces: an end of an open arc as traced, any other point on the plane across the
    /// points' chord there. Oriented along the
    /// points; `None` where the corrector fails or moves the point more than eight times the
    /// coincidence.
    fn through_vert(
        &mut self,
        pts: &[([Point2; 2], Point3)],
        i: usize,
        closed: bool,
    ) -> Result<Option<(Vert, Frame)>, SsiError> {
        self.budget.charge(1)?;
        self.stop.check()?;
        let n = pts.len();
        let Some(&(uv, p)) = pts.get(i) else {
            return Ok(None);
        };
        // Neighbours: a loop's first point follows its last but one.
        let prev = match i.checked_sub(1) {
            Some(j) => pts.get(j),
            None if closed => n.checked_sub(2).and_then(|j| pts.get(j)),
            None => None,
        };
        let next = pts.get(i + 1);
        let dir = match (prev, next) {
            (Some(a), Some(b)) => b.1 - a.1,
            (None, Some(b)) => b.1 - p,
            (Some(a), None) => p - a.1,
            (None, None) => return Ok(None),
        };
        let Some(st) = self.state(uv) else {
            return Ok(None);
        };
        // An open run's end on the rim is the traced rim point itself, as the cubic keeps it:
        // the edges and vertices it meets were placed there. One on a periodic seam is solved
        // on the seam line (PF1528): the trace cuts there on its chord, off both surfaces by
        // up to the chord's sag, and no span ending at that point proves once it is shorter
        // than the resolution. Inside, the point is solved again on a plane across the
        // neighbour chord.
        let end = !closed && (i == 0 || i + 1 == n);
        let st = if let Some(fix) = end.then(|| self.on_seam(&uv)).flatten() {
            let Corr::Done(st) = self.correct(uv, fix) else {
                return Ok(None);
            };
            st
        } else if end {
            Box::new(State { p, ..st })
        } else {
            let Some(d) = dir.normalized() else {
                return Ok(None);
            };
            let fix = Fix::Plane {
                x0: p,
                n: Vec3::from(d),
            };
            let Corr::Done(st) = self.correct(uv, fix) else {
                return Ok(None);
            };
            st
        };
        if (st.p - p).length() > THROUGH_MOVE * self.tol {
            return Ok(None);
        }
        let Some(fr) = frame(&st) else {
            return Ok(None);
        };
        let sign = if fr.t.dot(dir) >= 0.0 { 1.0 } else { -1.0 };
        Ok(Some((Self::vert(&st, &fr, sign), fr)))
    }

    /// The seam line `uv` lies on, as the fix that solves a point on it: an extent edge of a
    /// side whose two edges on that axis are one curve of points.
    fn on_seam(&self, uv: &[Point2; 2]) -> Option<Fix> {
        (0..2).find_map(|k| {
            let sd = self.side(k);
            (0..2).find_map(|axis| {
                let x = coord(uv, k, axis);
                let on = x == sd.lo(axis) || x == sd.hi(axis);
                (on && sd.seam.get(axis).copied().unwrap_or(false)).then_some(Fix::Edge {
                    k,
                    axis,
                    at: x,
                })
            })
        })
    }

    /// The vertices [`through`] puts between the kept vertices `a` and `b`, in order: none
    /// where the Hermite arc between them is within [`FIT`] of the coincidence of the curve at
    /// its thirds (the points solved onto both surfaces on the planes across the arc there,
    /// from the uvs as far between theirs: an arc's error from its end tangents' lengths
    /// peaks near them, from the curve's bending at its middle, which they straddle), else
    /// those two points and the vertices each third needs in turn. A third is not cut again
    /// where its arc is no nearer the curve than the whole one's was (the miss is then not the
    /// arc's to mend: cutting in three takes an arc's error to about an eightieth), nor a span
    /// no longer than the resolution; the certificate bounds each either way. A third that
    /// will not solve leaves its span uncut, as the step bound sized it: the measure only
    /// adds vertices, and a span it cannot read is proved as it stands (a refusal here sent
    /// the branch to the field path's dense fallback, bulge 48.05 and 2708 #3). A third cut in
    /// is oriented along the arc there.
    fn through_thirds(
        &mut self,
        a: Vert,
        b: Vert,
        before: f64,
    ) -> Result<Option<Vec<Vert>>, SsiError> {
        if (b.p - a.p).length() <= self.res {
            return Ok(Some(Vec::new()));
        }
        let arc = Hermite::new(a.p, a.t, b.p, b.t);
        let mut solved = [None, None];
        let mut off = 0.0_f64;
        for (k, s) in [1.0 / 3.0, 2.0 / 3.0].into_iter().enumerate() {
            self.budget.charge(1)?;
            self.stop.check()?;
            let x0 = arc.point(s);
            let Some(d) = arc.derivs(s).0.normalized() else {
                return Ok(Some(Vec::new()));
            };
            let [aa, ab] = a.uv;
            let [ba, bb] = b.uv;
            let guess = [aa + (ba - aa) * s, ab + (bb - ab) * s];
            let fix = Fix::Plane {
                x0,
                n: Vec3::from(d),
            };
            // Measured solved to the share of the coincidence it is measured against, on its
            // plane and onto both surfaces, so the corrector's own stop does not read as the
            // arc's error.
            let Corr::Done(st) = self.correct_to(guess, fix, FIT * self.tol, FIT * self.tol) else {
                return Ok(Some(Vec::new()));
            };
            off = off.max((st.p - x0).length());
            if let Some(v) = solved.get_mut(k) {
                *v = Some((st.uv, fix, Vec3::from(d)));
            }
        }
        if off <= FIT * self.tol || off >= before {
            return Ok(Some(Vec::new()));
        }
        // The two thirds are cut in: each is placed onto both surfaces to rounding, as the
        // traced points the march keeps are, a few Newton steps on from its measured point
        // (only here, not for a span left uncut). A vertex cut in here is the curve's own
        // point, and a curve on a plane stays on it to rounding (one solved only to the share
        // stood off it by up to 4e-11, past the exact pcurve test, and its edge's gap search
        // then ran out of work, pf87 edge 12).
        let mut at = [a; 2];
        for (v, third) in at.iter_mut().zip(solved) {
            let Some((uv, fix, along)) = third else {
                return Ok(Some(Vec::new()));
            };
            let Corr::Done(st) = self.correct_to(uv, fix, FIT * self.tol, 0.0) else {
                return Ok(Some(Vec::new()));
            };
            let Some(fr) = frame(&st) else {
                return Ok(Some(Vec::new()));
            };
            // Oriented along the arc at its third, the normal of the plane it was solved on,
            // not along `a`'s tangent: where the curve turns past a right angle between `a`
            // and the third, `a`'s tangent read it backwards, and the arc from it then looped
            // back onto `a`, so each cut put a third at `a` again and the span was cut down
            // to rounding (a cut ball shelled, pf44: 1734 vertices on one branch, spans down
            // to 7e-12, against 330 so oriented; the shell's check then ran for hours).
            let sign = if fr.t.dot(along) >= 0.0 { 1.0 } else { -1.0 };
            *v = Self::vert(&st, &fr, sign);
        }
        let [p, q] = at;
        let mut out = Vec::new();
        for (x, y, last) in [(a, p, Some(p)), (p, q, Some(q)), (q, b, None)] {
            let Some(between) = self.through_thirds(x, y, off)? else {
                return Ok(None);
            };
            out.extend(between);
            out.extend(last);
        }
        Ok(Some(out))
    }

    /// The point of node `n` in [`Cut::Node`]'s numbering: the crossing nodes, then the
    /// made ones.
    fn node_point(&self, n: usize) -> Option<Point3> {
        match self.nodes.get(n) {
            Some(r) => Some(r.point),
            None => self.made.get(n - self.nodes.len()).map(|r| r.point),
        }
    }

    fn side(&self, k: usize) -> &Side<'_> {
        let [a, b] = &self.sides;
        if k == 0 { a } else { b }
    }

    fn state(&self, uv: [Point2; 2]) -> Option<State> {
        let [ua, ub] = uv;
        let ja = self.side(0).eval(ua)?;
        let jb = self.side(1).eval(ub)?;
        Some(State::new(uv, &[ja, jb]))
    }

    fn use_seed(&mut self, i: usize) {
        if let Some(s) = self.seeds.get_mut(i) {
            s.used = true;
            s.aside = false;
        }
    }

    fn use_slot(&mut self, n: usize, slot: usize) {
        if let Some(s) = self.nodes.get_mut(n).and_then(|r| r.slots.get_mut(slot)) {
            s.1 = true;
        }
    }

    /// The uv distance on surface `k` along `axis` that is `tol` in 3D at `st`.
    fn uv_tol(&self, st: &State, k: usize, axis: usize) -> f64 {
        let [ja, jb] = &st.j;
        let j = if k == 0 { ja } else { jb };
        let d = if axis == 0 { j.su } else { j.sv };
        let len = d.length();
        if len > 0.0 {
            NEAR * self.tol / len
        } else {
            0.0
        }
    }

    /// Whether `st` is on surface `k`'s extent edge across `axis` (not a seam).
    fn on_edge(&self, st: &State, k: usize, axis: usize) -> Option<bool> {
        let sd = self.side(k);
        if sd.seam.get(axis).copied().unwrap_or(false) {
            return None;
        }
        let x = coord(&st.uv, k, axis);
        let e = self.uv_tol(st, k, axis);
        if (x - sd.lo(axis)).abs() <= e {
            Some(true)
        } else if (sd.hi(axis) - x).abs() <= e {
            Some(false)
        } else {
            None
        }
    }

    /// Whether `st` is on an extent's edge the curve crosses there ([`Self::crossed_edge`]) to
    /// the edge's rounding, where the survey's seeds on a patch's side are solved
    /// ([`Self::on_edge`] reads one within [`NEAR`] coincidences). An edge the curve only
    /// touches there is no end of it.
    fn at_edge(&self, st: &State) -> bool {
        (0..2)
            .flat_map(|k| (0..2).map(move |axis| (k, axis)))
            .any(|(k, axis)| {
                let (sd, x) = (self.side(k), coord(&st.uv, k, axis));
                let round = gamma(4) * sd.lo(axis).abs().max(sd.hi(axis).abs());
                self.crossed_edge(st, k, axis).is_some_and(|low| {
                    (x - if low { sd.lo(axis) } else { sd.hi(axis) }).abs() <= round
                })
            })
    }

    /// Which rims `st` is on.
    fn rim_of(&self, st: &State) -> Option<Rim> {
        let on = |k| (0..2).any(|axis| self.on_edge(st, k, axis).is_some());
        match (on(0), on(1)) {
            (true, true) => Some(Rim::Both),
            (true, false) => Some(Rim::A),
            (false, true) => Some(Rim::B),
            (false, false) => None,
        }
    }

    /// Which rims the seed at `st` is on: those within [`NEAR`] coincidences
    /// ([`Self::on_edge`]) that the curve crosses there, not one it only touches
    /// ([`Self::touches`]).
    fn seed_rim(&self, st: &State) -> Option<Rim> {
        let on = |k| (0..2).any(|axis| self.crossed_edge(st, k, axis).is_some());
        match (on(0), on(1)) {
            (true, true) => Some(Rim::Both),
            (true, false) => Some(Rim::A),
            (false, true) => Some(Rim::B),
            (false, false) => None,
        }
    }

    /// Whether `st`, an exit across surface `k`'s `axis`, is also on another extent edge the
    /// curve only touches there ([`Self::touches`]): a corner the curve leaves by grazing one
    /// rim and crossing the other.
    fn touched_corner(&self, st: &State, k: usize, axis: usize) -> bool {
        (0..2)
            .flat_map(|j| (0..2).map(move |ax| (j, ax)))
            .filter(|&e| e != (k, axis))
            .any(|(j, ax)| {
                self.on_edge(st, j, ax)
                    .is_some_and(|low| self.touches(st, j, ax, low))
            })
    }

    /// [`Self::on_edge`], for an edge the curve crosses at `st`: `None` also where it only
    /// touches it ([`Self::touches`]).
    fn crossed_edge(&self, st: &State, k: usize, axis: usize) -> Option<bool> {
        let low = self.on_edge(st, k, axis)?;
        (!self.touches(st, k, axis, low)).then_some(low)
    }

    /// Whether the curve through `st` only touches surface `k`'s extent edge across `axis`
    /// (low or high) rather than crossing it: to second order (its uv velocity and
    /// acceleration, [`uv_accel`]) it turns back into the extent and goes past the edge by
    /// no more than the [`NEAR`] coincidences a seed is taken as on it within
    /// ([`Self::uv_tol`]). Such an edge is a tangent contact (row PF1545: a crease ending
    /// where its round's rail crosses a sharp edge runs along that edge there, so it meets
    /// it in a touch at the corner and lies within the coincidence of it for a long way
    /// before): the curve leaves the extent elsewhere, and a seed beside the contact is
    /// inside, not on the rim. Where the curve has no frame there is no second order, and
    /// the edge is taken as crossed, as before.
    fn touches(&self, st: &State, k: usize, axis: usize, low: bool) -> bool {
        let Some(fr) = frame(st) else {
            return false;
        };
        let (Some(v), Some(acc)) = (fr.vel.get(k), uv_accel(st, &fr)) else {
            return false;
        };
        let Some(a) = acc.get(k) else {
            return false;
        };
        let into = |w: &Vec2| {
            let x = if axis == 0 { w.x } else { w.y };
            if low { x } else { -x }
        };
        let (c, a) = (into(v), into(a));
        if a.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return false;
        }
        let sd = self.side(k);
        let x = coord(&st.uv, k, axis);
        let depth = if low {
            x - sd.lo(axis)
        } else {
            sd.hi(axis) - x
        };
        // the depth at the curve's turn, `depth + c s + a s^2 / 2` least at `s = -c / a`
        let least = depth - c * c / (2.0 * a);
        least >= -self.uv_tol(st, k, axis)
    }

    /// The sign of `n_A x n_B` that enters every extent the rim seed at `st` is on;
    /// [`Way::Corner`] when it enters one and leaves another (the curve only grazes a corner:
    /// the seed is its one point within the extents, row PF1073).
    ///
    /// An edge within the seeds' reach may lie ahead of the seed rather than at it: where a
    /// branch crosses from one rim to another in less than that reach, the way in is the one
    /// that runs on for more than the coincidence before any edge. A shorter run is the
    /// grazed corner: its two ends are one seed (`Seed::same_as`). Where the curve runs on that
    /// far both ways the seed is no end ([`Way::Inside`], row PF6573).
    ///
    /// That the seed is within the coincidence of each end does not put the ends within it of each
    /// other: a corner is grazed only where the ways to both together are no longer. Else the
    /// seed is between two ends that are two points, and the walks go to both.
    ///
    /// The depth over the speed at the seed only proposes which edges are that near: a patch may
    /// run faster in its parameter toward the edge than at the seed. An edge ends a side only
    /// where the way to it is proved within the coincidence ([`Self::leaves_within`]). Where it
    /// is not, the side counts as running on, and the seed is walked that way as well.
    fn inward(&self, st: &State, at: Point3) -> Result<Way, SsiError> {
        let fr = frame(st).ok_or_else(|| stalled(at, 0.0))?;
        // How far at most the curve goes along each sign before it leaves the extents, where that
        // is proved within the coincidence.
        let (mut plus, mut minus): (Option<f64>, Option<f64>) = (None, None);
        let [va, vb] = fr.vel;
        for (k, v) in [(0, va), (1, vb)] {
            let sd = self.side(k);
            for axis in 0..2 {
                // An edge the curve only touches bounds neither way: it stays inside on both.
                let Some(low) = self.crossed_edge(st, k, axis) else {
                    continue;
                };
                let c = if axis == 0 { v.x } else { v.y };
                let c = if low { c } else { -c };
                let x = coord(&st.uv, k, axis);
                let depth = if low {
                    x - sd.lo(axis)
                } else {
                    sd.hi(axis) - x
                };
                // Along the edge within the rounding of the velocity: tangent to the rim when
                // on it. A seed inside the extent, within the seeds' reach of an edge it runs
                // along, does not leave by that edge either way (row PF1813: a crossing a
                // zone and a half beside a piece's straight side): it bounds neither.
                if c.abs() <= 1e-9 * (v.x.abs() + v.y.abs()) {
                    // perf: such a seed is now traced where it stalled (row PF1813): +25% on
                    // the poking-void NURBS twins in scx-check, same findings.
                    if depth > 0.0 {
                        continue;
                    }
                    return Ok(Way::Along);
                }
                let least = if c > 0.0 { &mut minus } else { &mut plus };
                let way = self.leaves_within(st, &fr, (k, axis), low, depth / c.abs());
                *least = match (*least, way) {
                    (Some(a), Some(b)) => Some(a.min(b)),
                    (a, b) => a.or(b),
                };
            }
        }
        Ok(match (plus, minus) {
            (None, Some(_)) => Way::In(1.0),
            (Some(_), None) => Way::In(-1.0),
            (Some(a), Some(b)) if crate::one_place(up(a + b), self.tol) => Way::Corner,
            (Some(_), Some(_)) | (None, None) => Way::Inside,
        })
    }

    /// The most the curve through `st` goes before it leaves the extents, on its way to surface
    /// `k`'s edge across `axis` (low or high), which the speed at `st` puts `run` along it: `None`
    /// where it is not proved to within the coincidence. On the edge, or past it, there is no way
    /// left to go.
    ///
    /// The proof takes a length `l` of twice `run`, at most the coincidence, and the uv box of
    /// what the curve may pass in it, cut at the extents. Along the curve the parameters go as
    /// `S_v (S_u . N_B) - S_u (S_v . N_B) = N_A x N_B` says (and the like on `B`), for the
    /// normals `N = S_u x S_v` not normalized: their first partials enclosed over the box, with
    /// every knot span it meets, bound each parameter's rate per length. Where no parameter can
    /// get out of the box's other sides in `l`, and the one across the edge falls at least as
    /// fast as takes it there in `l`, the curve is past the edge, or out by another, by then.
    /// The curve is the nets' own through the seed's two parameters.
    ///
    /// perf: one enclosure of each surface's first partials per seed off its edge that reads
    /// within the coincidence of it; none for the survey's seeds on the edge itself.
    fn leaves_within(
        &self,
        st: &State,
        fr: &Frame,
        (k, axis): (usize, usize),
        low: bool,
        run: f64,
    ) -> Option<f64> {
        if run <= 0.0 {
            return Some(0.0);
        }
        if run.partial_cmp(&self.tol) != Some(core::cmp::Ordering::Less) {
            return None;
        }
        let l = (2.0 * run).min(self.tol);
        // The box, each side cut at the extent and the one across the edge from it to `st`.
        let mut bx = [[Ivl::whole(); 2]; 2];
        for (j, (b, (e, v))) in bx.iter_mut().zip(st.j.iter().zip(fr.vel)).enumerate() {
            let sd = self.side(j);
            for (ax, (i, (s, v))) in b.iter_mut().zip([(e.su, v.x), (e.sv, v.y)]).enumerate() {
                let x = coord(&st.uv, j, ax);
                let (lo, hi) = (sd.lo(ax), sd.hi(ax));
                let r = 2.0 * l * (v.abs() + 1.0 / s.length());
                *i = if (j, ax) == (k, axis) {
                    if low {
                        Ivl::new(lo, x)
                    } else {
                        Ivl::new(x, hi)
                    }
                } else if sd.seam.get(ax).copied().unwrap_or(false) && (x - r < lo || x + r > hi) {
                    // The curve goes on across a seam: no side to cut at.
                    return None;
                } else {
                    Ivl::new((x - r).max(lo).min(x), (x + r).min(hi).max(x))
                };
            }
        }
        let (rates, speed) = self.rates_over(bx)?;
        // No parameter leaves the box in `l` but across the edge or out of the extents.
        let speed_least = speed.lo;
        if speed_least.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return None;
        }
        for (j, (b, w)) in bx.iter().zip(&rates).enumerate() {
            let sd = self.side(j);
            for (ax, (i, w)) in b.iter().zip(w).enumerate() {
                if (j, ax) == (k, axis) {
                    continue;
                }
                let x = iv(coord(&st.uv, j, ax));
                let far = up(up(w.mag() / speed_least) * l);
                let holds = |room: Ivl, cut: bool| cut || far <= room.lo;
                if !holds(x - iv(i.lo), i.lo <= sd.lo(ax))
                    || !holds(iv(i.hi) - x, i.hi >= sd.hi(ax))
                {
                    return None;
                }
            }
        }
        let w = rates.get(k)?.get(axis)?;
        let depth = bx
            .get(k)
            .and_then(|b| b.get(axis))
            .map_or(f64::INFINITY, |i| (iv(i.hi) - iv(i.lo)).hi);
        // The rates' common sign is the walk's, which the seed's own velocity gave.
        let way = up(up(depth * speed.hi) / w.mig());
        (way <= l).then_some(way)
    }

    /// The uv rates of the curve on each surface over the box `bx`, `(S_u, S_v)` parts of
    /// `N_A x N_B` ([`Self::leaves_within`]), and the length of that vector.
    fn rates_over(&self, bx: [[Ivl; 2]; 2]) -> Option<([[Ivl; 2]; 2], Ivl)> {
        let first = |k: usize| {
            let on = *bx.get(k)?;
            certify::firsts(self.side(k).held_by(on)?, on)
        };
        let ([au, av], [bu, bv]) = (first(0)?, first(1)?);
        let (na, nb) = (au.cross(av), bu.cross(bv));
        let neg = |x: Ivl| Ivl::new(-x.hi, -x.lo);
        let rates = [[neg(av.dot(nb)), au.dot(nb)], [na.dot(bv), neg(na.dot(bu))]];
        let t = na.cross(nb);
        let speed = (t.x.square() + t.y.square() + t.z.square()).sqrt();
        let finite = speed.is_finite() && rates.iter().flatten().all(|r| r.is_finite());
        finite.then_some((rates, speed))
    }

    /// The step bound at a point (module docs).
    fn bound(&self, fr: &Frame) -> f64 {
        let k = fr.kappa;
        if k > 0.0 {
            self.hmax
                .min(THETA_MAX / k)
                .min((384.0 * FIT * self.tol / (k * k * k)).sqrt().sqrt())
        } else {
            self.hmax
        }
    }

    /// Newton from `uv` on the system with `fix` (module docs).
    fn correct(&self, uv: [Point2; 2], fix: Fix) -> Corr {
        // perf: the tighter gap costs Newton steps on every march vertex (16654#12 +45%
        // instructions); the aim bound needs the march vertices this close (row PF1556).
        let gap = self.aim.map_or(self.tol, |aim| aim.min(self.tol));
        self.correct_to(uv, fix, self.tol, gap)
    }

    /// [`Self::correct`] for the point a step of length `h`, or a hairpin's, ends at, where the
    /// curve turns by `kappa`. In a turn whose radius is less than [`TIGHT`] coincidences it is held
    /// to [`STEP_SHARE`] of the step where that is less than the coincidence: a point off the curve
    /// by a part of so short a step bends the spans beside it more than the curve does (PF11532: at
    /// the tip of two rods' lens, 6e-5 mm its radius, 8e-7 off made the turn a third tighter).
    // perf: a Newton step or two for each step in such a turn.
    fn correct_step(&self, uv: [Point2; 2], fix: Fix, h: f64, kappa: f64) -> Corr {
        if kappa * TIGHT * self.tol <= 1.0 {
            return self.correct(uv, fix);
        }
        let share = STEP_SHARE * h;
        let gap = self.aim.map_or(self.tol, |aim| aim.min(self.tol));
        if share >= gap {
            return self.correct(uv, fix);
        }
        match self.correct_to(uv, fix, self.tol, share) {
            // Where the surfaces' rounding stops short of that, the point as any other step's.
            Corr::Failed => self.correct(uv, fix),
            done => done,
        }
    }

    /// [`Self::correct`] with the fix met to the coincidence `fix_tol` and the surfaces'
    /// gap closed to `gap_tol` (never below the rounding of the points' size) in place of the
    /// march's.
    fn correct_to(&self, mut uv: [Point2; 2], fix: Fix, fix_tol: f64, gap_tol: f64) -> Corr {
        if let Fix::Edge { k, axis, at } = fix {
            set_coord(&mut uv, k, axis, at);
        }
        let mut last = f64::INFINITY;
        let mut iter = 0_usize;
        let mut tiny = false;
        loop {
            let Some(st) = self.state(uv) else {
                return Corr::Failed;
            };
            let [ja, jb] = st.j;
            let d = ja.p - jb.p;
            let reach = ja.p.max_dimension().max(jb.p.max_dimension());
            let floor = 16.0 * f64::EPSILON * reach;
            let sin = match (ja.normal(), jb.normal()) {
                (Some(a), Some(b)) => a.cross(b).length(),
                _ => return Corr::Failed,
            };
            let gtol = (0.25 * gap_tol * sin).max(floor);
            let (res4, row4) = match fix {
                Fix::Plane { x0, n } | Fix::Free { x0, n } => (
                    (st.p - x0).dot(n),
                    [
                        0.5 * ja.su.dot(n),
                        0.5 * ja.sv.dot(n),
                        0.5 * jb.su.dot(n),
                        0.5 * jb.sv.dot(n),
                    ],
                ),
                Fix::Edge { k, axis, .. } => {
                    let mut r = [0.0; 4];
                    if let Some(x) = r.get_mut(2 * k + axis) {
                        *x = 1.0;
                    }
                    (0.0, r)
                }
            };
            let fix_ok = match fix {
                Fix::Plane { .. } | Fix::Free { .. } => res4.abs() <= 0.25 * fix_tol,
                Fix::Edge { .. } => true,
            };
            if st.gap <= gtol && fix_ok {
                return Corr::Done(Box::new(st));
            }
            if tiny {
                // The corrections reached the rounding of the uv: done if the gap is within
                // the rounding of the points' size, else no root here.
                return if st.gap <= 64.0 * floor.max(f64::MIN_POSITIVE) && fix_ok {
                    Corr::Done(Box::new(st))
                } else {
                    Corr::Failed
                };
            }
            let row = |a: f64, b: f64, c: f64, e: f64, r: f64| [a, b, -c, -e, -r];
            let m = [
                row(ja.su.x, ja.sv.x, jb.su.x, jb.sv.x, d.x),
                row(ja.su.y, ja.sv.y, jb.su.y, jb.sv.y, d.y),
                row(ja.su.z, ja.sv.z, jb.su.z, jb.sv.z, d.z),
                {
                    let [a, b, c, e] = row4;
                    [a, b, c, e, -res4]
                },
            ];
            let Some([du, dv, ds, dt]) = solve4(m) else {
                return Corr::Failed;
            };
            let size = du.abs().max(dv.abs()).max(ds.abs()).max(dt.abs());
            if iter >= 2 && size > 0.5 * last {
                return Corr::Failed;
            }
            let [ua, ub] = uv;
            uv = [
                Point2::new(ua.x + du, ua.y + dv),
                Point2::new(ub.x + ds, ub.y + dt),
            ];
            let scale = ua.x.abs().max(ua.y.abs()).max(ub.x.abs()).max(ub.y.abs()) + 1.0;
            tiny = size <= 4.0 * f64::EPSILON * scale;
            match fix {
                Fix::Plane { .. } => {
                    if let Some(left) = self.left(&uv) {
                        return left;
                    }
                }
                Fix::Free { .. } => {}
                Fix::Edge { k, axis, at } => {
                    uv = self.clamp(uv);
                    set_coord(&mut uv, k, axis, at);
                }
            }
            last = size;
            iter += 1;
        }
    }

    /// The first extent edge `uv` is past, as [`Corr::Left`], with `uv` clamped.
    fn left(&self, uv: &[Point2; 2]) -> Option<Corr> {
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                let x = coord(uv, k, axis);
                let at = if x < sd.lo(axis) {
                    sd.lo(axis)
                } else if x > sd.hi(axis) {
                    sd.hi(axis)
                } else {
                    continue;
                };
                return Some(Corr::Left {
                    k,
                    axis,
                    at,
                    uv: self.clamp(*uv),
                });
            }
        }
        None
    }

    fn clamp(&self, uv: [Point2; 2]) -> [Point2; 2] {
        let [a, b] = uv;
        let c = |p: Point2, sd: &Side<'_>| {
            Point2::new(
                p.x.clamp(sd.e.x_min(), sd.e.x_max()),
                p.y.clamp(sd.e.y_min(), sd.e.y_max()),
            )
        };
        [c(a, self.side(0)), c(b, self.side(1))]
    }

    /// The vertex at `st`, along `sign` times its frame's tangent.
    fn vert(st: &State, fr: &Frame, sign: f64) -> Vert {
        let [va, vb] = fr.vel;
        Vert {
            p: st.p,
            uv: st.uv,
            t: fr.t * sign,
            vel: [va * sign, vb * sign],
            node: None,
            arrive: None,
            sided: false,
            limited: None,
        }
    }

    /// The vertex at node `n` along the unit direction `d` (one of its null directions, or
    /// the reverse of one): the surfaces' normals agree there, so the tangent is `d`.
    fn node_vert(&self, n: usize, d: Vec3) -> Option<Vert> {
        let node = self.nodes.get(n)?;
        let st = self.state(node.uv)?;
        let [ja, jb] = st.j;
        Some(Vert {
            p: node.point,
            uv: node.uv,
            t: d,
            vel: [ja.velocity(d)?, jb.velocity(d)?],
            node: Some(node.err),
            arrive: None,
            sided: false,
            limited: None,
        })
    }

    /// Whether `uv` is within the chord's uv box from `a` to `b` on both surfaces (on a seam
    /// axis, also when shifted by the period), widened on each axis by the box's size and by
    /// half the chord's length in uv: where a coordinate turns along the curve, both ends lie
    /// on one side of the point between them.
    fn uv_between(&self, uv: [Point2; 2], a: [Point2; 2], b: [Point2; 2], shift: bool) -> bool {
        let ok = |k: usize| {
            let sd = self.side(k);
            let luv = (0..2)
                .map(|axis| (coord(&b, k, axis) - coord(&a, k, axis)).abs())
                .fold(0.0_f64, f64::max);
            (0..2).all(|axis| {
                let (x0, x1) = (coord(&a, k, axis), coord(&b, k, axis));
                let x = coord(&uv, k, axis);
                let w = sd.hi(axis) - sd.lo(axis);
                let m = (x1 - x0).abs().max(0.5 * luv).max(1e-9 * w);
                let inside = |x: f64| x >= x0.min(x1) - m && x <= x0.max(x1) + m;
                inside(x)
                    || (shift
                        && sd.seam.get(axis).copied().unwrap_or(false)
                        && (inside(x + w) || inside(x - w)))
            })
        };
        ok(0) && ok(1)
    }

    /// The unused or used seeds on the step's span from `a` to `b` (the Hermite cubic of
    /// their points and tangents along `sign`), by their place along it.
    fn seeds_on(
        &self,
        a: &State,
        fa: &Frame,
        b: &State,
        fb: &Frame,
        sign: f64,
    ) -> Vec<(f64, usize)> {
        let c = Hermite::new(a.p, fa.t * sign, b.p, fb.t * sign);
        self.seeds_near(&c, &a.uv, &b.uv)
    }

    /// The seeds within `NEAR` coincidences of the span `c`, with uv between `a` and `b`
    /// (`uv_between`), by their place along it.
    fn seeds_near(&self, c: &Hermite, a: &[Point2; 2], b: &[Point2; 2]) -> Vec<(f64, usize)> {
        self.seeds_within(c, a, b, NEAR * self.tol)
            .into_iter()
            .map(|(lam, _, i)| (lam, i))
            .collect()
    }

    /// Whether a seed beside the step's span from `a` to `b` is nearer it than a 64th of the
    /// chord but not on it (`seeds_near`): the span is off the curve there by more than its
    /// bound allowed, and a shorter step meets the seed rather than passing it.
    fn seed_beside(&self, a: &State, fa: &Frame, b: &State, sign: f64) -> bool {
        let Some(fb) = frame(b) else { return false };
        let c = Hermite::new(a.p, fa.t * sign, b.p, fb.t * sign);
        let r = NEAR * self.tol;
        let wide = (b.p - a.p).length() / 64.0;
        wide > r
            && self
                .seeds_within(&c, &a.uv, &b.uv, wide)
                .iter()
                .any(|&(_, d, _)| d > r)
    }

    /// The seeds on the span `c` between node `n` and a vertex, with uv between `a` and `b`;
    /// `None` where one lies beside it ([`Self::seed_beside`]).
    ///
    /// The node stands for a crossing the surfaces may miss by their gap: the curve is then a
    /// hyperbola and the span's end its asymptote. The surfaces part as `x . D x / 2`, and
    /// `D d` along an asymptote `d` is square to it and `sqrt(|l1 l2|)` long, `l1` and `l2`
    /// the form's eigenvalues. So the point `s` along its nearer asymptote and `t <= s` along
    /// the other is `gap / (s sqrt(|l1 l2|))` off the nearer: at most `err^2 / (2 s)`, as
    /// `err` is at least `sqrt(2 gap / l)`, `l` the lesser eigenvalue. Its distance `x` from
    /// the node is at most `2 s`, so it is at most `err^2 / x` off, and never over `err`. A
    /// seed that near is on the span.
    fn seeds_at_node(
        &self,
        n: usize,
        c: &Hermite,
        a: &[Point2; 2],
        b: &[Point2; 2],
    ) -> Option<Vec<usize>> {
        let node = self.nodes.get(n)?;
        let r = NEAR * self.tol;
        let wide = (c.point(1.0) - c.point(0.0)).length() / 64.0;
        self.seeds_within(c, a, b, wide.max(r))
            .into_iter()
            .map(|(_, d, i)| {
                let x = (self.seeds.get(i)?.point - node.point).length();
                let off = node.err.min(node.err * node.err / x);
                (d <= r + off).then_some(i)
            })
            .collect()
    }

    /// The seeds within `r` of the span `c`, with uv between `a` and `b`, with their place
    /// along it and distance from it, by place.
    fn seeds_within(
        &self,
        c: &Hermite,
        a: &[Point2; 2],
        b: &[Point2; 2],
        r: f64,
    ) -> Vec<(f64, f64, usize)> {
        let (lo, hi) = c.x_range();
        let (x0, x1) = (lo - r, hi + r);
        let from = self
            .by_x
            .partition_point(|&i| self.seeds.get(i).is_some_and(|s| s.point.x < x0));
        let mut out = Vec::new();
        for &i in self.by_x.iter().skip(from) {
            let Some(s) = self.seeds.get(i) else { continue };
            if s.point.x > x1 {
                break;
            }
            let lam = c.nearest(s.point);
            let d = (s.point - c.point(lam)).length();
            if d <= r && self.uv_between(s.uv, *a, *b, true) {
                out.push((lam, d, i));
            }
        }
        out.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.2.cmp(&y.2)));
        out
    }

    /// Whether the place `p`, at `uv`, is `st`'s: within [`NEAR`] coincidences, and no stated end tells
    /// their sheets apart ([`touch_end::on_one_sheet`]).
    fn is_one(&self, (p, uv): (Point3, [Point2; 2]), st: &State) -> bool {
        let surfaces = [self.side(0).s, self.side(1).s];
        (p - st.p).length() <= NEAR * self.tol
            && touch_end::on_one_sheet(surfaces, self.touch, (p, uv), (st.p, st.uv))
    }

    /// The node of `kind` at `st`: a crossing node already there, or one made, if new.
    fn made_node(&mut self, st: &State, kind: NodeKind) -> usize {
        let at = self.nodes.len();
        // A crossing made where a proved crossing node already lies (a touch end the survey's
        // node stands on) is that node: one node, not two a rounding apart (row PF2110).
        if kind == NodeKind::Crossing
            && let Some(n) = self
                .nodes
                .iter()
                .position(|n| self.is_one((n.point, n.uv), st))
        {
            return n;
        }
        if let Some(i) = self
            .made
            .iter()
            .position(|n| n.kind == kind && self.is_one((n.point, n.uv), st))
        {
            return at + i;
        }
        self.made.push(Node {
            point: st.p,
            uv: st.uv,
            kind,
            owed: None,
        });
        at + self.made.len() - 1
    }

    /// The last vertex of an arc whose exit `e` lands on a curve of [`Self::along`], arriving
    /// along the unit `d`, with its node: within [`NEAR`] coincidences of the curve and at its
    /// own parameters on both surfaces. The node is made if new; the vertex is a node's, whose
    /// distance to the intersection is its distance to the curve, or the coincidence. At the
    /// point where the surfaces touch the vertex's tangent is the curve's, oriented by `d`
    /// (the section's limit tangent there), or on a crossing stretch the touch's null
    /// direction nearest `d` (PF4519); elsewhere it is `d`. At a touch `d` is read as the way from
    /// the arc's last vertex `from`: the walls' normals agree there, so their cross product
    /// changes sign through it and the exit's own tangent may point back along the arc (row
    /// PF7392: an exit `6e-8` off a loft's touch, its arc then turned round at the node).
    fn along_end(
        &mut self,
        e: &State,
        from: Option<Point3>,
        d: Vec3,
        h: f64,
    ) -> Result<Option<(Vert, usize)>, SsiError> {
        let Some(AlongNode {
            node: n,
            off,
            at,
            along,
        }) = self.along_node(e, from, h)?
        else {
            return Ok(None);
        };
        // At the touch the section arrives along the stretch: its limit tangent there is the
        // stretch's, oriented the way the walk arrives (PF3008), not the tangent the last step
        // started with, which a long last span into the touch leaves far off it. Where the
        // walls cross along the stretch (a crossing stretch, its touch a point where the
        // normals agree and then part) the section crosses it there (PF4519): it arrives
        // along the null direction nearest `d`, as at a touch end ([`Self::touch_vert`]), or
        // along `d` where the touch has none.
        let d = match from.and_then(|q| (at.p - q).normalized()) {
            Some(way) if along.is_some() => Vec3::from(way),
            _ => d,
        };
        let d = match along {
            Some(Arrival::Along(tau)) => {
                if tau.dot(d) < 0.0 {
                    -tau
                } else {
                    tau
                }
            }
            Some(Arrival::Across) => across_touch(&at, d),
            None => d,
        };
        let e = &at;
        let [ja, jb] = &e.j;
        let (Some(va), Some(vb)) = (ja.velocity(d), jb.velocity(d)) else {
            return Ok(None);
        };
        let v = Vert {
            p: e.p,
            uv: e.uv,
            t: d,
            vel: [va, vb],
            node: Some(self.tol.max(off)),
            arrive: None,
            sided: false,
            limited: None,
        };
        Ok(Some((v, n)))
    }

    /// The last vertex and node of the arc `verts` whose exit `e` lands on a curve of
    /// [`Self::along`] ([`Self::along_end`]) or in the strip of one ([`Self::strip_end`]).
    fn curve_end(
        &mut self,
        verts: &[Vert],
        e: &State,
        d: Vec3,
        h: f64,
    ) -> Result<Option<(Vert, usize)>, SsiError> {
        match self.along_end(e, verts.last().map(|v| v.p), d, h)? {
            Some(end) => Ok(Some(end)),
            None => self.strip_end(e, verts.last().map(|v| v.p), d, h),
        }
    }

    /// The surface (0 or 1) whose side carries the first crossing curve of [`Self::along`]
    /// in whose coincidence strip the point at `uv` (in the march's operand order) lies
    /// ([`strip_foot`], row PF3006): the strip's own wall. There the walls stand within the
    /// coincidence all the way across from the curve's side, and the curve stands for the
    /// section. Sampled as the strip is (`Owed::RimStripWidth`).
    pub(super) fn strip_of(&mut self, uv: &[Point2; 2]) -> Option<usize> {
        self.strip_at(uv).map(|a| a.0)
    }

    /// [`Self::strip_of`], with that curve's [`Along::aim`].
    pub(super) fn strip_at(&mut self, uv: &[Point2; 2]) -> Option<(usize, Option<f64>)> {
        if self.along.iter().all(|a| a.strip.is_none()) {
            return None;
        }
        let [a, b] = uv;
        let key = [a.x, a.y, b.x, b.y].map(f64::to_bits);
        if let Some(&kept) = self.strips.get(&key) {
            return kept;
        }
        let surfaces = [self.side(0).s, self.side(1).s];
        let found = self.along.iter().find_map(|a| {
            let (own, side) = a.strip?;
            let at = *uv.get(own)?;
            strip_foot(surfaces, self.tol, own, side, &a.over, a.pcurves, at).map(|_| (own, a.aim))
        });
        self.strips.insert(key, found);
        found
    }

    /// The last vertex of an arc whose step lands at `e` inside the coincidence strip of a
    /// crossing curve of [`Self::along`] ([`strip_foot`], row PF3006), arriving along the unit
    /// `d` from the arc's last vertex `from`, with its node: the vertex is the curve's point at `e`'s foot on the side, a
    /// [`NodeKind::Stretch`] node whose distance to the intersection is `e`'s distance to it
    /// (the section stands within the coincidence all the way from the side to `e`), or the
    /// coincidence. `None` where `e` is in no such strip.
    fn strip_end(
        &mut self,
        e: &State,
        from: Option<Point3>,
        d: Vec3,
        h: f64,
    ) -> Result<Option<(Vert, usize)>, SsiError> {
        let (mut found, mut i) = (None, 0);
        while found.is_none() {
            let Some(a) = self.along.get(i) else {
                return Ok(None);
            };
            i += 1;
            let Some((own, side)) = a.strip else { continue };
            let surfaces = [self.side(0).s, self.side(1).s];
            // A crossing the stretch stands for there, not one of its own ([`stands_for`]).
            let Some(t) = e
                .uv
                .get(own)
                .and_then(|&at| strip_foot(surfaces, self.tol, own, side, &a.over, a.pcurves, at))
                .filter(|&(_, off)| stands_for(surfaces, self.tol, e.uv, off))
                .map(|(t, _)| t)
            else {
                continue;
            };
            // Where the surfaces touch within the step, the node is the touch, as
            // [`Self::along_node`] takes it.
            found = if let Some((touch, _)) = self.arrival_touch(a, t, from, h)? {
                Some(touch)
            } else {
                let [pa, pb] = a.pcurves;
                self.state([pa.point(t), pb.point(t)])
            };
        }
        let Some(at) = found else {
            return Ok(None);
        };
        let off = (at.p - e.p).length();
        let [ja, jb] = &at.j;
        let (Some(va), Some(vb)) = (ja.velocity(d), jb.velocity(d)) else {
            return Ok(None);
        };
        let n = self.made_node(&at, NodeKind::Stretch);
        let v = Vert {
            p: at.p,
            uv: at.uv,
            t: d,
            vel: [va, vb],
            node: Some(self.tol.max(off)),
            arrive: None,
            sided: false,
            limited: None,
        };
        Ok(Some((v, n)))
    }

    /// The touch an arc `verts` that leaves by the rim at `e` turned aside at, inside the
    /// coincidence strip of a crossing curve of [`Self::along`] ([`strip_foot`],
    /// [`stands_for`]), as its last vertex, with its node and how many of `verts` come before
    /// it. Inside the strip the curve stands for the section, and two curves of the
    /// intersection meet only where the surfaces touch, so the arc ends at the touch nearest
    /// where it came into the strip: one it ran past since, or one within the crossing's own
    /// band ([`band`]) of its first vertex there, which cannot be told from that vertex. Where
    /// the two walls' sides stand apart within the coincidence the section does not reach the
    /// touch: it comes down beside it and turns along the curve (row PF7392: a cone's circle
    /// `3e-6` beside the loft's, the arc `0.034` from the touch as it came into the strip, its
    /// feet all on one side of it, and left by the rim 38 on). It arrives across the curve, as
    /// at any touch of a crossing stretch ([`across_touch`]). Its last vertex before the strip must
    /// run at the touch within the turn a span may take ([`COS_PIN_SPAN_TURN`]): an arc that has
    /// turned aside before the strip passes the touch by more than the strip hides, and no span
    /// joins the two (`rod_into_thread`'s rods moved back 3e-6, 26 degrees). Of two such touches, one
    /// to each side of the vertex, the nearer; where both are within its band, neither.
    ///
    /// `None` where the arc never came into the strip from outside (it left a node of the
    /// curve), where there is no such touch or no telling which, and where the touch is within
    /// the last step `h` of the exit, at the curve's speed there, which [`Self::along_end`] and
    /// [`Self::strip_end`] take: the arc then goes on as marched.
    ///
    /// The Sample arm only (`Owed::RimStripWidth`): that the arc ends at the touch is read at its
    /// vertices, and no proof holds a span ending where the section does not go. Under Prove the
    /// arc goes on as marched, each span proved against the walls.
    fn passed_touch(
        &mut self,
        verts: &[Vert],
        e: &State,
        h: f64,
    ) -> Result<Option<(usize, Vert, usize)>, SsiError> {
        if !self.rule.samples() {
            return Ok(None);
        }
        for a in self.along {
            let Some((own, side)) = a.strip else { continue };
            let surfaces = [self.side(0).s, self.side(1).s];
            let foot = |uv: [Point2; 2]| {
                let at = *uv.get(own)?;
                strip_foot(surfaces, self.tol, own, side, &a.over, a.pcurves, at)
                    .filter(|&(_, off)| stands_for(surfaces, self.tol, uv, off))
                    .map(|(t, _)| t)
            };
            let Some(to) = foot(e.uv) else { continue };
            let inside = verts.iter().rev().take_while(|v| foot(v.uv).is_some());
            let kept = verts.len() - inside.count();
            let Some(first) = verts.get(kept).filter(|_| kept > 0) else {
                continue;
            };
            let Some(from) = foot(first.uv) else { continue };
            let Some(last) = verts.get(kept - 1) else {
                continue;
            };
            let speed = |s: f64| a.curve.jet::<1>(s, Approach::Above).d[0].length();
            let reach = band(surfaces, self.tol, first.uv);
            let beside = |t: &State| reach.is_some_and(|r| t.p.distance(first.p) <= r);
            let within = (to - from).abs() * speed(from);
            // Both touches of the nearest step that holds one are judged before either is
            // taken: which comes first is only the way the curve is written.
            let mut fit = self
                .touches_beside(a, from, within, Sides::Step)?
                .into_iter()
                .flatten()
                .filter_map(|(touch, s)| {
                    let past = from.min(to) < s && s < from.max(to);
                    // the window [`Self::strip_end`] searches about the exit's foot
                    let last_step = (s - to).abs() * speed(to) <= h;
                    let d = Vec3::from((touch.p - last.p).normalized()?);
                    let runs_at = last.t.dot(d) >= COS_PIN_SPAN_TURN * last.t.length();
                    ((past || beside(&touch)) && !last_step && runs_at).then_some((touch, d))
                });
            let (touch, d) = match (fit.next(), fit.next()) {
                (Some(one), None) => one,
                (Some(x), Some(y)) => {
                    // Neither can be told from the vertex, nor so which is the nearer.
                    if beside(&x.0) && beside(&y.0) {
                        continue;
                    }
                    if x.0.p.distance(first.p) < y.0.p.distance(first.p) {
                        x
                    } else {
                        y
                    }
                }
                _ => continue,
            };
            let d = across_touch(&touch, d);
            let [ja, jb] = &touch.j;
            let (Some(va), Some(vb)) = (ja.velocity(d), jb.velocity(d)) else {
                continue;
            };
            let v = Vert {
                p: touch.p,
                uv: touch.uv,
                t: d,
                vel: [va, vb],
                node: Some(self.tol.max(touch.gap)),
                arrive: None,
                sided: false,
                limited: None,
            };
            let n = self.made_node(&touch, NodeKind::Stretch);
            // Owed whether or not the stretch's sliver has an area to record (`Pair::strip`).
            self.sampled_owed.push(Owed::RimStripWidth);
            return Ok(Some((kept, v, n)));
        }
        Ok(None)
    }

    /// The node where the exit `e` lands on a curve of [`Self::along`] (see
    /// [`Self::along_end`]), made if new, with the exit's distance to the curve, the node's
    /// state and, at a touch, the curve's tangent ([`AlongNode`]). Two curves of the
    /// intersection meet only where the surfaces touch (where they cross, the intersection is
    /// one curve), so the node is the point of the curve where the normals agree
    /// ([`Self::arrival_touch`]) when one lies within the step `h` of the exit: the exit
    /// itself is solved on a rim that is all intersection there, which fixes no point of it
    /// (PF1685).
    fn along_node(
        &mut self,
        e: &State,
        from: Option<Point3>,
        h: f64,
    ) -> Result<Option<AlongNode>, SsiError> {
        for a in self.along {
            let f = match a
                .curve
                .invert_within(e.p, Some(&a.over), self.budget, self.stop)
            {
                Ok(f) => f.into_foot(),
                Err(CurveError::Exhausted(x)) => return Err(x.into()),
                Err(CurveError::Stopped) => return Err(SsiError::Stopped),
                Err(_) => continue,
            };
            if f.distance > NEAR * self.tol {
                continue;
            }
            let sheet = a
                .pcurves
                .iter()
                .zip(&e.uv)
                .enumerate()
                .all(|(k, (pc, uv))| {
                    let d = pc.point(f.at) - *uv;
                    d.x.abs() <= self.uv_tol(e, k, 0) && d.y.abs() <= self.uv_tol(e, k, 1)
                });
            if sheet {
                let (at, off, along) = match self.arrival_touch(a, f.at, from, h)? {
                    Some((t, _)) if a.strip.is_some() => (t, t.gap, Some(Arrival::Across)),
                    Some((t, s)) => {
                        let tau = a.curve.jet::<1>(s, Approach::Above).d[0];
                        (
                            t,
                            t.gap,
                            tau.normalized().map(Vec3::from).map(Arrival::Along),
                        )
                    }
                    None => (*e, f.distance, None),
                };
                return Ok(Some(AlongNode {
                    node: self.made_node(&at, NodeKind::Stretch),
                    off,
                    at,
                    along,
                }));
            }
        }
        Ok(None)
    }

    /// The point of the curve `a` within `h` of its parameter `s0` (in space) where the
    /// surfaces touch, nearest `s0`: a root of `g(s) = (n_A x n_B) . C'(s)`, the sine of the
    /// angle between the normals about the curve (both surfaces hold the curve, so both
    /// normals are across it), bracketed by a sign change on [`TOUCH_SCAN`] steps out to
    /// either side and halved until no parameter lies between the bracket's ends. Halved only
    /// to the resolution, the node stood up to half of it along the curve from the touch,
    /// which a vertex the two operands share there does not record (PF1685: `4.3e-6` from a
    /// rod's and a thread's common rim vertex, their uses that far apart in uv). `None`
    /// where `g` changes sign nowhere in the window (the exit stands as solved). An end of
    /// the curve within the window is the touch where `g`, carried on at its slope, reaches
    /// zero within the resolution past it (PF3593).
    fn stretch_touch(
        &mut self,
        a: &Along<'_>,
        s0: f64,
        h: f64,
    ) -> Result<Option<(State, f64)>, SsiError> {
        let [below, above] = self.touches_beside(a, s0, h, Sides::First)?;
        Ok(below.or(above))
    }

    /// The touch an arc ends at whose last step, of `h`, ran from its vertex `from` to the curve
    /// `a` at `s0`: [`Self::stretch_touch`]'s where the window holds a touch to one side of `s0`
    /// only. Where it holds one to each side, the nearer `from`: the arc comes by that one first,
    /// and the other lies ahead of its exit (row PF7452: a loft's circle that touches a cone at
    /// `x = -3.8` and `3.8`; an arc come down at the first ran out over the rim at `0.04` in a step
    /// of 6, and was ended at the second, 3.9 of stretch from its last vertex).
    // perf: the window is read to its end on a side with no touch, once for an arc that ends here.
    fn arrival_touch(
        &mut self,
        a: &Along<'_>,
        s0: f64,
        from: Option<Point3>,
        h: f64,
    ) -> Result<Option<(State, f64)>, SsiError> {
        let Some(from) = from else {
            return self.stretch_touch(a, s0, h);
        };
        Ok(match self.touches_beside(a, s0, h, Sides::Each)? {
            [Some(x), Some(y)] if y.0.p.distance(from) < x.0.p.distance(from) => Some(y),
            [below, above] => below.or(above),
        })
    }

    /// The touches [`Self::stretch_touch`] looks for within `h` of `s0`, below `s0` in the curve's
    /// parameter and above, as far as `sides` asks. Neither where one found cannot be placed.
    ///
    /// A parameter where `g` is exactly zero is the touch, at `s0` (then the only one), at a step
    /// or halfway: it has no sign to halve a bracket by.
    fn touches_beside(
        &mut self,
        a: &Along<'_>,
        s0: f64,
        h: f64,
        sides: Sides,
    ) -> Result<[Option<(State, f64)>; 2], SsiError> {
        let none = [None, None];
        let at = |m: &Self, s: f64| -> Option<(State, f64)> {
            let [pa, pb] = a.pcurves;
            let st = m.state([pa.point(s), pb.point(s)])?;
            let [ja, jb] = st.j;
            let tau = a.curve.jet::<1>(s, Approach::Above).d[0];
            Some((st, ja.normal()?.cross(jb.normal()?).dot(tau)))
        };
        let Some((st0, g0)) = at(self, s0) else {
            return Ok(none);
        };
        let speed = a.curve.jet::<1>(s0, Approach::Above).d[0].length();
        if !(speed > 0.0 && h > 0.0) {
            return Ok(none);
        }
        if g0 == 0.0 {
            return Ok([Some((st0, s0)), None]);
        }
        let ds = h / speed / f64::from(TOUCH_SCAN);
        // The nearest bracket: the steps outward on both sides in turn.
        let mut last = [(s0, g0); 2];
        let mut brackets = [None; 2];
        for i in 1..=TOUCH_SCAN {
            for ((k, dir), bracket) in [-1.0, 1.0].into_iter().enumerate().zip(&mut brackets) {
                if bracket.is_some() {
                    continue;
                }
                let s = a.over.clamp_value(s0 + dir * ds * f64::from(i));
                self.budget.charge(1)?;
                let Some((_, g)) = at(self, s) else { continue };
                let Some(&(sp, gp)) = last.get(k) else {
                    continue;
                };
                if g != 0.0 && (g < 0.0) != (gp < 0.0) {
                    *bracket = Some(if dir < 0.0 {
                        [(s, g), (sp, gp)]
                    } else {
                        [(sp, gp), (s, g)]
                    });
                    if sides != Sides::First {
                        continue;
                    }
                    break;
                }
                // At an end of the curve with no sign change, a root of `g` beyond it by no
                // more than the resolution (at its slope from the last step) is a touch at
                // the end: `g` read there is its rounding, whose sign no geometry decides
                // (PF3593: a stretch ending where a rod and a thread touch, `g` -4.7e-15 at
                // the end near the origin and +2.8e-14 a thousand units off, the touch
                // missed there and the walk run on along the stretch).
                let ends = (s == a.over.min() || s == a.over.max())
                    && s != sp
                    && g.abs() < gp.abs()
                    && g.abs() * (s - sp).abs() * speed <= self.tol * (gp - g).abs();
                if g == 0.0 || ends {
                    *bracket = Some([(s, g); 2]);
                    if sides != Sides::First {
                        continue;
                    }
                    break;
                }
                if let Some(l) = last.get_mut(k) {
                    *l = (s, g);
                }
            }
            let done = match sides {
                Sides::First | Sides::Step => brackets.iter().any(Option::is_some),
                Sides::Each => brackets.iter().all(Option::is_some),
            };
            if done {
                break;
            }
        }
        let mut out = none;
        for (slot, bracket) in out.iter_mut().zip(brackets) {
            let Some([(mut lo, glo), (mut hi, _)]) = bracket else {
                continue;
            };
            loop {
                self.budget.charge(1)?;
                self.stop.check()?;
                let mid = 0.5 * (lo + hi);
                if !(mid > lo && mid < hi) {
                    break;
                }
                let Some((_, g)) = at(self, mid) else {
                    return Ok(none);
                };
                if g == 0.0 {
                    (lo, hi) = (mid, mid);
                } else if (g < 0.0) == (glo < 0.0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let s = 0.5 * (lo + hi);
            let Some((st, _)) = at(self, s) else {
                return Ok(none);
            };
            *slot = Some((st, s));
        }
        Ok(out)
    }

    /// The exit of a step of `h` from `st` across an extent edge that a curve of
    /// [`Self::along`] holds there: the point of the curve where the surfaces touch
    /// ([`Self::stretch_touch`]) within `h` of the step's predicted exit, decided before the
    /// edge is solved. Where the rim is all intersection the solve on the edge fixes no
    /// point of it (PF1685) and its Newton system is singular there (PF3008: a rod moved
    /// `1e-12` across a thread's rim, every exit solve the walk tried on its way in failed
    /// and it stalled `1.9e-5` short of the touch). Taken only where the predicted exit lies
    /// within [`NEAR`] coincidences of the curve at its own parameters on both surfaces, as
    /// [`Self::along_node`] takes a solved exit, and the touch is ahead of `st` within the
    /// step's travel (twice `h`) and inside the extents. `None` otherwise: the step is solved
    /// as any other.
    fn along_exit(
        &mut self,
        st: &State,
        fr: &Frame,
        sign: f64,
        h: f64,
    ) -> Result<Option<(State, ExtentEdge)>, SsiError> {
        if self.along.is_empty() {
            return Ok(None);
        }
        let dir = fr.t * sign;
        let [va, vb] = fr.vel;
        let [ua, ub] = st.uv;
        let pred = [ua + va * (h * sign), ub + vb * (h * sign)];
        let touched =
            |k: usize, axis: usize, at: f64| self.touches(st, k, axis, at == self.side(k).lo(axis));
        let Some((k, axis, _, lam)) = self.first_edge(&st.uv, &pred, touched) else {
            return Ok(None);
        };
        if self.side(k).seam.get(axis).copied().unwrap_or(false) {
            return Ok(None);
        }
        let [pa, pb] = pred;
        let guess = [ua + (pa - ua) * lam, ub + (pb - ub) * lam];
        let Some(at) = guess.get(k).map(|&uv| self.side(k).s.point(uv)) else {
            return Ok(None);
        };
        for a in self.along {
            let f = match a
                .curve
                .invert_within(at, Some(&a.over), self.budget, self.stop)
            {
                Ok(f) => f.into_foot(),
                Err(CurveError::Exhausted(x)) => return Err(x.into()),
                Err(CurveError::Stopped) => return Err(SsiError::Stopped),
                Err(_) => continue,
            };
            if f.distance > NEAR * self.tol {
                continue;
            }
            let sheet = a
                .pcurves
                .iter()
                .zip(&guess)
                .enumerate()
                .all(|(j, (pc, uv))| {
                    let d = pc.point(f.at) - *uv;
                    d.x.abs() <= self.uv_tol(st, j, 0) && d.y.abs() <= self.uv_tol(st, j, 1)
                });
            if !sheet {
                continue;
            }
            let Some((t, _)) = self.stretch_touch(a, f.at, h)? else {
                continue;
            };
            let d = t.p - st.p;
            if d.length() <= 2.0 * h && d.dot(dir) > 0.0 && self.inside(&t.uv) {
                return Ok(Some((t, (k, axis))));
            }
        }
        Ok(None)
    }

    /// Whether the way from the crossing node at `st` along the unit `d` is proved out of an
    /// extent within [`NEAR`] coincidences of the node, across an edge that is no seam, and on
    /// past it by more than the coincidence a point is taken as on the edge within
    /// ([`Self::uv_tol`], row PF7383). The extent of a face trimmed through a crossing node
    /// ends at the node only to its trim curves' fit: where it runs on past by less than the
    /// coincidence the node is a point inside it, not on its rim, and two of the four ways from
    /// it have no length there beyond the node's own.
    ///
    /// The distance is from `st.p` in space, so the height both surfaces share over the tangent
    /// plane counts. The proof is [`way_out`]'s, in both proof modes. Where it does not close (a
    /// way along the edge or tangent to it, one that turns back, a node whose surfaces stand
    /// apart, surfaces as steep as the node's place is wide) the way is walked. One that comes
    /// back from farther out crosses the edge there, at a rim seed: the survey's word.
    fn leaves_at_once(&self, st: &State, d: Vec3) -> bool {
        [(0, 0), (0, 1), (1, 0), (1, 1)]
            .into_iter()
            .any(|e| self.way_past([self.side(0).s, self.side(1).s], st, d, e, Start::Node))
    }

    /// The arcs from node `n` along `d`, the arcs `found` so far already made.
    fn leave_node(&mut self, n: usize, d: Vec3, found: &[Run]) -> Result<Vec<Run>, SsiError> {
        let Some(node) = self.nodes.get(n) else {
            return Ok(Vec::new());
        };
        let (np, mut at) = (node.point, node.uv);
        let st = self.state(at).ok_or_else(|| stalled(np, 0.0))?;
        if self.leaves_at_once(&State { p: np, ..st }, d) {
            return Ok(Vec::new());
        }
        let Some((q, sign, h)) = self.first_station(n, d, &mut at)? else {
            return Ok(Vec::new());
        };
        // The seeds the first step passes. A rim seed among them is met: a corner a few
        // coincidences past the step's end is where this arc goes on to leave (row PF6772).
        let passed = self
            .passed_from_node(n, d, &at, &q, sign)
            .unwrap_or_default();
        self.met.clear();
        for &i in &passed {
            self.use_seed(i);
            if self.seeds.get(i).is_some_and(|s| s.rim.is_some()) {
                self.met.push(i);
            }
        }
        // The named site `Owed::TraceOnFoundCurve` (row PF2941; Prove arm pending, so Prove
        // takes the sampled arm too and its answer owes the code): the
        // pin's trace drops a trace whose second point lies on a curve already found
        // (`trace_curve_with`, `point_count == 0`, `is_point_on_curve`). Near a tangency of the
        // two surfaces a node's directions are close, and the first step along one converges
        // onto another's arc, which it would walk again into its used seeds. Sample arm: that
        // arc is not walked.
        if self.on_found(&q, found)? {
            self.sampled_owed.push(Owed::TraceOnFoundCurve);
            // The seeds it passed gave nothing with it: the answer is held to them.
            let seeds = &self.seeds;
            let points = passed.iter().filter_map(|&i| Some(seeds.get(i)?.point));
            self.dropped.extend(points);
            return Ok(Vec::new());
        }
        let start = self.node_vert(n, d).ok_or_else(|| stalled(q.p, h))?;
        let start = Vert { uv: at, ..start };
        self.walk(q, sign, Cut::Node(n), None, Some((start, h)), found)
    }

    /// The seeds on the first step from node `n`, at `at`, along `d` to `q`; `None` where one
    /// lies beside it ([`Self::seeds_at_node`]).
    fn passed_from_node(
        &self,
        n: usize,
        d: Vec3,
        at: &[Point2; 2],
        q: &State,
        sign: f64,
    ) -> Option<Vec<usize>> {
        let first = Hermite::new(self.nodes.get(n)?.point, d, q.p, frame(q)?.t * sign);
        self.seeds_at_node(n, &first, at, &q.uv)
    }

    /// The first point of the arc that leaves node `n` along `d`: on both surfaces, the arc
    /// within both extents all the way to it ([`Self::hold`]), no seed beside the way; with the
    /// arc's sense there and the step. `at` is the node's uv, moved to a seam's other side where
    /// the arc leaves across the seam. `None` where the arc leaves the extents at the node
    /// ([`Self::beside_edge`]).
    ///
    /// The corrector does not see a guess outside the extents that is already on both surfaces,
    /// as it is for some way about a node: such a point is no first point (row PF6453).
    fn first_station(
        &mut self,
        n: usize,
        d: Vec3,
        at: &mut [Point2; 2],
    ) -> Result<Option<(State, f64, f64)>, SsiError> {
        let Some((np, err)) = self.nodes.get(n).map(|r| (r.point, r.err)) else {
            return Ok(None);
        };
        // The first step stops short of every other node, so the next one ahead is met
        // (`node_ahead`, within two steps), never stepped past.
        let far = self.nodes.iter().fold(self.hmax, |h, o| {
            let d = (o.point - np).length();
            if d > 0.0 { h.min(0.5 * d) } else { h }
        });
        // Each seam of each surface is crossed at most once.
        for _ in 0..=4 {
            let st = self.state(*at).ok_or_else(|| stalled(np, 0.0))?;
            let [ja, jb] = &st.j;
            let (Some(va), Some(vb)) = (ja.velocity(d), jb.velocity(d)) else {
                return Err(stalled(np, far));
            };
            let vel = [va, vb];
            if let Some(over) = self.over_seam(&st, &vel) {
                *at = over;
                continue;
            }
            let mut held = self.held_about(np, err, d, at, &vel, far)?;
            let mut h = far;
            while h >= self.res {
                self.budget.charge(1)?;
                self.stop.check()?;
                if held.ended() && h > held.to {
                    h *= 0.5;
                    continue;
                }
                let guess = ahead(at, &vel, h);
                let seam = |k: usize, axis: usize, _| {
                    self.side(k).seam.get(axis).copied().unwrap_or(false)
                };
                if let Some((.., part)) = self.first_edge(at, &guess, seam) {
                    if part * h <= self.res {
                        break;
                    }
                    h = self.res.max(0.5 * h);
                    continue;
                }
                let x0 = np + d * h;
                if let Corr::Done(q) = self.correct(guess, Fix::Plane { x0, n: d })
                    && let Some(q) = self.within_rounding(&q)
                    && let Some(sign) = self.leaves_along(np, d, &q, h)
                    && self.passed_from_node(n, d, at, &q, sign).is_some()
                {
                    // The step's end is the point shown to be the arc's, not the one read.
                    self.hold(&mut held, n, d, at, &vel, h)?;
                    if let Some(q) = self.on_arc(&held, np, d, &q, h)
                        && let Some(q) = self.within_rounding(&q)
                        && frame(&q).is_some_and(|f| f.t.dot(d) * sign > 0.0)
                    {
                        if held.read {
                            self.owe_arm(n);
                        }
                        return Ok(Some((q, sign, h)));
                    }
                }
                h *= 0.5;
            }
            match self.beside_edge(n, d, at, &vel, far, held)? {
                Beside::In(q, sign, h) => return Ok(Some((*q, sign, h))),
                Beside::Out => return Ok(None),
                Beside::Across(over) => *at = over,
            }
        }
        Err(stalled(np, far))
    }

    /// Which side of an extent's edge the arc from node `n` along `d` runs, where its first
    /// steps down to the resolution gave no point within the extents, or its direction leaves
    /// them within the resolution of the node. The direction alone does not say: the arc may
    /// bend back in, or leave so shallowly that the least step ends within the coincidence of
    /// the edge. So the arc is followed past the edge too, from the resolution outward, its way
    /// enclosed ([`Self::hold`]), to the first of its points that is inside by more than `NEAR`
    /// coincidences.
    ///
    /// The walk starts at the last point shown that is within the extents, or on the edge to
    /// rounding. Where there is none and the arc gets past an edge by more than the coincidence,
    /// it has no part within the extents from the node but what stands for the node. It is not
    /// followed to where it comes back in: the seed there starts that arc.
    /// Else, or where the way is not shown, no point is solved or no step reads, the march is
    /// stalled at the node: undecided.
    ///
    /// perf: a solve a doubling of the step and the way there, for an arc that leaves within the
    /// resolution only.
    fn beside_edge(
        &mut self,
        n: usize,
        d: Vec3,
        at: &[Point2; 2],
        vel: &[Vec2; 2],
        far: f64,
        mut held: Held,
    ) -> Result<Beside, SsiError> {
        let Some(np) = self.nodes.get(n).map(|r| r.point) else {
            return Ok(Beside::Out);
        };
        let mut last = None;
        // Held to a point read within the extents, and that not shown to be the arc's.
        let mut unshown = false;
        let mut h = self.res;
        while h <= far {
            self.budget.charge(1)?;
            self.stop.check()?;
            let fix = Fix::Free {
                x0: np + d * h,
                n: d,
            };
            if let Corr::Done(q) = self.correct(ahead(at, vel, h), fix)
                && let Some(sign) = self.leaves_along(np, d, &q, h)
            {
                if let Some((k, axis)) = self.past_seam(&q.uv) {
                    // The node on that seam: the arc is on its other side. Else the seam is
                    // ahead, and the walk crosses it.
                    if let Some(over) = self.lifted(at, &q, k, axis) {
                        return Ok(Beside::Across(over));
                    }
                    break;
                }
                self.hold(&mut held, n, d, at, vel, h)?;
                if held.left || held.stuck_before(h) {
                    break;
                }
                let shown = self.on_arc(&held, np, d, &q, h);
                unshown |= shown.is_none() && h <= held.to && self.within_rounding(&q).is_some();
                if let Some(p) = shown
                    && self.within_rounding(&p).is_some()
                    && self.passed_from_node(n, d, at, &p, sign).is_some()
                {
                    last = Some((p, h));
                }
                if self.off_edges(&q) > 1.0 {
                    break;
                }
            }
            h *= 2.0;
        }
        if let Some((q, h)) = last
            && let Some(q) = self.within_rounding(&q)
            && let Some(sign) = self.leaves_along(np, d, &q, h)
            && self.passed_from_node(n, d, at, &q, sign).is_some()
        {
            if held.read {
                self.owe_arm(n);
            }
            return Ok(Beside::In(Box::new(q), sign, h));
        }
        if held.left && !unshown {
            return Ok(Beside::Out);
        }
        Err(stalled(np, h.min(far)))
    }

    /// The first step of an arc from node `n` is taken as read ([`held`], `Owed::NodeArmRead`): the
    /// answer owes it, and the node says where.
    fn owe_arm(&mut self, n: usize) {
        self.sampled_owed.push(Owed::NodeArmRead);
        if let Some(r) = self.nodes.get_mut(n) {
            r.read = true;
        }
    }

    /// The sense of the curve's tangent at `q`, `h` along `d` from the node at `np`, where the
    /// step reads as one along the arc: its length, its turn, and the curvature there.
    fn leaves_along(&self, np: Point3, d: Vec3, q: &State, h: f64) -> Option<f64> {
        let fr = frame(q)?;
        let travel = (q.p - np).length();
        let sign = if fr.t.dot(d) >= 0.0 { 1.0 } else { -1.0 };
        let reads = travel >= 0.25 * h
            && travel <= 2.0 * h
            && (fr.t * sign).dot(d) >= COS_TURN
            && h <= 2.0 * self.bound(&fr);
        reads.then_some(sign)
    }

    /// How far `st` is within the extents, the least over their edges but the seams, in the
    /// uv distance of `NEAR` coincidences; negative outside.
    fn off_edges(&self, st: &State) -> f64 {
        let mut least = f64::INFINITY;
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                if sd.seam.get(axis).copied().unwrap_or(false) {
                    continue;
                }
                let x = coord(&st.uv, k, axis);
                let e = self.uv_tol(st, k, axis);
                let off = (x - sd.lo(axis)).min(sd.hi(axis) - x);
                // Where the parameter moves no point, only the side counts.
                let off = if e > 0.0 {
                    off / e
                } else if off < 0.0 {
                    f64::NEG_INFINITY
                } else {
                    f64::INFINITY
                };
                least = least.min(off);
            }
        }
        least
    }

    /// `q` within the extents: itself, or the point on the edge it is past by rounding.
    fn within_rounding(&self, q: &State) -> Option<State> {
        let clamped = self.clamp(q.uv);
        let near = (0..2).all(|k| {
            (0..2).all(|axis| {
                let x = coord(&clamped, k, axis);
                (coord(&q.uv, k, axis) - x).abs() <= 16.0 * f64::EPSILON * (1.0 + x.abs())
            })
        });
        if near { self.onto_edges(q) } else { None }
    }

    /// `q`, or where it is past an edge the point of the intersection on that edge.
    fn onto_edges(&self, q: &State) -> Option<State> {
        let mut q = *q;
        // One edge of each surface at most twice over: a corner of both extents.
        for _ in 0..4 {
            let Some(Corr::Left { k, axis, at, uv }) = self.left(&q.uv) else {
                return Some(q);
            };
            let Corr::Done(e) = self.correct(uv, Fix::Edge { k, axis, at }) else {
                return None;
            };
            q = *e;
        }
        self.inside(&q.uv).then_some(q)
    }

    /// The seam `uv` is past: surface, axis.
    fn past_seam(&self, uv: &[Point2; 2]) -> Option<(usize, usize)> {
        (0..2)
            .flat_map(|k| (0..2).map(move |axis| (k, axis)))
            .find(|&(k, axis)| {
                let sd = self.side(k);
                let x = coord(uv, k, axis);
                sd.seam.get(axis).copied().unwrap_or(false) && (x < sd.lo(axis) || x > sd.hi(axis))
            })
    }

    /// `at`, on the seam of surface `k` across `axis` that `q` is past, on the seam's other
    /// side; `None` where it is not on it.
    fn lifted(&self, at: &[Point2; 2], q: &State, k: usize, axis: usize) -> Option<[Point2; 2]> {
        let sd = self.side(k);
        let (here, other) = if coord(&q.uv, k, axis) < sd.lo(axis) {
            (sd.lo(axis), sd.hi(axis))
        } else {
            (sd.hi(axis), sd.lo(axis))
        };
        if (coord(at, k, axis) - here).abs() > self.uv_tol(q, k, axis) {
            return None;
        }
        let mut over = *at;
        set_coord(&mut over, k, axis, other);
        Some(over)
    }

    /// The uv of a node at `st` on the other side of a seam it lies on, where the arc's uv
    /// velocity `vel` leaves across that seam.
    fn over_seam(&self, st: &State, vel: &[Vec2; 2]) -> Option<[Point2; 2]> {
        let next = State {
            uv: ahead(&st.uv, vel, self.res),
            ..*st
        };
        let (k, axis) = self.past_seam(&next.uv)?;
        self.lifted(&st.uv, &next, k, axis)
    }

    /// Whether the point of `q` lies on one of the arcs `found`: the pin's
    /// `SurfaceIntersector::is_point_on_curve` with the arcs' spans (the Hermite cubics of
    /// their vertices) for its curves. On one when the nearest span point is within the
    /// coincidence (the pin's `this_approx_tol_3d`), or within ten times it where the surfaces
    /// do not part between the two points ([`March::joined_to`], the pin's
    /// `is_point_on_curve_gap_checked`). Sampled: nothing proves the two are one curve
    /// (`Owed::TraceOnFoundCurve`).
    ///
    /// Beside a stated end on another sheet ([`TouchEnd::is_beside`]) only an arc's spans on that other
    /// sheet are asked: the end's own arcs come as near in space.
    fn on_found(&mut self, q: &State, found: &[Run]) -> Result<bool, SsiError> {
        let ends = (self.touch.iter()).filter(|t| self.is_beside(t, q.uv, q.p));
        let beside: Vec<TouchEnd> = ends.copied().collect();
        for r in found {
            self.budget.charge(1)?;
            self.stop.check()?;
            let near = r
                .verts
                .windows(2)
                .filter_map(|w| match w {
                    [a, b] => {
                        let b = b.arriving();
                        let span = Hermite::new(a.p, a.t, b.p, b.t);
                        let s = span.nearest(q.p);
                        let at = span.point(s);
                        let mid =
                            |k: usize| Some(*a.uv.get(k)? + (*b.uv.get(k)? - *a.uv.get(k)?) * s);
                        let uv = [mid(0)?, mid(1)?];
                        let own = |t: &TouchEnd| {
                            (at - t.point).length() <= t.reach() && !self.is_beside(t, uv, at)
                        };
                        if beside.iter().any(own) {
                            return None;
                        }
                        Some(((span.point(s) - q.p).length(), *a, b, span, s))
                    }
                    _ => None,
                })
                .min_by(|x, y| x.0.total_cmp(&y.0));
            let Some((dist, a, b, span, s)) = near else {
                continue;
            };
            if dist < self.tol {
                return Ok(true);
            }
            if dist < PIN_ON_CURVE * self.tol && self.joined_to(q, &a, &b, &span, s) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether a walk's first step from `a` to `b` lies on one of the arcs `found` (the pin's
    /// test of a trace's second point in `trace_curve_with`): `b` on one ([`March::on_found`]),
    /// and for a step `clipped` at the rim also the middle of its span (the Hermite cubic of
    /// the two points and their tangents along `sign`), put on the intersection by the
    /// corrector on the plane across the span there; a middle that does not solve is not on
    /// a curve.
    #[allow(clippy::too_many_arguments)]
    fn first_on_found(
        &mut self,
        a: &State,
        fa: &Frame,
        b: &State,
        fb: &Frame,
        sign: f64,
        clipped: bool,
        found: &[Run],
    ) -> Result<bool, SsiError> {
        if found.is_empty() || !self.on_found(b, found)? {
            return Ok(false);
        }
        if !clipped {
            return Ok(true);
        }
        let span = Hermite::new(a.p, fa.t * sign, b.p, fb.t * sign);
        let Some(n) = span.derivs(0.5).0.normalized() else {
            return Ok(false);
        };
        let [aa, ab] = a.uv;
        let [ba, bb] = b.uv;
        let guess = [aa + (ba - aa) * 0.5, ab + (bb - ab) * 0.5];
        let fix = Fix::Plane {
            x0: span.point(0.5),
            n: Vec3::from(n),
        };
        let Corr::Done(mid) = self.correct(guess, fix) else {
            return Ok(false);
        };
        self.on_found(&mid, found)
    }

    /// Whether the surfaces stay together between `q` and the point at `s` of the span from
    /// `a` to `b`: the pin's `is_point_on_curve_gap_checked`, their gap at the middle of the
    /// two points' uv on each surface under the sum of the two points' gaps. The span's point
    /// is put on the intersection by the march's corrector, on the plane across the span
    /// there (the pin drops the curve's point onto each surface); `false` where that does not
    /// solve (no evidence, as the pin's failed drop).
    fn joined_to(&self, q: &State, a: &Vert, b: &Vert, span: &Hermite, s: f64) -> bool {
        let Some(n) = span.derivs(s).0.normalized() else {
            return false;
        };
        let [aa, ab] = a.uv;
        let [ba, bb] = b.uv;
        let guess = [aa + (ba - aa) * s, ab + (bb - ab) * s];
        let fix = Fix::Plane {
            x0: span.point(s),
            n: Vec3::from(n),
        };
        let Corr::Done(c) = self.correct(guess, fix) else {
            return false;
        };
        let [qa, qb] = q.uv;
        let [ca, cb] = c.uv;
        self.state([qa + (ca - qa) * 0.5, qb + (cb - qb) * 0.5])
            .is_some_and(|mid| mid.gap < q.gap + c.gap)
    }

    /// The touch ends a walk meets itself: all but those with a crossing tied to them, which the
    /// curve passes by and no walk reaches ([`Self::tie`]).
    fn met_directly(&self) -> impl Iterator<Item = &TouchEnd> {
        (self.touch.iter().enumerate())
            .filter(|(k, _)| !self.tied.iter().any(|(e, _)| e == k))
            .map(|(_, t)| t)
    }

    /// The arms to look for a curve on at `t`: all four of a stated end the curves cross
    /// through ([`Self::crossed_through`]), none of any other end.
    fn arms_to_walk(&self, t: &TouchEnd) -> Vec<Vec3> {
        if self.crossed_through(t) {
            self.arms_inside(t).unwrap_or_default()
        } else {
            Vec::new()
        }
    }

    /// A point of the curve that leaves stated end `t` along its arm `d`, outside the end's
    /// proved disc and nearer to it than to any other end; `None` where none is found.
    fn on_arm(&mut self, t: &TouchEnd, d: Vec3) -> Result<Option<State>, SsiError> {
        let mut at = t.uv;
        let mut h = self.touch.iter().fold(self.hmax, |h, o| {
            let away = (o.point - t.point).length();
            if away > t.held { h.min(0.5 * away) } else { h }
        });
        // Each seam of each surface is crossed at most once.
        for _ in 0..=4 {
            let Some(st) = self.state(at) else {
                return Ok(None);
            };
            let [ja, jb] = &st.j;
            let (Some(va), Some(vb)) = (ja.velocity(d), jb.velocity(d)) else {
                return Ok(None);
            };
            let vel = [va, vb];
            if let Some(over) = self.over_seam(&st, &vel) {
                at = over;
                continue;
            }
            while h > 2.0 * t.held {
                self.budget.charge(1)?;
                self.stop.check()?;
                let x0 = t.point + d * h;
                let fix = Fix::Plane { x0, n: d };
                if let Corr::Done(q) = self.correct(ahead(&at, &vel, h), fix) {
                    let way = q.p - t.point;
                    // Beside its own arm, not carried on to another's.
                    if way.dot(d) >= 0.99 * way.length() {
                        return Ok(Some(*q));
                    }
                }
                h *= 0.5;
            }
            return Ok(None);
        }
        Ok(None)
    }

    /// Whether `p`, the point of both surfaces at `uv`, lies in the proved disc of the stated end `t`
    /// on the sheets it is proved on ([`TouchEnd::holds`]): another sheet of a folded net may pass
    /// as near.
    fn in_disc(&self, t: &TouchEnd, uv: [Point2; 2], p: Point3) -> bool {
        t.holds([self.side(0).s, self.side(1).s], uv, p)
    }

    /// [`TouchEnd::is_beside`] of the march's surfaces.
    fn is_beside(&self, t: &TouchEnd, uv: [Point2; 2], p: Point3) -> bool {
        t.is_beside([self.side(0).s, self.side(1).s], uv, p)
    }

    /// Whether `p`, at `uv`, lies in a stated end's proved disc ([`TouchEnd::held`]) and on no other
    /// sheet than it is proved on.
    fn by_stated(&self, uv: [Point2; 2], p: Point3) -> bool {
        (self.touch.iter())
            .any(|t| t.held > 0.0 && (p - t.point).length() <= t.held && !self.is_beside(t, uv, p))
    }

    /// The seeds on the extents' sides inside a stated end's proved disc, by end: where the
    /// surfaces' own gap turns the curve aside from the end and it leaves the extents short of it
    /// (row PF7109: 3e-3 short at a round of 0.25). A seed within the end's own reach is the end.
    fn crossings_by_ends(&self) -> Vec<(usize, usize)> {
        let mut out = Vec::new();
        for (k, t) in self.touch.iter().enumerate() {
            for (i, s) in self.seeds.iter().enumerate() {
                if s.rim.is_some()
                    && !s.used
                    && (s.point - t.point).length() <= t.held
                    && !self.is_beside(t, s.uv, s.point)
                {
                    out.push((k, i));
                }
            }
        }
        out
    }

    /// Whether the crossings `rim` of the rim of stated end `t`'s proved disc by the curves found are
    /// one by each of the arms `inside` and no more, each being the arm's of the four that it is proved
    /// nearest to ([`AtRim::arm`]): the rim has one curve across it an arm ([`TouchEnd::held`]).
    fn one_by_each(&self, t: &TouchEnd, inside: &[Vec3], rim: &[AtRim]) -> bool {
        let Some((dirs, _)) = self.state(t.uv).and_then(|st| null_directions(&st)) else {
            return false;
        };
        let mut left = inside.to_vec();
        for at in rim {
            let arm = at.arm(&dirs);
            let Some(i) = arm.and_then(|arm| left.iter().position(|w| *w == arm)) else {
                return false;
            };
            left.swap_remove(i);
        }
        left.is_empty()
    }

    /// The refusal `e` met before the curves of the ends in [`Self::accounted`] are held to their arms
    /// ([`Self::all_by_each`]): it leaves the first of them owing them ([`touch_end::owing`]).
    fn still_owing(&self, e: SsiError) -> SsiError {
        let ends = self.accounted.iter().filter_map(|&k| self.touch.get(k));
        touch_end::owing(e, ends)
    }

    /// Whether the curves `branches`, as they are answered, cross the rim of stated end `t`'s proved
    /// disc once by each arm that leads into the extents, and no more. All their crossings are found, off
    /// their control points ([`Branch::crosses`]): one that comes into the disc and leaves it between
    /// two of the walk's points is seen, however the curve runs there. A curve on another sheet that
    /// comes back there crosses nothing of the end's ([`Branch::crosses_rim`]).
    // perf: the control points of each span of every curve, beside a stated end alone.
    fn all_by_each(&self, t: &TouchEnd, branches: &[Branch], swapped: bool) -> bool {
        let surfaces = [self.side(0).s, self.side(1).s];
        let rims: Option<Vec<Vec<AtRim>>> = (branches.iter())
            .map(|b| b.crosses_rim(surfaces, t, swapped))
            .collect();
        match (self.arms_inside(t), rims) {
            (Some(inside), Some(rims)) => self.one_by_each(t, &inside, &rims.concat()),
            _ => false,
        }
    }

    /// The null directions of touch end `t`'s form that lead from it into both extents, unit;
    /// `None` where one runs along a side the end stands on nearer than its direction is known.
    fn arms_inside(&self, t: &TouchEnd) -> Option<Vec<Vec3>> {
        let st = self.state(t.uv)?;
        let b = branches(&st)?;
        let [d1, d2] = b.dirs;
        let mut out = Vec::new();
        for w in [d1, -d1, d2, -d2] {
            let mut inside = true;
            for (k, j) in st.j.iter().enumerate() {
                let sd = self.side(k);
                let v = j.velocity(w)?;
                for (axis, x, along) in [(0, v.x, j.su), (1, v.y, j.sv)] {
                    if sd.seam.get(axis).copied().unwrap_or(false) {
                        continue;
                    }
                    for (edge, inward) in [(sd.lo(axis), x), (sd.hi(axis), -x)] {
                        let mut at = t.uv;
                        set_coord(&mut at, k, axis, edge);
                        let at = if k == 0 { at[0] } else { at[1] };
                        if (sd.s.point(at) - t.point).length() > NEAR * t.err {
                            continue;
                        }
                        if inward.abs() * along.length() <= b.off + self.res / t.held {
                            return None;
                        }
                        inside &= inward > 0.0;
                    }
                }
            }
            if inside {
                out.push(w);
            }
        }
        Some(out)
    }

    /// Each arc that starts or ends at a crossing tied to a stated end ([`Self::tied`]) carried on
    /// to it by one span, which takes the place of what the arc has inside the disc about the end
    /// where the surfaces are proved within the resolution of each other ([`TouchEnd::held`]): the
    /// curve turns aside from the end there, and a span from the crossing would have a corner. The
    /// touch's form says how many arms leave the end into the extents, and along which directions:
    /// each tied crossing is the end of one arc, each arc runs out of the disc by an arm of its
    /// own, and no arm is left over. An end the survey left squares to ([`TouchEnd::owes`]) is held
    /// to the same with no crossing beside it: a curve whose every seed was there is not passed over.
    /// So is one the curves cross through ([`Self::crossed_through`]), which a walk may join from inside
    /// its disc or pass a used seed at.
    /// It has as many arcs ending at the sides as the curves are proved to have ends there
    /// ([`TouchEnd::crossed`]), so a piece with both of its ends on them is not either. The arms are the
    /// form's at the end, the arc's side the arm nearest where it first stands outside the disc.
    ///
    /// # Errors
    ///
    /// [`SsiError::NodeArms`] where the crossings and the arms do not match one to one, or no span
    /// is proved to follow an arc into the disc ([`Self::join_by`]). That each arm has one curve across
    /// the disc's rim is read off the curves once they are made ([`Self::all_by_each`]).
    fn tie(&mut self, runs: &mut [Run]) -> Result<(), SsiError> {
        for (k, t) in self.touch.iter().enumerate() {
            // the ends of arcs at a side inside the disc, by arc
            let at_side = |cut: Cut, v: Option<&Vert>| {
                let here =
                    |v: &Vert| (v.p - t.point).length() <= t.held && !self.is_beside(t, v.uv, v.p);
                matches!(cut, Cut::Rim(_)) && v.is_some_and(here)
            };
            let mut ends = Vec::new();
            for (r, run) in runs.iter().enumerate() {
                if at_side(run.start, run.verts.first()) {
                    ends.push((r, true));
                }
                if at_side(run.end, run.verts.last()) {
                    ends.push((r, false));
                }
            }
            let refuse = SsiError::NodeArms { at: t.point };
            // The arcs of a march gone on with have no end left in the disc of an end that has all
            // of its arms.
            if self.accounted.contains(&k) {
                if ends.is_empty() {
                    continue;
                }
                return Err(refuse);
            }
            // every crossing seeded there is the end of an arc of its own
            let seeded = (self.tied.iter())
                .filter(|(e, _)| *e == k)
                .filter_map(|&(_, i)| self.seeds.get(i));
            for s in seeded {
                let here = ends.iter().filter(|&&(r, first)| {
                    let vs = runs.get(r).map(|run| &run.verts);
                    let v = vs.and_then(|vs| if first { vs.first() } else { vs.last() });
                    v.is_some_and(|v| {
                        (v.p - s.point).length() <= NEAR * self.tol && !self.is_beside(t, v.uv, v.p)
                    })
                });
                if here.count() != 1 {
                    return Err(refuse);
                }
            }
            if ends.is_empty() && !t.owes && !self.crossed_through(t) {
                continue;
            }
            if t.owes && ends.len() != t.crossed {
                return Err(refuse);
            }
            let mut left = self.arms_inside(t).ok_or(refuse)?;
            self.accounted.push(k);
            if ends.is_empty() {
                continue;
            }
            if left.len() != ends.len() {
                return Err(refuse);
            }
            let outside = |v: &Vert| (v.p - t.point).length() > t.held;
            for (r, first) in ends {
                let run = runs.get_mut(r).ok_or(refuse)?;
                if first {
                    run.turn_round();
                }
                // its last vertex outside the disc, and the one after it, inside
                let last = run.verts.iter().rposition(outside).ok_or(refuse)?;
                let (Some(&from), Some(&next)) = (run.verts.get(last), run.verts.get(last + 1))
                else {
                    return Err(refuse);
                };
                // the nearest of all four directions, which must be an arm not yet taken
                let st = self.state(t.uv).ok_or(refuse)?;
                let (dirs, _) = null_directions(&st).ok_or(refuse)?;
                let out = from.p - t.point;
                let arm = (dirs.into_iter())
                    .max_by(|x, y| x.dot(out).total_cmp(&y.dot(out)))
                    .ok_or(refuse)?;
                let taken = left.iter().position(|w| *w == arm).ok_or(refuse)?;
                left.swap_remove(taken);
                run.verts.truncate(last + 1);
                let at = self.join_by(k, run, next, arm)?.ok_or(refuse)?;
                run.end = Cut::Node(self.made_node(&at, NodeKind::Crossing));
                if first {
                    run.turn_round();
                }
            }
        }
        Ok(())
    }

    /// The arc `run`, whose last vertex stands outside the proved disc of the stated end `k` and
    /// whose next, `next`, inside it, carried on to the end by one span that arrives along `arm`
    /// (its direction out of the end): the end's state, or `None` where no such span is proved.
    ///
    /// It leaves the arc at a vertex from where one curve alone runs into the disc
    /// ([`Strip::into_disc`]) and the span stays with it, over the strip or inside the disc, on
    /// both surfaces within the bar a span is held to. A vertex may be too near: the curve already
    /// turns aside there, out of the extents, and so would the span. Then an earlier one is tried.
    /// Or too far for the proof: then one on the way from it to the disc. Between a vertex too far
    /// and one too near the curve's point halfway is tried, until the two are one point.
    // perf: one proof per point tried, each up to 32 by 32 enclosures of a surface.
    fn join_by(
        &mut self,
        k: usize,
        run: &mut Run,
        mut next: Vert,
        arm: Vec3,
    ) -> Result<Option<State>, SsiError> {
        let Some(t) = self.touch.get(k).copied() else {
            return Ok(None);
        };
        // the nearest vertex found too far, which the arc keeps, and the farthest too near
        let (mut far, mut near): (Option<Vert>, Option<Vert>) = (None, None);
        while let Some(&from) = run.verts.last() {
            let Some((end, at)) = self
                .state(from.uv)
                .and_then(|st| self.touch_vert(&st, &t, -arm))
            else {
                return Ok(None);
            };
            if !self.stays(&from, &end) {
                near = Some(from);
                run.verts.pop();
                let Some(far) = far else { continue };
                let Some(m) = self.mid_vert(&far, &from.arriving())? else {
                    return Ok(None);
                };
                if (m.p - far.p).length().min((from.p - m.p).length()) <= self.res {
                    return Ok(None);
                }
                run.verts.push(m);
                continue;
            }
            let s = [self.side(0).s, self.side(1).s];
            if let Some(strip) = Strip::into_disc(s, &t, from.uv, next.p) {
                self.alone.push((k, strip));
                if self.tied_span(&from, &end) && self.tied_bound(&from, &end).is_some() {
                    run.verts.push(end);
                    return Ok(Some(at));
                }
                self.alone.pop();
            }
            let to = near.unwrap_or(next);
            let Some(m) = self.mid_vert(&from, &to.arriving())? else {
                return Ok(None);
            };
            if (m.p - from.p).length().min((to.p - m.p).length()) <= self.res {
                return Ok(None);
            }
            if (m.p - t.point).length() > t.held {
                far = Some(from);
                run.verts.push(m);
            } else {
                next = m;
            }
        }
        Ok(None)
    }

    /// The touch end ahead of `st` within two steps `h` along `dir`, and its distance. Two curves
    /// that cross at a stated end ([`Self::crossed_through`]) pass it beside it, by nearly the size of
    /// its proved disc where the nets stand apart at the touch, and head less and less for it: such
    /// an end is ahead while the way leads into the disc ([`into_disc`], row PF9740), and from inside
    /// it however short the step: the curve turns there, onto the other one's arm, on a radius of
    /// the nets' gap, not of the surfaces.
    fn touch_ahead(&self, st: &State, dir: Vec3, h: f64) -> Option<(TouchEnd, f64)> {
        self.met_directly().find_map(|t| {
            let d = t.point - st.p;
            let dist = d.length();
            let heads = dist <= 2.0 * h && d.dot(dir) >= 0.7 * dist;
            let leads = || {
                dist <= (2.0 * h).max(t.held)
                    && into_disc(t, d, dir).is_some()
                    && self.crossed_through(t)
                    && (dist > t.held || self.in_disc(t, st.uv, st.p))
            };
            let ahead = dist > 0.0 && (heads || leads()) && !self.is_beside(t, st.uv, st.p);
            ahead.then_some((*t, dist))
        })
    }

    /// Whether all four arms of the stated end `t` lead into the extents: two curves cross there, and
    /// each is to run on along its own line. With fewer, one that passes the end by is all there is
    /// beside it, and is answered as it runs.
    // perf: one reading of the end's form, only where a walk is beside a stated end.
    fn crossed_through(&self, t: &TouchEnd) -> bool {
        t.held > 0.0 && self.arms_inside(t).is_some_and(|arms| arms.len() == 4)
    }

    /// The seeds on the last span of an arc, from `st` along `d0` into touch end `t` at its
    /// vertex `end`, taken as used, as a step's are; one already used there is a second arc along
    /// the same curve, the march's stall. The seeds within the end's reach are the end's
    /// own (taken at the start).
    fn touch_seeds(
        &mut self,
        st: &State,
        d0: Vec3,
        t: &TouchEnd,
        end: &Vert,
    ) -> Result<(), SsiError> {
        let c = Hermite::new(st.p, d0, t.point, end.t);
        for (_, i) in self.seeds_near(&c, &st.uv, &end.uv) {
            let Some(s) = self.seeds.get(i) else { continue };
            if self.owns(t, s.uv, s.point) || (s.point - st.p).length() <= NEAR * self.tol {
                continue;
            }
            if s.taken() {
                return Err(stalled(s.point, (t.point - st.p).length()));
            }
            self.use_seed(i);
        }
        Ok(())
    }

    /// Whether the point `p` (a seed's, at `uv`) is touch end `t`'s own: on the sheets a stated end is
    /// proved on ([`TouchEnd::is_beside`]), and within its reach, or, at a
    /// crossing corner of both nets, inside the square about it of `p`'s distance (and the
    /// coincidence) over which the one-sided jets prove the nets within the resolution of
    /// each other ([`touch_end::covered`], row PF2546). No branch is resolved from the end
    /// there: every point of that square is within the resolution of both surfaces, as the
    /// survey's node judge reads a refusal there (row PF2542). The square is the whole of
    /// it about the end, not a strip toward `p`: along a branch's arm the nets stay within
    /// the resolution of each other far past where the branch is resolved across it.
    fn owns(&self, t: &TouchEnd, uv: [Point2; 2], p: Point3) -> bool {
        if self.is_beside(t, uv, p) {
            return false;
        }
        let d = (t.point - p).length();
        if d <= NEAR * t.err {
            return true;
        }
        // perf: one corner certificate per seed and touch end at a crossing corner (an
        // is-corner knot check otherwise), and per seed beside a last span into one.
        let surfaces = [self.side(0).s, self.side(1).s];
        touch_end::covered(surfaces, t, t.point, d + self.tol, self.res)
    }

    /// The arms of touch end `t` ([`Self::arms`]'s entry): empty where it is no crossing
    /// corner.
    fn arms_of(&self, t: &TouchEnd) -> &[Arm] {
        self.touch
            .iter()
            .position(|o| o == t)
            .and_then(|i| self.arms.get(i))
            .map_or(&[], Vec::as_slice)
    }

    /// The point `p`, `dist` from touch end `t`, lies in a wedge about it proved clear of
    /// the curve ([`Clear`]) outside the radius the proof holds from, and the hairpin the
    /// wedge forces is not [`Hairpin::Open`]: a span from `p` to the end crosses the wedge
    /// where no curve point lies. A [`Hairpin::Sampled`] wedge marks the answer sampled.
    fn pinched(&mut self, t: &TouchEnd, p: Point3, dist: f64) -> bool {
        let hairpin = self
            .touch
            .iter()
            .position(|o| o == t)
            .and_then(|i| self.clear.get(i))
            .and_then(|w| {
                w.iter()
                    .find(|c| c.hairpin != Hairpin::Open && dist > c.within && c.holds(p - t.point))
                    .map(|c| c.hairpin)
            });
        // Owed::KnotRayStrand (ruled 12-10, fallback (c)): the walk goes on as the pin's
        // march does where a strand by a knot ray is not proved.
        self.sampled_hairpin |= hairpin == Some(Hairpin::Sampled);
        hairpin.is_some()
    }

    /// The reach of touch end `t`'s node bound ([`node_reach`]'s cap at its point).
    fn touch_cap(&self, t: &TouchEnd) -> f64 {
        node_reach(self.tol, t.point.max_dimension()).1
    }

    /// The touch end whose reach holds `st`: the walk has arrived.
    fn touch_within(&self, st: &State) -> Option<TouchEnd> {
        self.met_directly()
            .find(|t| (t.point - st.p).length() <= t.err && !self.is_beside(t, st.uv, st.p))
            .copied()
    }

    /// The last vertex of an arc that arrives at touch end `t` from `st` along about the unit
    /// `d`, and the state at it, whose node ([`NodeKind::Crossing`]: the branches through it
    /// are joined there) is made once the arc ends there. An end on a
    /// periodic seam is read on the seam's side nearer `st`, so the last span does not cross
    /// the period.
    fn touch_vert(&self, st: &State, t: &TouchEnd, d: Vec3) -> Option<(Vert, State)> {
        let mut uv = t.uv;
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                if !sd.seam.get(axis).copied().unwrap_or(false) {
                    continue;
                }
                let (lo, hi) = (sd.lo(axis), sd.hi(axis));
                let (x, from) = (coord(&uv, k, axis), coord(&st.uv, k, axis));
                let near = self.uv_tol(st, k, axis);
                let other = if (x - lo).abs() <= near {
                    hi
                } else if (hi - x).abs() <= near {
                    lo
                } else {
                    continue;
                };
                if (other - from).abs() < (x - from).abs() {
                    set_coord(&mut uv, k, axis, other);
                }
            }
        }
        // The arc ends at the node to the bit: the proved crossing node the touch end stands on
        // where there is one (it is the node [`Self::made_node`] answers, row PF2110), else the
        // end's own point (the state's evaluation lies a rounding apart).
        let p = self
            .nodes
            .iter()
            .map(|n| n.point)
            .find(|q| (*q - t.point).length() <= NEAR * self.tol)
            .unwrap_or(t.point);
        // At a crossing corner of both nets the curve arrives along the arm nearest `d`,
        // read from that arm's quadrants (row PF2546): the one-sided forms differ from
        // sector to sector, and one quadrant's null directions are no branch's in the others.
        let arm = self
            .arms_of(t)
            .iter()
            .max_by(|x, y| (-x.d).dot(d).total_cmp(&(-y.d).dot(d)));
        let mut at = match arm {
            Some(a) => self.state_from(uv, a.sides)?,
            None => self.state(uv)?,
        };
        at.p = p;
        // Elsewhere the curve arrives along the null direction nearest `d` (the branches
        // through a tangency cross along them, as at a node); a touch along a line has none.
        let d = match arm {
            Some(a) => -a.d,
            None => null_directions(&at)
                .and_then(|(dirs, _)| {
                    dirs.into_iter()
                        .filter(|w| w.dot(d) > 0.0)
                        .max_by(|x, y| x.dot(d).total_cmp(&y.dot(d)))
                })
                .unwrap_or(d),
        };
        // At a torus/cylinder tacnode's contact (row PF5124) every half-branch arrives along
        // the cylinder's axis, the pin's closed-form tangent there
        // (`step_on_torus_cylinder_tacnode` at `x = 0`). The surfaces' relative second form is
        // semi-definite there, and the null direction read from it lay 3.9e-3 rad off the
        // axis, so a span into the contact left its branch in proportion to its length.
        let d = match self.tacnode.filter(|c| c.star() == t.point) {
            Some(c) if c.axis().dot(d) >= 0.0 => c.axis(),
            Some(c) => -c.axis(),
            // A parting's curves arrive along its line, against the way they leave.
            None => t.along.map_or(d, |l| -l),
        };
        let [ja, jb] = at.j;
        let v = Vert {
            p,
            uv,
            t: d,
            vel: [ja.velocity(d)?, jb.velocity(d)?],
            node: Some(t.by),
            arrive: None,
            sided: false,
            limited: None,
        };
        Some((self.arriving_on_its_side(st, t, &at, v), at))
    }

    /// The vertex `v` of an arc that arrives at the stated end `t` from `st`, inside the end's proved
    /// disc or on the way into it, as the last span may arrive there.
    ///
    /// A line of a surface's parameters no span runs across (a periodic seam, a side of the extent, a knot line spans
    /// are cut at: [`Self::cell`]) may pass through the end, and the curve, which the nets' gap turns
    /// aside from the end, may stand on the other side of it than the arm it belongs to. A span
    /// along that arm would come to the line from beyond, and no vertex can cut it there: the span
    /// stands for the section over the disc and the curve does not follow it. Over the disc the two
    /// surfaces are within the resolution of each other, so any way there is as good: the span then
    /// arrives along the line itself, of all the ways that stay on its own side the one nearest the
    /// arm (row PF13366). `v` as it is where the arm's own way stays, or no line's does.
    fn arriving_on_its_side(&self, st: &State, t: &TouchEnd, at: &State, v: Vert) -> Vert {
        if t.held <= 0.0 {
            return v;
        }
        let third = (v.p - st.p).length() / 3.0;
        // whether the span's last control point is in the cell its ends are in
        let stays = |v: &Vert, k: usize, axis: usize| {
            let end = coord(&v.uv, k, axis);
            let (lo, hi) = self.cell(k, axis, coord(&st.uv, k, axis), end);
            let before = end - certify::comp(v, k, axis) * third;
            (lo..=hi).contains(&before)
        };
        let sides = [(0, 0), (0, 1), (1, 0), (1, 1)];
        let along = |&(k, axis): &(usize, usize)| {
            if stays(&v, k, axis) {
                return None;
            }
            let j = at.j.get(k)?;
            let line = if axis == 0 { j.sv } else { j.su }.normalized()?.as_vec();
            let line = if line.dot(v.t) < 0.0 { -line } else { line };
            let [ja, jb] = at.j;
            let mut vel = [ja.velocity(line)?, jb.velocity(line)?];
            // none across the line, to the bit
            let across = vel.get_mut(k)?;
            if axis == 0 {
                across.x = 0.0;
            } else {
                across.y = 0.0;
            }
            let on = Vert { t: line, vel, ..v };
            sides
                .iter()
                .all(|&(k, axis)| stays(&on, k, axis))
                .then_some(on)
        };
        (sides.iter().filter_map(along))
            .max_by(|x, y| x.t.dot(v.t).total_cmp(&y.t.dot(v.t)))
            .unwrap_or(v)
    }

    /// Whether a seed lies beside the last span of an arc from `st` along `d0` into touch end
    /// `t` at its vertex `end`: nearer it than a 64th of the chord but not on it, with the
    /// allowance a span into a node has ([`Self::seeds_at_node`], the end's `err` for the
    /// node's), and not the end's own or `st`'s own seed ([`Self::touch_seeds`]). The span is
    /// then off the curve by more than its bound allowed and would pass the seed, as a step's
    /// ([`Self::seed_beside`]): a shorter step meets it first (row PF1894). The step bound at
    /// `st` reads the curvature there alone; the span into a touch end is not a step the
    /// corrector checks, and near the tangency the curve turns faster than at `st`.
    fn touch_beside(&self, st: &State, d0: Vec3, t: &TouchEnd, end: &Vert) -> bool {
        let c = Hermite::new(st.p, d0, t.point, end.t);
        let r = NEAR * self.tol;
        let wide = (t.point - st.p).length() / 64.0;
        wide > r
            && self
                .seeds_within(&c, &st.uv, &end.uv, wide)
                .into_iter()
                .any(|(_, d, i)| {
                    self.seeds.get(i).is_some_and(|s| {
                        let x = (s.point - t.point).length();
                        let own = self.owns(t, s.uv, s.point) || (s.point - st.p).length() <= r;
                        let off = t.err.min(t.err * t.err / x);
                        !own && d > r + off
                    })
                })
    }

    /// Whether the way from `st` to the stated end `t`, at its vertex `end`, leads to another sheet than
    /// `st`'s, asked from farther than the end's own reach ([`TouchEnd::reach`]), inside which the end's
    /// sheets say it: the surfaces' points halfway along it in the parameters stand off its middle by
    /// half its length. A shorter step then comes near enough to be told.
    fn strays(&self, st: &State, end: &Vert, t: &TouchEnd) -> bool {
        let far = (end.p - st.p).length();
        if t.sheets.is_none() || far <= t.reach() {
            return false;
        }
        let mid = st.p + (end.p - st.p) * 0.5;
        (st.uv.iter().zip(&end.uv).enumerate()).any(|(k, (p, q))| {
            let at = self.side(k).s.point(*p + (*q - *p) * 0.5);
            (at - mid).length() > 0.5 * far
        })
    }

    /// The node ahead of `st` within two steps `h` along `dir`, the slot it arrives by and
    /// its distance.
    fn node_ahead(&self, st: &State, dir: Vec3, h: f64) -> Option<(usize, usize, f64)> {
        for (n, node) in self.nodes.iter().enumerate() {
            let d = node.point - st.p;
            let dist = d.length();
            if dist > 0.0 && dist <= 2.0 * h && d.dot(dir) >= 0.7 * dist {
                let back = d * (-1.0 / dist);
                let slot = node
                    .slots
                    .iter()
                    .enumerate()
                    .fold((0, f64::NEG_INFINITY), |b, (i, (s, _))| {
                        let c = s.dot(back);
                        if c > b.1 { (i, c) } else { b }
                    })
                    .0;
                return Some((n, slot, dist));
            }
        }
        None
    }

    /// Where a node or a touch end at `uv`, `dist` ahead of `st` along `sign` times its frame
    /// `fr`'s tangent, lies on the extents as the walk comes to it: its uv, on a seam axis the
    /// copy the walk's own velocity leads to (a node on the seam has one on either side). `None`
    /// where that copy is past a seam: the curve crosses the seam before the node, and a span
    /// straight to it would run the whole period back in uv (row PF7507).
    fn end_uv_from(
        &self,
        st: &State,
        fr: &Frame,
        sign: f64,
        mut uv: [Point2; 2],
        dist: f64,
    ) -> Option<[Point2; 2]> {
        for (k, v) in fr.vel.iter().enumerate() {
            let sd = self.side(k);
            for axis in 0..2 {
                if !sd.seam.get(axis).copied().unwrap_or(false) {
                    continue;
                }
                let (lo, hi) = (sd.lo(axis), sd.hi(axis));
                let rate = sign * if axis == 0 { v.x } else { v.y };
                let x = coord(&uv, k, axis);
                let off = coord(&st.uv, k, axis) + rate * dist - x;
                if off.abs() <= 0.5 * (hi - lo) {
                    continue;
                }
                let (edge, past) = if off > 0.0 {
                    (hi, x - lo)
                } else {
                    (lo, hi - x)
                };
                if past > self.uv_tol(st, k, axis) {
                    return None;
                }
                set_coord(&mut uv, k, axis, edge);
            }
        }
        Some(uv)
    }

    /// The march from `st` along `sign` times `n_A x n_B` until it ends (module docs), as
    /// runs cut at seams. `first` is a vertex before `st` (a node it left) with the step
    /// taken from it. `found` holds the arcs the march has made so far: a walk from a seed
    /// whose first step lies on one of them is dropped under the sampled rule (no runs,
    /// `Owed::TraceOnFoundCurve`), as the pin drops a trace whose second point does.
    fn walk(
        &mut self,
        mut st: State,
        sign: f64,
        start: Cut,
        start_seed: Option<usize>,
        first: Option<(Vert, f64)>,
        found: &[Run],
    ) -> Result<Vec<Run>, SsiError> {
        let from_seed = first.is_none();
        let mut runs = Vec::new();
        let mut verts = Vec::new();
        let mut last_h = None;
        if let Some((v, h)) = first {
            verts.push(v);
            last_h = Some(h);
        }
        // A start on a crease reads the piece the curve heads into (row PF2261).
        st = self.headed(&st, sign);
        let fr0 = frame(&st).ok_or_else(|| stalled(st.p, last_h.unwrap_or(0.0)))?;
        verts.push(Self::vert(&st, &fr0, sign));
        let mut run_start = start;
        let mut steps = 0_usize;
        // The seam the walk was last moved across, until it takes a step inside.
        let mut crossed: Option<(usize, usize)> = None;
        // A walk that left a node keeps what its first step met ([`Self::leave_node`]).
        if from_seed && start != Cut::Start {
            self.met.clear();
        }
        loop {
            if steps >= MAX_WALK_STEPS {
                return Err(stalled(st.p, last_h.unwrap_or(0.0)));
            }
            let fr = frame(&st).ok_or_else(|| stalled(st.p, last_h.unwrap_or(0.0)))?;
            let dir = fr.t * sign;
            let bound = self.bound(&fr);
            // perf: one bisection of plane solves (about 30) per hairpin, where the turn bound
            // is below the resolution (once in the scx-ssi, scx-boolean and scx-offset suites).
            // A turn tighter than a step at the resolution can follow (row PF2550): crossed in
            // two solved spans ([`Self::hairpin`]), decided from the curvature before any step.
            if bound < self.res
                && let Some((q, qfr, far, ffr)) =
                    self.hairpin(&st, &fr, sign, verts.iter().rev().nth(1))
            {
                for (a, fa, b, fb) in [(&st, &fr, &q, &qfr), (&q, &qfr, &far, &ffr)] {
                    for (_, i) in self.seeds_on(a, fa, b, fb, sign) {
                        let Some(s) = self.seeds.get(i) else { continue };
                        if s.taken() {
                            return Err(stalled(s.point, bound));
                        }
                        self.use_seed(i);
                    }
                }
                verts.push(Self::vert(&q, &qfr, sign));
                verts.push(Self::vert(&far, &ffr, sign));
                last_h = Some((far.p - q.p).length());
                st = far;
                steps += 2;
                continue;
            }
            let mut h = last_h.map_or(bound, |l: f64| bound.min(2.0 * l));
            // A touch end ahead: halfway first, then the arc ends on it (row PF1102), unless a
            // seed lies beside that last span: then halfway again, as to a node (PF1894).
            // Not one past a seam: a step meets the seam first (`end_uv_from`).
            let mut coming = None;
            if let Some((t, dist)) = self
                .touch_ahead(&st, dir, h)
                .filter(|(t, dist)| self.end_uv_from(&st, &fr, sign, t.uv, *dist).is_some())
            {
                // A crossing-corner end is joined only from within its node bound's reach (row
                // PF2550): the pair of its arms the slope term pinches off turns back short of it.
                // perf: up to log2(dist / cap) more halvings per corner arrival (49 on the slot
                // pair).
                // Nor across a wedge about it proved clear of the curve (row PF2533): a strand
                // there turns back short of the end (a hairpin) or bends out of the wedge on
                // its way in, so the walk goes on.
                // Nor is a stated end joined from outside the disc its span is proved in
                // ([`TouchEnd::held`]): the curve may leave the extents short of the end there,
                // and that crossing is then carried on to it ([`Self::tie`]).
                // Of two that cross there ([`Self::crossed_through`]) each is joined from inside the
                // disc however short the step. Halfway is past the disc where the curve passes the
                // end by more than half the disc's size, and on along another arm: such a step ends
                // inside the rim (row PF9740). The curve bends away from the end, so it comes no
                // nearer than its tangent.
                // perf: up to log2(dist / held) more halvings per arrival at a stated end.
                let through = self.crossed_through(&t);
                coming = through.then_some(t);
                // A step is no shorter than the resolution, so one from just outside the rim ends
                // farther in, no farther than where the curve is nearest the end.
                let least = self.res.min((t.point - st.p).dot(dir));
                let halfway = into_disc(&t, t.point - st.p, dir)
                    .filter(|_| through && dist > t.held)
                    .map_or(0.5 * dist, |h| (0.5 * dist).min(h).max(least));
                if (dist > h && !(through && self.in_disc(&t, st.uv, st.p)))
                    || (t.held > 0.0 && dist > t.held)
                    || (!self.arms_of(&t).is_empty() && dist > self.touch_cap(&t))
                    || self.pinched(&t, st.p, dist)
                {
                    h = h.min(halfway);
                } else {
                    let d = (t.point - st.p) * (1.0 / dist);
                    let (v, at) = self
                        .touch_vert(&st, &t, d)
                        .ok_or_else(|| stalled(st.p, h))?;
                    // Beside a seam that runs through a stated end the curve may be on its way over to
                    // the other side, too steep for the last span to turn back within its cell: the
                    // cut of its velocities that keeps it there ([`Self::limit`]) takes the end's too,
                    // and the span leaves the surfaces (row PF13366: 2e-5 off, 7.2e-3 from the end of
                    // a curve that crosses the seam at 6.6e-3). The walk goes on, over the seam, and
                    // the end is joined from the other side. A line that lies between the
                    // two is no such case: the span is cut there.
                    let over =
                        t.held > 0.0 && (verts.last()).is_some_and(|from| !self.keeps_in(from, &v));
                    if over || self.touch_beside(&st, dir, &t, &v) || self.strays(&st, &v, &t) {
                        h = h.min(halfway);
                    } else {
                        let n = self.made_node(&at, NodeKind::Crossing);
                        self.touch_seeds(&st, dir, &t, &v)?;
                        verts.push(v);
                        runs.push(Run {
                            verts,
                            start: run_start,
                            end: Cut::Node(n),
                        });
                        return Ok(runs);
                    }
                }
            }
            // A node at such an end is the end, whose step is chosen above: halved again as for a node of
            // its own, it falls short of the resolution outside the disc.
            let ahead = self.node_ahead(&st, dir, h).filter(|&(n, ..)| {
                let at = |t: &TouchEnd, p: Point3| (p - t.point).length() <= NEAR * t.err;
                !(coming.as_ref()).is_some_and(|t| self.node_point(n).is_some_and(|p| at(t, p)))
            });
            if let Some((_, _, dist)) = ahead
                && dist > h
            {
                // Halfway first, so the span to the node is within a step's bound.
                h = 0.5 * dist;
            } else if let Some((n, slot, dist)) = ahead
                // Else a seam lies before the node: a step meets it, and the walk comes to the
                // node from its other side.
                && let Some(uv) = self
                    .nodes
                    .get(n)
                    .and_then(|r| self.end_uv_from(&st, &fr, sign, r.uv, dist))
            {
                if self
                    .nodes
                    .get(n)
                    .and_then(|r| r.slots.get(slot))
                    .is_none_or(|s| s.1)
                {
                    return Err(stalled(st.p, h));
                }
                // The slot points out of the node: the arc arrives along its reverse.
                let t = self
                    .nodes
                    .get(n)
                    .and_then(|r| r.slots.get(slot))
                    .map_or(dir, |s| -s.0);
                let nv = Vert {
                    uv,
                    ..self.node_vert(n, t).ok_or_else(|| stalled(st.p, h))?
                };
                // The seeds the last span passes (a piece edge between the vertex and the
                // node), used as a step's are. One beside it is met by a shorter step first.
                let last = Hermite::new(st.p, dir, nv.p, nv.t);
                if let Some(on) = self.seeds_at_node(n, &last, &st.uv, &nv.uv) {
                    self.use_slot(n, slot);
                    for i in on {
                        self.use_seed(i);
                    }
                    verts.push(nv);
                    runs.push(Run {
                        verts,
                        start: run_start,
                        end: Cut::Node(n),
                    });
                    return Ok(runs);
                }
                h = 0.5 * dist;
            }
            // A crease ahead where the curve turns (the pin's `corner_at_stall`, #26561): the
            // step ends on the knot line, and the walk goes on from the same point read from
            // the piece beyond it, one branch with a corner there (`Vert::arrive`). Decided
            // from the geometry before the step, not after a failed one: no step can cross a
            // turn wider than `COS_TURN` allows, and the march stalled there before.
            // perf: a scan of the C0 knot lines per step on a NURBS side (scx-ssi tests/march
            // +0.03% instructions).
            let turned = self.corner(&st, &fr, sign, h);
            // One step: a point inside, or the point where the curve leaves an extent.
            let (next, exit) = if let Some((came, _)) = turned {
                self.budget.charge(1)?;
                self.stop.check()?;
                self.tries += 1;
                (came, None)
            } else {
                loop {
                    self.budget.charge(1)?;
                    self.stop.check()?;
                    self.tries += 1;
                    if self.tries > march_tries_bound(self.seeds.len()) {
                        return Err(stalled(st.p, h));
                    }
                    if h.partial_cmp(&self.res)
                        .is_none_or(core::cmp::Ordering::is_lt)
                    {
                        return Err(stalled(st.p, h));
                    }
                    if let Some((t, edge)) = self.along_exit(&st, &fr, sign, h)? {
                        break (t, Some(edge));
                    }
                    match self.step(&st, &fr, sign, h) {
                        Some(r) if !self.seed_beside(&st, &fr, &r.0, sign) => break r,
                        _ => h *= 0.5,
                    }
                }
            };
            // A step that lands within a touch end's reach has arrived: the arc ends on it,
            // with the tangent it arrives by (row PF1102). There the surfaces' normals agree,
            // so the point has no frame of its own.
            // Not one past a seam, whose span would run the whole period back in uv: the step that ends on
            // the seam is cut there, and the end is met from its other side, as one ahead is above.
            let near = self.touch_within(&next);
            let here = near.filter(|t| {
                let dist = (t.point - st.p).dot(fr.t * sign);
                self.end_uv_from(&st, &fr, sign, t.uv, dist).is_some()
            });
            if let Some(t) = here {
                let (v, at) = self
                    .touch_vert(&st, &t, fr.t * sign)
                    .ok_or_else(|| stalled(next.p, h))?;
                let n = self.made_node(&at, NodeKind::Crossing);
                self.touch_seeds(&st, fr.t * sign, &t, &v)?;
                verts.push(v);
                runs.push(Run {
                    verts,
                    start: run_start,
                    end: Cut::Node(n),
                });
                return Ok(runs);
            }
            let Some(nfr) = frame(&next) else {
                // A curve that runs into a stretch meets it where the normals agree (two curves
                // of the intersection meet): no tangent there, and the arc ends at the node.
                if exit.is_some()
                    && let Some((v, n)) = self.curve_end(&verts, &next, fr.t * sign, h)?
                {
                    verts.push(v);
                    runs.push(Run {
                        verts,
                        start: run_start,
                        end: Cut::Node(n),
                    });
                    return Ok(runs);
                }
                return Err(stalled(next.p, h));
            };
            // `Owed::TraceOnFoundCurve`'s Sample arm at a walk from a seed (row PF2941): the
            // pin's trace stops at its second point on a curve already found (`point_count ==
            // 0`), and a step clipped at the rim stops there only when the span's middle is
            // on that curve too. Nothing of the walk is kept. Sample only: a seed off every
            // found curve whose first step runs onto one's end where the surfaces are near
            // tangent starts a curve of its own (the twisted strip turned 89.9 degrees, which
            // the pin refuses and Prove builds), so Prove walks it.
            if from_seed
                && steps == 0
                && self.rule.samples()
                && self.first_on_found(&st, &fr, &next, &nfr, sign, exit.is_some(), found)?
            {
                self.sampled_owed.push(Owed::TraceOnFoundCurve);
                return Ok(Vec::new());
            }
            // The seeds on the span, in order.
            for (_, i) in self.seeds_on(&st, &fr, &next, &nfr, sign) {
                let Some(s) = self.seeds.get(i) else { continue };
                if s.taken() {
                    // The seeds of an end that is met past the seam are its own, as on the last span
                    // (`touch_seeds`): the curve's other arm may have used them on its way there.
                    if near.is_some_and(|t| self.owns(&t, s.uv, s.point)) {
                        continue;
                    }
                    // The seed this chord starts at (met by the last chord, or the start).
                    if (s.point - st.p).length() <= NEAR * self.tol {
                        continue;
                    }
                    if Some(i) == start_seed && steps > 0 && start == Cut::Start {
                        // Closed: the branch repeats its first vertex.
                        runs.push(Run {
                            verts,
                            start: run_start,
                            end: Cut::Start,
                        });
                        return Ok(runs);
                    }
                    if exit.is_some() && s.rim.is_some() {
                        // The rim seed the exit is at, used by an arc that ended there: met
                        // again below.
                        continue;
                    }
                    // One in the disc of a stated end that the curves cross through is on either
                    // of them: the surfaces stand within the resolution there, and the arc that
                    // used it ends at the end, as this one does. That each arm has its curve is
                    // read off the answer ([`Self::all_by_each`]).
                    let (point, uv) = (s.point, s.uv);
                    let at_end = |t: &TouchEnd| self.in_disc(t, uv, point);
                    if (self.met_directly()).any(|t| at_end(t) && self.crossed_through(t)) {
                        continue;
                    }
                    return Err(stalled(point, h));
                }
                if exit.is_some() && s.rim.is_some() {
                    continue;
                }
                if s.rim.is_some() {
                    self.met.push(i);
                }
                self.use_seed(i);
            }
            match exit {
                None => {
                    verts.push(Self::vert(&next, &nfr, sign));
                    crossed = None;
                }
                Some(edge) => {
                    let (k, axis) = self.rim_beside(&next, &nfr, sign, edge).unwrap_or(edge);
                    let seam = self.side(k).seam.get(axis).copied().unwrap_or(false);
                    // Moved across a seam, the walk leaves by that seam again at once, short
                    // of the least step it takes inside: the tangent's uv velocity points out
                    // of the extent on both sides of the seam, as it does where the curve
                    // runs into a pole on it. The march stops there, as the pin's trace ends
                    // at a singular point, rather than hop from side to side.
                    if seam && crossed == Some((k, axis)) && (next.p - st.p).length() < 0.25 * h {
                        return Err(stalled(next.p, h));
                    }
                    if seam {
                        verts.push(Self::vert(&next, &nfr, sign));
                        let n = self.made_node(&next, NodeKind::Seam);
                        runs.push(Run {
                            verts: std::mem::take(&mut verts),
                            start: run_start,
                            end: Cut::Node(n),
                        });
                        run_start = Cut::Node(n);
                        // At a corner of two seams the curve may leave across the other at the
                        // same point: moved across both at once, so no run of no length lies
                        // between two seam nodes. Both seams of one surface (a torus's, row
                        // PF1165), or one of each surface within the coincidence of each
                        // other (two bores a resolution off meeting, seams along one line, row
                        // PF4498): one crossing, as the pin's boundary points there are one
                        // vertex.
                        let uv = self.across_seam(&next, &nfr, sign, k, axis);
                        let moved = self.state(uv).ok_or_else(|| stalled(next.p, h))?;
                        let mfr = frame(&moved).ok_or_else(|| stalled(next.p, h))?;
                        verts.push(Self::vert(&moved, &mfr, sign));
                        st = moved;
                        last_h = Some(h);
                        steps += 1;
                        crossed = Some((k, axis));
                        continue;
                    }
                    // The rim: the exit must be at a seed, or on a curve the answer holds there.
                    let (next, nfr, i) = if let Some(i) = self.seed_at(&next) {
                        (next, nfr, i)
                    } else {
                        let ended =
                            if let Some((kept, v, n)) = self.passed_touch(&verts, &next, h)? {
                                verts.truncate(kept);
                                Some((v, n))
                            } else {
                                self.curve_end(&verts, &next, nfr.t * sign, h)?
                            };
                        if let Some((v, n)) = ended {
                            verts.push(v);
                            runs.push(Run {
                                verts,
                                start: run_start,
                                end: Cut::Node(n),
                            });
                            return Ok(runs);
                        }
                        // An exit at a corner whose other rim the curve touches there: the
                        // survey's root on the touched rim is a tangent one, placed along it
                        // only to about the square root of the coincidence, so no seed need be
                        // at the corner. The arc ends at the corner itself (row PF1545).
                        if self.touched_corner(&next, k, axis) {
                            let rim =
                                self.rim_of(&next)
                                    .unwrap_or(if k == 0 { Rim::A } else { Rim::B });
                            verts.push(Self::vert(&next, &nfr, sign));
                            runs.push(Run {
                                verts,
                                start: run_start,
                                end: Cut::Rim(rim),
                            });
                            return Ok(runs);
                        }
                        // A shallow exit short of a corner (the pin's
                        // `short_of_shallow_crossing`): the arc ends at the corner seed.
                        let Some(i) = self.shallow_seed(&next, nfr.t, k, axis, h) else {
                            // Seeded at the pin's start points, a crossing none landed on has
                            // none (row PF6719, a curve that leaves at the corner of both
                            // windows). The pin's trace ends where it leaves the domain, and so
                            // does this arc. So does one inside a stated end's proved disc, whose
                            // square the survey left to the end: the solved exit is carried on to
                            // it, or refused, by [`Self::tie`]. And so does one in a ball the
                            // survey left to a crossing node (row PF7767).
                            if self.rule.starts
                                || self.by_stated(next.uv, next.p)
                                || self
                                    .unread
                                    .iter()
                                    .any(|(at, r)| (next.p - *at).length() <= *r)
                            {
                                let rim = self.rim_of(&next).unwrap_or(if k == 0 {
                                    Rim::A
                                } else {
                                    Rim::B
                                });
                                verts.push(Self::vert(&next, &nfr, sign));
                                runs.push(Run {
                                    verts,
                                    start: run_start,
                                    end: Cut::Rim(rim),
                                });
                                return Ok(runs);
                            }
                            return Err(stalled(next.p, h));
                        };
                        let at = self.seeds.get(i).map(|s| s.uv);
                        let corner = at.and_then(|uv| self.state(uv));
                        let Some((c, cfr)) = corner.and_then(|c| frame(&c).map(|f| (c, f))) else {
                            return Err(stalled(next.p, h));
                        };
                        (c, cfr, i)
                    };
                    let Some(s) = self.seeds.get(i) else {
                        return Err(stalled(next.p, h));
                    };
                    // A rim seed a chord of this walk met while still inside the extents
                    // (the seed within `NEAR` coincidences of the chord, the step's end short
                    // of the rim) is this walk's own: the exit at it ends the arc there
                    // (row PF2811: a ridge mitre's ask stalled 3e-5 short of its corner seed).
                    if s.taken() && !self.met.contains(&i) {
                        return Err(stalled(s.point, h));
                    }
                    self.use_seed(i);
                    let rim = self
                        .rim_of(&next)
                        .unwrap_or(if k == 0 { Rim::A } else { Rim::B });
                    verts.push(Self::vert(&next, &nfr, sign));
                    runs.push(Run {
                        verts,
                        start: run_start,
                        end: Cut::Rim(rim),
                    });
                    return Ok(runs);
                }
            }
            st = turned.map_or(next, |(_, goes)| goes);
            last_h = Some(h);
            steps += 1;
        }
    }

    /// The crossing of a hairpin at `st` (row PF2550): where the curve turns faster than a
    /// step at the resolution can follow (its turn bound `THETA_MAX / kappa` is below it) and
    /// turns back within four radii of curvature, the curve's extreme along the way `e` the
    /// walk heads, and the point on its far strand level (along `e`) with the vertex `back`
    /// before `st`. The extreme is found by halving the level of a plane across `e` between
    /// `st` (a point of the curve on it) and four radii on (none): the farthest level whose
    /// plane the corrector solves on, from the last solution, to a thousandth of the
    /// resolution. The far point is solved on `back`'s level from `back`'s uv mirrored
    /// through the extreme's. Both are corrector points of the curve, as a step's are, and
    /// both spans are proved as any other (`certify`). `None` where the curve does not turn
    /// back within that reach, a solve fails, or the far point is `back`'s own strand.
    fn hairpin(
        &self,
        st: &State,
        fr: &Frame,
        sign: f64,
        back: Option<&Vert>,
    ) -> Option<(State, Frame, State, Frame)> {
        let back = back?;
        let e = fr.t * sign;
        let k = fr.kappa;
        if k <= 0.0 {
            return None;
        }
        // Held to the turn's size: the spans to and from the extreme are about a radius long (PF11532).
        let at = |c: f64, uv: [Point2; 2]| {
            let x0 = st.p + e * c;
            match self.correct_step(uv, Fix::Plane { x0, n: e }, 1.0 / k, k) {
                Corr::Done(q) => Some(*q),
                _ => None,
            }
        };
        let mut hi = 4.0 / k;
        if at(hi, st.uv).is_some() {
            return None;
        }
        let (mut lo, mut q) = (0.0, None::<State>);
        let mut uv = st.uv;
        while hi - lo > 1e-3 * self.res {
            let mid = 0.5 * (lo + hi);
            match at(mid, uv) {
                Some(m) => {
                    uv = m.uv;
                    lo = mid;
                    q = Some(m);
                }
                None => hi = mid,
            }
        }
        let q = q?;
        let qfr = frame(&q)?;
        let level = (back.p - st.p).dot(e).min(-self.res);
        let [qa, qb] = q.uv;
        let [ba, bb] = back.uv;
        let mirror = [qa + (qa - ba), qb + (qb - bb)];
        let far = at(level, mirror)?;
        let ffr = frame(&far)?;
        let apart = (far.p - back.p).length() > self.res && (far.p - st.p).length() > self.res;
        (apart && (ffr.t * sign).dot(e) < 0.0 && (qfr.t * sign).dot(far.p - st.p) > 0.0)
            .then_some((q, qfr, far, ffr))
    }

    /// `st` read from the side of each surface's pieces the curve heads into, along `sign`
    /// times its tangent, where `st` lies on a crease ([`Self::creases_at`]): the first of the
    /// readings (the piece above before the one below, on each line in turn) whose tangent's uv
    /// velocity leaves each line into the piece it reads. Elsewhere, or where no reading
    /// does (the curve runs along the line), `st` as it is.
    fn headed(&self, st: &State, sign: f64) -> State {
        let on = self.creases_at(&st.uv);
        if on.is_empty() {
            return *st;
        }
        let [ua, ub] = st.uv;
        let base = [self.side(0).sides_at(ua), self.side(1).sides_at(ub)];
        let below = |pick: u32, bit: usize| (pick >> bit) & 1 == 1;
        for pick in 0..(1_u32 << on.len()) {
            let mut sides = base;
            for (bit, &(k, axis)) in on.iter().enumerate() {
                if let Some(s) = sides.get_mut(k).and_then(|s| s.get_mut(axis)) {
                    *s = if below(pick, bit) {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                }
            }
            let Some(cand) = self.state_from(st.uv, sides) else {
                continue;
            };
            let Some(fr) = frame(&cand) else { continue };
            let heads = on.iter().enumerate().all(|(bit, &(k, axis))| {
                let w = fr
                    .vel
                    .get(k)
                    .map_or(0.0, |v| if axis == 0 { v.x } else { v.y })
                    * sign;
                if below(pick, bit) { w < 0.0 } else { w > 0.0 }
            });
            if heads {
                return cand;
            }
        }
        *st
    }

    /// The point at `uv` with each surface read from the pieces `sides` names.
    fn state_from(&self, uv: [Point2; 2], sides: [[Approach; 2]; 2]) -> Option<State> {
        let [ua, ub] = uv;
        let [sa, sb] = sides;
        let ja = self.side(0).eval_from(ua, sa)?;
        let jb = self.side(1).eval_from(ub, sb)?;
        Some(State::new(uv, &[ja, jb]))
    }

    /// Surface `k`'s knot values on `axis` across which it may only be continuous (the
    /// multiplicity at least the degree), strictly inside its domain and its extent: the
    /// candidate creases. Empty for a side that is not NURBS.
    fn knot_lines(&self, k: usize, axis: usize) -> Vec<f64> {
        let sd = self.side(k);
        let Surface::Nurbs(n) = sd.s else {
            return Vec::new();
        };
        let kv = n.knot_vector(if axis == 0 {
            ParamAxis::U
        } else {
            ParamAxis::V
        });
        let d = kv.domain();
        let (lo, hi) = (sd.lo(axis).max(d.min()), sd.hi(axis).min(d.max()));
        kv.breakpoints_from(lo)
            .take_while(|&(at, _)| at < hi)
            .filter(|&(at, mult)| mult >= kv.degree() && at > lo)
            .map(|(at, _)| at)
            .collect()
    }

    /// The creases `uv` lies on, as (surface, axis): knot lines ([`Self::knot_lines`])
    /// across which the surface's first partials jump there ([`Self::jumps`]).
    fn creases_at(&self, uv: &[Point2; 2]) -> Vec<(usize, usize)> {
        let mut on = Vec::new();
        for k in 0..2 {
            for axis in 0..2 {
                let x = coord(uv, k, axis);
                if self.knot_lines(k, axis).contains(&x) && self.jumps(k, axis, *uv) {
                    on.push((k, axis));
                }
            }
        }
        on
    }

    /// The first crease the uv line from `a` to `b` reaches past `a` (up to `b`): surface,
    /// axis, the line's value and the fraction along the line.
    fn crease_between(&self, a: &[Point2; 2], b: &[Point2; 2]) -> Option<(usize, usize, f64, f64)> {
        let mut best: Option<(usize, usize, f64, f64)> = None;
        let [ua, ub] = *a;
        let [pa, pb] = *b;
        for k in 0..2 {
            for axis in 0..2 {
                let (x0, x1) = (coord(a, k, axis), coord(b, k, axis));
                if x1 == x0 {
                    continue;
                }
                for at in self.knot_lines(k, axis) {
                    let lam = (at - x0) / (x1 - x0);
                    if !(lam > 0.0 && lam <= 1.0) || best.is_some_and(|(.., l)| l <= lam) {
                        continue;
                    }
                    let mut uv = [ua + (pa - ua) * lam, ub + (pb - ub) * lam];
                    set_coord(&mut uv, k, axis, at);
                    if self.jumps(k, axis, uv) {
                        best = Some((k, axis, at, lam));
                    }
                }
            }
        }
        best
    }

    /// Where the step of `h` from `st` (frame `fr`, along `sign`) reaches a crease
    /// ([`Self::crease_between`]) at which the curve turns by more than a step may
    /// (`COS_TURN`), and goes on across it: the point on the line read from the piece `st` lies
    /// on, and the same point read from the pieces the curve heads into ([`Self::headed`]).
    /// The point is solved with the line's coordinate held, as an exit on an extent edge is.
    /// `None` where no crease lies within the step, the point does not solve within the
    /// step's reach, the curve turns no more than a step may (the step crosses as any other),
    /// or does not leave the line into the far piece.
    fn corner(&self, st: &State, fr: &Frame, sign: f64, h: f64) -> Option<(State, State)> {
        let [va, vb] = fr.vel;
        let [ua, ub] = st.uv;
        let pred = [ua + va * (h * sign), ub + vb * (h * sign)];
        let (k, axis, at, lam) = self.crease_between(&st.uv, &pred)?;
        let [pa, pb] = pred;
        let guess = [ua + (pa - ua) * lam, ub + (pb - ub) * lam];
        let Corr::Done(on) = self.correct(guess, Fix::Edge { k, axis, at }) else {
            return None;
        };
        let from = if coord(&st.uv, k, axis) < at {
            Approach::Below
        } else {
            Approach::Above
        };
        let [oa, ob] = on.uv;
        let mut sides = [self.side(0).sides_at(oa), self.side(1).sides_at(ob)];
        if let Some(s) = sides.get_mut(k).and_then(|s| s.get_mut(axis)) {
            *s = from;
        }
        let came = self.state_from(on.uv, sides)?;
        let cfr = frame(&came)?;
        let goes = self.headed(&on, sign);
        let gfr = frame(&goes)?;
        let w = gfr
            .vel
            .get(k)
            .map_or(0.0, |v| if axis == 0 { v.x } else { v.y })
            * sign;
        let across = if from == Approach::Below {
            w > 0.0
        } else {
            w < 0.0
        };
        let d = came.p - st.p;
        let ok = across
            && gfr.t.dot(cfr.t) < COS_TURN
            && d.length() <= 2.0 * h
            && d.dot(fr.t * sign) > 0.0
            && self.inside(&came.uv);
        ok.then_some((came, goes))
    }

    /// The corner seed an arc that leaves surface `k`'s extent across `axis` at `e`, with
    /// unit tangent `t`, at a shallow angle, stops short of (the pin's
    /// `short_of_shallow_crossing`, ported to the march's exit): an unused rim seed within
    /// the last step `h`, on the arc's line through `e` within [`NEAR`] coincidences, and
    /// along it no farther than the two tubes of radius `tol` about the arc and the rim
    /// meet, `gap sin(theta) <= 2 tol` for the angle `theta` between the arc and the rim.
    /// There the exit's place along the rim is only known to `tol / sin(theta)`, and the
    /// corner, where the other surface's rim crosses this one's, is where the arc ends.
    fn shallow_seed(&self, e: &State, t: Vec3, k: usize, axis: usize, h: f64) -> Option<usize> {
        let j = e.j.get(k)?;
        // the rim is the iso-line of `axis`: it runs along the other partial
        let rim = if axis == 0 { j.sv } else { j.su };
        let (rl, tl) = (rim.length(), t.length());
        if rl <= 0.0 || tl <= 0.0 {
            return None;
        }
        let sin = t.cross(rim).length() / (rl * tl);
        let mut best: Option<(f64, usize)> = None;
        for (i, s) in self.seeds.iter().enumerate() {
            // One set aside is no exit either: this rule moves the arc's end to the seed, and
            // nothing shows the curve gets there (row PF8658).
            if s.used || s.rim.is_none() {
                continue;
            }
            let d = s.point - e.p;
            let gap = d.length();
            if gap > h || gap * sin > 2.0 * self.tol {
                continue;
            }
            let along = d.dot(t) / tl;
            let off = (gap * gap - along * along).max(0.0).sqrt();
            if off > NEAR * self.tol {
                continue;
            }
            if best.is_none_or(|(b, j)| gap < b || (gap == b && i < j)) {
                best = Some((gap, i));
            }
        }
        best.map(|(_, i)| i)
    }

    /// The seed nearest the exit point `e`, within `NEAR` coincidences.
    fn seed_at(&self, e: &State) -> Option<usize> {
        let r = NEAR * self.tol;
        let from = self
            .by_x
            .partition_point(|&i| self.seeds.get(i).is_some_and(|s| s.point.x < e.p.x - r));
        let mut best: Option<(f64, usize)> = None;
        for &i in self.by_x.iter().skip(from) {
            let Some(s) = self.seeds.get(i) else { continue };
            if s.point.x > e.p.x + r {
                break;
            }
            let d = (s.point - e.p).length();
            if self.is_one((s.point, s.uv), e)
                && best.is_none_or(|(b, j)| d < b || (d == b && i < j))
            {
                best = Some((d, i));
            }
        }
        best.map(|(_, i)| i)
    }

    /// One step of length `h` from `st`: the next point, and the extent edge (surface, axis)
    /// when it is where the curve leaves; `None` to reject the step.
    fn step(
        &self,
        st: &State,
        fr: &Frame,
        sign: f64,
        h: f64,
    ) -> Option<(State, Option<(usize, usize)>)> {
        let dir = fr.t * sign;
        let [va, vb] = fr.vel;
        let [ua, ub] = st.uv;
        let pred = [ua + va * (h * sign), ub + vb * (h * sign)];
        let x0 = st.p + dir * h;
        // An edge the curve only touches ([`Self::touches`]) is no exit: where the curve runs
        // along it, the chord leaves while the curve turns back in (row PF1545).
        let touched =
            |k: usize, axis: usize, at: f64| self.touches(st, k, axis, at == self.side(k).lo(axis));
        let edge = match self.first_edge(&st.uv, &pred, touched) {
            Some((k, axis, at, lam)) => {
                let [pa, pb] = pred;
                let guess = [ua + (pa - ua) * lam, ub + (pb - ub) * lam];
                Some((k, axis, at, guess))
            }
            None => match self.correct_step(pred, Fix::Plane { x0, n: dir }, h, fr.kappa) {
                Corr::Left { k, axis, at, .. } if touched(k, axis, at) => None,
                Corr::Done(q) => {
                    let q = *q;
                    let nfr = frame(&q)?;
                    let travel = (q.p - st.p).length();
                    let ok = travel >= 0.25 * h
                        && travel <= 2.0 * h
                        && (nfr.t * sign).dot(dir) >= COS_TURN
                        && self.span_reads(st, fr, &q, &nfr, sign);
                    if !ok {
                        return None;
                    }
                    // A point that lands on an edge, exactly or short of it by rounding, is
                    // where the curve leaves. Short of it there is no room for a next step.
                    if let Some(e) = self.on_bound(&q.uv) {
                        return Some((q, Some(e)));
                    }
                    return Some(self.short_of(&q, &nfr, sign).unwrap_or((q, None)));
                }
                Corr::Left { k, axis, at, uv } => Some((k, axis, at, uv)),
                Corr::Failed => None,
            },
        };
        let (k, axis, at, guess) = edge?;
        let Corr::Done(e) = self.correct(guess, Fix::Edge { k, axis, at }) else {
            return None;
        };
        let e = *e;
        let d = e.p - st.p;
        let travel = d.length();
        // Ahead; or, on a seam, where the step starts (a march from a point on it).
        let seam = self.side(k).seam.get(axis).copied().unwrap_or(false);
        let ahead = d.dot(dir) > 0.0 || (seam && travel <= self.res);
        // Across a seam the walk goes on from the point, so its tangent may not turn past the
        // pin's span bound (`test_span_accuracy`'s 20 degree angle, made of every next point,
        // those clipped at a domain boundary too): an edge solve near a pole can land on
        // another branch where it crosses the seam, its tangent turned back, and the walk went
        // on along the wrong lobe (row PF4347). The pin's bound, not the tighter `COS_TURN` of
        // a step inside. At a rim the walk ends at the point, which the rim's own crossings
        // place; there a curve meeting the rim where the surfaces touch turns back over a step
        // and is no other branch (rod_into_thread, a rod moved up along the rim). A point with
        // no frame (the normals agree) is judged where the walk reads it.
        let efr = frame(&e);
        let turned = seam
            && efr
                .as_ref()
                .is_some_and(|ef| (ef.t * sign).dot(dir) < COS_PIN_SPAN_TURN);
        // The pin's span test (`span_reads`) is read at a seam's exit only, as the turn
        // bound above: at a rim the point is the walk's end, and a curve meeting the rim where
        // the surfaces touch reads its turn back there as a failed span however short the
        // step (rod_into_thread's far rod, a sharp trim under Sample when read at rims too).
        let read = !seam
            || efr
                .as_ref()
                .is_none_or(|ef| self.span_reads(st, fr, &e, ef, sign));
        let ok = travel <= 2.0 * h && ahead && !turned && read && self.inside(&e.uv);
        ok.then_some((e, Some((k, axis))))
    }

    /// Whether the step from `a` to `b` passes the pin's span test, under the sampled rule
    /// (`Owed::MarchCert`'s arm; row PF2941): the pin's trace tests every next point
    /// (`trace_curve_with` by `test_span_accuracy`) and halves a step that fails, so a long
    /// step between two near-parallel curves of the intersection (two walls' offsets meeting
    /// near tangentially, their normal curvatures small) is not taken from one to the other.
    /// The span's cubic Hermite and its pcurves' (the vertices' uv velocities), read at the
    /// pin's inner samples, in each piece of the walls ([`sampled::span_reading`]), within the bars the sampled span
    /// certificate takes. The certified rule steps by the curvature bounds alone: its spans
    /// are proved afterwards.
    fn span_reads(&self, a: &State, fa: &Frame, b: &State, fb: &Frame, sign: f64) -> bool {
        if !self.rule.samples() || (b.p - a.p).length() <= self.res {
            return true;
        }
        let (ta, tb) = (fa.t * sign, fb.t * sign);
        let c = Hermite::new(a.p, ta, b.p, tb);
        let delta = span_length(a.p, ta, b.p, tb) / 3.0;
        let bezier = |ua: Point2, ub: Point2, va: Vec2, vb: Vec2| {
            [ua, ua + va * (sign * delta), ub - vb * (sign * delta), ub]
        };
        let ([ua0, ua1], [ub0, ub1]) = (a.uv, b.uv);
        let ([va0, va1], [vb0, vb1]) = (fa.vel, fb.vel);
        let pc = [bezier(ua0, ub0, va0, vb0), bezier(ua1, ub1, va1, vb1)];
        let bez = |b: &[Point2; 4], s: f64| {
            let r = 1.0 - s;
            let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
            let x = b.iter().zip(w).fold(0.0, |acc, (p, w)| acc + p.x * w);
            let y = b.iter().zip(w).fold(0.0, |acc, (p, w)| acc + p.y * w);
            Point2::new(x, y)
        };
        let [pa, pb] = &pc;
        let at = |s: f64| {
            if s <= 0.0 {
                (a.p, a.uv)
            } else {
                (c.point(s), self.clamp([bez(pa, s), bez(pb, s)]))
            }
        };
        let walls = [self.side(0).s, self.side(1).s];
        sampled::span_reading(at, walls, Some(sign), self.tol).is_some_and(|r| {
            r.on.iter().all(|&o| o <= certify::RESIDUAL * self.tol)
                && r.dist <= certify::DISTANCE * self.tol
        })
    }

    /// The seams other than surface `k`'s across `axis` (the one `st` was moved across) that
    /// `st` is also on, within the coincidence in uv there ([`Self::uv_tol`]), where the curve
    /// along `sign` times `fr`'s tangent leaves the extent across them: each surface, axis and
    /// the value on its far side. Its own other seam (a corner of a torus's two seams, row
    /// PF1165), or a seam of the other surface the curve crosses within the coincidence of
    /// this one (two seams a resolution apart, row PF4498).
    fn seams_beside(
        &self,
        st: &State,
        fr: &Frame,
        sign: f64,
        k: usize,
        axis: usize,
    ) -> Vec<(usize, usize, f64)> {
        let mut out = Vec::new();
        for (k2, o) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
            if (k2, o) == (k, axis) {
                continue;
            }
            let sd = self.side(k2);
            if !sd.seam.get(o).copied().unwrap_or(false) {
                continue;
            }
            let x = coord(&st.uv, k2, o);
            let Some(v) = fr.vel.get(k2) else { continue };
            let c = sign * if o == 0 { v.x } else { v.y };
            let near = self.uv_tol(st, k2, o);
            if (x - sd.lo(o)).abs() <= near && c < 0.0 {
                out.push((k2, o, sd.hi(o)));
            } else if (sd.hi(o) - x).abs() <= near && c > 0.0 {
                out.push((k2, o, sd.lo(o)));
            }
        }
        out
    }

    /// `st`, on the seam across `axis` of surface `k`, on that seam's other side, and across every
    /// seam beside it ([`Self::seams_beside`]).
    fn across_seam(&self, st: &State, fr: &Frame, sign: f64, k: usize, axis: usize) -> [Point2; 2] {
        let sd = self.side(k);
        let x = coord(&st.uv, k, axis);
        let other = if (x - sd.lo(axis)).abs() <= (sd.hi(axis) - x).abs() {
            sd.hi(axis)
        } else {
            sd.lo(axis)
        };
        let mut uv = st.uv;
        set_coord(&mut uv, k, axis, other);
        for (k2, o, x) in self.seams_beside(st, fr, sign, k, axis) {
            set_coord(&mut uv, k2, o, x);
        }
        uv
    }

    /// Where a walk reaches the seam `(k, axis)` at `st` and leaves an extent there too, across an
    /// edge that is no seam: that edge. Which of the two a step meets first is the rounding's.
    /// Moved across the seam, the walk stood on the other edge with no step left to take, and
    /// stalled (row PF5548: two bevels of a slit torus, one closed on itself, the other ending
    /// where the first's seam is).
    ///
    /// The tangent only proposes the edge, where it takes the curve there within the coincidence:
    /// a curve that comes that near may turn back and run on inside. The exit itself is proved
    /// ([`way_out`], in both proof modes): from the seam's far side, where the walk would go on,
    /// this branch, tied to the seam's point, is out of the extent past that point's own place, and
    /// by more than a point is on the edge within. Where that does not close, the walk goes on across the seam.
    fn rim_beside(
        &self,
        st: &State,
        fr: &Frame,
        sign: f64,
        (k, axis): (usize, usize),
    ) -> Option<(usize, usize)> {
        if !self.side(k).seam.get(axis).copied().unwrap_or(false) {
            return None;
        }
        let proposed = |&(k2, o): &(usize, usize)| {
            let (low, v) = (self.on_edge(st, k2, o)?, fr.vel.get(k2)?);
            let (sd, x) = (self.side(k2), coord(&st.uv, k2, o));
            let c = sign * if o == 0 { v.x } else { v.y };
            let (out, depth) = if low {
                (-c, x - sd.lo(o))
            } else {
                (c, sd.hi(o) - x)
            };
            // an edge the curve runs along is none it leaves by, as in [`Self::inward`]
            (out > 1e-9 * (v.x.abs() + v.y.abs()) && depth <= out * self.tol).then_some(())
        };
        // perf: one chart of each surface where a curve reaches a seam and an edge at once.
        let mut far: Option<State> = None;
        // a face's net, where it has no knot lines of its own to read its pieces by: past the
        // face's end its last piece is continued
        let nets: [Option<Surface>; 2] = [0, 1].map(|k| match (self.side(k).s, &self.side(k).n) {
            (Surface::Procedural(_), Some(n)) => Some(Surface::Nurbs(Arc::clone(n))),
            _ => None,
        });
        let nets = [0, 1].map(|k: usize| {
            nets.get(k)
                .and_then(Option::as_ref)
                .unwrap_or_else(|| self.side(k).s)
        });
        [(0, 0), (0, 1), (1, 0), (1, 1)].into_iter().find(|e| {
            proposed(e).is_some() && {
                if far.is_none() {
                    far = self.state(self.across_seam(st, fr, sign, k, axis));
                }
                far.as_ref()
                    .is_some_and(|far| self.way_past(nets, far, fr.t * sign, *e, Start::Curve))
            }
        })
    }

    /// Whether the way along `d` from `st` on the surfaces `on`, on surface `k`'s edge across `axis`,
    /// is proved out of the extent at once ([`way_out`]).
    fn way_past(
        &self,
        on: [&Surface; 2],
        st: &State,
        d: Vec3,
        (k, axis): (usize, usize),
        start: Start,
    ) -> bool {
        let Some(low) = self.on_edge(st, k, axis) else {
            return false;
        };
        let (sd, x) = (self.side(k), Ivl::from(coord(&st.uv, k, axis)));
        let (room, sign) = if low {
            (x - Ivl::from(sd.lo(axis)), -1.0)
        } else {
            (Ivl::from(sd.hi(axis)) - x, 1.0)
        };
        let edge = Edge {
            k,
            axis,
            sign,
            room: room.hi,
            clear: self.uv_tol(st, k, axis),
        };
        way_out(on, st, d, &edge, start, [NEAR * self.tol, self.hmax]).unwrap_or(false)
    }

    /// The first extent edge `uv` is exactly on: surface, axis.
    fn on_bound(&self, uv: &[Point2; 2]) -> Option<(usize, usize)> {
        (0..2)
            .flat_map(|k| (0..2).map(move |axis| (k, axis)))
            .find(|&(k, axis)| {
                let sd = self.side(k);
                let x = coord(uv, k, axis);
                x == sd.lo(axis) || x == sd.hi(axis)
            })
    }

    /// Where the curve leaves, when `q` is within rounding of an extent edge its tangent `sign`
    /// times `fr`'s points out of: the point on that edge, and the edge.
    fn short_of(
        &self,
        q: &State,
        fr: &Frame,
        sign: f64,
    ) -> Option<(State, Option<(usize, usize)>)> {
        let [va, vb] = fr.vel;
        for (k, v) in [(0, va), (1, vb)] {
            for axis in 0..2 {
                let (sd, x) = (self.side(k), coord(&q.uv, k, axis));
                let out = sign * if axis == 0 { v.x } else { v.y };
                let at = if out > 0.0 { sd.hi(axis) } else { sd.lo(axis) };
                if out == 0.0 || (x - at).abs() > 16.0 * f64::EPSILON * (1.0 + at.abs()) {
                    continue;
                }
                if let Corr::Done(e) = self.correct(q.uv, Fix::Edge { k, axis, at })
                    && (e.p - q.p).length() <= self.tol
                    && self.inside(&e.uv)
                {
                    return Some((*e, Some((k, axis))));
                }
            }
        }
        None
    }

    /// Whether `uv` is within both extents.
    fn inside(&self, uv: &[Point2; 2]) -> bool {
        self.clamp(*uv) == *uv
    }

    /// The first extent edge the uv line from `a` to `b` crosses, of those `skip` (surface,
    /// axis, the edge's value) does not pass over: surface, axis, the edge's value and the
    /// fraction along the line.
    fn first_edge(
        &self,
        a: &[Point2; 2],
        b: &[Point2; 2],
        skip: impl Fn(usize, usize, f64) -> bool,
    ) -> Option<(usize, usize, f64, f64)> {
        let mut best: Option<(usize, usize, f64, f64)> = None;
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                let (x0, x1) = (coord(a, k, axis), coord(b, k, axis));
                let at = if x1 < sd.lo(axis) {
                    sd.lo(axis)
                } else if x1 > sd.hi(axis) {
                    sd.hi(axis)
                } else {
                    continue;
                };
                if skip(k, axis, at) {
                    continue;
                }
                let lam = if x1 == x0 {
                    0.0
                } else {
                    ((at - x0) / (x1 - x0)).clamp(0.0, 1.0)
                };
                if best.is_none_or(|(.., l)| lam < l) {
                    best = Some((k, axis, at, lam));
                }
            }
        }
        best
    }

    /// The runs of a closed march (its last run ends at its start): one closed run, or the
    /// last joined to the first across the start. Where the start lies on a periodic seam
    /// and the last run comes back to it from the seam's other side, the two are not
    /// joined: the last run ends at the start on that side, at a [`NodeKind::Seam`] node the
    /// first then starts from, as a walk that crosses the seam is cut, so no span crosses
    /// the whole period in uv (row PF4331). A first run of no length (the walk left across
    /// the seam at once) is joined as before: the start is then the joined run's end. So is a
    /// start also on an extent's side (the loop touching it there): a seam node there would
    /// end both arcs on the rim. So is a loop with a run from a node back to itself (one that
    /// left its branch where two nearly meet): its closing span is then refused, as before.
    fn close(&mut self, mut runs: Vec<Run>) -> Vec<Run> {
        if runs.len() <= 1 {
            return runs;
        }
        let first = runs.remove(0);
        let (Some(&f), Some(last)) = (first.verts.first(), runs.last()) else {
            return runs;
        };
        // A first run of no length left across the seam at once: it ends at a seam node at
        // the start already, the end of the joined run, where an end on a seam is read.
        let away = first.verts.iter().any(|v| (v.p - f.p).length() > self.res);
        // A run from a node back to itself: the walk passed one node twice (row PF4331, the
        // near-meeting bores before two seams a resolution apart were crossed as one, PF4498).
        // Joined, its closing span crosses the period and the march refuses as before.
        let looped = runs
            .iter()
            .any(|r| matches!((r.start, r.end), (Cut::Node(a), Cut::Node(b)) if a == b));
        let back = self.closed_on(last.verts.last(), f);
        if away
            && !looped
            && back.uv != f.uv
            && let Some(st) = self.state(back.uv)
            && self.rim_of(&st).is_none()
        {
            let n = self.made_node(&State { p: f.p, ..st }, NodeKind::Seam);
            if let Some(last) = runs.last_mut() {
                last.verts.push(back);
                last.end = Cut::Node(n);
            }
            runs.insert(
                0,
                Run {
                    start: Cut::Node(n),
                    ..first
                },
            );
            return runs;
        }
        // The first run's points are the start's own here (`away`), or the join is refused.
        let from = last.verts.last().copied();
        let verts: Vec<Vert> = first
            .verts
            .into_iter()
            .map(|v| {
                if away {
                    v
                } else {
                    self.closed_on(from.as_ref(), v)
                }
            })
            .collect();
        if let Some(last) = runs.last_mut() {
            last.verts.extend(verts);
            last.end = first.end;
        }
        runs
    }

    /// [`Self::closing`]'s vertex as an open run's end at a seam node: where a seam the start is
    /// only near was read as met, its point is the middle of the two surfaces' there, as a walk's
    /// is that was moved across two seams at once ([`Self::across_seam`]).
    fn closed_on(&self, last: Option<&Vert>, f: Vert) -> Vert {
        let mut v = self.closing(last, f);
        let near = [(0, 0), (0, 1), (1, 0), (1, 1)]
            .into_iter()
            .any(|(k, axis)| {
                let (sd, x) = (self.side(k), coord(&f.uv, k, axis));
                coord(&v.uv, k, axis) != x && x != sd.lo(axis) && x != sd.hi(axis)
            });
        if near && let Some(st) = self.state(v.uv) {
            v.p = st.p;
        }
        v
    }

    /// The first vertex `f` of a closed run again as its last, after `last`: where `f` lies
    /// on a periodic seam, on the seam's side nearer `last`, so the closing span does not
    /// cross the whole period in uv.
    ///
    /// A start as near a seam as a chord meets a seed ([`Self::uv_tol`]) is on it. The two
    /// surfaces may have seams a resolution apart, and the start lie on the one and just past the
    /// other: the last chord meets the start and the loop is closed before the walk is moved
    /// across that other seam (row PF8339, the two bevels of a slit torus turned 0.001 degrees).
    /// It is the one crossing [`Self::seams_beside`] makes of two such seams ahead. What the end
    /// is moved by is in the span's certificate, as there.
    fn closing(&self, last: Option<&Vert>, mut f: Vert) -> Vert {
        let Some(l) = last else { return f };
        let at = f.uv;
        for k in 0..2 {
            let sd = self.side(k);
            for axis in 0..2 {
                if !sd.seam.get(axis).copied().unwrap_or(false) {
                    continue;
                }
                let (lo, hi) = (sd.lo(axis), sd.hi(axis));
                let (x, from) = (coord(&f.uv, k, axis), coord(&l.uv, k, axis));
                // Half a period or less from `last`: the span crosses no seam.
                if (x - from).abs() <= 0.5 * (hi - lo) {
                    continue;
                }
                let near = self.state(at).map_or(0.0, |st| self.uv_tol(&st, k, axis));
                if x - lo <= near {
                    set_coord(&mut f.uv, k, axis, hi);
                } else if hi - x <= near {
                    set_coord(&mut f.uv, k, axis, lo);
                }
            }
        }
        f
    }

    /// One output branch of a run (module docs), `None` when it has no length.
    fn branch(
        &mut self,
        run: Run,
        crossing: usize,
        swap: bool,
    ) -> Result<Option<Branch>, SsiError> {
        let _ = crossing;
        let closed = run.start == Cut::Start && run.end == Cut::Start;
        let mut vs: Vec<Vert> = Vec::with_capacity(run.verts.len());
        let end = run.verts.len().saturating_sub(1);
        for (i, v) in run.verts.into_iter().enumerate() {
            // Points within the resolution are one point: an open run's end where it is one of
            // them, which an inner vertex beside it does not stand for (row PF6573).
            let near = vs
                .last()
                .is_some_and(|l: &Vert| (v.p - l.p).length() <= self.res);
            if near && i == end && !closed && vs.len() > 1 {
                vs.pop();
            } else if near {
                continue;
            }
            vs.push(v);
        }
        if closed && let (Some(&f), true) = (vs.first(), vs.len() > 2) {
            if vs.last().is_some_and(|l| (l.p - f.p).length() > self.res) {
                let f = self.closing(vs.last(), f);
                vs.push(f);
            } else {
                let f = self.closing(vs.get(vs.len() - 2), f);
                if let Some(l) = vs.last_mut() {
                    *l = f;
                }
            }
        }
        if vs.len() < 2 {
            return Ok(None);
        }
        let to_end = |c: Cut| match c {
            Cut::Rim(r) => End::Rim(r),
            Cut::Node(n) => End::Node(n),
            Cut::Start => End::Rim(Rim::Both),
        };
        let mut ends = [to_end(run.start), to_end(run.end)];
        // Along n_A x n_B at the middle chord.
        let m = (vs.len() - 1) / 2;
        if let (Some(a), Some(b)) = (vs.get(m), vs.get(m + 1))
            && let Some(st) = self.state(a.uv)
            && let Some(fr) = frame(&st)
            && (b.p - a.p).dot(fr.t) < 0.0
        {
            vs = vs.into_iter().rev().map(Vert::reversed).collect();
            ends.reverse();
        }
        let at = vs.first().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.p);
        let (vs, certificate) = self.certify(vs, closed)?;
        assemble(&vs, ends, closed, certificate, swap, at).map(Some)
    }
}

/// The branch on the vertices `vs` (a closed one ends at its first vertex again): one knot
/// vector for the three curves, per span the cubic Hermite of its ends' points with their
/// tangents and uv velocities (module docs), the operands the other way round with `swap`.
/// `at` names the place where the curves cannot be built.
fn assemble(
    vs: &[Vert],
    mut ends: [End; 2],
    closed: bool,
    certificate: Certificate,
    swap: bool,
    at: Point3,
) -> Result<Branch, SsiError> {
    // One knot vector for the three curves: each span's parameter length, every inner
    // knot twice (C1), three times at a vertex where the curve turns (`Vert::arrive`),
    // the ends four times. A vertex with a double knot is implied by its neighbours and
    // is not a control point.
    let mut knots = vec![0.0; 4];
    let mut t = 0.0_f64;
    let mut p3: Vec<[f64; 3]> = Vec::with_capacity(2 * vs.len());
    let mut pc: [Vec<[f64; 2]>; 2] = [Vec::new(), Vec::new()];
    if let Some(f) = vs.first() {
        p3.push(f.p.to_array());
        for (k, c) in pc.iter_mut().enumerate() {
            if let Some(uv) = f.uv.get(k) {
                c.push(uv.to_array());
            }
        }
    }
    let last = vs.len().saturating_sub(2);
    for (i, w) in vs.windows(2).enumerate() {
        let [a, b] = w else { continue };
        let b_in = b.arriving();
        let d = span_length(a.p, a.t, b.p, b_in.t);
        t += d;
        let keep = i == last || b.arrive.is_some();
        if i < last {
            knots.extend(core::iter::repeat_n(t, if keep { 3 } else { 2 }));
        }
        let h = d / 3.0;
        p3.extend([(a.p + a.t * h).to_array(), (b.p - b_in.t * h).to_array()]);
        if keep {
            p3.push(b.p.to_array());
        }
        for (k, c) in pc.iter_mut().enumerate() {
            if let (Some(&ua), Some(&va), Some(&ub), Some(&vb)) =
                (a.uv.get(k), a.vel.get(k), b.uv.get(k), b_in.vel.get(k))
            {
                c.extend([(ua + va * h).to_array(), (ub - vb * h).to_array()]);
                if keep {
                    c.push(ub.to_array());
                }
            }
        }
    }
    let (mut p3, [mut pa, mut pb]) = (p3, pc);
    knots.extend([t; 4]);
    if swap {
        p3.reverse();
        pa.reverse();
        pb.reverse();
        core::mem::swap(&mut pa, &mut pb);
        knots = knots.iter().rev().map(|k| t - k).collect();
        ends.reverse();
        for e in &mut ends {
            if let End::Rim(r) = e {
                *r = match r {
                    Rim::A => Rim::B,
                    Rim::B => Rim::A,
                    Rim::Both => Rim::Both,
                };
            }
        }
    }
    let bad = |_| stalled(at, 0.0);
    let kv = KnotVector::new(3, knots).map_err(bad)?;
    let curve = NurbsCurve::new(kv.clone(), p3, None).map_err(bad)?;
    let ca = NurbsCurve::new(kv.clone(), pa, None).map_err(bad)?;
    let cb = NurbsCurve::new(kv, pb, None).map_err(bad)?;
    let certificate = if swap {
        certificate.turned()
    } else {
        certificate
    };
    let ends = match ends {
        _ if closed => Ends::Closed,
        [start, end] => Ends::Open { start, end },
    };
    Ok(Branch {
        curve: Arc::new(curve),
        pcurves: [Curve2::Nurbs(Arc::new(ca)), Curve2::Nurbs(Arc::new(cb))],
        ends,
        certificate,
    })
}

/// An extent edge: the surface (0 or 1) and the axis across it.
type ExtentEdge = (usize, usize);

/// How far [`March::touches_beside`] looks to either side of a parameter.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Sides {
    /// To the first touch, the lower side of a step first.
    First,
    /// Through the first step that holds a touch, on both sides of it.
    Step,
    /// To the first touch on each side.
    Each,
}

/// Where an exit lands on a curve of `March::along` (`March::along_node`).
struct AlongNode {
    /// The node, made if new.
    node: usize,
    /// The exit's distance to the curve, or the touch's gap.
    off: f64,
    /// The node's state.
    at: State,
    /// At the point of the curve where the surfaces touch: how the section arrives there.
    along: Option<Arrival>,
}

/// How a section arrives at the point of a curve of [`March::along`] where the surfaces
/// touch ([`AlongNode`]).
#[derive(Clone, Copy)]
enum Arrival {
    /// Along the curve: its unit tangent there.
    Along(Vec3),
    /// Across the curve, a crossing stretch (PF4519).
    Across,
}

/// A vertex of a branch through traced points: the point, its uv on each surface, its unit
/// tangent and the uv velocities of that tangent (the tangent curve pass, `tangent`).
pub(super) type Through = (Point3, [Point2; 2], Vec3, [Vec2; 2]);

/// The branch on the points `pts` (a closed one ends at its first point again), assembled as
/// the march's are, with `ends` and `certificate` as given (in the order of the operands the
/// points are on; the other way round with `swap`).
pub(super) fn hermite_branch(
    pts: &[Through],
    ends: [End; 2],
    closed: bool,
    certificate: Certificate,
    swap: bool,
) -> Result<Branch, SsiError> {
    let vs: Vec<Vert> = pts
        .iter()
        .map(|&(p, uv, t, vel)| Vert {
            p,
            uv,
            t,
            vel,
            node: None,
            arrive: None,
            sided: false,
            limited: None,
        })
        .collect();
    let at = pts.first().map_or(Point3::new(0.0, 0.0, 0.0), |v| v.0);
    assemble(&vs, ends, closed, certificate, swap, at)
}

/// An extent's edge as [`way_out`] reads it.
struct Edge {
    /// The surface, and the parameter the edge holds constant.
    k: usize,
    axis: usize,
    /// 1 where the extent ends at the parameter's upper end, -1 at its lower.
    sign: f64,
    /// How far inside the edge the node stands, in the parameter (below 0 past it).
    room: f64,
    /// How far past the edge the way has to go.
    clear: f64,
}

/// What a way starts from ([`way_out`]).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Start {
    /// A crossing node: the branches meet in it, and the way is told by its direction.
    Node,
    /// A point of one regular curve, whose own way is asked.
    Curve,
}

/// A surface over its tangent plane at a node, enclosed ([`chart`]).
struct Chart {
    /// The surface's own point at the node from the frame's origin: along the plane's two axes,
    /// and its height along `n`.
    at: Vec3<Ivl>,
    /// The gradient of the height at that point.
    slope: [Ivl; 2],
    /// The height's second derivatives over the box.
    bend: [Ivl; 3],
    /// The rates of the two parameters in the plane's two coordinates over the box.
    rate: [[Ivl; 2]; 2],
}

impl Chart {
    /// How far the surface's point stands from the origin in the plane, at most.
    fn shift(&self) -> f64 {
        (self.at.x.square() + self.at.y.square()).sqrt().hi
    }

    /// The most the height is in size over the disc of radius `r` about the origin.
    fn tallest(&self, r: f64) -> f64 {
        let [m11, m12, m22] = self.bend.map(|m| Ivl::from(m.mag()));
        let [g1, g2] = self.slope.map(|g| Ivl::from(g.mag()));
        let r = Ivl::from(r) + Ivl::from(self.shift());
        let most = Ivl::from((m11 + m12).hi.max((m12 + m22).hi));
        (Ivl::from(self.at.z.mag()) + (g1 + g2) * r + most * r.square() * Ivl::from(0.5)).hi
    }

    /// The height as a quadratic about the origin, not about the surface's own point: its value
    /// and its gradient there (its second derivatives are `bend`).
    fn about_origin(&self) -> (Ivl, [Ivl; 2]) {
        let (x, y) = (self.at.x, self.at.y);
        let ([g1, g2], [m11, m12, m22]) = (self.slope, self.bend);
        let (bx, by) = (m11 * x + m12 * y, m12 * x + m22 * y);
        let half =
            (m11 * x.square() + m12 * x * y * Ivl::from(2.0) + m22 * y.square()) * Ivl::from(0.5);
        (self.at.z - g1 * x - g2 * y + half, [g1 - bx, g2 - by])
    }
}

/// Whether the branch of `sa` and `sb` that leaves the point `st` of both (a crossing node, or any
/// point of a curve of theirs) along the unit `d` is out of the extent past `edge` from `near` off
/// `st.p` on, and goes past it by `edge.clear`, proved; `None` or false where the proof does not
/// close.
///
/// Over the plane through `st.p` halfway between the surfaces' tangent planes (at a node, both of
/// them; where the surfaces cross, however steeply, neither rises over it by more than 45
/// degrees), `x` along `d` and `y` across, each surface is a graph near the node ([`chart`]), and
/// the branch is where the graphs' difference is 0. With `x0` such that every point of either
/// surface over the disc the wedge `|y| <= t x` leaves at `x0` is within `near` of `st.p` in space
/// ([`within`]):
/// - from a node ([`Start::Node`]), up to `x0` the branch is the node's own place;
/// - from a point of a curve ([`Start::Curve`]), the curve through it is the one that enters the
///   wedge at `x0` ([`tied`]): the wedge says nothing of what lies before it, and a branch the
///   curve never joins may run there (row PF5548, t2 1259J);
/// - from `x0` to `h` one branch runs through the wedge and nothing else does ([`one_branch`]);
/// - the parameter's rate along every line of the wedge, enclosed over the same box, has the
///   branch past the edge from `x0` to `h`, and by more than `clear` at `h`.
///
/// The box on each surface holds every point over the plane's disc of the wedge. Its pieces are
/// hulled, each one's polynomial continued over the whole box, also past the surface's domain:
/// there the branch is that of the continued surface, and out of the extent all the same.
fn way_out(
    surfaces: [&Surface; 2],
    st: &State,
    d: Vec3,
    edge: &Edge,
    start: Start,
    [near, longest]: [f64; 2],
) -> Option<bool> {
    let (na, nb) = (st.j[0].normal()?, st.j[1].normal()?);
    let n = if na.dot(nb) < 0.0 { na - nb } else { na + nb };
    let n = n * n.length().recip();
    let m = n.cross(d);
    let own = st.j.get(edge.k)?;
    let out = |w: Vec2| edge.sign * if edge.axis == 0 { w.x } else { w.y };
    let (along, across) = (out(own.velocity(d)?), out(own.velocity(m)?));
    if along.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    // Twice the length the least rate the wedge is given (half of `along`) needs.
    let h = (4.0 * (edge.room.max(0.0) + edge.clear) / along).max(2.0 * near);
    if h.partial_cmp(&longest) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    let [sa, sb] = surfaces;
    let frame = [d, m, n];
    let a = chart(sa, *st.uv.first()?, h, st.p, frame)?;
    let b = chart(sb, *st.uv.get(1)?, h, st.p, frame)?;
    let sym = |x: f64| Ivl::new(-x, x);
    let ([a11, a12, a22], [b11, b12, b22]) = (a.bend, b.bend);
    let bend = [a11 - b11, a12 - b12, a22 - b22];
    // The wedge: under half the way round to the edge, and to where the forms turn (at a node
    // the slopes agree; where they do not the difference turns the farther off).
    let mut t = 0.125_f64;
    if across != 0.0 {
        t = t.min(0.5 * along / across.abs());
    }
    if bend[2].mag() > 0.0 {
        let slopes = (a.slope[1] - b.slope[1]).mid().abs() / h;
        t = t.min((bend[1].mid().abs() + slopes) / bend[2].mag());
    }
    let wide = (Ivl::from(1.0) + Ivl::from(t).square()).sqrt();
    // Both charts are about their own points: the wedge has to lie in each one's disc.
    let far = (Ivl::from(h) * wide + Ivl::from(a.shift().max(b.shift()))).hi;
    if far.partial_cmp(&chart_reach(h)) != Some(core::cmp::Ordering::Less) {
        return None;
    }
    let x0 = (Ivl::from(within([&a, &b], near, frame)?) / wide).lo;
    if !(x0 > 0.0 && x0 < h) {
        return None;
    }
    let ((za, [a1, a2]), (zb, [b1, b2])) = (a.about_origin(), b.about_origin());
    let (rest, slope) = (za - zb, [a1 - b1, a2 - b2]);
    if !one_branch(rest, slope, bend, t, Ivl::new(x0, h)) {
        return Some(false);
    }
    if start == Start::Curve && !tied(rest, slope, bend, (Ivl::from(t) * Ivl::from(x0)).hi, x0) {
        return Some(false);
    }
    let own = if edge.k == 0 { &a } else { &b };
    let [rx, ry] = *own.rate.get(edge.axis)?;
    let sign = Ivl::from(edge.sign);
    let rate = (rx + ry * sym(t)) * sign;
    let start = (rx * own.at.x + ry * own.at.y) * sign + Ivl::from(edge.room);
    let past = |x: Ivl| rate * x - start;
    Some(past(Ivl::new(x0, h)).lo >= 0.0 && past(Ivl::from(h)).lo > edge.clear)
}

/// A radius about the origin in the plane of `frame`'s first two axes over which every point of
/// both charts is proved within `near` of the origin in space; `None` where the surfaces' own
/// height over the disc of half that radius is as much as `near`.
fn within(charts: [&Chart; 2], near: f64, frame: [Vec3; 3]) -> Option<f64> {
    let iv = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let [d, m, n] = frame.map(iv);
    // The frame is orthonormal but for rounding: a length read in it squares to at least
    // `1 - skew` of its own square.
    let one = Ivl::from(1.0);
    let cross = [d.dot(m), d.dot(n), m.dot(n)];
    let ends = [d.dot(d) - one, m.dot(m) - one, n.dot(n) - one];
    let skew = cross
        .iter()
        .chain(&ends)
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()));
    let [a, b] = charts;
    // The height over a smaller disc is no more: over the whole one for surfaces that lie along the
    // plane, and over half of it for two that cross steeply.
    [near, 0.5 * near].into_iter().find_map(|r| {
        let tall = Ivl::from(a.tallest(r).max(b.tallest(r)));
        let left = Ivl::from(near).square() * (one - skew) - tall.square();
        (left.lo > 0.0).then(|| left.sqrt().lo.min(r))
    })
}

/// Whether one branch of `f = 0` runs through the box `0 <= x <= x0`, `|y| <= w` from end to end
/// and nothing else does, `f` as in [`one_branch`]: `f` has one sign on `y = w`, the other on
/// `y = -w`, and `f_y` has one sign between, so each `x` has one root. The one at `x = 0` is the
/// curve's own point at the origin, the one at `x0` all there is of the wedge there.
fn tied(rest: Ivl, slope: [Ivl; 2], bend: [Ivl; 3], w: f64, x0: f64) -> bool {
    let ([g1, g2], [f11, f12, f22], x) = (slope, bend, Ivl::new(0.0, x0));
    let side = |y: f64| {
        let y = Ivl::from(y);
        let second = f11 * x.square() + f12 * x * y * Ivl::from(2.0) + f22 * y.square();
        rest + g1 * x + g2 * y + second * Ivl::from(0.5)
    };
    let (up_side, low_side) = (side(w), side(-w));
    let turn = g2 + f12 * x + f22 * Ivl::new(-w, w);
    let one = |x: Ivl, y: Ivl| x.lo > 0.0 && y.hi < 0.0;
    (one(up_side, low_side) || one(low_side, up_side)) && (turn.lo > 0.0 || turn.hi < 0.0)
}

/// Whether exactly one branch of `f = 0` runs through the wedge `|y| <= t x` from end to end of
/// `x`, `f(X) = rest + slope . X + X M X / 2` with some `M` in `bend` at every point, and
/// `grad f = slope + M X` with another: `f` has one sign on `y = t x`, the other on `y = -t x`,
/// and `f_y` has one sign between.
///
/// `f` is read over `x^2` and `f_y` over `x`, the quotients enclosed over all of `x`: a slope
/// may cancel the second order at one end and not at the other.
fn one_branch(rest: Ivl, slope: [Ivl; 2], bend: [Ivl; 3], t: f64, x: Ivl) -> bool {
    let ([g1, g2], [f11, f12, f22]) = (slope, bend);
    let inv = Ivl::from(1.0) / x;
    let side = |t: f64| {
        let t = Ivl::from(t);
        rest * inv.square()
            + (g1 + g2 * t) * inv
            + (f11 + f12 * t * Ivl::from(2.0) + f22 * t.square()) * Ivl::from(0.5)
    };
    let (up_side, low_side) = (side(t), side(-t));
    let turn = g2 * inv + f12 + f22 * Ivl::new(-t, t);
    let one = |x: Ivl, y: Ivl| x.lo > 0.0 && y.hi < 0.0;
    (one(up_side, low_side) || one(low_side, up_side)) && (turn.lo > 0.0 || turn.hi < 0.0)
}

/// The radius of the disc about a surface's own point that [`chart`] holds, for a wedge `h` long.
fn chart_reach(h: f64) -> f64 {
    1.02 * h
}

/// `s` over the plane of `e1, e2` about its point at `uv`, proved a graph of height along `n`
/// over the disc of radius [`chart_reach`] there, read from `origin`. Each piece the box meets
/// is continued over all of it and the pieces hulled, at the node too: over a piece the surface
/// is that piece's polynomial, expanded at the node.
fn chart(s: &Surface, uv: Point2, h: f64, origin: Point3, [e1, e2, n]: [Vec3; 3]) -> Option<Chart> {
    let bx = touch_end::ball_box(s, uv, 1.1 * h)?;
    let (u, v) = (
        Ivl::new(bx.x_min(), bx.x_max()),
        Ivl::new(bx.y_min(), bx.y_max()),
    );
    // Where on each axis a piece is named: the box's middle, or both sides of each knot in it.
    let homes = |axis: ParamAxis, x: Ivl| -> Vec<(f64, Approach)> {
        let mut at: Vec<f64> = match s {
            Surface::Nurbs(n) => n.knot_vector(axis).knots().to_vec(),
            _ => Vec::new(),
        };
        at.retain(|k| x.lo <= *k && *k <= x.hi);
        at.dedup();
        if at.is_empty() {
            return vec![(x.mid(), Approach::Above)];
        }
        at.iter()
            .flat_map(|&k| [(k, Approach::Below), (k, Approach::Above)])
            .collect()
    };
    // Every jet is read in the plane's own frame: `x` along `e1`, `y` along `e2`, `z` along `n`.
    let axes = [e1, e2, n].map(Vec3::to_array);
    let turned = |j: &Jet| {
        let [e1, e2, n] =
            [e1, e2, n].map(|v| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)));
        let t = |w: Vec3<Ivl>| Vec3::new(w.dot(e1), w.dot(e2), w.dot(n));
        Jet {
            p: t(j.p),
            su: t(j.su),
            sv: t(j.sv),
            suu: t(j.suu),
            suv: t(j.suv),
            svv: t(j.svv),
        }
    };
    let mut jets: Option<[Jet; 2]> = None;
    for &(pu, su) in &homes(ParamAxis::U, u) {
        for &(pv, sv) in &homes(ParamAxis::V, v) {
            let piece = Patch::at_from(s, Point2::new(pu, pv), [su, sv])?;
            // perf: the Bernstein form's products. Turned before it is boxed: a box taken in the
            // world's axes and then turned is too wide for a way at a small angle to the edge.
            let whole = match piece.jet_mapped(u, v, &axes) {
                Some(j) => j,
                None => turned(&piece.jet(u, v)?),
            };
            let mut node = piece.jet(Ivl::from(uv.x), Ivl::from(uv.y))?;
            node.p = node.p
                - Vec3::new(
                    Ivl::from(origin.x),
                    Ivl::from(origin.y),
                    Ivl::from(origin.z),
                );
            let node = turned(&node);
            jets = Some(match jets {
                Some([w, k]) => [w.hull(&whole), k.hull(&node)],
                None => [whole, node],
            });
        }
    }
    let [over, node] = jets?;
    let own = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ];
    let bend = touch_end::height_hessian_of(&over, own)?;
    let rates = |j: &Jet| -> Option<[[Ivl; 2]; 2]> {
        let (a11, a12, a21, a22) = (j.su.x, j.su.y, j.sv.x, j.sv.y);
        let det = a11 * a22 - a12 * a21;
        let zero = Ivl::from(0.0);
        (det.lo > 0.0 || det.hi < 0.0).then(|| {
            [
                [a22 / det, (zero - a21) / det],
                [(zero - a12) / det, a11 / det],
            ]
        })
    };
    let rate = rates(&over)?;
    // No way over the disc leaves the box: each parameter moves by less than its half side.
    let reach = chart_reach(h);
    let holds = rate
        .iter()
        .zip([(uv.x, u), (uv.y, v)])
        .all(|([p, q], (c, x))| up((p.mag() + q.mag()) * reach) < (c - x.lo).min(x.hi - c));
    if !holds {
        return None;
    }
    let [[u1, u2], [v1, v2]] = rates(&node)?;
    let (gu, gv) = (node.su.z, node.sv.z);
    Some(Chart {
        at: node.p,
        slope: [u1 * gu + v1 * gv, u2 * gu + v2 * gv],
        bend,
        rate,
    })
}

#[cfg(test)]
mod share_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    /// Work of `units` units, one at a time, on a share of 10 of `budget`: the answer, and what was
    /// charged for it.
    fn shared(mut budget: Budget, units: u64) -> (Result<(Option<u64>, u64), SsiError>, u64) {
        let got = on_share(&mut budget, 10, |own| {
            for _ in 0..units {
                own.charge(1)?;
            }
            Ok(Some(units))
        });
        (got, budget.charged())
    }

    /// Work on a share ends where the caller's payer has no more, as it does where the caller's
    /// limit is that low, and that is the caller's end. Running out of the share itself is none,
    /// also where the payer has just so much.
    #[test]
    fn a_share_ends_where_the_payer_has_no_more() {
        for payer in 0..=12 {
            for units in [0, 1, 7, 10, 11, 20] {
                let (got, charged) = shared(Budget::within(100, payer), units);
                let case = format!("{units} units, {payer} to pay");
                let asked = units.min(10);
                if payer < asked {
                    let ended = Budget::new(100).charge(101).unwrap_err();
                    assert_eq!(got, Err(ended.into()), "{case}");
                    assert_eq!(charged, payer + 1, "{case}");
                } else {
                    let made = (units <= 10).then_some(units);
                    assert_eq!(got, Ok((made, asked)), "{case}");
                    assert_eq!(charged, asked, "{case}");
                }
                assert_eq!(charged, shared(Budget::new(payer), units).1, "{case}");
            }
        }
        // a stop is a stop
        let mut budget = Budget::within(100, 5);
        let got = on_share::<()>(&mut budget, 10, |own| {
            own.charge(3)?;
            Err(SsiError::Stopped)
        });
        assert_eq!((got, budget.charged()), (Err(SsiError::Stopped), 3));
    }
}

#[cfg(test)]
mod node_way_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_nurbs_surface::Net;

    const TOL: f64 = 1e-6;

    /// Which of the ways `-x`, `+x`, `-y`, `+y` from the node at the origin are out of
    /// `x >= -room` at once, at the coincidence `tol`: the plane `z = 0` against
    /// `z = y (x - q(y))`, `q = q1 y + q2 y^2 + q3 y^3`, whose branches there are the line
    /// `y = 0` and `x = q(y)`. Both carry the height `k (x^2 - x y + y^2)` besides, which their
    /// difference does not show, and are turned off the axes, so that no rate is 0 but by
    /// rounding.
    fn left_on(k: f64, [q1, q2, q3]: [f64; 3], room: f64, tol: f64) -> [bool; 4] {
        let unit = |v: Vec3| Vec3::from(v.normalized().unwrap());
        let ex = unit(Vec3::new(1.0, 0.3, -0.2));
        let ez = unit(ex.cross(Vec3::new(0.1, 1.0, 0.4)));
        let ey = ez.cross(ex);
        let kv = |p: usize| {
            let ends = [-1.0, 1.0].into_iter();
            KnotVector::new(p, ends.flat_map(|t| vec![t; p + 1]).collect()).unwrap()
        };
        // Over [-1, 1]^2, of degree 2 in x and 4 in y: the blossoms of x, x^2 and of y to y^4.
        let blossoms = [
            [-1.0, 1.0, -1.0, 1.0],
            [-0.5, 0.0, 0.5, -1.0],
            [0.0, -1.0 / 3.0, 0.0, 1.0],
            [0.5, 0.0, -0.5, -1.0],
            [1.0, 1.0, 1.0, 1.0],
        ];
        let graph = |height: &dyn Fn(f64, [f64; 4]) -> f64| {
            let mut pts = Vec::new();
            for (x, x2) in [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)] {
                for b in blossoms {
                    let z = height(x, b) + k * (x2 - x * b[0] + b[1]);
                    pts.push((ex * x + ey * b[0] + ez * z).to_array());
                }
            }
            let net = Net::new(3, 5, pts).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(kv(2), kv(4), net, None).unwrap(),
            ))
        };
        let saddle = graph(&|x, [y, y2, y3, y4]| x * y - q1 * y2 - q2 * y3 - q3 * y4);
        let flat = graph(&|_, _| 0.0);
        let e = Extent2d::from_bounds(-room, -1.0, 1.0, 1.0).unwrap();
        let whole = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let surfaces = [&saddle, &flat];
        let m = March::new(
            surfaces,
            [&e, &whole],
            &[],
            tol,
            1e-9,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let st = m.state([Point2::new(0.0, 0.0); 2]).unwrap();
        let (dirs, _) = null_directions(&st).unwrap();
        let up = unit(ey + ex * q1);
        [-ex, ex, -up, up].map(|w| {
            let d = dirs.iter().find(|d| d.dot(w) > 0.999_999).unwrap();
            m.leaves_at_once(&st, *d)
        })
    }

    /// [`left_on`] on a plane, a cup and a cap, which leave the same ways out.
    fn left(q: [f64; 3], room: f64, tol: f64) -> [bool; 4] {
        let [flat, cup, cap] = [0.0, 2.0, -2.0].map(|k| left_on(k, q, room, tol));
        assert!(flat == cup && flat == cap, "{q:?}, room {room}");
        flat
    }

    /// Row PF7383: an extent that ends at the node, or past or short of it by a trim's fit, has
    /// no arc along the way straight out of it, and one along the way straight in.
    #[test]
    fn a_way_straight_out_of_the_extent_has_no_arc() {
        for room in [0.0, 1e-10, -1e-10, 3.0 * TOL] {
            for q2 in [0.0, 0.5, -0.5] {
                let [out, into, ..] = left([0.0, q2, 0.0], room, TOL);
                assert!(out && !into, "q2 {q2}, room {room}");
            }
        }
        // Room for an arc longer than the node's own place.
        assert_eq!(left([0.0, 0.5, 0.0], 5.0 * TOL, TOL), [false; 4]);
    }

    /// A way along the extent's edge, or tangent to it, is walked however little room it has at
    /// the node: bending into the extent it is an arc of the crossing.
    #[test]
    fn a_way_along_the_edge_or_tangent_to_it_is_walked() {
        for q2 in [0.0, 0.5, 1e-3, -1e-3] {
            for room in [0.0, 1e-10, -1e-10] {
                let [.., down, up] = left([0.0, q2, 0.0], room, TOL);
                assert!(!down && !up, "q2 {q2}, room {room}");
            }
        }
    }

    /// Both ways of `x = q(y)`: at the slope 0.1 the way up goes out for good, and is proved to.
    /// With `12 y^3` on it, nothing to second order at the node, it is back over the edge at
    /// y = 0.091 and never farther out than 0.0035, under the 0.004 a point is on the edge
    /// within: it is an arc of the extent, and walked.
    #[test]
    fn a_way_the_third_order_brings_back_is_walked() {
        let [.., down, up] = left([-0.1, 0.0, 0.0], 0.0, 1e-3);
        assert!(!down && up);
        let deepest = 0.1 * (0.1_f64 / 36.0).sqrt() * (2.0 / 3.0);
        assert!(deepest < NEAR * 1e-3 && 0.1 * 0.091 > 2.0 * NEAR * 1e-3);
        let [.., down, up] = left([-0.1, 0.0, 12.0], 0.0, 1e-3);
        assert!(!down && !up);
    }

    /// The edge [`March::rim_beside`] ends a walk at that comes round the unit cylinder about
    /// `(0, c)` to its seam, at the angle `a` from straight down, on `z = 0` over `y >= 0`. The
    /// cylinder is its periodic net.
    fn at_seam(c: f64, a: f64, tol: f64) -> Option<(usize, usize)> {
        let (sn, cs) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
        let z = Vec3::new(0.0, 0.0, 1.0);
        let f = scx_num::frame::Frame::new(Point3::new(0.0, c, 0.0), z, Vec3::new(sn, -cs, 0.0));
        let sense = scx_num::frame::Sense::Forward;
        let wall = scx_surface::Cylinder::new(f.unwrap(), Length::from_mm(1.0), sense).unwrap();
        let round = Extent2d::from_bounds(0.0, -1.0, core::f64::consts::TAU, 1.0).unwrap();
        let wall = Surface::Cylinder(wall).to_nurbs(&round).unwrap();
        let wall = Surface::Nurbs(Arc::new(wall));
        let kv = |lo: f64, hi: f64| KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
        let corners = [(-2.0, 0.0), (-2.0, 3.0), (2.0, 0.0), (2.0, 3.0)];
        let net = Net::new(2, 2, corners.map(|(x, y)| [x, y, 0.0]).to_vec()).unwrap();
        let flat = NurbsSurface::new(kv(-2.0, 2.0), kv(0.0, 3.0), net, None).unwrap();
        let flat = Surface::Nurbs(Arc::new(flat));
        let sheet = Extent2d::from_bounds(-2.0, 0.0, 2.0, 3.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let m = March::new(
            [&wall, &flat],
            [&round, &sheet],
            &[],
            tol,
            1e-9,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let on_seam = Point2::new(core::f64::consts::TAU, 0.0);
        let st = m.state([on_seam, Point2::new(sn, c - cs)]).unwrap();
        let fr = frame(&st).unwrap();
        let sign = fr.t.dot(Vec3::new(cs, sn, 0.0)).signum();
        m.rim_beside(&st, &fr, sign, (0, 0))
    }

    /// Row PF5548, t2 1252I: a curve whose tangent at a seam takes it over the other face's edge
    /// within the coincidence, and that turns back at once, never over the edge or only touching
    /// it, goes on across the seam. One that does cross the edge at the seam ends there, whichever
    /// a hair before the other.
    #[test]
    fn a_walk_ends_at_an_edge_on_a_seam_only_where_the_curve_crosses_it() {
        for tol in [1e-5, 1e-6, 1e-3] {
            for part in [0.0, 0.125, 0.2] {
                let c = 1.0 + part * tol * tol;
                assert_eq!(at_seam(c, -0.5 * tol, tol), None, "{tol:e} {part}");
            }
            // coming down on the left, at 73, 46 and 18 degrees to the edge
            for c in [0.3, 0.72, 0.95] {
                for hair in [0.0, 1e-9, -1e-9] {
                    let a = -scx_num::fmath::acos(c) + hair;
                    let at = at_seam(c, a, tol);
                    assert_eq!(at, Some((1, 1)), "{tol:e} {c} {hair:e}");
                }
            }
        }
    }

    /// Whether the way `+x` from the origin on `z = 8 F` against `z = -8 F`,
    /// `F = (x - a) y + x^2 / 100`, is out of `x <= room` at once.
    fn past_asymptote(a: f64, room: f64, tol: f64, start: Start) -> bool {
        let kv = |p: usize| {
            let ends = [-1.0, 1.0].into_iter();
            KnotVector::new(p, ends.flat_map(|t| vec![t; p + 1]).collect()).unwrap()
        };
        let [up, down] = [8.0, -8.0].map(|k| {
            let mut pts = Vec::new();
            for (x, x2) in [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)] {
                for y in [-1.0, 1.0] {
                    pts.push([x, y, k * ((x - a) * y + 0.01 * x2)]);
                }
            }
            let net = Net::new(3, 2, pts).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(kv(2), kv(1), net, None).unwrap(),
            ))
        });
        let e = Extent2d::from_bounds(-1.0, -1.0, room, 1.0).unwrap();
        let whole = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let m = March::new(
            [&up, &down],
            [&e, &whole],
            &[],
            tol,
            1e-9,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let st = m.state([Point2::new(0.0, 0.0); 2]).unwrap();
        let d = Vec3::new(1.0, 0.0, 0.0);
        m.way_past([&up, &down], &st, d, (0, 0), start)
    }

    /// Row PF5548, t2 1259J: `y = 0.01 x^2 / (a - x)` leaves the origin along `x` and runs up its
    /// asymptote `x = a`, short of the edge at `2 a`. The other branch, past the asymptote, is out
    /// of the extent all along and is no way of this one's. With the asymptote behind the origin
    /// the curve does cross the edge.
    #[test]
    fn an_exit_on_a_branch_the_curve_never_joins_is_not_its_own() {
        for tol in [1e-5, 1e-6, 1e-3] {
            let (a, room) = (0.25 * tol, 0.5 * tol);
            // the wedge alone does not tell them apart
            assert!(past_asymptote(a, room, tol, Start::Node), "{tol:e}");
            assert!(!past_asymptote(a, room, tol, Start::Curve), "{tol:e}");
            assert!(
                past_asymptote(-2.0 * tol, room, tol, Start::Curve),
                "{tol:e}"
            );
        }
    }

    /// `256 x^2 + x y` and `256 x^2` over [-1, 1]^2.
    fn steep() -> [Surface; 2] {
        let kv = |p: usize| {
            let ends = [-1.0, 1.0].into_iter();
            KnotVector::new(p, ends.flat_map(|t| vec![t; p + 1]).collect()).unwrap()
        };
        [1.0, 0.0].map(|cross| {
            let mut pts = Vec::new();
            for (x, z) in [(-1.0, 256.0), (0.0, -256.0), (1.0, 256.0)] {
                for y in [-1.0, 1.0] {
                    pts.push([x, y, z + cross * x * y]);
                }
            }
            let net = Net::new(3, 2, pts).unwrap();
            Surface::Nurbs(Arc::new(
                NurbsSurface::new(kv(2), kv(1), net, None).unwrap(),
            ))
        })
    }

    /// Whether the way `-x` from the node at the origin of [`steep`] is out of `x >= -room` at
    /// once, the second surface's point taken at `x = off`; and how far off the node the way
    /// crosses the edge, in space.
    fn steep_left(room: f64, off: f64, tol: f64) -> (bool, f64) {
        let [a, b] = steep();
        let e = Extent2d::from_bounds(-room, -1.0, 1.0, 1.0).unwrap();
        let whole = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let m = March::new(
            [&a, &b],
            [&e, &whole],
            &[],
            tol,
            1e-9,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let st = m
            .state([Point2::new(0.0, 0.0), Point2::new(off, 0.0)])
            .unwrap();
        let (dirs, _) = null_directions(&st).unwrap();
        let d = dirs.iter().find(|d| d.x < -0.999).unwrap();
        let at = Point2::new(-room, 0.0);
        assert!(a.point(at).distance(b.point(at)) < 1e-12);
        (m.leaves_at_once(&st, *d), a.point(at).distance(st.p))
    }

    /// The height both surfaces share counts: the way crosses the edge 0.0039 off the node in
    /// the tangent plane and 0.0055 off it in space, past the 0.004 that is the node's place.
    #[test]
    fn a_way_whose_height_takes_it_off_the_node_is_walked() {
        let tol = 1e-3;
        let (left, off) = steep_left(0.0039, 0.0, tol);
        assert!(!left && off > NEAR * tol, "{off}");
        // At a tenth the coincidence the height over the node's place is a hundredth, and what
        // is left of the 0.0004 along the plane is over 0.00039.
        let (left, off) = steep_left(0.00038, 0.0, 0.1 * tol);
        assert!(left && off < 0.1 * NEAR * tol, "{off}");
        let (left, off) = steep_left(0.000399, 0.0, 0.1 * tol);
        assert!(!left && off > 0.1 * NEAR * tol, "{off}");
    }

    /// The node's two points stand apart along the plane: each surface is read about its own, so
    /// the way, which is where it was, is told as before.
    #[test]
    fn a_node_whose_points_stand_apart_is_read_from_each() {
        for off in [1e-12, 1e-7, -1e-6, 1e-6] {
            for (room, out) in [(0.0, true), (0.00038, true), (0.000399, false)] {
                assert_eq!(steep_left(room, off, 1e-4).0, out, "{off} {room}");
            }
        }
    }

    /// `f = x y - s y` is `x (1 - s / x) y`: with `s` twice the start its `f_y` is below 0 there
    /// and above 0 past `s`, where the two sides' signs change over; with half of it, one sign.
    #[test]
    fn a_slope_that_turns_the_wedge_over_is_seen() {
        let x = Ivl::new(1.0, 8.0);
        let zero = Ivl::from(0.0);
        let read = |rest: f64, s: f64| {
            let (slope, bend) = ([zero, Ivl::from(-s)], [zero, Ivl::from(1.0), zero]);
            one_branch(Ivl::from(rest), slope, bend, 0.125, x)
        };
        assert!(read(0.0, 0.0) && read(0.0, 0.5) && read(0.0, -2.0));
        assert!(!read(0.0, 2.0) && !read(0.0, 1.5) && !read(0.0, 7.5));
        // A gap the second order passes only farther out.
        assert!(!read(0.5, 0.0) && read(0.1, 0.0));
    }

    /// A point whose terms cancel is read with their rounding, also where it is evaluated as 0.
    #[test]
    fn the_nodes_place_is_enclosed_not_taken_as_evaluated() {
        let [a, _] = steep();
        let axes = [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        ];
        assert_eq!(a.point(Point2::new(0.0, 0.0)).z.abs(), 0.0);
        for x in [0.0, 1e-3 / 3.0] {
            let uv = Point2::new(x, 0.0);
            let z = chart(&a, uv, 1e-6, a.point(uv), axes).unwrap().at.z;
            assert!(z.lo < 0.0 && z.hi > 0.0 && z.mag() < 1e-10, "{z:?}");
        }
    }
}

#[cfg(test)]
mod strip_tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_curve::{Line, Line2};
    use scx_num::units::Resolution;
    use scx_nurbs_surface::Net;

    /// The flat bilinear patch over `u` and `v` with corner `at(u, v)`.
    fn quad(u: [f64; 2], v: [f64; 2], at: impl Fn(f64, f64) -> [f64; 3]) -> (Surface, Extent2d) {
        let kv = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = vec![
            at(u[0], v[0]),
            at(u[0], v[1]),
            at(u[1], v[0]),
            at(u[1], v[1]),
        ];
        let n = NurbsSurface::new(kv(u), kv(v), Net::new(2, 2, points).unwrap(), None).unwrap();
        (
            Surface::Nurbs(Arc::new(n)),
            Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap(),
        )
    }

    /// PF3957: a wall leaning `0.05` rad from a floor, their crossing along the wall's `v`
    /// low side a stretch: the march's strip answer is [`strip_foot`]'s, kept by the uv's bits
    /// and read back the same, inside the strip and past it.
    #[test]
    fn a_strip_answer_is_kept_and_read_back_the_same() {
        let tol = 1e-6;
        let ang: f64 = 0.05;
        let (s, c) = scx_num::fmath::sin_cos(ang);
        let wall = quad([2.0, 8.0], [0.0, 1.0], |u, v| [u, v * c, v * s]);
        let floor = quad([0.0, 10.0], [-5.0, 5.0], |u, v| [u, v, 0.0]);
        let curve =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let foot = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let pcurves = [foot.clone(), foot];
        let over = Extent1d::new(2.0, 8.0).unwrap();
        let along = [Along {
            curve: &curve,
            over,
            pcurves: &pcurves,
            strip: Some((0, RimSide::VLow)),
            aim: None,
        }];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let res = Resolution::new(Length::from_mm(tol)).unwrap().approx().mm();
        let mut m = March::new(
            [&wall.0, &floor.0],
            [&wall.1, &floor.1],
            &along,
            tol,
            res,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let width = tol / s;
        let ask = |v: f64| [Point2::new(5.0, v), Point2::new(5.0, v * c)];
        let fresh = |v: f64| {
            strip_foot(
                [&wall.0, &floor.0],
                tol,
                0,
                RimSide::VLow,
                &over,
                &pcurves,
                Point2::new(5.0, v),
            )
            .map(|_| (0, None))
        };
        for v in [0.5 * width, 0.5] {
            let first = m.strip_at(&ask(v));
            assert_eq!(first, fresh(v));
            assert_eq!(m.strip_at(&ask(v)), first);
        }
        assert_eq!(m.strip_at(&ask(0.5 * width)), Some((0, None)));
        assert_eq!(m.strip_at(&ask(0.5)), None);
        assert_eq!(m.strips.len(), 2);
    }

    /// The Bernstein coefficients on `u` in `[lo, hi]` of the quadratic `f`, from its values.
    fn bernstein([lo, hi]: [f64; 2], f: impl Fn(f64) -> f64) -> [f64; 3] {
        let [a, m, b] = [f(lo), f(0.5 * (lo + hi)), f(hi)];
        [a, 2.0 * m - 0.5 * (a + b), b]
    }

    /// An arc over a floor and the wall `z = k y q`, which cross along the floor's side `y = 0`
    /// and touch on it where `q` is zero. The side is `x(u)`, `x` and `q` quadratics of `u` over
    /// `us`. The arc comes from `(from_x, 1)`, outside the strip, running `off` degrees aside of
    /// its way to the side at `x = aimed`; is on the side at `u = way[0]`; and leaves the floor at
    /// `way[1]` with a last step `h`. Where it is ended, by the `x` of the touch, and what the
    /// march then owes.
    fn ended_at(
        us: [f64; 2],
        x: impl Fn(f64) -> f64,
        q: impl Fn(f64) -> f64,
        way: [f64; 2],
        [from_x, aimed, off]: [f64; 3],
        h: f64,
        rule: Rule,
    ) -> Option<(f64, Vec<Owed>)> {
        const TOL: f64 = 1e-5;
        // a power of two: the walls' lean is then exactly zero where `q` is
        const K: f64 = 1.0 / 2048.0;
        let ku = || KnotVector::new(2, [[us[0]; 3], [us[1]; 3]].concat()).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
        let (xs, qs) = (bernstein(us, &x), bernstein(us, &q));
        let sheet = |k: f64| {
            let row = |(x, q): (f64, f64)| [[x, 0.0, 0.0], [x, 2.0, 2.0 * k * q]];
            let net = Net::new(3, 2, xs.into_iter().zip(qs).flat_map(row).collect()).unwrap();
            let s = NurbsSurface::new(ku(), kv.clone(), net, None).unwrap();
            Surface::Nurbs(Arc::new(s))
        };
        let (floor, wall) = (sheet(0.0), sheet(K));
        let e = Extent2d::from_bounds(us[0], 0.0, us[1], 2.0).unwrap();
        let side = NurbsCurve::new(ku(), xs.map(|x| [x, 0.0, 0.0]).to_vec(), None).unwrap();
        let foot = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
        let along = [Along {
            curve: &Curve::Nurbs(Arc::new(side)),
            over: Extent1d::new(us[0], us[1]).unwrap(),
            pcurves: &[foot.clone(), foot],
            strip: Some((0, RimSide::VLow)),
            aim: None,
        }];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let res = Resolution::new(Length::from_mm(TOL)).unwrap().approx().mm();
        let mut m = March::new(
            [&floor, &wall],
            [&e, &e],
            &along,
            TOL,
            res,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        m.rule = rule;
        let vert = |p: Point3, uv: Point2, t: Vec3| Vert {
            p,
            uv: [uv; 2],
            t,
            vel: [Vec2::new(0.0, 0.0); 2],
            node: None,
            arrive: None,
            sided: false,
            limited: None,
        };
        // the parameter of the arc's first point: `x` rises or falls all along `us`
        let up = x(us[1]) > x(us[0]);
        let (mut lo, mut hi) = (us[0], us[1]);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if (x(mid) < from_x) == up {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let run = Vec3::new(aimed - from_x, -1.0, 0.0);
        let (sn, cs) = scx_num::fmath::sin_cos(off.to_radians());
        let run = Vec3::new(run.x * cs - run.y * sn, run.x * sn + run.y * cs, 0.0);
        let run = run * (1.0 / run.length());
        let verts = [
            vert(Point3::new(from_x, 1.0, 0.0), Point2::new(lo, 1.0), run),
            vert(
                Point3::new(x(way[0]), 0.0, 0.0),
                Point2::new(way[0], 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            ),
        ];
        assert!(m.strip_at(&verts[0].uv).is_none() && m.strip_at(&verts[1].uv).is_some());
        let exit = m.state([Point2::new(way[1], 0.0); 2]).unwrap();
        let (kept, v, _) = m.passed_touch(&verts, &exit, h).unwrap()?;
        assert_eq!(kept, 1);
        Some((v.p.x, m.sampled_owed.clone()))
    }

    /// [`ended_at`] over the side from -1 to 17, `q = (x - a)(x - b)`, the arc on the side at 0
    /// and out at 16, the side written along `x` and against it: the two agree.
    fn between(roots: [f64; 2], run: [f64; 3], rule: Rule) -> Option<(f64, Vec<Owed>)> {
        let [a, b] = roots;
        let q = |x: f64| (x - a) * (x - b);
        let there = ended_at([-1.0, 17.0], |u| u, q, [0.0, 16.0], run, 0.5, rule);
        let back = ended_at(
            [-17.0, 1.0],
            |u| -u,
            |u| q(-u),
            [0.0, -16.0],
            run,
            0.5,
            rule,
        );
        match (&there, &back) {
            (Some((x, owed)), Some((y, also))) => {
                assert!((x - y).abs() < 1e-9 && owed == also, "{there:?}, {back:?}");
            }
            (None, None) => {}
            _ => panic!("{there:?} one way, {back:?} the other"),
        }
        there
    }

    /// PF7392: two touches in the search's first step, one to each side of where the arc came
    /// into the strip. The one it ran past ends it, not the one further back it never came by;
    /// the one it cannot be told from (within 0.27 there), not a further one ahead; and neither where
    /// it can be told from neither. Whichever way the side is written.
    #[test]
    fn an_arc_ends_at_the_nearer_touch_it_can_have_met_whichever_way_the_side_runs() {
        let ends = |roots: [f64; 2], aimed: f64| between(roots, [0.3, aimed, 0.0], Rule::SAMPLED);
        let at = |got: Option<(f64, Vec<Owed>)>, want: f64| {
            let (x, owed) = got.unwrap();
            assert!((x - want).abs() < 1e-9, "{x}, not {want}");
            assert_eq!(owed, [Owed::RimStripWidth]);
        };
        at(ends([-0.9, 0.1], 0.1), 0.1);
        at(ends([-0.15, 0.5], 0.2), -0.15);
        assert_eq!(ends([-0.1, 0.1], 0.0), None);
        // under Prove the arc goes on
        assert_eq!(between([-0.9, 0.1], [0.3, 0.1, 0.0], Rule::CERTIFIED), None);
    }

    /// Row PF7452: a last step of 6 over the side between its two touches. The arc ends at the one
    /// on the side it came from, whichever is nearer its exit, whichever way the side is written.
    #[test]
    fn a_step_out_between_two_touches_ends_at_the_one_the_arc_came_by() {
        const TOL: f64 = 1e-5;
        const K: f64 = 1.0 / 2048.0;
        let ended = |dir: f64, roots: [f64; 2], from: f64| {
            let ku = || KnotVector::new(2, vec![-8.0, -8.0, -8.0, 8.0, 8.0, 8.0]).unwrap();
            let kv = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
            let xs = [-8.0, 0.0, 8.0].map(|u| dir * u);
            let qs = bernstein([-8.0, 8.0], |u| (dir * u - roots[0]) * (dir * u - roots[1]));
            let sheet = |k: f64| {
                let row = |(x, q): (f64, f64)| [[x, 0.0, 0.0], [x, 2.0, 2.0 * k * q]];
                let net = Net::new(3, 2, xs.into_iter().zip(qs).flat_map(row).collect()).unwrap();
                let s = NurbsSurface::new(ku(), kv.clone(), net, None).unwrap();
                Surface::Nurbs(Arc::new(s))
            };
            let (floor, wall) = (sheet(0.0), sheet(K));
            let e = Extent2d::from_bounds(-8.0, 0.0, 8.0, 2.0).unwrap();
            let side = NurbsCurve::new(ku(), xs.map(|x| [x, 0.0, 0.0]).to_vec(), None).unwrap();
            let foot =
                Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
            let along = [Along {
                curve: &Curve::Nurbs(Arc::new(side)),
                over: Extent1d::new(-8.0, 8.0).unwrap(),
                pcurves: &[foot.clone(), foot],
                strip: Some((0, RimSide::VLow)),
                aim: None,
            }];
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let res = Resolution::new(Length::from_mm(TOL)).unwrap().approx().mm();
            let mut m = March::new(
                [&floor, &wall],
                [&e, &e],
                &along,
                TOL,
                res,
                None,
                &mut budget,
                &stop,
            )
            .unwrap();
            let way = Vec3::new(-from, -1.0, 0.0);
            let last = Vert {
                p: Point3::new(from, 1.0, 0.0),
                uv: [Point2::new(dir * from, 1.0); 2],
                t: way * (1.0 / way.length()),
                vel: [Vec2::new(0.0, 0.0); 2],
                node: None,
                arrive: None,
                sided: false,
                limited: None,
            };
            let t = last.t;
            let exit = m.state([Point2::new(0.0, 0.0); 2]).unwrap();
            m.curve_end(&[last], &exit, t, 6.0).unwrap().unwrap().0.p.x
        };
        for dir in [1.0, -1.0] {
            // both touches in one step of the search, then the other in an earlier one
            for (roots, from, want) in [
                ([-3.8, 3.8], -4.2, -3.8),
                ([-3.8, 3.8], 4.2, 3.8),
                ([-3.8, 1.5], -4.2, -3.8),
                ([-1.5, 3.8], 4.2, 3.8),
                // the only touch, ahead
                ([-7.0, 1.5], -4.2, 1.5),
            ] {
                let x = ended(dir, roots, from);
                assert!((x - want).abs() < 1e-9, "{x}, not {want}, written {dir}");
            }
        }
    }

    /// PF7392: a touch exactly at the end of the side, which the search's first step is clamped to,
    /// 0.75 behind where the arc came into the strip: it is not to be mistaken for that point, and
    /// the arc goes on, whichever way the side is written.
    #[test]
    fn a_touch_exactly_at_the_end_of_the_side_is_not_moved_to_where_the_arc_came_in() {
        let run = [1.1, 0.75, 0.0];
        let (us, way) = ([0.0, 32.0], [0.75, 16.75]);
        assert_eq!(
            ended_at(us, |u| u, |u| u, way, run, 0.5, Rule::SAMPLED),
            None
        );
        let (us, way) = ([-32.0, 0.0], [-0.75, -16.75]);
        assert_eq!(
            ended_at(us, |u| -u, |u| -u, way, run, 0.5, Rule::SAMPLED),
            None
        );
    }

    /// PF7392: a touch exactly on a parameter the search reads is that touch, whichever way the
    /// side is written and whichever sign the walls' lean has beside it. The side runs from -8 to
    /// 24, the arc on it from 0 to 16: a step is 1.
    #[test]
    fn a_touch_exactly_on_a_step_of_the_search_is_kept() {
        let ends = |q: &dyn Fn(f64) -> f64, aimed: f64| {
            let run = [aimed + 0.3, aimed, 0.0];
            let there = ended_at([-8.0, 24.0], |u| u, q, [0.0, 16.0], run, 0.5, Rule::SAMPLED);
            let back = ended_at(
                [-24.0, 8.0],
                |u| -u,
                |u| q(-u),
                [0.0, -16.0],
                run,
                0.5,
                Rule::SAMPLED,
            );
            [there, back].map(|e| e.map(|e| e.0))
        };
        for sign in [-1.0, 1.0] {
            // one step behind: not met
            assert_eq!(ends(&|x| sign * (x + 1.0), 0.0), [None; 2]);
            // one step ahead, half a step ahead (the first halving), and where the arc came in
            for touch in [1.0, 0.5, 0.0] {
                assert_eq!(ends(&|x| sign * (x - touch), touch), [Some(touch); 2]);
            }
        }
    }

    /// PF7392: a touch exactly where the arc came into the strip is that touch, the walls' lean
    /// changing no sign there.
    #[test]
    fn a_touch_exactly_where_the_arc_came_in_is_kept_without_a_change_of_sign() {
        for sign in [-1.0, 1.0] {
            let q = |x: f64| sign * x * x;
            let run = [0.3, 0.0, 0.0];
            let (us, way) = ([-8.0, 24.0], [0.0, 16.0]);
            let got = ended_at(us, |u| u, q, way, run, 0.5, Rule::SAMPLED);
            assert_eq!(got.map(|e| e.0), Some(0.0));
        }
    }

    /// PF7392: an arc that runs 19.9 degrees aside of its way to the touch ends there, one that
    /// runs 20.1 degrees aside goes on, to either side and whichever way the side is written.
    #[test]
    fn an_arc_ends_at_a_touch_within_the_span_turn_and_not_past_it() {
        for side in [-1.0, 1.0] {
            let aside = |off: f64| between([-0.9, 0.1], [0.3, 0.1, side * off], Rule::SAMPLED);
            assert!(aside(19.9).is_some());
            assert_eq!(aside(20.1), None);
        }
    }

    /// PF7392: a touch within the last step of the exit is left to the exit's own search, at
    /// the side's speed at the exit. The side `x = 16 u^2` is run through at 8 to 32 a unit of `u`;
    /// a touch 2 short of the exit is no such one with a step of 1, and one 1 short is with a
    /// step of 1.5, where the speed at the other end says the opposite.
    #[test]
    fn a_touch_in_the_last_step_is_judged_by_the_speed_at_the_exit() {
        let x = |u: f64| 16.0 * u * u;
        let ends = |way: [f64; 2], touch: f64, h: f64| {
            let run = [touch + 1.0, touch, 0.0];
            ended_at([0.1, 1.0], x, |u| x(u) - touch, way, run, h, Rule::SAMPLED).map(|e| e.0)
        };
        assert!((ends([0.25, 1.0], 14.0, 1.0).unwrap() - 14.0).abs() < 1e-9);
        assert_eq!(ends([1.0, 0.25], 2.0, 1.5), None);
    }
}

#[cfg(test)]
mod seam_close_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Resolution;
    use scx_surface::{Plane, Sphere};

    /// PF4331: the plane `x = 2.5` cuts the NURBS sphere of radius 3 (its `u` seam the meridian
    /// at `+x`) in a small circle across the seam twice, and the march's only seed is where it
    /// crosses, on the seam (an interior start the pin's local solve puts there). Seeded on
    /// either side of the seam, the loop comes back to its start from the other side: it is
    /// cut at seam nodes there, two arcs, and no pcurve span crosses the period (the fairing
    /// tip of aircraft feature 94, refused as uncertified when the joint crossed it).
    #[test]
    fn a_loop_seeded_on_a_seam_is_cut_there_not_joined_across_it() {
        let v3 = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
        let frame = |o: [f64; 3], z: [f64; 3], x: [f64; 3]| {
            Frame::new(Point3::new(o[0], o[1], o[2]), v3(z), v3(x)).unwrap()
        };
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let sphere = Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(3.0),
            Sense::Forward,
        )
        .unwrap();
        let ball = Surface::Nurbs(Arc::new(Surface::Sphere(sphere).to_nurbs(&whole).unwrap()));
        let plane = Surface::Plane(Plane::new(frame(
            [2.5, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
        )));
        let flat = Extent2d::from_bounds(-3.0, -3.0, 3.0, 3.0).unwrap();
        // Where the circle crosses the seam above the equator: on the seam meridian, by
        // bisection on its height.
        let z0 = 2.75_f64.sqrt();
        let (mut lo, mut hi) = (0.5, 1.0);
        let up = ball.point(Point2::new(0.0, hi)).z > ball.point(Point2::new(0.0, lo)).z;
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if (ball.point(Point2::new(0.0, mid)).z < z0) == up {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let v0 = 0.5 * (lo + hi);
        let at = ball.point(Point2::new(0.0, v0));
        assert!((at.x - 2.5).abs() < 1e-9 && at.y.abs() < 1e-9, "{at:?}");
        let tol = 1e-6;
        let res = Resolution::new(Length::from_mm(1e-9))
            .unwrap()
            .approx()
            .mm();
        for u in [0.0, 1.0] {
            let seed = Seed::found(
                at,
                [Point2::new(u, v0), Point2::new(0.0, at.z)],
                super::super::loops::Site::Interior,
            );
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = march(
                [&ball, &plane],
                [&whole, &flat],
                &[seed],
                &[],
                &[],
                &[],
                tol,
                res,
                None,
                None,
                false,
                Rule::CERTIFIED,
                &mut budget,
                &stop,
            )
            .unwrap_or_else(|e| panic!("seeded at u = {u}: {e:?}"));
            assert_eq!(got.branches.len(), 2, "seeded at u = {u}");
            for b in &got.branches {
                assert!(matches!(b.ends, Ends::Open { .. }), "{:?}", b.ends);
                let mut ks = b.curve.knots().to_vec();
                ks.dedup();
                let mut last: Option<f64> = None;
                for w in ks.windows(2) {
                    for i in 0..=16 {
                        let t = w[0] + (w[1] - w[0]) * f64::from(i) / 16.0;
                        let x = b.pcurves[0].point(t).x;
                        if let Some(l) = last {
                            assert!((x - l).abs() < 0.25, "seeded at u = {u}: u {l} -> {x}");
                        }
                        last = Some(x);
                    }
                }
            }
        }
    }

    /// Row PF9141: the plane `z = 0` through the centre of a sphere of radius 5 whose axis leans,
    /// its extent one turn from `from`, so that the sphere's knot at 0 or at 1 lies `4e-14` of a
    /// turn inside the seam the loop is seeded on. The end beside the knot is put on it, and the
    /// loop's other end was put on the same line, a turn away from where it stands: the last span
    /// ran the whole turn back, and was split to the resolution under the sampled rule.
    #[test]
    fn a_loop_from_a_seam_a_rounding_off_a_knot_goes_round_once() {
        let x = Vec3::new(1.0, 0.2, 0.0);
        let lean = Frame::new(Point3::ORIGIN, Vec3::new(0.3, -0.4, 0.86), x).unwrap();
        let ball = Sphere::new(lean, Length::from_mm(5.0), Sense::Forward).unwrap();
        let ball = Surface::Sphere(ball);
        let level = Frame::new(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
        let ex = Vec3::from(level.x());
        let ey = Vec3::from(level.z()).cross(ex);
        let level = Surface::Plane(Plane::new(level));
        let flat = Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap();
        for from in [0.0, -4e-14, 4e-14] {
            let turn = Extent2d::from_bounds(from, 0.0, from + 1.0, 1.0).unwrap();
            // where the seam's meridian, from the pole below to the one above, is level
            let (mut lo, mut hi) = (0.0, 1.0);
            for _ in 0..60 {
                let mid = 0.5 * (lo + hi);
                if ball.point(Point2::new(from, mid)).z < 0.0 {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let on = Point2::new(from, 0.5 * (lo + hi));
            let at = ball.point(on);
            let foot = {
                let v = at - Point3::ORIGIN;
                Point2::new(v.dot(ex), v.dot(ey))
            };
            for rule in [Rule::SAMPLED, Rule::CERTIFIED] {
                let seed = Seed::found(at, [foot, on], super::super::loops::Site::Interior);
                // 119 steps round, each span tested once or twice
                let mut budget = Budget::new(2_000);
                let got = march(
                    [&level, &ball],
                    [&flat, &turn],
                    &[seed],
                    &[],
                    &[],
                    &[],
                    1e-5,
                    1e-9,
                    Some(Length::from_mm(1e-6)),
                    None,
                    false,
                    rule,
                    &mut budget,
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("from {from:e}: {e:?}"));
                let (mut long, mut gone) = (0.0, 0.0);
                for b in &got.branches {
                    let mut ks = b.curve.knots().to_vec();
                    ks.dedup();
                    let p = |t: f64| {
                        let [x, y, z] = b.curve.point(t, Approach::Above).unwrap();
                        Point3::new(x, y, z)
                    };
                    for w in ks.windows(2) {
                        long += p(w[0]).distance(p(w[1]));
                        gone += (b.pcurves[1].point(w[1]).x - b.pcurves[1].point(w[0]).x).abs();
                    }
                }
                let once = 10.0 * core::f64::consts::PI;
                assert!((gone - 1.0).abs() < 1e-9, "from {from:e}: {gone} turns");
                assert!(
                    long < once + 1e-6 && long > 0.99 * once,
                    "from {from:e}: {long}"
                );
            }
        }
    }

    /// Row PF8339: a cylinder and a cone about one axis cross in a circle of radius 10, their
    /// seams `gap` apart along it. The loop is seeded on the cylinder's seam, just before the
    /// cone's or just past it. Just past, the walk met its start again before it was moved across
    /// the cone's seam, and the closing span crossed the cone's whole period.
    #[test]
    fn a_loop_seeded_beside_two_seams_is_closed_across_both() {
        let mm = Length::from_mm;
        // a cylinder's `u` is the length round it
        let once = 20.0 * core::f64::consts::PI;
        let round = Extent2d::from_bounds(0.0, -2.0, once, 2.0).unwrap();
        // a cone's `u` is in turns
        let turn = Extent2d::from_bounds(0.0, -2.0, 1.0, 2.0).unwrap();
        let net = |s: Surface, e: &Extent2d| Surface::Nurbs(Arc::new(s.to_nurbs(e).unwrap()));
        let z = Vec3::new(0.0, 0.0, 1.0);
        let about = |a: f64| {
            let (sn, cs) = scx_num::fmath::sin_cos(a);
            Frame::new(Point3::ORIGIN, z, Vec3::new(cs, sn, 0.0)).unwrap()
        };
        let wall = scx_surface::Cylinder::new(about(0.0), mm(10.0), Sense::Forward).unwrap();
        let wall = net(Surface::Cylinder(wall), &round);
        let tol = 1e-5;
        for gap in [-9e-6, -1e-6, 0.0, 1e-6, 9e-6] {
            let a = core::f64::consts::FRAC_PI_4;
            let cone = scx_surface::Cone::new(about(gap / 10.0), mm(10.0), a, Sense::Forward);
            let cone = net(Surface::Cone(cone.unwrap()), &turn);
            let on = |s: &Surface, u: f64, v: f64| s.point(Point2::new(u, v));
            let at = on(&wall, 0.0, 0.0);
            // the start's place on the cone, past its seam by `-gap` or a turn on from there
            let (end, by) = if gap > 0.0 { (1.0, -1e-7) } else { (0.0, 1e-7) };
            let step = on(&cone, end + by, 0.0).distance(on(&cone, end, 0.0));
            let u = end + by * gap.abs() / step;
            assert!(on(&cone, u, 0.0).distance(at) < 1e-8, "{gap:e}");
            for swap in [false, true] {
                let mut extents = [&round, &turn];
                let (mut pair, mut uv) =
                    ([&wall, &cone], [Point2::new(0.0, 0.0), Point2::new(u, 0.0)]);
                if swap {
                    pair.reverse();
                    uv.reverse();
                    extents.reverse();
                }
                let seed = Seed::found(at, uv, super::super::loops::Site::Interior);
                let got = march(
                    pair,
                    extents,
                    &[seed],
                    &[],
                    &[],
                    &[],
                    tol,
                    1e-9,
                    None,
                    None,
                    false,
                    Rule::SAMPLED,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_or_else(|e| panic!("gap {gap:e} swap {swap}: {e:?}"));
                let mut long = 0.0;
                for b in &got.branches {
                    let mut ks = b.curve.knots().to_vec();
                    ks.dedup();
                    let p = |t: f64| {
                        let [x, y, z] = b.curve.point(t, Approach::Above).unwrap();
                        Point3::new(x, y, z)
                    };
                    for w in ks.windows(2) {
                        long += p(w[0]).distance(p(w[1]));
                        for s in [0.0, 0.3, 0.5, 0.8] {
                            let t = w[0] + s * (w[1] - w[0]);
                            let q = p(t);
                            assert!(
                                (scx_num::fmath::hypot(q.x, q.y) - 10.0).abs() < tol
                                    && q.z.abs() < tol,
                                "{q:?}"
                            );
                            for (c, sf) in b.pcurves.iter().zip(pair) {
                                assert!(sf.point(c.point(t)).distance(q) < 4.0 * tol, "{t} {q:?}");
                            }
                        }
                    }
                }
                for b in &got.branches {
                    // each end, the last knot's among them: both images within their stated bounds
                    // of the curve, and the curve at its node within the coincidence
                    let d = b.curve.domain();
                    for (t, side, last) in [
                        (d.min(), Approach::Above, false),
                        (d.max(), Approach::Below, true),
                    ] {
                        let [x, y, z] = b.curve.point(t, side).unwrap();
                        let q = Point3::new(x, y, z);
                        let round = scx_num::fmath::hypot(x, y) - 10.0;
                        assert!(round.abs() < tol && z.abs() < tol, "gap {gap:e}: {q:?}");
                        for ((c, sf), on) in
                            b.pcurves.iter().zip(pair).zip(&b.certificate.on_surface)
                        {
                            let off = sf.point(c.point(t)).distance(q);
                            let within = match on {
                                OnSurface::Exact => 0.0,
                                OnSurface::Within(l) => l.mm(),
                            };
                            let what = format!("gap {gap:e} swap {swap} at {t}: {off:e}");
                            assert!(off <= within + 1e-12, "{what} past {within:e}");
                        }
                        if let Ends::Open { start, end } = b.ends {
                            let End::Node(n) = (if last { end } else { start }) else {
                                panic!("gap {gap:e} swap {swap}: {:?}", b.ends);
                            };
                            let node = got.nodes[n];
                            assert_eq!(node.kind, NodeKind::Seam);
                            assert!(node.point.distance(q) < tol, "gap {gap:e} swap {swap}");
                        }
                    }
                }
                // less the sag of the chords
                assert!(
                    long < once + 1e-4 && long > 0.98 * once,
                    "gap {gap:e}: {long}"
                );
            }
        }
    }
}

#[cfg(test)]
mod rim_end_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::super::loops::Site;
    use super::*;
    use scx_num::fmath;
    use scx_num::units::Resolution;
    use scx_nurbs_surface::Net;

    const TOL: f64 = 1e-5;

    /// The bilinear net on `[0, 1] x v` through `at`.
    fn quad(v: [f64; 2], at: impl Fn(f64, f64) -> [f64; 3]) -> Surface {
        let kv = |a: f64, b: f64| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let points = vec![at(0.0, v[0]), at(0.0, v[1]), at(1.0, v[0]), at(1.0, v[1])];
        let net = Net::new(2, 2, points).unwrap();
        let s = NurbsSurface::new(kv(0.0, 1.0), kv(v[0], v[1]), net, None).unwrap();
        Surface::Nurbs(Arc::new(s))
    }

    /// The ends in `x` of the one arc of the floor `z = 0` over `x` in `[0, 1]`, `y` in
    /// `[y0, 1]`, and the wall `y = line(x)`, from `seeds` in their order, each an `x` and how far
    /// off the wall it was solved.
    fn ends(y0: f64, line: impl Fn(f64) -> f64, seeds: &[(f64, f64)], rule: Rule) -> [f64; 2] {
        let wall = quad([-1.0, 1.0], |u, v| [u, line(u), v]);
        let got = arcs(y0, &wall, line, seeds, rule).unwrap();
        assert_eq!(got.len(), 1, "{seeds:?}: {got:?}");
        got[0]
    }

    /// [`ends`] of every arc, for any `wall` `(x, line(x), z)`.
    fn arcs(
        y0: f64,
        wall: &Surface,
        line: impl Fn(f64) -> f64,
        seeds: &[(f64, f64)],
        rule: Rule,
    ) -> Result<Vec<[f64; 2]>, SsiError> {
        let floor = quad([y0, 1.0], |u, v| [u, v, 0.0]);
        let ea = Extent2d::from_bounds(0.0, y0, 1.0, 1.0).unwrap();
        let eb = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        let seeds: Vec<Seed> = seeds
            .iter()
            .map(|&(x, off)| {
                let y = line(x) + off;
                let uv = [Point2::new(x, y), Point2::new(x, 0.0)];
                Seed::found(Point3::new(x, y, 0.0), uv, Site::Interior)
            })
            .collect();
        arcs_of([&floor, wall], [&ea, &eb], &seeds, rule)
    }

    /// The ends in `x` of every arc of two surfaces over `extents`, from `seeds`.
    fn arcs_of(
        surfaces: [&Surface; 2],
        extents: [&Extent2d; 2],
        seeds: &[Seed],
        rule: Rule,
    ) -> Result<Vec<[f64; 2]>, SsiError> {
        let got = march(
            surfaces,
            extents,
            seeds,
            &[],
            &[],
            &[],
            TOL,
            Resolution::DEFAULT.approx().mm(),
            None,
            None,
            false,
            rule,
            &mut Budget::unlimited(),
            &Stop::new(),
        )?;
        let ends = |b: &Branch| {
            let k = b.curve.knots();
            let at = |t: f64| b.curve.point(t, Approach::Above).unwrap()[0];
            let mut x = [at(k[0]), at(k[k.len() - 1])];
            x.sort_by(f64::total_cmp);
            x
        };
        let mut all: Vec<_> = got.branches.iter().map(ends).collect();
        all.sort_by(|a, b| a[0].total_cmp(&b[0]));
        Ok(all)
    }

    /// Row PF6573: a floor and a wall crossing along `x` in `[0, 1]`, one end seeded first two
    /// coincidences inside the edge and then 1e-9 inside it, and the other end on its edge, 1e-9
    /// inside it, or two coincidences inside it. Whichever seed the arc is started from, it runs
    /// from edge to edge. An arc started from the seed two coincidences inside lost those two,
    /// and used up the seed at the edge on its first span.
    #[test]
    fn an_arc_runs_to_the_edges_past_seeds_inside_them() {
        for low in [true, false] {
            let at = |depth: f64| if low { depth } else { 1.0 - depth };
            for off in [0.0, 1e-7] {
                for far in [1.0, 1.0 - 1e-9, 1.0 - 2.0 * TOL] {
                    for rule in [Rule::CERTIFIED, Rule::SAMPLED] {
                        let seeds = [(at(2.0 * TOL), 0.0), (at(1e-9), off), (at(far), 0.0)];
                        let x = ends(-1.0, |_| 0.0, &seeds, rule);
                        assert!(
                            x[0].abs() < 2e-9 && (x[1] - 1.0).abs() < 2e-9,
                            "{seeds:?}: {x:?}"
                        );
                    }
                }
            }
        }
    }

    /// The same with no seed at either edge, two coincidences short of both: the arc is walked
    /// both ways from the first seed, and each walk ends on its edge.
    #[test]
    fn an_arc_with_no_seed_at_its_ends_is_walked_both_ways_to_the_edges() {
        for x in [[2.0 * TOL, 1.0 - 2.0 * TOL], [1.0 - 2.0 * TOL, 2.0 * TOL]] {
            for rule in [Rule::CERTIFIED, Rule::SAMPLED] {
                let got = ends(-1.0, |_| 0.0, &x.map(|x| (x, 0.0)), rule);
                assert!(
                    got[0].abs() < 1e-12 && (got[1] - 1.0).abs() < 1e-12,
                    "{x:?}: {got:?}"
                );
            }
        }
    }

    /// The wall leans a twentieth to the floor's edge `y = 0`, which it crosses at `x = 1/2`: a
    /// seed two coincidences inside the edge is forty from the crossing along the curve, past any
    /// reach the two could be told one end by.
    #[test]
    fn an_arc_across_a_slanted_edge_starts_at_the_edge() {
        for up in [1.0, -1.0] {
            let line = |x: f64| 0.05 * up * (x - 0.5);
            let at = |y: f64| (0.5 + up * 20.0 * y, 0.0);
            let far = (0.5 + 0.5 * up, 0.0);
            for (near, rule) in [
                (vec![at(2.0 * TOL), at(1e-9)], Rule::CERTIFIED),
                (vec![at(2.0 * TOL), at(1e-9)], Rule::SAMPLED),
                // No seed at the edge: a march from the pin's start points alone ends there.
                (vec![at(2.0 * TOL)], Rule::SAMPLED.at_starts()),
            ] {
                let seeds: Vec<_> = near.into_iter().chain([far]).collect();
                let x = ends(0.0, line, &seeds, rule);
                let want = [0.5_f64.min(far.0), 0.5_f64.max(far.0)];
                assert!(
                    (x[0] - want[0]).abs() < 1e-7 && (x[1] - want[1]).abs() < 1e-7,
                    "{up} {seeds:?}: {x:?}"
                );
            }
        }
    }

    /// `A(u, v) = (F(u) + sqrt 3 v, v, 0)` and `B(w, s) = (3.25 T - F(w) - sqrt 3 s, 0, s)`
    /// over `u`, `w` in `[0, 12]`, for the coincidence `T`: two planes crossing along `x` from
    /// 0 to `3.25 T`, with an end on the low edge of each. `F` rises from 0, unevenly as
    /// `T (1 + u/2 - max(1 - 2u, 0)^3)`, a cubic with a simple knot at 1/2 (13 times as fast at
    /// the edge as past the knot), or evenly to the same `7 T`.
    fn two_planes(even: bool) -> [Surface; 2] {
        let (ku, x) = if even {
            (
                KnotVector::new(1, vec![0.0, 0.0, 12.0, 12.0]).unwrap(),
                vec![0.0, 7.0],
            )
        } else {
            let ku = vec![0.0, 0.0, 0.0, 0.0, 0.5, 12.0, 12.0, 12.0, 12.0];
            // the blossoms of `1 + u/2` at the knot triples, less `(1 - 2u)^3`'s, which is 1 at
            // the first and 0 at every triple that holds the knot
            let x = vec![
                0.0,
                1.0 + 0.25 / 3.0,
                1.0 + 6.25 / 3.0,
                1.0 + 12.25 / 3.0,
                7.0,
            ];
            (KnotVector::new(3, ku).unwrap(), x)
        };
        let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let slant = 3.0_f64.sqrt();
        let net = |at: &dyn Fn(f64, f64) -> [f64; 3]| {
            let points = x.iter().flat_map(|&f| [-1.0, 1.0].map(|v| at(TOL * f, v)));
            let net = Net::new(x.len(), 2, points.collect()).unwrap();
            let s = NurbsSurface::new(ku.clone(), kv.clone(), net, None).unwrap();
            Surface::Nurbs(Arc::new(s))
        };
        [
            net(&|f, v| [f + slant * v, v, 0.0]),
            net(&|f, s| [3.25 * TOL - f - slant * s, 0.0, s]),
        ]
    }

    /// Row PF6573, t2's control: a seed 1.5 and one 1.75 coincidences from the ends of a segment
    /// 3.25 long ([`two_planes`]), each on the edges it runs to. The depth over the speed there
    /// reads half and three quarters of a coincidence, as the curve is 13 times slower in `u` at
    /// the edge than at the seed: the segment was taken for a grazed corner and lost. The even
    /// planes are the same two. Sampled, the segment is whole from either seed; proved, it is whole
    /// on the even planes and refused with its place on the uneven ones, never lost.
    #[test]
    fn a_segment_longer_than_the_coincidence_is_not_a_grazed_corner() {
        // where `x = 1.5 T` and `1.75 T` fall in `u` and in `w`, unevenly and evenly
        let uneven = [[1.0, 1.5], [1.5, 1.0]];
        let per = 12.0 / 7.0;
        let evenly = [[1.5 * per, 1.75 * per], [1.75 * per, 1.5 * per]];
        for (even, at) in [(false, uneven), (true, evenly)] {
            let [a, b] = two_planes(even);
            let e = Extent2d::from_bounds(0.0, -1.0, 12.0, 1.0).unwrap();
            for flip in [false, true] {
                let (p, q) = if flip { (&b, &a) } else { (&a, &b) };
                for picks in [&[0][..], &[1], &[0, 1], &[1, 0]] {
                    let seeds: Vec<Seed> = picks
                        .iter()
                        .map(|&i: &usize| {
                            let mut uv = at[i].map(|u| Point2::new(u, 0.0));
                            if flip {
                                uv.reverse();
                            }
                            let x = TOL * [1.5, 1.75][i];
                            Seed::found(Point3::new(x, 0.0, 0.0), uv, Site::Interior)
                        })
                        .collect();
                    for rule in [Rule::CERTIFIED, Rule::SAMPLED] {
                        let got = arcs_of([p, q], [&e, &e], &seeds, rule);
                        let case = format!("even {even}, flip {flip}, {picks:?}, {rule:?}");
                        // The span test does not close on the uneven planes: Prove refuses the
                        // segment at a place on it.
                        if !even && !rule.samples() {
                            assert!(
                                matches!(
                                    got,
                                    Err(SsiError::Uncertified { at })
                                        if at.x > 0.0 && at.x < 3.25 * TOL
                                ),
                                "{case}: {got:?}"
                            );
                            continue;
                        }
                        let got = got.unwrap();
                        assert!(
                            got.len() == 1
                                && got[0][0].abs() < 1e-3 * TOL
                                && (got[0][1] - 3.25 * TOL).abs() < 1e-3 * TOL,
                            "{case}: {got:?}"
                        );
                    }
                }
            }
        }
    }

    /// Row PF6573, t2's second control: the planes `z = 0` and `y = 0` over `x` from 0 and up to
    /// `L`, a crossing between one and four coincidences long, seeded inside it, alone and with its
    /// ends in any order. A seed can be within the coincidence of both ends where they are not
    /// within it of each other: read as a grazed corner, the crossing was lost to a touch.
    #[test]
    fn a_seed_near_both_ends_of_a_longer_segment_is_not_a_grazed_corner() {
        let floor = quad([-1.0, 1.0], |u, v| [u, v, 0.0]);
        let e = Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap();
        for long in [1.1, 1.5, 1.9, 2.1, 3.25] {
            let long = long * TOL;
            let wall = quad([-1.0, 1.0], |w, s| [long - w, 0.0, s]);
            for flip in [false, true] {
                let (p, q) = if flip {
                    (&wall, &floor)
                } else {
                    (&floor, &wall)
                };
                for picks in [
                    &[0.5][..],
                    &[0.4],
                    &[0.6],
                    &[0.5, 0.0, 1.0],
                    &[0.5, 1.0],
                    &[0.0, 0.5],
                    &[1.0, 0.5, 0.0],
                ] {
                    // Alone and within the coincidence of exactly one end, a seed is a start, and
                    // where the other end is so near that its exit reads as that start the walk is
                    // refused at the seed. The survey seeds the farther end then, so no such seed
                    // is alone. Every arc answered is whole.
                    let near = |x: f64| x * long <= TOL;
                    let start = matches!(picks, [f] if near(*f) != near(1.0 - *f));
                    let seeds: Vec<Seed> = picks
                        .iter()
                        .map(|&f: &f64| {
                            let x = f * long;
                            let mut uv = [Point2::new(x, 0.0), Point2::new(long - x, 0.0)];
                            if flip {
                                uv.reverse();
                            }
                            Seed::found(Point3::new(x, 0.0, 0.0), uv, Site::Interior)
                        })
                        .collect();
                    for rule in [Rule::CERTIFIED, Rule::SAMPLED] {
                        let got = arcs_of([p, q], [&e, &e], &seeds, rule);
                        let case = format!("{long} flip {flip} {picks:?} {rule:?}: {got:?}");
                        match got {
                            Ok(got) => assert!(
                                got.len() == 1
                                    && got[0][0].abs() < 1e-3 * TOL
                                    && (got[0][1] - long).abs() < 1e-3 * TOL,
                                "{case}"
                            ),
                            Err(SsiError::Stalled { at, .. }) => {
                                let seed = Point3::new(picks[0] * long, 0.0, 0.0);
                                assert!(start && (at - seed).length() < 1e-3 * TOL, "{case}");
                            }
                            Err(e) => panic!("{case}: {e}"),
                        }
                    }
                }
            }
        }
    }

    /// The wall `y = (x - 1/2)^4` touches the floor's edge `y = 0` to the fourth order: the seed at
    /// the touch reads as on an edge its curve runs along.
    #[test]
    fn an_arc_past_a_flat_touch_of_an_edge_is_whole_or_refused_there() {
        let flat = |x: f64| fmath::powi(x - 0.5, 4);
        let mut points = Vec::new();
        for i in 0..5 {
            // the blossom of `(x - 1/2)^4` at 0 `4 - i` times and 1 `i` times
            let y = fmath::powi(-0.5, 4 - i) * fmath::powi(0.5, i);
            points.extend([-1.0, 1.0].map(|z| [0.25 * f64::from(i), y, z]));
        }
        let kv = |d: usize, a: f64| {
            KnotVector::new(d, [vec![a; d + 1], vec![1.0; d + 1]].concat()).unwrap()
        };
        let net = Net::new(5, 2, points).unwrap();
        let wall = NurbsSurface::new(kv(4, 0.0), kv(1, -1.0), net, None).unwrap();
        let wall = Surface::Nurbs(Arc::new(wall));
        // From the ends the arc passes the touch, whatever the seeds' order. With no other seed the
        // march cannot tell which way it goes on, and says where.
        for rule in [Rule::CERTIFIED, Rule::SAMPLED] {
            for seeds in [
                &[0.5, 0.0, 1.0][..],
                &[0.0, 1.0, 0.5],
                &[1.0, 0.5, 0.0],
                &[0.5 + 2.0 * TOL, 0.5, 0.0, 1.0],
            ] {
                let seeds: Vec<_> = seeds.iter().map(|&x| (x, 0.0)).collect();
                let got = arcs(0.0, &wall, flat, &seeds, rule).unwrap();
                assert_eq!(got, [[0.0, 1.0]], "{seeds:?}");
            }
            let got = arcs(0.0, &wall, flat, &[(0.5, 0.0)], rule);
            let there = Point3::new(0.5, 0.0, 0.0);
            assert!(
                matches!(got, Err(SsiError::Stalled { at, .. }) if at == there),
                "{got:?}"
            );
        }
    }
}

#[cfg(test)]
mod tries_bound_tests {
    use super::*;

    /// The pin's #32816 `trace_steps_are_bounded_by_the_start_point_loop_budget`: the bound
    /// grows with the seeds, once more for each further 50 (no seeds: once).
    #[test]
    fn the_march_bound_grows_once_for_each_started_fifty_seeds() {
        for (seeds, times) in [(0, 1), (1, 1), (50, 1), (51, 2), (100, 2), (480, 10)] {
            assert_eq!(march_tries_bound(seeds), MAX_MARCH_TRIES * times, "{seeds}");
        }
    }
}

#[cfg(test)]
mod node_tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
    use super::*;
    use scx_nurbs_surface::Net;

    const AT: [Point2; 2] = [Point2::new(0.0, 0.0); 2];
    const ABOVE: [[Approach; 2]; 2] = [[Approach::Above; 2]; 2];

    /// The graph `z = a x^2 + b x y + c y^2` over `[-1, 1]^2`, exactly.
    fn graph(a: f64, b: f64, c: f64) -> Surface {
        raised(a, b, c, 0.0)
    }

    /// [`graph`], `up` higher.
    fn raised(a: f64, b: f64, c: f64, up: f64) -> Surface {
        let kv = || KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap();
        // the blossoms of x and x^2 at the ends' and the middle's knots
        let (one, two) = ([-1.0, 0.0, 1.0], [1.0, -1.0, 1.0]);
        let mut points = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                let z = up + a * two[i] + b * one[i] * one[j] + c * two[j];
                points.push([one[i], one[j], z]);
            }
        }
        let net = Net::new(3, 3, points).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()))
    }

    /// The unit vector `deg` degrees off the x axis in the floor.
    fn heading(deg: f64) -> Vec3 {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        Vec3::new(c, s, 0.0)
    }

    /// Both orders of the pair have a branch along `want` degrees, either way (or none at all).
    fn gives(a: &Surface, b: &Surface, want: Option<f64>) {
        for s in [[a, b], [b, a]] {
            match (node_branches(s, AT, ABOVE), want) {
                (None, None) => {}
                (Some(dirs), Some(w)) => {
                    let off = dirs.map(|d| d.cross(heading(w)).length());
                    assert!(off[0].min(off[1]) < 1e-8, "{dirs:?}, not {w}");
                }
                (got, _) => panic!("{got:?}, not {want:?}"),
            }
        }
    }

    /// A floor and `z = x y` cross along the two axes, on neither of which the relative form
    /// has a square term (row PF6450): both axes are found.
    #[test]
    fn a_node_whose_branches_are_the_axes_has_both() {
        let (floor, saddle) = (graph(0.0, 0.0, 0.0), graph(0.0, 1.0, 0.0));
        for want in [0.0, 90.0] {
            gives(&floor, &saddle, Some(want));
            // the same at any size of the forms
            for size in [1e-100, 1e100] {
                gives(&floor, &graph(0.0, size, 0.0), Some(want));
            }
        }
    }

    /// [`stations`], none of them undecided.
    fn first_points(
        s: [&Surface; 2],
        e: [&Extent2d; 2],
        at: [Point2; 2],
    ) -> Vec<(Vec3, Option<State>)> {
        let all = stations(s, e, at).into_iter();
        all.map(|(d, q)| (d, q.unwrap())).collect()
    }

    /// The first points of the arcs that leave the node at `at`, by direction, over the extents.
    fn stations(
        [a, b]: [&Surface; 2],
        [ea, eb]: [&Extent2d; 2],
        at: [Point2; 2],
    ) -> Vec<(Vec3, Result<Option<State>, SsiError>)> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut m =
            March::new([a, b], [ea, eb], &[], 1e-5, 1e-5, None, &mut budget, &stop).unwrap();
        let st = m.state(at).unwrap();
        let (dirs, _) = null_directions(&st).unwrap();
        m.nodes.push(NodeRec {
            point: st.p,
            uv: at,
            slots: dirs.map(|d| (d, false)),
            err: 1e-5,
            read: false,
        });
        dirs.map(|d| {
            let mut from = at;
            let q = m.first_station(0, d, &mut from);
            if let Ok(Some((q, ..))) = &q {
                assert!(m.inside(&q.uv), "{d:?}: {q:?}");
                assert!(from == at || m.inside(&from), "{d:?}: {from:?}");
                assert!(q.gap <= 1e-5 && (q.p - st.p).dot(d) > 0.0, "{d:?}: {q:?}");
            }
            (d, q.map(|q| q.map(|(q, ..)| q)))
        })
        .to_vec()
    }

    /// A ring torus and a ball that touch on the torus's inner equator, the ball 1e-5 less curved
    /// than the tube: they cross at 0.02 rad, and no arm is shown a graph at any length. Its first
    /// points are read, under Prove too, and the node owes them (`Owed::NodeArmRead`). With an
    /// edge of the ball's extent through the node, none of the arms past it is taken for one within.
    #[test]
    fn an_arm_no_graph_is_shown_of_is_read_and_the_node_owes_it() {
        use scx_num::frame::{Frame, Sense};
        let (big, r, d) = (0.6, 0.03, 1e-5);
        let mm = Length::from_mm;
        let (out, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let at = |x: f64, u0: Vec3| Frame::new(Point3::new(x, 0.0, 0.0), z, u0).unwrap();
        let ring = scx_surface::Torus::new(at(0.0, -out), mm(big), mm(r), Sense::Forward);
        let ball = scx_surface::Sphere::new(at(big + d, out), mm(r + d), Sense::Forward);
        let (ring, ball) = (ring.unwrap(), ball.unwrap());
        let pi = core::f64::consts::PI;
        // By angle, away from the seams: the ball's from its latitude `low` up.
        let ends = |x: f64, y: [f64; 2]| [Point2::new(x - 0.1, y[0]), Point2::new(x + 0.1, y[1])];
        let [e0, e1] = ends(pi, [pi - 0.1, pi + 0.1]).map(|p| ring.from_step(p));
        let ea = Extent2d::spanning(e0, e1).unwrap();
        let [eb, half] = [-0.1, 0.0].map(|low| {
            let [e0, e1] = ends(pi, [low, 0.1]).map(|p| ball.from_step(p));
            Extent2d::spanning(e0, e1).unwrap()
        });
        let at = [
            ring.from_step(Point2::new(pi, pi)),
            ball.from_step(Point2::new(pi, 0.0)),
        ];
        let (ring, ball) = (Surface::Torus(ring), Surface::Sphere(ball));
        for (eb, arms) in [(eb, 4), (half, 2)] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let (s, e) = ([&ring, &ball], [&ea, &eb]);
            let mut m = March::new(s, e, &[], 1e-5, 1e-5, None, &mut budget, &stop).unwrap();
            assert!(!m.rule.samples());
            let st = m.state(at).unwrap();
            let (dirs, _) = null_directions(&st).unwrap();
            m.nodes.push(NodeRec {
                point: st.p,
                uv: at,
                slots: dirs.map(|d| (d, false)),
                err: 1e-5,
                read: false,
            });
            let mut within = 0;
            for d in dirs {
                let mut from = at;
                if let Ok(Some((q, ..))) = m.first_station(0, d, &mut from) {
                    assert!(m.inside(&q.uv) && (q.p - st.p).dot(d) > 0.0, "{d:?}: {q:?}");
                    within += 1;
                }
            }
            assert_eq!((within, m.nodes[0].read), (arms, true));
            assert!(m.sampled_owed.contains(&Owed::NodeArmRead));
        }
    }

    /// The square `[-1, 1]^2` from `y = from` up.
    fn above(from: f64) -> Extent2d {
        Extent2d::from_bounds(-1.0, from, 1.0, 1.0).unwrap()
    }

    /// Two graphs cross at the origin along `y = -x / 16` and `y = x`, the first cut off below
    /// `y = 0`. The shallow arm to `x > 0` runs out at once, though its points are on both
    /// surfaces carried on and within the coincidence of the edge for 6e-4: no arm. Its mate to
    /// `x < 0` runs in. So with the surfaces the other way round (row PF6453; it was taken 0.013
    /// outside).
    #[test]
    fn an_arm_that_leaves_shallowly_at_its_node_is_no_arm() {
        let (floor, saddle) = (graph(0.0, 0.0, 0.0), graph(-0.0625, -0.9375, 1.0));
        let (cut, whole) = (above(0.0), above(-1.0));
        for arms in [
            first_points([&floor, &saddle], [&cut, &whole], AT),
            first_points([&saddle, &floor], [&whole, &cut], AT),
        ] {
            for (d, q) in arms {
                assert_eq!(q.is_some(), d.y > 0.0, "{d:?}");
            }
        }
    }

    /// Two bowls that differ by `x y / 250`, 10 up, one cut off at `y = 0`: their rounding hides how
    /// they cross to some 1e-5 from the node, and the arm to `y < 0` is a coincidence past the edge by
    /// then. It is shown out from there on: no arm, not undecided.
    #[test]
    fn an_arm_straight_out_of_two_that_bend_alike_is_no_arm() {
        let (bowl, near) = (
            raised(0.25, 0.0, 0.25, 10.0),
            raised(0.25, 0.004, 0.25, 10.0),
        );
        let (cut, whole) = (above(0.0), above(-1.0));
        for arms in [
            stations([&bowl, &near], [&cut, &whole], AT),
            stations([&near, &bowl], [&whole, &cut], AT),
        ] {
            for (d, q) in arms {
                if d.y.abs() > 0.5 {
                    assert_eq!(q.unwrap().is_some(), d.y > 0.0, "{d:?}");
                }
            }
        }
    }

    /// Two bowls that differ by `x y / 60`, their crossing hidden by the rounding to 7.9e-6 from the
    /// node, and an edge 1.15e-5 down the arm. Its graph is shown over 1.6 to 2.1 resolutions alone,
    /// which the first step's halvings may pass by. Shallow bowls: it is walked to that edge. Ten
    /// times as strong ones: a section so near the node is not solved, which is undecided and no
    /// missing arm.
    #[test]
    fn an_arm_that_ends_just_past_the_resolution_is_there() {
        let r = 1e-5;
        let (cut, whole) = (above(-1.15 * r), above(-1.0));
        for (bend, shown) in [(0.0025, true), (0.025, false)] {
            let (bowl, near) = (
                raised(bend, 0.0, bend, 10.0),
                raised(bend, 0.016, bend, 10.0),
            );
            for (s, e) in [
                ([&bowl, &near], [&cut, &whole]),
                ([&near, &bowl], [&whole, &cut]),
            ] {
                for far in [1.48, 1.6, 1.95] {
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let mut m = March::new(s, e, &[], r, r, None, &mut budget, &stop).unwrap();
                    m.hmax = 1024.0 * far * r;
                    m.nodes.push(NodeRec {
                        point: Point3::new(0.0, 0.0, 10.0),
                        uv: AT,
                        slots: [(-Vec3::Y, false); 4],
                        err: r,
                        read: false,
                    });
                    let mut from = AT;
                    match m.first_station(0, -Vec3::Y, &mut from) {
                        Ok(Some((q, _, h))) => {
                            assert!(m.inside(&q.uv) && h >= r && h <= 1.15 * r, "{far}: {q:?}");
                        }
                        Err(SsiError::Stalled { .. }) if !shown => {}
                        other => panic!("{bend}, {far}: {other:?}"),
                    }
                }
            }
        }
    }

    /// The floor and `z = x y`, the floor cut off at `y = 0`: the arms along the edge are walked on
    /// it, the one across it in, its mate not. Cut off a tenth of the coincidence past the node,
    /// the arms along it are neither within the window nor shown to leave it: undecided, and
    /// refused at the node.
    #[test]
    fn an_arm_along_an_edge_is_walked_on_it_or_refused() {
        let (floor, saddle) = (graph(0.0, 0.0, 0.0), graph(0.0, 1.0, 0.0));
        let s = [&floor, &saddle];
        for (d, q) in first_points(s, [&above(0.0), &above(-1.0)], AT) {
            assert_eq!(q.is_some(), d.y > -0.5, "{d:?}");
        }
        for (d, q) in stations(s, [&above(1e-6), &above(-1.0)], AT) {
            match q {
                Ok(q) => assert!(
                    d.y.abs() > 0.5 && q.is_some() == (d.y > 0.0),
                    "{d:?}: {q:?}"
                ),
                Err(SsiError::Stalled { at, .. }) => {
                    assert!(
                        d.y.abs() < 0.5 && at.to_vec().length() < 1e-12,
                        "{d:?}: {at:?}"
                    );
                }
                Err(e) => panic!("{d:?}: {e:?}"),
            }
        }
    }

    /// The floor written `(v, u + a v + b v^2, 0)`, `u` in `[-1, 1]` and `v` in `[-w, w]`: along
    /// the x axis its `u` is `-a x - b x^2`.
    fn sheared(a: f64, b: f64, w: f64) -> Surface {
        let kv = |p: usize, a: f64, b: f64| {
            KnotVector::new(p, [vec![a; p + 1], vec![b; p + 1]].concat()).unwrap()
        };
        let mut points = Vec::new();
        for u in [-1.0, 1.0] {
            // the blossoms of v and v^2 at the ends' and the middle's knots
            for (one, two) in [(-w, w * w), (0.0, -w * w), (w, w * w)] {
                points.push([one, u + a * one + b * two, 0.0]);
            }
        }
        let net = Net::new(2, 3, points).unwrap();
        let floor = NurbsSurface::new(kv(1, -1.0, 1.0), kv(2, -w, w), net, None).unwrap();
        Surface::Nurbs(Arc::new(floor))
    }

    /// The floor `u + v / 2 - 0.4 v^2 / r`, `r` the resolution, `u` from `-r / 4` on, against
    /// `z = x y`. Along the arm to `x > 0` its `u` heads out, to leave at `r / 2` by its
    /// direction, and turns back 0.16 r down: the arm is there, a straight line in space. So are
    /// the two that head in; the one to `y < 0` runs out, its `u` with it.
    #[test]
    fn an_arm_whose_parameter_turns_back_before_the_edge_is_there() {
        let (r, w) = (1e-5, 1e-3);
        let floor = sheared(0.5, -0.4 / r, w);
        let cut = Extent2d::from_bounds(-0.25 * r, -w, 1.0, w).unwrap();
        let saddle = graph(0.0, 1.0, 0.0);
        for arms in [
            first_points([&floor, &saddle], [&cut, &above(-1.0)], AT),
            first_points([&saddle, &floor], [&above(-1.0), &cut], AT),
        ] {
            for (d, q) in arms {
                assert_eq!(q.is_some(), d.y > -0.9, "{d:?}");
            }
        }
    }

    /// The floor `u + 1.5 v - v^2 / (8 l)`, `u` from `-l / 4` on, against `z = x y`. Along the x
    /// axis its `u` leaves the window at `(6 - sqrt 34) l`, is `4.25 l` past it at `6 l`, where the
    /// window's nearest point is over `4 l` from the axis, and is back at `(6 + sqrt 34) l`. The
    /// arm from the node ends where it leaves: no first step goes over the gap, and the seed
    /// where the curve comes back is left to start its own arc, which runs on to the window's
    /// end. So with a seed at that end or none, for `l` the resolution (what is left of the arm
    /// is the node) and well above it (it is walked to its own end), and both orders.
    #[test]
    fn an_arm_that_leaves_and_comes_back_is_not_walked_over_the_gap() {
        let r = 1e-5;
        let (out, back) = (6.0 - 34.0_f64.sqrt(), 6.0 + 34.0_f64.sqrt());
        for l in [r, 30.0 * r, 1e3 * r] {
            let w = if l > r { 20.0 * l } else { 1e-3 };
            let u = |x: f64| x * x / (8.0 * l) - 1.5 * x;
            let floor = sheared(1.5, -0.125 / l, w);
            let cut = Extent2d::from_bounds(-0.25 * l, -w, 1.0, w).unwrap();
            let (saddle, whole) = (graph(0.0, 1.0, 0.0), above(-1.0));
            for (swap, exit) in [(false, false), (false, true), (true, false), (true, true)] {
                let mut x = vec![out * l, back * l];
                if exit {
                    x.push(w);
                }
                let seeds = x.iter().map(|&x| {
                    let on = [Point2::new(u(x), x), Point2::new(x, 0.0)];
                    let ([p, q], rim) = (on, if swap { Rim::B } else { Rim::A });
                    SeedRec {
                        point: Point3::new(x, 0.0, 0.0),
                        uv: if swap { [q, p] } else { on },
                        rim: Some(rim),
                        end: true,
                        used: false,
                        aside: false,
                    }
                });
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let (s, e) = if swap {
                    ([&saddle, &floor], [&whole, &cut])
                } else {
                    ([&floor, &saddle], [&cut, &whole])
                };
                let mut m = March::new(s, e, &[], r, r, None, &mut budget, &stop).unwrap();
                m.seeds = seeds.collect();
                m.by_x = (0..m.seeds.len()).collect();
                m.nodes.push(NodeRec {
                    point: Point3::new(0.0, 0.0, 0.0),
                    uv: AT,
                    slots: [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y].map(|d| (d, false)),
                    err: r,
                    read: false,
                });
                let case = format!("{l} {swap} {exit}");
                let ends = |runs: &[Run]| {
                    let v = &runs.last().unwrap().verts;
                    [v[0].p.x, v.last().unwrap().p.x]
                };
                let arm = m.leave_node(0, Vec3::X, &[]).unwrap();
                assert!(!m.seeds[1].used, "{case}");
                if l > r {
                    let [from, to] = ends(&arm);
                    assert!(from == 0.0 && (to - out * l).abs() < r, "{case}: {to}");
                } else {
                    assert!(arm.is_empty(), "{case}");
                }
                if !exit {
                    continue;
                }
                assert!(!m.seeds[2].used, "{case}");
                let (point, uv) = (m.seeds[1].point, m.seeds[1].uv);
                let st = m.state(uv).unwrap();
                let Way::In(sign) = m.inward(&st, point).unwrap() else {
                    panic!("{case}: the curve does not come in at {point:?}");
                };
                let rim = Cut::Rim(m.seeds[1].rim.unwrap());
                let rest = m.walk(st, sign, rim, Some(1), None, &arm).unwrap();
                let [from, to] = ends(&rest);
                assert!((from - back * l).abs() < r && (to - w).abs() < r, "{case}");
                assert!(m.seeds[2].used, "{case}");
            }
        }
    }

    /// The same floor, `l` the resolution: along the x axis its `u` is `-4.5 l` at its least, at
    /// `6 l`. With the window that deep the arc is shown within it to `8 l`; so it is half a
    /// coincidence short of that, as each point of the arc then has one of the window within the
    /// coincidence. One and a half short, it is shown to `4 l` at most, where it is a coincidence
    /// past the edge, and to leave there.
    #[test]
    fn an_arc_past_an_edge_within_the_coincidence_is_held() {
        let (r, w) = (1e-5, 1e-3);
        let (floor, saddle) = (sheared(1.5, -0.125 / r, w), graph(0.0, 1.0, 0.0));
        let whole = above(-1.0);
        for (deep, stays) in [(4.5, true), (4.0, true), (3.0, false)] {
            let cut = Extent2d::from_bounds(-deep * r, -w, 1.0, w).unwrap();
            for (s, e) in [
                ([&floor, &saddle], [&cut, &whole]),
                ([&saddle, &floor], [&whole, &cut]),
            ] {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut m = March::new(s, e, &[], r, r, None, &mut budget, &stop).unwrap();
                m.nodes.push(NodeRec {
                    point: Point3::new(0.0, 0.0, 0.0),
                    uv: AT,
                    slots: [(Vec3::X, false); 4],
                    err: r,
                    read: false,
                });
                let st = m.state(AT).unwrap();
                let vel = [0, 1].map(|k| st.j[k].velocity(Vec3::X).unwrap());
                let mut held = m.held_about(st.p, r, Vec3::X, &AT, &vel, 8.0 * r).unwrap();
                m.hold(&mut held, 0, Vec3::X, &AT, &vel, 8.0 * r).unwrap();
                assert_eq!(held.left, !stays, "{deep}: {held:?}");
                if stays {
                    assert!(held.to >= 8.0 * r, "{deep}: {held:?}");
                } else {
                    assert!(held.to <= 4.1 * r, "{deep}: {held:?}");
                }
            }
        }
    }

    /// Two bowls of curvature 1/2 that differ by `x y / 100` cross along the axes. Beside the window's
    /// edge two resolutions off, the arc along the x axis is held from the node out though the
    /// normals part by a fiftieth of what each turns: enclosed apart, they decide nothing there.
    #[test]
    fn an_arc_of_two_surfaces_that_bend_alike_is_held() {
        let r = 1e-5;
        let (bowl, near) = (graph(0.25, 0.0, 0.25), graph(0.25, 0.01, 0.25));
        let (cut, whole) = (above(-2.0 * r), above(-1.0));
        for (s, e) in [
            ([&bowl, &near], [&cut, &whole]),
            ([&near, &bowl], [&whole, &cut]),
        ] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut m = March::new(s, e, &[], r, r, None, &mut budget, &stop).unwrap();
            m.nodes.push(NodeRec {
                point: Point3::new(0.0, 0.0, 0.0),
                uv: AT,
                slots: [(Vec3::X, false); 4],
                err: r,
                read: false,
            });
            let st = m.state(AT).unwrap();
            let vel = [0, 1].map(|k| st.j[k].velocity(Vec3::X).unwrap());
            let mut held = m.held_about(st.p, r, Vec3::X, &AT, &vel, 64.0 * r).unwrap();
            m.hold(&mut held, 0, Vec3::X, &AT, &vel, 64.0 * r).unwrap();
            assert!(held.to >= 64.0 * r && !held.ended(), "{held:?}");
        }
    }

    /// The floor, and `z = k x (y - g(x))` over `[-1, 1]^2`, `g` the dip `-deep (4 t (1 - t))^3`
    /// at `x = t long` between 0 and `long` and zero elsewhere: they cross at the origin along the
    /// `y` axis and `y = g(x)`, which dips and comes back, its joins twice differentiable.
    fn dipping(k: f64, long: f64, deep: f64) -> [Surface; 2] {
        const P: usize = 7;
        let knots = [vec![-1.0; 8], vec![0.0; 5], vec![long; 5], vec![1.0; 8]].concat();
        // `x (y - g)` in powers of `t = x / long`, on the three pieces.
        let z = |y: f64, piece: usize| {
            let mut c = [0.0; P + 1];
            c[1] = k * long * y;
            if piece == 1 {
                for (c, b) in c[4..].iter_mut().zip([1.0, -3.0, 3.0, -1.0]) {
                    *c = k * long * deep * 64.0 * b;
                }
            }
            c
        };
        // The blossom of a polynomial at seven knots: its powers' symmetric means.
        let blossom = |c: &[f64; P + 1], at: &[f64]| {
            let mut e = [0.0; P + 1];
            e[0] = 1.0;
            for t in at {
                for m in (1..=P).rev() {
                    e[m] += e[m - 1] * t / long;
                }
            }
            let of = [1.0, 7.0, 21.0, 35.0, 35.0, 21.0, 7.0, 1.0];
            (0..=P).map(|m| c[m] * e[m] / of[m]).sum::<f64>()
        };
        let count = knots.len() - P - 1;
        let mut points = Vec::new();
        for i in 0..count {
            let at = &knots[i + 1..=i + P];
            // A piece the control point serves.
            let span = (i..=i + P).find(|&j| knots[j] < knots[j + 1]).unwrap();
            let piece = usize::from(knots[span] >= 0.0) + usize::from(knots[span] >= long);
            let x = at.iter().sum::<f64>() / 7.0;
            for y in [-1.0, 1.0] {
                points.push([x, y, blossom(&z(y, piece), at)]);
            }
        }
        let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(count, 2, points).unwrap();
        let s = NurbsSurface::new(KnotVector::new(P, knots).unwrap(), kv, net, None).unwrap();
        [graph(0.0, 0.0, 0.0), Surface::Nurbs(Arc::new(s))]
    }

    /// The floor, and a net of degree 7 by 1 closed in `u`: `z = x (y - g) / 100`, `g` a polynomial of
    /// degree 6 in `t`, first over `x` from `c` to `c + long` (`first`, `t` along it), then a way
    /// round, then over `x` from `c - 1/2` to `c` (`last`, `t` along it), its seam at `x = c`.
    /// They cross at the origin along the `y` axis and `y = g`. Its last row is its first, raised by
    /// `off`.
    fn closed(
        c: f64,
        long: f64,
        first: [f64; 7],
        last: [f64; 7],
        off: f64,
    ) -> ([Surface; 2], [f64; 2]) {
        const P: usize = 7;
        const K: f64 = 0.01;
        const CHOOSE: [[f64; 8]; 8] = {
            let mut c = [[0.0; 8]; 8];
            let mut n = 0;
            while n < 8 {
                c[n][0] = 1.0;
                let mut k = 1;
                while k <= n {
                    c[n][k] = c[n - 1][k - 1] + c[n - 1][k];
                    k += 1;
                }
                n += 1;
            }
            c
        };
        // The control points of `(x, y, z)` over `x = from + t by`, for `y` at -1 and 1.
        let piece = |from: f64, by: f64, g: [f64; 7]| {
            (0..=P).map(move |i| {
                [-1.0, 1.0].map(|y| {
                    let mut z = [0.0; P + 1];
                    for (m, g) in g.iter().enumerate() {
                        let h = if m == 0 { y - g } else { -g };
                        z[m] += K * from * h;
                        z[m + 1] += K * by * h;
                    }
                    let z = (0..=i)
                        .map(|m| z[m] * CHOOSE[i][m] / CHOOSE[P][m])
                        .sum::<f64>();
                    [from + by * i as f64 / 7.0, y, z]
                })
            })
        };
        let mut rows: Vec<[[f64; 3]; 2]> = piece(c, long, first).collect();
        let last: Vec<_> = piece(c - 0.5, 0.5, last).collect();
        let (a, b) = (rows[P], last[0]);
        for i in 1..P {
            let t = i as f64 / 7.0;
            rows.push([0, 1].map(|j| {
                let of = |k: usize| a[j][k] + (b[j][k] - a[j][k]) * t;
                [of(0), of(1), of(2) + 5.0]
            }));
        }
        rows.extend(last);
        let row = rows[0].map(|[x, y, z]| [x, y, z + off]);
        *rows.last_mut().unwrap() = row;
        let u = [0.0, long, long + 1.0, long + 1.5];
        let knots = [vec![u[0]; 8], vec![u[1]; 7], vec![u[2]; 7], vec![u[3]; 8]].concat();
        let net = Net::new(rows.len(), 2, rows.concat()).unwrap();
        let kv = KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap();
        let s = NurbsSurface::new(KnotVector::new(P, knots).unwrap(), kv, net, None).unwrap();
        (
            [graph(0.0, 0.0, 0.0), Surface::Nurbs(Arc::new(s))],
            [u[0], u[3]],
        )
    }

    /// The arm along `x` from the origin on the floor, its window down to `y = -floor`, and on
    /// [`closed`]'s net: as held to `far`, by the net's place among the two.
    fn held_across(
        ([flat, round], [lo, hi]): &([Surface; 2], [f64; 2]),
        c: f64,
        floor: f64,
        far: f64,
        swap: bool,
    ) -> Held {
        let r = 1e-5;
        let (cut, whole) = (
            above(-floor),
            Extent2d::from_bounds(*lo, -1.0, *hi, 1.0).unwrap(),
        );
        let here = Point2::new(hi - c, 0.0);
        let (s, e, at) = if swap {
            ([round, flat], [&whole, &cut], [here, AT[0]])
        } else {
            ([flat, round], [&cut, &whole], [AT[0], here])
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut m = March::new(s, e, &[], r, r, None, &mut budget, &stop).unwrap();
        assert_eq!(m.side(usize::from(!swap)).seam, [true, false]);
        m.nodes.push(NodeRec {
            point: Point3::new(0.0, 0.0, 0.0),
            uv: at,
            slots: [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y].map(|d| (d, false)),
            err: r,
            read: false,
        });
        let st = m.state(at).unwrap();
        let vel = [0, 1].map(|k| st.j[k].velocity(Vec3::X).unwrap());
        let mut held = m.held_about(st.p, r, Vec3::X, &at, &vel, far).unwrap();
        m.hold(&mut held, 0, Vec3::X, &at, &vel, far).unwrap();
        held
    }

    /// The dip is on the piece past the seam alone, its two end jets those of a piece with none: the
    /// arm runs on straight into it by the piece the node is on, and is out of the floor's window
    /// there. It is held no further than where it leaves; with no dip past the seam, all the way.
    #[test]
    fn an_arm_that_dips_out_past_a_seam_is_not_held_over_the_dip() {
        let (c, long) = (1.0 / 512.0, 1.0 / 128.0);
        // Past the dip's middle, short of the crease where the way round starts.
        let far = c + 0.75 * long;
        for deep in [0.0, 10.0 * long] {
            // `-deep (4 t (1 - t))^3`.
            let dip = [0.0, 0.0, 0.0, -1.0, 3.0, -3.0, 1.0].map(|g| 64.0 * deep * g);
            let s = closed(c, long, dip, [0.0; 7], 0.0);
            for swap in [false, true] {
                let held = held_across(&s, c, 4.0 * long, far, swap);
                assert!(!held.read, "{swap}: {held:?}");
                if deep == 0.0 {
                    assert!(held.to >= far, "{swap}: {held:?}");
                } else {
                    // Out by a coincidence well before the dip's middle.
                    assert!(
                        held.to > 0.0 && held.to < c + 0.5 * long,
                        "{swap}: {held:?}"
                    );
                }
            }
        }
    }

    /// A net whose copies are not itself to the bit is not proved over by them, however small the
    /// step: a last row off the first by rounding, with a first span so short that the end row in
    /// the first one's place turns the partial there by ten thousand times that, and a knot of full
    /// multiplicity that a period moves with a rounding, so a crease of the copies is not where the
    /// net's is. The arm past the seam is read, and says so. The same nets with exact copies are
    /// held (and [`an_arm_that_dips_out_past_a_seam_is_not_held_over_the_dip`]).
    #[test]
    fn an_arm_past_a_seam_with_rounded_copies_is_read() {
        let c = 1.0 / 512.0;
        let (e, short) = (f64::EPSILON, 1.0 / 16384.0);
        let wide = 1.0 / 128.0;
        for (long, off, exact) in [
            (short, 0.0, true),
            (short, 0.125 * e, false),
            // An ulp of its own, half a hundredth of one of the period.
            (wide * (1.0 + e), 0.0, false),
        ] {
            let s = closed(c, long, [0.0; 7], [0.0; 7], off);
            let Surface::Nurbs(net) = &s.0[1] else {
                panic!("a net");
            };
            let net = net.as_ref().clone().with_period(ParamAxis::U).unwrap();
            let copies = net.repeated(ParamAxis::U, -1..=1).unwrap();
            // Nothing the points say: far within a 64th of the coincidence.
            assert!(copies.gap < 1e-12, "{}", copies.gap);
            assert_eq!(copies.slopes == [0.0; 2], exact);
            assert_eq!(copies.shift > 0.0, long > wide);
            if off > 0.0 {
                assert!(copies.slopes[0] > 1e4 * off, "{:?}", copies.slopes);
            }
            let far = c + 0.5 * long;
            for swap in [false, true] {
                let held = held_across(&s, c, 1.0, far, swap);
                assert!(
                    held.read != exact && held.to >= far,
                    "{long} {off} {swap}: {held:?}"
                );
            }
        }
    }

    /// The piece the node is on bends down, and goes on out of the floor's window past the seam; the
    /// piece that is there runs level within it. So the arm is not shown to leave.
    #[test]
    fn an_arm_is_not_out_by_the_piece_before_a_seam() {
        let (c, long) = (1.0 / 512.0, 1.0 / 128.0);
        // `y = -8 x^2` over `x = c - 1/2 + t / 2`, and its value at the seam.
        let from = c - 0.5;
        let bend = [-8.0 * from * from, -8.0 * from, -2.0, 0.0, 0.0, 0.0, 0.0];
        let level = [-8.0 * c * c, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let s = closed(c, long, level, bend, 0.0);
        for swap in [false, true] {
            // The bend is there at `x = c sqrt 2`.
            let held = held_across(&s, c, 16.0 * c * c, c + long, swap);
            assert!(!held.left && held.to > 0.0, "{swap}: {held:?}");
        }
    }

    /// The arm along `x` leaves the floor's window and is back before its first step's end, where the
    /// step's guess is exact and its tangent straight ([`dipping`]): at the resolution, `deep` ten
    /// times it, and in a chart near isometric where the way there is twenty times the step. No step
    /// goes over the dip, the arc is held to where it leaves at most, and the start where it comes
    /// back is left to its own walk. So in both orders.
    #[test]
    fn an_arm_that_dips_out_within_its_first_step_is_not_walked_over_the_dip() {
        let r = 1e-5;
        for (long, floor, k) in [(r, 0.25, 1.0 / r), (1e3 * r, 4.0, 0.01)] {
            let deep = 10.0 * long;
            let [flat, dip] = dipping(k, long, deep);
            // `(4 t (1 - t))^3` is a tenth of the floor's depth where it leaves and comes back.
            let part = scx_num::fmath::cbrt(floor / 10.0);
            let leaves = 0.5 * (1.0 - (1.0 - part).sqrt());
            let y = |t: f64| -deep * scx_num::fmath::powi(4.0 * t * (1.0 - t), 3);
            let (at, off) = (Point2::new(0.5 * long, y(0.5)), y(0.5) + floor * long);
            let on = [&flat, &dip].map(|s| s.point(at));
            assert!(
                (on[0] - on[1]).length() < 1e-9 * long && off < -5.0 * long,
                "{on:?}"
            );
            let (cut, whole) = (above(-floor * long), above(-1.0));
            for swap in [false, true] {
                let (s, e) = if swap {
                    ([&dip, &flat], [&whole, &cut])
                } else {
                    ([&flat, &dip], [&cut, &whole])
                };
                let back = Point2::new((1.0 - leaves) * long, -floor * long);
                for seeded in [false, true] {
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let mut m = March::new(s, e, &[], r, r, None, &mut budget, &stop).unwrap();
                    m.hmax = long;
                    if seeded {
                        m.seeds.push(SeedRec {
                            point: Point3::new(back.x, back.y, 0.0),
                            uv: [back; 2],
                            rim: Some(if swap { Rim::B } else { Rim::A }),
                            end: true,
                            used: false,
                            aside: false,
                        });
                        m.by_x = vec![0];
                    }
                    m.nodes.push(NodeRec {
                        point: Point3::new(0.0, 0.0, 0.0),
                        uv: AT,
                        slots: [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y].map(|d| (d, false)),
                        err: r,
                        read: false,
                    });
                    let case = format!("{long} {swap} {seeded}");
                    let st = m.state(AT).unwrap();
                    let vel = [0, 1].map(|k| st.j[k].velocity(Vec3::X).unwrap());
                    let mut held = m.held_about(st.p, r, Vec3::X, &AT, &vel, long).unwrap();
                    m.hold(&mut held, 0, Vec3::X, &AT, &vel, long).unwrap();
                    // A coincidence past the edge, it has left.
                    let past = scx_num::fmath::cbrt(0.1 * (floor + r / long));
                    let past = 0.5 * (1.0 - (1.0 - past).sqrt()) * long;
                    assert!(
                        held.left && held.to > 0.0 && held.to <= past,
                        "{case}: {held:?}"
                    );
                    let mut from = AT;
                    if let Ok(Some((q, ..))) = m.first_station(0, Vec3::X, &mut from) {
                        assert!(q.p.x <= past, "{case}: {q:?}");
                    }
                    match m.leave_node(0, Vec3::X, &[]) {
                        Ok(arm) => {
                            let to = arm.last().map_or(0.0, |r| r.verts.last().unwrap().p.x);
                            assert!(to <= past, "{case}: {to}");
                        }
                        Err(SsiError::Stalled { .. }) => {}
                        Err(e) => panic!("{case}: {e:?}"),
                    }
                    assert!(!m.seeds.iter().any(|s| s.used), "{case}");
                }
            }
        }
    }

    /// Two equal cylinders whose axes cross, the seam of each through one of the two points
    /// where they touch: the four arms leave across a seam or away from it, each from the side
    /// of the seam it runs on.
    #[test]
    fn an_arm_across_a_seam_at_its_node_starts_on_its_side() {
        use scx_num::frame::Frame;
        use scx_num::units::Length;
        let tube = |z: Vec3| {
            let f = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::Y).unwrap();
            let c =
                scx_surface::Cylinder::new(f, Length::from_mm(1.0), scx_num::frame::Sense::Forward);
            Surface::Cylinder(c.unwrap())
        };
        let (a, b) = (tube(Vec3::Z), tube(Vec3::X));
        let e = Extent2d::from_bounds(0.0, -2.0, core::f64::consts::TAU, 2.0).unwrap();
        let arms = first_points([&a, &b], [&e, &e], AT);
        assert!(arms.iter().all(|(_, q)| q.is_some()), "{arms:?}");
    }

    /// Two bowls whose curvatures differ by a few units in the last place: the difference of
    /// their forms reads indefinite, and is their rounding. Bowls that differ by a millionth
    /// have branches.
    #[test]
    fn a_form_within_its_rounding_has_no_branch() {
        let bowl = graph(0.5, 0.0, 0.5);
        let by = |e: f64| graph(0.5 * (1.0 + e), 0.0, 0.5 * (1.0 - e));
        let near = by(4.0 * f64::EPSILON);
        let jets = [&bowl, &near].map(|s| Eval::of(s, AT[0], ABOVE[0]).unwrap());
        assert!(branches(&State::new(AT, &jets)).is_some());
        gives(&bowl, &near, None);
        gives(&bowl, &by(1e-6), Some(45.0));
    }
}

#[cfg(test)]
mod start_tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
    use super::*;
    use crate::general::loops::Site;
    use crate::general::traced::CurveBound;
    use scx_num::units::Resolution;
    use scx_nurbs_surface::Net;

    const TOL: f64 = 1e-5;

    /// The floor `z = 0` over `[0, 1] x [-1, 1]`, its `uv` its `x` and `y`, and the wall
    /// `y = c(x)` over `z` in `[-1, 1]`, `c` the parabola of Bernstein coefficients `c`.
    fn floor_and_wall(c: [f64; 3]) -> [Surface; 2] {
        let kv = |p: usize, a: f64| {
            let ends = [a, 1.0].map(|t| vec![t; p + 1]).concat();
            KnotVector::new(p, ends).unwrap()
        };
        let floor = [[0.0, -1.0], [0.0, 1.0], [1.0, -1.0], [1.0, 1.0]];
        let floor = floor.map(|[x, y]| [x, y, 0.0]).to_vec();
        let wall = [0.0, 0.5, 1.0]
            .into_iter()
            .zip(c)
            .flat_map(|(x, y)| [[x, y, -1.0], [x, y, 1.0]])
            .collect();
        [
            NurbsSurface::new(
                kv(1, 0.0),
                kv(1, -1.0),
                Net::new(2, 2, floor).unwrap(),
                None,
            ),
            NurbsSurface::new(kv(2, 0.0), kv(1, -1.0), Net::new(3, 2, wall).unwrap(), None),
        ]
        .map(|s| Surface::Nurbs(Arc::new(s.unwrap())))
    }

    /// The floor and wall marched from starts at the places `at` on the floor, inside its window
    /// `x` by `y`.
    fn marched(
        s: &[Surface; 2],
        [x, y]: [[f64; 2]; 2],
        at: &[[f64; 2]],
        rule: Rule,
    ) -> Result<Marched, SsiError> {
        let window =
            |[x0, x1]: [f64; 2], [y0, y1]: [f64; 2]| Extent2d::from_bounds(x0, y0, x1, y1).unwrap();
        let seeds: Vec<Seed> = at
            .iter()
            .map(|&[x, y]| {
                let uv = [Point2::new(x, y), Point2::new(x, 0.0)];
                Seed::found(Point3::new(x, y, 0.0), uv, Site::Interior)
            })
            .collect();
        let extents = [window(x, y), window([0.0, 1.0], [-1.0, 1.0])];
        marched_from(s, &extents, &seeds, rule)
    }

    /// `s` over `extents` marched from `seeds`.
    fn marched_from(
        [a, b]: &[Surface; 2],
        [ae, be]: &[Extent2d; 2],
        seeds: &[Seed],
        rule: Rule,
    ) -> Result<Marched, SsiError> {
        let res = Resolution::new(Length::from_mm(TOL)).unwrap();
        march(
            [a, b],
            [ae, be],
            seeds,
            &[],
            &[],
            &[],
            TOL,
            res.approx().mm(),
            None,
            None,
            false,
            rule,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    }

    /// A walk along the line `y = 0` that comes to a seed set aside beside a found end takes it: the
    /// seed is on this walk's own curve, and on no end (row PF8658). One an arc already holds still
    /// stops the walk: the curve would be traced twice.
    #[test]
    fn a_walk_takes_a_seed_that_was_only_set_aside() {
        let s = floor_and_wall([0.0; 3]);
        let whole = [
            Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap(),
            Extent2d::from_bounds(0.0, -1.0, 1.0, 1.0).unwrap(),
        ];
        for aside in [true, false] {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let mut m = March::new(
                [&s[0], &s[1]],
                [&whole[0], &whole[1]],
                &[],
                TOL,
                TOL,
                None,
                &mut budget,
                &stop,
            )
            .unwrap();
            // The start, the seed on the way, and the two ends on the rims.
            for (x, used, aside) in [
                (0.3, true, false),
                (0.6, true, aside),
                (0.0, false, false),
                (1.0, false, false),
            ] {
                let uv = [Point2::new(x, 0.0); 2];
                let st = m.state(uv).unwrap();
                m.seeds.push(SeedRec {
                    point: st.p,
                    uv,
                    rim: m.seed_rim(&st),
                    end: false,
                    used,
                    aside,
                });
            }
            m.by_x = vec![2, 0, 1, 3];
            let st = m.state([Point2::new(0.3, 0.0); 2]).unwrap();
            let on = f64::copysign(1.0, frame(&st).unwrap().t.x);
            let got = m.walk(st, on, Cut::Start, Some(0), None, &[]);
            if aside {
                let to = got.unwrap().last().unwrap().verts.last().unwrap().p.x;
                assert!((to - 1.0).abs() < 1e-9, "{to}");
                assert!(m.seeds[1].taken() && !m.seeds[1].aside);
            } else {
                match got {
                    Err(SsiError::Stalled { at, .. }) => assert!((at.x - 0.6).abs() < 1e-9),
                    Err(e) => panic!("{e:?}"),
                    Ok(_) => panic!("a second arc over a seed an arc holds"),
                }
            }
        }
    }

    /// A bilinear sheet over `x` by `y`, its `uv` its `x` and `y`, `z` at its corners (`x` slower).
    fn sheet(x: [f64; 2], y: [f64; 2], z: [f64; 4]) -> Surface {
        let kv = |[a, b]: [f64; 2]| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        let at = [(x[0], y[0]), (x[0], y[1]), (x[1], y[0]), (x[1], y[1])];
        let net = at.iter().zip(z).map(|(&(x, y), z)| [x, y, z]).collect();
        let net = Net::new(2, 2, net).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(kv(x), kv(y), net, None).unwrap(),
        ))
    }

    /// The floor cut at `y = 0`, met by `z = (y + x / 1000) / 100`: their line leaves the floor at the
    /// origin, a thousandth off its rim's way. A seed set aside on the line a thousandth *before* that,
    /// within the rim's reach and on the line to rounding, is no end of it: the arc leaves at the origin
    /// and does not go back to the seed (row PF8658).
    #[test]
    fn an_exit_does_not_go_back_to_a_seed_set_aside() {
        let slope = |x: f64, y: f64| 0.01 * (y + 0.001 * x);
        let floor = sheet([-1.0, 1.0], [0.0, 1.0], [0.0; 4]);
        let across = [(-1.0, -1.0), (-1.0, 1.0), (1.0, -1.0), (1.0, 1.0)].map(|(x, y)| slope(x, y));
        let across = sheet([-1.0, 1.0], [-1.0, 1.0], across);
        let cut = Extent2d::from_bounds(-1.0, 0.0, 1.0, 1.0).unwrap();
        let whole = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut m = March::new(
            [&floor, &across],
            [&cut, &whole],
            &[],
            TOL,
            TOL,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        m.rule = Rule::SAMPLED.at_starts();
        for (x, aside) in [(-0.01, false), (-0.001, true)] {
            let uv = [Point2::new(x, -0.001 * x); 2];
            let st = m.state(uv).unwrap();
            m.seeds.push(SeedRec {
                point: st.p,
                uv,
                rim: m.seed_rim(&st),
                end: false,
                used: true,
                aside,
            });
        }
        m.by_x = vec![0, 1];
        assert!(m.seeds[1].rim.is_some(), "the seed is on the rim");
        let st = m.state(m.seeds[0].uv).unwrap();
        let on = f64::copysign(1.0, frame(&st).unwrap().t.x);
        let runs = m.walk(st, on, Cut::Start, Some(0), None, &[]).unwrap();
        let to = runs.last().unwrap().verts.last().unwrap().p;
        assert!((to - Point3::ORIGIN).length() < 1e-9, "{to:?}");
        assert!(m.seeds[1].aside, "no walk ended at it");
    }

    /// The floor and a shallow saddle `z = x y / 500`, which touch at the origin and cross along both
    /// axes. The curve along `x` is walked into the touch from its two rims; the seed a thousandth up
    /// the other one is then set aside, within a found end's reach. The walk from the seed half way
    /// up passes it on its way in, and the curve along `y` is whole. The debt for having set it aside
    /// stays (row PF8658).
    #[test]
    fn a_seed_set_aside_and_walked_over_is_still_owed() {
        let (span, c) = ([-1.0, 1.0], 0.002);
        let floor = sheet(span, span, [0.0; 4]);
        let saddle = sheet(span, span, [c, -c, -c, c]);
        let e = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let end = TouchEnd {
            point: Point3::ORIGIN,
            uv: [Point2::new(0.0, 0.0); 2],
            err: TOL,
            by: TOL,
            held: 0.0,
            chart: None,
            sheets: None,
            crossed: 0,
            owes: false,
            bend: None,
            along: None,
        };
        let seeds = [[-1.0, 0.0], [1.0, 0.0], [0.0, 1e-3], [0.0, 0.5]].map(|[x, y]| {
            let uv = [Point2::new(x, y); 2];
            Seed::found(Point3::new(x, y, 0.0), uv, Site::Interior)
        });
        let got = march(
            [&floor, &saddle],
            [&e, &e],
            &seeds,
            &[],
            &[],
            &[end],
            TOL,
            TOL,
            None,
            None,
            false,
            Rule::SAMPLED.at_starts(),
            &mut budget,
            &stop,
        )
        .unwrap();
        let ends = |b: &Branch| {
            let (lo, hi) = b.curve.knot_vector().ends();
            [lo, hi].map(|t| b.curve.point(t, Approach::Above).unwrap())
        };
        let up = got.branches.iter().map(ends).any(|e| {
            let (lo, hi) = (e[0][1].min(e[1][1]), e[0][1].max(e[1][1]));
            lo.abs() < 1e-5 && (hi - 1.0).abs() < 1e-9
        });
        assert!(up, "the curve up `y` is not whole");
        assert!(got.found_end);
    }

    /// The line `y = 0` from one start in its middle: it leaves the floor at both ends where no
    /// seed is. Only a march from the pin's start points ends there, on the rim; one seeded at
    /// every crossing, sampled or only read, has lost its curve and refuses (row PF6772).
    #[test]
    fn an_arc_ends_at_a_rim_without_a_seed_only_from_start_points() {
        let s = floor_and_wall([0.0; 3]);
        let window = [[0.25, 0.75], [-1.0, 1.0]];
        let read = Rule {
            queried: true,
            ..Rule::SAMPLED
        };
        for rule in [Rule::CERTIFIED, Rule::SAMPLED, read] {
            match marched(&s, window, &[[0.5, 0.0]], rule) {
                Err(SsiError::Stalled { at, .. }) => {
                    assert!(((at.x - 0.5).abs() - 0.25).abs() < 1e-9, "{rule:?}: {at:?}");
                }
                Err(e) => panic!("{rule:?}: {e:?}"),
                Ok(_) => panic!("{rule:?} ends an arc where no seed is"),
            }
        }
        for rule in [Rule::SAMPLED.at_starts(), read.at_starts()] {
            let got = marched(&s, window, &[[0.5, 0.0]], rule).unwrap();
            let [b] = got.branches.as_slice() else {
                panic!("{rule:?}: {} branches", got.branches.len());
            };
            let (start, end) = (End::Rim(Rim::A), End::Rim(Rim::A));
            assert_eq!(b.ends, Ends::Open { start, end }, "{rule:?}");
            let (lo, hi) = b.curve.knot_vector().ends();
            let mut x = [lo, hi].map(|t| b.curve.point(t, Approach::Above).unwrap()[0]);
            x.sort_by(f64::total_cmp);
            assert!(
                (x[0] - 0.25).abs() < 1e-9 && (x[1] - 0.75).abs() < 1e-9,
                "{x:?}"
            );
        }
        assert_eq!(Rule::CERTIFIED.at_starts(), Rule::CERTIFIED);
    }

    /// The parabola `y = (x - 1/2)^2` over the window `y >= 0.09`: an arc for `x` in
    /// `[0.8, 1]`, and one for `x` from the window's side, a tenth of the coincidence short of
    /// 0.2. Beside the arc found, the start on the short one is answered as the point where the
    /// curve grazes the corner. A place that gave no branch is lost where nothing of the answer
    /// is, whatever else was found; on the arc, or at the point grazed or a touch, it is not (row
    /// PF6772).
    #[test]
    fn a_place_that_gave_no_branch_is_lost_beside_a_curve_that_is_found() {
        let s = floor_and_wall([0.25, -0.25, 0.25]);
        let window = [[0.2 - 0.1 * TOL, 1.0], [0.09, 1.0]];
        let on = |x: f64| [x, (x - 0.5) * (x - 0.5)];
        let at = |[x, y]: [f64; 2]| Point3::new(x, y, 0.0);
        let (long, short) = (on(0.9), on(0.2 - 0.05 * TOL));
        let mut got = marched(&s, window, &[long, short], Rule::SAMPLED.at_starts()).unwrap();
        assert_eq!((got.branches.len(), got.grazed.len()), (1, 1));
        assert!((got.grazed[0].point - at(short)).length() < TOL);
        assert!(got.fruitless.is_empty(), "{:?}", got.fruitless);
        got.fruitless = vec![at(on(0.95)), at(short)];
        assert_eq!(refused_at(&got, &[]), None);
        let off = Point3::new(0.5, 0.5, 0.0);
        got.fruitless.push(off);
        assert_eq!(refused_at(&got, &[]), Some(off));
        let touch = Touch {
            point: off,
            uv: [Point2::new(0.5, 0.5), Point2::new(0.5, 0.0)],
        };
        assert_eq!(refused_at(&got, &[touch]), None);
        // A branch the distance to which decides nothing holds no place, and hides none that
        // another branch holds.
        got.fruitless = vec![at(on(0.95))];
        let mut unknown = got.branches[0].clone();
        unknown.certificate.curve = CurveBound::ToIntersection(Length::from_mm(f64::INFINITY));
        got.branches.insert(0, unknown);
        assert_eq!(refused_at(&got, &[]), None);
        got.branches.truncate(1);
        assert_eq!(refused_at(&got, &[]), Some(at(on(0.95))));
    }

    /// Where the answer is refused for a start it does not account for.
    fn refused_at(got: &Marched, touches: &[Touch]) -> Option<Point3> {
        match got.accounted(touches, TOL, &mut Budget::unlimited(), &Stop::new()) {
            Ok(()) => None,
            Err(SsiError::Unresolved { at, .. }) => Some(at),
            Err(e) => panic!("{e:?}"),
        }
    }

    /// The wall runs out along `y = 0`, turns past the floor's window and comes back beside
    /// itself: two lines in the window, `2 TOL` apart at `x = 1` and within `TOL` of each other
    /// where the first step, a tenth of the window's length, lands. The walk from the second one's start is dropped at its first step, which
    /// lands on the first line: the start is kept, and the answer refused there (row PF6772). A
    /// second start on the line found is a point of it.
    #[test]
    fn a_walk_dropped_beside_a_curve_that_is_found_is_refused_at_its_start() {
        let back = |x: f64| TOL * (2.0 - 6.0 * (1.0 - x));
        let turn = [
            [-0.5, 0.0],
            [2.0, 0.0],
            [2.0, back(2.0)],
            [-0.5, back(-0.5)],
        ];
        let net = turn.iter().flat_map(|&[x, y]| [[x, y, -1.0], [x, y, 1.0]]);
        let wall = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0]).unwrap(),
            KnotVector::new(1, vec![-1.0, -1.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 2, net.collect()).unwrap(),
            None,
        );
        let [floor, _] = floor_and_wall([0.0; 3]);
        let s = [floor, Surface::Nurbs(Arc::new(wall.unwrap()))];
        let out = |x: f64| ([x, 0.0], (x + 0.5) / 2.5);
        let home = |x: f64| ([x, back(x)], 2.0 + (2.0 - x) / 2.5);
        let run = |starts: [([f64; 2], f64); 2]| {
            let seeds = starts.map(|([x, y], u)| {
                let uv = [Point2::new(x, y), Point2::new(u, 0.0)];
                Seed::found(Point3::new(x, y, 0.0), uv, Site::Interior)
            });
            let extents = [[0.0, -1.0, 1.0, 1.0], [0.0, -1.0, 3.0, 1.0]]
                .map(|[a, b, c, d]| Extent2d::from_bounds(a, b, c, d).unwrap());
            marched_from(&s, &extents, &seeds, Rule::SAMPLED.at_starts()).unwrap()
        };
        let got = run([out(1.0), home(1.0)]);
        let lost = Point3::new(1.0, back(1.0), 0.0);
        assert_eq!((got.branches.len(), &*got.fruitless), (1, &[lost][..]));
        assert_eq!(refused_at(&got, &[]), Some(lost));
        let got = run([out(1.0), out(0.4)]);
        assert_eq!((got.branches.len(), got.fruitless.len()), (1, 0));
        assert_eq!(refused_at(&got, &[]), None);
    }
}

#[cfg(test)]
mod sliver_tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]
    use super::*;
    use scx_num::fmath::sin_cos;
    use scx_num::frame::{Frame, Sense};
    use scx_surface::{Cylinder, Plane};

    /// The run of vertices near the angles `at` on the unit circle a cylinder and a plane meet in, each
    /// found from where the surfaces stand its second number apart, certified under `rule`. The
    /// cylinder has a knot line at the quarter turn.
    fn certified(rule: Rule, at_angles: &[(f64, f64)]) -> Vec<Vert> {
        let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
        let at = |h: f64| Frame::new(Point3::new(0.0, 0.0, h), z, x).unwrap();
        let wall = Cylinder::new(at(-1.0), Length::from_mm(1.0), Sense::Forward).unwrap();
        let (wall, flat) = (Surface::Cylinder(wall), Surface::Plane(Plane::new(at(0.0))));
        let quarter = core::f64::consts::FRAC_PI_2;
        let over_wall = Extent2d::from_bounds(0.0, 0.0, 2.0 * quarter, 2.0).unwrap();
        let over_flat = Extent2d::from_bounds(-2.0, -2.0, 2.0, 2.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut m = March::new(
            [&wall, &flat],
            [&over_wall, &over_flat],
            &[],
            6.25e-7,
            1e-5,
            None,
            &mut budget,
            &stop,
        )
        .unwrap();
        let found = |m: &mut March<'_, '_>, angle: f64, gap: f64| {
            let (s, c) = sin_cos(angle);
            let fix = Fix::Plane {
                x0: Point3::new(c, s, 0.0),
                n: Vec3::new(-s, c, 0.0),
            };
            let uv = [Point2::new(angle, 1.0 + gap), Point2::new(c, s)];
            let Corr::Done(st) = m.correct(uv, fix) else {
                panic!("no point at {angle}");
            };
            let fr = frame(&st).unwrap();
            March::vert(&st, &fr, if fr.t.x < 0.0 { 1.0 } else { -1.0 })
        };
        m.rule = rule;
        let run = at_angles
            .iter()
            .map(|&(angle, gap)| found(&mut m, angle, gap));
        let run = run.collect();
        m.certify(run, false).unwrap().0
    }

    /// A run on the unit circle a cylinder and a plane meet in, one of its vertices 1e-4 short of
    /// the cylinder's knot line at a quarter turn, or past it, found from where the surfaces stand
    /// 1.5e-7 apart, within the corrector's bar (row PF8847). The line's cut takes that vertex's
    /// place: every span proves and bends as the circle does, by 1 (45 beside that vertex where
    /// it stays). A vertex 0.02 off the line stays beside the cut.
    #[test]
    fn a_vertex_a_sliver_off_a_knot_line_gives_way_to_the_cut() {
        let quarter = core::f64::consts::FRAC_PI_2;
        for (off, spans) in [(-1e-4, 2), (1e-4, 2), (-0.02, 3), (0.02, 3)] {
            let run = certified(
                Rule::CERTIFIED,
                &[
                    (quarter - 0.05, 0.0),
                    (quarter + off, 1.5e-7),
                    (quarter + 0.05, 0.0),
                ],
            );
            assert_eq!(run.len(), spans + 1, "off {off}");
            assert!(
                run.iter().any(|v| v.uv[0].x.to_bits() == quarter.to_bits()),
                "off {off}: no vertex on the line"
            );
            for w in run.windows(2) {
                let l = span_length(w[0].p, w[0].t, w[1].p, w[1].arriving().t);
                let span = Hermite::new(w[0].p, w[0].t, w[1].p, w[1].arriving().t);
                for end in [0.0, 1.0] {
                    let bend = span.derivs(end).1.length() / (l * l);
                    assert!((bend - 1.0).abs() < 1e-2, "off {off}: {bend} at {end}");
                }
            }
        }
    }

    /// The span run on to the cut is proved again, not taken as it was (row PF8847, t2 1295G): with a
    /// vertex 0.0007 off the quarter turn and a far end the span beyond just reaches, that span no longer
    /// passes once it starts at the cut and is split, on either side and under either rule.
    #[test]
    fn a_span_run_on_to_a_knot_line_s_cut_is_split_where_it_no_longer_passes() {
        let quarter = core::f64::consts::FRAC_PI_2;
        for (rule, far) in [(Rule::CERTIFIED, 0.0845), (Rule::SAMPLED, 0.1155)] {
            for side in [1.0, -1.0] {
                let near = quarter + side * 0.0007;
                let mut at = [
                    (quarter - side * 0.025, 0.0),
                    (near, 0.0),
                    (quarter + side * far, 0.0),
                ];
                at.sort_by(|a, b| a.0.total_cmp(&b.0));
                let alone = certified(rule, if side > 0.0 { &at[1..] } else { &at[..2] });
                assert_eq!(alone.len(), 2, "far {far}, side {side}: passes alone");
                let run = certified(rule, &at);
                let angles: Vec<f64> = run.iter().map(|v| v.uv[0].x).collect();
                assert_eq!(angles.len(), 4, "far {far}, side {side}: {angles:?}");
                assert!(angles.iter().any(|a| a.to_bits() == quarter.to_bits()));
                assert!(angles.iter().all(|a| (a - near).abs() > 1e-4), "{angles:?}");
            }
        }
    }
}
