// Written for solidcorex. Apache-2.0.
//! A curve refitted to a distance: the clamped spline of a given degree through a source's two
//! end points, leaving each given end along its direction, with the fewest spans the pin's
//! halving search finds whose *certified* same-parameter distance from the source is within
//! the aim at every parameter (FT3; 77 §2, the pin's `refit_within`).
//!
//! # The search
//!
//! The pin's, unchanged. It starts with one span (two even spans for degree 2 with both
//! directions held: one span of degree 2 has a single inner control point, which cannot lie
//! on both end lines). Each round samples the source, fits the samples by least squares at
//! their parameters with the end directions held and their reaches free
//! ([`least_squares_along`]), and certifies the fit span by span. While a span is past the
//! aim, the span with the largest bound is halved (a simple knot at its middle); while the
//! start's reach is not positive the first span is halved instead, and the last while the
//! end's is not. One knot a round. It stops when every span is within the aim and every reach
//! is positive ([`Ended::Within`]), when the next knots would need more than
//! [`MAX_CONTROL_POINTS`] ([`Ended::Cap`]; [`fit_within_by`] does not count the fit's own knots
//! at its source's joints), when no certificate can come within the aim
//! ([`Ended::Floor`]), or when a middle or a sample has no floating-point room inside its
//! span ([`Ended::NoRoom`]). The result is the last fit made, whatever stopped it, with every
//! span's bound: the caller reads [`Fitted::ended`] or compares the bounds with its aim.
//!
//! The samples: the source's two end points, and in every span `2 (p + 1)` parameters at even
//! steps strictly inside it and its right break, so every span holds at least `p + 1`
//! distinct parameters and the fit is unique. A sample seeds the fit; it never decides that a
//! fit is good (77 §1.3).
//!
//! A round needs every span's bound only for the fit it returns. Otherwise it needs only which
//! span has the largest rank, whether that one is within the aim, and whether it is at the
//! rounding, and it works out no more of the certificate than that (`Round::verdict`).
//! The verdict and the fit returned are the same bits as with every span certified, every
//! round. Every control point of a least-squares fit moves when a knot goes in, so the work
//! spared is the certificate's, not the refit's.
//!
//! Which span is halved does not depend on the aim, so a looser aim stops on a fit that a
//! tighter one passes through: its knots are among the tighter one's. That holds of the
//! certificates below because a span past the aim carries a bound that does not depend on the
//! aim, and a span within it carries one at most the aim (so below every span past it).
//!
//! # The certificate of a span
//!
//! Every bound counts every rounding; none is sampled.
//!
//! - **A polynomial B-spline source** ([`CurveFn::as_nurbs`]): FT1's Bezier-hull bound
//!   ([`distance_by_span`]) on the common spans, the largest of those inside each span of
//!   the fit. Under [`distance_floor`] of the source no span can come within the aim, so the
//!   search then stops after one fit ([`Ended::Floor`]), as the pin's does.
//! - **A rational B-spline source**: FT1's rational bound first (the hull of the numerator of
//!   `a - b` over the least weights, about 5 times loose on a circle's coarse spans, nearly
//!   tight on fine ones, where the weights hardly vary). The search halves by FT1's bound
//!   alone; the branch and bound below only tries to end it sooner, bringing within the aim the
//!   spans FT1 leaves past it, the closest first, until one cannot be (its `|g|` at a point past
//!   the aim, or FT1's bound within [`CLOSE`] of that `|g|`). Its jets are those of the
//!   numerator and the weight in Taylor form, divided ([`Homogeneous`]).
//! - **Any other source**: the branch and bound of SU6's gap on `g = F - C`, the source less the
//!   fit, over the span cut at the source's breaks: `|g|` enclosed at points in intervals, and
//!   over a piece by [`vector_bound`] from the jets ([`Jet2`]) of `F` and `C` over it (the chord
//!   bound `max |g(ends)| + h^2 / 8 sup |g''|`, the same on `|g|^2`, and the direct enclosure, the
//!   smallest). The piece with the largest bound is halved, a child never above its parent,
//!   until the span's bound is within the aim, or within [`CLOSE`] of the largest `|g|` found
//!   at a point (the bound is then the distance to that much, whatever the aim), or the span
//!   has [`MAX_PIECES`] pieces. A piece the source may have a corner in ([`CurveFn::joined`]) is
//!   bounded without its second derivative, by [`vector_bound_lipschitz`]. A span past the aim whose bound is within [`FLOOR_UNITS`]
//!   widths of its point enclosures is at the evaluation's rounding: no fit can be proved
//!   closer, and the search stops there ([`Ended::Floor`]). So it does at once when the aim is
//!   under half the width of the source's own enclosure at an end of the domain, which no fit
//!   can come under. The fit's jets over a piece are its Taylor form about the piece's middle,
//!   not its basis sum, so the bound falls as the cube of the span's width when it is halved.
//!
//! # Under `Proofs::Defer` (research 99, fast mode, row PF2480)
//!
//! [`fit_within_under`] with [`Proofs::Defer`] runs the same search on the same samples, but
//! takes each span's *estimate* where it would take its certificate: twice the largest
//! distance seen between the source and the fit at the same parameter, at the middles between
//! the fit's own samples (where a least-squares fit is least held), the pin's rule with
//! "Certify geometry" off ("twice what is seen is the distance taken", #25181, as its
//! `sampled_trim_gap` and `sampled_span_error` take it). It halves the span of the largest
//! estimate, the same choice by the same rule, and stops [`Ended::Within`] when every estimate
//! is within the aim. A polynomial B-spline source keeps FT1's certificate (it reads the
//! control points once, cheaper than the estimate's evaluations), so nothing is deferred
//! there; a rational one, which FT1 bounds loosely and the branch and bound tightens, and any
//! other source are estimated. A source whose rounding is past the aim stops [`Ended::Floor`] after one
//! fit as under Prove (its floor is the same); a span's own rounding is not read, so such a
//! search halves on until [`Ended::Cap`] or [`Ended::NoRoom`]. The fit returned says its spans
//! are estimates ([`Fitted::deferred`], `Basis::Deferred` owing [`Owed::FitWithin`](scx_num::cert::Owed::FitWithin)); under
//! [`Proofs::Prove`] the search is [`fit_within`]'s, bit for bit.
//!
//! # Against the pin
//!
//! - Any [`CurveFn`] source, not a polynomial 3D B-spline only; rational sources are bounded.
//! - The span cap is the named [`MAX_CONTROL_POINTS`] (the pin's `most`, which its one caller
//!   passes as 4096), not an argument.
//! - `ends_held` and its `EFF_ZERO_RAD` are not ported: each held end's reach and the turn of
//!   its stored leg are given ([`Held`]), and the caller, who knows the angle it needs, judges
//!   them.
//! - The pin's bound of the whole fit is the largest of [`Fitted::spans`]' ([`Fitted::bound`]).
//!
//! [`distance_by_span`]: crate::deviation::distance_by_span
//! [`distance_floor`]: crate::deviation::distance_floor

use core::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};

use scx_base::hash::FixedState;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, BoundSite, Method, Proofs};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::jet::{Jet2, norm, vector_bound, vector_bound_lipschitz};
use scx_num::trig::Trig;

use super::FitError;
use super::along::{dot, least_squares_along, unit};
use crate::deviation::{SpanDistance, distance_by_span, distance_floor};
use crate::{Approach, KnotVector, MAX_DEGREE, NurbsCurve, NurbsError};

/// The most control points a fit may have: the search stops ([`Ended::Cap`]) rather than add
/// a knot past it. The pin's `most`, as its caller passes it.
pub const MAX_CONTROL_POINTS: usize = 4096;

/// The most pieces the branch and bound cuts one span of a fit into before it gives the bound
/// it has reached (still a bound; past the aim, the span is halved).
pub const MAX_PIECES: usize = 256;

/// A span's bound within this fraction above the largest `|g|` found at a point of it is the
/// span's distance to that much: its branch and bound stops there.
pub const CLOSE: f64 = 0.125;

/// A span past the aim whose bound is at most this many widths of its point enclosures is at
/// the rounding of the evaluation: no fit is proved closer.
pub const FLOOR_UNITS: f64 = 4.0;

/// The most the weight of the surface a curve is the uv on may change over a span the search
/// starts from, either way, as a factor ([`CurveFn::weight`]). Where a net's parameter runs out
/// a length `g` ahead the uv goes as `1 / g`, and the weight as `1 / g^p` at degree `p`: the
/// spans shorten in step with `g`, and only where the weight does change so. A plain quarter arc's weight changes by at most 1.18, and a ball's
/// both ways by 1.38: no span is cut there, beside a pole or not.
pub const WEIGHT_RATIO: f64 = 16.0;

/// What a curve is known to be over a piece ([`CurveFn::joined`]), the least first.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Joined {
    /// The point itself may jump inside the piece.
    Broken,
    /// Continuous: the first derivative may jump.
    Kinked,
    /// Once continuously differentiable, the second derivative bounded.
    Smooth,
}

/// A curve a fit can follow: `D` coordinates of one parameter, evaluated over any scalar with
/// sine and cosine ([`Trig`]): `f64` for samples, [`Ivl`] for enclosures at points, [`Jet2`]
/// for the enclosures of the value and its first two derivatives over a piece.
pub trait CurveFn<const D: usize> {
    /// The parameter range: the fit has the same.
    fn domain(&self) -> Extent1d;

    /// Parameters where the curve may fail to be twice differentiable, in increasing order
    /// (repeats allowed): no piece of the certificate's search crosses one. Empty for a curve
    /// smooth over its domain. A place not known to the bit is named by [`CurveFn::joined`].
    fn breaks(&self) -> &[f64];

    /// `C(t)`; over an interval (or a jet), an enclosure over it.
    fn eval<T: Trig>(&self, t: T) -> [T; D];

    /// `C(t)` and its first two derivatives over `[a, b]`, between two neighbouring breaks, where
    /// the curve has a closer enclosure of them than [`CurveFn::eval`] of a [`Jet2`] gives: a
    /// Taylor form about the piece's middle, say, whose excess falls as the piece is halved.
    /// `None`: they are read by `eval`.
    fn jet(&self, _a: f64, _b: f64) -> Option<[Jet2; D]> {
        None
    }

    /// What the curve is known to be strictly inside `[a, b]`, between two neighbouring breaks.
    /// Anything but [`Joined::Smooth`] is bounded without its second derivative (row PF7538), and
    /// [`CurveFn::eval`] and [`CurveFn::jet`] over the piece enclose the value and the first
    /// derivative on both sides of every join in it. A wrapper of another source passes its
    /// answer on.
    fn joined(&self, _a: f64, _b: f64) -> Joined {
        Joined::Smooth
    }

    /// The curve as a B-spline, when it is one, for FT1's Bezier-hull bound.
    fn as_nurbs(&self) -> Option<&NurbsCurve<D>> {
        None
    }

    /// The range each coordinate is known to keep to, where the fit must keep to it too: each
    /// round's control points are held to it, and so is the whole fit (it lies in their hull).
    /// The round is certified as held. The curve lies there, so what is held back is the fit's
    /// own error, which falls as the spans are halved.
    fn keeps_to(&self) -> [Option<Extent1d>; D] {
        [None; D]
    }

    /// The weight at `C(t)` of the surface the curve is the uv on, above zero: the
    /// search starts from spans over which the weight changes by no more than [`WEIGHT_RATIO`].
    /// Where a net's parameter runs out the uv runs off and the weight changes without bound; one
    /// span's fit swings the other way, past where the weights vanish: the point there is at
    /// infinity, and halving where the fit misses most stays about it and never comes to the end. `None` where there is no weight: the search
    /// starts from one span.
    fn weight(&self, _t: f64) -> Option<f64> {
        None
    }

    /// Where the curve's `p`-th derivative, or a lower one, may jump, `p` the fit's degree, in
    /// increasing order: where a span past the aim is cut ([`cuts`]). A halving meets such a place
    /// only by ever shorter spans about it. [`fit_within_by`] does not count the knots a fit
    /// has at them in its cap. Asked for only by a search that has halved 64 times. Empty: every
    /// span is halved at its middle.
    fn joints(&self) -> &[Joint] {
        &[]
    }
}

/// A parameter at which a source is less smooth than a fit's own span ([`CurveFn::joints`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Joint {
    /// The parameter.
    pub at: f64,
    /// How many times a fit cut there repeats its knot, from one to `p - 1`: twice where the
    /// source is `C^(p-2)`, so that the fit need not halve towards it. Any other number is
    /// refused ([`FitError::Joint`]; on degree 1, once).
    pub times: usize,
}

impl<const D: usize> CurveFn<D> for NurbsCurve<D> {
    fn domain(&self) -> Extent1d {
        Self::domain(self)
    }

    fn breaks(&self) -> &[f64] {
        self.knots()
    }

    fn eval<T: Trig>(&self, t: T) -> [T; D] {
        self.point_over(t, Approach::Above)
    }

    fn as_nurbs(&self) -> Option<&NurbsCurve<D>> {
        Some(self)
    }
}

/// What a fit is asked for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FitAim<const D: usize> {
    /// The distance from the source, at the same parameter, every span is to be within: in the
    /// source's units.
    pub within: f64,
    /// The fit's degree, `1..=MAX_DEGREE`.
    pub degree: usize,
    /// The direction the fit leaves its start along, if held (any finite length; degree 2 up).
    pub start: Option<[f64; D]>,
    /// The direction the fit reaches its end along, if held.
    pub end: Option<[f64; D]>,
}

/// A span of the fit and its certified bound.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpanBound {
    /// The span, between two breaks of the fit.
    pub span: Extent1d,
    /// A bound of `|source(t) - fit(t)|` for every `t` of the span, every rounding included.
    pub bound: f64,
    /// How it was proved: [`Method::Bernstein`] for FT1's hull, [`Method::Interval`] for the
    /// branch and bound.
    pub method: Method,
}

/// A held end of the fit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Held {
    /// How far the end's leg runs along the direction: positive when the fit leaves (or
    /// reaches) the end along it.
    pub reach: f64,
    /// The angle, in radians, between the leg as it is stored (each coordinate of the inner
    /// control point rounded once) and the direction: next to nothing on a leg many roundings
    /// long, as much as the direction is lost on a leg a few roundings long. `pi` for a leg of
    /// no length.
    pub turn: f64,
}

/// Why the search stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Ended {
    /// Every span within the aim and every reach positive.
    Within,
    /// The next fit would need more control points than the search may take
    /// ([`MAX_CONTROL_POINTS`], or the caller's fewer).
    Cap,
    /// No fit can be proved within the aim: the aim is under the rounding of the source's own
    /// certificate.
    Floor,
    /// A middle or a sample had no floating-point room inside its span.
    NoRoom,
}

impl core::fmt::Display for Ended {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::Within => "every span is within the aim",
            Self::Cap => "the next fit would need more control points than the cap",
            Self::Floor => "no fit can be proved within the aim",
            Self::NoRoom => "a middle or a sample had no floating-point room inside its span",
        })
    }
}

/// A fit and its certificate ([`fit_within`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Fitted<const D: usize> {
    /// The last fit made: clamped, of the aim's degree, on the source's domain, its interior
    /// knots simple.
    pub curve: NurbsCurve<D>,
    /// Every span's bound, in order.
    pub spans: Vec<SpanBound>,
    /// The largest of the spans' bounds.
    pub bound: f64,
    /// How many fits were made.
    pub fits: usize,
    /// The start, where its direction was held.
    pub start: Option<Held>,
    /// The end, where its direction was held.
    pub end: Option<Held>,
    /// Why the search stopped.
    pub ended: Ended,
    /// `None` where every span's bound is certified; under [`Proofs::Defer`]
    /// ([`fit_within_under`]) `Basis::Deferred` owing [`Owed::FitWithin`](scx_num::cert::Owed::FitWithin): the spans' bounds
    /// are then the sampled estimates of the module docs, not bounds, and their `method` is
    /// not read.
    pub deferred: Option<Basis>,
}

/// `source` refitted as a clamped spline of the aim's degree on the same domain, through the
/// source's end points, along the aim's end directions where held, with the fewest spans the
/// halving search of the module docs finds within the aim of the source at every parameter.
///
/// The result is always the last fit made, with its spans' certified bounds and why the search
/// stopped: [`Ended::Within`] unless it reached [`MAX_CONTROL_POINTS`], the aim is under the
/// certificate's floor, or a span has no floating-point room.
///
/// # Errors
///
/// [`FitError::Aim`], [`FitError::Degree`], [`FitError::Directions`], [`FitError::Direction`]
/// for the aim; [`FitError::StartAgainst`], [`FitError::EndAgainst`] for a direction against
/// the source's tangent at its end; [`FitError::Domain`] for a domain not finite or too short
/// to sample; [`FitError::SourceNotFinite`]; those of the fit ([`least_squares_along`]) and of
/// the B-spline certificate ([`FitError::Deviation`]); [`FitError::Exhausted`] and
/// [`FitError::Stopped`] (one unit of the budget per evaluation of the source).
pub fn fit_within<const D: usize>(
    source: &impl CurveFn<D>,
    aim: &FitAim<D>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<D>, FitError> {
    search(source, aim, MAX_CONTROL_POINTS, budget, stop)
}

/// [`fit_within`] under the caller's `proofs`: under [`Proofs::Prove`] that search, bit for
/// bit; under [`Proofs::Defer`] the same search with each span's certificate replaced by its
/// sampled estimate (module docs, "Under `Proofs::Defer`"), the fit returned marked
/// [`Fitted::deferred`]. A caller passes `Defer` only where the fit's bound is recorded and
/// decides nothing the bound would not (research 99 §3, row PF2480).
///
/// # Errors
///
/// As [`fit_within`].
pub fn fit_within_under<const D: usize>(
    source: &impl CurveFn<D>,
    aim: &FitAim<D>,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<D>, FitError> {
    let polynomial = source.as_nurbs().is_some_and(|c| !c.is_rational());
    // The one branch point of the site (research 105 §3.2): FT1's hull reads a polynomial
    // source's control points once, cheaper than the estimate's evaluations, so a polynomial
    // source takes the Prove arm under every mode (the gate, chosen up front).
    let est = proofs.fork_bound_when(
        BoundSite::FitWithin,
        &mut (budget, stop),
        (source, aim),
        |_, _| Ok(!polynomial),
        |run, (source, aim)| search(source, aim, MAX_CONTROL_POINTS, run.0, run.1),
        |run, lic, (source, aim)| sampled::search(lic, source, aim, run.0, run.1),
    )?;
    let (mut fitted, stamp) = est.into_parts();
    fitted.deferred = stamp.into_basis();
    Ok(fitted)
}

/// The sampled arm of [`BoundSite::FitWithin`]: the pin's sampled span estimate
/// (`solidcore::nurbs::b_spline_curve::p2::offset_curve_approximation`, module docs, "Under
/// `Proofs::Defer`"). Every function takes the fork's licence (research 105 §3.1, R4).
mod sampled {
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::{Licence, Unproved};

    use super::{
        Cap, CurveFn, FitAim, FitError, Fitted, MAX_CONTROL_POINTS, Plug, Seen, Work, search_by,
    };

    /// [`super::search`] with each span's certificate replaced by its sampled estimate.
    pub(super) fn search<const D: usize>(
        lic: &Licence<'_>,
        source: &impl CurveFn<D>,
        aim: &FitAim<D>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Unproved<Fitted<D>>, FitError> {
        let mut seen = Seen {
            source,
            p: aim.degree,
        };
        let plug = Plug::Estimate(&mut seen);
        search_by(
            source,
            aim,
            Cap::All(MAX_CONTROL_POINTS),
            Work::Verdict,
            plug,
            budget,
            stop,
        )
        .map(|fitted| lic.unproved(fitted))
    }
}

/// [`fit_within`] capped at `most` control points (at most [`MAX_CONTROL_POINTS`]): the same
/// search, ending [`Ended::Cap`] where the next fit would need more (the pin's `refit_within`
/// with its `most`, which the cusp heal passes as 128). Its fits are [`fit_within`]'s first
/// ones, so a search this ends [`Ended::Within`] is that one's, bit for bit.
///
/// # Errors
///
/// As [`fit_within`], and [`FitError::TooFewControlPoints`] for a `most` under the first
/// fit's.
pub fn fit_within_most<const D: usize>(
    source: &impl CurveFn<D>,
    aim: &FitAim<D>,
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<D>, FitError> {
    search(source, aim, most.min(MAX_CONTROL_POINTS), budget, stop)
}

/// A caller's certificate of a fit's spans, in its own distance, in place of the
/// same-parameter distance from the source: a pcurve fitted in uv and accepted by its gap in
/// 3D (FT5). [`fit_within_by`] samples the source to seed each fit, as [`fit_within`] does,
/// and asks this for every span's bound.
pub trait SpanCertificate<const D: usize> {
    /// The certificate's errors; the fit's own causes convert into them.
    type Error: From<FitError>;

    /// A bound, every rounding counted, for each of `spans` of `fit` in order (the spans
    /// cover its domain, between its breaks). `within` is the aim: a certificate may stop
    /// refining a span once its bound is decided against it, so a bound past the aim may
    /// depend on it (a looser aim's knots are then not always among a tighter one's).
    ///
    /// # Errors
    ///
    /// The certificate's own; the search returns them as they are.
    fn certify(
        &mut self,
        fit: &NurbsCurve<D>,
        spans: &[Extent1d],
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Certified>, Self::Error>;

    /// How soon each span of the round last certified is to be halved, the largest first, where
    /// that round was turned down for a rule of the certificate's own and not for a distance:
    /// numbers for ranking only, no distance and no bound, so never a [`Certified::lower`].
    /// One a span, not negative. Read only of a round with an infinite bound; `None`, as by
    /// default: the spans rank by what they are known to reach.
    fn priorities(&mut self) -> Option<Vec<f64>> {
        None
    }
}

/// One span's bound from a [`SpanCertificate`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Certified {
    /// A bound of the caller's distance over the span, every rounding included; not negative.
    pub bound: f64,
    /// A distance the span is known to reach, at most `bound` (zero when not known). Once
    /// any span of a fit is known past the aim, or not proved within it, the fit is not the
    /// last, so a certificate may leave the bounds of that round loose or infinite: where any
    /// span is known past or any bound is infinite, the search ranks the spans not proved
    /// within the aim by this and halves the one known furthest.
    pub lower: f64,
    /// How it was proved.
    pub method: Method,
    /// No fit can be proved closer on this span (the certificate's pieces cannot be cut finer
    /// in floating point): a search that would halve it stops ([`Ended::Floor`]).
    pub floor: bool,
}

/// [`fit_within`] with every span certified by `certificate`, in its distance, and `aim.within`
/// in that distance's units: the same search, the same samples of `source` seeding each fit,
/// the same [`MAX_CONTROL_POINTS`] cap and [`Ended`] causes. The cap does not count the knots the
/// fit has at joints of the source ([`CurveFn::joints`]), each as many times as it is there: a
/// curve that needs more of its own knots than the cap is fitted on them, and a joint the fit does
/// not use allows nothing.
///
/// # Errors
///
/// As [`fit_within`] (converted into the certificate's error), and the certificate's own.
pub fn fit_within_by<const D: usize, C: SpanCertificate<D>>(
    source: &impl CurveFn<D>,
    aim: &FitAim<D>,
    certificate: &mut C,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<D>, C::Error> {
    let cap = Cap::BesidesJoints(MAX_CONTROL_POINTS);
    let plug = Plug::Caller(certificate);
    search_by(source, aim, cap, Work::Verdict, plug, budget, stop)
}

/// [`fit_within_by`] capped at `most` control points (at most [`MAX_CONTROL_POINTS`]): the
/// same search, ending [`Ended::Cap`] where the next fit would need more, its knots at joints
/// counted like any other. Its fits are [`fit_within_by`]'s first ones, so a search this ends [`Ended::Within`] is that one's,
/// bit for bit; with `most` the degree plus one, it is the first round alone.
///
/// # Errors
///
/// As [`fit_within_by`], and [`FitError::TooFewControlPoints`] for a `most` under the first
/// fit's.
pub fn fit_within_most_by<const D: usize, C: SpanCertificate<D>>(
    source: &impl CurveFn<D>,
    aim: &FitAim<D>,
    most: usize,
    certificate: &mut C,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<D>, C::Error> {
    search_by(
        source,
        aim,
        Cap::All(most.min(MAX_CONTROL_POINTS)),
        Work::Verdict,
        Plug::Caller(certificate),
        budget,
        stop,
    )
}

/// A span's sampled estimate under [`Proofs::Defer`] (module docs, "Under `Proofs::Defer`"):
/// twice the largest `|F(t) - C(t)|` seen at the middles between the fit's own samples, the
/// `2 (p + 1) + 1` steps of [`samples`] in each span. The largest seen is its lower bound
/// (a distance the span reaches, up to the evaluations' rounding). Not a bound: nothing
/// between the middles is read.
struct Seen<'a, S> {
    source: &'a S,
    p: usize,
}

impl<S: CurveFn<D>, const D: usize> SpanCertificate<D> for Seen<'_, S> {
    type Error = FitError;

    fn certify(
        &mut self,
        fit: &NurbsCurve<D>,
        spans: &[Extent1d],
        _: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        let steps = 2 * (self.p + 1) + 1;
        let mut out = Vec::with_capacity(spans.len());
        for span in spans {
            stop.check()?;
            budget.charge(steps as u64)?;
            let (a, b) = (span.min(), span.max());
            let mut seen = 0.0_f64;
            for i in 0..steps {
                let s = (i as f64 + 0.5) / steps as f64;
                let t = a * (1.0 - s) + b * s;
                let f = self.source.eval(t);
                if !f.iter().all(|x| x.is_finite()) {
                    return Err(FitError::SourceNotFinite { t });
                }
                let c = fit.point(t, Approach::Above)?;
                let d = f
                    .iter()
                    .zip(c)
                    .fold(0.0_f64, |m, (x, y)| m + (x - y) * (x - y))
                    .sqrt();
                seen = seen.max(d);
            }
            out.push(Certified {
                bound: 2.0 * seen,
                lower: seen,
                method: Method::Interval,
                floor: false,
            });
        }
        Ok(out)
    }
}

/// The source's certificate: FT1's alone, FT1's then the branch and bound, or the branch and
/// bound alone.
enum Certify<'a, const D: usize> {
    Polynomial(&'a NurbsCurve<D>),
    Rational(&'a NurbsCurve<D>, Box<Homogeneous<D>>),
    General,
}

/// A rational source as the polynomials it is the quotient of: `F = N / w`, `N` the weighted
/// control points and `w` the weights on the same knots, so the branch and bound takes the jets
/// of each over a piece in Taylor form ([`fit_over`]) and divides them, not the basis form of
/// the quotient, whose excess would not fall as the spans are halved.
pub(super) struct Homogeneous<const D: usize> {
    numerator: NurbsCurve<D>,
    weight: NurbsCurve<1>,
}

impl<const D: usize> Homogeneous<D> {
    /// `None` for a curve with no weights.
    fn of(c: &NurbsCurve<D>) -> Result<Option<Self>, FitError> {
        let Some(weights) = c.weights() else {
            return Ok(None);
        };
        let numerator = c
            .points()
            .iter()
            .zip(weights)
            .map(|(p, &w)| p.map(|x| x * w))
            .collect();
        let numerator = NurbsCurve::new(c.knot_vector().clone(), numerator, None)?;
        let weight = weights.iter().map(|&w| [w]).collect();
        let weight = NurbsCurve::new(c.knot_vector().clone(), weight, None)?;
        Ok(Some(Self { numerator, weight }))
    }
}

/// The source as the branch and bound reads it: points by [`CurveFn::eval`], and jets over a
/// piece by the same unless it is a rational B-spline ([`Homogeneous`]).
pub(super) struct Source<'a, S, const D: usize> {
    pub(super) curve: &'a S,
    pub(super) homogeneous: Option<&'a Homogeneous<D>>,
    /// The source's enclosures already taken in this search, by their parameters' bits: the
    /// source is the same every round, so each is the same bits again.
    pub(super) memo: &'a mut Memo<D>,
}

/// [`Source`]'s enclosures taken so far. A hit is the very enclosure a recompute would give
/// (the source is a pure function of the parameters), so nothing the search decides moves.
pub(super) struct Memo<const D: usize> {
    over: HashMap<(u64, u64), [Jet2; D], FixedState>,
    at: HashMap<u64, [Ivl; D], FixedState>,
}

impl<const D: usize> Memo<D> {
    pub(super) fn new() -> Self {
        Self {
            over: HashMap::with_hasher(FixedState),
            at: HashMap::with_hasher(FixedState),
        }
    }
}

impl<S: CurveFn<D>, const D: usize> Source<'_, S, D> {
    pub(super) fn over(&mut self, a: f64, b: f64) -> [Jet2; D] {
        let key = (a.to_bits(), b.to_bits());
        if let Some(j) = self.memo.over.get(&key) {
            return *j;
        }
        let j = self.over_uncached(a, b);
        self.memo.over.insert(key, j);
        j
    }

    /// `C(t)` enclosed at the point `t`, memoised.
    pub(super) fn at(&mut self, t: f64) -> [Ivl; D] {
        let key = t.to_bits();
        if let Some(j) = self.memo.at.get(&key) {
            return *j;
        }
        let j = self.curve.eval(Ivl::from(t));
        self.memo.at.insert(key, j);
        j
    }

    fn over_uncached(&self, a: f64, b: f64) -> [Jet2; D] {
        match self.homogeneous {
            Some(h) => {
                let [w] = fit_over(&h.weight, a, b);
                fit_over(&h.numerator, a, b).map(|n| n / w)
            }
            None => (self.curve.jet(a, b))
                .unwrap_or_else(|| self.curve.eval(Jet2::variable(Ivl::new(a, b)))),
        }
    }
}

/// [`fit_within`] with at most `most` control points.
pub(super) fn search<const D: usize>(
    source: &impl CurveFn<D>,
    aim: &FitAim<D>,
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<D>, FitError> {
    let cap = Cap::All(most);
    search_by::<D, Unplugged>(source, aim, cap, Work::Verdict, Plug::None, budget, stop)
}

/// The most control points a search's fit may have.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Cap {
    /// All of them counted.
    All(usize),
    /// Not counting one for each knot the fit has at a joint of its source ([`Joint`]).
    BesidesJoints(usize),
}

impl Cap {
    /// Whether a fit of degree `p` on `breaks` stays within the cap.
    fn holds(self, breaks: &[f64], joints: &[Joint], p: usize) -> bool {
        let (mut all, mut at_joints) = (p.saturating_add(1), 0_usize);
        for (_, times) in inner_knots(breaks, joints) {
            all = all.saturating_add(times.unwrap_or(1));
            at_joints = at_joints.saturating_add(times.unwrap_or(0));
        }
        match self {
            Self::All(most) => all <= most,
            Self::BesidesJoints(most) => all.saturating_sub(at_joints) <= most,
        }
    }
}

/// The certificate's type when the search certifies by its own distance: never called.
pub(super) enum Unplugged {}

impl<const D: usize> SpanCertificate<D> for Unplugged {
    type Error = FitError;

    fn certify(
        &mut self,
        _: &NurbsCurve<D>,
        _: &[Extent1d],
        _: f64,
        _: &mut Budget,
        _: &Stop,
    ) -> Result<Vec<Certified>, FitError> {
        match *self {}
    }
}

/// How much of each round's certificate the search works out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Work {
    /// As much as the verdict needs ([`Round::verdict`]).
    Verdict,
    /// Every span's bound, every round: FT3's first build, which the tests hold the verdict's
    /// search to, bit for bit.
    #[cfg(test)]
    Every,
}

/// What certifies each span in place of the source's own certificate ([`search_by`]).
pub(super) enum Plug<'p, C> {
    /// The source's certificate (module docs).
    None,
    /// A caller's, in its own distance, which states its own floor.
    Caller(&'p mut C),
    /// The sampled estimate under [`Proofs::Defer`], with the source's floor.
    Estimate(&'p mut C),
}

impl<C> Plug<'_, C> {
    fn as_deref_mut(&mut self) -> Option<&mut C> {
        match self {
            Self::None => None,
            Self::Caller(c) | Self::Estimate(c) => Some(&mut **c),
        }
    }
}

/// [`search`], working out `work` of each round's certificate, each span certified by `plug`
/// where one is given (its distance, not the source's; every span, every round).
pub(super) fn search_by<const D: usize, C: SpanCertificate<D>>(
    source: &impl CurveFn<D>,
    aim: &FitAim<D>,
    cap: Cap,
    work: Work,
    mut plug: Plug<'_, C>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<D>, C::Error> {
    let within = aim.within;
    if !(within.is_finite() && within > 0.0) {
        return Err(FitError::Aim { within }.into());
    }
    let p = aim.degree;
    if p == 0 || p > MAX_DEGREE {
        return Err(FitError::Degree { degree: p }.into());
    }
    if (aim.start.is_some() || aim.end.is_some()) && p < 2 {
        return Err(FitError::Directions { degree: p }.into());
    }
    let start = aim.start.map(unit).transpose()?;
    let end = aim.end.map(unit).transpose()?;
    let domain = source.domain();
    let (lo, hi) = (domain.min(), domain.max());
    let short = FitError::Domain { lo, hi };
    if !(lo.is_finite() && hi.is_finite() && lo < hi) {
        return Err(short.into());
    }
    // A direction against the source's own tangent cannot be held: the reach would stay
    // negative however short the end span became. Unit against the tangent's value.
    let against = |d: Option<[f64; D]>, t: f64| {
        d.is_some_and(|d| {
            let jet = source.eval(Jet2::variable(Ivl::from(t)));
            let tangent = jet.map(|j| j.d1.mid());
            unit(tangent).is_ok_and(|u| dot(&u, &d) < 0.0)
        })
    };
    if against(start, lo) {
        return Err(FitError::StartAgainst.into());
    }
    if against(end, hi) {
        return Err(FitError::EndAgainst.into());
    }
    let (certify, floor) = match source.as_nurbs() {
        // A caller's certificate states its own floor, span by span.
        _ if matches!(plug, Plug::Caller(_)) => (Certify::General, None),
        Some(c) if c.is_rational() => match Homogeneous::of(c)? {
            Some(h) => (Certify::Rational(c, Box::new(h)), None),
            None => (
                Certify::Polynomial(c),
                Some(distance_floor(c).map_err(FitError::from)?),
            ),
        },
        Some(c) => (
            Certify::Polynomial(c),
            Some(distance_floor(c).map_err(FitError::from)?),
        ),
        None => (Certify::General, Some(rounding_floor(source, lo, hi))),
    };
    let mut cuts: Vec<f64> = source
        .breaks()
        .iter()
        .copied()
        .filter(|&b| lo < b && b < hi)
        .collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();

    // The source's joints, once the search comes to them.
    let mut joints: &[Joint] = &[];
    let (Cap::All(most) | Cap::BesidesJoints(most)) = cap;
    let both_on_quadratic = p == 2 && start.is_some() && end.is_some();
    let first_spans = if both_on_quadratic { 2 } else { 1 };
    if most < p + first_spans {
        return Err(FitError::TooFewControlPoints {
            count: most,
            needed: p + first_spans,
        }
        .into());
    }
    let mut breaks = if both_on_quadratic {
        vec![lo, middle(lo, hi).ok_or(short)?, hi]
    } else {
        vec![lo, hi]
    };
    breaks = weighed(source, &breaks, most.saturating_sub(p), budget, stop)?;
    let mut params = samples(&breaks, p).ok_or(short)?;
    let mut fits = 0_usize;
    let mut memo = Memo::new();
    // Each round's samples, by parameter: a halving moves only the halved span's samples
    // (each span's are its own ends' alone), so the rest are the last round's, bit for bit
    // (the source is a pure function of the parameters). Each sample is still charged.
    let mut sampled: HashMap<u64, [f64; D], FixedState> = HashMap::with_hasher(FixedState);
    loop {
        stop.check().map_err(FitError::from)?;
        let knots = KnotVector::new(p, knots_of(&breaks, joints, p)).map_err(FitError::from)?;
        budget.charge(params.len() as u64).map_err(FitError::from)?;
        let mut data = Vec::with_capacity(params.len());
        for &t in &params {
            let q = if let Some(q) = sampled.get(&t.to_bits()) {
                *q
            } else {
                let q = source.eval(t);
                if !q.iter().all(|x| x.is_finite()) {
                    return Err(FitError::SourceNotFinite { t }.into());
                }
                sampled.insert(t.to_bits(), q);
                q
            };
            data.push(q);
        }
        let fit = least_squares_along(&knots, &data, &params, start, end)?;
        let curve = fit.spline.into_curve().map_err(FitError::from)?;
        let curve = kept_to(curve, &source.keeps_to()).map_err(FitError::from)?;
        fits += 1;
        let points = curve.points();
        let held = |reach: Option<f64>, from: Option<&[f64; D]>, to: Option<&[f64; D]>, t| {
            reach.zip(t).map(|(reach, t)| Held {
                reach,
                turn: turn(from, to, t),
            })
        };
        let before_last = points.len().checked_sub(2).and_then(|i| points.get(i));
        let held_start = held(fit.start_reach, points.first(), points.get(1), start);
        let held_end = held(fit.end_reach, before_last, points.last(), end);
        let start_short = fit.start_reach.is_some_and(|r| !positive(r));
        let end_short = fit.end_reach.is_some_and(|r| !positive(r));
        let mut round = Round {
            certify: &certify,
            source,
            memo: &mut memo,
            curve: &curve,
            breaks: &breaks,
            cuts: &cuts,
            within,
            hull: None,
            bounds: None,
            whole: None,
        };
        // A caller's certificate of every span, taken whenever the verdict needs one.
        let mut certified = None;
        let mut reached = Vec::new();
        let verdict = if start_short {
            Verdict::halve(0)
        } else if end_short {
            Verdict::halve(breaks.len().saturating_sub(2))
        } else if let Some(plug) = plug.as_deref_mut() {
            let (spans, ranks) = plugged(plug, &curve, &breaks, within, budget, stop)?;
            let verdict = Verdict::of(&spans, &ranks, within);
            certified = Some(spans);
            reached = ranks;
            verdict
        } else if work == Work::Verdict {
            round.verdict(budget, stop)?
        } else {
            let (spans, ranks) = round.spans_and_ranks(budget, stop)?;
            Verdict::of(&spans, &ranks, within)
        };
        let next = if !start_short && !end_short && verdict.all_within {
            Err(Ended::Within)
        } else if floor.is_some_and(|f| f > within) || verdict.rounding {
            Err(Ended::Floor)
        } else {
            if fits == HALVED_ROUNDS {
                joints = checked(source.joints(), p)?;
            }
            let at = cuts_of(&breaks, joints, verdict.at, &reached, within);
            cut(&breaks, &at, joints, p, cap)
        };
        match next {
            Ok((next, u)) => {
                breaks = next;
                params = u;
            }
            Err(ended) => {
                let spans = match (certified, plug.as_deref_mut()) {
                    (Some(spans), _) => spans,
                    (None, Some(plug)) => plugged(plug, &curve, &breaks, within, budget, stop)?.0,
                    (None, None) => round.spans(budget, stop)?,
                };
                return Ok(Fitted {
                    bound: spans.iter().fold(0.0, |m: f64, s| m.max(s.bound)),
                    spans: spans.iter().map(Span::bound).collect(),
                    curve,
                    fits,
                    start: held_start,
                    end: held_end,
                    ended,
                    deferred: None,
                });
            }
        }
    }
}

/// `curve` with its control points held to `ranges` ([`CurveFn::keeps_to`]); itself, bit for
/// bit, where they lie there.
fn kept_to<const D: usize>(
    curve: NurbsCurve<D>,
    ranges: &[Option<Extent1d>; D],
) -> Result<NurbsCurve<D>, NurbsError> {
    let out = |x: f64, r: &Option<Extent1d>| r.is_some_and(|r| x < r.min() || x > r.max());
    if !curve
        .points()
        .iter()
        .any(|p| p.iter().zip(ranges).any(|(&x, r)| out(x, r)))
    {
        return Ok(curve);
    }
    let mut points = curve.points().to_vec();
    for p in &mut points {
        for (x, r) in p.iter_mut().zip(ranges) {
            if let Some(r) = r {
                *x = x.clamp(r.min(), r.max());
            }
        }
    }
    NurbsCurve::new(
        curve.knot_vector().clone(),
        points,
        curve.weights().map(<[f64]>::to_vec),
    )
}

/// `breaks` with every span over whose ends the source's weight differs by more than
/// [`WEIGHT_RATIO`] ([`CurveFn::weight`]) halved until none does, or there are `most` spans:
/// chosen from the curve before any fit, by the halvings the search itself makes. Each halving
/// is one unit of the budget.
// perf: the source's weight at each break, two for a fit whose span is not halved.
pub(super) fn weighed<S: CurveFn<D>, const D: usize>(
    source: &S,
    breaks: &[f64],
    most: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, FitError> {
    let at = |t: f64| (t, source.weight(t));
    let far = |a: Option<f64>, b: Option<f64>| {
        a.zip(b)
            .is_some_and(|(a, b)| a.max(b) > WEIGHT_RATIO * a.min(b))
    };
    let mut ahead: Vec<(f64, Option<f64>)> = breaks.iter().rev().map(|&t| at(t)).collect();
    let Some(mut last) = ahead.pop() else {
        return Ok(breaks.to_vec());
    };
    let mut out = vec![last.0];
    while let Some(&next) = ahead.last() {
        let room = out.len() + ahead.len() <= most;
        match middle(last.0, next.0) {
            Some(m) if room && far(last.1, next.1) => {
                stop.check()?;
                budget.charge(1)?;
                ahead.push(at(m));
            }
            _ => {
                out.push(next.0);
                last = next;
                ahead.pop();
            }
        }
    }
    Ok(out)
}

/// The rounds a search halves one span each before it cuts at its source's joints
/// ([`CurveFn::joints`]). Chosen, not derived: nearly every fit of an ordinary edge ends sooner
/// (none of the difftest corpora's sampled fits took 32), and so is the one it was before joints
/// were cut at, bit for bit. It costs a fit that needs its joints 64 rounds of at most 67
/// control points each.
const HALVED_ROUNDS: usize = 64;

/// The least share of a span a cut at a joint leaves on either side, `2^-10`. A joint nearer the
/// span's end, by a rounding perhaps where a halving came down beside it, would leave a span with
/// no room for its samples, and the search would end there: the span is halved until the joint
/// has its share.
const LEAST_SHARE: f64 = 1.0 / 1024.0;

/// How many times the distance of the worst span another span's may be under it and still be cut
/// in the same round ([`cuts_of`]): what one halving takes off a cubic's distance, `2^4`. A span
/// nearer the aim than that may only be pulled off by the worst ones about it.
const SAME_ROUND: f64 = 16.0;

/// Where a round cuts: the span `at` chosen by its verdict, at the joint nearest its middle where
/// it holds one ([`CurveFn::joints`]) and at its middle otherwise; and with it every other span
/// `reached` says is past the aim, by no less than a [`SAME_ROUND`]th of the worst, and that holds a
/// joint ([`LEAST_SHARE`] from its ends), at the joint nearest its middle. So a source of `n` joints is cut down to those the fit
/// needs in about `log2 n` rounds, however many it needs (row PF8096: 5,000 knots met one a round,
/// each round a refit of the whole, came to the cap after 4,093). A span between joints is
/// halved alone, as the pin does, for one beside a joint not yet cut at may be past the aim for
/// that joint alone. `None`: a span with no room for a cut.
fn cuts_of(
    breaks: &[f64],
    joints: &[Joint],
    at: usize,
    reached: &[f64],
    within: f64,
) -> Vec<(usize, Option<f64>)> {
    let ends = |j: usize| Some((*breaks.get(j)?, *breaks.get(j + 1)?));
    let joint = |j: usize| -> Option<f64> {
        let (a, b) = ends(j)?;
        let m = 0.5 * (a + b);
        let next = joints.partition_point(|k| k.at < m);
        let least = LEAST_SHARE * (b - a);
        let inside = |i: usize| {
            let at = joints.get(i).map(|k| k.at);
            at.filter(|&t| t - a > least && b - t > least)
        };
        match (next.checked_sub(1).and_then(inside), inside(next)) {
            (Some(x), Some(y)) => Some(if m - x <= y - m { x } else { y }),
            (x, y) => x.or(y),
        }
    };
    let chosen = joint(at).or_else(|| ends(at).and_then(|(a, b)| middle(a, b)));
    if joints.is_empty() {
        return vec![(at, chosen)];
    }
    let worst = reached.iter().copied().fold(0.0, f64::max);
    let least = within.max(worst / SAME_ROUND);
    let mut out: Vec<(usize, Option<f64>)> = reached
        .iter()
        .enumerate()
        .filter(|&(j, &d)| j != at && d > least)
        .filter_map(|(j, _)| Some((j, Some(joint(j)?))))
        .collect();
    out.push((at, chosen));
    out.sort_by_key(|c| c.0);
    out
}

/// The breaks with a cut in each span of `at` (in order; `None`: it has no room), and their
/// samples; or why the search ends there ([`Ended::NoRoom`], [`Ended::Cap`]).
fn cut(
    breaks: &[f64],
    at: &[(usize, Option<f64>)],
    joints: &[Joint],
    p: usize,
    cap: Cap,
) -> Result<(Vec<f64>, Vec<f64>), Ended> {
    let mut next = Vec::with_capacity(breaks.len() + at.len());
    let mut at = at.iter().peekable();
    for (j, w) in breaks.windows(2).enumerate() {
        next.extend(w.first());
        if let Some(&(_, place)) = at.next_if(|c| c.0 == j) {
            next.push(place.ok_or(Ended::NoRoom)?);
        }
    }
    next.extend(breaks.last());
    if !cap.holds(&next, joints, p) {
        return Err(Ended::Cap);
    }
    let u = samples(&next, p).ok_or(Ended::NoRoom)?;
    Ok((next, u))
}

/// What a round's certificate decides: the span to halve (the largest rank, the first of
/// equals; or the short end's), whether every span is within the aim, and whether the span
/// halved is at the evaluation's rounding ([`FLOOR_UNITS`]).
#[derive(Debug, Clone, Copy)]
struct Verdict {
    at: usize,
    all_within: bool,
    rounding: bool,
}

impl Verdict {
    /// Span `at` halved, not every span within the aim and that span not at the rounding: a
    /// held end's reach not positive (its span halved whatever the bounds), or a rational
    /// source's span shown past the aim ([`Round::verdict`]).
    const fn halve(at: usize) -> Self {
        Self {
            at,
            all_within: false,
            rounding: false,
        }
    }

    /// The verdict on every span's bound and rank, as FT3 first took it.
    fn of(spans: &[Span], ranks: &[f64], within: f64) -> Self {
        let mut at = 0;
        let mut largest = f64::NEG_INFINITY;
        for (j, &r) in ranks.iter().enumerate() {
            if r > largest {
                largest = r;
                at = j;
            }
        }
        Self {
            at,
            all_within: spans.iter().all(|s| s.bound <= within),
            rounding: spans
                .get(at)
                .is_some_and(|s| s.floor || s.bound <= FLOOR_UNITS * s.width),
        }
    }
}

/// A round's certificate, worked out only as far as its verdict needs: the search needs every
/// span's bound only for the fit it returns, and otherwise only which span has the largest
/// rank, whether it is within the aim, and its rounding. [`Round::spans`] gives every span's
/// bound to the bit as the certificate run on every span would; [`Round::verdict`] the same
/// verdict for less work.
struct Round<'a, S, const D: usize> {
    certify: &'a Certify<'a, D>,
    source: &'a S,
    memo: &'a mut Memo<D>,
    curve: &'a NurbsCurve<D>,
    breaks: &'a [f64],
    cuts: &'a [f64],
    within: f64,
    /// FT1's bound of every span (a B-spline source).
    hull: Option<Vec<Span>>,
    /// Every span's branch and bound, part way (any other source).
    bounds: Option<Vec<Bound>>,
    /// Every span's bound and the ranks, once worked out.
    whole: Option<(Vec<Span>, Vec<f64>)>,
}

/// The source as the branch and bound reads it, with the search's memo.
fn source_of<'b, S: CurveFn<D>, const D: usize>(
    curve: &'b S,
    certify: &'b Certify<'_, D>,
    memo: &'b mut Memo<D>,
) -> Source<'b, S, D> {
    Source {
        curve,
        memo,
        homogeneous: match certify {
            Certify::Rational(_, h) => Some(&**h),
            Certify::Polynomial(_) | Certify::General => None,
        },
    }
}

impl<S: CurveFn<D>, const D: usize> Round<'_, S, D> {
    /// FT1's bound of every span, for a B-spline source.
    fn hull(&mut self) -> Result<Vec<Span>, FitError> {
        if let Some(h) = &self.hull {
            return Ok(h.clone());
        }
        let (Certify::Polynomial(c) | Certify::Rational(c, _)) = self.certify else {
            return Err(FitError::Defect {
                why: "FT1's bound is taken of a B-spline source only",
            });
        };
        let h = by_hull(self.breaks, &distance_by_span(c, self.curve)?)?;
        self.hull = Some(h.clone());
        Ok(h)
    }

    /// Every span's branch and bound started, `|g|` at each break enclosed once for the two
    /// spans that share it.
    fn bounds(&mut self, budget: &mut Budget) -> Result<&mut Vec<Bound>, FitError> {
        if self.bounds.is_none() {
            let mut source = source_of(self.source, self.certify, &mut *self.memo);
            let mut gs = Vec::with_capacity(self.breaks.len());
            for &t in self.breaks {
                gs.push(at_point(&mut source, self.curve, t, budget)?);
            }
            let enough = Enough {
                within: self.within,
                known: f64::INFINITY,
                past: false,
            };
            let mut bounds = Vec::with_capacity(gs.len());
            for (w, g) in self.breaks.windows(2).zip(gs.windows(2)) {
                let (&[a, b], &[ga, gb]) = (w, g) else {
                    continue;
                };
                let span = Extent1d::new(a, b).ok_or(DEFECT_SPAN)?;
                bounds.push(Bound::start(
                    &mut source,
                    self.curve,
                    span,
                    (ga, gb),
                    self.cuts,
                    enough,
                    budget,
                )?);
            }
            self.bounds = Some(bounds);
        }
        self.bounds.as_mut().ok_or(FitError::Defect {
            why: "the bounds were just started",
        })
    }

    /// Every span's bound, as the certificate of the module docs gives it, and the ranks the
    /// search halves by (the bounds, but FT1's for a rational source); worked out once a round.
    fn spans_and_ranks(
        &mut self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Span>, Vec<f64>), FitError> {
        if let Some(w) = &self.whole {
            return Ok(w.clone());
        }
        let w = self.certificate(budget, stop)?;
        self.whole = Some(w.clone());
        Ok(w)
    }

    /// [`Round::spans_and_ranks`] worked out.
    fn certificate(
        &mut self,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(Vec<Span>, Vec<f64>), FitError> {
        match self.certify {
            Certify::Polynomial(_) => {
                let spans = self.hull()?;
                let ranks = spans.iter().map(|s| s.bound).collect();
                Ok((spans, ranks))
            }
            Certify::Rational(..) => {
                let mut spans = self.hull()?;
                let ranks: Vec<f64> = spans.iter().map(|s| s.bound).collect();
                // The spans past the aim by FT1, the closest first: the branch and bound tries
                // to bring each within, and the first it cannot ends the try, since the search
                // then goes on whatever the rest come to.
                let within = self.within;
                let mut past: Vec<(f64, usize)> = ranks
                    .iter()
                    .copied()
                    .zip(0..)
                    .filter(|&(r, _)| r > within)
                    .collect();
                past.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
                for (_, j) in past {
                    let Some(&s) = spans.get(j) else { continue };
                    let enough = Enough {
                        within,
                        known: s.bound,
                        past: true,
                    };
                    let b = branch_and_bound(
                        &mut source_of(self.source, self.certify, &mut *self.memo),
                        self.curve,
                        s.extent,
                        self.cuts,
                        enough,
                        budget,
                        stop,
                    )?;
                    let brought = b.bound <= within;
                    if b.bound < s.bound
                        && let Some(s) = spans.get_mut(j)
                    {
                        *s = b;
                    }
                    if !brought {
                        break;
                    }
                }
                Ok((spans, ranks))
            }
            Certify::General => {
                let curve = self.curve;
                let mut spans = Vec::new();
                // Taken out and put back so the source and the bounds are borrowed apart.
                let mut bounds = core::mem::take(self.bounds(budget)?);
                let mut source = source_of(self.source, self.certify, &mut *self.memo);
                for b in &mut bounds {
                    while !b.finished {
                        b.step(&mut source, curve, budget, stop)?;
                    }
                    spans.push(b.span());
                }
                self.bounds = Some(bounds);
                let ranks = spans.iter().map(|s| s.bound).collect();
                Ok((spans, ranks))
            }
        }
    }

    /// Every span's bound.
    fn spans(&mut self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Span>, FitError> {
        Ok(self.spans_and_ranks(budget, stop)?.0)
    }

    /// The verdict [`Verdict::of`] gives on [`Round::spans_and_ranks`], with less work.
    ///
    /// - A polynomial source: FT1's bound of every span, the whole certificate.
    /// - A rational source: the certificate in full. Trying the span of the largest rank first
    ///   (if it cannot be brought within the aim, the verdict is known) saved under 6% of the
    ///   work at 1e-6 and 1e-8 and cost 10% more at 1e-4, where the closest-first tries stop
    ///   sooner.
    /// - Any other source: the spans' branch and bounds are stepped in turn, always the one
    ///   whose bound so far is the largest (the first of equals), until that one has finished.
    ///   Its bound is then at least every other span's bound so far, which never rises, so it
    ///   is the largest span's final bound and the first of equals. The rest stay part way
    ///   until [`Round::spans`] finishes them for the fit returned.
    fn verdict(&mut self, budget: &mut Budget, stop: &Stop) -> Result<Verdict, FitError> {
        let within = self.within;
        match self.certify {
            Certify::Polynomial(_) | Certify::Rational(..) => {
                let (spans, ranks) = self.spans_and_ranks(budget, stop)?;
                Ok(Verdict::of(&spans, &ranks, within))
            }
            Certify::General => self.largest_bound(budget, stop),
        }
    }

    /// A general source's verdict: the span of the largest final bound by stepping the spans'
    /// branch and bounds, the largest so far first ([`Round::verdict`]).
    fn largest_bound(&mut self, budget: &mut Budget, stop: &Stop) -> Result<Verdict, FitError> {
        let within = self.within;
        let curve = self.curve;
        let mut bounds = core::mem::take(self.bounds(budget)?);
        // A bound so far that is not a number is no bound of what follows: then every span's
        // search is run in full, as the certificate does.
        if bounds.iter().any(|b| b.top().is_nan()) {
            self.bounds = Some(bounds);
            let (spans, ranks) = self.spans_and_ranks(budget, stop)?;
            return Ok(Verdict::of(&spans, &ranks, within));
        }
        let mut source = source_of(self.source, self.certify, &mut *self.memo);
        let mut order: BinaryHeap<Largest> = bounds
            .iter()
            .enumerate()
            .map(|(at, b)| Largest { top: b.top(), at })
            .collect();
        let verdict = loop {
            let Some(Largest { at, .. }) = order.pop() else {
                break Err(DEFECT_SPAN);
            };
            let Some(b) = bounds.get_mut(at) else {
                break Err(DEFECT_SPAN);
            };
            if b.finished {
                let s = b.span();
                break Ok(Verdict {
                    at,
                    all_within: s.bound <= within,
                    rounding: s.bound <= FLOOR_UNITS * s.width,
                });
            }
            if let Err(e) = b.step(&mut source, curve, budget, stop) {
                break Err(e);
            }
            order.push(Largest { top: b.top(), at });
        };
        self.bounds = Some(bounds);
        verdict
    }
}

/// A span's bound so far in [`Round::largest_bound`]'s order: the largest first, then the
/// first span. Never `NaN` (that search is not taken then), so `partial_cmp` is total here and,
/// as the certificate's `>`, takes `-0.0` and `0.0` as equal.
#[derive(Debug, Clone, Copy)]
struct Largest {
    top: f64,
    at: usize,
}

impl PartialEq for Largest {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

impl Eq for Largest {}

impl PartialOrd for Largest {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Largest {
    fn cmp(&self, o: &Self) -> Ordering {
        self.top
            .partial_cmp(&o.top)
            .unwrap_or(Ordering::Equal)
            .then_with(|| o.at.cmp(&self.at))
    }
}

const DEFECT_SPAN: FitError = FitError::Defect {
    why: "the breaks of the search increase strictly",
};

/// The spans of `curve` on `breaks`, each bound by the caller's certificate.
fn plugged<const D: usize, C: SpanCertificate<D>>(
    plug: &mut C,
    curve: &NurbsCurve<D>,
    breaks: &[f64],
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Span>, Vec<f64>), C::Error> {
    let mut extents = Vec::with_capacity(breaks.len());
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        extents.push(Extent1d::new(a, b).ok_or(DEFECT_SPAN)?);
    }
    let bounds = plug.certify(curve, &extents, within, budget, stop)?;
    if bounds.len() != extents.len()
        || bounds
            .iter()
            .any(|c| !(c.bound >= 0.0 && c.lower >= 0.0 && c.lower <= c.bound))
    {
        return Err(FitError::Defect {
            why: "a span certificate gives one bound a span, not negative, not below its lower bound",
        }
        .into());
    }
    // A span known past the aim makes the round not the last, and so does one not proved
    // within it, after which a certificate may leave the rest unproven (an infinite bound):
    // the spans not proved within the aim then rank by what they are known to reach. A span
    // proved within it is never halved in such a round, however far it is known to reach
    // (the pin's search halves the largest bound, and its bound is below every other's): a
    // curve off the surface reaches nearly the aim on the spans proved within it, and halving
    // them halves the same place to the rounding (PF1837, minutes of rounds).
    let past = bounds
        .iter()
        .any(|c| c.lower > within || c.bound == f64::INFINITY);
    let own = if bounds.iter().any(|c| c.bound == f64::INFINITY) {
        plug.priorities()
    } else {
        None
    };
    if own
        .as_ref()
        .is_some_and(|p| p.len() != bounds.len() || !p.iter().all(|&x| x >= 0.0))
    {
        return Err(FitError::Defect {
            why: "a span certificate gives one priority a span, not negative",
        }
        .into());
    }
    let ranks = bounds
        .iter()
        .enumerate()
        .map(|(i, c)| match (past, c.bound <= within) {
            (false, _) => c.bound,
            (true, true) => f64::NEG_INFINITY,
            (true, false) => own.as_ref().and_then(|p| p.get(i)).map_or(c.lower, |&x| x),
        })
        .collect();
    let spans = extents
        .into_iter()
        .zip(bounds)
        .map(|(extent, c)| Span {
            extent,
            bound: c.bound,
            method: c.method,
            width: 0.0,
            floor: c.floor,
        })
        .collect();
    Ok((spans, ranks))
}

/// A span's bound in the making: its certified bound, how it was proved, and the largest width
/// of the point enclosures the branch and bound took in it (zero for FT1's hull).
#[derive(Debug, Clone, Copy)]
struct Span {
    extent: Extent1d,
    bound: f64,
    method: Method,
    width: f64,
    /// A caller's certificate said no fit can be proved closer on this span.
    floor: bool,
}

impl Span {
    const fn bound(&self) -> SpanBound {
        SpanBound {
            span: self.extent,
            bound: self.bound,
            method: self.method,
        }
    }
}

/// Whether `x` is finite and positive.
fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

/// The angle between the leg from `from` to `to` and the unit direction `t`: the arc tangent of
/// the leg's part across `t` over its part along it, exact near zero. `pi` for a leg of no
/// length, not finite, or missing.
fn turn<const D: usize>(from: Option<&[f64; D]>, to: Option<&[f64; D]>, t: [f64; D]) -> f64 {
    let (Some(a), Some(b)) = (from, to) else {
        return core::f64::consts::PI;
    };
    let mut leg = *b;
    for (x, y) in leg.iter_mut().zip(a) {
        *x -= y;
    }
    let Ok(leg) = unit(leg) else {
        return core::f64::consts::PI;
    };
    let along = dot(&leg, &t);
    let mut across = leg;
    for (x, y) in across.iter_mut().zip(&t) {
        *x -= along * y;
    }
    scx_num::fmath::atan2(dot(&across, &across).sqrt(), along)
}

/// The middle of `[a, b]`, `None` when it is not strictly inside (no floating-point room).
fn middle(a: f64, b: f64) -> Option<f64> {
    let m = 0.5 * a + 0.5 * b;
    (a < m && m < b).then_some(m)
}

/// `joints`, where each is one a fit of degree `p` can be cut at ([`Joint`]).
fn checked(joints: &[Joint], p: usize) -> Result<&[Joint], FitError> {
    let most = p.saturating_sub(1).max(1);
    let mut before = f64::NEG_INFINITY;
    for (index, j) in joints.iter().enumerate() {
        if !(j.at.is_finite() && before < j.at && (1..=most).contains(&j.times)) {
            return Err(FitError::Joint { index });
        }
        before = j.at;
    }
    Ok(joints)
}

/// The breaks inside `breaks`' ends, in order, and how many times the knot of each is there where
/// it is one of `joints` (`None`: no joint, once).
fn inner_knots<'a>(
    breaks: &'a [f64],
    joints: &'a [Joint],
) -> impl Iterator<Item = (f64, Option<usize>)> + 'a {
    let mut joints = joints.iter().peekable();
    let inner = breaks.len().saturating_sub(2);
    breaks.iter().skip(1).take(inner).map(move |&t| {
        while joints.next_if(|j| j.at < t).is_some() {}
        (t, joints.next_if(|j| j.at == t).map(|j| j.times))
    })
}

/// The clamped knots of degree `p` on `breaks`: the first and last `p + 1` times each, every
/// interior break once, or as many times as the joint there says.
fn knots_of(breaks: &[f64], joints: &[Joint], p: usize) -> Vec<f64> {
    let mut knots = Vec::with_capacity(breaks.len() + 2 * p);
    if let (Some(&lo), Some(&hi)) = (breaks.first(), breaks.last()) {
        knots.extend(core::iter::repeat_n(lo, p + 1));
        for (t, times) in inner_knots(breaks, joints) {
            knots.extend(core::iter::repeat_n(t, times.unwrap_or(1)));
        }
        knots.extend(core::iter::repeat_n(hi, p + 1));
    }
    knots
}

/// The sample parameters on `breaks`: the first break, then in every span `2 (p + 1)`
/// parameters at even steps strictly inside it and its right break. `None` when a parameter is
/// not strictly between the one before it and its span's end, or for no span.
fn samples(breaks: &[f64], p: usize) -> Option<Vec<f64>> {
    let inside = 2 * (p + 1);
    let steps = (inside + 1) as f64;
    let &first = breaks.first()?;
    if breaks.len() < 2 {
        return None;
    }
    let mut u = Vec::with_capacity((breaks.len() - 1) * (inside + 1) + 1);
    u.push(first);
    let mut last = first;
    for w in breaks.windows(2) {
        let &[a, b] = w else { return None };
        for i in 1..=inside {
            let s = i as f64 / steps;
            let t = a * (1.0 - s) + b * s;
            if !(t > last && t < b) {
                return None;
            }
            u.push(t);
            last = t;
        }
        u.push(b);
        last = b;
    }
    Some(u)
}

/// The largest of FT1's common-span bounds inside each span of the fit on `breaks`, in order.
/// The common spans are cut at every break of the fit, so each lies in one span of it.
fn by_hull(breaks: &[f64], by_span: &[SpanDistance]) -> Result<Vec<Span>, FitError> {
    const NESTED: FitError = FitError::Defect {
        why: "the certificate cuts at every break of the fit, so its spans nest in them",
    };
    let mut rest = by_span.iter().peekable();
    let mut out = Vec::with_capacity(breaks.len());
    for w in breaks.windows(2) {
        let &[a, b] = w else { continue };
        let mut largest: Option<f64> = None;
        while let Some(s) = rest.next_if(|s| s.from >= a && s.to <= b) {
            largest = Some(largest.map_or(s.bound, |m| m.max(s.bound)));
        }
        out.push(Span {
            extent: Extent1d::new(a, b).ok_or(DEFECT_SPAN)?,
            bound: largest.ok_or(NESTED)?,
            method: Method::Bernstein,
            width: 0.0,
            floor: false,
        });
    }
    if rest.next().is_some() {
        return Err(NESTED);
    }
    Ok(out)
}

/// A piece of the branch and bound: its ends, `|g|` enclosed at each, and its bound.
#[derive(Debug, Clone, Copy)]
struct Piece {
    a: f64,
    b: f64,
    ga: Ivl,
    gb: Ivl,
    upper: f64,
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

/// The largest bound first, then the lowest start: a total order, so the search is the same
/// on every run.
impl Ord for Piece {
    fn cmp(&self, o: &Self) -> Ordering {
        self.upper
            .total_cmp(&o.upper)
            .then_with(|| o.a.total_cmp(&self.a))
    }
}

/// `|F(t) - C(t)|` enclosed at the point `t`.
fn at_point<S: CurveFn<D>, const D: usize>(
    source: &mut Source<'_, S, D>,
    fit: &NurbsCurve<D>,
    t: f64,
    budget: &mut Budget,
) -> Result<Ivl, FitError> {
    budget.charge(1)?;
    let f = source.at(t);
    let t = Ivl::from(t);
    let c = fit.point_over(t, Approach::Above);
    let mut g = f;
    for (x, y) in g.iter_mut().zip(c) {
        *x = *x - y;
    }
    Ok(norm(g))
}

/// Half the widest of the source's enclosures at the domain's ends: no fit's branch and bound
/// comes under it. The ends are breaks of every fit, the bound is at least the upper end of
/// `|g|` enclosed there, and `g = F - C` is at least as wide as `F` in every coordinate, so
/// its upper end is at least half that width whatever the fit.
fn rounding_floor<const D: usize>(source: &impl CurveFn<D>, lo: f64, hi: f64) -> f64 {
    [lo, hi].iter().fold(0.0_f64, |m, &t| {
        source
            .eval(Ivl::from(t))
            .iter()
            .fold(m, |m, x| m.max(0.5 * (x.hi - x.lo)))
    })
}

/// A bound of `|F - C|` over `[a, b]` from the jets of both over it and `|g|` at its ends, as far
/// as the source is known to be smooth there ([`CurveFn::joined`]).
fn over_piece<S: CurveFn<D>, const D: usize>(
    source: &mut Source<'_, S, D>,
    fit: &NurbsCurve<D>,
    (a, b): (f64, f64),
    ends: (Ivl, Ivl),
    budget: &mut Budget,
) -> Result<f64, FitError> {
    budget.charge(1)?;
    let f = source.over(a, b);
    let c = fit_over(fit, a, b);
    let mut g = f;
    for (x, y) in g.iter_mut().zip(c) {
        *x = *x - y;
    }
    let h = (Ivl::from(b) - Ivl::from(a)).hi;
    Ok(match source.curve.joined(a, b) {
        Joined::Smooth => vector_bound(g, ends, h),
        Joined::Kinked => vector_bound_lipschitz(g, ends, h),
        Joined::Broken => {
            let n = norm(g.map(|x| x.f)).mag();
            if n.is_nan() { f64::INFINITY } else { n }
        }
    })
}

/// The jets of the fit over `[a, b]`, a piece inside one of its spans, in its Taylor form about
/// the piece's middle `m`: `C(m + s) = sum_k C^(k)(m) s^k / k!`, exact on one polynomial span,
/// each `C^(k)(m)` enclosed at the point. The basis form ([`NurbsCurve::point_over`]) sums the
/// absolute control points times the basis functions' jets, so over a piece of width `w` in a
/// span of width `h` its second derivative is about `|P| w / h^3` too wide, and the chord
/// bound's excess, about `|P| (w / h)^3`, would not fall as the search halves spans; in the
/// Taylor form the excess is about `w^3 |C'''|`, the curve's own. Degrees above
/// [`TAYLOR_DEGREE`] keep the basis form.
fn fit_over<const D: usize>(fit: &NurbsCurve<D>, a: f64, b: f64) -> [Jet2; D] {
    match fit.degree() {
        0..=3 => taylor::<D, 3>(fit, a, b),
        4..=7 => taylor::<D, 7>(fit, a, b),
        8..=TAYLOR_DEGREE => taylor::<D, TAYLOR_DEGREE>(fit, a, b),
        _ => None,
    }
    .unwrap_or_else(|| fit.point_over(Jet2::variable(Ivl::new(a, b)), Approach::Above))
}

/// The highest degree [`fit_over`] puts in Taylor form: the basis derivatives' integer factor
/// `p! / (p - k)!` is an exact `f64` to here (`18! < 2^53`); past it the factor is enclosed,
/// not exact, and the basis form is kept.
const TAYLOR_DEGREE: usize = 18;

/// [`fit_over`]'s Taylor form, `K` at least the degree; `None` when the middle is not finite.
fn taylor<const D: usize, const K: usize>(
    fit: &NurbsCurve<D>,
    a: f64,
    b: f64,
) -> Option<[Jet2; D]> {
    let m = a + 0.5 * (b - a);
    if !m.is_finite() {
        return None;
    }
    let (c0, ck) = fit.jet_over::<Ivl, K>(Ivl::from(m), Approach::Above);
    let s = Jet2::variable(Ivl::new(a, b)) - Jet2::lift_ivl(Ivl::from(m));
    let p = fit.degree().min(K);
    let mut out = [Jet2::lift_ivl(Ivl::from(0.0)); D];
    for (x, o) in out.iter_mut().enumerate() {
        // Horner's rule: acc = D_p, then acc = D_(k-1) + (s / k) acc for k = p, ..., 1.
        let mut acc = Jet2::lift_ivl(*ck.get(p.checked_sub(1)?)?.get(x)?);
        for k in (1..=p).rev() {
            let below = if k == 1 {
                *c0.get(x)?
            } else {
                *ck.get(k - 2)?.get(x)?
            };
            let k = f64::from(u8::try_from(k).ok()?);
            acc = Jet2::lift_ivl(below) + s * acc / Jet2::lift_ivl(Ivl::from(k));
        }
        *o = acc;
    }
    Some(out)
}

/// When [`branch_and_bound`] may stop short of its cap: its bound within the aim; a bound
/// already `known` (FT1's) no more than [`CLOSE`] past the largest `|g|` it has found at a
/// point, which no bound can come under; or, when `past` (a rational source, where it only
/// tries to end the search), that `|g|` past the aim. Only the last depends on the aim past
/// it, and a rational source's search is ranked by FT1's bound alone, so the knots still nest.
#[derive(Debug, Clone, Copy)]
struct Enough {
    within: f64,
    known: f64,
    past: bool,
}

/// SU6's branch and bound on `|F - C|` over the span, cut first at the source's breaks inside
/// it (module docs), run to its end.
fn branch_and_bound<S: CurveFn<D>, const D: usize>(
    source: &mut Source<'_, S, D>,
    fit: &NurbsCurve<D>,
    span: Extent1d,
    cuts: &[f64],
    enough: Enough,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Span, FitError> {
    let ends = (
        at_point(source, fit, span.min(), budget)?,
        at_point(source, fit, span.max(), budget)?,
    );
    Bound::start(source, fit, span, ends, cuts, enough, budget)?.finish(source, fit, budget, stop)
}

/// A span's branch and bound part way: its pieces, the largest `|g|` and the widest enclosure
/// found at a point, and whether it has reached its end. Its bound so far ([`Bound::top`])
/// never rises as it goes on, and every step is the same whenever it is taken, so a search
/// that only needs to know which span has the largest bound can stop each span's early (the
/// rest at most the largest finished one) and finish it later to the same bits.
struct Bound {
    span: Extent1d,
    enough: Enough,
    heap: BinaryHeap<Piece>,
    largest: f64,
    width: f64,
    pieces: usize,
    finished: bool,
}

impl Bound {
    /// The span's first pieces: cut at the source's breaks inside it, `|g|` at its ends given
    /// (`ends`) and enclosed at every cut.
    fn start<S: CurveFn<D>, const D: usize>(
        source: &mut Source<'_, S, D>,
        fit: &NurbsCurve<D>,
        span: Extent1d,
        ends: (Ivl, Ivl),
        cuts: &[f64],
        enough: Enough,
        budget: &mut Budget,
    ) -> Result<Self, FitError> {
        let (lo, hi) = (span.min(), span.max());
        let mut ts = vec![lo];
        ts.extend(cuts.iter().copied().filter(|&c| lo < c && c < hi));
        ts.push(hi);
        let mut gs = Vec::with_capacity(ts.len());
        gs.push(ends.0);
        for &t in ts.iter().skip(1).take(ts.len() - 2) {
            gs.push(at_point(source, fit, t, budget)?);
        }
        gs.push(ends.1);
        let largest = gs.iter().fold(0.0_f64, |m, g| m.max(g.mag()));
        let width = gs.iter().fold(0.0_f64, |m, g| m.max(g.hi - g.lo));
        let mut heap = BinaryHeap::with_capacity(2 * MAX_PIECES);
        for (t, g) in ts.windows(2).zip(gs.windows(2)) {
            let (&[a, b], &[ga, gb]) = (t, g) else {
                continue;
            };
            let upper = over_piece(source, fit, (a, b), (ga, gb), budget)?;
            heap.push(Piece {
                a,
                b,
                ga,
                gb,
                upper,
            });
        }
        let pieces = heap.len();
        Ok(Self {
            span,
            enough,
            heap,
            largest,
            width,
            pieces,
            finished: false,
        })
    }

    /// The bound so far: the largest piece's.
    fn top(&self) -> f64 {
        self.heap.peek().map_or(f64::INFINITY, |p| p.upper)
    }

    /// One step: the largest piece halved, or the search marked finished when it is enough
    /// ([`Enough`]), at [`MAX_PIECES`], or the piece has no floating-point room.
    fn step<S: CurveFn<D>, const D: usize>(
        &mut self,
        source: &mut Source<'_, S, D>,
        fit: &NurbsCurve<D>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), FitError> {
        if self.finished {
            return Ok(());
        }
        let Enough {
            within,
            known,
            past,
        } = self.enough;
        let Some(&top) = self.heap.peek() else {
            return Err(FitError::Defect {
                why: "a span has at least one piece",
            });
        };
        let close = (1.0 + CLOSE) * self.largest;
        let shown_past = past && self.largest > within;
        if top.upper <= within
            || top.upper <= close
            || known <= close
            || shown_past
            || self.pieces >= MAX_PIECES
        {
            self.finished = true;
            return Ok(());
        }
        stop.check()?;
        let Some(m) = middle(top.a, top.b) else {
            self.finished = true;
            return Ok(());
        };
        self.heap.pop();
        let gm = at_point(source, fit, m, budget)?;
        self.largest = self.largest.max(gm.mag());
        self.width = self.width.max(gm.hi - gm.lo);
        let left = over_piece(source, fit, (top.a, m), (top.ga, gm), budget)?;
        let right = over_piece(source, fit, (m, top.b), (gm, top.gb), budget)?;
        self.heap.push(Piece {
            b: m,
            gb: gm,
            upper: left.min(top.upper),
            ..top
        });
        self.heap.push(Piece {
            a: m,
            ga: gm,
            upper: right.min(top.upper),
            ..top
        });
        self.pieces += 1;
        Ok(())
    }

    /// The search run to its end, and the span's bound.
    fn finish<S: CurveFn<D>, const D: usize>(
        mut self,
        source: &mut Source<'_, S, D>,
        fit: &NurbsCurve<D>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Span, FitError> {
        while !self.finished {
            self.step(source, fit, budget, stop)?;
        }
        Ok(self.span())
    }

    /// The span's bound as it stands.
    fn span(&self) -> Span {
        Span {
            extent: self.span,
            bound: self.top(),
            method: Method::Interval,
            width: self.width,
            floor: false,
        }
    }
}
