// Written for solidcorex. Apache-2.0.
//! The blend's rails as certified cubic pieces (row BL6): what the trace marches with.
//!
//! A rail is the path of one foot in its support's uv, by spine parameter. Between two
//! stations at `a` and `b` (`h = b - a`) the trace stores, per unknown of
//! `x = (u1, v1, u2, v2)`, the cubic Hermite interpolant of the feet's parameters, as a
//! cubic Bézier: `x(a)`, `x(a) + h x'(a) / 3`, `x(b) - h x'(b) / 3`, `x(b)`. Its certificate
//! is the net's (row BL3) read one level down:
//!
//! 1. At each end, Krawczyk's test at the point `t` and the station's series give `x` and
//!    `x'` enclosed ([`Blend::rail_knot`]); the stored values are the station's `f64` root
//!    and the middle of the enclosed derivative.
//! 2. Over `[a, b]`, Krawczyk's test with the spine enclosed over the span proves a box `X`
//!    holding the only root at every `t` of it, and the series gives `x_4` (the fourth
//!    derivative over 24) enclosed over `X` and the span.
//! 3. The Hermite remainder `|x - H| <= h^4 / 16 |x_4|`, and the stored Bézier coefficients
//!    against the exact Hermite data's (enclosed from the ends), bound the stored rail's
//!    distance from the exact foot's parameters at every `t`, per unknown.
//! 4. Both ends' proved boxes lie in `X`, so the root `X` holds is the one each end's station
//!    proved: the span cannot pass to another branch of the system between its ends.
//! 5. The partials enclosed over `X` widened by that distance turn it into a distance in
//!    space: the stored rail's point is within [`RailSpan::bound`] of the exact foot.
//!
//! The remainder is of one smooth function, so a span ends where the functions read change
//! ([`super::breaks`], row `PF791`):
//!
//! - **At an interior knot of the spine** the feet have one polynomial piece's derivatives
//!   below and another's above, so a knot there is of one [`Approach`], and a span whose
//!   ends have such a knot between them, or read its far side, is
//!   [`RailError::SpineKnot`].
//! - **Past a quarter turn's line of an analytic support** the feet's parameters are only
//!   `C1` and their points are smooth. The span's series, and the end's Hermite data, are
//!   read in the arc the span has most of ([`HomeArc`]), and the bound adds how far that
//!   arc's parameter is from the surface's own over the part past the line.
//!
//! Nothing here retries. A span whose certificate is not reached is a typed
//! [`RailError`]; a span whose bound is over a caller's tolerance is still a certified span,
//! and the caller decides what to do with the bound (R16).

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use std::borrow::Cow;
use std::sync::Arc;

use scx_algo::krawczyk::Invert;
use scx_curve::arcs::HomeArc;
use scx_curve::{Curve2, INNER_POLE_ZONE};
use scx_num::error::ErrorKind;
use scx_num::expansion::Expansion;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::interval_box;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::breaks;
use super::net::{FOURTH, Unenclosed, feet_coefficients, feet_coefficients_on};
use super::station::{self, Over};
use super::{Blend, FeetNear, Measure, Size, Station, StationError, Support, TangentClose};
use crate::Surface;
use crate::patch::Patch;
use scx_num::budget::{Budget, Exhausted};

/// How far past each end, as a fraction of the span, the span's box is proved: the end
/// stations' boxes are proved at their own `t` with the spine there rounded outward, so a
/// box over exactly the span can miss them by a rounding (the branch test is containment).
const MARGIN: f64 = 1.0 / 1_048_576.0;

/// The length of the span about a knot whose box test's contraction gives
/// [`RailKnot::rate`].
const PROBE: f64 = 1.0 / 1024.0;

/// How often [`Blend::rate_shorter`] reads the rate again, each time over a quarter of the span
/// before: from [`PROBE`] down to 2e-13 of the parameter.
const SHORTER_PROBES: u32 = 16;

/// The step of the central difference a held chamfer's change along `t` is read by
/// ([`station::drift`]), a share of the spine parameter's unit ([`super::Spine::unit`]) and `|t|`.
pub(super) const SAMPLED_STEP: f64 = 1.0 / 1_048_576.0;

/// The rounding of a sampled rate per unit of the terms its solve sums: the march's own
/// allowance on a knot line, `1024 eps` ([`Blend::sampled_rate`]).
const RATE_ROUNDING: f64 = 1024.0 * f64::EPSILON;

/// A sampled station's rate, its system's columns in the feet, and the rate's rounding
/// ([`Blend::sampled_rate`]).
type ReadRate = ([f64; 4], [[f64; 4]; 4], [f64; 4]);

/// By how much a rate on a crease may point out of the piece it was read on, for the rounding of
/// its solve ([`Blend::sampled_rate`]). An estimate either way, never a bound.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Allowance {
    /// Of the terms summed, as they came out: none where each is zero. What a rate whose sign
    /// picks the piece a net's proved series is read on is held to (`net::knot_lines`): a proof
    /// about a station on that piece does not show that the feet enter it.
    Summed,
    /// Of what the terms are evaluated from: a sampled rail's.
    Evaluated,
}

/// The tolerance [`Blend::side_dx`] takes a spine's knot beside its node as the node's by
/// ([`Blend::turning_knot_ahead`]): the default approximation tolerance, in mm.
const SIDE_ROOM: f64 = 1e-5;

/// Where across a span a sampled rail span solves the station it measures its deviation
/// against ([`Blend::rail_span_sampled`]).
const SAMPLED_AT: [f64; 3] = [0.25, 0.5, 0.75];

/// The halvings that place a corner of a held chamfer's rails inside a sampled span
/// ([`Blend::turn_between`]): to 1/65536 of it, the miss there changing by less than that share of
/// what the rails move over the span.
const TURN_HALVINGS: u32 = 16;

/// The share of the way to a narrowing end each station of [`Blend::narrows_from`] leaves, and how
/// many it takes: to a millionth of the way.
const NARROWING_STEP: (f64, i32) = (0.875, 104);

/// What a held chamfer does on its way into a tangent end ([`Blend::narrowing_into`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Narrowing {
    /// The wedge limits it from this spine parameter on.
    From(f64),
    /// Its distances are held up to the end.
    Never,
}

/// The most steps [`Blend::narrows_from`] takes from one of its stations to the next.
const MOST_CARRIED: u32 = 64;

/// The halvings that place where a chamfer starts to narrow between two stations
/// ([`Blend::narrows_from`]): to rounding.
const NARROWING_HALVINGS: u32 = 52;

/// The side a sampled span reads the supports' partials from.
const SAMPLED_SIDE: [Approach; 2] = [Approach::Above, Approach::Above];

/// A span's box radius for a component whose feet reach `reach` from the box's middle `m`:
/// twice the reach, and a rounding more. The centred first sum spans about the reach, so
/// the test passes while the contraction over the box stays well below a half; a component
/// that does not move keeps a box of a few roundings, widened by the test where it pokes
/// out.
fn sweep(reach: f64, m: f64) -> f64 {
    2.0 * reach + 1e-12 * (1.0 + m.abs())
}

/// A rail's end at one station: the station, the feet's parameters and their derivative
/// along `t` as stored, both enclosed, and the fourth coefficient's size there (the step
/// rule reads it).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailKnot {
    station: KnotAt,
    side: Approach,
    dx: [f64; 4],
    xe: [Ivl; 4],
    dxe: [Ivl; 4],
    fourth: [f64; 4],
    rate: f64,
    row_rate: f64,
    probe_met_knot_line: bool,
    /// Whether the derivative is the sampled trace's difference of solved feet
    /// ([`Blend::rail_knot_sampled`]), not the station's enclosed series.
    sampled: bool,
    /// The system a held chamfer's station solves here (row `PF5703`, [`station::Held`]):
    /// the spans about the knot read their boxes and series in it.
    held: station::Held,
    /// How far rounding may put each parameter of a held chamfer's sampled feet from its station
    /// ([`station::held_reading`], row `PF7444`); 0 on every other knot.
    unsettled: [f64; 4],
}

/// Where a rail knot stands: a proved station, or (a sampled trace's knot under
/// `Proofs::Sample`, row PF3872) the feet Newton found from `seed`, unproved, as the pin's
/// sampled trace solves them (`blend::fillet_solver`).
#[derive(Debug, Clone, Copy, PartialEq)]
enum KnotAt {
    Proved(Station),
    Sampled { near: FeetNear, seed: [Point2; 2] },
}

impl RailKnot {
    /// The system the boxes and series of a span between the knots `a` and `b` read: their
    /// stations' where they agree; where they differ the span holds where the wedge starts to
    /// limit the chamfer, and each read picks its own at its middle ([`station::Held::Read`]).
    /// The two systems agree at the switch alone, so a box picked at its middle bounds one branch,
    /// not the other side's (t2 1218zzEJ). A trace ends its spans at the switch
    /// ([`Blend::narrows_from`], where it is found), and a held chamfer's run is traced sampled in
    /// every mode (`Owed::ChamferAlong`).
    fn held_between(a: &Self, b: &Self) -> station::Held {
        if a.held == b.held {
            a.held
        } else {
            station::Held::Read
        }
    }

    /// The proved station, where the knot was solved at one; `None` for a sampled trace's
    /// knot solved by Newton alone ([`Blend::rail_knot_sampled_from`]): its station, where one
    /// is needed, is [`Blend::knot_station`].
    #[must_use]
    pub const fn station(&self) -> Option<&Station> {
        match &self.station {
            KnotAt::Proved(s) => Some(s),
            KnotAt::Sampled { .. } => None,
        }
    }

    /// The knot's feet, centre and offsets: the proved station's values
    /// ([`Station::near`]), or Newton's.
    #[must_use]
    pub const fn near(&self) -> FeetNear {
        match &self.station {
            KnotAt::Proved(s) => s.near(),
            KnotAt::Sampled { near, .. } => *near,
        }
    }

    /// The spine parameter.
    #[must_use]
    pub const fn t(&self) -> f64 {
        match &self.station {
            KnotAt::Proved(s) => s.t(),
            KnotAt::Sampled { near, .. } => near.t,
        }
    }

    /// The side the spine is read from: it matters at an interior knot of a NURBS spine,
    /// where the feet's derivatives have two values.
    #[must_use]
    pub const fn side(&self) -> Approach {
        self.side
    }

    /// The feet's parameters as stored: `u1, v1, u2, v2`.
    #[must_use]
    pub fn x(&self) -> [f64; 4] {
        feet_x(&self.near())
    }

    /// The feet's parameters' derivatives along `t`, as stored.
    #[must_use]
    pub const fn velocity(&self) -> [f64; 4] {
        self.dx
    }

    /// The middle control of the closing piece from this knot to the spine parameter `t_end`
    /// ([`Blend::tangent_close`](super::Blend::tangent_close)), as `u1, v1, u2, v2`: half the
    /// run along the knot's velocity, wherever the end's feet are.
    #[must_use]
    pub fn closing_control(&self, t_end: f64) -> [f64; 4] {
        let (a, v) = (self.x(), self.dx);
        let dt = t_end - self.t();
        core::array::from_fn(|i| at4(a, i) + 0.5 * dt * at4(v, i))
    }

    /// The enclosure of the feet's parameters' derivatives along `t` whose middle
    /// [`RailKnot::velocity`] is (a sampled knot's: its velocity alone).
    #[must_use]
    pub const fn velocity_enclosure(&self) -> [Ivl; 4] {
        self.dxe
    }

    /// An upper bound on `|x_4|` per unknown at this station (the fourth derivative over
    /// 24): the Hermite remainder's factor, from which a caller sizes the next span.
    #[must_use]
    pub const fn fourth(&self) -> [f64; 4] {
        self.fourth
    }

    /// How fast the contraction of a span's box test grows with the span's length from
    /// this knot: Krawczyk's `||I - C F'||` over a short span about the knot, on the box its
    /// feet sweep, over the span's length. A span of length `h` has a contraction of about
    /// `h` times this, and its test passes only below 1 (the step rule reads it).
    #[must_use]
    pub const fn rate(&self) -> f64 {
        self.rate
    }

    /// [`RailKnot::rate`] with the contraction's rows summed as they are, in the supports'
    /// parameters' own units: never less than it. How far the station system's interval
    /// evaluation overestimates, as the choice of a certified or a sampled trace measures it.
    #[must_use]
    pub const fn row_rate(&self) -> f64 {
        self.row_rate
    }

    /// Why [`RailKnot::rate`] is infinite where its probe (a span of [`PROBE`] about the
    /// knot) met a NURBS support's interior knot line: [`RailError::KnotLine`] over the
    /// probe. The step rule then gives no step from this knot, and the cause is the knot
    /// line, not an empty span (research 80, `BL45`). `None` where the probe met none.
    #[must_use]
    pub fn rate_knot_line(&self) -> Option<RailError> {
        let t = self.t();
        self.probe_met_knot_line.then_some(RailError::KnotLine {
            t: [t - 0.5 * PROBE, t + 0.5 * PROBE],
        })
    }

    /// The stored rails' points at `t` between the knots `a` and `b` (the cubic Hermite
    /// interpolant; outside `[a, b]` its extension).
    #[must_use]
    pub fn between(a: &Self, b: &Self, t: f64) -> [Point2; 2] {
        let x = hermite(a, b, t);
        let [u1, v1, u2, v2] = x;
        [Point2::new(u1, v1), Point2::new(u2, v2)]
    }

    /// The rails' points `h` along `t` from this knot by its velocity (the first-order
    /// prediction a march seeds the next station with).
    #[must_use]
    pub fn ahead(&self, h: f64) -> [Point2; 2] {
        let x = self.x();
        let p: [f64; 4] = core::array::from_fn(|i| at4(x, i) + h * at4(self.dx, i));
        let [u1, v1, u2, v2] = p;
        [Point2::new(u1, v1), Point2::new(u2, v2)]
    }
}

/// One certified span of both rails (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailSpan {
    pub(super) t: [f64; 2],
    pub(super) controls: [[Point2; 4]; 2],
    pub(super) cells: [Extent2d; 2],
    pub(super) deviation: [f64; 4],
    pub(super) bound: [f64; 2],
    pub(super) fit: [f64; 2],
}

impl RailSpan {
    /// The span's spine parameters, start and end.
    #[must_use]
    pub const fn t(&self) -> [f64; 2] {
        self.t
    }

    /// Each rail's cubic Bézier control points in its support's uv.
    #[must_use]
    pub const fn controls(&self) -> [[Point2; 4]; 2] {
        self.controls
    }

    /// Per rail, a uv box holding both the exact foot's parameters and the stored rail over
    /// the span.
    #[must_use]
    pub const fn cells(&self) -> [Extent2d; 2] {
        self.cells
    }

    /// Per unknown (`u1, v1, u2, v2`), a certified upper bound on the stored rail's distance
    /// from the exact foot's parameter at every `t` of the span.
    #[must_use]
    pub const fn deviation(&self) -> [f64; 4] {
        self.deviation
    }

    /// Per rail, a certified upper bound on the distance in space from the stored rail's
    /// point to the exact foot at every `t` of the span.
    #[must_use]
    pub const fn bound(&self) -> [f64; 2] {
        self.bound
    }

    /// Per rail, the part of [`RailSpan::bound`] that a shorter span makes less: the whole of it,
    /// but for the rounding of a held chamfer's sampled stations ([`Blend::rail_span_sampled`],
    /// row `PF7444`), which is the same however short the span. A march that halved its steps for
    /// that never ended near where the faces turn tangent.
    #[must_use]
    pub const fn fit(&self) -> [f64; 2] {
        self.fit
    }
}

/// One rail's motion over part of a span ([`Blend::rail_sweep`]): boxes holding the exact
/// foot's parameters and their derivatives along the spine parameter, at every `t` of it.
/// An interval Newton step on a function of the foot reads both (row `BL7a`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailSweep {
    uv: [Ivl; 2],
    slope: [Ivl; 2],
}

impl RailSweep {
    /// The foot's parameters `u, v`, enclosed.
    #[must_use]
    pub const fn uv(&self) -> [Ivl; 2] {
        self.uv
    }

    /// Their derivatives `du/dt, dv/dt`, enclosed.
    #[must_use]
    pub const fn slope(&self) -> [Ivl; 2] {
        self.slope
    }
}

/// Why a rail knot or span is not certified.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RailError {
    /// The span's ends are not in increasing order of spine parameter, or not finite.
    Order {
        /// The span's parameters as given.
        t: [f64; 2],
    },
    /// Krawczyk's test over the span (or at the knot) does not prove a box.
    NoBox {
        /// The span's parameters (a knot's twice).
        t: [f64; 2],
    },
    /// A NURBS support's knot line meets the feet's parameters over the span: the series is
    /// read one polynomial piece at a time.
    KnotLine {
        /// The span's parameters.
        t: [f64; 2],
    },
    /// An interior knot of the spine lies inside the span, or an end at one was read from its
    /// other side ([`Blend::spine_knot_between`]): the rails are not smooth over the span.
    SpineKnot {
        /// The span's parameters.
        t: [f64; 2],
    },
    /// The spine's tangent turns at one of its knots, and the section plane with it: the feet
    /// on the knot's two sides stand further apart than the rails' tolerance
    /// ([`Blend::rail_jump`]), so no span joins them, however short.
    SpineKink {
        /// The knot.
        t: f64,
        /// The feet's distance across it, the larger of the two rails'.
        jump: f64,
    },
    /// The station's series is not enclosed (its Jacobian not invertible over the box).
    NoSeries {
        /// The span's parameters.
        t: [f64; 2],
        /// Whether it is a support's normal that is not enclosed, over a span box that runs
        /// past that NURBS support's domain: there the support is its end piece's polynomial
        /// continued ([`station::in_piece`]), not its patch, and a shorter span's box, nearer
        /// the patch, may hold no zero of it. Elsewhere a shorter span does not change what
        /// the series reads.
        past: bool,
    },
    /// An end's proved box does not lie in the span's: the span may pass to another root of
    /// the station's system between its ends.
    Branch {
        /// The span's parameters.
        t: [f64; 2],
    },
    /// A tangent end's closing piece ([`Blend::tangent_close`]) does not hold its balls
    /// within the tolerance of tangent to both supports: the end is not where the supports
    /// meet tangentially, or the gap to it is too long to close straight.
    Open {
        /// The piece's parameters, start and end in increasing order.
        t: [f64; 2],
        /// The bound on the offset points' distance over the first cell, cut as often as
        /// allowed, that stays above the tolerance (infinite where it has none).
        gap: f64,
    },
}

impl RailError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Order { .. } => ErrorKind::Refused,
            _ => ErrorKind::Unsupported,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Order { .. } => "rail_order",
            Self::NoBox { .. } => "rail_no_box",
            Self::KnotLine { .. } => "rail_knot_line",
            Self::SpineKnot { .. } => "rail_spine_knot",
            Self::SpineKink { .. } => "rail_spine_kink",
            Self::NoSeries { .. } => "rail_no_series",
            Self::Branch { .. } => "rail_branch",
            Self::Open { .. } => "rail_tangent_open",
        }
    }
}

impl fmt::Display for RailError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let span = |f: &mut fmt::Formatter<'_>, t: &[f64; 2], what: &str| {
            let [a, b] = t;
            write!(f, "the rails over t in [{a}, {b}]: {what}")
        };
        match self {
            Self::Order { t } => span(f, t, "the ends are not increasing and finite"),
            Self::NoBox { t } => span(f, t, "Krawczyk's test proves no box"),
            Self::KnotLine { t } => span(f, t, "a NURBS support's knot line is crossed"),
            Self::SpineKnot { t } => span(f, t, "a knot of the spine lies inside"),
            Self::SpineKink { t, jump } => write!(
                f,
                "the spine turns at its knot t = {t}: the rails jump by {jump} there"
            ),
            Self::NoSeries { t, .. } => span(f, t, "the station's series is not enclosed"),
            Self::Branch { t } => span(f, t, "an end's root is not the span's"),
            Self::Open { t, gap } => span(
                f,
                t,
                &format!("the closing piece's balls stand {gap} off tangent to both supports"),
            ),
        }
    }
}

impl std::error::Error for RailError {}

/// `+1` above, `-1` below: the way along `t` `side` reads.
fn side_sign(side: Approach) -> f64 {
    match side {
        Approach::Above => 1.0,
        Approach::Below => -1.0,
    }
}

fn at4<T: Copy + Default>(x: [T; 4], i: usize) -> T {
    x.get(i).copied().unwrap_or_default()
}

/// A knot line of one support's NURBS surface, which a rail may cross: the support (`0`
/// or `1`), the parameter it fixes and its value. A support's patches are read one
/// polynomial piece at a time, so a rail crossing a line `C0` (or of any continuity) needs
/// its crossing proved across both pieces ([`Blend::knot_crossing`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KnotLine {
    /// The support whose surface the line is on.
    pub support: usize,
    /// The parameter the line fixes: `U` for the line `u = knot`.
    pub axis: ParamAxis,
    /// The knot.
    pub knot: f64,
}

/// Where the rails cross a [`KnotLine`], proved by Krawczyk's test on the pinned system
/// (research 80, `BL45b`, `BL45c`): the station's equations with the line's support's
/// foot held on the line, unknowns the spine parameter and the three other feet's
/// parameters. That support's jets there are the hull of its two pieces' (its normal
/// narrowed to the arc between theirs), so the boxes hold every crossing of every surface
/// between the pieces: one point where the line is smooth, and across a `C0` line the
/// short run of stations whose foot rests on the crease.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KnotCrossing {
    /// The crossing's spine parameters.
    pub t: Ivl,
    /// The feet's parameters `u1, v1, u2, v2` there, the line's the knot exactly.
    pub x: [Ivl; 4],
}

/// The cubic of Bezier controls `c` over `[lo, hi]` at `t`, enclosed: the parameter normalised
/// and de Casteljau's steps taken in outward-rounded intervals, so controls that cancel are
/// bounded by what they lose (row `PF6410`).
fn cubic_at(c: [Point2; 4], [lo, hi]: [f64; 2], t: f64) -> [Ivl; 2] {
    let lo = Ivl::from(lo);
    let s = (Ivl::from(t) - lo) / (Ivl::from(hi) - lo);
    let r = Ivl::from(1.0) - s;
    [c.map(|p| p.x), c.map(|p| p.y)].map(|c| {
        let [a, b, c, d] = c.map(Ivl::from);
        let step = |a: Ivl, b: Ivl| a * r + b * s;
        let (ab, bc, cd) = (step(a, b), step(b, c), step(c, d));
        step(step(ab, bc), step(bc, cd))
    })
}

impl Blend {
    /// The rails' crossing of `line` near the station `s` ([`KnotCrossing`]): Newton's
    /// root of the pinned system from `s`, then Krawczyk's test about it.
    ///
    /// # Errors
    ///
    /// [`RailError::KnotLine`] where a box the test tried met another knot line, and
    /// [`RailError::NoBox`] where the support is not `0` or `1`, Newton does not
    /// converge, or the test does not prove a box (the foot rests on the line for a run
    /// too long for one box, as on a sharp convex crease); both at `s`'s parameter.
    pub fn knot_crossing(&self, line: KnotLine, s: &Station) -> Result<KnotCrossing, RailError> {
        let t = s.t();
        if line.support > 1 || !line.knot.is_finite() {
            return Err(RailError::NoBox { t: [t, t] });
        }
        station::pinned_over(self, line, t, station_x(s)).map_err(|miss| match miss {
            station::Miss::KnotLine => RailError::KnotLine { t: [t, t] },
            station::Miss::NoBox => RailError::NoBox { t: [t, t] },
        })
    }
}

/// A station's identified contact with a knot line of a support (row PF5616, t2 1218zzDE):
/// the rail of support `unknown / 2` crosses there the edge whose pcurve on its face is the
/// iso line `x[unknown] = knot` (`u1, v1, u2, v2`), a crossing proved inside the spine
/// window `window`. The station's foot is on that line by the topology, whatever its
/// Newton coordinate rounds to: the line its unknown is read against ([`Blend::feet_sides`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Contact {
    /// Which unknown of the feet (`u1, v1, u2, v2`) is held on the line.
    pub unknown: usize,
    /// The line's knot.
    pub knot: f64,
    /// The spine window the crossing is proved inside ([`Leave::t`]-like, low to high).
    pub window: [f64; 2],
}

/// The meet of two pieces' rate enclosures, `None` where they share no value in some unknown
/// (t2 1218zzEK (b): a crease's pieces agree on one value, a running intersection, not a
/// hull of overlapping pairs).
fn meet_rates(a: [Ivl; 4], b: [Ivl; 4]) -> Option<[Ivl; 4]> {
    let mut out = a;
    for (o, r) in out.iter_mut().zip(&b) {
        let (lo, hi) = (o.lo.max(r.lo), o.hi.min(r.hi));
        if !(lo <= hi) {
            return None;
        }
        *o = Ivl::new(lo, hi);
    }
    Some(out)
}

/// A pick's root in candidate `bit`'s unknown as an offset from its knot, `(x_i - k) +
/// offset` with the subtraction first (t2 1218zzEK (a)): `x0` Newton's feet, `offs` the pick's
/// enclosure of the root's offsets from them, `cand` the near lines (unknown, knot).
fn rel_to_knot(cand: &[(usize, f64)], x0: [f64; 4], offs: &[Ivl; 4], bit: usize) -> Ivl {
    cand.get(bit).map_or_else(Ivl::whole, |&(i, k)| {
        (Ivl::from(at4(x0, i)) - Ivl::from(k)) + at4i(*offs, i)
    })
}

/// The piece pick `pick` reads beside candidate line `bit`: bit set, below.
const fn piece_of(pick: usize, bit: usize) -> Approach {
    if pick >> bit & 1 == 1 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The picks of pieces a station's foot is read from ([`choose_picks`]): the first kept, per
/// candidate line whether its root is strictly inside its piece (told), the kept picks with
/// their offsets, and their enclosures' meet in all four unknowns.
#[derive(Clone, Debug, PartialEq)]
struct Picks {
    first: usize,
    inside: Vec<bool>,
    kept: Vec<(usize, [Ivl; 4])>,
    common: [Ivl; 4],
}

/// The picks of pieces beside a station's near lines that read ONE local foot (row PF5616,
/// t2 1218zzEV 1, 1218zzFC). `cand` the lines (unknown, knot), `x0` Newton's feet, `read[p]`
/// pick `p`'s enclosure of the root's offsets from `x0` (bit `b` of `p` set: the piece below
/// line `b`), `None` where it failed. A pick is admissible where it held, no root lies
/// strictly on the far side of a line, and, where it reads across any line from Newton's
/// coordinate (strictly on one side), Newton's own pick (every such line read on Newton's
/// piece) held: a failed home pick is no evidence that another pick's root is Newton's foot.
/// A line some admissible pick's root lies strictly inside is told; every line's tellers are
/// collected before any pick is dropped, and two sides told for one line is two feet. Only
/// the picks telling every told line stay, and their enclosures must meet in all four
/// unknowns (one foot on both supports). `None`: unresolved.
fn choose_picks(cand: &[(usize, f64)], x0: [f64; 4], read: &[Option<[Ivl; 4]>]) -> Option<Picks> {
    let mut picks: Vec<(usize, [Ivl; 4], Vec<bool>)> = Vec::new();
    for (pick, offs) in read.iter().enumerate() {
        let Some(offs) = offs else { continue };
        let mut inside = Vec::with_capacity(cand.len());
        let mut admissible = true;
        // Newton's own pick: every line read across from Newton's coordinate turned back
        let mut home = pick;
        for (bit, &(i, k)) in cand.iter().enumerate() {
            let r = rel_to_knot(cand, x0, offs, bit);
            let piece = piece_of(pick, bit);
            let (strictly, far) = match piece {
                Approach::Above => (r.lo > 0.0, r.hi < 0.0),
                Approach::Below => (r.hi < 0.0, r.lo > 0.0),
            };
            let newton = at4(x0, i) - k;
            let across = match piece {
                Approach::Above => newton < 0.0,
                Approach::Below => newton > 0.0,
            };
            if across {
                home ^= 1 << bit;
            }
            if far {
                admissible = false;
            }
            inside.push(strictly);
        }
        if home != pick && !read.get(home).is_some_and(Option::is_some) {
            admissible = false;
        }
        if admissible {
            picks.push((pick, *offs, inside));
        }
    }
    // every line's tellers before any pick is dropped: a conflict on a later line is not
    // hidden by an earlier line's filter
    let mut told: Vec<Option<Approach>> = Vec::with_capacity(cand.len());
    for bit in 0..cand.len() {
        let mut side = None;
        for &(pick, _, ref ins) in &picks {
            if ins.get(bit).copied().unwrap_or(false) {
                let s = piece_of(pick, bit);
                match side {
                    None => side = Some(s),
                    Some(t) if t == s => {}
                    Some(_) => return None,
                }
            }
        }
        told.push(side);
    }
    picks.retain(|(pick, _, ins)| {
        told.iter().enumerate().all(|(bit, t)| {
            t.is_none_or(|s| ins.get(bit).copied().unwrap_or(false) && piece_of(*pick, bit) == s)
        })
    });
    let (first, _, inside) = picks.first().cloned()?;
    let mut common: [Ivl; 4] = [Ivl::whole(); 4];
    for (_, offs, _) in &picks {
        for (c, o) in common.iter_mut().zip(offs) {
            let (lo, hi) = (c.lo.max(o.lo), c.hi.min(o.hi));
            if !(lo <= hi) {
                return None;
            }
            *c = Ivl::new(lo, hi);
        }
    }
    Some(Picks {
        first,
        inside,
        kept: picks.into_iter().map(|(p, o, _)| (p, o)).collect(),
        common,
    })
}

/// One side's reading at a station: the rate, its enclosure's width and how far the solved
/// root stands from the node, per unknown ([`Blend::feet_sides_bounded`]).
type SideRead = ([f64; 4], [f64; 4], [f64; 4]);

/// A station's feet and their derivative along `t` on each side ([`Blend::feet_sides_bounded`]),
/// with what the node and rates may be off by in the supports' parameters (`u1, v1, u2, v2`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StationSides {
    /// The node's feet.
    pub x: [f64; 4],
    /// The rates below and above.
    pub sides: [[f64; 4]; 2],
    /// How far the node may stand from the exact feet, per unknown.
    pub moved: [f64; 4],
    /// The width of each side's rate enclosure, per unknown.
    pub spread: [[f64; 4]; 2],
}

/// One end of a pcurve's cubic span in one support's `u, v` ([`span_lifted`]): the node and
/// the control beside it as stored, and at a net station its reading with the side the span
/// leaves the node on (`Above` at the span's start, `Below` at its end).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpanEnd {
    /// The node as stored.
    pub node: [f64; 2],
    /// The control beside the node as stored.
    pub control: [f64; 2],
    /// The station's reading and the span's side of it; `None` off a station, where the
    /// end's node and control carry no error of their own.
    pub station: Option<(StationSides, Approach)>,
}

impl SpanEnd {
    /// How far the exact node and control may stand from the stored ones, per parameter
    /// (outward): the exact node lies within `moved` of the reading's feet, the exact rate
    /// within the enclosure's width of the reading's, and the exact control is the one a
    /// cubic Hermite span builds from them, `x + k h / 3 d` (`k` `1` above, `-1` below), so
    /// the stored control's error is its distance from that control's enclosure, rounding
    /// included. `[0, 0]` off a station.
    fn errors(&self, support: usize, h: f64) -> [f64; 2] {
        let Some((st, side)) = self.station else {
            return [0.0; 2];
        };
        let (k, s) = match side {
            Approach::Below => (-1.0, 0),
            Approach::Above => (1.0, 1),
        };
        let rate = st.sides.get(s).copied().unwrap_or([f64::NAN; 4]);
        let spread = st.spread.get(s).copied().unwrap_or([f64::INFINITY; 4]);
        let third = Ivl::from(k) * Ivl::from(h) / Ivl::from(3.0);
        let mut out = [0.0; 2];
        for (c, o) in out.iter_mut().enumerate() {
            let i = 2 * support + c;
            let m = at4(st.moved, i);
            let x = Ivl::from(at4(st.x, i)) + Ivl::new(-m, m);
            let w = at4(spread, i);
            let d = Ivl::from(at4(rate, i)) + Ivl::new(-w, w);
            let exact = x + third * d;
            let node = Ivl::from(self.node.get(c).copied().unwrap_or(f64::NAN));
            let control = Ivl::from(self.control.get(c).copied().unwrap_or(f64::NAN));
            // a missing bound (NaN or infinite) is no bound: the span is refused
            let bounded =
                m >= 0.0 && w >= 0.0 && [x, d, exact, node, control].iter().all(|i| i.is_finite());
            *o = if bounded {
                (x - node).mag().max((exact - control).mag())
            } else {
                f64::INFINITY
            };
        }
        out
    }
}

/// What a pcurve's cubic span between two nodes may stand off its exact counterpart in
/// model space, a bound (row PF5616, t2 1218zzEK (d), 1218zzEV 2, 1218zzFC): each end's
/// node and control may each be off by [`SpanEnd::errors`]; every point of the span is its
/// four controls weighted by the cubic basis, nonnegative and summing to one, so in each
/// parameter it moves by at most the largest of the four controls' errors, `e`, and both
/// it and its exact counterpart lie in the hull of the four stored controls widened by
/// `e`. That box is lifted once by the support's first partials bounded over it, every
/// piece it reaches ([`Patch::jet1_over_pieces`]): `|S_u| e_u + |S_v| e_v`, outward. The
/// support is `support` (`0` or `1`, its unknowns `2 support`, `2 support + 1`), the span
/// `h` long in `t`. `Ok(None)` where an error or the partials cannot be bounded.
///
/// # Errors
///
/// [`Exhausted`] where the pieces past the first exhaust `budget`.
pub fn span_lifted(
    surface: &Surface,
    support: usize,
    h: f64,
    ends: [SpanEnd; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, Exhausted> {
    let mut e = [0.0_f64; 2];
    let mut hull: [Option<Ivl>; 2] = [None; 2];
    for end in &ends {
        let err = end.errors(support, h);
        for c in 0..2 {
            let (Some(ec), Some(&got)) = (e.get_mut(c), err.get(c)) else {
                return Ok(None);
            };
            *ec = ec.max(got);
            let Some(hc) = hull.get_mut(c) else {
                return Ok(None);
            };
            for p in [end.node, end.control] {
                let q = Ivl::from(p.get(c).copied().unwrap_or(f64::NAN));
                *hc = Some(hc.map_or(q, |h| h.hull(q)));
            }
        }
    }
    let [eu, ev] = e;
    let [Some(u), Some(v)] = hull else {
        return Ok(None);
    };
    if !(eu.is_finite() && ev.is_finite() && u.is_finite() && v.is_finite()) {
        return Ok(None);
    }
    move_lifted(surface, [u, v], [eu, ev], budget)
}

/// How far in model space a point of `surface` may move, a bound, where its parameters start
/// in the box `at` and each moves by at most `by`: `|S_u| by_u + |S_v| by_v`, the partials
/// bounded over the box widened by `by`, every piece it reaches
/// ([`Patch::jet1_over_pieces`]), outward. `Ok(None)` where they cannot be bounded.
///
/// # Errors
///
/// [`Exhausted`] where the pieces past the first exhaust `budget`.
pub fn move_lifted(
    surface: &Surface,
    at: [Ivl; 2],
    by: [f64; 2],
    budget: &mut Budget,
) -> Result<Option<f64>, Exhausted> {
    let ([u, v], [eu, ev]) = (at, by);
    let u = u + Ivl::new(-eu, eu);
    let v = v + Ivl::new(-ev, ev);
    let Some(jet) = Patch::jet1_over_pieces(surface, u, v, budget)? else {
        return Ok(None);
    };
    let norm = |d: Vec3<Ivl>| {
        let sq = |c: Ivl| Ivl::from(c.mag()) * Ivl::from(c.mag());
        let m = sq(d.x) + sq(d.y) + sq(d.z);
        m.hi.sqrt().next_up()
    };
    let total = Ivl::from(norm(jet.su)) * Ivl::from(eu) + Ivl::from(norm(jet.sv)) * Ivl::from(ev);
    Ok(total.hi.is_finite().then_some(total.hi))
}

/// A [`RailJoint`] as the blend's net reads it ([`Blend::to_nurbs_across`]): the joint's
/// parameter, the line, which of its pieces holds the stations below the joint, and the box
/// `ts x x` proved to hold every station across the line on either piece.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NetJoint {
    pub(super) t: f64,
    pub(super) line: KnotLine,
    pub(super) low_below: bool,
    pub(super) ts: Ivl,
    pub(super) x: [Ivl; 4],
}

impl NetJoint {
    /// A joint read back from its values. `None` where one is not finite, an interval is
    /// empty, `t` is outside `ts` or the line's support is not 0 or 1; that the box holds
    /// the stations across the line is proved where a net is read with it
    /// ([`super::BlendNet::from_parts`]).
    #[must_use]
    pub fn new(t: f64, line: KnotLine, low_below: bool, ts: Ivl, x: [Ivl; 4]) -> Option<Self> {
        let whole = |i: &Ivl| i.is_finite() && i.lo <= i.hi;
        (whole(&ts)
            && x.iter().all(whole)
            && ts.lo <= t
            && t <= ts.hi
            && line.support < 2
            && line.knot.is_finite())
        .then_some(Self {
            t,
            line,
            low_below,
            ts,
            x,
        })
    }

    /// The joint's spine parameter.
    #[must_use]
    pub const fn t(&self) -> f64 {
        self.t
    }

    /// The line crossed.
    #[must_use]
    pub const fn line(&self) -> KnotLine {
        self.line
    }

    /// Whether the stations below the joint are on the line's low side.
    #[must_use]
    pub const fn low_below(&self) -> bool {
        self.low_below
    }

    /// The box `ts x x` that holds every station across the line: the spine parameters, then
    /// the feet's.
    #[must_use]
    pub const fn over(&self) -> (Ivl, [Ivl; 4]) {
        (self.ts, self.x)
    }
}

/// What a span with one end at a [`RailJoint`] owes it ([`Blend::rail_span_at`]): the
/// joint's parameter, the deviation it adds per unknown (`u1, v1, u2, v2`), and the crossed
/// unknown with the sign its rate must keep over the span.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JointEnd {
    /// The joint's spine parameter.
    pub t: f64,
    /// Added to the span's deviation, per unknown.
    pub by: [f64; 4],
    /// The crossed unknown, of `u1, v1, u2, v2`.
    pub index: usize,
    /// The sign of its rate along `t`, `1` or `-1`.
    pub sign: f64,
}

/// Why a sampled march's step has no joint at a knot line ([`Blend::rail_joint_sampled`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JointRefused {
    /// What was not read.
    pub cause: RailError,
    /// Where the piece past the line has no station at the step's start: a parameter to step to on
    /// the near piece and ask again from. That piece is read there run on over the line by its own
    /// polynomial, which a narrow piece's bears only for a short way. `None` where anything else
    /// was not read, or that parameter is not strictly inside the step.
    pub nearer: Option<f64>,
}

impl From<RailError> for JointRefused {
    fn from(cause: RailError) -> Self {
        Self {
            cause,
            nearer: None,
        }
    }
}

/// Half the way from `from` to where its rate predicts the crossing of `line`, whatever the length
/// of the step to `t1` that failed; `None` where that is not strictly inside the step.
fn nearer_to(line: KnotLine, from: &RailKnot, t1: f64) -> Option<f64> {
    let i = line.index();
    let t = from.t() + 0.5 * (line.knot - at4(from.x(), i)) / at4(from.velocity(), i);
    ((t - from.t()) * (t1 - t) > 0.0).then_some(t)
}

/// A rail crossing a [`KnotLine`] as two blends joined at one station (the pin's sided
/// station at a `C0` knot, research 80 `BL45c` decision 3): the near blend, whose crossed
/// support is the piece the march comes from, and the far blend, on the piece it goes on
/// to; each piece's polynomial continued past the line, so neither sees it. The stored
/// rails are joined `C0` at `t`, the near span's end shared by the far span.
///
/// The proof: [`Blend::knot_crossing`] encloses every crossing of every surface between
/// the pieces in `P = (t, x)`; both pieces' rails cross the line in `P`, with the crossed
/// unknown's rate of one strict sign over `P.t` and over each span next to the joint, so
/// each crosses once. Before `P.t` the exact rail is the near piece's and after it the
/// far piece's. The joint stands at `t` in `T`, which is `P.t` but where a break of the
/// net beside `P.t` would leave a sliver span ([`Blend::sliver_break`], row PF2746): then
/// `T` is grown from `P.t` to that break and `t` is the break. Inside `T` the exact foot
/// is within `width(P.x) + (L_near + L_far) width(T)` of either (`L` each piece's rate
/// over `T`), which both spans owe, the far one also the joint's gap
/// `|x_far(t) - x_near(t)|`.
#[derive(Clone, Debug, PartialEq)]
pub struct RailJoint {
    /// The joint's spine parameter: the net's break `P.t` holds or the one `T` is grown to,
    /// else the middle of `P.t`.
    pub t: f64,
    /// The blend on the piece the march comes from.
    pub near: Blend,
    /// The blend on the piece the march goes on to.
    pub far: Blend,
    /// The near blend's knot at `t`.
    pub near_knot: RailKnot,
    /// The far blend's knot at `t`.
    pub far_knot: RailKnot,
    /// What the near blend's span to `t` owes.
    pub near_end: JointEnd,
    /// What the far blend's span from `t` owes.
    pub far_end: JointEnd,
    /// What the blend's net across the joint reads ([`Blend::to_nurbs_across`]).
    pub net: NetJoint,
    /// How the contact passes from the near piece to the far one, read from each piece's
    /// own stations before any is put in another's place (row PF5338, t2 1218zzBI).
    pub contact: JointContact,
}

/// How a [`RailJoint`]'s contact passes from the near piece to the far one (row PF5338, t2
/// 1218zzBI), read from each piece's own stations (its one-sided solution on its own
/// polynomial piece), each foot's side of the knot line to the knot solver's residual
/// (`1e-12 (1 + |k|)`, the pin's) and with the march's direction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum JointContact {
    /// The round crosses the line where both pieces' feet do: each piece's own station at
    /// one `t`, both feet on the line in model units (t2 1218zzCA); and the proved joint,
    /// [`Blend::knot_crossing`]'s.
    Crossing,
    /// A valley's change-over: each piece's foot on its own side of the line (or on it),
    /// one station of each at one `t`; a [`ValleyLune`] where their balls are one.
    Valley,
    /// A ridge to the ball (row PF5308): the near piece's foot meets the line at `near`
    /// and the far piece's only at `far`, past it along the march. Between the two the
    /// true ball pivots on the line; the joint's far station at `near` stands on the far
    /// piece's continuation past the line, on the near piece's side.
    Ridge {
        /// The near piece's crossing.
        near: f64,
        /// The far piece's crossing.
        far: f64,
    },
    /// Neither: a foot on the other piece's side of the line, or a sign within the solver's
    /// residual, where the joint would be a valley's or a ridge's. Joined only within the
    /// tolerance; past it the pin's Defect ([`RailError::KnotLine`]).
    Unsided,
}

/// The piece of the whole support `n` along `axis` that the `cuts` made there leave, each a line
/// and whether the piece kept is below it, the last one the piece's newest end: between the
/// nearest line kept above and the nearest kept below.
///
/// Along a direction with a period the surface runs on past its domain's ends, and the piece
/// with it: it is cut from the copies either side of the newest line
/// ([`NurbsSurface::copies_about`]), so a rail that leaves it at a knot or at a cut further on
/// meets a knot line there, not the end span's polynomial carried on (row `PF7502`). It reaches a
/// period or more from the line, which a rail of one edge does not pass.
///
/// The copy on the newest line's kept side keeps both its end rows, so the piece is the surface
/// itself up to that copy's cuts, whether or not the net's end rows are equal to the bit. Past a
/// cut nothing is proved on it: the cut is a knot line, whose joint makes its two pieces from the
/// whole support again. Its knots may round; proofs read `n`'s own formula
/// ([`NurbsSurface::as_piece_of`]).
///
/// `pay` is asked for the control points of each net before it is cut or copied ([`Cost`]).
fn between<'n, E>(
    n: &'n NurbsSurface<3>,
    axis: ParamAxis,
    cuts: &[(f64, bool)],
    pay: Cost<'_, E>,
) -> Result<Option<Cow<'n, NurbsSurface<3>>>, E> {
    let Some(&(line, below)) = cuts.last() else {
        return Ok(Some(Cow::Borrowed(n)));
    };
    let (mut lo, mut hi) = (None, None);
    for &(k, below) in cuts {
        if below {
            hi = Some(k);
            lo = lo.filter(|&l| l < k);
        } else {
            lo = Some(k);
            hi = hi.filter(|&h| h > k);
        }
    }
    let Some(mut piece) = about(n, axis, cut_on(n, axis, line, below), pay)? else {
        return Ok(None);
    };
    // an older line outside the copies cuts nothing; the newest one has to cut
    let outside = |piece: &NurbsSurface<3>, k: f64| {
        let d = piece.knot_vector(axis).domain();
        k != line && !(d.min() < k && k < d.max())
    };
    for (cut, below) in [(hi, true), (lo, false)] {
        let Some(k) = cut.filter(|&k| !outside(&piece, k)) else {
            continue;
        };
        let Ok((lower, upper)) = piece.split_paid(axis, k, pay)? else {
            return Ok(None);
        };
        piece = Cow::Owned(if below { lower } else { upper });
    }
    Ok(Some(piece))
}

/// What is asked before a walk of so many numbers; its error ends the work.
type Cost<'a, E> = &'a mut dyn FnMut(usize) -> Result<(), E>;

/// The net a line of a surface is cut on.
#[derive(Clone, Copy, PartialEq, Eq)]
enum CutOn {
    /// The surface's own: it doesn't repeat along the line's direction.
    Itself,
    /// The copy so many turns from its own, and the one on each side.
    Copy(i32),
    /// None: the line is too far off for its copy to be told.
    Nothing,
}

/// The net of `n` that stands on the `below` side of `line` along `axis`.
fn cut_on(n: &NurbsSurface<3>, axis: ParamAxis, line: f64, below: bool) -> CutOn {
    if n.period(axis).is_none() || !n.knot_vector(axis).is_clamped() {
        return CutOn::Itself;
    }
    let side = if below {
        Approach::Below
    } else {
        Approach::Above
    };
    // a rail is a few laps from the net's own copy at most
    n.copy_span(axis, line, side)
        .map(|on| on.turns)
        .filter(|turns| (-1e6..=1e6).contains(turns))
        .map_or(CutOn::Nothing, |turns| CutOn::Copy(turns as i32))
}

/// The net `on` of `n`, with one copy past the line too, for the line to stand inside it.
fn about<'n, E>(
    n: &'n NurbsSurface<3>,
    axis: ParamAxis,
    on: CutOn,
    pay: Cost<'_, E>,
) -> Result<Option<Cow<'n, NurbsSurface<3>>>, E> {
    let m = match on {
        CutOn::Itself => return Ok(Some(Cow::Borrowed(n))),
        CutOn::Nothing => return Ok(None),
        CutOn::Copy(m) => m,
    };
    pay(3 * n.points().points().len())?;
    Ok(n.copies_about(axis, m - 1..=m + 1, m).map(Cow::Owned))
}

/// [`between`] below `line` and above it, after the `earlier` cuts along `axis`. Where no cut was
/// made there and both sides of the line are on one copy, the two are the halves of one cut.
fn beside<E>(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    earlier: &[(f64, bool)],
    line: f64,
    pay: Cost<'_, E>,
) -> Result<Option<[NurbsSurface<3>; 2]>, E> {
    let on = cut_on(n, axis, line, true);
    if earlier.is_empty() && on == cut_on(n, axis, line, false) {
        let Some(whole) = about(n, axis, on, pay)? else {
            return Ok(None);
        };
        return Ok(whole.split_paid(axis, line, pay)?.ok().map(<[_; 2]>::from));
    }
    let mut half = |below: bool| {
        let cuts: Vec<(f64, bool)> = earlier.iter().copied().chain([(line, below)]).collect();
        Ok(between(n, axis, &cuts, pay)?.map(Cow::into_owned))
    };
    let Some(lower) = half(true)? else {
        return Ok(None);
    };
    Ok(half(false)?.map(|upper| [lower, upper]))
}

/// Whether the surface runs on past an end of its net.
fn repeats(n: &NurbsSurface<3>) -> bool {
    [ParamAxis::U, ParamAxis::V]
        .iter()
        .any(|&a| n.period(a).is_some())
}

impl Blend {
    /// This blend with `line`'s support cut to one piece of it, `below` the line or above
    /// it ([`scx_nurbs_surface::NurbsSurface::split`]); `None` for a support that is not a
    /// NURBS surface or a knot the split refuses. The piece keeps the supports before the
    /// first cut and the lines cut ([`Blend::turned_back`]).
    pub(super) fn piece(&self, line: KnotLine, below: bool) -> Option<Self> {
        let free = &mut |_| Ok::<_, core::convert::Infallible>(());
        let Ok(piece) = self.piece_paid(line, below, free);
        piece
    }

    /// [`Blend::piece`] below the line and above it, the support cut once for both where it can be.
    pub(super) fn pieces(&self, line: KnotLine) -> Option<[Self; 2]> {
        let free = &mut |_| Ok::<_, core::convert::Infallible>(());
        let Ok(pieces) = self.pieces_paid(line, free);
        pieces
    }

    /// [`Blend::piece`], paid as it goes: `pay` is asked for the control points of each net before it is
    /// cut or copied, block by block in a cut
    /// ([`split_paid`](scx_nurbs_surface::NurbsSurface::split_paid)), and for what the piece
    /// takes over ([`Blend::taken_over`]). What it answers ends the cut.
    pub(super) fn piece_paid<E>(
        &self,
        line: KnotLine,
        below: bool,
        pay: Cost<'_, E>,
    ) -> Result<Option<Self>, E> {
        pay(self.taken_over())?;
        let Some((whole, n)) = self.cut_from(line) else {
            return Ok(None);
        };
        let cut = if repeats(whole) {
            let [along_u, along_v] = self.cuts_before(line);
            let (mut us, mut vs) = (along_u, along_v);
            let newest = match line.axis {
                ParamAxis::U => &mut us,
                ParamAxis::V => &mut vs,
            };
            newest.push((line.knot, below));
            let Some(along_u) = between(whole, ParamAxis::U, &us, pay)? else {
                return Ok(None);
            };
            // proofs read the whole surface's own formula, not the copied knots'
            between(&along_u, ParamAxis::V, &vs, pay)?
                .map(|piece| piece.into_owned().as_piece_of(whole.clone()))
        } else {
            let halves = n.split_paid(line.axis, line.knot, pay)?.ok();
            halves.map(|(lower, upper)| if below { lower } else { upper })
        };
        Ok(cut.and_then(|cut| self.on_piece(line, below, cut)))
    }

    /// [`Blend::pieces`], paid as [`Blend::piece_paid`] is, a net cut for both pieces once.
    pub(super) fn pieces_paid<E>(
        &self,
        line: KnotLine,
        pay: Cost<'_, E>,
    ) -> Result<Option<[Self; 2]>, E> {
        pay(2 * self.taken_over())?;
        let Some((whole, n)) = self.cut_from(line) else {
            return Ok(None);
        };
        let halves = if repeats(whole) {
            let [us, vs] = self.cuts_before(line);
            let halves = match line.axis {
                ParamAxis::U => {
                    let Some([a, b]) = beside(whole, ParamAxis::U, &us, line.knot, pay)? else {
                        return Ok(None);
                    };
                    let a = between(&a, ParamAxis::V, &vs, pay)?.map(Cow::into_owned);
                    let b = between(&b, ParamAxis::V, &vs, pay)?.map(Cow::into_owned);
                    a.zip(b).map(<[_; 2]>::from)
                }
                ParamAxis::V => {
                    let Some(along_u) = between(whole, ParamAxis::U, &us, pay)? else {
                        return Ok(None);
                    };
                    beside(&along_u, ParamAxis::V, &vs, line.knot, pay)?
                }
            };
            halves.map(|halves| halves.map(|piece| piece.as_piece_of(whole.clone())))
        } else {
            let halves = n.split_paid(line.axis, line.knot, pay)?.ok();
            halves.map(<[_; 2]>::from)
        };
        Ok(halves.and_then(|[lower, upper]| {
            Some([
                self.on_piece(line, true, lower)?,
                self.on_piece(line, false, upper)?,
            ])
        }))
    }

    /// How many entries a piece copies from this blend beside the cut net: the spine's joined pieces,
    /// the faces rolled off and the lines cut before.
    pub(super) fn taken_over(&self) -> usize {
        let spine = self.spine().before().len() + self.spine().after().len();
        let leads: usize = self.supports().iter().map(|s| s.leads().len()).sum();
        1 + spine + leads + self.uncut.as_ref().map_or(0, |u| u.cuts.len())
    }

    /// The whole net of `line`'s support and the one this blend has of it, cut or not.
    fn cut_from(&self, line: KnotLine) -> Option<(&Arc<NurbsSurface<3>>, &NurbsSurface<3>)> {
        match (
            self.whole_supports().get(line.support)?.surface(),
            self.supports().get(line.support)?.surface(),
        ) {
            (Surface::Nurbs(whole), Surface::Nurbs(n)) => Some((whole, n)),
            _ => None,
        }
    }

    /// The cuts made before along u and along v of `line`'s support.
    fn cuts_before(&self, line: KnotLine) -> [Vec<(f64, bool)>; 2] {
        [ParamAxis::U, ParamAxis::V].map(|axis| {
            let cuts = self.uncut.iter().flat_map(|u| &u.cuts);
            cuts.filter(|(l, _)| l.support == line.support && l.axis == axis)
                .map(|(l, below)| (l.knot, *below))
                .collect()
        })
    }

    /// This blend on `cut`, its piece of `line`'s support `below` the line or above it.
    fn on_piece(&self, line: KnotLine, below: bool, cut: NurbsSurface<3>) -> Option<Self> {
        #[cfg(test)]
        if line.knot.to_bits() == tests::COUNTED.to_bits() {
            tests::CUTS.fetch_add(1, core::sync::atomic::Ordering::Relaxed);
        }
        let mut supports = self.supports().clone();
        let s = supports.get_mut(line.support)?;
        // row PF5695: the piece keeps each face rolled off that leads the support (a held
        // chamfer's neighbour run on a NURBS round, chain_beside_a_window's slope link on
        // the round: cut at a knot line its foot was read on the round alone again)
        *s = Support::new(
            Arc::new(Surface::Nurbs(Arc::new(cut))),
            s.side(),
            s.rail().clone(),
        )
        .led_only_by(s.leads().to_vec())
        .reading_corrected(self.touches());
        let uncut = match self.uncut.as_deref() {
            Some(u) => {
                let mut cuts = u.cuts.clone();
                cuts.push((line, below));
                super::Uncut {
                    supports: u.supports.clone(),
                    cuts,
                }
            }
            None => super::Uncut {
                supports: self.supports().clone(),
                cuts: vec![(line, below)],
            },
        };
        Some(self.with_piece(supports, uncut))
    }

    /// The net's break beside a rails' crossing of a support's knot line whose span to the
    /// crossing would be a sliver (row PF2746): the nearest of the breaks next to `pt` (the
    /// crossing's proved `P.t`, which holds none) where a foot stands within the curve
    /// check's inner pole zone ([`INNER_POLE_ZONE`], the pin's `HasInternalPole`) of its place
    /// at the crossing, the feet read from `at` (P.x's middle). `None` where neither break
    /// is so near.
    ///
    /// On a support fitted to the spine's own parametrisation (a drafted wall's B-spline
    /// fit, its knot lines at the rim's knots) each foot crosses its line a few `1e-10` from
    /// the spine's knot. Both are ends of a span of the net (a spine knot ends two
    /// polynomials, a joint two pieces of the support), so a joint at `P.t` leaves a span
    /// between them whose rails' control points all lie within the zone of its first: the
    /// check reads its trims as sharp. So is `end`, where the march's run ends (row PF9437: at
    /// an edge cut where a rail turns, the vertex stands a rounding off the crossing). The feet
    /// are read without a proof: this only chooses where the joint stands; [`Blend::rail_joint`] proves the boxes over `P.t` grown to it.
    fn sliver_break(&self, pt: Ivl, at: [Point2; 2], end: Option<f64>) -> Option<f64> {
        let below = breaks::net_breaks(self.spine(), f64::NEG_INFINITY, pt.lo)
            .last()
            .copied();
        let above = breaks::net_breaks(self.spine(), pt.hi, f64::INFINITY)
            .first()
            .copied();
        let crossing = self.feet_from(pt.mid(), at).ok()?.feet;
        let sliver = |k: f64| {
            self.feet_from(k, at).is_ok_and(|f| {
                f.feet
                    .iter()
                    .zip(&crossing)
                    .any(|(p, q)| p.closer_than(INNER_POLE_ZONE, *q))
            })
        };
        // the run's end is any distance off, and a foot solved so far from its seed may be another
        // station's: it is asked only where it stands beside the crossing
        let end = end.filter(|&t| self.is_one_station(t, pt.mid(), 0.0));
        [below, above, end]
            .into_iter()
            .flatten()
            .filter(|&k| sliver(k))
            .min_by(|a, b| (a - pt.mid()).abs().total_cmp(&(b - pt.mid()).abs()))
    }

    /// Whether a span of the net between the station at `t`, its feet near `at`, and the run's
    /// end `end` would be a sliver, by the feet as [`Blend::rail_joint_to`] asks it of a proved
    /// crossing. Read without a proof: it only chooses where a sampled march's span ends.
    #[must_use]
    pub fn sliver_to(&self, t: f64, at: [Point2; 2], end: f64) -> bool {
        self.is_one_station(end, t, 0.0)
            && self
                .feet_from(t, at)
                .ok()
                .zip(self.feet_from(end, at).ok())
                .is_some_and(|(p, q)| {
                    p.feet
                        .iter()
                        .zip(&q.feet)
                        .any(|(p, q)| p.closer_than(INNER_POLE_ZONE, *q))
                })
    }

    /// The rails' crossing of `line` met by a march along `dir` (`1` or `-1` in `t`) as a
    /// [`RailJoint`]: [`Blend::knot_crossing`]'s box from Newton started at `t` and `seed`,
    /// both pieces' rates over it, and each piece's knot at its middle.
    ///
    /// # Errors
    ///
    /// [`RailError::KnotLine`] over `P.t` (or at `t` before it is found) where the crossing
    /// is not proved, a piece's rates over it are not enclosed, the crossed unknown's rate
    /// is not of one strict sign over it on both pieces, or a piece's knot at its middle is
    /// not found.
    pub fn rail_joint(
        &self,
        line: KnotLine,
        t: f64,
        seed: [Point2; 2],
        dir: f64,
    ) -> Result<RailJoint, RailError> {
        self.rail_joint_to(line, t, seed, dir, None)
    }

    /// [`Blend::rail_joint`] for a march whose run ends at `end`, beside which the joint leaves
    /// no sliver of a span: it stands on the end itself ([`Blend::sliver_break`]).
    ///
    /// # Errors
    ///
    /// Those of [`Blend::rail_joint`].
    pub fn rail_joint_to(
        &self,
        line: KnotLine,
        t: f64,
        seed: [Point2; 2],
        dir: f64,
        end: Option<f64>,
    ) -> Result<RailJoint, RailError> {
        self.rail_joint_on(line, t, seed, dir, end, &mut |b| b.pieces(line))
    }

    /// [`Blend::rail_joint_to`] on the pieces `cut` makes of this blend below and above the line
    /// ([`Blend::pieces`]); [`RailError::KnotLine`] where it makes none.
    pub(super) fn rail_joint_on(
        &self,
        line: KnotLine,
        t: f64,
        seed: [Point2; 2],
        dir: f64,
        end: Option<f64>,
        cut: &mut dyn FnMut(&Self) -> Option<[Self; 2]>,
    ) -> Result<RailJoint, RailError> {
        let refuse = |t: [f64; 2]| RailError::KnotLine { t };
        if line.support > 1 || !line.knot.is_finite() || !t.is_finite() {
            return Err(refuse([t, t]));
        }
        let [p, q] = seed;
        let p_box = station::pinned_over(self, line, t, [p.x, p.y, q.x, q.y])
            .map_err(|_| refuse([t, t]))?;
        let pt = [p_box.t.lo, p_box.t.hi];
        let index = line.index();
        let mid = p_box.x.map(Ivl::mid);
        let at = [
            Point2::new(at4(mid, 0), at4(mid, 1)),
            Point2::new(at4(mid, 2), at4(mid, 3)),
        ];
        // the joint's parameter may be any of `P.t`; at the net's break where it holds one
        // (the spine's knot, or its domain's end where the round leaves its edge, row
        // PF1988), so neither span has it inside and no span of the net is a sliver; else at
        // the break beside `P.t` that would leave a sliver (row PF2746), with `T` grown to it
        let held = breaks::net_breaks(self.spine(), p_box.t.lo.next_down(), p_box.t.hi.next_up());
        let tj = match held.as_slice() {
            [] => self
                .sliver_break(p_box.t, at, end)
                .unwrap_or_else(|| p_box.t.mid()),
            [k] => *k,
            _ => return Err(refuse(pt)),
        };
        let mut ts = p_box.t.hull(Ivl::from(tj));
        let radius: [f64; 4] = core::array::from_fn(|i| {
            sweep(
                0.5 * (at4i(p_box.x, i).hi - at4i(p_box.x, i).lo),
                at4(mid, i),
            )
        });
        // each piece's rates over `ts`, its feet's box searched from `radius` about P.x
        let rates = |b: &Self, ts: Ivl, radius: [f64; 4]| -> Option<([Ivl; 4], [Ivl; 4])> {
            let ov = station::over_box(b, ts, mid, radius, station::Held::Read)?;
            let c = feet_coefficients(b, ts, mid, &ov, Approach::Above, 2).ok()?;
            let mut r: [Ivl; 4] = core::array::from_fn(|i| {
                c.get(i)
                    .and_then(|r| r.get(1))
                    .copied()
                    .unwrap_or_else(Ivl::whole)
            });
            // At a spine knot the curvature can jump. Taking its hull before solving
            // for the feet's rates can lose their sign (#4426). Keep the one root box
            // proved over the whole crossing. Bound the crossed rate on each side of
            // the knot in that box, including both one-sided limits at the knot.
            let crossed = r.get_mut(index)?;
            if crossed.mig() == 0.0 && !held.is_empty() && ts.lo < tj && tj < ts.hi {
                let on = |part| {
                    let home = ov.root.map(Ivl::mid);
                    let local = station::at_box(b, part, home, ov.root, ov.held)?;
                    let c = feet_coefficients(b, part, home, &local, Approach::Above, 2).ok()?;
                    c.get(index)?.get(1).copied()
                };
                let lo = on(Ivl::new(ts.lo, tj))?;
                let hi = on(Ivl::new(tj, ts.hi))?;
                *crossed = crossed.meet(lo.hull(hi))?;
            }
            r.iter().all(|v| v.is_finite()).then_some((r, ov.root))
        };
        let [below, above] = cut(self).ok_or_else(|| refuse(pt))?;
        let ((mut rb, mut xb), (mut ra, mut xa)) = (
            rates(&below, p_box.t, radius).ok_or_else(|| refuse(pt))?,
            rates(&above, p_box.t, radius).ok_or_else(|| refuse(pt))?,
        );
        // A copy's line rounds as written, and the surface's pieces meet at its exact place
        // (row PF7502): `T` holds the rails' crossing of both, so what is proved over it on either
        // piece holds for the ball whichever of the two it has crossed.
        let slip = match self
            .whole_supports()
            .get(line.support)
            .map(Support::surface)
        {
            Some(Surface::Nurbs(n)) if n.period(line.axis).is_some() => {
                n.line_off(line.axis, line.knot).ok_or_else(|| refuse(pt))?
            }
            _ => 0.0,
        };
        let late = |rb: [Ivl; 4], ra: [Ivl; 4]| {
            let least = at4i(rb, index).mig().min(at4i(ra, index).mig());
            (Ivl::from(slip) / Ivl::from(least)).hi
        };
        let mut room = 0.0;
        if slip > 0.0 {
            room = 2.0 * late(rb, ra);
            if !room.is_finite() {
                return Err(refuse(pt));
            }
            let by = Ivl::new(-room, room);
            ts = ts.hull(p_box.t + by);
            let breaks = breaks::net_breaks(self.spine(), ts.lo.next_down(), ts.hi.next_up());
            if breaks.iter().any(|&k| k != tj) {
                return Err(refuse(pt));
            }
        }
        if ts != p_box.t {
            // over `T` the feet move from P.x by at most the rates over P.t times the
            // step past it: the box the search starts from (`over_box` widens it where
            // Krawczyk's test pokes out, and proves the rates it then reads)
            let past = (Ivl::from(ts.hi)
                - Ivl::from(ts.lo)
                - (Ivl::from(p_box.t.hi) - Ivl::from(p_box.t.lo)))
            .hi;
            let grown: [f64; 4] = core::array::from_fn(|i| {
                (Ivl::from(at4(radius, i))
                    + (Ivl::from(at4i(rb, i).mag()) + Ivl::from(at4i(ra, i).mag()))
                        * Ivl::from(past))
                .hi
            });
            ((rb, xb), (ra, xa)) = (
                rates(&below, ts, grown).ok_or_else(|| refuse(pt))?,
                rates(&above, ts, grown).ok_or_else(|| refuse(pt))?,
            );
        }
        if slip > 0.0 && !(late(rb, ra) <= room) {
            return Err(refuse(pt));
        }
        let (cb, ca) = (at4i(rb, index), at4i(ra, index));
        let sign = if cb.lo > 0.0 && ca.lo > 0.0 {
            1.0
        } else if cb.hi < 0.0 && ca.hi < 0.0 {
            -1.0
        } else {
            return Err(refuse(pt));
        };
        // every station across the line, on either piece, has its feet in the hull of the
        // pieces' proved boxes over T
        let net = NetJoint {
            t: tj,
            line,
            low_below: sign > 0.0,
            ts,
            x: core::array::from_fn(|i| at4i(xb, i).hull(at4i(xa, i))),
        };
        // the march meets the piece the rail leaves first
        let (near, far) = if sign * dir > 0.0 {
            (below, above)
        } else {
            (above, below)
        };
        let knot = |b: &Self, side| -> Result<RailKnot, RailError> {
            let st = b.station_from(tj, at).map_err(|_| refuse(pt))?;
            b.rail_knot(&st, side)
        };
        let sides = if dir > 0.0 {
            [Approach::Below, Approach::Above]
        } else {
            [Approach::Above, Approach::Below]
        };
        let (near_knot, far_knot) = (knot(&near, sides[0])?, knot(&far, sides[1])?);
        let w = Ivl::from(ts.hi) - Ivl::from(ts.lo);
        let owed: [Ivl; 4] = core::array::from_fn(|i| {
            let x = at4i(p_box.x, i);
            let l = Ivl::from(at4i(rb, i).mag()) + Ivl::from(at4i(ra, i).mag());
            Ivl::from(x.hi) - Ivl::from(x.lo) + l * w
        });
        let (xn, xf) = (near_knot.x(), far_knot.x());
        let by: [f64; 4] = owed.map(|o| o.hi);
        let far_by: [f64; 4] = core::array::from_fn(|i| {
            let gap = (Ivl::from(at4(xf, i)) - Ivl::from(at4(xn, i))).mag();
            (at4i(owed, i) + Ivl::from(gap)).hi
        });
        if !(by.iter().chain(&far_by).all(|v| v.is_finite())) {
            return Err(refuse(pt));
        }
        let end = |by| JointEnd {
            t: tj,
            by,
            index,
            sign,
        };
        Ok(RailJoint {
            t: tj,
            near,
            far,
            near_knot,
            far_knot,
            near_end: end(by),
            far_end: end(far_by),
            net,
            contact: JointContact::Crossing,
        })
    }
}

impl Blend {
    /// Whether a rail at `t` runs along `line` rather than across it, read before any
    /// crossing is pinned (row PF5537): on each piece of the line's support the station from
    /// `seed` has its foot on the line within the pin's margin for a foot on a knot
    /// (`sm_FeetOnKnots`, `1e-9 (1 + |k|)`, [`station::on_knot`]) and the crossed unknown's
    /// rate there, enclosed from the piece's jets, holds zero.
    ///
    /// Each piece is read on its own side of the line only (row PF5562), and over the station's
    /// proved box, not at a point: the crossed unknown's interval is projected onto the
    /// piece's half-line (both ends taken to the line where they stand past it: the piece's
    /// polynomial continued past the line is not the support), the other three intervals are
    /// kept, the patch is homed at the station's point so clamped, and the Jacobian and the
    /// order-2 series are enclosed over that projected box ([`station::at_box`]), so the rate
    /// read holds for every root the box allows. A box wholly past the piece's end is read on
    /// the line. Reading the rate at the station's point in `f64` instead throws away the
    /// other three enclosures: a margin times the rate's derivative accounts only for moving
    /// the crossed coordinate, and on a translated parameter (knots near `2e6`) an exact
    /// touch's rate read so excluded its true zero and the rail was taken as crossing.
    ///
    /// A crossing [`Blend::rail_joint`] proves has that rate of one strict sign on both
    /// pieces, whatever the line's knot or the parameter's scale: the test reads no speed
    /// against a distance, so a translated or compressed parameter leaves a transverse
    /// crossing transverse. Where it says `true` the rate's sign is unresolved on some piece
    /// (its enclosure holds zero): that does not prove the pinned system singular in `t`, but
    /// no joint is provable from it, and the rail may stay on the line, leave it or cross it at
    /// a higher order. The caller then traces the run as the pin does, its stations read
    /// across the line in `f64` ([`Blend::rail_knot_sampled`]), and owes the proof.
    ///
    /// On a round's NURBS net whose `C0` knot lines are its sections (an L block's twin, its
    /// inner corner's round met by the floor's round), the floor round's rail runs along a
    /// section for the whole of its edge.
    #[must_use]
    pub fn runs_along(&self, line: KnotLine, t: f64, seed: [Point2; 2]) -> bool {
        let i = line.index();
        let margin = station::on_knot(line.knot);
        let along = |below: bool| -> Option<bool> {
            let piece = self.piece(line, below)?;
            let st = piece.station_from(t, seed).ok()?;
            let mut home = station_x(&st);
            let foot = at4(home, i);
            if (foot - line.knot).abs() > margin {
                return Some(false);
            }
            // the piece's own side of the line: the crossed interval's both ends, and the
            // home point, projected onto the piece's half-line; the other three kept
            let k = line.knot;
            let side = |v: f64| if below { v.min(k) } else { v.max(k) };
            let mut y = st.proved();
            let slot = y.get_mut(i)?;
            *slot = Ivl::new(side(slot.lo), side(slot.hi));
            *home.get_mut(i)? = side(foot);
            let ts = Ivl::from(t);
            let ov = station::at_box(&piece, ts, home, y, station::Held::Read)?;
            let c = feet_coefficients(&piece, ts, home, &ov, Approach::Above, 2).ok()?;
            Some(c.get(i)?.get(1)?.mig() == 0.0)
        };
        along(true) == Some(true) && along(false) == Some(true)
    }
}

impl Blend {
    /// The sampled trace's crossing of `line` on a step from `from` to `t1`, where the
    /// line's support turns across it for a trace to `tol` ([`Support::turns_across`]):
    /// the pin's crossing station at a support's kink (`SmGnSectionFSG::Build`, #25322).
    /// The station is placed by the secant on the piece the foot moves into, carried back
    /// past the line, bracketed on that piece at `from` and `t1`, and is that piece's solve:
    /// its foot is on the line to the secant's `1e-12 (1 + |k|)` (the pin's). Each piece's
    /// knot there is sampled on its own piece ([`Blend::rail_knot_sampled`]), so the span
    /// ending there and the one starting there each read one polynomial piece and neither
    /// meets the kink. Nothing is proved: the joint's box is the station alone, and the
    /// sampled net owes nothing across it (research 80 `SE1j`).
    ///
    /// Where the near piece's own foot is past the line at that station (a ridge to the ball,
    /// row PF5308), the near piece's foot met the line first: the joint is where it does, the
    /// near piece's station there and the far piece's at the same `t`, which the caller joins
    /// only within its tolerance, as at a valley. In a valley the far piece's foot is past the
    /// line at `from` already: the joint is the change-over station, where one ball touches
    /// the other support and both pieces (row PF5338, [`valley_station`]). It is ahead of
    /// `from` where the balls meet along the step; where they part along it, it is behind
    /// `from`, within the march's last span from `back` (the knot it started at, on the near
    /// piece), the caller cutting that span back to it; `from` only where neither holds it.
    ///
    /// The joint's [`JointContact`] (t2 1218zzBI) is read from each piece's own stations
    /// before the far station is put at the near crossing: a ridge carries both crossings, a
    /// valley holds where each foot is on its own side of the line; any other reading is
    /// [`JointContact::Unsided`], which the caller joins only within its tolerance. Each
    /// piece's knot is read from that piece's own station, never another's (t2 1218zzCA).
    /// A foot is on the line, or on a side of it, in model units: the secant runs on in
    /// its bracket until the foot is on the line in model units as well as in the pin's
    /// parameter residual. A [`JointContact::Crossing`] is where the far piece's foot meets
    /// the line with the near piece's on it too; where the near piece's foot is still on
    /// its own side there, the far piece's foot crossed first (a valley), and the joint is
    /// the change-over station as below, with each foot on its own side, else the two
    /// stations at the far crossing, [`JointContact::Unsided`].
    ///
    /// Whether it turns is asked on the spans of the line from `from` to the step's predicted
    /// end, and to `seen`, the end an earlier try of the step reached ([`Blend::unread_turn`]).
    ///
    /// `Ok(None)` where the line does not turn there, or the far piece's foot at `t1` is not
    /// past it (the step does not cross).
    ///
    /// # Errors
    ///
    /// [`RailError::KnotLine`] over `[from, t1]` where a piece is not cut, the far piece's
    /// foot at `from` is already past the line (no bracket; the pin's Defect), a station is
    /// not solved, or the secant does not reach the line in the pin's 60 rounds (the pin's
    /// Defect). Where it is the far piece's station at `from` that is not solved, with the
    /// shorter step to ask again after ([`JointRefused::nearer`]).
    pub fn rail_joint_sampled(
        &self,
        line: KnotLine,
        from: &RailKnot,
        back: Option<&RailKnot>,
        t1: f64,
        seen: Option<[f64; 4]>,
        tol: f64,
    ) -> Result<Option<RailJoint>, JointRefused> {
        let t0 = from.t();
        let refuse = || RailError::KnotLine {
            t: [t0.min(t1), t0.max(t1)],
        };
        let i = line.index();
        let x0 = from.x();
        // the step's predicted end, as [`Blend::crease_between`] is given it
        let [p, q] = from.ahead(t1 - t0);
        let to = [p.x, p.y, q.x, q.y];
        let Some(support) = self.supports().get(line.support) else {
            return Ok(None);
        };
        if t1 == t0
            || !t1.is_finite()
            || !support.turns_across(
                line.axis,
                line.knot,
                at4(x0, i ^ 1),
                breaks::swept(i ^ 1, x0, to, seen),
                self.reach([t0, t1]),
                tol,
            )
        {
            return Ok(None);
        }
        let k = line.knot;
        let below_near = at4(x0, i) < k;
        if at4(x0, i) == k {
            return Ok(None);
        }
        let [below, above] = self.pieces(line).ok_or_else(refuse)?;
        let (near, far) = if below_near {
            (below, above)
        } else {
            (above, below)
        };
        // the far piece's foot less the knot, signed so the near side is negative
        let side = if below_near { 1.0 } else { -1.0 };
        let solve = |t: f64| -> Result<(Station, f64), RailError> {
            let st = far
                .station_from(t, from.ahead(t - t0))
                .map_err(|_| refuse())?;
            let g = side * (at4(station_x(&st), i) - k);
            Ok((st, g))
        };
        // why the far piece has no station at `from`, with the shorter step to ask again after
        let unread = |cause| JointRefused {
            cause,
            nearer: nearer_to(line, from, t1),
        };
        let g1 = match solve(t1) {
            Ok((_, g1)) => g1,
            Err(cause) => {
                solve(t0).map_err(unread)?;
                return Err(cause.into());
            }
        };
        if !(g1 > 0.0) {
            return Ok(None);
        }
        let (s0, g0) = solve(t0).map_err(unread)?;
        let reach = 1.0e-12 * (1.0 + k.abs());
        // t2 1218zzCA: the secant's residual is in the support's parameter units, which a
        // support's parametrisation scales however it likes (u knots `h` apart read a foot
        // `reach / h` from the line as on it): where a foot is read as on the line, or on
        // one side of it, it is read in model units, its distance from the line's point at
        // the same other parameter on the station's own piece, signed as the parameter's
        // side; and on the line to the same residual read in model units, `1e-12 (1 + |x|)`
        // for the foot `x` (as `valley_station` reads the pin's in the ball's units)
        let s = line.support;
        let fold = |piece: &Blend, st: &Station| -> Option<(f64, f64)> {
            let uv = *st.uv().get(s)?;
            let foot = *st.near().feet.get(s)?;
            let miss = off_line(piece.supports().get(s)?.surface(), (line.axis, k), uv, foot);
            let g = side * (at4(station_x(st), i) - k);
            let signed = if g == 0.0 { 0.0 } else { miss.copysign(g) };
            Some((signed, 1.0e-12 * (1.0 + foot.distance(Point3::ORIGIN))))
        };
        let on_line =
            |piece: &Blend, st: &Station| fold(piece, st).is_some_and(|(m, r)| m.abs() <= r);
        // where a piece's (`far`'s, `near`'s) station meets the line: on it in model units, its
        // residual in parameters the pin's; or where no parameter is left between a station
        // short of the line and one past it, and the two feet are off the line by no more than
        // the trace can tell, in model units alone ([`jumps_within`]): neighbouring parameters of
        // the spine bound no foot. A foot is no nearer than its solve's rounding, `6e-11` at a
        // chamfer's net on E134 at 13.88871: which round fell within `1e-12` was down to the bits
        // of the step's start (row PF6126)
        let met = |piece: &Blend, solve: Solve<'_>, t: [f64; 2], g: [f64; 2]| {
            let settled = |st: &Station, g: f64| g.abs() <= reach && on_line(piece, st);
            let closed = |a: &Station, b: &Station| {
                fold(piece, a)
                    .zip(fold(piece, b))
                    .is_some_and(|((a, _), (b, _))| jumps_within([a, b], tol))
            };
            secant_until(&solve, t, g, settled, closed)
        };
        // t2 1218zzBI/zzCA: a valley's two stations each with its foot on its own piece's
        // side of the line, or on it, read in model units
        let own_sides = |[sn, sf]: &[Station; 2]| match (fold(&near, sn), fold(&far, sf)) {
            (Some((mn, rn)), Some((mf, rf))) if mn <= rn && mf >= -rf => JointContact::Valley,
            _ => JointContact::Unsided,
        };
        // the near piece's own station
        let on_near = |t: f64| -> Result<(Station, f64), RailError> {
            let st = near
                .station_from(t, from.ahead(t - t0))
                .map_err(|_| refuse())?;
            let g = side * (at4(station_x(&st), i) - k);
            Ok((st, g))
        };
        // t2 1218zzCA: the near piece's ball is that piece's only up to where its foot meets
        // the line, so a valley's change-over is looked for on the step up to there; past
        // it the near station stands on the piece's continuation, whose ball may stand
        // clear of the far piece again (E134 at 14.08752: the change-over's sign read
        // `+ - +` over the step)
        let near_end = || -> Result<f64, RailError> {
            let (_, gn1) = on_near(t1)?;
            if !(gn1 > 0.0) {
                return Ok(t1);
            }
            let (_, gn0) = on_near(t0)?;
            if !(gn0 < 0.0) {
                return Ok(t1);
            }
            met(&near, &on_near, [t0, t1], [gn0, gn1])
                .map(|(t, _)| t)
                .ok_or_else(refuse)
        };
        let (tc, near_knot, far_knot, contact) = if g0 < 0.0 {
            let (tc, st) = met(&far, &solve, [t0, t1], [g0, g1]).ok_or_else(refuse)?;
            // t2 1218zzCA: the near piece's own station at the far piece's crossing, kept
            let (sn, gn) = on_near(tc)?;
            let (mn, rn) = fold(&near, &sn).ok_or_else(refuse)?;
            if mn > rn {
                // A ridge: the near piece's foot reaches the line before the far piece's does,
                // and between the two crossings the true ball pivots on the line, touching
                // neither piece's inside. The contact passes to the far piece where the near
                // foot meets the line, the mirror of a valley's join at `from` (below): the
                // near piece's station there and the far piece's at the same `t`, its foot
                // just short of the line on the piece's continuation. The caller keeps the
                // join only where the two balls and feet agree to its tolerance, as in a
                // valley (scx-blend `Tracer::joint_sampled`); the near span then reads the
                // near piece alone, short of the line
                let (sn0, gn0) = on_near(t0)?;
                if gn0 < 0.0 {
                    let (tn, sn) = met(&near, &on_near, [t0, tc], [gn0, gn]).ok_or_else(refuse)?;
                    // t2 1218zzBI: the two crossings are each piece's own, `tn` the near one's
                    // and `tc` the far one's; the far station put at `tn` has its foot on its
                    // piece's continuation, on the near side past the residual (model units),
                    // and the near foot was past the line at `tc` by more than it: else the sides
                    // are not settled
                    let (sf, _) = solve(tn)?;
                    let (mf, rf) = fold(&far, &sf).ok_or_else(refuse)?;
                    let contact = if mf < -rf {
                        JointContact::Ridge { near: tn, far: tc }
                    } else {
                        JointContact::Unsided
                    };
                    (
                        tn,
                        near.rail_knot_sampled(&sn, Approach::Above)?,
                        far.rail_knot_sampled(&sf, Approach::Above)?,
                        contact,
                    )
                } else {
                    // `from` stands on the line: its foot chose the near piece, and solved again
                    // it reads on the line or past it. Joined there where both pieces' feet are
                    // off the line by no more than the solves' rounding
                    let (mn, _) = fold(&near, &sn0).ok_or_else(refuse)?;
                    let (mf, _) = fold(&far, &s0).ok_or_else(refuse)?;
                    if !jumps_within([mn, mf], tol) {
                        return Err(refuse().into());
                    }
                    (
                        t0,
                        *from,
                        far.rail_knot_sampled(&s0, Approach::Above)?,
                        JointContact::Unsided,
                    )
                }
            } else if mn >= -rn {
                // both pieces' feet on the line at `tc`: the contacts agree at the fold
                (
                    tc,
                    near.rail_knot_sampled(&sn, Approach::Above)?,
                    far.rail_knot_sampled(&st, Approach::Above)?,
                    JointContact::Crossing,
                )
            } else {
                // t2 1218zzCA: the far piece's foot reaches the line while the near piece's is
                // still on its own side (a valley to the ball, from before its far foot
                // crossed): the contact passes at the change-over station, where one ball
                // touches the other support and both pieces, each foot on its own side;
                // where that is not found so, the two stations at `tc` as they are, which
                // the caller joins only within its tolerance
                match valley_station(
                    &near,
                    &far,
                    s,
                    from,
                    &s0,
                    back.map(RailKnot::t),
                    near_end()?,
                ) {
                    Some(ChangeOver::At(tv, st2)) if own_sides(&st2) == JointContact::Valley => {
                        let [a, b] = *st2;
                        (
                            tv,
                            near.rail_knot_sampled(&a, Approach::Above)?,
                            far.rail_knot_sampled(&b, Approach::Above)?,
                            JointContact::Valley,
                        )
                    }
                    _ => (
                        tc,
                        near.rail_knot_sampled(&sn, Approach::Above)?,
                        far.rail_knot_sampled(&st, Approach::Above)?,
                        JointContact::Unsided,
                    ),
                }
            }
        } else {
            // the far piece's foot is past the line at `from` already (a valley to the
            // ball), where the pin's bracket misses: the contact passes from the near piece
            // to the far one at the change-over station, where one ball touches the other
            // support and both pieces at once (row PF5338)
            match valley_station(
                &near,
                &far,
                s,
                from,
                &s0,
                back.map(RailKnot::t),
                near_end()?,
            )
            .ok_or_else(refuse)?
            {
                ChangeOver::At(tv, st) => {
                    let contact = own_sides(&st);
                    let [sn, sf] = *st;
                    (
                        tv,
                        near.rail_knot_sampled(&sn, Approach::Above)?,
                        far.rail_knot_sampled(&sf, Approach::Above)?,
                        contact,
                    )
                }
                // `from`'s foot is on the near side (it chose the near piece), the far
                // piece's at `from` past the line or on it (`g0 >= 0`)
                ChangeOver::From => (
                    t0,
                    *from,
                    far.rail_knot_sampled(&s0, Approach::Above)?,
                    if g0 >= -reach {
                        JointContact::Valley
                    } else {
                        JointContact::Unsided
                    },
                ),
            }
        };
        // the crossed unknown grows along `t` where the march runs up into the piece above
        let dir = (t1 - t0).signum();
        let sign = if below_near == (dir > 0.0) { 1.0 } else { -1.0 };
        let (xn, xf) = (near_knot.x(), far_knot.x());
        let x: [Ivl; 4] =
            core::array::from_fn(|q| Ivl::from(at4(xn, q)).hull(Ivl::from(at4(xf, q))));
        let net = NetJoint::new(tc, line, sign > 0.0, Ivl::from(tc), x).ok_or_else(refuse)?;
        let end = JointEnd {
            t: tc,
            by: [0.0; 4],
            index: i,
            sign,
        };
        Ok(Some(RailJoint {
            t: tc,
            near,
            far,
            near_knot,
            far_knot,
            near_end: end,
            far_end: end,
            net,
            contact,
        }))
    }
}

/// The change-over station of a valley (row PF5338): the parameter where the near piece's ball and
/// the far piece's are one ball, which touches the other support and both pieces at once, with the
/// near and far stations there. Before it the near piece's ball stands clear of the far piece and
/// after it cuts into it: the near ball's centre less the far ball's, read along the far ball's
/// normal at its foot on the folded support `s` (the far piece's tangent plane there, the centre
/// `r` off it), `d(t)`, changes sign there (for two planes at slope `s` it is `-2 s t / q`, `t`
/// from the change-over). t2 1218zzCA: read along that normal, not along the direction the two
/// centres stand apart at `from`, which is the direction of a difference of two near-equal points
/// where the march's knot is near the change-over (`4.3e-8` on E134 at 14.08752). Placed by the
/// crossing's secant ([`secant`]) on `d`, to the pin's `1e-12 (1 + |t|)` read in the ball's units:
/// in `(from, t1)` (`t1` the step's end, or where the near piece's foot meets the line on it,
/// [`Blend::rail_joint_sampled`]) where `d(t1)`'s sign differs from `d(from)`'s (the balls meet
/// along the step), else in `(back, from)` where `d(back)`'s does (they part along it: the march's
/// last span, from `back`, ran past the change-over before the near foot's step crossed the line).
///
/// [`ChangeOver::From`] where the change-over is `from` itself (the balls agree there), or neither
/// bracket holds it (no `back`, or the change-over is further behind; the caller holds that join to
/// its tolerance). `None` where a station is not solved or the secant's rounds run out.
fn valley_station(
    near: &Blend,
    far: &Blend,
    s: usize,
    from: &RailKnot,
    far_from: &Station,
    back: Option<f64>,
    t1: f64,
) -> Option<ChangeOver> {
    let t0 = from.t();
    let on = |piece: &Blend, t: f64| piece.station_from(t, from.ahead(t - t0)).ok();
    let reach = 1.0e-12 * (1.0 + t0.abs());
    if (far_from.near().centre - from.near().centre).length() <= reach {
        return Some(ChangeOver::From);
    }
    let clear = |a: &FeetNear, b: &FeetNear| -> Option<f64> {
        let normal = (b.centre - *b.feet.get(s)?).normalized()?.as_vec();
        Some((a.centre - b.centre).dot(normal))
    };
    let at = |t: f64| -> Option<((Station, Station), f64)> {
        let (a, b) = (on(near, t)?, on(far, t)?);
        let d = clear(&a.near(), &b.near())?;
        Some(((a, b), d))
    };
    let d0 = clear(&from.near(), &far_from.near())?;
    if d0 == 0.0 {
        return Some(ChangeOver::From);
    }
    // signed so `from` reads below 0, as the secant's bracket wants
    let sign = -d0.signum();
    let sep = |t: f64| -> Result<((Station, Station), f64), RailError> {
        at(t)
            .map(|(st, d)| (st, sign * d))
            .ok_or_else(|| RailError::KnotLine {
                t: [t0.min(t1), t0.max(t1)],
            })
    };
    let (_, g1) = sep(t1).ok()?;
    let end = if g1 > 0.0 {
        (t1, g1)
    } else {
        let Some(tb) = back.filter(|tb| (tb - t0) * (t1 - t0) < 0.0) else {
            return Some(ChangeOver::From);
        };
        let (_, gb) = sep(tb).ok()?;
        if !(gb > 0.0) {
            return Some(ChangeOver::From);
        }
        (tb, gb)
    };
    let (t, (a, b)) = secant(&sep, [t0, end.0], [sign * d0, end.1], reach)?;
    Some(ChangeOver::At(t, Box::new([a, b])))
}

/// Where a valley's contact passes from the near piece to the far one ([`valley_station`]).
enum ChangeOver {
    /// At the march's knot `from` itself.
    From,
    /// At this parameter, with the near piece's station and the far piece's there.
    At(f64, Box<[Station; 2]>),
}

/// A piece's station at a parameter, and its foot's signed distance past a line
/// ([`Blend::rail_joint_sampled`]).
type Solve<'a> = &'a dyn Fn(f64) -> Result<(Station, f64), RailError>;

/// The pin's secant placing a crossing station (`SmGnSectionFSG::Build`, #25322): the
/// parameter in `t` where `solve`'s signed distance from the line is within `1e-12 (1 +
/// |k|)` of it, the bracket's middle where the secant leaves it, in 60 rounds at most; the
/// station there. `None` where a solve fails or the rounds run out (the pin's Defects): the
/// caller refuses typed ([`RailError::KnotLine`]), never joins.
fn secant<S>(
    solve: &impl Fn(f64) -> Result<(S, f64), RailError>,
    t: [f64; 2],
    g: [f64; 2],
    reach: f64,
) -> Option<(f64, S)> {
    secant_until(solve, t, g, |_, gx| gx.abs() <= reach, |_, _| false)
}

/// [`secant`] stopping where `done` holds of a round's station and its signed distance: the
/// pin's residual with the foot on the line in model units too (t2 1218zzCA,
/// [`Blend::rail_joint_sampled`]), the same 60 rounds. Where the bracket's ends are neighbouring
/// parameters no round is nearer: the station at one of them, where `closed` holds of the
/// stations at both.
fn secant_until<S>(
    solve: &impl Fn(f64) -> Result<(S, f64), RailError>,
    t: [f64; 2],
    g: [f64; 2],
    done: impl Fn(&S, f64) -> bool,
    closed: impl Fn(&S, &S) -> bool,
) -> Option<(f64, S)> {
    let ([mut a, mut b], [mut ga, mut gb]) = (t, g);
    for _ in 0..60 {
        let mut x = a - ga * (b - a) / (gb - ga);
        if !((x - a) * (x - b) < 0.0) {
            x = 0.5 * (a + b);
        }
        let (st, gx) = solve(x).ok()?;
        if done(&st, gx) {
            return Some((x, st));
        }
        if x == a || x == b {
            let ((sa, _), (sb, _)) = (solve(a).ok()?, solve(b).ok()?);
            return closed(&sa, &sb).then_some((x, st));
        }
        if gx < 0.0 {
            (a, ga) = (x, gx);
        } else {
            (b, gb) = (x, gx);
        }
    }
    None
}

/// How far (mm) the foot `foot`, at `uv` of `surface`, stands off the surface's line where `axis`
/// is `k`: its distance from the line's point at the same other parameter.
fn off_line(surface: &Surface, (axis, k): (ParamAxis, f64), uv: Point2, foot: Point3) -> f64 {
    let at = match axis {
        ParamAxis::U => Point2::new(k, uv.y),
        ParamAxis::V => Point2::new(uv.x, k),
    };
    foot.distance(surface.point(at))
}

/// Whether two feet at neighbouring parameters, one short of a line and one past it by `off` (mm,
/// signed), jump over it by no more than an eighth of the tolerance traced to, as a wall's two
/// false feet at its line are kept (`swaps_pieces`): that is the solve's rounding, and a foot that
/// jumps farther has no crossing there. No parameter is read, so scaling the support's changes no
/// answer (t2 1287U).
fn jumps_within([a, b]: [f64; 2], tol: f64) -> bool {
    a.abs() + b.abs() <= 0.125 * tol
}

fn station_x(s: &Station) -> [f64; 4] {
    let [p, q] = s.uv();
    [p.x, p.y, q.x, q.y]
}

/// [`station_x`] of feet Newton left unproved.
fn feet_x(s: &FeetNear) -> [f64; 4] {
    let [p, q] = s.uv;
    [p.x, p.y, q.x, q.y]
}

/// The cubic Hermite interpolant of the stored data at `t`.
fn hermite(a: &RailKnot, b: &RailKnot, t: f64) -> [f64; 4] {
    hermite_of([a.t(), b.t()], [a.x(), b.x()], [a.dx, b.dx], t)
}

/// The cubic Hermite interpolant at `t` of the points `xa`, `xb` and derivatives `da`, `db` at
/// `ta`, `tb`.
fn hermite_of(
    [ta, tb]: [f64; 2],
    [xa, xb]: [[f64; 4]; 2],
    [da, db]: [[f64; 4]; 2],
    t: f64,
) -> [f64; 4] {
    let h = tb - ta;
    let s = (t - ta) / h;
    let (s2, s3) = (s * s, s * s * s);
    let h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
    let h10 = s3 - 2.0 * s2 + s;
    let h01 = -2.0 * s3 + 3.0 * s2;
    let h11 = s3 - s2;
    core::array::from_fn(|i| {
        h00 * at4(xa, i) + h10 * h * at4(da, i) + h01 * at4(xb, i) + h11 * h * at4(db, i)
    })
}

/// The range over `sub` of the derivative of [`hermite`]'s interpolant, the stored data taken as they
/// are: a quadratic, held by the hull of its three Bezier coefficients there, each rounded outward.
/// The same rule at every length: over a stretch so short that its chord's slope is the feet's own
/// rounding the range is wide, and so is what the stored cubic does there (t2 1245C: its reversal
/// was thrown away for the knots' rates). Of two knots at one parameter, no cubic, their rates.
fn rates_between(a: &RailKnot, b: &RailKnot, [lo, hi]: [f64; 2]) -> [Ivl; 4] {
    let (start, end) = (Ivl::from(a.t()), Ivl::from(b.t()));
    let (xa, xb) = (a.x(), b.x());
    core::array::from_fn(|i| {
        let [da, db] = [a.dx, b.dx].map(|x| Ivl::from(at4(x, i)));
        if a.t() == b.t() {
            return da.hull(db);
        }
        let h = end - start;
        let chord = (Ivl::from(at4(xb, i)) - Ivl::from(at4(xa, i))) / h;
        let mid = Ivl::from(3.0) * chord - da - db;
        let share = |t: f64| (Ivl::from(t) - start) / h;
        let (s, e) = (share(lo), share(hi));
        let one = Ivl::from(1.0);
        // the derivative's polar form, its coefficients over the stretch
        let at = |p: Ivl, q: Ivl| {
            (one - p) * (one - q) * da + (p * (one - q) + q * (one - p)) * mid + p * q * db
        };
        at(s, s).hull(at(s, e)).hull(at(e, e))
    })
}

/// The feet's parameters at `mid` and at `ends`, and the radii about `mid`'s of the box a
/// stretch between them is tried on.
fn seeds(mid: &Station, ends: [&Station; 2]) -> ([[f64; 4]; 3], [f64; 4]) {
    let x = |s: &Station| {
        let [p, q] = s.uv();
        [p.x, p.y, q.x, q.y]
    };
    let (m, [a, b]) = (x(mid), ends.map(x));
    let radius = core::array::from_fn(|i| {
        let c = at4(m, i);
        sweep((at4(a, i) - c).abs().max((at4(b, i) - c).abs()), c)
    });
    ([m, a, b], radius)
}

/// Whether the parameters `y` lie in the box `region`.
fn inside(region: [Ivl; 4], y: [f64; 4]) -> bool {
    (0..4).all(|i| {
        let (r, v) = (at4i(region, i), at4(y, i));
        r.lo <= v && v <= r.hi
    })
}

impl Blend {
    /// Row `PF2590` (c): the ball's centre enclosed at every `t` of `[lo, hi]` on the one
    /// branch of stations through `ends` and `mid` (stations at `lo`, `hi` and between):
    /// Krawczyk's test over the run, seeded at `mid`, proves one root of the system at each
    /// `t` in its box, and both ends' stations lie in that box, so the run's stations are one
    /// branch joining them. `None` where that is not proved (the box test fails, as where the
    /// spine's planes turn tangent to the centres' path and the branch ends, or an end lies
    /// outside the box).
    #[must_use]
    pub fn centre_over(
        &self,
        [lo, hi]: [f64; 2],
        mid: &Station,
        ends: [&Station; 2],
    ) -> Option<Vec3<Ivl>> {
        if !(lo < hi) {
            return None;
        }
        let ([m, a, b], radius) = seeds(mid, ends);
        let (centre, region) =
            station::centre_over(self, Ivl::new(lo, hi), m, radius, station::Held::Read)?;
        (inside(region, a) && inside(region, b)).then_some(centre)
    }

    /// The stretch of stations [`Self::centre_over`] proves one branch: its parameters, the
    /// feet's at `mid` and the box they are proved in; `None` where it is not proved.
    pub(super) fn stretch(
        &self,
        [lo, hi]: [f64; 2],
        mid: &Station,
        ends: [&Station; 2],
    ) -> Option<(Ivl, [f64; 4], Over)> {
        if !(lo < hi) {
            return None;
        }
        let ([m, a, b], radius) = seeds(mid, ends);
        let ts = Ivl::new(lo, hi);
        let ov = station::over_box(self, ts, m, radius, station::Held::Read)?;
        (inside(ov.region, a) && inside(ov.region, b)).then_some((ts, m, ov))
    }

    /// The station at `t` with Newton started at `seed` (each support's uv) in place of the
    /// rails' points (the trace seeds from the rail it is building).
    ///
    /// # Errors
    ///
    /// As [`Blend::station_in`].
    pub fn station_from(&self, t: f64, seed: [Point2; 2]) -> Result<Station, StationError> {
        let [p, q] = seed;
        station::solve_from(self, t, [p.x, p.y, q.x, q.y])
    }

    /// The seed a march's station at `t` is solved from after the knot `cur`: the rails'
    /// first-order prediction ([`RailKnot::ahead`]); for a chamfer held from the edge
    /// ([`super::Size::Chords`]) each foot turned with the spine from `cur`'s, which keeps it
    /// on its face's side of the edge (row `PF5703`, `station::held_seed`).
    #[must_use]
    pub fn seed_toward(&self, cur: &RailKnot, t: f64) -> [Point2; 2] {
        if self.size().from_edge() {
            station::held_seed(self, &cur.near(), t)
        } else {
            cur.ahead(t - cur.t())
        }
    }

    /// The station at `t` on the branch of stations `span` was traced along (row `PF6410`).
    /// The span holds the traced feet's parameters at `t` in a box about its cubic
    /// ([`RailSpan::deviation`]). Krawczyk's test at `t`, on a box about the solved station
    /// grown to hold that one, proves one root in it, so the station's root and the traced
    /// feet are one. `None` where `t` is outside the span, the station is not proved, or no
    /// box of one root holds both: there another root may be the traced one, and a seed at
    /// the cubic does not tell which was found. No stronger than the span's own bound: a span
    /// traced by samples gives a sampled box.
    #[must_use]
    pub fn station_on(&self, t: f64, span: &RailSpan) -> Option<Station> {
        let [lo, hi] = span.t;
        if !(lo < hi && lo <= t && t <= hi) {
            return None;
        }
        // the traced feet's box: the stored cubic at `t`, enclosed, and as far round it as the
        // feet may stand
        let [p, q] = span.controls.map(|c| cubic_at(c, [lo, hi], t));
        let stored = [p[0], p[1], q[0], q[1]];
        let traced: [Ivl; 4] = core::array::from_fn(|i| {
            let d = at4(span.deviation, i);
            at4i(stored, i) + Ivl::new(-d, d)
        });
        // Newton's seed, proved by nothing here
        let seed = stored.map(Ivl::mid);
        let st = station::solve_from(self, t, seed).ok()?;
        let y = station_x(&st);
        let radius: [f64; 4] = core::array::from_fn(|i| {
            let (c, b) = (at4(y, i), at4i(traced, i));
            sweep((b.lo - c).abs().max((b.hi - c).abs()), c)
        });
        let region = station::over_box(self, Ivl::from(t), y, radius, station::Held::Read)?.region;
        let holds = |b: [Ivl; 4]| {
            (0..4).all(|i| {
                let (r, b) = (at4i(region, i), at4i(b, i));
                r.lo <= b.lo && b.hi <= r.hi
            })
        };
        (holds(traced) && holds(st.proved())).then_some(st)
    }

    /// The feet and the centre of [`Self::station_from`] without its proof (about a fifth of
    /// its cost): the same Newton's root, so the same values wherever that answers. A root
    /// that did not settle shows in its residual.
    ///
    /// # Errors
    ///
    /// As [`Blend::station_in`], but for what only the proof finds.
    pub fn feet_from(&self, t: f64, seed: [Point2; 2]) -> Result<FeetNear, StationError> {
        let [p, q] = seed;
        station::feet_from(self, t, [p.x, p.y, q.x, q.y])
    }

    /// [`Self::feet_from`] with Newton run on while the station's system still falls, as the
    /// pin's plane solve iterates to its residual (row `PF3837`): from a start where Newton's
    /// second step is longer than its first it goes on toward the root, where
    /// [`Self::feet_from`] stops after that one step. The band check's sampled sections.
    ///
    /// # Errors
    ///
    /// As [`Self::feet_from`].
    pub fn feet_settled_from(&self, t: f64, seed: [Point2; 2]) -> Result<FeetNear, StationError> {
        let [p, q] = seed;
        station::feet_settled_from(self, t, [p.x, p.y, q.x, q.y])
    }

    /// [`Self::feet_settled_from`] with the spine read from `side`: at a knot or an end of the
    /// spine, the feet its piece on that side has.
    ///
    /// # Errors
    ///
    /// As [`Self::feet_from`].
    pub fn feet_settled_on_side(
        &self,
        t: f64,
        seed: [Point2; 2],
        side: Approach,
    ) -> Result<FeetNear, StationError> {
        let [p, q] = seed;
        station::feet_settled_on_side(self, t, [p.x, p.y, q.x, q.y], side)
    }

    /// The feet at `t` (Newton from `seed`, [`Blend::feet_from`]) and their derivative along
    /// `t`, the spine read from `side`, in `f64` with no proof: the middle of the station's
    /// series at the point where its box test holds there ([`Blend::rail_knot`]'s derivative,
    /// without the knot's contraction probe), else the rate the station's equations give at
    /// the feet, as [`Blend::rail_knot_sampled`] reads it ([`Blend::rate_on`]). A chamfer held
    /// along its faces' sections ([`Blend::held_along`]) always takes that rate: the series
    /// leaves out how the held lengths move along `t` (row PF7437: a slope 3e-2 off, its rail's
    /// pcurve 2.2e-3 off its edge between right feet), the rate does not. What a rail's
    /// pcurve laid on a net's knots reads at each (the pin's uv curves on the net's stations,
    /// row PF2940); the pcurve's gap is measured after, so nothing here is claimed.
    ///
    /// # Errors
    ///
    /// [`Blend::feet_from`]'s where the feet are not found; [`StationError::SideOffPiece`] where
    /// their rate is not.
    pub fn feet_jet(
        &self,
        t: f64,
        seed: [Point2; 2],
        side: Approach,
    ) -> Result<([f64; 4], [f64; 4]), StationError> {
        self.feet_jet_by(t, seed, side, None)
    }

    /// [`Self::feet_jet`] with the spine's unit ([`super::Spine::unit`]) where the caller has read it: a
    /// walk of the spine's polygon, asked for a held chamfer's differences.
    pub(super) fn feet_jet_by(
        &self,
        t: f64,
        seed: [Point2; 2],
        side: Approach,
        unit: Option<f64>,
    ) -> Result<([f64; 4], [f64; 4]), StationError> {
        let near = |u: f64, seed: [Point2; 2]| -> Result<[f64; 4], StationError> {
            let f = self.feet_from(u, seed)?;
            let [p, q] = f.uv;
            Ok([p.x, p.y, q.x, q.y])
        };
        let x = near(t, seed)?;
        // a chamfer held along its faces' sections holds each foot a length along its face, and
        // the station's series holds that length's chord still, so its derivative is not the
        // feet's (row PF7437)
        let series = (!self.held_along())
            .then(|| station::over_met(self, Ivl::from(t), side, x).ok())
            .flatten()
            .and_then(|ov| feet_coefficients(self, Ivl::from(t), x, &ov, side, 2).ok())
            .map(|c| -> [f64; 4] {
                core::array::from_fn(|i| {
                    c.get(i)
                        .and_then(|r| r.get(1))
                        .map_or(f64::NAN, |v| v.mid())
                })
            })
            .filter(|d| d.iter().all(|v| v.is_finite()));
        if let Some(dx) = series {
            return Ok((x, dx));
        }
        let at = |v: [f64; 4]| {
            [
                Point2::new(at4(v, 0), at4(v, 1)),
                Point2::new(at4(v, 2), at4(v, 3)),
            ]
        };
        let dx = self
            .rate_on(t, x, side, false, unit, |u| near(u, at(x)))?
            .ok_or(StationError::SideOffPiece { t, support: None })?;
        Ok((x, dx))
    }

    /// The feet at `t` (Newton from `seed`, [`Blend::feet_from`]) and their derivative along
    /// `t` read on each side `read` asks for (below, above): the one-sided derivative of the
    /// station's equations, `J x' = -F_t` ([`super::net::feet_coefficients_on`] at order 2),
    /// solved on the box [`station::over_point`] proves about the exact feet at `t`, the spine
    /// read from that side throughout (row PF5616, t2 1218zzDV). What a rail's pcurve reads at
    /// a net's exact station ([`Blend::to_nurbs_across`]'s `stations`).
    ///
    /// No two feet's absolute coordinates are differenced, so the reading does not depend on
    /// the supports' parameter units or origin: a difference of feet solved a step apart
    /// carries their rounding, a few units in the last place of a coordinate of `2^36` against
    /// a step a knot nearby bounds, and a share of the feet's largest rate as a guard depends
    /// on how the other support's parameters are scaled (t2 read `du/dt` `1.2656` where it is
    /// `1` once a wall's `u` ran at 16 per unit).
    ///
    /// Each foot is read on its own piece. Off a NURBS support's knot lines the box about it
    /// holds the exact foot and meets no line. A foot within the pin's margin of a knot
    /// (`sm_FeetOnKnots`, `1e-9 (1 + |k|)`), a crease or a smooth knot, is solved on each
    /// piece beside that line, continued across, and each root compared with the knot as an
    /// offset from it (`(x_i - k) + offset`, the subtraction first, t2 1218zzEK). A root
    /// strictly inside its own piece holds the exact foot, which is read there (also by a
    /// smooth knot: the pieces share their jet on the line only). Only where no piece holds
    /// it and some root's enclosure holds the knot is the foot held on the line, within the
    /// pin's margin. The foot is chosen by whole picks of pieces, one local foot: a pick
    /// reading the piece across any line from Newton's coordinate counts only where Newton's
    /// own pick, every such line read on Newton's piece, held; one whose enclosure fails is
    /// otherwise no evidence. A foot on a crease (a knot line where the support's second partials may
    /// differ on its two sides, which the round's centre `S + r n` reads: a face's rim, past
    /// which its support runs on as its ruled extension, the pin's G1R, or a simple knot of a
    /// quadratic support) reads each side on each piece beside it and keeps the pieces whose
    /// rate does not point out of them (above: into the piece; below: from it); those kept
    /// must share a value (their running intersection), else the side is unresolved. An
    /// identified `contact` ([`Contact`]) names the line its unknown is read against where
    /// `t` lies in its window; where the foot stands is decided as above.
    ///
    /// A side `read` does not ask for is not read: it holds the other's (a node at the end
    /// of a rail's piece, whose outer span is not drawn). Where the spine turns smoothly at
    /// `t` and no foot is on a crease, the two sides are one derivative, read once. The
    /// derivative is the midpoint of the enclosure; nothing here is claimed (the feet are
    /// Newton's).
    ///
    /// A chamfer held along its sections ([`Blend::held_along`], row `PF6732`) is read by
    /// differences of solved feet, each side on the spine's own piece there: the station's
    /// equations hold the sections' lengths still along `t`, so their derivative is not the
    /// feet's.
    ///
    /// # Errors
    ///
    /// [`Blend::feet_from`]'s where the feet at `t` are not found;
    /// [`StationError::SideOffPiece`] where the box about the exact feet is not proved (on a
    /// piece, or on each piece beside a crease near a foot), a foot not told from a crease
    /// lies farther than the pin's margin from it, or a side's piece at a crease is not
    /// resolved.
    pub fn feet_sides(
        &self,
        t: f64,
        seed: [Point2; 2],
        read: [bool; 2],
        contact: Option<Contact>,
    ) -> Result<([f64; 4], [[f64; 4]; 2]), StationError> {
        if self.held_along() {
            return self.feet_sides_sampled(t, feet_x(&self.feet_from(t, seed)?), read);
        }
        self.feet_sides_bounded(t, seed, read, contact)
            .map(|s| (s.x, s.sides))
    }

    /// [`Blend::feet_sides`] with what the reading may be off by (row PF5616, t2 1218zzEK
    /// (d)): [`StationSides`]' `moved`, how far the node stands from the exact feet, and
    /// `spread`, the width of each side's rate enclosure, both in the supports' parameters,
    /// for a caller to charge in model space against its allowance.
    ///
    /// # Errors
    ///
    /// As [`Blend::feet_sides`]; [`StationError::NotEnclosed`] for a chamfer held along its
    /// sections ([`Blend::held_along`]), whose rates nothing here bounds (row `PF6732`).
    pub fn feet_sides_bounded(
        &self,
        t: f64,
        seed: [Point2; 2],
        read: [bool; 2],
        contact: Option<Contact>,
    ) -> Result<StationSides, StationError> {
        if self.held_along() {
            return Err(self.lengths_unbounded(t));
        }
        let f = self.feet_from(t, seed)?;
        let [p, q] = f.uv;
        let mut x = [p.x, p.y, q.x, q.y];
        let mut near = breaks::knots_near(self, t, x);
        // an identified contact names the line its unknown is read against where `t` lies in
        // its window: the line, not the foot's place on it, which the enclosures below decide
        // like any other (t2 1218zzEK (c): a window holds the crossing, not every node in it)
        if let Some(c) = contact.filter(|c| {
            let [lo, hi] = c.window;
            lo <= t && t <= hi && (at4(x, c.unknown) - c.knot).abs() <= station::on_knot(c.knot)
        }) && let Some(slot) = near.get_mut(c.unknown)
        {
            *slot = Some((c.knot, breaks::is_crease(self, c.unknown, c.knot)));
        }
        let support_of = |i: usize| Some(i / 2);
        let first_crease = near
            .iter()
            .position(|n| n.is_some_and(|(_, crease)| crease))
            .and_then(support_of);
        let off_piece = |support: Option<usize>| StationError::SideOffPiece { t, support };
        let put = |lines: &mut station::Lines, i: usize, side: Approach, k: f64| {
            if let Some(slot) = lines.get_mut(i / 2).and_then(|l| l.get_mut(i % 2)) {
                *slot = Some((side, k));
            }
        };
        // a foot within the pin's margin of a knot line (`sm_FeetOnKnots`): each pick of the
        // pieces beside the lines, each continued across, is solved about Newton's feet, and
        // its root compared with each knot as an offset from it, `(x_i - k) + offset` with the
        // subtraction first (t2 1218zzEK (a)). The station reads ONE local foot, chosen by
        // whole picks, never per coordinate from different picks (t2 1218zzEV 1):
        // - a pick is admissible where its enclosure holds, no root lies strictly on the far
        //   side of its line, and it is coherent with Newton's foot: where it reads across
        //   any line from Newton's coordinate (strictly on one side), Newton's own pick, the
        //   same pick with every such line read on Newton's piece, must have held (failed, it
        //   is no evidence that another pick's root is Newton's foot, t2 1218zzFC; a
        //   coordinate on the knot itself is told by the signed offsets alone);
        // - a coordinate some admissible pick holds strictly inside its piece is told: one
        //   side only (both: two feet, unresolved, every line checked before any pick is
        //   dropped), and only the picks that tell every told coordinate stay;
        // - the rest are held on their lines, every remaining pick's root within the pin's
        //   margin of the knot, and the remaining picks' enclosures must meet each other and
        //   the lines: the same foot read from either piece of a line it stands on.
        let cand: Vec<(usize, f64)> = near
            .iter()
            .enumerate()
            .filter_map(|(i, n)| n.map(|(k, _)| (i, k)))
            .collect();
        let mut base = station::OFF_LINES;
        let mut moved = [0.0_f64; 4];
        // the feet held on a crease's line: each side reads the piece it moves into (a foot
        // whose Newton coordinate rounds to the knot but whose piece is told is not one)
        let mut creased: Vec<(usize, f64)> = Vec::new();
        if !cand.is_empty() {
            let unresolved = || off_piece(cand.first().and_then(|&(i, _)| support_of(i)));
            let read: Vec<Option<[Ivl; 4]>> = (0..1_usize << cand.len())
                .map(|pick| {
                    let mut lines = station::OFF_LINES;
                    for (bit, &(i, k)) in cand.iter().enumerate() {
                        put(&mut lines, i, piece_of(pick, bit), k);
                    }
                    let mut offs = station::offsets_on(self, t, x, lines)?;
                    // a line that rounds as written tells a foot only past its rounding
                    for &(i, k) in &cand {
                        let off = breaks::slip(self, i, k);
                        if off > 0.0
                            && let Some(o) = offs.get_mut(i)
                        {
                            *o = *o + Ivl::new(-off, off);
                        }
                    }
                    Some(offs)
                })
                .collect();
            // Newton's feet, which every pick's offsets are taken from
            let x0 = x;
            let Some(Picks {
                first,
                inside,
                kept: picks,
                common,
            }) = choose_picks(&cand, x0, &read)
            else {
                return Err(unresolved());
            };
            for (bit, &(i, k)) in cand.iter().enumerate() {
                if inside.get(bit).copied().unwrap_or(false) {
                    put(&mut base, i, piece_of(first, bit), k);
                    continue;
                }
                // held: the line meets the common enclosure, and each pick's root is within
                // the pin's margin of the knot
                let d = picks
                    .iter()
                    .map(|(_, offs)| rel_to_knot(&cand, x0, offs, bit).mag())
                    .fold(0.0_f64, f64::max);
                let on_line = rel_to_knot(&cand, x0, &common, bit);
                if !(on_line.lo <= 0.0 && 0.0 <= on_line.hi && d <= station::on_knot(k)) {
                    return Err(off_piece(support_of(i)));
                }
                let crease = near.get(i).copied().flatten().is_some_and(|(_, c)| c);
                if let Some(xi) = x.get_mut(i) {
                    *xi = k;
                }
                if let Some(m) = moved.get_mut(i) {
                    *m = d;
                }
                if crease {
                    creased.push((i, k));
                } else {
                    // on a smooth knot's line the two pieces share their jet
                    put(&mut base, i, Approach::Above, k);
                }
            }
        }
        let side = |s: Approach| -> Result<SideRead, StationError> {
            let sign = match s {
                Approach::Above => 1.0,
                Approach::Below => -1.0,
            };
            // the running intersection of the pieces that may hold the side (one value they
            // share, t2 1218zzEK (b)) and their hull, for the spread
            let mut common: Option<[Ivl; 4]> = None;
            let mut hull: Option<[Ivl; 4]> = None;
            let mut off_root = [0.0_f64; 4];
            for pick in 0..1_usize << creased.len() {
                let mut lines = base;
                let mut sides = Vec::with_capacity(creased.len());
                for (bit, &(i, k)) in creased.iter().enumerate() {
                    let piece = if pick >> bit & 1 == 1 {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    sides.push((i, piece));
                    put(&mut lines, i, piece, k);
                }
                let ov = station::over_point(self, t, s, x, lines)
                    .ok_or_else(|| off_piece(first_crease))?;
                let rate = feet_coefficients_on(self, Ivl::from(t), x, lines, &ov, s, 2)
                    .ok()
                    .map(|c| c.map(|ci| ci.get(1).copied().unwrap_or_else(Ivl::whole)))
                    .filter(|r| r.iter().all(|v| v.is_finite()))
                    .ok_or_else(|| off_piece(first_crease))?;
                // the rate must not point out of the piece it was read on: above, into it;
                // below, from it (a rate straddling zero gives no direction and stays)
                let out_of = sides.iter().any(|&(i, piece)| {
                    let into = match piece {
                        Approach::Above => 1.0,
                        Approach::Below => -1.0,
                    };
                    (at4i(rate, i) * Ivl::from(sign * into)).hi < 0.0
                });
                if out_of {
                    continue;
                }
                for (o, (r, xi)) in off_root.iter_mut().zip(ov.root.iter().zip(x)) {
                    *o = o.max((*r - Ivl::from(xi)).mag());
                }
                hull = Some(match hull {
                    Some(h) => core::array::from_fn(|i| at4i(h, i).hull(at4i(rate, i))),
                    None => rate,
                });
                common = Some(match common {
                    None => rate,
                    Some(c) => meet_rates(c, rate).ok_or_else(|| off_piece(first_crease))?,
                });
            }
            let (Some(c), Some(h)) = (common, hull) else {
                return Err(off_piece(first_crease));
            };
            Ok((c.map(Ivl::mid), h.map(|v| v.hi - v.lo), off_root))
        };
        // perf: where the spine turns smoothly at `t` and no foot is on a crease, the two
        // sides are the same equations on the same pieces, so one reading serves both
        let one = creased.is_empty() && self.feet_turn_smoothly(t);
        let [lo, hi] = match read {
            [true, false] => {
                let b = side(Approach::Below)?;
                [b, b]
            }
            [false, true] => {
                let a = side(Approach::Above)?;
                [a, a]
            }
            _ if one => {
                let a = side(Approach::Above)?;
                [a, a]
            }
            _ => [side(Approach::Below)?, side(Approach::Above)?],
        };
        for (m, (a, b)) in moved.iter_mut().zip(lo.2.iter().zip(hi.2)) {
            *m = m.max(*a).max(b);
        }
        Ok(StationSides {
            x,
            sides: [lo.0, hi.0],
            moved,
            spread: [lo.1, hi.1],
        })
    }

    /// The refusal of a bound on a station of a chamfer held along its sections
    /// ([`Blend::held_along`], row `PF6732`): the first support whose section's length has no
    /// enclosure.
    fn lengths_unbounded(&self, t: f64) -> StationError {
        let bends = |s: &Support| !matches!(s.surface(), Surface::Plane(_)) || s.lead().is_some();
        StationError::NotEnclosed {
            t,
            support: self.supports().iter().position(bends).unwrap_or(0),
        }
    }

    /// [`Blend::feet_sides`] for a chamfer held along its sections: each side by one-sided
    /// differences of solved feet from the node `x` ([`Blend::side_dx`]), with no bound: the
    /// run's rails owe it, `Owed::ChamferAlong`.
    fn feet_sides_sampled(
        &self,
        t: f64,
        x: [f64; 4],
        read: [bool; 2],
    ) -> Result<([f64; 4], [[f64; 4]; 2]), StationError> {
        let seed = [
            Point2::new(at4(x, 0), at4(x, 1)),
            Point2::new(at4(x, 2), at4(x, 3)),
        ];
        let near = |u: f64| self.feet_from(u, seed).map(|f| feet_x(&f));
        let side = |side: Approach| {
            self.side_dx(t, x, side, None, near)?
                .ok_or(StationError::SideOffPiece { t, support: None })
        };
        let sides = match read {
            [true, false] => side(Approach::Below).map(|b| [b, b])?,
            [false, true] => side(Approach::Above).map(|a| [a, a])?,
            _ => [side(Approach::Below)?, side(Approach::Above)?],
        };
        Ok((x, sides))
    }

    /// The feet's derivative along `t` at `t` (feet `x` there) by differences of the feet
    /// `near` solves at [`SAMPLED_STEP`] steps, in `f64` with no proof: central differences
    /// either side, but one-sided ([`Blend::side_dx`]) where a spine knot the feet turn at
    /// ([`Blend::turning_knot_between`]) lies within two steps, so the difference never reads
    /// across a turn (row PF4411): at the knot, on `side`'s piece; by one, away from it;
    /// between two, on the side with more room (row `PF6732`). `None` where that side has no
    /// step to read.
    fn sampled_dx<E>(
        &self,
        t: f64,
        x: [f64; 4],
        side: Approach,
        unit: Option<f64>,
        near: impl Fn(f64) -> Result<[f64; 4], E>,
    ) -> Result<Option<[f64; 4]>, E> {
        if self.held_along() {
            self.sampled_dx_by_sides(t, x, side, unit, near)
        } else {
            self.sampled_dx_by_breaks(t, x, side, unit, near).map(Some)
        }
    }

    /// [`Blend::sampled_dx`] of a held chamfer: a difference near a turning knot is one-sided, on
    /// the side of the nearer one, at such a knot on `side`'s, and no probe passes another
    /// ([`Blend::side_dx`]).
    fn sampled_dx_by_sides<E>(
        &self,
        t: f64,
        x: [f64; 4],
        side: Approach,
        unit: Option<f64>,
        near: impl Fn(f64) -> Result<[f64; 4], E>,
    ) -> Result<Option<[f64; 4]>, E> {
        let d = SAMPLED_STEP * (unit.unwrap_or_else(|| self.spine().unit()) + t.abs());
        let turn = |from: f64, to: f64| self.turning_knot_between(from, to);
        let one_sided = if turn(t.next_down(), t.next_up()).is_some() {
            Some(side)
        } else {
            match (turn(t, t - 2.0 * d), turn(t, t + 2.0 * d)) {
                (None, None) => None,
                (Some(lo), hi) if hi.is_none_or(|hi| hi - t >= t - lo) => Some(Approach::Above),
                _ => Some(Approach::Below),
            }
        };
        if let Some(side) = one_sided {
            return self.side_dx(t, x, side, unit, near);
        }
        let (lo, hi) = (near(t - d)?, near(t + d)?);
        Ok(Some(core::array::from_fn(|i| {
            (at4(hi, i) - at4(lo, i)) / (2.0 * d)
        })))
    }

    /// [`Blend::sampled_dx`] of a chamfer held between two planes, whose lengths are straight:
    /// where a spine knot the feet turn at lies within two steps, one-sided on the piece `t`
    /// lies on (at the knot, `side`'s), by the rule the net's knots follow there
    /// ([`breaks::one_sided`], row PF4398).
    fn sampled_dx_by_breaks<E>(
        &self,
        t: f64,
        x: [f64; 4],
        side: Approach,
        unit: Option<f64>,
        near: impl Fn(f64) -> Result<[f64; 4], E>,
    ) -> Result<[f64; 4], E> {
        let d = SAMPLED_STEP * (unit.unwrap_or_else(|| self.spine().unit()) + t.abs());
        // which way the difference reads: +1 above a turning knot (or at it from above),
        // -1 below it, none (central) away from one
        let one_sided = self
            .turning_knot_between(t - 2.0 * d, t + 2.0 * d)
            .map(|k| {
                if t > k || (t == k && side == Approach::Above) {
                    1.0
                } else {
                    -1.0
                }
            });
        let Some(s) = one_sided else {
            let (lo, hi) = (near(t - d)?, near(t + d)?);
            return Ok(core::array::from_fn(|i| {
                (at4(hi, i) - at4(lo, i)) / (2.0 * d)
            }));
        };
        let combine = |rows: &[(&[f64; 4], f64)], h: f64| -> [f64; 4] {
            core::array::from_fn(|i| rows.iter().map(|(r, c)| c * at4(**r, i)).sum::<f64>() / h)
        };
        // as the net's knots (row PF4398): the piece's own side, of the first order where
        // the farther feet are not found, the other side's where its own are not
        let side_of = |s: f64| {
            near(t + s * d).map(|n| {
                let far = near(t + 2.0 * s * d).ok();
                breaks::one_sided(&x, &n, far.as_ref(), s * d, combine)
            })
        };
        side_of(s).or_else(|e| side_of(-s).map_err(|_| e))
    }

    /// The feet's rate along `t` at `t` (feet `x` there) read on `side`: the station's equations'
    /// ([`Blend::sampled_rate`]), or for a chamfer held by its feet's distances, whose equations
    /// change along `t` by no closed form, differences of the feet `near` solves
    /// ([`Blend::sampled_dx`]), on `side` alone at the end of a run's piece (`ends`,
    /// [`Blend::side_dx`]; row `PF1992`). `None` where neither gives one.
    /// `unit` is the spine's, where the caller has read it ([`super::Spine::unit`]).
    pub(super) fn rate_on<E>(
        &self,
        t: f64,
        x: [f64; 4],
        side: Approach,
        ends: bool,
        unit: Option<f64>,
        near: impl Fn(f64) -> Result<[f64; 4], E>,
    ) -> Result<Option<[f64; 4]>, E> {
        self.rate_within(Allowance::Evaluated, t, x, side, ends, unit, near)
    }

    /// [`Blend::rate_on`], a rate on a crease held to `allowance`.
    pub(super) fn rate_within<E>(
        &self,
        allowance: Allowance,
        t: f64,
        x: [f64; 4],
        side: Approach,
        ends: bool,
        unit: Option<f64>,
        near: impl Fn(f64) -> Result<[f64; 4], E>,
    ) -> Result<Option<[f64; 4]>, E> {
        if !self.held_by_distance() {
            Ok(self.sampled_rate(allowance, t, x, side))
        } else if ends {
            self.side_dx(t, x, side, unit, near)
        } else {
            self.sampled_dx(t, x, side, unit, near)
        }
    }

    /// Whether it is a chamfer held from the edge ([`Size::from_edge`]), by its feet's distances or by
    /// one and an angle: neither has a closed rate along `t` ([`station::drift`]).
    pub(super) const fn held_by_distance(&self) -> bool {
        self.size().from_edge()
    }

    /// The feet's rate along `t` at `t` (feet `x` there, not proved), in `f64` with no proof:
    /// the station's equations `F(x, t) = 0` differentiated along the root, `J x' = -F_t`, with
    /// `J` their Jacobian in the feet at `x` ([`station::linearised`]) and `F_t` their change
    /// along `t` with the feet held at `x` ([`station::drift`]: only the spine and the size
    /// move). As the pin's `ComputePointValues` reads a trace point's tangents at the point
    /// (the normals' cross product, dropped onto each offset surface's partials), the rate
    /// reads the supports at the feet alone, on the piece each lies on ([`Patch::at`]'s home,
    /// the one above a knot line).
    ///
    /// Row PF6126: the rate was a difference of feet solved [`SAMPLED_STEP`] either side. At a
    /// foot on a support's crease (a loft face's base rim, where its ruled extension joins it
    /// at most `C1`) that difference read across the crease, and in any case it carried each
    /// Newton root's error over the step: `concave_square_loft`'s seam rounds, their rails
    /// leaving the loft's base rim, read rates off by a few percent there, and the Hermite of
    /// a span cut a hair past the march's last knot hooked (radius `1e-3` in uv against
    /// `2e-3`), on the section loop orders where the last step fell so. Here no two roots are
    /// differenced (as [`Blend::feet_sides`] reads a net's stations, row PF5616).
    ///
    /// A foot on a crease of its support (a line where its second partials take two values,
    /// [`breaks::knots_near`]) has a rate on each piece beside it: the foot is held on the line
    /// and read on each combination of the creased lines' pieces, and the first (all above
    /// first) whose rate does not point out of the pieces it was read on (from `side`: above,
    /// into them; below, from them) is the rate, as [`Blend::feet_sides`] picks a crease's
    /// piece (row PF5616). The pieces' systems differ in the creased unknowns' columns alone,
    /// so where every pick's Jacobian has one sign (no piece folds at the ball's radius)
    /// exactly one pick's rate agrees, up to the rounding of a rail running along the line.
    /// For that rail alone a pick may point out by an estimate of how uncertain its rate is: the
    /// rounding of its solve (the march's factor on a knot line, `1024 eps`, of the scale
    /// `allowance` names) and what holding the foot on the line moved it by. The one pointing out
    /// least is then the rate; a pick pointing out by more, or whose estimate is not finite, is
    /// no rate of the feet's (t2 1221zzXC).
    ///
    /// The estimate is no bound: the scale leaves out what cancels inside an entry (the plane
    /// row's two products in [`station::drift`]), a heading of the spine's own lead, which need
    /// not have the spine's speed, and the error of the inverse itself (t2 1322K).
    ///
    /// `None` where a foot or a value is missing, `J` is singular, or no pick agrees.
    pub(super) fn sampled_rate(
        &self,
        allowance: Allowance,
        t: f64,
        x: [f64; 4],
        side: Approach,
    ) -> Option<[f64; 4]> {
        let creased: Vec<(usize, f64)> = breaks::knots_near(self, t, x)
            .iter()
            .enumerate()
            .filter_map(|(i, n)| n.filter(|&(_, crease)| crease).map(|(k, _)| (i, k)))
            .collect();
        let speed = self.spine().jet::<1>(t, side).d[0].length();
        let rate = |x: [f64; 4], pieces: [Approach; 4]| -> Option<ReadRate> {
            let (_, columns) = station::linearised(self, t, x, pieces, side)?;
            let ft = station::drift(self, t, x, pieces, side)?;
            let inv = columns.inverse_of_columns()?;
            let dx: [f64; 4] = core::array::from_fn(|i| {
                inv.get(i).map_or(f64::NAN, |row| {
                    -row.iter().zip(&ft).map(|(a, b)| a * b).sum::<f64>()
                })
            });
            let terms = match allowance {
                Allowance::Summed => {
                    let mut terms = ft.map(f64::abs);
                    for (column, d) in columns.iter().zip(dx) {
                        for (m, c) in terms.iter_mut().zip(column) {
                            *m += (c * d).abs();
                        }
                    }
                    terms
                }
                // feet running along the line (row PF9706) have a rate of zero across it, from
                // terms that may each be zero to their own rounding, so each row's scale is
                // estimated from what its entries are evaluated from: a centre's row by its
                // columns' lengths, the plane's row by those times the spine's speed
                Allowance::Evaluated => {
                    let off_plane = |c: &[f64; 4]| Vec3::new(c[0], c[1], c[2]).length();
                    let moved = columns
                        .iter()
                        .zip(dx)
                        .map(|(c, d)| off_plane(c) * d.abs())
                        .fold(off_plane(&ft), |sum, m| sum + m);
                    [moved, moved, moved, ft[3].abs() + speed * moved]
                }
            };
            let rounding = inv.map(|row| {
                RATE_ROUNDING
                    * row
                        .iter()
                        .zip(&terms)
                        .map(|(r, m)| r.abs() * m)
                        .sum::<f64>()
            });
            dx.iter()
                .all(|v| v.is_finite())
                .then_some((dx, columns, rounding))
        };
        let home = [Approach::Above; 4];
        if creased.is_empty() {
            return rate(x, home).map(|(dx, ..)| dx);
        }
        let mut on = x;
        for &(i, k) in &creased {
            if let Some(xi) = on.get_mut(i) {
                *xi = k;
            }
        }
        let sign = side_sign(side);
        // the pick whose rate points out of its pieces least, by no more than its uncertainty
        let mut least: Option<(f64, [f64; 4])> = None;
        for pick in 0..1_usize << creased.len() {
            let mut pieces = home;
            for (bit, &(i, _)) in creased.iter().enumerate() {
                if let Some(p) = pieces.get_mut(i) {
                    *p = piece_of(pick, bit);
                }
            }
            let Some((dx, columns, rounding)) = rate(on, pieces) else {
                continue;
            };
            // how far out of its piece each creased unknown runs
            let out = |bit: usize, i: usize| {
                (-sign * side_sign(piece_of(pick, bit)) * at4(dx, i)).max(0.0)
            };
            let mut each = creased.iter().enumerate();
            if each.all(|(bit, &(i, _))| out(bit, i) == 0.0) {
                return Some(dx);
            }
            let Some((off, ..)) = rate(x, pieces) else {
                continue;
            };
            let mut each = creased.iter().enumerate();
            if !each.all(|(bit, &(i, _))| {
                let by = at4(rounding, i) + (at4(off, i) - at4(dx, i)).abs();
                by.is_finite() && out(bit, i) <= by
            }) {
                continue;
            }
            // in the system's own units, one for every unknown
            let speed = |i: usize| at4(columns, i).iter().map(|c| c * c).sum::<f64>().sqrt();
            let most = creased
                .iter()
                .enumerate()
                .map(|(bit, &(i, _))| out(bit, i) * speed(i))
                .fold(0.0_f64, f64::max);
            if least.is_none_or(|(o, _)| most < o) {
                least = Some((most, dx));
            }
        }
        least.map(|(_, dx)| dx)
    }

    /// The feet's derivative at `t` (feet `x` there) read on `side` alone, by the difference of
    /// the feet `near` solves a step and two steps that way, of the second order, or of the
    /// first where the farther feet are not found. A step is [`SAMPLED_STEP`], or a third of
    /// the way to the next spine knot that way the feet turn at, so both probes stay on the
    /// piece beside `t`; the difference divides by the steps the rounded parameters took (row
    /// `PF6732`). `None` where no parameter is left between `t` and that knot.
    ///
    /// # Errors
    ///
    /// `near`'s, where the feet a step away are not found: the other side's rate is never read
    /// in their place, the feet may turn at `t`.
    fn side_dx<E>(
        &self,
        t: f64,
        x: [f64; 4],
        side: Approach,
        unit: Option<f64>,
        near: impl Fn(f64) -> Result<[f64; 4], E>,
    ) -> Result<Option<[f64; 4]>, E> {
        let s = match side {
            Approach::Above => 1.0,
            Approach::Below => -1.0,
        };
        let d = SAMPLED_STEP * (unit.unwrap_or_else(|| self.spine().unit()) + t.abs());
        // looked for past the farther probe, which so is short of it
        // (one a rounding from `t` is the turn at `t` itself)
        let end = self.turning_knot_ahead(t, t + 3.0 * s * d, SIDE_ROOM);
        let step = end.map_or(d, |k| d.min((k - t).abs() / 3.0));
        let (u1, u2) = (t + s * step, t + 2.0 * s * step);
        let before = |a: f64, b: f64| s * (b - a) > 0.0;
        let on_piece = |u: f64| end.is_none_or(|k| before(u, k));
        if !(before(t, u1) && on_piece(u1)) {
            return Ok(None);
        }
        let n = near(u1)?;
        let far = if before(u1, u2) && on_piece(u2) {
            near(u2).ok()
        } else {
            None
        };
        let (h1, h2) = (u1 - t, u2 - t);
        Ok(Some(core::array::from_fn(|i| {
            let slope = |y: &[f64; 4], h: f64| (at4(*y, i) - at4(x, i)) / h;
            let a = slope(&n, h1);
            // the chords' slopes are linear in the step to the first order: run back to none
            far.as_ref()
                .map_or(a, |f| a + (a - slope(f, h2)) * (h1 / (h2 - h1)))
        })))
    }

    /// The rail's end at the station `s`: the feet's parameters and their derivative along
    /// `t`, enclosed from the station's series at the point (module docs, step 1), the spine
    /// read from `side`: from below for the end of a span, from above for the start of one
    /// (they differ at a spine's interior knot only).
    ///
    /// A chamfer held along its faces' sections ([`Blend::held_along`]) has no such series:
    /// the station's system holds its sections' lengths still along the spine, so the series'
    /// derivative leaves out how those lengths change with `t` and is not the feet's. Its knot
    /// is the sampled one ([`Blend::rail_knot_sampled`]) whoever asks (row `PF6732`).
    ///
    /// # Errors
    ///
    /// [`RailError::NoBox`] or [`RailError::NoSeries`] where the series at the point is not
    /// reached; [`RailError::KnotLine`] where the proof's box met a NURBS support's interior
    /// knot line.
    pub fn rail_knot(&self, s: &Station, side: Approach) -> Result<RailKnot, RailError> {
        if self.held_along() {
            return self.rail_knot_sampled(s, side);
        }
        let (t, x) = (s.t(), station_x(s));
        self.knot_over(s, side, station::over_met(self, Ivl::from(t), side, x))
    }

    /// [`Blend::station_from`] and [`Blend::rail_knot`] at that station, `side` as there: the
    /// same station and the same knot, bit for bit, the knot's box test at the point taken
    /// from the station's own proof, which is that test on the same boxes (row SD3), where
    /// the spine reads alike from both sides at `t`.
    ///
    /// # Errors
    ///
    /// [`Blend::station_from`]'s; the knot's are [`Blend::rail_knot`]'s.
    pub fn station_knot_from(
        &self,
        t: f64,
        seed: [Point2; 2],
        side: Approach,
    ) -> Result<(Station, Result<RailKnot, RailError>), StationError> {
        if self.held_along() {
            let st = self.station_from(t, seed)?;
            return Ok((st, self.rail_knot_sampled(&st, side)));
        }
        let [p, q] = seed;
        let (st, over) = station::solve_over(self, t, [p.x, p.y, q.x, q.y])?;
        let over = if side == Approach::Above || station::reads_alike(self, t) {
            over
        } else {
            station::over_met(self, Ivl::from(t), side, station_x(&st))
        };
        let knot = self.knot_over(&st, side, over);
        Ok((st, knot))
    }

    /// [`Blend::rail_knot`] at `s` from the box test `over` at the point.
    fn knot_over(
        &self,
        s: &Station,
        side: Approach,
        over: Result<Over, station::Miss>,
    ) -> Result<RailKnot, RailError> {
        self.knot_with_fourth(s, side, over, None)
    }

    /// The contraction of the box test over a span of `length` about the point at `t`, on the box
    /// its feet `x` sweep by their derivative `dx` ([`station::contraction_over`]).
    fn contraction_about(
        &self,
        t: f64,
        x: [f64; 4],
        dx: [f64; 4],
        held: station::Held,
        length: f64,
    ) -> Result<[f64; 2], station::Miss> {
        // no station is read past an end with no speed, and over a box across one the spine's
        // direction is no enclosure of its lead's: the rate read there went as `0.5 / |t - t0|`,
        // and the march crept toward the end by the same share of the way each step, to a stall
        // (row PF9545)
        let mut span = Ivl::new(t - 0.5 * length, t + 0.5 * length);
        if let Some(lead) = self.lead_at(t) {
            if lead.sense() > 0.0 {
                span.lo = span.lo.max(lead.t0());
            } else {
                span.hi = span.hi.min(lead.t0());
            }
        }
        let radius = core::array::from_fn(|i| sweep(0.5 * length * at4(dx, i).abs(), at4(x, i)));
        station::contraction_over(self, span, x, radius, held)
    }

    /// [`RailKnot::rate`] at `k`, read over a span short enough for its box test to pass (#2399).
    ///
    /// The knot's own rate is read over a span of one length ([`PROBE`]) whatever the spine's
    /// parameter measures, and taken to grow with the length from there on. An edge between a flat
    /// and a cone that lean toward each other is a hyperbola whose parameter runs over 0.0073
    /// along the whole edge: that span is a seventh of the edge and the box its foot sweeps on the
    /// cone 23 degrees wide, over which the cone's normal has no useful enclosure (its length
    /// between 2 and 49, for 29). The contraction there is a thousand and more, and says nothing of
    /// a short span. So the span is quartered until the contraction over it is at most 1.
    ///
    /// The knot's own rate where the test passes over its span already, where no shorter one is
    /// found, for a sampled knot, and where the probe met a knot line
    /// ([`RailKnot::rate_knot_line`]): that refusal is the march's to read.
    ///
    /// # Errors
    ///
    /// What `pay` answers; it is asked before each span is read.
    pub fn rate_shorter<E>(
        &self,
        k: &RailKnot,
        mut pay: impl FnMut() -> Result<(), E>,
    ) -> Result<f64, E> {
        if k.sampled || k.probe_met_knot_line || k.rate * PROBE <= 1.0 {
            return Ok(k.rate);
        }
        let (t, x) = (k.t(), k.x());
        let mut length = PROBE;
        for _ in 0..SHORTER_PROBES {
            length *= 0.25;
            pay()?;
            if let Ok([q, _]) = self.contraction_about(t, x, k.dx, k.held, length)
                && q <= 1.0
            {
                return Ok((q / length).min(k.rate));
            }
        }
        Ok(k.rate)
    }

    /// The same point solve with an optional fourth-order bound for an
    /// entire family. Always enclose the tangent at the new point itself.
    pub(super) fn knot_with_fourth(
        &self,
        s: &Station,
        side: Approach,
        over: Result<Over, station::Miss>,
        shared: Option<[f64; 4]>,
    ) -> Result<RailKnot, RailError> {
        let t = s.t();
        let x = station_x(s);
        let ts = Ivl::from(t);
        let ov = over.map_err(|miss| match miss {
            station::Miss::KnotLine => RailError::KnotLine { t: [t, t] },
            station::Miss::NoBox => RailError::NoBox { t: [t, t] },
        })?;
        let order = if shared.is_some() { 2 } else { FOURTH + 1 };
        let c =
            feet_coefficients(self, ts, x, &ov, side, order).map_err(|_| RailError::NoSeries {
                t: [t, t],
                past: false,
            })?;
        let coef = |i: usize, k: usize| -> Ivl {
            c.get(i)
                .and_then(|r| r.get(k))
                .copied()
                .unwrap_or_else(Ivl::whole)
        };
        let xe: [Ivl; 4] = core::array::from_fn(|i| coef(i, 0));
        let dxe: [Ivl; 4] = core::array::from_fn(|i| coef(i, 1));
        let fourth = shared.unwrap_or_else(|| core::array::from_fn(|i| coef(i, FOURTH).mag()));
        let finite =
            xe.iter().chain(&dxe).all(|v| v.is_finite()) && fourth.iter().all(|v| v.is_finite());
        if !finite {
            return Err(RailError::NoSeries {
                t: [t, t],
                past: false,
            });
        }
        let dx = dxe.map(Ivl::mid);
        let contraction = self.contraction_about(t, x, dx, ov.held, PROBE);
        let [rate, row_rate] = contraction.map_or([f64::INFINITY; 2], |q| q.map(|q| q / PROBE));
        Ok(RailKnot {
            station: KnotAt::Proved(*s),
            side,
            dx,
            rate,
            row_rate,
            probe_met_knot_line: contraction == Err(station::Miss::KnotLine),
            sampled: false,
            xe,
            dxe,
            fourth,
            held: ov.held,
            unsettled: [0.0; 4],
        })
    }

    /// How far apart the feet of the rails' end `k` stand from where the spine, read from the
    /// end's side, puts them: at a knot of the spine where its tangent turns, the station is
    /// one side's and the other's feet are elsewhere. The larger distance of the two rails, at
    /// the stored points (no proof reads it: a span's bound holds the jump at its ends); zero
    /// at a parameter that is no knot of the spine.
    #[must_use]
    pub fn rail_jump(&self, k: &RailKnot) -> f64 {
        if !self.at_spine_knot(k.t()) {
            return 0.0;
        }
        let (x, e) = (k.x(), k.xe.map(Ivl::mid));
        let mut jump = 0.0_f64;
        for (j, s) in self.supports().iter().enumerate() {
            let at = |v: [f64; 4]| {
                let uv = Point2::new(at4(v, 2 * j), at4(v, 2 * j + 1));
                s.surface().point(uv)
            };
            jump = jump.max((at(x) - at(e)).length());
        }
        jump
    }

    /// The rail's end `k`, at a knot of the spine, for the span on its other side. Where the
    /// feet's derivative is one value there (a simple knot of a cubic), what `k` encloses is
    /// that side's too, and its fourth coefficient, which only sizes a step, is kept; else
    /// [`Blend::rail_knot`] from that side, or for a sampled knot its one-sided difference
    /// on that side ([`Blend::rail_knot_sampled`], row PF4411).
    ///
    /// # Errors
    ///
    /// As [`Blend::rail_knot`].
    pub fn rail_knot_across(&self, k: &RailKnot) -> Result<RailKnot, RailError> {
        let side = match k.side {
            Approach::Below => Approach::Above,
            Approach::Above => Approach::Below,
        };
        match &k.station {
            // a sampled knot is read again on that side: off the spine's knots it may stand
            // on a support's crease, whose pieces give the rate a value per side
            _ if k.sampled && !self.held_by_distance() => self.knot_sampled(k.station, side, false),
            _ if self.feet_turn_smoothly(k.t()) => Ok(RailKnot { side, ..*k }),
            _ if k.sampled => self.knot_sampled(k.station, side, false),
            KnotAt::Proved(s) => self.rail_knot(s, side),
            // a knot solved by Newton alone is always sampled
            KnotAt::Sampled { .. } => self.knot_sampled(k.station, side, false),
        }
    }

    /// The rail's end at the station `s` as the pin's sampled trace stores it
    /// (`blend::fillet_solver`): the feet's parameters as solved and their derivative along
    /// `t` by central differences of two more solved stations (one-sided on `side`'s piece
    /// near a knot of the spine where the feet turn, [`Blend::knot_sampled`]), in `f64`,
    /// with no enclosure (each component's enclosure is the point). The fourth coefficient
    /// and the contraction rate are zero, so the march's step is set by the sampled spans'
    /// deviation alone. Research 80 `SE1j`; such a trace is recorded as `Owed::TraceAtSeam`.
    ///
    /// # Errors
    ///
    /// [`RailError::NoBox`] where a neighbouring station is not solved.
    pub fn rail_knot_sampled(&self, s: &Station, side: Approach) -> Result<RailKnot, RailError> {
        self.knot_sampled(KnotAt::Proved(*s), side, false)
    }

    /// [`Blend::rail_knot`] at the end `s` of a run's piece, which lies on `side` of it: a held
    /// chamfer's rate is read on that side alone ([`Blend::rail_knot_sampled_at_end`], row
    /// `PF1992`).
    ///
    /// # Errors
    ///
    /// As those.
    pub fn rail_knot_at_end(&self, s: &Station, side: Approach) -> Result<RailKnot, RailError> {
        if self.held_along() {
            self.rail_knot_sampled_at_end(s, side)
        } else {
            self.rail_knot(s, side)
        }
    }

    /// [`Blend::rail_knot_sampled`] at the end of a run's piece, which lies on `side` of `s`: the
    /// derivative is read on that side alone ([`Blend::side_dx`]), as the piece's stations end at
    /// `s`. On its other side they are another piece's, of other supports, where these may have
    /// none (row `PF1992`: a held chamfer's foot rolled onto a round starts on the seam, and
    /// before it lies on the face it rolled off).
    ///
    /// # Errors
    ///
    /// [`RailError::NoBox`] where the stations on that side are not solved.
    pub fn rail_knot_sampled_at_end(
        &self,
        s: &Station,
        side: Approach,
    ) -> Result<RailKnot, RailError> {
        self.knot_sampled(KnotAt::Proved(*s), side, true)
    }

    /// [`Blend::rail_knot_sampled`] at the feet Newton finds at `t` from `seed`
    /// ([`Blend::feet_from`]), with no proof: the knot of the pin's sampled trace as its
    /// `blend::fillet_solver` solves it, for the trace the caller samples (row PF3872). The
    /// feet are the same values as [`Blend::station_from`]'s from the same seed, wherever that
    /// one answers and Newton's first stop lies in the box proved there (where it does not, the
    /// station's Newton runs on to the root); [`Blend::knot_station`] proves them where a
    /// station is needed.
    ///
    /// # Errors
    ///
    /// [`Blend::feet_from`]'s; the knot's are [`Blend::rail_knot_sampled`]'s.
    pub fn rail_knot_sampled_from(
        &self,
        t: f64,
        seed: [Point2; 2],
        side: Approach,
    ) -> Result<Result<RailKnot, RailError>, StationError> {
        let near = self.feet_from(t, seed)?;
        Ok(self.knot_sampled(KnotAt::Sampled { near, seed }, side, false))
    }

    /// [`Blend::rail_knot_sampled_from`] at the end of a run's piece, which lies on `side` of
    /// `t`, the derivative read on that side alone ([`Blend::rail_knot_sampled_at_end`]).
    ///
    /// # Errors
    ///
    /// As those.
    pub fn rail_knot_sampled_from_at_end(
        &self,
        t: f64,
        seed: [Point2; 2],
        side: Approach,
    ) -> Result<Result<RailKnot, RailError>, StationError> {
        let near = self.feet_from(t, seed)?;
        Ok(self.knot_sampled(KnotAt::Sampled { near, seed }, side, true))
    }

    /// How far the knot `k`'s feet are from being a station's where the ball rests on a knot line
    /// of a support, Newton, which found them, going on over the line and back
    /// ([`station::swaps_pieces`]); 0 anywhere else.
    #[must_use]
    pub fn swaps_pieces(&self, k: &RailKnot) -> f64 {
        station::swaps_pieces(self, k.t(), k.x())
    }

    /// Whether each foot of `near` lies in its support's own parameter domain. Past it a
    /// NURBS support is its end piece's polynomial continued: Newton reads that in `f64`
    /// however far out it runs, where the continuation's values hold less and less of the
    /// support (the proof's enclosure of the station's system there widens with them, row
    /// PF4119).
    #[must_use]
    pub fn feet_in_domains(&self, near: &FeetNear) -> bool {
        self.supports().iter().zip(near.uv).all(|(s, uv)| {
            let d = s.surface().domain();
            d.u.holds(uv.x) && d.v.holds(uv.y)
        })
    }

    /// The first crease of a NURBS support ([`breaks::is_crease`]: a line where the feet's
    /// derivative along `t` takes two values) that the feet cross on the straight run from
    /// `from` to `to` (`u1, v1, u2, v2`), by the share of the way: the unknown and the knot.
    /// The one crease `from`, the station at the start of the step `over`, stands on
    /// ([`breaks::lines_at`]) is not crossed. `seen`: where an earlier try of the
    /// step ended ([`Blend::unread_turn`]); `tol`: the tolerance traced to. Where a span of
    /// the trace the caller samples ends (row PF6126).
    #[must_use]
    pub fn crease_between(
        &self,
        over: [f64; 2],
        from: [f64; 4],
        to: [f64; 4],
        seen: Option<[f64; 4]>,
        tol: f64,
    ) -> Option<(usize, f64)> {
        breaks::crease_between(self, over, from, to, seen, self.reach(over), tol)
    }

    /// The farthest the ball's centre stands off a support anywhere over `[a, b]` of the spine,
    /// on whichever side of a line of it: the size's greatest length by magnitude (a chord's or a
    /// conic's offsets may be signed), or a radius law's largest there. Infinite for a size whose offsets follow the angle between the supports (a chord
    /// width, setbacks, a distance and angle): no station's offsets bound the next one's (t2 1222zP).
    pub(super) fn reach(&self, [a, b]: [f64; 2]) -> f64 {
        match self.size() {
            Size::Constant(_) | Size::Offsets(_) | Size::Chords(_) => self.size().farthest().mm(),
            Size::Law(law) if law.measure() == Measure::Radius => {
                law.range(a, b).map_or(f64::INFINITY, Ivl::mag)
            }
            Size::ChordWidth(_) | Size::Setbacks(_) | Size::Angled { .. } | Size::Law(_) => {
                f64::INFINITY
            }
        }
    }

    /// Whether a foot of the station `x` at `t` stands on a crease of its support
    /// ([`breaks::knots_near`]): a sampled knot there has a rate per side
    /// ([`Blend::rail_knot_across`]).
    #[must_use]
    pub fn on_crease(&self, t: f64, x: [f64; 4]) -> bool {
        breaks::knots_near(self, t, x)
            .iter()
            .any(|n| n.is_some_and(|(_, crease)| crease))
    }

    /// Whether the foot of unknown `i` (`u1, v1, u2, v2`) of the station `x` at `t` stands on
    /// its support's knot line `k` ([`breaks::lines_at`]): where a step aimed at the line
    /// [`Blend::crease_between`] names has met it.
    #[must_use]
    pub fn on_line(&self, t: f64, x: [f64; 4], (i, k): (usize, f64)) -> bool {
        at4(breaks::lines_at(self, t, x), i) == Some(k)
    }

    /// The step `h` from the knot `k` (of either sign along the spine) cut where either
    /// rail's first-order prediction ([`RailKnot::ahead`]) leaves its support's extended
    /// domain, as the pin clips a fillet trace's step to the domains it traces over
    /// (`SmFilletSolver::StepSolve`, `Extent2d::ClipLine`). `0` where a rail stands on or
    /// past that domain's boundary and the step leaves it: the pin's boundary hit, which ends
    /// the trace there (row PF5642). Only the supports `which` says are clipped, and a bound
    /// that would cut the step to one `left_out` holds of is passed over: that bound alone,
    /// so another of the same support, further on, still cuts the step (row PF7426).
    ///
    /// The extended domain is the whole support's, grown by `share` of its
    /// size at each corner: the pin grows its base surface's natural domain
    /// (`SetupOffsetExtension` on `natural_uv_domain_if_built`), the face's whole surface.
    /// A piece the march cut at a knot line ([`Blend::piece`]) is part of that surface,
    /// often a sliver of it between two close knots, and its own domain grown by half its
    /// size is no domain the pin traces over: hell.sc F21's round of edge 134 has its rail
    /// on the F20 chamfer's net (u over 13.93..15.716) leave its face at 15.5297 on the
    /// piece over 15.700..15.716, whose own box ends 0.008 past the face, where the pin's
    /// ends 0.89 past it (row PF5642).
    ///
    /// `share` is the growth's share of the domain, per march: [`SURFACE_EXTENSION`], or the
    /// whole domain on a run traced on to where a rail ends (row PF6877).
    ///
    /// The clip also names the bound that cut the step last ([`ExtensionLimit`]), as the pin
    /// keeps the surface index and the iso side its clipped step lands on: support 0's axes
    /// first, then support 1's, each `u` then `v`, each cutting what the one before left.
    ///
    /// The domains `wider` stand in place of the extended ones where given (row PF1992: a flat
    /// patch carried on to where the trace expects its rail to cross another blend's,
    /// `scx_blend`'s `trace::room`).
    /// With `past.runs_on` (row PF7341: the trace is asked past the end of a support, down the other
    /// rail's face), the trace's tolerance, a direction a NURBS support is extruded along is bounded
    /// where the net carried on would no longer be that extrusion within it
    /// ([`NurbsSurface::extruded_past`]): nowhere for an exact one, as for a
    /// plane; for any other, as far as that length beside the support's own domain and no
    /// farther than the grown domain elsewhere ([`run_on_strip`]).
    #[must_use]
    pub fn clip_to_extension(
        &self,
        k: &RailKnot,
        h: f64,
        which: [bool; 2],
        wider: [Option<[[f64; 2]; 2]>; 2],
        left_out: impl Fn(f64) -> bool,
        past: Past,
    ) -> ExtensionClip {
        let at = k.near().uv.map(|p| [p.x, p.y]);
        let ahead = k.ahead(h).map(|q| [q.x, q.y]);
        let [d0, d1] = self.step_domains(at, ahead, past);
        let [w0, w1] = wider;
        clip_to_domains(
            [w0.unwrap_or(d0), w1.unwrap_or(d1)],
            at,
            ahead,
            h,
            which,
            left_out,
        )
    }

    /// [`Blend::clip_to_extension`] against the given domains, both rails clipped: the run on
    /// past a net's open end, whose supports' domains are grown by the trace's reach as well
    /// (the pin's `reaching_extension`, row PF1992; `scx_blend`'s `trace::room`).
    #[must_use]
    pub fn clip_within(&self, k: &RailKnot, h: f64, domains: [[[f64; 2]; 2]; 2]) -> ExtensionClip {
        let at = k.near().uv.map(|p| [p.x, p.y]);
        let ahead = k.ahead(h).map(|q| [q.x, q.y]);
        clip_to_domains(domains, at, ahead, h, [true, true], |_| false)
    }

    /// Each support's extended domain, `[u, v]` each `[lo, hi]` ([`Blend::clip_to_extension`]):
    /// the whole support's (before any cut at a knot line), grown as the pin grows its base
    /// surface's natural domain ([`extended`]).
    #[must_use]
    pub fn trace_domains(&self, share: f64) -> [[[f64; 2]; 2]; 2] {
        self.whole_supports()
            .each_ref()
            .map(|s| extended(s.surface(), share))
    }

    /// [`Blend::trace_domains`] grown by `past.share`; with `past.runs_on`, the one that holds for
    /// the step from the feet `at` toward `ahead` ([`carried_on`]).
    fn step_domains(
        &self,
        at: [[f64; 2]; 2],
        ahead: [[f64; 2]; 2],
        past: Past,
    ) -> [[[f64; 2]; 2]; 2] {
        let [s0, s1] = self.whole_supports().each_ref().map(Support::surface);
        let ([p0, p1], [q0, q1]) = (at, ahead);
        let Past { share, runs_on } = past;
        [(s0, p0, q0), (s1, p1, q1)].map(|(s, p, q)| match (s, runs_on) {
            (Surface::Nurbs(n), Some(tol)) => carried_on(n, extended(s, share), tol, p, q),
            _ => extended(s, share),
        })
    }

    /// The proved station of the knot `k`: its own, or for a knot solved by Newton alone
    /// ([`Blend::rail_knot_sampled_from`]) [`Blend::station_from`] from the same seed: the
    /// same values, bit for bit, the proof added, except where Newton stopped outside the box
    /// proved there and the station ran on to the same root.
    ///
    /// # Errors
    ///
    /// [`Blend::station_from`]'s.
    pub fn knot_station(&self, k: &RailKnot) -> Result<Station, StationError> {
        match &k.station {
            KnotAt::Proved(s) => Ok(*s),
            KnotAt::Sampled { near, seed } => self.station_from(near.t, *seed),
        }
    }

    /// [`Blend::rail_knot_sampled`] at `at`, the spine read from `side`. The derivative is
    /// the feet's rate the station's equations give at the feet ([`Blend::sampled_rate`]), as
    /// the pin's `ComputePointValues` reads its trace point's tangents from the point itself.
    /// A held chamfer's ([`Blend::rate_on`]) is read between solved feet, at the end of a run's
    /// piece (`ends`) on `side` alone ([`Blend::rail_knot_sampled_at_end`]).
    ///
    /// The knot's stored feet are the station's, read from above, on both sides, so the rail is
    /// one curve. Where the spine reads otherwise from below (a joint of two edges' curves,
    /// which meet within the edges' accuracy) the end of the piece below also keeps the feet that
    /// piece has there, as a proved knot's enclosure does ([`Blend::rail_jump`]).
    fn knot_sampled(&self, at: KnotAt, side: Approach, ends: bool) -> Result<RailKnot, RailError> {
        let near = match &at {
            KnotAt::Proved(s) => s.near(),
            KnotAt::Sampled { near, .. } => *near,
        };
        let t = near.t;
        let none = RailError::NoBox { t: [t, t] };
        let x = feet_x(&near);
        let turns = side == Approach::Below
            && !self.held_by_distance()
            && self.at_spine_knot(t)
            && !station::reads_alike(self, t);
        let own = if turns {
            feet_x(&station::feet_on_side(self, t, x, side).map_err(|_| none)?)
        } else {
            x
        };
        // a held chamfer's neighbours, solved as the pin's are, in `f64` with no proof (row
        // PF3856)
        let near = |u: f64| {
            station::feet_from(self, u, x)
                .map(|st| feet_x(&st))
                .map_err(|_| none)
        };
        let dx = self.rate_on(t, own, side, ends, None, near)?.ok_or(none)?;
        self.knot_with(at, side, own, dx)
    }

    /// The sampled knot at `at`, its feet `x` and their derivative `dx` read on `side`.
    fn knot_with(
        &self,
        at: KnotAt,
        side: Approach,
        x: [f64; 4],
        dx: [f64; 4],
    ) -> Result<RailKnot, RailError> {
        let t = match &at {
            KnotAt::Proved(s) => s.t(),
            KnotAt::Sampled { near, .. } => near.t,
        };
        if !dx.iter().all(|v| v.is_finite()) {
            return Err(RailError::NoBox { t: [t, t] });
        }
        // perf: a held chamfer's sampled knot reads its held lengths once more here (two
        // section quadratures), row PF5703
        let (held, unsettled) = station::held_reading(self, t, x);
        Ok(RailKnot {
            station: at,
            side,
            dx,
            rate: 0.0,
            row_rate: 0.0,
            probe_met_knot_line: false,
            sampled: true,
            xe: x.map(Ivl::from),
            dxe: dx.map(Ivl::from),
            fourth: [0.0; 4],
            held,
            unsettled,
        })
    }

    /// Where a held chamfer that narrows into the end `to` of its spine ([`Blend::narrowing_to`])
    /// starts to, on the way there from its station at `from` (Newton from `seed`): the first
    /// station whose distances the wedge limits ([`station::Held::Tapered`]). Before it the feet stand at
    /// their distances and past it at the ends of the widest chord clear of the faces, so the
    /// rails turn a corner there and no one span of theirs runs across it (row `PF1992`: a rail
    /// that narrows runs along the wall's own ruling, which it left by 4e-5 where a cubic was
    /// fitted over the corner). `None` where the stations do not change over before their feet
    /// come within `tol` of each other, or one on the way is not found. Sampled, as the stations
    /// are (`Owed::ChamferAlong`): a change and back between two of them is not seen.
    // perf: PF1992, up to 160 stations solved without proof and one more a width of the edge
    // walked, once a narrowing end of an edge
    #[must_use]
    pub fn narrows_from(&self, from: f64, to: f64, seed: [Point2; 2], tol: f64) -> Option<f64> {
        match self.narrowing_into(from, to, seed, tol)? {
            Narrowing::From(t) => Some(t),
            Narrowing::Never => None,
        }
    }

    /// [`Blend::narrows_from`], with the chamfer that keeps its distances all the way to the end
    /// told from one not read: `None` where a station is not found, the first one is limited
    /// already, or the feet come within `tol` of each other. Where the faces of a convex edge turn
    /// tangent the chord lies inside the part, so the chamfer is as wide there as anywhere
    /// (row `PF1992`: the outer half of a mitred elbow's joint).
    #[must_use]
    pub fn narrowing_into(
        &self,
        from: f64,
        to: f64,
        seed: [Point2; 2],
        tol: f64,
    ) -> Option<Narrowing> {
        let station = |t: f64, seed: [Point2; 2]| {
            let feet = self.feet_from(t, seed).ok()?;
            // which foot's face the chord touches is no change: between two walls alike it touches
            // both, and rounding names one
            let full = match station::held_picked(self, t, feet_x(&feet)) {
                station::Held::Chords => true,
                station::Held::Tapered(_) => false,
                station::Held::Read => return None,
            };
            Some((feet.uv, full))
        };
        let width = |uv: [Point2; 2]| {
            let [p, q] = self.supports();
            (p.surface().point(uv[0]) - q.surface().point(uv[1])).length()
        };
        let wide = |uv: [Point2; 2]| width(uv) > tol;
        // the station at `b` from the feet at `a`: no step along the edge is longer than the
        // chamfer is wide, and each starts from the feet carried along by the edge's own move. From
        // feet more than a width off, Newton went to another root (an elbow's chamfer of 0.5)
        let reached = |a: f64, b: f64, uv: [Point2; 2]| {
            let on = |t: f64| self.spine().point(t);
            let count = ((on(b) - on(a)).length() / width(uv)).ceil();
            let count = count.clamp(1.0, f64::from(MOST_CARRIED));
            let (mut t, mut found) = (a, (uv, true));
            for i in (1..=MOST_CARRIED).take_while(|&i| f64::from(i) <= count) {
                let next = if f64::from(i) < count {
                    a + (b - a) * f64::from(i) / count
                } else {
                    b
                };
                found = station(next, self.carried(found.0, on(next) - on(t))?)?;
                t = next;
            }
            Some(found)
        };
        let (mut at, (mut uv, true)) = (from, station(from, seed)?) else {
            return None;
        };
        let mut left = 1.0;
        for _ in 0..NARROWING_STEP.1 {
            left *= NARROWING_STEP.0;
            let t = to + (from - to) * left;
            let (next, full) = reached(at, t, uv)?;
            if !wide(next) {
                return None;
            }
            if full {
                (at, uv) = (t, next);
                continue;
            }
            // read again past it: near the end, where the chord and the faces part by rounding,
            // a station may read either way
            let past = to + (t - to) * NARROWING_STEP.0;
            if reached(t, past, next)?.1 {
                return None;
            }
            let (mut lo, mut hi) = (at, t);
            for _ in 0..NARROWING_HALVINGS {
                let mid = 0.5 * (lo + hi);
                if mid == lo || mid == hi {
                    break;
                }
                let (feet, full) = reached(lo, mid, uv)?;
                if full {
                    (lo, uv) = (mid, feet);
                } else {
                    hi = mid;
                }
            }
            return Some(Narrowing::From(hi));
        }
        Some(Narrowing::Never)
    }

    /// The feet `uv` moved by `by`, each in its support's tangent plane. `None` at a point of a
    /// support with no two partials.
    fn carried(&self, uv: [Point2; 2], by: Vec3) -> Option<[Point2; 2]> {
        let moved = |s: &Support, at: Point2| {
            let j = s.surface().jet::<1>(at, SAMPLED_SIDE);
            let (u, v) = (j.get(1, 0)?, j.get(0, 1)?);
            let (uu, mixed, vv) = (u.dot(u), u.dot(v), v.dot(v));
            let det = uu * vv - mixed * mixed;
            let (bu, bv) = (u.dot(by), v.dot(by));
            let step = [(bu * vv - bv * mixed) / det, (bv * uu - bu * mixed) / det];
            (det > 0.0 && step.iter().all(|x| x.is_finite()))
                .then(|| Point2::new(at.x + step[0], at.y + step[1]))
        };
        let [s1, s2] = self.supports();
        Some([moved(s1, uv[0])?, moved(s2, uv[1])?])
    }

    /// Where between the knots `a` and `b` a held chamfer passes from one of its stations' systems to
    /// another ([`station::Held`]: its distances, or the widest chord clear of a face), from
    /// either side ([`TURN_HALVINGS`]); none where both knots solve the same one. Its rails
    /// turn a corner there, which one cubic over the span is farthest from.
    // perf: PF7444, 16 stations solved without proof, only on the span or two a run whose chamfer
    // starts to narrow holds
    fn turn_between(&self, a: &RailKnot, b: &RailKnot) -> impl Iterator<Item = f64> {
        let turns =
            a.held != b.held && a.held != station::Held::Read && b.held != station::Held::Read;
        let (mut lo, mut hi) = (a.t(), b.t());
        if turns {
            for _ in 0..TURN_HALVINGS {
                let mid = 0.5 * (lo + hi);
                let Ok(near) = station::feet_from(self, mid, hermite(a, b, mid)) else {
                    break;
                };
                if station::held_picked(self, mid, feet_x(&near)) == a.held {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
        }
        turns.then_some([lo, hi]).into_iter().flatten()
    }

    /// The span of both rails between the knots `a` and `b` as the pin's sampled trace
    /// fits it: the cubic Hermite rails through the knots, their deviation the largest
    /// distance in uv from the stations solved at [`SAMPLED_AT`] across the span (doubled), at a joint
    /// of the spine how far the stored end stands from the span's own feet there, and
    /// twice what a held chamfer's stations are off by rounding ([`station::held_reading`]), one more
    /// station read at each side of a corner its rails turn there ([`Blend::turn_between`]),
    /// each rail's cell its Bézier control hull widened by that deviation, and the bound
    /// in space the deviation through the support's partials at the span's middle. Nothing
    /// is enclosed; research 80 `SE1j`.
    ///
    /// # Errors
    ///
    /// [`RailError::Order`] unless `a.t() < b.t()`; [`RailError::NoBox`] where a station
    /// across the span is not solved or the cell is empty.
    pub fn rail_span_sampled(&self, a: &RailKnot, b: &RailKnot) -> Result<RailSpan, RailError> {
        let t = [a.t(), b.t()];
        if !(a.t() < b.t() && b.t().is_finite() && a.t().is_finite()) {
            return Err(RailError::Order { t });
        }
        let h = b.t() - a.t();
        let (xa, xb) = (a.x(), b.x());
        let stored: [[f64; 4]; 4] = [
            xa,
            core::array::from_fn(|i| at4(xa, i) + h / 3.0 * at4(a.dx, i)),
            core::array::from_fn(|i| at4(xb, i) - h / 3.0 * at4(b.dx, i)),
            xb,
        ];
        // The stations are the span's own piece's, so its fit is measured between that piece's
        // feet at the ends. The stored curve stands off that fit by at most the ends' jumps (the
        // points' weights are at least zero and sum to one). Measured against the stored
        // curve, a jump counted twice, at every length: 2.7e-6 at a joint of two fitted edges
        // read 5.4e-6 against 5e-6 and stopped the march there (row PF6126).
        let own = [a, b].map(|k| k.xe.map(Ivl::mid));
        let jump: [f64; 4] = core::array::from_fn(|i| {
            let [oa, ob] = own.map(|o| at4(o, i));
            (oa - at4(xa, i)).abs().max((ob - at4(xb, i)).abs())
        });
        let mut deviation = [0.0_f64; 4];
        for u in (SAMPLED_AT.map(|f| a.t() + f * h).into_iter()).chain(self.turn_between(a, b)) {
            let fit = hermite_of(t, own, [a.dx, b.dx], u);
            // solved as the pin's are, in `f64` with no proof (row PF3856)
            let st = station::feet_from(self, u, fit).map_err(|_| RailError::NoBox { t })?;
            let x = feet_x(&st);
            for (i, dv) in deviation.iter_mut().enumerate() {
                *dv = dv.max(2.0 * (at4(x, i) - at4(fit, i)).abs());
            }
        }
        for (dv, j) in deviation.iter_mut().zip(jump) {
            *dv += j;
        }
        // row PF7444: the stations the fit is measured at, and the one it is asked about, are each
        // known to their rounding alone. Towards an end where the faces turn tangent it grows as
        // the angle falls, so it is largest at one of the knots
        let fitted = deviation;
        for (i, dv) in deviation.iter_mut().enumerate() {
            *dv += 2.0 * at4(a.unsettled, i).max(at4(b.unsettled, i));
        }
        if !deviation.iter().all(|d| d.is_finite()) {
            return Err(RailError::NoBox { t });
        }
        let mid = hermite(a, b, 0.5 * (a.t() + b.t()));
        let mut cells = [None, None];
        let mut bound = [f64::INFINITY; 2];
        let mut fit = [f64::INFINITY; 2];
        for (j, (support, (cell, (bd, ft)))) in self
            .supports()
            .iter()
            .zip(cells.iter_mut().zip(bound.iter_mut().zip(fit.iter_mut())))
            .enumerate()
        {
            let (iu, iv) = (2 * j, 2 * j + 1);
            let span_of = |i: usize| {
                let (lo, hi) = stored
                    .iter()
                    .map(|c| at4(*c, i))
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
                        (l.min(v), h.max(v))
                    });
                (lo - at4(deviation, i), hi + at4(deviation, i))
            };
            let ((u0, u1), (v0, v1)) = (span_of(iu), span_of(iv));
            *cell = Extent2d::from_bounds(u0, v0, u1, v1);
            let uv = Point2::new(at4(mid, iu), at4(mid, iv));
            let jet = support.surface().jet::<1>(uv, SAMPLED_SIDE);
            let len = |p: Option<Vec3>| p.map_or(f64::INFINITY, Vec3::length);
            let [su, sv] = [len(jet.get(1, 0)), len(jet.get(0, 1))];
            let reaches = |dev: [f64; 4]| su * at4(dev, iu) + sv * at4(dev, iv);
            (*bd, *ft) = (reaches(deviation), reaches(fitted));
        }
        let ctrl = |j: usize| -> [Point2; 4] {
            stored.map(|s| Point2::new(at4(s, 2 * j), at4(s, 2 * j + 1)))
        };
        match cells {
            [Some(c0), Some(c1)] if bound.iter().all(|b| b.is_finite()) => Ok(RailSpan {
                t,
                controls: [ctrl(0), ctrl(1)],
                cells: [c0, c1],
                deviation,
                bound,
                fit,
            }),
            _ => Err(RailError::NoBox { t }),
        }
    }

    /// The certified span of both rails between the knots `a` and `b` (module docs).
    ///
    /// # Errors
    ///
    /// [`RailError::Order`] unless `a.t() < b.t()`; [`RailError::NoBox`],
    /// [`RailError::KnotLine`], [`RailError::NoSeries`] or [`RailError::Branch`] where the
    /// certificate is not reached: [`RailError::NoSeries`] always for a knot whose derivative
    /// is sampled ([`Blend::rail_knot_sampled`]) and for a chamfer held along its sections
    /// ([`Blend::held_along`], row `PF6732`), which [`Blend::rail_span_sampled`] spans.
    pub fn rail_span(&self, a: &RailKnot, b: &RailKnot) -> Result<RailSpan, RailError> {
        self.span_by(a, b, None, None)
    }

    /// [`Blend::rail_span`] for a span with one end at `joint`'s parameter: the span's
    /// deviation widened by what the joint owes (its [`JointEnd::by`]), and the crossed
    /// unknown's rate proved of the joint's sign over the span's box, so the rail crosses
    /// the line once, at the joint ([`Blend::rail_joint`]).
    ///
    /// # Errors
    ///
    /// As [`Blend::rail_span`]; [`RailError::KnotLine`] where neither end is at the joint or
    /// the crossed unknown's rate is not proved of the joint's sign.
    pub fn rail_span_at(
        &self,
        a: &RailKnot,
        b: &RailKnot,
        joint: &JointEnd,
    ) -> Result<RailSpan, RailError> {
        if !(a.t() == joint.t || b.t() == joint.t) {
            return Err(RailError::KnotLine { t: [a.t(), b.t()] });
        }
        self.span_by(a, b, Some(joint), None)
    }

    /// A prepared proof may only be supplied by [`super::RadiusKnots::span`] for
    /// its own two certified endpoints on this very constant-radius blend.
    pub(super) fn span_by(
        &self,
        a: &RailKnot,
        b: &RailKnot,
        joint: Option<&JointEnd>,
        prepared: Option<&super::RadiusKnots<'_>>,
    ) -> Result<RailSpan, RailError> {
        let t = [a.t(), b.t()];
        if !(a.t() < b.t() && b.t().is_finite() && a.t().is_finite()) {
            return Err(RailError::Order { t });
        }
        // row PF6732: a derivative read by differences encloses nothing, and a held chamfer's
        // series is not its feet's
        if a.sampled || b.sampled || self.held_along() {
            return Err(RailError::NoSeries { t, past: false });
        }
        // one polynomial piece of the spine, each end's series that piece's
        let ends_at = [a.t(), b.t()].map(|t| breaks::at_spine_knot(self.spine(), t));
        if (ends_at[0] && a.side == Approach::Below)
            || (ends_at[1] && b.side == Approach::Above)
            || breaks::spine_knots(self.spine(), a.t(), b.t())
                .next()
                .is_some()
        {
            return Err(RailError::SpineKnot { t });
        }
        let h = b.t() - a.t();
        let (xa, xb) = (a.x(), b.x());
        let mid = hermite(a, b, 0.5 * (a.t() + b.t()));
        // the span's box is read with the formulas of the arcs that hold its middle; an end
        // on another arc is carried to them
        let homes = breaks::homes(self, mid);
        let carried = |k: &RailKnot, x: [f64; 4]| -> Option<[[Ivl; 4]; 3]> {
            let from = breaks::homes(self, x);
            let (xe, dxe) = breaks::carried(homes, from, k.xe, k.dxe)?;
            let one = [Ivl::from(1.0); 4];
            let (proved, _) = breaks::carried(homes, from, k.station()?.proved(), one)?;
            Some([xe, dxe, proved])
        };
        let ([axe, adxe, aproved], [bxe, bdxe, bproved]) = carried(a, xa)
            .zip(carried(b, xb))
            .ok_or(RailError::NoSeries { t, past: false })?;
        // the stored Bézier coefficients and the exact Hermite data's, enclosed
        let stored: [[f64; 4]; 4] = [
            xa,
            core::array::from_fn(|i| at4(xa, i) + h / 3.0 * at4(a.dx, i)),
            core::array::from_fn(|i| at4(xb, i) - h / 3.0 * at4(b.dx, i)),
            xb,
        ];
        let hi = Ivl::from(b.t()) - Ivl::from(a.t());
        let h3 = hi / Ivl::from(3.0);
        let exact: [[Ivl; 4]; 4] = [
            axe,
            core::array::from_fn(|i| at4i(axe, i) + h3 * at4i(adxe, i)),
            core::array::from_fn(|i| at4i(bxe, i) - h3 * at4i(bdxe, i)),
            bxe,
        ];
        let mut gap = [0.0_f64; 4];
        for (s, e) in stored.iter().zip(&exact) {
            for (g, (&sv, &ev)) in gap.iter_mut().zip(s.iter().zip(e)) {
                *g = g.max((Ivl::from(sv) - ev).mag());
            }
        }

        // the span's box, its series, and the branch
        // the margin stops at a knot of the spine: past it the box would hold another piece's
        // derivatives; and at a spine end with no speed (row `PF1246`): past it the plane
        // is read square to `C'`, which is zero there
        let still = |t: f64| self.lead_at(t).is_some_and(|l| l.t0() == t);
        let margin = |at: bool, t: f64| if at || still(t) { 0.0 } else { h * MARGIN };
        let ts = Ivl::new(
            a.t() - margin(ends_at[0], a.t()),
            b.t() + margin(ends_at[1], b.t()),
        );
        let radius: [f64; 4] = core::array::from_fn(|i| {
            let (p, q) = (at4i(aproved, i), at4i(bproved, i));
            let m = at4(mid, i);
            sweep(
                (p.lo.min(q.lo) - m).abs().max((p.hi.max(q.hi) - m).abs()),
                m,
            )
        });
        let held = RailKnot::held_between(a, b);
        let local;
        let ov = if let Some(family) = prepared {
            let (over, _, run) = family.proof();
            // Use the same support pieces throughout. Both endpoint
            // stations must still pass the ordinary branch test below.
            if joint.is_some()
                || !(run.lo <= ts.lo && ts.hi <= run.hi)
                || !interval_box::within(&mid.map(Ivl::from), &over.region)
            {
                return Err(RailError::NoBox { t });
            }
            over
        } else {
            local = match station::over_box_met(self, ts, mid, radius, held) {
                Ok(ov) => ov,
                Err(miss) => {
                    return Err(
                        if miss == station::Miss::KnotLine || self.crosses(xa, xb, mid) {
                            RailError::KnotLine { t }
                        } else {
                            RailError::NoBox { t }
                        },
                    );
                }
            };
            &local
        };
        // the ends' stations on the run's branch: each proved inside the box the run's
        // test ran on, where the run's system has one root (its tight enclosure `root` can
        // be narrower than a station's own in a component that does not move)
        if ![aproved, bproved]
            .iter()
            .all(|at| interval_box::within(at, &ov.region))
        {
            return Err(RailError::Branch { t });
        }
        let fourth = if let Some(family) = prepared {
            family.proof().1
        } else {
            let c = feet_coefficients(self, ts, mid, ov, Approach::Above, FOURTH + 1).map_err(
                |why| {
                    let past = match why {
                        Unenclosed::Normal(i) => self.supports().get(i).is_some_and(|sup| {
                            let r = |k: usize| at4i(ov.region, 2 * i + k);
                            breaks::past_domain(sup.surface(), r(0), r(1))
                        }),
                        Unenclosed::Other => false,
                    };
                    RailError::NoSeries { t, past }
                },
            )?;
            if let Some(j) = joint {
                let rate = c
                    .get(j.index)
                    .and_then(|r| r.get(1))
                    .copied()
                    .unwrap_or_else(Ivl::whole);
                if !(j.sign * rate.lo > 0.0 && j.sign * rate.hi > 0.0) {
                    return Err(RailError::KnotLine { t });
                }
            }
            core::array::from_fn(|i| {
                c.get(i)
                    .and_then(|r| r.get(FOURTH))
                    .map_or(f64::INFINITY, |v| v.mag())
            })
        };
        let h4 = (hi.sqr().sqr() / Ivl::from(16.0)).hi;
        let deviation: [f64; 4] = core::array::from_fn(|i| {
            let x4 = at4(fourth, i);
            let series = Ivl::from(at4(gap, i)) + Ivl::from(h4) * Ivl::from(x4);
            // the exact foot stays in the box proved over the span, and the stored cubic among
            // its coefficients, so neither leaves the box that holds both (row PF10326). Between
            // two knots of the spine a rounding apart the fourth derivative is the rounding of
            // the curve's stored points over that length to the fourth, and `h^4` of it the same
            // however short a step is
            let root = at4i(ov.root, i);
            let (lo, hi) = (stored.iter().map(|c| at4(*c, i)))
                .fold((root.lo, root.hi), |(lo, hi), c| (lo.min(c), hi.max(c)));
            let both = Ivl::from(hi) - Ivl::from(lo);
            let own = if both.hi < series.hi { both } else { series };
            // where the foot's parameter on the home arc runs past the arc's end, how far its
            // own parameter is from it
            let moved = homes.get(i).copied().flatten().map_or(0.0, |h| {
                let reach = stored.iter().map(|c| at4(*c, i));
                let x = Ivl::new(
                    (Ivl::from(reach.clone().fold(f64::INFINITY, f64::min)) - own).lo,
                    (Ivl::from(reach.fold(f64::NEG_INFINITY, f64::max)) + own).hi,
                );
                let r = at4i(ov.root, i);
                h.moved(Ivl::new(x.lo.max(r.lo), x.hi.min(r.hi)))
            });
            // a debt only where one is owed: adding a zero still rounds up
            let own = if moved > 0.0 {
                own + Ivl::from(moved)
            } else {
                own
            };
            joint.map_or(own, |j| own + Ivl::from(at4(j.by, i))).hi
        });
        if !deviation.iter().all(|d| d.is_finite()) {
            return Err(RailError::NoSeries { t, past: false });
        }

        let (cells, bound) = self.cells_and_bound(ov, mid, homes, deviation, t)?;
        let ctrl = |j: usize| -> [Point2; 4] {
            stored.map(|s| Point2::new(at4(s, 2 * j), at4(s, 2 * j + 1)))
        };
        Ok(RailSpan {
            t,
            controls: [ctrl(0), ctrl(1)],
            cells,
            deviation,
            bound,
            fit: bound,
        })
    }

    /// Per rail, a uv box holding the exact foot's parameters at every `t` of `sub` (inside
    /// the span `a..b`, Krawczyk's test seeded at the stored rails' middle); `None` where it
    /// is not proved, as for every chamfer held along its sections ([`Blend::held_along`], row
    /// `PF6732`: the box test holds the lengths they take at the box's middle), whose boxes are
    /// [`Blend::rail_cells_sampled`]'s. The trace reads it against the faces.
    #[must_use]
    pub fn rail_cells(&self, a: &RailKnot, b: &RailKnot, sub: [f64; 2]) -> Option<[Extent2d; 2]> {
        if self.held_along() {
            return None;
        }
        self.cells_about(a, b, sub)
    }

    /// [`Blend::rail_cells`] with no proof, for a chamfer held along its sections: the box its
    /// station is found in with the lengths held as at the middle of `sub`, grown to the
    /// interpolated feet at both ends.
    #[must_use]
    pub fn rail_cells_sampled(
        &self,
        a: &RailKnot,
        b: &RailKnot,
        sub: [f64; 2],
    ) -> Option<[Extent2d; 2]> {
        let ends = sub.map(|t| RailKnot::between(a, b, t));
        let [r1, r2] = self.cells_about(a, b, sub)?;
        let grown = |cell: Extent2d, k: usize| {
            let feet = ends.map(|e| e.get(k).copied().unwrap_or(Point2::ORIGIN));
            let (lo, hi) = (cell.min(), cell.max());
            let [p, q] = feet;
            Extent2d::from_bounds(
                lo.x.min(p.x).min(q.x),
                lo.y.min(p.y).min(q.y),
                hi.x.max(p.x).max(q.x),
                hi.y.max(p.y).max(q.y),
            )
        };
        Some([grown(r1, 0)?, grown(r2, 1)?])
    }

    /// The boxes of [`Blend::rail_cells`], proved but for a held chamfer's.
    fn cells_about(&self, a: &RailKnot, b: &RailKnot, sub: [f64; 2]) -> Option<[Extent2d; 2]> {
        let [lo, hi] = sub;
        if !(lo <= hi) {
            return None;
        }
        let mid = hermite(a, b, 0.5 * (lo + hi));
        let (xl, xh) = (hermite(a, b, lo), hermite(a, b, hi));
        let radius: [f64; 4] = core::array::from_fn(|i| {
            let m = at4(mid, i);
            sweep((at4(xl, i) - m).abs().max((at4(xh, i) - m).abs()), m)
        });
        let held = RailKnot::held_between(a, b);
        let ov = station::over_box(self, Ivl::new(lo, hi), mid, radius, held)?;
        let mut root = ov.root;
        for (x, h) in root.iter_mut().zip(breaks::homes(self, mid)) {
            if let Some(h) = h {
                *x = h.own(*x)?.0;
            }
        }
        let [u1, v1, u2, v2] = root;
        Some([
            Extent2d::from_bounds(u1.lo, v1.lo, u1.hi, v1.hi)?,
            Extent2d::from_bounds(u2.lo, v2.lo, u2.hi, v2.hi)?,
        ])
    }

    /// Per rail, the foot's parameters and their derivatives along `t` enclosed at every `t`
    /// of `sub` (inside the span `a..b`): the box [`Blend::rail_cells`] proves, met with the
    /// series' first two coefficients over `sub` (the rail certificate's series, module docs
    /// step 2). `None` where the box or the series is not proved, as for every chamfer held
    /// along its sections ([`Blend::held_along`]): neither the box nor the series follows its
    /// sections' lengths along `t` (row `PF6732`; their enclosure is row `PF6740`'s). Its sampled
    /// one is [`Blend::rail_sweep_sampled`].
    #[must_use]
    pub fn rail_sweep(&self, a: &RailKnot, b: &RailKnot, sub: [f64; 2]) -> Option<[RailSweep; 2]> {
        let [lo, hi] = sub;
        if !(lo <= hi) || self.held_along() {
            return None;
        }
        let mid = hermite(a, b, 0.5 * (lo + hi));
        let (xl, xh) = (hermite(a, b, lo), hermite(a, b, hi));
        let radius: [f64; 4] = core::array::from_fn(|i| {
            let m = at4(mid, i);
            sweep((at4(xl, i) - m).abs().max((at4(xh, i) - m).abs()), m)
        });
        let ts = Ivl::new(lo, hi);
        let held = RailKnot::held_between(a, b);
        let ov = station::over_box(self, ts, mid, radius, held)?;
        let c = feet_coefficients(self, ts, mid, &ov, Approach::Above, 2).ok()?;
        let part = |i: usize, k: usize| {
            c.get(i)
                .and_then(|r| r.get(k))
                .copied()
                .unwrap_or_else(Ivl::whole)
        };
        let meet = |p: Ivl, q: Ivl| Ivl::new(p.lo.max(q.lo), p.hi.min(q.hi));
        let one = |j: usize| {
            let (iu, iv) = (2 * j, 2 * j + 1);
            RailSweep {
                uv: [
                    meet(at4i(ov.root, iu), part(iu, 0)),
                    meet(at4i(ov.root, iv), part(iv, 0)),
                ],
                slope: [part(iu, 1), part(iv, 1)],
            }
        };
        let mut out = [one(0), one(1)];
        let [r1, r2] = &mut out;
        let unknowns = r1.uv.iter_mut().zip(&mut r1.slope);
        let unknowns = unknowns.chain(r2.uv.iter_mut().zip(&mut r2.slope));
        for ((x, dx), h) in unknowns.zip(breaks::homes(self, mid)) {
            if let Some(h) = h {
                let (own, rate) = h.own(*x)?;
                (*x, *dx) = (own, *dx * rate);
            }
        }
        out.iter()
            .all(|r| {
                r.uv.iter()
                    .chain(&r.slope)
                    .all(|x| x.lo <= x.hi && x.is_finite())
            })
            .then_some(out)
    }

    /// [`Blend::rail_sweep`] with no proof, for a chamfer held along its sections: the boxes of
    /// [`Blend::rail_cells_sampled`], and the rates of the rails interpolated between the
    /// sampled knots `a` and `b` over `sub` (row `PF6732`). What is found from it owes
    /// `Owed::ChamferAlong`.
    #[must_use]
    pub fn rail_sweep_sampled(
        &self,
        a: &RailKnot,
        b: &RailKnot,
        sub: [f64; 2],
    ) -> Option<[RailSweep; 2]> {
        let [lo, hi] = sub;
        if !(lo <= hi) {
            return None;
        }
        let cells = self.rail_cells_sampled(a, b, sub)?;
        let rates = rates_between(a, b, sub);
        let [r1, r2] = cells;
        let one = |cell: Extent2d, j: usize| {
            let (lo, hi) = (cell.min(), cell.max());
            RailSweep {
                uv: [Ivl::new(lo.x, hi.x), Ivl::new(lo.y, hi.y)],
                slope: [at4i(rates, 2 * j), at4i(rates, 2 * j + 1)],
            }
        };
        let out = [one(r1, 0), one(r2, 1)];
        out.iter()
            .all(|r| r.uv.iter().chain(&r.slope).all(|x| x.is_finite()))
            .then_some(out)
    }

    /// Whether the hull of the feet's parameters at `xa`, `xb` and `mid` leaves a NURBS
    /// support's home piece.
    fn crosses(&self, xa: [f64; 4], xb: [f64; 4], mid: [f64; 4]) -> bool {
        let hull = |i: usize| {
            let (p, q, r) = (at4(xa, i), at4(xb, i), at4(mid, i));
            Ivl::new(p.min(q).min(r), p.max(q).max(r))
        };
        let [s1, s2] = self.supports();
        let [h0, h1, h2, h3] = mid;
        !(station::in_piece(s1.surface(), Point2::new(h0, h1), hull(0), hull(1))
            && station::in_piece(s2.surface(), Point2::new(h2, h3), hull(2), hull(3)))
    }

    /// Per rail, the box `X` widened by the deviation (the cell), and the deviation in space
    /// through the partials enclosed over the cell (module docs, step 5).
    fn cells_and_bound(
        &self,
        ov: &Over,
        mid: [f64; 4],
        homes: [Option<HomeArc>; 4],
        deviation: [f64; 4],
        t: [f64; 2],
    ) -> Result<([Extent2d; 2], [f64; 2]), RailError> {
        let mut cells = [None, None];
        let mut bound = [f64::INFINITY; 2];
        for (j, (support, (cell, b))) in self
            .supports()
            .iter()
            .zip(cells.iter_mut().zip(bound.iter_mut()))
            .enumerate()
        {
            let (iu, iv) = (2 * j, 2 * j + 1);
            let widen = |i: usize| {
                let r = at4i(ov.root, i);
                let d = at4(deviation, i);
                Ivl::new(
                    (Ivl::from(r.lo) - Ivl::from(d)).lo,
                    (Ivl::from(r.hi) + Ivl::from(d)).hi,
                )
            };
            let (u, v) = (widen(iu), widen(iv));
            let home = Point2::new(at4(mid, iu), at4(mid, iv));
            let s = support.surface();
            if !station::in_piece(s, home, u, v) {
                return Err(RailError::KnotLine { t });
            }
            // the partials by the surface's own parameters, from the home arcs' formulas
            let read = |i: usize, x: Ivl| {
                homes
                    .get(i)
                    .copied()
                    .flatten()
                    .map_or(Some((x, 1.0)), |h| h.read(x))
            };
            let ((hu, ru), (hv, rv)) = read(iu, u)
                .zip(read(iv, v))
                .ok_or(RailError::NoSeries { t, past: false })?;
            let jet = Patch::at(s, home)
                .and_then(|p| p.jet(hu, hv))
                .ok_or(RailError::NoSeries { t, past: false })?;
            let norm = |w: Vec3<Ivl>| (w.x.sqr() + w.y.sqr() + w.z.sqr()).sqrt();
            let by = |w: Vec3<Ivl>, r: f64, i: usize| {
                let d = norm(w) * Ivl::from(at4(deviation, i));
                if r == 1.0 { d } else { d * Ivl::from(r) }
            };
            let d = by(jet.su, ru, iu) + by(jet.sv, rv, iv);
            if !d.is_finite() {
                return Err(RailError::NoSeries { t, past: false });
            }
            *b = d.hi;
            *cell = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi);
        }
        match cells {
            [Some(c0), Some(c1)] => Ok(([c0, c1], bound)),
            _ => Err(RailError::NoBox { t }),
        }
    }
}

fn at4i(x: [Ivl; 4], i: usize) -> Ivl {
    x.get(i).copied().unwrap_or_else(Ivl::whole)
}

/// One rail (`support` 0 or 1) over consecutive certified `spans` as a cubic NURBS curve in
/// its support's uv, each span's end the next one's start: `C1` at a knot whose derivative
/// the spans either side share, `C0` at a [`RailJoint`] (the far span's start is the near
/// span's end, which the far span's deviation owes); `None` for no spans, a support other than 0 or 1, spans that
/// do not follow one another, or a curve the NURBS layer refuses.
#[must_use]
pub fn rail_curve(spans: &[RailSpan], support: usize) -> Option<Curve2> {
    rail_curve_closed(spans, &[], support)
}

/// [`rail_curve`] run on over the closing pieces `closes` ([`Blend::tangent_close`]), each
/// beginning where the spans end or begin: a piece's rail is its parabola of feet raised to
/// one cubic span ([`TangentClose::cubic`], research 80 `BL52d`, row PF5223). The rail is
/// `C0` where a piece meets the spans. `None` as for [`rail_curve`], and for a piece that
/// does not begin at an end of the spans.
#[must_use]
pub fn rail_curve_closed(
    spans: &[RailSpan],
    closes: &[TangentClose],
    support: usize,
) -> Option<Curve2> {
    if support > 1 {
        return None;
    }
    let mut pieces: Vec<([f64; 2], [Point2; 4])> = Vec::new();
    for s in spans {
        pieces.push((s.t, s.controls.get(support).copied()?));
    }
    for c in closes {
        let [t0, t1] = c.t();
        let line = *c.cubic().get(support)?;
        let first = pieces.first().map(|p| p.0[0]);
        let last = pieces.last().map(|p| p.0[1]);
        if last == Some(t0) && t1 > t0 {
            pieces.push(([t0, t1], line));
        } else if first == Some(t0) && t1 < t0 {
            let [p0, p1, p2, p3] = line;
            pieces.insert(0, ([t1, t0], [p3, p2, p1, p0]));
        } else {
            return None;
        }
    }
    let (&([t0, _], [p0, ..]), _) = pieces.split_first()?;
    let mut knots = vec![t0; 4];
    let mut points = vec![[p0.x, p0.y]];
    let mut last = t0;
    for &([a, b], [_, p1, p2, p3]) in &pieces {
        if a != last {
            return None;
        }
        points.extend([[p1.x, p1.y], [p2.x, p2.y], [p3.x, p3.y]]);
        knots.extend([b; 3]);
        last = b;
    }
    knots.push(last);
    let kv = KnotVector::new(3, knots).ok()?;
    let curve = NurbsCurve::new(kv, points, None).ok()?;
    Some(Curve2::Nurbs(Arc::new(curve)))
}

mod lune;
pub use lune::{CapCircle, GreatArc, LuneClip, LuneClipError, LuneSide, ValleyLune};

#[cfg(test)]
mod tests;

/// The pin's `surface_extension_factor` (upstream's default, `SmFilletSolver`): the share of
/// a support's domain size by which the fillet trace's domain is grown at each corner.
pub const SURFACE_EXTENSION: f64 = 0.5;

/// `s`'s extended domain along each axis, `[lo, hi]` ([`Blend::clip_to_extension`]): its own
/// domain grown at each corner by `share` of its size, infinite where a
/// direction holds every value. At a corner where a side of constant `u` collapses only `v`
/// grows; where only a side of constant `v` collapses only `u` grows (the pin's corner
/// `IsSingularity` test).
fn extended(s: &Surface, share: f64) -> [[f64; 2]; 2] {
    use scx_num::domain::ParamDomain;
    use scx_nurbs_surface::Boundary::{UMax, UMin, VMax, VMin};
    let d = s.domain();
    let corner = |u_side, v_side| {
        let (cu, cv) = (s.collapsed_side(u_side), s.collapsed_side(v_side));
        (!cu, !cv || cu)
    };
    let (lo, hi) = (corner(UMin, VMin), corner(UMax, VMax));
    let axis = |p: ParamDomain, grow_lo: bool, grow_hi: bool| match p {
        ParamDomain::Bounded(e) => {
            let by = share * e.length();
            [
                if grow_lo { e.min() - by } else { e.min() },
                if grow_hi { e.max() + by } else { e.max() },
            ]
        }
        ParamDomain::AtLeast { from, .. } => [
            if grow_lo { f64::NEG_INFINITY } else { from },
            f64::INFINITY,
        ],
        ParamDomain::AtMost { to, .. } => {
            [f64::NEG_INFINITY, if grow_hi { f64::INFINITY } else { to }]
        }
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => [f64::NEG_INFINITY, f64::INFINITY],
    };
    [axis(d.u, lo.0, hi.0), axis(d.v, lo.1, hi.1)]
}

/// Row PF7341: the domain that holds for a step from `at` toward `ahead` on the net `n`, traced on
/// past its ends to the tolerance `tol`: `grown` ([`extended`]), endless in a direction `n` is
/// exactly extruded along, or the strip beside its own domain that the step runs on in
/// ([`run_on_strip`]).
fn carried_on(
    n: &NurbsSurface<3>,
    grown: [[f64; 2]; 2],
    tol: f64,
    at: [f64; 2],
    ahead: [f64; 2],
) -> [[f64; 2]; 2] {
    let past = |along| n.extruded_past(along, tol);
    let (pu, pv) = (past(ParamAxis::U), past(ParamAxis::V));
    let [gu, gv] = grown;
    let endless = |past: Option<f64>, g| match past {
        Some(f64::INFINITY) => [f64::NEG_INFINITY, f64::INFINITY],
        _ => g,
    };
    let (gu, gv) = (endless(pu, gu), endless(pv, gv));
    let d = n.domain();
    let (du, dv) = ([d.min().x, d.max().x], [d.min().y, d.max().y]);
    let ([u, v], [u1, v1]) = (at, ahead);
    if let Some(ru) = pu.and_then(|r| run_on_strip(r, (du, gu, u), (dv, v, v1))) {
        [ru, dv]
    } else if let Some(rv) = pv.and_then(|r| run_on_strip(r, (dv, gv, v), (du, u, u1))) {
        [du, rv]
    } else {
        [gu, gv]
    }
}

/// How far a step may run in the direction a net is extruded along for `past` lengths of its domain
/// (finite), where it keeps to the net's own domain across; `None` where the grown domain holds
/// instead.
///
/// [`NurbsSurface::extruded_past`] vouches for the net only beside its own domain: past it across
/// as well, what the rulings differ by grows with both. So the travel that may be had is the
/// grown domain and a strip along each such direction, not a rectangle grown both ways. A step from
/// inside the grown domain takes the strip if it keeps to the own domain across all the way
/// (its ends do). One from past the grown domain that stands in the strip leaves it by no other
/// side. A foot may also be corrected to just off the strip's side, where the reading vouches for
/// nothing: from there it has no travel past the grown domain, and none farther across, until it is
/// back inside. Past both domains it is told by which of the two it stands nearer, in lengths of
/// its own.
///
/// `(own, grown, at)` along, `(own, at, ahead)` across.
fn run_on_strip(
    past: f64,
    (own, grown, at): ([f64; 2], [f64; 2], f64),
    (across, from, to): ([f64; 2], f64, f64),
) -> Option<[f64; 2]> {
    if !past.is_finite() {
        return None;
    }
    let off = |[lo, hi]: [f64; 2], x: f64| (lo - x).max(x - hi).max(0.0);
    let ([lo, hi], [a, b]) = (own, across);
    let (beyond, aside) = (off(grown, at) / (hi - lo), off(across, from) / (b - a));
    if beyond > 0.0 {
        if aside > 0.0 {
            return (aside < beyond).then_some(grown);
        }
    } else if aside > 0.0 || off(across, to) > 0.0 {
        return None;
    }
    let [g0, g1] = grown;
    Some([
        g0.min(-past_end(-lo, -hi, past)),
        g1.max(past_end(hi, lo, past)),
    ])
}

/// A place at most `past` lengths beyond `end` of a domain whose other end is `other`, below it,
/// exactly, so a domain far from 0 is not run past what is proved. Not always the last such double:
/// where `end` and the travel nearly cancel, the rounded sum is more doubles too far than are tried,
/// and the answer is `end` itself, which only forgoes travel.
fn past_end(end: f64, other: f64, past: f64) -> f64 {
    let by = Expansion::of(past).mul(&Expansion::difference(end, other));
    let mut at = end + past * (end - other);
    // the sum above rounds three times; mostly a double or two down is enough
    for _ in 0..4 {
        if !(at.is_finite() && at > end) {
            break;
        }
        if by.sub(&Expansion::difference(at, end)).sign() >= 0 {
            return at;
        }
        at = at.next_down();
    }
    end
}

/// How far a trace goes on past its supports ([`Blend::clip_to_extension`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Past {
    /// The part of each support's domain it is grown by.
    pub share: f64,
    /// The trace's tolerance where it is asked past the end of a support extruded along the way
    /// (row PF7341).
    pub runs_on: Option<f64>,
}

/// A step cut at a support's extended domain ([`Blend::clip_to_extension`]): the step left,
/// of the asked one's sign or `0`, and the bound that cut it last, `None` when whole.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExtensionClip {
    /// The step left.
    pub h: f64,
    /// The bound that cut it last.
    pub limit: Option<ExtensionLimit>,
}

/// The bound of a support's extended domain that cut a step ([`ExtensionClip`]): the
/// support's index, its axis (`0` for `u`, `1` for `v`) and whether its upper bound, as the
/// pin's clipped step keeps the surface index and the iso side it lands on (`StepSolve`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ExtensionLimit {
    /// The support, `0` or `1`.
    pub support: usize,
    /// The axis, `0` for `u`, `1` for `v`.
    pub axis: usize,
    /// Whether the upper bound.
    pub upper: bool,
}

/// [`Blend::clip_to_extension`] on the extended domains `domains`: the step `h` from the
/// feet `at`, whose first-order predictions over the whole step are `ahead`, cut on each
/// support `which` names, `u` then `v`, each axis cutting what the one before left (the pin's
/// `StepSolve` clips by its first domain, then the shortened step by its second). A cut
/// `left_out` holds of is not made, and the step stays as it was for the bounds after it.
fn clip_to_domains(
    domains: [[[f64; 2]; 2]; 2],
    at: [[f64; 2]; 2],
    ahead: [[f64; 2]; 2],
    h: f64,
    which: [bool; 2],
    left_out: impl Fn(f64) -> bool,
) -> ExtensionClip {
    let mut clip = ExtensionClip { h, limit: None };
    for (support, (((axes, p), q), w)) in domains
        .into_iter()
        .zip(at)
        .zip(ahead)
        .zip(which)
        .enumerate()
    {
        if !w {
            continue;
        }
        for (axis, ((bounds, a), b)) in axes.into_iter().zip(p).zip(q).enumerate() {
            // the rate along the spine: the prediction over the whole step, scaled to the
            // step left
            let rate = if h == 0.0 { 0.0 } else { (b - a) / h };
            if let Some((r, upper)) = clip_axis(bounds, a, rate, clip.h)
                && !left_out(r)
            {
                let limit = ExtensionLimit {
                    support,
                    axis,
                    upper,
                };
                clip = ExtensionClip {
                    h: r,
                    limit: Some(limit),
                };
            }
        }
    }
    clip
}

/// The pin's `Extent2d::clip_line` on one axis of an extended domain: the step `r` (of
/// either sign) from `p` along the rate `dp`, cut where `p + r dp` leaves `[lo, hi]`, with
/// whether at `hi`; `None` when the step is whole.
///
/// In the order the pin's `clip_line` checks: a step moving strictly outward from on or past
/// a bound is nothing (`0`, the boundary hit); a stationary axis is left alone; a step
/// leading in (from inside, or from past one bound back inward) is cut where it meets the
/// opposite bound, so one that crosses the whole domain stops at its far side; a step back
/// inward that stays past its bound keeps its length (row PF5642, t2 zzDC).
fn clip_axis([lo, hi]: [f64; 2], p: f64, dp: f64, r: f64) -> Option<(f64, bool)> {
    let end = p + r * dp;
    if p >= hi && end > p {
        Some((0.0, true))
    } else if p <= lo && end < p {
        Some((0.0, false))
    } else if p < hi && end > hi {
        Some((r * (hi - p) / (end - p), true))
    } else if p > lo && end < lo {
        Some((r * (lo - p) / (end - p), false))
    } else {
        None
    }
}
