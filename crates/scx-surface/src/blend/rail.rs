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
use std::sync::Arc;

use scx_curve::arcs::HomeArc;
use scx_curve::{Curve2, INNER_POLE_ZONE};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;

use super::breaks;
use super::net::{FOURTH, Unenclosed, feet_coefficients};
use super::station::{self, Over};
use super::{Blend, FeetNear, Station, StationError, Support, TangentClose};
use crate::Surface;
use crate::patch::Patch;

/// How far past each end, as a fraction of the span, the span's box is proved: the end
/// stations' boxes are proved at their own `t` with the spine there rounded outward, so a
/// box over exactly the span can miss them by a rounding (the branch test is containment).
const MARGIN: f64 = 1.0 / 1_048_576.0;

/// The length of the span about a knot whose box test's contraction gives
/// [`RailKnot::rate`].
const PROBE: f64 = 1.0 / 1024.0;

/// The relative step of the central differences a sampled rail knot takes its derivative
/// by ([`Blend::rail_knot_sampled`]).
const SAMPLED_STEP: f64 = 1.0 / 1_048_576.0;

/// Where across a span a sampled rail span solves the station it measures its deviation
/// against ([`Blend::rail_span_sampled`]).
const SAMPLED_AT: [f64; 3] = [0.25, 0.5, 0.75];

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
    station: Station,
    side: Approach,
    dx: [f64; 4],
    xe: [Ivl; 4],
    dxe: [Ivl; 4],
    fourth: [f64; 4],
    rate: f64,
    row_rate: f64,
    probe_met_knot_line: bool,
}

impl RailKnot {
    /// The station.
    #[must_use]
    pub const fn station(&self) -> &Station {
        &self.station
    }

    /// The spine parameter.
    #[must_use]
    pub const fn t(&self) -> f64 {
        self.station.t()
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
        station_x(&self.station)
    }

    /// The feet's parameters' derivatives along `t`, as stored.
    #[must_use]
    pub const fn velocity(&self) -> [f64; 4] {
        self.dx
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
    t: [f64; 2],
    controls: [[Point2; 4]; 2],
    cells: [Extent2d; 2],
    deviation: [f64; 4],
    bound: [f64; 2],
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
}

impl Blend {
    /// This blend with `line`'s support cut to one piece of it, `below` the line or above
    /// it ([`scx_nurbs_surface::NurbsSurface::split`]); `None` for a support that is not a
    /// NURBS surface or a knot the split refuses. The piece keeps the supports before the
    /// first cut and the lines cut ([`Blend::turned_back`]).
    pub(super) fn piece(&self, line: KnotLine, below: bool) -> Option<Self> {
        let mut supports = self.supports().clone();
        let s = supports.get_mut(line.support)?;
        let Surface::Nurbs(n) = s.surface() else {
            return None;
        };
        let (lo, hi) = n.split(line.axis, line.knot).ok()?;
        let cut = if below { lo } else { hi };
        *s = Support::new(
            Arc::new(Surface::Nurbs(Arc::new(cut))),
            s.side(),
            s.rail().clone(),
        );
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
        let piece = Self::new(supports, self.spine().clone(), self.size(), self.section()).ok()?;
        Some(Self {
            uncut: Some(Arc::new(uncut)),
            ..piece
        })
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
    /// check reads its trims as sharp. The feet are read without a proof: this only chooses
    /// where the joint stands; [`Blend::rail_joint`] proves the boxes over `P.t` grown to it.
    fn sliver_break(&self, pt: Ivl, at: [Point2; 2]) -> Option<f64> {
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
        [below, above]
            .into_iter()
            .flatten()
            .filter(|&k| sliver(k))
            .min_by(|a, b| (a - pt.mid()).abs().total_cmp(&(b - pt.mid()).abs()))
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
                .sliver_break(p_box.t, at)
                .unwrap_or_else(|| p_box.t.mid()),
            [k] => *k,
            _ => return Err(refuse(pt)),
        };
        let ts = p_box.t.hull(Ivl::from(tj));
        let radius: [f64; 4] = core::array::from_fn(|i| {
            sweep(
                0.5 * (at4i(p_box.x, i).hi - at4i(p_box.x, i).lo),
                at4(mid, i),
            )
        });
        // each piece's rates over `ts`, its feet's box searched from `radius` about P.x
        let rates = |b: &Self, ts: Ivl, radius: [f64; 4]| -> Option<([Ivl; 4], [Ivl; 4])> {
            let ov = station::over_box(b, ts, mid, radius)?;
            let c = feet_coefficients(b, ts, mid, &ov, Approach::Above, 2).ok()?;
            let r: [Ivl; 4] = core::array::from_fn(|i| {
                c.get(i)
                    .and_then(|r| r.get(1))
                    .copied()
                    .unwrap_or_else(Ivl::whole)
            });
            r.iter().all(|v| v.is_finite()).then_some((r, ov.root))
        };
        let (below, above) = (
            self.piece(line, true).ok_or_else(|| refuse(pt))?,
            self.piece(line, false).ok_or_else(|| refuse(pt))?,
        );
        let ((mut rb, mut xb), (mut ra, mut xa)) = (
            rates(&below, p_box.t, radius).ok_or_else(|| refuse(pt))?,
            rates(&above, p_box.t, radius).ok_or_else(|| refuse(pt))?,
        );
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
        })
    }
}

impl Blend {
    /// The sampled trace's crossing of `line` on a step from `from` to `t1`, where the
    /// line's support turns across it ([`scx_nurbs_surface::NurbsSurface::turns_across`]):
    /// the pin's crossing station at a support's kink (`SmGnSectionFSG::Build`, #25322).
    /// The station is placed by the secant on the piece the foot moves into, carried back
    /// past the line, bracketed on that piece at `from` and `t1`, and is that piece's solve:
    /// its foot is on the line to the secant's `1e-12 (1 + |k|)` (the pin's). Each piece's
    /// knot there is sampled on its own piece ([`Blend::rail_knot_sampled`]), so the span
    /// ending there and the one starting there each read one polynomial piece and neither
    /// meets the kink. Nothing is proved: the joint's box is the station alone, and the
    /// sampled net owes nothing across it (research 80 `SE1j`).
    ///
    /// `Ok(None)` where the line does not turn there, or the far piece's foot at `t1` is not
    /// past it (the step does not cross).
    ///
    /// # Errors
    ///
    /// [`RailError::KnotLine`] over `[from, t1]` where a piece is not cut, the far piece's
    /// foot at `from` is already past the line (no bracket; the pin's Defect), a station is
    /// not solved, or the secant does not reach the line in the pin's 60 rounds (the pin's
    /// Defect).
    pub fn rail_joint_sampled(
        &self,
        line: KnotLine,
        from: &RailKnot,
        t1: f64,
    ) -> Result<Option<RailJoint>, RailError> {
        let t0 = from.t();
        let refuse = || RailError::KnotLine {
            t: [t0.min(t1), t0.max(t1)],
        };
        let i = line.index();
        let x0 = from.x();
        let Some(Surface::Nurbs(n)) = self.supports().get(line.support).map(Support::surface)
        else {
            return Ok(None);
        };
        if t1 == t0 || !t1.is_finite() || !n.turns_across(line.axis, line.knot, at4(x0, i ^ 1)) {
            return Ok(None);
        }
        let k = line.knot;
        let below_near = at4(x0, i) < k;
        if at4(x0, i) == k {
            return Ok(None);
        }
        let (below, above) = (
            self.piece(line, true).ok_or_else(refuse)?,
            self.piece(line, false).ok_or_else(refuse)?,
        );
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
        let (_, g1) = solve(t1)?;
        if !(g1 > 0.0) {
            return Ok(None);
        }
        let (s0, g0) = solve(t0)?;
        let (tc, st, near_knot) = if g0 < 0.0 {
            let (tc, st) =
                secant(&solve, [t0, t1], [g0, g1], 1.0e-12 * (1.0 + k.abs())).ok_or_else(refuse)?;
            (tc, st, near.rail_knot_sampled(&st)?)
        } else {
            // the far piece's foot is past the line at `from` already (a valley to the
            // ball): the contact passes to the far piece at `from` itself, where the pin's
            // bracket misses; the caller keeps the join only where the two stations' balls
            // and feet agree to its tolerance (scx-blend `Tracer::joint_sampled`)
            (t0, s0, *from)
        };
        let far_knot = far.rail_knot_sampled(&st)?;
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
        }))
    }
}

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
    let ([mut a, mut b], [mut ga, mut gb]) = (t, g);
    for _ in 0..60 {
        let mut x = a - ga * (b - a) / (gb - ga);
        if !((x - a) * (x - b) < 0.0) {
            x = 0.5 * (a + b);
        }
        let (st, gx) = solve(x).ok()?;
        if gx.abs() <= reach {
            return Some((x, st));
        }
        if gx < 0.0 {
            (a, ga) = (x, gx);
        } else {
            (b, gb) = (x, gx);
        }
    }
    None
}

fn station_x(s: &Station) -> [f64; 4] {
    let [p, q] = s.uv();
    [p.x, p.y, q.x, q.y]
}

/// The cubic Hermite interpolant of the stored data at `t`.
fn hermite(a: &RailKnot, b: &RailKnot, t: f64) -> [f64; 4] {
    let h = b.t() - a.t();
    let s = (t - a.t()) / h;
    let (s2, s3) = (s * s, s * s * s);
    let h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
    let h10 = s3 - 2.0 * s2 + s;
    let h01 = -2.0 * s3 + 3.0 * s2;
    let h11 = s3 - s2;
    let (xa, xb) = (a.x(), b.x());
    core::array::from_fn(|i| {
        h00 * at4(xa, i) + h10 * h * at4(a.dx, i) + h01 * at4(xb, i) + h11 * h * at4(b.dx, i)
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
        let x = |s: &Station| {
            let [p, q] = s.uv();
            [p.x, p.y, q.x, q.y]
        };
        let (m, [a, b]) = (x(mid), ends.map(x));
        let radius: [f64; 4] = core::array::from_fn(|i| {
            let c = at4(m, i);
            sweep((at4(a, i) - c).abs().max((at4(b, i) - c).abs()), c)
        });
        let (centre, region) = station::centre_over(self, Ivl::new(lo, hi), m, radius)?;
        let inside = |y: [f64; 4]| {
            (0..4).all(|i| {
                let r = at4i(region, i);
                let v = at4(y, i);
                r.lo <= v && v <= r.hi
            })
        };
        (inside(a) && inside(b)).then_some(centre)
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

    /// The feet at `t` (Newton from `seed`, [`Blend::feet_from`]) and their derivative along
    /// `t`, the spine read from `side`, in `f64` with no proof: the middle of the station's
    /// series at the point where its box test holds there ([`Blend::rail_knot`]'s derivative,
    /// without the knot's contraction probe), else central differences of two more feet solved
    /// [`SAMPLED_STEP`] either side, as [`Blend::rail_knot_sampled`] reads them. What a rail's
    /// pcurve laid on a net's knots reads at each (the pin's uv curves on the net's stations,
    /// row PF2940); the pcurve's gap is measured after, so nothing here is claimed.
    ///
    /// # Errors
    ///
    /// [`Blend::feet_from`]'s where the feet or a neighbour's are not found.
    pub fn feet_jet(
        &self,
        t: f64,
        seed: [Point2; 2],
        side: Approach,
    ) -> Result<([f64; 4], [f64; 4]), StationError> {
        let near = |u: f64, seed: [Point2; 2]| -> Result<[f64; 4], StationError> {
            let f = self.feet_from(u, seed)?;
            let [p, q] = f.uv;
            Ok([p.x, p.y, q.x, q.y])
        };
        let x = near(t, seed)?;
        let series = station::over_met(self, Ivl::from(t), side, x)
            .ok()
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
        let d = SAMPLED_STEP * (1.0 + t.abs());
        let (lo, hi) = (near(t - d, at(x))?, near(t + d, at(x))?);
        Ok((
            x,
            core::array::from_fn(|i| (at4(hi, i) - at4(lo, i)) / (2.0 * d)),
        ))
    }

    /// The rail's end at the station `s`: the feet's parameters and their derivative along
    /// `t`, enclosed from the station's series at the point (module docs, step 1), the spine
    /// read from `side`: from below for the end of a span, from above for the start of one
    /// (they differ at a spine's interior knot only).
    ///
    /// # Errors
    ///
    /// [`RailError::NoBox`] or [`RailError::NoSeries`] where the series at the point is not
    /// reached; [`RailError::KnotLine`] where the proof's box met a NURBS support's interior
    /// knot line.
    pub fn rail_knot(&self, s: &Station, side: Approach) -> Result<RailKnot, RailError> {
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
        let t = s.t();
        let x = station_x(s);
        let ts = Ivl::from(t);
        let ov = over.map_err(|miss| match miss {
            station::Miss::KnotLine => RailError::KnotLine { t: [t, t] },
            station::Miss::NoBox => RailError::NoBox { t: [t, t] },
        })?;
        let c = feet_coefficients(self, ts, x, &ov, side, FOURTH + 1).map_err(|_| {
            RailError::NoSeries {
                t: [t, t],
                past: false,
            }
        })?;
        let coef = |i: usize, k: usize| -> Ivl {
            c.get(i)
                .and_then(|r| r.get(k))
                .copied()
                .unwrap_or_else(Ivl::whole)
        };
        let xe: [Ivl; 4] = core::array::from_fn(|i| coef(i, 0));
        let dxe: [Ivl; 4] = core::array::from_fn(|i| coef(i, 1));
        let fourth: [f64; 4] = core::array::from_fn(|i| coef(i, FOURTH).mag());
        let finite =
            xe.iter().chain(&dxe).all(|v| v.is_finite()) && fourth.iter().all(|v| v.is_finite());
        if !finite {
            return Err(RailError::NoSeries {
                t: [t, t],
                past: false,
            });
        }
        let dx = dxe.map(Ivl::mid);
        let probe = Ivl::new(t - 0.5 * PROBE, t + 0.5 * PROBE);
        let radius: [f64; 4] =
            core::array::from_fn(|i| sweep(0.5 * PROBE * at4(dx, i).abs(), at4(x, i)));
        let contraction = station::contraction_over(self, probe, x, radius);
        let [rate, row_rate] = contraction.map_or([f64::INFINITY; 2], |q| q.map(|q| q / PROBE));
        Ok(RailKnot {
            station: *s,
            side,
            dx,
            rate,
            row_rate,
            probe_met_knot_line: contraction == Err(station::Miss::KnotLine),
            xe,
            dxe,
            fourth,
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
    /// [`Blend::rail_knot`] from that side.
    ///
    /// # Errors
    ///
    /// As [`Blend::rail_knot`].
    pub fn rail_knot_across(&self, k: &RailKnot) -> Result<RailKnot, RailError> {
        let side = match k.side {
            Approach::Below => Approach::Above,
            Approach::Above => Approach::Below,
        };
        if self.feet_turn_smoothly(k.t()) {
            Ok(RailKnot { side, ..*k })
        } else {
            self.rail_knot(&k.station, side)
        }
    }

    /// The rail's end at the station `s` as the pin's sampled trace stores it
    /// (`blend::fillet_solver`): the feet's parameters as solved and their derivative along
    /// `t` by central differences of two more solved stations, in `f64`, with no enclosure
    /// (each component's enclosure is the point). The fourth coefficient and the contraction
    /// rate are zero, so the march's step is set by the sampled spans' deviation alone.
    /// Research 80 `SE1j`; such a trace is recorded as `Owed::TraceAtSeam`.
    ///
    /// # Errors
    ///
    /// [`RailError::NoBox`] where a neighbouring station is not solved.
    pub fn rail_knot_sampled(&self, s: &Station) -> Result<RailKnot, RailError> {
        let t = s.t();
        let x = station_x(s);
        let d = SAMPLED_STEP * (1.0 + t.abs());
        let near = |u: f64| {
            station::solve_from(self, u, x)
                .map(|st| station_x(&st))
                .map_err(|_| RailError::NoBox { t: [t, t] })
        };
        let (lo, hi) = (near(t - d)?, near(t + d)?);
        let dx: [f64; 4] = core::array::from_fn(|i| (at4(hi, i) - at4(lo, i)) / (2.0 * d));
        if !dx.iter().all(|v| v.is_finite()) {
            return Err(RailError::NoBox { t: [t, t] });
        }
        Ok(RailKnot {
            station: *s,
            side: Approach::Above,
            dx,
            rate: 0.0,
            row_rate: 0.0,
            probe_met_knot_line: false,
            xe: x.map(Ivl::from),
            dxe: dx.map(Ivl::from),
            fourth: [0.0; 4],
        })
    }

    /// The span of both rails between the knots `a` and `b` as the pin's sampled trace
    /// fits it: the cubic Hermite rails through the knots, their deviation the largest
    /// distance in uv from the stations solved at [`SAMPLED_AT`] across the span (doubled),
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
        let mut deviation = [0.0_f64; 4];
        for f in SAMPLED_AT {
            let u = a.t() + f * h;
            let fit = hermite(a, b, u);
            let st = station::solve_from(self, u, fit).map_err(|_| RailError::NoBox { t })?;
            let x = station_x(&st);
            for (i, dv) in deviation.iter_mut().enumerate() {
                *dv = dv.max(2.0 * (at4(x, i) - at4(fit, i)).abs());
            }
        }
        if !deviation.iter().all(|d| d.is_finite()) {
            return Err(RailError::NoBox { t });
        }
        let mid = hermite(a, b, 0.5 * (a.t() + b.t()));
        let mut cells = [None, None];
        let mut bound = [f64::INFINITY; 2];
        for (j, (support, (cell, bd))) in self
            .supports()
            .iter()
            .zip(cells.iter_mut().zip(bound.iter_mut()))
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
            *bd = len(jet.get(1, 0)) * at4(deviation, iu) + len(jet.get(0, 1)) * at4(deviation, iv);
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
    /// certificate is not reached.
    pub fn rail_span(&self, a: &RailKnot, b: &RailKnot) -> Result<RailSpan, RailError> {
        self.span_by(a, b, None)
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
        self.span_by(a, b, Some(joint))
    }

    fn span_by(
        &self,
        a: &RailKnot,
        b: &RailKnot,
        joint: Option<&JointEnd>,
    ) -> Result<RailSpan, RailError> {
        let t = [a.t(), b.t()];
        if !(a.t() < b.t() && b.t().is_finite() && a.t().is_finite()) {
            return Err(RailError::Order { t });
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
            let (proved, _) = breaks::carried(homes, from, k.station.proved(), one)?;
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
        let ov = match station::over_box_met(self, ts, mid, radius) {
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
        // the ends' stations on the run's branch: each proved inside the box the run's
        // test ran on, where the run's system has one root (its tight enclosure `root` can
        // be narrower than a station's own in a component that does not move)
        if !(breaks::within(aproved, ov.region) && breaks::within(bproved, ov.region)) {
            return Err(RailError::Branch { t });
        }
        let c =
            feet_coefficients(self, ts, mid, &ov, Approach::Above, FOURTH + 1).map_err(|why| {
                let past = match why {
                    Unenclosed::Normal(i) => self.supports().get(i).is_some_and(|sup| {
                        let r = |k: usize| at4i(ov.region, 2 * i + k);
                        breaks::past_domain(sup.surface(), r(0), r(1))
                    }),
                    Unenclosed::Other => false,
                };
                RailError::NoSeries { t, past }
            })?;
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
        let h4 = (hi.sqr().sqr() / Ivl::from(16.0)).hi;
        let deviation: [f64; 4] = core::array::from_fn(|i| {
            let x4 = c
                .get(i)
                .and_then(|r| r.get(FOURTH))
                .map_or(f64::INFINITY, |v| v.mag());
            let own = Ivl::from(at4(gap, i)) + Ivl::from(h4) * Ivl::from(x4);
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

        let (cells, bound) = self.cells_and_bound(&ov, mid, homes, deviation, t)?;
        let ctrl = |j: usize| -> [Point2; 4] {
            stored.map(|s| Point2::new(at4(s, 2 * j), at4(s, 2 * j + 1)))
        };
        Ok(RailSpan {
            t,
            controls: [ctrl(0), ctrl(1)],
            cells,
            deviation,
            bound,
        })
    }

    /// Per rail, a uv box holding the exact foot's parameters at every `t` of `sub` (inside
    /// the span `a..b`, Krawczyk's test seeded at the stored rails' middle); `None` where it
    /// is not proved. The trace reads it against the faces.
    #[must_use]
    pub fn rail_cells(&self, a: &RailKnot, b: &RailKnot, sub: [f64; 2]) -> Option<[Extent2d; 2]> {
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
        let ov = station::over_box(self, Ivl::new(lo, hi), mid, radius)?;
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
    /// step 2). `None` where the box or the series is not proved.
    #[must_use]
    pub fn rail_sweep(&self, a: &RailKnot, b: &RailKnot, sub: [f64; 2]) -> Option<[RailSweep; 2]> {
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
        let ts = Ivl::new(lo, hi);
        let ov = station::over_box(self, ts, mid, radius)?;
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
/// beginning where the spans end or begin: a piece's rail is its straight feet, one cubic
/// span with its control points a third of the way apart (research 80 `BL52d`). The rail is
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
        let (a, b) = (*c.from().get(support)?, *c.to().get(support)?);
        let third = |k: f64| a + (b - a) * (k / 3.0);
        let line = [a, third(1.0), third(2.0), b];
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

#[cfg(test)]
mod tests;
