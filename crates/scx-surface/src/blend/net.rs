// Written for solidcorex. Apache-2.0.
//! The blend's net (row BL3): the surface of a [`Blend`] over a run of spine parameters as
//! one rational NURBS surface, with a certificate per span ([`Blend::to_nurbs`]).
//!
//! # The net
//!
//! `u` is the spine parameter `t`, `v` the section's own parameter `tau` on `[0, 1]`. Down
//! `v` the net is the section's exact rational form ([`Section`]): a line for a chord, a
//! rational quadratic for a circle or a conic, two quadratics for a circle past 120° at
//! some station, the degree `3n + 1` form for a Gⁿ section. Each of its homogeneous control
//! points `Q_j(t) = (w_j P_j, w_j)` is a smooth function of `t`, and along `u` the net holds
//! the cubic Hermite interpolant of each `Q_j` between the stations at the span ends, as a
//! cubic Bézier per span (`b_1 = Q(a) + h Q'(a) / 3`, `b_2 = Q(b) - h Q'(b) / 3`): the
//! interior knots have multiplicity 3 and the net is `C1` along `u` by construction, but at
//! a knot of the spine. There the spine's second derivative, and with it how fast the feet
//! run, may jump: each of the two spans reads the station's series on its own side, so the
//! net is `C0` in `u` and its normal, which the sections' rate does not enter, is continuous.
//! A station's values and derivatives are the middles of enclosures, so no fit is retried.
//!
//! # The certificate per span (04 row 93)
//!
//! Over a span `[a, b]` of width `h`:
//!
//! 1. Krawczyk's test with the spine enclosed over `[a, b]` proves a box `X` of the feet's
//!    parameters holding the station's root at every `t` of the span
//!    (`super::station::over`). Each end's own feet are proved in the box that has no other
//!    root, so the two ends' sections and the span's are of one branch, and two spans that
//!    meet at an end follow one another.
//! 2. The station's Taylor series about each `t` of the span, `x(t + s) = Σ x_k s^k`, is
//!    enclosed order by order to `k = 4`: with every coefficient below `k` known and `x_k`
//!    set to zero, the system's coefficient `k` is `c_k`, and `x_k = -J^-1 c_k` for `J` the
//!    Jacobian, enclosed over `X` and the span. The solve is the interval form of Neumaier's
//!    preconditioned bound: `Y = mid(J)^-1`, `E = I - Y J`, `e = |E|_inf < 1`,
//!    `rho = |Y c|_inf / (1 - e)`, `x_k in -Y c + E [-rho, rho]` ([`ser`] carries the
//!    series' arithmetic). Each support is read through its own formula (an analytic kind)
//!    or its knot span's polynomial (NURBS, refused where `X` meets a knot line).
//! 3. The control points `Q_j` are built from the feet, centre and radius as series, about
//!    the span's own origin `O` (so no far-away coordinate inflates them), and the Hermite
//!    remainder bounds the interpolant's gap: `|Q - H| <= h^4 / 16 |q_4|` for `q_4` the
//!    enclosed coefficient 4.
//! 4. The stored control data (`f64`) are compared with the exact Hermite data's Bézier
//!    coefficients (enclosed from the end stations, each on the span's side), so every
//!    rounding is held.
//! 5. With `dX_j` and `dw_j` the gaps of the homogeneous points and weights, `R` a bound of
//!    the exact control points' distance from `O` and `w~` the least stored weight,
//!    `|N - C| <= (max dX_j + R max dw_j) / w~` at every `(t, tau)` of the span.
//!
//! A span over the tolerance is bisected. A span is [`SpanProof::Unproven`], with the
//! distance sampled at 3 × 5 points and the cause by name ([`Undecided`]), where the
//! certificate cannot be reached: a Gⁿ section (its feet's series in two variables is not
//! yet built), a support's knot line crossed by the feet, the bisection floor, the budget.
//!
//! # Across a rail joint (row `BL45c`)
//!
//! Where the trace crossed a support's knot line ([`super::RailJoint`]), the net is built
//! by [`Blend::to_nurbs_across`]: each run between joints on the blend with the crossed
//! support cut to the piece its stations lie on, so no span meets the line, `C0` at the
//! joint, and the spans at the joint owing the spread of the sections across it.
//!
//! A spine's knot is always a span's end, beside a joint too. Where one lies within the
//! parameters a crossing is known to, the joint is at the knot (row `PF791`).
//!
//! # Fit modes (row BL26)
//!
//! [`NetFit`] is the caller's choice of what a span may spend, with no retry:
//!
//! - `Exact`: every span is held to the tolerance (the section's exact form down `v`).
//! - `Reduce { bound }`: every span is held to `bound >= tolerance`, so a smooth run has
//!   fewer spans.
//! - `Taper { bound }`: the allowance is the tolerance at the run's two ends, where the net
//!   meets a neighbour's patch or an end face, and rises linearly to `bound` at its middle.
//!   A span's allowance is the least of the two at its ends (the allowance is concave).
//!
//! A span's certificate is against its allowance, so the net is within `bound` of the
//! definition by the same certificate as `Exact`'s. A bound is a position claim, and a Gⁿ
//! section (n >= 2) is a contact claim: reduce and taper give up the tolerance's tight hold
//! on the supports, so a Gⁿ blend asked with either answers [`NetError::ContactNeedsExact`]
//! by name (62 F16) instead of building a face that no longer holds its order.
//!
//! # Edits
//!
//! [`BlendNet::edited`] gives the net over another run of the same blend: every span inside
//! the new run is kept with its certificate, and only the spans the new ends cut or add are
//! certified.
//!
//! The net is the only store of its spans: a kept span is its rows, and an end a new span
//! needs is solved again from the blend. So a net read back from its parts
//! ([`BlendNet::from_parts`]) edits as the one written does.

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use std::collections::BTreeSet;

use scx_algo::krawczyk::{Invert, radii_in, scaled_contraction, solve4};
use scx_curve::INNER_POLE_ZONE;
use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_down};
use scx_num::interval_box;
use scx_num::math::EFF_ZERO;
use scx_num::ring::Ring;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis, SideOrigin};

use super::breaks;
use super::corrected::Off;
use super::narrow;
use super::rail::Allowance;
use super::section::SectionMemo;
use super::spine::{Scales, Spine};
use super::station::{self, Home, Lines, OFF_LINES, Over, SizeAt};
use super::{
    Blend, FeetNear, NetJoint, Section, SectionError, Size, Station, StationError, TangentClose,
};
use crate::Surface;

mod bend;
mod clear;
mod coarse;
mod corners;
mod definition;
mod forward;
mod lines;
mod mitre;
mod revolve;
pub mod rim;
mod run_on;
mod ser;
mod side;
mod smooth;
mod square;
mod taylor;
mod walled;
pub use clear::SectionWall;
pub use definition::DefinitionJet;
pub use revolve::Leader;
pub use square::ExtrusionRound;

pub(super) use ser::K;

/// The Hermite net's degree along `u` (module docs): one cubic Bézier piece per span.
const HERMITE_DEGREE: usize = 3;

/// The order of the coefficient the cubic Hermite remainder reads.
pub(super) const FOURTH: usize = 4;

/// The coefficients a span end's series is taken to: those its certificate reads from the
/// end (`FOURTH..K - 1`; the last, `K - 1`, it takes over the span).
const KNOT_ORDER: usize = K - 1;

/// The coefficients a sampled span end's series is taken to: it stores the control points and
/// their first derivative and bounds nothing by a higher one (row `PF6158`). A touch circle's
/// centre is read by its derivative, whose own first needs the second; a Gⁿ section keeps the
/// proved order, which its derivatives of the feet read.
///
/// perf: all of a torus-box's edges rounded 0.5 (1490 sampled knots) from 17.99G to 15.07G
/// instructions, 2M a knot.
fn sampled_order(blend: &Blend, layout: Layout) -> usize {
    match layout {
        Layout::Smooth { .. } => KNOT_ORDER,
        _ if blend.touches() => 3,
        _ => 2,
    }
}
use ser::D1;
pub(crate) use ser::Ser;

/// The bisections below a first span, at most; a sampled span is halved on past them while that
/// brings it nearer ([`decide`]).
const MAX_DEPTH: usize = 12;

/// The spans of a net past which no sampled span is halved below [`MAX_DEPTH`]: the pin's cap on
/// a net's stations (`GN_MAX_STATIONS`, `blend::fillet_section::section`).
const MAX_SPANS: usize = 4096;
/// The factor a span's largest sampled distance is taken at as its estimate under
/// [`How::Deferred`] (the pin's `SAMPLED_SAFETY`, `blend::fillet_section::section`, its
/// `sampled_span_error` with "Certify geometry" off; row PF3494): a cubic Hermite span's error
/// is at most `h^4 / 384` times its largest fourth derivative, reached at its middle where that
/// derivative is constant, and the samples include the middle; the factor covers a fourth
/// derivative that varies along the span. The pin's constant, ported as it is.
const SAMPLED_SAFETY: f64 = 2.0;
/// Halvings in a row, under [`How::Deferred`], whose estimate stays above half its parent's
/// before a span still over its allowance is refused ([`NetError::Stalled`]): the pin's
/// `MAX_STALLED_HALVINGS` (`blend::fillet_section::section`, row PF3494). A smooth span's error
/// falls about 16-fold a halving; four that each fall short of 2-fold have together gained less
/// than one halving should, so the section is degenerate there and halving further only
/// multiplies the work.
const MAX_STALLED_HALVINGS: u32 = 4;
/// The sampled parameters per span along `u` (fractions of the span) and along `v`.
const SAMPLE_U: [f64; 3] = [0.25, 0.5, 0.75];
pub(super) const SAMPLE_V: [f64; 5] = [0.0, 0.25, 0.5, 0.75, 1.0];

/// The least `cos(theta / 2)` of a circular section of angle `theta` held as one rational
/// quadratic arc: below it (past about 113°) the section is two arcs ([`Layout::TwoArcs`]).
const WIDE: f64 = 0.55;

/// How many times its own extent a net must stand from the origin to count as far
/// ([`BlendNet::far_sampled`]): the mass crate's rule for moving a net face to its own
/// origin (74 `MR1t`), so the two agree on which nets are far.
pub const FAR_REACH: f64 = 1024.0;

/// Why a span's certificate was not reached ([`SpanProof::Unproven`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Undecided {
    /// The section has no series: a Gⁿ section on a NURBS or procedural support (no formula
    /// over the series ring), or one whose fullness is not equal area (a weight the series
    /// does not solve for).
    NoSeries,
    /// A NURBS support's knot line meets the feet over the span: the piece's polynomial
    /// would be read past its end, and the support is only `C2` across it.
    Break,
    /// The bisection floor was reached with the bound still over the tolerance, or with
    /// Krawczyk's test still failing.
    Floor,
    /// The work budget ran out before the span was certified.
    Budget,
    /// No certificate was tried: the net was built by the pin's sampled fit
    /// ([`Blend::to_nurbs_sampled`]), each span checked at its sample points only.
    Sampled,
    /// No certificate was tried at the caller's choice ([`Proofs::Defer`], research 99, row
    /// PF2482): the net was built by the pin's sampled fit ([`Blend::to_nurbs_deferred`]),
    /// each span checked at its sample points only. Unlike [`Undecided::Sampled`] it is no
    /// parity debt; the proof skipped is `Owed::BlendNet`'s.
    ///
    /// [`Proofs::Defer`]: scx_num::Proofs::Defer
    Deferred,
}

impl Undecided {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::NoSeries => "no_series",
            Self::Break => "break",
            Self::Floor => "floor",
            Self::Budget => "budget",
            Self::Sampled => "sampled",
            Self::Deferred => "deferred",
        }
    }
}

/// A span's certificate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SpanProof {
    /// Every point of the net over the span is within `bound` of the blend's surface at the
    /// same `(t, tau)`, every rounding included.
    Certified {
        /// The bound.
        bound: f64,
    },
    /// Not certified: the largest distance found at the sampled points (not a bound), and
    /// why.
    Unproven {
        /// The largest sampled distance.
        sampled: f64,
        /// Why the certificate was not reached.
        why: Undecided,
    },
    /// Over a closing piece at a tangent end ([`Blend::tangent_close`], research 80
    /// `BL52d`): the net's sections are those of balls whose offset points stand at most
    /// `gap` apart, each within `gap / 2` of tangent to both supports. That is a backward
    /// bound: it says how far the balls are from being exact, not how far the net is from
    /// the exact round, which the singular system there does not bound.
    Closing {
        /// The certified bound on the offset points' distance ([`TangentClose::gap`]); for a
        /// chamfer held from the edge the largest read at samples, and no bound.
        gap: f64,
        /// The largest distance found between the net and the closing piece's own
        /// sections at the sampled points (not a bound).
        sampled: f64,
    },
}

/// One span of the net: its run of spine parameters and its certificate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SpanBound {
    along: Extent1d,
    uv: Extent2d,
    proof: SpanProof,
}

impl SpanBound {
    /// The span `lo..hi`; `None` where it has no width.
    fn new(lo: f64, hi: f64, proof: SpanProof) -> Option<Self> {
        Self::led(Extent1d::new(lo, hi)?, lo, hi, proof)
    }

    /// The span over the spine parameters `along` and the net's `u` from `lo` to `hi`
    /// ([`Leader`]); `None` where `u` has no width.
    fn led(along: Extent1d, lo: f64, hi: f64, proof: SpanProof) -> Option<Self> {
        Some(Self {
            along,
            uv: Extent2d::from_bounds(lo, 0.0, hi, 1.0)?,
            proof,
        })
    }

    /// The span's spine parameters.
    #[must_use]
    pub const fn along(&self) -> Extent1d {
        self.along
    }

    /// The span's region of the net's uv: its `u` by `[0, 1]`, `u` its spine parameters but
    /// on a revolution net ([`Leader`]).
    #[must_use]
    pub const fn uv(&self) -> Extent2d {
        self.uv
    }

    /// The certificate.
    #[must_use]
    pub const fn proof(&self) -> SpanProof {
        self.proof
    }
}

/// What a span of the net may spend (module docs, "Fit modes"), the caller's choice.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
#[non_exhaustive]
pub enum NetFit {
    /// Every span within the tolerance.
    #[default]
    Exact,
    /// Every span within `bound`, at least the tolerance.
    Reduce {
        /// The allowance of every span.
        bound: f64,
    },
    /// Within the tolerance at the run's ends, rising to `bound` at its middle.
    Taper {
        /// The allowance at the middle of the run, at least the tolerance.
        bound: f64,
    },
}

impl NetFit {
    /// The mode's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Exact => "exact",
            Self::Reduce { .. } => "reduce",
            Self::Taper { .. } => "taper",
        }
    }

    /// What a span `a..b` of the run `along` may spend at `tolerance`.
    #[must_use]
    pub fn allowance(self, tolerance: f64, along: Extent1d, a: f64, b: f64) -> f64 {
        match self {
            Self::Exact => tolerance,
            Self::Reduce { bound } => bound,
            Self::Taper { bound } => {
                let (c, half) = (along.mid(), 0.5 * along.length());
                let at = |t: f64| {
                    let s = (1.0 - (t - c).abs() / half).clamp(0.0, 1.0);
                    tolerance + (bound - tolerance) * s
                };
                at(a).min(at(b))
            }
        }
    }

    fn valid(self, tolerance: f64) -> bool {
        match self {
            Self::Exact => true,
            Self::Reduce { bound } | Self::Taper { bound } => {
                bound.is_finite() && bound >= tolerance
            }
        }
    }
}

/// Why no net was built.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NetError {
    /// The run is not finite or has no width, or the tolerance is not finite and positive.
    Refused,
    /// The station at a span end has no root ([`Blend::station_in`]).
    Station(StationError),
    /// The section at a span end cannot be built ([`Blend::section_at`]).
    Section(SectionError),
    /// A span read back as certified, or a joint beside one, is not proved against the blend
    /// ([`BlendNet::from_parts`]).
    NotProved {
        /// The span's spine parameters (the joint's twice).
        t: [f64; 2],
        /// The bound reached, over the span's allowance; infinite where none was.
        bound: f64,
    },
    /// The net's control data overflow, or a weight is not positive.
    Net(NurbsSurfaceError),
    /// The blend's section is a Gⁿ one (n >= 2) and the fit is not exact: a bound proves a
    /// position, not an order of contact with the supports (module docs, 62 F16).
    ContactNeedsExact {
        /// The fit asked.
        fit: NetFit,
        /// The section's order.
        order: super::SmoothOrder,
    },
    /// A net across a rail joint ([`Blend::to_nurbs_across`]) not proved: a support not
    /// split at the joint's line, the sections of the stations across it not enclosed, or a
    /// knot of the spine beside it leaving a sliver span (row PF2746).
    Joint {
        /// The joint's spine parameter.
        t: f64,
    },
    /// A certified net whose run ends beside an interior knot of the spine, the span between
    /// them a sliver the curve check reads as an inner pole of a rail (row PF2687): neither
    /// end can go, the knot ending two polynomials and the run's end being the face's.
    EndSliver {
        /// The run's end.
        t: f64,
    },
    /// A net's parts, read back, are not a net's ([`BlendNet::from_parts`]).
    Parts(PartsCause),
    /// The net's first or last knot is not the end of the run it was built over.
    Ends {
        /// The run's end.
        run: f64,
        /// The net's knot there; NaN for a net of no spans.
        knot: f64,
    },
    /// The plane foot of a walled net ([`Blend::to_nurbs_walled`]) has no proved fit: the
    /// offset folds, needs too many spans, or the budget ran out.
    Offset(scx_curve::CurveError),
    /// The control points of a span as built are no net's.
    Span {
        /// The span's spine parameters.
        t: [f64; 2],
        /// What is wrong with them.
        cause: SpanCause,
    },
    /// Two enclosures of one span's sections, or one knot's, have no point in common, though
    /// each is proved to hold them (`exact_controls`): a fault of this kernel. Where the span was
    /// only proposed, to stand for others that are proved, those stay and nothing is refused.
    EnclosuresApart {
        /// The span's spine parameters (the knot's twice).
        t: [f64; 2],
    },
    /// The budget ran out in the proof an edited net is coarsened by ([`BlendNet::edited`]). A
    /// budget that runs out before it leaves spans [`Undecided::Budget`], and is no error.
    Exhausted(Exhausted),
    /// The caller's stop flag was set.
    Stopped,
    /// The net does not stand for the round held on an edge it is given for
    /// ([`BlendNet::from_hold_line`]).
    HoldLine(super::HoldLineError),
    /// The blend is held on an edge ([`Blend::with_hold_line`]): no net is fitted to it, and its
    /// own is not edited.
    HeldOnEdge,
    /// A span of the pin's sampled fit under [`scx_num::Proofs::Defer`] whose estimate,
    /// still over its allowance, fell by less than half in each of the pin's
    /// `MAX_STALLED_HALVINGS` halvings in a row (`sampled_span_error`'s refinement,
    /// `NotConverged`; row PF3494): the section is degenerate there.
    Stalled {
        /// The span's spine parameters.
        t: [f64; 2],
        /// Its estimate: the pin's `SAMPLED_SAFETY` times its largest sampled distance.
        estimate: f64,
    },
}

/// What is wrong with a span's control points ([`NetError::Span`]).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum SpanCause {
    /// They are not the rows and columns the net's layout takes.
    Shape,
    /// One is not finite.
    NotFinite,
    /// A weight, finite, is not above zero.
    Weight(f64),
}

impl NetError {
    /// The kind (62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused
            | Self::ContactNeedsExact { .. }
            | Self::Joint { .. }
            | Self::EndSliver { .. }
            | Self::NotProved { .. }
            | Self::Parts(_)
            | Self::Ends { .. }
            | Self::Span { .. }
            | Self::HeldOnEdge
            | Self::Stalled { .. } => ErrorKind::Refused,
            Self::HoldLine(e) => e.kind(),
            Self::Station(e) => e.kind(),
            Self::Section(e) => e.kind(),
            Self::Net(e) => e.kind(),
            Self::Offset(e) => e.kind(),
            Self::EnclosuresApart { .. } => ErrorKind::Defect,
            Self::Exhausted(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused => "blend_net_refused",
            Self::Station(_) => "blend_net_station",
            Self::Section(_) => "blend_net_section",
            Self::Net(_) => "blend_net_overflow",
            Self::ContactNeedsExact { .. } => "blend_net_contact_needs_exact",
            Self::Parts(_) => "blend_net_parts",
            Self::Joint { .. } => "blend_net_joint",
            Self::EndSliver { .. } => "blend_net_end_sliver",
            Self::NotProved { .. } => "blend_net_not_proved",
            Self::Ends { .. } => "blend_net_ends",
            Self::Offset(_) => "blend_net_offset",
            Self::Span { .. } => "blend_net_span",
            Self::EnclosuresApart { .. } => "blend_net_enclosures_apart",
            Self::Exhausted(e) => e.name(),
            Self::Stopped => "stopped",
            Self::HoldLine(e) => e.name(),
            Self::HeldOnEdge => "blend_net_held_on_edge",
            Self::Stalled { .. } => "blend_net_stalled",
        }
    }
}

impl fmt::Display for NetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused => write!(f, "the blend's run or tolerance is refused"),
            Self::Station(e) => write!(f, "a span end has no station: {e}"),
            Self::Section(e) => write!(f, "a span end has no section: {e}"),
            Self::Net(e) => write!(f, "the blend's net cannot be built: {e}"),
            Self::ContactNeedsExact { fit, order } => write!(
                f,
                "a {order} section holds its contact only with fit exact, not {}",
                fit.name()
            ),
            Self::HoldLine(e) => write!(f, "the net is not that round's: {e}"),
            Self::HeldOnEdge => {
                f.write_str("the round is held on an edge, so no net is fitted to it")
            }
            Self::Joint { t } => {
                write!(f, "the net across the rail joint at t = {t} is not proved")
            }
            Self::EnclosuresApart { t: [a, b] } => write!(
                f,
                "two enclosures of the sections over t = [{a}, {b}] do not meet"
            ),
            Self::EndSliver { t } => write!(
                f,
                "the run ends at t = {t} beside a knot of the spine, leaving a sliver span"
            ),
            Self::NotProved { t: [a, b], bound } => write!(
                f,
                "the stored net is not proved over t = [{a}, {b}]: the bound reached is {bound:e}"
            ),
            Self::Parts(c) => write!(f, "the stored net is not a blend's: {}", c.name()),
            Self::Ends { run, knot } => {
                write!(f, "the net's end knot {knot} is not its run's end {run}")
            }
            Self::Offset(e) => write!(f, "the walled net's plane foot has no proved fit: {e}"),
            Self::Span { t: [a, b], cause } => {
                write!(f, "the net's span t = [{a}, {b}] ")?;
                match cause {
                    SpanCause::Shape => write!(f, "has other rows or columns than its layout"),
                    SpanCause::NotFinite => write!(f, "has a control point that is not finite"),
                    SpanCause::Weight(w) => write!(f, "has the weight {w}, not above zero"),
                }
            }
            Self::Exhausted(e) => write!(f, "{e}"),
            Self::Stopped => write!(f, "stopped"),
            Self::Stalled {
                t: [a, b],
                estimate,
            } => write!(
                f,
                "the sampled net's span t = [{a}, {b}] stalled at {estimate:e}: its halvings \
                 stopped converging"
            ),
        }
    }
}

impl std::error::Error for NetError {}

impl From<Stopped> for NetError {
    fn from(_: Stopped) -> Self {
        Self::Stopped
    }
}

/// The net's form down `v` (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Layout {
    Chord,
    Arc,
    TwoArcs,
    /// A conic of middle weight `k`; `apart` where the centre stands off the supports by
    /// unequal offsets (the pin's two-distance fillet, row `PF1391`), or there is none (feet held
    /// from the edge, [`Size::Chords`]): its apex is read from the feet's normals alone
    /// ([`apex_of_tangents`]).
    Conic {
        k: f64,
        apart: bool,
    },
    /// A Gⁿ section: its order and its degree in `t` ([`Crossing::degree`](super::section::form::Crossing::degree)).
    Smooth {
        order: usize,
        degree: usize,
    },
}

impl Layout {
    /// The control points down `v`.
    const fn controls(self) -> usize {
        match self {
            Self::Chord => 2,
            Self::Arc | Self::Conic { .. } => 3,
            Self::TwoArcs => 5,
            Self::Smooth { degree, .. } => degree + 1,
        }
    }

    /// The knot vector down `v`.
    fn knots(self) -> (usize, Vec<f64>) {
        if self == Self::TwoArcs {
            (2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0])
        } else {
            let p = self.controls() - 1;
            let mut k = vec![0.0; p + 1];
            k.extend(core::iter::repeat_n(1.0, p + 1));
            (p, k)
        }
    }
}

/// A homogeneous control point `(w P, w)`.
type Hom<T> = [T; 4];
/// A knot's control points and their derivatives along `t`, enclosed about the knot's
/// own origin (row `MR1z`): its station's centre, so neither carries the rounding of a far
/// coordinate through the weights' enclosure.
#[derive(Debug, Clone, PartialEq)]
struct Enclosed {
    /// The origin the points are about.
    origin: Vec3,
    /// The box the feet's parameters were proved in, with the arcs about them.
    root: [Ivl; 4],
    q: Vec<Hom<Ivl>>,
    dq: Vec<Hom<Ivl>>,
    /// The points' Taylor coefficients from the fourth up (`FOURTH..KNOT_ORDER`), which bound a
    /// span's remainder from its ends.
    high: Vec<[Hom<Ivl>; KNOT_ORDER - FOURTH]>,
}

/// A scalar the sections' formulas run in: `f64` at a station, [`Ser`] over a span.
trait Field: Ring + core::ops::Neg<Output = Self> {
    fn root(self) -> Self;
}

impl Field for f64 {
    fn root(self) -> Self {
        sqrt(self)
    }
}

impl Field for Ivl {
    fn root(self) -> Self {
        self.sqrt()
    }
}

impl Field for Ser {
    fn root(self) -> Self {
        self.sqrt()
    }
}

/// A station's feet, centre and radius in a scalar.
struct Feet<T> {
    f: [Vec3<T>; 2],
    c: Vec3<T>,
    r: T,
    /// The unit normals towards the ball at the feet: the radii are `-r m`, which a series
    /// over a span holds without the span's own travel (`f - c` would double it).
    m: [Vec3<T>; 2],
    /// Whether the radius runs to zero at an end of the blend's law: the section is then
    /// read by the normals `m`, which the ball of no radius keeps ([`apex_by_normals`]).
    vanishes: bool,
    /// The circle the section lies on.
    circle: Circle<T>,
}

/// The circle a circular section lies on.
#[derive(Clone, Copy)]
enum Circle<T> {
    /// The ball's great circle through the feet.
    Great,
    /// A touch circle ([`Blend::touches`], row `PF1092`), by the centre's tangent `m'`
    /// along the spine.
    Touch(Vec3<T>),
    /// A touch circle whose `m'` is not known: no section is built.
    Unknown,
}

impl<T> Circle<T> {
    /// The touch circle by `rate`, where the blend's circles touch, else the great circle.
    fn of(blend: &Blend, rate: impl FnOnce() -> Option<Vec3<T>>) -> Self {
        if blend.touches() {
            rate().map_or(Self::Unknown, Self::Touch)
        } else {
            Self::Great
        }
    }
}

fn lifted<T: Ring>(v: Vec3) -> Vec3<T> {
    Vec3::new(T::lift(v.x), T::lift(v.y), T::lift(v.z))
}

fn hom<T: Ring>(p: Vec3<T>, w: T) -> Hom<T> {
    [p.x * w, p.y * w, p.z * w, w]
}

/// The apex where the tangents at `c + a` and `c + b` meet, and `cos(theta / 2)`.
fn apex<T: Field>(c: Vec3<T>, a: Vec3<T>, b: Vec3<T>, r: T) -> (Vec3<T>, T) {
    let m = a + b;
    let mm = m.dot(m);
    let half = mm.root() / (T::lift(2.0) * r);
    (c + m * (T::lift(2.0) * r * r / mm), half)
}

/// [`apex`] with its radii `a = -r m`, `b = -r n` by the unit normals `m` and `n`: the
/// radius divides nothing, so it may be zero, where the three control points are one.
fn apex_by_normals<T: Field>(c: Vec3<T>, m: Vec3<T>, n: Vec3<T>, r: T) -> (Vec3<T>, T) {
    let s = m + n;
    let ss = s.dot(s);
    (c - s * (T::lift(2.0) * r / ss), ss.root() / T::lift(2.0))
}

/// Where the tangents at the feet `f1` and `f2` meet, square to the unit normals `m1` and
/// `m2` in their plane: `f1 + t ((f2 - f1) . m2) / (t . m2)` with `t = (m1 x m2) x m1`
/// along the tangent at `f1` (the pin's `tangent_conic`, `fillet_solver/p2.rs`), whatever
/// the offsets the normals were read at. [`apex`] for equal offsets.
fn apex_of_tangents<T: Field>(f1: Vec3<T>, f2: Vec3<T>, m1: Vec3<T>, m2: Vec3<T>) -> Vec3<T> {
    let t = m1.cross(m2).cross(m1);
    f1 + t * ((f2 - f1).dot(m2) / t.dot(m2))
}

/// The control points of `layout` at the feet `feet`, about the origin `o`; `None` for a
/// Gⁿ section (read from [`Blend::section_at`]), or a touch circle whose `m'` is not known.
fn controls<T: Field>(layout: Layout, feet: &Feet<T>, o: Vec3) -> Option<Vec<Hom<T>>> {
    let o = lifted::<T>(o);
    let one = T::lift(1.0);
    let [f1, f2] = feet.f;
    let [m1, m2] = feet.m;
    // the section circle: its centre, radius and the unit normals its radii to the feet are
    // `-r` times, and whether it is read by those normals (the radius may then be zero)
    let (c, r, [m1, m2], by_normals) = match feet.circle {
        _ if layout == Layout::Chord => (feet.c, feet.r, [m1, m2], feet.vanishes),
        Circle::Great => (feet.c, feet.r, [m1, m2], feet.vanishes),
        Circle::Unknown => return None,
        // a touch circle (row `PF1092`, the pin's `evaluate_definition`, n = 1): the plane
        // square to `m'` through the feet cuts the ball in it, about the ball's centre moved
        // along `m'` by `-r (m . m') / m' . m'` (`m . m' = r'` at either foot); its radii are
        // the normals' parts square to `m'`, `r sqrt(1 - (m . m')^2 / m' . m')` long, so a
        // radius that runs to zero divides nothing
        Circle::Touch(d) => {
            let dd = d.dot(d);
            let square = |m: Vec3<T>| m - d * (m.dot(d) / dd);
            let (p1, p2) = (square(m1), square(m2));
            let (k1, k2) = (p1.dot(p1).root(), p2.dot(p2).root());
            let c = feet.c - d * (feet.r * m1.dot(d) / dd);
            (c, feet.r * k1, [p1 * (one / k1), p2 * (one / k2)], true)
        }
    };
    let (a, b) = (f1 - c, f2 - c);
    let (f1, f2, c) = (f1 - o, f2 - o, c - o);
    let tip = |a, b, m, n| {
        if by_normals {
            apex_by_normals(c, m, n, r)
        } else {
            apex(c, a, b, r)
        }
    };
    Some(match layout {
        Layout::Chord => vec![hom(f1, one), hom(f2, one)],
        Layout::Arc => {
            let (p, h) = tip(a, b, m1, m2);
            vec![hom(f1, one), hom(p, h), hom(f2, one)]
        }
        Layout::Conic { k, apart } => {
            let p = if apart {
                apex_of_tangents(f1, f2, m1, m2)
            } else {
                tip(a, b, m1, m2).0
            };
            vec![hom(f1, one), hom(p, T::lift(k)), hom(f2, one)]
        }
        Layout::TwoArcs => {
            // the middle radius, and the unit normal it is `-r` times
            let (mid, n) = if by_normals {
                let s = m1 + m2;
                let n = s * (one / s.dot(s).root());
                (n * -r, n)
            } else {
                let m = a + b;
                (m * (r / m.dot(m).root()), m1)
            };
            let (p1, h1) = tip(a, mid, m1, n);
            let (p2, h2) = tip(mid, b, n, m2);
            vec![
                hom(f1, one),
                hom(p1, h1),
                hom(c + mid, one),
                hom(p2, h2),
                hom(f2, one),
            ]
        }
        Layout::Smooth { .. } => return None,
    })
}

/// The feet of the station `s` of `blend`; the normals are its radii's, or where the
/// radius runs to zero the supports' own there. A touch circle's `m'` is the middle of the
/// centre's series' first coefficient at the station, read from `side` ([`centre_rate`]).
fn station_feet(blend: &Blend, s: &FeetNear, side: Approach) -> Feet<f64> {
    let [f1, f2] = s.feet;
    let (f, c, [r1, r2]) = (
        [f1 - Point3::ORIGIN, f2 - Point3::ORIGIN],
        s.centre - Point3::ORIGIN,
        s.offsets,
    );
    let [p1, p2] = f;
    let vanishes = blend.vanishes();
    let own = vanishes
        .then(|| station::feet_at(blend, s.t, s.uv))
        .flatten();
    Feet {
        f,
        c,
        r: r1,
        m: own.map_or_else(
            || [(c - p1) * (1.0 / r1), (c - p2) * (1.0 / r2)],
            |own| own.m,
        ),
        vanishes,
        circle: Circle::of(blend, || centre_rate(blend, s, side)),
    }
}

/// The centre's tangent `m'` along the spine at the station `s`: the middle of the first
/// coefficient of the centre's series, the feet proved about `s` by Krawczyk's test at its
/// own `t` (the series the net's knots read, row `PF1092`), the spine and a foot on a knot
/// line of its support read from `side` ([`knot_lines`]); `None` where it is not proved.
fn centre_rate(blend: &Blend, s: &FeetNear, side: Approach) -> Option<Vec3> {
    let (t, x) = (Ivl::from(s.t), feet_x(s));
    let lines = knot_lines(blend, s.t, side, x);
    let ov = station::over_met_on(blend, t, side, x, lines).ok()?;
    let sol = station_solved_on(blend, t, side, x, lines, &ov, 2)?;
    let d = sol.feet.c.map(|c| c.at(1));
    let d = Vec3::new(d.x.mid(), d.y.mid(), d.z.mid());
    (d.is_finite() && d.dot(d) > 0.0).then_some(d)
}

impl Blend {
    /// The circle the circular section at station `s` lies on, its centre and radius: the
    /// ball's great circle, or for a rolling ball of varying radius the circle it touches the
    /// envelope along (row `PF1092`, the pin's touch circle), its centre moved along the
    /// centres' tangent `c'` to the plane through both feet square to it.
    ///
    /// `side` is the side of `s` the round it is a section of lies on: at a knot of the spine
    /// or a knot line of a support, `c'` is that side's piece's (a round ending on such a
    /// line, row `PF6407`).
    ///
    /// # Errors
    ///
    /// [`StationError::Undecided`] where the centres' tangent is not proved at `s`.
    pub fn section_circle(
        &self,
        s: &Station,
        side: Approach,
    ) -> Result<(Point3, f64), StationError> {
        let (c, [f0, _]) = (s.centre(), s.feet());
        if !self.touches() {
            return Ok((c, s.radius()));
        }
        let undecided = StationError::Undecided {
            t: s.t(),
            residual: None,
        };
        let near = s.near();
        let d = centre_rate(self, &near, side).ok_or(undecided)?;
        let m = f0 - c;
        let centre = c + d * (m.dot(d) / d.dot(d));
        let r = (f0 - centre).length();
        Ok((centre, r))
    }
}

/// Whether a varying ball's envelope folds over a run ([`Blend::balls_fold`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Folding {
    /// It does not: proved over the whole run.
    Clear,
    /// Proved not to, but for the last piece before a tangent end: there only the balls in a box
    /// proposed for it are ([`BALLS_FOLD_BASIS`]), and that the exact run stays in that box is
    /// not proved.
    ClearToClose {
        /// The radius at such an end.
        radius: f64,
    },
    /// It does, from the ball of this radius on: its progress read not above zero
    /// ([`BALLS_FOLD_BASIS`]).
    Folds {
        /// The radius where the fold starts.
        radius: f64,
    },
    /// Neither is shown: no station read folds, and a span is not proved.
    Undecided {
        /// The radius at the span's middle.
        radius: f64,
    },
}

impl Folding {
    /// Whether the run is proved free of a fold.
    #[must_use]
    pub const fn is_clear(self) -> bool {
        matches!(self, Self::Clear)
    }
}

/// Toward an end where the supports are tangent, a span the narrow arc's bound
/// ([`narrow::progress_over`]) does not prove is halved without the series being tried where the
/// unit normals at the feet of its middle stand no farther apart than this: about 7 degrees,
/// where the arc adds at most 0.002 of the progress at the feet, so what the bound gives away
/// is little. Not so beside a knot line, which the bound does not cross. It changes a span's cost, never an answer that is proved.
const NARROW: f64 = 0.125;

/// How often a run's span is halved before the piece left at a tangent end is taken whole,
/// by the box proposed for its feet ([`narrow::closing_box`]): a run's 4096th, where the
/// station's own box is still proved beside it on every case met (it is lost some `1e-5`
/// from the end).
const CLOSE_DEPTH: usize = 12;

/// Gauss-Newton steps from a foot to a point of the surface a run's 4096th away
/// ([`Blend::feet_of`]): the point lies on the surface, so each step squares the miss.
const FOOT_STEPS: usize = 4;

/// Spans of a touch-circle round's regularity test (row `PF1092`, [`Blend::balls_fold`]) are
/// halved at most this many times below the spine's own spans.
const FOLD_DEPTH: usize = 24;

/// How often [`Blend::stops_fitting`] halves the step between two of the scan's stations: to
/// `2^-20` of it.
const FIT_STEPS: usize = 20;

/// The pin's scan of a round for folding balls (`ball_is_regular`): this many steps over
/// the run, before the certified spans.
const FOLD_STEPS: usize = 32;

/// The most evaluations [`Blend::fold_onset`]'s bracketed solve takes. Its bracket shrinks
/// superlinearly (Illinois), about a dozen evaluations to the run's resolution; this bounds a
/// progress that is not smooth across the bracket, where it falls back to halving.
const ONSET_STEPS: usize = 60;

/// The first box [`Blend::span_regular`] tries about a narrow span's middle feet: this many
/// times the feet's way to the span's ends, and no less than [`SWEEP_LEAST`] of `1 + |x|`.
const SWEEP: f64 = 1.5;

/// [`SWEEP`]'s least radius, the rounding of the feet.
const SWEEP_LEAST: f64 = 1e-12;

/// The basis of a fold [`Blend::balls_fold`] names: the pin's closed form read in `f64` at a
/// station, or a span still unproved at the floor. A regular round is certified.
pub const BALLS_FOLD_BASIS: Basis = Basis::Sampled {
    owed: Owed::BallsFold,
};

/// How far the middle of a varying ball's touch circle, on its arc between the feet, stands from
/// below `t` to above it, an upper bound in mm: `x` the feet's parameters below and above, on
/// `lines`. `None` where a side is not proved.
fn circle_turned(blend: &Blend, t: f64, x: [[f64; 4]; 2], lines: Lines) -> Option<f64> {
    let ts = Ivl::from(t);
    let middle = |side: Approach, x: [f64; 4]| -> Option<Vec3<Ivl>> {
        let ov = station::over_met_on(blend, ts, side, x, lines).ok()?;
        let feet = station_solved_on(blend, ts, side, x, lines, &ov, 2)?.feet;
        let (c, d) = (feet.c.map(|c| c.at(0)), feet.c.map(|c| c.at(1)));
        let [f0, f1] = feet.f.map(|f| f.map(|f| f.at(0)));
        // the circle's centre, on the plane through the feet square to `d`
        let m = f0 - c;
        let centre = c + d * (m.dot(d) / d.norm_squared());
        let chord = (f0 + f1) * Ivl::from(0.5);
        Some(centre + (chord - centre).unit()? * (f0 - centre).norm())
    };
    let [below, above] = x;
    let gap = (middle(Approach::Above, above)? - middle(Approach::Below, below)?).norm();
    gap.is_finite().then_some(gap.hi)
}

impl Blend {
    /// Whether the balls of a rolling ball of varying radius ([`Blend::touches`]) fold over
    /// one another over `along` (row `PF1092`; the pin's `ball_regular`, `BallsFold`): the
    /// envelope is regular where every point `p` of every touch circle's arc is progressive,
    /// `|c'|^2 - r'^2 - r r'' - (p - c) . c'' > 0`.
    ///
    /// - The pin's scan first: the first of [`FOLD_STEPS`] stations whose arc's progress (the
    ///   pin's closed form over the arc) is not above zero brackets the fold with the station
    ///   before it, and its onset is solved there ([`Blend::fold_onset`]). A dip between two
    ///   earlier stations is not looked for: proving the run before the station positive
    ///   costs some 40 times the scan (`Owed::BallsFold`).
    /// - Then the spans, left to right: a span is proved where the centres' and radii's series
    ///   over it (Krawczyk's feet box) bound the progress below, the arc within the hull of its
    ///   two arcs' control points. A span not proved is halved, [`FOLD_DEPTH`] times at most.
    ///   One still unproved at that floor is read at its middle: not above zero there, the
    ///   first fold lies between the span's start (every span before it is proved) and the
    ///   middle, and its onset is solved there; a dip between two of the scan's stations is
    ///   found so. A building round never reaches the floor, so it reads no middle.
    /// - A span whose feet meet a knot line of a NURBS support is proved on every piece they
    ///   may stand on ([`lines::progress_across`], row PF6407), the wall there read
    ///   as the one its rounded points stand for ([`Corrected`](super::corrected::Corrected)): the
    ///   seam between two quarters of a wall is not a fold. One not so proved is undecided, in every mode.
    /// - Two spans that meet are proved to follow the same balls there
    ///   ([`lines::one_branch`]); else the join is undecided, refused at its radius.
    // perf: one more value of the system for each join of two spans; beside a knot line, or
    // where the spine turns, a point box and Newton's root
    ///
    /// `tol` is the operation's accuracy, in mm: the most the corrected wall's ball may stand from
    /// the stored wall's, and the ball move at a knot of the spine that turns.
    ///
    /// Toward an end of the run where the supports are tangent (`tangent`, at `along`'s least
    /// and greatest `t`; row `PF7169`) the touch arc narrows to a point and the series spreads
    /// without bound though the progress does not. A narrow span ([`NARROW`]) is proved there
    /// by the narrow arc's bound over its feet's box, or beside a knot line piece by piece as any
    /// other. The last piece ([`CLOSE_DEPTH`]) is read over a box proposed for it from its two
    /// ends' feet ([`narrow::closing_box`]): every ball whose feet lie in that box is proved, and
    /// the feet where the piece starts are proved to lie in it. Nothing says more: the exact run
    /// may leave the box, and so may the feet it ends at where the box is cut at a knot line
    /// (which is then not crossed). That is owed: [`Folding::ClearToClose`].
    ///
    /// A round held on an edge ([`Blend::hold_line`]) is undecided, at its least radius.
    /// [`Folding::Clear`] where every span is proved. [`Folding::Folds`] at the fold's onset, read
    /// ([`BALLS_FOLD_BASIS`], owed [`Owed::BallsFold`]). [`Folding::Undecided`] for a span still
    /// unproved at the floor whose middle does not read as a fold, and where the ball stops
    /// fitting ([`Blend::stops_fitting`]); a fold between two stations before that is not looked for. Decided from the law and
    /// supports before any net.
    ///
    /// # Errors
    ///
    /// [`Stopped`] from `stop`.
    pub fn balls_fold(
        &self,
        along: Extent1d,
        tol: f64,
        tangent: [bool; 2],
        stop: &Stop,
    ) -> Result<Folding, Stopped> {
        if let Some(held) = self.hold_line() {
            return Ok(Folding::Undecided {
                radius: held.min_effective_r.mm(),
            });
        }
        if !self.touches() {
            return Ok(Folding::Clear);
        }
        let (t0, t1) = (along.min(), along.max());
        let seeds = Seeds::marched(self, t0, t1, stop)?;
        let folds = |t: f64| progress_at(self, t, &seeds).is_some_and(|p| !(p > 0.0));
        let mut before = t0;
        for k in 0..=FOLD_STEPS {
            stop.check()?;
            let t = t0 + (t1 - t0) * k as f64 / FOLD_STEPS as f64;
            // no arc to read at a tangent end itself
            let [first, last] = tangent;
            if (k == 0 && first) || (k == FOLD_STEPS && last) {
                continue;
            }
            if folds(t) {
                return Ok(Folding::Folds {
                    radius: self.fold_onset(before, t, &seeds),
                });
            }
            before = t;
        }
        if let Some(radius) = self.stops_fitting(&seeds, tangent) {
            return Ok(Folding::Undecided { radius });
        }
        let spans = cuts(self.spine(), along);
        let mut stack: Vec<(f64, f64, usize)> = spans
            .windows(2)
            .rev()
            .filter_map(|w| match w {
                [a, b] if b > a => Some((*a, *b, 0)),
                _ => None,
            })
            .collect();
        let mut closed = None;
        let mut before: Option<Regular> = None;
        while let Some((a, b, depth)) = stack.pop() {
            stop.check()?;
            let [first, last] = tangent;
            let end = if last && b >= t1 {
                Some((a, b))
            } else {
                (first && a <= t0).then_some((b, a))
            };
            let regular = match end.filter(|_| depth >= CLOSE_DEPTH) {
                Some((far, end)) => {
                    let held = self.closing_regular(far, end, &seeds);
                    if held.is_some() {
                        closed = Some(end);
                    }
                    held.map(Regular::Closing)
                }
                None => self
                    .span_regular([a, b], (t0, t1, tangent), &seeds, tol)
                    .map(Regular::Span),
            };
            if let Some(span) = regular {
                // the spans come in order, so the one before ends at `a`
                if (before.as_ref()).is_some_and(|w| !w.meets(self, a, &span, tol)) {
                    return Ok(Folding::Undecided {
                        radius: radius_at(self, a, &seeds),
                    });
                }
                before = Some(span);
                continue;
            }
            let mid = 0.5 * (a + b);
            if depth >= FOLD_DEPTH || !(a < mid && mid < b) {
                // every span before `a` is proved: a fold here is the first
                return Ok(if folds(mid) {
                    Folding::Folds {
                        radius: self.fold_onset(a, mid, &seeds),
                    }
                } else {
                    Folding::Undecided {
                        radius: radius_at(self, mid, &seeds),
                    }
                });
            }
            stack.push((mid, b, depth + 1));
            stack.push((a, mid, depth + 1));
        }
        Ok(closed.map_or(Folding::Clear, |end| Folding::ClearToClose {
            radius: radius_at(self, end, &seeds),
        }))
    }

    /// The radius at which the ball stops fitting between the supports: two of the scan's stations
    /// in a row have no ball (one alone may be Newton's failure), so no span over them can be
    /// proved. Bisected from the station before them, to the last ball had. A `tangent` end, where
    /// the station is singular, says nothing.
    // perf: the spans before that point shrink toward it: proving them all first, only to refuse
    // the run at it, took 65 s in a debug build (row PF7169)
    fn stops_fitting(&self, seeds: &Seeds, tangent: [bool; 2]) -> Option<f64> {
        let [first, last] = tangent.map(usize::from);
        let on = first..seeds.ts.len().checked_sub(last)?;
        let (ts, xs) = (seeds.ts.get(on.clone())?, seeds.xs.get(on)?);
        let k = (xs.windows(2)).position(|w| w.iter().all(Option::is_none))?;
        let (mut had, mut none) = (*ts.get(k.checked_sub(1)?)?, *ts.get(k)?);
        for _ in 0..FIT_STEPS {
            let mid = 0.5 * (had + none);
            if seeds.station(self, mid).is_ok() {
                had = mid;
            } else {
                none = mid;
            }
        }
        Some(radius_at(self, had, seeds))
    }

    /// The box proposed for the run from its station at `far` to its tangent `end`
    /// ([`narrow::closing_box`]), where every ball with its feet in it is proved not to fold;
    /// else `None`. That the run stays in it is not shown.
    fn closing_regular(&self, far: f64, end: f64, seeds: &Seeds) -> Option<[Ivl; 4]> {
        let x = station_x(&seeds.station(self, far).ok()?);
        let close = self.feet_of(self.spine().point(end), x)?;
        let y = narrow::closing_box(self, x, close)?;
        let least = narrow::progress_over(self, Ivl::new(far.min(end), far.max(end)), x, y)?;
        (least > 0.0).then_some(y)
    }

    /// The span `a..b` of [`Blend::balls_fold`]'s `run` (its ends and which of them are tangent),
    /// where it is proved that no ball folds over it: by the narrow arc's bound
    /// ([`narrow::progress_over`]), which holds for an arc of any width under a half turn, then
    /// by the series ([`progress_over`]). A narrow arc toward a tangent end ([`NARROW`]) that the
    /// bound does not prove is read by the series only where its feet come near a knot line, on
    /// each piece the line parts ([`lines::progress_across`]).
    // perf: the bound reads each foot once where the series solves the section to order three,
    // and proves far wider spans: the tricylinder's edge, 2 to 1, 593 spans in 0.09 s where the
    // series took 43 909 in 5.1 s; 1 to 2, 359 in 0.06 s for 12 933 in 1.8 s (row PF7169)
    fn span_regular(
        &self,
        [a, b]: [f64; 2],
        (t0, t1, [first, last]): (f64, f64, [bool; 2]),
        seeds: &Seeds,
        tol: f64,
    ) -> Option<lines::Proved> {
        let series = || progress_over(self, [a, b], seeds, tol).filter(|p| p.least > 0.0);
        let ts = Ivl::new(a, b);
        let mid = 0.5 * (a + b);
        let Ok(s) = seeds.station(self, mid) else {
            return series();
        };
        // the box the feet sweep, from the span's end stations: toward a tangent end the system
        // is nearly singular, and the search grown from Newton's step alone ([`station::over`])
        // proves only spans that shrink with the square of the distance to the end
        let x = station_x(&s);
        let swept = || {
            let mut radius = x.map(|c| SWEEP_LEAST * (1.0 + c.abs()));
            for t in [a, b] {
                let at = seeds.station(self, t).ok()?;
                for ((r, y), c) in radius.iter_mut().zip(station_x(&at)).zip(x) {
                    *r = r.max(SWEEP * (y - c).abs());
                }
            }
            let ov = station::over_box(self, ts, x, radius, station::Held::Read)?;
            let least = narrow::progress_over(self, ts, x, ov.root)?;
            (least > 0.0).then(|| lines::Proved {
                least,
                mid,
                pieces: vec![(OFF_LINES, x, ov)],
            })
        };
        if let Some(span) = swept() {
            return Some(span);
        }
        let toward = (first && mid - t0 <= t1 - mid) || (last && t1 - mid <= mid - t0);
        let [f0, f1] = s.near().feet;
        if !(toward && (f0 - f1).length() <= NARROW * s.radius()) {
            return series();
        }
        // a knot line inside the narrow arc may stay inside one of the halves however often the
        // span is halved, and the bound above reads one piece: the pieces are proved each
        let met = span_lines(self, [a, b], x, seeds)?;
        if !on_a_line(met) {
            return None;
        }
        lines::progress_across(self, [a, b], x, met, tol).filter(|p| p.least > 0.0)
    }

    /// The parameters on each support of its point nearest `p`, by Gauss-Newton from the feet
    /// `x`, in `f64`: where a run closes on a point of both supports.
    fn feet_of(&self, p: Point3, x: [f64; 4]) -> Option<[f64; 4]> {
        let [u1, v1, u2, v2] = x;
        let [s1, s2] = self.supports();
        let foot = |s: &super::Support, u: f64, v: f64| {
            let mut uv = Point2::new(u, v);
            for _ in 0..FOOT_STEPS {
                let j = s.surface().jet::<1>(uv, [Approach::Above; 2]);
                let (at, su, sv) = (j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?);
                let d = p - Point3::ORIGIN - at;
                let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
                let w = e * g - f * f;
                let (bu, bv) = (d.dot(su), d.dot(sv));
                uv = Point2::new(uv.x + (g * bu - f * bv) / w, uv.y + (e * bv - f * bu) / w);
            }
            (uv.x.is_finite() && uv.y.is_finite()).then_some(uv)
        };
        let (f, g) = (foot(s1, u1, v1)?, foot(s2, u2, v2)?);
        Some([f.x, f.y, g.x, g.y])
    }

    /// The radius where the arc's progress falls to zero between `a` (above zero) and `b`
    /// (not above): a bracketed solve on the pin's closed form (its onset bisects 40 times),
    /// Illinois steps kept inside the bracket, to the bracket's floating-point resolution or
    /// [`ONSET_STEPS`] evaluations, a step that would leave the bracket halving it instead;
    /// the radius at the end whose progress is nearer zero. A progress not had inside is taken
    /// as not above zero, as [`Blend::balls_fold`] reads it.
    fn fold_onset(&self, a: f64, b: f64, seeds: &Seeds) -> f64 {
        let at = |t: f64| progress_at(self, t, seeds).unwrap_or(f64::NEG_INFINITY);
        let (mut lo, mut hi) = (a, b);
        let (mut flo, mut fhi) = (at(lo), at(hi));
        // the values read at the ends, before Illinois halves the one kept
        let (mut plo, mut phi) = (flo, fhi);
        if !(flo > 0.0) {
            return radius_at(self, lo, seeds);
        }
        // the end kept twice in a row has its value halved (Illinois)
        let mut kept = 0_i8;
        for _ in 0..ONSET_STEPS {
            let half = 0.5 * (lo + hi);
            if !(lo < half && half < hi) {
                break;
            }
            let t = if fhi.is_finite() {
                let s = lo + (hi - lo) * flo / (flo - fhi);
                if lo < s && s < hi { s } else { half }
            } else {
                half
            };
            let f = at(t);
            if f > 0.0 {
                lo = t;
                flo = f;
                plo = f;
                if kept < 0 {
                    fhi *= 0.5;
                }
                kept = kept.min(0) - 1;
            } else {
                hi = t;
                fhi = f;
                phi = f;
                if kept > 0 {
                    flo *= 0.5;
                }
                kept = kept.max(0) + 1;
            }
            if hi - lo <= f64::EPSILON * (lo.abs().max(hi.abs()).max(1.0)) {
                break;
            }
        }
        // the end the progress is nearer zero at: Illinois may leave the other one behind
        radius_at(self, if plo < -phi { lo } else { hi }, seeds)
    }
}

/// A part of a run over which [`Blend::balls_fold`] proved that no ball folds.
enum Regular {
    /// A span, on the branch its boxes hold.
    Span(lines::Proved),
    /// The last piece at a tangent end: every ball with its feet in this box
    /// ([`narrow::closing_box`]), which the run is not proved to stay in.
    Closing([Ivl; 4]),
}

impl Regular {
    /// Whether what was proved of `self` and of `after`, which meet at `t`, is proved to hold of
    /// one ball there. Two spans' balls are the same ([`lines::one_branch`]). Beside a closing
    /// piece it is membership only: the span's feet at `t` lie in the piece's box
    /// ([`lines::feet_within`]), so the piece starts among the balls proved. It does not say that
    /// the box holds no second ball at `t`, nor that the run stays in it past `t`.
    fn meets(&self, blend: &Blend, t: f64, after: &Self, tol: f64) -> bool {
        match (self, after) {
            (Self::Span(w), Self::Span(span)) => lines::one_branch(blend, t, w, span, tol),
            (Self::Span(span), Self::Closing(y)) | (Self::Closing(y), Self::Span(span)) => {
                lines::feet_within(blend, t, span, *y)
            }
            // a run is halved long before its two closing pieces meet
            (Self::Closing(_), Self::Closing(_)) => false,
        }
    }
}

/// The stations of [`Blend::balls_fold`]'s scan, each Newton's root started at its
/// neighbour's: the supports' rails are one point each before any trace (the reading's
/// feet), which Newton reaches from only near that point, so the scan is marched out from
/// its middle station, or the nearest to it that has a root, started at the rails, to either
/// end. A station whose root is not had starts the next one from the last root that was.
struct Seeds {
    /// The scan's parameters, in order.
    ts: Vec<f64>,
    /// The feet's parameters at each, where the station was had.
    xs: Vec<Option<[f64; 4]>>,
}

impl Seeds {
    fn marched(blend: &Blend, t0: f64, t1: f64, stop: &Stop) -> Result<Self, Stopped> {
        let ts: Vec<f64> = (0..=FOLD_STEPS)
            .map(|k| t0 + (t1 - t0) * k as f64 / FOLD_STEPS as f64)
            .collect();
        let mut xs: Vec<Option<[f64; 4]>> = vec![None; ts.len()];
        // the middle, or the nearest to it where a ball fits (row PF7169)
        let mut from: Vec<usize> = (0..ts.len()).collect();
        from.sort_by_key(|k| k.abs_diff(FOLD_STEPS / 2));
        let mut found = None;
        for k in from {
            stop.check()?;
            let Some(&t) = ts.get(k) else { continue };
            if let Ok(s) = station::solve(blend, t) {
                found = Some((k, station_x(&s)));
                break;
            }
        }
        let Some((mid, x)) = found else {
            return Ok(Self { ts, xs });
        };
        let rails = Some(x);
        if let Some(x) = xs.get_mut(mid) {
            *x = rails;
        }
        for range in [
            (mid + 1..ts.len()).collect::<Vec<_>>(),
            (0..mid).rev().collect::<Vec<_>>(),
        ] {
            let mut last = rails;
            for k in range {
                stop.check()?;
                let (Some(x), Some(&t), Some(slot)) = (last, ts.get(k), xs.get_mut(k)) else {
                    break;
                };
                let got = station::solve_from(blend, t, x).ok().map(|s| station_x(&s));
                *slot = got;
                last = got.or(last);
            }
        }
        Ok(Self { ts, xs })
    }

    /// The root had at the scan's station nearest `t`, if any was.
    fn near(&self, t: f64) -> Option<[f64; 4]> {
        self.ts
            .iter()
            .zip(&self.xs)
            .filter_map(|(&s, x)| x.map(|x| ((s - t).abs(), x)))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, x)| x)
    }

    /// The station at `t`, started at the nearest root the scan had, else at the rails.
    fn station(&self, blend: &Blend, t: f64) -> Result<Station, StationError> {
        match self.near(t) {
            Some(x) => station::solve_from(blend, t, x),
            None => station::solve(blend, t),
        }
    }
}

/// The ball's radius at spine parameter `t`: the station's, else the law's.
fn radius_at(blend: &Blend, t: f64, seeds: &Seeds) -> f64 {
    seeds.station(blend, t).map_or_else(
        |_| match blend.size() {
            Size::Law(law) => law.at(t),
            _ => f64::NAN,
        },
        |s| s.radius(),
    )
}

/// The least progress over the touch circle's arc at `t` (the pin's `judge_ball_at`): the
/// feet's and the arc's most, `a cos(phi) + b sin(phi)` over its angle. `None` where the
/// station or its series is not had.
fn progress_at(blend: &Blend, t: f64, seeds: &Seeds) -> Option<f64> {
    let s = seeds.station(blend, t).ok()?;
    progress_of(blend, &s.near(), true).map(|(least, _)| least)
}

impl Blend {
    /// The least progress `|c'|^2 - r'^2 - r r'' - (p - c) . c''` at the section `s`, over
    /// `|c'|^2` (the pin's `judge_ball_at`, its check 3: `f_tt / |c'|^2` on the section, row
    /// `PF1292`): over the feet, and with `arc` over the touch circle's arc between them too
    /// (the pin reads the arc for a circular section only). The envelope of the balls folds
    /// back on itself where it is not above zero. Read in `f64` at Newton's section, unproved,
    /// as the pin reads it (row `PF2500`: whether a section is judged does not hang on its
    /// proof). `None` where the derivatives are not had or the centre does not move
    /// (`c' = 0`).
    ///
    /// A ball of one constant radius (the only size the pin's scan judges a progress of) takes
    /// `c'` and `c''` as the pin does, in `f64` from the supports' jets at the feet
    /// ([`ball_progress`], row `SD3`); any other size from the station's series.
    #[must_use]
    pub fn progress(&self, s: &FeetNear, arc: bool) -> Option<f64> {
        let found = match self.size() {
            Size::Constant(_) => ball_progress(self, s, arc),
            _ => progress_of(self, s, arc),
        };
        found.map(|(least, cp2)| least / cp2)
    }

    /// A certified upper bound on the least progress at the section `s` (its feet as given),
    /// the numerator of [`Self::progress`] (`|c'|^2 > 0`, so its sign is the verdict's): below
    /// zero, the balls' envelope is proved to fold back at `s` (row `PF2330`). The progress is
    /// enclosed over the section's series at each foot, and with `arc` at the point of the touch
    /// circle's arc where [`Self::progress`] reads its least: a point taken on the arc
    /// between the feet in the enclosed frame (a non-negative mix of the radii to the feet,
    /// scaled to the circle), so the true least is no more than any of them. `None` where the
    /// series is not had or does not enclose the progress.
    #[must_use]
    pub fn progress_below(&self, s: &FeetNear, arc: bool) -> Option<f64> {
        let (t, x) = (s.t, feet_x(s));
        let ov = station::over(self, Ivl::from(t), Approach::Above, x)?;
        let sol = station_solved(self, Ivl::from(t), Approach::Above, x, &ov, 3)?;
        let at = |v: Vec3<Ser>, k: usize| v.map(|s| s.at(k));
        let feet = &sol.feet;
        let (c, cp) = (at(feet.c, 0), at(feet.c, 1));
        let cpp = at(feet.c, 2) * Ivl::from(2.0);
        let (r, rp, rpp) = (feet.r.at(0), feet.r.at(1), feet.r.at(2) * Ivl::from(2.0));
        let a0 = cp.dot(cp) - rp * rp - r * rpp;
        let [f0, f1] = feet.f.map(|f| at(f, 0));
        let term = |p: Vec3<Ivl>| (a0 - (p - c).dot(cpp)).hi;
        let mut most = term(f0).min(term(f1));
        if arc {
            // the arc's point at the angle of `progress_of`'s least, read at the middles
            let mid = |v: Vec3<Ivl>| Vec3::new(v.x.mid(), v.y.mid(), v.z.mid());
            let (cm, cpm, cppm) = (mid(c), mid(cp), mid(cpp));
            let (f0m, f1m) = (mid(f0), mid(f1));
            let mm = cm + cpm * ((f0m - cm).dot(cpm) / cpm.dot(cpm));
            let (e1, q) = (f0m - mm, f1m - mm);
            let rho = e1.length();
            let e1 = e1 * (1.0 / rho);
            let e2 = q - e1 * q.dot(e1);
            let (e2, len) = (e2 * (1.0 / e2.length()), e2.length());
            let phi = fmath::atan2(q.dot(e2), q.dot(e1));
            let star = fmath::atan2(e2.dot(cppm), e1.dot(cppm));
            if len > 0.0 && rho > 0.0 && star > 0.0 && star < phi {
                // the slerp weights of `star` between the radii to the feet: both positive
                let (wa, wb) = (fmath::sin(phi - star), fmath::sin(star));
                let cp2 = cp.dot(cp);
                if cp2.lo > 0.0 {
                    let mm = c + cp * ((f0 - c).dot(cp) / cp2);
                    let (ra, rb) = (f0 - mm, f1 - mm);
                    let w = ra * Ivl::from(wa) + rb * Ivl::from(wb);
                    let (rho, wl) = (ra.norm(), w.norm());
                    if wl.lo > 0.0 {
                        most = most.min(term(mm + w * (rho / wl)));
                    }
                }
            }
        }
        most.is_finite().then_some(most)
    }
}

/// [`Blend::progress`] from the station's series: the least progress and `|c'|^2`.
fn progress_of(blend: &Blend, s: &FeetNear, arc: bool) -> Option<(f64, f64)> {
    let (t, x) = (s.t, feet_x(s));
    let ov = station::over(blend, Ivl::from(t), Approach::Above, x)?;
    let sol = station_solved(blend, Ivl::from(t), Approach::Above, x, &ov, 3)?;
    let mid = |v: Vec3<Ser>, k: usize| Vec3::new(v.x.at(k).mid(), v.y.at(k).mid(), v.z.at(k).mid());
    let cp = mid(sol.feet.c, 1);
    let cpp = mid(sol.feet.c, 2) * 2.0;
    let (rp, rpp) = (sol.feet.r.at(1).mid(), 2.0 * sol.feet.r.at(2).mid());
    least_progress(s, cp, cpp, rp, rpp, arc)
}

/// A support's surface at a foot to its third partials, with its unit normal toward the
/// ball's centre and that normal's first and second partials (the pin's `sm_FaceJetAt`,
/// `ball_regular.rs` `face_jet_at`). `None` at a pole (`S_u x S_v` vanishes) or where a
/// partial is not had.
struct FootJet {
    su: Vec3,
    sv: Vec3,
    suu: Vec3,
    suv: Vec3,
    svv: Vec3,
    n: Vec3,
    nu: Vec3,
    nv: Vec3,
    nuu: Vec3,
    nuv: Vec3,
    nvv: Vec3,
}

impl FootJet {
    fn at(surface: &Surface, uv: Point2, to: Vec3) -> Option<Self> {
        let d = surface.jet::<3>(uv, [Approach::Above; 2]);
        let at = |i: usize, j: usize| d.get(i, j);
        let (su, sv, suu, suv, svv) = (at(1, 0)?, at(0, 1)?, at(2, 0)?, at(1, 1)?, at(0, 2)?);
        let (suuu, suuv, suvv, svvv) = (at(3, 0)?, at(2, 1)?, at(1, 2)?, at(0, 3)?);
        let m = su.cross(sv);
        let dl = m.length();
        // the pin's pole test
        if !(dl > EFF_ZERO * su.length() * sv.length()) || !(dl > 0.0) {
            return None;
        }
        let mu = suu.cross(sv) + su.cross(suv);
        let mv = suv.cross(sv) + su.cross(svv);
        let muu = suuu.cross(sv) + suu.cross(suv) * 2.0 + su.cross(suuv);
        let muv = suuv.cross(sv) + suu.cross(svv) + su.cross(suvv);
        let mvv = suvv.cross(sv) + suv.cross(svv) * 2.0 + su.cross(svvv);
        let n = m * (1.0 / dl);
        let (dlu, dlv) = (n.dot(mu), n.dot(mv));
        let nu = (mu - n * dlu) * (1.0 / dl);
        let nv = (mv - n * dlv) * (1.0 / dl);
        let dluu = nu.dot(mu) + n.dot(muu);
        let dluv = nv.dot(mu) + n.dot(muv);
        let dlvv = nv.dot(mv) + n.dot(mvv);
        let nuu = (muu - nu * (2.0 * dlu) - n * dluu) * (1.0 / dl);
        let nuv = (muv - nu * dlv - nv * dlu - n * dluv) * (1.0 / dl);
        let nvv = (mvv - nv * (2.0 * dlv) - n * dlvv) * (1.0 / dl);
        let side = if n.dot(to) < 0.0 { -1.0 } else { 1.0 };
        Some(Self {
            su,
            sv,
            suu,
            suv,
            svv,
            n: n * side,
            nu: nu * side,
            nv: nv * side,
            nuu: nuu * side,
            nuv: nuv * side,
            nvv: nvv * side,
        })
    }
}

/// [`Blend::progress`] of a ball of one constant radius `r`, as the pin's `judge_ball_at`
/// reads it (its steps 2 and 3, the constant ball's law `r' = r'' = 0`): the feet's motion
/// `x' = (u_1', v_1', u_2', v_2')` from the offset points' equations `O_1 = O_2`, differentiated
/// once with the centre's speed along `w = n_1 x n_2` fixed at one, then `c''` from them
/// differentiated twice. Both are `f64` solves of one 4 x 4 system at the feet, where the
/// station's series would solve its whole system to the third order in intervals. The ratio
/// `f_tt / |c'|^2` does not hang on how the centre's curve is parametrised (`f_t = 0` on the
/// section), so the scan's verdicts are the series' up to rounding. `None` where a foot is at
/// a pole, the normals are antipodal, or the system is singular (the pin's `Unjudged`).
fn ball_progress(blend: &Blend, s: &FeetNear, arc: bool) -> Option<(f64, f64)> {
    let r = s.offsets[0];
    let [s1, s2] = blend.supports();
    let jet = |support: &super::Support, k: usize| {
        let (uv, foot) = (*s.uv.get(k)?, *s.feet.get(k)?);
        FootJet::at(support.surface(), uv, s.centre - foot)
    };
    let (j0, j1) = (jet(s1, 0)?, jet(s2, 1)?);
    let ou = [j0.su + j0.nu * r, j1.su + j1.nu * r];
    let ov = [j0.sv + j0.nv * r, j1.sv + j1.nv * r];
    let w0 = j0.n.cross(j1.n);
    let dw = w0.length();
    if !(dw > EFF_ZERO) {
        return None;
    }
    let w = w0 * (1.0 / dw);
    let row = |k: usize| {
        let c = |v: Vec3| [v.x, v.y, v.z].get(k).copied().unwrap_or(0.0);
        [c(ou[0]), c(ov[0]), -c(ou[1]), -c(ov[1])]
    };
    let a = [
        row(0),
        row(1),
        row(2),
        [w.dot(ou[0]), w.dot(ov[0]), 0.0, 0.0],
    ];
    let x = solve4(&a, &[0.0, 0.0, 0.0, 1.0]).ok()?;
    let cp = ou[0] * x[0] + ov[0] * x[1];
    let uvp = [[x[0], x[1]], [x[2], x[3]]];
    let kv = [(&j0, uvp[0]), (&j1, uvp[1])].map(|(j, [du, dv])| {
        (j.suu + j.nuu * r) * (du * du)
            + (j.suv + j.nuv * r) * (2.0 * du * dv)
            + (j.svv + j.nvv * r) * (dv * dv)
    });
    let g = kv[0] - kv[1];
    let y = solve4(&a, &[-g.x, -g.y, -g.z, -w.dot(kv[0])]).ok()?;
    let cpp = kv[0] + ou[0] * y[0] + ov[0] * y[1];
    least_progress(s, cp, cpp, 0.0, 0.0, arc)
}

/// The least progress at the section `s` from the centre's first and second derivatives `cp`,
/// `cpp` and the radius's `rp`, `rpp` (the pin's `judge_ball_at`, from `f_tt` on): over the
/// feet, and with `arc` over the touch circle's arc between them. With `|c'|^2`; `None` where
/// the centre does not move.
fn least_progress(
    s: &FeetNear,
    cp: Vec3,
    cpp: Vec3,
    rp: f64,
    rpp: f64,
    arc: bool,
) -> Option<(f64, f64)> {
    let (c, [r, _], [f0, f1]) = (s.centre - Point3::ORIGIN, s.offsets, s.feet);
    let (f0, f1) = (f0 - Point3::ORIGIN, f1 - Point3::ORIGIN);
    let cp2 = cp.dot(cp);
    if !(cp2 > 0.0) {
        return None;
    }
    let a0 = cp2 - rp * rp - r * rpp;
    let mut least = (a0 - (f0 - c).dot(cpp)).min(a0 - (f1 - c).dot(cpp));
    let mm = c + cp * ((f0 - c).dot(cp) / cp2);
    let e1 = f0 - mm;
    let rho = e1.length();
    if arc && rho > 1e-12 * r {
        let e1 = e1 * (1.0 / rho);
        let q = f1 - mm;
        let e2 = q - e1 * q.dot(e1);
        let e2 = if e2.length() > 1e-12 * r {
            e2 * (1.0 / e2.length())
        } else {
            let w = cp.cross(e1);
            w * (1.0 / w.length())
        };
        let phi = fmath::atan2(q.dot(e2), q.dot(e1));
        let (da, db) = (e1.dot(cpp), e2.dot(cpp));
        let mut most = da.max(da * fmath::cos(phi) + db * fmath::sin(phi));
        let star = fmath::atan2(db, da);
        if star > 0.0 && star < phi {
            most = fmath::hypot(da, db);
        }
        least = least.min(a0 - (mm - c).dot(cpp) - rho * most);
    }
    least.is_finite().then_some((least, cp2))
}

/// A certified lower bound on the progress over every touch circle's arc of the span
/// `[a, b]`: the centres' and radii's series over the span, the arc in the hull of its two
/// arcs' control points (their weights above zero). `None` where the span's feet are not
/// proved.
///
/// The route is chosen from where the feet stand: a span whose feet come near a knot line of a
/// NURBS support is proved piece by piece ([`lines::progress_across`]), any other in the one
/// piece about its middle station. `tol` is the accuracy the corrected wall's ball is held to
/// there.
fn progress_over(
    blend: &Blend,
    [a, b]: [f64; 2],
    seeds: &Seeds,
    tol: f64,
) -> Option<lines::Proved> {
    let mid = 0.5 * (a + b);
    let x = station_x(&seeds.station(blend, mid).ok()?);
    let met = span_lines(blend, [a, b], x, seeds)?;
    if on_a_line(met) {
        return lines::progress_across(blend, [a, b], x, met, tol);
    }
    let ts = Ivl::new(a, b);
    let ov = station::over(blend, ts, Approach::Above, x)?;
    let least = progress_on(blend, ts, x, OFF_LINES, &ov)?;
    Some(lines::Proved {
        least,
        mid,
        pieces: vec![(OFF_LINES, x, ov)],
    })
}

/// The knot lines the feet of the span `[a, b]` come near, `x` its middle station's
/// ([`lines::lines_met`]); `None` where one coordinate's feet reach two.
fn span_lines(blend: &Blend, [a, b]: [f64; 2], x: [f64; 4], seeds: &Seeds) -> Option<Lines> {
    // perf: only a NURBS support has knot lines, so only it reads the span's end stations
    if !(blend.supports().iter()).any(|s| matches!(s.surface(), Surface::Nurbs(_))) {
        return Some(OFF_LINES);
    }
    let end = |t: f64| seeds.station(blend, t).map_or(x, |s| station_x(&s));
    lines::lines_met(blend, [end(a), x, end(b)])
}

/// The bound of [`progress_over`] from the feet's box `ov` over `ts` about `x`, the feet on
/// `lines` read on their sides.
fn progress_on(blend: &Blend, ts: Ivl, x: [f64; 4], lines: Lines, ov: &Over) -> Option<f64> {
    let sol = station_solved_on(blend, ts, Approach::Above, x, lines, ov, 3)?;
    let feet = &sol.feet;
    let at = |v: Vec3<Ser>, k: usize| v.map(|s| s.at(k));
    let (c, cp) = (at(feet.c, 0), at(feet.c, 1));
    let cpp = at(feet.c, 2) * Ivl::from(2.0);
    let (r, rp, rpp) = (feet.r.at(0), feet.r.at(1), feet.r.at(2) * Ivl::from(2.0));
    let a0 = cp.dot(cp) - rp * rp - r * rpp;
    // about a point near the span's centres: a control point is read back from its homogeneous
    // row through the arc's enclosed weight, which widens it by its distance from that point.
    // About the world's origin the spans were halved the more the further the body stood from
    // it (row PF6858). Moving to the point is interval arithmetic, so its rounding is counted
    let o = c.map(Ivl::mid);
    let to_c = lifted::<Ivl>(o) - c;
    let q = controls(Layout::TwoArcs, feet, o)?;
    let mut most = f64::NEG_INFINITY;
    for h in &q {
        let [x, y, z, w] = h.map(|s| s.at(0));
        if !(w.lo > 0.0) {
            return None;
        }
        let p = Vec3::new(x / w, y / w, z / w);
        most = most.max((p + to_c).dot(cpp).hi);
    }
    let least = a0.lo - most;
    least.is_finite().then_some(least)
}

/// The control points of the section at the station `s`, in `f64`.
fn section_controls(
    blend: &Blend,
    layout: Layout,
    s: &FeetNear,
    side: Approach,
    memo: &mut SectionMemo,
) -> Result<Vec<Hom<f64>>, NetError> {
    // feet held from the edge have no centre to read a conic's normals from
    if layout == Layout::Chord || !blend.size().from_edge() {
        let feet = station_feet(blend, s, side);
        if let Some(c) = controls(layout, &feet, Vec3::new(0.0, 0.0, 0.0)) {
            return Ok(c);
        }
        // the ball's great circle, which `section_near` reads, is not the touch circle
        if matches!(feet.circle, Circle::Unknown) {
            return Err(NetError::Station(StationError::Undecided {
                t: s.t,
                residual: None,
            }));
        }
    }
    let curve = blend.section_near(s, memo).map_err(NetError::Section)?;
    let c = curve.curve();
    let w = c.weights();
    Ok(c.points()
        .iter()
        .enumerate()
        .map(|(j, &[x, y, z])| {
            let wj = w.and_then(|w| w.get(j)).copied().unwrap_or(1.0);
            [x * wj, y * wj, z * wj, wj]
        })
        .collect())
}

// ------------------------------------------------------------------- the series solve

/// The direction of a cylinder's normal at the foot. The u partial
/// is a positive multiple of c Y - s X, and the v partial is Z, with
/// the cylinder sense included. Cancel the positive speed before
/// normalising, retaining the actual rounded frame in the cross.
struct CylinderSeries {
    c: Ser,
    s: Ser,
    a: Vec3<Ivl>,
    b: Vec3<Ivl>,
    nn: Ser,
}

fn cylinder_series(k: &crate::Cylinder, home: Home, u: Ser) -> CylinderSeries {
    let arc = k.arcs();
    let piece = arc.piece(home.at.x, Approach::Above);
    let (c, s) = arc.cos_sin(u, piece);
    let (cm, sm) = arc.cos_sin(Ivl::from(u.value().mid()), piece);
    let f = k.axes();
    let [x, y, z] = [f.x, f.y, f.z].map(|a| a.map(Ivl::from));
    let (a, b) = (y.cross(z), z.cross(x));
    let (one, two) = (Ivl::from(1.0), Ivl::from(2.0));
    // The arc rotates a fixed pair by a unit pair. Its squared
    // length is constant. Only the frame errors vary with angle.
    let nn = Ser::constant(cm.sqr() + sm.sqr())
        + Ser::constant(a.dot(a) - one) * c * c
        + Ser::constant(b.dot(b) - one) * s * s
        + Ser::constant(two * a.dot(b)) * c * s;
    CylinderSeries { c, s, a, b, nn }
}

/// Point and signed unit normal on a support, as series at the foot's `u`, `v`.
/// The box must stay in the home piece, also on a corrected wall.
fn foot_series(s: &super::Support, home: Home, u: Ser, v: Ser) -> Option<(Vec3<Ser>, Vec3<Ser>)> {
    let sign = s.side().sign();
    let (corrected, s) = (s.corrected(), s.surface());
    if !home.holds(s, u.value(), v.value()) {
        return None;
    }
    let near = home.at;
    let oriented = |[p, su, sv]: [Vec3<Ser>; 3]| {
        let n = su.cross(sv);
        let k = Ser::lift(sign) / n.dot(n).sqrt();
        (p, n * k)
    };
    let (du, dv) = (D1::variable(u, 0), D1::variable(v, 1));
    let p: [D1<Ser>; 3] = match s {
        Surface::Plane(k) => {
            // The two partials of o + u x + v y are exactly x and y. Enclose
            // their signed unit cross once in intervals even for a rounded
            // frame. Every positive-order normal coefficient is exactly zero.
            let x = k.frame().x().as_vec().map(Ivl::from);
            let y = k.frame().y().as_vec().map(Ivl::from);
            let n = x.cross(y);
            let normal = n * (Ivl::from(sign) / n.dot(n).sqrt());
            let order = u.order().min(v.order());
            return Some((
                k.eval(u, v, near).to_vec(),
                normal.map(|d| Ser::constant(d).to_order(order)),
            ));
        }
        Surface::Cylinder(k) => {
            let CylinderSeries { c, s, a, b, nn } = cylinder_series(k, home, u);
            let p = k.axes().at_in((c, s), Ser::lift(k.radius().mm()), v);
            let n = a.map(Ser::constant) * c + b.map(Ser::constant) * s;
            let normal = n * (Ser::lift(sign) / nn.sqrt());
            return Some((p.to_vec(), normal.map(|d| d.to_order(v.order()))));
        }
        Surface::Cone(k) => k.eval(du, dv, near).to_array(),
        Surface::Sphere(k) => k.eval(du, dv, near).to_array(),
        Surface::Torus(k) => k.eval(du, dv, near).to_array(),
        Surface::Nurbs(n) => {
            let off = Off::of(s, corrected, near, home.sides).ok()?;
            taylor::point(n, near, home.sides, off.as_ref(), u, v)?
        }
        Surface::Procedural(p) => return Some(oriented(procedural_series(p, near, u, v))),
    };
    let [x, y, z] = p;
    Some(oriented([
        Vec3::new(x.f, y.f, z.f),
        Vec3::new(x.u, y.u, z.u),
        Vec3::new(x.v, y.v, z.v),
    ]))
}

/// Point and partials on a procedural surface (rows PF1739, PF1757): its definition
/// ([`crate::Procedural::eval`]) run on the feet's series `u`, `v` directly, in duals
/// ([`crate::procedural::dual::D1`]) for the first partials. Each operation of the
/// definition is the point formula on the series ([`Ser`]'s ring and its functions of one
/// value), so each coefficient of the result holds that of every point `t` of the run, as
/// for the analytic kinds above.
fn procedural_series(p: &crate::Procedural, near: Point2, u: Ser, v: Ser) -> [Vec3<Ser>; 3] {
    use crate::procedural::dual::D1 as Dual;
    let s = p.eval(Dual::u(u), Dual::v(v), near);
    [
        Vec3::new(s.x.v, s.y.v, s.z.v),
        Vec3::new(s.x.du, s.y.du, s.z.du),
        Vec3::new(s.x.dv, s.y.dv, s.z.dv),
    ]
}

/// The spine's point and derivative as series over `ts`, and the spine parameter's own.
type SpineSer = (Vec3<Ser>, Vec3<Ser>, Ser);

/// The spine's point and derivative as series over `ts`, and the parameter itself (`t`:
/// value `ts`, slope 1), which a law of the size is evaluated in; on `side` where `ts` is a
/// point ([`station::spine_over`]). On a still end's span (row `PF1246`) the derivative's
/// series is the direction `D = C' / |t - t0|`'s ([`Blend::lead_over`]): the plane row
/// `(o_1 - C) . D` is the same plane, read without `C'`'s rounding near the end.
fn spine_series(blend: &Blend, ts: Ivl, side: Approach) -> SpineSer {
    let j = station::spine_over::<K>(blend, ts, side);
    // D and its derivatives to the same order as C''s
    let lead: Option<[Vec3<Ivl>; K]> = blend.lead_over(ts).map(|l| {
        let lj = l.over::<K>(ts, side);
        let p = Vec3::new(lj.point.x, lj.point.y, lj.point.z);
        core::array::from_fn(|k| match k.checked_sub(1) {
            None => p,
            Some(k1) => lj.d.get(k1).copied().unwrap_or(p),
        })
    });
    let fact: [f64; K] = core::array::from_fn(|k| (1..=k).map(|i| i as f64).product());
    let coef = |k: usize| -> Vec3<Ivl> {
        let d =
            j.d.get(k)
                .copied()
                .unwrap_or_else(|| Vec3::new(Ivl::whole(), Ivl::whole(), Ivl::whole()));
        let f = Ivl::from(fact.get(k).copied().unwrap_or(f64::NAN));
        Vec3::new(d.x / f, d.y / f, d.z / f)
    };
    let p = j.point;
    let c = |pick: fn(Vec3<Ivl>) -> Ivl, at: Ivl| -> Ser {
        Ser::of(core::array::from_fn(|k| match k.checked_sub(1) {
            None => at,
            Some(k1) => {
                pick(coef(k1)) * Ivl::from(fact.get(k1).copied().unwrap_or(f64::NAN))
                    / Ivl::from(fact.get(k).copied().unwrap_or(f64::NAN))
            }
        }))
    };
    let point = Vec3::new(c(|v| v.x, p.x), c(|v| v.y, p.y), c(|v| v.z, p.z));
    let dir = |k: usize| -> Vec3<Ivl> {
        match &lead {
            Some(l) => {
                let d = l
                    .get(k)
                    .copied()
                    .unwrap_or_else(|| Vec3::new(Ivl::whole(), Ivl::whole(), Ivl::whole()));
                let f = Ivl::from(fact.get(k).copied().unwrap_or(f64::NAN));
                Vec3::new(d.x / f, d.y / f, d.z / f)
            }
            None => coef(k),
        }
    };
    let d = |pick: fn(Vec3<Ivl>) -> Ivl| -> Ser { Ser::of(core::array::from_fn(|k| pick(dir(k)))) };
    let t = core::array::from_fn(|k| match k {
        0 => ts,
        1 => Ivl::from(1.0),
        _ => Ivl::from(0.0),
    });
    (
        point,
        Vec3::new(d(|v| v.x), d(|v| v.y), d(|v| v.z)),
        Ser::of(t),
    )
}

/// Why a station's series is not enclosed over a box.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Unenclosed {
    /// A support's unit normal (`0` or `1`): its partials' cross product holds zero over the
    /// box, so the normal's series is not finite.
    Normal(usize),
    /// Anything else: a support's piece or kind, the Jacobian, the contraction, a
    /// coefficient.
    Other,
}

/// How the ball's centre is enclosed over a run. Both hold it; the wider sizes a rail's step.
#[derive(Clone, Copy)]
enum Centres {
    /// Joined on a cylinder's axes ([`offset_series`]): a net's span, which is only certified.
    Joined,
    /// The foot plus `r` times the normal: a rail's coefficients, which its march takes its next
    /// step by. On the joined form it steps to stations of a ball at 1.97 inside 2 that are not
    /// proved, and refuses there (row `PF8113`).
    Apart,
    /// As Apart, with every constant ball radius in this interval.
    Band(Ivl),
}

/// A cylinder's point moved `r` along its normal on the support's side, where that is toward
/// the axis (row `PF8113`): `O + c (R X + k A) + s (R Y + k B) + v Z`, with `A = Y x Z`,
/// `B = Z x X`, the normal's direction `N = c A + s B` and `k = +-r / |N|`. Formed as the
/// foot plus `r` times the normal, each coefficient of the series is the difference of two of
/// sizes `R` and `r`, enclosed apart; here the two are joined on the frame's axes, before the
/// turn is enclosed.
///
/// It encloses the same point: the foot is `O + R (c X + s Y) + v Z` and the normal `+-N / |N|`,
/// so the two forms are one by the distributive law, whatever `r` is: `R - r` is never divided
/// by, and may be nought or negative. `|N|^2` is `c^2 + s^2 + (A.A - 1) c^2 + (B.B - 1) s^2 +
/// 2 A.B c s`, and the arc's formula holds `c^2 + s^2` constant along `u` (a unit pair turned
/// by one fixed pair), so what is left of its series is the frame's rounding. `None` for
/// another surface or side.
fn offset_series(s: &super::Support, home: Home, u: Ser, v: Ser, r: Ser) -> Option<Vec3<Ser>> {
    let Surface::Cylinder(k) = s.surface() else {
        return None;
    };
    let sign = s.side().sign();
    if sign * k.sense().sign() >= 0.0 {
        return None;
    }
    let CylinderSeries { c, s, a, b, nn } = cylinder_series(k, home, u);
    let f = k.axes();
    let [x, y, z] = [f.x, f.y, f.z].map(|a| a.map(Ivl::from));
    let along = Ser::lift(sign) * r / nn.sqrt();
    let radius = Ser::lift(k.radius().mm());
    let axis = |of: Vec3<Ivl>, n: Vec3<Ivl>| {
        let [of, n] = [of, n].map(|w| w.map(Ser::constant));
        of * radius + n * along
    };
    let at = f.o.map(Ser::lift);
    Some(Vec3::new(at.x, at.y, at.z) + axis(x, a) * c + axis(y, b) * s + z.map(Ser::constant) * v)
}

/// The station's system at the feet's series `x`: its value and the feet;
/// [`Unenclosed`] where a series is not finite.
fn system_series(
    blend: &Blend,
    homes: [Home; 2],
    x: &[Ser; 4],
    spine: &SpineSer,
    held: station::Held,
    centres: Centres,
) -> Result<([Ser; 4], Feet<Ser>), Unenclosed> {
    let [s1, s2] = blend.supports();
    let [u1, v1, u2, v2] = *x;
    let [h1, h2] = homes;
    let (p1, m1) = foot_series(s1, h1, u1, v1).ok_or(Unenclosed::Other)?;
    let (p2, m2) = foot_series(s2, h2, u2, v2).ok_or(Unenclosed::Other)?;
    // the spine's series to the feet's order: no coefficient past it is read
    let n = x.iter().map(Ser::order).max().unwrap_or(K);
    let (c, d, t) = *spine;
    let (c, d, t) = (
        c.map(|s| s.to_order(n)),
        d.map(|s| s.to_order(n)),
        t.to_order(n),
    );
    // a chamfer held by its feet's distances from the spine reads only the feet: its system
    // is theirs ([`station`]'s `chords`), its point the spine's
    // row PF5145: a chamfer held from the edge read at the series' middle, in the system of
    // the box it is about (row PF5703, [`station::Held`])
    let mid = |x: &Ser| x.at(0).mid();
    let at = station::held_near(
        blend,
        station::size_at(blend.size(), t),
        mid(&t),
        [
            Point2::new(mid(&u1), mid(&v1)),
            Point2::new(mid(&u2), mid(&v2)),
        ],
        held,
    )
    .map_err(|_| Unenclosed::Other)?;
    let held = match at {
        SizeAt::Chords(d1, d2) => Some((d1, d2)),
        _ => None,
    };
    let (r, r2) = match at {
        SizeAt::Chords(d1, d2) => (d1, d2),
        // row PF5703: the held chord limited by the wedge reads only the feet too
        SizeAt::Tapered { .. } | SizeAt::Angled { .. } => (Ser::lift(0.0), Ser::lift(0.0)),
        SizeAt::Radii(r1, r2) => match centres {
            Centres::Band(rs) => {
                let r = Ser::constant(rs).to_order(n);
                (r, r)
            }
            _ => (r1, r2),
        },
        SizeAt::Width(w) => {
            let g = m1 - m2;
            let r = w / g.dot(g).sqrt();
            (r, r)
        }
        SizeAt::Setbacks(d1, d2) => {
            let q = m1.dot(m2);
            let s = (Ser::lift(1.0) - q * q).sqrt();
            ((d2 + d1 * q) / s, (d1 + d2 * q) / s)
        }
    };
    let (f, c) = if let SizeAt::Tapered {
        d: [d1, d2],
        short: [sh1, sh2],
        bind,
    } = at
    {
        // station's `tapered`: the feet in the plane, their section lengths one fraction of
        // the asked distances, the chord on the touching foot's tangent plane
        let (e1, e2) = (p1 - c, p2 - c);
        let chord = p2 - p1;
        let touch = if bind == 0 {
            chord.dot(m1)
        } else {
            -chord.dot(m2)
        };
        (
            [
                e1.dot(d),
                (e1.dot(e1).sqrt() + sh1) * d2 - (e2.dot(e2).sqrt() + sh2) * d1,
                e2.dot(d),
                touch,
            ],
            c,
        )
    } else if let SizeAt::Angled {
        d: ask,
        cos,
        sin,
        on,
    } = at
    {
        // station's `angled`: the feet in the plane, one its distance from the spine's point, the
        // chord at the angle to that foot's tangent
        let (own, m, chord) = if on == 0 {
            (p1 - c, m1, p2 - p1)
        } else {
            (p2 - c, m2, p1 - p2)
        };
        let half = Ser::lift(0.5);
        let length = (own.dot(own) - ask * ask) * half;
        let turned = d.cross(m) * (sin / d.dot(d).sqrt()) - m * cos;
        let angle = chord.dot(turned);
        let (e1, e2) = (p1 - c, p2 - c);
        let (r1, r3) = if on == 0 {
            (length, angle)
        } else {
            (angle, length)
        };
        ([e1.dot(d), r1, e2.dot(d), r3], c)
    } else if let Some((d1, d2)) = held {
        let (e1, e2) = (p1 - c, p2 - c);
        let half = Ser::lift(0.5);
        (
            [
                e1.dot(d),
                (e1.dot(e1) - d1 * d1) * half,
                e2.dot(d),
                (e2.dot(e2) - d2 * d2) * half,
            ],
            c,
        )
    } else {
        let offset = |s: &super::Support, home, u, v, r, p: Vec3<Ser>, m: Vec3<Ser>| {
            match centres {
                Centres::Joined => offset_series(s, home, u, v, r),
                Centres::Apart | Centres::Band(_) => None,
            }
            .unwrap_or_else(|| p + m * r)
        };
        let (o1, o2) = (
            offset(s1, h1, u1, v1, r, p1, m1),
            offset(s2, h2, u2, v2, r2, p2, m2),
        );
        let g = o1 - o2;
        ([g.x, g.y, g.z, (o1 - c).dot(d)], (o1 + o2) * Ser::lift(0.5))
    };
    // a conic between feet held from the edge lies in the station's plane, and its apex is read
    // from the normals' parts there, whatever their lengths ([`apex_of_tangents`])
    let m = if blend.size().from_edge() && blend.section() != Section::Chord {
        [m1, m2].map(|m| m - d * (m.dot(d) / d.dot(d)))
    } else {
        [m1, m2]
    };
    let feet = Feet {
        f: [p1, p2],
        c,
        r,
        m,
        vanishes: blend.vanishes(),
        // the centre's tangent, its series one coefficient short of the centre's
        circle: Circle::of(blend, || {
            Some(Vec3::new(
                c.x.derivative(),
                c.y.derivative(),
                c.z.derivative(),
            ))
        }),
    };
    if f.iter().all(Ser::is_finite) {
        return Ok((f, feet));
    }
    let finite = |m: &Vec3<Ser>| m.x.is_finite() && m.y.is_finite() && m.z.is_finite();
    Err(if !finite(&m1) {
        Unenclosed::Normal(0)
    } else if !finite(&m2) {
        Unenclosed::Normal(1)
    } else {
        Unenclosed::Other
    })
}

fn dot_ivl(a: [f64; 4], b: [Ivl; 4]) -> Ivl {
    a.iter()
        .zip(b)
        .fold(Ivl::from(0.0), |s, (&x, y)| s + Ivl::from(x) * y)
}

/// How the radii of a round between a plane and a cylinder are enclosed ([`by_normals`]);
/// every other blend is read one way.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Radii {
    /// The feet less the centre, each enclosed for itself.
    Apart,
    /// The part common to [`Radii::Apart`] and `-r` times the feet's normals: only of a box
    /// proved to hold the station's root, where both hold the sections.
    Common,
}

/// Whether [`Radii::Common`] has a second enclosure to read: a circle of one radius between a
/// plane and a cylinder. The plane's normal stands still there and the cylinder's only turns.
///
/// Read only where the plane's normal is nearer the cylinder's axis than square to it (a cap):
/// a steep step's or side's round keeps the spans it had, whose contacts and trims other steps
/// follow on from. A choice between two proved forms, not a bound: the limit is no term of one.
fn by_normals(blend: &Blend, layout: Layout) -> bool {
    layout == Layout::Arc
        && matches!(blend.size(), Size::Constant(_))
        && matches!(
            blend.supports().each_ref().map(super::Support::surface),
            [Surface::Plane(p), Surface::Cylinder(c)] | [Surface::Cylinder(c), Surface::Plane(p)]
                if p.frame().z().as_vec().map(Ivl::from)
                    .dot(c.frame().z().as_vec().map(Ivl::from))
                    .square()
                    .lo > 0.5
        )
}

/// The control points of `layout` over the span `sol` is about, relative to `o`, enclosed
/// (series in the spine parameter).
///
/// The radii to the feet of a ball of one radius are exactly `-r` times the two normals.
/// Enclosing foot and centre apart loses their common travel along the spine, which for a small
/// round can dwarf the radius; where the radius is near the cylinder's own the normals are the
/// wider form. Both are series of the same points over the same box, each proved without the
/// other, so each coefficient lies in the part common to its two enclosures. That part is never
/// wider than [`Radii::Apart`]'s: a net certified by those alone is certified by it.
fn exact_controls(
    blend: &Blend,
    layout: Layout,
    sol: &Solved,
    o: Vec3,
    radii: Radii,
    memo: &mut SectionMemo,
) -> Result<Vec<Hom<Ser>>, smooth::Fail> {
    if let Layout::Smooth { order: n, .. } = layout {
        return smooth::controls(blend, n, sol, o, memo);
    }
    let mut q = controls(layout, &sol.feet, o).ok_or(smooth::Fail::NoSeries)?;
    if radii == Radii::Common && by_normals(blend, layout) {
        let Feet {
            c, r, m: [m, n], ..
        } = sol.feet;
        let (p, h) = apex_by_normals(c - lifted::<Ser>(o), m, n, r);
        // the feet themselves are read one way
        if let Some(tip) = q.get_mut(1) {
            for (x, y) in tip.iter_mut().zip(hom(p, h)) {
                *x = x.common(y).ok_or(smooth::Fail::Apart)?;
            }
        }
    }
    Ok(q)
}

/// The station's series over a span: the feet's parameters, the feet and ball, the spine's
/// point and tangent, and the homes of the supports' patches.
struct Solved {
    x: [Ser; 4],
    feet: Feet<Ser>,
    homes: [Point2; 2],
}

/// The station's series over `ts` (module docs, step 2), from the box and Jacobian `ov`
/// Krawczyk's test proved about `home` on the same `side`, with the series of the feet's
/// parameters.
fn station_solved(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    home: [f64; 4],
    ov: &Over,
    order: usize,
) -> Option<Solved> {
    station_solved_on(blend, ts, side, home, OFF_LINES, ov, order)
}

/// [`station_solved`] with the feet on `lines` read on their sides
/// ([`station::homes_on`]), from the box `ov` [`station::over_met_on`] proved on them.
fn station_solved_on(
    blend: &Blend,
    ts: Ivl,
    side: Approach,
    home: [f64; 4],
    lines: Lines,
    ov: &Over,
    order: usize,
) -> Option<Solved> {
    let on = station::homes_on(home, lines);
    let spine = spine_series(blend, ts, side);
    let x = feet_series(blend, on, &spine, ov, order, Centres::Joined).ok()?;
    system_series(blend, on, &x, &spine, ov.held, Centres::Joined)
        .ok()
        .map(|(_, feet)| Solved {
            x,
            feet,
            homes: on.map(|h| h.at),
        })
}

/// The feet's parameters' Taylor coefficients `x_0 .. x_K` about each `t` of `ts`, per
/// unknown (`u1, v1, u2, v2`), enclosed (module docs, step 2): the rail's certificate reads
/// the same series the net's does (row BL6). Only the first `order` are worked; from there
/// on each coefficient is the whole line. `side` as in [`station::spine_over`].
/// [`Unenclosed`] where the series is not enclosed.
pub(super) fn feet_coefficients(
    blend: &Blend,
    ts: Ivl,
    home: [f64; 4],
    ov: &Over,
    side: Approach,
    order: usize,
) -> Result<[[Ivl; K]; 4], Unenclosed> {
    feet_coefficients_on(blend, ts, home, OFF_LINES, ov, side, order)
}

/// [`feet_coefficients`] with the feet on `lines` read on their sides
/// ([`station::homes_on`]), from the box `ov` proved on them: at a station whose foot stands
/// on a support's knot line, the series of the piece the side read moves into (row PF5616,
/// t2 1218zzDV).
pub(super) fn feet_coefficients_on(
    blend: &Blend,
    ts: Ivl,
    home: [f64; 4],
    lines: Lines,
    ov: &Over,
    side: Approach,
    order: usize,
) -> Result<[[Ivl; K]; 4], Unenclosed> {
    let homes = station::homes_on(home, lines);
    let spine = spine_series(blend, ts, side);
    feet_series(blend, homes, &spine, ov, order, Centres::Apart)
        .map(|x| x.map(|s| core::array::from_fn(|k| s.at(k))))
}

/// Bound the fourth coefficient over every station and radius of a certified
/// box. The size is constant along each run, so only its constant term ranges.
pub(super) fn fourth_over_radii(
    blend: &Blend,
    ts: Ivl,
    home: [f64; 4],
    ov: &Over,
    radii: Ivl,
) -> Option<[f64; 4]> {
    let homes = station::homes_on(home, OFF_LINES);
    let spine = spine_series(blend, ts, Approach::Above);
    let x = feet_series(blend, homes, &spine, ov, FOURTH + 1, Centres::Band(radii)).ok()?;
    let fourth = x.map(|s| s.at(FOURTH).mag());
    fourth.iter().all(|v| v.is_finite()).then_some(fourth)
}

/// The station's system's derivative along `t` at the feet's parameters `x`, held fixed,
/// enclosed for every `t` of `ts`: the slope of the centred form a span's box test reads
/// the system over its run by (row BL6), the feet on `lines` read on their sides.
pub(super) fn system_slope(
    blend: &Blend,
    ts: Ivl,
    x: [f64; 4],
    lines: Lines,
    held: station::Held,
) -> Option<[Ivl; 4]> {
    let homes = station::homes_on(x, lines);
    let spine = spine_series(blend, ts, Approach::Above);
    let xs = x.map(|v| Ser::constant(Ivl::from(v)));
    let (f, _) = system_series(blend, homes, &xs, &spine, held, Centres::Joined).ok()?;
    Some(f.map(|s| s.at(1)))
}

/// The feet's parameters as series (module docs, step 2).
fn feet_series(
    blend: &Blend,
    homes: [Home; 2],
    spine: &SpineSer,
    ov: &Over,
    order: usize,
    centres: Centres,
) -> Result<[Ser; 4], Unenclosed> {
    let y = ov
        .columns
        .map(|col| col.map(Ivl::mid))
        .inverse_of_columns()
        .ok_or(Unenclosed::Other)?;
    // E = I - Y J, J by columns: (Y J)[i][k] = row i of Y . column k of J
    let mut e = [[Ivl::from(0.0); 4]; 4];
    for (i, (er, yr)) in e.iter_mut().zip(&y).enumerate() {
        for (k, (ek, col)) in er.iter_mut().zip(&ov.columns).enumerate() {
            let id = if i == k { 1.0 } else { 0.0 };
            *ek = Ivl::from(id) - dot_ivl(*yr, *col);
        }
    }
    let norm = e
        .iter()
        .map(|r| {
            r.iter()
                .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()))
                .hi
        })
        .fold(0.0_f64, f64::max);
    // the same with each unknown measured as the distance it moves its foot: the rows' sums
    // alone depend on the units the supports' parameters are in
    let scaled = station::foot_scales(&ov.columns)
        .map(|d| (d, scaled_contraction(&e, &d)))
        .filter(|&(_, n)| n < 1.0);
    if !(norm < 1.0) && scaled.is_none() {
        return Err(Unenclosed::Other);
    }
    let order = order.clamp(1, K);
    let mut x = ov.root.map(|r| Ser::constant(r).to_order(order));
    for k in 1..order {
        // the coefficient `k` reads the series to `sigma^k` only
        let held = x.map(|s| s.to_order(k + 1));
        let (f, _) = system_series(blend, homes, &held, spine, ov.held, centres)?;
        let ck = f.map(|s| s.at(k));
        let yc = y.map(|r| dot_ivl(r, ck));
        // `|x_k| <= r_j` in each norm that contracts (`radii_in`): 1 - norm rounded down
        let radius = |d: Option<&[f64; 4]>, norm: f64| -> [f64; 4] {
            radii_in(&yc.map(Ivl::mag), round_down(1.0 - norm), d)
        };
        let mut reach = if norm < 1.0 {
            radius(None, norm)
        } else {
            [f64::INFINITY; 4]
        };
        if let Some((d, n)) = scaled {
            for (r, s) in reach.iter_mut().zip(radius(Some(&d), n)) {
                *r = r.min(s);
            }
        }
        let ball = reach.map(|r| Ivl::new(-r, r));
        for ((xi, yci), er) in x.iter_mut().zip(yc).zip(&e) {
            let spread = er
                .iter()
                .zip(ball)
                .fold(Ivl::from(0.0), |s, (&eik, b)| s + eik * b);
            let v = -yci + spread;
            if !v.is_finite() {
                return Err(Unenclosed::Other);
            }
            if let Some(slot) = xi.c.get_mut(k) {
                *slot = v;
            }
        }
    }
    Ok(x)
}

// ------------------------------------------------------------------- the stations

/// How a net's spans are decided: by their certificates, or by the pin's sampled fit
/// ([`Blend::to_nurbs_sampled`]), as parity debt or at the caller's choice
/// ([`Blend::to_nurbs_deferred`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum How {
    Certified,
    Sampled,
    /// The pin's sampled fit under [`scx_num::Proofs::Defer`]: decided as [`How::Sampled`],
    /// each span [`Undecided::Deferred`]; the exact nets (revolved, walled) are kept as
    /// under [`How::Certified`], since they prove nothing by refinement.
    Deferred,
}

impl How {
    /// Whether spans are decided by the pin's sampled fit, not by their certificates.
    const fn samples(self) -> bool {
        matches!(self, Self::Sampled | Self::Deferred)
    }

    /// Why a span decided by the sampled fit is not certified.
    const fn unproven(self) -> Undecided {
        match self {
            Self::Deferred => Undecided::Deferred,
            Self::Certified | Self::Sampled => Undecided::Sampled,
        }
    }
}

/// A span end: its station's feet parameters and the section's control points, as stored
/// (`f64`), with what each side's span reads.
#[derive(Debug, Clone, PartialEq)]
struct Knot {
    t: f64,
    x: [f64; 4],
    q: Vec<Hom<f64>>,
    /// What the span above reads, and the one below but where `before` is given.
    after: Side,
    /// What the span below reads at a knot of the spine: the spine's derivatives may jump
    /// there (which of them do is the knot's multiplicity's), and the sections' with them.
    before: Option<Side>,
    /// At a knot of the spine, the control points as the span below reads them: a touch circle
    /// whose `m'` jumps there is another one on each side (row PF6966). [`Knot::ending`].
    q_below: Option<Vec<Hom<f64>>>,
}

impl Knot {
    /// This span end where the run stops at it: its row is the one of the span below.
    fn ending(mut self) -> Self {
        if let Some(q) = self.q_below.take() {
            self.q = q;
        }
        self
    }

    /// The side the span below reads.
    fn below(&self) -> &Side {
        self.before.as_ref().unwrap_or(&self.after)
    }
}

/// One side of a span end: the control points' derivatives along `t` there, as stored, and,
/// where the series was reached, what is enclosed on that side.
#[derive(Debug, Clone, PartialEq)]
struct Side {
    dq: Vec<Hom<f64>>,
    exact: Option<Enclosed>,
}

fn station_x(s: &Station) -> [f64; 4] {
    let [p, q] = s.uv();
    [p.x, p.y, q.x, q.y]
}

/// [`station_x`] of an unproved section.
fn feet_x(s: &FeetNear) -> [f64; 4] {
    let [p, q] = s.uv;
    [p.x, p.y, q.x, q.y]
}

/// The run's last span end of `knots` read on the run's own side ([`Knot::ending`]).
fn end_row(knots: &mut Vec<Knot>) {
    if let Some(last) = knots.pop() {
        knots.push(last.ending());
    }
}

/// The span end at `t`: from the station's series where it is reached, else the section's
/// control points with central differences ([`sampled_knot`]).
///
/// Every mode reads each side of a span end from the station's own series, as the pin's net
/// does (`FilletSection`'s `solve_after`, and `solve_before` for the side before a knot):
/// Prove about the box Krawczyk's test proves there, Sample and Defer about Newton's point
/// ([`point_over`]), proving nothing. Before row PF5247 a sampled knot off a foot on a knot
/// line was differenced over `1e-5` of `|t|`; at a wall's tip a hair under its tightest
/// radius (an ellipse 20 x 40 rounded at 9.99, the rail on the floor of radius 0.01 there)
/// that step spanned the rail's turn, the difference read about half of it, and the net's
/// row bent between its knots to a radius of 3.7e-4, which the Full check found. A smaller
/// step carried Newton's one-step error over a smaller divisor (row PF5247's first try).
///
/// At an interior knot of the spine each side's series is solved on its own: the spine read
/// from that side, and a foot standing on a knot line of its support read on the piece of
/// that side (the pin's `solve_before` with `sm_FeetOnKnots`' sides, 3bc54a4/c5b6bb7, row
/// PF4559). Before PF4559 a foot on a line failed the box test there and the knot was
/// differenced instead, whose two sides differ from the true ones by the differences'
/// error, so the net was not `C1` across the knot (`1e-10` to `2e-9` on a round's rim over
/// an extruded wall fitted to the rim's own knots).
///
/// So is one where the spine's own curve ends and a foot stands on such a line: an edge cut at a
/// wall's knot line ends its spine there, and the wall runs on (row PF6966).
fn knot(
    blend: &Blend,
    layout: Layout,
    t: f64,
    memo: &mut SectionMemo,
    how: How,
    stop: &Stop,
) -> Result<Knot, NetError> {
    let frame = if how.samples() {
        None
    } else {
        mitre::frame(blend, layout)
    };
    knot_with(
        blend,
        layout,
        t,
        memo,
        how,
        frame.as_ref(),
        Radii::Common,
        stop,
    )
}

#[expect(
    clippy::too_many_arguments,
    reason = "`knot`, with what an edit reads by"
)]
fn knot_with(
    blend: &Blend,
    layout: Layout,
    t: f64,
    memo: &mut SectionMemo,
    how: How,
    frame: Option<&mitre::Mitre>,
    radii: Radii,
    stop: &Stop,
) -> Result<Knot, NetError> {
    let proved = !how.samples();
    let (near, x, origin) = if proved {
        let s = station::solve(blend, t).map_err(NetError::Station)?;
        let x = station_x(&s);
        // enclosed about the station's centre (row `MR1z`): an enclosure about the world's
        // origin carries each weight's width times the distance, so far out it is wider than
        // any allowance; the stored points are the middles moved back by their weights
        let origin = s.centre() - Point3::ORIGIN;
        (s.near(), x, origin)
    } else {
        let s = station::sampled(blend, t).map_err(NetError::Station)?;
        let x = feet_x(&s);
        let origin = s.centre - Point3::ORIGIN;
        (s, x, origin)
    };
    // Where a sampled net's foot stands on a crease of its wall its derivative along `t` takes
    // two values, one on each piece, and each span reads its own (the pin's stations on a knot
    // line, `sm_FeetOnKnots`, `solve_before`; rows PF7425, PF7466). Read on one side for both,
    // the span on the other left its sections by the jump times its length however short it was
    // cut: 1.2e-3 mm where a round of 9.995 meets the seam of a wall of least radius 10.
    let at_spine = breaks::at_spine_knot(blend.spine(), t);
    let apart = at_spine || (!proved && blend.on_crease(t, x));
    let lines = |a| {
        if apart || blend.spine().ends().contains(&Some(t)) {
            knot_lines(blend, t, a, x)
        } else {
            OFF_LINES
        }
    };
    // perf: each side of a spine knot reads its feet's rate, held on their lines: 2.5% more of a
    // pin-test round whose spine has one (2.345 to 2.403 G instructions; the pin's op 15.8 G)
    let [below, above] = [Approach::Below, Approach::Above].map(lines);
    let on_line = on_a_line(below) || on_a_line(above);
    let two = apart || on_line;
    // A chamfer held from the edge (`Size::Chords`, row PF5145) holds its distances at the
    // station's feet, and the system's series holds them there too: its `t`-derivative
    // leaves out how they move with the feet, 2.4e-3 of the knot's derivative on the hell
    // rim's F20 chamfer. Under Sample such a knot is differenced as before PF5247, but
    // where a foot stands on a knot line at a spine knot (row PF4559); the series that
    // carries the held distances' change is row PF5247's follow-up. On a crease of its wall
    // elsewhere each side is differenced by itself.
    let held = blend.size().from_edge();
    if held && !proved && !(at_spine && on_line) {
        return sampled_knot(blend, layout, &near, x, two, memo, how, stop);
    }
    let mut side = |a| {
        series_side(
            blend,
            layout,
            t,
            x,
            origin,
            a,
            if a == Approach::Below { below } else { above },
            proved,
            frame,
            radii,
            memo,
        )
    };
    if let Some((q, after)) = side(Approach::Above)? {
        if !two {
            return Ok(Knot {
                t,
                x,
                q,
                after,
                before: None,
                q_below: None,
            });
        }
        if let Some((q_below, before)) = side(Approach::Below)? {
            return Ok(Knot {
                t,
                x,
                q,
                after,
                before: Some(before),
                q_below: Some(q_below),
            });
        }
    }
    sampled_knot(blend, layout, &near, x, two, memo, how, stop)
}

/// The control points on one side of a span end, and that side's derivatives.
type SeriesSide = (Vec<Hom<f64>>, Side);

/// One side of the span end at `t` (feet `x`) from the station's series on `approach`'s
/// side: the control points and what the span on that side reads. A foot on one of `lines`
/// (at a knot of the spine, [`knot_lines`]) is read on that side's piece.
/// `proved`: the series about the box Krawczyk's test proves there
/// ([`station::over_met_on`]), with what it encloses; else about the point
/// ([`point_over`]), enclosing nothing. `None` where the series is not reached.
#[expect(
    clippy::too_many_arguments,
    reason = "one side of `knot`, read as it reads them"
)]
fn series_side(
    blend: &Blend,
    layout: Layout,
    t: f64,
    x: [f64; 4],
    origin: Vec3,
    approach: Approach,
    lines: Lines,
    proved: bool,
    frame: Option<&mitre::Mitre>,
    radii: Radii,
    memo: &mut SectionMemo,
) -> Result<Option<SeriesSide>, NetError> {
    let ts = Ivl::from(t);
    // about a point nothing is proved to stand at, two forms need not meet
    let radii = if proved { radii } else { Radii::Apart };
    let ov = if proved {
        station::over_met_on(blend, ts, approach, x, lines).ok()
    } else {
        point_over(blend, t, approach, x, lines)
    };
    let Some(ov) = ov else {
        return Ok(None);
    };
    // The foot box identifies the branch. Do not differentiate the
    // near-singular four-foot system to obtain an angle on that branch.
    let c = if let Some(frame) = frame {
        let Some(c) = frame.over(layout, [(ov.root, x, t); 2], ts, origin) else {
            return Ok(None);
        };
        c
    } else {
        let order = if proved {
            KNOT_ORDER
        } else {
            sampled_order(blend, layout)
        };
        let Some(sol) = station_solved_on(blend, ts, approach, x, lines, &ov, order) else {
            return Ok(None);
        };
        match exact_controls(blend, layout, &sol, origin, radii, memo) {
            Ok(c) => c,
            Err(smooth::Fail::Apart) => return Err(NetError::EnclosuresApart { t: [t, t] }),
            Err(smooth::Fail::NoSeries | smooth::Fail::Over) => return Ok(None),
        }
    };
    let enclose = |c: &[Hom<Ser>]| Enclosed {
        origin,
        root: ov.root,
        q: c.iter().map(|h| h.map(|s| s.at(0))).collect(),
        dq: c.iter().map(|h| h.map(|s| s.at(1))).collect(),
        high: c
            .iter()
            .map(|h| core::array::from_fn(|j| h.map(|s| s.at(FOURTH + j))))
            .collect(),
    };
    if c.len() != layout.controls() {
        return Ok(None);
    }
    let world = |h: &Hom<Ivl>| -> Hom<f64> {
        let [x, y, z, w] = h.map(Ivl::mid);
        [x + w * origin.x, y + w * origin.y, z + w * origin.z, w]
    };
    let e = enclose(&c);
    let q = e.q.iter().map(world).collect();
    let dq = e.dq.iter().map(world).collect();
    Ok(Some((
        q,
        Side {
            dq,
            exact: proved.then_some(e),
        },
    )))
}

/// Whether some foot of `lines` stands on a knot line.
fn on_a_line(lines: Lines) -> bool {
    lines.iter().flatten().any(Option::is_some)
}

/// The feet of the station `x` at `t` on a knot line of their support, with the side each is
/// read on from `approach` ([`station::feet_on_lines`] to the knot's series order): the
/// side the feet's derivative along `t` there moves them into, which the station's equations
/// give at the feet themselves ([`Blend::rate_on`], only its sign read); none where that
/// is not reached. Read from the series about Newton's root of the system on the feet's own
/// piece, it was not reached where that root lies a rounding past the line, the one place
/// the side is asked (row PF6126). A chamfer held by its feet's distances has no such rate but
/// a difference across the very line: its side is the series' own, about the point.
fn knot_lines(blend: &Blend, t: f64, approach: Approach, x: [f64; 4]) -> Lines {
    station::feet_on_lines(blend, t, x, approach, KNOT_ORDER, |on| {
        if blend.held_by_distance() {
            let ov = point_over(blend, t, approach, x, on)?;
            let homes = station::homes_on(x, on);
            let spine = spine_series(blend, Ivl::from(t), approach);
            let rate = feet_series(blend, homes, &spine, &ov, 2, Centres::Joined).ok()?;
            return Some(rate.map(|s| s.at(1).mid()));
        }
        let near = |u: f64| station::feet_from(blend, u, x).map(|f| feet_x(&f));
        // the sign picks the piece a proof is then made on, which does not check it
        blend
            .rate_within(Allowance::Summed, t, x, approach, false, None, near)
            .ok()
            .flatten()
    })
}

/// The station's system at the feet `x` (on `lines`, read on their sides) and `t`, the spine
/// read from `approach`, as a box test's answer at the point: the root Newton's root of that
/// system from `x` ([`station::point_root_on`]) and the Jacobian there. The series about it is the series Newton's root reads (the pin's
/// sampled net's, `solve_before`), proved nothing: `None` where the system is not finite
/// there.
fn point_over(
    blend: &Blend,
    t: f64,
    approach: Approach,
    x: [f64; 4],
    lines: Lines,
) -> Option<Over> {
    let root = station::point_root_on(blend, t, approach, x, lines)?;
    let at = root.map(Ivl::from);
    let columns = station::columns_at(blend, t, approach, root, lines)?;
    Some(Over {
        root: at,
        region: at,
        columns,
        held: station::Held::Read,
    })
}

/// The span end at `t` from the station `s` there in `f64`: the section's control points,
/// with central differences along `t` of two more stations, solved as `how` decides spans
/// ([`station_from_as`]; the pin's sampled fit reads no enclosure), or with `two` a
/// one-sided difference on each side. Only where the station's series is not reached
/// ([`knot`]).
///
/// The two stations a step either side are Newton's continuation of this one: started at its
/// feet `x`, not at the rails' points there (row PF4142). At a run's end the step lands past
/// the rails' domain, where a rail read past its last knot is no seed (on the chamfered rim
/// of 3366's tapered vase, `-1.3e17` 1e-5 past the corner's end): Newton found another root
/// of the station system there, the end knot's derivative was off by some `3.5e5`, and every
/// span over it was halved to the floor and kept 6.6 mm off the blend (a folded face, its
/// edges off their faces).
///
/// The stop is asked before each section, and one not read for it is no missing neighbour.
#[expect(clippy::too_many_arguments, reason = "`knot`, by differences")]
fn sampled_knot(
    blend: &Blend,
    layout: Layout,
    s: &FeetNear,
    x: [f64; 4],
    two: bool,
    memo: &mut SectionMemo,
    how: How,
    stop: &Stop,
) -> Result<Knot, NetError> {
    let t = s.t;
    stop.check()?;
    let q = section_controls(blend, layout, s, Approach::Above, memo)?;
    // a share of the spine's unit (row PF7499): 1e-5 of the parameter itself was 23 mm of an edge
    // read at 2e6 mm to a unit, and the net's knot at its end stood 0.18 rad off
    let step = 1.0e-5 * t.abs().max(blend.spine().unit());
    let mut side = |dt: f64| -> Result<Option<Vec<Hom<f64>>>, Stopped> {
        stop.check()?;
        let Ok(s) = station_from_as(blend, t + dt, x, how) else {
            return Ok(None);
        };
        Ok(section_controls(blend, layout, &s, Approach::Above, memo).ok())
    };
    // `sum_k c_k q_k / h`, the rows `q_k` combined control point by control point
    let combine = |rows: &[(&Vec<Hom<f64>>, f64)], h: f64| -> Vec<Hom<f64>> {
        (0..q.len())
            .map(|j| {
                core::array::from_fn(|i| {
                    rows.iter()
                        .map(|(r, c)| c * r.get(j).and_then(|p| p.get(i)).copied().unwrap_or(0.0))
                        .sum::<f64>()
                        / h
                })
            })
            .collect()
    };
    if two {
        // an interior knot of the spine, or a foot on a crease of its wall: the two sides'
        // series are of two polynomials (as `knot` reads them, `Approach::Above` and `Below`),
        // so a central difference
        // across it takes the mean of two derivatives, off each side's by half their jump,
        // and the span beside it then leaves its section by a distance proportional to its
        // length, which no halving brings under the allowance (row PF4398: 8.9e-6 halving
        // to 4.5e-6 each time beside the tangent creased island's spine knots, the pin's
        // stall stop then refusing). Each side takes its own one-sided difference of second
        // order, `(-3 q(t) + 4 q(t + h) - q(t + 2h)) / 2h` and its mirror, as the pin's net
        // takes each span's end on its own piece (`sampled_span_error`'s `solve_before`).
        // perf: two more station solves at each spine knot of a sampled net (PF4398)
        type Row = Vec<Hom<f64>>;
        let one_sided = |q: &Row, near: Option<Row>, far: Option<Row>, h: f64| {
            near.map(|n| breaks::one_sided(q, &n, far.as_ref(), h, combine))
        };
        let (hi, hi2) = (side(step)?, side(2.0 * step)?);
        let (lo, lo2) = (side(-step)?, side(-2.0 * step)?);
        stop.check()?;
        let q_below = section_controls(blend, layout, s, Approach::Below, memo)?;
        let beside = [&hi, &hi2, &lo, &lo2].into_iter().flatten();
        rows_alike(
            &q,
            beside.chain([&q_below]),
            [t - 2.0 * step, t + 2.0 * step],
        )?;
        let after = one_sided(&q, hi, hi2, step);
        let before = one_sided(&q_below, lo, lo2, -step);
        let zero = || vec![[0.0; 4]; q.len()];
        let (after, before) = match (after, before) {
            (Some(a), Some(b)) => (a, Some(b)),
            (Some(a), None) => (a, None),
            (None, Some(b)) => (b, None),
            (None, None) => (zero(), None),
        };
        return Ok(Knot {
            t,
            x,
            q,
            after: Side {
                dq: after,
                exact: None,
            },
            before: before.map(|dq| Side { dq, exact: None }),
            q_below: Some(q_below),
        });
    }
    // A held chamfer narrowing into a tangent end closes there, and past it the sections are no
    // part of it: a knot nearer that end than the step is read into the run only (row PF9401:
    // across it a straight rail's rate read -255 for 92, the spans then halved to 7e-8 and
    // zigzagged). A knot on a crease has its two sides read above, before this.
    if let Some(h) = blend.step_off_narrow_end(t, step) {
        let dq = inward(&q, t, h, blend.opens.over, combine, |at| {
            if stop.is_set() {
                return Ok(None); // asked again below
            }
            let s = station_from_as(blend, at, x, how)?;
            Ok(section_controls(blend, layout, &s, Approach::Above, memo).ok())
        });
        stop.check()?;
        let dq = dq?;
        return Ok(Knot {
            t,
            x,
            q,
            after: Side { dq, exact: None },
            before: None,
            q_below: None,
        });
    }
    let (lo, hi) = (side(-step)?, side(step)?);
    rows_alike(&q, [&lo, &hi].into_iter().flatten(), [t - step, t + step])?;
    let dq = match (&lo, &hi) {
        (Some(l), Some(h)) => combine(&[(l, -1.0), (h, 1.0)], 2.0 * step),
        (None, Some(h)) => combine(&[(&q, -1.0), (h, 1.0)], step),
        (Some(l), None) => combine(&[(l, -1.0), (&q, 1.0)], step),
        (None, None) => vec![[0.0; 4]; q.len()],
    };
    Ok(Knot {
        t,
        x,
        q,
        after: Side { dq, exact: None },
        before: None,
        q_below: None,
    })
}

/// The derivative at `t` of the rows `q` read into the run `over` only: from the rows `row` gives at
/// `t + h` and `t + 2h`, `h` signed ([`Blend::step_off_narrow_end`]). Of the second order from both, of
/// the first from the one that reads; the steps taken are those between the parameters as stored.
///
/// # Errors
///
/// Where neither reads, or neither is inside the run and off `t` as stored, there is no estimate, and none is made from
/// outside the run: the nearer row's own cause, or [`StationError::Undecided`] at `t`.
fn inward(
    q: &Vec<Hom<f64>>,
    t: f64,
    h: f64,
    over: [f64; 2],
    combine: impl Fn(&[(&Vec<Hom<f64>>, f64)], f64) -> Vec<Hom<f64>>,
    mut row: impl FnMut(f64) -> Result<Option<Vec<Hom<f64>>>, StationError>,
) -> Result<Vec<Hom<f64>>, NetError> {
    let mut cause = StationError::Undecided { t, residual: None };
    let mut read = |k: f64, first: bool| {
        let at = t + k * h;
        if at == t || !(over[0] < at && at < over[1]) {
            return None;
        }
        match row(at) {
            Ok(r) => r.map(|r| (r, at - t)),
            Err(e) => {
                if first {
                    cause = e;
                }
                None
            }
        }
    };
    let (near, far) = (read(1.0, true), read(2.0, false));
    let rows = [&near, &far].into_iter().flatten().map(|(r, _)| r);
    rows_alike(q, rows, [t.min(t + 2.0 * h), t.max(t + 2.0 * h)])?;
    match (&near, &far) {
        // `a` and `b` off `t`: `(x_a - x) b / (a (b - a)) - (x_b - x) a / (b (b - a))`
        (Some((n, a)), Some((f, b))) if a != b => {
            let (wn, wf) = (b / a, -a / b);
            Ok(combine(&[(q, -wn - wf), (n, wn), (f, wf)], b - a))
        }
        (Some((r, a)), _) | (None, Some((r, a))) => Ok(combine(&[(q, -1.0), (r, 1.0)], *a)),
        (None, None) => Err(NetError::Station(cause)),
    }
}

/// Rails that meet at an end of the run (the pin's WR-594,
/// `CircularCrossSectionFsg::create_surface_from_curves_of_balls`,
/// `fillet_standard_solver/p1.rs`): where the end row's feet (its first and last control
/// points) are two copies of one point, each solved on its own support, every control point
/// of the row is moved to the feet's midpoint, keeping its weight, so the end collapses
/// exactly and no near pole is left (PF2122: a cone round's cusp row spread 2.5e-12, which
/// the check reads as a side nearly singular). The moved row is the stored data, which the
/// span's certificate holds against the exact sections (step 4), so the move is proved
/// within the allowance, not assumed. `ends` says which of the first and last knots is an
/// end of the run.
///
/// The pin joins feet within its approximation tolerance, safe there because its edges are
/// made from the rails it moves. Here the edges and vertices are made apart from the net, so
/// a row moved by up to half the tolerance would leave the vertex its rails end on (PF2122's
/// first build: a chamfer's run end at 1.8e-6 left 14283's bore edges with an internal pole).
/// The feet are joined only where they differ by no more than the rounding of their point
/// ([`MEET_ROUNDING`]), and not where they already agree to the effective zero
/// ([`MEET_ZERO`]): such a row is a point as the check reads a side, and moving it moves the
/// rails' ends off the feet the trims meet. One that is a point to its coordinates' last places
/// is stored as exactly one ([`ONE_POINT`], row `PF8632`), on its first foot.
fn meet_at_ends(knots: &mut [Knot], tolerance: f64, ends: [bool; 2]) {
    let n = knots.len();
    for (i, at) in [(0, ends[0]), (n.wrapping_sub(1), ends[1])] {
        if let (true, Some(k)) = (at, knots.get_mut(i)) {
            meet_at_end(&mut k.q, tolerance);
        }
    }
}

/// The one row two regions of a net share at a rail joint ([`Blend::to_nurbs_across`]): the
/// net is `C0` there, so the last knot below the joint (`below`, solved on the crossed
/// support's piece before its line) and the first above it (`above`, on the piece after) take
/// one row.
///
/// A certified net takes the row below, and the spans beside the joint owe the spread of the
/// sections across it ([`joints_owed`]). The pin's sampled fit owes nothing there and measures
/// each span against its own region's stations, so it takes the two rows' midpoint (row
/// `PF2585`). Both rows are sections of one ball: where the march joined the pieces across a
/// valley (`Blend::rail_joint_sampled`), the foot on the kinked support jumps across it, and
/// the true surface at the joint is the ball's strip between the two arcs, within
/// `jump^2 / (8 r)` of their chord. The midpoint lies on that strip, so it is no further from
/// the blend than either row, and each region's end row is then half the jump from its own
/// section instead of the whole jump from one of them. Taking the row below left the span
/// above it over its allowance by the jump alone at every depth (6.7e-6 against 5e-6 on
/// pt-641ebe9be4ffa493), and halving it to the floor left slivers that the curve check fails.
/// Where the two pieces' feet meet on the line, as they do but for a valley, the rows agree
/// and the midpoint is either.
fn share_joint_row(below: &mut Knot, above: &mut Knot, how: How) {
    if how.samples() {
        for (b, a) in below.q.iter_mut().zip(&mut above.q) {
            let [b0, b1, b2, b3] = *b;
            let [a0, a1, a2, a3] = *a;
            let mid = [b0 + a0, b1 + a1, b2 + a2, b3 + a3].map(|x| 0.5 * x);
            *b = mid;
            *a = mid;
        }
    } else {
        above.q.clone_from(&below.q);
    }
}

/// Whether either rail's points at the span ends `a` and `b` are within the curve check's inner
/// pole zone ([`INNER_POLE_ZONE`]) of each other.
fn at_one_pole(a: &Knot, b: &Knot) -> bool {
    let rail_point = |h: Option<&Hom<f64>>| h.map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w));
    [rail_point(a.q.first()), rail_point(a.q.last())]
        .into_iter()
        .zip([rail_point(b.q.first()), rail_point(b.q.last())])
        .any(|(p, q)| matches!((p, q), (Some(p), Some(q)) if p.closer_than(INNER_POLE_ZONE, q)))
}

/// The end of a region's span ends `knots`, of those `ends` asks for, with a knot of the spine
/// next to it and [`at_one_pole`] with it: the read of [`joint_sliver`] and [`end_sliver`].
fn sliver_beside(spine: &Spine, knots: &[Knot], ends: [bool; 2]) -> Option<f64> {
    let n = knots.len();
    let sliver = |at: usize, end: usize| {
        let (c, e) = (knots.get(at)?, knots.get(end)?);
        (n > 2 && breaks::at_spine_knot(spine, c.t) && at_one_pole(c, e)).then_some(e.t)
    };
    ends[1]
        .then(|| sliver(n.saturating_sub(2), n.saturating_sub(1)))
        .flatten()
        .or_else(|| ends[0].then(|| sliver(1, 0)).flatten())
}

/// The spine's knots next to a rail joint that would leave a span an inner pole of the rails,
/// dropped from a region's first span ends `knots` under the pin's sampled fit (row
/// `PF2584`). `joint` says which of the region's two ends is a joint.
///
/// A knot of the spine ends every span of a certified net, since the series of the two sides
/// are of two polynomials. A rail joint ends one too, since past it the stations are on
/// another piece of the crossed support. On a support fitted to the spine's own
/// parametrisation (a drafted wall's B-spline fit, the walls' knot lines at the rim's
/// knots), each foot crosses its line a few `1e-7` past the spine's knot, and the span
/// between the two is a sliver: where a rail moves less than the curve check's inner pole
/// zone over it ([`INNER_POLE_ZONE`], the pin's `HasInternalPole`, which writers that cut a
/// curve next to a vertex read too), every control point of that rail's span lies within
/// the zone of its first and the check fails it. The pin's sampled fit has no such knot (its
/// leader is the fitted centre line, whose knots are its own), and a sampled span is checked
/// at its sample points and proves nothing, so where the knot's row and the joint's are
/// within the zone at either rail the knot is not a span end: the span runs from the knot
/// before it to the joint, and is held to the allowance as any other. A spine of one smooth
/// piece across its knot changes nothing; one only `C0` there turns the feet by the turn of
/// its tangent over less than the zone, which the span's samples read.
fn drop_pole_cuts(spine: &Spine, knots: &mut Vec<Knot>, joint: [bool; 2]) {
    let drop = |knots: &[Knot], at: usize, end: usize| {
        knots.len() > 2
            && knots.get(at).is_some_and(|c| {
                breaks::at_spine_knot(spine, c.t)
                    && knots.get(end).is_some_and(|e| at_one_pole(c, e))
            })
    };
    let n = knots.len();
    if joint[1] && drop(knots, n.saturating_sub(2), n.saturating_sub(1)) {
        drop_beside(spine, knots, n - 2, n - 1);
    }
    if joint[0] && drop(knots, 1, 0) {
        drop_beside(spine, knots, 1, 0);
    }
}

/// Drops the span end `at` beside the end `end` of a region's span ends `knots`. `end` keeps
/// its own parameter and section. Where `at` is a knot of the spine, the span it ended now runs
/// on over the sliver to `end`, so `end` borrows the side the dropped knot read for that span,
/// not the sliver piece's: the pin's rule that a Hermite span reads the derivatives of its own
/// pieces (`FilletSection`'s `solve_before`, 3bc54a4; its leader has no knot beside the end).
/// Read on the sliver's piece, the span would stand off its sections by the derivative's jump
/// times its length, which no halving brings under the allowance.
///
/// This is a heuristic of the sampled fit. It is triggered by the two ends standing within
/// [`INNER_POLE_ZONE`] of each other at either rail, and that alone bounds neither the other
/// rail's distance nor the derivative's change between them; the fit's samples judge the span.
/// Found by reading beside row PF6437; that row's case drops no knot
/// ([`crate::blend::Spine`]'s break read is its cause).
fn drop_beside(spine: &Spine, knots: &mut Vec<Knot>, at: usize, end: usize) {
    let gone = knots.remove(at);
    if !breaks::at_spine_knot(spine, gone.t) {
        return;
    }
    // `end`'s place once `at` is gone
    let last = end > at;
    if let Some(k) = knots.get_mut(if last { end - 1 } else { end }) {
        if last {
            k.before = Some(gone.below().clone());
        } else {
            k.after = gone.after;
        }
    }
}

/// The joint ending a region of a certified net whose span ends `knots` leave a sliver
/// beside it (row PF2746); `joint` says which of the region's two ends is a joint.
///
/// A knot of the spine ends every span of a certified net (the series of its two sides are
/// of two polynomials), and a rail joint ends one too. On a support fitted to the spine's
/// own parametrisation (a drafted wall's B-spline fit, its knot lines at the rim's knots)
/// each foot crosses its line a few `1e-10` from the spine's knot, outside the joint's proved
/// `P.t`, and the span between the two is a sliver: every control point of a rail's span
/// lies within the curve check's inner pole zone ([`INNER_POLE_ZONE`]) of its first, and the
/// trims of such a span read as sharp (the check's `TrimShape`). Neither end can go: the
/// knot ends two polynomials, and past the joint the stations are on another piece. A
/// certified joint stands on such a knot ([`Blend::sliver_break`], its proved box grown to
/// it), so this is the guard for a joint read back that does not; the sampled fit drops
/// the knot ([`drop_pole_cuts`]); a certified net is refused there.
fn joint_sliver(spine: &Spine, knots: &[Knot], joint: [bool; 2]) -> Option<f64> {
    sliver_beside(spine, knots, joint)
}

/// The spine's own domain ends next to the run's ends that would leave a span an inner pole
/// of the rails, dropped from the span ends `knots`. `outer` says which of the region's two
/// ends is the run's own end (not a rail joint).
///
/// [`cuts`] ends a span where the run goes on past the spine's domain, where the round leaves
/// its own edge; no proof needs it, since past the domain the end piece's polynomial is the
/// spine. Where the run stops a hair past that end (a leg's last step lands a few `1e-9`
/// beyond it), the span between is a sliver: every control point of a rail's span lies
/// within the curve check's inner pole zone ([`INNER_POLE_ZONE`], the pin's
/// `HasInternalPole`) of its first, and the check fails it. Such an end is no span end: the
/// span runs from the cut before it to the run's end, and is held to the allowance as any
/// other. The run's end is kept.
///
/// An interior knot of the spine is kept by a certified net (the series of its two sides are
/// of two polynomials; [`end_sliver`] refuses it there). The sampled fit (`how` samples)
/// drops it too, as at a joint ([`drop_pole_cuts`]): the pin's sampled fit has no such knot
/// (its leader is the fitted centre line), and a sampled span proves nothing across it. Row
/// PF2687: an edge cut by the Boolean at a closed face's seam ends one rounding (`3.6e-15`)
/// past the knot its intersection curve has there, and the round over it stopped there.
fn drop_end_slivers(spine: &Spine, knots: &mut Vec<Knot>, outer: [bool; 2], how: How) {
    let sliver = |knots: &[Knot], at: usize, end: usize| {
        knots.len() > 2
            && knots.get(at).is_some_and(|c| {
                (how.samples() || !breaks::at_spine_knot(spine, c.t))
                    && knots.get(end).is_some_and(|e| at_one_pole(c, e))
            })
    };
    let n = knots.len();
    if outer[1] && n >= 2 && sliver(knots, n - 2, n - 1) {
        drop_beside(spine, knots, n - 2, n - 1);
    }
    if outer[0] && sliver(knots, 1, 0) {
        drop_beside(spine, knots, 1, 0);
    }
}

/// The run's own end beside which an interior knot of the spine leaves a sliver span in a
/// certified net, after [`drop_end_slivers`] (row PF2687): every control point of a rail's
/// span between the knot and the end lies within the curve check's inner pole zone
/// ([`INNER_POLE_ZONE`]) of its first, so the check fails it. Neither end can go: the knot
/// ends two polynomials, and the run's end is the face's. The sampled fit drops the knot
/// ([`drop_end_slivers`]); a certified net is refused there, as beside a joint
/// ([`joint_sliver`]).
fn end_sliver(spine: &Spine, knots: &[Knot], outer: [bool; 2]) -> Option<f64> {
    sliver_beside(spine, knots, outer)
}

/// Feet nearer than this already make one point, as the check reads a nearly singular side
/// (its effective zero, `1e-12`, the pin's): left as solved ([`meet_at_ends`]).
const MEET_ZERO: f64 = 1e-12;

/// The rounding of a point's two copies, per unit of `1 + |p|` (the march's own allowance
/// for a point on a knot line, `1024 eps`): feet within it of each other are joined
/// ([`meet_at_ends`]).
const MEET_ROUNDING: f64 = 1024.0 * f64::EPSILON;

/// The last places of a coordinate `x`, per unit of `1 + |x|`: control points within it of one
/// another in every coordinate are one point ([`meet_within`]).
const ONE_POINT: f64 = 16.0 * f64::EPSILON;

/// As [`ONE_POINT`], for the rows of a tip ([`flat_tip`]): the rounding of a point's two copies,
/// since a row beside the tip carries a step of the sections' derivative too.
const POINT_ROW: f64 = MEET_ROUNDING;

/// [`meet_at_ends`] on one row of homogeneous control points.
fn meet_at_end(q: &mut [Hom<f64>], tolerance: f64) {
    meet_within(q, tolerance, true);
}

/// The row of a closing piece's own end ([`BlendNet::closed`]) made one point where its feet
/// lie within the tolerance of each other: the pin's WR-594 test whole, past the rounding
/// [`meet_at_end`] keeps to. There the piece ends where its supports close up tangent, so
/// its rails end at that one point (a pinch's vertex, PF3894) and nothing is built apart from
/// the net at a foot the row leaves: the feet are two inversions of the point, apart by their
/// rounding on a net support (1.2e-11 at #31207's boss, past the check's singular bar and the
/// point's rounding).
fn meet_at_closing_end(q: &mut [Hom<f64>], tolerance: f64) {
    meet_within(q, tolerance, false);
}

/// The row `q` moved to its feet's midpoint where they are apart by more than the effective
/// zero, less than `tolerance` and, if `rounding`, no more than the rounding of their point.
///
/// A row whose control points agree to the last places of each of their coordinates
/// ([`ONE_POINT`]), every one of them nearer the first foot than `tolerance`, is one point, stored
/// as one: every control point the first foot's, its weight with it (row `PF8632`). Each
/// coordinate is held to its own places, so one far from zero hides no width in another. The solve leaves such a row a few `1e-16` mm wide with weights a few `1e-15`
/// apart, and a side that is one point only to rounding proves nothing about the surface beside
/// it ([`scx_nurbs_surface::NurbsSurface::one_point_exactly`]).
fn meet_within(q: &mut [Hom<f64>], tolerance: f64, rounding: bool) {
    let point = |h: &Hom<f64>| {
        let [x, y, z, w] = *h;
        Point3::new(x / w, y / w, z / w)
    };
    let (Some(&one), Some(b)) = (q.first(), q.last().map(point)) else {
        return;
    };
    let a = point(&one);
    // a weight past rounding of the first's is the row's own, and stays
    let [.., first] = one;
    let alike = |w: f64| (w - first).abs() <= MEET_ROUNDING * first;
    let same = |x: f64, to: f64| (x - to).abs() <= ONE_POINT * (1.0 + to.abs());
    if q.iter().all(|h| {
        let p = point(h);
        same(p.x, a.x)
            && same(p.y, a.y)
            && same(p.z, a.z)
            && a.distance(p) < tolerance
            && alike(h[3])
    }) {
        q.fill(one);
        return;
    }
    let m = a.midpoint(b) - Point3::ORIGIN;
    let gap = a.distance(b);
    let within = !rounding || gap <= MEET_ROUNDING * (1.0 + m.length());
    // the pin's test, `end1.distance(end2) < approx_tol_3d`, within the rounding of the
    // point unless a closing end's; a NaN refutes it
    if !(gap > MEET_ZERO && within && gap < tolerance) {
        return;
    }
    for h in q.iter_mut() {
        let [.., w] = *h;
        *h = hom(m, if alike(w) { first } else { w });
    }
}

/// The stored Bézier coefficients of the span `a..b`, per control point down `v`: the one
/// rule the net is built by and the certificate reads.
fn coefs(a: &Knot, b: &Knot) -> [Vec<Hom<f64>>; 4] {
    let h3 = (b.t - a.t) / 3.0;
    let step = |q: &[Hom<f64>], dq: &[Hom<f64>], s: f64| -> Vec<Hom<f64>> {
        q.iter()
            .zip(dq)
            .map(|(p, d)| {
                core::array::from_fn(|i| {
                    p.get(i).copied().unwrap_or(f64::NAN)
                        + s * d.get(i).copied().unwrap_or(f64::NAN)
                })
            })
            .collect()
    };
    let mut rows = [
        a.q.clone(),
        step(&a.q, &a.after.dq, h3),
        step(&b.q, &b.below().dq, -h3),
        b.q.clone(),
    ];
    flat_tip(rows.iter_mut());
    flat_tip(rows.iter_mut().rev());
    rows
}

/// The rows from a tip on that are points themselves (`rows`, the tip's own first), each stored as
/// one. A round whose size runs to zero with its slope leaves its tip with no width, so two or
/// three of a span's rows there are points, wide by their solve's rounding alone ([`POINT_ROW`]). A
/// width of rounding is not the round's: it can point back across and pinch the surface again a
/// hair off its tip. Each such row's control points go to its first foot, their weights kept; the
/// ends of its arcs, whose weights are the first's to rounding, become the first. The span's
/// certificate is taken of these very rows, the ones laid, so what it bounds holds with the move in
/// it; nothing is claimed of a point row of another net. It stops at the first row with a width.
fn flat_tip<'a>(rows: impl Iterator<Item = &'a mut Vec<Hom<f64>>>) {
    let point = |&[x, y, z, w]: &Hom<f64>| [x / w, y / w, z / w];
    for row in rows {
        let (Some(&first), Some(&[.., last])) = (row.first(), row.last()) else {
            return;
        };
        let [.., w] = first;
        let at = point(&first);
        let one = row.iter().all(|h| {
            point(h)
                .iter()
                .zip(at)
                .all(|(x, to)| (x - to).abs() <= POINT_ROW * (1.0 + to.abs()))
        });
        if !one || (last - w).abs() > MEET_ROUNDING * w {
            return;
        }
        let p = Point3::from_array(at) - Point3::ORIGIN;
        for h in row.iter_mut() {
            let [.., own] = *h;
            *h = if (own - w).abs() <= MEET_ROUNDING * w {
                first
            } else {
                hom(p, own)
            };
        }
    }
}

/// Whether the control points `beside` the section `q`, read over `t`, are as many as its own:
/// rows of other lengths have no difference ([`sampled_knot`]), so they are refused, never read
/// as points at nought.
///
/// # Errors
///
/// [`NetError::Span`], its cause [`SpanCause::Shape`].
fn rows_alike<'a>(
    q: &[Hom<f64>],
    beside: impl IntoIterator<Item = &'a Vec<Hom<f64>>>,
    t: [f64; 2],
) -> Result<(), NetError> {
    if beside.into_iter().all(|r| r.len() == q.len()) {
        return Ok(());
    }
    let cause = SpanCause::Shape;
    Err(NetError::Span { t, cause })
}

/// Every stored weight of the span positive and every value finite.
fn coefs_valid(c: &[Vec<Hom<f64>>]) -> bool {
    coefs_fault(c).is_none()
}

/// The first fault of a span's control points, `None` where [`coefs_valid`].
fn coefs_fault(c: &[Vec<Hom<f64>>]) -> Option<SpanCause> {
    c.iter().flatten().find_map(|&[x, y, z, w]| {
        if [x, y, z, w].iter().all(|x| x.is_finite()) {
            (w <= 0.0).then_some(SpanCause::Weight(w))
        } else {
            Some(SpanCause::NotFinite)
        }
    })
}

// ------------------------------------------------------------------- the certificate

/// What one span's certificate came to.
enum Cert {
    Within(f64),
    /// Already certified. A finer fit can reduce accumulated volume error.
    Refine {
        bound: f64,
        ratio: f64,
    },
    /// Over the allowance: the bound where one was reached (else infinite).
    Over(f64),
    Failed(Undecided),
    /// Two enclosures of one section do not meet: the kernel's own fault
    /// ([`NetError::EnclosuresApart`]).
    Apart,
}

fn mag3(v: [Ivl; 3]) -> Ivl {
    v.iter()
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()).sqr())
        .sqrt()
}

/// Whether the hull of the feet's parameters at `a`, `b` and `x` leaves a NURBS support's
/// home piece.
fn crosses(blend: &Blend, a: &Knot, b: &Knot, x: [f64; 4]) -> bool {
    let hull = |i: usize| {
        let pick = |v: [f64; 4]| v.get(i).copied().unwrap_or(f64::NAN);
        let (p, q, r) = (pick(a.x), pick(b.x), pick(x));
        Ivl::new(p.min(q).min(r), p.max(q).max(r))
    };
    let [s1, s2] = blend.supports();
    let [h0, h1, h2, h3] = x;
    !(station::in_piece(s1.surface(), Point2::new(h0, h1), hull(0), hull(1))
        && station::in_piece(s2.surface(), Point2::new(h2, h3), hull(2), hull(3)))
}

/// The fourth Taylor coefficient of a control point's series `q` over a span, each
/// coordinate's magnitude bounded: the series' own fourth over the span, or (where less)
/// from the nearer end, the fourth's Taylor polynomial there (`C(4 + j, 4) q_(4+j)` times
/// `(h / 2)^j`, at a point, so tight) with the last coefficient's term taken over the span
/// (Taylor's theorem: the fourth's `j`-th derivative over `j!` is `C(4 + j, 4) q_(4+j)`). A
/// series over a span overestimates its higher coefficients many times over (each is the
/// box's wrapping of the ones below); the ends' are not, and the span's enters times
/// `(h / 2)^(K - 5)` (row `BL7n-tm`).
fn fourth_over(
    q: &Hom<Ser>,
    a: &[Hom<Ivl>; KNOT_ORDER - FOURTH],
    b: &[Hom<Ivl>; KNOT_ORDER - FOURTH],
    half: Ivl,
) -> Hom<Ivl> {
    core::array::from_fn(|i| {
        let s = q.get(i).copied().unwrap_or_else(Ser::undefined);
        let own = s.at(FOURTH).mag();
        let end = |e: &[Hom<Ivl>; KNOT_ORDER - FOURTH]| -> Ivl {
            let mut sum = Ivl::from(0.0);
            let mut reach = Ivl::from(1.0);
            let mut binom = 1.0_f64;
            for j in 0..K - FOURTH {
                let c = if j < KNOT_ORDER - FOURTH {
                    e.get(j)
                        .and_then(|h| h.get(i))
                        .copied()
                        .unwrap_or_else(Ivl::whole)
                } else {
                    s.at(K - 1)
                };
                sum = sum + Ivl::from(binom) * Ivl::from(c.mag()) * reach;
                reach = reach * half;
                // C(4 + j + 1, 4) = C(4 + j, 4) (5 + j) / (j + 1), exact in f64 here
                binom = binom * (5 + j) as f64 / (j + 1) as f64;
            }
            sum
        };
        let ends = end(a).hull(end(b));
        // `min` passes over a NaN to the other bound
        let m = own.min(ends.hi);
        if m.is_finite() {
            Ivl::new(-m, m)
        } else {
            Ivl::whole()
        }
    })
}

/// The section's control points over the span `ts` in closed form, about the middle
/// station `sm`'s centre, where the blend is a round between a plane and a wall swept square
/// to it ([`Blend::extrusion_round`], row `PF1126`): the feet are the spine moved, so their series
/// need no feet system solved over the span. The ball's corner is read at the middle station,
/// and the closed form must agree with the solved sections at the span's ends and middle
/// within `allow`; `None` (the general series) for any other blend or layout, or where they
/// do not agree.
fn closed_controls(
    blend: &Blend,
    layout: Layout,
    [a, b]: [&Knot; 2],
    sm: &Station,
    ts: Ivl,
    allow: f64,
) -> Option<Vec<Hom<Ser>>> {
    if layout != Layout::Arc {
        return None;
    }
    let sq = blend.extrusion_round()?;
    let o = sm.centre() - Point3::ORIGIN;
    let corner = sq.corner(blend, sm.t(), o)?;
    let mid = controls(
        layout,
        &station_feet(blend, &sm.near(), Approach::Above),
        Vec3::new(0.0, 0.0, 0.0),
    )?;
    let agree = [
        (a.t, a.q.as_slice()),
        (b.t, b.q.as_slice()),
        (sm.t(), mid.as_slice()),
    ]
    .into_iter()
    .all(|(t, q)| sq.agrees(blend, t, corner, q, allow));
    agree.then(|| sq.controls_over(blend, ts, corner, o))
}

/// The station's series over the span `a..b` (`ts`), about the home `x` of its middle
/// station, on the branch of the ends' sections `ea` and `eb`; else the certificate's answer
/// for the span: a break where the span crosses one, else over. With it, how far its balls
/// stand on the corrected wall from the stored one's ([`station::beside`]).
fn span_solved(
    blend: &Blend,
    [a, b]: [&Knot; 2],
    [ea, eb]: [&Enclosed; 2],
    x: [f64; 4],
    ts: Ivl,
) -> Result<(Solved, f64), Cert> {
    let Some(ov) = station::over(blend, ts, Approach::Above, x) else {
        return Err(if crosses(blend, a, b, x) {
            Cert::Failed(Undecided::Break)
        } else {
            Cert::Over(f64::INFINITY)
        });
    };
    // the ends' sections are the span's: each end's feet in the box where the span's have
    // one root
    let homes = breaks::homes(blend, x);
    let on_branch = [(a.x, ea), (b.x, eb)].into_iter().all(|(at, e)| {
        let one = [Ivl::from(1.0); 4];
        breaks::carried(homes, breaks::homes(blend, at), e.root, one)
            .is_some_and(|(root, _)| interval_box::within(&root, &ov.region))
    });
    if !on_branch {
        return Err(Cert::Over(f64::INFINITY));
    }
    let solved = || {
        let sol = station_solved(blend, ts, Approach::Above, x, &ov, K)?;
        let beside = station::beside(blend, ts, Approach::Above, x, OFF_LINES, &ov)?;
        Some((sol, beside))
    };
    solved().ok_or(Cert::Over(f64::INFINITY))
}

/// An interval holding the equal-area weight of the Gⁿ section of order `n` (the pin's
/// thumbweight) at every `t` of the span `a..b`, from the series its certificate reads (the
/// pin's `recertify_with_thumbweight` over one span). `None` where the span has no series
/// (a break, a support with no formula, a section not equal area) or it is not decided.
fn span_weight(blend: &Blend, n: usize, a: &Knot, b: &Knot, memo: &mut SectionMemo) -> Option<Ivl> {
    let (Some(ea), Some(eb)) = (&a.after.exact, &b.below().exact) else {
        return None;
    };
    if breaks::spine_knots(blend.spine(), a.t, b.t)
        .next()
        .is_some()
    {
        return None;
    }
    let sm = station::solve(blend, 0.5 * (a.t + b.t)).ok()?;
    let (sol, _) = span_solved(blend, [a, b], [ea, eb], station_x(&sm), Ivl::new(a.t, b.t)).ok()?;
    smooth::weight_over(blend, n, &sol, memo)
}

/// The certificate of the span `a..b` holding the Bézier rows `stored` (module docs): those a
/// net being built lays there ([`coefs`]), or those of a net read back ([`BlendNet::from_parts`]).
fn certify(
    blend: &Blend,
    layout: Layout,
    a: &Knot,
    b: &Knot,
    stored: &[Vec<Hom<f64>>],
    allow: f64,
    memo: &mut SectionMemo,
) -> Cert {
    let frame = mitre::frame(blend, layout);
    certify_with(
        blend,
        layout,
        [a, b],
        stored,
        allow,
        memo,
        frame.as_ref(),
        Radii::Common,
    )
}

fn certify_with(
    blend: &Blend,
    layout: Layout,
    [a, b]: [&Knot; 2],
    stored: &[Vec<Hom<f64>>],
    allow: f64,
    memo: &mut SectionMemo,
    frame: Option<&mitre::Mitre>,
    radii: Radii,
) -> Cert {
    if matches!(layout, Layout::Smooth { .. }) && !smooth::has_series(blend) {
        return Cert::Failed(Undecided::NoSeries);
    }
    let (Some(ea), Some(eb)) = (&a.after.exact, &b.below().exact) else {
        return Cert::Failed(Undecided::Break);
    };
    // a build's spans end at every knot of the spine; a net read back may not have
    if breaks::spine_knots(blend.spine(), a.t, b.t)
        .next()
        .is_some()
    {
        return Cert::Failed(Undecided::Break);
    }
    if !coefs_valid(stored) {
        return Cert::Over(f64::INFINITY);
    }
    let mid = 0.5 * (a.t + b.t);
    let Ok(sm) = station::solve(blend, mid) else {
        return Cert::Over(f64::INFINITY);
    };
    let x = station_x(&sm);
    let o = sm.centre() - Point3::ORIGIN;
    let ts = Ivl::new(a.t, b.t);
    let mut beside = 0.0;
    let exact = if let Some(frame) = frame {
        let Some(c) = frame.over(layout, [(ea.root, a.x, a.t), (eb.root, b.x, b.t)], ts, o) else {
            return Cert::Over(f64::INFINITY);
        };
        c
    } else if let Some(c) = closed_controls(blend, layout, [a, b], &sm, ts, allow) {
        c
    } else {
        let sol = match span_solved(blend, [a, b], [ea, eb], x, ts) {
            Ok((sol, off)) => {
                beside = off;
                sol
            }
            Err(cert) => return cert,
        };
        match exact_controls(blend, layout, &sol, o, radii, memo) {
            Ok(c) => c,
            Err(smooth::Fail::NoSeries) => return Cert::Failed(Undecided::NoSeries),
            Err(smooth::Fail::Over) => return Cert::Over(f64::INFINITY),
            Err(smooth::Fail::Apart) => return Cert::Apart,
        }
    };
    let h = Ivl::from(b.t) - Ivl::from(a.t);
    let h3 = h / Ivl::from(3.0);
    let h4 = (h.sqr().sqr() / Ivl::from(16.0)).hi;
    let half = h / Ivl::from(2.0);
    // a homogeneous point about `from` moved to be about `o`: `x - w (o - from)`, the move
    // enclosed, so a knot's points (about its own centre) and the stored world points
    // (about the origin) are compared about the span's `o`
    let shift_from = |p: Hom<Ivl>, from: Vec3| -> Hom<Ivl> {
        let [x, y, z, w] = p;
        let by = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
        [
            x - w * by(o.x, from.x),
            y - w * by(o.y, from.y),
            z - w * by(o.z, from.z),
            w,
        ]
    };
    let world = Vec3::new(0.0, 0.0, 0.0);
    let (sa, sb) = (
        |p: Hom<Ivl>| shift_from(p, ea.origin),
        |p: Hom<Ivl>| shift_from(p, eb.origin),
    );
    let add = |p: Hom<Ivl>, d: Hom<Ivl>, s: Ivl| -> Hom<Ivl> {
        core::array::from_fn(|i| {
            p.get(i).copied().unwrap_or_else(Ivl::whole)
                + s * d.get(i).copied().unwrap_or_else(Ivl::whole)
        })
    };
    let (mut dx, mut dw, mut reach, mut least) = (
        Ivl::from(0.0),
        Ivl::from(0.0),
        Ivl::from(0.0),
        f64::INFINITY,
    );
    let (mut interp_x, mut interp_w) = (0.0_f64, 0.0_f64);
    for (j, q) in exact.iter().enumerate() {
        let [x, y, z, w] = q.map(|s| s.at(0));
        if !(w.lo > 0.0) {
            return Cert::Over(f64::INFINITY);
        }
        reach = reach.hull(mag3([x / w, y / w, z / w]));
        let (Some(&pa), Some(&pda), Some(&pb), Some(&pdb), Some(&a4), Some(&b4)) = (
            ea.q.get(j),
            ea.dq.get(j),
            eb.q.get(j),
            eb.dq.get(j),
            ea.high.get(j),
            eb.high.get(j),
        ) else {
            return Cert::Failed(Undecided::Break);
        };
        let [x4, y4, z4, w4] = fourth_over(q, &a4.map(sa), &b4.map(sb), half);
        let e4x = Ivl::from(mag3([x4, y4, z4]).hi) * Ivl::from(h4);
        let e4w = Ivl::from(w4.mag()) * Ivl::from(h4);
        interp_x = interp_x.max(e4x.hi);
        interp_w = interp_w.max(e4w.hi);
        let hermite = [sa(pa), sa(add(pa, pda, h3)), sb(add(pb, pdb, -h3)), sb(pb)];
        for (s, e) in stored.iter().zip(hermite) {
            let Some(&n) = s.get(j) else {
                return Cert::Over(f64::INFINITY);
            };
            let n = shift_from(n.map(Ivl::from), world);
            least = least.min(n[3].lo);
            let [ex, ey, ez, ew] = e;
            let gx = mag3([n[0] - ex, n[1] - ey, n[2] - ez]) + e4x;
            let gw = Ivl::from((n[3] - ew).mag()) + e4w;
            dx = dx.hull(gx);
            dw = dw.hull(gw);
        }
    }
    if !(least > 0.0) {
        return Cert::Over(f64::INFINITY);
    }
    let bound = (Ivl::from(dx.hi) + Ivl::from(reach.hi) * Ivl::from(dw.hi)) / Ivl::from(least);
    // the corrected wall's ball against the stored one's, once in the bound (row PF6407);
    // nought is not added: the sum would round a bound no point's move is in
    let bound = if beside > 0.0 {
        (bound + Ivl::from(beside)).hi
    } else {
        bound.hi
    };
    if !bound.is_finite() {
        return Cert::Over(f64::INFINITY);
    }
    // A small certified enclosure can still leave a systematic
    // volume error along a lens. Size new spans by the Hermite
    // remainder, keeping the proved bound itself for the record.
    // A reader checks the installed net at its stated allowance.
    if let Some(frame) = frame {
        let target = frame.fit_target(allow);
        let interpolation = (interp_x + reach.hi * interp_w) / least;
        if target > 0. && interpolation > target {
            let ratio = interpolation / target;
            if bound <= allow {
                return Cert::Refine { bound, ratio };
            }
            return Cert::Over(bound.max(allow * ratio));
        }
    }
    if bound <= allow {
        Cert::Within(bound)
    } else {
        Cert::Over(bound)
    }
}

/// The rational form of `layout` at `tau` from homogeneous control points.
fn eval_layout(layout: Layout, ctrl: &[Hom<f64>], tau: f64) -> Option<Vec3> {
    let (pts, s) = match layout {
        Layout::TwoArcs if tau <= 0.5 => (ctrl.get(..3)?, 2.0 * tau),
        Layout::TwoArcs => (ctrl.get(2..)?, 2.0 * tau - 1.0),
        _ => (ctrl, tau),
    };
    let mut work: Vec<Hom<f64>> = pts.to_vec();
    let n = work.len();
    for level in 1..n {
        for i in 0..n - level {
            let (Some(&p), Some(&q)) = (work.get(i), work.get(i + 1)) else {
                return None;
            };
            if let Some(slot) = work.get_mut(i) {
                *slot = core::array::from_fn(|k| {
                    (1.0 - s) * p.get(k).copied().unwrap_or(f64::NAN)
                        + s * q.get(k).copied().unwrap_or(f64::NAN)
                });
            }
        }
    }
    let [x, y, z, w] = *work.first()?;
    Some(Vec3::new(x / w, y / w, z / w))
}

/// The homogeneous control points down `v` of the span's net at `s` in `[0, 1]`.
fn net_row(c: &[Vec<Hom<f64>>; 4], s: f64) -> Vec<Hom<f64>> {
    let r = 1.0 - s;
    let b = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let [c0, ..] = c;
    (0..c0.len())
        .map(|j| {
            core::array::from_fn(|k| {
                c.iter()
                    .zip(b)
                    .map(|(row, bi)| {
                        bi * row
                            .get(j)
                            .and_then(|h| h.get(k))
                            .copied()
                            .unwrap_or(f64::NAN)
                    })
                    .sum()
            })
        })
        .collect()
}

/// The largest certified bound of `spans` when each is certified, or with `open` closing
/// (whose bound is backward only, [`BlendNet::backward`]); `None` where one is not.
fn certified<'a>(spans: impl Iterator<Item = &'a SpanBound>, open: bool) -> Option<f64> {
    let mut most = 0.0_f64;
    for s in spans {
        match s.proof {
            SpanProof::Certified { bound } => most = most.max(bound),
            SpanProof::Closing { .. } if open => {}
            SpanProof::Unproven { .. } | SpanProof::Closing { .. } => return None,
        }
    }
    Some(most)
}

/// The station of `blend` at `t` as `how` decides spans: proved for a certified net, where a
/// sampled distance only sizes the splits of a span whose certificate failed; in `f64`
/// alone where the net is decided by the pin's sampled fit, as the pin solves its stations
/// ([`station::sampled`], row `PF3856`: the proof was most of a sampled net's cost, and
/// nothing of the sampled fit reads it).
fn station_as(blend: &Blend, t: f64, how: How) -> Result<FeetNear, StationError> {
    if how.samples() {
        station::sampled(blend, t)
    } else {
        station::solve(blend, t).map(|st| st.near())
    }
}

/// [`station_as`] with Newton started at the feet's parameters `start` in place of the
/// rails' points at `t`: a station a step from one already solved, read as its continuation
/// ([`sampled_knot`]'s differences).
fn station_from_as(
    blend: &Blend,
    t: f64,
    start: [f64; 4],
    how: How,
) -> Result<FeetNear, StationError> {
    if how.samples() {
        station::feet_from(blend, t, start)
    } else {
        station::solve_from(blend, t, start).map(|st| st.near())
    }
}

/// A sampled span's estimate as the net decides and stores it: [`sampled`], times the pin's
/// `SAMPLED_SAFETY` under [`How::Deferred`] (`sampled_span_error` with "Certify geometry" off;
/// row PF3494). The one estimate a sampled span is both accepted on and stored with, whether
/// [`decide`] laid it or [`collapse_pole_spans`] merged it.
fn estimate(
    blend: &Blend,
    layout: Layout,
    a: &Knot,
    b: &Knot,
    memo: &mut SectionMemo,
    how: How,
    stop: &Stop,
) -> Result<f64, Stopped> {
    let s = sampled(blend, layout, a, b, memo, how, stop)?;
    Ok(if how == How::Deferred {
        s * SAMPLED_SAFETY
    } else {
        s
    })
}

/// The largest distance between the net and the blend at the span's sample points, their
/// stations solved as `how` decides spans ([`station_as`]). A stop is no distance: it is asked
/// before each section, and is the error.
fn sampled(
    blend: &Blend,
    layout: Layout,
    a: &Knot,
    b: &Knot,
    memo: &mut SectionMemo,
    how: How,
    stop: &Stop,
) -> Result<f64, Stopped> {
    let c = coefs(a, b);
    let mut most = 0.0_f64;
    for &s in &SAMPLE_U {
        stop.check()?;
        let t = a.t + s * (b.t - a.t);
        let Ok(st) = station_as(blend, t, how) else {
            return Ok(f64::INFINITY);
        };
        let Ok(exact) = section_controls(blend, layout, &st, Approach::Above, memo) else {
            return Ok(f64::INFINITY);
        };
        let row = net_row(&c, s);
        for &tau in &SAMPLE_V {
            match (
                eval_layout(layout, &exact, tau),
                eval_layout(layout, &row, tau),
            ) {
                (Some(p), Some(q)) => most = most.max((p - q).length()),
                _ => return Ok(f64::INFINITY),
            }
        }
    }
    Ok(if most.is_nan() { f64::INFINITY } else { most })
}

/// The steps a span kept over its allowance is read in, along the spine and across.
const KEPT_STEPS: [usize; 2] = [64, 16];

/// How far the net stands from the blend on a span kept over its allowance: the largest distance
/// on a grid of [`KEPT_STEPS`], and the largest difference between neighbours on it, for what
/// lies between the points (the pin's 3 by 5 points ([`sampled`]) read such a span up to 1.44
/// times low, row PF7425). Sampled, not a bound. Infinite where a station is not solved.
// perf: 65 stations, only on a span no halving brought under its allowance
fn kept_gap(
    blend: &Blend,
    layout: Layout,
    a: &Knot,
    b: &Knot,
    memo: &mut SectionMemo,
    how: How,
    stop: &Stop,
) -> Result<f64, Stopped> {
    let c = coefs(a, b);
    let [n, m] = KEPT_STEPS;
    #[allow(clippy::cast_precision_loss)]
    let part = |i: usize, n: usize| i as f64 / n as f64;
    let (mut most, mut step) = (0.0_f64, 0.0_f64);
    let mut before: Option<Vec<f64>> = None;
    for i in 0..=n {
        stop.check()?;
        let s = part(i, n);
        let Ok(st) = station_as(blend, a.t + s * (b.t - a.t), how) else {
            return Ok(f64::INFINITY);
        };
        // the span's own side of a knot of the spine it ends at ([`Knot::ending`])
        let side = if i == n {
            Approach::Below
        } else {
            Approach::Above
        };
        let Ok(exact) = section_controls(blend, layout, &st, side, memo) else {
            return Ok(f64::INFINITY);
        };
        let row = net_row(&c, s);
        let gaps: Option<Vec<f64>> = (0..=m)
            .map(|j| {
                let tau = part(j, m);
                let [p, q] = [&exact, &row].map(|r| eval_layout(layout, r, tau));
                Some((p? - q?).length()).filter(|d| d.is_finite())
            })
            .collect();
        let Some(gaps) = gaps else {
            return Ok(f64::INFINITY);
        };
        let across = gaps.iter().zip(gaps.iter().skip(1));
        let along = before.iter().flatten().zip(&gaps);
        for (x, y) in across.chain(along) {
            step = step.max((x - y).abs());
        }
        most = gaps.iter().copied().fold(most, f64::max);
        before = Some(gaps);
    }
    Ok(most + step)
}

// ------------------------------------------------------------------- a closing piece

/// The spans a closing piece is cut into ([`BlendNet::closed`]).
pub const CLOSE_SPANS: usize = 4;

/// The `i`th of `n` even cuts of the closing piece `c`'s spine run.
fn close_at(c: &TangentClose, i: usize, n: usize) -> f64 {
    let [t0, t1] = c.t();
    #[allow(clippy::cast_precision_loss)]
    let s = i as f64 / n as f64;
    t0 + s * (t1 - t0)
}

/// The knots the closing piece `c` is cut at, from `from` (its first knot, on the row the net
/// stores) to its end (`at_end`: the piece runs on past the net's end, else back before its
/// start), the end's row met to one point ([`meet_at_closing_end`]): [`CLOSE_SPANS`] even spans, fewer
/// where a row the spans would store between the piece's first row and its end's point is one
/// point within the surface check's net tolerance ([`crate::health::NET_TOL`]). Toward the
/// vanishing end the sections narrow to the end's point, so such a row would be flagged: a
/// cut's section an internal pole of the net (the pin's `HasInternalPole`, row PF2141: three
/// cuts 2.5e-7 to 9e-7 wide on a piece 1.6e-5 long), a span's inner row a degenerate row
/// (`HasDegenerateControlPointRow`, row PF3893: the inner row beside the end is about a
/// twelfth of the piece's first width at four cubic spans, 1e-6 on #31466's R0.1 round). One
/// span has no cut and is kept whatever its rows, the row beside the end's point made one point
/// with it where it is as narrow ([`meet_beside_closing_end`], row PF8076).
// perf: each count tried solves its knots (3 sections each), 4 knots for the four spans
// taken first; a narrower piece tries 3, 2, then 1 more (at most 30 sections, the old count
// test's 6 plus the chosen cuts' 3 to 12), PF2141, PF3893
fn close_knots(
    blend: &Blend,
    layout: Layout,
    c: &TangentClose,
    from: &Knot,
    at_end: bool,
    tolerance: f64,
) -> Result<Vec<Knot>, NetError> {
    let [t0, t1] = c.t();
    for n in (1..=CLOSE_SPANS).rev() {
        let mut ks = vec![from.clone()];
        let mut before = t0;
        for i in 1..=n {
            // the last is the piece's own end, which the sum can round off
            let t = if i == n { t1 } else { close_at(c, i, n) };
            if !(if at_end { t > before } else { t < before }) {
                return Err(NetError::Refused);
            }
            before = t;
            ks.push(closing_knot(blend, layout, c, t)?);
        }
        // the piece's own end is the run's new end, where the rails meet (WR-594)
        if let Some(end) = ks.last_mut() {
            meet_at_closing_end(&mut end.q, tolerance);
        }
        if n == 1 {
            meet_beside_closing_end(&mut ks);
        }
        if n == 1 || inner_rows_wide(&ks, at_end) {
            return held(blend, layout, c, ks, at_end);
        }
    }
    Err(NetError::Refused)
}

/// The one span `ks` of a closing piece with the row beside its end's point made one point where
/// it is point sized within [`crate::health::NET_TOL`]: the derivatives at the end alike down
/// `v`, their mean. Where the faces part as the square of the way left (row `PF8076`, 14283's
/// bore touching a turned cut), so does the width of the sections close, and the row beside the
/// end is one point at every length of the piece but for the rounding of the two rails'
/// velocities. Stored so, the two rows are the side's pole of second order, which the surface
/// check reads as one ([`crate::health`]); a hair apart they would cross the span over itself
/// beside the end. The change is within the tolerance of the row's width and [`closing_bound`]
/// reads the row stored: against the piece's own sections, not against the stations a held
/// chamfer's piece only samples. A round's piece is stored by the same rule.
fn meet_beside_closing_end(ks: &mut [Knot]) {
    let [from, end] = ks else {
        return;
    };
    let point = |h: &Hom<f64>| {
        let [x, y, z, w] = *h;
        Point3::new(x / w, y / w, z / w)
    };
    let alike = |q: &[Hom<f64>]| q.windows(2).all(|p| p.first() == p.last());
    let [_, _, beside, last] = coefs(from, end);
    let narrow = Extent3d::hull(beside.iter().map(point))
        .is_some_and(|b| b.is_point_sized(crate::health::NET_TOL));
    let (Some(a), Some(b)) = (last.first().map(point), last.last().map(point)) else {
        return;
    };
    // an end left as two feet is no point to be the pole of; two readings of one point, which
    // [`meet_within`] leaves as solved, are
    let one = a.distance(b) <= MEET_ZERO;
    if !narrow || !(one || alike(&last)) {
        return;
    }
    let m = a.midpoint(b) - Point3::ORIGIN;
    for h in &mut end.q {
        let [.., w] = *h;
        *h = hom(m, w);
    }
    let dq = &mut end.after.dq;
    #[allow(clippy::cast_precision_loss)]
    let count = dq.len() as f64;
    let mean: Hom<f64> =
        core::array::from_fn(|i| dq.iter().filter_map(|d| d.get(i)).sum::<f64>() / count);
    dq.fill(mean);
}

/// The most knots a closing piece's net is cut at ([`held`]).
const CLOSE_MOST_KNOTS: usize = 64;

/// The closing piece `c`'s knots `ks` with a span halved while its certified distance from
/// the piece's own sections ([`closing_bound`]) is over what the piece's tolerance
/// ([`TangentClose::tol`]: the closing pieces' allowance, whatever the net's fit) leaves past
/// the piece's backward bound (half its gap): so every point of the net stands within that
/// tolerance of a ball tangent to both supports to within that backward bound, the net's
/// own error against the true envelope (row PF5223; a certificate of the gap alone let a long
/// piece's four spans stand 1.7e-5 off it). [`NetError::Refused`] where no room is left past
/// the gap, a halving would store a point-sized row ([`inner_rows_wide`]) or more than
/// [`CLOSE_MOST_KNOTS`] knots would be needed.
// perf: one bound per span (a cell of the piece's feet as series, cut while over: at most
// 2^CLOSE_CELL_CUTS cells), and three sections for each knot a halving adds, PF5223
fn held(
    blend: &Blend,
    layout: Layout,
    c: &TangentClose,
    mut ks: Vec<Knot>,
    at_end: bool,
) -> Result<Vec<Knot>, NetError> {
    // the piece's own tolerance: what it was asked within, which its gap already spends from
    let allow = c.tol() - 0.5 * c.gap();
    if !(allow > 0.0) {
        return Err(NetError::Refused);
    }
    let mut i = 0;
    while let (Some(a), Some(b)) = (ks.get(i), ks.get(i + 1)) {
        if closing_bound(blend, layout, c, a, b, allow) <= allow {
            i += 1;
            continue;
        }
        if ks.len() >= CLOSE_MOST_KNOTS {
            return Err(NetError::Refused);
        }
        let mid = 0.5 * (a.t + b.t);
        if !((mid - a.t) * (b.t - mid) > 0.0) {
            return Err(NetError::Refused);
        }
        let k = closing_knot(blend, layout, c, mid)?;
        ks.insert(i + 1, k);
        if !inner_rows_wide(&ks, at_end) {
            return Err(NetError::Refused);
        }
    }
    Ok(ks)
}

/// How many times a cell of a closing span is cut in half before its bound stands
/// ([`closing_bound`]).
const CLOSE_CELL_CUTS: u32 = 8;

/// A certified bound on the distance between the net's span `a..b` on the closing piece `c`
/// (its rows [`coefs`]) and the piece's own sections ([`closing_controls`]) at every `t` of
/// the span and every `v`: over cells of the span, each cut in halves while its bound is over
/// `allow` ([`CLOSE_CELL_CUTS`] times), the centred form of the rows' difference, its value
/// at the cell's middle and its derivative along `t` over the cell (the sections' from the
/// feet as series in `t`, [`station::feet_over_run`]), turned into points' distance by the
/// weights' least. Infinite where a cell has no enclosure; over `allow` where one cut as
/// often is still over it.
fn closing_bound(
    blend: &Blend,
    layout: Layout,
    c: &TangentClose,
    a: &Knot,
    b: &Knot,
    allow: f64,
) -> f64 {
    let rows = coefs(a, b);
    if !coefs_valid(&rows) {
        return f64::INFINITY;
    }
    let mut most = 0.0_f64;
    let mut cells = vec![(0.0_f64, 1.0_f64, 0_u32)];
    while let Some((s0, s1, depth)) = cells.pop() {
        let e = closing_cell(blend, layout, c, (a.t, b.t), &rows, (s0, s1));
        if e <= allow {
            most = most.max(e);
        } else if depth < CLOSE_CELL_CUTS {
            let sm = 0.5 * (s0 + s1);
            cells.push((sm, s1, depth + 1));
            cells.push((s0, sm, depth + 1));
        } else {
            return if e.is_nan() { f64::INFINITY } else { e };
        }
    }
    most
}

/// The piece `c`'s sections' control points over the spine run `ts` as series in `t`
/// ([`station::feet_over_run`]), about `o`.
fn closing_controls_over(
    blend: &Blend,
    layout: Layout,
    c: &TangentClose,
    ts: Ivl,
    o: Vec3,
) -> Option<Vec<Hom<Ser>>> {
    let f = closing_feet(blend, c, ts)?;
    let [c1, c2] = f.centres;
    let [r1, _] = f.radii;
    let t = Ser::of(core::array::from_fn(|k| match k {
        0 => ts,
        1 => Ivl::from(1.0),
        _ => Ivl::from(0.0),
    }))
    .to_order(2);
    let feet = Feet {
        f: f.p,
        c: (c1 + c2) * Ser::lift(0.5),
        r: r1,
        m: f.m,
        vanishes: blend.vanishes(),
        circle: closing_circle(blend, c, t),
    };
    controls(layout, &feet, o)
}

/// The circle the closing piece `c`'s section at `t` lies on: a touch circle's `m'` (row
/// PF7169) runs straight from the middle of the piece's offset points' derivative at its first
/// knot, the net's own there, to the same at its end. The ball's envelope runs along the ball at
/// its touch circle, so a circle turned by `a` from it stands off the envelope by the square of
/// `a` times the arc's height, itself the square of the arc's narrow width.
fn closing_circle<T: Field>(blend: &Blend, c: &TangentClose, t: T) -> Circle<T> {
    Circle::of(blend, || {
        let [t0, t1] = c.t();
        let rate = |t: f64| {
            let [c1, c2] = closing_feet(blend, c, Ivl::from(t))?.centres;
            let d = (c1 + c2).map(|x| 0.5 * x.at(1).mid());
            (d.is_finite() && d.dot(d) > 0.0).then_some(d)
        };
        let (d0, d1) = (rate(t0)?, rate(t1)?);
        let s = (t - T::lift(t0)) * T::lift(1.0 / (t1 - t0));
        Some(lifted::<T>(d0) + lifted::<T>(d1 - d0) * s)
    })
}

/// The feet of the closing piece `c` over the spine run `ts` ([`station::feet_over_run`]).
fn closing_feet(blend: &Blend, c: &TangentClose, ts: Ivl) -> Option<station::SerFeet> {
    let [t0, t1] = c.t();
    let len = Ivl::from(t1) - Ivl::from(t0);
    let s = (ts - Ivl::from(t0)) / len;
    let s = Ivl::new(s.lo.max(0.0), s.hi.min(1.0));
    if !(s.lo <= s.hi) {
        return None;
    }
    let (uv, duv) = c.over(s);
    let [p, q] = c.at(ts.mid());
    let home = [p.x, p.y, q.x, q.y];
    // a foot on a knot line of its support (a piece ending on a seam's line: the tee's end on
    // its NURBS cylinder's) is read on the piece's own side of it, the side its feet come
    // from as the piece runs toward its end (`sm_FeetOnKnots`' sides, as a knot of the net
    // reads them, [`knot_lines`])
    let toward = if t1 > t0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let lines = station::feet_on_lines(blend, ts.mid(), home, toward, 2, |_| {
        Some(duv.map(Ivl::mid))
    });
    station::feet_over_run(blend, ts, uv, duv, home, lines)
}

/// [`closing_bound`] over the cell `s0..s1` of the span `ta..tb` holding the rows `rows`.
fn closing_cell(
    blend: &Blend,
    layout: Layout,
    c: &TangentClose,
    (ta, tb): (f64, f64),
    rows: &[Vec<Hom<f64>>; 4],
    (s0, s1): (f64, f64),
) -> f64 {
    let h = Ivl::from(tb) - Ivl::from(ta);
    let s = Ivl::new(s0, s1);
    let sm = 0.5 * (s0 + s1);
    let ts = Ivl::from(ta) + s * h;
    let tm = Ivl::from(ta) + Ivl::from(sm) * h;
    // about the section's first foot at the cell's middle
    let Some(f) = station::feet_at(blend, tm.mid(), c.at(tm.mid())) else {
        return f64::INFINITY;
    };
    let [o, _] = f.p;
    let (Some(over), Some(at_mid)) = (
        closing_controls_over(blend, layout, c, ts, o),
        closing_controls_over(blend, layout, c, tm, o),
    ) else {
        return f64::INFINITY;
    };
    // the rows' Bernstein sums and their derivative along `t`, about `o`
    let shift = |x: Hom<f64>| -> Hom<Ivl> {
        let [x, y, z, w] = x.map(Ivl::from);
        [
            x - w * Ivl::from(o.x),
            y - w * Ivl::from(o.y),
            z - w * Ivl::from(o.z),
            w,
        ]
    };
    // a row's point at `sm` and its derivative along `t` over the cell, from its power form
    // about `sm` (the Bernstein sums' own enclosures lose that their terms move together)
    let half = Ivl::new(-0.5 * (s1 - s0), 0.5 * (s1 - s0));
    let row = |j: usize| -> Option<(Hom<Ivl>, Hom<Ivl>)> {
        let cs: Vec<Hom<Ivl>> = rows
            .iter()
            .map(|q| q.get(j).copied().map(shift))
            .collect::<Option<_>>()?;
        let mut v = [Ivl::from(0.0); 4];
        let mut dv = [Ivl::from(0.0); 4];
        let m = Ivl::from(sm);
        let (three, two, six) = (Ivl::from(3.0), Ivl::from(2.0), Ivl::from(6.0));
        for (i, (x, dx)) in v.iter_mut().zip(&mut dv).enumerate() {
            let b = |k: usize| cs.get(k).and_then(|c| c.get(i)).copied();
            let (b0, b1, b2, b3) = (b(0)?, b(1)?, b(2)?, b(3)?);
            let p1 = three * (b1 - b0);
            let p2 = three * (b2 - two * b1 + b0);
            let p3 = b3 - three * b2 + three * b1 - b0;
            *x = b0 + m * (p1 + m * (p2 + m * p3));
            let d = p1 + m * (two * p2 + three * m * p3);
            let dd = two * p2 + six * m * p3;
            *dx = (d + half * (dd + half * three * p3)) / h;
        }
        Some((v, dv))
    };
    let (mut reach, mut least, mut worst) = (0.0_f64, f64::INFINITY, 0.0_f64);
    let mut moves = Vec::with_capacity(over.len());
    for (j, (x, xm)) in over.iter().zip(&at_mid).enumerate() {
        let Some((nm, dn)) = row(j) else {
            return f64::INFINITY;
        };
        let [px, py, pz, pw] = x.map(|q| q.value());
        if !(pw.lo > 0.0) {
            return f64::INFINITY;
        }
        reach = reach.max(mag3([px / pw, py / pw, pz / pw]).hi);
        // the weight over the cell
        least = least.min((nm[3] + half * h * dn[3]).lo);
        let e: [Ivl; 4] = core::array::from_fn(|i| {
            let (Some(a), Some(b), Some(da), Some(db)) =
                (nm.get(i), xm.get(i), dn.get(i), x.get(i))
            else {
                return Ivl::whole();
            };
            (*a - b.value()) + (ts - tm) * (*da - db.at(1))
        });
        moves.push(e);
    }
    if !(least > 0.0) {
        return f64::INFINITY;
    }
    for e in moves {
        let [x, y, z, w] = e;
        let d = Ivl::from(mag3([x, y, z]).hi) + Ivl::from(reach) * Ivl::from(w.mag());
        worst = worst.max((d / Ivl::from(least)).hi);
    }
    if worst.is_nan() { f64::INFINITY } else { worst }
}

/// Whether every row the closing piece's spans between the knots `ks` store, but its first
/// (the net's), its end's point and the one beside that where it is one point exactly
/// ([`meet_beside_closing_end`]), is wider than the net tolerance in some direction: not
/// point sized as the surface check reads a row (`degenerate_row`, the pin's
/// `HasDegenerateControlPointRow`), so not one point either (`HasInternalPole`).
fn inner_rows_wide(ks: &[Knot], at_end: bool) -> bool {
    let point = |h: &Hom<f64>| {
        let [x, y, z, w] = *h;
        Point3::new(x / w, y / w, z / w)
    };
    let wide = |q: &[Hom<f64>]| {
        Extent3d::hull(q.iter().map(point))
            .is_some_and(|b| !b.is_point_sized(crate::health::NET_TOL))
    };
    // each span's rows as `Laid::of` stores them, from the piece's first knot on
    let rows: Vec<Vec<Hom<f64>>> = ks
        .windows(2)
        .flat_map(|w| match w {
            [a, b] if at_end => coefs(a, b).into_iter().skip(1).collect::<Vec<_>>(),
            [a, b] => {
                let mut r = Vec::from(coefs(b, a));
                r.pop();
                r.reverse();
                r
            }
            _ => Vec::new(),
        })
        .collect();
    let mut inner = rows.iter().rev().skip(1).peekable();
    // the pole's second row
    inner.next_if(|q| q.windows(2).all(|p| p.first() == p.last()));
    inner.all(|q| wide(q))
}

/// The section's control points on the closing piece `c` at `t`: from its feet there,
/// the ball about the middle of their offset points.
fn closing_controls(
    blend: &Blend,
    layout: Layout,
    c: &TangentClose,
    t: f64,
) -> Result<Vec<Hom<f64>>, NetError> {
    let no = NetError::Station(StationError::Undecided { t, residual: None });
    if layout == Layout::Chord {
        let feet = station::points_at(blend, c.at(t)).ok_or(no)?;
        return Ok(feet.map(|f| hom(f, 1.0)).to_vec());
    }
    // no conic between feet held from the edge closes ([`Blend::narrowing_to`])
    if blend.size().from_edge() {
        return Err(no);
    }
    let f = station::feet_at(blend, t, c.at(t)).ok_or(no)?;
    let [c1, c2] = f.centres;
    let [r1, _] = f.radii;
    let feet = Feet {
        f: f.p,
        c: (c1 + c2) * 0.5,
        r: r1,
        m: f.m,
        vanishes: blend.vanishes(),
        circle: closing_circle(blend, c, t),
    };
    controls(layout, &feet, Vec3::new(0.0, 0.0, 0.0)).ok_or(no)
}

/// The span end at `t` on the closing piece `c`: its sections' control points, their
/// derivatives along the piece from the feet as series in `t` ([`closing_controls_over`] at
/// the point), at every knot of the piece, its end at the tangent point included. The pin's
/// net takes every knot's derivative so, from its station's series (`gn_solve_station_with`
/// to sigma order 1, `fillet_section/section.rs` `build`); a closing piece's sections are its
/// feet's, so its series is theirs (row PF5223: differences along the piece were out by its
/// curvature, 8e-6 on 14283's last span, which the net's certificate cannot halve beside the
/// end).
fn closing_knot(blend: &Blend, layout: Layout, c: &TangentClose, t: f64) -> Result<Knot, NetError> {
    let no = NetError::Station(StationError::Undecided { t, residual: None });
    let q = closing_controls(blend, layout, c, t)?;
    let series = closing_controls_over(blend, layout, c, Ivl::from(t), Vec3::new(0.0, 0.0, 0.0))
        .ok_or(no)?;
    let dq: Vec<Hom<f64>> = series.iter().map(|h| h.map(|x| x.at(1).mid())).collect();
    if dq.len() != q.len() || !dq.iter().flatten().all(|x| x.is_finite()) {
        return Err(no);
    }
    let [a, b] = c.at(t);
    Ok(Knot {
        t,
        x: [a.x, a.y, b.x, b.y],
        q,
        after: Side { dq, exact: None },
        before: None,
        q_below: None,
    })
}

/// The largest distance at the sampled points between the net's span `a..b` on the
/// closing piece `c` and the piece's own sections there.
fn closing_sampled(blend: &Blend, layout: Layout, c: &TangentClose, a: &Knot, b: &Knot) -> f64 {
    let co = coefs(a, b);
    let mut most = 0.0_f64;
    for &s in &SAMPLE_U {
        let t = a.t + s * (b.t - a.t);
        let Ok(own) = closing_controls(blend, layout, c, t) else {
            return f64::INFINITY;
        };
        let row = net_row(&co, s);
        for &tau in &SAMPLE_V {
            match (
                eval_layout(layout, &own, tau),
                eval_layout(layout, &row, tau),
            ) {
                (Some(p), Some(q)) => most = most.max((p - q).length()),
                _ => return f64::INFINITY,
            }
        }
    }
    if most.is_nan() { f64::INFINITY } else { most }
}

// ------------------------------------------------------------------- the net

/// A walled net's plane foot as its fit gave it ([`BlendNet::walled_foot`]): what the build
/// hands its rails, not part of the net's value. A net read back has none, and equals the
/// net it was stored from.
#[derive(Debug, Clone)]
struct Foot(Option<std::sync::Arc<NurbsCurve<3>>>);

impl PartialEq for Foot {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

/// A blend's net over a run of spine parameters, with its spans' certificates (module
/// docs).
#[derive(Debug, Clone, PartialEq)]
pub struct BlendNet {
    blend: Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    spans: Vec<SpanBound>,
    /// The rail joints the net crosses, in order ([`Blend::to_nurbs_across`]).
    joints: Vec<NetJoint>,
    /// Whether its spans were certified or sampled ([`Blend::to_nurbs_sampled`]).
    how: How,
    /// How the net's `u` runs along the spine.
    leader: Leader,
    net: NurbsSurface<3>,
    /// What the net owes: [`Owed::PinRetry`] where a walled net's plane foot took the pin's
    /// retry (RD80, [`Blend::to_nurbs_walled`]), or where under the sampled fit a walled net
    /// was refused and the Hermite net built instead (the pin's traced build, RD81);
    /// `None` otherwise.
    owed: Option<Owed>,
    /// A walled net's plane foot as its fit gave it ([`BlendNet::walled_foot`]).
    foot: Foot,
    /// The coarse net its faces read, where [`BlendNet::coarsened`] merged spans (row PF2287).
    coarse: Option<coarse::Coarse>,
    /// The reserve [`BlendNet::coarsened`] was asked to leave, where it was asked.
    reserve: Option<f64>,
}

/// A decided span as the net stores it: its run, its rows of control points along `u` (the
/// net's degree plus one, four on the Hermite net; the last the next span's first) and its
/// certificate.
#[derive(Clone)]
struct Laid {
    t: [f64; 2],
    rows: Vec<Vec<Hom<f64>>>,
    proof: SpanProof,
}

impl Laid {
    fn of(lo: &Knot, hi: &Knot, proof: SpanProof) -> Self {
        Self {
            t: [lo.t, hi.t],
            rows: Vec::from(coefs(lo, hi)),
            proof,
        }
    }
}

/// A span of a net being built.
enum Piece {
    /// Kept as an earlier net stored it.
    Kept(Laid),
    /// To decide.
    Open(Box<Open>),
}

/// A span to decide: its ends and its bisections so far.
struct Open {
    lo: Knot,
    hi: Knot,
    depth: usize,
    stall: Stall,
    /// The creases of a wall the foot jumps over here, by the foot's unknown and the knot: no cut
    /// there helps ([`crease_cut`]), in this span or in a part of it.
    jumped: Vec<(usize, f64)>,
}

/// Of a net that samples its spans, a span's parent's estimate (none for a span not halved from
/// another) and how many halvings in a row, its own included once estimated, left an estimate
/// above half the parent's (the pin's `stalled` count, `sampled_span_error`'s refinement; row
/// PF3494).
#[derive(Debug, Clone, Copy, Default)]
struct Stall {
    parent: Option<f64>,
    run: u32,
}

impl Stall {
    /// The count after this span's estimate `e`: one more where both estimates are finite and
    /// `e` is above half the parent's, else none.
    fn after(self, e: f64) -> u32 {
        match self.parent {
            Some(p) if p.is_finite() && e.is_finite() && e > 0.5 * p => self.run + 1,
            _ => 0,
        }
    }
}

impl Open {
    /// The spans between neighbouring `knots`, not yet cut.
    fn between(knots: &[Knot]) -> impl Iterator<Item = Piece> + '_ {
        knots.windows(2).filter_map(|w| match w {
            [lo, hi] => Some(Piece::Open(Box::new(Self {
                lo: lo.clone(),
                hi: hi.clone(),
                depth: 0,
                stall: Stall::default(),
                jumped: Vec::new(),
            }))),
            _ => None,
        })
    }
}

impl Blend {
    /// The blend's surface over `along` (spine parameters) as one rational NURBS surface,
    /// `u` the spine parameter and `v` the section's on `[0, 1]`, each span certified
    /// within its `fit`'s allowance (`tolerance` for [`NetFit::Exact`]) or
    /// [`SpanProof::Unproven`] by name (module docs). The budget is
    /// charged one unit per span certificate tried; spans past it are unproven. A chamfer
    /// held along its sections ([`Blend::held_along`]) has no certified net: its net is the
    /// sampled fit of [`Blend::to_nurbs_sampled`], every span unproven, whoever asks (row
    /// `PF5550`).
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] for a run not finite or with no width, a tolerance not
    /// finite and positive, or a fit bound not finite or below the tolerance;
    /// [`NetError::ContactNeedsExact`] for a Gⁿ section with a fit other than exact; [`NetError::Station`] or [`NetError::Section`] where a span end
    /// has none; [`NetError::Net`] on overflow; [`NetError::Stopped`].
    pub fn to_nurbs(
        &self,
        along: Extent1d,
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendNet, NetError> {
        self.nurbs(
            along,
            &[],
            tolerance,
            fit,
            budget,
            stop,
            self.certified(),
            false,
        )
    }

    /// How a certified net of this blend is built: [`How::Certified`], but the sampled fit
    /// for a chamfer held along its sections ([`Blend::held_along`], row `PF5550`), whose
    /// station series holds the feet's lengths still along the spine, so its span
    /// certificates bound another surface (the toilet rim's round link: rows 1.0e-5 off
    /// the round under a claimed 7.6e-7).
    fn certified(&self) -> How {
        if self.held_along() {
            How::Sampled
        } else {
            How::Certified
        }
    }

    /// [`Blend::to_nurbs_across`] by the pin's sampled fit (`blend::fillet_solver`, its
    /// fitted face): each span's ends solved in `f64`, its sample points' distance from
    /// the exact sections checked against the allowance and the span halved while over,
    /// no certificate tried. Every span is [`SpanProof::Unproven`] with
    /// [`Undecided::Sampled`] and its sampled distance; the caller records the face as
    /// sampled (`Owed::TraceAtSeam`, research 80 `SE1j`). At a rail joint the two regions
    /// share the midpoint of their rows ([`share_joint_row`], row `PF2585`), and a knot of
    /// the spine that would leave an inner pole beside a joint is not a span end
    /// ([`drop_pole_cuts`], row `PF2584`).
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs_across`].
    pub fn to_nurbs_sampled(
        &self,
        along: Extent1d,
        joints: &[NetJoint],
        stations: &[f64],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendNet, NetError> {
        self.nurbs_across(
            along,
            joints,
            stations,
            tolerance,
            fit,
            budget,
            stop,
            How::Sampled,
            false,
        )
    }

    /// [`Blend::to_nurbs_across`] under [`Proofs::Defer`] (research 99 §9.1a option (b),
    /// ruled 12-09 from PF2492's measurement; row PF2482): the exact nets of
    /// [`Blend::to_nurbs`] (a round of the revolution class, a walled round) as under
    /// [`Proofs::Prove`], else the pin's sampled fit of [`Blend::to_nurbs_sampled`] (the pin's
    /// `sampled_span_error` with "Certify geometry" off), each span [`SpanProof::Unproven`]
    /// with [`Undecided::Deferred`] and its estimate: the pin's `SAMPLED_SAFETY` (2) times
    /// its largest sampled distance (row PF3494). The net's knots differ from the certified
    /// net's (another refinement rule), each span's estimate within the allowance; the caller
    /// records the face's bounds as deferred (`Owed::BlendNet`, [`BlendNet::deferred`]).
    ///
    /// [`Proofs::Defer`]: scx_num::Proofs::Defer
    /// [`Proofs::Prove`]: scx_num::Proofs::Prove
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs_across`], and [`NetError::Stalled`] where a span's halvings
    /// stop converging, as the pin's refinement refuses (`MAX_STALLED_HALVINGS`).
    pub fn to_nurbs_deferred(
        &self,
        along: Extent1d,
        joints: &[NetJoint],
        stations: &[f64],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendNet, NetError> {
        self.nurbs_across(
            along,
            joints,
            stations,
            tolerance,
            fit,
            budget,
            stop,
            How::Deferred,
            false,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn nurbs(
        &self,
        along: Extent1d,
        stations: &[f64],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
        how: How,
        paid: bool,
    ) -> Result<BlendNet, NetError> {
        check(self, along, tolerance, fit)?;
        // a round of the revolution class has its exact net (ruled 12-06, "exact rational
        // rounds, amended"), decided from the definition and the run before anything is
        // built; the sampled fit and the other fits keep the Hermite net
        if how != How::Sampled
            && fit == NetFit::Exact
            && let Some(net) = self.to_nurbs_revolved(along, tolerance)?
        {
            return Ok(net);
        }
        // a round between a plane and a wall extruded from its profile has its walled net
        // (row PF2149), decided from the definition and the run in the same way. The pin
        // builds it whatever "Certify geometry" says (`wall_and_plane_round`, row PF4609),
        // so the sampled fit takes it too; there a walled net refused (its fit or a span not
        // proved) is the pin's own fallback, the traced (Hermite) net, owing the retry (RD81)
        if fit == NetFit::Exact {
            match self.to_nurbs_walled(along, tolerance, budget, stop) {
                Ok(Some(net)) => return Ok(net),
                Ok(None) => {}
                Err(e) if how == How::Sampled && walled_falls_back(&e) => {
                    let mut net = self
                        .nurbs_hermite(along, stations, tolerance, fit, budget, stop, how, paid)?;
                    net.owed = Some(Owed::PinRetry);
                    return Ok(net);
                }
                Err(e) => return Err(e),
            }
        }
        self.nurbs_hermite(along, stations, tolerance, fit, budget, stop, how, paid)
    }

    /// [`Blend::nurbs`]'s Hermite net: every round but a revolved or walled one.
    #[allow(clippy::too_many_arguments)]
    fn nurbs_hermite(
        &self,
        along: Extent1d,
        stations: &[f64],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
        how: How,
        paid: bool,
    ) -> Result<BlendNet, NetError> {
        if let Section::Smooth { order, .. } = self.section()
            && fit != NetFit::Exact
        {
            return Err(NetError::ContactNeedsExact { fit, order });
        }
        let mut memo = SectionMemo::new();
        let mut cuts = cuts(self.spine(), along);
        if how.samples() {
            one_break(self.spine(), &mut cuts, tolerance);
        }
        let (cuts, held) = stationed(self.spine(), cuts, stations, tolerance);
        let mut layout = self.layout();
        if layout == Layout::Arc && wide_angle(self, &cuts) {
            layout = Layout::TwoArcs;
        }
        let mut knots = cuts
            .iter()
            .map(|&t| knot(self, layout, t, &mut memo, how, stop))
            .collect::<Result<Vec<_>, _>>()?;
        end_row(&mut knots);
        drop_end_slivers(self.spine(), &mut knots, [true, true], how);
        if how == How::Certified
            && let Some(t) = end_sliver(self.spine(), &knots, [true, true])
        {
            return Err(NetError::EndSliver { t });
        }
        meet_at_ends(&mut knots, tolerance, [true, true]);
        let pieces = Open::between(&knots).collect();
        finish(
            self,
            along,
            tolerance,
            fit,
            layout,
            (pieces, &held),
            budget,
            stop,
            &mut memo,
            how,
            paid,
        )
    }
}

impl Blend {
    /// The net's form down `v` before the wide-angle test.
    fn layout(&self) -> Layout {
        match self.section() {
            Section::Chord => Layout::Chord,
            Section::Circle => Layout::Arc,
            Section::Conic(rho) => Layout::Conic {
                k: rho.get() / (1.0 - rho.get()),
                apart: self.size().from_edge()
                    || matches!(self.size(), Size::Offsets([a, b]) if a != b),
            },
            Section::Smooth { order, fullness } => {
                let order = super::section::order_of(order);
                Layout::Smooth {
                    order,
                    degree: super::section::crossing_of(fullness).degree(order),
                }
            }
        }
    }

    /// Whether a net asked for exact stations at the spine parameters `a` and `b` holds one
    /// row for both: they are too near each other for a span between.
    #[must_use]
    pub fn is_one_station(&self, a: f64, b: f64, tolerance: f64) -> bool {
        one_station(self.spine(), a, b, tolerance)
    }

    /// [`Blend::to_nurbs`] across the rail joints `joints` its trace crossed ([`RailJoint`]):
    /// between two joints the net is the blend with each crossed support cut to the piece
    /// its stations there lie on (the piece continued past the line by its polynomial, as
    /// the rails are), so no span meets a line. At a joint the net is `C0`: the span after
    /// it starts at the span before it's last control row, which its certificate compares
    /// with its own exact section there, so the gap is held. Each span with an end within
    /// the joint's `P.t` also owes the distance between any two sections of stations
    /// across the line, on either piece or between them: the homogeneous control points of
    /// every such section are enclosed from the feet in the joint's proved box (the crossed
    /// support read through the hull of its pieces' jets), and with `dX`, `dw` their widths,
    /// `R` their reach from the box's centre and `w~` their least weight, two sections are
    /// within `(max dX_j + R max dw_j) / w~` (step 5's bound). Joints outside the run are
    /// not read; with none inside it this is [`Blend::to_nurbs`]. A chamfer held along its
    /// sections ([`Blend::held_along`]) is sampled here as there (row `PF5550`).
    ///
    /// [`RailJoint`]: super::RailJoint
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs`], and [`NetError::Joint`] where a joint's `P.t` meets
    /// the run's end, a support is not cut at a joint's line, the sections across a joint
    /// are not enclosed, or a knot of the spine beside a joint leaves a sliver span.
    pub fn to_nurbs_across(
        &self,
        along: Extent1d,
        joints: &[NetJoint],
        stations: &[f64],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<BlendNet, NetError> {
        self.nurbs_across(
            along,
            joints,
            stations,
            tolerance,
            fit,
            budget,
            stop,
            self.certified(),
            false,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn nurbs_across(
        &self,
        along: Extent1d,
        joints: &[NetJoint],
        stations: &[f64],
        tolerance: f64,
        fit: NetFit,
        budget: &mut Budget,
        stop: &Stop,
        how: How,
        paid: bool,
    ) -> Result<BlendNet, NetError> {
        let Some(at) = JointsAt::of(along, joints)? else {
            return self.nurbs(along, stations, tolerance, fit, budget, stop, how, paid);
        };
        check(self, along, tolerance, fit)?;
        if let Section::Smooth { order, .. } = self.section()
            && fit != NetFit::Exact
        {
            return Err(NetError::ContactNeedsExact { fit, order });
        }
        let regions = at.regions(self, along, None)?;
        let mut memo = SectionMemo::new();
        let mut layout = self.layout();
        if layout == Layout::Arc
            && regions
                .iter()
                .any(|(b, r)| wide_angle(b, &cuts(b.spine(), *r)))
        {
            layout = Layout::TwoArcs;
        }
        // a sampled net proves nothing across a joint: its spans owe no spread
        let owed = match how {
            How::Certified => joints_owed(self, layout, at.all(), along, None)?,
            How::Sampled | How::Deferred => Vec::new(),
        };
        let mut held = Vec::new();
        let mut laid: Vec<Vec<Knot>> = regions
            .iter()
            .map(|(b, run)| {
                let mut cuts = cuts(b.spine(), *run);
                if how.samples() {
                    one_break(b.spine(), &mut cuts, tolerance);
                }
                let (cuts, h) = stationed(b.spine(), cuts, stations, tolerance);
                held.extend(h);
                cuts.iter()
                    .map(|&t| knot(b, layout, t, &mut memo, how, stop))
                    .collect::<Result<Vec<_>, _>>()
                    .map(|mut knots| {
                        end_row(&mut knots);
                        knots
                    })
            })
            .collect::<Result<_, _>>()?;
        for k in 1..laid.len() {
            let (below, above) = laid.split_at_mut(k);
            if let (Some(last), Some(first)) = (
                below.last_mut().and_then(|r| r.last_mut()),
                above.first_mut().and_then(|r| r.first_mut()),
            ) {
                share_joint_row(last, first, how);
            }
        }
        if how.samples() {
            let n = laid.len();
            for (k, knots) in laid.iter_mut().enumerate() {
                drop_pole_cuts(self.spine(), knots, [k > 0, k + 1 < n]);
            }
        }
        if how == How::Certified {
            let n = laid.len();
            for (k, knots) in laid.iter().enumerate() {
                if let Some(t) = joint_sliver(self.spine(), knots, [k > 0, k + 1 < n]) {
                    return Err(NetError::Joint { t });
                }
            }
        }
        let n = laid.len();
        for (k, knots) in laid.iter_mut().enumerate() {
            drop_end_slivers(self.spine(), knots, [k == 0, k + 1 == n], how);
            if how == How::Certified
                && let Some(t) = end_sliver(self.spine(), knots, [k == 0, k + 1 == n])
            {
                return Err(NetError::EndSliver { t });
            }
        }
        // each span with the index of its region
        let mut done: Vec<(usize, Vec<Laid>)> = Vec::new();
        for (k, ((b, run), mut knots)) in regions.iter().zip(laid).enumerate() {
            meet_at_ends(&mut knots, tolerance, [k == 0, k + 1 == regions.len()]);
            let pieces = Open::between(&knots).collect();
            let spans = decide(
                b,
                *run,
                tolerance,
                fit,
                layout,
                (pieces, &held),
                budget,
                stop,
                &mut memo,
                how,
                paid,
            )?;
            done.push((k, spans));
        }
        let tights: Vec<Tight<'_>> = regions
            .iter()
            .map(|(blend, along)| Tight {
                blend,
                layout,
                tolerance,
                fit,
                along: *along,
                how,
                stop,
            })
            .collect();
        let mut spend = Spend::new(budget, stop);
        let mut each: Vec<(usize, Laid)> = Vec::new();
        for ((k, spans), tight) in done.into_iter().zip(&tights) {
            let spans = bend::bent(tight, spans, &[], &mut spend, &mut memo)?;
            each.extend(spans.into_iter().map(|l| (k, l)));
        }
        let done: Vec<Laid> = cut_run_ons(&tights, each, &mut spend, &mut memo)?
            .into_iter()
            .map(|(k, mut span)| {
                if let SpanProof::Certified { bound } = &mut span.proof {
                    *bound = with_owed(*bound, span.t, at.beside(k), &owed);
                }
                span
            })
            .collect();
        build(
            self,
            along,
            tolerance,
            fit,
            layout,
            &done,
            at.all(),
            how,
            FRESH,
        )
    }
}

/// The rail joints a run meets, by where they lie on it.
struct JointsAt {
    /// At the run's start: the run lies above it.
    start: Option<NetJoint>,
    /// Inside the run, in order.
    inside: Vec<NetJoint>,
    /// At the run's end: the run lies below it.
    end: Option<NetJoint>,
}

impl JointsAt {
    /// Those of `joints` on the run `along`; `None` where none is.
    fn of(along: Extent1d, joints: &[NetJoint]) -> Result<Option<Self>, NetError> {
        let (t0, t1) = (along.min(), along.max());
        let mut inside: Vec<NetJoint> = Vec::new();
        // a joint at the run's start or end (a closed rail starting on its support's
        // seam, unrolled: research 80, `BL45f`): the run lies on one side of its line
        let mut at_ends: [Option<NetJoint>; 2] = [None, None];
        for j in joints {
            if j.ts.hi < t0 || j.ts.lo > t1 {
                continue;
            }
            let (starts, ends) = (j.ts.lo <= t0, j.ts.hi >= t1);
            if starts != ends {
                let Some(slot) = at_ends.get_mut(usize::from(ends)) else {
                    return Err(NetError::Joint { t: j.t });
                };
                if slot.is_some() {
                    return Err(NetError::Joint { t: j.t });
                }
                *slot = Some(*j);
                continue;
            }
            if !(j.ts.lo > t0 && j.ts.hi < t1) || inside.last().is_some_and(|p| p.ts.hi >= j.ts.lo)
            {
                return Err(NetError::Joint { t: j.t });
            }
            inside.push(*j);
        }
        let clash = |e: &NetJoint| {
            inside
                .iter()
                .any(|j| j.ts.lo <= e.ts.hi && e.ts.lo <= j.ts.hi)
        };
        if at_ends.iter().flatten().any(clash) {
            let t = at_ends.iter().flatten().map(|j| j.t).next().unwrap_or(t0);
            return Err(NetError::Joint { t });
        }
        let [start, end] = at_ends;
        Ok(
            (start.is_some() || end.is_some() || !inside.is_empty()).then_some(Self {
                start,
                inside,
                end,
            }),
        )
    }

    /// Every joint, in order.
    fn all(&self) -> Vec<NetJoint> {
        self.start
            .iter()
            .chain(&self.inside)
            .chain(&self.end)
            .copied()
            .collect()
    }

    /// The places in [`Self::all`] of the joints bounding region `k`: the one below it and the
    /// one above, where there are.
    fn beside(&self, k: usize) -> core::ops::Range<usize> {
        let above = usize::from(self.start.is_some()) + k;
        let has = k < self.inside.len() || self.end.is_some();
        above.saturating_sub(1)..above + usize::from(has)
    }

    /// For each joint inside the run, the one before it and the one after it on its own line.
    fn on_their_lines(&self) -> Vec<[Option<usize>; 2]> {
        let line = |i: usize| self.inside.get(i).map(|j| j.line);
        let mut order: Vec<usize> = (0..self.inside.len()).collect();
        order.sort_by(|&a, &b| {
            let key = |i| line(i).map(|l| (l.support, l.axis == ParamAxis::V, l.knot + 0.0));
            match (key(a), key(b)) {
                (Some((s, v, x)), Some((t, w, y))) => {
                    (s, v).cmp(&(t, w)).then(x.total_cmp(&y)).then(a.cmp(&b))
                }
                _ => a.cmp(&b),
            }
        });
        let mut out = vec![[None; 2]; self.inside.len()];
        for w in order.windows(2) {
            let &[a, b] = w else { continue };
            if line(a) != line(b) {
                continue;
            }
            if let Some(slot) = out.get_mut(a) {
                slot[1] = Some(b);
            }
            if let Some(slot) = out.get_mut(b) {
                slot[0] = Some(a);
            }
        }
        out
    }

    /// The run `along` cut at the joints inside it, each region with `blend` cut to the side
    /// of each line its stations lie on, so none of its spans meets a joint's line.
    ///
    /// A region's side of a line is read from the nearest joint on that line: the last one
    /// before it (the side the march crossed onto) or, with none before, the first one after
    /// it (the side it crossed from). A rail may cross one line twice, down and back up (a
    /// foot that dips into a cluster of knots and out again, row PF2589): a farther joint on
    /// the same line names the side beyond the nearer one, not the region's.
    ///
    /// The joints cut for are kept from one region to the next, so a region costs its own cuts:
    /// each is paid from `spend` by the size of what it cuts ([`Blend::piece_paid`]).
    fn regions(
        &self,
        blend: &Blend,
        along: Extent1d,
        mut spend: Option<&mut Spend<'_>>,
    ) -> Result<Vec<(Blend, Extent1d)>, NetError> {
        let lines = self.on_their_lines();
        // the run's ends are cut for while no joint inside stands between them and the region
        let first =
            (self.start.as_ref()).and_then(|e| self.inside.iter().position(|j| j.line == e.line));
        let last =
            (self.end.as_ref()).and_then(|e| self.inside.iter().rposition(|j| j.line == e.line));
        // the inside joints nearest the region on their lines: those no other stands before
        let mut near: BTreeSet<usize> = lines
            .iter()
            .enumerate()
            .filter_map(|(i, l)| l[0].is_none().then_some(i))
            .collect();
        let mut out = Vec::with_capacity(self.inside.len() + 1);
        let mut lo = along.min();
        for k in 0..=self.inside.len() {
            if let Some(crossed) = k.checked_sub(1)
                && let Some(&[before, after]) = lines.get(crossed)
            {
                // the joint just crossed hides the one before it on its line, and shows the next
                if let Some(before) = before {
                    near.remove(&before);
                }
                near.extend(after);
            }
            // in the order they are cut (the run's ends first, then the inside ones as they
            // lie), each with whether the region lies above it
            let start = self.start.iter().filter(|_| first.is_none_or(|i| k <= i));
            let end = self.end.iter().filter(|_| last.is_none_or(|i| k > i));
            let inside = near
                .iter()
                .filter_map(|&i| self.inside.get(i).map(|j| (j, i < k)));
            let order = start.map(|j| (j, true)).chain(end.map(|j| (j, false)));
            walk(&mut spend, blend.taken_over())?;
            let mut b = blend.clone();
            for (j, above) in order.chain(inside) {
                walk(&mut spend, 1)?;
                let low = if above { !j.low_below } else { j.low_below };
                let cut = side(&b, j, low, &mut |n| walk(&mut spend, n))?;
                b = cut.ok_or(NetError::Joint { t: j.t })?;
            }
            corrected_read(&b, &mut spend)?;
            let hi = self.inside.get(k).map_or_else(|| along.max(), |j| j.t);
            out.push((b, Extent1d::new(lo, hi).ok_or(NetError::Refused)?));
            lo = hi;
        }
        Ok(out)
    }
}

/// What a span of the run `along` within each of `joints`' `P.t` owes: the joint, and the
/// spread of the sections across it ([`crossing_owed`]).
fn joints_owed(
    blend: &Blend,
    layout: Layout,
    joints: Vec<NetJoint>,
    along: Extent1d,
    mut spend: Option<&mut Spend<'_>>,
) -> Result<Vec<(NetJoint, f64)>, NetError> {
    joints
        .into_iter()
        .map(|j| {
            walk(&mut spend, 1)?;
            crossing_owed(blend, layout, &j, along)
                .map(|o| (j, o))
                .ok_or(NetError::Joint { t: j.t })
        })
        .collect()
}

/// The certified `bound` of the span over `t` with what it owes the joints `beside` its
/// region ([`JointsAt::beside`]), rounded up; `owed` is of every joint, in order.
fn with_owed(
    bound: f64,
    [lo, hi]: [f64; 2],
    beside: core::ops::Range<usize>,
    owed: &[(NetJoint, f64)],
) -> f64 {
    owed.get(beside)
        .unwrap_or_default()
        .iter()
        .filter(|(j, _)| lo <= j.ts.hi && hi >= j.ts.lo)
        .fold(bound, |b, (_, o)| (Ivl::from(b) + Ivl::from(*o)).hi)
}

/// `j` as a net's parts claim it, its box proved again ([`Blend::rail_joint`], from the box's
/// middle) and grown to hold the one just proved. A box that holds the proof's is kept as it
/// is. The supports' cuts at the line are paid from `spend` by their size ([`Blend::pieces_paid`]).
fn joint_proved(
    blend: &Blend,
    j: &NetJoint,
    spend: &mut Option<&mut Spend<'_>>,
) -> Result<NetJoint, NetError> {
    let [a, b, c, d] = j.x.map(Ivl::mid);
    let seed = [Point2::new(a, b), Point2::new(c, d)];
    let no = NetError::Joint { t: j.t };
    let mut ended = None;
    let found = blend.rail_joint_on(j.line, j.t, seed, 1.0, None, &mut |b| {
        let cut = b
            .pieces_paid(j.line, &mut |n| walk(spend, n))
            .and_then(|cut| {
                (cut.iter().flatten()).try_for_each(|b| corrected_read(b, spend))?;
                Ok(cut)
            });
        cut.unwrap_or_else(|e| {
            ended = Some(e);
            None
        })
    });
    if let Some(e) = ended {
        // what ended the cut tells nothing of the joint
        return Err(e);
    }
    let found = found.map_err(|_| no)?.net;
    // the same crossing, from the same side: the two boxes hold a common station
    let meets = |p: Ivl, q: Ivl| p.lo <= q.hi && q.lo <= p.hi;
    let same = found.low_below == j.low_below
        && meets(found.ts, j.ts)
        && found.x.into_iter().zip(j.x).all(|(p, q)| meets(p, q));
    if !same {
        return Err(no);
    }
    let mut x = j.x;
    for (x, f) in x.iter_mut().zip(found.x) {
        *x = x.hull(f);
    }
    Ok(NetJoint {
        ts: j.ts.hull(found.ts),
        x,
        ..*j
    })
}

/// `b` on the `low` side of `j`'s line ([`Blend::piece`]): `b` itself where its support
/// already ends at the line on that side (cut there by an earlier joint on the same line's
/// support), `None` where it lies wholly on the other side. `pay` is asked as by
/// [`Blend::piece_paid`].
fn side<E>(
    b: &Blend,
    j: &NetJoint,
    low: bool,
    pay: &mut dyn FnMut(usize) -> Result<(), E>,
) -> Result<Option<Blend>, E> {
    let Some(Surface::Nurbs(n)) = b
        .supports()
        .get(j.line.support)
        .map(super::Support::surface)
    else {
        return Ok(None);
    };
    let d = n.knot_vector(j.line.axis).domain();
    if n.period(j.line.axis).is_some() {
        // it ends nowhere: the line cuts it wherever it lies (row PF7502)
        return b.piece_paid(j.line, low, pay);
    }
    if j.line.knot >= d.max() {
        pay(b.taken_over())?;
        return Ok(low.then(|| b.clone()));
    }
    if j.line.knot <= d.min() {
        pay(b.taken_over())?;
        return Ok((!low).then(|| b.clone()));
    }
    b.piece_paid(j.line, low, pay)
}

/// The distance between any two sections of stations across `j`'s line (on either piece
/// or between them), rounded up: [`Blend::to_nurbs_across`]'s owed term. `None` where the
/// sections are not enclosed (a Gⁿ section, read only from [`Blend::section_at`], among them).
fn crossing_owed(blend: &Blend, layout: Layout, j: &NetJoint, along: Extent1d) -> Option<f64> {
    let cf = station::crossing_feet(blend, j.line, j.ts, j.x)?;
    let feet = Feet {
        f: cf.f,
        c: cf.c,
        r: cf.r,
        m: cf.m,
        vanishes: blend.vanishes(),
        circle: Circle::of(blend, || crossing_rate(blend, j, along)),
    };
    let o = Vec3::new(cf.f[0].x.mid(), cf.f[0].y.mid(), cf.f[0].z.mid());
    let ctrl = controls(layout, &feet, o)?;
    let width = |x: Ivl| Ivl::from(x.hi) - Ivl::from(x.lo);
    let (mut dx, mut dw, mut reach, mut least) = (
        Ivl::from(0.0),
        Ivl::from(0.0),
        Ivl::from(0.0),
        f64::INFINITY,
    );
    for [x, y, z, w] in ctrl {
        if !(w.lo > 0.0) {
            return None;
        }
        least = least.min(w.lo);
        dx = dx.hull(mag3([width(x), width(y), width(z)]));
        dw = dw.hull(width(w));
        reach = reach.hull(mag3([x / w, y / w, z / w]));
    }
    let owed = ((Ivl::from(dx.hi) + Ivl::from(reach.hi) * Ivl::from(dw.hi)) / Ivl::from(least)).hi;
    owed.is_finite().then_some(owed)
}

/// The centre's tangent `m'` along the spine at every station of the run `along` across `j`'s
/// line, enclosed: on each piece read on past the line, over the crossing's parameters, the feet
/// the root alone in a box that holds all of the crossing's. So a varying ball's touch circles
/// are enclosed there (row PF6639). `None` where a piece's feet are not so proved.
///
/// A knot of the spine may stand among the parameters (an edge's own knot, where the wall swept
/// along it has a knot line): the spine's derivatives are then both its sides', so what the net
/// owes there holds the way its circles jump. Where the run ends on the knot (an edge cut there,
/// row PF6966) its stations read the run's own side alone.
fn crossing_rate(blend: &Blend, j: &NetJoint, along: Extent1d) -> Option<Vec3<Ivl>> {
    let ts = Ivl::new(j.ts.lo.max(along.min()), j.ts.hi.min(along.max()));
    if !(ts.lo <= ts.hi) {
        return None;
    }
    // which side of the spine is read: over an interval every piece it meets is, whichever
    let one = ts.lo < ts.hi || ts.lo <= along.min() || !breaks::at_spine_knot(blend.spine(), ts.lo);
    let spine: &[Approach] = if one {
        &[Approach::Above]
    } else if ts.hi >= along.max() {
        &[Approach::Below]
    } else {
        &[Approach::Below, Approach::Above]
    };
    let on = |spine: Approach, side: Approach| -> Option<Vec3<Ivl>> {
        let mut lines = OFF_LINES;
        let axis = match j.line.axis {
            ParamAxis::U => 0,
            ParamAxis::V => 1,
        };
        *lines.get_mut(j.line.support)?.get_mut(axis)? = Some((side, j.line.knot));
        let near = j.x.map(Ivl::mid);
        let x = station::point_root_on(blend, ts.mid(), spine, near, lines)?;
        let ov = station::over_met_on(blend, ts, spine, x, lines).ok()?;
        if !interval_box::within(&j.x, &ov.region) {
            return None;
        }
        let sol = station_solved_on(blend, ts, spine, x, lines, &ov, 2)?;
        Some(sol.feet.c.map(|c| c.at(1)))
    };
    let mut d: Option<Vec3<Ivl>> = None;
    for &s in spine {
        for side in [Approach::Below, Approach::Above] {
            let r = on(s, side)?;
            d = Some(d.map_or(r, |d| {
                Vec3::new(d.x.hull(r.x), d.y.hull(r.y), d.z.hull(r.z))
            }));
        }
    }
    let d = d?;
    [d.x, d.y, d.z].iter().all(|c| c.is_finite()).then_some(d)
}

/// What every fit of a blend to its two supports asks first: that it has two, and
/// [`run_holds`].
fn check(blend: &Blend, along: Extent1d, tolerance: f64, fit: NetFit) -> Result<(), NetError> {
    two_sided(blend)?;
    run_holds(along, tolerance, fit)
}

/// Refuses a round held on an edge, whose net is made elsewhere ([`BlendNet::from_hold_line`]).
const fn two_sided(blend: &Blend) -> Result<(), NetError> {
    if blend.two_sided() {
        Ok(())
    } else {
        Err(NetError::HeldOnEdge)
    }
}

fn run_holds(along: Extent1d, tolerance: f64, fit: NetFit) -> Result<(), NetError> {
    let ok = fit.valid(tolerance)
        && along.min().is_finite()
        && along.max().is_finite()
        && along.min() < along.max()
        && tolerance.is_finite()
        && tolerance > 0.0;
    if ok { Ok(()) } else { Err(NetError::Refused) }
}

/// The first span ends: the run's ends, the spine's breaks inside it (a NURBS spine's knots,
/// a joined spine's joints) and the spine's own ends where the run goes on past them.
///
/// The end piece's polynomial is the spine past its domain, so no proof needs the last two.
/// They are where the round leaves its own edge and other faces start to trim it, and what
/// reads the net halves its spans: a whole span from end to end would put the trimmed ends in
/// every halving of the plain middle.
fn cuts(spine: &Spine, along: Extent1d) -> Vec<f64> {
    let (t0, t1) = (along.min(), along.max());
    let mut out = vec![t0];
    out.extend(breaks::net_breaks(spine, t0, t1));
    out.push(t1);
    out
}

/// `cuts` (the run's ends first and last, in order) with each break inside the run that stands on
/// the one before it left out ([`breaks::one_break`]): an edge cut from a curve ends a rounding
/// off a knot of that curve, and the row pair there bounds a span no control point could shape
/// (row `PF1992`: a slit torus's rim, knots 8.2e-9 and 1.8e-14 apart, on which two chamfers' cut
/// was not certified). Only where the net is sampled: a certified span may not hold a knot of
/// the spine. A break beside the run's own end is [`drop_end_slivers`]'.
fn one_break(spine: &Spine, cuts: &mut Vec<f64>, tolerance: f64) {
    let (Some(&start), Some(&end)) = (cuts.first(), cuts.last()) else {
        return;
    };
    cuts.dedup_by(|t, kept| {
        *t != end && *kept != start && breaks::one_break(spine, *kept, *t, tolerance)
    });
}

/// The shortest span, per unit of the spine parameter ([`Spine::unit`]) and `|t|`, a station may leave
/// beside a cut ([`stationed`]): the cube root of the unit roundoff, where the rounding of a
/// span's coordinates, carried into its second derivative over the span's width squared,
/// balances the truncation of the station's own solve (as a central difference's step).
const SHORT_SPAN: f64 = 6.055_454_452_393_343e-6;

/// Whether a net's rows at the spine parameters `a` and `b` are one row (see [`stationed`]).
///
/// The parameters alone do not say so on a NURBS spine (row `PF7499`): its unit is an average
/// and `|t|` moves with the knots' origin, so on uneven or shifted knots a share of them may
/// run millimetres. There the points must be near too: within what the parameter test takes on
/// even knots over `[0, 1]`, a unit and a `|t|` of one each ([`Spine::even_end_run`]). That is a
/// share of the whole control polygon, so on a long spine a station farther from a cut than
/// `tolerance` can still be taken for it; and the first test is still the parameters', so on
/// uneven or shifted knots which stations reach the second differs from curve to curve.
fn one_station(spine: &Spine, a: f64, b: f64, tolerance: f64) -> bool {
    one_station_by(spine, None, a, b, tolerance)
}

/// [`one_station`] by the spine's `scales` where the caller has read them: each is a walk of its
/// control polygon ([`Spine::scales`]).
fn one_station_by(spine: &Spine, scales: Option<Scales>, a: f64, b: f64, tolerance: f64) -> bool {
    let apart = || (spine.point(a) - spine.point(b)).length();
    let unit = || scales.map_or_else(|| spine.unit(), |s| s.unit);
    let run = || scales.map_or_else(|| spine.even_end_run(), |s| s.even_end_run);
    let short = || (b - a).abs() <= SHORT_SPAN * (unit() + b.abs().max(a.abs()));
    a == b
        || short() && run().is_none_or(|l| apart() <= 2.0 * SHORT_SPAN * l)
        || apart() <= tolerance
}

/// The first span ends `cuts` (in order, the run's ends first and last) with each of
/// `stations` strictly inside the run that is not one already: there the net's row is the
/// exact station's, its feet and its derivatives, as at the run's own ends. A caller asks
/// for one where another face meets this one at a point it must hold exactly, as the pin's
/// net holds its stations at a fillet's ends (row PF2811: two rounds whose rails cross on the
/// shared support at a turned joint, the vertex of their mitre on both nets; between knots
/// a sampled net's row stands up to its allowance off the rail, and the mitre meeting the
/// support tangentially there moves by about `sqrt(2 r delta)`).
///
/// A station whose spine point lies within `tolerance` of a cut's (or of a station already
/// taken) is that cut: the cut's row is an exact station too, and two rows a hair apart
/// would be a sliver span no control point could shape (row PF2811: a crossing solved to
/// 4.699912998905144 beside the trace's own end knot at 4.699912998905141 left a span of
/// 3e-15 whose normal stood 0.05 off the support's, and the mitre's march declined). So is
/// one within [`SHORT_SPAN`] of a cut in the spine parameter, and near it on the spine
/// ([`one_station`]): on a span that short, the
/// rounding of its rows' coordinates fills the rail's second derivative, which the turn's
/// section mitre solves on (row PF2811: near-tangent joins put the crossing `8.9e-8` and
/// `5.8e-7` past the edge's end, `4e-5` and `9.3e-5` along the spine, and the section's
/// meeting never settled within its `1e-12` of the size).
///
/// With the cuts, each station's row: its own where it was inserted, else the cut it is.
/// [`collapse_pole_spans`] holds those rows as it holds the run's ends.
fn stationed(
    spine: &Spine,
    mut cuts: Vec<f64>,
    stations: &[f64],
    tolerance: f64,
) -> (Vec<f64>, Vec<f64>) {
    let mut held = Vec::new();
    let (Some(&t0), Some(&t1)) = (cuts.first(), cuts.last()) else {
        return (cuts, held);
    };
    for &t in stations {
        if !(t > t0 && t < t1) {
            continue;
        }
        let at = cuts.partition_point(|&c| c < t);
        let near = |i: usize| {
            cuts.get(i)
                .is_some_and(|&c| one_station(spine, c, t, tolerance))
        };
        if let Some(i) = [Some(at), at.checked_sub(1)]
            .into_iter()
            .flatten()
            .find(|&i| near(i))
        {
            held.extend(cuts.get(i).copied());
        } else {
            cuts.insert(at, t);
            held.push(t);
        }
    }
    (cuts, held)
}

/// Whether a circle's arc passes 120° at a first span end or middle. A rolling ball of
/// varying radius's touch circles always take two arcs (row `PF1092`): the pieces of its law
/// meet on one touch circle, each net's row of it on one parameter, whichever piece's arcs
/// widen (toward a zero end its arc runs past 120°).
fn wide_angle(blend: &Blend, cuts: &[f64]) -> bool {
    if blend.touches() {
        return true;
    }
    let mids = cuts.windows(2).filter_map(|w| match w {
        [a, b] => Some(0.5 * (a + b)),
        _ => None,
    });
    cuts.iter().copied().chain(mids).any(|t| {
        station::solve(blend, t).is_ok_and(|s| {
            let f = station_feet(blend, &s.near(), Approach::Above);
            if f.vanishes {
                let [m1, m2] = f.m;
                return (m1 + m2).length() / 2.0 < WIDE;
            }
            let [f1, f2] = f.f;
            let m = (f1 - f.c) + (f2 - f.c);
            sqrt(m.dot(m)) / (2.0 * f.r) < WIDE
        })
    })
}

/// Every piece decided (bisected where over the tolerance), then the net built.
#[allow(clippy::too_many_arguments)]
fn finish(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    pieces: (Vec<Piece>, &[f64]),
    budget: &mut Budget,
    stop: &Stop,
    memo: &mut SectionMemo,
    how: How,
    paid: bool,
) -> Result<BlendNet, NetError> {
    let done = decide(
        blend, along, tolerance, fit, layout, pieces, budget, stop, memo, how, paid,
    )?;
    let tight = Tight {
        blend,
        layout,
        tolerance,
        fit,
        along,
        how,
        stop,
    };
    let mut spend = Spend::new(budget, stop);
    let done = bend::bent(&tight, done, &[], &mut spend, memo)?;
    let done = cut_run_on(tight, done, &mut spend, memo)?;
    build(
        blend,
        along,
        tolerance,
        fit,
        layout,
        &done,
        Vec::new(),
        how,
        FRESH,
    )
}

/// Every piece decided, bisected where over the tolerance: the spans in order, their inner
/// pole spans merged ([`collapse_pole_spans`]) but at the requested stations' rows `held`. Where the
/// budget runs out the spans left stay unproven, or, `paid`, the march ends there: a sampled one
/// is halved on for nothing otherwise.
#[allow(clippy::too_many_arguments)]
fn decide(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    (pieces, held): (Vec<Piece>, &[f64]),
    budget: &mut Budget,
    stop: &Stop,
    memo: &mut SectionMemo,
    how: How,
    paid: bool,
) -> Result<Vec<Laid>, NetError> {
    let mut stack: Vec<Piece> = pieces.into_iter().rev().collect();
    let mut done: Vec<Laid> = Vec::new();
    // each laid span's end knots, where this decision laid it (`None`: kept as stored)
    let mut ends: Vec<Option<(Knot, Knot)>> = Vec::new();
    let mut out_of_budget = false;
    while let Some(p) = stack.pop() {
        stop.check()?;
        let p = match p {
            Piece::Kept(span) => {
                done.push(span);
                ends.push(None);
                continue;
            }
            Piece::Open(p) => p,
        };
        let allow = fit.allowance(tolerance, along, p.lo.t, p.hi.t);
        if !out_of_budget && let Err(e) = budget.charge(1) {
            if paid {
                return Err(NetError::Exhausted(e));
            }
            out_of_budget = true;
        }
        if how.samples() {
            // the pin's sampled fit: a span is kept where its sample points are within
            // the allowance, else halved. Under Proofs::Defer ("Certify geometry" off, the
            // pin's `sampled_span_error`; row PF3494) the estimate is SAMPLED_SAFETY times the
            // largest sampled distance, and a span still over after MAX_STALLED_HALVINGS
            // halvings in a row that each fell by less than half is refused, as the pin's
            // refinement refuses (`NotConverged`). Not a retry: the pin's adaptive
            // subdivision by a stated estimate.
            let s = estimate(blend, layout, &p.lo, &p.hi, memo, how, stop)?;
            let run = p.stall.after(s);
            if how == How::Deferred && !(s <= allow) && run >= MAX_STALLED_HALVINGS {
                return Err(NetError::Stalled {
                    t: [p.lo.t, p.hi.t],
                    estimate: s,
                });
            }
            let over = !(s <= allow);
            // this span is in neither list, and a cut makes one more of it
            let room = done.len() + stack.len() + 1 < MAX_SPANS;
            // A span over its allowance is halved, and one whose halving brought it little nearer
            // is cut where a foot passes a crease of its wall. Halving takes a smooth stretch
            // down by the fourth power of its length, to a sixteenth; one across a jump of the
            // sections' rate by its length alone, to a half; one over the tip of a wall hardly
            // wider than its ball not at all until a span end stands on the tip. A crease with
            // none of these, a quadrant line of a circle's NURBS wall, needs no cut.
            let slow = p.stall.parent.is_some_and(|before| !(s <= 0.25 * before));
            let mut jumped = p.jumped.clone();
            let crease = if over && room && slow {
                crease_cut(blend, layout, &p, tolerance, &mut jumped, memo, how, stop)?
            } else {
                None
            };
            // The pin halves on while that brings the span nearer, whatever its depth: so does
            // this past MAX_DEPTH, while no MAX_STALLED_HALVINGS halvings in a row each left
            // more than half the distance (row PF7425: a round's start was one halving short)
            let nearer = room && s.is_finite() && run < MAX_STALLED_HALVINGS;
            let stall = match &crease {
                Some(_) => Stall::default(),
                None => Stall {
                    parent: Some(s),
                    run,
                },
            };
            // Within its allowance, a contact line may still go to the other side of the plane it
            // leaves (row PF13965): the span is halved there too.
            let turned = if over || !room || p.depth >= MAX_DEPTH {
                false
            } else {
                match side::dips(blend, layout, &p.lo, &p.hi, memo, how, budget) {
                    Ok(turned) => turned,
                    Err(e) if paid => return Err(NetError::Exhausted(e)),
                    Err(_) => {
                        out_of_budget = true;
                        false
                    }
                }
            };
            if (turned || (over && (crease.is_some() || p.depth < MAX_DEPTH || nearer)))
                && bisect(
                    blend,
                    layout,
                    (p.lo.clone(), p.hi.clone()),
                    crease,
                    (p.depth, stall, jumped),
                    &mut stack,
                    memo,
                    how,
                    stop,
                )?
                .is_ok()
            {
                continue;
            }
            // kept over its allowance: its gap is read again, closely, for the face to state
            // ([`BlendNet::is_over_tolerance`])
            let s = if s <= allow {
                s
            } else {
                s.max(kept_gap(blend, layout, &p.lo, &p.hi, memo, how, stop)?)
            };
            done.push(Laid::of(
                &p.lo,
                &p.hi,
                SpanProof::Unproven {
                    sampled: s,
                    why: how.unproven(),
                },
            ));
            ends.push(Some((p.lo, p.hi)));
            continue;
        }
        let cert = if out_of_budget {
            Cert::Failed(Undecided::Budget)
        } else {
            let rows = coefs(&p.lo, &p.hi);
            certify(blend, layout, &p.lo, &p.hi, &rows, allow, memo)
        };
        let split = |why: Undecided, sampled: f64| -> bool {
            p.depth < MAX_DEPTH && why != Undecided::Budget && !(sampled <= allow)
        };
        let proof = match cert {
            Cert::Within(bound) => SpanProof::Certified { bound },
            Cert::Refine { bound, ratio } => {
                // Extra subdivision is optional. At the floor, or without
                // an interior station, the proved span is still valid.
                if p.depth < MAX_DEPTH
                    && divide(
                        blend,
                        layout,
                        &p.lo,
                        &p.hi,
                        parts_for(ratio, p.depth),
                        p.depth,
                        &mut stack,
                        memo,
                        stop,
                    )?
                    .is_some()
                {
                    continue;
                }
                SpanProof::Certified { bound }
            }
            Cert::Over(_) if p.depth >= MAX_DEPTH => SpanProof::Unproven {
                sampled: sampled(blend, layout, &p.lo, &p.hi, memo, how, stop)?,
                why: Undecided::Floor,
            },
            Cert::Over(bound) => {
                let parts = parts_for(bound / allow, p.depth);
                let cut = parts > 2
                    && divide(
                        blend, layout, &p.lo, &p.hi, parts, p.depth, &mut stack, memo, stop,
                    )?
                    .is_some();
                let left = if cut {
                    None
                } else {
                    bisect(
                        blend,
                        layout,
                        (p.lo.clone(), p.hi.clone()),
                        None,
                        (p.depth, Stall::default(), Vec::new()),
                        &mut stack,
                        memo,
                        how,
                        stop,
                    )?
                    .err()
                    .flatten()
                };
                left.unwrap_or(SpanProof::Certified { bound: f64::NAN })
            }
            Cert::Apart => {
                return Err(NetError::EnclosuresApart {
                    t: [p.lo.t, p.hi.t],
                });
            }
            Cert::Failed(why) => {
                let s = sampled(blend, layout, &p.lo, &p.hi, memo, how, stop)?;
                if split(why, s) {
                    match bisect(
                        blend,
                        layout,
                        (p.lo.clone(), p.hi.clone()),
                        None,
                        (p.depth, Stall::default(), Vec::new()),
                        &mut stack,
                        memo,
                        how,
                        stop,
                    )? {
                        Ok(()) => SpanProof::Certified { bound: f64::NAN },
                        Err(_) => SpanProof::Unproven { sampled: s, why },
                    }
                } else {
                    SpanProof::Unproven { sampled: s, why }
                }
            }
        };
        // A NaN certified bound marks a piece bisected (its halves are on the stack).
        if matches!(proof, SpanProof::Certified { bound } if bound.is_nan()) {
            continue;
        }
        done.push(Laid::of(&p.lo, &p.hi, proof));
        ends.push(Some((p.lo, p.hi)));
    }
    let tight = Tight {
        blend,
        layout,
        tolerance,
        fit,
        along,
        how,
        stop,
    };
    let mut spend = Spend {
        budget,
        stop,
        out: out_of_budget,
        walks: false,
    };
    collapse_pole_spans(&tight, done, &ends, held, &mut spend, memo)
}

/// The spans `done` beside a knot past which a contact line runs on straight, each cut once
/// more where its cubic gives the line a false step in curvature there (module `run_on`, row
/// `PF7661`). `regions` are the runs the spans were decided over, in order (a net across rail
/// joints has one between each two, and such a knot is often the joint: the support is ruled on
/// past its own end there), and each span comes with the index of its region, which its parts keep.
/// The two parts are held to the net's allowance as [`decide`] holds a span; where one is not
/// within it, or has a rail that is an inner pole, the span stays as laid ([`in_two`]).
///
/// # Errors
///
/// [`NetError::Stopped`] where the stop flag is set.
// perf: one more span at each such end (its two station knots solved again and one or two
// more), and four curvatures read at each span end
fn cut_run_ons(
    regions: &[Tight<'_>],
    mut done: Vec<(usize, Laid)>,
    spend: &mut Spend<'_>,
    memo: &mut SectionMemo,
) -> Result<Vec<(usize, Laid)>, NetError> {
    let mut i = 1;
    while i < done.len() {
        let mut next = i + 1;
        // one span beside the knot is straight, so at most one of the two is cut
        for (bent, past, at_end) in [(i, i - 1, false), (i - 1, i, true)] {
            let (Some((k, b)), Some((_, p))) = (done.get(bent), done.get(past)) else {
                continue;
            };
            let k = *k;
            let Some(tight) = regions.get(k) else {
                continue;
            };
            let Some(knots) = run_on::cut_beside(tight, (b, p), at_end, memo) else {
                continue;
            };
            if spend.stop.is_set() {
                return Err(NetError::Stopped);
            }
            if let Some(parts) = in_two(&knots, |a, b| tight.within(a, b, spend, memo)) {
                done.splice(bent..=bent, parts.map(|l| (k, l)));
                next += 1;
            }
            break;
        }
        i = next;
    }
    // a knot or proof not read for a stop was taken for none
    spend.stop.check()?;
    Ok(done)
}

/// [`cut_run_ons`] on the spans of one region.
fn cut_run_on(
    region: Tight<'_>,
    done: Vec<Laid>,
    spend: &mut Spend<'_>,
    memo: &mut SectionMemo,
) -> Result<Vec<Laid>, NetError> {
    let done = done.into_iter().map(|l| (0, l)).collect();
    let cut = cut_run_ons(&[region], done, spend, memo)?;
    Ok(cut.into_iter().map(|(_, l)| l).collect())
}

/// The spans between the ends `lo`, `hi` and the knot between them, each with its `proof`.
/// `None` where one has none, or has a rail that is an inner pole ([`rail_pole`]): the cut is
/// optional, and a short part of a span whose other rail hardly moves would be the span
/// [`collapse_pole_spans`] has just merged away.
fn in_two(
    [lo, m, hi]: &[Knot; 3],
    mut proof: impl FnMut(&Knot, &Knot) -> Option<SpanProof>,
) -> Option<[Laid; 2]> {
    if rail_pole(&coefs(lo, m)) || rail_pole(&coefs(m, hi)) {
        return None;
    }
    Some([
        Laid::of(lo, m, proof(lo, m)?),
        Laid::of(m, hi, proof(m, hi)?),
    ])
}

/// The work a decision spends: the caller's budget, one unit a certificate attempted, and
/// its stop flag. `out` keeps the budget's exhaustion: once a charge has failed, no
/// certificate is attempted and nothing more is charged.
struct Spend<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    out: bool,
    /// Whether the walks between the certificates are charged too ([`Self::walk`]).
    walks: bool,
}

impl<'a> Spend<'a> {
    const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            out: false,
            walks: false,
        }
    }

    /// The same for a net read back, whose sizes are its record's: its walks are charged as well.
    const fn reading(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            walks: true,
            ..Self::new(budget, stop)
        }
    }

    /// Charges one certificate: `false` where the budget has run out (now or before).
    fn certificate(&mut self) -> bool {
        if !self.out && self.budget.charge(1).is_err() {
            self.out = true;
        }
        !self.out
    }

    /// Asks the stop flag, then charges one certificate: for a proof that has no unproven form.
    fn pay(&mut self) -> Result<(), NetError> {
        #[cfg(test)]
        if self.walks {
            super::walk::seen::one();
        }
        self.stop.check()?;
        self.budget.charge(1).map_err(NetError::Exhausted)
    }

    /// Asks the stop flag before a walk over `n` of a net's numbers, and charges them to a net read
    /// back. The budget of a build or an edit counts certificates alone.
    fn walk(&mut self, n: usize) -> Result<(), NetError> {
        #[cfg(test)]
        if self.walks {
            super::walk::seen::one();
        }
        self.stop.check()?;
        if self.walks {
            self.budget.charge(n as u64).map_err(NetError::Exhausted)?;
        }
        Ok(())
    }
}

/// [`Spend::walk`] where there is one to pay from.
fn walk(spend: &mut Option<&mut Spend<'_>>, n: usize) -> Result<(), NetError> {
    spend.as_deref_mut().map_or(Ok(()), |s| s.walk(n))
}

/// The corrected nets a net read back is proved on, made and paid before a proof reads them
/// ([`Blend::corrected_paid`]). A build makes them where a proof first reads one.
fn corrected_read(b: &Blend, spend: &mut Option<&mut Spend<'_>>) -> Result<(), NetError> {
    match spend {
        Some(s) if s.walks => b.corrected_paid(&mut |n| s.walk(n)),
        _ => Ok(()),
    }
}

/// What a span merged by [`collapse_pole_spans`] is decided against: the net's own.
struct Tight<'a> {
    blend: &'a Blend,
    layout: Layout,
    tolerance: f64,
    fit: NetFit,
    along: Extent1d,
    how: How,
    stop: &'a Stop,
}

impl Tight<'_> {
    /// The proof of the span `a..b` as [`decide`] gives it, where it is within the allowance as
    /// it stands.
    fn within(
        &self,
        a: &Knot,
        b: &Knot,
        spend: &mut Spend<'_>,
        memo: &mut SectionMemo,
    ) -> Option<SpanProof> {
        let allow = self.fit.allowance(self.tolerance, self.along, a.t, b.t);
        if self.how.samples() {
            // a stop has no proof, and whoever asked asks the stop again
            let s = estimate(self.blend, self.layout, a, b, memo, self.how, self.stop).ok()?;
            return (s <= allow).then_some(SpanProof::Unproven {
                sampled: s,
                why: self.how.unproven(),
            });
        }
        if !spend.certificate() {
            return None;
        }
        match certify(self.blend, self.layout, a, b, &coefs(a, b), allow, memo) {
            Cert::Within(bound) | Cert::Refine { bound, .. } => {
                Some(SpanProof::Certified { bound })
            }
            // not laid: the spans it was to stand for keep their own certificates
            Cert::Over(_) | Cert::Failed(_) | Cert::Apart => None,
        }
    }
}

/// Whether a rail of the span `rows` (its first or last homogeneous control point down `v`,
/// each of the span's four Bézier rows) is an inner pole: all four of its control points
/// within the curve check's inner pole zone of its first ([`INNER_POLE_ZONE`], the pin's
/// `span_is_internal_pole`, `SmBSplineCurve` test 15's `ZONE_TOL_3D / 10`).
fn rail_pole(rows: &[Vec<Hom<f64>>]) -> bool {
    let point = |h: Option<&Hom<f64>>| h.map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w));
    let rail = |first: bool| -> Option<bool> {
        let at = |r: &Vec<Hom<f64>>| point(if first { r.first() } else { r.last() });
        let p0 = at(rows.first()?)?;
        let mut all = true;
        for r in rows {
            all &= at(r)?.closer_than(INNER_POLE_ZONE, p0);
        }
        Some(all)
    };
    rows.len() == 4 && (rail(true) == Some(true) || rail(false) == Some(true))
}

/// The laid spans `done` (their end knots `ends`, `None` for a span kept as stored) with
/// every span whose rail is an inner pole ([`rail_pole`]) merged into a neighbour where the
/// merged span keeps the net's accuracy: the pin's flush of a trace's points before it
/// writes its curves (`SurfaceIntersector::collapse_pole_spans`,
/// `intersect/surface_intersector/p2.rs`, #30534), in the pin's order
/// ([`scx_curve::collapse_pole_spans`], the one rule a field trace's vertices and a crease
/// meet's stations keep too). A rail the ball barely moves along over a run (a short link
/// whose feet run a thousandth as fast as its spine: 20176's narrow corner) is a sliver its
/// spans cut finer than the zone, each of which the body check fails.
///
/// The pin asks whether the merged span keeps the trace's accuracy
/// (`run_span_keeps_accuracy`). Here the merged span is decided as the net decides any:
/// certified within its allowance where the net certifies ([`certify`]), else, where the
/// spans it replaces were unproven, by its sampled estimate within the allowance
/// ([`estimate`], the one a laid span is decided and stored with; unproven for the same
/// reason). A merge is refused otherwise. Each certificate attempted is charged to `spend`'s
/// budget as [`decide`] charges one, a refused merge's too; once the budget has run out none
/// is attempted, and a merge of unproven spans is unproven for [`Undecided::Budget`]. The
/// stop flag is polled before each merge, as the pin's flush polls its cancel per pass.
///
/// A span end at a knot of the spine (each side reads its own series there) or next to a
/// span kept as stored is never dropped, nor are the run's ends, nor a requested station's
/// row (`held`, row PF2811: another face meets the rail there exactly). A pole span between
/// two such ends stays as laid. A run with no pole span is returned unchanged after one test
/// per span.
///
/// # Errors
///
/// [`NetError::Stopped`] where the stop flag is set, [`NetError::EnclosuresApart`] where a
/// merged span's two enclosures have no common part.
fn collapse_pole_spans(
    tight: &Tight<'_>,
    done: Vec<Laid>,
    ends: &[Option<(Knot, Knot)>],
    held: &[f64],
    spend: &mut Spend<'_>,
    memo: &mut SectionMemo,
) -> Result<Vec<Laid>, NetError> {
    use std::collections::BTreeMap;
    let n = done.len();
    if n < 2 || !done.iter().any(|l| rail_pole(&l.rows)) {
        return Ok(done);
    }
    // span end `b` (0..=n): the knot the span `b` starts at, the last span's end for `n`
    let knot = |b: usize| -> Option<&Knot> {
        match b.checked_sub(1) {
            Some(i) if b == n => ends.get(i)?.as_ref().map(|e| &e.1),
            _ => ends.get(b)?.as_ref().map(|e| &e.0),
        }
    };
    let droppable = |b: usize| {
        b > 0
            && b < n
            && matches!(
                (ends.get(b - 1), ends.get(b)),
                (Some(Some((_, x))), Some(Some((y, _))))
                    if x.t == y.t && x.before.is_none() && y.before.is_none()
                        && !held.contains(&x.t)
            )
    };
    let mut stopped = false;
    // the span whose two enclosures stand apart: a defect, so no merge is tried past it
    let mut apart = None;
    // the spans merged so far, by their ends, and each kept end's neighbours
    let mut merged: BTreeMap<(usize, usize), Laid> = BTreeMap::new();
    let mut prev: Vec<usize> = (0..=n).map(|b| b.saturating_sub(1)).collect();
    let mut next: Vec<usize> = (1..=n + 1).collect();
    let mut kept: Vec<usize> = (0..=n).collect();
    scx_curve::collapse_pole_spans(
        &mut kept,
        // a span's rows are its end knots' Hermite data, merged or laid
        |a, b| match (b == a + 1, knot(a), knot(b)) {
            (true, ..) => done.get(a).is_some_and(|l| rail_pole(&l.rows)),
            (false, Some(x), Some(y)) => rail_pole(&coefs(x, y)),
            _ => false,
        },
        |m, k| {
            if apart.is_some() {
                return false;
            }
            if stopped || spend.stop.is_set() {
                stopped = true;
                return false;
            }
            if !droppable(m) {
                return false;
            }
            let other = if k > m { prev.get(m) } else { next.get(m) };
            let Some(&o) = other else {
                return false;
            };
            let (lo, hi) = (o.min(k), o.max(k));
            let (Some(a), Some(b)) = (knot(lo), knot(hi)) else {
                return false;
            };
            let proof_of = |x: usize, y: usize| match merged.get(&(x, y)) {
                Some(l) => Some(l.proof),
                None if y == x + 1 => done.get(x).map(|l| l.proof),
                None => None,
            };
            let parts = [proof_of(lo, m), proof_of(m, hi)];
            let unproven = parts
                .iter()
                .all(|p| matches!(p, Some(SpanProof::Unproven { .. })));
            let why = parts.iter().find_map(|p| match p {
                Some(SpanProof::Unproven { why, .. }) => Some(*why),
                _ => None,
            });
            let allow = tight.fit.allowance(tight.tolerance, tight.along, a.t, b.t);
            let proof = if tight.how.samples() {
                let Ok(s) = estimate(tight.blend, tight.layout, a, b, memo, tight.how, tight.stop)
                else {
                    stopped = true;
                    return false;
                };
                (s <= allow).then_some(SpanProof::Unproven {
                    sampled: s,
                    why: tight.how.unproven(),
                })
            } else {
                let cert = if spend.certificate() {
                    let rows = coefs(a, b);
                    certify(tight.blend, tight.layout, a, b, &rows, allow, memo)
                } else {
                    Cert::Failed(Undecided::Budget)
                };
                match cert {
                    Cert::Within(bound) => Some(SpanProof::Certified { bound }),
                    Cert::Apart => {
                        apart = Some([a.t, b.t]);
                        return false;
                    }
                    Cert::Failed(Undecided::Budget) if unproven => {
                        let Ok(s) =
                            sampled(tight.blend, tight.layout, a, b, memo, tight.how, tight.stop)
                        else {
                            stopped = true;
                            return false;
                        };
                        (s <= allow).then_some(SpanProof::Unproven {
                            sampled: s,
                            why: Undecided::Budget,
                        })
                    }
                    _ if unproven => {
                        let Ok(s) =
                            sampled(tight.blend, tight.layout, a, b, memo, tight.how, tight.stop)
                        else {
                            stopped = true;
                            return false;
                        };
                        (s <= allow).then_some(SpanProof::Unproven {
                            sampled: s,
                            why: why.unwrap_or(Undecided::Floor),
                        })
                    }
                    _ => None,
                }
            };
            let Some(proof) = proof else {
                return false;
            };
            let (Some(&p), Some(&nx)) = (prev.get(m), next.get(m)) else {
                return false;
            };
            if let Some(x) = next.get_mut(p) {
                *x = nx;
            }
            if let Some(x) = prev.get_mut(nx) {
                *x = p;
            }
            merged.insert((lo, hi), Laid::of(a, b, proof));
            true
        },
    );
    if let Some(t) = apart {
        return Err(NetError::EnclosuresApart { t });
    }
    if stopped {
        return Err(NetError::Stopped);
    }
    let mut out = Vec::with_capacity(kept.len().saturating_sub(1));
    let mut done: Vec<Option<Laid>> = done.into_iter().map(Some).collect();
    for w in kept.windows(2) {
        if let [a, b] = *w {
            let span = if b == a + 1 {
                done.get_mut(a).and_then(Option::take)
            } else {
                merged.remove(&(a, b))
            };
            out.extend(span);
        }
    }
    Ok(out)
}

/// The exponent the certified bound is taken to fall by with the span's length, in
/// [`parts_for`]: the Hermite remainder alone falls as its fourth power, and the span's
/// enclosure of the fourth coefficient narrows with it too (by 7 to 8 halvings' worth on
/// the slow Gⁿ nets measured, row BL7n-cost), so a span is cut into the parts that bound
/// would ask for at this rate. Too few parts are cut again; too many leave spans finer
/// than the certificate needed.
const SPLIT_RATE: i32 = 8;

/// The most parts one over span is cut into at once, and the parts a span with no bound
/// is cut into. With the fourth coefficient bounded from the ends (row BL7n-tm) a long
/// span's bound overstates the parts its pieces need, so a cut of more than this
/// overshoots; a shallow one with no bound (its station or series not reached) is cut as
/// far ([`parts_for`]).
const SPLIT_MOST: usize = 4;

/// The parts a span over its allowance by `ratio` (its bound over the allowance) is cut
/// into at once, at depth `depth`: the least `n` with `n^SPLIT_RATE` at least `ratio`, at
/// least 2, at most [`SPLIT_MOST`] and no more than the depth left takes (each part
/// counts the halvings it stands for). An infinite or NaN ratio (no bound reached) takes
/// [`SPLIT_MOST`] in the top half of the depth and 2 below it: a deep span with no bound
/// is mostly one the net goes on to refuse, and cutting it wider only adds work there.
fn parts_for(ratio: f64, depth: usize) -> usize {
    let left = MAX_DEPTH
        .saturating_sub(depth)
        .min(usize::BITS as usize - 1);
    let most = SPLIT_MOST.min(1 << left).max(2);
    if !ratio.is_finite() || !(ratio > 1.0) {
        return if depth < MAX_DEPTH / 2 { most } else { 2 };
    }
    (2..most)
        .find(|&n| fmath::powi(n as f64, SPLIT_RATE) >= ratio)
        .unwrap_or(most)
}

/// `lo..hi` cut into `parts` equal parts pushed, the lowest on top, each at the depth of
/// the halvings it stands for; `None` (nothing pushed) where an inner station is not
/// reached, for the caller to halve instead.
#[allow(clippy::too_many_arguments)]
fn divide(
    blend: &Blend,
    layout: Layout,
    lo: &Knot,
    hi: &Knot,
    parts: usize,
    depth: usize,
    stack: &mut Vec<Piece>,
    memo: &mut SectionMemo,
    stop: &Stop,
) -> Result<Option<()>, Stopped> {
    let n = parts as f64;
    let mut inner = Vec::with_capacity(parts - 1);
    for i in 1..parts {
        let f = i as f64 / n;
        let t = lo.t + (hi.t - lo.t) * f;
        if !(t > lo.t && t < hi.t) || inner.last().is_some_and(|k: &Knot| !(t > k.t)) {
            return Ok(None);
        }
        let at = knot(blend, layout, t, memo, How::Certified, stop);
        stop.check()?;
        let Ok(at) = at else {
            return Ok(None);
        };
        inner.push(at);
    }
    let deeper = depth + (parts - 1).bit_width() as usize;
    let mut ends = Vec::with_capacity(parts + 1);
    ends.push(lo.clone());
    ends.extend(inner);
    ends.push(hi.clone());
    for w in ends.windows(2).rev() {
        if let [a, b] = w {
            stack.push(Piece::Open(Box::new(Open {
                lo: a.clone(),
                hi: b.clone(),
                depth: deeper,
                stall: Stall::default(),
                jumped: Vec::new(),
            })));
        }
    }
    Ok(Some(()))
}

/// The spine parameter between `lo` and `hi` where the foot's `i`th unknown stands on the crease
/// `k` it passes between them ([`breaks::crease_passed`]): the secant kept in its bracket, to the
/// pin's `1e-12 (1 + |k|)` in its 60 rounds (`fillet_section::section`, "a station wherever a
/// foot crosses a knot line of its face"). The pin places one at every knot line before it
/// measures a span; here only a span is cut that is over its allowance and that halving brings
/// little nearer ([`decide`]). Where the foot passes
/// the line so fast that no parameter holds it to that, one that puts it on the line by the
/// station's own margin ([`station::on_knot`]) is taken, the nearest tried: at a tip of radius
/// 1e-4 one rounding of the parameter moves the foot 1e-11. Each trial is the station the net's
/// end there will be ([`station_as`]): solved from feet halfway between the ends', as the pin's,
/// it went to another root beside such a tip; and the bracket is halved after a secant that took
/// less than half of it. `None` where a trial has no station, or the crossing is one station with
/// either end ([`one_station`]).
fn crease_station(
    blend: &Blend,
    (lo, hi): ((f64, [f64; 4]), (f64, [f64; 4])),
    (i, k): (usize, f64),
    (tolerance, scales): (f64, Option<Scales>),
    how: How,
) -> Option<f64> {
    let off = |x: [f64; 4]| x.get(i).map(|x| x - k);
    let (mut a, mut b) = ((lo.0, off(lo.1)?), (hi.0, off(hi.1)?));
    let mut nearest = (f64::INFINITY, lo.0);
    let mut halved = true;
    for _ in 0..60 {
        let width = b.0 - a.0;
        let cut = a.0 - a.1 * width / (b.1 - a.1);
        let t = if halved && a.0 < cut && cut < b.0 {
            cut
        } else {
            0.5 * (a.0 + b.0)
        };
        if !(a.0 < t && t < b.0) {
            break; // the ends are neighbours
        }
        let d = off(feet_x(&station_as(blend, t, how).ok()?))?;
        if d.abs() < nearest.0 {
            nearest = (d.abs(), t);
        }
        if d.abs() <= 1.0e-12 * (1.0 + k.abs()) {
            break;
        }
        if (d < 0.0) == (a.1 < 0.0) {
            a = (t, d);
        } else {
            b = (t, d);
        }
        halved = b.0 - a.0 <= 0.5 * width;
    }
    let (dist, t) = nearest;
    let apart = |end: f64| !one_station_by(blend.spine(), scales, t, end, tolerance);
    (dist <= station::on_knot(k) && apart(lo.0) && apart(hi.0)).then_some(t)
}

/// The span end a span is cut at: where a foot stands on a crease of its wall it passes
/// ([`crease_station`]). A crease where the foot itself jumps ([`jumps_beside`]) is passed over and
/// added to `jumped`. `None` where no other is passed, or it has no station.
#[expect(
    clippy::too_many_arguments,
    reason = "a span, and what its end is read by"
)]
fn crease_cut(
    blend: &Blend,
    layout: Layout,
    span: &Open,
    tolerance: f64,
    jumped: &mut Vec<(usize, f64)>,
    memo: &mut SectionMemo,
    how: How,
    stop: &Stop,
) -> Result<Option<Knot>, Stopped> {
    let (lo, hi) = (&span.lo, &span.hi);
    while let Some(line) = breaks::crease_passed(blend, lo.x, hi.x, jumped) {
        let Some(t) = crease_station(
            blend,
            ((lo.t, lo.x), (hi.t, hi.x)),
            line,
            (tolerance, None),
            how,
        ) else {
            return Ok(None);
        };
        if [lo.t, hi.t]
            .into_iter()
            .any(|end| jumps_beside(blend, (t, end), line, (tolerance, None), how))
        {
            jumped.push(line);
            continue;
        }
        let at = knot(blend, layout, t, memo, how, stop);
        stop.check()?;
        return Ok(at.ok());
    }
    Ok(None)
}

/// Whether the foot's `i`th unknown jumps beside `t`, where it stands on the crease `k`, toward
/// `end`: a sampled probe, no proof, by two stations. The farther is a step off on the scale of
/// [`one_station`] (its spine unit and parameter, without its distance guard); at a sixteenth of
/// that step the foot is still more than half as far from the line, where one that moves on
/// smoothly is a sixteenth as far. No cut helps there. The net runs on from one of the two feet, so a cut at
/// the jump leaves the span beside it the whole jump off, and a span across it only half
/// (row PF7425: 8.0e-3 against 4.3e-3 on a wall that turns by 0.08).
// perf: two stations a side, only where a cut was found
fn jumps_beside(
    blend: &Blend,
    (t, end): (f64, f64),
    (i, k): (usize, f64),
    (tolerance, scales): (f64, Option<Scales>),
    how: How,
) -> bool {
    let run = end - t;
    let unit = scales.map_or_else(|| blend.spine().unit(), |s| s.unit);
    let chord = (blend.spine().point(end) - blend.spine().point(t)).length();
    let part = (tolerance / chord).max(SHORT_SPAN * (unit + t.abs()) / run.abs());
    let step = run * part.min(1.0);
    let off = |t: f64| {
        let x = feet_x(&station_as(blend, t, how).ok()?);
        x.get(i).map(|x| (x - k).abs())
    };
    let (Some(far), Some(near)) = (off(t + step), off(t + step / 16.0)) else {
        return false;
    };
    near > station::on_knot(k) && near > 0.5 * far
}

/// The two parts of `lo..hi` cut at `at`, else at its middle, pushed, the lower on top; where
/// there is no station there, the span unproven at the floor. Only a halving counts toward
/// [`MAX_DEPTH`]: a wall of many creases would else spend it on them (row PF7425: seven in a
/// row left spans of 0.85 mm no halving).
#[allow(clippy::too_many_arguments)]
fn bisect(
    blend: &Blend,
    layout: Layout,
    (lo, hi): (Knot, Knot),
    at: Option<Knot>,
    (depth, stall, jumped): (usize, Stall, Vec<(usize, f64)>),
    stack: &mut Vec<Piece>,
    memo: &mut SectionMemo,
    how: How,
    stop: &Stop,
) -> Result<Result<(), Option<SpanProof>>, Stopped> {
    let halved = at.is_none();
    let mid = at.as_ref().map_or(0.5 * (lo.t + hi.t), |m| m.t);
    if !(mid > lo.t && mid < hi.t) {
        let s = sampled(blend, layout, &lo, &hi, memo, how, stop)?;
        return Ok(Err(Some(SpanProof::Unproven {
            sampled: s,
            why: Undecided::Floor,
        })));
    }
    let m = at.map_or_else(|| knot(blend, layout, mid, memo, how, stop), Ok);
    stop.check()?;
    let Ok(m) = m else {
        let s = sampled(blend, layout, &lo, &hi, memo, how, stop)?;
        return Ok(Err(Some(SpanProof::Unproven {
            sampled: s,
            why: Undecided::Floor,
        })));
    };
    let depth = depth + usize::from(halved);
    stack.push(Piece::Open(Box::new(Open {
        lo: m.clone(),
        hi,
        depth,
        stall,
        jumped: jumped.clone(),
    })));
    stack.push(Piece::Open(Box::new(Open {
        lo,
        hi: m,
        depth,
        stall,
        jumped,
    })));
    Ok(Ok(()))
}

/// The net of the decided spans, in order. Every net is made here, and its run is its
/// first and last knots to the bit: a run they differ from in value is refused, the net
/// then having a surface where its run has none or the other way round. `sides` is what is known of its
/// sides: [`FRESH`], or what the net it is an edit of knew ([`BlendNet::kept_sides`]).
#[allow(clippy::too_many_arguments)]
fn build(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    done: &[Laid],
    joints: Vec<NetJoint>,
    how: How,
    sides: [SideOrigin<3>; 4],
) -> Result<BlendNet, NetError> {
    let leader = Leader::Spine;
    let mut net = build_led(blend, along, tolerance, layout, done, how, leader, sides)?;
    net.fit = fit;
    net.joints = joints;
    Ok(net)
}

/// [`build`] for a net whose `u` runs along the spine by `leader`: the spans' `t` are `u`,
/// and the run `along` is in spine parameters, its ends' `u` the first and last knots to the
/// bit. With [`Leader::Spine`] the net is [`build`]'s; with no joints and an exact fit.
#[allow(clippy::too_many_arguments)]
fn build_led(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    layout: Layout,
    done: &[Laid],
    how: How,
    leader: Leader,
    sides: [SideOrigin<3>; 4],
) -> Result<BlendNet, NetError> {
    let cols = layout.controls();
    // the degree along `u` is the spans' (one row more than it each): every span the same
    let degree = done
        .first()
        .map_or(HERMITE_DEGREE, |s| s.rows.len().saturating_sub(1));
    let mut spans = Vec::new();
    for (i, span) in done.iter().enumerate() {
        let ([lo, hi], c) = (span.t, &span.rows);
        let bad = if c.len() != degree + 1 || c.iter().any(|r| r.len() != cols) {
            Some(SpanCause::Shape)
        } else {
            coefs_fault(c)
        };
        if let Some(cause) = bad {
            return Err(NetError::Span { t: span.t, cause });
        }
        // the spine parameters of the span's ends: the run's own at its ends
        let ta = if i == 0 { along.min() } else { leader.t(lo) };
        let tb = if i + 1 == done.len() {
            along.max()
        } else {
            leader.t(hi)
        };
        let span_along = match leader {
            Leader::Spine => Extent1d::new(lo, hi),
            Leader::Arcs(_) => Extent1d::new(ta, tb),
        };
        spans.push(
            span_along
                .and_then(|a| SpanBound::led(a, lo, hi, span.proof))
                .ok_or(NetError::Refused)?,
        );
    }
    let first = done.first().map_or(f64::NAN, |s| s.t[0]);
    let last = done.last().map_or(f64::NAN, |s| s.t[1]);
    for (run, knot) in [(along.min(), first), (along.max(), last)] {
        if leader.u(run) != knot {
            return Err(NetError::Ends { run, knot });
        }
    }
    // equal in value, so this settles only a zero's sign
    let along = match leader {
        Leader::Spine => Extent1d::new(first, last).ok_or(NetError::Refused)?,
        Leader::Arcs(_) => along,
    };
    let net = surface_of(
        layout,
        degree,
        done.iter().map(|s| (s.t, s.rows.as_slice())),
        sides,
    )?;
    Ok(BlendNet {
        // what its supports stand for is proved wherever its own rails run (row PF6347)
        blend: blend.stood_over(along),
        along,
        tolerance,
        fit: NetFit::Exact,
        layout,
        spans,
        joints: Vec::new(),
        how,
        leader,
        net,
        owed: None,
        foot: Foot(None),
        coarse: None,
        reserve: None,
    })
}

/// Whether a walled net's refusal under the sampled fit falls back to the Hermite net (the
/// pin's traced build, RD81): its plane foot's fit or a span not proved, but not a stop or
/// a budget run out.
fn walled_falls_back(e: &NetError) -> bool {
    match e {
        NetError::NotProved { .. } => true,
        NetError::Offset(c) => !matches!(
            c,
            scx_curve::CurveError::Stopped | scx_curve::CurveError::Exhausted(_)
        ),
        _ => false,
    }
}

/// The net of `spans` in order, each its run and `degree + 1` rows along `u` (the last row
/// the next span's first): clamped, each inner span end `degree` times, the net in Bézier
/// form along `u`; `sides` what is known of its sides ([`NurbsSurface::remade`]).
fn surface_of<'a>(
    layout: Layout,
    degree: usize,
    spans: impl Iterator<Item = ([f64; 2], &'a [Vec<Hom<f64>>])>,
    sides: [SideOrigin<3>; 4],
) -> Result<NurbsSurface<3>, NetError> {
    let cols = layout.controls();
    let refuse = |e| NetError::Net(e);
    let mut ku = Vec::new();
    let mut weighted = Vec::new();
    let mut weights = Vec::new();
    let mut last = f64::NAN;
    for (i, ([lo, hi], c)) in spans.enumerate() {
        let times = if i == 0 { degree + 1 } else { degree };
        ku.extend(core::iter::repeat_n(lo, times));
        let skip = usize::from(i != 0);
        for row in c.iter().skip(skip) {
            for &[x, y, z, w] in row {
                weighted.push([x, y, z]);
                weights.push(w);
            }
        }
        last = hi;
    }
    ku.extend(core::iter::repeat_n(last, degree + 1));
    let rows = weighted.len() / cols.max(1);
    let (pv, kv) = layout.knots();
    let ku = KnotVector::new(degree, ku).map_err(|cause| {
        refuse(NurbsSurfaceError::BadKnots {
            axis: ParamAxis::U,
            cause,
        })
    })?;
    let kv = KnotVector::new(pv, kv).map_err(|cause| {
        refuse(NurbsSurfaceError::BadKnots {
            axis: ParamAxis::V,
            cause,
        })
    })?;
    NurbsSurface::remade_homogeneous(
        ku,
        kv,
        Net::new(rows, cols, weighted).map_err(refuse)?,
        Net::new(rows, cols, weights).map_err(refuse)?,
        sides,
    )
    .map_err(refuse)
}

/// `span` raised to `degree` along `u` (exact, in homogeneous form; as it is at its own
/// degree or above): `Q_i = (i / (n + 1)) P_(i-1) + (1 - i / (n + 1)) P_i`, once per degree.
fn raised(mut span: Laid, degree: usize) -> Laid {
    while span.rows.len() < degree + 1 {
        let n = span.rows.len();
        let p = &span.rows;
        let up: Vec<Vec<Hom<f64>>> = (0..=n)
            .map(|i| {
                let a = i as f64 / n as f64;
                let lo = p.get(i.wrapping_sub(1));
                let hi = p.get(i);
                match (lo, hi) {
                    (Some(lo), Some(hi)) => lo
                        .iter()
                        .zip(hi)
                        .map(|(l, h)| {
                            let mut m = [0.0; 4];
                            for ((m, x), y) in m.iter_mut().zip(l).zip(h) {
                                *m = a * x + (1.0 - a) * y;
                            }
                            m
                        })
                        .collect(),
                    (Some(only), None) | (None, Some(only)) => only.clone(),
                    (None, None) => Vec::new(),
                }
            })
            .collect();
        span.rows = up;
    }
    span
}

/// What a net's parts say of one span: its [`SpanProof`], without the bound of a certified
/// one. [`BlendNet::from_parts`] proves that span again, so its bound is always the proof's.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SpanClaim {
    /// Certified: to be proved.
    Certified,
    /// [`SpanProof::Unproven`], as it was found.
    Unproven {
        /// The largest distance found at the sampled points (not a bound).
        sampled: f64,
        /// Why it was not proved.
        why: Undecided,
    },
    /// [`SpanProof::Closing`], as it was found.
    Closing {
        /// The bound on the offset points' distance.
        gap: f64,
        /// The largest distance found at the sampled points (not a bound).
        sampled: f64,
    },
}

impl From<SpanProof> for SpanClaim {
    fn from(p: SpanProof) -> Self {
        match p {
            SpanProof::Certified { .. } => Self::Certified,
            SpanProof::Unproven { sampled, why } => Self::Unproven { sampled, why },
            SpanProof::Closing { gap, sampled } => Self::Closing { gap, sampled },
        }
    }
}

/// What a [`BlendNet`] is made of, as a record stores it. The run and the span ends are the
/// net's `u` knots; whether the spans were certified or sampled is their claims'.
#[derive(Debug, Clone)]
pub struct NetParts {
    /// The blend.
    pub blend: Blend,
    /// The tolerance asked.
    pub tolerance: f64,
    /// The fit the net was built with.
    pub fit: NetFit,
    /// The rail joints it meets, in order ([`BlendNet::joints`]).
    pub joints: Vec<NetJoint>,
    /// What is said of each span, in order.
    pub claims: Vec<SpanClaim>,
    /// The net: the certified one ([`BlendNet::hermite`]).
    pub net: NurbsSurface<3>,
    /// The run (spine parameters) of a revolution net ([`Blend::to_nurbs_revolved`], led by
    /// the arcs map, so its `u` knots are not the run); `None` for the Hermite net.
    pub revolved: Option<Extent1d>,
    /// The reserve the net was coarsened with ([`BlendNet::coarsened`], [`BlendNet::reserve`]);
    /// `None` where it was not.
    pub reserve: Option<f64>,
}

/// Why [`BlendNet::from_parts`] refused a net's parts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum PartsCause {
    /// The net's `u` is not cubic with one knot of multiplicity 3 between two spans, clamped.
    Spans,
    /// The net's `v` is not the form the blend's section takes, or the net has no weights.
    Section,
    /// Not one claim a span.
    ProofCount,
    /// A claim's number is negative or not a number, or a closing piece's gap is infinite; or
    /// certified and sampled spans are mixed; or the net of a chamfer held along its sections
    /// ([`Blend::held_along`], row `PF5550`) is decided as certified: a span claimed
    /// certified, or every span unproven for a certified build's reason.
    Proof,
    /// The joints are out of order, overlap, lie off the run or are not at a span's end.
    Joint,
}

impl PartsCause {
    /// The cause's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Spans => "spans",
            Self::Section => "section",
            Self::ProofCount => "proof_count",
            Self::Proof => "proof",
            Self::Joint => "joint",
        }
    }
}

/// How the net was decided, read from its claims; `None` where one is not a claim a build
/// gives, or none says.
fn how_of(claims: &[SpanClaim]) -> Option<How> {
    let mut how = None;
    for c in claims {
        let this = match *c {
            SpanClaim::Certified => How::Certified,
            // a sampled distance not reached is infinite
            SpanClaim::Unproven { sampled, why } if sampled >= 0.0 => match why {
                Undecided::Sampled => How::Sampled,
                Undecided::Deferred => How::Deferred,
                _ => How::Certified,
            },
            // a closing piece runs on from either
            SpanClaim::Closing { gap, sampled }
                if gap >= 0.0 && gap.is_finite() && sampled >= 0.0 =>
            {
                continue;
            }
            _ => return None,
        };
        if how.is_some_and(|h| h != this) {
            return None;
        }
        how = Some(this);
    }
    how
}

/// The span ends of a net's `u` knots of `degree`: each once, the multiplicities [`build`]
/// gives (each inner end `degree` times, so every span is one Bézier piece).
fn span_ends(ku: &[f64], degree: usize) -> Option<Vec<f64>> {
    let (first, inner) = ku.split_first()?;
    let (last, inner) = inner.split_last()?;
    if degree == 0 {
        return None;
    }
    let ends = inner
        .chunks(degree)
        .map(|c| match c {
            [a, rest @ ..] if c.len() == degree && rest.iter().all(|b| b == a) => Some(*a),
            _ => None,
        })
        .collect::<Option<Vec<_>>>()?;
    (ends.len() >= 2
        && ends.first() == Some(first)
        && ends.last() == Some(last)
        && ends.windows(2).all(|w| matches!(w, [a, b] if a < b)))
    .then_some(ends)
}

impl BlendNet {
    /// The net of `parts`, for a record's reader: the same net, to the bit, as the one the
    /// parts were read from. Its form is checked in full, and every span claimed certified is
    /// proved against the blend with the original allowance. A mitre stored before the
    /// normal-angle certificate can also be verified by the four-foot certificate. No
    /// control point or knot changes on read. Older readers which only know the latter
    /// proof may refuse a newer net. A span claimed sampled or closing carries
    /// no proof of the net and stays what it was.
    ///
    /// Bounds can differ across certificate versions and beside a rail joint: the joint's box is
    /// proved again from its middle and the bound covers both boxes. The allowance limits a
    /// span's own bound, before its joints' share is added, here as in the build, so that
    /// growth never refuses a net; and the joints stay as stored, so it does not add up.
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] and [`NetError::ContactNeedsExact`] as [`Blend::to_nurbs`];
    /// [`NetError::Parts`] where the net is not one a build gives (a net of a chamfer held
    /// along its sections, [`Blend::held_along`], decided as certified among them);
    /// [`NetError::NotProved`]
    /// where a certified span, or a joint beside one, is not proved.
    pub fn from_parts(parts: NetParts) -> Result<Self, NetError> {
        Self::from_parts_by(parts, None)
    }

    /// [`Self::from_parts`] within `budget`, ended by `stop`: the same net where both suffice, and
    /// none where they do not. It takes one unit for each joint, certificate and station proved
    /// again, for each span and joint read, for each control point of a support's net that is cut or
    /// copied at a joint, for each number of the spine a walled net's proof or a merge of spans
    /// walks, and for each merge tried; a
    /// revolution net one for each span built again, for each writer tried.
    ///
    /// # Errors
    ///
    /// As [`Self::from_parts`], and [`NetError::Exhausted`] and [`NetError::Stopped`].
    pub fn from_parts_within(
        parts: NetParts,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NetError> {
        let made = Self::from_parts_by(parts, Some(&mut Spend::reading(budget, stop)))?;
        // a stop set in the work since it was last asked is no success either
        stop.check()?;
        Ok(made)
    }

    fn from_parts_by(parts: NetParts, mut spend: Option<&mut Spend<'_>>) -> Result<Self, NetError> {
        let NetParts {
            blend,
            tolerance,
            fit,
            joints,
            claims,
            net,
            revolved,
            reserve,
        } = parts;
        if let Some(spend) = &spend {
            spend.stop.check()?;
        }
        if let Some(along) = revolved {
            return Self::revolved_from(
                &blend, along, tolerance, fit, &joints, &claims, &net, spend,
            );
        }
        let ku = net.knot_vector(ParamAxis::U);
        // the spans (`degree` knots each) and the joints, walked until the certificates
        let spans = ku.knots().len() / ku.degree().max(1);
        walk(&mut spend, spans + joints.len())?;
        if ku.degree() == walled::DEGREE && fit == NetFit::Exact {
            walk(&mut spend, blend.spine().numbers())?;
        }
        // the Hermite net's degree, or the walled net's on a walled blend (decided from the
        // definition and the run, as the build decides it)
        let walled = |t0: f64, t1: f64| {
            Extent1d::new(t0, t1).is_some_and(|a| fit == NetFit::Exact && blend.walled(a).is_some())
        };
        let ends = span_ends(ku.knots(), ku.degree())
            .filter(|e| match ku.degree() {
                HERMITE_DEGREE => true,
                walled::DEGREE => {
                    matches!((e.first(), e.last()), (Some(&a), Some(&b)) if walled(a, b))
                }
                _ => false,
            })
            .ok_or(NetError::Parts(PartsCause::Spans))?;
        let (Some(&t0), Some(&t1)) = (ends.first(), ends.last()) else {
            return Err(NetError::Parts(PartsCause::Spans));
        };
        let along = Extent1d::new(t0, t1).ok_or(NetError::Refused)?;
        check(&blend, along, tolerance, fit)?;
        if let Section::Smooth { order, .. } = blend.section()
            && fit != NetFit::Exact
        {
            return Err(NetError::ContactNeedsExact { fit, order });
        }
        let kv = net.knot_vector(ParamAxis::V);
        let is = |l: &Layout| {
            let (degree, knots) = l.knots();
            kv.degree() == degree && kv.knots() == knots
        };
        let layout = match blend.layout() {
            Layout::Arc => [Layout::Arc, Layout::TwoArcs].into_iter().find(is),
            l => Some(l).filter(is),
        }
        .filter(|_| net.is_rational())
        .ok_or(NetError::Parts(PartsCause::Section))?;
        if claims.len() + 1 != ends.len() {
            return Err(NetError::Parts(PartsCause::ProofCount));
        }
        let how = how_of(&claims).ok_or(NetError::Parts(PartsCause::Proof))?;
        // a held chamfer's net is sampled whoever builds it (row PF5550): a net of one
        // decided as certified is no build's, whether a span claims a certificate or every
        // span is unproven for a certified build's reason (budget, floor, series, break), and
        // either would restart the certified fitter on an edit (`edited` cuts new spans by
        // the net's own method), whose series holds the feet's lengths still
        if blend.held_along() && how == How::Certified {
            return Err(NetError::Parts(PartsCause::Proof));
        }
        // the proofs are the last part: until then a certified span's bound is not known
        let spans = ends
            .windows(2)
            .zip(claims)
            .map(|(w, claim)| {
                let proof = match claim {
                    SpanClaim::Certified => SpanProof::Certified {
                        bound: f64::INFINITY,
                    },
                    SpanClaim::Unproven { sampled, why } => SpanProof::Unproven { sampled, why },
                    SpanClaim::Closing { gap, sampled } => SpanProof::Closing { gap, sampled },
                };
                match w {
                    [a, b] => SpanBound::new(*a, *b, proof).ok_or(NetError::Refused),
                    _ => Err(NetError::Refused),
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let mut n = Self {
            blend,
            along,
            tolerance,
            fit,
            layout,
            spans,
            joints,
            how,
            // a record holds no leader yet: its parts are a Hermite or a walled net's
            leader: Leader::Spine,
            net,
            owed: None,
            foot: Foot(None),
            coarse: None,
            reserve: None,
        };
        let open = n.open(along).ok_or(NetError::Parts(PartsCause::Proof))?;
        let at = JointsAt::of(open, &n.joints).map_err(|_| NetError::Parts(PartsCause::Joint))?;
        let kept = at.as_ref().map_or_else(Vec::new, JointsAt::all);
        // (the ends rise: `span_ends`)
        let placed = |j: &NetJoint| {
            let at = ends.partition_point(|e| *e < j.t);
            ends.get(at) == Some(&j.t)
        };
        if kept != n.joints || !at.iter().flat_map(|a| &a.inside).all(placed) {
            return Err(NetError::Parts(PartsCause::Joint));
        }
        let bounds = n
            .proved(open, at.as_ref(), Radii::Common, spend.as_deref_mut())
            .map_err(|e| match e {
                // a joint with no crossing, cut support or enclosed sections to prove it by
                NetError::Joint { t } => NetError::NotProved {
                    t: [t, t],
                    bound: f64::INFINITY,
                },
                e => e,
            })?;
        for (s, b) in n.spans.iter_mut().zip(bounds) {
            if let (SpanProof::Certified { bound }, Some(b)) = (&mut s.proof, b) {
                *bound = b;
            }
        }
        // the coarse net is a function of the certified one and the reserve: made again
        match (reserve, spend) {
            (Some(r), Some(spend)) => n.coarsened_by(r, Some(spend)),
            (Some(r), None) => Ok(n.coarsened(r)),
            (None, _) => Ok(n),
        }
    }

    /// A revolution net's parts ([`NetParts::revolved`]): the net is exact from the
    /// definition, so it is built again over its run and must be the one read, to the bit,
    /// with every span claimed certified; its bounds are the build's. Today's build and the
    /// one before row `PF9133` ([`revolve::Writer`]) are each tried by themselves, so a net of
    /// either writer reads back at any tolerance that writer kept; where neither is the net
    /// read, the cause is today's. Each claimed span is paid from `spend` before a writer builds
    /// it; what ends there is the cause.
    #[expect(clippy::too_many_arguments, reason = "the net's parts, and the work")]
    fn revolved_from(
        blend: &Blend,
        along: Extent1d,
        tolerance: f64,
        fit: NetFit,
        joints: &[NetJoint],
        claims: &[SpanClaim],
        net: &NurbsSurface<3>,
        mut spend: Option<&mut Spend<'_>>,
    ) -> Result<Self, NetError> {
        if fit != NetFit::Exact || !joints.is_empty() {
            return Err(NetError::Parts(PartsCause::Section));
        }
        // A writer's spans are the quarter turns the run meets, but for one at each end it may run
        // on. A run of more is told before its arcs are built, which no record's length bounds.
        let quarters = along.length() / core::f64::consts::FRAC_PI_2;
        if quarters > claims.len() as f64 + 2.0 && blend.revolves(along) {
            return Err(NetError::Parts(PartsCause::ProofCount));
        }
        let mut read = |writer| {
            if let Some(spend) = spend.as_deref_mut() {
                claims.iter().try_for_each(|_| spend.pay())?;
            }
            let mut built = blend
                .revolved_by(along, tolerance, writer)?
                .ok_or(NetError::Parts(PartsCause::Section))?;
            if built.spans.len() != claims.len() {
                return Err(NetError::Parts(PartsCause::ProofCount));
            }
            if claims.iter().any(|c| *c != SpanClaim::Certified) {
                return Err(NetError::Parts(PartsCause::Proof));
            }
            if built.net != *net {
                return Err(NetError::Parts(PartsCause::Spans));
            }
            // the same numbers: the one read also has what its record says of its sides
            built.net = net.clone();
            Ok(built)
        };
        let ended = |e: &NetError| matches!(e, NetError::Exhausted(_) | NetError::Stopped);
        match read(revolve::Writer::Now) {
            Err(now) if !ended(&now) => read(revolve::Writer::SpanPastQuarter)
                .map_err(|old| if ended(&old) { old } else { now }),
            read => read,
        }
    }

    /// The bound of each certified span, proved from the net's stored rows as its build did:
    /// region by region between the joints `at` of the run `open`, with the region's
    /// allowance and what the span owes its joints, their boxes proved again too. Each
    /// certificate is paid from `spend` before it is made, where one is given.
    fn proved(
        &self,
        open: Extent1d,
        at: Option<&JointsAt>,
        radii: Radii,
        mut spend: Option<&mut Spend<'_>>,
    ) -> Result<Vec<Option<f64>>, NetError> {
        let claimed = |p: SpanProof| matches!(p, SpanProof::Certified { .. });
        let mut out = vec![None; self.spans.len()];
        if !self.spans.iter().any(|s| claimed(s.proof)) {
            return Ok(out);
        }
        if self.degree() != HERMITE_DEGREE {
            // a walled net, proved by its closed form's certificate (from_parts routed it)
            return self
                .walled_proved(spend)?
                .ok_or(NetError::Parts(PartsCause::Spans));
        }
        corrected_read(&self.blend, &mut spend)?;
        let (regions, owed) = match at {
            Some(a) => {
                let joints = a
                    .all()
                    .iter()
                    .map(|j| {
                        if let Some(spend) = spend.as_deref_mut() {
                            spend.pay()?;
                        }
                        joint_proved(&self.blend, j, &mut spend)
                    })
                    .collect::<Result<_, _>>()?;
                (
                    a.regions(&self.blend, open, spend.as_deref_mut())?,
                    joints_owed(&self.blend, self.layout, joints, open, spend.as_deref_mut())?,
                )
            }
            None => (vec![(self.blend.clone(), open)], Vec::new()),
        };
        let mut memo = SectionMemo::new();
        // the region and the upper end of the span before, whose knot is the next one's lower
        let mut last: Option<(usize, Knot)> = None;
        let mut previous = None;
        for (slot, span) in out.iter_mut().zip(self.laid()) {
            if !claimed(span.proof) {
                continue;
            }
            let [a, b] = span.t;
            let over = |bound: f64| NetError::NotProved { t: [a, b], bound };
            // the first region that holds the span: they follow one another
            let k = regions.partition_point(|(_, run)| run.max() < b);
            let Some((blend, run)) = regions.get(k).filter(|(_, run)| run.min() <= a) else {
                return Err(NetError::Parts(PartsCause::Joint));
            };
            let frame = mitre::frame(blend, self.layout);
            let allow = self.fit.allowance(self.tolerance, *run, a, b);
            // The record stores the homogeneous rows, not a version of
            // their certificate. Different proved bounds can change the
            // slack available to coarsening. Match the original rows per
            // span, since an edit can keep spans from an earlier writer.
            // Compatibility read only. The existing record format has
            // no method tag. A mixed edit may no longer match either
            // generated row set. In that case the current proof, or the
            // four-foot proof for an older record, must verify the actual
            // rows. New construction never switches proof methods.
            let idle = Stop::new();
            let stop = spend.as_deref().map_or(&idle, |s| s.stop);
            let mut verify = |method: Option<&mitre::Mitre>, cache: &mut Option<(usize, Knot)>| {
                if let Some(spend) = spend.as_deref_mut() {
                    spend.pay()?;
                }
                let mut at_knot = |t| {
                    knot_with(
                        blend,
                        self.layout,
                        t,
                        &mut memo,
                        How::Certified,
                        method,
                        radii,
                        stop,
                    )
                    .map_err(|e| match e {
                        NetError::EnclosuresApart { .. } | NetError::Stopped => e,
                        _ => over(f64::INFINITY),
                    })
                };
                let lo = match cache.take() {
                    Some((r, n)) if r == k && n.t == a => n,
                    _ => at_knot(a)?,
                };
                let hi = at_knot(b)?;
                let same = frame.is_none() || span.rows == coefs(&lo, &hi);
                let proof = certify_with(
                    blend,
                    self.layout,
                    [&lo, &hi],
                    &span.rows,
                    allow,
                    &mut memo,
                    method,
                    radii,
                );
                *cache = Some((k, hi));
                match proof {
                    Cert::Within(bound) | Cert::Refine { bound, .. } => Ok((bound, same)),
                    Cert::Over(bound) => Err(over(bound)),
                    Cert::Failed(_) => Err(over(f64::INFINITY)),
                    Cert::Apart => Err(NetError::EnclosuresApart { t: [a, b] }),
                }
            };
            let current = verify(frame.as_ref(), &mut last);
            let bound = match current {
                Ok((bound, true)) => bound,
                _ if frame.is_some() => match verify(None, &mut previous) {
                    Ok((bound, true)) => bound,
                    // which writer's rows they are is not told: no bound, not the current one
                    Err(e @ (NetError::Exhausted(_) | NetError::Stopped)) => return Err(e),
                    old => current.or(old)?.0,
                },
                other => other?.0,
            };
            let beside = at.map_or(0..0, |j| j.beside(k));
            *slot = Some(with_owed(bound, span.t, beside, &owed));
        }
        Ok(out)
    }

    /// The net of a round held on an edge ([`Blend::with_hold_line`]), `net` made elsewhere: along
    /// the edge's parameter over `along` by 0 to 1 across, the first support's side at 0. Each span
    /// is [`Undecided::Sampled`] with the largest distance from the round found at samples, so
    /// [`Self::bound`] has none to give.
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] for a tolerance or run that is not finite and above zero;
    /// [`NetError::HoldLine`] for a blend held on no edge, a net of another form, and one farther
    /// from the round than `tolerance` at a sample; [`NetError::Net`] where the net has no point
    /// there; [`NetError::Stopped`] and [`NetError::Exhausted`].
    pub fn from_hold_line(
        blend: Blend,
        along: Extent1d,
        tolerance: f64,
        net: NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NetError> {
        run_holds(along, tolerance, NetFit::Exact)?;
        let why = Undecided::Sampled;
        let spans = blend
            .held_net_off(along, tolerance, &net, budget, stop)?
            .into_iter()
            .map(|([a, b], sampled)| {
                SpanBound::new(a, b, SpanProof::Unproven { sampled, why }).ok_or(NetError::Refused)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let layout = blend.layout();
        Ok(Self {
            blend,
            along,
            tolerance,
            fit: NetFit::Exact,
            layout,
            spans,
            joints: Vec::new(),
            how: How::Sampled,
            leader: Leader::Spine,
            net,
            owed: None,
            foot: Foot(None),
            coarse: None,
            reserve: None,
        })
    }

    /// The part of the run `along` its allowance is measured over: `along` less the closing
    /// pieces an edit to it keeps at its ends. `None` where that is empty.
    fn open(&self, along: Extent1d) -> Option<Extent1d> {
        let (t0, t1) = (along.min(), along.max());
        let is_open = |s: &&SpanBound| {
            let (a, b) = (s.along.min(), s.along.max());
            let kept = t0 <= a && b <= t1 && matches!(s.proof, SpanProof::Closing { .. });
            a < t1 && t0 < b && !kept
        };
        let lo = if t0 < self.along.min() {
            t0
        } else {
            self.spans.iter().find(is_open)?.along.min().max(t0)
        };
        let hi = if t1 > self.along.max() {
            t1
        } else {
            self.spans.iter().rev().find(is_open)?.along.max().min(t1)
        };
        Extent1d::new(lo, hi)
    }

    /// The blend.
    #[must_use]
    pub const fn blend(&self) -> &Blend {
        &self.blend
    }

    /// The run of spine parameters.
    #[must_use]
    pub const fn along(&self) -> Extent1d {
        self.along
    }

    /// The tolerance asked.
    #[must_use]
    pub const fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// The fit the net was built with.
    #[must_use]
    pub const fn fit(&self) -> NetFit {
        self.fit
    }

    /// The net the faces read: the coarse net where [`Self::coarsened`] merged spans, else
    /// the certified one ([`Self::hermite`]).
    #[must_use]
    pub fn net(&self) -> &NurbsSurface<3> {
        self.coarse.as_ref().map_or(&self.net, |c| &c.surface)
    }

    /// The certified net, span by span as [`Self::spans`]: what a record stores
    /// ([`NetParts::net`]).
    #[must_use]
    pub const fn hermite(&self) -> &NurbsSurface<3> {
        &self.net
    }

    /// How far [`Self::net`] stands from the certified net at most, every rounding counted:
    /// `0` where no span was merged. Every bound the net reports includes it.
    #[must_use]
    pub fn removed(&self) -> f64 {
        self.coarse.as_ref().map_or(0.0, |c| c.removed)
    }

    /// The reserve [`Self::coarsened`] was asked to leave, `None` where it was not asked.
    #[must_use]
    pub const fn reserve(&self) -> Option<f64> {
        self.reserve
    }

    /// The net with its spans merged where the merge fits the bound budget (row PF2287,
    /// module `coarse`): for each certified span its allowance less its bound, less
    /// `reserve` (what the net's readers add to its bound), the least of these over the net.
    /// The spans and their certificates stay as built; [`Self::net`] is the coarse net and
    /// [`Self::removed`] how far it moved, added to every bound.
    ///
    /// The net is kept as it is (with the reserve recorded) where the budget is not positive,
    /// or the net is the pin's sampled fit, led by the arcs map, not cubic along `u` (a walled
    /// net), or has a span not certified but a closing piece. Every run end, spine break and
    /// knot, rail joint and closing piece's end stays a span end. The result is a function of
    /// the certified net and `reserve` alone, so a record that stores both reads back the same
    /// net to the bit ([`Self::from_parts`]). A reserve not finite and positive or zero
    /// coarsens nothing and records none.
    #[must_use]
    pub fn coarsened(&self, reserve: f64) -> Self {
        // unpaid, the proof ends with the geometry's answer alone
        self.coarsened_by(reserve, None).unwrap_or_else(|_| Self {
            coarse: None,
            reserve: None,
            ..self.clone()
        })
    }

    /// [`Self::coarsened`], its proof paid from `spend` where one is given.
    ///
    /// # Errors
    ///
    /// [`NetError::Stopped`] and [`NetError::Exhausted`], of `spend` alone: a net the geometry
    /// lets no span merge in is kept fine, and is no error.
    fn coarsened_by(
        &self,
        reserve: f64,
        mut spend: Option<&mut Spend<'_>>,
    ) -> Result<Self, NetError> {
        let mut out = Self {
            coarse: None,
            reserve: None,
            ..self.clone()
        };
        // (a round held on an edge has no span to merge, and its record holds no reserve)
        if !(reserve >= 0.0) || !reserve.is_finite() || !self.blend.two_sided() {
            return Ok(out);
        }
        out.coarse = match self.slack(reserve, spend.as_deref_mut())? {
            Some(slack) => self.coarse_net(slack, spend)?,
            None => None,
        };
        out.reserve = Some(reserve);
        Ok(out)
    }

    /// How far [`Self::coarsened`] may move the net's spans: the least over them of what the
    /// allowance leaves of the bound, less `reserve`. `None` where the net is one it leaves as it
    /// is, or a span has no bound to read it from.
    ///
    /// # Errors
    ///
    /// Those of [`Self::coarsened_by`].
    fn slack(&self, reserve: f64, spend: Option<&mut Spend<'_>>) -> Result<Option<f64>, NetError> {
        let unproven = |s: &SpanBound| matches!(s.proof, SpanProof::Unproven { .. });
        if self.how != How::Certified
            || self.leader != Leader::Spine
            || self.degree() != HERMITE_DEGREE
            || self.spans.iter().any(unproven)
        {
            return Ok(None);
        }
        let Some(open) = self.open(self.along) else {
            return Ok(None);
        };
        // The slack is what the bounds of [`Radii::Apart`] leave, on writing and on reading:
        // nets were stored coarsened by those, and a record names no method, so a tighter bound
        // would merge other spans than the saved face has. None where those prove a span not.
        // perf: a second certificate of each span, one an edit kept too, on a coarsened round of a
        // plane and a cylinder: a net has no place for the bounds it does not report
        let apart = if by_normals(&self.blend, self.layout) {
            let Ok(at) = JointsAt::of(open, &self.joints) else {
                return Ok(None);
            };
            match self.proved(open, at.as_ref(), Radii::Apart, spend) {
                Ok(bounds) => Some(bounds),
                Err(e @ (NetError::Stopped | NetError::Exhausted(_))) => return Err(e),
                Err(_) => return Ok(None),
            }
        } else {
            None
        };
        let mut slack = f64::INFINITY;
        for (i, s) in self.spans.iter().enumerate() {
            let SpanProof::Certified { bound } = s.proof else {
                continue;
            };
            let bound = match &apart {
                Some(b) => b.get(i).copied().flatten(),
                None => Some(bound),
            };
            let Some(bound) = bound else {
                return Ok(None);
            };
            let (a, b) = (s.along.min(), s.along.max());
            let allow = self.fit.allowance(self.tolerance, open, a, b);
            slack = slack.min(round_down(round_down(allow - bound) - reserve));
        }
        Ok(Some(slack))
    }

    /// The net's spans merged where that moves them no more than `slack`; `None` where none are.
    ///
    /// # Errors
    ///
    /// Those of [`Self::coarsened_by`].
    fn coarse_net(
        &self,
        slack: f64,
        mut spend: Option<&mut Spend<'_>>,
    ) -> Result<Option<coarse::Coarse>, NetError> {
        if !(slack > 0.0) || !slack.is_finite() {
            return Ok(None);
        }
        let spine = self.blend.spine();
        let own = self.spans.len() + self.joints.len();
        walk(&mut spend, spine.numbers() + own)?;
        // the ends that stay, in order (every spine knot inside the run is among its cuts)
        let mut stay = cuts(spine, self.along);
        stay.extend(self.joints.iter().map(|j| j.t));
        let laid: Vec<Laid> = self.laid().collect();
        // a contact line that runs on straight with no step in its curvature keeps the span that
        // holds it so (row PF7661)
        stay.extend(laid.windows(2).filter_map(|w| match w {
            [a, b] => run_on::smooth_beside(a, b),
            _ => None,
        }));
        // (the two zeros are one end)
        for t in &mut stay {
            *t += 0.0;
        }
        stay.sort_by(f64::total_cmp);
        let keep = |t: f64| {
            let at = stay.partition_point(|s| *s < t);
            stay.get(at) == Some(&t)
        };
        let Some(spans) = coarse::coarsen(laid, slack, keep, &mut || walk(&mut spend, 1))? else {
            return Ok(None);
        };
        if spans.len() == self.spans.len() {
            return Ok(None);
        }
        let removed = spans.iter().fold(0.0_f64, |m, s| m.max(s.moved));
        let rows = spans.iter().map(|s| (s.t, s.rows.as_slice()));
        let sides = self.kept_sides(self.along);
        let surface = surface_of(self.layout, HERMITE_DEGREE, rows, sides).ok();
        Ok(surface.map(|surface| coarse::Coarse { surface, removed }))
    }

    /// How the net's `u` runs along the spine: the spine parameter itself, or on a revolution
    /// net its angle's arcs parameter ([`Blend::to_nurbs_revolved`]).
    #[must_use]
    pub const fn leader(&self) -> Leader {
        self.leader
    }

    /// The run of a revolution net, which its parts store ([`NetParts::revolved`]); `None`
    /// for the Hermite net, whose run is its `u` knots'.
    #[must_use]
    pub fn revolved_run(&self) -> Option<Extent1d> {
        (self.leader != Leader::Spine).then_some(self.along)
    }

    /// The spans in order, each with its certificate.
    #[must_use]
    pub fn spans(&self) -> &[SpanBound] {
        &self.spans
    }

    /// The rail joints the net meets, in order, one at an end of its run included: each cuts
    /// the support its spans beside it are read from ([`Blend::to_nurbs_across`]).
    #[must_use]
    pub fn joints(&self) -> &[NetJoint] {
        &self.joints
    }

    /// The net's degree along `u`: the Hermite net's 3, or the walled net's.
    fn degree(&self) -> usize {
        self.net.knot_vector(ParamAxis::U).degree()
    }

    /// What the net owes ([`Owed::PinRetry`] where a walled net's fit took the pin's retry,
    /// RD80); `None` where nothing.
    #[must_use]
    pub const fn owed(&self) -> Option<Owed> {
        self.owed
    }

    /// A walled net's plane foot as its fit gave it ([`Blend::to_nurbs_walled`]): the offset
    /// of the spine as one compact quintic, each knot as many times as the fit holds it,
    /// where the net stores the same curve in Bézier form (every inner span end a knot
    /// `degree` times). The pin's rail on the plane (`wall_and_plane_round` replaces the
    /// traced rail by this row). `None` for every other net, and for a net read back.
    #[must_use]
    pub fn walled_foot(&self) -> Option<&std::sync::Arc<NurbsCurve<3>>> {
        self.foot.0.as_ref()
    }

    /// The spans in order as stored, read from the net's rows.
    fn laid(&self) -> impl DoubleEndedIterator<Item = Laid> + '_ {
        let cols = self.layout.controls();
        let degree = self.degree();
        // every net is built from its homogeneous points
        let (wp, w) = match (self.net.weighted_points(), self.net.weights()) {
            (Some(wp), Some(w)) => (wp.points(), w.points()),
            _ => (&[][..], &[][..]),
        };
        let row = move |i: usize| -> Vec<Hom<f64>> {
            let at = i * cols..(i + 1) * cols;
            (wp.get(at.clone()).unwrap_or_default().iter())
                .zip(w.get(at).unwrap_or_default())
                .map(|(&[x, y, z], &w)| [x, y, z, w])
                .collect()
        };
        self.spans.iter().enumerate().map(move |(i, s)| Laid {
            t: [s.along.min(), s.along.max()],
            rows: (0..=degree).map(|k| row(degree * i + k)).collect(),
            proof: s.proof,
        })
    }

    /// The largest certified bound when every span is certified; `None` where one is not,
    /// a closing piece's included ([`BlendNet::backward`] bounds that only backward).
    #[must_use]
    pub fn bound(&self) -> Option<f64> {
        self.with_removed(certified(self.spans.iter(), false))
    }

    /// `b` and how far the coarse net moved ([`Self::removed`]), summed rounding up.
    fn with_removed(&self, b: Option<f64>) -> Option<f64> {
        let r = self.removed();
        b.map(|b| {
            if r == 0.0 {
                b
            } else {
                (Ivl::from(b) + Ivl::from(r)).hi
            }
        })
    }

    /// The largest certified bound over the spans before the closing pieces: `Some` where
    /// every span is certified or closing.
    #[must_use]
    pub fn bound_open(&self) -> Option<f64> {
        self.with_removed(certified(self.spans.iter(), true))
    }

    /// [`Self::bound`] (with `open`, [`Self::bound_open`]) over the spans that meet `over`
    /// alone: the part of the net a face keeps where the net runs on past the face's ends,
    /// only so the face's cut there lies on it (row `PF1008`). A span that only touches
    /// `over` at an end is left out.
    #[must_use]
    pub fn bound_over(&self, over: Extent1d, open: bool) -> Option<f64> {
        let meets = |s: &&SpanBound| s.along.min() < over.max() && s.along.max() > over.min();
        self.with_removed(certified(self.spans.iter().filter(meets), open))
    }

    /// Over the closing pieces ([`SpanProof::Closing`]), the largest backward bound: how far
    /// their balls stand from tangent to both supports, half the offset points' gap. `None`
    /// where the net has no closing piece.
    #[must_use]
    pub fn backward(&self) -> Option<f64> {
        self.spans
            .iter()
            .filter_map(|s| match s.proof {
                SpanProof::Closing { gap, .. } => Some(0.5 * gap),
                _ => None,
            })
            .reduce(f64::max)
    }

    /// Where the net stands far out ([`FAR_REACH`] times its extent from the origin) and
    /// every span is certified or stopped at the bisection floor ([`Undecided::Floor`]), at
    /// least one: the largest of the certified bounds and the floor spans' sampled
    /// distances. Not a bound (row `MR1z`): far out the knots' station boxes carry the
    /// world's rounding, which the floor cannot halve, so the caller records it as sampled
    /// (`Owed::FarNetSpan`). `None` in place, or where any span stopped for another cause.
    #[must_use]
    pub fn far_sampled(&self) -> Option<f64> {
        let mut most = 0.0_f64;
        let mut floor = false;
        for s in &self.spans {
            match s.proof {
                SpanProof::Certified { bound } => most = most.max(bound),
                SpanProof::Unproven {
                    sampled,
                    why: Undecided::Floor,
                } if sampled.is_finite() => {
                    floor = true;
                    most = most.max(sampled);
                }
                _ => return None,
            }
        }
        self.with_removed((floor && self.is_far()).then_some(most))
    }

    /// In place, over the spans that meet `over` ([`Self::bound_over`]; with `open`, a closing
    /// piece left out): where every span is certified or stopped at the bisection floor
    /// ([`Undecided::Floor`]) with a finite sampled distance within `tol`, the net's fit
    /// tolerance, at least one of them, the largest of the certified bounds and the floor
    /// spans' sampled distances. Not a bound: the caller records it as sampled
    /// (`Owed::NetSpanFloor`, the pin's `gn_certify_span_reusing`, which samples the span). A
    /// net far out is [`Self::far_sampled`]'s; `None` there, and where any span stopped for
    /// another cause or sampled past `tol`.
    #[must_use]
    pub fn floor_sampled_over(&self, over: Extent1d, open: bool, tol: f64) -> Option<f64> {
        if self.is_far() {
            return None;
        }
        let meets = |s: &&SpanBound| s.along.min() < over.max() && s.along.max() > over.min();
        let mut most = 0.0_f64;
        let mut floor = false;
        for s in self.spans.iter().filter(meets) {
            match s.proof {
                SpanProof::Certified { bound } => most = most.max(bound),
                SpanProof::Closing { .. } if open => {}
                SpanProof::Unproven {
                    sampled,
                    why: Undecided::Floor,
                } if sampled.is_finite() && sampled <= tol => {
                    floor = true;
                    most = most.max(sampled);
                }
                _ => return None,
            }
        }
        self.with_removed(floor.then_some(most))
    }

    /// Whether a span over the net's `u` in `over` (the whole net for `None`) stopped at the
    /// bisection floor ([`Undecided::Floor`]) and so is not certified, whatever its sampled
    /// distance.
    #[must_use]
    pub fn stops_at_floor(&self, over: Option<Extent1d>) -> bool {
        let meets = |s: &SpanBound| {
            let u = s.uv.x_interval();
            over.is_none_or(|o| u.min() < o.max() && u.max() > o.min())
        };
        self.spans.iter().any(|s| {
            matches!(
                s.proof,
                SpanProof::Unproven {
                    why: Undecided::Floor,
                    ..
                }
            ) && meets(s)
        })
    }

    /// Where the net was built by the pin's sampled fit ([`Blend::to_nurbs_sampled`]): the
    /// largest of its spans' sampled distances. Not a bound; the caller records it as
    /// sampled (`Owed::TraceAtSeam`). `None` for a certified net.
    #[must_use]
    pub fn sampled(&self) -> Option<f64> {
        (self.how == How::Sampled).then(|| self.largest_sampled())
    }

    /// Where the net was built under [`scx_num::Proofs::Defer`] ([`Blend::to_nurbs_deferred`])
    /// by the sampled fit: the largest of its spans' estimates (each the pin's
    /// `SAMPLED_SAFETY` times its largest sampled distance, the pin's `sampled_span_error`;
    /// row PF3494), not a bound, and the basis a record of it carries ([`Basis::Deferred`], the span
    /// certificates skipped). `None` for a net built otherwise, an exact net built under
    /// Defer included.
    #[must_use]
    pub fn deferred(&self) -> Option<(f64, Basis)> {
        (self.how == How::Deferred).then(|| {
            (
                self.largest_sampled(),
                Basis::Deferred {
                    owed: Owed::BlendNet,
                },
            )
        })
    }

    /// Whether the net is a sampled one ([`Self::sampled`], [`Self::deferred`]) with a span kept
    /// over its allowance, where no more halvings brought it under: the caller records its gap
    /// as `Owed::NetOverTolerance`.
    #[must_use]
    pub fn is_over_tolerance(&self) -> bool {
        self.how.samples() && self.spans.iter().any(|s| self.is_over(s))
    }

    /// Whether the span `s` is kept over its allowance.
    fn is_over(&self, s: &SpanBound) -> bool {
        match s.proof {
            SpanProof::Unproven { sampled, .. } => {
                let (a, b) = (s.along.min(), s.along.max());
                let allow = self.fit.allowance(self.tolerance, self.along, a, b);
                !(sampled <= allow)
            }
            SpanProof::Certified { .. } | SpanProof::Closing { .. } => false,
        }
    }

    /// The part of the net's run about `along` that ends short of every span kept over its allowance
    /// ([`Self::is_over_tolerance`]) wholly outside `along`: what is left of a net run on past a
    /// face's ends where it lost its walls there. `None` where there is no such span.
    #[must_use]
    pub fn clear_about(&self, along: Extent1d) -> Option<Extent1d> {
        let (mut lo, mut hi) = (self.along.min(), self.along.max());
        for s in self.spans.iter().filter(|s| self.is_over(s)) {
            if s.along.max() <= along.min() {
                lo = lo.max(s.along.max());
            } else if s.along.min() >= along.max() {
                hi = hi.min(s.along.min());
            }
        }
        let cut = self.how.samples() && (lo > self.along.min() || hi < self.along.max());
        cut.then(|| Extent1d::new(lo, hi)).flatten()
    }

    /// The run of the net's spans that meet `over`: `over` grown to their ends.
    #[must_use]
    pub fn spans_about(&self, over: Extent1d) -> Option<Extent1d> {
        (self.spans.iter().map(|s| s.along))
            .filter(|s| s.min() < over.max() && s.max() > over.min())
            .reduce(Extent1d::union)
    }

    /// How far an over-tolerance net ([`Self::is_over_tolerance`]) stands from the blend, the
    /// largest of its spans' sampled distances; `None` for one within its tolerance.
    #[must_use]
    pub fn overrun(&self) -> Option<f64> {
        self.is_over_tolerance().then(|| self.largest_sampled())
    }

    /// The largest of the spans' sampled distances (a certified span's bound where one is
    /// certified); infinite where one is not a number.
    fn largest_sampled(&self) -> f64 {
        self.spans
            .iter()
            .map(|s| match s.proof {
                SpanProof::Unproven { sampled, .. } | SpanProof::Closing { sampled, .. } => sampled,
                SpanProof::Certified { bound } => bound,
            })
            .fold(
                0.0_f64,
                |m, x| if x.is_nan() { f64::INFINITY } else { m.max(x) },
            )
    }

    /// Whether the net's control points stand more than [`FAR_REACH`] times their extent
    /// from the origin: where their world coordinates round at a size the net's own does
    /// not explain.
    #[must_use]
    pub fn is_far(&self) -> bool {
        let points = self.net.points().points().iter();
        Extent3d::hull(points.map(|&p| Point3::from(p))).is_some_and(|b| {
            let (extent, reach) = (b.max_length(), b.max_dimension());
            extent.is_finite() && extent > 0.0 && reach > FAR_REACH * extent
        })
    }

    /// An interval holding the equal-area weight of its Gⁿ section (the pin's thumbweight)
    /// at every station of the net: the hull of each span's, from the series its certificate
    /// reads (the pin's `recertify_with_thumbweight`). It is worked out again on each call.
    /// `None` for another section or fullness, a net with joints or a span not certified
    /// (sampled, unproven, a closing piece), and where a span's weight is not decided.
    #[must_use]
    pub fn thumbweight(&self) -> Option<Ivl> {
        let Layout::Smooth { order: n, .. } = self.layout else {
            return None;
        };
        if self.how != How::Certified || !self.joints.is_empty() {
            return None;
        }
        let mut memo = SectionMemo::new();
        let mut hull: Option<Ivl> = None;
        let mut last: Option<Knot> = None;
        for span in self.laid() {
            if !matches!(span.proof, SpanProof::Certified { .. }) {
                return None;
            }
            let [a, b] = span.t;
            let at = |t: f64, memo: &mut SectionMemo| {
                knot(
                    &self.blend,
                    self.layout,
                    t,
                    memo,
                    How::Certified,
                    &Stop::new(),
                )
                .ok()
            };
            let lo = match last.take() {
                Some(k) if k.t == a => k,
                _ => at(a, &mut memo)?,
            };
            let hi = at(b, &mut memo)?;
            let w = span_weight(&self.blend, n, &lo, &hi, &mut memo)?;
            hull = Some(hull.map_or(w, |h| h.hull(w)));
            last = Some(hi);
        }
        hull
    }

    /// The first unproven span's cause, `None` when every span is certified.
    #[must_use]
    pub fn undecided(&self) -> Option<Undecided> {
        self.spans.iter().find_map(|s| match s.proof {
            SpanProof::Unproven { why, .. } => Some(why),
            SpanProof::Certified { .. } | SpanProof::Closing { .. } => None,
        })
    }

    /// The net run on over the closing pieces `closes` ([`Blend::tangent_close`]), each
    /// beginning where the net ends (or ending where it begins): every piece cut into
    /// [`CLOSE_SPANS`] spans (fewer where a stored row would be one point, rows PF2141 and
    /// PF3893, [`close_knots`]), their sections built from the piece's feet
    /// ([`SpanProof::Closing`], research 80 `BL52d`).
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] where the net crosses rail joints and ends on another, or a piece
    /// does not begin at an end of the net or runs back over it, or is too short to cut; [`NetError::Station`] where a piece's feet have no section; those of the
    /// net's build.
    pub fn closed(&self, closes: &[TangentClose]) -> Result<Self, NetError> {
        self.closed_fine(closes).map(|n| self.coarsened_as(n))
    }

    /// `net` coarsened with this net's reserve, where this one was ([`Self::coarsened`]).
    fn coarsened_as(&self, net: Self) -> Self {
        match self.reserve {
            Some(r) => net.coarsened(r),
            None => net,
        }
    }

    /// [`Self::closed`] before it is coarsened.
    fn closed_fine(&self, closes: &[TangentClose]) -> Result<Self, NetError> {
        two_sided(&self.blend)?;
        if self.leader != Leader::Spine && !closes.is_empty() {
            // a revolution net's stations are one section turned, so its supports never
            // close: no tangent close meets its run
            return Err(NetError::Refused);
        }
        // a joined net's runs are each the blend cut to its own side of every joint's line
        // (research 80 `BL45e`): a piece at an end of the net runs on from the run there. A
        // net with joints inside that has one at its own end too is refused (row PF9555)
        let at = JointsAt::of(self.along, &self.joints)?;
        let runs = match &at {
            Some(at) if !at.inside.is_empty() => {
                if at.start.is_some() || at.end.is_some() {
                    return Err(NetError::Refused);
                }
                at.regions(&self.blend, self.along, None)?
            }
            _ => Vec::new(),
        };
        let mut done: Vec<Laid> = self.laid().collect();
        let mut memo = SectionMemo::new();
        let mut along = self.along;
        for c in closes {
            let [t0, t1] = c.t();
            let (first, last) = (along.min(), along.max());
            let at_end = t0 == last && t1 > last;
            let at_start = t0 == first && t1 < first;
            if !(at_end || at_start) {
                return Err(NetError::Refused);
            }
            let run = if at_end { runs.last() } else { runs.first() };
            let blend = run.map_or(&self.blend, |(b, _)| b);
            let mut from = knot(blend, self.layout, t0, &mut memo, self.how, &Stop::new())?;
            // the piece starts on the row the net stores
            let row = if at_end {
                done.last().and_then(|s| s.rows.last())
            } else {
                done.first().and_then(|s| s.rows.first())
            };
            from.q.clone_from(row.ok_or(NetError::Refused)?);
            let ks = close_knots(blend, self.layout, c, &from, at_end, self.tolerance)?;
            let degree = self.degree();
            let mut spans: Vec<Laid> = ks
                .windows(2)
                .filter_map(|w| match w {
                    [a, b] => {
                        let sampled = closing_sampled(blend, self.layout, c, a, b);
                        let proof = SpanProof::Closing {
                            gap: c.gap(),
                            sampled,
                        };
                        // on the net's degree (a walled net's is raised to it, exactly)
                        Some(raised(
                            if at_end {
                                Laid::of(a, b, proof)
                            } else {
                                Laid::of(b, a, proof)
                            },
                            degree,
                        ))
                    }
                    _ => None,
                })
                .collect();
            if at_end {
                done.append(&mut spans);
                along = Extent1d::new(first, t1).ok_or(NetError::Refused)?;
            } else {
                spans.reverse();
                spans.append(&mut done);
                done = spans;
                along = Extent1d::new(t1, last).ok_or(NetError::Refused)?;
            }
        }
        build(
            &self.blend,
            along,
            self.tolerance,
            self.fit,
            self.layout,
            &done,
            self.joints.clone(),
            self.how,
            self.kept_sides(along),
        )
    }

    /// The net of the same blend over `along`: the spans inside it kept with their
    /// certificates, the spans its ends cut or add certified.
    /// A net across rail joints is built afresh over `along` ([`Blend::to_nurbs_across`]).
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs`], and [`NetError::Exhausted`] where the budget runs out in the
    /// proof a coarsened net is coarsened again by.
    pub fn edited(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NetError> {
        self.edited_as(along, budget, stop, false)
    }

    /// [`Self::edited`] for a caller that has no use for a net the budget ran out on: it is refused
    /// where the budget runs out, and one unit is asked for the edit itself, so an edit that adds
    /// no span is paid for too.
    ///
    /// # Errors
    ///
    /// Those of [`Self::edited`]; [`NetError::Exhausted`] wherever the budget runs out.
    pub(crate) fn edited_paid(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NetError> {
        Spend::new(budget, stop).pay()?;
        let made = self.edited_as(along, budget, stop, true);
        // the plane foot's fit of a walled round tells of both within a cause of its own
        if let Err(NetError::Stopped | NetError::Offset(scx_curve::CurveError::Stopped)) = made {
            return Err(NetError::Stopped);
        }
        // a proof that may be left out where the grant ends (a merge of spans) is left out silently,
        // and a build can fail for want of one: the count tells, of this call's own work
        if budget.used() > budget.limit() {
            return Err(NetError::Exhausted(Exhausted {
                limit: budget.limit(),
            }));
        }
        made
    }

    /// How fast the section moves along the spine at `t`, past the net's run: at least the fastest of
    /// its points, from the station solved there and no span. For how far an edit can run, before it
    /// is made. One unit. `None` where there is no station, and for a net an edit builds afresh.
    ///
    /// # Errors
    ///
    /// [`NetError::Exhausted`] and [`NetError::Stopped`].
    pub(crate) fn speed_past(
        &self,
        t: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, NetError> {
        if self.leader != Leader::Spine
            || self.degree() != HERMITE_DEGREE
            || !self.joints.is_empty()
        {
            return Ok(None);
        }
        Spend::new(budget, stop).pay()?;
        let memo = &mut SectionMemo::new();
        let k = knot(&self.blend, self.layout, t, memo, self.how, stop);
        stop.check()?;
        let Ok(k) = k else {
            return Ok(None);
        };
        let up = t > self.along.max();
        let dq = if up { &k.below().dq } else { &k.after.dq }.clone();
        let q = if up { k.ending().q } else { k.q };
        let at = |&[x, y, z, w]: &Hom<f64>| Vec3::new(x / w, y / w, z / w);
        let from = q.first().map_or(Vec3::splat(0.0), at);
        // a point's speed is a mean of the control points' and of how the weights' change pulls it
        // between them
        let (mut fast, mut pull, mut wide) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (q, &[dx, dy, dz, dw]) in q.iter().zip(&dq) {
            let p = at(q);
            let turn = dw / q[3];
            let v = Vec3::new(dx / q[3], dy / q[3], dz / q[3]) - p * turn;
            fast = fast.max(v.length());
            pull = pull.max(turn.abs());
            wide = wide.max((p - from).length());
        }
        let speed = fast + 2.0 * pull * wide;
        Ok(speed.is_finite().then_some(speed))
    }

    fn edited_as(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
        paid: bool,
    ) -> Result<Self, NetError> {
        two_sided(&self.blend)?;
        let net = self.edited_fine(along, budget, stop, paid)?;
        match self.reserve {
            Some(r) => net.coarsened_by(r, Some(&mut Spend::new(budget, stop))),
            None => Ok(net),
        }
    }

    /// This net built again over its run with the joint at `t` taken as the run's start
    /// (`start`) or end: the joints before it (after it) dropped, its span widened to the
    /// run's end there, so the run beyond it is read on the line's far piece, the piece the
    /// faces lie on, and the net has no break there. For a face trimmed within the
    /// tolerance past a joint (a ruled support's old boundary, row PF4480): the pin's net,
    /// over the face's own run, has none there. `stations` as [`Blend::to_nurbs_across`].
    ///
    /// Only a net that proves nothing across its joints (sampled or deferred): the widened
    /// span is not the one the crossing's box was proved over.
    ///
    /// # Errors
    ///
    /// [`NetError::Joint`] for a certified net or no joint at `t`, and those of
    /// [`Blend::to_nurbs_across`].
    pub fn held_at(
        &self,
        t: f64,
        start: bool,
        stations: &[f64],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NetError> {
        if self.how == How::Certified || !self.joints.iter().any(|j| j.t == t) {
            return Err(NetError::Joint { t });
        }
        let joints: Vec<NetJoint> = self
            .joints
            .iter()
            .filter(|j| if start { j.t >= t } else { j.t <= t })
            .map(|j| {
                let mut j = *j;
                if j.t == t {
                    if start {
                        j.ts.lo = j.ts.lo.min(self.along.min());
                    } else {
                        j.ts.hi = j.ts.hi.max(self.along.max());
                    }
                }
                j
            })
            .collect();
        self.blend
            .nurbs_across(
                self.along,
                &joints,
                stations,
                self.tolerance,
                self.fit,
                budget,
                stop,
                self.how,
                false,
            )
            .map(|n| self.coarsened_as(self.in_place_of_self(n)))
    }

    /// [`Self::edited`] before it is coarsened; `paid` refuses it where the budget runs out.
    fn edited_fine(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
        paid: bool,
    ) -> Result<Self, NetError> {
        if self.leader != Leader::Spine {
            // exact, from the definition: built afresh over the new run
            return self
                .blend
                .to_nurbs_revolved(along, self.tolerance)?
                .map(|made| self.in_place_of_self(made))
                .ok_or(NetError::Refused);
        }
        if self.degree() != HERMITE_DEGREE {
            // a walled net: from the definition, built afresh over the new run (walled
            // there, or the Hermite net where the run leaves the spine's domain)
            return self
                .blend
                .nurbs(
                    along,
                    &[],
                    self.tolerance,
                    self.fit,
                    budget,
                    stop,
                    self.how,
                    paid,
                )
                .map(|made| self.in_place_of_self(made));
        }
        if !self.joints.is_empty() {
            // a joined net's runs are each a cut blend: built afresh over the new run
            let made = self.blend.nurbs_across(
                along,
                &self.joints,
                &[],
                self.tolerance,
                self.fit,
                budget,
                stop,
                self.how,
                paid,
            );
            return made.map(|made| self.in_place_of_self(made));
        }
        check(&self.blend, along, self.tolerance, self.fit)?;
        let open = self.open(along).unwrap_or(along);
        let (t0, t1) = (along.min(), along.max());
        let blend = &self.blend;
        let mut memo = SectionMemo::new();
        let mut pieces = Vec::new();
        let (first, last) = (self.along.min(), self.along.max());
        // new spans below the old run, cut at the spine's knots
        let fresh = |lo: f64, hi: f64, pieces: &mut Vec<Piece>, memo: &mut SectionMemo| {
            let ext = Extent1d::new(lo, hi).ok_or(NetError::Refused)?;
            let mut ks = cuts(blend.spine(), ext)
                .into_iter()
                .map(|t| knot(blend, self.layout, t, memo, self.how, stop))
                .collect::<Result<Vec<_>, _>>()?;
            end_row(&mut ks);
            // A join has one stored row. A newly evaluated knot can
            // differ from that row (for instance after a change of
            // section construction). Fit and certify the extension
            // against the row the retained side already uses.
            if hi == first
                && first < t1
                && let (Some(end), Some(span)) = (ks.last_mut(), self.laid().next())
                && let Some(row) = span.rows.first()
            {
                end.q.clone_from(row);
            }
            if lo == last
                && last > t0
                && let (Some(start), Some(span)) = (ks.first_mut(), self.laid().next_back())
                && let Some(row) = span.rows.last()
            {
                start.q.clone_from(row);
            }
            pieces.extend(Open::between(&ks));
            Ok::<(), NetError>(())
        };
        if t0 < first {
            fresh(t0, first.min(t1), &mut pieces, &mut memo)?;
        }
        for span in self.laid() {
            let [a, b] = span.t;
            if b <= t0 || a >= t1 {
                continue;
            }
            // a tapered allowance moves with the run, so a kept bound must still fit it
            let holds = match span.proof {
                SpanProof::Certified { bound } => {
                    bound <= self.fit.allowance(self.tolerance, open, a, b)
                }
                SpanProof::Unproven { .. } | SpanProof::Closing { .. } => true,
            };
            if a >= t0 && b <= t1 && holds {
                pieces.push(Piece::Kept(span));
            } else {
                let mut lo = knot(blend, self.layout, a.max(t0), &mut memo, self.how, stop)?;
                let mut hi =
                    knot(blend, self.layout, b.min(t1), &mut memo, self.how, stop)?.ending();
                // an end the net stores keeps its row, which the neighbour's certificate reads
                if let (true, Some(first)) = (a >= t0, span.rows.first()) {
                    lo.q.clone_from(first);
                }
                if let (true, Some(last)) = (b <= t1, span.rows.last()) {
                    hi.q.clone_from(last);
                }
                pieces.push(Piece::Open(Box::new(Open {
                    lo,
                    hi,
                    depth: 0,
                    stall: Stall::default(),
                    jumped: Vec::new(),
                })));
            }
        }
        if t1 > last {
            fresh(last.max(t0), t1, &mut pieces, &mut memo)?;
        }
        // the new run's ends meet as a build's do (a kept span's row already did)
        if let Some(Piece::Open(p)) = pieces.first_mut() {
            meet_at_end(&mut p.lo.q, self.tolerance);
        }
        if let Some(Piece::Open(p)) = pieces.last_mut() {
            meet_at_end(&mut p.hi.q, self.tolerance);
        }
        let done = decide(
            blend,
            open,
            self.tolerance,
            self.fit,
            self.layout,
            (pieces, &[]),
            budget,
            stop,
            &mut memo,
            self.how,
            paid,
        )?;
        let tight = Tight {
            blend,
            layout: self.layout,
            tolerance: self.tolerance,
            fit: self.fit,
            along: open,
            how: self.how,
            stop,
        };
        let mut spend = Spend::new(budget, stop);
        // a crease the net stores stays one
        let stay = bend::creases(self.laid(), self.layout, self.tolerance);
        let done = bend::bent(&tight, done, &stay, &mut spend, &mut memo)?;
        let done = cut_run_on(tight, done, &mut spend, &mut memo)?;
        build(
            blend,
            along,
            self.tolerance,
            self.fit,
            self.layout,
            &done,
            Vec::new(),
            self.how,
            self.kept_sides(along),
        )
    }

    /// What is left of what is known of the net's sides once its run is `along`: a side that is one point
    /// only by estimate stays one ([`SideOrigin::Older`]), also where the net is built afresh from its
    /// definition, across the run always and at an end of it that stays.
    fn kept_sides(&self, along: Extent1d) -> [SideOrigin<3>; 4] {
        let [u0, u1, v0, v1] = self.net.side_origins().map(SideOrigin::older);
        let at = |same: bool, side| if same { side } else { SideOrigin::Unstated };
        [
            at(along.min() == self.along.min(), u0),
            at(along.max() == self.along.max(), u1),
            v0,
            v1,
        ]
    }

    /// `made`, this net's blend built again from its definition, with what this net knows of its sides.
    fn in_place_of_self(&self, mut made: Self) -> Self {
        let sides = self.kept_sides(made.along);
        if sides != FRESH {
            made.net = made.net.with_stated_sides(sides);
        }
        made
    }
}

/// What is known of the sides of a net made from its definition: nothing beside its numbers.
const FRESH: [SideOrigin<3>; 4] = [SideOrigin::Unstated; 4];

#[cfg(test)]
pub(super) mod tests;
