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

use scx_algo::krawczyk::{Invert, radii_in, scaled_contraction, solve4};
use scx_curve::INNER_POLE_ZONE;
use scx_num::budget::{Budget, Stop, Stopped};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::interval::{Ivl, round_down};
use scx_num::math::EFF_ZERO;
use scx_num::ring::Ring;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

use super::breaks;
use super::section::SectionMemo;
use super::spine::Spine;
use super::station::{self, Over, SizeAt};
use super::{
    Blend, FeetNear, NetJoint, Section, SectionError, Size, Station, StationError, TangentClose,
};
use crate::Surface;

mod coarse;
mod revolve;
mod ser;
mod smooth;
mod square;
mod taylor;
mod walled;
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
use ser::{D1, Ser};

/// The bisections below a first span, at most.
const MAX_DEPTH: usize = 12;
/// The sampled parameters per span along `u` (fractions of the span) and along `v`.
const SAMPLE_U: [f64; 3] = [0.25, 0.5, 0.75];
const SAMPLE_V: [f64; 5] = [0.0, 0.25, 0.5, 0.75, 1.0];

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
        /// The certified bound on the offset points' distance ([`TangentClose::gap`]).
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
    /// The caller's stop flag was set.
    Stopped,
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
            | Self::Ends { .. } => ErrorKind::Refused,
            Self::Station(e) => e.kind(),
            Self::Section(e) => e.kind(),
            Self::Net(e) => e.kind(),
            Self::Offset(e) => e.kind(),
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
            Self::Stopped => "stopped",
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
            Self::Joint { t } => {
                write!(f, "the net across the rail joint at t = {t} is not proved")
            }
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
            Self::Stopped => write!(f, "stopped"),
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
    /// unequal offsets (the pin's two-distance fillet, row `PF1391`), whose apex is read
    /// from the feet's normals alone ([`apex_of_tangents`]).
    Conic {
        k: f64,
        apart: bool,
    },
    Smooth(usize),
}

impl Layout {
    /// The control points down `v`.
    const fn controls(self) -> usize {
        match self {
            Self::Chord => 2,
            Self::Arc | Self::Conic { .. } => 3,
            Self::TwoArcs => 5,
            Self::Smooth(n) => 3 * n + 2,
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
        Layout::Smooth(_) => return None,
    })
}

/// The feet of the station `s` of `blend`; the normals are its radii's, or where the
/// radius runs to zero the supports' own there. A touch circle's `m'` is the middle of the
/// centre's series' first coefficient at the station ([`centre_rate`]).
fn station_feet(blend: &Blend, s: &Station) -> Feet<f64> {
    let [f1, f2] = s.feet();
    let (f, c, [r1, r2]) = (
        [f1 - Point3::ORIGIN, f2 - Point3::ORIGIN],
        s.centre() - Point3::ORIGIN,
        s.offsets(),
    );
    let [p1, p2] = f;
    let vanishes = blend.vanishes();
    let own = vanishes
        .then(|| station::feet_at(blend, s.t(), s.uv()))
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
        circle: Circle::of(blend, || centre_rate(blend, s)),
    }
}

/// The centre's tangent `m'` along the spine at the station `s`: the middle of the first
/// coefficient of the centre's series, the feet proved about `s` by Krawczyk's test at its
/// own `t` (the series the net's knots read, row `PF1092`); `None` where it is not proved.
fn centre_rate(blend: &Blend, s: &Station) -> Option<Vec3> {
    let x = station_x(s);
    let ov = station::over(blend, Ivl::from(s.t()), Approach::Above, x)?;
    let sol = station_solved(blend, Ivl::from(s.t()), Approach::Above, x, &ov, 2)?;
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
    /// # Errors
    ///
    /// [`StationError::Undecided`] where the centres' tangent is not proved at `s`.
    pub fn section_circle(&self, s: &Station) -> Result<(Point3, f64), StationError> {
        let (c, [f0, _]) = (s.centre(), s.feet());
        if !self.touches() {
            return Ok((c, s.radius()));
        }
        let undecided = StationError::Undecided {
            t: s.t(),
            residual: None,
        };
        let d = centre_rate(self, s).ok_or(undecided)?;
        let m = f0 - c;
        let centre = c + d * (m.dot(d) / d.dot(d));
        let r = (f0 - centre).length();
        Ok((centre, r))
    }
}

/// Spans of a touch-circle round's regularity test (row `PF1092`, [`Blend::balls_fold`]) are
/// halved at most this many times below the spine's own spans.
const FOLD_DEPTH: usize = 24;

/// The pin's scan of a round for folding balls (`ball_is_regular`): this many steps over
/// the run, before the certified spans.
const FOLD_STEPS: usize = 32;

/// The most evaluations [`Blend::fold_onset`]'s bracketed solve takes. Its bracket shrinks
/// superlinearly (Illinois), about a dozen evaluations to the run's resolution; this bounds a
/// progress that is not smooth across the bracket, where it falls back to halving.
const ONSET_STEPS: usize = 60;

/// The basis of a fold [`Blend::balls_fold`] names: the pin's closed form read in `f64` at a
/// station, or a span still unproved at the floor. A regular round is certified.
pub const BALLS_FOLD_BASIS: Basis = Basis::Sampled {
    owed: Owed::BallsFold,
};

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
    ///
    /// `None` where every span is proved. `Some(radius)` at the fold's onset, or, for a span
    /// still unproved at the floor, the radius at its middle (undecided, refused). Decided from
    /// the law and supports before any net. A fold is [`BALLS_FOLD_BASIS`] (owed
    /// [`Owed::BallsFold`]); `None` is certified.
    ///
    /// # Errors
    ///
    /// [`Stopped`] from `stop`.
    pub fn balls_fold(&self, along: Extent1d, stop: &Stop) -> Result<Option<f64>, Stopped> {
        if !self.touches() {
            return Ok(None);
        }
        let (t0, t1) = (along.min(), along.max());
        let seeds = Seeds::marched(self, t0, t1, stop)?;
        let folds = |t: f64| progress_at(self, t, &seeds).is_some_and(|p| !(p > 0.0));
        let mut before = t0;
        for k in 0..=FOLD_STEPS {
            stop.check()?;
            let t = t0 + (t1 - t0) * k as f64 / FOLD_STEPS as f64;
            if folds(t) {
                return Ok(Some(self.fold_onset(before, t, &seeds)));
            }
            before = t;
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
        while let Some((a, b, depth)) = stack.pop() {
            stop.check()?;
            if progress_over(self, a, b, &seeds).is_some_and(|lo| lo > 0.0) {
                continue;
            }
            let mid = 0.5 * (a + b);
            if depth >= FOLD_DEPTH || !(a < mid && mid < b) {
                // every span before `a` is proved: a fold here is the first
                if folds(mid) {
                    return Ok(Some(self.fold_onset(a, mid, &seeds)));
                }
                return Ok(Some(radius_at(self, mid, &seeds)));
            }
            stack.push((mid, b, depth + 1));
            stack.push((a, mid, depth + 1));
        }
        Ok(None)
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

/// The stations of [`Blend::balls_fold`]'s scan, each Newton's root started at its
/// neighbour's: the supports' rails are one point each before any trace (the reading's
/// feet), which Newton reaches from only near that point, so the scan is marched out from
/// its middle station, started at the rails, to either end. A station whose root is not had
/// starts the next one from the last root that was.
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
        let mid = FOLD_STEPS / 2;
        let rails = ts
            .get(mid)
            .and_then(|&t| station::solve(blend, t).ok())
            .map(|s| station_x(&s));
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
fn progress_over(blend: &Blend, a: f64, b: f64, seeds: &Seeds) -> Option<f64> {
    let sm = seeds.station(blend, 0.5 * (a + b)).ok()?;
    let x = station_x(&sm);
    let ts = Ivl::new(a, b);
    let ov = station::over(blend, ts, Approach::Above, x)?;
    let sol = station_solved(blend, ts, Approach::Above, x, &ov, 3)?;
    let feet = &sol.feet;
    let at = |v: Vec3<Ser>, k: usize| v.map(|s| s.at(k));
    let (c, cp) = (at(feet.c, 0), at(feet.c, 1));
    let cpp = at(feet.c, 2) * Ivl::from(2.0);
    let (r, rp, rpp) = (feet.r.at(0), feet.r.at(1), feet.r.at(2) * Ivl::from(2.0));
    let a0 = cp.dot(cp) - rp * rp - r * rpp;
    let q = controls(Layout::TwoArcs, feet, Vec3::new(0.0, 0.0, 0.0))?;
    let mut most = f64::NEG_INFINITY;
    for h in &q {
        let [x, y, z, w] = h.map(|s| s.at(0));
        if !(w.lo > 0.0) {
            return None;
        }
        let p = Vec3::new(x / w, y / w, z / w);
        most = most.max((p - c).dot(cpp).hi);
    }
    let lo = a0.lo - most;
    lo.is_finite().then_some(lo)
}

/// The control points of the section at the station `s`, in `f64`.
fn section_controls(
    blend: &Blend,
    layout: Layout,
    s: &Station,
    memo: &mut SectionMemo,
) -> Result<Vec<Hom<f64>>, NetError> {
    if let Some(c) = controls(layout, &station_feet(blend, s), Vec3::new(0.0, 0.0, 0.0)) {
        return Ok(c);
    }
    let curve = blend.section_at(s, memo).map_err(NetError::Section)?;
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

/// The surface `s` and its first partials as series, at the feet's series `u`, `v`; `None`
/// where the box leaves the home piece or the kind has no formula over a ring.
fn surface_series(s: &Surface, near: Point2, u: Ser, v: Ser) -> Option<[Vec3<Ser>; 3]> {
    if !station::in_piece(s, near, u.value(), v.value()) {
        return None;
    }
    let (du, dv) = (D1::variable(u, 0), D1::variable(v, 1));
    let p: [D1<Ser>; 3] = match s {
        Surface::Plane(k) => k.eval(du, dv, near).to_array(),
        Surface::Cylinder(k) => k.eval(du, dv, near).to_array(),
        Surface::Cone(k) => k.eval(du, dv, near).to_array(),
        Surface::Sphere(k) => k.eval(du, dv, near).to_array(),
        Surface::Torus(k) => k.eval(du, dv, near).to_array(),
        Surface::Nurbs(n) => taylor::point(n, near, u, v)?,
        Surface::Procedural(p) => return Some(procedural_series(p, near, u, v)),
    };
    let [x, y, z] = p;
    Some([
        Vec3::new(x.f, y.f, z.f),
        Vec3::new(x.u, y.u, z.u),
        Vec3::new(x.v, y.v, z.v),
    ])
}

/// [`surface_series`] on a procedural surface (rows PF1739, PF1757): its definition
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

/// The station's system at the feet's series `x`: its value and the feet;
/// [`Unenclosed`] where a series is not finite.
fn system_series(
    blend: &Blend,
    homes: [Point2; 2],
    x: &[Ser; 4],
    spine: &SpineSer,
) -> Result<([Ser; 4], Feet<Ser>), Unenclosed> {
    let [s1, s2] = blend.supports();
    let [u1, v1, u2, v2] = *x;
    let [h1, h2] = homes;
    let foot = |s: &super::Support, near, u, v| -> Option<(Vec3<Ser>, Vec3<Ser>)> {
        let [p, su, sv] = surface_series(s.surface(), near, u, v)?;
        let n = su.cross(sv);
        let k = Ser::lift(s.side().sign()) / n.dot(n).sqrt();
        Some((p, n * k))
    };
    let (p1, m1) = foot(s1, h1, u1, v1).ok_or(Unenclosed::Other)?;
    let (p2, m2) = foot(s2, h2, u2, v2).ok_or(Unenclosed::Other)?;
    // the spine's series to the feet's order: no coefficient past it is read
    let n = x.iter().map(Ser::order).max().unwrap_or(K);
    let (c, d, t) = *spine;
    let (c, d, t) = (
        c.map(|s| s.to_order(n)),
        d.map(|s| s.to_order(n)),
        t.to_order(n),
    );
    let (r, r2) = match station::size_at(blend.size(), t) {
        SizeAt::Radii(r1, r2) => (r1, r2),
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
    let (o1, o2) = (p1 + m1 * r, p2 + m2 * r2);
    let g = o1 - o2;
    let f = [g.x, g.y, g.z, (o1 - c).dot(d)];
    let c = (o1 + o2) * Ser::lift(0.5);
    let feet = Feet {
        f: [p1, p2],
        c,
        r,
        m: [m1, m2],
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

/// The control points of `layout` over the span `sol` is about, relative to `o`, enclosed
/// (series in the spine parameter).
fn exact_controls(
    blend: &Blend,
    layout: Layout,
    sol: &Solved,
    o: Vec3,
    memo: &mut SectionMemo,
) -> Result<Vec<Hom<Ser>>, smooth::Fail> {
    match layout {
        Layout::Smooth(n) => smooth::controls(blend, n, sol, o, memo),
        _ => controls(layout, &sol.feet, o).ok_or(smooth::Fail::NoSeries),
    }
}

/// The station's series over a span: the feet's parameters, the feet and ball, the spine's
/// point and tangent, and the homes of the supports' patches.
struct Solved {
    x: [Ser; 4],
    feet: Feet<Ser>,
    spine: SpineSer,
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
    let [a, b, c, d] = home;
    let homes = [Point2::new(a, b), Point2::new(c, d)];
    let spine = spine_series(blend, ts, side);
    let x = feet_series(blend, homes, &spine, ov, order).ok()?;
    system_series(blend, homes, &x, &spine)
        .ok()
        .map(|(_, feet)| Solved {
            x,
            feet,
            spine,
            homes,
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
    let [a, b, c, d] = home;
    let homes = [Point2::new(a, b), Point2::new(c, d)];
    let spine = spine_series(blend, ts, side);
    feet_series(blend, homes, &spine, ov, order)
        .map(|x| x.map(|s| core::array::from_fn(|k| s.at(k))))
}

/// The station's system's derivative along `t` at the feet's parameters `x`, held fixed,
/// enclosed for every `t` of `ts`: the slope of the centred form a span's box test reads
/// the system over its run by (row BL6).
pub(super) fn system_slope(blend: &Blend, ts: Ivl, x: [f64; 4]) -> Option<[Ivl; 4]> {
    let [a, b, c, d] = x;
    let homes = [Point2::new(a, b), Point2::new(c, d)];
    let spine = spine_series(blend, ts, Approach::Above);
    let xs = x.map(|v| Ser::constant(Ivl::from(v)));
    let (f, _) = system_series(blend, homes, &xs, &spine).ok()?;
    Some(f.map(|s| s.at(1)))
}

/// The feet's parameters as series (module docs, step 2).
fn feet_series(
    blend: &Blend,
    homes: [Point2; 2],
    spine: &SpineSer,
    ov: &Over,
    order: usize,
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
        let (f, _) = system_series(blend, homes, &held, spine)?;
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
}

impl Knot {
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

/// The span end at `t`: from the station's series at the point where it is reached, else
/// the section's control points with central differences.
fn knot(
    blend: &Blend,
    layout: Layout,
    t: f64,
    memo: &mut SectionMemo,
    how: How,
) -> Result<Knot, NetError> {
    let s = station::solve(blend, t).map_err(NetError::Station)?;
    let x = station_x(&s);
    if how.samples() {
        return sampled_knot(blend, layout, t, &s, x, memo);
    }
    let ts = Ivl::from(t);
    // enclosed about the station's centre (row `MR1z`): an enclosure about the world's origin
    // carries each weight's width times the distance, so far out it is wider than any
    // allowance; the stored points are the middles moved back by their weights
    let origin = s.centre() - Point3::ORIGIN;
    let world = |h: &Hom<Ivl>| -> Hom<f64> {
        let [x, y, z, w] = h.map(Ivl::mid);
        [x + w * origin.x, y + w * origin.y, z + w * origin.z, w]
    };
    let mut side = |approach: Approach| -> Option<(Vec<Hom<f64>>, Side)> {
        let ov = station::over(blend, ts, approach, x)?;
        let sol = station_solved(blend, ts, approach, x, &ov, KNOT_ORDER)?;
        let c = exact_controls(blend, layout, &sol, origin, memo).ok()?;
        if c.len() != layout.controls() {
            return None;
        }
        let e = Enclosed {
            origin,
            root: ov.root,
            q: c.iter().map(|h| h.map(|s| s.at(0))).collect(),
            dq: c.iter().map(|h| h.map(|s| s.at(1))).collect(),
            high: c
                .iter()
                .map(|h| core::array::from_fn(|j| h.map(|s| s.at(FOURTH + j))))
                .collect(),
        };
        let dq = e.dq.iter().map(world).collect();
        Some((e.q.iter().map(world).collect(), Side { dq, exact: Some(e) }))
    };
    if let Some((q, after)) = side(Approach::Above) {
        if !breaks::at_spine_knot(blend.spine(), t) {
            return Ok(Knot {
                t,
                x,
                q,
                after,
                before: None,
            });
        }
        if let Some((_, before)) = side(Approach::Below) {
            return Ok(Knot {
                t,
                x,
                q,
                after,
                before: Some(before),
            });
        }
    }
    sampled_knot(blend, layout, t, &s, x, memo)
}

/// The span end at `t` from the station `s` there in `f64`: the section's control points,
/// with central differences along `t` (the pin's sampled fit reads no enclosure).
fn sampled_knot(
    blend: &Blend,
    layout: Layout,
    t: f64,
    s: &Station,
    x: [f64; 4],
    memo: &mut SectionMemo,
) -> Result<Knot, NetError> {
    let q = section_controls(blend, layout, s, memo)?;
    let step = 1.0e-5 * t.abs().max(1.0);
    let mut side = |dt: f64| -> Option<Vec<Hom<f64>>> {
        let s = station::solve(blend, t + dt).ok()?;
        section_controls(blend, layout, &s, memo).ok()
    };
    let (lo, hi) = (side(-step), side(step));
    let diff = |a: &[Hom<f64>], b: &[Hom<f64>], h: f64| -> Vec<Hom<f64>> {
        a.iter()
            .zip(b)
            .map(|(p, q)| {
                core::array::from_fn(|i| {
                    (q.get(i).copied().unwrap_or(0.0) - p.get(i).copied().unwrap_or(0.0)) / h
                })
            })
            .collect()
    };
    let dq = match (lo, hi) {
        (Some(l), Some(h)) => diff(&l, &h, 2.0 * step),
        (None, Some(h)) => diff(&q, &h, step),
        (Some(l), None) => diff(&l, &q, step),
        (None, None) => vec![[0.0; 4]; q.len()],
    };
    Ok(Knot {
        t,
        x,
        q,
        after: Side { dq, exact: None },
        before: None,
    })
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
/// ([`MEET_ZERO`]): such a row is a point as the check reads a side, and moving it gains
/// nothing while it moves the rails' ends off the feet the trims meet (an elbow's
/// chamfer that vanishes at its tangent points, at 1.9e-15, lost its trim when it moved).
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
    let rail_point = |h: Option<&Hom<f64>>| h.map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w));
    let pole = |a: &Knot, b: &Knot| {
        [rail_point(a.q.first()), rail_point(a.q.last())]
            .into_iter()
            .zip([rail_point(b.q.first()), rail_point(b.q.last())])
            .any(|(p, q)| matches!((p, q), (Some(p), Some(q)) if p.closer_than(INNER_POLE_ZONE, q)))
    };
    let drop = |knots: &[Knot], at: usize, end: usize| {
        knots.len() > 2
            && knots.get(at).is_some_and(|c| {
                breaks::at_spine_knot(spine, c.t) && knots.get(end).is_some_and(|e| pole(c, e))
            })
    };
    let n = knots.len();
    if joint[1] && drop(knots, n.saturating_sub(2), n.saturating_sub(1)) {
        knots.remove(n - 2);
    }
    if joint[0] && drop(knots, 1, 0) {
        knots.remove(1);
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
    let rail_point = |h: Option<&Hom<f64>>| h.map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w));
    let pole = |a: &Knot, b: &Knot| {
        [rail_point(a.q.first()), rail_point(a.q.last())]
            .into_iter()
            .zip([rail_point(b.q.first()), rail_point(b.q.last())])
            .any(|(p, q)| matches!((p, q), (Some(p), Some(q)) if p.closer_than(INNER_POLE_ZONE, q)))
    };
    let n = knots.len();
    let sliver = |at: usize, end: usize| {
        let (c, e) = (knots.get(at)?, knots.get(end)?);
        (n > 2 && breaks::at_spine_knot(spine, c.t) && pole(c, e)).then_some(e.t)
    };
    joint[1]
        .then(|| sliver(n.saturating_sub(2), n.saturating_sub(1)))
        .flatten()
        .or_else(|| joint[0].then(|| sliver(1, 0)).flatten())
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
    let rail_point = |h: Option<&Hom<f64>>| h.map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w));
    let pole = |a: &Knot, b: &Knot| {
        [rail_point(a.q.first()), rail_point(a.q.last())]
            .into_iter()
            .zip([rail_point(b.q.first()), rail_point(b.q.last())])
            .any(|(p, q)| matches!((p, q), (Some(p), Some(q)) if p.closer_than(INNER_POLE_ZONE, q)))
    };
    let sliver = |knots: &[Knot], at: usize, end: usize| {
        knots.len() > 2
            && knots.get(at).is_some_and(|c| {
                (how.samples() || !breaks::at_spine_knot(spine, c.t))
                    && knots.get(end).is_some_and(|e| pole(c, e))
            })
    };
    let n = knots.len();
    if outer[1] && n >= 2 && sliver(knots, n - 2, n - 1) {
        knots.remove(n - 2);
    }
    if outer[0] && sliver(knots, 1, 0) {
        knots.remove(1);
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
    let rail_point = |h: Option<&Hom<f64>>| h.map(|&[x, y, z, w]| Point3::new(x / w, y / w, z / w));
    let pole = |a: &Knot, b: &Knot| {
        [rail_point(a.q.first()), rail_point(a.q.last())]
            .into_iter()
            .zip([rail_point(b.q.first()), rail_point(b.q.last())])
            .any(|(p, q)| matches!((p, q), (Some(p), Some(q)) if p.closer_than(INNER_POLE_ZONE, q)))
    };
    let n = knots.len();
    let sliver = |at: usize, end: usize| {
        let (c, e) = (knots.get(at)?, knots.get(end)?);
        (n > 2 && breaks::at_spine_knot(spine, c.t) && pole(c, e)).then_some(e.t)
    };
    outer[1]
        .then(|| sliver(n.saturating_sub(2), n.saturating_sub(1)))
        .flatten()
        .or_else(|| outer[0].then(|| sliver(1, 0)).flatten())
}

/// Feet nearer than this already make one point, as the check reads a nearly singular side
/// (its effective zero, `1e-12`, the pin's): left as solved ([`meet_at_ends`]).
const MEET_ZERO: f64 = 1e-12;

/// The rounding of a point's two copies, per unit of `1 + |p|` (the march's own allowance
/// for a point on a knot line, `1024 eps`): feet within it of each other are joined
/// ([`meet_at_ends`]).
const MEET_ROUNDING: f64 = 1024.0 * f64::EPSILON;

/// [`meet_at_ends`] on one row of homogeneous control points.
fn meet_at_end(q: &mut [Hom<f64>], tolerance: f64) {
    let point = |h: &Hom<f64>| {
        let [x, y, z, w] = *h;
        Point3::new(x / w, y / w, z / w)
    };
    let (Some(a), Some(b)) = (q.first().map(point), q.last().map(point)) else {
        return;
    };
    let m = a.midpoint(b) - Point3::ORIGIN;
    let gap = a.distance(b);
    let rounding = MEET_ROUNDING * (1.0 + m.length());
    // the pin's test, `end1.distance(end2) < approx_tol_3d`, within the rounding of the
    // point; a NaN refutes it
    if !(gap > MEET_ZERO && gap <= rounding && gap < tolerance) {
        return;
    }
    for h in q.iter_mut() {
        let [.., w] = *h;
        *h = hom(m, w);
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
    [
        a.q.clone(),
        step(&a.q, &a.after.dq, h3),
        step(&b.q, &b.below().dq, -h3),
        b.q.clone(),
    ]
}

/// Every stored weight of the span positive and every value finite.
fn coefs_valid(c: &[Vec<Hom<f64>>]) -> bool {
    c.iter()
        .flatten()
        .all(|h| h.iter().all(|x| x.is_finite()) && h.get(3).is_some_and(|&w| w > 0.0))
}

// ------------------------------------------------------------------- the certificate

/// What one span's certificate came to.
enum Cert {
    Within(f64),
    /// Over the allowance: the bound where one was reached (else infinite).
    Over(f64),
    Failed(Undecided),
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
    let mid = controls(layout, &station_feet(blend, sm), Vec3::new(0.0, 0.0, 0.0))?;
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
/// for the span: a break where the span crosses one, else over.
fn span_solved(
    blend: &Blend,
    [a, b]: [&Knot; 2],
    [ea, eb]: [&Enclosed; 2],
    x: [f64; 4],
    ts: Ivl,
) -> Result<Solved, Cert> {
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
            .is_some_and(|(root, _)| breaks::within(root, ov.region))
    });
    if !on_branch {
        return Err(Cert::Over(f64::INFINITY));
    }
    station_solved(blend, ts, Approach::Above, x, &ov, K).ok_or(Cert::Over(f64::INFINITY))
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
    let sol = span_solved(blend, [a, b], [ea, eb], station_x(&sm), Ivl::new(a.t, b.t)).ok()?;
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
    if matches!(layout, Layout::Smooth(_)) && !smooth::has_series(blend) {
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
    let exact = if let Some(c) = closed_controls(blend, layout, [a, b], &sm, ts, allow) {
        c
    } else {
        let sol = match span_solved(blend, [a, b], [ea, eb], x, ts) {
            Ok(sol) => sol,
            Err(cert) => return cert,
        };
        match exact_controls(blend, layout, &sol, o, memo) {
            Ok(c) => c,
            Err(smooth::Fail::NoSeries) => return Cert::Failed(Undecided::NoSeries),
            Err(smooth::Fail::Over) => return Cert::Over(f64::INFINITY),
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
    let bound = ((Ivl::from(dx.hi) + Ivl::from(reach.hi) * Ivl::from(dw.hi)) / Ivl::from(least)).hi;
    if !bound.is_finite() {
        return Cert::Over(f64::INFINITY);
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

/// The largest distance between the net and the blend at the span's sample points.
fn sampled(blend: &Blend, layout: Layout, a: &Knot, b: &Knot, memo: &mut SectionMemo) -> f64 {
    let c = coefs(a, b);
    let mut most = 0.0_f64;
    for &s in &SAMPLE_U {
        let t = a.t + s * (b.t - a.t);
        let Ok(st) = station::solve(blend, t) else {
            return f64::INFINITY;
        };
        let Ok(exact) = section_controls(blend, layout, &st, memo) else {
            return f64::INFINITY;
        };
        let row = net_row(&c, s);
        for &tau in &SAMPLE_V {
            match (
                eval_layout(layout, &exact, tau),
                eval_layout(layout, &row, tau),
            ) {
                (Some(p), Some(q)) => most = most.max((p - q).length()),
                _ => return f64::INFINITY,
            }
        }
    }
    if most.is_nan() { f64::INFINITY } else { most }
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

/// How many spans the closing piece `c` is cut into: [`CLOSE_SPANS`], fewer where a cut's
/// section would be one point within the surface check's net tolerance
/// ([`crate::health::NET_TOL`], the pin's `HasInternalPole`). Toward the vanishing end the
/// sections narrow to the end's point, so a knot there would be an internal pole of the net
/// (row PF2141: three cuts 2.5e-7 to 9e-7 wide on a piece 1.6e-5 long); one span has no cut.
fn close_spans(blend: &Blend, layout: Layout, c: &TangentClose) -> Result<usize, NetError> {
    let wide = |q: &[Hom<f64>]| {
        let point = |h: &Hom<f64>| {
            let [x, y, z, w] = *h;
            Point3::new(x / w, y / w, z / w)
        };
        let mut pts = q.iter().map(point);
        pts.next()
            .is_some_and(|first| pts.any(|p| !first.closer_than(crate::health::NET_TOL, p)))
    };
    // perf: at most 6 more sections per closing piece (3 + 2 + 1), PF2141
    for n in (2..=CLOSE_SPANS).rev() {
        let mut all = true;
        for i in 1..n {
            let q = closing_controls(blend, layout, c, close_at(c, i, n))?;
            if !wide(&q) {
                all = false;
                break;
            }
        }
        if all {
            return Ok(n);
        }
    }
    Ok(1)
}

/// The section's control points on the closing piece `c` at `t`: from its straight feet,
/// the ball about the middle of their offset points.
fn closing_controls(
    blend: &Blend,
    layout: Layout,
    c: &TangentClose,
    t: f64,
) -> Result<Vec<Hom<f64>>, NetError> {
    let no = NetError::Station(StationError::Undecided { t, residual: None });
    let f = station::feet_at(blend, t, c.at(t)).ok_or(no)?;
    let [c1, c2] = f.centres;
    let [r1, _] = f.radii;
    let feet = Feet {
        f: f.p,
        c: (c1 + c2) * 0.5,
        r: r1,
        m: f.m,
        vanishes: blend.vanishes(),
        circle: Circle::of(blend, || None),
    };
    controls(layout, &feet, Vec3::new(0.0, 0.0, 0.0)).ok_or(no)
}

/// The span end at `t` on the closing piece `c`: its sections' control points, their
/// derivatives by differences along the piece (one-sided at its ends).
fn closing_knot(blend: &Blend, layout: Layout, c: &TangentClose, t: f64) -> Result<Knot, NetError> {
    let [t0, t1] = c.t();
    let q = closing_controls(blend, layout, c, t)?;
    #[allow(clippy::cast_precision_loss)]
    let step = (t1 - t0) / (4 * CLOSE_SPANS) as f64;
    let inside = |x: f64| (x - t0) * (x - t1) <= 0.0;
    let side = |dt: f64| {
        let x = t + dt;
        if inside(x) {
            closing_controls(blend, layout, c, x).ok()
        } else {
            None
        }
    };
    let diff = |a: &[Hom<f64>], b: &[Hom<f64>], h: f64| -> Vec<Hom<f64>> {
        a.iter()
            .zip(b)
            .map(|(p, q)| {
                core::array::from_fn(|i| {
                    (q.get(i).copied().unwrap_or(0.0) - p.get(i).copied().unwrap_or(0.0)) / h
                })
            })
            .collect()
    };
    let dq = match (side(-step), side(step)) {
        (Some(l), Some(h)) => diff(&l, &h, 2.0 * step),
        (None, Some(h)) => diff(&q, &h, step),
        (Some(l), None) => diff(&l, &q, step),
        (None, None) => vec![[0.0; 4]; q.len()],
    };
    let [a, b] = c.at(t);
    Ok(Knot {
        t,
        x: [a.x, a.y, b.x, b.y],
        q,
        after: Side { dq, exact: None },
        before: None,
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
    /// retry (RD80, [`Blend::to_nurbs_walled`]); `None` otherwise.
    owed: Option<Owed>,
    /// The coarse net its faces read, where [`BlendNet::coarsened`] merged spans (row PF2287).
    coarse: Option<coarse::Coarse>,
    /// The reserve [`BlendNet::coarsened`] was asked to leave, where it was asked.
    reserve: Option<f64>,
}

/// A decided span as the net stores it: its run, its rows of control points along `u` (the
/// net's degree plus one, four on the Hermite net; the last the next span's first) and its
/// certificate.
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
}

impl Open {
    /// The spans between neighbouring `knots`, not yet cut.
    fn between(knots: &[Knot]) -> impl Iterator<Item = Piece> + '_ {
        knots.windows(2).filter_map(|w| match w {
            [lo, hi] => Some(Piece::Open(Box::new(Self {
                lo: lo.clone(),
                hi: hi.clone(),
                depth: 0,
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
    /// charged one unit per span certificate tried; spans past it are unproven.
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
        self.nurbs(along, &[], tolerance, fit, budget, stop, How::Certified)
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
        )
    }

    /// [`Blend::to_nurbs_across`] under [`Proofs::Defer`] (research 99 §9.1a option (b),
    /// ruled 12-09 from PF2492's measurement; row PF2482): the exact nets of
    /// [`Blend::to_nurbs`] (a round of the revolution class, a walled round) as under
    /// [`Proofs::Prove`], else the pin's sampled fit of [`Blend::to_nurbs_sampled`] (the pin's
    /// `sampled_span_error` with "Certify geometry" off), each span [`SpanProof::Unproven`]
    /// with [`Undecided::Deferred`] and its sampled distance. The net's knots differ from the
    /// certified net's (another refinement rule), within the allowance at the sampled points;
    /// the caller records the face's bounds as deferred (`Owed::BlendNet`,
    /// [`BlendNet::deferred`]).
    ///
    /// [`Proofs::Defer`]: scx_num::Proofs::Defer
    /// [`Proofs::Prove`]: scx_num::Proofs::Prove
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs_across`].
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
    ) -> Result<BlendNet, NetError> {
        check(along, tolerance, fit)?;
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
        // (row PF2149), decided from the definition and the run in the same way
        if how != How::Sampled
            && fit == NetFit::Exact
            && let Some(net) = self.to_nurbs_walled(along, tolerance, budget, stop)?
        {
            return Ok(net);
        }
        if let Section::Smooth { order, .. } = self.section()
            && fit != NetFit::Exact
        {
            return Err(NetError::ContactNeedsExact { fit, order });
        }
        let mut memo = SectionMemo::new();
        let cuts = stationed(self.spine(), cuts(self.spine(), along), stations, tolerance);
        let mut layout = self.layout();
        if layout == Layout::Arc && wide_angle(self, &cuts) {
            layout = Layout::TwoArcs;
        }
        let mut knots = cuts
            .iter()
            .map(|&t| knot(self, layout, t, &mut memo, how))
            .collect::<Result<Vec<_>, _>>()?;
        drop_end_slivers(self.spine(), &mut knots, [true, true], how);
        if how == How::Certified
            && let Some(t) = end_sliver(self.spine(), &knots, [true, true])
        {
            return Err(NetError::EndSliver { t });
        }
        meet_at_ends(&mut knots, tolerance, [true, true]);
        let pieces = Open::between(&knots).collect();
        finish(
            self, along, tolerance, fit, layout, pieces, budget, stop, &mut memo, how,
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
                apart: matches!(self.size(), Size::Offsets([a, b]) if a != b),
            },
            Section::Smooth { order, .. } => Layout::Smooth(super::section::order_of(order)),
        }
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
    /// not read; with none inside it this is [`Blend::to_nurbs`].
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
            How::Certified,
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
    ) -> Result<BlendNet, NetError> {
        let Some(at) = JointsAt::of(along, joints)? else {
            return self.nurbs(along, stations, tolerance, fit, budget, stop, how);
        };
        check(along, tolerance, fit)?;
        if let Section::Smooth { order, .. } = self.section()
            && fit != NetFit::Exact
        {
            return Err(NetError::ContactNeedsExact { fit, order });
        }
        let regions = at.regions(self, along)?;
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
            How::Certified => joints_owed(self, layout, at.all())?,
            How::Sampled | How::Deferred => Vec::new(),
        };
        let mut laid: Vec<Vec<Knot>> = regions
            .iter()
            .map(|(b, run)| {
                stationed(b.spine(), cuts(b.spine(), *run), stations, tolerance)
                    .iter()
                    .map(|&t| knot(b, layout, t, &mut memo, how))
                    .collect::<Result<Vec<_>, _>>()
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
        let mut done: Vec<Laid> = Vec::new();
        for (k, ((b, run), mut knots)) in regions.iter().zip(laid).enumerate() {
            meet_at_ends(&mut knots, tolerance, [k == 0, k + 1 == regions.len()]);
            let pieces = Open::between(&knots).collect();
            let mut spans = decide(
                b, *run, tolerance, fit, layout, pieces, budget, stop, &mut memo, how,
            )?;
            for span in &mut spans {
                if let SpanProof::Certified { bound } = &mut span.proof {
                    *bound = with_owed(*bound, span.t, at.beside(k), &owed);
                }
            }
            done.extend(spans);
        }
        build(self, along, tolerance, fit, layout, &done, at.all(), how)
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

    /// The joints bounding region `k`: the one below it, then the one above.
    fn beside(&self, k: usize) -> impl Iterator<Item = &NetJoint> {
        let below = k
            .checked_sub(1)
            .map_or(self.start.as_ref(), |i| self.inside.get(i));
        let above = if k == self.inside.len() {
            self.end.as_ref()
        } else {
            self.inside.get(k)
        };
        below.into_iter().chain(above)
    }

    /// The run `along` cut at the joints inside it, each region with `blend` cut to the side
    /// of each line its stations lie on, so none of its spans meets a joint's line.
    ///
    /// A region's side of a line is read from the nearest joint on that line: the last one
    /// before it (the side the march crossed onto) or, with none before, the first one after
    /// it (the side it crossed from). A rail may cross one line twice, down and back up (a
    /// foot that dips into a cluster of knots and out again, row PF2589): a farther joint on
    /// the same line names the side beyond the nearer one, not the region's.
    fn regions(&self, blend: &Blend, along: Extent1d) -> Result<Vec<(Blend, Extent1d)>, NetError> {
        let ends: Vec<f64> = core::iter::once(along.min())
            .chain(self.inside.iter().map(|j| j.t))
            .chain(core::iter::once(along.max()))
            .collect();
        ends.windows(2)
            .enumerate()
            .map(|(k, w)| {
                // the joints in the order they are cut (the run's ends first, then the
                // inside ones as they lie), each with whether the region lies above it
                let order = self
                    .start
                    .iter()
                    .map(|j| (j, true))
                    .chain(self.end.iter().map(|j| (j, false)))
                    .chain(self.inside.iter().enumerate().map(|(i, j)| (j, i < k)));
                // the nearest joint on a line: past it toward the region, none on that line
                let between = |j: &NetJoint, above: bool| {
                    self.inside.iter().enumerate().any(|(i, o)| {
                        o.line == j.line
                            && if above {
                                i < k && o.t > j.t
                            } else {
                                i >= k && o.t < j.t
                            }
                    })
                };
                let b = order.filter(|&(j, above)| !between(j, above)).try_fold(
                    blend.clone(),
                    |b, (j, above)| {
                        let low = if above { !j.low_below } else { j.low_below };
                        side(&b, j, low).ok_or(NetError::Joint { t: j.t })
                    },
                )?;
                match w {
                    [lo, hi] => Ok((b, Extent1d::new(*lo, *hi).ok_or(NetError::Refused)?)),
                    _ => Err(NetError::Refused),
                }
            })
            .collect()
    }
}

/// What a span within each of `joints`' `P.t` owes: the joint, and the spread of the sections
/// across it ([`crossing_owed`]).
fn joints_owed(
    blend: &Blend,
    layout: Layout,
    joints: Vec<NetJoint>,
) -> Result<Vec<(NetJoint, f64)>, NetError> {
    joints
        .into_iter()
        .map(|j| {
            crossing_owed(blend, layout, &j)
                .map(|o| (j, o))
                .ok_or(NetError::Joint { t: j.t })
        })
        .collect()
}

/// The certified `bound` of the span over `t` with what it owes the joints `beside` its
/// region, rounded up.
fn with_owed<'a>(
    bound: f64,
    [lo, hi]: [f64; 2],
    beside: impl Iterator<Item = &'a NetJoint>,
    owed: &[(NetJoint, f64)],
) -> f64 {
    beside
        .filter_map(|b| owed.iter().find(|(j, _)| j.t == b.t))
        .filter(|(j, _)| lo <= j.ts.hi && hi >= j.ts.lo)
        .fold(bound, |b, (_, o)| (Ivl::from(b) + Ivl::from(*o)).hi)
}

/// `j` as a net's parts claim it, its box proved again ([`Blend::rail_joint`], from the box's
/// middle) and grown to hold the one just proved. A box that holds the proof's is kept as it
/// is.
fn joint_proved(blend: &Blend, j: &NetJoint) -> Result<NetJoint, NetError> {
    let [a, b, c, d] = j.x.map(Ivl::mid);
    let seed = [Point2::new(a, b), Point2::new(c, d)];
    let no = NetError::Joint { t: j.t };
    let found = blend
        .rail_joint(j.line, j.t, seed, 1.0)
        .map_err(|_| no)?
        .net;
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
/// support), `None` where it lies wholly on the other side.
fn side(b: &Blend, j: &NetJoint, low: bool) -> Option<Blend> {
    let Surface::Nurbs(n) = b.supports().get(j.line.support)?.surface() else {
        return None;
    };
    let d = n.knot_vector(j.line.axis).domain();
    if j.line.knot >= d.max() {
        return low.then(|| b.clone());
    }
    if j.line.knot <= d.min() {
        return (!low).then(|| b.clone());
    }
    b.piece(j.line, low)
}

/// The distance between any two sections of stations across `j`'s line (on either piece
/// or between them), rounded up: [`Blend::to_nurbs_across`]'s owed term. `None` where the
/// sections are not enclosed (a Gⁿ section, read only from [`Blend::section_at`], among them).
fn crossing_owed(blend: &Blend, layout: Layout, j: &NetJoint) -> Option<f64> {
    let cf = station::crossing_feet(blend, j.line, j.ts, j.x)?;
    let feet = Feet {
        f: cf.f,
        c: cf.c,
        r: cf.r,
        m: cf.m,
        vanishes: blend.vanishes(),
        circle: Circle::of(blend, || None),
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

fn check(along: Extent1d, tolerance: f64, fit: NetFit) -> Result<(), NetError> {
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

/// The shortest span, per unit of `1 + |t|` of the spine parameter, a station may leave
/// beside a cut ([`stationed`]): the cube root of the unit roundoff, where the rounding of a
/// span's coordinates, carried into its second derivative over the span's width squared,
/// balances the truncation of the station's own solve (as a central difference's step).
const SHORT_SPAN: f64 = 6.055_454_452_393_343e-6;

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
/// one within [`SHORT_SPAN`] of a cut in the spine parameter: on a span that short, the
/// rounding of its rows' coordinates fills the rail's second derivative, which the turn's
/// section mitre solves on (row PF2811: near-tangent joins put the crossing `8.9e-8` and
/// `5.8e-7` past the edge's end, `4e-5` and `9.3e-5` along the spine, and the section's
/// meeting never settled within its `1e-12` of the size).
fn stationed(spine: &Spine, mut cuts: Vec<f64>, stations: &[f64], tolerance: f64) -> Vec<f64> {
    let (Some(&t0), Some(&t1)) = (cuts.first(), cuts.last()) else {
        return cuts;
    };
    for &t in stations {
        if !(t > t0 && t < t1) {
            continue;
        }
        let p = spine.point(t);
        let at = cuts.partition_point(|&c| c < t);
        let near = |i: usize| {
            cuts.get(i).is_some_and(|&c| {
                c == t
                    || (t - c).abs() <= SHORT_SPAN * (1.0 + t.abs().max(c.abs()))
                    || (spine.point(c) - p).length() <= tolerance
            })
        };
        if !(near(at) || at.checked_sub(1).is_some_and(near)) {
            cuts.insert(at, t);
        }
    }
    cuts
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
            let f = station_feet(blend, &s);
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
    pieces: Vec<Piece>,
    budget: &mut Budget,
    stop: &Stop,
    memo: &mut SectionMemo,
    how: How,
) -> Result<BlendNet, NetError> {
    let done = decide(
        blend, along, tolerance, fit, layout, pieces, budget, stop, memo, how,
    )?;
    build(blend, along, tolerance, fit, layout, &done, Vec::new(), how)
}

/// Every piece decided, bisected where over the tolerance: the spans in order.
#[allow(clippy::too_many_arguments)]
fn decide(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    fit: NetFit,
    layout: Layout,
    pieces: Vec<Piece>,
    budget: &mut Budget,
    stop: &Stop,
    memo: &mut SectionMemo,
    how: How,
) -> Result<Vec<Laid>, NetError> {
    let mut stack: Vec<Piece> = pieces.into_iter().rev().collect();
    let mut done: Vec<Laid> = Vec::new();
    let mut out_of_budget = false;
    while let Some(p) = stack.pop() {
        stop.check()?;
        let p = match p {
            Piece::Kept(span) => {
                done.push(span);
                continue;
            }
            Piece::Open(p) => p,
        };
        let allow = fit.allowance(tolerance, along, p.lo.t, p.hi.t);
        if !out_of_budget && budget.charge(1).is_err() {
            out_of_budget = true;
        }
        if how.samples() {
            // the pin's sampled fit: a span is kept where its sample points are within
            // the allowance, else halved
            let s = sampled(blend, layout, &p.lo, &p.hi, memo);
            let over = !(s <= allow) && p.depth < MAX_DEPTH;
            if over
                && bisect(
                    blend,
                    layout,
                    p.lo.clone(),
                    p.hi.clone(),
                    p.depth,
                    &mut stack,
                    memo,
                    how,
                )
                .is_ok()
            {
                continue;
            }
            done.push(Laid::of(
                &p.lo,
                &p.hi,
                SpanProof::Unproven {
                    sampled: s,
                    why: how.unproven(),
                },
            ));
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
            Cert::Over(bound) => if p.depth < MAX_DEPTH {
                None
            } else {
                let s = sampled(blend, layout, &p.lo, &p.hi, memo);
                Some(SpanProof::Unproven {
                    sampled: s,
                    why: Undecided::Floor,
                })
            }
            .map_or_else(
                || {
                    let parts = parts_for(bound / allow, p.depth);
                    (parts > 2
                        && divide(
                            blend, layout, &p.lo, &p.hi, parts, p.depth, &mut stack, memo,
                        )
                        .is_some())
                    .then_some(None)
                    .or_else(|| {
                        bisect(
                            blend,
                            layout,
                            p.lo.clone(),
                            p.hi.clone(),
                            p.depth,
                            &mut stack,
                            memo,
                            how,
                        )
                        .err()
                    })
                },
                |pr| Some(Some(pr)),
            )
            .map_or(SpanProof::Certified { bound: f64::NAN }, |x| {
                x.unwrap_or(SpanProof::Certified { bound: f64::NAN })
            }),
            Cert::Failed(why) => {
                let s = sampled(blend, layout, &p.lo, &p.hi, memo);
                if split(why, s) {
                    match bisect(
                        blend,
                        layout,
                        p.lo.clone(),
                        p.hi.clone(),
                        p.depth,
                        &mut stack,
                        memo,
                        how,
                    ) {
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
    }
    Ok(done)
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
) -> Option<()> {
    let n = parts as f64;
    let mut inner = Vec::with_capacity(parts - 1);
    for i in 1..parts {
        let f = i as f64 / n;
        let t = lo.t + (hi.t - lo.t) * f;
        if !(t > lo.t && t < hi.t) || inner.last().is_some_and(|k: &Knot| !(t > k.t)) {
            return None;
        }
        inner.push(knot(blend, layout, t, memo, How::Certified).ok()?);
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
            })));
        }
    }
    Some(())
}

/// The halves of `lo..hi` pushed, the lower on top; where the middle has no station, the
/// span unproven at the floor.
fn bisect(
    blend: &Blend,
    layout: Layout,
    lo: Knot,
    hi: Knot,
    depth: usize,
    stack: &mut Vec<Piece>,
    memo: &mut SectionMemo,
    how: How,
) -> Result<(), Option<SpanProof>> {
    let mid = 0.5 * (lo.t + hi.t);
    if !(mid > lo.t && mid < hi.t) {
        let s = sampled(blend, layout, &lo, &hi, memo);
        return Err(Some(SpanProof::Unproven {
            sampled: s,
            why: Undecided::Floor,
        }));
    }
    let Ok(m) = knot(blend, layout, mid, memo, how) else {
        let s = sampled(blend, layout, &lo, &hi, memo);
        return Err(Some(SpanProof::Unproven {
            sampled: s,
            why: Undecided::Floor,
        }));
    };
    stack.push(Piece::Open(Box::new(Open {
        lo: m.clone(),
        hi,
        depth: depth + 1,
    })));
    stack.push(Piece::Open(Box::new(Open {
        lo,
        hi: m,
        depth: depth + 1,
    })));
    Ok(())
}

/// The net of the decided spans, in order. Every net is made here, and its run is its
/// first and last knots to the bit: a run they differ from in value is refused, the net
/// then having a surface where its run has none or the other way round.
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
) -> Result<BlendNet, NetError> {
    let mut net = build_led(blend, along, tolerance, layout, done, how, Leader::Spine)?;
    net.fit = fit;
    net.joints = joints;
    Ok(net)
}

/// [`build`] for a net whose `u` runs along the spine by `leader`: the spans' `t` are `u`,
/// and the run `along` is in spine parameters, its ends' `u` the first and last knots to the
/// bit. With [`Leader::Spine`] the net is [`build`]'s; with no joints and an exact fit.
fn build_led(
    blend: &Blend,
    along: Extent1d,
    tolerance: f64,
    layout: Layout,
    done: &[Laid],
    how: How,
    leader: Leader,
) -> Result<BlendNet, NetError> {
    let cols = layout.controls();
    // the degree along `u` is the spans' (one row more than it each): every span the same
    let degree = done
        .first()
        .map_or(HERMITE_DEGREE, |s| s.rows.len().saturating_sub(1));
    let mut spans = Vec::new();
    for (i, span) in done.iter().enumerate() {
        let ([lo, hi], c) = (span.t, &span.rows);
        if !coefs_valid(c) || c.len() != degree + 1 || c.iter().any(|r| r.len() != cols) {
            return Err(NetError::Net(NurbsSurfaceError::BadWeights(
                scx_nurbs_surface::WeightCause::NotPositive {
                    row: degree * i,
                    col: 0,
                    weight: f64::NAN,
                },
            )));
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
    )?;
    Ok(BlendNet {
        blend: blend.clone(),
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
        coarse: None,
        reserve: None,
    })
}

/// The net of `spans` in order, each its run and `degree + 1` rows along `u` (the last row
/// the next span's first): clamped, each inner span end `degree` times, the net in Bézier
/// form along `u`.
fn surface_of<'a>(
    layout: Layout,
    degree: usize,
    spans: impl Iterator<Item = ([f64; 2], &'a [Vec<Hom<f64>>])>,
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
    NurbsSurface::from_homogeneous(
        ku,
        kv,
        Net::new(rows, cols, weighted).map_err(refuse)?,
        Net::new(rows, cols, weights).map_err(refuse)?,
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
    /// certified and sampled spans are mixed.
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
    /// proved against the blend by the certificate that proved it when it was built, with the
    /// same allowance; its bound is that proof's. A span claimed sampled or closing carries
    /// no proof of the net and stays what it was.
    ///
    /// Only a bound beside a rail joint may differ from the one built: the joint's box is
    /// proved again from its middle and the bound covers both boxes. The allowance limits a
    /// span's own bound, before its joints' share is added, here as in the build, so that
    /// growth never refuses a net; and the joints stay as stored, so it does not add up.
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] and [`NetError::ContactNeedsExact`] as [`Blend::to_nurbs`];
    /// [`NetError::Parts`] where the net is not one a build gives; [`NetError::NotProved`]
    /// where a certified span, or a joint beside one, is not proved.
    pub fn from_parts(parts: NetParts) -> Result<Self, NetError> {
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
        if let Some(along) = revolved {
            return Self::revolved_from(&blend, along, tolerance, fit, &joints, &claims, &net);
        }
        let ku = net.knot_vector(ParamAxis::U);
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
        check(along, tolerance, fit)?;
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
            coarse: None,
            reserve: None,
        };
        let open = n.open(along).ok_or(NetError::Parts(PartsCause::Proof))?;
        let at = JointsAt::of(open, &n.joints).map_err(|_| NetError::Parts(PartsCause::Joint))?;
        let kept = at.as_ref().map_or_else(Vec::new, JointsAt::all);
        let placed = |j: &NetJoint| ends.contains(&j.t);
        if kept != n.joints || !at.iter().flat_map(|a| &a.inside).all(placed) {
            return Err(NetError::Parts(PartsCause::Joint));
        }
        let bounds = n.proved(open, at.as_ref()).map_err(|e| match e {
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
        Ok(match reserve {
            Some(r) => n.coarsened(r),
            None => n,
        })
    }

    /// A revolution net's parts ([`NetParts::revolved`]): the net is exact from the
    /// definition, so it is built again over its run and must be the one read, to the bit,
    /// with every span claimed certified; its bounds are the build's.
    fn revolved_from(
        blend: &Blend,
        along: Extent1d,
        tolerance: f64,
        fit: NetFit,
        joints: &[NetJoint],
        claims: &[SpanClaim],
        net: &NurbsSurface<3>,
    ) -> Result<Self, NetError> {
        if fit != NetFit::Exact || !joints.is_empty() {
            return Err(NetError::Parts(PartsCause::Section));
        }
        let built = blend
            .to_nurbs_revolved(along, tolerance)?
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
        Ok(built)
    }

    /// The bound of each certified span, proved from the net's stored rows as its build did:
    /// region by region between the joints `at` of the run `open`, with the region's
    /// allowance and what the span owes its joints, their boxes proved again too.
    fn proved(&self, open: Extent1d, at: Option<&JointsAt>) -> Result<Vec<Option<f64>>, NetError> {
        let claimed = |p: SpanProof| matches!(p, SpanProof::Certified { .. });
        let mut out = vec![None; self.spans.len()];
        if !self.spans.iter().any(|s| claimed(s.proof)) {
            return Ok(out);
        }
        if self.degree() != HERMITE_DEGREE {
            // a walled net, proved by its closed form's certificate (from_parts routed it)
            return self
                .walled_proved()
                .unwrap_or(Err(NetError::Parts(PartsCause::Spans)));
        }
        let (regions, owed) = match at {
            Some(a) => {
                let joints = a
                    .all()
                    .iter()
                    .map(|j| joint_proved(&self.blend, j))
                    .collect::<Result<_, _>>()?;
                (
                    a.regions(&self.blend, open)?,
                    joints_owed(&self.blend, self.layout, joints)?,
                )
            }
            None => (vec![(self.blend.clone(), open)], Vec::new()),
        };
        let mut memo = SectionMemo::new();
        // the region and the upper end of the span before, whose knot is the next one's lower
        let mut last: Option<(usize, Knot)> = None;
        for (slot, span) in out.iter_mut().zip(self.laid()) {
            if !claimed(span.proof) {
                continue;
            }
            let [a, b] = span.t;
            let over = |bound: f64| NetError::NotProved { t: [a, b], bound };
            let at_knot = |blend: &Blend, t: f64, memo: &mut SectionMemo| {
                knot(blend, self.layout, t, memo, How::Certified).map_err(|_| over(f64::INFINITY))
            };
            let k = regions
                .iter()
                .position(|(_, run)| run.min() <= a && b <= run.max())
                .ok_or(NetError::Parts(PartsCause::Joint))?;
            let Some((blend, run)) = regions.get(k) else {
                return Err(NetError::Parts(PartsCause::Joint));
            };
            let lo = match last.take() {
                Some((r, n)) if r == k && n.t == a => n,
                _ => at_knot(blend, a, &mut memo)?,
            };
            let hi = at_knot(blend, b, &mut memo)?;
            let allow = self.fit.allowance(self.tolerance, *run, a, b);
            let bound = match certify(blend, self.layout, &lo, &hi, &span.rows, allow, &mut memo) {
                Cert::Within(bound) => bound,
                Cert::Over(bound) => return Err(over(bound)),
                Cert::Failed(_) => return Err(over(f64::INFINITY)),
            };
            let beside = at.into_iter().flat_map(|j| j.beside(k));
            *slot = Some(with_owed(bound, span.t, beside, &owed));
            last = Some((k, hi));
        }
        Ok(out)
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
        let mut out = Self {
            coarse: None,
            reserve: None,
            ..self.clone()
        };
        if !(reserve >= 0.0) || !reserve.is_finite() {
            return out;
        }
        out.coarse = self.coarse_net(reserve);
        out.reserve = Some(reserve);
        out
    }

    fn coarse_net(&self, reserve: f64) -> Option<coarse::Coarse> {
        if self.how != How::Certified
            || self.leader != Leader::Spine
            || self.degree() != HERMITE_DEGREE
        {
            return None;
        }
        let open = self.open(self.along)?;
        let mut slack = f64::INFINITY;
        for s in &self.spans {
            match s.proof {
                SpanProof::Certified { bound } => {
                    let (a, b) = (s.along.min(), s.along.max());
                    let allow = self.fit.allowance(self.tolerance, open, a, b);
                    slack = slack.min(round_down(round_down(allow - bound) - reserve));
                }
                SpanProof::Closing { .. } => {}
                SpanProof::Unproven { .. } => return None,
            }
        }
        if !(slack > 0.0) || !slack.is_finite() {
            return None;
        }
        let spine = self.blend.spine();
        let cut = cuts(spine, self.along);
        let joint = |t: f64| self.joints.iter().any(|j| j.t == t);
        let keep = |t: f64| cut.contains(&t) || joint(t) || breaks::at_spine_knot(spine, t);
        let spans = coarse::coarsen(self.laid().collect(), slack, keep)?;
        if spans.len() == self.spans.len() {
            return None;
        }
        let removed = spans.iter().fold(0.0_f64, |m, s| m.max(s.moved));
        let rows = spans.iter().map(|s| (s.t, s.rows.as_slice()));
        let surface = surface_of(self.layout, HERMITE_DEGREE, rows).ok()?;
        Some(coarse::Coarse { surface, removed })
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

    /// The spans in order as stored, read from the net's rows.
    fn laid(&self) -> impl Iterator<Item = Laid> + '_ {
        let cols = self.layout.controls();
        let degree = self.degree();
        // every net is built from its homogeneous points
        let (wp, w) = match (self.net.weighted_points(), self.net.weights()) {
            (Some(wp), Some(w)) => (wp.points(), w.points()),
            _ => (&[][..], &[][..]),
        };
        let row = move |i: usize| -> Vec<Hom<f64>> {
            wp.iter()
                .zip(w)
                .skip(i * cols)
                .take(cols)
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

    /// Where the net was built by the pin's sampled fit ([`Blend::to_nurbs_sampled`]): the
    /// largest of its spans' sampled distances. Not a bound; the caller records it as
    /// sampled (`Owed::TraceAtSeam`). `None` for a certified net.
    #[must_use]
    pub fn sampled(&self) -> Option<f64> {
        (self.how == How::Sampled).then(|| self.largest_sampled())
    }

    /// Where the net was built under [`scx_num::Proofs::Defer`] ([`Blend::to_nurbs_deferred`])
    /// by the sampled fit: the largest of its spans' sampled distances, an estimate, not a
    /// bound, and the basis a record of it carries ([`Basis::Deferred`], the span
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
    fn is_far(&self) -> bool {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in self.net.points().points() {
            for ((l, h), x) in lo.iter_mut().zip(hi.iter_mut()).zip(p) {
                *l = l.min(*x);
                *h = h.max(*x);
            }
        }
        let extent = lo.iter().zip(&hi).fold(0.0_f64, |m, (l, h)| m.max(h - l));
        let reach = lo.iter().chain(&hi).fold(0.0_f64, |m, x| m.max(x.abs()));
        extent.is_finite() && extent > 0.0 && reach.is_finite() && reach > FAR_REACH * extent
    }

    /// An interval holding the equal-area weight of its Gⁿ section (the pin's thumbweight)
    /// at every station of the net: the hull of each span's, from the series its certificate
    /// reads (the pin's `recertify_with_thumbweight`). It is worked out again on each call.
    /// `None` for another section or fullness, a net with joints or a span not certified
    /// (sampled, unproven, a closing piece), and where a span's weight is not decided.
    #[must_use]
    pub fn thumbweight(&self) -> Option<Ivl> {
        let Layout::Smooth(n) = self.layout else {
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
                knot(&self.blend, self.layout, t, memo, How::Certified).ok()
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
    /// [`CLOSE_SPANS`] spans (fewer where a cut's section is one point, row PF2141), their
    /// sections built from the piece's straight feet
    /// ([`SpanProof::Closing`], research 80 `BL52d`).
    ///
    /// # Errors
    ///
    /// [`NetError::Refused`] where the net crosses rail joints, or a piece does not begin at
    /// an end of the net or runs back over it, or is too short to cut; [`NetError::Station`] where a piece's feet have no section; those of the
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
        if self.leader != Leader::Spine && !closes.is_empty() {
            // a revolution net's stations are one section turned, so its supports never
            // close: no tangent close meets its run
            return Err(NetError::Refused);
        }
        let (t0, t1) = (self.along.min(), self.along.max());
        if self.joints.iter().any(|j| j.ts.lo > t0 && j.ts.hi < t1) {
            // a joined net's runs are each a cut blend (research 80 `BL45e`): not run on
            return Err(NetError::Refused);
        }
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
            let mut from = knot(&self.blend, self.layout, t0, &mut memo, self.how)?;
            // the piece starts on the row the net stores
            let row = if at_end {
                done.last().and_then(|s| s.rows.last())
            } else {
                done.first().and_then(|s| s.rows.first())
            };
            from.q.clone_from(row.ok_or(NetError::Refused)?);
            let spans = close_spans(&self.blend, self.layout, c)?;
            let mut ks = vec![from];
            let mut before = t0;
            for i in 1..=spans {
                // the last is the piece's own end, which the sum can round off
                let t = if i == spans {
                    t1
                } else {
                    close_at(c, i, spans)
                };
                if !(if at_end { t > before } else { t < before }) {
                    return Err(NetError::Refused);
                }
                before = t;
                ks.push(closing_knot(&self.blend, self.layout, c, t)?);
            }
            // the piece's own end is the run's new end, where the rails meet (WR-594)
            if let Some(end) = ks.last_mut() {
                meet_at_end(&mut end.q, self.tolerance);
            }
            let degree = self.degree();
            let mut spans: Vec<Laid> = ks
                .windows(2)
                .filter_map(|w| match w {
                    [a, b] => {
                        let sampled = closing_sampled(&self.blend, self.layout, c, a, b);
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
        )
    }

    /// The net of the same blend over `along`: the spans inside it kept with their
    /// certificates, the spans its ends cut or add certified.
    /// A net across rail joints is built afresh over `along` ([`Blend::to_nurbs_across`]).
    ///
    /// # Errors
    ///
    /// Those of [`Blend::to_nurbs`].
    pub fn edited(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NetError> {
        self.edited_fine(along, budget, stop)
            .map(|n| self.coarsened_as(n))
    }

    /// [`Self::edited`] before it is coarsened.
    fn edited_fine(
        &self,
        along: Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, NetError> {
        if self.leader != Leader::Spine {
            // exact, from the definition: built afresh over the new run
            return self
                .blend
                .to_nurbs_revolved(along, self.tolerance)?
                .ok_or(NetError::Refused);
        }
        if self.degree() != HERMITE_DEGREE {
            // a walled net: from the definition, built afresh over the new run (walled
            // there, or the Hermite net where the run leaves the spine's domain)
            return self
                .blend
                .nurbs(along, &[], self.tolerance, self.fit, budget, stop, self.how);
        }
        if !self.joints.is_empty() {
            // a joined net's runs are each a cut blend: built afresh over the new run
            return self.blend.nurbs_across(
                along,
                &self.joints,
                &[],
                self.tolerance,
                self.fit,
                budget,
                stop,
                self.how,
            );
        }
        check(along, self.tolerance, self.fit)?;
        let open = self.open(along).unwrap_or(along);
        let (t0, t1) = (along.min(), along.max());
        let blend = &self.blend;
        let mut memo = SectionMemo::new();
        let mut pieces = Vec::new();
        let (first, last) = (self.along.min(), self.along.max());
        // new spans below the old run, cut at the spine's knots
        let fresh = |lo: f64, hi: f64, pieces: &mut Vec<Piece>, memo: &mut SectionMemo| {
            let ext = Extent1d::new(lo, hi).ok_or(NetError::Refused)?;
            let ks = cuts(blend.spine(), ext)
                .into_iter()
                .map(|t| knot(blend, self.layout, t, memo, self.how))
                .collect::<Result<Vec<_>, _>>()?;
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
                let mut lo = knot(blend, self.layout, a.max(t0), &mut memo, self.how)?;
                let mut hi = knot(blend, self.layout, b.min(t1), &mut memo, self.how)?;
                // an end the net stores keeps its row, which the neighbour's certificate reads
                if let (true, Some(first)) = (a >= t0, span.rows.first()) {
                    lo.q.clone_from(first);
                }
                if let (true, Some(last)) = (b <= t1, span.rows.last()) {
                    hi.q.clone_from(last);
                }
                pieces.push(Piece::Open(Box::new(Open { lo, hi, depth: 0 })));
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
            pieces,
            budget,
            stop,
            &mut memo,
            self.how,
        )?;
        build(
            blend,
            along,
            self.tolerance,
            self.fit,
            self.layout,
            &done,
            Vec::new(),
            self.how,
        )
    }
}

#[cfg(test)]
pub(super) mod tests;
