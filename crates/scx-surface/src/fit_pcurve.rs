// Written for solidcorex. Apache-2.0.
//! A pcurve fitted to an edge (FT5; 75 §13.54, 77 §2): the 2-D B-spline in a face's uv
//! whose image on the surface is within an aim of the edge's 3-D curve at the edge's own
//! parameter, for the curves [`pcurve_of`] has no exact pcurve for.
//!
//! [`fit_pcurve`] tries [`pcurve_of`] first and returns its exact pcurve where there is
//! one; [`spline_pcurve`] always fits (a caller that needs a B-spline: a writer, a
//! sweep). The fit:
//!
//! - **The uv source**: the 3-D curve through the surface's closed-form chart inverse
//!   ([`OnChart`]), each periodic coordinate unwrapped along the curve as [`pcurve_of`]
//!   does (a dense walk, each step halved while it turns an eighth of a period) and lifted
//!   by the straight line through the middle of the band the walk spans. A band half a
//!   period wide or more (a curve that swings round and back) is cut into pieces of the walk,
//!   each with its own line, until each is narrower; a curve meeting the axis inside the interval is [`PcurveFitError::CrossesPole`] (the caller splits there).
//!   An end on the axis (a sphere's pole, a cone's apex) holds one `u` over its pole
//!   stretch, the piece of the curve within a few aims of the axis (`HOLD`): the chart's
//!   `u` where the stretch begins, so the pcurve reaches the pole along one meridian, as the
//!   body's pole check asks (PF3997).
//! - **The fit**: FT3's halving search ([`fit_within_by`]) samples that source in uv and
//!   fits it by least squares at the edge's parameters, one knot a round at the middle of
//!   the worst span. After 64 such rounds every span past the aim is cut each round at the
//!   joint nearest its middle, a knot of the edge curve or a crossing of the face's knot line,
//!   as the pin's march ends a step at each knot. It is cut first at the uv's kinks, where the uv is less smooth than
//!   the fit: the curve's knots of low continuity and, on a NURBS face, where the curve
//!   crosses the face's knot lines of low continuity or its seam. Each piece is fitted on
//!   its own and the pieces joined, C0 at each kink (`fit_by_pieces`). A pole stretch and the
//!   piece it joins are held to one direction where they meet, unless the curve turns there
//!   (`UvSource::joint`); the rest is then cut at the curve's corners alone, so that it has room
//!   to turn from the meridian to the curve.
//! - **The bend**: on a surface with a pole, a fit seen within the aim whose image bends far
//!   tighter than the curve does is refined on, for a bounded number of rounds (`Bend`).
//! - **The acceptance**: every span of every fit is certified by [`pcurve_edge_gap`] (in
//!   closed form on a NURBS face), the distance in 3-D between the surface's point at the
//!   fit and the edge's point at the same parameter, to the aim. A fit is returned only when
//!   every span is within it ([`Ended::Within`]); otherwise [`PcurveFitError::Missed`] holds
//!   the last fit made. Under [`Proofs::Defer`] (research 99, fast mode, `PF2481`) a span
//!   whose sampled distance is at most half the aim states twice that distance and skips the
//!   proof, as the pin's "Certify geometry" off takes `2 s` for a trim's gap
//!   (`sampled_trim_raise_distance`); the fit is then [`FittedPcurve::deferred`]. Under
//!   [`Proofs::Sample`] (`PF4445`) a span is taken on its samples, as the pin's fit takes one
//!   (`test_span_accuracy`), stating twice the distance seen where that is within the aim,
//!   and the fit states twice the largest distance seen, also at the pin's samples of the
//!   whole trim (`sampled_stated`); a span seen within the aim but twice that past it is
//!   proved as under Prove (`PF5119`).
//!
//! **Past a pole** (`PF7719`). A curve that passes a NURBS face's pole at a distance `d` turns half
//! round it within a few `d`, and where `d` is near the aim a fit may take any turn there: the
//! image stands within the aim of the edge all the same, but swings to and fro, bent at a radius
//! of `1e-6` where the edge is straight (a ball of radius 1 cut `1e-5` off its pole). So there the
//! image is also held to the edge's own foot on the face, within `r^2 / (50 L)` at `r` from the
//! pole, `L` the edge's reach from it ([`PastPole`]). An edge that passes within the aim, or eight
//! aims off or more, is fitted by the aim alone. This is a rule for where the search halves, read
//! at samples; it is not proved of the fit returned, whose certificate is of the 3-D gap alone.
//!
//! The gap is in 3-D, not in uv: a pcurve's error in uv near a pole moves the surface's
//! point by next to nothing, and on a cylinder of radius `r` an error in `u` moves it by
//! `r` times as much as the same error in `v` would on a plane.
//!
//! A curve whose certified distance from the surface is past the aim has no pcurve within
//! it, so that is refused ([`PcurveFitError::OffSurface`]) rather than fitted to the cap.
//! The distance is asked before the fit when the curve is seen off the surface at a sample
//! (its nearest point there farther than the aim), and otherwise only if the search ends
//! short: proving a long curve on the surface costs about as much as the fit's last round.
//! A distance equal to the aim within [`AT_AIM`] of it leaves the fit no room either: no
//! image's certified gap gets under the aim, and the search would halve to the cap. It is
//! refused the same way (two walls that overlap by the zone meet half of it, the writer's
//! aim, off each).
//!
//! On a NURBS face, which has no chart, the uv source is the surface's certified nearest
//! point ([`Surface::invert`]) at each sample, warm-started from a dense walk along the
//! curve; the acceptance is the same [`pcurve_edge_gap`]. The NURBS uv has no period: a
//! closed face's uv meets itself along its seam, so a curve that crosses the seam inside the
//! interval (or whose nearest point jumps anywhere) is [`PcurveFitError::Jumps`] and the
//! caller splits there; an end on the seam takes the copy of the seam nearest the rest of
//! the curve, and an end on a degenerate edge (a pole) takes the coordinate the curve tends
//! to there.
//!
//! A procedural face is fitted on its net ([`Procedural::net`](crate::Procedural::net)), the
//! net's uv being the surface's: a blend's net is the surface itself, so the fit is on that
//! NURBS surface; any other's net is within [`Procedural::bound`](crate::Procedural::bound) of
//! it at the same uv, so the uv source is the net's nearest point, and the acceptance
//! [`pcurve_edge_gap`] reads the procedural surface itself (its net's gap widened by the
//! bound). That needs the bound certified and under the aim (decided up front): a net whose
//! bound is unproven, or at or past the aim, leaves no room for a fit, and is
//! [`PcurveFitError::ProceduralFace`]. The pin fits its pcurves by inversion on its exact
//! surface of revolution or extrusion the same way. A bound under the aim but near it leaves
//! the net's own gap little room: a span's bracket then ends at the net's width
//! ([`pcurve_edge_gap`] widens a straddle by twice the bound), the span is halved as any
//! span not proved within, and a search that never proves it ends short
//! ([`PcurveFitError::Missed`], `PF1648`), never searching on.
//!
//! [`pcurve_edge_gap`]: crate::pcurve_edge_gap

use core::cell::OnceCell;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use scx_curve::{Chart, Curve, Curve2, OnChart, bounded_radius_tol};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Method, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::trig::Trig;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{
    CLOSE, Certified, CurveFn, Ended, FitAim, FitError, Fitted, Joint, MAX_CONTROL_POINTS,
    SpanBound, SpanCertificate, fit_within_by, fit_within_most_by,
};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};

use crate::common::Axes;
use crate::gap::{Aim, Bracket, GapError, Short, curve_surface_gap, span_gaps};
use crate::nurbs_invert::{invert, local_foot};
use crate::part_foot::Parts;
use crate::pcurve::{DENSE, PcurveError, axis_crossing, coord, in_window, pcurve_of, walk_samples};
use crate::{NetProof, Surface, SurfaceError};

/// The degree a pcurve is fitted at unless the caller asks for another.
pub const PCURVE_DEGREE: usize = 3;

/// The halvings the walk takes into an end on a NURBS face's pole before it takes the
/// coordinate's limit there.
const POLE_APPROACH: i32 = 8;

/// The pole stretch of an end on the axis reaches this many aims off the axis ([`UvSource`]):
/// the use's reach in the body's pole check is its bound (at most the aim) and its edge's
/// accuracy (under the aim), and the lift stands up to its bound off the curve.
const HOLD: f64 = 3.0;

/// The far end of the pole stretch at an end on the axis (the start for [`Approach::Above`],
/// the end for [`Approach::Below`]): the parameter nearest the other end such that the curve
/// stays within `hold` of the axis from there to this end, read from the dense samples `ts`
/// and refined by halving between the first sample past `hold` and its neighbour (a fixed
/// number of halvings, the same on every platform). A curve within `hold` throughout is held
/// throughout.
fn pole_stretch(
    off_axis: &impl Fn(f64) -> f64,
    ts: &[f64; DENSE],
    hold: f64,
    side: Approach,
) -> f64 {
    let at_start = matches!(side, Approach::Above);
    let order: Vec<usize> = if at_start {
        (0..DENSE).collect()
    } else {
        (0..DENSE).rev().collect()
    };
    let (first, last) = (ts[0], ts[DENSE - 1]);
    let at = |i: usize| ts.get(i).copied();
    let Some(k) = order
        .iter()
        .position(|&i| at(i).is_some_and(|t| off_axis(t) > hold))
    else {
        return if at_start { last } else { first };
    };
    let pick = |j: Option<usize>| j.and_then(|j| order.get(j)).and_then(|&i| at(i));
    let (Some(mut out), Some(mut inside)) = (pick(Some(k)), pick(k.checked_sub(1))) else {
        return if at_start { first } else { last };
    };
    for _ in 0..64 {
        let m = 0.5 * (out + inside);
        if m == out || m == inside {
            break;
        }
        if off_axis(m) > hold {
            out = m;
        } else {
            inside = m;
        }
    }
    inside
}

/// What a fitted pcurve is asked for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PcurveAim {
    /// The largest distance, in mm, between the surface's point at the pcurve and the
    /// edge's point at the same parameter: finite and above zero.
    pub within: f64,
    /// The fit's degree, `1..=MAX_DEGREE` ([`PCURVE_DEGREE`] unless asked otherwise).
    pub degree: usize,
    /// Whether every span's gap is proved ([`Proofs::Prove`], the default), a span seen
    /// well within the aim may state twice what was seen ([`Proofs::Defer`]), or a span is
    /// taken on its samples, stating twice what was seen, where that is within the aim and
    /// proved otherwise, and the fit states twice the largest distance seen
    /// ([`Proofs::Sample`]).
    pub proofs: Proofs,
    /// A place of the edge already known, which the uv is followed from on a face held as a
    /// net, on the part of the net the place is on alone; `None` asks for the point of the whole
    /// net nearest the edge's start. A net can pass one place twice (a cylinder's continued past a
    /// whole turn, row `PF7972`; one that turns back over itself), and the nearest point alone does
    /// not say which of its sheets the curve is on.
    pub start: Option<PcurveStart>,
}

impl PcurveAim {
    /// A fit to `within` mm at [`PCURVE_DEGREE`].
    #[must_use]
    pub const fn within(within: f64) -> Self {
        Self {
            within,
            degree: PCURVE_DEGREE,
            proofs: Proofs::Prove,
            start: None,
        }
    }

    /// This aim with the uv `at` of the curve's point at its parameter `t` known.
    #[must_use]
    pub const fn from_known(mut self, t: f64, at: Point2) -> Self {
        self.start = Some(PcurveStart { at: t, uv: at });
        self
    }

    /// This aim with its spans' gaps proved or deferred as `proofs` asks.
    #[must_use]
    pub const fn with_proofs(mut self, proofs: Proofs) -> Self {
        self.proofs = proofs;
        self
    }
}

/// A place on a face where an edge is known to run: the face's point at `uv` is the edge's at
/// `at`. A net continued past its face may pass the edge a second time, and the point nearest
/// the edge is then either of the two: the known place says which.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PcurveStart {
    /// The edge's parameter, in the interval fitted.
    pub at: f64,
    /// The face's uv there.
    pub uv: Point2,
}

/// A pcurve fitted within its aim ([`spline_pcurve`]).
#[derive(Debug, Clone, PartialEq)]
pub struct FittedPcurve {
    /// The pcurve: clamped, of the aim's degree, on the edge's interval, its interior knots
    /// simple but at the uv's kinks, where they are of multiplicity the degree.
    pub pcurve: Arc<NurbsCurve<2>>,
    /// Every span and its certified 3-D gap, in order.
    pub spans: Vec<SpanBound>,
    /// The largest of the spans' gaps: at most the aim.
    pub bound: f64,
    /// How many fits the search made.
    pub fits: usize,
    /// Whether some span's gap was not proved but stated from its samples, under
    /// [`Proofs::Defer`] (twice the largest distance seen at [`SEEN`] points, at most the
    /// aim) or [`Proofs::Sample`] (each span seen within half the aim: twice that, and the
    /// pin's trim samples). Its `bound` and that span's are then estimates, not bounds (the pin's sampled
    /// trim gap, `sampled_trim_raise_distance`); [`pcurve_edge_gap`] over the span proves
    /// them. Never set under [`Proofs::Prove`].
    ///
    /// [`pcurve_edge_gap`]: crate::pcurve_edge_gap
    pub deferred: bool,
}

impl FittedPcurve {
    /// The pcurve as a [`Curve2`].
    #[must_use]
    pub fn curve(&self) -> Curve2 {
        Curve2::Nurbs(Arc::clone(&self.pcurve))
    }
}

/// An edge's pcurve from [`fit_pcurve`].
#[derive(Debug, Clone, PartialEq)]
pub enum PcurveFit {
    /// The exact pcurve ([`pcurve_of`]).
    Exact(Curve2),
    /// A B-spline fitted within the aim.
    Fitted(FittedPcurve),
}

impl PcurveFit {
    /// The pcurve.
    #[must_use]
    pub fn curve(&self) -> Curve2 {
        match self {
            Self::Exact(c) => c.clone(),
            Self::Fitted(f) => f.curve(),
        }
    }
}

/// Why an edge has no fitted pcurve.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PcurveFitError {
    /// The interval is a single parameter or not finite.
    EmptyInterval {
        /// Its start.
        at: f64,
    },
    /// The aim's distance is not finite and above zero.
    Aim {
        /// The distance given.
        within: f64,
    },
    /// The curve meets the surface's axis (a pole, an apex) at `at`, inside the interval:
    /// the angle jumps there, so no one pcurve covers it. The caller splits the edge at
    /// `at`; each part ends on the axis, which the fit takes.
    CrossesPole {
        /// The curve's parameter at the axis.
        at: f64,
    },
    /// The lower end of the curve's certified distance from the surface reached the fit's cutoff, a
    /// millionth of the aim under it, or came within its search's width of it, another millionth.
    /// So the curve is off past the aim, or at it to two millionths: a distance that near under the
    /// aim is refused by convention, not because no pcurve could be proved within it.
    OffSurface {
        /// The distance's bracket.
        bracket: Bracket,
    },
    /// Whether the curve is off the surface is not decided at the fit's cutoff, a millionth of the
    /// aim under it: the search for its distance came no nearer than `bracket`, which holds the
    /// cutoff, not always the aim itself, and is no wider than an eighth of it (a net's points are
    /// read to their nearest point searches' own resolution, row PF8341). No fit was found within
    /// the aim, and none is shown not to be: not an answer that the curve is off the surface. A
    /// caller that may take a larger aim takes it from the bracket's upper end.
    AtAim {
        /// The distance's bracket.
        bracket: Bracket,
    },
    /// The face is a procedural surface whose net is not certified within less than the aim
    /// of it ([`Procedural::proof`](crate::Procedural::proof)), or whose whole-surface gap
    /// is not built ([`GapError::Procedural`]).
    ProceduralFace,
    /// On a NURBS face, the uv of the curve's nearest point jumps at `at`: the curve crosses
    /// the face's seam (where a closed face's uv meets itself) or a degenerate edge there,
    /// or its nearest point moves to another sheet. The caller splits the edge at `at`. Followed
    /// from a known place ([`PcurveAim::start`]): no foot is proved on that place's part.
    Jumps {
        /// The curve's parameter at the jump, to the walk's last halving.
        at: f64,
    },
    /// A search inside the fit (a NURBS face's nearest point, its gap) failed: the
    /// kernel's own fault.
    Defect {
        /// What failed.
        reason: &'static str,
    },
    /// The walk along the curve gave no angle to lift it by: no line through it is within a
    /// quarter period of it, however short the piece. A finite walk always has one.
    WideBand,
    /// The curve ends on the surface's axis at `at` along it, so the angle there has no
    /// limit.
    PoleTangent {
        /// The curve's parameter at the end.
        at: f64,
    },
    /// The curve, or the uv it lifts to, is not finite at `at`.
    NotFinite {
        /// The curve's parameter.
        at: f64,
    },
    /// The fit's own cause ([`fit_within_by`]).
    Fit(FitError),
    /// The search stopped (`ended`) before every span came within the aim; `fit` is the last
    /// fit made, its spans' gaps certified.
    Missed {
        /// Why the search stopped.
        ended: Ended,
        /// The last fit made.
        fit: Box<FittedPcurve>,
    },
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped it.
    Stopped,
}

impl PcurveFitError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::EmptyInterval { .. }
            | Self::Aim { .. }
            | Self::CrossesPole { .. }
            | Self::Jumps { .. }
            | Self::OffSurface { .. }
            | Self::NotFinite { .. } => ErrorKind::Refused,
            Self::ProceduralFace
            | Self::WideBand
            | Self::PoleTangent { .. }
            | Self::AtAim { .. }
            | Self::Missed { .. } => ErrorKind::Unsupported,
            Self::Fit(e) => e.kind(),
            Self::Defect { .. } => ErrorKind::Defect,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::EmptyInterval { .. } => "fit_pcurve_interval_empty",
            Self::Aim { .. } => "fit_pcurve_bad_aim",
            Self::CrossesPole { .. } => "fit_pcurve_crosses_pole",
            Self::OffSurface { .. } => "fit_pcurve_off_surface",
            Self::AtAim { .. } => "fit_pcurve_at_aim",
            Self::ProceduralFace => "fit_pcurve_procedural_face",
            Self::Jumps { .. } => "fit_pcurve_jumps",
            Self::Defect { .. } => "fit_pcurve_defect",
            Self::WideBand => "fit_pcurve_wide_band",
            Self::PoleTangent { .. } => "fit_pcurve_pole_tangent",
            Self::NotFinite { .. } => "fit_pcurve_not_finite",
            Self::Fit(e) => e.name(),
            Self::Missed { .. } => "fit_pcurve_missed",
            Self::Exhausted(_) => "fit_pcurve_exhausted",
            Self::Stopped => "fit_pcurve_stopped",
        }
    }
}

impl core::fmt::Display for PcurveFitError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::EmptyInterval { at } => write!(f, "pcurve interval at {at} is empty"),
            Self::Aim { within } => write!(f, "pcurve aim {within} is not a positive distance"),
            Self::CrossesPole { at } => write!(f, "curve crosses the surface's axis at {at}"),
            Self::OffSurface { bracket } => write!(
                f,
                "curve is at least {} mm from the surface, which reaches the fit's cutoff within its \
                 search width",
                bracket.lower()
            ),
            Self::AtAim { bracket } => write!(
                f,
                "curve is {} to {} mm from the surface: the fit could not decide at its working \
                 threshold",
                bracket.lower(),
                bracket.upper()
            ),
            Self::ProceduralFace => {
                f.write_str("procedural face whose net is not fitted within the aim")
            }
            Self::Jumps { at } => write!(f, "curve's uv on the NURBS face jumps at {at}"),
            Self::Defect { reason } => write!(f, "pcurve fit failed inside: {reason}"),
            Self::WideBand => f.write_str("curve's angle has no line near it"),
            Self::PoleTangent { at } => write!(f, "curve leaves the axis along it at {at}"),
            Self::NotFinite { at } => write!(f, "curve or its uv is not finite at {at}"),
            Self::Fit(e) => write!(f, "pcurve fit: {e}"),
            Self::Missed { ended, fit } => write!(
                f,
                "pcurve fit stopped ({ended}) at a gap of {} mm",
                fit.bound
            ),
            Self::Exhausted(_) => {
                f.write_str("the work limit was reached while fitting the edge's curve on the face")
            }
            Self::Stopped => f.write_str("pcurve fit was stopped"),
        }
    }
}

impl std::error::Error for PcurveFitError {}

impl From<FitError> for PcurveFitError {
    fn from(e: FitError) -> Self {
        match e {
            FitError::Exhausted(x) => Self::Exhausted(x),
            FitError::Stopped(_) => Self::Stopped,
            e => Self::Fit(e),
        }
    }
}

impl From<SurfaceError> for PcurveFitError {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Exhausted(x) => Self::Exhausted(x),
            SurfaceError::Stopped => Self::Stopped,
            SurfaceError::Defect { reason } => Self::Defect { reason },
            // The inversion returns no other cause.
            _ => Self::Defect {
                reason: "a NURBS face's nearest point failed",
            },
        }
    }
}

impl From<GapError> for PcurveFitError {
    fn from(e: GapError) -> Self {
        match e {
            GapError::Undecided {
                why: Short::Exhausted(x),
                ..
            } => Self::Exhausted(x),
            GapError::Undecided {
                why: Short::Stopped,
                ..
            } => Self::Stopped,
            GapError::Undecided {
                why: Short::Defect(reason),
                ..
            } => Self::Defect { reason },
            GapError::Procedural => Self::ProceduralFace,
            GapError::BadAim { value } => Self::Aim { within: value },
            // Precision is a span's floor, taken where the gap is read; the rest is the
            // range's or the geometry's overflow.
            GapError::Undecided { .. } | GapError::NotFinite => Self::NotFinite { at: f64::NAN },
        }
    }
}

/// The pcurve of `curve` over `over` on `surface`: [`pcurve_of`]'s exact pcurve where it
/// has one (within `res`), and otherwise [`spline_pcurve`]'s fit within `aim`.
///
/// # Errors
///
/// [`PcurveFitError::EmptyInterval`] and [`PcurveFitError::CrossesPole`] as [`pcurve_of`]
/// refuses them; otherwise those of [`spline_pcurve`].
pub fn fit_pcurve(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    aim: PcurveAim,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PcurveFit, PcurveFitError> {
    match pcurve_of(curve, surface, over, res) {
        Ok(exact) => Ok(PcurveFit::Exact(exact)),
        Err(PcurveError::EmptyInterval { at }) => Err(PcurveFitError::EmptyInterval { at }),
        Err(PcurveError::CrossesPole { at }) => Err(PcurveFitError::CrossesPole { at }),
        // Off the surface by more than `res` but perhaps within the aim, a pair with no
        // closed form, a closed form that misses, a chart check undecided: fit.
        Err(_) => {
            spline_pcurve(curve, surface, over, aim, res, budget, stop).map(PcurveFit::Fitted)
        }
    }
}

/// A B-spline pcurve of `curve` over `over` on `surface`, its image within `aim.within` of
/// the curve at every parameter, certified span by span by [`pcurve_edge_gap`] (the module
/// docs). `res` is the distance within which the curve meets the surface's axis.
///
/// The budget is charged one unit for each sample of the source and each point the gap
/// evaluates.
///
/// # Errors
///
/// [`PcurveFitError::EmptyInterval`], [`PcurveFitError::Aim`] for the request;
/// [`PcurveFitError::ProceduralFace`]; [`PcurveFitError::OffSurface`] for a curve farther than
/// the aim from the surface, [`PcurveFitError::AtAim`] for one whose distance is not told from
/// the aim; [`PcurveFitError::CrossesPole`], [`PcurveFitError::WideBand`],
/// [`PcurveFitError::PoleTangent`], [`PcurveFitError::NotFinite`], [`PcurveFitError::Jumps`]
/// for the uv source;
/// [`PcurveFitError::Missed`] when the search stops short of the aim;
/// [`PcurveFitError::Fit`] for the fit's own causes; [`PcurveFitError::Defect`] where a
/// search inside fails; [`PcurveFitError::Exhausted`] and [`PcurveFitError::Stopped`].
///
/// [`pcurve_edge_gap`]: crate::pcurve_edge_gap
pub fn spline_pcurve(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    aim: PcurveAim,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<FittedPcurve, PcurveFitError> {
    let (lo, hi) = (over.min(), over.max());
    if !(lo.is_finite() && hi.is_finite() && lo < hi) {
        return Err(PcurveFitError::EmptyInterval { at: lo });
    }
    let within = aim.within;
    if !(within.is_finite() && within > 0.0) {
        return Err(PcurveFitError::Aim { within });
    }
    // A blend's surface is exactly its net ([`Procedural::exact_net`](crate::Procedural::exact_net)):
    // the same points at the same uv, so its pcurve is the one fitted on that NURBS surface,
    // as the pin fits one on its blend's B-spline skin. Any other procedural surface keeps
    // its own points and takes its uv from its net (the module docs), where the net is
    // certified within less than the aim of it: decided here, before any work.
    let as_net;
    let (surface, net) = match surface {
        Surface::Procedural(p) => match p.exact_shared_net() {
            Some(n) => {
                as_net = Surface::Nurbs(Arc::clone(n));
                (&as_net, None)
            }
            None => match p.proof() {
                NetProof::Certified { bound } if bound < within => (surface, Some(p.net())),
                _ => return Err(PcurveFitError::ProceduralFace),
            },
        },
        s => (s, None),
    };
    // A curve seen off the surface past the aim (or where its nearest point is not found)
    // is asked at once whether it is off past the aim, before any fit is made.
    let off = seen_off(curve, surface, over, within, budget, stop);
    if off.is_none() {
        off_surface(curve, over, surface, within, budget, stop)?;
    }
    let tol = res.approx().mm();
    let fit_aim = FitAim {
        within,
        degree: aim.degree,
        start: None,
        end: None,
    };
    let mut gap = EdgeGap {
        surface,
        curve,
        width: straddle(off, within),
        over,
        asked: false,
        last: f64::INFINITY,
        previous: None,
        // Sample takes the fit on its samples and states twice the largest distance seen
        // ([`sampled_stated`], the pin's `sampled_trim_raise_distance`, which raises the
        // edge's tolerance to `2 s`). No image is nearer the curve than the surface is, so a
        // curve seen off the surface by more than half the aim states past it whatever the
        // fit: a raise a Boolean refuses (D10). Such a curve is proved as under Prove (row
        // PF5147, as PF5119 proves a span seen within the aim but `2 s` past it), decided
        // here from the curve's samples, before any fit is made.
        poles: match surface {
            Surface::Nurbs(n) => PastPole::of(surface, n.domain(), curve, over, within),
            _ => Vec::new(),
        },
        proving: if aim.proofs.samples() && !off.is_some_and(|d| 2.0 * d > within) {
            Proving::None
        } else if aim.proofs.samples() {
            Proving::Every
        } else if aim.proofs.defers() {
            Proving::NearAim
        } else {
            Proving::Every
        },
        priorities: None,
        deferred: false,
        bend: Bend::of(curve, surface, over),
    };
    let kinks = curve_kinks(curve, over, aim.degree, within);
    let knots = curve_joints(curve, over, aim.degree);
    let net = match surface {
        Surface::Nurbs(n) => Some(&**n),
        _ => net,
    };
    let fitted = match (net, surface.chart()) {
        (_, Some(chart)) => {
            let source =
                UvSource::new(curve, surface, chart, over, (tol, res.zone().mm(), within))?;
            // The pole stretches are fitted on their own (`u` held exactly: the fit's gap is
            // in 3-D, where `u` near the pole costs next to nothing, so one fit across would
            // let it wander).
            let held: Vec<Kink> = source
                .stretch
                .iter()
                .flatten()
                .filter(|&&at| lo < at && at < hi)
                .map(|&at| Kink {
                    at,
                    corner: true,
                    along: source.joint(surface, at),
                    turns: false,
                })
                .collect();
            let cut = !held.is_empty();
            let may = cut || !kinks.is_empty();
            // Held to the meridian at the stretch's end, the piece past it turns on to the curve's
            // own direction. It is given room for that: cut at the curve's corners alone, not at a
            // knot the curve runs smoothly over, which can stand a few aims past the stretch. Each
            // such cut is also a joint of two fits, a corner however small.
            let room = held.iter().any(|k| k.along.is_some());
            let kinks = kinks.into_iter().filter(move |k| k.corner || !room);
            let all = || Ok(kinks.chain(held).collect());
            let joints = || knots.clone();
            fit_by_pieces(
                &source,
                (may, cut),
                (all, &joints),
                &fit_aim,
                &mut gap,
                budget,
                stop,
            )?
        }
        (Some(n), None) => {
            // A foot within the aim of the curve is one the fit may run through (row SD157).
            let near = tol.max(within * (1.0 - AT_AIM));
            let source = InverseSource::new(
                curve,
                surface,
                n,
                (over, aim.start),
                (tol, near),
                budget,
                stop,
            )?;
            // A trim is certified smooth over its whole length or not at all (`certify_image`), so
            // where it passes a pole every joint is held to its direction, not those beside it alone.
            let hold = !gap.poles.is_empty();
            let lines = InverseSource::lines(n, &source.period, aim.degree);
            let may = !kinks.is_empty() || lines.iter().any(|l| !l.is_empty());
            let all = || {
                let mut all = kinks;
                let own = all.len();
                all.extend(source.kinks(n, &lines, true)?);
                source.turning(n, &lines, (&mut all, own), aim.within)?;
                if hold {
                    for k in &mut all {
                        k.along = source.along(k.at)?;
                    }
                }
                Ok(all)
            };
            // A crossing whose point is not found costs only spans: the edge's own knots stand.
            let joints = || {
                let lines = InverseSource::joint_lines(n, aim.degree);
                let crossed = source.kinks(n, &lines, false).unwrap_or_default();
                let crossed = crossed.iter().map(|k| Joint { at: k.at, times: 1 });
                knots.iter().copied().chain(crossed).collect()
            };
            let fitted = fit_by_pieces(
                &source,
                (may, false),
                (all, &joints),
                &fit_aim,
                &mut gap,
                budget,
                stop,
            );
            // The inversions' work, charged once the fit is made (its samples cannot
            // charge the caller's budget as they go).
            let (fault, used) = source.finish();
            if let Some(e) = fault {
                budget.record(used);
                return Err(e);
            }
            budget.charge(used).map_err(PcurveFitError::Exhausted)?;
            fitted?
        }
        (None, None) => return Err(PcurveFitError::ProceduralFace),
    };
    let fit = FittedPcurve {
        pcurve: Arc::new(fitted.curve),
        spans: fitted.spans,
        bound: fitted.bound,
        fits: fitted.fits,
        deferred: gap.deferred,
    };
    let fit = if gap.proving == Proving::None && gap.deferred {
        sampled_stated(fit, surface, curve, over)
    } else {
        fit
    };
    if fitted.ended == Ended::Within {
        return Ok(fit);
    }
    // A search that ends short on a curve off the surface past the aim is refused for that
    // (unless the search has asked already, and found it not off).
    if !gap.asked {
        off_surface(curve, over, surface, within, budget, stop)?;
    }
    Err(PcurveFitError::Missed {
        ended: fitted.ended,
        fit: Box::new(fit),
    })
}

/// A fit made under [`Proofs::Sample`] some span of which was taken on its samples, each such
/// span stating twice the distance seen on it, with what the pin's trim with "Certify
/// geometry" off leaves on the use (`sampled_trim_raise_distance`): twice the largest distance
/// seen, `2 s`, `s` also taken at the pin's own samples of the trim ([`pcurve_trim_seen_gap`],
/// what the check's sampled arm of `PcurveEdgeGap` sees, so the fit and the check take one
/// `s`). MEASURED, not a bound: the fit is [`FittedPcurve::deferred`]. Where the trim's
/// samples see nothing finite the spans' own stand.
///
/// [`pcurve_trim_seen_gap`]: crate::pcurve_trim_seen_gap
fn sampled_stated(
    mut fit: FittedPcurve,
    surface: &Surface,
    curve: &Curve,
    over: Extent1d,
) -> FittedPcurve {
    let trim = crate::pcurve_trim_seen_gap(surface, &fit.curve(), curve, &over)
        .map_or(0.0, scx_num::units::Length::mm);
    fit.bound = fit.bound.max(2.0 * trim);
    fit
}

/// Kinks closer than this part of the interval to each other or to its ends are taken as one
/// (the nearer end, or the first): a piece needs room for its samples, and a kink that close
/// to a piece's end costs its fit next to nothing.
const KINK_ROOM: f64 = 1e-6;

/// The part of the aim under which a corner is at the end it stands by (PF9122): 1.2e-9 for the
/// usual aim of 5e-6, where the feet of the two ends still give the short piece between them its
/// direction.
const CORNER_SHARE: f64 = 1.0 / 4096.0;

/// The least turn of a corner nearer its neighbour than [`KINK_ROOM`] that the fit is cut at all the
/// same ([`Kink::turns`]): how far the image of the straight uv across it bows off the line between
/// its ends, as a part of its half length.
const TURNS: f64 = 1e-2;

/// The least distance between two points, as a part of their size, over which their rounding leaves
/// a direction to a tenth of [`TURNS`].
const DIRECTED: f64 = 8192.0 * f64::EPSILON;

/// The parameters a fit may be cut at and the edge's ends, in order, each once, with the edge's
/// points at those asked for ([`InverseSource::beside`]).
struct Stops {
    at: Vec<f64>,
    points: BTreeMap<usize, Point3>,
}

impl Stops {
    fn of(at: impl Iterator<Item = f64>) -> Self {
        let mut at: Vec<f64> = at.collect();
        at.sort_by(f64::total_cmp);
        at.dedup();
        Self {
            at,
            points: BTreeMap::new(),
        }
    }
}

/// A parameter at which a fit is cut ([`fit_by_pieces`]): where the uv is less smooth than a
/// fit of degree `p` (`C^(p-1)`), and whether it is a corner there, one the fit must cut at
/// where one search has not room to halve to every kink: a curve's knot
/// whose first derivative jumps by more than the aim over the shorter of its two knot spans
/// ([`jump_past_aim`]), a face's line of a knot of multiplicity at least its degree, or a seam.
#[derive(Clone, Copy, Debug)]
struct Kink {
    at: f64,
    corner: bool,
    /// The uv direction the pieces on both sides are held to there, where they are to meet
    /// without a corner ([`UvSource::joint`], [`InverseSource::along`]).
    along: Option<[f64; 2]>,
    /// Whether the uv is seen to turn there ([`InverseSource::turning`]), asked of a corner within
    /// [`KINK_ROOM`] of an end or of another kink only. Such a corner is not dropped (PF9122): a fit
    /// across it is within the aim, but its image is bent there, where the edge is not. A line of
    /// a face that is a corner by its knots alone (a NURBS ball's quadrant) turns nothing.
    turns: bool,
}

/// The parameters inside `over` at which the curve is less smooth than a fit of degree `p`
/// (`C^(p-1)`): a NURBS curve's knots of multiplicity `m` on degree `q` with `q - m < p - 1`;
/// each a corner where [`jump_past_aim`] for `within`.
fn curve_kinks(curve: &Curve, over: Extent1d, p: usize, within: f64) -> Vec<Kink> {
    let Curve::Nurbs(n) = curve else {
        return Vec::new();
    };
    let (lo, hi) = (over.min(), over.max());
    let kv = n.knot_vector();
    let mut distinct: Vec<f64> = n.knots().to_vec();
    distinct.dedup();
    let mut out: Vec<Kink> = Vec::new();
    for w in distinct.windows(3) {
        let &[before, k, after] = w else {
            continue;
        };
        if lo < k && k < hi && n.degree() + 1 < kv.multiplicity(k) + p {
            out.push(Kink {
                at: k,
                corner: jump_past_aim(n, k, (k - before).min(after - k), within),
                along: None,
                turns: false,
            });
        }
    }
    out
}

/// The knots of a NURBS curve strictly inside `over`, in increasing order, as the joints of a fit
/// of degree `p`: one of multiplicity `m` on degree `q` leaves the curve `C^(q-m)`, which a fit
/// follows with its own knot `p - (q - m)` times; never more than `p - 1`, for a fit has no
/// corner but where it is cut in pieces ([`Kink`]).
fn curve_joints(curve: &Curve, over: Extent1d, p: usize) -> Vec<Joint> {
    let Curve::Nurbs(n) = curve else {
        return Vec::new();
    };
    let times = |m: usize| {
        (p + m)
            .saturating_sub(n.degree())
            .min(p.saturating_sub(1))
            .max(1)
    };
    n.knot_vector()
        .breakpoints()
        .filter(|&(at, _)| over.min() < at && at < over.max())
        .map(|(at, m)| Joint {
            at,
            times: times(m),
        })
        .collect()
}

/// Whether the curve's first derivative jumps at the knot `k` by more than `within` over `h`
/// (the shorter of its two knot spans), or cannot be read there: a fit `C1` across `k` that
/// stays within `within` over the spans either side has a derivative within about `within /
/// h` of both one-sided ones, so a larger jump is one the search can only meet by halving
/// towards `k` (row PF3096's rational edge, whose Mobius weights change the speed by 1.7 at
/// every joint, jumps of the curve's whole speed); a smaller one it may span (a traced
/// section's Hermite pieces, which turn about 5e-4 at a joint and are spanned many at a
/// time). Decided from the curve before any fit, in the edge's own length units.
fn jump_past_aim(n: &NurbsCurve<3>, k: f64, h: f64, within: f64) -> bool {
    let (Ok((_, [below])), Ok((_, [above]))) = (
        n.jet::<1>(k, Approach::Below),
        n.jet::<1>(k, Approach::Above),
    ) else {
        return true;
    };
    let jump = below
        .iter()
        .zip(&above)
        .map(|(x, y)| (x - y) * (x - y))
        .sum::<f64>()
        .sqrt();
    // A NaN reads as a jump.
    let reach = jump * h;
    reach.is_nan() || reach > within
}

/// A source over one piece of its domain, between two kinks.
struct Piece<'s, S> {
    source: &'s S,
    over: Extent1d,
    breaks: Vec<f64>,
    /// The whole source's joints, in any order, and those of this piece once asked for.
    all: &'s dyn Fn() -> Vec<Joint>,
    joints: OnceCell<Vec<Joint>>,
}

impl<S: CurveFn<2>> CurveFn<2> for Piece<'_, S> {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 2] {
        self.source.eval(t)
    }

    fn joined(&self, a: f64, b: f64) -> scx_nurbs::fit::Joined {
        self.source.joined(a, b)
    }

    fn keeps_to(&self) -> [Option<Extent1d>; 2] {
        self.source.keeps_to()
    }

    fn weight(&self, t: f64) -> Option<f64> {
        self.source.weight(t)
    }

    /// Two within [`KINK_ROOM`] of each other are one, as unsmooth as the worse.
    fn joints(&self) -> &[Joint] {
        self.joints.get_or_init(|| {
            let whole = self.source.domain();
            let room = KINK_ROOM * (whole.max() - whole.min());
            let mut joints = (self.all)();
            joints.retain(|j| j.at - self.over.min() > room && self.over.max() - j.at > room);
            joints.sort_by(|x, y| x.at.total_cmp(&y.at));
            joints.dedup_by(|next, kept| {
                let one = next.at - kept.at <= room;
                if one {
                    kept.times = kept.times.max(next.times);
                }
                one
            });
            joints
        })
    }
}

/// [`fit_within_by`] of `source`, cut first at its kinks where it `may` have any. The whole
/// interval is fitted with one span first, and returned where that is within the aim (the
/// search's own first round), unless it must be `cut` (a pole stretch's end among the kinks,
/// [`UvSource`]). Otherwise the `kinks` are found, and each piece between two is
/// fitted on its own and the fits joined end to end, C0 at each kink (a knot of multiplicity `p`). A
/// fit `C^(p-1)` across a point where the uv is less smooth needs ever shorter spans about
/// it, each halving one more round of the whole search; between kinks the uv is smooth and
/// takes few. Both pieces at a kink hold the source's one point there, so the joined curve
/// is each piece's fit on its own interval and every span keeps its certificate.
///
/// Kinks within [`KINK_ROOM`] of the interval's width of an end or of the last one kept are
/// dropped, but for a corner that [`Kink::turns`]. Where a piece's end points differ (a source
/// whose point at a parameter is not the
/// same bits twice), the whole interval is fitted at once instead.
///
/// Where the pieces at every kink would need more control points than one search may have
/// ([`MAX_CONTROL_POINTS`], the pin's `most`), the fit is cut at the corners only ([`Kink`]:
/// where the derivative jumps past the aim), decided from the kinks before anything more is
/// fitted. Between corners one search runs over the other joints, as the whole interval's
/// did (a traced section's thousands of Hermite joints, which turn a little each and which
/// one search spans many at a time: one piece a joint would join to 12,000 to 38,000 control
/// points, row PF3096's review). Each piece's search is capped, not the joined curve: an edge
/// of more corners than the cap's spans (a rational spline of 1,728 cubic Bezier spans, each
/// joint a corner, row PF3096) takes one piece a span, as SMLib's trim takes one Bezier piece
/// a span of the edge, where one search over the whole interval would halve towards a knot
/// at every corner and stop at the cap; with no corner the whole interval is one search, as
/// before. The pieces are joined pairwise, neighbours first, so the join copies each control
/// point about `log2(pieces)` times, not once per piece.
fn fit_by_pieces<S: CurveFn<2>>(
    source: &S,
    (may, cut): (bool, bool),
    (kinks, joints): (
        impl FnOnce() -> Result<Vec<Kink>, PcurveFitError>,
        &dyn Fn() -> Vec<Joint>,
    ),
    aim: &FitAim<2>,
    gap: &mut EdgeGap<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<2>, PcurveFitError> {
    let piece = |over: Extent1d| Piece {
        source,
        over,
        breaks: source
            .breaks()
            .iter()
            .copied()
            .filter(|&t| over.min() < t && t < over.max())
            .collect(),
        all: joints,
        joints: OnceCell::new(),
    };
    let whole = piece(source.domain());
    if !may {
        return fit_within_by(&whole, aim, gap, budget, stop);
    }
    // The whole interval's first round, one span: where it is within the aim the search
    // would end there too, so no kink is looked for. Not where the pieces must be fitted
    // apart (`cut`: a pole stretch).
    if !cut {
        let one = fit_within_most_by(source, aim, aim.degree + 1, gap, budget, stop)?;
        if one.ended == Ended::Within {
            return Ok(one);
        }
    }
    let mut kinks = kinks()?;
    let over = source.domain();
    let (lo, hi) = (over.min(), over.max());
    let room = KINK_ROOM * (hi - lo);
    kinks.sort_by(|x, y| x.at.total_cmp(&y.at));
    // The pieces' ends at the kinks kept (every kink, or the corners only).
    // perf: two one-sided jets a kink to sort corners (about 6% on a past-cap fit of a few
    // corners, 145 to 149G on the net-pole plane test), and a fit of pieces between corners
    // where main ran one search (33.7G against 31.5G on the ball on a plane or a cone).
    let (curve, within) = (gap.curve, aim.within);
    let ends_at = |corners_only: bool| {
        let mut ends = vec![(lo, aim.start)];
        for k in kinks.iter().filter(|k| k.corner || !corners_only) {
            let clear = |e: f64| {
                (k.at - e).abs() > room
                    || k.turns && curve.point(k.at).distance(curve.point(e)) > CORNER_SHARE * within
            };
            if ends.last().is_some_and(|&(e, _)| k.at > e && clear(e)) && clear(hi) {
                // a line has no direction to hold
                ends.push((k.at, k.along.filter(|_| aim.degree > 1)));
            }
        }
        ends.push((hi, aim.end));
        ends
    };
    let mut ends = ends_at(false);
    if (ends.len() - 1) * (aim.degree + 1) > MAX_CONTROL_POINTS {
        ends = ends_at(true);
    }
    if ends.len() == 2 {
        return fit_within_by(&whole, aim, gap, budget, stop);
    }
    let mut fits: Vec<Fitted<2>> = Vec::with_capacity(ends.len() - 1);
    for w in ends.windows(2) {
        let &[(a, start), (b, end)] = w else {
            continue;
        };
        let Some(piece_over) = Extent1d::new(a, b) else {
            return Err(PcurveFitError::Defect {
                reason: "the kinks kept increase strictly",
            });
        };
        let aim = FitAim { start, end, ..*aim };
        fits.push(fit_within_by(&piece(piece_over), &aim, gap, budget, stop)?);
    }
    // Neighbours joined pairwise, round after round, until one curve is left.
    while fits.len() > 1 {
        let mut next = Vec::with_capacity(fits.len().div_ceil(2));
        let mut rest = fits.into_iter();
        while let Some(first) = rest.next() {
            let Some(second) = rest.next() else {
                next.push(first);
                break;
            };
            let Some(both) = joined(first, second) else {
                return fit_within_by(&whole, aim, gap, budget, stop);
            };
            next.push(both);
        }
        fits = next;
    }
    fits.pop().ok_or(PcurveFitError::Defect {
        reason: "an interval has at least one piece",
    })
}

/// The fit of two neighbouring pieces, `first` then `second`, joined end to end (C0 at the
/// joint): `None` where their end points differ. It ends as the first piece that does not
/// end [`Ended::Within`] does, else as `second`.
fn joined(first: Fitted<2>, second: Fitted<2>) -> Option<Fitted<2>> {
    let curve = first.curve.joined(&second.curve, 0.0).ok()?;
    let ended = if first.ended == Ended::Within {
        second.ended
    } else {
        first.ended
    };
    let mut spans = first.spans;
    spans.extend(second.spans);
    Some(Fitted {
        curve,
        spans,
        bound: first.bound.max(second.bound),
        fits: first.fits + second.fits,
        start: None,
        end: None,
        ended,
        deferred: first.deferred.or(second.deferred),
    })
}

/// The points along the curve at which it is first looked at against the surface.
const SEEN_OFF: u32 = 64;

/// The part of the aim within which a curve's distance from the surface is the aim.
const AT_AIM: f64 = 1e-6;

/// The width at which a span's bracket that straddles the aim ends, for a curve seen at most
/// `off` from the surface: [`CLOSE`] of the aim, or of what the surface leaves of it where that
/// is less than [`CLOSE`] of it. No halving takes a span's image nearer the curve than the
/// surface is, so a bracket wider than that room straddles at every length.
fn straddle(off: Option<f64>, within: f64) -> f64 {
    let room = off.map_or(within, |d| within - d);
    let of = if room < CLOSE * within {
        room.max(AT_AIM * within)
    } else {
        within
    };
    CLOSE * of
}

/// How far the curve is seen off the surface at [`SEEN_OFF`] points over `over`; `None` by
/// `within` ([`AT_AIM`]), or where a point's nearest one on the surface is not found: either way
/// the certified gap is asked at once ([`off_surface`]). Proving a long curve on the surface
/// costs about as much as a fit's last round, so a curve seen on it is proved only if its
/// search ends short.
///
/// On a NURBS or procedural face each point after the first is first tried by Newton from the
/// last one's foot ([`Surface::foot_along`]): a point of the face within `within` answers "not
/// off" for the nearest one too, so only a point it does not settle runs the global search.
fn seen_off(
    curve: &Curve,
    surface: &Surface,
    over: Extent1d,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<f64> {
    let within = within * (1.0 - AT_AIM);
    let mut most = 0.0_f64;
    let mut last: Option<Point2> = None;
    for i in 0..=SEEN_OFF {
        let s = f64::from(i) / f64::from(SEEN_OFF);
        let p = curve.point(over.min() * (1.0 - s) + over.max() * s);
        let Ok(at) = surface.foot_along(p, last, within, budget, stop) else {
            return None;
        };
        last = Some(at);
        let d = (surface.point(at) - p).length();
        if d > within {
            return None;
        }
        most = most.max(d);
    }
    Some(most)
}

/// [`PcurveFitError::OffSurface`] for a curve off the surface over `over` by the cutoff or more, or
/// by it to the search's width: the cutoff is `within` less [`AT_AIM`] of it, the width [`AT_AIM`]
/// of that. No pcurve's image is nearer the curve than the surface is.
/// [`PcurveFitError::AtAim`] where the search ends at its own resolution with the cutoff still in
/// its bracket, no wider than [`CLOSE`] of it; `Ok` otherwise (on it, or undecided at a wider
/// rounding).
fn off_surface(
    curve: &Curve,
    over: Extent1d,
    surface: &Surface,
    within: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PcurveFitError> {
    let within = within * (1.0 - AT_AIM);
    let aim = Aim::Decide {
        allowance: within,
        width: within * AT_AIM,
    };
    match curve_surface_gap(curve, &over, surface, aim, budget, stop) {
        Ok(bracket) if bracket.exceeds(within) != Some(false) => {
            Err(PcurveFitError::OffSurface { bracket })
        }
        // The cutoff is within what the surface's points are read to (a net's, by their nearest point
        // searches, row PF8341): a fit has next to no room under it, and would be halved to its
        // cap, but the curve is not shown to be off past it.
        Err(GapError::Undecided {
            why: Short::Precision,
            reached,
        }) if reached.exceeds(within).is_none() && reached.width() <= CLOSE * within => {
            Err(PcurveFitError::AtAim { bracket: reached })
        }
        Ok(_)
        | Err(GapError::Undecided {
            why: Short::Precision,
            ..
        }) => Ok(()),
        Err(e) => Err(e.into()),
    }
}

/// The uv a fit follows: the curve through the chart ([`OnChart`]), the angle at an end on
/// the axis taken as its limit there.
struct UvSource {
    /// The pieces the chart's lift is made over, end to end in order ([`lifts`]): one, but
    /// for a curve whose angle wanders half a period or more.
    on_chart: Vec<OnChart>,
    over: Extent1d,
    breaks: Vec<f64>,
    /// The lifted uv at the start and at the end where that end is on the axis: the angle's
    /// limit there and the other coordinate's own value (the chart's lift of an axis point
    /// is not finite).
    limits: [Option<Point2>; 2],
    /// Where an end on the axis holds its `u` (its limit's) from: the far end of its pole
    /// stretch, at the start and at the end ([`pole_stretch`]).
    stretch: [Option<f64>; 2],
    /// On each pole stretch, the meridian its `u` holds ([`Meridian`]).
    meridian: [Option<Meridian>; 2],
    /// On a cone, the curve and the cone's axes, radius and slope: its chart's `v` is a
    /// point's height, which off the cone is not its foot's ([`ConeFoot`]).
    cone: Option<ConeFoot>,
}

/// The foot on a cone of a point off it, for [`UvSource`]: in the half plane of the axis
/// through the point, at `(rho, v)`, the nearest point of the line `r + k v` is at
/// `(v + k (rho - r)) / (1 + k^2)`; the angle is the chart's. The chart's own `v`, the
/// point's height, puts the uv's image off by the point's distance over `cos(half_angle)`
/// (the pin drops an edge onto its face by the nearest point, SMLib's trims).
struct ConeFoot {
    curve: Curve,
    axes: Axes,
    radius: f64,
    slope: f64,
}

impl ConeFoot {
    /// The foot's `v` of the curve's point at `t`, whose height is `v`.
    fn v<T: Trig>(&self, t: T, v: T) -> T {
        let q = self.curve.point_over(t);
        let l = T::lift;
        let (o, x, y) = (self.axes.o, self.axes.x, self.axes.y);
        let d = [q.x - l(o.x), q.y - l(o.y), q.z - l(o.z)];
        let along = |a: Vec3| d[0] * l(a.x) + d[1] * l(a.y) + d[2] * l(a.z);
        let (px, py) = (along(x), along(y));
        let rho = (px * px + py * py).sqrt();
        let k = self.slope;
        (v + l(k) * (rho - l(self.radius))) / l(1.0 + k * k)
    }
}

/// The meridian a pole stretch holds its `u` on, for [`UvSource`]: its radial direction
/// `(dx, dy)` in the chart's axes and its pole's `v`. A curve's point `rho` off the axis at
/// the angle `phi` from the meridian is taken to the meridian's point `rho cos(phi)` off it
/// (its foot in the meridian's half plane, the nearest point there): its chart `v`, by the
/// pole's side, scaled by `cos(phi)`, as `v` runs with the distance from the axis near a
/// pole. The lift then stands `rho sin(phi)` off the curve's point, under the distance the
/// curve passes the pole at (the chord, `2 rho sin(phi / 2)`, at the curve's own `v`, is up
/// to `sqrt(2)` times that).
struct Meridian {
    curve: Curve,
    axes: Axes,
    along: (f64, f64),
    pole_v: f64,
    /// For an end on the axis within the curve's tolerance ([`UvSource`]): the end and the
    /// stretch's far end, and the held `v`'s offset from the pole's at the end, taken off in
    /// full at the end and in none at the far end, linearly in the curve's parameter. The end
    /// then lifts to the pole, where its vertex is, and the use is written with no end moved
    /// (a move there widens the use's bound by the coarse box of its spans, past what the
    /// pole stretch covers in the body's check: PF3997 review 2).
    fade: Option<Fade>,
}

/// The fade of a [`Meridian`] at an end within the curve's tolerance of the axis.
#[derive(Clone, Copy)]
struct Fade {
    end: f64,
    far: f64,
    by: f64,
}

impl Meridian {
    /// The held `v` of the curve's point at `t`, whose chart `v` is `v`.
    fn v<T: Trig>(&self, t: T, v: T) -> T {
        let q = self.curve.point_over(t);
        let l = T::lift;
        let (o, x, y) = (self.axes.o, self.axes.x, self.axes.y);
        let d = [q.x - l(o.x), q.y - l(o.y), q.z - l(o.z)];
        let on = |a: Vec3| d[0] * l(a.x) + d[1] * l(a.y) + d[2] * l(a.z);
        let (px, py) = (on(x), on(y));
        let a = px * l(self.along.0) + py * l(self.along.1);
        // On the axis the point is the pole: `cos` taken as 0 there.
        let rho = (px * px + py * py + l(f64::MIN_POSITIVE)).sqrt();
        let cos = (a / rho).clip(0.0, 1.0);
        let on = l(self.pole_v) + (v - l(self.pole_v)) * cos;
        match self.fade {
            Some(f) => {
                let share = ((l(f.far) - t) / l(f.far - f.end)).clip(0.0, 1.0);
                on - l(f.by) * share
            }
            None => on,
        }
    }
}

impl UvSource {
    fn new(
        curve: &Curve,
        surface: &Surface,
        chart: Chart,
        over: Extent1d,
        (tol, zone, within): (f64, f64, f64),
    ) -> Result<Self, PcurveFitError> {
        let axes = Axes::new(chart.frame(), chart.sense());
        let off_axis = |t: f64| {
            let (x, y, _) = axes.local(curve.point(t));
            fmath::hypot(x, y)
        };
        let (lo, hi) = (over.min(), over.max());
        let ts: [f64; DENSE] = core::array::from_fn(|i| match i {
            0 => lo,
            i if i == DENSE - 1 => hi,
            i => lo + (hi - lo) * (i as f64 / (DENSE - 1) as f64),
        });
        let points = ts.map(|t| curve.point(t));
        if let Some((&t, _)) = ts
            .iter()
            .zip(&points)
            .find(|(_, p)| !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()))
        {
            return Err(PcurveFitError::NotFinite { at: t });
        }
        let axis = !matches!(surface, Surface::Plane(_) | Surface::Cylinder(_));
        if axis && let Some(at) = axis_crossing(&ts, &points, &axes, off_axis, tol) {
            return Err(PcurveFitError::CrossesPole { at });
        }
        let periods = chart.periods();
        let windows = [surface.domain().u, surface.domain().v];
        // The pole stretches (PF3997): at an end on the axis, the piece of the curve within
        // `hold` of the axis keeps one `u`, the chart's at the stretch's far end, so the
        // pcurve reaches the pole along one meridian (the body's check holds every point of
        // a use within its reach of the pole to the end's `u`, `pole_check`). The chart's
        // own angle turns there by up to a quarter turn: a curve passing the axis `m` off
        // swings through `asin(m / rho)`, one through it with geodesic curvature `k` by
        // `k rho / 2`. Holding `u` moves the lift of a point `rho` off the axis by at most
        // the chord `2 rho sin(du / 2)`: under `sqrt(2) m` for the pass, `k rho^2 / 2` for
        // the curvature, within the aim; the fit's span certificate proves the gap as
        // everywhere else. `hold` covers the use's reach in that check: its bound (at most
        // the aim) and the edge's accuracy (under the aim), from a lift standing up to its
        // bound off the curve.
        let hold = HOLD * within;
        // An end is on the axis where the check would read it at the pole: within `hold`.
        let mut on_axis = [axis && off_axis(lo) <= hold, axis && off_axis(hi) <= hold];
        let poles = surface.pole_lines();
        // Each stretch's meridian: through its far end's point, about the pole its end is at.
        // An end within `tol` of the axis is the pole's: held on the meridian and faded to
        // the pole's `v` there (`Fade`).
        let meridian_of = |s: Option<f64>, end: f64| {
            let s = s?;
            let (x, y, _) = axes.local(curve.point(s));
            let r = fmath::hypot(x, y);
            let at = curve.point(end);
            let pole = poles
                .iter()
                .flatten()
                .min_by(|p, q| p.point.distance(at).total_cmp(&q.point.distance(at)))?;
            let mut m = (r > 0.0).then(|| Meridian {
                curve: curve.clone(),
                axes,
                along: (x / r, y / r),
                pole_v: pole.v,
                fade: None,
            })?;
            if off_axis(end) > tol {
                return Some(m);
            }
            // Within the tolerance the end is at the pole (its vertex is the pole's): held on
            // the meridian and faded to the pole's `v` at the end (`Fade`). A curve passing
            // the axis `m` off by a straight stretch, its points `x` along from the end, the
            // stretch `L` long, then lifts `m (1 - x / L)` off its points, at most `m` (the
            // meridian's foot leaves `m (L - x) / D` across it, the fade `m^2 (L - x) / (L D)`
            // along it, `D = hypot(m, L)`). An end whose chart `v` is the pole's already is
            // left as it was: no fade, no meridian; so is one at any other surface's pole (a
            // cone's apex: its `v` runs along the generator, not with the distance from the
            // axis as a ball's does near its pole, and the fade is a ball's).
            let v_end = chart.inverse(at).y;
            if !matches!(surface, Surface::Sphere(_)) || v_end == pole.v || !v_end.is_finite() {
                return None;
            }
            let by = m.v(end, v_end) - pole.v;
            m.fade = Some(Fade { end, far: s, by });
            Some(m)
        };
        let (stretch, meridian) = loop {
            let mut stretch = [
                on_axis[0].then(|| pole_stretch(&off_axis, &ts, hold, Approach::Above)),
                on_axis[1].then(|| pole_stretch(&off_axis, &ts, hold, Approach::Below)),
            ];
            // Both ends at the axis and the stretches meeting: one `u` throughout, the
            // chart's at the middle.
            if let [Some(s0), Some(s1)] = stretch
                && s0 >= s1
            {
                let m = 0.5 * (lo + hi);
                stretch = [Some(m), Some(m)];
            }
            let meridian = [(stretch[0], lo), (stretch[1], hi)].map(|(s, end)| meridian_of(s, end));
            // An end off the axis past `tol` (read on the axis only since PF3997) is held only
            // where the held source stays within the aim of the curve: a curve ending
            // `m` off the axis puts the held meridian's point up to `m sin(phi)` off its
            // own, which past the aim no fit can meet (the review's small circles ending
            // 1.2e-5 to 2.5e-5 off a pole, aim 1e-5: knots collapsing, no end). Such an end
            // keeps the chart's own `u`, as before PF3997; the check does not read it at the
            // pole unless the use's reach covers it, and a use that cannot hold `u` there
            // cannot be written either way. Decided from the curve before any fit (the
            // dense samples on the stretch and halvings into the end), not by a failed fit.
            // perf: at most 64 + 8 lifts per end held past `tol`.
            let fails = [(0, lo), (1, hi)].map(|(k, end)| {
                let (Some(Some(s)), true) = (stretch.get(k), off_axis(end) > tol) else {
                    return false;
                };
                // An end within [`CLOSE`] of the aim off the axis keeps the chart's `u`
                // too: the held meridian there leaves the fit no room, and a closed use
                // so held beside a pole (a weld's circle a coincidence off it, far frame)
                // was written but its face could not be integrated (`StepControl`).
                if off_axis(end) > (1.0 - CLOSE) * within {
                    return true;
                }
                let (from, to) = if k == 0 { (end, *s) } else { (*s, end) };
                let u = chart.inverse(curve.point(*s)).x;
                let m = meridian.get(k).and_then(Option::as_ref);
                let off = |t: f64| {
                    let q = curve.point(t);
                    let raw = chart.inverse(q);
                    let v = m.map_or(raw.y, |m| m.v(t, raw.y));
                    surface.point(Point2::new(u, v)).distance(q)
                };
                let probes = (1..=POLE_APPROACH).map(|i| end + (*s - end) * fmath::powi(0.5, i));
                let worst = ts
                    .iter()
                    .copied()
                    .filter(|&t| from <= t && t <= to)
                    .chain(core::iter::once(end))
                    .chain(probes)
                    .map(off)
                    .fold(0.0_f64, |a, d| if d.is_nan() { f64::NAN } else { a.max(d) });
                worst.is_nan() || worst > within
            });
            if fails == [false, false] {
                break (stretch, meridian);
            }
            for (on, f) in on_axis.iter_mut().zip(fails) {
                *on = *on && !f;
            }
        };
        let (a, b) = (stretch[0].unwrap_or(lo), stretch[1].unwrap_or(hi));
        let first = chart.inverse(curve.point(a));
        let mut start = [first.x, first.y];
        for ((s, w), p) in start.iter_mut().zip(windows).zip(periods) {
            if p.is_some() {
                *s = in_window(*s, w);
            }
        }
        // The spline's knots are visited as well as the samples (PF1732).
        let inner = ts
            .iter()
            .copied()
            .zip(points)
            .filter(|&(t, _)| a < t && t < b);
        let tail = (b > a).then(|| (b, curve.point(b)));
        let mut walk = walk_samples(&chart, curve, periods, (a, start), inner.chain(tail));
        // The held ends: the stretch's `u`, the chart's other coordinate at the end (the
        // period's copy nearest the walk's).
        let held = |t: f64, from: [f64; 2], k: usize| {
            let raw = chart.inverse(curve.point(t));
            let v = match periods[1] {
                Some(p) => nearest(raw.y, from[1], p),
                None => raw.y,
            };
            let v = match meridian.get(k).and_then(Option::as_ref) {
                Some(m) => m.v(t, v),
                None => v,
            };
            [from[0], v]
        };
        if stretch[0].is_some() {
            start = held(lo, start, 0);
            walk.insert(0, (lo, start));
        }
        if stretch[1].is_some() {
            let (_, prev) = walk.last().copied().unwrap_or((lo, start));
            walk.push((hi, held(hi, prev, 1)));
        }
        // WR-647 part C (the pin's `keep_seam_side`): an end on the axis whose limit lies
        // on the seam, within what the curve's direction there is good to, takes the seam's
        // copy on the side the curve's next dense sample is on (read off the curve, not the
        // walk: the walk's halvings into a pole read azimuths of points a rounding from it).
        // Both copies are the same meridian and the same point (the pole). The limit read
        // from a traced curve's end direction can fall a hair across the seam from the curve
        // it ends (a ball's section through its poles along its seam, 4e-5 rad off), and
        // the loop writer then turns the pole's segment the whole way round. The fit's span
        // certificate holds the pcurve to the edge as before.
        if let (Some(p), ParamDomain::Periodic { base, .. }) = (periods[0], windows[0]) {
            let n = walk.len().saturating_sub(1);
            let ends = [
                (on_axis[0], 0, ts[1], lo, hi, Approach::Above),
                (on_axis[1], n, ts[DENSE - 2], hi, lo, Approach::Below),
            ];
            for (on, i, beside, t, toward, side) in ends {
                let Some(&(_, at)) = walk.get(i).filter(|_| on) else {
                    continue;
                };
                let seam = base + p * ((at[0] - base) / p).round();
                let next = nearest(chart.inverse(curve.point(beside)).x, at[0], p);
                // Strictly on either side of the seam (a NAN reads as not).
                let crosses = (at[0] - seam) * (next - seam) < 0.0;
                if !crosses {
                    continue;
                }
                let slack = curve.direction_slack(t, toward, zone);
                let reach = limit_reach(curve, &chart, &axes, t, side, at[0], slack, p)?;
                if (at[0] - seam).abs() <= reach
                    && let Some(w) = walk.get_mut(i)
                {
                    w.1[0] = seam;
                    if i == 0 {
                        start[0] = seam;
                    }
                }
            }
        }
        let end = walk.last().map_or(start, |w| w.1);
        let mut pieces = Vec::new();
        lifts(&walk, periods, &mut pieces)?;
        let (r0, r1) = match (pieces.first(), pieces.last()) {
            (Some((_, [r0, _])), Some((_, [_, r1]))) => (*r0, *r1),
            _ => return Err(PcurveFitError::NotFinite { at: lo }),
        };
        let on_chart = pieces
            .into_iter()
            .map(|(over, reference)| OnChart::new(curve.clone(), chart, over, reference))
            .collect::<Result<Vec<_>, _>>()
            .map_err(|_| PcurveFitError::NotFinite { at: lo })?;
        // The limits, lifted as the chart lifts the rest: nearest the reference line.
        let lift = |at: [f64; 2], r: Point2| {
            let [pu, pv] = periods.map(|p| p.unwrap_or(0.0));
            Point2::new(nearest(at[0], r.x, pu), nearest(at[1], r.y, pv))
        };
        let limits = [
            on_axis[0].then(|| lift(start, r0)),
            on_axis[1].then(|| lift(end, r1)),
        ];
        let mut breaks: Vec<f64> = match curve {
            Curve::Nurbs(n) => n
                .knots()
                .iter()
                .copied()
                .filter(|&k| lo < k && k < hi)
                .collect(),
            _ => Vec::new(),
        };
        if on_chart.len() > 1 {
            breaks.extend(on_chart.iter().skip(1).map(|c| c.over().min()));
        }
        // The pole stretches' far ends: the held `u` meets the chart's there.
        breaks.extend(stretch.iter().flatten().filter(|&&t| lo < t && t < hi));
        breaks.sort_unstable_by(f64::total_cmp);
        breaks.dedup();
        let cone = match surface {
            Surface::Cone(c) => Some(ConeFoot {
                curve: curve.clone(),
                axes,
                radius: c.radius().mm(),
                slope: c.slope(),
            }),
            _ => None,
        };
        Ok(Self {
            on_chart,
            over,
            breaks,
            limits,
            stretch,
            meridian,
            cone,
        })
    }
}

impl UvSource {
    /// The uv direction of the meridian at the far end `at` of a pole stretch, the way the
    /// curve runs, where the curve leaves the stretch along it nearly enough: the fit's two
    /// pieces are held to it there. Fitted apart they would meet at a small corner, where no
    /// radius of the pcurve's image can be proved (`certify_image`), so the body's check
    /// would call sharp any such pcurve that turns fast beside another pole.
    ///
    /// `None` where the turn from the curve's tangent to the meridian, over the stretch's
    /// length ([`HOLD`] aims), is past [`CLOSE`] of the aim: the curve passes beside the pole
    /// there, and the corner is the held `u`'s own.
    fn joint(&self, surface: &Surface, at: f64) -> Option<[f64; 2]> {
        let [u, v] = self.eval(at);
        let jet = surface.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
        let meridian = jet.get(0, 1)?;
        let tangent = self
            .on_chart
            .first()?
            .curve()
            .jet::<1>(at, Approach::Above)
            .d[0];
        let (cross, dot) = (tangent.cross(meridian).length(), tangent.dot(meridian));
        (cross * HOLD <= CLOSE * dot.abs()).then(|| [0.0, dot.signum()])
    }
}

impl CurveFn<2> for UvSource {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, t: T) -> [T; 2] {
        let (a, b) = t.ends();
        let end = |k: usize| {
            self.limits.get(k).copied().flatten().filter(|_| {
                a == b
                    && a == if k == 0 {
                        self.over.min()
                    } else {
                        self.over.max()
                    }
            })
        };
        if let Some(uv) = end(0).or_else(|| end(1)) {
            [T::lift(uv.x), T::lift(uv.y)]
        } else {
            // The piece `t` starts in; the last holds its own end.
            let i = self.on_chart.partition_point(|c| c.over().max() <= a);
            match self.on_chart.get(i).or_else(|| self.on_chart.last()) {
                Some(piece) => {
                    let p = piece.point_over(t);
                    let v = match &self.cone {
                        Some(cone) => cone.v(t, p.y),
                        None => p.y,
                    };
                    // On a pole stretch the end's `u`; the fit is broken at the stretch's
                    // far end, so a span lies on one side of it.
                    let held = |k: usize| {
                        let s = self.stretch.get(k).copied().flatten()?;
                        let on = if k == 0 { b <= s } else { a >= s };
                        let uv = self.limits.get(k).copied().flatten().filter(|_| on)?;
                        Some((uv, self.meridian.get(k).and_then(Option::as_ref)))
                    };
                    match held(0).or_else(|| held(1)) {
                        Some((uv, Some(m))) => [T::lift(uv.x), m.v(t, v)],
                        Some((uv, None)) => [T::lift(uv.x), v],
                        None => [p.x, v],
                    }
                }
                None => [T::lift(f64::NAN); 2],
            }
        }
    }
}

/// The pieces of `walk` (the curve's unwrapped uv along it) the chart's lift is made over,
/// each with the straight line through the middle of the band the walk spans there. The
/// lift is the copy nearest the line, so a band is to be under half a period: one that is
/// not (a curve that swings most of the way round and back) is cut at the walk's middle step. All the lines follow one walk, so the pieces' uv meet.
///
/// # Errors
///
/// [`PcurveFitError::WideBand`] where the walk is not finite.
fn lifts(
    walk: &[(f64, [f64; 2])],
    periods: [Option<f64>; 2],
    out: &mut Vec<(Extent1d, [Point2; 2])>,
) -> Result<(), PcurveFitError> {
    let (Some(&(lo, start)), Some(&(hi, end))) = (walk.first(), walk.last()) else {
        return Err(PcurveFitError::WideBand);
    };
    let mut reference = [start, end];
    for (k, p) in periods.iter().enumerate() {
        let Some(p) = *p else { continue };
        let (a, b) = (coord(start, k), coord(end, k));
        let (low, high) = walk
            .iter()
            .fold((0.0_f64, 0.0_f64), |(low, high), &(t, at)| {
                let d = coord(at, k) - (a + (b - a) * ((t - lo) / (hi - lo)));
                (low.min(d), high.max(d))
            });
        let band = high - low;
        if band.is_nan() || band >= 0.5 * p {
            let mid = walk.len() / 2;
            return match (walk.get(..=mid), walk.get(mid..)) {
                (Some(head), Some(tail)) if walk.len() > 2 => {
                    lifts(head, periods, out)?;
                    lifts(tail, periods, out)
                }
                _ => Err(PcurveFitError::WideBand),
            };
        }
        let mid = 0.5 * (low + high);
        for r in &mut reference {
            if let Some(c) = r.get_mut(k) {
                *c += mid;
            }
        }
    }
    let over = Extent1d::new(lo, hi).ok_or(PcurveFitError::NotFinite { at: lo })?;
    out.push((over, reference.map(|r| Point2::new(r[0], r[1]))));
    Ok(())
}

/// The halvings the walk takes between two samples of a NURBS face's inverse whose uv jump
/// before it calls the jump [`PcurveFitError::Jumps`].
const JUMP_HALVINGS: usize = 40;

/// The most halvings of a step whose foot is not proved on the known part
/// ([`InverseSource::follow`]).
const FOLLOW: usize = 10;

/// The rounding, as an angle in uv, past which an estimated direction is not one to hold a fit to
/// ([`InverseSource::along`]): the two sides' may differ by twice it. A trim beside a pole is read
/// to `1e-8`.
const HELD_ROUNDING: f64 = 1e-6;

/// The largest step of a walk on a NURBS face, as a part of the domain's width in each
/// direction: a longer one is halved.
const JUMP: f64 = 0.125;

/// A partial of the surface at most this part of the other's length is a degenerate edge
/// there (a pole): the coordinate along it is the curve's limit, not the inverse's.
const DEGENERATE: f64 = 1e-9;

/// The uv a fit follows on a NURBS face: the nearest point of the surface to the curve at
/// each sample, from the walk's uv at that parameter. Newton from that warm start
/// ([`local_foot`]) is taken where it lands within `tol` of the curve's point (a point of the
/// face on the curve, to the resolution, as the span certificate's rail takes one,
/// `certificate::span`) off a closed direction's seam ([`InverseSource::on_seam`]), or inside the domain within `near`, the fit's aim, which a curve off
/// its face by less than the aim needs (a foot there is a point of the face the pcurve may
/// run through, as [`seen_off`] reads one; row SD157). Only elsewhere, and at the walk's first sample (no
/// warm start), is the global search over the face's Bezier patches run ([`invert`]). The uv only seeds the fit: the fit's pcurve is certified against the edge
/// span by span ([`EdgeGap`]), whatever uv seeded it.
///
/// The inverse is a search that can run out or be stopped, while a fit's sample cannot
/// fail: the inversions charge a budget of their own (the caller's remaining at the start),
/// the first failure is kept and the sample is NaN (which ends the fit), and
/// [`InverseSource::finish`] hands both back.
struct InverseSource<'a> {
    /// Where the walk is followed from, where the caller knows ([`PcurveAim::start`]).
    start: Option<PcurveStart>,
    /// The surface's parts, where the walk keeps to one ([`Self::pinned`]).
    parts: Option<Parts<'a>>,
    curve: &'a Curve,
    surface: &'a Surface,
    /// The NURBS surface the feet are found on: the face's own, or a procedural face's net
    /// (the same uv).
    net: &'a NurbsSurface<3>,
    domain: [Extent1d; 2],
    /// The directions in which the face's uv closes on itself (its seam).
    closed: [bool; 2],
    /// The surface's period in each direction it was proved closed in
    /// ([`NurbsSurface::with_period`](scx_nurbs_surface::NurbsSurface::with_period)): there
    /// each foot is taken into the domain to start from and moved by whole periods to the
    /// copy nearest the walk's, so the uv runs on across the seam.
    period: [Option<f64>; 2],
    over: Extent1d,
    breaks: Vec<f64>,
    /// The dense walk, every step under [`JUMP`].
    walk: Vec<(f64, Point2)>,
    /// The coordinates held at an end on a side that is one point within `tol` ([`Held`]),
    /// set by the walk.
    held: Vec<Held>,
    /// The distance within which a warm-started Newton foot is taken.
    tol: f64,
    /// The distance within which one inside the domain is taken.
    near: f64,
    budget: Mutex<Budget>,
    stop: &'a Stop,
    fault: Mutex<Option<PcurveFitError>>,
}

impl<'a> InverseSource<'a> {
    fn new(
        curve: &'a Curve,
        surface: &'a Surface,
        net: &'a NurbsSurface<3>,
        (over, start): (Extent1d, Option<PcurveStart>),
        (tol, near): (f64, f64),
        budget: &mut Budget,
        stop: &'a Stop,
    ) -> Result<Self, PcurveFitError> {
        let domain = net.domain();
        let domain = [domain.x_interval(), domain.y_interval()];
        let d = surface.domain();
        let period = [d.u.period(), d.v.period()];
        let closed = [(0, period[0]), (1, period[1])]
            .map(|(k, p)| p.is_some() || closes(surface, domain, k, tol));
        let breaks = match curve {
            Curve::Nurbs(n) => {
                let (lo, hi) = (over.min(), over.max());
                n.knots()
                    .iter()
                    .copied()
                    .filter(|&k| lo < k && k < hi)
                    .collect()
            }
            _ => Vec::new(),
        };
        // A procedural surface that is not exactly its net is an exception: it is walked as from no
        // known place.
        let exact = match surface {
            Surface::Nurbs(_) => true,
            Surface::Procedural(p) => p.exact_net().is_some(),
            _ => false,
        };
        // on the caller's budget itself: the walk is lent what is left
        let parts = if exact && start.is_some() {
            Some(Parts::with_poles(surface, net, budget, stop)?)
        } else {
            None
        };
        let mut source = Self {
            start,
            parts,
            curve,
            surface,
            net,
            domain,
            closed,
            period,
            over,
            breaks,
            walk: Vec::new(),
            held: Vec::new(),
            tol,
            near,
            budget: Mutex::new(budget.part(budget.remaining())),
            stop,
            fault: Mutex::new(None),
        };
        let walked = source.walk();
        if walked.is_err() {
            budget.record(lock(&source.budget).charged());
        }
        walked.map(|()| source)
    }

    /// The inversions' first failure and their work.
    fn finish(&self) -> (Option<PcurveFitError>, u64) {
        (lock(&self.fault).take(), lock(&self.budget).charged())
    }

    /// The uv of the curve's nearest point at `t`, from `near`, each coordinate on a seam
    /// taken as the copy nearest `near`'s, and a coordinate [`Held`] near an end taken as
    /// held.
    fn foot(&self, t: f64, near: Option<Point2>) -> Result<Point2, PcurveFitError> {
        let uv = self.nearest_foot(t, near)?;
        let held = self.holding(t, uv, near);
        match near {
            // a held coordinate is not the foot's own
            Some(from) if held != uv => self.on_part(t, from, held),
            _ => Ok(held),
        }
    }

    /// Whether the walk is from a known place ([`PcurveAim::start`]) on a surface that is a net: it
    /// then keeps to the part of the net that place is on.
    fn pinned(&self) -> bool {
        self.parts.is_some()
    }

    /// The place `uv` of `t` on the part of the net the place `from` is on, where the walk keeps to one
    /// ([`Parts::same_part`]). Where that is told on another line of a pole, the net faces alike on `uv`'s.
    ///
    /// # Errors
    ///
    /// [`PcurveFitError::Jumps`] where it is not proved there.
    fn on_part(&self, t: f64, from: Point2, uv: Point2) -> Result<Point2, PcurveFitError> {
        let Some(parts) = &self.parts else {
            return Ok(uv);
        };
        let budget = &mut lock(&self.budget);
        parts
            .same_part((from, uv), self.tol, budget, self.stop)?
            .filter(|&at| at == uv || parts.alike(at, uv))
            .map(|_| uv)
            .ok_or(PcurveFitError::Jumps { at: t })
    }

    /// The foot of `q`, the curve's point at `t`, on the part of the net that holds `start`: the
    /// one Newton reaches or the whole net's nearest, each only where the way to it from `start` is
    /// proved to cross no line the net turns back at ([`Parts::same_part`]), else the one walked to
    /// by proved steps ([`part_foot`]).
    ///
    /// # Errors
    ///
    /// [`PcurveFitError::Jumps`] where none is proved on that part.
    fn part_foot(
        &self,
        parts: &Parts<'_>,
        t: f64,
        (q, start): (Point3, Point2),
        budget: &mut Budget,
    ) -> Result<Point2, PcurveFitError> {
        let (n, stop) = (self.net, self.stop);
        if let Some((uv, d)) = local_foot(n, q, start, budget, stop)?
            && ((d <= self.tol && !self.on_seam(uv)) || (d <= self.near && self.inside(uv)))
            && let Some(uv) = parts.same_part((start, uv), self.tol, budget, stop)?
        {
            return Ok(uv);
        }
        let uv = invert(n, q, start.into(), None, budget, stop)?
            .into_foot()
            .at;
        if let Some(uv) = parts.same_part((start, uv), self.tol, budget, stop)? {
            return Ok(uv);
        }
        let walked = crate::part_foot::part_foot(self.surface, q, start, budget, stop)?;
        walked.map(|w| w.0).ok_or(PcurveFitError::Jumps { at: t })
    }

    /// `read` at `t` from the place `from`, and where that is not proved on the part of the net
    /// `from` is on, from the place halfway, found the same way: [`FOLLOW`] halvings at most.
    fn follow<T>(
        &self,
        from: (f64, Point2),
        t: f64,
        depth: usize,
        read: &dyn Fn(f64, Point2) -> Result<T, PcurveFitError>,
    ) -> Result<T, PcurveFitError> {
        let r = read(t, from.1);
        let mid = 0.5 * (from.0 + t);
        if !(self.pinned() && matches!(r, Err(PcurveFitError::Jumps { .. })))
            || depth >= FOLLOW
            || mid == from.0
            || mid == t
        {
            return r;
        }
        let uv = self.follow(from, mid, depth + 1, &|t, near| self.foot(t, Some(near)))?;
        self.follow((mid, uv), t, depth + 1, read)
    }

    /// [`Self::foot`] followed from the place `from`.
    fn next_foot(&self, from: (f64, Point2), t: f64) -> Result<Point2, PcurveFitError> {
        self.follow(from, t, 0, &|t, near| self.foot(t, Some(near)))
    }

    /// [`Self::foot`] before any coordinate is held.
    fn nearest_foot(&self, t: f64, near: Option<Point2>) -> Result<Point2, PcurveFitError> {
        let q = self.curve.point(t);
        if !(q.x.is_finite() && q.y.is_finite() && q.z.is_finite()) {
            return Err(PcurveFitError::NotFinite { at: t });
        }
        let n = self.net;
        let budget = &mut lock(&self.budget);
        let start = near.map(|m| self.home(m));
        let uv = if let (Some(start), Some(parts)) = (start, &self.parts) {
            self.part_foot(parts, t, (q, start), budget)?
        } else {
            let local = match start {
                Some(start) => local_foot(n, q, start, budget, self.stop)?,
                None => None,
            };
            match local {
                Some((uv, d))
                    if (d <= self.tol && !self.on_seam(uv))
                        || (d <= self.near && self.inside(uv)) =>
                {
                    uv
                }
                _ => invert(n, q, start, None, budget, self.stop)?.into_foot().at,
            }
        };
        if !(uv.x.is_finite() && uv.y.is_finite()) {
            return Err(PcurveFitError::NotFinite { at: t });
        }
        let own = uv;
        let uv = near.map_or(uv, |near| self.seam_nearest(uv, near));
        // whole periods away the net is read where its own sum puts the place, a rounding off
        let copied = |axis, x: f64, at: f64| x != at && n.period(axis).is_some();
        if let Some(parts) = &self.parts
            && (copied(ParamAxis::U, own.x, uv.x) || copied(ParamAxis::V, own.y, uv.y))
            && !parts.alike(own, uv)
        {
            return Err(PcurveFitError::Jumps { at: t });
        }
        // A procedural face's net holds its bound inside its box only: a foot past the box
        // (a curve along the box's edge, a rounding off it) is taken on the edge. In a
        // coordinate in which the net records a period, only where the edge is a foot too
        // (under half a period off, its point as near the curve's as the foot's, to the
        // rounding of a point): otherwise the foot was moved by whole periods to the walk's
        // copy as the curve runs on across the seam, the same point of the net, and is kept
        // (PF3016: a section round a coil's tube, walked down from the seam, was held on the
        // seam at every sample and jumped half a turn; PF5811: a cut ellipsoid's rim across
        // its turn's start was held on the seam by up to `tol` and never fitted within the
        // aim). The pin's form of a placed revolution is periodic and its trims run on across
        // its start the same.
        // perf: two surface points, only where a periodic coordinate is past the box.
        Ok(if matches!(self.surface, Surface::Procedural(_)) {
            let edge = Point2::new(
                uv.x.clamp(self.domain[0].min(), self.domain[0].max()),
                uv.y.clamp(self.domain[1].min(), self.domain[1].max()),
            );
            let carried = |axis: ParamAxis, x: f64, at: f64| {
                let on_edge = || {
                    let e = if axis == ParamAxis::U {
                        Point2::new(at, uv.y)
                    } else {
                        Point2::new(uv.x, at)
                    };
                    let foot = self.surface.point(uv).distance(q);
                    let rounding = 64.0 * f64::EPSILON * q.to_vec().length().max(1.0);
                    self.surface.point(e).distance(q) <= foot + rounding
                };
                x != at
                    && n.period(axis)
                        .is_some_and(|p| 2.0 * (x - at).abs() >= p || !on_edge())
            };
            Point2::new(
                if carried(ParamAxis::U, uv.x, edge.x) {
                    uv.x
                } else {
                    edge.x
                },
                if carried(ParamAxis::V, uv.y, edge.y) {
                    uv.y
                } else {
                    edge.y
                },
            )
        } else {
            uv
        })
    }

    /// Whether `uv` is strictly inside the domain: a Newton foot held at its edge is where
    /// the search stopped, not a foot of the surface (a curve running on across a seam has
    /// its nearest point on the far side).
    fn inside(&self, uv: Point2) -> bool {
        let [u, v] = self.domain;
        u.min() < uv.x && uv.x < u.max() && v.min() < uv.y && uv.y < v.max()
    }

    /// Whether `uv` lies on the seam of a closed direction: Newton is projected onto the
    /// domain, so a foot held there may be where the search stopped while the curve runs on
    /// across the seam, its nearest point on the far side, however near the curve (PF1977:
    /// an arc crossing a cylinder form's seam took the edge's foot, up to `tol` off, at
    /// every sample within `tol` of the seam, and no fit came within an aim under `tol`).
    fn on_seam(&self, uv: Point2) -> bool {
        [uv.x, uv.y]
            .into_iter()
            .zip(self.domain)
            .zip(self.closed)
            .any(|((x, d), closed)| closed && (x == d.min() || x == d.max()))
    }

    /// `uv` taken by whole periods into the domain in each direction with a period.
    fn home(&self, uv: Point2) -> Point2 {
        let mut c = [uv.x, uv.y];
        for ((x, d), p) in c.iter_mut().zip(&self.domain).zip(self.period) {
            if let Some(p) = p
                && !(d.min() <= *x && *x <= d.max())
            {
                *x = (d.min() + (*x - d.min()).rem_euclid(p)).clamp(d.min(), d.max());
            }
        }
        Point2::new(c[0], c[1])
    }

    /// `uv` with each coordinate moved to its copy nearest `near`'s: by whole periods in a
    /// direction with a period, and on a closed direction's seam to the seam's copy.
    fn seam_nearest(&self, uv: Point2, near: Point2) -> Point2 {
        self.seam_copy(uv, near, None)
    }

    /// [`Self::seam_nearest`] at an end of the curve: an end whose point lies within `tol`
    /// of a closed direction's seam line is on the seam, and takes the seam's copy nearest
    /// the rest of the curve. A section cut where it crosses another face's seam ends at
    /// the joint its trace placed there, whose point is the trace's chord point at the seam,
    /// within the trace's sag of it but past rounding (PF2772: two NURBS spheres, the end
    /// `5.7e-13` short of the seam line); on the far copy, the walk's first step jumped the
    /// whole period.
    fn end_seam_nearest(&self, uv: Point2, near: Point2) -> Point2 {
        self.seam_copy(uv, near, Some(self.tol))
    }

    /// [`Self::seam_nearest`], a point on the seam line to rounding, or within `within` of it.
    fn seam_copy(&self, uv: Point2, near: Point2, within: Option<f64>) -> Point2 {
        let mut c = [uv.x, uv.y];
        let n = [near.x, near.y];
        for (k, x) in c.iter_mut().enumerate() {
            let (Some(&closed), Some(d), Some(&m)) =
                (self.closed.get(k), self.domain.get(k), n.get(k))
            else {
                continue;
            };
            if let Some(Some(p)) = self.period.get(k) {
                *x = nearest(*x, m, *p);
                continue;
            }
            let (a, b) = (d.min(), d.max());
            let (on, to) = (
                if *x - a <= b - *x { a } else { b },
                if (m - a).abs() <= (b - m).abs() { a } else { b },
            );
            if closed
                && (*x == on
                    || (on != to && self.on_line(uv, k, on, within) && !self.collapsed(uv, k)))
            {
                *x = to;
            }
        }
        Point2::new(c[0], c[1])
    }

    /// Whether `uv` is on the line at `x` of direction `k` to rounding: a search's foot of a
    /// point on the seam stands a rounding of the point off it, rarely on it exactly.
    fn on_line(&self, uv: Point2, k: usize, x: f64, within: Option<f64>) -> bool {
        let line = if k == 0 {
            Point2::new(x, uv.y)
        } else {
            Point2::new(uv.x, x)
        };
        let (p, q) = (self.surface.point(uv), self.surface.point(line));
        p.distance(q) <= within.unwrap_or(0.0).max(point_rounding(p, q))
    }

    /// The foot at an end `t`, and the coordinate `k` [`Held`] there, if any. Where the
    /// end's iso line along `k` is one point within `tol` (a pole, exact or to the
    /// resolution only: PF2216's fitted cap side 2e-9 long), every `k` is a foot within
    /// `tol`, so the foot's own says nothing and the walk carries it in from the curve.
    /// Where the iso line is one point within `tol` over part of its range only, the foot
    /// is taken to the end of that part toward the curve ([`Self::partial_pole`], PF2868),
    /// and the coordinate held there.
    /// Otherwise, on a degenerate edge by the partials alone (one at most [`DEGENERATE`] of the other's
    /// length, its side not a point), the coordinate along it is taken from the curve
    /// [`POLE_APPROACH`] halvings toward `inner`.
    fn end_foot(
        &self,
        t: f64,
        inner: f64,
        near: Option<Point2>,
    ) -> Result<(Point2, Option<usize>), PcurveFitError> {
        let uv = self.nearest_foot(t, near)?;
        match [0, 1].map(|k| self.collapsed(uv, k)) {
            [true, false] => return Ok((uv, Some(0))),
            [false, true] => return Ok((uv, Some(1))),
            // The whole face one point to the resolution: nothing to read.
            [true, true] => return Ok((uv, None)),
            [false, false] => {}
        }
        if let Some(k) = [0, 1].into_iter().find(|&k| self.beside_pole(uv, k)) {
            // The walk's inner sample (from the start, found without a warm start: one in
            // the pole's part would be wherever the search stopped there too).
            let toward = match near {
                Some(n) => n,
                None => self.nearest_foot(inner, None)?,
            };
            return Ok((self.partial_pole(uv, k, toward), Some(k)));
        }
        let side = [Approach::Above, Approach::Above];
        let jet = self.surface.jet::<1>(uv, side);
        let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
            return Ok((uv, None));
        };
        let (lu, lv) = (su.length(), sv.length());
        let flat = [lu <= DEGENERATE * lv, lv <= DEGENERATE * lu];
        if !(flat[0] || flat[1]) {
            return Ok((uv, None));
        }
        let toward = t + (inner - t) * fmath::powi(0.5, POLE_APPROACH);
        let approach = self.nearest_foot(toward, Some(uv))?;
        Ok((
            Point2::new(
                if flat[0] { approach.x } else { uv.x },
                if flat[1] { approach.y } else { uv.y },
            ),
            None,
        ))
    }

    /// Whether the iso line through `uv` along direction `k` is one point within `tol`, so
    /// that every coordinate `k` along it is a foot within `tol` of the same points.
    fn collapsed(&self, uv: Point2, k: usize) -> bool {
        self.alike(uv, k, None)
    }

    /// The side of the net, a pole, that the curve's end `t` lies on, where the end's foot
    /// `uv` has an iso line along `k` that is one point within `tol` ([`Self::end_foot`]):
    /// the side along `k` at the end of the other coordinate nearest `uv`'s, where that
    /// whole side is one point within `tol` and the curve's point is within `tol` of it.
    /// `None` for an iso line one point only inside the face (no side there to read a limit
    /// on): the end keeps the pin's straightening ([`Held`]).
    fn pole_side(&self, t: f64, uv: Point2, k: usize) -> Option<(Boundary, Point2)> {
        let across = self.domain.get(1 - k)?;
        let own = coord([uv.x, uv.y], 1 - k);
        let at_min = own - across.min() <= across.max() - own;
        let (side, x) = match (k, at_min) {
            (0, true) => (Boundary::VMin, across.min()),
            (0, false) => (Boundary::VMax, across.max()),
            (_, true) => (Boundary::UMin, across.min()),
            (_, false) => (Boundary::UMax, across.max()),
        };
        let on = if k == 0 {
            Point2::new(uv.x, x)
        } else {
            Point2::new(x, uv.y)
        };
        let pole = self.net.boundary_collapsed(side, self.tol).unwrap_or(false)
            && self.surface.point(on).distance(self.curve.point(t)) <= self.tol;
        pole.then_some((side, on))
    }

    /// The end `t` on the pole `side` ([`Self::pole_side`]) with its coordinate along the
    /// side the curve's limit there: the iso line that leaves the pole along the curve's
    /// tangent into the interval (`toward` [`Approach::Above`] at the start,
    /// [`Approach::Below`] at the end), [`NurbsSurface::pole_param_toward`], ties going to
    /// the one nearest `near`'s (the walk's next sample: a closed side's two copies of one
    /// meridian). The NURBS face's form of the tangent's limit (the pin's
    /// `pole_singular_parameter`); the pin's straightening of the end to the next sample's
    /// coordinate is first order off the curve's own (PF3192: 6e-3 in `u` on a ball's net at
    /// a section's pole end, and the fit wobbled into a Full `TrimShape` there).
    ///
    /// # Errors
    ///
    /// [`PcurveFitError::PoleTangent`] where no iso line leaves the pole along the curve
    /// (no limit), as on the chart.
    fn pole_limit(
        &self,
        t: f64,
        (side, on): (Boundary, Point2),
        toward: Approach,
        near: Point2,
    ) -> Result<Point2, PcurveFitError> {
        let d = self.curve.jet::<1>(t, toward).d[0];
        let sign = if matches!(toward, Approach::Below) {
            -1.0
        } else {
            1.0
        };
        let k = usize::from(matches!(side, Boundary::UMin | Boundary::UMax));
        let param = self
            .net
            .pole_param_toward(
                side,
                [sign * d.x, sign * d.y, sign * d.z],
                coord([near.x, near.y], k),
                self.tol,
            )
            .map_err(|_| PcurveFitError::PoleTangent { at: t })?
            .param;
        Ok(if k == 0 {
            Point2::new(param, on.y)
        } else {
            Point2::new(on.x, param)
        })
    }

    /// Whether the iso line through `uv` along `k` is one point within `tol` over a whole
    /// knot span beside `uv`'s own `k` (either side): a pole over part of the line's range
    /// only (PF2868: a rational corner patch whose side `v = 1` is one point for the first
    /// 181 of its 316 rows). A side collapses span by span (a span's curve is one point only
    /// where its control points are), so one span decides; a regular side whose span is
    /// within `tol` is shorter than the resolution there, as good as one point.
    fn beside_pole(&self, uv: Point2, k: usize) -> bool {
        let axis = if k == 0 { ParamAxis::U } else { ParamAxis::V };
        let kv = self.net.knot_vector(axis);
        let own = coord([uv.x, uv.y], k);
        let knots = kv.knots();
        let below = knots.iter().rev().copied().find(|&x| x < own);
        let above = knots.iter().copied().find(|&x| x > own);
        [below, above]
            .into_iter()
            .flatten()
            .any(|x| self.alike(uv, k, Some(x)))
    }

    /// `uv` with its `k` taken to the end, toward `toward`'s, of the part of the iso line
    /// through it along `k` that is one point within `tol` with it ([`Self::beside_pole`]):
    /// knot by knot, then halved to the parameter's rounding in the span where the part
    /// ends (it ends at a knot where the side is a pole exactly). Every point of that part is
    /// the same foot to `tol`; its end is where the curve leaves the pole along the side
    /// (PF2868: the start's foot was found at the far end of the part, and the walk's first
    /// step crossed every knot line of it, splitting the fit at each). Only the seed's uv
    /// moves: the fit is certified span by span against the curve as ever.
    fn partial_pole(&self, uv: Point2, k: usize, toward: Point2) -> Point2 {
        let axis = if k == 0 { ParamAxis::U } else { ParamAxis::V };
        let (own, goal) = (coord([uv.x, uv.y], k), coord([toward.x, toward.y], k));
        let at = |x: f64| {
            if k == 0 {
                Point2::new(x, uv.y)
            } else {
                Point2::new(uv.x, x)
            }
        };
        if own == goal {
            return uv;
        }
        let up = goal > own;
        let knots = self.net.knot_vector(axis).knots();
        let mut stops: Vec<f64> = knots
            .iter()
            .copied()
            .filter(|&x| {
                if up {
                    own < x && x < goal
                } else {
                    goal < x && x < own
                }
            })
            .collect();
        if !up {
            stops.reverse();
        }
        stops.push(goal);
        stops.dedup();
        // The last parameter the part reaches (`lo`) and the first it does not (`hi`).
        let mut lo = own;
        let mut hi = None;
        for x in stops {
            if self.alike(uv, k, Some(x)) {
                lo = x;
            } else {
                hi = Some(x);
                break;
            }
        }
        let Some(mut hi) = hi else {
            return at(lo);
        };
        loop {
            let m = 0.5 * (lo + hi);
            if !((lo < m && m < hi) || (hi < m && m < lo)) {
                return at(lo);
            }
            if self.alike(uv, k, Some(m)) {
                lo = m;
            } else {
                hi = m;
            }
        }
    }

    /// Whether the iso line through `uv` along `k` is one point within `tol` over its whole
    /// range (`to` `None`), or between `uv`'s own `k` and `to`: there `uv` and the point at
    /// `to` are the same foot to the resolution.
    fn alike(&self, uv: Point2, k: usize, to: Option<f64>) -> bool {
        let (axis, own) = if k == 0 {
            (ParamAxis::U, uv.x)
        } else {
            (ParamAxis::V, uv.y)
        };
        let range = to.map(|x| [own, x]);
        self.net
            .collapsed(axis, [uv.x, uv.y], self.tol, range)
            .unwrap_or(false)
    }

    /// `uv` at `t`, from the warm start `near`, with each [`Held`] coordinate that covers
    /// it.
    /// Whether a pole end's step is straightened along the pole (the pin's
    /// `near_pole_polygon` / `straighten_pole`, PF3940): its far foot `uv` (at `t`) with
    /// coordinate `k` taken as the pole's `x` still lies within the tolerance of the curve,
    /// the pin's check of the straightened span's image against the curve. A section that
    /// passes a net's pole a hair off turns half a turn in `k` within that hair, and the
    /// straightened step holds the pole's `x` over it; one that leaves the pole turning
    /// fast in `k` keeps its feet.
    fn straightens(&self, x: f64, k: usize, t: f64, uv: Point2) -> bool {
        let held = if k == 0 {
            Point2::new(x, uv.y)
        } else {
            Point2::new(uv.x, x)
        };
        self.surface.point(held).distance(self.curve.point(t)) <= self.tol
    }

    fn holding(&self, t: f64, uv: Point2, near: Option<Point2>) -> Point2 {
        self.held
            .iter()
            .fold(uv, |uv, h| h.apply(self, t, uv, near))
    }

    /// The longest of a step's moves, as a part of the domain's width.
    fn step_size(&self, a: Point2, b: Point2) -> f64 {
        let [du, dv] = self.domain.map(|d| d.max() - d.min());
        ((b.x - a.x).abs() / du).max((b.y - a.y).abs() / dv)
    }

    /// The last place before the edge's start on the way there from the known place `s`, by the walk's
    /// steps; `s`'s own where that is the start. The start itself is [`Self::end_foot`]'s: on a pole
    /// every coordinate along it is one point, and the one a foot has there is no step of the way.
    // perf: up to DENSE feet more, only for an edge known inside its interval and not at its start.
    fn followed_back(&self, s: PcurveStart) -> Result<(f64, Point2), PcurveFitError> {
        let lo = self.over.min();
        let at = s.at.clamp(lo, self.over.max());
        let mut last = (at, self.foot(at, Some(s.uv))?);
        let mut back = Vec::new();
        for i in (1..DENSE - 1).rev() {
            let t = lo + (at - lo) * (i as f64 / (DENSE - 1) as f64);
            if !(lo < t && t < last.0) {
                break;
            }
            let uv = self.next_foot(last, t)?;
            self.bridge(last, (t, uv), &mut back)?;
            last = (t, uv);
        }
        Ok(last)
    }

    /// The dense walk: [`DENSE`] samples, each step longer than [`JUMP`] halved, and the
    /// coordinates [`Held`] in the first and last steps where an end is on a side that is
    /// one point within `tol`. The start takes its coordinate along that side from the
    /// first sample past it; the walk then runs out from there, and into the far end from
    /// its last sample, so the coordinate is carried in from where the curve determines it.
    /// With a known place ([`PcurveAim::start`]) the start is followed to from there, as the far
    /// end is from the last sample.
    fn walk(&mut self) -> Result<(), PcurveFitError> {
        let (lo, hi) = (self.over.min(), self.over.max());
        let ts: [f64; DENSE] = core::array::from_fn(|i| match i {
            0 => lo,
            i if i == DENSE - 1 => hi,
            i => lo + (hi - lo) * (i as f64 / (DENSE - 1) as f64),
        });
        let (t1, tn) = (ts[1], ts[DENSE - 2]);
        let (first, pole) = match self.start {
            Some(s) => {
                let from = self.followed_back(s)?;
                self.follow(from, lo, 0, &|t, near| self.end_foot(t, t1, Some(near)))?
            }
            None => self.end_foot(lo, t1, None)?,
        };
        let mut next = self.next_foot((lo, first), t1)?;
        let first = match pole {
            Some(k) => {
                let held = Held {
                    k,
                    from: lo,
                    to: t1,
                    firm: None,
                };
                self.held.push(held);
                let first = match self.pole_side(lo, first, k) {
                    Some(side) => {
                        let at = self.pole_limit(lo, side, Approach::Above, next)?;
                        let x = coord([at.x, at.y], k);
                        if self.straightens(x, k, t1, next)
                            && let Some(h) = self.held.last_mut()
                        {
                            h.firm = Some(x);
                        }
                        at
                    }
                    None => self.holding(lo, first, Some(next)),
                };
                next = self.next_foot((lo, first), t1)?;
                first
            }
            None => first,
        };
        // The start's seam copy is the one nearest the next sample's.
        let first = self.end_seam_nearest(first, next);
        // a pole's coordinate, or one read beside a degenerate edge, is not the foot's own
        let first = self.on_part(lo, next, first)?;
        let mut walk = vec![(lo, first)];
        for (i, &t) in ts.iter().enumerate().skip(1) {
            let (t0, a) = walk.last().copied().unwrap_or((lo, first));
            let b = if i == DENSE - 1 {
                let (b, pole) =
                    self.follow((t0, a), hi, 0, &|t, near| self.end_foot(t, tn, Some(near)))?;
                let b = match pole {
                    Some(k) => {
                        self.held.push(Held {
                            k,
                            from: hi,
                            to: tn,
                            firm: None,
                        });
                        match self.pole_side(hi, b, k) {
                            Some(side) => {
                                let at = self.pole_limit(hi, side, Approach::Below, a)?;
                                let x = coord([at.x, at.y], k);
                                if self.straightens(x, k, tn, a)
                                    && let Some(h) = self.held.last_mut()
                                {
                                    h.firm = Some(x);
                                }
                                at
                            }
                            None => self.holding(hi, b, Some(a)),
                        }
                    }
                    None => self.end_seam_nearest(b, a),
                };
                self.on_part(hi, a, b)?
            } else {
                self.next_foot((t0, a), t)?
            };
            self.bridge((t0, a), (t, b), &mut walk)?;
        }
        self.walk = walk;
        Ok(())
    }

    /// Pushes `b` after `a` with the halvings between them that keep each step under
    /// [`JUMP`].
    fn bridge(
        &self,
        a: (f64, Point2),
        b: (f64, Point2),
        walk: &mut Vec<(f64, Point2)>,
    ) -> Result<(), PcurveFitError> {
        let mut pending = vec![(b, 0usize)];
        let mut from = a;
        while let Some((to, depth)) = pending.pop() {
            if self.step_size(from.1, to.1) <= JUMP {
                walk.push(to);
                from = to;
                continue;
            }
            let t = 0.5 * (from.0 + to.0);
            let (a, b) = (from.0.min(to.0), from.0.max(to.0));
            if depth >= JUMP_HALVINGS || !(a < t && t < b) {
                return Err(PcurveFitError::Jumps { at: t });
            }
            let mid = (t, self.next_foot(from, t)?);
            pending.push((to, depth + 1));
            pending.push((mid, depth + 1));
        }
        Ok(())
    }

    /// The lines of the face, in `u` and in `v`, less smooth than a fit of degree `p`
    /// (`C^(p-1)`): an interior knot of multiplicity `m` on degree `q` with `q - m < p - 1`,
    /// and in a direction with a period, the seam (taken as not smooth, a corner); each with
    /// whether it is a corner ([`Kink`]: `m >= q`).
    fn lines(n: &NurbsSurface<3>, period: &[Option<f64>; 2], p: usize) -> [Vec<Kink>; 2] {
        [ParamAxis::U, ParamAxis::V].map(|axis| {
            let kv = n.knot_vector(axis);
            let d = kv.domain();
            let mut lines: Vec<Kink> = Vec::new();
            for &x in kv.knots() {
                let m = kv.multiplicity(x);
                if d.min() < x
                    && x < d.max()
                    && lines.last().map(|l| l.at) != Some(x)
                    && kv.degree() + 1 < m + p
                {
                    lines.push(Kink {
                        at: x,
                        corner: kv.degree() <= m,
                        along: None,
                        turns: false,
                    });
                }
            }
            let k = usize::from(axis == ParamAxis::V);
            if period.get(k).copied().flatten().is_some() {
                lines.push(Kink {
                    at: d.min(),
                    corner: true,
                    along: None,
                    turns: false,
                });
            }
            lines
        })
    }

    /// The lines of the face across which it is `C^(p-1)` and no smoother (an interior knot of
    /// multiplicity `m` on degree `q` with `q - m = p - 1`): there the uv's `p`-th derivative
    /// may jump, a joint a span past the aim is cut at ([`CurveFn::joints`]).
    fn joint_lines(n: &NurbsSurface<3>, p: usize) -> [Vec<Kink>; 2] {
        [ParamAxis::U, ParamAxis::V].map(|axis| {
            let kv = n.knot_vector(axis);
            let d = kv.domain();
            kv.breakpoints()
                .filter(|&(x, m)| d.min() < x && x < d.max() && kv.degree() + 1 == m + p)
                .map(|(at, _)| Kink {
                    at,
                    corner: false,
                    along: None,
                    turns: false,
                })
                .collect()
        })
    }

    /// The parameters at which the walk crosses one of the face's `lines` ([`Self::lines`]),
    /// to the parameter's rounding (`exact`), or to within [`KINK_ROOM`] of the interval.
    /// A lifted coordinate meets the line's copies a period apart. Each crossing is found by
    /// halving between the walk's last samples off every line on either side, to the
    /// parameter's rounding: a crossing is where the fit is cut, never what it is certified
    /// by, so one missed (a line touched or crossed twice between samples) costs only spans.
    fn kinks(
        &self,
        n: &NurbsSurface<3>,
        lines: &[Vec<Kink>; 2],
        exact: bool,
    ) -> Result<Vec<Kink>, PcurveFitError> {
        let room = if exact {
            0.0
        } else {
            KINK_ROOM * (self.over.max() - self.over.min())
        };
        let mut out = Vec::new();
        for (k, (axis, lines)) in [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .zip(lines)
            .enumerate()
        {
            if lines.is_empty() {
                continue;
            }
            let d = n.knot_vector(axis).domain();
            let period = self.period.get(k).copied().flatten();
            let of = |uv: Point2| if k == 0 { uv.x } else { uv.y };
            // The copy of a line nearest `x`.
            let copy = |line: f64, x: f64| period.map_or(line, |per| nearest(line, x, per));
            let on = |x: f64| {
                let tol = KINK_ROOM * (d.max() - d.min());
                lines.iter().any(|l| (x - copy(l.at, x)).abs() <= tol)
            };
            let mut last: Option<(f64, f64)> = None;
            for &(t, uv) in &self.walk {
                let x = of(uv);
                if on(x) {
                    continue;
                }
                if let Some((t0, x0)) = last {
                    let (a, b) = (x0.min(x), x0.max(x));
                    for line in lines {
                        let mut v = copy(line.at, a);
                        if v < a {
                            v += period.unwrap_or(f64::INFINITY);
                        }
                        while v < b {
                            out.push(Kink {
                                at: self.crossing(t0, t, room, |uv| of(uv) - v)?,
                                corner: line.corner,
                                along: None,
                                turns: false,
                            });
                            let Some(per) = period else { break };
                            v += per;
                        }
                    }
                }
                last = Some((t, x));
            }
        }
        Ok(out)
    }

    /// Marks the corners among `kinks` that stand within [`KINK_ROOM`] of an end or of another kink
    /// and turn the edge's uv ([`Kink::turns`]), and adds those by an end that [`Self::kinks`] does
    /// not see, the end's own sample lying on a line to its tolerance. The first `own` of them are
    /// the edge's own knots: a line of the face crossed within that room of one is that corner found
    /// twice (a traced section's knot 1e-8 off the line it was cut at), and is dropped as before. A
    /// knot within that room of an end is no cut itself, so it stands for no line: the line's corner
    /// is read there as where the edge has no knot.
    /// Two within [`CORNER_SHARE`] of the aim `within` are one, too near to read a turn between.
    // perf: PF9122: two feet a corner this near an end or another kink, none for any other; a step a
    // stop looked at.
    fn turning(
        &self,
        n: &NurbsSurface<3>,
        lines: &[Vec<Kink>; 2],
        (kinks, own): (&mut Vec<Kink>, usize),
        within: f64,
    ) -> Result<(), PcurveFitError> {
        let (lo, hi) = (self.over.min(), self.over.max());
        let room = KINK_ROOM * (hi - lo);
        let seen = kinks.len();
        for (k, (axis, lines)) in [ParamAxis::U, ParamAxis::V]
            .into_iter()
            .zip(lines)
            .enumerate()
        {
            let d = n.knot_vector(axis).domain();
            let tol = KINK_ROOM * (d.max() - d.min());
            let period = self.period.get(k).copied().flatten();
            let of = |uv: Point2| if k == 0 { uv.x } else { uv.y };
            let copy = |line: f64, x: f64| period.map_or(line, |per| nearest(line, x, per));
            let on = |x: f64| lines.iter().any(|l| (x - copy(l.at, x)).abs() <= tol);
            let off = |&&(_, uv): &&(f64, Point2)| !on(of(uv));
            let ends = [
                (self.walk.first(), self.walk.iter().find(off)),
                (self.walk.last(), self.walk.iter().rev().find(off)),
            ];
            for (end, inner) in ends {
                let (Some(&(t, uv)), Some(&(s, inner))) = (end, inner) else {
                    continue;
                };
                let (x, y) = (of(uv), of(inner));
                if !on(x) {
                    continue;
                }
                for line in lines.iter().filter(|l| l.corner) {
                    let v = copy(line.at, x);
                    if (x < v) == (v < y) && x != v && v != y {
                        let at = self.crossing(t.min(s), t.max(s), 0.0, |uv| of(uv) - v)?;
                        kinks.push(Kink { at, ..*line });
                    }
                }
            }
        }
        let cut = |t: f64| t - lo > room && hi - t > room;
        let mut knots: Vec<f64> = kinks.iter().take(own).map(|k| k.at).collect();
        knots.retain(|&t| cut(t));
        knots.sort_by(f64::total_cmp);
        let by_a_knot = |t: f64| {
            let i = knots.partition_point(|&x| x < t - room);
            knots.get(i).is_some_and(|&x| x <= t + room)
        };
        let mut stops = Stops::of(kinks.iter().map(|k| k.at).chain([lo, hi]));
        for (i, k) in kinks.iter_mut().enumerate().skip(own) {
            if !k.corner || by_a_knot(k.at) {
                continue;
            }
            let most = if i < seen { room } else { f64::INFINITY };
            if let Some(h) = self.beside(&mut stops, k.at, most, within)? {
                k.turns = self.turned(k.at, h)?;
            }
        }
        let mut i = 0;
        kinks.retain(|k| {
            i += 1;
            i <= seen || k.turns
        });
        Ok(())
    }

    /// How far either side of the corner `t` its uv may be read ([`Self::turned`]): half the way to
    /// the nearest of the `stops` that stands apart from it, so never past an end of the edge.
    /// `None` where none does within `most`, where the corner is at an end (that end does not stand
    /// apart), and where no parameter lies between. Two stand apart that are farther from each other
    /// than [`CORNER_SHARE`] of the aim `within`, and than the points' rounding leaves a direction to.
    ///
    /// The stops are looked at outward from `t`, each charged, its point found once.
    fn beside(
        &self,
        stops: &mut Stops,
        t: f64,
        most: f64,
        within: f64,
    ) -> Result<Option<f64>, PcurveFitError> {
        let here = self.curve.point(t);
        let apart = (CORNER_SHARE * within).max(DIRECTED * here.to_vec().length());
        let from = stops.at.partition_point(|&s| s < t);
        let last = stops.at.len().saturating_sub(1);
        let mut least = f64::INFINITY;
        for up in [false, true] {
            let mut i = from;
            loop {
                if i == if up { last } else { 0 } {
                    // the end of the edge, no farther from `t` than its reach
                    return Ok(None);
                }
                i = if up { i + 1 } else { i - 1 };
                let Some(&s) = stops.at.get(i) else {
                    return Ok(None);
                };
                if (s - t).abs() > most {
                    break;
                }
                self.stop.check().map_err(|_| PcurveFitError::Stopped)?;
                (lock(&self.budget).charge(1)).map_err(PcurveFitError::Exhausted)?;
                let point = *(stops.points.entry(i)).or_insert_with(|| self.curve.point(s));
                if here.distance(point) > apart {
                    least = least.min((s - t).abs());
                    break;
                }
            }
        }
        let h = (0.5 * least)
            .min(t - self.over.min())
            .min(self.over.max() - t);
        Ok((least.is_finite() && t - h < t && t < t + h).then_some(h))
    }

    /// Whether the edge's uv turns at `t` by more than [`TURNS`], read over `h` either side: the
    /// image of the middle of the straight uv between the two feet, off the line of the feet's own
    /// images. (Not off the edge: it may stand its tolerance off the face, more than `h`.)
    fn turned(&self, t: f64, h: f64) -> Result<bool, PcurveFitError> {
        let foot = |t: f64| self.foot(t, self.guess(t));
        let image = |uv: Point2| self.surface.point(self.home(uv));
        let (a, b) = (foot(t - h)?, foot(t + h)?);
        let (p, mid, q) = (image(a), image(a + (b - a) * 0.5), image(b));
        let along = q - p;
        let off = along.cross(mid - p).length() / along.length();
        // (written to refuse: a NaN turns nothing)
        Ok(off > TURNS * 0.5 * along.length())
    }

    /// The unit direction in uv of the edge at the kink `t`, where the image has one tangent
    /// there: at a knot of the edge its tangent does not turn at (a traced section's joint), or on
    /// a line of the face the face runs smoothly over (a NURBS ball's quadrant line, whose double
    /// knot says corner). The pieces fitted on either side are held to it where the edge passes a
    /// pole ([`PastPole`], row `PF8192`): each on its own leaves the kink at any angle the aim
    /// allows, a corner. `None` on the domain's own bounds but a seam's, and where the two sides'
    /// directions differ by more than the estimate of their rounding, and where that estimate is not finite or
    /// is past [`HELD_ROUNDING`] (near parallel partials, a tiny span): it would let
    /// any corner pass. The estimate only asks the fit for a common tangent: it proves neither that
    /// the source has one nor that the speeds agree. Never clear a corner finding with it.
    // perf: PF8192: a foot and two jets a kink of an edge that passes a pole.
    fn along(&self, t: f64) -> Result<Option<[f64; 2]>, PcurveFitError> {
        let q = self.curve.point(t);
        let uv = self.foot(t, self.guess(t))?;
        // In a direction with a period the face runs on over its seam and past it: the jets below
        // read each side of the seam at its own end.
        let ends = [uv.x, uv.y].into_iter().zip(self.domain).zip(self.period);
        if ends
            .into_iter()
            .any(|((x, d), p)| p.is_none() && !(d.min() < x && x < d.max()))
        {
            return Ok(None);
        }
        // Where the edge is read on one side of `t`, and the length of its span there. The kinks
        // within [`KINK_ROOM`] of each other are one, so an edge's knots that near `t` are of this
        // kink: the edge is read before the first and after the last. (A net's line crossed `1e-12`
        // beside a corner of the edge would else be read on one side of the corner.)
        let near = KINK_ROOM * (self.over.max() - self.over.min());
        let beside = |side: Approach| {
            let Curve::Nurbs(n) = self.curve else {
                return (t, f64::INFINITY);
            };
            let knots = n.knots();
            let before = |at: f64| knots.iter().rev().copied().find(|&k| k < at);
            let after = |at: f64| knots.iter().copied().find(|&k| k > at);
            let at = match side {
                Approach::Below => knots.iter().copied().find(|k| (t - near..=t).contains(k)),
                Approach::Above => {
                    let mut back = knots.iter().rev().copied();
                    back.find(|k| (t..=t + near).contains(k))
                }
            };
            let (from, to) = match (at, side) {
                (Some(at), Approach::Below) => (before(at), Some(at)),
                (Some(at), Approach::Above) => (Some(at), after(at)),
                (None, _) => (before(t), after(t)),
            };
            let span = from.zip(to).map_or(f64::INFINITY, |(a, b)| b - a);
            (at.unwrap_or(t), span / n.degree() as f64)
        };
        // The direction on one side of `t`, the face read in `quadrant`.
        let read = |side: Approach, quadrant: [Approach; 2]| {
            let (at, span) = beside(side);
            let d = self.curve.jet::<1>(at, side).d[0];
            let jet = self.surface.jet::<1>(uv, quadrant);
            let (u, v) = (jet.get(1, 0)?, jet.get(0, 1)?);
            let (uu, uv, vv) = (u.dot(u), u.dot(v), v.dot(v));
            let (du, dv) = (u.dot(d), v.dot(d));
            let x = [vv * du - uv * dv, uu * dv - uv * du];
            let len = fmath::hypot(x[0], x[1]);
            // A partial is had to the rounding of the net's points over its own length.
            let least = uu.min(vv).sqrt();
            // So is the edge's own direction, over its span's share of the degree.
            let leg = span * d.length();
            let size = q.to_vec().length();
            // The squared sine between the partials: what solving for `du`, `dv` divides by.
            let open = 1.0 - (uv / uu) * (uv / vv);
            let rounding = 64.0 * f64::EPSILON * (1.0 + size / least + size / leg) / open;
            // (written to accept: a NaN fails)
            (len > 0.0 && len.is_finite() && (0.0..=HELD_ROUNDING).contains(&rounding))
                .then(|| (x.map(|c| c / len), rounding))
        };
        // The face is read where the edge runs: before `t` that is below a coordinate that rises
        // along the edge and above one that falls.
        let side = |side: Approach| {
            let other = match side {
                Approach::Below => Approach::Above,
                Approach::Above => Approach::Below,
            };
            let (first, _) = read(side, [side; 2])?;
            let quadrant = first.map(|x| if x < 0.0 { other } else { side });
            let (at, rounding) = read(side, quadrant)?;
            // Partials that turn the edge back out of the quadrant they are read in tell nothing.
            let within =
                |(&x, &q): (&f64, &Approach)| (x < 0.0) == (q == other) || x.abs() <= rounding;
            at.iter()
                .zip(&quadrant)
                .all(within)
                .then_some((at, rounding))
        };
        let (Some((a, ra)), Some((b, rb))) = (side(Approach::Below), side(Approach::Above)) else {
            return Ok(None);
        };
        let apart = fmath::hypot(a[0] - b[0], a[1] - b[1]);
        Ok((apart <= ra + rb).then_some(a))
    }

    /// The parameter in `(a, b)` at which `g` of the uv changes sign, halving to the
    /// parameter's rounding, or until the two are within `room`; `g` has opposite signs at
    /// `a` and `b`.
    fn crossing(
        &self,
        mut a: f64,
        mut b: f64,
        room: f64,
        g: impl Fn(Point2) -> f64,
    ) -> Result<f64, PcurveFitError> {
        let below = g(self.foot(a, self.guess(a))?) < 0.0;
        loop {
            let m = 0.5 * (a + b);
            if !(a < m && m < b) || b - a <= room {
                return Ok(m);
            }
            if (g(self.foot(m, self.guess(m))?) < 0.0) == below {
                a = m;
            } else {
                b = m;
            }
        }
    }

    /// The walk's uv at `t`, between its samples by the straight line.
    fn guess(&self, t: f64) -> Option<Point2> {
        let i = self.walk.partition_point(|w| w.0 <= t);
        if self.pinned() && i == self.walk.len() {
            return self.walk.last().map(|w| w.1);
        }
        let (t1, b) = *self.walk.get(i)?;
        let (t0, a) = *self.walk.get(i.checked_sub(1)?)?;
        let s = if t1 > t0 { (t - t0) / (t1 - t0) } else { 0.0 };
        Some(a + (b - a) * s)
    }
}

/// A coordinate carried into an end on a side that is one point within `tol` (a pole,
/// exact or to the resolution only; PF2216, PF2312). Near such a side a band of coordinates
/// `k` along it are all feet within `tol` of the curve's point, so a foot's own `k` there
/// is wherever the search stopped, and a trim through such feet hooks round to the curve's
/// own line (PF2312: the band reached 3e-3 in `u` from a 2e-9 side, past the old approach
/// sample 1/256 of the way to the next sample). Over the walk's step at that end, from
/// the end `from` to the next sample `to`, a foot whose iso line along `k` is one point
/// within `tol` between its own `k` and its warm start's takes the warm start's (the same
/// foot to the resolution), and the end takes the next sample's: the step runs straight
/// along the side's other coordinate, as the pin straightens a span ending on a pole
/// (`surface_drop_lib::p2::near_pole_polygon` / `straighten_pole`: the pole end and its
/// inner control take the span's other end's coordinate, the singularity asked at
/// `approx_tol_3d`). One rule at both ends of every fit, decided before the fit.
#[derive(Debug, Clone, Copy)]
struct Held {
    k: usize,
    from: f64,
    to: f64,
    /// The pole's coordinate `k` (the curve's limit there) where the end's step is
    /// straightened along the pole ([`InverseSource::straightens`]): over the whole step `k`
    /// is that, whatever the search finds, as the pin straightens a span ending on a pole
    /// (PF3940).
    firm: Option<f64>,
}

impl Held {
    /// `uv` at `t` with its `k` taken from `near` where this covers `t` and the two are one
    /// foot to the resolution.
    fn apply(
        &self,
        source: &InverseSource<'_>,
        t: f64,
        uv: Point2,
        near: Option<Point2>,
    ) -> Point2 {
        let set = |x: f64| {
            if self.k == 0 {
                Point2::new(x, uv.y)
            } else {
                Point2::new(uv.x, x)
            }
        };
        let (a, b) = (self.from.min(self.to), self.from.max(self.to));
        if let Some(x) = self.firm
            && a <= t
            && t <= b
        {
            return set(x);
        }
        let Some(near) = near else {
            return uv;
        };
        let x = if self.k == 0 { near.x } else { near.y };
        if !(a <= t && t <= b && source.alike(uv, self.k, Some(x))) {
            return uv;
        }
        if self.k == 0 {
            Point2::new(x, uv.y)
        } else {
            Point2::new(uv.x, x)
        }
    }
}

/// The distance rounding alone puts between two evaluations of one point, `p` and `q`: each
/// is a few roundings from the true one, relative to its size.
fn point_rounding(p: Point3, q: Point3) -> f64 {
    64.0 * f64::EPSILON
        * (p - Point3::ORIGIN)
            .length()
            .max((q - Point3::ORIGIN).length())
            .max(1.0)
}

/// The face's uv closes on itself in direction `k`: its boundary curves at the two ends of
/// `k` meet within `tol` at every one of a few samples across.
fn closes(surface: &Surface, domain: [Extent1d; 2], k: usize, tol: f64) -> bool {
    let (Some(along), Some(across)) = (domain.get(k), domain.get(1 - k)) else {
        return false;
    };
    (0..=8).all(|i| {
        let s = across.min() + (across.max() - across.min()) * (f64::from(i) / 8.0);
        let at = |x: f64| {
            if k == 0 {
                Point2::new(x, s)
            } else {
                Point2::new(s, x)
            }
        };
        let (p, q) = (
            surface.point(at(along.min())),
            surface.point(at(along.max())),
        );
        p.distance(q) <= tol
    })
}

/// The cell's value. Only a panic while held poisons it, and the search is then over.
fn lock<T>(cell: &Mutex<T>) -> MutexGuard<'_, T> {
    cell.lock().unwrap_or_else(PoisonError::into_inner)
}

impl CurveFn<2> for InverseSource<'_> {
    fn domain(&self) -> Extent1d {
        self.over
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    /// A procedural face's net holds its bound inside its box only, so its feet are taken
    /// there ([`Self::foot`]) and the fit keeps there too: a curve that leaves a corner along
    /// a side has its next pole on that side, and the fit's own error put it past it, where
    /// nothing is proved however short the spans (row `PF6493`). Not in a direction the net
    /// closes in, where the uv may run on across the seam.
    fn keeps_to(&self) -> [Option<Extent1d>; 2] {
        let boxed = matches!(self.surface, Surface::Procedural(_));
        [(ParamAxis::U, 0), (ParamAxis::V, 1)].map(|(axis, k)| {
            self.domain
                .get(k)
                .copied()
                .filter(|_| boxed && self.net.period(axis).is_none())
        })
    }

    /// The net's own weight at the edge's uv, a procedural face's the net its feet are found on.
    /// `None` for a net without weights, and where it does not stand above zero.
    fn weight(&self, t: f64) -> Option<f64> {
        if !self.net.is_rational() {
            return None;
        }
        let uv = self.eval(t);
        let side = if t < self.over.max() {
            Approach::Above
        } else {
            Approach::Below
        };
        let w = self.net.weight(uv, [side; 2]).ok()?;
        (w > 0.0 && w.is_finite()).then_some(w)
    }

    /// At a parameter, the nearest point's uv. The inverse is a search taken at points: over
    /// an interval or a jet it is NaN (no enclosure), which the plugged search never asks
    /// for (no end direction is held).
    fn eval<T: Trig>(&self, t: T) -> [T; 2] {
        let nan = [T::lift(f64::NAN), T::lift(f64::NAN)];
        let (a, b) = t.ends();
        if a != b || lock(&self.fault).is_some() {
            return nan;
        }
        let ends = (self.walk.first(), self.walk.last());
        let at = match ends {
            (Some(&(lo, uv)), _) if a == lo => Ok(uv),
            (_, Some(&(hi, uv))) if a == hi => Ok(uv),
            _ => self.foot(a, self.guess(a)),
        };
        match at {
            Ok(uv) => [T::lift(uv.x), T::lift(uv.y)],
            Err(e) => {
                lock(&self.fault).get_or_insert(e);
                nan
            }
        }
    }
}

/// `a` moved by whole periods `p` nearest `b`; `a` for no period.
fn nearest(a: f64, b: f64, p: f64) -> f64 {
    if p > 0.0 {
        a + p * ((b - a) / p).round()
    } else {
        a
    }
}

/// How far in `u` the limit `u` at `t`, an end on the axis (the azimuth of the curve's
/// tangent there), may stand from the true one, where the curve's direction there is good
/// to `slack` radians: the larger move of the limit's `u` with the direction turned `slack`
/// either way about the axis, each the period's copy nearest `u`. A turned direction the
/// chart cannot read is refused.
#[allow(clippy::too_many_arguments)]
fn limit_reach(
    curve: &Curve,
    chart: &Chart,
    axes: &Axes,
    t: f64,
    side: Approach,
    u: f64,
    slack: f64,
    period: f64,
) -> Result<f64, PcurveFitError> {
    let d = curve.jet::<1>(t, side).d[0];
    let sign = if matches!(side, Approach::Below) {
        -1.0
    } else {
        1.0
    };
    let (x, y) = (sign * d.dot(axes.x), sign * d.dot(axes.y));
    let mut reach: f64 = 0.0;
    for turn in [-slack, slack] {
        let a = fmath::atan2(y, x) + turn;
        let (sn, cs) = fmath::sin_cos(a);
        let q = chart.inverse(axes.o + axes.x * cs + axes.y * sn).x;
        if !q.is_finite() {
            return Err(PcurveFitError::NotFinite { at: t });
        }
        reach = reach.max((nearest(q, u, period) - u).abs());
    }
    Ok(reach)
}

/// Which spans of a fit search are proved, by its [`Proofs`].
#[derive(Clone, Copy, PartialEq, Eq)]
enum Proving {
    /// Every span ([`Proofs::Prove`]).
    Every,
    /// Only a span seen past half the aim: one seen within it states twice what was seen
    /// ([`Proofs::Defer`]).
    NearAim,
    /// Only a span seen within the aim but past half of it ([`Proofs::Sample`]): one seen
    /// within half the aim is taken on its samples, as the pin's `test_span_accuracy` takes
    /// a span, and states twice what was seen, as the fit then states twice the largest
    /// distance seen ([`sampled_stated`], the pin's `sampled_trim_raise_distance`); one seen
    /// past the aim is halved unproved (row PF5119).
    None,
}

/// How many samples a curve's least distance from a pole is first read at ([`PastPole::of`]).
const PAST_SAMPLES: u32 = 64;

/// The part of `r^2 / L` a fit may stand from the edge's foot at `r` from a pole
/// ([`PastPole`]). A fit that swings by `e` over a length `r` bends by some `40 e / r^2`; this keeps
/// that under `1 / L`.
const PAST_SHARE: f64 = 0.02;

/// A curve that passes a pole this many aims off it needs no rule but the aim: a fit within the aim
/// stands at most an eighth of a radian to the side of it, seen from the pole.
const PAST_AIMS: f64 = 8.0;

/// A pole of a NURBS face the curve fitted passes and does not run through (module docs, "Past a
/// pole"): where the image is held to the edge's foot, besides the aim. A sampled rule: whether it
/// is asked rests on a search of the curve's samples, a rounding guard and a local foot found.
#[derive(Clone, Copy, Debug)]
struct PastPole {
    /// The pole.
    at: Point3,
    /// The curve's reach from it, `L`.
    far: f64,
    /// How near the pole the rule is asked: past this it allows more than the aim.
    reach: f64,
}

impl PastPole {
    /// The poles of `face` that `curve` over `over` passes within [`PAST_AIMS`] aims of. One it runs
    /// into, or passes within the aim `within`, is left out: the edge is had to about the aim, so
    /// which way round such a pole it goes is not said, and no fit can be asked to follow it.
    // perf: PF7719: a pole of the face each fit, 65 points of the curve, and a search of one step
    // where one is near.
    fn of(
        face: &Surface,
        whole: Extent2d,
        curve: &Curve,
        over: Extent1d,
        within: f64,
    ) -> Vec<Self> {
        let sides = [
            (Boundary::UMin, whole.min()),
            (Boundary::UMax, whole.max()),
            (Boundary::VMin, whole.min()),
            (Boundary::VMax, whole.max()),
        ];
        let (lo, hi) = (over.min(), over.max());
        let param = |x: f64| lo * (1.0 - x) + hi * x;
        sides
            .into_iter()
            .filter(|&(side, _)| face.collapsed_side(side))
            .filter_map(|(_, corner)| {
                let at = face.point(corner);
                let from = |x: f64| (curve.point(param(x)) - at).length();
                let step = 1.0 / f64::from(PAST_SAMPLES);
                let read = |i: u32| from(f64::from(i) * step);
                let (mut far, mut near) = (0.0_f64, (f64::INFINITY, 0));
                for i in 0..=PAST_SAMPLES {
                    let d = read(i);
                    far = far.max(d);
                    if d < near.0 {
                        near = (d, i);
                    }
                }
                let reach = (within * far / PAST_SHARE).sqrt();
                let i = f64::from(near.1);
                let (mut a, mut b) = (((i - 1.0) * step).max(0.0), ((i + 1.0) * step).min(1.0));
                // The curve moves at most about a step of samples between two of them.
                let moved = (curve.point(param(b)) - curve.point(param(a))).length();
                if near.0 > reach + moved {
                    return None;
                }
                for _ in 0..PAST_SAMPLES {
                    let (p, q) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
                    if from(p) <= from(q) {
                        b = q;
                    } else {
                        a = p;
                    }
                }
                let least = from(0.5 * (a + b)).min(near.0);
                let rounding = 64.0 * f64::EPSILON * (at.to_vec().length() + far);
                let passes = least > within
                    && least < PAST_AIMS * within
                    && PAST_SHARE * least * least / far > rounding;
                passes.then_some(Self { at, far, reach })
            })
            .collect()
    }

    /// How far the image of a fit may stand from the edge's foot where the edge is at `q`; `None`
    /// where the aim alone says.
    fn allows(&self, q: Point3) -> Option<f64> {
        let r = (q - self.at).length();
        (r < self.reach).then(|| PAST_SHARE * r * r / self.far)
    }
}

/// The certificate: every span's 3-D gap between the surface at the fit and the edge.
struct EdgeGap<'a> {
    surface: &'a Surface,
    curve: &'a Curve,
    /// The width at which a bracket that straddles the aim ends ([`straddle`]).
    width: f64,
    /// The whole interval fitted (all pieces): what [`off_surface`] is asked over.
    over: Extent1d,
    /// Whether [`off_surface`] has been asked during the search ([`EdgeGap::stalls`]); it
    /// answered not off, or the search would have ended.
    asked: bool,
    /// The largest distance seen in the round before ([`EdgeGap::seen`]).
    last: f64,
    /// The preceding round's samples, on long fits without a pole to check.
    previous: Option<PreviousSamples>,
    /// The poles the edge passes near ([`PastPole`]).
    poles: Vec<PastPole>,
    /// How soon each span of a round turned down by [`PastPole`]'s rule is to be halved
    /// ([`Seen::rank`]).
    priorities: Option<Vec<f64>>,
    /// Which spans are proved ([`Proving`]).
    proving: Proving,
    /// Whether any round of the search deferred a span's proof: the fit returned is then
    /// [`FittedPcurve::deferred`] (said of the whole search, so a fit whose last round proved
    /// every span may still be marked deferred, never the other way).
    deferred: bool,
    /// The bends asked about; `None` on a surface with no pole.
    bend: Option<Bend>,
}

/// What a fit's image may not bend tighter than, on a surface with a pole.
///
/// Beside a pole the aim is a large part of the distance left to it, so a fit within the aim
/// may still turn on the spot there: a circle of the unit ball ending `1.6e-5` beside the
/// pole was fitted within `5e-6` of it by an image with a radius of `3e-5`, where the body's
/// check asks `1.1e-4`.
#[derive(Clone, Copy)]
struct Bend {
    /// The least radius of curvature a fit's image may have where the curve's own is larger.
    radius: f64,
    /// The rounds that may still be refused for a bend ([`BENT_ROUNDS`]).
    rounds: u32,
}

/// The least radius asked of a fit's image, in the check's own tolerances
/// ([`bounded_radius_tol`]) of the curve's box. The check takes the box of the trim's control
/// points, mapped to the surface at the trim's middle: on a ball up to half a turn each way,
/// `pi sqrt(2)` radii, where the curve's box may be little over one.
const BEND_ROOM: f64 = 4.0;

/// The rounds of one search that may be refused for a bend alone. A halving divides a fit's
/// error in the second derivative by about four, so a smooth curve is followed in a few; a
/// joint of a NURBS curve too slight to be cut at bends every fit across it, and the search
/// then ends on the distance alone.
const BENT_ROUNDS: u32 = 32;

impl Bend {
    fn of(curve: &Curve, surface: &Surface, over: Extent1d) -> Option<Self> {
        surface.pole_lines().iter().flatten().next()?;
        let seen = (0..=SEEN_OFF).map(|i| {
            let s = f64::from(i) / f64::from(SEEN_OFF);
            curve.point(over.min() * (1.0 - s) + over.max() * s)
        });
        let size = Extent3d::hull(seen).map_or(f64::INFINITY, |b| {
            fmath::hypot(fmath::hypot(b.x_length(), b.y_length()), b.z_length())
        });
        Some(Self {
            radius: BEND_ROOM * bounded_radius_tol(size, over.max() - over.min()),
            rounds: BENT_ROUNDS,
        })
    }
}

/// The radius of curvature of a curve with derivatives `d1` and `d2`.
fn radius(d1: Vec3, d2: Vec3) -> f64 {
    let speed = d1.length();
    speed * speed * speed / d1.cross(d2).length()
}

/// The samples inside each span at which a round is first looked at.
const SEEN: u32 = 16;

/// The samples inside each knot span of a NURBS edge curve within a span about to be deferred
/// ([`EdgeGap::seen_in_curve_spans`]): the pin's `TRIM_GAP_SPAN_SAMPLES` (`sampled_trim_gap`,
/// `topology/edgeuse/p3.rs`), which samples each knot span of the trim and of a B-spline edge
/// curve besides even pieces of the whole interval.
const SEEN_PER_CURVE_SPAN: u32 = 4;

/// What the samples of a span saw ([`EdgeGap::seen`]).
#[derive(Clone, Copy, Debug)]
struct Seen {
    /// The largest distance seen: one the span is known to reach.
    reach: f64,
    /// The parameter it was seen at.
    at: f64,
    /// How far past what it may be the span is, in parts of the aim: `reach`, or beside a pole the
    /// edge passes ([`PastPole`]) the aim as many times over as a point is off the edge's foot by
    /// more than it may be, if that is more. For ranking alone: no distance.
    rank: f64,
}

/// The parameters used by [`EdgeGap::seen`], in order.
fn sample_parameters(span: Extent1d) -> impl Iterator<Item = f64> {
    (1..=SEEN).map(move |i| {
        let s = (f64::from(i) - 0.5) / f64::from(SEEN);
        span.min() * (1.0 - s) + span.max() * s
    })
}

/// Leave ordinary short fits alone. By this many spans the search often changes
/// only a small part of the fit in one round.
const KEEP_FROM: usize = 64;

/// One round of the same edge on the same face. A halving often leaves most pieces
/// of a long fit unchanged, even though the whole curve was fitted anew.
struct PreviousSamples {
    fit: Arc<NurbsCurve<2>>,
    spans: Vec<(Extent1d, Seen)>,
}

impl PreviousSamples {
    /// The inputs to a polynomial [`NurbsCurve::point`] on this piece. For span `i`
    /// the basis reads `p` knots on each side and the sum reads controls `i-p` through `i`.
    fn inputs(fit: &NurbsCurve<2>, span: Extent1d) -> Option<impl Iterator<Item = u64> + '_> {
        let i = fit.knot_vector().span(span.min(), Approach::Above).ok()?;
        let p = fit.degree();
        let knots = fit.knots();
        if fit.is_rational() || *knots.get(i)? > span.min() || *knots.get(i + 1)? < span.max() {
            return None;
        }
        let window = knots.get(i + 1 - p..=i + p)?;
        let points = fit.points().get(i - p..=i)?;
        Some(
            window
                .iter()
                .chain(points.iter().flatten())
                .map(|x| x.to_bits()),
        )
    }

    fn get(&self, fit: &NurbsCurve<2>, span: Extent1d) -> Option<Seen> {
        let i = self.spans.partition_point(|(s, _)| s.min() < span.min());
        let &(old, seen) = self.spans.get(i)?;
        // The same endpoints give the same parameters. Check the rounded values too:
        // one rounded onto the upper knot can read the *next* piece.
        if old.min().to_bits() != span.min().to_bits()
            || old.max().to_bits() != span.max().to_bits()
            || fit.degree() != self.fit.degree()
            || !sample_parameters(span).all(|t| span.min() <= t && t < span.max())
        {
            return None;
        }
        Self::inputs(fit, span)?
            .eq(Self::inputs(&self.fit, span)?)
            .then_some(seen)
    }
}

impl EdgeGap<'_> {
    /// The largest distance seen at [`SEEN`] points inside `span` between the surface at
    /// the pcurve and the edge, less its rounding, and how the span ranks ([`Seen`]).
    fn seen(
        &self,
        pcurve: &Curve2,
        span: &Extent1d,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Seen, PcurveFitError> {
        stop.check().map_err(|_| PcurveFitError::Stopped)?;
        budget
            .charge(u64::from(SEEN))
            .map_err(PcurveFitError::Exhausted)?;
        if let Some(previous) = &self.previous
            && let Curve2::Nurbs(fit) = pcurve
            && let Some(seen) = previous.get(fit, *span)
        {
            return Ok(seen);
        }
        let mut most = (0.0_f64, span.min());
        let mut rank = 0.0_f64;
        for t in sample_parameters(*span) {
            let (p, q) = (self.surface.point(pcurve.point(t)), self.curve.point(t));
            let d = (p - q).length();
            if d.is_finite() && d - point_rounding(p, q) > most.0 {
                most = (d - point_rounding(p, q), t);
            }
            // perf: PF7719: a foot a sample beside a pole the edge passes, and the halvings there.
            for may in self.poles.iter().filter_map(|x| x.allows(q)) {
                let Surface::Nurbs(n) = self.surface else {
                    continue;
                };
                if let Some((uv, _)) = local_foot(n, q, pcurve.point(t), budget, stop)? {
                    let off = (self.surface.point(uv) - p).length();
                    if off > may {
                        rank = rank.max(within * (off / may));
                    }
                }
            }
        }
        Ok(Seen {
            reach: most.0,
            at: most.1,
            rank: rank.max(most.0),
        })
    }

    /// Whether the image of `pcurve` is seen in `span` to have a radius of curvature under
    /// `least` and under half the curve's own: a bend the fit made. Read at
    /// [`EdgeGap::seen`]'s points and at both ends, where a cubic's second derivative is
    /// largest.
    fn bent(
        &self,
        pcurve: &NurbsCurve<2>,
        span: &Extent1d,
        least: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, PcurveFitError> {
        stop.check().map_err(|_| PcurveFitError::Stopped)?;
        budget
            .charge(u64::from(SEEN) + 2)
            .map_err(PcurveFitError::Exhausted)?;
        let inner = (1..=SEEN).map(|i| {
            let s = (f64::from(i) - 0.5) / f64::from(SEEN);
            (span.min() * (1.0 - s) + span.max() * s, Approach::Above)
        });
        let ends = [(span.min(), Approach::Above), (span.max(), Approach::Below)];
        for (t, side) in ends.into_iter().chain(inner) {
            let Ok([uv, d1, d2]) = pcurve.derivs::<3>(t, side) else {
                continue;
            };
            let jet = self
                .surface
                .jet::<2>(Point2::new(uv[0], uv[1]), [Approach::Above; 2]);
            let (Some(su), Some(sv), Some(suu), Some(suv), Some(svv)) = (
                jet.get(1, 0),
                jet.get(0, 1),
                jet.get(2, 0),
                jet.get(1, 1),
                jet.get(0, 2),
            ) else {
                continue;
            };
            let first = su * d1[0] + sv * d1[1];
            let second = suu * (d1[0] * d1[0])
                + suv * (2.0 * d1[0] * d1[1])
                + svv * (d1[1] * d1[1])
                + su * d2[0]
                + sv * d2[1];
            let r = radius(first, second);
            if r >= least {
                continue;
            }
            let own = self.curve.jet::<2>(t, side).d;
            if r < 0.5 * radius(own[0], own[1]) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The largest distance seen, as [`EdgeGap::seen`], at [`SEEN_PER_CURVE_SPAN`] points
    /// inside each knot span of a NURBS edge curve within `span`; `0` where the curve is no
    /// NURBS or has no knot inside `span` (the even samples see that span). Asked only of a
    /// span about to state twice what was seen under [`Proofs::Defer`]: there the samples
    /// stand in for the span's proof, and a fit's distance from its curve swings once or twice
    /// in each of the curve's spans, so even samples of a fit span holding many of them step
    /// past the peaks, as the pin's `sampled_trim_gap` says of its own samples (PF3140: a
    /// one-span cubic pcurve of a crease met at stations, 26 curve spans under it, was seen
    /// at `1.0e-4`, stated `2.0e-4` and stood `7.5e-4` off its edge between the samples).
    // perf: under Defer, 4 points per knot span of a NURBS edge curve inside each span about
    // to be deferred, each round.
    fn seen_in_curve_spans(
        &self,
        pcurve: &Curve2,
        span: &Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, PcurveFitError> {
        let Curve::Nurbs(n) = self.curve else {
            return Ok(0.0);
        };
        let (lo, hi) = (span.min(), span.max());
        let mut breaks = vec![lo];
        breaks.extend(n.knots().iter().copied().filter(|&k| lo < k && k < hi));
        breaks.push(hi);
        breaks.dedup();
        if breaks.len() <= 2 {
            return Ok(0.0);
        }
        stop.check().map_err(|_| PcurveFitError::Stopped)?;
        let pieces = u64::try_from(breaks.len() - 1).unwrap_or(u64::MAX);
        budget
            .charge(pieces.saturating_mul(u64::from(SEEN_PER_CURVE_SPAN)))
            .map_err(PcurveFitError::Exhausted)?;
        let mut most = 0.0_f64;
        for w in breaks.windows(2) {
            let &[a, b] = w else { continue };
            for i in 1..=SEEN_PER_CURVE_SPAN {
                let s = (f64::from(i) - 0.5) / f64::from(SEEN_PER_CURVE_SPAN);
                let t = a * (1.0 - s) + b * s;
                let (p, q) = (self.surface.point(pcurve.point(t)), self.curve.point(t));
                let d = (p - q).length();
                if d.is_finite() {
                    most = most.max(d - point_rounding(p, q));
                }
            }
        }
        Ok(most)
    }

    /// [`off_surface`]'s refusal where a round is seen past the aim, by less than
    /// [`CLOSE`] of it and no less than the round before (the halving gained nothing), at a
    /// parameter `t` where the edge itself is
    /// off the surface past it (the fit's image there no nearer the edge than the surface
    /// is, so no halving brings the span within): the search would halve about that point
    /// to its cap or its rounding (PF2028, SD208). The edge's point is first looked at against the surface's point nearest it
    /// (Newton from the fit's foot on a NURBS face, the closed form on an analytic one; a
    /// procedural face is not looked at); only where that point is farther than the aim is
    /// [`off_surface`] asked, over the whole interval, and at most once a search: an edge
    /// not off is fitted on as before.
    // perf: one foot a round that gained nothing, and at most one gap search a fit, only where
    // the edge is seen off past the aim (the search ended short and asked the same gap after
    // it before).
    fn stalls(
        &mut self,
        pcurve: &Curve2,
        t: f64,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), PcurveFitError> {
        if self.asked {
            return Ok(());
        }
        let p = self.curve.point(t);
        let foot = match self.surface {
            Surface::Nurbs(n) => local_foot(n, p, pcurve.point(t), budget, stop)?.map(|f| f.1),
            Surface::Procedural(_) => None,
            s => {
                Some((s.point(s.invert(p, None, None, budget, stop)?.into_foot().at) - p).length())
            }
        };
        if !foot.is_some_and(|d| d > within * (1.0 - AT_AIM)) {
            return Ok(());
        }
        self.asked = true;
        off_surface(self.curve, self.over, self.surface, within, budget, stop)
    }
}

/// A round left unproved: each span keeps the distance it is known to reach.
fn unproved(seen: Vec<f64>) -> Vec<Certified> {
    seen.into_iter()
        .map(|lower| Certified {
            bound: f64::INFINITY,
            lower,
            method: Method::Interval,
            floor: false,
        })
        .collect()
}

impl SpanCertificate<2> for EdgeGap<'_> {
    type Error = PcurveFitError;

    fn certify(
        &mut self,
        fit: &NurbsCurve<2>,
        spans: &[Extent1d],
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Certified>, PcurveFitError> {
        let pcurve = Curve2::Nurbs(Arc::new(fit.clone()));
        // perf: keep samples only on long net fits. Beside a pole a sample can
        // call local_foot, which has its own charges and stop checks.
        let mut next = match &pcurve {
            Curve2::Nurbs(n)
                if spans.len() >= KEEP_FROM
                    && self.poles.is_empty()
                    && matches!(self.surface, Surface::Nurbs(_))
                    && !n.is_rational() =>
            {
                Some(PreviousSamples {
                    fit: Arc::clone(n),
                    spans: Vec::with_capacity(spans.len()),
                })
            }
            _ => None,
        };
        // A round some span of which is seen past the aim at a sample is not the last: the
        // search halves the span seen furthest past, so the round is not certified (its
        // bounds are left infinite, which they are).
        let mut seen = Vec::with_capacity(spans.len());
        let mut ranks = Vec::with_capacity(spans.len());
        let mut worst = (f64::NEG_INFINITY, 0.0);
        for span in spans {
            let s = self.seen(&pcurve, span, within, budget, stop)?;
            if let Some(round) = &mut next {
                round.spans.push((*span, s));
            }
            if s.reach > worst.0 {
                worst = (s.reach, s.at);
            }
            seen.push(s.reach);
            ranks.push(s.rank);
        }
        self.previous = next;
        // A round seen past the aim by less than [`CLOSE`] of it, and no less than the round
        // before: the halving gained nothing there, so the edge itself may be off past the
        // aim (a fit far past it is still being refined).
        let stalled = worst.0 > within && worst.0 <= within * (1.0 + CLOSE) && worst.0 >= self.last;
        self.last = worst.0;
        if stalled {
            self.stalls(&pcurve, worst.1, within, budget, stop)?;
        }
        // A round some span of which swings beside a pole ([`PastPole`]) is not the last either: it
        // is left unproved the same way, its spans keep what they are known to reach, and which
        // one is halved is told apart from that.
        let swings = ranks.iter().any(|&r| r > within);
        self.priorities = swings.then_some(ranks);
        if worst.0 > within || swings {
            return Ok(unproved(seen));
        }
        // Seen within the aim, but bending where the curve does not: not the last either. The
        // widest of the bent spans and their neighbours is halved: a fit's ripple comes from a
        // wide span and bends tightest in the narrow ones beside it, where halving the bent
        // span itself moves the bend along and never ends it.
        if let Some(Bend { radius, rounds }) = self.bend
            && rounds > 0
            && fit.points().len() < MAX_CONTROL_POINTS
        {
            let bent = spans
                .iter()
                .map(|span| self.bent(fit, span, radius, budget, stop))
                .collect::<Result<Vec<_>, _>>()?;
            if bent.contains(&true) {
                self.bend = Some(Bend {
                    radius,
                    rounds: rounds - 1,
                });
                let beside = |k: usize| {
                    let near = k.saturating_sub(1)..bent.len().min(k + 2);
                    bent.get(near).is_some_and(|b| b.contains(&true))
                };
                let whole = self.over.max() - self.over.min();
                self.priorities = Some(
                    spans
                        .iter()
                        .zip(&seen)
                        .enumerate()
                        .map(|(k, (span, &d))| {
                            if beside(k) {
                                within * (1.0 + (span.max() - span.min()) / whole)
                            } else {
                                d
                            }
                        })
                        .collect(),
                );
                return Ok(unproved(seen));
            }
        }
        // Within the aim, or past it, or straddling it in a bracket an eighth of it wide (or
        // less, [`straddle`]):
        // a straddling span is halved, not refined to the rounding. A span decided past
        // keeps the lower end, which ranks it (its upper end may be left infinite).
        let aim = Aim::Decide {
            allowance: within,
            width: self.width,
        };
        // The spans are proved nearest the aim first (by what the samples saw, the first of
        // equals first). One not proved within it makes the round not the last, so the rest
        // are left unproven (infinite), ranked by what was seen: the search halves the span
        // known to reach furthest (BO24b; the trait allows it).
        let mut order: Vec<(usize, f64)> = seen.iter().copied().enumerate().collect();
        order.sort_by(|&(i, a), &(j, b)| b.total_cmp(&a).then(i.cmp(&j)));
        let mut out = unproved(seen);
        // perf: neighbouring spans often lie on the same knot cell.
        // Build its Bernstein net once for the whole round.
        let mut gap = span_gaps(self.surface, &pcurve, self.curve, aim);
        for (k, at) in order {
            let (Some(span), Some(slot)) = (spans.get(k), out.get_mut(k)) else {
                continue;
            };
            // Sample: a span is taken on its samples (the pin's `test_span_accuracy`) and
            // states twice what was seen, where that is within the aim (the pin's
            // `sampled_trim_raise_distance` leaves `2 s` on the trim; [`sampled_stated`] adds
            // the pin's samples of the whole trim). A span seen past the aim is known to
            // reach past it and is halved unproved. One seen within the aim but `2 s` past
            // it is proved as under Prove (row PF5119): the pin would raise the edge's
            // tolerance to `2 s` there, which a Boolean refuses (D10), while the proof finds
            // it within the aim, as Defer and Prove do. Decided from the samples up front,
            // never after a refusal.
            if self.proving == Proving::None {
                if 2.0 * at <= within {
                    self.deferred = true;
                    *slot = Certified {
                        bound: 2.0 * at,
                        lower: at,
                        method: Method::Interval,
                        floor: false,
                    };
                    continue;
                }
                if at > within {
                    continue;
                }
            }
            // Fast mode: twice the distance seen, where that is within the aim, is stated
            // and the proof skipped (the pin's `sampled_trim_raise_distance`, which leaves
            // `2 s`: MEASURED, not a bound). A span seen nearer the aim is proved as under
            // Prove, so no span is halved that Prove would not halve on its samples alone.
            // A span about to be deferred is first looked at inside each knot span of the
            // edge curve too ([`EdgeGap::seen_in_curve_spans`]), as the pin samples a trim.
            let at = if self.proving == Proving::NearAim && 2.0 * at <= within {
                at.max(self.seen_in_curve_spans(&pcurve, span, budget, stop)?)
            } else {
                at
            };
            if self.proving == Proving::NearAim && 2.0 * at <= within {
                self.deferred = true;
                *slot = Certified {
                    bound: 2.0 * at,
                    lower: at,
                    method: Method::Interval,
                    floor: false,
                };
                continue;
            }
            // The lower end is the larger of the bracket's and the samples' (each a distance
            // the span is known to reach). A straddling bracket's lower end may be under what
            // was seen; ranked by it, the span not proved within would lose to the spans left
            // unproven (ranked by what was seen on them), and the search would halve one of
            // those to the rounding, never this one (PF1905). Where the samples stand above the
            // proved upper end, the rest is their own rounding: the image's parameter is rounded
            // too, and on a net that runs far to a step of it that is more than
            // [`point_rounding`] allows (PF9321). So `lower` only ranks the spans to halve: a
            // sample held under the upper end does not prove that the largest distance reaches
            // it, and the bracket's own lower end alone is a distance proved to be reached.
            *slot = match gap(span, budget, stop) {
                Ok(b) => Certified {
                    bound: b.upper(),
                    lower: b.lower().max(at).min(b.upper()),
                    method: Method::Interval,
                    floor: false,
                },
                Err(GapError::Undecided {
                    reached,
                    why: Short::Precision,
                }) => Certified {
                    bound: reached.upper(),
                    lower: reached.lower().max(at).min(reached.upper()),
                    method: Method::Interval,
                    floor: true,
                },
                Err(e) => return Err(e.into()),
            };
            if slot.bound > within {
                break;
            }
        }
        Ok(out)
    }

    fn priorities(&mut self) -> Option<Vec<f64>> {
        self.priorities.take()
    }
}

#[cfg(test)]
#[path = "fit_pcurve_tests.rs"]
mod tests;
