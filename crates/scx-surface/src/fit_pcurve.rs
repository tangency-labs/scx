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
//!   An end on the axis (a sphere's pole, a cone's apex) takes the angle's limit along the
//!   curve there, the azimuth of the curve's tangent leaving the axis into the interval.
//! - **The fit**: FT3's halving search ([`fit_within_by`]) samples that source in uv and
//!   fits it by least squares at the edge's parameters, one knot a round at the middle of
//!   the worst span. It is cut first at the uv's kinks, where the uv is less smooth than
//!   the fit: the curve's knots of low continuity and, on a NURBS face, where the curve
//!   crosses the face's knot lines of low continuity or its seam. Each piece is fitted on
//!   its own and the pieces joined, C0 at each kink (`fit_by_pieces`).
//! - **The acceptance**: every span of every fit is certified by [`pcurve_edge_gap`] (in
//!   closed form on a NURBS face), the distance in 3-D between the surface's point at the
//!   fit and the edge's point at the same parameter, to the aim. A fit is returned only when
//!   every span is within it ([`Ended::Within`]); otherwise [`PcurveFitError::Missed`] holds
//!   the last fit made. Under [`Proofs::Defer`] (research 99, fast mode, `PF2481`) a span
//!   whose sampled distance is at most half the aim states twice that distance and skips the
//!   proof, as the pin's "Certify geometry" off takes `2 s` for a trim's gap
//!   (`sampled_trim_raise_distance`); the fit is then [`FittedPcurve::deferred`].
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

use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use scx_curve::{Chart, Curve, Curve2, OnChart};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Method, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::trig::Trig;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::fit::{
    CLOSE, Certified, CurveFn, Ended, FitAim, FitError, Fitted, MAX_CONTROL_POINTS, SpanBound,
    SpanCertificate, fit_within_by, fit_within_most_by,
};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis};

use crate::common::Axes;
use crate::gap::{Aim, Bracket, GapError, Short, curve_surface_gap, pcurve_edge_gap};
use crate::nurbs_invert::{invert, local_foot};
use crate::pcurve::{
    DENSE, PcurveError, axis_crossing, coord, in_window, pcurve_of, step, walk_samples,
};
use crate::{NetProof, Surface, SurfaceError};

/// The degree a pcurve is fitted at unless the caller asks for another.
pub const PCURVE_DEGREE: usize = 3;

/// The halvings the walk takes into an end on the axis before it takes the angle's limit
/// there.
const POLE_APPROACH: i32 = 8;

/// What a fitted pcurve is asked for.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PcurveAim {
    /// The largest distance, in mm, between the surface's point at the pcurve and the
    /// edge's point at the same parameter: finite and above zero.
    pub within: f64,
    /// The fit's degree, `1..=MAX_DEGREE` ([`PCURVE_DEGREE`] unless asked otherwise).
    pub degree: usize,
    /// Whether every span's gap is proved ([`Proofs::Prove`], the default) or a span seen
    /// well within the aim may state twice what was seen ([`Proofs::Defer`]).
    pub proofs: Proofs,
}

impl PcurveAim {
    /// A fit to `within` mm at [`PCURVE_DEGREE`].
    #[must_use]
    pub const fn within(within: f64) -> Self {
        Self {
            within,
            degree: PCURVE_DEGREE,
            proofs: Proofs::Prove,
        }
    }

    /// This aim with its spans' gaps proved or deferred as `proofs` asks.
    #[must_use]
    pub const fn with_proofs(mut self, proofs: Proofs) -> Self {
        self.proofs = proofs;
        self
    }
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
    /// [`Proofs::Defer`]: twice the largest distance seen at [`SEEN`] points, at most the
    /// aim. Its `bound` and that span's are then estimates, not bounds (the pin's sampled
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
    /// The curve's certified distance from the surface is past the aim, or equal to it within
    /// a millionth of it: no pcurve can be proved within it.
    OffSurface {
        /// The distance's bracket.
        bracket: Bracket,
    },
    /// The face is a procedural surface whose net is not certified within less than the aim
    /// of it ([`Procedural::proof`](crate::Procedural::proof)), or whose whole-surface gap
    /// is not built ([`GapError::Procedural`]).
    ProceduralFace,
    /// On a NURBS face, the uv of the curve's nearest point jumps at `at`: the curve crosses
    /// the face's seam (where a closed face's uv meets itself) or a degenerate edge there,
    /// or its nearest point moves to another sheet. The caller splits the edge at `at`.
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
                "curve is at least {} mm from the surface, past the aim",
                bracket.lower()
            ),
            Self::ProceduralFace => {
                f.write_str("procedural face whose net is not certified under the aim")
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
            Self::Exhausted(_) => f.write_str("pcurve fit ran out of budget"),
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
/// the aim from the surface; [`PcurveFitError::CrossesPole`], [`PcurveFitError::WideBand`],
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
        defer: matches!(aim.proofs, Proofs::Defer),
        deferred: false,
    };
    let kinks = curve_kinks(curve, over, aim.degree);
    let net = match surface {
        Surface::Nurbs(n) => Some(&**n),
        _ => net,
    };
    let fitted = match (net, surface.chart()) {
        (_, Some(chart)) => {
            let source = UvSource::new(curve, surface, chart, over, (tol, res.zone().mm()))?;
            let may = !kinks.is_empty();
            fit_by_pieces(&source, may, || Ok(kinks), &fit_aim, &mut gap, budget, stop)?
        }
        (Some(n), None) => {
            // A foot within the aim of the curve is one the fit may run through (row SD157).
            let near = tol.max(within * (1.0 - AT_AIM));
            let source = InverseSource::new(curve, surface, n, over, (tol, near), budget, stop)?;
            let lines = InverseSource::lines(n, &source.period, aim.degree);
            let may = !kinks.is_empty() || lines.iter().any(|l| !l.is_empty());
            let all = || {
                let on_face = source.kinks(n, &lines)?;
                Ok(kinks.into_iter().chain(on_face).collect())
            };
            let fitted = fit_by_pieces(&source, may, all, &fit_aim, &mut gap, budget, stop);
            // The inversions' work, charged once the fit is made (its samples cannot
            // charge the caller's budget as they go).
            let (fault, used) = source.finish();
            if let Some(e) = fault {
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

/// Kinks closer than this part of the interval to each other or to its ends are taken as one
/// (the nearer end, or the first): a piece needs room for its samples, and a kink that close
/// to a piece's end costs its fit next to nothing.
const KINK_ROOM: f64 = 1e-6;

/// The parameters inside `over` at which the curve is less smooth than a fit of degree `p`
/// (`C^(p-1)`): a NURBS curve's knots of multiplicity `m` on degree `q` with `q - m < p - 1`.
fn curve_kinks(curve: &Curve, over: Extent1d, p: usize) -> Vec<f64> {
    let Curve::Nurbs(n) = curve else {
        return Vec::new();
    };
    let (lo, hi) = (over.min(), over.max());
    let kv = n.knot_vector();
    let mut out: Vec<f64> = Vec::new();
    for &k in n.knots() {
        if lo < k && k < hi && out.last() != Some(&k) && n.degree() + 1 < kv.multiplicity(k) + p {
            out.push(k);
        }
    }
    out
}

/// A source over one piece of its domain, between two kinks.
struct Piece<'s, S> {
    source: &'s S,
    over: Extent1d,
    breaks: Vec<f64>,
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
}

/// [`fit_within_by`] of `source`, cut first at its kinks where it `may` have any. The whole
/// interval is fitted with one span first, and returned where that is within the aim (the
/// search's own first round). Otherwise the `kinks` are found, and each piece between two is
/// fitted on its own and the fits joined end to end, C0 at each kink (a knot of multiplicity `p`). A
/// fit `C^(p-1)` across a point where the uv is less smooth needs ever shorter spans about
/// it, each halving one more round of the whole search; between kinks the uv is smooth and
/// takes few. Both pieces at a kink hold the source's one point there, so the joined curve
/// is each piece's fit on its own interval and every span keeps its certificate.
///
/// Kinks within [`KINK_ROOM`] of the interval's width of an end or of the last one kept are
/// dropped. Where a piece's end points differ (a source whose point at a parameter is not the
/// same bits twice), or the pieces would need more control points than one fit may have, the
/// whole interval is fitted at once instead.
fn fit_by_pieces<S: CurveFn<2>>(
    source: &S,
    may: bool,
    kinks: impl FnOnce() -> Result<Vec<f64>, PcurveFitError>,
    aim: &FitAim<2>,
    gap: &mut EdgeGap<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Fitted<2>, PcurveFitError> {
    if !may {
        return fit_within_by(source, aim, gap, budget, stop);
    }
    // The whole interval's first round, one span: where it is within the aim the search
    // would end there too, so no kink is looked for.
    let one = fit_within_most_by(source, aim, aim.degree + 1, gap, budget, stop)?;
    if one.ended == Ended::Within {
        return Ok(one);
    }
    let mut kinks = kinks()?;
    let over = source.domain();
    let (lo, hi) = (over.min(), over.max());
    let room = KINK_ROOM * (hi - lo);
    kinks.sort_by(f64::total_cmp);
    let mut ends = vec![lo];
    for k in kinks {
        if ends.last().is_some_and(|&e| k - e > room) && hi - k > room {
            ends.push(k);
        }
    }
    ends.push(hi);
    if ends.len() == 2 || (ends.len() - 1) * (aim.degree + 1) > MAX_CONTROL_POINTS {
        return fit_within_by(source, aim, gap, budget, stop);
    }
    let mut whole: Option<Fitted<2>> = None;
    for w in ends.windows(2) {
        let &[a, b] = w else {
            continue;
        };
        let Some(piece_over) = Extent1d::new(a, b) else {
            return Err(PcurveFitError::Defect {
                reason: "the kinks kept increase strictly",
            });
        };
        let piece = Piece {
            source,
            over: piece_over,
            breaks: source
                .breaks()
                .iter()
                .copied()
                .filter(|&t| a < t && t < b)
                .collect(),
        };
        let fit = fit_within_by(&piece, aim, gap, budget, stop)?;
        whole = Some(match whole {
            None => fit,
            Some(last) => {
                let Ok(curve) = last.curve.joined(&fit.curve, 0.0) else {
                    return fit_within_by(source, aim, gap, budget, stop);
                };
                let ended = if last.ended != Ended::Within {
                    last.ended
                } else if curve.points().len() > MAX_CONTROL_POINTS {
                    Ended::Cap
                } else {
                    fit.ended
                };
                let mut spans = last.spans;
                spans.extend(fit.spans);
                Fitted {
                    curve,
                    spans,
                    bound: last.bound.max(fit.bound),
                    fits: last.fits + fit.fits,
                    start: None,
                    end: None,
                    ended,
                    deferred: last.deferred.or(fit.deferred),
                }
            }
        });
    }
    whole.ok_or(PcurveFitError::Defect {
        reason: "an interval has at least one piece",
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
/// On a NURBS face each point after the first is first tried by Newton from the last one's
/// foot ([`local_foot`]): a point of the face within `within` answers "not off" for the
/// nearest one too, so only a point it does not settle runs the global search.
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
        let foot = match (surface, last) {
            (Surface::Nurbs(n), Some(start)) => match local_foot(n, p, start, budget, stop) {
                Err(_) => return None,
                Ok(Some((uv, d))) if d <= within => {
                    last = Some(uv);
                    most = most.max(d);
                    continue;
                }
                Ok(_) => invert(n, p, None, None, budget, stop),
            },
            (Surface::Nurbs(n), None) => invert(n, p, None, None, budget, stop),
            _ => surface.invert(p, None, None, budget, stop),
        };
        let Ok(foot) = foot else {
            return None;
        };
        let at = foot.into_foot().at;
        last = Some(at);
        let d = (surface.point(at) - p).length();
        if d > within {
            return None;
        }
        most = most.max(d);
    }
    Some(most)
}

/// [`PcurveFitError::OffSurface`] for a curve off the surface by `within` ([`AT_AIM`]) or more
/// over `over`, as no pcurve's image is nearer the curve than the surface is; `Ok` otherwise
/// (on it, or undecided at the rounding).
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
        let along = |a: scx_num::vector3d::Vec3| d[0] * l(a.x) + d[1] * l(a.y) + d[2] * l(a.z);
        let (px, py) = (along(x), along(y));
        let rho = (px * px + py * py).sqrt();
        let k = self.slope;
        (v + l(k) * (rho - l(self.radius))) / l(1.0 + k * k)
    }
}

impl UvSource {
    fn new(
        curve: &Curve,
        surface: &Surface,
        chart: Chart,
        over: Extent1d,
        (tol, zone): (f64, f64),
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
        let on_axis = [axis && off_axis(lo) <= tol, axis && off_axis(hi) <= tol];
        if axis && let Some(at) = axis_crossing(&ts, &points, &axes, off_axis, tol) {
            return Err(PcurveFitError::CrossesPole { at });
        }
        let periods = chart.periods();
        let windows = [surface.domain().u, surface.domain().v];
        let first = chart.inverse(curve.point(lo));
        let mut start = [first.x, first.y];
        if on_axis[0] {
            start[0] = limit_u(curve, &chart, &axes, lo, Approach::Above)?;
        }
        for ((s, w), p) in start.iter_mut().zip(windows).zip(periods) {
            if p.is_some() {
                *s = in_window(*s, w);
            }
        }
        let last = if on_axis[1] { DENSE - 2 } else { DENSE - 1 };
        // The spline's knots are visited as well as the samples (PF1732).
        let mut walk = walk_samples(
            &chart,
            curve,
            periods,
            (lo, start),
            ts.iter().copied().zip(points).take(last + 1).skip(1),
        );
        if on_axis[1] {
            // Into the end by halvings, then the angle's limit there, the period's copy
            // nearest the last.
            let from = walk.last().map_or(lo, |w| w.0);
            for k in 1..=POLE_APPROACH {
                let t = hi - (hi - from) * fmath::powi(0.5, k);
                let (t0, at0) = walk.last().copied().unwrap_or((lo, start));
                if t > t0 {
                    step(
                        &chart,
                        curve,
                        periods,
                        (t0, at0),
                        (t, curve.point(t)),
                        0,
                        &mut walk,
                    );
                }
            }
            let (_, prev) = walk.last().copied().unwrap_or((lo, start));
            let raw = chart.inverse(curve.point(hi));
            let mut at = [limit_u(curve, &chart, &axes, hi, Approach::Below)?, raw.y];
            for ((a, &b), p) in at.iter_mut().zip(&prev).zip(periods) {
                if let Some(p) = p {
                    *a = nearest(*a, b, p);
                }
            }
            walk.push((hi, at));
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
            breaks.sort_unstable_by(f64::total_cmp);
        }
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
            cone,
        })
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
                    match &self.cone {
                        Some(cone) => [p.x, cone.v(t, p.y)],
                        None => [p.x, p.y],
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
        over: Extent1d,
        (tol, near): (f64, f64),
        budget: &Budget,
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
        let mut source = Self {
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
            budget: Mutex::new(Budget::new(budget.remaining())),
            stop,
            fault: Mutex::new(None),
        };
        source.walk()?;
        Ok(source)
    }

    /// The inversions' first failure and their work.
    fn finish(&self) -> (Option<PcurveFitError>, u64) {
        (lock(&self.fault).take(), lock(&self.budget).used())
    }

    /// The uv of the curve's nearest point at `t`, from `near`, each coordinate on a seam
    /// taken as the copy nearest `near`'s, and a coordinate [`Held`] near an end taken as
    /// held.
    fn foot(&self, t: f64, near: Option<Point2>) -> Result<Point2, PcurveFitError> {
        let uv = self.nearest_foot(t, near)?;
        Ok(self.holding(t, uv, near))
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
        let local = match start {
            Some(start) => local_foot(n, q, start, budget, self.stop)?,
            None => None,
        };
        let uv = match local {
            Some((uv, d))
                if (d <= self.tol && !self.on_seam(uv)) || (d <= self.near && self.inside(uv)) =>
            {
                uv
            }
            _ => invert(n, q, start, None, budget, self.stop)?.into_foot().at,
        };
        if !(uv.x.is_finite() && uv.y.is_finite()) {
            return Err(PcurveFitError::NotFinite { at: t });
        }
        let uv = near.map_or(uv, |near| self.seam_nearest(uv, near));
        // A procedural face's net holds its bound inside its box only: a foot past the box
        // (a curve along the box's edge, a rounding off it) is taken on the edge. In a
        // coordinate in which the net records a period, only where the edge is a foot too
        // (under half a period off, its point within `tol` of the curve's): otherwise the
        // foot was moved by whole periods to the walk's copy as the curve runs on across the
        // seam, the same point of the net, and is kept (PF3016: a section round a coil's tube,
        // walked down from the seam, was held on the seam at every sample and jumped half a
        // turn).
        // perf: one surface point, only where a periodic coordinate is past the box.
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
                    self.surface.point(e).distance(q) <= self.tol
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
            if closed && (*x == on || (on != to && self.on_line(uv, k, on))) {
                *x = to;
            }
        }
        Point2::new(c[0], c[1])
    }

    /// Whether `uv` is on the line at `x` of direction `k` to rounding: a search's foot of a
    /// point on the seam stands a rounding of the point off it, rarely on it exactly.
    fn on_line(&self, uv: Point2, k: usize, x: f64) -> bool {
        let line = if k == 0 {
            Point2::new(x, uv.y)
        } else {
            Point2::new(uv.x, x)
        };
        let (p, q) = (self.surface.point(uv), self.surface.point(line));
        p.distance(q) <= point_rounding(p, q)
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
    /// meridian). The NURBS face's form of the chart's limit ([`limit_u`], the pin's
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

    /// The dense walk: [`DENSE`] samples, each step longer than [`JUMP`] halved, and the
    /// coordinates [`Held`] in the first and last steps where an end is on a side that is
    /// one point within `tol`. The start takes its coordinate along that side from the
    /// first sample past it; the walk then runs out from there, and into the far end from
    /// its last sample, so the coordinate is carried in from where the curve determines it.
    fn walk(&mut self) -> Result<(), PcurveFitError> {
        let (lo, hi) = (self.over.min(), self.over.max());
        let ts: [f64; DENSE] = core::array::from_fn(|i| match i {
            0 => lo,
            i if i == DENSE - 1 => hi,
            i => lo + (hi - lo) * (i as f64 / (DENSE - 1) as f64),
        });
        let (t1, tn) = (ts[1], ts[DENSE - 2]);
        let (first, pole) = self.end_foot(lo, t1, None)?;
        let mut next = self.foot(t1, Some(first))?;
        let first = match pole {
            Some(k) => {
                self.held.push(Held {
                    k,
                    from: lo,
                    to: t1,
                });
                let first = match self.pole_side(lo, first, k) {
                    Some(side) => self.pole_limit(lo, side, Approach::Above, next)?,
                    None => self.holding(lo, first, Some(next)),
                };
                next = self.foot(t1, Some(first))?;
                first
            }
            None => first,
        };
        // The start's seam copy is the one nearest the next sample's.
        let first = self.seam_nearest(first, next);
        let mut walk = vec![(lo, first)];
        for (i, &t) in ts.iter().enumerate().skip(1) {
            let (t0, a) = walk.last().copied().unwrap_or((lo, first));
            let b = if i == DENSE - 1 {
                let (b, pole) = self.end_foot(hi, tn, Some(a))?;
                match pole {
                    Some(k) => {
                        self.held.push(Held {
                            k,
                            from: hi,
                            to: tn,
                        });
                        match self.pole_side(hi, b, k) {
                            Some(side) => self.pole_limit(hi, side, Approach::Below, a)?,
                            None => self.holding(hi, b, Some(a)),
                        }
                    }
                    None => b,
                }
            } else {
                self.foot(t, Some(a))?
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
            if depth >= JUMP_HALVINGS || !(from.0 < t && t < to.0) {
                return Err(PcurveFitError::Jumps { at: t });
            }
            let mid = (t, self.foot(t, Some(from.1))?);
            pending.push((to, depth + 1));
            pending.push((mid, depth + 1));
        }
        Ok(())
    }

    /// The lines of the face, in `u` and in `v`, less smooth than a fit of degree `p`
    /// (`C^(p-1)`): an interior knot of multiplicity `m` on degree `q` with `q - m < p - 1`,
    /// and in a direction with a period, the seam (taken as not smooth).
    fn lines(n: &NurbsSurface<3>, period: &[Option<f64>; 2], p: usize) -> [Vec<f64>; 2] {
        [ParamAxis::U, ParamAxis::V].map(|axis| {
            let kv = n.knot_vector(axis);
            let d = kv.domain();
            let mut lines: Vec<f64> = Vec::new();
            for &x in kv.knots() {
                if d.min() < x
                    && x < d.max()
                    && lines.last() != Some(&x)
                    && kv.degree() + 1 < kv.multiplicity(x) + p
                {
                    lines.push(x);
                }
            }
            let k = usize::from(axis == ParamAxis::V);
            if period.get(k).copied().flatten().is_some() {
                lines.push(d.min());
            }
            lines
        })
    }

    /// The parameters at which the walk crosses one of the face's `lines` ([`Self::lines`]).
    /// A lifted coordinate meets the line's copies a period apart. Each crossing is found by
    /// halving between the walk's last samples off every line on either side, to the
    /// parameter's rounding: a crossing is where the fit is cut, never what it is certified
    /// by, so one missed (a line touched or crossed twice between samples) costs only spans.
    fn kinks(
        &self,
        n: &NurbsSurface<3>,
        lines: &[Vec<f64>; 2],
    ) -> Result<Vec<f64>, PcurveFitError> {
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
                lines.iter().any(|&l| (x - copy(l, x)).abs() <= tol)
            };
            let mut last: Option<(f64, f64)> = None;
            for &(t, uv) in &self.walk {
                let x = of(uv);
                if on(x) {
                    continue;
                }
                if let Some((t0, x0)) = last {
                    let (a, b) = (x0.min(x), x0.max(x));
                    for &line in lines {
                        let mut v = copy(line, a);
                        if v < a {
                            v += period.unwrap_or(f64::INFINITY);
                        }
                        while v < b {
                            out.push(self.crossing(t0, t, |uv| of(uv) - v)?);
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

    /// The parameter in `(a, b)` at which `g` of the uv changes sign, halving to the
    /// parameter's rounding; `g` has opposite signs at `a` and `b`.
    fn crossing(
        &self,
        mut a: f64,
        mut b: f64,
        g: impl Fn(Point2) -> f64,
    ) -> Result<f64, PcurveFitError> {
        let below = g(self.foot(a, self.guess(a))?) < 0.0;
        loop {
            let m = 0.5 * (a + b);
            if !(a < m && m < b) {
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
        let (a, b) = (self.from.min(self.to), self.from.max(self.to));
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

/// The principal `u` the curve's angle tends to at `t`, an end on the axis: the azimuth of
/// its tangent's part across the axis, pointing into the interval (`side`
/// [`Approach::Above`] at the start, [`Approach::Below`] at the end).
fn limit_u(
    curve: &Curve,
    chart: &Chart,
    axes: &Axes,
    t: f64,
    side: Approach,
) -> Result<f64, PcurveFitError> {
    let d = curve.jet::<1>(t, side).d[0];
    let sign = if matches!(side, Approach::Below) {
        -1.0
    } else {
        1.0
    };
    let (x, y) = (sign * d.dot(axes.x), sign * d.dot(axes.y));
    let across = fmath::hypot(x, y);
    // Along the axis to within rounding of the tangent's length: no limit.
    if across.is_nan() || across <= 1e-12 * d.length() {
        return Err(PcurveFitError::PoleTangent { at: t });
    }
    let p: Point3 = axes.o + axes.x * (x / across) + axes.y * (y / across);
    let u = chart.inverse(p).x;
    if u.is_finite() {
        Ok(u)
    } else {
        Err(PcurveFitError::NotFinite { at: t })
    }
}

/// How far in `u` the limit `u` at `t` ([`limit_u`]) may stand from the true one, where the
/// curve's direction there is good to `slack` radians: the larger move of the limit's `u`
/// with the direction turned `slack` either way about the axis, each the period's copy
/// nearest `u`. A turned direction the chart cannot read is refused, as [`limit_u`] refuses.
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
    /// Whether a span seen within half the aim states twice what was seen instead of being
    /// proved ([`Proofs::Defer`]).
    defer: bool,
    /// Whether any round of the search deferred a span's proof: the fit returned is then
    /// [`FittedPcurve::deferred`] (said of the whole search, so a fit whose last round proved
    /// every span may still be marked deferred, never the other way).
    deferred: bool,
}

/// The samples inside each span at which a round is first looked at.
const SEEN: u32 = 16;

/// The samples inside each knot span of a NURBS edge curve within a span about to be deferred
/// ([`EdgeGap::seen_in_curve_spans`]): the pin's `TRIM_GAP_SPAN_SAMPLES` (`sampled_trim_gap`,
/// `topology/edgeuse/p3.rs`), which samples each knot span of the trim and of a B-spline edge
/// curve besides even pieces of the whole interval.
const SEEN_PER_CURVE_SPAN: u32 = 4;

impl EdgeGap<'_> {
    /// The largest distance seen at [`SEEN`] points inside `span` between the surface at
    /// the pcurve and the edge, less its rounding: a distance the span is known to reach;
    /// and the parameter it was seen at.
    fn seen(
        &self,
        pcurve: &Curve2,
        span: &Extent1d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(f64, f64), PcurveFitError> {
        stop.check().map_err(|_| PcurveFitError::Stopped)?;
        budget
            .charge(u64::from(SEEN))
            .map_err(PcurveFitError::Exhausted)?;
        let mut most = (0.0_f64, span.min());
        for i in 1..=SEEN {
            let s = (f64::from(i) - 0.5) / f64::from(SEEN);
            let t = span.min() * (1.0 - s) + span.max() * s;
            let (p, q) = (self.surface.point(pcurve.point(t)), self.curve.point(t));
            let d = (p - q).length();
            if d.is_finite() && d - point_rounding(p, q) > most.0 {
                most = (d - point_rounding(p, q), t);
            }
        }
        Ok(most)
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

    /// [`PcurveFitError::OffSurface`] where a round is seen past the aim, by less than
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
        // A round some span of which is seen past the aim at a sample is not the last: the
        // search halves the span seen furthest past, so the round is not certified (its
        // bounds are left infinite, which they are).
        let mut seen = Vec::with_capacity(spans.len());
        let mut worst = (f64::NEG_INFINITY, 0.0);
        for span in spans {
            let (d, t) = self.seen(&pcurve, span, budget, stop)?;
            if d > worst.0 {
                worst = (d, t);
            }
            seen.push(d);
        }
        // A round seen past the aim by less than [`CLOSE`] of it, and no less than the round
        // before: the halving gained nothing there, so the edge itself may be off past the
        // aim (a fit far past it is still being refined).
        let stalled = worst.0 > within && worst.0 <= within * (1.0 + CLOSE) && worst.0 >= self.last;
        self.last = worst.0;
        if stalled {
            self.stalls(&pcurve, worst.1, within, budget, stop)?;
        }
        if worst.0 > within {
            return Ok(seen
                .into_iter()
                .map(|lower| Certified {
                    bound: f64::INFINITY,
                    lower,
                    method: Method::Interval,
                    floor: false,
                })
                .collect());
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
        let mut out: Vec<Certified> = seen
            .iter()
            .map(|&lower| Certified {
                bound: f64::INFINITY,
                lower,
                method: Method::Interval,
                floor: false,
            })
            .collect();
        for (k, at) in order {
            let (Some(span), Some(slot)) = (spans.get(k), out.get_mut(k)) else {
                continue;
            };
            // Fast mode: twice the distance seen, where that is within the aim, is stated
            // and the proof skipped (the pin's `sampled_trim_raise_distance`, which leaves
            // `2 s`: MEASURED, not a bound). A span seen nearer the aim is proved as under
            // Prove, so no span is halved that Prove would not halve on its samples alone.
            // A span about to be deferred is first looked at inside each knot span of the
            // edge curve too ([`EdgeGap::seen_in_curve_spans`]), as the pin samples a trim.
            let at = if self.defer && 2.0 * at <= within {
                at.max(self.seen_in_curve_spans(&pcurve, span, budget, stop)?)
            } else {
                at
            };
            if self.defer && 2.0 * at <= within {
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
            // those to the rounding, never this one (PF1905).
            *slot =
                match pcurve_edge_gap(self.surface, &pcurve, self.curve, span, aim, budget, stop) {
                    Ok(b) => Certified {
                        bound: b.upper(),
                        lower: b.lower().max(at),
                        method: Method::Interval,
                        floor: false,
                    },
                    Err(GapError::Undecided {
                        reached,
                        why: Short::Precision,
                    }) => Certified {
                        bound: reached.upper(),
                        lower: reached.lower().max(at),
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
}

#[cfg(test)]
#[path = "fit_pcurve_tests.rs"]
mod tests;
