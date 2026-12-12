// Written for solidcorex. Apache-2.0.
//! The offset of a surface of revolution as the revolution of its offset meridian (research
//! 74 §104, `CO22`): [`offset_revolved`].
//!
//! A revolution `S(u, v) = rot(u) g(v)` about the axis through `O` along `z` has its generator
//! in one half-plane through the axis, spanned by `z` and the radial direction `x`; with
//! `t = z x x` (the way `u` turns at `u = 0`) its natural normal is `n(v) = t x g'(v) / |g'(v)|`,
//! a vector of the half-plane that does not depend on `u` and is defined wherever the
//! generator is regular, *at the poles too*: where `S_u x S_v` vanishes (`S_u` does, on the
//! axis) the normal is the limit of the normals of the parallels shrinking onto the pole, and
//! it is the generator's own. The offset by `d` is therefore `rot(u) g~(v)` with
//! `g~ = g + d n`: a revolution of the offset meridian, about the same axis, on the same `uv`
//! (Hoschek and Lasser §13; Maekawa, "An overview of offset curves and surfaces", CAD 31
//! (1999), §3: the offset of a surface of revolution is a surface of revolution).
//!
//! **The meridian.** `g~` is a planar curve offset. It is fitted by FT3's certified fit
//! ([`fit_within`](scx_nurbs::fit::fit_within), within a tenth of the asked bound, as the pin's) at the same
//! parameter (so the surface's `uv` and every pcurve carry over unchanged), each end held
//! along `g'` there, the direction of `g~'` ([`Fold`]), so a pole stays square to the axis
//! and two meridians that met with one tangent still do. At a pole
//! the source's point is put exactly on the axis.
//!
//! **Under `Proofs::Defer`** (research 99, row PF2826) the meridian's fit is
//! [`fit_within_under`]'s: the same search, each span's certificate replaced by its sampled
//! estimate, so the meridian's knots may differ and its distance from the exact offset is an
//! estimate ([`RevolvedOffset::deferred`]). It is a refinement only: a search that ends past
//! its aim refuses ([`RevolvedError::NotWithin`]) in both modes, and every regularity check
//! below is proved in both. The surface built is a revolution of the fitted meridian, whose
//! net is certified against that revolution either way; the fit's distance from the exact
//! offset is carried by no surface or record (research 99 §9.2 says otherwise for
//! revolutions: it holds for `Definition::Offset`, not here), so the caller notes the
//! deferral on the face it builds.
//!
//! **Regularity, certified** (the checks below run before the fit; nothing is sampled):
//!
//! - the generator lies in one half-plane bounded by the axis (its control polygon does,
//!   within [`PLANE`] of its size, and its weights are positive): otherwise the revolution is
//!   not of one meridian, [`RevolvedError::OffPlane`];
//! - an end on the axis (a pole) meets it square, or is an apex whose offset crosses the axis
//!   (below): an apex whose offset leaves the axis is offset by a cap of a ball, not by a
//!   meridian, [`RevolvedError::Apex`];
//! - `g~' = λ g'` with `λ = 1 + d t.(g'' x g') / |g'|^3` (`1 - d k`, `k` the curvature
//!   towards `n`): the meridian offset is regular and keeps its sense exactly where `λ > 0`,
//!   enclosed in intervals over pieces between the generator's breaks and bisected,
//!   [`RevolvedError::Fold`] where it fails at a point, and [`RevolvedError::Collapses`]
//!   where it fails everywhere ([`collapses_everywhere`]);
//! - the offset parallels keep their radius positive (so `t` and the normal's sense are
//!   kept): `ρ~ = x.(g~ - O) > 0` on every piece clear of a pole, and on a piece at a pole
//!   `ρ~' = λ ρ'` of the sign that leaves the pole (with `ρ~ = 0` at it),
//!   [`RevolvedError::CrossesAxis`] where `ρ~` fails at a point.
//!
//! **An apex** (an end on the axis not square to it) whose offset moves towards the axis
//! (`ρ~ < 0` at the end) has its offset meridian cross the axis just past the end: the
//! revolution of the part before the crossing is a fin across the axis, outside the offset
//! of the solid side. The meridian is cut at the crossing and the part on the generator's
//! side kept (the pin's `SurfOfRevolution::create_offset_surface`, its WR-343 trim): the
//! offset's `v` range is the generator's from the crossing on, the same parameter, and the
//! crossing is the offset's pole. The crossing is the one root of `ρ~` between the apex and
//! the first point, walking out from it over the pieces between breaks, where `ρ~ > 0`, that
//! bracket proved monotone (`ρ~' = λ ρ'` of one sign, enclosed); the kept part is then
//! checked as any other with its pole at the cut. On a cone the cut's pole is the offset
//! cone's apex, `d / sin α` along the axis (`α` the half angle). A generator from a pole back
//! to the axis at an apex (one face from a nose to a tip) has its offset on the axis at the
//! nose and crossing it once more short of the tip: the walk stops short of the nose, so it
//! is cut there and keeps the stretch from the nose (the pin past #28697).
//!
//! Undecided after [`MAX_PIECES`] pieces is [`RevolvedError::Undecided`]. As for every local
//! offset check, two far parts of the offset meeting are not decided here.
//!
//! **A collapse everywhere** ([`collapses_everywhere`], the pin's `SurfOfRevolution`
//! `OffsetCollapses`, WR-567): the offset passes every centre of curvature of the generator,
//! as a round inset past its radius does, so it is no surface and a body drops the face. It is
//! the mirror of the regularity check: `λ < 0` enclosed on every piece, with `d` widened by
//! the tolerance (`|d| + tol` past every radius of curvature on the offset's side, the pin's
//! `rho - along < tol`). Any piece proved `λ > 0`, a point of it at `λ >= 0`, or a piece
//! undecided within [`MAX_PIECES`], is no such collapse. It replaces the pin's Bernstein
//! certificate (`nurbs::certificate::meridian_collapse` and its pieces), which proves the
//! same sign on the generator's control polygon for one circular arc only: the enclosure
//! holds for any generator.
//!
//! **A NURBS revolution.** A NURBS surface of u-degree 2 in Bezier segments whose every row of
//! its net is a circular arc about one axis and whose columns are scaled copies of one
//! reference row with one weight ratio per row (Piegl and Tiller §8.5, the surface of
//! revolution's net; §7.3 for the arc's certificate: equal legs, the middle weight the cosine
//! of half the sweep) is `rot(u) G(v)` with `G` its first column's curve, exactly: the
//! rational sums factor into the row's circle times the column's curve. Its offset is the net
//! of the same construction on the offset meridian `G~`: the u knots, the reference row and
//! the row weights kept, the v knots the fit's. The net is recognised within
//! [`RECOGNISED`] of its size, and that much is added to the bound.

use std::collections::VecDeque;
use std::fmt;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within_under};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

use super::dual::D1;
use super::{Definition, FRAC_1_SQRT_2, Procedural, ProceduralError, Profile, Revolution};
use crate::Surface;

/// The pieces the regularity checks bisect the generator's range into before the offset is
/// [`RevolvedError::Undecided`].
pub const MAX_PIECES: usize = 1 << 12;

/// How far, as a fraction of the generator's size, a control point may stand off the
/// half-plane, and an end off the axis to be a pole.
pub const PLANE: f64 = 1.0e-9;

/// How far a NURBS net, as a fraction of its size (and its weights, relatively), may stand
/// from a revolution's to be read as one.
pub const RECOGNISED: f64 = 1.0e-10;

/// The sine of the angle within which a pole's tangent is square to the axis.
const SQUARE: f64 = 1.0e-9;

/// The degree of the fitted meridian.
const DEGREE: usize = 3;

/// A revolution's offset ([`offset_revolved`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct RevolvedOffset {
    /// The offset surface, on the source's `uv`: a procedural revolution of a procedural one,
    /// a NURBS surface of a NURBS one. Where an apex's offset crosses the axis the `v` range
    /// is cut there (module docs, "An apex"), the parameter kept.
    pub surface: Surface,
    /// The surface's curve at the start of the turn (the seam): the offset meridian, over the
    /// source's parameter along the generator (`v`, or `u` for a NURBS net turning along `v`).
    pub meridian: Arc<NurbsCurve<3>>,
    /// A point of the axis.
    pub origin: Point3,
    /// The axis: `u` turns right-handed about it.
    pub axis: Vec3,
    /// The bound of the gap between the surface and the exact offset at the same `uv`; under
    /// [`Proofs::Defer`] the meridian fit's part of it is the fit's sampled estimate, not a
    /// bound ([`Self::deferred`]).
    pub bound: f64,
    /// `None` where the meridian's fit is certified ([`Proofs::Prove`]); under
    /// [`Proofs::Defer`] the basis its estimate carries, [`Basis::Deferred`] owing
    /// [`scx_num::cert::Owed::FitWithin`] (module docs, "Under `Proofs::Defer`"). A caller
    /// that holds the operation's context notes it on the face it builds (row PF2826).
    pub deferred: Option<Basis>,
}

/// Why a revolution's offset is not built ([`offset_revolved`]). Errors follow research 62
/// §10: a kind, a stable name, a one-frame Display.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RevolvedError {
    /// The generator does not lie in one half-plane bounded by the axis. `Unsupported`.
    OffPlane,
    /// A conic generator of a whole turn: its direction is periodic, a fitted meridian's is
    /// not. `Unsupported`.
    Periodic,
    /// The generator ends on the axis not square to it (a cone's apex) and the offset leaves
    /// the axis there: the offset there is a ball's cap, not a meridian's revolution.
    /// `Unsupported`.
    Apex {
        /// The generator's parameter at the end.
        at: f64,
    },
    /// The generator's tangent vanishes at `at`: no normal. `Refused`.
    NoTangent {
        /// The parameter.
        at: f64,
    },
    /// The offset meridian folds: `1 - k d` is not positive at `at`. `Refused`.
    Fold {
        /// The middle of the piece where the fold was found.
        at: f64,
        /// The radius of curvature there, on the offset's side.
        radius: f64,
    },
    /// The offset passes every centre of curvature of the generator: `1 - k d` is negative
    /// all along ([`collapses_everywhere`]). `Refused`.
    Collapses {
        /// The largest radius of curvature on the offset's side (an upper bound).
        radius: f64,
    },
    /// The offset meridian reaches or crosses the axis at `at`. `Refused`.
    CrossesAxis {
        /// The middle of the piece where it was found.
        at: f64,
    },
    /// The checks were not decided within [`MAX_PIECES`] pieces. `Exhausted`.
    Undecided {
        /// The middle of the first piece left undecided.
        at: f64,
    },
    /// The meridian's fit failed. A context frame: the cause through
    /// [`std::error::Error::source`].
    Fit(FitError),
    /// The meridian's fit stopped past its aim. `Exhausted`.
    NotWithin {
        /// The fit's bound when it stopped.
        bound: f64,
        /// Why the search stopped.
        ended: Ended,
    },
    /// The offset revolution could not be built. A context frame.
    Built(ProceduralError),
    /// The offset net could not be built. A context frame.
    Net(NurbsSurfaceError),
    /// The budget ran out. `Exhausted`.
    Exhausted,
    /// The caller stopped the offset. `Cancelled`.
    Stopped,
}

impl RevolvedError {
    /// The kind (62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::OffPlane | Self::Periodic | Self::Apex { .. } => ErrorKind::Unsupported,
            Self::NoTangent { .. }
            | Self::Fold { .. }
            | Self::Collapses { .. }
            | Self::CrossesAxis { .. } => ErrorKind::Refused,
            Self::Undecided { .. } | Self::NotWithin { .. } | Self::Exhausted => {
                ErrorKind::Exhausted
            }
            Self::Fit(e) => e.kind(),
            Self::Built(e) => e.kind(),
            Self::Net(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::OffPlane => "revolved_off_plane",
            Self::Periodic => "revolved_periodic",
            Self::Apex { .. } => "revolved_apex",
            Self::NoTangent { .. } => "revolved_no_tangent",
            Self::Fold { .. } => "revolved_fold",
            Self::Collapses { .. } => "revolved_collapses",
            Self::CrossesAxis { .. } => "revolved_crosses_axis",
            Self::Undecided { .. } => "revolved_undecided",
            Self::Fit(_) => "revolved_fit",
            Self::NotWithin { .. } => "revolved_not_within",
            Self::Built(_) => "revolved_built",
            Self::Net(_) => "revolved_net",
            Self::Exhausted => "revolved_exhausted",
            Self::Stopped => "revolved_stopped",
        }
    }
}

impl fmt::Display for RevolvedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OffPlane => {
                f.write_str("the generator does not lie in one half-plane of the axis")
            }
            Self::Periodic => f.write_str("a generator of a whole turn has no fitted meridian"),
            Self::Apex { at } => write!(f, "the generator meets the axis at {at} not square to it"),
            Self::NoTangent { at } => write!(f, "the generator has no tangent at {at}"),
            Self::Fold { at, radius } => write!(
                f,
                "the offset meridian folds at {at}, where the radius of curvature is {radius}"
            ),
            Self::Collapses { radius } => write!(
                f,
                "the offset passes every centre of curvature of the generator (radius at most \
                 {radius})"
            ),
            Self::CrossesAxis { at } => write!(f, "the offset meridian reaches the axis at {at}"),
            Self::Undecided { at } => write!(f, "the offset's regularity is undecided at {at}"),
            Self::Fit(_) => f.write_str("the offset meridian could not be fitted"),
            Self::NotWithin { bound, ended } => write!(
                f,
                "the offset meridian's fit stopped ({ended}) at {bound}, past its aim"
            ),
            Self::Built(_) => f.write_str("the offset revolution could not be built"),
            Self::Net(_) => f.write_str("the offset net could not be built"),
            Self::Exhausted => f.write_str("the budget ran out"),
            Self::Stopped => f.write_str("the offset was stopped"),
        }
    }
}

impl std::error::Error for RevolvedError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Fit(e) => Some(e),
            Self::Built(e) => Some(e),
            Self::Net(e) => Some(e),
            _ => None,
        }
    }
}

/// The offset of `surface` by `d` along its natural normal, as the revolution of its offset
/// meridian within `within` (module docs): `None` where the surface is not a revolution (a
/// procedural [`Revolution`], or a NURBS net read as one, its turn along `u` or else along
/// `v`).
///
/// The work charged is one unit per piece of the regularity checks plus the fit's.
/// `proofs` is the caller's: under [`Proofs::Defer`] the meridian's fit takes its sampled
/// estimate in place of each span's certificate ([`RevolvedOffset::deferred`]); every check
/// before it is proved in both modes.
///
/// # Errors
///
/// [`RevolvedError`]: a generator off its half-plane, a periodic one, an apex; a fold, a
/// parallel through the axis, a check undecided; the fit's refusals and its stop past the
/// aim; the budget and the stop.
pub fn offset_revolved(
    surface: &Surface,
    d: f64,
    within: f64,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RevolvedOffset>, RevolvedError> {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => {
                revolution_offset(r, d, within, proofs, budget, stop).map(Some)
            }
            _ => Ok(None),
        },
        Surface::Nurbs(n) => {
            if let Some(r) = NurbsRevolution::of(n) {
                return r.offset(n, d, within, proofs, budget, stop).map(Some);
            }
            // A net whose turn runs along `v` (the pin's `swap_uv`; `derive_revolution` reads
            // `u`, then `v`): read swapped, whose normal is the other way, so offset by `-d`,
            // and swapped back onto the source's `uv`. A reading, exact both ways: nothing is
            // loosened or asked again.
            let t = n.swapped();
            match NurbsRevolution::of(&t) {
                Some(r) => r.offset(&t, -d, within, proofs, budget, stop).map(|o| {
                    Some(RevolvedOffset {
                        surface: match o.surface {
                            Surface::Nurbs(m) => Surface::Nurbs(Arc::new(m.swapped())),
                            other => other,
                        },
                        ..o
                    })
                }),
                None => Ok(None),
            }
        }
        _ => Ok(None),
    }
}

/// The axis of `surface` if it is a revolution turning along `u` that [`offset_revolved`]
/// reads: a point of it and its direction, `u` turning right-handed about it. A NURBS net is
/// read as one within [`RECOGNISED`] (module docs), at a cost of one pass over the net; a net
/// turning along `v` (which [`offset_revolved`] also reads, swapped) is not one here, as its
/// callers read `v` as the generator.
#[must_use]
pub fn revolution_axis(surface: &Surface) -> Option<(Point3, Vec3)> {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => Some((r.origin, r.axis.as_vec())),
            _ => None,
        },
        Surface::Nurbs(n) => NurbsRevolution::of(n).map(|r| (r.centre, r.z)),
        _ => None,
    }
}

/// A NURBS net read as an exact revolution (row PF2241): its axis, its meridian in the
/// parameter that does not turn, and the gap the reading allows.
#[derive(Debug, Clone)]
pub struct NetRevolution {
    /// A point of the axis.
    pub centre: Point3,
    /// The axis's unit direction (its sense is not the net's turn's).
    pub axis: Vec3,
    /// The meridian at the start of the turn, in the net's other parameter: the net's iso
    /// line of each parameter of it is its parallel there.
    pub meridian: NurbsCurve<3>,
    /// The parameter that turns.
    pub turn: ParamAxis,
    /// How far, in mm, the net may stand from the exact revolution of `meridian`.
    pub gap: f64,
}

/// `n` read as a revolution within [`RECOGNISED`] (module docs), turning along `u` or, read
/// swapped, along `v` (as [`as_revolution`]); `None` for any other net. One pass over the net
/// per parameter tried; nothing is fitted or sampled.
#[must_use]
pub fn net_revolution(n: &NurbsSurface<3>) -> Option<NetRevolution> {
    let (nr, turn) = match NurbsRevolution::of(n) {
        Some(nr) => (nr, ParamAxis::U),
        // perf: the swapped net is a copy of the net, made only where `v` is of degree 2
        // and the `u` reading found no turn.
        None if n.degree(ParamAxis::V) == 2 => (NurbsRevolution::of(&n.swapped())?, ParamAxis::V),
        None => return None,
    };
    Some(NetRevolution {
        centre: nr.centre,
        axis: nr.z,
        meridian: nr.profile,
        turn,
        gap: nr.slack,
    })
}

/// A surface read as a revolution by [`as_revolution`].
pub(crate) struct AsRevolution<'a> {
    /// The revolution.
    pub(crate) revolution: std::borrow::Cow<'a, Revolution>,
    /// The gap the reading allows.
    pub(crate) gap: f64,
    /// The revolution's natural normal is opposite the surface's: a net whose turn runs
    /// along `v`, read with its directions swapped.
    pub(crate) reversed: bool,
}

/// `surface` as a revolution: a procedural revolution as it is, a NURBS net read as one
/// within [`RECOGNISED`] (module docs), with the gap that reading allows; `None` for every
/// other surface.
///
/// A net whose turn runs along `u` is read with its parametrisation, `v` the net's first
/// column, so the same natural normal. One whose turn runs along `v` is read swapped, its
/// first row the generator, and the revolution's natural normal is the net's reversed
/// ([`AsRevolution::reversed`]). The pin's `recognise_placed_revolution`, whose
/// `AnalyticSupport::derive_revolution` reads each degree-2 direction of the net, `u` then
/// `v`, and whose `orientation_flips` reports the normal's sense against the net's: two
/// readings of the net as it is, in the pin's order, neither loosened nor asked again.
#[must_use]
pub(crate) fn as_revolution(surface: &Surface) -> Option<AsRevolution<'_>> {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => Some(AsRevolution {
                revolution: std::borrow::Cow::Borrowed(r),
                gap: 0.0,
                reversed: false,
            }),
            _ => None,
        },
        Surface::Nurbs(n) => {
            let (nr, reversed) = match NurbsRevolution::of(n) {
                Some(nr) => (nr, false),
                // perf: the swapped net is a copy of the net, made only where `v` is of
                // degree 2 and the `u` reading found no turn.
                None if n.degree(ParamAxis::V) == 2 => (NurbsRevolution::of(&n.swapped())?, true),
                None => return None,
            };
            let r = nr.revolution().ok()?;
            Some(AsRevolution {
                revolution: std::borrow::Cow::Owned(r),
                gap: nr.slack,
                reversed,
            })
        }
        _ => None,
    }
}

/// Whether the offset of `surface` by `d` passes every centre of curvature of its generator,
/// `|d| + tol` past each radius of curvature on the offset's side (module docs): the largest
/// such radius (an upper bound) where it does, `None` where it does not, is not proved to,
/// or `surface` is no revolution [`offset_revolved`] reads.
///
/// The work charged is one unit per piece; nothing is fitted.
///
/// # Errors
///
/// [`RevolvedError::Exhausted`] and [`RevolvedError::Stopped`] from `budget` and `stop`.
pub fn collapses_everywhere(
    surface: &Surface,
    d: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, RevolvedError> {
    let widened = d + tol.abs().copysign(d);
    if d == 0.0 || !widened.is_finite() {
        return Ok(None);
    }
    let made;
    let r = match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => r,
            _ => return Ok(None),
        },
        Surface::Nurbs(n) => match NurbsRevolution::of(n) {
            Some(nr) => {
                made = nr.revolution()?;
                &made
            }
            None => return Ok(None),
        },
        _ => return Ok(None),
    };
    match Meridian::new(r, widened) {
        Ok(m) => m.everywhere(budget, stop),
        // A generator this offset does not read has no meridian to decide on.
        Err(
            RevolvedError::OffPlane
            | RevolvedError::Periodic
            | RevolvedError::Apex { .. }
            | RevolvedError::NoTangent { .. },
        ) => Ok(None),
        Err(e) => Err(e),
    }
}

/// A procedural revolution's offset: the revolution of the fitted meridian.
pub(crate) fn revolution_offset(
    r: &Revolution,
    d: f64,
    within: f64,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RevolvedOffset, RevolvedError> {
    let meridian = Meridian::new(r, d)?;
    let (curve, bound, deferred) = meridian.fitted(within, proofs, budget, stop)?;
    let curve = Arc::new(curve);
    let made = Revolution::new(
        &Curve::Nurbs(Arc::clone(&curve)),
        meridian.range,
        r.origin,
        r.axis.as_vec(),
    )
    .map_err(RevolvedError::Built)?;
    let surface = Procedural::new(Definition::Revolution(made)).map_err(RevolvedError::Built)?;
    Ok(RevolvedOffset {
        surface: Surface::Procedural(Arc::new(surface)),
        meridian: curve,
        origin: r.origin,
        axis: r.axis.as_vec(),
        bound,
        deferred,
    })
}

// ------------------------------------------------------------------ meridian

/// The offset meridian `g + d t x g' / |g'|` of a revolution's generator, as a fit's source.
#[derive(Clone)]
struct Meridian<'a> {
    profile: &'a Profile,
    origin: Point3,
    /// The half-plane's radial direction.
    x: Vec3,
    /// `z x x`: the way `u` turns at the generator.
    t: Vec3,
    d: f64,
    /// The offset's point at each end that is a pole.
    poles: [Option<Point3>; 2],
    /// The generator's range the offset keeps: the profile's, cut where the offset of an apex
    /// crosses the axis ([`Meridian::cut_at_axis`]).
    range: Extent1d,
    /// How far the offset at a cut end stands off the axis (the rounding of the crossing's
    /// root), added to the fit's bound.
    cut_gap: f64,
    breaks: Vec<f64>,
}

impl<'a> Meridian<'a> {
    /// The source for `r`'s offset by `d`, its half-plane and poles checked.
    fn new(r: &'a Revolution, d: f64) -> Result<Self, RevolvedError> {
        let profile = &r.profile;
        if matches!(
            profile.domain(),
            scx_num::domain::ParamDomain::Periodic { .. }
        ) {
            return Err(RevolvedError::Periodic);
        }
        let (origin, z) = (r.origin, r.axis.as_vec());
        let controls = profile.controls(FRAC_1_SQRT_2, None);
        let mut far = 0.0_f64;
        let mut widest = Vec3::splat(0.0);
        for &p in &controls.pts {
            let w = p - origin;
            far = far.max(w.length());
            let rad = r.radial(w);
            if rad.length() > widest.length() {
                widest = rad;
            }
        }
        let x = widest.normalized().ok_or(RevolvedError::OffPlane)?.as_vec();
        let t = z.cross(x);
        let slack = PLANE * far;
        for &p in &controls.pts {
            let rad = r.radial(p - origin);
            if rad.dot(t).abs() > slack || rad.dot(x) < -slack {
                return Err(RevolvedError::OffPlane);
            }
        }
        let range = profile.range;
        let breaks = breaks(profile, range);
        let mut m = Self {
            profile,
            origin,
            x,
            t,
            d,
            poles: [None, None],
            range,
            cut_gap: 0.0,
            breaks,
        };
        for (k, (end, side)) in [
            (range.min(), Approach::Above),
            (range.max(), Approach::Below),
        ]
        .into_iter()
        .enumerate()
        {
            let (g, dg) = m.slope(end, side);
            if r.radial(g - origin).length() > slack {
                continue;
            }
            let len = dg.length();
            if !len.positive() {
                return Err(RevolvedError::NoTangent { at: end });
            }
            if dg.dot(z).abs() > SQUARE * len {
                // An apex whose offset crosses the axis (the offset end's radius below zero)
                // is cut where it crosses, the part on the generator's side kept (the pin's
                // `SurfOfRevolution::create_offset_surface`, WR-343); one whose offset leaves
                // the axis is a ball's cap, not a meridian's revolution.
                if (x.dot(t.cross(dg)) * d).partial_cmp(&0.0) != Some(std::cmp::Ordering::Less) {
                    return Err(RevolvedError::Apex { at: end });
                }
                m.cut_at_axis(k == 1)?;
                continue;
            }
            let moved = g + t.cross(dg) * (d / len);
            if let Some(slot) = m.poles.get_mut(k) {
                *slot = Some(origin + z * (moved - origin).dot(z));
            }
        }
        Ok(m)
    }

    /// The range cut where the offset of the apex at its low end (or its `high` one) crosses
    /// the axis, the axis point there the offset's pole (module docs, "An apex"). The crossing
    /// is bracketed between the apex and the first point, walking out from it, where the
    /// offset's radius `ρ~` is positive, the walk proving each piece it passes monotone,
    /// `ρ~' = λ ρ'` of the sign leaving the apex: so the root is the one crossing in the
    /// bracket and the part cut off lies wholly across the axis. The walk takes the pieces
    /// between the generator's breaks whole, nearest the apex first, and bisects one only
    /// where its enclosure does not prove it, up to [`MAX_PIECES`]. It stops at the first
    /// proved piece whose far end has `ρ~ > 0`, so a generator whose other end is a pole
    /// (its offset there on the axis too, a nose and a tip of one face) is cut short of the
    /// tip and keeps the stretch from the nose (the pin's `create_offset_surface` past
    /// #28697: an offset meeting the axis at an end and once more is cut at the
    /// other crossing, the stretch on the generatrix's side kept). The root is found by
    /// bisection to adjacent floats (a stated precision, not a retry); what `ρ~` is left there
    /// is [`Meridian::cut_gap`].
    fn cut_at_axis(&mut self, high: bool) -> Result<(), RevolvedError> {
        let range = self.range;
        let (end, sense) = if high {
            (range.max(), -1.0)
        } else {
            (range.min(), 1.0)
        };
        let rho = |s: f64| self.factors(s, s).1;
        // The pieces between breaks as `(near, far)` from the apex, the nearest last (popped
        // first).
        let mut stack: Vec<(f64, f64)> = self
            .pieces()
            .into_iter()
            .map(|(a, b)| if high { (b, a) } else { (a, b) })
            .collect();
        if !high {
            stack.reverse();
        }
        let mut pieces = stack.len();
        // `ρ~` rises leaving the apex over every piece the walk passes.
        let far = loop {
            let Some((near, far)) = stack.pop() else {
                return Err(RevolvedError::CrossesAxis { at: end });
            };
            let (a, b) = if high { (far, near) } else { (near, far) };
            let mid = 0.5 * (a + b);
            let (lam, _, slope) = self.factors(Ivl::new(a, b), mid);
            if lam.is_positive() && (slope * Ivl::from(sense)).is_positive() {
                if rho(far) > 0.0 {
                    break far;
                }
                continue;
            }
            if pieces >= MAX_PIECES || !(a < mid && mid < b) {
                return Err(RevolvedError::Undecided { at: mid });
            }
            pieces += 1;
            stack.push((mid, far));
            stack.push((near, mid));
        };
        // Bisection to adjacent floats: `inside` keeps `ρ~ <= 0`, `outside` `ρ~ > 0`.
        let (mut inside, mut outside) = (end, far);
        loop {
            let mid = 0.5 * (inside + outside);
            if mid == inside || mid == outside {
                break;
            }
            if rho(mid) > 0.0 {
                outside = mid;
            } else {
                inside = mid;
            }
        }
        // The cut at the side whose `ρ~` is nearer zero, the apex itself never.
        let cut = if inside != end && rho(inside).abs() <= rho(outside).abs() {
            inside
        } else {
            outside
        };
        let gap = rho(cut).abs();
        self.range = if high {
            Extent1d::new(range.min(), cut)
        } else {
            Extent1d::new(cut, range.max())
        }
        .ok_or(RevolvedError::CrossesAxis { at: cut })?;
        self.cut_gap = gap;
        let moved = Point3::from_array(self.offset_point(cut));
        let z = self.x.cross(self.t);
        let pole = self.origin + z * (moved - self.origin).dot(z);
        if let Some(slot) = self.poles.get_mut(usize::from(high)) {
            *slot = Some(pole);
        }
        Ok(())
    }

    /// The offset's point at `s`, in `f64`, read off the generator (no pole put on the axis).
    fn offset_point(&self, s: f64) -> [f64; 3] {
        let g = self.profile.point_on(D1::u(s), s, Approach::Above);
        let p = g.map(|c| c.v).to_vec();
        let n = self.t.cross(g.map(|c| c.du).to_vec());
        (p + n * (self.d / n.length())).to_array()
    }

    /// The generator's point and first derivative at `s` in `f64`, the span at a break picked
    /// by `side`.
    fn slope(&self, s: f64, side: Approach) -> (Point3, Vec3) {
        let g = self.profile.point_on(D1::u(s), s, side);
        (g.map(|c| c.v), g.map(|c| c.du).to_vec())
    }

    /// The pole the offset has at `s`, if `s` is an end on the axis.
    fn pole(&self, s: f64) -> Option<Point3> {
        let range = self.range;
        if s == range.min() {
            self.poles[0]
        } else if s == range.max() {
            self.poles[1]
        } else {
            None
        }
    }

    /// The fitted meridian, its bound (its estimate under [`Proofs::Defer`]) and the basis
    /// of a deferred fit, regularity checked first (proved in both modes).
    fn fitted(
        &self,
        within: f64,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(NurbsCurve<3>, f64, Option<Basis>), RevolvedError> {
        self.regular(within, budget, stop)?;
        let range = self.range;
        let start = self.slope(range.min(), Approach::Above).1;
        let end = self.slope(range.max(), Approach::Below).1;
        // The meridian is fitted within a tenth of what the surface is asked within, as the
        // pin's `create_offset_surface` fits its generator (`approx_tol_3d / 10`): fitted
        // within the whole, a face of it stood off by up to that over all its area (PF2042).
        // perf: a finer fit, more knots on the meridian (one-dimensional).
        let aim = FitAim {
            within: within / 10.0,
            degree: DEGREE,
            start: Some(start.to_array()),
            end: Some(end.to_array()),
        };
        // Under Defer each span's certificate is its sampled estimate (`fit_within_under`, the
        // pin's offset meridian is sampled in both modes: `offset_curve_approximation`); the
        // search, its halvings and its stop are the same rule, so a fit that ends past its aim
        // refuses as under Prove.
        let fitted = fit_within_under(self, &aim, proofs, budget, stop).map_err(|e| match e {
            FitError::Stopped(_) => RevolvedError::Stopped,
            FitError::Exhausted(_) => RevolvedError::Exhausted,
            e => RevolvedError::Fit(e),
        })?;
        if fitted.ended != Ended::Within {
            return Err(RevolvedError::NotWithin {
                bound: fitted.bound,
                ended: fitted.ended,
            });
        }
        Ok((fitted.curve, fitted.bound + self.cut_gap, fitted.deferred))
    }

    /// `λ > 0` over the range, and the offset parallels' radius positive off the poles
    /// (module docs). A fold found at a point is [`RevolvedError::Collapses`] where the offset,
    /// widened by `tol`, passes every centre of curvature.
    fn regular(&self, tol: f64, budget: &mut Budget, stop: &Stop) -> Result<(), RevolvedError> {
        let mut queue = self.pieces();
        let mut pieces = queue.len();
        while let Some((a, b)) = queue.pop_front() {
            stop.check().map_err(|_| RevolvedError::Stopped)?;
            budget.charge(1).map_err(|_| RevolvedError::Exhausted)?;
            if self.clear(a, b) {
                continue;
            }
            let mid = 0.5 * (a + b);
            match self.at_point(mid, a, b) {
                Err(fold @ RevolvedError::Fold { .. }) => {
                    let widened = self.d + tol.abs().copysign(self.d);
                    let whole = Self {
                        d: widened,
                        ..self.clone()
                    }
                    .everywhere(budget, stop)?;
                    return Err(whole.map_or(fold, |radius| RevolvedError::Collapses { radius }));
                }
                other => other?,
            }
            if pieces >= MAX_PIECES || !(a < mid && mid < b) {
                return Err(RevolvedError::Undecided { at: mid });
            }
            pieces += 1;
            queue.push_back((a, mid));
            queue.push_back((mid, b));
        }
        Ok(())
    }

    /// The generator's range cut at its breaks: the first pieces of the checks.
    fn pieces(&self) -> VecDeque<(f64, f64)> {
        let range = self.range;
        let mut cuts = vec![range.min()];
        cuts.extend(
            self.breaks
                .iter()
                .copied()
                .filter(|&b| b > range.min() && b < range.max()),
        );
        cuts.push(range.max());
        cuts.dedup();
        cuts.iter()
            .zip(cuts.iter().skip(1))
            .map(|(&a, &b)| (a, b))
            .collect()
    }

    /// `λ < 0` on every piece (module docs): the largest radius of curvature on the offset's
    /// side, `|d| / (1 - λ)` at the top of `λ`'s enclosure, or `None` where a piece is proved
    /// `λ > 0`, a piece's middle has `λ >= 0`, or a piece is left undecided.
    fn everywhere(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<f64>, RevolvedError> {
        let mut queue = self.pieces();
        let mut pieces = queue.len();
        let mut radius = 0.0_f64;
        while let Some((a, b)) = queue.pop_front() {
            stop.check().map_err(|_| RevolvedError::Stopped)?;
            budget.charge(1).map_err(|_| RevolvedError::Exhausted)?;
            let (lam, _, _) = self.factors(Ivl::new(a, b), 0.5 * (a + b));
            if lam.hi < 0.0 {
                radius = radius.max(self.d.abs() / (1.0 - lam.hi));
                continue;
            }
            let mid = 0.5 * (a + b);
            let (at_mid, _, _) = self.factors(mid, mid);
            #[allow(clippy::neg_cmp_op_on_partial_ord)] // a NaN is no proof either
            if lam.is_positive() || !(at_mid < 0.0) || pieces >= MAX_PIECES || !(a < mid && mid < b)
            {
                return Ok(None);
            }
            pieces += 1;
            queue.push_back((a, mid));
            queue.push_back((mid, b));
        }
        Ok(Some(radius))
    }

    /// Whether the piece `[a, b]` is proved regular: `λ > 0` and the radius condition.
    fn clear(&self, a: f64, b: f64) -> bool {
        let (lam, rho, slope) = self.factors(Ivl::new(a, b), 0.5 * (a + b));
        lam.is_positive() && self.radius_holds(a, b, rho, slope)
    }

    /// The radius condition on `[a, b]`: away from a pole `ρ~ > 0`; at a pole, `ρ'` leaves it
    /// (`λ > 0` holding, `ρ~' = λ ρ'` does too).
    fn radius_holds<T: Ranged + PositiveCheck>(&self, a: f64, b: f64, rho: T, slope: T) -> bool {
        let range = self.range;
        if a == range.min() && self.poles[0].is_some() {
            slope.positive()
        } else if b == range.max() && self.poles[1].is_some() {
            (T::lift(0.0) - slope).positive()
        } else {
            rho.positive()
        }
    }

    /// At the middle of a piece that is not proved: a fold, a parallel through the axis or no
    /// tangent there is the refusal.
    fn at_point(&self, mid: f64, a: f64, b: f64) -> Result<(), RevolvedError> {
        let (lam, rho, slope) = self.factors(mid, mid);
        let (_, dg) = self.slope(mid, Approach::Above);
        if !dg.length().positive() {
            return Err(RevolvedError::NoTangent { at: mid });
        }
        if !lam.positive() {
            // λ = 1 + d k': the radius of curvature on the offset's side is |d| / (1 - λ).
            let radius = self.d.abs() / (1.0 - lam);
            return Err(RevolvedError::Fold { at: mid, radius });
        }
        let range = self.range;
        let at_pole = (a == range.min() && self.poles[0].is_some())
            || (b == range.max() && self.poles[1].is_some());
        if !at_pole && !self.radius_holds(a, b, rho, slope) {
            return Err(RevolvedError::CrossesAxis { at: mid });
        }
        Ok(())
    }

    /// `(λ, ρ~, ρ')` over `s` (module docs), the generator read in a dual of a dual for its
    /// first two derivatives.
    fn factors<T: Trig>(&self, s: T, near: f64) -> (T, T, T) {
        let x = D1::u(D1::u(s));
        let g = self.profile.point_on(x, near, Approach::Above);
        let p = g.map(|c| c.v.v).to_vec();
        let g1 = g.map(|c| c.v.du).to_vec();
        let g2 = g.map(|c| c.du.du).to_vec();
        let lift = |v: Vec3| v.map(T::lift);
        let (xx, tt) = (lift(self.x), lift(self.t));
        let w2 = g1.x.sqr() + g1.y.sqr() + g1.z.sqr();
        let w = w2.sqrt();
        let d = T::lift(self.d);
        let lam = T::lift(1.0) + d * tt.dot(g2.cross(g1)) / (w2 * w);
        let o = lift(self.origin.to_vec());
        let rho = xx.dot(p - o) + d * xx.dot(tt.cross(g1)) / w;
        (lam, rho, xx.dot(g1))
    }
}

/// A scalar's certain sign: every value of an enclosure, or the number.
trait PositiveCheck {
    fn positive(self) -> bool;
}

impl PositiveCheck for f64 {
    fn positive(self) -> bool {
        self > 0.0
    }
}

impl PositiveCheck for Ivl {
    fn positive(self) -> bool {
        self.is_positive()
    }
}

impl CurveFn<3> for Meridian<'_> {
    fn domain(&self) -> Extent1d {
        self.range
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, s: T) -> [T; 3] {
        let (lo, hi) = s.ends();
        if lo == hi
            && let Some(p) = self.pole(lo)
        {
            return p.to_array().map(T::lift);
        }
        let g = self
            .profile
            .point_on(D1::u(s), 0.5 * (lo + hi), Approach::Above);
        let p = g.map(|c| c.v).to_vec();
        let n = self.t.map(T::lift).cross(g.map(|c| c.du).to_vec());
        let len = (n.x.sqr() + n.y.sqr() + n.z.sqr()).sqrt();
        (p + n * (T::lift(self.d) / len)).to_array()
    }
}

/// The parameters where a generator may fail to be twice differentiable: a NURBS curve's
/// knots, a conic's quarter points, none for a line.
fn breaks(profile: &Profile, range: Extent1d) -> Vec<f64> {
    match &profile.shape {
        super::Shape::Nurbs(n) => n.knots().to_vec(),
        super::Shape::Meridian(m) => m.knots(),
        // its ends and the quarter points between (a part arc's ends are not quarters, PF1758)
        super::Shape::Closed(super::Closed::Conic { .. }) => {
            let (lo, hi) = (range.min(), range.max());
            let mut out = vec![lo];
            out.extend(super::TURN.breaks(lo, hi).unwrap_or_default());
            out.push(hi);
            out
        }
        super::Shape::Closed(super::Closed::Line { .. }) => Vec::new(),
    }
}

// --------------------------------------------------------------------- NURBS

/// A NURBS net read as a revolution (module docs): every row `i` of column `j` is
/// `O_j + s_j (R_i - A)`, its weight `c_i w_0j`.
#[derive(Debug, Clone)]
struct NurbsRevolution {
    /// The reference row's centre, a point of the axis.
    centre: Point3,
    /// The axis, `u` right-handed about it.
    z: Vec3,
    /// The radial direction of the reference row's first point.
    x: Vec3,
    /// The reference row less its centre.
    rows: Vec<Vec3>,
    /// The row weight ratios `c_i`, `c_0 = 1`.
    ratios: Vec<f64>,
    /// The reference row's radius.
    radius: f64,
    /// The net's first column's curve: the meridian at `u`'s start.
    profile: NurbsCurve<3>,
    /// The gap allowed by the reading.
    slack: f64,
}

impl NurbsRevolution {
    /// `n` read as a revolution, or `None`.
    fn of(n: &NurbsSurface<3>) -> Option<Self> {
        if n.degree(ParamAxis::U) != 2 || !bezier(n.knot_vector(ParamAxis::U)) {
            return None;
        }
        let weights = n.weights()?;
        let pts = n.points();
        let (rows, cols) = (pts.nrows(), pts.ncols());
        if rows < 3 || rows % 2 == 0 {
            return None;
        }
        let at = |i: usize, j: usize| pts.get(i, j).map(|p| Point3::from_array(*p));
        let wt = |i: usize, j: usize| weights.get(i, j).copied();
        // The reference column: the widest row of points.
        let spread = |j: usize| -> f64 {
            (0..rows)
                .filter_map(|i| Some((at(i, j)? - at(0, j)?).length()))
                .sum()
        };
        let jr = (0..cols).max_by(|&a, &b| spread(a).total_cmp(&spread(b)))?;
        let refs: Vec<Point3> = (0..rows).map(|i| at(i, jr)).collect::<Option<_>>()?;
        let omega: Vec<f64> = (0..rows).map(|i| wt(i, jr)).collect::<Option<_>>()?;
        let size = pts
            .points()
            .iter()
            .map(|p| Vec3::from_array(*p).length())
            .fold(0.0_f64, f64::max)
            .max(f64::MIN_POSITIVE);
        let slack = RECOGNISED * size;
        let (&r0, &r1, &r2) = (refs.first()?, refs.get(1)?, refs.get(2)?);
        let &w0 = omega.first()?;
        let (centre, z) = arc_centre(r0, r1, r2)?;
        let radius = (r0 - centre).length();
        if !(radius - slack).positive() || !omega.iter().all(|w| w.positive()) {
            return None;
        }
        for (seg, ws) in refs.windows(3).step_by(2).zip(omega.windows(3).step_by(2)) {
            let (&[p0, p1, p2], &[o0, o1, o2]) = (seg, ws) else {
                return None;
            };
            let (c, zk) = arc_centre(p0, p1, p2)?;
            let (l0, l1) = ((p1 - p0).length(), (p2 - p1).length());
            let cos = 0.5 * (p2 - p0).length() / (0.5 * (l0 + l1));
            let wn = o1 / (o0 * o2).sqrt();
            let ok = (c - centre).length() <= slack
                && zk.dot(z) > 0.0
                && (l0 - l1).abs() <= slack
                && ((p0 - centre).length() - radius).abs() <= slack
                && ((p2 - centre).length() - radius).abs() <= slack
                && [p0, p1, p2]
                    .iter()
                    .all(|&p| (p - centre).dot(z).abs() <= slack)
                && (wn - cos).abs() <= RECOGNISED;
            if !ok {
                return None;
            }
        }
        let ratios: Vec<f64> = omega.iter().map(|w| w / w0).collect();
        let x = (r0 - centre) * (1.0 / radius);
        let rows_v: Vec<Vec3> = refs.iter().map(|&p| p - centre).collect();
        let mut col_pts = Vec::with_capacity(cols);
        let mut col_w = Vec::with_capacity(cols);
        for j in 0..cols {
            let p0 = at(0, j)?;
            let w0 = wt(0, j)?;
            let axial = (p0 - centre).dot(z);
            let o = centre + z * axial;
            let s = (p0 - o).dot(x) / radius;
            for (i, (&ri, &ci)) in rows_v.iter().zip(&ratios).enumerate() {
                let want = o + ri * s;
                if (at(i, j)? - want).length() > slack
                    || (wt(i, j)? - ci * w0).abs() > RECOGNISED * wt(i, j)?
                {
                    return None;
                }
            }
            col_pts.push(p0.to_array());
            col_w.push(w0);
        }
        let profile =
            NurbsCurve::new(n.knot_vector(ParamAxis::V).clone(), col_pts, Some(col_w)).ok()?;
        // A point moved by `slack`, or a weight by `RECOGNISED` of itself, moves the
        // surface's points (convex combinations) by at most that much of the net's size.
        let slack = slack + 2.0 * RECOGNISED * size;
        Some(Self {
            centre,
            z,
            x,
            rows: rows_v,
            ratios,
            radius,
            profile,
            slack,
        })
    }

    /// The net as the revolution of its first column's curve.
    fn revolution(&self) -> Result<Revolution, RevolvedError> {
        Revolution::new(
            &Curve::Nurbs(Arc::new(self.profile.clone())),
            self.profile.domain(),
            self.centre,
            self.z,
        )
        .map_err(RevolvedError::Built)
    }

    /// The offset net (module docs).
    fn offset(
        &self,
        n: &NurbsSurface<3>,
        d: f64,
        within: f64,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<RevolvedOffset, RevolvedError> {
        let r = self.revolution()?;
        let (g, bound, deferred) = Meridian::new(&r, d)?.fitted(within, proofs, budget, stop)?;
        let x = self.x;
        let t = self.z.cross(x);
        let mut off_plane = 0.0_f64;
        let cols: Vec<(f64, f64, f64)> = g
            .points()
            .iter()
            .zip(
                g.weights()
                    .map_or_else(|| vec![1.0; g.points().len()], <[f64]>::to_vec),
            )
            .map(|(p, w)| {
                let q = Point3::from_array(*p) - self.centre;
                off_plane = off_plane.max(q.dot(t).abs());
                (q.dot(self.z), q.dot(x) / self.radius, w)
            })
            .collect();
        let (rows, ncols) = (self.rows.len(), cols.len());
        let mut pts = Vec::with_capacity(rows * ncols);
        let mut ws = Vec::with_capacity(rows * ncols);
        for (ri, ci) in self.rows.iter().zip(&self.ratios) {
            for &(h, s, w) in &cols {
                pts.push((self.centre + self.z * h + *ri * s).to_array());
                ws.push(ci * w);
            }
        }
        let net = |e| RevolvedError::Net(e);
        let surface = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            g.knot_vector().clone(),
            Net::new(rows, ncols, pts).map_err(net)?,
            Some(Net::new(rows, ncols, ws).map_err(net)?),
        )
        .map_err(net)?;
        // The rows turn the meridian as the source's rows turn its own, on the source's `u`
        // knots: a source closed about the axis gives a net closed about it, which
        // `with_period` proves again (PF1404: a seam on the offset of a spline wall that wraps
        // keeps its rule). A net the proof does not close keeps no period, as the source's
        // would not.
        let surface = match n.period(ParamAxis::U) {
            Some(_) => surface.clone().with_period(ParamAxis::U).unwrap_or(surface),
            None => surface,
        };
        let first: Vec<[f64; 3]> = (0..ncols)
            .filter_map(|j| surface.points().get(0, j).copied())
            .collect();
        let first_w: Vec<f64> = (0..ncols)
            .filter_map(|j| surface.weights().and_then(|w| w.get(0, j).copied()))
            .collect();
        let meridian = NurbsCurve::new(g.knot_vector().clone(), first, Some(first_w))
            .map_err(|e| RevolvedError::Fit(FitError::Nurbs(e)))?;
        Ok(RevolvedOffset {
            surface: Surface::Nurbs(Arc::new(surface)),
            meridian: Arc::new(meridian),
            origin: self.centre,
            axis: self.z,
            bound: bound + off_plane + self.slack,
            deferred,
        })
    }
}

/// Whether a vector is clamped with every inner knot repeated its degree times: Bezier
/// segments.
fn bezier(k: &KnotVector) -> bool {
    let p = k.degree();
    let mut runs: Vec<(f64, usize)> = Vec::new();
    for &x in k.knots() {
        match runs.last_mut() {
            Some((v, c)) if *v == x => *c += 1,
            _ => runs.push((x, 1)),
        }
    }
    let Some(((_, first), rest)) = runs.split_first() else {
        return false;
    };
    let Some(((_, last), inner)) = rest.split_last() else {
        return false;
    };
    *first == p + 1 && *last == p + 1 && inner.iter().all(|&(_, c)| c == p)
}

/// The centre of the circular arc a rational quadratic segment `p0, p1, p2` with equal legs
/// would be, and the axis it turns right-handed about: the point on the bisector at
/// `p1 + (m - p1) L^2 / |m - p1|^2` (`m` the chord's middle, `L` a leg).
fn arc_centre(p0: Point3, p1: Point3, p2: Point3) -> Option<(Point3, Vec3)> {
    let m = Point3::new(
        0.5 * (p0.x + p2.x),
        0.5 * (p0.y + p2.y),
        0.5 * (p0.z + p2.z),
    );
    let h = m - p1;
    let h2 = h.length_squared();
    let l = 0.5 * ((p1 - p0).length() + (p2 - p1).length());
    if !h2.positive() {
        return None;
    }
    let c = p1 + h * (l * l / h2);
    let z = (p0 - c).cross(p1 - p0).normalized()?.as_vec();
    Some((c, z))
}

#[cfg(test)]
mod tests;
