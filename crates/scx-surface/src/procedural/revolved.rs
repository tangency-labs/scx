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
//! **A circle** (row PF4546). A generator that is a circle's arc, a rational quadratic net
//! (a torus's or a sphere's meridian), has the concentric arc for its offset meridian, at the
//! same parameter: `g~ = c + (1 + σ d / r) (g - c)`, the net scaled about the centre `c` by
//! that much, its weights and knots kept (the normal is the radius, `σ` its sense). The pin
//! offsets a `Torus` to the torus of minor radius `r + σ d`, and a circle generator to a
//! circle (`SurfOfRevolution::create_offset_surface`, `create_simple_offset`), exactly. The
//! route is decided from the geometry before anything is fitted, after the same regularity
//! checks, in every mode (nothing is deferred): a generator read as arcs of one circle
//! ([`one_circle`], within [`RECOGNISED`], whose gap is the bound) takes it; any other, a
//! pole or a range cut at the axis takes the fit. Closer than any fit, and no search, and its
//! margins continue along the circle (a rational quadratic end piece's own continuation).
//! The offset is also read as the torus it is ([`RevolvedOffset::torus`], slice 2): the
//! circle's centre and the offset radius about the axis, decided from the two radii, a ring
//! torus only (a tube reaching the axis, a spindle, horn or sphere, keeps the revolution).
//! The surface stays the net on the source's `uv` (a torus's angles are no affine image of
//! the arcs' rational parameter, so no pcurve would carry over); a caller that writes the
//! face's pcurves again takes the torus. Where the pin keeps its `SurfOfRevolution`, scx gives
//! the exact torus, which the closed-form sections and the check read as one.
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
//!   meridian, [`RevolvedError::Apex`], unless the caller takes the surface with its rim there
//!   ([`offset_revolved_rimmed`]);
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
//! **A rim** ([`offset_revolved_rimmed`]). An apex whose offset leaves the axis has its
//! meridian's offset end off the axis, on the circle its normals sweep: the revolution is
//! regular there, an end as any other off the axis, and stops at that rim (the pin's
//! `create_offset_surface`, which offsets the whole generator). What closes the rim, the ball
//! about the apex, is the caller's face to make.
//!
//! **An end off the axis** whose offset lies past it (`ρ~ < 0` there: a barrel's meridian
//! moved in so far that its rim's offset passes the axis) is cut the same way, where the
//! offset crosses the axis walking in from that end, and the cut is the offset's pole: the
//! part past the axis would be a fin across it. This is the pin's
//! `generatrix_side_between_crossings` (solidcraft#28696), which cuts the offset meridian at
//! every crossing of the axis not within its tolerance of an end and keeps the one stretch
//! on the generatrix's side. A further crossing beyond the walk stays a
//! [`RevolvedError::CrossesAxis`] (the pin, with several stretches on that side, cuts nothing).
//!
//! Undecided after that many halvings ([`MAX_PIECES`]) is [`RevolvedError::Undecided`]. As for every local
//! offset check, two far parts of the offset meeting are not decided here.
//!
//! **A collapse everywhere** ([`collapses_everywhere`], the pin's `SurfOfRevolution`
//! `OffsetCollapses`, WR-567): the offset passes every centre of curvature of the generator,
//! as a round inset past its radius does, so it is no surface and a body drops the face. It is
//! the mirror of the regularity check: `λ < 0` enclosed on every piece, with `d` widened by
//! the tolerance (`|d| + tol` past every radius of curvature on the offset's side, the pin's
//! `rho - along < tol`). Any piece proved `λ > 0`, a point of it at `λ >= 0`, or a piece
//! undecided within them ([`MAX_PIECES`]), is no such collapse. It replaces the pin's Bernstein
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
//! [`RECOGNISED`] of its size, and how far it really is from the revolution is added to the
//! bound.
//!
//! **A net's normals** (row PF5101). That slack holds the net's points, not its normals: on a
//! span as short as `l` a point's displacement `e` turns the normal by `e / l`. The offset
//! goes along the net's own normals, so how far those stand from the revolution's is bounded
//! span by span from the net's points and weights as they are ([`normals`]), and `|d|` times
//! that, with how far the points really are, is the reading's part of the bound. A net for
//! which it is more than a quarter of the asked bound ([`TURNED`]), or is not found, is offset
//! as any other net, not here; a meridian's arcs for which it is, are fitted. Decided before
//! anything is fitted. A pole's row has to be one point: beside points a rounding apart the
//! net's own normal is anything, however small the rounding.

use std::collections::VecDeque;
use std::fmt;
use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Proofs};
use scx_num::certified::gamma;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::{Ivl, cmax, norm3_upper};
use scx_num::jet::Jet2;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within_under};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

use super::dual::D1;
use super::{Definition, FRAC_1_SQRT_2, Procedural, ProceduralError, Profile, Revolution};
use crate::{SideMargins, Surface, Torus, extend_ruled_past};

/// The halvings the regularity checks may make, past one for each piece between the generator's
/// own breaks, before the offset is [`RevolvedError::Undecided`] ([`most_halvings`]).
pub const MAX_PIECES: usize = 1 << 12;

/// The halvings a check that starts from `first` pieces may make in all: a pool of `first` and
/// [`MAX_PIECES`] more, which any piece may draw on more than once. A wall's piece takes one, its
/// radius over the whole of it enclosed only to between 0 and twice itself, so a wall of any
/// number of spans is decided.
const fn most_halvings(first: usize) -> usize {
    first.saturating_add(MAX_PIECES)
}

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

/// The highest degree of a generator read in Taylor form ([`Meridian::taylor`]).
const TAYLOR: usize = 7;

/// How much of the asked bound a net's, or a meridian's arcs', distance from what it is read as
/// may each take, its points' and its turned normals' (module docs, "A net's normals"). The
/// whole is held against the asked bound at the end ([`held`]). Only spans so short that a
/// point's slack over their length counts take much of it.
const TURNED: f64 = 0.25;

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
    /// The bound of the gap between the surface and the exact offset at the same `uv`, a net's
    /// being that of the surface of its points and weights ([`normals`], "A pole"); under
    /// [`Proofs::Defer`] the meridian fit's part of it is the fit's sampled estimate, not a
    /// bound ([`Self::deferred`]).
    pub bound: f64,
    /// `None` where the meridian's fit is certified ([`Proofs::Prove`]); under
    /// [`Proofs::Defer`] the basis its estimate carries, [`Basis::Deferred`] owing
    /// [`scx_num::cert::Owed::FitWithin`] (module docs, "Under `Proofs::Defer`"). A caller
    /// that holds the operation's context notes it on the face it builds (row PF2826).
    pub deferred: Option<Basis>,
    /// The torus the offset is, where the generator reads as one circle's arcs (module docs,
    /// "A circle") whose centre stands off the axis by more than the offset tube's radius:
    /// [`Self::surface`] is its exact image on the source's `uv`, and a caller that writes
    /// its face's pcurves again takes the torus itself. `None` for any other offset, and for
    /// a spindle, horn or sphere (the tube reaching the axis), which keep the revolution.
    pub torus: Option<Torus>,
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
        /// The middle of the piece where it was found; for a caller whose face lies past the end the
        /// offset was cut at, that cut.
        at: f64,
    },
    /// The checks were not decided within their own halvings ([`MAX_PIECES`]), which no budget raises.
    /// `Unsupported`.
    Undecided {
        /// The middle of the first piece left undecided.
        at: f64,
    },
    /// The meridian's fit failed. A context frame: the cause through
    /// [`std::error::Error::source`].
    Fit(FitError),
    /// The meridian's fit stopped past its aim, or the offset's whole bound is past the one
    /// asked. `Unsupported`.
    NotWithin {
        /// The fit's bound when it stopped, or the whole.
        bound: f64,
        /// Why the search stopped: `Within` where the fit held its aim and the whole does not.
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
            Self::OffPlane
            | Self::Periodic
            | Self::Apex { .. }
            | Self::Undecided { .. }
            | Self::NotWithin { .. } => ErrorKind::Unsupported,
            Self::NoTangent { .. }
            | Self::Fold { .. }
            | Self::Collapses { .. }
            | Self::CrossesAxis { .. } => ErrorKind::Refused,
            Self::Exhausted => ErrorKind::Exhausted,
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
/// `v`), or is a net whose own normals are not proved near enough the revolution's for `d`
/// (module docs, "A net's normals"): its offset is any other net's.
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
    offset_ending(surface, d, (within, None), proofs, budget, stop)
}

/// [`offset_revolved`], an apex whose offset ends more than `least` mm off the axis kept as an
/// end on a rim there (module docs, "A rim"): the surface is open at the apex, and the caller
/// closes the rim or leaves it. One that ends nearer the axis is [`RevolvedError::Apex`].
///
/// # Errors
///
/// As [`offset_revolved`].
pub fn offset_revolved_rimmed(
    surface: &Surface,
    d: f64,
    (within, least): (f64, f64),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RevolvedOffset>, RevolvedError> {
    offset_ending(surface, d, (within, Some(least)), proofs, budget, stop)
}

/// [`offset_revolved`] where `rim` is `None`, else [`offset_revolved_rimmed`].
fn offset_ending(
    surface: &Surface,
    d: f64,
    (within, rim): (f64, Option<f64>),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<RevolvedOffset>, RevolvedError> {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => {
                revolution_offset(r, d, (within, rim), proofs, budget, stop).map(Some)
            }
            _ => Ok(None),
        },
        Surface::Nurbs(n) => {
            if let Some(r) = NurbsRevolution::of(n) {
                return r.offset(n, d, (within, rim), proofs, budget, stop);
            }
            // A net whose turn runs along `v` (the pin's `swap_uv`; `derive_revolution` reads
            // `u`, then `v`): read swapped, whose normal is the other way, so offset by `-d`,
            // and swapped back onto the source's `uv`. A reading, exact both ways: nothing is
            // loosened or asked again.
            let t = n.swapped();
            match NurbsRevolution::of(&t) {
                Some(r) => r
                    .offset(&t, -d, (within, rim), proofs, budget, stop)
                    .map(|o| {
                        o.map(|o| RevolvedOffset {
                            surface: match o.surface {
                                Surface::Nurbs(m) => Surface::Nurbs(Arc::new(m.swapped())),
                                other => other,
                            },
                            // the swapped reading's normal is the other way: the source's sense
                            torus: o.torus.map(|t| t.placed(*t.frame(), t.sense().reversed())),
                            ..o
                        })
                    }),
                None => Ok(None),
            }
        }
        _ => Ok(None),
    }
}

/// `n`, a net [`offset_revolved`] reads as a revolution, continued along its meridian past the
/// face's box `fb` by `margins` ([`extend_ruled_past`]), for the offset by `d` to be made
/// of (row PF5863); with it the margins left, those past the sides its turn ends at, for the
/// offset itself: its rows are circular arcs, whose own continuation is the circle. `None`
/// where `n` is read as no revolution.
///
/// Past the sides `ruled` holds (in the box sides' order `u` low, high, `v` low, high; read at
/// the meridian's ends only) the meridian goes on straight along its end tangent, past the others
/// by its own polynomial ([`extend_ruled_past`], row PF9013); third, what the straight growth owes.
/// The offset of the straight part is the offset meridian's own end tangent.
///
/// The offset meridian is a fit, and a fit says nothing past the range it was made over:
/// continued there by its own polynomial it left the exact offset by up to eight times the
/// zone with nothing recorded. The generator is the exact curve, so it is continued first and
/// its offset fitted, and bounded, over all of it.
///
/// Past an end the continuation runs only as far as the offset is proved regular (`λ > 0`, both
/// the generator and its offset clear of the axis; module docs), walked outwards in steps
/// halved where the enclosure does not prove them, down to `2^-10` of the way: past a fold the
/// offset is no surface to continue onto. An edge that needs more finds the net ends short.
///
/// The work charged is one unit a step, and one for every [`CONTROLS`] of the continued meridian,
/// whether it is taken or not ([`on_its_side`]).
///
/// # Errors
///
/// [`RevolvedError::Exhausted`] and [`RevolvedError::Stopped`] from `budget` and `stop`;
/// [`RevolvedError::Built`] and [`RevolvedError::Net`] for a net that is refused.
pub fn continued_along_meridian(
    n: &Arc<NurbsSurface<3>>,
    fb: Extent2d,
    (margins, ruled): (SideMargins, [bool; 4]),
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, SideMargins, Vec<Owed>)>, RevolvedError> {
    let none = SideMargins::default();
    let along_v = SideMargins {
        v_min: margins.v_min,
        v_max: margins.v_max,
        ..none
    };
    let along_u = SideMargins {
        u_min: margins.u_min,
        u_max: margins.u_max,
        ..none
    };
    // The source read, and whether its turn runs along `v` (read swapped, its normal the other
    // way, as [`offset_revolved`] reads it).
    let (read, turns_v) = match NurbsRevolution::of(n) {
        Some(r) => (r, false),
        None => match NurbsRevolution::of(&n.swapped()) {
            Some(r) => (r, true),
            None => return Ok(None),
        },
    };
    let (meridian, turn) = if turns_v {
        (along_u, along_v)
    } else {
        (along_v, along_u)
    };
    let source = Surface::Nurbs(Arc::clone(n));
    let [u_low, u_high, v_low, v_high] = ruled;
    let straight = if turns_v {
        [u_low, u_high, false, false]
    } else {
        [false, false, v_low, v_high]
    };
    let (grown, _, owed) = extend_ruled_past(&source, fb, meridian, straight, budget, stop);
    let Surface::Nurbs(g) = &grown else {
        return Ok(Some((source, turn, owed)));
    };
    let of = |e: Extent2d| {
        if turns_v {
            e.x_interval()
        } else {
            e.y_interval()
        }
    };
    let (have, to) = (of(n.domain()), of(g.domain()));
    let as_read = |m: &NurbsSurface<3>| {
        if turns_v {
            NurbsRevolution::of(&m.swapped())
        } else {
            NurbsRevolution::of(m)
        }
    };
    let Some(profile) = as_read(g).filter(|_| to != have) else {
        return Ok(Some((source, turn, owed)));
    };
    let r = profile.revolution()?;
    let along = [if turns_v { -d } else { d }, 0.0].map(|d| Meridian::bare(&r, &read, d));
    let clear = |a: f64, b: f64| along.iter().all(|m| m.clear(a, b));
    let kept = Extent1d::new(
        reach(clear, have.min(), to.min(), budget, stop)?,
        reach(clear, have.max(), to.max(), budget, stop)?,
    );
    let Some(kept) = kept.filter(|k| *k != have) else {
        return Ok(Some((source, turn, owed)));
    };
    let made = if kept == to {
        Arc::clone(g)
    } else {
        let whole = g.domain();
        let cut = if turns_v {
            Extent2d::from_bounds(kept.min(), whole.y_min(), kept.max(), whole.y_max())
        } else {
            Extent2d::from_bounds(whole.x_min(), kept.min(), whole.x_max(), kept.max())
        };
        let Some(cut) = cut else {
            return Ok(Some((source, turn, owed)));
        };
        Arc::new(g.restrict(&cut).map_err(RevolvedError::Net)?)
    };
    let clear = match as_read(&made) {
        Some(r) => on_its_side(&r, &read, budget, stop)?,
        None => false,
    };
    let base = if clear { Surface::Nurbs(made) } else { source };
    Ok(Some((base, turn, owed)))
}

/// The controls of a meridian [`on_its_side`] reads for one unit of work.
const CONTROLS: usize = 64;

/// Whether the offset may be made of the continued net `made`: its meridian's controls stand on the
/// near side of the axis of `source`, the net continued. The offset reads the half-plane off them
/// ([`Meridian::new`]), and they may pass the axis where the curve itself does not.
///
/// An end that is a pole stands off the axis by a rounding, on either side of it (row PF10695), so
/// an end control alone may pass it, under two conditions.
///
/// - It passes the axis by no more than the rounding of a point placed from the axis's. Far from the
///   origin that is more than [`Meridian::new`] takes for a pole: 4e-6 mm for a net of 10 mm at
///   `2^30`, against 1e-8.
/// - It is an end [`Meridian::new`] takes for a pole, with half its allowance. What is tested there
///   is not the control but the point the curve is evaluated to at the end, which far from the origin is
///   off the control by the rounding of the product by its weight and of the division. So both are
///   held to it, the point as the offset will compute it ([`end_slope`]), about the axis it will read. An
///   end that may not pass is not continued.
///
/// Where the meridian meets the axis square at such an end, the offset has a pole there: the end is
/// put on the axis, and how far the net's own points there are from it is in the bound
/// ([`normals`], `Off::moved`). An apex, which does not meet it square, goes the way of every apex: its
/// offset is cut where it crosses the axis, refused, or left off it as a rim (module docs, "A rim").
///
/// The work charged is one unit for every [`CONTROLS`] read, and as many again to read the end's
/// point where a control has passed the axis within the first condition.
fn on_its_side(
    made: &NurbsRevolution,
    source: &NurbsRevolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halted> {
    let points = made.profile.points();
    let last = points.len().saturating_sub(1);
    // the longest reach from the source's centre and from the net's own, and the ends past the
    // axis: how far past, and how far from the net's own axis
    let (mut from_source, mut from_own) = (0.0_f64, 0.0_f64);
    let (mut low, mut high) = ((0.0_f64, 0.0_f64), (0.0_f64, 0.0_f64));
    for (block, some) in points.chunks(CONTROLS).enumerate() {
        stop.check().map_err(|_| Halted::Stopped)?;
        budget.charge(1).map_err(|_| Halted::Exhausted)?;
        for (j, p) in (block * CONTROLS..).zip(some) {
            let p = Point3::from_array(*p);
            let (off, own) = (p - source.centre, p - made.centre);
            from_source = from_source.max(off.length());
            from_own = from_own.max(own.length());
            let out = off.dot(source.x);
            if out >= 0.0 {
                continue;
            }
            if j != 0 && j != last {
                return Ok(false);
            }
            let end = if j == 0 { &mut low } else { &mut high };
            *end = (-out, (own - made.z * own.dot(made.z)).length());
        }
    }
    let rounding = gamma(32) * (source.centre.to_vec().length() + from_source);
    let pole = 0.5 * PLANE * from_own;
    let near = |(out, radius): (f64, f64)| out <= rounding && radius <= pole;
    if !(near(low) && near(high)) {
        return Ok(false);
    }
    let ends = [(low, Approach::Above), (high, Approach::Below)];
    if ends.iter().all(|((out, _), _)| *out == 0.0) {
        return Ok(true);
    }
    for _ in points.chunks(CONTROLS) {
        stop.check().map_err(|_| Halted::Stopped)?;
        budget.charge(1).map_err(|_| Halted::Exhausted)?;
    }
    let Ok(r) = made.revolution() else {
        return Ok(false);
    };
    let range = r.profile.range;
    Ok(ends.into_iter().all(|((out, _), side)| {
        let s = match side {
            Approach::Above => range.min(),
            Approach::Below => range.max(),
        };
        out == 0.0
            || r.radial(end_slope(&r.profile, s, side).0 - r.origin)
                .length()
                <= pole
    }))
}

/// A generator's point and first derivative at `s` in `f64`, the span at a break picked by `side`.
fn end_slope(profile: &Profile, s: f64, side: Approach) -> (Point3, Vec3) {
    let g = profile.point_on(D1::u(s), s, side);
    (g.map(|c| c.v), g.map(|c| c.du).to_vec())
}

/// Why [`reach`] ended before it was done.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Halted {
    /// The budget ran out.
    Exhausted,
    /// The caller stopped it.
    Stopped,
}

impl From<Halted> for RevolvedError {
    fn from(h: Halted) -> Self {
        match h {
            Halted::Exhausted => Self::Exhausted,
            Halted::Stopped => Self::Stopped,
        }
    }
}

/// How often a step outwards is halved ([`reach`]): down to `2^-10` of the way.
const HALVINGS: u32 = 10;

/// How far from `from` towards `to` every stretch walked is `clear` (its least and greatest
/// parameter): the end of the last one that is, `from` where none is. Every step taken moves
/// strictly on, and no more than [`HALVINGS`] are halved, so it ends whatever the floats: a step
/// too small to leave the parameter it starts from ends it there.
pub(super) fn reach(
    clear: impl Fn(f64, f64) -> bool,
    from: f64,
    to: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, Halted> {
    let (mut at, mut step, mut halved) = (from, to - from, 0);
    while at != to {
        stop.check().map_err(|_| Halted::Stopped)?;
        budget.charge(1).map_err(|_| Halted::Exhausted)?;
        let next = if (to - at).abs() <= step.abs() {
            to
        } else {
            at + step
        };
        if next == at {
            break;
        }
        if clear(at.min(next), at.max(next)) {
            at = next;
        } else if halved == HALVINGS {
            break;
        } else {
            halved += 1;
            step *= 0.5;
        }
    }
    Ok(at)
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
    /// How far, in mm, the net may stand from the exact revolution of `meridian`: proved by
    /// [`net_revolution_proved`]. From [`net_revolution`] it is what the reading allows each point,
    /// which is less than the net's own distance where a span's ends are almost opposite each other
    /// (row `PF11725`).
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
    let gap = nr.slack;
    Some(nr.told(turn, gap))
}

/// As [`net_revolution`], with a gap that is proved from the net's own points and weights in place of
/// the one the reading allows: every point of the net is within [`NetRevolution::gap`] of the
/// revolution of the meridian about the axis. `None` also where no finite gap is proved.
///
/// The reading draws the turn's circle from the points of one row and holds the other rows against
/// that row, so where a span's ends are almost opposite each other, a circle's radius a little off
/// there is far off between them, unseen. The proof ([`NurbsRevolution::proved_gap`]) holds the row
/// against the circle.
#[must_use]
pub fn net_revolution_proved(n: &NurbsSurface<3>) -> Option<NetRevolution> {
    net_revolution_proved_paid(n, &mut |_| Some(()))
}

/// [`net_revolution_proved`] for a caller that pays: `pay` is told the controls of each line of the
/// net, and the knots of each block, before a pass reads them, and ends the reading by `None`. The
/// answer is then `None` too: the caller knows that it ended it.
pub(crate) fn net_revolution_proved_paid(
    n: &NurbsSurface<3>,
    pay: &mut impl FnMut(usize) -> Option<()>,
) -> Option<NetRevolution> {
    match NurbsRevolution::of_paid(n, pay) {
        Some(nr) => {
            let gap = nr.proved_gap(n, pay)?;
            Some(nr.told(ParamAxis::U, gap))
        }
        // perf: as [`net_revolution`]
        None if n.degree(ParamAxis::V) == 2 => {
            pay(n.points().points().len())?;
            let n = n.swapped();
            let nr = NurbsRevolution::of_paid(&n, pay)?;
            let gap = nr.proved_gap(&n, pay)?;
            Some(nr.told(ParamAxis::V, gap))
        }
        None => None,
    }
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
    let mut read = None;
    let r = match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Revolution(r) => r,
            _ => return Ok(None),
        },
        Surface::Nurbs(n) => match NurbsRevolution::of(n) {
            Some(nr) => {
                made = nr.revolution()?;
                read = Some((nr, n));
                &made
            }
            None => return Ok(None),
        },
        _ => return Ok(None),
    };
    match Meridian::new(r, widened, None) {
        // A net whose own offset may be past `tol` from the revolution's is not decided by the
        // revolution.
        Ok(m)
            if read.is_some_and(|(nr, n)| {
                !nr.normals_off(n, &m)
                    .is_some_and(|off| off.at(widened) <= tol.abs())
            }) =>
        {
            Ok(None)
        }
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

/// A procedural revolution's offset: the revolution of the fitted meridian; `rim` as
/// [`Meridian::new`]'s.
pub(crate) fn revolution_offset(
    r: &Revolution,
    d: f64,
    (within, rim): (f64, Option<f64>),
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<RevolvedOffset, RevolvedError> {
    let meridian = Meridian::new(r, d, rim)?;
    let (curve, bound, deferred, circle) = meridian.fitted(within, proofs, budget, stop)?;
    let bound = held(bound, within)?;
    let torus = circle.and_then(|c| c.torus(r.origin, r.axis.as_vec()));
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
        torus,
    })
}

/// `bound`, an offset's whole, where it is within what was asked: the parts each hold a share of
/// it ([`TURNED`], a tenth for the fit), but for a cut's gap and the meridian's own distance off
/// its half-plane, which have none.
fn held(bound: f64, within: f64) -> Result<f64, RevolvedError> {
    if bound <= within {
        Ok(bound)
    } else {
        Err(RevolvedError::NotWithin {
            bound,
            ended: Ended::Within,
        })
    }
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
    /// Whether the generator is a spline with no weights, or one and the same everywhere.
    polynomial: bool,
}

impl<'a> Meridian<'a> {
    /// `r`'s generator moved by `d` in the half-plane of the net `read`, for its regularity on
    /// a stretch ([`Meridian::clear`]) alone: no end is read as a pole and nothing is cut.
    fn bare(r: &'a Revolution, read: &NurbsRevolution, d: f64) -> Self {
        Self {
            profile: &r.profile,
            origin: read.centre,
            x: read.x,
            t: read.z.cross(read.x),
            d,
            poles: [None, None],
            range: r.profile.range,
            cut_gap: 0.0,
            breaks: Vec::new(),
            polynomial: polynomial(&r.profile),
        }
    }

    /// The source for `r`'s offset by `d`, its half-plane and poles checked. An apex whose
    /// offset leaves the axis is refused, or, ending more than `rim` off it, is an end off the
    /// axis (module docs, "A rim").
    fn new(r: &'a Revolution, d: f64, rim: Option<f64>) -> Result<Self, RevolvedError> {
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
            polynomial: polynomial(profile),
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
                // An end off the axis whose offset lies past it (a barrel's meridian moved in
                // past the axis just inside its rim): the offset meridian crosses the axis
                // between that end and the rest, and is cut there, the stretch on the
                // generator's side kept, its end a pole (the pin's
                // `generatrix_side_between_crossings`, solidcraft#28696, which cuts at every
                // crossing not at an end and keeps the one stretch on the generatrix's side).
                if m.factors(end, m.piece_at(end, side)).1 < 0.0 {
                    m.cut_at_axis(k == 1)?;
                }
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
                let off = x.dot(t.cross(dg)) * d / len;
                if off.partial_cmp(&0.0) != Some(std::cmp::Ordering::Less) {
                    if rim.is_some_and(|least| off > least) {
                        continue;
                    }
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
    /// the axis, the axis point there the offset's pole (module docs, "An apex"; an end off
    /// the axis whose offset lies past it is cut the same way, "An end off the axis"). The crossing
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
        let rho = |s: f64, piece: (f64, f64)| self.factors(s, piece).1;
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
        let (most, mut pieces) = (most_halvings(stack.len()), 0);
        // `ρ~` rises leaving the apex over every piece the walk passes.
        let (near, far) = loop {
            let Some((near, far)) = stack.pop() else {
                return Err(RevolvedError::CrossesAxis { at: end });
            };
            let (a, b) = if high { (far, near) } else { (near, far) };
            let mid = 0.5 * (a + b);
            let (lam, _, slope) = self.factors_over(a, b, (a, b));
            if lam.is_positive() && (slope * Ivl::from(sense)).is_positive() {
                if rho(far, (a, b)) > 0.0 {
                    break (near, far);
                }
                continue;
            }
            if pieces >= most || !(a < mid && mid < b) {
                return Err(RevolvedError::Undecided { at: mid });
            }
            pieces += 1;
            stack.push((mid, far));
            stack.push((near, mid));
        };
        // Bisection to adjacent floats over the last piece walked, where the crossing is (`ρ~`
        // is not positive at the far end of any before it), read on that piece alone: `inside`
        // keeps `ρ~ <= 0`, `outside` `ρ~ > 0`.
        let last = if high { (far, near) } else { (near, far) };
        let (mut inside, mut outside) = (near, far);
        loop {
            let mid = 0.5 * (inside + outside);
            if mid == inside || mid == outside {
                break;
            }
            if rho(mid, last) > 0.0 {
                outside = mid;
            } else {
                inside = mid;
            }
        }
        // The cut at the side whose `ρ~` is nearer zero, the apex itself never.
        let cut = if inside != end && rho(inside, last).abs() <= rho(outside, last).abs() {
            inside
        } else {
            outside
        };
        self.range = if high {
            Extent1d::new(range.min(), cut)
        } else {
            Extent1d::new(cut, range.max())
        }
        .ok_or(RevolvedError::CrossesAxis { at: cut })?;
        // The kept part's own end: its gap from the axis and its point are read on its side.
        let kept = if high {
            Approach::Below
        } else {
            Approach::Above
        };
        self.cut_gap = self.factors(cut, self.piece_at(cut, kept)).1.abs();
        let moved = Point3::from_array(self.offset_point(cut, kept));
        let z = self.x.cross(self.t);
        let pole = self.origin + z * (moved - self.origin).dot(z);
        if let Some(slot) = self.poles.get_mut(usize::from(high)) {
            *slot = Some(pole);
        }
        Ok(())
    }

    /// The offset's point at `s`, in `f64`, read off the generator (no pole put on the axis),
    /// the span at a break picked by `side`.
    fn offset_point(&self, s: f64, side: Approach) -> [f64; 3] {
        let g = self.profile.point_on(D1::u(s), s, side);
        let p = g.map(|c| c.v).to_vec();
        let n = self.t.cross(g.map(|c| c.du).to_vec());
        (p + n * (self.d / n.length())).to_array()
    }

    /// The generator's point and first derivative at `s` in `f64`, the span at a break picked
    /// by `side`.
    fn slope(&self, s: f64, side: Approach) -> (Point3, Vec3) {
        end_slope(self.profile, s, side)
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
    /// of a deferred fit, regularity checked first (proved in both modes); with the offset
    /// circle where the meridian is the concentric arc.
    fn fitted(
        &self,
        within: f64,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(NurbsCurve<3>, f64, Option<Basis>, Option<Tube>), RevolvedError> {
        self.regular(within, budget, stop)?;
        // A circle's arc offsets to the concentric arc (module docs, "A circle"), as the pin
        // offsets a torus to a torus and a circle generator to a circle: decided up front.
        if let Some((curve, bound, circle)) = self.concentric(within)? {
            return Ok((curve, bound, None, Some(circle)));
        }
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
        Ok((
            fitted.curve,
            fitted.bound + self.cut_gap,
            fitted.deferred,
            None,
        ))
    }

    /// A circle's offset meridian in closed form (module docs, "A circle"): the generator's
    /// rational quadratic net scaled about its circle's centre by `1 + σ d / r`, weights and
    /// knots kept, with the gap the circle's reading allows. Decided from the geometry before
    /// anything is fitted, never after: `None` where the generator is no chain of rational
    /// quadratic arcs of one circle over the whole range ([`one_circle`]), the arcs' own normals
    /// are not proved to keep the offset within its share of the bound ([`TURNED`]), or the offset has a pole or a
    /// range cut at the axis (those take the fit).
    ///
    /// # Errors
    ///
    /// [`RevolvedError::Collapses`] where the scale is not positive (the offset passes the
    /// circle's centre; [`Meridian::regular`] refuses that first); the scaled net refused.
    fn concentric(&self, within: f64) -> Result<Option<(NurbsCurve<3>, f64, Tube)>, RevolvedError> {
        if self.cut_gap != 0.0 || self.poles.iter().any(Option::is_some) {
            return Ok(None);
        }
        let Some(g) = self.profile.nurbs() else {
            return Ok(None);
        };
        let Some(ws) = g.weights() else {
            return Ok(None);
        };
        if g.degree() != 2 || g.domain() != self.range || !bezier(g.knot_vector()) {
            return Ok(None);
        }
        let pts: Vec<Point3> = g.points().iter().map(|&p| Point3::from_array(p)).collect();
        let size = pts
            .iter()
            .map(|p| p.to_vec().length())
            .fold(0.0_f64, f64::max)
            .max(f64::MIN_POSITIVE);
        let slack = RECOGNISED * size;
        let Some((centre, axis, r)) = one_circle(&pts, ws, slack) else {
            return Ok(None);
        };
        // The offset goes along the arcs' own normals, which a short arc's points turn by far
        // more than they are off the circle ([`normals`]).
        let bound = match normals::circle_off(&pts, ws, (centre, axis, r), size) {
            Some(off) if off.at(self.d) <= within * TURNED => off.at(self.d),
            _ => return Ok(None),
        };
        // The offset's normal at the start, `t x g'`, along the radius out (σ = 1) or in.
        let (start, dg) = self.slope(self.range.min(), Approach::Above);
        let out = self.t.cross(dg).dot(start - centre);
        if out == 0.0 {
            return Ok(None);
        }
        let k = 1.0 + out.signum() * self.d / r;
        if !k.positive() {
            return Err(RevolvedError::Collapses { radius: r });
        }
        let scaled: Vec<[f64; 3]> = pts
            .iter()
            .map(|&p| (centre + (p - centre) * k).to_array())
            .collect();
        let curve = NurbsCurve::new(g.knot_vector().clone(), scaled, Some(ws.to_vec()))
            .map_err(|e| RevolvedError::Fit(FitError::Nurbs(e)))?;
        // The normal `t x g'` is `S_u x S_v`: out of the tube is a torus's forward sense.
        let sense = if out > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let tube = Tube {
            centre,
            radius: k * r,
            sense,
        };
        Ok(Some((curve, bound, tube)))
    }

    /// `λ > 0` over the range, and the offset parallels' radius positive off the poles
    /// (module docs). A fold found at a point is [`RevolvedError::Collapses`] where the offset,
    /// widened by `tol`, passes every centre of curvature.
    fn regular(&self, tol: f64, budget: &mut Budget, stop: &Stop) -> Result<(), RevolvedError> {
        let mut queue = self.pieces();
        let (most, mut pieces) = (most_halvings(queue.len()), 0);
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
            if pieces >= most || !(a < mid && mid < b) {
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

    /// The piece between two breaks the range leaves `s` by on `side`; one of no length, on
    /// which nothing is defined, where the range has none there.
    fn piece_at(&self, s: f64, side: Approach) -> (f64, f64) {
        self.pieces()
            .into_iter()
            .find(|&(a, b)| match side {
                Approach::Above => a <= s && s < b,
                Approach::Below => a < s && s <= b,
            })
            .unwrap_or((s, s))
    }

    /// `λ < 0` on every piece (module docs): the largest radius of curvature on the offset's
    /// side, `|d| / (1 - λ)` at the top of `λ`'s enclosure, or `None` where a piece is proved
    /// `λ > 0`, a piece's middle has `λ >= 0`, or a piece is left undecided.
    fn everywhere(&self, budget: &mut Budget, stop: &Stop) -> Result<Option<f64>, RevolvedError> {
        let mut queue = self.pieces();
        let (most, mut pieces) = (most_halvings(queue.len()), 0);
        let mut radius = 0.0_f64;
        while let Some((a, b)) = queue.pop_front() {
            stop.check().map_err(|_| RevolvedError::Stopped)?;
            budget.charge(1).map_err(|_| RevolvedError::Exhausted)?;
            let (lam, _, _) = self.factors_over(a, b, (a, b));
            if lam.hi < 0.0 {
                radius = radius.max(self.d.abs() / (1.0 - lam.hi));
                continue;
            }
            let mid = 0.5 * (a + b);
            let (at_mid, _, _) = self.factors(mid, (a, b));
            #[allow(clippy::neg_cmp_op_on_partial_ord)] // a NaN is no proof either
            if lam.is_positive() || !(at_mid < 0.0) || pieces >= most || !(a < mid && mid < b) {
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
        let (lam, rho, slope) = self.factors_over(a, b, (a, b));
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
        let (lam, rho, slope) = self.factors(mid, (a, b));
        let dg = self.profile.point_within(D1::u(mid), (a, b));
        let dg = dg.map(|c| c.du).to_vec();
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

    /// The generator and its derivative over `[a, b]`, inside one of its `piece`s, in Taylor form
    /// about the middle `m`: `g(s) = sum_k g^(k)(m) (s - m)^k / k!`, exact on one polynomial span,
    /// each `g^(k)(m)` enclosed at the point. The basis form's second derivative is too wide by about
    /// the first over the span's length, whatever the curve does, so on a meridian that is a fit
    /// already, hundreds of short spans, each had to be halved many times to be decided (row
    /// `PF14321`). `None` where the generator is no polynomial spline of degree [`TAYLOR`] or less:
    /// it is read in the basis form.
    fn taylor(&self, a: f64, b: f64, piece: (f64, f64)) -> Option<(Point3<Jet2>, Vec3<Jet2>)> {
        let super::Shape::Nurbs(n) = &self.profile.shape else {
            return None;
        };
        let p = n.degree();
        if !self.polynomial || p > TAYLOR || !(piece.0 <= a && a < b && b <= piece.1) {
            return None;
        }
        let knots = n.knot_vector();
        let span = knots.span(piece.0, Approach::Above).ok()?;
        if span != knots.span(piece.1, Approach::Below).ok()? {
            return None;
        }
        let m = a + 0.5 * (b - a);
        let (at, ds) = n.jet_on_piece::<Ivl, TAYLOR>(span, Ivl::from(m))?;
        let s = Jet2::variable(Ivl::new(a, b)) - Jet2::lift_ivl(Ivl::from(m));
        // Horner's rule on the derivatives from the `first` on
        let sum = |first: usize| {
            let mut acc = [Jet2::lift_ivl(Ivl::from(0.0)); 3];
            for k in (first..=p).rev() {
                let d = match k {
                    0 => at,
                    k => *ds.get(k - 1)?,
                };
                let by = Jet2::lift_ivl(Ivl::from(1.0 + (k - first) as f64));
                for (x, d) in acc.iter_mut().zip(d) {
                    *x = Jet2::lift_ivl(d) + s * *x / by;
                }
            }
            Some(Point3::from_array(acc))
        };
        Some((sum(0)?, sum(1)?.to_vec()))
    }

    /// `(λ, ρ~, ρ')` over `[a, b]` inside `piece`, from the generator's Taylor form where it has one
    /// ([`Meridian::taylor`]).
    fn factors_over(&self, a: f64, b: f64, piece: (f64, f64)) -> (Ivl, Ivl, Ivl) {
        match self.taylor(a, b, piece) {
            Some((g, dg)) => {
                self.factors_of(g.map(|c| c.f).to_vec(), dg.map(|c| c.f), dg.map(|c| c.d1))
            }
            None => self.factors(Ivl::new(a, b), piece),
        }
    }

    /// `(λ, ρ~, ρ')` over `s` (module docs), the generator read in a dual of a dual for its
    /// first two derivatives, on the span of the knots `piece` lies in alone: `s` is inside
    /// `piece`, and nothing is defined where a break lies inside that ([`Meridian::pieces`]).
    fn factors<T: Trig>(&self, s: T, piece: (f64, f64)) -> (T, T, T) {
        let x = D1::u(D1::u(s));
        let g = self.profile.point_within(x, piece);
        let p = g.map(|c| c.v.v).to_vec();
        let g1 = g.map(|c| c.v.du).to_vec();
        let g2 = g.map(|c| c.du.du).to_vec();
        self.factors_of(p, g1, g2)
    }

    /// `(λ, ρ~, ρ')` from the generator's point and first two derivatives.
    fn factors_of<T: Trig>(&self, p: Vec3<T>, g1: Vec3<T>, g2: Vec3<T>) -> (T, T, T) {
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

    // perf: on a meridian moved already, of many short spans, the basis form's excess had every span
    // of the fit halved to hundreds of pieces (row `PF14321`).
    fn jet(&self, a: f64, b: f64) -> Option<[Jet2; 3]> {
        let n = &self.breaks;
        let next = n.partition_point(|&k| k <= a);
        let piece = (*n.get(next.checked_sub(1)?)?, *n.get(next)?);
        let (g, dg) = self.taylor(a, b, piece)?;
        let n = self.t.map(Jet2::lift).cross(dg);
        let len = (n.x.sqr() + n.y.sqr() + n.z.sqr()).sqrt();
        Some((g.to_vec() + n * (Jet2::lift(self.d) / len)).to_array())
    }
}

/// Whether `profile` is a spline with no weights, or one and the same everywhere.
fn polynomial(profile: &Profile) -> bool {
    let super::Shape::Nurbs(n) = &profile.shape else {
        return false;
    };
    n.weights()
        .is_none_or(|w| w.iter().all(|x| Some(x) == w.first()))
}

/// The parameters where a generator may fail to be twice differentiable: a NURBS curve's
/// knots, a conic's quarter points, none for a line.
pub(super) fn breaks(profile: &Profile, range: Extent1d) -> Vec<f64> {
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
        Self::of_paid(n, &mut |_| Some(()))
    }

    /// [`NurbsRevolution::of`], paid as [`net_revolution_proved_paid`] is.
    fn of_paid(n: &NurbsSurface<3>, pay: &mut impl FnMut(usize) -> Option<()>) -> Option<Self> {
        if n.degree(ParamAxis::U) != 2 {
            return None;
        }
        bezier_paid(n.knot_vector(ParamAxis::U), pay)?;
        let weights = n.weights()?;
        let pts = n.points();
        let (rows, cols) = (pts.nrows(), pts.ncols());
        if rows < 3 || rows % 2 == 0 {
            return None;
        }
        let at = |i: usize, j: usize| pts.get(i, j).map(|p| Point3::from_array(*p));
        let wt = |i: usize, j: usize| weights.get(i, j).copied();
        // The reference column: the widest row of points.
        let (mut widest, mut size): (Option<(usize, f64)>, f64) = (None, f64::MIN_POSITIVE);
        for j in 0..cols {
            pay(rows)?;
            let spread: f64 = (0..rows)
                .filter_map(|i| Some((at(i, j)? - at(0, j)?).length()))
                .sum();
            size = (0..rows)
                .filter_map(|i| Some(at(i, j)?.to_vec().length()))
                .fold(size, f64::max);
            // the last of those as wide
            if widest.is_none_or(|(_, w)| spread.total_cmp(&w).is_ge()) {
                widest = Some((j, spread));
            }
        }
        let (jr, _) = widest?;
        pay(rows)?;
        let refs: Vec<Point3> = (0..rows).map(|i| at(i, jr)).collect::<Option<_>>()?;
        let omega: Vec<f64> = (0..rows).map(|i| wt(i, jr)).collect::<Option<_>>()?;
        let slack = RECOGNISED * size;
        let (&r0, &w0) = (refs.first()?, omega.first()?);
        let (centre, z, radius) = one_circle(&refs, &omega, slack)?;
        if !(radius - slack).positive() {
            return None;
        }
        let ratios: Vec<f64> = omega.iter().map(|w| w / w0).collect();
        let x = (r0 - centre) * (1.0 / radius);
        let rows_v: Vec<Vec3> = refs.iter().map(|&p| p - centre).collect();
        let mut col_pts = Vec::with_capacity(cols);
        let mut col_w = Vec::with_capacity(cols);
        for j in 0..cols {
            pay(rows)?;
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

    /// The reading as handed out: turning along `turn`, with `gap`.
    fn told(self, turn: ParamAxis, gap: f64) -> NetRevolution {
        NetRevolution {
            centre: self.centre,
            axis: self.z,
            meridian: self.profile,
            turn,
            gap,
        }
    }

    /// How far, in mm, `n`, the net this was read from, may stand from the revolution of its first
    /// column's curve about this axis: proved, in intervals. `None` where that is not finite.
    ///
    /// **The row that turns.** Its points less the centre, brought into the plane square to the axis,
    /// are `R_i`, with weights `c_i`. On a span, `|sum B_i c_i R_i|^2 - r^2 (sum B_i c_i)^2` and
    /// `(sum B_i c_i)^2` are quartics, and with positive weights the second one's Bernstein
    /// coefficients are positive: their quotient, `|R(u)|^2 - r^2` on the row's curve `R`, is a mean of
    /// the quotients of the coefficients, so at most the largest of them. Over `r` that bounds
    /// `||R(u)| - r|`.
    ///
    /// **The net made of it.** With points `o + h_j k + s_j R_i` and weights `c_i w_j` it is
    /// `o + h(v) k + s(v) R(u)`: at one `v` its height is one and its distance from the axis within
    /// `max|s_j|` times that bound of `|s(v)| r`. So it is that near to a surface of revolution.
    ///
    /// **The net itself.** Its points stand off those by `d` at most and its weights are theirs times
    /// `1 + e`, `|e| <= q < 1`. A mean whose weights change so moves by at most `2 q / (1 - q)` times
    /// the farthest point's distance from the centre, and by `d`. The products of points and weights
    /// a net keeps are rounded: [`ROUNDING`] of its size.
    ///
    /// The first column's curve is one line of the net, so its revolution is as near to that surface
    /// again: twice the sum.
    fn proved_gap(
        &self,
        n: &NurbsSurface<3>,
        pay: &mut impl FnMut(usize) -> Option<()>,
    ) -> Option<f64> {
        pay(self.rows.len())?;
        let lift = |v: Vec3| v.map(Ivl::from);
        let k = lift(self.z);
        let k = k * (Ivl::from(1.0) / k.dot(k).sqrt());
        let centre = lift(self.centre.to_vec());
        let ring: Vec<Vec3<Ivl>> = self
            .rows
            .iter()
            .map(|&r| {
                let r = lift(r);
                r - k * r.dot(k)
            })
            .collect();
        let r = Ivl::from(self.radius);
        if !self.ratios.iter().all(|c| c.positive()) {
            return None;
        }
        let mut off = 0.0_f64;
        for (p, c) in ring
            .windows(3)
            .step_by(2)
            .zip(self.ratios.windows(3).step_by(2))
        {
            let (&[p0, p1, p2], &[c0, c1, c2]) = (p, c) else {
                return None;
            };
            // the coefficients' quotients; the middle one is itself a mean of two
            let over = |a: Vec3<Ivl>, b: Vec3<Ivl>| a.dot(b) - r.square();
            let inner = Ivl::from(2.0) * Ivl::from(c1).square();
            let outer = Ivl::from(c0) * Ivl::from(c2);
            let middle = (inner * over(p1, p1) + outer * over(p0, p2)) / (inner + outer);
            for f in [
                over(p0, p0),
                over(p0, p1),
                middle,
                over(p1, p2),
                over(p2, p2),
            ] {
                off = cmax(off, f.mag());
            }
        }
        let off = Ivl::from(off) / r;
        let (pts, weights) = (n.points(), n.weights()?);
        let (mut stand, mut far, mut scale, mut turn) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
        let mut size = 0.0_f64;
        for j in 0..pts.ncols() {
            pay(pts.nrows())?;
            let p0 = Point3::from_array(*pts.get(0, j)?) - self.centre;
            let w0 = *weights.get(0, j)?;
            if !w0.positive() {
                return None;
            }
            let s = p0.dot(self.x) / self.radius;
            if !s.is_finite() {
                return None;
            }
            let up = k * Ivl::from(p0.dot(self.z));
            scale = cmax(scale, s.abs());
            for (i, (&ri, &ci)) in ring.iter().zip(&self.ratios).enumerate() {
                let made = up + ri * Ivl::from(s);
                let p = lift(Point3::from_array(*pts.get(i, j)?).to_vec());
                stand = cmax(stand, longest(p - centre - made));
                far = cmax(far, longest(made));
                size = cmax(size, longest(p));
                let w = Ivl::from(*weights.get(i, j)?) / (Ivl::from(ci) * Ivl::from(w0));
                turn = cmax(turn, (w - Ivl::from(1.0)).mag());
            }
        }
        let turn = Ivl::from(turn);
        let kept = Ivl::from(1.0) - turn;
        if !kept.is_positive() {
            return None;
        }
        let two = Ivl::from(2.0);
        let sum = Ivl::from(stand)
            + two * turn / kept * Ivl::from(far)
            + Ivl::from(scale) * off
            + Ivl::from(ROUNDING) * Ivl::from(size);
        let gap = (two * sum).hi;
        gap.is_finite().then_some(gap)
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

    /// The offset net (module docs); `None` where the normals of `n`, the net this was read
    /// from, are not proved to keep the offset within their share of the bound ([`TURNED`]).
    fn offset(
        &self,
        n: &NurbsSurface<3>,
        d: f64,
        (within, rim): (f64, Option<f64>),
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<RevolvedOffset>, RevolvedError> {
        let r = self.revolution()?;
        let meridian = Meridian::new(&r, d, rim)?;
        let read = match self.normals_off(n, &meridian) {
            Some(off) if off.at(d) <= within * TURNED => off.at(d),
            _ => return Ok(None),
        };
        let poles = meridian.poles.map(|p| p.is_some());
        let (g, bound, deferred, circle) = meridian.fitted(within, proofs, budget, stop)?;
        let x = self.x;
        let t = self.z.cross(x);
        let mut off_plane = 0.0_f64;
        let last = g.points().len().saturating_sub(1);
        let cols: Vec<(f64, f64, f64)> = g
            .points()
            .iter()
            .enumerate()
            .zip(
                g.weights()
                    .map_or_else(|| vec![1.0; g.points().len()], <[f64]>::to_vec),
            )
            .map(|((j, p), w)| {
                let q = Point3::from_array(*p) - self.centre;
                off_plane = off_plane.max(q.dot(t).abs());
                // a pole is one point in every row, not a ring as small as a rounding, whose
                // normals beside it are anything ([`normals`])
                let pole = (j == 0 && poles[0]) || (j == last && poles[1]);
                let out = if pole { 0.0 } else { q.dot(x) / self.radius };
                (q.dot(self.z), out, w)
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
        let bound = held(bound + off_plane + read, within)?;
        Ok(Some(RevolvedOffset {
            surface: Surface::Nurbs(Arc::new(surface)),
            meridian: Arc::new(meridian),
            origin: self.centre,
            axis: self.z,
            bound,
            deferred,
            torus: circle.and_then(|c| c.torus(self.centre, self.z)),
        }))
    }
}

/// Whether a vector is clamped with every inner knot repeated its degree times: Bezier
/// segments.
fn bezier(k: &KnotVector) -> bool {
    bezier_paid(k, &mut |_| Some(())).is_some()
}

/// [`bezier`], ended at the first knot that says no: `pay` is told the knots of each block before it
/// is read. `None` for "no", and where `pay` ends it.
fn bezier_paid(k: &KnotVector, pay: &mut impl FnMut(usize) -> Option<()>) -> Option<()> {
    let p = k.degree();
    // the runs of equal knots ended so far, and the one being read: its knot and its length
    let (mut ended, mut run): (usize, Option<(f64, usize)>) = (0, None);
    for some in k.knots().chunks(CONTROLS) {
        pay(some.len())?;
        for &x in some {
            run = match run {
                Some((v, c)) if v == x => Some((v, c + 1)),
                Some((_, c)) => {
                    let due = if ended == 0 { p + 1 } else { p };
                    if c != due {
                        return None;
                    }
                    ended += 1;
                    Some((x, 1))
                }
                None => Some((x, 1)),
            };
        }
    }
    (ended > 0 && run?.1 == p + 1).then_some(())
}

/// The offset meridian's circle (module docs, "A circle"): its centre, its radius, and
/// whether the offset's normal points out of the tube ([`Sense::Forward`]) or into it.
#[derive(Clone, Copy, Debug)]
struct Tube {
    centre: Point3,
    radius: f64,
    sense: Sense,
}

impl Tube {
    /// The torus this circle sweeps about the axis through `origin` along `axis` (the
    /// circle's plane holds the axis: the generator's half-plane, [`Meridian::new`]), `u = 0`
    /// through the circle's centre; `None` where the tube reaches the axis (a spindle, a horn,
    /// a sphere: [`Torus::new`] holds a ring torus only), decided from the two radii.
    fn torus(self, origin: Point3, axis: Vec3) -> Option<Torus> {
        let z = axis.normalized()?.as_vec();
        let foot = origin + z * (self.centre - origin).dot(z);
        let major = (self.centre - foot).length();
        let frame = Frame::new(foot, z, self.centre - foot)?;
        Torus::new(
            frame,
            Length::from_mm(major),
            Length::from_mm(self.radius),
            self.sense,
        )
        .ok()
    }
}

/// A chain of rational quadratic segments (`pts` of an odd count, each even point a
/// segment's end, `ws` their weights, all positive) read as arcs of one circle within `slack`
/// (each segment's ends on the radius, its points in the circle's plane and its middle point
/// where the circle's tangents at its ends meet) and [`RECOGNISED`] (each middle weight,
/// normalised, against its arc's half-angle cosine): the circle's centre, the axis it turns
/// right-handed about and its radius; `None` for anything else. A reading of the points as
/// they are: nothing is fitted or sampled.
///
/// The circle is the longest segment's (the first of those as long to `slack`), and every other
/// is held against it, however short: the centre read off an arc of length `l` is off by about
/// `8 (r / l)^2` of its points' rounding (its height over the chord is `l^2 / 8 r`), where its
/// points stand against a known circle to their rounding alone. Row PF5101: a turn's image from
/// a millionth of a turn beside a quarter has a span 5e-5 long at radius 8, whose own centre is
/// off by 1e-4, and the whole net was no revolution.
fn one_circle(pts: &[Point3], ws: &[f64], slack: f64) -> Option<(Point3, Vec3, f64)> {
    if pts.len() < 3
        || pts.len() % 2 == 0
        || ws.len() != pts.len()
        || !ws.iter().all(|w| w.positive())
    {
        return None;
    }
    let mut longest = (f64::NEG_INFINITY, None);
    for seg in pts.windows(3).step_by(2) {
        let &[p0, p1, p2] = seg else {
            return None;
        };
        let chord = (p2 - p0).length();
        if chord > longest.0 + slack {
            longest = (chord, Some((p0, p1, p2)));
        }
    }
    let (p0, p1, p2) = longest.1?;
    let (centre, z) = arc_centre(p0, p1, p2)?;
    let radius = (p0 - centre).length();
    for (seg, w) in pts.windows(3).step_by(2).zip(ws.windows(3).step_by(2)) {
        let (&[p0, p1, p2], &[o0, o1, o2]) = (seg, w) else {
            return None;
        };
        let (r0, r1, r2) = (p0 - centre, p1 - centre, p2 - centre);
        // the chord's middle, `cos` of half the sweep of the radius from the centre; the
        // tangents at the ends meet on its line, at the radius over that `cos`
        let mid = (r0 + r2) * 0.5;
        let m2 = mid.length_squared();
        if !m2.positive() {
            return None;
        }
        let cos = mid.length() / radius;
        let wn = o1 / (o0 * o2).sqrt();
        let ok = r0.cross(r2).dot(z) > 0.0
            && (r1 - mid * (radius * radius / m2)).length() <= slack
            && (r0.length() - radius).abs() <= slack
            && (r2.length() - radius).abs() <= slack
            && [r0, r1, r2].iter().all(|r| r.dot(z).abs() <= slack)
            && (wn - cos).abs() <= RECOGNISED;
        if !ok {
            return None;
        }
    }
    Some((centre, z, radius))
}

/// The most a vector's length can be.
pub(crate) fn longest(v: Vec3<Ivl>) -> f64 {
    norm3_upper(v.to_array().map(Ivl::mag))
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

mod normals;
use normals::ROUNDING;
mod turning;

pub use turning::{Turning, turning};

#[cfg(test)]
mod tests;
