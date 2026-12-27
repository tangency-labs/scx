// Written for solidcorex. Apache-2.0.
//! The offset of a screw sweep as the screw sweep of its offset generator
//! ([`offset_screwed`]), and a NURBS net read as a screw sweep ([`net_screw`]).
//!
//! **The offset.** A screw sweep `S(u, v) = M(theta(u)) G(v)`, `M(theta)` the rigid screw
//! motion (a turn by `theta` about the axis through `o` along the unit `k`, a lift of
//! `lambda theta` along it, `lambda = pitch / 2 pi`, no radial law), carries its normal with
//! it: the motion is rigid, so the normal at `(u, v)` is `M(theta)`'s rotation of the normal
//! at `(theta = 0, v)`. With `S_u = theta' (lambda k + k x (S - o))` and `S_v = M G'`, and
//! `theta' > 0` on every span, that normal is `n(v) = V / |V|`,
//! `V = (lambda k + k x (G - o)) x G'(v)`. The offset by `d` is therefore
//! `M(theta(u)) C(v)` with `C = G + d n`: the screw sweep of the offset generator, about the
//! same axis with the same pitch (Patrikalakis, Maekawa and Cho, *Shape Interrogation for
//! Computer Aided Design and Manufacturing*, §11.3.1; the pin's `screw_offset`, #14683,
//! whose `ScrewOffsetSection` is this `C` for a line generator). `C` is not rational: it is
//! fitted within the aim at the generator's own parameter, so the surface's `v` is the
//! source's. A line's `C` is fitted as the pin fits it (`approximate_profile`, row PF4397):
//! piecewise linear by chords with a certified bound ([`section`]); any other generator's (the
//! pin has no normal offset of one) by FT3's certified fit ([`fit_within_under`]), cubic. The
//! fit's distance from `C` is the surface's distance from the exact offset at every point, the
//! motion being rigid.
//!
//! The offset's screw keeps the source's stations, so its `uv` is the source's: the point at
//! `(u, v)` is the source's point there moved by `d` along its normal, to the fit's bound. The
//! offset's net stands from its definition by the same quadratic lift's gap as the source's
//! net does ([`Procedural::bound`]), which the caller reads off the surface.
//!
//! The offset is proved regular over the whole profile before it is fitted ([`regular`], the
//! pin's `certify_regular`): it reaches no focal fold. Not checked here: two far parts of the
//! offset meeting.
//!
//! **A net read as a screw** ([`net_screw`]). The pin builds a screw sweep's face on the
//! definition's net and keeps the definition as a label beside it; a record read in scx keeps
//! the net alone (`scx-import-sc`, `Why::Sweep`). That net is the one [`Procedural::new`]
//! builds of the definition: rational quadratic in `u` with a double knot at each station
//! `t_i` (radians), the station rows the profile's control points moved by `M(t_i)`, and each
//! span's middle row moved by `M(m)` with its radial part divided by `cos(w / 2)` and its
//! weights multiplied by it (`m`, `w` the span's middle and width; [`Screw`]'s module docs).
//! The reading finds the screw from the net and builds that net again from it:
//!
//! - for a span, `P_0 + P_2 - 2 Q` (the two station points and the middle control point of
//!   one column) is `2 (cos(w / 2) - 1 / cos(w / 2)) M(m)` of the profile point's radial part:
//!   square to the axis. Two spans' cross product is the axis, right handed where the second
//!   middle turns less than half a turn past the first;
//! - `(P_0 + P_2) / 2 - cos(w / 2) R` (`R` that radial part, turned to `m`) is a point of the
//!   axis; the lift per radian is the rise of one column from its first station to its last
//!   over the turn;
//! - the profile is the first station's row moved back by `M(-t_0)`.
//!
//! The net is read as the screw's only where the net built of the definition so found has the
//! same knots and the same control points within [`RECOGNISED`] of the net's size and the
//! same weights within [`RECOGNISED`] of themselves: every row, station and middle, is then
//! proved the screw's (to that slack), never sampled. The gap allowed between the net and the
//! definition is the built net's certified bound ([`Procedural::bound`]: the quadratic lift's
//! gap and the net's rounding) plus that slack and what the weights' slack moves a convex
//! combination by. That gap is the input's, not the offset's: on SolidCraft's threads the lift
//! stands up to `2.34e-4` off the screw (a pitch of 2.5 at stations `pi / 8` apart), past a
//! body tolerance of `2e-5`; the pin offsets the definition and leaves that gap with the
//! input's net, and so does this (ruled 12-14, research 88 "PF3907 as built").
//!
//! Deviations: the pin reads the label (`kept_sweep`), scx reads the net. A net whose turn
//! runs along `v` is not read.

use std::fmt;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, sin, sin_cos};
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{CurveFn, Ended, FitAim, FitError, fit_within_under};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::dual::D1;
use super::revolved::{Halted, reach};
use super::{Definition, Generator, Motion, Procedural, ProceduralError, Profile, Screw, Sweep};
use crate::{SideMargins, Surface, extend_by_side_margins};

mod meridian;
mod order;
mod section;

pub use meridian::{MeridianError, Rail, Separator, controls_in_meridian, meridian_rail};

use section::LineSection;

/// How far, as a fraction of the net's size, a control point of a net read as a screw may
/// stand from the one built of the definition, and a weight from its own (relatively).
pub const RECOGNISED: f64 = 1.0e-10;

/// The least sine of the turn between the two spans the axis is read from: below it the two
/// radial directions are too near one line for their cross product to hold the axis.
const AXIS_SINE: f64 = 0.25;

/// The degree of the fitted offset generator.
const DEGREE: usize = 3;

/// A NURBS net read as a screw sweep ([`net_screw`]).
#[derive(Debug, Clone)]
pub struct NetScrew {
    /// The screw sweep whose net the net is, on the net's own `uv`.
    pub surface: Surface,
    /// How far, in mm, the net may stand from the definition at the same `uv`.
    pub gap: f64,
}

/// `n` read as a screw sweep turning along `u` (module docs); `None` for any other net. One
/// net built of the definition found and compared with `n`; nothing is fitted or sampled.
#[must_use]
pub fn net_screw(n: &NurbsSurface<3>) -> Option<NetScrew> {
    if n.degree(ParamAxis::U) != 2 {
        return None;
    }
    let weights = n.weights()?;
    let pts = n.points();
    let (rows, cols) = (pts.nrows(), pts.ncols());
    if rows < 5 || rows % 2 == 0 || cols < 2 {
        return None;
    }
    let stations = stations_of(n.knots(ParamAxis::U), (rows - 1) / 2)?;
    let at = |i: usize, j: usize| pts.get(i, j).map(|p| Point3::from_array(*p));
    let wt = |i: usize, j: usize| weights.get(i, j).copied();
    let size = pts
        .points()
        .iter()
        .map(|p| Vec3::from_array(*p).length())
        .fold(0.0_f64, f64::max)
        .max(f64::MIN_POSITIVE);
    // The reference column: the one whose first span bows most (the farthest from the axis).
    let bow = |i: usize, j: usize| -> Option<Vec3> {
        let (p0, q, p2) = (at(2 * i, j)?, at(2 * i + 1, j)?, at(2 * i + 2, j)?);
        Some((p0 - q) + (p2 - q))
    };
    let jr = (0..cols).max_by(|&a, &b| {
        let l = |j| bow(0, j).map_or(0.0, Vec3::length);
        l(a).total_cmp(&l(b))
    })?;
    let st = |i: usize| stations.get(i).copied().unwrap_or(f64::NAN);
    let middle = |i: usize| 0.5 * (st(i) + st(i + 1));
    let spans = stations.len() - 1;
    let turned = |i: usize| sin(middle(i) - middle(0));
    let second = (1..spans).max_by(|&a, &b| turned(a).total_cmp(&turned(b)))?;
    if turned(second).is_nan() || turned(second) < AXIS_SINE {
        return None;
    }
    let k = bow(0, jr)?.cross(bow(second, jr)?).normalized()?;
    let kv = k.as_vec();
    // A point of the axis from the first span.
    let ch = cos(0.5 * (st(1) - st(0)));
    let c = bow(0, jr)?;
    let radial = c * (1.0 / (2.0 * (ch - 1.0 / ch)));
    let (p0, p2) = (at(0, jr)?, at(2, jr)?);
    let origin = p0 + (p2 - p0) * 0.5 - radial * ch;
    let first = at(0, jr)?;
    let last = at(rows - 1, jr)?;
    let turn = st(spans) - st(0);
    let lambda = (last - first).dot(kv) / turn;
    let pitch = lambda * core::f64::consts::TAU;
    if !(origin.to_array().iter().all(|x| x.is_finite()) && pitch.is_finite()) {
        return None;
    }
    // The profile: the first station's row moved back by `M(-t_0)`.
    let t0 = st(0);
    let back = |p: Point3| -> Point3 {
        if t0 == 0.0 {
            return p;
        }
        let w = p - origin;
        let along = w.dot(kv);
        let r = w - kv * along;
        let (s, c) = sin_cos(-t0);
        origin + kv * (along - lambda * t0) + r * c + kv.cross(r) * s
    };
    let profile_pts: Vec<[f64; 3]> = (0..cols)
        .map(|j| at(0, j).map(|p| back(p).to_array()))
        .collect::<Option<_>>()?;
    let profile_w: Vec<f64> = (0..cols).map(|j| wt(0, j)).collect::<Option<_>>()?;
    let rational = profile_w.iter().any(|&w| w != 1.0);
    let profile = NurbsCurve::new(
        n.knot_vector(ParamAxis::V).clone(),
        profile_pts,
        rational.then_some(profile_w),
    )
    .ok()?;
    let range = profile.domain();
    let screw = Screw::stationed(origin, k, pitch, None, stations).ok()?;
    let sweep = Sweep::from_generator(&Generator::Nurbs(Arc::new(profile)), range, screw).ok()?;
    let built = Procedural::new(Definition::Sweep(sweep)).ok()?;
    let slack = same_net(n, built.net(), size)?;
    let gap = built.bound() + slack;
    gap.is_finite().then(|| NetScrew {
        surface: Surface::Procedural(Arc::new(built)),
        gap,
    })
}

/// The stations of a screw net's `u` knots: the ends three times, every station inside twice,
/// `spans` spans each of positive width at most `pi / 4` ([`Screw`]'s spans).
fn stations_of(knots: &[f64], spans: usize) -> Option<Vec<f64>> {
    if knots.len() != 2 * spans + 4 {
        return None;
    }
    let (&a, &b) = (knots.first()?, knots.last()?);
    if knots.get(..3)? != [a; 3] || knots.get(knots.len() - 3..)? != [b; 3] {
        return None;
    }
    let mut stations = Vec::with_capacity(spans + 1);
    stations.push(a);
    for &[x, y] in knots.get(3..knots.len() - 3)?.as_chunks::<2>().0 {
        if x != y {
            return None;
        }
        stations.push(x);
    }
    stations.push(b);
    let ok = stations.array_windows::<2>().all(|&[a, b]| {
        let width = b - a;
        width.is_finite() && width > 0.0 && width <= super::screw::MAX_HALF_ANGLE * 2.0
    });
    ok.then_some(stations)
}

/// The slack within which `built` is `n`: the same knots, control points within
/// [`RECOGNISED`] of `size`, and weights (each net's scaled by its first) within
/// [`RECOGNISED`] of themselves; the largest distance a point of the surfaces may move for
/// it (a convex combination moved by the points' slack and, for the weights', by `2 eps / (1 -
/// eps)` of the points' size). `None` where the nets differ past it.
fn same_net(n: &NurbsSurface<3>, built: &NurbsSurface<3>, size: f64) -> Option<f64> {
    for axis in [ParamAxis::U, ParamAxis::V] {
        if n.degree(axis) != built.degree(axis) || n.knots(axis) != built.knots(axis) {
            return None;
        }
    }
    let (a, b) = (n.points(), built.points());
    if a.nrows() != b.nrows() || a.ncols() != b.ncols() {
        return None;
    }
    let tol = RECOGNISED * size;
    let mut moved = 0.0_f64;
    for (p, q) in a.points().iter().zip(b.points()) {
        let d = (Vec3::from_array(*p) - Vec3::from_array(*q)).length();
        if d.is_nan() || d > tol {
            return None;
        }
        moved = moved.max(d);
    }
    let (wa, wb) = (n.weights()?, built.weights()?);
    let (&a0, &b0) = (wa.points().first()?, wb.points().first()?);
    let mut eps = 0.0_f64;
    for (&x, &y) in wa.points().iter().zip(wb.points()) {
        let (x, y) = (x / a0, y / b0);
        let e = (x - y).abs() / x.abs();
        if e.is_nan() || e > RECOGNISED {
            return None;
        }
        eps = eps.max(e);
    }
    // The ratios are read in f64: four roundings of each is within the slack's own reach.
    let eps = eps + 4.0 * f64::EPSILON;
    Some(moved + 2.0 * eps / (1.0 - eps) * size)
}

/// A screw sweep's offset ([`offset_screwed`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct ScrewedOffset {
    /// The screw sweep of the fitted offset generator, on the source's stations and `uv`.
    pub surface: Surface,
    /// The bound of the gap between the surface and the exact offset of the source's
    /// definition (the generator's fit; the motion is rigid); under [`Proofs::Defer`] the fit's
    /// sampled estimate ([`Self::deferred`]).
    pub bound: f64,
    /// Where the source was a NURBS net read as a screw ([`net_screw`]), the gap between the
    /// net and the definition offset: the input's, left with it.
    pub recognised: Option<f64>,
    /// `None` where the fit is certified; under [`Proofs::Defer`] the basis its estimate
    /// carries ([`Basis::Deferred`] owing `Owed::FitWithin`).
    pub deferred: Option<Basis>,
}

/// Why a screw sweep's offset is not built ([`offset_screwed`]): a kind, a stable name and a
/// one-frame Display (research 62 §10).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ScrewedError {
    /// The offset generator's fit failed. A context frame: the cause through
    /// [`std::error::Error::source`].
    Fit(FitError),
    /// The fit stopped past its aim (a normal the fit's enclosures could not prove defined
    /// gives no finite bound). `Exhausted`.
    NotWithin {
        /// The fit's bound when it stopped.
        bound: f64,
        /// Why the search stopped.
        ended: Ended,
    },
    /// The offset reaches or passes a focal fold of the flank: the offset's normal turns
    /// against the source's over the profile's `[from, to]`. `Refused`.
    Fold {
        /// The profile parameters where the fold was proved.
        from: f64,
        /// The other end.
        to: f64,
    },
    /// The offset's regularity is not proved within the subdivision's cap. `Exhausted`.
    NotRegular,
    /// The offset sweep could not be built. A context frame.
    Built(ProceduralError),
    /// The budget ran out. `Exhausted`.
    Exhausted,
    /// The caller stopped the offset. `Cancelled`.
    Stopped,
}

impl ScrewedError {
    /// The kind (62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Fit(e) => e.kind(),
            Self::Built(e) => e.kind(),
            Self::Fold { .. } => ErrorKind::Refused,
            Self::NotWithin { .. } | Self::NotRegular | Self::Exhausted => ErrorKind::Exhausted,
            Self::Stopped => ErrorKind::Cancelled,
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Fit(_) => "screwed_fit",
            Self::NotWithin { .. } => "screwed_not_within",
            Self::Fold { .. } => "screwed_fold",
            Self::NotRegular => "screwed_not_regular",
            Self::Built(_) => "screwed_built",
            Self::Exhausted => "screwed_exhausted",
            Self::Stopped => "screwed_stopped",
        }
    }
}

impl From<Halted> for ScrewedError {
    fn from(h: Halted) -> Self {
        match h {
            Halted::Exhausted => Self::Exhausted,
            Halted::Stopped => Self::Stopped,
        }
    }
}

impl fmt::Display for ScrewedError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Fit(_) => f.write_str("the offset generator could not be fitted"),
            Self::NotWithin { bound, ended } => write!(
                f,
                "the offset generator's fit stopped ({ended}) at {bound}, past its aim"
            ),
            Self::Fold { from, to } => write!(
                f,
                "the offset reaches a focal fold of the flank on the profile's [{from}, {to}]"
            ),
            Self::NotRegular => {
                f.write_str("the offset's regularity is not proved within the subdivision cap")
            }
            Self::Built(_) => f.write_str("the offset screw sweep could not be built"),
            Self::Exhausted => f.write_str("the budget ran out"),
            Self::Stopped => f.write_str("the offset was stopped"),
        }
    }
}

impl std::error::Error for ScrewedError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Fit(e) => Some(e),
            Self::Built(e) => Some(e),
            _ => None,
        }
    }
}

/// `surface` as a screw sweep with no radial law: a procedural one as it is (gap `None`), a
/// NURBS net read as one ([`net_screw`], with the gap it allows); `None` otherwise.
#[must_use]
pub fn as_screw(surface: &Surface) -> Option<(Surface, Option<f64>)> {
    match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Sweep(s)
                if s.screw()
                    .is_some_and(|m| m.law().is_none_or(super::RadialLaw::is_nought)) =>
            {
                Some((surface.clone(), None))
            }
            _ => None,
        },
        Surface::Nurbs(n) => net_screw(n).map(|r| (r.surface, Some(r.gap))),
        _ => None,
    }
}

/// `surface`, a screw sweep [`as_screw`] reads, continued along its profile past the face's box
/// `fb` by `margins` ([`extend_by_side_margins`]), for the offset by `d` to be made of (row
/// PF6863); with it the margins left, those past the ends of its turn, for the offset itself: a
/// screw continued along its turn is the same screw. `None` where `surface` is read as no screw.
///
/// The offset generator is a fit, and a fit says nothing past the range it was made over:
/// continued there by its own polynomial it left the exact offset of a bulging flank by `3.4e-5`
/// at a move of `-0.3`, past the zone, with nothing recorded. The profile is the exact curve, so
/// it is continued first and its offset fitted, and bounded, over all of it, as a revolution's
/// meridian is ([`super::continued_along_meridian`]). A net read as a screw is continued as the
/// screw it is read as.
///
/// Past the profile's ends `ruled` holds (low, high) the profile goes on straight along its end
/// tangent ([`NurbsCurve::extended_linearly`]), past the others by its own form (row PF9013). A
/// line is its own tangent. A wall's meridian section ([`Generator::Meridian`]) is a profile
/// carried back by the screw, not a curve that can be continued straight: it goes on as itself.
///
/// Past an end the continuation runs only as far as the offset is proved regular ([`regular`]'s
/// test, interval by interval), walked outwards in steps halved where the enclosure does not
/// prove them, a conic's quarter by quarter ([`OffsetGenerator::pieces`]): past a fold the offset is no surface to continue onto. An edge that needs more
/// finds the net ends short.
///
/// The work charged is one unit a step.
///
/// # Errors
///
/// [`ScrewedError::Exhausted`] and [`ScrewedError::Stopped`] from `budget` and `stop`;
/// [`ScrewedError::Built`] for a sweep of the continued profile that is refused.
pub fn continued_along_profile(
    surface: &Surface,
    fb: Extent2d,
    (margins, ruled): (SideMargins, [bool; 2]),
    d: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, SideMargins)>, ScrewedError> {
    let Some((base, _)) = as_screw(surface) else {
        return Ok(None);
    };
    let turn = SideMargins {
        v_min: 0.0,
        v_max: 0.0,
        ..margins
    };
    let Some((source, _)) = screw_of(&base) else {
        return Ok(None);
    };
    let have = source.range();
    let (straight, done) = straight_past(&base, fb, margins, ruled)?;
    let along_v = SideMargins {
        u_min: 0.0,
        u_max: 0.0,
        v_min: if done[0] { 0.0 } else { margins.v_min },
        v_max: if done[1] { 0.0 } else { margins.v_max },
    };
    let from = screw_of(&straight).map_or(have, |(s, _)| s.range());
    let from = Extent1d::new(
        if done[0] { from.min() } else { fb.y_min() },
        if done[1] { from.max() } else { fb.y_max() },
    )
    .map_or(fb, |v| Extent2d::from_intervals(fb.x_interval(), v));
    let (grown, to) = extend_by_side_margins(&straight, from, along_v);
    let Some((sweep, screw)) = screw_of(&grown) else {
        return Ok(None);
    };
    let range = sweep.range();
    let g = OffsetGenerator::new(sweep, screw, d);
    let clear = |a: f64, b: f64| g.proved(a, b);
    // a conic's continuation runs on to its next quarter: no farther than was asked
    let low = to.y_min().max(range.min()).min(have.min());
    let high = to.y_max().min(range.max()).max(have.max());
    let mut kept = [have.min(), have.max()];
    for (from, to) in g.pieces(low, have.min()).into_iter().rev() {
        kept[0] = reach(clear, to, from, budget, stop)?;
        if kept[0] != from {
            break;
        }
    }
    for (from, to) in g.pieces(have.max(), high) {
        kept[1] = reach(clear, from, to, budget, stop)?;
        if kept[1] != to {
            break;
        }
    }
    let kept = Extent1d::new(kept[0], kept[1]);
    let Some(kept) = kept.filter(|k| *k != have) else {
        return Ok(Some((base, turn)));
    };
    if kept == range {
        return Ok(Some((grown, turn)));
    }
    // a NURBS generator's range is its domain: the curve itself is cut, on the same parameter
    let generator = match sweep.generator() {
        Generator::Nurbs(n) => Generator::Nurbs(Arc::new(n.trimmed(kept).map_err(|_| {
            ScrewedError::Built(ProceduralError::Range {
                min: kept.min(),
                max: kept.max(),
            })
        })?)),
        g => g,
    };
    let made = Sweep::from_generator(&generator, kept, Motion::Screw(screw.clone()))
        .and_then(|s| Procedural::new(Definition::Sweep(s)))
        .map_err(ScrewedError::Built)?;
    Ok(Some((Surface::Procedural(Arc::new(made)), turn)))
}

/// `base`, a screw sweep, with its profile grown straight past each end `ruled` asks for that the
/// face's box `fb` reaches, by that side's margin in length, and which ends were grown
/// ([`continued_along_profile`]). The profile on its own range keeps its parameter: a conic is
/// taken as its exact rational form there.
fn straight_past(
    base: &Surface,
    fb: Extent2d,
    margins: SideMargins,
    ruled: [bool; 2],
) -> Result<(Surface, [bool; 2]), ScrewedError> {
    let kept = || (base.clone(), [false; 2]);
    let Some((sweep, screw)) = screw_of(base) else {
        return Ok(kept());
    };
    let have = sweep.range();
    let at_end = [fb.y_min() <= have.min(), fb.y_max() >= have.max()];
    let profile = match sweep.generator() {
        Generator::Nurbs(n) => Some((*n).clone()),
        Generator::Conic { .. } => sweep.generator_nurbs(),
        Generator::Line { .. } | Generator::Meridian { .. } => None,
    };
    let Some(profile) = profile.filter(|_| ruled != [false; 2]) else {
        return Ok(kept());
    };
    // how far the parameter runs for `margin` of length at the end's speed
    let step = |t: f64, side: Approach, margin: f64| {
        let [_, d] = profile.derivs::<2>(t, side).ok()?;
        let s = margin / Vec3::from_array(d).length();
        (s.is_finite() && s > 0.0).then_some(s)
    };
    let low = (ruled[0] && at_end[0])
        .then(|| step(have.min(), Approach::Above, margins.v_min))
        .flatten();
    let high = (ruled[1] && at_end[1])
        .then(|| step(have.max(), Approach::Below, margins.v_max))
        .flatten();
    let done = [low.is_some(), high.is_some()];
    let to = Extent1d::new(
        have.min() - low.unwrap_or(0.0),
        have.max() + high.unwrap_or(0.0),
    );
    let Some((to, long)) = to
        .filter(|t| *t != have)
        .and_then(|t| Some((t, profile.extended_linearly(t).ok()?)))
    else {
        return Ok(kept());
    };
    let made = Sweep::from_generator(
        &Generator::Nurbs(Arc::new(long)),
        to,
        Motion::Screw(screw.clone()),
    )
    .and_then(|s| Procedural::new(Definition::Sweep(s)))
    .map_err(ScrewedError::Built)?;
    Ok((Surface::Procedural(Arc::new(made)), done))
}

/// The sweep and the screw of a procedural screw sweep; `None` for any other surface.
fn screw_of(surface: &Surface) -> Option<(&Sweep, &Screw)> {
    let Surface::Procedural(p) = surface else {
        return None;
    };
    let Definition::Sweep(sweep) = p.definition() else {
        return None;
    };
    Some((sweep, sweep.screw()?))
}

/// The offset of `surface` by `d` along its natural normal as the screw sweep of its offset
/// generator fitted within `within`, on the source's stations and `uv` (module docs): `None`
/// where `surface` is no screw sweep [`as_screw`] reads.
///
/// The work charged is the regularity proof's (one unit per interval) and the fit's (one unit
/// per evaluation of the generator). `proofs` is the
/// caller's: under [`Proofs::Defer`] the fit takes its sampled estimate in place of each span's
/// certificate ([`ScrewedOffset::deferred`]).
///
/// # Errors
///
/// [`ScrewedError`]: the fit's refusals and its stop past the aim, the sweep's, the budget and
/// the stop.
pub fn offset_screwed(
    surface: &Surface,
    d: f64,
    within: f64,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<ScrewedOffset>, ScrewedError> {
    let Some((base, recognised)) = as_screw(surface) else {
        return Ok(None);
    };
    let Some((sweep, screw)) = screw_of(&base) else {
        return Ok(None);
    };
    let source = OffsetGenerator::new(sweep, screw, d);
    regular(&source, budget, stop)?;
    // The pin's route for a line (`offset_screw_support`: `approximate_profile`, row PF4397):
    // chords, certified in every mode. Any other generator (the pin has no affine source for
    // it) is fitted by scx's certified cubic fit.
    let (curve, bound, deferred) = if let Some(line) = line_section(sweep, screw, d) {
        let (curve, bound) = line.fit(sweep.range(), within, budget, stop)?;
        (curve, bound, None)
    } else {
        let aim = FitAim {
            within,
            degree: DEGREE,
            start: None,
            end: None,
        };
        let fitted =
            fit_within_under(&source, &aim, proofs, budget, stop).map_err(|e| match e {
                FitError::Stopped(_) => ScrewedError::Stopped,
                FitError::Exhausted(_) => ScrewedError::Exhausted,
                e => ScrewedError::Fit(e),
            })?;
        if fitted.ended != Ended::Within || !fitted.bound.is_finite() {
            return Err(ScrewedError::NotWithin {
                bound: fitted.bound,
                ended: fitted.ended,
            });
        }
        (fitted.curve, fitted.bound, fitted.deferred)
    };
    let moved = Screw::stationed(
        screw.origin(),
        screw.axis(),
        screw.pitch(),
        None,
        screw.stations().to_vec(),
    )
    .map_err(ScrewedError::Built)?;
    let range = curve.domain();
    let made = Sweep::from_generator(
        &Generator::Nurbs(Arc::new(curve)),
        range,
        Motion::Screw(moved),
    )
    .and_then(|s| Procedural::new(Definition::Sweep(s)))
    .map_err(ScrewedError::Built)?;
    Ok(Some(ScrewedOffset {
        surface: Surface::Procedural(Arc::new(made)),
        bound,
        recognised,
        deferred,
    }))
}

/// The offset generator of a sweep whose generator is a line (the pin's affine screw source:
/// a [`Generator::Line`], or a two-point degree-1 NURBS curve with no weights other than one)
/// as the pin's section ([`LineSection`]); `None` for any other generator.
fn line_section(sweep: &Sweep, screw: &Screw, d: f64) -> Option<LineSection> {
    let (ends, map) = line_of(sweep)?;
    LineSection::new(
        ends,
        map,
        (screw.origin(), screw.axis().as_vec(), screw.pitch()),
        d,
    )
}

/// A sweep's generator as a line: its two points and the parameters they stand at (a
/// [`Generator::Line`] on `[0, 1]`, or a two-point degree-1 NURBS curve with unit weights on
/// its knot span); `None` for any other generator.
fn line_of(sweep: &Sweep) -> Option<((Point3, Point3), (f64, f64))> {
    match sweep.generator() {
        Generator::Line { origin, direction } => Some(((origin, origin + direction), (0.0, 1.0))),
        Generator::Nurbs(n) => {
            let unit = n.weights().is_none_or(|w| w.iter().all(|&w| w == 1.0));
            let (&[p, q], &[k0, k1, k2, k3]) = (n.points(), n.knots()) else {
                return None;
            };
            if n.degree() != 1 || !unit || k0 != k1 || k2 != k3 {
                return None;
            }
            Some(((Point3::from_array(p), Point3::from_array(q)), (k1, k2)))
        }
        _ => None,
    }
}

/// A screw sweep of a line (the pin's affine screw source, `affine_screw_source`): the line's
/// two points, the parameters they stand at, and the screw.
#[derive(Debug, Clone, PartialEq)]
pub struct ScrewLine {
    /// The line's points at its two parameters.
    pub points: [Point3; 2],
    /// The generator's parameters at those points.
    pub parameters: (f64, f64),
    /// The screw.
    pub screw: Screw,
}

/// `surface` as a screw sweep of a line ([`as_screw`], then its generator read as a line);
/// `None` otherwise.
#[must_use]
pub fn screw_line(surface: &Surface) -> Option<ScrewLine> {
    let (base, _) = as_screw(surface)?;
    let Surface::Procedural(p) = &base else {
        return None;
    };
    let Definition::Sweep(sweep) = p.definition() else {
        return None;
    };
    let Motion::Screw(screw) = sweep.motion() else {
        return None;
    };
    let ((a, b), parameters) = line_of(sweep)?;
    Some(ScrewLine {
        points: [a, b],
        parameters,
        screw: screw.clone(),
    })
}

/// The offset generator `C = G + d V / |V|` of a screw sweep (module docs), as the fit's source.
struct OffsetGenerator<'a> {
    profile: &'a Profile,
    origin: Point3,
    axis: Vec3,
    lambda: f64,
    d: f64,
    range: Extent1d,
    breaks: Vec<f64>,
}

impl CurveFn<3> for OffsetGenerator<'_> {
    fn domain(&self) -> Extent1d {
        self.range
    }

    fn breaks(&self) -> &[f64] {
        &self.breaks
    }

    fn eval<T: Trig>(&self, s: T) -> [T; 3] {
        let (lo, hi) = s.ends();
        let (c, _) = self.parts(s, 0.5 * (lo + hi));
        c.to_array()
    }
}

impl<'a> OffsetGenerator<'a> {
    /// The generator of `sweep`, turned by `screw`, offset by `d`.
    fn new(sweep: &'a Sweep, screw: &Screw, d: f64) -> Self {
        Self {
            profile: &sweep.profile,
            origin: screw.origin(),
            axis: screw.axis().as_vec(),
            lambda: screw.pitch() / core::f64::consts::TAU,
            d,
            range: sweep.range(),
            breaks: super::revolved::breaks(&sweep.profile, sweep.range()),
        }
    }

    /// `[from, to]` cut at the quarter points of a conic generator strictly inside it, in order;
    /// whole for any other, and empty where it is a point. A conic is one rational formula on each
    /// quarter and [`Self::parts`] reads an interval on one quarter, so an enclosure over an
    /// interval across a quarter point says nothing of the part past it.
    fn pieces(&self, from: f64, to: f64) -> Vec<(f64, f64)> {
        let conic = self.profile.arcs().is_some();
        let inside = self
            .breaks
            .iter()
            .copied()
            .filter(|q| conic && from < *q && *q < to);
        let mut out = Vec::new();
        let mut at = from;
        for end in inside.chain([to]) {
            if at < end {
                out.push((at, end));
            }
            at = end;
        }
        out
    }

    /// Over `[from, to]`, inside one of [`Self::pieces`]: the offset's area factor against the
    /// source's ([`regular`]) and the source normal's squared length, enclosed. The quarter is the
    /// one `from` starts: the middle of two neighbouring floats rounds to one of them, and where
    /// that is `to`, a quarter point, it is on the next.
    fn factors(&self, from: f64, to: f64) -> (Ivl, Ivl) {
        let (c, v) = self.parts(D1::v(Ivl::new(from, to)), from);
        let tangent = c.map(|x| x.dv).to_vec();
        let base = v.map(|x| x.v);
        let area = self.turning(c.map(|x| x.v)).cross(tangent).dot(base);
        (area, base.dot(base))
    }

    /// Whether the offset is proved regular over `[from, to]`, inside one of [`Self::pieces`], by
    /// its enclosure there alone.
    fn proved(&self, from: f64, to: f64) -> bool {
        let (area, length) = self.factors(from, to);
        length.lo > 0.0 && area.lo > 0.0 && area.hi.is_finite()
    }

    /// The offset generator's point `C` at `s` and the source's normal `V` there, not unit
    /// (module docs), a conic read on the quarter `near` lies on, or starts.
    fn parts<T: Trig>(&self, s: T, near: f64) -> (Point3<T>, Vec3<T>) {
        let g = self.profile.point_on(D1::u(s), near, Approach::Above);
        let p = g.map(|c| c.v);
        let dp = g.map(|c| c.du).to_vec();
        let v = self.turning(p).cross(dp);
        let len = (v.x.sqr() + v.y.sqr() + v.z.sqr()).sqrt();
        (p + v * (T::lift(self.d) / len), v)
    }

    /// The screw's velocity at `p` per radian, `lambda k + k x (p - o)`.
    fn turning<T: Trig>(&self, p: Point3<T>) -> Vec3<T> {
        let k = self.axis.map(T::lift);
        k * T::lift(self.lambda) + k.cross(p - self.origin.map(T::lift))
    }
}

/// The most intervals [`regular`] examines, and how deep it halves one: the pin's
/// `ScrewOffsetSection` caps (`MAX_LEAVES`, `MAX_DEPTH`, #14683).
const MAX_LEAVES: usize = 16_384;
const MAX_DEPTH: u32 = 48;

/// The offset proved regular over the whole profile, as the pin's
/// `ScrewOffsetSection::certify_regular` proves it: over each interval of the profile the
/// enclosure of `(W(C) x C') . V` (the offset's normal, `W` the screw's velocity, against the
/// source's) is positive. That area factor is a concave quadratic in the distance, positive
/// at zero, so positive at `d` it is positive at every distance between: the offset reaches no
/// focal fold. An interval whose enclosure is wholly not positive is a fold; one that straddles
/// is halved. A conic is proved quarter by quarter ([`OffsetGenerator::pieces`]). One unit of
/// `budget` per interval.
fn regular(g: &OffsetGenerator<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), ScrewedError> {
    let mut pending: Vec<_> = g
        .pieces(g.range.min(), g.range.max())
        .into_iter()
        .rev()
        .map(|(from, to)| (from, to, 0_u32))
        .collect();
    let mut leaves = 0_usize;
    while let Some((from, to, depth)) = pending.pop() {
        stop.check().map_err(|_| ScrewedError::Stopped)?;
        budget.charge(1).map_err(|_| ScrewedError::Exhausted)?;
        let (area, length) = g.factors(from, to);
        if length.lo > 0.0 && area.lo > 0.0 && area.hi.is_finite() {
            continue;
        }
        if area.hi <= 0.0 {
            return Err(ScrewedError::Fold { from, to });
        }
        let mid = from + (to - from) * 0.5;
        if depth >= MAX_DEPTH || leaves >= MAX_LEAVES - 1 || mid <= from || mid >= to {
            return Err(ScrewedError::NotRegular);
        }
        pending.push((mid, to, depth + 1));
        pending.push((from, mid, depth + 1));
        leaves += 1;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// Row PF6863 (t2 1222rX): between a quarter point and the float next to it, either side, a
    /// conic is read on the quarter it is in, though the middle of the two rounds to one of them:
    /// also as a continuation down across the quarter point asks it, step by step.
    #[test]
    fn a_conic_a_float_from_its_quarter_point_is_read_on_its_own_quarter() {
        let screw = Screw::stationed(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::Z.normalized().unwrap(),
            2.0,
            None,
            vec![0.0, 0.5, 1.0],
        )
        .unwrap();
        let sweep = Sweep::from_generator(
            &Generator::Conic {
                origin: Point3::new(4.0, 0.0, 0.0),
                a: Vec3::new(0.96, 0.0, -0.5),
                b: Vec3::new(0.25, 0.0, 1.9),
            },
            Extent1d::new(0.05, 0.7).unwrap(),
            Motion::Screw(screw.clone()),
        )
        .unwrap();
        let g = OffsetGenerator::new(&sweep, &screw, 0.3);
        let bits =
            |(area, length): (Ivl, Ivl)| [area.lo, area.hi, length.lo, length.hi].map(f64::to_bits);
        // the same enclosure on the quarter `near` is inside of
        let on = |from: f64, to: f64, near: f64| {
            let (c, v) = g.parts(D1::v(Ivl::new(from, to)), near);
            let base = v.map(|x| x.v);
            let area = g.turning(c.map(|x| x.v)).cross(c.map(|x| x.dv).to_vec());
            bits((area.dot(base), base.dot(base)))
        };
        for q in [0.25_f64, 0.5] {
            let (below, above) = (q.next_down(), q.next_up());
            assert_eq!(0.5 * (below + q), q, "the middle rounds up");
            for (from, to, near, other) in
                [(below, q, q - 0.1, q + 0.1), (q, above, q + 0.1, q - 0.1)]
            {
                assert_eq!(g.pieces(from, to), [(from, to)]);
                assert_eq!(bits(g.factors(from, to)), on(from, to, near), "{from}");
                assert_ne!(on(from, to, near), on(from, to, other), "{from}");
                assert!(g.proved(from, to), "{from}");
            }
            assert_eq!(g.pieces(below, above), [(below, q), (q, above)]);
            // down across the quarter point, as the walk takes the pieces
            for (from, to) in g.pieces(below, above).into_iter().rev() {
                let clear = |a: f64, b: f64| {
                    assert_eq!((a, b), (from, to));
                    bits(g.factors(a, b)) == on(a, b, if a < q { q - 0.1 } else { q + 0.1 })
                };
                let end = reach(clear, to, from, &mut Budget::unlimited(), &Stop::new());
                assert_eq!(end.ok(), Some(from));
            }
        }
    }
}
