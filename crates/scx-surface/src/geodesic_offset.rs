// Written for solidcorex. Apache-2.0.
//! A curve on a surface offset along the surface (research 86 IN3; the pin's
//! `curve::geodesic_offset`, ported in its method): the curve whose points lie a given
//! geodesic distance from the curve, each reached by the geodesic that leaves the curve
//! square to it in the surface's tangent plane. A band of constant width on the surface, as a
//! chamfer's or a shoulder's boundary needs.
//!
//! The construction, every step the surface's own derivatives:
//! - Stations at even steps of the curve's interval asked, its ends included. At each, the
//!   curve's point dropped onto the surface (its foot `(u, v)`), the unit normal
//!   `n = S_u x S_v / |S_u x S_v|`, the curve's tangent taken into the tangent plane, and the
//!   direction square to it there, `w = n x t` ([`Side::Left`]) or `-w` ([`Side::Right`]).
//! - From the foot along `w`, the geodesic of length `distance`: in arc length,
//!   `[E F; F G] (u'', v'') = -(S_u . Q, S_v . Q)` with
//!   `Q = S_uu u'^2 + 2 S_uv u'v' + S_vv v'^2`, each derivative read on the pieces the geodesic
//!   runs into (a rational sphere's quarters differ at their knots), integrated by the
//!   classical fourth-order Runge-Kutta rule, each step cut where it meets one of the
//!   surface's piece breaks ([`Surface::piece_breaks`]: an analytic kind's quarter arcs, a
//!   NURBS surface's knot lines, a periodic surface's seam copies) so that every step reads
//!   one piece, where the equation is smooth (a rational circle's second derivatives jump at
//!   its quarters). The steps are equal but where the parameter lines bend much over the
//!   distance, near where a net's parameter runs out or close by a pole: shorter there, by the
//!   bend at the step's start (`BENDS`; the pin's are all equal) and along it (`STAGE_BENDS`). The step count doubles from 16 until two
//!   successive end points lie within a tenth of the tolerance of each other (at most
//!   [`MAX_STEPS`]). A geodesic crosses a periodic surface's seam; one leaving the parameter
//!   box elsewhere is refused, and so is one whose way runs round a periodic surface more
//!   often than its breaks are listed for ([`GeodesicOffsetError::Winds`]).
//! - Where neighbouring ends run back against the curve's direction carried along the
//!   geodesics to them (the offset's own direction there), the offset folds over itself and is
//!   refused ([`GeodesicOffsetError::Folds`], PF1641).
//! - The offset is the cubic B-spline interpolating the geodesics' end points at the stations'
//!   own parameters. It is measured at the middle and the quarter points of every span (the
//!   geodesic shot from the curve there against the spline's point there; the pin reads only
//!   the middles); each span past the tolerance is halved (from 17 stations, at most
//!   [`MAX_STATIONS`]; the pin doubles them all).
//!
//! What holds: at every station the offset passes through the geodesic's end (to the
//! integration's settling); between stations its distance from the shot ends is measured at
//! the span middles and quarter points and returned ([`GeodesicOffset::worst`]). Measured,
//! not proved: the result is [`Basis::Sampled`] owing [`Owed::GeodesicOffset`].
//!
//! [`geodesic_end`] gives one station's geodesic end and the curve's tangent carried to it (the
//! offset's own point and direction there), as the construction shoots them; [`geodesic_from`]
//! one geodesic from a point along a direction, as a curve, built the same way and stopped where
//! it meets a side of the box that is not a periodic seam (the pin's `geodesic_end` and
//! `geodesic_from`, row `PF5254`: the curved trim growth carries an edge's neighbours and its
//! moved ends along them). Both are [`Basis::Sampled`] owing [`Owed::GeodesicOffset`] too.
//!
//! Differences from the pin, in scx idiom: typed errors; a [`Budget`] and a [`Stop`] for the
//! feet; a periodic direction is the kind's own period where the box spans it (a NURBS
//! surface's box is bounded, never wrapped, where the pin asks the surface whether it closes
//! over the box); the fit is scx's interpolation with free ends at the stations' parameters
//! (the pin's `ChordLength` method names the parameters it was given).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, FitError, interpolate};
use scx_nurbs::{Approach, NurbsError};
use scx_nurbs_surface::ParamAxis;

use crate::{Definition, Inversion, Surface, SurfaceError};

/// The most Runge-Kutta steps along one geodesic.
pub const MAX_STEPS: usize = 4096;
/// The most stations along the curve.
pub const MAX_STATIONS: usize = 1025;
/// The most times a span between two first stations is halved: past it a span is a millionth of
/// the curve and its ends are the integration's rounding.
const MAX_HALVINGS: u32 = 16;
/// The stations the construction starts from.
const FIRST_STATIONS: usize = 17;
/// The steps the integration starts from.
const FIRST_STEPS: usize = 16;
/// The most steps, cuts at piece breaks included, per step asked (the pin's `MAX_CUTS`). Where
/// the steps are shorter than asked ([`BENDS`]) any step count may take as many as the most
/// asked, [`MAX_STEPS`], may.
const MAX_CUTS: usize = 8;
/// The steps are equal while the parameter lines bend no more than this in all over the
/// distance, and shorter as they bend more: `BENDS / (steps x bend)`, the bend the length of
/// `S_u u'' + S_v v''` (a unit of length to the power -1). Where a net's parameter runs out
/// a length `g` ahead the bend is `2 / g`, so a step is `2 g / steps`, an eighth of the way
/// left at [`FIRST_STEPS`], and equal steps (the pin's) need ever more of them: 4096 do not
/// settle at 0.999 of the way. The two rules meet where `g` is half the distance, and the choice
/// is the state's alone, so doubling the steps halves every one of them.
const BENDS: f64 = 4.0;
/// The bend is read where a step starts, and there it can be nothing where the speed along a
/// parameter is least: the step is then far too long. One whose stages bend more than this is halved
/// until they do not. Twice what a step may start with, so a step along which the bend grows as it
/// does where a net's parameter runs out keeps its length. At a stage each parameter's line is read
/// by that parameter's own speed as well: [`BENDS`] goes by the whole speed, of which a geodesic that
/// crosses the slow place at a slant has only a part across it. That reading is how much the
/// parameter's own line bends times its speed, with nothing divided by the speed: along the other
/// parameter's line it is nothing, and a hair off next to nothing, so no step is shortened for it.
const STAGE_BENDS: f64 = 2.0 * BENDS;
/// The Newton corrections of a step's length to land on a break (the pin's `NEWTON_CUTS`).
const NEWTON_CUTS: usize = 3;
/// A break this small a fraction of a step from either end is not cut at (the pin's
/// `CUT_MARGIN`).
const CUT_MARGIN: f64 = 1e-9;
/// How far past a side of the box, in the parameter, the surface is still read on a geodesic's
/// way: a stage of a step lies past the step's end by the step's own error.
const STAGE_PAST: f64 = 1e-4;

/// Which side of a curve on a surface the offset lies on, about the surface's own normal
/// (`S_u x S_v`): to the left of the curve's direction of travel (`n x t`), or to the right.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    /// `n x t`.
    Left,
    /// `-(n x t)`.
    Right,
}

/// How far past a side of the surface's box that is not a periodic seam a geodesic of an offset
/// may end ([`geodesic_offset`], [`geodesic_end`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PastSide {
    /// A tenth of the tolerance, square to the side: how near the end is known. A geodesic along a
    /// side ends a rounding to either side of it.
    Settled,
    /// As far as the steps read the surface, `1e-4` of the parameter whatever its length: for a
    /// caller that holds what it makes of the offset to the surface itself.
    Read,
}

/// A curve offset along a surface ([`geodesic_offset`]).
#[derive(Clone, Debug)]
pub struct GeodesicOffset {
    /// The offset, a cubic B-spline on the curve's own parameters.
    pub curve: Curve,
    /// The largest distance found, at the middle and quarter points of each span, between the
    /// offset and the end of the geodesic shot from the curve there.
    pub worst: Length,
    /// The stations the offset was built through.
    pub stations: usize,
    /// The stations' parameters, ascending, the interval's ends among them.
    pub params: Vec<f64>,
    /// Always [`Basis::Sampled`] owing [`Owed::GeodesicOffset`]: `worst` is measured.
    pub basis: Basis,
}

/// Why [`geodesic_offset`] gives no offset.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum GeodesicOffsetError {
    /// The distance is not finite and positive.
    Distance,
    /// The tolerance is not finite and positive.
    Tolerance,
    /// The curve's interval is not finite and increasing.
    Interval,
    /// A station of the curve with no foot inside the surface's box.
    NoFoot,
    /// The surface is singular on the offset's way (`S_u x S_v` vanishes).
    Singular,
    /// The curve has no tangent along the surface at a station.
    NoTangent,
    /// A geodesic runs out of the surface's parameter box (not across a periodic seam). An
    /// offset's may end past it as far as its [`PastSide`] says.
    LeavesSurface,
    /// A geodesic's end did not settle within [`MAX_STEPS`] steps, or one count of them ran to its
    /// cap (`MAX_CUTS`) before the geodesic's end.
    NotSettled,
    /// A geodesic's way runs round a periodic surface more often than its piece breaks are
    /// listed for ([`Surface::piece_breaks`] has none past a few thousand turns): the
    /// distance is too long for the surface's period (the pin refuses past 2^20 turns).
    Winds,
    /// The offset folds over itself: neighbouring geodesics' ends run back against the
    /// curve's direction carried to them, the distance past the curve's radius of curvature
    /// on the surface (the pin's "the offset folds over itself").
    Folds,
    /// The surface's search for a foot (budget, stop, a defect).
    Surface(SurfaceError),
    /// The interpolation of the ends.
    Fit(FitError),
    /// The interpolant's curve.
    Nurbs(NurbsError),
}

impl From<SurfaceError> for GeodesicOffsetError {
    fn from(e: SurfaceError) -> Self {
        Self::Surface(e)
    }
}
/// `curve` over `interval` offset `distance` along `surface` (over its parameter box
/// `domain`) to `side`, within `tolerance` where the measure allows (module notes).
/// Its geodesics end no farther past the box than `past`.
///
/// # Errors
///
/// [`GeodesicOffsetError`]: a distance or a tolerance not finite and positive, an interval
/// not finite and increasing, a station with no foot or where the surface is singular, a
/// curve with no tangent at a station, a geodesic leaving the box, one that does not settle,
/// one winding too often round a periodic surface, an offset that folds over itself ([`GeodesicOffsetError::Folds`]), and the feet's and the
/// fit's errors.
#[allow(clippy::too_many_arguments)] // the pin's inputs, plus the budget and the stop
pub fn geodesic_offset(
    surface: &Surface,
    domain: &Extent2d,
    curve: &Curve,
    interval: Extent1d,
    distance: Length,
    side: Side,
    past: PastSide,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    let (distance, tolerance) = checked(distance, tolerance)?;
    let ivl = interval;
    if !(ivl.min().is_finite() && ivl.max().is_finite() && ivl.min() < ivl.max()) {
        return Err(GeodesicOffsetError::Interval);
    }
    let mut shoot = Shoot::new(
        surface,
        domain,
        Some(curve),
        distance,
        side,
        tolerance,
        budget,
        stop,
    );
    shoot.past = past;
    // Past the curve's radius of curvature on the surface the geodesics cross and the ends run
    // back against the curve's direction carried to them: the offset folds over itself. Each
    // chord is tested against the carried tangents at its own ends, in the tangent planes
    // there: on a curved surface the source's tangent can point anywhere at the far end (the
    // pin's test, `geodesic_offset`).
    let folds = |stations: &[Shot]| {
        stations.windows(2).any(|w| match w {
            [p, q] => {
                let chord = q.end - p.end;
                // a chord within the tolerance points as the ends' own settling does
                chord.length() > tolerance && (chord.dot(p.along) < 0.0 || chord.dot(q.along) < 0.0)
            }
            _ => false,
        })
    };
    fitted(
        &mut shoot,
        ivl,
        |shoot, t| {
            let (end, along) = shoot.end_at(t, within(ivl, t))?;
            Ok(Shot { t, end, along })
        },
        folds,
        tolerance,
    )
}

/// The end of the geodesic of length `distance` that leaves `curve` at its parameter `t`
/// square to it, to `side`, on `surface` (over its parameter box `domain`), and the curve's
/// unit tangent carried along the geodesic to that end: the point of `curve`'s offset along
/// the surface at `t` ([`geodesic_offset`]) and the offset's own direction there, each to the
/// integration's settling (a tenth of `tolerance`), not through the offset's fit (the pin's
/// `curve::geodesic_offset::geodesic_end`). It ends no farther past the box than `past`. At a corner
/// of `curve` the tangent is that of the piece `approach` names: [`Approach::Below`] where a stretch
/// of the curve ends at `t`.
///
/// # Errors
///
/// As [`geodesic_offset`]'s for one station; [`GeodesicOffsetError::Interval`] for a `t`
/// not finite.
#[allow(clippy::too_many_arguments)] // the pin's inputs, plus the budget and the stop
pub fn geodesic_end(
    surface: &Surface,
    domain: &Extent2d,
    curve: &Curve,
    t: f64,
    approach: Approach,
    distance: Length,
    side: Side,
    past: PastSide,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point3, Vec3), GeodesicOffsetError> {
    let (distance, tolerance) = checked(distance, tolerance)?;
    if !t.is_finite() {
        return Err(GeodesicOffsetError::Interval);
    }
    let mut shoot = Shoot::new(
        surface,
        domain,
        Some(curve),
        distance,
        side,
        tolerance,
        budget,
        stop,
    );
    shoot.past = past;
    shoot.end_at(t, approach)
}

/// The farthest `offset` (built by [`geodesic_offset`] for `curve` over `interval`) lies from
/// the ends of the geodesics shot at the quarter points of its spans between stations (the
/// pin's `curve::geodesic_offset::geodesic_offset_between`, `gap_at_quarters` and
/// `station_params`): an interpolating cubic can pass through the middles and still stray
/// between them. [`geodesic_offset`] now reads the quarters too while it fits (the pin reads
/// only the middles), so this re-reads what it measured. Measured, not proved. Its geodesics end as
/// [`PastSide::Settled`] says.
///
/// # Errors
///
/// As [`geodesic_offset`]'s for one station; [`GeodesicOffsetError::Interval`] for an
/// interval not finite and increasing.
#[allow(clippy::too_many_arguments)] // the pin's inputs, plus the budget and the stop
pub fn geodesic_offset_between(
    surface: &Surface,
    domain: &Extent2d,
    curve: &Curve,
    interval: Extent1d,
    offset: &GeodesicOffset,
    distance: Length,
    side: Side,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Length, GeodesicOffsetError> {
    let (distance, tolerance) = checked(distance, tolerance)?;
    let ivl = interval;
    if !(ivl.min().is_finite() && ivl.max().is_finite() && ivl.min() < ivl.max()) {
        return Err(GeodesicOffsetError::Interval);
    }
    let mut shoot = Shoot::new(
        surface,
        domain,
        Some(curve),
        distance,
        side,
        tolerance,
        budget,
        stop,
    );
    let mut worst = 0.0_f64;
    let params = &offset.params;
    for (a, b) in params.iter().zip(params.iter().skip(1)) {
        for f in [0.25, 0.75] {
            let t = a + f * (b - a);
            let (end, _) = shoot.end_at(t, within(ivl, t))?;
            worst = worst.max(offset.curve.point(t).distance(end));
        }
    }
    Ok(Length::from_mm(worst))
}

/// The geodesic of length `length` that leaves `from` (its foot on `surface` over `domain`)
/// along `direction` (taken into the tangent plane there), as a cubic B-spline on its own arc
/// length from 0, up to where it first meets a side of the parameter box that is not a
/// periodic seam, if it does before `length` (the part on the surface: the curve's interval
/// says how long it is). Stations at even steps of that length, each the end of the geodesic
/// of that length (as [`geodesic_offset`] shoots them, settled to a tenth of `tolerance`),
/// interpolated, the spans halved until the interpolant is within `tolerance` of the
/// geodesic shot at every span's middle (at most [`MAX_STATIONS`];
/// [`GeodesicOffset::worst`] says how near). On a plane a straight line; on a cylinder a
/// helix, its rulings and circles included (the pin's
/// `curve::geodesic_offset::geodesic_from`).
///
/// Where it meets the box: the box's sides are among the breaks a step is cut at, so the
/// geodesic is integrated up to the side and stops there, moving out across it; the length it
/// ran is settled as its end is (the step count doubled until two successive lengths lie
/// within a tenth of `tolerance`). A geodesic stopping short of half the length asked is run
/// again twice as far as it got (each run at most halves the length, at most
/// [`EXIT_HALVINGS`] runs): the pin's own rule for a step cut at the side in one long step,
/// chosen by the length run, not a retry on a refusal.
///
/// Measured, not proved: the result is [`Basis::Sampled`] owing [`Owed::GeodesicOffset`]
/// (the same proof owed as the offset's: an enclosure of the integration and of the cubic
/// between the stations).
///
/// # Errors
///
/// [`GeodesicOffsetError`]: a length or a tolerance not finite and positive
/// ([`GeodesicOffsetError::Distance`], [`GeodesicOffsetError::Tolerance`]), a start with no
/// foot ([`GeodesicOffsetError::NoFoot`]), a direction with no part along the surface
/// ([`GeodesicOffsetError::NoTangent`]), one pointing out of the box from its side
/// ([`GeodesicOffsetError::LeavesSurface`]), a surface singular on the way, a station or a
/// length that does not settle ([`GeodesicOffsetError::NotSettled`]), and the feet's and the
/// fit's errors.
#[allow(clippy::too_many_arguments)] // the pin's inputs, plus the budget and the stop
pub fn geodesic_from(
    surface: &Surface,
    domain: &Extent2d,
    from: Point3,
    direction: Vec3,
    length: Length,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    let (length, tolerance) = checked(length, tolerance)?;
    let mut shoot = Shoot::new(
        surface,
        domain,
        None,
        length,
        Side::Left,
        tolerance,
        budget,
        stop,
    );
    let (start, first, along) = shoot.leaving_point(from, direction)?;
    // the length on the surface: all of it, or up to the side it meets
    let mut ask = length;
    let mut stopped = shoot.reach(start, first, ask)?.1;
    let mut run = stopped.unwrap_or(ask);
    for _ in 0..EXIT_HALVINGS {
        if !(stopped.is_some() && run < 0.5 * ask) {
            break;
        }
        ask = 2.0 * run;
        stopped = shoot.reach(start, first, ask)?.1;
        run = stopped.unwrap_or(ask);
    }
    // stopped at a side within the settling of its start (a geodesic that ran all its
    // length, however short, did not leave)
    #[allow(clippy::neg_cmp_op_on_partial_ord)] // refuses NaN too
    if !(run > 0.0) || (stopped.is_some() && run <= shoot.settle) {
        return Err(GeodesicOffsetError::LeavesSurface);
    }
    // a station short of the side by no more than the settling is on the geodesic to it
    let on = move |shoot: &mut Shoot<'_>, s: f64| -> Result<Point3, GeodesicOffsetError> {
        let (p, stopped) = shoot.reach(start, first, s)?;
        if stopped.is_some_and(|ran| s - ran > shoot.settle) {
            return Err(GeodesicOffsetError::LeavesSurface);
        }
        Ok(p)
    };
    fitted(
        &mut shoot,
        Extent1d::new(0.0, run).ok_or(GeodesicOffsetError::Interval)?,
        |shoot, t| {
            let end = on(shoot, t)?;
            Ok(Shot { t, end, along })
        },
        |_| false,
        tolerance,
    )
}

/// The point of `curve` at `t` on `surface` and the unit direction, in the tangent plane there,
/// in which its offset's geodesic to `side` leaves it ([`geodesic_offset`]), at a corner of `curve`
/// square to the piece `approach` names ([`geodesic_end`]).
///
/// # Errors
///
/// [`GeodesicOffsetError`]: no foot in `domain`, a singular surface or no tangent there.
#[allow(clippy::too_many_arguments)] // the offset's inputs
pub fn geodesic_leaves(
    surface: &Surface,
    domain: &Extent2d,
    curve: &Curve,
    t: f64,
    approach: Approach,
    side: Side,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Point3, Vec3), GeodesicOffsetError> {
    let (_, tolerance) = checked(tolerance, tolerance)?;
    let mut shoot = Shoot::new(
        surface,
        domain,
        Some(curve),
        0.0,
        side,
        tolerance,
        budget,
        stop,
    );
    let (_, d, w) = shoot.square_at(t, approach)?;
    Ok((d.p, w))
}

/// Where a geodesic from a point gets to in its box: how large a box it needs, not a point to
/// build on.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Way {
    /// The parameters it starts at.
    pub start: Point2,
    /// The parameters it ends at: its end's, or where it leaves the box.
    pub end: Point2,
    /// Its parameters' rates there, a unit of length.
    pub rate: (f64, f64),
    /// The length it ran in the box.
    pub ran: f64,
    /// Whether it left the box there.
    pub leaves: bool,
}

/// How many tolerances one step of [`geodesic_way`] and the same way in two may differ by, over
/// the whole length. Near where a net's parameter runs out the rates grow without bound, and an
/// error of the direction there turns into length: steps judged by their rates alone read 6%
/// more length than an exact ball's net has. Judged so, the length read is within some ten
/// tolerances of it however far the sides are out.
pub(crate) const WAY_SLACK: f64 = 1e3;

/// [`Way`] of the geodesic of length `length` leaving `from` along `direction`.
///
/// # Errors
///
/// As [`geodesic_from`]'s, but for those of its settling and its fit.
#[allow(clippy::too_many_arguments)] // geodesic_from's inputs
pub(crate) fn geodesic_way(
    surface: &Surface,
    domain: &Extent2d,
    from: Point3,
    direction: Vec3,
    length: Length,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Way, GeodesicOffsetError> {
    let (length, tolerance) = checked(length, tolerance)?;
    let mut shoot = Shoot::new(
        surface,
        domain,
        None,
        length,
        Side::Left,
        tolerance,
        budget,
        stop,
    );
    let (start, _, _) = shoot.leaving_point(from, direction)?;
    // whether two ends of a step `by` long agree: in space, and in where their directions lead
    let slack = WAY_SLACK * tolerance / length;
    let agree = |shoot: &Shoot<'_>, x: &Ran, y: &Ran, by: f64| {
        let at = |(end, (a, b), _): &Ran| {
            let d = shoot.derivs(*end, (-a, -b))?;
            Ok::<_, GeodesicOffsetError>((d.p, d.su * *a + d.sv * *b))
        };
        let ((p, v), (q, w)) = (at(x)?, at(y)?);
        let stop = match (x.2, y.2) {
            (None, None) => 0.0,
            (Some(s), Some(t)) => (s - t).abs(),
            _ => return Ok(false),
        };
        let off = p.distance(q).max(stop).max((v - w).length() * length);
        Ok::<_, GeodesicOffsetError>(off <= slack * by)
    };
    #[allow(clippy::cast_precision_loss)] // a few steps
    let whole = length / FIRST_STEPS as f64;
    let least = shoot.settle.min(whole);
    let [u, v, a, b] = start;
    let start = Point2::new(u, v);
    let (mut end, mut rate) = (start, (a, b));
    let (mut ran, mut step) = (0.0, whole);
    loop {
        let here = Way {
            start,
            end,
            rate,
            ran,
            leaves: false,
        };
        let left = length - ran;
        if left <= CUT_MARGIN * whole {
            return Ok(here);
        }
        let by = step.min(left);
        let state = [end.x, end.y, rate.0, rate.1];
        // a stage out of the box, or a step that differs from its two halves, is too long
        let run = |shoot: &mut Shoot<'_>, steps| match shoot.integrate_over(state, steps, by) {
            Ok(next) => Ok(Some(next)),
            Err(GeodesicOffsetError::LeavesSurface) => Ok(None),
            Err(err) => Err(err),
        };
        let next = match (run(&mut shoot, 1)?, by > least) {
            (Some(one), true) => match run(&mut shoot, 2)? {
                Some(two) if agree(&shoot, &one, &two, by)? => Some(two),
                _ => None,
            },
            (one, _) => one,
        };
        match next {
            Some((at, to, stopped)) => {
                (end, rate) = (at, to);
                if let Some(some) = stopped {
                    return Ok(Way {
                        start,
                        end,
                        rate,
                        ran: ran + some,
                        leaves: true,
                    });
                }
                // a step the length run does not grow by never ends the way
                let on = ran + by;
                if on <= ran {
                    return Err(GeodesicOffsetError::NotSettled);
                }
                ran = on;
                step = (2.0 * step).min(whole);
            }
            // at the side within the settling
            None if by <= least => {
                return Ok(Way {
                    leaves: true,
                    ..here
                });
            }
            None => step = (0.5 * by).max(least),
        }
    }
}

/// [`geodesic_way`] settled as the offsets' own geodesics are ([`Shoot::reach`]): its length and
/// its end to a tenth of the tolerance.
///
/// # Errors
///
/// As [`geodesic_from`]'s, but for those of its fit.
// perf: 48 steps at the least, against the one or two of a way on a net that hardly bends.
#[allow(clippy::too_many_arguments)] // geodesic_from's inputs
pub(crate) fn settled_way(
    surface: &Surface,
    domain: &Extent2d,
    from: Point3,
    direction: Vec3,
    length: Length,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Way, GeodesicOffsetError> {
    let (length, tolerance) = checked(length, tolerance)?;
    let mut shoot = Shoot::new(
        surface,
        domain,
        None,
        length,
        Side::Left,
        tolerance,
        budget,
        stop,
    );
    let (start, _, _) = shoot.leaving_point(from, direction)?;
    let (_, (end, rate, stopped)) = shoot.settled(start, length)?;
    Ok(Way {
        start: Point2::new(start[0], start[1]),
        end,
        rate,
        ran: stopped.unwrap_or(length),
        leaves: stopped.is_some(),
    })
}

/// The most times [`geodesic_from`] runs a geodesic that stopped at a side short of half its
/// length again, twice as far as it got: each run at most halves the length, and 2^64 is
/// past any ratio of finite lengths a tolerance resolves (the pin's `EXIT_HALVINGS`).
pub const EXIT_HALVINGS: usize = 64;

/// The breaks of `surface` strictly inside `lo..hi` across `axis`
/// ([`Surface::piece_breaks`]); an offset's are its base's, whose second derivatives jump
/// there and the offset's with them.
fn breaks_of(surface: &Surface, axis: ParamAxis, lo: f64, hi: f64) -> Option<Vec<f64>> {
    let offset = match surface {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => Some(o),
            _ => None,
        },
        _ => None,
    };
    let Some(o) = offset else {
        return surface.piece_breaks(axis, lo, hi);
    };
    let [fu, fv] = o.flip();
    let flip = match axis {
        ParamAxis::U => fu,
        ParamAxis::V => fv,
    };
    if flip {
        let breaks = breaks_of(o.base(), axis, -hi, -lo)?;
        Some(breaks.into_iter().rev().map(|x| -x).collect())
    } else {
        breaks_of(o.base(), axis, lo, hi)
    }
}

/// The side of `t` that `ivl` lies on: the curve may turn a corner where the interval ends, and a
/// station between can round to that end.
fn within(ivl: Extent1d, t: f64) -> Approach {
    if t < ivl.max() {
        Approach::Above
    } else {
        Approach::Below
    }
}

/// Whether `b` is proved no longer across than `most`: its diagonal, rounded outward.
fn is_within(b: &Extent3d, most: f64) -> bool {
    b.radius_upper(b.min()) <= most
}

/// A distance and a tolerance in mm, each refused unless finite and positive.
fn checked(distance: Length, tolerance: Length) -> Result<(f64, f64), GeodesicOffsetError> {
    let (distance, tolerance) = (distance.mm(), tolerance.mm());
    if !(distance.is_finite() && distance > 0.0) {
        return Err(GeodesicOffsetError::Distance);
    }
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(GeodesicOffsetError::Tolerance);
    }
    Ok((distance, tolerance))
}

/// A geodesic shot from the curve at `t`: its end, and the curve's direction carried to it (for
/// a geodesic from a point the direction it left in, which nothing reads).
#[derive(Clone, Copy)]
struct Shot {
    t: f64,
    end: Point3,
    along: Vec3,
}

/// The cubic through the ends `shoot` finds over `ivl`, from [`FIRST_STATIONS`] even stations,
/// each span past the tolerance at its middle or a quarter point halved until none is (at most
/// [`MAX_STATIONS`] stations and [`MAX_HALVINGS`] halvings of one span). Every shot is kept: a
/// span's middle is its halves' station and its quarter points their middles.
///
/// The pin doubles all its stations. The ends' second derivative along the curve jumps where a
/// geodesic starts or ends on one of the surface's knot lines, and the cubic is as far off
/// beside the jump as the square of the span there, so only those spans need to be short: a
/// loft with four knot lines within a thousandth of its width is not met at all with 1025 even
/// stations.
fn fitted<'a>(
    shoot: &mut Shoot<'a>,
    ivl: Extent1d,
    mut shot: impl FnMut(&mut Shoot<'a>, f64) -> Result<Shot, GeodesicOffsetError>,
    folds: impl Fn(&[Shot]) -> bool,
    tolerance: f64,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    #[allow(clippy::cast_precision_loss)] // a few stations
    let even = |i: usize| ivl.evaluate(i as f64 / (FIRST_STATIONS - 1) as f64);
    let mut stations: Vec<Shot> = Vec::with_capacity(FIRST_STATIONS);
    for i in 0..FIRST_STATIONS {
        stations.push(shot(shoot, even(i))?);
    }
    // each span's quarter points and middle, empty until it is read, and its halvings
    let mut spans: Vec<(Vec<Shot>, u32)> = vec![(Vec::new(), 0); FIRST_STATIONS - 1];
    loop {
        if folds(&stations) {
            return Err(GeodesicOffsetError::Folds);
        }
        let params: Vec<f64> = stations.iter().map(|s| s.t).collect();
        let ends: Vec<[f64; 3]> = stations.iter().map(|s| s.end.to_array()).collect();
        let fit = interpolate(&ends, &params, 3, &End::Point, &End::Point)
            .map_err(GeodesicOffsetError::Fit)?
            .into_curve()
            .map_err(GeodesicOffsetError::Nurbs)?;
        let fit = Curve::Nurbs(Arc::new(fit));
        // read at each span's quarter points as well as its middle: where the offset is
        // checked (`geodesic_offset_between`), so a fit stopped here is not refused there (the
        // pin reads only the middles, a pin bug: docs/12 `geodesic-offset-quarters-unread`)
        // perf: three shots a span where the pin shoots one
        let mut worst = 0.0_f64;
        let mut room = MAX_STATIONS.saturating_sub(stations.len());
        let mut halved = false;
        let mut next = Vec::with_capacity(2 * stations.len());
        let mut next_spans = Vec::with_capacity(2 * spans.len());
        for (w, (read, halvings)) in stations.windows(2).zip(spans) {
            let [a, b] = w else { continue };
            let at = |f: f64| a.t + f * (b.t - a.t);
            let read = match read.as_slice() {
                [_, _, _] => read,
                // a half: its middle is known
                [m] => vec![shot(shoot, at(0.25))?, *m, shot(shoot, at(0.75))?],
                _ => vec![
                    shot(shoot, at(0.25))?,
                    shot(shoot, at(0.5))?,
                    shot(shoot, at(0.75))?,
                ],
            };
            let gap = read
                .iter()
                .map(|s| fit.point(s.t).distance(s.end))
                .fold(0.0_f64, f64::max);
            worst = worst.max(gap);
            next.push(*a);
            match read.as_slice() {
                &[q, m, r] if gap > tolerance && room > 0 && halvings < MAX_HALVINGS => {
                    room -= 1;
                    halved = true;
                    next.push(m);
                    next_spans.push((vec![q], halvings + 1));
                    next_spans.push((vec![r], halvings + 1));
                }
                _ => next_spans.push((read, halvings)),
            }
        }
        if worst <= tolerance || !halved {
            return Ok(GeodesicOffset {
                curve: fit,
                worst: Length::from_mm(worst),
                stations: stations.len(),
                params,
                basis: Basis::Sampled {
                    owed: Owed::GeodesicOffset,
                },
            });
        }
        next.extend(stations.last().copied());
        (stations, spans) = (next, next_spans);
    }
}

/// One offset's geodesics, or one geodesic from a point: what each shot needs.
struct Shoot<'a> {
    surface: &'a Surface,
    domain: &'a Extent2d,
    /// The surface's period along u and v over `domain` (0: not periodic).
    periods: (f64, f64),
    /// The curve offset; `None` for one geodesic from a point ([`geodesic_from`]), which
    /// stops where it leaves the box ([`Shoot::stops_at_sides`]).
    curve: Option<&'a Curve>,
    distance: f64,
    side: Side,
    /// How far past the box an offset's geodesic may end.
    past: PastSide,
    /// How close two successive end points must lie for the integration to have settled.
    settle: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// The surface's derivatives to second order at a point.
struct Derivs {
    p: Point3,
    su: Vec3,
    sv: Vec3,
    suu: Vec3,
    suv: Vec3,
    svv: Vec3,
}

impl Derivs {
    /// `E G - F^2`, refused where not positive (NaN included).
    fn det(&self) -> Result<(f64, f64, f64, f64), GeodesicOffsetError> {
        let (e, f, g) = (
            self.su.dot(self.su),
            self.su.dot(self.sv),
            self.sv.dot(self.sv),
        );
        let det = e * g - f * f;
        if det > 0.0 {
            Ok((e, f, g, det))
        } else {
            Err(GeodesicOffsetError::Singular)
        }
    }
}

/// Whether `side`, a side of a geodesic's parameter box in a direction of period `period`,
/// is that whole period to the geodesic: its length within 8 epsilons of the period, so a
/// geodesic runs across the seam there. A box closed round a turn must pass this to be
/// crossed at its seam; one that falls short only by rounding (`lo + period` stored far from
/// zero) does not.
#[must_use]
pub fn spans_period(side: Extent1d, period: f64) -> bool {
    (side.length() - period).abs() <= 8.0 * f64::EPSILON * period
}

/// A geodesic integrated over a length ([`Shoot::integrate_over`]): its end, its parameter
/// direction there, and the length it ran where it stopped at a side of the box.
type Ran = (Point2, (f64, f64), Option<f64>);

/// A state's step and the most the parameter lines bend at its stages ([`STAGE_BENDS`]): `None`
/// where one of them lies outside the box.
type Stepped = Result<Option<([f64; 4], f64)>, GeodesicOffsetError>;

/// A state's rates `(u', v', u'', v'')` along its geodesic, and how much the parameter lines
/// bend there, where a step starts ([`BENDS`]) and at its stages ([`STAGE_BENDS`]); `None` outside
/// the box.
type Rates = Result<Option<([f64; 4], [f64; 2])>, GeodesicOffsetError>;

impl<'a> Shoot<'a> {
    #[allow(clippy::too_many_arguments)] // the shot's inputs
    fn new(
        surface: &'a Surface,
        domain: &'a Extent2d,
        curve: Option<&'a Curve>,
        distance: f64,
        side: Side,
        tolerance: f64,
        budget: &'a mut Budget,
        stop: &'a Stop,
    ) -> Self {
        let kinds = surface.domain();
        let period = |d: ParamDomain, side: Extent1d| match d {
            ParamDomain::Periodic { period, .. } if spans_period(side, period) => side.length(),
            _ => 0.0,
        };
        Self {
            surface,
            domain,
            periods: (
                period(kinds.u, domain.x_interval()),
                period(kinds.v, domain.y_interval()),
            ),
            curve,
            distance,
            side,
            past: PastSide::Settled,
            settle: tolerance * 0.1,
            budget,
            stop,
        }
    }
}

impl Shoot<'_> {
    /// `uv` taken into the parameter box, across a periodic surface's seam where it runs over
    /// one; `None` where it lies outside the box by more than [`STAGE_PAST`].
    fn inside(&self, uv: Point2) -> Option<Point2> {
        let (inside, at) =
            self.domain
                .contains_periodic_point(uv, self.periods.0, self.periods.1, STAGE_PAST);
        inside.then_some(at)
    }

    /// Whether an offset's geodesic may end at `uv`, taken into the box ([`Shoot::inside`]): no
    /// farther past a side than [`Shoot::past`] says. Settled, the surface is proved to run no
    /// farther than that from `uv` back to the side ([`Shoot::runs_to`]): to the side's point at the
    /// same other parameter, or on a sheet slanted to the side to the one square to it. The speed
    /// across the side at `uv` alone does not tell: it may fall to nothing on the way out.
    // perf: a point, a jet and up to four enclosures more, only for an end outside the box.
    fn may_end(&self, uv: Point2) -> bool {
        if self.past == PastSide::Read {
            return true;
        }
        let (u, v) = (self.domain.x_interval(), self.domain.y_interval());
        // a seam is no side
        let held = |x: f64, side: Extent1d, period: f64| {
            if period > 0.0 { x } else { side.clamp_value(x) }
        };
        let in_box =
            |p: Point2| Point2::new(held(p.x, u, self.periods.0), held(p.y, v, self.periods.1));
        let at = in_box(uv);
        if at == uv || self.runs_to(uv, at) {
            return true;
        }
        let jet = self.surface.jet::<1>(at, [Approach::Above; 2]);
        let out = self.surface.point(uv) - self.surface.point(at);
        let along = |i: usize, j: usize| {
            (jet.get(i, j).map(|d| out.dot(d) / d.dot(d)))
                .filter(|x| x.is_finite())
                .unwrap_or(0.0)
        };
        // past both, the nearest is taken to be the corner
        let square = match (at.x == uv.x, at.y == uv.y) {
            (true, false) => Point2::new(at.x + along(1, 0), at.y),
            (false, true) => Point2::new(at.x, at.y + along(0, 1)),
            _ => return false,
        };
        self.runs_to(uv, in_box(square))
    }

    /// Whether the surface is proved to run no farther than the settling distance from `from` to
    /// `to`: the straight way between them by the partials over the box it crosses
    /// ([`Surface::displacement`]), or all of the surface over that box lies in one no longer
    /// across (a procedural surface, whose partials that does not read).
    fn runs_to(&self, from: Point2, to: Point2) -> bool {
        let surface = self.surface.exact();
        let over = || surface.box_over(Extent2d::hull([from, to])?);
        (surface.displacement(from, to)).is_some_and(|far| far <= self.settle)
            || over().is_some_and(|b| is_within(&b, self.settle))
    }

    /// Whether the geodesics stop where they leave the box, across a side that is not a
    /// periodic seam: one geodesic from a point does ([`geodesic_from`]: the part on the
    /// surface); an offset's may not leave it ([`geodesic_offset`]: refused).
    fn stops_at_sides(&self) -> bool {
        self.curve.is_none()
    }

    /// The point the geodesic from state `start` (at `first`) reaches `s` along, settled
    /// ([`Shoot::settled`]), and the length it ran where it stopped at a side of the box (the
    /// pin's `geodesic_from`'s `at`).
    fn reach(
        &mut self,
        start: [f64; 4],
        first: Point3,
        s: f64,
    ) -> Result<(Point3, Option<f64>), GeodesicOffsetError> {
        if s <= 0.0 {
            return Ok((first, None));
        }
        let (p, (_, _, stopped)) = self.settled(start, s)?;
        Ok((p, stopped))
    }

    /// The end of the geodesic from state `start`, `s` long, with its point: the step count
    /// doubled from [`FIRST_STEPS`] until two successive ends, and the lengths run where they
    /// stopped at a side, lie within the settling.
    fn settled(&mut self, start: [f64; 4], s: f64) -> Result<(Point3, Ran), GeodesicOffsetError> {
        let mut steps = FIRST_STEPS;
        let (end, _, stopped) = self.integrate_over(start, steps, s)?;
        let mut last = (self.derivs(end, (0.0, 0.0))?.p, stopped);
        while steps < MAX_STEPS {
            steps *= 2;
            let (end, (a, b), stopped) = self.integrate_over(start, steps, s)?;
            let ran = (end, (a, b), stopped);
            let next = (self.derivs(end, (-a, -b))?.p, stopped);
            let same_stop = match (next.1, last.1) {
                (None, None) => true,
                (Some(x), Some(y)) => (x - y).abs() <= self.settle,
                _ => false,
            };
            if next.0.distance(last.0) <= self.settle && same_stop {
                return Ok((next.0, ran));
            }
            last = next;
        }
        Err(GeodesicOffsetError::NotSettled)
    }

    /// Whether state `s`, `left` short of its geodesic's end, leaves the box here: it lies on
    /// (or past) a side that is not a periodic seam, moving out across it fast enough to pass
    /// the side by more than the settling over the length left (a state moving out slower
    /// runs along the side to the integration's resolution, as a ruling or a circle on a
    /// box's side does: it is not stopped, and its steps hold it on the side,
    /// [`Shoot::held`]). The distance from a side of constant u grows at
    /// `|du/ds| |S_u x S_v| / |S_v|`, and from one of constant v at
    /// `|dv/ds| |S_u x S_v| / |S_u|` (the pin's `Shoot::leaving`).
    fn leaving(&self, s: [f64; 4], left: f64) -> Result<bool, GeodesicOffsetError> {
        let [u, v, a, b] = s;
        let [across_u, across_v] = self.sides_out(s);
        if across_u.is_none() && across_v.is_none() {
            return Ok(false);
        }
        let Some(at) = self.inside(Point2::new(u, v)) else {
            return Ok(true);
        };
        let d = self.derivs(at, (a, b))?;
        let area = d.su.cross(d.sv).length();
        let height =
            |rate: Option<f64>, along: Vec3| rate.map_or(0.0, |r| r * area / along.length());
        let speed = height(across_u, d.sv).max(height(across_v, d.su));
        // NaN (a side of no length) counts as leaving
        #[allow(clippy::neg_cmp_op_on_partial_ord)]
        Ok(!(speed * left <= self.settle))
    }

    /// For u and for v, the rate across a side of the box that state `s` lies on (or past),
    /// moving out across it, where the side is not a periodic seam.
    fn sides_out(&self, s: [f64; 4]) -> [Option<f64>; 2] {
        let [u, v, a, b] = s;
        let out = |x: f64, rate: f64, side: Extent1d, period: f64| {
            (period == 0.0 && ((x <= side.min() && rate < 0.0) || (x >= side.max() && rate > 0.0)))
                .then_some(rate.abs())
        };
        [
            out(u, a, self.domain.x_interval(), self.periods.0),
            out(v, b, self.domain.y_interval(), self.periods.1),
        ]
    }

    /// The parameters a step from state `s` holds where they are: for a geodesic from a point
    /// that [`Shoot::leaving`] did not stop, the parameter across each side it lies on moving
    /// out (it runs along the side); an offset's geodesics hold none (the pin's
    /// `Shoot::held`).
    fn held(&self, s: [f64; 4]) -> [Option<f64>; 2] {
        if !self.stops_at_sides() {
            return [None, None];
        }
        let [across_u, across_v] = self.sides_out(s);
        [across_u.map(|_| s[0]), across_v.map(|_| s[1])]
    }

    /// The derivatives at `uv`, read on the pieces a line moving along `(a, b)` runs into.
    fn derivs(&self, uv: Point2, (a, b): (f64, f64)) -> Result<Derivs, GeodesicOffsetError> {
        let side = |d: f64| {
            if d < 0.0 {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let jet = self.surface.jet::<2>(uv, [side(a), side(b)]);
        let at = |i: usize, j: usize| -> Result<Vec3, GeodesicOffsetError> {
            jet.get(i, j)
                .filter(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
                .ok_or(GeodesicOffsetError::Singular)
        };
        let p = at(0, 0)?;
        Ok(Derivs {
            p: Point3::new(p.x, p.y, p.z),
            su: at(1, 0)?,
            sv: at(0, 1)?,
            suu: at(2, 0)?,
            suv: at(1, 1)?,
            svv: at(0, 2)?,
        })
    }

    /// The parameter direction `(a, b)` with `S_u a + S_v b = w`, by its normal equations.
    fn parameter_direction(d: &Derivs, w: Vec3) -> Result<(f64, f64), GeodesicOffsetError> {
        let (e, f, g, det) = d.det()?;
        let (wu, wv) = (w.dot(d.su), w.dot(d.sv));
        Ok(((g * wu - f * wv) / det, (e * wv - f * wu) / det))
    }

    /// The fraction of the way from `x0` to `x1` along `axis` (up to `reach` times the way,
    /// past a sliver at `x0`) where the first of the surface's piece breaks lies, and its
    /// value there (the pin's `knot_on_way`, its knots' periodic copies read off
    /// [`Surface::piece_breaks`]); for a geodesic from a point, the box's sides across which
    /// the surface does not run on count as breaks (the pin adds them to its knots).
    // perf: one `piece_breaks` query (it allocates) per parameter per RK stage, as the pin
    // asks its knots per stage; the geodesic_offset tests run 27-43% more instructions than
    // before the cuts. Reading the breaks once per shot would remove most of it.
    fn break_on_way(
        &self,
        axis: ParamAxis,
        x0: f64,
        x1: f64,
        reach: f64,
    ) -> Result<Option<(f64, f64)>, GeodesicOffsetError> {
        let dx = x1 - x0;
        let far = x0 + reach * dx;
        if dx == 0.0 || !(dx.is_finite() && far.is_finite()) {
            return Ok(None);
        }
        // A break at the far end itself counts, and `breaks_of` gives only those strictly
        // inside: a stage that lands on a break exactly is read on the piece it comes from.
        let (lo, hi) = if dx > 0.0 {
            (x0, far.next_up())
        } else {
            (far.next_down(), x0)
        };
        let mut breaks = breaks_of(self.surface, axis, lo, hi).ok_or(GeodesicOffsetError::Winds)?;
        let (side, period) = match axis {
            ParamAxis::U => (self.domain.x_interval(), self.periods.0),
            ParamAxis::V => (self.domain.y_interval(), self.periods.1),
        };
        if self.stops_at_sides() && period == 0.0 {
            breaks.extend([side.min(), side.max()]);
        }
        Ok(breaks
            .into_iter()
            .map(|at| ((at - x0) / dx, at))
            .filter(|&(f, _)| f > CUT_MARGIN && f <= reach)
            .min_by(|a, b| a.0.total_cmp(&b.0)))
    }

    /// The fraction of the way from state `s` to state `next` (by the parameters, linearly, up
    /// to `reach` times the way) where the first break after `s` lies, if any, with its axis
    /// (0: u, 1: v) and its value (the pin's `Shoot::first_knot`).
    fn first_break(
        &self,
        s: [f64; 4],
        next: [f64; 4],
        reach: f64,
    ) -> Result<Option<(f64, usize, f64)>, GeodesicOffsetError> {
        let [u0, v0, _, _] = s;
        let [u1, v1, _, _] = next;
        let u = self
            .break_on_way(ParamAxis::U, u0, u1, reach)?
            .map(|(f, at)| (f, 0, at));
        let v = self
            .break_on_way(ParamAxis::V, v0, v1, reach)?
            .map(|(f, at)| (f, 1, at));
        Ok(match (u, v) {
            (Some(a), Some(b)) => Some(if b.0 < a.0 { b } else { a }),
            (a, b) => a.or(b),
        })
    }

    /// The fraction of the way from state `s` to state `next` (by the parameters, linearly,
    /// at most the whole way, more than 0) where it first meets a side of the box that is not
    /// a periodic seam, with the side's axis (0: u, 1: v) and value: the side a step whose
    /// stage ran out of the box crosses, however near `s` (the pin's `Shoot::side_on_way`).
    fn side_on_way(&self, s: [f64; 4], next: [f64; 4]) -> Option<(f64, usize, f64)> {
        let [u0, v0, _, _] = s;
        let [u1, v1, _, _] = next;
        let side = |x0: f64, x1: f64, ivl: Extent1d, period: f64| -> Option<(f64, f64)> {
            let dx = x1 - x0;
            if period > 0.0 || dx == 0.0 || !dx.is_finite() {
                return None;
            }
            let at = if dx > 0.0 { ivl.max() } else { ivl.min() };
            let f = (at - x0) / dx;
            (f > 0.0 && f <= 1.0).then_some((f, at))
        };
        let u = side(u0, u1, self.domain.x_interval(), self.periods.0).map(|(f, at)| (f, 0, at));
        let v = side(v0, v1, self.domain.y_interval(), self.periods.1).map(|(f, at)| (f, 1, at));
        match (u, v) {
            (Some(a), Some(b)) => Some(if b.0 < a.0 { b } else { a }),
            (a, b) => a.or(b),
        }
    }

    /// The geodesic equation's right-hand side at state `(u, v, a, b)`: `(a, b, a', b')`, for
    /// a step from state `from`; `None` where the state lies outside the box. A step lives in
    /// one piece (it is cut at breaks): a stage rounded past a break from `from` is read on
    /// the break, on `from`'s side (the pin's `Shoot::rate`).
    fn rate(&self, s: [f64; 4], from: [f64; 4]) -> Rates {
        let [u, v, a, b] = s;
        let read = |axis, x: f64, x0: f64, velocity: f64| {
            Ok::<_, GeodesicOffsetError>(
                self.break_on_way(axis, x0, x, 1.0)?
                    .map_or((x, velocity), |(_, at)| (at, x0 - x)),
            )
        };
        let (ue, ua) = read(ParamAxis::U, u, from[0], a)?;
        let (ve, vb) = read(ParamAxis::V, v, from[1], b)?;
        let Some(at) = self.inside(Point2::new(ue, ve)) else {
            return Ok(None);
        };
        let d = self.derivs(at, (ua, vb))?;
        let q = d.suu * (a * a) + d.suv * (2.0 * a * b) + d.svv * (b * b);
        let (e, f, g, det) = d.det()?;
        let (ru, rv) = (-d.su.dot(q), -d.sv.dot(q));
        let (da, db) = ((g * ru - f * rv) / det, (e * rv - f * ru) / det);
        // |S_u a' + S_v b'|, by the equations a' and b' solve; a rounding may leave it below 0
        let bend = (da * ru + db * rv).max(0.0).sqrt();
        // how fast each parameter's own line changes that parameter's rate, by the rate itself
        let own_u = (g * d.su.dot(d.suu) - f * d.sv.dot(d.suu)) / det * a;
        let own_v = (e * d.sv.dot(d.svv) - f * d.su.dot(d.svv)) / det * b;
        let at_stage = bend.max(own_u.abs()).max(own_v.abs());
        Ok(Some(([a, b, da, db], [bend, at_stage])))
    }

    /// Refused once the caller has set the stop.
    fn go_on(&self) -> Result<(), GeodesicOffsetError> {
        (self.stop.check()).map_err(|_| GeodesicOffsetError::Surface(SurfaceError::Stopped))
    }

    /// How much the parameter lines bend where the straight way in the parameters from state `s` to
    /// `next` meets the box's side, for a step that ran out of it; nothing where that is not read.
    fn bend_at_side(&self, s: [f64; 4], next: [f64; 4]) -> f64 {
        let f = self.side_on_way(s, next).map_or(1.0, |(f, _, _)| f);
        let mut at = s;
        for (x, to) in at.iter_mut().zip(next) {
            *x += f * (to - *x);
        }
        let read = self.rate(at, s).ok().flatten();
        read.map_or(0.0, |(_, [_, bend])| bend)
    }

    /// One Runge-Kutta step of length `h` from state `s`, whose rates are `k1` (`None`: outside
    /// the box), its stages and end holding the parameters [`Shoot::held`] names, and the most the parameter
    /// lines bend at its stages; `None` where a stage lies outside the box. Each step tried is one unit of the budget, kept or not.
    fn step(&mut self, s: [f64; 4], k1: Option<[f64; 4]>, h: f64) -> Stepped {
        self.budget
            .charge(1)
            .map_err(|e| GeodesicOffsetError::Surface(SurfaceError::Exhausted(e)))?;
        #[cfg(test)]
        tests::paid(self.budget.used(), self.stop);
        let add = |s: [f64; 4], r: [f64; 4], f: f64| {
            let mut out = s;
            for (x, r) in out.iter_mut().zip(r) {
                *x += r * f;
            }
            out
        };
        let hold = self.held(s);
        let pin = |mut s: [f64; 4]| {
            for (x, at) in s.iter_mut().zip(hold) {
                if let Some(at) = at {
                    *x = at;
                }
            }
            s
        };
        let Some(k1) = k1 else {
            return Ok(None);
        };
        let Some((k2, [_, b2])) = self.rate(pin(add(s, k1, 0.5 * h)), s)? else {
            return Ok(None);
        };
        let Some((k3, [_, b3])) = self.rate(pin(add(s, k2, 0.5 * h)), s)? else {
            return Ok(None);
        };
        let Some((k4, [_, b4])) = self.rate(pin(add(s, k3, h)), s)? else {
            return Ok(None);
        };
        let mut next = s;
        for (((x, a), (b, c)), d) in next.iter_mut().zip(k1).zip(k2.into_iter().zip(k3)).zip(k4) {
            *x += h / 6.0 * (a + 2.0 * b + 2.0 * c + d);
        }
        Ok(Some((pin(next), b2.max(b3).max(b4))))
    }

    /// The end of the geodesic of length `distance` from state `start` in `steps` steps of the
    /// classical Runge-Kutta rule, more where the parameter lines bend ([`BENDS`]), and its
    /// parameter direction there; refused where it leaves the box.
    fn integrate(
        &mut self,
        start: [f64; 4],
        steps: usize,
    ) -> Result<(Point2, (f64, f64)), GeodesicOffsetError> {
        let (end, along, stopped) = self.integrate_over(start, steps, self.distance)?;
        if stopped.is_some() {
            return Err(GeodesicOffsetError::LeavesSurface);
        }
        Ok((end, along))
    }

    /// [`Shoot::integrate`] for a geodesic of length `distance`, stopped where it leaves the
    /// box across a side that is not a periodic seam (a geodesic from a point only): its end
    /// there, its direction, and the length it ran where it stopped there (`None` where it
    /// ran all of `distance`). The length run is added up step by step (the pin's
    /// `Shoot::integrate_over`).
    fn integrate_over(
        &mut self,
        start: [f64; 4],
        steps: usize,
        distance: f64,
    ) -> Result<Ran, GeodesicOffsetError> {
        let leaves = || GeodesicOffsetError::LeavesSurface;
        #[allow(clippy::cast_precision_loss)] // at most MAX_STEPS
        let h = distance / steps as f64;
        // A step across a break (where the surface's second derivatives jump, as at a
        // rational circle's quarters and a periodic surface's seam, and for a geodesic from a
        // point a side of the box) is cut there and the state put on the break itself, so
        // every step reads the derivatives of one piece only: the rule's order holds only
        // where the geodesic equation is smooth over the step. A break just past a step's end
        // (up to half a step on) is reached in one longer step, so no step ends a rounding's
        // width short of a break and reads the piece behind it. Cut places are chosen from
        // the surface's breaks up front (the pin's `Shoot::integrate_over`), not a retry.
        let mut s = start;
        let mut left = distance;
        let mut ran = 0.0;
        let most = steps.max(MAX_STEPS).saturating_mul(MAX_CUTS);
        for _ in 0..most {
            #[allow(clippy::neg_cmp_op_on_partial_ord)] // stops on NaN too
            if !(left > CUT_MARGIN * h) {
                break;
            }
            self.go_on()?;
            // on a side of the box, moving out: a geodesic from a point leaves the surface
            // here (moving out slower, its step holds it on the side)
            if self.stops_at_sides() && self.leaving(s, left)? {
                return self.stopped(s, ran);
            }
            // the state's rates, once for every step tried from it, and the step they allow
            let (k1, bend) = self.rate(s, s)?.unzip();
            #[allow(clippy::cast_precision_loss)] // at most MAX_STEPS
            let bends = bend.map_or(0.0, |[bend, _]| bend) * steps as f64;
            let mut hh = if bends * h > BENDS { BENDS / bends } else { h }.min(left);
            // a step one of whose stages runs out of the box: an offset's geodesic leaves the
            // surface (refused); one from a point is cut where the state's own direction meets
            // the box's side, or a break before it
            let (to, by) = loop {
                let (next, out, bend) = if let Some((next, bend)) = self.step(s, k1, hh)? {
                    (next, false, bend)
                } else {
                    let [u, v, a, b] = s;
                    let mut next = [u + hh * a, v + hh * b, a, b];
                    for (x, at) in next.iter_mut().zip(self.held(s)) {
                        if let Some(at) = at {
                            *x = at;
                        }
                    }
                    (next, true, self.bend_at_side(s, next))
                };
                // far too long for how the parameter lines bend on its way, whether it ran out of
                // the box or not ([`STAGE_BENDS`]); by the step count, so more steps are shorter
                #[allow(clippy::cast_precision_loss)] // at most MAX_STEPS
                let bends = bend * steps as f64 * hh;
                if bends > STAGE_BENDS && bends.is_finite() {
                    self.go_on()?;
                    hh *= 0.5;
                    continue;
                }
                if out && !self.stops_at_sides() {
                    return Err(leaves());
                }
                let mut cut_at = self.first_break(s, next, (left / hh).min(1.5))?;
                if out
                    && let Some(side) = self.side_on_way(s, next)
                    && cut_at.is_none_or(|(f, _, _)| side.0 < f)
                {
                    cut_at = Some(side);
                }
                if let Some((f, axis, at)) = cut_at {
                    // where the step meets the break: Newton's rule on the parameter along the
                    // geodesic, its rate the state's own (du/ds, dv/ds)
                    let mut cut = (f * hh).min(left);
                    let (mut part, mut bend) = self.step(s, k1, cut)?.ok_or_else(leaves)?;
                    for _ in 0..NEWTON_CUTS {
                        let (Some(x), Some(rate)) = (part.get(axis), part.get(axis + 2)) else {
                            break;
                        };
                        let fix = (at - x) / rate;
                        if !fix.is_finite() || fix == 0.0 {
                            break;
                        }
                        cut = (cut + fix).max(0.0).min(left);
                        (part, bend) = self.step(s, k1, cut)?.ok_or_else(leaves)?;
                    }
                    // a break past the step's end makes the step longer than the one tried above: where
                    // that is far too long, a shorter one is tried, in the end one that doesn't reach it
                    #[allow(clippy::cast_precision_loss)] // at most MAX_STEPS
                    let bends = bend * steps as f64 * cut;
                    if bends > STAGE_BENDS && bends.is_finite() {
                        self.go_on()?;
                        hh *= 0.5;
                        continue;
                    }
                    if let Some(x) = part.get_mut(axis) {
                        *x = at;
                    }
                    break (self.on_next_piece(part)?, cut);
                }
                if out {
                    return Err(leaves());
                }
                break (next, hh);
            };
            s = to;
            left -= by;
            ran += by;
        }
        if left > CUT_MARGIN * h {
            if self.stops_at_sides() && self.leaving(s, left)? {
                return self.stopped(s, ran);
            }
            // The cap came first. The pin takes all that is left in one step here, however long;
            // an end made so is no geodesic's, so the count is refused.
            return Err(GeodesicOffsetError::NotSettled);
        }
        let [u, v, a, b] = s;
        Ok((
            self.inside(Point2::new(u, v)).ok_or_else(leaves)?,
            (a, b),
            None,
        ))
    }

    /// [`Shoot::integrate_over`]'s result for a geodesic stopped at state `s` on a side of
    /// the box, having run `ran`.
    fn stopped(&self, s: [f64; 4], ran: f64) -> Result<Ran, GeodesicOffsetError> {
        let [u, v, a, b] = s;
        let end = self
            .inside(Point2::new(u, v))
            .ok_or(GeodesicOffsetError::LeavesSurface)?;
        Ok((end, (a, b), Some(ran)))
    }

    /// The foot `uv` of a station, put on a break of the surface it lies within the settling
    /// distance of (a tenth of the tolerance): a curve along a joint of the
    /// surface (the edge a surface was continued past) has its feet a rounding to either side of
    /// it, and a geodesic started a rounding short of the break would read its first stage's
    /// second derivatives behind it, an error of the first order in the step that no halving
    /// brings to a tenth of the tolerance and that differs from station to station. On the break
    /// the piece is read by the geodesic's own direction ([`Shoot::derivs`]).
    ///
    /// The speed at `uv` only says where to look: it may grow on the way, so the foot is moved only
    /// where the surface is proved to run no farther than that, both parameters' moves together
    /// ([`Shoot::runs_to`]), and never to where no geodesic leaves. The nearest break comes first,
    /// whichever parameter it is across.
    // perf: one break query per parameter per station, and for each break beside the foot (the
    // nearest on either side, so at most four) up to two enclosures and a jet.
    fn on_break(&self, uv: Point2) -> Result<Point2, GeodesicOffsetError> {
        let d = self.derivs(uv, (0.0, 0.0))?;
        let mut near = Vec::new();
        for (axis, x, speed) in [
            (ParamAxis::U, uv.x, d.su.length()),
            (ParamAxis::V, uv.y, d.sv.length()),
        ] {
            let reach = self.settle / speed;
            if !reach.is_finite() {
                continue;
            }
            let breaks = breaks_of(self.surface, axis, x - reach, x + reach)
                .ok_or(GeodesicOffsetError::Winds)?;
            // one behind another is farther along the surface too
            let below = breaks.iter().rfind(|&&at| at <= x);
            let above = breaks.iter().find(|&&at| at > x);
            near.extend(
                (below.into_iter().chain(above)).map(|&at| ((at - x).abs() * speed, axis, at)),
            );
        }
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (mut u, mut v) = (None, None);
        for (_, axis, at) in near {
            let (to_u, to_v) = match axis {
                ParamAxis::U if u.is_none() => (Some(at), v),
                ParamAxis::V if v.is_none() => (u, Some(at)),
                _ => continue,
            };
            let to = Point2::new(to_u.unwrap_or(uv.x), to_v.unwrap_or(uv.y));
            if to == uv || (self.runs_to(uv, to) && self.leaves_from(to)) {
                (u, v) = (to_u, to_v);
            }
        }
        Ok(Point2::new(u.unwrap_or(uv.x), v.unwrap_or(uv.y)))
    }

    /// Whether the surface has a normal at `uv` and a parameter direction for each tangent there,
    /// as a geodesic's start needs.
    fn leaves_from(&self, uv: Point2) -> bool {
        self.derivs(uv, (0.0, 0.0))
            .is_ok_and(|d| d.det().is_ok() && d.su.cross(d.sv).normalized().is_some())
    }

    /// The foot of `p` in the box. One past a side of the box is the side's own point where that lies
    /// within the settling distance of it: the feet of a curve that is a face's own edge lie a rounding to
    /// either side of the box's side, as those along a joint do ([`Shoot::on_break`]).
    ///
    /// # Errors
    ///
    /// [`GeodesicOffsetError::NoFoot`] farther out.
    // perf: one point more, only for a foot outside the box.
    fn foot(&mut self, p: Point3) -> Result<Point2, GeodesicOffsetError> {
        let found = (self.surface).invert(p, None, Some(self.domain), self.budget, self.stop)?;
        match found {
            Inversion::Inside(f) => Ok(f.at),
            Inversion::Outside(f) => {
                let (u, v) = (self.domain.x_interval(), self.domain.y_interval());
                let side = self.domain.clamp_point(Point2::new(
                    u.clamp_periodic_value(f.at.x, self.periods.0, 0.0),
                    v.clamp_periodic_value(f.at.y, self.periods.1, 0.0),
                ));
                let past = (self.surface.point(side) - self.surface.point(f.at)).length();
                (past <= self.settle)
                    .then_some(side)
                    .ok_or(GeodesicOffsetError::NoFoot)
            }
        }
    }

    /// The state of a geodesic leaving `from` along `direction` (taken into the tangent plane
    /// there), its foot's point and that unit direction.
    fn leaving_point(
        &mut self,
        from: Point3,
        direction: Vec3,
    ) -> Result<([f64; 4], Point3, Vec3), GeodesicOffsetError> {
        let uv = self.foot(from)?;
        let uv = self.on_break(uv)?;
        let d = self.derivs(uv, (0.0, 0.0))?;
        let n: Vec3 =
            d.su.cross(d.sv)
                .normalized()
                .ok_or(GeodesicOffsetError::Singular)?
                .into();
        let along: Vec3 = (direction - n * direction.dot(n))
            .normalized()
            .ok_or(GeodesicOffsetError::NoTangent)?
            .into();
        Ok((self.leaving_along(uv, &d, along)?, d.p, along))
    }

    /// The state of a geodesic leaving `uv` along the unit tangent `w`, `d` the derivatives read
    /// there on one side: its parameter direction on the piece it runs into, whose first
    /// derivatives differ from the other's at a joint only tangent (a strip run on by an arc at
    /// another speed).
    fn leaving_along(
        &self,
        uv: Point2,
        d: &Derivs,
        w: Vec3,
    ) -> Result<[f64; 4], GeodesicOffsetError> {
        let along = Self::parameter_direction(d, w)?;
        let ahead = self.derivs(uv, along)?;
        let (a, b) = if ahead.su == d.su && ahead.sv == d.sv {
            along
        } else {
            Self::parameter_direction(&ahead, w)?
        };
        Ok([uv.x, uv.y, a, b])
    }

    /// State `s` on a break, its parameter direction read again on the piece it runs into: the
    /// geodesic keeps its direction in space across the joint, and its parameters' rates change
    /// with the surface's speed where the joint is only tangent. The state itself where the
    /// first derivatives are the same on both sides.
    // perf: two surface jets per break crossed.
    fn on_next_piece(&self, s: [f64; 4]) -> Result<[f64; 4], GeodesicOffsetError> {
        let [u, v, a, b] = s;
        let Some(at) = self.inside(Point2::new(u, v)) else {
            return Ok(s);
        };
        let behind = self.derivs(at, (-a, -b))?;
        let ahead = self.derivs(at, (a, b))?;
        if behind.su == ahead.su && behind.sv == ahead.sv {
            return Ok(s);
        }
        let (a, b) = Self::parameter_direction(&ahead, behind.su * a + behind.sv * b)?;
        Ok([u, v, a, b])
    }

    /// The end of the geodesic of length `distance` leaving the curve at its parameter `t`,
    /// square to its piece on the side `approach` of `t`, to the side asked, and the curve's unit tangent in the surface carried
    /// along the geodesic to that end (the offset's own direction there, in the tangent plane
    /// at the end). The tangent leaves as `w x n` to the left (`-(w x n)` to the right) of the
    /// geodesic's direction `w`; carried along a geodesic it keeps that angle to the
    /// geodesic's direction, so at the end it is the same expression in the end's `w` and `n`
    /// (the pin's `Shoot::end_at`).
    fn end_at(
        &mut self,
        t: f64,
        approach: Approach,
    ) -> Result<(Point3, Vec3), GeodesicOffsetError> {
        let (foot, d, w) = self.square_at(t, approach)?;
        self.end_from(foot, &d, w)
    }

    /// Where the geodesic square to the curve at its parameter `t` leaves it, to the side asked:
    /// the foot, the derivatives there and the unit direction in the tangent plane. At a corner of
    /// the curve the direction is that of the piece on the side `approach`.
    fn square_at(
        &mut self,
        t: f64,
        approach: Approach,
    ) -> Result<(Point2, Derivs, Vec3), GeodesicOffsetError> {
        let curve = self.curve.ok_or(GeodesicOffsetError::NoTangent)?;
        let c = curve.jet::<1>(t, approach);
        let (p, [tangent]) = (c.point, c.d);
        let foot = self.foot(p)?;
        let foot = self.on_break(foot)?;
        let d = self.derivs(foot, (0.0, 0.0))?;
        let n: Vec3 =
            d.su.cross(d.sv)
                .normalized()
                .ok_or(GeodesicOffsetError::Singular)?
                .into();
        let across: Vec3 = n
            .cross(tangent - n * tangent.dot(n))
            .normalized()
            .ok_or(GeodesicOffsetError::NoTangent)?
            .into();
        let w = match self.side {
            Side::Left => across,
            Side::Right => -across,
        };
        Ok((foot, d, w))
    }

    /// [`Shoot::end_at`] for the geodesic leaving `foot` along `w` ([`Shoot::square_at`]).
    fn end_from(
        &mut self,
        foot: Point2,
        d: &Derivs,
        w: Vec3,
    ) -> Result<(Point3, Vec3), GeodesicOffsetError> {
        let start = self.leaving_along(foot, d, w)?;
        let mut steps = FIRST_STEPS;
        let (first, _) = self.integrate(start, steps)?;
        let mut last = self.derivs(first, (0.0, 0.0))?.p;
        while steps < MAX_STEPS {
            steps *= 2;
            let (end, (a, b)) = self.integrate(start, steps)?;
            // read on the pieces the geodesic arrives from
            let d = self.derivs(end, (-a, -b))?;
            let next = d.p;
            if next.distance(last) <= self.settle {
                if !self.may_end(end) {
                    return Err(GeodesicOffsetError::LeavesSurface);
                }
                let n: Vec3 =
                    d.su.cross(d.sv)
                        .normalized()
                        .ok_or(GeodesicOffsetError::Singular)?
                        .into();
                let w = d.su * a + d.sv * b;
                let carried: Vec3 = match self.side {
                    Side::Left => w.cross(n),
                    Side::Right => n.cross(w),
                }
                .normalized()
                .ok_or(GeodesicOffsetError::Singular)?
                .into();
                return Ok((next, carried));
            }
            last = next;
        }
        Err(GeodesicOffsetError::NotSettled)
    }
}

#[cfg(test)]
#[path = "geodesic_offset_tests.rs"]
mod tests;
