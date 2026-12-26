// Written for solidcorex. Apache-2.0.
//! Where a curve leaves the tolerance of a cone or a torus, or comes within it, between two events
//! (PF7175, PF7294).
//!
//! The roots and turns of the equation `F` ([`Target::equation`]) part the curve into stretches
//! where `F` is monotone. On a plane, cylinder or sphere `F` depends on the distance alone, so
//! the distance is monotone there too. On the others it is the distance times a factor that
//! changes with the place (on a cone twice the radius, near enough), so the distance has turns
//! of its own. A curve can go more than `tol` out between two events that are both within it (a
//! parabola that touches a cone, rises `1.05 tol` off it and crosses it again has a root, a turn
//! at `0.94 tol` and a root, t2 1222sF), and can come within `tol` between two that are not (a
//! curve at `1.05 tol` at its ends and `0.95 tol` in the middle, moving away from the axis
//! all the while, has neither root nor turn, t2 1222xE).
//!
//! How a stretch is read is chosen by the pair, before any of it is:
//!
//! - a line against a cone, whose distance has one turn, by that place ([`line`]);
//! - a circle square to the axis or in a plane through it, by the places where its distance
//!   turns ([`circle`]). These run at `tol` by construction, where no bound can tell a tie. On a
//!   torus the side of the wall at those places tells every crossing too ([`Turns::settle`]);
//! - any other by cells.
//!
//! **Cells.** The places within `tol` of the surface are those between its two parallels `tol` to
//! either side, which are cones and tori again: signs of polynomials in the curve's own
//! coordinates ([`Strip::side`]). A cell's coordinates are taken to Bernstein form over the cell,
//! each with a bound of its error, so coefficients of one sign prove the whole cell; and as the
//! curve and the parallel are taken together, not each by its box, a cell is settled as soon as it
//! is short against what is left of `tol`. Between two near events cells are halved until each is
//! proved near or a middle is farther: a far event, which parts the run there. Beside a far one they
//! are halved until each is proved near, proved far, or proved to pass from one to the other at most
//! once: a near stretch that holds no event is a turn, at its nearest place. A stretch with a far
//! end is read only where the curve may turn back towards the surface: a crossing at any but a
//! grazing angle is told by its slope ([`Bends::moves_off`]).
//!
//! *Near* is always proved, *far* found or proved. A stretch that is not settled within the cells
//! allowed, or whose cell has no middle, is [`SurfaceError::Undecided`] at that cell: never taken
//! as near, nor as having no approach.
//!
//! What is proved is a distance against `tol` itself: every error is in the polynomials' own
//! bounds, each a rounding of a coordinate in the surface's axes, and none is added to `tol`.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_nurbs::Approach;

mod circle;
mod line;

use self::circle::Turns;
use super::{Event, Kind, Map, Path, Shape, Target};
use crate::common::Axes;
use crate::error::SurfaceError;
use crate::nurbs_invert::up;

/// Cells one stretch is read in before it is left undecided. A cell is settled once its length
/// squared, times the curve's bend against the surface, is under what is left of `tol`, so a
/// stretch takes a few, and one that runs into an apex a few tens.
const MAX_CELLS: u32 = 4096;

/// A piece of the curve in the surface's axes: `X, Y, Z` over a weight `H`, each with a bound of
/// its coefficients' error.
pub(super) struct Strip {
    pub(super) forms: [Bounded; 4],
    pub(super) map: Map,
    /// Whether the piece is already proved within `tol` of the surface.
    pub(super) near: bool,
}

/// How far a curve can go: what bounds its distance between two events by theirs.
#[derive(Clone, Copy, Debug)]
pub(super) struct Pace {
    /// No less than the curve's speed anywhere.
    pub(super) speed: f64,
    /// No less than the rounding of an event's distance.
    pub(super) rounding: f64,
}

impl Pace {
    /// A bound of the curve's distance, between `a` and `b` at `to`, from a surface whose
    /// distance changes no faster than the place does: no place between them is off by more than
    /// half the way and the mean of the two ends' distances.
    fn farthest(self, a: &Event, b: &Event, to: f64) -> f64 {
        // `to` may be a whole turn on from `b.t`, rounded once.
        let long = (to - a.t) + 4.0 * f64::EPSILON * (a.t.abs() + to.abs());
        let ends = a.distance + b.distance;
        up((0.5 * (ends + self.speed * long) + self.rounding) * (1.0 + 16.0 * f64::EPSILON))
    }
}

/// How a curve moves over a part of it: no less than its places' distance from the origin of the
/// surface's axes, its speed, its acceleration, and the rounding of a place's distance.
#[derive(Clone, Copy, Debug)]
pub(super) struct Bends {
    pub(super) place: f64,
    pub(super) speed: f64,
    pub(super) turn: f64,
    pub(super) rounding: f64,
}

impl Bends {
    /// Whether the curve, leaving `from` in the direction `|F|` grows (`up` in `t`), is shown not
    /// to turn back towards the surface within `d` of it: no approach begins past `from`, and a
    /// curve within `d` there leaves it once.
    ///
    /// `|F|` is the distance `D` times a factor `N`. Within `d` of the surface `|F| <= d l`, `l`
    /// no less than `|grad F|` there; and where `D` is `d` and falls, `|F|' <= d v`, `v` no less
    /// than `|N'|`. With `b` no less than `|F''|`, `|F|'` stays above `d v` until `|F|` has grown
    /// by `(|F|'^2 - (d v)^2) / 2 b`; if that takes it past `d l` it is past for good, as `|F|` is
    /// monotone between events. Asked with twice `d l`, for the rounding.
    fn moves_off(&self, c: &Curve, target: &Target, from: f64, up: bool, d: f64) -> bool {
        let (p, s) = (self.place + d, self.speed);
        // `|F| <= d l`, `|F''| <= h s^2 + l a`, `|N'| <= v`.
        let (l, h, v) = match target.shape {
            Shape::Plane | Shape::Cylinder { .. } | Shape::Sphere { .. } => return true,
            // `N = (rho + W) sqrt(1 + k^2)`. By the apex, off its nappe, `|F|' <= h d s`.
            Shape::Cone { r, k, .. } => {
                let h = 2.0 * (1.0 + k * k);
                (h * p + 2.0 * (k * r).abs(), h, h * s)
            }
            // `N = (T + small) (T'^2 - small^2)`, `T` and `T'` the distances from the tube's
            // near and far centres.
            Shape::Torus { big, small } => {
                let sum = p * p + big * big + small * small;
                let l = (4.0 * sum + 8.0 * big * big) * p;
                let h = 4.0 * sum + 8.0 * (p * p + big * big);
                let q = p + big + small;
                (l, h, 3.0 * q * q * s)
            }
            // The distance to first order: `N` is `|grad F|` or `2 r`.
            Shape::Hyperboloid { r, c, .. } => {
                let h = 2.0 * (1.0 + c * c);
                (h * p + 2.0 * r, h, h * s)
            }
            Shape::Oblique { r, a, b, .. } => {
                let h = 2.0 * (1.0 + a * a + b * b);
                (h * p + 2.0 * r, h, h * s)
            }
        };
        let side = if up { Approach::Above } else { Approach::Below };
        let j = c.jet::<1>(from, side);
        let ax = &target.axes;
        let (f, g) = target.implicit(super::tuple(ax.local(j.point)));
        let along = j.d.first().copied().unwrap_or_default();
        let slope = g[0] * along.dot(ax.x) + g[1] * along.dot(ax.y) + g[2] * along.dot(ax.z);
        let least = d * v;
        // Whichever way `F` goes from `from`, `|F|` grows.
        let grown = if slope.abs() > least {
            (slope.abs() - least) * (slope.abs() + least) / (2.0 * (h * s * s + l * self.turn))
        } else {
            0.0
        };
        f.abs() + grown > 2.0 * d * l
    }
}

/// What [`part_strays`] needs of the curve beside its pieces, each asked only where a stretch does.
pub(super) struct Motion<'a> {
    /// The curve's extent: a caller may leave out an end's event.
    pub(super) over: [f64; 2],
    /// `None` where the curve's speed is not known.
    pub(super) pace: &'a dyn Fn() -> Option<Pace>,
    /// Over a part of the curve that holds the stretch from this parameter to the next event.
    pub(super) bends: &'a dyn Fn(f64) -> Option<Bends>,
}

/// Adds a far event wherever `c` leaves `tol` between two neighbouring near events, and a turn at
/// the nearest place wherever it comes within `tol` beside a far one and goes again (`events`
/// are in order; `period` is a closed curve's, whose last and first are neighbours too). A turn
/// beside it at which `|F|` is largest, not least, no longer stands for a touch: the curve
/// comes back from the far place past it.
///
/// `strips` gives the curve's pieces in order, asked once and only where a stretch needs them;
/// `motion` is its own.
///
/// Not to be asked on a plane, cylinder or sphere, where `F` tells the distance.
///
/// perf: against the code before stretches with a far end were read, per call. A line against a cone
/// is told by one place ([`line`]) and reads no cell: no more, and a third where it lies on the cone. A
/// stretch too short to leave `tol` at its pace (an end beside its root), or that leaves the surface
/// at more than a grazing angle, is read from its ends alone: a line across a torus 12 % more, 14 % where
/// an end is known to be apart from it, as the stretch beside that end is read too. A
/// ball's seam a hair past a cone's wall is parted where it passes the axis ([`Turns::over_axis`]): 8 %
/// more. A circle told by its side of a torus's wall ([`Turns::settle`]): 5 to 11 % more, and 50 %
/// (167 k to 251 k instructions) where both crossings are found by halving, the equation's being lost.
/// A line along the axis of a horn torus, which touches it at the pole: 1.59 M instructions, 5.8 times
/// the 275 k before such stretches were read; one that leans through the pole, 822 k for 144 k.
///
/// # Errors
///
/// [`SurfaceError::Undecided`] where a stretch is neither proved near nor found to leave, or where
/// it comes to `tol` and is not told to pass it;
/// [`SurfaceError::Stopped`] and [`SurfaceError::Exhausted`].
#[expect(clippy::too_many_arguments, reason = "the caller's arguments, taken")]
pub(super) fn part_strays(
    c: &Curve,
    target: &Target,
    events: &mut Vec<Event>,
    period: Option<f64>,
    motion: &Motion<'_>,
    strips: impl FnOnce() -> Result<Vec<Strip>, SurfaceError>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SurfaceError> {
    if matches!(target.shape, Shape::Torus { .. }) {
        // A torus's equation is a difference of fourth powers: of radii 1e6 and 0.01 it is 4e8 in the
        // middle of the tube, and rounds by as much, so its roots stand up to 3e-3 off the wall.
        // Such a place is no contact. The distance rounds by the place's own size alone, and the
        // stretches beside it are read by cells, which find the wall where it is.
        for e in events
            .iter_mut()
            .filter(|e| e.kind == Kind::Root && e.distance > tol)
        {
            (e.kind, e.near) = (Kind::Probe, false);
        }
    }
    if let (Some(first), Some(last)) = (events.first(), events.last())
        && let Some(lowest) = line::lowest(c, target, [first.t, last.t], tol)
    {
        return lowest.map_or(Ok(()), |x| x.place(c, target, events, tol));
    }
    let pace = (motion.pace)();
    let rounding = pace.map_or(f64::INFINITY, |p| p.rounding);
    // Where the parameter rounds by more than the tolerance is long, its turns cannot be placed: such
    // a circle is read by its cells, and what they find by the parameter given.
    let turns = Turns::of(c, target, tol)
        .filter(|turns| turns.about_axis() || turns.blur(motion.over) < tol);
    let mut settled = false;
    if let Some(turns) = &turns {
        if turns.about_axis() {
            // One number for all of it, so it is near wherever its first event reads it so.
            let near = events.first().is_some_and(|e| e.near);
            for e in events {
                e.near = near;
            }
            return Ok(());
        }
        turns.place(c, target, events, motion.over, rounding, tol)?;
        let closed = period.is_some();
        settled = turns.settle(c, target, events, motion.over, closed, rounding, tol)?;
    }
    // Where a place's distance rounds by the tolerance the equation of a torus may have lost any turn.
    let lost =
        matches!(target.shape, Shape::Torus { .. }) && pace.is_some_and(|p| p.rounding >= tol);
    let n = events.len();
    let mut found = Vec::new();
    let mut passed = Vec::new();
    let mut ask = Some(strips);
    let mut strips = Vec::new();
    for i in 0..n {
        let wraps = i + 1 == n;
        let j = if wraps { 0 } else { i + 1 };
        let (Some(&a), Some(&b)) = (events.get(i), events.get(j)) else {
            continue;
        };
        let to = match (wraps, period) {
            (false, _) => b.t,
            (true, Some(p)) => b.t + p,
            (true, None) => continue,
        };
        if a.t >= to {
            continue;
        }
        let home = |t: f64| match (period, events.first()) {
            (Some(p), Some(first)) if t >= first.t + p => (t - p).max(first.t),
            _ => t,
        };
        // A circle that passes the axis goes away from the surface up to it, and back past it.
        let ridge = || turns.as_ref().filter(|q| q.over_axis(target, [a.t, to]));
        if !(a.near && b.near) {
            if settled {
                continue;
            }
            // Two far ends on two sides have the surface between them, whatever the equation's
            // roots say; a cone's axis is inside it.
            let inside = |e: &Event| target.inside(target.axes.local(c.point(e.t)));
            // (Nor is a side known within the rounding.)
            let sided = !lost || (a.distance > rounding && b.distance > rounding);
            if a.near || b.near || (sided && inside(&a) == inside(&b)) {
                if turns
                    .as_ref()
                    .is_some_and(|q| q.steady(c, target, [a.t, to]))
                    || (ridge().is_some() && [&a, &b].into_iter().all(|e| e.near || inside(e)))
                {
                    // (To the roundings by which the circle is off the one its turns are told for.)
                    continue;
                }
                if !lost && leaves(c, target, [&a, &b], motion, tol) {
                    continue;
                }
            }
            if let Some(ask) = ask.take() {
                strips = ask()?;
            }
            for (t, kind) in approaches(c, target, &strips, [&a, &b], to, tol, budget, stop)? {
                found.push(approach(c, target, (home(t), kind), tol)?);
            }
            continue;
        }
        if turns
            .as_ref()
            .is_some_and(|q| q.falls(c, target, [&a, &b], to, tol, rounding))
        {
            continue;
        }
        // (The other two are read by their gradient, to first order: no such bound.)
        let measured = matches!(target.shape, Shape::Cone { .. } | Shape::Torus { .. });
        if measured && pace.is_some_and(|p| p.farthest(&a, &b, to) <= tol) {
            continue;
        }
        let ridge = ridge()
            .and_then(|q| q.axis_place([a.t, to]))
            .filter(|&t| target.distance(target.axes.local(c.point(t))) > tol);
        let t = if let Some(t) = ridge {
            t
        } else {
            if let Some(ask) = ask.take() {
                strips = ask()?;
            }
            let Some(t) = stray(c, target, &strips, [a.t, to], tol, budget, stop)? else {
                continue;
            };
            t
        };
        let size = target.size_at(c, t);
        // The neighbour on the turn's other side.
        let beyond = |k: usize, up: bool| {
            let k = match (up, period) {
                (true, Some(_)) => (k + 1) % n,
                (true, None) => k + 1,
                (false, Some(_)) => (k + n - 1) % n,
                (false, None) => k.checked_sub(1)?,
            };
            events.get(k).map(|e| e.near)
        };
        for (k, e, up) in [(i, a, false), (j, b, true)] {
            if e.kind == Kind::Turn && beyond(k, up) == Some(true) && target.size_at(c, e.t) >= size
            {
                passed.push(k);
            }
        }
        let far = Event {
            near: false,
            ..Event::new(c, target, t, Kind::Probe, tol)
        };
        // It may come back, and go, on either side of the far place.
        let sides = [(&a, &far, t), (&far, &b, to)];
        for (from, last, to) in sides.into_iter().filter(|_| ridge.is_none()) {
            for (t, kind) in approaches(c, target, &strips, [from, last], to, tol, budget, stop)? {
                found.push(approach(c, target, (home(t), kind), tol)?);
            }
        }
        found.push(Event { t: home(t), ..far });
    }
    if !found.is_empty() {
        for k in passed {
            if let Some(e) = events.get_mut(k) {
                e.kind = Kind::Probe;
            }
        }
        events.extend(found);
        events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
    }
    if matches!(target.shape, Shape::Torus { .. }) && pace.is_some() {
        meet(c, target, events, period, rounding, tol)?;
    }
    Ok(())
}

/// Gives every run of near events its contact, where the equation of a torus has lost it: a run that holds
/// a probe alone is near the wall all the same. Between two places on two sides it crosses the wall; beside
/// far places on one side it touches it at its nearest. A run that holds an end known to be apart from the
/// surface (an open curve's first or last event, a probe) is asked for a crossing alone, from that end.
///
/// # Errors
///
/// [`SurfaceError::Undecided`] where the contact is not placed within the tolerance, or the end apart is
/// within a rounding of the wall that is no smaller than the tolerance.
fn meet(
    c: &Curve,
    target: &Target,
    events: &mut Vec<Event>,
    period: Option<f64>,
    rounding: f64,
    tol: f64,
) -> Result<(), SurfaceError> {
    let n = events.len();
    let contact = |e: &Event| e.kind != Kind::Probe;
    if period.is_some() && events.iter().all(|e| e.near) {
        return Ok(());
    }
    let mut found = Vec::new();
    let mut next = 0;
    for run in events.split(|e| !e.near) {
        let i = next;
        let j = i + run.len();
        next = j + 1;
        let Some(at) = run.first().filter(|_| !run.iter().any(contact)) else {
            continue;
        };
        // The places beside the run; an open curve's own end where it runs to it.
        let (a, b, apart) = if let Some(p) = period {
            let near = |e: &&Event| e.near;
            if (i == 0 && events.iter().rev().take_while(near).any(contact))
                || (j == n && events.iter().take_while(near).any(contact))
            {
                continue;
            }
            let turned = |e: &Event, by: f64| Event { t: e.t + by, ..*e };
            let before = match i.checked_sub(1) {
                Some(k) => events.get(k).copied(),
                None => (events.iter().rfind(|e| !e.near)).map(|e| turned(e, -p)),
            };
            let after = match events.get(j) {
                Some(e) => Some(*e),
                None => (events.iter().find(|e| !e.near)).map(|e| turned(e, p)),
            };
            (before, after, false)
        } else {
            let (a, b) = (events.get(i.saturating_sub(1)), events.get(j.min(n - 1)));
            (a.copied(), b.copied(), i == 0 || j == n)
        };
        let (Some(a), Some(b)) = (a, b) else {
            continue;
        };
        if a.distance <= rounding || b.distance <= rounding {
            if rounding >= tol {
                return Err(SurfaceError::Undecided { t: at.t });
            }
            continue;
        }
        let first = events.first().map_or(a.t, |e| e.t);
        let home = |t: f64| match period {
            Some(p) if t < first => t + p,
            Some(p) if t >= first + p => (t - p).max(first),
            _ => t,
        };
        let inside = |t: f64| target.inside(target.axes.local(c.point(t)));
        if inside(a.t) != inside(b.t) {
            let side = |t: f64| if inside(t) { -1.0 } else { 1.0 };
            let places = circle::halve(&side, [a.t, b.t], !inside(a.t)).map(home);
            found.push(crossing(c, target, places, rounding, tol)?);
        } else if !apart {
            let t = home(nearest(c, target, [a.t, b.t], at.t));
            found.push(approach(c, target, (t, Kind::Turn), tol)?);
        }
    }
    if !found.is_empty() {
        events.extend(found);
        events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
    }
    Ok(())
}

/// The root at the first of two neighbouring parameters whose place is shown within `tol` of the surface,
/// its distance's rounding added: the curve passes the surface between them, but the parameter itself
/// is rounded, and far from nothing two neighbours stand farther apart than `tol`.
///
/// # Errors
///
/// [`SurfaceError::Undecided`] where neither is.
fn crossing(
    c: &Curve,
    target: &Target,
    places: [f64; 2],
    rounding: f64,
    tol: f64,
) -> Result<Event, SurfaceError> {
    (places.into_iter())
        .map(|t| Event::new(c, target, t, Kind::Root, tol))
        .find(|e| e.distance + rounding <= tol)
        .ok_or(SurfaceError::Undecided { t: places[0] })
}

/// Whether `c` between two events, one far at least, is shown by its slope at the one nearer the
/// surface to come no nearer than there, or to leave `tol` for good ([`Bends::moves_off`]).
fn leaves(c: &Curve, target: &Target, [a, b]: [&Event; 2], motion: &Motion<'_>, tol: f64) -> bool {
    let Some(bends) = (motion.bends)(a.t) else {
        return false;
    };
    let up = target.size_at(c, a.t) <= target.size_at(c, b.t);
    let from = if up { a.t } else { b.t };
    bends.moves_off(c, target, from, up, tol + bends.rounding)
}

/// An approach at `t`, near by its cell's proof, as an event. The proof is of the curve; the place given is
/// that of the parameter, rounded and brought home, and is asked for itself.
///
/// # Errors
///
/// [`SurfaceError::Undecided`] where that place is beyond `tol`.
fn approach(
    c: &Curve,
    target: &Target,
    (t, kind): (f64, Kind),
    tol: f64,
) -> Result<Event, SurfaceError> {
    let e = Event::new(c, target, t, kind, tol);
    if e.distance <= tol {
        Ok(e)
    } else {
        Err(SurfaceError::Undecided { t })
    }
}

/// The nearest place of each near run of `c` between `a` and `b` at `to`, one of them far, that holds
/// neither: a turn, or a root where the far places beside it are one inside the surface and one
/// outside. (The equation's root there was misplaced by its rounding, and is dropped in
/// [`part_strays`]: a torus of a large radius.)
///
/// # Errors
///
/// As [`part_strays`].
#[expect(clippy::too_many_arguments, reason = "the caller's arguments, taken")]
fn approaches(
    c: &Curve,
    target: &Target,
    strips: &[Strip],
    ends: [&Event; 2],
    to: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(f64, Kind)>, SurfaceError> {
    let runs = sides(target, strips, ends, to, tol, budget, stop)?;
    let last = runs.len().saturating_sub(1);
    let mut out = Vec::new();
    for (at, run) in runs.iter().enumerate() {
        // One that holds a near end is that event's run.
        if !run.near || (at == 0 && ends[0].near) || (at == last && ends[1].near) {
            continue;
        }
        let lo = at.checked_sub(1).and_then(|k| runs.get(k));
        let lo = lo.map_or(run.over[0], |far| far.over[1]);
        let hi = runs.get(at + 1).map_or(run.over[1], |far| far.over[0]);
        let inside = |t: f64| target.inside(target.axes.local(c.point(t)));
        let kind = if inside(lo) == inside(hi) {
            Kind::Turn
        } else {
            Kind::Root
        };
        // (Within the part proved near.)
        let t = nearest(c, target, [lo, hi], run.over[0]);
        out.push((t.clamp(run.over[0], run.over[1]), kind));
    }
    Ok(out)
}

/// A place between `ends`, two near events with none between, where `c` is farther than `tol`
/// from the surface; `None` where all of it is proved within.
///
/// # Errors
///
/// As [`part_strays`].
fn stray(
    c: &Curve,
    target: &Target,
    strips: &[Strip],
    ends: [f64; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, SurfaceError> {
    let mut read = 0u32;
    let Some(parts) = cover(strips, ends) else {
        return Err(SurfaceError::Undecided {
            t: 0.5 * (ends[0] + ends[1]),
        });
    };
    for (strip, turns, over) in parts {
        if strip.near {
            continue;
        }
        let map = strip.map;
        let units = strip.units();
        let mut cells = vec![over];
        while let Some([a, b]) = cells.pop() {
            let m = 0.5 * (a + b);
            let t = (turns + map.t(m)).clamp(ends[0], ends[1]);
            read += 1;
            if read > MAX_CELLS {
                return Err(SurfaceError::Undecided { t });
            }
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(units).map_err(SurfaceError::Exhausted)?;
            if strip.side(target, [a, b], tol)? == Side::Near {
                continue;
            }
            let inside = a < m && m < b && ends[0] < t && t < ends[1];
            if inside && target.distance(target.axes.local(c.point(t))) > tol {
                return Ok(Some(t));
            }
            if !(a < m && m < b) {
                return Err(SurfaceError::Undecided { t });
            }
            cells.push([m, b]);
            cells.push([a, m]);
        }
    }
    Ok(None)
}

/// A part of a stretch whose places are all near, or all far: from the first to the last place
/// known to be so.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Run {
    near: bool,
    over: [f64; 2],
}

/// Runs as they are read, in order.
#[derive(Default)]
struct Runs {
    all: Vec<Run>,
    /// A place since the last run that is near or far, not told which, the curve going steadily
    /// from the one side of it to the other.
    untold: Option<f64>,
}

impl Runs {
    /// The next part. A place not told before it is where the curve passes from near to far or
    /// back; where it does not pass, the curve only comes to `tol` there, and whether past it is
    /// not known.
    fn add(&mut self, near: bool, over: [f64; 2]) -> Result<(), SurfaceError> {
        let untold = self.untold.take();
        match (self.all.last_mut(), untold) {
            (Some(last), Some(t)) if last.near == near => {
                return Err(SurfaceError::Undecided { t });
            }
            (None, Some(t)) => return Err(SurfaceError::Undecided { t }),
            (Some(last), None) if last.near == near => last.over[1] = over[1],
            _ => self.all.push(Run { near, over }),
        }
        Ok(())
    }
}

/// The runs of `c` between `a` and `b` at `to`, two events with none between, in order, near and far by
/// turns: each cell is proved near, far, or to pass from one to the other at most once.
///
/// # Errors
///
/// As [`part_strays`].
fn sides(
    target: &Target,
    strips: &[Strip],
    [a, b]: [&Event; 2],
    to: f64,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Run>, SurfaceError> {
    let ends = [a.t, to];
    let mut runs = Runs::default();
    // An event speaks for its own place, and for no other.
    let event = |t: f64| {
        if t == ends[0] {
            Some(a.near)
        } else {
            (t == ends[1]).then_some(b.near)
        }
    };
    let mut read = 0u32;
    let Some(parts) = cover(strips, ends) else {
        return Err(SurfaceError::Undecided {
            t: 0.5 * (ends[0] + ends[1]),
        });
    };
    for (strip, turns, over) in parts {
        let map = strip.map;
        let place = |u: f64| (turns + map.t(u)).clamp(ends[0], ends[1]);
        if strip.near {
            runs.add(true, over.map(place))?;
            continue;
        }
        let units = strip.units();
        let mut cells = vec![over];
        while let Some([a, b]) = cells.pop() {
            let m = 0.5 * (a + b);
            read += 1;
            if read > MAX_CELLS {
                return Err(SurfaceError::Undecided { t: place(m) });
            }
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(units).map_err(SurfaceError::Exhausted)?;
            let [from, to] = [place(a), place(b)];
            match strip.side(target, [a, b], tol)? {
                Side::Near => runs.add(true, [from, to])?,
                Side::Far => runs.add(false, [from, to])?,
                Side::Once(told) => {
                    for (t, told) in [from, to].into_iter().zip(told) {
                        match told.or_else(|| event(t)) {
                            Some(near) => runs.add(near, [t, t])?,
                            None => runs.untold = Some(t),
                        }
                    }
                }
                Side::Unclear => {
                    if !(a < m && m < b) {
                        return Err(SurfaceError::Undecided { t: place(m) });
                    }
                    cells.push([m, b]);
                    cells.push([a, m]);
                }
            }
        }
    }
    match runs.untold {
        Some(t) => Err(SurfaceError::Undecided { t }),
        None => Ok(runs.all),
    }
}

/// The place of least distance between `lo` and `hi`, about a near one `at`: by golden section,
/// to the rounding of the distance (which is flat there).
fn nearest(c: &Curve, target: &Target, [mut lo, mut hi]: [f64; 2], at: f64) -> f64 {
    const GOLD: f64 = 0.618_033_988_749_894_9;
    let far = |t: f64| target.distance(target.axes.local(c.point(t)));
    let mut best = (far(at), at);
    let (mut p, mut q) = (hi - GOLD * (hi - lo), lo + GOLD * (hi - lo));
    let (mut fp, mut fq) = (far(p), far(q));
    // Each step keeps `GOLD` of the bracket: 60 take it to `3e-13` of its length.
    for _ in 0..60 {
        if fp < best.0 {
            best = (fp, p);
        }
        if fq < best.0 {
            best = (fq, q);
        }
        if fp <= fq {
            (hi, q, fq) = (q, p, fp);
            p = hi - GOLD * (hi - lo);
            fp = far(p);
        } else {
            (lo, p, fp) = (p, q, fq);
            q = lo + GOLD * (hi - lo);
            fq = far(q);
        }
    }
    best.1
}

/// The parts of `strips` (in order along the curve) that cover `[a, b]`, in order: each with what to add to its `t` (whole
/// half turns, on a conic) and its part of `[0, 1]`, a little over so that no rounding of the
/// parameter leaves a gap; `None` where they do not reach from end to end.
fn cover<'a>(strips: &'a [Strip], [a, b]: [f64; 2]) -> Option<Vec<(&'a Strip, f64, [f64; 2])>> {
    let mut out = Vec::new();
    let mut add = |strip: &'a Strip, turns: f64, [lo, hi]: [f64; 2], [from, to]: [f64; 2]| {
        let map = strip.map;
        let wide = 16.0 * f64::EPSILON * lo.abs().max(hi.abs()) / (hi - lo);
        let u = |t: f64| map.u(t - turns);
        let (u0, u1) = (u(from) - wide, u(to) + wide);
        out.push((strip, turns, [u0.clamp(0.0, 1.0), u1.clamp(0.0, 1.0)]));
    };
    if let [
        Strip {
            map: Map::Half { .. },
            ..
        },
        _,
    ] = strips
    {
        // The halves meet a quarter turn from the frame's x axis, and repeat.
        let mut from = a;
        while from < b {
            let n = ((from + FRAC_PI_2) / PI + 4.0 * f64::EPSILON).floor();
            let hi = n * PI + FRAC_PI_2;
            let to = if hi > from { hi.min(b) } else { b };
            let odd = n.rem_euclid(2.0) == 1.0;
            if let Some(strip) = strips.get(usize::from(odd)) {
                let turns = if odd { (n - 1.0) * PI } else { n * PI };
                add(strip, turns, [hi - PI, hi], [from, to]);
            }
            from = to;
        }
        return Some(out);
    }
    let over = |strip: &Strip| match strip.map {
        Map::Segment { lo, hi } | Map::Hyper { lo, hi, .. } => [lo, hi],
        Map::Half { .. } => [f64::NAN; 2],
    };
    let mut reached = a;
    // Straight to the first that ends past `a`: a run over many spans asks for each stretch.
    let first = strips.partition_point(|strip| over(strip)[1] <= a);
    for strip in strips.iter().skip(first) {
        let [lo, hi] = over(strip);
        if lo >= b {
            break;
        }
        let (from, to) = (a.max(lo), b.min(hi));
        if from < to {
            if from > reached {
                return None;
            }
            add(strip, 0.0, [lo, hi], [from, to]);
            reached = to;
        }
    }
    (reached >= b).then_some(out)
}

fn defect<T, E>(r: Result<T, E>) -> Result<T, SurfaceError> {
    r.map_err(|_| SurfaceError::Defect {
        reason: "a curve's distance from a surface could not be built",
    })
}

/// `x f`, for a number enclosed by `x`.
fn times(f: &Bounded, x: Ivl) -> Bounded {
    let m = x.mid();
    let mut out = f.scale(m);
    let off = (x.hi - m).max(m - x.lo);
    out.err = up(out.err + off * (f.f.max_abs_coefficient() + f.err));
    out
}

fn square(f: &Bounded) -> Result<Bounded, SurfaceError> {
    defect(f.mul(f))
}

/// Where a cell stands against the tolerance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Side {
    /// Every place within it.
    Near,
    /// Every place beyond it.
    Far,
    /// It passes from one to the other once, or not at all: whether each end is near, where told.
    Once([Option<bool>; 2]),
    /// None of these is proved.
    Unclear,
}

/// A strip over one cell.
struct Cell {
    x: Bounded,
    y: Bounded,
    z: Bounded,
    h: Bounded,
    /// `X^2 + Y^2`.
    rad2: Bounded,
    /// The distance asked.
    tol: f64,
}

impl Strip {
    /// The pieces of a curve the analytic arms read, taken into the surface's axes first, each
    /// coordinate within [`Path::in_axes`]'s bound of the curve's, times the weight.
    pub(super) fn all(path: &Path, target: &Target) -> Result<Vec<Self>, SurfaceError> {
        let (path, errors) = path.in_axes(target);
        let there = Target {
            axes: Axes::new(&Frame::WORLD, Sense::Forward),
            shape: target.shape,
        };
        path.pieces(&there)
            .map(|piece| Self::of(&piece, errors))
            .collect()
    }

    fn of(piece: &super::Piece, errors: [f64; 3]) -> Result<Self, SurfaceError> {
        let form = |b: &super::Bern| {
            let c = b.coefficients().to_vec();
            defect(Bernstein2::new(b.n, 0, c)).map(|f| Bounded { f, err: 0.0 })
        };
        let mut forms = [
            form(&piece.x)?,
            form(&piece.y)?,
            form(&piece.z)?,
            form(&piece.h)?,
        ];
        let weight = forms[3].f.max_abs_coefficient();
        let [x, y, z, h] = &mut forms;
        for (f, err) in [x, y, z].into_iter().zip(errors) {
            f.err = up(err * weight.max(1.0));
        }
        if matches!(piece.map, Map::Hyper { .. }) {
            h.err = up(gamma(8) * weight);
        }
        Ok(Self {
            forms,
            map: piece.map,
            near: false,
        })
    }

    /// The budget one cell takes: one for a line or conic, more with the square of the degree,
    /// as the products do.
    fn units(&self) -> u64 {
        let order = self.forms[0].f.degrees().0 as u64 + 1;
        (order * order / 16).max(1)
    }

    /// The four forms over `[a, b]` of the strip's `[0, 1]`, each with its own error. `None`
    /// where the weight is not shown to be positive.
    fn over(&self, [a, b]: [f64; 2], tol: f64) -> Result<Option<Cell>, SurfaceError> {
        let part = |f: &Bounded| {
            let n = f.f.degrees().0;
            // Two de Casteljau splits.
            let add = 2.0 * gamma(2 * n + 4) * (f.f.max_abs_coefficient() + f.err);
            Bounded {
                f: f.f.restrict(a, b, 0.0, 1.0),
                err: up(f.err + add),
            }
        };
        let [x, y, z, h] = &self.forms;
        let (x, y, z, h) = (part(x), part(y), part(z), part(h));
        let least = h.f.min_coefficient() - h.err;
        if least.is_nan() || least <= 0.0 {
            return Ok(None);
        }
        let rad2 = defect(square(&x)?.add(&square(&y)?))?;
        Ok(Some(Cell {
            x,
            y,
            z,
            h,
            rad2,
            tol,
        }))
    }

    /// Where the strip over `[a, b]` is proved to stand against `tol`, from the surface.
    fn side(&self, target: &Target, ab: [f64; 2], tol: f64) -> Result<Side, SurfaceError> {
        let Some(cell) = self.over(ab, tol)? else {
            return Ok(Side::Unclear);
        };
        match target.shape {
            Shape::Plane | Shape::Cylinder { .. } | Shape::Sphere { .. } => Ok(Side::Unclear),
            Shape::Cone { r, k, .. } => cell.by_cone(r, k),
            Shape::Torus { big, small } => cell.by_torus(big, small),
            Shape::Hyperboloid { r, c, .. } => {
                let c2 = Ivl::from(c).square();
                let f = defect(cell.rad2.sub(&times(&square(&cell.z)?, c2)))?;
                let f = defect(f.sub(&times(&square(&cell.h)?, Ivl::from(r).square())))?;
                cell.by_gradient(&f, [&cell.x, &cell.y, &times(&cell.z, c2)], r)
            }
            Shape::Oblique { r, a, b, .. } => {
                let sx = defect(cell.x.add_scaled(&cell.z, -a))?;
                let sy = defect(cell.y.add_scaled(&cell.z, -b))?;
                let f = defect(square(&sx)?.add(&square(&sy)?))?;
                let f = defect(f.sub(&times(&square(&cell.h)?, Ivl::from(r).square())))?;
                let along = defect(sx.scale(a).add_scaled(&sy, b))?;
                cell.by_gradient(&f, [&sx, &sy, &along], r)
            }
        }
    }
}

/// Whether `f` is zero or more over its cell: every coefficient beyond its error.
fn holds(f: &Bounded) -> bool {
    sign(f) == Some(true)
}

/// The sign `f` keeps over its cell: `true` zero or more ([`holds`]), `false` proved less than
/// zero.
fn sign(f: &Bounded) -> Option<bool> {
    known(f.f.min_coefficient(), f.f.max_coefficient(), f.err)
}

/// [`sign`] at the cell's two ends: a form's first and last coefficients are its values there.
fn at_ends(f: &Bounded) -> [Option<bool>; 2] {
    let c = f.f.coefficients();
    [c.first(), c.last()].map(|x| x.and_then(|&x| known(x, x, f.err)))
}

fn known(least: f64, most: f64, err: f64) -> Option<bool> {
    if !err.is_finite() {
        None
    } else if least >= err {
        Some(true)
    } else if most < -err {
        Some(false)
    } else {
        None
    }
}

/// The side of a cell whose near places are those where each of `rooms` is zero or more.
fn settle(rooms: &[&Bounded]) -> Side {
    let mut open = None;
    for room in rooms {
        match sign(room) {
            Some(true) => {}
            Some(false) => return Side::Far,
            None if open.is_none() => open = Some(room),
            None => return Side::Unclear,
        }
    }
    let Some(room) = open else {
        return Side::Near;
    };
    match sign(&room.deriv_u()) {
        Some(_) => Side::once(at_ends(room)),
        None => Side::Unclear,
    }
}

impl Side {
    /// A cell that passes `tol` once at the most, its ends near or far as far as they are told:
    /// one with neither told says nothing.
    fn once(ends: [Option<bool>; 2]) -> Self {
        match ends {
            [None, None] => Self::Unclear,
            _ => Self::Once(ends),
        }
    }
}

impl Cell {
    /// Against `d` of the cone `rho = W`, `W = r + k z`. Where the foot is on the nappe
    /// (`W + k^2 rho >= 0`) the distance is `|rho - W|` by the cosine, so with `e = d / cos`
    /// near is `W - e <= rho <= W + e`; past the apex it is the distance from the apex. Each is a
    /// sign of a polynomial of `rho^2` and `W`, and one case must hold over the whole cell.
    /// (No nearer than the cone's whole line in its plane: `rho > W + e` is far in either.)
    fn by_cone(&self, r: f64, k: f64) -> Result<Side, SurfaceError> {
        let one = Ivl::from;
        let wall = defect(self.h.scale(r).add_scaled(&self.z, k))?;
        let lean = (one(1.0) + one(k).square()).sqrt();
        let e = times(&self.h, one(self.tol) * lean);
        let outer = defect(wall.add(&e))?;
        let wall2 = square(&wall)?;
        let k4 = one(k).square().square();
        let within = defect(square(&outer)?.sub(&self.rad2))?;
        let below = sign(&within);
        if below == Some(false) {
            // `rho > |W + e|`: so too where `W + e` changes sign, by the apex.
            return Ok(Side::Far);
        }
        match sign(&outer) {
            Some(false) => return Ok(Side::Far),
            Some(true) => {
                // A ruling that ends at the apex has `W = 0` there, to its rounding, so `W` may be
                // `-s` too: with `rho <= W + e` a foot off the nappe has `rho <= s / k^2`, and is
                // `s / |k|` or less along the axis from the apex, so within `d` of it for this `s`.
                let s = (one(self.tol) * one(k).square() / lean).lo.max(0.0);
                let from_apex = holds(&defect(wall.add(&times(&self.h, one(s))))?);
                if below == Some(true) && from_apex {
                    // perf: `rho^2 >= W^2 - W e / 2 - e^2 / 2`, which gives `rho >= W - e` for
                    // every `W >= 0` (past `W = e` the right side is `(W - e)^2` or more), so a
                    // curve on the cone runs up to the apex in a few cells, not down to `tol` by
                    // halves.
                    let half = defect(outer.mul(&e))?.scale(0.5);
                    let floor = defect(self.rad2.sub(&wall2))?;
                    if holds(&defect(floor.add(&half))?) {
                        return Ok(Side::Near);
                    }
                }
                if from_apex || holds(&defect(times(&self.rad2, k4).sub(&wall2))?) {
                    let inner = defect(wall.sub(&e))?;
                    if holds(&inner.scale(-1.0)) {
                        // `W <= e`: nothing is nearer the axis than allowed.
                        return Ok(settle(&[&within]));
                    }
                    let out = defect(self.rad2.sub(&square(&inner)?))?;
                    let read = if holds(&inner) || holds(&out) {
                        settle(&[&within, &out])
                    } else {
                        Side::Unclear
                    };
                    if read != Side::Unclear {
                        return Ok(read);
                    }
                    if below == Some(true) && from_apex && self.steep(&wall)? {
                        // `rho - W` runs one way, so it passes `-e` once.
                        let (over, off) = (at_ends(&inner), at_ends(&out));
                        let told = |over: Option<bool>, off: Option<bool>| match over {
                            Some(true) => off,
                            Some(false) => Some(true),
                            None => None,
                        };
                        return Ok(Side::once([told(over[0], off[0]), told(over[1], off[1])]));
                    }
                }
            }
            None => {}
        }
        if k == 0.0 {
            return Ok(Side::Unclear);
        }
        // By the apex, a point of the cone.
        let up = defect(self.z.add(&times(&self.h, one(r) / one(k))))?;
        let ball = square(&times(&self.h, one(self.tol)))?;
        let ball = defect(defect(ball.sub(&self.rad2))?.sub(&square(&up)?))?;
        if holds(&ball) {
            return Ok(Side::Near);
        }
        if !holds(&wall.scale(-1.0)) {
            return Ok(Side::Unclear);
        }
        if holds(&defect(wall2.sub(&times(&self.rad2, k4)))?) {
            return Ok(settle(&[&ball]));
        }
        // Past the apex and out along both, `rho` and `-W` growing, the curve goes away from the
        // wall's line and from the apex alike, wherever the foot is: a ruling run on past the
        // apex, whose foot stays at the apex, is off the nappe by nothing. So too the other way.
        let slope = |f: &Bounded, times: f64| {
            let fall = defect(f.mul(&self.h.deriv_u()))?;
            defect(defect(f.deriv_u().mul(&self.h))?.add_scaled(&fall, -times))
        };
        let (out, along) = (slope(&self.rad2, 2.0)?, slope(&wall, 1.0)?);
        let away = holds(&out) && holds(&along.scale(-1.0));
        let back = holds(&out.scale(-1.0)) && holds(&along);
        if !(away || back) {
            return Ok(Side::Unclear);
        }
        // An end is near by the apex; far from the wall's line, it is far.
        let ([n0, n1], [i0, i1], [o0, o1]) = (at_ends(&ball), at_ends(&within), at_ends(&outer));
        let told = |near: Option<bool>, inside: Option<bool>, outer: Option<bool>| match near {
            Some(true) => Some(true),
            _ if inside == Some(false) || outer == Some(false) => Some(false),
            _ => None,
        };
        Ok(Side::once([told(n0, i0, o0), told(n1, i1, o1)]))
    }

    /// Whether the wall `W` changes faster than the distance from the axis can, one way over the
    /// whole cell: a curve along the axis, or near enough. There `rho^2 - (W - e)^2` touches zero
    /// and has no sign, but `rho - W` has one slope.
    fn steep(&self, wall: &Bounded) -> Result<bool, SurfaceError> {
        let along = self.rate(wall)?;
        if sign(&along).is_none() {
            return Ok(false);
        }
        let out = defect(square(&self.rate(&self.x)?)?.add(&square(&self.rate(&self.y)?)?))?;
        Ok(sign(&defect(out.sub(&square(&along)?))?) == Some(false))
    }

    /// How fast `f / H` changes over the cell, times `H^2`.
    fn rate(&self, f: &Bounded) -> Result<Bounded, SurfaceError> {
        let fall = defect(f.mul(&self.h.deriv_u()))?;
        defect(defect(f.deriv_u().mul(&self.h))?.add_scaled(&fall, -1.0))
    }

    /// Whether the distance `D` from the circle of radius `big` in the middle of a torus's tube is
    /// shown to run one way over the whole cell: a curve along the axis, or near enough, on one side
    /// of the circle's plane.
    ///
    /// `D^2 = P^2 + big^2 - 2 big rho`, so `D` has the sign of `P P' - big rho'` for its slope, and
    /// `rho'` is no more than `sqrt(X'^2 + Y'^2)`, on the axis too, where `rho` has a corner.
    fn one_way(&self, big: f64) -> Result<bool, SurfaceError> {
        let (dx, dy, dz) = (
            self.rate(&self.x)?,
            self.rate(&self.y)?,
            self.rate(&self.z)?,
        );
        // Over `H^3`, as `P` is over `H`.
        let along = defect(defect(self.x.mul(&dx))?.add(&defect(self.y.mul(&dy))?))?;
        let along = defect(along.add(&defect(self.z.mul(&dz))?))?;
        let (lo, hi) = (along.f.min_coefficient(), along.f.max_coefficient());
        let least = Ivl::from(lo.max(-hi)) - Ivl::from(along.err);
        let most = |f: &Bounded| Ivl::from(f.f.max_abs_coefficient()) + Ivl::from(f.err);
        let across = (most(&dx).square() + most(&dy).square()).sqrt();
        Ok(least.lo > (Ivl::from(big) * most(&self.h) * across).hi)
    }

    /// Against `d` of the torus: between the tori of tube `s = small +- d`. With
    /// `S = rho^2 + z^2 + big^2 - s^2`, a place's distance from the tube's circle is at most
    /// `s` where `S <= 2 big rho`, at least `s` where `S >= 2 big rho`.
    ///
    /// The squares of the two differ by `A^2 + 4 big^2 (z^2 - s^2)`, `A = S - 2 big^2`, exactly.
    /// By that no term is larger than `(big s)^2` near the tube, where `S^2` is `4 big^4`: at
    /// `big = 1e6`, `small = 0.01` its rounding is `1e9`, and a tolerance of `1e-5` is `1e6`. Beside
    /// the axis of a tube that comes near it, it is the other way about: `S` and `rho` are next to
    /// nothing there, and `A^2` is `(2 big^2)^2`. So a cell is read by the terms that are smaller.
    fn by_torus(&self, big: f64, small: f64) -> Result<Side, SurfaceError> {
        let one = Ivl::from;
        let h2 = square(&self.h)?;
        let z2 = square(&self.z)?;
        let far2 = defect(self.rad2.add(&z2))?;
        let big2 = one(big).square();
        let most = |f: &Bounded| f.f.max_abs_coefficient();
        // `S` and `S^2 - (2 big rho)^2`.
        let past = |s: Ivl| {
            let s2 = s.square();
            let near = times(&h2, (one(big) - s) * (one(big) + s));
            let near = defect(far2.add(&near))?;
            let (sum, across) = (most(&near), 2.0 * big * most(&self.rad2).sqrt());
            if sum.max(across) < big * s.lo {
                let rho2 = times(&defect(self.rad2.mul(&h2))?, one(4.0) * big2);
                let gap = defect(square(&near)?.sub(&rho2))?;
                return Ok::<_, SurfaceError>((near, gap));
            }
            let a = defect(far2.sub(&times(&h2, big2 + s2)))?;
            let level = defect(z2.sub(&times(&h2, s2)))?;
            let gap = times(&defect(level.mul(&h2))?, one(4.0) * big2);
            let gap = defect(square(&a)?.add(&gap))?;
            Ok((defect(a.add(&times(&h2, one(2.0) * big2)))?, gap))
        };
        let (sum, over) = past(one(small) + one(self.tol))?;
        let within = over.scale(-1.0);
        // Nearer the tube's circle than `s` where `S` is less than nothing.
        let outer = !holds(&within) && !holds(&sum.scale(-1.0));
        if outer && holds(&sum) && sign(&within) == Some(false) {
            return Ok(Side::Far);
        }
        let inner = one(small) - one(self.tol);
        let out = if inner.hi <= 0.0 {
            None
        } else {
            let (sum, out) = past(inner)?;
            if sign(&sum) == Some(false) || sign(&out) == Some(false) {
                return Ok(Side::Far);
            }
            if !holds(&sum) {
                return Ok(Side::Unclear);
            }
            Some(out)
        };
        let read = match (outer, &out) {
            (false, None) => Side::Near,
            (false, Some(out)) => settle(&[out]),
            (true, _) if !holds(&sum) => Side::Unclear,
            (true, None) => settle(&[&within]),
            (true, Some(out)) => settle(&[&within, out]),
        };
        if read != Side::Unclear
            || !outer
            || !out.as_ref().is_none_or(holds)
            || !self.one_way(big)?
        {
            return Ok(read);
        }
        // On the axis `rho` is nothing, so `over` is `S^2`: it touches zero where the curve passes
        // `s`, and has no sign there. The distance has one slope, so it passes `s` once.
        let ([w0, w1], [s0, s1]) = (at_ends(&within), at_ends(&sum));
        let told = |within: Option<bool>, sum: Option<bool>| match (within, sum) {
            (Some(true), _) | (_, Some(false)) => Some(true),
            (Some(false), Some(true)) => Some(false),
            _ => None,
        };
        Ok(Side::once([told(w0, s0), told(w1, s1)]))
    }

    /// Against `d` as [`Target::distance`] reads these two surfaces: `|F|` over the gradient's
    /// size or `2 r`, the larger. `half` is half the gradient.
    fn by_gradient(&self, f: &Bounded, half: [&Bounded; 3], r: f64) -> Result<Side, SurfaceError> {
        let one = Ivl::from;
        let [gx, gy, gz] = half;
        let g2 = defect(defect(square(gx)?.add(&square(gy)?))?.add(&square(gz)?))?;
        let h2 = square(&self.h)?;
        let room = times(&defect(g2.mul(&h2))?, one(4.0) * one(self.tol).square());
        let steep = defect(room.sub(&square(f)?))?;
        if holds(&steep) {
            return Ok(Side::Near);
        }
        let room = times(&h2, one(2.0) * one(r) * one(self.tol));
        let flat = [defect(room.sub(f))?, defect(room.add(f))?];
        if flat.iter().all(holds) {
            return Ok(Side::Near);
        }
        Ok(match sign(&defect(g2.sub(&times(&h2, one(r).square())))?) {
            Some(true) => settle(&[&steep]),
            Some(false) => settle(&[&flat[0], &flat[1]]),
            None if sign(&steep) == Some(false) && flat.iter().any(|f| sign(f) == Some(false)) => {
                Side::Far
            }
            None => Side::Unclear,
        })
    }
}

impl Target {
    /// `|F|` at the curve's point at `t`.
    fn size_at(&self, c: &Curve, t: f64) -> f64 {
        self.implicit(super::tuple(self.axes.local(c.point(t))))
            .0
            .abs()
    }
}

#[cfg(test)]
mod tests;
