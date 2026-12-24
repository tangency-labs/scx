// Written for solidcorex. Apache-2.0.
//! Where a curve leaves the tolerance between two places it is near a cone or a torus (PF7175).
//!
//! The roots and turns of the equation `F` ([`Target::equation`]) part the curve into stretches
//! where `F` is monotone. On a plane, cylinder or sphere `F` depends on the distance alone, so
//! the distance is monotone there too. On the others it is the distance times a factor that
//! changes with the place (on a cone twice the radius, near enough), so a curve that runs
//! towards the apex can go more than `tol` out between two events that are both within it: a
//! parabola that touches a cone, rises `1.05 tol` off it and crosses it again has a root, a turn
//! at `0.94 tol` and a root (t2 1222sF).
//!
//! [`part_strays`] reads each stretch between two near events. The places within `tol` of the
//! surface are those between its two parallels `tol` to either side, which are cones and tori
//! again: signs of polynomials in the curve's own coordinates ([`Strip::clear`]). A cell's
//! coordinates are taken to Bernstein form over the cell, each with a bound of its error, so
//! coefficients of one sign prove the whole cell; and as the curve and the parallel are taken
//! together, not each by its box, a cell is settled as soon as it is short against what is left
//! of `tol`. Cells are halved until each is proved near or a middle is farther. A place found
//! farther is a far event, and parts the run there.
//!
//! *Near* is always proved, *far* always found. A stretch that is neither within the cells
//! allowed, or whose cell has no middle, is [`SurfaceError::Undecided`] at that cell: never taken
//! as near.
//!
//! What is proved is a distance of no more than `tol` itself: every error is in the polynomials'
//! own bounds, each a rounding of a coordinate in the surface's axes, and none is added to `tol`.
//! Circles square to the axis of a cone or torus, or in a plane through it, run at `tol` by
//! construction, and no such bound can tell a tie: they are read by where their distance turns
//! ([`circle`]).

use core::f64::consts::{FRAC_PI_2, PI};

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;

mod circle;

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

/// Adds a far event wherever `c` leaves `tol` between two neighbouring near events (`events`
/// are in order; `period` is a closed curve's, whose last and first are neighbours too). A turn
/// beside it at which `|F|` is largest, not least, no longer stands for a touch: the curve
/// comes back from the far place past it.
///
/// `strips` gives the curve's pieces in order, asked once and only where a stretch needs them;
/// `pace` gives `None` where the curve's speed is not known, and is asked only on the others.
///
/// perf: nothing on a plane, cylinder or sphere. A stretch too short to leave `tol` at `pace`
/// (an end beside its root) is read from its ends alone, which proves the same.
/// A line that lies on a cone pays for its proof, 3.2 times the call (5.8 k to 18.7 k
/// instructions); a line that crosses, up to a sixth more (4.2 k to 4.8 k); a circle square to the
/// axis, 4 to 19 % more; a ball's seam on a cone, 14 % (194 k to 221 k).
///
/// # Errors
///
/// [`SurfaceError::Undecided`] where a stretch is neither proved near nor found to leave;
/// [`SurfaceError::Stopped`] and [`SurfaceError::Exhausted`].
#[expect(clippy::too_many_arguments, reason = "the caller's arguments, taken")]
pub(super) fn part_strays(
    c: &Curve,
    target: &Target,
    events: &mut Vec<Event>,
    period: Option<f64>,
    pace: impl FnOnce() -> Option<Pace>,
    strips: impl FnOnce() -> Result<Vec<Strip>, SurfaceError>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), SurfaceError> {
    if matches!(
        target.shape,
        Shape::Plane | Shape::Cylinder { .. } | Shape::Sphere { .. }
    ) {
        return Ok(());
    }
    let pace = pace();
    let rounding = pace.map_or(f64::INFINITY, |p| p.rounding);
    let turns = Turns::of(c, target, tol);
    if let Some(turns) = &turns {
        if turns.about_axis() {
            // One number for all of it, so it is near wherever its first event reads it so.
            let near = events.first().is_some_and(|e| e.near);
            for e in events {
                e.near = near;
            }
            return Ok(());
        }
        turns.place(c, target, events, period, tol)?;
    }
    let n = events.len();
    let mut far = Vec::new();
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
        // (Beside a far end nothing is read, so an approach within `tol` that has no event of its
        // own is not reported: PF7294, open.)
        if !(a.near && b.near && a.t < to) {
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
        if let Some(ask) = ask.take() {
            strips = ask()?;
        }
        let Some(t) = stray(c, target, &strips, [a.t, to], tol, budget, stop)? else {
            continue;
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
        let t = match (period, events.first()) {
            (Some(p), Some(first)) if t >= first.t + p => t - p,
            _ => t,
        };
        far.push(Event::new(c, target, t, Kind::Probe, tol));
    }
    if far.is_empty() {
        return Ok(());
    }
    for k in passed {
        if let Some(e) = events.get_mut(k) {
            e.kind = Kind::Probe;
        }
    }
    events.extend(far);
    events.sort_by(|a, b| a.t.total_cmp(&b.t).then(a.kind.cmp(&b.kind)));
    Ok(())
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
            if strip.clear(target, [a, b], tol)? {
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

    /// Whether every place of the strip over `[a, b]` is proved within `tol` of the surface;
    /// `false` proves nothing.
    fn clear(&self, target: &Target, ab: [f64; 2], tol: f64) -> Result<bool, SurfaceError> {
        let Some(cell) = self.over(ab, tol)? else {
            return Ok(false);
        };
        match target.shape {
            Shape::Plane | Shape::Cylinder { .. } | Shape::Sphere { .. } => Ok(false),
            Shape::Cone { r, k, .. } => cell.near_cone(r, k),
            Shape::Torus { big, small } => cell.near_torus(big, small),
            Shape::Hyperboloid { r, c, .. } => {
                let c2 = Ivl::from(c).square();
                let f = defect(cell.rad2.sub(&times(&square(&cell.z)?, c2)))?;
                let f = defect(f.sub(&times(&square(&cell.h)?, Ivl::from(r).square())))?;
                cell.near_by_gradient(&f, [&cell.x, &cell.y, &times(&cell.z, c2)], r)
            }
            Shape::Oblique { r, a, b, .. } => {
                let sx = defect(cell.x.add_scaled(&cell.z, -a))?;
                let sy = defect(cell.y.add_scaled(&cell.z, -b))?;
                let f = defect(square(&sx)?.add(&square(&sy)?))?;
                let f = defect(f.sub(&times(&square(&cell.h)?, Ivl::from(r).square())))?;
                let along = defect(sx.scale(a).add_scaled(&sy, b))?;
                cell.near_by_gradient(&f, [&sx, &sy, &along], r)
            }
        }
    }
}

/// Whether `f` is zero or more over its cell: every coefficient beyond its error.
fn holds(f: &Bounded) -> bool {
    f.err.is_finite() && f.f.min_coefficient() >= f.err
}

impl Cell {
    /// Within `d` of the cone `rho = W`, `W = r + k z`. Where the foot is on the nappe
    /// (`W + k^2 rho >= 0`) the distance is `|rho - W|` by the cosine, so with `e = d / cos`
    /// it is `W - e <= rho <= W + e`; past the apex it is the distance from the apex. Each is a
    /// sign of a polynomial of `rho^2` and `W`, and one case must hold over the whole cell.
    fn near_cone(&self, r: f64, k: f64) -> Result<bool, SurfaceError> {
        let one = Ivl::from;
        let wall = defect(self.h.scale(r).add_scaled(&self.z, k))?;
        let lean = (one(1.0) + one(k).square()).sqrt();
        let e = times(&self.h, one(self.tol) * lean);
        let outer = defect(wall.add(&e))?;
        let wall2 = square(&wall)?;
        let below = |outer: &Bounded| {
            let room = defect(square(outer)?.sub(&self.rad2))?;
            Ok::<_, SurfaceError>(holds(&room))
        };
        if holds(&outer) && below(&outer)? {
            // `rho <= W + e` from here. A ruling that ends at the apex has `W = 0` there, to its
            // rounding, so `W` may be `-s` too: a foot off the nappe has `rho <= s / k^2`, and is
            // `s / |k|` or less along the axis from the apex, so within `d` of it for this `s`.
            let s = (one(self.tol) * one(k).square() / lean).lo.max(0.0);
            let from_apex = holds(&defect(wall.add(&times(&self.h, one(s))))?);
            if from_apex {
                // perf: `rho^2 >= W^2 - W e / 2 - e^2 / 2`, which gives `rho >= W - e` for
                // every `W >= 0` (past `W = e` the right side is `(W - e)^2` or more), so a
                // curve on the cone runs up to the apex in a few cells, not down to `tol` by halves.
                let slack = defect(outer.mul(&e))?.scale(0.5);
                let floor = defect(self.rad2.sub(&wall2))?;
                if holds(&defect(floor.add(&slack))?) {
                    return Ok(true);
                }
                let inner = square(&defect(wall.sub(&e))?)?;
                if holds(&defect(self.rad2.sub(&inner))?) {
                    return Ok(true);
                }
            }
            if holds(&defect(e.sub(&wall))?) {
                // `W <= e`: nothing is nearer the axis than allowed.
                let k4 = one(k).square().square();
                if from_apex || holds(&defect(times(&self.rad2, k4).sub(&wall2))?) {
                    return Ok(true);
                }
            }
        }
        if k == 0.0 {
            return Ok(false);
        }
        // By the apex, a point of the cone.
        let up = defect(self.z.add(&times(&self.h, one(r) / one(k))))?;
        let ball = square(&times(&self.h, one(self.tol)))?;
        let ball = defect(defect(ball.sub(&self.rad2))?.sub(&square(&up)?))?;
        Ok(holds(&ball))
    }

    /// Within `d` of the torus: between the tori of tube `s = small +- d`. With
    /// `S = rho^2 + z^2 + big^2 - s^2`, a place's distance from the tube's circle is at most
    /// `s` where `S <= 2 big rho`, at least `s` where `S >= 2 big rho`.
    fn near_torus(&self, big: f64, small: f64) -> Result<bool, SurfaceError> {
        let one = Ivl::from;
        let h2 = square(&self.h)?;
        let far2 = defect(self.rad2.add(&square(&self.z)?))?;
        let across = times(&defect(h2.mul(&self.rad2))?, one(4.0) * one(big).square());
        let s_of = |s: Ivl| {
            let q = (one(big) - s) * (one(big) + s);
            defect(far2.add(&times(&h2, q)))
        };
        let outer = s_of(one(small) + one(self.tol))?;
        let within = defect(across.sub(&square(&outer)?))?;
        if !holds(&within) && !holds(&outer.scale(-1.0)) {
            return Ok(false);
        }
        let inner = one(small) - one(self.tol);
        if inner.hi <= 0.0 {
            return Ok(true);
        }
        let inner = s_of(inner)?;
        Ok(holds(&inner) && holds(&defect(square(&inner)?.sub(&across))?))
    }

    /// Within `d` as [`Target::distance`] reads these two surfaces: `|F|` over the gradient's
    /// size or `2 r`, the larger. `half` is half the gradient.
    fn near_by_gradient(
        &self,
        f: &Bounded,
        half: [&Bounded; 3],
        r: f64,
    ) -> Result<bool, SurfaceError> {
        let one = Ivl::from;
        let [gx, gy, gz] = half;
        let g2 = defect(defect(square(gx)?.add(&square(gy)?))?.add(&square(gz)?))?;
        let h2 = square(&self.h)?;
        let room = times(&defect(g2.mul(&h2))?, one(4.0) * one(self.tol).square());
        if holds(&defect(room.sub(&square(f)?))?) {
            return Ok(true);
        }
        let room = times(&h2, one(2.0) * one(r) * one(self.tol));
        Ok(holds(&defect(room.sub(f))?) && holds(&defect(room.add(f))?))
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
