// Written for solidcorex. Apache-2.0.
//! A line lying along a straight stretch of a clamped side of a NURBS patch of any degree,
//! over part of the line (`PF1856`, the pin's #25935: a block edge along a shelled loft
//! wall's straight rim and past its corner).

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::math::EFF_ZERO;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use super::{V3, clamped_at, cross, dot, is_line, sub};
use crate::SurfaceError;

/// Control points read between two looks at the caller's allowance and stop flag.
const CHUNK: usize = 64;

/// The caller's allowance and stop flag, for the walks that answer a line along a side and prove it
/// clear past the side's end: such a line is never searched, so no other step would charge for it or
/// see the flag.
pub(super) struct Work<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// What [`Work::read`] has counted, over all the walks of one call.
    read: usize,
}

impl<'a> Work<'a> {
    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            read: 0,
        }
    }

    /// One more control point, weight or span read: a unit for every [`CHUNK`] past the first, which is
    /// free, so a small wall costs nothing.
    fn read(&mut self) -> Result<(), SurfaceError> {
        self.read += 1;
        if self.read > CHUNK && self.read % CHUNK == 1 {
            self.step()?;
        }
        Ok(())
    }

    /// One unit: [`CHUNK`] control points, or one box of partials.
    fn step(&mut self) -> Result<(), SurfaceError> {
        self.stop.check().map_err(|_| SurfaceError::Stopped)?;
        self.budget.charge(1).map_err(SurfaceError::Exhausted)
    }

    /// The greatest of `f` over the control points `all`, at least 0; `None` where one is not known or
    /// is more than `tol`.
    fn most(
        &mut self,
        all: impl Iterator<Item = Option<V3>>,
        tol: f64,
        f: impl Fn(V3) -> Ivl,
    ) -> Result<Option<f64>, SurfaceError> {
        let mut most = 0.0_f64;
        for (k, q) in all.enumerate() {
            if k.is_multiple_of(CHUNK) {
                self.step()?;
            }
            let Some(x) = q.map(|q| f(q).hi).filter(|x| *x <= tol) else {
                return Ok(None);
            };
            most = most.max(x);
        }
        Ok(Some(most))
    }
}

/// The least sine of the angle at which a line leaves a patch's corner for the far part of it to
/// be proved clear ([`clear_past`]): the part left to the search is at most `2 / LEAST_RISE`
/// tolerances long.
const LEAST_RISE: f64 = 1.0 / 32.0;

/// A stretch of a line along a side of a patch.
#[derive(Debug, Clone, Copy)]
pub(super) struct Along {
    pub(super) t: Extent1d,
    /// The parameter before which, and the one after which, the line is proved off the patch
    /// ([`clear_past`]) or in the one contact with it ([`joined`]).
    pub(super) clear: [Option<f64>; 2],
}

/// The parameter past which (after it, or `before` it) the line `o + t d` is more than `tol` off
/// the patch whose control points (weights positive) are `all`, where it leaves the patch at its
/// corner `corner` near the line's point at `e`; `next` is the control point beside the corner
/// along the side the line leaves by.
///
/// With `w` the part of the line's way out square to that side at the corner, every point `Q`
/// of the patch is in the hull of the control points, so `w . (Q - L(e)) / |w|` is at most the
/// most of theirs, asked to be at most `tol`; and `w . (L(t) - L(e))` grows at the rate `w . d`. So
/// the line's point is at least `|t - e| (w . d) / |w| - tol` from the patch: more than `tol` past
/// the bound `|t - e| = 2 tol |w| / (w . d)`, rounded outward. Of the line between `e` and the
/// bound this says nothing: the patch may come back to it there, so that part is searched as any
/// other. The bounds are intervals' own; `w` itself is any vector (row `PF6357`: a ball's pipe
/// along a crease, whose line runs on past the pipe's corner tangent to it, where the search's
/// feet run on past the side as well).
fn clear_past(
    (o, d): (V3, V3),
    (e, before): (f64, bool),
    [corner, next]: [V3; 2],
    all: impl Iterator<Item = Option<V3>>,
    tol: f64,
    work: &mut Work<'_>,
) -> Result<Option<f64>, SurfaceError> {
    let out = if before { d.map(|x| -x) } else { d };
    let mid = |v: V3| v.map(|x| Ivl::from(x.mid()));
    let side = mid(sub(next, corner));
    let way = mid(out);
    let ss = dot(side, side);
    if ss.lo.is_nan() || ss.lo <= 0.0 {
        return Ok(None);
    }
    let along = dot(way, side) / ss;
    let w = mid(sub(way, side.map(|x| x * along)));
    let size = dot(w, w).sqrt();
    let speed = dot(d, d).sqrt();
    if !(size.lo > 0.0 && speed.lo > 0.0) {
        return Ok(None);
    }
    let [ox, oy, oz] = o;
    let [dx, dy, dz] = d;
    let t = Ivl::from(e);
    let from = [ox + t * dx, oy + t * dy, oz + t * dz];
    let climb = dot(w, out) / size;
    let rise = climb / speed;
    if rise.lo.is_nan() || rise.lo < LEAST_RISE {
        return Ok(None);
    }
    let ahead = |q: V3| dot(w, sub(q, from)) / size;
    if work.most(all, tol, ahead)?.is_none() {
        return Ok(None);
    }
    let reach = Ivl::from(tol) * Ivl::from(2.0) / climb;
    let bound = if before {
        (t - reach).lo
    } else {
        (t + reach).hi
    };
    Ok(bound.is_finite().then_some(bound))
}

/// Whether every contact of the line `L(t) = from + t out` (`out` a unit vector, `t >= 0`) with the
/// patch `n` over `clip` is one with the contact at its corner by `from`: whether the set of `t`
/// where the line is within `tol` of the patch is one stretch from 0.
///
/// `corner` is the parameters of that corner, `across` the direction the side the line leaves by
/// runs in, to lower parameters where `at_max`; `all` the net's control points (weights
/// positive); `C` the corner's point and `D` the side's rate there.
///
/// With `f(t)` the distance from `L(t)` to the patch, `w` the part of `out` square to `D` where the
/// side goes on with the line (`out . D > 0`), else `out` itself, and `rho = |w|`:
///
/// - *Below.* No control point stands more than `sigma` past `from` along `w`, so neither does the
///   patch, and `f(t) >= rho t - sigma`.
/// - *Above.* At `v = t (out . D) / D^2` the side is at `C + v D` but for `v^2 / 2` times the most
///   of its second derivative, so `f(t) <= rho t + sigma'` with `sigma'` that bend at the last `v`
///   asked for and `|C - from|` (with `w = out`, the corner's own distance: no bend).
///
/// So the line is within `tol` up to `t = (tol - sigma') / rho` and is not past
/// `(tol + sigma) / rho`. Between the two, a nearest point `Q` has `(L - Q) . w / (rho |L - Q|) >=
/// (rho t - sigma) / (rho t + sigma') >= c = 1 - (sigma + sigma') / tol`, so the angle between
/// `L - Q` and `out` is at most `acos(c) + acos(rho)`: under a right angle where `c^2 + rho^2 > 1`.
/// The distance's rate, the least `(L - Q) . out / |L - Q|` over the nearest points, is then
/// positive all through: `f` passes `tol` once.
///
/// Used, and asked for here (where one fails nothing is proved, and the part is searched):
/// - the side runs on, in the clip and in the net's first span across, to the last `v`;
/// - `c` bounds the cosine from below, so it needs `sigma + sigma' < tol`;
/// - `sigma`, `sigma'` and that last `v` are rounded up, `rho` down where it divides.
///
/// The line may stand for a curve ([`read_as_line`]) that is within `(past - within) / 2` of it at
/// any one parameter, `tol` being `past`. The curve's contacts all lie in the line's stretch, and
/// hold it up to `f = within`. From there to `past` the curve may leave and come back, over at most
/// `(past - within) / rate` with `rate = cos(acos(c) + acos(rho))`, `c` taken at `within`. That, and
/// what the curve is off the line at both ends, is asked to be at most `within`: the search's reading
/// of two points at one place. For a line `past` is `within`, and nothing is asked.
fn joined(
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    (across, at_max): (ParamAxis, bool),
    corner: [f64; 2],
    (from, out): (V3, V3),
    all: impl Iterator<Item = Option<V3>>,
    (within, tol): (f64, f64),
    work: &mut Work<'_>,
) -> Result<bool, SurfaceError> {
    let [cu, cv] = corner;
    let at = [Ivl::from(cu), Ivl::from(cv)];
    let (here, range, along_side) = match across {
        ParamAxis::U => (cu, clip.x_interval(), (1, 0)),
        ParamAxis::V => (cv, clip.y_interval(), (0, 1)),
    };
    let about = About::Point(from.map(Ivl::mid));
    let mid = |v: V3| v.map(|x| Ivl::from(x.mid()));
    work.step()?;
    let Ok(jet) = n.partials_over::<1>(at, 0, about) else {
        return Ok(false);
    };
    let Some(rate) = jet.get(along_side.0, along_side.1) else {
        return Ok(false);
    };
    // the side's way from the corner on
    let rate = if at_max { rate.map(|x| -x) } else { rate };
    // the jet's point is taken from the middle of `from`: its spread is added
    let gap = sub(jet.point(), sub(from, from.map(|x| Ivl::from(x.mid()))));
    let apart = dot(gap, gap).sqrt();
    let on = dot(out, rate);
    let square = dot(rate, rate);
    if square.lo.is_nan() || square.lo <= 0.0 || (on.lo <= 0.0 && on.hi > 0.0) {
        return Ok(false);
    }
    let with_side = on.lo > 0.0;
    // any `w` near the one named serves the bound below; its own length and rate are taken
    let w = if with_side {
        let share = on / square;
        mid(sub(out, rate.map(|x| x * share)))
    } else {
        mid(out)
    };
    let size = dot(w, w).sqrt();
    if size.lo.is_nan() || size.lo <= 0.0 {
        return Ok(false);
    }
    let rho = dot(w, out) / size;
    if rho.lo.is_nan() || rho.lo < LEAST_RISE {
        return Ok(false);
    }
    let ahead = |q: V3| dot(w, sub(q, from)) / size;
    let Some(sigma) = work.most(all, tol, ahead)? else {
        return Ok(false);
    };
    // the distance above, at most `rise t + bend`
    let (rise, bend) = if with_side {
        let last = (Ivl::from(tol) + Ivl::from(sigma)) / rho;
        let v = (last * on / square).hi;
        let end = if at_max {
            (Ivl::from(here) - Ivl::from(v)).lo
        } else {
            (Ivl::from(here) + Ivl::from(v)).hi
        };
        let (lo, hi) = if at_max { (end, here) } else { (here, end) };
        // the side across is clamped here (the caller's test), so the first span ends at the knot past
        // the `degree + 1` equal ones
        let knots = n.knots(across);
        let past = n.degree(across) + 1;
        let next = if at_max {
            knots.len().checked_sub(past + 1)
        } else {
            Some(past)
        };
        let in_span = next
            .and_then(|k| knots.get(k))
            .is_some_and(|&k| if at_max { k <= lo } else { hi <= k });
        if !(range.min() <= lo && hi <= range.max() && in_span) {
            return Ok(false);
        }
        let over = Ivl::new(lo, hi);
        let over = match across {
            ParamAxis::U => [over, Ivl::from(cv)],
            ParamAxis::V => [Ivl::from(cu), over],
        };
        work.step()?;
        let Ok(jet) = n.partials_over::<2>(over, 0, About::Middle) else {
            return Ok(false);
        };
        let Some(bend) = jet.get(2 * along_side.0, 2 * along_side.1) else {
            return Ok(false);
        };
        let v = Ivl::from(v);
        // what is left of `out` past the side's part, `w` before it was rounded
        let share = on / square;
        let left = sub(out, rate.map(|x| x * share));
        (
            dot(left, left).sqrt(),
            dot(bend, bend).sqrt() * v * v * Ivl::from(0.5),
        )
    } else {
        (Ivl::from(1.0), Ivl::from(0.0))
    };
    // `rise` and `rho` are one number but for rounding: the difference, over every `t` from 0 to the
    // last, goes to the bend
    let last = (Ivl::from(tol) + Ivl::from(sigma)) / rho;
    let above = (apart + bend + (rise - rho) * Ivl::new(0.0, last.hi)).hi;
    let unit = Ivl::from(1.0);
    let cosine = |at: f64| (unit - (Ivl::from(sigma) + Ivl::from(above)) / Ivl::from(at)).lo;
    let turns_once = |c: f64| c > 0.0 && (Ivl::from(c) * Ivl::from(c) + rho * rho).lo > 1.0;
    let c = cosine(within);
    if !(turns_once(cosine(tol)) && turns_once(c)) {
        return Ok(false);
    }
    if tol <= within {
        return Ok(true);
    }
    let spread = Ivl::from(tol) - Ivl::from(within);
    let sine = |x: f64| Ivl::from((unit - Ivl::from(x) * Ivl::from(x)).hi.max(0.0)).sqrt();
    let rate = Ivl::from(c) * Ivl::from(rho.lo) - sine(c) * sine(rho.lo);
    Ok(rate.lo > 0.0 && (spread / Ivl::from(rate.lo) + spread).hi <= within)
}

/// The line `c` is read as, by the same parameter.
struct Read {
    line: Line,
    /// Where the line is within this of a point, `c` is within the call's tolerance of it.
    within: f64,
    /// Where the line is farther than this from a point, `c` is farther than the call's tolerance.
    past: f64,
    /// A side shown farther than this from the line is not taken for one `c` lies along.
    one: f64,
}

/// Whether a control point in the first or last row or column of `n` is within about `tol` of the
/// line `l`, to rounding. It proves nothing: it chooses which curves are worth the bound of
/// [`read_as_line`], and a miss sends the curve to the ordinary search.
///
/// # Errors
///
/// [`SurfaceError::Stopped`] and [`SurfaceError::Exhausted`], as [`Work::read`].
fn passes_by(
    l: &Line,
    n: &NurbsSurface<3>,
    tol: f64,
    work: &mut Work<'_>,
) -> Result<bool, SurfaceError> {
    let net = n.points();
    let (rows, cols) = (net.nrows(), net.ncols());
    let (o, d) = (l.origin(), l.direction());
    let reach = 4.0 * tol * tol * d.length_squared();
    let ends = (0..cols).flat_map(|j| [(0, j), (rows - 1, j)]);
    let sides = (0..rows).flat_map(|i| [(i, 0), (i, cols - 1)]);
    for (i, j) in ends.chain(sides) {
        work.read()?;
        let near = net.get(i, j).is_some_and(|&[x, y, z]| {
            (Point3::new(x, y, z) - o).cross(d).length_squared() <= reach
        });
        if near {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `c` over `ce` as the line the search reads it as: a [`Curve::Line`] itself, which lies along any
/// side within `tol` of it, or a NURBS curve that [`is_line`]. That one lies along a side only
/// where side and line are one to the [`EFF_ZERO`] its samples are a line by: nothing says there
/// whether it passes through the patch, so the search would end undecided. Beside a side farther
/// off it is searched as before: a crossing is found, one within `tol` all along is cut to pieces.
/// `None` for any other curve, for one asked past its knots or of unequal weights, for one no side
/// of `wall` can lie along ([`passes_by`]), and for one not shown within `tol` of its line: ten
/// samples do not show it.
///
/// A NURBS curve of one weight is `sum N_i P_i`, and the line is `sum N_i L(g_i)` with `g_i` the
/// mean of the `p` knots of `P_i` (its Greville abscissa; linear precision). So the curve is no
/// farther from the line at any one parameter than the most of `|P_i - L(g_i)|`, over intervals.
///
/// # Errors
///
/// [`SurfaceError::Stopped`] and [`SurfaceError::Exhausted`], as [`Work::read`]: every weight and
/// control point read is counted.
fn read_as_line(
    c: &Curve,
    ce: &Extent1d,
    wall: &NurbsSurface<3>,
    tol: f64,
    work: &mut Work<'_>,
) -> Result<Option<Read>, SurfaceError> {
    let n = match c {
        Curve::Line(l) => {
            return Ok(Some(Read {
                line: *l,
                within: tol,
                past: tol,
                one: tol,
            }));
        }
        Curve::Nurbs(n) => n,
        _ => return Ok(None),
    };
    let over = n.domain();
    if ce.min() < over.min() || ce.max() > over.max() {
        return Ok(None);
    }
    for x in n.weights().unwrap_or_default() {
        work.read()?;
        if n.weights().and_then(|w| w.first()) != Some(x) {
            return Ok(None);
        }
    }
    let (from, to) = (c.point(over.min()), c.point(over.max()));
    let along = (to - from) / over.length();
    let Ok(line) = Line::new(from - along * over.min(), along) else {
        return Ok(None);
    };
    // perf: the samples and the bound below are read only for a line some point of the net's rim is
    // near: a curve elsewhere pays for its two ends and a pass over that rim
    if !passes_by(&line, wall, tol, work)? || !is_line(c) {
        return Ok(None);
    }
    let weight = Ivl::from(n.weights().and_then(|w| w.first()).copied().unwrap_or(1.0));
    let stored = n.weighted_points().unwrap_or_else(|| n.points());
    let (p, inner) = (n.degree(), n.knots().get(1..).unwrap_or_default());
    let mut off = 0.0_f64;
    for (at, knots) in stored.iter().zip(inner.windows(p)) {
        work.read()?;
        let sum = (knots.iter()).fold(Ivl::from(0.0), |sum, &k| sum + Ivl::from(k));
        let on = line.point_over(sum / Ivl::from(p as f64));
        let gap = sub(at.map(|x| Ivl::from(x) / weight), [on.x, on.y, on.z]);
        let gap = dot(gap, gap).sqrt().hi;
        if gap.is_nan() || gap >= tol {
            return Ok(None);
        }
        off = off.max(gap);
    }
    let (tol, off) = (Ivl::from(tol), Ivl::from(off));
    Ok(Some(Read {
        line,
        within: (tol - off).lo,
        past: (tol + off).hi,
        one: EFF_ZERO,
    }))
}

/// The stretches of `ce` over which the line `c` lies within `tol` of a clamped side of `n`
/// inside `clip`, sorted and apart; empty where there is none or `c` is not read as a line
/// ([`read_as_line`]: a neighbour's side raised to its wall's degree is). Decided before any
/// search, which cuts such a line to [`ALONG_PIECES`](super::ALONG_PIECES) where it runs along
/// the side and leaves it undecided; the rest of `ce` is left to the search.
///
/// A side whose knots across it are clamped is the net's first or last row (or column), a
/// NURBS curve `R` along the side. Over a span of `R` whose `p + 1` control points (weights
/// positive) are each within `tol` of the line, and none shown farther from it than [`Read::one`],
/// `R` lies in their convex hull, so within the
/// convex tube of radius `tol` about the line. Over a run `[a, b]` of such spans, cut to
/// `clip`, the foot `s(u)` on the line of `R(u)` is continuous, so it takes every value
/// between `s(a)` and `s(b)`, and the line's point at each is within `tol` of `R` at a
/// parameter in `clip`. The stretch is bounded inside the interval enclosures of `s(a)` and
/// `s(b)` (`R` at the ends evaluated over intervals, [`NurbsSurface::point_over`]), so it is
/// certified to its ends, no point rounded. Each stretch says from where on past it the line is
/// proved off the patch ([`clear_past`]): from its own end on where the contact up to there is proved
/// one with it ([`joined`]). No search is needed there. Where `ce`'s end on the same side lies in an end's
/// enclosure `[s0, s1]`, the stretch reaches its outer bound if the line over it is within `tol` of the
/// end point `R(e)` itself: with `f`
/// the foot of `R(e)`, `|L(t) - R(e)|^2 = |L(f) - R(e)|^2 + (t - f)^2 |d|^2`, at most the
/// squared distance of `R(e)` from the line plus `(s1 - s0)^2 |d|^2` (PF5192: else a sliver
/// of rounding between the inner bound and the curve's end, along the side, is left to the
/// search, which cannot decide a line lying on the patch).
pub(super) fn along_straight_side(
    c: &Curve,
    ce: &Extent1d,
    n: &NurbsSurface<3>,
    clip: &Extent2d,
    tol: f64,
    work: &mut Work<'_>,
) -> Result<Vec<Along>, SurfaceError> {
    let Some(read) = read_as_line(c, ce, n, tol, work)? else {
        return Ok(Vec::new());
    };
    // `tol` from here on for what the line is within, `past` for what it is farther than
    let (l, tol, past) = (read.line, read.within, read.past);
    if !(ce.min().is_finite() && ce.max().is_finite()) {
        return Ok(Vec::new());
    }
    let o = l.point_over(Ivl::from(0.0));
    let o: V3 = [o.x, o.y, o.z];
    let e = l.point_over(Ivl::from(1.0));
    let d = sub([e.x, e.y, e.z], o);
    let dd = dot(d, d);
    if !(dd.is_finite() && dd.lo > 0.0) {
        return Ok(Vec::new());
    }
    let tol2 = tol * tol * (1.0 - 4.0 * f64::EPSILON);
    let near = |p: V3| {
        let x = cross(sub(p, o), d);
        let q = dot(x, x) / dd;
        q.is_finite() && q.hi <= tol2 && q.lo <= read.one * read.one
    };
    let foot = |p: V3| dot(sub(p, o), d) / dd;
    let net = n.points();
    let point = |i: usize, j: usize| -> Option<V3> {
        match (n.weighted_points(), n.weights()) {
            (Some(wp), Some(w)) => {
                let w = *w.get(i, j)?;
                if w.is_nan() || w <= 0.0 {
                    return None;
                }
                let (wp, w) = (wp.get(i, j)?, Ivl::from(w));
                Some(wp.map(|x| Ivl::from(x) / w))
            }
            _ => net.get(i, j).map(|p| p.map(Ivl::from)),
        }
    };
    let mut found = Vec::new();
    for (across, at_max) in [
        (ParamAxis::U, false),
        (ParamAxis::U, true),
        (ParamAxis::V, false),
        (ParamAxis::V, true),
    ] {
        if !clamped_at(n.knots(across), n.degree(across), at_max) {
            continue;
        }
        let (along, domain, reach, run) = match across {
            ParamAxis::U => (
                ParamAxis::V,
                n.domain().x_interval(),
                clip.x_interval(),
                clip.y_interval(),
            ),
            ParamAxis::V => (
                ParamAxis::U,
                n.domain().y_interval(),
                clip.y_interval(),
                clip.x_interval(),
            ),
        };
        let reaches = if at_max {
            reach.max() >= domain.max()
        } else {
            reach.min() <= domain.min()
        };
        if !reaches {
            continue;
        }
        let (side, side_from) = if at_max {
            (domain.max(), Approach::Below)
        } else {
            (domain.min(), Approach::Above)
        };
        let (rows, cols) = (net.nrows(), net.ncols());
        let (count, line) = match across {
            ParamAxis::U => (cols, if at_max { rows - 1 } else { 0 }),
            ParamAxis::V => (rows, if at_max { cols - 1 } else { 0 }),
        };
        let control = |k: usize| match across {
            ParamAxis::U => point(line, k),
            ParamAxis::V => point(k, line),
        };
        // `R` at `w` along the side, on the piece `from` picks.
        let rim = |w: f64, from: Approach| -> V3 {
            match across {
                ParamAxis::U => n.point_over([Ivl::from(side), Ivl::from(w)], [side_from, from]),
                ParamAxis::V => n.point_over([Ivl::from(w), Ivl::from(side)], [from, side_from]),
            }
        };
        // where past the stretch's end `t`, at the end `w` of the run along the side, the line is
        // off the patch from: only where `w` is the side's own clamped end, a corner of the net
        let last = match across {
            ParamAxis::U => cols,
            ParamAxis::V => rows,
        } - 1;
        let ends = match across {
            ParamAxis::U => n.domain().y_interval(),
            ParamAxis::V => n.domain().x_interval(),
        };
        let inner = if at_max { line.checked_sub(1) } else { Some(1) };
        let leaves = |w: f64,
                      t: f64,
                      before: bool,
                      work: &mut Work<'_>|
         -> Result<Option<f64>, SurfaceError> {
            let k = if w <= ends.min() && clamped_at(n.knots(along), n.degree(along), false) {
                0
            } else if w >= ends.max() && clamped_at(n.knots(along), n.degree(along), true) {
                last
            } else {
                return Ok(None);
            };
            let next = inner.and_then(|i| match across {
                ParamAxis::U => point(i, k),
                ParamAxis::V => point(k, i),
            });
            let (Some(corner), Some(next)) = (control(k), next) else {
                return Ok(None);
            };
            let all = || {
                (0..rows)
                    .flat_map(|i| (0..cols).map(move |j| (i, j)))
                    .map(|(i, j)| point(i, j))
            };
            let Some(bound) = clear_past((o, d), (t, before), [corner, next], all(), past, work)?
            else {
                return Ok(None);
            };
            let speed = dd.sqrt();
            let out = d.map(|x| if before { -x } else { x } / speed);
            let at = l.point_over(Ivl::from(t));
            let corner = match across {
                ParamAxis::U => [side, w],
                ParamAxis::V => [w, side],
            };
            let from = ([at.x, at.y, at.z], out);
            let one = joined(
                n,
                clip,
                (across, at_max),
                corner,
                from,
                all(),
                (tol, past),
                work,
            )?;
            Ok(Some(if one { t } else { bound }))
        };
        let stretch =
            |a: f64, b: f64, work: &mut Work<'_>| -> Result<Option<Along>, SurfaceError> {
                let (ra, rb) = (rim(a, Approach::Above), rim(b, Approach::Below));
                let (sa, sb) = (foot(ra), foot(rb));
                if !(sa.is_finite() && sb.is_finite()) {
                    return Ok(None);
                }
                // an end's enclosure is held where the line over it is within `tol` of `R(e)`
                let held = |r: V3, s: Ivl| {
                    let w = Ivl::from(s.hi - s.lo);
                    let x = cross(sub(r, o), d);
                    let q = dot(x, x) / dd + w * w * dd;
                    q.is_finite() && q.hi <= tol2
                };
                // only where `ce`'s own end on that side lies in it: else the search past it reads
                // the side's end as before
                let holds = |r: V3, s: Ivl, end: f64| (s.lo..=s.hi).contains(&end) && held(r, s);
                let forward = sa.hi < sb.lo;
                let (lo, hi) = if forward {
                    (
                        if holds(ra, sa, ce.min()) {
                            sa.lo
                        } else {
                            sa.hi
                        },
                        if holds(rb, sb, ce.max()) {
                            sb.hi
                        } else {
                            sb.lo
                        },
                    )
                } else if sb.hi < sa.lo {
                    (
                        if holds(rb, sb, ce.min()) {
                            sb.lo
                        } else {
                            sb.hi
                        },
                        if holds(ra, sa, ce.max()) {
                            sa.hi
                        } else {
                            sa.lo
                        },
                    )
                } else {
                    return Ok(None);
                };
                let Some(t) = Extent1d::new(lo, hi)
                    .and_then(|s| s.intersect(*ce))
                    .filter(|s| s.length() > 0.0)
                else {
                    return Ok(None);
                };
                // perf: two passes over the net's control points at each end of a stretch past which
                // `ce` goes on; where they prove the line clear from some point on, no search goes past
                // it, and with the side's bend near the corner (two boxes) none goes there at all
                let (first, second) = if forward { (a, b) } else { (b, a) };
                let mut clear = [None; 2];
                if lo > ce.min() {
                    clear[0] = leaves(first, lo, true, work)?;
                }
                if hi < ce.max() {
                    clear[1] = leaves(second, hi, false, work)?;
                }
                Ok(Some(Along { t, clear }))
            };
        let p = n.degree(along);
        let knots = n.knots(along);
        let mut open: Option<(f64, f64)> = None;
        for j in p..count {
            work.read()?;
            let (Some(&k0), Some(&k1)) = (knots.get(j), knots.get(j + 1)) else {
                break;
            };
            let (a, b) = (k0.max(run.min()), k1.min(run.max()));
            if a >= b {
                continue;
            }
            let mut lies = true;
            for k in j - p..=j {
                work.read()?;
                lies = control(k).is_some_and(near);
                if !lies {
                    break;
                }
            }
            if lies {
                open = Some(open.map_or((a, b), |(start, _)| (start, b)));
            } else if let Some((start, end)) = open.take() {
                found.extend(stretch(start, end, &mut *work)?);
            }
        }
        if let Some((start, end)) = open {
            found.extend(stretch(start, end, &mut *work)?);
        }
    }
    found.sort_by(|x: &Along, y| x.t.min().total_cmp(&y.t.min()));
    let mut apart: Vec<Along> = Vec::new();
    for s in found {
        match apart.last_mut() {
            Some(last) if s.t.min() <= last.t.max() => {
                if s.t.max() > last.t.max() {
                    last.t = Extent1d::new(last.t.min(), s.t.max()).unwrap_or(last.t);
                    last.clear = [last.clear[0], s.clear[1]];
                }
            }
            _ => apart.push(s),
        }
    }
    Ok(apart)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    const TOL: f64 = 1e-6;

    /// [`joined`] at the corner `(0, 0, 0)` of the sheet between the polyline `ends` and the same
    /// moved by `back` (its points in tolerances), for the line leaving it along x.
    fn one(ends: &[[f64; 3]], back: &[[f64; 3]]) -> bool {
        one_off(ends, back, 0.0)
    }

    /// [`one`] for a curve within `off` of that line.
    fn one_off(ends: &[[f64; 3]], back: &[[f64; 3]], off: f64) -> bool {
        let k = ends.len();
        let points: Vec<[f64; 3]> = back
            .iter()
            .chain(ends)
            .map(|p| p.map(|x| x * TOL))
            .collect();
        let mut knots = vec![0.0];
        knots.extend((0..k).map(|i| i as f64));
        knots.push((k - 1) as f64);
        let n = NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, knots).unwrap(),
            Net::new(2, k, points.clone()).unwrap(),
            None,
        )
        .unwrap();
        let clip = Extent2d::from_bounds(0.0, 0.0, 1.0, (k - 1) as f64).unwrap();
        let from = [0.0; 3].map(Ivl::from);
        let out = [1.0, 0.0, 0.0].map(Ivl::from);
        let all = points.iter().map(|p| Some(p.map(Ivl::from)));
        let corner = [1.0, 0.0];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        joined(
            &n,
            &clip,
            (ParamAxis::V, false),
            corner,
            (from, out),
            all,
            (TOL - 2.0 * off, TOL),
            &mut Work::new(&mut budget, &stop),
        )
        .unwrap()
    }

    /// The side leaves the line at a sine `rho` of `1 / sqrt(5)`: the contact is one while the
    /// patch stands no more than `1 - 2 / sqrt(5)` (0.1056) of a tolerance ahead of the corner's
    /// plane, and not proved past that; nor where the side ends, or turns, before the contact does.
    #[test]
    fn a_contact_past_a_corner_is_one_up_to_the_limit_of_its_proof() {
        let ahead = |s: f64| {
            [
                60.0 + s / 5.0_f64.sqrt(),
                -30.0 + 2.0 * s / 5.0_f64.sqrt(),
                0.0,
            ]
        };
        let rim = [-100.0, 0.0, 0.0];
        let side = [[0.0; 3], [40.0, -20.0, 0.0]];
        assert!(one(&side, &[rim, ahead(0.0)]));
        assert!(one(&side, &[rim, ahead(0.105)]));
        assert!(!one(&side, &[rim, ahead(0.106)]));
        // the line leaves the tolerance at sqrt(5), its foot on the side by then at 2
        let short = |l: f64| {
            [
                [0.0; 3],
                [l * 2.0 / 5.0_f64.sqrt(), -l / 5.0_f64.sqrt(), 0.0],
            ]
        };
        assert!(one(&short(2.01), &[rim, ahead(0.0)]));
        assert!(!one(&short(1.99), &[rim, ahead(0.0)]));
        let [a, b] = short(1.99);
        let turned = [a, b, [40.0, -21.0, 0.0]];
        assert!(!one(&turned, &[rim, ahead(0.0), ahead(0.0)]));
    }

    /// A segment 9 long on unequal knots, one pole moved by `by`: that pole's stretch, from 0.12 to
    /// 0.21, lies between two of the ten samples [`is_line`] reads, at 1/9 and 2/9.
    fn bumped(by: [f64; 3]) -> Curve {
        let knots = vec![0.0, 0.0, 0.0, 0.12, 0.15, 0.18, 0.21, 1.0, 1.0, 1.0];
        let points = (0..7)
            .map(|i| {
                let on = [4.5 * (knots[i + 1] + knots[i + 2]), 0.0, 0.0];
                if i == 3 {
                    [0, 1, 2].map(|k| on[k] + by[k])
                } else {
                    on
                }
            })
            .collect();
        let knots = KnotVector::new(2, knots).unwrap();
        Curve::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(knots, points, None).unwrap(),
        ))
    }

    /// Ten samples call each of these a line. The one that leaves it by 1e-3 between two samples and
    /// the one that runs back along it there are not read as one; the one half a tolerance off is, and
    /// what it is off is left out of the tolerance its line has.
    #[test]
    fn a_curve_off_its_line_between_the_samples_is_seen() {
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let points = vec![[0.0; 3], [9.0, 0.0, 0.0], [0.0, 4.0, 1.0], [9.0, 4.0, 0.0]];
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(2, 2, points).unwrap();
        let wall = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let read = |c: &Curve| {
            let (mut budget, stop) = (Budget::new(0), Stop::new());
            read_as_line(c, &whole, &wall, TOL, &mut Work::new(&mut budget, &stop)).unwrap()
        };
        for by in [[0.0, 1e-3, 0.0], [-0.6, 0.0, 0.0]] {
            let c = bumped(by);
            assert!(is_line(&c), "{by:?}");
            assert!(read(&c).is_none(), "{by:?}");
        }
        let c = bumped([0.0, 0.5 * TOL, 0.0]);
        assert!(is_line(&c));
        let read = read(&c).unwrap();
        assert!(read.within <= 0.5 * TOL && read.within > 0.499 * TOL);
        assert!(read.past >= 1.5 * TOL && read.past < 1.501 * TOL);
        for i in 0..=1000 {
            let t = f64::from(i) / 1000.0;
            let off = c.point(t).distance(read.line.point(t));
            assert!(off <= TOL - read.within + 1e-14, "{t}: {off}");
        }
    }

    /// A curve a little off the line may leave the tolerance and come back while the line passes from
    /// `off` below it to `off` above: one place where the line climbs away, not proved one where it is
    /// a tolerance or more long.
    #[test]
    fn a_curve_off_its_line_has_one_contact_only_while_the_line_climbs_out_fast() {
        let side = [[0.0; 3], [40.0, -20.0, 0.0]];
        let back = [[-100.0, 0.0, 0.0], [60.0, -30.0, 0.0]];
        for (off, is_one) in [(1e-12, true), (1.1e-7, true), (1.3e-7, false)] {
            assert_eq!(one_off(&side, &back, off), is_one, "{off}");
        }
    }

    /// The side drops from the line's tolerance and comes back within 0.997 of it at x = 20, while
    /// at x = 12 it is past 1.0005: two contacts, which the rates along the patch (all but against
    /// the line) do not tell.
    #[test]
    fn a_side_that_leaves_the_line_and_comes_back_is_not_one_contact() {
        let ends = [
            [0.0, 0.0, 0.0],
            [5.0, -0.25, 0.0],
            [10.0, -2.0, 2.0],
            [20.0, -0.997, 0.0],
            [21.0, -2.0, -2.0],
        ];
        let back = ends.map(|[x, y, z]| [x - 100.0, y - 0.05, z]);
        assert!(!one(&ends, &back));
    }

    /// Each walk of a long wall or a long curve sees a stop set before it, and runs out of an empty
    /// allowance, by itself: the wall's rim, the curve's weights, its control points, a side's spans.
    #[test]
    fn every_long_walk_is_counted() {
        const SPANS: usize = 1000;
        let long = |weights: Option<Vec<f64>>| {
            let mut knots = vec![0.0];
            knots.extend((0..=SPANS).map(|i| i as f64));
            knots.push(SPANS as f64);
            let points = (0..=SPANS).map(|i| [i as f64, 0.0, 0.0]).collect();
            let knots = KnotVector::new(1, knots).unwrap();
            let c = scx_nurbs::NurbsCurve::new(knots, points, weights).unwrap();
            Curve::Nurbs(std::sync::Arc::new(c))
        };
        let short = |y: f64| {
            let points = vec![[0.0, y, 0.0], [SPANS as f64, y, 0.0]];
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let c = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            Curve::Nurbs(std::sync::Arc::new(c))
        };
        let wall = |spans: usize| {
            let mut knots = vec![0.0];
            knots.extend((0..=spans).map(|i| i as f64));
            knots.push(spans as f64);
            let x = |i: usize| (i * SPANS / spans) as f64;
            let points = [0.0, 4.0]
                .iter()
                .flat_map(|&y| (0..=spans).map(move |i| [x(i), y, 0.0]))
                .collect();
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, knots).unwrap(),
                Net::new(2, spans + 1, points).unwrap(),
                None,
            )
            .unwrap()
        };
        let mut uneven = vec![1.0; SPANS + 1];
        uneven[SPANS] = 2.0;
        let line =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), scx_num::vector3d::Vec3::X).unwrap());
        for (what, c, n, end) in [
            ("the rim", short(2.0), wall(SPANS), 1.0),
            ("the weights", long(Some(uneven)), wall(1), SPANS as f64),
            ("the points", long(None), wall(1), SPANS as f64),
            ("the spans", line, wall(SPANS), SPANS as f64),
        ] {
            let ce = Extent1d::new(0.0, end).unwrap();
            let ask = |limit: u64, stopped: bool| {
                let (mut budget, stop) = (Budget::new(limit), Stop::new());
                if stopped {
                    stop.set();
                }
                let work = &mut Work::new(&mut budget, &stop);
                along_straight_side(&c, &ce, &n, &n.domain(), TOL, work).map(|a| a.len())
            };
            assert_eq!(ask(u64::MAX, true), Err(SurfaceError::Stopped), "{what}");
            let out = ask(0, false);
            assert!(
                matches!(out, Err(SurfaceError::Exhausted(_))),
                "{what}: {out:?}"
            );
            assert!(ask(u64::MAX, false).is_ok(), "{what}");
        }
    }

    /// A stop set in the middle of a walk is seen within a chunk of it, and the first chunk is free.
    #[test]
    fn a_walk_is_counted_a_chunk_at_a_time() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut work = Work::new(&mut budget, &stop);
        let mut seen = 0;
        let ended = loop {
            seen += 1;
            if seen == 1000 {
                stop.set();
            }
            if let Err(e) = work.read() {
                break e;
            }
        };
        assert_eq!(ended, SurfaceError::Stopped);
        assert!(seen <= 1000 + CHUNK, "{seen}");
        assert_eq!(budget.used(), (seen as u64 - 1) / CHUNK as u64 - 1);
        let mut none = Budget::new(0);
        let stop = Stop::new();
        let mut work = Work::new(&mut none, &stop);
        let free = (0..1000).take_while(|_| work.read().is_ok()).count();
        assert_eq!(free, CHUNK);
    }

    /// A stop set while the control points are read is seen within a chunk of it, and an allowance is
    /// charged a unit a chunk: neither waits for the net's end.
    #[test]
    fn a_long_net_is_read_in_chunks() {
        let read = |limit: u64, stop_at: usize| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let mut seen = 0;
            let all = (0..100_000).map(|_| {
                seen += 1;
                if seen == stop_at {
                    stop.set();
                }
                Some([0.0; 3].map(Ivl::from))
            });
            let mut work = Work::new(&mut budget, &stop);
            let got = clear_past(
                ([0.0; 3].map(Ivl::from), [1.0, 0.0, 0.0].map(Ivl::from)),
                (0.0, false),
                [[0.0; 3], [-1.0, -1.0, 0.0]].map(|p| p.map(Ivl::from)),
                all,
                TOL,
                &mut work,
            );
            (got, seen)
        };
        let (got, seen) = read(u64::MAX, usize::MAX);
        assert!(got.unwrap().is_some());
        assert_eq!(seen, 100_000);
        let (got, seen) = read(u64::MAX, 1000);
        assert_eq!(got, Err(SurfaceError::Stopped));
        assert!(seen <= 1000 + CHUNK, "{seen}");
        let (got, seen) = read(10, usize::MAX);
        assert!(matches!(got, Err(SurfaceError::Exhausted(_))), "{got:?}");
        assert!(seen <= 11 * CHUNK, "{seen}");
    }
}
