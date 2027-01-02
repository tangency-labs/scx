// Written for solidcorex. Apache-2.0.
//! A NURBS support that closes on itself across its own seam, unrolled for a rail that runs
//! on across it (research 80, row `BL45f`).
//!
//! A surface whose first and last rows of control points along an axis are the same, on a
//! knot vector clamped at both ends, closes exactly there: `S(a, v) = S(b, v)` for its domain
//! `[a, b]`. A rail beside a closed edge on such a face crosses that seam once per lap. The
//! surface is unrolled into three copies of itself, translated by `-L`, `0` and `+L`
//! (`L = b - a`), joined `C0` at `a` and `b` (each joint a knot of multiplicity `p`). Over
//! each copy the unrolled surface is the face's surface translated in its parameter, so the
//! seam is an interior knot line, which the march crosses with a [`scx_surface::RailJoint`]
//! as any other.
//!
//! The end rows are compared bit for bit (weights and homogeneous points included), every copy
//! holds the face's homogeneous points as they are stored, and `L` is proved an exact
//! difference, so the middle copy is the face's own surface. The outer copies' knots `k -+ L`,
//! their far ends too, may round; [`copy_gap`] bounds how far such a copy lies from the face
//! moved by `L`, and a rail piece named on the face across the seam owes that gap in its
//! pcurve's bound (research 80, `BL45g`).
//!
//! A net that records no period may also close to rounding alone (row `PF12844`: every full turn
//! stretched unevenly, its two end rows an ulp apart and its length no exact difference). It is
//! unrolled the same way: the middle copy keeps both its end rows, so it is the face's own
//! surface to the bit, and an outer copy has the middle one's row at their joint in place of its
//! own. What that moves, and what the length's rounding does, is in [`copy_gap`] too. A surface
//! that closes in neither way is not unrolled, and the trace's seam refusal stands.

use core::convert::Infallible;
use scx_curve::Curve2;

use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::eft::{fma, two_prod, two_sum};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Definition;
use scx_surface::Surface;

use crate::flat::Halt;
/// The axis along which a NURBS surface closes exactly across its domain's ends, with that
/// domain's length ([`scx_nurbs_surface::closure::closed_exactly_axis`], the one test the check
/// reads too). For a reader that does not carry what rounding leaves open ([`Closes`]).
pub(crate) use scx_nurbs_surface::closure::closed_exactly_axis as closed_axis;
use scx_nurbs_surface::closure::{closed_exactly, closed_to_rounding};

/// How a net closes across its domain's ends, read once for every decision made on it (row
/// `PF12844`): the domain's length per axis, u then v, where it closes exactly
/// ([`scx_nurbs_surface::closure::closed_exactly`]),
/// and where, recording no period, it closes but for rounding ([`closed_to_rounding`]). A net with a
/// period that closes to rounding alone is read by its period, whose evaluation wraps.
///
/// Who unrolls a net that closes to rounding alone, or takes a rail home on it, owes the gap its
/// copies have ([`copy_gap`]).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub(crate) struct Closes {
    exact: [Option<f64>; 2],
    rounded: [Option<f64>; 2],
}

/// The most the ends of a net may be apart for any reader, whatever tolerance it gives: a tenth of
/// the default resolution's zone. One cap for all: [`Homing`] has no tolerance at hand, and so takes
/// home on every net a trace unrolled ([`Closes::paid`]). A net's own rounding is the less of the
/// two up to some 4 km from the origin; farther out a net open by more is open for all of them.
const APART: f64 = 1e-6;

impl Closes {
    /// `n`'s, its ends no farther apart than `most` nor [`APART`]. `pay` is asked with the points of
    /// each block before it is read, for a net that closes exactly too.
    // perf: an open net costs one pair of points, or its end rows; every point is read, once an
    // axis, only where those are within `most` and not equal
    pub(crate) fn read<E>(
        n: &NurbsSurface<3>,
        most: f64,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Self, E> {
        let mut closes = Self::default();
        let slots = closes.exact.iter_mut().zip(&mut closes.rounded);
        for (axis, (exact, rounded)) in [ParamAxis::U, ParamAxis::V].into_iter().zip(slots) {
            // one with a period is read by that where it does not close exactly
            let free = n.period(axis).is_none();
            let most = if free { most.min(APART) } else { 0.0 };
            match closed_to_rounding(n, axis, most, &mut pay)? {
                Some(c) if c.exact => *exact = Some(c.length),
                Some(c) if free => *rounded = Some(c.length),
                _ => {}
            }
        }
        Ok(closes)
    }

    /// Those of `s` where its points are a net's ([`Surface::exact_net`]), paid from `budget`,
    /// `stop` asked before each block.
    pub(crate) fn paid(
        s: &Surface,
        most: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, Halt> {
        let Some(n) = s.exact_net() else {
            return Ok(Self::default());
        };
        Self::read(n, most, |points| charged(points, budget, stop))
    }

    /// The domain's length along `axis`, where the net closes along it.
    pub(crate) fn along(&self, axis: ParamAxis) -> Option<f64> {
        let k = usize::from(axis == ParamAxis::V);
        let of = |x: &[Option<f64>; 2]| x.get(k).copied().flatten();
        of(&self.exact).or_else(|| of(&self.rounded))
    }

    /// The one axis the net closes along, with its length: exactly, else to rounding. `None` where
    /// neither or both do.
    pub(crate) fn one(&self) -> Option<(ParamAxis, f64)> {
        let of = if self.exact == [None, None] {
            self.rounded
        } else {
            self.exact
        };
        match of {
            [Some(l), None] => Some((ParamAxis::U, l)),
            [None, Some(l)] => Some((ParamAxis::V, l)),
            _ => None,
        }
    }
}

/// The most the unit normals on the two sides of a cut may be apart for one support to run on
/// across it: the angle in radians up to which the offset takes an edge as smooth.
const CUT_NORMALS: f64 = 1e-4;

/// Whether the oriented tangent planes of `n` on the two sides of its cut across `axis`, where it
/// closes ([`closed_axis`]), are shown to be one to [`CUT_NORMALS`] all along the cut
/// ([`NurbsSurface::seam_normals_within`], the offset by 1 closing to that): a ball rolls on
/// across it. The partials across the cut alone do not say it, as
/// [`NurbsSurface::with_smooth_periods`] reads them: where they lean along the cut by far more
/// than they leave it, they are near each other over a right angle between the normals. A cut
/// that is not decided is not smooth here.
/// The net's walks for it, its patches and their poles, are paid first.
pub(crate) fn one_plane_at_cut(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let (p, q) = (
        n.knot_vector(ParamAxis::U).degree(),
        n.knot_vector(ParamAxis::V).degree(),
    );
    // a patch has `(p + 1) (q + 1)` poles, and no more patches than points
    charged((p + 1) * (q + 1) * n.points().points().len(), budget, stop)?;
    Ok(n.seam_normals_within(axis, 1.0, 2.0 * CUT_NORMALS)
        .unwrap_or(false))
}

/// Whole lengths moved per axis, with the lengths ([`scx_brep::pcurve::shifted`]'s `m` and
/// `periods`).
pub(crate) type Moves = ([f64; 2], [Option<f64>; 2]);

/// How a surface closes on itself, read once for all the places and pieces of a rail taken home on
/// it (row `PF11229`): the reads are walks of its net's end rows, and the allowance of a move
/// one of the whole net.
#[derive(Debug, Clone)]
pub(crate) struct Homing {
    closings: Closings,
    gap: Allowance,
}

/// [`home_gap`] of a support: not asked yet, or what it was.
#[derive(Debug, Clone, Copy)]
enum Allowance {
    Unread,
    Read(Option<f64>),
}

/// Control rows and knots a unit of work pays for: they are compared or added up, not evaluated.
const WALKED: usize = 16;

/// The work that pays for a walk of `n` control points or knots.
fn walk(n: usize) -> u64 {
    1 + (n / WALKED) as u64
}

/// `stop` asked, and a walk of `points` control points paid from `budget`.
fn charged(points: usize, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check()?;
    Ok(budget.charge(walk(points))?)
}

impl Homing {
    /// `s` read, each block of its walks paid, and `stop` asked, before it.
    pub(crate) fn of(s: &Surface, budget: &mut Budget, stop: &Stop) -> Result<Self, Halt> {
        Ok(Self {
            closings: closings(s, |points| charged(points, budget, stop))?,
            gap: Allowance::Unread,
        })
    }

    /// [`Self::of`] where no budget is at hand.
    pub(crate) fn read(s: &Surface) -> Self {
        let Ok(closings) = closings(s, |_| Ok::<_, Infallible>(()));
        Self {
            closings,
            gap: Allowance::Unread,
        }
    }

    /// `uv` moved by whole lengths into the domain along each axis the surface closes on, with the
    /// moves `m` and lengths that take it there (for [`scx_brep::pcurve::shifted`]), `None` for them
    /// where it is inside or the surface does not close; `None` for all where no whole number of
    /// lengths brings it inside: a rail there has no place on the face and is not written.
    pub(crate) fn home(&self, uv: Point2) -> Option<(Point2, Option<Moves>)> {
        let (mut at, mut m, mut lengths) = ([uv.x, uv.y], [0.0; 2], [None; 2]);
        for (closing, (x, (m, length))) in self
            .closings
            .iter()
            .zip(at.iter_mut().zip(m.iter_mut().zip(&mut lengths)))
        {
            let Some((_, l, d)) = closing else { continue };
            let (k, inside) = laps(*x, *l, *d)?;
            *x = inside;
            if k != 0.0 {
                (*m, *length) = (k, Some(*l));
            }
        }
        let moved = lengths.iter().any(Option::is_some);
        Some((Point2::new(at[0], at[1]), moved.then_some((m, lengths))))
    }

    /// `uv` taken home to be read there; where it stands if it has no place in the domain.
    pub(crate) fn place(&self, uv: Point2) -> Point2 {
        self.home(uv).map_or(uv, |x| x.0)
    }

    /// [`home_gap`] of `s`, which this was read of: walked once, paid and polled before.
    pub(crate) fn gap(
        &mut self,
        s: &Surface,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, Halt> {
        if let Allowance::Read(gap) = self.gap {
            return Ok(gap);
        }
        stop.check().map_err(|_| Halt::Stopped)?;
        if let Some(n) = s.exact_net() {
            // at most, for each axis: its knots twice, and the net's points four times over
            let axes = self.closings.iter().flatten();
            let work = axes.map(|&(axis, _, _)| {
                walk(2 * n.knot_vector(axis).knots().len() + 4 * n.points().points().len())
            });
            budget.charge(work.sum()).map_err(Halt::Exhausted)?;
        }
        let gap = home_gap(s, &self.closings);
        self.gap = Allowance::Read(gap);
        Ok(gap)
    }

    /// The one axis the surface closes on; `None` where it closes on neither, or both.
    fn one(&self) -> Option<(ParamAxis, f64, Extent1d)> {
        match self.closings {
            [Some(c), None] | [None, Some(c)] => Some(c),
            _ => None,
        }
    }
}

/// The whole lengths `l` that take `x` into `d`, with where they take it; `None` where none does.
///
/// Both the quotient and the place moved round, and either can hide which side of an end `x` comes
/// to: from the float after `-1`, `6` on is past `5` and rounds to it, though only `3` on is in
/// `[2, 5]`. The whole piece is moved by the number found here, so an end is told by the exact sum
/// ([`past`]). A place exactly on a joint of the copies comes to the end of `d` across from it: to
/// the far end from below, to the near one from above.
fn laps(x: f64, l: f64, d: Extent1d) -> Option<(f64, f64)> {
    if (d.min()..=d.max()).contains(&x) {
        return Some((0.0, x));
    }
    let (sign, most) = if x > d.max() {
        (-1.0, ((x - d.min()) / l).floor())
    } else {
        (1.0, ((d.max() - x) / l).floor())
    };
    let moves = [most, most - 1.0, most + 1.0]
        .into_iter()
        .filter(|k| k.is_finite() && *k >= 1.0)
        .map(|k| sign * k);
    // a place inside the ends is still inside them once rounded, so it is moved with one rounding
    let to = |k: f64| (k, fma(k, l, x));
    moves
        .clone()
        .find(|&k| past(x, k, l, d.min()) >= 0.0 && past(x, k, l, d.max()) <= 0.0)
        .map(to)
        // an offset's domain is its period rounded: a place in that rounding, between two copies
        .or_else(|| {
            (moves.clone().map(to)).find(|(_, at)| (d.min()..=d.max()).contains(at))
        })
        // so is a net's that closes to rounding: a place on a joint comes to within what the
        // length rounded by of the end across from it, and is at that end
        .or_else(|| {
            let (length, lost) = two_sum(d.max(), -d.min());
            let slack = if length == l { 2.0 * lost.abs() } else { 0.0 };
            moves.map(to).find_map(|(k, at)| {
                let end = at.clamp(d.min(), d.max());
                ((at - end).abs() <= slack).then_some((k, end))
            })
        })
}

/// How far `x + k l` is past `end`, its sign exact for `k` of one or two lengths (and any whose
/// product is), as for `x + k l` far from `end`.
fn past(x: f64, k: f64, l: f64, end: f64) -> f64 {
    let (p, lost) = two_prod(k, l);
    let (at, rest) = two_sum(x, p);
    // beside `end` the difference is exact, so what the sum lost is all that is left at it
    (at - end) + (rest + lost)
}

/// Per axis a surface closes on, u then v, that axis with its length and domain.
type Closings = [Option<(ParamAxis, f64, Extent1d)>; 2];

/// Each axis `s` closes on, u then v: a net closed both ways (a torus's) has two
/// ([`closed_on`] names the axis of one closed one way only).
fn closings<E>(s: &Surface, pay: impl FnMut(usize) -> Result<(), E>) -> Result<Closings, E> {
    if let Some(n) = s.exact_net() {
        let closes = Closes::read(n, APART, pay)?;
        return Ok([ParamAxis::U, ParamAxis::V].map(|axis| {
            let l = closes.along(axis)?;
            Some((axis, l, n.knot_vector(axis).domain()))
        }));
    }
    Ok(match closed_on(s) {
        Some(c) if c.0 == ParamAxis::U => [Some(c), None],
        c => [None, c],
    })
}

/// `uv` on `s` moved to `line`'s side of the cut: where `s` closes along `line`'s axis (0 for u,
/// 1 for v) and `uv` is at the other end of its domain than `line`'s value, by the whole length
/// between them. The two are one point of `s` in space; a face beside the cut holds only its own.
/// This picks the nearest copy for a seed, no more: a closed net that records no period need not
/// read the same a little past the cut and a little inside its other end, so what is solved from the
/// seed is still held to its place.
pub(crate) fn beside(s: &Homing, uv: Point2, line: (usize, f64)) -> Point2 {
    let (axis, value) = line;
    let mut at = [uv.x, uv.y];
    let length = s.closings.get(axis).copied().flatten().map(|c| c.1);
    if let (Some(l), Some(x)) = (length, at.get_mut(axis)) {
        *x += ((value - *x) / l).round() * l;
    }
    Point2::new(at[0], at[1])
}

/// The whole lengths that take `uv` to the copy of `s` that `near` is on, each axis `s` closes on
/// ([`closings`]) by itself; `None` where it is there already.
pub(crate) fn to_copy_of(s: &Homing, uv: Point2, near: Point2) -> Option<Moves> {
    let off = [near.x - uv.x, near.y - uv.y];
    let (mut m, mut lengths) = ([0.0; 2], [None; 2]);
    for ((closing, off), (m, length)) in s
        .closings
        .into_iter()
        .zip(off)
        .zip(m.iter_mut().zip(&mut lengths))
    {
        let Some((_, l, _)) = closing else { continue };
        let k = (off / l).round();
        if k != 0.0 && k.is_finite() {
            (*m, *length) = (k, Some(l));
        }
    }
    lengths.iter().any(Option::is_some).then_some((m, lengths))
}

/// Where pcurve `c`, over `over` and near its parameter `t`, crosses the line `s` is cut open
/// along (an end of its domain on the axis it closes on, or a whole length from one): `t`
/// itself where `s` does not close, `None` where it does and `c` does not cross the line
/// nearest its point at `t`. A rail split where it crosses a seam in space is a rounding of
/// that crossing off the line, and its piece would run past the domain's end by it.
pub(crate) fn at_cut(s: &Homing, c: &Curve2, over: Extent1d, t: f64) -> Option<f64> {
    let Some((axis, l, d)) = s.one() else {
        return Some(t);
    };
    let x = |t: f64| {
        let q = c.point(t);
        match axis {
            ParamAxis::U => q.x,
            ParamAxis::V => q.y,
        }
    };
    let cut = d.min() + ((x(t) - d.min()) / l).round() * l;
    let off = |t: f64| x(t) - cut;
    // the crossing is bracketed from `t` outward, each way at most to `over`'s end
    let mut h = over.length() * f64::EPSILON;
    let (mut lo, mut hi) = loop {
        let (a, b) = ((t - h).max(over.min()), (t + h).min(over.max()));
        if (off(a) <= 0.0) != (off(b) <= 0.0) {
            break (a, b);
        }
        if a == over.min() && b == over.max() || !h.is_finite() {
            return None;
        }
        h *= 2.0;
    };
    let below = off(lo) <= 0.0;
    loop {
        let m = 0.5 * (lo + hi);
        if !(lo < m && m < hi) {
            break;
        }
        if (off(m) <= 0.0) == below {
            lo = m;
        } else {
            hi = m;
        }
    }
    Some(if off(lo).abs() <= off(hi).abs() {
        lo
    } else {
        hi
    })
}

/// The axis `s` closes on, its length and its domain along it: that of a NURBS face or a round's
/// band whose net ([`Surface::exact_net`]) closes exactly ([`closed_axis`]), or an offset's whose
/// definition has a period along one axis (its base closing smoothly, research 88 `PF960`),
/// where a closed chamfer's support was a net of it unrolled ([`crate::trace`]). A round rolled once
/// about a circle keeps that net and states no period (row `PF11229`: the rail past its cut, traced
/// on the unrolled net, stayed a turn outside the face).
fn closed_on(s: &Surface) -> Option<(ParamAxis, f64, Extent1d)> {
    if let Some(n) = s.exact_net() {
        let (axis, l) = closed_axis(n)?;
        return Some((axis, l, n.knot_vector(axis).domain()));
    }
    match s {
        Surface::Procedural(p) if matches!(p.definition(), Definition::Offset(_)) => {
            let d = p.domain();
            let (axis, period, base) = match (d.u, d.v) {
                (ParamDomain::Periodic { period, base, .. }, v) if v.period().is_none() => {
                    (ParamAxis::U, period, base)
                }
                (u, ParamDomain::Periodic { period, base, .. }) if u.period().is_none() => {
                    (ParamAxis::V, period, base)
                }
                _ => return None,
            };
            Some((axis, period, Extent1d::new(base, base + period)?))
        }
        _ => None,
    }
}

/// A bound on the distance between an outer copy of `n` unrolled along `axis` (length
/// `l`, [`unrolled`]) at `u` and the face's surface at `u -+ L`; `0` where every shifted
/// knot is exact, `None` where a knot span is too short for the bound below.
///
/// Each shifted knot `k + L` is stored as `fl(k + L) = k + L + d` with `|d| <= e`, `e` the
/// largest two-sum error. Translating every knot by `L` moves the spline by `L` exactly, so
/// it is the stored knots against the knots `K + L` with the same homogeneous control
/// points `Q = (w P, w)`. At fixed `v` the `u` curve's points are convex combinations of
/// the rows, so the maxima below over the whole net hold for it. For `u` in span `mu` of
/// the stored knots, take `x` in the closure of span `mu` of `K + L`, `|x - u| <= e`.
/// De Boor's algorithm runs on span `mu` for both with every `alpha = A / D` in `[0, 1]`;
/// `A` moves by at most `2e` and `D >= h - 2e` (the shortest non-empty span `h`) by at
/// most `2e`, so `|d alpha| <= 4e / (h - 2e)`. Each of the `p` levels adds at most
/// `|d alpha|` times the net's diameter `2M` (`M` the largest `|Q|`), so the homogeneous
/// points differ by `E = 8 p e M / (h - 2e)`, and the points by `E (1 + R) / w_min` (`R`
/// the largest `|P|`, the weight at least `w_min`). Moving `x` back to `u` adds `e` times
/// the speed, at most `p D (1 + R) / (h w_min)` with `D` the largest step `|Q_i+1 - Q_i|`
/// along `axis` (the derivative's control points over spans at least `h`). The sum is
/// rounded outward by a relative `2^-40`, far above its few roundings.
///
/// Where a far end rounds outward, that last move of at most `e` can pass through the end the
/// copy shares with the wrapped face: the two's rows agree there exactly and the speed bound
/// holds on either side, so it counts the same. A place past the stored copies is no copy's, and
/// is checked apart.
///
/// Where `n` closes to rounding alone ([`closed_to_rounding`]) two more things move. `l` is
/// `b - a` rounded, so at a joint the stored knot `b` stands for `a + l`: that difference is one
/// of the `d`. And the copy's row at the joint is the middle copy's, which moves the surface by at
/// most [`NurbsSurface::row_swap_gap`], and once more for a move by `e` through the joint.
///
/// `M`, `D` and `w_min` are read from the homogeneous points scaled together by one exact power
/// of two, the largest of their numbers near 1 ([`scx_nurbs::homogeneous_near_one`]): weights
/// alike of `2^-600` are the same surface, and the squares of what they give are 0 (review
/// 1248T). Then `M` is at least 1, so what a sum loses below the least float is far under the
/// widening; `None` where the numbers do not scale so, or the bound itself is that small.
pub(crate) fn copy_gap(n: &NurbsSurface<3>, axis: ParamAxis, l: f64) -> Option<f64> {
    let kv = n.knot_vector(axis);
    let d = kv.domain();
    let mut e = 0.0_f64;
    let rows = n.row_swap_gap(axis)?;
    let rows = 2.0 * rows * (1.0 + fmath_tiny());
    // at the joints: what `l` lost, `0` for an exact length
    let (whole, lost) = two_sum(d.max(), -d.min());
    if whole != l {
        return None;
    }
    e = e.max(lost.abs());
    // the far ends round as an inner knot does (row PF6007: a face on the second turn of its
    // cylinder, `[L, 2 L]`, whose third turn's end is no double)
    let inner = (kv.knots().iter().copied()).filter(|k| d.min() < *k && *k < d.max());
    let moved = inner.flat_map(|k| [(k, l), (k, -l)]);
    for (k, y) in moved.chain([(d.min(), -l), (d.max(), l)]) {
        let s = k + y;
        let yv = s - k;
        let err = (k - (s - yv)) + (y - yv);
        e = e.max(err.abs());
    }
    if e == 0.0 {
        return Some(rows);
    }
    let shrink = 1.0 - fmath_tiny();
    let h = kv
        .knots()
        .windows(2)
        .filter_map(|w| match w {
            [a, b] if b > a => Some((b - a) * shrink),
            _ => None,
        })
        .fold(f64::INFINITY, f64::min);
    let gap = h - 2.0 * e;
    if gap.is_nan() || gap <= 2.0 * e {
        return None;
    }
    let p = f64::from(u32::try_from(kv.degree()).ok()?);
    let pts = n.points().points();
    // as stored: made again from `P` and `w` they round, which a step far from the origin loses
    let (points, weights) = match n.weights().zip(n.weighted_points()) {
        Some((w, x)) => scx_nurbs::homogeneous_near_one(x.points(), w.points())?,
        None => scx_nurbs::homogeneous_near_one(pts, &vec![1.0; pts.len()])?,
    };
    let hom: Vec<[f64; 4]> = (points.iter().zip(&weights))
        .map(|(&[x, y, z], &w)| [x, y, z, w])
        .collect();
    let m = hom.iter().fold(0.0_f64, |m, q| m.max(norm(q)));
    let r = pts.iter().fold(0.0_f64, |r, q| r.max(norm(q)));
    let w_min = weights.iter().copied().fold(f64::INFINITY, f64::min);
    let net = Net::new(n.points().nrows(), n.points().ncols(), hom).ok()?;
    let mut step = 0.0_f64;
    for i in 1..line_count(n, axis) {
        let (a, b) = (line(&net, axis, i - 1)?, line(&net, axis, i)?);
        for (x, y) in a.iter().zip(&b) {
            step = step.max(norm(&core::array::from_fn::<f64, 4, _>(|c| {
                y.get(c).copied().unwrap_or(0.0) - x.get(c).copied().unwrap_or(0.0)
            })));
        }
    }
    // the ratios first: `h w_min` may be below the least float where neither is
    let homog = 8.0 * p * (e / gap) * m;
    let moved = (e / h) * p * step;
    let total = (homog + moved) * (1.0 + r) / w_min * (1.0 + fmath_tiny());
    let total = if rows > 0.0 {
        (total + rows) * (1.0 + fmath_tiny())
    } else {
        total
    };
    (total.is_finite() && e / h >= RATIO).then_some(total)
}

/// The least part of a span a knot's rounding may be for [`copy_gap`]'s products of it to keep
/// their accuracy (`2^-900`, the products' other factors being at least a half).
const RATIO: f64 = f64::from_bits((1023 - 900) << 52);

/// The relative widening (`2^-40`) that covers a bound's few roundings.
fn fmath_tiny() -> f64 {
    1.0 / 1_099_511_627_776.0
}

/// The Euclidean length of `v`, rounded up by a relative `2^-40` above its own roundings.
fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt() * (1.0 + fmath_tiny())
}

/// [`copy_gap`] of the face surface `s` across the axis it closes on ([`closed_axis`]), `0`
/// for an offset closed by its definition ([`closed_on`]); `None` where `s` does not close or
/// the gap is not bounded.
fn home_gap(s: &Surface, closings: &Closings) -> Option<f64> {
    if let Some(n) = s.exact_net() {
        let gaps = closings.iter().copied().flatten();
        let mut all = None;
        for (axis, l, _) in gaps {
            all = Some(all.unwrap_or(0.0) + copy_gap(n, axis, l)?);
        }
        return all;
    }
    match s {
        // the face is read by its definition, whose period is exact: the copy the rail was
        // traced on is its support's, whose gap the rail's bound carries already
        // (`crate::trace`, research 88 `PF960`)
        Surface::Procedural(_) => closings.iter().flatten().next().map(|_| 0.0),
        _ => None,
    }
}

/// How many pieces [`past_copies`] cuts a rail into at most.
const CUTS: u32 = 4096;

/// How many roundings of the larger end of the copies [`past_copies`] charges a piece rather than cut it
/// further: about what the read of a cubic there rounds by (de Casteljau's six steps on four
/// controls, each way).
const ROUNDINGS: f64 = 64.0;

/// Row `PF7289`: a certified bound on how far `rail`, over `over`, stands from `face` where it
/// leaves the copies of `face`'s surface that `support` is ([`unrolled`]): `0` where it is proved
/// to stay on them, or `support` is not unrolled. `None` where no bound is found.
///
/// Past the last copy's end `support` is its end span's polynomial continued, no part of the face.
/// A rail there is named on the face a whole length back, past the other end `L` away, where the
/// two surfaces have the same point: so at `by` past the end they are apart by at most what each
/// moves over `by` from it ([`NurbsSurface::strip_shift_bound`]), the first continued, the second
/// within its copy. (How far the copies are from one another is [`copy_gap`]'s.)
///
/// The rail's own pieces are enclosed, not read at points: a cubic may leave between its knots and
/// come back. One whose enclosure is on the copies is done. Any other is halved, widest first,
/// until its enclosure is on the net across the axis and past the end by at most twice the
/// furthest the rail has been read past it, or by a rounding of the ends: an enclosure of a wide
/// piece is several times too wide, and beside a crossing no piece is seen on either side of it.
/// All that is not proved on the copies is charged, by its enclosure, those left when the cuts are
/// spent too.
// perf: one enclosure of each rail on an unrolled support, halved only where it is across an end
// of the copies, which no rail within a lap of its start is; each piece charged, and read at its
// middle too where it is not inside
pub(crate) fn past_copies(
    face: &Surface,
    support: &Surface,
    rail: &Curve2,
    over: Extent1d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Halt> {
    let Surface::Nurbs(n) = support else {
        return Ok(Some(0.0));
    };
    // most supports are the face's own net, no copies of it: told by the domains, no point read
    if let Some(own) = face.exact_net() {
        let longer = |axis| {
            let (own, all) = (own.knot_vector(axis).domain(), n.knot_vector(axis).domain());
            all.min() < own.min() && own.max() < all.max()
        };
        if ![ParamAxis::U, ParamAxis::V].into_iter().any(longer) {
            return Ok(Some(0.0));
        }
    }
    // the one axis the support is the face's copies along
    let copied = Homing::of(face, budget, stop)?
        .closings
        .into_iter()
        .flatten()
        .find(|(axis, _, own)| {
            let all = n.knot_vector(*axis).domain();
            all.min() < own.min() && own.max() < all.max()
        });
    let Some((axis, _, own)) = copied else {
        return Ok(Some(0.0));
    };
    let all = n.knot_vector(axis).domain();
    let side = match axis {
        ParamAxis::U => n.knot_vector(ParamAxis::V).domain(),
        ParamAxis::V => n.knot_vector(ParamAxis::U).domain(),
    };
    let read = |t: Ivl| {
        let p = rail.point_over(t);
        match axis {
            ParamAxis::U => (p.x, p.y),
            ParamAxis::V => (p.y, p.x),
        }
    };
    let past_ends = |x: Ivl| [Ivl::from(all.min()) - x, x - Ivl::from(all.max())];
    // per end, how far past it the rail goes at most, and the other parameter there
    let mut past: [Option<(f64, Ivl)>; 2] = [None; 2];
    // per end, twice the furthest a point of the rail is past it, at least a rounding of the ends
    let mut near = [ROUNDINGS * f64::EPSILON * all.min().abs().max(all.max().abs()); 2];
    let mut left = CUTS;
    let mut todo = std::collections::VecDeque::from([(over.min(), over.max())]);
    while let Some((a, b)) = todo.pop_front() {
        budget.charge(1)?;
        let (x, y) = read(Ivl::new(a, b));
        if x.lo >= all.min() && x.hi <= all.max() {
            continue;
        }
        let m = 0.5 * (a + b);
        for (near, at) in near.iter_mut().zip(past_ends(read(Ivl::from(m)).0)) {
            *near = near.max(2.0 * at.lo);
        }
        let beyond = past_ends(x);
        let settled = y.lo >= side.min()
            && y.hi <= side.max()
            && beyond.iter().zip(near).all(|(d, near)| d.hi <= near);
        if !settled && left > 0 && a < m && m < b {
            left -= 1;
            todo.extend([(a, m), (m, b)]);
            continue;
        }
        for (d, slot) in beyond.into_iter().zip(&mut past) {
            // one that is no number is past the end by any distance: no bound is found
            let hi = if d.hi.is_nan() { f64::INFINITY } else { d.hi };
            if hi > 0.0 {
                *slot = Some(slot.map_or((hi, y), |(by, w)| (by.max(hi), w.hull(y))));
            }
        }
    }
    let mut gap = 0.0;
    for (low, slot) in [true, false].into_iter().zip(past) {
        let Some((by, across)) = slot else { continue };
        if by >= own.length() {
            return Ok(None);
        }
        let strips = if low {
            [
                [(Ivl::from(all.min()) - Ivl::from(by)).lo, all.min()],
                [(Ivl::from(all.max()) - Ivl::from(by)).lo, all.max()],
            ]
        } else {
            [
                [all.max(), (Ivl::from(all.max()) + Ivl::from(by)).hi],
                [all.min(), (Ivl::from(all.min()) + Ivl::from(by)).hi],
            ]
        };
        for along in strips {
            let Ok(moved) = n.strip_shift_bound(axis, along, [across.lo, across.hi], by) else {
                return Ok(None);
            };
            gap += moved * (1.0 + fmath_tiny());
        }
    }
    Ok(Some(gap * (1.0 + fmath_tiny())))
}

/// The number of control lines across `axis`: rows for `U`, columns for `V`.
fn line_count(n: &NurbsSurface<3>, axis: ParamAxis) -> usize {
    match axis {
        ParamAxis::U => n.points().nrows(),
        ParamAxis::V => n.points().ncols(),
    }
}

/// Control line `i` across `axis` of `net`.
fn line<P: Copy>(net: &Net<P>, axis: ParamAxis, i: usize) -> Option<Vec<P>> {
    match axis {
        ParamAxis::U => net.row(i).map(<[P]>::to_vec),
        ParamAxis::V => net.column(i).map(|c| c.copied().collect()),
    }
}

/// `n` unrolled along `axis` (which it closes on, [`Closes`], with domain length `l`) into three
/// copies over `[a - L, b + L]`, the outer ones within [`copy_gap`] of it; `None` where that
/// gap is not bounded or the surface refuses the data.
pub(crate) fn unrolled(n: &NurbsSurface<3>, axis: ParamAxis, l: f64) -> Option<NurbsSurface<3>> {
    let kv = n.knot_vector(axis);
    let p = kv.degree();
    let d = kv.domain();
    let (a, b) = (d.min(), d.max());
    let inner: Vec<f64> = kv
        .knots()
        .iter()
        .copied()
        .filter(|k| a < *k && *k < b)
        .collect();
    let mut knots = Vec::with_capacity(3 * inner.len() + 4 * p + 2);
    knots.extend(core::iter::repeat_n(a - l, p + 1));
    for k in &inner {
        knots.push(*k - l);
    }
    knots.extend(core::iter::repeat_n(a, p));
    knots.extend(inner.iter().copied());
    knots.extend(core::iter::repeat_n(b, p));
    for k in &inner {
        knots.push(*k + l);
    }
    knots.extend(core::iter::repeat_n(b + l, p + 1));
    let knots = KnotVector::new(p, knots).ok()?;
    copy_gap(n, axis, l)?;
    // the middle copy's lines, all of them, and the outer ones' without theirs at the joints, the
    // homogeneous points as the face stores them (row `PF7982`)
    n.laid_about(axis, knots, 0..=2, 1)
}

/// [`unrolled`], its walks of the whole net paid first and `stop` asked: what [`copy_gap`] reads of
/// it, about four times over, and the three copies laid out.
pub(crate) fn unrolled_paid(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    l: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<NurbsSurface<3>>, Halt> {
    let points = n.points().points().len();
    charged(
        8 * points + 4 * n.knot_vector(axis).knots().len(),
        budget,
        stop,
    )?;
    Ok(unrolled(n, axis, l))
}

/// `wall` unrolled across its own seam over the knots `support` has, as a round whose rail runs over
/// that seam stores its support (module docs). `None` where that is not how `support` is laid out.
/// The control points are the wall's: how far they are from the support's the caller compares, since
/// a body moved twice has a wall moved twice and a support placed once.
#[must_use]
pub fn unrolled_like(wall: &NurbsSurface<3>, support: &NurbsSurface<3>) -> Option<NurbsSurface<3>> {
    let axes = [ParamAxis::U, ParamAxis::V];
    let long = |n: &NurbsSurface<3>, axis| n.knots(axis).len();
    axes.into_iter()
        .filter(|&axis| long(support, axis) > long(wall, axis))
        .filter_map(|axis| unrolled(wall, axis, closed_exactly(wall, axis)?))
        .find(|u| axes.iter().all(|&a| u.knots(a) == support.knots(a)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::budget::Exhausted;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::round_up;
    use scx_num::vector2d::Vec2;
    use scx_nurbs::Approach;

    /// A bicubic tube: a closed u ring of control rows (the last the first), two v rows.
    fn ring(shift: f64) -> NurbsSurface<3> {
        let ring = [
            [5.0, 0.0],
            [5.0, 5.0],
            [-5.0, 5.0],
            [-5.0, 0.0],
            [-5.0, -5.0],
            [5.0, -5.0],
            [5.0, 0.0],
        ];
        let mut pts = Vec::new();
        for [x, y] in ring {
            for z in [0.0, 4.0] {
                pts.push([x, y, z]);
            }
        }
        let u = KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0]
                .into_iter()
                .map(|k| k + shift)
                .collect(),
        )
        .unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        NurbsSurface::new(u, v, Net::new(7, 2, pts).unwrap(), None).unwrap()
    }

    #[test]
    fn an_unrolled_ring_is_the_ring_translated_by_its_length_on_each_copy() {
        let n = ring(0.0);
        let (axis, l) = closed_axis(&n).unwrap();
        assert_eq!((axis, l), (ParamAxis::U, 4.0));
        let w = unrolled(&n, axis, l).unwrap();
        assert_eq!(w.knot_vector(ParamAxis::U).domain().min(), -4.0);
        assert_eq!(w.knot_vector(ParamAxis::U).domain().max(), 8.0);
        for i in 0..=32 {
            let u = 0.125 * f64::from(i);
            for v in [0.0, 0.3, 1.0] {
                let at = n.point([u, v], [Approach::Above; 2]).unwrap();
                for c in [-4.0, 0.0, 4.0] {
                    let got = w.point([u + c, v], [Approach::Above; 2]).unwrap();
                    // `u + c` itself rounds, so the points agree to rounding only
                    let gap = (0..3).map(|i| (got[i] - at[i]).abs()).fold(0.0, f64::max);
                    assert!(gap < 1e-12, "u {u} copy {c}: {gap}");
                }
            }
        }
    }

    #[test]
    fn a_wall_is_told_from_its_unrolled_support_and_no_other() {
        let n = ring(0.0);
        let (axis, l) = closed_axis(&n).unwrap();
        let on = unrolled(&n, axis, l).unwrap();
        assert_eq!(unrolled_like(&n, &on).as_ref(), Some(&on));
        // not the wall itself, nor the wall as a support of its support
        assert!(unrolled_like(&n, &n).is_none() && unrolled_like(&on, &n).is_none());
        // nor the same ring over other knots
        assert!(unrolled_like(&ring(0.5), &on).is_none());
    }

    /// A closed wall 50 high over one span of degree 5, its first leg leaning along the cut by
    /// 10 for 0.0005 off it, its last leg `last`.
    fn leaning(last: [f64; 3]) -> NurbsSurface<3> {
        let u = KnotVector::new(5, [[0.0; 6], [1.0; 6]].concat()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let end = [0.0; 3];
        let before = last.map(|x| 0.0 - x);
        let rows = [
            end,
            [0.0005, 0.0, 10.0],
            [2.0, 0.0, 0.0],
            [0.0, -2.0, 0.0],
            before,
            end,
        ];
        let pts = rows
            .iter()
            .flat_map(|p| [0.0, 50.0].map(|z| [p[0], p[1], p[2] + z]))
            .collect();
        NurbsSurface::new(u, v, Net::new(6, 2, pts).unwrap(), None).unwrap()
    }

    /// Row `PF7311`: the legs of the two sides are within 1e-4 of each other's length, and the
    /// normals at a right angle: a crease, whichever parameter closes. The same wall with its
    /// last leg as its first is smooth, and so is a ball's image, whose cut ends at its poles.
    #[test]
    fn a_crease_whose_legs_lean_along_the_cut_is_not_one_plane() {
        let ten = scx_num::units::Length::from_mm(10.0);
        let ball = scx_surface::Sphere::new(Frame::WORLD, ten, Sense::Forward).unwrap();
        let over = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let ball = ball.to_nurbs(&over).unwrap();
        for (n, smooth) in [
            (leaning([0.0, 0.0005, 10.0]), false),
            (leaning([0.0005, 0.0, 10.0]), true),
            (ball, true),
        ] {
            for n in [n.swapped(), n] {
                let (axis, _) = closed_axis(&n).unwrap();
                let one = one_plane_at_cut(&n, axis, &mut Budget::unlimited(), &Stop::new());
                assert_eq!(one, Ok(smooth), "{axis:?}");
                // what the partials alone say
                let said = std::sync::Arc::new(n).with_smooth_periods();
                assert!(said.period(axis).is_some(), "{axis:?}");
            }
        }
    }

    /// `n`, the last point of its last row moved along x by `by`.
    fn opened(n: &NurbsSurface<3>, by: impl Fn(f64) -> f64) -> NurbsSurface<3> {
        let mut pts = n.points().points().to_vec();
        if let Some(p) = pts.last_mut() {
            p[0] = by(p[0]);
        }
        NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            Net::new(7, 2, pts).unwrap(),
            None,
        )
        .unwrap()
    }

    /// How `n` closes, its walks unpaid.
    fn closes(n: &NurbsSurface<3>) -> Closes {
        let Ok(closes) = Closes::read(n, 1e-6, |_| Ok::<_, Infallible>(()));
        closes
    }

    /// Row `PF12844`: a ring open by a bit, or by a good thousand of them, and one whose
    /// length is no exact difference (`[0.1, 4.1]`), close to rounding: the middle copy is the ring
    /// itself to the bit, and an outer one within the gap stated, which is no less than the rows'.
    #[test]
    fn a_ring_that_closes_to_rounding_is_unrolled_within_its_copy_gap() {
        let bit = |x: f64| f64::from_bits(x.to_bits() + 1);
        for (n, open) in [
            (opened(&ring(0.0), bit), 8e-16),
            (opened(&ring(0.0), |x| x + 3e-13), 2.9e-13),
            (ring(0.1), 0.0),
            (opened(&ring(0.1), bit), 8e-16),
        ] {
            assert_eq!(closes(&n).exact, [None; 2]);
            let (axis, len) = closes(&n).one().unwrap();
            assert_eq!(axis, ParamAxis::U);
            let gap = copy_gap(&n, axis, len).unwrap();
            assert!(gap >= open && gap < 2.5 * open + 1e-12, "{gap} for {open}");
            let w = unrolled(&n, axis, len).unwrap();
            let d = n.knot_vector(axis).domain();
            for i in 0..=64 {
                let u = d.min() + d.length() * f64::from(i) / 64.0;
                for v in [0.0, 0.5, 1.0] {
                    for side in [Approach::Above, Approach::Below] {
                        let at = n.point([u, v], [side; 2]).unwrap();
                        assert_eq!(w.point([u, v], [side; 2]).unwrap(), at, "u {u}");
                        for c in [-len, len] {
                            let got = w.point([u + c, v], [side; 2]).unwrap();
                            let d = (0..3).map(|i| (got[i] - at[i]) * (got[i] - at[i]));
                            let d = d.sum::<f64>().sqrt();
                            assert!(d <= gap + 1e-13, "u {u} copy {c}: {d} > {gap}");
                        }
                    }
                }
            }
        }
    }

    /// Open by more than rounding it does not close, and with a period it records the period reads
    /// it: neither is unrolled.
    #[test]
    fn a_ring_open_by_more_than_rounding_or_with_its_period_is_not_unrolled() {
        for by in [1e-6, 5e-9, 1e-11] {
            assert!(closes(&opened(&ring(0.0), |x| x + by)).one().is_none());
        }
        let bit = opened(&ring(0.0), |x| f64::from_bits(x.to_bits() + 1));
        assert!(
            closes(&bit.with_period(ParamAxis::U).unwrap())
                .one()
                .is_none()
        );
    }

    /// Row `PF12844`: a stop or a spent grant ends the reading of a net that may close to rounding
    /// with its own cause; with the grant it takes it is read. So does one open past the first points of its
    /// end rows; one open there takes none.
    #[test]
    fn a_net_s_closing_is_read_within_the_grant() {
        let bit = opened(&ring(0.0), |x| f64::from_bits(x.to_bits() + 1));
        let on = |n: NurbsSurface<3>| Surface::Nurbs(std::sync::Arc::new(n));
        let read = |s: &Surface, grant: u64, stop: &Stop| {
            Closes::paid(s, 1e-6, &mut Budget::new(grant), stop)
        };
        let spent = |limit| Err(Halt::Exhausted(Exhausted { limit }));
        let (go, stopped) = (Stop::new(), Stop::new());
        stopped.set();
        // one that closes exactly is paid for as well
        let exact = on(ring(0.0));
        assert_eq!(read(&exact, 0, &go), spent(0));
        assert_eq!(read(&exact, 100, &stopped), Err(Halt::Stopped));
        assert!(read(&exact, 100, &go).unwrap().one().is_some());
        let (near, late) = (on(bit), on(opened(&ring(0.0), |x| x + 1.0)));
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let sheet = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]].map(|[x, y]| [x, y, 0.0]);
        let sheet = Net::new(2, 2, sheet.to_vec()).unwrap();
        let open = on(NurbsSurface::new(line(), line(), sheet, None).unwrap());
        assert_eq!(read(&near, 0, &go), spent(0));
        assert_eq!(read(&near, 2, &go), spent(2));
        assert_eq!(read(&near, 100, &stopped), Err(Halt::Stopped));
        assert!(read(&near, 100, &go).unwrap().one().is_some());
        assert_eq!(read(&late, 0, &go), spent(0));
        assert_eq!(read(&late, 100, &go), Ok(Closes::default()));
        assert_eq!(read(&open, 0, &stopped), Ok(Closes::default()));
    }

    /// A place on a joint of the copies of a ring whose length rounds comes to the end across
    /// from it, whichever way the length rounded.
    #[test]
    fn a_joint_of_a_ring_whose_length_rounds_comes_home() {
        for shift in [0.1, 0.3, 0.7, 1.1, -0.1, -7.3] {
            let n = ring(shift);
            let d = n.knot_vector(ParamAxis::U).domain();
            let homing = Homing::read(&Surface::Nurbs(std::sync::Arc::new(n)));
            for (x, near) in [
                (d.min() - 4.0, d.min()),
                (d.max() + 4.0, d.max()),
                (d.max() + 1.0, d.min() + 1.0),
                (d.min() - 1.0, d.max() - 1.0),
            ] {
                let (at, _) = homing.home(Point2::new(x, 0.5)).unwrap();
                assert!(
                    (d.min()..=d.max()).contains(&at.x),
                    "{shift}: {x} to {}",
                    at.x
                );
                let off = (at.x - near).abs();
                assert!(
                    off < 1e-14 || (off - 4.0).abs() < 1e-14,
                    "{shift}: {x} to {}",
                    at.x
                );
            }
        }
    }

    /// A ring on knots whose moves by its length round (thirds of a turn of length `l`).
    fn thirds(l: f64) -> NurbsSurface<3> {
        let n = ring(0.0);
        let k = [
            0.0,
            0.0,
            0.0,
            0.0,
            l / 3.0,
            0.5 * l,
            2.0 * l / 3.0,
            l,
            l,
            l,
            l,
        ];
        NurbsSurface::new(
            KnotVector::new(3, k.to_vec()).unwrap(),
            n.knot_vector(ParamAxis::V).clone(),
            n.points().clone(),
            None,
        )
        .unwrap()
    }

    /// Row `PF11229` (t2 1365O): every place on the copies is taken into the face's own domain, by a
    /// joint of the copies too. On `[0, 3]` the float after `-3` was taken two lengths on, to
    /// `3.0000000000000004`: the quotient rounds to 2.
    #[test]
    fn a_place_beside_a_joint_of_the_copies_comes_home_inside() {
        for l in [3.0, core::f64::consts::TAU, 0.1] {
            let s = Surface::Nurbs(std::sync::Arc::new(thirds(l)));
            let homing = Homing::read(&s);
            let home = |x: f64| homing.home(Point2::new(x, 0.5)).unwrap();
            let lengths = |x: f64| home(x).1.map_or(0.0, |(m, _)| m[0]);
            // what is inside, its ends too, stays
            for x in [0.0, 0.25 * l, l] {
                assert_eq!(home(x), (Point2::new(x, 0.5), None), "{l}: {x}");
            }
            // each joint, the floats beside it, and the middles of the outer copies
            for (x, m) in [
                (-l, 2.0),
                ((-l).next_up(), 1.0),
                (-0.5 * l, 1.0),
                (0.0_f64.next_down(), 1.0),
                (l.next_up(), -1.0),
                (1.5 * l, -1.0),
                ((2.0 * l).next_down(), -1.0),
                (2.0 * l, -2.0),
            ] {
                assert_eq!(lengths(x), m, "{l}: {x:e}");
                let (at, moved) = home(x);
                assert!((0.0..=l).contains(&at.x), "{l}: {x:e} to {:e}", at.x);
                assert_eq!(at.y, 0.5);
                // the curve is moved by the same lengths
                let (m, periods) = moved.unwrap();
                let row = scx_curve::Line2::new(Point2::new(x, 0.0), Vec2::new(0.0, 1.0)).unwrap();
                let row = scx_brep::pcurve::shifted(&Curve2::Line(row), m, periods).unwrap();
                assert!((row.point(0.5).x - at.x).abs() <= 2.0 * f64::EPSILON * l);
            }
            // no number of lengths takes these inside: a write refuses them
            for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, f64::MAX] {
                assert_eq!(homing.home(Point2::new(x, 0.5)), None, "{l}: {x}");
                let at = homing.place(Point2::new(x, 0.5)).x;
                assert_eq!(at.to_bits(), x.to_bits());
            }
        }
    }

    /// Row `PF11229` (t2 1366L): off zero the place moved rounds too, on to an end it is past. Told by
    /// the rounded place, a rail in the outer copy beside a joint was moved two lengths and not one.
    #[test]
    fn a_place_that_rounds_on_to_an_end_goes_to_the_copy_beside() {
        let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        for (d, x, to) in [
            (over(2.0, 5.0), (-1.0_f64).next_up(), (1.0, 2.0)),
            (over(-5.0, -2.0), 1.0_f64.next_down(), (-1.0, -2.0)),
            (over(3.0, 6.0), 1e-16, (1.0, 3.0)),
            // the joints themselves: to the end across
            (over(2.0, 5.0), -1.0, (2.0, 5.0)),
            (over(-5.0, -2.0), 1.0, (-2.0, -5.0)),
            // and past them, in the copy beyond
            (over(2.0, 5.0), (-1.0_f64).next_down(), (2.0, 5.0)),
        ] {
            assert_eq!(laps(x, 3.0, d), Some(to), "{d:?}: {x:e}");
        }
        // the whole piece goes with its middle, which is beside the joint here
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
        let v = [0.0, 1.0 / 6.0, 0.5, 5.0 / 6.0, 1.0];
        let u = [1e-16, 1e-16, 1e-16, 1e-16, 1.0];
        let pts = u.into_iter().zip(v).map(|(u, v)| [u, v]).collect();
        let rail = scx_nurbs::NurbsCurve::new(KnotVector::new(3, knots).unwrap(), pts, None);
        let rail = Curve2::Nurbs(std::sync::Arc::new(rail.unwrap()));
        let (m, _) = laps(rail.point(0.5).x, 3.0, over(3.0, 6.0)).unwrap();
        let on = scx_brep::pcurve::shifted(&rail, [m, 0.0], [Some(3.0), None]).unwrap();
        assert_eq!([0.0, 0.5, 1.0].map(|t| on.point(t).x), [3.0, 3.0, 4.0]);
    }

    /// Row `PF11229` (t2 1365O): a run over both joints of the copies, cut there, is three pieces
    /// each of which lies on the face where it is taken home, the one that ends on the cut by its
    /// middle and not its end. A run on by a whole length more is refused by the guard.
    #[test]
    fn a_run_over_both_joints_comes_home_piece_by_piece() {
        let l = core::f64::consts::TAU;
        let own = thirds(l);
        let net = unrolled(&own, ParamAxis::U, l).unwrap();
        let (face, support) = (
            Surface::Nurbs(std::sync::Arc::new(own)),
            Surface::Nurbs(std::sync::Arc::new(net)),
        );
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut homing = Homing::of(&face, &mut budget, &stop).unwrap();
        let gap = homing.gap(&face, &mut budget, &stop).unwrap().unwrap();
        let rail = Curve2::Line(
            scx_curve::Line2::new(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0)).unwrap(),
        );
        for ([a, b], m) in [
            ([-0.75 * l, 0.0], 1.0),
            ([0.0, l], 0.0),
            ([l, 1.75 * l], -1.0),
        ] {
            let moved = homing.home(rail.point(0.5 * (a + b))).unwrap().1;
            assert_eq!(moved.map_or(0.0, |x| x.0[0]), m);
            let on = moved.map_or(Some(rail.clone()), |(m, periods)| {
                scx_brep::pcurve::shifted(&rail, m, periods)
            });
            let on = on.unwrap();
            for i in 0..=16 {
                let t = a + (b - a) * f64::from(i) / 16.0;
                let off = (face.point(on.point(t)) - support.point(rail.point(t))).length();
                assert!(off <= gap + 1e-13, "{t}: {off:e} past {gap:e}");
            }
        }
        let mut past = |a: f64, b: f64| {
            let over = Extent1d::new(a, b).unwrap();
            past_copies(&face, &support, &rail, over, &mut budget, &stop).unwrap()
        };
        assert_eq!(past(-0.75 * l, 1.75 * l), Some(0.0));
        assert_eq!(past(0.0, 3.0 * l), None);
    }

    /// Row `PF11229` (t2 1365O): the walks of a long band are paid and polled before they are
    /// made, and made once however many pieces are taken home.
    #[test]
    fn a_long_bands_walks_are_paid_for_once() {
        let rows = 4001_usize;
        let l = core::f64::consts::TAU;
        let mut pts = Vec::with_capacity(2 * rows);
        for i in 0..rows {
            let t = l * (i % (rows - 1)) as f64 / (rows - 1) as f64;
            let (s, c) = fmath::sin_cos(t);
            pts.extend([[c, s, 0.0], [c, s, 1.0]]);
        }
        let inner = (0..rows).map(|i| l * i as f64 / (rows - 1) as f64);
        let u = [0.0].into_iter().chain(inner).chain([l]).collect();
        let u = KnotVector::new(1, u).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = NurbsSurface::new(u, v, Net::new(rows, 2, pts).unwrap(), None).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(net));
        let stop = Stop::new();

        // its end rows are two points long: a block of them tells that it closes
        assert!(Homing::of(&s, &mut Budget::new(2), &stop).is_err());
        let mut budget = Budget::new(1_000);
        let mut homing = Homing::of(&s, &mut budget, &stop).unwrap();
        assert!(matches!(
            homing.gap(&s, &mut budget, &stop),
            Err(Halt::Exhausted(_))
        ));
        let mut budget = Budget::unlimited();
        let stopped = Stop::new();
        stopped.set();
        assert_eq!(homing.gap(&s, &mut budget, &stopped), Err(Halt::Stopped));
        // refused is not remembered as an answer; an answer is, and costs nothing more
        let gap = homing.gap(&s, &mut budget, &stop).unwrap().unwrap();
        assert!(gap > 0.0 && gap < 1e-9, "{gap:e}");
        let again = homing.gap(&s, &mut Budget::new(0), &stopped).unwrap();
        assert_eq!(again, Some(gap));
    }

    #[test]
    fn a_ring_whose_knots_round_when_moved_is_unrolled_within_its_copy_gap() {
        let l = 2.0 * core::f64::consts::PI;
        let n = thirds(l);
        let (axis, len) = closed_axis(&n).unwrap();
        assert_eq!(len, l);
        let gap = copy_gap(&n, axis, len).unwrap();
        // a knot rounds when moved, so the gap is not zero, yet it is at rounding level
        assert!(gap > 0.0 && gap < 1e-11, "{gap}");
        let w = unrolled(&n, axis, len).unwrap();
        for i in 0..=64 {
            let u = l * f64::from(i) / 64.0;
            for v in [0.0, 0.5, 1.0] {
                let at = n.point([u, v], [Approach::Above; 2]).unwrap();
                for c in [-len, len] {
                    let got = w.point([u + c, v], [Approach::Above; 2]).unwrap();
                    let d = (0..3)
                        .map(|i| (got[i] - at[i]) * (got[i] - at[i]))
                        .sum::<f64>()
                        .sqrt();
                    // the gap, the move `u + c`'s own rounding (times the speed) and the
                    // two evaluations' rounding
                    assert!(d <= gap + 1e-12, "u {u} copy {c}: {d} > {gap}");
                }
            }
        }
    }

    /// Row PF6007: a net on the second turn of its parameter, whose third turn ends at no double, is
    /// unrolled, its copies within the gap stated, as those on the turns beside it are.
    #[test]
    fn a_ring_whose_far_end_rounds_when_moved_is_unrolled_within_its_copy_gap() {
        let l = 10.0 * core::f64::consts::PI;
        let tube = scx_surface::Cylinder::new(
            Frame::WORLD,
            scx_num::units::Length::from_mm(5.0),
            Sense::Forward,
        )
        .unwrap();
        for (turn, exact) in [(0.0, true), (1.0, false), (-1.0, true)] {
            let (lo, hi) = (turn * l, turn * l + l);
            let over = scx_num::extent2d::Extent2d::from_bounds(lo, 0.0, hi, 3.0).unwrap();
            let n = tube.to_nurbs(&over).unwrap();
            let (axis, len) = closed_axis(&n).unwrap();
            let gap = copy_gap(&n, axis, len).unwrap();
            assert_eq!((hi + len) - hi == len, exact, "turn {turn}");
            assert!(gap > 0.0 && gap < 1e-11, "turn {turn}: {gap}");
            let w = unrolled(&n, axis, len).unwrap();
            for i in 0..=64 {
                let u = lo + len * f64::from(i) / 64.0;
                let at = n.point([u, 1.0], [Approach::Above; 2]).unwrap();
                for c in [-len, 0.0, len] {
                    let got = w.point([u + c, 1.0], [Approach::Above; 2]).unwrap();
                    let d = (0..3)
                        .map(|i| (got[i] - at[i]) * (got[i] - at[i]))
                        .sum::<f64>()
                        .sqrt();
                    assert!(d <= gap + 1e-13, "turn {turn} u {u} copy {c}: {d} > {gap}");
                }
            }
        }
    }

    /// Row `PF7982`: every copy is the face's own surface where its numerators are not its points
    /// times their weights. A square tube at `C = 2^40` over weights 1.5, the numerators `1.5 (C +
    /// x) + d` with `d = 2^-12`, a float's spacing there: the points are stored rounded, so
    /// numerators made of them again are `d` off, and the copies, the middle one too, were `2 d /
    /// 3` (1.6e-4 mm) from the face with no gap stated.
    #[test]
    fn the_copies_hold_the_face_s_homogeneous_points() {
        let (far, step) = (1_099_511_627_776.0_f64, 1.0 / 4096.0);
        let ring = [[0.0, 0.0], [8.0, 0.0], [8.0, 8.0], [0.0, 8.0], [0.0, 0.0]];
        let rows: Vec<[f64; 3]> = (ring.iter())
            .flat_map(|[x, y]| [0.0, 1.0].map(|z| [1.5 * (far + x) + step, 1.5 * y, 1.5 * z]))
            .collect();
        let n = NurbsSurface::from_homogeneous(
            KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(5, 2, rows).unwrap(),
            Net::new(5, 2, vec![1.5; 10]).unwrap(),
        )
        .unwrap();
        // the control: made again from the points and the weights it is another surface
        let again = NurbsSurface::new(
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
            n.points().clone(),
            n.weights().cloned(),
        )
        .unwrap();
        let x = |s: &NurbsSurface<3>, i: usize| s.weighted_points().unwrap().get(i, 0).unwrap()[0];
        assert_eq!((x(&n, 0) - x(&again, 0)).abs(), step);

        for (n, axis) in [(n.clone(), ParamAxis::U), (n.swapped(), ParamAxis::V)] {
            let (on, l) = closed_axis(&n).unwrap();
            assert_eq!((on, l), (axis, 1.0));
            assert_eq!(copy_gap(&n, axis, l), Some(0.0));
            let w = unrolled(&n, axis, l).unwrap();
            let own = line_count(&n, axis) - 1;
            for i in 0..=3 * own {
                let from = if i == 0 { 0 } else { (i - 1) % own + 1 };
                let of = |s: &NurbsSurface<3>, i: usize| {
                    let x = line(s.weighted_points().unwrap(), axis, i).unwrap();
                    (x, line(s.points(), axis, i).unwrap())
                };
                assert_eq!(of(&w, i), of(&n, from), "{axis:?} {i}");
            }
        }
    }

    /// Review 1248T: the bound does not see the scale of the weights. The closed triangle (0, 0),
    /// (100, 0), (0, 100) whose first knot `h = 2^-32 + 2^-53` rounds when moved by the period 1:
    /// at `1 + 2^-33` the copy is `50 - 50 / (1 + 2^-21)` from the face, 2.38e-5 mm. Every weight
    /// 2^-600 is the same surface; the squares of its numerators are 0, and so was the bound.
    #[test]
    fn a_copy_s_gap_is_the_same_at_any_scale_of_the_weights() {
        let two = |k: i64| scx_num::rational::scale_by_pow2(1.0, k);
        let points: Vec<[f64; 3]> = [[0.0, 0.0], [100.0, 0.0], [0.0, 100.0], [0.0, 0.0]]
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 7.0]])
            .collect();
        let h = two(-32) + two(-53);
        let net = |w: Option<f64>| {
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, h, 0.5, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(4, 2, points.clone()).unwrap(),
                w.map(|w| Net::new(4, 2, vec![w; 8]).unwrap()),
            )
            .unwrap()
        };
        let truth = 50.0 - 50.0 / (1.0 + two(-21));
        assert!(truth > 2.38e-5);
        let one = copy_gap(&net(None), ParamAxis::U, 1.0).unwrap();
        for w in [
            None,
            Some(1.0),
            Some(two(-600)),
            Some(two(-1000)),
            Some(two(600)),
        ] {
            let n = net(w);
            for (n, axis) in [(n.clone(), ParamAxis::U), (n.swapped(), ParamAxis::V)] {
                assert_eq!(closed_axis(&n), Some((axis, 1.0)));
                let gap = copy_gap(&n, axis, 1.0).unwrap();
                assert_eq!(gap, one, "{w:?} {axis:?}");
                assert_eq!(
                    {
                        let s = Surface::Nurbs(std::sync::Arc::new(n.clone()));
                        home_gap(&s, &Homing::read(&s).closings)
                    },
                    Some(gap)
                );
                let long = unrolled(&n, axis, 1.0).unwrap();
                let at = |s: &NurbsSurface<3>, t: f64| {
                    let uv = match axis {
                        ParamAxis::U => [t, 0.3],
                        ParamAxis::V => [0.3, t],
                    };
                    s.point(uv, [Approach::Above; 2]).unwrap()
                };
                let (a, b) = (at(&long, 1.0 + two(-33)), at(&n, two(-33)));
                let off = norm(&[a[0] - b[0], a[1] - b[1], a[2] - b[2]]);
                assert!((off - truth).abs() <= 1e-12, "{w:?} {axis:?}: {off}");
                // its formula with M, R and D here is (8 x 100.3 + 141.5) x 101 / 50 of the truth
                assert!(
                    off <= gap && gap <= 2000.0 * off,
                    "{w:?} {axis:?}: {off} {gap}"
                );
            }
        }
    }

    #[test]
    fn a_ring_on_exact_knots_has_no_copy_gap() {
        let n = ring(0.0);
        assert_eq!(copy_gap(&n, ParamAxis::U, 4.0), Some(0.0));
    }

    /// [`ring`] with a kink at its seam, on weights or not, closing along `axis`: continued past
    /// its end it parts from itself a length back by the first power of the distance (`ring`,
    /// smooth there, only by the square).
    fn turned(axis: ParamAxis, weighted: bool) -> NurbsSurface<3> {
        let n = ring(0.0);
        let mut bent = n.points().points().to_vec();
        for p in &mut bent[10..12] {
            p[0] = 7.0;
        }
        let bent = Net::new(7, 2, bent).unwrap();
        let row = [1.0, 0.8, 0.9, 1.1, 0.7, 0.8, 1.0];
        let w =
            weighted.then(|| Net::new(7, 2, row.iter().flat_map(|&w| [w, w]).collect()).unwrap());
        let (u, v) = (
            n.knot_vector(ParamAxis::U).clone(),
            n.knot_vector(ParamAxis::V).clone(),
        );
        match axis {
            ParamAxis::U => NurbsSurface::new(u, v, bent, w).unwrap(),
            ParamAxis::V => {
                fn across<P: Copy>(m: &Net<P>) -> Net<P> {
                    let mut out = Vec::new();
                    for j in 0..m.ncols() {
                        out.extend(m.column(j).unwrap().copied());
                    }
                    Net::new(m.ncols(), m.nrows(), out).unwrap()
                }
                NurbsSurface::new(v, u, across(&bent), w.as_ref().map(across)).unwrap()
            }
        }
    }

    /// Row `PF7289` (t2 1229R): the guard reads the rail's own cubics over the rail's run, not
    /// its knots. The control: a cubic whose controls along the closed axis are
    /// `U + a [-1, 5/3, 5/3, -1]` past the last copy's end `U`, the other parameter linear. It is
    /// `U + a (8 s (1 - s) - 1)`: inside by `a` at both ends, outside by `a` half way. Along `u`
    /// and `v`, past the last copy's end and the first's, with weights and without, as the first
    /// piece of the rail and as the second (a closing piece follows its spans so,
    /// [`scx_surface::blend::rail_curve_closed`]).
    #[test]
    fn a_rail_that_leaves_the_copies_between_its_knots_is_charged_what_it_leaves_by() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            for weighted in [false, true] {
                let own = turned(axis, weighted);
                let (on, l) = closed_axis(&own).unwrap();
                assert_eq!((on, l), (axis, 4.0));
                let net = unrolled(&own, axis, l).unwrap();
                let (face, support) = (
                    Surface::Nurbs(std::sync::Arc::new(own)),
                    Surface::Nurbs(std::sync::Arc::new(net)),
                );
                for high in [true, false] {
                    for second in [false, true] {
                        rail_cases((&face, &support), axis, high, second);
                    }
                }
            }
        }
    }

    /// Row `PF7289` (t2 1235M): a net's row 1e-6 off its support takes the closed form of the row
    /// under it, whose gap is left to be read at the insert; the rail also passes the last copy's
    /// end by 1e-12. Its record holds both, not the second alone, and a gap that was measured is
    /// not measured again.
    #[test]
    fn a_closed_form_past_the_copies_is_charged_its_own_gap_too() {
        use crate::geom::charged;
        use scx_curve::Curve;
        use scx_num::budget::Stop;
        use scx_num::units::Resolution;
        use scx_surface::{Standing, pcurve_standing};
        use std::sync::Arc;

        for weighted in [false, true] {
            let own = turned(ParamAxis::U, weighted);
            let net = unrolled(&own, ParamAxis::U, 4.0).unwrap();
            let row = net.iso(ParamAxis::V, 0.5).unwrap();
            let moved = row.points().iter().map(|p| [p[0] + 1e-6, p[1], p[2]]);
            let weights = row.weights().map(<[f64]>::to_vec);
            let row =
                scx_nurbs::NurbsCurve::new(row.knot_vector().clone(), moved.collect(), weights);
            let curve = Curve::Nurbs(Arc::new(row.unwrap()));
            let (face, support) = (Surface::Nurbs(Arc::new(own)), Surface::Nurbs(Arc::new(net)));
            let on = Extent1d::new(5.0, 8.0).unwrap();
            let (pc, standing) =
                pcurve_standing(&curve, &support, on, Resolution::DEFAULT).unwrap();
            assert_eq!(standing, Standing::Near, "{weighted}");

            let over = Extent1d::new(5.0, 8.0 + 1e-12).unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let past = past_copies(&face, &support, &pc, over, &mut budget, &Stop::new());
            let past = past.unwrap().unwrap();
            let far = (0..=300)
                .map(|i| over.min() + over.length() * f64::from(i) / 300.0)
                .map(|t| (support.point(pc.point(t)) - curve.point(t)).length())
                .fold(0.0, f64::max);
            assert!(far > 5e-7, "{weighted}: {far:e}");
            assert!(0.0 < past && past < 0.01 * far, "{weighted}: {past:e}");

            let mut ask = |closed: bool, bound: Option<f64>, more: f64| {
                let (rail, run) = ((&pc, closed, bound), (&curve, over));
                charged(&support, rail, run, more, 1e-5, &mut budget, &stop).unwrap()
            };
            let got = ask(true, Some(0.0), past);
            let Ok(Some(record)) = crate::insert::use_bound(got) else {
                panic!("{weighted}: {got:?} not recorded");
            };
            let held = record.acc.length().mm();
            assert!(held >= far + past, "{weighted}: {held:e} under {far:e}");
            assert!(held <= 1.1 * far, "{weighted}: {held:e} for {far:e}");
            // nothing to add: still to be read at the insert
            assert_eq!(ask(true, Some(0.0), 0.0), Some(0.0));
            // measured: the sum
            assert_eq!(ask(true, Some(2e-6), past), Some(round_up(2e-6 + past)));
            assert_eq!(ask(false, Some(0.0), past), Some(round_up(past)));
            assert_eq!(ask(true, None, past), None);
        }
    }

    fn rail_cases(
        (face, support): (&Surface, &Surface),
        axis: ParamAxis,
        high: bool,
        second: bool,
    ) {
        let (end, out) = if high { (8.0, 1.0) } else { (-4.0, -1.0) };
        let what = format!("{axis:?} high {high} second {second}");
        let at = |x: f64, y: f64| match axis {
            ParamAxis::U => [x, y],
            ParamAxis::V => [y, x],
        };
        // the cubic with its controls along the axis `past` times `out` past the end, over
        // `[1, 2]`, a straight piece before it over `[0, 1]` or after it over `[2, 3]`
        let rail = |past: [f64; 4]| {
            let own = [0, 1, 2, 3].map(|i| at(end + out * past[i], 0.2 + 0.2 * i as f64));
            let flat = [0, 1, 2].map(|_| at(end - out * 0.1, 0.5));
            let (points, knots) = if second {
                let points = flat.into_iter().chain(own).collect();
                (
                    points,
                    [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
                )
            } else {
                let points = own.into_iter().chain(flat).collect::<Vec<_>>();
                (
                    points,
                    [1.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 3.0],
                )
            };
            let knots = KnotVector::new(3, knots.to_vec()).unwrap();
            let rail = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
            Curve2::Nurbs(std::sync::Arc::new(rail))
        };
        let control = |a: f64| rail([-a, 5.0 / 3.0 * a, 5.0 / 3.0 * a, -a]);
        let ask = |rail: &Curve2, support: &Surface, over: [f64; 2]| {
            let over = Extent1d::new(over[0], over[1]).unwrap();
            past_copies(
                face,
                support,
                rail,
                over,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        let whole = [1.0, 2.0];
        // how far the rail on the support and on the face, named a length back, are apart
        let apart = |rail: &Curve2, t: f64| {
            let uv = rail.point(t);
            let back = match axis {
                ParamAxis::U => Point2::new(uv.x - 12.0 * out, uv.y),
                ParamAxis::V => Point2::new(uv.x, uv.y - 12.0 * out),
            };
            (support.point(uv) - support.point(back)).length()
        };
        for a in [1e-9, 1e-3, 0.1] {
            let r = control(a);
            let x = |t: f64| match axis {
                ParamAxis::U => r.point(t).x,
                ParamAxis::V => r.point(t).y,
            };
            assert!((x(1.0) - end) * out < 0.0 && (x(2.0) - end) * out < 0.0);
            let true_gap = apart(&r, 1.5);
            assert!(true_gap > 0.1 * a, "{what} {a}: {true_gap}");
            match ask(&r, support, whole) {
                // bounded, and by no more than the net's crude speed `p D (1 + R) / (h w_min)`
                // ([`copy_gap`]) allows: 3 * 9.3 * 10.5 / 0.7, under 425, on each of the two
                // surfaces, over a distance taken as at most twice the excursion
                Some(gap) => {
                    assert!(gap >= true_gap, "{what} {a}: {gap} under {true_gap}");
                    assert!(gap <= 4.0 * 425.0 * a, "{what} {a}: {gap}");
                }
                None => assert!(a > 1e-3, "{what} {a}: no bound"),
            }
            // the rail's run ends before it leaves, at `(1 - 1 / sqrt 2) / 2` of the piece, or
            // starts after it is back
            assert_eq!(ask(&r, support, [1.0, 1.14]), Some(0.0), "{what} {a}");
            assert_eq!(ask(&r, support, [1.86, 2.0]), Some(0.0), "{what} {a}");
            assert_ne!(ask(&r, support, [1.0, 1.15]), Some(0.0), "{what} {a}");
            // on the face's own surface no copy is left
            assert_eq!(ask(&r, face, whole), Some(0.0), "{what} {a}");
            // controls past the end, the curve short of it by a 40th of `a`
            let near = rail([-a, 0.3 * a, 0.3 * a, -a]);
            assert_eq!(ask(&near, support, whole), Some(0.0), "{what} {a}");
        }
        // past the end by more than a length there is no copy to name it on
        assert_eq!(ask(&control(5.0), support, whole), None, "{what}");
    }
}
