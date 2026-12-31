// Written for solidcorex. Apache-2.0.
//! Whether a net is a wall swept along the pull (row `PF12574`), read from the net as it is.
//!
//! What the draft needs of a wall is that the pull lies in it everywhere: seen along the pull, the
//! whole surface is one curve, its section. Neither the degrees nor where the control points stand
//! say that, and a flat net is not asked for as such: the section may bend. Seen along the pull,
//! with `T(s, t)` the surface so flattened, it is read in one of two ways, by the net alone:
//!
//! - **Rows that stand along the pull** ([`by_rows`]). Every control point of a row flattens onto the
//!   row's first and the weights are a product, so `T` is the curve of those points with the
//!   row's weights: any degree along the pull, any spacing, any weights along it. `T` is a mean of
//!   the control points, so it is off that curve by no more than they are, and by what the weights
//!   are off a product.
//! - **Rows that do not** ([`by_side`]): a trapezoid's or parallelogram's net, or one with points moved
//!   within the wall. The section is the net's longest side, `s` along it and `t` away from it. A
//!   point goes back to that side along the path that keeps it in place on the section, and what it
//!   moves on the way is bounded in each span of `t`, the bounds added up:
//!   - within a piece, by the part of `T_t` square to `T_s`, `|T_s x T_t| / |T_s|`, from the
//!     Bernstein coefficients of the two;
//!   - at a knot of `s` the path may be held, where the piece on either side sends it into the other.
//!     It then moves by all of `T_t`. With `T_s` turning by the angle `a` across the knot, `T_t` points
//!     back on one side and on along the other, and its part square to one of the two is at least
//!     `cos(a / 2)` of it: it moves by no more than the pieces' bound over `cos(a / 2)`. So a crease
//!     that nearly turns back on itself is held to a small part of the zone;
//!   - at one of the two ends the path may leave. The end then has to lie on the side's end tangent,
//!     and the section goes on along it as far as it does. That is asked of the continuation as
//!     stored: its points are rounded where they stand.
//!
//! The bound is held to the zone. A wall that curves along the pull fails both.
//!
//! **Numbers.** A net or curve with weights is what its stored numerators `w P` and weights say, and far
//! from the origin a rounded numerator is another point than `P`. So the net is read from the numerators,
//! moved to its first point ([`near`]), and what that leaves open is taken off the zone; the section made
//! is read back the same way against the points it stands for ([`Grid::curve`]), and so is what it goes on
//! by ([`onward`]). Weights are taken over the net's greatest before anything is multiplied, so a factor
//! common to them changes the bound by rounding only. The rounding of what follows is counted into it
//! ([`Bounded`]). So a net far from the origin may not be shown though it is a wall: where coordinates or
//! their products with the weights are too coarse to hold it, or its section's new points. What is not
//! finite, or not decided with its rounding, is not shown.

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::extend_by::{Continuation, Reach};
use scx_nurbs::proportion::CurveEnd;
use scx_nurbs::{NurbsCurve, less_point, weights_near_one};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use crate::crossing::pay;
use crate::error::LocalError;

#[cfg(test)]
mod tests;

/// The control points read between two looks at the stop, where they are walked one by one ([`Reads`]). A
/// side, its continuation and the refinement into pieces are paid whole before they are made.
const BLOCK: usize = 256;

/// Past the rounding of the few operations that put a bound together.
const SLACK: f64 = 1.0 + 1e-14;

/// The rounding of a flattened difference of two points, over its length: the subtraction, three
/// products and their sum, the unit length of the pull.
const FLATTENED: usize = 16;

/// A net read as swept along the pull.
#[derive(Debug)]
pub(super) struct Swept {
    /// Its section, each point at some height of the wall.
    pub section: NurbsCurve<3>,
    /// `+1` where the net's normal is along `p x G'`, `G` the section and `p` the pull; `-1` where
    /// it is against it.
    pub turn: f64,
}

/// `net` as swept along the unit pull `p`, to `zone` (module docs); `None` where that is not shown.
///
/// # Errors
///
/// [`LocalError::Stopped`], and a spent budget.
// perf: a net whose rows stand along the pull costs three looks at each control point. Any other costs
// the products of its pieces' coefficients, once.
pub(super) fn swept(
    net: &NurbsSurface<3>,
    p: Vec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Swept>, LocalError> {
    let Some(grid) = Grid::new(net, budget, stop)? else {
        return Ok(None);
    };
    // what the net's own rounding leaves of the zone
    let zone = zone - grid.out;
    for along in [ParamAxis::V, ParamAxis::U] {
        if let Some(s) = by_rows(&grid, along, p, zone, budget, stop)? {
            return Ok(Some(s));
        }
    }
    by_side(&grid, p, zone, budget, stop)
}

const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

fn units(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// `x` without its part along the unit `p`.
fn flat(x: Vec3, p: Vec3) -> Vec3 {
    x - p * x.dot(p)
}

/// At least the length of the difference `x` of two points seen along `p`.
fn seen(x: Vec3, p: Vec3) -> f64 {
    flat(x, p).length() + gamma(FLATTENED) * x.length()
}

/// Reads to come, paid for a [`BLOCK`] at a time before they are made.
struct Reads {
    ahead: usize,
    paid: usize,
}

impl Reads {
    const fn new(n: usize) -> Self {
        Self { ahead: n, paid: 0 }
    }

    /// Before one read.
    fn one(&mut self, budget: &mut Budget, stop: &Stop) -> Result<(), LocalError> {
        if self.paid == 0 {
            self.paid = self.ahead.clamp(1, BLOCK);
            self.ahead = self.ahead.saturating_sub(self.paid);
            pay(budget, stop, units(self.paid))?;
        }
        self.paid -= 1;
        Ok(())
    }
}

/// The stored control point `h` (`w P` where there is a weight `w`) less `o`, and at most how far it is out;
/// `None` where that is no finite number.
fn near(h: [f64; 3], w: Option<f64>, o: [f64; 3]) -> Option<(Point3, f64)> {
    let (n, off) = less_point(h, w, o);
    let (x, lost) = match w {
        None => (Point3::from(n), 0.0),
        // the quotient, and products that fall under the least number
        Some(w) => (Point3::from(n.map(|x| x / w)), 8.0 * f64::from_bits(1) / w),
    };
    let off = (off + gamma(4) * (x - Point3::ORIGIN).length() + lost) * SLACK;
    off.is_finite().then_some((x, off))
}

/// A control point of the net.
#[derive(Clone, Copy)]
struct Spot {
    /// As the net gives it.
    at: [f64; 3],
    /// From the net's first point, by its stored numerator ([`near`]).
    near: Point3,
    /// Its weight over the net's greatest.
    weight: f64,
}

/// The net's control points, their weights over the greatest of them.
struct Grid<'a> {
    net: &'a NurbsSurface<3>,
    /// The net's first point, and all of them from there ([`near`]), row by row.
    origin: [f64; 3],
    near: Vec<Point3>,
    /// At most how far one of those is out, and so the net.
    out: f64,
    /// The greatest weight; `None` where all are the same.
    top: Option<f64>,
}

impl<'a> Grid<'a> {
    /// `None` for a weight that is not positive, or too small beside the greatest to keep its digits, and
    /// for a point that is no finite number.
    fn new(
        net: &'a NurbsSurface<3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, LocalError> {
        let weights = net.weights().map(Net::points);
        let top = match weights {
            None => None,
            Some(weights) => {
                let mut reads = Reads::new(weights.len());
                let (mut least, mut top) = (f64::INFINITY, 0.0_f64);
                for &w in weights {
                    reads.one(budget, stop)?;
                    if !(w > 0.0 && w.is_finite()) {
                        return Ok(None);
                    }
                    (least, top) = (least.min(w), top.max(w));
                }
                let told = least / top >= f64::MIN_POSITIVE;
                if !told {
                    return Ok(None);
                }
                (least < top).then_some(top)
            }
        };
        let stored = net
            .weighted_points()
            .unwrap_or_else(|| net.points())
            .points();
        let Some(&origin) = net.points().points().first() else {
            return Ok(None);
        };
        let mut reads = Reads::new(stored.len());
        let (mut points, mut out) = (Vec::with_capacity(stored.len()), 0.0_f64);
        for (i, &h) in stored.iter().enumerate() {
            reads.one(budget, stop)?;
            let Some((x, off)) = near(h, weights.and_then(|w| w.get(i).copied()), origin) else {
                return Ok(None);
            };
            out = out.max(off);
            points.push(x);
        }
        Ok(Some(Self {
            net,
            origin,
            near: points,
            out,
            top,
        }))
    }

    /// How many lines of control points run along `along`, and how many points each has.
    fn lines(&self, along: ParamAxis) -> [usize; 2] {
        let pts = self.net.points();
        match along {
            ParamAxis::V => [pts.nrows(), pts.ncols()],
            ParamAxis::U => [pts.ncols(), pts.nrows()],
        }
    }

    /// Point `j` of line `i` along `along`.
    fn at(&self, along: ParamAxis, i: usize, j: usize) -> Option<Spot> {
        let (r, c) = match along {
            ParamAxis::V => (i, j),
            ParamAxis::U => (j, i),
        };
        let weight = match (self.top, self.net.weights()) {
            (Some(top), Some(w)) => *w.get(r, c)? / top,
            _ => 1.0,
        };
        Some(Spot {
            at: *self.net.points().get(r, c)?,
            near: *self.near.get(r * self.net.points().ncols() + c)?,
            weight,
        })
    }

    /// Line `i` along `along`.
    fn line(&self, along: ParamAxis, i: usize) -> Option<Vec<Spot>> {
        let [_, n] = self.lines(along);
        (0..n).map(|j| self.at(along, i, j)).collect()
    }

    /// The curve of line `i` along `along`, with no weights where they are all the same, and at most how far
    /// a point of it, as stored, is from the curve of the line's [`Spot::near`] ones.
    ///
    /// Its weights are the net's times a power of two, so its numerators are the net's to the bit where those
    /// are the points' own products.
    // perf: a wall over a section with weights is fitted, which takes far longer than one without.
    fn curve(&self, along: ParamAxis, i: usize) -> Option<(NurbsCurve<3>, f64)> {
        let line = self.line(along, i)?;
        let [mut least, mut top] = [f64::INFINITY, 0.0_f64];
        let mut own = Vec::with_capacity(line.len());
        if let Some(weights) = self.net.weights() {
            for j in 0..line.len() {
                let w = match along {
                    ParamAxis::V => *weights.get(i, j)?,
                    ParamAxis::U => *weights.get(j, i)?,
                };
                (least, top) = (least.min(w), top.max(w));
                own.push(w);
            }
        }
        let weights = if least < top {
            Some(weights_near_one(&own)?.into_owned())
        } else {
            None
        };
        let points = line.iter().map(|q| q.at).collect();
        let made = NurbsCurve::new(self.net.knot_vector(along).clone(), points, weights).ok()?;
        let stored = made.weighted_points().unwrap_or_else(|| made.points());
        let mut off = 0.0_f64;
        for (j, (&h, q)) in stored.iter().zip(&line).enumerate() {
            let w = made.weights().and_then(|w| w.get(j).copied());
            let (x, err) = near(h, w, self.origin)?;
            let apart = (x - q.near).length();
            if !apart.is_finite() {
                return None;
            }
            off = off.max((apart + err) * SLACK);
        }
        Some((made, off))
    }
}

/// The net read by its rows along `along` (module docs).
fn by_rows(
    grid: &Grid<'_>,
    along: ParamAxis,
    p: Vec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Swept>, LocalError> {
    let [rows, cols] = grid.lines(along);
    let mut reads = Reads::new(rows.saturating_mul(cols));
    // How far the points stand off their rows' first, how far those are from one another at most, and
    // how far the weights are off a product.
    let (mut off, mut reach, mut uneven) = (0.0_f64, 0.0_f64, 0.0_f64);
    // The rows' rises: whether one goes up and whether one goes down.
    let (mut up, mut down) = (false, false);
    let ends = grid.net.knot_vector(along).is_clamped();
    let mut first = None;
    // The first row's weights over its first.
    let mut shares: Vec<f64> = Vec::with_capacity(cols);
    for i in 0..rows {
        reads.one(budget, stop)?;
        let Some(Spot {
            near: a,
            weight: wa,
            ..
        }) = grid.at(along, i, 0)
        else {
            return Ok(None);
        };
        if i == 0 {
            shares.push(1.0);
        }
        reach = reach.max(seen(a - *first.get_or_insert(a), p));
        let mut before = a;
        for j in 1..cols {
            reads.one(budget, stop)?;
            let Some(Spot {
                near: b, weight: w, ..
            }) = grid.at(along, i, j)
            else {
                return Ok(None);
            };
            if i == 0 {
                shares.push(w / wa);
            }
            let share = shares.get(j).copied().unwrap_or(f64::NAN);
            let (apart, odd) = (seen(b - a, p), ((w / wa) / share - 1.0).abs());
            // what is not a number is refused too
            if !(apart <= zone && odd < 0.5) {
                return Ok(None);
            }
            (off, uneven) = (off.max(apart), uneven.max(odd));
            // A clamped row starts and ends at its end points; any other rises as they do one by one.
            if !ends || j + 1 == cols {
                let rise = (b - if ends { a } else { before }).dot(p);
                up |= rise > zone;
                down |= rise < -zone;
            }
            before = b;
        }
    }
    // two weights taken over the greatest, three quotients and a difference
    let uneven = if grid.top.is_some() {
        uneven + 2.0 * gamma(16)
    } else {
        0.0
    };
    let bound = (off + uneven / (1.0 - uneven) * 2.0 * reach) * SLACK;
    if !(bound <= zone && uneven < 0.5) || up == down {
        return Ok(None);
    }
    // The net's normal is `G' x e` with the rows along v, `e x G'` with them along u.
    let rise = if up { 1.0 } else { -1.0 };
    let turn = match along {
        ParamAxis::V => -rise,
        ParamAxis::U => rise,
    };
    pay(budget, stop, units(rows))?;
    Ok(grid
        .curve(other(along), 0)
        .filter(|(_, own)| (bound + own) * SLACK <= zone)
        .map(|(section, _)| Swept { section, turn }))
}

/// One piece of the net seen along the pull, `s` along the section's side: the partials of its two
/// flattened coordinates and its height, each times the weight's square, and the weight's least value.
struct Piece {
    s: [Bounded; 3],
    t: [Bounded; 3],
    weight: f64,
}

/// What a piece tells of the paths through it.
struct Told {
    /// How far a path may drift off the section, the piece's height through.
    drift: f64,
    /// How far it may slide out past the piece's low and its high end.
    slides: [f64; 2],
    /// The way of the net's normal, as [`Swept::turn`] with `s` along u.
    turn: f64,
    /// `T_s` along the low and the high end, up to factors, by the coefficients.
    ends: [Vec<[f64; 2]>; 2],
    /// How far those may be out.
    err: f64,
}

/// `num / den`, both bounds, `None` where that is not a finite one.
fn over(num: f64, den: f64) -> Option<f64> {
    let q = num / den * SLACK;
    (den > 0.0 && q.is_finite()).then_some(q)
}

impl Piece {
    fn new([a, b, h]: &[Bounded; 3], w: Option<&Bounded>) -> Option<Self> {
        let partial = |c: &Bounded, d: fn(&Bounded) -> Bounded| match w {
            Some(w) => d(c).mul(w).ok()?.sub(&c.mul(&d(w)).ok()?).ok(),
            None => Some(d(c)),
        };
        let all = |d| Some([partial(a, d)?, partial(b, d)?, partial(h, d)?]);
        let (s, t) = (all(Bounded::deriv_u)?, all(Bounded::deriv_v)?);
        let weight = w.map_or(1.0, |w| w.f.min_coefficient() - w.err);
        let finite = s.iter().chain(&t).chain(w).all(Bounded::is_finite);
        (finite && weight > 0.0).then_some(Self { s, t, weight })
    }

    /// `None` where the piece does not run one way along the section, or its normal's side is not shown.
    /// `away` is `+1` where `t` rises away from the side and `-1` where it falls.
    fn told(&self, away: f64) -> Option<Told> {
        let ([s0, s1, sh], [t0, t1, th]) = (&self.s, &self.t);
        // The piece's own way along the section: every `T_s` in it is to go that way.
        let sum = |f: &Bounded| f.f.coefficients().iter().sum::<f64>();
        let (x, y) = (sum(s0), sum(s1));
        let size = fmath::hypot(x, y);
        if !(size > 0.0 && size.is_finite()) {
            return None;
        }
        let (x, y) = (x / size, y / size);
        let on = |a: &Bounded, b: &Bounded| a.scale(x).add_scaled(b, y).ok();
        let (along_s, along_t) = (on(s0, s1)?, on(t0, t1)?);
        let least = self.weight * self.weight * (along_s.f.min_coefficient() - along_s.err);
        let cross = s0.mul(t1).ok()?.sub(&s1.mul(t0).ok()?).ok()?;
        let dot = s0.mul(t0).ok()?.add(&s1.mul(t1).ok()?).ok()?;
        // The normal `S_s x S_t` against `p x T_s`: one sign in all of the net.
        let k = th.mul(&along_s).ok()?.sub(&sh.mul(&along_t).ok()?).ok()?;
        if ![&along_s, &cross, &dot, &k]
            .into_iter()
            .all(Bounded::is_finite)
        {
            return None;
        }
        let drift = over(cross.f.max_abs_coefficient() + cross.err, least)?;
        let turn = if k.f.min_coefficient() > k.err {
            -1.0
        } else if k.f.max_coefficient() < -k.err {
            1.0
        } else {
            return None;
        };
        // `T_s . T_t` along the low end counts against `s`, along the high end with it.
        let (du, dv) = dot.f.degrees();
        let slide = |from: usize, out: f64| {
            let row = dot.f.coefficients().iter().skip(from).take(dv + 1);
            let most = row.fold(0.0_f64, |m, x| m.max(x * away * out));
            over(most + dot.err, least)
        };
        let slides = [slide(0, -1.0)?, slide(du * (dv + 1), 1.0)?];
        let (du, dv) = s0.f.degrees();
        let end = |from: usize| -> Vec<[f64; 2]> {
            let row = |f: &Bounded| {
                let c = f.f.coefficients().iter().skip(from).take(dv + 1);
                c.copied().collect::<Vec<_>>()
            };
            (row(s0).into_iter().zip(row(s1)))
                .map(|(a, b)| [a, b])
                .collect()
        };
        Some(Told {
            drift,
            slides,
            turn,
            ends: [end(0), end(du * (dv + 1))],
            err: s0.err.max(s1.err),
        })
    }
}

/// At most how far a path held at the knot between `low` and `high` moves, the two pieces' height
/// through (module docs); `None` where `T_s` may turn right round there.
fn held_between(low: &Told, high: &Told) -> Option<f64> {
    let (ends, starts) = (&low.ends[1], &high.ends[0]);
    let way = |of: &[[f64; 2]]| {
        let [x, y] = of.iter().fold([0.0; 2], |[x, y], [a, b]| [x + a, y + b]);
        let size = fmath::hypot(x, y);
        [x / size, y / size]
    };
    let ([a, b], [c, d]) = (way(ends), way(starts));
    let (x, y) = (a + c, b + d);
    let size = fmath::hypot(x, y);
    let (x, y) = (x / size, y / size);
    // Every `T_s` on either side is a mean of the coefficients, up to a factor, so it is no farther from
    // the middle way than they are, and the angle between two of them is at most twice that.
    let of = |c: &[[f64; 2]], err: f64| {
        c.iter()
            .map(|[a, b]| (a * x + b * y - 2.0 * err) / (fmath::hypot(*a, *b) + 2.0 * err))
            .fold(1.0, |m: f64, q| if q >= m { m } else { q })
    };
    let half = of(ends, low.err).min(of(starts, high.err)) - gamma(16);
    // a value that is no number fails this
    over(low.drift.max(high.drift), half)
}

/// The net read from its longest side (module docs).
fn by_side(
    grid: &Grid<'_>,
    p: Vec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Swept>, LocalError> {
    let [nu, nv] = [ParamAxis::U, ParamAxis::V].map(|a| grid.lines(other(a))[0]);
    let count = nu.saturating_mul(nv);
    pay(budget, stop, units(nu.saturating_add(nv).saturating_mul(2)))?;
    let Some(side) = Side::longest(grid, p, zone) else {
        return Ok(None);
    };
    // Every control point once more, for the net in the side's own frame.
    let mut reads = Reads::new(count);
    let mut placed = Vec::with_capacity(count);
    for i in 0..nu {
        for j in 0..nv {
            reads.one(budget, stop)?;
            placed.extend(grid.at(ParamAxis::V, i, j));
        }
    }
    let Some((local, err)) = side.local(grid, &placed, p) else {
        return Ok(None);
    };
    // The refinement into pieces, then for each the products of its forms, of four times the net's
    // coefficients where it has weights.
    let spans = [ParamAxis::U, ParamAxis::V].map(|a| {
        let kv = grid.net.knot_vector(a);
        let (lo, hi) = kv.ends();
        kv.breakpoints()
            .filter(|(k, _)| lo <= *k && *k < hi)
            .count()
    });
    let forms = (grid.net.degree(ParamAxis::U) + 1) * (grid.net.degree(ParamAxis::V) + 1);
    let pieces = spans[0].saturating_mul(spans[1]);
    pay(
        budget,
        stop,
        units(count.saturating_add(pieces.saturating_mul(forms))),
    )?;
    let Ok(patches) = local.bernstein_patches() else {
        return Ok(None);
    };
    if patches.len() != pieces {
        return Ok(None);
    }
    let size = if grid.top.is_some() { 4 * forms } else { forms };
    // The pieces come with those along v together.
    let (along, away) = match side.run {
        ParamAxis::U => (spans[0], spans[1]),
        ParamAxis::V => (spans[1], spans[0]),
    };
    // By span away from the side: how far a path may drift off the section and slide out past either
    // end, and the last piece read there.
    let mut told: Vec<([f64; 3], Option<Told>)> = Vec::with_capacity(away);
    told.resize_with(away, || ([0.0; 3], None));
    let mut turn = None;
    for (at, (_, form)) in patches.into_iter().enumerate() {
        pay(budget, stop, units(size.saturating_mul(size)))?;
        let (s, t) = match side.run {
            ParamAxis::U => (at / away, at % away),
            ParamAxis::V => (at % along, at / along),
        };
        let bounded = |f: &Bernstein2| Bounded {
            f: match side.run {
                ParamAxis::U => f.clone(),
                ParamAxis::V => f.transpose_uv(),
            },
            err,
        };
        let [x, y, h] = form.coordinates() else {
            return Ok(None);
        };
        let w = form.weight().map(bounded);
        let Some(now) = Piece::new(&[x, y, h].map(bounded), w.as_ref())
            .and_then(|piece| piece.told(if side.high { -1.0 } else { 1.0 }))
        else {
            return Ok(None);
        };
        if *turn.get_or_insert(now.turn) != now.turn {
            return Ok(None);
        }
        let Some((most, before)) = told.get_mut(t) else {
            return Ok(None);
        };
        most[0] = most[0].max(now.drift);
        if let Some(before) = before {
            let Some(held) = held_between(before, &now) else {
                return Ok(None);
            };
            most[0] = most[0].max(held);
        }
        if s == 0 {
            most[1] = now.slides[0];
        }
        if s + 1 == along {
            most[2] = now.slides[1];
        }
        *before = Some(now);
    }
    // perf: one rounding a span, counted at one unit roundoff each.
    let sum = 1.0 + gamma(away);
    let [drift, below, above] = told
        .iter()
        .fold([0.0; 3], |a: [f64; 3], (b, _)| {
            [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
        })
        .map(|x| x * sum);
    let (true, Some(turn)) = (drift <= zone, turn) else {
        return Ok(None);
    };
    pay(budget, stop, units(side.line.len()))?;
    let Some((mut section, own)) = grid.curve(side.run, side.index) else {
        return Ok(None);
    };
    // The section as stored counts for every path back to it.
    let drift = (drift + own) * SLACK;
    if drift > zone {
        return Ok(None);
    }
    let held = other(side.run);
    for (slid, end, at) in [
        (below, CurveEnd::Start, 0),
        (above, CurveEnd::End, side.line.len() - 1),
    ] {
        if (drift + slid) * SLACK <= zone {
            continue;
        }
        let [_, n] = grid.lines(held);
        // the beside points, then the section's looked at, continued and put together again
        let made = side.line.len().saturating_add(2 * section.degree());
        pay(
            budget,
            stop,
            units(n.saturating_add(made.saturating_mul(3))),
        )?;
        let Some(longer) = grid.line(held, at).and_then(|beside| {
            onward(
                &section,
                &side.line,
                &beside,
                end,
                p,
                (grid.origin, zone - drift),
            )
        }) else {
            return Ok(None);
        };
        section = longer;
    }
    // With the side along v the pieces were read with their directions exchanged.
    let turn = match side.run {
        ParamAxis::U => turn,
        ParamAxis::V => -turn,
    };
    Ok(Some(Swept { section, turn }))
}

/// The side of a net its section is read from.
struct Side {
    /// The direction it runs along, and whether it is the high one across that.
    run: ParamAxis,
    high: bool,
    /// Which of the net's lines along `run` it is, and its points.
    index: usize,
    line: Vec<Spot>,
}

impl Side {
    /// The longest of the four, seen along the pull; `None` where that is no longer than the zone, or
    /// the net is not clamped or comes apart at a knot.
    fn longest(grid: &Grid<'_>, p: Vec3, zone: f64) -> Option<Self> {
        for a in [ParamAxis::U, ParamAxis::V] {
            let kv = grid.net.knot_vector(a);
            let (lo, hi) = kv.ends();
            let whole = |(k, times): (f64, usize)| k <= lo || k >= hi || times <= kv.degree();
            if !kv.is_clamped() || !kv.breakpoints().all(whole) {
                return None;
            }
        }
        let mut longest: Option<(f64, Self)> = None;
        for run in [ParamAxis::U, ParamAxis::V] {
            let [lines, _] = grid.lines(run);
            for (high, i) in [(false, 0), (true, lines.checked_sub(1)?)] {
                let line = grid.line(run, i)?;
                let len: f64 = (line.windows(2))
                    .map(|w| match w {
                        [a, b] => flat(Point3::from(b.at) - Point3::from(a.at), p).length(),
                        _ => 0.0,
                    })
                    .sum();
                if longest.as_ref().is_none_or(|(l, _)| len > *l) {
                    longest = Some((
                        len,
                        Self {
                            run,
                            high,
                            index: i,
                            line,
                        },
                    ));
                }
            }
        }
        longest.filter(|(len, _)| *len > zone).map(|(_, s)| s)
    }

    /// The net of `placed` from the side's first point, in two directions across the pull and one along
    /// it, and how far a coefficient of its pieces may be out, weights and weighted places alike.
    fn local(&self, grid: &Grid<'_>, placed: &[Spot], p: Vec3) -> Option<(NurbsSurface<3>, f64)> {
        let o = self.line.first()?.near;
        let e = [Vec3::X, Vec3::Y, Vec3::Z]
            .into_iter()
            .min_by(|a, b| a.dot(p).abs().total_cmp(&b.dot(p).abs()))?;
        let e = flat(e, p).normalized()?.as_vec();
        let frame = [e, p.cross(e), p];
        let mut size = 1.0_f64;
        let mut points = Vec::with_capacity(placed.len());
        for q in placed {
            let r = q.near - o;
            size = size.max(r.length());
            points.push(frame.map(|e| r.dot(e)));
        }
        let (nu, nv) = (grid.net.points().nrows(), grid.net.points().ncols());
        let weights = match grid.top {
            Some(_) => Some(Net::new(nu, nv, placed.iter().map(|q| q.weight).collect()).ok()?),
            None => None,
        };
        let [ku, kv] = [ParamAxis::U, ParamAxis::V].map(|a| grid.net.knot_vector(a).clone());
        // A coefficient of a piece goes through at most `degree^2` means along each direction, of eight
        // roundings each; before them the change of frame, the weight and their product.
        let [m, n] = [ku.degree(), kv.degree()];
        let err = gamma(8 * (m * m + n * n) + 32) * size;
        let net = NurbsSurface::new(ku, kv, Net::new(nu, nv, points).ok()?, weights).ok()?;
        err.is_finite().then_some((net, err))
    }
}

/// `section`, on the control points `line`, continued past `end` along its end tangent as far as the
/// net's side `beside` there goes: `beside` has to stay within `room` of the section so continued, seen
/// along the pull. Points back over the section are taken only where the section is straight.
///
/// It is the continuation as stored that is held to `room`, by its numerators from `origin` ([`near`]). They
/// are rounded where they stand, and far from the origin that alone may turn it off the tangent or leave it
/// short.
fn onward(
    section: &NurbsCurve<3>,
    line: &[Spot],
    beside: &[Spot],
    end: CurveEnd,
    p: Vec3,
    (origin, room): ([f64; 3], f64),
) -> Option<NurbsCurve<3>> {
    let (tip, next) = match end {
        CurveEnd::Start => (line.first()?.near, line.get(1)?.near),
        CurveEnd::End => (
            line.last()?.near,
            line.get(line.len().checked_sub(2)?)?.near,
        ),
    };
    // The continuation runs along the section's own tangent, which may climb.
    let d = tip - next;
    let level = flat(d, p);
    let way = level.normalized()?.as_vec();
    // Along the tangent, at least how far off it, and how far the first may be out; `None` where one of
    // them is no finite number.
    let place = |q: Point3| {
        let r = flat(q - tip, p);
        let along = r.dot(way);
        let err = 2.0 * gamma(FLATTENED) * (q - tip).length();
        let off = (r - way * along).length() + err;
        (along.is_finite() && off.is_finite()).then_some((along, off, err))
    };
    // How far the section itself is off that line.
    let mut bend = 0.0_f64;
    for q in line {
        bend = bend.max(place(q.near)?.1);
    }
    // How far `beside` goes along the tangent, and at most how far it is from the half line that starts at
    // the tip and from the whole line. Both distances are convex, so they hold between its points too.
    let (mut far, mut out) = (0.0_f64, 0.0_f64);
    let (mut from_half, mut from_line) = (0.0_f64, 0.0_f64);
    for q in beside {
        let (along, off, err) = place(q.near)?;
        far = far.max(along);
        out = out.max(err);
        from_half = from_half.max(fmath::hypot((along - err).min(0.0), off));
        from_line = from_line.max(off);
    }
    // Back over a bent section only the tip itself is known to be near.
    let apart = from_half.min(from_line + bend);
    let held = |more: f64| (apart + more) * SLACK <= room;
    if !held(0.0) {
        return None;
    }
    if far <= 0.0 {
        return Some(section.clone());
    }
    // A length asked is met to a small part of it.
    let by = 1.01 * far * (d.length() / level.length());
    let longer = continued(section, end, by)?;
    // The new control points by their numerators, and how far each may be out.
    let (n, all) = (section.points().len(), longer.points().len());
    let stored = longer.weighted_points().unwrap_or_else(|| longer.points());
    let new = match end {
        CurveEnd::Start => 0..all - n,
        CurveEnd::End => n..all,
    };
    let mut added = Vec::with_capacity(new.len());
    for i in new {
        let w = longer.weights().and_then(|w| w.get(i).copied());
        added.push(near(*stored.get(i)?, w, origin)?);
    }
    // The piece starts at the tip and is no farther off the tangent than its control points, so it passes
    // each place along it up to its end that near.
    let mut stray = 0.0_f64;
    for (q, err) in &added {
        stray = stray.max(place(*q)?.1 + err);
    }
    let (last, lost) = match end {
        CurveEnd::Start => added.first()?,
        CurveEnd::End => added.last()?,
    };
    let (along, _, err) = place(*last)?;
    let err = err + lost;
    let short = (far + out - (along - err)).max(0.0);
    held(stray + short).then_some(longer)
}

/// `section` continued by `by` along its tangent past `end`: as many control points more as its degree. Its
/// own points and numerators stay to the bit: the extension by itself may round the points of a section with
/// weights, multiplying by the weight and dividing again.
fn continued(section: &NurbsCurve<3>, end: CurveEnd, by: f64) -> Option<NurbsCurve<3>> {
    let longer = section
        .extended_by_length(Reach::Absolute(by), end, Continuation::Tangent)
        .ok()?;
    let (n, degree) = (section.points().len(), section.degree());
    if longer.points().len() != n + degree || longer.degree() != degree {
        return None;
    }
    let added = match end {
        CurveEnd::Start => longer.points().get(..degree)?,
        CurveEnd::End => longer.points().get(n..)?,
    };
    let points = joined(section.points(), added, end);
    let weights = match (section.weights(), longer.weights()) {
        (Some(own), Some(all)) => {
            let new = match end {
                CurveEnd::Start => all.get(..degree)?,
                CurveEnd::End => all.get(n..)?,
            };
            Some(joined(own, new, end))
        }
        (None, None) => None,
        _ => return None,
    };
    NurbsCurve::new(longer.knot_vector().clone(), points, weights).ok()
}

/// `own` with `new` before it or behind it.
fn joined<T: Copy>(own: &[T], new: &[T], end: CurveEnd) -> Vec<T> {
    match end {
        CurveEnd::Start => [new, own].concat(),
        CurveEnd::End => [own, new].concat(),
    }
}
