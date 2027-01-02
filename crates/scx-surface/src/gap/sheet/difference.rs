// Written for solidcorex. Apache-2.0.
//! The difference of two nets over a cell as one polynomial (row `PF7584`).
//!
//! `S` over a block of a cell in one span of `from`, `T` one polynomial piece of `to` and `phi` the
//! bilinear map through the cell's corners' feet: `T(phi)` is rational of degree `m + n` in each
//! direction (`m`, `n` the degrees of `T`), its Bernstein coefficients the sums `sum_i B_i(s)
//! sum_j Q_ij B_j(r)` over the cell, as [`super::super::compose`] takes a pcurve's. Then `S -
//! T(phi) = (S_w T_1 - T_w S_1) / (S_1 T_1)` with `S_w`, `S_1` the homogeneous point and weight.
//!
//! The numerator's coefficients are formed before anything is bounded, so what the two surfaces
//! share cancels in them; enclosing the partials of each and subtracting leaves the width of both
//! (far more than their difference, and the cells were cut until that did not matter). With each denominator
//! coefficient `W_k` positive the difference is a convex combination of the `N_k / W_k`, so any
//! convex bound of those (a length, a component's size) holds over the cell. They close on the
//! difference at the second order as the cell is cut.
//!
//! **Block by block.** The cell is cut where `phi` crosses a knot line of `to` (and at `from`'s
//! own knots), and each block is composed with the one polynomial of `to` that `phi` is on there.
//! So a cell may be far larger than the knot spans of either net, and only its four corners need
//! feet: the feet at the blocks' corners are `phi`'s. Where `phi`'s lines lie across the cell's
//! the block holds all of the cell's part on that polynomial and some more, over which the
//! polynomial is continued, so every point of the cell is in the block of its own piece.
//!
//! **Round a closed direction.** Where `to`'s two ends in a bounded direction are one curve, `phi`
//! walks on past the end, and what it walks onto is `to` from the other end: the blocks' cut there
//! is one more line. That holds of any net: `phi` less the domain's length is a point of `to`
//! whether the ends meet or not, so a direction taken for closed can only cost, never prove
//! too much.
//!
//! The coordinates are taken from a corner of the block, so the rounding is of the size of the two
//! knot cells it lies in and not of its distance from the origin; each form carries its rounding
//! ([`Bounded`], [`Form`]).
//!
//! **Straight cells.** Most often `to`'s lines run along `from`'s, the same way or turned a quarter:
//! `phi` then reads each parameter of `to` from one of the cell's alone, to what it is known to
//! ([`Walk::near`]). `phi` is any map, so it is taken to do so exactly, and `T(phi)` is a part of
//! `T`'s own polynomial, of degrees `m` and `n` in place of `m + n` each. The difference is then
//! written with the degrees it has across any other cell: more coefficients lie closer about it.

use scx_algo::bernstein::{Bernstein2, Bounded};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::norm;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::compose::MOST_ELSEWHERE;
use super::super::nurbs::{Part as Span, homed, homed_by, wraps};
use super::form::{Form, basis, binomials};
use super::patch::{Forms, Patches};

/// The most blocks a cell is composed over; a cell of more is cut first.
const BLOCKS: usize = 24;

/// `S - T(phi)` over a block of a cell, on one polynomial of `T`.
pub(super) struct Block {
    /// The difference.
    pub on: Difference,
    /// The box of `phi` where that polynomial is `T`, in `T`'s domain.
    pub feet: [Ivl; 2],
    /// Its middle, in the cell's parameters.
    pub mid: Point2,
    /// The budget units it costs ([`units`]).
    pub units: u64,
}

/// A cell with no difference: it is cut first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Cut {
    /// The directions `(u, v)` to cut it in.
    pub by: (bool, bool),
    /// The budget units of the blocks tried before that was known, the failed one with them; none
    /// where no block was.
    pub units: u64,
}

/// The multiplications one budget unit pays for: twice those of a block of two bicubic nets whose
/// lines lie across each other's.
const UNIT: usize = 1 << 15;

/// The budget units of a block of a net of degrees `(a, b)` over one of `(m, n)`: one, and one for
/// each [`UNIT`] multiplications its degrees ask for past that (row `PF9336`: at one unit whatever the
/// degrees, a caller's limit did not bound its time).
fn units((a, b): (usize, usize), (m, n): (usize, usize), lines: Lines) -> u64 {
    let s = (a + 1) * (b + 1);
    let (t, composed) = match lines {
        Lines::Along | Lines::Turned => ((m + 1) * (n + 1), 0),
        // the four coordinates, each over the products of the two bases
        Lines::Any => {
            let (u, v) = ((m + 1) * (m + 1), (n + 1) * (n + 1));
            ((m + n + 1) * (m + n + 1), 4 * (m + 1) * u * v)
        }
    };
    // Seven products, and each coefficient of the four forms raised, divided and measured.
    let work = 7 * s * t + composed + 40 * (a + m + n + 1) * (b + m + n + 1);
    1 + (work / UNIT) as u64
}

/// A rational polynomial over a block, `rows` coefficients along `u`: each `N_k / W_k`, and how
/// far each of its coordinates may be from that.
pub(super) struct Difference {
    rows: usize,
    c: Vec<([f64; 3], f64)>,
}

/// Which of the cell's parameters each of `to`'s follows, where it follows one alone.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Lines {
    /// `to`'s `u` the cell's `u`, and `v` its `v`.
    Along,
    /// `to`'s `u` the cell's `v`, and `v` its `u`.
    Turned,
    /// Both of either.
    Any,
}

/// Whether the difference of `from` and `to` is formed here: read from their degrees, before
/// anything else. Higher ones keep to the partials' enclosures.
pub(super) fn composes(from: &NurbsSurface<3>, to: &NurbsSurface<3>) -> bool {
    let d = |n: &NurbsSurface<3>| (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let ((a, b), (m, n)) = (d(from), d(to));
    a.max(b) + m + n <= MOST_ELSEWHERE
}

/// How `to` is walked in each direction.
#[derive(Clone, Copy, Debug)]
pub(super) struct Walk {
    /// What `phi` may be moved by onto the same points: the direction's period, or the length of
    /// a bounded domain whose two ends are one curve.
    pub turn: [Option<f64>; 2],
    /// How near a knot line of `to` counts as on it: `phi` is known no closer, so a cell whose
    /// corners are on the line has no sliver of a block past it.
    pub near: [f64; 2],
}

impl Walk {
    /// The walk of `to` for a gap decided against `allowance`.
    pub(super) fn of(to: &NurbsSurface<3>, allowance: f64) -> Self {
        let size = |of: fn(&[f64; 3]) -> f64| {
            let (lo, hi) = to
                .points()
                .points()
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
                    (l.min(of(p)), h.max(of(p)))
                });
            hi - lo
        };
        let size = size(|p| p[0]).max(size(|p| p[1])).max(size(|p| p[2]));
        let one = |axis: ParamAxis| {
            let (a, b) = to.knot_vector(axis).ends();
            let round = f64::EPSILON * 256.0 * a.abs().max(b.abs()).max(b - a);
            let near = round.max(allowance / 4096.0 * (b - a) / size);
            let near = if near.is_finite() { near } else { round };
            let turn = to
                .period(axis)
                .or_else(|| closes(to, axis, size).then_some(b - a));
            (turn, near)
        };
        let (u, v) = (one(ParamAxis::U), one(ParamAxis::V));
        Self {
            turn: [u.0, v.0],
            near: [u.1, v.1],
        }
    }

    /// How far past a knot cell of `to` its polynomial is read ([`Self::near`]).
    pub(super) fn past(&self) -> [f64; 2] {
        self.near.map(|e| 2.0 * e)
    }

    /// The feet a cell's corners are read at, and how `phi` runs between them: where each of `to`'s
    /// parameters is within [`Self::near`] of following one of the cell's alone, the feet that do.
    fn straight(&self, feet: &[Point2; 4]) -> ([Point2; 4], Lines) {
        let [near_u, near_v] = self.near;
        let x = feet.map(|p| p.x);
        let y = feet.map(|p| p.y);
        // along `u` alone the two corners of one `u` agree, along `v` alone those of one `v`
        let by_u = |[a, b, c, d]: [f64; 4], e: f64| {
            ((a - c).abs() <= e && (b - d).abs() <= e).then(|| {
                let (p, q) = (f64::midpoint(a, c), f64::midpoint(b, d));
                [p, q, p, q]
            })
        };
        let by_v = |[a, b, c, d]: [f64; 4], e: f64| {
            ((a - b).abs() <= e && (c - d).abs() <= e).then(|| {
                let (p, q) = (f64::midpoint(a, b), f64::midpoint(c, d));
                [p, p, q, q]
            })
        };
        let at = |[a, b, c, d]: [f64; 4], [p, q, r, s]: [f64; 4]| {
            [(a, p), (b, q), (c, r), (d, s)].map(|(x, y)| Point2::new(x, y))
        };
        if let (Some(x), Some(y)) = (by_u(x, near_u), by_v(y, near_v)) {
            (at(x, y), Lines::Along)
        } else if let (Some(x), Some(y)) = (by_v(x, near_u), by_u(y, near_v)) {
            (at(x, y), Lines::Turned)
        } else {
            (*feet, Lines::Any)
        }
    }

    /// `x` in direction `i` moved by whole turns to within half of one of `base`.
    pub(super) fn beside(&self, i: usize, x: f64, base: f64) -> f64 {
        match self.turn.get(i).copied().flatten() {
            Some(p) if p > 0.0 => x - ((x - base) / p).round() * p,
            _ => x,
        }
    }
}

/// Whether `n`'s two ends along `axis` read as one curve at a few points across (a choice of
/// route, not a proof: see the module).
fn closes(n: &NurbsSurface<3>, axis: ParamAxis, size: f64) -> bool {
    let (a, b) = n.knot_vector(axis).ends();
    let across = match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    };
    let (c, d) = n.knot_vector(across).ends();
    let at = |x: f64, y: f64| {
        let uv = match axis {
            ParamAxis::U => [x, y],
            ParamAxis::V => [y, x],
        };
        n.point(uv, [Approach::Above; 2]).ok()
    };
    (0..=4).all(|k| {
        let y = c + (d - c) * f64::from(k) / 4.0;
        match (at(a, y), at(b, y)) {
            (Some(p), Some(q)) => p.iter().zip(&q).all(|(p, q)| (p - q).abs() <= 1e-9 * size),
            _ => false,
        }
    })
}

/// A block before it is composed.
struct Place {
    /// Its box in `from`'s parameters, and the shift and span of `from`'s polynomial there.
    at: [Ivl; 2],
    from: [(Ivl, usize); 2],
    /// `phi` at its corners (`[u0 v0, u1 v0, u0 v1, u1 v1]`), in `to`'s domain.
    phi: [[Ivl; 2]; 4],
    /// The span of `to`'s polynomial there and the box of `phi` on it.
    to: [usize; 2],
    feet: [Ivl; 2],
}

/// The differences over the cell `(u, v)` of `from`, `phi` the bilinear map of its corners' `feet`
/// (`[u0 v0, u1 v0, u0 v1, u1 v1]`), one for each block of it (module docs).
///
/// # Errors
///
/// How to cut the cell ([`Cut`]), where it has more than [`BLOCKS`] blocks or a weight is not proved
/// positive.
pub(super) fn differences(
    from: &NurbsSurface<3>,
    to: &NurbsSurface<3>,
    (u, v): (Ivl, Ivl),
    feet: &[Point2; 4],
    walk: &Walk,
    patches: &mut [Patches; 2],
) -> Result<Vec<Block>, Cut> {
    let (feet, lines) = walk.straight(feet);
    let cut_both = |units| Cut {
        by: (true, true),
        units,
    };
    let places = places(from, to, (u, v), &feet, walk).ok_or_else(|| cut_both(0))?;
    if places.len() > BLOCKS {
        let count = |of: fn(&Place) -> Ivl| {
            let mut x: Vec<u64> = places.iter().map(|p| of(p).lo.to_bits()).collect();
            x.sort_unstable();
            x.dedup();
            x.len()
        };
        let by_u = count(|p| p.at[0]) >= count(|p| p.at[1]);
        return Err(Cut {
            by: (by_u, !by_u),
            units: 0,
        });
    }
    let of = |n: &NurbsSurface<3>| (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let units = units(of(from), of(to), lines);
    let (mut out, mut tried) = (Vec::with_capacity(places.len()), 0);
    for p in &places {
        // before it is tried: a block that fails costs what one that does not costs
        tried += units;
        out.push(Block {
            units,
            on: composed_over((from, to), p, lines, walk, patches)
                .ok_or_else(|| cut_both(tried))?,
            feet: p.feet,
            mid: Point2::new(p.at[0].mid(), p.at[1].mid()),
        });
    }
    Ok(out)
}

/// The blocks of the cell. `None` where a direction of either net cannot be taken into its domain.
fn places(
    from: &NurbsSurface<3>,
    to: &NurbsSurface<3>,
    (u, v): (Ivl, Ivl),
    feet: &[Point2; 4],
    walk: &Walk,
) -> Option<Vec<Place>> {
    let us = read_over(from, ParamAxis::U, u)?;
    let vs = read_over(from, ParamAxis::V, v)?;
    // A corner's place in the cell, `[0, 1]` in each direction, and `phi` there.
    let part = |x: f64, c: Ivl| {
        if c.lo < c.hi {
            (Ivl::from(x) - Ivl::from(c.lo)) / (Ivl::from(c.hi) - Ivl::from(c.lo))
        } else {
            Ivl::from(0.0)
        }
    };
    let maps = [feet.map(|p| p.x), feet.map(|p| p.y)];
    let phi = |s: Ivl, t: Ivl| {
        maps.map(|m| {
            let [a, b, c, d] = m.map(Ivl::from);
            let low = a + s * (b - a);
            let high = c + s * (d - c);
            low + t * (high - low)
        })
    };
    let [near_u, near_v] = walk.near;
    let mut out = Vec::new();
    for &((ou, _, su), in_u) in &us {
        for &((ov, _, sv), in_v) in &vs {
            let whole = [in_u, in_v];
            let over = corners(whole, |x, y| phi(part(x, u), part(y, v)));
            let met = |axis: ParamAxis, x: Ivl, turn: Option<f64>, e: f64| {
                // `phi` is taken no closer than `near`, so what is past a line by less is on it.
                let x = if x.hi - x.lo > 2.0 * e {
                    Ivl::new(x.lo + e, x.hi - e)
                } else {
                    Ivl::from(x.mid())
                };
                homed_by(to, axis, x, turn)
            };
            let [turn_u, turn_v] = walk.turn;
            let (tu, _) = met(ParamAxis::U, hull(over.map(|p| p[0])), turn_u, near_u)?;
            let (tv, _) = met(ParamAxis::V, hull(over.map(|p| p[1])), turn_v, near_v)?;
            for &(ox, bx, sx) in &tu {
                for &(oy, by, sy) in &tv {
                    let mut at = whole;
                    let [mx, my] = maps;
                    for (o, b, map, near) in [(ox, bx, mx, near_u), (oy, by, my, near_v)] {
                        let e = 2.0 * near;
                        let aim = back(b, o);
                        let aim = Ivl::new(round_down(aim.lo - e), round_up(aim.hi + e));
                        let [s, t] = where_in(map, aim);
                        at = [meet(at[0], along(u, s)), meet(at[1], along(v, t))];
                    }
                    // A box of no width is in its neighbours' closure, where `from`'s part has
                    // width. A part of none is the cell's touching an end of `from` that wraps:
                    // the other end's points there may be others, so it is kept.
                    let gone = |x: Ivl, w: Ivl| x.lo > x.hi || (x.lo == x.hi && w.lo < w.hi);
                    if gone(at[0], whole[0]) || gone(at[1], whole[1]) {
                        continue;
                    }
                    let phi = corners(at, |x, y| {
                        let p = phi(part(x, u), part(y, v));
                        [p[0] - ox, p[1] - oy]
                    });
                    let on = [
                        (ParamAxis::U, hull(phi.map(|p| p[0])), bx, near_u),
                        (ParamAxis::V, hull(phi.map(|p| p[1])), by, near_v),
                    ];
                    let feet = on.map(|(axis, x, b, near)| {
                        let e = 2.0 * near;
                        let (lo, hi) = (x.lo.max(b.lo - e), x.hi.min(b.hi + e));
                        let (a, z) = to.knot_vector(axis).ends();
                        if lo > hi {
                            x
                        } else {
                            Ivl::new(lo.clamp(a, z), hi.clamp(a, z))
                        }
                    });
                    out.push(Place {
                        at,
                        from: [(ou, su), (ov, sv)],
                        phi,
                        to: [sx, sy],
                        feet,
                    });
                }
            }
        }
    }
    Some(out)
}

/// The parts of `from` along `axis` over the cell's side `t`, each with its box in the cell's own
/// parameters. Where the cell comes to an end that wraps from inside ([`wraps`]), the row its
/// points there are read from is a part of no width.
fn read_over(from: &NurbsSurface<3>, axis: ParamAxis, t: Ivl) -> Option<Vec<(Span, Ivl)>> {
    let (parts, _) = homed(from, axis, t)?;
    let a = from.knot_vector(axis).ends().0;
    let has = parts.iter().any(|&(_, x, _)| x.lo == a);
    let mut out: Vec<(Span, Ivl)> = parts
        .into_iter()
        .map(|(o, x, s)| ((o, x, s), within(back(x, o), t)))
        .collect();
    // perf: end rows equal to the bit are one curve, and the parts' closure holds it.
    if !has && wraps(from, axis, t) && from.cut_gap(axis) != Some(0.0) {
        let row = from.knot_vector(axis).span(a, Approach::Above).ok()?;
        let (end, a) = (Ivl::from(t.hi), Ivl::from(a));
        out.push(((end - a, a, row), end));
    }
    Some(out)
}

/// A box taken in by the shift `o`, taken back out.
fn back(x: Ivl, o: Ivl) -> Ivl {
    if o.lo == 0.0 && o.hi == 0.0 { x } else { x + o }
}

fn meet(a: Ivl, b: Ivl) -> Ivl {
    Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi))
}

/// `x` kept in `of`, both ends.
fn within(x: Ivl, of: Ivl) -> Ivl {
    Ivl::new(x.lo.clamp(of.lo, of.hi), x.hi.clamp(of.lo, of.hi))
}

/// The part `s` of `c`, `s` within `[0, 1]`, outward.
fn along(c: Ivl, s: (f64, f64)) -> Ivl {
    let w = Ivl::from(c.hi) - Ivl::from(c.lo);
    let at = |s: f64| Ivl::from(c.lo) + Ivl::from(s) * w;
    let lo = if s.0 <= 0.0 { c.lo } else { at(s.0).lo };
    let hi = if s.1 >= 1.0 { c.hi } else { at(s.1).hi };
    Ivl::new(lo.max(c.lo), hi.min(c.hi))
}

/// `of` at a box's corners, `[u0 v0, u1 v0, u0 v1, u1 v1]`.
fn corners<T>([u, v]: [Ivl; 2], of: impl Fn(f64, f64) -> T) -> [T; 4] {
    [
        of(u.lo, v.lo),
        of(u.hi, v.lo),
        of(u.lo, v.hi),
        of(u.hi, v.hi),
    ]
}

/// A box of `[0, 1]^2` holding every point where the bilinear form with corner values `[a, b, c,
/// d]` (`[00, 10, 01, 11]`) is in `aim`: its two sides, an empty one's low end above its high.
///
/// Where the form rises along `s` on both sides `t = 0` and `t = 1` it rises at every `t`, and
/// where it takes a value is `(x - p(t)) / q(t)` with `p`, `q` linear and `q > 0`, monotone in
/// `t`: the two sides' hold the least and the largest. A form that falls is the same turned round;
/// one that does neither leaves that side whole.
fn where_in([a, b, c, d]: [f64; 4], aim: Ivl) -> [(f64, f64); 2] {
    let side = |[a, b, c, d]: [f64; 4]| {
        let one = |x: f64, y: f64| {
            let w = Ivl::from(y) - Ivl::from(x);
            let at = |z: f64| (Ivl::from(z) - Ivl::from(x)) / w;
            if y > x {
                (at(aim.lo).lo, at(aim.hi).hi)
            } else {
                (at(aim.hi).lo, at(aim.lo).hi)
            }
        };
        if !((b > a && d > c) || (b < a && d < c)) {
            return (0.0, 1.0);
        }
        let ((l0, h0), (l1, h1)) = (one(a, b), one(c, d));
        let (lo, hi) = (l0.min(l1), h0.max(h1));
        if lo.is_nan() || hi.is_nan() {
            return (0.0, 1.0);
        }
        // wholly past an end: empty
        if hi < 0.0 || lo > 1.0 {
            return (1.0, 0.0);
        }
        (lo.max(0.0), hi.min(1.0))
    };
    [side([a, b, c, d]), side([a, c, b, d])]
}

/// The difference over one block.
fn composed_over(
    (from, to): (&NurbsSurface<3>, &NurbsSurface<3>),
    p: &Place,
    lines: Lines,
    walk: &Walk,
    [of_from, of_to]: &mut [Patches; 2],
) -> Option<Difference> {
    let ends = |x: Ivl, o: Ivl| [Ivl::from(x.lo).sub_ulp(o), Ivl::from(x.hi).sub_ulp(o)];
    let [(ou, su), (ov, sv)] = p.from;
    let patch = of_from.get(from, (su, sv), [0.0; 2])?;
    let s = patch.part(
        patch.placed(0, ends(p.at[0], ou)),
        patch.placed(1, ends(p.at[1], ov)),
    )?;
    let origin = patch.begins(&s)?;
    let s = patch.about(s, origin)?.each_ref().map(Form::of);

    // `phi` in the box of `to`'s whole span and what counts as on it, each direction in
    // `[0, 1]`: the same polynomial as in a smaller box, nothing divided by that box's width.
    let past = walk.past();
    let patch = of_to.get(to, (p.to[0], p.to[1]), past)?;
    let [pu, pv] = patch.pace?;
    // Where `phi` is past a line of the knot cell, by no more than what counts as on it, the point
    // meant is the one on the line: `T` there and at `phi` are apart by no more than its pace over
    // that. A corner farther past is of points another block holds. A block in the cell adds
    // nothing, so what the cuts come down to is the distance itself (row `PF9336`: added to every
    // block, it left a gap just below the allowance undecided).
    let beyond = |axis: ParamAxis, s: usize, of: fn(&[Ivl; 2]) -> Ivl, most: f64| {
        let k = to.knots(axis);
        let (lo, hi) = (*k.get(s)?, *k.get(s + 1)?);
        let past = |x: &[Ivl; 2]| {
            let x = of(x);
            round_up(lo - x.lo).max(round_up(x.hi - hi))
        };
        Some(p.phi.iter().map(past).fold(0.0, f64::max).min(most))
    };
    let pad = [
        (pu, beyond(ParamAxis::U, p.to[0], |x| x[0], past[0])?),
        (pv, beyond(ParamAxis::V, p.to[1], |x| x[1], past[1])?),
    ]
    .into_iter()
    .filter(|&(_, x)| x > 0.0)
    .fold(0.0, |sum, (pace, x)| round_up(sum + round_up(pace * x)));
    let u = patch.placed(0, p.phi.map(|x| x[0]));
    let v = patch.placed(1, p.phi.map(|x| x[1]));
    let by_u = |[a, b, c, d]: [Ivl; 4]| [a.hull(c), b.hull(d)];
    let by_v = |[a, b, c, d]: [Ivl; 4]| [a.hull(b), c.hull(d)];
    let t = match lines {
        Lines::Along => patch
            .about(patch.part(by_u(u), by_v(v))?, origin)?
            .each_ref()
            .map(Form::of),
        Lines::Turned => {
            let [x, y, z, w] = patch.about(patch.part(by_v(u), by_u(v))?, origin)?;
            [turned(&x)?, turned(&y)?, turned(&z)?, turned(&w)?]
        }
        Lines::Any => {
            let q = patch.about(patch.whole().clone(), origin)?;
            let bu = basis(&bilinear(u)?, to.degree(ParamAxis::U));
            let bv = basis(&bilinear(v)?, to.degree(ParamAxis::V));
            composed(&q, &bu, &bv)?
        }
    };
    let (m, n) = (to.degree(ParamAxis::U), to.degree(ParamAxis::V));
    let (a, b) = s[0].degrees();
    difference(&s, &t, (a + m + n, b + m + n), pad)
}

/// `f` with its two parameters exchanged.
fn turned(f: &Bounded) -> Option<Form> {
    let ((du, dv), c) = (f.f.degrees(), f.f.coefficients());
    let c = (0..=dv)
        .flat_map(|j| c.iter().skip(j).step_by(dv + 1).copied())
        .collect();
    let f = Bounded {
        f: Bernstein2::new_wide(dv, du, c).ok()?,
        err: f.err,
    };
    Some(Form::of(&f))
}

impl Difference {
    /// `|N_k / W_k|` as `size` reads a vector, at its largest, and how much it varies along `u`
    /// and along `v`. `size` bounds a convex function over the vectors whose coordinates are each
    /// within its second argument of the first's.
    pub(super) fn most(&self, size: impl Fn([f64; 3], f64) -> f64) -> (f64, f64, f64) {
        let at: Vec<f64> = self.c.iter().map(|&(d, off)| size(d, off)).collect();
        let top = super::most(at.iter().copied());
        let cols = self.c.len() / self.rows;
        let spread = |line: &mut dyn Iterator<Item = f64>| {
            let (lo, hi) = line.fold((f64::INFINITY, 0.0_f64), |(l, h), x| (l.min(x), h.max(x)));
            hi - lo
        };
        let along_v = at
            .chunks(cols)
            .map(|r| spread(&mut r.iter().copied()))
            .fold(0.0, f64::max);
        let along_u = (0..cols)
            .map(|j| spread(&mut at.iter().skip(j).step_by(cols).copied()))
            .fold(0.0, f64::max);
        (top, along_u, along_v)
    }
}

/// Whether a weight is proved positive (one not a number is not).
pub(super) const fn positive(w: Ivl) -> bool {
    w.lo > 0.0
}

fn hull(x: [Ivl; 4]) -> Ivl {
    let [a, b, c, d] = x;
    a.hull(b).hull(c.hull(d))
}

/// The bilinear form with the corner values `[u0 v0, u1 v0, u0 v1, u1 v1]`, and one less it.
fn bilinear([a, b, c, d]: [Ivl; 4]) -> Option<[Form; 2]> {
    let s = [a, c, b, d];
    let r = s.map(|s| Ivl::from(1.0) - s);
    Some([&bounded(1, 1, &s)?, &bounded(1, 1, &r)?].map(Form::of))
}

/// The form with these coefficients, enclosed: their middles, and the largest half-width.
pub(super) fn bounded(du: usize, dv: usize, c: &[Ivl]) -> Option<Bounded> {
    let mid: Vec<f64> = c.iter().map(|x| x.mid()).collect();
    let err = c
        .iter()
        .zip(&mid)
        .map(|(x, &m)| round_up(x.hi - m).max(round_up(m - x.lo)))
        .fold(0.0, f64::max);
    if !err.is_finite() {
        return None;
    }
    let f = Bernstein2::new_wide(du, dv, mid).ok()?;
    Some(Bounded { f, err })
}

/// `sum_i B_i(s) sum_j Q_ij B_j(r)`, homogeneous.
fn composed(q: &Forms, bu: &[Form], bv: &[Form]) -> Option<[Form; 4]> {
    let of = |q: &Bounded| -> Option<Form> {
        let mut sum: Option<Form> = None;
        for (bi, row) in bu.iter().zip(q.f.coefficients().chunks(bv.len())) {
            let mut inner: Option<Form> = None;
            for (bj, &x) in bv.iter().zip(row) {
                match &mut inner {
                    None => inner = Some(bj.scaled(x)),
                    Some(a) => a.add(bj, x),
                }
            }
            let mut inner = inner?;
            // what the points' own widths add: each at most the form's times the basis
            let wide = bv
                .iter()
                .fold(0.0, |w, bj| round_up(w + round_up(q.err * bj.most())));
            inner.widen(wide);
            let term = bi.times(&inner);
            match &mut sum {
                None => sum = Some(term),
                Some(a) => a.add(&term, 1.0),
            }
        }
        sum
    };
    let [x, y, z, w] = q;
    Some([of(x)?, of(y)?, of(z)?, of(w)?])
}

/// Bounds of `|T_u|` and `|T_v|` over the box of sides `(wu, wv)` whose homogeneous net is `q`: with
/// `T = A / W`, `T_u = (A_u - T W_u) / W`, the partials' coefficients the net's differences. `None`
/// where a weight is not proved positive.
pub(super) fn paces(q: &[Vec<[Ivl; 4]>], (wu, wv): (f64, f64)) -> Option<[f64; 2]> {
    let (mut least, mut reach) = (f64::INFINITY, 0.0_f64);
    for h in q.iter().flatten() {
        if !positive(h[3]) {
            return None;
        }
        least = least.min(h[3].lo);
        reach = reach.max(norm([h[0] / h[3], h[1] / h[3], h[2] / h[3]]).mag());
    }
    let of = |pairs: &mut dyn Iterator<Item = ([Ivl; 4], [Ivl; 4])>, degree: usize, w: f64| {
        let step = pairs.fold(0.0_f64, |m, (a, b)| {
            let ([ax, ay, az, aw], [bx, by, bz, bw]) = (a, b);
            let turn = round_up(reach * (bw - aw).mag());
            m.max(round_up(norm([bx - ax, by - ay, bz - az]).mag() + turn))
        });
        #[allow(clippy::cast_precision_loss)] // a degree
        let by = degree as f64 / w * (1.0 + 4.0 * f64::EPSILON);
        round_up(round_up(step * by) / least)
    };
    let cols = q.first()?.len();
    let along_u = q
        .iter()
        .zip(q.iter().skip(1))
        .flat_map(|(a, b)| a.iter().copied().zip(b.iter().copied()));
    let along_v = q
        .iter()
        .flat_map(|r| r.iter().copied().zip(r.iter().skip(1).copied()));
    Some([
        of(&mut { along_u }, q.len() - 1, wu),
        of(&mut { along_v }, cols - 1, wv),
    ])
}

/// `S - T` of two homogeneous forms over one denominator, written with the degrees `degrees`, `T`
/// known to `pad`; `None` where a coefficient of the denominator is not proved positive.
fn difference(
    s: &[Form; 4],
    t: &[Form; 4],
    degrees: (usize, usize),
    pad: f64,
) -> Option<Difference> {
    let ([sx, sy, sz, sw], [tx, ty, tz, tw]) = (s, t);
    let full = |f: Form| {
        if f.degrees() == degrees {
            f
        } else {
            f.raised_to(degrees)
        }
    };
    let one = |a: &Form, b: &Form| {
        let mut n = a.times(tw);
        n.add(&b.times(sw), -1.0);
        full(n)
    };
    let (x, y, z) = (one(sx, tx), one(sy, ty), one(sz, tz));
    let w = full(sw.times(tw));
    if ![&x, &y, &z, &w].iter().all(|f| f.is_finite()) {
        return None;
    }
    let err = x.err().max(y.err()).max(z.err());
    let (du, dv) = degrees;
    let [cx, cy, cz, cw] = [&x, &y, &z, &w].map(Form::coefficients);
    let c = cx
        .iter()
        .zip(cy)
        .zip(cz.iter().zip(cw))
        .zip(binomials(du, dv))
        .map(|(((&x, &y), (&z, &m)), k)| {
            let least = round_down(round_down(m / k) - w.err());
            // The quotient of numbers within `err` and `w.err` of these is within `(err + |n / m|
            // w.err) / W` of `n / m`, `W` the least the denominator may be.
            (least > 0.0).then(|| {
                let d = [x, y, z].map(|n| n / m);
                let far = d[0].abs().max(d[1].abs()).max(d[2].abs());
                let off = round_up(round_up(err + round_up(far * w.err())) / least);
                (
                    d,
                    round_up(round_up(off + round_up(far * f64::EPSILON)) + pad),
                )
            })
        })
        .collect::<Option<Vec<_>>>()?;
    Some(Difference { rows: du + 1, c })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]
mod tests {
    use super::super::{Part, Sheet, SheetGap, WholeCell, longest, slid_bound};
    use super::*;
    use crate::surface::Surface;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// Every point of the unit square whose value is in the aim lies in the box, for forms that
    /// rise, fall, turn over between their sides or stand still along a side.
    #[test]
    fn the_box_holds_every_point_in_the_aim() {
        let values = [-1.5, -0.25, 0.0, 0.5, 2.0];
        let aims = [(-0.5, 0.25), (0.0, 0.0), (0.4, 3.0), (-9.0, 9.0)];
        for k in 0..625 {
            let at = |d: usize| values[k / d % 5];
            let form = [at(1), at(5), at(25), at(125)];
            for (lo, hi) in aims {
                let [s, t] = where_in(form, Ivl::new(lo, hi));
                for n in 0..289 {
                    let (x, y) = (f64::from(n % 17) / 16.0, f64::from(n / 17) / 16.0);
                    let [a, b, c, d] = form;
                    let low = a + x * (b - a);
                    let z = low + y * (c + x * (d - c) - low);
                    if lo <= z && z <= hi {
                        assert!(
                            s.0 <= x && x <= s.1 && t.0 <= y && y <= t.1,
                            "{form:?} in {lo}..{hi} at {x}, {y}: {s:?} {t:?}"
                        );
                    }
                }
            }
        }
    }

    /// The polygon `xz` run along y over `[0, 1]`, its corners at the parameters `at`.
    fn fence(xz: &[[f64; 2]], at: &[f64]) -> NurbsSurface<3> {
        let (first, last) = (at[0], at[at.len() - 1]);
        let knots = [&[first], at, &[last]].concat();
        let points = xz.iter().flat_map(|&[x, z]| [[x, 0.0, z], [x, 1.0, z]]);
        NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(xz.len(), 2, points.collect()).unwrap(),
            None,
        )
        .unwrap()
    }

    /// A polygon that ends `G` short of where it starts, its period stated.
    const G: f64 = 1e-8;
    fn stated() -> NurbsSurface<3> {
        let (g, z) = ([G, 0.0], [0.0, 0.0]);
        fence(
            &[g, [1.0 + G, 0.0], [1.0, 1.0], [-1.0, 1.0], [-1.0, 0.0], z],
            &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0],
        )
        .with_stated_period(ParamAxis::U)
        .unwrap()
    }

    fn feet(u: (f64, f64), v: (f64, f64)) -> [Point2; 4] {
        [(u.0, v.0), (u.1, v.0), (u.0, v.1), (u.1, v.1)].map(|(x, y)| Point2::new(x, y))
    }

    /// Row `PF7584`: a strip lies in one plane with both ends of a net whose stated period joins
    /// two rows `G` apart. The point of it midway in that gap is `G / 2` from the net, so neither
    /// block may slide its foot across the gap and call the strip on the net.
    #[test]
    fn no_foot_slides_across_a_stated_period_whose_ends_stand_apart() {
        let to = stated();
        let strip = fence(&[[-0.1, 0.0], [0.1 + G, 0.0]], &[0.0, 1.0]);
        let walk = Walk::of(&to, 1e-9);
        let (u, v) = (Ivl::new(0.0, 1.0), Ivl::new(0.25, 0.75));
        let found = walk.beside(0, 0.1, 4.9);
        assert_eq!(found, 5.1);
        let blocks = differences(
            &strip,
            &to,
            (u, v),
            &feet((4.9, found), (0.25, 0.75)),
            &walk,
            &mut Default::default(),
        );
        let blocks = blocks.unwrap();
        assert_eq!(blocks.len(), 2);
        let to = Surface::from(to);
        for b in blocks {
            let far = b.on.most(longest).0;
            let parts = [Part::Net(b.on)];
            let slid = slid_bound(&to, (0.0, 0.0), &parts, b.feet, far).unwrap();
            let bound = slid.upper;
            assert!((0.499 * G..1e-6).contains(&bound), "{bound} {:?}", b.feet);
        }
    }

    /// The same net as the one measured: a cell that starts at its wrapped end touches the last
    /// row there and runs on from the first, `G` away. The row it touches is not in the closure
    /// of what it runs on over, so it has a block of its own.
    #[test]
    fn a_wrapped_end_the_cell_only_touches_is_measured() {
        let (from, v) = (stated(), Ivl::new(0.25, 0.75));
        // From the first row's side: the last row's points are `G` off its end.
        let to = fence(&[[G, 0.0], [1.0 + G, 0.0]], &[0.0, 1.0]);
        let walk = Walk::of(&to, 1e-9);
        let over = feet((0.0, 0.1), (0.25, 0.75));
        let blocks = differences(
            &from,
            &to,
            (Ivl::new(5.0, 5.1), v),
            &over,
            &walk,
            &mut Default::default(),
        )
        .unwrap();
        let far = blocks.iter().map(|b| b.on.most(longest).0);
        assert!(far.fold(0.0, f64::max) >= 0.999 * G);
        // And from the last row's side.
        let to = fence(&[[-1.0, 0.0], [0.0, 0.0]], &[0.0, 1.0]);
        let walk = Walk::of(&to, 1e-9);
        let over = feet((0.9, 1.0), (0.25, 0.75));
        let blocks = differences(
            &from,
            &to,
            (Ivl::new(-0.1, 0.0), v),
            &over,
            &walk,
            &mut Default::default(),
        )
        .unwrap();
        let far = blocks.iter().map(|b| b.on.most(longest).0);
        assert!(far.fold(0.0, f64::max) >= 0.999 * G);
    }

    /// A cell that ends at the high end of a stated period from inside: the net's points on that side
    /// are the first row's, `G` off a net that ends with the last.
    #[test]
    fn the_row_read_at_the_end_of_a_stated_period_is_measured_from_inside() {
        let (from, v) = (stated(), Ivl::new(0.25, 0.75));
        let to = fence(&[[-1.0, 0.0], [0.0, 0.0]], &[0.0, 1.0]);
        let walk = Walk::of(&to, 1e-9);
        let over = feet((0.9, 1.0), (0.25, 0.75));
        let blocks = differences(
            &from,
            &to,
            (Ivl::new(4.9, 5.0), v),
            &over,
            &walk,
            &mut Default::default(),
        )
        .unwrap();
        assert_eq!(blocks.len(), 2);
        let far = blocks.iter().map(|b| b.on.most(longest).0);
        assert!(far.fold(0.0, f64::max) >= 0.999 * G);
    }

    /// Both periods stated, the end rows apart by `G` along x in the one and along z in the other: the
    /// corner of the cell is read at the first row of both, `sqrt(2) G` off, farther than any point
    /// of its sides.
    #[test]
    fn a_corner_at_the_ends_of_two_stated_periods_is_measured() {
        let turn = [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
        ];
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]).unwrap();
        let points = (0..36).map(|k| {
            let (i, j) = (k / 6, k % 6);
            let ([a, b], [c, d]) = (turn[i], turn[j]);
            let (x, z) = (if i == 0 { G } else { 0.0 }, if j == 0 { G } else { 0.0 });
            [a + x, c, b + d + z]
        });
        let net = Net::new(6, 6, points.collect()).unwrap();
        let from = NurbsSurface::new(knots(), knots(), net, None)
            .unwrap()
            .with_stated_period(ParamAxis::U)
            .unwrap()
            .with_stated_period(ParamAxis::V)
            .unwrap();
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let flat = [[-1.0, -1.0], [-1.0, 0.0], [0.0, -1.0], [0.0, 0.0]];
        let flat = flat.map(|[x, y]| [x, y, 0.0]).to_vec();
        let to = NurbsSurface::new(line(), line(), Net::new(2, 2, flat).unwrap(), None).unwrap();
        let walk = Walk::of(&to, 1e-9);
        let side = Ivl::new(4.9, 5.0);
        let over = feet((0.9, 1.0), (0.9, 1.0));
        let blocks = differences(
            &from,
            &to,
            (side, side),
            &over,
            &walk,
            &mut Default::default(),
        )
        .unwrap();
        assert_eq!(blocks.len(), 4);
        let far = blocks.iter().map(|b| b.on.most(longest).0);
        assert!(far.fold(0.0, f64::max) >= 1.414 * G);
    }

    /// A net of degrees 3 by 2, its weights uneven, with two knot cells along `u`.
    fn bent(shift: f64) -> NurbsSurface<3> {
        let u = vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0];
        let v = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for k in 0..15_u32 {
            let (i, j) = (f64::from(k / 3), f64::from(k % 3));
            points.push([
                100.0 + 2.0 * i,
                3.0 * j - 0.2 * i * j,
                0.3 * i * i - j + shift,
            ]);
            weights.push(1.0 + 0.1 * i - 0.07 * j * i);
        }
        NurbsSurface::new(
            KnotVector::new(3, u).unwrap(),
            KnotVector::new(2, v).unwrap(),
            Net::new(5, 3, points).unwrap(),
            Some(Net::new(5, 3, weights).unwrap()),
        )
        .unwrap()
    }

    /// Row `PF9336`: a cell whose lines run along `to`'s, either way, is read as a part of `to`'s own
    /// polynomial, and gives the coefficients the whole composition does.
    #[test]
    fn a_straight_cell_is_composed_as_any_other() {
        let (from, to) = (bent(0.0), bent(0.01));
        let walk = Walk::of(&to, 1e-9);
        let (u, v) = (Ivl::new(0.05, 0.35), Ivl::new(0.2, 0.7));
        let turned = [[0.1, 0.3], [0.1, 0.6], [0.35, 0.3], [0.35, 0.6]].map(Point2::from);
        for (over, lines) in [
            (feet((0.1, 0.35), (0.3, 0.6)), Lines::Along),
            (turned, Lines::Turned),
        ] {
            let (over, found) = walk.straight(&over);
            assert_eq!(found, lines);
            let places = places(&from, &to, (u, v), &over, &walk).unwrap();
            assert_eq!(places.len(), 1);
            let mut kept = <[Patches; 2]>::default();
            let mut of =
                |lines| composed_over((&from, &to), &places[0], lines, &walk, &mut kept).unwrap();
            let (a, b) = (of(lines), of(Lines::Any));
            assert_eq!((a.rows, a.c.len()), (b.rows, b.c.len()));
            for ((p, e), (q, f)) in a.c.iter().zip(&b.c) {
                assert!(e + f < 1e-10, "{e} {f}");
                assert!(
                    p.iter().zip(q).all(|(p, q)| (p - q).abs() <= e + f),
                    "{p:?} {q:?}"
                );
            }
        }
        // Past what the feet are known to, no line is taken for straight.
        let mut skew = feet((0.1, 0.35), (0.3, 0.6));
        skew[3].x += 1e-6;
        assert_eq!(walk.straight(&skew), (skew, Lines::Any));
    }

    /// Row `PF9336`: what a block is charged follows its degrees.
    #[test]
    fn a_block_costs_units_by_its_degrees() {
        for lines in [Lines::Along, Lines::Turned, Lines::Any] {
            assert_eq!(units((1, 1), (2, 2), lines), 1);
            assert_eq!(units((3, 3), (3, 3), lines), 1);
            assert!(units((10, 10), (5, 5), lines) > 1);
            assert!(units((14, 14), (7, 7), lines) > units((10, 10), (5, 5), lines));
        }
    }

    /// Row `PF9336`: a net and the same net moved by just less than the allowance: the bound comes
    /// down to the distance, so it is proved, and in few units.
    #[test]
    fn a_gap_just_below_the_allowance_is_proved() {
        use crate::gap::sheet::sheet_surface_gap;
        let allowance = 1e-5;
        let of = |shift: f64, line: Option<f64>, until: f64| {
            let to = bent(shift);
            let to = match line {
                Some(t) => to.insert_knot(ParamAxis::U, t, 1).unwrap(),
                None => to,
            };
            let (from, to) = (Surface::from(bent(0.0)), Surface::from(to));
            let cell = Extent2d::from_bounds(0.1, 0.1, until, 0.9).unwrap();
            let mut budget = Budget::new(1 << 14);
            let mut whole = WholeCell;
            sheet_surface_gap(
                &from,
                cell,
                &mut whole,
                &to,
                allowance,
                &mut budget,
                &Stop::new(),
            )
        };
        // within one knot cell, across a line both have, and across one of `to`'s alone
        for (line, until) in [(None, 0.35), (None, 0.7), (Some(0.27), 0.35)] {
            for part in [0.9999, -0.9999] {
                let got = of(part * allowance, line, until);
                let within = matches!(got, Ok(SheetGap::Within { bound }) if bound <= allowance);
                assert!(within, "{line:?} {until} {part}: {got:?}");
            }
        }
    }

    /// Row `PF9336`: a block that fails is charged, and so are those tried before it. The net's last
    /// row weighs so little that its polynomial, read a little past the net's end, has no positive
    /// weight, so of the two blocks of the whole net the second fails.
    #[test]
    fn the_blocks_tried_before_a_cut_are_charged() {
        let steps = |cells: [f64; 3], times: [usize; 3]| -> Vec<f64> {
            let knots = cells.into_iter().zip(times);
            knots.flat_map(|(t, n)| std::iter::repeat_n(t, n)).collect()
        };
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        for k in 0..21 * 11_u32 {
            let (i, j) = (f64::from(k / 11), f64::from(k % 11));
            points.push([i / 20.0, j / 10.0, 0.0]);
            weights.push(if k / 11 == 20 { 1e-10 } else { 1.0 });
        }
        let net = NurbsSurface::new(
            KnotVector::new(10, steps([0.0, 0.5, 1.0], [11, 10, 11])).unwrap(),
            KnotVector::new(10, steps([0.0, 0.5, 1.0], [11, 0, 11])).unwrap(),
            Net::new(21, 11, points).unwrap(),
            Some(Net::new(21, 11, weights).unwrap()),
        )
        .unwrap();
        let one = units((10, 10), (10, 10), Lines::Along);
        assert_eq!(one, 5);
        let walk = Walk::of(&net, 1e-5);
        let v = (0.0, 1.0);
        let over = |u: (f64, f64)| {
            let cell = (Ivl::new(u.0, u.1), Ivl::new(v.0, v.1));
            let mut kept = Default::default();
            differences(&net, &net, cell, &feet(u, v), &walk, &mut kept)
                .map(|b| b.iter().map(|b| b.units).sum::<u64>())
        };
        let cut = |units| {
            Err(Cut {
                by: (true, true),
                units,
            })
        };
        assert_eq!(over((0.0, 0.4)), Ok(one));
        assert_eq!(over((0.6, 1.0)), cut(one));
        assert_eq!(over((0.0, 1.0)), cut(2 * one));

        // The search charges what the cell's bound carries.
        let from = Surface::from(net);
        let cell = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let mut sheet = Sheet::of(&from, &from, cell, 1e-5);
        let (mut budget, stop) = (Budget::new(2048), Stop::new());
        let corners = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)].map(|(x, y)| {
            sheet
                .corner(Point2::new(x, y), 1e-5, &mut budget, &stop)
                .unwrap()
        });
        assert_eq!(sheet.bound(cell, &corners).units, 2 * one);
        let feet_alone = budget.used();
        let mut sheet = Sheet::of(&from, &from, cell, 1e-5);
        let mut budget = Budget::new(2048);
        sheet
            .cell(cell, None, &mut WholeCell, &mut budget, &stop)
            .unwrap();
        assert!(
            budget.used() >= feet_alone + 1 + 2 * one,
            "{}",
            budget.used()
        );
    }

    /// Row `PF9336`: a cell of too many blocks is cut before any is tried, and costs none.
    #[test]
    fn a_cell_cut_before_any_block_is_tried_costs_none() {
        let n = 6_u32;
        let knots = || {
            let mid = (0..=n).map(|i| f64::from(i) / f64::from(n));
            let all = std::iter::once(0.0).chain(mid).chain(std::iter::once(1.0));
            KnotVector::new(1, all.collect()).unwrap()
        };
        let side = n as usize + 1;
        let points = (0..=n).flat_map(|i| (0..=n).map(move |j| [f64::from(i), f64::from(j), 0.0]));
        let net = Net::new(side, side, points.collect()).unwrap();
        let net = NurbsSurface::new(knots(), knots(), net, None).unwrap();
        let (one, walk) = ((0.0, 1.0), Walk::of(&net, 1e-5));
        let mut kept = <[Patches; 2]>::default();
        let whole = (Ivl::new(0.0, 1.0), Ivl::new(0.0, 1.0));
        let got = differences(&net, &net, whole, &feet(one, one), &walk, &mut kept);
        assert_eq!(got.map(|b| b.len()).unwrap_err().units, 0);
    }
}
