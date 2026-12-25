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
//! The coordinates are taken from a corner of the block, so the rounding is of the block's size
//! and not of its distance from the origin; each form carries its rounding ([`Bounded`]).

use scx_algo::bernstein::{Bernstein2, Bounded, binomial};
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::jet::norm;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::compose::{MOST, box_net};
use super::super::nurbs::{Part as Span, homed, homed_by, wraps};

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
}

/// A rational polynomial over a block: its homogeneous coefficients, `rows` along `u`.
pub(super) struct Difference {
    rows: usize,
    c: Vec<([Ivl; 3], Ivl)>,
    /// How far `T` moves at most while `phi` is brought onto its polynomial ([`Walk::near`]).
    pad: f64,
}

/// Whether the difference of `from` and `to` is formed here: read from their degrees, before
/// anything else. Higher ones keep to the partials' enclosures.
pub(super) fn composes(from: &NurbsSurface<3>, to: &NurbsSurface<3>) -> bool {
    let d = |n: &NurbsSurface<3>| (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let ((a, b), (m, n)) = (d(from), d(to));
    a.max(b) + m + n <= MOST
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
/// The directions `(u, v)` to cut the cell in, where it has more than [`BLOCKS`] blocks or a
/// weight is not proved positive.
pub(super) fn differences(
    from: &NurbsSurface<3>,
    to: &NurbsSurface<3>,
    (u, v): (Ivl, Ivl),
    feet: &[Point2; 4],
    walk: &Walk,
) -> Result<Vec<Block>, (bool, bool)> {
    let places = places(from, to, (u, v), feet, walk).ok_or((true, true))?;
    if places.len() > BLOCKS {
        let count = |of: fn(&Place) -> Ivl| {
            let mut x: Vec<u64> = places.iter().map(|p| of(p).lo.to_bits()).collect();
            x.sort_unstable();
            x.dedup();
            x.len()
        };
        let by_u = count(|p| p.at[0]) >= count(|p| p.at[1]);
        return Err((by_u, !by_u));
    }
    places
        .iter()
        .map(|p| {
            Some(Block {
                on: composed_over(from, to, p, walk)?,
                feet: p.feet,
                mid: Point2::new(p.at[0].mid(), p.at[1].mid()),
            })
        })
        .collect::<Option<Vec<_>>>()
        .ok_or((true, true))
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
// perf: a block costs its coefficients, about the square of the degrees' sum each way, and is
// charged as one unit whatever they are (docs/88, PF7584), so a budget bounds the time less well
// for two nets of high degree.
fn composed_over(
    from: &NurbsSurface<3>,
    to: &NurbsSurface<3>,
    p: &Place,
    walk: &Walk,
) -> Option<Difference> {
    let ends = |x: Ivl, o: Ivl| (Ivl::from(x.lo).sub_ulp(o), Ivl::from(x.hi).sub_ulp(o));
    let [(ou, su), (ov, sv)] = p.from;
    let s = box_net(from, (su, sv), (ends(p.at[0], ou), ends(p.at[1], ov)))?;
    let first = s.first()?.first()?;
    let &[x, y, z, w] = first;
    if !positive(w) {
        return None;
    }
    let origin = [x, y, z].map(|x| (x / w).mid());
    let s = forms(&s, origin)?;

    // `phi` in the box of `to`'s whole span and what counts as on it, each direction in
    // `[0, 1]`: the same polynomial as in a smaller box, nothing divided by that box's width.
    let past = walk.near.map(|e| 2.0 * e);
    let span = |axis: ParamAxis, s: usize, past: f64| {
        let k = to.knots(axis);
        Some((
            round_down(*k.get(s)? - past),
            round_up(*k.get(s + 1)? + past),
        ))
    };
    let basis = |axis: ParamAxis, phi: [Ivl; 4], (lo, hi): (f64, f64)| {
        basis(&placed(phi, lo, hi)?, to.degree(axis))
    };
    let ku = span(ParamAxis::U, p.to[0], past[0])?;
    let kv = span(ParamAxis::V, p.to[1], past[1])?;
    let bu = basis(ParamAxis::U, p.phi.map(|x| x[0]), ku)?;
    let bv = basis(ParamAxis::V, p.phi.map(|x| x[1]), kv)?;
    let iv = |(a, b): (f64, f64)| (Ivl::from(a), Ivl::from(b));
    let q = box_net(to, (p.to[0], p.to[1]), (iv(ku), iv(kv)))?;
    let q = forms_net(&q, origin);
    let mut d = difference(&s, &composed(&q, &bu, &bv)?)?;
    // `phi` may be past the line by what counts as on it: `T` there and on the line are apart by
    // no more than its pace over that.
    let [pu, pv] = paces(&q, (ku.1 - ku.0, kv.1 - kv.0))?;
    d.pad = round_up(round_up(pu * past[0]) + round_up(pv * past[1]));
    Some(d)
}

impl Difference {
    /// `|N_k / W_k|` as `size` reads a vector, at its largest, and how much it varies along `u`
    /// and along `v`. `size` is a bound of a convex function of the vector.
    pub(super) fn most(&self, size: impl Fn([Ivl; 3]) -> f64) -> (f64, f64, f64) {
        let at: Vec<f64> = self
            .c
            .iter()
            .map(|&(n, w)| size(n.map(|x| x / w + Ivl::new(-self.pad, self.pad))))
            .collect();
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
fn positive(w: Ivl) -> bool {
    w.lo > 0.0
}

fn hull(x: [Ivl; 4]) -> Ivl {
    let [a, b, c, d] = x;
    a.hull(b).hull(c.hull(d))
}

/// The bilinear form with the corner values `x` (`[u0 v0, u1 v0, u0 v1, u1 v1]`), taken to
/// `[0, 1]` over `[lo, hi]`: itself and one less it.
fn placed([a, b, c, d]: [Ivl; 4], lo: f64, hi: f64) -> Option<[Bounded; 2]> {
    let w = Ivl::from(hi) - Ivl::from(lo);
    let s = [a, c, b, d].map(|x| (x - Ivl::from(lo)) / w);
    let r = s.map(|s| Ivl::from(1.0) - s);
    Some([bounded(1, 1, &s)?, bounded(1, 1, &r)?])
}

/// The form with these coefficients, enclosed: their middles, and the largest half-width.
fn bounded(du: usize, dv: usize, c: &[Ivl]) -> Option<Bounded> {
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

/// `B_i^m(s) = C(m, i) s^i (1 - s)^(m - i)` for each `i`, all of degree `m` in each direction.
fn basis([s, r]: &[Bounded; 2], m: usize) -> Option<Vec<Bounded>> {
    let powers = |x: &Bounded| -> Option<Vec<Bounded>> {
        let mut out = vec![Bounded::exact(Bernstein2::constant(1.0))];
        for _ in 0..m {
            out.push(out.last()?.mul_wide(x).ok()?);
        }
        Some(out)
    };
    let (s, r) = (powers(s)?, powers(r)?);
    s.iter()
        .zip(r.iter().rev())
        .enumerate()
        .map(|(i, (a, b))| Some(a.mul_wide(b).ok()?.scale(binomial(m, i))))
        .collect()
}

/// A net's homogeneous points about `origin`.
fn forms_net(net: &[Vec<[Ivl; 4]>], origin: [f64; 3]) -> Vec<Vec<[Ivl; 4]>> {
    let [ox, oy, oz] = origin.map(Ivl::from);
    net.iter()
        .map(|r| {
            r.iter()
                .map(|&[x, y, z, w]| [x - w * ox, y - w * oy, z - w * oz, w])
                .collect()
        })
        .collect()
}

/// The four homogeneous forms of a net about `origin`.
fn forms(net: &[Vec<[Ivl; 4]>], origin: [f64; 3]) -> Option<[Bounded; 4]> {
    let net = forms_net(net, origin);
    let (du, dv) = (
        net.len().checked_sub(1)?,
        net.first()?.len().checked_sub(1)?,
    );
    let of = |of: fn(&[Ivl; 4]) -> Ivl| {
        let c: Vec<Ivl> = net.iter().flatten().map(of).collect();
        bounded(du, dv, &c)
    };
    Some([of(|h| h[0])?, of(|h| h[1])?, of(|h| h[2])?, of(|h| h[3])?])
}

/// `sum_i B_i(s) sum_j Q_ij B_j(r)`, homogeneous.
fn composed(q: &[Vec<[Ivl; 4]>], bu: &[Bounded], bv: &[Bounded]) -> Option<[Bounded; 4]> {
    let of = |of: fn(&[Ivl; 4]) -> Ivl| -> Option<Bounded> {
        let mut sum: Option<Bounded> = None;
        for (bi, row) in bu.iter().zip(q) {
            let mut inner: Option<Bounded> = None;
            // what the points' own widths add: each at most its half-width times the basis
            let mut wide = 0.0_f64;
            for (bj, x) in bv.iter().zip(row) {
                let x = of(x);
                let m = x.mid();
                let half = round_up(x.hi - m).max(round_up(m - x.lo));
                wide =
                    round_up(wide + round_up(half * round_up(bj.f.max_abs_coefficient() + bj.err)));
                inner = Some(match inner {
                    None => bj.scale(m),
                    Some(a) => a.plus_scaled(bj, m).ok()?,
                });
            }
            let mut inner = inner?;
            inner.err = round_up(inner.err + wide);
            let term = bi.mul_wide(&inner).ok()?;
            sum = Some(match sum {
                None => term,
                Some(a) => a.plus_scaled(&term, 1.0).ok()?,
            });
        }
        sum
    };
    Some([of(|h| h[0])?, of(|h| h[1])?, of(|h| h[2])?, of(|h| h[3])?])
}

/// Bounds of `|T_u|` and `|T_v|` over the box of sides `(wu, wv)` whose homogeneous net is `q`: with
/// `T = A / W`, `T_u = (A_u - T W_u) / W`, the partials' coefficients the net's differences. `None`
/// where a weight is not proved positive.
fn paces(q: &[Vec<[Ivl; 4]>], (wu, wv): (f64, f64)) -> Option<[f64; 2]> {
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

/// `S - T` of two homogeneous forms over one denominator; `None` where a coefficient of that is
/// not proved positive.
fn difference(s: &[Bounded; 4], t: &[Bounded; 4]) -> Option<Difference> {
    let ([sx, sy, sz, sw], [tx, ty, tz, tw]) = (s, t);
    let one = |a: &Bounded, b: &Bounded| {
        a.mul_wide(tw)
            .ok()?
            .plus_scaled(&b.mul_wide(sw).ok()?, -1.0)
            .ok()
    };
    let (x, y, z) = (one(sx, tx)?, one(sy, ty)?, one(sz, tz)?);
    let w = sw.mul_wide(tw).ok()?;
    let (du, dv) = w.f.degrees();
    if [&x, &y, &z].iter().any(|n| n.f.degrees() != (du, dv)) {
        return None;
    }
    let at = |f: &Bounded, k: usize| -> Option<Ivl> {
        let c = *f.f.coefficients().get(k)?;
        Some(Ivl::from(c) + Ivl::new(-f.err, f.err))
    };
    let c = (0..(du + 1) * (dv + 1))
        .map(|k| {
            let w = at(&w, k)?;
            (w.lo > 0.0).then_some(([at(&x, k)?, at(&y, k)?, at(&z, k)?], w))
        })
        .collect::<Option<Vec<_>>>()?;
    Some(Difference {
        rows: du + 1,
        c,
        pad: 0.0,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]
mod tests {
    use super::super::{Part, slid_bound};
    use super::*;
    use crate::surface::Surface;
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
        );
        let blocks = blocks.unwrap();
        assert_eq!(blocks.len(), 2);
        let to = Surface::from(to);
        for b in blocks {
            let far = b.on.most(|x| norm(x).mag()).0;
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
        let blocks = differences(&from, &to, (Ivl::new(5.0, 5.1), v), &over, &walk).unwrap();
        let far = blocks.iter().map(|b| b.on.most(|x| norm(x).mag()).0);
        assert!(far.fold(0.0, f64::max) >= 0.999 * G);
        // And from the last row's side.
        let to = fence(&[[-1.0, 0.0], [0.0, 0.0]], &[0.0, 1.0]);
        let walk = Walk::of(&to, 1e-9);
        let over = feet((0.9, 1.0), (0.25, 0.75));
        let blocks = differences(&from, &to, (Ivl::new(-0.1, 0.0), v), &over, &walk).unwrap();
        let far = blocks.iter().map(|b| b.on.most(|x| norm(x).mag()).0);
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
        let blocks = differences(&from, &to, (Ivl::new(4.9, 5.0), v), &over, &walk).unwrap();
        assert_eq!(blocks.len(), 2);
        let far = blocks.iter().map(|b| b.on.most(|x| norm(x).mag()).0);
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
        let blocks = differences(&from, &to, (side, side), &over, &walk).unwrap();
        assert_eq!(blocks.len(), 4);
        let far = blocks.iter().map(|b| b.on.most(|x| norm(x).mag()).0);
        assert!(far.fold(0.0, f64::max) >= 1.414 * G);
    }
}
