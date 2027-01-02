// Written for solidcorex. Apache-2.0.
//! The wall beside a stored NURBS support whose pieces meet with the same normals (row PF6407).
//!
//! An exact cylinder's two quarters meet on a full knot with normals about `1e-16` rad apart,
//! its points being rounded: at some stations the ball then has its foot on neither piece. The
//! balls of a varying radius are proved on one nearby wall instead, the net of [`Corrected`]
//! ([`super::Blend::new`] chooses it once, by the size): the same one at every station, in the section, the progress and the net. It is never written in `f64`. A proof
//! reads it by the stored wall's own partials, each widened by the moved points' ([`Wall`],
//! [`Off`]); an enclosure so widened holds the stored wall too.

use std::sync::{Arc, OnceLock};

use scx_num::interval::Ivl;
use scx_num::rational::Rational;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::walk::{BATCH, whole};
use crate::Surface;
use crate::patch::{Jet, OnCopy, Patch};

/// How far a point may be moved, in units of half a unit in the last place of the net's
/// largest value of the same coordinate. A point of a turned conic is a sum of four terms, five
/// roundings deep (20 of them), its weighted form one more, and a move of the body a sum of
/// four terms, four roundings deep (16): one making and two moves are 53.
const ROUNDINGS: f64 = 64.0;

/// The share of the room a line's step may take up: the rest, four of [`ROUNDINGS`], is for
/// the reading of its points in `f64`. The move itself is then enclosed and held to all of it.
const STEP_SHARE: f64 = 60.0 / 64.0;

/// A support's surface and its [`Corrected`] net, worked out once and shared by the support's
/// copies. The net follows from the surface, so it is no part of whether two are equal.
#[derive(Debug)]
pub(super) struct Held {
    surface: Arc<Surface>,
    corrected: OnceLock<Option<Corrected>>,
}

impl Held {
    pub(super) fn new(surface: Arc<Surface>) -> Arc<Self> {
        Arc::new(Self {
            surface,
            corrected: OnceLock::new(),
        })
    }

    /// `surface` with no net beside it: every proof reads it as stored.
    pub(super) fn as_stored(surface: Arc<Surface>) -> Arc<Self> {
        Arc::new(Self {
            surface,
            corrected: OnceLock::from(None),
        })
    }

    pub(super) const fn surface(&self) -> &Arc<Surface> {
        &self.surface
    }

    /// The corrected net, `None` where the surface has no line to correct or is read as stored.
    pub(super) fn corrected(&self) -> Option<&Corrected> {
        let Surface::Nurbs(n) = self.surface.as_ref() else {
            return None;
        };
        self.corrected.get_or_init(|| corrected(n)).as_ref()
    }

    /// Works the corrected net out where it is not yet, paid as [`corrected_paid`] is.
    pub(super) fn correct<E>(&self, pay: &mut dyn FnMut(usize) -> Result<(), E>) -> Result<(), E> {
        if let (Surface::Nurbs(n), None) = (self.surface.as_ref(), self.corrected.get()) {
            let made = corrected_paid(n, pay)?;
            self.corrected.get_or_init(|| made);
        }
        Ok(())
    }
}

impl PartialEq for Held {
    fn eq(&self, other: &Self) -> bool {
        self.surface == other.surface
    }
}

/// One net near a stored one, on its knots and weights, and the lines its pieces pass smoothly.
#[derive(Debug)]
pub(super) struct Corrected {
    /// Per direction, the full knots across which the unit normals are the same all along the
    /// line.
    pub(super) smooth: [Vec<f64>; 2],
    /// Per control point, row by row, a bound on how far it stands from the stored one, by
    /// coordinate. The weights being the stored ones, and positive, the largest bounds how far
    /// any point of the wall does.
    pub(super) moved: Vec<[f64; 3]>,
}

impl Corrected {
    /// Whether the pieces either side of the full knot `k` of `axis` have the same unit normals.
    pub(super) fn passes(&self, axis: ParamAxis, k: f64) -> bool {
        let [u, v] = &self.smooth;
        (if matches!(axis, ParamAxis::U) { u } else { v }).contains(&k)
    }
}

/// The full knots of `axis` inside the domain, each with the row of points on its line.
fn full_knots(n: &NurbsSurface<3>, axis: ParamAxis) -> Vec<(f64, usize)> {
    let kv = n.knot_vector(axis);
    let ends = (kv.domain().min(), kv.domain().max());
    kv.breakpoints()
        .filter(|&(k, times)| times == kv.degree() && ends.0 < k && k < ends.1)
        .filter_map(|(k, _)| Some((k, kv.knots().partition_point(|&x| x < k).checked_sub(1)?)))
        .collect()
}

/// The corrected net of `n`; `None` where no full knot stands inside it, or none is smooth. The
/// lines are taken in order, those of `u` first. At a full knot, with `P-`, `P0` and `P+` the
/// points before, on and after the line in each column along it, `P+` is put at
/// `P0 + s (P0 - P-)`, one `s > 0` for the whole line. Where the weights of the three
/// rows keep one ratio along the line, the homogeneous rows then satisfy `H+ = a H0 - b H-` with
/// `a` and `b > 0` the same in every column, so as curves along the line too: at every
/// parameter of it, curved or rational, the partial across it after is a positive multiple of
/// the one before, plus one of the point itself, and the unit normals are the same.
///
/// - The line's own points stay; the next line reads the points as moved. A later line moves
///   none of an earlier one's three rows but at degree 1, where the row after a line is the
///   next line: both pieces that meet there read the one moved row.
/// - Lines along `v` keep those along `u`: they put a whole column at a fixed combination of two
///   others, each of which satisfies the rows' relation.
///
/// What is carried from line to line is each point's move from its stored place, not the point:
/// with `e` the moves, `e+ = (P0 + s (P0 - P-) - P+) + e0 + s (e0 - e-)`, the bracket of stored
/// points read without rounding. So the enclosures' widths are roundings of the moves, and three
/// lines in a row do not add up the points' own.
///
/// A line is left as stored, and not smooth, where some point would stand from its stored
/// place by more than [`ROUNDINGS`] allows in some coordinate: a bend its points' rounding does
/// not explain. A real bend within that allowance is crossed too, on the corrected wall, and
/// the distance between the two walls is charged where a proof is of the stored one. A line some
/// move of which cannot be enclosed is left as well.
pub(super) fn corrected(n: &NurbsSurface<3>) -> Option<Corrected> {
    whole(corrected_paid(n, &mut |_| Ok(())))
}

/// [`corrected`], paid as it goes: `pay` is asked for the net's points before they are read, and for the
/// points of each full line, in batches, as they are put. What it answers ends the work.
fn corrected_paid<E>(
    n: &NurbsSurface<3>,
    pay: &mut dyn FnMut(usize) -> Result<(), E>,
) -> Result<Option<Corrected>, E> {
    let knots = [ParamAxis::U, ParamAxis::V].map(|axis| n.knot_vector(axis).knots().len());
    pay(knots.iter().sum())?;
    let lines = [ParamAxis::U, ParamAxis::V].map(|axis| (axis, full_knots(n, axis)));
    if lines.iter().all(|(_, l)| l.is_empty()) {
        return Ok(None);
    }
    pay(n.points().points().len())?;
    let mut ended = None;
    let made = corrected_on(n, lines, &mut |n| {
        pay(n).map_err(|e| ended = Some(e)).is_ok()
    });
    ended.map_or(Ok(made), Err)
}

/// [`corrected`] at the full knots `lines`, `more` asked before each batch of points put on one:
/// `None` where it says no.
fn corrected_on(
    n: &NurbsSurface<3>,
    lines: [(ParamAxis, Vec<(f64, usize)>); 2],
    more: &mut dyn FnMut(usize) -> bool,
) -> Option<Corrected> {
    let (rows, cols) = (n.points().rows().len(), n.points().rows().next()?.len());
    let net = Net { n, cols };
    let mut stored = Vec::with_capacity(rows * cols);
    for i in 0..rows * cols {
        stored.push(net.read(i)?);
    }
    let most = stored.iter().fold([0.0_f64; 3], |[x, y, z], p| {
        [x.max(p[0].abs()), y.max(p[1].abs()), z.max(p[2].abs())]
    });
    // the constants first: `m` times them all is finite for every finite `m`
    let room = most.map(|m| m * (ROUNDINGS * 0.5 * f64::EPSILON));
    if !room.iter().all(|r| r.is_finite()) {
        return None;
    }
    let still = [Ivl::from(0.0); 3];
    let mut moves = vec![still; rows * cols];
    let mut smooth = [Vec::new(), Vec::new()];
    for ((axis, lines), smooth) in lines.into_iter().zip(&mut smooth) {
        let u = matches!(axis, ParamAxis::U);
        let along = if u { cols } else { rows };
        let at = |i: usize, j: usize| if u { i * cols + j } else { j * cols + i };
        for (k, on) in lines {
            let three = [on.checked_sub(1)?, on, on + 1];
            if !more(along) {
                return None;
            }
            if !one_ratio(n, axis, three, along).unwrap_or(false) {
                continue;
            }
            let of = |j: usize| three.map(|i| at(i, j));
            let Some(s) = step(&stored, &moves, room, (0..along).map(of)) else {
                continue;
            };
            let mut go = true;
            let put: Option<Vec<[Ivl; 3]>> = (0..along)
                .map(|j| {
                    // (the points are paid: the stop alone is asked)
                    go = go && (j % BATCH != 0 || more(0));
                    let e = net.put(of(j), s, &moves).filter(|_| go)?;
                    (e.iter().zip(room))
                        .all(|(e, r)| e.is_finite() && e.mag() <= r)
                        .then_some(e)
                })
                .collect();
            if !go {
                return None;
            }
            let Some(put) = put else {
                continue;
            };
            for (j, e) in put.into_iter().enumerate() {
                *moves.get_mut(at(on + 1, j))? = e;
            }
            smooth.push(k);
        }
    }
    if smooth.iter().all(Vec::is_empty) {
        return None;
    }
    let moved = moves.iter().map(|e| e.map(Ivl::mag)).collect();
    Some(Corrected { smooth, moved })
}

/// The step `s` of a line, `points` its three rows' in each column along it: the least squares'
/// of the moves, each coordinate measured by its own `room` (a body far off in `x` has its `s`
/// fixed by its `z`, whose rounding is fine), among those that keep every one within
/// [`STEP_SHARE`] of it. `None` where there is none above nought.
fn step(
    stored: &[[f64; 3]],
    moves: &[[Ivl; 3]],
    room: [f64; 3],
    points: impl Iterator<Item = [usize; 3]>,
) -> Option<f64> {
    let (mut to, mut by) = (0.0, 0.0);
    let (mut least, mut most) = (0.0_f64, f64::INFINITY);
    for [a, b, c] in points {
        let (pa, pb, pc) = (stored.get(a)?, stored.get(b)?, stored.get(c)?);
        let (ea, eb) = (moves.get(a)?, moves.get(b)?);
        let sides = pa.iter().zip(pb).zip(pc).zip(ea.iter().zip(eb)).zip(room);
        for ((((a, b), c), (ea, eb)), room) in sides {
            let d = (b - a) + (eb.mid() - ea.mid());
            if d == 0.0 || room == 0.0 {
                continue;
            }
            let need = (c - b) - eb.mid();
            let (d, need) = (d / room, need / room);
            to += need * d;
            by += d * d;
            let (mid, off) = (need / d, STEP_SHARE / d.abs());
            least = least.max(mid - off);
            most = most.min(mid + off);
        }
    }
    if !(least <= most && by > 0.0) {
        return None;
    }
    let s = (to / by).clamp(least, most);
    (s > 0.0 && s.is_finite()).then_some(s)
}

/// A net's points by their index, row by row.
struct Net<'n> {
    n: &'n NurbsSurface<3>,
    cols: usize,
}

impl Net<'_> {
    /// The point `i` as stored, times its weight where the net is rational, and the weight.
    fn at(&self, i: usize) -> Option<([f64; 3], f64)> {
        let (r, c) = (i / self.cols, i % self.cols);
        match (self.n.weighted_points(), self.n.weights()) {
            (Some(p), Some(w)) => Some((*p.get(r, c)?, *w.get(r, c)?)),
            _ => Some((*self.n.points().get(r, c)?, 1.0)),
        }
    }

    /// The point `i`, rounded.
    fn read(&self, i: usize) -> Option<[f64; 3]> {
        let (p, w) = self.at(i)?;
        Some(p.map(|x| x / w))
    }

    /// The move of the point after a line, `three` the points before, on and after it, put at
    /// the step `s` ([`corrected`]).
    fn put(&self, three: [usize; 3], s: f64, moves: &[[Ivl; 3]]) -> Option<[Ivl; 3]> {
        let exact = |x: f64| Rational::from_f64(x).ok();
        let [(a, wa), (b, wb), (c, wc)] = {
            let [a, b, c] = three;
            [self.at(a)?, self.at(b)?, self.at(c)?]
        };
        let (ea, eb) = (moves.get(three[0])?, moves.get(three[1])?);
        let (step, si) = (exact(s)?, Ivl::from(s));
        let mut out = [Ivl::from(0.0); 3];
        for (k, out) in out.iter_mut().enumerate() {
            let point = |p: &[f64; 3], w: f64| exact(*p.get(k)?)?.try_div(&exact(w)?).ok();
            let (a, b, c) = (point(&a, wa)?, point(&b, wb)?, point(&c, wc)?);
            let off = b.try_sub(&a).ok()?.try_mul(&step).ok()?;
            let off = enclosed(&b.try_add(&off).ok()?.try_sub(&c).ok()?)?;
            let (ea, eb) = (*ea.get(k)?, *eb.get(k)?);
            *out = if [ea, eb].iter().all(|e| e.lo == 0.0 && e.hi == 0.0) {
                off
            } else {
                off + eb + si * (eb - ea)
            };
        }
        Some(out)
    }
}

/// An interval in `f64` proved to hold `x`: nought for nought alone (a value under the least
/// subnormal rounds to nought and is none). `None` where `x` is out of range or the ends, compared
/// with it without rounding, do not hold it.
fn enclosed(x: &Rational) -> Option<Ivl> {
    if x.is_zero() {
        return Some(Ivl::from(0.0));
    }
    // the value is read from the leading bits of both its parts, a few roundings off
    let near = Ivl::new(1.0 - 8.0 * f64::EPSILON, 1.0 + 8.0 * f64::EPSILON);
    let e = Ivl::from(x.to_f64_approx()) * near;
    let end = |e: f64| Rational::from_f64(e).ok()?.try_cmp(x).ok();
    (end(e.lo)?.is_le() && end(e.hi)?.is_ge()).then_some(e)
}

/// A support's patch as every proof of a blend reads it: the stored wall's, widened to hold
/// the corrected wall's ([`Corrected`]) beside it.
pub(super) struct Wall<'s> {
    patch: Patch<'s>,
    off: Option<Off>,
}

impl<'s> Wall<'s> {
    /// The patch of `s` at `at`, its knot spans taken from `sides` ([`Patch::at_from`]), and
    /// its corrected net `beside`.
    pub(super) fn at_from(
        s: &'s Surface,
        beside: Option<&Corrected>,
        at: Point2,
        sides: [Approach; 2],
    ) -> Option<Self> {
        Some(Self {
            patch: Patch::at_from(s, at, sides)?,
            off: Off::of(s, beside, at, sides).ok()?,
        })
    }

    /// [`Patch::jet`] of either wall.
    pub(super) fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let j = self.patch.jet(u, v)?;
        let Some(d) = &self.off else {
            return Some(j);
        };
        let [u, v] = self.patch.own([u, v]);
        let d = d.jet(u, v)?;
        let j = Jet {
            p: j.p + d.p,
            su: j.su + d.su,
            sv: j.sv + d.sv,
            suu: j.suu + d.suu,
            suv: j.suv + d.suv,
            svv: j.svv + d.svv,
        };
        j.is_finite().then_some(j)
    }

    /// The corrected wall less the stored one, enclosed; `None` where they are one here.
    pub(super) fn apart(&self, u: Ivl, v: Ivl) -> Result<Option<Jet>, Unread> {
        match &self.off {
            None => Ok(None),
            Some(d) => {
                let [u, v] = self.patch.own([u, v]);
                d.jet(u, v).map(Some).ok_or(Unread)
            }
        }
    }
}

/// The corrected wall less the stored one on one piece, by its homogeneous partials at a home
/// point: a polynomial, so their Taylor form is exact over any box, the piece's or past it. The box
/// is in the piece's own parameters ([`OnCopy::own`]).
pub(super) struct Off {
    at: Point2,
    /// The degree in `v`.
    q: usize,
    /// Per order `(a, b)`, row by row: the partial of the moved points' part `Σ N_i N_j w e`,
    /// by coordinate, and of the weight.
    h: Vec<([Ivl; 3], Ivl)>,
}

/// A piece could not be read.
pub(super) struct Unread;

impl Off {
    /// The piece of `s` homed at `at`; `None` where none of its points is moved.
    pub(super) fn of(
        s: &Surface,
        beside: Option<&Corrected>,
        at: Point2,
        sides: [Approach; 2],
    ) -> Result<Option<Self>, Unread> {
        let (Surface::Nurbs(n), Some(net)) = (s, beside) else {
            return Ok(None);
        };
        let (ku, kv) = (n.knot_vector(ParamAxis::U), n.knot_vector(ParamAxis::V));
        let piece = OnCopy::of(n, at, sides).ok_or(Unread)?;
        // the moves are the net's own rows'; the basis is its formula's, on the same rows
        let row = |axis, x, side| n.row_span(axis, x, side).map(|s| s.span).ok_or(Unread);
        let [side_u, side_v] = sides;
        let (i, j) = (
            row(ParamAxis::U, at.x, side_u)?,
            row(ParamAxis::V, at.y, side_v)?,
        );
        // the form is exact about any point: about the home's place on the net's own copy
        let at = piece.home(n, at);
        let (p, q) = (ku.degree(), kv.degree());
        let cols = n.points().rows().next().ok_or(Unread)?.len();
        let (i0, j0) = (
            i.checked_sub(p).ok_or(Unread)?,
            j.checked_sub(q).ok_or(Unread)?,
        );
        let mut points = Vec::with_capacity((p + 1) * (q + 1));
        for r in i0..=i {
            for c in j0..=j {
                let moved = net.moved.get(r * cols + c).ok_or(Unread)?;
                let w = match n.weights() {
                    Some(w) => *w.get(r, c).ok_or(Unread)?,
                    None => 1.0,
                };
                points.push((r - i0, c - j0, *moved, w));
            }
        }
        if points.iter().all(|(_, _, m, _)| *m == [0.0; 3]) {
            return Ok(None);
        }
        let of = n.formula();
        let [su, sv] = piece.spans;
        // a line of a lower multiplicity a piece is cut at gives its end span rows of its own: then
        // the moves are not read on the formula's basis
        let same = |r: usize, c: usize| {
            let at = (r + su).checked_sub(i).zip((c + sv).checked_sub(j));
            at.is_some_and(|(x, y)| {
                n.points().get(r, c) == of.points().get(x, y)
                    && n.weights().map(|w| w.get(r, c)) == of.weights().map(|w| w.get(x, y))
            })
        };
        if !core::ptr::eq(n.as_ref(), of) && !(i0..=i).all(|r| (j0..=j).all(|c| same(r, c))) {
            return Err(Unread);
        }
        let read = |axis, span, x| of.basis_derivatives(axis, span, x).map_err(|_| Unread);
        let (nu, nv) = (read(ParamAxis::U, su, at.x)?, read(ParamAxis::V, sv, at.y)?);
        let mut h = Vec::with_capacity(points.len());
        for a in &nu {
            for b in &nv {
                let (mut e, mut weight) = ([Ivl::from(0.0); 3], Ivl::from(0.0));
                for &(r, c, moved, w) in &points {
                    let (Some(&x), Some(&y)) = (a.get(r), b.get(c)) else {
                        return Err(Unread);
                    };
                    let t = x * y * Ivl::from(w);
                    weight = weight + t;
                    for (e, m) in e.iter_mut().zip(moved) {
                        *e = *e + t * Ivl::new(-m, m);
                    }
                }
                h.push((e, weight));
            }
        }
        Ok(Some(Self { at, q, h }))
    }

    /// The homogeneous partial of the order `(a, b)` at the home point: what the stored
    /// wall's is widened by. Nought past the degrees.
    pub(super) fn homogeneous(&self, a: usize, b: usize) -> [Ivl; 3] {
        (b <= self.q)
            .then(|| self.h.get(a * (self.q + 1) + b))
            .flatten()
            .map_or_else(|| [Ivl::from(0.0); 3], |(e, _)| *e)
    }

    /// The homogeneous partial of the order `(a, b)` over `u x v`, and the weight's.
    fn over(&self, a: usize, b: usize, u: Ivl, v: Ivl) -> (Vec3<Ivl>, Ivl) {
        let (du, dv) = (u - Ivl::from(self.at.x), v - Ivl::from(self.at.y));
        let (mut e, mut w) = ([Ivl::from(0.0); 3], Ivl::from(0.0));
        // `du^i / i!`
        let mut pu = Ivl::from(1.0);
        for (i, row) in self.h.chunks(self.q + 1).skip(a).enumerate() {
            if i > 0 {
                pu = pu * du / Ivl::from(i as f64);
            }
            let mut t = pu;
            for (j, (x, y)) in row.iter().skip(b).enumerate() {
                if j > 0 {
                    t = t * dv / Ivl::from(j as f64);
                }
                for (e, x) in e.iter_mut().zip(x) {
                    *e = *e + *x * t;
                }
                w = w + *y * t;
            }
        }
        let [x, y, z] = e;
        (Vec3::new(x, y, z), w)
    }

    /// The difference's partials to the second order over `u x v`, by the quotient rule.
    fn jet(&self, u: Ivl, v: Ivl) -> Option<Jet> {
        let at = |a, b| self.over(a, b, u, v);
        let (h, w) = at(0, 0);
        if w.lo.is_nan() || w.lo <= 0.0 {
            return None;
        }
        let by = Ivl::from(1.0) / w;
        let two = Ivl::from(2.0);
        let ((hu, wu), (hv, wv)) = (at(1, 0), at(0, 1));
        let ((huu, wuu), (huv, wuv), (hvv, wvv)) = (at(2, 0), at(1, 1), at(0, 2));
        let p = h * by;
        let su = (hu - p * wu) * by;
        let sv = (hv - p * wv) * by;
        Some(Jet {
            p,
            su,
            sv,
            suu: (huu - su * (two * wu) - p * wuu) * by,
            suv: (huv - sv * wu - su * wv - p * wuv) * by,
            svv: (hvv - sv * (two * wv) - p * wvv) * by,
        })
    }
}

/// Whether the weights of the three lines of controls `three` across `axis` keep one ratio to
/// each other in every one of the `along` columns, read without rounding.
fn one_ratio(
    n: &NurbsSurface<3>,
    axis: ParamAxis,
    three: [usize; 3],
    along: usize,
) -> Option<bool> {
    let Some(w) = n.weights() else {
        return Some(true);
    };
    let read = |i: usize, j: usize| -> Option<f64> {
        let (r, c) = if matches!(axis, ParamAxis::U) {
            (i, j)
        } else {
            (j, i)
        };
        w.get(r, c).copied()
    };
    let exact = |x: f64| Rational::from_f64(x).ok();
    let [a, b, c] = three;
    let (a0, b0, c0) = (read(a, 0)?, read(b, 0)?, read(c, 0)?);
    for j in 1..along {
        let (aj, bj, cj) = (read(a, j)?, read(b, j)?, read(c, j)?);
        if [aj, bj, cj] == [a0, b0, c0] {
            continue;
        }
        for (x0, xj) in [(a0, aj), (c0, cj)] {
            let (l, r) = (
                exact(x0)?.try_mul(&exact(bj)?).ok()?,
                exact(xj)?.try_mul(&exact(b0)?).ok()?,
            );
            if !l.try_sub(&r).ok()?.is_zero() {
                return Some(false);
            }
        }
    }
    Some(true)
}
