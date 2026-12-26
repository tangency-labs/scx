// Written for solidcorex. Apache-2.0.
//! A surface whose slices along u are all copies of one shape, and the signs of what they are
//! scaled by ([`NurbsSurface::slice_scale`], rows `PF7644` and `PF7679`).
//!
//! Every slice is `P(v) + s(v) E`, one shape `E` moved by `P` and scaled by the one number `s`:
//! circles on any centres, and copies of one profile set down alike.
//!
//! - **Read.** `E` is the control points' way from the first control line at the row where they
//!   are widest, and `s_j` each row's share of it, so `s` is the mean of the `s_j` by the first
//!   line's weights. What the rows differ from `s_j E` by, and the weights from one profile, moves
//!   no point of a slice by more than [`SliceScale::off`], bounded in interval arithmetic.
//! - **Decided.** The numerator of `s` and its denominator, both from the control points in
//!   interval arithmetic, are polynomials on each span between two knots. `s` is past the margin
//!   where the numerator less the margin times the denominator **there** is proved above 0: the
//!   two are halved together until that has a sign ([`SliceScale::signs`]). So weights that fall
//!   away between two sections do not make a wide slice look narrow. Each place has a sign that is
//!   proved or none, so no zero between two samples is missed, nor one at a knot.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::{NurbsSurface, ParamAxis};

/// The rounding of the skin's solve over the size of its slices, with room to spare: a scale nearer
/// 0 than this may be 0 in the loft that was asked for.
const ROUNDING: f64 = 1.0e-12;
/// How often a span is halved toward a zero: to 6e-8 of it.
const HALVED: u32 = 24;

/// The slices of a surface along u as copies of one shape ([`NurbsSurface::slice_scale`]).
#[derive(Debug, Clone)]
pub struct SliceScale {
    /// The knots across the sections, and the degree.
    knots: KnotVector,
    /// The control points of the scale's numerator over the first control line's weights.
    over: Vec<Ivl>,
    /// Those weights, all positive.
    under: Vec<Ivl>,
    /// The size of the shape: its farthest control point from its first.
    size: Ivl,
    /// How far a point of a slice may be from the copy's.
    off: f64,
}

/// Between two places across the sections, the sign the scale is proved to have all along.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScaleCell {
    /// Where it begins.
    pub from: f64,
    /// Where it ends.
    pub to: f64,
    /// Whether it is positive; `None` for not proved.
    pub sign: Option<bool>,
    /// Where it has no sign, whether its numerator is proved to rise all along, or to fall.
    pub rises: Option<bool>,
}

impl NurbsSurface<3> {
    /// Whether, of the slices along `axis`, some row of control points runs against the widest, each
    /// from its first point: only then may the scale of [`slice_scale`](Self::slice_scale) (of the
    /// [`swapped`](Self::swapped) surface for the slices along v) go through 0, for its numerator is
    /// a mean of the rows' shares. Read in doubles, one pass over the net.
    #[must_use]
    pub fn slices_may_turn(&self, axis: ParamAxis) -> bool {
        let net = self.points();
        let from_first = |line: &mut dyn Iterator<Item = &[f64; 3]>| -> Vec<Vec3> {
            let mut line = line.copied().map(Vec3::from);
            let first = line.next().unwrap_or(Vec3::ZERO);
            line.map(|p| p - first).collect()
        };
        let rows: Vec<Vec<Vec3>> = match axis {
            ParamAxis::U => (0..net.ncols())
                .map(|j| from_first(&mut net.column(j).into_iter().flatten()))
                .collect(),
            ParamAxis::V => net.rows().map(|r| from_first(&mut r.iter())).collect(),
        };
        let total = |row: &[Vec3]| row.iter().map(|p| p.length_squared()).sum::<f64>();
        let widest = rows.iter().max_by(|a, b| total(a).total_cmp(&total(b)));
        widest.is_some_and(|wide| {
            let along = |r: &[Vec3]| r.iter().zip(wide).map(|(p, e)| p.dot(*e)).sum::<f64>();
            rows.iter().any(|r| along(r) < 0.0)
        })
    }

    /// How far each slice of the surface along u is one shape scaled, and by what: every one is
    /// `P(v) + s(v) E` but for [`SliceScale::off`].
    ///
    /// `None` for weights that are not positive, and for a skin of no width.
    #[must_use]
    pub fn slice_scale(&self) -> Option<SliceScale> {
        let points = self.weighted_points().unwrap_or_else(|| self.points());
        let weights = self.weights();
        let (lines, rows) = (points.nrows(), points.ncols());
        let weight = |i: usize, j: usize| weights.map_or(Some(1.0), |w| w.get(i, j).copied());
        let at = |i: usize, j: usize| -> Option<[Ivl; 3]> {
            let (p, w) = (points.get(i, j)?, weight(i, j)?);
            let over = |x: f64| match weights {
                Some(_) => Ivl::from(x) / Ivl::from(w),
                None => Ivl::from(x),
            };
            (w > 0.0).then(|| p.map(over))
        };
        // Each row's control points from its first.
        let mut across: Vec<Vec<[Ivl; 3]>> = Vec::with_capacity(rows);
        let (mut reach, mut ratio) = (0.0_f64, Ivl::from(1.0));
        let w00 = Ivl::from(weight(0, 0)?);
        for j in 0..rows {
            let (p0, w0) = (at(0, j)?, Ivl::from(weight(0, j)?));
            let mut row = Vec::with_capacity(lines);
            for i in 0..lines {
                let p = at(i, j)?;
                reach = p.iter().fold(reach, |m, x| m.max(x.mag()));
                ratio =
                    ratio.hull(Ivl::from(weight(i, j)?) * w00 / (Ivl::from(weight(i, 0)?) * w0));
                row.push(less(p, p0));
            }
            across.push(row);
        }
        let mid = |row: &[[Ivl; 3]]| -> Vec<Vec3> {
            row.iter().map(|p| Vec3::from(p.map(Ivl::mid))).collect()
        };
        let total = |row: &[Vec3]| row.iter().map(|p| p.length_squared()).sum::<f64>();
        let shape = across
            .iter()
            .map(|row| mid(row))
            .max_by(|a, b| total(a).total_cmp(&total(b)))?;
        let whole = total(&shape);
        let size = shape
            .iter()
            .map(|p| length(p.to_array().map(Ivl::from)))
            .fold(Ivl::from(0.0), |m, d| {
                Ivl::new(m.lo.max(d.lo), m.hi.max(d.hi))
            });
        if !(whole > 0.0 && whole.is_finite() && size.lo > 0.0 && size.is_finite()) {
            return None;
        }
        // Each row's share, and how far its points are from that share of the shape.
        let (mut shares, mut off) = (Vec::with_capacity(rows), 0.0_f64);
        for row in &across {
            let along: f64 = mid(row).iter().zip(&shape).map(|(p, e)| p.dot(*e)).sum();
            let share = along / whole;
            for (&p, e) in row.iter().zip(&shape) {
                let copy = e.to_array().map(|x| Ivl::from(x) * Ivl::from(share));
                off = off.max(length(less(p, copy)).hi);
            }
            shares.push(share);
        }
        // Weights not of one profile: a line's shares in its points are off by the ratio's spread
        // of the first line's, and so are a row's in its own. No point is farther from another
        // than twice the reach, times the root of three.
        let uneven = Ivl::from(ratio.hi) / Ivl::from(ratio.lo) - Ivl::from(1.0);
        if !(ratio.lo > 0.0 && uneven.is_finite()) {
            return None;
        }
        off = (Ivl::from(off) + uneven * (Ivl::from(4.0) * Ivl::from(reach) + size)).hi;
        let under: Vec<Ivl> = (0..rows)
            .map(|j| weight(0, j).map(Ivl::from))
            .collect::<Option<_>>()?;
        let over = shares.iter().zip(&under);
        let over = over.map(|(&s, w)| Ivl::from(s).mul_ulp(*w)).collect();
        Some(SliceScale {
            knots: self.knot_vector(ParamAxis::V).clone(),
            over,
            under,
            size,
            off,
        })
    }
}

impl SliceScale {
    /// How far a point of a slice may be from the scaled shape's.
    #[must_use]
    pub const fn off(&self) -> f64 {
        self.off
    }

    /// The size of the slice at `v`: the scale there of how far the shape's farthest control point
    /// is from its first, in doubles. A screen for slices of no size, and no bound on how wide the
    /// slice is, still less between the trims of a face. `None` off the surface.
    #[must_use]
    pub fn reach(&self, v: f64) -> Option<f64> {
        let mids = |c: &[Ivl]| c.iter().map(|x| [x.mid()]).collect();
        let at = |c| {
            let c = NurbsCurve::new(self.knots.clone(), c, None).ok()?;
            c.point(v, Approach::Above).ok().map(|[x]| x)
        };
        Some((at(mids(&self.over))? / at(mids(&self.under))? * self.size.mid()).abs())
    }

    /// Where the scale changes to `sign` for good within `ends`, to the last bit; `None` off the
    /// surface.
    #[must_use]
    pub fn zero(&self, ends: [f64; 2], sign: bool) -> Option<f64> {
        Some(zero(&self.numerator()?, ends, sign))
    }

    /// The numerator of the scale as a curve.
    fn numerator(&self) -> Option<NurbsCurve<1>> {
        let points = self.over.iter().map(|x| [x.mid()]).collect();
        NurbsCurve::new(self.knots.clone(), points, None).ok()
    }

    /// Whether the slices are the scaled shape to the rounding of a skin's solve.
    #[must_use]
    pub fn exact(&self) -> bool {
        self.margin() <= 2.0 * ROUNDING
    }

    /// The scale nearer 0 than this has no sign: a slice is then not proved more than twice
    /// [`off`](Self::off) from a point.
    fn margin(&self) -> f64 {
        (Ivl::from(4.0) * Ivl::from(self.off) / self.size + Ivl::from(ROUNDING)).hi
    }

    /// The signs of the scale from the first section to the last, neighbours of one sign as one.
    /// `None` where a knot parts the skin.
    #[must_use]
    pub fn signs(&self) -> Option<Vec<ScaleCell>> {
        let margin = self.margin();
        let mut cells = Vec::new();
        let places: Vec<(f64, usize)> = self.knots.breakpoints().collect();
        let inner = places.get(1..places.len().checked_sub(1)?)?;
        if inner.iter().any(|&(_, m)| m > self.knots.degree()) {
            return None;
        }
        let places: Vec<f64> = places.into_iter().map(|(t, _)| t).collect();
        for ends in places.windows(2) {
            let &[from, to] = ends else { continue };
            let (over, under) = (
                bernstein(&self.knots, &self.over, [from, to])?,
                bernstein(&self.knots, &self.under, [from, to])?,
            );
            let past = |sign: f64| -> Vec<Ivl> {
                let by = Ivl::from(sign * margin);
                let of = over.iter().zip(&under);
                of.map(|(&n, &d)| n.add_ulp(by.mul_ulp(d))).collect()
            };
            let (less, more) = (past(-1.0), past(1.0));
            // The steps between the coefficients of every numerator from the one to the other,
            // which are its derivative's but for a positive factor.
            let any: Vec<Ivl> = less.iter().zip(&more).map(|(a, b)| a.hull(*b)).collect();
            let steps: Vec<Ivl> = any
                .windows(2)
                .filter_map(|w| Some(w.last()?.sub_ulp(*w.first()?)))
                .collect();
            signs([&less, &more, &steps], [from, to], HALVED, &mut cells);
        }
        Some(cells)
    }
}

/// Where `scale` changes to `sign` for good within `ends`, to the last bit.
fn zero(scale: &NurbsCurve<1>, [mut from, mut to]: [f64; 2], sign: bool) -> f64 {
    loop {
        let mid = f64::midpoint(from, to);
        if mid <= from || mid >= to {
            return mid;
        }
        let at = scale.point(mid, Approach::Above);
        if at.is_ok_and(|[s]| (s > 0.0) == sign) {
            to = mid;
        } else {
            from = mid;
        }
    }
}

/// The Bernstein coefficients over `[from, to]`, two neighbouring knots, of the spline of `points`:
/// its blossom at so many of the one and so many of the other, each a mean of the points of that
/// span alone.
fn bernstein(knots: &KnotVector, points: &[Ivl], [from, to]: [f64; 2]) -> Option<Vec<Ivl>> {
    let (p, t) = (knots.degree(), knots.knots());
    // The span is after the last knot at `from`.
    let first = t.partition_point(|&k| k <= from).checked_sub(p + 1)?;
    let own = points.get(first..=first + p)?;
    (0..=p)
        .map(|ends| {
            let mut d = own.to_vec();
            for round in 1..=p {
                let at = Ivl::from(if round <= ends { to } else { from });
                for j in (round..=p).rev() {
                    let i = first + j;
                    let (a, b) = (Ivl::from(*t.get(i)?), Ivl::from(*t.get(i + p + 1 - round)?));
                    let (&before, &here) = (d.get(j - 1)?, d.get(j)?);
                    let sum = b
                        .sub_ulp(at)
                        .mul_ulp(before)
                        .add_ulp(at.sub_ulp(a).mul_ulp(here));
                    *d.get_mut(j)? = sum.div_ulp(b.sub_ulp(a));
                }
            }
            d.last().copied()
        })
        .collect()
}

/// The Bernstein coefficients of the two halves of the span of `points`.
fn halves(points: &[Ivl]) -> [Vec<Ivl>; 2] {
    let (mut work, mut left, mut right) = (points.to_vec(), Vec::new(), Vec::new());
    while let (Some(&a), Some(&b)) = (work.first(), work.last()) {
        left.push(a);
        right.push(b);
        work = work
            .windows(2)
            .filter_map(|w| Some(w.first()?.add_ulp(*w.last()?).mul_ulp(Ivl::from(0.5))))
            .collect();
    }
    right.reverse();
    [left, right]
}

/// The signs of the scale over `ends`, added to `cells`. `less` and `more` are the Bernstein
/// coefficients of its numerator less and plus the margin times its denominator: it is proved past
/// the margin where all of the one are above 0 or all of the other below, and has no sign where it
/// is all within the margin or `halvings` do not tell. `steps` are the derivative's coefficients
/// but for a positive factor: whether the numerator rises or falls where it has no sign.
fn signs(
    [less, more, steps]: [&[Ivl]; 3],
    [from, to]: [f64; 2],
    halvings: u32,
    cells: &mut Vec<ScaleCell>,
) {
    let sign = if less.iter().all(|x| x.lo > 0.0) {
        Some(true)
    } else if more.iter().all(|x| x.hi < 0.0) {
        Some(false)
    } else if halvings == 0 || less.iter().all(|x| x.hi <= 0.0) && more.iter().all(|x| x.lo >= 0.0)
    {
        None
    } else {
        let mid = f64::midpoint(from, to);
        let ([la, lb], [ma, mb], [sa, sb]) = (halves(less), halves(more), halves(steps));
        signs([&la, &ma, &sa], [from, mid], halvings - 1, cells);
        return signs([&lb, &mb, &sb], [mid, to], halvings - 1, cells);
    };
    let rises = if sign.is_some() || steps.is_empty() {
        None
    } else if steps.iter().all(|x| x.lo > 0.0) {
        Some(true)
    } else if steps.iter().all(|x| x.hi < 0.0) {
        Some(false)
    } else {
        None
    };
    match cells.last_mut() {
        Some(last) if last.sign == sign => {
            last.to = to;
            last.rises = last.rises.filter(|r| rises == Some(*r));
        }
        _ => cells.push(ScaleCell {
            from,
            to,
            sign,
            rises,
        }),
    }
}

/// `[a, b, c]` less `[x, y, z]`.
fn less([a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]) -> [Ivl; 3] {
    [a - x, b - y, c - z]
}

fn length([a, b, c]: [Ivl; 3]) -> Ivl {
    (a.square() + b.square() + c.square()).sqrt()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    /// The Bernstein coefficients hold the spline they are taken from, at every place.
    #[test]
    fn a_span_is_read_as_the_spline_it_is_of() {
        let t = [0.0, 0.0, 0.0, 0.0, 0.2, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(3, t.to_vec()).unwrap();
        let points = [1.0, -2.0, 0.5, 3.0, -1.0, 2.0, 0.25];
        let net = points.iter().map(|&x| [x]).collect();
        let curve = NurbsCurve::new(knots.clone(), net, None).unwrap();
        let points = points.map(Ivl::from);
        for ends in [[0.0, 0.2], [0.2, 0.5], [0.5, 1.0]] {
            let whole = bernstein(&knots, &points, ends).unwrap();
            let [a, b] = halves(&whole);
            for (c, v) in [
                (whole.first(), ends[0]),
                (a.last(), f64::midpoint(ends[0], ends[1])),
                (b.last(), ends[1]),
            ] {
                let (c, [want]) = (c.unwrap(), curve.point(v, Approach::Below).unwrap());
                let close = c.lo - 1.0e-14 <= want && want <= c.hi + 1.0e-14;
                assert!(close && c.hi - c.lo < 1.0e-13, "{v} {c:?} {want}");
            }
        }
    }
}
