// Written for solidcorex. Apache-2.0.
//! The spans of a net whose own steps do not show that no fold is there ([`NurbsSurface::
//! unsettled`], row `PF7027`): the first look of [`super::curved`], before any patch is formed.
//!
//! **What the steps say.** Let the weights change along one parameter only, `a`, as those of a
//! circle swept along `b` do, or be none. Then with `A` the stored `w P`, column by column along
//! `b`, `w^2 S_a` is a sum with positive factors over the columns of `A' w - A w'`, and that one
//! over a column's neighbours of `w_i A_(i+1) - w_(i+1) A_i`: the Bernstein functions are totally
//! positive, so of any two the quotient grows, and the step between two control points further
//! apart is a sum of those between. `w S_b` is such a sum of the steps of `A` from one column to
//! the next. So the directions of both partials lie in the cones of these steps, and the normals
//! in the cone of their products ([`super::curved`]). No normal is formed, no patch, and nothing
//! is taken for a circle: the steps are those of the numbers stored, their rounding counted.
//!
//! **Weights that nearly do so.** A sweep's weights stand a few roundings off one another along
//! `b`. For weights within `e` of ones that change along `a` alone, over a net `L` across, `w^2
//! S_a` is off by at most `8 p e L w_max`, and along the cone's axis it is at least `p (w_min /
//! w_max)^2` times the shortest step there; `w^2 S_b` is off by `4 e L` for each step. Both are
//! counted with the steps' rounding ([`Read::more`]).
//!
//! **Steps of no length.** A side drawn to a point has steps of the length of a rounding. The
//! surface with them taken out is nowhere [`NOTHING`] zones from the one asked, so it covers a
//! disc wider than the zone as often and the same way round, less a rim of that width: what holds
//! for it, with its own steps counted that much uncertain, holds for the surface.
//!
//! Along `a` each span is brought to its Bezier form and halved, up to [`HALVINGS`] times (a
//! quarter of a circle once); along `b` the net is read as it is. The cones are of the cells
//! round one corner, two by two, as in the search.

use scx_num::budget::Budget;
use scx_num::certified::gamma;
use scx_num::eft::less_product;
use scx_num::vector3d::Vec3;

use super::curved::{CLEAR, Cone, crossed, narrow};
use super::local::blossomed;
use super::planar::charge;
use crate::{Net, NurbsSurface, ParamAxis, Result};

/// The most halvings of a span along the parameter the weights change along.
const HALVINGS: u32 = 2;

/// The share of the zone that all the steps left out come to at most (module docs).
pub(super) const NOTHING: f64 = 1e-6;

/// How far apart, of their size, weights along a line may be and be read as one.
pub(super) const ALIKE: f64 = 1e-12;

/// The directions of some steps, their sum, and how far each may be off, as an angle.
#[derive(Clone, Default)]
pub(super) struct Ways {
    units: Vec<Vec3>,
    sum: Vec3,
    off: f64,
    /// Whether one of them may point anywhere.
    lost: bool,
}

impl Ways {
    /// Takes a step within `err` of `d`.
    pub(super) fn take(&mut self, d: Vec3, err: f64, nothing: f64) {
        let l = d.length();
        if l + err <= nothing {
            return;
        }
        let err = err + nothing;
        if l > CLEAR * err {
            let u = d / l;
            self.units.push(u);
            self.sum += u;
            self.off = self.off.max(2.0 * err / l);
        } else {
            self.lost = true;
        }
    }
}

/// The cone of the steps of several.
pub(super) fn joined<'a>(all: impl Iterator<Item = &'a Ways> + Clone) -> Option<Cone> {
    let sum = all.clone().fold(Vec3::ZERO, |s, w| s + w.sum);
    let axis = sum.normalized()?.as_vec();
    let (mut least, mut off) = (1.0_f64, 0.0_f64);
    for w in all {
        if w.lost {
            return None;
        }
        off = off.max(w.off);
        least = w.units.iter().fold(least, |l, u| l.min(u.dot(axis)));
    }
    (least > 0.0).then(|| Cone::within(axis, least, off))
}

/// A line of control values in Bezier form, each within `err` of its own.
#[derive(Clone)]
struct Line {
    points: Vec<Vec3>,
    err: f64,
}

impl Line {
    /// The halves, one after the other, `times` over.
    fn halved(self, times: u32) -> Vec<Self> {
        let mut all = vec![self];
        for _ in 0..times {
            all = all
                .into_iter()
                .flat_map(|line| {
                    let n = line.points.len();
                    let size = line.points.iter().map(|p| p.length()).fold(0.0, f64::max);
                    let err = (line.err + gamma(2 * n) * size) * (1.0 + gamma(4));
                    let (mut low, mut high) = (Vec::with_capacity(n), Vec::with_capacity(n));
                    let mut d = line.points;
                    while let (Some(&a), Some(&b)) = (d.first(), d.last()) {
                        low.push(a);
                        high.push(b);
                        d = d
                            .iter()
                            .zip(d.iter().skip(1))
                            .map(|(&a, &b)| (a + b) * 0.5)
                            .collect();
                    }
                    high.reverse();
                    [Self { points: low, err }, Self { points: high, err }]
                })
                .collect();
        }
        all
    }
}

/// The net read along `a`: `n` rows along it and `m` columns.
struct Read<'a> {
    stored: &'a [[f64; 3]],
    points: &'a [[f64; 3]],
    /// The weights as they are, and one for each row.
    stored_weights: Option<&'a [f64]>,
    weights: Option<Vec<f64>>,
    /// What the weights' own differences along a row add to a step's error.
    more: f64,
    /// A step no longer than this is none.
    nothing: f64,
    knots: &'a [f64],
    p: usize,
    m: usize,
    along: ParamAxis,
    cols: usize,
}

impl Read<'_> {
    fn number(&self, i: usize, j: usize) -> usize {
        match self.along {
            ParamAxis::U => i * self.cols + j,
            ParamAxis::V => j * self.cols + i,
        }
    }

    /// The Bezier form of the values `of` the active rows of the span at `at`, `err` each.
    fn line(&self, at: usize, of: impl Fn(usize) -> Option<(Vec3, f64)>) -> Option<Line> {
        let first = at.checked_sub(self.p)?;
        let (mut x, mut y, mut z) = (Vec::new(), Vec::new(), Vec::new());
        let (mut err, mut size) = (0.0_f64, 0.0_f64);
        for i in first..=at {
            let (v, e) = of(i)?;
            (err, size) = (err.max(e), size.max(v.length()));
            x.push(v.x);
            y.push(v.y);
            z.push(v.z);
        }
        let form = |c: &[f64]| blossomed(self.knots, self.p, at, c);
        let ((x, a), (y, b), (z, c)) = (form(&x)?, form(&y)?, form(&z)?);
        if !(a && b && c) {
            err = (err + 2.0 * gamma(8 * self.p) * size) * (1.0 + gamma(4));
        }
        let points = x.into_iter().zip(y).zip(z);
        let points = points.map(|((x, y), z)| Vec3::new(x, y, z)).collect();
        Some(Line { points, err })
    }

    /// The steps of the span at `at`, for each half and each column: along `a`, and from the
    /// column to the next.
    fn ways(&self, at: usize, halvings: u32) -> Option<Vec<Vec<[Ways; 2]>>> {
        let weight = |i: usize| match &self.weights {
            Some(w) => w.get(i).copied(),
            None => Some(1.0),
        };
        let w = match &self.weights {
            None => None,
            Some(_) => Some(
                self.line(at, |i| Some((Vec3::new(weight(i)?, 0.0, 0.0), 0.0)))?
                    .halved(halvings),
            ),
        };
        let mut out: Vec<Vec<[Ways; 2]>> = vec![Vec::with_capacity(self.m); 1 << halvings];
        for j in 0..self.m {
            let base = *self.points.get(self.number(at, j))?;
            // `w (P - base)` of the stored `w P` and its own weight
            let about = |i: usize, j: usize| {
                let k = self.number(i, j);
                let [x, y, z] = *self.stored.get(k)?;
                let w = match self.stored_weights {
                    Some(w) => *w.get(k)?,
                    None => 1.0,
                };
                let [(x, a), (y, b), (z, c)] = [
                    less_product(x, base[0], w),
                    less_product(y, base[1], w),
                    less_product(z, base[2], w),
                ];
                Some((Vec3::new(x, y, z), a + b + c))
            };
            let own = self.line(at, |i| about(i, j))?;
            let across = if j + 1 < self.m {
                let line = self.line(at, |i| {
                    let ((a, ea), (b, eb)) = (about(i, j)?, about(i, j + 1)?);
                    let d = b - a;
                    Some((d, (ea + eb + f64::EPSILON * d.length()) * (1.0 + gamma(4))))
                })?;
                Some(line.halved(halvings))
            } else {
                None
            };
            for (k, line) in own.halved(halvings).into_iter().enumerate() {
                let mut ways = [Ways::default(), Ways::default()];
                let w = w.as_ref().and_then(|w| w.get(k));
                let size = line.points.iter().map(|p| p.length()).fold(0.0, f64::max);
                let steps = line.points.iter().zip(line.points.iter().skip(1));
                for (i, (&a, &b)) in steps.enumerate() {
                    let (d, err) = match w {
                        None => (b - a, 2.0 * line.err + gamma(2) * 2.0 * size),
                        Some(w) => {
                            let (c, e) = (w.points.get(i)?.x, w.points.get(i + 1)?.x);
                            let most = c.max(e) + w.err;
                            (
                                b * c - a * e,
                                2.0 * (most * line.err + w.err * size + gamma(4) * most * size),
                            )
                        }
                    };
                    ways[0].take(d, err + self.more, self.nothing);
                }
                if let Some(line) = across.as_ref().and_then(|a| a.get(k)) {
                    for &d in &line.points {
                        ways[1].take(d, line.err + self.more, self.nothing);
                    }
                }
                out.get_mut(k)?.push(ways);
            }
        }
        Some(out)
    }
}

impl NurbsSurface<3> {
    /// The spans, by their numbers along u and v, round whose corners the net's steps do not show
    /// the normals to lie in a cone that holds no fold (module docs); `None` where the weights
    /// change along both parameters. The budget is charged before the work.
    pub(super) fn unsettled(
        &self,
        zone: f64,
        budget: &mut Budget,
    ) -> Result<Option<Vec<[usize; 2]>>> {
        let (rows, cols) = (self.points().nrows(), self.points().ncols());
        let spans = |axis: ParamAxis| -> Vec<usize> {
            let (p, k) = (self.degree(axis), self.knots(axis));
            (p..k.len().saturating_sub(p + 1))
                .filter(|&i| k.get(i) < k.get(i + 1))
                .collect()
        };
        let (us, vs) = (spans(ParamAxis::U), spans(ParamAxis::V));
        let one = |along: ParamAxis| -> Option<(Vec<f64>, f64)> {
            let w = self.weights()?.points();
            let (n, m) = match along {
                ParamAxis::U => (rows, cols),
                ParamAxis::V => (cols, rows),
            };
            let at = |i: usize, j: usize| match along {
                ParamAxis::U => w.get(i * cols + j),
                ParamAxis::V => w.get(j * cols + i),
            };
            let mut spread = 0.0_f64;
            let mut line = Vec::with_capacity(n);
            for i in 0..n {
                let &first = at(i, 0)?;
                for j in 1..m {
                    spread = spread.max((at(i, j)? - first).abs());
                }
                if spread > ALIKE * first {
                    return None;
                }
                line.push(first);
            }
            Some((line, spread))
        };
        charge(budget, rows * cols)?;
        let few = if us.len() <= vs.len() {
            ParamAxis::U
        } else {
            ParamAxis::V
        };
        let (along, weights, spread) = if self.weights().is_none() {
            (few, None, 0.0)
        } else {
            let [first, second] = match few {
                ParamAxis::U => [ParamAxis::U, ParamAxis::V],
                ParamAxis::V => [ParamAxis::V, ParamAxis::U],
            };
            let of = |axis| one(axis).map(|(w, spread)| (axis, Some(w), spread));
            match of(first).or_else(|| of(second)) {
                Some(found) => found,
                None => return Ok(None),
            }
        };
        let more = if spread > 0.0 {
            let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for p in self.points().points() {
                for ((lo, hi), x) in lo.iter_mut().zip(&mut hi).zip(p) {
                    (*lo, *hi) = (lo.min(*x), hi.max(*x));
                }
            }
            let wide: f64 = lo.iter().zip(&hi).map(|(lo, hi)| hi - lo).sum();
            let w = self.weights().map_or(&[][..], |w| w.points());
            let (least, most) = w
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(a, b), &w| (a.min(w), b.max(w)));
            let ratio = most / least;
            16.0 * spread * wide * most.max(1.0) * ratio * ratio
        } else {
            0.0
        };
        #[allow(clippy::cast_precision_loss)] // control points
        let nothing = NOTHING * zone / (rows + cols) as f64;
        let (own, others, m) = match along {
            ParamAxis::U => (&us, &vs, cols),
            ParamAxis::V => (&vs, &us, rows),
        };
        let read = Read {
            stored: self
                .weighted_points()
                .unwrap_or_else(|| self.points())
                .points(),
            points: self.points().points(),
            stored_weights: self.weights().map(Net::points),
            weights,
            more,
            nothing,
            knots: self.knots(along),
            p: self.degree(along),
            m,
            along,
            cols,
        };
        let q = self.degree(match along {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        });
        // the corners between two of `n` cells, or the one cell alone
        let corners =
            |n: usize| (0..n.saturating_sub(1).max(1)).map(move |i| (i, (i + 1).min(n - 1)));
        let mut left = Vec::new();
        'finer: for halvings in 0..=HALVINGS {
            charge(budget, (rows * cols) << halvings)?;
            left.clear();
            let cells: Option<Vec<Vec<Vec<[Ways; 2]>>>> =
                own.iter().map(|&at| read.ways(at, halvings)).collect();
            let Some(cells) = cells else {
                return Ok(None);
            };
            let cells: Vec<Vec<[Ways; 2]>> = cells.into_iter().flatten().collect();
            for (c, d) in corners(cells.len()) {
                for (s, t) in corners(others.len()) {
                    let (Some(&lo), Some(&hi)) = (others.get(s), others.get(t)) else {
                        continue;
                    };
                    let of = |axis: usize, to: usize| {
                        let held = [c, d].into_iter().take(1 + usize::from(d > c));
                        joined(
                            held.filter_map(|c| cells.get(c)?.get(lo - q..to))
                                .flatten()
                                .filter_map(move |w| w.get(axis)),
                        )
                    };
                    let both = of(0, hi + 1).zip(of(1, hi));
                    if narrow(&[both.and_then(|(a, b)| crossed(a, b))]) {
                        continue;
                    }
                    if halvings < HALVINGS {
                        continue 'finer;
                    }
                    for c in [c, d] {
                        for s in [s, t] {
                            left.push((c >> halvings, s));
                        }
                    }
                }
            }
            break;
        }
        left.sort_unstable();
        left.dedup();
        Ok(Some(
            left.into_iter()
                .map(|(a, b)| match along {
                    ParamAxis::U => [a, b],
                    ParamAxis::V => [b, a],
                })
                .collect(),
        ))
    }
}
