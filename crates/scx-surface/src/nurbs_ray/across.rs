// Written for solidcorex. Apache-2.0.
//! Every place a line meets one Bezier patch, by halving the patch as the line sees it (row
//! PF10772): the search of the sampled ray fire ([`crate::nurbs_ray`]).
//!
//! Seen along the line, the patch is a net of plane vectors `D(u, v) = w (S - o)` in two axes
//! square to the line, and the line meets the patch where `D` is zero. Each cell of the patch
//! keeps its own control vectors (de Casteljau):
//!
//! - a cell whose vectors all lie to one side of a line through the origin holds no zero, nor
//!   does one that lies behind the line's start;
//! - a cell where every difference along `u` turns the same way to every difference along `v`
//!   holds one zero at most: `D(x) - D(y) = A (x - y)`, the columns of `A` means of the two
//!   derivatives between `y` and `x`, so each in the hull of its differences, and the
//!   determinant, linear in each column, keeps the sign it has at every pair. Newton looks for
//!   it, and what it comes to is a crossing only where the surface's own point there stands
//!   within the tolerance of the line in space;
//! - any other cell, and one whose zero Newton does not come to, is halved.
//!
//! Both tests ask only for the first and the last of the vectors by angle ([`cone`]).
//!
//! The search ends with every cell decided, or it is [`Halt::Undecided`]: a crossing is never
//! left out because the cells ran out. So end a line that runs in the surface, one that touches it
//! without crossing, and one through a pole (no cell about these is ever told to hold one zero).
//! The arithmetic is plain `f64` and nothing is proved.

use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::nurbs_hits::Halt;

/// The cells read of one patch before one that needs halving ends the search undecided (those
/// already waiting are still read). A crossing takes some tens.
const MOST_CELLS: usize = 2048;

/// The halvings of one cell at most, over both ways.
const MOST_HALVINGS: u32 = 52;

/// Newton's steps in a cell that holds one zero at most, before it is halved again.
const STEPS: usize = 12;

/// How far past its cell's side, as a share of the cell, a zero is still the cell's: one on the
/// side is this cell's and its neighbour's, and rounding must not leave it to neither.
const PAST: f64 = 1.0e-9;

/// The control vectors one unit of work reads.
const A_UNIT: usize = 64;

/// Rounding of the control vectors, as a share of the largest: the patch's extraction and 52
/// halvings, each a few roundings.
const ROUNDING: f64 = 256.0 * f64::EPSILON;

/// The line `o + t dir`, `dir` a unit vector.
pub(crate) struct Ahead {
    pub(crate) o: Point3,
    pub(crate) dir: Vec3,
    /// How far behind `o` a meeting still counts.
    pub(crate) behind: f64,
    /// How far off the line the surface's point at a crossing may stand.
    pub(crate) tol: f64,
}

/// A part of the patch: its control vectors, `rows` along `u` by `cols` along `v`, and the box it
/// covers in the patch's own `[0, 1]` square. A vector's `x` and `y` are `D`'s; its `z` is how far
/// along the line it is from where meetings begin to count, times its weight.
struct Part {
    d: Vec<Vec3>,
    rows: usize,
    cols: usize,
    lo: [f64; 2],
    size: [f64; 2],
    halvings: u32,
}

/// Where `line` crosses the patch of `n` on knot spans `(su, sv)`, over `u` and `v` inside that
/// span: the surface's parameters, unordered. `foot` gives, for the surface's point at a
/// parameter, how far along the line and how far off it the point is. `tick` is asked before the
/// patch is taken out, and for each cell and each Newton step, with the units of work it is about
/// to do.
///
/// # Errors
///
/// `tick`'s; [`Halt::Undecided`] where a part of the patch is left undecided (module docs) or the
/// patch cannot be taken out.
pub(crate) fn crossings(
    n: &NurbsSurface<3>,
    (su, sv): (usize, usize),
    (u, v): ([f64; 2], [f64; 2]),
    line: &Ahead,
    foot: &dyn Fn(Point2) -> Option<(f64, f64)>,
    tick: &mut dyn FnMut(u64) -> Result<(), Halt>,
) -> Result<Vec<Point2>, Halt> {
    let Some(whole) = Part::of(n, (su, sv), (u, v), line, tick)? else {
        return Err(Halt::Undecided(0.0));
    };
    let units = 1 + (whole.d.len() / A_UNIT) as u64;
    let least = ROUNDING * whole.d.iter().copied().map(across).fold(0.0, f64::max);
    let place = |[x, y]: [f64; 2]| {
        Point2::new(
            (u[0] + x * (u[1] - u[0])).clamp(u[0], u[1]),
            (v[0] + y * (v[1] - v[0])).clamp(v[0], v[1]),
        )
    };
    let mut found: Vec<Point2> = Vec::new();
    let mut todo = vec![whole];
    let mut read = 0;
    while let Some(part) = todo.pop() {
        tick(units)?;
        read += 1;
        if part.misses(least) {
            continue;
        }
        if part.one_at_most()
            && let Some([a, b]) = part.zero(&mut || tick(units))?
        {
            let ([x, y], [w, h]) = (part.lo, part.size);
            let at = place([x + w * a.clamp(0.0, 1.0), y + h * b.clamp(0.0, 1.0)]);
            if foot(at).is_some_and(|(_, off)| off <= line.tol) {
                found.push(at);
                continue;
            }
        }
        if part.halvings >= MOST_HALVINGS || read >= MOST_CELLS {
            let ([x, y], [w, h]) = (part.lo, part.size);
            let at = place([x + 0.5 * w, y + 0.5 * h]);
            return Err(Halt::Undecided(foot(at).map_or(0.0, |(t, _)| t)));
        }
        todo.extend(part.halved());
    }
    Ok(found)
}

/// The length of `D` in `d`.
fn across(d: Vec3) -> f64 {
    Vec2::new(d.x, d.y).length()
}

/// How `b` turns from `a`, seen along the line: above 0 to the left.
fn turn(a: Vec3, b: Vec3) -> f64 {
    a.x * b.y - a.y * b.x
}

/// The first and the last by angle of vectors that all lie to one side of a line through the
/// origin, each other one from the first round to the last by the left; `None` where they do not
/// or one is zero.
fn cone(mut vectors: impl Iterator<Item = Vec3>) -> Option<[Vec3; 2]> {
    let first = vectors.next().filter(|d| d.x != 0.0 || d.y != 0.0)?;
    let mut ends = [first; 2];
    for d in vectors {
        let [a, b] = ends;
        let (from_a, from_b) = (turn(a, d), turn(b, d));
        if from_a > 0.0 && from_b > 0.0 {
            ends = [a, d];
        } else if from_a < 0.0 && from_b < 0.0 {
            ends = [d, b];
        } else if !((from_a > 0.0 && from_b < 0.0)
            // along an end, and not against it
            || (from_a == 0.0 && a.x * d.x + a.y * d.y > 0.0)
            || (from_b == 0.0 && b.x * d.x + b.y * d.y > 0.0))
        {
            return None;
        }
    }
    Some(ends)
}

/// The value at `args` (one for each degree) of the polar form of the B-spline piece on span `s`
/// of `knots`, `c` its `args.len() + 1` coefficients; `None` where a knot is missing.
fn polar(mut c: Vec<Vec3>, knots: &[f64], s: usize, args: &[f64]) -> Option<Vec3> {
    let p = args.len();
    for (r, &x) in (1..=p).zip(args) {
        for i in (r..=p).rev() {
            let lo = *knots.get((s + i).checked_sub(p)?)?;
            let hi = *knots.get(s + 1 + i - r)?;
            let f = (x - lo) / (hi - lo);
            let (a, b) = (*c.get(i - 1)?, *c.get(i)?);
            *c.get_mut(i)? = a * (1.0 - f) + b * f;
        }
    }
    c.get(p).copied()
}

/// The Bezier coefficients over `[a, b]` of the piece [`polar`] reads.
fn bezier(c: &[Vec3], knots: &[f64], s: usize, [a, b]: [f64; 2]) -> Option<Vec<Vec3>> {
    let p = c.len().checked_sub(1)?;
    (0..=p)
        .map(|k| {
            let args: Vec<f64> = (0..p).map(|i| if i < p - k { a } else { b }).collect();
            polar(c.to_vec(), knots, s, &args)
        })
        .collect()
}

impl Ahead {
    /// Row `i` of the control points of `n`'s patch on spans `(su, sv)`, as [`Part`] holds them.
    fn seen(&self, n: &NurbsSurface<3>, su: usize, sv: usize, i: usize) -> Option<Vec<Vec3>> {
        let (o, dir) = (self.o, self.dir);
        // two axes square to the line, from the axis it runs least along
        let least = dir.x.abs().min(dir.y.abs()).min(dir.z.abs());
        let off = if dir.x.abs() == least {
            Vec3::X
        } else if dir.y.abs() == least {
            Vec3::Y
        } else {
            Vec3::Z
        };
        let e1 = Vec3::from(dir.cross(off).normalized()?);
        let e2 = dir.cross(e1);
        let i = (su + i).checked_sub(n.degree(ParamAxis::U))?;
        (sv.checked_sub(n.degree(ParamAxis::V))?..=sv)
            .map(|j| {
                let x = n.points().get(i, j)?;
                let w = n.weights().map_or(Some(1.0), |w| w.get(i, j).copied())?;
                let r = Vec3::new(x[0] - o.x, x[1] - o.y, x[2] - o.z);
                let along = r.dot(dir) + self.behind;
                Some(Vec3::new(w * r.dot(e1), w * r.dot(e2), w * along))
            })
            .collect()
    }
}

impl Part {
    /// The whole patch ([`crossings`]); `None` where the net has no such span or a vector is not
    /// finite. `tick` is asked before each row and column.
    fn of(
        n: &NurbsSurface<3>,
        (su, sv): (usize, usize),
        (u, v): ([f64; 2], [f64; 2]),
        line: &Ahead,
        tick: &mut dyn FnMut(u64) -> Result<(), Halt>,
    ) -> Result<Option<Self>, Halt> {
        let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
        // a row is q + 1 values of a blossom of (q + 1) q / 2 steps
        let work = |p: usize| ((p + 1) * (p + 1) * p / 2 / A_UNIT) as u64;
        let mut rows = Vec::with_capacity(p + 1);
        for i in 0..=p {
            tick(work(q))?;
            let Some(row) = line
                .seen(n, su, sv, i)
                .and_then(|row| bezier(&row, n.knots(ParamAxis::V), sv, v))
            else {
                return Ok(None);
            };
            rows.push(row);
        }
        let mut d = vec![Vec3::new(0.0, 0.0, 0.0); (p + 1) * (q + 1)];
        for j in 0..=q {
            tick(work(p))?;
            let column: Vec<Vec3> = rows.iter().filter_map(|r| r.get(j).copied()).collect();
            let Some(column) = bezier(&column, n.knots(ParamAxis::U), su, u) else {
                return Ok(None);
            };
            for (slot, c) in d.iter_mut().skip(j).step_by(q + 1).zip(column) {
                *slot = c;
            }
        }
        let finite = |d: &Vec3| d.x.is_finite() && d.y.is_finite() && d.z.is_finite();
        Ok(d.iter().all(finite).then_some(Self {
            d,
            rows: p + 1,
            cols: q + 1,
            lo: [0.0; 2],
            size: [1.0; 2],
            halvings: 0,
        }))
    }

    /// Whether every control vector lies more than `least` to one side of a line through the
    /// origin, or behind where meetings begin to count.
    fn misses(&self, least: f64) -> bool {
        if self.d.iter().all(|d| d.z < 0.0) {
            return true;
        }
        let Some([a, b]) = cone(self.d.iter().copied()) else {
            return false;
        };
        // the line square to the middle of the cone
        let m = a / across(a) + b / across(b);
        let size = across(m);
        self.d.iter().all(|d| d.x * m.x + d.y * m.y > least * size)
    }

    /// The control vectors' differences along `u`.
    fn along_u(&self) -> impl Iterator<Item = Vec3> + '_ {
        let next = self.d.iter().skip(self.cols);
        self.d.iter().zip(next).map(|(&a, &b)| b - a)
    }

    /// The control vectors' differences along `v`.
    fn along_v(&self) -> impl Iterator<Item = Vec3> + '_ {
        let step = |r: &'_ [Vec3]| -> Vec<Vec3> {
            r.iter()
                .zip(r.iter().skip(1))
                .map(|(&a, &b)| b - a)
                .collect()
        };
        self.d.chunks(self.cols).flat_map(step)
    }

    /// Whether the part holds one zero at most (module docs). Where every pair turns one way, each
    /// family lies to one side of a line, and the pairs of their ends turn that way; and a
    /// vector between two ends turns as they do.
    fn one_at_most(&self) -> bool {
        let (Some(du), Some(dv)) = (cone(self.along_u()), cone(self.along_v())) else {
            return false;
        };
        let turns = |way: f64| {
            du.iter()
                .all(|&a| dv.iter().all(|&b| way * turn(a, b) > 0.0))
        };
        turns(1.0) || turns(-1.0)
    }

    /// The vector at `x` of the part's own square and its two derivatives.
    fn jet(&self, x: [f64; 2]) -> Option<[Vec3; 3]> {
        // the last two of a de Casteljau: the value and the derivative
        let line = |mut c: Vec<Vec3>, t: f64| -> Option<[Vec3; 2]> {
            let p = c.len().checked_sub(1)?;
            while c.len() > 2 {
                c = c
                    .windows(2)
                    .filter_map(|w| Some(*w.first()? * (1.0 - t) + *w.get(1)? * t))
                    .collect();
            }
            let (a, b) = (*c.first()?, *c.get(1)?);
            Some([a * (1.0 - t) + b * t, (b - a) * p as f64])
        };
        let rows = self
            .d
            .chunks(self.cols)
            .map(|r| line(r.to_vec(), x[1]))
            .collect::<Option<Vec<_>>>()?;
        let [at, du] = line(rows.iter().map(|r| r[0]).collect(), x[0])?;
        let [dv, _] = line(rows.iter().map(|r| r[1]).collect(), x[0])?;
        Some([at, du, dv])
    }

    /// The part's zero, in its own square, where Newton from its middle comes to one in it or
    /// [`PAST`] its side. `tick` is asked before each step.
    fn zero(&self, tick: &mut dyn FnMut() -> Result<(), Halt>) -> Result<Option<[f64; 2]>, Halt> {
        let mut x = [0.5; 2];
        for _ in 0..STEPS {
            tick()?;
            let Some([at, du, dv]) = self.jet(x) else {
                return Ok(None);
            };
            let det = turn(du, dv);
            let step = [turn(at, dv) / det, turn(du, at) / det];
            x = [x[0] - step[0], x[1] - step[1]];
            if !x.iter().all(|x| (-1.0..=2.0).contains(x)) {
                return Ok(None);
            }
            if step.iter().all(|s| s.abs() <= 1.0e-13) {
                let inside = x.iter().all(|x| (-PAST..=1.0 + PAST).contains(x));
                return Ok(inside.then_some(x));
            }
        }
        Ok(None)
    }

    /// The part halved across the way its vectors spread more.
    fn halved(&self) -> [Self; 2] {
        let (far_u, far_v) = (
            self.along_u().map(across).fold(0.0, f64::max),
            self.along_v().map(across).fold(0.0, f64::max),
        );
        let along_u = far_u * (self.rows - 1) as f64 >= far_v * (self.cols - 1) as f64;
        let (count, step, lines, stride) = if along_u {
            (self.rows, self.cols, self.cols, 1)
        } else {
            (self.cols, 1, self.rows, self.cols)
        };
        let (mut a, mut b) = (self.d.clone(), self.d.clone());
        for line in 0..lines {
            let at = |k: usize| line * stride + k * step;
            let mut c: Vec<Vec3> = (0..count)
                .filter_map(|k| self.d.get(at(k)).copied())
                .collect();
            for k in 0..count {
                if let (Some(slot), Some(&first)) = (a.get_mut(at(k)), c.first()) {
                    *slot = first;
                }
                if let (Some(slot), Some(&last)) = (b.get_mut(at(count - 1 - k)), c.last()) {
                    *slot = last;
                }
                c = c
                    .windows(2)
                    .filter_map(|w| Some((*w.first()? + *w.get(1)?) * 0.5))
                    .collect();
            }
        }
        let ([x, y], [w, h]) = (self.lo, self.size);
        let (size, hi) = if along_u {
            ([0.5 * w, h], [x + 0.5 * w, y])
        } else {
            ([w, 0.5 * h], [x, y + 0.5 * h])
        };
        [(a, self.lo), (b, hi)].map(|(d, lo)| Self {
            d,
            rows: self.rows,
            cols: self.cols,
            lo,
            size,
            halvings: self.halvings + 1,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_num::fmath;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;

    /// The flat patch `(u, v, 0)` of degree `p` both ways, and the line in it from `u` 0 to 1.
    fn in_the_patch(
        p: usize,
        tick: &mut dyn FnMut(u64) -> Result<(), Halt>,
    ) -> Result<Vec<Point2>, Halt> {
        let k = || KnotVector::new(p, [vec![0.0; p + 1], vec![1.0; p + 1]].concat()).unwrap();
        let at = |i: usize| i as f64 / p as f64;
        let points = (0..=p)
            .flat_map(|i| (0..=p).map(move |j| [at(i), at(j), 0.0]))
            .collect();
        let n = NurbsSurface::new(k(), k(), Net::new(p + 1, p + 1, points).unwrap(), None).unwrap();
        let line = Ahead {
            o: Point3::new(-1.0, 0.3, 0.0),
            dir: Vec3::X,
            behind: 0.0,
            tol: 1.0e-6,
        };
        let foot = |uv: Point2| Some((uv.x + 1.0, (uv.y - 0.3).abs()));
        let unit = ([0.0, 1.0], [0.0, 1.0]);
        crossings(&n, (p, p), unit, &line, &foot, tick)
    }

    /// A stop asked for at any poll is taken there: while the patch is taken out, at its first
    /// cells and deep in the walk; and no step between two polls grows with the pairs of
    /// differences (992 by 992 at degree 31).
    #[test]
    fn a_stop_is_taken_at_the_next_poll() {
        for p in [3, 31] {
            for last in [1, p, 2 * p + 2, 2 * p + 3, 80] {
                let mut polls = 0;
                let got = in_the_patch(p, &mut |_| {
                    polls += 1;
                    if polls == last {
                        Err(Halt::Stopped)
                    } else {
                        Ok(())
                    }
                });
                assert_eq!((got, polls), (Err(Halt::Stopped), last), "degree {p}");
            }
        }
    }

    /// Left alone, the same line ends undecided, at its smallest cell, a high degree at more work.
    #[test]
    fn a_line_in_the_patch_is_undecided() {
        for (p, most) in [(3, 3_000), (31, 60_000)] {
            let mut units = 0;
            let got = in_the_patch(p, &mut |n| {
                units += n;
                Ok(())
            });
            assert!(matches!(got, Err(Halt::Undecided(_))), "{got:?}");
            assert!(units < most, "degree {p}: {units}");
        }
    }

    /// The ends by angle, and none for vectors that go round the origin, point against each
    /// other, or are zero.
    #[test]
    fn a_cone_is_told_by_its_ends() {
        let at = |a: f64| Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        let of = |a: &[f64]| cone(a.iter().map(|a| at(*a)));
        assert_eq!(of(&[0.3, 1.9, -0.8, 1.0, 0.3]), Some([at(-0.8), at(1.9)]));
        assert_eq!(of(&[0.3, 0.3]), Some([at(0.3); 2]));
        assert_eq!(of(&[0.0, 2.1, 4.2]), None);
        let (x, zero) = (Vec3::X, Vec3::new(0.0, 0.0, 5.0));
        assert_eq!(cone([x, -x].into_iter()), None);
        assert_eq!(cone([x, zero].into_iter()), None);
        assert_eq!(cone([zero].into_iter()), None);
    }
}
