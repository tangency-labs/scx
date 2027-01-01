// Written for solidcorex. Apache-2.0.
//! Whether a surface comes back to one place at two parameters ([`Itself::verdict`]): the search
//! `scx-local`'s extensions ask of a grown face, and [`carry_across`](crate::carry_across) of a
//! surface run on straight. The caller says which cells it knows already and which it does not ask
//! about ([`Parts`]). Each pair of cells left is
//!
//! - **clear**, where their images are apart, or, for two cells that touch, where the surface is
//!   one to one over the box holding both ([`crate::one_to_one`]);
//! - **searched for a crossing** where they do not touch and their boxes are not apart: one place of
//!   the surface at two parameters, proved to be there by Krawczyk's test;
//! - cut, else. What is still open after the most pieces is [`Verdict::Undecided`].

use std::collections::VecDeque;

use scx_algo::krawczyk::{inverse3, krawczyk};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::Surface;
use crate::one_to_one::{Halted, injective, injective_across, paid};

/// Cells and pairs of cells looked at for one face at most.
const PIECES: usize = 1 << 14;

/// Pieces one box holding two touching cells is cut into at most before the cells are.
const TOGETHER: usize = 16;

/// Pairs of cells a crossing is searched from at most ([`Grown::crossing`]).
const SEARCHES: usize = 256;

/// Newton steps of one search at most.
const STEPS: usize = 16;

/// Halvings of a cell's side at most in finding where to cut it ([`Grown::cut`]).
const HALVINGS: usize = 24;

/// Parts a closed direction is cut in before the surface is asked about itself ([`cut_round`]).
const ROUND: u32 = 8;

/// The vector of no length.
const NIL: Vec3 = Vec3::new(0.0, 0.0, 0.0);

/// What is known of a surface and itself ([`Itself::verdict`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// Proved clear of itself, but where the caller knows it: one sheet where its parts touch in the
    /// parameters, more than the resolution apart where they do not.
    Clear,
    /// Proved to cross itself.
    Crosses,
    /// Neither.
    Undecided,
}

/// What is proved of the images of two cells that do not touch.
#[derive(Clone, Copy)]
enum Apart {
    /// More than the resolution apart.
    Far,
    /// Apart, by no more than the resolution as proved: one place to the kernel, so that they are
    /// clear only where they are one sheet.
    Near,
    /// Nothing.
    Unproved,
}

/// Two cells to settle, or one with itself.
#[derive(Clone, Copy)]
enum Ask {
    One(Extent2d),
    Two(Extent2d, Extent2d),
}

/// Which cells of a surface's parameters [`Itself::verdict`] is asked about.
pub trait Parts {
    /// Whether all of `cell` is known: two such cells are not asked about each other.
    fn known(&mut self, cell: Extent2d) -> bool;
    /// Whether none of `cell` is asked about.
    fn off(&mut self, cell: Extent2d) -> bool;
    /// Whether all of `cell` is proved asked about.
    fn inside(&mut self, cell: Extent2d) -> bool;
    /// Whether all of `cell` is proved outside what is known.
    fn fresh(&mut self, cell: Extent2d) -> bool;
}

/// Why [`Itself::verdict`] has no answer.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ItselfError {
    /// The budget or the stop.
    Halted(Halted),
    /// A cell has no box: a defect.
    NoBox,
}

impl From<Halted> for ItselfError {
    fn from(h: Halted) -> Self {
        Self::Halted(h)
    }
}

/// A surface asked about itself over a box of its parameters.
#[derive(Clone, Copy, Debug)]
pub struct Itself<'a> {
    s: &'a Surface,
    /// The box of its parameters.
    to: Extent2d,
    /// Whether the surface joins itself across the cut of each parameter, at the ends of `to`.
    joins: [bool; 2],
    /// Nearer than this is one place.
    zone: f64,
}

impl<'a> Itself<'a> {
    /// `s` over `to`; two places nearer than `zone` are one.
    ///
    /// # Errors
    ///
    /// [`Halted`]: a unit is charged for each point of the four sides of a net, before they are read.
    pub fn new(
        s: &'a Surface,
        to: Extent2d,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, Halted> {
        let ends = match s {
            Surface::Nurbs(n) => 2 * (n.points().nrows() + n.points().ncols()),
            _ => 0,
        };
        paid(ends, budget, stop)?;
        let joins = [ParamAxis::U, ParamAxis::V].map(|axis| joined(s, to, axis));
        Ok(Self { s, to, joins, zone })
    }

    /// `cells` as [`verdict`](Self::verdict) settles them where the surface joins itself ([`cut_round`]).
    #[must_use]
    pub fn cut_round(&self, cells: &[Extent2d]) -> Vec<Extent2d> {
        cut_round(cells, self.joins)
    }

    /// Whether the surface meets itself over `cells`, which cover the box of parameters asked, where
    /// `parts` counts it. At most `1 << 14` cells and pairs of cells are looked at, `cells` and their
    /// pairs first; no more than three times as many are held at once, however many `cells` there are.
    ///
    /// # Errors
    ///
    /// [`ItselfError::Halted`]: before `parts` is asked of a cell or a pair the stop is polled and a unit
    /// charged, whether or not it is then passed over; and a unit for each piece read and each crossing
    /// searched for. A unit is one pair, which can invoke two callbacks (`known` or `off` of each of
    /// its cells): a stop set in the first is heard before the next pair. [`ItselfError::NoBox`] for a cell with no box, which is a defect.
    pub fn verdict(
        &self,
        cells: &[Extent2d],
        parts: &mut impl Parts,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Verdict, ItselfError> {
        paid(0, budget, stop)?;
        // the largest first, so that a crossing is searched for all over the face: the cells given and
        // their pairs, each made as it is reached, then what is cut from them in the order it was cut
        let mut given = cells.iter().enumerate().flat_map(|(i, &a)| {
            let after = cells.iter().skip(i + 1);
            core::iter::once(Ask::One(a)).chain(after.map(move |&b| Ask::Two(a, b)))
        });
        let mut asks: VecDeque<Ask> = VecDeque::new();
        let (mut looked, mut searches) = (0, 0);
        while let Some(ask) = given.next().or_else(|| asks.pop_front()) {
            looked += 1;
            if looked > PIECES {
                return Ok(Verdict::Undecided);
            }
            paid(1, budget, stop)?;
            let cells = match ask {
                Ask::One(c) => [c, c],
                Ask::Two(a, b) => [a, b],
            };
            if cells.iter().all(|&c| parts.known(c)) || cells.iter().any(|&c| parts.off(c)) {
                continue;
            }
            match ask {
                Ask::One(c) => {
                    if injective(self.s, c, TOGETHER, budget, stop)? {
                        continue;
                    }
                    let [a, b] = self.cut(c, self.longer(c))?;
                    asks.extend([Ask::One(a), Ask::One(b), Ask::Two(a, b)]);
                }
                Ask::Two(a, b) => {
                    let touching = self.touch(a, b);
                    if touching.is_empty() {
                        match self.apart(a, b) {
                            Apart::Far => continue,
                            // either side of a thin cell of one sheet, or a sheet back at itself
                            Apart::Near => {
                                if injective(self.s, a.union(b), TOGETHER, budget, stop)? {
                                    continue;
                                }
                            }
                            Apart::Unproved => {}
                        }
                        if searches < SEARCHES {
                            searches += 1;
                            paid(1, budget, stop)?;
                            if self.crossing([a.mid(), b.mid()], parts).is_some() {
                                return Ok(Verdict::Crosses);
                            }
                        }
                    }
                    // Touching both ways round a closed surface, no one box holds all they share.
                    if let [parts] = touching.as_slice()
                        && injective_across(self.s, parts, TOGETHER, budget, stop)?
                    {
                        continue;
                    }
                    asks.extend(self.parted(a, b)?);
                }
            }
        }
        Ok(Verdict::Clear)
    }

    /// How far the surface over `a` is proved from the surface over `b`.
    fn apart(&self, a: Extent2d, b: Extent2d) -> Apart {
        let (Some(a), Some(b)) = (self.s.box_over(a), self.s.box_over(b)) else {
            return Apart::Unproved;
        };
        if a.intersect(b).is_some() {
            return Apart::Unproved;
        }
        match a.expanded(self.zone) {
            Some(wide) if wide.intersect(b).is_none() => Apart::Far,
            _ => Apart::Near,
        }
    }

    /// The pairs left of `a` and `b` with the larger in space cut in two: across the side whose halves'
    /// boxes clear more of the other cell, so that two parts near each other along a line are not cut
    /// along it; the longer one where they clear as many.
    fn parted(&self, a: Extent2d, b: Extent2d) -> Result<Vec<Ask>, ItselfError> {
        let size = |c: Extent2d| {
            self.s
                .box_over(c)
                .map_or(f64::INFINITY, |b| b.size().length())
        };
        let (cell, kept) = if size(a) >= size(b) { (a, b) } else { (b, a) };
        let other = self.s.box_over(kept);
        let clears = |halves: &[Extent2d; 2]| {
            let clear = |h: &&Extent2d| match (self.s.box_over(**h), other) {
                (Some(h), Some(o)) => h.intersect(o).is_none(),
                _ => false,
            };
            halves.iter().filter(clear).count()
        };
        let longer = self.longer(cell);
        let first = self.cut(cell, longer)?;
        let second = self.cut(cell, longer.opposite())?;
        let halves = if clears(&second) > clears(&first) {
            second
        } else {
            first
        };
        Ok(halves.map(|h| Ask::Two(h, kept)).to_vec())
    }

    /// The surface's point at `t` along `axis`, the middle of `c` in the other parameter.
    fn across(&self, c: Extent2d, axis: ParamAxis, t: f64) -> Point3 {
        let m = c.mid();
        self.s.point(match axis {
            ParamAxis::U => Point2::new(t, m.y),
            ParamAxis::V => Point2::new(m.x, t),
        })
    }

    /// The chords from `t` back to the start of `c` along `axis` and on to its end.
    fn chords(&self, c: Extent2d, axis: ParamAxis, t: f64) -> [f64; 2] {
        let o = self.across(c, axis, t);
        sides(c, axis).map(|end| self.across(c, axis, end).distance(o))
    }

    /// The side of `c` the longer in space, by its chords from the middle.
    fn longer(&self, c: Extent2d) -> ParamAxis {
        let m = c.mid();
        let [u, v] = [(ParamAxis::U, m.x), (ParamAxis::V, m.y)].map(|(axis, t)| {
            let [back, on] = self.chords(c, axis, t);
            back + on
        });
        if u >= v { ParamAxis::U } else { ParamAxis::V }
    }

    /// `c` in two across `axis`, where the two parts are about as
    /// long as each other in space: the parameter's middle, unless one is more than twice the other
    /// there. A net grown nearly as far as its parameter goes has a long stretch of it over next to no
    /// length, and its middle cuts nothing off.
    fn cut(&self, c: Extent2d, axis: ParamAxis) -> Result<[Extent2d; 2], ItselfError> {
        let ends = sides(c, axis);
        let [mut lo, mut hi] = ends;
        let mut t = 0.5 * (lo + hi);
        // any place inside serves as a cut: this only finds a good one
        for _ in 0..HALVINGS {
            let [back, on] = self.chords(c, axis, t);
            if back > 2.0 * on {
                hi = t;
            } else if on > 2.0 * back {
                lo = t;
            } else {
                break;
            }
            let next = 0.5 * (lo + hi);
            if next <= lo || next >= hi {
                break;
            }
            t = next;
        }
        let two = match axis {
            ParamAxis::U => [
                Extent2d::from_bounds(c.x_min(), c.y_min(), t, c.y_max()),
                Extent2d::from_bounds(t, c.y_min(), c.x_max(), c.y_max()),
            ],
            ParamAxis::V => [
                Extent2d::from_bounds(c.x_min(), c.y_min(), c.x_max(), t),
                Extent2d::from_bounds(c.x_min(), t, c.x_max(), c.y_max()),
            ],
        };
        match two {
            [Some(a), Some(b)] => Ok([a, b]),
            _ => Err(ItselfError::NoBox),
        }
    }

    /// Each way `a` and `b` touch or overlap in the parameters, as the parts of the box holding
    /// both: straight, and across a cut the surface joins itself at.
    fn touch(&self, a: Extent2d, b: Extent2d) -> Vec<Vec<Extent2d>> {
        let mut out = Vec::new();
        if a.intersect(b).is_some() {
            out.push(vec![a.union(b)]);
        }
        let to = self.to;
        for (lo, hi) in [(a, b), (b, a)] {
            if self.joins[0]
                && lo.x_min() == to.x_min()
                && hi.x_max() == to.x_max()
                && lo.x_max() < hi.x_min()
                && lo.y_interval().intersect(hi.y_interval()).is_some()
            {
                let y = lo.union(hi).y_interval();
                out.push(vec![
                    Extent2d::from_intervals(hi.x_interval(), y),
                    Extent2d::from_intervals(lo.x_interval(), y),
                ]);
            }
            if self.joins[1]
                && lo.y_min() == to.y_min()
                && hi.y_max() == to.y_max()
                && lo.y_max() < hi.y_min()
                && lo.x_interval().intersect(hi.x_interval()).is_some()
            {
                let x = lo.union(hi).x_interval();
                out.push(vec![
                    Extent2d::from_intervals(x, hi.y_interval()),
                    Extent2d::from_intervals(x, lo.y_interval()),
                ]);
            }
        }
        out
    }

    /// A place where the surface is proved to pass through itself, searched from the parameters
    /// `start`: the boxes of its two parameters, each the zone in space wider than proved, inside what
    /// `parts` asks about and one of them outside what it knows. `None` proves nothing.
    ///
    /// The search is Newton's on `S(p) = S(q)`, three equations in four numbers, by the shortest
    /// step in space. The proof holds one of the four where it landed, the one whose loss leaves
    /// the other three partials the least flat, and asks Krawczyk's test for the root in those: they
    /// are independent there, so the two sheets are not tangent, and cross.
    fn crossing(&self, start: [Point2; 2], parts: &mut impl Parts) -> Option<[Extent2d; 2]> {
        let mut x = start.map(|p| [p.x, p.y]).as_flattened().try_into().ok()?;
        let [lo, hi] = [self.to.min(), self.to.max()];
        let ends = [[lo.x, hi.x], [lo.y, hi.y]];
        for _ in 0..STEPS {
            let (gap, partials) = self.gap(x)?;
            let step = shortest(gap, partials)?;
            let mut moved = false;
            for ((x, d), [lo, hi]) in x.iter_mut().zip(step).zip(ends.into_iter().cycle()) {
                let to = (*x + d).clamp(lo, hi);
                moved |= (to - *x).abs() > 1e-13 * (hi - lo);
                *x = to;
            }
            if !moved {
                break;
            }
        }
        let (_, partials) = self.gap(x)?;
        // the three unknowns: all but the one held
        let (held, columns) = (0..4)
            .filter_map(|held| {
                let keep: [usize; 3] = others(held);
                let [a, b, c] = keep.map(|i| partials.get(i).copied().unwrap_or(NIL));
                let volume = a.dot(b.cross(c)).abs() / (a.length() * b.length() * c.length());
                volume.is_finite().then_some((held, [a, b, c], volume))
            })
            .max_by(|a, b| a.2.total_cmp(&b.2))
            .map(|(held, columns, _)| (held, columns))?;
        let free: [usize; 3] = others(held);
        let fixed = Ivl::from(*x.get(held)?);
        let all = |y: [Ivl; 3]| {
            let mut out = [fixed; 4];
            for (i, y) in free.into_iter().zip(y) {
                if let Some(o) = out.get_mut(i) {
                    *o = y;
                }
            }
            out
        };
        let s = self.s;
        let jets = |y: [Ivl; 3]| {
            let [pu, pv, qu, qv] = all(y);
            Some([s.jet_over(cell(pu, pv)?)?, s.jet_over(cell(qu, qv)?)?])
        };
        let mid = free.map(|i| x.get(i).copied().unwrap_or(f64::NAN));
        let root = krawczyk::<core::convert::Infallible, _, _, 3>(
            mid,
            inverse3(columns)?,
            |y| Ok(jets(y).map(|[p, q]| (p.p - q.p).to_array())),
            |y| {
                Ok(jets(y).map(|[p, q]| {
                    let c = [p.su, p.sv, -q.su, -q.sv];
                    free.map(|i| c.get(i).map_or([Ivl::whole(); 3], |c| c.to_array()))
                }))
            },
        );
        let Ok(root) = root;
        let [pu, pv, qu, qv] = all(root?);
        // a guard round each root, the zone over the length of each partial there
        let wide = |u: Ivl, v: Ivl, [su, sv]: [Vec3; 2]| {
            cell(u, v)?.expanded_vec(Vec2::new(self.zone / su.length(), self.zone / sv.length()))
        };
        let [pa, pb, qa, qb] = partials;
        let (p, q) = (wide(pu, pv, [pa, pb])?, wide(qu, qv, [qa, qb])?);
        let holds = p.intersect(q).is_none()
            && parts.inside(p)
            && parts.inside(q)
            && (parts.fresh(p) || parts.fresh(q));
        holds.then_some([p, q])
    }

    /// `S(p) - S(q)` at `x`, the two parameters `p` and `q`, and its partials in the four.
    fn gap(&self, [pu, pv, qu, qv]: [f64; 4]) -> Option<(Vec3, [Vec3; 4])> {
        let at = |u, v| {
            let j = self.s.jet::<1>(Point2::new(u, v), [Approach::Above; 2]);
            Some((j.get(0, 0)?, j.get(1, 0)?, j.get(0, 1)?))
        };
        let ((p, a, b), (q, c, d)) = (at(pu, pv)?, at(qu, qv)?);
        Some((p - q, [a, b, -c, -d]))
    }
}

/// `cells` cut in 8 along each direction the surface is `closed` in: no proof holds over a whole
/// turn, and a pair of cells a turn long is cut along its thin side over and over instead. The parts
/// cover each cell: one whose length is past the largest number is left whole along that direction.
#[must_use]
pub fn cut_round(cells: &[Extent2d], closed: [bool; 2]) -> Vec<Extent2d> {
    let cut = |e: Extent1d, closed: bool| -> Vec<Extent1d> {
        let n = if closed { ROUND } else { 1 };
        let at = |i: u32| match i {
            0 => e.min(),
            i if i == n => e.max(),
            // divided first: seven lengths may be past the largest number where one is not
            i => e.min() + e.length() / f64::from(n) * f64::from(i),
        };
        let all: Option<Vec<_>> = (0..n).map(|i| Extent1d::new(at(i), at(i + 1))).collect();
        all.unwrap_or_else(|| vec![e])
    };
    let [u, v] = closed;
    let parts = |c: &Extent2d| {
        let (us, vs) = (cut(c.x_interval(), u), cut(c.y_interval(), v));
        us.into_iter().flat_map(move |u| {
            let all = vs.clone().into_iter();
            all.map(move |v| Extent2d::from_intervals(u, v))
        })
    };
    cells.iter().flat_map(parts).collect()
}

/// The ends of `c` along `axis`.
fn sides(c: Extent2d, axis: ParamAxis) -> [f64; 2] {
    match axis {
        ParamAxis::U => [c.x_min(), c.x_max()],
        ParamAxis::V => [c.y_min(), c.y_max()],
    }
}

/// The three of the four unknowns that are not `held`.
fn others(held: usize) -> [usize; 3] {
    [1, 2, 3].map(|k| (held + k) % 4)
}

/// The box of parameters `u` by `v`.
fn cell(u: Ivl, v: Ivl) -> Option<Extent2d> {
    Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
}

/// The step of four numbers that takes `gap` to 0 as its partials tell it, the shortest in space:
/// each number measured by its partial's length.
fn shortest(gap: Vec3, partials: [Vec3; 4]) -> Option<[f64; 4]> {
    let units = partials.map(|c| c.normalized().map_or(NIL, UnitVec3::as_vec));
    let mut columns = [NIL; 3];
    for c in units {
        for (m, x) in columns.iter_mut().zip([c.x, c.y, c.z]) {
            *m += c * x;
        }
    }
    let [x, y, z] = inverse3(columns)?.map(|[a, b, c]| a * gap.x + b * gap.y + c * gap.z);
    let y = Vec3::new(x, y, z);
    let mut out = [0.0; 4];
    for ((o, c), u) in out.iter_mut().zip(partials).zip(units) {
        let l = c.length();
        if l > 0.0 {
            *o = -u.dot(y) / l;
        }
    }
    out.iter().all(|x| x.is_finite()).then_some(out)
}

/// Whether the ends of `to` along `axis` are one row of `s`: the ends of its net, clamped, the
/// same points and weights there.
fn joined(s: &Surface, to: Extent2d, axis: ParamAxis) -> bool {
    let Surface::Nurbs(n) = s else { return false };
    let (d, t) = match axis {
        ParamAxis::U => (n.domain().x_interval(), to.x_interval()),
        ParamAxis::V => (n.domain().y_interval(), to.y_interval()),
    };
    d == t && n.knot_vector(axis).is_clamped() && one_row(n, axis)
}

/// Whether the first and last rows of `n` along `axis` are the same to the bit, and the surface is
/// the same there: a rational net is its homogeneous rows, whose points are only their quotients
/// rounded.
fn one_row(n: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    fn meet<P: PartialEq>(net: &scx_nurbs_surface::Net<P>, axis: ParamAxis) -> bool {
        match axis {
            ParamAxis::U => net.row(0) == net.row(net.nrows().saturating_sub(1)),
            ParamAxis::V => net.rows().all(|r| r.first() == r.last()),
        }
    }
    meet(n.points(), axis)
        && n.weights().is_none_or(|w| meet(w, axis))
        && n.weighted_points().is_none_or(|w| meet(w, axis))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::{NurbsSurface, ParamAxis, one_row};

    /// Two rows of weight 1.5 whose homogeneous points differ in the last place and whose points,
    /// the quotients rounded, are the same: not one row of the surface.
    #[test]
    fn rows_that_only_round_alike_are_not_one_row() {
        // the first number from 1.75 up whose next gives the same quotient
        let mut x = 1.75_f64;
        while x / 1.5 != x.next_up() / 1.5 {
            x = x.next_up();
        }
        let closed = |last: f64| {
            let rows = [[x, 0.0], [3.0, 3.0], [last, 0.0]];
            let h = rows.iter().flat_map(|&[a, b]| [[a, b, 0.0], [a, b, 6.0]]);
            NurbsSurface::from_homogeneous(
                KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(3, 2, h.collect()).unwrap(),
                Net::new(3, 2, vec![1.5; 6]).unwrap(),
            )
            .unwrap()
        };
        let near = closed(x.next_up());
        assert_eq!(near.points().row(0), near.points().row(2));
        assert!(!one_row(&near, ParamAxis::U));
        assert!(one_row(&closed(x), ParamAxis::U));
    }
}
