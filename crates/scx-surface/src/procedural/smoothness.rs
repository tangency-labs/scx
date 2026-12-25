// Written for solidcorex. Apache-2.0.
//! How often a procedural surface's definition is differentiable across the lines of its uv
//! where its formula changes (row PF7538).
//!
//! A bound that takes a curve on the surface as one smooth piece needs its first derivative
//! continuous. The offset of a net only once differentiable at a knot is only continuous there:
//! the base's normal turns at another rate on either side. Read from the knots' multiplicities
//! alone, never from whether a partial is seen to step
//! ([`NurbsSurface::steps`](scx_nurbs_surface::NurbsSurface::steps) decides that to rounding):
//! a knot the surface happens to be smoother across is counted as its multiplicity says.

use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::path::{motion_joints, profile_breaks};
use super::{Definition, Procedural, Profile, Shape};
use crate::Surface;

/// A line of constant parameter and the order of the partials continuous across it: 0 for the
/// point alone, below zero where the point itself may jump.
type Line = (f64, i32);

/// The lines of a surface's uv across which it is not known to be twice continuously
/// differentiable, each with the order it is ([`Procedural::continuity`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Smoothness {
    lines: [Vec<Line>; 2],
    /// Whether the lines could not all be told (a box too many periods out): any box may then
    /// hold one, of no known order.
    unread: bool,
}

impl Smoothness {
    /// The least order of continuity across a line strictly inside the box `u x v`; `None`
    /// where the box holds no line. Where the lines could not be told, below every order.
    #[must_use]
    pub fn inside(&self, u: Ivl, v: Ivl) -> Option<i32> {
        if self.unread {
            return Some(i32::MIN);
        }
        let [us, vs] = &self.lines;
        let least = |lines: &[Line], x: Ivl| {
            let from = lines.partition_point(|l| l.0 <= x.lo);
            lines
                .iter()
                .skip(from)
                .take_while(|l| l.0 < x.hi)
                .map(|l| l.1)
                .min()
        };
        least(us, u).into_iter().chain(least(vs, v)).min()
    }

    /// Whether no line is held.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        !self.unread && self.lines.iter().all(Vec::is_empty)
    }

    /// The lines across `axis` that could be told, increasing, with their orders.
    #[must_use]
    pub fn lines(&self, axis: ParamAxis) -> &[(f64, i32)] {
        let [u, v] = &self.lines;
        match axis {
            ParamAxis::U => u,
            ParamAxis::V => v,
        }
    }

    /// The same without the lines across which the surface is `order` times continuously
    /// differentiable.
    #[must_use]
    pub fn below(mut self, order: i32) -> Self {
        for lines in &mut self.lines {
            lines.retain(|l| l.1 < order);
        }
        self
    }
}

impl Procedural {
    /// Where, strictly inside `over`, the definition ([`Procedural::eval`]) is not known to be
    /// twice continuously differentiable, and how often it is.
    #[must_use]
    pub fn smoothness(&self, over: Extent2d) -> Smoothness {
        let mut unread = false;
        let mut of = |axis, over| {
            let mut out = lines(self, axis, over).unwrap_or_else(|| {
                unread = true;
                Vec::new()
            });
            out.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            out.dedup_by_key(|l| l.0);
            out.retain(|l| l.1 < 2);
            out
        };
        let lines = [
            of(ParamAxis::U, over.x_interval()),
            of(ParamAxis::V, over.y_interval()),
        ];
        Smoothness { lines, unread }
    }
}

/// `p - m` as an order: a B-spline of degree `p` across a knot of multiplicity `m`.
fn order(degree: usize, times: usize) -> i32 {
    let small = |n: usize| i32::try_from(n).unwrap_or(i32::MAX);
    small(degree).saturating_sub(small(times))
}

/// The knot lines of `n`; `None` where they cannot be told.
fn of_net(n: &NurbsSurface<3>, axis: ParamAxis, over: Extent1d) -> Option<Vec<Line>> {
    let p = n.knot_vector(axis).degree();
    let lines = n.knot_lines(axis, over.min(), over.max())?;
    Some(lines.map(|k| (k.at, order(p, k.times))).collect())
}

/// Of a base: an analytic one is smooth, its arcs' formulas being one surface's.
fn of_base(base: &Surface, axis: ParamAxis, over: Extent1d) -> Option<Vec<Line>> {
    match base {
        Surface::Nurbs(n) => of_net(n, axis, over),
        Surface::Procedural(p) => lines(p, axis, over),
        _ => Some(Vec::new()),
    }
}

/// Every line of `p` across `axis` inside `over` with a finite order, unsorted; `None` where they
/// cannot be told.
fn lines(p: &Procedural, axis: ParamAxis, over: Extent1d) -> Option<Vec<Line>> {
    let flipped = |base: &Surface, [fu, fv]: [bool; 2]| {
        if if axis == ParamAxis::U { fu } else { fv } {
            let mut out = of_base(base, axis, over.negated())?;
            for l in &mut out {
                l.0 = -l.0;
            }
            Some(out)
        } else {
            of_base(base, axis, over)
        }
    };
    let generator = |profile: &Profile| -> Vec<Line> {
        let orders = |k: f64| match &profile.shape {
            Shape::Nurbs(n) => {
                let times = n.knots().iter().filter(|&&x| x == k).count();
                order(n.degree(), times)
            }
            // a conic's arcs are one conic's
            Shape::Closed(_) => i32::MAX,
            // read from a fit's knots: not known
            Shape::Meridian(_) => -1,
        };
        profile_breaks(profile)
            .into_iter()
            .filter(|&k| over.min() < k && k < over.max())
            .map(|k| (k, orders(k)))
            .collect()
    };
    Some(match p.definition() {
        // the normal takes one derivative
        Definition::Offset(o) => flipped(o.base(), o.flip())?
            .into_iter()
            .map(|(t, c)| (t, c.saturating_sub(1)))
            .collect(),
        // the volume's maps are analytic
        Definition::InVolume(iv) => flipped(iv.base(), iv.flip())?,
        // the definition is read as its net
        Definition::Blend(_) => of_net(p.net(), axis, over)?,
        Definition::Revolution(r) if axis == ParamAxis::V => generator(&r.profile),
        Definition::Extrusion(e) if axis == ParamAxis::U => generator(&e.profile),
        // the wall leans by its line's direction, one derivative of the generator
        Definition::DraftWall(w) if axis == ParamAxis::U => generator(&w.profile)
            .into_iter()
            .map(|(t, c)| (t, c.saturating_sub(1)))
            .collect(),
        Definition::Sweep(s) if axis == ParamAxis::V => generator(&s.profile),
        Definition::Sweep(s) => {
            // The turning rate steps at a path's joints, and at a screw's stations by rounding at
            // least: the point alone is continuous.
            motion_joints(&s.motion)
                .0
                .into_iter()
                .filter(|&k| over.min() < k && k < over.max())
                .map(|k| (k, 0))
                .collect()
        }
        Definition::Revolution(_) | Definition::Extrusion(_) | Definition::DraftWall(_) => {
            Vec::new()
        }
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::sync::Arc;

    use scx_num::budget::{Budget, Stop};
    use scx_num::units::Length;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    use super::*;
    use crate::Offset;

    /// A sheet of degree 3 by 1, its `u` knots at 1/4, 1/2 and 3/4 once, twice and three times,
    /// and its offsets once and twice over: each takes one from the order, and the offset run
    /// the other way has its lines at the negated places.
    #[test]
    fn an_offset_is_one_derivative_less_smooth_than_its_base() {
        let mut k = vec![0.0; 4];
        k.extend([0.25, 0.5, 0.5, 0.75, 0.75, 0.75]);
        k.extend([1.0; 4]);
        let ku = KnotVector::new(3, k).unwrap();
        let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // at the Greville abscissae, `x` is `u` itself: the sheet is flat, and as smooth as can be
        let at = |i: usize| ku.knots()[i + 1..i + 4].iter().sum::<f64>() / 3.0;
        let pts = (0..10).flat_map(|i| [[at(i), 0.0, 0.0], [at(i), 1.0, 0.0]]);
        let net = Net::new(10, 2, pts.collect()).unwrap();
        let base = Surface::Nurbs(Arc::new(
            NurbsSurface::new(ku.clone(), kv, net, None).unwrap(),
        ));
        let unit = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let off = |s: Surface| {
            let (mut b, stop) = (Budget::unlimited(), Stop::new());
            // the net is not read: it covers a part of the sheet clear of the knots
            let part = Extent2d::from_bounds(0.0, 0.0, 0.2, 1.0).unwrap();
            let o = Offset::new(s, Length::from_mm(0.5), part, 1.0, &mut b, &stop).unwrap();
            Procedural::new(o).unwrap()
        };
        let one = off(base);
        let all = one.smoothness(unit);
        assert_eq!(all.lines(ParamAxis::U), &[(0.25, 1), (0.5, 0), (0.75, -1)]);
        assert!(all.lines(ParamAxis::V).is_empty());
        let i = |a, b| Ivl::new(a, b);
        assert_eq!(all.inside(i(0.3, 0.6), i(0.0, 1.0)), Some(0));
        assert_eq!(all.inside(i(0.25, 0.5), i(0.0, 1.0)), None);
        assert_eq!(all.inside(i(0.2, 0.8), i(0.0, 1.0)), Some(-1));
        let few = all.below(1);
        assert_eq!(few.lines(ParamAxis::U), &[(0.5, 0), (0.75, -1)]);
        let back = one.reversed(ParamAxis::U).0;
        let left = Extent2d::from_bounds(-1.0, 0.0, 0.0, 1.0).unwrap();
        assert_eq!(
            back.smoothness(left).lines(ParamAxis::U),
            &[(-0.75, -1), (-0.5, 0), (-0.25, 1)]
        );
        let two = off(Surface::Procedural(Arc::new(one)));
        assert_eq!(
            two.smoothness(unit).lines(ParamAxis::U),
            &[(0.25, 0), (0.5, -1), (0.75, -2)]
        );
    }
}
