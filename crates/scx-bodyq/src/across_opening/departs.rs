// Written for solidcorex. Apache-2.0.
//! How a line or circle leaves a face it touches at a known place: that it does not come back to
//! the face's surface over a stretch from there, proved on enclosures. A crossing's end strips are
//! read so, since no distance tells a second touch from the known one beside it.
//!
//! The face's parameters are cut into cells, and those whose boxes stand off the stretch's box
//! are dropped. The cells left must make one box `D` that holds the known place: another part of the
//! surface that passes near the end may meet the stretch further in. Only where the surface is
//! stored as periodic does `D` run across its cut, as the one box it is once the part past the cut
//! is moved by a period. With `c` the
//! curve and `S` the surface, `S(u, v) - c(t)` is then one to one over `D` and the stretch where
//! the interval determinant `(S_u x S_v) . c'` is clear of 0: by the mean value theorem taken in
//! each coordinate, the difference of two of its values is a matrix out of the enclosure times the
//! difference of the arguments, and no such matrix is singular. So the known touch is the only one.
//!
//! A carrying face ([`Meets::Along`]) runs on under the stretch, and no determinant is clear of 0.
//! It is proved a graph over its tangent plane over `D`, no further from the stretch than the
//! tolerance: it can reach the stretch only over one of its own edges.

use scx_brep::Face;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::jet::SurfaceJet;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::curve_box;
use crate::error::BodyqError;

/// Cells one proof reads at most, and those it may be left with.
const CELLS: usize = 4096;
const LEFT: usize = 64;
/// Newton steps to the known place.
const STEPS: usize = 12;

/// How the face meets the curve at the known place.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Meets {
    /// The curve crosses it.
    Across,
    /// The curve runs on along it.
    Along,
}

/// A stretch of a line or circle that starts at a known place of a face.
pub(super) struct Strip<'a> {
    pub(super) curve: &'a Curve,
    /// Its parameter at the known place, and the place.
    pub(super) from: f64,
    pub(super) place: Point3,
    /// Its signed length in the parameter at most.
    pub(super) most: f64,
    pub(super) tol: f64,
}

impl Strip<'_> {
    /// The longest of the strip's halvings the proof holds over; `None` where it holds over none.
    pub(super) fn clear_of(
        &self,
        f: Face<'_>,
        how: Meets,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BodyqError> {
        let Some(uv) = f.uv_cover() else {
            return Ok(None);
        };
        self.clear_over(f.surface(), uv, how, budget, stop)
    }

    /// [`Strip::clear_of`] for the surface `s` over `uv`.
    fn clear_over(
        &self,
        s: &Surface,
        uv: Extent2d,
        how: Meets,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, BodyqError> {
        let mut long = self.most;
        loop {
            let (a, b) = (self.from, self.from + long);
            // (a strip no longer than the tolerance tells nothing, nor does one that rounding far
            // from the origin leaves no length; a NaN ends it too)
            let far = self.curve.point(a).distance(self.curve.point(b));
            if far.is_nan() || far <= 2.0 * self.tol {
                return Ok(None);
            }
            let (lo, hi) = (a.min(b), a.max(b));
            let Some(bx) = curve_box(self.curve, lo, hi).and_then(|x| x.expanded(self.tol)) else {
                return Ok(None);
            };
            if let Some(about) = about(s, uv, bx, budget, stop)?
                && self.holds(s, &about, [lo, hi], how) == Some(true)
            {
                return Ok(Some(long.abs()));
            }
            long *= 0.5;
        }
    }

    /// The parameters over `about` of the known place.
    fn place_in(&self, s: &Surface, about: Extent2d) -> Option<Point2> {
        let mut at = about.mid();
        for _ in 0..STEPS {
            let jet: SurfaceJet<Vec3, 1> = s.jet(at, [Approach::Above; 2]);
            let (p, a, b) = (jet.get(0, 0)?, jet.get(1, 0)?, jet.get(0, 1)?);
            let d = self.place - Point3::ORIGIN - p;
            let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
            let det = aa * bb - ab * ab;
            let (x, y) = (d.dot(a), d.dot(b));
            let step = Point2::new(
                at.x + (x * bb - y * ab) / det,
                at.y + (y * aa - x * ab) / det,
            );
            if !(step.x.is_finite() && step.y.is_finite()) {
                return None;
            }
            at = about.clamp_point(step);
        }
        (s.point(at).distance(self.place) <= 2.0 * self.tol).then_some(at)
    }

    /// Whether the proof holds over `about`, one box in the pieces a cut parts it in, and
    /// `[lo, hi]`; `None` where it cannot be read.
    fn holds(
        &self,
        s: &Surface,
        about: &[Extent2d],
        [lo, hi]: [f64; 2],
        how: Meets,
    ) -> Option<bool> {
        let at = about.iter().find_map(|&d| self.place_in(s, d))?;
        let mut all: Option<(Vec3<Ivl>, Vec3<Ivl>)> = None;
        for &d in about {
            let (u, v) = partials(s, d)?;
            all = Some(all.map_or((u, v), |(a, b)| (hull(a, u), hull(b, v))));
        }
        let (su, sv) = all?;
        let normal = su.cross(sv);
        let [along] = self.curve.enclose_jet_over(lo, hi).d;
        if how == Meets::Across {
            return Some(clear_of_zero(normal.dot(along)));
        }
        let n = s.normal(at, [Approach::Above; 2])?.as_vec();
        let up = Vec3::new(Ivl::from(n.x), Ivl::from(n.y), Ivl::from(n.z));
        let rise = normal.dot(up);
        if !clear_of_zero(rise) {
            return Some(false);
        }
        let mag = |v: Vec3<Ivl>| norm3_upper([v.x.mag(), v.y.mag(), v.z.mag()]);
        // the surface's slope over the plane, then how far it and the curve part over the strip
        let slope = mag(normal.cross(up)) / rise.mig();
        let apart = (hi - lo) * (along.dot(up).mag() + mag(along) * slope);
        Some(apart <= self.tol)
    }
}

/// The one box of parameters off which the surface over `uv` stays clear of `bx`, in the pieces a
/// periodic surface's cut parts it in; `None` where the cells left make more than one, or none, or
/// the work allowed does not find them.
fn about(
    s: &Surface,
    uv: Extent2d,
    bx: Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Extent2d>>, BodyqError> {
    let fine = bx.max_length();
    let mut open = vec![(uv, 0_u32)];
    let mut left: Vec<Extent2d> = Vec::new();
    let mut read = 0;
    while let Some((r, depth)) = open.pop() {
        stop.check()?;
        budget.charge(1)?;
        read += 1;
        if read > CELLS || left.len() > LEFT {
            return Ok(None);
        }
        let Some(b) = s.box_over(r) else {
            return Ok(None);
        };
        if b.are_disjoint(&bx, 0.0) {
            continue;
        }
        if b.max_length() <= fine || depth >= 100 {
            left.push(r);
            continue;
        }
        let (lo, hi, m) = (r.min(), r.max(), r.mid());
        let halves = if depth.is_multiple_of(2) {
            [[lo.x, lo.y, m.x, hi.y], [m.x, lo.y, hi.x, hi.y]]
        } else {
            [[lo.x, lo.y, hi.x, m.y], [lo.x, m.y, hi.x, hi.y]]
        };
        for [a, b, c, d] in halves {
            let Some(h) = Extent2d::from_bounds(a, b, c, d) else {
                return Ok(None);
            };
            open.push((h, depth + 1));
        }
    }
    Ok(cover(&left, s.domain()))
}

/// The one box of parameters over all `cells`, in the pieces a periodic direction's cut parts it
/// in: every cell lies in a piece as it stands (none is moved by a period, which would round it),
/// and the pieces on both sides of a cut reach it. `None` where the cells leave a gap that is no
/// cut, or there are none.
fn cover(cells: &[Extent2d], domain: UvDomain) -> Option<Vec<Extent2d>> {
    let x = runs(cells.iter().map(|c| [c.x_min(), c.x_max()]), domain.u)?;
    let y = runs(cells.iter().map(|c| [c.y_min(), c.y_max()]), domain.v)?;
    let out: Vec<Extent2d> = x
        .iter()
        .flat_map(|x| {
            y.iter()
                .map(|y| Extent2d::from_bounds(x[0], y[0], x[1], y[1]))
        })
        .collect::<Option<_>>()?;
    let held = |c: &Extent2d| out.iter().any(|d| c.is_contained_by(d, 0.0));
    cells.iter().all(held).then_some(out)
}

/// The hull of `spans` where they run on from one to the next; or, in a direction stored as
/// periodic, the two hulls of those that do so only across a cut, wherever the face has it: their
/// outer ends are a period apart, no less and no more, and the high one is made to hold the place
/// where the low one starts a period on. `None` for any other gap.
fn runs(spans: impl Iterator<Item = [f64; 2]>, domain: ParamDomain) -> Option<Vec<[f64; 2]>> {
    let mut spans: Vec<[f64; 2]> = spans.collect();
    spans.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut out: Vec<[f64; 2]> = Vec::new();
    for [lo, hi] in spans {
        match out.last_mut() {
            Some(run) if lo <= run[1] => run[1] = run[1].max(hi),
            _ => out.push([lo, hi]),
        }
    }
    match (&out[..], domain) {
        ([_], _) => Some(out),
        (&[low, high], ParamDomain::Periodic { period, .. }) => {
            // (the place is enclosed, and a gap a rounding may leave on either side of it is
            // within the high piece, so it is proved)
            let place = low[0] + period;
            ((high[1] - place).abs() <= 1e-9 * period).then(|| {
                let from = high[0].min(place.next_down());
                vec![low, [from, high[1].max(place.next_up())]]
            })
        }
        _ => None,
    }
}

fn hull(a: Vec3<Ivl>, b: Vec3<Ivl>) -> Vec3<Ivl> {
    Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z))
}

fn clear_of_zero(x: Ivl) -> bool {
    x.is_finite() && x.mig() > 0.0
}

/// The partials of `s` over every point of `r`, enclosed.
fn partials(s: &Surface, r: Extent2d) -> Option<(Vec3<Ivl>, Vec3<Ivl>)> {
    if let Surface::Procedural(p) = s {
        let j = p.defining_jet_over(r).or_else(|| s.swept_jet_over(r))?;
        return Some((j.su, j.sv));
    }
    s.jet1_over(r).map(|j| (j.su, j.sv))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Line;
    use scx_num::extent1d::Extent1d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The quadratic through the control points `xy`, a knot at each whole number, extruded over
    /// `z` from -100 to 100.
    fn wall(xy: &[[f64; 2]]) -> Surface {
        let spans = u32::try_from(xy.len() - 2).unwrap();
        let mut knots = vec![0.0; 2];
        knots.extend((0..=spans).map(f64::from));
        knots.extend([f64::from(spans); 2]);
        let points = xy
            .iter()
            .flat_map(|&[x, y]| [[x, y, -100.0], [x, y, 100.0]])
            .collect();
        let (u, v) = (
            KnotVector::new(2, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        );
        let net = Net::new(xy.len(), 2, points).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// How far along x from `x` the proof holds at the tolerance 1, of 1000 asked.
    fn clear(s: &Surface, x: f64, how: Meets) -> Option<f64> {
        let place = Point3::new(x, 0.0, 0.0);
        let line = Curve::Line(Line::new(place, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let strip = Strip {
            curve: &line,
            from: 0.0,
            place,
            most: 1000.0,
            tol: 1.0,
        };
        let n = s.domain();
        let end = |d: ParamDomain| match d {
            ParamDomain::Bounded(e) => [e.min(), e.max()],
            _ => [-1e4, 1e4],
        };
        let (u, v) = (end(n.u), end(n.v));
        let uv = Extent2d::from_bounds(u[0], v[0], u[1], v[1]).unwrap();
        strip
            .clear_over(s, uv, how, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    }

    /// One smooth open surface whose first leg meets the line at its start and whose return runs
    /// by the start at `y = 0.003 x + y0` and meets the line further in, at `-y0 / 0.003`: a place
    /// of its own, however near the start it passes. The proof must end before it, or not hold.
    #[test]
    fn a_return_that_passes_near_the_end_is_not_the_end() {
        let back = |y0: f64| [-4000.0, -2000.0, 0.0, 2000.0, 4000.0].map(|x| [x, 0.003 * x + y0]);
        let across = [[0.0, -0.1], [0.0, 2000.0], [0.0, 4000.0], [-4000.0, 4000.0]];
        let along = [
            [0.0, 0.0],
            [2000.0, 0.0],
            [4000.0, 0.0],
            [4000.0, 4000.0],
            [-4000.0, 4000.0],
        ];
        for (how, first) in [(Meets::Across, &across[..]), (Meets::Along, &along[..])] {
            // alone, the first leg is clear all the way
            let alone = [first, &[[-8000.0, 4000.0], [-8000.0, 8000.0]]].concat();
            assert_eq!(clear(&wall(&alone), 0.0, how), Some(1000.0));
            let far = clear(&wall(&[first, &back(-1.5)].concat()), 0.0, how).unwrap();
            assert!(far > 0.0 && far < 500.0, "{far}");
            // within the tolerance of the start, no strip tells it from the start
            assert_eq!(clear(&wall(&[first, &back(-0.9)].concat()), 0.0, how), None);
        }
    }

    /// Two cells on the two sides of a cut make one box that holds both as they stand, though
    /// either, moved by the period, would round: to a shorter one, or to nothing. In a direction
    /// not stored as periodic, or short of the cut or past it, they are two places. The place where
    /// the low one starts a period on is inside the high piece, so nothing is left out between.
    #[test]
    fn cells_across_a_cut_are_held_as_they_stand() {
        let tau = core::f64::consts::TAU;
        let bounded = |hi: f64| ParamDomain::Bounded(Extent1d::new(-hi, hi).unwrap());
        for (period, low, high) in [
            (tau, [0.0, tau / 64.0], [tau - tau / 64.0, tau]),
            (1.0, [0.0, 1e-17], [0.984_375, 1.0]),
            (1.0, [0.0, 0.015_625], [0.984_375, 1.0]),
            // a face whose own cut is a period lower
            (1.0, [-1.0, -0.984_375], [-1e-17, 0.0]),
            // the high one starts a rounding past the cut
            (1.0, [0.0, 1e-17], [1.0 + 2e-10, 1.0 + 3e-10]),
        ] {
            let closed = ParamDomain::periodic(period, 0.0).unwrap();
            for swapped in [false, true] {
                let cell = |[lo, hi]: [f64; 2]| {
                    let (a, b) = (Point2::new(lo, 0.0), Point2::new(hi, 1.0));
                    let turn = |p: Point2| if swapped { Point2::new(p.y, p.x) } else { p };
                    Extent2d::from_corners(turn(a), turn(b)).unwrap()
                };
                let over = |d: ParamDomain| {
                    if swapped {
                        UvDomain::new(bounded(1.0), d)
                    } else {
                        UvDomain::new(d, bounded(1.0))
                    }
                };
                let cells = [cell(high), cell(low)];
                let pieces = cover(&cells, over(closed)).unwrap();
                assert_eq!(pieces.len(), 2);
                for c in &cells {
                    assert!(pieces.iter().any(|d| c.is_contained_by(d, 0.0)), "{c:?}");
                }
                let next = low[0] + period;
                let over_next = |d: &Extent2d| {
                    let along = if swapped {
                        d.y_interval()
                    } else {
                        d.x_interval()
                    };
                    along.min() < next && next < along.max()
                };
                assert!(pieces.iter().any(over_next), "{pieces:?}");
                assert_eq!(cover(&cells, over(bounded(period))), None);
                // (past it: with the low one [0, 1 / 64] and the period 1, from 1.125 to 1.140625)
                for [from, to] in [[-0.02, -0.01], [0.125, 0.140_625]] {
                    let off = [cell([next + from, next + to]), cell(low)];
                    assert_eq!(cover(&off, over(closed)), None);
                }
            }
        }
    }

    /// Far from the origin, where a coordinate's rounding is above the tolerance, the halving
    /// ends all the same.
    #[test]
    fn a_strip_that_rounds_to_nothing_ends_the_halving() {
        let x = 1e18;
        let s = wall(&[[x, -100.0], [x, 0.0], [x, 100.0]]);
        assert_eq!(clear(&s, x + 4096.0, Meets::Across), None);
    }
}
