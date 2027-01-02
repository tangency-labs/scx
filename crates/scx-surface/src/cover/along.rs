// Written for solidcorex. Apache-2.0.
//! [`Surface::continued_along`]: a surface run on over a region of another that it stands on,
//! proved from the two surfaces' own jets (row `PF6007`).
//!
//! [`Surface::covers_grown`] drops a grid of points, as the pin does, so its answer is sampled.
//! This is the proof for the pairs whose parameters differ by an affine map, as a face and its
//! surface run on by a round's end cap are (a plane, a net of one, one net continued). No
//! analytic form is read off either surface: what is compared is the two as they are.
//!
//! With `H` the other surface, `S` this one and `φ` the affine map from `H`'s parameters to
//! `S`'s, `D(p) = H(p) - S(φ(p))` over a box of centre `c` and half sides `r`:
//!
//! `|D(p)| <= |D(c)| + r_u |H_u - φ_u S_u - φ'_u S_v| + r_v |H_v - φ_v S_u - φ'_v S_v|`
//!
//! by the mean value theorem along the segment `c p` (both surfaces are continuous and smooth
//! between their knot lines, and the enclosures hold both sides' partials at one). The terms are
//! enclosed in outward interval arithmetic, `S` over an enclosure of the box's image. `φ` itself
//! need only be a good guess: the bound is of the `φ` used, whatever gave it.

use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::{Ivl, round_up};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::Growth;
use super::grow::{Carried, FEET_MARGIN};
use crate::Surface;
use crate::error::SurfaceError;
use crate::patch::Jet1;

/// The boxes one proof may take: a pair related by an affine map takes one per pair of spans.
const BOXES: u64 = 1 << 12;

/// The steps of the foot past the end of the domain: one is exact where the surface is affine,
/// and a pair that is not has no affine map to find.
const STEPS: usize = 4;

/// An affine map between two surfaces' parameters: `at` goes to `to`, and `u`, `v` are the
/// images of the unit steps.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Map {
    at: Point2,
    to: Point2,
    u: [f64; 2],
    v: [f64; 2],
}

impl Map {
    /// The image of the box `[u, v]`, enclosed.
    fn over(&self, [u, v]: [Ivl; 2]) -> [Ivl; 2] {
        let (du, dv) = (u - Ivl::from(self.at.x), v - Ivl::from(self.at.y));
        let of = |to: f64, a: f64, b: f64| Ivl::from(to) + Ivl::from(a) * du + Ivl::from(b) * dv;
        [
            of(self.to.x, self.u[0], self.v[0]),
            of(self.to.y, self.u[1], self.v[1]),
        ]
    }
}

/// What [`Surface::continued_along`] proved.
#[derive(Debug, Clone, PartialEq)]
pub struct ContinuedAlong {
    /// The surface over the domain the region's image needs, proved not to fold past its old
    /// domain ([`Surface::grown_over`]): the same parameters, itself where nothing grew.
    pub surface: Surface,
    /// A certified bound of the distance of every point of the region of the other surface from
    /// `surface`, mm.
    pub apart: f64,
}

impl Surface {
    /// This surface run on over the `region` of `other`, where every point of that region is
    /// proved to stand within `within` mm of it and the two have the same side out there (the
    /// [module](self)). `None` where that is not proved: apart, facing opposite ways, parameters
    /// that no affine map relates, past the [reach](Surface::reach), folding, or a direction
    /// that closes.
    ///
    /// # Errors
    ///
    /// Those of [`Surface::invert`], and [`SurfaceError::Exhausted`] and
    /// [`SurfaceError::Stopped`] of `budget` and `stop`.
    pub fn continued_along(
        &self,
        other: &Self,
        region: &Extent2d,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<ContinuedAlong>, SurfaceError> {
        self.continued_facing(other, region, Sense::Forward, within, budget, stop)
    }

    /// [`Surface::continued_along`] for an `other` that faces the way `facing` says: with
    /// [`Sense::Reversed`] the two are proved to have opposite sides out over the region, as the
    /// faces of two bodies have that bound one side of the material from surfaces turned against
    /// each other.
    ///
    /// # Errors
    ///
    /// As [`Surface::continued_along`].
    pub fn continued_facing(
        &self,
        other: &Self,
        region: &Extent2d,
        facing: Sense,
        within: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<ContinuedAlong>, SurfaceError> {
        let open = |s: &Self| match s {
            Self::Plane(_) => true,
            Self::Nurbs(_) => s.reach().is_some_and(|r| r.iter().all(|(_, grows)| *grows)),
            _ => false,
        };
        if !(open(self) && open(other)) {
            return Ok(None);
        }
        let Some(map) = self.map_from(other, region.evaluate(0.5, 0.5), budget, stop)? else {
            return Ok(None);
        };
        let [u, v] = map.over(sides(region));
        let Some(image) = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi) else {
            return Ok(None);
        };
        let carried = if let Some([(ru, _), (rv, _)]) = self.reach() {
            // a side of the image past the domain's is widened as the pin widens the feet's box, so
            // that one along the old end of the domain adds no span a rounding long; a side in the
            // domain asks for no more of it, as widened it could pass an end an earlier call put at
            // this very margin, by a rounding
            let wide = |f: Extent1d, domain: ParamDomain, reach| {
                let w = f.expanded_relative(FEET_MARGIN)?.intersect(reach)?;
                let ParamDomain::Bounded(d) = domain else {
                    return None;
                };
                let lo = if f.min() < d.min() { w.min() } else { f.min() };
                let hi = if f.max() > d.max() { w.max() } else { f.max() };
                (lo <= f.min() && f.max() <= hi)
                    .then(|| Extent1d::new(lo, hi))
                    .flatten()
            };
            let d = self.domain();
            let (Some(wu), Some(wv)) = (
                wide(image.x_interval(), d.u, ru),
                wide(image.y_interval(), d.v, rv),
            ) else {
                return Ok(None);
            };
            let Some(to) = Extent2d::from_bounds(wu.min(), wv.min(), wu.max(), wv.max()) else {
                return Ok(None);
            };
            match self.carried_over(to) {
                Ok(carried) => Some(carried),
                // a continuation the surface does not have
                Err(_) => return Ok(None),
            }
        } else {
            None
        };
        // perf: the distance first, the fold after: most surfaces apart are so at the first point
        // read, and the proof that the surface does not fold reads all of what it grew by. Only a
        // face that lies on a surface that folds costs more so, by its boxes, which are charged
        let on = carried.as_ref().map_or(self, |c| &c.surface);
        let Some(apart) = on.apart_along(other, region, &map, (within, facing), budget, stop)?
        else {
            return Ok(None);
        };
        let surface = match carried.map(Carried::proved) {
            None => self.clone(),
            Some(Ok(Growth::Over { surface, .. })) => surface,
            // folding
            Some(Ok(Growth::Folds { .. }) | Err(_)) => return Ok(None),
        };
        Ok(Some(ContinuedAlong { surface, apart }))
    }

    /// The affine map that takes `other`'s parameters about `at` to this surface's, from the
    /// two's points and partials there: a guess the bound is then proved for.
    fn map_from(
        &self,
        other: &Self,
        at: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Map>, SurfaceError> {
        let side = [Approach::Above; 2];
        let h = other.jet::<1>(at, side);
        let (Some(hu), Some(hv)) = (h.get(1, 0), h.get(0, 1)) else {
            return Ok(None);
        };
        let p: Point3 = other.point(at);
        // the nearest point of the domain, then on past its end on the surface continued
        let mut to = self.invert(p, None, None, budget, stop)?.foot().at;
        for _ in 0..STEPS {
            let Some(d) = self.step(to, p - self.point(to)) else {
                return Ok(None);
            };
            to = Point2::new(to.x + d[0], to.y + d[1]);
        }
        let (Some(u), Some(v)) = (self.step(to, hu), self.step(to, hv)) else {
            return Ok(None);
        };
        Ok(Some(Map { at, to, u, v }))
    }

    /// The step in the parameters whose image by the partials at `uv` is nearest to `d`.
    fn step(&self, uv: Point2, d: Vec3) -> Option<[f64; 2]> {
        let j = self.jet::<1>(uv, [Approach::Above; 2]);
        let (a, b) = (j.get(1, 0)?, j.get(0, 1)?);
        let n = a.cross(b);
        let nn = n.dot(n);
        let got = [d.cross(b).dot(n) / nn, a.cross(d).dot(n) / nn];
        got.iter().all(|x| x.is_finite()).then_some(got)
    }

    /// A bound of `|other(p) - self(map(p))|` over `region`, where it is within `within` and the
    /// normals of the two are proved to point one way, or opposite ways where `facing` is
    /// reversed ([module](self)).
    fn apart_along(
        &self,
        other: &Self,
        region: &Extent2d,
        map: &Map,
        (within, facing): (f64, Sense),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, SurfaceError> {
        let mut own = Budget::new(BOXES);
        let mut most = 0.0_f64;
        let mut left = vec![*region];
        while let Some(b) = left.pop() {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            if own.charge(1).is_err() {
                return Ok(None);
            }
            let c = b.evaluate(0.5, 0.5);
            let point = [Ivl::from(c.x), Ivl::from(c.y)];
            let (Some(h0), Some(s0)) = (jet(other, point), jet(self, map.over(point))) else {
                return Ok(None);
            };
            let there = upper(h0.p - s0.p);
            // no smaller box says less of this point
            if there.is_nan() || there > within {
                return Ok(None);
            }
            let box_ = sides(&b);
            let bound = jet(other, box_)
                .zip(jet(self, map.over(box_)))
                .and_then(|(h, s)| {
                    let normals = h.su.cross(h.sv).dot(s.su.cross(s.sv));
                    let alike = match facing {
                        Sense::Forward => normals.lo > 0.0,
                        Sense::Reversed => normals.hi < 0.0,
                    };
                    let off = |d: Vec3<Ivl>, by: [f64; 2]| {
                        upper(d - s.su * Ivl::from(by[0]) - s.sv * Ivl::from(by[1]))
                    };
                    let half = |i: Ivl, m: f64| round_up((i.hi - m).max(m - i.lo));
                    let [u, v] = box_;
                    let along_u = round_up(half(u, c.x) * off(h.su, map.u));
                    let along_v = round_up(half(v, c.y) * off(h.sv, map.v));
                    let sum = round_up(round_up(there + along_u) + along_v);
                    (alike && sum <= within).then_some(sum)
                });
            if let Some(d) = bound {
                most = most.max(d);
                continue;
            }
            let (lo, hi) = (b.min(), b.max());
            if !(lo.x < c.x && c.x < hi.x && lo.y < c.y && c.y < hi.y) {
                return Ok(None);
            }
            for (x, y) in [
                ((lo.x, c.x), (lo.y, c.y)),
                ((c.x, hi.x), (lo.y, c.y)),
                ((lo.x, c.x), (c.y, hi.y)),
                ((c.x, hi.x), (c.y, hi.y)),
            ] {
                let Some(part) = Extent2d::from_bounds(x.0, y.0, x.1, y.1) else {
                    return Ok(None);
                };
                left.push(part);
            }
        }
        Ok(Some(most))
    }
}

/// The two sides of a box.
fn sides(b: &Extent2d) -> [Ivl; 2] {
    [
        Ivl::new(b.min().x, b.max().x),
        Ivl::new(b.min().y, b.max().y),
    ]
}

/// `s`'s point and partials over `uv`.
fn jet(s: &Surface, [u, v]: [Ivl; 2]) -> Option<Jet1> {
    s.jet1_over(Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)?)
}

/// An upper bound of the length of `d`.
fn upper(d: Vec3<Ivl>) -> f64 {
    d.norm().hi
}

#[cfg(test)]
mod tests;
