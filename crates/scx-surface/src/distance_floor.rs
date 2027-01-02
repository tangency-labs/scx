// Written for solidcorex. Apache-2.0.
//! A certified lower bound of the distance from a point to a surface (the pin's
//! `query::distance_bound::face_distance_lower_bound` and `surface_distance_lower_bound`).
//!
//! No point of the surface (over the uv box asked, for a NURBS or procedural surface) is
//! nearer to the point than the bound. Each surface kind in its own form:
//!
//! - **Analytic** (plane, cylinder, cone, sphere, torus), closed form over the whole
//!   surface, which holds any face on it: the plane's distance; for the surfaces about an
//!   axis, the point's distance from the surface's profile in the point's own half-plane
//!   through the axis (a surface of revolution's nearest point to a point lies in that
//!   half-plane), the profile read as whole lines or circles on both sides of the axis, a
//!   superset of the surface's own, so never more than its distance. The pin bounds these
//!   through their NURBS forms; the closed form is exact up to the rounding carried.
//! - **NURBS and procedural**: the convex hulls of the Bézier patches over the box ([`Hull`],
//!   certified, a procedural net's widened by its bound), split by de Casteljau, nearest
//!   bound first, until the nearest is at least the distance wanted, a point of the surface
//!   at the nearest piece's middle is nearer than that, or [`MAX_PATCHES`] pieces have been
//!   made; the least bound over the pieces left is certified whatever stopped the splitting
//!   (the pin's loop, `surface_distance_lower_bound`).
//!
//! Rounding: every step runs in outward-rounded intervals ([`Ivl`]); a sine or cosine is
//! widened by two ulps (both are correctly rounded to within one). No tolerance of its own:
//! the bound is what the arithmetic proves.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use scx_num::extent2d::Extent2d;
use scx_num::fmath::{cos, sin};
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};

use crate::hull::{BezierPatch, Hull};
use crate::plane::Plane;
use crate::surface::Surface;

/// The most Bézier pieces made for one bound (the pin's `distance_bound::MAX_PATCHES`).
const MAX_PATCHES: usize = 4096;

impl Surface {
    /// A certified lower bound of the distance from `p` to this surface (module docs): over
    /// `uv` for a NURBS or procedural surface (a face's uv box, which holds the face), over
    /// the whole surface for an analytic one. The splitting of a NURBS or procedural
    /// surface stops once the bound reaches `want`, so a bound below `want` is the best
    /// found, and one at or above it proves the surface at least `want` away.
    ///
    /// `None` where nothing is proved: a point not finite, a patch whose hull is not
    /// certified (a weight not provably positive, a value not finite), or a box past every
    /// patch.
    #[must_use]
    pub fn distance_floor(&self, p: Point3, uv: Option<&Extent2d>, want: f64) -> Option<f64> {
        if !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()) {
            return None;
        }
        let at = |o: Point3| {
            [(p.x, o.x), (p.y, o.y), (p.z, o.z)].map(|(a, b)| Ivl::from(a) - Ivl::from(b))
        };
        let floor = |x: Ivl| (x.is_finite()).then(|| x.mig());
        match self {
            Self::Plane(s) => {
                let f = s.frame();
                let v = at(f.origin());
                let n = f.z().as_vec();
                floor(dot(&v, n) / length(n))
            }
            Self::Sphere(s) => {
                let v = at(s.frame().origin());
                let r = Ivl::from(s.radius().mm());
                floor(norm(&v) - r)
            }
            Self::Cylinder(s) => {
                let f = s.frame();
                let (rho, _) = about_axis(&at(f.origin()), f.z().as_vec());
                floor(rho - Ivl::from(s.radius().mm()))
            }
            Self::Cone(s) => {
                // The profile in the point's half-plane: rho = r + h tan a, and its mirror
                // rho = -(r + h tan a) (the other side's line); the distance from each line
                // is |(rho -+ ... ) cos a -+ h sin a|.
                let f = s.frame();
                let (rho, h) = about_axis(&at(f.origin()), f.z().as_vec());
                let a = s.half_angle();
                let (c, sn) = (widened(cos(a)), widened(sin(a)));
                let r = Ivl::from(s.radius().mm());
                let near = (rho - r) * c - h * sn;
                let far = (rho + r) * c + h * sn;
                Some(floor(near)?.min(floor(far)?))
            }
            Self::Torus(s) => {
                // The profile circles about (R, 0) and (-R, 0) in the point's half-plane.
                let f = s.frame();
                let (rho, h) = about_axis(&at(f.origin()), f.z().as_vec());
                let (big, small) = (Ivl::from(s.major().mm()), Ivl::from(s.minor().mm()));
                let to = |c: Ivl| (c.square() + h.square()).sqrt() - small;
                Some(floor(to(rho - big))?.min(floor(to(rho + big))?))
            }
            Self::Nurbs(_) | Self::Procedural(_) => self.hull_floor(p, uv, want),
        }
    }

    /// [`Surface::distance_floor`] of a NURBS or procedural surface, by its hulls.
    fn hull_floor(&self, p: Point3, uv: Option<&Extent2d>, want: f64) -> Option<f64> {
        let patches = match uv {
            Some(b) => self
                .bezier_patches_over(b)?
                .into_iter()
                .map(|x| x.clipped(b).unwrap_or(x))
                .collect(),
            None => self.bezier_patches()?,
        };
        let mut heap = BinaryHeap::new();
        for x in patches {
            heap.push(Piece::new(x, p)?);
        }
        let mut made = heap.len();
        loop {
            let nearest = heap.pop()?;
            if nearest.lower >= want || made >= MAX_PATCHES {
                return Some(nearest.lower);
            }
            // A point of the surface over the piece nearer than `want`: no bound reaches it.
            if let Some(b) = nearest.patch.uv() {
                let mid = Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y));
                if self.point(mid).distance(p) < want {
                    return Some(nearest.lower);
                }
            }
            let (a, b) = nearest.patch.halves(true);
            for half in [a, b] {
                let (c, d) = half.halves(false);
                for q in [c, d] {
                    heap.push(Piece::new(q, p)?);
                    made += 1;
                }
            }
        }
    }
}

impl Plane {
    /// A certified lower bound of how deep `p` lies on one side of this plane: along its
    /// normal (the frame's z), or against it where `against` (the pin's
    /// `distance_bound::plane_side_distance_lower_bound`). 0 where no depth on that side is
    /// proved; `None` where the point or the bound is not finite.
    #[must_use]
    pub fn depth_floor(&self, p: Point3, against: bool) -> Option<f64> {
        let f = self.frame();
        let o = f.origin();
        let v = [(p.x, o.x), (p.y, o.y), (p.z, o.z)].map(|(a, b)| Ivl::from(a) - Ivl::from(b));
        let n = f.z().as_vec();
        let along = dot(&v, n);
        let len = length(n);
        if !(along.is_finite() && len.is_finite() && len.hi > 0.0) {
            return None;
        }
        let depth = if against { -along.hi } else { along.lo };
        let lo = (Ivl::from(depth.max(0.0)) / Ivl::from(len.hi)).lo;
        lo.is_finite().then_some(lo.max(0.0))
    }
}

/// One piece of a surface waiting to be split: its patch and its certified bound.
struct Piece {
    patch: BezierPatch,
    lower: f64,
}

impl Piece {
    fn new(patch: BezierPatch, p: Point3) -> Option<Self> {
        let lower = box_floor(&patch.hull()?, p)?;
        Some(Self { patch, lower })
    }
}

impl PartialEq for Piece {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Piece {}

impl PartialOrd for Piece {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Piece {
    /// The nearest bound first out of the (max-)heap.
    fn cmp(&self, other: &Self) -> Ordering {
        other.lower.total_cmp(&self.lower)
    }
}

/// A certified lower bound of the distance from `p` to the box of `hull`'s control points
/// (which holds the patch); `None` where it is not finite.
fn box_floor(hull: &Hull, p: Point3) -> Option<f64> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for q in hull.points() {
        for (k, c) in q.iter().enumerate() {
            let (l, h) = (lo.get_mut(k)?, hi.get_mut(k)?);
            *l = l.min(c.lo);
            *h = h.max(c.hi);
        }
    }
    let mut sum = Ivl::from(0.0);
    for (k, x) in [p.x, p.y, p.z].into_iter().enumerate() {
        let (l, h) = (*lo.get(k)?, *hi.get(k)?);
        let gap = if x < l {
            (Ivl::from(l) - Ivl::from(x)).lo.max(0.0)
        } else if x > h {
            (Ivl::from(x) - Ivl::from(h)).lo.max(0.0)
        } else {
            0.0
        };
        sum = sum + Ivl::from(gap).square();
    }
    let d = sum.sqrt();
    d.is_finite().then_some(d.lo.max(0.0))
}

/// `v . n` with `v` given by its coordinates as intervals.
fn dot(v: &[Ivl], n: Vec3) -> Ivl {
    v.iter()
        .zip([n.x, n.y, n.z])
        .fold(Ivl::from(0.0), |s, (&a, b)| s + a * Ivl::from(b))
}

/// The length of `n`, as an interval.
fn length(n: Vec3) -> Ivl {
    (Ivl::from(n.x).square() + Ivl::from(n.y).square() + Ivl::from(n.z).square()).sqrt()
}

/// The length of the vector of interval coordinates `v`.
fn norm(v: &[Ivl]) -> Ivl {
    v.iter().fold(Ivl::from(0.0), |s, &a| s + a.square()).sqrt()
}

/// The distance `rho` of the vector `v` from the axis along `z` and its height `h` along it
/// (`z` need not be of unit length: it is divided out).
fn about_axis(v: &[Ivl], z: Vec3) -> (Ivl, Ivl) {
    let len = length(z);
    let h = dot(v, z) / len;
    let whole = v.iter().fold(Ivl::from(0.0), |s, &a| s + a.square());
    let rho = (whole - h.square()).sqrt();
    (Ivl::new(rho.lo.max(0.0), rho.hi), h)
}

/// `x` widened by two ulps each way (a correctly rounded sine or cosine is within one).
fn widened(x: f64) -> Ivl {
    let once = Ivl::outward_ulp(x, x);
    Ivl::outward_ulp(once.lo, once.hi)
}

#[cfg(test)]
mod tests;
