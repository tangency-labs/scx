// Written for solidcorex. Apache-2.0.
//! The plane `S(u, v) = O + u X + v Y` of a frame.
//!
//! Its uv is STEP's (research 64 §2). A plane carries no sense: the image of a plane's frame
//! under a mirror is again a right-handed placement of the image (`X`, `Y` and their cross
//! product), so the mirror needs nothing more.

use crate::common::check_lengths;
use crate::error::SurfaceError;
use crate::to_nurbs::{Dir, Reach, build};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::invert::{self, Closest, Inversion, Periods};
use scx_num::jet::SurfaceJet;

/// A plane: the frame's origin and its x and y axes. The normal is the frame's z.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plane {
    frame: Frame,
}

impl Plane {
    /// The plane through `frame`'s origin spanned by its x and y axes. Every frame makes one.
    #[must_use]
    pub const fn new(frame: Frame) -> Self {
        Self { frame }
    }

    /// The frame.
    #[must_use]
    pub const fn frame(&self) -> &Frame {
        &self.frame
    }

    /// `S(u, v)`.
    #[must_use]
    pub fn point(&self, uv: Point2) -> Point3 {
        self.frame.origin() + *self.frame.x() * uv.x + *self.frame.y() * uv.y
    }

    /// `S(u, v)` in any ring (63 §3.2, 01 C10). `near` is unused: the plane has no breaks.
    #[must_use]
    pub fn eval<T: Ring>(&self, u: T, v: T, near: Point2) -> Point3<T> {
        let _ = near;
        let (o, x, y) = (self.frame.origin(), *self.frame.x(), *self.frame.y());
        let l = T::lift;
        Point3::new(
            l(o.x) + u * l(x.x) + v * l(y.x),
            l(o.y) + u * l(x.y) + v * l(y.y),
            l(o.z) + u * l(x.z) + v * l(y.z),
        )
    }

    /// The point at each of `uv`, into `out`: `out[i]` is `point(uv[i])`, bit for bit (a NaN
    /// is a NaN; Rust leaves its sign and payload open).
    ///
    /// # Panics
    ///
    /// If `uv` and `out` differ in length.
    pub fn eval_many(&self, uv: &[Point2], out: &mut [Point3]) {
        check_lengths(uv, out);
        for (o, &p) in out.iter_mut().zip(uv) {
            *o = self.point(p);
        }
    }

    /// The partials up to total order `D`. `side` changes nothing: the plane is smooth.
    #[must_use]
    pub fn jet<const D: usize>(&self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        let _ = side;
        let p = self.point(uv).to_vec();
        SurfaceJet::from_fn(|i, j| match (i, j) {
            (0, 0) => p,
            (1, 0) => *self.frame.x(),
            (0, 1) => *self.frame.y(),
            _ => Vec3::default(),
        })
    }

    /// The unit normal `S_u x S_v`, the frame's z.
    #[must_use]
    pub fn normal(&self, uv: Point2) -> UnitVec3 {
        let _ = uv;
        self.frame.z()
    }

    /// Whether the patch `net` over its own knots is proved to lie within `zone` of the plane, from
    /// the numbers it is evaluated from. A net without weights lies in the hull of its control
    /// points. A rational one is `sum B N / sum B w` of its stored products `N`, which are rounded,
    /// so it need not lie in that hull: at a weight of `2^-1064` the products keep ten bits (row
    /// `PF9014`). With every `w` positive its height is the average of the `(N - w o) . n / w`, so it
    /// is within `zone` where each `|(N - w o) . n|` is within `w zone`. Both sides are enclosed, so
    /// products too small to tell are declined. Ends at the first point that is not so near.
    ///
    /// It says nothing of a face that runs on past the knots: [`Plane::holds_over`] does.
    #[must_use]
    pub fn holds(&self, net: &NurbsSurface<3>, zone: Length) -> bool {
        // Room for the rounding of the normal's length.
        const SLACK: f64 = 1.0 + 8.0 * f64::EPSILON;
        let (o, z) = (self.frame.origin(), *self.frame.z());
        let along = |p: f64, o: f64, n: f64| (Ivl::from(p) - Ivl::from(o)) * Ivl::from(n);
        let near = |p: &[f64; 3]| {
            let height = along(p[0], o.x, z.x) + along(p[1], o.y, z.y) + along(p[2], o.z, z.z);
            height.mag() * SLACK <= zone.mm()
        };
        // the same of a stored product `h` of weight `w`, both sides times `w`
        let stored = |h: &[f64; 3], w: f64| {
            let w = Ivl::from(w);
            let along = |h: f64, o: f64, n: f64| (Ivl::from(h) - Ivl::from(o) * w) * Ivl::from(n);
            let height = along(h[0], o.x, z.x) + along(h[1], o.y, z.y) + along(h[2], o.z, z.z);
            // a height not enclosed is NaN or infinite, and fails
            w.lo > 0.0
                && (Ivl::from(height.mag()) * Ivl::from(SLACK)).hi <= (w * Ivl::from(zone.mm())).lo
        };
        match (net.weighted_points(), net.weights()) {
            (Some(h), Some(w)) => {
                let (h, w) = (h.points(), w.points());
                h.len() == w.len() && h.iter().zip(w).all(|(h, &w)| stored(h, w))
            }
            (None, None) => net.points().points().iter().all(near),
            _ => false,
        }
    }

    /// The domain: no end in either direction.
    #[must_use]
    pub const fn domain(&self) -> UvDomain {
        UvDomain::new(ParamDomain::Unbounded, ParamDomain::Unbounded)
    }

    /// What each direction of an image may span ([`crate::to_nurbs::admit`]): any
    /// finite extent.
    pub(crate) const REACHES: [Reach; 2] = [Reach::Any, Reach::Any];

    /// The exact rational image over `over`, in the same uv (63 §4.2, §4.8; D4, D13): the
    /// NURBS surface at `uv` is `point(uv)` within the rounding of its control data. Polynomial of degree 1 in each direction, its four corners `point` at the extent's.
    ///
    /// # Errors
    ///
    /// `Refused`: [`SurfaceError::EmptyExtent`] for an extent that is a single value along a
    /// direction, and [`SurfaceError::OutsideDomain`] for one that leaves the domain.
    /// [`SurfaceError::Nurbs`] only on overflow, for sizes near the largest double.
    pub fn to_nurbs(&self, over: &Extent2d) -> Result<NurbsSurface<3>, SurfaceError> {
        self.image_about(over, 0.0)
    }

    /// [`Plane::to_nurbs`]: a plane has no arc to run on.
    pub(crate) fn image_about(
        &self,
        over: &Extent2d,
        apart: f64,
    ) -> Result<NurbsSurface<3>, SurfaceError> {
        let [ru, rv] = Self::REACHES;
        let u = Dir::new(ParamAxis::U, over.x_interval(), ru, apart)?;
        let v = Dir::new(ParamAxis::V, over.y_interval(), rv, apart)?;
        build(u, v, false, |(a, _), (b, _)| self.point(Point2::new(a, b)))
    }

    /// STEP's `(u, v)` at `uv`: the same.
    #[must_use]
    pub const fn to_step(&self, uv: Point2) -> Point2 {
        uv
    }

    /// `uv` at STEP's `(u, v)`: the same.
    #[must_use]
    pub const fn from_step(&self, step: Point2) -> Point2 {
        step
    }
}

impl Plane {
    /// Enclosures of the `u` and `v` [`Plane::closest`] gives for every point within `widen`
    /// of `b` on each coordinate, its rounding included ([`invert::dot_over`]).
    #[must_use]
    pub fn foot_over(&self, b: &Extent3d, widen: f64) -> [Ivl; 2] {
        let o = self.frame.origin();
        [
            invert::dot_over(b, widen, o, *self.frame.x()),
            invert::dot_over(b, widen, o, *self.frame.y()),
        ]
    }

    /// The nearest point to `p`: its projection, `uv = ((p - O).x, (p - O).y)`.
    #[must_use]
    pub fn closest(&self, p: Point3) -> Closest {
        let d = p - self.frame.origin();
        let uv = Point2::new(d.dot(*self.frame.x()), d.dot(*self.frame.y()));
        Closest::One(invert::foot(p, uv, self.point(uv)))
    }

    /// The nearest point to `p`, inside `domain` or not (`None`: every `uv`).
    #[must_use]
    pub fn invert(&self, p: Point3, domain: Option<&Extent2d>) -> Inversion<Point2> {
        invert::invert(self.closest(p), Periods::NONE, domain, |uv| {
            invert::foot(p, uv, self.point(uv))
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// A biquadratic patch over 10 by 10 in `plane`, the middle control point of weight `w`
    /// and its height above the plane at column `i`, row `j` (0 to 2) `height(i, j)`.
    fn patch(plane: &Plane, w: f64, height: impl Fn(f64, f64) -> f64) -> NurbsSurface<3> {
        let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let at = |i: f64, j: f64| {
            let q = plane.point(Point2::new(5.0 * i, 5.0 * j)) + *plane.frame().z() * height(i, j);
            [q.x, q.y, q.z]
        };
        let k = [0.0, 1.0, 2.0];
        let points = k.iter().flat_map(|&i| k.map(|j| at(i, j))).collect();
        let mut weights = vec![1.0; 9];
        weights[4] = w;
        NurbsSurface::new(
            knots(),
            knots(),
            Net::new(3, 3, points).unwrap(),
            Some(Net::new(3, 3, weights).unwrap()),
        )
        .unwrap()
    }

    /// A patch is held when its whole net is within the zone, rational or not, and not when it
    /// is tilted, bowed, or off by a little more: an inner control point alone is enough.
    #[test]
    fn a_plane_holds_the_patches_whose_whole_net_is_in_its_zone() {
        let zone = Length::from_mm(1e-5);
        let oblique = Frame::new(
            Point3::new(30.0, -20.0, 7.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, 0.0, -1.0),
        )
        .unwrap();
        for frame in [Frame::WORLD, oblique] {
            let plane = Plane::new(frame);
            let held = |w, h: &dyn Fn(f64, f64) -> f64| plane.holds(&patch(&plane, w, h), zone);
            for w in [1.0, 0.25, 3.0] {
                assert!(held(w, &|_, _| 0.0));
                assert!(held(w, &|_, _| 0.9e-5));
                assert!(!held(w, &|_, _| -1.1e-5));
                assert!(!held(w, &|i, _| 1e-5 * i), "tilted about its near side");
                let inner = |i: f64, j: f64| if i == 1.0 && j == 1.0 { 1.1e-5 } else { 0.0 };
                assert!(!held(w, &inner), "bowed, its whole rim in the plane");
            }
        }
    }

    /// Row `PF9014`: a patch whose points are all in the plane `z = 1 + 2^-10`, its middle one of half
    /// the weight. At a weight of `2^-1064` the products of the rim are exact and the middle's is
    /// rounded to `z = 1`, so the patch sags by up to a ninth of `2^-10` inside its rim. At a weight
    /// in the normal range every product is exact.
    #[test]
    fn a_plane_holds_no_patch_whose_products_leave_it() {
        let z = 1.0 + scx_num::fmath::powi(2.0, -10);
        let plane = Plane::new(Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap());
        let holds = |w: f64| {
            let flat = patch(&plane, 1.0, |_, _| 0.0);
            let mut weights = vec![w; 9];
            weights[4] = 0.5 * w;
            let line = |axis| flat.knot_vector(axis).clone();
            let net = NurbsSurface::new(
                line(ParamAxis::U),
                line(ParamAxis::V),
                flat.points().clone(),
                Some(Net::new(3, 3, weights).unwrap()),
            )
            .unwrap();
            plane.holds(&net, Length::from_mm(1e-5))
        };
        assert!(holds(1.0) && holds(0.7));
        assert!(!holds(f64::from_bits(1 << 10)));
    }
}
