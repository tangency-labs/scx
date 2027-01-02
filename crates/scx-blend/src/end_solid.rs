// Written for solidcorex. Apache-2.0.
//! What lies past a straight edge's end on a curved face (row `PF12133`), for the ball that rests on
//! a far edge ([`crate::on_edge`]: **At rest**).
//!
//! A plane end cuts the ball's sweep, and so does a hollow one that bounds one solid there ([`PastEnd::cuts`]). Another
//! curved surface carried on past its face may cross the sweep
//! again, so it cuts nothing; what the sweep meets is read against it instead. A cylinder, a sphere
//! and one nappe of a cone each bound a convex solid, and the end's point is on it. The strip ends
//! where it leaves that solid (a rounded end), or where it comes to it (an end hollowed out):
//!
//! | end | the sweep need go no farther than | a box is past the end where |
//! |---|---|---|
//! | rounded | the solid's tangent plane at the end, which has the whole solid behind it | a tangent plane of the solid has the box on its far side |
//! | hollow | the farthest first crossing of the section's corners, as the solid is convex; where one misses it, or may, the farthest of the vertices of their forms | the box's corners are all in the solid |
//!
//! Neither answer is an estimate; a box neither line tells is not past the end. Any other surface (a
//! torus, a net that is none of these over its face) tells nothing: the sweep runs on as far as the
//! body does and nothing is past it.
//!
//! **Read across the axis, bounded outward.** A cylinder and a cone are read by a place's part across the axis,
//! formed first as a cross product, and the solid's own radius at its height: the frame may stand so far along
//! the axis that the squares of the whole distance would leave nothing of that part. Every figure is an interval,
//! a reach its upper end, and an answer that its rounding leaves open is the longer reach or "not past".
//!
//! **One nappe.** A line may cross the other nappe of a cone, which is no part of the solid. A corner whose
//! crossing is not shown to be at a positive radius counts as a miss. The vertex of the line's form, its squared
//! distance from the axis less the squared radius, bounds the corners and all between them whatever they hit: a
//! crossing never comes after it, and it changes evenly over the section. On a cone it need not be the place
//! nearest the axis.

use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

/// A convex solid a surface bounds.
#[derive(Clone, Copy, Debug)]
enum Solid {
    /// Behind the plane at a point, by its unit normal.
    Half(Point3, Vec3),
    Ball(Point3, f64),
    /// About the axis through a point along a direction: its radius there, and what that gains with each unit along
    /// it, nothing for a cylinder. A cone's is the nappe where the radius is positive.
    Turned(Point3, Vec3, [f64; 2]),
}

/// A place or a direction as its [`Solid`] reads it: its part square to the axis (all of it for a ball, the
/// height over the plane for a half space), and the solid's radius there, or how that changes.
#[derive(Clone, Copy)]
struct Read {
    across: [Ivl; 3],
    radius: Ivl,
}

/// An edge's end on a face that does not cut the sweep.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PastEnd {
    solid: Solid,
    /// The end's point, and the unit direction out of the edge there.
    at: Point3,
    out: Vec3,
    /// Whether the strip is in the solid, a rounded end; else the end is hollow.
    within: bool,
}

impl PastEnd {
    /// The end at `at` of an edge that leaves it along unit `out`, on a face with the surface `by`, the body in
    /// `front` of it or behind. `None` for a surface that bounds no such solid, or an edge along it.
    pub(crate) fn new(by: &Surface, front: bool, at: Point3, out: Vec3) -> Option<Self> {
        // the side the body is on is the same all over the face: read at a point that is no pole, as the end's
        // own may be one
        let uv = match by {
            Surface::Cone(c) => Point2::new(0.0, c.slope().signum()),
            // a sphere's middle: its poles are `v` 0 and 1
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Sphere(_) => Point2::new(0.0, 0.5),
            _ => return None,
        };
        let j = by.jet::<1>(uv, [Approach::Above, Approach::Above]);
        let away = *j.get(1, 0)?.cross(j.get(0, 1)?).normalized()?;
        let normal = if front { -away } else { away };
        let read = Point3::ORIGIN + j.get(0, 0)?;
        let solid = match by {
            Surface::Plane(_) => Solid::Half(at, normal),
            Surface::Sphere(s) => Solid::Ball(s.frame().origin(), s.radius().mm()),
            Surface::Cylinder(c) => Solid::Turned(
                c.frame().origin(),
                c.frame().z().into(),
                [c.radius().mm(), 0.0],
            ),
            Surface::Cone(c) => {
                let radius = [c.radius().mm(), c.slope_along_z()];
                Solid::Turned(c.frame().origin(), c.frame().z().into(), radius)
            }
            _ => return None,
        };
        // the edge's way out and the face's material tell the same side
        let rising = |x: Point3, v: Vec3| {
            let up = dot(solid.normal(x), solid.along(v).across) - solid.along(v).radius;
            (up.lo > 0.0 || up.hi < 0.0).then_some(up.lo > 0.0)
        };
        let within = rising(at, out)?;
        (rising(read, normal)? == within).then_some(Self {
            solid,
            at,
            out,
            within,
        })
    }

    /// How far past the end the end's surface may cross the lines along the edge through `corners` and
    /// any point between them, places in the section at the end; `None` where it has no such bound.
    /// With it, whether every line through `corners` is shown to come to the solid: then so does every line between them.
    pub(crate) fn crossed(&self, corners: &[Point3]) -> Option<(f64, bool)> {
        let way = self.solid.along(self.out);
        let (mut far, mut vertex, mut misses) = (0.0_f64, 0.0_f64, false);
        for x in corners {
            if self.within {
                let n = self.solid.normal(self.at);
                let up = self.solid.over(n, *x) / (dot(n, way.across) - way.radius);
                far = far.max(-up.lo);
            } else {
                let (first, middle) = self.solid.first(*x, way)?;
                vertex = vertex.max(middle);
                misses |= first.is_none();
                far = far.max(first.unwrap_or(0.0));
            }
        }
        // a line between one that hits and one that misses may come to the solid later than either
        let far = if misses { vertex } else { far };
        far.is_finite().then_some((far, !misses))
    }

    /// Whether the edge comes to the solid from outside, a hollow end.
    pub(crate) const fn is_hollow(&self) -> bool {
        !self.within
    }

    /// Whether the end is hollow and its whole surface bounds no more than its solid over the hull of
    /// `places`: a cone's other nappe is clear of them.
    pub(crate) fn cuts(&self, places: &[Point3]) -> bool {
        !self.within
            && match self.solid {
                Solid::Half(..) => false,
                Solid::Ball(..) => true,
                Solid::Turned(..) => places
                    .iter()
                    .all(|x| self.solid.place(*x).radius.is_positive()),
            }
    }

    /// Whether the end is the side of a round post square to the edge: a cylinder or a cone the edge comes to from
    /// outside, its axis square to it. Every line along the edge is then nearest the axis on one plane square to
    /// the edge, the one that holds the axis.
    pub(crate) fn is_post(&self) -> bool {
        match self.solid {
            Solid::Turned(_, a, _) => !self.within && a.dot(self.out).abs() <= 1e-9 * a.length(),
            _ => false,
        }
    }

    /// Whether all of `b` is past the end's surface.
    pub(crate) fn has_past(&self, b: &Extent3d) -> bool {
        let corners = b.corners();
        if !self.within {
            return corners.iter().all(|x| self.solid.holds(*x));
        }
        [b.evaluate(0.5, 0.5, 0.5), self.at].into_iter().any(|y| {
            let n = self.solid.normal(y);
            corners.iter().all(|x| self.solid.over(n, *x).lo >= 0.0)
        })
    }
}

fn dot(a: [Ivl; 3], b: [Ivl; 3]) -> Ivl {
    let ([a0, a1, a2], [b0, b1, b2]) = (a, b);
    a0 * b0 + a1 * b1 + a2 * b2
}

fn length(a: [Ivl; 3]) -> Ivl {
    let [x, y, z] = a.map(Ivl::square);
    (x + y + z).sqrt()
}

fn exact(v: Vec3) -> [Ivl; 3] {
    [v.x, v.y, v.z].map(Ivl::from)
}

impl Solid {
    /// The place `x`.
    fn place(&self, x: Point3) -> Read {
        let from = |o: Point3| {
            [
                Ivl::difference(x.x, o.x),
                Ivl::difference(x.y, o.y),
                Ivl::difference(x.z, o.z),
            ]
        };
        match *self {
            Self::Half(p, _) => self.read(from(p), 0.0),
            Self::Ball(o, r) | Self::Turned(o, _, [r, _]) => self.read(from(o), r),
        }
    }

    /// The direction `v`.
    fn along(&self, v: Vec3) -> Read {
        self.read(exact(v), 0.0)
    }

    /// `d` from the solid's own point, where its radius is `r`.
    fn read(&self, d: [Ivl; 3], r: f64) -> Read {
        let (across, radius) = match *self {
            Self::Half(_, n) => {
                let none = Ivl::from(0.0);
                ([dot(d, exact(n)), none, none], none)
            }
            Self::Ball(..) => (d, Ivl::from(r)),
            Self::Turned(_, a, [_, gain]) => {
                let a = exact(a);
                let ([d0, d1, d2], [a0, a1, a2], long) = (d, a, length(a));
                let turned = [d1 * a2 - d2 * a1, d2 * a0 - d0 * a2, d0 * a1 - d1 * a0];
                let radius = if gain == 0.0 {
                    Ivl::from(r)
                } else {
                    Ivl::from(r) + dot(d, a) / long * Ivl::from(gain)
                };
                (turned.map(|x| x / long), radius)
            }
        };
        Read { across, radius }
    }

    /// The unit direction across the axis of the tangent plane the solid is behind on the side of `y`; every number
    /// where `y` may be on the axis.
    fn normal(&self, y: Point3) -> [Ivl; 3] {
        if matches!(self, Self::Half(..)) {
            return [1.0, 0.0, 0.0].map(Ivl::from);
        }
        let across = self.place(y).across;
        let long = length(across);
        across.map(|x| x / long)
    }

    /// How far across the axis `x` is over the tangent plane of [`Self::normal`] `n`.
    fn over(&self, n: [Ivl; 3], x: Point3) -> Ivl {
        let x = self.place(x);
        dot(n, x.across) - x.radius
    }

    /// Whether `x` is in the solid; no where rounding leaves it open.
    fn holds(&self, x: Point3) -> bool {
        let Read { across, radius } = self.place(x);
        match self {
            Self::Half(..) => across[0].hi <= 0.0,
            _ => (length(across) - radius).hi <= 0.0,
        }
    }

    /// How far along the direction `way` from `x` the line comes to the solid first, at most, below nothing where `x`
    /// is in it or past it, `None` where it misses or may; and how far to the middle of its run in the solid, or to its
    /// vertex of the solid's own form along it, at most. `None` for a line that may stay in the solid without end.
    fn first(&self, x: Point3, way: Read) -> Option<(Option<f64>, f64)> {
        if matches!(self, Self::Half(..)) {
            return None;
        }
        let at = self.place(x);
        // the part across the axis against the radius, squared, `t` along the line: `square t^2 + 2 half t + rest`
        let square = dot(way.across, way.across) - way.radius.square();
        let half = dot(at.across, way.across) - at.radius * way.radius;
        let rest = dot(at.across, at.across) - at.radius.square();
        if !square.is_positive() {
            return None;
        }
        let zero = Ivl::from(0.0);
        let middle = ((zero - half) / square).hi;
        let inner = half.square() - square * rest;
        if !inner.is_positive() {
            return Some((None, middle));
        }
        let first = if half.hi < 0.0 {
            rest / (inner.sqrt() - half)
        } else {
            (zero - half - inner.sqrt()) / square
        };
        // on the nappe that is the solid
        let real = (at.radius + first * way.radius).is_positive();
        Some((real.then_some(first.hi), middle))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Sphere, Torus};

    fn at(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    fn boxed(lo: Point3, hi: Point3) -> Extent3d {
        Extent3d::hull([lo, hi]).unwrap()
    }

    /// Ends on a cylinder, a sphere and a cone, the edge along `z` up to the origin: how far each
    /// crosses the lines 3 beside the edge, by hand, and what is past it.
    #[test]
    fn what_is_past_a_rounded_and_a_hollow_end_is_told_by_the_surface() {
        let mm = Length::from_mm;
        let beside = [at(3.0, 0.0, 0.0), at(-3.0, 0.0, 0.0)];
        // the solid below the end, its top at the origin, then above it
        for (below, sign) in [(true, 1.0), (false, -1.0)] {
            let out = Vec3::Z;
            let o = at(0.0, 0.0, -10.0 * sign);
            let along_y = Frame::new(o, Vec3::Y, Vec3::X).unwrap();
            let rod: Surface = Cylinder::new(along_y, mm(10.0), Sense::Forward)
                .unwrap()
                .into();
            let ball: Surface = Sphere::new(along_y, mm(10.0), Sense::Forward)
                .unwrap()
                .into();
            // and with its pole at the end
            let up = Frame::new(o, Vec3::Z, Vec3::X).unwrap();
            let poled: Surface = Sphere::new(up, mm(10.0), Sense::Forward).unwrap().into();
            for s in [rod, ball, poled] {
                let end = PastEnd::new(&s, !below, Point3::ORIGIN, out).unwrap();
                assert_eq!(end.within, below);
                // a rounded end cuts nothing
                assert_eq!(end.cuts(&beside), !below);
                let reach = end.crossed(&beside).unwrap().0;
                let truth = if below { 0.0 } else { 10.0 - 91.0_f64.sqrt() };
                assert!((reach - truth).abs() < 1e-12, "{reach} {truth}");
                // 2 beside the edge the surface is 10 - sqrt(96) = 0.202 from the end's level
                let over = boxed(at(1.0, -0.1, 0.21), at(2.0, 0.1, 1.0));
                assert!(end.has_past(&over));
                let under = boxed(at(1.0, -0.1, -0.3), at(2.0, 0.1, 1.0));
                assert!(!end.has_past(&under));
            }
        }
        // a cone about y whose side leans 45 degrees: the edge comes to it at (0, 0, 0), 5 from the axis
        let frame = Frame::new(at(0.0, 0.0, 5.0), Vec3::Y, Vec3::X).unwrap();
        let cone: Surface = Cone::new(frame, mm(5.0), core::f64::consts::FRAC_PI_4, Sense::Forward)
            .unwrap()
            .into();
        let end = PastEnd::new(&cone, true, Point3::ORIGIN, Vec3::Z).unwrap();
        assert!(!end.within && end.is_post());
        // its apex is 5 down the axis: a place beyond is beside the other nappe
        assert!(end.cuts(&[at(0.0, -4.9, 0.0), at(3.0, 9.0, 4.0)]));
        assert!(!end.cuts(&[at(0.0, -4.9, 0.0), at(0.0, -5.1, 0.0)]));
        // 2 down the axis the cone is 3 wide, 2 farther from the end
        let reach = end.crossed(&[at(0.0, -2.0, 0.0)]).unwrap().0;
        assert!((reach - 2.0).abs() < 1e-12, "{reach}");
        assert!(!end.has_past(&boxed(at(-0.1, -2.1, 1.9), at(0.1, -1.9, 3.0))));
        assert!(end.has_past(&boxed(at(-0.1, -2.1, 2.2), at(0.1, -1.9, 3.0))));
        // a post 2 wide at the end misses the line 3 beside it: read on to the post's middle
        let post = Frame::new(at(0.0, 0.0, 1.0), Vec3::Y, Vec3::X).unwrap();
        let post: Surface = Cylinder::new(post, mm(1.0), Sense::Forward).unwrap().into();
        let end = PastEnd::new(&post, true, Point3::ORIGIN, Vec3::Z).unwrap();
        let reach = end.crossed(&[Point3::ORIGIN, at(3.0, 0.0, 0.0)]).unwrap().0;
        assert!((reach - 1.0).abs() < 1e-12, "{reach}");
        // its side ends the edge; the line through the end hits it, the one beside it does not
        assert!(end.is_post());
        assert!(end.crossed(&[Point3::ORIGIN]).unwrap().1);
        assert!(!end.crossed(&[Point3::ORIGIN, at(3.0, 0.0, 0.0)]).unwrap().1);
        // the corners of a ball's part beyond an edge, its lowest place 7.5^(1/2) - 3.25 under the edge
        let low = 7.5_f64.sqrt() - 3.25;
        let corners = [(1.5, 0.0), (5.0, 0.0), (1.5, low), (5.0, low)].map(|(x, y)| at(x, y, 0.0));
        // a rod's crossing does not hang on where along the axis its frame stands
        for far in [
            0.0,
            17.0,
            134_217_728.0,
            2_147_483_648.0,
            35_184_372_088_832.0,
        ] {
            let frame = Frame::new(at(0.0, -far, 10.0), Vec3::Y, Vec3::X).unwrap();
            let rod: Surface = Cylinder::new(frame, mm(10.0), Sense::Forward)
                .unwrap()
                .into();
            let end = PastEnd::new(&rod, true, Point3::ORIGIN, Vec3::Z).unwrap();
            let (reach, truth) = (end.crossed(&corners).unwrap().0, 10.0 - 75.0_f64.sqrt());
            assert!(
                reach >= truth && reach < truth + 1e-9,
                "{far}: {reach} {truth}"
            );
        }
        // a cone so steep that the lower corners meet its other nappe, or, less steep, are beside it: no less than where
        // the nappe that is the end is first met at (3.25, -0.12), in the ball's part
        for (slope, level) in [(50.0_f64, 4.0_f64), (20.0, 7.6)] {
            let frame = Frame::new(at(0.0, 0.0, 10.0), Vec3::Y, Vec3::X).unwrap();
            let cone: Surface =
                Cone::new(frame, mm(10.0), scx_num::fmath::atan(slope), Sense::Forward)
                    .unwrap()
                    .into();
            let end = PastEnd::new(&cone, true, Point3::ORIGIN, Vec3::Z).unwrap();
            let (reach, truth) = (
                end.crossed(&corners).unwrap().0,
                10.0 - (level * level - 3.25 * 3.25).sqrt(),
            );
            assert!(
                reach >= truth && reach < 10.0 + 1e-9,
                "{slope}: {reach} {truth}"
            );
            // what stands in the other nappe is not past the end
            let other = boxed(at(-0.1, -0.4, 9.9), at(0.1, -0.39, 10.1));
            assert_eq!(end.has_past(&other), slope < 20.5);
        }
        // a torus bounds no convex solid, and the body on the wrong side is no end
        let ring: Surface = Torus::new(frame, mm(4.0), mm(1.0), Sense::Forward)
            .unwrap()
            .into();
        assert!(PastEnd::new(&ring, true, Point3::ORIGIN, Vec3::Z).is_none());
        assert!(PastEnd::new(&cone, false, Point3::ORIGIN, Vec3::Z).is_none());
    }
}
