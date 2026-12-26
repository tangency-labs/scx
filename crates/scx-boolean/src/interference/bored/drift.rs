// Written for solidcorex. Apache-2.0.
//! How far a body's rounded copy lies from the body moved exactly.
//!
//! A translation is applied to what a record stores: an origin or a control point, each rounded where it stands. That
//! may be far from the body, as the origin of a small plane face 2^34 off along the plane, so neither the body's box nor
//! its size bounds the rounding. The copy is compared with the body record by record instead.
//!
//! - A plane, a quadric, a torus or a line whose directions and sizes the copy keeps to the bit is moved by exactly the
//!   difference of the two origins, all of it, however far a face or an edge runs from there.
//! - A circle or an ellipse is laid out anew: each of its points is off by no more than the centre is, and each half
//!   axis with it.
//! - A point of a NURBS surface or curve inside its knots is a mean of its control points, with one set of positive
//!   weights for both where knots and weights are kept, so it is off by no more than the most any of them is. The
//!   points are read as stored and, with weights, as the quotients of the stored numerators too.
//! - The loops of a face along the end of its net are enclosed a rounding past that end, where the end's pieces run on
//!   and the means take in a little of a negative share ([`past`]): the bound is doubled, and there is none further out.
//! - Faces keep their uv loops, so the same parts of the surfaces bound the copy.

use scx_brep::{Brep, EdgeShape, Face, Use};
use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;

/// The most any point of a face, an edge or a vertex of `copy` lies from that of `body` moved exactly by `by`, rounded
/// up; `None` where that is not bounded: a record of another shape, an open conic or a procedural surface, or a net
/// read past its knots.
pub(super) fn drift(body: &Brep, copy: &Brep, by: Vec3) -> Option<f64> {
    let same = body.faces().len() == copy.faces().len() && body.edges().len() == copy.edges().len();
    if !same || body.vertices().count() != copy.vertices().count() {
        return None;
    }
    let by = Push(by);
    let mut most = 0.0_f64;
    for f in body.faces() {
        let g = copy.face(f.id())?;
        let loops = f.uses().map(Use::geom).eq(g.uses().map(Use::geom));
        if !loops {
            return None;
        }
        most = most.max(by.surface(f, g.surface())?);
    }
    for e in body.edges() {
        most = most.max(match (e.shape(), copy.edge(e.id())?.shape()) {
            (EdgeShape::Collapsed, EdgeShape::Collapsed) => 0.0,
            (
                EdgeShape::Curve { curve, interval },
                EdgeShape::Curve {
                    curve: to,
                    interval: over,
                },
            ) if interval == over => by.curve(curve, to, *interval)?,
            _ => return None,
        });
    }
    for v in body.vertices() {
        most = most.max(by.off(v.point(), copy.vertex(v.id())?.point()));
    }
    most.is_finite().then_some(most)
}

fn exact(v: Vec3) -> Vec3<Ivl> {
    v.map(Ivl::from)
}

/// The length of `v`, rounded up: infinite where it is not a number, which `f64::max` would pass over.
fn length(v: Vec3<Ivl>) -> f64 {
    let most = v.norm().hi;
    if most.is_nan() { f64::INFINITY } else { most }
}

/// The exact move a copy is compared with.
#[derive(Clone, Copy)]
struct Push(Vec3);

impl Push {
    /// How far `q` lies from `p` moved, rounded up.
    fn off(self, p: Point3, q: Point3) -> f64 {
        length(exact(q.to_vec()) - exact(p.to_vec()) - exact(self.0))
    }

    /// [`Push::off`] of the origins of two frames of the same directions to the bit.
    fn frames(self, f: &Frame, g: &Frame) -> Option<f64> {
        (f.x() == g.x() && f.z() == g.z()).then(|| self.off(f.origin(), g.origin()))
    }

    fn surface(self, f: Face<'_>, to: &Surface) -> Option<f64> {
        match (f.surface(), to) {
            (Surface::Plane(s), Surface::Plane(t)) => self.frames(s.frame(), t.frame()),
            (Surface::Cylinder(s), Surface::Cylinder(t))
                if s.radius() == t.radius() && s.sense() == t.sense() =>
            {
                self.frames(s.frame(), t.frame())
            }
            (Surface::Cone(s), Surface::Cone(t))
                if s.radius() == t.radius()
                    && s.half_angle() == t.half_angle()
                    && s.sense() == t.sense() =>
            {
                self.frames(s.frame(), t.frame())
            }
            (Surface::Sphere(s), Surface::Sphere(t))
                if s.radius() == t.radius() && s.sense() == t.sense() =>
            {
                self.frames(s.frame(), t.frame())
            }
            (Surface::Torus(s), Surface::Torus(t))
                if s.major() == t.major() && s.minor() == t.minor() && s.sense() == t.sense() =>
            {
                self.frames(s.frame(), t.frame())
            }
            (Surface::Nurbs(s), Surface::Nurbs(t)) => {
                let over = f.uv_uncut()?;
                // (a piece of a wider net may be read by that one's formula)
                let own = self.net(s, t, over)?;
                Some(own.max(self.net(s.formula(), t.formula(), over)?))
            }
            _ => None,
        }
    }

    fn net(self, s: &NurbsSurface<3>, t: &NurbsSurface<3>, over: Extent2d) -> Option<f64> {
        let axes = [ParamAxis::U, ParamAxis::V];
        let kept = axes.iter().all(|&a| {
            s.knot_vector(a) == t.knot_vector(a) && s.param_domain(a) == t.param_domain(a)
        });
        if !kept {
            return None;
        }
        let most = self.points(
            [s.points().points(), t.points().points()],
            [s.weights(), t.weights()].map(|w| w.map(Net::points)),
            [s.weighted_points(), t.weighted_points()].map(|p| p.map(Net::points)),
        )?;
        let share = |a, over| match s.param_domain(a) {
            ParamDomain::Periodic { .. } => Some(0.0),
            _ => past(s.knot_vector(a), over),
        };
        let u = share(ParamAxis::U, over.x_interval())?;
        let v = share(ParamAxis::V, over.y_interval())?;
        let weights = s.weights().map(Net::points);
        let (u, v) = (Ivl::from(u), Ivl::from(v));
        doubled(most, (u + v + u * v).hi, weights)
    }

    fn curve(self, c: &Curve, d: &Curve, over: Extent1d) -> Option<f64> {
        match (c, d) {
            (Curve::Line(c), Curve::Line(d)) if c.direction() == d.direction() => {
                Some(self.off(c.origin(), d.origin()))
            }
            (Curve::Circle(c), Curve::Circle(d)) if c.sense() == d.sense() => {
                let (r, s) = (c.radius().mm(), d.radius().mm());
                Some(self.conic((c.frame(), [r; 2]), (d.frame(), [s; 2])))
            }
            (Curve::Ellipse(c), Curve::Ellipse(d)) if c.sense() == d.sense() => {
                let of = |e: &scx_curve::Ellipse| [e.semi_x().mm(), e.semi_y().mm()];
                Some(self.conic((c.frame(), of(c)), (d.frame(), of(d))))
            }
            (Curve::Nurbs(c), Curve::Nurbs(d)) => {
                doubled(self.bent(c, d)?, past(c.knot_vector(), over)?, c.weights())
            }
            _ => None,
        }
    }

    /// Of the points `o + a cos x + b sin y`: the centre's move and that of each half axis.
    fn conic(self, (f, [a, b]): (&Frame, [f64; 2]), (g, [c, d]): (&Frame, [f64; 2])) -> f64 {
        let turned = |x: Vec3, r: f64, y: Vec3, s: f64| {
            Ivl::from(length(exact(y) * Ivl::from(s) - exact(x) * Ivl::from(r)))
        };
        let along = turned(f.x().as_vec(), a, g.x().as_vec(), c);
        let across = turned(f.y().as_vec(), b, g.y().as_vec(), d);
        (Ivl::from(self.off(f.origin(), g.origin())) + along + across).hi
    }

    fn bent(self, c: &NurbsCurve<3>, d: &NurbsCurve<3>) -> Option<f64> {
        if c.knot_vector() != d.knot_vector() {
            return None;
        }
        self.points(
            [c.points(), d.points()],
            [c.weights(), d.weights()],
            [c.weighted_points(), d.weighted_points()],
        )
    }

    /// The most a control point moves otherwise than by the push.
    fn points(
        self,
        [p, q]: [&[[f64; 3]]; 2],
        weights: [Option<&[f64]>; 2],
        numerators: [Option<&[[f64; 3]]>; 2],
    ) -> Option<f64> {
        if p.len() != q.len() || weights[0] != weights[1] {
            return None;
        }
        let each = p.iter().zip(q);
        let mut most = each
            .map(|(&p, &q)| self.off(Point3::from(p), Point3::from(q)))
            .fold(0.0, f64::max);
        if let Some(w) = weights[0] {
            let [Some(p), Some(q)] = numerators else {
                return None;
            };
            if p.len() != w.len() || q.len() != w.len() {
                return None;
            }
            for ((&p, &q), &w) in p.iter().zip(q).zip(w) {
                let of = |h: [f64; 3]| exact(Point3::from(h).to_vec()).map(|x| x / Ivl::from(w));
                most = most.max(length(of(q) - of(p) - exact(self.0)));
            }
        }
        Some(most)
    }
}

/// How far the shares of the control points in a point of `over` may pass one in all, their signs left out: 0 inside the
/// knots' domain. A step `d` past an end whose span is `h` long takes each of the `p` rounds of the recurrence outside
/// its mean by at most `d / h`, so the shares come to at most `(1 + 2 d / h)^p`. What that is past one is summed by
/// itself and rounded up: next to one a small step would round away, and it is 0 only for a box proved inside.
fn past(k: &KnotVector, over: Extent1d) -> Option<f64> {
    let d = k.domain();
    if d.min() <= over.min() && over.max() <= d.max() {
        return Some(0.0);
    }
    let less = |a: f64, b: f64| Ivl::from(a) - Ivl::from(b);
    let step = less(d.min(), over.min())
        .hi
        .max(less(over.max(), d.max()).hi);
    let inner = |t: &&f64| **t > d.min() && **t < d.max();
    let first = k
        .knots()
        .iter()
        .find(inner)
        .copied()
        .unwrap_or_else(|| d.max());
    let last = k
        .knots()
        .iter()
        .rfind(inner)
        .copied()
        .unwrap_or_else(|| d.min());
    let span = less(first, d.min()).lo.min(less(d.max(), last).lo);
    if span <= 0.0 {
        return None;
    }
    let each = Ivl::from(2.0) * Ivl::from(step) / Ivl::from(span);
    let all = (0..k.degree()).fold(Ivl::from(0.0), |e, _| e + each + e * each);
    all.hi.is_finite().then_some(all.hi)
}

/// The bound `most` on the control points for a point whose shares pass one in all by `share`: itself for none. With
/// `r` the largest weight over the least, the sum of the weighted shares is at most `1 + share r / (1 - share r / 2)` of
/// their signed sum: less than twice it while `share r` is an eighth or less, and past that nothing is said.
fn doubled(most: f64, share: f64, weights: Option<&[f64]>) -> Option<f64> {
    if share == 0.0 {
        return Some(most);
    }
    let (low, high) = weights
        .unwrap_or(&[1.0])
        .iter()
        .fold((f64::INFINITY, 0.0_f64), |(l, h), &w| (l.min(w), h.max(w)));
    let ratio = Ivl::from(high) / Ivl::from(low);
    ((Ivl::from(share) * ratio).hi <= 0.125).then_some(2.0 * most)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_brep::{Document, UseGeom};
    use scx_curve::{Curve2, Line2};
    use scx_num::math::Affine;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_surface::Plane;
    use scx_testkit::bodies::made::{block, cylinder};

    fn copied(body: &Brep, by: Vec3) -> Brep {
        let doc = Document::default();
        let mut d = body.edit();
        d.transform(&Affine::translation(by), &doc).unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// A block of 5 beside the origin whose top plane is stored from an origin `h` off along the plane, its loop less
    /// that: the same block, but the copy's top moves by the rounding of a number of size `h`.
    #[test]
    fn a_face_stored_from_far_off_is_moved_by_the_rounding_there() {
        let doc = Document::default();
        let (z, x) = (Vec3::new(4.0, 3.0, 0.0), Vec3::new(3.0, -4.0, 0.0));
        let at = Frame::new(Point3::new(-4.0, -3.0, 0.0), z, x).unwrap();
        let body = block(&at, [Length::from_mm(5.0); 3], &doc).unwrap().body;
        let n = at.z().as_vec();
        let top = |b: &Brep| -> Option<(scx_brep::FaceId, Plane)> {
            let high = |f: Face<'_>| match f.surface() {
                Surface::Plane(p) => {
                    let up = p.frame().z().as_vec().dot(n);
                    let o = (p.frame().origin() - at.origin()).dot(n);
                    (up.abs() > 0.9 && o > 2.0).then_some((f.id(), *p))
                }
                _ => None,
            };
            b.faces().find_map(high)
        };
        let push = n * -0.29;
        assert!(drift(&body, &copied(&body, push), push).unwrap() < 1e-14);
        // 2^30 and 2^34
        for (h, least) in [(1_073_741_824.0, 9.5e-9), (17_179_869_184.0, 1.5e-7)] {
            let (id, plane) = top(&body).unwrap();
            let f = plane.frame();
            let along = f.x().as_vec();
            let far = Frame::new(f.origin() + along * h, f.z().as_vec(), along).unwrap();
            let mut d = body.edit();
            let face = d.face_mut(id).unwrap();
            face.surface = Surface::Plane(Plane::new(far));
            for u in face.loops.iter_mut().flat_map(|l| &mut l.uses) {
                let UseGeom::Pcurve { curve, .. } = &mut u.geom else {
                    panic!("a block has no pole")
                };
                let Curve2::Line(l) = &*curve else {
                    panic!("a block's loops are lines")
                };
                let o = l.origin() - Vec2::new(h, 0.0);
                *curve = Curve2::Line(Line2::new(Point2::new(o.x, o.y), l.direction()).unwrap());
            }
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let copy = copied(&body, push);
            let o = |b: &Brep| match b.face(id).unwrap().surface() {
                Surface::Plane(p) => p.frame().origin(),
                _ => panic!("a plane"),
            };
            let off = (o(&copy) - o(&body) - push).dot(n).abs();
            let most = drift(&body, &copy, push).unwrap();
            assert!(off >= least, "{h}: {off}");
            assert!(off <= most && most < 1e-5, "{h}: {off} {most}");
        }
    }

    /// A round pin as nets with weights, far from the origin: every point moves with its rounded control points, and no
    /// further off than they do. A copy moved another way is off by the difference.
    #[test]
    fn a_weighted_net_is_off_by_its_control_points() {
        let doc = Document::default();
        let at = Frame::new(
            Point3::new(3e6, -7e6, 1e6),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::X,
        )
        .unwrap();
        let pin = cylinder(&at, Length::from_mm(4.9), Length::from_mm(20.0), &doc).unwrap();
        let body = scx_bodyq::nurbs_twin(&pin.body, &[]).unwrap().body;
        let push = Vec3::new(0.1, 0.017, -0.003);
        let copy = copied(&body, push);
        let most = drift(&body, &copy, push).unwrap();
        assert!(most > 0.0 && most < 1e-7, "{most}");
        let wall = |b: &Brep| {
            let net = |f: Face<'_>| match f.surface() {
                Surface::Nurbs(n) if n.is_rational() => Some(n.as_ref().clone()),
                _ => None,
            };
            b.faces().find_map(net).unwrap()
        };
        let (s, t) = (wall(&body), wall(&copy));
        for (p, q) in s.points().points().iter().zip(t.points().points()) {
            let off = (Point3::from(*q) - Point3::from(*p) - push).length();
            assert!(off <= most, "{off} over {most}");
        }
        // (a loop's enclosure may pass the net's end by a rounding, and the bound is doubled then)
        let other = drift(&body, &copy, push + Vec3::X * 0.5).unwrap();
        assert!(other > 0.5 - 1e-7 && other < 1.0 + 1e-6, "{other}");
    }

    /// A block of nets whose loops run along the nets' ends, square to the axes and turned: bounded by a rounding.
    #[test]
    fn a_net_trimmed_along_its_ends_is_bounded_in_any_frame() {
        let doc = Document::default();
        let turned = |o, z, x| Frame::new(o, z, x).unwrap();
        for at in [
            Frame::WORLD,
            turned(Point3::new(13.0, -7.0, 21.0), Vec3::X, Vec3::Y),
            turned(
                Point3::new(-40.0, 25.0, 8.0),
                Vec3::new(1.0, 2.0, 3.0),
                Vec3::new(3.0, 0.0, -1.0),
            ),
            turned(
                Point3::new(250.0, 130.0, -90.0),
                Vec3::new(-0.3, 0.8, 0.45),
                Vec3::new(0.9, 0.2, 0.1),
            ),
        ] {
            let body = block(&at, [40.0, 40.0, 10.0].map(Length::from_mm), &doc).unwrap();
            let body = scx_bodyq::nurbs_twin(&body.body, &[]).unwrap().body;
            let push = at.x().as_vec() * 0.15;
            let most = drift(&body, &copied(&body, push), push);
            assert!(most.is_some_and(|m| m < 1e-12), "{at:?}: {most:?}");
        }
    }

    /// Two pieces, `[0, 1]` and `[1, 3]`, of degree 2: a step past either end by the span there, and a hair past.
    #[test]
    fn a_step_past_the_knots_is_measured_by_the_span_at_that_end() {
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 3.0, 3.0, 3.0]).unwrap();
        let of = |a, b| past(&k, Extent1d::new(a, b).unwrap()).unwrap();
        assert!(of(0.0, 3.0) == 0.0 && of(0.5, 2.0) == 0.0);
        assert!((of(0.0, 3.25) - 1.25).abs() < 1e-12 && (of(-0.25, 3.0) - 1.25).abs() < 1e-12);
        let hair = of(-1e-9, 3.0);
        assert_eq!(doubled(1.0, 0.0, Some(&[1.0, 0.1])), Some(1.0));
        assert_eq!(doubled(1.0, hair, Some(&[1.0, 0.1])), Some(2.0));
        assert_eq!(doubled(1.0, 1.25, None), None);
    }

    /// A line from `x = 2^30` to 0 with weights 1 and nearly `2^56`, read `2^-56` past its first end: there the negative
    /// share of the far point all but takes up the near one's, and the rounding of the near point, `2^-23`, comes out as
    /// `2^-7`. Nothing is bounded, for the line or a sheet of it; without weights it is bounded.
    #[test]
    fn a_hair_past_the_end_of_a_steeply_weighted_net_has_no_bound() {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        // 2^-56, 2^30, 2^-23 and (1 - 2^-16) 2^56
        let (hair, far) = (f64::EPSILON / 16.0, 1_073_741_824.0);
        let lost = f64::EPSILON * 536_870_912.0;
        let heavy = (1.0 - 1.0 / 65_536.0) / hair;
        let by = Vec3::X * (0.125 + lost);
        let ends = [[far, 0.0, 0.0], [0.0; 3]];
        let moved = ends.map(|[x, y, z]| [x + by.x, y, z]);
        assert_eq!((moved[0][0] - far, moved[1][0]), (0.125, by.x));
        let actual = lost * (1.0 + hair) / (1.0 / 65_536.0 + hair);
        assert!((actual - 0.007_812_5).abs() < 1e-9, "{actual}");

        let over = Extent1d::new(-hair, 1.0).unwrap();
        assert!(past(&knots(), over).unwrap() >= 2.0 * hair);
        let line = |p: [[f64; 3]; 2], w: Option<Vec<f64>>| {
            Curve::Nurbs(std::sync::Arc::new(
                NurbsCurve::new(knots(), p.to_vec(), w).unwrap(),
            ))
        };
        let push = Push(by);
        let weights = || Some(vec![1.0, heavy]);
        let plain = push.curve(&line(ends, None), &line(moved, None), over);
        assert!(plain.is_some_and(|m| m >= lost && m < 1e-5));
        let inside = Extent1d::new(0.0, 1.0).unwrap();
        let steep = |over| push.curve(&line(ends, weights()), &line(moved, weights()), over);
        assert!(steep(inside).is_some_and(|m| m >= lost && m < 1e-5));
        assert_eq!(steep(over), None);

        let sheet = |p: [[f64; 3]; 2], w: Option<[f64; 2]>| {
            let up = p.map(|[x, y, _]| [x, y, 1.0]);
            let points = Net::new(2, 2, vec![p[0], up[0], p[1], up[1]]).unwrap();
            let w = w.map(|[a, b]| Net::new(2, 2, vec![a, a, b, b]).unwrap());
            NurbsSurface::new(knots(), knots(), points, w).unwrap()
        };
        let past_u = Extent2d::from_bounds(-hair, 0.0, 1.0, 1.0).unwrap();
        let of = |w| push.net(&sheet(ends, w), &sheet(moved, w), past_u);
        assert_eq!(of(Some([1.0, heavy])), None);
        assert!(of(None).is_some_and(|m| m >= lost && m < 1e-5));
    }

    /// A copy whose wall has another radius bounds nothing.
    #[test]
    fn a_copy_of_another_size_has_no_bound() {
        let doc = Document::default();
        let of = |r| {
            cylinder(
                &Frame::WORLD,
                Length::from_mm(r),
                Length::from_mm(20.0),
                &doc,
            )
        };
        let (a, b) = (of(4.9).unwrap().body, of(4.8).unwrap().body);
        assert_eq!(drift(&a, &b, Vec3::X), None);
    }
}
