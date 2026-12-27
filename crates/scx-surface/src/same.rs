// Written for solidcorex. Apache-2.0.
//! Whether two surface records stand for one point set: the analytic kinds compared by
//! their defining parameters, whatever frame each is written on; and how far apart two records
//! that are one surface on one uv lie ([`uv_twin_gap`]).

use core::cmp::Ordering;

use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};

use crate::{Definition, Surface, revolution_twin};

/// Whether `a` and `b` are the same point set within `res` wherever `over` reaches, read
/// from their parameters:
/// - planes: normals parallel (either way round) and `a`'s origin on `b`'s plane;
/// - cylinders: axes parallel, `a`'s origin on `b`'s axis line, equal radii;
/// - cones: one apex, one opening direction along the axis, equal half-angles;
/// - spheres: one centre, equal radii;
/// - tori: axes parallel, one centre, equal major and minor radii;
/// - procedural revolutions: axes on one line and one generator, wherever about the axis each
///   starts its turn and whichever way it runs ([`revolution_twin`]).
///
/// Lengths agree within the zone. Directions and half-angles are compared at the far end of
/// `over` (the extent the caller reads the two over: the faces' boxes): two axes through a
/// common anchor (`a`'s origin, apex or centre) at angle `theta` stand about
/// `theta L` apart at a distance `L` from it, so the bound on the angle is `zone / L` with
/// `L` the farthest of `over` from that anchor. Sense, the frames' x axes and the
/// parameterisation are not compared: a turned or flipped frame on the same kind and sizes is
/// the same surface. Any other pair, a NURBS or another procedural record included, is the same
/// only when the records are equal.
#[must_use]
pub fn same_surface(a: &Surface, b: &Surface, over: &Extent3d, res: Resolution) -> bool {
    if a == b {
        return true;
    }
    let tol = res.zone().mm();
    let near = |p: Point3, q: Point3| (q - p).length() <= tol;
    let one = |x: f64, y: f64| (x - y).abs() <= tol;
    // The drift at the far end of `over` of an angle about `anchor` within the zone.
    let turn = |anchor: Point3, sin: f64| sin * over.max_distance_to_point(anchor) <= tol;
    let parallel = |anchor: Point3, u: Vec3, v: Vec3| turn(anchor, u.cross(v).length());
    // `p`'s distance from the line through `o` along the unit `d`.
    let on_line = |o: Point3, d: Vec3, p: Point3| (p - o).cross(d).length() <= tol;
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let (f, g) = (p.frame(), q.frame());
            (f.origin() - g.origin()).dot(*g.z()).abs() <= tol
                && parallel(f.origin(), *f.z(), *g.z())
        }
        (Surface::Cylinder(p), Surface::Cylinder(q)) => {
            let (f, g) = (p.frame(), q.frame());
            one(p.radius().mm(), q.radius().mm())
                && on_line(g.origin(), *g.z(), f.origin())
                && parallel(f.origin(), *f.z(), *g.z())
        }
        (Surface::Cone(p), Surface::Cone(q)) => {
            // The nappe opens along the axis the way the radius grows.
            let opens = |c: &crate::Cone| *c.frame().z() * (c.sense().sign() * c.slope().signum());
            let (dp, dq) = (opens(p), opens(q));
            let apex = p.pole().point;
            near(apex, q.pole().point)
                && dp.dot(dq) > 0.0
                && parallel(apex, dp, dq)
                // A half-angle apart by `d` moves the wall by about `d L` at slant `L`.
                && turn(apex, (p.half_angle().abs() - q.half_angle().abs()).abs())
        }
        (Surface::Sphere(p), Surface::Sphere(q)) => {
            one(p.radius().mm(), q.radius().mm()) && near(p.frame().origin(), q.frame().origin())
        }
        (Surface::Torus(p), Surface::Torus(q)) => {
            let (f, g) = (p.frame(), q.frame());
            one(p.major().mm(), q.major().mm())
                && one(p.minor().mm(), q.minor().mm())
                && near(f.origin(), g.origin())
                && parallel(f.origin(), *f.z(), *g.z())
        }
        (Surface::Procedural(p), Surface::Procedural(q)) => {
            matches!((p.definition(), q.definition()), (Definition::Revolution(f), Definition::Revolution(g))
                if revolution_twin(f, g, tol).is_some())
        }
        _ => false,
    }
}

/// Whether `a` and `b` are one path sweep, each over a range of its own: the same generator
/// carried by the same motion, equal records once each is run on over the other's range by its
/// own definition ([`crate::extend`]'s). A wall and the same wall widened for a ball to roll on
/// are such a pair. No tolerance: the definitions are compared, not their nets.
#[must_use]
pub fn one_sweep(a: &Surface, b: &Surface) -> bool {
    let (Surface::Procedural(x), Surface::Procedural(y)) = (a, b) else {
        return false;
    };
    matches!((x.definition(), y.definition()), (Definition::Sweep(s), Definition::Sweep(t))
        if s.one_run(t))
}

/// How far apart `a` and `b` lie at one `(u, v)` where their records make them one surface on
/// one uv, in mm: 0 for equal records, and for two path sweeps whose sweeps with no placement
/// are equal (two copies of one sweep each moved by its own map: a body mirrored and then
/// mirrored back, row PF4180), 0 where the placements are equal and otherwise the most the
/// second placement takes a point from where the first puts it, over `over` (a box holding
/// `a`'s points there, asked for only then: [`placement_gap`]). `None` for any other pair
/// (records that may be one surface on two uv), and where the bound cannot be had.
///
/// The procedural records compared are definitions: two equal definitions are one surface
/// whatever their nets, each net within its own bound of it.
#[must_use]
pub fn uv_twin_gap(
    a: &Surface,
    b: &Surface,
    over: impl FnOnce() -> Option<Extent3d>,
) -> Option<f64> {
    if a == b {
        return Some(0.0);
    }
    let (Surface::Procedural(x), Surface::Procedural(y)) = (a, b) else {
        return None;
    };
    let (Definition::Sweep(sx), Definition::Sweep(sy)) = (x.definition(), y.definition()) else {
        return None;
    };
    let ((ux, px), (uy, py)) = (sx.unplaced()?, sy.unplaced()?);
    if ux != uy {
        return None;
    }
    if px == py {
        return Some(0.0);
    }
    placement_gap(&px, &py, &over()?)
}

/// An upper bound on `|q(g) - p(g)|` for every `g` that `p` takes into `over`: how far the
/// placement `q` puts a point of a sweep from where `p` puts it. With `p(g) = A g + s` and
/// `q(g) = B g + t`, the gap is `(B - A) g + (t - s)`, at most `|B - A|_F |g| + |t - s|`, and
/// `g = A^-1 (x - s)` for `x` in `over`. `Q`, the computed inverse of `A`, gives
/// `|A^-1| <= |Q|_F / (1 - |I - Q A|_F)` (a Neumann series), taken only where
/// `|I - Q A|_F <= 1/2`, so `|g| <= 2 |Q|_F |x - s|`, `|x - s|` at most its largest over
/// `over`'s corners (a distance is convex). Every sum is enclosed by interval arithmetic
/// rounded outward. `None` for a map the inverse refuses or a product too far from the
/// identity.
fn placement_gap(p: &Affine, q: &Affine, over: &Extent3d) -> Option<f64> {
    let iv = |v: Vec3| [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)];
    let cols = |m: &Affine| [iv(m.x_axis()), iv(m.y_axis()), iv(m.z_axis())];
    let (a, b, inv) = (cols(p), cols(q), cols(&p.inverse()?));
    let zero = Ivl::from(0.0);
    let sq = |x: Ivl| x * x;
    // |I - Q A|_F: column j of Q A is Q applied to A's column j, the sum of Q's columns
    // weighted by its entries.
    let mut residue = zero;
    for (j, aj) in a.iter().enumerate() {
        let mut col = [zero; 3];
        for (qk, &ak) in inv.iter().zip(aj) {
            for (c, &q) in col.iter_mut().zip(qk) {
                *c = *c + q * ak;
            }
        }
        for (i, &c) in col.iter().enumerate() {
            residue = residue + sq(Ivl::from(if i == j { 1.0 } else { 0.0 }) - c);
        }
    }
    // NaN fails it too.
    if !matches!(
        residue.sqrt().hi.partial_cmp(&0.5),
        Some(Ordering::Less | Ordering::Equal)
    ) {
        return None;
    }
    let frob = |m: &[[Ivl; 3]; 3]| m.iter().flatten().fold(zero, |s, &x| s + sq(x)).sqrt();
    let mut diff = [[zero; 3]; 3];
    for (d, (bj, aj)) in diff.iter_mut().zip(b.iter().zip(&a)) {
        for (x, (y, z)) in d.iter_mut().zip(bj.iter().zip(aj)) {
            *x = *y - *z;
        }
    }
    let (s, t) = (iv(p.translation_part()), iv(q.translation_part()));
    let len = |v: [Ivl; 3]| v.iter().fold(zero, |acc, &x| acc + sq(x)).sqrt();
    let (lo, hi) = (over.min(), over.max());
    let mut reach = zero;
    for c in 0..8 {
        let corner = [
            if c & 1 == 0 { lo.x } else { hi.x },
            if c & 2 == 0 { lo.y } else { hi.y },
            if c & 4 == 0 { lo.z } else { hi.z },
        ];
        let d = len([
            Ivl::from(corner[0]) - s[0],
            Ivl::from(corner[1]) - s[1],
            Ivl::from(corner[2]) - s[2],
        ]);
        reach = Ivl::new(reach.lo.max(d.lo), reach.hi.max(d.hi));
    }
    let g = Ivl::from(2.0) * frob(&inv) * reach;
    let gap = frob(&diff) * g + len([t[0] - s[0], t[1] - s[1], t[2] - s[2]]);
    gap.hi.is_finite().then_some(gap.hi)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::Curve;
    use scx_num::extent1d::Extent1d;
    use scx_num::vector2d::Point2;
    use scx_nurbs::{KnotVector, NurbsCurve};

    use crate::{Procedural, Revolution};

    use super::*;
    use crate::{Cone, Cylinder, Plane, Sphere, Torus};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;

    fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(
            Point3::new(o[0], o[1], o[2]),
            Vec3::new(z[0], z[1], z[2]),
            Vec3::new(x[0], x[1], x[2]),
        )
        .expect("frame")
    }

    const RES: Resolution = Resolution::DEFAULT;

    /// The cube of side 20 about the origin: what the tests read the surfaces over.
    fn over() -> Extent3d {
        Extent3d::from_corners(
            Point3::new(-10.0, -10.0, -10.0),
            Point3::new(10.0, 10.0, 10.0),
        )
        .expect("box")
    }

    fn same_surface(a: &Surface, b: &Surface, res: Resolution) -> bool {
        super::same_surface(a, b, &over(), res)
    }
    const UP: [f64; 3] = [0.0, 0.0, 1.0];
    const DOWN: [f64; 3] = [0.0, 0.0, -1.0];
    const X: [f64; 3] = [1.0, 0.0, 0.0];
    const Y: [f64; 3] = [0.0, 1.0, 0.0];

    #[test]
    fn a_plane_on_a_flipped_frame_elsewhere_in_it_is_the_same() {
        let a = Surface::Plane(Plane::new(frame([0.0; 3], UP, X)));
        let b = Surface::Plane(Plane::new(frame([3.0, -2.0, 0.0], DOWN, Y)));
        let c = Surface::Plane(Plane::new(frame([0.0, 0.0, 1e-3], UP, X)));
        assert!(same_surface(&a, &b, RES));
        assert!(!same_surface(&a, &c, RES));
        // A tilt of 1e-6 drifts 1e-5 over 10 units: one surface over a small box, not over
        // the test cube, whose far corner is about 17 away.
        let t = Surface::Plane(Plane::new(frame([0.0; 3], [1e-6, 0.0, 1.0], X)));
        assert!(!same_surface(&a, &t, RES));
        let small =
            Extent3d::from_corners(Point3::new(-1.0, -1.0, 0.0), Point3::new(1.0, 1.0, 0.0))
                .expect("box");
        assert!(super::same_surface(&a, &t, &small, RES));
    }

    #[test]
    fn a_cylinder_turned_and_slid_along_its_axis_is_the_same() {
        let r = Length::from_mm(4.0);
        let a =
            Surface::Cylinder(Cylinder::new(frame([0.0; 3], UP, X), r, Sense::Forward).expect("a"));
        let b = Surface::Cylinder(
            Cylinder::new(frame([0.0, 0.0, 7.0], DOWN, Y), r, Sense::Reversed).expect("b"),
        );
        let c = Surface::Cylinder(
            Cylinder::new(
                frame([0.0; 3], UP, X),
                Length::from_mm(4.001),
                Sense::Forward,
            )
            .expect("c"),
        );
        assert!(same_surface(&a, &b, RES));
        assert!(!same_surface(&a, &c, RES));
    }

    #[test]
    fn a_cone_on_a_flipped_frame_with_its_angle_negated_is_the_same() {
        // Radius 2 at the origin opening upward at 30 degrees; the copy is written at
        // height 1 on a downward frame, so its signed angle is negative.
        let ha = core::f64::consts::FRAC_PI_6;
        let a = Surface::Cone(
            Cone::new(
                frame([0.0; 3], UP, X),
                Length::from_mm(2.0),
                ha,
                Sense::Forward,
            )
            .expect("a"),
        );
        let r1 = 2.0 + scx_num::fmath::tan(ha);
        let b = Surface::Cone(
            Cone::new(
                frame([0.0, 0.0, 1.0], DOWN, Y),
                Length::from_mm(r1),
                -ha,
                Sense::Forward,
            )
            .expect("b"),
        );
        // The other nappe of the same double cone is not the same surface.
        let c = Surface::Cone(
            Cone::new(
                frame([0.0; 3], UP, X),
                Length::from_mm(2.0),
                -ha,
                Sense::Forward,
            )
            .expect("c"),
        );
        assert!(same_surface(&a, &b, RES));
        assert!(!same_surface(&a, &c, RES));
    }

    #[test]
    fn spheres_and_tori_on_other_frames_about_one_centre_are_the_same() {
        let s =
            |f| Surface::Sphere(Sphere::new(f, Length::from_mm(5.0), Sense::Forward).expect("s"));
        assert!(same_surface(
            &s(frame([1.0; 3], UP, X)),
            &s(frame([1.0; 3], X, Y)),
            RES
        ));
        assert!(!same_surface(
            &s(frame([1.0; 3], UP, X)),
            &s(frame([1.0, 1.0, 1.1], UP, X)),
            RES
        ));
        let t = |f| {
            Surface::Torus(
                Torus::new(
                    f,
                    Length::from_mm(5.0),
                    Length::from_mm(1.0),
                    Sense::Forward,
                )
                .expect("t"),
            )
        };
        assert!(same_surface(
            &t(frame([0.0; 3], UP, X)),
            &t(frame([0.0; 3], DOWN, Y)),
            RES
        ));
        assert!(!same_surface(
            &t(frame([0.0; 3], UP, X)),
            &t(frame([0.0; 3], X, Y)),
            RES
        ));
    }

    /// A spindle: the arc of radius 109/6 about a point 91/6 behind the axis through `at`
    /// along `axis`, 10 either way, starting its turn towards `start`; backwards when `back`.
    fn spindle(at: Point3, axis: Vec3, start: Vec3, back: bool) -> Surface {
        let (n, e) = (
            axis.normalized().expect("axis").as_vec(),
            start.normalized().expect("start").as_vec(),
        );
        let (radius, behind): (f64, f64) = (109.0 / 6.0, 91.0 / 6.0);
        // the arc as one rational quadratic: its ends and the tangents' meeting point
        let (cos, h) = (behind / radius, 10.0);
        let mid = radius / cos - behind;
        let mut points = [at - n * h, at + e * mid, at + n * h];
        if back {
            points.reverse();
        }
        let net = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).expect("knots"),
            points.iter().map(|p| p.to_array()).collect(),
            Some(vec![1.0, cos, 1.0]),
        )
        .expect("arc");
        let r = Revolution::new(
            &Curve::Nurbs(Arc::new(net)),
            Extent1d::new(0.0, 1.0).expect("range"),
            at,
            axis,
        )
        .expect("revolution");
        Surface::Procedural(Arc::new(Procedural::new(r).expect("procedural")))
    }

    /// PF7134: a revolution is the same surface wherever its turn starts, whichever way its
    /// axis points or its generator runs, and wherever along the axis its origin stands.
    #[test]
    fn a_revolution_turned_about_its_own_axis_is_the_same() {
        let (o, z) = (Point3::new(3.0, -2.0, 7.0), Vec3::new(0.3, -0.2, 0.9));
        let x = z.cross(Vec3::Y);
        let y = z.normalized().expect("z").as_vec().cross(x);
        let a = spindle(o, z, x, false);
        for start in [x, y, -x, x + y, x * 0.3 - y] {
            for back in [false, true] {
                for axis in [z, -z] {
                    let b = spindle(o, axis, start, back);
                    assert!(same_surface(&a, &b, RES), "{start:?} {back} {axis:?}");
                    assert!(same_surface(&b, &a, RES), "{start:?} {back} {axis:?}");
                }
            }
        }
    }

    /// Two spindles 45 zones apart at their tips are two surfaces, turned or not; so are two a
    /// zone and a half apart along the axis or across it, and one of another size.
    #[test]
    fn a_revolution_past_the_zone_is_another_surface() {
        let (o, z) = (Point3::ORIGIN, Vec3::Z);
        let a = spindle(o, z, Vec3::X, false);
        let zone = RES.zone().mm();
        let turned = Vec3::new(1.0, 1.0, 0.0);
        for b in [
            spindle(
                o,
                Vec3::new(4.5e-5, 0.0, 1.0),
                Vec3::new(0.0, 1.0, 0.0),
                false,
            ),
            spindle(o + Vec3::X * (1.5 * zone), z, turned, false),
            spindle(o + Vec3::Z * (1.5 * zone), z, turned, false),
        ] {
            assert!(!same_surface(&a, &b, RES));
            assert!(!same_surface(&b, &a, RES));
        }
        // half a zone off is the same
        assert!(same_surface(
            &a,
            &spindle(o + Vec3::X * (0.5 * zone), z, turned, false),
            RES
        ));
    }

    /// The revolution about the line through `at` along z of the curve through these control
    /// points `(distance, height above at)`, starting its turn towards `start`.
    fn turned_net(
        at: Point3,
        start: Vec3,
        degree: usize,
        knots: &[f64],
        points: &[(f64, f64)],
        weights: Option<&[f64]>,
    ) -> Revolution {
        let net = NurbsCurve::new(
            KnotVector::new(degree, knots.to_vec()).expect("knots"),
            points
                .iter()
                .map(|&(r, h)| (at + start * r + Vec3::Z * h).to_array())
                .collect(),
            weights.map(<[f64]>::to_vec),
        )
        .expect("net");
        let range = net.domain();
        Revolution::new(&Curve::Nurbs(Arc::new(net)), range, at, Vec3::Z).expect("revolution")
    }

    fn proc(r: &Revolution) -> Procedural {
        Procedural::new(r.clone()).expect("procedural")
    }

    const TOL: f64 = 1e-5;
    const CUP: [(f64, f64); 3] = [(1.0, 0.0), (2.0, 1.0), (2.0, 2.0)];

    /// Review 1222yB: two walls four zones apart along an axis whose origin is so far off that
    /// a height from it is rounded by more than that are not said to be one.
    #[test]
    fn far_from_the_origin_a_rounded_height_is_no_agreement() {
        let far = Point3::new(0.0, 0.0, 1e12);
        let wall = |up: f64| {
            let net = NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).expect("knots"),
                CUP.iter().map(|&(r, h)| [r, 0.0, h + up]).collect(),
                None,
            )
            .expect("net");
            let range = net.domain();
            Revolution::new(&Curve::Nurbs(Arc::new(net)), range, far, Vec3::Z).expect("revolution")
        };
        let (a, b) = (wall(0.0), wall(4e-5));
        let mid = Point2::new(0.0, 0.5);
        assert!((proc(&a).point(mid) - proc(&b).point(mid)).length() > 3.9 * TOL);
        assert_eq!(revolution_twin(&a, &b, TOL), None);
        assert_eq!(revolution_twin(&b, &a, TOL), None);
    }

    /// Review 1222yB: a knot four roundings off moves a point by its share of the span times
    /// the spread of the weights: 0.0025 mm here at a weight of 1e12. Two bases are one only
    /// where their knots are.
    #[test]
    fn knots_a_rounding_apart_are_two_bases() {
        let e = f64::EPSILON;
        let at = |knot: f64, w: f64| {
            turned_net(
                Point3::ORIGIN,
                Vec3::X,
                1,
                &[0.0, 0.0, knot, 1.0, 1.0],
                &CUP,
                Some(&[w, 1.0, 1.0]),
            )
        };
        let (a, b) = (at(0.5, 1e12), at(0.5 + 4.0 * e, 1e12));
        let mid = Point2::new(0.0, 0.5);
        assert!((proc(&a).point(mid) - proc(&b).point(mid)).length() > 200.0 * TOL);
        assert_eq!(revolution_twin(&a, &b, TOL), None);
        assert_eq!(revolution_twin(&b, &a, TOL), None);
        // the same knots, whatever the weights: one surface
        for w in [1.0, 1e12] {
            let c = turned_net(
                Point3::ORIGIN,
                Vec3::Y,
                1,
                &[0.0, 0.0, 0.5, 1.0, 1.0],
                &CUP,
                Some(&[w, 1.0, 1.0]),
            );
            let t = revolution_twin(&at(0.5, w), &c, TOL).expect("one surface");
            assert!(t.gap < 1e-12, "{}", t.gap);
        }
    }

    /// Review 1222yB: a stretch between knots four roundings long is a stretch: two nets whose
    /// middle legs run it in four and in two are 0.7 mm apart half way.
    #[test]
    fn a_stretch_of_a_few_roundings_is_a_stretch() {
        let e = f64::EPSILON;
        let at = |over: f64| {
            turned_net(
                Point3::ORIGIN,
                Vec3::X,
                1,
                &[0.0, 0.0, 0.5, 0.5 + over, 1.0, 1.0],
                &[(1.0, 0.0), (1.0, 1.0), (2.0, 2.0), (2.0, 3.0)],
                None,
            )
        };
        let (a, b) = (at(4.0 * e), at(2.0 * e));
        let mid = Point2::new(0.0, 0.5 + 2.0 * e);
        assert!((proc(&a).point(mid) - proc(&b).point(mid)).length() > 0.7);
        assert_eq!(revolution_twin(&a, &b, TOL), None);
        assert_eq!(revolution_twin(&b, &a, TOL), None);
    }

    /// The bound holds the distance measured at paired uv, over ranges mapped onto each other
    /// and read backwards, with the knots inside carried exactly; and one knot's multiplicity
    /// or place changed is another basis.
    #[test]
    fn the_bound_holds_the_distance_at_paired_places() {
        let points = [(3.0, -2.0), (4.0, 0.0), (2.5, 1.0), (3.5, 2.0), (1.0, 4.0)];
        let weights = [1.0, 0.5, 3.0, 2.0, 1.0];
        let knots = [0.0, 0.0, 0.0, 0.25, 0.75, 1.0, 1.0, 1.0];
        let at = Point3::new(40.0, -25.0, 60.0);
        let a = turned_net(at, Vec3::X, 2, &knots, &points, Some(&weights));
        let back = |x: &[(f64, f64)]| x.iter().rev().copied().collect::<Vec<_>>();
        let back_w: Vec<f64> = weights.iter().rev().copied().collect();
        let wide = knots.map(|k| 3.0 + 4.0 * k);
        let near: Vec<_> = points.iter().map(|&(r, h)| (r + 3e-6, h)).collect();
        for b in [
            turned_net(at, Vec3::Y, 2, &knots, &points, Some(&weights)),
            turned_net(at, Vec3::Y, 2, &wide, &points, Some(&weights)),
            turned_net(at, -Vec3::X, 2, &wide, &back(&points), Some(&back_w)),
            turned_net(at, Vec3::Y, 2, &knots, &near, Some(&weights)),
        ] {
            let t = revolution_twin(&a, &b, TOL).expect("one surface");
            assert!(t.gap <= TOL);
            let (p, q) = (proc(&a), proc(&b));
            // both start their turn at u = 0 and turn one way: a quarter or half apart
            let apart = t.shift / core::f64::consts::TAU;
            for i in 0..=40 {
                let v = f64::from(i) / 40.0;
                let x = p.point(Point2::new(apart.rem_euclid(1.0), v));
                let y = q.point(Point2::new(0.0, t.v_on_b(v)));
                let d = (x - y).length();
                assert!(d <= t.gap + 1e-12, "{v}: {d} over {}", t.gap);
            }
        }
        for other in [
            [
                0.0,
                0.0,
                0.0,
                0.25,
                0.75 + 2.0 * f64::EPSILON,
                1.0,
                1.0,
                1.0,
            ],
            [0.0, 0.0, 0.0, 0.25, 0.25, 1.0, 1.0, 1.0],
        ] {
            let b = turned_net(at, Vec3::Y, 2, &other, &points, Some(&weights));
            assert_eq!(revolution_twin(&a, &b, TOL), None);
        }
    }
}
