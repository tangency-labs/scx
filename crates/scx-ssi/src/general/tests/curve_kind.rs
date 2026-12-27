// Written for solidcorex. Apache-2.0.
//! How the surfaces meet along a curve is what the route that proved it claims, and a curve
//! that turns at a crease is marched through it.
//!
//! - the pin's `proved_curve_kind_survives_curve_fitting` (#27159): a shallow crossing (a
//!   sphere of radius 1000 cut `1e-4` below its top, `sin` of the angle `4.47e-4`) is
//!   [`Contact::Transversal`] on every route (the closed form, the field path in both orders,
//!   the march), a cylinder on a plane along a ruling is [`Contact::Tangent`], and two
//!   overlapping squares of one plane are coincident, never a curve. scx reads the contact
//!   from the branch's certificate (`Branch::contact`), never from sampled normals;
//! - the loops of #27159's `CurveKind::Crossing` asserts in the pin's `patches_intersect.rs`:
//!   a plane through the exact NURBS sphere, and two exact NURBS spheres, transversal;
//! - a degree-1 net folded along a knot line (`z = |x|`) against a sphere: the curve turns
//!   where it crosses the fold, and the march goes through the turn (row PF2261, the pin's
//!   `corner_at_stall`, #26561; before it the march stalled there), as the field path does;
//! - the same net unfolded (a plane whose parameter speed jumps at the knot, no turn) marches
//!   as any other plane.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Plane, Sphere, Surface};

use super::frame;
use crate::analytic::{Contact, Intersection};
use crate::general::{Ends, NodeKind, Traced};
use crate::{Answer, SsiError, intersect};

type Patch = (Surface, Extent2d);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(mm(1e-9)).unwrap();
    [a, a]
}

fn res() -> Resolution {
    Resolution::new(mm(1e-9)).unwrap()
}

fn zone() -> Length {
    scx_num::units::coincident(res(), acc()[0], acc()[1])
}

fn rect(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn nurbs((s, e): &Patch) -> Patch {
    (Surface::Nurbs(Arc::new(s.to_nurbs(e).unwrap())), *e)
}

fn ask(a: &Patch, b: &Patch) -> Result<Answer, SsiError> {
    let mut budget = Budget::unlimited();
    intersect(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc(),
        res(),
        zone(),
        &mut budget,
        &Stop::new(),
    )
}

fn traced(a: &Patch, b: &Patch) -> Traced {
    match ask(a, b) {
        Ok(Answer::Traced(t)) => t,
        other => panic!("{other:?}"),
    }
}

/// Points of each branch, 32 per span.
fn points(t: &Traced) -> Vec<Point3> {
    t.branches
        .iter()
        .flat_map(|b| {
            let mut ks = b.curve.knots().to_vec();
            ks.dedup();
            let ts: Vec<f64> = ks
                .windows(2)
                .flat_map(|w| (0..=32).map(move |i| w[0] + (w[1] - w[0]) * f64::from(i) / 32.0))
                .collect();
            ts.into_iter().map(move |u| {
                let [x, y, z] = b.curve.point(u, Approach::Above).unwrap();
                Point3::new(x, y, z)
            })
        })
        .collect()
}

/// The sphere of radius 1000 about the origin over a small patch about `(1000, 0, 0)`
/// (`u = 1/8`, `v = 1/2` with its `x` axis along `(1, -1, 0)`), and the plane `x = 1000 - 1e-4`.
fn shallow() -> [Patch; 2] {
    let s = Sphere::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, -1.0, 0.0]),
        mm(1000.0),
        Sense::Forward,
    )
    .unwrap();
    let p = Plane::new(frame(
        [1000.0 - 1e-4, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
    ));
    [
        (
            Surface::Sphere(s),
            rect(0.125 - 3e-4, 0.5 - 3e-4, 0.125 + 3e-4, 0.5 + 3e-4),
        ),
        (Surface::Plane(p), rect(-1.0, -1.0, 1.0, 1.0)),
    ]
}

/// The pin's shallow crossing: a circle of radius `sqrt(h (2R - h))` in the plane, crossing
/// on every route.
#[test]
fn a_shallow_crossing_is_transversal_on_every_route() {
    let [s, p] = shallow();
    let r = (1e-4_f64 * (2000.0 - 1e-4)).sqrt();
    match ask(&s, &p).unwrap() {
        Answer::Closed(Intersection::Pieces { curves, points }) => {
            assert!(!curves.is_empty() && points.is_empty());
            assert!(curves.iter().all(|c| c.contact == Contact::Transversal));
        }
        other => panic!("{other:?}"),
    }
    for (a, b) in [
        (nurbs(&s), p.clone()),
        (p.clone(), nurbs(&s)),
        (nurbs(&s), nurbs(&p)),
    ] {
        let t = traced(&a, &b);
        assert_eq!(t.branches.len(), 1, "{:?}", t.branches);
        assert!(
            t.branches
                .iter()
                .all(|b| b.contact() == Contact::Transversal)
        );
        assert!(t.branches.iter().all(|b| b.ends == Ends::Closed));
        for q in points(&t) {
            let off = (q.x - (1000.0 - 1e-4))
                .abs()
                .max((fmath::hypot(q.y, q.z) - r).abs());
            assert!(off <= 1e-6, "{q:?} {off}");
        }
    }
}

/// The pin's true tangent: the unit cylinder about `z` on the plane `x = 1`, along the ruling
/// `(1, 0, z)`, tangent, whether the cylinder is its own or its NURBS image (the closed form
/// answers both), or both sides are NURBS extrusions along `z` (row PF7702); and two NURBS
/// sides that are not extrusions along one line, the patch turned in its plane, by the field
/// path over the plane patch's proved plane.
#[test]
fn a_cylinder_on_its_tangent_plane_is_tangent() {
    let c = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let c = (
        Surface::Cylinder(c),
        rect(FRAC_PI_2 - 0.5, -1.0, FRAC_PI_2 + 0.5, 1.0),
    );
    let p = Plane::new(frame([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]));
    let p = (Surface::Plane(p), rect(-2.0, -2.0, 2.0, 2.0));
    let turned = Plane::new(frame([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.8, 0.6]));
    let turned = (Surface::Plane(turned), rect(-2.0, -2.0, 2.0, 2.0));
    for (a, b) in [
        (c.clone(), p.clone()),
        (nurbs(&c), p.clone()),
        (nurbs(&c), nurbs(&p)),
        (nurbs(&p), nurbs(&c)),
    ] {
        match ask(&a, &b).unwrap() {
            Answer::Closed(Intersection::Pieces { curves, .. }) => {
                assert!(!curves.is_empty());
                assert!(curves.iter().all(|c| c.contact == Contact::Tangent));
            }
            other => panic!("{other:?}"),
        }
    }
    // Two NURBS sides: the plane patch's plane is the field side up front (row PF2114), and
    // the ruling is traced, tangent, from rim to rim (before, refused at its valley).
    for (a, b) in [(nurbs(&c), nurbs(&turned)), (nurbs(&turned), nurbs(&c))] {
        let t = traced(&a, &b);
        assert!(!t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        assert!(t.branches.iter().all(|b| b.contact() == Contact::Tangent));
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for q in points(&t) {
            // On the plane, and within the square root of the tolerance of the ruling (a
            // contact of order 2 fixes the curve across it only to that).
            assert!((q.x - 1.0).abs() <= 1e-9 && q.y.abs() <= 1e-3, "{q:?}");
            (lo, hi) = (lo.min(q.z), hi.max(q.z));
        }
        assert!(
            (lo + 1.0).abs() <= 1e-9 && (hi - 1.0).abs() <= 1e-9,
            "{lo} {hi}"
        );
    }
}

/// The pin's region boundary: two squares of the plane `z = 0` overlapping in `[1, 2]^2` are
/// one surface there, a coincident piece, not a curve; two NURBS sides too (row PF2277).
#[test]
fn overlapping_squares_of_one_plane_are_coincident_not_a_curve() {
    let q = |o: f64| {
        (
            Surface::Plane(Plane::new(frame(
                [o, o, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
            ))),
            rect(0.0, 0.0, 2.0, 2.0),
        )
    };
    let (a, b) = (q(0.0), q(1.0));
    for (a, b) in [
        (a.clone(), b.clone()),
        (nurbs(&a), b.clone()),
        (nurbs(&a), nurbs(&b)),
    ] {
        assert_eq!(coincident(&a, &b).len(), 1);
    }
}

/// A degree-1 net over `u` in `[0, 2]`, `v` (= `y`) in `[-2, 2]`, through the profile
/// `(x, z)` points at `u = 0, 1, 2`.
fn profile(p: [(f64, f64); 3]) -> Patch {
    let ku = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(1, vec![-2.0, -2.0, 2.0, 2.0]).unwrap();
    let pts = p
        .iter()
        .flat_map(|&(x, z)| [[x, -2.0, z], [x, 2.0, z]])
        .collect();
    let n = NurbsSurface::new(ku, kv, Net::new(3, 2, pts).unwrap(), None).unwrap();
    (Surface::Nurbs(Arc::new(n)), rect(0.0, -2.0, 2.0, 2.0))
}

/// The sphere of radius 1.7 about `(0, 0, 1.5)`, its poles on `y`: over its whole uv.
fn ball() -> Patch {
    let s = Sphere::new(
        frame([0.0, 0.0, 1.5], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
        mm(1.7),
        Sense::Forward,
    )
    .unwrap();
    (Surface::Sphere(s), rect(0.0, 0.0, 1.0, 1.0))
}

/// The answer's curve is one loop on the sphere and on `surface`, cut only at the sphere's
/// seam (two seam nodes, at `z = 1.5`).
fn one_loop_on(t: &Traced, surface: impl Fn(Point3) -> f64) {
    assert!(
        t.nodes.iter().all(|n| n.kind == NodeKind::Seam),
        "{:?}",
        t.nodes
    );
    assert!(
        t.nodes.iter().all(|n| (n.point.z - 1.5).abs() <= 1e-6),
        "{:?}",
        t.nodes
    );
    assert_eq!(t.branches.len(), t.nodes.len().max(1), "{:?}", t.branches);
    assert!(
        t.branches
            .iter()
            .all(|b| b.contact() == Contact::Transversal)
    );
    for q in points(t) {
        let on_ball = ((q - Point3::new(0.0, 0.0, 1.5)).length() - 1.7).abs();
        assert!(on_ball.max(surface(q).abs()) <= 1e-6, "{q:?}");
    }
}

/// The fold `z = |x|` against the ball: the curve, a circle on each wall, turns where it
/// crosses the fold at `(0, +-0.8, 0)` (`0.8^2 + 1.5^2 = 1.7^2`). The march goes through each
/// turn, in either order of the operands, as the field path does (row PF2261; it stalled at
/// `(0, -0.8, 0)` before). The fold points are on the curve.
#[test]
fn a_curve_turning_at_a_fold_is_marched_through_it() {
    let fold = profile([(-2.0, 2.0), (0.0, 0.0), (2.0, 2.0)]);
    let b = ball();
    let wall = |q: Point3| q.z - q.x.abs();
    for (x, y) in [
        (fold.clone(), b.clone()),
        (b.clone(), fold.clone()),
        (fold.clone(), nurbs(&b)),
        (nurbs(&b), fold.clone()),
    ] {
        let t = traced(&x, &y);
        one_loop_on(&t, wall);
        for y in [-0.8, 0.8] {
            let at = Point3::new(0.0, y, 0.0);
            assert!(
                points(&t).iter().any(|q| (*q - at).length() <= 1e-6),
                "no point at {at:?}"
            );
        }
    }
}

/// The plane `z = 1 - x / 2` on the same knots, its parameter speed jumping at `u = 1` (the
/// profile's points at `x = -2, -1, 2`): no turn there, so no corner; the march crosses the
/// knot line as any step does.
#[test]
fn a_knot_line_without_a_turn_is_marched_as_before() {
    let plane = profile([(-2.0, 2.0), (-1.0, 1.5), (2.0, 0.0)]);
    let b = ball();
    let wall = |q: Point3| q.z - (1.0 - 0.5 * q.x);
    for (x, y) in [(plane.clone(), nurbs(&b)), (nurbs(&b), plane.clone())] {
        one_loop_on(&traced(&x, &y), wall);
    }
}

/// The pin's grazing ends (#27908, `two_coplanar_squares_sharing_an_edge_graze_in_that_edge`):
/// two unit squares of the plane `z = 0` sharing the edge `y = 1`, `0 <= x <= 1`, meet in that
/// edge alone, and the normals are parallel all along it, at its ends too. The pin answered it
/// with a tangent curve once an end whose point it could not type stopped failing the test;
/// here the two are one surface, so the answer is the coincident piece they share, the edge,
/// with nothing to type at its ends: on each square the overlap runs between the edge's ends.
/// Plane and plane, either side as its NURBS image, and both (row PF2277: before, two NURBS
/// sides refused `Singular` there).
#[test]
fn coplanar_squares_sharing_an_edge_are_coincident_along_it() {
    let q = |o: f64| {
        (
            Surface::Plane(Plane::new(frame(
                [0.0, o, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
            ))),
            rect(0.0, 0.0, 1.0, 1.0),
        )
    };
    let (a, b) = (q(0.0), q(1.0));
    for (x, y) in [
        (a.clone(), b.clone()),
        (nurbs(&a), b.clone()),
        (a.clone(), nurbs(&b)),
        (nurbs(&a), nurbs(&b)),
    ] {
        let o = coincident(&x, &y);
        assert_eq!(o.len(), 1, "{o:?}");
        assert_eq!(
            ends(&o[0].on_a),
            [Point2::new(0.0, 1.0), Point2::new(1.0, 1.0)]
        );
        assert_eq!(
            ends(&o[0].on_b),
            [Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)]
        );
    }
}

/// The pair's coincident pieces, which must be all of the answer.
fn coincident(a: &Patch, b: &Patch) -> Vec<crate::analytic::Overlap> {
    match ask(a, b).unwrap() {
        Answer::Closed(Intersection::Coincident(o)) => o,
        other => panic!("{other:?}"),
    }
}

/// The distinct points of a polygon, by `x` then `y`.
fn ends(p: &[Point2]) -> Vec<Point2> {
    let mut e = p.to_vec();
    e.sort_by(|p, q| p.x.total_cmp(&q.x).then(p.y.total_cmp(&q.y)));
    e.dedup();
    e
}

/// A degree-1 net over `[u0, u0 + 1] x [v0, v0 + 1]` through `o`, `o + a` and `o + b`
/// (a parallelogram).
fn net(o: [f64; 3], a: [f64; 3], b: [f64; 3], at: [f64; 2]) -> Patch {
    let [u0, v0] = at;
    let ku = KnotVector::new(1, vec![u0, u0, u0 + 1.0, u0 + 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![v0, v0, v0 + 1.0, v0 + 1.0]).unwrap();
    let p = |s: f64, t: f64| core::array::from_fn(|i| o[i] + s * a[i] + t * b[i]);
    let pts = vec![p(0.0, 0.0), p(0.0, 1.0), p(1.0, 0.0), p(1.0, 1.0)];
    let n = NurbsSurface::new(ku, kv, Net::new(2, 2, pts).unwrap(), None).unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        rect(u0, v0, u0 + 1.0, v0 + 1.0),
    )
}

/// Two rectangle nets of one turned plane, 2 by 3 mm each over unit knot spans (so not the
/// plane's own uv), sharing a long side: coincident along it, each piece in its own net's uv,
/// either way round (row PF2277). A net whose corner lifts off the plane (`1e-3`, far past the
/// coincidence) is no plane: the pair goes on to the general method, which finds no coincident
/// piece.
#[test]
fn rectangle_nets_of_one_turned_plane_share_their_side() {
    let (x, y) = ([0.6, 0.8, 0.0], [0.0, 0.0, 1.0]);
    let scaled = |v: [f64; 3], k: f64| v.map(|c| c * k);
    let o = [10.0, -4.0, 7.0];
    let a = net(o, scaled(x, 2.0), scaled(y, 3.0), [0.0, 0.0]);
    let far: [f64; 3] = core::array::from_fn(|i| o[i] + 3.0 * y[i]);
    let b = net(far, scaled(x, 2.0), scaled(y, 3.0), [5.0, -2.0]);
    let o_ab = coincident(&a, &b);
    assert_eq!(o_ab.len(), 1, "{o_ab:?}");
    // to the last bits of the way from one net's uv to the other's
    let at = |p: &[Point2], want: [Point2; 2]| {
        let (mut p, near) = (p.to_vec(), |p: Point2, q: Point2| p.distance(q) < 1e-14);
        p.sort_by(|p, q| p.x.total_cmp(&q.x));
        assert!(
            near(p[0], want[0]) && near(p[p.len() - 1], want[1]),
            "{p:?}"
        );
        assert!(p.iter().all(|&p| want.iter().any(|&q| near(p, q))), "{p:?}");
    };
    let on_a = [Point2::new(0.0, 1.0), Point2::new(1.0, 1.0)];
    let on_b = [Point2::new(5.0, -2.0), Point2::new(6.0, -2.0)];
    at(&o_ab[0].on_a, on_a);
    at(&o_ab[0].on_b, on_b);
    let o_ba = coincident(&b, &a);
    at(&o_ba[0].on_a, on_b);
    at(&o_ba[0].on_b, on_a);
    // The far net's last corner lifted off the plane: a twisted net, read as no plane.
    let (Surface::Nurbs(n), e) = &b else { panic!() };
    let mut pts = n.points().points().to_vec();
    if let Some(p) = pts.last_mut() {
        let lift = [0.8, -0.6, 0.0];
        *p = core::array::from_fn(|i| p[i] + 1e-3 * lift[i]);
    }
    let twisted = NurbsSurface::new(
        n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        Net::new(2, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let twisted = (Surface::Nurbs(Arc::new(twisted)), *e);
    if let Ok(Answer::Closed(Intersection::Coincident(o))) = ask(&a, &twisted) {
        panic!("a twisted net read as a plane: {o:?}");
    }
}

/// Row PF9811: two walls that lie on each other far from the origin, as nets. Each block rounds its own
/// corners, so the two differ by their last digits, and either crosses the other's plane along no
/// line that means anything: read as a sweep against that plane, one of them met it past its own rim, and
/// the two were told apart. They share all of the wall, either way round and whichever side
/// each net starts from; beside each other they share the side, and a millimetre apart nothing.
#[test]
fn rectangle_nets_that_lie_on_each_other_far_out_are_never_apart() {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        f64::from(u32::try_from(state >> 32).unwrap()) / f64::from(u32::MAX)
    };
    for case in 0..400 {
        let mut turned = || Vec3::new(next() - 0.5, next() - 0.5, next() - 0.5);
        let (z, x, way) = (turned(), turned(), turned());
        let far = [1e3, 1e4, 1e5, 1e6][case % 4];
        let origin = Point3::ORIGIN + way * (far / way.length());
        let f = Frame::new(origin, z, x).unwrap();
        let (l, h) = (10.0 + 30.0 * next(), 6.0 + 10.0 * next());
        // a corner of the wall, its place summed in another order by each of the two blocks
        let one = |s: f64, t: f64| (origin + *f.x() * s + *f.y() * t).to_array();
        let other = |s: f64, t: f64| (origin + *f.y() * t + *f.x() * s).to_array();
        // over lengths, as a block's twin has it; `turn` starts it from its other side
        let wall = |at: &dyn Fn(f64, f64) -> [f64; 3], from: f64, turn: bool| {
            let level = |l: f64| KnotVector::new(1, vec![0.0, 0.0, l, l]).unwrap();
            let (s0, s1) = if turn {
                (from + l, from)
            } else {
                (from, from + l)
            };
            let points = vec![at(s0, 0.0), at(s0, h), at(s1, 0.0), at(s1, h)];
            let points = Net::new(2, 2, points).unwrap();
            let n = NurbsSurface::new(level(l), level(h), points, None).unwrap();
            (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, l, h))
        };
        let a = wall(&one, 0.0, false);
        for turn in [false, true] {
            let what = format!("case {case} at {far:e}, turned {turn}");
            let b = wall(&other, 0.0, turn);
            for (p, q) in [(&a, &b), (&b, &a)] {
                let o = coincident(p, q);
                assert_eq!(o.len(), 1, "{what}: {o:?}");
                assert!(widest_pair(p, q, &o[0]) <= zone().mm(), "{what}: {o:?}");
                for on in [&o[0].on_a, &o[0].on_b] {
                    let area = polygon_area(on);
                    assert!((area - l * h).abs() < 1e-6, "{what}: {area} of {}", l * h);
                }
            }
            // beside it, sharing a side
            let b = wall(&other, l, turn);
            for (p, q) in [(&a, &b), (&b, &a)] {
                let o = coincident(p, q);
                assert_eq!(o.len(), 1, "{what}: {o:?}");
                assert!(polygon_area(&o[0].on_a) < 1e-6, "{what}: {o:?}");
                assert!(widest_pair(p, q, &o[0]) <= zone().mm(), "{what}: {o:?}");
            }
            let b = wall(&other, l + 1.0, turn);
            for (p, q) in [(&a, &b), (&b, &a)] {
                let apart = matches!(ask(p, q), Ok(Answer::Closed(Intersection::Empty)));
                assert!(apart, "{what}: a millimetre apart");
            }
        }
    }
}

/// The farthest apart that the points a piece pairs lie, in space.
fn widest_pair(a: &Patch, b: &Patch, o: &crate::analytic::Overlap) -> f64 {
    assert_eq!(o.on_a.len(), o.on_b.len());
    let gap = |(p, q): (&Point2, &Point2)| a.0.point(*p).distance(b.0.point(*q));
    o.on_a.iter().zip(&o.on_b).map(gap).fold(0.0, f64::max)
}

/// A bilinear net over the unit square (its `u` from `from`, over `over`) with its corners as `at` gives
/// them.
fn bilinear([from, over]: [f64; 2], at: &dyn Fn(f64, f64) -> [f64; 3]) -> Patch {
    let level = |lo: f64, hi: f64| KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
    let points = vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
    let points = Net::new(2, 2, points).unwrap();
    let n = NurbsSurface::new(level(from, from + over), level(0.0, 1.0), points, None).unwrap();
    let extent = rect(from, 0.0, from + over, 1.0);
    (Surface::Nurbs(Arc::new(n)), extent)
}

/// The coincidence of two exact patches at the default resolution.
fn exact_coincidence() -> Length {
    scx_num::units::coincident(Resolution::DEFAULT, Accuracy::ZERO, Accuracy::ZERO)
}

/// [`ask`] of two exact patches at the default resolution.
fn ask_exact(a: &Patch, b: &Patch) -> Result<Answer, SsiError> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let (exact, r) = ([Accuracy::ZERO; 2], Resolution::DEFAULT);
    let near = exact_coincidence();
    intersect(&a.0, &a.1, &b.0, &b.1, exact, r, near, &mut budget, &stop)
}

/// Row PF9811: a strip narrower than the coincidence lies on every plane through it, so the plane it
/// spans says nothing of the wall that holds it. A strip and a wall 100 mm above it share nothing in
/// either order, square to the wall or leaning on it. The same strip on the wall is on it all along where
/// it leans, and square to it crosses it along its middle.
#[test]
fn a_strip_too_narrow_to_have_a_plane_is_not_on_a_wall_far_above_it() {
    let near = exact_coincidence().mm();
    // the wall stands at `x = 0`; the strip's width leans from it by `sin`
    for (sin, cos) in [(1.0, 0.0), (0.6, 0.8), (0.28, 0.96)] {
        for w in [1e-6, 1e-7, 1e-9] {
            let strip = bilinear([0.0, 1.0], &|u, v| {
                let s = w * (2.0 * u - 1.0);
                [s * sin, 10.0 * v, s * cos]
            });
            let what = format!("width {w:e}, sine {sin}");
            let far = bilinear([0.0, 1.0], &|u, v| [0.0, 10.0 * v, 100.0 + 10.0 * u]);
            for (p, q) in [(&strip, &far), (&far, &strip)] {
                let got = ask_exact(p, q);
                let apart = matches!(got, Ok(Answer::Closed(Intersection::Empty)));
                assert!(apart, "{what}: 100 mm apart, {got:?}");
            }
            let on = bilinear([0.0, 1.0], &|u, v| [0.0, 10.0 * v, 10.0 * u - 5.0]);
            for (p, q) in [(&strip, &on), (&on, &strip)] {
                let got = ask_exact(p, q);
                let o = match got {
                    Ok(Answer::Closed(Intersection::Coincident(o))) if cos > 0.0 => o,
                    Ok(Answer::Closed(Intersection::Pieces { curves, points })) if cos == 0.0 => {
                        assert!(curves.len() == 1 && points.is_empty(), "{what}: {curves:?}");
                        let long = curves[0].span.max() - curves[0].span.min();
                        assert!((long - 10.0).abs() < 1e-9, "{what}: {long} of 10");
                        continue;
                    }
                    other => panic!("{what}: on the wall, {other:?}"),
                };
                assert_eq!(o.len(), 1, "{what}: {o:?}");
                let (o, long) = (&o[0], lengths(p, &o[0]));
                assert!(widest_pair(p, q, o) <= near, "{what}: {o:?}");
                assert!((long - 10.0).abs() < 1e-5, "{what}: {long} of 10, {o:?}");
            }
        }
    }
}

/// The farthest apart that two vertices of a piece lie on its first patch, in space.
fn lengths(a: &Patch, o: &crate::analytic::Overlap) -> f64 {
    let at: Vec<Point3> = o.on_a.iter().map(|&p| a.0.point(p)).collect();
    let from = |&p: &Point3| at.iter().map(move |&q| p.distance(q)).fold(0.0, f64::max);
    at.iter().map(from).fold(0.0, f64::max)
}

/// Row PF9811 (t2 1341C): two walls side by side, the second sheared by a fraction of the coincidence, so
/// that its side leaves the first's part way up. They touch where they are within the coincidence and
/// no farther, in either order, square to the axes and turned: every point the piece pairs is measured
/// on the nets. Sheared less, they touch all along.
#[test]
fn a_sheared_wall_touches_its_neighbour_only_within_the_coincidence() {
    let near = exact_coincidence().mm();
    let turned = Frame::new(
        Point3::new(30.0, -20.0, 10.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(0.9, 0.2, 0.1),
    )
    .unwrap();
    for turn in [false, true] {
        let place = |x: f64, y: f64| {
            if turn {
                (turned.origin() + *turned.x() * x + *turned.y() * y).to_array()
            } else {
                [x, y, 0.0]
            }
        };
        let a = bilinear([0.0, 1.0], &|u, v| place(u, v));
        for (shear, long) in [(0.2, 0.25), (0.1, 0.5), (0.04, 1.0)] {
            let gap = |v: f64| (0.95 + shear * v) * near;
            let b = bilinear([0.0, 1.0], &|u, v| place(1.0 + gap(v) + u, v));
            for (p, q) in [(&a, &b), (&b, &a)] {
                let what = format!("sheared {shear}, turned {turn}");
                let o = match ask_exact(p, q) {
                    Ok(Answer::Closed(Intersection::Coincident(o))) => o,
                    other => panic!("{what}: {other:?}"),
                };
                assert_eq!(o.len(), 1, "{what}: {o:?}");
                assert!(widest_pair(p, q, &o[0]) <= near, "{what}: {o:?}");
                let got = lengths(p, &o[0]);
                // cut short by less than the coincidence, never long
                let cut = got <= long + 1e-9 && got >= long - near;
                assert!(cut, "{what}: {got} of {long}, {o:?}");
            }
        }
    }
}

/// Row PF9811 (t2 1341C): no piece pairs points farther apart than the coincidence where the two walls
/// stand off each other both across and beside, nor where a net's parameters (from 2^40) are too coarse to name
/// the points they share: such a pair may be left undecided, but is not told to touch there.
#[test]
fn no_piece_of_two_flat_nets_pairs_points_past_the_coincidence() {
    let near = exact_coincidence().mm();
    let a = bilinear([0.0, 1.0], &|u, v| [u, v, 0.0]);
    let off = bilinear([0.0, 1.0], &|u, v| [1.0 + 0.99 * near + u, v, 0.23 * near]);
    let coarse = bilinear([1_099_511_627_776.0, 2.0], &|u, v| [u, v, 0.0]);
    let beside = bilinear([0.0, 1.0], &|u, v| [0.250_05 + u, v, 0.0]);
    for (what, p, q) in [
        ("beside and across", &a, &off),
        ("coarse", &coarse, &beside),
    ] {
        for (p, q) in [(p, q), (q, p)] {
            let got = ask_exact(p, q);
            if let Ok(Answer::Closed(Intersection::Coincident(o))) = &got {
                let wide = o.iter().map(|o| widest_pair(p, q, o)).fold(0.0, f64::max);
                assert!(wide <= near, "{what}: {wide:e} apart, {o:?}");
            }
            let empty = matches!(got, Ok(Answer::Closed(Intersection::Empty)));
            assert!(!empty || what != "coarse", "{what}: they overlap, {got:?}");
        }
    }
}

/// Row PF9811 (t2 1342X): two trims of one plane that share a side are never told apart, though a place
/// so far out names it by a rounded number: at `2^40` mm the side fell four coincidences short of
/// itself, at `2^25` one that stands `0.99999` of the coincidence off was read past it. Both touch all along,
/// in either order; a trim a hundredth of a millimetre on is apart.
#[test]
fn two_trims_far_out_that_share_a_side_touch_along_it() {
    let near = exact_coincidence().mm();
    let (far, less) = (1_099_511_627_776.0, 33_554_432.0);
    let whole = |from: f64| bilinear([0.0, 1.0], &|u, v| [from + u, v, 0.0]).0;
    let last = 1.0 - 0.6 / 134_217_728.0;
    for (at, k, gap) in [
        (0.0, 0.999_96, 0.0),
        (far, 0.999_96, 0.0),
        (far, 0.999_95, 0.0),
        (far, 0.999_9, 0.0),
        (0.0, last, 0.999_99 * near),
        (less, last, 0.999_99 * near),
    ] {
        let what = format!("at {at:e}, trimmed at {k}, {gap:e} off");
        let a = (whole(at), rect(0.0, 0.0, k, 1.0));
        let b = (whole(at + 0.75), rect(k - 0.75 + gap, 0.0, 1.0, 1.0));
        for (p, q) in [(&a, &b), (&b, &a)] {
            let o = match ask_exact(p, q) {
                Ok(Answer::Closed(Intersection::Coincident(o))) => o,
                other => panic!("{what}: {other:?}"),
            };
            assert_eq!(o.len(), 1, "{what}: {o:?}");
            let got = lengths(p, &o[0]);
            assert!((got - 1.0).abs() < 1e-9, "{what}: {got} of 1, {o:?}");
        }
        let b = (whole(at + 0.75), rect(k - 0.75 + 0.01, 0.0, 1.0, 1.0));
        for (p, q) in [(&a, &b), (&b, &a)] {
            let got = ask_exact(p, q);
            let empty = matches!(got, Ok(Answer::Closed(Intersection::Empty)));
            assert!(empty, "{what}: a hundredth on, {got:?}");
        }
    }
}

/// Row PF9811 (t2 1342X): a touch that ends part way up is cut there to within the coincidence, or no
/// closed answer is given: knots from `2^40` name no place nearer than `2.4e-4` mm, and the cut fell
/// eight coincidences short, from `2^45` five hundred.
#[test]
fn a_touch_is_not_cut_short_by_coarse_knots() {
    let near = exact_coincidence().mm();
    for from in [0.0, 1_099_511_627_776.0, 35_184_372_088_832.0] {
        let a = bilinear([from, 1.0], &|s, v| [v, s, 0.0]);
        let b = bilinear([from, 1.0], &|s, v| {
            [1.0 + (0.95 + 0.15 * s) * near + v, s, 0.0]
        });
        for (p, q) in [(&a, &b), (&b, &a)] {
            let got = ask_exact(p, q);
            let what = format!("knots from {from:e}: {got:?}");
            match got {
                Ok(Answer::Closed(Intersection::Coincident(o))) => {
                    assert_eq!(o.len(), 1, "{what}");
                    assert!(widest_pair(p, q, &o[0]) <= near, "{what}");
                    let long = lengths(p, &o[0]);
                    let third = 1.0 / 3.0;
                    assert!(long <= third + 1e-9 && long >= third - near, "{what}");
                }
                Ok(Answer::Closed(_)) => panic!("{what}"),
                _ => assert!(from > 0.0, "{what}"),
            }
        }
    }
}

/// Row PF9811 (t2 1344Q): a net of one span on knots that run on past it, `[-1, 0, 1, 2]`, has its
/// corners at the ends of its domain, not of its knots: read by those it is its own middle third, and a
/// square that shares its side was told apart. The same as on clamped knots, in either order, with
/// `u` and `v` changed about, and over a trim that runs on past the domain.
#[test]
fn nets_on_unclamped_knots_meet_as_on_clamped_ones() {
    let near = exact_coincidence().mm();
    let clamped = [0.0, 0.0, 1.0, 1.0];
    let open = [-1.0, 0.0, 1.0, 2.0];
    let square = |x: f64, [ku, kv]: [[f64; 4]; 2], turn: bool, past: f64| {
        let level = |k: [f64; 4]| KnotVector::new(1, k.to_vec()).unwrap();
        let at = |i: f64, j: f64| {
            if turn {
                [x + j, i, 0.0]
            } else {
                [x + i, j, 0.0]
            }
        };
        let points = vec![at(0.0, 0.0), at(0.0, 1.0), at(1.0, 0.0), at(1.0, 1.0)];
        let points = Net::new(2, 2, points).unwrap();
        let (ku, kv, over) = if turn {
            (kv, ku, rect(0.0, 0.0, 1.0, 1.0 + past))
        } else {
            (ku, kv, rect(0.0, 0.0, 1.0 + past, 1.0))
        };
        let n = NurbsSurface::new(level(ku), level(kv), points, None).unwrap();
        (Surface::Nurbs(Arc::new(n)), over)
    };
    for (knots, on_b) in [
        ([clamped, clamped], clamped),
        ([open, clamped], clamped),
        ([clamped, open], clamped),
        ([open, open], open),
    ] {
        for (turn_a, turn_b) in [(false, false), (true, true), (true, false), (false, true)] {
            // B's place, how far A's trim runs on, and the length and the area they share
            for (x, past, long, area) in [
                (1.0, 0.0, 1.0, 0.0),
                (0.75, 0.0, 1.0, 0.25),
                (1.25, 0.25, 1.0, 0.0),
                (1.01, 0.0, 0.0, 0.0),
            ] {
                let a = square(0.0, knots, turn_a, past);
                let b = square(x, [on_b, clamped], turn_b, 0.0);
                for (p, q) in [(&a, &b), (&b, &a)] {
                    let what = format!("{knots:?}, turned {turn_a} {turn_b}, at {x}");
                    let got = ask_exact(p, q);
                    if long == 0.0 {
                        let empty = matches!(got, Ok(Answer::Closed(Intersection::Empty)));
                        assert!(empty, "{what}: {got:?}");
                        continue;
                    }
                    let Ok(Answer::Closed(Intersection::Coincident(o))) = got else {
                        panic!("{what}: {got:?}");
                    };
                    assert_eq!(o.len(), 1, "{what}: {o:?}");
                    assert!(widest_pair(p, q, &o[0]) <= near, "{what}: {o:?}");
                    assert!(
                        (polygon_area(&o[0].on_a) - area).abs() < 1e-9,
                        "{what}: {o:?}"
                    );
                    // the longest way over the piece: its side, or the diagonal of the shared strip
                    let want = fmath::hypot(long, area);
                    assert!((lengths(p, &o[0]) - want).abs() < 1e-9, "{what}: {o:?}");
                }
            }
        }
    }
}

/// The area of a polygon in uv, whichever way round.
fn polygon_area(p: &[Point2]) -> f64 {
    let next = p.iter().cycle().skip(1);
    let twice: f64 = p.iter().zip(next).map(|(a, b)| a.x * b.y - b.x * a.y).sum();
    0.5 * twice.abs()
}

/// Row PF9014: a rational net is the quotient of its stored products, not its points. Two unit
/// squares at `x = 1.0001`, one of weight `w` throughout: at `w = 2^-1064` the products keep ten bits
/// and that square stands at `x = 1`, `1e-4` off, so the two are no one plane, whichever of them is
/// read as the plane and whichever is held to it. With no weights, with `1/8` and with `0.7`, whose
/// products are rounded in their last bit, they are.
#[test]
fn squares_whose_products_leave_their_points_are_no_one_plane() {
    let x = 1.0001;
    let level = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let square = |weights: Option<[f64; 4]>| {
        let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]].map(|[y, z]| [x, y, z]);
        let weights = weights.map(|w| Net::new(2, 2, w.to_vec()).unwrap());
        let points = Net::new(2, 2, points.to_vec()).unwrap();
        let n = NurbsSurface::new(level(), level(), points, weights).unwrap();
        (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, 1.0, 1.0))
    };
    let plain = square(None);
    let one = |s: &Patch| {
        [(s, &plain), (&plain, s)]
            .map(|(a, b)| matches!(ask(a, b), Ok(Answer::Closed(Intersection::Coincident(_)))))
    };
    for w in [0.125, 0.7, 1.0, 3.0] {
        assert_eq!(one(&square(Some([w; 4]))), [true; 2], "weight {w}");
    }
    // a box past the knots by a rounding changes nothing
    let (s, _) = square(Some([0.7; 4]));
    let past = (s, rect(-f64::EPSILON, 0.0, 1.0 + f64::EPSILON, 1.0));
    assert_eq!(one(&past), [true; 2], "past the knots by a rounding");
    let tiny = f64::from_bits(1 << 10);
    let at = square(Some([tiny; 4])).0.point(Point2::new(0.0, 0.0)).x;
    assert!((at - 1.0).abs() < 1e-12, "{at}");
    assert_eq!(one(&square(Some([tiny; 4]))), [false; 2], "weight 2^-1064");
    // unequal, so only the plain one can be read as the plane
    let uneven = [tiny, tiny, 2.0 * tiny, 2.0 * tiny];
    assert_eq!(
        one(&square(Some(uneven))),
        [false; 2],
        "2^-1064 and 2^-1063"
    );
}

/// Row PF9014: a unit rectangle net is read as a plane over the extent asked, not over its knots
/// alone. One with its last corner `1e-10` off the plane `z = 0` is `1e-10 u v`: that plane on its own
/// knots, ten times the coincidence off it at `(10, 10)`. One of t2 1297D's kind, its points in a plane
/// that leans by `h = 2^-32` and its weights `2^32` of the least number, has the products 0, 0, 0 and
/// one unit for heights and is `h u v`, `92 h` off its points' plane there. The other net is quadratic
/// one way, so that only the first can be read as the plane.
#[test]
fn a_rectangle_net_run_on_past_its_knots_is_no_plane() {
    let knots = |degree: usize, to: f64| {
        let ends = [vec![0.0; degree + 1], vec![to; degree + 1]].concat();
        KnotVector::new(degree, ends).unwrap()
    };
    let one = |lean: f64, lift: f64, weight: Option<f64>, to: f64| {
        let on = |x: f64, y: f64| [x, y, lean * (x + y)];
        let [x, y, z] = on(1.0, 1.0);
        let points = vec![on(0.0, 0.0), on(0.0, 1.0), on(1.0, 0.0), [x, y, z + lift]];
        let points = Net::new(2, 2, points).unwrap();
        let weights = weight.map(|w| Net::new(2, 2, vec![w; 4]).unwrap());
        let n = NurbsSurface::new(knots(1, 1.0), knots(1, 1.0), points, weights).unwrap();
        let own = (Surface::Nurbs(Arc::new(n)), rect(0.0, 0.0, to, to));
        let at = [0.0, 0.5 * to, to];
        let points = at.iter().flat_map(|&x| [on(x, 0.0), on(x, to)]).collect();
        let points = Net::new(3, 2, points).unwrap();
        let far = NurbsSurface::new(knots(2, to), knots(1, to), points, None).unwrap();
        let far = (Surface::Nurbs(Arc::new(far)), rect(0.0, 0.0, to, to));
        [ask(&own, &far), ask(&far, &own)]
            .map(|x| matches!(x, Ok(Answer::Closed(Intersection::Coincident(_)))))
    };
    assert_eq!(one(0.0, 0.0, None, 10.0), [true; 2], "level, run on");
    assert_eq!(one(0.0, 1e-10, None, 1.0), [true; 2], "skew, its own knots");
    assert_eq!(one(0.0, 1e-10, None, 10.0), [false; 2], "skew, run on");
    let (lean, tiny) = (0.375 * fmath::powi(2.0, -32), f64::from_bits(1 << 32));
    assert_eq!(one(lean, 0.0, None, 10.0), [true; 2], "leaning, run on");
    assert_eq!(
        one(lean, 0.0, Some(tiny), 10.0),
        [false; 2],
        "rounded, run on"
    );
}

/// The unit sphere about `c` as its exact NURBS image, over its whole uv (poles on `z`).
fn exact_sphere(c: [f64; 3]) -> Patch {
    let s = Sphere::new(
        frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    nurbs(&(Surface::Sphere(s), rect(0.0, 0.0, 1.0, 1.0)))
}

/// The pin's exact-sphere loops (#27159's `CurveKind::Crossing` asserts in
/// `patches_intersect.rs`): the plane `z = 0.3` (a 4 by 4 square, as a NURBS net) through the
/// exact NURBS unit sphere, and two exact NURBS unit spheres one apart, each one transversal
/// loop, cut only where it meets a seam, every point on both surfaces: the circle
/// `x^2 + y^2 = 0.91` at `z = 0.3`, and the circle of radius `sqrt(3/4)` in `x = 1/2`.
#[test]
fn exact_sphere_loops_keep_their_crossing_kind() {
    let z = 0.3;
    let square = net(
        [-2.0, -2.0, z],
        [4.0, 0.0, 0.0],
        [0.0, 4.0, 0.0],
        [0.0, 0.0],
    );
    let at_origin = exact_sphere([0.0; 3]);
    let off_plane = |q: Point3| {
        (q.z - z)
            .abs()
            .max((fmath::hypot(q.x, q.y) - (1.0 - z * z).sqrt()).abs())
    };
    let off_mid = |q: Point3| {
        (q.x - 0.5)
            .abs()
            .max((fmath::hypot(q.y, q.z) - 0.75_f64.sqrt()).abs())
    };
    let far = exact_sphere([1.0, 0.0, 0.0]);
    let cases = [
        (&at_origin, &square, false),
        (&square, &at_origin, false),
        (&at_origin, &far, true),
        (&far, &at_origin, true),
    ];
    for (a, b, mid) in cases {
        let off = |q: Point3| if mid { off_mid(q) } else { off_plane(q) };
        let t = traced(a, b);
        assert!(!t.branches.is_empty());
        assert!(
            t.nodes.iter().all(|n| n.kind == NodeKind::Seam),
            "{:?}",
            t.nodes
        );
        assert_eq!(t.branches.len(), t.nodes.len().max(1), "{:?}", t.branches);
        assert!(
            t.branches
                .iter()
                .all(|b| b.contact() == Contact::Transversal)
        );
        for q in points(&t) {
            assert!(off(q) <= 1e-9, "{q:?} {}", off(q));
        }
    }
}
