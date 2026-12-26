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
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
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
    assert_eq!(
        ends(&o_ab[0].on_a),
        [Point2::new(0.0, 1.0), Point2::new(1.0, 1.0)]
    );
    assert_eq!(
        ends(&o_ab[0].on_b),
        [Point2::new(5.0, -2.0), Point2::new(6.0, -2.0)]
    );
    let o_ba = coincident(&b, &a);
    assert_eq!(ends(&o_ba[0].on_a), ends(&o_ab[0].on_b));
    assert_eq!(ends(&o_ba[0].on_b), ends(&o_ab[0].on_a));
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
