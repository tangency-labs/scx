// Written for solidcorex. Apache-2.0.
//! Truth for pairs along one sweep: the rulings where a profile meets a circle or a line,
//! in closed form.

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, FRAC_PI_8, TAU};

use scx_curve::Curve;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::Net;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::{Cylinder, Plane, Surface};

use super::super::section::Order;
use super::super::{Beyond, Contact, Intersection, IntersectionCurve};
use super::{Other, cylinder, find, plane, revolution};

const TOL: f64 = 1e-5;
const RES: f64 = 1e-5;

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
    Extent2d::from_bounds(x0, y0, x1, y1).unwrap()
}

/// The profile `points` (on `[0, 1]`, one Bezier span, weighted by `weights`) swept along
/// `z` over `[0, 5]` by a cubic in `u` (four rows): the sweep along `u`, the profile along
/// `v`.
fn swept(points: &[[f64; 3]], weights: Option<&[f64]>) -> NurbsSurface<3> {
    let q = points.len();
    let mut net = Vec::new();
    let mut ws = Vec::new();
    for i in 0..4 {
        let z = 5.0 * f64::from(i) / 3.0;
        for (j, p) in points.iter().enumerate() {
            net.push([p[0], p[1], p[2] + z]);
            ws.push(weights.map_or(1.0, |w| w[j]));
        }
    }
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut vk = vec![0.0; q];
    vk.extend(vec![1.0; q]);
    let v = KnotVector::new(q - 1, vk).unwrap();
    let weights = weights.map(|_| Net::new(4, q, ws).unwrap());
    NurbsSurface::new(u, v, Net::new(4, q, net).unwrap(), weights).unwrap()
}

/// The cylinder of radius `r` about the `z` axis, and its extent over heights `[-10, 10]`.
fn unit_cylinder(r: f64) -> (Surface, Cylinder, Extent2d) {
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    (Surface::Cylinder(c), c, rect(0.0, -10.0, TAU * r, 10.0))
}

fn curves(x: Intersection) -> Vec<IntersectionCurve> {
    match x {
        Intersection::Pieces { curves, points } => {
            assert!(points.is_empty(), "{points:?}");
            curves
        }
        other => panic!("{other:?}"),
    }
}

/// The ruling's point at height 0 (`x`, `y`) and its span's length.
fn ruling(c: &IntersectionCurve) -> ([f64; 2], f64) {
    let Curve::Line(l) = &c.curve else {
        panic!("{:?}", c.curve)
    };
    let o = l.origin();
    let d = l.direction();
    let t = -o.z / d.z;
    let p = o + d * t;
    ([p.x, p.y], c.span.max() - c.span.min())
}

/// A straight profile across the unit circle at `y = 1/2`: two rulings where it crosses,
/// at `x = +- sqrt(3)/2`, the whole sweep long.
#[test]
fn a_profile_across_a_cylinder_meets_it_along_two_rulings() {
    let n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        (&s, &c),
        (&ce, Beyond::default()),
        TOL,
        RES,
        true,
    )
    .unwrap();
    let mut got: Vec<_> = curves(x)
        .iter()
        .map(|c| {
            assert_eq!(c.contact, Contact::Transversal);
            ruling(c)
        })
        .collect();
    got.sort_by(|a, b| a.0[0].total_cmp(&b.0[0]));
    let h = 3.0_f64.sqrt() / 2.0;
    assert_eq!(got.len(), 2);
    for (([x, y], len), want) in got.into_iter().zip([-h, h]) {
        assert!(
            (x - want).abs() < 1e-12 && (y - 0.5).abs() < 1e-12,
            "{x} {y}"
        );
        assert!((len - 5.0).abs() < 1e-12, "{len}");
    }
}

/// A straight profile from `x = -1.9` to `x = 2.3`, its middle nowhere near the touch, level
/// with the top of a circle of radius `r` or under it by less than half the tolerance: one
/// tangent ruling, at the top itself, not at whichever sample of the profile stood nearest
/// (row PF8174: `2.7e-4` off on a radius of 2.5).
#[test]
fn a_touch_is_placed_where_the_profile_is_deepest() {
    for r in [0.7, 1.0, 2.5, 3.0, 40.0] {
        for under in [0.0, 1e-7, 4e-6, -4e-6] {
            let y = r - under;
            let n = swept(&[[-1.9, y, 0.0], [2.3, y, 0.0]], None);
            let (s, c, ce) = unit_cylinder(r);
            let e = rect(0.0, 0.0, 1.0, 1.0);
            let got = curves(
                cylinder(&n, &e, (&s, &c), (&ce, Beyond::default()), TOL, RES, true).unwrap(),
            );
            assert_eq!(got.len(), 1, "{r} {under}");
            let one = got.first().unwrap();
            assert_eq!(one.contact, Contact::Tangent, "{r} {under}");
            let ([x, at], len) = ruling(one);
            assert!(x.abs() <= 1e-12 * (1.0 + r), "{r} {under}: {x}");
            assert!((at - y).abs() <= 1e-12 * (1.0 + r) && (len - 5.0).abs() < 1e-12);
        }
    }
}

/// The one touch [`find`] places on the plane `y = 0` for a profile of three quartic spans with
/// breaks at `x = -2, -1, 1, 2`, `y` its blossom, the last pole's `y` raised to `last`; and what
/// the whole form answers on a face to `half` either side of `x = 0`, in both orders: nothing, or
/// that one ruling.
fn quartic_touch(y: &dyn Fn([f64; 4]) -> f64, last: Option<f64>, half: f64) -> f64 {
    let mut knots = vec![-2.0; 5];
    knots.extend([-1.0; 4]);
    knots.extend([1.0; 4]);
    knots.extend([2.0; 5]);
    let mut profile: Vec<[f64; 3]> = (0..knots.len() - 5)
        .map(|i| {
            let t = [knots[i + 1], knots[i + 2], knots[i + 3], knots[i + 4]];
            [0.25 * t.iter().sum::<f64>(), y(t), 0.0]
        })
        .collect();
    if let (Some(p), Some(y)) = (profile.last_mut(), last) {
        p[1] = y;
    }
    let q = profile.len();
    let v = KnotVector::new(4, knots).unwrap();
    // across the profile the plane's `y` runs along `x`, along the sweep its `x` along `z`
    let k = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::Z).unwrap());
    let c = NurbsCurve::new(v.clone(), profile.clone(), None).unwrap();
    let normal = |p: f64, side: Approach| {
        let [_, d] = c.derivs::<2>(p, side).ok()?;
        Some(Vec3::new(d[1], -d[0], 0.0))
    };
    let w = 1e-11;
    let other = Other::Plane(&k);
    let found = find(&c, Vec3::ZERO, &normal, other, [-2.0, 2.0], w, [TOL, RES]).unwrap();
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].contact, Contact::Tangent);
    let at = c.point(found[0].at, Approach::Above).unwrap()[0];

    let net: Vec<[f64; 3]> = (0..4)
        .flat_map(|i| {
            profile
                .iter()
                .map(move |p| [p[0], p[1], 5.0 * f64::from(i) / 3.0])
        })
        .collect();
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(4, q, net).unwrap(), None).unwrap();
    for order in [Order::PlaneFirst, Order::PlaneSecond] {
        let e = rect(0.0, -2.0, 1.0, 2.0);
        let pe = rect(-1.0, -half, 6.0, half);
        if let Some(got) = plane(&n, &e, &k, &pe, TOL, RES, order) {
            let got = curves(got);
            assert_eq!(got.len(), 1, "{half}");
            assert!((ruling(got.first().unwrap()).0[0] - at).abs() <= 1e-9);
        }
    }
    at
}

/// The sums of the products of two and of three of `t`.
fn pairs_and_triples(t: [f64; 4]) -> [f64; 2] {
    let e2 = t[0] * t[1] + t[0] * t[2] + t[0] * t[3] + t[1] * t[2] + t[1] * t[3] + t[2] * t[3];
    [
        e2,
        t[0] * t[1] * (t[2] + t[3]) + t[2] * t[3] * (t[0] + t[1]),
    ]
}

/// A minimum with little curvature beside a zero of the third derivative that is no touch (row
/// PF8174, t2 1264V): `y = c x^2 ((x + a)^2 + a^2)`, least at `x = 0` alone. The third
/// derivative's zero at `-a / 2` is only `1.5e-13` off the plane, so its depth does not tell it
/// from the touch, and a face `0.002` wide round the touch would lose its ruling to it.
#[test]
fn a_touch_is_not_moved_to_a_zero_of_the_third_derivative_beside_it() {
    let c = fmath::powi(2.0, -17);
    for a in [1.0 / 64.0, -1.0 / 64.0, 1.0 / 16.0, 1.0 / 256.0] {
        let y = |t: [f64; 4]| {
            let [e2, e3] = pairs_and_triples(t);
            c * (t[0] * t[1] * t[2] * t[3] + 0.5 * a * e3 + a * a * e2 / 3.0)
        };
        for half in [0.001, 3.0] {
            let x = quartic_touch(&y, None, half);
            assert!(x.abs() <= 1e-9, "a {a} half {half}: {x}");
        }
    }
}

/// The same where the third derivative's zero stands near the middle of the stretch over which
/// the slope is within its rounding (t2 1267N): `y = c x^2 (x^2 + 4 a x + 6 a^2)`, least at
/// `x = 0` alone, `c ((x + a)^4 - 4 a^3 x - a^4)`, a touch of order 4 at `-a` but for less than
/// the rounding. The sample on the touch stands; a face `0.0001` wide keeps its ruling.
#[test]
fn a_flat_touch_is_not_moved_within_the_rounding_of_its_slope() {
    let (c, a) = (fmath::powi(2.0, -17), fmath::powi(2.0, -13));
    let y = |t: [f64; 4]| {
        let [e2, e3] = pairs_and_triples(t);
        c * (t[0] * t[1] * t[2] * t[3] + a * e3 + a * a * e2)
    };
    for half in [0.00005, 3.0] {
        let x = quartic_touch(&y, Some(1.0), half);
        assert!(x.abs() <= 1e-9, "half {half}: {x}");
    }
}

/// A touch of order 4, `y = c (x - a)^4`: its place is not read within the rounding of the
/// slope, so the deepest sample stands, on the plane to far less than the tolerance.
#[test]
fn a_touch_of_order_four_stands_at_its_deepest_sample() {
    let c = fmath::powi(2.0, -17);
    for a in [0.0_f64, 0.1, -0.37] {
        let y = |t: [f64; 4]| c * t.iter().map(|x| x - a).product::<f64>();
        let x = quartic_touch(&y, None, 3.0);
        assert!(c * fmath::powi(x - a, 4) <= 1e-3 * TOL, "{a}: {x}");
    }
}

/// A touch in a short span between two long ones, and at a knot between two spans of unlike
/// speed: each reading is by its own span, so the touch is placed all the same (row PF8174).
#[test]
fn a_touch_is_placed_beside_spans_of_another_speed() {
    for short in [0.25, 1e-3, 1e-6] {
        for xs in [[-1.0, -1.3e-3, 1.2e-3, 1.0], [-1.0, -1.3e-3, 0.0, 1.0]] {
            let ts = [0.0, 1.0, 1.0 + short, 2.0 + short];
            let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 3].map(|i| ts[i]).to_vec();
            let mut profile = vec![[xs[0], 5.0 * xs[0] * xs[0], 0.0]];
            for ab in xs.windows(2) {
                let (a, b) = (ab[0], ab[1]);
                profile.push([0.5 * (a + b), 5.0 * a * b, 0.0]);
                profile.push([b, 5.0 * b * b, 0.0]);
            }
            let net: Vec<[f64; 3]> = (0..4)
                .flat_map(|i| {
                    profile
                        .iter()
                        .map(move |p| [p[0], p[1], 5.0 * f64::from(i) / 3.0])
                })
                .collect();
            let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(2, knots).unwrap();
            let n = NurbsSurface::new(u, v, Net::new(4, 7, net).unwrap(), None).unwrap();
            let k = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::Z).unwrap());
            let e = rect(0.0, ts[0], 1.0, ts[3]);
            let pe = rect(-1.0, -3.0, 6.0, 3.0);
            let got = curves(plane(&n, &e, &k, &pe, TOL, RES, Order::PlaneSecond).unwrap());
            assert_eq!(got.len(), 1, "{short} {xs:?}");
            let ([x, _], _) = ruling(got.first().unwrap());
            assert!(x.abs() <= 1e-9, "{short} {xs:?}: {x}");
        }
    }
}

/// A profile `y = 5 x^2 - down` of three spans whose middle one is so short in its parameter that
/// neighbouring numbers there are further apart on the profile than the resolution (rows PF8174
/// and PF8248, t2 1265O). No parameter places a touch, so no touch is given beside its place,
/// and a dip past the tolerance is not read as one. No answer is one that may be given.
#[test]
fn a_touch_is_not_given_where_the_parameter_does_not_place_it() {
    let pow = |n: i32| fmath::powi(2.0, n);
    let t2 = -2.5e-6;
    for (short, xs, down) in [
        (pow(-47), [-1.0, -1.3e-3, 1.2e-3, 1.0], 0.0),
        (pow(-45), [-1.0, -1.3e-3, 1.2e-3, 1.0], 0.0),
        (pow(-42), [-1.0, t2 - 0.016, t2, t2 + 0.016], 1.000_001e-5),
    ] {
        let (ts, touch) = if down == 0.0 {
            ([0.0, 1.0, 1.0 + short, 2.0], true)
        } else {
            ([0.0, 1.0, 1.0 + short, 1.0 + pow(-19)], false)
        };
        let mut knots = vec![ts[0]; 3];
        knots.extend([ts[1], ts[1], ts[2], ts[2], ts[3], ts[3], ts[3]]);
        let mut profile: Vec<[f64; 3]> = Vec::new();
        for ab in xs.windows(2) {
            let (a, b) = (ab[0], ab[1]);
            if profile.is_empty() {
                profile.push([a, 5.0 * a * a - down, 0.0]);
            }
            profile.push([0.5 * (a + b), 5.0 * a * b - down, 0.0]);
            profile.push([b, 5.0 * b * b - down, 0.0]);
        }
        let net: Vec<[f64; 3]> = (0..4)
            .flat_map(|i| {
                profile
                    .iter()
                    .map(move |p| [p[0], p[1], 5.0 * f64::from(i) / 3.0])
            })
            .collect();
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, knots).unwrap();
        let n = NurbsSurface::new(u, v, Net::new(4, 7, net).unwrap(), None).unwrap();
        let k = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Y, Vec3::Z).unwrap());
        for order in [Order::PlaneFirst, Order::PlaneSecond] {
            let e = rect(0.0, ts[0], 1.0, ts[3]);
            let pe = rect(-1.0, -3.0, 6.0, 3.0);
            let Some(got) = plane(&n, &e, &k, &pe, TOL, RES, order) else {
                continue;
            };
            let at: Vec<f64> = curves(got).iter().map(|c| ruling(c).0[0]).collect();
            if touch {
                assert!(at.len() == 1 && at[0].abs() <= RES, "{short}: {at:?}");
            } else {
                assert_eq!(at.len(), 2, "{short}: {at:?}");
            }
        }
    }
}

/// The profile `y = 1` touches the unit circle at `(0, 1)`: one tangent ruling there.
#[test]
fn a_profile_touching_a_cylinder_meets_it_along_one_tangent_ruling() {
    let n = swept(
        &[
            [-2.0, 1.0, 0.0],
            [-2.0 / 3.0, 1.0, 0.0],
            [2.0 / 3.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        (&s, &c),
        (&ce, Beyond::default()),
        TOL,
        RES,
        true,
    )
    .unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1);
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Tangent);
    let ([x, y], _) = ruling(one);
    assert!(x.abs() <= 1e-12 && (y - 1.0).abs() <= 1e-12, "{x} {y}");
}

/// The #18166 shape: a quarter of the circle of radius 1/2 about `(0, 3/2)` ends where it
/// touches the unit circle, at `(0, 1)`. The pair meets along that end ruling only, once.
#[test]
fn a_profile_ending_where_it_touches_a_cylinder_meets_it_along_its_end_ruling() {
    let n = swept(
        &[[0.5, 1.5, 0.0], [0.5, 1.0, 0.0], [0.0, 1.0, 0.0]],
        Some(&[1.0, FRAC_1_SQRT_2, 1.0]),
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        (&s, &c),
        (&ce, Beyond::default()),
        TOL,
        RES,
        true,
    )
    .unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1, "{got:?}");
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Tangent);
    let ([x, y], len) = ruling(one);
    assert!(x.abs() <= 1e-12 && (y - 1.0).abs() <= 1e-12, "{x} {y}");
    assert!((len - 5.0).abs() < 1e-12, "{len}");
}

/// A profile apart from the cylinder by more than the tolerance: empty.
#[test]
fn a_profile_clear_of_a_cylinder_misses_it() {
    let n = swept(
        &[
            [-2.0, 1.1, 0.0],
            [-2.0 / 3.0, 1.1, 0.0],
            [2.0 / 3.0, 1.1, 0.0],
            [2.0, 1.1, 0.0],
        ],
        None,
    );
    let (s, c, ce) = unit_cylinder(1.0);
    let x = cylinder(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        (&s, &c),
        (&ce, Beyond::default()),
        TOL,
        RES,
        true,
    )
    .unwrap();
    assert_eq!(x, Intersection::Empty);
}

/// A plane `x = 0.3` along the sweep crosses the straight profile along one ruling.
#[test]
fn a_plane_along_the_sweep_meets_the_profile_along_a_ruling() {
    let n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let p = Plane::new(Frame::new(Point3::new(0.3, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap());
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let x = plane(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        &p,
        &pe,
        TOL,
        RES,
        Order::PlaneSecond,
    )
    .unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1);
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Transversal);
    let ([x, y], _) = ruling(one);
    assert!(
        (x - 0.3).abs() < 1e-12 && (y - 0.5).abs() < 1e-12,
        "{x} {y}"
    );
}

/// Row `PF5879`: a plane `x = -2` along the sweep through the first ruling of the straight
/// profile along `x` (from `(-2, 0.5)`), square to it there: the profile ends on the plane, so
/// the run of band pieces reaches the window's end and `d` there is not clearly past the
/// plane, but the normals stand apart, so it is a crossing on that end ruling, not a tangency.
/// A plane `y = 0.5` holding the profile (normals parallel) is left to the coincidence route.
#[test]
fn a_plane_through_the_profiles_end_square_to_it_crosses_it_there() {
    let n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let p = Plane::new(Frame::new(Point3::new(-2.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap());
    let pe = rect(-10.0, -10.0, 10.0, 10.0);
    let x = plane(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        &p,
        &pe,
        TOL,
        RES,
        Order::PlaneSecond,
    )
    .unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1, "{got:?}");
    let one = got.first().unwrap();
    assert_eq!(one.contact, Contact::Transversal);
    let ([x, y], len) = ruling(one);
    assert!(
        (x + 2.0).abs() < 1e-12 && (y - 0.5).abs() < 1e-12,
        "{x} {y}"
    );
    assert!((len - 5.0).abs() < 1e-12, "{len}");
}

/// Rows that are not translates of the first (the last row turned): no extrusion, the pair
/// falls through.
#[test]
fn a_net_whose_rows_are_not_translates_falls_through() {
    let mut n = swept(
        &[
            [-2.0, 0.5, 0.0],
            [-2.0 / 3.0, 0.5, 0.0],
            [2.0 / 3.0, 0.5, 0.0],
            [2.0, 0.5, 0.0],
        ],
        None,
    );
    let mut pts = n.points().points().to_vec();
    if let Some(p) = pts.last_mut() {
        p[1] += 1e-3;
    }
    n = NurbsSurface::new(
        n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
        n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
        Net::new(4, 4, pts).unwrap(),
        None,
    )
    .unwrap();
    let (s, c, ce) = unit_cylinder(1.0);
    assert!(
        cylinder(
            &n,
            &rect(0.0, 0.0, 1.0, 1.0),
            (&s, &c),
            (&ce, Beyond::default()),
            TOL,
            RES,
            true
        )
        .is_none()
    );
}

/// A quarter turn about `z` (one rational quadratic piece in the turn) of the outer half of
/// the circle of radius `rho` centred `big` from the axis (two quarter arcs): a ring torus's
/// patch as a NURBS net, the turn along `u`, or along `v` when `swap`.
fn torus_patch(big: f64, rho: f64, swap: bool) -> NurbsSurface<3> {
    let h = FRAC_1_SQRT_2;
    let meridian = [
        ([big, -rho], 1.0),
        ([big + rho, -rho], h),
        ([big + rho, 0.0], 1.0),
        ([big + rho, rho], h),
        ([big, rho], 1.0),
    ];
    let turn = [([1.0, 0.0], 1.0), ([1.0, 1.0], h), ([0.0, 1.0], 1.0)];
    let (mut net, mut ws) = (Vec::new(), Vec::new());
    let cell = |i: usize, j: usize| {
        let (([x, z], wm), ([c, s], wt)) = (meridian[j], turn[i]);
        ([x * c, x * s, z], wm * wt)
    };
    let (rows, cols) = if swap { (5, 3) } else { (3, 5) };
    for r in 0..rows {
        for k in 0..cols {
            let (p, w) = if swap { cell(k, r) } else { cell(r, k) };
            net.push(p);
            ws.push(w);
        }
    }
    let t = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let m = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let (u, v) = if swap { (m, t) } else { (t, m) };
    NurbsSurface::new(
        u,
        v,
        Net::new(rows, cols, net).unwrap(),
        Some(Net::new(rows, cols, ws).unwrap()),
    )
    .unwrap()
}

/// Each circle's radius, height, least and greatest angle (in `(-pi, pi]`, the arcs here
/// within one half turn) and turn.
fn parallels(cs: &[IntersectionCurve]) -> Vec<(f64, f64, [f64; 2], f64)> {
    let mut out: Vec<_> = cs
        .iter()
        .map(|c| {
            let Curve::Circle(k) = &c.curve else {
                panic!("{:?}", c.curve)
            };
            let (t0, t1) = (c.span.min(), c.span.max());
            let p = c.curve.point(t0);
            let q = c.curve.point(0.5 * (t0 + t1));
            assert!((q.z - p.z).abs() < 1e-12);
            let e = c.curve.point(t1);
            let (a, b) = (fmath::atan2(p.y, p.x), fmath::atan2(e.y, e.x));
            (k.radius().mm(), p.z, [a.min(b), a.max(b)], t1 - t0)
        })
        .collect();
    out.sort_by(|a, b| a.1.total_cmp(&b.1));
    out
}

/// The torus patch (tube 3 about a centre circle of radius 10) against the coaxial
/// cylinder of radius 11 meets it in two parallels at heights `+- 2 sqrt 2`
/// (`10 + 3 cos phi = 11`), each the patch's quarter turn, crossing; against the cylinder of
/// radius 13 it touches along its equator; either way round, the net turning along `u` or
/// `v`, and each crossing runs along `n_a x n_b` (row PF2241).
#[test]
fn a_revolution_net_meets_a_coaxial_cylinder_in_its_parallels() {
    let z = 2.0 * 2.0_f64.sqrt();
    for swap in [false, true] {
        let n = torus_patch(10.0, 3.0, swap);
        let ns = Surface::Nurbs(std::sync::Arc::new(n.clone()));
        let ne = rect(0.0, 0.0, 1.0, 1.0);
        for first in [true, false] {
            let (s, c, ce) = unit_cylinder(11.0);
            let x = revolution((&ns, &n), &ne, (&s, &c), &ce, TOL, RES, first).unwrap();
            let cs = curves(x);
            let got = parallels(&cs);
            assert_eq!(got.len(), 2, "{got:?}");
            for ((r, h, [a, b], turn), want) in got.into_iter().zip([-z, z]) {
                assert!(
                    (r - 11.0).abs() < 1e-12 && (h - want).abs() < 1e-9,
                    "{r} {h}"
                );
                assert!(a.abs() < 1e-9 && (b - FRAC_PI_2).abs() < 1e-9, "{a} {b}");
                assert!((turn - FRAC_PI_2).abs() < 1e-9, "{turn}");
            }
            // The net's normal is the torus's outward normal times one sign, read at the
            // patch's middle.
            let mid = n.point([0.5, 0.5], [Approach::Above; 2]).unwrap();
            let mid = Point3::new(mid[0], mid[1], mid[2]);
            let outward = |p: Point3| {
                let k = Vec3::new(p.x, p.y, 0.0).normalized().unwrap();
                p.to_vec() - Vec3::from(k) * 10.0
            };
            let at = scx_num::vector2d::Point2::new(0.5, 0.5);
            let sign = Vec3::from(ns.normal(at, [Approach::Above; 2]).unwrap())
                .dot(outward(mid))
                .signum();
            for k in &cs {
                assert_eq!(k.contact, Contact::Transversal);
                let t = 0.5 * (k.span.min() + k.span.max());
                let p = k.curve.point(t);
                let d = k.curve.point(t + 1e-6) - k.curve.point(t - 1e-6);
                let nn = outward(p) * sign;
                let nc = Vec3::new(p.x, p.y, 0.0);
                let along = if first { nn.cross(nc) } else { nc.cross(nn) };
                assert!(along.dot(d) > 0.0, "swap {swap} first {first}");
            }
            let (s, c, ce) = unit_cylinder(13.0);
            let x = revolution((&ns, &n), &ne, (&s, &c), &ce, TOL, RES, first).unwrap();
            let cs = curves(x);
            let got = parallels(&cs);
            assert_eq!(got.len(), 1, "{got:?}");
            let (r, h, [a, b], turn) = got[0];
            assert!(a.abs() < 1e-9 && (b - FRAC_PI_2).abs() < 1e-9, "{a} {b}");
            assert!((r - 13.0).abs() < 1e-12 && h.abs() < 1e-9 && (turn - FRAC_PI_2).abs() < 1e-9);
            assert_eq!(cs[0].contact, Contact::Tangent);
        }
    }
}

/// The patch's extent over half its turn (`u` in `[0, 1/2]`, an eighth of a turn: the
/// quarter arc's middle weight is symmetric) and a cylinder extent over the angles
/// `[pi/8, 3 pi/8]` (STEP's angles) keep the arcs over `[pi/8, pi/4]`; a cylinder whose axis stands off the
/// net's falls through (row PF2241).
#[test]
fn a_revolution_nets_parallels_are_cut_to_both_extents() {
    let n = torus_patch(10.0, 3.0, false);
    let ns = Surface::Nurbs(std::sync::Arc::new(n.clone()));
    let ne = rect(0.0, 0.0, 0.5, 1.0);
    let (s, c, _) = unit_cylinder(11.0);
    let lo = c.from_step(scx_num::vector2d::Point2::new(FRAC_PI_8, -10.0));
    let hi = c.from_step(scx_num::vector2d::Point2::new(3.0 * FRAC_PI_8, 10.0));
    let ce = rect(lo.x, lo.y, hi.x, hi.y);
    let x = revolution((&ns, &n), &ne, (&s, &c), &ce, TOL, RES, true).unwrap();
    let got = parallels(&curves(x));
    assert_eq!(got.len(), 2, "{got:?}");
    for (_, _, [a, b], turn) in got {
        assert!(
            (a - FRAC_PI_8).abs() < 1e-9 && (b - FRAC_PI_4).abs() < 1e-9,
            "{a} {b}"
        );
        assert!((turn - FRAC_PI_8).abs() < 1e-9, "{turn}");
    }
    let f = Frame::new(Point3::new(1e-3, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(f, Length::from_mm(11.0), Sense::Forward).unwrap();
    let s = Surface::Cylinder(c);
    let ce = rect(0.0, -10.0, TAU * 11.0, 10.0);
    assert!(
        revolution(
            (&ns, &n),
            &rect(0.0, 0.0, 1.0, 1.0),
            (&s, &c),
            &ce,
            TOL,
            RES,
            true
        )
        .is_none()
    );
}

/// The quadratic profile of two spans `points` (`v` knots 0, 0, 0, 1, 1, 2, 2, 2: a corner at
/// `v = 1`) swept along `z` over `[0, 5]` as [`swept`], met by the plane `x = 0` over the
/// window `v` in `[0, 1]` (row `PF5879`): the window ends at the corner, where the profile's
/// first span meets the plane at `(0, 1)`. One ruling there, all 5 long, of `contact`: the
/// derivative is read from inside the window, not from the span past the corner.
fn square_end(points: &[[f64; 2]; 5], contact: Contact) {
    let mut net = Vec::new();
    for i in 0..4 {
        let z = 5.0 * f64::from(i) / 3.0;
        net.extend(points.iter().map(|p| [p[0], p[1], z]));
    }
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(4, 5, net).unwrap(), None).unwrap();
    let p = Plane::new(Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap());
    let x = plane(
        &n,
        &rect(0.0, 0.0, 1.0, 1.0),
        &p,
        &rect(-10.0, -10.0, 10.0, 10.0),
        TOL,
        RES,
        Order::PlaneSecond,
    )
    .unwrap();
    let got = curves(x);
    assert_eq!(got.len(), 1, "{got:?}");
    let one = got.first().unwrap();
    assert_eq!(one.contact, contact);
    let ([x, y], len) = ruling(one);
    assert!(x.abs() < 1e-9 && (y - 1.0).abs() < 1e-9, "{x} {y}");
    assert!((len - 5.0).abs() < 1e-12, "{len}");
}

/// The window's span `x = (1 - v)^2` touches the plane at its end; past the corner the profile
/// runs square to the plane, which a derivative read from above would take for a crossing.
#[test]
fn a_profile_touching_a_plane_at_a_corner_ending_the_window_is_tangent_there() {
    square_end(
        &[[1.0, 0.0], [0.0, 0.5], [0.0, 1.0], [0.5, 1.0], [1.0, 1.0]],
        Contact::Tangent,
    );
}

/// The window's span `x = 1 - v` crosses the plane at its end; past the corner the profile runs
/// along the plane, which a derivative read from above would take for a tangency.
#[test]
fn a_profile_crossing_a_plane_at_a_corner_ending_the_window_crosses_it_there() {
    square_end(
        &[[1.0, 0.0], [0.5, 0.5], [0.0, 1.0], [0.0, 1.5], [1.0, 2.0]],
        Contact::Transversal,
    );
}

/// PF7402: a parabolic profile that dips under a plane along its sweep by less than the tolerance
/// crosses it twice, `sqrt(d)` to each side of its middle. One tangent ruling stands for both only
/// where they are within the tolerance of it: else this reader has no answer. A touch and a miss
/// within the tolerance are one ruling still.
#[test]
fn a_dip_whose_crossings_are_apart_is_not_read_as_one_contact() {
    let p = Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::Z).unwrap());
    for (dip, one) in [
        (0.0, true),
        (-0.4 * TOL, true),
        (0.01 * TOL * TOL, true),
        (100.0 * TOL * TOL, false),
        (0.4 * TOL, false),
    ] {
        let n = swept(
            &[
                [-1.0, 1.0 - dip, 0.0],
                [0.0, -1.0 - dip, 0.0],
                [1.0, 1.0 - dip, 0.0],
            ],
            None,
        );
        for order in [Order::PlaneSecond, Order::PlaneFirst] {
            let got = plane(
                &n,
                &rect(0.0, 0.0, 1.0, 1.0),
                &p,
                &rect(-10.0, -10.0, 10.0, 10.0),
                TOL,
                RES,
                order,
            );
            match got {
                Some(got) => {
                    let got = curves(got);
                    assert!(one && got.len() == 1, "{dip}: {got:?}");
                    assert!(ruling(&got[0]).0[0].abs() <= 0.2 * TOL, "{dip}: {got:?}");
                }
                None => assert!(!one, "{dip}: no answer"),
            }
        }
    }
}
