// Written for solidcorex. Apache-2.0.
//! [`flat_within`] against the curve's own points and the certified gap's search (88 PF761).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_base::hash::Rng;
use scx_num::fmath::{cos, powf, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;

use super::*;
use crate::cylinder::Cylinder;
use crate::sphere::Sphere;

const TOL: f64 = 1e-6;

fn tilted() -> Frame {
    Frame::new(
        Point3::new(3.0, -7.0, 11.0),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.2, 0.1),
    )
    .unwrap()
}

/// The cylinder and the sphere of radius `r` in [`tilted`].
fn rounds(r: f64) -> [Surface; 2] {
    let r = Length::from_mm(r);
    [
        Surface::Cylinder(Cylinder::new(tilted(), r, Sense::Forward).unwrap()),
        Surface::Sphere(Sphere::new(tilted(), r, Sense::Forward).unwrap()),
    ]
}

/// The one-span curve with the points `local` in [`tilted`] and the weights `w`.
fn curve(local: &[[f64; 3]], w: Option<Vec<f64>>) -> NurbsCurve<3> {
    let f = tilted();
    let p = local.len() - 1;
    let points = local
        .iter()
        .map(|&[x, y, z]| {
            let q = f.origin() + f.x().as_vec() * x + f.y().as_vec() * y + f.z().as_vec() * z;
            [q.x, q.y, q.z]
        })
        .collect();
    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points, w).unwrap()
}

/// The arc of radius `r` and angle `a` in the plane `z = 0`: a rational quadratic.
fn rational_arc(r: f64, a: f64) -> NurbsCurve<3> {
    let (h, t) = (cos(0.5 * a), r / cos(0.5 * a));
    curve(
        &[
            [r, 0.0, 0.0],
            [t * cos(0.5 * a), t * sin(0.5 * a), 0.0],
            [r * cos(a), r * sin(a), 0.0],
        ],
        Some(vec![1.0, h, 1.0]),
    )
}

/// The cubic over a small angle `a`, off its arc by about `r a^6 / 2.8e4`.
fn polynomial_arc(r: f64, a: f64) -> NurbsCurve<3> {
    let k = 4.0 / 3.0 * sin(0.25 * a) / cos(0.25 * a);
    let (c, s) = (cos(a), sin(a));
    curve(
        &[
            [r, 0.0, 0.0],
            [r, r * k, 0.0],
            [r * (c + k * s), r * (s - k * c), 0.0],
            [r * c, r * s, 0.0],
        ],
        None,
    )
}

/// What the coefficients prove, what the search does, and the largest distance of 401 points
/// of `n` over `over` from the surface.
fn read(n: &NurbsCurve<3>, s: &Surface, over: (f64, f64)) -> (bool, bool, f64) {
    let target = Target::of(s).unwrap();
    let ce = Extent1d::new(over.0, over.1).unwrap();
    let c = Curve::Nurbs(std::sync::Arc::new(n.clone()));
    let spans = spans_over(n, &ce, &target);
    assert_eq!(spans.len(), 1);
    let span = &spans[0];
    let [x, y, z, h] = forms(&span.net).unwrap();
    let g = equation(target.shape, &x, &y, &z, &h).unwrap();
    let new = flat_within(target.shape, &g, &h, &span.net, TOL).unwrap();
    let mut budget = Budget::new(200_000);
    let old = prove_flat(&c, span, s, TOL, &mut budget, &Stop::new()).is_ok();
    let far = (0..=400)
        .map(|i| {
            let p = c.point(over.0 + (over.1 - over.0) * f64::from(i) / 400.0);
            let (x, y, z) = target.axes.local(p);
            match target.shape {
                Shape::Cylinder { r, .. } => ((x * x + y * y).sqrt() - r).abs(),
                Shape::Sphere { r } => ((x * x + y * y + z * z).sqrt() - r).abs(),
                _ => f64::NAN,
            }
        })
        .fold(0.0, f64::max);
    (new, old, far)
}

/// Just inside the tolerance is proved, just outside is not, either side of the surface;
/// whole spans and spans cut by the extent.
#[test]
fn a_span_just_inside_the_tolerance_is_proved_and_just_outside_is_not() {
    for r in [2.0, 100.0, 1200.0] {
        for s in rounds(r) {
            for (off, within) in [(0.0, true), (0.99, true), (1.01, false), (2.5, false)] {
                for sign in [-1.0, 1.0] {
                    let q = r + sign * off * TOL;
                    for n in [
                        rational_arc(q, 1.4),
                        polynomial_arc(q, 0.02),
                        rational_arc(q, 0.1),
                    ] {
                        for over in [(0.0, 1.0), (0.13, 0.71)] {
                            let (new, _, far) = read(&n, &s, over);
                            assert_eq!(new, within, "r {r} off {sign} {off} over {over:?}: {far}");
                            assert_eq!(far <= TOL, within);
                        }
                    }
                }
            }
        }
    }
}

/// A line along a cylinder, far from the frame's origin.
#[test]
fn a_ruling_is_proved_by_its_distance_from_the_axis() {
    let r = 50.0;
    for (off, within) in [(0.99, true), (-0.99, true), (1.01, false), (-1.01, false)] {
        let q = r + off * TOL;
        let n = curve(&[[q, 0.0, 900.0], [q, 0.0, 1100.0]], None);
        let [cylinder, sphere] = rounds(r);
        assert_eq!(read(&n, &cylinder, (0.0, 1.0)).0, within, "{off}");
        assert!(!read(&n, &sphere, (0.0, 1.0)).0);
    }
}

/// The other kinds are left to the search, and so is a span whose weight is not proved
/// positive.
#[test]
fn what_the_coefficients_do_not_bound_is_left_to_the_search() {
    let n = rational_arc(5.0, 1.0);
    let [cylinder, _] = rounds(5.0);
    let target = Target::of(&cylinder).unwrap();
    let ce = Extent1d::new(0.0, 1.0).unwrap();
    let span = &spans_over(&n, &ce, &target)[0];
    let [x, y, z, h] = forms(&span.net).unwrap();
    let g = equation(target.shape, &x, &y, &z, &h).unwrap();
    let ask = |shape, h: &Bounded| flat_within(shape, &g, h, &span.net, TOL).unwrap();
    assert!(ask(target.shape, &h));
    assert!(!ask(
        Shape::Cone {
            r: 5.0,
            k: 0.0,
            dz: 1.0
        },
        &h
    ));
    let wide = Bounded {
        f: h.f.clone(),
        err: 1.0,
    };
    assert!(!ask(target.shape, &wide));
}

/// Random spans near a cylinder and a sphere, on and off by 1e-9 to 1e-5, weights moved,
/// cut at random: never proved where a point is outside the tolerance, and never proved
/// where the search, when it settles the span, says otherwise.
#[test]
fn a_random_span_is_never_proved_with_a_point_outside() {
    let mut rng = Rng::new(0x7f61);
    let mut unit = || rng.next_f64();
    let (mut proved, mut left, mut gained, mut lost) = (0, 0, 0, 0);
    for i in 0..1500 {
        let r = powf(10.0, 3.1 * unit());
        let a = 0.01 + unit();
        let base = if i % 3 == 0 {
            polynomial_arc(r, 0.03 * a)
        } else {
            rational_arc(r, a)
        };
        let move_by = powf(10.0, -9.0 + 4.0 * unit());
        let points: Vec<[f64; 3]> = base
            .points()
            .iter()
            .map(|p| p.map(|x| x + move_by * (2.0 * unit() - 1.0)))
            .collect();
        let weights = base.weights().map(|w| {
            w.iter()
                .map(|w| w * (1.0 + move_by / r * (2.0 * unit() - 1.0)))
                .collect()
        });
        let knots = KnotVector::new(base.degree(), base.knots().to_vec()).unwrap();
        let n = NurbsCurve::new(knots, points, weights).unwrap();
        let (lo, hi) = (0.4 * unit(), 0.6 + 0.4 * unit());
        for s in rounds(r) {
            let (new, old, far) = read(&n, &s, (lo, hi));
            assert!(!new || far <= TOL * (1.0 + 1e-6), "case {i}: {far}");
            proved += i32::from(new);
            left += i32::from(!new);
            gained += i32::from(new && !old);
            lost += i32::from(old && !new);
        }
    }
    println!("proved {proved}, left {left}, gained {gained}, lost {lost}");
    assert!(proved > 500 && left > 500, "{proved} {left}");
}
