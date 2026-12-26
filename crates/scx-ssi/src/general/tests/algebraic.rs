// Written for solidcorex. Apache-2.0.
//! The implicit forms fitted to patches (row PT600; the pin's `patches::algebraic`).

#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Sphere, Surface, Torus};

use super::super::algebraic::{Fitted, Fitter, Formed, monomials, null_vector, trace};
use super::super::field::periods;
use super::super::{OnSurface, Traced, intersect, intersect_sampled};

fn frame() -> Frame {
    Frame::new(
        Point3::new(0.3, -0.2, 0.7),
        Vec3::new(0.0, 0.6, 0.8),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The pin's test: the null vector of monomials at points of a sphere is the sphere.
#[test]
fn a_null_vector_of_points_on_a_sphere_is_the_sphere() {
    let ms = monomials(2);
    let points: Vec<[f64; 3]> = (0..40)
        .map(|k| {
            let (a, b) = (f64::from(k) * 0.37, f64::from(k) * 0.91);
            [
                0.8 * fmath::cos(a) * fmath::sin(b),
                0.8 * fmath::sin(a) * fmath::sin(b),
                0.8 * fmath::cos(b),
            ]
        })
        .collect();
    let columns: Vec<Vec<f64>> = ms
        .iter()
        .map(|m| {
            points
                .iter()
                .map(|x| {
                    fmath::powi(x[0], m[0] as i32)
                        * fmath::powi(x[1], m[1] as i32)
                        * fmath::powi(x[2], m[2] as i32)
                })
                .collect()
        })
        .collect();
    let (v, ratio) = null_vector(&columns).expect("a sphere");
    assert!(ratio < 1e-14, "{ratio}");
    let at = |e: [usize; 3]| v[ms.iter().position(|m| *m == e).unwrap()];
    let unit = at([0, 0, 0]) / -0.64;
    for e in [[2, 0, 0], [0, 2, 0], [0, 0, 2]] {
        assert!((at(e) - unit).abs() < 1e-12, "{e:?}");
    }
    for e in [
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 1, 0],
        [1, 0, 1],
        [0, 1, 1],
    ] {
        assert!(at(e).abs() < 1e-12, "{e:?}");
    }
}

/// The form fitted to a surface over `e` has `degree`, and is zero to its rounding at points
/// of the surface and not at points off it.
fn fits(s: &Surface, e: &Extent2d, degree: usize) -> Fitted {
    let form = Fitted::of(s, e).unwrap();
    assert_eq!(form.degree, degree, "{s:?}");
    assert!(form.residual <= 1e-11, "{}", form.residual);
    for i in 0..=6 {
        for j in 0..=6 {
            let uv = Point2::new(
                e.x_min() + (e.x_max() - e.x_min()) * f64::from(i) / 6.0,
                e.y_min() + (e.y_max() - e.y_min()) * f64::from(j) / 6.0,
            );
            let p = s.point(uv);
            let (f, _, size) = form.value([p.x, p.y, p.z]);
            assert!(f.abs() <= 1e-10 * size.max(1.0), "{uv:?}: {f} of {size}");
            let n = s.normal(uv, [scx_nurbs::Approach::Above; 2]).unwrap();
            let q = p + *n * 0.05;
            let (g, _, size) = form.value([q.x, q.y, q.z]);
            assert!(g.abs() > 1e-6 * size, "{uv:?} off: {g} of {size}");
        }
    }
    form
}

#[test]
fn a_cylinder_sphere_and_torus_have_forms_of_their_degrees() {
    let f = frame();
    let cyl = Surface::Cylinder(Cylinder::new(f, mm(1.5), Sense::Forward).unwrap());
    let e = Extent2d::from_bounds(0.0, -1.0, 3.0, 2.0).unwrap();
    fits(&cyl, &e, 2);
    let sph = Surface::Sphere(Sphere::new(f, mm(0.8), Sense::Forward).unwrap());
    fits(&sph, &Extent2d::from_bounds(0.1, 0.2, 0.9, 0.8).unwrap(), 2);
    let tor = Surface::Torus(Torus::new(f, mm(3.0), mm(1.25), Sense::Forward).unwrap());
    fits(
        &tor,
        &Extent2d::from_bounds(0.05, 0.1, 0.7, 0.9).unwrap(),
        4,
    );
}

/// A plane's form is of degree 1.
#[test]
fn a_plane_has_a_form_of_degree_one() {
    let p = Surface::Plane(scx_surface::Plane::new(frame()));
    fits(&p, &Extent2d::from_bounds(-1.0, -2.0, 3.0, 1.0).unwrap(), 1);
}

/// The NURBS image of the whole turn of a cylinder of radius `r` about `f`'s z axis, from
/// `z = -h` to `h`, with its extent (the knots').
fn nurbs_tube(f: Frame, r: f64, h: f64) -> (Surface, Extent2d) {
    let c = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
    let turn = c.domain().u.period().unwrap();
    let n = c
        .to_nurbs(&Extent2d::from_bounds(0.0, -h, turn, h).unwrap())
        .unwrap();
    let (u0, u1) = n.knot_vector(scx_nurbs_surface::ParamAxis::U).ends();
    let (v0, v1) = n.knot_vector(scx_nurbs_surface::ParamAxis::V).ends();
    (
        Surface::Nurbs(std::sync::Arc::new(n)),
        Extent2d::from_bounds(u0, v0, u1, v1).unwrap(),
    )
}

/// A NURBS tube closes across `u` over its whole turn: the field path reads its extent's
/// width there as a period, as it reads an analytic cylinder's; it does not close across
/// `v`, and a part of the turn does not close.
#[test]
fn a_whole_nurbs_tube_has_its_extent_as_a_period() {
    let (t, e) = nurbs_tube(frame(), 1.5, 2.0);
    let [pu, pv] = periods(&t, &e, 1e-9);
    assert_eq!(pu, Some(e.x_max() - e.x_min()));
    assert_eq!(pv, None);
    let half = Extent2d::from_bounds(
        e.x_min(),
        e.y_min(),
        0.5 * (e.x_min() + e.x_max()),
        e.y_max(),
    )
    .unwrap();
    assert_eq!(periods(&t, &half, 1e-9), [None, None]);
}

/// Two crossing NURBS tubes (the bicylinder of radii 2 and 1.5): `intersect` proves
/// their two loops, one of which crosses both tubes' seams at one point (refused until row PF8339,
/// which closed it on the wrong side of one), and the Sampled tier's trace, asked itself
/// since the proof stands before it, follows them against the quadric fitted to one, cut at its
/// seam. Both answers are the two loops
/// whole. Every branch's samples lie on both tubes within its bound, and the
/// image of each pcurve within its side's bound (on the field side too: its uv is read
/// across the seam, not jumping a turn).
#[test]
fn crossing_nurbs_tubes_are_traced_against_a_fitted_quadric() {
    let pipe = nurbs_tube(
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        2.0,
        6.0,
    );
    let branch = nurbs_tube(
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        )
        .unwrap(),
        1.5,
        6.0,
    );
    let res = scx_num::units::Resolution::new(mm(1e-6)).unwrap();
    let acc = [scx_num::units::Accuracy::ZERO; 2];
    let stop = scx_num::budget::Stop::new();
    let mut budget = scx_num::budget::Budget::unlimited();
    let (a, b) = (&pipe, &branch);
    let proved = intersect(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc,
        res,
        res.approx(),
        &mut budget,
        &stop,
    )
    .unwrap();
    two_loops_of_the_tubes(&proved, [a, b], res.approx().mm());
    // the Sampled tier answers by the same proof, and owes no fitted form
    let (same, owed) = intersect_sampled(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc,
        res,
        res.approx(),
        &mut budget,
        &stop,
    )
    .unwrap();
    assert_eq!(owed, None);
    assert_eq!(same, proved);
    let fitted = trace(
        [&a.0, &b.0],
        [&a.1, &b.1],
        acc,
        res,
        res.approx(),
        false,
        &mut budget,
        &stop,
    );
    let Ok(Some(Formed::Whole(t))) = fitted else {
        panic!("no fitted answer");
    };
    two_loops_of_the_tubes(&t, [a, b], res.approx().mm());
}

/// `t`'s branches on both `tubes` within their bounds (at most `most`), and together the two loops
/// once each: on either side of `x = 0`, `(+-sqrt(4 - y^2), y, z)` with `y^2 + z^2 = 1.5^2`.
fn two_loops_of_the_tubes(t: &Traced, tubes: [&(Surface, Extent2d); 2], most: f64) {
    let mut long = [0.0; 2];
    for br in &t.branches {
        let bound = br.certificate.curve.to_surfaces().mm();
        assert!(bound <= most, "{bound}");
        let (lo, hi) = br.curve.knot_vector().ends();
        let mut last: Option<Point3> = None;
        for i in 0..=64 {
            let s = lo + (hi - lo) * f64::from(i) / 64.0;
            let [x, y, z] = br.curve.point(s, scx_nurbs::Approach::Above).unwrap();
            let p = Point3::new(x, y, z);
            long[usize::from(x < 0.0)] += last.replace(p).map_or(0.0, |q| q.distance(p));
            assert!((fmath::hypot(x, y) - 2.0).abs() <= bound + 1e-12, "{s}");
            assert!((fmath::hypot(y, z) - 1.5).abs() <= bound + 1e-12, "{s}");
            for (k, side) in tubes.iter().enumerate() {
                let OnSurface::Within(reach) = br.certificate.on_surface[k] else {
                    panic!("{br:?}");
                };
                let img = side.0.point(br.pcurves[k].point(s));
                let d = fmath::hypot(fmath::hypot(img.x - x, img.y - y), img.z - z);
                assert!(d <= reach.mm() + 1e-12, "{k} {s} {d} {reach:?}");
            }
        }
    }
    let at = |i: u32| {
        let (sn, cs) = fmath::sin_cos(core::f64::consts::TAU * f64::from(i) / 4096.0);
        let y = 1.5 * sn;
        Point3::new((4.0 - y * y).sqrt(), y, 1.5 * cs)
    };
    let once: f64 = (0..4096).map(|i| at(i).distance(at(i + 1))).sum();
    for l in long {
        assert!((l - once).abs() < 5e-3 * once, "{long:?} of {once}");
    }
}

fn bezier(du: usize, dv: usize, points: Vec<[f64; 3]>) -> (Surface, Extent2d) {
    let knots = |d: usize| {
        let mut k = vec![0.0; d + 1];
        k.extend(vec![1.0; d + 1]);
        scx_nurbs::KnotVector::new(d, k).unwrap()
    };
    let net = scx_nurbs_surface::Net::new(du + 1, dv + 1, points).unwrap();
    let s = scx_nurbs_surface::NurbsSurface::new(knots(du), knots(dv), net, None).unwrap();
    let e = s.domain();
    (Surface::Nurbs(std::sync::Arc::new(s)), e)
}

/// A touch traced against a fitted form lies on both patches, as a curve does since "ssi
/// port slice 16 as built". The paraboloid `z = (x^2 + y^2) / 2` over `x` in `[-1/2, 1/2]`
/// and `y` from the bulging side `y = 0.008 u (1 - u)` (`x = u - 1/2`) to `1/2` (a Bezier
/// patch of degrees (4, 2), exact in rationals), against the bowl `z = -(x^2 + y^2) / 2` over
/// `[-1/2, 1/2]^2`: the paraboloid's form touches the bowl at the origin, 0.002 past the
/// patch's side but inside its box. Before, that touch was answered at the origin, 0.002
/// from the patch; each touch must now lie on both patches within the tolerance.
#[test]
fn a_touch_against_a_fitted_form_lies_on_both_patches() {
    let side = vec![
        [-0.5, 0.0, 0.125],
        [-0.5, 0.25, 0.125],
        [-0.5, 0.5, 0.25],
        [-0.25, 0.002, 0.0],
        [-0.25, 0.251, 0.0005],
        [-0.25, 0.5, 0.125],
        [0.0, 0.0026666666666666666, -0.041661333333333335],
        [0.0, 0.25133333333333335, -0.041],
        [0.0, 0.5, 0.08333333333333333],
        [0.25, 0.002, 0.0],
        [0.25, 0.251, 0.0005],
        [0.25, 0.5, 0.125],
        [0.5, 0.0, 0.125],
        [0.5, 0.25, 0.125],
        [0.5, 0.5, 0.25],
    ];
    let xs = [-0.5, 0.0, 0.5];
    let zs = [0.125, -0.125, 0.125];
    let bowl: Vec<[f64; 3]> = (0..3)
        .flat_map(|i| (0..3).map(move |j| [xs[i], xs[j], -zs[i] - zs[j]]))
        .collect();
    let (a, ea) = bezier(4, 2, side);
    let (b, eb) = bezier(2, 2, bowl);
    let acc = scx_num::units::Accuracy::new(mm(4e-5)).unwrap();
    let res = scx_num::units::Resolution::new(mm(1e-5)).unwrap();
    let stop = scx_num::budget::Stop::new();
    for (s, se, o, oe) in [(&a, &ea, &b, &eb), (&b, &eb, &a, &ea)] {
        let mut budget = scx_num::budget::Budget::new(10_000_000);
        let got = trace(
            [s, o],
            [se, oe],
            [acc, acc],
            res,
            mm(5e-6),
            true,
            &mut budget,
            &stop,
        )
        .unwrap();
        let Some(Formed::Whole(t)) = got else {
            continue;
        };
        for touch in &t.touches {
            for (surface, extent) in [(s, se), (o, oe)] {
                let inv = surface
                    .invert(touch.point, None, Some(extent), &mut budget, &stop)
                    .unwrap();
                let inside = matches!(inv, scx_num::invert::Inversion::Inside(_));
                let d = inv.into_foot().distance;
                assert!(inside && d <= 4e-5, "{touch:?}: {d} from a patch");
            }
        }
    }
}

/// The strided rows a fit reads first (SD48) have the bits of every cell's rows taken a
/// stride at a time, at each degree, on a patch of many cells (a NURBS torus, its knots
/// refined: stride above one): the cells holding them are raised a degree short, each row's
/// coefficient of the last product read alone. And the fit still finds the torus's form.
#[test]
fn the_strided_rows_read_alone_are_every_cells_rows_a_stride_apart() {
    let f = frame();
    let tor = Surface::Torus(Torus::new(f, mm(3.0), mm(1.25), Sense::Forward).unwrap());
    let e = Extent2d::from_bounds(0.05, 0.1, 0.7, 0.9).unwrap();
    let n = tor.to_nurbs(&e).unwrap();
    let ks: Vec<f64> = (1..6).map(|k| f64::from(k) / 6.0 + 0.013).collect();
    let refined =
        |n: &scx_nurbs_surface::NurbsSurface<3>, axis| -> scx_nurbs_surface::NurbsSurface<3> {
            let (a, b) = n.knot_vector(axis).ends();
            ks.iter().fold(n.clone(), |m, k| {
                m.insert_knot(axis, a + (b - a) * k, 1).unwrap()
            })
        };
    let n = refined(
        &refined(&n, scx_nurbs_surface::ParamAxis::U),
        scx_nurbs_surface::ParamAxis::V,
    );
    let (u0, u1) = n.knot_vector(scx_nurbs_surface::ParamAxis::U).ends();
    let (v0, v1) = n.knot_vector(scx_nurbs_surface::ParamAxis::V).ends();
    let s = Surface::Nurbs(std::sync::Arc::new(n));
    let e = Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
    for degree in 1..=4 {
        let (some, every, stride) = Fitter::strided_both_ways(&s, &e, degree).unwrap();
        assert!(stride > 1, "degree {degree}: stride {stride}");
        assert_eq!(some.len(), every.len());
        for (a, b) in some.iter().zip(&every) {
            assert_eq!(a.len(), b.len(), "degree {degree}");
            for (x, y) in a.iter().zip(b) {
                assert_eq!(x.to_bits(), y.to_bits(), "degree {degree}: {x} vs {y}");
            }
        }
    }
    fits(&s, &e, 4);
}

/// A fitted form's touches are the answer where they hold every start the sides leave, though
/// the sides' own reading finds fewer (row PF7324). The whole NURBS tube of radius 2 along `x`,
/// and over it the patch `z = 2 + c x^2 (1/2 - x)` on `[-1/2, 1/2]^2`, which stands on the tube at
/// `(0, 0, 2)` and at `(1/2, 0, 2)` on its side and off it elsewhere: `z - 2 >= 0`, and the tube
/// is under `z = 2` away from `y = 0`.
#[test]
fn a_fitted_form_s_touches_are_kept_past_the_sides_reading() {
    let axis = Frame::new(
        Point3::new(-1.5, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let (tube, over) = nurbs_tube(axis, 2.0, 3.0);
    let res = scx_num::units::Resolution::new(mm(1e-6)).unwrap();
    let acc = [scx_num::units::Accuracy::new(mm(1e-6)).unwrap(); 2];
    let stop = scx_num::budget::Stop::new();
    for c in [1.0, 0.1, 0.01] {
        // The cubic's control points: the blossom of x^2 (1/2 - x) at the ends' mixes.
        let points = [-0.5, -1.0 / 6.0, 1.0 / 6.0, 0.5]
            .into_iter()
            .zip([0.25, -1.0 / 6.0, 1.0 / 12.0, 0.0])
            .flat_map(|(x, z)| [-0.5, 0.5].map(|y| [x, y, 2.0 + c * z]))
            .collect();
        let (sheet, all) = bezier(3, 1, points);
        for (s, se, o, oe) in [(&tube, &over, &sheet, &all), (&sheet, &all, &tube, &over)] {
            let mut budget = scx_num::budget::Budget::unlimited();
            let (t, owed) =
                intersect_sampled(s, se, o, oe, acc, res, mm(1e-3), &mut budget, &stop).unwrap();
            assert_eq!(owed, Some(scx_num::cert::Owed::FittedForm));
            assert!(t.branches.is_empty() && t.coincident.is_empty(), "{t:?}");
            for x in [0.0, 0.5] {
                let at = Point3::new(x, 0.0, 2.0);
                let here = t.touches.iter().filter(|q| q.point.distance(at) <= 1e-3);
                assert_eq!(here.count(), 1, "{x}: {:?}", t.touches);
            }
        }
    }
}
