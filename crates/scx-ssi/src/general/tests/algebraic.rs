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
use super::super::feet::{Feet, Meter, as_net};
use super::super::field::{periods, trace_by};
use super::super::implicit::Implicit;
use super::super::march::Rule;
use super::super::{OnSurface, Survey, Traced, intersect, intersect_sampled};
use crate::error::SsiError;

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

/// The NURBS image of the part of a cylinder of radius `r` about the line along z through
/// `(x, 0)`, over the arc `turn` (its length over `r`) from the direction at the angle `from`, `z`
/// within `h` of 0.
fn tube_part(x: f64, r: f64, from: f64, turn: [f64; 2], h: f64) -> (Surface, Extent2d) {
    let (sn, cs) = fmath::sin_cos(from);
    let f = Frame::new(
        Point3::new(x, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(cs, sn, 0.0),
    )
    .unwrap();
    let c = Surface::Cylinder(Cylinder::new(f, mm(r), Sense::Forward).unwrap());
    let n = c
        .to_nurbs(&Extent2d::from_bounds(turn[0] * r, -h, turn[1] * r, h).unwrap())
        .unwrap();
    let e = n.domain();
    (Surface::Nurbs(std::sync::Arc::new(n)), e)
}

/// Two long tubes held as nets that touch along a straight line, inside both and along the side of
/// one, are answered by a branch of a few points there (once one every few micrometres: the
/// chords were spaced for the bend across the line).
#[test]
fn a_straight_touch_of_two_long_tubes_takes_a_few_points() {
    let res = scx_num::units::Resolution::new(mm(1e-6)).unwrap();
    let wall = tube_part(0.0, 2.0, -1.0, [0.1, 1.9], 30.0);
    // The other's place on the line: inside its part, then on its side.
    for at in [0.6, 0.0] {
        let round = tube_part(2.7, 0.7, core::f64::consts::PI - at, [0.0, 1.2], 30.0);
        for [a, b] in [[&wall, &round], [&round, &wall]] {
            let got = trace(
                [&a.0, &b.0],
                [&a.1, &b.1],
                [scx_num::units::Accuracy::ZERO; 2],
                res,
                res.approx(),
                true,
                &mut scx_num::budget::Budget::unlimited(),
                &scx_num::budget::Stop::new(),
            );
            let Ok(Some(Formed::Whole(t))) = got else {
                panic!("{at}: no fitted answer");
            };
            let [br] = &t.branches[..] else {
                panic!("{at}: {} branches", t.branches.len());
            };
            assert!(
                br.curve.points().len() < 32,
                "{at}: {}",
                br.curve.points().len()
            );
            let (lo, hi) = br.curve.knot_vector().ends();
            let point = |s: f64| br.curve.point(s, scx_nurbs::Approach::Above).unwrap();
            for i in 0..=64 {
                let [x, y, _] = point(lo + (hi - lo) * f64::from(i) / 64.0);
                assert!(fmath::hypot(x - 2.0, y) < 1e-6, "{at} {i}: {x} {y}");
            }
            assert!(((point(hi)[2] - point(lo)[2]).abs() - 60.0).abs() < 1e-6);
        }
    }
}

/// The NURBS image of the arc `turn` about the line along z through `(x, 0)`, from z = -3 to 3 by the
/// controls `along`.
fn uneven_tube(x: f64, r: f64, turn: [f64; 2], along: &[f64]) -> (Surface, Extent2d) {
    let half = 0.5 * (turn[1] - turn[0]);
    let w = fmath::cos(half);
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (at, r, w) in [
        (turn[0], r, 1.0),
        (turn[0] + half, r / w, w),
        (turn[1], r, 1.0),
    ] {
        for t in along {
            let z = 6.0 * t - 3.0;
            points.push([x + r * fmath::cos(at), r * fmath::sin(at), z]);
            weights.push(w);
        }
    }
    let knots = |d: usize| {
        let k = [vec![0.0; d + 1], vec![1.0; d + 1]].concat();
        scx_nurbs::KnotVector::new(d, k).unwrap()
    };
    let n = along.len();
    let points = scx_nurbs_surface::Net::new(3, n, points).unwrap();
    let weights = scx_nurbs_surface::Net::new(3, n, weights).unwrap();
    let s = scx_nurbs_surface::NurbsSurface::new(knots(2), knots(n - 1), points, Some(weights))
        .unwrap();
    let e = s.domain();
    (Surface::Nurbs(std::sync::Arc::new(s)), e)
}

/// The straight touch of two tubes, one of them held as a net whose parameter runs unevenly along
/// its axis (a cubic from one end to the other, its controls at 0, 0.05, 0.4 and 1 of the way): the
/// curve and its pcurve on each net are one point at each parameter, within 2e-5.
#[test]
fn a_straight_touch_of_a_tube_of_uneven_speed_stays_on_both_nets() {
    let res = scx_num::units::Resolution::new(mm(1e-6)).unwrap();
    let pi = core::f64::consts::PI;
    let wall = uneven_tube(0.0, 2.0, [-0.9, 0.9], &[0.0, 0.05, 0.4, 1.0]);
    let round = uneven_tube(2.7, 0.7, [pi - 0.6, pi + 0.6], &[0.0, 1.0]);
    for [a, b] in [[&wall, &round], [&round, &wall]] {
        let (t, _) = intersect_sampled(
            &a.0,
            &a.1,
            &b.0,
            &b.1,
            [scx_num::units::Accuracy::ZERO; 2],
            res,
            res.approx(),
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        )
        .unwrap();
        let [br] = &t.branches[..] else {
            panic!("{} branches", t.branches.len());
        };
        let (lo, hi) = br.curve.knot_vector().ends();
        let mut off = 0.0_f64;
        for i in 0..=64 {
            let s = lo + (hi - lo) * f64::from(i) / 64.0;
            let p = Point3::from(br.curve.point(s, scx_nurbs::Approach::Above).unwrap());
            for (side, q) in [a, b].into_iter().zip(&br.pcurves) {
                off = off.max((side.0.point(q.point(s)) - p).length());
            }
        }
        let stated = br.certificate.curve.to_surfaces().mm();
        assert!(off <= 2e-5 && stated <= 2e-5, "off {off}, stated {stated}");
    }
}

/// The search for the chords of [`a_straight_touch_of_a_tube_of_uneven_speed_stays_on_both_nets`] is
/// the caller's: a grant below what it takes ends it as out of budget, a stop as stopped. Neither is
/// taken for a bend that is not known, which would give the line another count and go on.
#[test]
fn a_short_grant_or_a_stop_ends_the_search_for_a_touch_line_s_chords() {
    use scx_num::budget::{Budget, Stop};

    let pi = core::f64::consts::PI;
    let wall = uneven_tube(0.0, 2.0, [-0.9, 0.9], &[0.0, 0.05, 0.4, 1.0]);
    let round = uneven_tube(2.7, 0.7, [pi - 0.6, pi + 0.6], &[0.0, 1.0]);
    let field = as_net(&wall.0, &wall.1);
    let feet = Feet::new((&round.0, round.1), field.as_ref(), wall.1, 1e-6);
    let search = |grant: Budget, stop: &Stop| {
        let mut budget = grant;
        let mut work = Meter {
            budget: &mut budget,
            stop,
        };
        // Along the round tube's axis, about the middle of its arc.
        let line = ([0.0, 1.0], [0.45, 0.55]);
        let got = feet.stretches(false, line, [0.0, 1.0], 1e-6, 100.0, &mut work);
        (
            got.map(|s| s.iter().map(|s| s.chords).collect::<Vec<_>>()),
            budget.used(),
        )
    };
    let go = Stop::new();
    let (whole, used) = search(Budget::unlimited(), &go);
    let whole = whole.unwrap();
    // The uneven side asks for more than one stretch, and for many boxes.
    assert!(whole.len() > 4 && used > 1000, "{whole:?}, {used}");
    assert_eq!(search(Budget::new(used), &go), (Ok(whole), used));
    for k in 0..32 {
        let grant = used * k / 32;
        let (got, spent) = search(Budget::new(grant), &go);
        assert!(matches!(got, Err(SsiError::Budget(_))), "{grant}: {got:?}");
        // Asked for before each box is read, these of one part each.
        assert_eq!(spent, grant + 1);
    }
    let stop = Stop::new();
    stop.set();
    let (got, spent) = search(Budget::unlimited(), &stop);
    assert_eq!((got, spent), (Err(SsiError::Stopped), 1));
}

/// A field side of many knot spans in the box of one piece: each read is paid for by the spans it
/// takes, and past the most one read may take none is made. The line is then spaced as where no
/// bend is proved, from the net side's own, for next to nothing.
#[test]
fn a_crowded_field_side_is_paid_for_by_its_spans_or_not_read() {
    use scx_num::budget::{Budget, Stop};

    // The unit square, in `n` spans of `u`.
    let sheet = |n: usize| {
        #[allow(clippy::cast_precision_loss)]
        let at = |i: usize| i as f64 / n as f64;
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(at));
        knots.push(1.0);
        let points = (0..=n)
            .flat_map(|i| [0.0, 1.0].map(|v| [at(i), v, 0.0]))
            .collect();
        let s = scx_nurbs_surface::NurbsSurface::<3>::new(
            scx_nurbs::KnotVector::new(1, knots).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(n + 1, 2, points).unwrap(),
            None,
        )
        .unwrap();
        Surface::Nurbs(std::sync::Arc::new(s))
    };
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let net = sheet(1);
    let search = |n: usize, blind: f64, grant: u64, stop: &Stop| {
        let field = as_net(&sheet(n), &whole);
        let feet = Feet::new((&net, whole), field.as_ref(), whole, 1e-6);
        let mut budget = Budget::new(grant);
        let mut work = Meter {
            budget: &mut budget,
            stop,
        };
        let line = ([0.0, 1.0], [0.0, 1.0]);
        let got = feet.stretches(true, line, [0.0, 1.0], 1e-6, blind, &mut work);
        (
            got.map(|s| s.iter().map(|s| s.chords).collect::<Vec<_>>()),
            budget.used(),
        )
    };
    let go = Stop::new();
    let read = [1, 16, 256].map(|n| {
        let (got, used) = search(n, 1.0, u64::MAX, &go);
        // Proved flat: one chord.
        assert_eq!(got, Ok(vec![1]), "{n}");
        used
    });
    assert!(read[1] >= 8 * read[0] && read[2] >= 8 * read[1], "{read:?}");
    for n in [257, 1024, 4096] {
        // `sqrt(1 / (4 * 1e-6))` chords, and one unit for each of the parts asked about.
        let (got, used) = search(n, 1.0, u64::MAX, &go);
        let chords: usize = got.unwrap().iter().sum();
        assert!((500..=505).contains(&chords), "{n}: {chords}");
        assert!(used <= 5, "{n}: {used}");
        assert_eq!(search(n, 1e-6, 1, &go), (Ok(vec![1]), 1), "{n}");
        assert!(matches!(search(n, 1.0, 0, &go).0, Err(SsiError::Budget(_))));
    }
    // A short grant ends before the read it does not buy.
    for grant in (0..read[2]).step_by(7) {
        let (got, used) = search(256, 1.0, grant, &go);
        assert!(matches!(got, Err(SsiError::Budget(_))), "{grant}: {got:?}");
        assert!(used <= grant + 256, "{grant}: {used}");
    }
    let stop = Stop::new();
    stop.set();
    for n in [256, 4096] {
        assert_eq!(search(n, 1.0, u64::MAX, &stop), (Err(SsiError::Stopped), 1));
    }
}

/// The same pair whole: a grant short of what it takes is out of budget wherever it runs out, its
/// vertices' feet included, and is no refusal another method answers.
#[test]
fn a_touch_of_uneven_speed_at_a_short_grant_is_out_of_budget() {
    use scx_num::budget::{Budget, Stop};

    let res = scx_num::units::Resolution::new(mm(1e-6)).unwrap();
    let pi = core::f64::consts::PI;
    let wall = uneven_tube(0.0, 2.0, [-0.9, 0.9], &[0.0, 0.05, 0.4, 1.0]);
    let round = uneven_tube(2.7, 0.7, [pi - 0.6, pi + 0.6], &[0.0, 1.0]);
    let fitted = |budget: &mut Budget| {
        trace(
            [&wall.0, &round.0],
            [&wall.1, &round.1],
            [scx_num::units::Accuracy::ZERO; 2],
            res,
            res.approx(),
            true,
            budget,
            &Stop::new(),
        )
    };
    let mut all = Budget::unlimited();
    assert!(matches!(fitted(&mut all), Ok(Some(Formed::Whole(_)))));
    let used = all.used();
    assert!(matches!(
        fitted(&mut Budget::new(used)),
        Ok(Some(Formed::Whole(_)))
    ));
    for k in 0..64 {
        let grant = used * k / 64;
        let got = fitted(&mut Budget::new(grant));
        assert!(matches!(got, Err(SsiError::Budget(_))), "{grant} of {used}");
    }
}

/// A sheet that touches a tube along a line and crosses it along another, both from one point on its
/// side and 1 in 200 apart, is not answered by the fitted trace. The surfaces are first more than the
/// tolerance apart at `y = 0.0175`, that far from both crossings (`y = 0` and nearly `y = (z + 10) / 200`), and
/// runs from there would lie up to 6.1e-6 off a surface. A Boolean takes 5e-6 (half its zone) and solves
/// anything looser for the crossing, which does not reach that point. The march answers the
/// pair (`scx-make`'s `parting_touch_line` cuts one with the other). It is refused at the node the runs
/// would leave, where the touch line of a floor in a large square ends, and for nothing before that.
#[test]
fn a_touch_line_that_parts_into_two_crossings_is_left_to_the_march() {
    let res = scx_num::units::Resolution::new(mm(1e-5)).unwrap();
    let tube = tube_part(0.0, 10.0, -core::f64::consts::PI, [2.5, 3.8], 12.0);
    // `x = 10 - 0.03 y^2 - 1e-4 y (z + 10)`, `y` from -1 to 3 as a cubic, `z` from -10 to 10: on the
    // tube at `y = 0` and, to second order in `y`, at `y = (z + 10) / 200` (at `z = 10`: 0.0999937508592).
    let depth = |y: f64, yy: f64, z: f64| 10.0 - 0.03 * yy - 1e-4 * y * (z + 10.0);
    let points = [
        (-1.0, 1.0),
        (1.0 / 3.0, -5.0 / 3.0),
        (5.0 / 3.0, 1.0),
        (3.0, 9.0),
    ]
    .into_iter()
    .flat_map(|(y, yy)| [-10.0, 10.0].map(|z| [depth(y, yy, z), y, z]))
    .collect();
    let sheet = bezier(3, 1, points);
    for (f, [a, b]) in [(1, [&tube, &sheet]), (0, [&sheet, &tube])] {
        let got = trace(
            [&a.0, &b.0],
            [&a.1, &b.1],
            [scx_num::units::Accuracy::ZERO; 2],
            res,
            res.approx(),
            true,
            &mut scx_num::budget::Budget::unlimited(),
            &scx_num::budget::Stop::new(),
        );
        assert!(matches!(got, Ok(None)));

        // The same trace against the sheet's form, with its refusal.
        let mut fitter = Fitter::new(&sheet.0, &sheet.1).unwrap();
        let form = (0..8).find_map(|_| fitter.next()).unwrap();
        let form = Implicit::fitted(form, &sheet.0, &sheet.1).unwrap();
        let acc = [scx_num::units::Accuracy::ZERO; 2];
        let mut budget = scx_num::budget::Budget::unlimited();
        let stop = scx_num::budget::Stop::new();
        let survey = Survey::new(&a.0, &a.1, &b.0, &b.1, acc, res, &mut budget, &stop).unwrap();
        let found = survey.candidates();
        let got = trace_by(
            found,
            [&a.0, &b.0],
            [&a.1, &b.1],
            Some((f, form)),
            (found.floor(), res.approx().mm()),
            &[],
            Rule::CERTIFIED,
            None,
            &mut budget,
            &stop,
        );
        let Err(SsiError::Unresolved { at, size }) = got else {
            panic!("{f}: not refused");
        };
        assert!((size.mm() - 1e-5).abs() < 1e-9, "{f}: {size:?}");
        assert!(
            (at.y - 0.0175).abs() < 1e-4 && at.z.abs() < 9.0,
            "{f}: {at:?}"
        );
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

/// Two bowls that touch at one point, traced against a fitted form at every grant below what they
/// take. The first charge a grant does not buy ends the trace, one unit past it: a touch whose foot
/// is not paid for is not taken for one that is no isolated contact, which the valleys are asked about.
#[test]
fn a_touch_at_a_short_grant_leaves_at_the_first_charge_not_bought() {
    use scx_num::budget::{Budget, Stop};

    let res = scx_num::units::Resolution::new(mm(1e-6)).unwrap();
    // `(t - c)^2` over `[-1, 1]` as a quadratic.
    let square = |c: f64| [(1.0 + c) * (1.0 + c), c * c - 1.0, (1.0 - c) * (1.0 - c)];
    let bowl = |up: f64| {
        let points = (0..3_u8)
            .flat_map(|i| (0..3_u8).map(move |j| (i, j)))
            .map(|(i, j)| {
                let z = square(0.1)[usize::from(i)] + square(-0.2)[usize::from(j)];
                [f64::from(i) - 1.0, f64::from(j) - 1.0, up * z]
            })
            .collect();
        bezier(2, 2, points)
    };
    let (a, b) = (bowl(1.0), bowl(-1.0));
    let run = |mut budget: Budget| {
        let got = trace(
            [&a.0, &b.0],
            [&a.1, &b.1],
            [scx_num::units::Accuracy::ZERO; 2],
            res,
            res.approx(),
            true,
            &mut budget,
            &Stop::new(),
        );
        (got, budget.used())
    };
    let (got, used) = run(Budget::unlimited());
    let Ok(Some(Formed::Whole(t))) = got else {
        panic!("not answered");
    };
    assert_eq!((t.touches.len(), t.branches.len()), (1, 0));
    assert!(used > 50, "{used}");
    for grant in 0..used {
        let (got, spent) = run(Budget::new(grant));
        assert!(matches!(got, Err(SsiError::Budget(_))), "{grant}");
        assert_eq!(spent, grant + 1);
    }
}
