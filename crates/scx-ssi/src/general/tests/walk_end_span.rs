// Written for solidcorex. Apache-2.0.
//! Row PF8586: a closed form's walk cut at a side of an extent where it has a vertex already. A
//! disc `r 50`, 20 high, is rounded `r 20`: the round is the quarter `v` in `[0, 1/4]` of a torus
//! `(30, 20)` about the disc's bottom, and an upright bite about a point of the rim cuts it from
//! the bottom up and back. At bites of 16.28 and 16.6 the walk had a vertex on the bottom to a
//! rounding, the cut put another 7e-15 from it, and the branch began with a span of that length.
//! The windows are the ones the blend asks in, bit for bit: the wall's ends on the bottom.

use core::f64::consts::PI;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Surface, Torus};

use super::super::{CurveBound, intersect};
use super::mm;
use crate::SsiError;

fn upright(x: f64, y: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

#[test]
fn a_walk_cut_where_it_has_a_vertex_ends_on_no_span_of_a_rounding() {
    let round =
        Surface::Torus(Torus::new(upright(0.0, 0.0), mm(30.0), mm(20.0), Sense::Forward).unwrap());
    let asked = [
        (
            16.28,
            [-0.275_022_578_401_195_54, 1.224_979_421_950_609_4],
            [25.896_264_346_484_102, 71.425_186_366_450_46],
        ),
        (
            16.6,
            [-0.275_022_578_724_524_3, 1.224_979_424_962_270_5],
            [26.464_620_482_785_435, 72.775_077_969_250_82],
        ),
    ];
    for (b, u, w) in asked {
        let wall = Surface::Cylinder(
            Cylinder::new(
                upright(49.471_238_414_780_3, -7.252_349_254_411_682),
                mm(b),
                Sense::Forward,
            )
            .unwrap(),
        );
        let quarter =
            Extent2d::from_bounds(u[0], -0.062_501, u[1], 0.312_501_000_000_000_03).unwrap();
        let whole = Extent2d::from_bounds(
            w[0],
            -2.000_000_000_000_000_4e-300,
            w[1],
            20.000_000_000_000_007,
        )
        .unwrap();
        let t = intersect(
            &round,
            &quarter,
            &wall,
            &whole,
            [Accuracy::ZERO; 2],
            Resolution::new(mm(1e-5)).unwrap(),
            mm(5e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(!t.branches.is_empty(), "b {b}");
        for branch in &t.branches {
            // The parameter is the chords' length, so a knot span is as long as its chord.
            for w in branch.curve.knots().windows(2) {
                let long = w[1] - w[0];
                assert!(long == 0.0 || long > 1e-9, "b {b}: {w:?}");
            }
            // Every point is on both surfaces, and the bound still meets the caller's.
            let domain = branch.curve.domain();
            for i in 0..=200 {
                let x = domain.min() + domain.length() * f64::from(i) / 200.0;
                let [x, y, z] = branch.curve.point(x, Approach::Above).unwrap();
                let torus = fmath::hypot(fmath::hypot(x, y) - 30.0, z) - 20.0;
                let bite = fmath::hypot(x - 49.471_238_414_780_3, y + 7.252_349_254_411_682) - b;
                assert!(torus.abs() <= 5e-6 && bite.abs() <= 5e-6, "b {b}");
            }
            assert!(
                matches!(branch.certificate.curve, CurveBound::ToIntersection(l) if l.mm() <= 5e-6),
                "b {b}: {:?}",
                branch.certificate.curve
            );
        }
    }
}

/// Two stretches of a walk join at an extreme of the curve, both cuts of the window 9e-7 from it
/// (review 1277R): the join is a vertex of the branch. A span from cut to cut would be stated within
/// a bound that holds on one stretch only, and pass 2e-7 off the curve.
#[test]
fn a_walk_cut_close_beside_a_join_of_its_stretches_keeps_the_join() {
    let (major, minor, k, d) = (0.03, 0.01, 0.004, 0.035_999_999_999_350_2);
    let round = Surface::Torus(
        Torus::new(upright(0.0, 0.0), mm(major), mm(minor), Sense::Forward).unwrap(),
    );
    let bar = Cylinder::new(upright(d, 0.0), mm(k), Sense::Forward).unwrap();
    let [from, to] =
        [-0.000_095, 0.000_095].map(|a| bar.from_step(scx_num::vector2d::Point2::new(a, 0.0)).x);
    let t = super::super::tube::closed(
        &round,
        &Extent2d::from_bounds(-0.1, -0.1, 0.1, 0.1).unwrap(),
        &Surface::Cylinder(bar),
        &Extent2d::from_bounds(from, 0.0, to, 0.001).unwrap(),
        (5e-6, 0.0),
        2.1e-7,
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!(!t.branches.is_empty());
    // The curve in closed form, a point each 2e-10 along it.
    let curve: Vec<Point3> = (-4000..=4000)
        .map(|i| {
            let a = 5e-8 * f64::from(i);
            let (x, y) = (d + k * fmath::cos(a), k * fmath::sin(a));
            let off = fmath::hypot(x, y) - major;
            Point3::new(x, y, (minor * minor - off * off).max(0.0).sqrt())
        })
        .collect();
    for branch in &t.branches {
        let CurveBound::ToIntersection(stated) = branch.certificate.curve else {
            panic!("{:?}", branch.certificate.curve);
        };
        let domain = branch.curve.domain();
        for i in 0..=50 {
            let at = domain.min() + domain.length() * f64::from(i) / 50.0;
            let [x, y, z] = branch.curve.point(at, Approach::Above).unwrap();
            let p = Point3::new(x, y, z);
            let off = (curve.iter().map(|q| q.distance(p))).fold(f64::INFINITY, f64::min);
            assert!(
                off <= stated.mm() + 1e-9,
                "{i}: {off} off, {stated:?} stated"
            );
        }
    }
}

/// A side of the cylinder's extent 2.4e-5 past a join of two stretches (review 1279I). At `z = 2^23`
/// that is one place to the check of a curve's first poles, whose measure grows with the place, but
/// not to the bar: a branch that says it ends on the side ends there, or the closed form is declined.
#[test]
fn a_walk_far_from_the_origin_ends_on_the_side_it_names() {
    let (radius, past) = (8.0, 0.000_003);
    let angles = [PI - 0.2, PI + past];
    for z in [0.0, 8_388_608.0] {
        let at = |x: f64| {
            Frame::new(
                Point3::new(x, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap()
        };
        let round =
            Surface::Torus(Torus::new(at(0.0), mm(32.0), mm(16.0), Sense::Forward).unwrap());
        let bar = Cylinder::new(at(40.0), mm(radius), Sense::Forward).unwrap();
        let [from, to] = angles.map(|a| bar.from_step(scx_num::vector2d::Point2::new(a, 0.0)).x);
        let t = super::super::tube::closed(
            &round,
            &Extent2d::from_bounds(-0.1, 0.1, 0.1, 0.4).unwrap(),
            &Surface::Cylinder(bar),
            &Extent2d::from_bounds(from, -2_097_152.0, to, 2_097_152.0).unwrap(),
            (5e-6, 0.0),
            5e-6,
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap();
        let Some(t) = t else {
            assert!(z > 0.0, "declined at the origin");
            continue;
        };
        assert_eq!(t.branches.len(), 1, "z {z}");
        for branch in &t.branches {
            let domain = branch.curve.domain();
            let ends = [domain.min(), domain.max()]
                .map(|x| branch.curve.point(x, Approach::Above).unwrap());
            // Each side is an upright line of the cylinder: the least distance of an end from it.
            for a in angles {
                let line = [40.0 + radius * fmath::cos(a), radius * fmath::sin(a)];
                let off = (ends
                    .iter()
                    .map(|[x, y, _]| fmath::hypot(x - line[0], y - line[1])))
                .fold(f64::INFINITY, f64::min);
                assert!(off <= 5e-6, "z {z}, side {a}: {off} off");
            }
        }
    }
}

/// Reading the spans against the extents is charged and polled, also where they hold nothing: a
/// budget one unit short of a window late on the walk, and a stop, end the closed form with their
/// own refusals and not as a pair that is another method's. Whole turns have no side to read.
#[test]
fn a_clip_ends_with_its_budget_and_its_stop() {
    let ring =
        Surface::Torus(Torus::new(upright(0.0, 0.0), mm(12.0), mm(2.0), Sense::Forward).unwrap());
    let rod = Cylinder::new(upright(9.3, 0.0), mm(4.7), Sense::Forward).unwrap();
    let ask = |angles: [f64; 2], budget: &mut Budget, stop: &Stop| {
        let [from, to] = angles.map(|a| rod.from_step(scx_num::vector2d::Point2::new(a, 0.0)).x);
        super::super::tube::closed(
            &ring,
            &Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
            &Surface::Cylinder(rod),
            &Extent2d::from_bounds(from, -5.0, to, 5.0).unwrap(),
            (5e-6, 0.0),
            5e-6,
            budget,
            stop,
        )
    };
    let set = Stop::new();
    set.set();
    // the wall runs in the hole from 2.3 to 4: the last window holds nothing
    for (angles, branches) in [([0.6, 0.6001], 2), ([5.6, 5.6001], 2), ([3.0, 3.0001], 0)] {
        let mut ample = Budget::new(10_000_000);
        let t = ask(angles, &mut ample, &Stop::new()).unwrap().unwrap();
        assert_eq!(t.branches.len(), branches, "{angles:?}");
        let used = ample.used();
        assert!(used > 1_000, "{used}");
        assert!(matches!(
            ask(angles, &mut Budget::new(used - 1), &Stop::new()),
            Err(SsiError::Budget(_))
        ));
        let mut none = Budget::new(10_000_000);
        assert!(matches!(
            ask(angles, &mut none, &set),
            Err(SsiError::Stopped)
        ));
        assert_eq!(none.used(), 0);
    }
}
