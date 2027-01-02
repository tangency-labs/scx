// Written for solidcorex. Apache-2.0.
//! The least width of a point set ([`least_width`]): closed forms, and small random sets against a
//! list of every way a least width can face (square to two differences of points, or along one).

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::f64::consts::{FRAC_PI_4, TAU};

use scx_algo::geom::least_width::{Facing, LeastWidth, NoWidth, least_width};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

const NEAR: f64 = 1e-10;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap()
}

fn ask(points: &[Point3], normal: UnitVec3, facing: Facing) -> LeastWidth {
    let w = least_width(
        points,
        normal,
        facing,
        NEAR,
        &mut Budget::new(4_000_000),
        &Stop::new(),
    );
    let w = w.unwrap();
    let besides = if facing == Facing::Any { 4.0 } else { 7.0 };
    assert!(
        w.at_least <= w.width
            && w.width - w.at_least <= NEAR.max(2.0 * w.rounding) + besides * w.rounding
    );
    // the planes given do hold the points
    let far = points
        .iter()
        .map(|q| (*q - w.middle).dot(*w.normal).abs())
        .fold(0.0, f64::max);
    let middle = 2.0 * f64::EPSILON * w.middle.max_dimension();
    assert!(far <= 0.5 * w.width + w.rounding + middle, "{far} {w:?}");
    w
}

fn is(w: LeastWidth, truth: f64) {
    let slack = 1e-15 * truth;
    assert!(
        w.at_least <= truth + slack && truth <= w.width + slack,
        "{truth}: {w:?}"
    );
}

fn random(seed: &mut u64) -> f64 {
    *seed = seed
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    (*seed >> 33) as f64 / (1_u64 << 30) as f64 - 1.0
}

fn cloud(seed: &mut u64, count: usize, size: [f64; 3]) -> Vec<Point3> {
    let mut one = |s: f64| s * random(seed);
    (0..count)
        .map(|_| p(one(size[0]), one(size[1]), one(size[2])))
        .collect()
}

fn width(points: &[Point3], n: Vec3) -> f64 {
    let at = points.iter().map(|q| (*q - points[0]).dot(n));
    let (lo, hi) = at.fold((0.0_f64, 0.0_f64), |(l, h), x| (l.min(x), h.max(x)));
    hi - lo
}

fn differences(points: &[Point3]) -> Vec<Vec3> {
    let mut out = Vec::new();
    for (i, a) in points.iter().enumerate() {
        out.extend(points[..i].iter().map(|b| *a - *b));
    }
    out
}

/// The least of the widths square to two differences: one of them is the least of all.
fn free_truth(points: &[Point3]) -> f64 {
    let d = differences(points);
    let mut least = f64::INFINITY;
    for (i, a) in d.iter().enumerate() {
        for b in &d[..i] {
            if let Some(n) = a.cross(*b).normalized() {
                least = least.min(width(points, *n));
            }
        }
    }
    least
}

/// The least width of the ways at the angle of `n` to `axis`: where two differences are as long
/// along the way, or where one is shortest.
fn turned_truth(points: &[Point3], n: UnitVec3, axis: UnitVec3) -> f64 {
    let (along, x) = (
        n.dot(*axis),
        (*n - *axis * n.dot(*axis)).normalized().unwrap(),
    );
    let aside = (1.0 - along * along).sqrt();
    let y = axis.cross(*x);
    let mut least = f64::INFINITY;
    let mut met = |angle: f64| {
        let way = *axis * along + (*x * angle.cos() + y * angle.sin()) * aside;
        least = least.min(width(points, way));
    };
    let read = |d: &Vec3| [along * d.dot(*axis), aside * d.dot(*x), aside * d.dot(y)];
    let mut d: Vec<[f64; 3]> = differences(points).iter().map(read).collect();
    d.extend(d.clone().iter().map(|r| r.map(|x| -x)));
    for (i, a) in d.iter().enumerate() {
        met((-a[2]).atan2(-a[1]));
        for b in &d[..i] {
            let [h, u, v] = [0, 1, 2].map(|k| a[k] - b[k]);
            let (size, at) = (u.hypot(v), v.atan2(u));
            if size > 0.0 && h.abs() <= size {
                let off = (-h / size).acos();
                met(at + off);
                met(at - off);
            }
        }
    }
    least
}

#[test]
fn a_box_is_as_wide_as_its_shortest_side_and_a_regular_solid_as_its_closed_form() {
    let brick: Vec<Point3> = (0..8)
        .map(|i| {
            p(
                [0.0, 9.0][i & 1],
                [0.0, 7.0][i >> 1 & 1],
                [0.0, 5.0][i >> 2],
            )
        })
        .collect();
    let w = ask(&brick, unit(1.0, 0.2, 0.1), Facing::Any);
    is(w, 5.0);
    // it is the least of all ways, not of those near the one given
    assert!(w.normal.z.abs() > 1.0 - 1e-9 && !w.tied);
    // a tetrahedron of side s: between two edges that do not meet, s / sqrt 2
    let tetra = [
        p(1.0, 1.0, 1.0),
        p(1.0, -1.0, -1.0),
        p(-1.0, 1.0, -1.0),
        p(-1.0, -1.0, 1.0),
    ];
    is(ask(&tetra, UnitVec3::Z, Facing::Any), 2.0);
    // an octahedron: between two faces
    let octa = [1.0, -1.0]
        .map(|s| [p(s, 0.0, 0.0), p(0.0, s, 0.0), p(0.0, 0.0, s)])
        .concat();
    is(ask(&octa, UnitVec3::Z, Facing::Any), 2.0 / 3.0_f64.sqrt());
}

#[test]
fn of_ways_as_narrow_the_nearest_to_the_one_given_is_answered_and_said_to_be_one_of_several() {
    let cube: Vec<Point3> = (0..8)
        .map(|i| p((i & 1) as f64, (i >> 1 & 1) as f64, (i >> 2) as f64))
        .collect();
    for (given, want) in [
        ((0.1, 0.2, 1.0), (0.0, 0.0, 1.0)),
        ((-1.0, 0.2, 0.5), (-1.0, 0.0, 0.0)),
        ((0.1, -0.9, 0.5), (0.0, -1.0, 0.0)),
    ] {
        let w = ask(&cube, unit(given.0, given.1, given.2), Facing::Any);
        is(w, 1.0);
        assert!(
            w.tied && w.normal.dot(Vec3::new(want.0, want.1, want.2)) > 1.0 - 1e-9,
            "{w:?}"
        );
    }
}

#[test]
fn a_plate_with_a_step_up_is_as_wide_as_the_planes_are_free_to_lean() {
    let plate = [
        p(0.0, 0.0, 0.0),
        p(30.0, 0.0, 0.0),
        p(30.0, 30.0, 0.4),
        p(0.0, 30.0, 0.0),
    ];
    is(ask(&plate, UnitVec3::Z, Facing::Held), 0.4);
    // turned about an axis they stand square to, they cannot lean
    is(ask(&plate, UnitVec3::Z, Facing::About(UnitVec3::Z)), 0.4);
    // free: two diagonals 0.2 apart in the middle, square to both
    let across = Vec3::new(30.0, 30.0, 0.4)
        .cross(Vec3::new(30.0, -30.0, 0.0))
        .normalized()
        .unwrap();
    is(
        ask(&plate, UnitVec3::Z, Facing::Any),
        0.4 * across.z.abs() / 2.0,
    );
}

#[test]
fn a_wall_s_points_are_as_wide_as_the_best_turn_about_the_datum_makes_them() {
    // a wall square to the datum plane z = 0, turned by 0.01 in it, its top leaning out by 0.03
    let (c, s) = (0.01_f64.cos(), 0.01_f64.sin());
    let wall: Vec<Point3> = [(0.0, 0.0), (50.0, 0.0), (0.0, 20.0), (50.0, 20.0)]
        .map(|(x, z)| (x, 0.03 * z / 20.0, z))
        .map(|(x, y, z)| p(x * c - y * s, x * s + y * c, z))
        .to_vec();
    let w = ask(&wall, UnitVec3::Y, Facing::About(UnitVec3::Z));
    is(w, 0.03);
    assert!(w.normal.z.abs() < 1e-15 && w.normal.dot(Vec3::new(-s, c, 0.0)) > 1.0 - 1e-9);
    assert!(ask(&wall, UnitVec3::Y, Facing::Held).width > 0.5);
    assert!(
        ask(&wall, UnitVec3::Y, Facing::Any).width < 1e-10,
        "free to lean it is flat"
    );
}

#[test]
fn no_way_the_planes_may_face_is_narrower() {
    let mut seed = 77;
    for round in 0..40 {
        let size = [[1.0, 1.0, 1.0], [40.0, 25.0, 0.02], [30.0, 0.5, 0.3]][round % 3];
        let points = cloud(&mut seed, 4 + round % 6, size);
        let mut any = || random(&mut seed);
        let (n, axis) = (unit(any(), any(), 1.5), unit(any(), 1.2, any()));
        is(ask(&points, n, Facing::Any), free_truth(&points));
        is(
            ask(&points, n, Facing::About(axis)),
            turned_truth(&points, n, axis),
        );
        is(ask(&points, n, Facing::Held), width(&points, *n));
        // square to the axis, as a perpendicularity zone stands
        let square = axis.cross(*n).normalized().unwrap();
        is(
            ask(&points, square, Facing::About(axis)),
            turned_truth(&points, square, axis),
        );
    }
}

#[test]
fn the_order_of_the_points_and_points_given_twice_change_no_bit() {
    let mut seed = 5;
    let points = cloud(&mut seed, 60, [20.0, 30.0, 0.05]);
    for facing in [Facing::Any, Facing::About(UnitVec3::Z), Facing::Held] {
        let normal = unit(0.1, 0.3, 1.0);
        let first = ask(&points, normal, facing);
        let mut other = points.clone();
        other.reverse();
        other.extend_from_slice(&points[7..31]);
        other.rotate_left(13);
        assert_eq!(ask(&other, normal, facing), first);
    }
}

#[test]
fn a_turned_moved_or_far_set_is_as_wide() {
    let mut seed = 9;
    let points = cloud(&mut seed, 40, [25.0, 40.0, 0.03]);
    let (n, axis) = (unit(0.02, -0.01, 1.0), unit(0.3, 1.0, 0.1));
    for facing in [Facing::Any, Facing::About(axis), Facing::Held] {
        let plain = ask(&points, n, facing);
        for (k, far) in [0.0, 300.0, 1e6].into_iter().enumerate() {
            let x = unit(1.0, 0.4 * k as f64, -0.7);
            let y = x.cross(Vec3::new(0.2, 0.1, 1.0)).normalized().unwrap();
            let z = x.cross(*y);
            let turn = |v: Vec3| *x * v.x + *y * v.y + z * v.z;
            let place = |q: &Point3| {
                let v = turn(q.to_vec());
                p(v.x + far, v.y - far, v.z + 0.5 * far)
            };
            let moved: Vec<Point3> = points.iter().map(place).collect();
            let normal = turn(*n).normalized().unwrap();
            let facing = match facing {
                Facing::About(a) => Facing::About(turn(*a).normalized().unwrap()),
                f => f,
            };
            let w = ask(&moved, normal, facing);
            // the moved points are themselves rounded, by half a double's step a coordinate
            let given = 4.0 * f64::EPSILON * (far + 100.0);
            assert!(w.at_least <= plain.width + given && plain.at_least <= w.width + given);
            assert!(
                (w.width - plain.width).abs() <= 2.0 * NEAR + given,
                "{facing:?} {far}"
            );
        }
    }
}

#[test]
fn many_points_that_could_all_decide_stay_within_a_budget() {
    // a dome of 2000 points on a shallow ball, and a whole ball of 400
    let golden = TAU * 0.618_033_988_749_894_9;
    let dome: Vec<Point3> = (0..2000)
        .map(|i| {
            let (r, a) = (20.0 * (f64::from(i) / 2000.0).sqrt(), golden * f64::from(i));
            p(r * a.cos(), r * a.sin(), (1e6 - r * r).sqrt() - 1000.0)
        })
        .collect();
    let mut budget = Budget::new(200_000);
    let w = least_width(
        &dome,
        UnitVec3::Z,
        Facing::Any,
        1e-9,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!((w.width - 0.2).abs() < 2e-3, "{w:?} for {}", budget.used());
    let ball: Vec<Point3> = (0..400)
        .map(|i| {
            let z = 1.0 - (2.0 * f64::from(i) + 1.0) / 400.0;
            let (r, a) = ((1.0 - z * z).sqrt(), golden * f64::from(i));
            p(5.0 * r * a.cos(), 5.0 * r * a.sin(), 5.0 * z)
        })
        .collect();
    let mut budget = Budget::new(2_000_000);
    let w = least_width(
        &ball,
        UnitVec3::Z,
        Facing::Any,
        1e-6,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    assert!(
        w.width < 10.0 && w.at_least > 9.8,
        "{w:?} for {}",
        budget.used()
    );
}

#[test]
fn points_that_fix_no_way_are_refused_and_a_flat_set_is_no_width_at_all() {
    let say = |points: &[Point3], facing: Facing| {
        least_width(
            points,
            UnitVec3::Z,
            facing,
            NEAR,
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
    };
    assert_eq!(say(&[], Facing::Held), Err(NoWidth::NoPoints));
    let d = unit(1.0, 2.0, -0.5);
    let row: Vec<Point3> = (0..9)
        .map(|i| p(1e3, 1e3, 1e3) + *d * f64::from(i))
        .collect();
    for points in [&row[..1], &row[..2], &row[..]] {
        assert_eq!(say(points, Facing::Any), Err(NoWidth::OnOneLine));
        assert!(say(points, Facing::Held).is_ok());
    }
    // along the axis they turn about, planes at any turn are the same to a line of points
    let post: Vec<Point3> = (0..5).map(|i| p(3.0, 4.0, f64::from(i))).collect();
    let square = least_width(
        &post,
        UnitVec3::X,
        Facing::About(UnitVec3::Z),
        NEAR,
        &mut Budget::new(1 << 20),
        &Stop::new(),
    );
    assert_eq!(square, Err(NoWidth::OnOneLine));
    assert!((say(&post, Facing::About(UnitVec3::Z)).unwrap().width - 4.0).abs() < 1e-12);
    // beside the line by far more than rounding, a point fixes the way
    let mut beside = row.clone();
    beside.push(row[4] + *unit(2.0, -1.0, 0.0) * 1e-3);
    let w = say(&beside, Facing::Any).unwrap();
    // the points are rounded to 1e-13 at 1000, and lie that far off a plane
    assert!(w.width < 1e-11 && w.at_least < 1e-12, "{w:?}");
    assert!(
        w.normal
            .dot(
                d.cross(Vec3::new(2.0, -1.0, 0.0))
                    .normalized()
                    .unwrap()
                    .as_vec()
            )
            .abs()
            > 1.0 - 1e-6
    );
}

#[test]
fn inputs_that_mean_nothing_are_refused() {
    let square = [p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.1)];
    let ask = |points: &[Point3], near: f64| {
        let mut budget = Budget::new(1 << 20);
        least_width(
            points,
            UnitVec3::Z,
            Facing::Any,
            near,
            &mut budget,
            &Stop::new(),
        )
    };
    for near in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(ask(&square, near), Err(NoWidth::Accuracy));
    }
    for x in [f64::NAN, f64::INFINITY, 1e200] {
        let bad = [square[0], square[1], p(0.0, x, 0.0)];
        assert_eq!(ask(&bad, NEAR), Err(NoWidth::NotFinite), "{x}");
    }
}

#[test]
fn a_budget_short_of_the_work_gives_the_bounds_proved_so_far_and_a_set_stop_ends_it() {
    let mut seed = 31;
    let points = cloud(&mut seed, 30, [20.0, 15.0, 0.4]);
    let turned = unit(FRAC_PI_4.cos(), FRAC_PI_4.sin(), 0.3);
    for facing in [Facing::Any, Facing::About(turned)] {
        let run = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let n = unit(0.1, 0.0, 1.0);
            (
                least_width(&points, n, facing, NEAR, &mut budget, stop),
                budget.used(),
            )
        };
        let (whole, used) = run(1 << 22, &Stop::new());
        let truth = whole.unwrap();
        assert_eq!(run(used, &Stop::new()), (whole, used));
        let mut last = 0.0;
        for limit in (0..used).step_by(1 + used as usize / 200) {
            let e = run(limit, &Stop::new()).0.unwrap_err();
            let NoWidth::Exhausted {
                at_least, at_most, ..
            } = e
            else {
                panic!("{e:?}")
            };
            assert!(
                at_least <= truth.width && truth.at_least <= at_most,
                "{limit}: {e:?}"
            );
            assert!(at_least >= last && e.kind() == ErrorKind::Exhausted);
            last = at_least;
        }
        let stop = Stop::new();
        stop.set();
        assert_eq!(run(1 << 22, &stop).0, Err(NoWidth::Stopped));
    }
}

#[test]
fn a_large_set_is_paid_for_block_by_block_before_it_is_read() {
    // a slab 50 x 50 x 2 of 100000 points
    let slab: Vec<Point3> = (0..100_000)
        .map(|i| {
            let [a, b, c] = [i % 50, i / 50 % 50, i % 3].map(f64::from);
            p(a, b, c)
        })
        .collect();
    let run = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let n = unit(0.0, 0.1, 1.0);
        let w = least_width(&slab, n, Facing::Any, 1e-6, &mut budget, stop);
        (w, budget.used())
    };
    let (w, used) = run(1 << 26, &Stop::new());
    assert!((w.unwrap().width - 2.0).abs() < 1e-5);
    // one reading of the set costs about 1600
    for limit in [0, 70, 1_000, 5_000, used - 1] {
        let (e, spent) = run(limit, &Stop::new());
        assert!(matches!(e, Err(NoWidth::Exhausted { .. })), "{limit}");
        // the block that is not paid for is counted, and not read
        assert!(spent <= limit + 2 * 100_000 / 64 + 1, "{limit}: {spent}");
    }
    let stop = Stop::new();
    stop.set();
    let (e, spent) = run(1 << 26, &stop);
    assert!(e == Err(NoWidth::Stopped) && spent <= 65, "{spent}");
}

#[test]
fn a_set_too_small_for_its_squares_is_no_narrower_than_its_bound() {
    let tiny = [p(0.0, 0.0, 0.0), p(1e-170, 0.0, 0.0), p(0.0, 0.0, 3e-170)];
    let w = ask(&tiny, UnitVec3::Z, Facing::Held);
    assert!(w.width >= 3e-170 && w.at_least == 0.0, "{w:?}");
}

#[test]
fn a_way_that_leans_by_next_to_nothing_is_searched_over_its_turns() {
    // turned by pi about z, the way (x, 0, 1) sees all three points level
    for x in [
        0.0, 1e-17, 1e-15, 3e-15, 1e-14, 1.43e-14, 1e-13, 1e-10, 1e-6, 1e-3,
    ] {
        let points = [p(1.0, 0.0, x), p(-1.0, 0.0, -x), p(0.0, 0.5, 0.0)];
        let given = unit(x, 0.0, 1.0);
        for order in [[0, 1, 2], [2, 1, 0], [1, 0, 2]] {
            let set = order.map(|i: usize| points[i]);
            let w = least_width(
                &set,
                given,
                Facing::About(UnitVec3::Z),
                1e-16,
                &mut Budget::new(1 << 20),
                &Stop::new(),
            );
            let w = w.unwrap_or_else(|e| panic!("{x}: {e:?}"));
            assert_eq!(w.at_least, 0.0, "{x}: {w:?}");
            assert!(w.width <= 6.0 * w.rounding, "{x}: {w:?}");
        }
    }
    // flat sets a little off the axis, ways leaning by as little: never above a dense walk of the turns
    let mut seed = 5;
    for lean in [1e-16, 1e-15, 1e-14, 1e-13, 1e-9, 1e-3] {
        for _ in 0..20 {
            let cloud = cloud(&mut seed, 12, [30.0, 20.0, 0.0]);
            let points: Vec<Point3> = cloud
                .iter()
                .map(|q| p(q.x, q.y, lean * (0.7 * q.x - 0.4 * q.y)))
                .collect();
            let given = unit(lean, 0.0, 1.0);
            let w = ask(&points, given, Facing::About(UnitVec3::Z));
            let spread = |turn: f64| {
                let n = unit(lean * turn.cos(), lean * turn.sin(), 1.0);
                let at = points.iter().map(|q| q.to_vec().dot(*n));
                at.clone().fold(f64::MIN, f64::max) - at.fold(f64::MAX, f64::min)
            };
            let met = (0..3600)
                .map(|i| spread(f64::from(i) * TAU / 3600.0))
                .fold(f64::MAX, f64::min);
            assert!(w.at_least <= met + 1e-14, "{lean}: {met} {w:?}");
            assert!(
                w.width <= met + NEAR + 6.0 * w.rounding,
                "{lean}: {met} {w:?}"
            );
        }
    }
}

#[test]
fn points_on_a_grid_are_as_wide_as_the_narrowest_way_however_the_bounds_round() {
    // many ways of a grid's points are as narrow, and the two bounds of one often meet to a bit
    let mut seed = 64;
    for round in 0..600 {
        let (steps, step) = [(3.0, 1.0), (40.0, 0.1), (8.0, 5.0)][round % 3];
        let mut at = || (0.5 * (random(&mut seed) + 1.0) * steps).floor() * step;
        let points: Vec<Point3> = (0..4 + round % 5).map(|_| p(at(), at(), at())).collect();
        let truth = free_truth(&points);
        // else all on one line
        if truth.is_finite() {
            is(ask(&points, UnitVec3::Z, Facing::Any), truth);
        }
        let axis = UnitVec3::X;
        if differences(&points)
            .iter()
            .any(|d| d.cross(*axis) != Vec3::ZERO)
        {
            is(
                ask(&points, UnitVec3::Z, Facing::About(axis)),
                turned_truth(&points, UnitVec3::Z, axis),
            );
        }
    }
}

/// Two equal triangles, one turned by 60 degrees and 2 above the other: several ways are as narrow.
/// The bounds of their cells differ by rounding only, and no cell is halved for that.
///
/// The points are numbers, as the last bits of a sine are the platform's and the search takes from 579
/// to 1,632 units by them and by how the triangles are turned. Here it takes 895.
#[test]
fn ways_that_are_as_narrow_by_rounding_cost_no_more_halves() {
    // half the root of 3
    const H: f64 = 0.866_025_403_784_438_6;
    let points = [
        p(1.0, 0.0, -1.0),
        p(0.5, H, 1.0),
        p(-0.5, H, -1.0),
        p(-1.0, 0.0, 1.0),
        p(-0.5, -H, -1.0),
        p(0.5, -H, 1.0),
    ];
    let mut budget = Budget::new(2_000);
    let w = least_width(
        &points,
        UnitVec3::Z,
        Facing::Any,
        1e-10,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    is(w, free_truth(&points));
}

#[test]
fn no_budget_names_a_width_that_no_planes_have() {
    // games on these have squares whose weights are rounding alone
    let sets = [
        [
            [0, 0, 0],
            [-1, 1, -1],
            [1, -1, -1],
            [-1, -1, -1],
            [-1, 0, 0],
        ],
        [[-1, -1, -1], [-1, 1, -1], [-1, 1, 1], [1, 0, 0], [1, 0, 0]],
    ];
    for set in sets {
        let points = set.map(|q| q.map(f64::from)).map(|[x, y, z]| p(x, y, z));
        let truth = free_truth(&points);
        let mut whole = false;
        for limit in 0..2000 {
            let mut budget = Budget::new(limit);
            let w = least_width(
                &points,
                UnitVec3::Z,
                Facing::Any,
                1e-3,
                &mut budget,
                &Stop::new(),
            );
            let (at_least, at_most) = match w {
                Ok(w) => (w.at_least, w.width),
                Err(NoWidth::Exhausted {
                    at_least, at_most, ..
                }) => (at_least, at_most),
                Err(e) => panic!("{limit}: {e:?}"),
            };
            assert!(
                at_least <= truth && truth <= at_most,
                "{limit}: {truth} not in {at_least} to {at_most}"
            );
            whole |= w.is_ok();
        }
        assert!(whole);
    }
}

#[test]
fn neither_the_order_nor_the_sign_of_a_zero_picks_among_ways_as_narrow() {
    // on a grid many ways tie, so a choice by the first one met would show here
    let mut seed = 22;
    for round in 0..200 {
        let mut at = || (1.5 * (random(&mut seed) + 1.0)).floor();
        let points: Vec<Point3> = (0..4 + round % 5).map(|_| p(at(), at(), at())).collect();
        if !free_truth(&points).is_finite() {
            continue;
        }
        let mut turned: Vec<Point3> = points.iter().rev().copied().collect();
        turned.rotate_left(round % points.len());
        let signed = |x: f64| if x == 0.0 { -0.0 } else { x };
        for q in turned.iter_mut().step_by(2) {
            *q = p(signed(q.x), signed(q.y), signed(q.z));
        }
        let way = unit(0.2, 0.5, -0.8);
        for facing in [Facing::Any, Facing::About(unit(0.3, -0.7, 0.2))] {
            assert_eq!(ask(&points, way, facing), ask(&turned, way, facing));
        }
    }
}

/// A strip 2 long is told from a line once it is higher than four times the rounding, `8.527e-14`.
/// It goes with the size of the set.
#[test]
fn a_strip_no_higher_than_four_roundings_is_a_line() {
    for size in [1.0, 1e9] {
        for (h, line) in [(5e-14, true), (7e-14, true), (9e-14, false)] {
            let strip = [(-1.0, 0.0), (1.0, 0.0), (-1.0, h), (1.0, h)]
                .map(|(x, y)| p(x * size, y * size, 0.0));
            for facing in [Facing::Any, Facing::About(UnitVec3::X)] {
                let w = least_width(
                    &strip,
                    UnitVec3::Y,
                    facing,
                    1e-16 * size,
                    &mut Budget::new(1 << 20),
                    &Stop::new(),
                );
                if line {
                    assert_eq!(w, Err(NoWidth::OnOneLine), "{size} {h} {facing:?}");
                } else {
                    // all the points are in one plane, which the planes may lie on
                    let w = w.unwrap();
                    assert!(
                        w.at_least == 0.0 && w.width < 1e-13 * size,
                        "{size} {h} {facing:?}: {w:?}"
                    );
                }
            }
        }
    }
}
