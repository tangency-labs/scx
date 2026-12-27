// Written for solidcorex. Apache-2.0.
//! What [`plane_nearest_points`] promises, each promise over many point sets: the deviations are
//! those of the frame given back, the plane is the nearest one, the frame follows the order of
//! the points and turns, moves and scales with them, points on one line are refused at any place
//! and size, and no input gives a frame that is not one.

use super::*;
use scx_num::math::Affine;

/// `n` points in a box about the origin with these half sizes.
fn cloud(rng: &mut Rng, n: usize, half: Vec3) -> Vec<Point3> {
    let mut at = || {
        p(
            half.x * rng.next_signed_unit(),
            half.y * rng.next_signed_unit(),
            half.z * rng.next_signed_unit(),
        )
    };
    (0..n).map(|_| at()).collect()
}

/// A turn about a random axis.
fn turn_any_way(rng: &mut Rng) -> Affine {
    let axis = loop {
        let axis = v(
            rng.next_signed_unit(),
            rng.next_signed_unit(),
            rng.next_signed_unit(),
        );
        if axis.length() > 0.1 {
            break axis;
        }
    };
    Affine::rotation(ORIGIN, axis, 3.0 * rng.next_signed_unit()).expect("a turn")
}

fn moved_by(points: &[Point3], motion: &Affine) -> Vec<Point3> {
    points.iter().map(|&q| motion.apply(q)).collect()
}

fn with_linear(linear: f64) -> Tolerances {
    Tolerances {
        linear: Length::from_mm(linear),
        ..tight()
    }
}

/// The distance of `q` from the frame's plane, worked out exactly and then rounded once.
fn exact_distance(frame: &Frame, q: Point3) -> f64 {
    let (o, n) = (frame.origin().to_array(), frame.z().to_array());
    let mut sum = Expansion::of(0.0);
    for ((q, o), n) in q.to_array().into_iter().zip(o).zip(n) {
        sum = sum.add(&Expansion::difference(q, o).mul(&Expansion::of(n)));
    }
    sum.quotient(&Expansion::of(1.0)).abs()
}

/// Asserts what holds for every fit: a right-handed frame of unit axes, and the deviations of
/// `points` from that frame's own plane.
fn assert_holds(fit: &FittedPlane, points: &[Point3]) {
    let (x, y, z) = (*fit.frame.x(), *fit.frame.y(), *fit.frame.z());
    for (a, b) in [(x, y), (y, z), (z, x)] {
        assert!((a.length() - 1.0).abs() < 1e-14, "{a:?} is not unit");
        assert!(a.dot(b).abs() < 1e-14, "{a:?} is not square to {b:?}");
    }
    assert_close(x.cross(y), z, 1e-14);

    let far = points
        .iter()
        .map(|&q| (q - fit.frame.origin()).max_dimension())
        .fold(0.0, f64::max);
    let slack = 8.0 * f64::EPSILON * far;
    let off: Vec<f64> = points
        .iter()
        .map(|&q| exact_distance(&fit.frame, q))
        .collect();
    let largest = off.iter().copied().fold(0.0, f64::max);
    let share = |d: f64| if largest > 0.0 { d / largest } else { 0.0 };
    let squares: f64 = off.iter().map(|&d| share(d) * share(d)).sum();
    let rms = largest * (squares / off.len() as f64).sqrt();
    assert!(
        (fit.largest - largest).abs() <= slack,
        "largest {:e} is {largest:e} from the frame: {points:?}",
        fit.largest
    );
    assert!(
        (fit.rms - rms).abs() <= slack,
        "rms {:e} is {rms:e} from the frame: {points:?}",
        fit.rms
    );
    assert!(0.0 <= fit.rms && fit.rms <= fit.largest);
}

/// Asserts `got` is `base` moved by `motion`, the origin within `eps` mm and each axis within
/// `turn`.
fn assert_moved(got: &FittedPlane, base: &FittedPlane, motion: &Affine, eps: f64, turn: f64) {
    assert_at(got.frame.origin(), motion.apply(base.frame.origin()), eps);
    assert_close(*got.frame.x(), motion.apply_vec(*base.frame.x()), turn);
    assert_close(*got.frame.z(), motion.apply_vec(*base.frame.z()), turn);
    assert!((got.rms - base.rms).abs() <= eps, "{got:?} {base:?}");
    assert!((got.largest - base.largest).abs() <= eps);
}

/// The root mean square distance of `points` from the best plane with this normal.
fn rms_across(points: &[Point3], normal: Vec3) -> f64 {
    let first = points[0];
    let along: Vec<f64> = points.iter().map(|&q| (q - first).dot(normal)).collect();
    let n = along.len() as f64;
    let mean = along.iter().sum::<f64>() / n;
    (along.iter().map(|a| (a - mean) * (a - mean)).sum::<f64>() / n).sqrt()
}

#[test]
fn the_deviations_are_those_of_the_frame_given_back() {
    // the centroid is rounded where it is far off: heights 2^53 and 2^53 + 2, mean 2^53 + 1
    let high = scale_by_pow2(1.0, 53);
    let square = [
        p(-8.0, -8.0, high),
        p(8.0, -8.0, high + 2.0),
        p(8.0, 8.0, high),
        p(-8.0, 8.0, high + 2.0),
    ];
    let one_up = [
        p(-10.0, -10.0, 1e16),
        p(10.0, -10.0, 1e16),
        p(10.0, 10.0, 1e16),
        p(-10.0, 10.0, 1e16),
        p(0.0, 0.0, 1e16 + 2.0),
    ];
    for points in [&square[..], &one_up] {
        let fit = plane_nearest_points(points, &tight()).expect("a far flat set");
        assert_eq!(fit.largest, 2.0, "{fit:?}");
        assert_holds(&fit, points);
    }
    let mut rng = Rng::new(1);
    for i in 0..400 {
        let far = [0.0, 1.0, 1e3, 1e6, 1e9, 1e12, 1e15][i % 7];
        let shift = v(
            rng.next_signed_unit(),
            rng.next_signed_unit(),
            rng.next_signed_unit(),
        ) * far;
        let size = f64::max(1.0, far * 1e-10);
        let motion = Affine::translation(shift) * turn_any_way(&mut rng);
        let points = cloud(&mut rng, 3 + i % 9, v(9.0, 5.0, 0.5) * size);
        let points = moved_by(&points, &motion);
        let fit = plane_nearest_points(&points, &tight()).expect("a scattered set");
        assert_holds(&fit, &points);
    }
}

#[test]
fn no_plane_is_nearer_than_the_one_given() {
    let mut rng = Rng::new(2);
    for i in 0..300 {
        // flat, deep and slender sets
        let half = [v(9.0, 7.0, 0.1), v(4.0, 3.5, 3.0), v(500.0, 0.5, 0.2)][i % 3];
        let motion = turn_any_way(&mut rng);
        let points = moved_by(&cloud(&mut rng, 4 + i % 13, half), &motion);
        let fit = plane_nearest_points(&points, &tight()).expect("a scattered set");
        let n = *fit.frame.z();
        let best = rms_across(&points, n);
        assert!((fit.rms - best).abs() < 1e-12, "{} {best}", fit.rms);
        // turned about the longest way of the set too: the way a slender set is least sure of
        let longest = motion.apply_vec(X);
        let square = n.cross(longest);
        for about in [*fit.frame.x(), *fit.frame.y(), square] {
            for tilt in [1e-6, 1e-4, 1e-2, 0.5, 1.0, -1e-6, -1e-4, -1e-2, -0.5] {
                let other = (n + about * tilt).normalized().expect("unit");
                let rms = rms_across(&points, *other);
                assert!(rms >= best - 1e-12, "{tilt} is nearer: {rms} {best}");
            }
        }
    }
}

#[test]
fn a_slender_set_keeps_its_own_normal() {
    // half as thick as it is wide, and up to 1e9 times as long: the squares of the two short
    // sizes are both lost beside the square of the length
    for width in [1.0, 1e-2, 1e-4, 1e-5, 1e-6] {
        let corners = [
            p(1000.0, width, width / 2.0),
            p(-1000.0, width, -width / 2.0),
            p(1000.0, -width, -width / 2.0),
            p(-1000.0, -width, width / 2.0),
        ];
        let base = plane_nearest_points(&corners, &with_linear(0.0)).expect("a slender set");
        assert_close(*base.frame.z(), Z, 1e-15 * 1000.0 / width);
        assert!((base.rms - width / 2.0).abs() < 1e-12, "{width}: {base:?}");
        let mut rng = Rng::new(3);
        for _ in 0..20 {
            let motion = turn_any_way(&mut rng);
            let points = moved_by(&corners, &motion);
            let got = plane_nearest_points(&points, &with_linear(0.0)).expect("turned");
            // the corners are rounded to some 1e-13 where they are turned
            assert_moved(&got, &base, &motion, 1e-11, 1e-12 / width + 1e-12);
        }
    }
}

#[test]
fn the_frame_moves_with_the_points() {
    let mut rng = Rng::new(4);
    for i in 0..400 {
        let far = [0.0, 10.0, 1e4, 1e6][i % 4];
        let points = cloud(&mut rng, 3 + i % 12, v(9.0, 5.0, 0.7));
        let base = plane_nearest_points(&points, &tight()).expect("a scattered set");
        let shift = v(
            rng.next_signed_unit(),
            rng.next_signed_unit(),
            rng.next_signed_unit(),
        ) * far;
        let motion = Affine::translation(shift) * turn_any_way(&mut rng);
        let got = plane_nearest_points(&moved_by(&points, &motion), &tight()).expect("moved");
        let rounding = 1e-15 * (far + 10.0);
        assert_moved(&got, &base, &motion, 100.0 * rounding, 1000.0 * rounding);
    }
}

#[test]
fn a_set_with_no_one_nearest_plane_still_moves_with_its_points() {
    let tetrahedron = [
        p(1.0, 1.0, 1.0),
        p(1.0, -1.0, -1.0),
        p(-1.0, 1.0, -1.0),
        p(-1.0, -1.0, 1.0),
    ];
    let cube: Vec<Point3> = (0..8)
        .map(|i| {
            let side = |bit: i32| if i & bit == 0 { -1.0 } else { 1.0 };
            p(side(1), side(2), side(4))
        })
        .collect();
    let long: Vec<Point3> = cube.iter().map(|q| p(q.x, q.y, 5.0 * q.z)).collect();
    let flat: Vec<Point3> = cube.iter().map(|q| p(q.x, q.y, 0.2 * q.z)).collect();
    let mut rng = Rng::new(5);
    for points in [&tetrahedron[..], &cube, &long, &flat] {
        let base = plane_nearest_points(points, &tight()).expect("a symmetric set");
        assert_holds(&base, points);
        for i in 0..100 {
            // where the set is far off its own coordinates are rounded, and its sizes differ
            let far = [0.0, 100.0, 1e4, 1e6][i % 4];
            let shift = v(
                rng.next_signed_unit(),
                rng.next_signed_unit(),
                rng.next_signed_unit(),
            ) * far;
            let motion = Affine::translation(shift) * turn_any_way(&mut rng);
            let got = plane_nearest_points(&moved_by(points, &motion), &tight()).expect("moved");
            let rounding = 1e-15 * (far + 10.0);
            assert_moved(&got, &base, &motion, 100.0 * rounding, 1000.0 * rounding);
        }
    }
}

#[test]
fn a_power_of_two_scales_the_fit_and_changes_no_bit_of_the_axes() {
    let mut rng = Rng::new(6);
    for i in 0..60 {
        let points = cloud(&mut rng, 4 + i % 9, v(9.0, 5.0, 0.7));
        let base = plane_nearest_points(&points, &with_linear(1e-9)).expect("a scattered set");
        for exponent in [-900, -300, -40, -1, 1, 40, 300, 900] {
            let s = scale_by_pow2(1.0, exponent);
            let scaled: Vec<Point3> = points
                .iter()
                .map(|q| p(q.x * s, q.y * s, q.z * s))
                .collect();
            let got = plane_nearest_points(&scaled, &with_linear(1e-9 * s)).expect("scaled");
            assert_eq!(got.frame.x(), base.frame.x(), "2^{exponent}");
            assert_eq!(got.frame.z(), base.frame.z(), "2^{exponent}");
            assert_eq!(
                got.frame.origin().to_vec(),
                base.frame.origin().to_vec() * s
            );
            assert_eq!(got.largest, base.largest * s);
            assert_eq!(got.rms, base.rms * s);
        }
    }
}

#[test]
fn x_and_the_facing_follow_the_order_of_the_points() {
    let mut rng = Rng::new(7);
    for i in 0..400 {
        let points = moved_by(
            &cloud(&mut rng, 4 + i % 9, v(9.0, 5.0, 0.7)),
            &turn_any_way(&mut rng),
        );
        let fit = plane_nearest_points(&points, &tight()).expect("a scattered set");
        // each point in the plane, from the first
        let flat: Vec<[f64; 2]> = points
            .iter()
            .map(|&q| q - points[0])
            .map(|d| [d.dot(*fit.frame.x()), d.dot(*fit.frame.y())])
            .collect();
        let longest = flat
            .iter()
            .map(|[a, b]| v(*a, *b, 0.0).length())
            .fold(0.0, f64::max);
        let along = flat
            .iter()
            .find(|[a, b]| v(*a, *b, 0.0).length() >= 0.37 * longest);
        let [a, b] = along.expect("a point well away");
        assert!(*a > 0.0 && b.abs() < 1e-12, "x is not towards {along:?}");
        let widest = flat.iter().map(|[_, b]| b.abs()).fold(0.0, f64::max);
        let side = flat.iter().find(|[_, b]| b.abs() >= 0.37 * widest);
        assert!(side.expect("a point well off x")[1] > 0.0);

        // the order of the others moves no plane, and backwards from the first is a frame too
        let mut others = points.clone();
        others[1..].reverse();
        let other = plane_nearest_points(&others, &tight()).expect("in another order");
        let same = other.frame.z().dot(*fit.frame.z()).abs();
        assert!((same - 1.0).abs() < 1e-12);
        assert_at(other.frame.origin(), fit.frame.origin(), 1e-12);
        assert!((other.rms - fit.rms).abs() < 1e-12);
        assert!((other.largest - fit.largest).abs() < 1e-12);
    }
}

#[test]
fn points_moved_a_little_turn_the_frame_a_little() {
    // a wavy grid 9 by 6, with no point near the limit of what counts as well away
    let grid: Vec<Point3> = (0..12)
        .map(|i| {
            let (a, b) = (f64::from(i % 4), f64::from(i / 4));
            p(3.0 * a, 3.0 * b, 0.05 * f64::from(i * 7 % 5) - 0.1)
        })
        .collect();
    let base = plane_nearest_points(&grid, &tight()).expect("a wavy grid");
    let mut rng = Rng::new(8);
    for step in [1e-2, 1e-4, 1e-6, 1e-8, 1e-10] {
        for _ in 0..50 {
            let mut near = || step * rng.next_signed_unit();
            let points: Vec<Point3> = grid
                .iter()
                .map(|q| p(q.x + near(), q.y + near(), q.z + near()))
                .collect();
            let got = plane_nearest_points(&points, &tight()).expect("moved a little");
            let still = Affine::translation(Vec3::ZERO);
            assert_moved(&got, &base, &still, 2.0 * step + 1e-14, 2.0 * step + 1e-14);
        }
    }
}

#[test]
fn points_on_one_line_are_refused_at_any_place_and_size() {
    // exactly on it, where only the scaling of the fit rounds
    for s in [
        1.0,
        scale_by_pow2(1.0, 24),
        scale_by_pow2(1.0, -400),
        scale_by_pow2(1.0, 400),
    ] {
        let points = [0.0, 1.0, 2.0, 3.0].map(|t| p(t * s, 2.0 * t * s, 3.0 * t * s));
        for linear in [0.0, 1e-9] {
            assert_refuses(
                plane_nearest_points(&points, &with_linear(linear)),
                DatumError::CollinearPoints,
            );
        }
    }
    // a few last bits wide: no direction in it is more than rounding
    let (x, y, z) = (
        646_284_232_660.785_8,
        695_744_928_998.595_6,
        -851_990_298_095.972_3,
    );
    let bits = [
        p(x, y, z),
        p(x, y, z),
        p(646_284_232_660.786_4, y, -851_990_298_095.972_9),
        p(646_284_232_660.786_1, y, -851_990_298_095.972_7),
    ];
    assert_refuses(
        plane_nearest_points(&bits, &with_linear(0.0)),
        DatumError::CollinearPoints,
    );
    // on it but for the rounding of each coordinate
    let mut rng = Rng::new(9);
    for i in 0..2000 {
        let any = |rng: &mut Rng| {
            v(
                rng.next_signed_unit(),
                rng.next_signed_unit(),
                rng.next_signed_unit(),
            )
        };
        let origin = any(&mut rng) * [0.0, 1.0, 1e3, 1e8, 1e12][i % 5];
        let along = any(&mut rng) * [1.0, 1e-3, 1e4, 1e9][i % 4];
        let n = 4 + i % 7;
        let points: Vec<Point3> = (0..n)
            .map(|_| (origin + along * rng.next_signed_unit()).to_point())
            .collect();
        for linear in [0.0, 1e-9] {
            assert_refuses(
                plane_nearest_points(&points, &with_linear(linear)),
                DatumError::CollinearPoints,
            );
        }
    }
}

#[test]
fn a_set_far_off_along_one_axis_is_as_exact_along_the_others() {
    // 1e15 up, where a height is rounded to 1/8: 2 wide, as narrow as 1e-3 and level
    for narrow in [1.0, 1e-3] {
        for turn in 0..3 {
            let at = |a: f64, b: f64| {
                let mut c = [a, narrow * b, 1e15];
                c.rotate_right(turn);
                Point3::from_array(c)
            };
            let points = [at(-1.0, -1.0), at(1.0, -1.0), at(1.0, 1.0), at(-1.0, 1.0)];
            let fit = plane_nearest_points(&points, &tight()).expect("a level set");
            let up = [Z, X, Y][turn];
            assert_close(*fit.frame.z(), up, 0.0);
            assert_eq!(fit.largest, 0.0);
        }
    }
}

#[test]
fn points_near_one_line_are_told_from_it_by_the_tolerance() {
    // two rows `width` apart: each point is half that from the nearest line
    let rows = |width: f64| {
        [
            p(0.0, 0.0, 0.0),
            p(100.0, width, 0.0),
            p(200.0, width, 0.0),
            p(300.0, 0.0, 0.0),
        ]
    };
    let linear = 1e-3;
    for (width, spans) in [(1e-3, false), (1.9e-3, false), (2.1e-3, true), (1e-2, true)] {
        let got = plane_nearest_points(&rows(width), &with_linear(linear));
        if spans {
            assert_close(*got.expect("a narrow set").frame.z(), -Z, 1e-9);
        } else {
            assert_refuses(got, DatumError::CollinearPoints);
        }
    }
    // a small or thin set near the origin is not taken for a line
    for size in [1e-300, 1e-150, 1e-9, 1.0, 1e150, 1e300] {
        for thin in [1.0, 1e-3, 1e-9] {
            let points = [
                p(0.0, 0.0, 0.0),
                p(size, 0.0, 0.0),
                p(size, size * thin, 0.0),
                p(0.0, size * thin, 0.0),
            ];
            let fit = plane_nearest_points(&points, &with_linear(0.0)).expect("a rectangle");
            assert_close(*fit.frame.z(), Z, 1e-15);
            assert_close(*fit.frame.x(), X, 1e-15);
            assert_holds(&fit, &points);
        }
    }
}

#[test]
fn repeated_points_count_and_make_no_plane_of_their_own() {
    let (a, b, c) = (p(1.0, 2.0, 3.0), p(7.0, 2.0, 4.0), p(2.0, 9.0, 3.5));
    let exact = plane_through_points(a, b, c, &tight()).expect("three points");
    for points in [
        vec![a, a, b, c],
        vec![a, b, b, b, c],
        vec![a, b, c, c, a, b],
    ] {
        let fit = plane_nearest_points(&points, &tight()).expect("a triangle, points repeated");
        assert_close(*fit.frame.z(), *exact.z(), 1e-14);
        assert_close(*fit.frame.x(), *exact.x(), 1e-14);
        assert!(fit.largest < 1e-14, "{fit:?}");
    }
    for points in [
        vec![a; 5],
        vec![a, a, a, b],
        vec![a, b, a, b, a, b],
        vec![b, a, a, a, b],
    ] {
        assert_refuses(
            plane_nearest_points(&points, &with_linear(0.0)),
            DatumError::CollinearPoints,
        );
    }
    let mut rng = Rng::new(10);
    for _ in 0..50 {
        let once = cloud(&mut rng, 6, v(9.0, 5.0, 0.7));
        let twice: Vec<Point3> = once.iter().flat_map(|&q| [q, q]).collect();
        let base = plane_nearest_points(&once, &tight()).expect("once");
        let got = plane_nearest_points(&twice, &tight()).expect("twice");
        let still = Affine::translation(Vec3::ZERO);
        assert_moved(&got, &base, &still, 1e-13, 1e-12);
    }
}

#[test]
fn any_input_gives_a_sound_frame_or_a_refusal() {
    let mut rng = Rng::new(11);
    let mut fits = 0;
    for i in 0..20_000 {
        // any bits, sizes near the ends of the range, and small whole numbers
        let mut coordinate = || match (i % 4, rng.next_u64() % 8) {
            (0, _) => f64::from_bits(rng.next_u64()),
            (1, k) => [f64::MAX, -f64::MAX, 1e308, 0.0, 1.0, -1e308, 1e200, 5e307][k as usize],
            (2, k) => {
                f64::from_bits(k)
                    * if rng.next_u64().is_multiple_of(2) {
                        1.0
                    } else {
                        -1.0
                    }
            }
            (_, k) => k as f64 - 4.0,
        };
        let points: Vec<Point3> = (0..i % 9)
            .map(|_| p(coordinate(), coordinate(), coordinate()))
            .collect();
        let linear = [0.0, 1e-9, 1e300, f64::NAN, -1.0, f64::INFINITY][i / 9 % 6];
        let got = plane_nearest_points(&points, &with_linear(linear));
        if !(linear >= 0.0 && linear.is_finite()) {
            assert_refuses(got, DatumError::NotFinite);
        } else if points.len() < 3 {
            assert_refuses(got, DatumError::TooFewPoints);
        } else if let Ok(fit) = got {
            fits += 1;
            assert!(fit.frame.origin().is_finite());
            assert!(fit.rms.is_finite() && fit.largest.is_finite());
            // below the normal range a distance has no more than its last bit
            if points.iter().any(|q| q.to_vec().max_dimension() > 1e-290) {
                assert_holds(&fit, &points);
            }
        }
    }
    assert!(fits > 1000, "{fits} fits");
}
