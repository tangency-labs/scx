// Written for solidcorex. Apache-2.0.
//! Nearly flat closed loops put onto their planes (PF5074, research 107 slice S8): SolidCraft's
//! `cad_geom::loop_flatten` tests, on scx's types, and a corner at -0.

#![allow(clippy::expect_used, clippy::panic)]

use scx_algo::geom::loop_flatten::{Flattened, flatten_closed_loops};
use scx_num::vector3d::{Point3, UnitVec3};

fn closed(corners: [[f64; 3]; 4]) -> Vec<Point3> {
    let [first, ..] = corners;
    corners
        .into_iter()
        .chain([first])
        .map(|[x, y, z]| Point3::new(x, y, z))
        .collect()
}

/// A 10 by 5 rectangle, one corner lifted by `z`.
fn rect(z: f64) -> Vec<Point3> {
    closed([
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 5.0, z],
        [0.0, 5.0, 0.0],
    ])
}

/// How far four corners are from one plane: the fourth's distance from the plane of the rest.
fn off_plane(polyline: &[Point3]) -> f64 {
    let &[a, b, c, d, _] = polyline else {
        panic!("{polyline:?}")
    };
    let normal: UnitVec3 = (b - a).cross(c - a).normalized().expect("a plane");
    (d - a).dot(*normal).abs()
}

const fn done(flattened: usize, left: usize) -> Flattened {
    Flattened { flattened, left }
}

#[test]
fn a_loop_flat_within_the_tolerance_is_flattened_and_a_worse_one_is_left() {
    let mut near = rect(0.4);
    assert_eq!(flatten_closed_loops(&mut [&mut near], 0.5), done(1, 0));
    assert!(off_plane(&near) < 1e-9);
    assert_eq!(near.first(), near.last(), "still closed");
    // each corner moves by a quarter of the lift at most, across the loop
    for (p, q) in near.iter().zip(rect(0.4)) {
        assert!(p.distance(q) < 0.1 + 1e-9, "{p:?} {q:?}");
    }
    let mut far = rect(3.0);
    assert_eq!(flatten_closed_loops(&mut [&mut far], 0.5), done(0, 1));
    assert_eq!(far, rect(3.0));
}

/// No tolerance, an open polyline and too few points are no work; a loop with no area, or a
/// point that is no number, is left.
#[test]
fn what_cannot_be_flattened_is_left_as_it_is() {
    for tol in [0.0, -1.0, f64::NAN] {
        assert_eq!(flatten_closed_loops(&mut [&mut rect(0.4)], tol), done(0, 0));
    }
    let mut open = rect(0.4);
    open.pop();
    let before = open.clone();
    assert_eq!(
        flatten_closed_loops(&mut [&mut open, &mut []], 0.5),
        done(0, 0)
    );
    assert_eq!(open, before);
    let mut line = closed([
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
    ]);
    assert_eq!(flatten_closed_loops(&mut [&mut line], 0.5), done(0, 1));
    let mut nan = rect(0.4);
    if let Some(p) = nan.get_mut(1) {
        p.x = f64::NAN;
    }
    assert_eq!(flatten_closed_loops(&mut [&mut nan], 0.5), done(0, 1));
}

/// A square so large that the arithmetic of its plane overflows is left as measured, flat or not,
/// also with a tolerance as large as the square.
#[test]
fn a_loop_too_large_to_measure_is_left_as_it_is() {
    for side in [1e78, 1e100, 1e155, 1e300] {
        for lift in [0.0, 0.5 * side] {
            for tol in [1.0, side, f64::INFINITY] {
                let square = closed([
                    [0.0, 0.0, 0.0],
                    [side, 0.0, 0.0],
                    [side, side, lift],
                    [0.0, side, 0.0],
                ]);
                let mut now = square.clone();
                let out = flatten_closed_loops(&mut [&mut now], tol);
                assert_eq!(out, done(0, 1), "{side} {lift} {tol}");
                assert_eq!(now, square, "{side} {lift} {tol}");
            }
        }
    }
}

/// Two thin loops share a corner whose coordinate, taken twice, is past the largest double: they
/// cannot settle together, so one is left, and no corner becomes infinite.
#[test]
fn a_shared_corner_that_overflows_leaves_a_loop() {
    let thin = |y: f64, z: f64| {
        let [o, far] = [Point3::ORIGIN, Point3::new(1e308, 0.0, 0.0)];
        [o, far, Point3::new(0.0, y, z), o]
    };
    let (mut a, mut b) = (thin(1e-200, 0.0), thin(0.0, 1e-200));
    assert_eq!(flatten_closed_loops(&mut [&mut a, &mut b], 1.0), done(1, 1));
    assert!(a.iter().chain(&b).all(|p| p.is_finite()), "{a:?} {b:?}");
}

/// Two loops that share an edge and each bend the same way cannot both be met: whatever is
/// counted as flattened lies on its plane, and the rest is left.
#[test]
fn loops_that_cannot_be_flattened_together_are_not_counted_as_flat() {
    let mut a = closed([
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.4],
    ]);
    let mut b = closed([
        [10.0, 0.0, 0.0],
        [20.0, 0.0, 0.4],
        [20.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ]);
    let out = flatten_closed_loops(&mut [&mut a, &mut b], 0.5);
    assert_eq!(out.flattened + out.left, 2);
    let flat = [&a, &b].iter().filter(|l| off_plane(l) < 1e-5).count();
    assert!(flat >= out.flattened, "{out:?}, {flat} flat");
}

/// A floor and a wall that share an edge both settle, the shared corners still one point.
fn floor_and_wall(zero: f64) -> [Vec<Point3>; 2] {
    let floor = closed([
        [0.0, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [0.0, 10.0, 0.1],
    ]);
    let wall = closed([
        [10.0, zero, zero],
        [10.0, 10.0, zero],
        [10.0, 10.0, 5.0],
        [10.0, zero, 5.0],
    ]);
    [floor, wall]
}

fn stay_joined(zero: f64) {
    let [mut a, mut b] = floor_and_wall(zero);
    assert_eq!(flatten_closed_loops(&mut [&mut a, &mut b], 0.5), done(2, 0));
    assert!(off_plane(&a) < 1e-5 && off_plane(&b) < 1e-5);
    assert_eq!(a.get(1), b.first(), "the shared corner is one point");
    assert_eq!(a.get(2), b.get(1), "the shared corner is one point");
    assert_eq!(b.first(), b.last(), "still closed");
}

#[test]
fn loops_that_share_a_corner_stay_joined() {
    stay_joined(0.0);
}

/// A coordinate of -0 is the 0 it equals (`bug:loop-flatten-negative-zero`): a corner written so
/// in one of the loops, or in a loop's closing point alone, is still the corner it is.
#[test]
fn a_corner_at_minus_zero_is_the_corner_at_zero() {
    stay_joined(-0.0);
    let mut loop_ = rect(0.4);
    if let Some(last) = loop_.last_mut() {
        last.x = -0.0;
    }
    assert_eq!(flatten_closed_loops(&mut [&mut loop_], 0.5), done(1, 0));
    assert_eq!(loop_.first(), loop_.last(), "still closed");
}
