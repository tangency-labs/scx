// Written for solidcorex. Apache-2.0.
//! A point where a side meets the other patch: the start of a curve, only a touch (row
//! PF693), or a seam's closest approach beside a curve (row PF90). Sheets `z = p(x, y)` of degree 2 over a floor, asked at the origin, where each
//! sheet's side `x = 0` is, in both orders, in place and turned.

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_surface::Contact;

use super::super::loops::Side;
use super::super::rim_point::{Class, classify};
use super::super::rims::RimPoint;
use super::mm;
use super::rims::{Patch, TOL, floor, frames, line, patch};

/// `x` at its control value `i` over `r`, and `x^2`.
fn powers([a, b]: [f64; 2], i: usize) -> (f64, f64) {
    (line([a, b], i), [a * a, a * b, b * b][i])
}

/// What `sheet` over a floor of height 0 does at the origin, its parameters `at`: the same in
/// every frame and order.
fn class(make: impl Fn(&Frame) -> Patch, at: [f64; 2]) -> Class {
    let mut found = Vec::new();
    for f in frames() {
        let (s, fl) = (make(&f), floor(&f, [-5.0, 5.0], [-5.0, 5.0], 0.0));
        let uv = [Point2::new(at[0], at[1]), Point2::new(0.0, 0.0)];
        for order in [0, 1] {
            let (mut pair, mut uv) = ([&s, &fl], uv);
            if order == 1 {
                pair.reverse();
                uv.reverse();
            }
            let p = RimPoint {
                on: (order, Side::ULow),
                t: 0.0,
                point: f.origin(),
                uv,
                gap: mm(0.0),
                meets: true,
                on_both: false,
                contact: Contact::Tangent,
            };
            let ([a, b], mut budget) = (pair, Budget::unlimited());
            let got = classify(
                [&a.0, &b.0],
                [&a.1, &b.1],
                &p,
                TOL,
                &mut budget,
                &Stop::new(),
            );
            found.push(got.ok().unwrap());
        }
    }
    assert!(found.iter().all(|&x| x == found[0]), "{found:?}");
    found[0]
}

/// Whether `sheet` over a floor of height 0 only touches it at the origin, its parameters `at`.
fn touches(make: impl Fn(&Frame) -> Patch, at: [f64; 2]) -> bool {
    class(make, at) == Class::Touch
}

#[test]
fn a_touch_is_told_from_the_start_of_a_curve() {
    let (half, corner) = ([-1.0, 1.0], [0.0, 1.0]);
    // The range of `y`, the factors of `x`, `y`, `x^2`, `x y` and `y^2`, and the answer.
    for (y, c, want) in [
        // The normals differ: the side opens away from the floor, and it does not.
        (half, [2.0, 0.0, 0.0, 0.0, 1.0], true),
        (half, [2.0, 0.0, 0.0, 0.0, -1.0], false),
        (half, [-2.0, 0.0, 0.0, 0.0, 1.0], false),
        // The side goes through the floor; from a corner the curve leaves the sheet both ways.
        (half, [1.0, 1.0, 0.0, 0.0, 0.0], false),
        (corner, [1.0, 1.0, 0.0, 0.0, 0.0], true),
        (corner, [1.0, -1.0, 0.0, 0.0, 0.0], false),
        // One tangent plane: a bowl, a trough along the side, across it, and one a corner is
        // outside of, and a saddle.
        (half, [0.0, 0.0, 1.0, 0.0, 1.0], true),
        (half, [0.0, 0.0, 1.0, 0.0, 0.0], false),
        (half, [0.0, 0.0, 0.0, 0.0, 1.0], false),
        (corner, [0.0, 0.0, 1.0, 2.0, 1.0], true),
        (corner, [0.0, 0.0, 1.0, -2.0, 1.0], false),
        (half, [0.0, 0.0, 1.0, 0.0, -1.0], false),
        (half, [0.0, 0.0, 0.0, 0.0, 0.0], false),
    ] {
        let got = touches(
            |f| {
                patch(f, [0.0, 1.0], y, |i, j| {
                    let ((x, xx), (y, yy)) = (powers([0.0, 1.0], i), powers(y, j));
                    let z = c[0] * x + c[1] * y + c[2] * xx + c[3] * x * y + c[4] * yy;
                    [x, y, z]
                })
            },
            [0.0, 0.0],
        );
        assert_eq!(got, want, "{y:?} {c:?}");
    }
}

/// The folded sheet `z = slope x + y^2 + lift`, its seam the side `x = 0` at the height `lift`
/// (the pin's `beside_seam`, row PF90). Falling away from the seam it crosses the floor at
/// `x = (lift + y^2) / -slope`, beside the seam and not on it: the seam passes the floor there
/// without meeting it, so its closest approach is neither a touch nor a start, though within
/// the tolerance. On the floor (no lift) the curve runs through the seam: a start. Rising away
/// from the floor the sheet only touches it, lifted or not: a seam is walked as any side is.
#[test]
fn a_seam_that_passes_the_floor_beside_a_curve_is_neither_a_touch_nor_a_start() {
    let folded = |slope: f64, lift: f64| {
        move |f: &Frame| {
            patch(f, [0.0, 1.0], [-1.0, 1.0], |i, j| {
                let x = [0.0, 0.5, 0.0][i];
                let (y, yy) = powers([-1.0, 1.0], j);
                [x, y, slope * x + yy + lift]
            })
        }
    };
    let lift = 0.2 * TOL;
    assert_eq!(class(folded(-2.0, lift), [0.0, 0.0]), Class::Beside);
    assert_eq!(class(folded(-2.0, 0.0), [0.0, 0.0]), Class::Start);
    assert_eq!(class(folded(2.0, lift), [0.0, 0.0]), Class::Touch);
    assert_eq!(class(folded(2.0, 0.0), [0.0, 0.0]), Class::Touch);
}

/// Two flat patches of one plane that meet in a corner: only a touch while no direction leads
/// into both, and no touch by that where they share a side's direction, or nearly.
#[test]
fn a_corner_alone_is_a_touch() {
    let quarter = |f: &Frame, [p, q]: [[f64; 2]; 2]| {
        patch(f, [0.0, 1.0], [0.0, 1.0], |i, j| {
            let (u, v) = (line([0.0, 1.0], i), line([0.0, 1.0], j));
            [u * p[0] + v * q[0], u * p[1] + v * q[1], 0.0]
        })
    };
    let along = |angle: f64| [fmath::cos(angle), -fmath::sin(angle)];
    for (sides, want) in [
        ([[-1.0, 0.0], [0.0, -1.0]], true),
        // The second side leaves the first patch's by this angle, outside it and inside.
        ([[-1.0, -0.5], along(1e-5)], true),
        ([[-1.0, -0.5], along(1e-7)], false),
        ([[-1.0, -0.5], along(0.0)], false),
        ([[-1.0, -0.5], along(-1e-5)], false),
        // All of the first patch's directions are in the second.
        ([[-1.0, 2.0], [2.0, -1.0]], false),
    ] {
        for f in frames() {
            let a = quarter(&f, [[1.0, 0.0], [0.0, 1.0]]);
            let b = quarter(&f, sides);
            for [a, b] in [[&a, &b], [&b, &a]] {
                let p = RimPoint {
                    on: (0, Side::ULow),
                    t: 0.0,
                    point: f.origin(),
                    uv: [Point2::new(0.0, 0.0); 2],
                    gap: mm(0.0),
                    meets: true,
                    on_both: true,
                    contact: Contact::Tangent,
                };
                let got = classify(
                    [&a.0, &b.0],
                    [&a.1, &b.1],
                    &p,
                    TOL,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                );
                assert_eq!(got.ok().map(|c| c == Class::Touch), Some(want), "{sides:?}");
            }
        }
    }
}

/// The direction of a crossing is read down to the rounding of the normals: at 1.4e-6, under the
/// angle taken for parallel, as at 1; one within the pin's limit of the side runs along it, and
/// two parallel normals give none.
#[test]
fn a_crossing_runs_across_a_side_at_any_angle_past_the_rounding() {
    use super::super::rim_point::runs_across;
    use scx_num::vector3d::Vec3;
    let side = Vec3::new(0.0, 3.0, 0.0);
    for sine in [1.0, 1.4e-6, 1e-9] {
        assert!(runs_across(side, Vec3::new(sine, 0.0, 0.0)), "{sine}");
        assert!(
            runs_across(side, Vec3::new(sine * 1e-3, sine, 0.0)),
            "{sine}"
        );
        assert!(
            !runs_across(side, Vec3::new(sine * 1e-4, sine, 0.0)),
            "{sine}"
        );
    }
    assert!(!runs_across(side, Vec3::new(1e-16, 0.0, 0.0)));
}
