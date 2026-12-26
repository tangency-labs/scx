// Written for solidcorex. Apache-2.0.
//! The arms found at a crossing on the border of both extents (row PF7255: a round along a
//! slanted cut's rim and one along its crease, two bands of one ball that cross where both
//! touch their shared face). The bodies are in scx-blend's `slanted_cut_flat_top`; these two
//! bands' own answer does not show the refusal those met.
//!
//! The face is `z = 0`. A ball of radius 1 rolled under it round the circle of radius 10 sweeps
//! a torus band from its rail outward, one rolled along the line `y = 6` a cylinder band from
//! its rail toward `+y`. The rails cross at `(+-8, 6, 0)`, where both bands are tangent to the
//! face, and one curve leaves each crossing into both bands (`x^2 = 64 + 8 s` at `y = 6 + s`).

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::{Cylinder, Surface, Torus};

use super::super::march::arms_of;
use super::super::touch_end::TouchEnd;
use super::rims::{floor, frames, line, patch};
use super::{frame, mm};

/// The torus band's far side, in turns down from the rail: short of the cylinder band's, so
/// the curve leaves across one side alone.
const LOW: f64 = 0.05;

type Side = (Surface, Extent2d);

/// The torus band and the cylinder band, the cylinder's from `past` radians beyond its rail.
fn bands(past: f64) -> [Side; 2] {
    let ring = Torus::new(
        frame([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(10.0),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let along = Cylinder::new(
        frame([0.0, 6.0, -1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    [
        (
            Surface::Torus(ring),
            Extent2d::from_bounds(0.0, LOW, 1.0, 0.25).unwrap(),
        ),
        (
            Surface::Cylinder(along),
            Extent2d::from_bounds(0.0, -12.0, FRAC_PI_2 + past, 12.0).unwrap(),
        ),
    ]
}

/// How many arms of the crossing have a place inside both extents.
fn count([a, b]: &[Side; 2], uv: [Point2; 2], point: Point3) -> usize {
    let t = TouchEnd {
        point,
        uv,
        err: 1e-5,
        by: 1e-5,
        held: 0.0,
        chart: None,
        crossed: 0,
        owes: false,
        bend: None,
        along: None,
    };
    let arms = arms_of([&a.0, &b.0], [&a.1, &b.1], &t, 1e-5).unwrap();
    assert_eq!(arms.len(), 4);
    arms.iter().filter(|a| !a.places.is_empty()).count()
}

/// Of the four arms at a crossing one runs into both bands where it is on both borders, two
/// where the cylinder runs on past its rail.
#[test]
fn an_arm_is_found_where_it_runs_into_both_bands() {
    let turn = fmath::asin(0.6) / (2.0 * PI);
    let uv = [Point2::new(turn, 0.25), Point2::new(FRAC_PI_2, 8.0)];
    let at = Point3::new(8.0, 6.0, 0.0);
    assert_eq!(count(&bands(0.0), uv, at), 1);
    assert_eq!(count(&bands(0.5), uv, at), 2);
}

/// The saddle `z = x y` on the floor crosses it along the axes. Over `x, y >= 0` those arms
/// run along the borders: neither in nor out, so nothing is found on one.
#[test]
fn nothing_is_found_on_an_arm_along_a_border() {
    let f = frames()[0];
    let x = [0.0, 1.0];
    let saddle = patch(&f, x, x, |i, j| {
        [line(x, i), line(x, j), line(x, i) * line(x, j)]
    });
    let ground = floor(&f, [-2.0, 2.0], [-2.0, 2.0], 0.0);
    let uv = [Point2::ORIGIN; 2];
    assert_eq!(count(&[saddle, ground], uv, f.origin()), 0);
}
