// Written for solidcorex. Apache-2.0.
//! A dimension's lines, grips and strokes (PF5075, research 107 slice S9): the tests of
//! SolidCraft's `cad_geom::{annotation, dimension, circle_points}` for them, on scx's types, and
//! the kinds of dimension those leave out.

use core::f64::consts::{FRAC_PI_2, PI};

use scx_drawing::dimension::{
    DimensionKind, DimensionStyle, along, dimension_lines, handle_end, moved_along, nearest_within,
    outward, radial_through,
};
use scx_num::fmath;
use scx_num::vector2d::{Axis2, Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn same(got: &[Vec<Point2>], want: &[[Point2; 2]]) {
    assert_eq!(got.len(), want.len(), "{got:?}");
    for (got, want) in got.iter().zip(want) {
        assert!(
            got.iter().zip(want).all(|(a, b)| a.distance(*b) < 1e-12) && got.len() == 2,
            "{got:?} against {want:?}"
        );
    }
}

const STYLE: DimensionStyle = DimensionStyle {
    arrow_length: 1.0,
    extension_offset: 0.5,
    extension_height: 1.0,
    inward: false,
};

const PLAIN: DimensionStyle = DimensionStyle {
    arrow_length: 0.0,
    ..STYLE
};

#[test]
fn an_aligned_dimension_lies_on_its_text_s_side_with_arrows_facing_out() {
    let (p0, p1) = (p(0.0, 0.0), p(10.0, 0.0));
    let kind = DimensionKind::Aligned { height: 5.0 };
    let lines = dimension_lines(kind, p0, p1, STYLE, Some(p(5.0, -6.0))).unwrap();
    // Its extension lines, its line and two barbs at each end.
    let (c, s) = (fmath::cosd(30.0), 0.5);
    same(
        &lines,
        &[
            [p(0.0, -0.5), p(0.0, -6.0)],
            [p(10.0, -0.5), p(10.0, -6.0)],
            [p(0.0, -5.0), p(10.0, -5.0)],
            [p(c, -5.0 + s), p(0.0, -5.0)],
            [p(c, -5.0 - s), p(0.0, -5.0)],
            [p(10.0 - c, -5.0 - s), p(10.0, -5.0)],
            [p(10.0 - c, -5.0 + s), p(10.0, -5.0)],
        ],
    );
    let inward = DimensionStyle {
        inward: true,
        ..STYLE
    };
    let lines = dimension_lines(kind, p0, p1, inward, None).unwrap();
    assert!(lines[3][0].x < 0.0, "{:?}", lines[3]);
    // With no text it lies towards y from the way along x.
    assert_eq!(lines[2], [p(0.0, 5.0), p(10.0, 5.0)]);
    assert_eq!(dimension_lines(kind, p0, p0, STYLE, None), None);
}

/// Text level with the points is on neither side: the line stays on the side its height says,
/// whatever the roundoff of the coordinates.
#[test]
fn text_level_with_the_points_leaves_the_line_on_its_height_s_side() {
    for height in [-28.565_846_892_878_97, 28.565_846_892_878_97, 3.3] {
        let level = DimensionKind::Orthogonal {
            height,
            along: Axis2::X,
        };
        let (p0, p1) = (p(-10.0, 20.0), p(0.0, 20.0));
        let lines = dimension_lines(level, p0, p1, PLAIN, Some(p(20.0, 20.0))).unwrap();
        assert!((lines[2][0].y - (20.0 + height)).abs() < 1e-12, "{lines:?}");
        // A slanted edge, the text a third of the way along it.
        let (p0, p1) = (p(0.1, 0.2), p(0.7, 1.1));
        let aligned = DimensionKind::Aligned { height };
        let text = Some(p0.lerp(p1, 1.0 / 3.0));
        let lines = dimension_lines(aligned, p0, p1, PLAIN, text).unwrap();
        let normal = (p1 - p0).normalized().unwrap().perp();
        let off = (lines[2][0] - p0).dot(*normal);
        assert!((off - height).abs() < 1e-12, "{lines:?}");
    }
}

#[test]
fn an_orthogonal_dimension_measures_along_its_axis_from_the_first_point() {
    let (p0, p1) = (p(1.0, 2.0), p(11.0, 6.0));
    let of = |along: Axis2, height: f64, text: Option<Point2>| {
        let kind = DimensionKind::Orthogonal { height, along };
        dimension_lines(kind, p0, p1, PLAIN, text).unwrap()
    };
    same(
        &of(Axis2::X, 10.0, None),
        &[
            [p(1.0, 2.5), p(1.0, 13.0)],
            [p(11.0, 6.5), p(11.0, 13.0)],
            [p(1.0, 12.0), p(11.0, 12.0)],
        ],
    );
    // The second point is on the line: it needs no extension line.
    same(
        &of(Axis2::Y, 10.0, Some(p(20.0, 4.0))),
        &[[p(1.5, 2.0), p(12.0, 2.0)], [p(11.0, 2.0), p(11.0, 6.0)]],
    );
}

#[test]
fn a_leader_a_radius_and_a_centre_mark() {
    let (p0, p1) = (p(0.0, 0.0), p(2.0, 0.0));
    let of = |kind, style| dimension_lines(kind, p0, p1, style, None).unwrap();
    let leader = of(DimensionKind::Leader, STYLE);
    assert_eq!(leader.len(), 3);
    assert_eq!(leader[0], [p0, p1]);
    assert_eq!((leader[1][1], leader[2][1]), (p0, p0));
    let radial = DimensionKind::Radial { leader_length: 3.0 };
    same(&of(radial, PLAIN), &[[p(2.0, 0.0), p(5.0, 0.0)]]);
    assert_eq!(of(radial, STYLE)[1][1], p1);
    assert_eq!(dimension_lines(radial, p0, p0, STYLE, None), None);
    same(
        &of(DimensionKind::Center, STYLE),
        &[[p(-2.0, 0.0), p(2.0, 0.0)], [p(0.0, -2.0), p(0.0, 2.0)]],
    );
}

#[test]
fn lines_of_no_length_or_not_finite_are_left_out() {
    let nowhere = p(3.0, 3.0);
    let leader = dimension_lines(DimensionKind::Leader, nowhere, nowhere, STYLE, None);
    assert_eq!(leader, Some(Vec::new()));
    let kind = DimensionKind::Aligned { height: f64::NAN };
    let wild = dimension_lines(kind, p(0.0, 0.0), p(1.0, 0.0), STYLE, None);
    assert_eq!(wild, Some(Vec::new()));
}

#[test]
fn outward_drops_the_normal() {
    let at = Point3::new;
    let out = outward(Point3::ORIGIN, at(3.0, 0.0, 9.0), UnitVec3::Z);
    assert_eq!(out, Some(UnitVec3::X));
    let up = outward(Point3::ORIGIN, at(0.0, 0.0, 5.0), UnitVec3::Z);
    assert_eq!(up, None, "straight up: no way across");
}

/// Straight up a slanted normal there is no way across either, though the roundoff of the points
/// leaves a little.
#[test]
fn outward_takes_no_direction_from_roundoff() {
    for i in 1..200 {
        let i = f64::from(i);
        let normal = Vec3::new(1.0, i * 0.013, 2.0 - i * 0.021)
            .normalized()
            .unwrap();
        let inner = Point3::new(1234.5 + i, -987.6, 55.5 * i);
        assert_eq!(outward(inner, inner + *normal * (700.0 + i), normal), None);
        let beside = inner + *normal * 700.0 + *normal.cross(Vec3::X).normalized().unwrap() * 1e-6;
        assert!(outward(inner, beside, normal).is_some());
    }
}

#[test]
fn a_short_handle_still_reaches_its_least_length() {
    let end = |y: f64| handle_end(p(0.0, 0.0), p(0.0, y), UnitVec2::Y, 30.0);
    assert_eq!(end(40.0), p(0.0, 40.0));
    assert_eq!(end(10.0), p(0.0, 30.0));
}

#[test]
fn the_nearest_grip_within_reach_is_taken() {
    let grips = [p(0.0, 0.0), p(10.0, 0.0), p(4.0, 0.0)];
    assert_eq!(nearest_within(grips, p(5.0, 0.0), 3.0), Some(2));
    assert_eq!(nearest_within(grips, p(50.0, 0.0), 3.0), None);
    assert_eq!(nearest_within(grips, p(7.0, 0.0), 3.0), Some(1));
}

#[test]
fn a_radial_line_runs_straight_out_through_its_point() {
    let centre = p(10.0, 5.0);
    let near = |got: [Point2; 2], want: [Point2; 2]| {
        assert!(
            got.iter().zip(want).all(|(a, b)| a.distance(b) < 1e-12),
            "{got:?}"
        );
    };
    let (ends, angle) = radial_through(centre, p(10.0, 25.0), 3.0).unwrap();
    near(ends, [p(10.0, 22.0), p(10.0, 28.0)]);
    assert!((angle - FRAC_PI_2).abs() < 1e-12);
    let (ends, angle) = radial_through(centre, p(7.0, 1.0), 2.5).unwrap();
    near(ends, [p(8.5, 3.0), p(5.5, -1.0)]);
    assert!((angle - fmath::atan2(-4.0, -3.0)).abs() < 1e-12);
    assert_eq!(radial_through(centre, centre, 1.0), None);
    for bad in [f64::NAN, f64::INFINITY] {
        assert_eq!(radial_through(centre, p(bad, 0.0), 1.0), None);
        assert_eq!(radial_through(p(bad, 0.0), Point2::ORIGIN, 1.0), None);
        assert_eq!(radial_through(centre, Point2::ORIGIN, bad), None);
    }
}

/// A hole straight to the left of the centre, its height written as 0 or as -0.
#[test]
fn a_radial_line_to_the_left_stands_at_pi() {
    for zero in [0.0, -0.0] {
        let (_, angle) = radial_through(p(10.0, 0.0), p(9.0, zero), 0.5).unwrap();
        assert_eq!(angle, PI, "{zero:?}");
    }
}

#[test]
fn an_end_moves_only_along_its_own_stroke() {
    // A stroke 5 long, its way (0.6, 0.8).
    let (from, end) = (p(1.0, 1.0), p(4.0, 5.0));
    let went = |x: f64, y: f64| along(from, end, Vec2::new(x, y)).unwrap();
    assert!((went(3.0, 4.0) - 5.0).abs() < 1e-12);
    assert!(went(4.0, -3.0).abs() < 1e-12, "across");
    assert!((went(-0.6, -0.8) + 1.0).abs() < 1e-12, "back");
    let moved = |by: f64| moved_along(from, end, by).unwrap();
    assert!(moved(10.0).distance(p(10.0, 13.0)) < 1e-12);
    assert!(moved(-5.0).distance(from) < 1e-12);
    assert_eq!(along(from, from, Vec2::X), None);
    assert_eq!(moved_along(from, from, 1.0), None);
    for bad in [f64::NAN, f64::INFINITY] {
        assert_eq!(along(from, end, Vec2::new(bad, 0.0)), None);
        assert_eq!(along(p(bad, 0.0), end, Vec2::ZERO), None);
        assert_eq!(moved_along(from, end, bad), None);
        assert_eq!(moved_along(from, p(0.0, bad), 1.0), None);
    }
}
