// Written for solidcorex. Apache-2.0.
//! [`continues_circle_cut`] on a circle of radius 5 about the origin in the plane y = 0, first cut
//! by z = 3 at x = 4 and x = -4.

use super::*;

const TOL: f64 = 1e-6;

fn circle() -> Curve {
    let on = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    Curve::Circle(Circle::new(on, Length::from_mm(5.), Sense::Forward).unwrap())
}

/// The plane through `at` whose normal leans by `angle` from +z towards +x.
fn plane(at: Point3, angle: f64) -> Surface {
    let (s, c) = scx_num::fmath::sin_cos(angle);
    let on = Frame::new(at, Vec3::new(s, 0., c), Vec3::Y).unwrap();
    Surface::Plane(scx_surface::Plane::new(on))
}

fn level() -> Surface {
    plane(Point3::new(0., 0., 3.), 0.)
}

/// Whether each end of the first cut, at x = 4 and x = -4, goes to its nearer hit on `now`.
fn ends(seam: bool, now: &Surface) -> [bool; 2] {
    [4., -4.].map(|x| {
        let old = Point3::new(x, 0., 3.);
        continues_circle_cut(&circle(), seam, Some(&level()), now, old, TOL)
    })
}

#[test]
fn a_tilted_cut_of_a_seam_keeps_each_end_on_its_side() {
    for angle in [-0.5, -0.01, 0.01, 0.5] {
        let now = plane(Point3::new(1., 0., 3.), angle);
        assert_eq!(ends(true, &now), [true; 2], "{angle}");
        // the plane's own side says nothing about which end goes where
        let back = plane(Point3::new(1., 0., 3.), angle + std::f64::consts::PI);
        assert_eq!(ends(true, &back), [true; 2], "{angle} turned over");
        // an edge between two faces ends where its trim does: only a parallel cut goes past it
        assert_eq!(ends(false, &now), [false; 2], "{angle} no seam");
    }
    let up = plane(Point3::new(0., 0., 3.5), 0.);
    assert_eq!([ends(true, &up), ends(false, &up)], [[true; 2]; 2]);
}

#[test]
fn an_end_past_or_at_the_turned_diameter_keeps_the_trim_rule() {
    // the diameter square to the chord turns with the plane; at atan(4 / 3) it reaches x = 4
    let at = scx_num::fmath::atan2(4., 3.);
    let through = |angle| plane(Point3::new(1., 0., 1.), angle);
    assert_eq!(ends(true, &through(at - 0.01)), [true; 2]);
    assert_eq!(ends(true, &through(at)), [false, true]);
    assert_eq!(ends(true, &through(at + 0.01)), [false, true]);
}

#[test]
fn a_cut_that_leaves_or_only_touches_the_circle_keeps_the_trim_rule() {
    let (s, c) = scx_num::fmath::sin_cos(0.1);
    for depth in [5., 6.] {
        let now = plane(Point3::new(depth * s, 0., depth * c), 0.1);
        assert_eq!(ends(true, &now), [false; 2], "{depth}");
    }
    // the first cut touching the circle at its top has no side to keep
    let top = Point3::new(0., 0., 5.);
    let now = plane(Point3::new(0., 0., 4.), 0.1);
    let was = plane(top, 0.);
    assert!(!continues_circle_cut(
        &circle(),
        true,
        Some(&was),
        &now,
        top,
        TOL
    ));
}
