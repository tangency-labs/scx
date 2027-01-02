// Written for solidcorex. Apache-2.0.
//! Walls that touch one ball, moved alike, are the old figure scaled; no others are read so.

#![allow(clippy::unwrap_used)]

use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Surface};

use super::Scaled;

/// The ball's centre.
const AT: Point3 = Point3::new(3.0, -7.0, 11.0);

/// A wall about the axis through [`AT`] leaning by `lean`, touching the ball of radius `r` there and
/// growing by `slope`: a cylinder where that is zero. Its frame stands `back` before the ball.
fn wall(lean: f64, r: f64, slope: f64, back: f64) -> Surface {
    let z = Vec3::new(sin(lean), 0.0, cos(lean));
    let frame = Frame::new(AT - z * back, z, Vec3::Y).unwrap();
    let here = Length::from_mm(r * hypot(1.0, slope) - slope * back);
    if slope == 0.0 {
        return Surface::Cylinder(Cylinder::new(frame, here, Sense::Forward).unwrap());
    }
    Surface::Cone(Cone::new(frame, here, scx_num::fmath::atan(slope), Sense::Forward).unwrap())
}

fn moved(s: &Surface, d: f64) -> Surface {
    let d = Length::from_mm(d);
    match s {
        Surface::Cylinder(c) => Surface::Cylinder(c.offset(d).unwrap().0),
        Surface::Cone(c) => Surface::Cone(c.offset(d).unwrap().0),
        _ => unreachable!(),
    }
}

#[test]
fn walls_moved_alike_are_the_figure_scaled() {
    let p = Point3::new(5.0, 1.0, -2.0);
    for (a, b) in [(0.0, 0.3), (0.3, 0.0), (0.2, -0.3), (0.3, 0.1), (0.0, 0.0)] {
        let was = [wall(0.0, 4.0, a, 2.0), wall(0.25, 4.0, b, -1.0)];
        for d in [-2.5, -0.5, 0.5, 3.0] {
            let now = was.each_ref().map(|s| moved(s, d));
            for [i, j] in [[0, 1], [1, 0]] {
                let by = Scaled::of([&was[i], &was[j]], [&now[i], &now[j]], 1e-5).unwrap();
                let want = AT + (p - AT) * ((4.0 + d) / 4.0);
                assert!(by.place(p).distance(want) < 1e-12, "{a} {b} by {d}");
            }
        }
    }
}

#[test]
fn no_other_walls_are_read_so() {
    let (a, b) = (wall(0.0, 4.0, 0.0, 2.0), wall(0.25, 4.0, 0.3, 1.0));
    let none = |was: [&Surface; 2], now: [&Surface; 2]| Scaled::of(was, now, 1e-5).is_none();
    let (c, d) = (moved(&a, -1.0), moved(&b, -1.0));
    assert!(!none([&a, &b], [&c, &d]));
    // moved by two distances, leaning or growing otherwise, and with no one ball before
    assert!(none([&a, &b], [&c, &moved(&b, -1.1)]));
    assert!(none([&a, &b], [&c, &wall(0.26, 3.0, 0.3, 1.0)]));
    assert!(none([&a, &b], [&c, &wall(0.25, 3.0, 0.31, 1.0)]));
    assert!(none([&wall(0.0, 4.1, 0.0, 2.0), &b], [&c, &d]));
    // axes along one line have no one place to meet
    let e = wall(0.0, 4.0, 0.3, 1.0);
    assert!(none([&a, &e], [&c, &moved(&e, -1.0)]));
    // a wall of another kind
    assert!(none([&a, &b], [&c, &a]));
}
