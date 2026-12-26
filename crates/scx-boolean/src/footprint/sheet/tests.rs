// Written for solidcorex. Apache-2.0.
//! The volume a film gains under a wall that leans, counted point by point from the shapes' own
//! formulas, against the bound: a cone and a ring under a film with each kind of wall.
#![allow(clippy::unwrap_used)]

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

use super::*;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame at `o` along `z`, its x axis beside `x`.
fn frame(o: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(o, z, x).unwrap()
}

/// The point at the angles or lengths `(s, t)` and the outward unit normal there.
type Read = Box<dyn Fn(f64, f64) -> (Point3, Vec3)>;
/// Whether a point is inside a wall.
type Within = Box<dyn Fn(Point3) -> bool>;

/// A wall: its surface and its inside.
struct Wall {
    name: &'static str,
    surface: Surface,
    inside: Within,
}

/// Each kind of wall through `q`, its outward normal there `m`, `t` square to it.
fn walls(q: Point3, m: Vec3, t: Vec3) -> Vec<Wall> {
    let flat = Surface::Plane(Plane::new(frame(q, m, t)));
    let r = 2.0;
    let c = q - m * r;
    let axis = frame(c, t, m);
    let ball = Sphere::new(axis, mm(r), Sense::Forward).unwrap();
    let post = Cylinder::new(axis, mm(r), Sense::Forward).unwrap();
    let half: f64 = 0.3;
    let (sin, cos) = scx_num::fmath::sin_cos(half);
    let tilted = Cone::new(axis, mm(r), half, Sense::Forward).unwrap();
    // A ring whose outer rim passes `q`.
    let (big, small) = (3.0, 1.0);
    let hub = q - m * (big + small);
    let ring = Torus::new(frame(hub, t, m), mm(big), mm(small), Sense::Forward).unwrap();
    let within_ring = move |p: Point3| {
        let from = p - hub;
        let up = from.dot(t);
        let aside = (from - t * up).length() - big;
        aside * aside + up * up < small * small
    };
    vec![
        Wall {
            name: "plane",
            surface: flat,
            inside: Box::new(move |p| (p - q).dot(m) < 0.0),
        },
        Wall {
            name: "ball",
            surface: Surface::Sphere(ball),
            inside: Box::new(move |p| (p - c).length() < r),
        },
        Wall {
            name: "cylinder",
            surface: Surface::Cylinder(post),
            inside: Box::new(move |p| (p - c).cross(t).length() < r),
        },
        Wall {
            name: "cone",
            surface: Surface::Cone(tilted),
            inside: Box::new(move |p| {
                let up = (p - c).dot(t);
                (p - c).cross(t).length() < r + sin / cos * up
            }),
        },
        Wall {
            name: "torus",
            surface: Surface::Torus(ring),
            inside: Box::new(within_ring),
        },
    ]
}

/// Each surface under a film: its name, itself and its points over a patch one wide.
fn sheets() -> Vec<(&'static str, Surface, Read)> {
    let (sin, cos) = scx_num::fmath::sin_cos(0.4);
    let slope = sin / cos;
    let cone = Cone::new(Frame::WORLD, mm(5.0), 0.4, Sense::Forward).unwrap();
    let (big, small) = (6.0, 2.0);
    let torus = Torus::new(Frame::WORLD, mm(big), mm(small), Sense::Forward).unwrap();
    let ring = move |s: f64, t: f64| {
        let ((sa, ca), (sb, cb)) = (
            scx_num::fmath::sin_cos(0.5 + s / 7.0),
            scx_num::fmath::sin_cos(0.8 + t / small),
        );
        let n = Vec3::new(ca * cb, sa * cb, sb);
        let hub = Point3::new(big * ca, big * sa, 0.0);
        (hub + n * small, n)
    };
    vec![
        (
            "cone",
            Surface::Cone(cone),
            Box::new(move |s, t| {
                let (sa, ca) = scx_num::fmath::sin_cos(0.5 + s / 5.0);
                let up = t * cos;
                let r = 5.0 + slope * up;
                (
                    Point3::new(r * ca, r * sa, up),
                    Vec3::new(ca * cos, sa * cos, -sin),
                )
            }),
        ),
        ("torus", Surface::Torus(torus), Box::new(ring)),
    ]
}

/// PF7597: over a patch one wide, the film `deep` high inside a wall that leans 45 degrees either
/// way holds more than the wall's inside at its foot does. What it holds more, counted at 200 by 200
/// feet and 8 heights, is no more than the wall's area within the film times its height.
#[test]
fn what_a_film_gains_under_a_leaning_wall_is_in_the_walls_area() {
    let n = 200_u32;
    let at = |i: u32| (f64::from(i) + 0.5) / f64::from(n) - 0.5;
    for (name, on, point) in sheets() {
        let (q, up) = point(0.01, 0.02);
        let (east, _) = point(0.11, 0.02);
        let flat = east - q;
        let t = up.cross(flat) * (1.0 / up.cross(flat).length());
        let side = t.cross(up);
        // All of the patch and the film over it.
        let r = Vec3::new(1.5, 1.5, 1.5);
        let all = Extent3d::from_corners(q - r, q + r).unwrap();
        for lean in [-1.0, 1.0] {
            let m = (side + up * lean) * core::f64::consts::FRAC_1_SQRT_2;
            for wall in walls(q, m, t) {
                for deep in [1e-2, 2.5e-3] {
                    let mut gained = 0_u32;
                    for (i, j) in (0..n).flat_map(|i| (0..n).map(move |j| (i, j))) {
                        let (p, up) = point(at(i), at(j));
                        if (wall.inside)(p) {
                            continue;
                        }
                        for k in 0..8 {
                            let h = deep * (f64::from(k) + 0.5) / 8.0;
                            gained += u32::from((wall.inside)(p + up * h));
                        }
                    }
                    let counted = f64::from(gained) / f64::from(n * n) * deep / 8.0;
                    let (grow, _) = growth(&on, deep).unwrap();
                    let area = near(&on, &wall.surface, &all, deep).unwrap();
                    let bound = area * deep * grow;
                    let tag = format!("{name}, {} leaning {lean}, {deep}", wall.name);
                    assert!(
                        bound >= counted && bound.is_finite(),
                        "{tag}: {bound} {counted}"
                    );
                    // A wall that leans out of the film loses under it instead.
                    assert!(lean > 0.0 || counted > 0.0, "{tag}");
                }
            }
        }
    }
}

/// A wall's area within a film is read closely: a plane through a ring's axis cuts it in two
/// circles, square to it, so what lies within `band` of the ring is `2 band` wide round each.
#[test]
fn a_walls_area_within_a_film_is_read_closely() {
    let torus = Torus::new(Frame::WORLD, mm(6.0), mm(2.0), Sense::Forward).unwrap();
    let on = Surface::Torus(torus);
    let wall = Surface::Plane(Plane::new(frame(Point3::ORIGIN, Vec3::Y, Vec3::X)));
    let band = 0.01;
    let r = Vec3::new(9.0, 9.0, 9.0);
    let all = Extent3d::from_corners(Point3::ORIGIN - r, Point3::ORIGIN + r).unwrap();
    let area = near(&on, &wall, &all, band).unwrap();
    let want = 2.0 * 2.0 * PI * 2.0 * 2.0 * band;
    assert!(area >= want && area <= 12.0 * want, "{area} {want}");
}

/// The areas of offsets of a ring, by `4 pi^2 R r`, and of a cone's side near its apex: no more
/// than the growth says, and it is near one where the film is thin.
#[test]
fn a_section_off_a_bent_surface_is_no_larger_than_its_growth() {
    let torus = Torus::new(Frame::WORLD, mm(5.0), mm(2.0), Sense::Forward).unwrap();
    let ring = Surface::Torus(torus);
    for band in [1e-2, 1e-5] {
        let (grow, whole) = growth(&ring, band).unwrap();
        let area = |r: f64| 4.0 * PI * PI * 5.0 * r;
        assert!(area(2.0) * grow >= area(2.0 + band), "{grow}");
        assert!(grow <= 1.0 + 3.0 * band && whole <= 0.0, "{grow} {whole}");
    }
    let cone = Surface::Cone(Cone::new(Frame::WORLD, mm(0.0), 0.4, Sense::Forward).unwrap());
    let band = 1e-3;
    let (grow, whole) = growth(&cone, band).unwrap();
    // A shell one band thick on the cone's outside, out to 1 along its side.
    let (sin, cos) = scx_num::fmath::sin_cos(0.4);
    let (side, bent) = (PI * sin, PI * cos * band);
    let shell = band * (side + bent) + 4.0 * band * band * band;
    let bound = side * band * grow + whole;
    assert!(bound >= shell && bound <= 1.2 * shell, "{bound} {shell}");
}
