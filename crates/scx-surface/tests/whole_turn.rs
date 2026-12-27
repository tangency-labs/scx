// Written for solidcorex. Apache-2.0.
//! PF7179: how far an ellipse stands from a cylinder's wall ([`scx_surface::conic_off_wall`]), and from
//! the image of the sinusoid written for it there ([`scx_surface::wave_gap`]), over a whole turn.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::TAU;

use scx_curve::{Curve, Curve2, Ellipse};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface, conic_off_wall, pcurve_of, wave_gap};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cylinder(o: Point3, z: Vec3, x: Vec3, r: f64, sense: Sense) -> Cylinder {
    Cylinder::new(Frame::new(o, z, x).unwrap(), mm(r), sense).unwrap()
}

/// The largest distances seen at 720 places of a turn: of `c` from `wall`, and of `c` from the image of
/// its pcurve there, with the two bounds.
fn seen_and_bound(wall: &Cylinder, c: &Curve, tag: &str) -> [(f64, f64); 2] {
    let over = Extent1d::new(0.0, TAU).unwrap();
    let s = Surface::Cylinder(*wall);
    let res = Resolution::new(mm(1e-5)).unwrap();
    let pc = pcurve_of(c, &s, over, res).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
    let Curve2::AngleWave(wave) = &pc else {
        panic!("{tag}: {pc:?}")
    };
    let (o, z) = (wall.frame().origin(), *wall.frame().z());
    let r = wall.radius();
    let (mut off, mut gap) = (0.0_f64, 0.0_f64);
    for i in 0..720 {
        let t = TAU * f64::from(i) / 720.0;
        let p = c.point(t);
        off = off.max((z.cross(p - o).length() - r.mm()).abs());
        gap = gap.max(s.point(pc.point(t)).distance(p));
    }
    [
        (off, conic_off_wall(c, (o, z), r).unwrap().mm()),
        (gap, wave_gap(wall, wave, c).unwrap().mm()),
    ]
}

/// The bisecting plane's ellipse of two cylinders of radius `r` leaning `lean`, about the point `d` off the
/// first's axis square to both, turned back where `back`.
fn ellipse(r: f64, lean: f64, d: f64, back: bool) -> Curve {
    let (s, c) = fmath::sin_cos(0.5 * lean);
    // The major axis runs along the sum of the axes, the minor square to both.
    let (long, across) = (Vec3::new(s, 0.0, c), Vec3::Y);
    let (z, sense) = if back {
        (across.cross(long), Sense::Reversed)
    } else {
        (long.cross(across), Sense::Forward)
    };
    let f = Frame::new(Point3::new(0.0, d, 0.0), z, long).unwrap();
    Curve::Ellipse(Ellipse::new(f, mm(r / s), mm(r), sense).unwrap())
}

/// Two walls of 15 whose axes pass `d` apart, the ellipse centred on the first's: on that wall and on the
/// image there to a rounding. It is `d` off the other's wall, and the sinusoid written there, which turns
/// evenly about that axis, is `d` off the ellipse at each parameter. Either wall first, the ellipse and
/// the walls run either way, and an ellipse of `1e4` along the axes.
#[test]
fn a_wall_beside_the_ellipses_centre_is_off_by_the_centres_distance() {
    for (lean, slack) in [(0.463_647_609, 1e-12), (3e-3, 1e-10)] {
        for d in [0.0, 8e-14, 1e-9, 1e-6] {
            for (back, sense) in [
                (false, Sense::Forward),
                (true, Sense::Forward),
                (false, Sense::Reversed),
                (true, Sense::Reversed),
            ] {
                let (s, c) = fmath::sin_cos(lean);
                let a = cylinder(Point3::ORIGIN, Vec3::Z, Vec3::X, 15.0, sense);
                let b = cylinder(
                    Point3::new(0.0, d, 0.0),
                    Vec3::new(s, 0.0, c),
                    Vec3::Y,
                    15.0,
                    sense,
                );
                for (centre, walls) in [(0.0, [&a, &b]), (d, [&b, &a])] {
                    let e = ellipse(15.0, lean, centre, back);
                    for (wall, want) in walls.into_iter().zip([0.0, d]) {
                        let tag =
                            format!("lean {lean} d {d:e} back {back} {sense:?} want {want:e}");
                        for (seen, bound) in seen_and_bound(wall, &e, &tag) {
                            assert!(seen <= bound + slack, "{tag}: {seen:e} past {bound:e}");
                            assert!(bound >= want, "{tag}: {bound:e}");
                            assert!(bound <= 1.01 * want + slack, "{tag}: {bound:e}");
                        }
                    }
                }
            }
        }
    }
}

/// An ellipse that is no section of the wall, a hundredth too wide across it: `0.01` off the wall at its
/// minor axis, and off the sinusoid's image by as much.
#[test]
fn an_ellipse_too_wide_is_off_by_what_it_is_too_wide() {
    let wall = cylinder(Point3::ORIGIN, Vec3::Z, Vec3::X, 15.0, Sense::Forward);
    let Curve::Ellipse(e) = ellipse(15.0, 0.5, 0.0, false) else {
        panic!("an ellipse")
    };
    let wide = Curve::Ellipse(Ellipse::new(*e.frame(), e.semi_x(), mm(15.01), e.sense()).unwrap());
    let off = conic_off_wall(&wide, (Point3::ORIGIN, Vec3::Z), mm(15.0)).unwrap();
    assert!(off.mm() >= 0.01 - 1e-14 && off.mm() <= 0.010_1, "{off:?}");
    let over = Extent1d::new(0.0, TAU).unwrap();
    let res = Resolution::new(mm(1e-5)).unwrap();
    let on = pcurve_of(&Curve::Ellipse(e), &Surface::Cylinder(wall), over, res).unwrap();
    let Curve2::AngleWave(wave) = on else {
        panic!("{on:?}")
    };
    let gap = wave_gap(&wall, &wave, &wide).unwrap();
    assert!(gap.mm() >= 0.01 - 1e-14 && gap.mm() <= 0.010_1, "{gap:?}");
}

/// Only a fraction of a nanoradian of a very long ellipse is used.
/// Its long axis lies almost along the ruling of the cylinder.
#[test]
fn the_lift_of_a_short_arc_resolves_the_allowance_in_both_directions() {
    use scx_curve::{AngleWave2, Ellipse2};
    use scx_num::{
        frame::Frame2,
        vector2d::{Point2, Vec2},
    };

    use scx_num::budget::{Budget, Stop};
    use scx_surface::{Aim, NEAR, pcurve_edge_gap};
    let wall = cylinder(Point3::ORIGIN, Vec3::Z, Vec3::X, 11., Sense::Forward);
    let long = 5.1e9;
    let x = Vec3::new(11. / long, 0., 1.);
    let at = Frame::new(Point3::ORIGIN, x.cross(Vec3::Y), x).unwrap();
    let t = -0.25 * TAU;
    let span = Extent1d::new(t + 0.8e-10, t + 1.5e-10).unwrap();
    let allowance = 1e-5;
    let aim = Aim::Decide {
        allowance,
        width: NEAR * allowance,
    };
    for sense in [Sense::Forward, Sense::Reversed] {
        let c = Curve::Ellipse(Ellipse::new(at, mm(long), mm(11.), sense).unwrap());
        for shift in [0., 2. * allowance] {
            let wave = AngleWave2::new(wall.arcs(), 0., sense, shift, long, 0.).unwrap();
            let flat = Frame2::new(Point2::new(shift, 0.), Vec2::new(1., 0.)).unwrap();
            let uv = Ellipse2::new(flat, mm(long), mm(11.), sense).unwrap();
            for (surface, pcurve) in [
                (Surface::Cylinder(wall), Curve2::AngleWave(wave)),
                (
                    Surface::Plane(scx_surface::Plane::new(at)),
                    Curve2::Ellipse(uv),
                ),
            ] {
                let gap = pcurve_edge_gap(
                    &surface,
                    &pcurve,
                    &c,
                    &span,
                    aim,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap();
                assert_eq!(gap.exceeds(allowance), Some(shift > 0.), "{gap:?}");
            }
        }
    }
}
