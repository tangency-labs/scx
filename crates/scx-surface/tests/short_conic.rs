// Written for solidcorex. Apache-2.0.
//! Narrow arcs of a conic shared by a cylinder and a plane.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::TAU;

use scx_curve::{Curve, Curve2, Ellipse};
use scx_num::extent1d::Extent1d;

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn cylinder(o: Point3, z: Vec3, x: Vec3, r: f64, sense: Sense) -> Cylinder {
    Cylinder::new(Frame::new(o, z, x).unwrap(), mm(r), sense).unwrap()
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

#[test]
fn the_angular_row_certifies_a_full_turn_but_rejects_an_off_axis_lift() {
    use scx_curve::{AngleAxis, AngleLine2};
    use scx_num::{
        budget::{Budget, Stop},
        extent2d::Extent2d,
        math::Affine,
    };
    use scx_surface::{Aim, pcurve_edge_gap};
    let cyl = cylinder(Point3::ORIGIN, Vec3::Z, Vec3::X, 10., Sense::Forward);
    let arcs = cyl.arcs();
    let domain = Extent2d::from_bounds(0., -2., arcs.length(), 2.).unwrap();
    let m = Affine::from_axes(Vec3::X * 1.25, Vec3::Y, Vec3::Z, Point3::ORIGIN);
    let wall = Surface::from(cyl.to_nurbs(&domain).unwrap())
        .transformed(&m)
        .unwrap()
        .0;
    let goal = 1e-5;
    for sense in [Sense::Forward, Sense::Reversed] {
        let start = if sense == Sense::Forward { 0. } else { TAU };
        let uv =
            Curve2::AngleLine(AngleLine2::new(arcs, AngleAxis::U, start, sense, 0., 0.).unwrap());
        for shift in [0., 2. * goal] {
            let frame = Frame::new(Point3::new(0., 0., shift), Vec3::Z, Vec3::X).unwrap();
            let ellipse = Curve::Ellipse(Ellipse::new(frame, mm(12.5), mm(10.), sense).unwrap());
            let mut budget = Budget::new(if shift == 0. { 64 } else { 100_000 });
            let result = pcurve_edge_gap(
                &wall,
                &uv,
                &ellipse,
                &Extent1d::new(0., TAU).unwrap(),
                Aim::Decide {
                    allowance: goal,
                    width: goal * 0.001,
                },
                &mut budget,
                &Stop::new(),
            )
            .unwrap();
            assert_eq!(result.exceeds(goal), Some(shift > 0.));
        }
    }
}
