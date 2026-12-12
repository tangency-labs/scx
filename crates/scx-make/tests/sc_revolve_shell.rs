// Written for solidcorex. Apache-2.0.
//! SolidCraft `engine/src/tests.rs::revolve_a_spherical_shell_off_the_origin` (batch B11 of
//! row PF3018) as an scx library test: a half ring between arcs of radius 18.5 and 40, both
//! straight sides on the axis, revolved a whole turn on a sketch plane through the origin and
//! on one 10 above it. The body is the spherical shell either way: its volume is
//! `4/3 pi (40^3 - 18.5^3)`, every vertex lies on one of its two spheres about the plane's
//! origin, and it passes the Full check. (SolidCraft measured a third too much where its
//! tessellator met the faces closing on the axis off the origin.)

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The half ring right of the plane's y axis (the axis it turns about): out along the
/// radius-40 arc, in along the axis, back along the radius-18.5 arc, out along the axis.
fn half_ring() -> Vec<Segment> {
    let p = Point2::new;
    let o = p(0.0, 0.0);
    vec![
        Segment::arc(o, p(0.0, -40.0), p(0.0, 40.0), Sense::Forward),
        Segment::line(p(0.0, 40.0), p(0.0, 18.5)),
        Segment::arc(o, p(0.0, 18.5), p(0.0, -18.5), Sense::Reversed),
        Segment::line(p(0.0, -18.5), p(0.0, -40.0)),
    ]
}

fn shell_on(z: f64) -> Brep {
    let f = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    with_cx(|cx| {
        let region = Region::new(half_ring(), Vec::new(), cx.doc.resolution()).unwrap();
        revolve(&region, &f, Turn::Full, cx)
            .unwrap_or_else(|e| panic!("{z}: {e:?}"))
            .body
    })
}

#[test]
fn revolve_a_spherical_shell_off_the_origin() {
    let want = 4.0 / 3.0 * PI * (fmath::powi(40.0, 3) - fmath::powi(18.5, 3));
    for z in [0.0, 10.0] {
        let b = shell_on(z);
        let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "{z}: {report:?}"
        );
        let v = volume(
            &b,
            RelAccuracy::new(1e-12).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        assert!(
            (v - want).abs() < 1e-9 * want,
            "plane at z {z}: {v} vs {want}"
        );
        let c = Point3::new(0.0, 0.0, z);
        let radii: Vec<f64> = b.vertices().map(|v| (v.point() - c).length()).collect();
        assert!(
            radii
                .iter()
                .all(|r| (r - 40.0).abs() < 1e-9 || (r - 18.5).abs() < 1e-9),
            "plane at z {z}: {radii:?}"
        );
        for r in [40.0, 18.5] {
            assert!(
                radii.iter().any(|x| (x - r).abs() < 1e-9),
                "plane at z {z}: no vertex at {r}"
            );
        }
    }
}
