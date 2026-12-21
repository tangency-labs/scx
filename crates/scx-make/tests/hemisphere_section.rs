// Written for solidcorex. Apache-2.0.
//! The pin's `hemisphere_sections_keep_the_shared_equator_in_both_orders` (#33583,
//! repin-c22): a ball of radius 5 turned from a half disc drawn as two quarter arcs is two
//! hemisphere faces sharing the equator. The plane through the equator sections either face
//! alone in that equator, a circle of length 10 pi on the plane and the sphere, whichever
//! arc the profile gives first.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::TAU;

use scx_boolean::face_section;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::{Turn, revolve_joined};
use scx_mass::{RelAccuracy, edge_length};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The ball of radius 5 about the origin, turned about the world y axis (the profile's y),
/// its half disc's two quarter arcs each their own wall: the lower first, or the upper.
fn ball(upper_first: bool) -> Brep {
    let lower = Segment::arc(p(0.0, 0.0), p(0.0, -5.0), p(5.0, 0.0), Sense::Forward);
    let upper = Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(0.0, 5.0), Sense::Forward);
    let axis = Segment::line(p(0.0, 5.0), p(0.0, -5.0));
    let segments = if upper_first {
        vec![upper, axis, lower]
    } else {
        vec![lower, upper, axis]
    };
    let doc = Document::default();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    revolve_joined(
        &region,
        &[],
        &frame,
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

#[test]
fn hemisphere_sections_keep_the_shared_equator_in_both_orders() {
    let doc = Document::default();
    let by = Surface::Plane(Plane::new(
        Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::Z).unwrap(),
    ));
    for upper_first in [false, true] {
        let body = ball(upper_first);
        assert_eq!(
            body.faces().count(),
            2,
            "two hemispheres, upper first {upper_first}"
        );
        for face in body.faces().map(scx_brep::Face::id) {
            let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let wire = face_section(&body, face, &by, &mut cx)
                .unwrap_or_else(|e| panic!("{upper_first} {face:?}: {e:?}"))
                .body;
            let mut length = 0.0;
            for e in wire.edges() {
                length += edge_length(
                    e,
                    RelAccuracy::new(1e-10).unwrap(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                for k in 0..=8 {
                    let q = curve.point(interval.min() + interval.length() * f64::from(k) / 8.0);
                    assert!(
                        q.y.abs() < 1e-9,
                        "{upper_first} {face:?}: {q:?} off the plane"
                    );
                    let r = (q.x * q.x + q.z * q.z).sqrt();
                    assert!(
                        (r - 5.0).abs() < 1e-9,
                        "{upper_first} {face:?}: {q:?} off the ball"
                    );
                }
            }
            assert!(
                (length - TAU * 5.0).abs() < 1e-8,
                "{upper_first} {face:?}: the section is {length} long, not the equator"
            );
        }
    }
}
