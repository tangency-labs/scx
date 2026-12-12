// Written for solidcorex. Apache-2.0.
//! SolidCraft's `display_plans_stay_within_the_chord_tolerance`
//! (`crates/kernel-solidcore/src/display_plan_tests.rs`, PF3018 batch B31), its pocket in a
//! sphere: the ball of radius 10 less the box (-2, -2, 5)-(2, 2, 11), so its sphere face is
//! trimmed round a pocket and laid out as no grid. Every triangle of its display mesh lies
//! within the chord of its face's surface (sampled at seven points a triangle, against the
//! surface's closed-form distance), at chords 0.1 and 0.01. (The ball and the torus alone are
//! scx-tess `curved.rs::every_primitive_is_closed_on_its_surfaces_and_within_the_chord`.)

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, sqrt};
use scx_surface::Surface;
use scx_tess::{MeshTolerance, plan, spec_for};
use scx_testkit::bodies::made::sphere;

use scx_boolean::BooleanOp;

use crate::sc::{clean, cuboid, frame, mm, run};

/// The distance of `q` from a plane or a sphere.
fn distance(surface: &Surface, q: Point3) -> f64 {
    let local = |f: &Frame| {
        let d = q - f.origin();
        (
            d.dot(f.x().as_vec()),
            d.dot(f.y().as_vec()),
            d.dot(f.z().as_vec()),
        )
    };
    match surface {
        Surface::Plane(s) => local(s.frame()).2.abs(),
        Surface::Sphere(s) => {
            let (x, y, z) = local(s.frame());
            (sqrt(x * x + y * y + z * z) - s.radius().mm()).abs()
        }
        other => panic!("not a face of the pocket: {other:?}"),
    }
}

/// Seven points of the triangle `a b c`: its centroid, its sides' midpoints and three inner
/// points.
fn samples(a: Point3, b: Point3, c: Point3) -> Vec<Point3> {
    let w = [
        [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
        [0.5, 0.5, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0],
        [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0],
        [1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0],
    ];
    w.iter()
        .map(|[x, y, z]| {
            Point3::new(
                x * a.x + y * b.x + z * c.x,
                x * a.y + y * b.y + z * c.y,
                x * a.z + y * b.z + z * c.z,
            )
        })
        .collect()
}

#[test]
fn a_pocket_in_a_sphere_stays_within_the_chord_tolerance() {
    let ball: Brep = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        mm(10.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let pocket = run(
        &ball,
        &cuboid([-2.0, -2.0, 5.0], [2.0, 2.0, 11.0]),
        BooleanOp::Subtract,
    );
    clean(&pocket, 1, "pocket in a sphere");
    for chord in [0.1, 0.01] {
        let spec = spec_for(&MeshTolerance::chord(chord), &pocket).unwrap();
        let (m, stats) = plan(&pocket, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(stats.unmeshed.is_empty(), "{:?}", stats.unmeshed);
        let mut worst: f64 = 0.0;
        for (t, f) in m.triangles.iter().zip(&m.face_of) {
            let face = pocket.face(scx_tess::face_id(*f)).unwrap();
            let [a, b, c] = t.map(|i| m.positions[i as usize]);
            for q in samples(a, b, c) {
                worst = worst.max(distance(face.surface(), q));
            }
        }
        assert!(worst <= chord * 1.05, "at {chord}: chord {worst}");
    }
}
