// Written for solidcorex. Apache-2.0.
//! SolidCraft's `a_spheres_and_a_cylinders_seams_are_smooth_and_their_rims_creases`
//! (`crates/kernel-solidcore/src/smooth_edges.rs`, PF3018 batch B28), restated on the query
//! SolidCraft's smooth-edge flags stand for, [`convex_mid`] at its half-degree smooth angle: a
//! sphere's seam and a cylinder's seam join one face to itself tangentially; a cylinder's rims
//! are convex creases.

#![allow(clippy::unwrap_used)]

use scx_bodyq::{Convexity, convex_mid};
use scx_brep::{Document, EdgeShape};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{cylinder, sphere};

/// SolidCraft's smooth angle: half a degree.
const SMOOTH: f64 = 0.5 * core::f64::consts::PI / 180.0;

fn xy() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

#[test]
fn a_spheres_and_a_cylinders_seams_are_smooth_and_their_rims_creases() {
    let d = Document::default();
    let ball = sphere(&xy(), Length::from_mm(10.0), &d).unwrap().body;
    let mut seams = 0;
    for e in ball.edges() {
        if matches!(e.shape(), EdgeShape::Curve { .. }) {
            assert_eq!(
                convex_mid(&ball, e.id(), SMOOTH).unwrap(),
                Convexity::Tangent,
                "sphere"
            );
            seams += 1;
        }
    }
    assert!(seams >= 1, "sphere: a seam");
    let rod = cylinder(&xy(), Length::from_mm(8.0), Length::from_mm(20.0), &d)
        .unwrap()
        .body;
    let (mut seam, mut rims) = (0, 0);
    for e in rod.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
        let upright = (a.z - b.z).abs() > 19.0;
        let got = convex_mid(&rod, e.id(), SMOOTH).unwrap();
        if upright {
            assert_eq!(got, Convexity::Tangent, "cylinder seam");
            seam += 1;
        } else {
            assert_eq!(got, Convexity::Convex, "cylinder rim: a crease");
            rims += 1;
        }
    }
    assert_eq!((seam, rims), (1, 2));
}
