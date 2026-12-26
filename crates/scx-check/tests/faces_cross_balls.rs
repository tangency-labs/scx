// Written for solidcorex. Apache-2.0.
//! Two caps of two balls, no edge shared (row `PF8798`): what a plane square to the line of the
//! centres parts is clean for little work however near the centres are, and what bulges over that
//! plane is still found, though the caps' rims lie well either side of it.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, FaceRecord, RegionId, ShellRecord, VertexRecord,
};
use scx_check::{Finding, Findings, faces_cross};
use scx_curve::{Circle, Curve};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Sphere, Surface};

/// The line of the centres: no axis of the world.
fn along() -> Vec3 {
    Vec3::new(2.0, 1.0, 2.0) * (1.0 / 3.0)
}

/// A direction square to [`along`].
fn square() -> Vec3 {
    Vec3::new(1.0, 0.0, -1.0) * 0.5f64.sqrt()
}

/// For each `(at, way)`: the ball of radius 1 with its centre `at` along the line, the part of it
/// more than `rim` along `way` times the line from that centre.
fn caps(caps: [(f64, f64); 2], rim: f64) -> Brep {
    let doc = Document::default();
    let mut d = Draft::new();
    for (at, way) in caps {
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let (centre, up) = (Point3::new(0.0, 0.0, 0.0) + along() * at, along() * way);
        let r = (1.0 - rim * rim).sqrt();
        let circle = Circle::new(
            Frame::new(centre + up * rim, up, square()).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let curve = Curve::Circle(circle);
        let over = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        let v = d.add_vertex(VertexRecord::new(curve.point(0.0))).unwrap();
        let edge = d
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve,
                    interval: over,
                },
                [v, v],
            ))
            .unwrap();
        // The ball's poles are square to the line: neither is on a cap.
        let ball = Sphere::new(
            Frame::new(centre, square(), up).unwrap(),
            Length::from_mm(1.0),
            Sense::Forward,
        );
        let ball = Surface::Sphere(ball.unwrap());
        let loops = d
            .exact_loops(&ball, &[vec![(edge, Sense::Forward)]], &doc)
            .unwrap();
        d.add_face(FaceRecord::new(ball, [shell, shell], loops))
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The crossings found, and the work it took.
fn found(b: &Brep) -> (Findings, u64) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = faces_cross(b, &mut cx).unwrap();
    (f, scratch.charged())
}

/// Two caps that look away from each other, their centres `e` apart: their rims are `e + 0.02`
/// apart along the line and nothing of either is nearer the other.
#[test]
fn caps_either_side_of_a_plane_are_clean_however_near_their_centres_are() {
    let work = [0.2, 2e-2, 2e-3, 2e-4, 0.0].map(|e| {
        let (f, work) = found(&caps([(0.0, -1.0), (e, 1.0)], 0.01));
        assert!(
            f.is_clean() && f.undecided.is_empty(),
            "{e}: {:?} {:?}",
            f.list,
            f.undecided
        );
        work
    });
    // the first four are parted by the plane between them, each for the same work
    assert!(work[..4].iter().all(|w| *w <= 2 * work[0]), "{work:?}");
}

/// Two caps that look at each other, their rims half a radius out of the centres: the rims never
/// meet, and the caps cross where the balls reach over each other, by the middle plane.
#[test]
fn caps_that_bulge_over_the_plane_between_their_rims_are_found() {
    for e in [1.8, 1.99] {
        let (f, _) = found(&caps([(0.0, 1.0), (e, -1.0)], 0.5));
        let [Finding::FacesCross { witness, .. }] = &f.list[..] else {
            panic!("{e}: {:?} {:?}", f.list, f.undecided);
        };
        let h = witness.to_vec().dot(along());
        assert!((h - 0.5 * e).abs() < 1e-5, "{e}: {witness:?}");
    }
    let (f, _) = found(&caps([(0.0, 1.0), (2.01, -1.0)], 0.5));
    assert!(f.is_clean() && f.undecided.is_empty(), "{:?}", f.undecided);
}
