// Written for solidcorex. Apache-2.0.
//! SolidCraft's `tests.rs::loft_joins_a_corner_to_the_middle_of_a_rounded_corner`
//! (`crates/kernel-solidcore/src/tests.rs`, row PF3018) as an scx library test: a 40 x 20
//! square lofted 20 up to the same rectangle with its corners rounded R4, and back. Matched,
//! each section has 12 vertices; the loft is symmetric about both middle planes, so its centre
//! of volume is (20, 10); and each square corner joins one wall edge, ending on its rounded
//! corner within 10 degrees of the arc's middle. (Listed with the blend tests; it is a loft.)

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeShape};
use scx_make::loft::{Loft, Section, loft, matched_sections};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Segment, Sense};

const W: f64 = 40.0;
const H: f64 = 20.0;
const R: f64 = 4.0;

fn p2(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(p2(a.0, a.1), p2(b.0, b.1))
}

/// The quarter arc of radius [`R`] about `c` from angle `start`, counter-clockwise.
fn corner(c: (f64, f64), start: f64) -> Segment {
    let at = |a: f64| p2(c.0 + R * fmath::cos(a), c.1 + R * fmath::sin(a));
    Segment::arc(
        p2(c.0, c.1),
        at(start),
        at(start + PI / 2.0),
        Sense::Forward,
    )
}

fn rounded() -> Vec<Segment> {
    vec![
        line((R, 0.0), (W - R, 0.0)),
        corner((W - R, R), -PI / 2.0),
        line((W, R), (W, H - R)),
        corner((W - R, H - R), 0.0),
        line((W - R, H), (R, H)),
        corner((R, H - R), PI / 2.0),
        line((0.0, H - R), (0.0, R)),
        corner((R, R), PI),
    ]
}

fn square() -> Vec<Segment> {
    let p = [(0.0, 0.0), (W, 0.0), (W, H), (0.0, H)];
    (0..4).map(|i| line(p[i], p[(i + 1) % 4])).collect()
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// Each edge's two end points.
fn edge_ends(b: &Brep) -> Vec<(Point3, Point3)> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some((curve.point(interval.min()), curve.point(interval.max())))
            }
            EdgeShape::Collapsed => None,
        })
        .collect()
}

#[test]
#[ignore = "PF3053: a square corner is matched 15 degrees off its rounded corner's middle"]
fn loft_joins_a_corner_to_the_middle_of_a_rounded_corner() {
    let doc = Document::default();
    for square_first in [true, false] {
        let secs = if square_first {
            [
                Section::new(level(0.0), square()),
                Section::new(level(20.0), rounded()),
            ]
        } else {
            [
                Section::new(level(0.0), rounded()),
                Section::new(level(20.0), square()),
            ]
        };
        let how = Loft::default();
        let matched = matched_sections(&secs, &how, &[], &mut PlainCx::new().cx(&doc)).unwrap();
        assert!(
            matched.iter().all(|m| m.segments.len() == 12),
            "12 vertices in each section"
        );
        let body = loft(&secs, &how, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
        let m = mass(
            &body,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let c = m.centroid().unwrap();
        assert!(
            (c.x - W / 2.0).abs() < 1e-9 && (c.y - H / 2.0).abs() < 1e-9,
            "centre of volume {c:?}"
        );
        let z = if square_first { 0.0 } else { 20.0 };
        for (x, y, cx, cy) in [
            (0.0, 0.0, R, R),
            (W, 0.0, W - R, R),
            (W, H, W - R, H - R),
            (0.0, H, R, H - R),
        ] {
            let at = Point3::new(x, y, z);
            let ends: Vec<Point3> = edge_ends(&body)
                .into_iter()
                .filter_map(|(a, b)| {
                    if (a - at).length() < 1e-6 {
                        Some(b)
                    } else if (b - at).length() < 1e-6 {
                        Some(a)
                    } else {
                        None
                    }
                })
                .filter(|q| (q.z - 20.0 + z).abs() < 1e-6)
                .collect();
            // on the rounded corner, within 10 degrees of its middle
            let diagonal = (x - cx, y - cy);
            let near_middle = |q: &Point3| {
                let d = (q.x - cx, q.y - cy);
                let len = fmath::hypot(d.0, d.1);
                (len - R).abs() < 1e-9
                    && (d.0 * diagonal.0 + d.1 * diagonal.1)
                        / (len * fmath::hypot(diagonal.0, diagonal.1))
                        > fmath::cos(10f64.to_radians())
            };
            assert!(
                ends.len() == 1 && ends.iter().all(near_middle),
                "corner ({x}, {y}) joins {ends:?}"
            );
        }
    }
}
