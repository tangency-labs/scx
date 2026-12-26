// Written for solidcorex. Apache-2.0.
//! PF8764: a plate's wall that touches a wedge's long wall at the wedge's two ends alone and bows
//! `0.04` off it between them. The wedge's top crosses the plate's wall `5.1e-5` from the corner at
//! both ends, as it does where the two walls are copies of one plane, but between them the section
//! runs `(8e-6 + bow) / slope` from the corner's edge, a quarter of a millimetre halfway. So no
//! crossing is read as by a shared wall, and the section stands.

use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::bowed_prism;
use scx_testkit::bodies::made::{Region, Segment, Span, extrude};

use super::run;
use crate::faceface::{Section, face_face};
use crate::geom::Operands;

const SLOPE: f64 = 0.1584;
const GAP: f64 = 8e-6;
const BOW: f64 = 0.04;

/// The wedge, `GAP` below the plate's wall, over the heights 1 to 4.
fn wedge() -> Brep {
    let doc = Document::default();
    let p =
        [[-10.0, -10.0 * SLOPE - GAP], [0.0, -GAP], [-10.0, -GAP]].map(|[x, y]| Point2::new(x, y));
    let sides = vec![
        Segment::line(p[0], p[1]),
        Segment::line(p[1], p[2]),
        Segment::line(p[2], p[0]),
    ];
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(1.0), Length::from_mm(4.0));
    extrude(&region, &frame, span, &doc).unwrap().body
}

#[test]
fn a_section_between_two_corners_of_a_bowed_wall_stands() {
    let foot = -10.0 * SLOPE;
    let outline = [
        [-10.0, foot],
        [0.0, 0.0],
        [4.0, 4.0],
        [4.0, 14.0],
        [-14.0, 14.0],
        [-14.0, foot],
    ];
    let doc = Document::default();
    let plate = bowed_prism(&outline, 5.0, (BOW, [1.0, 4.0]), &doc).unwrap();
    let (plate, wedge) = (plate.finish(&doc).unwrap().0, wedge());
    // halfway up, where the wedge's top meets the plate's wall
    let half = Point3::new(-(GAP + BOW) / SLOPE, -GAP, 2.5);
    for (a, b) in [(&plate, &wedge), (&wedge, &plate)] {
        let mut met = run(a, b).unwrap();
        let read = met.touches.iter().filter(|t| t.corner.is_some()).count();
        assert_eq!(
            read, 0,
            "crossings read by a shared wall: {:?}",
            met.touches
        );
        let ops = Operands { a, b };
        let got = face_face(ops, &mut met, &mut Budget::unlimited(), &Stop::new()).unwrap();
        let passes = |s: &Section| {
            (0..=1000).any(|i| {
                let t = s.t.min() + (s.t.max() - s.t.min()) * f64::from(i) / 1000.0;
                s.curve.point(t).distance(half) < 5e-3
            })
        };
        assert!(
            got.sections.iter().any(passes),
            "the section halfway is gone"
        );
    }
}
