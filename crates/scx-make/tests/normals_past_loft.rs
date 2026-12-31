// Written for solidcorex. Apache-2.0.
//! [`normals_past`] on a loft (the pin's
//! `normals_past_an_angle_reach_the_interface_with_a_point_of_the_face`, #36095): between
//! ellipses 30 x 20 at `x = 0` and 20 x 12 at `x = 100`, each four quarter conics, pulled along
//! `+y`. Its freeform side leans back on its `y < 0` half; its flat caps are square to the pull.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

use scx_bodyq::{NormalsPast, normals_past};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;

fn ellipse(x: f64, a: f64, b: f64) -> Section {
    let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let at = |[s, t]: [f64; 2]| Point2::new(s * a, t * b);
    let quarters = [
        [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]],
        [[0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]],
        [[-1.0, 0.0], [-1.0, -1.0], [0.0, -1.0]],
        [[0.0, -1.0], [1.0, -1.0], [1.0, 0.0]],
    ];
    let arc = |q: [[f64; 2]; 3]| {
        let [s, k, e] = q.map(at);
        Segment::conic(s, k, e, FRAC_1_SQRT_2).unwrap()
    };
    Section::new(frame, quarters.map(arc).to_vec())
}

#[test]
fn a_loft_s_side_leans_back_on_its_lower_half() {
    let sections = [ellipse(0.0, 30.0, 20.0), ellipse(100.0, 20.0, 12.0)];
    let doc = Document::default();
    let body = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let faces: Vec<_> = body.faces().map(scx_brep::Face::id).collect();
    let angle = FRAC_PI_2 + 0.01 * PI / 180.0;
    let mut budget = Budget::unlimited();
    let past = normals_past(&body, &faces, Vec3::Y, angle, &mut budget, &Stop::new()).unwrap();
    assert_eq!(past.len(), faces.len());
    let mut leaning = 0;
    for (f, p) in body.faces().zip(&past) {
        if matches!(f.surface(), Surface::Plane(_)) {
            assert_eq!(*p, NormalsPast::Nowhere);
        } else if let NormalsPast::Somewhere { point, .. } = p {
            leaning += 1;
            assert!(
                point.y < 0.0 && (0.0..=100.0).contains(&point.x),
                "{point:?}"
            );
        } else {
            // a side kept in pieces: one on the upper half leans back nowhere
            let bx = f.bounding_box().unwrap();
            assert!(*p == NormalsPast::Nowhere && bx.max().y > 0.0, "{p:?}");
        }
    }
    assert!(leaning > 0, "{past:?}");
}
