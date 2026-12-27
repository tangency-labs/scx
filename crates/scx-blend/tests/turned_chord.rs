// Written for solidcorex. Apache-2.0.
//! Tilt the cylindrical wall of a segment after rounding its top chord.
//! Each straight rail of the round has two ends on that same wall.

#![allow(clippy::unwrap_used)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::BooleanOp;
use scx_brep::EdgeShape;
use scx_curve::Curve;
use scx_local::{Motion, move_faces};
use scx_num::vector3d::Vec3;
use scx_surface::{Surface, blend::Section};

use crate::sc::b3::{block, cylinder, full_clean, mm, op, p3, with_cx};

#[test]
fn the_two_ends_of_each_rail_follow_different_crossings() {
    let drum = cylinder([-1., 1., -8.1], [0., 0., 1.], 11., 17.);
    let cut = block([-18., -14., -10.], [14., 11.625, 12.]);
    let stock = op(&cut, &drum, BooleanOp::Intersect);
    let at = |x: f64, y: f64| (x - y).abs() < 1e-8;
    let chord = stock
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && [e.start(), e.end()]
                .iter()
                .all(|v| at(v.point().z, 8.9) && at(v.point().y, 11.625))
        })
        .unwrap();
    let ask = BlendAsk {
        edges: vec![chord.id()],
        size: Size::Radius(mm(0.35)),
        section: Section::Circle,
    };
    let body = with_cx(|cx| blend(&stock, &[ask], cx)).unwrap().done.body;
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(),Surface::Cylinder(c) if at(c.radius().mm(),11.)))
        .unwrap()
        .id();
    for angle in [-0.01_f64, 0.01] {
        let turn = Motion::Rotate {
            point: p3(-1., 1., 0.4),
            axis: Vec3::Y.length_and_unit().unwrap().1,
            angle,
        };
        let moved = with_cx(|cx| move_faces(&body, &[wall], turn, cx))
            .unwrap()
            .body;
        full_clean(&moved, "tilted segment");
        assert_eq!(moved.faces().len(), 5);
        // The rails stay on the original straight lines. On each, cut
        // the tilted cylinder analytically, checking both roots.
        for (y, z) in [(11.625, 8.55), (11.275, 8.9)] {
            let (s, c) = scx_num::fmath::sin_cos(angle);
            let mid = -1. + (z - 0.4) * s / c;
            let half = (121.0_f64 - (y - 1.) * (y - 1.)).sqrt() / c;
            let mut xs = moved
                .vertices()
                .map(scx_brep::Vertex::point)
                .filter(|p| at(p.y, y) && at(p.z, z))
                .map(|p| p.x)
                .collect::<Vec<_>>();
            xs.sort_by(f64::total_cmp);
            assert!(
                matches!(xs.as_slice(),[a,b] if at(*a,mid-half)&&at(*b,mid+half)),
                "{angle} {xs:?}"
            );
        }
    }
}
