// Written for solidcorex. Apache-2.0.
//! Heal a round clipped by two planes on a tilted cylinder. The
//! original cylinder rim is the independent target for the repair.
#![allow(clippy::unwrap_used)]

use crate::sc::b3::{close, full_clean, has_vertex, vol};
use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Document, EdgeShape, op::PlainCx};
use scx_curve::Curve;
use scx_local::delete_faces;
use scx_num::{
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_surface::blend::Section;

#[test]
fn removing_the_round_and_its_end_faces_restores_the_original_rim() {
    let d = Document::default();
    for (alpha, radius) in [(0.05_f64, 0.5), (0.04, 0.4)] {
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&d);
        let (s, c) = scx_num::fmath::sin_cos(alpha);
        let mm = Length::from_mm;
        let base = Frame::new(Point3::new(-10., -11.875, -9.5), Vec3::Z, Vec3::X).unwrap();
        let frame = Frame::new(
            Point3::new(-1. + 8.5 * s, 1., 0.4 - 8.5 * c),
            Vec3::new(-s, 0., c),
            Vec3::new(c, 0., s),
        )
        .unwrap();
        let drum = scx_make::cylinder(&frame, mm(11.), mm(17.), cx)
            .unwrap()
            .body;
        let block = scx_make::block(&base, [mm(20.), mm(23.75), mm(19.)], cx)
            .unwrap()
            .body;
        let stock = boolean(&block, &drum, BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let edge = stock.edges().find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            ) && [e.start(), e.end()]
                .iter()
                .all(|v| v.point().z < -6. && v.point().y > 0. && v.point().x > 0.)
        });
        let edge = edge.unwrap();
        let ask = BlendAsk {
            edges: vec![edge.id()],
            size: Size::Radius(mm(radius)),
            section: Section::Circle,
        };
        let b = blend(&stock, &[ask], cx).unwrap().done.body;
        full_clean(&b, "rounded");
        let mut added = b
            .faces()
            .filter(|f| stock.face(f.id()).is_none())
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>();
        assert_eq!(added.len(), 3);
        for _ in 0..2 {
            added.reverse();
            let healed = delete_faces(&b, &added, cx).unwrap().body;
            full_clean(&healed, "healed");
            assert_eq!(healed.faces().len(), stock.faces().len());
            assert_eq!(healed.edges().len(), stock.edges().len());
            assert_eq!(healed.vertices().len(), stock.vertices().len());
            for v in stock.vertices() {
                assert!(has_vertex(&healed, v.point(), 1e-8), "{:?}", v.point());
            }
            close(vol(&healed), vol(&stock), 1e-9, "healed volume");
        }
    }
}
