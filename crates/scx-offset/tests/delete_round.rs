// Written for solidcorex. Apache-2.0.
//! A crossed arc rules out only one route across a removed fillet.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_brep::{
    Brep, Document,
    op::{Cx, PlainCx, Scratch},
};
use scx_local::Motion;
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};

use scx_surface::{Surface, blend::Section};
fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}
fn valid(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    scx_check::contract(b, cx, scx_check::Contacts::Manifold).unwrap();
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
use scx_blend::{BlendAsk, Size};

#[test]
fn only_one_pair_of_opposite_faces_has_to_close() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // The two flats cut a bar into two arcs and two chords at each
    // end. Tilt one of the cylindrical patches away from the other.
    let bar = scx_make::cylinder(&frame(0., 0., -12.), mm(10.), mm(24.), cx)
        .unwrap()
        .body;
    let block = scx_make::block(&frame(-8., -14., -8.), [23., 23.9, 16.].map(mm), cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let wall = cut
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(_))
                && f.uses().any(|u| u.start().point().y < 0.)
        })
        .unwrap()
        .id();
    for angle in [0.05, -0.05] {
        let by = Motion::TurnThenShift {
            point: Point3::ORIGIN,
            axis: Vec3::Y.normalized().unwrap(),
            angle,
            shift: Vec3::new(0.6, 0.1, 0.),
        };
        let stock = scx_local::move_faces(&cut, &[wall], by, cx).unwrap().body;
        // The chord at x = z = -8 joins the arcs. Restoring it
        // extends both arcs. Extending the walls to one another
        // instead can run one arc past its far end.
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point().z + 8.).abs() < 1e-6 && (v.point().x + 8.).abs() < 1e-6)
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(0.3)),
            section: Section::Circle,
        };
        let b = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
        let id = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm()<1.))
            .unwrap()
            .id();
        let back = scx_local::delete_faces(&b, &[id], cx).unwrap().body;
        assert!((valid(&back, cx) - valid(&stock, cx)).abs() < 1e-7);
        assert_eq!(stock.faces().len(), back.faces().len());
        assert_eq!(stock.edges().len(), back.edges().len());
        assert_eq!(stock.vertices().len(), back.vertices().len());
        for v in stock.vertices() {
            assert!(
                back.vertices()
                    .any(|w| (w.point() - v.point()).length() < 1e-7)
            );
        }
    }
}
