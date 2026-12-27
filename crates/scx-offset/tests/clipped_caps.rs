// Written for solidcorex. Apache-2.0.
//! The end of a bar trades a chord with a sloping cut as both ends move.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, PlainCx, Scratch},
};
use scx_local::Motion;
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    math::Affine,
    units::Length,
    vector3d::{Point3, Vec3},
};

use scx_surface::Surface;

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

fn clipped(top: f64, bottom: f64, cx: &mut Cx<'_>) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(0.04);
    let z = Vec3::new(-s, 0., c);
    let at = Point3::new(-1., 1., 0.4) - z * (8.5 + bottom);
    let bar = scx_make::cylinder(
        &Frame::new(at, z, Vec3::new(c, 0., s)).unwrap(),
        mm(11.),
        mm(17. + top + bottom),
        cx,
    )
    .unwrap()
    .body;
    let block = scx_make::block(&frame(-10., -11.5, -9.25), [20., 23., 18.5].map(mm), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body
}

fn ids(b: &Brep) -> [FaceId; 2] {
    let (s, c) = scx_num::fmath::sin_cos(0.04);
    let n = Vec3::new(-s, 0., c);
    [1., -1.].map(|side| {
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().cross(n).length() < 1e-10
                        && p.frame().origin().z * side > 0.)
            })
            .unwrap()
            .id()
    })
}

#[test]
fn opposite_caps_move_past_the_end_of_a_side_chord() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let shape = clipped(0., 0., cx);
    let [a, z] = ids(&shape);
    let (s, c) = scx_num::fmath::sin_cos(0.04);
    let axis = Vec3::new(-s, 0., c);
    // At y = 11.5 the cylinder has a half chord of this width.
    // Its high tip passes the horizontal cut at z = 9.25.
    let tip = (11_f64 * 11. - 10.5 * 10.5).sqrt();
    let meet = (8.85 - tip * s) / c - 8.5;
    for d in [-0.3, meet - 0.001, meet, meet + 0.001, 0.3] {
        for h in [d, 0.5 * d] {
            // Rebuild by intersecting the full-length bar with the original
            // block. Compare all vertices, including the other end's cuts.
            let expected = clipped(d, h, cx);
            let want = valid(&expected, cx);
            for faces in [[a, z], [z, a]] {
                let made = if d == h {
                    scx_offset::direct::move_faces(&shape, &faces, Motion::Offset(mm(d)), cx)
                } else {
                    let with = faces.map(|id| {
                        let v = axis * if id == a { d } else { -h };
                        (
                            id,
                            shape
                                .face(id)
                                .unwrap()
                                .surface()
                                .transformed(&Affine::translation(v))
                                .unwrap()
                                .0,
                        )
                    });
                    scx_offset::direct::replace_faces(&shape, &with, cx)
                }
                .unwrap();
                let b = &made.body;
                assert!((valid(b, cx) - want).abs() < 1e-7);
                assert_eq!(b.faces().len(), expected.faces().len());
                assert_eq!(b.edges().len(), expected.edges().len());
                assert_eq!(b.vertices().len(), expected.vertices().len());
                for v in expected.vertices() {
                    assert!(
                        b.vertices()
                            .any(|w| (w.point() - v.point()).length() < 1e-7)
                    );
                }
                let next = ids(b);
                for (f, g) in [a, z].into_iter().zip(next) {
                    assert_eq!(made.changes.faces.kept(f), [g]);
                }
                if d == h && d > 0. {
                    let back = scx_offset::direct::move_faces(b, &next, Motion::Offset(mm(-d)), cx)
                        .unwrap();
                    assert!((valid(&back.body, cx) - valid(&shape, cx)).abs() < 1e-7);
                }
            }
        }
    }
}
