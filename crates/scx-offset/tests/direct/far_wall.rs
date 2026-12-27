// Written for solidcorex. Apache-2.0.
//! A clipped cylinder whose two remaining wall faces lean independently.
use super::*;

fn cap(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z.abs() > 0.99999 && p.frame().origin().z > 16.))
        .unwrap()
        .id()
}

fn rounded(b: &Brep, cx: &mut Cx<'_>) -> Brep {
    let edge = b
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().x < -8. && v.point().y > 1.)
                && (e.start().point().z - e.end().point().z).abs() > 14.
        })
        .unwrap();
    let ask = BlendAsk {
        edges: vec![edge.id()],
        size: Size::Radius(mm(0.5)),
        section: Section::Circle,
    };
    scx_blend::blend(b, &[ask], cx).unwrap().done.body
}

#[test]
fn the_far_wall_curls_around_the_heal_but_never_meets_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let angle = 0.03_f64;
    let (sin, cos) = (scx_num::fmath::sin(angle), scx_num::fmath::cos(angle));
    let at = Frame::new(
        Point3::new(-9.5, -15., -3.),
        Vec3::new(-sin, 0., cos),
        Vec3::new(cos, 0., sin),
    )
    .unwrap();
    let clip = scx_make::block(&at, [mm(30.), mm(25.), mm(23.)], cx)
        .unwrap()
        .body;
    let cyl = scx_make::cylinder(&Frame::WORLD, mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&clip, &cyl, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let far = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(_)) && f.bounding_box().unwrap().min().y < -8.
        })
        .unwrap()
        .id();
    let turn = Motion::Rotate {
        point: Point3::new(0., 0., 8.5),
        axis: Vec3::Y.normalized().unwrap(),
        angle: -angle,
    };
    let stock = direct::move_faces(&b, &[far], turn, cx).unwrap().body;
    let first = rounded(&stock, cx);
    let original = valid(&first, cx);
    for dz in [-0.3, 0.3] {
        let shift = Motion::Offset(mm(dz));
        let moved = direct::move_faces(&stock, &[cap(&stock)], shift, cx)
            .unwrap()
            .body;
        let reference = rounded(&moved, cx);
        let got = direct::move_faces(&first, &[cap(&first)], shift, cx).unwrap();
        assert_eq!(got.changes.faces.kept(cap(&first)), &[cap(&got.body)]);
        assert_eq!(got.body.faces().len(), reference.faces().len());
        assert_eq!(got.body.edges().len(), reference.edges().len());
        assert!((valid(&got.body, cx) - valid(&reference, cx)).abs() < 1e-6);
        for vertex in reference.vertices() {
            assert!(
                got.body
                    .vertices()
                    .any(|v| v.point().distance(vertex.point()) < 1e-7)
            );
        }
        let back =
            direct::move_faces(&got.body, &[cap(&got.body)], Motion::Offset(mm(-dz)), cx).unwrap();
        assert!((valid(&back.body, cx) - original).abs() < 1e-6);
    }
}
