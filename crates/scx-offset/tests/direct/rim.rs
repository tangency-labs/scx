// Written for solidcorex. Apache-2.0.
//! Plane offsets through full circular chamfers.
use super::*;

fn stock(cx: &mut Cx<'_>) -> (Brep, [FaceId; 2]) {
    let stock = scx_make::cylinder(&frame(0., 0., 0.), mm(10.), mm(17.), cx)
        .unwrap()
        .body;
    let edges = stock
        .edges()
        .filter(|e| e.start().id() == e.end().id())
        .map(scx_brep::Edge::id)
        .collect();
    let b = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges,
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.2))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let ids = [0., 17.].map(|z| {
        b.faces()
            .find(
                |f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - z).abs() < 1e-8),
            )
            .unwrap()
            .id()
    });
    (b, ids)
}

fn volume(h: f64, lands: [f64; 2]) -> f64 {
    let loss = lands
        .into_iter()
        .map(|w| 10. * w * w - w * w * w / 3.)
        .sum::<f64>();
    core::f64::consts::PI * (100. * h - loss)
}

#[test]
fn a_cap_can_land_on_or_pass_the_parallel_and_move_again() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    for depth in [0.19_f64, 0.2, 0.21, 0.5] {
        let moved = direct::move_faces(&b, &[ids[0]], Motion::Offset(mm(-depth)), cx).unwrap();
        let w = (0.2 - depth).max(0.);
        assert_eq!(moved.body.faces().len(), if w > 0. { 5 } else { 4 });
        assert!((valid(&moved.body, cx) - volume(17. - depth, [w, 0.2])).abs() < 1e-7);
        assert_eq!(moved.changes.faces.kept(ids[0]), [ids[0]]);
        assert_eq!(
            moved.body.face(ids[1]).unwrap().surface(),
            b.face(ids[1]).unwrap().surface()
        );
        no_tool(&moved.changes);
        let next = direct::move_faces(
            &moved.body,
            &[ids[0]],
            Motion::Translate(Vec3::Z * 0.25),
            cx,
        )
        .unwrap();
        assert!((valid(&next.body, cx) - volume(16.75 - depth, [0., 0.2])).abs() < 1e-7);
    }
}

#[test]
fn two_caps_lose_only_the_lands_they_pass_in_either_order() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    for top in [0.15_f64, 0.2, 0.5] {
        let mut with = [
            (ids[0], Vec3::new(0.25, 0., 0.5)),
            (ids[1], Vec3::new(0., 0.75, -top)),
        ]
        .map(|(id, v)| {
            (
                id,
                b.face(id)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(v))
                    .unwrap()
                    .0,
            )
        });
        for _ in 0..2 {
            with.reverse();
            let made = direct::replace_faces(&b, &with, cx).unwrap();
            let w = (0.2 - top).max(0.);
            assert!((valid(&made.body, cx) - volume(16.5 - top, [0., w])).abs() < 1e-7);
            assert_eq!(made.body.faces().len(), if w > 0. { 4 } else { 3 });
            for (id, target) in &with {
                assert_eq!(made.changes.faces.kept(*id), [*id]);
                assert_eq!(made.body.face(*id).unwrap().surface(), target);
            }
            for face in b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_)))
            {
                let upper = face
                    .uses()
                    .any(|u| u.edge().fins().any(|v| v.face == ids[1]));
                assert_eq!(
                    made.changes.faces.kept(face.id()).is_empty(),
                    !upper || w == 0.
                );
            }
            no_tool(&made.changes);
        }
    }
    assert!(
        direct::move_faces(
            &b,
            &ids,
            Motion::Offset(mm(-0.5)),
            &mut PlainCx::with_budget(1).cx(&doc)
        )
        .is_err()
    );
}

#[test]
fn a_rotated_distant_pair_closes_at_the_same_offset() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, ids) = stock(cx);
    let mut draft = b.edit();
    draft
        .transform(
            &Affine::rotation(Point3::ORIGIN, Vec3::Y, 1.07).unwrap(),
            &doc,
        )
        .unwrap();
    draft
        .transform(
            &Affine::translation(Vec3::new(630000., -220500., 693000.)),
            &doc,
        )
        .unwrap();
    let far = draft.finish(&doc).unwrap().0;
    for depth in [0.1999_f64, 0.2, 0.2001] {
        let made = direct::move_faces(&far, &ids, Motion::Offset(mm(-depth)), cx).unwrap();
        let w = (0.2 - depth).max(0.);
        assert_eq!(made.body.faces().len(), if w > 0. { 5 } else { 3 });
        assert!((valid(&made.body, cx) - volume(17. - 2. * depth, [w; 2])).abs() < 1e-6);
        no_tool(&made.changes);
    }
}

#[test]
fn countersinks_on_one_lid_end_at_their_own_parallels() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut b = scx_make::block(&frame(-10., -10., 0.), [mm(20.), mm(20.), mm(12.)], cx)
        .unwrap()
        .body;
    for (x, width) in [(-4., 0.5), (4., 1.)] {
        let bit = scx_make::cylinder(&frame(x, 0., -1.), mm(2.), mm(14.), cx)
            .unwrap()
            .body;
        b = scx_boolean::boolean(&b, &bit, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let edge = b
            .edges()
            .find(|e| {
                let p = e.start().point();
                e.start().id() == e.end().id() && (p.z - 12.).abs() < 1e-8 && (p.x - x).abs() < 3.
            })
            .unwrap()
            .id();
        b = scx_blend::blend(
            &b,
            &[BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(width))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body;
    }
    let lid = b
        .faces()
        .find(|f| {
            matches!(
                f.surface(), Surface::Plane(p)
                    if (p.frame().origin().z - 12.).abs() < 1e-8
                        && p.frame().z().as_vec().z.abs() > 0.99
            )
        })
        .unwrap()
        .id();
    for d in [0.5_f64, 0.75, 1., 1.25] {
        let moved = direct::move_faces(&b, &[lid], Motion::Offset(mm(-d)), cx).unwrap();
        let w = (1. - d).max(0.);
        let pi = core::f64::consts::PI;
        let want = (400. - 8. * pi) * (12. - d) - pi * w * w * (2. + w / 3.);
        assert!((valid(&moved.body, cx) - want).abs() < 1e-7);
        assert_eq!(moved.body.faces().len(), if w > 0. { 9 } else { 8 });
        assert_eq!(moved.body.face(lid).unwrap().loops().len(), 3);
        no_tool(&moved.changes);
    }
}
