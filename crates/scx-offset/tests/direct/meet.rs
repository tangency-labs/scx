// Written for solidcorex. Apache-2.0.
//! A round on a cap meets one along the straight side of a flat.
use super::*;

fn rounded(x: f64, z: f64, sign: f64, cx: &mut Cx<'_>) -> Brep {
    let stock = scx_make::block(&frame(-10. + x, -12., -13.), [mm(26.); 3], cx)
        .unwrap()
        .body;
    let bar = scx_make::cylinder(&frame(-1., 1., -8.1), mm(11.), mm(17. + z), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&stock, &bar, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let arc = b
        .edges()
        .find(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (p.z - 8.9 - z).abs() < 1e-8
                && (q.z - p.z).abs() < 1e-8
                && matches!(
                    e.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Circle(_),
                        ..
                    }
                )
        })
        .unwrap()
        .id();
    let side = b
        .edges()
        .find(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (p.x + 10. - x).abs() < 1e-8 && (p.y - 1.) * sign > 1. && (q.z - p.z).abs() > 10.
        })
        .unwrap()
        .id();
    scx_blend::blend(
        &b,
        &[BlendAsk {
            edges: vec![arc, side],
            size: Size::Radius(mm(0.3)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
}

#[test]
fn moving_the_flat_and_cap_carries_both_meeting_rounds() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for sign in [1., -1.] {
        let b = rounded(0., 0., sign, cx);
        let at = |x: bool| {
            b.faces()
                .find(|f| {
                    let Surface::Plane(p) = f.surface() else {
                        return false;
                    };
                    if x {
                        p.frame().z().as_vec().x.abs() > 0.99
                    } else {
                        (p.frame().origin().z - 8.9).abs() < 1e-8
                            && p.frame().z().as_vec().z.abs() > 0.99
                    }
                })
                .unwrap()
                .id()
        };
        let (side, top) = (at(true), at(false));
        let shift = |id, v| {
            (
                id,
                b.face(id)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(v))
                    .unwrap()
                    .0,
            )
        };
        let (x, z) = (sign * 0.2, -sign * 0.2);
        let reference = rounded(x, z, sign, cx);
        let want = valid(&reference, cx);
        let mut pair = [shift(side, Vec3::X * x), shift(top, Vec3::Z * z)];
        for _ in 0..2 {
            let result = direct::replace_faces(&b, &pair, cx).unwrap();
            assert!((valid(&result.body, cx) - want).abs() < 1e-6);
            assert_eq!(result.body.faces().len(), reference.faces().len());
            assert_eq!(result.body.edges().len(), reference.edges().len());
            for id in [side, top] {
                assert_eq!(result.changes.faces.kept(id).len(), 1);
            }
            no_tool(&result.changes);
            pair.reverse();
        }
    }
}
