// Written for solidcorex. Apache-2.0.
//! A partial chamfer across a notch ends on a fillet rail.
use super::*;

fn notch(s: f64, dx: f64, dy: f64, cx: &mut Cx<'_>) -> Brep {
    let block = scx_make::block(
        &frame(-10.5, -11.375, -10.25),
        [mm(21.), mm(22.75), mm(20.5)],
        cx,
    )
    .unwrap()
    .body;

    let c = (1_f64 - s * s).sqrt();
    let (x, z) = (Vec3::new(c, 0., s), Vec3::new(-s, 0., c));
    let p = Point3::new(9., 2. + dy, 0.) + x * (dx - 6.5) - z * 12.;
    let tool = scx_make::block(
        &Frame::new(p, z, x).unwrap(),
        [mm(13.), mm(12.), mm(24.)],
        cx,
    )
    .unwrap()
    .body;
    let b = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let apply = |b: &Brep, pick: &dyn Fn(Point3) -> bool, size: Size, cx: &mut Cx<'_>| {
        let edge = b
            .edges()
            .find(|e| pick(e.start().point()) && pick(e.end().point()))
            .unwrap();
        scx_blend::blend(
            b,
            &[BlendAsk {
                edges: vec![edge.id()],
                section: if matches!(size, Size::Radius(_)) {
                    Section::Circle
                } else {
                    Section::Chord
                },
                size,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let on = |v: Point3| (v.y - 2. - dy).abs() < 1e-7;
    let round = apply(
        &b,
        &|v| on(v) && (v.z + 10.25).abs() < 1e-7,
        Size::Radius(mm(0.35)),
        cx,
    );
    apply(
        &round,
        &|v| on(v) && ((v.x - 9.) * c + v.z * s + 6.5 - dx).abs() < 1e-7,
        Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.4))),
        cx,
    )
}
fn picks(b: &Brep) -> [FaceId; 4] {
    let bevel = b
        .faces()
        .find(|g| {
            let Surface::Plane(p) = g.surface() else {
                return false;
            };
            let n = p.frame().z().as_vec();
            n.x.abs() > 0.5 && n.y.abs() > 0.5
        })
        .unwrap();
    let side = |test: &dyn Fn(Vec3) -> bool| {
        bevel
            .uses()
            .find_map(|u| {
                let id = u.edge().fins().find(|f| f.face != bevel.id())?.face;
                let Surface::Plane(p) = b.face(id)?.surface() else {
                    return None;
                };
                test(p.frame().z().as_vec()).then_some(id)
            })
            .unwrap()
    };
    [
        side(&|n| n.x.abs() > 0.99),
        side(&|n| n.y.abs() > 0.99),
        bevel.id(),
        b.faces().find(|g| g.uses().count() == 3).unwrap().id(),
    ]
}

#[test]
fn a_chamfer_keeps_its_stop_and_rails_across_support_edits() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for s in [0.06, 0.] {
        let mut b = notch(s, 0., 0., cx);
        for (axis, d, dx, dy) in [
            (0, 0.45, 0.45, 0.),
            (0, -0.45, 0., 0.),
            (1, -0.25, 0., -0.25),
            (1, 0.25, 0., 0.),
        ] {
            let old = picks(&b);
            let [x, y, bevel, cap] = old;
            let id = if axis == 0 { x } else { y };
            let plan = direct::prepare_with_chamfers(&b, &[id], &[bevel], cx).unwrap();
            let out = plan.apply(Motion::Offset(mm(d)), cx).unwrap();
            let expected = notch(s, dx, dy, cx);
            assert_eq!(out.body.faces().len(), expected.faces().len());
            assert_eq!(out.body.edges().len(), expected.edges().len());
            assert!((valid(&out.body, cx) - valid(&expected, cx)).abs() < 1e-6);
            let after = picks(&out.body);
            for (f, next) in old.into_iter().zip(after) {
                assert_eq!(out.changes.faces.kept(f), [next]);
            }
            let [_, _, _, end] = after;
            for u in b.face(cap).unwrap().uses() {
                let kept = out.changes.edges.kept(u.edge().id());
                let [only] = kept.as_slice() else {
                    panic!("lost stop edge")
                };
                // Identify each leg by its neighbouring support or round,
                // and the third edge by its bevel.
                let adjacent = u.edge().fins().find(|f| f.face != cap).unwrap().face;
                let next = out.changes.faces.kept(adjacent);
                let edge = out.body.edge(*only).unwrap();
                assert!(edge.fins().any(|f| f.face == end));
                assert!(edge.fins().any(|f| f.face != end && next.contains(&f.face)));
                // A reunited rail must not also claim the new leg.
                for other in b.edges().filter(|e| e.id() != u.edge().id()) {
                    assert!(!out.changes.edges.kept(other.id()).contains(only));
                }
            }
            for v in expected.vertices() {
                assert!(
                    out.body
                        .vertices()
                        .any(|w| (v.point() - w.point()).length() < 1e-7)
                );
            }
            no_tool(&out.changes);
            b = out.body;
        }
    }
}
