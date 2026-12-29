// Written for solidcorex. Apache-2.0.
//! A second gesture on the oblique wall left by the first one.
use super::*;

fn plate(cx: &mut Cx<'_>) -> Brep {
    let blank = scx_make::block(&frame(-40., -40., -8.), [mm(80.), mm(80.), mm(16.)], cx)
        .unwrap()
        .body;
    let slot = scx_make::block(&frame(-12., 13., -18.), [mm(32.), mm(16.), mm(36.)], cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&blank, &slot, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

fn drilled(stock: &Brep, seam: Vec3, cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::new(0., 0., -16.), Vec3::Z, seam).unwrap();
    let tool = scx_make::cylinder(&f, mm(7.5), mm(32.), cx).unwrap().body;
    scx_boolean::boolean(stock, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

fn turn(axis: Vec3, deg: f64) -> Motion {
    Motion::Rotate {
        point: Point3::ORIGIN,
        axis: axis.normalized().unwrap(),
        angle: deg.to_radians(),
    }
}

fn walls(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect()
}

#[test]
fn reverse_after_opening_a_side_a_corner_or_the_next_window() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = plate(cx);
    for (axis, seam) in [
        (Vec3::Y, Vec3::X),
        (Vec3::X, Vec3::Y),
        (Vec3::X + Vec3::Y, Vec3::X + Vec3::Y),
    ] {
        let initial = drilled(&stock, seam, cx);
        let before = valid(&initial, cx);
        let a = direct::move_faces(&initial, &[wall(&initial)], turn(axis, 76.), cx).unwrap();
        let (open, _) = a.body.compact_preserving_ids();
        valid(&open, cx);
        let pieces = walls(&open);
        assert!(!pieces.is_empty(), "{axis:?}");
        if axis == Vec3::X {
            assert_eq!(pieces.len(), 2);
        }
        for &piece in &pieces {
            let back = direct::move_faces(&open, &[piece], turn(axis, -76.), cx).unwrap();
            no_tool(&back.changes);
            for f in open.faces() {
                let kept = back.changes.faces.kept(f.id());
                assert_eq!(kept.len(), 1, "{axis:?} {:?}", f.id());
                if !pieces.contains(&f.id()) {
                    for id in kept {
                        assert!(scx_surface::same_surface(
                            f.surface(),
                            back.body.face(id).unwrap().surface(),
                            &open.bounding_box().unwrap(),
                            open.resolution()
                        ));
                    }
                }
            }
            for e in open
                .edges()
                .filter(|e| e.fins().all(|n| !pieces.contains(&n.face)))
            {
                assert!(
                    !back.changes.edges.kept(e.id()).is_empty(),
                    "{axis:?} {:?}",
                    e.id()
                );
            }
            for v in open.vertices().filter(|v| {
                v.edges()
                    .all(|e| e.fins().all(|n| !pieces.contains(&n.face)))
            }) {
                assert!(
                    !back.changes.vertices.kept(v.id()).is_empty(),
                    "{axis:?} {:?}",
                    v.id()
                );
            }
            let (closed, _) = back.body.compact_preserving_ids();
            assert!((valid(&closed, cx) - before).abs() < 1e-6);
            let motion = turn(Vec3::new(1., -0.7, 1.), 22.);
            let next = direct::move_faces(&closed, &[wall(&closed)], motion, cx).unwrap();
            let reference = direct::move_faces(&initial, &[wall(&initial)], motion, cx).unwrap();
            assert!((valid(&next.body, cx) - valid(&reference.body, cx)).abs() < 1e-6);
        }
    }
}

#[test]
fn explicit_support_tilts_the_axis_and_uses_the_requested_radius() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let initial = drilled(&plate(cx), Vec3::Y, cx);
    let old = initial.face(wall(&initial)).unwrap().surface();
    let Surface::Cylinder(c) = old else { panic!() };
    let map = turn(Vec3::X + Vec3::Y, 78.).rigid().unwrap();
    let (frame, _) = c.frame().transformed(&map).unwrap();
    let target = Surface::Cylinder(scx_surface::Cylinder::new(frame, mm(6.75), c.sense()).unwrap());
    let first = direct::replace_faces(&initial, &[(wall(&initial), target.clone())], cx).unwrap();
    no_tool(&first.changes);
    let (open, _) = first.body.compact_preserving_ids();
    valid(&open, cx);
    assert!(scx_surface::same_surface(
        open.face(wall(&open)).unwrap().surface(),
        &target,
        &open.bounding_box().unwrap(),
        open.resolution()
    ));
    let back = direct::replace_faces(&open, &[(wall(&open), old.clone())], cx).unwrap();
    assert!((valid(&back.body, cx) - valid(&initial, cx)).abs() < 1e-6);
}

#[test]
fn the_cut_can_split_the_next_window_wall_as_well_as_the_bore() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let initial = drilled(&plate(cx), Vec3::X, cx);
    let axis = Vec3::new(1., -0.85, 0.06);
    let first = direct::move_faces(&initial, &[wall(&initial)], turn(axis, 89.), cx).unwrap();
    let (open, _) = first.body.compact_preserving_ids();
    let pieces = walls(&open);
    assert_eq!(pieces.len(), 2);
    assert!(open.faces().len() - pieces.len() > initial.faces().len() - 1);
    for pick in pieces {
        let back = direct::move_faces(&open, &[pick], turn(axis, -89.), cx).unwrap();
        assert_eq!(back.body.faces().len(), initial.faces().len());
        assert!((valid(&back.body, cx) - valid(&initial, cx)).abs() < 1e-6);
        for f in open.faces() {
            assert_eq!(back.changes.faces.kept(f.id()).len(), 1);
        }
    }
}
