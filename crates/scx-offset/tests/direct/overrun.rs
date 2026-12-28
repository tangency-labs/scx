// Written for solidcorex. Apache-2.0.
//! The contact line on a carried plane reaches the fixed wall.
use super::*;

fn rounded(cx: &mut Cx<'_>) -> Brep {
    let b = cube(cx);
    let e = b
        .face(top(&b))
        .unwrap()
        .uses()
        .map(scx_brep::Use::edge)
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point().y + 10.).abs() < 1e-8)
        })
        .unwrap()
        .id();
    scx_blend::blend(
        &b,
        &[BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(2.)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
}

#[test]
fn the_whole_round_runs_out_at_its_last_contact() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let lid = top(&b);
    let round = wall(&b);
    let before = scx_record::encode(&b).unwrap();
    // The line on the lid starts at y=-8. The wall is at y=-10.
    for step in [0.5, 1.99, 2., 2.00001, 2.5] {
        let v = Vec3::new(0., -step, 0.5);
        let map = Affine::translation(v);
        let targets = [round, lid].map(|id| {
            (
                id,
                b.face(id).unwrap().surface().transformed(&map).unwrap().0,
            )
        });
        let motion = Motion::Translate(v);
        let moved = direct::move_faces(&b, &[lid, round], motion, cx).unwrap();
        let replaced = direct::replace_faces(&b, &targets, cx).unwrap();
        for result in [moved, replaced] {
            let vol = valid(&result.body, cx);
            no_tool(&result.changes);
            let empty = step >= 2.;
            assert_eq!(result.body.faces().len(), if empty { 6 } else { 7 });
            assert_eq!(result.changes.faces.kept(round).is_empty(), empty);
            assert_eq!(result.changes.faces.kept(lid).len(), 1);
            if empty {
                assert!((vol - 8200.).abs() < 1e-7);
                assert!(
                    result
                        .report
                        .warnings
                        .iter()
                        .any(|w| w.entity == Entity::Face(round)
                            && matches!(w.kind, WarningKind::FaceUsedUp { .. }))
                );
            } else {
                assert!(vol < 8200. && vol > 8180.);
            }
        }
    }
    assert_eq!(scx_record::encode(&b).unwrap(), before);
}

#[test]
fn turn_past_the_round_matches_turning_the_sharp_block() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let picked = [wall(&b), top(&b)];
    // -8 cos(a) - 10 sin(a) is past -10. The tilted plane on
    // the centreline is at 10/cos(a), the mean over the square.
    let a = 0.3;
    let by = Motion::Rotate {
        point: Point3::ORIGIN,
        axis: Vec3::X.normalized().unwrap(),
        angle: a,
    };
    let result = direct::move_faces(&b, &picked, by, cx).unwrap();
    let v = valid(&result.body, cx);
    assert_eq!(result.body.faces().len(), 6);
    assert!((v - 400. * (10. + 10. / scx_num::fmath::cos(a))).abs() < 1e-7);
    let kept = result.changes.faces.kept(picked[1]);
    let next = direct::move_faces(&result.body, &kept, Motion::Translate(Vec3::Z), cx).unwrap();
    assert!((valid(&next.body, cx) - v - 400.).abs() < 1e-7);
    let mut limited = PlainCx::with_budget(1);
    assert!(direct::move_faces(&b, &picked, by, &mut limited.cx(&d)).is_err());
}

#[test]
fn the_contact_is_measured_on_the_carried_plane() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded(cx);
    let a = 0.04;
    let at = 10. - 8. * scx_num::fmath::cos(a) - 10. * scx_num::fmath::sin(a);
    for away in [-0.05, 0., 0.05] {
        let v = Vec3::new(0., -at - away, 0.5);
        let map = Affine::translation(v) * Affine::rotation(Point3::ORIGIN, Vec3::X, a).unwrap();
        let targets = [top(&b), wall(&b)].map(|id| {
            (
                id,
                b.face(id).unwrap().surface().transformed(&map).unwrap().0,
            )
        });
        let out = direct::replace_faces(&b, &targets, cx).unwrap();
        assert_eq!(out.body.faces().len(), if away < 0. { 7 } else { 6 });
        valid(&out.body, cx);
    }
    // A turn in the lid makes the line cross the wall midway along
    // the round. One end outside cannot justify dropping the other.
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, 0.03).unwrap();
    let map = Affine::translation(Vec3::new(0., -2., 0.5)) * turn;
    let targets = [top(&b), wall(&b)].map(|id| {
        (
            id,
            b.face(id).unwrap().surface().transformed(&map).unwrap().0,
        )
    });
    if let Ok(out) = direct::replace_faces(&b, &targets, cx) {
        assert!(!out.changes.faces.kept(wall(&b)).is_empty());
        valid(&out.body, cx);
    }
}
