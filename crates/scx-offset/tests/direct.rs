// Written for solidcorex. Apache-2.0.
//! Direct edits through topology events. All samples start on the same input.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Changes, Document, EdgeId, FaceId, Origin,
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
use scx_offset::direct;
use scx_surface::{Surface, blend::Section};

mod post;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}
fn cube(cx: &mut Cx<'_>) -> Brep {
    scx_make::block(&frame(-10., -10., -10.), [mm(20.); 3], cx)
        .unwrap()
        .body
}
fn bore(b: &Brep, x: f64, cx: &mut Cx<'_>) -> Brep {
    let cyl = scx_make::cylinder(&frame(x, 0., -20.), mm(3.), mm(40.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(b, &cyl, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}
fn wall(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id()
}
fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            p.frame().z().as_vec().z.abs() > 0.99999 && (p.frame().origin().z - 10.).abs() < 1e-8
        })
        .unwrap()
        .id()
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
/// A direct edit has one input. No temporary tool is visible to the caller.
fn no_tool(changes: &Changes) {
    for os in changes
        .faces
        .created
        .iter()
        .map(|(_, os)| os)
        .chain(changes.edges.created.iter().map(|(_, os)| os))
        .chain(changes.vertices.created.iter().map(|(_, os)| os))
    {
        assert!(
            !os.iter().any(|o| matches!(o, Origin::Operand(..))),
            "{os:?}"
        );
    }
    assert!(changes.faces.coincident.is_empty());
    assert!(changes.edges.coincident.is_empty());
    assert!(changes.vertices.coincident.is_empty());
}
fn check_hole(replace: bool) {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let block = cube(cx);
    let b = bore(&block, 0., cx);
    let c = wall(&b);
    let before = scx_record::encode(&b).unwrap();
    for x in [4., 6.99, 7., 7.01, 8., 11., 13., 14.] {
        let v = Vec3::X * x;
        let s = b
            .face(c)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(v))
            .unwrap()
            .0;
        let moved = if replace {
            direct::replace_faces(&b, &[(c, s)], cx).map(|d| (d.body, d.changes))
        } else {
            direct::move_faces(&b, &[c], Motion::Translate(v), cx).map(|d| (d.body, d.changes))
        };
        if x == 7. {
            assert!(moved.is_err(), "a line of zero wall thickness");
            continue;
        }
        let (out, changes) = moved.unwrap_or_else(|e| panic!("x={x}: {e:?}"));
        no_tool(&changes);
        let want = bore(&block, x, cx);
        assert_eq!(out.faces().len(), want.faces().len());
        assert!((valid(&out, cx) - valid(&want, cx)).abs() < 1e-7);
        if x < 7. {
            assert_eq!(wall(&out), c);
        }
        if x >= 13. {
            assert!(changes.faces.kept(c).is_empty());
        } else {
            let id = wall(&out);
            assert!(changes.faces.kept(c).contains(&id));
            let Surface::Cylinder(q) = out.face(id).unwrap().surface() else {
                panic!()
            };
            assert!((q.radius().mm() - 3.).abs() < 1e-8 && (q.frame().origin().x - x).abs() < 1e-8);
        }
        assert_eq!(scx_record::encode(&b).unwrap(), before);
    }
}
#[test]
fn the_wall_of_a_subtracted_bore_can_leave_the_stock() {
    check_hole(false);
}
#[test]
fn a_replacement_keeps_the_cylinder_seam_and_follows_the_wall() {
    check_hole(true);
}

#[test]
fn a_plane_pivoted_at_the_far_edge_leaves_a_wedge() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let lid = top(&b);
    for dy in [-1., 1.] {
        for dz in [19.99_f64, 20., 20.01, 25.] {
            let pivot = Point3::new(0., dy * 10., 10.);
            let m = Affine::rotation(pivot, Vec3::X, dy * scx_num::fmath::atan2(dz, 20.)).unwrap();
            let s = b.face(lid).unwrap().surface().transformed(&m).unwrap().0;
            let out = direct::replace_faces(&b, &[(lid, s.clone())], cx).unwrap();
            no_tool(&out.changes);
            let want = if dz < 20. {
                400. * (20. - dz * 0.5)
            } else {
                80000. / dz
            };
            assert_eq!(out.body.faces().len(), if dz < 20. { 6 } else { 5 });
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
            assert!(
                out.changes
                    .faces
                    .kept(lid)
                    .iter()
                    .any(
                        |&id| out.body.face(id).is_some_and(|f| scx_surface::same_surface(
                            f.surface(),
                            &s,
                            &out.body.bounding_box().unwrap(),
                            d.resolution()
                        ))
                    )
            );
        }
    }
}
fn check_tilt(count: usize) {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let blank = cube(cx);
    let lid = top(&blank);
    let b = if count == 0 {
        blank
    } else {
        let edges: Vec<EdgeId> = blank
            .face(lid)
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| {
                count == 4
                    || [e.start(), e.end()]
                        .iter()
                        .all(|v| (v.point().y + 10.).abs() < 1e-8)
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(edges.len(), count);
        scx_blend::blend(
            &blank,
            &[BlendAsk {
                edges,
                size: Size::Radius(mm(2.)),
                section: Section::Circle,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let point = Point3::new(0., if count == 1 { 1. } else { 0. }, 10.);
    for dir in [Vec3::X, Vec3::Y, Vec3::X + Vec3::Y] {
        let axis = dir.normalized().unwrap();
        for deg in [1_f64, 10., -10., 25., 52., 55., 57., 70., -70.] {
            if count != 0 && deg.abs() > 25. {
                continue;
            }
            let angle = deg.to_radians();
            let turn = Affine::rotation(point, dir, angle).unwrap();
            let shift = turn.apply(Point3::ORIGIN) - Point3::ORIGIN;
            let expected = b.face(lid).unwrap().surface().transformed(&turn).unwrap().0;
            for motion in [
                Motion::Rotate { point, axis, angle },
                Motion::TurnThenShift {
                    point: Point3::ORIGIN,
                    axis,
                    angle,
                    shift,
                },
            ] {
                let a = direct::move_faces(&b, &[lid], motion, cx)
                    .unwrap_or_else(|e| panic!("{dir:?} {deg} {e:?}"));
                let v = valid(&a.body, cx);
                let ids = a.changes.faces.kept(lid);
                assert!(ids.iter().any(|&id| a.body.face(id).is_some_and(|f| {
                    scx_surface::same_surface(
                        f.surface(),
                        &expected,
                        &a.body.bounding_box().unwrap(),
                        d.resolution(),
                    )
                })));
                if count == 0 {
                    let k = scx_num::fmath::tan(angle).abs();
                    let h = 20.;
                    let u = 10. * k * axis.as_vec().x.abs();
                    let w = 10. * k * axis.as_vec().y.abs();
                    let over = (u + w - h).max(0.);
                    let added = if u * w == 0. {
                        100. * over * over / (u + w)
                    } else {
                        400. * over * over * over / (24. * u * w)
                    };
                    assert!((v - 8000. - added).abs() < 1e-6, "{v} {added}");
                    if over > 0. {
                        assert!(a.body.vertices().any(|x| x.point().z > 10.));
                    }
                }
                let mut rounds = 0;
                for f in a.body.faces() {
                    if let Surface::Cylinder(c) = f.surface() {
                        rounds += 1;
                        assert!((c.radius().mm() - 2.).abs() < 1e-8);
                        let mut contacts = 0;
                        for u in f.uses() {
                            let e = u.edge();
                            if e.fins().any(|fin| {
                                matches!(
                                    a.body.face(fin.face).map(scx_brep::Face::surface),
                                    Some(Surface::Plane(_))
                                )
                            }) && matches!(
                                scx_bodyq::tangent_all_along(
                                    &a.body,
                                    e.id(),
                                    1e-7,
                                    &mut Budget::unlimited(),
                                    &Stop::new()
                                ),
                                Ok(scx_bodyq::Tangency::Tangent { .. })
                            ) {
                                contacts += 1;
                            }
                        }
                        assert_eq!(contacts, 2, "{dir:?} {deg}");
                    }
                }
                assert_eq!(rounds, count);
            }
        }
    }
}
#[test]
fn a_tilt_grows_one_side_and_slices_the_other() {
    check_tilt(0);
}
#[test]
fn a_tilt_preserves_both_tangencies() {
    check_tilt(1);
}
#[test]
fn a_common_moving_support_carries_its_entire_rim() {
    check_tilt(4);
}

/// The axis of a later drag is in space, not in the first lid's frame.
#[test]
fn an_already_tilted_end_crosses_the_floor() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let id = top(&b);
    let turn = |deg: f64| Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: deg.to_radians(),
    };
    let tilted = direct::move_faces(&b, &[id], turn(23.), cx).unwrap();
    let again = direct::move_faces(&tilted.body, &[id], turn(47.), cx).unwrap();
    assert_eq!(again.body.faces().len(), 5);
    assert!((valid(&again.body, cx) - 8203.358356519).abs() < 1e-6);
}

#[test]
fn a_prepared_rim_keeps_each_round_or_refuses_the_sample() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let id = top(&b);
    let edges = b.face(id).unwrap().uses().map(|u| u.edge().id()).collect();
    let blank = scx_blend::blend(
        &b,
        &[BlendAsk {
            edges,
            size: Size::Radius(mm(2.)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let saved = scx_record::encode(&blank).unwrap();
    let prep = direct::prepare(&blank, &[id], cx).unwrap();
    for (axis, deg) in [
        (Vec3::X, 10_f64),
        (Vec3::X, 70.),
        (Vec3::X * 2. + Vec3::Y, 75.),
        (Vec3::Y, -10.),
    ] {
        let motion = Motion::Rotate {
            point: Point3::new(0., 0., 10.),
            axis: axis.normalized().unwrap(),
            angle: deg.to_radians(),
        };
        let before = cx.scratch.charged();
        let result = prep.apply(motion, cx);
        if let Ok(sample) = &result {
            assert_eq!(sample.report.work, cx.scratch.charged() - before);
        }
        if deg > 60. {
            assert!(matches!(
                result,
                Err(scx_offset::OffsetError::Unsupported(_))
            ));
            continue;
        }
        let a = result.unwrap();
        // Independent order: tilt the sharp body first and round the
        // four actual new edges in a single request.
        let sharp = scx_local::move_faces(&b, &[id], motion, cx).unwrap().body;
        let edges = sharp
            .face(id)
            .unwrap()
            .uses()
            .map(|u| u.edge().id())
            .collect();
        let control = scx_blend::blend(
            &sharp,
            &[BlendAsk {
                edges,
                size: Size::Radius(mm(2.)),
                section: Section::Circle,
            }],
            cx,
        )
        .unwrap()
        .done
        .body;
        assert!((valid(&a.body, cx) - valid(&control, cx)).abs() < 1e-7);
        let neutral = scx_surface::Plane::new(
            Frame::new(Point3::new(0., 0., 10.), axis.cross(Vec3::Z), Vec3::Z).unwrap(),
        );
        let draft = scx_offset::draft_faces(
            &blank,
            &[id],
            &neutral,
            neutral.frame().z(),
            deg.to_radians(),
            cx,
        )
        .unwrap();
        assert!((valid(&draft.body, cx) - valid(&control, cx)).abs() < 1e-7);
        for f in blank
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        {
            let ids = a.changes.faces.kept(f.id());
            assert_eq!(ids.len(), 1);
            let new = ids.into_iter().next().unwrap();
            let supports: Vec<_> = f
                .uses()
                .flat_map(|u| u.edge().fins())
                .filter(|n| {
                    matches!(
                        blank.face(n.face).map(scx_brep::Face::surface),
                        Some(Surface::Plane(_))
                    )
                })
                .map(|n| n.face)
                .collect();
            for support in supports {
                assert!(
                    a.body
                        .face(new)
                        .unwrap()
                        .uses()
                        .any(|u| u.edge().fins().any(|n| n.face == support))
                );
            }
        }
    }
    assert_eq!(saved, scx_record::encode(&blank).unwrap());
}

#[test]
fn refused_picks_and_cancellation_leave_a_drag_usable() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let id = top(&b);
    let m = Motion::Translate(Vec3::Z);
    let plan = direct::prepare(&b, &[id], cx).unwrap();
    assert!(direct::move_faces(&b, &[], m, cx).is_err());
    let mut limited = PlainCx::with_budget(0);
    let pivot = Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: 70_f64.to_radians(),
    };
    assert!(plan.apply(pivot, &mut limited.cx(&d)).is_err());
    assert!(direct::prepare(&b, &[id, id], cx).is_err());
    assert!(direct::move_faces(&b, &[id], Motion::Translate(Vec3::X * f64::NAN), cx).is_err());
    let mut cancelled = PlainCx::new();
    let ctx = &mut cancelled.cx(&d);
    ctx.stop.set();
    assert!(matches!(
        plan.apply(m, ctx),
        Err(scx_offset::OffsetError::Stopped)
    ));
    let out = plan.apply(m, cx).unwrap();
    assert!((valid(&out.body, cx) - 8400.).abs() < 1e-7);
}

#[test]
fn an_explicit_planar_chamfer_keeps_its_setback() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let lid = top(&b);
    let bevel = |b: &Brep, cx: &mut Cx<'_>| {
        let edge = b
            .face(lid)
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
            b,
            &[BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(2.))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let chamfered = bevel(&b, cx);
    let face = chamfered
        .faces()
        .find(|f| b.face(f.id()).is_none())
        .unwrap()
        .id();
    let plan = direct::prepare_with_chamfers(&chamfered, &[lid], &[face], cx).unwrap();
    let motion = Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: 25_f64.to_radians(),
    };
    let got = plan.apply(motion, cx).unwrap();
    let want = bevel(
        &scx_local::move_faces(&b, &[lid], motion, cx).unwrap().body,
        cx,
    );
    assert!((valid(&got.body, cx) - valid(&want, cx)).abs() < 1e-7);
    assert_eq!(got.changes.faces.kept(face).len(), 1);
    assert!(direct::prepare_with_chamfers(&chamfered, &[lid], &[lid], cx).is_err());
}
fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_blind_bore_moves_its_floor_and_can_leave_by_a_corner() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let pocket = |x: f64, cx: &mut Cx<'_>| {
        let cut = scx_make::cylinder(&frame(x, x, -1.), mm(2.5), mm(18.), cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&b, &cut, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let blank = pocket(0., cx);
    let c = wall(&blank);
    for x in [6., 8.5, 11., 15.] {
        let got = direct::move_faces(&blank, &[c], Motion::Translate((Vec3::X + Vec3::Y) * x), cx)
            .unwrap();
        no_tool(&got.changes);
        let want = pocket(x, cx);
        assert!((valid(&got.body, cx) - valid(&want, cx)).abs() < 1e-7);
        assert!((area(&got.body) - area(&want)).abs() < 1e-7);
        assert_eq!(got.changes.faces.kept(c).is_empty(), x == 15.);
    }
}

#[test]
fn a_translated_group_of_walls_opens_a_rectangular_slot() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let drill = scx_make::block(&frame(-2., -3., -15.), [mm(4.), mm(6.), mm(30.)], cx)
        .unwrap()
        .body;
    let a = scx_boolean::boolean(&b, &drill, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let ids: Vec<_> = a
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let v = u.edge().start().point();
                v.x.abs() < 3. && v.y.abs() < 4.
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(ids.len(), 4);
    for (x, w) in [(7.99, 4.), (8., 4.), (8.01, 3.99), (11., 1.), (15., 0.)] {
        let got = direct::move_faces(&a, &ids, Motion::Translate(Vec3::X * x), cx).unwrap();
        no_tool(&got.changes);
        assert!((valid(&got.body, cx) - (8000. - w * 6. * 20.)).abs() < 1e-7);
    }
}

#[test]
fn cross_drilled_curved_supports_are_trimmed_at_the_new_wall() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let axis = Frame::new(Point3::new(0., -10., 0.), Vec3::Y, Vec3::X).unwrap();
    let stock = [
        scx_make::sphere(&frame(0., 0., 0.), mm(10.), cx)
            .unwrap()
            .body,
        scx_make::cylinder(&axis, mm(10.), mm(20.), cx)
            .unwrap()
            .body,
        scx_make::cone(&axis, [mm(12.), mm(8.)], mm(20.), cx)
            .unwrap()
            .body,
    ];
    for base in &stock {
        let b = bore(base, 0., cx);
        let id = b
            .faces()
            .find(|f| matches!(f.surface(),Surface::Cylinder(c) if c.radius().mm()==3.))
            .unwrap()
            .id();
        let got = direct::move_faces(&b, &[id], Motion::Translate(Vec3::X * 8.), cx).unwrap();
        let control = bore(base, 8., cx);
        assert!((valid(&got.body, cx) - valid(&control, cx)).abs() < 1e-6);
        assert_eq!(got.body.faces().len(), control.faces().len());
        no_tool(&got.changes);
        assert!(!got.changes.faces.kept(id).is_empty());
    }
}

#[test]
fn a_hinge_in_a_rotated_frame_works_at_different_scales() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let origin = Point3::new(12.25, -28.5, 37.);
    let axes = Frame::new(origin, Vec3::new(1., 2., 3.), Vec3::new(2., -1., 0.)).unwrap();
    let (x, z) = (axes.x().as_vec(), axes.z().as_vec());
    for k in [0.1, 1., 10.] {
        let b = scx_make::block(&axes, [mm(17. * k), mm(20. * k), mm(20. * k)], cx)
            .unwrap()
            .body;
        let face = b
            .faces()
            .find(|f| {
                f.uses()
                    .all(|u| ((u.start().point() - origin).dot(z) - 20. * k).abs() < 1e-8)
            })
            .unwrap();
        let pivot = origin + z * (20. * k);
        let angle = -scx_num::fmath::atan2(25., 20.);
        let rot = Affine::rotation(pivot, x, angle).unwrap();
        let s = face.surface().transformed(&rot).unwrap().0;
        let got = direct::replace_faces(&b, &[(face.id(), s)], cx).unwrap();
        assert_eq!(got.body.faces().len(), 5);
        let want = 17. * 16. * 10. * k * k * k;
        assert!((valid(&got.body, cx) - want).abs() < 1e-8 * want);
    }
}

#[test]
fn a_bore_detaching_a_corner_retains_both_solids() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let blank = bore(&b, 0., cx);
    let id = wall(&blank);
    let moved = direct::move_faces(
        &blank,
        &[id],
        Motion::Translate((Vec3::X + Vec3::Y) * 7.5),
        cx,
    )
    .unwrap();
    let cutter = scx_make::cylinder(&frame(7.5, 7.5, -20.), mm(3.), mm(40.), cx)
        .unwrap()
        .body;
    let reference = scx_boolean::boolean(&b, &cutter, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    no_tool(&moved.changes);
    assert_eq!(moved.body.lumps().count(), 2);
    assert!((valid(&moved.body, cx) - valid(&reference, cx)).abs() < 1e-7);
    assert!((area(&moved.body) - area(&reference)).abs() < 1e-7);
    let split = moved.changes.faces.split_of(id).unwrap();
    assert_eq!(split.pieces.len(), 2);
    assert_eq!(moved.changes.faces.kept(id), split.pieces);
}

#[test]
fn a_boss_carries_only_the_material_above_its_support() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let stem = scx_make::cylinder(&frame(0., 0., 8.), mm(3.), mm(8.), cx)
        .unwrap()
        .body;
    let blank = scx_boolean::boolean(&b, &stem, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let id = wall(&blank);
    for x in [8., 11., 15.] {
        let moved = direct::move_faces(&blank, &[id], Motion::Translate(Vec3::X * x), cx).unwrap();
        no_tool(&moved.changes);
        let top = scx_make::cylinder(&frame(x, 0., 10.), mm(3.), mm(6.), cx)
            .unwrap()
            .body;
        let reference = scx_boolean::boolean(&b, &top, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        assert_eq!(moved.body.lumps().count(), reference.lumps().count());
        assert!((valid(&moved.body, cx) - valid(&reference, cx)).abs() < 1e-7);
        assert!((area(&moved.body) - area(&reference)).abs() < 1e-7);
    }
}

#[test]
fn a_new_drag_on_a_compacted_notch_can_close_it_or_move_it_clear() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let blank = bore(&b, 0., cx).compact().0;
    let opened =
        direct::move_faces(&blank, &[wall(&blank)], Motion::Translate(Vec3::X * 8.), cx).unwrap();
    let (notch, map) = opened.body.compact();
    let from = opened
        .changes
        .faces
        .kept(wall(&blank))
        .into_iter()
        .next()
        .unwrap();
    let picked = map.face(from).unwrap();
    assert_eq!(picked, wall(&notch));
    for dx in [-4., -1., 1., 3., 6.] {
        let got = direct::move_faces(&notch, &[picked], Motion::Translate(Vec3::X * dx), cx);
        if dx == -1. {
            assert!(got.is_err());
            continue;
        }
        let result = got.unwrap();
        no_tool(&result.changes);
        let control = bore(&b, 8. + dx, cx);
        assert_eq!(result.body.faces().len(), control.faces().len());
        assert!((valid(&result.body, cx) - valid(&control, cx)).abs() < 1e-7);
        assert!((area(&result.body) - area(&control)).abs() < 1e-7);
    }
}

/// Draft the single plane common to the entire mitred chain, with
/// the four side planes fixed. The chain follows that plane as a unit.
#[test]
fn drafting_the_top_carries_its_four_mitred_rounds() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let sharp = cube(cx);
    let lid = top(&sharp);
    let round = |b: &Brep, cx: &mut Cx<'_>| {
        let edges = b.face(lid).unwrap().uses().map(|u| u.edge().id()).collect();
        scx_blend::blend(
            b,
            &[BlendAsk {
                edges,
                size: Size::Radius(mm(2.)),
                section: Section::Circle,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let rounded = round(&sharp, cx);
    let pull = Vec3::Y.normalized().unwrap();
    let neutral = scx_surface::Plane::new(Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap());
    for angle in [3_f64.to_radians(), -3_f64.to_radians()] {
        let first = scx_local::draft_faces(&sharp, &[lid], &neutral, pull, angle, cx).unwrap();
        let want = round(&first.body, cx);
        let got = scx_offset::draft_faces(&rounded, &[lid], &neutral, pull, angle, cx).unwrap();
        assert!((valid(&got.body, cx) - valid(&want, cx)).abs() < 1e-7);
        assert!((area(&got.body) - area(&want)).abs() < 1e-7);
        let mut kept = std::collections::BTreeSet::new();
        for f in rounded
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        {
            let ids = got.changes.faces.kept(f.id());
            let [id] = ids.as_slice() else {
                panic!("{ids:?}")
            };
            assert!(kept.insert(*id));
            let new = got.body.face(*id).unwrap();
            assert!(
                matches!(new.surface(), Surface::Cylinder(c) if (c.radius().mm() - 2.).abs() < 1e-8)
            );
            for support in f
                .uses()
                .flat_map(|u| u.edge().fins())
                .map(|n| n.face)
                .filter(|&g| matches!(rounded.face(g).unwrap().surface(), Surface::Plane(_)))
            {
                assert!(
                    new.uses()
                        .any(|u| u.edge().fins().any(|n| n.face == support))
                );
            }
        }
        assert_eq!(kept.len(), 4);
    }
}

/// The final crossing check sees only what the lift and split left.
#[test]
fn the_turned_end_shares_one_budget_with_its_crossing_check() {
    let d = Document::default();
    let b = cube(&mut PlainCx::new().cx(&d));
    let lid = top(&b);
    let motion = Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: 70_f64.to_radians(),
    };
    let run = |pc: &mut PlainCx| direct::move_faces(&b, &[lid], motion, &mut pc.cx(&d));
    let mut counter = PlainCx::new();
    let done = run(&mut counter).unwrap();
    let used = counter.charged();
    assert_eq!(used, done.report.work);
    // A clip charges individual checks. An interrupted attempt must
    // retain those checks in the caller's budget, too.
    for limit in [1, 2] {
        let mut pc = PlainCx::with_budget(limit);
        assert!(matches!(
            run(&mut pc),
            Err(scx_offset::OffsetError::Local(
                scx_local::LocalError::Unsupported(scx_local::LocalCause::Move(
                    scx_local::MoveUnsupported::ClipBudget { .. }
                ))
            ))
        ));
        // Budget::charge records the final check that exhausted the limit.
        assert_eq!(pc.charged(), limit + 1);
    }
    let prep = direct::prepare(&b, &[lid], &mut counter.cx(&d)).unwrap();
    let sample = prep
        .apply(motion, &mut PlainCx::with_budget(used).cx(&d))
        .unwrap();
    assert_eq!(sample.report, done.report);
    assert!(
        prep.apply(motion, &mut PlainCx::with_budget(used - 1).cx(&d))
            .is_err()
    );
    let exact = run(&mut PlainCx::with_budget(used)).unwrap();
    assert_eq!(
        scx_record::encode(&exact.body).unwrap(),
        scx_record::encode(&done.body).unwrap()
    );
    assert!(run(&mut PlainCx::with_budget(used - 1)).is_err());
}

/// A side of a distant boss is tangent only on its extension. On the
/// actual face the cylinder and the boss are separated in Y.
#[test]
fn the_extension_of_a_boss_does_not_block_a_bore() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let boss = scx_make::block(&frame(3., 7., 9.), [mm(2.), mm(2.), mm(7.)], cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&b, &boss, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let blank = bore(&stock, 0., cx);
    let id = wall(&blank);
    let prep = direct::prepare(&blank, &[id], cx).unwrap();
    let sample = |x, cx: &mut Cx<'_>| prep.apply(Motion::Translate(Vec3::X * x), cx);
    assert!(sample(7., cx).is_err());
    let moved = sample(2., cx).unwrap();
    let control = bore(&stock, 2., cx);
    assert!((valid(&moved.body, cx) - valid(&control, cx)).abs() < 1e-7);
    assert!((area(&moved.body) - area(&control)).abs() < 1e-7);
    assert_eq!(moved.changes.faces.kept(id), vec![wall(&moved.body)]);
}

/// Translate four walls with and without their floor. In an oblique
/// frame a world box overlaps the fixed walls even for an interior
/// move. The rims still fit until the slot reaches the side.
#[test]
fn an_interior_pocket_keeps_its_faces_until_it_opens() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let at = Frame::new(
        Point3::new(109., 38., -46.),
        Vec3::new(1., -2., 3.),
        Vec3::new(2., 1., 0.),
    )
    .unwrap();
    let (x, y, z) = (at.x().as_vec(), at.y().as_vec(), at.z().as_vec());
    let blank = scx_make::block(&at, [mm(20.); 3], cx).unwrap().body;
    let start = at.origin() + x * 8. + y * 7. + z * 11.;
    let tool = scx_make::block(
        &Frame::new(start, z, x).unwrap(),
        [mm(4.), mm(6.), mm(12.)],
        cx,
    )
    .unwrap()
    .body;
    let body = scx_boolean::boolean(&blank, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let mut walls = Vec::new();
    let mut floor = None;
    for f in body.faces() {
        if f.uses().all(|u| {
            let p = u.start().point() - start;
            (-0.01..4.01).contains(&p.dot(x)) && (-0.01..6.01).contains(&p.dot(y))
        }) {
            if f.uses()
                .all(|u| (u.start().point() - start).dot(z).abs() < 1e-8)
            {
                floor = Some(f.id());
            } else {
                walls.push(f.id());
            }
        }
    }
    assert_eq!(walls.len(), 4);
    let floor = floor.unwrap();
    for shift in [2., 7.99, 8.01] {
        let mut ids = walls.clone();
        for with_floor in [false, true] {
            if with_floor {
                ids.reverse();
                ids.push(floor);
            }
            let done = direct::move_faces(&body, &ids, Motion::Translate(x * shift), cx).unwrap();
            let width = (12. - shift).min(4.);
            assert!((valid(&done.body, cx) - (8000. - width * 6. * 9.)).abs() < 1e-7);
            if shift < 8. {
                for f in body.faces() {
                    assert_eq!(done.changes.faces.kept(f.id()), vec![f.id()]);
                }
                let base = done.body.face(floor).unwrap();
                for u in base.uses() {
                    let dx = (u.start().point() - start).dot(x) - shift;
                    assert!(dx.abs() < 1e-8 || (dx - 4.).abs() < 1e-8);
                }
            }
        }
    }
}

fn round_recess(cx: &mut Cx<'_>) -> Brep {
    let stock = recess_block(cx);
    let ball = scx_make::sphere(&frame(6., 5., 8.), mm(7.), cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&stock, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let side = side_at(&cut, Vec3::X);
    let edge = cut
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            ) && e.fins().any(|u| u.face == side)
        })
        .unwrap()
        .id();
    scx_blend::blend(
        &cut,
        &[BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.5))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0
}

fn side_at(b: &Brep, n: Vec3) -> FaceId {
    b.faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n)>0.99999))
        .unwrap()
        .id()
}

#[test]
fn closing_and_reopening_the_window_of_a_recess() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = round_recess(cx);
    let id = side_at(&stock, Vec3::Y);
    let v = valid(&stock, cx);
    let mut low = PlainCx::with_budget(1);
    assert!(direct::move_faces(&stock, &[id], Motion::Offset(mm(0.5)), &mut low.cx(&doc)).is_err());
    // Only the cap of height 0.25 is missing from the added slab.
    let cap = std::f64::consts::PI * 0.25 * 0.25 * (7. - 0.25 / 3.);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
    for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
        let mut draft = stock.edit();
        draft.transform(&map, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        for replace in [false, true] {
            let mut input = body.clone();
            let mut pick = id;
            for step in [0.5, -0.5, 0.5, -0.5] {
                let f = input.face(pick).unwrap();
                let Surface::Plane(plane) = f.surface() else {
                    panic!()
                };
                let flip = if f.shell(scx_brep::FaceSide::Front).region().is_solid() {
                    -1.
                } else {
                    1.
                };
                let shift = plane.frame().z().as_vec() * (step * flip);
                let target = f
                    .surface()
                    .transformed(&Affine::translation(shift))
                    .unwrap()
                    .0;
                let out = if replace {
                    direct::replace_faces(&input, &[(pick, target)], cx)
                } else {
                    direct::move_faces(&input, &[pick], Motion::Offset(mm(step)), cx)
                }
                .unwrap();
                no_tool(&out.changes);
                // Adding or retiring an isolated rim leaves the face
                // identities intact, including the opposite wall.
                for original in input.faces() {
                    assert_eq!(out.changes.faces.kept(original.id()), vec![original.id()]);
                }
                let kept = out.changes.faces.kept(pick);
                assert_eq!(kept.len(), 1);
                pick = kept[0];
                assert_eq!(
                    out.body.face(pick).unwrap().loops().len(),
                    if step > 0. { 1 } else { 2 }
                );
                let delta = if step > 0. {
                    21. * 20. * step - cap
                } else {
                    0.
                };
                assert!((valid(&out.body, cx) - v - delta).abs() < 1e-6);
                input = out.body;
            }
        }
    }
}

#[test]
fn cutting_through_the_conical_lip_of_a_recess() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = round_recess(cx);
    for n in [Vec3::X, Vec3::Y, Vec3::Z] {
        let id = side_at(&b, n);
        let plane = b
            .face(id)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(n * (-0.5)))
            .unwrap()
            .0;
        let split = scx_boolean::split(&b, &scx_boolean::Tool::Surface(&plane), cx).unwrap();
        let (reference, _) = split.done.body.part(&split.back, &doc).unwrap();
        let v = valid(&reference, cx);
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
        let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
        for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
            let mut draft = b.edit();
            draft.transform(&map, &doc).unwrap();
            let body = draft.finish(&doc).unwrap().0;
            let made = direct::move_faces(&body, &[id], Motion::Offset(mm(-0.5)), cx).unwrap();
            no_tool(&made.changes);
            // The top cut reaches both sides and leaves two planar islands.
            assert_eq!(
                made.changes.faces.kept(id).len(),
                if n == Vec3::Z { 2 } else { 1 }
            );
            assert!((valid(&made.body, cx) - v).abs() < 1e-6);
        }
    }
}

#[test]
fn several_windows_of_the_same_face_keep_their_winding_on_return() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for gap in [0.02, 0.07, 0.12] {
        let mut b = scx_make::block(&frame(-20., -10., -10.), [mm(40.), mm(20.), mm(20.)], cx)
            .unwrap()
            .body;
        for x in [-8., 8.] {
            let ball = scx_make::sphere(&frame(x, 5. + gap, 8.), mm(5.), cx)
                .unwrap()
                .body;
            b = scx_boolean::boolean(&b, &ball, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let v = valid(&b, cx);
        let pick = side_at(&b, Vec3::Y);
        let back = side_at(&b, -Vec3::Y);
        for distance in [0.25, -0.25, 0.5, -0.5, 1., -1.] {
            let made =
                direct::move_faces(&b, &[pick], Motion::Translate(Vec3::Y * distance), cx).unwrap();
            assert_eq!(made.changes.faces.touch(back), None);
            for original in b.faces() {
                assert_eq!(made.changes.faces.kept(original.id()), vec![original.id()]);
            }
            for sphere in made
                .body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            {
                for lp in sphere.loops().skip(1) {
                    assert_eq!(lp.record().is_outer(sphere.surface()), Some(false));
                }
            }
            b = made.body;
            let want = if distance > 0. {
                800. * distance - 2. * std::f64::consts::PI * gap * gap * (5. - gap / 3.)
            } else {
                0.
            };
            let delta = valid(&b, cx) - v;
            assert!((delta - want).abs() < 1e-6);
            assert_eq!(
                b.face(pick).unwrap().loops().len(),
                if distance > 0. { 1 } else { 3 }
            );
        }
    }
}

#[test]
fn the_same_window_crosses_a_seam_or_a_pole_and_returns() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(&frame(-20., -10., -10.), [mm(40.), mm(20.), mm(20.)], cx)
        .unwrap()
        .body;
    let gap = 0.12;
    let cap = std::f64::consts::PI * gap * gap * (5. - gap / 3.);
    // The point set is identical. The window crosses a meridian,
    // contains a pole, or sits beside an oblique rim.
    for (z, x) in [
        (Vec3::Z, Vec3::Y),
        (Vec3::Y, Vec3::Z),
        (Vec3::new(0.2, 0.75, 0.45), Vec3::X),
    ] {
        let tf = Frame::new(Point3::new(-8., 5. + gap, 8.), z, x).unwrap();
        let ball = scx_make::sphere(&tf, mm(5.), cx).unwrap().body;
        let stock = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let v = valid(&stock, cx);
        let id = side_at(&stock, Vec3::Y);
        let back = side_at(&stock, -Vec3::Y);
        for both in [false, true] {
            let mut input = stock.clone();
            for (step, at) in [(gap, gap), (0.13, 0.25), (-0.13, gap), (-gap, 0.)] {
                let out = if both {
                    direct::move_faces(&input, &[id, back], Motion::Translate(Vec3::Y * step), cx)
                } else {
                    direct::move_faces(&input, &[id], Motion::Offset(mm(step)), cx)
                }
                .unwrap();
                no_tool(&out.changes);
                for f in stock.faces() {
                    assert_eq!(out.changes.faces.kept(f.id()), vec![f.id()]);
                }
                if step == gap {
                    // The split arcs now name one selectable ring.
                    for u in input.face(id).unwrap().loops().nth(1).unwrap().uses() {
                        assert_eq!(out.changes.edges.kept(u.edge().id()).len(), 1);
                        assert_eq!(out.changes.vertices.kept(u.edge().start().id()).len(), 1);
                    }
                }
                input = out.body;
                let added = if both { 0. } else { 800. * at };
                let missing = if at > 0. { cap } else { 0. };
                assert!((valid(&input, cx) - v - added + missing).abs() < 1e-6);
                assert_eq!(
                    input.face(id).unwrap().loops().len(),
                    if at > gap { 1 } else { 2 }
                );
            }
        }
        let mut input = stock;
        let sphere = input
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        for step in [0.25, -0.25] {
            let out = direct::move_faces(&input, &[sphere], Motion::Offset(mm(step)), cx).unwrap();
            assert_eq!(out.changes.faces.kept(sphere), vec![sphere]);
            input = out.body;
            let cavity = |r: f64| std::f64::consts::PI * (r + 2.) * (r + 2.) * (r - (r + 2.) / 3.);
            let gain = if step > 0. {
                cavity(5.) - cavity(4.75) - cap
            } else {
                0.
            };
            assert!((valid(&input, cx) - v - gain).abs() < 1e-6);
        }
    }
}

fn window_stock(cx: &mut Cx<'_>, y: f64) -> Brep {
    let stock = recess_block(cx);
    let ball = scx_make::sphere(&frame(6., y, 8.), mm(7.), cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&stock, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
        .compact()
        .0
}

#[test]
fn the_two_sides_of_a_block_can_move_past_a_window_and_back() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = window_stock(cx, 5.);
    let side = side_at(&stock, Vec3::Y);
    let back = side_at(&stock, -Vec3::Y);
    let cap = std::f64::consts::PI * 0.25 * 0.25 * (7. - 0.25 / 3.);
    let v = valid(&stock, cx);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
    for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
        let mut draft = stock.edit();
        draft.transform(&map, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        for rev in [false, true] {
            let mut input = body.clone();
            let ids = if rev { [back, side] } else { [side, back] };
            let mut prev = 0.;
            for target in [0.5, 0., 0.25, 0.5, 0.25, 0.] {
                let shift = map.apply_vec(Vec3::Y) * (target - prev);
                let out = direct::move_faces(&input, &ids, Motion::Translate(shift), cx).unwrap();
                no_tool(&out.changes);
                for id in ids {
                    assert_eq!(out.changes.faces.kept(id), vec![id]);
                }
                assert_eq!(
                    out.body.face(side).unwrap().loops().len(),
                    if target > 0.25 { 1 } else { 2 }
                );
                let delta = if target == 0. { 0. } else { cap };
                assert!((valid(&out.body, cx) - v + delta).abs() < 1e-6);
                input = out.body;
                prev = target;
            }
        }
    }
}

#[test]
fn a_moved_spherical_cut_matches_subtracting_it_last() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let mut b = window_stock(cx, 5.);
    let mut y = 5.;
    for next in [4.5, 5., 4.75, 4.5, 4.75, 5.] {
        let sphere = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        let want = window_stock(cx, next);
        let out =
            direct::move_faces(&b, &[sphere], Motion::Translate(Vec3::Y * (next - y)), cx).unwrap();
        assert_eq!(out.changes.faces.kept(sphere), vec![sphere]);
        assert_eq!(out.body.edges().len(), want.edges().len());
        assert!((valid(&out.body, cx) - valid(&want, cx)).abs() < 1e-6);
        no_tool(&out.changes);
        b = out.body;
        y = next;
    }
}

#[test]
fn an_existing_tangent_window_keeps_its_edge_and_vertex_lineage() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = window_stock(cx, 4.75);
    let id = side_at(&b, Vec3::Y);
    let rim = b
        .face(id)
        .unwrap()
        .loops()
        .find(|lp| lp.len() == 1)
        .unwrap()
        .uses()
        .next()
        .unwrap()
        .edge();
    let v = valid(&b, cx);
    for scale in [0.99, 1.02] {
        let a = Affine::from_axes(
            Vec3::X * scale,
            Vec3::Y * scale,
            Vec3::Z * scale,
            Point3::ORIGIN,
        );
        let mut supports = b
            .faces()
            .map(|f| (f.id(), f.surface().transformed(&a).unwrap().0))
            .collect::<Vec<_>>();
        for _ in 0..2 {
            let out = direct::replace_faces(&b, &supports, cx).unwrap();
            assert_eq!(out.changes.edges.kept(rim.id()).len(), 1);
            assert_eq!(out.changes.vertices.kept(rim.start().id()).len(), 1);
            assert!((valid(&out.body, cx) - v * scale * scale * scale).abs() < 1e-6);
            no_tool(&out.changes);
            supports.reverse();
        }
    }
}

/// A single translation carries both disks, including after both
/// leave the block. The order of the replacements does not matter.
#[test]
fn replacing_a_pair_of_bores_can_close_both_openings() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let blank = bore(&bore(&b, -4., cx), 4., cx);
    let mut ids: Vec<_> = blank
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(ids.len(), 2);
    for _ in 0..2 {
        for y in [4., 8., 14.] {
            let delta = Vec3::Y * y;
            let map = Affine::translation(delta);
            let with: Vec<_> = ids
                .iter()
                .map(|&id| {
                    (
                        id,
                        blank
                            .face(id)
                            .unwrap()
                            .surface()
                            .transformed(&map)
                            .unwrap()
                            .0,
                    )
                })
                .collect();
            let moved = direct::move_faces(&blank, &ids, Motion::Translate(delta), cx).unwrap();
            let replaced = direct::replace_faces(&blank, &with, cx).unwrap();
            let mut reference = b.clone();
            for x in [-4., 4.] {
                let tool = scx_make::cylinder(&frame(x, y, -20.), mm(3.), mm(40.), cx).unwrap();
                reference = scx_boolean::boolean(
                    &reference,
                    &tool.body,
                    scx_boolean::BooleanOp::Subtract,
                    cx,
                )
                .unwrap()
                .body;
            }
            for result in [&moved, &replaced] {
                no_tool(&result.changes);
                assert!((valid(&result.body, cx) - valid(&reference, cx)).abs() < 1e-7);
                assert!((area(&result.body) - area(&reference)).abs() < 1e-7);
                for &id in &ids {
                    let kept = result.changes.faces.kept(id);
                    assert_eq!(kept.is_empty(), y > 13.);
                    if y < 7. {
                        assert_eq!(kept, vec![id]);
                    }
                }
            }
        }
        ids.reverse();
    }
}
/// A group can open only part of its row on the side. The neighbouring
/// unpicked wall stays at its original centre. Keep the two side
/// fragments in the same split in either selection order.
#[test]
fn an_opening_and_a_closed_bore_share_a_moving_row() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let at = Frame::new(
        Point3::new(700., 1200., -380.),
        Vec3::new(1., -2., 3.),
        Vec3::new(2., 1., 0.),
    )
    .unwrap();
    let p = scx_num::vector2d::Point2::new;
    let corners = [
        p(0., 0.),
        p(40., 0.),
        p(40., 16.),
        p(36., 20.),
        p(4., 20.),
        p(0., 16.),
    ];
    let outer = (0..6)
        .map(|i| scx_planar::Segment::line(corners[i], corners[(i + 1) % 6]))
        .collect();
    let hole = |x, y, r| {
        vec![scx_planar::Segment::circle(
            p(x, y),
            r,
            scx_num::frame::Sense::Reversed,
        )]
    };
    let region = scx_planar::Region::new(
        outer,
        vec![hole(11., 10., 3.), hole(20., 6., 2.), hole(29., 10., 3.)],
        d.resolution(),
    )
    .unwrap();
    let m = scx_make::extrude(&region, &at, scx_make::Span::new(mm(-2.), mm(3.)), cx).unwrap();
    let side = m.faces.walls[0][3];
    let [a, b, c] = [1, 2, 3].map(|i| m.faces.walls[i][0]);
    let v = at.y().as_vec() * 10.;
    let want = (784. - (4.5 + 4. + 9.) * std::f64::consts::PI) * 5.;
    for ids in [[a, b], [b, a]] {
        let targets = ids.map(|id| {
            let old = m.body.face(id).unwrap().surface();
            (id, old.transformed(&Affine::translation(v)).unwrap().0)
        });
        let moved = direct::move_faces(&m.body, &ids, Motion::Translate(v), cx).unwrap();
        let replaced = direct::replace_faces(&m.body, &targets, cx).unwrap();
        for out in [moved, replaced] {
            no_tool(&out.changes);
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
            let split = out.changes.faces.split_of(side).unwrap();
            assert_eq!(split.pieces.len(), 2);
            assert_eq!(out.changes.faces.kept(side), split.pieces);
            for (id, y) in [(a, 20.), (b, 16.), (c, 10.)] {
                let kept = out.changes.faces.kept(id);
                assert_eq!(kept.len(), 1);
                let Surface::Cylinder(wall) = out.body.face(kept[0]).unwrap().surface() else {
                    panic!("lost a bore")
                };
                assert!(
                    ((wall.frame().origin() - at.origin()).dot(at.y().as_vec()) - y).abs() < 1e-8
                );
            }
        }
    }
    // After committing two openings, carry both of them clear of the
    // bevels' extensions while the centre bore opens on the straight.
    let first = direct::move_faces(&m.body, &[a, c], Motion::Translate(v), cx).unwrap();
    let (part, map) = first.body.compact();
    let mut group = [a, b, c].map(|id| map.face(first.changes.faces.kept(id)[0]).unwrap());
    for _ in 0..2 {
        let next = direct::move_faces(&part, &group, Motion::Translate(at.y().as_vec() * 14.), cx)
            .unwrap();
        no_tool(&next.changes);
        assert!(next.changes.faces.kept(group[0]).is_empty());
        assert!(next.changes.faces.kept(group[2]).is_empty());
        assert_eq!(next.changes.faces.kept(group[1]).len(), 1);
        let half = 2. * std::f64::consts::PI;
        assert!((valid(&next.body, cx) - (784. - half) * 5.).abs() < 1e-7);
        group.reverse();
    }
}

/// The X displacements of the two axes round at different spacings.
/// Subtracting the nearer origin puts the sum for the other exactly
/// on a rounding tie. A common shift must reproduce both targets.
#[test]
fn replacing_bores_can_straddle_a_change_of_coordinate_spacing() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::block(&frame(1014., -10., -10.), [mm(24.), mm(20.), mm(20.)], cx)
        .unwrap()
        .body;
    let input = bore(&bore(&b, 1020., cx), 1031., cx);
    let v = Vec3::new(0.07, 8., 0.);
    let map = Affine::translation(v);
    let mut surfaces: Vec<_> = input
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(|f| (f.id(), f.surface().transformed(&map).unwrap().0))
        .collect();
    let ids: Vec<_> = surfaces.iter().map(|(id, _)| *id).collect();
    let moved = direct::move_faces(&input, &ids, Motion::Translate(v), cx).unwrap();
    let want = valid(&moved.body, cx);
    for _ in 0..2 {
        let replaced = direct::replace_faces(&input, &surfaces, cx).unwrap();
        assert!((valid(&replaced.body, cx) - want).abs() < 1e-7);
        for (id, s) in &surfaces {
            let Surface::Cylinder(target) = s else {
                panic!("a cylinder")
            };
            let kept = replaced.changes.faces.kept(*id);
            assert_eq!(kept.len(), 1);
            let Surface::Cylinder(got) = replaced.body.face(kept[0]).unwrap().surface() else {
                panic!("a bore")
            };
            assert!(
                (got.frame().origin() - target.frame().origin())
                    .cross(Vec3::Z)
                    .length()
                    < 1e-8
            );
        }
        surfaces.reverse();
    }
}

/// A second drag starts on two open notches. Each piece of the side
/// must follow the merged face, including the strip between the cuts.
#[test]
fn a_new_drag_can_close_two_notches_on_the_same_side() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let blank = bore(&bore(&b, -4., cx), 4., cx);
    let walls = |body: &Brep| {
        body.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect::<Vec<_>>()
    };
    let opened =
        direct::move_faces(&blank, &walls(&blank), Motion::Translate(Vec3::Y * 10.), cx).unwrap();
    let (body, _) = opened.body.compact();
    let mut arcs = walls(&body);
    assert_eq!(arcs.len(), 2);
    let side: Vec<_> = body.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().y.abs()>0.99999 && (p.frame().origin().y-10.).abs()<1e-8)
    }).map(scx_brep::Face::id).collect();
    assert_eq!(side.len(), 3);
    for _ in 0..2 {
        for (dy, reference) in [(-10., &blank), (5., &b)] {
            let got =
                direct::move_faces(&body, &arcs, Motion::Translate(Vec3::Y * dy), cx).unwrap();
            no_tool(&got.changes);
            assert!((valid(&got.body, cx) - valid(reference, cx)).abs() < 1e-7);
            assert!((area(&got.body) - area(reference)).abs() < 1e-7);
            assert_eq!(got.body.faces().len(), reference.faces().len());
            let merged = got.changes.faces.kept(*side.first().unwrap());
            assert_eq!(merged.len(), 1);
            assert!(side.iter().all(|&id| got.changes.faces.kept(id) == merged));
            for &id in &arcs {
                assert_eq!(got.changes.faces.kept(id).len(), usize::from(dy < 0.));
            }
        }
        arcs.reverse();
    }
}

/// Pull one notch back into the block. The two flanks of that notch
/// coalesce. The far side of the untouched notch has a different origin.
#[test]
fn closing_one_notch_preserves_the_next_and_its_far_flank() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = cube(cx);
    let blank = bore(&bore(&b, -4., cx), 4., cx);
    let mut holes: Vec<_> = blank
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    holes.sort_by(|&a, &b| {
        let x = |id| match blank.face(id).unwrap().surface() {
            Surface::Cylinder(c) => c.frame().origin().x,
            _ => panic!("expected a bore"),
        };
        x(a).total_cmp(&x(b))
    });
    let [left, right] = holes.as_slice() else {
        panic!("expected two bores")
    };
    let by = Vec3::Y * 10.;
    let open = direct::move_faces(&blank, &holes, Motion::Translate(by), cx).unwrap();
    let arc = |old| open.changes.faces.kept(old).into_iter().next().unwrap();
    let mut pieces: Vec<_> = open
        .body
        .faces()
        .filter_map(|f| {
            let Surface::Plane(p) = f.surface() else {
                return None;
            };
            if p.frame().z().as_vec().y.abs() < 0.99999 || (p.frame().origin().y - 10.).abs() > 1e-8
            {
                return None;
            }
            let x = f
                .uses()
                .map(|u| u.start().point().x)
                .fold(f64::INFINITY, f64::min);
            Some((x, f.id()))
        })
        .collect();
    pieces.sort_by(|a, b| a.0.total_cmp(&b.0));
    let [(_, a), (_, b), (_, c)] = pieces.as_slice() else {
        panic!("expected three side pieces")
    };
    for dy in [-10., -1.] {
        let made = direct::move_faces(
            &open.body,
            &[arc(*left)],
            Motion::Translate(Vec3::Y * dy),
            cx,
        )
        .unwrap();
        let kept = |id| made.changes.faces.kept(id);
        for id in [*a, *b, *c, arc(*left), arc(*right)] {
            assert_eq!(kept(id).len(), 1);
        }
        assert_ne!(kept(*c), kept(*b));
        assert_eq!(kept(*a) == kept(*b), dy == -10.);
        let mut control = cube(cx);
        for (x, y) in [(-4., 10. + dy), (4., 10.)] {
            let tool = scx_make::cylinder(&frame(x, y, -20.), mm(3.), mm(40.), cx).unwrap();
            control =
                scx_boolean::boolean(&control, &tool.body, scx_boolean::BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
        }
        assert!((valid(&made.body, cx) - valid(&control, cx)).abs() < 1e-7);
        assert!((area(&made.body) - area(&control)).abs() < 1e-7);
        no_tool(&made.changes);
    }
}

/// Rounded support coordinates must not turn an unresolved sliver
/// into a successful deletion, either before or after opening a hole.
#[test]
fn the_contact_band_of_a_bore_survives_compaction() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let at = Frame::new(
        Point3::new(700., 1200., -380.),
        Vec3::new(1., -2., 3.),
        Vec3::new(2., 1., 0.),
    )
    .unwrap();
    let p = scx_num::vector2d::Point2::new;
    let corners = [p(0., 0.), p(38., 0.), p(38., 24.), p(0., 24.)];
    let outer = (0..4)
        .map(|i| scx_planar::Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let circle = scx_planar::Segment::circle(p(19., 12.), 1.41, scx_num::frame::Sense::Reversed);
    let region = scx_planar::Region::new(outer, vec![vec![circle]], d.resolution()).unwrap();
    let m = scx_make::extrude(&region, &at, scx_make::Span::new(mm(-2.), mm(3.)), cx).unwrap();
    let blank = m.body.compact().0;
    let open = direct::move_faces(
        &blank,
        &[wall(&blank)],
        Motion::Translate(at.y().as_vec() * 12.),
        cx,
    )
    .unwrap();
    let notch = open.body.compact().0;
    let zone = d.resolution().zone().mm();
    for (stock, travel) in [(&blank, 12.), (&notch, 0.)] {
        let id = wall(stock);
        for sign in [-1., 1.] {
            for gap in [-2. * zone, -zone, 0., zone, 2. * zone] {
                let v = at.y().as_vec() * (travel + sign * (1.41 + gap)) + at.x().as_vec() * 0.32;
                let s = stock
                    .face(id)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(v))
                    .unwrap()
                    .0;
                let moved = direct::move_faces(stock, &[id], Motion::Translate(v), cx);
                let changed = direct::replace_faces(stock, &[(id, s)], cx);
                for result in [moved, changed] {
                    if gap.abs() <= zone && sign < 0. {
                        assert!(result.is_err(), "travel {travel} sign {sign} gap {gap}");
                        continue;
                    }
                    let out = result.unwrap();
                    valid(&out.body, cx);
                    assert_eq!(
                        out.changes.faces.kept(id).is_empty(),
                        sign > 0. && gap >= -zone
                    );
                }
            }
        }
    }
}

/// Both planes pass through their own centres. Along a ruling the
/// remaining height is the positive part of 20 - k*x - k*y.
/// At k=1 the two planes meet at the corner. Beyond that point
/// subtracting the negative tetrahedron increases the volume.
#[test]
fn the_two_ends_can_meet_and_clip_a_shared_corner() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = cube(cx);
    let lid = top(&b);
    let floor = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().z + 10.).abs() < 1e-8))
        .unwrap()
        .id();
    for k in [0.8_f64, 0.99998, 1., 1.00002, 1.3, 2., 0.8] {
        let target = |id, z, axis| {
            let rotate =
                Affine::rotation(Point3::new(0., 0., z), axis, scx_num::fmath::atan(k)).unwrap();
            (
                id,
                b.face(id)
                    .unwrap()
                    .surface()
                    .transformed(&rotate)
                    .unwrap()
                    .0,
            )
        };
        let mut pair = [target(lid, 10., Vec3::Y), target(floor, -10., Vec3::X)];
        let mut before = None;
        for _ in 0..2 {
            let got =
                direct::replace_faces(&b, &pair, cx).unwrap_or_else(|e| panic!("slope {k}: {e:?}"));
            no_tool(&got.changes);
            let want = 8000. + scx_num::fmath::powi((20. * (k - 1.)).max(0.), 3) / (6. * k * k);
            assert!((valid(&got.body, cx) - want).abs() < 1e-7);
            let bounds = got.body.bounding_box().unwrap();
            for (id, s) in &pair {
                let kept = got.changes.faces.kept(*id);
                assert_eq!(kept.len(), 1);
                assert!(scx_surface::same_surface(
                    got.body.face(kept[0]).unwrap().surface(),
                    s,
                    &bounds,
                    d.resolution()
                ));
            }
            let key = (got.body.content_hash(), got.changes, got.report);
            if let Some(ref expected) = before {
                assert_eq!(&key, expected);
            }
            before = Some(key);
            pair.reverse();
        }
    }
}

#[test]
fn projecting_end_crosses_a_shoulder() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for (x, y, round, hole) in [
        (-12., 0., true, false),
        (-7., 0., true, true),
        (-11., -11., true, false),
        (-12., 0., false, true),
        (-12., -12., false, false),
    ] {
        let stock = |z: f64, cx: &mut Cx<'_>| {
            let lower = z.max(-10.);
            let block = scx_make::block(
                &frame(-10., -10., lower),
                [mm(20.), mm(20.), mm(10. - lower)],
                cx,
            )
            .unwrap()
            .body;
            if hole { bore(&block, 4., cx) } else { block }
        };
        let post = |z, cx: &mut Cx<'_>| {
            if round {
                scx_make::cylinder(&frame(x, y, z), mm(6.), mm(3. - z), cx)
                    .unwrap()
                    .body
            } else {
                scx_make::block(
                    &frame(x - 6., y - 6., z),
                    [mm(12.), mm(12.), mm(3. - z)],
                    cx,
                )
                .unwrap()
                .body
            }
        };
        let union = |z, cx: &mut Cx<'_>| {
            scx_boolean::boolean(
                &stock(z, cx),
                &post(z, cx),
                scx_boolean::BooleanOp::Union,
                cx,
            )
            .unwrap()
            .body
        };
        let u = union(-17., cx);
        let id = u
            .faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                p.frame().z().as_vec().z.abs() > 0.99 && (p.frame().origin().z + 17.).abs() < 1e-8
            })
            .unwrap()
            .id();
        let delta = [6.99, 7., 7.01, 13., 19.99, 20., 21.];
        let mut seen = std::collections::BTreeMap::new();
        for dz in delta.into_iter().chain(delta.into_iter().rev()) {
            let reference = if dz < 20. {
                union(dz - 17., cx)
            } else {
                stock(dz - 17., cx)
            };
            let target = u
                .face(id)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(Vec3::Z * dz))
                .unwrap()
                .0;
            for (method, made) in [
                direct::move_faces(&u, &[id], Motion::Offset(mm(-dz)), cx),
                direct::move_faces(&u, &[id], Motion::Translate(Vec3::Z * dz), cx),
                direct::replace_faces(&u, &[(id, target)], cx),
            ]
            .into_iter()
            .enumerate()
            {
                let made = made.unwrap_or_else(|e| panic!("{x} {y} {round} {dz} {e:?}"));
                let result = &made.body;
                no_tool(&made.changes);
                let kept = made.changes.faces.kept(id);
                assert_eq!(kept.len(), 1);
                for g in kept {
                    let Surface::Plane(p) = result.face(g).unwrap().surface() else {
                        panic!()
                    };
                    assert!((p.frame().origin().z + 17. - dz).abs() < 1e-8);
                }
                assert_eq!(result.faces().len(), reference.faces().len());
                assert!((valid(result, cx) - valid(&reference, cx)).abs() < 1e-7);
                let key = (result.content_hash(), made.changes, made.report);
                if let Some(old) = seen.insert((dz.to_bits(), method), key.clone()) {
                    assert_eq!(old, key);
                }
            }
        }
    }
}

#[test]
fn projecting_end_leaves_the_other_foot_in_place() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let post = |stock: &Brep, x, z, cx: &mut Cx<'_>| {
        let c = scx_make::cylinder(&frame(x, 0., z), mm(6.), mm(3. - z), cx)
            .unwrap()
            .body;
        scx_boolean::boolean(stock, &c, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    };
    let base = post(&cube(cx), 12., -19., cx);
    let b = post(&base, -12., -17., cx);
    let bottom = |b: &Brep, z: f64| {
        b.faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                p.frame().z().as_vec().z.abs() > 0.99 && (p.frame().origin().z - z).abs() < 1e-8
            })
            .unwrap()
            .id()
    };
    let id = bottom(&b, -17.);
    for h in [2., 5.] {
        let start = post(&base, -12., -10. - h, cx);
        let landed = direct::move_faces(
            &start,
            &[bottom(&start, -10. - h)],
            Motion::Offset(mm(-h - d.resolution().zone().mm())),
            cx,
        )
        .unwrap();
        assert_eq!(
            landed.changes.faces.kept(bottom(&start, -10. - h)),
            vec![bottom(&landed.body, -10.)]
        );
        valid(&landed.body, cx);
    }
    let landed = direct::move_faces(&b, &[id], Motion::Offset(mm(-7.)), cx).unwrap();
    let expected = post(&base, -12., -10., cx);
    assert!((valid(&landed.body, cx) - valid(&expected, cx)).abs() < 1e-7);
    assert_eq!(
        landed.changes.faces.kept(id),
        vec![bottom(&landed.body, -10.)]
    );
    assert_eq!(landed.body.faces().len(), expected.faces().len());
    let ref_stock = scx_make::block(&frame(-10., -10., -9.), [mm(20.), mm(20.), mm(19.)], cx)
        .unwrap()
        .body;
    let other = post(&ref_stock, 12., -19., cx);
    let expected = post(&other, -12., -9., cx);
    let continued = direct::move_faces(
        &landed.body,
        &[bottom(&landed.body, -10.)],
        Motion::Offset(mm(-1.)),
        cx,
    )
    .unwrap();
    assert!((valid(&continued.body, cx) - valid(&expected, cx)).abs() < 1e-7);
    let next = direct::move_faces(&b, &[id], Motion::Offset(mm(-8.)), cx).unwrap();
    assert!((valid(&next.body, cx) - valid(&expected, cx)).abs() < 1e-7);
    // Both circular walls end at z=3. Beyond it the second post
    // remains joined only over the part inside the square.
    let cap = direct::move_faces(&b, &[id], Motion::Offset(mm(-20.)), cx).unwrap();
    let area = 400. - (36. * scx_num::fmath::acos(2. / 6.) - 2. * 32_f64.sqrt());
    for dx in [0.01, 1., 5.] {
        let after = direct::move_faces(&b, &[id], Motion::Offset(mm(-20. - dx)), cx).unwrap();
        assert!((valid(&cap.body, cx) - valid(&after.body, cx) - dx * area).abs() < 1e-7);
        assert_eq!(after.body.lumps().count(), 1);
    }
}

#[test]
fn projecting_end_collects_two_successive_treads() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let stairs = |z: f64, cx: &mut Cx<'_>| {
        let mut b = scx_make::block(&frame(-10., -10., z), [mm(6.), mm(20.), mm(10. - z)], cx)
            .unwrap()
            .body;
        for (x, level) in [(-4., -10.), (2., -5.)] {
            let lower = z.max(level);
            let block = scx_make::block(
                &frame(x, -10., lower),
                [mm(6.), mm(20.), mm(10. - lower)],
                cx,
            )
            .unwrap()
            .body;
            b = scx_boolean::boolean(&b, &block, scx_boolean::BooleanOp::Union, cx)
                .unwrap()
                .body;
        }
        b
    };
    let b = stairs(-15., cx);
    let id=b.faces().find(|f|matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().z.abs()>0.99 && (p.frame().origin().z+15.).abs()<1e-8)).unwrap().id();
    for dz in [5., 7., 10., 11.] {
        let got = direct::move_faces(&b, &[id], Motion::Offset(mm(-dz)), cx).unwrap();
        let expected = stairs(dz - 15., cx);
        assert_eq!(got.changes.faces.kept(id).len(), 1);
        assert_eq!(got.body.faces().len(), expected.faces().len());
        assert!((valid(&got.body, cx) - valid(&expected, cx)).abs() < 1e-7);
    }
}

/// A cylinder touches at one generator before losing a circular segment.
/// Put the contact both on and away from the seam.
#[test]
fn the_tilted_end_crosses_a_circular_rim() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::cylinder(&Frame::WORLD, mm(5.), mm(10.), cx)
        .unwrap()
        .body;
    let lid = top(&b);
    for axis in [Vec3::Y, -Vec3::Y, Vec3::new(1., 2., 0.)] {
        for slope in [1.99_f64, 1.999999, 2., 2.000001, 2.01, 4.] {
            let by = Motion::Rotate {
                point: Point3::new(0., 0., 10.),
                axis: axis.normalized().unwrap(),
                angle: scx_num::fmath::atan(slope),
            };
            let out = direct::move_faces(&b, &[lid], by, cx).unwrap();
            let x = (10. / slope).min(5.);
            let y = (25. - x * x).sqrt();
            let area = 25. * (std::f64::consts::FRAC_PI_2 + scx_num::fmath::asin(x / 5.)) + x * y;
            let want = 10. * area + slope * 2. * y * y * y / 3.;
            assert!((valid(&out.body, cx) - want).abs() < 1e-7);
            no_tool(&out.changes);
        }
    }
}

/// The two mouths can cross different steps. Moving the original
/// cut volume would copy steps to the new location and leave a lip.
#[test]
fn a_bore_moves_across_both_stepped_ends() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for partial in [false, true] {
        let mut stock = cube(cx);
        for (x, z, op) in [
            (-12., -16., BooleanOp::Union),
            if partial {
                (12., -24., BooleanOp::Subtract)
            } else {
                (12., -4., BooleanOp::Union)
            },
        ] {
            let post = scx_make::cylinder(&frame(x, 0., z), mm(9.), mm(20.), cx).unwrap();
            stock = boolean(&stock, &post.body, op, cx).unwrap().body;
        }
        let cut = |x, cx: &mut Cx<'_>| {
            let z = if partial { -10. } else { -30. };
            let tool = scx_make::cylinder(&frame(x, 0., z), mm(4.), mm(60.), cx).unwrap();
            boolean(&stock, &tool.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let b = cut(0., cx);
        let id = |b: &Brep| {
            b.faces().find(|f|matches!(f.surface(),Surface::Cylinder(c) if (c.radius().mm()-4.).abs()<1e-8)).unwrap().id()
        };
        let f = id(&b);
        if partial {
            let half_move = |dx: f64, cx: &mut Cx<'_>| {
                let by = Motion::Translate(Vec3::X * (dx * 0.5));
                let half = direct::move_faces(&b, &[f], by, cx)?.body.compact().0;
                direct::move_faces(&half, &[id(&half)], by, cx)
            };
            // An existing opening has two separate rulings while
            // there is overlap. The Boolean tangent would have four fins.
            for dx in [-0.9999999, -1., -1.0000001] {
                let v = Vec3::X * dx;
                let plane = b
                    .face(f)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(v))
                    .unwrap()
                    .0;
                for out in [
                    direct::move_faces(&b, &[f], Motion::Translate(v), cx),
                    direct::replace_faces(&b, &[(f, plane)], cx),
                    half_move(dx, cx),
                ] {
                    if dx <= -1. {
                        assert!(out.is_err());
                        continue;
                    }
                    let out = out.unwrap();
                    assert_eq!(out.body.faces().len(), 15);
                    assert!((valid(&out.body, cx) - 10253.409785283).abs() < 1e-7);
                    let wall = out.body.face(id(&out.body)).unwrap();
                    assert!(
                        wall.uses()
                            .any(|u| (u.start().point().z + 10.).abs() < 1e-8)
                    );
                }
            }
            // The same supports are tangent at x=-3, but at this
            // shorter depth the contact is outside the actual trims.
            let shallow = |x, cx: &mut Cx<'_>| {
                let tool = scx_make::cylinder(&frame(x, 0., 0.), mm(4.), mm(30.), cx).unwrap();
                boolean(&stock, &tool.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            };
            let blind = shallow(0., cx);
            let restored = direct::move_faces(
                &blind,
                &[id(&blind)],
                Motion::Translate(Vec3::X * (-7.)),
                cx,
            )
            .unwrap();
            assert!((valid(&restored.body, cx) - valid(&shallow(-7., cx), cx)).abs() < 1e-7);
            for gap in [-1e-3, -1e-7, 0., 1e-7, 1e-3] {
                let v = Vec3::X * (-7. + gap);
                let plane = b
                    .face(f)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(v))
                    .unwrap()
                    .0;
                for out in [
                    direct::move_faces(&b, &[f], Motion::Translate(v), cx),
                    direct::replace_faces(&b, &[(f, plane)], cx),
                    half_move(-7. + gap, cx),
                ] {
                    if gap.abs() < 1e-6 {
                        assert!(
                            matches!(
                                out,
                                Err(scx_offset::OffsetError::Unsupported(
                                    scx_offset::OffsetUnsupported::TopologyChanges { .. }
                                ))
                            ),
                            "gap {gap}"
                        );
                    } else {
                        let made = out.unwrap();
                        assert!(
                            (valid(&made.body, cx) - valid(&cut(-7. + gap, cx), cx)).abs() < 1e-7
                        );
                    }
                }
            }
        }
        for dx in [-5., -1.1, 0.2, 1.1, 5., 24.] {
            let want = cut(dx, cx);
            let v = Vec3::X * dx;
            let surface = b
                .face(f)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(v))
                .unwrap()
                .0;
            for out in [
                direct::move_faces(&b, &[f], Motion::Translate(v), cx).unwrap(),
                direct::replace_faces(&b, &[(f, surface)], cx).unwrap(),
            ] {
                no_tool(&out.changes);
                assert_eq!(out.body.faces().len(), want.faces().len());
                assert!(
                    (valid(&out.body, cx) - valid(&want, cx)).abs() < 1e-7,
                    "{partial} {dx}"
                );
            }
        }
        let moved = direct::move_faces(&b, &[f], Motion::Translate(Vec3::X * 0.2), cx)
            .unwrap()
            .body;
        let saved = scx_record::encode(&moved).unwrap();
        let loaded = scx_record::decode(&saved, &d, scx_record::Limits::default()).unwrap();
        let next = direct::move_faces(
            &loaded,
            &[id(&loaded)],
            Motion::Translate(Vec3::X * (-3.2)),
            cx,
        )
        .unwrap();
        assert!((valid(&next.body, cx) - valid(&cut(-3., cx), cx)).abs() < 1e-7);
    }
}

/// A second gesture starts on an open wall, after saving and loading.
/// The two planar sides only bound the upper section. A floor cut
/// into the lower stock must not be extended to its underside.
#[test]
fn an_open_bore_can_return_across_a_stepped_corner() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let foot = scx_make::cylinder(&frame(-9., -10., -17.), mm(10.), mm(20.), cx).unwrap();
    let stock = boolean(&cube(cx), &foot.body, BooleanOp::Union, cx)
        .unwrap()
        .body;
    let cut = |x, cx: &mut Cx<'_>| {
        let tool = scx_make::cylinder(&frame(x, x, -10.), mm(4.5), mm(40.), cx).unwrap();
        boolean(&stock, &tool.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let want = cut(0., cx);
    for x in [-6., -8.] {
        let saved = scx_record::encode(&cut(x, cx)).unwrap();
        let b = scx_record::decode(&saved, &d, scx_record::Limits::default()).unwrap();
        let f = b
            .faces()
            .find(|f| matches!(f.surface(),Surface::Cylinder(c) if c.radius().mm()<5.))
            .unwrap();
        let out = direct::move_faces(&b, &[f.id()], Motion::Translate(Vec3::new(-x, -x, 0.)), cx)
            .unwrap();
        no_tool(&out.changes);
        assert_eq!(out.body.faces().len(), want.faces().len());
        assert!((valid(&out.body, cx) - valid(&want, cx)).abs() < 1e-7);
    }
}

/// Once the mouth fits on the lower tread, both rims are complete.
/// Moving again must span the taller land while preserving the floor.
#[test]
fn a_blind_bore_can_leave_a_lower_tread_after_reload() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let foot = scx_make::cylinder(&frame(-9., -10., -17.), mm(10.), mm(20.), cx).unwrap();
    let stock = boolean(&cube(cx), &foot.body, BooleanOp::Union, cx)
        .unwrap()
        .body;
    let cut = |x, y, cx: &mut Cx<'_>| {
        let tool = scx_make::cylinder(&frame(x, y, -10.), mm(4.5), mm(40.), cx).unwrap();
        boolean(&stock, &tool.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let saved = scx_record::encode(&cut(-12.5, -14., cx)).unwrap();
    let b = scx_record::decode(&saved, &d, scx_record::Limits::default()).unwrap();
    let f = b
        .faces()
        .find(|f| matches!(f.surface(),Surface::Cylinder(c) if c.radius().mm()<5.))
        .unwrap();
    for (x, y, z) in [
        (-12.49, -14., 0.),
        (-11., -12., 0.),
        (-6., -6., 0.),
        (0., 0., 1.),
        (-16., -17., 0.),
        (-40., -40., 0.),
    ] {
        let v = Vec3::new(x + 12.5, y + 14., z);
        let target = f.surface().transformed(&Affine::translation(v)).unwrap().0;
        let want = cut(x, y, cx);
        for out in [
            direct::move_faces(&b, &[f.id()], Motion::Translate(v), cx).unwrap(),
            direct::replace_faces(&b, &[(f.id(), target)], cx).unwrap(),
        ] {
            no_tool(&out.changes);
            assert_eq!(out.body.faces().len(), want.faces().len());
            assert!(
                (valid(&out.body, cx) - valid(&want, cx)).abs() < 1e-7,
                "{x} {y}"
            );
            assert_eq!(out.changes.faces.kept(f.id()).is_empty(), x < -30.);
        }
    }
}

/// A positive offset grows a lower landing. Once it reaches the top
/// of the block, the two travel together, including any inner loops.
#[test]
fn growing_a_landing_carries_the_entire_joined_top() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for (x, y, round, hole) in [
        (9., 8., true, false),
        (-9., -10., true, true),
        (-12., 0., false, false),
    ] {
        let reference = |z: f64, cx: &mut Cx<'_>| {
            let block = scx_make::block(
                &frame(-10., -10., -10.),
                [mm(20.), mm(20.), mm(z.max(10.) + 10.)],
                cx,
            )
            .unwrap()
            .body;
            let post = if round {
                scx_make::cylinder(&frame(x, y, -17.), mm(10.), mm(z + 17.), cx)
                    .unwrap()
                    .body
            } else {
                scx_make::block(
                    &frame(x - 5., y - 6., -17.),
                    [mm(10.), mm(12.), mm(z + 17.)],
                    cx,
                )
                .unwrap()
                .body
            };
            let stock = boolean(&block, &post, BooleanOp::Union, cx).unwrap().body;
            if !hole {
                return stock;
            }
            let tool = scx_make::cylinder(&frame(x - 3., y - 4., -10.), mm(4.), mm(50.), cx)
                .unwrap()
                .body;
            boolean(&stock, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let b = reference(3., cx);
        let id=b.faces().find(|f|matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().z.abs()>0.99 && (p.frame().origin().z-3.).abs()<1e-8)).unwrap().id();
        let lid = top(&b);
        for z in [9.99, 10., 10.01, 12., 20.] {
            let want = reference(z, cx);
            let v = Vec3::Z * (z - 3.);
            let target = b
                .face(id)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(v))
                .unwrap()
                .0;
            for out in [
                direct::move_faces(&b, &[id], Motion::Offset(mm(z - 3.)), cx),
                direct::move_faces(&b, &[id], Motion::Translate(v), cx),
                direct::replace_faces(&b, &[(id, target)], cx),
            ] {
                let made = out.unwrap_or_else(|e| panic!("{x} {y} {z} {e:?}"));
                no_tool(&made.changes);
                assert_eq!(made.body.faces().len(), want.faces().len());
                assert!((valid(&made.body, cx) - valid(&want, cx)).abs() < 1e-7);
                let kept = made.changes.faces.kept(id);
                assert_eq!(kept.len(), 1);
                if z >= 10. {
                    assert_eq!(kept, made.changes.faces.kept(lid));
                }
            }
        }
    }
}

/// The upper face absorbs two treads, loses a post, then lands on
/// the floor of a blind bore as the rest of the block disappears.
#[test]
fn descending_past_a_bore_floor_keeps_the_surviving_cap() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mut stock = cube(cx);
    for (x, y, z, h) in [(-9., -10., -17., 20.), (9., 8., -3., 5.)] {
        let post = scx_make::cylinder(&frame(x, y, z), mm(10.), mm(h), cx).unwrap();
        stock = boolean(&stock, &post.body, BooleanOp::Union, cx)
            .unwrap()
            .body;
    }
    for (x, y) in [(-12.5, -14.), (-17., -17.)] {
        let tool = scx_make::cylinder(&frame(x, y, -10.), mm(4.5), mm(30.), cx).unwrap();
        let body = boolean(&stock, &tool.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let lid = top(&body);
        let at = |b: &Brep, id, dz, cx: &mut Cx<'_>| {
            direct::move_faces(b, &[id], Motion::Offset(mm(dz)), cx).unwrap()
        };
        let zero = at(&body, lid, -10., cx);
        let check = |b: &Brep, h: f64, cx: &mut Cx<'_>| {
            assert_eq!(b.faces().len(), 3);
            assert!((valid(b, cx) - 100. * std::f64::consts::PI * (17. + h)).abs() < 1e-7);
        };
        for h in [-10., -10.01, -11., -16.5] {
            let out = at(&body, lid, h - 10., cx);
            no_tool(&out.changes);
            check(&out.body, h, cx);
            let kept = out.changes.faces.kept(lid);
            assert_eq!(kept.len(), 1);
            let [survivor] = kept.as_slice() else {
                panic!()
            };
            assert!(
                matches!(out.body.face(*survivor).unwrap().surface(),Surface::Plane(p) if (p.frame().origin().z-h).abs()<1e-8)
            );
            let joined = zero.changes.faces.kept(lid);
            let [id] = joined.as_slice() else { panic!() };
            let again = at(&zero.body, *id, h, cx);
            check(&again.body, h, cx);
            assert_eq!(again.changes.faces.kept(*id).len(), 1);
        }
    }
}

fn stepped_rim(turn: scx_blend::TurnChoice, cx: &mut Cx<'_>) -> Brep {
    let b = cube(cx);
    let c = scx_make::block(&frame(2., 2., -10.), [mm(20.); 3], cx)
        .unwrap()
        .body;
    let base = scx_boolean::boolean(&b, &c, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let lid = top(&base);
    let edges = base
        .face(lid)
        .unwrap()
        .uses()
        .map(|u| u.edge().id())
        .collect();
    scx_blend::blend_with(
        &base,
        &[BlendAsk {
            edges,
            size: Size::Radius(mm(2.)),
            section: Section::Circle,
        }],
        &scx_blend::BlendOptions {
            turn,
            ..Default::default()
        },
        cx,
    )
    .unwrap()
    .done
    .body
}

// The two inward turns start with one rail each. A new horn face on
// either turn also blocks the next delete-and-rebuild operation.
#[test]
fn an_offset_keeps_the_inner_mitres_for_the_next_turn() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let rim = stepped_rim(scx_blend::TurnChoice::Mitre, cx);
    let check = |b: &Brep, cx: &mut Cx<'_>| {
        assert_eq!(b.faces().count(), 18);
        let rounds = b
            .faces()
            .filter_map(|f| match f.surface() {
                Surface::Cylinder(c) => Some(c.radius().mm()),
                _ => None,
            })
            .collect::<Vec<_>>();
        assert_eq!(rounds.len(), 8);
        assert!(rounds.iter().all(|r| (r - 2.).abs() < 1e-8));
        valid(b, cx)
    };
    let before = check(&rim, cx);
    for dz in [2., -3.] {
        let raised = direct::move_faces(&rim, &[top(&rim)], Motion::Offset(mm(dz)), cx).unwrap();
        assert!((check(&raised.body, cx) - before - 736. * dz).abs() < 1e-6);
        let ids = raised.changes.faces.kept(top(&rim));
        let [id] = ids.as_slice() else { panic!() };
        for dir in [Vec3::X, Vec3::Y, Vec3::X - Vec3::Y] {
            let rotate = |degrees: f64| Motion::Rotate {
                point: Point3::new(6., 6., 10. + dz),
                axis: dir.normalized().unwrap(),
                angle: degrees.to_radians(),
            };
            let next = direct::move_faces(&raised.body, &[*id], rotate(10.), cx).unwrap();
            check(&next.body, cx);
            let kept = next.changes.faces.kept(*id);
            let [lid] = kept.as_slice() else { panic!() };
            let back = direct::move_faces(&next.body, &[*lid], rotate(-10.), cx).unwrap();
            assert!((check(&back.body, cx) - before - 736. * dz).abs() < 1e-6);
        }
    }
}

#[test]
fn a_swept_reentrant_rim_can_be_edited_again() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let rim = stepped_rim(scx_blend::TurnChoice::Auto, cx);
    assert_eq!(rim.faces().count(), 20);
    let raised = direct::move_faces(&rim, &[top(&rim)], Motion::Offset(mm(2.)), cx).unwrap();
    assert_eq!(raised.body.faces().count(), 20);
    assert!((valid(&raised.body, cx) - valid(&rim, cx) - 1472.).abs() < 1e-6);
    let images = raised.changes.faces.kept(top(&rim));
    let [id] = images.as_slice() else { panic!() };
    let turn = Motion::Rotate {
        point: Point3::new(6., 6., 12.),
        axis: Vec3::Y.normalized().unwrap(),
        angle: 10_f64.to_radians(),
    };
    let next = direct::move_faces(&raised.body, &[*id], turn, cx).unwrap();
    // The inclined cap no longer meets the upright edges squarely.
    // Auto therefore uses the mitred junctions of the same inclined rim.
    let mitred = stepped_rim(scx_blend::TurnChoice::Mitre, cx);
    let offset = direct::move_faces(&mitred, &[top(&mitred)], Motion::Offset(mm(2.)), cx).unwrap();
    let ids = offset.changes.faces.kept(top(&mitred));
    let [lid] = ids.as_slice() else { panic!() };
    let expected = direct::move_faces(&offset.body, &[*lid], turn, cx).unwrap();
    assert_eq!(next.body.faces().count(), 18);
    assert!((valid(&next.body, cx) - valid(&expected.body, cx)).abs() < 1e-6);
}

// A tight upright (r < R < 2r) makes a stored revolution on the
// upper rim and an ordinary torus on the lower one. Build the reference
// with the desired sharp edge and height before rolling either rim.
fn rounded_steps(height: f64, omit: Option<(f64, f64)>, cx: &mut Cx<'_>) -> Brep {
    let block = |x, cx: &mut Cx<'_>| {
        scx_make::block(&frame(x, x, -10.), [mm(20.), mm(20.), mm(height)], cx)
            .unwrap()
            .body
    };
    let base = scx_boolean::boolean(
        &block(-10., cx),
        &block(2., cx),
        scx_boolean::BooleanOp::Union,
        cx,
    )
    .unwrap()
    .body;
    let ask = |edges, r| BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let upright = base
        .edges()
        .filter(|e| {
            let p = e.start().point();
            (p.z - e.end().point().z).abs() > 1.
                && !omit.is_some_and(|(x, y)| (p.x - x).abs() < 1e-6 && (p.y - y).abs() < 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    let walls = scx_blend::blend(&base, &[ask(upright, 3.5)], cx)
        .unwrap()
        .done
        .body;
    let rim = |z: f64| {
        walls
            .edges()
            .filter(|e| {
                (e.start().point().z - z).abs() < 1e-6 && (e.end().point().z - z).abs() < 1e-6
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    scx_blend::blend_with(
        &walls,
        &[ask(rim(height - 10.), 2.), ask(rim(-10.), 1.)],
        &scx_blend::BlendOptions {
            turn: scx_blend::TurnChoice::Mitre,
            ..Default::default()
        },
        cx,
    )
    .unwrap()
    .done
    .body
}

#[test]
fn a_mixed_rim_moves_and_keeps_its_corner_rounds() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded_steps(20., None, cx);
    assert!(
        b.faces()
            .any(|f| matches!(f.surface(), Surface::Procedural(_)))
    );
    let cap = top(&b);
    for dz in [-2., 3.] {
        let moved = direct::move_faces(&b, &[cap], Motion::Offset(mm(dz)), cx).unwrap();
        // The entire lower rim and cap stay in their original records.
        let delta = moved.body.changed_since(&b).unwrap();
        assert_eq!(delta.faces.len(), 33);
        for f in b.faces().filter(|f| f.bounding_box().unwrap().z_max() < 0.) {
            assert!(std::ptr::eq(
                f.record(),
                moved.body.face(f.id()).unwrap().record()
            ));
        }
        let bytes = scx_record::encode(&moved.body).unwrap();
        let saved = scx_record::decode(&bytes, &d, scx_record::Limits::default()).unwrap();
        let back =
            direct::move_faces(&saved, &[cap], Motion::Translate(Vec3::Z * -dz), cx).unwrap();
        assert_eq!(back.body.changed_since(&saved).unwrap().faces.len(), 33);
        assert!((valid(&back.body, cx) - valid(&b, cx)).abs() < 1e-6);
        let other = rounded_steps(20. + dz, None, cx);
        assert_eq!(moved.body.faces().len(), other.faces().len());
        assert!((valid(&moved.body, cx) - valid(&other, cx)).abs() < 1e-6);
        for f in b.faces() {
            assert_eq!(moved.changes.faces.kept(f.id()).len(), 1);
        }
    }
}

#[test]
fn healing_an_upright_restores_both_mitres_and_the_next_offset() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = rounded_steps(20., None, cx);
    for (x, y, corner) in [
        (-6.5, -6.5, (-10., -10.)),
        (-1.5, 13.5, (2., 10.)),
        (13.5, -1.5, (10., 2.)),
    ] {
        let wall = b
            .faces()
            .find(|f| {
                matches!(f.surface(),Surface::Cylinder(c) if c.frame().z().as_vec().z.abs()>0.99 &&
            (c.frame().origin().x-x).abs()<1e-6 && (c.frame().origin().y-y).abs()<1e-6)
            })
            .unwrap();
        let mut picks = vec![wall.id()];
        picks.extend(
            wall.uses()
                .flat_map(|u| u.edge().fins())
                .map(|n| n.face)
                .filter(|&id| {
                    matches!(
                        b.face(id).unwrap().surface(),
                        Surface::Torus(_) | Surface::Procedural(_)
                    )
                }),
        );
        assert_eq!(picks.len(), 3);
        picks.reverse();
        let raised = direct::move_faces(&b, &[top(&b)], Motion::Offset(mm(2.)), cx).unwrap();
        let after = direct::delete_faces(&raised.body, &picks, cx).unwrap();
        let taller = rounded_steps(22., Some(corner), cx);
        assert!((valid(&after.body, cx) - valid(&taller, cx)).abs() < 1e-6);
        let healed = direct::delete_faces(&b, &picks, cx).unwrap();
        let expected = rounded_steps(20., Some(corner), cx);
        assert_eq!(healed.body.faces().len(), 47);
        assert!((valid(&healed.body, cx) - valid(&expected, cx)).abs() < 1e-6);
        let lid = top(&healed.body);
        let moved = direct::move_faces(&healed.body, &[lid], Motion::Offset(mm(2.)), cx).unwrap();
        assert!(
            (valid(&moved.body, cx) - valid(&rounded_steps(22., Some(corner), cx), cx)).abs()
                < 1e-6
        );
    }
}

#[test]
fn a_rounded_cap_can_slide_along_through_bores() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = bore(&bore(&cube(cx), -5., cx), 5., cx);
    let cap = top(&b);
    let rim = BlendAsk {
        edges: b
            .face(cap)
            .unwrap()
            .uses()
            .filter(|u| {
                matches!(
                    u.edge().shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Line(_),
                        ..
                    }
                )
            })
            .map(|u| u.edge().id())
            .collect(),
        section: Section::Circle,
        size: Size::Radius(mm(1.)),
    };
    let rounded = scx_blend::blend(&b, &[rim], cx).unwrap().done.body;
    let cap = top(&rounded);
    let before = valid(&rounded, cx);
    let moved = direct::move_faces(&rounded, &[cap], Motion::Offset(mm(3.)), cx).unwrap();
    let area = 400. - 18. * std::f64::consts::PI;
    assert!((valid(&moved.body, cx) - before - 3. * area).abs() < 1e-6);
    assert!(moved.changes.faces.created.is_empty());
    assert_eq!(moved.changes.faces.kept(cap), vec![cap]);
    assert!(direct::move_faces(&rounded, &[cap], Motion::Offset(mm(-21.)), cx).is_err());
}

#[test]
fn a_taller_remote_boss_does_not_force_a_rim_rebuild() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mut base = scx_make::block(&frame(0., 0., 0.), [mm(60.), mm(25.), mm(5.)], cx)
        .unwrap()
        .body;
    for (x, h) in [(4., 16.), (34., 24.)] {
        let boss = scx_make::block(&frame(x, 5., 4.), [mm(12.), mm(12.), mm(h)], cx).unwrap();
        base = scx_boolean::boolean(&base, &boss.body, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
    }
    let edges = base
        .edges()
        .filter(|e| {
            (e.start().point().z - 20.).abs() < 1e-8 && (e.end().point().z - 20.).abs() < 1e-8
        })
        .map(scx_brep::Edge::id)
        .collect();
    let b = scx_blend::blend(
        &base,
        &[BlendAsk {
            edges,
            size: Size::Radius(mm(2.)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let cap = b.faces().find(|f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 20.).abs() < 1e-8 && p.frame().z().as_vec().z.abs() > 0.99999)).unwrap().id();
    let other = b.faces().find(|f| matches!(f.surface(), Surface::Plane(p) if (p.frame().origin().z - 28.).abs() < 1e-8 && p.frame().z().as_vec().z.abs() > 0.99999)).unwrap().id();
    let volume = valid(&b, cx);
    for dz in [-2., 3.] {
        let moved = direct::move_faces(&b, &[cap], Motion::Offset(mm(dz)), cx)
            .unwrap()
            .body;
        assert_eq!(moved.changed_since(&b).unwrap().faces.len(), 9);
        assert!((valid(&moved, cx) - volume - dz * 144.).abs() < 1e-6);
        for f in b
            .faces()
            .filter(|f| f.bounding_box().unwrap().x_min() > 30.)
        {
            assert!(std::ptr::eq(
                f.record(),
                moved.face(f.id()).unwrap().record()
            ));
        }
        for selection in [&[other][..], &[cap, other], &[other, cap]] {
            let both = direct::move_faces(&b, selection, Motion::Translate(Vec3::Z * dz), cx)
                .unwrap()
                .body;
            assert_eq!(
                both.changed_since(&b).unwrap().faces.len(),
                if selection.len() == 1 { 5 } else { 14 }
            );
            assert!((valid(&both, cx) - volume - dz * 144. * selection.len() as f64).abs() < 1e-6);
        }
    }
}

#[test]
fn a_vanishing_external_cut_removes_the_bore_from_the_history() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let stock = cube(cx);
    let zone = d.resolution().zone().mm();
    for x in [6., 8., 11., 12.9] {
        let b = bore(&stock, x, cx).compact().0;
        let f = wall(&b);
        for overlap in [-1e-7, 0., 1e-7, zone, zone * 1.1] {
            let v = Vec3::X * (13. - x - overlap);
            let surface = b
                .face(f)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(v))
                .unwrap()
                .0;
            for out in [
                direct::move_faces(&b, &[f], Motion::Translate(v), cx),
                direct::replace_faces(&b, &[(f, surface)], cx),
            ] {
                let out = out.unwrap_or_else(|e| panic!("{x} {overlap} {e:?}"));
                let vol = valid(&out.body, cx);
                no_tool(&out.changes);
                if overlap <= zone {
                    assert!(out.changes.faces.kept(f).is_empty());
                    assert!(out.changes.faces.removed.contains(&f));
                    assert_eq!(out.body.faces().len(), 6);
                    assert!((vol - 8000.).abs() < 1e-7);
                } else {
                    assert!(!out.changes.faces.kept(f).is_empty());
                    assert!(vol < 8000.);
                }
            }
        }
    }
}

/// The lower circular trim runs most of the way around the cylinder.
/// After a small inward move its other intersection is on the old trim,
/// but the continuation of the bevel is just beyond the trim's end.
#[test]
fn the_two_ends_of_a_ruling_extend_the_same_branch() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = scx_make::block(
        &frame(-11.5, -11.375, -9.25),
        [mm(23.), mm(22.75), mm(18.5)],
        cx,
    )
    .unwrap()
    .body;
    let post = scx_make::cylinder(&frame(-11., 3., -1.5), mm(7.), mm(13.), cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&b, &post, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x + 11.5).abs() < 1e-8 && p.y > 9.9 && p.y < 10.
            })
        })
        .unwrap();
    let cut = scx_blend::blend(
        &stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let bevel = |b: &Brep| {
        b.faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let n = p.frame().z().as_vec();
                n.x.abs() > 0.1 && n.y.abs() > 0.1
            })
            .unwrap()
            .id()
    };
    let id = bevel(&cut);
    let before = valid(&cut, cx);
    let blank = valid(&stock, cx);
    for by in [-0.1, -0.5] {
        let out = direct::move_faces(&cut, &[id], Motion::Offset(mm(by)), cx).unwrap();
        let v = valid(&out.body, cx);
        assert!(blank < v && v < before);
        let wall = out.body.face(bevel(&out.body)).unwrap();
        let rail = wall
            .uses()
            .find(|u| {
                u.edge().fins().any(|fin| {
                    matches!(
                        out.body.face(fin.face).unwrap().surface(),
                        Surface::Cylinder(_)
                    )
                })
            })
            .unwrap();
        let a = rail.start().point();
        let b = rail.end().point();
        assert!((a.x - b.x).abs() < 1e-8 && (a.y - b.y).abs() < 1e-8);
        assert!((a.z - b.z).abs() > 10. && a.y > 9.8 && a.x < -11.5);
        let back =
            direct::move_faces(&out.body, &[wall.id()], Motion::Offset(mm(-by)), cx).unwrap();
        assert!((valid(&back.body, cx) - before).abs() < 1e-7);
        let restored = back.body.face(bevel(&back.body)).unwrap();
        let original = cut.face(id).unwrap();
        assert_eq!(restored.uses().count(), original.uses().count());
        for u in original.uses() {
            let at = u.start().point();
            assert!(
                restored
                    .uses()
                    .any(|v| (v.start().point() - at).length() < 1e-7)
            );
        }
    }
}

/// The bevel runs off the flat side of a step and continues on its
/// perpendicular return. Both rails must retrace the same path.
#[test]
fn a_bevel_passes_the_end_of_a_flat_wall_on_a_round_post() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let (cut, id) = post::bevelled(cx);

    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
    let hit = 0.2571546823684345;
    for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
        let mut draft = cut.edit();
        draft.transform(&map, &d).unwrap();
        let solid = draft.finish(&d).unwrap().0;
        let before = valid(&solid, cx);
        let Surface::Plane(pl) = solid.face(id).unwrap().surface() else {
            panic!()
        };
        let n = map.apply_vec(Vec3::new(-0.7560295290462419, 0.654537509398902, 0.));
        // A shorter step does search for a strip but never reaches
        // the stationary corner. The local retrim inherits that cost.
        let small = Motion::Offset(mm(hit / 2.));
        let plan = direct::prepare(&solid, &[id], cx).unwrap();
        for prepared in [false, true] {
            let start = cx.scratch.charged();
            let out = if prepared {
                plan.apply(small, cx)
            } else {
                direct::move_faces(&solid, &[id], small, cx)
            }
            .unwrap();
            assert_eq!(out.report.work, cx.scratch.charged() - start);
            let volume = valid(&out.body, cx);
            assert!(volume > before && volume < 10788.987927373824);
        }
        for (by, want) in [
            (hit, 10788.987927373824),
            (0.5, 10794.901414851553),
            (1. / 2f64.sqrt(), 10800.399156445415),
            (0.9, 10806.025451145437),
        ] {
            let spent = cx.scratch.charged();
            let out = direct::move_faces(&solid, &[id], Motion::Offset(mm(by)), cx).unwrap();
            assert_eq!(out.report.work, cx.scratch.charged() - spent);
            assert!((valid(&out.body, cx) - want).abs() < 1e-6);
            no_tool(&out.changes);
            let kept = out.changes.faces.kept(id);
            let &[new] = kept.as_slice() else { panic!() };
            let face = out.body.face(new).unwrap();
            assert_eq!(face.uses().count(), 4);
            for u in face.uses() {
                assert!(((u.start().point() - pl.frame().origin()).dot(n) - by).abs() < 1e-7);
            }
            if by == 0.5 {
                let mut low = PlainCx::with_budget(1);
                assert!(matches!(
                    direct::move_faces(&solid, &[id], Motion::Offset(mm(by)), &mut low.cx(&d)),
                    Err(scx_offset::OffsetError::Exhausted)
                ));
                assert!(low.charged() > 0);
                for (body, old, height, volume) in
                    [(&solid, id, by, want), (&out.body, new, 0., before)]
                {
                    for sign in [1., -1.] {
                        let f = pl.frame();
                        let turned = Frame::new(
                            f.origin() + n * height + f.x().as_vec() * 2.,
                            f.z().as_vec() * sign,
                            f.y().as_vec(),
                        )
                        .unwrap();
                        let target = Surface::Plane(scx_surface::Plane::new(turned));
                        let moved =
                            direct::replace_faces(body, &[(old, target.clone())], cx).unwrap();
                        let kept = moved.changes.faces.kept(old);
                        assert_eq!(kept.len(), 1);
                        assert_eq!(moved.body.face(kept[0]).unwrap().surface(), &target);
                        no_tool(&moved.changes);
                        assert!((valid(&moved.body, cx) - volume).abs() < 1e-6);
                    }
                }
            }
            let back =
                direct::move_faces(&out.body, &[new], Motion::Translate(n * -by), cx).unwrap();
            assert!((valid(&back.body, cx) - before).abs() < 1e-6);
            no_tool(&back.changes);
            assert_eq!(back.body.faces().len(), solid.faces().len());
            for v in back.body.vertices() {
                if !solid
                    .vertices()
                    .any(|w| (w.point() - v.point()).length() < 1e-7)
                {
                    assert_eq!(v.edges().count(), 2);
                    assert!(v.edges().all(|e| matches!(
                        e.shape(),
                        scx_brep::EdgeShape::Curve {
                            curve: scx_curve::Curve::Circle(_),
                            ..
                        }
                    )));
                }
            }
            for v in solid.vertices() {
                assert!(
                    back.body
                        .vertices()
                        .any(|w| (w.point() - v.point()).length() < 1e-7)
                );
            }
        }
    }

    // Commit at the event and repeatedly pick the surviving bevel.
    // The return crosses the split of a circular edge left at the old foot.
    for steps in [
        [hit, 0.5, 0.9, 0.4, 0.2, 0.],
        [0.9, 0.5, hit, 0.25, 0.1, 0.],
    ] {
        let mut body = cut.clone();
        let mut picked = id;
        let mut old = 0.;
        for by in steps {
            let out =
                direct::move_faces(&body, &[picked], Motion::Offset(mm(by - old)), cx).unwrap();
            valid(&out.body, cx);
            let kept = out.changes.faces.kept(picked);
            assert_eq!(kept.len(), 1);
            picked = kept[0];
            body = out.body;
            old = by;
        }
        assert!((valid(&body, cx) - valid(&cut, cx)).abs() < 1e-6);
    }
}

fn recess_block(cx: &mut Cx<'_>) -> Brep {
    scx_make::block(
        &frame(-10.5, -11.75, -10.),
        [mm(21.), mm(23.5), mm(20.)],
        cx,
    )
    .unwrap()
    .body
}

fn bevel_id(body: &Brep) -> FaceId {
    body.faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = p.frame().z().as_vec();
            n.x.abs() > 0.1 && n.y.abs() > 0.1
        })
        .unwrap()
        .id()
}

fn bevel(stock: &Brep, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let edge = stock
        .edges()
        .find(|e| {
            [e.start(), e.end()].iter().all(|v| {
                let p = v.point();
                (p.x - 10.5).abs() < 1e-8 && (p.y - 11.75).abs() < 1e-8
            })
        })
        .unwrap();
    let body = scx_blend::blend(
        stock,
        &[BlendAsk {
            edges: vec![edge.id()],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
    .compact()
    .0;
    let id = bevel_id(&body);
    (body, id)
}

/// The arc of a cut-out can cross the advancing rail between its endpoints.
/// Compare against cutting the recess after advancing the bevel instead.
#[test]
fn an_inward_bevel_opens_round_recesses_on_its_neighbours() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let b = recess_block(cx);
    let (plain, lid) = bevel(&b, cx);
    for (tool, delta, pieces) in [
        (
            scx_make::sphere(&frame(6., 5., 8.), mm(7.), cx)
                .unwrap()
                .body,
            -0.5,
            1,
        ),
        (
            scx_make::cylinder(&frame(7.5, 8.75, -15.), mm(2.8), mm(30.), cx)
                .unwrap()
                .body,
            -1.,
            2,
        ),
    ] {
        let subtract = |body: &Brep, cx: &mut Cx<'_>| {
            scx_boolean::boolean(body, &tool, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let (stock, id) = bevel(&subtract(&b, cx), cx);
        let motion = Motion::Offset(mm(delta));
        let advanced = direct::move_faces(&plain, &[lid], motion, cx).unwrap().body;
        let expected = valid(&subtract(&advanced, cx), cx);
        // Offset again after accepting the cut. The spherical rim
        // changes ends, leaves the bevel, then meets it again.
        if pieces == 1 {
            let into = direct::move_faces(&stock, &[id], motion, cx).unwrap();
            let next = into.changes.faces.kept(id)[0];
            let Surface::Plane(old) = stock.face(id).unwrap().surface() else {
                panic!()
            };
            let f = old.frame();
            for sign in [1., -1.] {
                let turned = Frame::new(
                    f.origin() + f.x().as_vec() * 2.,
                    f.z().as_vec() * sign,
                    f.y().as_vec(),
                )
                .unwrap();
                let target = Surface::Plane(scx_surface::Plane::new(turned));
                let before = cx.scratch.charged();
                let out = direct::replace_faces(&into.body, &[(next, target.clone())], cx).unwrap();
                let spent = cx.scratch.charged() - before;
                assert!(out.report.work > 0 && out.report.work <= spent);
                no_tool(&out.changes);
                let kept = out.changes.faces.kept(next);
                assert_eq!(kept.len(), 1);
                assert_eq!(out.body.face(kept[0]).unwrap().surface(), &target);
                assert!((valid(&out.body, cx) - valid(&stock, cx)).abs() < 1e-6);
                let mut low = PlainCx::with_budget(1);
                assert!(
                    direct::replace_faces(&into.body, &[(next, target)], &mut low.cx(&d)).is_err()
                );
            }
            let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
            let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
            for map in [Affine::translation(Vec3::ZERO), turn, mirror] {
                let mut draft = stock.edit();
                draft.transform(&map, &d).unwrap();
                let mut body = draft.finish(&d).unwrap().0;
                let mut pick = id;
                let mut prev = 0.;
                for x in [-0.5, -0.65, -0.5, 0., -0.95, 0.9] {
                    let out = direct::move_faces(&body, &[pick], Motion::Offset(mm(x - prev)), cx)
                        .unwrap();
                    let reference = if x > 0. {
                        subtract(&b, cx)
                    } else if x == 0. {
                        stock.clone()
                    } else {
                        let advanced =
                            direct::move_faces(&plain, &[lid], Motion::Offset(mm(x)), cx).unwrap();
                        subtract(&advanced.body, cx)
                    };
                    assert!((valid(&out.body, cx) - valid(&reference, cx)).abs() < 1e-6);
                    no_tool(&out.changes);
                    let kept = out.changes.faces.kept(pick);
                    if x > 0. {
                        assert!(kept.is_empty());
                    } else {
                        assert_eq!(kept.len(), 1);
                        pick = kept[0];
                        let normal = map.apply_vec(Vec3::new(1., 1., 0.));
                        for u in out.body.face(pick).unwrap().uses() {
                            assert!(
                                ((u.start().point() - Point3::ORIGIN).dot(normal)
                                    - 21.25
                                    - x * 2f64.sqrt())
                                .abs()
                                    < 1e-7
                            );
                        }
                    }
                    body = out.body;
                    prev = x;
                }
            }
        }
        let v = Vec3::new(1., 1., 0.) * (delta / 2f64.sqrt());
        let target = stock
            .face(id)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(v))
            .unwrap()
            .0;
        // A reversed replacement frame changes which side of the
        // section is stock. The sectioner may recenter its chart.
        let Surface::Plane(t) = &target else { panic!() };
        let frame = t.frame();
        let flipped = Surface::Plane(scx_surface::Plane::new(
            Frame::new(frame.origin(), -frame.z().as_vec(), frame.x().as_vec()).unwrap(),
        ));
        let result = direct::replace_faces(&stock, &[(id, flipped.clone())], cx).unwrap();
        assert!((valid(&result.body, cx) - expected).abs() < 1e-6);
        let kept = result.changes.faces.kept(id);
        assert_eq!(kept.len(), pieces);
        for k in kept {
            let Surface::Plane(actual) = result.body.face(k).unwrap().surface() else {
                panic!()
            };
            assert!(actual.frame().z().as_vec().dot(frame.z().as_vec()) < -0.999999);
            assert!(actual.frame().x().as_vec().dot(frame.x().as_vec()) > 0.999999);
            assert!(
                (actual.frame().origin() - frame.origin())
                    .dot(frame.z().as_vec())
                    .abs()
                    < 1e-7
            );
        }
        // The same plane across a model split is a separate pick.
        let divider = Surface::Plane(scx_surface::Plane::new(Frame::WORLD));
        let split =
            scx_boolean::split_faces(&stock, &[id], &[scx_boolean::Tool::Surface(&divider)], cx)
                .unwrap();
        let parts = split.changes.faces.kept(id);
        assert_eq!(parts.len(), 2);
        for &patch in &parts {
            if let Ok(changed) = direct::move_faces(&split.body, &[patch], motion, cx) {
                let other = parts.iter().copied().find(|&f| f != patch).unwrap();
                assert!(!changed.changes.faces.kept(other).is_empty());
                assert!(valid(&changed.body, cx) > expected + 1e-5);
            }
        }
        for got in [
            direct::move_faces(&stock, &[id], motion, cx),
            direct::move_faces(&stock, &[id], Motion::Translate(v), cx),
            direct::replace_faces(&stock, &[(id, target)], cx),
        ] {
            let got = got.unwrap();
            no_tool(&got.changes);
            let kept = got.changes.faces.kept(id);
            assert_eq!(kept.len(), pieces);
            for k in kept {
                let face = got.body.face(k).unwrap();
                for u in face.uses() {
                    let p = u.start().point();
                    assert!((p.x + p.y - 21.25 - delta * 2f64.sqrt()).abs() < 1e-7);
                }
            }
            assert!((valid(&got.body, cx) - expected).abs() < 1e-6);
        }
    }
}

/// A return can remove the seam of the spherical wall. Its two
/// poles then survive as separate point loops on the same face.
#[test]
fn the_return_preserves_the_volume_of_the_spherical_recess() {
    use scx_brep::op::{NoTrace, Settings};
    use scx_num::cert::Proofs;
    use std::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

    let doc = Document::default();
    let stop = Stop::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let b = recess_block(cx);
        let (plain, lid) = bevel(&b, cx);
        let ball = scx_make::sphere(&frame(4., 9.5, -2.), mm(5.), cx)
            .unwrap()
            .body;
        let cut = |a: &Brep, cx: &mut Cx<'_>| {
            scx_boolean::boolean(a, &ball, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let stock = cut(&plain, cx);
        let id = bevel_id(&stock);
        let into = direct::move_faces(&stock, &[id], Motion::Offset(mm(-2.)), cx).unwrap();
        let next = into.changes.faces.kept(id)[0];
        let contact = 2. + FRAC_1_SQRT_2;
        for by in [0.05, 1.2, 1.6, 1.8, 2.2, 2.7, contact, 2.9] {
            let reference = if by >= contact {
                cut(&b, cx)
            } else {
                let plain_step =
                    direct::move_faces(&plain, &[lid], Motion::Offset(mm(by - 2.)), cx).unwrap();
                cut(&plain_step.body, cx)
            };
            let back = direct::move_faces(&into.body, &[next], Motion::Offset(mm(by)), cx).unwrap();
            let got = valid(&back.body, cx);
            let want = valid(&reference, cx);
            assert!((got - want).abs() < 1e-6, "{by}: {got} vs {want}");
            for y in [9.5, 13.] {
                let point = Point3::new(4., y, -2.);
                let class =
                    scx_bodyq::classify_point(&back.body, point, &mut Budget::unlimited(), &stop)
                        .unwrap();
                assert_eq!(
                    class,
                    scx_bodyq::PointClass::In(scx_brep::RegionId::OUTSIDE)
                );
            }
            if by == 1.8 {
                // Only the y side clips the ball, leaving an exterior cap of height 2.75.
                let exact =
                    9870. - 10. * scx_num::fmath::powi(1. + 0.2 * SQRT_2, 2) - 4. * PI * 125. / 3.
                        + PI * 2.75 * 2.75 * (5. - 2.75 / 3.);
                assert!((got - exact).abs() < 1e-6);
                let bound =
                    scx_mass::enclose_volume(&back.body, 1e-3, &mut Budget::unlimited(), &stop)
                        .unwrap();
                assert!(bound.holds(exact) && bound.width() <= 1e-3, "{bound:?}");
            }
        }
    }
}

mod vanish;

/// With the same sphere and two cutting planes, the moving opening
/// can leave the edge of the block, pass a chart pole, then close.
/// At each position compare with cutting the new stock from scratch.
#[test]
fn a_spherical_notch_becomes_a_window_then_closes_and_returns() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for (gap, step) in [
        (0.12, 0.06),
        (0.3, 0.15),
        // The notch is still open on either side of a pole crossing.
        (0.7, 0.09),
        (0.7, 0.25),
        (0.7, 0.45),
        (1.2, 0.95),
    ] {
        let (sin, cos) = scx_num::fmath::sin_cos(1.1);
        let axes = Frame::new(
            Point3::new(-8., 5. + gap, 8.),
            Vec3::new(0., -sin, cos),
            Vec3::X,
        )
        .unwrap();
        let ball = scx_make::sphere(&axes, mm(5.), cx).unwrap().body;
        let fresh = |at, cx: &mut Cx<'_>| {
            let block = scx_make::block(
                &frame(-20., -10., -10.),
                [mm(40.), mm(20. + at), mm(20.)],
                cx,
            )
            .unwrap()
            .body;
            scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let mut input = fresh(0., cx);
        let mut previous = 0.;
        for at in [step, gap + 0.2, 0.] {
            let pick = side_at(&input, Vec3::Y);
            let result =
                direct::move_faces(&input, &[pick], Motion::Offset(mm(at - previous)), cx).unwrap();
            let out = result.body;
            let expect = fresh(at, cx);
            assert!(
                (valid(&out, cx) - valid(&expect, cx)).abs() < 1e-6,
                "{gap} {at}"
            );
            let moved = side_at(&out, Vec3::Y);
            assert_eq!(
                out.face(moved).unwrap().loops().len(),
                expect
                    .face(side_at(&expect, Vec3::Y))
                    .unwrap()
                    .loops()
                    .len()
            );
            assert!(result.changes.faces.kept(pick).contains(&moved));
            let text = scx_record::write_text(&out).unwrap();
            input = scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
            previous = at;
        }
    }
}
