// Written for solidcorex. Apache-2.0.
//! Direct edits through topology events. All samples start on the same input.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Brep, Changes, Document, EdgeId, Entity, FaceId, Origin,
    op::{Cx, Done, Ended, Mm, PlainCx, Scratch, Warning, WarningKind},
};
use scx_local::{Deleted, Motion, Moved};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    math::Affine,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_offset::direct;
use scx_surface::{Surface, blend::Section};

mod apex;
mod arc;
mod band_end;
mod bar;
mod blend_end;
mod carry;
mod end_round;
mod far_wall;
mod flats;
mod lip;
mod meet;
mod mixed;
mod nested;
mod net_ball;
mod net_end;
mod notch;
mod overhung;
mod parted;
mod parting;
mod post;
mod radial;
mod reclip;
mod reopened;
mod resize;
mod ridge_arc;
mod rim;
mod rim_net;
mod ringed;
mod round;
mod steep;
mod stops;
mod taper;
mod termination;
mod unread_round;
mod web;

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
    let (faces, edges, vertices) = (&changes.faces, &changes.edges, &changes.vertices);
    let mut taken = (faces.merged.iter().flat_map(|m| &m.taken))
        .chain(edges.merged.iter().flat_map(|m| &m.taken))
        .chain(vertices.merged.iter().flat_map(|m| &m.taken));
    assert!(
        !taken.any(|o| matches!(o, Origin::Operand(..))),
        "{:?} {:?} {:?}",
        faces.merged,
        edges.merged,
        vertices.merged
    );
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
fn a_discarded_cone_apex_does_not_block_removing_two_rounds() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plane = |b: &Brep, n: Vec3| {
        b.faces()
            .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().dot(n)>0.99))
            .unwrap()
            .id()
    };
    let b = scx_make::block(
        &frame(-10., -11.25, -10.25),
        [mm(20.), mm(22.5), mm(20.5)],
        cx,
    )
    .unwrap()
    .body;
    let picks = b
        .edges()
        .filter(|e| {
            let on = |n| e.fins().any(|f| f.face == plane(&b, n));
            on(-Vec3::Z) && (on(-Vec3::X) || on(-Vec3::Y))
        })
        .map(scx_brep::Edge::id)
        .collect();
    let r = scx_blend::blend(
        &b,
        &[BlendAsk {
            edges: picks,
            size: Size::Radius(mm(0.3)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let arc = r
        .edges()
        .find(|e| {
            e.fins().any(|f| f.face == plane(&r, Vec3::Y))
                && e.fins()
                    .any(|f| matches!(r.face(f.face).unwrap().surface(), Surface::Cylinder(_)))
        })
        .unwrap()
        .id();
    let c = scx_blend::blend(
        &r,
        &[BlendAsk {
            edges: vec![arc],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.15))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let rounds = c
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect::<Vec<_>>();

    let before = valid(&c, cx);
    assert_eq!(rounds.len(), 2);
    for angle in [0., 0.41] {
        let mut draft = c.edit();
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), angle).unwrap();
        draft.transform(&turn, &d).unwrap();
        let placed = draft.finish(&d).unwrap().0;
        let done = scx_local::delete_faces(&placed, &rounds, cx).unwrap();
        let volume = valid(&done.body, cx);
        // Only the conical chamfer remains. Its depth in the corner square
        // [0,r]^2 is max(hypot(x,z) - h, 0), measured from the cone axis.
        let (r, h) = (0.3_f64, 0.15_f64);
        let integral = r * r * r * (2_f64.sqrt() + scx_num::fmath::ln(1. + 2_f64.sqrt())) / 3.;
        let removed = integral - r * r * h + std::f64::consts::PI * h * h * h / 12.;
        assert!(volume > before);
        assert!((volume - (20. * 22.5 * 20.5 - removed)).abs() < 1e-7);
        assert_eq!(
            done.body
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_)))
                .count(),
            1
        );
        for &id in &rounds {
            assert!(done.changes.faces.kept(id).is_empty());
        }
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
fn replacing_a_trimmed_support_keeps_the_round_and_both_rails() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let build = |height: f64, cx: &mut Cx<'_>| {
        let stock = scx_make::block(&frame(-10., -10., -10.), [mm(20.), mm(20.), mm(height)], cx)
            .unwrap()
            .body;
        let side = stock
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().x > 0.99))
            .unwrap()
            .id();
        let tilt = Motion::Rotate {
            point: Point3::new(0., 0., 0.),
            axis: Vec3::Y.normalized().unwrap(),
            angle: 0.01,
        };
        let mut b = direct::move_faces(&stock, &[side], tilt, cx).unwrap().body;
        for (normal, size, section) in [
            (Vec3::Z, Size::Radius(mm(0.25)), Section::Circle),
            (
                -Vec3::Y,
                Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.15))),
                Section::Chord,
            ),
        ] {
            let e = b.edges().find(|e| {
                let on = |n: Vec3| e.fins().any(|f| matches!(b.face(f.face).unwrap().surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n) > 0.99));
                on(Vec3::X) && on(normal)
            }).unwrap().id();
            b = scx_blend::blend(
                &b,
                &[BlendAsk {
                    edges: vec![e],
                    size,
                    section,
                }],
                cx,
            )
            .unwrap()
            .done
            .body;
        }
        b
    };
    let b = build(20., cx);
    let round = wall(&b);
    let lid = top(&b);
    // The small chamfer clips just one end of the round. Moving
    // the lid rebuilds the inclined support as well as the round.
    for d in [-0.5, 0.5] {
        let edit = direct::move_faces(&b, &[lid], Motion::Translate(Vec3::Z * d), cx).unwrap();
        let reference = build(20. + d, cx);
        assert!((valid(&edit.body, cx) - valid(&reference, cx)).abs() < 1e-6);
        assert_eq!(edit.changes.faces.kept(round), vec![wall(&edit.body)]);
        let mut rails = Vec::new();
        for u in b.face(round).unwrap().uses() {
            let e = u.edge();
            if matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Line(_),
                    ..
                }
            ) {
                let ids = edit.changes.edges.kept(e.id());
                assert_eq!(ids.len(), 1);
                let support = e.fins().find(|n| n.face != round).unwrap().face;
                let peers = edit.changes.faces.kept(support);
                let rail = edit.body.edge(ids[0]).unwrap();
                assert!(rail.fins().any(|n| n.face == wall(&edit.body)));
                assert!(rail.fins().any(|n| peers.contains(&n.face)));
                rails.push(ids[0]);
            }
        }
        assert_eq!(rails.len(), 2);
        assert_ne!(rails[0], rails[1]);
    }
}

#[test]
fn two_chamfers_on_an_inclined_wall_keep_their_own_supports_in_either_order() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = cube(cx);
    let side = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().x > 0.99))
        .unwrap()
        .id();
    let tilt = Motion::Rotate {
        point: Point3::new(0., 0., 0.),
        axis: Vec3::Y.normalized().unwrap(),
        angle: 0.03,
    };
    let stock = direct::move_faces(&b, &[side], tilt, cx).unwrap().body;
    let edges = [Vec3::Z, -Vec3::Y].map(|n| {
        stock.face(side).unwrap().uses().map(scx_brep::Use::edge).find(|e| e.fins().any(|fin| matches!(stock.face(fin.face).unwrap().surface(),Surface::Plane(p) if p.frame().z().as_vec().dot(n) > 0.99))).unwrap().id()
    });
    let mut volumes = Vec::new();
    for pair in [edges, [edges[1], edges[0]]] {
        let made = scx_blend::blend(
            &stock,
            &[BlendAsk {
                edges: pair.to_vec(),
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.2))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap();
        let bevels: Vec<_> = made.made.iter().map(scx_blend::MadeFace::face).collect();
        assert_eq!(bevels.len(), 2);
        let b = &made.done.body;
        let plan = direct::prepare_with_chamfers(b, &[side], &bevels, cx).unwrap();
        let moved = plan.apply(Motion::Offset(mm(0.5)), cx).unwrap();
        volumes.push(valid(&moved.body, cx));
        let kept = bevels
            .iter()
            .map(|&f| moved.changes.faces.kept(f))
            .collect::<Vec<_>>();
        assert_eq!(kept[0].len(), 1);
        assert_eq!(kept[1].len(), 1);
        assert_ne!(kept[0], kept[1]);
        for (old, ids) in bevels.iter().zip(kept) {
            let normal = |body: &Brep, id| match body.face(id).unwrap().surface() {
                Surface::Plane(p) => p.frame().z().as_vec(),
                _ => panic!("expected a planar chamfer"),
            };
            assert!((normal(b, *old) - normal(&moved.body, ids[0])).length() < 1e-8);
        }
    }
    assert!((volumes[0] - volumes[1]).abs() < 1e-7);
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
fn an_overhanging_post_can_move_back_across_the_rim() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    for seam in [Vec3::X, Vec3::Y, -Vec3::X] {
        let cone = scx_make::cone(&frame(0., 0., 3.), [mm(2.3), mm(0.)], mm(4.), cx)
            .unwrap()
            .body;
        let post = |x, cx: &mut Cx<'_>| {
            let at = Frame::new(Point3::new(x, 0., 0.), Vec3::Z, seam).unwrap();
            let stem = scx_make::cylinder(&at, mm(2.5), mm(3.), cx).unwrap().body;
            scx_boolean::boolean(&stem, &cone, scx_boolean::BooleanOp::Union, cx)
                .unwrap()
                .body
        };
        // At x = 0.3 both the cone and the cylinder expose part of
        // their base. At x = 0 and x = 0.19 only the cylinder does.
        let b = post(0.3, cx).compact().0;
        let side = wall(&b);
        for x in [0., 0.19, 0.2, 0.21, 0.41] {
            let moved = direct::move_faces(&b, &[side], Motion::Translate(Vec3::X * (x - 0.3)), cx)
                .unwrap();
            no_tool(&moved.changes);
            let want = post(x, cx);
            let new = wall(&moved.body);
            assert_eq!(moved.changes.faces.kept(side), [new]);
            let Surface::Cylinder(c) = moved.body.face(new).unwrap().surface() else {
                panic!()
            };
            assert!((c.frame().origin().x - x).abs() < 1e-8);
            assert_eq!(moved.body.faces().len(), want.faces().len());
            assert!((valid(&moved.body, cx) - valid(&want, cx)).abs() < 1e-7);
            assert!((area(&moved.body) - area(&want)).abs() < 1e-7);
            // At internal tangency the two rims meet in one point.
            // Re-select the wall on that body and expose the ledge again.
            if x == 0.2 {
                let contact = moved.body.compact().0;
                let back = direct::move_faces(
                    &contact,
                    &[wall(&contact)],
                    Motion::Translate(Vec3::X * 0.1),
                    cx,
                )
                .unwrap();
                no_tool(&back.changes);
                assert_eq!(back.body.faces().len(), b.faces().len());
                assert!((valid(&back.body, cx) - valid(&b, cx)).abs() < 1e-7);
                assert!((area(&back.body) - area(&b)).abs() < 1e-7);
            }
        }
    }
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
        if x < 13. {
            let b = moved.body.compact().0;
            let back =
                direct::move_faces(&b, &[wall(&b)], Motion::Translate(-Vec3::X * x), cx).unwrap();
            no_tool(&back.changes);
            assert_eq!(back.body.faces().len(), blank.faces().len());
            assert!((valid(&back.body, cx) - valid(&blank, cx)).abs() < 1e-7);
            assert!((area(&back.body) - area(&blank)).abs() < 1e-7);
        }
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

/// The same cut moved half a millimetre off the side it is open in, which closes that window, with
/// a cube of 0.4 buried near: under the ball it stays as it was. In the box about the two
/// balls, though in neither ball, it is possible interference.
#[test]
fn a_moved_spherical_cut_leaves_a_void_clear_of_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for (z, clear) in [(-0.7, true), (1.5, false)] {
        let with_void = |y: f64, cx: &mut Cx<'_>| {
            let cube = scx_make::block(&frame(-0.7, -2., z), [mm(0.4); 3], cx)
                .unwrap()
                .body;
            let stock = window_stock(cx, y);
            scx_boolean::boolean(&stock, &cube, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
        };
        let b = with_void(5., cx);
        let sphere = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        let made = direct::move_faces(&b, &[sphere], Motion::Translate(Vec3::Y * -0.5), cx);
        if clear {
            let want = with_void(4.5, cx);
            let made = made.unwrap().body;
            assert!((valid(&made, cx) - valid(&want, cx)).abs() < 1e-6);
            assert_eq!(skins(&made), 2);
        } else {
            assert_eq!(may_pass(made)[0], sphere);
        }
    }
}

/// A block's top and the ball of a round recess in it move together, off a side wall the ball had
/// opened under the top: the window closes. The ball is 1.5 under the top before and after. In the
/// second move its lip runs out over another wall. A void clear of the two balls and of the space
/// between the two tops stays; one the ball or the top may take whole is refused by place.
#[test]
fn a_top_and_its_recess_moved_off_a_wall_close_the_window_there() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let part = |by: Vec3, y: f64, void: Option<(Point3, f64)>, cx: &mut Cx<'_>| {
        let mut b = scx_make::block(
            &frame(-10.5, -12., -9.5),
            [mm(21.), mm(24.), mm(19. + by.z)],
            cx,
        )
        .unwrap()
        .body;
        let ball = frame(3.6 + by.x, y + by.y, 8. + by.z);
        let ball = scx_make::sphere(&ball, mm(7.), cx).unwrap().body;
        let cube = void.map(|(at, size)| {
            scx_make::block(&frame(at.x, at.y, at.z), [mm(size); 3], cx)
                .unwrap()
                .body
        });
        for t in core::iter::once(&ball).chain(&cube) {
            b = scx_boolean::boolean(&b, t, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        b
    };
    let picks = |b: &Brep| {
        let ball = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap();
        [side_at(b, Vec3::Z), ball.id()]
    };
    let by = Vec3::new(-0.5, 0., -0.25);
    let bowl = std::f64::consts::PI * (2. * 343. / 3. + 49. * 1.5 - 3.375 / 3.);
    let below = (Point3::new(0., 0., -6.), 0.4);
    for void in [None, Some(below)] {
        let b = part(Vec3::ZERO, 0., void, cx);
        let [top, ball] = picks(&b);
        for ids in [[top, ball], [ball, top]] {
            let made = direct::move_faces(&b, &ids, Motion::Translate(by), cx)
                .unwrap()
                .body;
            let want = 21. * 24. * 18.75 - bowl - void.map_or(0., |v| v.1 * v.1 * v.1);
            let v = valid(&made, cx);
            assert!((v - want).abs() < 1e-6, "{v} not {want}");
            assert_eq!(skins(&made), 1 + usize::from(void.is_some()));
        }
    }

    let over = Vec3::new(-0.5, 1.3, -0.25);
    let b = part(Vec3::ZERO, 4., None, cx);
    let made = direct::move_faces(&b, &picks(&b), Motion::Translate(over), cx).unwrap();
    let want = part(over, 4., None, cx);
    assert!((valid(&made.body, cx) - valid(&want, cx)).abs() < 1e-6);

    // Between the two tops; and in the moved ball alone.
    let voids = [
        (Point3::new(-9., -9., 9.3), 0.1),
        (Point3::new(-3.8, -0.1, 7.9), 0.2),
    ];
    for (i, void) in voids.into_iter().enumerate() {
        let b = part(Vec3::ZERO, 0., Some(void), cx);
        let ids = picks(&b);
        let made = direct::move_faces(&b, &ids, Motion::Translate(by), cx);
        assert_eq!(may_pass(made)[0], ids[i]);
    }
}

/// The same with the ball 6 under the top, where its lip leans. A tetrahedron at the new lip has its
/// upper edge between the two tops and outside the ball, its lower edge in the moved ball and under
/// the new top. So no face of it is taken by one of the two alone, yet together they take it all.
/// Refused, not left in the air.
#[test]
fn a_void_a_top_and_its_recess_take_between_them_is_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(&frame(-10.5, -12., -9.5), [mm(21.), mm(24.), mm(19.)], cx)
        .unwrap()
        .body;
    let ball = scx_make::sphere(&frame(3.6, 0., 3.5), mm(7.), cx)
        .unwrap()
        .body;
    let along_y = Frame::new(Point3::new(0., 1., 0.), -Vec3::Y, Vec3::X).unwrap();
    let along_x = Frame::new(Point3::new(-2., 0., 0.), Vec3::X, Vec3::Y).unwrap();
    let front = crate::sc_b11::polygon(&[[-1.3, 8.9], [-1.1, 8.9], [-1.4, 9.1]]);
    let side = crate::sc_b11::polygon(&[[0., 8.9], [0.1, 9.1], [-0.1, 9.1]]);
    let front = crate::sc_b11::extrude_in(&along_y, front, Vec::new(), 0., 2.);
    let side = crate::sc_b11::extrude_in(&along_x, side, Vec::new(), 0., 2.);
    let void = scx_boolean::boolean(&front, &side, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    assert_eq!((void.faces().len(), void.edges().len()), (4, 6));
    let cut = |b: &Brep, t: &Brep, cx: &mut Cx<'_>| {
        scx_boolean::boolean(b, t, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let open = cut(&block, &ball, cx);
    let by = Motion::Translate(Vec3::new(-1.5, 0., -0.5));
    for (b, clear) in [(cut(&open, &void, cx), false), (open, true)] {
        assert_eq!(skins(&b), 2 - usize::from(clear));
        let top = side_at(&b, Vec3::Z);
        let ball = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        for ids in [[top, ball], [ball, top]] {
            let made = direct::move_faces(&b, &ids, by, cx);
            if clear {
                assert_eq!(skins(&made.unwrap().body), 1);
            } else {
                assert!(ids.contains(&may_pass(made)[0]));
            }
        }
    }
}

/// The top, its recess's ball and a side wall move together. Every point of a tetrahedral void far
/// from the ball lies over the new top or past the new wall, while each of its faces has a corner
/// under the one and a corner inside the other. Refused; without the void the move is a fresh cut.
#[test]
fn a_void_a_top_and_a_wall_take_between_them_is_refused() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let cut = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
        scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let recessed = |width: f64, height: f64, c: Point3, cx: &mut Cx<'_>| {
        let size = [mm(21.), mm(width), mm(height)];
        let block = scx_make::block(&frame(-10.5, -12., -9.5), size, cx)
            .unwrap()
            .body;
        let ball = scx_make::sphere(&frame(c.x, c.y, c.z), mm(7.), cx)
            .unwrap()
            .body;
        cut(&block, &ball, cx)
    };
    // Edges (-8.1..-7.9, 10.9, 9.3) and (-8, 11.3, 8.85..8.95): y + z is 20.15 or more.
    let along_x = Frame::new(Point3::new(-9., 0., 0.), Vec3::X, Vec3::Y).unwrap();
    let plan = crate::sc_b11::polygon(&[[-8.1, 10.9], [-7.9, 10.9], [-8., 11.3]]);
    let side = crate::sc_b11::polygon(&[[10.9, 9.3], [11.3, 8.85], [11.3, 8.95]]);
    let plan = crate::sc_b11::extrude_in(&frame(0., 0., 8.), plan, Vec::new(), 0., 2.);
    let side = crate::sc_b11::extrude_in(&along_x, side, Vec::new(), 0., 2.);
    let void = scx_boolean::boolean(&plan, &side, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    assert_eq!((void.faces().len(), void.edges().len()), (4, 6));
    let open = recessed(24., 19., Point3::new(3.6, 0., 3.5), cx);
    let want = recessed(23., 18.5, Point3::new(2.1, -1., 3.), cx);
    let want = valid(&want, cx);
    let by = Motion::Translate(Vec3::new(-1.5, -1., -0.5));
    for (b, clear) in [(cut(&open, &void, cx), false), (open, true)] {
        assert_eq!(skins(&b), 2 - usize::from(clear));
        let [top, wall] = [Vec3::Z, Vec3::Y].map(|n| side_at(&b, n));
        let ball = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap()
            .id();
        for ids in [[top, ball, wall], [wall, ball, top]] {
            let made = direct::move_faces(&b, &ids, by, cx);
            if clear {
                let made = made.unwrap().body;
                assert!((valid(&made, cx) - want).abs() < 1e-6);
                assert_eq!(skins(&made), 1);
            } else {
                assert!(ids.contains(&may_pass(made)[0]));
            }
        }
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

/// A post through the block's side, 20 long from z = -17 to 3, its end pulled up past the
/// block's bottom at -10 (row PF7643, ruling D129). Only the post's own footprint goes on: the
/// block keeps the rest of its bottom, and past z = 3 the overhang is gone.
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
        let column = |z: f64, to: f64, cx: &mut Cx<'_>| {
            if round {
                scx_make::cylinder(&frame(x, y, z), mm(6.), mm(to - z), cx)
                    .unwrap()
                    .body
            } else {
                scx_make::block(
                    &frame(x - 6., y - 6., z),
                    [mm(12.), mm(12.), mm(to - z)],
                    cx,
                )
                .unwrap()
                .body
            }
        };
        let post = |z, cx: &mut Cx<'_>| column(z, 3., cx);
        let stock = |z: f64, cx: &mut Cx<'_>| {
            let block = cube(cx);
            let block = if hole { bore(&block, 4., cx) } else { block };
            if z <= -10. {
                return block;
            }
            let under = column(-20., z, cx);
            scx_boolean::boolean(&block, &under, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body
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
    // The original pick goes on alone (ruling D129): over the segment of the post inside the
    // square, and over the rest of it, still in the open.
    let segment = 36. * scx_num::fmath::acos(2. / 6.) - 2. * 32_f64.sqrt();
    let next = direct::move_faces(&b, &[id], Motion::Offset(mm(-8.)), cx).unwrap();
    let post = 36. * std::f64::consts::PI;
    assert!((valid(&landed.body, cx) - valid(&next.body, cx) - post).abs() < 1e-7);
    // The outer wall ends at z=3. Beyond it only the segment is cut.
    let cap = direct::move_faces(&b, &[id], Motion::Offset(mm(-20.)), cx).unwrap();
    for dx in [0.01, 1., 5.] {
        let after = direct::move_faces(&b, &[id], Motion::Offset(mm(-20. - dx)), cx).unwrap();
        assert!((valid(&cap.body, cx) - valid(&after.body, cx) - dx * segment).abs() < 1e-7);
        assert_eq!(after.body.lumps().count(), 1);
    }
}

#[test]
fn projecting_end_passes_two_successive_treads() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let stairs = |z: f64, cx: &mut Cx<'_>| {
        let mut b = scx_make::block(&frame(-10., -10., z), [mm(6.), mm(20.), mm(10. - z)], cx)
            .unwrap()
            .body;
        for (x, level) in [(-4., -10.), (2., -5.)] {
            let block = scx_make::block(
                &frame(x, -10., level),
                [mm(6.), mm(20.), mm(10. - level)],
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

/// A positive offset grows a lower landing. At the top of the block the
/// two are one face. Past it the landing goes on alone, over its own
/// footprint, and the block's top stays at 10: nobody picked it (row
/// PF7508).
#[test]
fn growing_a_landing_leaves_the_block_top_where_it_is() {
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
            let block = scx_make::block(&frame(-10., -10., -10.), [mm(20.), mm(20.), mm(20.)], cx)
                .unwrap()
                .body;
            let whole = if round {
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
            // The landing is the part of the post beside the block.
            let column = scx_make::block(&frame(-10., -10., -30.), [mm(20.), mm(20.), mm(80.)], cx)
                .unwrap()
                .body;
            let post = if z > 10. {
                boolean(&whole, &column, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            } else {
                whole.clone()
            };
            let below = if z > 10. {
                boolean(
                    &whole,
                    &scx_make::block(&frame(-30., -30., -10.), [mm(60.), mm(60.), mm(60.)], cx)
                        .unwrap()
                        .body,
                    BooleanOp::Subtract,
                    cx,
                )
                .unwrap()
                .body
            } else {
                post.clone()
            };
            let mut stock = boolean(&block, &post, BooleanOp::Union, cx).unwrap().body;
            stock = boolean(&stock, &below, BooleanOp::Union, cx).unwrap().body;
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
                let top_kept = made.changes.faces.kept(lid);
                if z == 10. {
                    assert_eq!(kept, top_kept);
                } else {
                    assert_ne!(kept, top_kept);
                    assert_eq!(top_kept.len(), 1);
                }
            }
        }
    }
}

/// A 30 x 20 x 20 block with its half x < 15 cut down to z = 10, that tread raised by `d`
/// (rows PF7500, PF7508). The upper top stays at 20 whatever the tread does, so
/// V = 15 20 20 + 15 20 (10 + d): 10500, 12000 and 13500 mm3, the last with the tread above.
#[test]
fn a_tread_raised_past_the_upper_top_leaves_it() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let block = scx_make::block(&frame(0., 0., 0.), [mm(30.), mm(20.), mm(20.)], cx)
        .unwrap()
        .body;
    let tool = scx_make::block(&frame(-1., -1., 10.), [mm(16.), mm(22.), mm(20.)], cx)
        .unwrap()
        .body;
    let b = boolean(&block, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let at = |z: f64| {
        b.faces()
            .find(|f| {
                matches!(f.surface(), Surface::Plane(p)
                    if p.frame().z().as_vec().z.abs() > 0.99
                        && (p.frame().origin().z - z).abs() < 1e-8)
            })
            .unwrap()
            .id()
    };
    let (tread, upper) = (at(10.), at(20.));
    for (rise, want, faces) in [(5., 10500., 8), (10., 12000., 6), (15., 13500., 8)] {
        for by in [Motion::Offset(mm(rise)), Motion::Translate(Vec3::Z * rise)] {
            let made = direct::move_faces(&b, &[tread], by, cx).unwrap();
            assert!((valid(&made.body, cx) - want).abs() < 1e-7, "{rise}");
            assert_eq!(made.body.faces().len(), faces, "{rise}");
            let [top] = made.changes.faces.kept(upper)[..] else {
                panic!("{rise}: the upper top is one face")
            };
            assert!(
                matches!(made.body.face(top).unwrap().surface(), Surface::Plane(p)
                if (p.frame().origin().z - 20.).abs() < 1e-8)
            );
        }
    }
}

/// The block's top, 20 square, lowered past the tops of two round posts beside it and then past
/// the block's own bottom, into the lower post. It keeps to its square (ruling D129): the
/// posts stay outside it, 8000 goes with the block and below that the half-disc of the lower
/// post in the square, the integral of sqrt(100 - x^2) from -1 to 10.
#[test]
fn a_top_lowered_through_the_block_leaves_the_posts_beside_it() {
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
            direct::move_faces(b, &[id], Motion::Offset(mm(dz)), cx)
                .unwrap_or_else(|e| panic!("{} faces by {dz}: {e:?}", b.faces().len()))
        };
        let zero = at(&body, lid, -10., cx);
        let whole = valid(&body, cx);
        let disc =
            25. * std::f64::consts::PI + 0.5 * (99_f64.sqrt() + 100. * scx_num::fmath::asin(0.1));
        let check = |b: &Brep, h: f64, cx: &mut Cx<'_>| {
            assert!((valid(b, cx) - (whole - 8000. + disc * (h + 10.))).abs() < 1e-7);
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
            // From there the end has passed the posts' tops and meets the far side alone, and
            // the posts it leaves stand apart: the direct move refuses, as it does a slot's floor, and the
            // face offset gives the body of the whole pull.
            let ask = [(*id, mm(h))];
            let again =
                scx_offset::offset_faces(&zero.body, &ask, scx_offset::Join::Extend, cx).unwrap();
            check(&again.body, h, cx);
            assert_eq!(again.changes.faces.kept(*id).len(), 1);
            let refused = direct::move_faces(&zero.body, &[*id], Motion::Offset(mm(h)), cx);
            assert!(
                matches!(
                    refused,
                    Err(scx_offset::OffsetError::Local(
                        scx_local::LocalError::Refused(scx_local::LocalRefusal::Move(
                            scx_local::MoveRefusal::Separates { .. }
                        ))
                    ))
                ),
                "{h}"
            );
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

#[test]
fn separated_caps_keep_every_piece_when_a_recess_opens_on_a_wall() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let ball = scx_make::sphere(&frame(6., 5., 8.), mm(7.), cx)
        .unwrap()
        .body;
    let stock = |high: f64, low: f64, cx: &mut Cx<'_>| {
        let block = scx_make::block(
            &frame(-10.5, -11.875, low),
            [mm(21.), mm(23.75), mm(high - low)],
            cx,
        )
        .unwrap()
        .body;
        scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let b = stock(9.5, -9.5, cx);
    let pick = |n| {
        b.faces().find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n)>0.99999)).unwrap().id()
    };
    let (high, low) = (pick(Vec3::Z), pick(-Vec3::Z));
    let expected = stock(9.1, -9.1, cx);
    let volume = valid(&expected, cx);
    let next = valid(&stock(9.1, -9., cx), cx);
    for ids in [[high, low], [low, high]] {
        let before = cx.scratch.charged();
        let out = direct::move_faces(&b, &ids, Motion::Offset(mm(-0.4)), cx).unwrap();
        assert_eq!(out.report.work, cx.scratch.charged() - before);
        no_tool(&out.changes);
        assert_eq!(out.changes.faces.kept(high).len(), 2);
        let bottom = out.changes.faces.kept(low);
        assert_eq!(bottom.len(), 1);
        assert_eq!(out.body.faces().len(), expected.faces().len());
        assert!((valid(&out.body, cx) - volume).abs() < 1e-6);
        let again = direct::move_faces(&out.body, &bottom, Motion::Offset(mm(-0.1)), cx).unwrap();
        assert!((valid(&again.body, cx) - next).abs() < 1e-6);

        let targets = ids.map(|id| {
            let dz = if id == high { -0.4 } else { 0.5 };
            (
                id,
                b.face(id)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(Vec3::Z * dz))
                    .unwrap()
                    .0,
            )
        });
        let before = cx.scratch.charged();
        let made = direct::replace_faces(&b, &targets, cx).unwrap();
        let work = cx.scratch.charged() - before;
        assert_eq!(made.report.work, work);
        let mut short = PlainCx::with_budget(work - 1);
        assert!(matches!(
            direct::replace_faces(&b, &targets, &mut short.cx(&doc)),
            Err(scx_offset::OffsetError::Exhausted)
        ));
        no_tool(&made.changes);
        for (id, s) in targets {
            let kept = made.changes.faces.kept(id);
            assert_eq!(kept.len(), if id == high { 2 } else { 1 });
            for f in kept {
                assert_eq!(made.body.face(f).unwrap().surface(), &s);
            }
        }
        assert!((valid(&made.body, cx) - next).abs() < 1e-6);
    }
}

/// A block 21 by 23.75 by 19 about the origin, less a ball of 7 at (6, 5, 8) with its pole along
/// `z` and its seam towards `x`: the ball reaches two walls, past the corner between them.
fn split_stock(z: Vec3, x: Vec3, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(6., 5., 8.), z, x).unwrap();
    let ball = scx_make::sphere(&at, mm(7.), cx).unwrap().body;
    let size = [mm(21.), mm(23.75), mm(19.)];
    let block = scx_make::block(&frame(-10.5, -11.875, -9.5), size, cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}
/// Its volume between the heights `low` and `high`, whole and of the quarter past the ball's
/// centre towards that corner. A slice is a rectangle less a disc, but for the segments past the walls.
fn split_volumes(low: f64, high: f64) -> [f64; 2] {
    let slice = |z: f64| {
        let r2 = (49. - (z - 8.) * (z - 8.)).max(0.);
        let past = |a: f64| {
            let r = r2.sqrt();
            if r <= a {
                return 0.;
            }
            r2 * scx_num::fmath::acos(a / r) - a * (r2 - a * a).sqrt()
        };
        let (disc, cut) = (std::f64::consts::PI * r2, past(4.5) + past(6.875));
        [
            21. * 23.75 - (disc - cut),
            4.5 * 6.875 - (disc / 4. - cut / 2.),
        ]
    };
    // Simpson between the heights where a segment or the ball starts.
    let mut at = vec![low, high];
    for a in [0., 4.5, 6.875] {
        let h = (49_f64 - a * a).sqrt();
        at.extend([8. - h, 8. + h]);
    }
    at.retain(|z| (low..=high).contains(z));
    at.sort_by(f64::total_cmp);
    let mut sum = [0.; 2];
    for (&from, &to) in at.iter().zip(at.iter().skip(1)) {
        let step = (to - from) / 4000.;
        for i in 0..=4000 {
            let k = match i {
                0 | 4000 => 1.,
                i if i % 2 == 1 => 4.,
                _ => 2.,
            };
            for (s, area) in sum.iter_mut().zip(slice(from + step * f64::from(i))) {
                *s += k * step / 3. * area;
            }
        }
    }
    sum
}

#[test]
fn a_cap_split_by_a_recess_and_the_far_end_moved_together_have_the_closed_volume() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let facing = |b: &Brep, n: Vec3| {
        b.faces()
            .find(|f| scx_bodyq::outward_plane(b, f.id()).is_ok_and(|v| v.outward.dot(n) > 0.99999))
            .unwrap()
            .id()
    };
    // The ball's seam and poles upright, lying across the walls, and slanted.
    for (z, x) in [
        (Vec3::Z, Vec3::Y),
        (Vec3::Y, Vec3::Z),
        (Vec3::new(0.2, 0.75, 0.45), Vec3::X),
    ] {
        let b = split_stock(z, x, cx);
        assert!((valid(&b, cx) - split_volumes(-9.5, 9.5)[0]).abs() < 1e-5);
        let (high, low) = (facing(&b, Vec3::Z), facing(&b, -Vec3::Z));
        for ids in [[high, low], [low, high]] {
            let out = direct::move_faces(&b, &ids, Motion::Offset(mm(-0.4)), cx).unwrap();
            let whole = split_volumes(-9.1, 9.1)[0];
            assert!((valid(&out.body, cx) - whole).abs() < 1e-5);
            let caps = out.changes.faces.kept(high);
            assert_eq!(caps.len(), 2);
            // Either piece alone goes on by 0.07 and takes only what is under it.
            let [all, corner] = split_volumes(9.03, 9.1);
            let mut took = caps
                .iter()
                .map(|&f| {
                    let by = Motion::Offset(mm(-0.07));
                    let next = direct::move_faces(&out.body, &[f], by, cx).unwrap();
                    whole - valid(&next.body, cx)
                })
                .collect::<Vec<_>>();
            took.sort_by(f64::total_cmp);
            assert!((took[0] - corner).abs() < 1e-5, "{took:?} {corner}");
            assert!((took[1] - (all - corner)).abs() < 1e-5, "{took:?} {all}");
        }
    }
}

/// The far end is tilted and moved until its plane meets the split cap's inside the block. The two
/// cuts are not apart there, and no order of them stands for the pair.
#[test]
fn two_cuts_that_meet_in_the_stock_are_not_taken_one_after_the_other() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = split_stock(Vec3::Z, Vec3::X, cx);
    let end = |n: Vec3| {
        b.faces()
            .find(|f| scx_bodyq::outward_plane(&b, f.id()).is_ok_and(|v| v.outward.dot(n) > 0.9))
            .unwrap()
            .id()
    };
    let (high, low) = (end(Vec3::Z), end(-Vec3::Z));
    let plane = |z: f64, n: Vec3| {
        Surface::Plane(scx_surface::Plane::new(
            Frame::new(Point3::new(0., 0., z), n, Vec3::Y).unwrap(),
        ))
    };
    let tilt = Vec3::new(0.8, 0., -1.) * (1. / 1.64_f64.sqrt());
    let b = direct::replace_faces(&b, &[(low, plane(-9.5, tilt))], cx).unwrap();
    let low = b.changes.faces.kept(low)[0];
    let high = b.changes.faces.kept(high)[0];
    let with = [(high, plane(9.1, Vec3::Z)), (low, plane(2., tilt))];
    for with in [with.clone(), [with[1].clone(), with[0].clone()]] {
        let made = direct::replace_faces(&b.body, &with, cx);
        assert!(
            matches!(made, Err(scx_offset::OffsetError::Local(_))),
            "{:?}",
            made.map(|m| m.changes)
        );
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

/// Row `PF8543` (PR #414): a pocket's side pushed 0.01 past the end of an elliptic hole, the block
/// turned and far from the origin. The side's edges cross the hole's wall at a grazing angle,
/// which was undecided there and refused. By hand: the stock less the push's 30 a unit, and
/// the ellipse's segment past the side, already gone, given back.
#[test]
fn a_pocket_opens_a_distant_elliptic_hole_as_it_does_at_home() {
    use scx_num::vector2d::{Point2, Vec2};
    use scx_planar::{Region, Segment, Sense::Forward};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = channel_stock(-1., false, false, cx);
    for (radius, y, scale) in [(2.5, 10., 1.), (3.75, 12., 1.), (3.75, 12., 10.)] {
        let p = Point2::new;
        let arc = |ends| Segment::ellipse(p(0., 0.), Vec2::new(radius, 0.), 0.8, ends, Forward);
        let (l, r) = (p(-radius, 0.), p(radius, 0.));
        let region = Region::new(vec![arc([r, l]), arc([l, r])], vec![], doc.resolution()).unwrap();
        let at = frame(22., y, 0.);
        let span = scx_make::Span::new(mm(-1.), mm(6.));
        let tool = scx_make::extrude(&region, &at, span, cx).unwrap().body;
        let b = scx_boolean::boolean(&stock, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let id = channel_wall(&b, Vec3::X, 14.);
        let placed = |k: f64| {
            let mut placed = b.edit();
            for map in [
                Affine::uniform_scaling(Point3::ORIGIN, scale).unwrap(),
                Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.45).unwrap(),
                Affine::translation(Vec3::new(630_000., -220_500., 693_000.) * k),
            ] {
                placed.transform(&map, &doc).unwrap();
            }
            placed.finish(&doc).unwrap().0
        };
        // just nearer and just farther than where the hole's wall is enclosed about its own point
        let out_there = |b: &Brep| {
            b.faces()
                .any(|f| matches!(f.surface(), Surface::Nurbs(n) if n.far_out()))
        };
        let (mut near, mut over) = (0., 16.);
        while over - near > 1e-3 * near {
            let k = 0.5 * (near + over);
            if out_there(&placed(k)) {
                over = k;
            } else {
                near = k;
            }
        }
        assert!(near > 0.01 && over < 16., "{near} {over}");
        let push = 8. - radius + 0.01;
        let c: f64 = 1. - 0.01 / radius;
        let segment = 0.8
            * radius
            * radius
            * (scx_num::fmath::acos(c) - c * scx_num::vector3d::sqrt(1. - c * c));
        let want = valid(&b, cx) - push * 30. + 5. * segment;
        for k in [1., near, over] {
            let far = placed(k);
            let out = direct::move_faces(&far, &[id], Motion::Offset(mm(-push * scale)), cx)
                .unwrap_or_else(|e| panic!("{radius} x{scale} at {k}: {e:?}"));
            no_tool(&out.changes);
            let got = valid(&out.body, cx) / (scale * scale * scale);
            assert!(
                (got - want).abs() < 1e-6 * k.max(1.),
                "{radius} x{scale} at {k}: {got} {want}"
            );
        }
    }
}

mod vanish;
// A pointed saddle joins two cylindrical rounds of opposite convexity.
// Restoring only the round on the moving support changes the saddle.
#[test]
fn carry_both_rounds_across_a_mixed_corner() {
    use scx_blend::{BlendOptions, TurnChoice, blend_with};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = scx_record::read_text(
        include_str!("../../scx-blend/tests/data/mixed_landing.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(25), EdgeId::from_raw(12)],
        size: Size::Radius(mm(0.25)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let b = blend_with(&stock, &[ask], &opts, cx).unwrap().done.body;
    let patch = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap();
    let Surface::Nurbs(old) = patch.surface() else {
        panic!()
    };
    let check = |body: &Brep, cx: &mut Cx<'_>| {
        assert_eq!(body.faces().count(), b.faces().count());
        assert_eq!(body.edges().count(), b.edges().count());
        let check = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{check:?}");
    };
    for fi in [6, 0, 11] {
        let picked = FaceId::from_raw(fi);
        let turn = direct::prepare(&b, &[picked], cx).unwrap();
        for amount in [-0.1, 0.2] {
            let out = turn.apply(Motion::Offset(mm(amount)), cx).unwrap();
            check(&out.body, cx);
            let kept = out.changes.faces.kept(patch.id());
            let &[new] = kept.as_slice() else { panic!() };
            let back =
                direct::move_faces(&out.body, &[picked], Motion::Offset(mm(-amount)), cx).unwrap();
            check(&back.body, cx);
            let returned = back.changes.faces.kept(new);
            let &[id] = returned.as_slice() else { panic!() };
            let Surface::Nurbs(after) = back.body.face(id).unwrap().surface() else {
                panic!()
            };
            assert_eq!(old.weights(), after.weights());
            for axis in [
                scx_nurbs_surface::ParamAxis::U,
                scx_nurbs_surface::ParamAxis::V,
            ] {
                assert_eq!(old.knot_vector(axis), after.knot_vector(axis));
            }
            assert_eq!(old.points().points().len(), after.points().points().len());
            for (p, q) in old.points().points().iter().zip(after.points().points()) {
                assert!(
                    p.iter()
                        .zip(q)
                        .all(|(x, y)| (x - y).abs() < b.resolution().zone().mm() * 0.5)
                );
            }
        }
    }
    let pick = FaceId::from_raw(0);
    let mut changed = old.points().clone();
    let row = changed.nrows() / 2;
    let col = changed.ncols() / 2;
    changed.row_mut(row).unwrap().get_mut(col).unwrap()[2] += 0.01;
    let mut edit = b.edit();
    edit.face_mut(patch.id()).unwrap().surface =
        Surface::Nurbs(std::sync::Arc::new(old.with_points(changed).unwrap()));
    let other = edit.finish(&doc).unwrap().0;
    assert!(matches!(
        direct::prepare(&other, &[pick], cx),
        Err(scx_offset::OffsetError::Unsupported(
            scx_offset::OffsetUnsupported::Blend {
                why: scx_offset::BlendWhy::OtherPatch,
                ..
            }
        ))
    ));
}
// A plane between a cylindrical round and a rolling blend on a post.
// Closing the rolling side crosses the cut of a clamped section spline.
#[test]
fn carry_a_mixed_corner_on_a_post() {
    use scx_blend::{BlendOptions, TurnChoice, blend_with};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let sharp = scx_record::read_text(
        include_str!("data/round_on_post.scx.txt"),
        &doc,
        scx_record::Limits::default(),
    )
    .unwrap();
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(18), EdgeId::from_raw(22)],
        size: Size::Radius(mm(0.35)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let b = blend_with(&sharp, &[ask], &opts, cx).unwrap().done.body;
    let patch = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap();
    let Surface::Nurbs(old) = patch.surface() else {
        panic!()
    };
    let check = |body: &Brep, cx: &mut Cx<'_>| {
        assert_eq!(body.faces().count(), b.faces().count());
        assert_eq!(body.edges().count(), b.edges().count());
        let check = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
        assert!(check.is_clean(), "{check:?}");
    };
    // The pole cannot follow the common plane through its stationary
    // end wall. A separating control hull settles this before healing.
    let support = FaceId::from_raw(8);
    let id = patch.id();
    let shift = Vec3::new(-0.4, 0.12, -0.2);
    let by = Motion::Translate(shift);
    let map = Affine::translation(shift);
    let picks = [id, support];
    let with = picks.map(|face| {
        (
            face,
            b.face(face).unwrap().surface().transformed(&map).unwrap().0,
        )
    });
    let refused = |e| {
        matches!(e, scx_offset::OffsetError::Unsupported(
        scx_offset::OffsetUnsupported::Blend{ face, why: scx_offset::BlendWhy::Supports }
    ) if face == id)
    };
    let count = old.points().points().len() as u64;
    let mut small = PlainCx::with_budget(count);
    let err = direct::move_faces(&b, &picks, by, &mut small.cx(&doc)).unwrap_err();
    assert!(refused(err) && small.charged() <= count);
    assert!(refused(direct::replace_faces(&b, &with, cx).unwrap_err()));
    let prepared = direct::prepare(&b, &picks, cx).unwrap();
    assert!(refused(prepared.apply(by, cx).unwrap_err()));
    let still = prepared
        .apply(Motion::Translate(Vec3::new(0., 0., 0.)), cx)
        .unwrap();
    check(&still.body, cx);
    // Taking all three supports permits the same rigid motion.
    let mut all = [id, support, FaceId::from_raw(2), FaceId::from_raw(6)];
    let drag = direct::prepare(&b, &all, cx).unwrap();
    let after = drag.apply(by, cx).unwrap();
    // Moving the post can merge split edges at its seam. Compare to
    // the same move driven solely by its three supporting surfaces.
    let supports = [support, FaceId::from_raw(2), FaceId::from_raw(6)];
    let reference = direct::move_faces(&b, &supports, by, cx).unwrap();
    // Independently constructed procedural surfaces have distinct
    // addresses. Compare the complete records, including edge uses.
    let record = scx_record::write_text(&after.body).unwrap();
    assert_eq!(scx_record::write_text(&reference.body).unwrap(), record);
    let full = scx_check::check(&after.body, cx, scx_check::Scope::Full).unwrap();
    assert!(full.is_clean() && full.class == scx_check::Class::Solid);
    all.reverse();
    let once = direct::move_faces(&b, &all, by, cx).unwrap();
    assert_eq!(scx_record::write_text(&once.body).unwrap(), record);
    // Picking both rounds, the pole and their three supports should
    // give exactly the same solid as moving the supports alone.
    let cylinder = FaceId::from_raw(9);
    let rolling = FaceId::from_raw(10);
    let mut group = [
        support,
        FaceId::from_raw(2),
        FaceId::from_raw(6),
        cylinder,
        rolling,
        id,
    ];
    let whole = direct::prepare(&b, &group, cx)
        .unwrap()
        .apply(by, cx)
        .unwrap();
    assert_eq!(scx_record::write_text(&whole.body).unwrap(), record);
    for pick in group {
        assert_eq!(whole.changes.faces.kept(pick).len(), 1);
    }
    group.reverse();
    let moved = direct::move_faces(&b, &group, by, cx).unwrap();
    assert_eq!(scx_record::write_text(&moved.body).unwrap(), record);
    let target = |face| {
        (
            face,
            b.face(face).unwrap().surface().transformed(&map).unwrap().0,
        )
    };
    let mut named = group.map(target);
    let rebuilt = direct::replace_faces(&b, &named, cx).unwrap();
    let separate = direct::replace_faces(&b, &supports.map(target), cx).unwrap();
    assert_eq!(
        scx_record::write_text(&rebuilt.body).unwrap(),
        scx_record::write_text(&separate.body).unwrap()
    );
    // A rigid turn carries the placed rolling surface as well as
    // both of its walls. Naming it must leave the construction alone.
    let saved = scx_record::write_text(&b).unwrap();
    let loaded = scx_record::read_text(&saved, &doc, scx_record::Limits::default()).unwrap();
    let prepared = direct::prepare(&loaded, &group, cx).unwrap();
    for axis in [Vec3::Y, Vec3::new(1., 2., 3.)] {
        let turn = Motion::Rotate {
            point: Point3::ORIGIN,
            axis: axis.normalized().unwrap(),
            angle: -0.01,
        };
        let reference = direct::move_faces(&loaded, &supports, turn, cx).unwrap();
        let expected = scx_record::write_text(&reference.body).unwrap();
        for carried in [
            direct::move_faces(&loaded, &group, turn, cx).unwrap(),
            prepared.apply(turn, cx).unwrap(),
        ] {
            assert_eq!(scx_record::write_text(&carried.body).unwrap(), expected);
            assert_eq!(carried.changes.faces.kept(rolling).len(), 1);
        }
    }
    // A changed placement cannot be ignored even when size and
    // tangencies of the rebuilt fillet would otherwise be valid.
    for pick in [cylinder, rolling] {
        let wrong = named.iter_mut().find(|(f, _)| *f == pick).unwrap();
        wrong.1 = b.face(pick).unwrap().surface().clone();
        assert!(
            matches!(direct::replace_faces(&b, &named, cx),Err(scx_offset::OffsetError::Unsupported(
            scx_offset::OffsetUnsupported::Blend{face,why:scx_offset::BlendWhy::Supports}
        )) if face==pick)
        );
        named = group.map(target);
    }
    let kept = after.changes.faces.kept(id);
    let &[new] = kept.as_slice() else { panic!() };
    let Surface::Nurbs(net) = after.body.face(new).unwrap().surface() else {
        panic!()
    };
    let moved = old.points().points();
    assert_eq!(moved.len(), net.points().points().len());
    for (&[x, y, z], &[u, v, w]) in moved.iter().zip(net.points().points()) {
        assert!(
            (Point3::new(x, y, z) + shift - Point3::new(u, v, w)).length()
                < b.resolution().zone().mm()
        );
    }

    for (face, amount) in [(8, 0.42), (8, -0.1), (2, 0.01), (6, 0.01)] {
        let picked = FaceId::from_raw(face);
        let moved = direct::move_faces(&b, &[picked], Motion::Offset(mm(amount)), cx).unwrap();
        check(&moved.body, cx);
        let displacement = |body: &Brep, id| {
            let f = body.face(id).unwrap();
            match f.surface() {
                Surface::Plane(p) => {
                    (p.frame().origin() - Point3::new(0., 0., 0.)).dot(p.frame().z().as_vec())
                }
                Surface::Cylinder(c) => c.radius().mm(),
                _ => panic!(),
            }
        };
        let kept = moved.changes.faces.kept(patch.id());
        let &[p] = kept.as_slice() else { panic!() };
        let moved_ids = moved.changes.faces.kept(picked);
        let &[new_id] = moved_ids.as_slice() else {
            panic!()
        };
        // Naming the pole as well as a support constrains the whole
        // rebuilt net. A different requested patch must not be dropped.
        if face == 8 && amount > 0. {
            let plane = moved.body.face(new_id).unwrap().surface();
            let target = moved.body.face(p).unwrap().surface();
            for swap in [false, true] {
                let mut with = [(patch.id(), target.clone()), (picked, plane.clone())];
                if swap {
                    with.reverse();
                }
                let done = direct::replace_faces(&b, &with, cx).unwrap();
                check(&done.body, cx);
                let kept = done.changes.faces.kept(patch.id());
                let &[new] = kept.as_slice() else { panic!() };
                assert_eq!(done.body.face(new).unwrap().surface(), target);
                let mut bad = [
                    (patch.id(), patch.surface().clone()),
                    (picked, plane.clone()),
                ];
                if swap {
                    bad.reverse();
                }
                assert!(matches!(direct::replace_faces(&b, &bad, cx),
                    Err(scx_offset::OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::Blend{ face: rejected, why: scx_offset::BlendWhy::Supports }
                    )) if rejected == patch.id()
                ));
            }
        }
        let step = displacement(&moved.body, new_id) - displacement(&b, picked);
        assert!((step.abs() - amount.abs()).abs() < b.resolution().zone().mm());
        let back =
            direct::move_faces(&moved.body, &[new_id], Motion::Offset(mm(-amount)), cx).unwrap();
        check(&back.body, cx);
        let kept = back.changes.faces.kept(p);
        let &[returned] = kept.as_slice() else {
            panic!()
        };
        let Surface::Nurbs(new) = back.body.face(returned).unwrap().surface() else {
            panic!()
        };
        assert_eq!(old.points().points().len(), new.points().points().len());
        for (p, q) in old.points().points().iter().zip(new.points().points()) {
            assert!(
                p.iter()
                    .zip(q)
                    .all(|(x, y)| (x - y).abs() < b.resolution().zone().mm() * 0.5)
            );
        }
    }

    // A sculpted interior must not be silently replaced by the nominal blend.
    let mut controls = old.points().clone();
    let row = controls.nrows() / 2;
    let col = controls.ncols() / 2;
    controls.row_mut(row).unwrap().get_mut(col).unwrap()[2] += 0.01;
    let altered = old.with_points(controls).unwrap();
    let mut edit = b.edit();
    edit.face_mut(patch.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(altered));
    let other = edit.finish(&doc).unwrap().0;
    assert!(matches!(
        direct::prepare(&other, &[FaceId::from_raw(8)], cx),
        Err(scx_offset::OffsetError::Unsupported(
            scx_offset::OffsetUnsupported::Blend {
                why: scx_offset::BlendWhy::OtherPatch,
                ..
            }
        ))
    ));
}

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

/// The solid does not depend on where the ball's seam and poles lie. A side moved onto a buried
/// ball opens the same window with the first contact on the seam, beside it, on a pole and
/// clear of both; so does one moved in from a tangent ball that the top already cuts.
#[test]
fn a_window_opens_the_same_wherever_the_seam_of_its_ball_lies() {
    let doc = Document::default();
    for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
        let settings = scx_brep::op::Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        for (z, x) in [
            (Vec3::Z, Vec3::X),
            (Vec3::Z, Vec3::Y),
            (Vec3::Z, Vec3::new(0.1, 1., 0.)),
            (Vec3::Y, Vec3::Z),
            (-Vec3::Y, Vec3::X),
        ] {
            let cut = |wall: f64, up: f64, cx: &mut Cx<'_>| {
                let block = scx_make::block(
                    &frame(-20., -12., -10.),
                    [mm(40.), mm(12. + wall), mm(20.)],
                    cx,
                )
                .unwrap()
                .body;
                let at = Frame::new(Point3::new(0., 0., up), z, x).unwrap();
                let ball = scx_make::sphere(&at, mm(5.), cx).unwrap().body;
                scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            };
            let (buried, tangent, fresh) = (cut(6., 0., cx), cut(5., 8., cx), cut(4.88, 8., cx));
            let missing = |h: f64| std::f64::consts::PI * h * h * (5. - h / 3.);
            for depth in [1.1e-5, 1e-3, 0.12, 1.] {
                let id = side_at(&buried, Vec3::Y);
                let made = direct::move_faces(&buried, &[id], Motion::Offset(mm(-1. - depth)), cx)
                    .unwrap();
                no_tool(&made.changes);
                assert_eq!(made.changes.faces.kept(id).len(), 1, "{z:?} {x:?} {depth}");
                let want = 800. * (17. - depth) - missing(10.) + missing(depth);
                assert!(
                    (valid(&made.body, cx) - want).abs() < 1e-6,
                    "{z:?} {x:?} {depth}"
                );
                assert_eq!(made.body.faces().count(), 7);
            }
            // A buried ball already open at a touch hangs on the block by that window alone.
            let open = cut(5., 0., cx);
            let id = side_at(&open, Vec3::Y);
            let made = direct::move_faces(&open, &[id], Motion::Offset(mm(-0.12)), cx).unwrap();
            let want = 800. * 16.88 - missing(10.) + missing(0.12);
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{z:?} {x:?}");
            // Stopped within the resolution of contact, before it or past it, the side still
            // moves, whether the opening is made or the wall stays.
            let away = cut(6., 8., cx);
            let id = side_at(&away, Vec3::Y);
            for stop in [1.1e-5, 5e-6, 0., -5e-6] {
                let made =
                    direct::move_faces(&away, &[id], Motion::Offset(mm(stop - 1.)), cx).unwrap();
                let want = valid(&away, cx) - 800. * (1. - stop);
                assert!(
                    (valid(&made.body, cx) - want).abs() < 1e-6,
                    "{z:?} {x:?} {stop}"
                );
            }
            let id = side_at(&tangent, Vec3::Y);
            let made = direct::move_faces(&tangent, &[id], Motion::Offset(mm(-0.12)), cx).unwrap();
            let want = valid(&fresh, cx);
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{z:?} {x:?}");
            assert_eq!(made.body.faces().count(), fresh.faces().count());
        }
    }
}

/// The level face at height `z`.
fn level_at(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().as_vec().cross(Vec3::Z).length() < 1e-9
                    && (p.frame().origin().z - z).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// A pocket's floor moved out through the underside of a block that has a ball's hollow beside
/// the pocket, open at the top or buried. The move opens neither. The space the floor sweeps is
/// taken, as in a block with no ball, and leaves a hole right through.
#[test]
fn a_pocket_s_floor_goes_through_the_underside_beside_a_ball() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(&Frame::WORLD, [mm(40.), mm(20.), mm(10.)], cx)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(4., 6., 5.), Vec3::Z, Vec3::X).unwrap();
    let pocket = scx_make::block(&at, [mm(10.), mm(8.), mm(8.)], cx)
        .unwrap()
        .body;
    let ball = |x: f64, z: f64, r: f64, cx: &mut Cx<'_>| {
        let at = Frame::new(Point3::new(x, 10., z), Vec3::Z, Vec3::X).unwrap();
        scx_make::sphere(&at, mm(r), cx).unwrap().body
    };
    let whole = |r: f64| 4. / 3. * std::f64::consts::PI * r * r * r;
    for (tool, gone) in [
        (ball(30., 10., 3., cx), 0.5 * whole(3.)),
        (ball(24., 5., 3., cx), whole(3.)),
    ] {
        let mut part = block.clone();
        for t in [&pocket, &tool] {
            part = scx_boolean::boolean(&part, t, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let floor = level_at(&part, 5.);
        let made = direct::move_faces(&part, &[floor], Motion::Offset(mm(-8.)), cx).unwrap();
        let want = 8000. - 800. - gone;
        let v = valid(&made.body, cx);
        assert!((v - want).abs() < 1e-6, "{v} not {want}");
        assert!(made.changes.faces.kept(floor).is_empty());
    }
}

/// A block 50 x 50 x 22, its top at 12 and a pocket's floor [0, 10] x [0, 10] at 8, with a cube of
/// 1 buried at (4, 5, 6), and each of `balls` a ball of 2 buried about it. The part and the floor.
fn pocket_over_a_cube(balls: &[Point3], cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let box_at = |o: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>| {
        scx_make::block(&frame(o[0], o[1], o[2]), size.map(mm), cx)
            .unwrap()
            .body
    };
    let mut part = box_at([-20., -20., -10.], [50., 50., 22.], cx);
    let mut tools = vec![
        box_at([0., 0., 8.], [10., 10., 6.], cx),
        box_at([3.5, 4.5, 5.5], [1.; 3], cx),
    ];
    for &c in balls {
        let at = Frame::new(c, Vec3::Z, Vec3::X).unwrap();
        tools.push(scx_make::sphere(&at, mm(2.), cx).unwrap().body);
    }
    for t in &tools {
        part = scx_boolean::boolean(&part, t, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
    }
    let floor = level_at(&part, 8.);
    (part, floor)
}

/// The shells that bound the material: the outer one and one of each hollow.
fn skins(b: &Brep) -> usize {
    b.regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .sum()
}

/// The floor moved down 4 takes the buried cube whole: the void grows by 400 less the cube. So it
/// does beside a ball that only comes near: its box, not the ball, reaches under the floor from
/// 11.8, and nothing of it from 12.2. No shell of the cube is left in the air.
#[test]
fn a_floor_takes_a_void_whole_beside_a_ball_it_does_not_open() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let ball = 4. / 3. * std::f64::consts::PI * 8.;
    for x in [None, Some(12.2), Some(11.8)] {
        let balls: Vec<_> = x.iter().map(|&x| Point3::new(x, 5., 3.)).collect();
        let (part, floor) = pocket_over_a_cube(&balls, cx);
        let made = direct::move_faces(&part, &[floor], Motion::Offset(mm(-4.)), cx).unwrap();
        let hollow = balls.len() as f64 * ball;
        let before = valid(&part, cx);
        assert!(
            (before - (55000. - 400. - 1. - hollow)).abs() < 1e-6,
            "{x:?}"
        );
        let v = valid(&made.body, cx);
        assert!((before - v - 399.).abs() < 1e-6, "{x:?}: {before} to {v}");
        assert_eq!(skins(&made.body), 1 + balls.len(), "{x:?}");
    }
}

/// The same floor over a ball that it does open, its top at 5 over the new floor at 4: the cube
/// goes with the space the floor sweeps, and the ball opens by its window of depth 1.
#[test]
fn a_floor_takes_a_void_whole_and_opens_a_ball() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (part, floor) = pocket_over_a_cube(&[Point3::new(7., 5., 3.)], cx);
    let made = direct::move_faces(&part, &[floor], Motion::Offset(mm(-4.)), cx).unwrap();
    let pi = std::f64::consts::PI;
    let below = pi * (32. / 3. - 5. / 3.);
    let v = valid(&made.body, cx);
    assert!((v - (55000. - 800. - below)).abs() < 1e-6, "{v}");
    assert_eq!(skins(&made.body), 1);
}

/// The pocket's wall at x = 10 leans out below the floor, x = 10 + (8 - z) / 2, so the floor widens
/// as it goes down, past the box of the one it was. A cube of 0.4 at 10.6 lies all outside that box
/// and in the space the floor sweeps, as one at 9.6 does. It goes whole, and the ball opens.
#[test]
fn a_widening_floor_takes_a_void_outside_its_old_box_and_opens_a_ball() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let pi = std::f64::consts::PI;
    for x in [10.6, 9.6] {
        let mut part = scx_make::block(&frame(-20., -20., -10.), [mm(50.), mm(50.), mm(22.)], cx)
            .unwrap()
            .body;
        // The pocket's section in x and height, 10 wide at 8 and 8 wide at 12, drawn on past the top.
        let at = Frame::new(Point3::new(0., 10., 0.), -Vec3::Y, Vec3::X).unwrap();
        let section = crate::sc_b11::polygon(&[[0., 8.], [10., 8.], [7., 14.], [0., 14.]]);
        let pocket = crate::sc_b11::extrude_in(&at, section, Vec::new(), 0., 10.);
        let cube = scx_make::block(&frame(x - 0.2, 4.8, 5.8), [mm(0.4); 3], cx)
            .unwrap()
            .body;
        let ball = scx_make::sphere(&frame(7., 5., 3.), mm(2.), cx)
            .unwrap()
            .body;
        for t in [&pocket, &cube, &ball] {
            part = scx_boolean::boolean(&part, t, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
        }
        let floor = level_at(&part, 8.);
        let made = direct::move_faces(&part, &[floor], Motion::Offset(mm(-4.)), cx).unwrap();
        let gone = valid(&part, cx) - valid(&made.body, cx);
        let want = 440. - 0.064 - 5. * pi / 3.;
        assert!((gone - want).abs() < 1e-6, "{x}: {gone} not {want}");
        assert_eq!(skins(&made.body), 1, "{x}");
    }
}

/// A floor raised off a ball open in it, and in the block's side too, closes the window; raised
/// past the top of a boss that stands on it too, it would leave the boss's top inside the
/// material. Refused, naming the two.
#[test]
fn a_floor_that_closes_a_window_and_buries_a_boss_is_refused_by_place() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(&frame(-20., -20., -10.), [mm(50.), mm(50.), mm(14.)], cx)
        .unwrap()
        .body;
    let at = Frame::new(Point3::new(28.4, 5., 2.4), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_make::sphere(&at, mm(2.), cx).unwrap().body;
    let open = scx_boolean::boolean(&block, &ball, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let top = side_at(&open, Vec3::Z);
    let raised = direct::move_faces(&open, &[top], Motion::Offset(mm(3.)), cx).unwrap();
    let pi = std::f64::consts::PI;
    let left = pi * (32. / 3. - 0.4 * 0.4 * (6. - 0.4) / 3.);
    let v = valid(&raised.body, cx);
    assert!((v - (2500. * 17. - left)).abs() < 1e-6, "{v}");
    let boss = scx_make::block(&frame(-10., -10., 4.), [mm(5.), mm(5.), mm(1.)], cx)
        .unwrap()
        .body;
    let part = scx_boolean::boolean(&open, &boss, scx_boolean::BooleanOp::Union, cx)
        .unwrap()
        .body;
    let at = |z: f64| level_at(&part, z);
    let (floor, lid) = (at(4.), at(5.));
    match direct::move_faces(&part, &[floor], Motion::Offset(mm(3.)), cx) {
        Err(scx_offset::OffsetError::Unsupported(
            scx_offset::OffsetUnsupported::TopologyChanges { faces, .. },
        )) => assert_eq!(faces, in_order([floor, lid])),
        other => panic!("{other:?}"),
    }
}

fn in_order(mut faces: [FaceId; 2]) -> Vec<FaceId> {
    faces.sort_unstable();
    faces.to_vec()
}

/// Two faces the refusal names as moved and possibly passed.
fn may_pass(made: Result<Done<Moved>, scx_offset::OffsetError>) -> [FaceId; 2] {
    match made {
        Err(scx_offset::OffsetError::Unsupported(
            scx_offset::OffsetUnsupported::TopologyChanges {
                faces,
                cause: Some(scx_offset::TopologyCause::MayPass { face, passed }),
            },
        )) => {
            assert_eq!(faces, in_order([face, passed]));
            [face, passed]
        }
        other => panic!("{other:?}"),
    }
}

/// A whole pocket offset by 4, floor and walls, over the buried cube and the ball: 18 x 18 x 8, the
/// cube gone with it, and the ball open below its floor.
#[test]
fn a_pocket_grown_over_a_void_takes_it_and_opens_a_ball() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (part, floor) = pocket_over_a_cube(&[Point3::new(7., 5., 3.)], cx);
    let mut picks: Vec<_> = part
        .face(floor)
        .unwrap()
        .uses()
        .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
        .filter(|&f| f != floor)
        .collect();
    picks.insert(0, floor);
    assert_eq!(picks.len(), 5);
    let made = direct::move_faces(&part, &picks, Motion::Offset(mm(-4.)), cx).unwrap();
    let v = valid(&made.body, cx);
    let want = 55000. - 2592. - 9. * std::f64::consts::PI;
    assert!((v - want).abs() < 1e-6, "{v} not {want}");
    assert_eq!(skins(&made.body), 1);
}

/// A block's top raised off a ball open in it and in its side, one wall straight or leaning out by
/// a half, and a post that stands far off on the same foot, its top between the two heights. By
/// straight walls the top's way is known and the window closes. Beside the leaning wall it is read
/// by heights alone: with the post it is refused, as possible interference, though it could be
/// built.
#[test]
fn a_window_closes_beside_a_leaning_wall_but_not_with_a_post_between_the_heights() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let pi = std::f64::consts::PI;
    let left = pi * (32. / 3. - 0.4 * 0.4 * (6. - 0.4) / 3.);
    let at = Frame::new(Point3::new(0., 30., 0.), -Vec3::Y, Vec3::X).unwrap();
    for lean in [0., 0.5] {
        for post in [false, true] {
            let foot = -20. + 9. * lean;
            let section = crate::sc_b11::polygon(&[
                [-30., -10.],
                [80., -10.],
                [80., -5.],
                [30., -5.],
                [30., 4.],
                [-20., 4.],
                [foot, -5.],
                [-30., -5.],
            ]);
            let mut part = crate::sc_b11::extrude_in(&at, section, Vec::new(), 0., 50.);
            let ball = scx_make::sphere(&frame(28.4, 5., 2.4), mm(2.), cx)
                .unwrap()
                .body;
            part = scx_boolean::boolean(&part, &ball, scx_boolean::BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            if post {
                let post = scx_make::block(&frame(60., 0., -5.), [mm(10.), mm(10.), mm(10.5)], cx)
                    .unwrap()
                    .body;
                part = scx_boolean::boolean(&part, &post, scx_boolean::BooleanOp::Union, cx)
                    .unwrap()
                    .body;
            }
            let top = level_at(&part, 4.);
            let made = direct::move_faces(&part, &[top], Motion::Offset(mm(3.)), cx);
            if post && lean > 0. {
                assert_eq!(may_pass(made)[0], top);
                continue;
            }
            let v = valid(&made.unwrap().body, cx);
            let flat = 550. + 9. * (50. - 4.5 * lean) + 3. * (50. + 1.5 * lean);
            let want = 50. * flat - left + if post { 1050. } else { 0. };
            assert!((v - want).abs() < 1e-6, "{lean} {post}: {v} not {want}");
        }
    }
}

/// Three steps 10 wide at 10, 15 and 20, the lowest raised: it goes on alone past the second
/// and past the third, V = 200 (10 + d) + 200 15 + 200 20, by a move or by a support drawn with
/// its normal either way.
#[test]
fn a_tread_raised_past_two_shoulders_leaves_both() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let mut b = scx_make::block(&frame(0., 0., 0.), [mm(30.), mm(20.), mm(20.)], cx)
        .unwrap()
        .body;
    for (x, z) in [(20., 15.), (10., 10.)] {
        let tool = scx_make::block(&frame(-1., -1., z), [mm(x + 1.), mm(22.), mm(20.)], cx)
            .unwrap()
            .body;
        b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
    }
    let at = |z: f64| {
        b.faces()
            .find(|f| f.uses().all(|u| (u.start().point().z - z).abs() < 1e-9))
            .unwrap()
            .id()
    };
    let lowest = at(10.);
    let riser = b
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().x - 10.).abs() < 1e-9))
        .unwrap()
        .id();
    for rise in [4., 5., 7., 10., 12.] {
        let want = 200. * (10. + rise) + 7000.;
        let z = 10. + rise;
        let support = |way: Vec3| {
            Surface::Plane(scx_surface::Plane::new(
                Frame::new(Point3::new(0., 0., z), way, Vec3::X).unwrap(),
            ))
        };
        for made in [
            direct::move_faces(&b, &[lowest], Motion::Offset(mm(rise)), cx),
            direct::replace_faces(&b, &[(lowest, support(Vec3::Z))], cx),
            direct::replace_faces(&b, &[(lowest, support(-Vec3::Z))], cx),
        ] {
            let made = made.unwrap_or_else(|e| panic!("{rise} {e:?}"));
            assert!((valid(&made.body, cx) - want).abs() < 1e-7, "{rise}");
            // the riser between the first two is used up after 5, on its upper edge (PF7500)
            if rise < 5. {
                assert_eq!(made.report.warnings, []);
            } else {
                // The middle step is left standing once it is passed; the highest is not beside
                // the lowest and is not said (row PF8520).
                let (left, used) = vanish::left_and_rest(&made);
                let want: &[f64] = if rise > 5. { &[5. - rise] } else { &[] };
                assert_eq!(left, want, "{rise}");
                let [w] = &used[..] else {
                    panic!("{rise}: {:?}", made.report.warnings)
                };
                let WarningKind::FaceUsedUp {
                    at,
                    after: Some(after),
                    clear: Some(clear),
                    others: 0,
                } = w.kind
                else {
                    panic!("{rise}: {w:?}")
                };
                assert_eq!(w.entity, Entity::Face(riser), "{rise}");
                assert!(
                    (after.mm() - 5.).abs() < 1e-8 && clear.mm() < 1e-8,
                    "{rise}"
                );
                for (got, want) in at.iter().zip([10., 10., 15.]) {
                    assert!((got.mm() - want).abs() < 1e-8, "{rise}: {at:?}");
                }
            }
            for (id, z) in [(lowest, z), (at(15.), 15.), (at(20.), 20.)] {
                let [f] = made.changes.faces.kept(id)[..] else {
                    panic!("{rise}: {id:?} is one face")
                };
                let f = made.body.face(f).unwrap();
                assert!(f.uses().all(|u| (u.start().point().z - z).abs() < 1e-8));
            }
        }
    }
}

#[test]
fn offset_the_island_inside_a_tilted_ring_groove() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(
        &frame(-11., -11.625, -9.5),
        [mm(22.), mm(23.25), mm(19.)],
        cx,
    )
    .unwrap()
    .body;
    let (s, c) = scx_num::fmath::sin_cos(0.06);
    let axes = Frame::new(
        Point3::new(1., 0., 9.),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let tool = scx_make::torus(&axes, mm(7.), mm(2.), cx).unwrap().body;
    let b = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let island = b
        .faces()
        .find(|f| {
            matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().z > 0.99)
                && f.loops().count() == 1
        })
        .unwrap()
        .id();
    let initial = valid(&b, cx);
    let moved = scx_local::move_faces(&b, &[island], Motion::Offset(mm(-0.5)), cx).unwrap();
    assert_eq!(moved.body.faces().len(), b.faces().len());
    let removed = initial - valid(&moved.body, cx);
    // Over this half millimetre the island contains a disk of radius 4.9
    // and lies inside a disk of radius 5.5.
    let area = |r: f64| 0.5 * core::f64::consts::PI * r * r;
    assert!((area(4.9)..area(5.5)).contains(&removed));
    let ids = moved.changes.faces.kept(island);
    assert_eq!(ids.len(), 1);
    let back = scx_local::move_faces(&moved.body, &ids, Motion::Offset(mm(0.5)), cx).unwrap();
    assert!((valid(&back.body, cx) - initial).abs() < 1e-6);
}

#[test]
fn tilting_one_lip_of_a_groove_extends_the_seam_on_the_same_side() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let block = scx_make::block(
        &frame(-11., -11.625, -9.25),
        [mm(22.), mm(23.25), mm(18.5)],
        cx,
    )
    .unwrap()
    .body;
    let (s, c) = scx_num::fmath::sin_cos(0.06);
    let axes = Frame::new(
        Point3::new(1., 0., 9.),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    )
    .unwrap();
    let tool = scx_make::torus(&axes, mm(7.), mm(2.), cx).unwrap().body;
    let b = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let cap = b
        .faces()
        .find(|f| {
            matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().z > 0.99)
                && f.loops().count() == 2
        })
        .unwrap()
        .id();
    let top = b.face(cap).unwrap().surface();
    let seam = b
        .edges()
        .find(|e| {
            let mut fins = e.fins();
            matches!((fins.next(), fins.next()),(Some(a),Some(b)) if a.face==b.face)
        })
        .unwrap();
    let [a, z] = seam.ends();
    let (outer, inner) = if b.vertex(a).unwrap().point().x > 8. {
        (a, z)
    } else {
        (z, a)
    };
    let fixed = b.vertex(inner).unwrap().point();
    let initial = valid(&b, cx);
    // The pivot lies between the two lips. One hit of the tilted
    // plane stays on the old seam, near its opposite end.
    for angle in [-0.01, 0.01] {
        let tilt = Affine::rotation(Point3::new(8., 0., 9.25), Vec3::Y, angle).unwrap();
        let target = top.transformed(&tilt).unwrap().0;
        let moved = scx_local::replace_faces(&b, &[(cap, target)], cx).unwrap();
        let body = &moved.body;
        valid(body, cx);
        assert_eq!(body.edges().len(), b.edges().len());
        let kept = moved.changes.vertices.kept(outer);
        let [id] = kept.as_slice() else {
            panic!("lost outer seam end")
        };
        let p = body.vertex(*id).unwrap().point();
        assert!(p.x > 9.9 && (p.z - 9.25) * angle < 0.);
        assert_eq!(body.vertex(inner).unwrap().point(), fixed);
        let back = scx_local::replace_faces(body, &[(cap, top.clone())], cx).unwrap();
        assert!((valid(&back.body, cx) - initial).abs() < 1e-6);
    }
}

#[test]
fn translating_a_recess_and_its_lip_past_a_side_wall() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = |by: Vec3, cx: &mut Cx<'_>| {
        let block = scx_make::block(
            &frame(-10.5, -11.875, -9.5),
            [mm(21.), mm(23.75), mm(19. + by.z)],
            cx,
        )
        .unwrap()
        .body;
        let tool = scx_make::sphere(&frame(6. + by.x, 5. + by.y, 8. + by.z), mm(7.), cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let b = stock(Vec3::new(0., 0., 0.), cx);
    let cap = b
        .faces()
        .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().z>0.99))
        .unwrap()
        .id();
    let ball = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().y>0.99))
        .unwrap();
    let by = Vec3::new(-0.5, 0.15, -0.25);
    let reference = stock(by, cx);
    let volume = valid(&reference, cx);
    for ids in [[cap, ball], [ball, cap]] {
        let before = cx.scratch.charged();
        let moved = direct::move_faces(&b, &ids, Motion::Translate(by), cx).unwrap();
        assert_eq!(moved.report.work, cx.scratch.charged() - before);
        no_tool(&moved.changes);
        assert_eq!(moved.changes.faces.kept(cap).len(), 2);
        assert_eq!(moved.changes.faces.kept(ball).len(), 1);
        let keep = moved.changes.faces.kept(wall.id());
        let [id] = keep.as_slice() else {
            panic!("lost stationary wall")
        };
        assert_eq!(moved.body.face(*id).unwrap().surface(), wall.surface());
        assert_eq!(moved.body.faces().len(), reference.faces().len());
        assert!((valid(&moved.body, cx) - volume).abs() < 1e-6);
        let next = direct::move_faces(&moved.body, &keep, Motion::Offset(mm(-0.1)), cx).unwrap();
        assert!(valid(&next.body, cx) < volume);
    }
}

/// Cut a square opening, optionally with a narrower opening in its path
/// or a second arm beyond the outside wall.
fn channel_stock(floor: f64, narrow: bool, fork: bool, cx: &mut Cx<'_>) -> Brep {
    let block = |x, y, z, w, h, t, cx: &mut Cx<'_>| {
        scx_make::block(&frame(x, y, z), [mm(w), mm(h), mm(t)], cx)
            .unwrap()
            .body
    };
    let cut = |b: &Brep, tool: &Brep, cx: &mut Cx<'_>| {
        scx_boolean::boolean(b, tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let mut b = block(0., 0., 0., if fork { 40. } else { 30. }, 20., 5., cx);
    if fork {
        b = cut(&b, &block(30., 3., -1., 6., 18., 8., cx), cx);
    }
    b = cut(&b, &block(8., 7., floor, 6., 6., 8., cx), cx);
    if narrow {
        b = cut(&b, &block(19., 8., -1., 4., 4., 8., cx), cx);
    }
    b
}

fn channel_wall(b: &Brep, axis: Vec3, at: f64) -> FaceId {
    b.faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let frame = p.frame();
            frame.z().as_vec().dot(axis).abs() > 0.99
                && ((frame.origin() - Point3::ORIGIN).dot(axis) - at).abs() < 1e-7
        })
        .unwrap()
        .id()
}

#[test]
fn a_pocket_wall_opens_the_side_it_comes_out_of() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for (floor, fork) in [(-1., false), (2., false), (-1., true)] {
        let b = channel_stock(floor, false, fork, cx);
        let wall = channel_wall(&b, Vec3::X, 14.);
        let far = fork.then(|| channel_wall(&b, Vec3::X, 36.));
        let depth = if floor < 0. { 5. } else { 3. };
        let start = valid(&b, cx);
        let zone = b.resolution().zone().mm();
        for travel in [15.99, 16. - zone / 2., 16., 16. + zone / 2., 17., 50.] {
            // Past the gap the push goes on into the second arm.
            if fork && travel > 22. {
                continue;
            }
            let made = direct::move_faces(&b, &[wall], Motion::Offset(mm(-travel)), cx).unwrap();
            let open = travel + zone >= 16.;
            let removed = 6. * depth * if open { 16. } else { travel };
            assert!((valid(&made.body, cx) - (start - removed)).abs() < 1e-7);
            assert_eq!(made.changes.faces.kept(wall).is_empty(), open);
            if let Some(f) = far {
                assert_eq!(made.changes.faces.kept(f), [f]);
            }
            no_tool(&made.changes);
            if open && travel > 16.5 {
                let saved = scx_record::write_text(&made.body).unwrap();
                let slot =
                    scx_record::read_text(&saved, &doc, scx_record::Limits::default()).unwrap();
                let flank = channel_wall(&slot, Vec3::Y, 7.);
                let wider =
                    direct::move_faces(&slot, &[flank], Motion::Offset(mm(-1.)), cx).unwrap();
                assert!((valid(&wider.body, cx) - (start - removed - 22. * depth)).abs() < 1e-7);
            }
        }
    }
}

#[test]
fn a_pocket_wall_can_split_rejoin_and_open_in_one_move() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = channel_stock(-1., true, false, cx);
    let wall = channel_wall(&b, Vec3::X, 14.);
    let plan = direct::prepare(&b, &[wall], cx).unwrap();
    for (travel, pieces, volume) in [
        (5., 2, 2590.),
        (6., 2, 2580.),
        (9., 1, 2550.),
        (10., 1, 2520.),
        (16., 0, 2340.),
        (40., 0, 2340.),
        (1., 1, 2710.),
    ] {
        let made = plan.apply(Motion::Offset(mm(-travel)), cx).unwrap();
        assert_eq!(made.changes.faces.kept(wall).len(), pieces);
        assert!((valid(&made.body, cx) - volume).abs() < 1e-7);
        no_tool(&made.changes);
    }
}

#[test]
fn a_pocket_crosses_a_round_opening_before_the_outside_wall() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = channel_stock(-1., false, false, cx);
    let tool = scx_make::cylinder(&frame(20., 10., -1.), mm(1.), mm(7.), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let wall = channel_wall(&b, Vec3::X, 14.);
    let bore_volume = 5. * core::f64::consts::PI;
    for (travel, pieces, volume) in [
        (4., 1, 2700. - bore_volume),
        (6., 2, 2640. - 0.5 * bore_volume),
        (8., 1, 2580.),
        (20., 0, 2340.),
    ] {
        let made = direct::move_faces(&b, &[wall], Motion::Offset(mm(-travel)), cx).unwrap();
        assert_eq!(made.changes.faces.kept(wall).len(), pieces);
        assert!((valid(&made.body, cx) - volume).abs() < 1e-7);
        no_tool(&made.changes);
    }
}

/// The wall at x = 14 of `b`, whether it is held as a plane or a net.
fn wall_at_14(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            f.uses()
                .all(|u| (u.start().point().x - 14.).abs() < b.resolution().zone().mm())
        })
        .unwrap()
        .id()
}

/// `wall` pushed into the stock by each distance, under both proof modes: how many pieces it is
/// in, the lumps and the volume. Offset Face gives the same.
fn pushed(b: &Brep, wall: FaceId, by: &[(f64, usize, usize, f64)]) {
    let doc = Document::default();
    for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
        let settings = scx_brep::op::Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &scx_brep::op::NoTrace);
        for &(by, pieces, lumps, volume) in by {
            let what = format!("{proofs:?}, {by}");
            let moved = direct::move_faces(b, &[wall], Motion::Offset(mm(-by)), cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let asks = [(wall, mm(-by))];
            let offset = scx_offset::offset_faces(b, &asks, scx_offset::Join::Extend, cx)
                .unwrap_or_else(|e| panic!("offset, {what}: {e:?}"));
            for (body, changes) in [
                (&moved.body, &moved.changes),
                (&offset.body, &offset.changes),
            ] {
                let got = valid(body, cx);
                assert!((got - volume).abs() < 1e-6, "{what}: {got} for {volume}");
                assert_eq!(changes.faces.kept(wall).len(), pieces, "{what}");
                assert_eq!(body.lumps().count(), lumps, "{what}");
            }
        }
    }
}

/// The distance asked for holds across a gap: a slot in the way does not decide where the push
/// ends. The arm beyond it, 36 to 40, is part of the same lump and is cut like the stock before
/// the gap; cut through, it leaves two lumps.
#[test]
fn a_pocket_wall_pushed_on_past_a_gap_cuts_the_arm_beyond_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = channel_stock(-1., false, true, cx);
    let start = 3310.;
    assert!((valid(&b, cx) - start).abs() < 1e-7);
    let open = start - 6. * 5. * 16.;
    // The same with every face a net, which is read as its plane (row PF8453).
    let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for b in [&b, &nets] {
        pushed(
            b,
            wall_at_14(b),
            &[
                (17., 0, 1, open),
                // Flush with the arm.
                (22., 1, 1, open),
                (23., 1, 1, open - 6. * 5.),
                (26., 0, 2, open - 6. * 5. * 4.),
                (50., 0, 2, open - 6. * 5. * 4.),
            ],
        );
    }
}

/// The outside wall leans by 1 in 5, or is round. The push takes what lies between the wall and
/// the outside: the lean leaves the wall in part from 16 on and is passed at 17, and the round
/// end at 26.
#[test]
fn a_pocket_wall_opens_through_a_leaning_or_a_round_side() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let made = |at: Frame, size: [f64; 3], cx: &mut Cx<'_>| {
        scx_make::block(&at, size.map(mm), cx).unwrap().body
    };
    let both =
        |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| scx_boolean::boolean(a, b, op, cx).unwrap().body;
    let (less, plus) = (
        scx_boolean::BooleanOp::Subtract,
        scx_boolean::BooleanOp::Union,
    );
    // The stock past x = 30 + z / 5 is taken off.
    let lean = Frame::new(Point3::new(29., -1., -5.), Vec3::new(5., 0., -1.), Vec3::Y).unwrap();
    let lean = made(lean, [24., 20., 20.], cx);
    let lean = both(
        &made(frame(0., 0., 0.), [40., 20., 5.], cx),
        &lean,
        less,
        cx,
    );
    let disc = scx_make::cylinder(&frame(30., 10., 0.), mm(10.), mm(5.), cx)
        .unwrap()
        .body;
    let round = both(
        &made(frame(0., 0., 0.), [30., 20., 5.], cx),
        &disc,
        plus,
        cx,
    );
    // From x = 14 to the arc over 7 < y < 13.
    let to_arc = 6. * 16. + 3. * 91_f64.sqrt() + 100. * scx_num::fmath::asin(0.3);
    for floor in [0., 2.] {
        let hole = made(frame(8., 7., floor - (1. - floor / 2.)), [6., 6., 8.], cx);
        let depth = 5. - floor;
        let b = both(&lean, &hole, less, cx);
        // The mean over the depth of how far the outside is from the wall, 16 + z / 5.
        let leaning = 16. + (5. + floor) / 10.;
        // At 16.5 the wall stands above z = 2.5 alone.
        let under = 2.5 - floor;
        let half = 6. * (16.5 * depth - under * under / 10.);
        let start = 5. * 20. * 30.5 - 36. * depth;
        pushed(
            &b,
            wall_at_14(&b),
            &[
                (15., 1, 1, start - 6. * 15. * depth),
                (16.5, 1, 1, start - half),
                (17., 0, 1, start - 6. * leaning * depth),
                (25., 0, 1, start - 6. * leaning * depth),
            ],
        );
        let b = both(&round, &hole, less, cx);
        let start = 5. * (600. + 50. * core::f64::consts::PI) - 36. * depth;
        pushed(
            &b,
            wall_at_14(&b),
            &[
                (25., 1, 1, start - 6. * 25. * depth),
                (26., 0, 1, start - to_arc * depth),
                (40., 0, 1, start - to_arc * depth),
            ],
        );
    }
}

/// Every face held as a NURBS net. With promotion off no net may be read as a plane: the direct
/// move says that it cannot tell, and no body is made.
#[test]
fn a_pocket_wall_of_nets_opens_where_it_may_be_read_as_a_plane() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for (floor, narrow, open) in [(-1., false, 2340.), (2., false, 2604.), (-1., true, 2340.)] {
        let b = channel_stock(floor, narrow, false, cx);
        let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let wall = wall_at_14(&b);
        pushed(&b, wall, &[(16., 0, 1, open), (50., 0, 1, open)]);
        let settings = cx.settings.with_geometry_promotion_disabled(true);
        let mut plain = Cx::new(&doc, &settings, cx.scratch, cx.stop, cx.trace);
        for by in [16., 50.] {
            let refused = direct::move_faces(&b, &[wall], Motion::Offset(mm(-by)), &mut plain)
                .map(|made| made.body.faces().len());
            assert!(
                matches!(
                    &refused,
                    Err(scx_offset::OffsetError::Local(
                        scx_local::LocalError::Refused(scx_local::LocalRefusal::Move(
                            scx_local::MoveRefusal::PassesAsNet { .. }
                        ))
                    ))
                ),
                "{by}: {refused:?}"
            );
        }
    }
}

/// A wall the push left in one piece or two is still the wall that was picked, also in a body
/// saved and read again, and goes back.
#[test]
fn a_pushed_pocket_wall_goes_back() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for (narrow, by, back, pieces, volume) in
        [(false, 15.99, 15.99, 1, 2820.), (true, 6., 5., 2, 2630.)]
    {
        let b = channel_stock(-1., narrow, false, cx);
        let made = direct::move_faces(&b, &[wall_at_14(&b)], Motion::Offset(mm(-by)), cx).unwrap();
        let kept = made.changes.faces.kept(wall_at_14(&b));
        assert_eq!(kept.len(), pieces);
        let saved = scx_record::write_text(&made.body).unwrap();
        let read = scx_record::read_text(&saved, &doc, scx_record::Limits::default()).unwrap();
        for body in [&made.body, &read] {
            let again = direct::move_faces(body, &kept, Motion::Offset(mm(back)), cx).unwrap();
            assert!((valid(&again.body, cx) - volume).abs() < 1e-7);
            for &f in &kept {
                assert_eq!(again.changes.faces.kept(f), [f]);
            }
        }
    }
}

/// The remaining arc at the end of the round disappears when the
/// bevel reaches its other tangent rail. Both directions are editable
/// even if the contact itself was committed.
#[test]
fn a_bevel_can_pass_the_end_of_a_round_and_return() {
    let mut plain = PlainCx::new();
    let doc = Document::default();
    let cx = &mut plain.cx(&doc);
    let base = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
        .unwrap()
        .body;
    let find = |b: &Brep, test: fn(Point3) -> bool| {
        b.edges()
            .find(|e| [e.start(), e.end()].iter().all(|v| test(v.point())))
            .unwrap()
            .id()
    };
    let id = find(&base, |p| p.y.abs() < 1e-7 && (p.z - 20.).abs() < 1e-7);
    let round = scx_blend::blend(
        &base,
        &[BlendAsk {
            edges: vec![id],
            size: Size::Radius(mm(2.)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let edge = find(&round, |p| p.x.abs() < 1e-7 && (p.z - 20.).abs() < 1e-7);
    let bevel = |d: f64, cx: &mut Cx<'_>| {
        scx_blend::blend(
            &round,
            &[BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(d))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let mut b = bevel(1., cx);
    let pick = |b: &Brep| {
        b.faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let n = p.frame().z().as_vec();
                n.x.abs() > 0.6 && n.z.abs() > 0.6
            })
            .unwrap()
            .id()
    };
    let mut id = pick(&b);
    let compare = |out: &Brep, wanted: &Brep, cx: &mut Cx<'_>| {
        assert!((valid(out, cx) - valid(wanted, cx)).abs() < 1e-6);
        assert_eq!(out.faces().len(), wanted.faces().len());
        assert_eq!(out.edges().len(), wanted.edges().len());
        assert_eq!(out.vertices().len(), wanted.vertices().len());
        for v in wanted.vertices() {
            assert!(
                out.vertices()
                    .any(|w| (w.point() - v.point()).length() < doc.resolution().zone().mm())
            );
        }
    };

    // The same plane crosses the tall post far from the picked edge.
    // Compare with growing the bevel before adding the post.
    let post = scx_make::block(&frame(4., 5., 19.), [mm(3.), mm(4.), mm(7.)], cx)
        .unwrap()
        .body;
    let add = |a: &Brep, cx: &mut Cx<'_>| {
        scx_boolean::boolean(a, &post, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    };
    let stock = add(&b, cx);
    let picked = pick(&stock);
    let distance = std::f64::consts::SQRT_2;
    let grown = direct::move_faces(&stock, &[picked], Motion::Offset(mm(-distance)), cx).unwrap();
    no_tool(&grown.changes);
    let target = add(&bevel(3., cx), cx);
    let kept = grown.changes.faces.kept(picked);
    let [next] = kept.as_slice() else {
        panic!("lost bevel")
    };
    let back = direct::move_faces(&grown.body, &[*next], Motion::Offset(mm(distance)), cx).unwrap();
    no_tool(&back.changes);
    compare(&grown.body, &target, cx);
    compare(&back.body, &stock, cx);

    // Link the post to a second foot above the cut. There is only
    // one connected offcut, but removing it would shorten both feet.
    let mut arch = stock;
    for (x, z, w, h) in [(1.5, 19., 0.75, 7.5), (1.5, 25.5, 4., 1.)] {
        let leg = scx_make::block(&frame(x, 5., z), [mm(w), mm(4.), mm(h)], cx)
            .unwrap()
            .body;
        arch = scx_boolean::boolean(&arch, &leg, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
    }
    let arched = valid(&arch, cx);
    // At the round's end both feet stay whole, and the near one stands out over the bevel.
    let there = direct::move_faces(
        &arch,
        &[pick(&arch)],
        Motion::Offset(mm(-0.5 * distance)),
        cx,
    )
    .unwrap();
    no_tool(&there.changes);
    let gone = valid(&b, cx) - valid(&bevel(2., cx), cx);
    assert!((arched - gone - valid(&there.body, cx)).abs() < 1e-6);
    // Past it the piece to cut off holds both.
    assert!(matches!(
        direct::move_faces(&arch, &[pick(&arch)], Motion::Offset(mm(-distance)), cx),
        Err(scx_offset::OffsetError::Unsupported(
            scx_offset::OffsetUnsupported::TopologyChanges { .. }
        ))
    ));

    let mut from = 1.;
    for to in [1.999, 2., 3., 1.5, 5., 2., 1.] {
        let distance = (from - to) * std::f64::consts::FRAC_1_SQRT_2;
        let edit = direct::move_faces(&b, &[id], Motion::Offset(mm(distance)), cx).unwrap();
        let kept = edit.changes.faces.kept(id);
        let [next] = kept.as_slice() else {
            panic!("lost the bevel at {to}")
        };
        no_tool(&edit.changes);
        id = *next;
        b = edit.body;
        let target = bevel(to, cx);
        compare(&b, &target, cx);
        from = to;
    }
}

/// The far plane x = 21 touches the small end of a cone and the
/// cylindrical part of a countersink. At a spherical opening it
/// touches two rims at once. Compare both operations with the same cut
/// either side and insist on the requested plane, including at contact.
#[test]
fn a_pocket_opens_exact_rim_contacts() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = channel_stock(-1., false, false, cx);
    let cut = |b: &Brep, t: &Brep, cx: &mut Cx<'_>| {
        scx_boolean::boolean(b, t, scx_boolean::BooleanOp::Subtract, cx).unwrap()
    };
    let at = frame(22., 10., -1.);
    let bored = cut(
        &stock,
        &scx_make::cylinder(&at, mm(1.), mm(7.), cx).unwrap().body,
        cx,
    )
    .body;
    let sink = scx_make::cone(&frame(22., 10., 2.), [mm(0.5), mm(2.5)], mm(4.), cx)
        .unwrap()
        .body;
    let sphere = scx_make::sphere(&frame(22., 10., 2.5), mm(3.), cx)
        .unwrap()
        .body;
    let cone = scx_make::cone(&at, [mm(0.8), mm(2.2)], mm(7.), cx)
        .unwrap()
        .body;
    for (input, d) in [
        (cut(&bored, &sink, cx).body, 7.),
        (
            cut(&stock, &sphere, cx).body,
            8. - scx_num::vector3d::sqrt(9. - 2.5 * 2.5),
        ),
        (cut(&stock, &cone, cx).body, 7.),
    ] {
        let old = channel_wall(&input, Vec3::X, 14.);
        let plan = direct::prepare(&input, &[old], cx).unwrap();
        let mut previous = f64::INFINITY;
        for travel in [d - 0.001, d, d + 0.001] {
            let out = plan.apply(Motion::Offset(mm(-travel)), cx).unwrap();
            let volume = valid(&out.body, cx);
            no_tool(&out.changes);
            let kept = out.changes.faces.kept(old);
            assert!(!kept.is_empty());
            for id in kept {
                let Surface::Plane(s) = out.body.face(id).unwrap().surface() else {
                    panic!("missing tool plane")
                };
                assert!((s.frame().origin().x - 14. - travel).abs() < 1e-10);
            }
            let swept = scx_make::block(&frame(14., 7., 0.), [mm(travel), mm(6.), mm(5.)], cx)
                .unwrap()
                .body;
            let fixed = cut(&input, &swept, cx);
            assert!((valid(&fixed.body, cx) - volume).abs() < 1e-7);
            assert!(volume < previous);
            previous = volume;
            if travel.to_bits() == d.to_bits() {
                for result in [&out.body, &fixed.body] {
                    assert!(
                        result
                            .removed()
                            .iter()
                            .any(|r| r.how == scx_brep::op::Removal::Opened && r.bound < 1e-3)
                    );
                    let text = scx_record::write_text(result).unwrap();
                    let read =
                        scx_record::read_text(&text, &doc, scx_record::Limits::default()).unwrap();
                    assert!((valid(&read, cx) - volume).abs() < 1e-7);
                }
            }
        }
    }
}

#[test]
fn a_pocket_stays_open_at_a_bore_that_consumes_the_whole_wall() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = channel_stock(-1., false, false, cx);
    let tool = scx_make::cylinder(&frame(22., 10., -1.), mm(4.), mm(7.), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&stock, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let old = channel_wall(&b, Vec3::X, 14.);
    let far = channel_wall(&b, Vec3::X, 30.);
    let plan = direct::prepare(&b, &[old], cx).unwrap();
    let mut volume = None;
    for d in [5.5, 6., 8.] {
        let result = plan.apply(Motion::Offset(mm(-d)), cx).unwrap();
        let v = valid(&result.body, cx);
        assert!((v - *volume.get_or_insert(v)).abs() < 1e-7);
        assert!(result.changes.faces.kept(old).is_empty());
        assert_eq!(result.changes.faces.kept(far), [far]);
        no_tool(&result.changes);
    }
    // A fixed extrusion cuts the stock beyond the bore too.
    let cutter = scx_make::block(&frame(14., 7., 0.), [mm(18.), mm(6.), mm(5.)], cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&b, &cutter, scx_boolean::BooleanOp::Subtract, cx).unwrap();
    assert!(valid(&cut.body, cx) < volume.unwrap() - 100.);
}

#[test]
fn a_pocket_does_not_return_a_pinched_vertex_at_the_end_of_a_cone() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let stock = channel_stock(-1., false, false, cx);
    let cone = scx_make::cone(&frame(22., 10., -1.), [mm(0.8), mm(2.2)], mm(7.), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&stock, &cone, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let old = channel_wall(&b, Vec3::X, 14.);
    let plan = direct::prepare(&b, &[old], cx).unwrap();
    for d in [6.999, 7., 7.001] {
        let result = plan.apply(Motion::Offset(mm(-d)), cx);
        if (d - 7.).abs() < f64::EPSILON && result.is_err() {
            continue;
        }
        let out = result.unwrap();
        valid(&out.body, cx);
        no_tool(&out.changes);
    }
}

/// The pocket of [`channel_stock`] with its wall pushed in to `x`, and an opening of `round` in
/// its way at x = 22: what a first push leaves, cut whole.
fn split_wall(tool: &Brep, x: f64, cx: &mut Cx<'_>) -> Brep {
    let base = channel_stock(-1., false, false, cx);
    let cut = |b: &Brep, tool: &Brep, cx: &mut Cx<'_>| {
        scx_boolean::boolean(b, tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let b = cut(&base, tool, cx);
    let more = scx_make::block(&frame(13., 7., -1.), [mm(x - 13.), mm(6.), mm(7.)], cx)
        .unwrap()
        .body;
    cut(&b, &more, cx)
}

/// The faces of `b` that lie at `x`, planes or nets.
fn walls_at(b: &Brep, x: f64) -> Vec<FaceId> {
    let zone = b.resolution().zone().mm();
    let on = |p: Point3| (p.x - x).abs() < zone;
    b.faces()
        .filter(|f| {
            f.uses().all(|u| match u.edge().shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    on(u.start().point()) && on(curve.point(interval.mid()))
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// A bore of radius 4 leaves two slivers of a pocket's wall, each between the pocket's side and
/// the bore. Pushed on, a sliver closes 0.254 on, where the bore comes to that side, and its plane
/// meets both again past the bore's middle: a body closed there has the bore's flanks filled up,
/// and a push into the stock adds material (row PF8431). It is refused by name.
#[test]
fn a_sliver_beside_a_bore_does_not_come_back_on_the_far_side() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let bore = scx_make::cylinder(&frame(22., 10., -1.), mm(4.), mm(7.), cx)
        .unwrap()
        .body;
    let plain = split_wall(&bore, 19.1, cx);
    let nets = scx_bodyq::nurbs_twin(&plain, &[]).unwrap().body;
    for (b, what) in [(&plain, "plain"), (&nets, "nets")] {
        let before = valid(b, cx);
        let slivers = walls_at(b, 19.1);
        assert_eq!(slivers.len(), 2, "{what}");
        for picks in [&slivers[..], &slivers[..1], &slivers[1..]] {
            // Before it closes the sliver runs on, and takes stock away.
            for d in [0.1, 0.2] {
                let made = direct::move_faces(b, picks, Motion::Offset(mm(-d)), cx).unwrap();
                let v = valid(&made.body, cx);
                assert!(v < before, "{what}, {d}: {v} for {before}");
            }
            for d in [0.5, 3., 5.5, 5.6, 6., 6.5, 9.] {
                let n = picks.len();
                let moved = direct::move_faces(b, picks, Motion::Offset(mm(-d)), cx)
                    .map(|m| valid(&m.body, cx));
                assert!(moved.is_err(), "{what}, {n}, {d}: {moved:?} for {before}");
                let asks: Vec<_> = picks.iter().map(|&f| (f, mm(-d))).collect();
                let offset = scx_offset::offset_faces(b, &asks, scx_offset::Join::Extend, cx)
                    .map(|m| valid(&m.body, cx));
                assert!(offset.is_err(), "{what}, {n}, {d}: {offset:?} for {before}");
            }
        }
    }
}

/// The rest of what pull request #412 asks: past an opening that takes the wall whole the push
/// goes on by the distance asked for, and past a landing it met it keeps the width picked (D129).
#[test]
fn a_pocket_wall_pushed_past_an_opening_keeps_its_width_and_distance() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let base = channel_stock(-1., false, false, cx);
    let cut = |tool: &Brep, cx: &mut Cx<'_>| {
        scx_boolean::boolean(&base, tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let bore = scx_make::cylinder(&frame(22., 10., -1.), mm(4.), mm(7.), cx)
        .unwrap()
        .body;
    // The part of the bore between the pocket's sides, 3 off its axis.
    let within = 2. * (3. * 7_f64.sqrt() + 16. * scx_num::fmath::asin(0.75));
    let start = 2820. - 80. * core::f64::consts::PI;
    let b = cut(&bore, cx);
    pushed(
        &b,
        wall_at_14(&b),
        &[
            (8., 0, 1, start - 5. * (48. - within / 2.)),
            (14., 1, 1, start - 5. * (84. - within)),
            (16., 0, 1, start - 5. * (96. - within)),
            (30., 0, 1, start - 5. * (96. - within)),
        ],
    );
    // An opening from the pocket's middle line out past its side, 19 to 25.
    let wide = scx_make::block(&frame(19., 10., -1.), [mm(6.), mm(6.), mm(7.)], cx)
        .unwrap()
        .body;
    let b = cut(&wide, cx);
    pushed(
        &b,
        wall_at_14(&b),
        &[
            (8., 1, 1, 2445.),
            (11., 1, 1, 2400.),
            (12., 1, 1, 2370.),
            (16., 0, 1, 2250.),
        ],
    );
}

/// A slot 4 wide leaves a pocket's wall in two strips of 1. Picked again, together or alone, each
/// cuts its own strip by the distance asked for, past the slot's end and out through the plate, and
/// the stock between them that nobody picked stays: at the end as a piece of its own (row PF8425).
#[test]
fn the_pieces_of_a_split_wall_each_cut_their_own_strip() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = channel_stock(-1., true, false, cx);
    let wall = wall_at_14(&b);
    let first = direct::move_faces(&b, &[wall], Motion::Offset(mm(-8.)), cx).unwrap();
    let start = 2560.;
    assert!((valid(&first.body, cx) - start).abs() < 1e-7);
    let saved = scx_record::write_text(&first.body).unwrap();
    let read = scx_record::read_text(&saved, &doc, scx_record::Limits::default()).unwrap();
    let nets = scx_bodyq::nurbs_twin(&first.body, &[]).unwrap().body;
    for (b, what) in [(&first.body, "made"), (&read, "read"), (&nets, "nets")] {
        let [one, two] = walls_at(b, 22.)[..] else {
            panic!("{what}: two strips");
        };
        for picks in [&[one, two][..], &[two, one], &[one], &[two]] {
            // Flush with the slot's end at 1, and through the outside at 8.
            for d in [0.5_f64, 1., 1.5, 6., 7.9, 8., 9.] {
                let tag = format!("{what}, {} picked, {d}", picks.len());
                let volume = start - 5. * d.min(8.) * picks.len() as f64;
                let lumps = if d >= 8. && picks.len() == 2 { 2 } else { 1 };
                let moved = direct::move_faces(b, picks, Motion::Offset(mm(-d)), cx)
                    .unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                let asks: Vec<_> = picks.iter().map(|&f| (f, mm(-d))).collect();
                let offset = scx_offset::offset_faces(b, &asks, scx_offset::Join::Extend, cx)
                    .unwrap_or_else(|e| panic!("offset, {tag}: {e:?}"));
                for (body, changes) in [
                    (&moved.body, &moved.changes),
                    (&offset.body, &offset.changes),
                ] {
                    let got = valid(body, cx);
                    assert!((got - volume).abs() < 1e-6, "{tag}: {got} for {volume}");
                    assert_eq!(body.lumps().count(), lumps, "{tag}");
                    for &f in picks {
                        assert_eq!(changes.faces.kept(f).is_empty(), d >= 8., "{tag}");
                    }
                }
            }
        }
    }
}

/// A bevel or a second round on the arc at the end of a round uses
/// that cylinder as one support. Moving the floor carries both.
#[test]
fn a_blend_on_a_round_follows_the_floor_of_a_notch() {
    let mut plain = PlainCx::new();
    let doc = Document::default();
    let cx = &mut plain.cx(&doc);
    let base = scx_make::block(&Frame::WORLD, [mm(20.); 3], cx)
        .unwrap()
        .body;
    let blank_at = |lean: f64, y: f64, cx: &mut Cx<'_>| {
        let at = Frame::new(
            Point3::new(12., y, -2.),
            Vec3::new(-lean, 0., 1.),
            Vec3::new(1., 0., lean),
        )
        .unwrap();
        let tool = scx_make::block(&at, [mm(25.); 3], cx).unwrap().body;
        scx_boolean::boolean(&base, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    for (lean, section, by) in [
        (0.06, Section::Chord, Motion::Offset(mm(0.125))),
        (
            0.06,
            Section::Circle,
            Motion::Rotate {
                point: Point3::new(12., 12., 0.),
                axis: Vec3::Y.normalized().unwrap(),
                angle: 0.025,
            },
        ),
        (
            0.,
            Section::Chord,
            Motion::Rotate {
                point: Point3::new(12., 12., 0.),
                axis: Vec3::Y.normalized().unwrap(),
                angle: -0.025,
            },
        ),
    ] {
        let blank = blank_at(lean, 12., cx);
        let floor = blank
            .faces()
            .find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                p.frame().z().as_vec().z.abs() > 0.99 && p.frame().origin().z.abs() < 1e-8
            })
            .unwrap()
            .id();
        let dress = |b: &Brep, size: Size, y: f64, cx: &mut Cx<'_>| {
            let put = |b: &Brep, id: EdgeId, size, section, cx: &mut Cx<'_>| {
                let ask = BlendAsk {
                    edges: vec![id],
                    size,
                    section,
                };
                scx_blend::blend(b, &[ask], cx).unwrap().done.body
            };
            let edge = b
                .face(floor)
                .unwrap()
                .uses()
                .map(scx_brep::Use::edge)
                .find(|e| {
                    [e.start(), e.end()]
                        .iter()
                        .all(|v| (v.point().y - y).abs() < 1e-8)
                })
                .unwrap()
                .id();
            let round = put(b, edge, Size::Radius(mm(0.15)), Section::Circle, cx);
            let arc = round
                .edges()
                .find(|e| {
                    [e.start(), e.end()]
                        .iter()
                        .all(|v| (v.point() - Point3::new(12., y, 0.)).length() < 0.5)
                })
                .unwrap()
                .id();

            put(&round, arc, size, section, cx)
        };
        let ask = if section == Section::Chord {
            Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.1)))
        } else {
            Size::Radius(mm(0.025))
        };
        let before = dress(&blank, ask.clone(), 12., cx);
        let expected = if lean == 0. {
            Size::Radius(mm(0.1))
        } else {
            ask
        };
        let shifted = direct::move_faces(&blank, &[floor], by, cx).unwrap();
        let reference = dress(&shifted.body, expected, 12., cx);
        let edit = direct::move_faces(&before, &[floor], by, cx).unwrap();
        let result = &edit.body;
        assert!((valid(result, cx) - valid(&reference, cx)).abs() < 1e-6);
        assert_eq!(result.faces().len(), reference.faces().len());
        assert_eq!(result.edges().len(), reference.edges().len());
        assert_eq!(result.vertices().len(), reference.vertices().len());
        for v in reference.vertices() {
            assert!(
                result
                    .vertices()
                    .any(|w| (w.point() - v.point()).length() < doc.resolution().zone().mm())
            );
        }
        for f in before.faces().filter(|f| {
            matches!(
                f.surface(),
                Surface::Cylinder(_) | Surface::Procedural(_) | Surface::Cone(_)
            )
        }) {
            let ids = edit.changes.faces.kept(f.id());
            let [id] = ids.as_slice() else {
                panic!("lost blend {:?}", f.id())
            };
            let new = result.face(*id).unwrap();
            if matches!(f.surface(), Surface::Cylinder(_)) {
                assert!(matches!(new.surface(), Surface::Cylinder(_)));
            } else {
                assert!(matches!(new.surface(), Surface::Procedural(_)));
            }
        }
        no_tool(&edit.changes);
        // A named straight bevel stops on the other end of the same
        // round. Both ends need the round to exist before trimming.
        if lean > 0. && section == Section::Circle {
            let far = |b: &Brep, y: f64, cx: &mut Cx<'_>| {
                let edge = b
                    .edges()
                    .find(|e| {
                        [e.start(), e.end()].iter().all(|v| {
                            let p = v.point();
                            (p.x - 20.).abs() < 1e-7 && (p.y - y).abs() < 1e-7
                        })
                    })
                    .unwrap()
                    .id();
                let ask = BlendAsk {
                    edges: vec![edge],
                    size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.1))),
                    section: Section::Chord,
                };
                scx_blend::blend(b, &[ask], cx).unwrap().done.body
            };
            let stock = far(&before, 12., cx);
            let wall = stock
                .faces()
                .find(|f| {
                    let Surface::Plane(p) = f.surface() else {
                        return false;
                    };
                    p.frame().z().as_vec().y.abs() > 0.99
                        && (p.frame().origin().y - 12.).abs() < 1e-7
                })
                .unwrap()
                .id();
            let named = stock
                .faces()
                .find(|f| {
                    let Surface::Plane(p) = f.surface() else {
                        return false;
                    };
                    let n = p.frame().z().as_vec();
                    n.x.abs() > 0.6 && n.y.abs() > 0.6
                })
                .unwrap()
                .id();
            let drag = direct::prepare_with_chamfers(&stock, &[wall], &[named], cx).unwrap();
            let done = drag.apply(Motion::Offset(mm(0.1)), cx).unwrap();
            let next = dress(&blank_at(lean, 12.1, cx), Size::Radius(mm(0.025)), 12.1, cx);
            let fresh = far(&next, 12.1, cx);
            no_tool(&done.changes);
            assert_eq!(done.changes.faces.kept(named).len(), 1);
            assert_eq!(done.body.faces().len(), fresh.faces().len());
            assert!((valid(&done.body, cx) - valid(&fresh, cx)).abs() < 1e-6);
            for v in fresh.vertices() {
                assert!(
                    done.body
                        .vertices()
                        .any(|w| (w.point() - v.point()).length() < doc.resolution().zone().mm())
                );
            }
        }
        // The cone became a procedural chord. On returning to the
        // right angle it must recover the original setback.
        if lean == 0.
            && let Motion::Rotate { point, axis, angle } = by
        {
            let back = direct::move_faces(
                result,
                &[floor],
                Motion::Rotate {
                    point,
                    axis,
                    angle: -angle,
                },
                cx,
            )
            .unwrap();
            assert!((valid(&back.body, cx) - valid(&before, cx)).abs() < 1e-6);
            for v in before.vertices() {
                assert!(
                    back.body
                        .vertices()
                        .any(|w| (w.point() - v.point()).length() < doc.resolution().zone().mm())
                );
            }
        }
    }
}

#[test]
fn a_clipped_bar_regains_both_complete_rims() {
    bar::in_both(|cx| {
        let stock = scx_make::cylinder(&frame(0., 0., -3.), mm(10.), mm(6.), cx).unwrap();
        let cap = stock.faces.top;
        let turn = |angle| Motion::Rotate {
            point: Point3::new(0., 0., 3.),
            axis: Vec3::X.normalized().unwrap(),
            angle,
        };
        for slope in [0.6_f64, 0.78, -0.9] {
            let a = scx_num::fmath::atan(slope);
            let cut = direct::move_faces(&stock.body, &[cap], turn(a), cx).unwrap();
            let picked = cut.changes.faces.kept(cap);
            assert_eq!(picked.len(), 1);
            let back = direct::move_faces(&cut.body, &picked, turn(-a), cx).unwrap();
            no_tool(&back.changes);
            assert_eq!(back.changes.faces.kept(picked[0]), picked);
            for f in cut.body.faces() {
                assert_eq!(back.changes.faces.kept(f.id()).len(), 1);
            }
            assert_eq!(back.body.faces().len(), 3);
            assert_eq!(back.body.edges().len(), 3);
            assert_eq!(back.body.vertices().len(), 2);
            assert!((valid(&back.body, cx) - 600. * core::f64::consts::PI).abs() < 1e-6);
            let again = direct::move_faces(&back.body, &picked, turn(a), cx).unwrap();
            assert!((valid(&again.body, cx) - valid(&cut.body, cx)).abs() < 1e-6);
        }
    });
}

#[test]
fn both_bar_ends_part_on_a_common_slope_in_either_order() {
    bar::in_both(|cx| {
        let stock = scx_make::cylinder(&frame(0., 0., -3.), mm(10.), mm(6.), cx).unwrap();
        let tilted = |id, z, angle| {
            let a = Affine::rotation(Point3::new(0., 0., z), Vec3::Y, angle).unwrap();
            stock
                .body
                .face(id)
                .unwrap()
                .surface()
                .transformed(&a)
                .unwrap()
                .0
        };
        let (t, b) = (stock.faces.top, stock.faces.bottom);
        let ask = [(t, tilted(t, 3., 0.5)), (b, tilted(b, -3., -0.5))];
        let cut = direct::replace_faces(&stock.body, &ask, cx).unwrap();
        let mut back = [
            (cut.changes.faces.kept(t)[0], tilted(t, 3., 0.45)),
            (cut.changes.faces.kept(b)[0], tilted(b, -3., 0.45)),
        ];
        for _ in 0..2 {
            let out = direct::replace_faces(&cut.body, &back, cx).unwrap();
            no_tool(&out.changes);
            assert_eq!(out.body.faces().len(), 3);
            assert!((valid(&out.body, cx) - 600. * core::f64::consts::PI).abs() < 1e-6);
            back.reverse();
        }
    });
}

/// The last chamfer ends on a round which itself sits on the first
/// chamfer. Moving both side walls must keep all three in that order.
#[test]
fn a_round_on_a_chamfer_can_support_a_second_chamfer() {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let edge = |body: &Brep, test: &dyn Fn(Point3) -> bool| {
        body.edges()
            .find(|e| [e.start(), e.end()].iter().all(|v| test(v.point())))
            .unwrap()
            .id()
    };
    let dress = |s: f64, d: f64, cx: &mut Cx<'_>| {
        let b = scx_make::block(&frame(s, s, 0.), [mm(20. - s), mm(20. - s), mm(20.)], cx)
            .unwrap()
            .body;
        let bevel = |x| Size::Chamfer(scx_blend::Chamfer::Equal(mm(x)));
        let put = |b: &Brep, id, size, section, cx: &mut Cx<'_>| {
            scx_blend::blend(
                b,
                &[BlendAsk {
                    edges: vec![id],
                    size,
                    section,
                }],
                cx,
            )
            .unwrap()
            .done
            .body
        };
        let id = edge(&b, &|p| (p.x - s).abs() < 1e-7 && (p.z - 20.).abs() < 1e-7);
        let b = put(&b, id, bevel(4.), Section::Chord, cx);
        let id = edge(&b, &|p| {
            (p.y - s).abs() < 1e-7 && (p.z - p.x + s - 16.).abs() < 1e-7
        });
        let b = put(&b, id, Size::Radius(mm(1.)), Section::Circle, cx);
        let id = edge(&b, &|p| (p.y - s).abs() < 1e-7 && (p.z - 20.).abs() < 1e-7);
        put(&b, id, bevel(d), Section::Chord, cx)
    };
    for d in [0.5, 1., 2.] {
        let b = dress(0., d, cx);
        let expected = dress(-0.1, d, cx);
        let mut walls = Vec::new();
        let mut bevels = Vec::new();
        for face in b.faces() {
            let Surface::Plane(p) = face.surface() else {
                continue;
            };
            let n = p.frame().z().as_vec();
            if n.z.abs() > 0.6 && n.z.abs() < 0.9 {
                bevels.push(face.id());
            } else if n.z.abs() < 1e-7 && (p.frame().origin() - Point3::ORIGIN).dot(n).abs() < 1e-7
            {
                walls.push(face.id());
            }
        }
        let [a, b2] = bevels[..] else {
            panic!("two bevels")
        };
        assert_eq!(walls.len(), 2);
        for order in [[a, b2], [b2, a]] {
            let edit = direct::prepare_with_chamfers(&b, &walls, &order, cx)
                .unwrap()
                .apply(Motion::Translate(Vec3::new(-0.1, -0.1, 0.)), cx)
                .unwrap();
            let got = &edit.body;
            assert!((valid(got, cx) - valid(&expected, cx)).abs() < 1e-7);
            assert_eq!(got.faces().len(), expected.faces().len());
            assert_eq!(got.edges().len(), expected.edges().len());
            assert_eq!(got.vertices().len(), expected.vertices().len());
            for v in expected.vertices() {
                assert!(
                    got.vertices()
                        .any(|w| (v.point() - w.point()).length() < doc.resolution().zone().mm())
                );
            }
            for f in order {
                assert_eq!(edit.changes.faces.kept(f).len(), 1);
            }
        }
    }
}

#[test]
fn heal_posts_at_the_stock_rim_keeps_the_other_posts() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let add = |b: &Brep, x, y, cx: &mut Cx<'_>| {
        let tool = scx_make::block(&frame(x, y, 10.), [mm(4.), mm(4.), mm(3.)], cx).unwrap();
        scx_boolean::boolean(b, &tool.body, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    };
    let base = add(&cube(cx), -8., -6., cx);
    for (x, y) in [(6., 0.), (8., 0.), (8., 8.)] {
        let b = add(&base, x, y, cx);
        for underside in [false, true] {
            let ids = b
                .faces()
                .filter(|f| {
                    let all = f.uses().all(|u| {
                        let p = u.start().point();
                        p.x >= x - 1e-8 && p.y >= y - 1e-8 && p.z >= 10. - 1e-8
                    });
                    all && (underside || f.uses().any(|u| u.start().point().z > 10. + 1e-8))
                })
                .map(scx_brep::Face::id)
                .collect::<Vec<_>>();
            assert!(ids.len() >= 4);
            // A missing cap must not authorize removing the entire post.
            if x == 8. && y == 0. && !underside {
                let walls: Vec<_> = ids
                    .iter()
                    .copied()
                    .filter(|&id| {
                        b.face(id)
                            .unwrap()
                            .uses()
                            .any(|u| u.start().point().z < 12.)
                    })
                    .collect();
                assert_eq!(walls.len() + 1, ids.len());
                assert!(direct::delete_faces(&b, &walls, cx).is_err());
            }
            let mut draft = b.edit();
            let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.51).unwrap();
            draft.transform(&turn, &doc).unwrap();
            let tilted = draft.finish(&doc).unwrap().0;
            for target in [&b, &tilted] {
                // The underside of a post over the rim goes only when it is picked.
                if x == 8. && !underside {
                    let refused = direct::delete_faces(target, &ids, cx).unwrap_err();
                    let scx_offset::OffsetError::Local(scx_local::LocalError::Refused(
                        scx_local::LocalRefusal::Delete(
                            scx_local::DeleteRefusal::LeavesUnderside { faces },
                        ),
                    )) = refused
                    else {
                        panic!("{refused:?}");
                    };
                    assert_eq!(faces.len(), 1);
                    continue;
                }
                let out = direct::delete_faces(target, &ids, cx).unwrap();
                no_tool(&out.changes);
                assert!(ids.iter().all(|&id| out.changes.faces.kept(id).is_empty()));
                for f in b
                    .faces()
                    .filter(|f| f.uses().all(|u| u.start().point().x < -1.))
                {
                    assert_eq!(out.changes.faces.kept(f.id()), [f.id()]);
                }
                assert_eq!(out.body.faces().len(), base.faces().len());
                assert_eq!(out.body.edges().len(), base.edges().len());
                assert_eq!(out.body.vertices().len(), base.vertices().len());
                assert!((valid(&out.body, cx) - 8048.).abs() < 1e-6);
            }
        }
    }
}

// The side of a bevel stays put. As the lid drops past the end of
// the round's generator, a short ridge gives way to a circular arc.
// Cutting the bevel on stock of the final height is an independent
// construction: its equal setbacks change by the lid's displacement.
#[test]
fn bevel_ridge_exchanges_with_round_arc_in_both_directions() {
    fn stock(height: f64, setback: f64, cx: &mut Cx<'_>) -> Brep {
        let block = scx_make::block(&frame(0., 0., 0.), [mm(20.), mm(20.), mm(height)], cx)
            .unwrap()
            .body;
        let edge = block
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().x.abs() < 1e-8 && v.point().y.abs() < 1e-8)
            })
            .unwrap()
            .id();
        let fillet = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(2.)),
            section: Section::Circle,
        };
        let round =
            scx_blend::blend_with(&block, &[fillet], &scx_blend::BlendOptions::default(), cx)
                .unwrap()
                .done
                .body;
        let rim = round
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().x.abs() < 1e-8 && (v.point().z - height).abs() < 1e-8)
            })
            .unwrap()
            .id();
        let bevel = BlendAsk {
            edges: vec![rim],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(setback))),
            section: Section::Chord,
        };
        scx_blend::blend_with(&round, &[bevel], &scx_blend::BlendOptions::default(), cx)
            .unwrap()
            .done
            .body
    }
    fn agrees(actual: &Brep, expected: &Brep, cx: &mut Cx<'_>) {
        assert_eq!(actual.edges().len(), expected.edges().len());
        assert_eq!(actual.vertices().len(), expected.vertices().len());
        for v in expected.vertices() {
            assert!(
                actual
                    .vertices()
                    .any(|u| u.point().distance(v.point()) < expected.resolution().zone().mm()),
                "{:?}",
                v.point()
            );
        }
        let delta = valid(actual, cx) - valid(expected, cx);
        assert!(delta.abs() < 1e-8, "volume difference {delta}");
    }
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    for (width, step) in [(2.4, -0.4), (1.6, 0.4), (2., -0.4), (2., 0.4)] {
        let body = stock(20., width, cx);
        let lid=body.faces().find(|f|matches!(f.surface(),Surface::Plane(p) if p.frame().z().z.abs()>0.99999&&(p.frame().origin().z-20.).abs()<1e-8)).unwrap();
        for h in [step * 0.5, step, step * 2.] {
            let map = Affine::from_axes(Vec3::X, Vec3::Y, Vec3::Z, Point3::ORIGIN + Vec3::Z * h);
            let surface = lid.surface().transformed(&map).unwrap().0;
            let moved = direct::replace_faces(&body, &[(lid.id(), surface)], cx).unwrap();
            agrees(&moved.body, &stock(20. + h, width + h, cx), cx);
            let kept = moved.changes.faces.kept(lid.id());
            assert_eq!(kept.len(), 1);
            let back = direct::replace_faces(
                &moved.body,
                &[(*kept.first().unwrap(), lid.surface().clone())],
                cx,
            )
            .unwrap();
            agrees(&back.body, &body, cx);
        }
    }
}

#[test]
fn an_end_passes_both_lips_of_a_side_window() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = cube(cx);
    let tool = scx_make::block(&frame(-15., -3., -4.), [mm(30.), mm(6.), mm(8.)], cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let id = top(&cut);
    // A cut may inherit pieces of input walls, but the new moving end
    // is a face of the tool, even after its history names the old end.
    let mut clips = std::collections::BTreeMap::new();
    let result =
        scx_local::move_faces_with_clips(&cut, &[id], Motion::Offset(mm(-8.)), &mut clips, cx)
            .unwrap();
    assert!(!clips.is_empty());
    for (&part, &old) in &clips {
        assert_ne!(old, id);
        assert!(
            cut.face(old)
                .unwrap()
                .same_surface(result.body.face(part).unwrap())
        );
    }
    scx_local::move_faces_with_clips(&cut, &[id], Motion::Offset(mm(1.)), &mut clips, cx).unwrap();
    assert!(clips.is_empty());
    for travel in [5.9, 6., 6.01, 8., 13.99, 14., 15.] {
        let made = direct::move_faces(&cut, &[id], Motion::Offset(mm(-travel)), cx).unwrap();
        let left = (14. - travel).clamp(0., 8.);
        let expected = 400. * (20. - travel) - 120. * left;
        assert!((valid(&made.body, cx) - expected).abs() < 1e-6);
        assert!(!made.changes.faces.kept(id).is_empty());
    }
}

/// The upper lip of a side cut is almost tangent to the lid, but
/// the material normals there point away from one another. The
/// lower lip really does continue the floor. Neither is a blend to
/// carry with the lid.
#[test]
fn a_cap_at_a_returning_spline_lip_can_grow_again() {
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let p = Point2::new;
    let a = p(0., 10.);
    let b = p(0., 2.);
    let sides = vec![
        Segment::line(p(-5., 0.), p(20., 0.)),
        Segment::line(p(20., 0.), p(20., 10.)),
        Segment::line(p(20., 10.), a),
        Segment::arc(p(-0.1, 6.), a, b, Sense::Reversed),
        Segment::line(b, p(-5., 2.)),
        Segment::line(p(-5., 2.), p(-5., 0.)),
    ];
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let shape = scx_make::extrude(&region, &at, scx_make::Span::new(mm(0.), mm(5.)), cx)
        .unwrap()
        .body;
    let keep: Vec<_> = shape
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let wall = scx_bodyq::nurbs_twin(&shape, &keep).unwrap().body;
    let lid = top(&wall);
    let volume = valid(&wall, cx);
    let made = direct::move_faces(&wall, &[lid], Motion::Offset(mm(1.)), cx).unwrap();
    assert!(!made.changes.faces.kept(lid).is_empty());
    assert!((valid(&made.body, cx) - volume - 100.).abs() < 1e-6);

    let cut = direct::move_faces(&wall, &[lid], Motion::Offset(mm(-1.)), cx).unwrap();
    assert!(!cut.changes.faces.kept(lid).is_empty());
    // Integrate the circular section over the top millimetre.
    let r2 = 16.01;
    let integral =
        |h: f64| 0.5 * (h * (r2 - h * h).sqrt() + r2 * scx_num::fmath::asin(h / r2.sqrt()));
    let removed = 5. * (20.1 - (integral(4.) - integral(3.)));
    assert!((valid(&cut.body, cx) - (volume - removed)).abs() < 1e-6);
}

/// A second opening or an outer edge can divide the moved profile.
/// Start each drag on the same pair of through holes. A component along
/// all selected rulings cannot change the removed material.
#[test]
fn free_drags_and_turns_cut_a_plate_with_a_second_opening() {
    use scx_boolean::{BooleanOp, boolean};

    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plate = scx_make::block(&frame(-10., -10., -1.), [20., 20., 2.].map(mm), cx)
        .unwrap()
        .body;
    let stock = bore(&plate, -4., cx);
    let tool = scx_make::block(&frame(4., -7., -2.), [2., 14., 4.].map(mm), cx)
        .unwrap()
        .body;
    let b = boolean(&stock, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let rectangle: Vec<_> = b
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let v = u.start().point();
                v.x >= 4. && v.x <= 6. && v.y.abs() <= 7.
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(rectangle.len(), 4);
    // Sliding supports can be omitted by a caller. A lone face is
    // instead a resize, even when the other sides are stationary.
    let pair: Vec<_> = rectangle.iter().copied().filter(|&id| {
        matches!(b.face(id).unwrap().surface(), Surface::Plane(p) if p.frame().z().as_vec().x.abs() == 1.)
    }).collect();
    assert_eq!(pair.len(), 2);
    for dx in [-8., 5.5] {
        let [all, two] = [rectangle.as_slice(), pair.as_slice()].map(|ids| {
            let got = direct::move_faces(&b, ids, Motion::Translate(Vec3::X * dx), cx).unwrap();
            no_tool(&got.changes);
            valid(&got.body, cx)
        });
        assert!((all - two).abs() < 1e-7);
    }
    let right = pair.into_iter().find(|&id| {
        matches!(b.face(id).unwrap().surface(), Surface::Plane(p) if p.frame().origin().x == 6.)
    }).unwrap();
    let wider = direct::move_faces(&b, &[right], Motion::Translate(Vec3::X), cx).unwrap();
    assert!((valid(&wider.body, cx) - valid(&b, cx) + 28.).abs() < 1e-7);

    let round = [wall(&b)];
    for (selected, v) in [
        (rectangle.as_slice(), Vec3::new(-8., 1., 0.)),
        (&round, Vec3::new(8., 6., 0.)),
        (&rectangle, Vec3::new(5., 6., 0.)),
        (&round, Vec3::new(-5., 9., 0.)),
    ] {
        let [flat, low, high] = [0., -13., 2.].map(|dz| {
            let got =
                direct::move_faces(&b, selected, Motion::Translate(v + Vec3::Z * dz), cx).unwrap();
            no_tool(&got.changes);
            valid(&got.body, cx)
        });
        assert!((flat - low).abs() < 1e-7 && (flat - high).abs() < 1e-7);
    }
    let long = scx_make::block(&frame(4., -7., -50.), [2., 14., 100.].map(mm), cx)
        .unwrap()
        .body;
    for axis in [Vec3::Z, Vec3::new(1., -0.8, 1.1)] {
        let motion = Motion::TurnThenShift {
            point: Point3::new(5., 0., 0.),
            axis: axis.length_and_unit().unwrap().1,
            angle: 1.2,
            shift: Vec3::X * 0.1,
        };
        let got = direct::move_faces(&b, &rectangle, motion, cx).unwrap();
        no_tool(&got.changes);
        let mut cut = long.edit();
        cut.transform(&motion.rigid().unwrap(), &d).unwrap();
        let other = cut.finish(&d).unwrap().0;
        let reference = boolean(&stock, &other, BooleanOp::Subtract, cx).unwrap();
        assert!((valid(&got.body, cx) - valid(&reference.body, cx)).abs() < 1e-7);
    }
}

/// Extending a cutter over all stock would also drill the lower plate
/// or deepen a blind pocket. A bridge makes the two plates one solid.
#[test]
fn another_storey_is_not_a_second_exit() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut p = PlainCx::new();
    let cx = &mut p.cx(&d);
    let stock = |z, cx: &mut Cx<'_>| {
        scx_make::block(&frame(-10., -10., z), [20., 20., 2.].map(mm), cx)
            .unwrap()
            .body
    };
    let cut = |z, cx: &mut Cx<'_>| {
        scx_make::block(&frame(4., -7., z), [2., 14., 4.].map(mm), cx)
            .unwrap()
            .body
    };
    let upper = stock(0., cx);
    let lower = stock(-7., cx);
    let joined = scx_brep::compound(&[&upper, &lower], &d).unwrap().0;
    let rib = scx_make::block(&frame(-10., -10., -5.), [2., 20., 5.].map(mm), cx)
        .unwrap()
        .body;
    let bridge = boolean(&upper, &rib, BooleanOp::Union, cx).unwrap().body;
    let pair = boolean(&bridge, &lower, BooleanOp::Union, cx).unwrap().body;
    for (stock, z, expected) in [(joined, -1., 1544.), (pair, -1., 1744.), (upper, 1., 772.)] {
        let tool = cut(z, cx);
        let b = boolean(&stock, &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let ids: Vec<_> = b
            .faces()
            .filter(|f| {
                f.uses().all(|u| {
                    let v = u.start().point();
                    v.x >= 4. && v.x <= 6. && v.y.abs() <= 7.
                }) && matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z == 0.)
            })
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(ids.len(), 4);

        for by in [
            Motion::Translate(Vec3::new(2., 0., 5.)),
            Motion::Rotate {
                point: Point3::new(5., 0., 1.),
                axis: Vec3::Z.length_and_unit().unwrap().1,
                angle: 0.23,
            },
        ] {
            let moved = direct::move_faces(&b, &ids, by, cx).unwrap();
            assert!((valid(&moved.body, cx) - expected).abs() < 1e-7);
        }
    }
}

/// The section route for round openings must accept the same drags,
/// including a corner crossing on a plate without a slot.
#[test]
fn the_axial_part_of_a_bore_drag_does_not_change_the_section() {
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plate = scx_make::block(&frame(-10., -10., -1.), [20., 20., 2.].map(mm), cx)
        .unwrap()
        .body;
    let stock = bore(&plate, -4., cx);
    let pick = [wall(&stock)];
    for v in [Vec3::new(-5., 9., 0.), Vec3::new(-10., 9., 0.)] {
        let [flat, free] = [0., 4.].map(|dz| {
            let got =
                direct::move_faces(&stock, &pick, Motion::Translate(v + Vec3::Z * dz), cx).unwrap();
            no_tool(&got.changes);
            valid(&got.body, cx)
        });
        assert!((flat - free).abs() < 1e-7);
    }
    let turn = Motion::Rotate {
        point: Point3::new(-4., 0., 0.),
        axis: Vec3::Z.length_and_unit().unwrap().1,
        angle: 0.51,
    };
    let got = direct::move_faces(&stock, &pick, turn, cx).unwrap();
    assert_eq!(wall(&got.body), wall(&stock));
    assert!((valid(&got.body, cx) - valid(&stock, cx)).abs() < 1e-7);
}

/// Independent support replacements do not share a surface frame.
/// The section must agree with the rigidly moved tool, even when some
/// walls have no requested change or the opening is already oblique.
#[test]
fn replacing_a_polygon_by_its_turned_planes_keeps_the_normal_section() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::math::Affine;
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plate = scx_make::block(&frame(-10., -10., -1.), [20., 20., 2.].map(mm), cx)
        .unwrap()
        .body;
    let stock = bore(&plate, -4., cx);
    let tool = scx_make::block(&frame(4., -7., -60.), [2., 14., 120.].map(mm), cx)
        .unwrap()
        .body;
    let initial = boolean(&stock, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let picks: Vec<_> = initial
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let v = u.start().point();
                v.x >= 4. && v.x <= 6. && v.y.abs() <= 7.
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(picks.len(), 4);
    let pivot = Point3::new(5., 0., 0.);
    for axis in [Vec3::new(0.7, -0.5, 1.1), Vec3::X, Vec3::Y, Vec3::Z] {
        let mut b = initial.clone();
        let mut ids = picks.clone();
        for (i, angle) in [0.09, 1.15].into_iter().enumerate() {
            let rot = Affine::rotation(pivot, axis, angle).unwrap();
            let with: Vec<_> = ids
                .iter()
                .rev()
                .filter_map(|&id| {
                    let old = b.face(id).unwrap().surface();
                    let new = old.transformed(&rot).unwrap().0;
                    (!scx_surface::same_surface(
                        old,
                        &new,
                        &b.bounding_box().unwrap(),
                        b.resolution(),
                    ))
                    .then_some((id, new))
                })
                .collect();
            let got = direct::replace_faces(&b, &with, cx).unwrap();
            no_tool(&got.changes);
            let (compact, map) = got.body.compact_preserving_ids();
            ids = ids
                .iter()
                .flat_map(|&f| got.changes.faces.kept(f))
                .map(|f| map.face(f).unwrap())
                .collect();
            assert!(!ids.is_empty());
            let mut placed = tool.edit();
            let whole = Affine::rotation(pivot, axis, if i == 0 { 0.09 } else { 1.24 }).unwrap();
            placed.transform(&whole, &d).unwrap();
            let expected = boolean(
                &stock,
                &placed.finish(&d).unwrap().0,
                BooleanOp::Subtract,
                cx,
            )
            .unwrap();
            assert!((valid(&expected.body, cx) - valid(&compact, cx)).abs() < 1e-7);
            b = compact;
        }
    }
}

/// The selection includes both pieces when a bore has split
/// one wall. Turning back must recover the missing material exactly.
#[test]
fn interrupted_turn_can_return_after_compacting_both_halves_of_a_wall() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plate = scx_make::block(&frame(-10., -10., -2.), [20., 20., 4.].map(mm), cx)
        .unwrap()
        .body;
    let stock = bore(&plate, 0., cx);
    let prism = scx_make::block(&frame(-3., 3.5, -50.), [10., 4., 100.].map(mm), cx)
        .unwrap()
        .body;
    let first = boolean(&stock, &prism, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let pick: Vec<_> = first
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let v = u.start().point();
                v.x >= -3. && v.x <= 7. && v.y >= 3.5 && v.y <= 7.5
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(pick.len(), 4);
    let pivot = Point3::new(2., 5.5, 0.);
    for (axis, angle) in [(Vec3::Z, 0.38), (Vec3::new(1., -0.8, 1.1), 0.65)] {
        let mut b = first.clone();
        let mut ids = pick.clone();
        for step in [angle, -angle] {
            let rot = Affine::rotation(pivot, axis, step).unwrap();
            let with: Vec<_> = ids
                .iter()
                .map(|&id| {
                    (
                        id,
                        b.face(id).unwrap().surface().transformed(&rot).unwrap().0,
                    )
                })
                .collect();
            let got = direct::replace_faces(&b, &with, cx).unwrap();
            no_tool(&got.changes);
            if step < 0. {
                // The four outer edges and corners along the far side of the
                // plate survive the whole cut, including the return turn.
                let stable: Vec<_> = b
                    .edges()
                    .filter(|e| {
                        e.ends()
                            .into_iter()
                            .all(|id| b.vertex(id).unwrap().point().y == -10.)
                    })
                    .collect();
                assert_eq!(stable.len(), 4);
                for e in stable {
                    assert!(!got.changes.edges.kept(e.id()).is_empty(), "{:?}", e.id());
                    for v in e.ends() {
                        assert!(!got.changes.vertices.kept(v).is_empty(), "{v:?}");
                    }
                }
            }
            let (compact, map) = got.body.compact_preserving_ids();
            ids = ids
                .iter()
                .flat_map(|&f| got.changes.faces.kept(f))
                .map(|f| map.face(f).unwrap())
                .collect();
            ids.sort_unstable();
            ids.dedup();
            assert!(ids.len() >= 4);
            valid(&compact, cx);
            b = compact;
        }
        assert_eq!(ids.len(), 4);
        assert_eq!(b.faces().len(), first.faces().len());
        assert!((valid(&b, cx) - valid(&first, cx)).abs() < 1e-7);
    }
}

/// Scaling a straight wall can widen every measured edge, endpoint
/// and pcurve record at once. A cut just beyond tangency then needs
/// the actual accuracy of the stock, including both lifts per line.
#[test]
fn a_turn_near_contact_on_scaled_stock_matches_a_fresh_cut() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::math::Affine;
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let small = scx_make::block(&frame(-5., -5., -1.), [10., 10., 2.].map(mm), cx)
        .unwrap()
        .body;
    let mut scaled = small.edit();
    scaled
        .transform(&Affine::uniform_scaling(Point3::ORIGIN, 8.).unwrap(), &d)
        .unwrap();
    let blank = scaled.finish(&d).unwrap().0;
    let stock = bore(&blank, 0., cx);
    let fresh = scx_make::block(&frame(-40., -40., -8.), [80., 80., 16.].map(mm), cx)
        .unwrap()
        .body;
    let reference = bore(&fresh, 0., cx);
    let tool = scx_make::block(&frame(-16., 8., -200.), [32., 16., 400.].map(mm), cx)
        .unwrap()
        .body;
    let initial = boolean(&stock, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    assert!(initial.edges().any(|e| {
        e.accuracy()
            .is_some_and(|r| r.acc.length().mm() > initial.resolution().zone().mm())
    }));
    let picks: Vec<_> = initial
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let v = u.start().point();
                v.x.abs() <= 16. && (8. ..=24.).contains(&v.y)
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(picks.len(), 4);
    let pivot = Point3::new(0., 16., 0.);
    for gap in [13_f64, 24.] {
        let touch = 2. * scx_num::fmath::atan(gap / 8.) - std::f64::consts::FRAC_PI_2;
        for delta in [-3e-6, -1e-6, 0., 1e-6, 3e-6] {
            let rot = Affine::rotation(pivot, Vec3::X, touch + delta).unwrap();
            let with: Vec<_> = picks
                .iter()
                .filter_map(|&id| {
                    let surface = initial.face(id).unwrap().surface();
                    let new = surface.transformed(&rot).unwrap().0;
                    (!scx_surface::same_surface(
                        surface,
                        &new,
                        &initial.bounding_box().unwrap(),
                        initial.resolution(),
                    ))
                    .then_some((id, new))
                })
                .collect();
            let got = direct::replace_faces(&initial, &with, cx).unwrap();
            no_tool(&got.changes);
            let mut placed = tool.edit();
            placed.transform(&rot, &d).unwrap();
            let expected = boolean(
                &reference,
                &placed.finish(&d).unwrap().0,
                BooleanOp::Subtract,
                cx,
            )
            .unwrap();
            assert!((valid(&expected.body, cx) - valid(&got.body, cx)).abs() < 1e-7);
        }
    }
}

/// Only the end plane actually changes when a channel is tipped
/// about the common normal of its sides. On contact the end leaves
/// the stock, while the two side walls and their lineage survive.
#[test]
fn tilting_the_end_of_an_open_slot_can_part_the_stock() {
    use scx_boolean::{BooleanOp, boolean};

    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plate = scx_make::block(&frame(-10., -10., -2.), [20., 20., 4.].map(mm), cx)
        .unwrap()
        .body;
    let tool = scx_make::block(&frame(0., -3., -50.), [100., 6., 100.].map(mm), cx)
        .unwrap()
        .body;
    let slot = boolean(&plate, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let sides: Vec<_> = slot
        .faces()
        .filter(|f| f.uses().all(|u| u.start().point().y.abs() == 3.))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(sides.len(), 3);
    let end = sides
        .iter()
        .copied()
        .find(|&id| {
            slot.face(id)
                .unwrap()
                .uses()
                .all(|u| u.start().point().x == 0.)
        })
        .unwrap();
    let plane = slot.face(end).unwrap().surface();
    let pivot = Point3::new(0., 0., -12.);
    for slope in [0.2_f64, 0.999, 1., 1.001, 1.3] {
        let map = Affine::rotation(pivot, Vec3::Y, -scx_num::fmath::atan(slope)).unwrap();
        let target = plane.transformed(&map).unwrap().0;
        let got = direct::replace_faces(&slot, &[(end, target)], cx).unwrap();
        no_tool(&got.changes);
        let mut draft = tool.edit();
        draft.transform(&map, &d).unwrap();
        let expected = boolean(
            &plate,
            &draft.finish(&d).unwrap().0,
            BooleanOp::Subtract,
            cx,
        )
        .unwrap()
        .body;
        assert!((valid(&expected, cx) - valid(&got.body, cx)).abs() < 1e-7);
        let split = slope >= 1.;
        assert_eq!(got.body.lumps().count(), if split { 2 } else { 1 });
        for &id in &sides {
            let count = got.changes.faces.kept(id).len();
            assert_eq!(count, usize::from(id != end || !split));
        }
    }
    let centre = Point3::new(1.7, -0.6, 0.12);
    for angle in [0.2, 1.8, 2.2, -2.35] {
        let map = Affine::rotation(centre, Vec3::new(0.1, 0.3, 1.), angle).unwrap();
        let with = sides
            .iter()
            .map(|&id| {
                let surface = slot.face(id).unwrap().surface();
                (id, surface.transformed(&map).unwrap().0)
            })
            .collect::<Vec<_>>();
        let got = direct::replace_faces(&slot, &with, cx).unwrap();
        no_tool(&got.changes);
        let mut draft = tool.edit();
        draft.transform(&map, &d).unwrap();
        let expected = boolean(
            &plate,
            &draft.finish(&d).unwrap().0,
            BooleanOp::Subtract,
            cx,
        )
        .unwrap()
        .body;
        assert!(
            (valid(&expected, cx) - valid(&got.body, cx)).abs() < 1e-7,
            "{angle}"
        );
    }
}

#[test]
fn translating_a_tilted_opening_after_contact_matches_a_fresh_cut() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plate = scx_make::block(&frame(-10., -10., -2.), [20., 20., 4.].map(mm), cx)
        .unwrap()
        .body;
    let stock = bore(&plate, 0., cx);
    let prism = scx_make::block(&frame(-3., 3.5, -50.), [10., 4., 100.].map(mm), cx)
        .unwrap()
        .body;
    let first = boolean(&stock, &prism, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let pick: Vec<_> = first
        .faces()
        .filter(|f| {
            f.uses().all(|u| {
                let v = u.start().point();
                v.x >= -3. && v.x <= 7. && v.y >= 3.5 && v.y <= 7.5
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(pick.len(), 4);
    let pivot = Point3::new(2., 5.5, 0.);
    for (axis, angle) in [
        (Vec3::X, 0.52),
        (Vec3::Z, 0.9),
        (Vec3::new(1., -0.8, 1.1), 0.65),
    ] {
        let rot = Affine::rotation(pivot, axis, angle).unwrap();
        let with: Vec<_> = pick
            .iter()
            .map(|&id| {
                (
                    id,
                    first
                        .face(id)
                        .unwrap()
                        .surface()
                        .transformed(&rot)
                        .unwrap()
                        .0,
                )
            })
            .collect();
        let tilted = direct::replace_faces(&first, &with, cx).unwrap();
        let (body, map) = tilted.body.compact_preserving_ids();
        let mut walls: Vec<_> = pick
            .iter()
            .flat_map(|&f| tilted.changes.faces.kept(f))
            .map(|f| map.face(f).unwrap())
            .collect();
        walls.sort_unstable();
        walls.dedup();
        assert!(walls.len() >= 4);
        for v in [Vec3::X * 6., Vec3::Y * 5., Vec3::new(-2., -3., 1.)] {
            let shift = Affine::translation(v);
            let mut draft = prism.edit();
            draft.transform(&(shift * rot), &d).unwrap();
            let tool = draft.finish(&d).unwrap().0;
            let expected = boolean(&stock, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            let volume = valid(&expected, cx);
            // A support left in place need not appear in the request.
            let bounds = body.bounding_box().unwrap();
            let moved: Vec<_> = walls
                .iter()
                .filter_map(|&id| {
                    let s = body.face(id).unwrap().surface();
                    let t = s.transformed(&shift).unwrap().0;
                    (!scx_surface::same_surface(s, &t, &bounds, body.resolution()))
                        .then_some((id, t))
                })
                .collect();
            let ids: Vec<_> = moved.iter().map(|m| m.0).collect();
            for out in [
                direct::move_faces(&body, &ids, Motion::Translate(v), cx),
                direct::replace_faces(&body, &moved, cx),
            ] {
                let done = out.unwrap();
                no_tool(&done.changes);
                assert!(
                    (valid(&done.body, cx) - volume).abs() < 1e-7,
                    "{axis:?} {v:?}"
                );
            }
        }
    }
}

/// A closed diagonal cut can separate a corner while leaving all four
/// wall planes identifiable on the resulting two pieces.
#[test]
fn a_translation_moves_both_parts_of_a_cut_separating_a_corner() {
    use scx_boolean::{BooleanOp, boolean};
    let d = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&d);
    let plate = scx_make::block(&frame(-10., -10., -2.), [20., 20., 4.].map(mm), cx)
        .unwrap()
        .body;
    let stock = bore(&plate, 0., cx);
    let delta = Vec3::new(0.4, 1.6, 0.2);
    let prism = |shift: Vec3, cx: &mut Cx<'_>| {
        let rot = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 3., -2.), 1.22).unwrap();
        let org = Point3::new(3.4, 6.6, -0.2) + shift + rot.apply_vec(Vec3::new(-5.2, -2., -50.));
        let frame = Frame::new(org, rot.apply_vec(Vec3::Z), rot.apply_vec(Vec3::X)).unwrap();
        scx_make::block(&frame, [10.4, 4., 100.].map(mm), cx)
            .unwrap()
            .body
    };
    let slot = prism(Vec3::ZERO, cx);
    let split = boolean(&stock, &slot, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    assert_eq!(split.lumps().count(), 2);
    let bounds = split.bounding_box().unwrap();
    let ids: Vec<_> = split
        .faces()
        .filter(|f| {
            slot.faces().any(|g| {
                scx_surface::same_surface(f.surface(), g.surface(), &bounds, split.resolution())
            })
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(ids.len(), 4);
    let tool = prism(delta, cx);
    let expected = boolean(&stock, &tool, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let got = direct::move_faces(&split, &ids, Motion::Translate(delta), cx).unwrap();
    no_tool(&got.changes);
    assert_eq!(got.body.lumps().count(), expected.lumps().count());
    assert!((valid(&expected, cx) - valid(&got.body, cx)).abs() < 1e-7);
}
