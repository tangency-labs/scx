// Written for solidcorex. Apache-2.0.
//! Lose and recover the end chords of a flat on a bar.
use super::*;

fn bar(s: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let c = (1. - s * s).sqrt();
    let z = Vec3::new(-s, 0., c);
    let at = Frame::new(Point3::new(-1., 1., 0.) - z * 8.5, z, Vec3::X).unwrap();
    let post = scx_make::cylinder(&at, mm(11.), mm(17.), cx).unwrap().body;
    let slab = scx_make::block(&frame(-11.5, -11.5, -11.), [mm(23.), mm(23.), mm(22.)], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let id = b
        .faces()
        .find(|g| matches!(g.surface(),Surface::Plane(t) if t.frame().z().as_vec().x.abs()>0.99))
        .unwrap()
        .id();
    (b, id)
}

// Integrate a circular segment along the bar. The fixed Y flat
// removes the same segment at every station.
fn volume(s: f64, d: f64) -> f64 {
    volume_between(s, d, -8.5, 8.5)
}

fn volume_between(s: f64, d: f64, lo: f64, hi: f64) -> f64 {
    // Use the same half chord in both terms. At contact, computing
    // the angle from acos(t / r) rounds separately and can leave a
    // spurious segment at the last representable t below r.
    let chord = |t: f64| ((11. - t) * (11. + t)).sqrt();
    let segment = |x: f64| {
        let t = x.min(11.);
        let h = chord(t);
        121. * scx_num::fmath::atan2(h, t) - t * h
    };
    let primitive = |x: f64| {
        let t = x.min(11.);
        let h = chord(t);
        121. * (t * scx_num::fmath::atan2(h, t) - h) + h * h * h / 3.
    };
    let c = (1. - s * s).sqrt();
    let x = 10.5 + d;
    let cut = if s == 0. {
        (hi - lo) * segment(x)
    } else {
        (primitive((x - lo * s) / c) - primitive((x - hi * s) / c)) * c / s
    };
    (hi - lo) * (121. * std::f64::consts::PI - segment(10.5)) - cut
}

#[test]
fn flat_loses_both_chords_at_tangency() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (b, id) = bar(0., cx);
    let drag = direct::prepare(&b, &[id], cx).unwrap();
    let step = Motion::Offset(mm(0.5));
    assert!(
        drag.apply(step, &mut PlainCx::with_budget(1).cx(&doc))
            .is_err()
    );
    for d in [0.45, 0.5, 0.7, 0.45] {
        let made = drag.apply(Motion::Offset(mm(d)), cx).unwrap();
        assert_eq!(made.changes.faces.kept(id).is_empty(), d >= 0.5);
        no_tool(&made.changes);
        assert!((valid(&made.body, cx) - volume(0., d)).abs() < 1e-6);
    }
}

#[test]
fn oblique_flat_can_cross_either_end_and_return() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for s in [-0.04_f64, 0.04] {
        let (b, id) = bar(s, cx);
        let limit = 11. * (1. - s * s).sqrt() - 10.5;
        let first = limit - 8.5 * s.abs();
        let last = limit + 8.5 * s.abs();
        for d in [first, 0.5, last] {
            let target = b
                .face(id)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(Vec3::new(-d, 0.3 * d, 0.)))
                .unwrap()
                .0;
            let made = direct::replace_faces(&b, &[(id, target.clone())], cx).unwrap();
            no_tool(&made.changes);
            assert!((valid(&made.body, cx) - volume(s, d)).abs() < 1e-6);
            let kept = made.changes.faces.kept(id);
            assert_eq!(kept.len(), usize::from(d < last));
            for &piece in &kept {
                assert_eq!(made.body.face(piece).unwrap().surface(), &target);
            }
            if d == 0.5 {
                for next in [0., last + 0.1] {
                    let again = direct::move_faces(
                        &made.body,
                        &[kept[0]],
                        Motion::Offset(mm(next - d)),
                        cx,
                    )
                    .unwrap();
                    no_tool(&again.changes);
                    assert_eq!(again.changes.faces.kept(kept[0]).is_empty(), next >= last);
                    assert!((valid(&again.body, cx) - volume(s, next)).abs() < 1e-6);
                }
            }
        }
    }
}

// A shallow slice off one end as well as two side flats. Build the
// reference from the untrimmed cylinder and the final clipping planes.
fn clipped(x: f64, y: f64, z: f64, length: f64, cx: &mut Cx<'_>) -> Brep {
    let s = 0.04_f64;
    let axis = Vec3::new(-s, 0., (1. - s * s).sqrt());
    let at = Frame::new(Point3::new(-1., 1., 0.4) - axis * 8.5, axis, Vec3::X).unwrap();
    let post = scx_make::cylinder(&at, mm(11.), mm(length), cx)
        .unwrap()
        .body;
    let slab = scx_make::block(
        &frame(-x, -12., -12.),
        [mm(x + 12.), mm(y + 12.), mm(z + 12.)],
        cx,
    )
    .unwrap()
    .body;
    scx_boolean::boolean(&slab, &post, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body
}

#[test]
fn clipped_bar_can_lose_a_flat_or_cross_a_side_corner() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = clipped(11.5, 11.375, 9.25, 17., cx);
    let s = 0.04_f64;
    let axis = Vec3::new(-s, 0., (1. - s * s).sqrt());
    let contact = (8.85 - 11. * s) / axis.z - 8.5;
    for (n, d, stock) in [
        (axis, contact, [11.5, 11.375, 10., 17. + contact]),
        (-Vec3::X, 0.4, [11.9, 11.375, 9.25, 17.]),
        (Vec3::Y, 1., [11.5, 12.375, 9.25, 17.]),
        (Vec3::Z, 0.2, [11.5, 11.375, 9.45, 17.]),
        (axis, -0.2, [11.5, 11.375, 9.25, 16.8]),
        (Vec3::Z, -0.5, [11.5, 11.375, 8.75, 17.]),
    ] {
        let id = b.faces().find(|g| {
            matches!(g.surface(), Surface::Plane(t) if (t.frame().z().as_vec() - n).length() < 1e-9)
        }).unwrap().id();
        let made = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx).unwrap();
        no_tool(&made.changes);
        let [x, y, z, h] = stock;
        let expected = clipped(x, y, z, h, cx);
        assert!(
            (valid(&made.body, cx) - valid(&expected, cx)).abs() < 1e-6,
            "{n:?} {d}"
        );
        assert_eq!(
            made.changes.faces.kept(id).is_empty(),
            d >= 1. || (n == Vec3::Z && d > 0.)
        );
    }
}

#[test]
fn either_top_plane_can_pass_the_side_chord_and_return() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = clipped(11.5, 11.375, 9.25, 17., cx);
    let s = 0.04_f64;
    let axis = Vec3::new(-s, 0., (1. - s * s).sqrt());
    let find = |n: Vec3| {
        b.faces().find(|g| {
            matches!(g.surface(), Surface::Plane(t) if (t.frame().z().as_vec() - n).length() < 1e-9)
        }).unwrap().id()
    };
    // The intersection of the end planes sweeps across the
    // axial flat, stopping at either tip and in its interior.
    let half = (121_f64 - 10.375 * 10.375).sqrt();
    let near = 8.85 - 8.5 * axis.z - s * half;
    let far = near + 2. * s * half;
    for (n, other, d, z, h) in [
        (axis, Vec3::Z, near / axis.z, 9.25, 17. + near / axis.z),
        (axis, Vec3::Z, 0.35, 9.25, 17.35),
        (Vec3::Z, axis, -near, 9.25 - near, 17.),
        (Vec3::Z, axis, -0.35, 8.9, 17.),
        (Vec3::Z, axis, -far, 9.25 - far, 17.),
        (axis, Vec3::Z, 0.55, 9.25, 17.55),
        (Vec3::Z, axis, -0.55, 8.7, 17.),
    ] {
        let id = find(n);
        let fixed = find(other);
        let made = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx).unwrap();
        let expected = clipped(11.5, 11.375, z, h, cx);
        no_tool(&made.changes);
        assert!((valid(&made.body, cx) - valid(&expected, cx)).abs() < 1e-6);
        let kept = made.changes.faces.kept(id);
        let still = made.changes.faces.kept(fixed);
        assert_eq!(kept.len(), 1);
        assert_eq!(still.len(), 1);
        let target = b.face(id).unwrap().surface().clone();
        let back = direct::replace_faces(&made.body, &[(kept[0], target.clone())], cx).unwrap();
        no_tool(&back.changes);
        assert!((valid(&back.body, cx) - valid(&b, cx)).abs() < 1e-6);
        for (face, want) in [(kept[0], n), (still[0], other)] {
            let ids = back.changes.faces.kept(face);
            assert_eq!(ids.len(), 1);
            let g = back.body.face(ids[0]).unwrap();
            if face == kept[0] {
                assert_eq!(g.surface(), &target);
            }
            assert!(
                matches!(g.surface(), Surface::Plane(t) if (t.frame().z().as_vec()-want).length() < 1e-9)
            );
        }
    }

    // Stop inside the chord and continue with the other plane.
    let square = find(axis);
    let cut = find(Vec3::Z);
    let first = direct::move_faces(&b, &[cut], Motion::Offset(mm(-0.35)), cx).unwrap();
    let picked = first.changes.faces.kept(square)[0];
    let fixed = first.changes.faces.kept(cut)[0];
    let next = direct::move_faces(&first.body, &[picked], Motion::Offset(mm(0.3)), cx).unwrap();
    let expected = clipped(11.5, 11.375, 8.9, 17.3, cx);
    no_tool(&next.changes);
    assert!((valid(&next.body, cx) - valid(&expected, cx)).abs() < 1e-6);
    assert_eq!(next.changes.faces.kept(picked).len(), 1);
    assert_eq!(next.changes.faces.kept(fixed).len(), 1);
}

#[test]
fn a_flat_end_passes_the_junction_of_an_axial_cut_and_a_conical_rim() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let build = |height: f64, rim: bool, cx: &mut Cx<'_>| {
        let bar = scx_make::cylinder(&frame(0., 0., 0.), mm(11.), mm(height), cx)
            .unwrap()
            .body;
        let tool = scx_make::block(&frame(-12., -16., -1.), [mm(24.), mm(24.), mm(24.)], cx)
            .unwrap()
            .body;
        let b = scx_boolean::boolean(&bar, &tool, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
        let mut edges = Vec::new();
        for e in b.edges() {
            let x = e.start().point();
            let y = e.end().point();
            if (x.y - 8.).abs() > 1e-8 || (y.y - 8.).abs() > 1e-8 {
                continue;
            }
            if rim
                && (x.z - height).abs() < 1e-8
                && matches!(
                    e.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Circle(_),
                        ..
                    }
                )
                || x.x > 0. && y.x > 0. && (x.z - y.z).abs() > 1.
            {
                edges.push(e.id());
            }
        }
        assert_eq!(edges.len(), if rim { 2 } else { 1 });
        scx_blend::blend(
            &b,
            &[BlendAsk {
                edges,
                size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.2))),
                section: Section::Chord,
            }],
            cx,
        )
        .unwrap()
        .done
        .body
    };
    let b = build(17., true, cx);
    let id = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z > 0.99))
        .unwrap()
        .id();
    let edit = direct::move_faces(&b, &[id], Motion::Offset(mm(-0.1)), cx).unwrap();
    no_tool(&edit.changes);
    let cap = edit.changes.faces.kept(id);
    assert_eq!(cap.len(), 1);
    let back = direct::move_faces(&edit.body, &cap, Motion::Offset(mm(0.1)), cx).unwrap();
    no_tool(&back.changes);
    assert!((valid(&b, cx) - valid(&back.body, cx)).abs() < 1e-6);
    let rim = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cone(_)))
        .unwrap()
        .id();
    // The complete chord at y = 8 disappears too. Its midpoint
    // is closer to the taper axis than either tip.
    let up = direct::move_faces(&b, &[id], Motion::Offset(mm(3.)), cx).unwrap();
    no_tool(&up.changes);
    assert_eq!(up.changes.faces.kept(rim).len(), 1);
    let top = up.changes.faces.kept(id);
    assert_eq!(top.len(), 1);
    let flat = up.body.face(top[0]).unwrap();
    assert!(flat.uses().all(|u| matches!(
        u.edge().shape(),
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(_),
            ..
        }
    )));
    // Build the extended bar with the axial chamfer alone.
    // Intersect it with the fixed cone r(z) = 27.8 - z.
    let tall = build(20., false, cx);
    let cone = scx_make::cone(&frame(0., 0., -1.), [mm(28.8), mm(6.8)], mm(22.), cx)
        .unwrap()
        .body;
    let expected = scx_boolean::boolean(&tall, &cone, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    assert!((valid(&up.body, cx) - valid(&expected, cx)).abs() < 1e-6);
    let target = Surface::Plane(scx_surface::Plane::new(
        Frame::new(Point3::new(1., 2., 20.), Vec3::Z, Vec3::Y).unwrap(),
    ));
    let explicit = direct::replace_faces(&b, &[(id, target.clone())], cx).unwrap();
    let mapped = explicit.changes.faces.kept(id);
    assert_eq!(mapped.len(), 1);
    assert_eq!(explicit.body.face(mapped[0]).unwrap().surface(), &target);
    assert!((valid(&explicit.body, cx) - valid(&expected, cx)).abs() < 1e-6);
    let back = direct::move_faces(&up.body, &top, Motion::Offset(mm(-3.)), cx).unwrap();
    no_tool(&back.changes);
    assert!((valid(&b, cx) - valid(&back.body, cx)).abs() < 1e-6);
    for d in [0.2, 0.6] {
        let moved = direct::move_faces(&edit.body, &cap, Motion::Offset(mm(0.1 - d)), cx).unwrap();
        no_tool(&moved.changes);
        let expected = build(17. - d, false, cx);
        assert!((valid(&moved.body, cx) - valid(&expected, cx)).abs() < 1e-6);
        assert_eq!(moved.changes.faces.kept(cap[0]).len(), 1);
        assert!(
            !moved
                .body
                .faces()
                .any(|f| matches!(f.surface(), Surface::Cone(_)))
        );
    }
}

#[test]
fn the_side_flat_limits_the_last_point_of_an_oblique_end() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let post = scx_make::cylinder(&frame(0., 0., 0.), mm(1.), mm(10.), cx)
        .unwrap()
        .body;
    let clip = |b: &Brep, point: Point3, normal: Vec3, cx: &mut Cx<'_>| {
        let cut = Frame::new(point, normal, Vec3::Y).unwrap();
        let at = Frame::new(
            point - cut.z().as_vec() * 20. - cut.x().as_vec() * 20. - cut.y().as_vec() * 20.,
            normal,
            Vec3::Y,
        )
        .unwrap();
        let tool = scx_make::block(&at, [mm(40.), mm(40.), mm(20.)], cx)
            .unwrap()
            .body;
        scx_boolean::boolean(b, &tool, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body
    };
    let stock = clip(&post, Point3::new(0.6, 0., 0.), Vec3::new(1., 1., 0.), cx);
    let b = clip(
        &stock,
        Point3::new(0., 0., 10.05),
        Vec3::new(0.2, 0., 1.),
        cx,
    );
    let dense = b.compact_preserving_ids().0;
    for b in [&b, &dense] {
        let id = b
            .faces()
            .find(|f| {
                let Surface::Plane(plane) = f.surface() else {
                    return false;
                };
                let n = plane.frame().z().as_vec();
                n.x > 0.1 && n.z > 0.9
            })
            .unwrap()
            .id();
        // x + y = 0.6 meets the unit circle at the last point
        // below z + 0.2 x = 10 + 0.2 tip.
        let tip = (0.6 + (2.0 - 0.6_f64 * 0.6).sqrt()) / 2.;
        let expected = valid(&stock, cx);
        for x in [tip - 0.05, tip, 0.97] {
            let distance = (0.2 * x - 0.05) / 1.04_f64.sqrt();
            let out = direct::move_faces(b, &[id], Motion::Offset(mm(distance)), cx).unwrap();
            no_tool(&out.changes);
            assert_eq!(out.changes.faces.kept(id).is_empty(), x >= tip);
            let volume = valid(&out.body, cx);
            if x >= tip {
                assert!((volume - expected).abs() < 1e-7);
            } else {
                let clipped = clip(
                    &stock,
                    Point3::new(0., 0., 10. + 0.2 * x),
                    Vec3::new(0.2, 0., 1.),
                    cx,
                );
                assert!((volume - valid(&clipped, cx)).abs() < 1e-7);
            }
        }
    }
}

#[test]
fn a_flat_loses_the_same_chords_far_from_the_origin() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let s = scx_num::fmath::sin(0.05);
    let (bar, id) = bar(s, cx);
    let limit = 11. * (1. - s * s).sqrt() - 10.5;
    let first = limit - 8.5 * s;
    let last = limit + 8.5 * s;
    let mut draft = bar.edit();
    let shift = Vec3::new(1e6, -3.5e5, 1.1e6);
    draft.transform(&Affine::translation(shift), &doc).unwrap();
    let b = draft.finish(&doc).unwrap().0;
    for d in [
        first,
        last - 0.01,
        last - 1e-5,
        last - 3e-6,
        last,
        last + 0.01,
    ] {
        let made = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx).unwrap();
        let kept = made.changes.faces.kept(id);
        assert_eq!(kept.len(), usize::from(d < last));
        // Volume alone cannot distinguish a very short chord from contact.
        for &flat in &kept {
            let face = made.body.face(flat).unwrap();
            if d > first {
                assert_eq!(face.uses().count(), 2);
            }
            for side in face.uses() {
                let edge = side.edge();
                for point in [edge.start().point(), edge.end().point()] {
                    assert!((point.x - shift.x + 11.5 + d).abs() < 1e-9);
                }
            }
        }
        assert!((valid(&made.body, cx) - volume(s, d)).abs() < 1e-6);
        no_tool(&made.changes);
    }
}

#[test]
fn the_other_flat_can_move_after_the_first_chord_shrinks_to_a_point() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for s in [0.04_f64, -0.04] {
        let (b, id) = bar(s, cx);
        let first = 11. * (1. - s * s).sqrt() - 10.5 - 8.5 * s.abs();
        let cut = direct::move_faces(&b, &[id], Motion::Offset(mm(first)), cx)
            .unwrap()
            .body
            .compact()
            .0;
        let side = cut
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().y.abs() > 0.99))
            .unwrap()
            .id();
        for d in [-0.125, 0.125] {
            let moved = direct::move_faces(&cut, &[side], Motion::Offset(mm(d)), cx).unwrap();
            let want = volume(s, first) + volume(0., d) - volume(0., 0.);
            assert!((valid(&moved.body, cx) - want).abs() < 1e-6);
            assert_eq!(moved.changes.faces.kept(side).len(), 1);
            no_tool(&moved.changes);
        }
    }
}

/// The distance to the last support can be shorter than the
/// zone even while the segment height and both rails are resolved.
#[test]
fn a_short_chord_stays_on_the_asked_plane_until_contact() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for s in [-0.04_f64, 0.04] {
        let (b, id) = bar(s, cx);
        let last = 11. * (1. - s * s).sqrt() - 10.5 + 8.5 * s.abs();
        for gap in [0.00004, 0.00001, 0.000003] {
            let d = last - gap;
            let target = b
                .face(id)
                .unwrap()
                .surface()
                .transformed(&Affine::translation(Vec3::new(-d, 0.3 * d, 0.)))
                .unwrap()
                .0;
            let made = direct::replace_faces(&b, &[(id, target.clone())], cx).unwrap();
            no_tool(&made.changes);
            let kept = made.changes.faces.kept(id);
            let [flat] = kept.as_slice() else {
                panic!("expected one surviving flat")
            };
            let piece = made.body.face(*flat).unwrap();
            assert_eq!(piece.surface(), &target);
            assert_eq!(piece.uses().count(), 2);
            let c = (1. - s * s).sqrt();
            let width = 2. * ((gap / c) * (22. - gap / c)).sqrt();
            let chord = piece
                .uses()
                .find(|u| {
                    matches!(
                        u.edge().shape(),
                        scx_brep::EdgeShape::Curve {
                            curve: scx_curve::Curve::Line(_),
                            ..
                        }
                    )
                })
                .unwrap()
                .edge();
            assert!((chord.start().point().distance(chord.end().point()) - width).abs() < 1e-8);
            assert!((valid(&made.body, cx) - volume(s, d)).abs() < 1e-6);
            for by in [gap, gap + 0.01, -0.2] {
                let next =
                    direct::move_faces(&made.body, &[*flat], Motion::Offset(mm(by)), cx).unwrap();
                no_tool(&next.changes);
                assert_eq!(next.changes.faces.kept(*flat).is_empty(), by >= gap);
                assert!((valid(&next.body, cx) - volume(s, d + by)).abs() < 1e-6);
            }
        }
    }
}

#[test]
fn a_moving_cap_and_flat_lose_the_chord_at_their_final_station() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for s in [-0.04_f64, 0.04] {
        let (b, flat) = bar(s, cx);
        let c = (1. - s * s).sqrt();
        let axis = Vec3::new(-s, 0., c);
        let centre = Point3::new(-1., 1., 0.);
        let cap = b
            .faces()
            .find(|f| {
                matches!(f.surface(),Surface::Plane(p)
            if (p.frame().origin() - centre).dot(axis) * s.signum() < -8.4
                && p.frame().z().as_vec().cross(axis).length()<1e-12)
            })
            .unwrap()
            .id();
        let h = 0.2;
        let by = -axis * (h * s.signum());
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
        let end = shift(cap, by);
        let limit = 11. * c - 10.5;
        let first = limit - (8.5 + h) * s.abs();
        let last = limit + 8.5 * s.abs();
        for d in [
            first - 0.01,
            first,
            first + 0.01,
            last - 0.00001,
            last,
            last + 0.01,
        ] {
            let side = shift(flat, -Vec3::X * d);
            let want = volume_between(s.abs(), d, -8.5 - h, 8.5);
            let mut pair = [side.clone(), end.clone()];
            for _ in 0..2 {
                let made = direct::replace_faces(&b, &pair, cx).unwrap();
                assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{s} {d}");
                no_tool(&made.changes);
                for (id, target) in &pair {
                    let kept = made.changes.faces.kept(*id);
                    assert_eq!(kept.len(), usize::from(*id == cap || d < last));
                    for id in kept {
                        assert_eq!(made.body.face(id).unwrap().surface(), target);
                    }
                }
                pair.reverse();
            }
        }
        // First stop just short of contact, then move only the end.
        let d = first + 0.5 * h * s.abs();
        let before = direct::move_faces(&b, &[flat], Motion::Offset(mm(d)), cx).unwrap();
        let next = before.changes.faces.kept(cap);
        let done = direct::move_faces(&before.body, &next, Motion::Translate(by), cx).unwrap();
        no_tool(&done.changes);
        assert!((valid(&done.body, cx) - volume_between(s.abs(), d, -8.5 - h, 8.5)).abs() < 1e-6);

        let drag = direct::prepare(&b, &[flat, cap], cx).unwrap();
        let amount = Motion::Offset(mm(h));
        assert!(
            drag.apply(amount, &mut PlainCx::with_budget(1).cx(&doc))
                .is_err()
        );
        let done = drag.apply(amount, cx).unwrap();
        no_tool(&done.changes);
        assert!((valid(&done.body, cx) - volume_between(s.abs(), h, -8.5 - h, 8.5)).abs() < 1e-6);
    }
}

#[test]
fn an_end_reaches_a_stationary_flat_at_the_same_point_on_a_distant_bar() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let s = scx_num::fmath::sin(0.04);
    let c = (1. - s * s).sqrt();
    let (bar, side) = bar(s, cx);
    let cap = bar
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(t)
        if t.frame().z().as_vec().z.abs() > 0.99 && t.frame().origin().z < -8.)
        })
        .unwrap()
        .id();
    let h = 0.1 * c;
    let d = 11. * c - 10.5 - (8.5 + h) * s;
    for at in [0., 630000., 1000000.] {
        let mut draft = bar.edit();
        draft
            .transform(
                &Affine::translation(Vec3::new(at, -0.35 * at, 1.1 * at)),
                &doc,
            )
            .unwrap();
        let b = draft.finish(&doc).unwrap().0;
        let first = direct::move_faces(&b, &[side], Motion::Offset(mm(d)), cx).unwrap();
        let end = first.changes.faces.kept(cap);
        for (by, edges) in [(h - 0.0025, 12), (h, 11), (h + 0.0025, 9)] {
            let made = direct::move_faces(&first.body, &end, Motion::Offset(mm(by)), cx).unwrap();
            let g = &made.body;
            assert_eq!(g.edges().len(), edges, "{at} {by}");
            assert!((valid(g, cx) - volume_between(s, d, -8.5 - by, 8.5)).abs() < 1e-5);
        }
    }
}

#[test]
fn a_plane_leaves_round_stock_at_its_own_last_support() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let origin = frame(0., 0., 0.);
    let cone = scx_make::cone(&frame(0., 0., -8.5), [mm(11.), mm(10.)], mm(17.), cx)
        .unwrap()
        .body;
    let ball = scx_make::sphere(&origin, mm(11.), cx).unwrap().body;
    let ring = scx_make::torus(&origin, mm(8.), mm(3.), cx).unwrap().body;
    for (stock, is_ring) in [(&cone, false), (&ball, false), (&ring, true)] {
        let clip = |x: f64, cx: &mut Cx<'_>| {
            let block =
                scx_make::block(&frame(x, -15., -15.), [mm(15. - x), mm(24.5), mm(30.)], cx)
                    .unwrap()
                    .body;
            scx_boolean::boolean(stock, &block, scx_boolean::BooleanOp::Intersect, cx)
                .unwrap()
                .body
        };
        let b = clip(-9.5, cx);
        let side = b
            .faces()
            .find(
                |f| matches!(f.surface(),Surface::Plane(t) if t.frame().z().as_vec().x.abs()>0.99),
            )
            .unwrap()
            .id();
        let other = b
            .faces()
            .find(
                |f| matches!(f.surface(),Surface::Plane(t) if t.frame().z().as_vec().y.abs()>0.99),
            )
            .unwrap()
            .id();
        let drag = direct::prepare(&b, &[side], cx).unwrap();
        let steps: &[f64] = if is_ring {
            &[1.49, 1.5, 1.51]
        } else {
            &[0.4999, 0.5, 0.5001, 1.49, 1.5, 1.51, 0.25]
        };
        for &d in steps {
            let reference = clip(if d < 1.5 { -9.5 - d } else { -15. }, cx);
            let moved = drag.apply(Motion::Offset(mm(d)), cx).unwrap();
            let g = &moved.body;
            no_tool(&moved.changes);
            assert_eq!(moved.changes.faces.kept(side).len(), usize::from(d < 1.5));
            assert_eq!(moved.changes.faces.kept(other).len(), 1);
            assert_eq!(g.faces().len(), reference.faces().len());
            assert_eq!(g.edges().len(), reference.edges().len());
            assert_eq!(g.vertices().len(), reference.vertices().len());
            assert!((valid(g, cx) - valid(&reference, cx)).abs() < 1e-6);
            if is_ring && d == 1.5 {
                // Both pieces of the equatorial seam must resolve to one
                // edge. Only the ends belonging to this cut disappear.
                let edge = b.face(side).unwrap().uses().next().unwrap().edge();
                let seam = |v: scx_brep::Vertex<'_>| {
                    assert!(moved.changes.vertices.kept(v.id()).is_empty());
                    let e = v
                        .edges()
                        .find(|e| e.fins().all(|f| f.face != side))
                        .unwrap();
                    let kept = moved.changes.edges.kept(e.id());
                    assert_eq!(kept.len(), 1);
                    kept
                };
                assert_eq!(seam(edge.start()), seam(edge.end()));
                let last = direct::move_faces(
                    g,
                    &moved.changes.faces.kept(other),
                    Motion::Offset(mm(1.51)),
                    cx,
                )
                .unwrap();
                assert_eq!(last.body.faces().len(), 1);
                assert_eq!(last.body.edges().len(), ring.edges().len());
                assert!((valid(&last.body, cx) - valid(&ring, cx)).abs() < 1e-6);
            }
        }
    }
}

#[test]
fn a_cylinder_written_as_two_rational_patches_loses_its_flat_at_contact() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let bar = scx_make::cylinder(&frame(0., 0., -8.5), mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let clip = |x: f64, cx: &mut Cx<'_>| {
        let tool = scx_make::block(&frame(x, -15., -15.), [mm(15. - x), mm(24.5), mm(30.)], cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&bar, &tool, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body
    };
    let stock = clip(-9.5, cx);
    let mut draft = stock.edit();
    for f in stock
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
    {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        draft.face_mut(f.id()).unwrap().surface =
            Surface::Nurbs(std::sync::Arc::new(net).with_smooth_periods());
        draft
            .write_pcurves_fitting(
                f.id(),
                &doc,
                scx_brep::op::Proofs::Prove,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
    }
    let cut = stock
        .faces()
        .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().x.abs()>0.99))
        .unwrap()
        .id();
    draft
        .transform(
            &Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.23).unwrap(),
            &doc,
        )
        .unwrap();
    draft
        .transform(
            &Affine::translation(Vec3::new(630000., -220500., 693000.)),
            &doc,
        )
        .unwrap();
    let b = draft.finish(&doc).unwrap().0;
    // With promotion off the ordinary edit can keep the nets or
    // decline the request, but may not turn them into cylinders.
    let settings = cx.settings.with_geometry_promotion_disabled(true);
    let mut plain = Cx::new(&doc, &settings, cx.scratch, cx.stop, cx.trace);
    if let Ok(moved) = direct::move_faces(&b, &[cut], Motion::Offset(mm(1.5)), &mut plain) {
        assert!(
            !moved
                .body
                .faces()
                .any(|f| matches!(f.surface(), Surface::Cylinder(_)))
        );
        assert!(
            moved
                .body
                .faces()
                .any(|f| matches!(f.surface(), Surface::Nurbs(_)))
        );
        valid(&moved.body, &mut plain);
    }
    let reference = clip(-15., cx);
    for d in [1.5, 1.51] {
        let moved = direct::move_faces(&b, &[cut], Motion::Offset(mm(d)), cx).unwrap();
        no_tool(&moved.changes);
        assert!(moved.changes.faces.kept(cut).is_empty());
        for f in b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
        {
            let ids = moved.changes.faces.kept(f.id());
            assert_eq!(ids.len(), 1);
            assert!(matches!(
                moved.body.face(ids[0]).unwrap().surface(),
                Surface::Cylinder(_)
            ));
        }
        let out = &moved.body;
        assert_eq!(out.faces().len(), reference.faces().len());
        assert_eq!(out.edges().len(), reference.edges().len());
        assert_eq!(out.vertices().len(), reference.vertices().len());
        assert!((valid(out, cx) - valid(&reference, cx)).abs() < 1e-5);
    }
    // Committing just before tangency must leave the plane usable.
    let step = direct::move_faces(&b, &[cut], Motion::Offset(mm(1.49)), cx).unwrap();
    no_tool(&step.changes);
    let kept = step.changes.faces.kept(cut);
    assert_eq!(kept.len(), 1);
    let middle = clip(-10.99, cx);
    assert!((valid(&step.body, cx) - valid(&middle, cx)).abs() < 1e-5);
    let again = direct::move_faces(&step.body, &kept, Motion::Offset(mm(0.02)), cx).unwrap();
    no_tool(&again.changes);
    assert!(again.changes.faces.kept(kept[0]).is_empty());
    assert_eq!(again.body.edges().len(), reference.edges().len());
    assert!((valid(&again.body, cx) - valid(&reference, cx)).abs() < 1e-5);
}

#[test]
fn a_distant_plane_origin_does_not_erase_the_last_chord() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let u = 0.5_f64.sqrt();
    let n = Vec3::new(u, 0., u);
    let t = Vec3::new(u, 0., -u);
    let bar = scx_make::cylinder(
        &Frame::new(Point3::new(0., -8.5, 0.), Vec3::Y, Vec3::X).unwrap(),
        mm(11.),
        mm(17.),
        cx,
    )
    .unwrap()
    .body;
    let block = scx_make::block(
        &Frame::new(Point3::ORIGIN + n * 10.5 - t * 20. - Vec3::Y * 20., n, t).unwrap(),
        [mm(40.), mm(40.), mm(5.)],
        cx,
    )
    .unwrap()
    .body;
    let b = scx_boolean::boolean(&bar, &block, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let face=b.faces().find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n).abs()>0.99)).unwrap();
    let id = face.id();
    let Surface::Plane(plane) = face.surface() else {
        panic!()
    };
    let p = plane.frame();

    for x in [-1e6, 1e6] {
        let replace = |h: f64, cx: &mut Cx<'_>| {
            let point = Point3::new(x + h, 0., -x + h);
            let chart = Frame::new(point, p.z().as_vec(), p.x().as_vec()).unwrap();
            direct::replace_faces(
                &b,
                &[(id, Surface::Plane(scx_surface::Plane::new(chart)))],
                cx,
            )
        };
        // The stored coordinates put the plane about 7.8e-11 short of
        // support. A refusal is safe here, losing the flat is not.
        if let Ok(out) = replace(11. * u, cx) {
            assert_eq!(out.changes.faces.kept(id).len(), 1);
            assert_eq!(out.body.faces().len(), b.faces().len());
            valid(&out.body, cx);
        }
        let before = replace(10.9999 * u, cx).unwrap();
        assert_eq!(before.changes.faces.kept(id).len(), 1);
        valid(&before.body, cx);
        let beyond = replace(11.0001 * u, cx).unwrap();
        assert!(beyond.changes.faces.kept(id).is_empty());
        assert_eq!(beyond.body.faces().len(), bar.faces().len());
        valid(&beyond.body, cx);
    }
}
