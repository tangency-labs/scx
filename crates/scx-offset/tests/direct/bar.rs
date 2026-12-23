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
    let segment = |x: f64| {
        let t = x.min(11.);
        121. * scx_num::fmath::acos(t / 11.) - t * (121. - t * t).sqrt()
    };
    let primitive = |x: f64| {
        let t = x.min(11.);
        let h = (121. - t * t).sqrt();
        121. * (t * scx_num::fmath::acos(t / 11.) - h) + h * h * h / 3.
    };
    let c = (1. - s * s).sqrt();
    let x = 10.5 + d;
    let cut = if s == 0. {
        17. * segment(x)
    } else {
        (primitive((x + 8.5 * s) / c) - primitive((x - 8.5 * s) / c)) * c / s
    };
    17. * (121. * std::f64::consts::PI - segment(10.5)) - cut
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
