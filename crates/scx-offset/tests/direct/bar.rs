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
            let made = direct::replace_faces(&b, &[(id, target)], cx).unwrap();
            no_tool(&made.changes);
            assert!((valid(&made.body, cx) - volume(s, d)).abs() < 1e-6);
            let kept = made.changes.faces.kept(id);
            assert_eq!(kept.len(), usize::from(d < last));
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
