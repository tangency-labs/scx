// Written for solidcorex. Apache-2.0.
//! Lose and recover the end chords of a flat on a bar.
use super::*;

fn bar(s: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    bar_at(s, 0., cx)
}

/// The same bar `up` along Z.
fn bar_at(s: f64, up: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let c = (1. - s * s).sqrt();
    let z = Vec3::new(-s, 0., c);
    let at = Frame::new(Point3::new(-1., 1., up) - z * 8.5, z, Vec3::X).unwrap();
    let post = scx_make::cylinder(&at, mm(11.), mm(17.), cx).unwrap().body;
    let slab = scx_make::block(
        &frame(-11.5, -11.5, up - 11.),
        [mm(23.), mm(23.), mm(22.)],
        cx,
    )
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
// removes the same segment at every station. The angle and the
// half chord are read from 11 - t: from t / 11 and 121 - t t they
// lose 1e-7 of the volume where a chord is about to close.
fn volume(s: f64, d: f64) -> f64 {
    let segment = |x: f64| {
        let t = x.min(11.);
        let h = ((11. - t) * (11. + t)).sqrt();
        121. * scx_num::fmath::atan2(h, t) - t * h
    };
    let primitive = |x: f64| {
        let t = x.min(11.);
        let h = ((11. - t) * (11. + t)).sqrt();
        121. * (t * scx_num::fmath::atan2(h, t) - h) + h * h * h / 3.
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

fn in_both(f: impl Fn(&mut Cx<'_>)) {
    use scx_brep::op::{NoTrace, Proofs, Settings};
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (doc, stop) = (Document::default(), Stop::new());
        let mut scratch = Scratch::new();
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    }
}

/// `b` less the material past the plane at `h` from the origin, whose
/// normal turns by `degrees` from X toward `up`.
fn flat(b: &Brep, degrees: f64, up: Vec3, h: f64, cx: &mut Cx<'_>) -> Brep {
    let a = degrees.to_radians();
    let n = Vec3::X * scx_num::fmath::cos(a) + up * scx_num::fmath::sin(a);
    let x = Vec3::X.cross(up);
    let at = Frame::new(Point3::ORIGIN + n * h - x * 40. - n.cross(x) * 40., n, x).unwrap();
    let tool = scx_make::block(&at, [mm(80.), mm(80.), mm(30.)], cx)
        .unwrap()
        .body;
    scx_boolean::boolean(b, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

fn at_x(b: &Brep) -> FaceId {
    b.faces()
        .find(|g| matches!(g.surface(), Surface::Plane(t) if t.frame().z().as_vec().x.abs() > 0.99))
        .unwrap()
        .id()
}

/// PF7648. The segment left at tangency is judged at the resolution, 1e-5: above it the flat
/// stays, at or below it the wall is whole and the result says what it left out, and past
/// tangency there is nothing to say.
#[test]
fn a_flat_within_the_resolution_of_tangency_is_gone_and_said() {
    use scx_brep::{
        Entity,
        op::{Removal, WarningKind},
    };
    in_both(|cx| {
        for s in [0., -0.04, 0.04] {
            let (b, id) = bar(s, cx);
            let last = 11. * (1. - s * s).sqrt() - 10.5 + 8.5 * f64::abs(s);
            for (left, kept) in [
                (2e-5, true),
                (1.1e-5, true),
                (0.9999e-5, false),
                (5e-6, false),
            ] {
                let made =
                    direct::move_faces(&b, &[id], Motion::Offset(mm(last - left)), cx).unwrap();
                assert_eq!(made.changes.faces.kept(id).len(), usize::from(kept));
                let off = (valid(&made.body, cx) - volume(s, last - left)).abs();
                let gone: Vec<_> = made
                    .report
                    .warnings
                    .iter()
                    .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
                    .collect();
                if kept {
                    assert!(off < 1e-8 && gone.is_empty() && made.body.removed().is_empty());
                    continue;
                }
                assert_eq!(gone.len(), 1);
                assert_eq!(gone[0].entity, Entity::Face(id));
                let [r] = made.body.removed() else { panic!() };
                assert_eq!(r.how, Removal::Closed);
                assert!(off <= r.bound + 1e-8 && r.bound <= r.area * 1.01e-5);
            }
            for past in [0., 1e-5, 0.3] {
                let made =
                    direct::move_faces(&b, &[id], Motion::Offset(mm(last + past)), cx).unwrap();
                assert!((valid(&made.body, cx) - volume(s, last)).abs() < 1e-8);
                assert!(made.changes.faces.kept(id).is_empty());
                // A leaning bar's tangent offset is not a double: what is left at the
                // nearest one is said, however little.
                if past > 0. || s == 0. {
                    assert!(made.body.removed().is_empty() && made.report.warnings.is_empty());
                }
                assert_eq!(made.body.removed().len(), made.report.warnings.len());
                assert!(made.body.removed().iter().all(|r| r.bound < 1e-18));
            }
        }
    });
}

/// PF7648. What a move leaves is the distance from the wall to the plane it asks for, however
/// far along the bar the origin lies: the flat stays from the first double over the resolution,
/// goes from the one under it, and nothing goes unsaid short of tangency itself.
#[test]
fn a_flat_goes_at_the_same_move_anywhere_along_the_bar() {
    use scx_brep::op::{Removal, WarningKind};
    in_both(|cx| {
        // The flat stands 11.5 from the origin and the wall ends at 12: these planes are doubles.
        let limit = 11.5_f64 + 0.49999;
        assert!(12. - limit <= 1e-5 && 12. - limit.next_down() > 1e-5);
        let square = [
            0.499989999,
            limit.next_down() - 11.5,
            limit - 11.5,
            0.499995,
            0.5 - 256. * f64::EPSILON,
            0.5,
            0.7,
        ];
        let last = 11. * f64::sqrt(1. - 0.04 * 0.04) - 10.5 + 8.5 * 0.04;
        let leaning = [last - 1.0001e-5, last - 0.9999e-5, last + 1e-9];
        for (s, asks) in [(0., &square[..]), (0.04, &leaning), (-0.04, &leaning)] {
            for &d in asks {
                let left = if s == 0. { 12. - (11.5 + d) } else { last - d };
                let mut said = Vec::new();
                for up in [0., 2e5] {
                    let (b, id) = bar_at(s, up, cx);
                    let made = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx)
                        .unwrap_or_else(|e| panic!("{s} {d} {up}: {e:?}"));
                    let kept = made.changes.faces.kept(id).len();
                    assert_eq!(kept, usize::from(left > 1e-5), "{s} {d} {up}");
                    let off = (valid(&made.body, cx) - volume(s, d)).abs();
                    let removed = made.body.removed();
                    let bound = removed.iter().map(|r| r.bound).sum::<f64>();
                    assert!(off <= bound + 1e-6, "{s} {d} {up}: {off}");
                    let gone = left > 0. && left <= 1e-5;
                    assert_eq!(removed.len(), usize::from(gone), "{s} {d} {up}");
                    let warned = made
                        .report
                        .warnings
                        .iter()
                        .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }));
                    assert_eq!(warned.count(), removed.len());
                    if let [r] = removed {
                        assert_eq!(r.how, Removal::Closed);
                        if s == 0. {
                            // A circular segment fills over 2/3 of its rectangle.
                            let chord = 2. * (left * (22. - left)).sqrt();
                            let all = 17. * chord * left;
                            assert!(r.bound >= all * 2. / 3. && r.bound <= all * (1. + 1e-9));
                            assert!(r.area >= 17. * chord && r.area <= 17. * chord * (1. + 1e-9));
                            said.push((r.area, r.bound));
                        }
                    }
                }
                assert!(said.windows(2).all(|w| w[0] == w[1]), "{d}: {said:?}");
            }
        }
    });
}

/// PF7648. A chord is lost at the first end, and found again, one resolution and less to either
/// side of the rim: the plane asked for cuts the bar at each. A whole resolution short of the
/// rim, where a sectioned edge would lie at the checker's allowance, the way out is the local
/// edit's.
#[test]
fn a_chord_passes_the_rim_within_the_resolution_either_way() {
    in_both(|cx| {
        for s in [-0.04, -0.01, 0.01, 0.04] {
            let (b, id) = bar(s, cx);
            let first = 11. * f64::sqrt(1. - s * s) - 10.5 - 8.5 * f64::abs(s);
            let out = direct::move_faces(&b, &[id], Motion::Offset(mm(0.5)), cx).unwrap();
            let there = out.changes.faces.kept(id)[0];
            for e in [
                -2e-5, -1e-5, -9e-6, -5e-6, -1e-6, -1e-9, 0., 1e-9, 1e-6, 5e-6, 1e-5, 2e-5,
            ] {
                let d = first + e;
                for (from, face, by) in [(&b, id, d), (&out.body, there, d - 0.5)] {
                    if (e + 1e-5).abs() < 1e-12 && by < 0. {
                        continue;
                    }
                    let made = direct::move_faces(from, &[face], Motion::Offset(mm(by)), cx)
                        .unwrap_or_else(|x| panic!("{s} {e} {by}: {x:?}"));
                    // To the accuracy `valid` reads the volume with.
                    let want = volume(s, d);
                    assert!((valid(&made.body, cx) - want).abs() < 1e-10 * want);
                    assert_eq!(made.changes.faces.kept(face).len(), 1);
                }
            }
        }
    });
}

/// PF7648. Two flats 34.7 degrees apart are clear of each other on this bar (each takes
/// 2 acos(10.5 / 11) = 34.684 degrees) and the moved one goes at tangency. What the
/// route does not take, a tilted end, a step and a bore, is right or refused: the same move cut
/// afresh gives the volume.
#[test]
fn a_flat_clear_of_the_next_goes_and_other_stock_is_never_wrong() {
    use scx_boolean::BooleanOp;
    in_both(|cx| {
        let post = |r: f64, z: f64, l: f64, cx: &mut Cx<'_>| {
            scx_make::cylinder(&frame(0., 0., z), mm(r), mm(l), cx)
                .unwrap()
                .body
        };
        let plain = post(11., -8.5, 17., cx);
        let two = flat(&plain, 34.7, Vec3::Y, 10.5, cx);
        let b = flat(&two, 0., Vec3::Y, 10.5, cx);
        let moved = direct::move_faces(&b, &[at_x(&b)], Motion::Offset(mm(0.5)), cx).unwrap();
        assert!((valid(&moved.body, cx) - valid(&two, cx)).abs() < 1e-8);
        assert_eq!(moved.body.faces().count(), 4);

        let (wide, thin) = (post(14., 8.5, 5., cx), post(4., -10., 20., cx));
        let stepped = scx_boolean::boolean(&plain, &wide, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let bored = scx_boolean::boolean(&plain, &thin, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let tilted = flat(&plain, 84., Vec3::Z, 7., cx);
        for (name, stock) in [("stepped", stepped), ("bored", bored), ("tilted", tilted)] {
            let b = flat(&stock, 0., Vec3::Y, 10.5, cx);
            for (d, builds) in [(0.3, true), (0.5, false), (0.8, false), (-0.3, true)] {
                let asked = direct::move_faces(&b, &[at_x(&b)], Motion::Offset(mm(d)), cx);
                assert!(asked.is_ok() || !builds, "{name} {d}: {asked:?}");
                if let Ok(made) = asked {
                    let want = valid(&flat(&stock, 0., Vec3::Y, 10.5 + d, cx), cx);
                    assert!((valid(&made.body, cx) - want).abs() < 1e-8, "{name} {d}");
                }
            }
        }
    });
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

/// A plane end at 8.5 and one tilted by 0.04 in X over it, with two side flats. The ridge between
/// the ends lies past the Y flat's chord.
fn two_ends(ridge: f64, cx: &mut Cx<'_>) -> Brep {
    let post = scx_make::cylinder(&frame(0., 0., -8.5), mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let up = scx_num::fmath::atan2(1., 0.04).to_degrees();
    let b = flat(&post, up, Vec3::Z, ridge, cx);
    let b = flat(&b, 0., Vec3::Y, 10.5, cx);
    flat(&b, 90., Vec3::Y, 10.375, cx)
}

/// The plane face across `n` on its side of the origin.
fn facing(b: &Brep, n: Vec3) -> FaceId {
    b.faces()
        .find(|g| {
            matches!(g.surface(), Surface::Plane(t)
                if t.frame().z().as_vec().cross(n).length() < 1e-9
                    && (t.frame().origin() - Point3::ORIGIN).dot(n) > 0.)
        })
        .unwrap()
        .id()
}

/// PF7659. The square end rises past the Y flat's chord, across it, and out of the solid. Volumes
/// are integrals of the cut disk along the bar, not a kernel's.
#[test]
fn a_square_end_rises_across_a_side_chord_until_it_is_gone() {
    in_both(|cx| {
        let b = two_ends(8.85, cx);
        assert!((valid(&b, cx) - 6372.392894715).abs() < 1e-6);
        let id = facing(&b, Vec3::Z);
        let gone = 0.797_077_170_263_337_5;
        let bare = 6507.642154212;
        for (d, want, stays) in [
            (0.3, 6460.602297059, true),
            (0.7, 6506.746054712, true),
            (gone, bare, false),
            (1.3, bare, false),
            (2.5, bare, false),
        ] {
            let made = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx)
                .unwrap_or_else(|e| panic!("{d}: {e:?}"));
            no_tool(&made.changes);
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
            assert_eq!(made.changes.faces.kept(id).len(), usize::from(stays));
            // The offset that just clears the solid is not a double: what may be left at the
            // nearest one is said, however little.
            assert!(d == gone || made.body.removed().is_empty());
            assert_eq!(made.body.removed().len(), made.report.warnings.len());
            assert!(made.body.removed().iter().all(|r| r.bound < 1e-18));
        }
        // A last piece under the resolution goes too, and is said.
        let made = direct::move_faces(&b, &[id], Motion::Offset(mm(gone - 5e-6)), cx).unwrap();
        assert!(made.changes.faces.kept(id).is_empty());
        let [r] = made.body.removed() else { panic!() };
        let off = (valid(&made.body, cx) - bare).abs();
        assert!(off < 1e-8 && r.bound > 0. && r.bound <= r.area * 1.01e-5);
        assert_eq!(made.report.warnings.len(), 1);
    });
}

/// PF7659. The square end goes, or stays, at the same offset when the bar stands far off across
/// its axis, where no measured length changes.
#[test]
fn a_square_end_goes_at_the_same_offset_far_from_the_origin() {
    in_both(|cx| {
        let near = two_ends(8.85, cx);
        let mut draft = near.edit();
        draft
            .transform(&Affine::translation(Vec3::Y * 2e5), cx.doc)
            .unwrap();
        let far = draft.finish(cx.doc).unwrap().0;
        let gone = 0.797_077_170_263_337_5;
        for (left, stays) in [(1.0001e-5, true), (0.9999e-5, false)] {
            for b in [&near, &far] {
                let id = facing(b, Vec3::Z);
                let made = direct::move_faces(b, &[id], Motion::Offset(mm(gone - left)), cx)
                    .unwrap_or_else(|e| panic!("{left}: {e:?}"));
                assert_eq!(made.changes.faces.kept(id).len(), usize::from(stays));
                assert_eq!(made.body.removed().len(), usize::from(!stays));
                assert_eq!(made.report.warnings.len(), usize::from(!stays));
                assert!((valid(&made.body, cx) - 6507.642154212).abs() < 1e-6);
            }
        }
    });
}

/// PF7659. The square end goes when the bar stands off along its axis by a length that is not a
/// double, so that every plane the edit stores is rounded along the move.
#[test]
fn a_square_end_goes_whole_after_an_inexact_move_along_the_axis() {
    in_both(|cx| {
        let near = two_ends(8.85, cx);
        for up in [1e4 / 3., -1e5 / 7.] {
            let mut draft = near.edit();
            draft
                .transform(&Affine::translation(Vec3::Z * up), cx.doc)
                .unwrap();
            let far = draft.finish(cx.doc).unwrap().0;
            let id = facing(&near, Vec3::Z);
            for d in [0.797_077_170_263_337_5 - 0.9999e-5, 0.7971, 1.3, 2.5] {
                let made = direct::move_faces(&far, &[id], Motion::Offset(mm(d)), cx)
                    .unwrap_or_else(|e| panic!("{up} {d}: {e:?}"));
                no_tool(&made.changes);
                assert!(made.changes.faces.kept(id).is_empty());
                assert!((valid(&made.body, cx) - 6507.642154212).abs() < 1e-6);
            }
        }
    });
}

/// PF7659. The tilted end comes down across the same chord, and back.
#[test]
fn a_tilted_end_falls_across_a_side_chord_and_returns() {
    in_both(|cx| {
        let b = two_ends(8.85, cx);
        let l = f64::sqrt(1. + 0.04 * 0.04);
        let id = facing(&b, Vec3::new(0.04 / l, 0., 1. / l));
        for (d, want) in [(-0.5, 6306.204783800), (-0.9, 6169.986515251)] {
            let made = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx).unwrap();
            assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
            let there = made.changes.faces.kept(id)[0];
            if d == -0.5 {
                let back =
                    direct::move_faces(&made.body, &[there], Motion::Offset(mm(-d)), cx).unwrap();
                assert!((valid(&back.body, cx) - 6372.392894715).abs() < 1e-6);
            }
        }
    });
}

/// PF7659. A groove makes the stock not convex. A flat clear of it, short of one end, still grows
/// back over that end; a move the route does not take is right or refused.
#[test]
fn a_grooved_bar_is_right_or_refused() {
    in_both(|cx| {
        let post = scx_make::cylinder(&frame(0., 0., -8.5), mm(11.), mm(17.), cx)
            .unwrap()
            .body;
        let q = 0.5_f64.sqrt();
        let at = Frame::new(Point3::new(-10., 0., -20.), Vec3::Z, Vec3::new(-q, q, 0.)).unwrap();
        let tool = scx_make::block(&at, [mm(40.); 3], cx).unwrap().body;
        let stock = scx_boolean::boolean(&post, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let tilt = scx_num::fmath::atan2(0.04, 1.).to_degrees();
        let b = flat(&stock, tilt, Vec3::Z, 10.9, cx);
        let id = at_x(&b);
        for (d, builds) in [(-0.1, true), (-0.4, true), (0.2, true), (0.6, true)] {
            let asked = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx);
            assert!(asked.is_ok() || !builds, "{d}: {asked:?}");
            if let Ok(made) = asked {
                let want = valid(&flat(&stock, tilt, Vec3::Z, 10.9 + d, cx), cx);
                assert!((valid(&made.body, cx) - want).abs() < 1e-8, "{d}");
            }
        }
    });
}
