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
    volume_between(s, d, -8.5, 8.5)
}

fn volume_between(s: f64, d: f64, lo: f64, hi: f64) -> f64 {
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

pub(super) fn in_both(f: impl Fn(&mut Cx<'_>)) {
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
pub(super) fn flat(b: &Brep, degrees: f64, up: Vec3, h: f64, cx: &mut Cx<'_>) -> Brep {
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
pub(super) fn facing(b: &Brep, n: Vec3) -> FaceId {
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

/// A unit post from 0 to 10, its axis stored upward or downward, clipped at the side plane and
/// by an oblique end that meets the axis at 10.05; the post without that end; and the end.
fn oblique(down: bool, side: (Point3, Vec3), cx: &mut Cx<'_>) -> (Brep, Brep, FaceId) {
    let at = if down {
        Frame::new(Point3::new(0., 0., 10.), -Vec3::Z, Vec3::X).unwrap()
    } else {
        frame(0., 0., 0.)
    };
    let mut b = scx_make::cylinder(&at, mm(1.), mm(10.), cx).unwrap().body;
    let mut stock = b.clone();
    for (point, normal) in [side, (Point3::new(0., 0., 10.05), Vec3::new(0.2, 0., 1.))] {
        stock = b;
        let cut = Frame::new(point, normal, Vec3::Y).unwrap();
        let [x, y, z] = [cut.x(), cut.y(), cut.z()].map(|a| a.as_vec() * 20.);
        let at = Frame::new(point - x - y - z, normal, Vec3::Y).unwrap();
        let tool = scx_make::block(&at, [mm(40.), mm(40.), mm(20.)], cx)
            .unwrap()
            .body;
        b = scx_boolean::boolean(&stock, &tool, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
    }
    let id = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p) if {
                let n = p.frame().z().as_vec();
                n.x.abs() > 0.1 && n.z.abs() > 0.9
            })
        })
        .unwrap()
        .id();
    (stock, b, id)
}

/// PF7683. A side flat at `x = 0.9`, turned by 4e-5, has one end of its chord 3.5e-5 further out
/// than the other. An oblique end moved between the two has passed the nearer, and leaves a
/// triangle 5e-6 high at the further: it is gone, and the record of what it leaves out covers
/// the triangle, whichever way the wall's axis is stored.
#[test]
fn what_an_oblique_end_leaves_is_covered_whichever_way_the_axis_points() {
    in_both(|cx| {
        for down in [false, true] {
            let turn = 4e-5;
            let side = (Point3::new(0.9, 0., 0.), Vec3::new(1., turn, 0.));
            let (stock, b, id) = oblique(down, side, cx);
            let left = 5e-6;
            // The further end of the chord, on the circle.
            let square = 1. + turn * turn;
            let y = (0.9 * turn - (square - 0.81_f64).sqrt()) / square;
            let last = (0.2 * (0.9 - turn * y) - 0.05) / 1.04_f64.sqrt();
            let out = direct::move_faces(&b, &[id], Motion::Offset(mm(last - left)), cx).unwrap();
            no_tool(&out.changes);
            assert!(out.changes.faces.kept(id).is_empty());
            assert!((valid(&out.body, cx) - valid(&stock, cx)).abs() < 1e-7);
            let [r] = out.body.removed() else {
                panic!("{down}: {:?}", out.body.removed())
            };
            let long = left * 1.04_f64.sqrt() / 0.2;
            let foot = long * long / turn / 2.;
            let (area, volume) = (foot * 1.04_f64.sqrt(), foot * 0.2 * long / 3.);
            assert!(r.area >= area * 0.999 && r.area < 1e-4, "{down}: {r:?}");
            assert!(r.bound >= volume * 0.999 && r.bound < 1e-9, "{down}: {r:?}");
        }
    });
}

/// A bar of radius 11 and length 17 with a chamfer of 0.2 round its top, clipped at `x = 7` and
/// `y = 8`.
fn tapered(cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let bar = scx_make::cylinder(&frame(0., 0., 0.), mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let edges = bar
        .edges()
        .filter(|e| e.start().point().z > 16. && e.end().point().z > 16.)
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.2))),
        section: Section::Chord,
    };
    let bar = scx_blend::blend(&bar, &[ask], cx).unwrap().done.body;
    let tool = scx_make::block(&frame(-33., -32., -10.), [mm(40.); 3], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&bar, &tool, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let id = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z > 0.99))
        .unwrap()
        .id();
    (b, id)
}

/// The volume of [`tapered`] with its top at `17 + d`: each section is the disk less a segment
/// for each clip, plus the corner both segments hold.
fn tapered_volume(d: f64) -> f64 {
    let quarter = std::f64::consts::FRAC_PI_2;
    let area = |r: f64| {
        let turn = |x: f64| scx_num::fmath::asin((x / r).min(1.));
        let half = |x: f64| (r * r - x * x).max(0.).sqrt();
        let segment = |x: f64| r * r * (quarter - turn(x)) - x * half(x);
        let corner = if r * r > 113. {
            (r * r * (quarter - turn(7.) - turn(8.)) - 7. * half(7.) - 8. * half(8.)) / 2. + 56.
        } else {
            0.
        };
        2. * r * r * quarter - segment(7.) - segment(8.) + corner
    };
    // The taper has radius 11 at height 16.8 and loses as much as it climbs.
    let (low, tip) = (16.8, 27.8);
    let top = 17. + d;
    let mut sum = area(11.) * top.min(low);
    let mut from = low;
    for to in [tip - 113_f64.sqrt(), tip - 8., tip - 7., top] {
        let to = to.min(top);
        if to <= from {
            continue;
        }
        // The section changes by a root at each end of the stretch.
        // Heights that ease in and out there leave it smooth.
        let at = |t: f64| {
            let z = from + (to - from) * t * t * (3. - 2. * t);
            area(tip - z) * (to - from) * 6. * t * (1. - t)
        };
        let w = 1. / 400.;
        for i in 0..400 {
            let a = f64::from(i) * w;
            sum += w / 6. * (at(a) + 4. * at(a + w / 2.) + at(a + w));
        }
        from = to;
    }
    sum
}

/// PF7683. The top of a bar with a tapering rim and two walls that share an edge passes the end
/// of the taper, the walls' common edge and the last of either chord, and comes back, at each of
/// them and within the resolution of it. No face but the taper is ever lost.
#[test]
fn a_cap_passes_every_event_of_a_tapering_rim() {
    in_both(|cx| {
        let (b, id) = tapered(cx);
        let start = valid(&b, cx);
        assert!((start - tapered_volume(0.)).abs() < 1e-8);
        let near = [-1e-3, -2e-5, -5e-6, -1e-9, 0., 1e-9, 5e-6, 2e-5, 1e-3];
        let mut moves = vec![-3., -0.1, 0.1, 1., 3., 5.];
        for event in [-0.2, 10.8 - 113_f64.sqrt(), 2.8, 3.8] {
            moves.extend(near.map(|x| event + x));
        }
        for d in moves {
            let out = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx)
                .unwrap_or_else(|e| panic!("{d}: {e:?}"));
            no_tool(&out.changes);
            let off = valid(&out.body, cx) - tapered_volume(d);
            assert!(off.abs() < 1e-6, "{d}: {off:e}");
            let tapers = d > -0.2 + 1e-5;
            for f in b.faces() {
                let kept = !out.changes.faces.kept(f.id()).is_empty();
                let taper = matches!(f.surface(), Surface::Cone(_));
                assert!(kept == (tapers || !taper), "{d}: {f:?}");
            }
            let cap = out.changes.faces.kept(id);
            assert_eq!(cap.len(), 1, "{d}");
            if tapers {
                let back = direct::move_faces(&out.body, &[cap[0]], Motion::Offset(mm(-d)), cx)
                    .unwrap_or_else(|e| panic!("{d} and back: {e:?}"));
                let off = valid(&back.body, cx) - start;
                assert!(off.abs() < 1e-6, "{d} and back: {off:e}");
            }
        }
    });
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
        last - 2e-5,
        last - 1.1e-5,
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
        for gap in [0.00004, 0.00002, 0.000011] {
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

/// PF7713. Where a plane's origin lies on the plane says nothing about how much of the bar it
/// still cuts: two resolutions short of tangency the flat stays, however far off that origin is.
#[test]
fn a_flat_anchored_far_along_itself_stays_until_tangency() {
    in_both(|cx| {
        let (b, id) = bar(0., cx);
        let x = b.face(id).unwrap().surface();
        let target = x
            .transformed(&Affine::translation(Vec3::new(-0.25, 1e9, 0.)))
            .unwrap()
            .0;
        let set = direct::replace_faces(&b, &[(id, target)], cx).unwrap();
        let kept = set.changes.faces.kept(id);
        for (left, stays) in [(2e-5, true), (0., false)] {
            let step = Motion::Offset(mm(0.25 - left));
            let made = direct::move_faces(&set.body, &[kept[0]], step, cx).unwrap();
            assert_eq!(!made.changes.faces.kept(kept[0]).is_empty(), stays);
            assert!((valid(&made.body, cx) - volume(0., 0.5 - left)).abs() < 1e-6);
        }
    });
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
            // At exactly one resolution the section has no answer.
            last - 0.00002,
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

/// The bar about (-1, 1) with its -X flat only and its seam `seam` degrees from X, that flat, and
/// the end where its chord goes first.
fn one_flat(s: f64, seam: f64, cx: &mut Cx<'_>) -> (Brep, FaceId, FaceId) {
    let z = Vec3::new(-s, 0., (1. - s * s).sqrt());
    let a = seam.to_radians();
    let x = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.);
    let at = Frame::new(Point3::new(-1., 1., 0.) - z * 8.5, z, x).unwrap();
    let post = scx_make::cylinder(&at, mm(11.), mm(17.), cx).unwrap().body;
    let b = flat(&post, 180., Vec3::Y, 11.5, cx);
    let (side, end) = (at_x(&b), facing(&b, -z * s.signum()));
    (b, side, end)
}

/// `volume_between` with the Y flat's segment put back: past the wall the X flat takes nothing.
fn volume_of_one(s: f64, d: f64, lo: f64, hi: f64) -> f64 {
    let whole = (hi - lo) * 121. * std::f64::consts::PI;
    volume_between(s, d, lo, hi) + whole - volume_between(0., 1., lo, hi)
}

fn moved_plane(b: &Brep, id: FaceId, v: Vec3) -> (FaceId, Surface) {
    let s = b.face(id).unwrap().surface();
    (id, s.transformed(&Affine::translation(v)).unwrap().0)
}

/// PF7830. With no other flat the wall closes when the flat goes, wherever its seam was: on the
/// flat, beside it or behind it. The end can then go far past the place where the chord is lost,
/// with the flat or alone, and back in.
#[test]
fn the_only_flat_on_a_bar_loses_its_chord_to_an_end_that_goes_far() {
    in_both(|cx| {
        for s in [-0.04, 0.04] {
            for seam in [180., 150., 20.] {
                let (b, side, cap) = one_flat(s, seam, cx);
                let axis = Vec3::new(-s, 0., (1. - s * s).sqrt()) * -s.signum();
                let whole = 11. * axis.z.abs() - 10.5 + 8.5 * f64::abs(s);
                for (h, d) in [(4., 0.), (4., 0.3), (4., whole), (1., 0.3), (-1., 0.3)] {
                    let end = moved_plane(&b, cap, axis * h);
                    let want = volume_of_one(s.abs(), d, -8.5 - h, 8.5);
                    let mut made = Vec::new();
                    if d == 0. {
                        made.push(direct::replace_faces(&b, &[end], cx).unwrap());
                    } else {
                        let flat = moved_plane(&b, side, -Vec3::X * d);
                        for pair in [[flat.clone(), end.clone()], [end, flat]] {
                            made.push(direct::replace_faces(&b, &pair, cx).unwrap());
                        }
                    }
                    for m in made {
                        assert!(
                            (valid(&m.body, cx) - want).abs() < 1e-6,
                            "{s} {seam} {h} {d}"
                        );
                        assert_eq!(m.changes.faces.kept(cap).len(), 1);
                        assert_eq!(m.changes.faces.kept(side).len(), usize::from(d < whole));
                        no_tool(&m.changes);
                    }
                }
            }
        }
    });
}

/// PF7830. Two flats across from each other on a bar that also leans along them. The end comes in
/// a little while one flat goes past its last chord: that flat goes, and the other, which lies
/// beside the wall that closes, stays as it is.
#[test]
fn a_flat_goes_while_the_end_comes_in_beside_the_flat_across() {
    in_both(|cx| {
        let lean = Vec3::new(-0.03_f64, -0.05, 1.);
        let z = lean / lean.length();
        let a = 200_f64.to_radians();
        let x = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.);
        let at = Frame::new(Point3::new(-1., 1., 0.) - z * 8.5, z, x).unwrap();
        let post = scx_make::cylinder(&at, mm(11.), mm(17.), cx).unwrap().body;
        let b = flat(&post, 180., Vec3::Y, 11.75, cx);
        let b = flat(&b, 0., Vec3::Y, 9.75, cx);
        let side = b
            .faces()
            .find(|g| {
                matches!(g.surface(), Surface::Plane(t)
                    if t.frame().z().as_vec().x.abs() > 0.99 && t.frame().origin().x > 0.)
            })
            .unwrap()
            .id();
        let cap = facing(&b, -z);
        let s = -z.x;
        let last = 11. * (1. - s * s).sqrt() - 10.75 + 8.3 * s;
        let want = volume_of_one(s, 0.25, -8.3, 8.5);
        let end = moved_plane(&b, cap, z * 0.2);
        for d in [last - 4e-6, last, last + 0.01] {
            let flat = moved_plane(&b, side, Vec3::X * d);
            for pair in [[flat.clone(), end.clone()], [end.clone(), flat]] {
                let made = direct::replace_faces(&b, &pair, cx).unwrap();
                assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{d}");
                assert!(made.changes.faces.kept(side).is_empty());
                no_tool(&made.changes);
            }
        }
    });
}

/// PF7830, PF7845. The end stops within the resolution of the place where it loses the flat's
/// chord. Whether the two moves come together or one after the other, the solid is the one the
/// planes bound.
#[test]
fn an_end_stops_beside_a_flat_s_last_chord_point() {
    in_both(|cx| {
        for s in [0.01, 0.04] {
            let (b, side) = bar(s, cx);
            let axis = Vec3::new(s, 0., -(1. - s * s).sqrt());
            let cap = facing(&b, axis);
            let h = 0.1;
            let touch = 11. * axis.z.abs() - 10.5 - (8.5 + h) * s;
            for off in [-6e-6, -5e-6, -4.8e-6, -4e-6, -1e-7, 0., 1e-7, 4e-6] {
                let d = touch + off;
                let want = volume_between(s, d, -8.5 - h, 8.5);
                let first = direct::move_faces(&b, &[side], Motion::Offset(mm(d)), cx).unwrap();
                let end = first.changes.faces.kept(cap);
                let then = direct::move_faces(&first.body, &end, Motion::Offset(mm(h)), cx);
                let pair = [
                    moved_plane(&b, side, -Vec3::X * d),
                    moved_plane(&b, cap, axis * h),
                ];
                for m in [then.unwrap(), direct::replace_faces(&b, &pair, cx).unwrap()] {
                    let error = (valid(&m.body, cx) - want).abs();
                    assert!(error < 1e-6, "{s} {off} {error}");
                }
            }
        }
    });
}

/// A flat moved to an explicit plane that stops within half a resolution of the place where its
/// first chord goes. The section keeps an edge there that lies on the plane within the resolution
/// only, and the face still takes the plane asked for, frame and all.
#[test]
fn a_flat_takes_the_plane_asked_for_beside_its_first_chord_point() {
    in_both(|cx| {
        for s in [-0.04, 0.01, 0.04] {
            let (b, id) = bar(s, cx);
            let first = 11. * (1. - s * s).sqrt() - 10.5 - 8.5 * f64::abs(s);
            for left in [5e-6, 4.8e-6, 4.6e-6] {
                let d = first - left;
                let target = b
                    .face(id)
                    .unwrap()
                    .surface()
                    .transformed(&Affine::translation(-Vec3::X * d))
                    .unwrap()
                    .0;
                let made = direct::replace_faces(&b, &[(id, target.clone())], cx).unwrap();
                let kept = made.changes.faces.kept(id);
                assert_eq!(made.body.face(kept[0]).unwrap().surface(), &target);
                assert!((valid(&made.body, cx) - volume(s, d)).abs() < 1e-7);
            }
        }
    });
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
                // Enlarging a body can give its exact seam uses an
                // explicit accuracy. Recheck both uses on the joined span.
                let mut draft = b.edit();
                draft
                    .transform(&Affine::uniform_scaling(Point3::ORIGIN, 4.).unwrap(), &doc)
                    .unwrap();
                let big = draft.finish(&doc).unwrap().0;
                let result = direct::move_faces(&big, &[side], Motion::Offset(mm(6.)), cx).unwrap();
                no_tool(&result.changes);
                assert!(result.changes.faces.kept(side).is_empty());
                assert_eq!(result.body.edges().len(), g.edges().len());
                assert!((valid(&result.body, cx) / 64. - valid(g, cx)).abs() < 1e-6);
                let joined = seam(edge.start())[0];
                let wall = result
                    .body
                    .faces()
                    .find(|f| matches!(f.surface(), Surface::Torus(_)))
                    .unwrap();
                let uses = wall
                    .uses()
                    .filter(|u| u.edge().id() == joined)
                    .collect::<Vec<_>>();
                assert_eq!(uses.len(), 2);
                for u in uses {
                    let old = big
                        .face(wall.id())
                        .unwrap()
                        .uses()
                        .find(|v| v.edge().id() == joined && v.record().sense == u.record().sense)
                        .unwrap();
                    assert!(old.record().bound.is_some());
                    // The exact chart inherits the enlarged edge's
                    // recorded accuracy, not the document's default.
                    assert_eq!(u.record().bound.as_deref(), u.edge().accuracy());
                    let scx_brep::EdgeShape::Curve { interval, .. } = u.edge().shape() else {
                        panic!("expected an equatorial arc");
                    };
                    assert!(matches!(
                        &u.record().geom,
                        scx_brep::UseGeom::Pcurve { interval: span, .. } if span == interval
                    ));
                }

                let near = direct::move_faces(&big, &[side], Motion::Offset(mm(5.96)), cx).unwrap();
                let continued = direct::move_faces(
                    &near.body,
                    &near.changes.faces.kept(side),
                    Motion::Offset(mm(0.08)),
                    cx,
                )
                .unwrap();
                assert_eq!(continued.body.edges().len(), g.edges().len());
                assert!((valid(&continued.body, cx) / 64. - valid(g, cx)).abs() < 1e-6);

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
        // The stored coordinates put the plane about 7.8e-11 short of support, well within
        // the resolution: the flat is gone, and the result says what it left out.
        let out = replace(11. * u, cx).unwrap();
        assert!(out.changes.faces.kept(id).is_empty());
        assert!(
            out.report
                .warnings
                .iter()
                .any(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
        );
        assert_eq!(out.body.faces().len(), bar.faces().len());
        valid(&out.body, cx);
        let before = replace(10.9999 * u, cx).unwrap();
        assert_eq!(before.changes.faces.kept(id).len(), 1);
        valid(&before.body, cx);
        let beyond = replace(11.0001 * u, cx).unwrap();
        assert!(beyond.changes.faces.kept(id).is_empty());
        assert_eq!(beyond.body.faces().len(), bar.faces().len());
        valid(&beyond.body, cx);
    }
}

/// A ball cut by a plane across its seam, made four times as large: the scale leaves a record on
/// each piece of the seam.
fn enlarged_ball(cx: &mut Cx<'_>, doc: Document) -> (Brep, FaceId) {
    let ball = scx_make::sphere(&frame(0., 0., 0.), mm(11.), cx)
        .unwrap()
        .body;
    let block = scx_make::block(&frame(-15., -15., -15.), [mm(24.5), mm(30.), mm(30.)], cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&ball, &block, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let mut draft = b.edit();
    draft
        .transform(&Affine::uniform_scaling(Point3::ORIGIN, 4.).unwrap(), &doc)
        .unwrap();
    let big = draft.finish(&doc).unwrap().0;
    let cut = big
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    (big, cut)
}

/// The pieces of the ball's seam: the edges no plane face uses.
fn seam_pieces(b: &Brep, cut: Option<FaceId>) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            matches!(e.shape(), scx_brep::EdgeShape::Curve { .. })
                && e.fins().all(|f| Some(f.face) != cut)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

#[test]
fn an_enlarged_ball_joins_its_seam_over_the_whole_of_it() {
    in_both(|cx| {
        let doc = *cx.doc;
        let (big, cut) = enlarged_ball(cx, doc);
        let pieces = seam_pieces(&big, Some(cut));
        assert_eq!(pieces.len(), 2);
        let full = 4. / 3. * core::f64::consts::PI * 44. * 44. * 44.;
        // As the scale left it, then with the two pieces known to different distances: the
        // joined seam says the larger of them, whichever piece is the one that stays.
        for stated in [None, Some([2e-6, 5e-6]), Some([5e-6, 2e-6])] {
            let mut b = big.clone();
            if let Some(stated) = stated {
                let mut draft = b.edit();
                for (&e, by) in pieces.iter().zip(stated) {
                    draft.edge_mut(e).unwrap().accuracy =
                        Some(std::sync::Arc::new(scx_num::cert::Recorded {
                            acc: scx_num::units::Accuracy::new(mm(by)).unwrap(),
                            basis: scx_num::cert::Basis::Stated,
                        }));
                }
                let wall = big.faces().find(|f| f.id() != cut).unwrap().id();
                draft.write_pcurves(wall, &doc).unwrap();
                b = draft.finish(&doc).unwrap().0;
            }
            let least = pieces
                .iter()
                .filter_map(|&e| b.edge(e).unwrap().accuracy())
                .map(|r| r.acc.length().mm())
                .fold(0., f64::max);
            assert!(least > 0.);
            let whole = direct::move_faces(&b, &[cut], Motion::Offset(mm(6.)), cx).unwrap();
            no_tool(&whole.changes);
            assert!(whole.changes.faces.kept(cut).is_empty());
            assert!((valid(&whole.body, cx) - full).abs() < 1e-6 * full);
            let seam = seam_pieces(&whole.body, None);
            let [seam] = seam.as_slice() else {
                panic!("one seam, not {}", seam.len());
            };
            let edge = whole.body.edge(*seam).unwrap();
            let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
                panic!("a seam has a curve");
            };
            assert!((interval.length() - core::f64::consts::PI).abs() < 1e-9);
            let says = edge.accuracy().unwrap().acc.length().mm();
            assert!(says >= least, "{says} is less than {least}");
            // Its distance from the ball, read here, over the piece put back too.
            for k in 0..=64 {
                let t = interval.min() + interval.length() * f64::from(k) / 64.;
                let off = ((curve.point(t) - Point3::ORIGIN).length() - 44.).abs();
                assert!(off <= says + 1e-13, "{off} past {says}");
            }
            let uses: Vec<_> = whole
                .body
                .faces()
                .flat_map(|f| f.uses().collect::<Vec<_>>())
                .filter(|u| u.edge().id() == *seam)
                .collect();
            assert_eq!(uses.len(), 2);
            for u in uses {
                assert!(u.record().bound.as_ref().unwrap().acc.length().mm() >= least);
                assert!(matches!(
                    &u.record().geom,
                    scx_brep::UseGeom::Pcurve { interval: on, .. } if on == interval
                ));
            }
        }
    });
}

/// Whatever unit of work the limit falls on, joining an enlarged ball's seam is exhausted: never
/// refused as geometry, never another body. A stop set by the caller ends it as one.
#[test]
fn a_limit_or_a_stop_while_a_scaled_seam_is_joined_ends_the_edit() {
    let doc = Document::default();
    let (b, cut) = enlarged_ball(&mut PlainCx::new().cx(&doc), doc);
    let run = |cx: &mut Cx<'_>| direct::move_faces(&b, &[cut], Motion::Offset(mm(6.)), cx);
    let mut full = PlainCx::new();
    let out = run(&mut full.cx(&doc)).unwrap();
    assert_eq!(out.body.faces().len(), 1);
    let total = full.charged();
    assert_eq!(total, out.report.work);
    for limit in (0..total).step_by(usize::try_from(total / 400).unwrap() + 1) {
        let out = run(&mut PlainCx::with_budget(limit).cx(&doc));
        assert_eq!(
            out.as_ref().err().map(scx_offset::OffsetError::kind),
            Some(scx_num::error::ErrorKind::Exhausted),
            "limit {limit} of {total}: {:?}",
            out.err()
        );
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(&mut PlainCx::new().cx_stopping(&doc, &stop)),
        Err(scx_offset::OffsetError::Stopped)
    ));
}

/// The two-flat bar with its wall written as two nets, their points and weights kept to
/// `digits` significant digits as a file might.
fn net_bar(digits: Option<usize>, cx: &mut Cx<'_>, doc: Document) -> Option<(Brep, FaceId)> {
    let bar = scx_make::cylinder(&frame(0., 0., -8.5), mm(11.), mm(17.), cx)
        .unwrap()
        .body;
    let tool = scx_make::block(&frame(-9.5, -15., -15.), [mm(24.5), mm(24.5), mm(30.)], cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&bar, &tool, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let round = |x: f64| match digits {
        Some(d) => format!("{x:.*e}", d - 1).parse().unwrap(),
        None => x,
    };
    let mut draft = stock.edit();
    for f in stock
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
    {
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        let net = scx_nurbs_surface::NurbsSurface::<3>::new(
            net.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
            net.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
            net.points().map(|p| p.map(round)),
            net.weights().map(|w| w.map(|w| round(*w))),
        )
        .unwrap();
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
            .ok()?;
    }
    let cut = stock
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().x.abs() > 0.99))
        .unwrap()
        .id();
    Some((draft.finish(&doc).ok()?.0, cut))
}

/// The volume of the bar of [`net_bar`] with its flats `x` and 9.5 from the axis.
fn net_bar_volume(x: f64) -> f64 {
    let r = 11_f64;
    let segment = |h: f64| {
        if h < r {
            r * r * scx_num::fmath::acos(h / r) - h * (r * r - h * h).sqrt()
        } else {
            0.
        }
    };
    17. * (core::f64::consts::PI * r * r - segment(x) - segment(9.5))
}

#[test]
fn a_bar_of_nets_from_a_file_is_right_or_refused() {
    in_both(|cx| {
        let doc = *cx.doc;
        for digits in [
            None,
            Some(16),
            Some(15),
            Some(14),
            Some(13),
            Some(12),
            Some(10),
            Some(8),
        ] {
            let Some((b, cut)) = net_bar(digits, cx, doc) else {
                assert!(digits.is_some_and(|n| n < 12), "{digits:?}");
                continue;
            };
            let nets = |b: &Brep| {
                b.faces()
                    .filter(|f| matches!(f.surface(), Surface::Nurbs(_)))
                    .count()
            };
            for d in [0.5, 1.49, 1.5, 1.51] {
                let made = direct::move_faces(&b, &[cut], Motion::Offset(mm(d)), cx);
                let Ok(made) = made else {
                    // Within a ten-thousandth of the resolution they always go.
                    assert!(digits.is_some_and(|n| n < 12), "{digits:?} {d}");
                    continue;
                };
                // Read as the one cylinder, or left as they are.
                let left = nets(&made.body);
                assert!(left == 0 || (left == 2 && digits.is_some_and(|n| n < 12)));
                // The wall is about 1200 mm^2, its coordinates under 100.
                let rounded = digits.map_or(0., |n| {
                    format!("1e{}", 2 - n.cast_signed()).parse::<f64>().unwrap()
                });
                let full = net_bar_volume(9.5 + d);
                let error = (valid(&made.body, cx) - full).abs();
                assert!(error < 1e-6 + 1200. * rounded, "{digits:?} {d}: {error}");
                if d == 1.49 {
                    let kept = made.changes.faces.kept(cut);
                    let next = direct::move_faces(&made.body, &kept, Motion::Offset(mm(0.02)), cx);
                    if let Ok(next) = next {
                        assert!(
                            (valid(&next.body, cx) - net_bar_volume(11.)).abs()
                                < 1e-5 + 1200. * rounded
                        );
                    } else {
                        assert!(digits.is_some_and(|n| n < 12), "{digits:?} again");
                    }
                }
            }
        }
    });
}

/// PF7713. A stroke shorter than the resolution can take the last of a flat. What it leaves,
/// 7e-6 high along the whole post, is recorded whichever way the wall's axis is stored.
#[test]
fn a_last_stroke_under_the_resolution_records_what_it_leaves() {
    in_both(|cx| {
        for down in [false, true] {
            let side = (Point3::new(0.6, 0., 0.), Vec3::new(1., 1., 0.));
            let (b, ..) = oblique(down, side, cx);
            let id = b
                .faces()
                .find(|f| {
                    matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().x.abs() > 0.5)
                })
                .unwrap()
                .id();
            let last = 1. - 0.6 / 2_f64.sqrt();
            let near =
                direct::move_faces(&b, &[id], Motion::Offset(mm(last - 1.5e-5)), cx).unwrap();
            let kept = near.changes.faces.kept(id);
            let [face] = kept[..] else {
                panic!("{down}: {kept:?}")
            };
            assert!(near.body.removed().is_empty());
            let end =
                direct::move_faces(&near.body, &[face], Motion::Offset(mm(8e-6)), cx).unwrap();
            assert!(end.changes.faces.kept(face).is_empty());
            let [r] = end.body.removed() else {
                panic!("{down}: {:?}", end.body.removed())
            };
            let depth: f64 = 7e-6;
            let area = 10. * 2. * (depth * (2. - depth)).sqrt();
            // A circular segment fills 2/3 of its rectangle, and a little more.
            assert!(
                r.area >= area * (1. - 1e-6) && r.area <= area * (1. + 1e-6),
                "{down}: {r:?}"
            );
            assert!(r.bound >= area * depth * 2. / 3. && r.bound <= area * depth * (1. + 1e-6));
            assert!((valid(&end.body, cx) - 10. * std::f64::consts::PI).abs() < 1e-8);
        }
    });
}

/// Resize the wall about one end. The flat through y=9 on the opposite
/// end loses that chord when the new radius reaches 9. Restore both
/// original surfaces from the resulting topology, including at contact.
#[test]
fn resize_across_one_chord_and_back() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let post = scx_make::cylinder(&frame(0., 0., -10.), mm(10.), mm(20.), cx)
        .unwrap()
        .body;
    let plane = |p, n| Surface::Plane(scx_surface::Plane::new(Frame::new(p, n, Vec3::X).unwrap()));
    let side = plane(Point3::new(0., 9., 0.), Vec3::Y);
    let split = scx_boolean::split(&post, &scx_boolean::Tool::Surface(&side), cx).unwrap();
    let b = split.done.body.part(&split.back, &doc).unwrap().0;
    let original = valid(&b, cx);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let flat = b
        .faces()
        .find(|f| matches!(f.surface(),Surface::Plane(p) if p.frame().z().as_vec().y.abs()>0.9))
        .unwrap();
    for sign in [-1., 1.] {
        for k in [0.91, 0.9, 0.89] {
            let scale = Affine::from_axes(
                Vec3::X * k,
                Vec3::Y * k,
                Vec3::Z * k,
                Point3::new(0., 0., 10. * sign * (1. - k)),
            );
            let target = plane(
                Point3::new(0., 9., -10. * sign),
                Vec3::Y + Vec3::Z * (sign * 9. * (1. - k) / 20.),
            );
            let mut ask = [
                (wall.id(), wall.surface().transformed(&scale).unwrap().0),
                (flat.id(), target),
            ];
            if sign < 0. {
                ask.reverse();
            }
            let out = direct::replace_faces(&b, &ask, cx).unwrap();
            no_tool(&out.changes);
            let r = 10. * k;
            // Integral of the removed circular segment, zero past tangency.
            let primitive = |x: f64| {
                let t = x.min(r);
                let h = ((r - t) * (r + t)).sqrt();
                r * r * (t * scx_num::fmath::atan2(h, t) - h) + h * h * h / 3.
            };
            let removed = (primitive(9.) - primitive(9. * k)) / (9. * (1. - k));
            let expected = 20. * (std::f64::consts::PI * r * r - removed);
            assert!((valid(&out.body, cx) - expected).abs() < 1e-6);
            let bytes = scx_record::encode(&out.body).unwrap();
            let saved = scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap();
            let mut back = Vec::new();
            for (id, target) in &ask {
                let kept = out.changes.faces.kept(*id);
                assert!(!kept.is_empty());
                for key in kept {
                    let i = out.body.faces().position(|f| f.id() == key).unwrap();
                    let f = saved.faces().nth(i).unwrap();
                    assert!(scx_surface::same_surface(
                        f.surface(),
                        target,
                        &f.bounding_box().unwrap(),
                        saved.resolution()
                    ));
                    back.push((f.id(), b.face(*id).unwrap().surface().clone()));
                }
            }
            let restored = direct::replace_faces(&saved, &back, cx).unwrap();
            assert!((valid(&restored.body, cx) - original).abs() < 1e-6);
        }
    }
}

/// Two side cuts, y = 9.8 and x = 2.1, miss each other on a bar
/// of radius 10 even though their bisector cuts deeply into it.
#[test]
fn unequal_flats_leave_one_at_a_time() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let post = scx_make::cylinder(&frame(0., 0., -8.), mm(10.), mm(16.), cx)
        .unwrap()
        .body;
    let slab = scx_make::block(&frame(-12., -12., -10.), [mm(14.1), mm(21.8), mm(20.)], cx)
        .unwrap()
        .body;
    let stock = scx_boolean::boolean(&post, &slab, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let plane = |b: &Brep, n: Vec3| {
        b.faces().find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(n) > 0.99999)).unwrap().id()
    };
    for tilt in [0., 0.015, -0.015] {
        let b = if tilt == 0. {
            stock.clone()
        } else {
            let cap = plane(&stock, Vec3::Z);
            let turn = Affine::rotation(Point3::new(0., 0., 8.), Vec3::Y, tilt).unwrap();
            let to = stock
                .face(cap)
                .unwrap()
                .surface()
                .transformed(&turn)
                .unwrap()
                .0;
            direct::replace_faces(&stock, &[(cap, to)], cx)
                .unwrap()
                .body
        };
        // At every x the height is 16 - x tan(tilt). The second
        // term integrates to zero on the symmetric Y segment.
        let original = valid(&b, cx);
        let segment = |y: f64| {
            let h = ((10. - y) * (10. + y)).sqrt();
            16. * (100. * scx_num::fmath::atan2(h, y) - y * h)
        };
        let id = plane(&b, Vec3::Y);
        let fixed = plane(&b, Vec3::X);
        let drag = direct::prepare(&b, &[id], cx).unwrap();
        for d in [0.19, 0.2, 0.25, 0.1] {
            let made = drag.apply(Motion::Offset(mm(d)), cx).unwrap();
            no_tool(&made.changes);
            assert_eq!(made.changes.faces.kept(id).is_empty(), d >= 0.2);
            assert_eq!(made.changes.faces.kept(fixed).len(), 1);
            let want = original + segment(9.8) - segment((9.8 + d).min(10.));
            assert!((valid(&made.body, cx) - want).abs() < 1e-6);
        }
    }
}

/// `PF10475`. The flats of [`unequal_flats_leave_one_at_a_time`] between two ends that both lean,
/// alike or against each other. Either flat leaves, and the other stays.
#[test]
fn unequal_flats_leave_between_two_leaning_ends() {
    let segment = |x: f64| {
        let h = ((10. - x) * (10. + x)).sqrt();
        (
            100. * scx_num::fmath::atan2(h, x) - x * h,
            2. / 3. * h * h * h,
        )
    };
    let disk = 100. * std::f64::consts::PI;
    in_both(|cx| {
        for (low, crossed) in [(-0.2_f64, false), (0.2, false), (0.75, true)] {
            let lean = low.abs();
            let long = scx_make::cylinder(&frame(0., 0., -30.), mm(10.), mm(60.), cx)
                .unwrap()
                .body;
            let mut b = flat(&flat(&long, 90., Vec3::Y, 9.8, cx), 0., Vec3::Y, 2.1, cx);
            // The ends pass through (0, 0, 8) and (0, 0, -8) and lean along Y.
            for (t, up) in [(lean, 1.), (low, -1.)] {
                let (sin, cos) = scx_num::fmath::sin_cos(t);
                b = flat(&b, 90., Vec3::new(0., sin, up * cos), 8. * cos, cx);
            }
            // The height over (x, y): 16 less this times y.
            let fall = [lean, low]
                .map(|t| {
                    let (sin, cos) = scx_num::fmath::sin_cos(t);
                    sin / cos
                })
                .iter()
                .sum::<f64>();
            for (n, other) in [(Vec3::Y, 2.1), (Vec3::X, 9.8)] {
                // The ridge of two ends that meet runs inside the Y flat.
                if crossed && n == Vec3::Y {
                    continue;
                }
                let id = facing(&b, n);
                let from = if n == Vec3::Y { 9.8 } else { 2.1 };
                for to in [10., 10.25] {
                    let made = direct::move_faces(&b, &[id], Motion::Offset(mm(to - from)), cx);
                    if crossed {
                        // The ends meet in a ridge on the bar: no two disks bound the wall.
                        // Short of tangency and at it the local edit answers, not this one.
                        assert!(to <= 10. || made.is_err());
                        continue;
                    }
                    let made = made.unwrap();
                    no_tool(&made.changes);
                    assert!(made.changes.faces.kept(id).is_empty());
                    assert_eq!(made.body.faces().count(), 4);
                    let (area, first) = segment(other);
                    let first = if n == Vec3::Y { 0. } else { first };
                    let want = 16. * (disk - area) + fall * first;
                    assert!((valid(&made.body, cx) - want).abs() < 1e-6, "{low} {to}");
                }
            }
        }
    });
}

/// `PF10475`. The same two cuts, 9.8 and 4 from the axis, on a cone's wall: either flat leaves
/// past the wider end, and the other stays.
#[test]
fn unequal_flats_leave_a_frustum() {
    in_both(|cx| {
        for turned in [false, true] {
            // Radius 9.6 to 10.4 over a height of 16, the wider end up or down.
            let radii = if turned { [10.4, 9.6] } else { [9.6, 10.4] };
            let post = scx_make::cone(&frame(0., 0., -8.), radii.map(mm), mm(16.), cx)
                .unwrap()
                .body;
            let b = flat(&flat(&post, 90., Vec3::Y, 9.8, cx), 0., Vec3::Y, 4., cx);
            for (n, from, other) in [(Vec3::Y, 9.8, 4.), (Vec3::X, 4., 9.8)] {
                // Simpson over the radius, from where the plane that stays meets the wall.
                let segment = |r: f64| {
                    let h = (r - other).max(0.) * (r + other);
                    let h = h.sqrt();
                    r * r * scx_num::fmath::atan2(h, other) - other * h
                };
                let low = 9.6_f64.max(other);
                let n_steps = 4000;
                let step = (10.4 - low) / f64::from(n_steps);
                let cut = (0..=n_steps)
                    .map(|i| {
                        let weight = match i {
                            0 => 1.,
                            i if i == n_steps => 1.,
                            i if i % 2 == 1 => 4.,
                            _ => 2.,
                        };
                        weight * segment(low + step * f64::from(i))
                    })
                    .sum::<f64>()
                    * step
                    / 3.
                    * 20.;
                let whole =
                    std::f64::consts::PI * 16. / 3. * (9.6 * 9.6 + 9.6 * 10.4 + 10.4 * 10.4);
                let id = facing(&b, n);
                for to in [10.4, 10.6] {
                    let made =
                        direct::move_faces(&b, &[id], Motion::Offset(mm(to - from)), cx).unwrap();
                    no_tool(&made.changes);
                    assert!(made.changes.faces.kept(id).is_empty());
                    assert_eq!(made.body.faces().count(), 4);
                    assert!((valid(&made.body, cx) - (whole - cut)).abs() < 1e-5, "{to}");
                }
            }
        }
    });
}

/// `PF10475`. A frustum in a mirror: its cone keeps the slope along its own axis, which now runs
/// against the frame's z. The flat at 3.6 goes out part of the way and then altogether, and the
/// body is the plain one's image.
#[test]
fn a_mirrored_frustum_s_flat_goes_as_the_plain_one_s() {
    // The section integrals of two disjoint segments, by the midpoints of 100,000 slices.
    let wants = [
        (9.7, 4_996.255_915, 5),
        (10., 5_010.985_578, 5),
        (10.4, 5_015.860_763, 4),
    ];
    in_both(|cx| {
        let doc = *cx.doc;
        let post = scx_make::cone(&frame(0., 0., -8.), [mm(9.6), mm(10.4)], mm(16.), cx)
            .unwrap()
            .body;
        let b = flat(&flat(&post, 90., Vec3::Y, 9.8, cx), 0., Vec3::Y, 3.6, cx);
        let id = facing(&b, Vec3::X);
        let mirror = Affine::reflection(Point3::ORIGIN, Vec3::Z).unwrap();
        // One flat alone, still on the wide end: it went whole.
        let mut draft = flat(&post, 0., Vec3::Y, 9.8, cx).edit();
        draft.transform(&mirror, &doc).unwrap();
        let one = draft.finish(&doc).unwrap().0;
        let side = facing(&one, Vec3::X);
        let made = direct::move_faces(&one, &[side], Motion::Offset(mm(0.2)), cx).unwrap();
        assert!((valid(&made.body, cx) - 5_024.353_886).abs() < 2e-6);
        assert_eq!(made.changes.faces.kept(side).len(), 1);
        let turn = Affine::rotation(Point3::new(1., 2., 3.), Vec3::X, 1.1).unwrap();
        for maps in [vec![], vec![mirror], vec![mirror, turn], vec![turn, mirror]] {
            let mut draft = b.edit();
            for map in &maps {
                draft.transform(map, &doc).unwrap();
            }
            let b = draft.finish(&doc).unwrap().0;
            for (to, want, faces) in wants {
                let made = direct::move_faces(&b, &[id], Motion::Offset(mm(to - 3.6)), cx).unwrap();
                no_tool(&made.changes);
                let v = valid(&made.body, cx);
                assert!((v - want).abs() < 2e-6, "{} {to}: {v}", maps.len());
                assert_eq!(made.body.faces().count(), faces);
                assert_eq!(made.changes.faces.kept(id).len(), faces - 4);
            }
        }
    });
}

#[test]
fn the_square_and_sloping_ends_keep_their_short_pieces_of_a_side_chord() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (s, c) = scx_num::fmath::sin_cos(0.04);
    let axis = Vec3::new(-s, 0., c);
    let across = Vec3::new(c, 0., s);
    let o = Point3::new(-1., 1., 0.4);
    let f = Frame::new(o - axis * 8.5, axis, across).unwrap();
    let bar = scx_make::cylinder(&f, mm(11.), mm(17.), cx).unwrap().body;
    let slab = scx_make::block(&frame(-10., -11.5, -9.25), [20., 23., 18.5].map(mm), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&slab, &bar, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let id = b.faces().find(|f| {
        matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().dot(axis) > 1. - 1e-12)
    }).unwrap().id();
    let volume = valid(&b, cx);
    // In the radial coordinate u the chord at y = 11.5 runs from
    // -tip to tip. On the moved end z = 0.4 + (8.5 + d)c + us.
    let tip = (121_f64 - 10.5 * 10.5).sqrt();
    for (sign, delta) in [
        (1., -4e-7),
        (1., -1e-7),
        (1., 0.),
        (1., 6e-7),
        (1., 1e-5),
        (1., 5e-6),
        (-1., 1e-5),
    ] {
        let d = (8.85 - sign * tip * s) / c - 8.5 + sign * delta;
        let target = b
            .face(id)
            .unwrap()
            .surface()
            .transformed(&Affine::translation(axis * d))
            .unwrap()
            .0;
        for explicit in [false, true] {
            let edit = if explicit {
                direct::replace_faces(&b, &[(id, target.clone())], cx)
            } else {
                direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx)
            }
            .unwrap();
            let made = &edit.body;
            assert!(valid(made, cx) > volume);
            no_tool(&edit.changes);
            let kept = edit.changes.faces.kept(id);
            assert_eq!(kept.len(), 1);
            if explicit {
                assert_eq!(made.face(kept[0]).unwrap().surface(), &target);
            }
            if delta < -1e-7 {
                // Just before contact the arc is still longer than
                // a zone, even when its projection is shorter.
                let u = (8.85 - (8.5 + d) * c) / s;
                let end = o + axis * (8.5 + d);
                let a = end + across * tip + Vec3::Y * 10.5;
                let z = end + across * u + Vec3::Y * (121. - u * u).sqrt();
                assert!(made.edges().any(|e| {
                    let p = e.start().point();
                    let q = e.end().point();
                    (a.distance(p) < 1e-7 && z.distance(q) < 1e-7)
                        || (a.distance(q) < 1e-7 && z.distance(p) < 1e-7)
                }));
            }
            if delta > 0. {
                // All three vertices have to be distinct even though the
                // two planes are less than one zone apart at the near tip.
                let common = (8.85 - (8.5 + d) * c) / s;
                for u in [-tip, common, tip] {
                    let t = (8.5 + d).min((8.85 - u * s) / c);
                    let want = o + Vec3::Y * 10.5 + axis * t + across * u;
                    assert!(made.vertices().any(|v| v.point().distance(want) < 1e-7));
                }
            }
            let back = direct::move_faces(made, &kept, Motion::Offset(mm(-d)), cx).unwrap();
            assert!((valid(&back.body, cx) - volume).abs() < 1e-7);
        }
    }
}

/// A bar of radius 10 between z = -10 and 10, cut by an end that leans `lean` degrees towards
/// `turn`, through z = 10 at 3 from the axis, and by upright sides (their direction, their
/// distance). The planes that bound it, the square end first and the leaning one third.
fn leaning_end(
    [lean, turn]: [f64; 2],
    sides: &[[f64; 2]],
    cx: &mut Cx<'_>,
) -> (Brep, Vec<(Vec3, f64)>) {
    let turned = |deg: f64| {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        Vec3::new(c, s, 0.)
    };
    let (s, c) = scx_num::fmath::sin_cos(lean.to_radians());
    let n = turned(turn) * s + Vec3::Z * c;
    let mut planes = vec![(Vec3::Z, 10.), (-Vec3::Z, 10.), (n, 3. * s + 10. * c)];
    planes.extend(sides.iter().map(|&[deg, off]| (turned(deg), off)));
    let mut b = scx_make::cylinder(&frame(0., 0., -10.), mm(10.), mm(30.), cx)
        .unwrap()
        .body;
    for &(n, off) in planes.iter().filter(|(n, _)| *n != -Vec3::Z) {
        let x = n.cross(if n.x.abs() < 0.6 { Vec3::X } else { Vec3::Y });
        let x = x.normalized().unwrap().as_vec();
        let y = n.cross(x);
        let at = Point3::ORIGIN + n * off - (x + y) * 60.;
        let tool = scx_make::block(
            &Frame::new(at, n, x).unwrap(),
            [120., 120., 60.].map(mm),
            cx,
        )
        .unwrap()
        .body;
        b = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
    }
    (b, planes)
}

/// Every corner of the bar behind `planes`: where two of them meet the wall, or three meet
/// within it.
fn corners(planes: &[(Vec3, f64)]) -> Vec<Point3> {
    let mut out = Vec::new();
    let mut add = |p: Point3| {
        if planes.iter().all(|(n, c)| n.dot(p.to_vec()) <= c + 1e-11) {
            out.push(p);
        }
    };
    for (i, &(n, c)) in planes.iter().enumerate() {
        for (j, &(m, e)) in planes.iter().enumerate().skip(i + 1) {
            let run = n.cross(m);
            if run.length() < 1e-9 {
                continue;
            }
            let at = Point3::ORIGIN + (m.cross(run) * c + run.cross(n) * e) / run.dot(run);
            for &(w, f) in planes.iter().skip(j + 1) {
                let rate = w.dot(run);
                if rate.abs() > 1e-9 {
                    let p = at + run * ((f - w.dot(at.to_vec())) / rate);
                    if p.x * p.x + p.y * p.y < 100. {
                        add(p);
                    }
                }
            }
            let a = run.x * run.x + run.y * run.y;
            let b = at.x * run.x + at.y * run.y;
            let disc = b * b - a * (at.x * at.x + at.y * at.y - 100.);
            if a > 1e-15 && disc > 0. {
                for root in [disc.sqrt(), -disc.sqrt()] {
                    add(at + run * ((root - b) / a));
                }
            }
        }
    }
    out
}

/// The end `pick` of [`leaning_end`] and how far it goes to stand `past` the tip of the side
/// `side`, on the end of its chord that `sign` names.
fn to_tip(planes: &[(Vec3, f64)], pick: usize, side: usize, sign: f64) -> f64 {
    let [(n, c), (m, e), (w, off)] = [pick, 2 - pick, side].map(|i| *planes.get(i).unwrap());
    let across = Vec3::new(-w.y, w.x, 0.) * sign;
    let at = w * off + across * (100. - off * off).sqrt();
    let tip = at + Vec3::Z * ((e - m.dot(at)) / m.z);
    n.dot(tip) - c
}

fn end_of(b: &Brep, (n, c): (Vec3, f64)) -> FaceId {
    let mut all = b.faces().filter(|f| {
        f.outward_flat()
            .is_some_and(|(p, m)| (m - n).length() < 1e-9 && (n.dot(p.to_vec()) - c).abs() < 1e-7)
    });
    let id = all.next().unwrap().id();
    assert!(all.next().is_none());
    id
}

/// Lean and turn, sides, the end picked, the side and which end of its chord, how far past
/// the tip, corners, how far off, whether the way back is built.
type Case<'a> = (
    [f64; 2],
    &'a [[f64; 2]],
    usize,
    (usize, f64),
    f64,
    usize,
    f64,
    bool,
);

/// Beside the tip of a side's chord every corner stands where the planes and the wall meet, the
/// two ends of an edge of one to two resolutions apart too. Only corners within the resolution
/// of each other are one.
#[test]
fn an_end_beside_a_tip_keeps_every_corner() {
    let two: &[[f64; 2]] = &[[90., 9.5], [-90., 7.]];
    let slight = 0.04_f64.to_degrees();
    let cases: [Case<'_>; 7] = [
        // A chord of 1.8e-5 on the leaning end, which the cut puts there.
        ([slight, 35.], two, 0, (4, 1.), 6e-7, 10, 1e-6, true),
        // One of 2e-5 on the square end.
        ([10., 80.], two, 2, (3, 1.), 6e-7, 10, 1e-6, false),
        // An arc of 9e-6: its two ends are one.
        ([20., 35.], &[[90., 8.]], 0, (3, 1.), 3e-6, 5, 1e-5, true),
        // The wall is cut away on the side where an arc would be short.
        (
            [1., 80.],
            &[[90., 9.999]],
            2,
            (3, -1.),
            -1e-7,
            6,
            1e-9,
            true,
        ),
        // The free tip is the end of a short arc on the way back.
        ([slight, 35.], two, 0, (3, 1.), 6e-7, 10, 1e-9, true),
        ([slight, 35.], two, 0, (3, 1.), 9e-6, 10, 1e-9, true),
        ([slight, 0.], &[[90., 8.]], 0, (3, 1.), 6e-7, 6, 1e-9, true),
    ];
    for (k, (lean, sides, pick, (side, sign), past, count, off, returns)) in
        cases.into_iter().enumerate()
    {
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let cx = &mut pc.cx(&doc);
        let (b, planes) = leaning_end(lean, sides, cx);
        let volume = valid(&b, cx);
        let d = to_tip(&planes, pick, side, sign) + past;
        let id = end_of(&b, planes[pick]);
        let edit = direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx)
            .unwrap_or_else(|e| panic!("case {k}: {e:?}"));
        valid(&edit.body, cx);
        let mut moved = planes.clone();
        moved[pick].1 += d;
        let kept = edit.changes.faces.kept(id);
        assert_eq!(kept, [end_of(&edit.body, moved[pick])], "case {k}");
        assert_eq!(edit.body.vertices().count(), count, "case {k}");
        for p in corners(&moved) {
            assert!(
                edit.body.vertices().any(|v| v.point().distance(p) <= off),
                "case {k}: no corner at {p:?}"
            );
        }
        if returns {
            let back = direct::move_faces(&edit.body, &kept, Motion::Offset(mm(-d)), cx)
                .unwrap_or_else(|e| panic!("case {k}, back: {e:?}"));
            assert!((valid(&back.body, cx) - volume).abs() < 1e-7, "case {k}");
            assert_eq!(back.body.vertices().count(), b.vertices().count());
        }
    }
}

/// Whatever unit of work the limit falls on, an end cut on the way to its place is exhausted.
/// A stop ends it as one.
#[test]
fn a_limit_or_a_stop_beside_a_tip_ends_the_edit() {
    let doc = Document::default();
    let (b, planes) = leaning_end(
        [0.04_f64.to_degrees(), 35.],
        &[[90., 9.5], [-90., 7.]],
        &mut PlainCx::new().cx(&doc),
    );
    let id = end_of(&b, planes[0]);
    let d = to_tip(&planes, 0, 3, 1.) + 9e-6;
    let run = |cx: &mut Cx<'_>| direct::move_faces(&b, &[id], Motion::Offset(mm(d)), cx);
    let mut full = PlainCx::new();
    let out = run(&mut full.cx(&doc)).unwrap();
    let total = full.charged();
    assert_eq!(total, out.report.work);
    for limit in 0..total {
        let out = run(&mut PlainCx::with_budget(limit).cx(&doc));
        assert_eq!(
            out.as_ref().err().map(scx_offset::OffsetError::kind),
            Some(scx_num::error::ErrorKind::Exhausted),
            "limit {limit} of {total}: {:?}",
            out.err()
        );
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(&mut PlainCx::new().cx_stopping(&doc, &stop)),
        Err(scx_offset::OffsetError::Stopped)
    ));
}
