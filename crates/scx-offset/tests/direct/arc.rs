// Written for solidcorex. Apache-2.0.
//! A bevel that passes the end of the round beside it: volumes from the closed form, where the
//! contact is read, and what may stand in its way.
use super::*;
use scx_blend::Chamfer;
use scx_brep::op::{Proofs, Settings};
use scx_local::{LocalError, LocalRefusal, MoveRefusal};
use scx_offset::PastEnd;

const R: f64 = 2.;
const SIDE: f64 = 20.;

/// A block with its edge along x rounded by [`R`] and the edge along y chamfered, `s` down and
/// `k s` along the top.
fn bevelled(s: f64, k: f64, cx: &mut Cx<'_>) -> Brep {
    rounded_and_bevelled(false, s, k, cx)
}
/// The same, with the far edge along x rounded too for `both`.
fn rounded_and_bevelled(both: bool, s: f64, k: f64, cx: &mut Cx<'_>) -> Brep {
    let b = scx_make::block(&Frame::WORLD, [mm(SIDE); 3], cx)
        .unwrap()
        .body;
    let edge = |b: &Brep, test: fn(Point3) -> bool| {
        b.edges()
            .find(|e| [e.start(), e.end()].iter().all(|v| test(v.point())))
            .unwrap()
            .id()
    };
    let mut blend = |b: &Brep, edges, size, section| {
        let ask = BlendAsk {
            edges,
            size,
            section,
        };
        scx_blend::blend(b, &[ask], cx).unwrap().done.body
    };
    let near = edge(&b, |p| p.y.abs() < 1e-7 && (p.z - SIDE).abs() < 1e-7);
    let mut rounds = vec![near];
    if both {
        rounds.push(edge(&b, |p| {
            (p.y - SIDE).abs() < 1e-7 && (p.z - SIDE).abs() < 1e-7
        }));
    }
    let b = blend(&b, rounds, Size::Radius(mm(R)), Section::Circle);
    let end = edge(&b, |p| p.x.abs() < 1e-7 && (p.z - SIDE).abs() < 1e-7);
    let along = b
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(_)) && level(f.surface(), Vec3::Z) && {
                let Surface::Plane(p) = f.surface() else {
                    unreachable!()
                };
                (p.frame().origin().z - SIDE).abs() < 1e-7
            }
        })
        .unwrap()
        .id();
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(k * s),
        second: mm(s),
        along,
    });
    blend(&b, vec![end], size, Section::Chord)
}
fn level(s: &Surface, n: Vec3) -> bool {
    matches!(s, Surface::Plane(p) if p.frame().z().as_vec().cross(n).length() < 1e-9)
}
/// The bevel's outward normal.
fn out(k: f64) -> Vec3 {
    Vec3::new(-1., 0., k) * (1. + k * k).sqrt().recip()
}
fn bevel(b: &Brep, n: Vec3) -> FaceId {
    b.faces().find(|f| level(f.surface(), n)).unwrap().id()
}
/// The bevel's travel from setback `a` to setback `b`.
fn stroke(a: f64, b: f64, k: f64) -> f64 {
    (a - b) * k / (1. + k * k).sqrt()
}
/// What is left at setback `s`. At depth z under the top the bevel takes k (s - z) of the length,
/// over all of the width but r - sqrt(2 r z - z^2) for z < r; with z = r (1 - cos t) that is an
/// integral of sines and cosines up to the depth reached.
fn left(s: f64, k: f64) -> f64 {
    left_of(1., s, k)
}
/// The same, with `rounds` such edges.
fn left_of(rounds: f64, s: f64, k: f64) -> f64 {
    let quarter = core::f64::consts::FRAC_PI_4;
    let t = if s >= R {
        2. * quarter
    } else {
        scx_num::fmath::acos(1. - s / R)
    };
    let (sin, cos) = scx_num::fmath::sin_cos(t);
    let missing =
        R * R * ((s - R) * (1. - cos - 0.5 * (t - sin * cos)) + R * sin * sin * (0.5 - sin / 3.));
    scx_num::fmath::powi(SIDE, 3)
        - rounds * R * R * (1. - quarter) * SIDE
        - k * (0.5 * SIDE * s * s - rounds * missing)
}
fn go(b: &Brep, id: FaceId, d: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let made = direct::move_faces(b, &[id], Motion::Offset(mm(d)), cx).unwrap();
    no_tool(&made.changes);
    let kept = made.changes.faces.kept(id);
    let [face] = kept.as_slice() else {
        panic!("{} pieces of the bevel", kept.len())
    };
    (made.body, *face)
}

/// Setbacks short of the round's radius, at it and past it, one after another and back.
#[test]
fn a_bevel_passes_the_round_to_the_closed_form_volume() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        for k in [1., 0.25, 3.] {
            let doc = Document::default();
            let mut pc = PlainCx::new();
            let plain = &mut pc.cx(&doc);
            let cx = &mut Cx::new(&doc, &settings, plain.scratch, plain.stop, plain.trace);
            let b = bevelled(1., k, cx);
            let id = bevel(&b, out(k));
            for to in [1.5, 2., 2.5, 4.] {
                let (there, face) = go(&b, id, stroke(1., to, k), cx);
                let v = valid(&there, cx);
                assert!((v - left(to, k)).abs() < 1e-6, "{proofs:?} {k} {to}: {v}");
                assert_eq!(there.faces().len(), 8);
                let (back, _) = go(&there, face, stroke(to, 1., k), cx);
                let v = valid(&back, cx);
                assert!((v - left(1., k)).abs() < 1e-6, "{proofs:?} {k} {to}: {v}");
                assert_eq!(back.edges().len(), b.edges().len());
            }
        }
    }
}

/// The same moves with the part turned and far from the origin, and with the bevel's own chart
/// starting far along it: the round is passed or not by its size alone.
#[test]
fn a_bevel_passes_the_round_wherever_the_part_and_its_chart_stand() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), 0.83).unwrap();
    let far = Affine::translation(Vec3::new(63000., -22050., 69300.));
    for to in [R - 1e-4, R - 1e-6, R, R + 1e-6, R + 1e-4] {
        let mut said = Vec::new();
        for maps in [&[][..], std::slice::from_ref(&turn), &[turn, far]] {
            let mut draft = bevelled(1., 1., cx).edit();
            let mut n = out(1.);
            for m in maps {
                draft.transform(m, &doc).unwrap();
                n = m.apply_vec(n);
            }
            let b = draft.finish(&doc).unwrap().0;
            let id = bevel(&b, n);
            let (there, face) = go(&b, id, stroke(1., to, 1.), cx);
            assert!((valid(&there, cx) - left(to, 1.)).abs() < 2e-4);
            let (back, _) = go(&there, face, stroke(to, 1., 1.), cx);
            assert!((valid(&back, cx) - left(1., 1.)).abs() < 2e-4);
            said.push([
                there.edges().len(),
                there.vertices().len(),
                back.edges().len(),
            ]);
        }
        assert!(said.iter().all(|s| *s == said[0]), "{to}: {said:?}");
    }
    let b = bevelled(1., 1., cx);
    let id = bevel(&b, out(1.));
    let along = Vec3::new(1., 0., 1.) * 0.5_f64.sqrt();
    let plane = |s: f64, slip: f64| {
        let at = Point3::new(0., 0., SIDE - s) + along * slip;
        Surface::Plane(scx_surface::Plane::new(
            Frame::new(at, out(1.), Vec3::Y).unwrap(),
        ))
    };
    let mut body = b;
    let mut face = id;
    for s in [1.5, 2.5, 1.] {
        let made = direct::replace_faces(&body, &[(face, plane(s, 1e6))], cx).unwrap();
        face = *made.changes.faces.kept(face).first().unwrap();
        body = made.body;
        assert!((valid(&body, cx) - left(s, 1.)).abs() < 1e-5);
    }
}

/// A post clear of the bevel stays whole. One the bevel would run into is refused going in: the
/// piece cut off would take the post's top with it. One that stands in the bevel already comes
/// out of it as far as the bevel comes back.
#[test]
fn a_bevel_passes_a_post_only_where_it_stands_clear() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let post = |x: f64, s: f64, cx: &mut Cx<'_>| {
        let b = bevelled(s, 1., cx);
        let tool = scx_make::block(&frame(x, 7., 19.), [mm(3.), mm(4.), mm(9.)], cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    };
    let over = 3. * 4. * 8.;
    let b = post(12., 1., cx);
    let id = bevel(&b, out(1.));
    for to in [2., 2.5, 4.] {
        let (there, face) = go(&b, id, stroke(1., to, 1.), cx);
        assert!((valid(&there, cx) - left(to, 1.) - over).abs() < 1e-6);
        let (back, _) = go(&there, face, stroke(to, 1., 1.), cx);
        assert!((valid(&back, cx) - left(1., 1.) - over).abs() < 1e-6);
    }
    // Up to the round the post stays whole and stands out over the bevel, which goes on under it on the plane of the top:
    // that is where it stops, and where the next face takes over too.
    let near = post(1.25, 1., cx);
    let id = bevel(&near, out(1.));
    for to in [1.5, 2.] {
        let by = Motion::Offset(mm(stroke(1., to, 1.)));
        for past in [PastEnd::AsBefore, PastEnd::CutThrough, PastEnd::Stop] {
            let made = direct::move_faces_with(&near, &[id], by, past, cx).unwrap();
            let v = valid(&made.body, cx);
            assert!((v - left(to, 1.) - over).abs() < 1e-6, "{past:?} {to}: {v}");
        }
    }
    let refused = |b: &Brep, d: f64, cx: &mut Cx<'_>| {
        let id = bevel(b, out(1.));
        let made = direct::move_faces(b, &[id], Motion::Offset(mm(d)), cx);
        let Err(e) = made else {
            panic!("the post's top went with the piece cut off");
        };
        e
    };
    let near = post(1.25, 1., cx);
    let e = refused(&near, stroke(1., 2.5, 1.), cx);
    assert!(
        matches!(
            e,
            scx_offset::OffsetError::Unsupported(
                scx_offset::OffsetUnsupported::TopologyChanges { .. }
            )
        ),
        "{e:?}"
    );
    // From the contact on, too.
    let b = post(1.25, 1., cx);
    let (there, id) = go(&b, bevel(&b, out(1.)), stroke(1., 2., 1.), cx);
    assert!(
        direct::move_faces(&there, &[id], Motion::Offset(mm(stroke(2., 2.5, 1.))), cx).is_err()
    );
    // One that stands in the bevel, which comes back to x = 1.5 at the top, stands in it still by
    // its first 0.25: with that prism under it, the union of the two (PF9058, refused before).
    let near = post(1.25, 2.5, cx);
    // So it is for a saved feature, and where the bevel cuts through to the post's front. To stop on the plane of the top, which
    // ends at the post, would leave a groove before the post; that isn't built, and the refusal names the other choice.
    let id = bevel(&near, out(1.));
    let by = Motion::Offset(mm(stroke(2.5, 1.5, 1.)));
    let under = 0.5 * 0.25 * 0.25 * 4.;
    for past in [PastEnd::AsBefore, PastEnd::CutThrough] {
        let made = direct::move_faces_with(&near, &[id], by, past, cx).unwrap();
        let v = valid(&made.body, cx);
        assert!(
            (v - left(1.5, 1.) - over - under).abs() < 1e-6,
            "{past:?}: {v}"
        );
    }
    let e = direct::move_faces_with(&near, &[id], by, PastEnd::Stop, cx).unwrap_err();
    let named = matches!(
        &e,
        scx_offset::OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
            MoveRefusal::PastFold { face, way: PastEnd::Stop, .. }
        ))) if *face == id
    );
    assert!(named && e.to_string().contains("cut through"), "{e}");
}

/// A tab on the round stands outside it, yet behind the planes of the block's faces. Past the
/// round's end the piece cut off would take part of it along. That is refused, whether the tab
/// stands clear of the bevel at first or in it.
#[test]
fn a_bevel_does_not_shorten_a_tab_on_the_round() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for x in [0.8, 0.2] {
        let b = bevelled(1., 1., cx);
        let tool = scx_make::block(&frame(x, 0.1, 19.3), [mm(2.), mm(0.85), mm(0.2)], cx)
            .unwrap()
            .body;
        let b = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        valid(&b, cx);
        for to in [2.5, 3.] {
            let made = direct::move_faces(
                &b,
                &[bevel(&b, out(1.))],
                Motion::Offset(mm(stroke(1., to, 1.))),
                cx,
            );
            assert!(
                matches!(
                    made,
                    Err(scx_offset::OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::TopologyChanges { .. }
                    ))
                ),
                "{x} {to}: {:?}",
                made.map(|m| valid(&m.body, cx))
            );
        }
    }
}

/// A round at both ends: either arc, or both at once, and the bevel's two sides come back.
#[test]
fn a_bevel_passes_the_rounds_at_both_its_ends() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let plain = &mut pc.cx(&doc);
        let cx = &mut Cx::new(&doc, &settings, plain.scratch, plain.stop, plain.trace);
        let b = rounded_and_bevelled(true, 1., 1., cx);
        let id = bevel(&b, out(1.));
        for to in [1.5, 2., 2.5, 4.] {
            let (there, face) = go(&b, id, stroke(1., to, 1.), cx);
            let v = valid(&there, cx);
            assert!(
                (v - left_of(2., to, 1.)).abs() < 1e-6,
                "{proofs:?} {to}: {v}"
            );
            assert_eq!(there.faces().len(), 9);
            if to == R {
                // Both corners close in one point each: refused by name, as solidcore does.
                continue;
            }
            let (back, _) = go(&there, face, stroke(to, 1., 1.), cx);
            let v = valid(&back, cx);
            assert!(
                (v - left_of(2., 1., 1.)).abs() < 1e-6,
                "{proofs:?} {to}: {v}"
            );
            assert_eq!(back.edges().len(), b.edges().len());
        }
    }
}

/// A bore down through the bevel is cut with the corner. Its share lies under the bevel's slope,
/// which is level across the bore's axis: the depth at the axis over the bore's section.
#[test]
fn a_bevel_passes_the_round_with_a_bore_through_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (x, r) = (0.5, 0.2);
    let bored = |s: f64, cx: &mut Cx<'_>| {
        let b = bevelled(s, 1., cx);
        let tool = scx_make::cylinder(&frame(x, 9., -5.), mm(r), mm(40.), cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body
    };
    let hole = |s: f64| core::f64::consts::PI * r * r * (SIDE - s + x);
    let b = bored(1., cx);
    let id = bevel(&b, out(1.));
    for to in [1.5, 2., 2.5, 4.] {
        let (there, _) = go(&b, id, stroke(1., to, 1.), cx);
        let v = valid(&there, cx);
        assert!((v - left(to, 1.) + hole(to)).abs() < 1e-6, "{to}: {v}");
    }
}

/// The round written as a net. The bevel goes in past it with promotion on or off, and with it off
/// the net is never read as a cylinder.
#[test]
fn a_bevel_passes_a_round_written_as_a_net() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let plain = &mut pc.cx(&doc);
    let stock = bevelled(1., 1., plain);
    let mut draft = stock.edit();
    let round = wall(&stock);
    let f = stock.face(round).unwrap();
    let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
    draft.face_mut(round).unwrap().surface =
        Surface::Nurbs(std::sync::Arc::new(net).with_smooth_periods());
    draft
        .write_pcurves_fitting(
            round,
            &doc,
            Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let b = draft.finish(&doc).unwrap().0;
    let id = bevel(&b, out(1.));
    for off in [false, true] {
        let settings = Settings::new().with_geometry_promotion_disabled(off);
        let cx = &mut Cx::new(&doc, &settings, plain.scratch, plain.stop, plain.trace);
        for to in [1.5, 2., 2.5, 4.] {
            let (there, _) = go(&b, id, stroke(1., to, 1.), cx);
            let v = valid(&there, cx);
            assert!((v - left(to, 1.)).abs() < 1e-6, "{off} {to}: {v}");
            assert!(
                !off || !there
                    .faces()
                    .any(|f| matches!(f.surface(), Surface::Cylinder(_)))
            );
        }
    }
}

/// The top moved with the bevel named, once the bevel has been moved past the end of the round
/// (PF8216 with PR #395): the bevel ends on the round, so it comes off first and goes back last.
/// The top is a full face of the block over which both blends keep their sizes, so it moves the
/// volume by its area. The bevel then goes back as from any other body.
///
/// Rounds at both ends that the bevel just reaches, at their radius, are left out: the bevel's
/// move back from there is refused by name, and under a sampled proof the top's is too.
#[test]
fn a_bevel_past_the_round_still_follows_the_top_they_stand_on() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let doc = Document::default();
        let mut pc = PlainCx::new();
        let plain = &mut pc.cx(&doc);
        let cx = &mut Cx::new(&doc, &settings, plain.scratch, plain.stop, plain.trace);
        for (both, sizes) in [(false, &[1.5, 2., 2.5, 4.][..]), (true, &[1.5, 2.5, 4.])] {
            let rounds = if both { 2. } else { 1. };
            let b = rounded_and_bevelled(both, 1., 1., cx);
            let id = bevel(&b, out(1.));
            for &to in sizes {
                let (there, face) = go(&b, id, stroke(1., to, 1.), cx);
                let top = there
                    .faces()
                    .find(|f| {
                        level(f.surface(), Vec3::Z)
                            && f.uses()
                                .all(|u| (u.edge().start().point().z - SIDE).abs() < 1e-7)
                    })
                    .unwrap()
                    .id();
                for d in [0.3, -0.3] {
                    let what = format!("{proofs:?} both {both} to {to} top {d}");
                    let moved = direct::prepare_with_chamfers(&there, &[top], &[face], cx)
                        .and_then(|p| p.apply(Motion::Offset(mm(d)), cx))
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let v = valid(&moved.body, cx);
                    let want = left_of(rounds, to, 1.) + SIDE * SIDE * d;
                    assert!((v - want).abs() < 1e-6, "{what}: {v} for {want}");
                    let face = moved.changes.faces.kept(face)[0];
                    let (back, _) = go(&moved.body, face, stroke(to, 1., 1.), cx);
                    let v = valid(&back, cx);
                    let want = left_of(rounds, 1., 1.) + SIDE * SIDE * d;
                    assert!((v - want).abs() < 1e-6, "{what} back: {v} for {want}");
                }
            }
        }
    }
}
