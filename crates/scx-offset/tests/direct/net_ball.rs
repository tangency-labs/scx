// Written for solidcorex. Apache-2.0.
//! PF9549. A ball's wall held as a net that ends at the mouth it is cut by. Moved, the mouth's
//! crossing runs off that end, and the bevel's cone, continued down into the ball, crosses it again
//! near the far pole. The wall must stay the part of the ball it was.
use super::round::two_disks;
use super::*;
use core::f64::consts::PI;
use scx_blend::Chamfer;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Proofs;

/// The bevel's circles, `(y, radius)`: 0.1 in along the ball from the mouth, and 0.1 out on the side.
fn bevel() -> [(f64, f64); 2] {
    let a = scx_num::fmath::asin(0.4) - 0.02;
    let (s, c) = (scx_num::fmath::sin(a), scx_num::fmath::cos(a));
    [(8. + 5. * s, 5. * c), (10., 21_f64.sqrt() + 0.1)]
}

/// A cube of 20 about the origin less a ball of 5 at `(0, 8, 0)`, its poles along Y and its mouth
/// chamfered 0.1; or with `boss` the ball joined to it and the edge round it filled at 0.3. Every
/// curved face is on its net over its own box. And the ball's wall.
fn part(boss: bool, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let at = Frame::new(Point3::new(0., 8., 0.), Vec3::Y, Vec3::X).unwrap();
    let ball = scx_make::sphere(&at, mm(5.), cx).unwrap().body;
    let op = if boss {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let cut = boolean(&cube(cx), &ball, op, cx).unwrap().body;
    let mouth = cut
        .edges()
        .find(|e| {
            let p = e.start().point();
            e.start().id() == e.end().id() && (p.y - 10.).abs() < 1e-9 && p.x.abs() < 9.
        })
        .unwrap()
        .id();
    let (size, section) = if boss {
        (Size::Radius(mm(0.3)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(0.1))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: vec![mouth],
        size,
        section,
    };
    let body = scx_blend::blend(&cut, &[ask], cx).unwrap().done.body;
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    (on_nets(&body, cx), wall)
}

/// `body` with every curved face on its net over its own box.
fn on_nets(body: &Brep, cx: &Cx<'_>) -> Brep {
    let mut d = body.edit();
    for f in body.faces() {
        if !matches!(f.surface(), Surface::Plane(_)) {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            d.face_mut(f.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        }
    }
    d.finish(cx.doc).unwrap().0
}

/// The cube less the disks of the ball moved `by` and of the standing bevel, layer by layer. The
/// ball's net ends at the bevel and goes on along its meridians' tangents there, a cone.
fn left(by: Vec3) -> f64 {
    let [low, top] = bevel();
    let c = 8. + by.y;
    let n = 40_000;
    let h = (15. - c) / f64::from(n);
    let sum: f64 = (0..n)
        .map(|i| {
            let y = c - 5. + (f64::from(i) + 0.5) * h;
            let cone = if y > 9.4 {
                low.1 + (y - low.0) * (top.1 - low.1) / (top.0 - low.0)
            } else {
                0.
            };
            let past = y - by.y - low.0;
            let ball = if past > 0. {
                low.1 - past * (low.0 - 8.) / low.1
            } else {
                (25. - (y - c) * (y - c)).max(0.).sqrt()
            };
            two_disks(ball, cone, scx_num::fmath::hypot(by.x, by.z))
        })
        .sum();
    8000. - sum * h
}

/// `run` with geometry promotion disabled, under Prove and under Sample: the moved wall's net is not
/// read as a ball. The bevel's, which stays, is still read as a cone to be continued.
fn unread(run: impl Fn(&mut Cx<'_>)) {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = cx
            .settings
            .with_geometry_promotion_disabled(true)
            .with_proofs(proofs);
        run(&mut Cx::new(&doc, &settings, cx.scratch, cx.stop, cx.trace));
    }
}

#[test]
fn a_ball_on_its_net_stays_the_part_it_was() {
    unread(|cx| {
        let (body, wall) = part(false, cx);
        for by in [
            Vec3::X * 0.002,
            Vec3::X * 0.01,
            Vec3::X * 0.09,
            Vec3::Y * -0.01,
            Vec3::Y * 0.05,
        ] {
            let done = direct::move_faces(&body, &[wall], Motion::Translate(by), cx).unwrap();
            no_tool(&done.changes);
            let off = (valid(&done.body, cx) - left(by)).abs();
            assert!(off < 1e-6, "{by:?}: {off}");
            // the far pole and most of the ball are the wall's still
            let far = Point3::new(0., 3., 0.) + by;
            let across = done.body.face(wall).unwrap().uses().any(|u| {
                let ends = [u.start().point(), u.end().point()];
                ends.iter().any(|p| p.distance(far) < 1e-9) && ends.iter().any(|p| p.y > 9.8)
            });
            assert!(across, "{by:?}");
        }
    });
}

/// Sunk 1 into the cube, the ball's net ends 1 short of the side. Read as a ball it goes on as the
/// ball, to a mouth of 4; with promotion off it is no ball, and goes on along its meridians'
/// tangents to a mouth of 21^0.5 - 2 / 21^0.5, 1.25 mm3 more. No edge is blended.
#[test]
fn a_ball_goes_on_as_a_ball_only_where_it_may_be_read_as_one() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at = Frame::new(Point3::new(0., 8., 0.), Vec3::Y, Vec3::X).unwrap();
    let ball = scx_make::sphere(&at, mm(5.), cx).unwrap().body;
    let cut = boolean(&cube(cx), &ball, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let wall = cut
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let body = on_nets(&cut, cx);
    let root = 21_f64.sqrt();
    // the ball to its old mouth, 7 deep, then the squared radius summed over the 1 to the side:
    // 21 - 4 t - t^2 on the ball, (21^0.5 - 2 t / 21^0.5)^2 on the cone
    let old = PI * 49. * (15. - 7.) / 3.;
    let as_ball = (4., old + PI * (21. - 2. - 1. / 3.));
    let as_cone = (root - 2. / root, old + PI * (21. - 2. + 4. / 63.));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (disabled, (mouth, gone)) in [(false, as_ball), (true, as_cone)] {
            let settings = cx
                .settings
                .with_geometry_promotion_disabled(disabled)
                .with_proofs(proofs);
            let cx = &mut Cx::new(&doc, &settings, cx.scratch, cx.stop, cx.trace);
            let by = Motion::Translate(Vec3::Y * -1.);
            let done = direct::move_faces(&body, &[wall], by, cx).unwrap();
            let off = (valid(&done.body, cx) - 8000. + gone).abs();
            assert!(off < 1e-6, "{proofs:?} {disabled}: {off}");
            let rim = done.body.face(wall).unwrap().uses().find_map(|u| {
                let p = u.start().point();
                ((p.y - 10.).abs() < 1e-9).then(|| scx_num::fmath::hypot(p.x, p.z))
            });
            let off = (rim.unwrap() - mouth).abs();
            assert!(off < 1e-7, "{proofs:?} {disabled}: {off}");
        }
    }
}

/// A ring half sunk in the cube's side, on its net, lifted 1: both its rims run off the net, and
/// read as a torus it goes on round its tube, once.
#[test]
fn a_ring_goes_on_round_its_tube_once() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at = Frame::new(Point3::new(0., 10.5, 0.), Vec3::Y, Vec3::X).unwrap();
    let ring = scx_make::torus(&at, mm(5.), mm(2.5), cx).unwrap().body;
    let on = boolean(&cube(cx), &ring, BooleanOp::Union, cx)
        .unwrap()
        .body;
    let wall = on
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap()
        .id();
    let body = on_nets(&on, cx);
    let done = direct::move_faces(&body, &[wall], Motion::Translate(Vec3::Y), cx).unwrap();
    // twice the tube's half width round the ring, from 1.5 below its middle to its top
    let up = |h: f64| h * (6.25 - h * h).sqrt() + 6.25 * scx_num::fmath::asin(h / 2.5);
    let off = (valid(&done.body, cx) - 8000. - 10. * PI * (up(2.5) - up(-1.5))).abs();
    assert!(off < 1e-6, "{off}");
}

/// Given the moved net as it is, which ends short of the mouth, there is only the far crossing to
/// take: it is refused by name.
#[test]
fn a_net_given_short_of_the_mouth_is_not_cut_at_the_far_crossing() {
    use scx_local::{GapCause, LocalError, LocalRefusal, ReplaceRefusal};
    unread(|cx| {
        let (body, wall) = part(false, cx);
        for by in [Vec3::X * 0.01, Vec3::Y * -0.01] {
            let old = body.face(wall).unwrap().surface();
            let new = old.transformed(&Affine::translation(by)).unwrap().0;
            let made = scx_local::replace_faces(&body, &[(wall, new)], cx);
            let made = made.map(|d| d.body.faces().len());
            assert!(
                matches!(
                    made,
                    Err(LocalError::Refused(LocalRefusal::Replace(
                        ReplaceRefusal::GapDoesNotClose {
                            cause: GapCause::OtherCrossing { .. },
                            ..
                        }
                    )))
                ),
                "{by:?}: {made:?}"
            );
        }
    });
}

/// A ball joined to the cube, its poles along Z, moved out by 0.05 on the slant: its net goes on,
/// and its rim runs over the knot it ended at between two samples of the rim. The volume is given
/// at every accuracy, where the body is made and far out, and is one within the errors stated: it
/// was refused at 1e-7, 1e-8 and 1e-10 and given at 1e-6 and 1e-9, 1e-5 off.
#[test]
fn a_ball_moved_past_its_net_has_a_volume_at_every_accuracy() {
    use scx_mass::{RelAccuracy, volume};
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at = Frame::new(Point3::new(0., 8., 0.), Vec3::Z, Vec3::X).unwrap();
    let ball = scx_make::sphere(&at, mm(5.), cx).unwrap().body;
    let on = boolean(&cube(cx), &ball, BooleanOp::Union, cx)
        .unwrap()
        .body;
    let wall = on
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let body = on_nets(&on, cx);
    let settings = cx.settings.with_geometry_promotion_disabled(true);
    let cx = &mut Cx::new(&doc, &settings, cx.scratch, cx.stop, cx.trace);
    let by = Motion::Translate(Vec3::new(-0.36, 0.48, 0.8) * 0.05);
    let done = direct::move_faces(&body, &[wall], by, cx).unwrap().body;
    // from both places: a move changes no volume
    let mut found: Vec<(f64, f64)> = Vec::new();
    for far in [Vec3::ZERO, Vec3::new(5000., -3000., 7000.)] {
        let mut d = done.edit();
        d.transform(&Affine::translation(far), cx.doc).unwrap();
        let body = d.finish(cx.doc).unwrap().0;
        for digits in 4..=12 {
            let accuracy = RelAccuracy::new(scx_num::fmath::powi(10., -digits)).unwrap();
            let mut budget = Budget::new(1_000_000);
            let v = volume(&body, accuracy, cx.scratch, &mut budget, cx.stop)
                .unwrap_or_else(|e| panic!("{far:?} 1e-{digits}: {e:?}"));
            for (value, error) in &found {
                assert!(
                    (v.value - value).abs() <= v.error + error,
                    "{far:?}: {found:?} {v:?}"
                );
            }
            found.push((v.value, v.error));
        }
    }
}

/// Lifted off the fill it ran into smoothly, which no net says is a fill, the ball would meet the
/// fill's continuation somewhere up its side and lose its top there (2 to 5 mm3 of it): refused.
#[test]
fn a_ball_that_leaves_its_fill_is_not_cut_by_the_fill_gone_on() {
    use scx_local::{LocalError, LocalRefusal, ReplaceRefusal};
    unread(|cx| {
        let (body, wall) = part(true, cx);
        for far in [Vec3::ZERO, Vec3::new(5000., -3000., 7000.)] {
            let mut d = body.edit();
            d.transform(&Affine::translation(far), cx.doc).unwrap();
            let body = d.finish(cx.doc).unwrap().0;
            for up in [0.01, 0.4] {
                let by = Motion::Translate(Vec3::Y * up);
                let made = direct::move_faces(&body, &[wall], by, cx);
                let made = made.map(|d| d.body.faces().len());
                assert!(
                    matches!(
                        made,
                        Err(scx_offset::OffsetError::Local(LocalError::Refused(
                            LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose { .. })
                        )))
                    ),
                    "{far:?} {up}: {made:?}"
                );
            }
        }
    });
}

/// A boss whose net still reaches past the side when it is pushed in is cut on that net, not
/// continued: its poles along Z, both on the wall, the longer net's section came in pieces.
#[test]
fn a_ball_pushed_in_is_cut_on_the_net_it_has() {
    unread(|cx| {
        let at = Frame::new(Point3::new(0., 8., 0.), Vec3::Z, Vec3::X).unwrap();
        let ball = scx_make::sphere(&at, mm(5.), cx).unwrap().body;
        let body = boolean(&cube(cx), &ball, BooleanOp::Union, cx)
            .unwrap()
            .body;
        let f = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap();
        let wall = f.id();
        let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        let net = Surface::Nurbs(std::sync::Arc::new(net));
        let mut d = body.edit();
        d.face_mut(wall).unwrap().surface = net.clone();
        let body = d.finish(cx.doc).unwrap().0;
        let by = Vec3::Y * -0.4;
        let done = direct::move_faces(&body, &[wall], Motion::Translate(by), cx).unwrap();
        // the cap over the side, 7.6 + 5 - 10 high
        let cap = PI * 2.6 * 2.6 * (15. - 2.6) / 3.;
        let off = (valid(&done.body, cx) - 8000. - cap).abs();
        assert!(off < 1e-7, "{off}");
        let moved = net.transformed(&Affine::translation(by)).unwrap().0;
        assert_eq!(done.body.face(wall).unwrap().surface(), &moved);
    });
}
