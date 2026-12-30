// Written for solidcorex. Apache-2.0.
//! A round on a cap meets one along the straight side of a flat.
use super::notch::{on_nets, put, shared};
use super::*;

fn rounded(x: f64, z: f64, sign: f64, cx: &mut Cx<'_>) -> Brep {
    rounded_radius(0.3, x, z, sign, cx)
}

fn rounded_radius(radius: f64, x: f64, z: f64, sign: f64, cx: &mut Cx<'_>) -> Brep {
    let stock = scx_make::block(&frame(-10. + x, -12., -13.), [mm(26.); 3], cx)
        .unwrap()
        .body;
    let bar = scx_make::cylinder(&frame(-1., 1., -8.1), mm(11.), mm(17. + z), cx)
        .unwrap()
        .body;
    let b = scx_boolean::boolean(&stock, &bar, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let arc = b
        .edges()
        .find(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (p.z - 8.9 - z).abs() < 1e-8
                && (q.z - p.z).abs() < 1e-8
                && matches!(
                    e.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Circle(_),
                        ..
                    }
                )
        })
        .unwrap()
        .id();
    let side = b
        .edges()
        .find(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            (p.x + 10. - x).abs() < 1e-8 && (p.y - 1.) * sign > 1. && (q.z - p.z).abs() > 10.
        })
        .unwrap()
        .id();
    scx_blend::blend(
        &b,
        &[BlendAsk {
            edges: vec![arc, side],
            size: Size::Radius(mm(radius)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body
}

#[test]
fn moving_the_flat_and_cap_carries_both_meeting_rounds() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for sign in [1., -1.] {
        let b = rounded(0., 0., sign, cx);
        let at = |x: bool| {
            b.faces()
                .find(|f| {
                    let Surface::Plane(p) = f.surface() else {
                        return false;
                    };
                    if x {
                        p.frame().z().as_vec().x.abs() > 0.99
                    } else {
                        (p.frame().origin().z - 8.9).abs() < 1e-8
                            && p.frame().z().as_vec().z.abs() > 0.99
                    }
                })
                .unwrap()
                .id()
        };
        let (side, top) = (at(true), at(false));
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
        let (x, z) = (sign * 0.2, -sign * 0.2);
        let reference = rounded(x, z, sign, cx);
        let want = valid(&reference, cx);
        let mut pair = [shift(side, Vec3::X * x), shift(top, Vec3::Z * z)];
        for _ in 0..2 {
            let result = direct::replace_faces(&b, &pair, cx).unwrap();
            assert!((valid(&result.body, cx) - want).abs() < 1e-6);
            assert_eq!(result.body.faces().len(), reference.faces().len());
            assert_eq!(result.body.edges().len(), reference.edges().len());
            for id in [side, top] {
                assert_eq!(result.changes.faces.kept(id).len(), 1);
            }
            no_tool(&result.changes);
            pair.reverse();
        }
    }
}

/// A round post of radius `r` about the z axis from `z = 0` to `h`, cut flat at `x = -d`. Its
/// wall's seam is at `turn` radians from +x.
fn post([r, h, d]: [f64; 3], turn: f64, cx: &mut Cx<'_>) -> Brep {
    let x = Vec3::new(scx_num::fmath::cos(turn), scx_num::fmath::sin(turn), 0.);
    let round = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
    let bar = scx_make::cylinder(&round, mm(r), mm(h), cx).unwrap().body;
    let size = [mm(4. * r), mm(4. * r), mm(h + 2.)];
    let half = scx_make::block(&frame(-d, -2. * r, -1.), size, cx)
        .unwrap()
        .body;
    scx_boolean::boolean(&bar, &half, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body
}

/// The rim at `z = h` and the edge of the flat at `y > 0`.
fn rim_and_side(b: &Brep, at: [f64; 3]) -> Vec<EdgeId> {
    rim_and_side_on(b, at, 1.)
}

/// The rim at `z = h` and the edge of the flat on the side of `y` that `sign` tells.
fn rim_and_side_on(b: &Brep, [r, h, d]: [f64; 3], sign: f64) -> Vec<EdgeId> {
    let y = sign * (r * r - d * d).sqrt();
    let corner = |p: Point3| (p.x + d).abs() < 1e-7 && (p.y - y).abs() < 1e-7;
    let rim =
        |p: Point3| (p.z - h).abs() < 1e-7 && (scx_num::fmath::hypot(p.x, p.y) - r).abs() < 1e-7;
    b.edges()
        .filter(|e| {
            let (p, q) = (e.start().point(), e.end().point());
            let arc = matches!(
                e.shape(),
                scx_brep::EdgeShape::Curve {
                    curve: scx_curve::Curve::Circle(_),
                    ..
                }
            );
            (arc && rim(p) && rim(q)) || (corner(p) && corner(q))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn round(b: &Brep, edges: Vec<EdgeId>, radius: f64, cx: &mut Cx<'_>) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(radius)),
        section: Section::Circle,
    };
    let options = scx_blend::BlendOptions {
        turn: scx_blend::TurnChoice::Mitre,
        ..scx_blend::BlendOptions::default()
    };
    scx_blend::blend_with(b, &[ask], &options, cx)
        .unwrap()
        .done
        .body
}

/// The plane at `at` along `axis`.
fn flat(b: &Brep, axis: Vec3, at: f64) -> FaceId {
    let mut on = b.faces().filter(|f| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
        n.dot(axis).abs() > 0.999_999 && ((o - Point3::ORIGIN).dot(axis) - at).abs() < 1e-7
    });
    let found = on.next().unwrap().id();
    assert!(on.next().is_none());
    found
}

fn shifted(b: &Brep, id: FaceId, by: Vec3) -> (FaceId, Surface) {
    let s = b.face(id).unwrap().surface();
    (id, s.transformed(&Affine::translation(by)).unwrap().0)
}

/// `f` under both proof modes.
fn modes(f: impl Fn(&mut Cx<'_>)) {
    for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
        let doc = Document::default();
        let settings = scx_brep::op::Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(
            &doc,
            &settings,
            &mut scratch,
            &stop,
            &scx_brep::op::NoTrace,
        ));
    }
}

/// The post of radius 11, 17 high, its flat 9 off the axis. The volumes are integrals of the
/// plan and of the rim round's drop over it, worked out without the kernel.
#[test]
fn both_rounds_follow_to_the_volume_worked_out_wherever_the_seam_is() {
    let at = [11., 17., 9.];
    // (radius, flat out, cap up, volume)
    let cases = [
        (0.3, 0.2, 0., 6_210.805_995_367),
        (0.3, 0., -0.2, 6_096.213_961_492),
        (0.3, 0.2, -0.2, 6_137.724_918_215),
        (0.3, -0.2, 0.2, 6_196.927_411_363),
        (1., 0.2, -0.2, 6_126.673_542_647),
        (1., -1., 0.7, 6_165.806_146_131),
    ];
    let corner = scx_num::fmath::atan2((121_f64 - 81.).sqrt(), -9.);
    modes(|cx| {
        // across from the rounds, at the corner they took off, and under the upright round
        for turn in [0., corner, corner - 0.01] {
            let sharp = post(at, turn, cx);
            // every move with the seam away, the two that move both faces most with it at the rounds
            let from = if turn == 0. { 0 } else { 4 };
            for &(radius, out, up, volume) in &cases[from..] {
                let b = round(&sharp, rim_and_side(&sharp, at), radius, cx);
                let (side, cap) = (flat(&b, Vec3::X, -9.), flat(&b, Vec3::Z, 17.));
                let mut with = Vec::new();
                if out != 0. {
                    with.push(shifted(&b, side, Vec3::X * -out));
                }
                if up != 0. {
                    with.push(shifted(&b, cap, Vec3::Z * up));
                }
                let done = direct::replace_faces(&b, &with, cx).unwrap();
                let v = valid(&done.body, cx);
                assert!((v - volume).abs() < 1e-6, "{turn} {radius}: {v} {volume}");
                // each face goes to one face, and no two to the same
                let mut to: Vec<_> = b
                    .faces()
                    .flat_map(|f| {
                        let kept = done.changes.faces.kept(f.id());
                        assert_eq!(kept.len(), 1);
                        kept
                    })
                    .collect();
                to.sort_unstable();
                to.dedup();
                assert_eq!(to.len(), done.body.faces().len());
                no_tool(&done.changes);
            }
        }
    });
}

/// The post's cap tilted about a line in it through the axis, over a flat near the axis: the
/// two rounds then meet all but tangent where their rails cross on the wall, and their mitre
/// ends there without a hook (it had one of radius 1e-5, which the check faults). The volumes
/// are the plan's integral under the tilted plane, less the drop to the highest ball touching
/// the wall and the cap, worked out without the kernel to about 2e-7.
#[test]
fn a_tilted_cap_over_a_flat_near_the_axis_takes_both_rounds_with_it() {
    // (flat, axis, angle, volume): the first two had the hook, the last meets well off tangent
    let cases = [
        (0.9, Vec3::X, 0.02, 3_556.279_833_2),
        (1.1, Vec3::Y, 0.1, 3_544.126_621_4),
        (3., Vec3::X, 0.1, 4_328.202_265_9),
    ];
    // Under Sample the rim round's net is only held to the fit's resolution, 5e-6, and the
    // round is under 60 square mm (a quarter turn of radius 1 along less than 38 mm of rim).
    let fitted = 60. * 5e-6;
    modes(|cx| {
        for (d, axis, angle, volume) in cases {
            let at = [11., 17., d];
            let sharp = post(at, 0., cx);
            let b = round(&sharp, rim_and_side(&sharp, at), 1., cx);
            let cap = flat(&b, Vec3::Z, 17.);
            let turn = Affine::rotation(Point3::new(0., 0., 17.), axis, angle).unwrap();
            let to = b.face(cap).unwrap().surface().transformed(&turn).unwrap().0;
            let done = direct::replace_faces(&b, &[(cap, to)], cx).unwrap();
            let v = valid(&done.body, cx);
            let off = if cx.settings.proofs == scx_num::cert::Proofs::Prove {
                1e-6
            } else {
                fitted
            };
            assert!((v - volume).abs() < off, "{d} {axis:?} {angle}: {v}");
            no_tool(&done.changes);
        }
    });
}

/// A stock with a corner between a convex and a concave round, and on its underside a post of
/// radius 4, 6 high, whose rim round meets the round of its flat. Each pair follows its own
/// supports, and an edit of one leaves the other for the next. The stock's volumes are
/// solidcore's (`mixed.rs`), the post's are worked out as above.
#[test]
fn a_mixed_corner_and_a_meeting_rim_follow_on_one_body() {
    let at = [4., 6., 3.];
    let text = include_str!("../../../scx-blend/tests/data/mixed_landing.txt");
    let (stock_moved, post_moved) = (11_825.566_205_268_4, 303.877_383_792);
    modes(|cx| {
        let stock = scx_record::read_text(text, cx.doc, scx_record::Limits::default()).unwrap();
        let landing = round(&stock, [25, 12].map(EdgeId::from_raw).to_vec(), 0.25, cx);
        // the post hangs from the stock's underside, z = -9.5
        let mut sharp = post(at, 0., cx).edit();
        let over = Affine::rotation(Point3::ORIGIN, Vec3::X, core::f64::consts::PI).unwrap();
        sharp.transform(&over, cx.doc).unwrap();
        sharp
            .transform(&Affine::translation(Vec3::Z * -9.5), cx.doc)
            .unwrap();
        let sharp = sharp.finish(cx.doc).unwrap().0;
        let both = scx_boolean::boolean(&landing, &sharp, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body;
        let y = -(7_f64.sqrt());
        let edges: Vec<EdgeId> = both
            .edges()
            .filter(|e| {
                let (p, q) = (e.start().point(), e.end().point());
                let low = |p: Point3| {
                    (p.z + 15.5).abs() < 1e-7 && (scx_num::fmath::hypot(p.x, p.y) - 4.).abs() < 1e-7
                };
                let up = |p: Point3| (p.x + 3.).abs() < 1e-7 && (p.y - y).abs() < 1e-7;
                let arc = matches!(
                    e.shape(),
                    scx_brep::EdgeShape::Curve {
                        curve: scx_curve::Curve::Circle(_),
                        ..
                    }
                );
                (arc && low(p) && low(q)) || (up(p) && up(q))
            })
            .map(scx_brep::Edge::id)
            .collect();
        let b = round(&both, edges, 0.5, cx);

        let stock_face = flat(&b, Vec3::Z, 9.5);
        let on_post = |b: &Brep| {
            [
                shifted(b, flat(b, Vec3::X, -3.), Vec3::X * -0.2),
                shifted(b, flat(b, Vec3::Z, -15.5), Vec3::Z * -0.4),
            ]
        };
        let by = Motion::Offset(mm(0.7));
        let want = stock_moved + post_moved;

        let first = direct::replace_faces(&b, &on_post(&b), cx).unwrap();
        let [face] = first.changes.faces.kept(stock_face)[..] else {
            panic!("the stock's face")
        };
        let last = direct::move_faces(&first.body, &[face], by, cx).unwrap();
        let v = valid(&last.body, cx);
        assert!((v - want).abs() < 1e-6, "post first: {v} {want}");

        let first = direct::move_faces(&b, &[stock_face], by, cx).unwrap().body;
        let last = direct::replace_faces(&first, &on_post(&first), cx).unwrap();
        let v = valid(&last.body, cx);
        assert!((v - want).abs() < 1e-6, "stock first: {v} {want}");
    });
}

/// A flat through the axis, or past it, meets the wall at a sharp angle: the upright round then
/// runs up to the cap and the rim round ends on it, the other way about from a flat further out.
/// Both follow the cap, to the volumes worked out as above. The flat's own move, alone or with
/// the cap, is refused by name: neither round is moved as an ordinary face. A flat that starts
/// further out may move to the axis.
#[test]
fn a_flat_through_the_axis_lets_the_cap_take_both_rounds_and_is_not_moved_itself() {
    // (flat, radius, cap up, volume)
    let cases = [
        (0., 1., -0.2, 3_181.762_942_893),
        (0., 1., 0.7, 3_352.597_923_952),
        (0., 0.3, 0.14, 3_256.730_967_185),
        (-3., 0.3, -0.14, 2_104.530_026_223),
        (-3., 1., 0.2, 2_134.056_990_728),
    ];
    // (flat, radius, flat out, cap up)
    let refused = [
        (0., 1., 0.2, 0.),
        (0., 1., -0.2, 0.2),
        (-3., 0.3, 0.2, -0.2),
        (0., 0.3, 3., 0.),
    ];
    let rounded = |d: f64, radius: f64, cx: &mut Cx<'_>| {
        let at = [11., 17., d];
        let sharp = post(at, 1., cx);
        round(&sharp, rim_and_side(&sharp, at), radius, cx)
    };
    modes(|cx| {
        for (d, radius, up, volume) in cases {
            let b = rounded(d, radius, cx);
            let cap = flat(&b, Vec3::Z, 17.);
            let to = shifted(&b, cap, Vec3::Z * up);
            let done = direct::replace_faces(&b, &[to], cx).unwrap();
            let v = valid(&done.body, cx);
            assert!((v - volume).abs() < 1e-6, "{d} {radius} {up}: {v} {volume}");
            for f in b.faces() {
                assert_eq!(done.changes.faces.kept(f.id()).len(), 1);
            }
            no_tool(&done.changes);
        }
        for (d, radius, out, up) in refused {
            let b = rounded(d, radius, cx);
            let mut with = vec![shifted(&b, flat(&b, Vec3::X, -d), Vec3::X * -out)];
            if up != 0. {
                with.push(shifted(&b, flat(&b, Vec3::Z, 17.), Vec3::Z * up));
            }
            let e = direct::replace_faces(&b, &with, cx).unwrap_err();
            assert!(
                matches!(
                    e,
                    scx_offset::OffsetError::Unsupported(scx_offset::OffsetUnsupported::Blend {
                        why: scx_offset::BlendWhy::Chain,
                        ..
                    })
                ),
                "{d} {radius} {out} {up}: {e:?}"
            );
        }
        let b = rounded(3., 1., cx);
        let with = [
            shifted(&b, flat(&b, Vec3::X, -3.), Vec3::X * 3.),
            shifted(&b, flat(&b, Vec3::Z, 17.), Vec3::Z * 0.2),
        ];
        let done = direct::replace_faces(&b, &with, cx).unwrap();
        let v = valid(&done.body, cx);
        assert!((v - 3_257.689_601_141).abs() < 1e-6, "onto the axis: {v}");
    });
}

/// A named chamfer along the foot of the flat ends on the upright round, so it comes off first
/// and the two meeting rounds after it, one by one (PRs #393 and #395 with row PF7933). All
/// three go back in the reverse order. The volumes are worked out as above, less the wedge under
/// the chamfer. The flat that is refused without the chamfer is refused with it. One body of
/// each kind: the rim round runs on over the upright's end, or ends on it.
#[test]
fn a_chamfer_on_the_foot_of_the_flat_follows_with_both_meeting_rounds() {
    let made = |d: f64, cx: &mut Cx<'_>| {
        let at = [11., 17., d];
        let sharp = post(at, 0., cx);
        let b = round(&sharp, rim_and_side(&sharp, at), 1., cx);
        let ids = [(Vec3::X, -d), (Vec3::Z, 17.), (Vec3::Z, 0.)].map(|(n, x)| flat(&b, n, x));
        let size = Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.4)));
        let edge = shared(&b, ids[0], ids[2]);
        put(&b, edge, (size, Section::Chord), ids, cx)
    };
    let moved = |b: &Brep, faces: [FaceId; 2], chamfer, by: f64, volume: f64, cx: &mut Cx<'_>| {
        let done = direct::prepare_with_chamfers(b, &faces, &[chamfer], cx)
            .and_then(|p| p.apply(Motion::Offset(mm(by)), cx))
            .unwrap_or_else(|e| panic!("{by}: {e:?}"));
        let v = valid(&done.body, cx);
        assert!((v - volume).abs() < 1e-6, "{by}: {v} {volume}");
        for f in b.faces() {
            assert_eq!(done.changes.faces.kept(f.id()).len(), 1);
        }
        no_tool(&done.changes);
        done
    };
    modes(|cx| {
        let (b, chamfer, [side, cap, _]) = made(9., cx);
        moved(&b, [side, cap], chamfer, 0.2, 6_271.839_447_496, cx);

        let (b, chamfer, [side, cap, foot]) = made(0., cx);
        let there = moved(&b, [foot, cap], chamfer, 0.2, 3_293.940_559_197, cx);
        let [foot, cap, bevel] = [foot, cap, chamfer].map(|f| there.changes.faces.kept(f)[0]);
        moved(&there.body, [foot, cap], bevel, -0.2, 3_218.013_900_949, cx);
        let e = direct::prepare_with_chamfers(&b, &[side], &[chamfer], cx)
            .and_then(|p| p.apply(Motion::Offset(mm(0.2)), cx))
            .unwrap_err();
        assert!(
            matches!(
                e,
                scx_offset::OffsetError::Unsupported(scx_offset::OffsetUnsupported::Blend {
                    why: scx_offset::BlendWhy::Chain,
                    ..
                })
            ),
            "{e:?}"
        );
    });
}

/// The post of radius 11, 17 high, its flat `d` off the axis, with rounds of 1 on its rim and on
/// the flat's edge at `sign y > 0`, a chamfer of 0.4 along the flat's foot, and a round of 0.1 on
/// the chamfer's end at `sign y < 0`. Gives the flat and the chamfer.
fn four_blends(d: f64, sign: f64, cx: &mut Cx<'_>) -> (Brep, [FaceId; 2]) {
    let at = [11., 17., d];
    let sharp = post(at, 0., cx);
    let b = round(&sharp, rim_and_side_on(&sharp, at, sign), 1., cx);
    let ids = [flat(&b, Vec3::X, -d), flat(&b, Vec3::Z, 0.)];
    let size = Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.4)));
    let edge = shared(&b, ids[0], ids[1]);
    let (b, chamfer, [side, foot]) = put(&b, edge, (size, Section::Chord), ids, cx);
    let end = b
        .edges()
        .find(|e| {
            let on: Vec<_> = e.fins().map(|n| n.face).collect();
            on.contains(&chamfer)
                && !on.contains(&side)
                && !on.contains(&foot)
                && sign * e.start().point().y < 0.
        })
        .unwrap()
        .id();
    let size = (Size::Radius(mm(0.1)), Section::Circle);
    let (b, _, ids) = put(&b, end, size, [side, chamfer], cx);
    (b, ids)
}

/// A small round on the far end of that chamfer puts the two meeting rounds on the third
/// layer (PR #398 with row PF7933). All four keep their sizes, there and back, as on a post cut
/// at the new flat; the flat that is refused without the chamfer is refused by name here too.
#[test]
fn two_meeting_rounds_follow_as_the_third_layer() {
    modes(|cx| {
        let (b, [side, chamfer]) = four_blends(3., 1., cx);
        let (start, want) = (valid(&b, cx), valid(&four_blends(3.2, 1., cx).0, cx));
        let (mut body, mut on) = (b, [side, chamfer]);
        for (by, volume) in [(0.2, want), (-0.2, start)] {
            let done = direct::prepare_with_chamfers(&body, &on[..1], &on[1..], cx)
                .and_then(|p| p.apply(Motion::Offset(mm(by)), cx))
                .unwrap_or_else(|e| panic!("{by}: {e:?}"));
            let v = valid(&done.body, cx);
            assert!((v - volume).abs() < 1e-6, "{by}: {v} {volume}");
            for f in body.faces() {
                assert_eq!(done.changes.faces.kept(f.id()).len(), 1, "{by}");
            }
            no_tool(&done.changes);
            on = on.map(|f| done.changes.faces.kept(f)[0]);
            body = done.body;
        }
        let (b, [side, chamfer]) = four_blends(0., 1., cx);
        let e = direct::prepare_with_chamfers(&b, &[side], &[chamfer], cx)
            .and_then(|p| p.apply(Motion::Offset(mm(0.2)), cx))
            .unwrap_err();
        assert!(
            matches!(
                e,
                scx_offset::OffsetError::Unsupported(scx_offset::OffsetUnsupported::Blend {
                    why: scx_offset::BlendWhy::Chain,
                    ..
                })
            ),
            "{e:?}"
        );
    });
}

/// A chamfer along the foot of the post's flat runs out on the round wall at both ends. Its
/// flat moved, each end's edge is still that end's, found by the side of the flat it is on.
#[test]
fn a_chamfer_with_both_ends_on_one_wall_keeps_them_apart() {
    let at = [11., 17., 9.];
    let ends = |b: &Brep, chamfer: FaceId| -> Vec<(bool, EdgeId)> {
        let wall = |f: FaceId| matches!(b.face(f).unwrap().surface(), Surface::Cylinder(_));
        b.face(chamfer)
            .unwrap()
            .uses()
            .map(scx_brep::Use::edge)
            .filter(|e| e.fins().any(|n| wall(n.face)))
            .map(|e| (e.start().point().y > 0., e.id()))
            .collect()
    };
    modes(|cx| {
        let b = post(at, 0., cx);
        let sides = [flat(&b, Vec3::X, -9.), flat(&b, Vec3::Z, 0.)];
        let foot = b
            .edges()
            .find(|e| sides.iter().all(|&f| e.fins().any(|n| n.face == f)))
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![foot],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.4))),
            section: Section::Chord,
        };
        let made = scx_blend::blend(&b, &[ask], cx).unwrap();
        let chamfer = made.made.first().unwrap().face();
        let b = made.done.body;
        let side = flat(&b, Vec3::X, -9.);
        let old = ends(&b, chamfer);
        assert_eq!(old.len(), 2);
        for by in [0.2, -0.2] {
            let done = direct::prepare_with_chamfers(&b, &[side], &[chamfer], cx)
                .unwrap()
                .apply(Motion::Offset(mm(by)), cx)
                .unwrap();
            valid(&done.body, cx);
            let new = ends(&done.body, done.changes.faces.kept(chamfer)[0]);
            for &(up, e) in &old {
                let want: Vec<_> = new.iter().filter(|n| n.0 == up).map(|n| n.1).collect();
                assert_eq!(want.len(), 1);
                assert_eq!(done.changes.edges.kept(e), want, "{by} {up}");
            }
        }
    });
}

/// With the flat 7 off the axis the chamfer's end on the upright round just touches the wall;
/// from there out it runs onto the wall as well. The small round is on the chamfer's other end
/// and stays there alone: both ends are between the same two faces, the wall and the chamfer.
/// Every move gives the volume of the post made at the new flat, on either side of the post.
#[test]
fn a_round_on_one_end_of_a_chamfer_is_not_made_on_the_other_as_well() {
    for sign in [1., -1.] {
        modes(|cx| {
            // the other side of the post is the same body mirrored: the three that were wrong
            let moves = [
                (7., 0.2),
                (6.95, 0.25),
                (7., 0.1),
                (7.05, 0.15),
                (7.3, -0.1),
                (9., 0.2),
                (9., -0.2),
                (8., 0.2),
                (8., -0.2),
            ];
            let count = if sign > 0. { moves.len() } else { 3 };
            for &(d, by) in moves.iter().take(count) {
                let (b, [side, chamfer]) = four_blends(d, sign, cx);
                let want = valid(&four_blends(d + by, sign, cx).0, cx);
                let done = direct::prepare_with_chamfers(&b, &[side], &[chamfer], cx)
                    .and_then(|p| p.apply(Motion::Offset(mm(by)), cx))
                    .unwrap_or_else(|e| panic!("{sign} {d} {by}: {e:?}"));
                let v = valid(&done.body, cx);
                assert!((v - want).abs() < 1e-6, "{sign} {d} {by}: {v} {want}");
                for f in b.faces() {
                    assert_eq!(done.changes.faces.kept(f.id()).len(), 1, "{sign} {d} {by}");
                }
            }
        });
    }
}

/// The same with the wall and the rounds on nets: rounds that meet are not read there, and the
/// move is refused by name.
#[test]
fn a_round_on_one_end_of_a_chamfer_on_nets_is_refused() {
    modes(|cx| {
        let (b, [side, chamfer]) = four_blends(7., 1., cx);
        let b = on_nets(&b, 0., cx);
        let e = direct::prepare_with_chamfers(&b, &[side], &[chamfer], cx)
            .and_then(|p| p.apply(Motion::Offset(mm(0.2)), cx))
            .unwrap_err();
        assert!(
            matches!(
                e,
                scx_offset::OffsetError::Unsupported(scx_offset::OffsetUnsupported::Blend {
                    why: scx_offset::BlendWhy::Chain,
                    ..
                })
            ),
            "{e:?}"
        );
    });
}

/// Half of a ball behind the plane `x = 0`, or behind a wide cylinder that touches it, its axis
/// `lean` radians from upright, cut off at `z = 0`, with a bore of radius 1 along x from `from`,
/// its axis `deep` under the top. Gives the body, its top, and the wall.
fn bored_ball(lean: Option<f64>, [from, deep]: [f64; 2], cx: &mut Cx<'_>) -> (Brep, [FaceId; 2]) {
    let ball = scx_make::sphere(&Frame::WORLD, mm(10.), cx).unwrap().body;
    // the block ends at x = 0 where it is the wall itself
    let wide = if lean.is_some() { 150. } else { 90. };
    let size = [mm(wide), mm(80.), mm(20.)];
    let under = scx_make::block(&frame(-90., -40., -20.), size, cx)
        .unwrap()
        .body;
    let rod = lean.map(|t| {
        let (s, c) = (scx_num::fmath::sin(t), scx_num::fmath::cos(t));
        // its seam away from the ball
        let (up, back) = (Vec3::new(s, 0., c), Vec3::new(-c, 0., s));
        let foot = Point3::new(-30. - 40. * s, 0., -40. * c);
        let at = Frame::new(foot, up, back).unwrap();
        scx_make::cylinder(&at, mm(30.), mm(80.), cx).unwrap().body
    });
    let along = Frame::new(Point3::new(from, 0., -deep), Vec3::X, Vec3::Y).unwrap();
    let bore = scx_make::cylinder(&along, mm(1.), mm(40.), cx)
        .unwrap()
        .body;
    let mut cut = |a: &Brep, b: &Brep, op| scx_boolean::boolean(a, b, op, cx).unwrap().body;
    let half = match &rod {
        Some(rod) => cut(&ball, rod, scx_boolean::BooleanOp::Intersect),
        None => ball,
    };
    let b = cut(&half, &under, scx_boolean::BooleanOp::Intersect);
    let b = cut(&b, &bore, scx_boolean::BooleanOp::Subtract);
    let top = flat(&b, Vec3::Z, 0.);
    let wall = if lean.is_some() {
        b.faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm() > 20.))
            .unwrap()
            .id()
    } else {
        flat(&b, Vec3::X, 0.)
    };
    (b, [top, wall])
}

/// The ball's edge between top and wall rounded by 1. Each of the two has the ball alone beside
/// the round, so their loops do not tell where it stood. The top moved down into the bore meets
/// the wall in two pieces of that edge, a line, an arc or an ellipse's, and both are rounded. The
/// volumes of the first two are integrals of the section, worked out without the kernel to 1e-5;
/// the leaning wall's is that of the body cut at the new height and rounded there.
#[test]
fn a_round_cut_in_two_by_a_bore_goes_back_on_both_pieces() {
    // (the wall's lean, the top's move, faces, volume)
    let check = |lean: Option<f64>, by: f64, faces: usize, want: f64, cx: &mut Cx<'_>| {
        let (b, ids) = bored_ball(lean, [-20., 4.5], cx);
        let edge = shared(&b, ids[0], ids[1]);
        let round = (Size::Radius(mm(1.)), Section::Circle);
        let (b, _, [top, _]) = put(&b, edge, round, ids, cx);
        let done = direct::move_faces(&b, &[top], Motion::Offset(mm(by)), cx)
            .unwrap_or_else(|e| panic!("{lean:?} {by}: {e:?}"));
        let v = valid(&done.body, cx);
        assert!((v - want).abs() < 1e-5, "{lean:?} {by}: {v} {want}");
        assert_eq!(done.body.faces().len(), faces);
    };
    modes(|cx| {
        check(None, -1., 5, 858.428_474, cx);
        check(None, -4., 7, 426.626_485, cx);
    });
    // once: checking and measuring these bodies takes long
    let doc = Document::default();
    check(Some(0.), -1., 5, 803.921_742, &mut PlainCx::new().cx(&doc));
    check(Some(0.), -4., 7, 402.120_057, &mut PlainCx::new().cx(&doc));
    check(Some(0.1), -4., 7, 362.976_532, &mut PlainCx::new().cx(&doc));
}

/// A blind bore through the edge from the start, a round of 1 on one piece and of 0.5 on the other.
/// Both pieces lie between the ball and the bore, so which was whose is not told from what they
/// end on. Refused by name, never the two sizes swapped or one of them on both.
#[test]
fn two_sizes_on_two_pieces_that_are_not_told_apart_are_refused() {
    modes(|cx| {
        let (b, mut ids) = bored_ball(None, [-3., 0.5], cx);
        let mut b = b;
        for size in [1., 0.5] {
            let edge = b
                .edges()
                .find(|e| ids.iter().all(|&f| e.fins().any(|n| n.face == f)))
                .unwrap()
                .id();
            let round = (Size::Radius(mm(size)), Section::Circle);
            (b, _, ids) = put(&b, edge, round, ids, cx);
        }
        for by in [-0.1, 0.1] {
            let e = direct::move_faces(&b, &ids[..1], Motion::Offset(mm(by)), cx)
                .map(|m| valid(&m.body, cx))
                .unwrap_err();
            assert!(
                matches!(
                    e,
                    scx_offset::OffsetError::Unsupported(scx_offset::OffsetUnsupported::Blend {
                        why: scx_offset::BlendWhy::NoEdge,
                        ..
                    })
                ),
                "{by}: {e:?}"
            );
        }
    });
}

/// Chamfer the end of a round on a slightly skew prism. The chord
/// leaves two triangular panels. At some inclinations the chord
/// continues on the adjoining support as a second strip.
fn bevel_across_round(dx: f64, dy: f64, cx: &mut Cx<'_>) -> (Brep, Brep) {
    sized_bevel(dx, dy, [0.35, 0.04], None, cx)
}

/// With `arc`, the long side is an arc of that radius through (-11.5, 0).
fn sized_bevel(
    dx: f64,
    dy: f64,
    [r, c]: [f64; 2],
    arc: Option<f64>,
    cx: &mut Cx<'_>,
) -> (Brep, Brep) {
    let left = if arc.is_some() { -21.5 } else { -11.5 };
    let mut points = Vec::new();
    for z in [-9., 9.] {
        for (x, y) in [
            (left, -12.),
            (11.5, -12.),
            (11.5, 12.),
            (left + dx, 12. + dy),
        ] {
            points.push(Point3::new(x, y, z));
        }
    }
    let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
    for i in 0..4 {
        let j = (i + 1) % 4;
        rings.push(vec![i, j, j + 4, i + 4]);
    }
    let mut b = scx_make::polyhedron(&points, &rings, cx).unwrap().body;
    if let Some(arc) = arc {
        let bar = scx_make::cylinder(&frame(arc - 11.5, 0., -20.), mm(arc), mm(40.), cx)
            .unwrap()
            .body;
        b = scx_boolean::boolean(&b, &bar, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
    }
    let at = |b: &Brep, test: fn(Point3) -> bool| {
        b.faces()
            .flat_map(scx_brep::Face::uses)
            .find(|u| test(u.start().point()) && test(u.end().point()))
            .unwrap()
            .edge()
            .id()
    };
    let round = BlendAsk {
        edges: vec![at(&b, |p| p.z < -8.99 && p.x < -9.)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let round = scx_blend::blend(&b, &[round], cx).unwrap().done.body;
    let bevel = BlendAsk {
        edges: vec![at(&round, |p| p.z < -6.9 && p.x < -9. && p.y > 11.)],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(c))),
        section: Section::Chord,
    };
    let h = scx_blend::blend(&round, &[bevel], cx).unwrap().done.body;
    (round, h)
}

#[test]
fn deleting_the_chord_closes_its_end_panels() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for (dx, dy, count) in [(-0.25875, 0.27, 1), (0.25, 0.1, 2)] {
        let (r, h) = bevel_across_round(dx, dy, cx);
        let expected = valid(&r, cx);
        let bytes = scx_record::encode(&h).unwrap();
        let b = scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap();
        valid(&b, cx);
        let mut strips: Vec<_> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(strips.len(), count);
        let ends: Vec<_> = b
            .faces()
            .filter(|f| f.uses().count() == 3)
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(ends.len(), 2);
        for _ in 0..2 {
            let out = direct::delete_faces(&b, &strips, cx).unwrap();
            no_tool(&out.changes);
            assert!((valid(&out.body, cx) - expected).abs() < 1e-6);
            assert_eq!(out.body.faces().count(), r.faces().count());
            assert_eq!(out.body.edges().count(), r.edges().count());
            for v in r.vertices() {
                assert!(
                    out.body
                        .vertices()
                        .any(|p| v.point().distance(p.point()) < 1e-6)
                );
            }
            for id in ends.iter().chain(&strips) {
                assert!(out.changes.faces.kept(*id).is_empty());
            }
            strips.reverse();
        }
    }
}

/// Without a stored spine, healing just the net used to retrace
/// over 15 mm of an existing ruling of the cylinder.
#[test]
fn an_unlabelled_net_cannot_close_back_along_the_rail() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (r, h) = bevel_across_round(-0.25875, 0.27, cx);
    let mut draft = h.edit();
    let (id, net) = h
        .faces()
        .find_map(|f| {
            let Surface::Procedural(p) = f.surface() else {
                return None;
            };
            let scx_surface::Definition::Blend(b) = p.definition() else {
                return None;
            };
            Some((f.id(), b.net().clone()))
        })
        .unwrap();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
    let b = draft.finish(&doc).unwrap().0;
    valid(&b, cx);
    // Closed without them, the triangles would grow along the whole round: 0.642 mm3 less.
    let refused = direct::delete_faces(&b, &[id], cx).map(|out| out.changes);
    assert!(refused.is_err(), "{refused:?}");
    let all: Vec<_> = b
        .faces()
        .filter(|f| f.id() == id || f.uses().count() == 3)
        .map(scx_brep::Face::id)
        .collect();
    let out = direct::delete_faces(&b, &all, cx).unwrap();
    assert!((valid(&out.body, cx) - valid(&r, cx)).abs() < 1e-6);
}

/// The chamfer's face and its two end triangles.
fn strip_and_ends(b: &Brep) -> (FaceId, [FaceId; 2]) {
    let strip = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Procedural(_)))
        .unwrap()
        .id();
    let mut ends = b
        .faces()
        .filter(|f| f.uses().count() == 3)
        .map(scx_brep::Face::id);
    let ends = [ends.next().unwrap(), ends.next().unwrap()];
    (strip, ends)
}

/// The chamfer that goes on over a second face at its end is one chamfer: picked by its long piece
/// alone it goes with the last piece and both triangles, each said, and the rounded prism comes back.
#[test]
fn a_chord_picked_by_its_long_piece_goes_with_its_last_one() {
    bar::in_both(|cx| {
        for (dx, dy) in [(0.25, 0.1), (0.5, -0.4)] {
            let (r, h) = bevel_across_round(dx, dy, cx);
            let expected = valid(&r, cx);
            let strips = h
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Procedural(_)));
            let long = strips.max_by(|a, b| {
                let size = |f: &scx_brep::Face<'_>| {
                    let b = f.bounding_box().unwrap();
                    (b.max() - b.min()).length()
                };
                size(a).total_cmp(&size(b))
            });
            let long = long.unwrap().id();
            let out = direct::delete_faces(&h, &[long], cx).unwrap();
            assert!((valid(&out.body, cx) - expected).abs() < 1e-6);
            assert_eq!(out.body.faces().count(), r.faces().count());
            assert_eq!(out.body.edges().count(), r.edges().count());
            let said = out.report.warnings.iter().filter(|w| end_said(w));
            assert_eq!(said.count(), 3);
        }
    });
}

/// Whether `w` says that an end not picked went.
fn end_said(w: &Warning) -> bool {
    matches!(
        w.kind,
        WarningKind::FaceUsedUp { .. } | WarningKind::EndWentWithBlend { .. }
    )
}

/// The triangles that close with the chamfer are said once each, unless they were picked: as the
/// chamfer's own ends by `direct`, which reads those first, as used up by `scx_local`, where they
/// closed.
#[test]
fn the_end_panels_that_close_with_a_chord_are_said() {
    bar::in_both(|cx| {
        let (_, h) = bevel_across_round(-0.25875, 0.27, cx);
        let (strip, ends) = strip_and_ends(&h);
        let said = |picks: &[FaceId], cx: &mut Cx<'_>| -> Vec<Warning> {
            let out = direct::delete_faces(&h, picks, cx).unwrap();
            for id in ends {
                assert!(out.changes.faces.kept(id).is_empty());
            }
            let gone: Vec<_> = out.report.warnings.into_iter().filter(end_said).collect();
            let own = WarningKind::EndWentWithBlend { blend: strip };
            assert!(gone.iter().all(|w| w.kind == own), "{gone:?}");
            let out = scx_local::delete_faces(&h, picks, cx).unwrap();
            let used = out.report.warnings.into_iter().filter(end_said);
            let used: Vec<_> = used.collect();
            let of = |said: &[Warning]| said.iter().map(|w| w.entity).collect::<Vec<_>>();
            assert_eq!(of(&gone), of(&used));
            used
        };
        // Each closes where a rail of the round ends on the skew side: one on the wall, 0.35 up,
        // the other on the bottom, 0.35 in.
        let (d, l) = (
            (-0.25875, 24.27),
            f64::sqrt(0.25875 * 0.25875 + 24.27 * 24.27),
        );
        let wall = Point3::new(-11.75875, 12.27, -8.65);
        let on_side = |x: f64| 12. - 0.27 * (x - 11.5) / 23.25875;
        for (picks, left) in [
            (vec![strip], vec![ends[0], ends[1]]),
            (vec![strip, ends[0]], vec![ends[1]]),
            (vec![ends[1], strip], vec![ends[0]]),
            (vec![ends[0], strip], vec![ends[1]]),
            (vec![strip, ends[1]], vec![ends[0]]),
        ] {
            let said = said(&picks, cx);
            let named: Vec<_> = said.iter().map(|w| w.entity).collect();
            assert_eq!(
                named,
                left.iter().map(|&f| Entity::Face(f)).collect::<Vec<_>>()
            );
            for w in &said {
                let WarningKind::FaceUsedUp {
                    at,
                    after: None,
                    others: 0,
                    ..
                } = w.kind
                else {
                    panic!("{w:?}")
                };
                let [x, y, z] = at.map(Mm::mm);
                let p = Point3::new(x, y, z);
                if w.entity == Entity::Face(ends[0]) {
                    assert!(p.distance(wall) < 1e-9, "{p:?}");
                } else {
                    // How far in from the wall, square to it.
                    let inside = ((x + 11.5) * d.1 - (y + 12.) * d.0) / l;
                    assert!(
                        (z + 9.).abs() < 1e-9 && (inside - 0.35).abs() < 1e-9,
                        "{p:?}"
                    );
                    assert!((y - on_side(x)).abs() < 1e-9, "{p:?}");
                }
            }
        }
        assert!(said(&[strip, ends[0], ends[1]], cx).is_empty());
    });
}

/// Where a face the chamfer closes on, or one at the corner a triangle would close in, is picked as well,
/// no triangle goes unpicked: nothing is said of a corner the body does not have. The round and
/// the chamfer together are refused, and with both triangles picked too they give the plain block.
#[test]
fn an_end_panel_stays_where_a_face_it_closes_on_goes_too() {
    type Delete = fn(&Brep, &[FaceId], &mut Cx<'_>) -> Result<Done<Deleted>, String>;
    bar::in_both(|cx| {
        let (_, h) = bevel_across_round(-0.25875, 0.27, cx);
        let (strip, ends) = strip_and_ends(&h);
        let round = h
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let round = round.unwrap().id();
        let used = |w: &&Warning| end_said(w);
        let both: [Delete; 2] = [
            |b, f, cx| scx_local::delete_faces(b, f, cx).map_err(|e| format!("{e:?}")),
            |b, f, cx| direct::delete_faces(b, f, cx).map_err(|e| format!("{e:?}")),
        ];
        for delete in both {
            let alone = delete(&h, &[strip], cx).unwrap();
            assert_eq!(alone.report.warnings.iter().filter(used).count(), 2);
            for picks in [[strip, round], [round, strip]] {
                let e = delete(&h, &picks, cx).unwrap_err();
                assert!(e.contains("GapDoesNotClose"), "{e}");
            }
            let block = [round, ends[1], strip, ends[0]];
            let block = delete(&h, &block, cx).unwrap();
            assert_eq!(block.body.faces().len(), 6);
            assert_eq!(block.report.warnings.iter().filter(used).count(), 0);
            // Any other face with the chamfer: each corner said is one of the result's.
            for other in h.faces().map(scx_brep::Face::id) {
                if other == strip || ends.contains(&other) {
                    continue;
                }
                for picks in [[strip, other], [other, strip]] {
                    let Ok(out) = delete(&h, &picks, cx) else {
                        continue;
                    };
                    for w in out.report.warnings.iter().filter(used) {
                        // the chamfer's own end is said with no place
                        let WarningKind::FaceUsedUp { at, .. } = w.kind else {
                            continue;
                        };
                        let [x, y, z] = at.map(Mm::mm);
                        let p = Point3::new(x, y, z);
                        let mut corners = out.body.vertices();
                        assert!(corners.any(|v| v.point().distance(p) < 1e-5), "{w:?}");
                    }
                }
            }
        }
    });
}

/// A triangle with anything of its own does not close with the chamfer: it is not deleted
/// unpicked, and the pick is refused. A bore in it, a corner cut off it, the wall's upright
/// edge at its tip rounded.
#[test]
fn an_end_panel_with_more_to_it_is_never_taken_along() {
    bar::in_both(|cx| {
        for what in 0..3 {
            let (_, h) = sized_bevel(-0.25875, 0.27, [2., 0.8], None, cx);
            let (_, ends) = strip_and_ends(&h);
            let level = |f: &FaceId| {
                let z = |v: Point3| (v.z + 7.).abs() < 1e-6;
                h.face(*f).unwrap().uses().all(|u| z(u.start().point()))
            };
            let flat = ends.into_iter().find(level).unwrap();
            let tips: Vec<_> = h
                .face(flat)
                .unwrap()
                .uses()
                .map(scx_brep::Use::start)
                .collect();
            let sum = tips
                .iter()
                .fold(Vec3::ZERO, |s, v| s + (v.point() - Point3::ORIGIN));
            let mid = Point3::ORIGIN + sum * (1. / 3.);
            let tip = tips
                .iter()
                .map(|v| v.point())
                .min_by(|p, q| (p.x - p.y).total_cmp(&(q.x - q.y)))
                .unwrap();
            let cut = |tool: &Brep, cx: &mut Cx<'_>| {
                scx_boolean::boolean(&h, tool, scx_boolean::BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            };
            let b = match what {
                0 => {
                    let at = frame(mid.x, mid.y, mid.z);
                    let bore = scx_make::cylinder(&at, mm(0.05), mm(1.), cx).unwrap().body;
                    cut(&bore, cx)
                }
                1 => {
                    let at = frame(tip.x - 0.1, tip.y - 0.1, tip.z);
                    let corner = scx_make::block(&at, [mm(0.2), mm(0.2), mm(1.)], cx)
                        .unwrap()
                        .body;
                    cut(&corner, cx)
                }
                _ => {
                    let on = |p: Point3| p.z > -7.1 && p.x < -11. && p.y > 11.;
                    let upright = h.edges().find(|e| {
                        let (p, q) = (e.start().point(), e.end().point());
                        on(p) && on(q) && (p.z - q.z).abs() > 10.
                    });
                    let ask = BlendAsk {
                        edges: vec![upright.unwrap().id()],
                        size: Size::Radius(mm(0.1)),
                        section: Section::Circle,
                    };
                    scx_blend::blend(&h, &[ask], cx).unwrap().done.body
                }
            };
            valid(&b, cx);
            let (strip, flat) = (
                b.faces()
                    .find(|f| matches!(f.surface(), Surface::Procedural(_)))
                    .unwrap()
                    .id(),
                b.face(flat).unwrap(),
            );
            assert!(flat.loops().len() > 1 || flat.uses().count() > 3);
            let out = direct::delete_faces(&b, &[strip], cx).map(|out| out.changes);
            let named = scx_local::DeleteUnsupported::BevelEndStays {
                face: flat.id(),
                by: strip,
            };
            let named = scx_offset::OffsetError::Local(named.into());
            assert_eq!(out.unwrap_err(), named, "{what}");
        }
    });
}

/// Where another part of the pick is what fails, its own cause is kept, though a triangle at the
/// chamfer's end stays too. Each alone is refused for its own reason.
#[test]
fn a_gap_elsewhere_keeps_its_cause_beside_an_end_panel_that_stays() {
    bar::in_both(|cx| {
        let (_, h) = sized_bevel(-0.25875, 0.27, [2., 0.8], None, cx);
        let (strip, ends) = strip_and_ends(&h);
        let corners = |f: FaceId| h.face(f).unwrap().uses().map(|u| u.start().point());
        let level = |f: &FaceId| corners(*f).all(|p| (p.z + 7.).abs() < 1e-6);
        let flat = ends.into_iter().find(level).unwrap();
        let sum = corners(flat).fold(Vec3::ZERO, |s, p| s + (p - Point3::ORIGIN));
        let mid = Point3::ORIGIN + sum * (1. / 3.);
        let at = frame(mid.x, mid.y, mid.z);
        let bore = scx_make::cylinder(&at, mm(0.05), mm(1.), cx).unwrap().body;
        let b = scx_boolean::boolean(&h, &bore, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let strip = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Procedural(_)))
            .map_or(strip, scx_brep::Face::id);
        // the wall on the far side: its neighbours above and below are parallel
        let wall = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().x > 11.4))
            .unwrap()
            .id();
        let refused = |picks: &[FaceId], cx: &mut Cx<'_>| {
            let out = direct::delete_faces(&b, picks, cx).map(|out| out.changes);
            out.unwrap_err()
        };
        let named = scx_local::DeleteUnsupported::BevelEndStays {
            face: flat,
            by: strip,
        };
        let named = scx_offset::OffsetError::Local(named.into());
        assert_eq!(refused(&[strip], cx), named);
        let own = refused(&[wall], cx);
        assert_ne!(own, named);
        assert_eq!(refused(&[strip, wall], cx), own);
        assert_eq!(refused(&[wall, strip], cx), own);
    });
}

/// An edge of a triangle that records an accuracy past the zone may lie that far outside the
/// faces beside the chamfer: the triangle is not shown to close, and stays.
#[test]
fn an_end_panel_with_a_wide_edge_is_never_taken_along() {
    bar::in_both(|cx| {
        let (r, h) = bevel_across_round(-0.25875, 0.27, cx);
        let (strip, ends) = strip_and_ends(&h);
        for (by, goes) in [(1e-6, true), (1e-4, false)] {
            for face in ends {
                for edge in h.face(face).unwrap().uses().map(|u| u.edge().id()) {
                    let mut draft = h.edit();
                    draft.edge_mut(edge).unwrap().accuracy =
                        Some(std::sync::Arc::new(scx_num::cert::Recorded {
                            acc: scx_num::units::Accuracy::new(mm(by)).unwrap(),
                            basis: scx_num::cert::Basis::Stated,
                        }));
                    let b = draft.finish(cx.doc).unwrap().0;
                    let out = direct::delete_faces(&b, &[strip], cx);
                    if goes {
                        assert!((valid(&out.unwrap().body, cx) - valid(&r, cx)).abs() < 1e-6);
                    } else {
                        let named = scx_local::DeleteUnsupported::BevelEndStays { face, by: strip };
                        let named = scx_offset::OffsetError::Local(named.into());
                        assert_eq!(out.map(|out| out.changes).unwrap_err(), named);
                        // nor on any other route of a person's pick
                        let named = scx_local::DeleteUnsupported::BevelEndStays { face, by: strip };
                        let named = scx_local::LocalError::from(named);
                        let out = scx_local::delete_faces(&b, &[strip], cx);
                        assert_eq!(out.map(|out| out.changes).unwrap_err(), named);
                        let out = scx_blend::delete_faces_past_later_round(&b, &[strip], cx);
                        assert_eq!(out.map(|out| out.changes).unwrap_err(), named);
                        // a step's own deletion, with one end or none: a closure farther off
                        // would leave the triangle folded on its old edge
                        for picks in [
                            vec![strip],
                            ends.iter()
                                .copied()
                                .filter(|&f| f != face)
                                .chain([strip])
                                .collect(),
                        ] {
                            let out = scx_local::delete_picks_alone(&b, &picks, cx);
                            assert!(out.is_err(), "{picks:?}: {:?}", out.map(|out| out.changes));
                        }
                    }
                }
            }
        }
    });
}

/// With the round's own face a net too, the edge back along it is a net curve.
#[test]
fn a_kept_edge_on_a_net_is_not_retraced() {
    bar::in_both(|cx| {
        let (r, h) = bevel_across_round(-0.25875, 0.27, cx);
        let (strip, ends) = strip_and_ends(&h);
        let mut draft = h.edit();
        for f in h.faces() {
            let net = match f.surface() {
                Surface::Procedural(p) => match p.definition() {
                    scx_surface::Definition::Blend(b) => b.net().clone(),
                    _ => continue,
                },
                Surface::Plane(_) => continue,
                s => s.to_nurbs(&f.uv_box().unwrap()).unwrap(),
            };
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(net));
        }
        let b = draft.finish(cx.doc).unwrap().0;
        valid(&b, cx);
        let refused = direct::delete_faces(&b, &[strip], cx).map(|out| out.changes);
        assert!(refused.is_err(), "{refused:?}");
        let out = direct::delete_faces(&b, &[strip, ends[0], ends[1]], cx).unwrap();
        assert!((valid(&out.body, cx) - valid(&r, cx)).abs() < 1e-6);
    });
}

/// A bevel across the corner of a wall that leans by `k` from the crease it stands on, deleted.
/// The corner takes an edge from (95, 10, 0) to (100, 10 - 5k, 5k), beside the crease along
/// y = 10. While the two are one within the resolution the corner slides along the crease instead.
#[test]
fn an_edge_that_leaves_the_kept_one_is_not_taken_for_it() {
    let prism = |ring: &[(f64, f64)], at: fn(f64, f64, f64) -> Point3, ends, cx: &mut Cx<'_>| {
        let n = ring.len();
        let side = |w: f64| ring.iter().map(move |&(u, v)| at(u, v, w));
        let (lo, hi): (f64, f64) = ends;
        let points: Vec<_> = side(lo).chain(side(hi)).collect();
        let mut rings: Vec<Vec<usize>> = vec![(0..n).rev().collect(), (n..2 * n).collect()];
        rings.extend((0..n).map(|i| vec![i, (i + 1) % n, (i + 1) % n + n, i + n]));
        scx_make::polyhedron(&points, &rings, cx).unwrap().body
    };
    bar::in_both(|cx| {
        for k in [5e-7, 1e-6, 5e-6, 9e-6, 19e-6, 1e-3] {
            let foot = [(0., -5.), (20., -5.), (20., 0.), (10., 0.), (0., 10.)];
            let foot = prism(&foot, |u, v, w| Point3::new(w, u, v), (0., 105.), cx);
            let wall = [
                (0., 0.),
                (100., 0.),
                (100., 5.),
                (95., 10.),
                (0., 10. + 95. * k),
            ];
            let wall = prism(&wall, Point3::new, (-2., 40.), cx);
            let b = scx_boolean::boolean(&foot, &wall, scx_boolean::BooleanOp::Union, cx)
                .unwrap()
                .body;
            let bevel = b.faces().find(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let n = p.frame().z().as_vec();
                (n.x.abs() - 0.5f64.sqrt()).abs() < 1e-9 && (n.y - n.x).abs() < 1e-9
            });
            let out = direct::delete_faces(&b, &[bevel.unwrap().id()], cx).unwrap();
            let want = 50750. + 180000. * k + 125. * k * k / 6.;
            // slid, the edge lies on the crease, off the wall's plane by less than the tolerance
            let off = if k < 4e-6 { 1e-8 * want } else { 1e-6 };
            let v = valid(&out.body, cx);
            assert!((v - want).abs() < off, "{k}: {v}, not {want}");
        }
    });
}

/// Beside an arc the round is a torus and its end a traced curve. Put back, it can have a sharp
/// start, so the pick is refused as before; it never comes back as a body with a finding.
#[test]
fn a_chord_on_the_end_of_a_round_along_an_arc_is_refused_alone() {
    bar::in_both(|cx| {
        let (_, h) = sized_bevel(0.25, 0.1, [0.35, 0.04], Some(40.), cx);
        let strips: Vec<_> = h
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert!(!strips.is_empty());
        // Nor does the triangle at the chamfer's straight part go when the other one is picked.
        let ends = h.faces().filter(|f| f.uses().count() == 3);
        let one = |f: scx_brep::Face<'_>| [&strips[..], &[f.id()]].concat();
        for picks in ends.map(one).chain([strips.clone()]) {
            let out = direct::delete_faces(&h, &picks, cx).map(|out| out.changes);
            assert!(out.is_err(), "{out:?}");
        }
    });
}

fn bevel_at_a_leaning_end(s: f64, t: f64, r: f64, w: f64, cx: &mut Cx<'_>) -> (Brep, Brep) {
    let mut p = Vec::new();
    for z in [0., 20.] {
        for (x, y) in [(0., 0.), (20., 0.), (20., 20.), (0., 20.)] {
            p.push(Point3::new(x, y, if z == 0. { s * x + t * y } else { z }));
        }
    }
    let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
    for i in 0..4 {
        let j = (i + 1) % 4;
        rings.push(vec![i, j, j + 4, i + 4]);
    }
    let b = scx_make::polyhedron(&p, &rings, cx).unwrap().body;
    let edge = b
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().x.abs() < 1e-8 && v.point().y.abs() < 1e-8)
        })
        .unwrap()
        .id();
    let round = scx_blend::blend(
        &b,
        &[BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    let arc = round
        .edges()
        .find(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| v.point().x < r + 1e-5 && v.point().y < r + 1e-5 && v.point().z < 1.)
        })
        .unwrap()
        .id();
    let h = scx_blend::blend(
        &round,
        &[BlendAsk {
            edges: vec![arc],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(w))),
            section: Section::Chord,
        }],
        cx,
    )
    .unwrap()
    .done
    .body;
    (round, h)
}

#[test]
fn the_sides_at_a_chamfer_tip_keep_clear_when_turned() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let (stock, cut) = bevel_at_a_leaning_end(0.04, 0.04, 0.5, 0.25, cx);
    let volume = valid(&stock, cx);
    for angle in [0., 0.38, 1.22] {
        let map = Affine::rotation(Point3::ORIGIN, Vec3::new(1., 2., 3.), angle).unwrap();
        let mut edit = cut.edit();
        edit.transform(&map, &doc).unwrap();
        let turned = edit.finish(&doc).unwrap().0;
        let bytes = scx_record::encode(&turned).unwrap();
        let b = scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap();
        let mut faces: Vec<_> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Procedural(_)) || f.uses().count() == 3)
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(faces.len(), 3);
        for _ in 0..2 {
            let out = direct::delete_faces(&b, &faces, cx).unwrap();
            assert!((valid(&out.body, cx) - volume).abs() < 1e-6);
            assert_eq!(out.body.faces().len(), stock.faces().len());
            assert_eq!(out.body.edges().len(), stock.edges().len());
            for v in stock.vertices() {
                let p = map.apply(v.point());
                assert!(out.body.vertices().any(|q| q.point().distance(p) < 1e-6));
            }
            for &id in &faces {
                assert!(out.changes.faces.kept(id).is_empty());
            }
            faces.reverse();
        }
    }
}

/// A check for the fault seen, a sharp trim where the rounds meet: a body given back unchanged would pass.
#[test]
fn tilting_a_flat_bar_does_not_return_a_sharp_trim_at_the_meeting_rounds() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = rounded_radius(1., 8.1, 0., 1., cx);
    let cap = b
        .faces()
        .find(|f| {
            matches!(f.surface(),Surface::Plane(p) if
         (p.frame().origin().z-8.9).abs()<1e-8 && p.frame().z().as_vec().z.abs()>0.99)
        })
        .unwrap()
        .id();
    let tilt = Motion::Rotate {
        point: Point3::new(-1., 1., 8.9),
        axis: Vec3::X.normalized().unwrap(),
        angle: 5_f64.to_radians(),
    };
    match direct::move_faces(&b, &[cap], tilt, cx) {
        Ok(out) => {
            valid(&out.body, cx);
        }
        Err(scx_offset::OffsetError::Unsupported(scx_offset::OffsetUnsupported::Blend {
            ..
        })) => {}
        Err(e) => panic!("{e:?}"),
    }
}
