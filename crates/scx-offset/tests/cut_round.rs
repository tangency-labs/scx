// Written for solidcorex. Apache-2.0.
//! A round that a bar out of its side, or a slot in it, cuts along its rails is not left behind
//! when the lid moves (row PF9819): the edit is refused by its name. Block of 20 about the origin,
//! lid edges rounded by 2.5. Volumes by integrating the sections over the height.
#![allow(clippy::unwrap_used)]
use scx_blend::{BlendAsk, Size};
use scx_boolean::BooleanOp;
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, NoTrace, Scratch, Settings},
};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    math::Affine,
    units::Length,
    vector2d::Point2 as P2,
    vector3d::{Point3 as P, Vec3 as V},
};
use scx_offset::{BlendWhy, OffsetError, OffsetUnsupported, direct};
use scx_planar::{Region, Segment, Sense};
use scx_surface::{Surface, blend::Section};

fn boxed(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(P::new(at[0], at[1], at[2]), V::Z, V::X).unwrap();
    scx_make::block(&at, size.map(Length::from_mm), cx)
        .unwrap()
        .body
}

/// The block with its lid edges towards `towards` rounded and a bar 0.8 wide and 0.25 high over
/// the -Y side about `x`, its top at `z`, joined or taken out.
fn cut(towards: &[V], x: f64, z: f64, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    cut_wide(towards, (x, 0.8), z, op, cx)
}

/// The same, the bar about `x` and `wide`.
fn cut_wide(towards: &[V], (x, wide): (f64, f64), z: f64, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    let b = boxed([-10.; 3], [20.; 3], cx);
    let on = |p: P, n: V| (p.to_vec().dot(n) - 10.).abs() < 1e-9;
    let edge = |n: &V| {
        let mut edges = b.edges().filter(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|p| on(p.point(), *n) && on(p.point(), V::Z))
        });
        edges.next().unwrap().id()
    };
    let ask = BlendAsk {
        edges: towards.iter().map(edge).collect(),
        size: Size::Radius(Length::from_mm(2.5)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
    let bar = boxed([x - 0.5 * wide, -10.4, z - 0.25], [wide, 1.4, 0.25], cx);
    let made = scx_boolean::boolean(&b, &bar, op, cx).unwrap();
    made.body.compact().0
}

fn plane(b: &Brep, n: V) -> FaceId {
    let on = |p: P| (p.to_vec().dot(n) - 10.).abs() < 1e-9;
    let mut faces = b.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(_)) && f.uses().all(|u| on(u.start().point()))
    });
    faces.next().unwrap().id()
}

fn round(b: &Brep, n: V) -> FaceId {
    let near = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(c) if (c.frame().origin().to_vec().dot(n) - 7.5).abs() < 1e-6);
    let mut faces = b.faces().filter(near);
    faces.next().unwrap().id()
}

fn volume(b: &Brep) -> f64 {
    let accuracy = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    scx_mass::volume(b, accuracy, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// `faces` moved by `by`, as a motion and as replacements.
fn edits(b: &Brep, faces: &[FaceId], by: V, set: &Settings) -> [Result<Brep, OffsetError>; 2] {
    let doc = Document::default();
    let run = |f: &dyn Fn(&mut Cx<'_>) -> Result<Brep, OffsetError>| {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, set, &mut scratch, &stop, &NoTrace))
    };
    let to = Affine::translation(by);
    let on = |&f: &FaceId| {
        let moved = b.face(f).unwrap().surface().transformed(&to).unwrap();
        (f, moved.0)
    };
    let with: Vec<_> = faces.iter().map(on).collect();
    [
        run(&|cx| Ok(direct::replace_faces(b, &with, cx)?.body)),
        run(&|cx| {
            let by = scx_local::Motion::Translate(by);
            Ok(direct::move_faces(b, faces, by, cx)?.body)
        }),
    ]
}

fn made<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, set) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace))
}

fn right(b: &Brep, want: f64) {
    let clean = made(|cx| {
        scx_check::check(b, cx, scx_check::Scope::Full)
            .unwrap()
            .is_clean()
    });
    let got = volume(b);
    assert!(clean && (got - want).abs() < 2e-6, "{clean} {got} {want}");
}

/// Refused by the name of the cut `round`: read as none, or read and not taken off or put back.
fn named(e: &OffsetError, round: FaceId) -> bool {
    matches!(e, OffsetError::Unsupported(OffsetUnsupported::Blend { face, why: BlendWhy::Unread | BlendWhy::Cut { .. } }) if *face == round)
}

const THREE: [V; 3] = [V::new(-1., 0., 0.), V::new(0., -1., 0.), V::Y];

/// The lid alone, or with one of the rounds the bar leaves whole. The rounds of the lid follow it,
/// and the cut one would have stayed at its height: 7812.246214 for a bar at 7.6 and the lid down
/// 0.3, where 7802.603506 is right.
#[test]
fn a_lid_does_not_leave_a_cut_round_at_its_height() {
    for (z, op) in [
        (7.6, BooleanOp::Union),
        (9., BooleanOp::Union),
        (7.6, BooleanOp::Subtract),
    ] {
        let b = made(|cx| cut(&THREE, 0., z, op, cx));
        let behind = round(&b, THREE[1]);
        let lid = plane(&b, V::Z);
        for with in [None, Some(THREE[0]), Some(THREE[2])] {
            let faces: Vec<_> = [lid]
                .into_iter()
                .chain(with.map(|n| round(&b, n)))
                .collect();
            for d in [0.3, -0.3] {
                for off in [false, true] {
                    let set = Settings::new().with_geometry_promotion_disabled(off);
                    for out in edits(&b, &faces, V::Z * d, &set) {
                        let e = out.unwrap_err();
                        // beside a slot the named round is refused first, by its removal
                        if op == BooleanOp::Subtract && with.is_some() {
                            continue;
                        }
                        assert!(
                            named(&e, behind),
                            "bar {z} {op:?} with {with:?} by {d}: {e:?}"
                        );
                    }
                }
            }
        }
    }
}

/// All three rounds named with the lid, the bar across the corner of two: the cut one follows by
/// itself, and the others came off without it and left both its corners sharp (7810.039781 for
/// 7802.620416).
#[test]
fn a_run_does_not_come_off_without_the_cut_round_it_is_mitred_with() {
    let b = made(|cx| cut(&[THREE[0], THREE[1], V::X], -9.5, 8., BooleanOp::Union, cx));
    let mut faces = vec![plane(&b, V::Z)];
    faces.extend([THREE[0], THREE[1], V::X].map(|n| round(&b, n)));
    for out in edits(&b, &faces, V::Z * -0.3, &Settings::new()) {
        assert!(out.is_err(), "{:?}", out.map(|b| volume(&b)));
    }
}

/// The same with the bar clear of the corners: the lid and all three rounds go to their new places
/// one by one, moved as well as replaced.
#[test]
fn a_lid_moves_with_all_its_rounds_named_the_cut_one_among_them() {
    let b = made(|cx| cut(&THREE, 0., 9., BooleanOp::Union, cx));
    let mut faces = vec![plane(&b, V::Z)];
    faces.extend(THREE.map(|n| round(&b, n)));
    for (d, want) in [(0.3, 8042.649128332), (-0.3, 7802.729589848)] {
        for out in edits(&b, &faces, V::Z * d, &Settings::new()) {
            right(&out.unwrap(), want);
        }
    }
}

/// The cut round alone named with the lid: with the bar in the middle its neighbours follow and
/// meet it, with the bar at the mitre the body was clean and wrong (7810.039781), so that is
/// refused before anything is built.
#[test]
fn a_cut_round_named_alone_keeps_its_mitres_or_is_refused() {
    let picks = |b: &Brep| [plane(b, V::Z), round(b, THREE[1])];
    let b = made(|cx| cut(&THREE, 0., 9., BooleanOp::Union, cx));
    for (d, want) in [(0.3, 8042.649128332), (-0.3, 7802.729589848)] {
        let [put, _] = edits(&b, &picks(&b), V::Z * d, &Settings::new());
        right(&put.unwrap(), want);
    }
    for towards in [&[THREE[0], THREE[1]][..], &[THREE[0], THREE[1], V::X]] {
        let b = made(|cx| cut(towards, -9.5, 8., BooleanOp::Union, cx));
        let [put, moved] = edits(&b, &picks(&b), V::Z * -0.3, &Settings::new());
        let e = put.unwrap_err();
        assert!(named(&e, round(&b, THREE[1])), "{e:?}");
        assert!(moved.is_err());
    }
}

/// Controls: a bar under the round is no cut of it, and a cut round on a lid that stays is where
/// it belongs while a side moves with its own round.
#[test]
fn a_whole_round_follows_and_a_cut_one_stays_on_a_lid_that_stays() {
    let b = made(|cx| cut(&THREE, 0., 7., BooleanOp::Union, cx));
    let faces = [plane(&b, V::Z), round(&b, THREE[0])];
    for (d, want) in [(0.3, 8042.600259395), (-0.3, 7802.600259395)] {
        for out in edits(&b, &faces, V::Z * d, &Settings::new()) {
            right(&out.unwrap(), want);
        }
    }
    // nor is one left behind by a lid moved in its own plane
    let b = made(|cx| cut(&THREE, 0., 8., BooleanOp::Union, cx));
    let start = volume(&b);
    for out in edits(&b, &[plane(&b, V::Z)], V::X * 0.3, &Settings::new()) {
        right(&out.unwrap(), start);
    }
    let b = made(|cx| cut(&[THREE[0], THREE[1], V::X], -5., 8., BooleanOp::Union, cx));
    let faces = [plane(&b, THREE[0]), round(&b, THREE[0])];
    for out in edits(&b, &faces, V::X * 0.3, &Settings::new()) {
        right(&out.unwrap(), 7803.008511);
    }
}

/// A prepared lid is refused by the motion that would leave the round behind, not by one along
/// its own plane, and a side drafted under its cut round is refused as well.
#[test]
fn a_drag_and_a_draft_do_not_leave_a_cut_round_behind() {
    let b = made(|cx| cut(&THREE, 0., 8., BooleanOp::Union, cx));
    let behind = round(&b, THREE[1]);
    let unread = |e: &OffsetError| named(e, behind);
    let lid = [plane(&b, V::Z)];
    let start = volume(&b);
    made(|cx| {
        let drag = direct::prepare(&b, &lid, cx).unwrap();
        for d in [0.3, -0.3] {
            let e = drag
                .apply(scx_local::Motion::Translate(V::Z * d), cx)
                .unwrap_err();
            assert!(unread(&e), "{d}: {e:?}");
        }
        let along = scx_local::Motion::Translate(V::X * 0.3);
        let slid = drag.apply(along, cx).unwrap().body;
        assert!((volume(&slid) - start).abs() < 2e-6);
    });
    let at = Frame::new(P::new(0., 0., -10.), V::Z, V::X).unwrap();
    let side = [plane(&b, THREE[1])];
    let neutral = scx_surface::Plane::new(at);
    let e = made(|cx| {
        scx_offset::draft_faces(
            &b,
            &side,
            &neutral,
            at.z(),
            scx_local::DraftAngle::FromPull(0.03),
            cx,
        )
    })
    .unwrap_err();
    assert!(unread(&e), "{e:?}");
}

/// Offset Face takes the same rounds along: 8299.788567 for a lid up by 1 over a bar at 8, where
/// 8347.927515 is right. A slot in the round comes off first and goes back, and that still builds.
#[test]
fn an_offset_lid_does_not_leave_a_cut_round_behind() {
    let up = |b: &Brep, d: f64| {
        let asks = [(plane(b, V::Z), Length::from_mm(d))];
        made(|cx| scx_offset::offset_faces(b, &asks, scx_offset::Join::Extend, cx))
    };
    let sets = [
        &[THREE[0], THREE[1]][..],
        &[THREE[0], THREE[1], V::X],
        &[THREE[1]],
    ];
    for towards in sets {
        for z in [7.6, 9.] {
            let b = made(|cx| cut(towards, -7., z, BooleanOp::Union, cx));
            for d in [0.3, -0.3, 1.] {
                let e = up(&b, d).unwrap_err();
                // or as the run it is mitred with
                let run = matches!(
                    &e,
                    OffsetError::Unsupported(OffsetUnsupported::Blend {
                        why: BlendWhy::Chain,
                        ..
                    })
                );
                assert!(
                    run || named(&e, round(&b, THREE[1])),
                    "{towards:?} bar {z} by {d}: {e:?}"
                );
            }
        }
    }
    // -X, -Y and +Y: the chain is refused before it
    let b = made(|cx| cut(&THREE, -7., 7.6, BooleanOp::Union, cx));
    assert!(up(&b, 0.3).is_err());
    let b = made(|cx| cut(&THREE, 0., 7., BooleanOp::Union, cx));
    right(&up(&b, 0.3).unwrap().body, 8042.600259395);
    let b = made(|cx| cut(&THREE[..2], 0., 7.6, BooleanOp::Subtract, cx));
    right(&up(&b, 0.3).unwrap().body, 8067.647514909);
}

/// A bar or a slot as long as the round. With its top at 8.75 it leaves the round in two pieces, one
/// on the lid and one on the side; at 7.6 it covers the whole rail on the side, and the piece left
/// touches the lid alone. Neither is a round by itself: the lid rose and it stayed, 15 = 0.3 x 2.5 x
/// 20 short. So too with that piece moved along, the rest of the round left. At 7.35 the bar is
/// below the round, which follows.
#[test]
fn a_round_cut_right_through_is_not_left_behind() {
    let unread = |e: &OffsetError| {
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::Blend {
                why: BlendWhy::Unread | BlendWhy::Cut { .. },
                ..
            })
        )
    };
    for (z, op) in [7.35, 7.6, 8.75]
        .into_iter()
        .flat_map(|z| [(z, BooleanOp::Union), (z, BooleanOp::Subtract)])
    {
        let b = made(|cx| cut_wide(&[THREE[1]], (0., 30.), z, op, cx));
        let lid = plane(&b, V::Z);
        let piece = round(&b, THREE[1]);
        for d in [-0.3, -0.2, 0.3, 1.] {
            let asks = [(lid, Length::from_mm(d))];
            let offset = made(|cx| {
                let out = scx_offset::offset_faces(&b, &asks, scx_offset::Join::Extend, cx)?;
                Ok(out.body)
            });
            let [put, moved] = edits(&b, &[lid], V::Z * d, &Settings::new());
            for (how, out) in [("offset", offset), ("put", put), ("move", moved)] {
                let at = format!("{how} {op:?} at {z} by {d}");
                if z > 7.5 {
                    let e = out.unwrap_err();
                    assert!(unread(&e), "{at}: {e:?}");
                } else if d > 0. {
                    // the lid rides on its round: a slab as thick as the step, 20 x 20
                    let got = volume(&out.unwrap_or_else(|e| panic!("{at}: {e:?}")));
                    assert!((got - volume(&b) - 400. * d).abs() < 1e-6, "{at}: {got}");
                }
            }
            if z > 7.5 {
                for out in edits(&b, &[lid, piece], V::Z * d, &Settings::new()) {
                    let e = out.unwrap_err();
                    assert!(unread(&e), "both, {op:?} at {z} by {d}: {e:?}");
                }
            }
        }
    }
}

/// The lid, the side and the cut round between them, in every order and dragged: the bar at the
/// mitre, all three down by 0.3. The side stays in its plane, which says nothing of the lid: named
/// before it, it alone was looked at, and 7831.656677536 was built where 7827.947667433 is right.
#[test]
fn the_order_of_the_picks_does_not_matter() {
    let b = made(|cx| cut(&THREE[..2], -9.5, 8., BooleanOp::Union, cx));
    let cut_one = round(&b, THREE[1]);
    let [lid, side] = [V::Z, THREE[1]].map(|n| plane(&b, n));
    for faces in [
        [lid, side, cut_one],
        [lid, cut_one, side],
        [side, lid, cut_one],
        [side, cut_one, lid],
        [cut_one, lid, side],
        [cut_one, side, lid],
    ] {
        let [put, moved] = edits(&b, &faces, V::Z * -0.3, &Settings::new());
        let e = put.unwrap_err();
        assert!(named(&e, cut_one), "{faces:?}: {e:?}");
        assert!(moved.is_err(), "{faces:?}");
        // off the lid, and off the side
        for by in [V::Z * -0.3, V::Y * 0.3] {
            let by = scx_local::Motion::Translate(by);
            let out = made(|cx| {
                let drag = direct::prepare(&b, &faces, cx)?;
                Ok::<_, OffsetError>(drag.apply(by, cx)?.body)
            });
            assert!(out.is_err(), "{faces:?}: {:?}", out.map(|b| volume(&b)));
        }
    }
}

/// The same three with the bar clear of where the mitre goes, at 1.5 further along: the lid's new
/// height tells the two apart, for along the axis alone both bars are within the mitre's width. In
/// every order, against the block made at the new height.
#[test]
fn a_cut_clear_of_the_moved_mitre_is_built() {
    for z in [8., 9.] {
        let b = made(|cx| cut(&THREE[..2], -8., z, BooleanOp::Union, cx));
        let cut_one = round(&b, THREE[1]);
        let [lid, side] = [V::Z, THREE[1]].map(|n| plane(&b, n));
        let right = if z == 8. { 7827.9463183 } else { 7828.0568454 };
        for faces in [
            [lid, side, cut_one],
            [lid, cut_one, side],
            [side, lid, cut_one],
            [side, cut_one, lid],
            [cut_one, lid, side],
            [cut_one, side, lid],
        ] {
            let [put, _] = edits(&b, &faces, V::Z * -0.3, &Settings::new());
            let v = volume(&put.unwrap());
            assert!((v - right).abs() < 1e-5, "{z} {faces:?}: {v}");
        }
    }
}

/// The lid down by 0.2 with the cut round named, clear of its mitres. The top of a bar at 7.5 ends on
/// the very line the round touches its side along, and the bar's sides cut the round only after the
/// edit; beside the bar at 8.75 the round of the mitre is a net.
#[test]
fn a_cut_on_the_rail_and_a_net_at_the_mitre_are_told() {
    let low = made(|cx| cut(&THREE[..2], 0., 7.5, BooleanOp::Union, cx));
    let high = made(|cx| cut(&THREE[..2], 0., 8.75, BooleanOp::Union, cx));
    let twin = scx_bodyq::nurbs_twin_of(&high, &[round(&high, THREE[0])]).unwrap();
    assert_eq!(twin.rewritten.len(), 1);
    for (b, right) in [
        (low, 7867.927942),
        (high, 7868.0038583),
        (twin.body, 7868.0038583),
    ] {
        let faces = [plane(&b, V::Z), round(&b, THREE[1])];
        let [put, _] = edits(&b, &faces, V::Z * -0.2, &Settings::new());
        let v = volume(&put.unwrap());
        assert!((v - right).abs() < 3e-5, "{v} for {right}");
    }
}

/// The cut round and the one opposite are named with the lid, and the round between them follows: it
/// comes off with the opposite one, for the cut is clear of its mitre.
#[test]
fn a_run_beside_a_cut_round_clear_of_its_mitre_comes_off() {
    let b = made(|cx| cut(&THREE, 0., 8.75, BooleanOp::Union, cx));
    let faces = [plane(&b, V::Z), round(&b, THREE[1]), round(&b, THREE[2])];
    for (by, right) in [(-0.2, 7842.6766027), (-0.3, 7802.6898133)] {
        for out in edits(&b, &faces, V::Z * by, &Settings::new()) {
            let v = volume(&out.unwrap());
            assert!((v - right).abs() < 1e-5, "{by}: {v} for {right}");
        }
    }
}

/// The top of a bar over the whole rail runs along the round, and is no other side of it, as a net
/// no more than as a plane. As a net it was taken for one, the hidden side was not looked for, and
/// the lid rose alone: 105.000000000001 more where 119.998666346 is right. The hidden side is found
/// as a net too, whose surface ends under the bar, short of the rail.
#[test]
fn a_bar_over_the_whole_rail_does_not_hide_the_side() {
    let b = made(|cx| cut_wide(&[THREE[1]], (0., 30.), 7.6, BooleanOp::Union, cx));
    let level = |n: V, d: f64| {
        let mut faces = b.faces().filter(|f| {
            matches!(f.surface(), Surface::Plane(_))
                && f.uses()
                    .all(|u| (u.start().point().to_vec().dot(n) - d).abs() < 1e-9)
        });
        faces.next().unwrap().id()
    };
    let (top, side) = (level(V::Z, 7.6), level(THREE[1], 10.));
    let mut bodies = vec![b.clone()];
    for nets in [&[top][..], &[side], &[top, side]] {
        let twin = scx_bodyq::nurbs_twin_of(&b, nets).unwrap();
        assert_eq!(twin.rewritten.len(), nets.len());
        bodies.push(twin.body);
    }
    for b in bodies {
        let (lid, behind) = (plane(&b, V::Z), round(&b, THREE[1]));
        for off in [false, true] {
            let set = Settings::new().with_geometry_promotion_disabled(off);
            let asks = [(lid, Length::from_mm(0.3))];
            let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
            let offset = scx_offset::offset_faces(&b, &asks, scx_offset::Join::Extend, cx);
            let [put, moved] = edits(&b, &[lid], V::Z * 0.3, &set);
            for out in [offset.map(|d| d.body), put, moved] {
                let e = out.map(|b| volume(&b)).unwrap_err();
                assert!(named(&e, behind), "{off}: {e:?}");
            }
        }
    }
}

/// A slot over the whole rail that runs out through the rounds at both ends: two faces lie between
/// the round and its hidden side. It was not found, and the lid went down alone with the two others:
/// 7806.631338 where 7797.609373 is right.
#[test]
fn a_slot_through_the_rounds_at_both_ends_does_not_hide_the_side() {
    let three = [V::X * -1., V::X, V::Y * -1.];
    let b = made(|cx| cut_wide(&three, (0., 30.), 7.6, BooleanOp::Subtract, cx));
    let (lid, behind) = (plane(&b, V::Z), round(&b, V::Y * -1.));
    let set = Settings::new();
    for by in [V::Z * -0.3, V::Z * 0.3] {
        for out in edits(&b, &[lid], by, &set) {
            let e = out.map(|b| volume(&b)).unwrap_err();
            assert!(named(&e, behind), "{by:?}: {e:?}");
        }
    }
}

/// `outline` in the plane across X, its first coordinate Y and its second Z, from `x` on for 20.
fn along_x(outline: Vec<Segment>, x: f64, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(P::new(x, 0., 0.), V::X, V::Y).unwrap();
    prism(outline, &at, 20., cx)
}

fn prism(outline: Vec<Segment>, at: &Frame, long: f64, cx: &mut Cx<'_>) -> Brep {
    let region = Region::new(outline, Vec::new(), cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(long));
    scx_make::extrude(&region, at, span, cx).unwrap().body
}

/// A post of 10 with its rim rounded by 2.5 and a bar out of its side that cuts the round. A lid
/// tilted about the diameter through its seam stays at the one vertex of its loop and stands 0.075
/// off at the sides, so the round is left behind. The same lid slid in its own plane leaves it where
/// it is.
#[test]
fn a_disc_tilted_about_its_seam_does_not_stay() {
    let outline = vec![Segment::circle(P2::new(0., 0.), 10., Sense::Forward)];
    let body = made(|cx| {
        let at = Frame::new(P::new(0., 0., -10.), V::Z, V::X).unwrap();
        let post = prism(outline, &at, 20., cx);
        let on = |p: P| (p.z - 10.).abs() < 1e-9;
        let rim = post.edges().filter(|e| e.middle().is_some_and(on));
        let ask = BlendAsk {
            edges: rim.map(scx_brep::Edge::id).collect(),
            size: Size::Radius(Length::from_mm(2.5)),
            section: Section::Circle,
        };
        let post = scx_blend::blend(&post, &[ask], cx).unwrap().done.body;
        let bar = boxed([0., -10.4, 7.75], [0.8, 1.4, 0.25], cx);
        let made = scx_boolean::boolean(&post, &bar, BooleanOp::Union, cx).unwrap();
        made.body.compact().0
    });
    let lid = plane(&body, V::Z);
    let tilt = Frame::new(P::new(0., 0., 10.), V::new(0., 0.01, 1.), V::X).unwrap();
    let ends = body.face(lid).unwrap().uses().map(|u| u.start().point());
    let ends: Vec<P> = ends.collect();
    assert_eq!(ends.len(), 1);
    assert!(ends.iter().all(|p| p.y.abs() < 1e-9), "{ends:?}");
    let with = [(lid, Surface::Plane(scx_surface::Plane::new(tilt)))];
    let out = made(|cx| direct::replace_faces(&body, &with, cx).map(|d| d.body));
    let e = out.map(|b| volume(&b)).unwrap_err();
    let round = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)));
    let round = round.map(scx_brep::Face::id).find(|&f| named(&e, f));
    assert!(round.is_some(), "{e:?}");
    let start = volume(&body);
    for out in edits(&body, &[lid], V::X * 0.3, &Settings::new()) {
        right(&out.unwrap(), start);
    }
}

/// An arc of 60 degrees runs on smoothly into the lid and meets the side at 30, so it rounds no
/// corner and stays when the lid goes down. A round of another solid on the same cylinder is no other
/// piece of it.
#[test]
fn a_round_of_another_solid_is_no_piece_of_an_arc() {
    let p = |y: f64, z: f64| P2::new(y, z);
    let c = p(-7.5, 7.5);
    let outline = |low: P2| {
        vec![
            Segment::line(p(low.x, -10.), p(10., -10.)),
            Segment::line(p(10., -10.), p(10., 10.)),
            Segment::line(p(10., 10.), p(-7.5, 10.)),
            Segment::arc(c, p(-7.5, 10.), low, Sense::Forward),
            Segment::line(low, p(low.x, -10.)),
        ]
    };
    let low = p(-7.5 - 1.25 * 3_f64.sqrt(), 8.75);
    let one = made(|cx| along_x(outline(low), -10., cx));
    let two = made(|cx| {
        let other = along_x(outline(p(-10., 7.5)), 30., cx);
        scx_boolean::boolean(&one, &other, BooleanOp::Union, cx)
            .unwrap()
            .body
    });
    for b in [one, two] {
        let near = |f: &scx_brep::Face<'_>| {
            let mut ends = f.uses().map(|u| u.start().point());
            ends.all(|p| (p.z - 10.).abs() < 1e-9 && p.x < 11.)
        };
        let lid = b.faces().find(near).unwrap().id();
        let want = volume(&b) - 109.809830305;
        for out in edits(&b, &[lid], V::Z * -0.3, &Settings::new()) {
            right(&out.unwrap(), want);
        }
    }
}

/// The walks that look for a hidden side are charged: every budget short of the refusal is spent, and
/// none of them is read as a body without a cut round. They read more than one unit a face.
#[test]
fn the_search_for_a_hidden_side_is_charged() {
    let b = made(|cx| cut_wide(&[THREE[1]], (0., 30.), 7.6, BooleanOp::Union, cx));
    let (lid, behind) = (plane(&b, V::Z), round(&b, THREE[1]));
    let run = |limit: u64| {
        let (doc, set) = (Document::default(), Settings::new().with_budget(limit));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &set, &mut scratch, &stop, &NoTrace);
        let by = scx_local::Motion::Translate(V::Z * 0.3);
        direct::move_faces(&b, &[lid], by, cx).unwrap_err()
    };
    let mut short = 0;
    while !named(&run(short), behind) {
        let e = run(short);
        assert!(matches!(e, OffsetError::Exhausted), "{short}: {e:?}");
        short += 1;
        assert!(short < 10_000);
    }
    assert!(short > b.faces().len() as u64, "{short}");
}
