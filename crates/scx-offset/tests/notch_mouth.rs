// Written for solidcorex. Apache-2.0.
//! The slanted end of a notch moved out past the notch's open mouth (row PF11267).
//!
//! A block with x -20 to 0, y -3 to 0 and z 0 to 17 has a step 0.5 deep and 0.3 high along its lower
//! edge at x = 0, open at y = -3. The step ends on the plane `y = s x + t z + g`, which the block's side
//! y = 0 may cut. Moved out through the mouth, the end stands over it with the step's own section, or
//! the move is refused: no fin stands out along the block's side.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, PastEnd, direct, offset_faces, offset_faces_with};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn between(a: [f64; 3], b: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let f = Frame::new(Point3::new(a[0], a[1], a[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [b[0] - a[0], b[1] - a[1], b[2] - a[2]].map(mm);
    scx_make::block(&f, size, cx).unwrap().body
}

/// The section of the tool in (x, z): of the step, and of a chamfer with the same two edges in place of it.
const STEP: [(f64, f64); 4] = [(-0.5, -1.0), (1.0, -1.0), (1.0, 0.3), (-0.5, 0.3)];
const CHAMFER: [(f64, f64); 3] = [(-13.0 / 6.0, -1.0), (1.0, -1.0), (1.0, 0.9)];

/// The block, or the tray it is taken out of, with the end of its notch on `y = s x + t z + g`, and that end.
fn block(ring: &[(f64, f64)], [s, t, g]: [f64; 3], tray: bool) -> (Brep, FaceId) {
    with_cx(Proofs::Prove, |cx| {
        let of = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| boolean(a, b, op, cx).unwrap().body;
        let at = |x: f64, z: f64| Point3::new(x, s * x + t * z + g, z);
        let n = ring.len();
        let mut corners: Vec<Point3> = ring.iter().map(|&(x, z)| Point3::new(x, -8.0, z)).collect();
        corners.extend(ring.iter().map(|&(x, z)| at(x, z)));
        let mut rings = vec![(0..n).collect::<Vec<_>>(), (n..2 * n).rev().collect()];
        rings.extend((0..n).map(|i| vec![(i + 1) % n, i, n + i, n + (i + 1) % n]));
        let step = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        let whole = between([-20.0, -3.0, 0.0], [0.0, 0.0, 17.0], cx);
        let mut body = of(&whole, &step, BooleanOp::Subtract, cx);
        if tray {
            let round = between([-23.0, -6.0, -4.0], [7.0, 6.0, 17.0], cx);
            body = of(&round, &body, BooleanOp::Subtract, cx);
        }
        let out = Vec3::new(s, -1.0, t) * if tray { -1.0 } else { 1.0 };
        let n = out * (1.0 / out.length());
        let mut ends = body.faces().filter(|f| {
            f.outward_flat().is_some_and(|(o, m)| {
                (m - n).length() < 1e-9 && (o - at(0.0, 0.0)).dot(n).abs() < 1e-9
            })
        });
        let end = ends.next().unwrap().id();
        assert!(ends.next().is_none());
        drop(ends);
        (body, end)
    })
}

fn clean_volume(body: &Brep, what: &str) -> f64 {
    let check = with_cx(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    let clean = check.is_clean() && check.class == Class::Solid;
    assert!(clean, "{what}: {check:?}");
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-11).unwrap();
    volume(body, to, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// Each end moved out by each distance, on the block and on the tray, in both modes.
fn each(
    ends: &[[f64; 3]],
    by: &[f64],
    mut told: impl FnMut(&str, [f64; 3], f64, f64, Option<f64>),
) {
    for &on in ends {
        for tray in [false, true] {
            let (body, end) = block(&STEP, on, tray);
            let side = if tray { -1.0 } else { 1.0 };
            for &d in by {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{on:?} out {d}, tray {tray}, {proofs:?}");
                    let asks = [(end, mm(d * side))];
                    match with_cx(proofs, |cx| offset_faces(&body, &asks, Join::Extend, cx)) {
                        Ok(made) => {
                            let has = clean_volume(&made.body, &what) - clean_volume(&body, &what);
                            told(&what, on, d, side, Some(has));
                        }
                        Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                            MoveRefusal::PassesEnd { faces },
                        )))) => {
                            assert_eq!(faces.first(), Some(&end), "{what}");
                            told(&what, on, d, side, None);
                        }
                        // To stop where the face beside it ends is not built there either.
                        Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                            MoveRefusal::PastFold {
                                face,
                                way: PastEnd::Stop,
                                ..
                            },
                        )))) => {
                            assert_eq!(face, end, "{what}");
                            told(&what, on, d, side, None);
                        }
                        Err(e) => panic!("{what}: {e:?}"),
                    }
                }
            }
        }
    }
}

/// The block's side cuts these ends. Out past the mouth they left a fin along the side x = 0, of 4 to
/// 1,500 mm3 beside a step of 0.45.
#[test]
fn an_end_the_side_cuts_leaves_no_fin_past_the_mouth() {
    let ends = [
        [0.05, 0.1, 0.0],
        [0.05, 0.1, 0.01],
        [0.3, 0.1, 0.0],
        [0.3, 0.1, 0.06],
    ];
    each(&ends, &[3.2, 3.5], |what, _, _, _, gain| {
        assert_eq!(gain, None, "{what}");
    });
}

/// Neither the side y = 0 nor the front y = -3 cuts these ends, so each has the step's whole section, 0.5 by
/// 0.3, and all of it goes along y by the way of the plane: through the mouth, and out over it. (An end that one
/// of them cuts has less than the section, and gains less.)
#[test]
fn an_end_across_the_whole_step_stands_out_over_the_mouth() {
    let ends = [[0.05, -0.1, -0.015], [0.3, 0.1, -0.09]];
    each(
        &ends,
        &[1.0, 2.75, 2.95, 3.5],
        |what, [s, t, g], d, side, gain| {
            for (x, z) in [(-0.5, 0.0), (0.0, 0.0), (-0.5, 0.3), (0.0, 0.3)] {
                assert!((-2.9..-1e-3).contains(&(s * x + t * z + g)), "{what}");
            }
            let along = d * (1.0 + s * s + t * t).sqrt();
            let gain = gain.unwrap_or_else(|| panic!("{what}: refused"));
            assert!((gain - side * 0.15 * along).abs() < 1e-7, "{what}: {gain}");
        },
    );
}

/// The tray's rib of a chamfer, its end moved in past the mouth: a lip at one corner, and at the other the whole
/// end is past the face behind it. That is a second stop too.
#[test]
fn an_end_wholly_past_the_other_face_is_past_a_second_stop() {
    for on in [[0.05, 0.1, 0.0], [0.05, 0.0, 0.01]] {
        let (body, end) = block(&CHAMFER, on, true);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let asks = [(end, mm(-3.99))];
            let made = with_cx(proofs, |cx| offset_faces(&body, &asks, Join::Extend, cx));
            let refused = matches!(&made, Err(OffsetError::Local(LocalError::Refused(
                LocalRefusal::Move(MoveRefusal::PassesEnd { faces })))) if faces.first() == Some(&end));
            assert!(
                refused,
                "{on:?}, {proofs:?}: {:?}",
                made.map(|d| d.report.warnings)
            );
        }
    }
}

/// The bottom `z = 5.4 - x / 5 - 3 y / 5` of a groove 16 wide through a plate 20 thick, raised by 25. It is past
/// the flat beside it at x = -8 with nothing left of the wall there, which alone would be a second stop. The wall
/// at x = 8 has some left, and over the same flats' level and the side y = 20 the end runs on along it. Those
/// lips are said and the move stands: the groove's strip up to the plane, over the plate and out past y = 20,
/// down to the plane of the plate's bottom. Where it stopped past the flat at x = -8 is said as well.
#[test]
fn a_lip_with_some_of_its_wall_left_keeps_an_end_past_a_second_stop() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        with_cx(proofs, |cx| {
            let at = |x: f64, y: f64| Point3::new(x, y, 5.4 - 0.2 * x - 0.6 * y);
            let ring = [(-8.0, -30.0), (8.0, -30.0), (8.0, 30.0), (-8.0, 30.0)];
            let mut corners = ring.map(|(x, y)| at(x, y)).to_vec();
            corners.extend(ring.map(|(x, y)| Point3::new(x, y, 60.0)));
            let mut rings = vec![vec![3, 2, 1, 0], vec![4, 5, 6, 7]];
            rings.extend((0..4).map(|i| vec![i, (i + 1) % 4, 4 + (i + 1) % 4, 4 + i]));
            let tool = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
            let plate = between([-20.0, -20.0, 0.0], [20.0, 20.0, 20.0], cx);
            let body = boolean(&plate, &tool, BooleanOp::Subtract, cx)
                .unwrap()
                .body;
            let facing = |n: Vec3, at: Point3| {
                let n = n * (1.0 / n.length());
                let on = |f: &scx_brep::Face<'_>| {
                    f.outward_flat().is_some_and(|(o, m)| {
                        (m - n).length() < 1e-9 && (o - at).dot(n).abs() < 1e-9
                    })
                };
                body.faces()
                    .filter(on)
                    .map(scx_brep::Face::id)
                    .collect::<Vec<_>>()
            };
            let end = facing(Vec3::new(0.2, 0.6, 1.0), at(0.0, 0.0))[0];
            let up = Motion::Translate(Vec3::Z * 25.0);
            let made = direct::move_faces(&body, &[end], up, cx).unwrap();
            let said: Vec<FaceId> = made
                .report
                .warnings
                .iter()
                .filter_map(|w| match w.kind {
                    WarningKind::EndRunsOn { beside } => Some(beside),
                    WarningKind::StoppedAtEnd { past, .. } => Some(past),
                    _ => None,
                })
                .collect();
            let flats = facing(Vec3::Z, Point3::new(0.0, 0.0, 20.0));
            let side = facing(Vec3::Y, Point3::new(0.0, 20.0, 0.0));
            let over = |of: &[FaceId]| said.iter().filter(|f| of.contains(f)).count();
            assert_eq!(
                (said.len(), over(&flats), over(&side)),
                (3, 2, 1),
                "{said:?}"
            );
            // The strip is 40 long and 30.4 high in the middle; past y = 20 it is 18.4 - x / 5 high at the side.
            let past = (16.0 * 18.4 * 18.4 + 0.04 * 1024.0 / 3.0) / 1.2;
            let want = 24.0 * 40.0 * 20.0 + 16.0 * 40.0 * 30.4 + past;
            let has = clean_volume(&made.body, "groove");
            assert!((has - want).abs() < 1e-6, "{has} {want}");
        });
    }
}

/// The fin is refused on the operation's own budget: a post of 600 sides, moved in with it and asked for before
/// or after it, takes the whole grant of the warning, and the answer is the same.
#[test]
fn a_costly_pick_does_not_hide_a_fin() {
    let (block, _) = block(&STEP, [0.05, 0.1, 0.0], false);
    let body = with_cx(Proofs::Prove, |cx| {
        let ring = |z: f64| {
            (0..600).map(move |i| {
                let a = core::f64::consts::TAU * f64::from(i) / 600.0;
                let (sin, cos) = scx_num::fmath::sin_cos(a);
                Point3::new(-10.0 + cos, -1.5 + sin, z)
            })
        };
        let corners: Vec<Point3> = ring(17.0).chain(ring(20.0)).collect();
        let mut rings = vec![(0..600).rev().collect(), (600..1200).collect::<Vec<_>>()];
        rings.extend((0..600).map(|i| vec![i, (i + 1) % 600, 600 + (i + 1) % 600, 600 + i]));
        let post = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        boolean(&block, &post, BooleanOp::Union, cx).unwrap().body
    });
    let find = |on: &dyn Fn(Point3, Vec3) -> bool| {
        let is = |f: &scx_brep::Face<'_>| f.outward_flat().is_some_and(|(o, m)| on(o, m));
        body.faces().find(is).unwrap().id()
    };
    let end = find(&|_, m| m.x > 0.04 && m.x < 0.06 && m.y < -0.9 && m.z > 0.05);
    let post = find(&|o, m| m.z > 0.9 && (o.z - 20.0).abs() < 1e-9);
    let (fin, top) = ((end, mm(3.5)), (post, mm(-1.0)));
    for asks in [[fin, top], [top, fin]] {
        let made = with_cx(Proofs::Prove, |cx| {
            offset_faces(&body, &asks, Join::Extend, cx).map(|d| d.report.warnings)
        });
        let refused = matches!(&made, Err(OffsetError::Local(LocalError::Refused(
            LocalRefusal::Move(MoveRefusal::PassesEnd { faces })))) if faces.first() == Some(&end));
        assert!(refused, "{made:?}");
    }
}

/// The step with its inner corner cut off from (-0.5, 0.1) to (-0.3, 0.3).
const CUT: [(f64, f64); 5] = [
    (-0.5, -1.0),
    (1.0, -1.0),
    (1.0, 0.3),
    (-0.3, 0.3),
    (-0.5, 0.1),
];

/// The face of `body` nearest to `p` that looks along `n`, one way or the other.
fn looking(body: &Brep, n: Vec3, p: [f64; 3]) -> FaceId {
    let p = Point3::new(p[0], p[1], p[2]);
    let on = |f: &scx_brep::Face<'_>| {
        f.outward_flat()
            .is_some_and(|(o, m)| m.cross(n).length() < 1e-9 && (o - p).dot(n).abs() < 1e-9)
    };
    body.faces().find(on).unwrap().id()
}

/// The end `y = -0.3 x - 0.09` of the step goes on past the front y = -3 beyond the step's wall x = -0.5, to the
/// line where its plane meets the front. That is one lip over one face: built, with the volume of its planes, and
/// said. Out by 8.87 that line is past the far side x = -20: refused, with the front and that side named.
///
/// So it is with the front in two pieces along x = -1, which lie on one plane and are one face, on the block and in
/// the tray, by itself and picked with the top in either order, in both modes.
#[test]
fn an_end_past_one_face_is_said_and_past_two_is_refused() {
    let on = [-0.3, 0.0, -0.09];
    for tray in [false, true] {
        let (one, _) = block(&STEP, on, tray);
        let front = looking(&one, Vec3::Y, [0.0, -3.0, 0.0]);
        let cut: scx_surface::Surface = scx_surface::Plane::new(
            Frame::new(Point3::new(-1.0, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap(),
        )
        .into();
        let two = with_cx(Proofs::Prove, |cx| {
            scx_boolean::split_faces(&one, &[front], &[scx_boolean::Tool::Surface(&cut)], cx)
                .unwrap()
                .body
        });
        assert_eq!(two.faces().len(), one.faces().len() + 1);
        let whole = one.faces().len();
        for body in [one, two] {
            let end = looking(
                &body,
                Vec3::new(-0.3, -1.0, 0.0) * (1.0 / 1.09_f64.sqrt()),
                [0.0, -0.09, 0.0],
            );
            let top = looking(&body, Vec3::Z, [0.0, 0.0, 17.0]);
            let side = looking(&body, Vec3::X, [-20.0, 0.0, 0.0]);
            let fronts: Vec<FaceId> = body
                .faces()
                .filter(|f| {
                    f.outward_flat()
                        .is_some_and(|(o, m)| m.y.abs() > 0.9 && (o.y + 3.0).abs() < 1e-9)
                })
                .map(scx_brep::Face::id)
                .collect();
            let sign = if tray { -1.0 } else { 1.0 };
            for d in [2.97, 3.87, 8.87] {
                let far = (top, mm(0.25));
                let own = (end, mm(sign * d));
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for asks in [vec![own], vec![own, far], vec![far, own]] {
                        let what = format!("out {d}, tray {tray}, {proofs:?}, {asks:?}");
                        let made =
                            with_cx(proofs, |cx| offset_faces(&body, &asks, Join::Extend, cx));
                        if d > 8.0 {
                            // To stop at the front's end is not built round two faces either.
                            let stopped = matches!(
                                made,
                                Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                                    MoveRefusal::PastFold { face, way: PastEnd::Stop, .. },
                                )))) if face == end
                            );
                            assert!(stopped, "{what}");
                            let before = PastEnd::AsBefore;
                            let made = with_cx(proofs, |cx| {
                                offset_faces_with(&body, &asks, Join::Extend, before, cx)
                            });
                            let Err(OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                                MoveRefusal::PassesEnd { faces },
                            )))) = made
                            else {
                                panic!("{what}: {:?}", made.map(|d| d.report.warnings));
                            };
                            assert_eq!(faces.len(), 3, "{what}");
                            assert!(fronts.contains(&faces[1]), "{what}: {faces:?}");
                            assert_eq!((faces[0], faces[2]), (end, side), "{what}");
                            continue;
                        }
                        let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                        let said: Vec<_> = made
                            .report
                            .warnings
                            .iter()
                            .filter_map(|w| match w.kind {
                                WarningKind::EndRunsOn { beside } => Some((w.entity, beside)),
                                WarningKind::StoppedAtEnd { past, .. } => Some((w.entity, past)),
                                WarningKind::EndRunsOnUnread => panic!("{what}: unread"),
                                _ => None,
                            })
                            .collect();
                        // Where the front is in two pieces, `StoppedAtEnd` may name the one and `EndRunsOn` the other.
                        let most = if body.faces().len() == 1 + whole {
                            2
                        } else {
                            1
                        };
                        assert!((1..=most).contains(&said.len()), "{what}: {said:?}");
                        let ours = |&(f, beside): &(scx_brep::Entity, FaceId)| {
                            f == scx_brep::Entity::Face(end) && fronts.contains(&beside)
                        };
                        assert!(said.iter().all(ours), "{what}: {said:?}");
                        if asks.len() > 1 {
                            continue;
                        }
                        let far = d * 1.09_f64.sqrt();
                        // Over x -0.5 to 0 the way of the end, less where the side y = 0 stood before it; and the lip.
                        let high = far + 0.09 - 0.15 - 3.0;
                        let area = 0.5 * far - 0.2 * 0.06 / 2.0 + high * high / 0.6;
                        let has = clean_volume(&made.body, &what) - clean_volume(&body, &what);
                        assert!((has * sign - 0.3 * area).abs() < 1e-7, "{what}: {has}");
                    }
                }
            }
        }
    }
}

/// Ends that the side y = 0 cuts short of the step's wall or of the side x = 0. Moved out through the mouth in
/// one step they leave a fin round the block's edges, of up to 24,700 mm3. Refused in both modes, on the block and
/// in the tray; the direct move makes no such body either.
#[test]
fn an_end_does_not_go_round_two_faces() {
    type Case = (&'static [(f64, f64)], [f64; 3], &'static [f64]);
    let ends: [Case; 4] = [
        (&STEP, [0.3, 0.0, 0.06], &[8.86]),
        (&STEP, [0.05, 0.1, 0.01], &[4.98, 8.98]),
        (&STEP, [-0.3, -0.1, 0.0], &[8.86]),
        (&CUT, [-0.3, 0.0, -0.09], &[9.0]),
    ];
    for (ring, on, by) in ends {
        for tray in [false, true] {
            let (body, end) = block(ring, on, tray);
            for &d in by {
                let way = mm(if tray { -d } else { d });
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{on:?} out {d}, tray {tray}, {proofs:?}");
                    let asks = [(end, way)];
                    let made = with_cx(proofs, |cx| offset_faces(&body, &asks, Join::Extend, cx));
                    assert!(made.is_err(), "{what}");
                    let motion = Motion::Offset(way);
                    let made = with_cx(proofs, |cx| direct::move_faces(&body, &[end], motion, cx));
                    assert!(made.is_err(), "{what}, moved");
                }
            }
        }
    }
}
