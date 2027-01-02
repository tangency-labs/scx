// Written for solidcorex. Apache-2.0.
//! Sides of a prism moved past what stands beside them (rows PF11338 and PF11339, D188). Each side answers for
//! what it lies over itself: past one face it is said, past a second one the move is refused, and what another moved
//! side covered is not held against it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal, PastEnd};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, direct, offset_faces, offset_faces_with};

const HIGH: f64 = 11.0;

/// A stair: its upper tread falls off by a slant before the next riser.
const STAIR: [[f64; 2]; 9] = [
    [0., 0.],
    [20., 0.],
    [20., 5.],
    [15., 5.],
    [15., 8.],
    [13., 9.],
    [10., 9.],
    [10., 13.],
    [0., 13.],
];

/// A slot with a chamfer at one foot, between two arms.
const SLOT: [[f64; 2]; 9] = [
    [0., 0.],
    [24., 0.],
    [24., 12.],
    [17.5, 12.],
    [15.5, 7.],
    [14.5, 6.],
    [8., 5.5],
    [6.5, 12.],
    [0., 12.],
];

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The prism over `ring`, and its sides: the side `i` goes from the corner `i` to the next one.
fn prism(ring: &[[f64; 2]]) -> (Brep, Vec<FaceId>) {
    let n = ring.len();
    let level = |z: f64| ring.iter().map(move |p| Point3::new(p[0], p[1], z));
    let corners: Vec<Point3> = level(0.).chain(level(HIGH)).collect();
    let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
    rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
    let make = |cx: &mut Cx<'_>| scx_make::polyhedron(&corners, &rings, cx).unwrap();
    let mut made = with_cx(Proofs::Prove, make);
    // In the order of the rings: two sides may lie on one plane.
    (made.body, made.faces.faces.split_off(2))
}

fn area(ring: &[[f64; 2]]) -> f64 {
    let next = ring.iter().cycle().skip(1);
    let twice: f64 = ring
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum();
    0.5 * twice
}

/// Two arms and a slot between them. The slot's left side, 6, and the top of its arm, 7, lean a little from square.
const ARMS: [[f64; 2]; 9] = [
    [0., 0.],
    [24., 0.],
    [24., 12.],
    [18.434260995594112, 12.],
    [15.702722075311147, 5.195492069797588],
    [13.730180240696887, 2.6878990198515997],
    [8., 2.4878990198515996],
    [8.480604770792167, 12.],
    [0., 12.],
];
const ARMS_BY: f64 = 10.049852976954929;

/// How the prism stands: turned or not, and how many times its size.
#[derive(Debug, Clone, Copy)]
struct Pose {
    turned: Option<([f64; 3], f64)>,
    size: f64,
}

const AS_DRAWN: Pose = Pose {
    turned: None,
    size: 1.,
};

fn placed(body: &Brep, pose: Pose) -> Brep {
    let mut by = Affine::uniform_scaling(Point3::ORIGIN, pose.size).unwrap();
    if let Some(([x, y, z], turn)) = pose.turned {
        let about = Point3::new(0.3, -2., 5.);
        by = by * Affine::rotation(about, Vec3::new(x, y, z), turn).unwrap();
    }
    let doc = Document::default();
    let mut draft = body.edit();
    draft.transform(&by, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The body made, and each side said to run on past another.
type Moved = Result<(Brep, Vec<(FaceId, FaceId)>), LocalError>;

/// Holds `made` to be a sound prism over `ring`.
fn has(what: &str, made: &Brep, ring: &[[f64; 2]]) {
    let check = with_cx(Proofs::Prove, |cx| {
        scx_check::check(made, cx, Scope::Full).unwrap()
    });
    let solid = check.is_clean() && check.class == Class::Solid;
    assert!(solid, "{what}: {check:?}");
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let to = RelAccuracy::new(1e-11).unwrap();
    let has = volume(made, to, &mut scratch, &mut budget, &Stop::new()).unwrap();
    let off = has.value - HIGH * area(ring);
    assert!(off.abs() < 1e-7, "{what}: {}", has.value);
    assert_eq!(made.faces().len(), ring.len() + 2, "{what}");
}

/// The sides `picks` moved out by `by`, by both operations, in either order, in both modes, with flat
/// faces and with their NURBS images, in `pose`.
fn posed(
    ring: &[[f64; 2]],
    picks: &[usize],
    by: f64,
    pose: Pose,
    each: impl Fn(&str, &[FaceId], Moved),
) {
    posed_past(ring, picks, by, (pose, PastEnd::default()), each);
}

fn posed_past(
    ring: &[[f64; 2]],
    picks: &[usize],
    by: f64,
    (pose, past): (Pose, PastEnd),
    each: impl Fn(&str, &[FaceId], Moved),
) {
    let (flat, sides) = prism(ring);
    let flat = placed(&flat, pose);
    let nets = scx_bodyq::nurbs_twin(&flat, &[]).unwrap().body;
    let by = Length::from_mm(by * pose.size);
    for (proofs, net) in [
        (Proofs::Prove, false),
        (Proofs::Sample, false),
        (Proofs::Prove, true),
        (Proofs::Sample, true),
    ] {
        let body = if net { &nets } else { &flat };
        for back in [false, true] {
            let mut ids: Vec<FaceId> = picks.iter().map(|&i| sides[i]).collect();
            if back {
                ids.reverse();
            }
            for direct in [false, true] {
                let made = with_cx(proofs, |cx| {
                    if direct {
                        direct::move_faces_with(body, &ids, Motion::Offset(by), past, cx)
                            .map(|d| (d.body, d.report.warnings))
                    } else {
                        let asks: Vec<_> = ids.iter().map(|&i| (i, by)).collect();
                        offset_faces_with(body, &asks, Join::Extend, past, cx)
                            .map(|d| (d.body, d.report.warnings))
                    }
                });
                let what = format!(
                    "{pose:?}, {picks:?} by {by:?}, {proofs:?}, nets {net}, back {back}, direct {direct}"
                );
                let made = match made {
                    Ok((made, warnings)) => {
                        let mut said = Vec::new();
                        for w in &warnings {
                            match (w.entity, w.kind) {
                                (Entity::Face(f), WarningKind::EndRunsOn { beside }) => {
                                    said.push((f, beside));
                                }
                                (_, WarningKind::EndRunsOnUnread) => panic!("{what}: unread"),
                                _ => {}
                            }
                        }
                        Ok((made, said))
                    }
                    Err(OffsetError::Local(e)) => Err(e),
                    Err(e) => panic!("{what}: {e:?}"),
                };
                each(&what, &sides, made);
            }
        }
    }
}

fn builds(ring: &[[f64; 2]], picks: &[usize], by: f64, want: &[[f64; 2]], past: &[(usize, usize)]) {
    builds_posed(ring, picks, by, AS_DRAWN, want, past);
}

fn builds_posed(
    ring: &[[f64; 2]],
    picks: &[usize],
    by: f64,
    pose: Pose,
    want: &[[f64; 2]],
    past: &[(usize, usize)],
) {
    builds_past(ring, picks, by, (pose, PastEnd::default()), want, past);
}

fn builds_past(
    ring: &[[f64; 2]],
    picks: &[usize],
    by: f64,
    how: (Pose, PastEnd),
    want: &[[f64; 2]],
    past: &[(usize, usize)],
) {
    let pose = how.0;
    posed_past(ring, picks, by, how, |what, sides, made| {
        let (made, mut said) = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let check = with_cx(Proofs::Prove, |cx| {
            scx_check::check(&made, cx, Scope::Full).unwrap()
        });
        assert!(
            check.is_clean() && check.class == Class::Solid,
            "{what}: {check:?}"
        );
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let to = RelAccuracy::new(1e-11).unwrap();
        let cube = pose.size * pose.size * pose.size;
        let has = volume(&made, to, &mut scratch, &mut budget, &Stop::new()).unwrap();
        assert!(
            (has.value / cube - HIGH * area(want)).abs() < 1e-7,
            "{what}: {}",
            has.value
        );
        assert_eq!(made.faces().len(), want.len() + 2, "{what}");
        let mut past: Vec<_> = past.iter().map(|&(a, b)| (sides[a], sides[b])).collect();
        past.sort_unstable();
        said.sort_unstable();
        assert_eq!(said, past, "{what}");
    });
}

/// Both risers out by 5.9. The lower one comes to stand 0.9 past the side x = 20, level with its tread, and
/// the upper one runs down the slant, past the corner where the lower riser stood. Neither has gone past two faces. The
/// upper one is said to run on past the slant. So for a feature saved before a move stopped at the end; a new one ends
/// level with the upper tread, over the slant.
#[test]
fn two_risers_each_past_one_face_are_built() {
    let want = [
        [0., 0.],
        [20., 0.],
        [20., 5.],
        [20.9, 5.],
        [20.9, 5.05],
        [15.9, 7.55],
        [15.9, 13.],
        [0., 13.],
    ];
    let before = (AS_DRAWN, PastEnd::AsBefore);
    builds_past(&STAIR, &[3, 6], 5.9, before, &want, &[(6, 4)]);
    let stopped = [
        [0., 0.],
        [20., 0.],
        [20., 5.],
        [20.9, 5.],
        [20.9, 5.05],
        [13., 9.],
        [15.9, 9.],
        [15.9, 13.],
        [0., 13.],
    ];
    posed(&STAIR, &[3, 6], 5.9, AS_DRAWN, |what, _, made| {
        has(what, &made.unwrap().0, &stopped);
    });
}

/// The lower tread up by 6 and the upper riser out by 6 meet in a plain step. The riser, the slant and the tread
/// between them are used up by the two together, and neither lies over them.
#[test]
fn a_tread_and_a_riser_that_meet_are_built() {
    let want = [
        [0., 0.],
        [20., 0.],
        [20., 11.],
        [16., 11.],
        [16., 13.],
        [0., 13.],
    ];
    builds(&STAIR, &[2, 6], 6., &want, &[]);
}

/// The top of an arm pushed down by 9, below the floor of the slot beside it, by itself and with the arm's outer side. It goes
/// past the chamfer at the slot's foot and past the floor: refused, with the two named (D188), for a feature saved before a
/// move stopped at the end. A new one ends on the plane of the slot's wall. With the side beside it in the same move that is not
/// built: refused by name.
#[test]
fn an_arm_pushed_below_the_floor_beside_it_ends_on_the_walls_plane() {
    for picks in [&[2][..], &[2, 1]] {
        let mut want = vec![[13.9, 3.], [15.5, 7.], [14.5, 6.], [8., 5.5], [6.5, 12.]];
        want.extend([[0., 12.], [0., 0.]]);
        want.extend([[24., 0.], [24., 3.]]);
        posed(&SLOT, picks, -9., AS_DRAWN, |what, sides, made| {
            if picks.len() > 1 {
                let e = made.map(|_| ()).unwrap_err();
                let named = matches!(e, LocalError::Refused(LocalRefusal::Move(MoveRefusal::PastFold { face, .. }))
                    if face == sides[2]);
                assert!(named, "{what}: {e:?}");
                return;
            }
            has(what, &made.unwrap().0, &want);
        });
        let before = (AS_DRAWN, PastEnd::AsBefore);
        posed_past(&SLOT, picks, -9., before, |what, sides, made| {
            let Err(LocalError::Refused(LocalRefusal::Move(MoveRefusal::PassesEnd { faces }))) =
                made
            else {
                panic!("{what}: {:?}", made.map(|m| m.1));
            };
            assert_eq!(faces, [sides[2], sides[4], sides[5]], "{what}");
        });
    }
}

/// The poses that a warning must not hang on: turns alone, then sizes alone. In each of them the modes, the nets, the
/// order and both operations are gone through.
fn poses() -> Vec<Pose> {
    let turns = [
        ([1., 2., 3.], 0.7),
        ([0., 0., 1.], 1.1),
        ([-2., 1., 0.5], 2.3),
        ([3., -1., 1.], -0.4),
    ];
    let turned = |t| Pose {
        turned: Some(t),
        size: 1.,
    };
    let sized = |size| Pose { turned: None, size };
    let sizes = [0.1, 50.].map(sized);
    let turns = turns.map(turned);
    [AS_DRAWN].into_iter().chain(turns).chain(sizes).collect()
}

/// The slot's left side out by 10.05 with the top of its arm. The corner where the other arm starts lies on the plane that
/// this top started from, far beside it, so the top has not passed it: the side answers, and is said to run on
/// past the other arm, however the body is turned.
#[test]
fn a_corner_level_with_another_face_moved_is_not_passed_by_it() {
    let want = [
        [0., 0.],
        [24., 0.],
        [24., 12.],
        [18.543277394483795, 12.],
        [19.051052416696507, 22.04985297695493],
        [0., 22.04985297695493],
    ];
    for pose in poses() {
        builds_posed(&ARMS, &[6, 7], ARMS_BY, pose, &want, &[(6, 2)]);
    }
}

/// Another such slot, whose side goes further: out by 15.4 it comes past the other arm by 5.5.
#[test]
fn a_side_far_past_the_other_arm_is_said_in_each_pose() {
    let ring = [
        [0., 0.],
        [24., 0.],
        [24., 12.],
        [18.398423097894394, 12.],
        [17.332058823764847, 5.279652697594189],
        [14.18248513755778, 2.8856225692944384],
        [8., 2.685622569294438],
        [8.430526542322998, 12.],
        [0., 12.],
    ];
    let want = [
        [0., 0.],
        [24., 0.],
        [24., 12.],
        [23.863628526392112, 12.],
        [24.576212246965227, 27.416642348185036],
        [0., 27.416642348185036],
    ];
    for pose in poses() {
        builds_posed(&ring, &[6, 7], 15.416642348185036, pose, &want, &[(6, 2)]);
    }
}

/// A side pushed in to the far edge of the next one, which it uses up, with one end of the prism pushed in too. The
/// edge further along the outline loses the stretch that the prism's end passed, and no more: nothing is said of the side.
#[test]
fn what_the_end_of_the_prism_took_is_not_said_of_a_side() {
    let ring = [
        [0.0, 0.0],
        [26.0, 0.0],
        [25.714613506801815, 3.0070572967897906],
        [21.919121191670104, 3.5742550901556784],
        [21.278835532148364, 5.026375312200946],
        [17.68313497274348, 5.166400116138512],
        [17.541480223617217, 7.0081592167643745],
        [13.51768277968055, 6.573230477856139],
        [13.880411854320265, 10.673595346622076],
        [0.0, 10.505705226518458],
    ];
    let by = Length::from_mm(-2.931852194267832);
    let (body, sides) = prism(&ring);
    let caps: Vec<FaceId> = body
        .faces()
        .filter(|f| f.outward_flat().is_some_and(|(_, n)| n.z.abs() > 0.9))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(caps.len(), 2);
    for cap in caps {
        for asks in [[(sides[2], by), (cap, by)], [(cap, by), (sides[2], by)]] {
            let made = with_cx(Proofs::Prove, |cx| {
                offset_faces(&body, &asks, Join::Extend, cx).unwrap()
            });
            let mut kinds = made.report.warnings.iter().map(|w| w.kind);
            let runs_on = |k| {
                matches!(
                    k,
                    WarningKind::EndRunsOn { .. } | WarningKind::EndRunsOnUnread
                )
            };
            assert!(!kinds.any(runs_on), "{:?}", made.report.warnings);
        }
    }
}

/// The control: a tread and a riser that meet, in each of the poses, with nothing said.
#[test]
fn a_tread_and_a_riser_that_meet_say_nothing_in_any_pose() {
    let want = [
        [0., 0.],
        [20., 0.],
        [20., 11.],
        [16., 11.],
        [16., 13.],
        [0., 13.],
    ];
    for pose in poses() {
        builds_posed(&STAIR, &[2, 6], 6., pose, &want, &[]);
    }
}

/// The two arms, with a step in the far corner whose floor is at z = 2, and the other arm's top in two flat pieces that
/// meet at z = 5.5. The floor goes up to 5: it passes the level of the middle of the lower piece's corner and not that
/// of the upper one's. The side of the slot came round the upper piece itself, so that piece is said, whichever of the
/// two has the smaller id.
#[test]
fn a_lip_over_one_piece_of_a_split_face_is_said() {
    let n = ARMS.len();
    let at = |i: usize, z: f64| Point3::new(ARMS[i][0], ARMS[i][1], z);
    let mut corners: Vec<Point3> = (0..n).map(|i| at(i, 0.)).collect();
    corners.extend((1..n).map(|i| at(i, HIGH)));
    let top = |i: usize| n + i - 1;
    // The step: its rim at the top, its floor, and the split of the arm's top.
    let step = 2 * n - 1;
    corners.extend([[4., 0.], [4., 4.], [0., 4.]].map(|[x, y]| Point3::new(x, y, HIGH)));
    corners.extend([[0., 0.], [4., 0.], [4., 4.], [0., 4.]].map(|[x, y]| Point3::new(x, y, 2.)));
    corners.extend([at(2, 5.5), at(3, 5.5)]);
    let [x0, y0, y1, f, f0, f1, f2, s2, s3] = std::array::from_fn(|k| step + k);
    for swapped in [false, true] {
        let mut lid = vec![x0];
        lid.extend((1..n).map(top));
        lid.extend([y1, y0]);
        let (low, high) = (vec![2, 3, s3, s2], vec![s2, s3, top(3), top(2)]);
        let mut rings = vec![
            vec![6, 7, top(7), top(6)],
            vec![7, 8, top(8), top(7)],
            vec![f, f0, f1, f2],
        ];
        rings.extend(if swapped { [high, low] } else { [low, high] });
        rings.extend([
            (0..n).rev().collect(),
            lid,
            vec![f1, f0, x0, y0],
            vec![f2, f1, y0, y1],
            vec![0, 1, top(1), x0, f0, f],
            vec![1, 2, s2, top(2), top(1)],
            vec![3, 4, top(4), top(3), s3],
            vec![4, 5, top(5), top(4)],
            vec![5, 6, top(6), top(5)],
            vec![8, 0, f, f2, y1, top(8)],
        ]);
        let make = |cx: &mut Cx<'_>| scx_make::polyhedron(&corners, &rings, cx).unwrap();
        let made = with_cx(Proofs::Prove, make);
        let (body, ids) = (made.body, made.faces.faces);
        let (low, high) = if swapped {
            (ids[4], ids[3])
        } else {
            (ids[3], ids[4])
        };
        assert_eq!(swapped, high < low);
        let mm = Length::from_mm;
        let mut asks = vec![
            (ids[0], mm(ARMS_BY)),
            (ids[1], mm(ARMS_BY)),
            (ids[2], mm(3.)),
        ];
        for _ in 0..2 {
            asks.reverse();
            let made = with_cx(Proofs::Prove, |cx| {
                offset_faces(&body, &asks, Join::Extend, cx).unwrap()
            });
            let warnings = made.report.warnings.iter();
            let said: Vec<_> = warnings
                .filter_map(|w| match w.kind {
                    WarningKind::EndRunsOn { beside } => Some((w.entity, beside)),
                    WarningKind::EndRunsOnUnread => panic!("unread"),
                    _ => None,
                })
                .collect();
            assert_eq!(said, [(Entity::Face(ids[0]), high)], "swapped {swapped}");
        }
    }
}

/// The lower tread of a step raised by 6, past the upper one with nothing left of the riser, takes in a post of 200 sides
/// that stands on it. It ends in a plain step down to the upper tread, and nothing is said: the edges round the top of the
/// post are covered, but they stood over the tread's own hole.
#[test]
fn a_post_taken_in_is_not_gone_round() {
    let (n, mm) = (200_usize, Length::from_mm);
    let block = |size: [f64; 3], cx: &mut Cx<'_>| {
        let at = scx_num::frame::Frame::WORLD;
        scx_make::block(&at, size.map(mm), cx).unwrap().body
    };
    let body = with_cx(Proofs::Prove, |cx| {
        let ring = |z: f64| {
            (0..n).map(move |i| {
                let turn = std::f64::consts::TAU * i as f64 / n as f64;
                let (sin, cos) = scx_num::fmath::sin_cos(turn);
                Point3::new(15. + 3. * cos, 10. + 3. * sin, z)
            })
        };
        let corners: Vec<Point3> = ring(5.).chain(ring(7.)).collect();
        let mut rings = vec![(0..n).rev().collect::<Vec<_>>(), (n..2 * n).collect()];
        rings.extend((0..n).map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i]));
        let post = scx_make::polyhedron(&corners, &rings, cx).unwrap().body;
        let (low, high) = (block([20., 20., 5.], cx), block([10., 20., 8.], cx));
        let add = |a: &Brep, b: &Brep, cx: &mut Cx<'_>| {
            scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Union, cx)
                .unwrap()
                .body
        };
        let step = add(&low, &high, cx);
        add(&step, &post, cx)
    });
    let level = |z: f64| {
        let on = |f: &scx_brep::Face<'_>| {
            f.outward_flat()
                .is_some_and(|(o, m)| m.z > 0.9 && (o.z - z).abs() < 1e-9)
        };
        body.faces().find(on).unwrap().id()
    };
    let tread = level(5.);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = with_cx(proofs, |cx| {
            offset_faces_with(
                &body,
                &[(tread, mm(6.))],
                Join::Extend,
                PastEnd::AsBefore,
                cx,
            )
            .unwrap()
        });
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        let to = RelAccuracy::new(1e-9).unwrap();
        let has = volume(&made.body, to, &mut scratch, &mut budget, &Stop::new()).unwrap();
        let want = 10. * 20. * 8. + 10. * 20. * 11.;
        assert!((has.value - want).abs() < 1e-5, "{proofs:?}: {}", has.value);
        let warnings = made.report.warnings.iter();
        let said: Vec<_> = warnings
            .filter(|w| {
                matches!(
                    w.kind,
                    WarningKind::EndRunsOn { .. } | WarningKind::EndRunsOnUnread
                )
            })
            .map(|w| (w.entity, w.kind))
            .collect();
        assert_eq!(said, [], "{proofs:?}");
    }
}
