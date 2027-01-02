// Written for solidcorex. Apache-2.0.
//! Row `PF13159` (issue #3877): a boss's foot blend stands wholly on a plate, and a side of the plate moves in
//! until the plate's rounded corner lies under it. The foot was left whole over the corner, up to 7.6 mm3 too
//! much with a clean check: only the feet the corner touched before the move were asked. By the face offset the
//! foot comes off first and goes back last, cut by the corner; the direct move is refused, naming the foot.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Changes, Document, Draft, FaceId};
use scx_local::{LocalCause, LocalError, Motion, MoveUnsupported, hanging_foot};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_offset::{BlendWhy, Join, OffsetError, OffsetUnsupported, direct, offset_faces};
use scx_stitch::{Want, stitch};
use scx_surface::{Plane, Surface};

use crate::sc_b12::{
    block, chamfer, common, cut, cylinder, extrude_in, extrude_xy, face_at, fillet, frame, mm,
    patch_in, polygon, rel, sound, union, vol, with_cx,
};

/// The boss's axis.
const AT: [f64; 2] = [22.0, 17.0];

/// A 60 x 50 x 6 plate about the z axis, its corners rounded 10, and a boss of radius 5 and height 8 at
/// [`AT`], its foot rounded or chamfered 2.
fn part(round: bool) -> Brep {
    let mut b = block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]);
    for [x, y] in [[30.0, 25.0], [30.0, -25.0], [-30.0, 25.0], [-30.0, -25.0]] {
        b = fillet(&b, &[[x, y, 3.0]], 10.0);
    }
    let boss = cylinder([AT[0], AT[1], 5.0], [0.0, 0.0, 1.0], 5.0, 9.0);
    let foot = [[AT[0] - 5.0, AT[1], 6.0]];
    if round {
        fillet(&union(&b, &boss), &foot, 2.0)
    } else {
        chamfer(&union(&b, &boss), &foot, 2.0)
    }
}

fn under<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn hangs(e: &OffsetError, foot: FaceId) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::Blend { face, why: BlendWhy::Hanging }) if *face == foot
    )
}

/// The issue's four moves, volumes worked out by hand (the foot's section summed over the angle about the
/// boss, along each ray up to the plate's outline). The last leaves the corner clear of the foot.
#[test]
fn a_foot_that_the_corner_comes_in_under_is_not_left_hanging() {
    let mut wrong = Vec::new();
    for (round, d, want, clear) in [
        (false, -2.0, 17_576.868_252, false),
        (false, -0.4, 18_064.464_219, false),
        (true, -0.4, 18_022.650_927, false),
        (false, -0.2, 18_124.483_556, true),
    ] {
        let part = part(round);
        let side = face_at(&part, [30.0, 0.0, 3.0]);
        let foot = face_at(
            &part,
            [
                AT[0] - 6.0,
                AT[1],
                if round { 8.0 - 3f64.sqrt() } else { 7.0 },
            ],
        );
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let offset = under(proofs, |cx| {
                offset_faces(&part, &[(side, mm(d))], Join::Extend, cx)
            });
            let by = Motion::Offset(mm(d));
            let direct = under(proofs, |cx| direct::move_faces(&part, &[side], by, cx));
            for (how, made, builds) in [
                ("offset", offset.map(|m| m.body), true),
                ("direct", direct.map(|m| m.body), clear),
            ] {
                let case = format!("{how} {proofs:?} round {round} by {d}");
                match made {
                    Ok(b) if builds && rel(vol(&b), want) < 1e-9 => sound(&case, &b),
                    Err(e) if !builds && hangs(&e, foot) => {}
                    other => {
                        wrong.push(format!("{case}: {:?}, want {want}", other.map(|b| vol(&b))));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A sharp 60 x 50 x 6 plate with a post at x = 20, y = 0 that is 8 high, its foot chamfered 2: a cylinder of
/// radius 5, or a square of side 10 with a foot of four flat chamfers. `holes` of radius 0.5 go through the far end.
fn sharp(square: bool, holes: u32) -> Brep {
    let mut b = block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]);
    for i in 0..holes {
        let (x, y) = (f64::from(i / 8), f64::from(i % 8));
        let at = [-28.0 + 3.0 * x, -20.0 + 5.0 * y, -1.0];
        b = cut(&b, &cylinder(at, [0.0, 0.0, 1.0], 0.5, 9.0));
    }
    if square {
        let b = union(&b, &block([15.0, -5.0, 5.0], [10.0, 10.0, 9.0]));
        let foot = [
            [25.0, 0.0, 6.0],
            [20.0, 5.0, 6.0],
            [15.0, 0.0, 6.0],
            [20.0, -5.0, 6.0],
        ];
        return chamfer(&b, &foot, 2.0);
    }
    let boss = cylinder([20.0, 0.0, 5.0], [0.0, 0.0, 1.0], 5.0, 9.0);
    chamfer(&union(&b, &boss), &[[15.0, 0.0, 6.0]], 2.0)
}

/// A side of a plate without rounds comes in under a round and a square post's foot, by three ways to move it: at 4
/// in the foot, which ends at x = 27, would hang 1 over the edge, and each refusal names it. At 2 in it stands clear, 1
/// from the edge, and the part is right.
#[test]
fn a_foot_that_a_side_comes_in_under_is_named() {
    let foot_of = |b: &Brep| face_at(b, [26.0, 0.0, 7.0]);
    for square in [false, true] {
        let whole = sharp(square, 0);
        let nets = scx_bodyq::nurbs_twin(&whole, &[]).unwrap().body;
        for (kind, part) in [("part", &whole), ("nets", &nets)] {
            let side = face_at(part, [30.0, 0.0, 3.0]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for d in [-4.0, -2.0] {
                    let case = format!("{kind} square {square} {proofs:?} {d}");
                    let by = Motion::Offset(mm(d));
                    let want = vol(part) + d * 50.0 * 6.0;
                    let asks = [(side, mm(d))];
                    let offset = under(proofs, |cx| offset_faces(part, &asks, Join::Extend, cx));
                    let direct = under(proofs, |cx| direct::move_faces(part, &[side], by, cx));
                    for made in [offset.map(|m| m.body), direct.map(|m| m.body)] {
                        match made {
                            Ok(b) if d > -3.0 => assert!(rel(vol(&b), want) < 1e-9, "{case}"),
                            Err(e) if d < -3.0 => {
                                assert!(hangs(&e, foot_of(part)), "{case}: {e:?}");
                            }
                            other => panic!("{case}: {:?}", other.map(|b| vol(&b))),
                        }
                    }
                    let local = under(proofs, |cx| scx_local::move_faces(part, &[side], by, cx));
                    match local {
                        Ok(b) if d > -3.0 => assert!(rel(vol(&b.body), want) < 1e-9, "{case}"),
                        Err(LocalError::Unsupported(LocalCause::Move(
                            MoveUnsupported::HangingFoot { face },
                        ))) if d < -3.0 => assert_eq!(face, foot_of(part), "{case}"),
                        other => panic!("{case}: {:?}", other.map(|b| vol(&b.body))),
                    }
                }
            }
        }
    }
}

/// A pocket's wall moves out under the foot of a post beside it: the other way round, and refused alike.
#[test]
fn a_foot_that_a_pockets_wall_comes_out_under_is_named() {
    let pocket = block([0.0, -10.0, 2.0], [10.0, 20.0, 9.0]);
    let plate = cut(&block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]), &pocket);
    let boss = cylinder([20.0, 0.0, 5.0], [0.0, 0.0, 1.0], 5.0, 9.0);
    let part = chamfer(&union(&plate, &boss), &[[25.0, 0.0, 6.0]], 2.0);
    let (wall, foot) = (
        face_at(&part, [10.0, 0.0, 4.0]),
        face_at(&part, [26.0, 0.0, 7.0]),
    );
    let to = |d: f64| with_cx(|cx| offset_faces(&part, &[(wall, mm(d))], Join::Extend, cx));
    let clear = to(-2.0).unwrap().body;
    assert!(rel(vol(&clear), vol(&part) - 2.0 * 20.0 * 4.0) < 1e-9);
    let e = to(-4.0).map(|m| vol(&m.body)).unwrap_err();
    assert!(hangs(&e, foot), "{e:?}");
}

/// A pocket narrower than the straight side of a square post with rounded corners: its wall comes out under one
/// straight piece of the foot alone, which runs smoothly into the cones round the corners. That piece is named.
#[test]
fn a_foot_in_smooth_pieces_is_named_by_the_piece_the_wall_comes_under() {
    let pocket = block([0.0, -2.0, 2.0], [10.0, 4.0, 9.0]);
    let plate = cut(&block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]), &pocket);
    let mut post = block([15.0, -5.0, 5.0], [10.0, 10.0, 9.0]);
    for [x, y] in [[15.0, -5.0], [15.0, 5.0], [25.0, -5.0], [25.0, 5.0]] {
        post = fillet(&post, &[[x, y, 9.0]], 2.0);
    }
    let sides = [[15.0, 0.0], [25.0, 0.0], [20.0, -5.0], [20.0, 5.0]];
    let c = 2.0 - 2f64.sqrt();
    let corners = [[15.0 + c, c - 5.0], [15.0 + c, 5.0 - c]];
    let far = [[25.0 - c, c - 5.0], [25.0 - c, 5.0 - c]];
    let rim = sides.iter().chain(&corners).chain(&far);
    let rim: Vec<_> = rim.map(|&[x, y]| [x, y, 6.0]).collect();
    let part = chamfer(&union(&plate, &post), &rim, 2.0);
    let (wall, foot) = (
        face_at(&part, [10.0, 0.0, 4.0]),
        face_at(&part, [14.0, 0.0, 7.0]),
    );
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let to = |d: f64| {
            let asks = [(wall, mm(d))];
            under(proofs, |cx| offset_faces(&part, &asks, Join::Extend, cx))
        };
        let clear = to(-2.0).unwrap().body;
        assert!(rel(vol(&clear), vol(&part) - 2.0 * 4.0 * 4.0) < 1e-9);
        let e = to(-4.0).map(|m| vol(&m.body)).unwrap_err();
        assert!(hangs(&e, foot), "{e:?}");
    }
}

/// `b` with the faces at `faces` divided by the planes through `cuts`, each a point and its normal.
fn divided(b: &Brep, faces: &[[f64; 3]], cuts: &[([f64; 3], [f64; 3])]) -> Brep {
    let picks: Vec<_> = faces.iter().map(|&q| face_at(b, q)).collect();
    let planes: Vec<_> = cuts
        .iter()
        .map(|&(o, n)| Surface::Plane(Plane::new(frame(o, n, [n[2], n[0], n[1]]))))
        .collect();
    let tools: Vec<_> = planes.iter().map(Tool::Surface).collect();
    let made = with_cx(|cx| split_faces(b, &picks, &tools, cx))
        .unwrap()
        .body;
    assert!(made.faces().len() > b.faces().len());
    assert!(rel(vol(&made), vol(b)) < 1e-12);
    made
}

const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// The three ways to move the side at x = 30 of `part`, each with the face its refusal names.
fn three_ways(part: &Brep, d: f64, proofs: Proofs) -> [Result<Brep, Option<FaceId>>; 3] {
    three_ways_of(part, face_at(part, [30.0, 0.0, 3.0]), d, proofs)
}

/// The same for the face `side`.
fn three_ways_of(
    part: &Brep,
    side: FaceId,
    d: f64,
    proofs: Proofs,
) -> [Result<Brep, Option<FaceId>>; 3] {
    let by = Motion::Offset(mm(d));
    let named = |e: OffsetError| match e {
        OffsetError::Unsupported(OffsetUnsupported::Blend {
            face,
            why: BlendWhy::Hanging,
        }) => Some(face),
        _ => None,
    };
    let offset = under(proofs, |cx| {
        offset_faces(part, &[(side, mm(d))], Join::Extend, cx)
    });
    let direct = under(proofs, |cx| direct::move_faces(part, &[side], by, cx));
    let local = under(proofs, |cx| scx_local::move_faces(part, &[side], by, cx));
    [
        offset.map(|m| m.body).map_err(named),
        direct.map(|m| m.body).map_err(named),
        local.map(|m| m.body).map_err(|e| match e {
            LocalError::Unsupported(LocalCause::Move(MoveUnsupported::HangingFoot { face })) => {
                Some(face)
            }
            _ => None,
        }),
    ]
}

/// A foot whose faces were divided, with no material moved: across its height at three places, twice, and along its
/// length too. It is the same foot: 4 in it is named, 2 in the part is right.
#[test]
fn a_divided_foot_is_not_left_hanging() {
    let mut wrong = Vec::new();
    for square in [false, true] {
        let whole = sharp(square, 0);
        let faces: &[[f64; 3]] = if square {
            &[
                [26.0, 0.0, 7.0],
                [14.0, 0.0, 7.0],
                [20.0, 6.0, 7.0],
                [20.0, -6.0, 7.0],
            ]
        } else {
            &[[26.0, 0.0, 7.0]]
        };
        let across = |z: f64| ([0.0, 0.0, z], UP);
        let along = ([20.0, 0.5, 7.0], [0.0, 1.0, 0.0]);
        for cuts in [
            vec![across(6.5)],
            vec![across(7.0)],
            vec![across(7.5)],
            vec![across(6.6), across(7.3)],
            vec![across(7.0), along],
        ] {
            let part = divided(&whole, faces, &cuts);
            let nets = scx_bodyq::nurbs_twin(&part, &[]).unwrap().body;
            for (kind, part) in [("part", &part), ("nets", &nets)] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for d in [-4.0, -2.0] {
                        for (i, made) in three_ways(part, d, proofs).into_iter().enumerate() {
                            let right = match &made {
                                Ok(b) => d > -3.0 && rel(vol(b), vol(part) + d * 300.0) < 1e-9,
                                Err(Some(f)) => {
                                    let bx = part.face(*f).unwrap().bounding_box().unwrap();
                                    d < -3.0 && bx.min().z > 5.9 && bx.max().z < 8.1
                                }
                                Err(None) => false,
                            };
                            if !right {
                                let made = made.map(|b| vol(&b));
                                wrong.push(format!(
                                    "square {square} {cuts:?} {kind} {proofs:?} {d} way {i}: {made:?}"
                                ));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// The boss's foot divided by a plane that slopes, so that the pieces are of no even height: a bevel is named or left
/// right as one divided level is. The control is a round in its place, which is refused too, but for another
/// cause: the move meets the end of the round before any look for a hanging foot.
#[test]
fn a_bevel_divided_by_a_sloping_plane_is_not_left_hanging() {
    let plain = union(
        &block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]),
        &cylinder([20.0, 0.0, 5.0], UP, 5.0, 9.0),
    );
    let slope = [([20.0, 0.0, 7.0], [0.06, 0.0, 1.0])];
    for (round, whole) in [
        (false, sharp(false, 0)),
        (true, fillet(&plain, &[[15.0, 0.0, 6.0]], 2.0)),
    ] {
        // on the bevel, and on the round of radius 2 about (27, 8)
        let x = if round { 25.6 } else { 26.0 };
        let z = if round {
            8.0 - (4.0 - 1.4 * 1.4_f64).sqrt()
        } else {
            7.0
        };
        let part = divided(&whole, &[[x, 0.0, z]], &slope);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (way, made) in three_ways(&part, -2.0, proofs).into_iter().enumerate() {
                let got = made.map(|b| vol(&b));
                let want = vol(&part) - 600.0;
                assert!(
                    got.is_ok_and(|v| rel(v, want) < 1e-9),
                    "{round} {way}: {got:?}"
                );
            }
            for (way, made) in three_ways(&part, -4.0, proofs).into_iter().enumerate() {
                let named = made.map(|b| vol(&b)).unwrap_err();
                assert_eq!(named.is_none(), round, "{proofs:?} {way}: {named:?}");
                if let Some(f) = named {
                    let bx = part.face(f).unwrap().bounding_box().unwrap();
                    assert!(bx.min().z > 5.9 && bx.max().z < 8.1, "{way}: {bx:?}");
                }
            }
        }
    }
}

/// A square taper on the plate that ends in its own flat top, no wall over it, is no foot, whole or divided: it is
/// left as it is over the edge, as before.
#[test]
fn a_plain_taper_divided_or_not_is_no_foot() {
    let profile = || {
        polygon(&[
            [-7.0, 5.0],
            [7.0, 5.0],
            [7.0, 6.0],
            [5.0, 8.0],
            [-5.0, 8.0],
            [-7.0, 6.0],
        ])
    };
    let along_x = frame([20.0, 0.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let along_y = frame([20.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let taper = common(
        &extrude_in(&along_x, profile(), Vec::new(), -9.0, 9.0),
        &extrude_in(&along_y, profile(), Vec::new(), -9.0, 9.0),
    );
    let whole = union(&block([-30.0, -25.0, 0.0], [60.0, 50.0, 6.0]), &taper);
    let faces = [
        [26.0, 0.0, 7.0],
        [14.0, 0.0, 7.0],
        [20.0, 6.0, 7.0],
        [20.0, -6.0, 7.0],
    ];
    let twice = [([0.0, 0.0, 6.6], UP), ([0.0, 0.0, 7.3], UP)];
    for part in [
        divided(&whole, &faces, &twice[..1]),
        divided(&whole, &faces, &twice),
        whole,
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for made in three_ways(&part, -4.0, proofs) {
                let got = made.map(|b| vol(&b));
                let want = vol(&part) - 1200.0;
                assert!(got.is_ok_and(|v| rel(v, want) < 1e-9), "{got:?} not {want}");
            }
        }
    }
}

/// Many sheets that meet in one edge are all made and all ask for their neighbours: the edge's list is read once, so
/// four times the sheets cost less than five times as much. The exact grant is enough and no smaller one is.
#[test]
fn an_edge_of_many_faces_is_read_once() {
    let cost = |n: u32| {
        let sheets: Vec<Brep> = (0..n)
            .map(|i| {
                let a = core::f64::consts::TAU * f64::from(i) / f64::from(n);
                let x = [scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0];
                let on = frame([0.0; 3], [x[1], -x[0], 0.0], x);
                patch_in(
                    &on,
                    polygon(&[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]),
                    Vec::new(),
                )
            })
            .collect();
        let parts: Vec<&Brep> = sheets.iter().collect();
        let fan = with_cx(|cx| stitch(&parts, Want::Sheets, cx))
            .unwrap()
            .done
            .body;
        let most = fan.edges().map(|e| e.fins().count()).max().unwrap();
        assert_eq!(most, usize::try_from(n).unwrap());
        let (none, made) = (
            Draft::new().finish(&Document::default()).unwrap().0,
            Changes::made(&fan),
        );
        let read = |limit: u64| {
            let mut budget = Budget::new(limit);
            let found = hanging_foot(&none, (&fan, &made), (&mut budget, &Stop::new()));
            (found, budget.used())
        };
        let (found, used) = read(u64::MAX);
        assert_eq!(found.unwrap(), None);
        assert!(read(used).0.is_ok() && read(used - 1).0.is_err());
        used
    };
    let (few, many) = (cost(16), cost(64));
    assert!(many < 5 * few, "{few} {many}");
}

/// The check pays for every edge it reads: the exact grant is enough, none smaller is, and a stop is a stop. Four
/// times the holes in the plate cost less than five times as much.
#[test]
fn looking_for_a_hanging_foot_is_paid_for() {
    let cost = |holes: u32| {
        let part = sharp(false, holes);
        let side = face_at(&part, [30.0, 0.0, 3.0]);
        let by = Motion::Offset(mm(-4.0));
        let made = with_cx(|cx| scx_local::move_faces_unread(&part, &[side], by, cx)).unwrap();
        let read = |limit: u64, stop: &Stop| {
            let mut budget = Budget::new(limit);
            let made = (&made.body, &made.changes);
            let found = hanging_foot(&part, made, (&mut budget, stop));
            (found, budget.used())
        };
        let go = Stop::new();
        let (found, used) = read(u64::MAX, &go);
        assert_eq!(found.unwrap(), Some(face_at(&part, [26.0, 0.0, 7.0])));
        assert!(read(used, &go).0.is_ok());
        for limit in (0..used).step_by(7).chain([used - 1]) {
            let e = read(limit, &go).0.unwrap_err();
            assert!(
                e.spent() && !matches!(e, LocalError::Stopped),
                "{limit}: {e:?}"
            );
        }
        let halt = Stop::new();
        halt.set();
        assert!(matches!(read(used, &halt), (Err(LocalError::Stopped), 0)));
        used
    };
    let (few, many) = (cost(10), cost(40));
    assert!(many < 5 * few, "{few} {many}");
}

/// A post on a plate with a bevel between, and behind the plate's end the same face of the bevel runs on down past the
/// plate's top. Where the side of the plate moves in by 5, its top goes whole and the bevel would hang over by 1. The face
/// of the bevel divided at the plate's end, with no material moved, is the same foot. Both are refused and named.
#[test]
fn a_bevel_that_runs_on_down_behind_its_plate_is_named() {
    let along = |section: &[[f64; 2]], from: f64, to: f64| {
        let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        extrude_in(&on, polygon(section), Vec::new(), from, to)
    };
    let plate = [
        [0.0, 3.0],
        [11.0, 3.0],
        [11.0, 6.0],
        [7.0, 6.0],
        [5.0, 8.0],
        [5.0, 12.0],
        [0.0, 12.0],
    ];
    let behind = [
        [0.0, 3.0],
        [10.0, 3.0],
        [5.0, 8.0],
        [5.0, 12.0],
        [0.0, 12.0],
    ];
    let over = extrude_in(
        &frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        polygon(&[[-30.0, -15.0], [20.0, 35.0], [-30.0, 35.0]]),
        Vec::new(),
        -50.0,
        50.0,
    );
    let whole = union(&along(&plate, 0.0, 20.0), &along(&behind, -10.0, 0.0));
    let whole = cut(&whole, &over);
    assert!(rel(vol(&whole), 6_709.0 / 6.0) < 1e-12);
    let bevel = [6.0, -3.0, 7.0];
    let parted = divided(&whole, &[bevel], &[([0.0; 3], [0.0, 1.0, 0.0])]);
    for part in [&whole, &parted] {
        let (foot, side) = (face_at(part, bevel), face_at(part, [11.0, -5.0, 4.5]));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for made in three_ways_of(part, side, -5.0, proofs) {
                assert_eq!(made.map(|b| vol(&b)), Err(Some(foot)), "{proofs:?}");
            }
        }
    }
}

/// The section (x, z) along y from -40 to 40.
fn along_y(section: &[[f64; 2]]) -> Brep {
    let on = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    extrude_in(&on, polygon(section), Vec::new(), -40.0, 40.0)
}

/// A 40 x 40 x 48 block with a closed hollow of flat faces: from above the polygon (-12, 0), (10, 0), (10, 6.4),
/// (4, 7), (0, 8), (-12, 8), from z = 0 up to `ceiling`, a line (x, z).
fn hollow(ceiling: &[[f64; 2]]) -> Brep {
    let mut under = vec![[-40.0, -9.0], [40.0, -9.0]];
    under.extend(ceiling);
    let plan = polygon(&[
        [-12.0, 0.0],
        [10.0, 0.0],
        [10.0, 6.4],
        [4.0, 7.0],
        [0.0, 8.0],
        [-12.0, 8.0],
    ]);
    let bar = common(&extrude_xy(plan, 0.0, 60.0), &along_y(&under));
    cut(&block([-20.0, -20.0, -3.0], [40.0, 40.0, 48.0]), &bar)
}

/// Level at z = 10, then falling from x = 1.2 to 9.64 at x = 3 and by 0.3 a millimetre from there.
const FALLING: [[f64; 2]; 4] = [[40.0, -1.46], [3.0, 9.64], [1.2, 10.0], [-40.0, 10.0]];

/// The wall at y = 8 of a flat hollow comes in past the fold at (4, 7), and stops on the plane of the slanted wall
/// beside it, a flat lip left between there and the fold (row `PF13598`). The ceiling leans over that slanted wall and
/// ends at the far one, as a foot does, but it meets the lip from behind: nothing hangs. Volumes by hand: the block, less the hollow with the
/// wall run through, less the triangle behind the lip by the ceiling's height over its centre. A bevel along
/// an edge of the hollow's floor, 0.5 mm2 in section, is a blend: it stays, and takes nothing from the lip.
/// As before there was a choice past an end, the face offset of the planes lets the wall run on to the far slanted wall
/// instead, the first one used up and no lip left (issue #4255): more by the triangle. On spline copies it leaves the
/// lip as the others do, and as all of them do by default.
#[test]
fn a_flat_lip_in_a_hollow_is_no_foot_left_hanging() {
    // a ledge of the ceiling, 2 lower from x = -5 on: 7 x 6.5 x 2 less hollow
    let [low, fold, brow, _] = FALLING;
    let ledge = [low, fold, brow, [-5.0, 10.0], [-5.0, 8.0], [-40.0, 8.0]];
    let falling = hollow(&FALLING);
    let end = chamfer(&falling, &[[-12.0, 4.0, 0.0]], 1.0);
    let far = chamfer(&falling, &[[-1.0, 0.0, 0.0]], 1.0);
    let mut wrong = Vec::new();
    for (name, whole, d, want, behind) in [
        ("falling", &falling, 1.5, 75_430.163, 6.48),
        ("falling", &falling, 1.2, 75_378.584, 1.0872),
        ("ledge", &hollow(&ledge), 1.5, 75_521.163, 6.48),
        ("bevel that ends at the wall", &end, 1.5, 75_433.413, 6.48),
        ("bevel across from the wall", &far, 1.5, 75_441.163, 6.48),
    ] {
        let nets = scx_bodyq::nurbs_twin(whole, &[]).unwrap().body;
        for (kind, part) in [("part", whole), ("nets", &nets)] {
            let wall = face_at(part, [-6.0, 8.0, 5.0]);
            let by = Motion::Offset(mm(d));
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let direct = under(proofs, |cx| direct::move_faces(part, &[wall], by, cx));
                let local = under(proofs, |cx| scx_local::move_faces(part, &[wall], by, cx));
                let asks = [(wall, mm(d))];
                let offset = under(proofs, |cx| offset_faces(part, &asks, Join::Extend, cx));
                let past = scx_local::PastEnd::AsBefore;
                let saved = under(proofs, |cx| {
                    scx_offset::offset_faces_with(part, &asks, Join::Extend, past, cx)
                });
                let run_on = if kind == "part" { want + behind } else { want };
                for (how, want, made) in [
                    (
                        "saved offset",
                        run_on,
                        saved.map(|m| m.body).map_err(|e| format!("{e:?}")),
                    ),
                    (
                        "offset",
                        want,
                        offset.map(|m| m.body).map_err(|e| format!("{e:?}")),
                    ),
                    (
                        "direct",
                        want,
                        direct.map(|m| m.body).map_err(|e| format!("{e:?}")),
                    ),
                    (
                        "local",
                        want,
                        local.map(|m| m.body).map_err(|e| format!("{e:?}")),
                    ),
                ] {
                    let case = format!("{name} {d} {kind} {proofs:?} {how}");
                    match made {
                        Ok(b) if rel(vol(&b), want) < 1e-9 => sound(&case, &b),
                        other => wrong.push(format!("{case}: {:?}", other.map(|b| vol(&b)))),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// An L-shaped hollow with a ceiling level at z = 60 that rises by half of x + y - 19 past the line x + y = 19, which
/// cuts the level part in two at the inside corner. Both are raised at once by a face offset, past the corners
/// (0, 20) and (40, -20), 1 beyond the line, and the move says that they run on there. By hand: the plan's 1200 mm2 by
/// the level height; half the integral of what x + y is over the fold, from the corners' cubes; and at each of the
/// two corners the lip's hollow, a tetrahedron of legs 2d - 1, 2d - 1 and half of that (row `PF13598`).
#[test]
fn two_flat_ceilings_raised_at_once_leave_no_foot_hanging() {
    let ell = polygon(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, -20.0],
        [40.0, -20.0],
        [40.0, 20.0],
        [0.0, 20.0],
    ]);
    let r = 2f64.sqrt();
    let on = frame([0.0; 3], [1.0, -1.0, 0.0], [1.0, 1.0, 0.0]);
    let line = [
        [-200.0 / r, 60.0],
        [19.0 / r, 60.0],
        [200.0 / r, 150.5],
        [200.0 / r, 900.0],
        [-200.0 / r, 900.0],
    ];
    let over = extrude_in(&on, polygon(&line), Vec::new(), -300.0, 300.0);
    let inner = cut(&extrude_xy(ell, 0.0, 300.0), &over);
    let part = cut(&block([-10.0, -30.0, -10.0], [60.0, 60.0, 130.0]), &inner);
    let cube = |x: f64| x.max(0.0) * x.max(0.0) * x.max(0.0);
    let mut wrong = Vec::new();
    for d in [1.0, 2.0, 3.0] {
        let k = 19.0 + 2.0 * d;
        let want = 468_000.0
            - 1200.0 * (60.0 + d)
            - (cube(60.0 - k) - 3.0 * cube(20.0 - k)) / 12.0
            - 2.0 * cube(2.0 * d - 1.0) / 12.0;
        let faces = [[7.0, 7.0, 60.0], [30.0, -15.0, 60.0]].map(|q| face_at(&part, q));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for [a, b] in [faces, [faces[1], faces[0]]] {
                let asks = [(a, mm(-d)), (b, mm(-d))];
                let made = under(proofs, |cx| offset_faces(&part, &asks, Join::Extend, cx));
                let case = format!("{d} {proofs:?} {a:?} first");
                match made {
                    Ok(m) if rel(vol(&m.body), want) < 1e-9 => sound(&case, &m.body),
                    other => {
                        wrong.push(format!("{case}: {:?}, {want}", other.map(|m| vol(&m.body))));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The floor of a square pocket with a bevel along all four of its edges, which meet in hollow edges, and a square
/// hole through the floor. The hole's wall comes out under the right bevel, which is no even strip: it is cut by
/// x + `skew` y = 11 + z, so its edges with the floor and with the wall do not run side by side. However it is
/// skewed it goes on round the floor in the others: it is a foot, and named. 7 out the wall is short of it, and the
/// part is right.
#[test]
fn a_bevel_round_a_pockets_floor_is_a_foot() {
    let plate = block([-30.0, -25.0, 0.0], [60.0, 50.0, 10.0]);
    let pocket = block([-15.0, -15.0, 2.0], [30.0, 30.0, 9.0]);
    let hole = block([-5.0, -5.0, -1.0], [10.0, 10.0, 4.0]);
    let mut wrong = Vec::new();
    for skew in [
        0.0, 0.000_707, -0.000_707, 0.000_708, -0.000_708, 0.002, -0.01, 0.1, -0.15,
    ] {
        // the half spaces outside the four bevels, each a slab 60 thick off its plane
        let mut tool = pocket.clone();
        for n in [
            [1.0, skew, -1.0],
            [-1.0, 0.0, -1.0],
            [0.0, 1.0, -1.0],
            [0.0, -1.0, -1.0],
        ] {
            let off = frame([0.0, 0.0, -11.0], n, [n[1], -n[0], 0.0]);
            let square = polygon(&[[-90.0, -90.0], [90.0, -90.0], [90.0, 90.0], [-90.0, 90.0]]);
            tool = cut(&tool, &extrude_in(&off, square, Vec::new(), 0.0, 60.0));
        }
        let whole = cut(&cut(&plate, &tool), &hole);
        let nets = scx_bodyq::nurbs_twin(&whole, &[]).unwrap().body;
        for (kind, part) in [("part", &whole), ("nets", &nets)] {
            let wall = face_at(part, [5.0, 0.0, 1.0]);
            let foot = face_at(part, [14.0, 0.0, 3.0]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for d in [-9.0, -7.0] {
                    for (way, made) in three_ways_of(part, wall, d, proofs).into_iter().enumerate()
                    {
                        let right = match &made {
                            Ok(b) => d > -8.0 && rel(vol(b), vol(part) + d * 20.0) < 1e-9,
                            Err(named) => d < -8.0 && *named == Some(foot),
                        };
                        if !right {
                            let made = made.map(|b| vol(&b));
                            wrong.push(format!("{skew} {kind} {proofs:?} {d} way {way}: {made:?}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} {wrong:#?}", wrong.len());
}

/// A plate whose side leans as the bevel beside it does: the two lie like the flats of a step, the plate's top between
/// them like its riser. But the bevels next to that one go on round the post. Where the side comes in under them, 4 along x,
/// a foot is named by each way to move it. 2 in it stands clear, and the part is right.
#[test]
fn a_foot_beside_a_side_that_leans_as_it_does_is_named() {
    let plate = along_y(&[[-30.0, 0.0], [36.0, 0.0], [30.0, 6.0], [-30.0, 6.0]]);
    let whole = union(&plate, &block([15.0, -5.0, 5.0], [10.0, 10.0, 9.0]));
    let foot = [
        [25.0, 0.0, 6.0],
        [20.0, 5.0, 6.0],
        [15.0, 0.0, 6.0],
        [20.0, -5.0, 6.0],
    ];
    let whole = chamfer(&whole, &foot, 2.0);
    let long = vol(&plate) / (63.0 * 6.0);
    let nets = scx_bodyq::nurbs_twin(&whole, &[]).unwrap().body;
    for (kind, part) in [("part", &whole), ("nets", &nets)] {
        let side = face_at(part, [33.0, 0.0, 3.0]);
        let feet =
            [[26.0, 0.0, 7.0], [20.0, 6.0, 7.0], [20.0, -6.0, 7.0]].map(|p| face_at(part, p));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for along in [2.0, 4.0] {
                let d = -along / 2f64.sqrt();
                for (way, made) in three_ways_of(part, side, d, proofs).into_iter().enumerate() {
                    let case = format!("{kind} {proofs:?} {along} way {way}");
                    match made {
                        Ok(b) if along < 3.0 => {
                            let want = vol(part) - along * 6.0 * long;
                            assert!(rel(vol(&b), want) < 1e-9, "{case}");
                        }
                        Err(Some(named)) if along > 3.0 => {
                            assert!(feet.contains(&named), "{case}");
                        }
                        other => panic!("{case}: {:?}", other.map(|b| vol(&b))),
                    }
                }
            }
        }
    }
}
