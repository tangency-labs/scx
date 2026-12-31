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
    block, chamfer, common, cut, cylinder, extrude_in, face_at, fillet, frame, mm, patch_in,
    polygon, rel, sound, union, vol, with_cx,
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
    let side = face_at(part, [30.0, 0.0, 3.0]);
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
