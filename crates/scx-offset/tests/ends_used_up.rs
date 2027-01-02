// Written for solidcorex. Apache-2.0.
//! The slanted end of a notch along a block's edge, moved on until the notch's walls close it: it is used up,
//! and the notch runs through (row `PF10599`). And as a rib, the notch's room standing in the corner of a
//! tray. The volumes are worked out by hand.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalError, LocalRefusal, Motion, MoveRefusal};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, direct, offset_faces};

const LONG: f64 = 20.0;
const WIDE: f64 = 0.5;
const HIGH: f64 = 0.3;
const BLOCK: f64 = LONG * LONG * 17.0;
const WAYS: [&str; 3] = ["move", "replace", "offset"];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn between(a: [f64; 3], b: [f64; 3], cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(a[0], a[1], a[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [b[0] - a[0], b[1] - a[1], b[2] - a[2]].map(mm);
    scx_make::block(&at, size, cx).unwrap().body
}

fn of(a: &Brep, b: &Brep, op: BooleanOp, cx: &mut Cx<'_>) -> Brep {
    boolean(a, b, op, cx).unwrap().body
}

/// The end of a notch, on `y = slant x + rise z + start`.
#[derive(Clone, Copy, Debug)]
struct End {
    slant: f64,
    rise: f64,
    start: f64,
}

impl End {
    fn normal(self) -> Vec3 {
        let n = Vec3::new(self.slant, -1.0, self.rise);
        n * (1.0 / n.length())
    }

    /// How far it goes along y until all of it has left the block.
    fn closes(self) -> f64 {
        self.slant * WIDE + (-self.rise * HIGH).max(0.0) - self.start
    }

    /// A block x -20 to 0, y -20 to 0, z 0 to 17, less a notch 0.5 wide and 0.3 high along its lower edge at
    /// x = 0, up to this end; or, `rib`, a tray less that block.
    fn body(self, rib: bool, cx: &mut Cx<'_>) -> Brep {
        let block = between([-20.0, -LONG, 0.0], [0.0, 0.0, 17.0], cx);
        let section = [[-WIDE, -1.0], [1.0, -1.0], [1.0, HIGH], [-WIDE, HIGH]];
        let near = section.map(|[x, z]| Point3::new(x, -LONG - 5.0, z));
        let far =
            section.map(|[x, z]| Point3::new(x, self.slant * x + self.rise * z + self.start, z));
        let rings = [
            [0, 1, 2, 3],
            [7, 6, 5, 4],
            [1, 0, 4, 5],
            [2, 1, 5, 6],
            [3, 2, 6, 7],
            [0, 3, 7, 4],
        ];
        let room = scx_make::polyhedron(&[near, far].concat(), &rings, cx).unwrap();
        let body = of(&block, &room.body, BooleanOp::Subtract, cx);
        if !rib {
            return body;
        }
        let tray = between([-23.0, -LONG - 3.0, -4.0], [7.0, 6.0, 17.0], cx);
        of(&tray, &body, BooleanOp::Subtract, cx)
    }

    /// Its face in `body`.
    fn face(self, body: &Brep) -> FaceId {
        let n = self.normal();
        let on = |f: &scx_brep::Face<'_>| {
            f.outward_flat()
                .is_some_and(|(_, m)| m.cross(n).length() < 1e-9)
        };
        let mut all = body.faces().filter(on);
        let face = all.next().unwrap().id();
        assert!(all.next().is_none());
        face
    }
}

/// `body` with `end` moved `by` along its outward normal.
fn moved(
    body: &Brep,
    end: FaceId,
    by: f64,
    way: &str,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Vec<Warning>, u64), OffsetError> {
    if way == "offset" {
        let made = offset_faces(body, &[(end, mm(by))], Join::Extend, cx)?;
        return Ok((made.body, made.report.warnings, made.report.work));
    }
    let made = if way == "move" {
        direct::move_faces(body, &[end], Motion::Offset(mm(by)), cx)?
    } else {
        let face = body.face(end).unwrap();
        let out = face.outward_flat().unwrap().1;
        let to = face.surface().transformed(&Affine::translation(out * by));
        direct::replace_faces(body, &[(end, to.unwrap().0)], cx)?
    };
    Ok((made.body, made.report.warnings, made.report.work))
}

/// The volume of a clean solid.
fn clean_volume(body: &Brep, what: &str) -> f64 {
    let check = with_cx(Proofs::Prove, |cx| {
        scx_check::check(body, cx, Scope::Full).unwrap()
    });
    assert!(
        check.is_clean() && check.class == Class::Solid,
        "{what}: {check:?}"
    );
    let made = volume(
        body,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    made.unwrap().value
}

fn count(warnings: &[Warning], kind: fn(&WarningKind) -> bool) -> usize {
    warnings.iter().filter(|w| kind(&w.kind)).count()
}

/// Short of the closing nothing changes hands. From there on the notch is a plain slot of `0.5 * 0.3 * 20` through
/// the block, however far the end was sent. The third end meets the block's side in a corner alone, and the last one
/// starts out past it.
#[test]
fn a_notch_s_end_moved_past_its_walls_is_used_up() {
    for (slant, rise, start) in [
        (0.05, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.05, -0.1, 0.0),
        (0.3, 0.1, 0.06),
    ] {
        let end = End { slant, rise, start };
        for (rib, sign) in [(false, 1.0), (true, -1.0)] {
            let body = with_cx(Proofs::Prove, |cx| end.body(rib, cx));
            let tray = if rib { 30.0 * 29.0 * 21.0 } else { 0.0 };
            let want = tray + sign * (BLOCK - WIDE * HIGH * LONG);
            let face = end.face(&body);
            // One along y is that much along the end's normal.
            let slope = -end.normal().y;
            for far in [1.0, 1.1, 8.0] {
                let by = -sign * far * end.closes() * slope;
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for way in WAYS {
                        let what = format!("{end:?}, rib {rib}, {far}, {way}, {proofs:?}");
                        let (made, warnings, _) =
                            with_cx(proofs, |cx| moved(&body, face, by, way, cx))
                                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                        let off = clean_volume(&made, &what) - want;
                        assert!(off.abs() < 1e-7, "{what}: {off}");
                        assert!(made.face(face).is_none(), "{what}");
                        let ran = |k: &WarningKind| {
                            matches!(
                                k,
                                WarningKind::EndRunsOn { .. } | WarningKind::EndRunsOnUnread
                            )
                        };
                        assert_eq!(count(&warnings, ran), 0, "{what}: {warnings:?}");
                        let short = |k: &WarningKind| matches!(k, WarningKind::EndedShort { .. });
                        let want = usize::from(far > 1.0);
                        assert_eq!(count(&warnings, short), want, "{what}: {warnings:?}");
                    }
                }
            }
        }
    }
}

/// The end sent to `left` short of its closing, along its normal. What stays of it is as thick as that; under the
/// resolution it is gone (Brett's D190), and from there on it is all there, on the plane it was sent to, by each way
/// of asking that has an answer. Nothing says that it ended short. The second notch has its side at a corner alone.
#[test]
fn an_end_just_short_of_its_closing_stays() {
    let notches =
        [(0.05, 0.0, 0.0), (1.0, 0.1, 0.06)].map(|(slant, rise, start)| End { slant, rise, start });
    let short = |k: &WarningKind| matches!(k, WarningKind::EndedShort { .. });
    for (k, end) in notches.into_iter().enumerate() {
        let body = with_cx(Proofs::Prove, |cx| end.body(false, cx));
        let (face, n) = (end.face(&body), end.normal());
        let closes = -end.closes() * -n.y;
        let was = body.face(face).unwrap().outward_flat().unwrap().0;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for way in WAYS {
                for left in [0.000_01, 0.000_011, 0.000_015, 0.000_019, 0.000_021] {
                    let what = format!("{end:?}, {left}, {way}, {proofs:?}");
                    let by = closes + left;
                    let made = with_cx(proofs, |cx| moved(&body, face, by, way, cx));
                    // Along the thin wedge of the first notch only the offset has an answer, and from 0.000011 on.
                    let (made, warnings, _) = match made {
                        Ok(made) => made,
                        Err(e) if k == 0 && (way != "offset" || left < 0.000_010_5) => {
                            let kinds = [ErrorKind::Refused, ErrorKind::Unsupported];
                            assert!(kinds.contains(&e.kind()), "{what}: {e:?}");
                            continue;
                        }
                        Err(e) => panic!("{what}: {e:?}"),
                    };
                    clean_volume(&made, &what);
                    assert_eq!(made.faces().count(), 9, "{what}");
                    let (at, m) = made.face(end.face(&made)).unwrap().outward_flat().unwrap();
                    assert!(((at - was).dot(m) - by).abs() < 1e-9, "{what}");
                    assert_eq!(count(&warnings, short), 0, "{what}: {warnings:?}");
                }
                for left in [0.000_009, 0.000_001, 0.0, -0.000_001, -0.000_015] {
                    let what = format!("{end:?}, {left}, {way}, {proofs:?}");
                    let made = with_cx(proofs, |cx| moved(&body, face, closes + left, way, cx));
                    let (made, warnings, _) = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let off = clean_volume(&made, &what) - (BLOCK - WIDE * HIGH * LONG);
                    assert!(off.abs() < 1e-7, "{what}: {off}");
                    assert_eq!(made.faces().count(), 8, "{what}");
                    let said = usize::from(left < -0.000_01);
                    assert_eq!(count(&warnings, short), said, "{what}: {warnings:?}");
                }
            }
        }
    }
}

/// A boss on the block's side stands in the way of the end that draws back along that side: it is not cut
/// through, by any way of asking. At a blind hole in the side nothing stands, and the end is used up as ever.
#[test]
fn a_boss_on_the_side_is_in_the_end_s_way_and_a_hole_is_not() {
    let end = End {
        slant: 0.05,
        rise: 0.0,
        start: 0.0,
    };
    let with = |from: f64, op| {
        with_cx(Proofs::Prove, |cx| {
            let tool = between([-0.45, from, 0.1], [-0.3, from + 2.0, 0.2], cx);
            of(&end.body(false, cx), &tool, op, cx)
        })
    };
    let boss = with(0.0, BooleanOp::Union);
    let hole = with(-0.005, BooleanOp::Subtract);
    for way in WAYS {
        let to = |body: &Brep| {
            with_cx(Proofs::Prove, |cx| {
                moved(body, end.face(body), -0.2, way, cx)
            })
        };
        assert!(to(&boss).is_err(), "{way}");
        let (made, _, _) = to(&hole).unwrap();
        let off = clean_volume(&made, way) - (BLOCK - WIDE * HIGH * LONG);
        assert!(off.abs() < 1e-7, "{way}: {off}");
    }
}

/// The same end, its boss and a second face of the block that moves by an amount of its own: the end still
/// leaves the boss on nothing, and is refused by its name, whichever is picked first. So too with the wall opposite,
/// which stands behind the end's plane and faces a little against it, but stays 18 away from the notch. Without the
/// boss both moves are made.
#[test]
fn a_boss_on_the_side_is_in_the_end_s_way_when_a_face_elsewhere_moves() {
    let end = End {
        slant: 0.05,
        rise: 0.0,
        start: 0.0,
    };
    let bare = with_cx(Proofs::Prove, |cx| end.body(false, cx));
    let boss = with_cx(Proofs::Prove, |cx| {
        let tool = between([-0.45, 0.0, 0.1], [-0.3, 2.0, 0.2], cx);
        of(&bare, &tool, BooleanOp::Union, cx)
    });
    // The notch runs out through the face at its far end.
    for (n, by, area) in [
        (Vec3::Z, 0.1, LONG * LONG),
        (Vec3::new(0.0, -1.0, 0.0), 0.1, LONG * 17.0 - WIDE * HIGH),
        (Vec3::new(-1.0, 0.0, 0.0), -1.0, LONG * 17.0),
    ] {
        for (proofs, last) in [
            (Proofs::Prove, false),
            (Proofs::Prove, true),
            (Proofs::Sample, false),
        ] {
            let what = format!("{n:?} {proofs:?} {last}");
            let to = |b: &Brep| {
                let level = |f: &scx_brep::Face<'_>| {
                    f.outward_flat().map_or(f64::MIN, |(p, m)| {
                        m.dot(n).floor() * 1e3 + p.to_vec().dot(n)
                    })
                };
                let far = b.faces().max_by(|f, g| level(f).total_cmp(&level(g)));
                let mut asks = [(end.face(b), mm(-0.2)), (far.unwrap().id(), mm(by))];
                if last {
                    asks.reverse();
                }
                with_cx(proofs, |cx| offset_faces(b, &asks, Join::Extend, cx))
            };
            let said = to(&boss).unwrap_err();
            let OffsetError::Local(LocalError::Refused(LocalRefusal::Move(
                MoveRefusal::Separates { faces },
            ))) = said
            else {
                panic!("{what}: {said:?}");
            };
            assert_eq!(faces, [end.face(&boss)]);
            let made = to(&bare).unwrap().body;
            let off = clean_volume(&made, &what) - (BLOCK - WIDE * HIGH * LONG + by * area);
            assert!(off.abs() < 1e-7, "{what}: {off}");
        }
    }
}

/// Two blocks on a neck 2 by 2 whose sides both move in past each other, and the end of one block that moves out:
/// the neck closes and the two blocks are left. So too where each side alone would have gone through the other.
#[test]
fn a_neck_whose_sides_meet_parts_the_body() {
    let b = with_cx(Proofs::Prove, |cx| {
        let [one, two] = [0.0, 20.0].map(|x| ([x, 0.0, 0.0], [x + 10.0, 10.0, 10.0]));
        let neck = between([5.0, 4.0, 4.0], [25.0, 6.0, 6.0], cx);
        let half = of(&between(one.0, one.1, cx), &neck, BooleanOp::Union, cx);
        of(&half, &between(two.0, two.1, cx), BooleanOp::Union, cx)
    });
    let on = |n: Vec3, h: f64| {
        let is = |f: &scx_brep::Face<'_>| {
            let (p, m) = f.outward_flat().unwrap();
            (m - n).length() < 1e-9 && (p.to_vec().dot(n) - h).abs() < 1e-9
        };
        b.faces().find(is).unwrap().id()
    };
    let (up, down) = (on(Vec3::Y, 6.0), on(Vec3::new(0.0, -1.0, 0.0), -4.0));
    for by in [-1.3, -2.5] {
        for pair in [[up, down], [down, up]] {
            let [one, two] = pair.map(|f| (f, mm(by)));
            let asks = [one, two, (on(Vec3::X, 30.0), mm(0.1))];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{by} {pair:?} {proofs:?}");
                let made = with_cx(proofs, |cx| offset_faces(&b, &asks, Join::Extend, cx));
                let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}")).body;
                let solids = made.regions().filter(|r| r.is_solid()).count();
                assert_eq!(solids, 2, "{what}");
                let off = clean_volume(&made, &what) - 2010.0;
                assert!(off.abs() < 1e-7, "{what}: {off}");
            }
        }
    }
}

/// The same end with every face a net, turned and a thousand away. Along nets there the cut of its space is
/// refused; the steps read them as the planes they are, and are chosen for it before either is tried.
/// (A replacement by a net that far out is refused, its faces read by no step.)
#[test]
fn an_end_between_nets_far_out_is_used_up() {
    let end = End {
        slant: 0.3,
        rise: 0.0,
        start: 0.0,
    };
    let flat = with_cx(Proofs::Prove, |cx| end.body(false, cx));
    let face = end.face(&flat);
    let turn = Affine::rotation(Point3::new(0.3, -2.0, 5.0), Vec3::new(1.0, 2.0, 3.0), 0.7);
    let place = Affine::translation(Vec3::new(1e3, -7e2, 4e2)) * turn.unwrap();
    let doc = Document::default();
    let mut edit = flat.edit();
    edit.transform(&place, &doc).unwrap();
    let placed = edit.finish(&doc).unwrap().0;
    let body = scx_bodyq::nurbs_twin(&placed, &[]).unwrap().body;
    let by = -end.closes() * -end.normal().y;
    for far in [1.0, 1.1] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for way in ["move", "offset"] {
                let what = format!("{far}, {way}, {proofs:?}");
                let made = with_cx(proofs, |cx| moved(&body, face, by * far, way, cx));
                let (made, _, _) = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let off = clean_volume(&made, &what) - (BLOCK - WIDE * HIGH * LONG);
                assert!(off.abs() < 1e-7, "{what}: {off}");
                assert!(made.face(face).is_none(), "{what}");
            }
        }
    }
}

/// The work reported is the work done: one unit less runs out. The check at the end shares what is left between
/// pairs of faces, so the least budget may be a few units more.
///
/// A move and a replacement also pay 15 units for reading whether the face slides (`PF10845`).
/// An offset goes through the end's own space in one cut, before the looks for rounds that rest on an edge
/// (`PF11200`, `PF10906`), and pays for none.
/// All three pay 22 for reading whether the end went past a second stop (`PF11267`).
/// Each of the three pays 72 for the strips its Boolean reads (`PF9846`).
/// All three read what the move closes on the way, the two direct edits once more than the offset.
/// Each pays 10 for the look for a notched bevel (`PF11454`): the pick, the faces at the end's edges, and the edges of the
/// wall that leans back from it.
/// The two direct edits pay 67 for the look for a net near the end (issue #1252).
/// Each pays 45 for reading whether the end goes past the end of a face beside it, to stop there (`PF12145`).
#[test]
fn an_end_used_up_costs_what_it_reports() {
    let end = End {
        slant: 0.05,
        rise: 0.0,
        start: 0.0,
    };
    let body = with_cx(Proofs::Prove, |cx| end.body(false, cx));
    let face = end.face(&body);
    let on = |way: &str, limit: u64| {
        let doc = Document::default();
        let mut plain = PlainCx::with_budget(limit);
        moved(&body, face, -0.2, way, &mut plain.cx(&doc))
            .map(|m| m.2)
            .map_err(|e| e.kind())
    };
    let costs = WAYS.map(|way| {
        let work = on(way, u64::MAX).unwrap();
        assert_eq!(on(way, work - 1), Err(ErrorKind::Exhausted), "{way}");
        let least = (work..work + 64).find(|&n| on(way, n).is_ok()).unwrap();
        (way, work, least - work)
    });
    // six units of the move's and the replacement's are the look at the flat rim: the pick, the cap
    // and four edges (PF10696); nine of the move's the look for rounds in an S beside it: the pick, and its
    // four edges twice (#3771); five more the look for a short wall on nets: the pick and its four edges (#3892);
    // two of all three are their Boolean's look for a place that an edge running along another lacks (PF13477);
    // ten of the move's and the offset's the look for a piece of round cut off from the flat (#4947): the pick and each face
    // eight of all three a unit for each face made, looked at for a round between two bars (#4755)
    assert_eq!(
        costs,
        [("move", 1285, 0), ("replace", 1261, 0), ("offset", 1076, 0)]
    );
}

/// A notch that gets narrower to the other side of the block, and would close 5 past it. Its end sent out all the
/// way comes to the block's corner first: past that a lip would stand out (Brett's D188), and the end that it
/// belongs to would be gone, so that nothing could be said of it. It is refused by every way of asking.
#[test]
fn an_end_whose_walls_close_past_the_block_leaves_no_lip_unsaid() {
    let body = with_cx(Proofs::Prove, |cx| {
        let block = between([-20.0, -LONG, 0.0], [0.0, 0.0, 17.0], cx);
        let wide = |y: f64| -(y + 25.0) / 10.0;
        let at = |z: f64| {
            [
                Point3::new(wide(-24.0), -24.0, z),
                Point3::new(1.0, -24.0, z),
                Point3::new(1.0, -4.5, z),
                Point3::new(wide(-5.0), -5.0, z),
            ]
        };
        let rings = [
            [3, 2, 1, 0],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ];
        let room = scx_make::polyhedron(&[at(-1.0), at(HIGH)].concat(), &rings, cx).unwrap();
        of(&block, &room.body, BooleanOp::Subtract, cx)
    });
    let end = body
        .faces()
        .find(|f| {
            f.outward_flat()
                .is_some_and(|(_, m)| m.y < -0.9 && m.x > 0.01)
        })
        .unwrap()
        .id();
    for way in WAYS {
        let made = with_cx(Proofs::Prove, |cx| moved(&body, end, 30.0, way, cx));
        assert!(made.is_err(), "{way}");
    }
}
