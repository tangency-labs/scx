// Written for solidcorex. Apache-2.0.
//! A flat face that closes between others moved with it goes, its neighbours meeting over it (row
//! `PF10121`): prisms of plain sections, every wanted volume the area of the section's own
//! outline after the move, worked out by hand in the comments, times the depth.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_local::{GapCause, Motion};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{
    Join, OffsetError, OffsetUnsupported, PastEnd, TopologyCause, direct, offset_faces,
    offset_faces_with,
};
use scx_planar::{Region, Segment};

const DEPTH: f64 = 11.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace))
}

/// The section extruded [`DEPTH`] square to it, from a frame turned against every axis or from
/// the plain one.
fn prism(pts: &[[f64; 2]], turned: bool) -> (Brep, Frame) {
    let at = if turned {
        let z = Vec3::new(2.0, -3.0, 6.0) / 7.0;
        Frame::new(
            Point3::new(4.0, 1.0, -2.0),
            z,
            Vec3::new(3.0, 6.0, 2.0) / 7.0,
        )
    } else {
        Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X)
    }
    .unwrap();
    let next = pts.iter().cycle().skip(1);
    let sides = pts
        .iter()
        .zip(next)
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])));
    let region = Region::new(sides.collect(), vec![], Document::default().resolution()).unwrap();
    let made = with_cx(Proofs::Prove, |cx| {
        scx_make::extrude(&region, &at, Span::new(mm(0.0), mm(DEPTH)), cx)
    });
    (made.unwrap().body, at)
}

/// The side of the prism whose middle is `m` on the section.
fn side(b: &Brep, at: &Frame, m: [f64; 2]) -> FaceId {
    let p = at.origin()
        + at.x().as_vec() * m[0]
        + at.y().as_vec() * m[1]
        + at.z().as_vec() * (0.5 * DEPTH);
    let middle = |f: &scx_brep::Face<'_>| {
        let mut sum = Vec3::ZERO;
        for u in f.uses() {
            sum += u.start().point() - p;
        }
        sum.length() < 1e-6
    };
    b.faces().find(middle).unwrap().id()
}

/// `faces` moved out by `d` by both entries, in both orders and both proof modes: one volume, a
/// clean solid of as many faces as wanted, and each face of `gone` said to be used up after so far,
/// or to have ended short of its own plane having come so far.
fn moves(b: &Brep, faces: &[FaceId], d: f64, want: (f64, usize), gone: &[(FaceId, Gone)]) {
    moves_past(PastEnd::Stop, b, faces, d, want, gone);
}

/// [`moves`], with the choice past an end.
fn moves_past(
    past: PastEnd,
    b: &Brep,
    faces: &[FaceId],
    d: f64,
    want: (f64, usize),
    gone: &[(FaceId, Gone)],
) {
    let mut back = faces.to_vec();
    back.reverse();
    for ids in [faces.to_vec(), back] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for direct in [false, true] {
                let name = format!("by {d}, {ids:?}, {proofs:?}, direct {direct}");
                let (body, warnings) = with_cx(proofs, |cx| {
                    if direct {
                        direct::move_faces_with(b, &ids, Motion::Offset(mm(d)), past, cx)
                            .map(|m| (m.body, m.report.warnings))
                    } else {
                        let asks: Vec<_> = ids.iter().map(|&f| (f, mm(d))).collect();
                        offset_faces_with(b, &asks, Join::Extend, past, cx)
                            .map(|m| (m.body, m.report.warnings))
                    }
                })
                .unwrap_or_else(|e| panic!("{name}: {e}"));
                let checked =
                    with_cx(proofs, |cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
                assert!(
                    checked.is_clean() && checked.class == Class::Solid,
                    "{name}"
                );
                assert_eq!(body.faces().len(), want.1, "{name}");
                let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
                let rel = RelAccuracy::new(1e-12).unwrap();
                let v = volume(&body, rel, &mut s, &mut n, &Stop::new()).unwrap();
                assert!(
                    (v.value - want.0).abs() < 1e-8,
                    "{name}: {}",
                    v.value - want.0
                );
                let said: Vec<_> = warnings.iter().filter_map(lost).collect();
                assert_eq!(said.len(), gone.len(), "{name}: {warnings:?}");
                for &(f, how) in gone {
                    let ours = said.iter().find(|s| s.0 == f);
                    let is = ours.unwrap_or_else(|| panic!("{name}: {warnings:?}")).1;
                    let same = match (is, how) {
                        (Gone::UsedUp(a), Gone::UsedUp(b))
                        | (Gone::Short(Some(a)), Gone::Short(Some(b))) => (a - b).abs() < 1e-6,
                        (Gone::Short(None), Gone::Short(None)) => true,
                        _ => false,
                    };
                    assert!(same, "{name}: {is:?} for {how:?}");
                }
            }
        }
    }
}

/// How a face is said to be lost: used up after so far, or ended short having come so far, if
/// not carried back past where it began.
#[derive(Clone, Copy, Debug)]
enum Gone {
    UsedUp(f64),
    Short(Option<f64>),
}

fn lost(w: &Warning) -> Option<(FaceId, Gone)> {
    match (w.entity, &w.kind) {
        (Entity::Face(f), WarningKind::FaceUsedUp { after, .. }) => {
            Some((f, Gone::UsedUp(after.unwrap().mm())))
        }
        (_, WarningKind::EndedShort { lost, reached, .. }) => Some((
            lost.unwrap(),
            Gone::Short(reached.map(scx_brep::op::Mm::mm)),
        )),
        _ => None,
    }
}

/// Twice the area of a section, halved.
fn area(p: &[[f64; 2]]) -> f64 {
    let next = p.iter().cycle().skip(1);
    0.5 * p
        .iter()
        .zip(next)
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
}

/// A step: the tread at 5, the riser from there to 8 at x 15, a slant falling 1 in 2 toward the
/// riser from (13, 9), the top at 9.
const STEP: [[f64; 2]; 7] = [
    [0.0, 0.0],
    [21.0, 0.0],
    [21.0, 5.0],
    [15.0, 5.0],
    [15.0, 8.0],
    [13.0, 9.0],
    [0.0, 9.0],
];

/// Tread and riser out by `d`: the riser at `15 + d` runs from `5 + d` to where the slant is there,
/// `8 - d / 2`, so it is `3 - 3 d / 2` high and gone at 2. Past that the tread meets the slant,
/// at `x = 31 - 2 (5 + d)`, `6 - 2 d` out from where the riser stood and so short of what was asked
/// of it.
#[test]
fn a_riser_used_up_between_its_tread_and_a_slant_goes() {
    for (turned, nets) in [(false, false), (true, false), (true, true)] {
        let (b, at) = prism(&STEP, turned);
        let b = if nets {
            scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
        } else {
            b
        };
        let (tread, riser) = (side(&b, &at, [18.0, 5.0]), side(&b, &at, [15.0, 6.5]));
        for d in [1.0, 1.99, 2.0, 2.01, 2.4, 3.5] {
            let y = 5.0 + d;
            let (mut end, mut gone) = (STEP.to_vec(), vec![]);
            end[2][1] = y;
            if d < 2.0 {
                end[3] = [15.0 + d, y];
                end[4] = [15.0 + d, 8.0 - 0.5 * d];
            } else {
                end[3] = [31.0 - 2.0 * y, y];
                end.remove(4);
                gone.push((
                    riser,
                    if d > 2.0 {
                        Gone::Short((d < 3.0).then_some(6.0 - 2.0 * d))
                    } else {
                        Gone::UsedUp(2.0)
                    },
                ));
            }
            let want = (area(&end) * DEPTH, end.len() + 2);
            moves(&b, &[tread, riser], d, want, &gone);
        }
    }
}

/// Inward nothing closes: the riser grows.
#[test]
fn the_same_step_moved_in_keeps_its_riser() {
    let (b, at) = prism(&STEP, false);
    let (tread, riser) = (side(&b, &at, [18.0, 5.0]), side(&b, &at, [15.0, 6.5]));
    let mut end = STEP.to_vec();
    (end[2], end[3], end[4]) = ([21.0, 4.0], [14.0, 4.0], [14.0, 8.5]);
    moves(&b, &[tread, riser], -1.0, (area(&end) * DEPTH, 9), &[]);
}

/// Where the lines through two sides of `p` meet, each side the one from its corner of that number
/// to the next, moved out by its distance.
fn meet(p: &[[f64; 2]], a: (usize, f64), b: (usize, f64)) -> [f64; 2] {
    let line = |(i, by): (usize, f64)| {
        let (s, e) = (p[i], p[(i + 1) % p.len()]);
        let l = hypot(e[0] - s[0], e[1] - s[1]);
        let n = [(e[1] - s[1]) / l, (s[0] - e[0]) / l];
        (n, n[0] * s[0] + n[1] * s[1] + by)
    };
    let ((m, c), (n, d)) = (line(a), line(b));
    let k = m[0] * n[1] - m[1] * n[0];
    [(c * n[1] - d * m[1]) / k, (m[0] * d - n[0] * c) / k]
}

/// An arm bent over (row `PF10139`), its end at x 0 between two sides that close on each other.
const BENT: [[f64; 2]; 9] = [
    [0.0, 0.0],
    [23.0, 0.0],
    [23.0, 6.0],
    [18.468, 6.378],
    [9.524, 14.088],
    [9.219, 14.037],
    [8.89, 13.233],
    [8.0, 7.0],
    [0.0, 6.0],
];

/// The arm's under and upper sides in, and its shoulder too: the sides between go one after the
/// other, the arm's end and then its upper side, which was moved itself, and the outline is the one
/// the sides left make.
#[test]
fn sides_that_close_in_turn_between_moved_ones_all_go() {
    const D: f64 = 5.5393;
    let (b, at) = prism(&BENT, false);
    let mid = |i: usize| {
        let (p, q) = (BENT[i], BENT[(i + 1) % 9]);
        side(&b, &at, [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])])
    };
    // How far in the upper side has come where the sides over it meet.
    let come = |p: [f64; 2]| {
        let (s, l) = (BENT[8], hypot(8.0, 1.0));
        Gone::Short(Some(((p[0] - s[0]) * 1.0 - (p[1] - s[1]) * 8.0) / l))
    };
    let closes = |i: usize, after: f64| (mid(i), Gone::UsedUp(after));
    let side_by = |i: usize, moved: &[usize]| (i, if moved.contains(&i) { -D } else { 0.0 });
    for (moved, stay) in [
        (vec![5, 7, 0], vec![0, 1, 2, 3, 5]),
        (vec![7, 0], vec![0, 1, 2, 3, 4, 5, 6]),
    ] {
        let end: Vec<_> = (0..stay.len())
            .map(|k| {
                let before = stay[(k + stay.len() - 1) % stay.len()];
                meet(&BENT, side_by(before, &moved), side_by(stay[k], &moved))
            })
            .collect();
        let mut gone = vec![(mid(7), come(end[0])), closes(8, 2.988_371_918_330)];
        if moved.len() == 3 {
            gone.extend([closes(4, 0.262_965_788_010), closes(6, 2.057_407_543_546)]);
        }
        let faces: Vec<_> = moved.iter().map(|&i| mid(i)).collect();
        moves(&b, &faces, -D, (area(&end) * DEPTH, end.len() + 2), &gone);
    }
}

/// A step on either side, treads and risers out together: both risers go at 2, and past there each
/// tread meets its slant.
#[test]
fn two_risers_used_up_at_one_distance_both_go() {
    let both = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 5.0],
        [20.0, 5.0],
        [20.0, 8.0],
        [18.0, 9.0],
        [12.0, 9.0],
        [10.0, 8.0],
        [10.0, 5.0],
        [0.0, 5.0],
    ];
    let (b, at) = prism(&both, true);
    let risers = [[20.0, 6.5], [10.0, 6.5]].map(|m| side(&b, &at, m));
    let treads = [[25.0, 5.0], [5.0, 5.0]].map(|m| side(&b, &at, m));
    let faces = [treads[0], risers[0], risers[1], treads[1]];
    for d in [2.0, 2.4] {
        let y = 5.0 + d;
        let end = [
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, y],
            [26.0 - 2.0 * d, y],
            [18.0, 9.0],
            [12.0, 9.0],
            [4.0 + 2.0 * d, y],
            [0.0, y],
        ];
        let how = if d > 2.0 {
            Gone::Short(Some(6.0 - 2.0 * d))
        } else {
            Gone::UsedUp(2.0)
        };
        let gone = risers.map(|r| (r, how));
        moves(&b, &faces, d, (area(&end) * DEPTH, 10), &gone);
    }
}

/// A bore through the top beside the riser: the top has a second loop, and the riser goes all the
/// same.
#[test]
fn a_riser_used_up_beside_a_bore_goes() {
    let (b, at) = prism(&STEP, false);
    let (tread, riser) = (side(&b, &at, [18.0, 5.0]), side(&b, &at, [15.0, 6.5]));
    let down = Frame::new(Point3::new(5.0, -5.0, 5.5), Vec3::Y, Vec3::X).unwrap();
    let bored = with_cx(Proofs::Prove, |cx| {
        let tool = scx_make::cylinder(&down, mm(1.0), mm(40.0), cx)
            .unwrap()
            .body;
        scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
    });
    let y = 5.0 + 2.4;
    let mut end = STEP.to_vec();
    (end[2], end[3]) = ([21.0, y], [31.0 - 2.0 * y, y]);
    end.remove(4);
    let v = area(&end) * DEPTH - core::f64::consts::PI * 9.0;
    let short = Gone::Short(Some(6.0 - 2.0 * 2.4));
    moves(
        &bored.unwrap().body,
        &[tread, riser],
        2.4,
        (v, 9),
        &[(riser, short)],
    );
}

/// The floor beside a post raised past the post's top with the wall between moved too: the wall
/// would stand turned round between two faces that look one way. Refused, the wall named, though a
/// slant on the way closes first.
#[test]
fn a_wall_that_would_turn_round_between_two_levels_is_refused_by_name() {
    let post = [
        [0.0, 0.0],
        [24.0, 0.0],
        [24.0, 12.7],
        [15.0, 12.7],
        [15.0, 8.8],
        [9.7, 8.8],
        [9.0, 8.5],
        [9.0, 5.8],
        [3.0, 5.8],
        [3.0, 0.0],
    ];
    let post = &post[1..];
    let (b, at) = prism(post, false);
    let [wall, floor, slant] =
        [[15.0, 10.75], [12.35, 8.8], [9.35, 8.65]].map(|m| side(&b, &at, m));
    for ids in [[wall, floor, slant], [slant, floor, wall]] {
        for direct in [false, true] {
            let e = with_cx(Proofs::Prove, |cx| {
                if direct {
                    direct::move_faces(&b, &ids, Motion::Offset(mm(4.4)), cx).map(|m| m.body)
                } else {
                    let asks: Vec<_> = ids.iter().map(|&f| (f, mm(4.4))).collect();
                    offset_faces(&b, &asks, Join::Extend, cx).map(|m| m.body)
                }
            })
            .unwrap_err();
            let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces, cause }) = e
            else {
                panic!("{e:?}")
            };
            assert_eq!(faces.first(), Some(&wall));
            let named = GapCause::FaceCloses { face: wall };
            assert_eq!(cause, Some(TopologyCause::Gap(named)));
        }
    }
}

/// The riser closes and is not itself moved: the tread climbs to its top at 3 and past there meets
/// the slant. A bore far from it leaves all of that as it is, though its wall is curved.
#[test]
fn a_riser_that_stays_closes_the_same_with_a_bore_far_from_it() {
    let (plain, at) = prism(&STEP, false);
    let down = Frame::new(Point3::new(3.0, -5.0, 2.5), Vec3::Y, Vec3::X).unwrap();
    let bored = with_cx(Proofs::Prove, |cx| {
        let tool = scx_make::cylinder(&down, mm(1.0), mm(40.0), cx).unwrap();
        scx_boolean::boolean(&plain, &tool.body, scx_boolean::BooleanOp::Subtract, cx)
    });
    let bored = bored.unwrap().body;
    for (b, less, more) in [(&plain, 0.0, 0), (&bored, core::f64::consts::PI * 9.0, 1)] {
        let (tread, riser) = (side(b, &at, [18.0, 5.0]), side(b, &at, [15.0, 6.5]));
        for d in [2.4, 3.0, 3.5] {
            let y = 5.0 + d;
            let (mut end, mut gone) = (STEP.to_vec(), vec![]);
            (end[2], end[3]) = ([21.0, y], [15.0, y]);
            if d >= 3.0 {
                end[3] = [31.0 - 2.0 * y, y];
                end.remove(4);
                gone.push((riser, Gone::UsedUp(3.0)));
            }
            let want = (area(&end) * DEPTH - less, end.len() + 2 + more);
            if d > 3.0 {
                // The tread stops on the plane of the riser, run on over its top: the gap between that and the slant stays,
                // as high as the tread has gone on and twice as wide. A saved feature closes it.
                moves_past(PastEnd::AsBefore, b, &[tread], d, want, &gone);
                let gap = (d - 3.0) * (d - 3.0) * DEPTH;
                // `StoppedAtEnd` names the riser, whose plane is the gap's far wall now, so it is not said to be used up.
                moves(b, &[tread], d, (want.0 - gap, want.1 + 1), &[]);
                continue;
            }
            moves(b, &[tread], d, want, &gone);
        }
    }
}

/// The work both entries say, reading, steps, deletion and finishing, is what they need: at that
/// limit the move is made the same, and at every smaller one it is a spent budget, never a body and
/// never a refusal of the geometry.
#[test]
fn the_steps_and_the_deletion_are_on_one_budget() {
    let (b, at) = prism(&STEP, false);
    let ids = [side(&b, &at, [18.0, 5.0]), side(&b, &at, [15.0, 6.5])];
    let doc = Document::default();
    for direct in [false, true] {
        for d in [2.0, 2.4] {
            let moved = |limit: Option<u64>| {
                let settings = limit.map_or_else(Settings::new, |n| Settings::new().with_budget(n));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                if direct {
                    direct::move_faces(&b, &ids, Motion::Offset(mm(d)), &mut cx)
                        .map(|m| m.report.work)
                } else {
                    let asks = ids.map(|f| (f, mm(d)));
                    offset_faces(&b, &asks, Join::Extend, &mut cx).map(|m| m.report.work)
                }
            };
            let full = moved(None).unwrap();
            assert_eq!(moved(Some(full)), Ok(full), "{direct} {d}");
            for limit in (0..full).rev().step_by(9).chain([0]) {
                let e = moved(Some(limit)).expect_err("a body over its limit");
                let spent = e.kind() == scx_num::error::ErrorKind::Exhausted;
                assert!(spent, "{direct} {d}, {limit} of {full}: {e:?}");
            }
        }
    }
}
