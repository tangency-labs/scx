// Written for solidcorex. Apache-2.0.
//! Offset Face to where the result touches itself (row PF9027). Two blocks that overlap at a corner,
//! as a body worn thin and as a room in a block whose walls come in: moved by 1 the two parts meet in
//! one line, or in one point. A line is refused by the two edges that come to it, whichever route
//! finds it; a point is kept and said. By hand: a side `w` wide is `w - 2 d` wide after.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, OffsetUnsupported, TopologyCause, offset_faces};

type Sides = [[f64; 2]; 3];

/// The corner block, and one that overlaps it in 2 x 2 up its corner edge, shorter than it is.
const LINE: [Sides; 2] = [
    [[4., 14.], [4., 14.], [4., 14.]],
    [[12., 20.], [12., 20.], [6., 12.]],
];
/// The same with the second block past the corner itself.
const POINT: [Sides; 2] = [
    [[4., 14.], [4., 14.], [4., 14.]],
    [[12., 20.], [12., 20.], [12., 20.]],
];

fn run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(s: Sides, cx: &mut Cx<'_>) -> Brep {
    let at = Frame::new(Point3::new(s[0][0], s[1][0], s[2][0]), Vec3::Z, Vec3::X).unwrap();
    let size = s.map(|[lo, hi]| Length::from_mm(hi - lo));
    scx_make::block(&at, size, cx).unwrap().body
}

/// The two blocks as one body, or as a room in a block of 24.
fn start(two: [Sides; 2], room: bool, cx: &mut Cx<'_>) -> Brep {
    let [a, b] = two.map(|s| block(s, cx));
    let both = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
    if !room {
        return both;
    }
    let whole = block([[0., 24.]; 3], cx);
    boolean(&whole, &both, BooleanOp::Subtract, cx)
        .unwrap()
        .body
}

/// Every face moved so that the two blocks' sides come in by `d`.
fn moved(b: &Brep, room: bool, d: f64, cx: &mut Cx<'_>) -> Result<Done<Offset>, OffsetError> {
    let by = Length::from_mm(if room { d } else { -d });
    let asks: Vec<_> = b.faces().map(|f| (f.id(), by)).collect();
    offset_faces(b, &asks, Join::Extend, cx)
}

/// The body's volume with the two blocks' sides in by `d`.
fn want(two: [Sides; 2], room: bool, d: f64) -> f64 {
    let size = |s: Sides| s.iter().map(|[lo, hi]| hi - lo - 2. * d).product::<f64>();
    let both: Sides = [0, 1, 2].map(|i| {
        [
            two[0][i][0].max(two[1][i][0]),
            two[0][i][1].min(two[1][i][1]),
        ]
    });
    let shared = if both.iter().all(|[lo, hi]| hi - lo > 2. * d) {
        size(both)
    } else {
        0.
    };
    let left = size(two[0]) + size(two[1]) - shared;
    if room {
        [24. + 2. * d; 3].iter().product::<f64>() - left
    } else {
        left
    }
}

fn volume(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    scx_mass::volume(b, acc, cx.scratch, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .value
}

/// Where `e` stands across z, for an upright edge.
fn upright(b: &Brep, e: EdgeId) -> [f64; 2] {
    let e = b.edge(e).unwrap();
    let (p, q) = (e.start().point(), e.end().point());
    assert!((p.x - q.x).abs() < 1e-12 && (p.y - q.y).abs() < 1e-12);
    [p.x, p.y]
}

#[test]
fn two_parts_that_come_to_meet_in_a_line_are_refused_by_its_two_edges() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for room in [false, true] {
            run(proofs, |cx| {
                let b = start(LINE, room, cx);
                for d in [1., 1. - 1e-6, 1. + 1e-6] {
                    let refused = moved(&b, room, d, cx).unwrap_err();
                    let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                        faces,
                        cause: Some(TopologyCause::EdgesMeet { edges }),
                    }) = refused
                    else {
                        panic!("{room} {d}: {refused:?}");
                    };
                    let mut at: Vec<_> = edges.iter().map(|e| upright(&b, e.unwrap())).collect();
                    at.sort_by(|p, q| p[0].total_cmp(&q[0]));
                    assert_eq!(at, [[12., 14.], [14., 12.]], "{room} {d}");
                    assert_eq!(faces.len(), 4);
                }
            });
        }
    }
}

/// Three blocks whose walls come to one line where neither pair of them had an edge before: the same name, by
/// the faces round the line.
#[test]
fn a_line_between_walls_that_shared_no_edge_has_the_same_name() {
    let three: [Sides; 3] = [
        [[5., 15.], [4., 14.], [4., 14.]],
        [[4., 14.], [4., 12.], [5., 13.]],
        [[4., 13.], [6., 16.], [3., 11.]],
    ];
    run(Proofs::Prove, |cx| {
        let [a, b, c] = three.map(|s| block(s, cx));
        let two = boolean(&a, &b, BooleanOp::Union, cx).unwrap().body;
        let all = boolean(&two, &c, BooleanOp::Union, cx).unwrap().body;
        let refused = moved(&all, false, 3., cx).unwrap_err();
        let OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces,
            cause: Some(TopologyCause::EdgesMeet { edges }),
        }) = refused
        else {
            panic!("{refused:?}");
        };
        assert_eq!(edges, [None; 2]);
        assert_eq!(faces.len(), 4);
    });
}

#[test]
fn short_of_the_line_and_past_it_the_body_builds() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for room in [false, true] {
            run(proofs, |cx| {
                let b = start(LINE, room, cx);
                for d in [0.5, 0.9, 0.999, 1.001, 1.1, 1.5] {
                    let done =
                        moved(&b, room, d, cx).unwrap_or_else(|e| panic!("{room} {d}: {e:?}"));
                    let v = volume(&done.body, cx);
                    let truth = want(LINE, room, d);
                    assert!((v - truth).abs() < 1e-8, "{room} {d}: {v} for {truth}");
                    let full = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
                    assert!(full.is_clean(), "{room} {d}: {full:?}");
                }
            });
        }
    }
}

#[test]
fn two_parts_that_come_to_meet_in_a_point_stay_and_say_so() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for room in [false, true] {
            run(proofs, |cx| {
                let b = start(POINT, room, cx);
                for (d, met) in [(0.9, false), (1., true), (1.1, false)] {
                    let done =
                        moved(&b, room, d, cx).unwrap_or_else(|e| panic!("{room} {d}: {e:?}"));
                    let v = volume(&done.body, cx);
                    let truth = want(POINT, room, d);
                    assert!((v - truth).abs() < 1e-8, "{room} {d}: {v} for {truth}");
                    let said: Vec<_> = (done.report.warnings.iter())
                        .filter_map(|w| match (w.entity, w.kind) {
                            (Entity::Vertex(_), WarningKind::Pinched { at }) => {
                                Some(at.map(scx_brep::op::Mm::mm))
                            }
                            _ => None,
                        })
                        .collect();
                    let at = if met { vec![[13.; 3]] } else { vec![] };
                    assert_eq!(said, at, "{room} {d}");
                }
            });
        }
    }
}

/// The second block's part of the line is `w` long, a little over the zone: the two edges have the same two ends
/// and are one, as long ones are. Moved by less, the block is `w` thick beside the first, and its edges of
/// that length share a vertex with their neighbours and no more: that builds.
#[test]
fn two_edges_a_hair_long_with_the_same_ends_are_one() {
    for w in [1.01e-5, 1.5e-5, 1.99e-5, 2.01e-5, 5e-5] {
        for room in [false, true] {
            run(Proofs::Prove, |cx| {
                let two = |d: f64| [LINE[0], [LINE[1][0], LINE[1][1], [6., 6. + 2. * d + w]]];
                let b = start(two(1.), room, cx);
                let refused = moved(&b, room, 1., cx).unwrap_err();
                assert!(meets(&refused), "{room} {w}: {refused:?}");
                let b = start(two(0.9), room, cx);
                let done = moved(&b, room, 0.9, cx).unwrap_or_else(|e| panic!("{room} {w}: {e:?}"));
                let (v, truth) = (volume(&done.body, cx), want(two(0.9), room, 0.9));
                assert!((v - truth).abs() < 1e-8, "{room} {w}: {v} for {truth}");
                clean(&done.body, cx);
            });
        }
    }
}

fn meets(e: &OffsetError) -> bool {
    matches!(
        e,
        OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            cause: Some(TopologyCause::EdgesMeet { .. }),
            ..
        })
    )
}

fn clean(b: &Brep, cx: &mut Cx<'_>) {
    let full = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(full.is_clean(), "{full:?}");
}

/// The face of `b` square to axis `k` at `x`.
fn face(b: &Brep, k: usize, x: f64) -> FaceId {
    let on = |f: &scx_brep::Face<'_>| {
        f.uses().all(|u| {
            let p = u.start().point();
            ([p.x, p.y, p.z][k] - x).abs() < 1e-9
        })
    };
    b.faces().find(on).unwrap().id()
}

/// A pocket's floor comes level with a tunnel beside it: they share a stretch of the tunnel's edge, whose ends
/// lie past the pocket's, and the body is sound. Then the tunnel's end comes level with the pocket's side:
/// two corners are in one place that were not before, and the line is held twice.
#[test]
fn a_shared_stretch_is_held_twice_once_its_ends_meet() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for end in [31., 32.] {
            run(proofs, |cx| {
                let whole = block([[0., 60.], [0., 50.], [0., 20.]], cx);
                let pocket = block([[20., 30.], [20., 30.], [5., 30.]], cx);
                let tunnel = block([[30., 40.], [-1., end], [1., 3.]], cx);
                let cut = boolean(&whole, &pocket, BooleanOp::Subtract, cx).unwrap();
                let b = boolean(&cut.body, &tunnel, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
                let mm = Length::from_mm;
                let floor = (face(&b, 2, 5.), mm(-2.));
                let beside = done(offset_faces(&b, &[floor], Join::Extend, cx));
                assert!((volume(&beside, cx) - (58300. - 20. * end)).abs() < 1e-7);
                clean(&beside, cx);
                let last = |b: &Brep| (face(b, 1, end), mm(end - 30.));
                let then = offset_faces(&beside, &[last(&beside)], Join::Extend, cx);
                let once = offset_faces(&b, &[floor, last(&b)], Join::Extend, cx);
                for made in [then, once] {
                    let refused = made.map(|d| volume(&d.body, cx)).unwrap_err();
                    assert!(meets(&refused), "{end}: {refused:?}");
                }
            });
        }
    }
}

fn done(made: Result<Done<Offset>, OffsetError>) -> Brep {
    made.unwrap().body
}
