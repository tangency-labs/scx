// Written for solidcorex. Apache-2.0.
//! What the faces of a part lead to where a blend runs past an opening (tangency-labs/scx#3475). The
//! opening parts the face it is cut through, and it is filled for the blend and cut again after it:
//! each piece of the face leads to what is left of it and to no other, and so does the opening's wall.
//!
//! The block is 70 x 25 x 15 with upright openings through its front face (`y = 0`), which part the
//! upper front edge (`z = 15`), the lower one and the front face alike.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::Blended;
use scx_brep::{Brep, EdgeId, FaceId, Origin};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{block, cut, cylinder, edge_at, face_area, frame, mm, p3, with_cx};
use crate::unpicked_edge_names::{Ask, MODES, SEAMS, blended, bored, half, pieces, right_first};

/// How far round from the bore's middle the front face meets it: `y = 0` is below its axis by 2 of 5.
fn past() -> f64 {
    fmath::asin(0.4)
}

/// The face of `b` that `p` lies inside, away from its edges.
fn face_at(b: &Brep, p: [f64; 3]) -> FaceId {
    let (mut budget, stop) = (Budget::new(1 << 20), Stop::new());
    let mut on = b
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| scx_bodyq::face_interior(b, *f, p3(p), &mut budget, &stop).unwrap());
    let face = on.next().unwrap_or_else(|| panic!("no face at {p:?}"));
    assert_eq!(on.next(), None, "two faces at {p:?}");
    face
}

/// That each face of `b` leads to what is left of it and to nothing else, and nothing else leads there.
/// `at` has a point inside each face of `b` that is inside what is left of it too, with the area left
/// where it is worked out by hand, to `near`. Every edge and vertex that names a face of `b` lies on what is left
/// of that one.
fn themselves(case: &str, b: &Brep, done: &Blended, near: f64, at: &[([f64; 3], Option<f64>)]) {
    let (out, changes) = (&done.done.body, &done.done.changes);
    assert_eq!(at.len(), b.faces().count(), "{case}: every face told of");
    let k = &changes.faces;
    assert!(k.merged.is_empty(), "{case}: {:?}", k.merged);
    assert!(k.split.is_empty(), "{case}: {:?}", k.split);
    let mut left = Vec::new();
    for (p, area) in at {
        let (was, now) = (face_at(b, *p), face_at(out, *p));
        left.push(now);
        assert_eq!(k.kept(was), [now], "{case}: where {p:?} leads");
        if let Some(origins) = k.origins(now) {
            assert_eq!(origins.as_slice(), [Origin::Face(was)], "{case}: {p:?}");
        }
        if let Some(want) = area {
            let is = face_area(out.face(now).unwrap());
            assert!((is - want).abs() < near, "{case}: {p:?} {is}, not {want}");
        }
    }
    // the blend's own faces, and where it ends on a flat one, come from no face
    for f in out
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| !left.contains(f))
    {
        let origins = k.origins(f).unwrap();
        let of_face = |o: &Origin| matches!(o, Origin::Face(_));
        assert!(!origins.iter().any(of_face), "{case}: {origins:?}");
    }
    named_where_they_lie(case, done);
}

/// Every new edge and vertex that names a face of the part lies on a face that one leads to.
fn named_where_they_lie(case: &str, done: &Blended) {
    let (out, changes) = (&done.done.body, &done.done.changes);
    let on = |e: EdgeId| out.edge(e).unwrap().fins().map(|f| f.face);
    let beside = |o: &Origin, faces: &[FaceId]| match o {
        Origin::Face(f) => changes.faces.kept(*f).iter().any(|g| faces.contains(g)),
        _ => true,
    };
    for (e, origins) in &changes.edges.created {
        let faces: Vec<FaceId> = on(*e).collect();
        let all = origins.iter().all(|o| beside(o, &faces));
        assert!(all, "{case}: {e:?} on {faces:?} from {origins:?}");
    }
    for (v, origins) in &changes.vertices.created {
        let edges = out.edges().filter(|e| e.ends().contains(v));
        let faces: Vec<FaceId> = edges.flat_map(|e| on(e.id())).collect();
        let all = origins.iter().all(|o| beside(o, &faces));
        assert!(all, "{case}: {v:?} on {faces:?} from {origins:?}");
    }
}

/// The area of one side of the bore's wall, from the front to its middle: whole, or up to a blend of 8.
/// It stands `z` high over the angle, `y = 2 + 5 sin(angle)`. A chamfer leaves `z = 7 + y`, so `9 + 5
/// sin(angle)` high. A round leaves `z = 7 + sqrt(y (16 - y))`, by Simpson's rule in `t` with
/// `y = 7 sin(t)^2`, in which neither the round's upright start nor the wall's end has a root.
fn wall_side(blend: Option<bool>) -> f64 {
    let angle = FRAC_PI_2 + past();
    match blend {
        None => 15.0 * 5.0 * angle,
        Some(false) => 45.0 * angle + 5.0 * half(),
        Some(true) => {
            let n = 1000;
            let step = FRAC_PI_2 / f64::from(n);
            let high = |t: f64| {
                let s = fmath::sin(t);
                let y = 7.0 * s * s;
                let turn = 14.0 * s / (7.0 * (3.0 + y)).sqrt();
                (7.0 + s * (7.0 * (16.0 - y)).sqrt()) * 5.0 * turn
            };
            let weight = |i: i32| match i {
                0 => 1.0,
                i if i == n => 1.0,
                i => f64::from(2 + 2 * (i % 2)),
            };
            let sum: f64 = (0..=n).map(|i| weight(i) * high(f64::from(i) * step)).sum();
            sum * step / 3.0
        }
    }
}

/// Points inside the block's five other faces, the blend at the height `z`.
fn others(z: f64) -> [([f64; 3], Option<f64>); 5] {
    [
        ([35.0, 20.0, z], None),
        ([35.0, 20.0, 15.0 - z], None),
        ([35.0, 25.0, 7.0], None),
        ([0.0, 15.0, 7.0], None),
        ([70.0, 15.0, 7.0], None),
    ]
}

/// The block of the issue: both pieces of the upper front edge blended, or one of them, or of the lower
/// one, by a chamfer or a round. The left front face, the right one and the bore's wall each lead to what
/// is left of them, whichever piece was made first and wherever the bore's seam lies.
#[test]
fn a_face_an_opening_parts_keeps_its_name_piece_by_piece() {
    let half = half();
    for (first, seam) in [false, true]
        .into_iter()
        .flat_map(|f| SEAMS.map(|s| (f, s)))
    {
        let body = bored(&[20.0], seam);
        let body = if first {
            right_first(&body, 20.0)
        } else {
            body
        };
        for (round, z) in [(false, 15.0), (false, 0.0), (true, 15.0)] {
            // the rounds with the seam inside the block and outside it
            if round && ![FRAC_PI_2, -FRAC_PI_2].contains(&seam) {
                continue;
            }
            let ask: Ask = if round { round_ask } else { chamfer_ask };
            let [left, right] = [[8.0, 0.0, z], [47.0, 0.0, z]].map(|p| edge_at(&body, p));
            for picks in [
                vec![left, right],
                vec![right, left],
                vec![left],
                vec![right],
            ] {
                for proofs in MODES {
                    let case = format!("{first} seam {seam} {round} z {z} {picks:?} {proofs:?}");
                    let done = blended(&case, &body, &[ask(picks.clone(), 8.0)], proofs);
                    let of = |e: EdgeId| picks.contains(&e).then_some(round);
                    let high = |e: EdgeId| if picks.contains(&e) { 7.0 } else { 15.0 };
                    // near the height the blend doesn't reach
                    let low = (z - 12.0).abs();
                    // a point of the wall off every seam
                    let on = [
                        20.0 + 5.0 * fmath::cos(1.0),
                        2.0 + 5.0 * fmath::sin(1.0),
                        low,
                    ];
                    let mut at = others(z).to_vec();
                    at.extend([
                        ([8.0, 0.0, low], Some((20.0 - half) * high(left))),
                        ([47.0, 0.0, low], Some((50.0 - half) * high(right))),
                        (on, Some(wall_side(of(left)) + wall_side(of(right)))),
                    ]);
                    // the round meets the wall in a fitted curve under 30 long, within 1e-5 of both
                    let near = if round { 3e-4 } else { 1e-6 };
                    themselves(&case, &body, &done, near, &at);
                }
            }
        }
    }
}

/// Two bores, so three front faces and two walls; the bores in either order, and all three pieces picked,
/// the outer two or the middle one.
#[test]
fn a_face_two_openings_part_keeps_its_name_piece_by_piece() {
    let half = half();
    let ends = [
        [0.0, 20.0 - half],
        [20.0 + half, 45.0 - half],
        [45.0 + half, 70.0],
    ];
    for (order, first) in [[20.0, 45.0], [45.0, 20.0]]
        .into_iter()
        .flat_map(|o| [None, Some(20.0), Some(45.0)].map(|f| (o, f)))
    {
        for seam in [0.0, FRAC_PI_2] {
            let body = bored(&order, seam);
            let body = first.map_or_else(|| body.clone(), |x| right_first(&body, x));
            let all = pieces(&body);
            for picked in [&[0, 1, 2][..], &[0, 2], &[1]] {
                for proofs in MODES {
                    let case = format!("{order:?} {first:?} seam {seam} {picked:?} {proofs:?}");
                    let picks = all.iter().enumerate();
                    let picks = picks.filter(|(i, _)| picked.contains(i)).map(|x| *x.1);
                    let done = blended(&case, &body, &[chamfer_ask(picks.collect(), 8.0)], proofs);
                    let mut at = others(15.0).to_vec();
                    for (i, [a, b]) in ends.into_iter().enumerate() {
                        let high = if picked.contains(&i) { 7.0 } else { 15.0 };
                        at.push(([0.5 * (a + b), 0.0, 3.0], Some((b - a) * high)));
                    }
                    for (i, x) in [20.0, 45.0].into_iter().enumerate() {
                        let side = |i: usize| wall_side(picked.contains(&i).then_some(false));
                        let (c, s) = (fmath::cos(1.0), fmath::sin(1.0));
                        let on = [x + 5.0 * c, 2.0 + 5.0 * s, 3.0];
                        at.push((on, Some(side(i) + side(i + 1))));
                    }
                    themselves(&case, &body, &done, 1e-6, &at);
                }
            }
        }
    }
}

/// A block four times as high, which the filling does not reach the bottom of, and a bore that ends in
/// it: the lower part of the wall stays as it is and the upper part is cut again, the two are one wall
/// still, and the bore's floor leads to itself. Over the floor the front is one face.
#[test]
fn a_wall_filled_part_of_the_way_keeps_its_name() {
    let half = half();
    // the floor's part of the bore's circle, past the front's chord 2 before its axis
    let floor = 25.0 * (FRAC_PI_2 + past()) + 2.0 * half;
    for seam in SEAMS {
        for (from, deep) in [(-60.0, 60.0), (-20.0, 35.0), (3.0, 12.0)] {
            let to = [fmath::cos(seam), fmath::sin(seam), 0.0];
            let on = frame([20.0, 2.0, from], [0.0, 0.0, 1.0], to);
            let bore = with_cx(|cx| scx_make::cylinder(&on, mm(5.0), mm(90.0), cx).unwrap().body);
            let body = cut(&block([0.0, 0.0, -45.0], [70.0, 25.0, 60.0]), &bore);
            let through = from < -45.0;
            let body = if through {
                right_first(&body, 20.0)
            } else {
                body
            };
            let picks = pieces(&body);
            assert_eq!(picks.len(), 2);
            for proofs in MODES {
                let case = format!("seam {seam} from {from} {proofs:?}");
                let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
                let on = [
                    20.0 + 5.0 * fmath::cos(1.0),
                    2.0 + 5.0 * fmath::sin(1.0),
                    5.0,
                ];
                // the wall down to 0, and what of it is below or not there
                let turn = 5.0 * (PI + 2.0 * past());
                let wall = 2.0 * wall_side(Some(false)) + (deep - 15.0) * turn;
                let mut at = vec![
                    ([35.0, 20.0, 15.0], None),
                    (
                        [35.0, 20.0, -45.0],
                        Some(1750.0 - if through { floor } else { 0.0 }),
                    ),
                    ([35.0, 25.0, 3.0], Some(4200.0)),
                    ([0.0, 15.0, 3.0], Some(1468.0)),
                    ([70.0, 15.0, 3.0], Some(1468.0)),
                    (on, Some(wall)),
                ];
                let high = 7.0 - f64::max(from, -45.0);
                if through {
                    at.push(([8.0, 0.0, 5.0], Some((20.0 - half) * high)));
                    at.push(([47.0, 0.0, 5.0], Some((50.0 - half) * high)));
                } else {
                    at.push(([8.0, 0.0, 5.0], Some(70.0 * 52.0 - 2.0 * half * high)));
                    at.push(([20.0, 3.0, from], Some(floor)));
                }
                themselves(&case, &body, &done, 1e-6, &at);
            }
        }
    }
}

/// A square slot has three walls, one of them level with no other: each leads to what is left of it.
#[test]
fn each_wall_of_a_slot_keeps_its_name() {
    let body = cut(
        &block([0.0; 3], [70.0, 25.0, 15.0]),
        &block([15.0, -5.0, -5.0], [10.0, 12.0, 25.0]),
    );
    let picks = pieces(&body);
    assert_eq!(picks.len(), 2);
    for proofs in MODES {
        let case = format!("{proofs:?}");
        let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
        let mut at = others(15.0).to_vec();
        at.extend([
            ([8.0, 0.0, 3.0], Some(15.0 * 7.0)),
            ([47.0, 0.0, 3.0], Some(45.0 * 7.0)),
            // 7 high at the front, 14 at its back
            ([15.0, 3.0, 3.0], Some(7.0 * 10.5)),
            ([25.0, 3.0, 3.0], Some(7.0 * 10.5)),
            ([20.0, 7.0, 3.0], Some(10.0 * 14.0)),
        ]);
        themselves(&case, &body, &done, 1e-6, &at);
    }
}

/// A notch in the lower front edge, 10 high, under the piece on the left: the chamfer, whose foot is at a
/// height of 7, cuts that front face in two. Both come from it, and none from the one past the bore.
#[test]
fn a_face_the_blend_cuts_in_two_leads_to_both() {
    let half = half();
    for seam in SEAMS {
        let body = cut(
            &bored(&[20.0], seam),
            &block([5.0, -5.0, -5.0], [4.0, 6.0, 15.0]),
        );
        let picks = pieces(&body);
        assert_eq!(picks.len(), 2);
        for proofs in MODES {
            let case = format!("seam {seam} {proofs:?}");
            let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
            let (out, k) = (&done.done.body, &done.done.changes.faces);
            let was = face_at(&body, [2.0, 0.0, 3.0]);
            assert_eq!(was, face_at(&body, [12.0, 0.0, 3.0]));
            let now = [[2.0, 0.0, 3.0], [12.0, 0.0, 3.0]].map(|p| face_at(out, p));
            for (f, wide) in now.iter().zip([5.0, 11.0 - half]) {
                let is = face_area(out.face(*f).unwrap());
                assert!((is - wide * 7.0).abs() < 1e-6, "{case}: {is}");
            }
            let mut led = k.kept(was);
            led.sort_unstable();
            let mut both = now.to_vec();
            both.sort_unstable();
            assert_eq!(led, both, "{case}");
            let of = |f: FaceId| k.origins(f).map(|o| o.as_slice().to_vec());
            for f in now {
                assert!(of(f).is_none_or(|o| o == [Origin::Face(was)]), "{case}");
            }
            let split: Vec<FaceId> = k.split.iter().map(|s| s.from).collect();
            assert_eq!((split, k.merged.len()), (vec![was], 0), "{case}");
            for p in [
                [47.0, 0.0, 3.0],
                [
                    20.0 + 5.0 * fmath::cos(1.0),
                    2.0 + 5.0 * fmath::sin(1.0),
                    3.0,
                ],
            ] {
                let (was, now) = (face_at(&body, p), face_at(out, p));
                assert_eq!(k.kept(was), [now], "{case}: {p:?}");
                assert!(of(now).is_none_or(|o| o == [Origin::Face(was)]), "{case}");
            }
            named_where_they_lie(&case, &done);
        }
    }
}

/// A bore that narrows upwards, and one that leans into the block and leaves it through the lower face,
/// so that the front face stays one: the wall is a cone, and a cylinder no plane cuts in a circle.
#[test]
fn a_tapered_and_a_leaning_wall_keep_their_names() {
    let whole = block([0.0; 3], [70.0, 25.0, 15.0]);
    let lean = 30.0_f64.to_radians();
    let (s, c) = (fmath::sin(lean), fmath::cos(lean));
    for seam in SEAMS {
        let (u, v) = (fmath::cos(seam), fmath::sin(seam));
        let on = frame([20.0, 2.0, -5.0], [0.0, 0.0, 1.0], [u, v, 0.0]);
        let radii = [mm(6.0), mm(4.0)];
        let taper = with_cx(|cx| scx_make::cone(&on, radii, mm(25.0), cx).unwrap().body);
        let on = frame(
            [20.0, 2.0 + 40.0 * s, 15.0 - 40.0 * c],
            [0.0, -s, c],
            [u, v * c, v * s],
        );
        let leaning = with_cx(|cx| scx_make::cylinder(&on, mm(5.0), mm(80.0), cx).unwrap().body);
        // where the walls are at a height of 3, at an angle of 1 round their axes
        let (cos, sin) = (fmath::cos(1.0), fmath::sin(1.0));
        let r = 6.0 - 2.0 * 8.0 / 25.0;
        let cone = [20.0 + r * cos, 2.0 + r * sin, 3.0];
        let up = (3.0 - 15.0 + 40.0 * c - 5.0 * sin * s) / c;
        let along = [
            20.0 + 5.0 * cos,
            2.0 + 40.0 * s + 5.0 * sin * c - up * s,
            3.0,
        ];
        for (tool, wall, parted) in [(taper, cone, true), (leaning, along, false)] {
            let body = cut(&whole, &tool);
            let picks = pieces(&body);
            assert_eq!(picks.len(), 2);
            for proofs in MODES {
                let case = format!("seam {seam} parted {parted} {proofs:?}");
                let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
                let mut at = others(15.0).to_vec();
                at.push(([8.0, 0.0, 3.0], None));
                if parted {
                    at.push(([47.0, 0.0, 3.0], None));
                }
                at.push((wall, None));
                themselves(&case, &body, &done, 1e-6, &at);
            }
        }
    }
}

/// A disc of radius 30 and 15 high with bites through its side, its upper rim chamfered by 8 all round:
/// the filled bites make one side of its pieces, and each piece keeps its name, and each bite's wall.
#[test]
fn the_pieces_of_a_round_side_keep_their_names() {
    let disc = cylinder([0.0; 3], [0.0, 0.0, 1.0], 30.0, 15.0);
    // half of what a bite of radius 5 about a radius of 28 takes of the side, as an angle
    let taken = fmath::acos((900.0 + 784.0 - 25.0) / (2.0 * 30.0 * 28.0)).to_degrees();
    for turns in [&[0.0_f64, 120.0, 240.0][..], &[-45.0, 0.0, 40.0], &[90.0]] {
        for seam in [0.0, FRAC_PI_2, PI] {
            let (s, c) = (fmath::sin(seam), fmath::cos(seam));
            let body = turns.iter().fold(disc.clone(), |b, t| {
                let t = t.to_radians();
                let at = [28.0 * fmath::cos(t), 28.0 * fmath::sin(t), -5.0];
                let at = frame(at, [0.0, 0.0, 1.0], [c, s, 0.0]);
                let bite =
                    with_cx(|cx| scx_make::cylinder(&at, mm(5.0), mm(30.0), cx).unwrap().body);
                cut(&b, &bite)
            });
            let round = |r: f64, turn: f64, z: f64| {
                let t = turn.to_radians();
                [r * fmath::cos(t), r * fmath::sin(t), z]
            };
            let picks = turns.iter().zip(turns.iter().cycle().skip(1));
            let sides: Vec<(f64, f64)> = picks
                .map(|(a, b)| if b > a { (*a, *b) } else { (*a, b + 360.0) })
                .collect();
            let picks: Vec<EdgeId> = sides
                .iter()
                .map(|(a, b)| edge_at(&body, round(30.0, 0.5 * (a + b) + 1.0, 15.0)))
                .collect();
            for proofs in MODES {
                let case = format!("{turns:?} seam {seam} {proofs:?}");
                let done = blended(&case, &body, &[chamfer_ask(picks.clone(), 8.0)], proofs);
                let mut at = vec![([1.0, 1.0, 15.0], None), ([1.0, 1.0, 0.0], None)];
                for (a, b) in &sides {
                    let area = 30.0 * (b - a - 2.0 * taken).to_radians() * 7.0;
                    at.push((round(30.0, 0.5 * (a + b) + 1.0, 3.0), Some(area)));
                }
                for t in turns {
                    // on the bite's wall towards the disc's middle, off every seam
                    let [x, y, _] = round(28.0, *t, 0.0);
                    let [u, v, z] = round(5.0, t + 163.0, 3.0);
                    at.push(([x + u, y + v, z], None));
                }
                themselves(&case, &body, &done, 1e-6, &at);
            }
        }
    }
}
