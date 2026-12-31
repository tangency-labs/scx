// Written for solidcorex. Apache-2.0.
//! A straight upright edge that goes up a step, rounded or chamfered below and above it (row `PF11986`):
//! flat faces only. Each piece loses what it loses asked alone, over its own height: a chamfer `d` of a
//! corner of angle `w` takes `d^2 sin(w) / 2` of its section, a round `r` takes
//! `r^2 (cot(w / 2) - (pi - w) / 2)`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, PlanError, blend_step, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeGeom, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{common, edge_at, extrude_in, extrude_xy, frame, polygon, sound, union, vol};

/// A layer about the upright line at the origin: its corner's two sides, in degrees, and its height.
type Layer = (f64, f64, f64);

/// The layers one on another.
fn stepped(layers: &[Layer]) -> Brep {
    let mut z = 0.0;
    let mut body: Option<Brep> = None;
    for (a, b, high) in layers {
        let on = |angle: f64, far: f64| {
            let t = angle.to_radians();
            [far * fmath::cos(t), far * fmath::sin(t)]
        };
        let outline = [
            [0.0; 2],
            on(*a, 40.0),
            on(0.5 * (a + b), 50.0),
            on(*b, 40.0),
        ];
        let layer = extrude_xy(polygon(&outline), vec![], z, z + high);
        body = Some(match body {
            Some(under) => union(&under, &layer),
            None => layer,
        });
        z += high;
    }
    body.unwrap()
}

/// What a blend takes of the corners of `layers`.
fn taken(layers: &[Layer], round: bool, size: f64) -> f64 {
    let of = |(a, b, high): &Layer| {
        let w = (b - a).to_radians();
        let section = if round {
            let half = 0.5 * w;
            fmath::cos(half) / fmath::sin(half) - 0.5 * (PI - w)
        } else {
            0.5 * fmath::sin(w)
        };
        high * size * size * section
    };
    layers.iter().map(of).sum()
}

fn asked(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> (Result<Blended, InsertError>, u64) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, asks, &BlendOptions::default(), &mut cx);
    (done, scratch.charged())
}

fn blended(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Brep {
    let done = asked(body, asks, proofs).0;
    let done = done.unwrap_or_else(|e| panic!("{asks:?} {proofs:?}: {e:?}"));
    done.done.body
}

/// The edge's piece in each layer.
fn pieces(body: &Brep, layers: &[Layer]) -> Vec<EdgeId> {
    let mut z = 0.0;
    let mut out = Vec::new();
    for (.., high) in layers {
        out.push(edge_at(body, [0.0, 0.0, z + 0.45 * high]));
        z += high;
    }
    out
}

/// A narrower corner on a wider, on either side; a wider one over a narrower; one that turns about the
/// line, so that each layer stands over the other; unequal heights; and two steps.
#[test]
fn a_blend_up_a_stepped_edge_takes_each_pieces_own_corner() {
    let cases: [&[Layer]; 7] = [
        &[(0.0, 90.0, 12.0), (25.0, 90.0, 9.0)],
        &[(0.0, 90.0, 12.0), (0.0, 65.0, 9.0)],
        &[(25.0, 90.0, 12.0), (0.0, 90.0, 9.0)],
        &[(0.0, 120.0, 12.0), (30.0, 120.0, 9.0)],
        &[(0.0, 70.0, 12.0), (20.0, 90.0, 9.0)],
        &[(0.0, 90.0, 12.0), (20.0, 90.0, 7.0), (40.0, 90.0, 5.0)],
        &[(0.0, 90.0, 12.0), (20.0, 90.0, 3.0), (0.0, 90.0, 5.0)],
    ];
    for layers in cases {
        let body = stepped(layers);
        let edges = pieces(&body, layers);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (round, size) in [(true, 1.5), (false, 1.5), (true, 4.0), (false, 5.0)] {
                let case = format!("{layers:?} round {round} {size} {proofs:?}");
                let ask = if round {
                    round_ask(edges.clone(), size)
                } else {
                    chamfer_ask(edges.clone(), size)
                };
                let done = blended(&body, &[ask], proofs);
                sound(&case, &done);
                let (took, truth) = (vol(&body) - vol(&done), taken(layers, round, size));
                assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
            }
        }
    }
}

/// The two pieces asked apart and in either order, each its own size: each takes its own corner.
#[test]
fn the_pieces_of_a_stepped_edge_may_be_asked_apart() {
    let layers = [(0.0, 90.0, 12.0), (25.0, 90.0, 9.0)];
    let body = stepped(&layers);
    let edges = pieces(&body, &layers);
    let below = round_ask(vec![edges[0]], 2.0);
    let above = chamfer_ask(vec![edges[1]], 3.0);
    let truth = taken(&layers[..1], true, 2.0) + taken(&layers[1..], false, 3.0);
    for asks in [[below.clone(), above.clone()], [above, below]] {
        let done = blended(&body, &asks, Proofs::Prove);
        sound("apart", &done);
        let took = vol(&body) - vol(&done);
        assert!((took - truth).abs() < 1e-6, "{took}, not {truth}");
    }
}

/// An ask that names no edge beside the two pieces is refused by its own place, wherever it stands.
#[test]
fn an_ask_with_no_edge_beside_a_stepped_edge_is_refused() {
    let layers = [(0.0, 90.0, 12.0), (25.0, 90.0, 9.0)];
    let body = stepped(&layers);
    let both = round_ask(pieces(&body, &layers), 2.0);
    let none = round_ask(vec![], 2.0);
    for (asks, place) in [([both.clone(), none.clone()], 1), ([none, both], 0)] {
        let refused = asked(&body, &asks, Proofs::Prove).0.unwrap_err();
        assert!(
            matches!(refused, InsertError::Plan(PlanError::NoEdges { ask }) if ask == place),
            "{refused:?}"
        );
    }
}

/// The orders of `n` places.
fn orders(n: usize) -> Vec<Vec<usize>> {
    if n == 0 {
        return vec![vec![]];
    }
    let mut out = Vec::new();
    for before in orders(n - 1) {
        for at in 0..n {
            let mut one = before.clone();
            one.insert(at, n - 1);
            out.push(one);
        }
    }
    out
}

/// The corner below and above a step and one more upright of the lower block, 10 off along a wall of its,
/// so that from 5 up the chamfers of those two cross on it: each layer keeps what all of its cuts leave,
/// in whatever order the three are picked, whatever numbers the three edges have, and whichever
/// layer the union was given first.
#[test]
fn a_third_pick_beside_a_stepped_edge_is_cut_in_any_order_and_numbering() {
    let layer = |low: f64, z: f64| {
        let on = |angle: f64, far: f64| {
            let t = angle.to_radians();
            [far * fmath::cos(t), far * fmath::sin(t)]
        };
        let half = 0.5 * (90.0 - low);
        let mid = 10.0 / fmath::cos(half.to_radians()).max(0.75);
        let outline = [[0.0; 2], on(low, 10.0), on(low + half, mid), on(90.0, 10.0)];
        (extrude_xy(polygon(&outline), vec![], z, z + 10.0), outline)
    };
    let ((under, outline), (over, _)) = (layer(0.0, 0.0), layer(22.38, 10.0));
    let bodies = [union(&under, &over), union(&over, &under)];
    let at = [[0.0, 0.0, 4.5], [0.0, 0.0, 14.5], [10.0, 0.0, 4.0]];
    // the way from the third pick along its other wall
    let [x, y] = [outline[2][0] - 10.0, outline[2][1]];
    let [a, b] = [x, y].map(|v| v / (x * x + y * y).sqrt());
    for (d, known) in [(1.0, 14.614_221), (4.9, 350.887_450), (5.2, 394.756_419)] {
        let past = (2.0 * d - 10.0_f64).max(0.0);
        // the two triangles on one wall, less what they share, and the upper corner
        let sections = 0.5 * d * d * (1.0 + b + fmath::cos(22.38_f64.to_radians()))
            - past * past / (2.0 * (1.0 + (1.0 + a) / b));
        let truth = 10.0 * sections;
        assert!((truth - known).abs() < 1e-6, "{truth}");
        for (body, numbers) in bodies
            .iter()
            .flat_map(|b| orders(3).into_iter().map(move |n| (b, n)))
        {
            let (body, picks) = numbered(body, at.map(|p| edge_at(body, p)), &numbers);
            for order in orders(3) {
                let edges: Vec<EdgeId> = order.iter().map(|&i| picks[i]).collect();
                let apart = edges.iter().map(|&e| chamfer_ask(vec![e], d)).collect();
                for asks in [vec![chamfer_ask(edges, d)], apart] {
                    let case = format!("{d} {numbers:?} {order:?} {} asks", asks.len());
                    let done = blended(&body, &asks, Proofs::Sample);
                    sound(&case, &done);
                    let took = vol(&body) - vol(&done);
                    assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
                }
            }
            let done = blended(&body, &[chamfer_ask(picks.to_vec(), d)], Proofs::Prove);
            let took = vol(&body) - vol(&done);
            assert!(
                (took - truth).abs() < 1e-6,
                "{d} {numbers:?}: {took}, not {truth}"
            );
        }
    }
}

/// `body` with the three edges `on` renumbered between them, each by the number `to` gives of theirs, and
/// where they are now.
fn numbered(body: &Brep, on: [EdgeId; 3], to: &[usize]) -> (Brep, [EdgeId; 3]) {
    let now = [on[to[0]], on[to[1]], on[to[2]]];
    let mut draft = body.edit();
    let held = on.map(|e| {
        let edge = body.edge(e).unwrap();
        let mut geom = EdgeGeom::new(edge.shape().clone(), edge.ends());
        geom.accuracy = edge.accuracy().copied().map(Arc::new);
        (geom, draft.adjacency_mut(e).unwrap().clone())
    });
    for (e, (geom, fins)) in now.into_iter().zip(held) {
        *draft.edge_mut(e).unwrap() = geom;
        *draft.adjacency_mut(e).unwrap() = fins;
    }
    for f in body.faces().map(scx_brep::Face::id) {
        // (the fins were moved above)
        let rec = draft.face_mut(f).unwrap();
        for u in rec.loops.iter_mut().flat_map(|l| &mut l.uses) {
            if let Some(i) = on.iter().position(|e| *e == u.edge) {
                u.edge = now[i];
            }
        }
    }
    (draft.finish(&Document::default()).unwrap().0, now)
}

/// The two layers up a step on the line x = y = 0, cut off at `off` + `lean` z from it, with the pieces of the
/// line and the edge the cut makes on the wall x = 0.
fn leaning(off: f64, lean: f64) -> (Brep, [EdgeId; 3]) {
    let flat = |pts: &[[f64; 2]], z| extrude_xy(polygon(pts), vec![], z, z + 10.0);
    let under = flat(&[[0.0; 2], [20.0, 0.0], [20.0, 15.0], [0.0, 15.0]], 0.0);
    let over = flat(&[[0.0; 2], [20.0, 6.0], [20.0, 15.0], [0.0, 15.0]], 10.0);
    // y and z of what is kept, along x
    let far = |z: f64| [off + lean * z, z];
    let near = polygon(&[[-5.0, -5.0], far(-5.0), far(25.0), [-5.0, 25.0]]);
    let along = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let body = common(
        &union(&under, &over),
        &extrude_in(&along, near, vec![], -5.0, 25.0),
    );
    let at = [[0.0, 0.0, 5.0], [0.0, 0.0, 15.0], [0.0, far(10.0)[0], 10.0]];
    let picks = at.map(|p| edge_at(&body, p));
    (body, picks)
}

/// A third pick that leans towards the stepped line, or off it, by less than the resolution or by much
/// more: its band stays clear of the line's, so all three are cut, whatever numbers the edges have.
#[test]
fn a_leaning_pick_beside_a_stepped_edge_is_cut_whatever_its_number() {
    for lean in [0.0, 3.5e-7, 7.5e-7, 1.5e-6, -1.5e-6, 1e-3, 0.05, -0.05] {
        let (body, picks) = leaning(10.0, lean);
        let truth = 5.0 + 100.0 / 436.0_f64.sqrt() + 10.0 * (1.0 + lean * lean).sqrt();
        for numbers in orders(3) {
            let (body, picks) = numbered(&body, picks, &numbers);
            for order in orders(3) {
                let edges = order.iter().map(|&i| picks[i]).collect();
                let case = format!("{lean} {numbers:?} {order:?}");
                let done = blended(&body, &[chamfer_ask(edges, 1.0)], Proofs::Prove);
                sound(&case, &done);
                let took = vol(&body) - vol(&done);
                assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
            }
        }
    }
}

/// Where the bands of a leaning pick and of the stepped line all but touch, the numbers of the edges and
/// the order of the picks still do not say whether the blend builds.
#[test]
fn a_pick_at_the_limit_beside_a_stepped_edge_has_one_answer() {
    for gap in [0.0, 5e-6, 1e-5, 1.5e-5, 1e-4, 1e-2] {
        for lean in [0.0, 3.5e-7, -3.5e-7] {
            let (body, picks) = leaning(2.0 + gap, lean);
            let mut answers = Vec::new();
            for numbers in orders(3) {
                let (body, picks) = numbered(&body, picks, &numbers);
                for order in orders(3) {
                    let edges = order.iter().map(|&i| picks[i]).collect();
                    let asks = [chamfer_ask(edges, 1.0)];
                    let made = asked(&body, &asks, Proofs::Prove).0;
                    answers.push(made.ok().map(|done| vol(&body) - vol(&done.done.body)));
                }
            }
            let first = answers[0];
            for a in &answers {
                let same = match (a, first) {
                    (Some(a), Some(b)) => (a - b).abs() < 1e-6,
                    (a, b) => a.is_none() && b.is_none(),
                };
                assert!(same, "{gap} {lean}: {answers:?}");
            }
            assert!(gap < 1e-2 || first.is_some(), "{gap} {lean}");
        }
    }
}

/// The report's work is all that was charged, the reading of the step and both pieces with it; a grant
/// that covers it gives the same work, and one short of it is spent, wherever that falls.
#[test]
fn a_stepped_blend_reports_what_it_charged() {
    let layers = [(0.0, 90.0, 12.0), (25.0, 90.0, 9.0)];
    let body = stepped(&layers);
    let edges = pieces(&body, &layers);
    let on = |picks: &[EdgeId], limit: u64| {
        let doc = Document::default();
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [chamfer_ask(picks.to_vec(), 2.0)];
        let done = blend_step(&body, &asks, &BlendOptions::default(), &mut cx);
        (done.map(|d| d.done.report.work), scratch.charged())
    };
    let (made, charged) = on(&edges, u64::MAX);
    let work = made.unwrap();
    assert_eq!(work, charged);
    let alone: u64 = edges.iter().map(|&e| on(&[e], u64::MAX).0.unwrap()).sum();
    assert!(work > alone, "{work} for {alone} of the pieces");
    // a step of the blend is granted a share of what is left, so its own work alone is not enough
    assert_eq!(on(&edges, 1_000_000).0.unwrap(), work);
    for limit in 0..work {
        let refused = on(&edges, limit).0.unwrap_err();
        let spent = refused.kind() == ErrorKind::Exhausted;
        assert!(spent, "{limit} of {work}: {refused:?}");
    }
}

/// A plate 90 x (12 + `deep`) x 12 with a wall 12 thick and 40 high along its back, flush with the plate's
/// back and ends, its ends leaning in 30 over that height; and the plate's front edge on top, its two
/// upright front corners, its two side edges on top and the two level edges they run straight on into, where the
/// plate's ends meet the wall's leaning ones.
fn walled(deep: f64) -> (Brep, [EdgeId; 7]) {
    let front = -12.0 - deep;
    let plate = [[-45.0, front], [45.0, front], [45.0, 0.0], [-45.0, 0.0]];
    let plate = extrude_xy(polygon(&plate), vec![], 0.0, 12.0);
    let back = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let wall = [[-45.0, 12.0], [45.0, 12.0], [15.0, 52.0], [-15.0, 52.0]];
    let wall = extrude_in(&back, polygon(&wall), vec![], 0.0, 12.0);
    let body = union(&plate, &wall);
    let half = -12.0 - 0.5 * deep;
    let at = [
        [0.0, front, 12.0],
        [-45.0, front, 6.0],
        [45.0, front, 6.0],
        [45.0, half, 12.0],
        [-45.0, half, 12.0],
        [-45.0, -6.0, 12.0],
        [45.0, -6.0, 12.0],
    ];
    let picks = at.map(|p| edge_at(&body, p));
    (body, picks)
}

/// A step whose lower piece runs on round the plate, with an upright corner of it square to the upper piece
/// on the face the two share. By hand: the rounds of the plate's edges, a ball in each front corner, and the
/// wall's edges, whose faces' normals turn by the angle of cosine 4/5.
#[test]
fn a_blend_round_a_plate_goes_on_along_the_foot_of_a_leaning_wall() {
    let (body, picks) = walled(38.0);
    let square = 1.0 - PI / 4.0;
    let leaning = 1.0 / 3.0 - 0.5 * fmath::acos(0.8);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for r in [1.0, 2.0, 5.0, 9.0] {
            let long = 2.0 * (12.0 - r) + (90.0 - 2.0 * r) + 2.0 * (38.0 - r);
            let balls = 2.0 * r * r * r * (1.0 - PI / 6.0);
            let truth = r * r * (square * long + leaning * 24.0) + balls;
            let mut back = picks.to_vec();
            back.reverse();
            for edges in [picks.to_vec(), back] {
                let case = format!("round {r} {proofs:?}");
                let done = blended(&body, &[round_ask(edges, r)], proofs);
                sound(&case, &done);
                let took = vol(&body) - vol(&done);
                assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
            }
        }
        for d in [1.0, 5.0] {
            let case = format!("chamfer {d} {proofs:?}");
            let done = blended(&body, &[chamfer_ask(picks.to_vec(), d)], proofs);
            sound(&case, &done);
            let plate = blended(&body, &[chamfer_ask(picks[..5].to_vec(), d)], proofs);
            // the wall's own, a triangle with two sides of d and 4/5 the cosine of its outer angle
            let truth = vol(&body) - vol(&plate) + 24.0 * 0.5 * d * d * 0.6;
            let took = vol(&body) - vol(&done);
            assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
        }
    }
}

/// The plate hardly deeper than the round: right by hand while the round of its upright corner stays short
/// of the ledge the upper piece ends at, and refused by name where it comes up to the ledge or past it.
#[test]
fn a_blend_round_a_shallow_plate_is_right_or_refused() {
    let r = 5.0;
    let square = 1.0 - PI / 4.0;
    let leaning = 1.0 / 3.0 - 0.5 * fmath::acos(0.8);
    for deep in [8.0, 5.5, 5.01] {
        let (body, picks) = walled(deep);
        let case = format!("{deep} deep");
        let done = blended(&body, &[round_ask(picks.to_vec(), r)], Proofs::Prove);
        sound(&case, &done);
        let long = 2.0 * (12.0 - r) + (90.0 - 2.0 * r) + 2.0 * (deep - r);
        let balls = 2.0 * r * r * r * (1.0 - PI / 6.0);
        let truth = r * r * (square * long + leaning * 24.0) + balls;
        let took = vol(&body) - vol(&done);
        assert!((took - truth).abs() < 1e-5, "{case}: {took}, not {truth}");
    }
    for deep in [5.0, 4.99, 4.0] {
        let (body, picks) = walled(deep);
        let made = asked(&body, &[round_ask(picks.to_vec(), r)], Proofs::Prove).0;
        let Err(e) = made else {
            panic!("{deep} deep: built");
        };
        assert_eq!(e.kind(), ErrorKind::Refused, "{deep} deep: {e}");
    }
}

/// The ledge leans: the wall's front falls back by `lean` for each unit it rises, or comes forward. A blend up to it
/// then passes the vertex below or above it, so its strip is not read as ending there, and the seven edges
/// are refused by name, as they were before strips were read to their ends. The wall upright, they build.
#[test]
fn a_blend_round_a_plate_before_a_leaning_front_is_refused_by_name() {
    let leaning = |lean: f64| {
        let plate = [[-45.0, -20.0], [45.0, -20.0], [45.0, 20.0], [-45.0, 20.0]];
        let plate = extrude_xy(polygon(&plate), vec![], 0.0, 12.0);
        let back = frame([0.0, 20.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let ends = [[-45.0, 12.0], [45.0, 12.0], [30.0, 32.0], [-30.0, 32.0]];
        let side = frame([-60.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let front = -12.0 + 20.0 * lean;
        let front = [[-12.0, 12.0], [20.0, 12.0], [20.0, 32.0], [front, 32.0]];
        let wall = common(
            &extrude_in(&back, polygon(&ends), vec![], 0.0, 60.0),
            &extrude_in(&side, polygon(&front), vec![], 0.0, 120.0),
        );
        union(&plate, &wall)
    };
    for lean in [1.0, 0.4, 0.0, -0.4, -1.0] {
        let body = leaning(lean);
        let at = [
            [0.0, -20.0, 12.0],
            [-45.0, -20.0, 6.0],
            [45.0, -20.0, 6.0],
            [45.0, -16.0, 12.0],
            [-45.0, -16.0, 12.0],
            [-45.0, 4.0, 12.0],
            [45.0, 4.0, 12.0],
        ];
        let picks = at.map(|p| edge_at(&body, p)).to_vec();
        for ask in [round_ask(picks.clone(), 5.0), chamfer_ask(picks, 5.0)] {
            let made = asked(&body, &[ask], Proofs::Sample).0;
            if lean == 0.0 {
                sound("upright", &made.unwrap().done.body);
                continue;
            }
            let Err(e) = made else {
                panic!("{lean}: built");
            };
            let named = matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported);
            assert!(named, "{lean}: {e}");
        }
    }
}
