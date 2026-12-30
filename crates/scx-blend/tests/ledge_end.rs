// Written for solidcorex. Apache-2.0.
//! A blend of an upright edge whose block stands out over the one below, while a side of the edge goes
//! on down that block (row `PF12084`): the blend ends on the plane of the underside and bares a ledge
//! there, whatever its size and however high the block below is. Flat faces only. It takes the section of
//! the upper corner over the upper height: `d^2 sin(w) / 2` for a chamfer `d` of a corner of angle `w`,
//! `d e sin(w) / 2` for one of two lengths, `r^2 (cot(w / 2) - (pi - w) / 2)` for a round `r`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerKind, EdgeLaw, EndKind, InsertError, Size, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{cut, cylinder, edge_at, extrude_xy, mm, polygon, sound, union, vol};

/// A block with the corner `from..to` (degrees) at `at`, between two heights.
fn block(at: [f64; 2], [from, to]: [f64; 2], low: f64, top: f64) -> Brep {
    let on = |angle: f64, far: f64| {
        let t = angle.to_radians();
        [at[0] + far * fmath::cos(t), at[1] + far * fmath::sin(t)]
    };
    let outline = [
        at,
        on(from, 40.0),
        on(0.5 * (from + to), 50.0),
        on(to, 40.0),
    ];
    extrude_xy(polygon(&outline), vec![], low, top)
}

fn chamfer_takes(width: f64, high: f64, [d, e]: [f64; 2]) -> f64 {
    0.5 * d * e * fmath::sin(width.to_radians()) * high
}

fn round_takes(width: f64, high: f64, r: f64) -> f64 {
    let w = width.to_radians();
    let half = 0.5 * w;
    high * r * r * (fmath::cos(half) / fmath::sin(half) - 0.5 * (PI - w))
}

/// `body` with one ask blended, and where `edge` went.
fn blended(case: &str, body: &Brep, ask: BlendAsk, edge: EdgeId, proofs: Proofs) -> (Brep, EdgeId) {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, &[ask], &BlendOptions::default(), &mut cx);
    let done = done.unwrap_or_else(|e| panic!("{case} {proofs:?}: {e:?}"));
    let now = done.done.changes.edges.kept(edge);
    (done.done.body, now.first().copied().unwrap_or(edge))
}

fn takes(case: &str, before: &Brep, after: &Brep, truth: f64) {
    sound(case, after);
    let took = vol(before) - vol(after);
    assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
}

/// Two corners about one line, the wider below, rounded in two calls: in either order each round takes its
/// own corner over its own height, below a block lower or higher than the round is wide.
#[test]
fn two_rounds_up_a_step_take_the_same_in_either_order() {
    for (below, above) in [([0.0, 90.0], [25.0, 90.0]), ([0.0, 120.0], [35.0, 120.0])] {
        for (high, r) in [(3.0, 1.0), (12.0, 4.5), (30.0, 4.5)] {
            let under = block([0.0; 2], below, 0.0, high);
            let body = union(&under, &block([0.0; 2], above, high, high + 9.0));
            let edges = [0.5 * high, high + 4.0].map(|z| edge_at(&body, [0.0, 0.0, z]));
            let truth = round_takes(below[1] - below[0], high, r)
                + round_takes(above[1] - above[0], 9.0, r);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for [first, second] in [[0, 1], [1, 0]] {
                    let case = format!("{below:?} {above:?} {high} r {r} {first} first {proofs:?}");
                    let (a, b) = (edges[first], edges[second]);
                    let (one, b) = blended(&case, &body, round_ask(vec![a], r), b, proofs);
                    let (both, _) = blended(&case, &one, round_ask(vec![b], r), b, proofs);
                    takes(&case, &body, &both, truth);
                }
            }
        }
    }
}

/// The same end on a part no blend has touched: a block standing out past one side of the block below.
#[test]
fn a_blend_wider_than_an_overhang_ends_on_its_plane() {
    for high in [4.0, 25.0] {
        let under = block([3.0, 0.0], [0.0, 90.0], 0.0, high);
        let body = union(&under, &block([0.0; 2], [0.0, 90.0], high, high + 11.0));
        let edge = edge_at(&body, [0.0, 0.0, high + 5.0]);
        let along = body.edge(edge).unwrap().fins().next().unwrap().face;
        let two = BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(Chamfer::Distances {
                first: mm(5.5),
                second: mm(4.0),
                along,
            }),
            section: Section::Chord,
        };
        let asks = [
            (round_ask(vec![edge], 2.0), round_takes(90.0, 11.0, 2.0)),
            (round_ask(vec![edge], 6.0), round_takes(90.0, 11.0, 6.0)),
            (
                chamfer_ask(vec![edge], 6.0),
                chamfer_takes(90.0, 11.0, [6.0; 2]),
            ),
            (two, chamfer_takes(90.0, 11.0, [5.5, 4.0])),
        ];
        for (ask, truth) in asks {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("over {high}, {:?}, {proofs:?}", ask.size);
                let (done, _) = blended(&case, &body, ask.clone(), edge, proofs);
                takes(&case, &body, &done, truth);
            }
        }
    }
}

/// Two corners standing out over one underside, both picked: each ends on it.
#[test]
fn two_blends_that_end_on_one_underside_take_their_own_corners() {
    let slab = |[from, to]: [f64; 2], low: f64, top: f64| {
        extrude_xy(
            polygon(&[[from, 0.0], [to, 0.0], [to, 20.0], [from, 20.0]]),
            vec![],
            low,
            top,
        )
    };
    let body = union(&slab([3.0, 37.0], 0.0, 6.0), &slab([0.0, 40.0], 6.0, 15.0));
    let edges = [0.0, 40.0].map(|x| edge_at(&body, [x, 0.0, 10.5]));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let case = format!("two corners {proofs:?}");
        let ask = round_ask(edges.to_vec(), 5.0);
        let (done, _) = blended(&case, &body, ask, edges[0], proofs);
        takes(&case, &body, &done, 2.0 * round_takes(90.0, 9.0, 5.0));
    }
}

/// The end of a round on a law is not read: where it runs on under the underside it is refused, and so it is
/// asked together with a piece of an edge that ends at a bore, which has a route of its own.
#[test]
fn an_end_not_read_is_held_beside_an_opening_too() {
    let step = union(
        &block([0.0; 2], [0.0, 90.0], 0.0, 10.0),
        &block([0.0; 2], [22.38, 90.0], 10.0, 20.0),
    );
    let bore = cylinder([1.0, 20.0, -1.0], [0.0, 0.0, 1.0], 3.0, 22.0);
    let body = cut(&step, &bore);
    let [below, above] = [4.5, 14.5].map(|z| edge_at(&body, [0.0, 0.0, z]));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let first = round_ask(vec![below], 4.0);
        let (body, above) = blended("the lower corner", &body, first, above, proofs);
        let from = body.edge(above).unwrap().ends();
        let low = from.into_iter().min_by(|v, w| {
            let z = |v| body.vertex(v).unwrap().point().z;
            z(*v).total_cmp(&z(*w))
        });
        let radii = [mm(4.0), mm(2.0)];
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::CrossSection,
            &radii,
            low.unwrap(),
        );
        let law = BlendAsk {
            edges: vec![above],
            size: Size::law(law.unwrap()),
            section: Section::Circle,
        };
        let piece = edge_at(&body, [0.0, 0.5 * (60.0 + 8.0_f64.sqrt()), 20.0]);
        let past = chamfer_ask(vec![piece], 5.0);
        let answer = |asks: &[BlendAsk]| {
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend_with(&body, asks, &BlendOptions::default(), &mut cx)
        };
        assert!(answer(core::slice::from_ref(&past)).is_ok(), "{proofs:?}");
        let alone = answer(core::slice::from_ref(&law)).unwrap_err();
        let runs_out = InsertError::Corner {
            vertex: low.unwrap(),
            kind: CornerKind::End(EndKind::RunsOut),
        };
        assert_eq!(alone, runs_out, "{proofs:?}");
        let both = answer(&[law, past]).unwrap_err();
        assert_eq!(both.kind(), ErrorKind::Refused, "{proofs:?} {both:?}");
    }
}
