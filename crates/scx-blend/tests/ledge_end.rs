// Written for solidcorex. Apache-2.0.
//! A blend of an upright edge whose block stands out over the one below, while a side of the edge goes
//! on down that block (row `PF12084`): the blend ends on the plane of the underside and bares a ledge
//! there, whatever its size and however high the block below is. Flat faces only. It takes the section of
//! the upper corner over the upper height: `d^2 sin(w) / 2` for a chamfer `d` of a corner of angle `w`,
//! `d e sin(w) / 2` for one of two lengths, `r^2 (cot(w / 2) - (pi - w) / 2)` for a round `r`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, CornerKind, EdgeLaw, EndKind, InsertError, Size, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Draft, EdgeId, EdgeShape};
use scx_check::{Finding, Scope};
use scx_curve::Curve;
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Accuracy;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::blend::{LawRound, Measure, Section};

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{cut, cylinder, edge_at, extrude_xy, mm, polygon, sound, union, vol, with_cx};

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

/// `body` with its straight edge at `p` drawn as a parabola whose middle is `off` its line along `way`, and
/// recorded so, as an import leaves it. With no `way` the edge stays as it is and is only recorded so.
fn loose(body: &Brep, p: [f64; 3], off: f64, way: [f64; 3]) -> Brep {
    let edge = edge_at(body, p);
    if way == [0.0; 3] {
        return recorded(body.edit(), body, edge, off);
    }
    let EdgeShape::Curve { curve, interval } = body.edge(edge).unwrap().shape() else {
        panic!("no curve")
    };
    let (a, b) = (interval.min(), interval.max());
    let knots = KnotVector::new(2, vec![a, a, a, b, b, b]).unwrap();
    let way = Vec3::new(way[0], way[1], way[2]) * (2.0 * off);
    let poles = [
        curve.point(a),
        curve.point(0.5 * (a + b)) + way,
        curve.point(b),
    ];
    let poles = poles.map(|p| [p.x, p.y, p.z]).to_vec();
    let mut draft = body.edit();
    let geom = draft.edge_mut(edge).unwrap();
    geom.shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap())),
        interval: *interval,
    };
    recorded(draft, body, edge, off * 1.001)
}

/// `draft` of `body` finished, with `edge` and its uses stated to be `off`.
fn recorded(mut draft: Draft, body: &Brep, edge: EdgeId, off: f64) -> Brep {
    let record = Arc::new(Recorded {
        acc: Accuracy::new(mm(off)).unwrap(),
        basis: Basis::Stated,
    });
    draft.edge_mut(edge).unwrap().accuracy = Some(record.clone());
    for f in body.edge(edge).unwrap().fins().map(|u| u.face) {
        let uses = draft.face_mut(f).unwrap().loops.iter_mut();
        for u in uses.flat_map(|l| &mut l.uses).filter(|u| u.edge == edge) {
            u.bound = Some(record.clone());
        }
    }
    let done = draft.finish(&Document::default());
    done.map_err(|u| u.cause).unwrap().0
}

const BOWS: [f64; 5] = [0.0005, 0.002, 0.005, 0.009, 0.015];

/// What `ask` takes of `body`, by volume: a loose edge is a finding of its own.
fn taken(case: &str, body: &Brep, ask: BlendAsk, proofs: Proofs) -> f64 {
    let edge = ask.edges[0];
    vol(body) - vol(&blended(case, body, ask, edge, proofs).0)
}

/// An edge of an import that is a little off its faces is still the end of the end face (row `PF12829`).
#[test]
fn a_blend_that_ends_at_a_loose_edge_is_past_no_ledge() {
    let whole = block([0.0; 2], [0.0, 90.0], 0.0, 20.0);
    for bow in BOWS {
        for way in [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]] {
            // the top edge beside the wall x = 0, whose own edge upright is the pick
            let body = loose(&whole, [0.0, 20.0, 20.0], bow, way);
            let edge = edge_at(&body, [0.0, 0.0, 10.0]);
            for size in [0.5, 2.0] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("bow {bow} {way:?}, {size}, {proofs:?}");
                    let round = taken(&case, &body, round_ask(vec![edge], size), proofs);
                    let truth = round_takes(90.0, 20.0, size);
                    assert!((round - truth).abs() < 1e-6, "{case}: {round}, not {truth}");
                    let flat = taken(&case, &body, chamfer_ask(vec![edge], size), proofs);
                    let truth = chamfer_takes(90.0, 20.0, [size; 2]);
                    assert!((flat - truth).abs() < 1e-6, "{case}: {flat}, not {truth}");
                }
            }
        }
    }
}

/// The same where the end of the side is the edge of the block below, level with the end face.
#[test]
fn a_blend_that_ends_at_a_loose_edge_of_a_level_face_is_past_no_ledge() {
    let under = extrude_xy(
        polygon(&[[3.0, -5.0], [40.0, -5.0], [40.0, 40.0], [3.0, 40.0]]),
        vec![],
        0.0,
        9.0,
    );
    let whole = union(&under, &block([0.0; 2], [0.0, 90.0], 9.0, 20.0));
    for bow in BOWS {
        for way in [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [0.0, -1.0, 0.0]] {
            let body = loose(&whole, [21.5, 0.0, 9.0], bow, way);
            let edge = edge_at(&body, [0.0, 0.0, 14.0]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let case = format!("bow {bow} {way:?} {proofs:?}");
                let took = taken(&case, &body, round_ask(vec![edge], 6.0), proofs);
                let truth = round_takes(90.0, 11.0, 6.0);
                assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
            }
        }
    }
}

/// A ledge wider than the record is one, also beside a loose edge of the underside: the round takes the
/// upper block's corner alone where that edge is beside the side that ends there, and is refused where it is
/// beside the side that goes on.
#[test]
fn a_ledge_at_a_loose_edge_is_still_a_ledge() {
    let under = block([3.0, 0.0], [0.0, 90.0], 0.0, 9.0);
    let whole = union(&under, &block([0.0; 2], [0.0, 90.0], 9.0, 20.0));
    for bow in BOWS {
        for r in [3.02, 6.0] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for way in [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]] {
                    let body = loose(&whole, [0.0, 20.0, 9.0], bow, way);
                    let edge = edge_at(&body, [0.0, 0.0, 14.0]);
                    let case = format!("bow {bow} {way:?} r {r} {proofs:?}");
                    let took = taken(&case, &body, round_ask(vec![edge], r), proofs);
                    let truth = round_takes(90.0, 11.0, r);
                    assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
                }
                let body = loose(&whole, [1.5, 0.0, 9.0], bow, [0.0, 0.0, 1.0]);
                let ask = round_ask(vec![edge_at(&body, [0.0, 0.0, 14.0])], r);
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = blend_with(&body, &[ask], &BlendOptions::default(), &mut cx);
                let kind = made.map(|_| ()).unwrap_err().kind();
                assert_eq!(kind, ErrorKind::Refused, "bow {bow} r {r} {proofs:?}");
            }
        }
    }
}

/// An overhang shorter or longer than what its edge is recorded off its faces: the record says nothing of where
/// the edge ends, so the blend ends on the ledge as it does with no record, and nothing of it overlaps.
#[test]
fn a_ledge_shorter_than_an_edges_record_is_still_a_ledge() {
    let long = 1.43;
    let under = block([long, 0.0], [0.0, 90.0], 0.0, 9.0);
    let whole = union(&under, &block([0.0; 2], [0.0, 90.0], 9.0, 20.0));
    for (off, way) in [
        (0.0067067, [0.0; 3]),
        (0.0067067, [1.0, 0.0, 0.0]),
        (0.05, [0.0; 3]),
    ] {
        let body = loose(&whole, [0.5 * long, 0.0, 9.0], off, way);
        let edge = edge_at(&body, [0.0, 0.0, 14.0]);
        for size in [1.434, 1.46, 1.48, 3.8] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for (ask, truth) in [
                    (round_ask(vec![edge], size), round_takes(90.0, 11.0, size)),
                    (
                        chamfer_ask(vec![edge], size),
                        chamfer_takes(90.0, 11.0, [size; 2]),
                    ),
                ] {
                    let case = format!("{off} {way:?} {:?} {proofs:?}", ask.size);
                    let (made, _) = blended(&case, &body, ask, edge, proofs);
                    let took = vol(&body) - vol(&made);
                    assert!((took - truth).abs() < 1e-6, "{case}: {took}, not {truth}");
                    let now = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
                    // the edge past the ratio limit that came with the body, and nothing else
                    let old = |f: &Finding| matches!(f, Finding::WideEdge { .. });
                    assert!(
                        now.list.iter().all(|f| off > 0.01 && old(f)),
                        "{case}: {now:?}"
                    );
                }
            }
        }
    }
}

/// The same beside the side that ends there, where that edge is really bowed: never a body that overlaps.
#[test]
fn a_short_ledge_beside_a_bowed_edge_is_whole_or_refused() {
    let under = block([1.43, 0.0], [0.0, 90.0], 0.0, 9.0);
    let whole = union(&under, &block([0.0; 2], [0.0, 90.0], 9.0, 20.0));
    for bow in [0.0005, 0.0067] {
        let body = loose(&whole, [0.0, 20.0, 9.0], bow, [0.0, 0.0, 1.0]);
        let edge = edge_at(&body, [0.0, 0.0, 14.0]);
        for r in [1.4301, 1.432, 1.434, 1.436, 1.44, 1.46, 3.8] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = [round_ask(vec![edge], r)];
                match blend_with(&body, &ask, &BlendOptions::default(), &mut cx) {
                    Ok(made) => {
                        let body = made.done.body;
                        let now = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
                        let overlap = |f: &Finding| matches!(f, Finding::EdgesOverlap { .. });
                        assert!(
                            !now.list.iter().any(overlap),
                            "{bow} {r} {proofs:?}: {now:?}"
                        );
                    }
                    Err(e) => assert!(
                        matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported),
                        "{bow} {r}: {e:?}"
                    ),
                }
            }
        }
    }
}
