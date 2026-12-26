// Written for solidcorex. Apache-2.0.
//! Chamfers on both edges of a flat, together wider than it (row `PF8849`, Brett D159): each
//! stands alone and the two meet in a ridge, at every size and lean of the walls beside the flat;
//! one plane only where it is asked for.
//!
//! The truth: at depth `t` under the flat, a chamfer `d` on the edge of a wall leaning out `q`
//! stands `d - t (1 + sin q) / cos q` inside the flat's edge down to `d cos q`, the wall
//! `-t tan q` from there on. What is taken off is the difference of two rectangles at each depth,
//! at most quadratic in it between the depths where one of the lines ends or two meet.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::sc::{cut, edge_at, extrude_in, frame, mm, polygon, vol};
use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamfersMeet, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::Scope;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_surface::blend::Section;

const WIDE: f64 = 10.0;

/// One line per wrong case, all told at the end.
#[derive(Default)]
struct Wrong(Vec<String>);

impl Wrong {
    fn close(&mut self, what: &str, got: Result<f64, String>, want: f64) {
        match got {
            Ok(got) if (got - want).abs() <= 1e-9 * want.abs().max(1.0) + 1e-9 => {}
            Ok(got) => self.0.push(format!("{what}: took {got:.9}, not {want:.9}")),
            Err(e) => self.0.push(format!("{what}: {e:.200}, not {want:.9}")),
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{}", self.0.join("\n"));
    }
}

/// Where the parts stand.
fn frames() -> [Frame; 2] {
    [
        frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        frame([31.0, -7.0, 12.5], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]),
    ]
}

/// The point `x` along the flat, `y` across it and `z` up from it.
fn at(f: &Frame, [x, y, z]: [f64; 3]) -> [f64; 3] {
    let p = f.to_affine().apply(crate::sc::p3([y, z, x]));
    [p.x, p.y, p.z]
}

/// The prism `x` 0..`deep`, its flat top `y` 0..10 at `z` 0, 20 high, its walls leaning out
/// `lean` degrees.
fn prism(f: &Frame, lean: [f64; 2], deep: f64) -> Brep {
    let foot = lean.map(|q| 20.0 * fmath::tan(q.to_radians()));
    let outline = [
        [0.0, 0.0],
        [-foot[0], -20.0],
        [WIDE + foot[1], -20.0],
        [WIDE, 0.0],
    ];
    extrude_in(f, polygon(&outline), Vec::new(), 0.0, deep)
}

/// What chamfers of `d` off the two long edges and of `e` off the ends (0: none) take from
/// [`prism`] (module docs).
fn taken(lean: [f64; 2], d: [f64; 2], deep: f64, e: [f64; 2]) -> f64 {
    let q = lean.map(f64::to_radians);
    let ways = |i: usize, t: f64| {
        let (s, c) = (fmath::sin(q[i]), fmath::cos(q[i]));
        let wall = -t * s / c;
        (wall, (d[i] - t * (1.0 + s) / c).max(wall))
    };
    let area = |t: f64| {
        let ((u, a), (v, b)) = (ways(0, t), ways(1, t));
        let ends = (e[0] - t).max(0.0) + (e[1] - t).max(0.0);
        (WIDE - u - v) * deep - (WIDE - a - b).max(0.0) * (deep - ends).max(0.0)
    };
    // where the two chamfers' lines meet, beside the depths where each line ends
    let slope = q.map(|q| (1.0 + fmath::sin(q)) / fmath::cos(q));
    let mut stops = [
        0.0,
        d[0] * fmath::cos(q[0]),
        d[1] * fmath::cos(q[1]),
        e[0],
        e[1],
        ((d[0] + d[1] - WIDE) / (slope[0] + slope[1])).max(0.0),
    ];
    stops.sort_by(f64::total_cmp);
    stops
        .windows(2)
        .map(|w| (w[1] - w[0]) / 6.0 * (area(w[0]) + 4.0 * area(0.5 * (w[0] + w[1])) + area(w[1])))
        .sum()
}

fn chamfers(b: &Brep, picks: &[([f64; 3], f64)]) -> Vec<BlendAsk> {
    let mut asks: Vec<BlendAsk> = Vec::new();
    for &(p, d) in picks {
        let (size, e) = (Size::Chamfer(Chamfer::Equal(mm(d))), edge_at(b, p));
        match asks.iter_mut().find(|a| a.size == size) {
            Some(a) => a.edges.push(e),
            None => asks.push(BlendAsk {
                edges: vec![e],
                size,
                section: Section::Chord,
            }),
        }
    }
    asks
}

fn cut_off(
    b: &Brep,
    picks: &[([f64; 3], f64)],
    meet: ChamfersMeet,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let opts = BlendOptions {
        chamfers_meet: meet,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(b, &chamfers(b, picks), &opts, &mut cx)?
        .done
        .body;
    let full = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert!(full.is_clean(), "{picks:?} {proofs:?}: {full:?}");
    Ok(out)
}

/// What the ridge takes off `b`, with its faces, the same in both modes.
fn ridge(b: &Brep, picks: &[([f64; 3], f64)], faces: usize) -> Result<f64, String> {
    let mut took = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let o = cut_off(b, picks, ChamfersMeet::Ridge, proofs).map_err(|e| e.to_string())?;
        let took_off = vol(b) - vol(&o);
        if o.faces().count() != faces {
            let n = o.faces().count();
            return Err(format!("took {took_off}, {n} faces, not {faces}"));
        }
        took.push(took_off);
    }
    if (took[0] - took[1]).abs() > 1e-9 {
        return Err(format!("the modes differ: {took:?}"));
    }
    Ok(took[0])
}

const NEAR: [f64; 3] = [5.0, 0.0, 0.0];
const FAR: [f64; 3] = [5.0, WIDE, 0.0];

fn long_edges(f: &Frame) -> [[f64; 3]; 2] {
    [at(f, NEAR), at(f, FAR)]
}

/// The figures the decision was taken on, which are solidcore's too where it builds.
#[test]
fn the_truth_is_the_decisions() {
    for (lean, d, want) in [
        ([20.0, 20.0], 5.000_000_5, 234.923_202),
        ([20.0, 20.0], 5.5, 282.506_499),
        ([20.0, 20.0], 7.0, 432.441_083),
        ([0.0, 20.0], 5.5, 291.319_326),
        ([0.0, 20.0], 7.0, 442.277_771),
        ([0.0, 0.0], 5.5, 300.0),
        ([0.0, 0.0], 7.0, 450.0),
        ([-10.0, -10.0], 5.5, 294.924_961),
        ([-10.0, -10.0], 7.0, 434.885_655),
    ] {
        let got = taken(lean, [d; 2], WIDE, [0.0; 2]);
        assert!((got - want).abs() < 1e-6, "{lean:?} {d}: {got}");
    }
}

#[test]
fn chamfers_wider_than_the_flat_between_them_meet_in_a_ridge() {
    let mut wrong = Wrong::default();
    for (k, f) in frames().iter().enumerate() {
        for lean in [
            [0.0, 0.0],
            [20.0, 20.0],
            [0.0, 20.0],
            [-10.0, -10.0],
            [-10.0, 20.0],
            [-10.0, 10.0],
            [1e-4, 1e-4],
        ] {
            let b = prism(f, lean, WIDE);
            for d in [
                [5.000_000_5; 2],
                [5.5; 2],
                [7.0; 2],
                [5.5, 5.0],
                [7.0, 4.0],
                [4.0, 7.0],
            ] {
                let picks = [(at(f, NEAR), d[0]), (at(f, FAR), d[1])];
                let want = taken(lean, d, WIDE, [0.0; 2]);
                let what = format!("frame {k}, {lean:?}, {d:?}");
                wrong.close(&what, ridge(&b, &picks, 7), want);
                let back = [picks[1], picks[0]];
                wrong.close(&format!("{what}, back"), ridge(&b, &back, 7), want);
            }
        }
    }
    wrong.done();
}

#[test]
fn the_ridge_runs_on_from_two_chamfers_that_just_meet() {
    let f = &frames()[0];
    let mut wrong = Wrong::default();
    for lean in [[0.0, 0.0], [20.0, 20.0], [0.0, 20.0], [-10.0, -10.0]] {
        let b = prism(f, lean, WIDE);
        for (d, faces) in [(4.999, 8), (5.0, 7), (5.001, 7)] {
            let want = taken(lean, [d; 2], WIDE, [0.0; 2]);
            let picks = long_edges(f).map(|p| (p, d));
            wrong.close(&format!("{lean:?}, {d}"), ridge(&b, &picks, faces), want);
        }
    }
    wrong.done();
}

/// One feature on both edges and two features one after the other are the same body.
#[test]
fn one_feature_and_two_leave_the_same_ridge() {
    let f = &frames()[0];
    let mut wrong = Wrong::default();
    for lean in [[0.0, 0.0], [20.0, 20.0], [0.0, 20.0], [-10.0, -10.0]] {
        for order in [[NEAR, FAR], [FAR, NEAR]] {
            let b = prism(f, lean, WIDE);
            let [p, q] = order.map(|p| at(f, p));
            let two = cut_off(&b, &[(p, 5.5)], ChamfersMeet::Ridge, Proofs::Sample)
                .and_then(|o| cut_off(&o, &[(q, 5.5)], ChamfersMeet::Ridge, Proofs::Sample))
                .map(|o| vol(&b) - vol(&o))
                .map_err(|e| e.to_string());
            let want = taken(lean, [5.5; 2], WIDE, [0.0; 2]);
            wrong.close(&format!("{lean:?} {order:?}"), two, want);
        }
    }
    wrong.done();
}

#[test]
fn a_ridge_on_nets_is_the_one_on_planes() {
    let f = &frames()[0];
    let mut wrong = Wrong::default();
    for lean in [[0.0, 0.0], [20.0, 20.0], [0.0, 20.0], [-10.0, -10.0]] {
        let b = prism(f, lean, WIDE);
        let all: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
        let b = scx_bodyq::nurbs_twin_of(&b, &all).unwrap().body;
        for d in [5.000_000_5, 5.5] {
            let want = taken(lean, [d; 2], WIDE, [0.0; 2]);
            let picks = long_edges(f).map(|p| (p, d));
            wrong.close(&format!("{lean:?}, {d}"), ridge(&b, &picks, 7), want);
        }
    }
    wrong.done();
}

/// One end of the flat picked too, and all four edges up to the size that takes the flat whole
/// (past it four are refused as too large).
#[test]
fn an_end_picked_too_is_cut_as_well() {
    let f = &frames()[0];
    let mut wrong = Wrong::default();
    for lean in [[0.0, 0.0], [20.0, 20.0], [-10.0, -10.0]] {
        let b = prism(f, lean, 30.0);
        for d in [5.0, 5.5] {
            let mut picks = long_edges(f).map(|p| (p, d)).to_vec();
            picks.push((at(f, [0.0, 5.0, 0.0]), d));
            let want = taken(lean, [d; 2], 30.0, [d, 0.0]);
            wrong.close(&format!("three, {lean:?}, {d}"), ridge(&b, &picks, 8), want);
            if d > 5.0 {
                continue;
            }
            picks.push((at(f, [30.0, 5.0, 0.0]), d));
            let want = taken(lean, [d; 2], 30.0, [d; 2]);
            wrong.close(&format!("four, {lean:?}, {d}"), ridge(&b, &picks, 9), want);
        }
    }
    wrong.done();
}

/// A flat 10 wide narrowing to 8 between upright walls: at `x` the two chamfers overlap by
/// `o = d + d s - w` (`s` the slanted edge's stretch of its setback) and take the triangle over
/// it, `o^2 / (2 (1 + s))`, once.
#[test]
fn edges_that_are_not_parallel_meet_in_a_sloping_ridge() {
    let b = narrowing();
    let s = 1.04_f64.sqrt();
    let mut wrong = Wrong::default();
    // the bands first touch, at the narrow end, at 8 / (1 + s) = 3.960781
    for d in [3.96, 3.9615, 3.98, 4.2, 4.9, 5.0, 5.5, 7.0] {
        let over = |x: f64| (d * (1.0 + s) - (10.0 - 0.2 * x)).max(0.0);
        // the integral over the length of a square whose side grows by 0.2 each mm
        let twice =
            (fmath::powi(over(10.0), 3) - fmath::powi(over(0.0), 3)) / 0.6 / (2.0 * (1.0 + s));
        let want = 0.5 * d * d * WIDE * (1.0 + s) - twice;
        let faces = if over(0.0) > 0.0 { 7 } else { 8 };
        let picks = [([5.0, 0.0, 0.0], d), ([5.0, 9.0, 0.0], d)];
        wrong.close(&format!("{d}"), ridge(&b, &picks, faces), want);
        let back = [picks[1], picks[0]];
        wrong.close(&format!("{d}, back"), ridge(&b, &back, faces), want);
    }
    wrong.done();
}

/// The block 10 long and 20 high whose flat top is 10 wide at `x` 0 and 8 at `x` 10.
fn narrowing() -> Brep {
    let f = frame([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plan = [[0.0, 0.0], [WIDE, 0.0], [WIDE, 8.0], [0.0, 10.0]];
    extrude_in(&f, polygon(&plan), Vec::new(), 0.0, 20.0)
}

/// On [`narrowing`], 4 on the slanted edge: the straight edge's chamfer reaches the foot of the 4 at 12
/// at the narrow end and at 14 at the wide one. From 12 on the 4 is lost at one end, and the two are
/// refused naming 12, though a part of the 4 would be left at the wide end up to 14.
#[test]
fn a_chamfer_lost_at_one_end_is_refused_naming_that_size() {
    let b = narrowing();
    let s = 1.04_f64.sqrt();
    let (p, q) = ([5.0, 0.0, 0.0], [5.0, 9.0, 0.0]);
    let mut wrong = Wrong::default();
    for swap in [false, true] {
        let picks = |d: f64| {
            if swap {
                [(q, 4.0), (p, d)]
            } else {
                [(p, d), (q, 4.0)]
            }
        };
        // across the width `w` nothing is left down to the ridge, `t` deep; from there the two
        // chamfers narrow evenly to `d - 4` at 4, then the larger alone to nothing at `d`
        let d = 11.99;
        let area = |x: f64| {
            let w = 10.0 - 0.2 * x;
            let t = (d + 4.0 * s - w) / (1.0 + s);
            w * t + 0.5 * (w + d - 4.0) * (4.0 - t) + 0.5 * (d - 4.0) * (d - 4.0)
        };
        let want = WIDE / 6.0 * (area(0.0) + 4.0 * area(5.0) + area(WIDE));
        wrong.close("just inside", ridge(&b, &picks(d), 7), want);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for d in [12.01, 13.0, 14.01] {
                match cut_off(&b, &picks(d), ChamfersMeet::Ridge, proofs) {
                    Ok(o) => wrong.0.push(format!("{d}: built, {}", vol(&b) - vol(&o))),
                    Err(InsertError::TooLarge { fits, .. }) if (11.989..=12.0).contains(&fits) => {}
                    Err(e) => wrong.0.push(format!("{d}: {e}")),
                }
            }
        }
    }
    wrong.done();
}

/// [`narrowing`] made longer, its end on `x = 10 - lean t` at depth `t`, 4 on the slanted edge: that
/// chamfer's contact line ends on the leaning end, where the straight edge's chamfer first reaches it at
/// 12.2 leaning in and 11.8 leaning out. Built up to there, refused past it naming that size, and the
/// same with the end's side edge split halfway down to the line.
#[test]
fn a_leaning_end_loses_the_chamfer_where_it_stands_there() {
    let s = 1.04_f64.sqrt();
    let f = frame([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plan = [[0.0, 0.0], [16.0, 0.0], [16.0, 6.8], [0.0, 10.0]];
    let long = extrude_in(&f, polygon(&plan), Vec::new(), 0.0, 20.0);
    let mut wrong = Wrong::default();
    for (lean, sizes, lost, limit) in [
        (0.25, [11.9, 12.1], 12.3, 12.2),
        (-0.25, [11.5, 11.7], 11.9, 11.8),
    ] {
        let to = |t: f64| 10.0 - lean * t;
        let f = frame([0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
        let past = polygon(&[
            [to(-1.0), -1.0],
            [40.0, -1.0],
            [40.0, 21.0],
            [to(21.0), 21.0],
        ]);
        let whole = cut(&long, &extrude_in(&f, past, Vec::new(), -5.0, 15.0));
        let halfway = [to(2.0), 10.0 - 0.2 * to(2.0), -2.0];
        let split = split_at(&whole, halfway);
        for (name, b) in [("whole", whole), ("split", split)] {
            for swap in [false, true] {
                let picks = |d: f64| {
                    let two = [([5.0, 0.0, 0.0], d), ([5.0, 9.0, 0.0], 4.0)];
                    if swap { [two[1], two[0]] } else { two }
                };
                let what = |d: f64| format!("{lean} {name} {swap} {d}");
                for d in sizes {
                    wrong.close(&what(d), ridge(&b, &picks(d), 7), leaning_end(d, lean, s));
                }
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    match cut_off(&b, &picks(lost), ChamfersMeet::Ridge, proofs) {
                        Ok(_) => wrong.0.push(format!("{}: built", what(lost))),
                        Err(InsertError::TooLarge { fits, .. })
                            if (limit - 0.011..=limit).contains(&fits) => {}
                        Err(e) => wrong.0.push(format!("{}: {e}", what(lost))),
                    }
                }
            }
        }
    }
    wrong.done();
}

/// `b` with its straight edge through `p`, not its middle, split there.
fn split_at(b: &Brep, p: [f64; 3]) -> Brep {
    let p = crate::sc::p3(p);
    let holds = |e: &scx_brep::Edge<'_>| {
        let (s, t) = (e.start().point(), e.end().point());
        ((s - p).length() + (t - p).length() - (t - s).length()).abs() < 1e-9
    };
    let e = b.edges().find(holds).unwrap();
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("no curve")
    };
    let ends = [interval.min(), interval.max()];
    let [s, t] = ends.map(|t| (curve.point(t) - p).length());
    let t = ends[0] + (ends[1] - ends[0]) * (s / (s + t));
    let doc = Document::default();
    let out = scx_local::split_edge(b, e.id(), t, &mut PlainCx::new().cx(&doc));
    out.unwrap().done.body
}

/// What `d` on the straight edge and 4 on the slanted one take off: at depth `t` the two together `gone`
/// wide, or the whole width `10 - 0.2 x` past the `x` where that is less, up to `x = 10 - lean t`. At
/// most quadratic in `t` between the depths where that `x` passes an end.
fn leaning_end(d: f64, lean: f64, s: f64) -> f64 {
    let gone = |t: f64| (d - t).max(0.0) + s * (4.0 - t).max(0.0);
    let area = |t: f64| {
        let end = 10.0 - lean * t;
        let x = (5.0 * (10.0 - gone(t))).clamp(0.0, end);
        gone(t) * x + 10.0 * (end - x) - 0.1 * (end * end - x * x)
    };
    let a = d + 4.0 * s;
    let mut stops = [
        0.0,
        4.0,
        d,
        (a - 10.0) / (1.0 + s),
        (5.0 * a - 40.0) / (5.0 * (1.0 + s) + lean),
        d - 10.0,
        (5.0 * d - 40.0) / (5.0 + lean),
    ]
    .map(|t: f64| t.clamp(0.0, d));
    stops.sort_by(f64::total_cmp);
    stops
        .windows(2)
        .map(|w| (w[1] - w[0]) / 6.0 * (area(w[0]) + 4.0 * area(0.5 * (w[0] + w[1])) + area(w[1])))
        .sum()
}

/// A flat whose end stands on a base, and one split by a slot.
#[test]
fn a_flat_on_a_base_or_split_keeps_its_ridge() {
    let f = &frames()[0];
    let doc = Document::default();
    let mut wrong = Wrong::default();
    for lean in [[0.0, 0.0], [20.0, 20.0], [-10.0, -10.0]] {
        let b = prism(f, lean, WIDE);
        let plate = polygon(&[[-30.0, 20.0], [-30.0, -40.0], [40.0, -40.0], [40.0, 20.0]]);
        let base = extrude_in(f, plate, Vec::new(), -5.0, 0.0);
        let on = boolean(&b, &base, BooleanOp::Union, &mut PlainCx::new().cx(&doc));
        let on = on.unwrap().body;
        for d in [5.5, 7.0] {
            let want = taken(lean, [d; 2], WIDE, [0.0; 2]);
            let what = format!("on a base, {lean:?}, {d}");
            wrong.close(&what, ridge(&on, &long_edges(f).map(|p| (p, d)), 12), want);
        }
        // a slot 2 wide across the top, both spans of both edges picked
        let long = prism(f, lean, 22.0);
        let slot = polygon(&[[-30.0, 1.0], [-30.0, -8.0], [40.0, -8.0], [40.0, 1.0]]);
        let split = cut(&long, &extrude_in(f, slot, Vec::new(), 10.0, 12.0));
        let picks: Vec<_> = [5.0, 17.0]
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, WIDE, 0.0]])
            .map(|p| (at(f, p), 5.5))
            .collect();
        let want = 2.0 * taken(lean, [5.5; 2], WIDE, [0.0; 2]);
        let faces = split.faces().count() + 2;
        wrong.close(
            &format!("split, {lean:?}"),
            ridge(&split, &picks, faces),
            want,
        );
    }
    wrong.done();
}

/// A post 2 by 2 in the middle of the flat, inside both bands: the ridge stops on its walls carried
/// down, so what the two chamfers would take under it stays. Under `y` 4..6 they reach
/// `max(5.5 - y, y - 4.5)` deep, 2 mm2 of section, on 2 mm.
#[test]
fn a_post_on_the_flat_keeps_what_it_stands_on() {
    let f = &frames()[0];
    let doc = Document::default();
    let b = prism(f, [0.0; 2], WIDE);
    let foot = polygon(&[[4.0, -1.0], [6.0, -1.0], [6.0, 5.0], [4.0, 5.0]]);
    let post = extrude_in(f, foot, Vec::new(), 4.0, 6.0);
    let on = boolean(&b, &post, BooleanOp::Union, &mut PlainCx::new().cx(&doc));
    let on = on.unwrap().body;
    let mut wrong = Wrong::default();
    let picks = long_edges(f).map(|p| (p, 5.5));
    wrong.close("a post", ridge(&on, &picks, 12), 300.0 - 4.0);
    wrong.done();
}

/// A 20 mm cube, one upright edge cut 0.2 back at 45 degrees, both edges of the cut chamfered:
/// the ridge, or one plane where asked.
#[test]
fn a_cut_corner_is_a_ridge_or_one_plane_as_asked() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let outline = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 19.8],
        [19.8, 20.0],
        [0.0, 20.0],
    ];
    let b = extrude_in(&f, polygon(&outline), Vec::new(), 0.0, 20.0);
    let picks = |d| [([20.0, 19.8, 10.0], d), ([19.8, 20.0, 10.0], d)];
    let mut wrong = Wrong::default();
    for (d, solidcore) in [(0.2, 0.537_258), (1.0, 8.035_325)] {
        // two triangles d by d at 135 degrees, less the one over the overlap `2 d - w` of their
        // bands on the cut, its sides at 22.5 degrees
        let over = 2.0 * d - 0.2 * core::f64::consts::SQRT_2;
        let eighth = fmath::tan(core::f64::consts::PI / 8.0);
        let want = 20.0 * (d * d / core::f64::consts::SQRT_2 - over * over * eighth / 4.0);
        assert!((want - solidcore).abs() < 1e-6, "{d}: {want}");
        wrong.close(&format!("cube, {d}"), ridge(&b, &picks(d), 8), want);
        // the triangle d past each edge of the cut, less the corner already gone
        let one = 20.0 * 0.5 * ((0.2 + d) * (0.2 + d) - 0.04);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = match cut_off(&b, &picks(d), ChamfersMeet::OnePlane, proofs) {
                Ok(o) if o.faces().count() == 7 => Ok(vol(&b) - vol(&o)),
                Ok(o) => Err(format!("{} faces", o.faces().count())),
                Err(e) => Err(e.to_string()),
            };
            wrong.close(&format!("one plane, {d}"), got, one);
        }
    }
    wrong.done();
}

/// A chamfer of 4 on one edge, the other's plane coming down the far wall: at 14 it reaches the
/// foot of the chamfer of 4 and takes its plane whole. Just inside the ridge is built; just
/// outside the two are refused, naming the most the larger may be, and never made one plane.
#[test]
fn a_chamfer_that_takes_the_others_plane_whole_is_refused() {
    let f = &frames()[0];
    let b = prism(f, [0.0, 0.0], WIDE);
    let [p, q] = long_edges(f);
    let mut wrong = Wrong::default();
    for swap in [false, true] {
        let picks = |d: f64| {
            if swap {
                [(q, 4.0), (p, d)]
            } else {
                [(p, d), (q, 4.0)]
            }
        };
        let want = taken([0.0; 2], [13.99, 4.0], WIDE, [0.0; 2]);
        wrong.close("just inside", ridge(&b, &picks(13.99), 7), want);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for d in [14.01, 16.0] {
                match cut_off(&b, &picks(d), ChamfersMeet::Ridge, proofs) {
                    Ok(o) => wrong.0.push(format!("{d}: built, {}", vol(&b) - vol(&o))),
                    Err(InsertError::TooLarge { fits, .. }) if (13.989..=14.0).contains(&fits) => {}
                    Err(e) => wrong.0.push(format!("{d}: {e}")),
                }
            }
        }
    }
    wrong.done();
}
