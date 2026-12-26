// Written for solidcorex. Apache-2.0.
//! Two picked pieces of one edge parted by a slot shallower than the blend (row `PF7443`,
//! slice 3): one blend runs across under the slot's floor. One piece picked alone stops at its
//! end.
//!
//! At the depth `t` under the top the blend of the edge between two square faces takes `h(t)` in
//! from the front: `r - t` for a chamfer, `r - sqrt(r^2 - (r - t)^2)` for a round. The slot, `w`
//! wide and `d` deep, takes its own share of that away: `w` times the integral of `h` to `d`; the
//! numbers below are those integrals in closed form. Beside a foot the blend adds what it takes at
//! a top edge, and the slot takes the same share of it. The other shapes are held against the
//! whole edge blended with the slot cut by a Boolean after it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BesideWhy, BlendAsk, BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_planar::Region;

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{
    block, cut, cylinder, edge_at, edges_at, frame, mm, polygon, sound, union, vol, with_cx,
};

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const LEFT: [f64; 3] = [14.7, 0.0, 20.0];
const MIDDLE: [f64; 3] = [30.0, 0.0, 20.0];
const RIGHT: [f64; 3] = [45.3, 0.0, 20.0];

fn asked(edges: Vec<EdgeId>, round: bool, size: f64) -> BlendAsk {
    if round {
        round_ask(edges, size)
    } else {
        chamfer_ask(edges, size)
    }
}

fn blended(b: &Brep, asks: &[BlendAsk], settings: &Settings) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let opts = BlendOptions::default();
    scx_blend::blend_with(
        b,
        asks,
        &opts,
        &mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace),
    )
}

/// The blend of the edges at `at`, sound, in both modes.
fn built(case: &str, b: &Brep, at: &[[f64; 3]], round: bool, size: f64) -> [Blended; 2] {
    MODES.map(|proofs| {
        let settings = Settings::new().with_proofs(proofs);
        let done = blended(b, &[asked(edges_at(b, at), round, size)], &settings)
            .unwrap_or_else(|e| panic!("{case} {round} {size} {proofs:?}: {e:?}"));
        sound(
            &format!("{case} {round} {size} {proofs:?}"),
            &done.done.body,
        );
        done
    })
}

/// A block 60 by 30 by 20, its front top edge along x at y 0, z 20.
fn plain() -> Brep {
    block([0.0; 3], [60.0, 30.0, 20.0])
}

/// The prism of `points`, x and depth under the top, along y from `y0` to `y1`.
fn along_y(points: &[[f64; 2]], y0: f64, y1: f64) -> Brep {
    let down: Vec<[f64; 2]> = points.iter().map(|p| [p[0], -p[1]]).collect();
    with_cx(|cx| {
        let region = Region::new(polygon(&down), Vec::new(), cx.doc.resolution()).unwrap();
        // x, z in the plane, so its normal is -y
        let f = frame([0.0, 0.0, 20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(-y1), mm(-y0)), cx)
            .unwrap()
            .body
    })
}

/// The slot `w` wide and `d` deep across the front edge at x 30, its walls leaning in by `t` a mm
/// downward.
fn slot(w: f64, d: f64, t: f64) -> Brep {
    let (a, b) = (30.0 - 0.5 * w, 30.0 + 0.5 * w);
    let over = 5.0 * t;
    along_y(
        &[
            [a - over, -5.0],
            [b + over, -5.0],
            [b - d * t, d],
            [a + d * t, d],
        ],
        -1.0,
        40.0,
    )
}

/// The integrals from 0 to `d` of `h` and of `t h`.
fn taken(round: bool, r: f64, d: f64) -> [f64; 2] {
    let d = d.min(r);
    if !round {
        return [d * r - 0.5 * d * d, 0.5 * r * d * d - d * d * d / 3.0];
    }
    // over s = r - t, from r - d to r: r - sqrt(r^2 - s^2)
    let root = |s: f64| (r * r - s * s).max(0.0).sqrt();
    let area = |s: f64| 0.5 * (s * root(s) + r * r * fmath::asin(s / r));
    let first = |s: f64| -(r * r - s * s).max(0.0) * root(s) / 3.0;
    let (s0, s1) = (r - d, r);
    let h = r * d - (area(s1) - area(s0));
    let sh = 0.5 * r * (s1 * s1 - s0 * s0) - (first(s1) - first(s0));
    [h, r * h - sh]
}

/// Square and leaning slots of every depth about the blend's size, at a top edge.
#[test]
fn two_pieces_across_a_shallow_slot_are_one_blend() {
    for (round, r) in [(true, 1.0), (false, 1.0), (true, 3.0), (false, 3.0)] {
        for (w, t) in [(2.0, 0.0), (20.0, 0.0), (4.0, 0.2)] {
            for part in [0.1, 0.5, 0.999, 1.0, 1.5] {
                let d = part * r;
                let body = cut(&plain(), &slot(w, d, t));
                let case = format!("slot {w} by {d} leaning {t}");
                let [h, th] = taken(round, r, d);
                let truth = 60.0 * taken(round, r, r)[0] - w * h + 2.0 * t * th;
                for done in built(&case, &body, &[LEFT, RIGHT], round, r) {
                    let v = vol(&body) - vol(&done.done.body);
                    assert!(
                        (v - truth).abs() < 1e-5,
                        "{case} {round} {r}: {v} vs {truth}"
                    );
                    // one blend, whole under the floor
                    let faces = if part < 1.0 { 1 } else { 2 };
                    assert_eq!(done.made.len(), faces, "{case} {round} {r}");
                }
            }
        }
    }
}

/// Beside a foot, where the slot ends at a wall `d` from it.
#[test]
fn two_pieces_across_a_shallow_slot_at_a_foot_are_one_blend() {
    let step = union(&plain(), &block([0.0, -10.0, 0.0], [60.0, 10.0, 40.0]));
    for (round, r) in [(true, 2.0), (false, 2.0)] {
        for part in [0.1, 0.5, 0.999, 1.0, 1.5] {
            let d = part * r;
            let body = cut(&step, &block([29.0, 0.0, 5.0], [2.0, d, 15.0]));
            let truth = 60.0 * taken(round, r, r)[0] - 2.0 * taken(round, r, d)[0];
            for done in built(&format!("foot {d}"), &body, &[LEFT, RIGHT], round, r) {
                let v = vol(&done.done.body) - vol(&body);
                assert!((v - truth).abs() < 1e-5, "foot {d} {round}: {v} vs {truth}");
            }
        }
    }
}

/// One piece picked, or two in different sizes: each stops at its end.
#[test]
fn pieces_not_asked_alike_stop_at_the_slot() {
    let body = cut(&plain(), &slot(2.0, 1.0, 0.0));
    for pick in [LEFT, RIGHT] {
        for round in [true, false] {
            for done in built("one", &body, &[pick], round, 2.0) {
                let v = vol(&body) - vol(&done.done.body);
                let truth = 29.0 * taken(round, 2.0, 2.0)[0];
                assert!((v - truth).abs() < 1e-5, "{round}: {v} vs {truth}");
            }
        }
    }
    let asks = [
        chamfer_ask(edges_at(&body, &[LEFT]), 2.0),
        chamfer_ask(edges_at(&body, &[RIGHT]), 1.5),
    ];
    for proofs in MODES {
        let done = blended(&body, &asks, &Settings::new().with_proofs(proofs)).unwrap();
        let v = vol(&body) - vol(&done.done.body);
        assert!((v - 29.0 * (2.0 + 1.125)).abs() < 1e-5, "{v}");
    }
}

/// Openings of other shapes: the whole edge blended with the opening cut after it.
#[test]
fn slots_of_other_shapes_are_cut_through_one_blend() {
    let lean = |p: [f64; 2]| {
        let (s, c) = (fmath::sin(0.35), fmath::cos(0.35));
        [30.0 + c * p[0] - s * p[1], s * p[0] + c * p[1]]
    };
    let turned = with_cx(|cx| {
        let sides = polygon(&[[-1.0, -9.0], [1.0, -9.0], [1.0, 50.0], [-1.0, 50.0]].map(lean));
        let region = Region::new(sides, Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(19.0), mm(30.0)), cx)
            .unwrap()
            .body
    });
    let square = slot(2.0, 1.0, 0.0);
    let cases: [(&str, Brep); 8] = [
        ("turned about the vertical", turned),
        // walls that lean over it
        (
            "dovetail",
            along_y(
                &[
                    [27.0, 1.0],
                    [28.0, 0.0],
                    [28.0, -1.0],
                    [32.0, -1.0],
                    [32.0, 0.0],
                    [33.0, 1.0],
                ],
                -1.0,
                40.0,
            ),
        ),
        ("a floor in two steps", union(&square, &slot(1.0, 1.5, 0.0))),
        (
            "a round floor",
            union(
                &slot(2.0, 0.5, 0.0),
                &cylinder([30.0, -1.0, 19.5], [0.0, 1.0, 0.0], 1.0, 41.0),
            ),
        ),
        // its top 0.5 deep, its feet out of the blend's reach
        (
            "a floor that bulges",
            cut(
                &slot(4.0, 3.0, 0.0),
                &cylinder([30.0, -2.0, 17.45], [0.0, 1.0, 0.0], 2.05, 50.0),
            ),
        ),
        (
            "a floor that leans to a wall across the slot",
            with_cx(|cx| {
                let side = polygon(&[[-1.0, 5.0], [-1.0, 0.0], [3.0, -2.0], [3.0, 5.0]]);
                let region = Region::new(side, Vec::new(), cx.doc.resolution()).unwrap();
                let f = frame([28.0, 0.0, 20.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
                scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(4.0)), cx)
                    .unwrap()
                    .body
            }),
        ),
        // deeper than the blend, and not as far in
        ("a nick", block([29.0, -1.0, 14.0], [2.0, 2.0, 10.0])),
        (
            "a milled end",
            union(
                &block([29.0, -1.0, 19.0], [2.0, 2.0, 5.0]),
                &cylinder([30.0, 1.0, 19.0], [0.0, 0.0, 1.0], 1.0, 5.0),
            ),
        ),
    ];
    for (case, tool) in cases {
        let body = cut(&plain(), &tool);
        for round in [true, false] {
            let whole = built(case, &plain(), &[MIDDLE], round, 2.0);
            let truth = vol(&cut(&whole[0].done.body, &tool));
            for done in built(case, &body, &[LEFT, RIGHT], round, 2.0) {
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 1e-5, "{case} {round}: {v} vs {truth}");
            }
        }
    }
}

/// A box slot across one edge of a cube's cut corner, its near side in the cut: however far in it
/// ends, or right through, the two pieces of the edge are one chamfer.
#[test]
fn a_slot_across_a_cut_corner_does_not_ask_where_it_ends() {
    let corner = with_cx(|cx| {
        let outline = [
            [3.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [0.0, 20.0],
            [0.0, 3.0],
        ];
        let region = Region::new(polygon(&outline), Vec::new(), cx.doc.resolution()).unwrap();
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        scx_make::extrude(&region, &f, Span::new(mm(0.0), mm(20.0)), cx)
            .unwrap()
            .body
    });
    let whole = built("corner", &corner, &[[0.0, 3.0, 10.0]], false, 2.6);
    for to in [1.0, 2.0, 5.0, 29.0] {
        let tool = block([-1.0, 0.9, 8.63], [to + 1.0, 3.0, 1.5]);
        let truth = vol(&cut(&whole[0].done.body, &tool));
        let picks = [[0.0, 3.0, 4.0], [0.0, 3.0, 16.0]];
        for done in built("slot", &cut(&corner, &tool), &picks, false, 2.6) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-6, "{to}: {v} vs {truth}");
        }
    }
    // with the cut's other edge, and a hole clear of it all: right through, and 15 short of that
    let hole = cylinder([15.0, 15.0, -1.0], [0.0, 0.0, 1.0], 1.0, 22.0);
    let picks = [[3.0, 0.0, 10.0], [0.0, 3.0, 4.0], [0.0, 3.0, 16.0]];
    let through = 7_670.252_043_944;
    for (to, truth) in [(29.0, through), (5.0, through + 15.0 * 3.0 * 1.5)] {
        let tool = block([-1.0, 0.9, 8.63], [to + 1.0, 3.0, 1.5]);
        let body = cut(&cut(&corner, &hole), &tool);
        for done in built("both edges", &body, &picks, false, 2.6) {
            let v = vol(&done.done.body);
            assert!((v - truth).abs() < 1e-6, "{to}: {v} vs {truth}");
        }
    }
}

/// A rim in two arcs, parted by one slot across the disc.
#[test]
fn two_arcs_across_a_shallow_slot_are_one_blend() {
    let disc = |seam: [f64; 3]| {
        with_cx(|cx| {
            let r = mm(20.0);
            let f = frame([0.0; 3], [0.0, 0.0, 1.0], seam);
            scx_make::cylinder(&f, r, mm(10.0), cx).unwrap().body
        })
    };
    let whole = disc([0.0, 1.0, 0.0]);
    for depth in [0.5, 1.5, 3.0] {
        let tool = block([-1.0, -30.0, 10.0 - depth], [2.0, 60.0, 9.0]);
        let body = cut(&whole, &tool);
        for round in [true, false] {
            let rim = built("rim", &whole, &[[20.0, 0.0, 10.0]], round, 2.0);
            let truth = vol(&cut(&rim[0].done.body, &tool));
            let picks = [[20.0, 0.0, 10.0], [-20.0, 0.0, 10.0]];
            for done in built("arcs", &body, &picks, round, 2.0) {
                let v = vol(&done.done.body);
                assert!((v - truth).abs() < 1e-5, "{depth} {round}: {v} vs {truth}");
            }
        }
    }
}

/// Three pieces picked, a shallow slot between the first two and a bore the blend passes beside
/// between the last: one blend. The third not picked: it ends at the bore in a flat.
#[test]
fn a_slot_and_a_bore_on_one_edge_go_together() {
    let tool = union(
        &block([19.0, -1.0, 19.0], [2.0, 40.0, 5.0]),
        &cylinder([40.0, 0.0, -1.0], [0.0, 0.0, 1.0], 0.8, 30.0),
    );
    let body = cut(&plain(), &tool);
    let picks = [[1.0, 0.0, 20.0], MIDDLE, [59.0, 0.0, 20.0]];
    let whole = built("slot and bore", &plain(), &[MIDDLE], false, 2.0);
    let truth = vol(&cut(&whole[0].done.body, &tool));
    for done in built("slot and bore", &body, &picks, false, 2.0) {
        let v = vol(&done.done.body);
        assert!((v - truth).abs() < 1e-5, "{v} vs {truth}");
    }
    // the flat stands at x 40, over the bore's axis: what the whole blend takes before it
    let before = block([-1.0, -1.0, -1.0], [41.0, 40.0, 40.0]);
    let part = crate::sc::common(&cut(&whole[0].done.body, &tool), &before);
    let truth = vol(&crate::sc::common(&body, &before)) - vol(&part);
    for done in built("slot and lone bore", &body, &picks[..2], false, 2.0) {
        let v = vol(&body) - vol(&done.done.body);
        assert!((v - truth).abs() < 1e-5, "{v} vs {truth}");
    }
}

/// Something standing in the slot in the blend's way: each piece ends on its wall.
#[test]
fn pieces_across_a_slot_with_a_chip_in_it_stay_apart() {
    let tool = cut(
        &slot(4.0, 1.0, 0.0),
        &block([29.5, 0.2, 15.0], [1.0, 1.0, 4.9]),
    );
    let body = cut(&plain(), &tool);
    for done in built("chip", &body, &[LEFT, RIGHT], false, 2.0) {
        let v = vol(&body) - vol(&done.done.body);
        assert!((v - 2.0 * 28.0 * 2.0).abs() < 1e-5, "{v}");
    }
}

/// An all-spline copy: the same blend, and with geometry promotion off, where no spline face may be
/// read as the plane it is, a refusal by name; a slot the blend stays in is the ordinary blend's.
#[test]
fn a_spline_copy_is_read_only_with_promotion() {
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let shallow = twin(&cut(&plain(), &slot(2.0, 1.0, 0.0)));
    let deep = twin(&cut(&plain(), &slot(2.0, 3.0, 0.0)));
    let truth = |d: f64| 60.0 * 2.0 - 2.0 * taken(false, 2.0, d)[0];
    let ask = |b: &Brep| [chamfer_ask(vec![edge_at(b, LEFT), edge_at(b, RIGHT)], 2.0)];
    let on = Settings::new();
    let off = Settings::new().with_geometry_promotion_disabled(true);
    let taken_by =
        |b: &Brep, s: &Settings| blended(b, &ask(b), s).map(|d| vol(b) - vol(&d.done.body));
    let v = taken_by(&shallow, &on).unwrap();
    assert!((v - truth(1.0)).abs() < 1e-4, "{v}");
    for s in [&on, &off] {
        let v = taken_by(&deep, s).unwrap();
        assert!((v - truth(3.0)).abs() < 1e-4, "{v}");
    }
    // one piece picked alone ends square at its wall, whatever may be read of the faces
    for s in [&on, &off] {
        let one = [chamfer_ask(vec![edge_at(&shallow, LEFT)], 2.0)];
        let d = blended(&shallow, &one, s).unwrap();
        let v = vol(&shallow) - vol(&d.done.body);
        assert!((v - 29.0 * 2.0).abs() < 1e-4, "{v}");
    }
    assert!(matches!(
        taken_by(&shallow, &off),
        Err(InsertError::BesideOpening {
            why: BesideWhy::FreeForm,
            ..
        })
    ));
}
