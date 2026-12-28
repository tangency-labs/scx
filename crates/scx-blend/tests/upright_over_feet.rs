// Written for solidcorex. Apache-2.0.
//! A corner's upright edge blended after the two bottom edges beside it (row `PF10625`).
//!
//! The bottom chamfers, the feet, meet in a crease that ends at the upright's foot. The upright's
//! chamfer ends on both feet's planes carried on, and its lower edges meet where the crease's
//! line, carried on past the corner, comes to it: half the chamfer's setback `d` up and to each
//! side at a square corner. With `d` over twice the feet's size that is farther off than the crease
//! is long, and the chamfer ran down to the bottom plane instead.
//!
//! **The volumes.** With X and Y the distances from the corner along the two walls, the feet's
//! planes stand at `c + p Y` and `c + q X`, `p` and `q` their rises for one along the bottom, and
//! the material reaches down to the lower of the two. Over the triangle under a chamfer of `d`
//! and `e` along the walls, `min(p Y, q X)` integrates to `A^2 B^2 / (6 (A + B) p q)` with
//! `A = q d` and `B = p e`, so the chamfer adds `(h - c) d e / 2` less that: at a square corner of
//! equal sizes `(h - c) d^2 / 2 - d^3 / 12`. A boss with its foot filled loses the same.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_surface::blend::Section;
use scx_testkit::relations;

use crate::sc::{
    blended, block, edge_at, extrude_xy, mm, p3, polygon, round, sound, union, vol, with_cx,
};

const HEIGHT: f64 = 30.0;

/// An L block whose inside corner is the upright at the origin, `height` tall.
fn l_block(height: f64) -> Brep {
    let outline = [
        [0.0, 0.0],
        [0.0, 40.0],
        [-30.0, 40.0],
        [-30.0, -30.0],
        [40.0, -30.0],
        [40.0, 0.0],
    ];
    extrude_xy(polygon(&outline), Vec::new(), 0.0, height)
}

fn chamfered(b: &Brep, edges: &[EdgeId], d: f64) -> Brep {
    blended(
        b,
        edges,
        Size::Chamfer(Chamfer::Equal(mm(d))),
        Section::Chord,
    )
    .unwrap()
}

/// `b` with the two edges at height `z` beside the corner chamfered `c`.
fn feet(b: &Brep, z: f64, c: f64) -> Brep {
    let picks = [[20.0, 0.0, z], [0.0, 20.0, z]].map(|p| edge_at(b, p));
    chamfered(b, &picks, c)
}

/// What the lower edges' rise takes off a chamfer of `d` and `e` over feet of rises `p` and `q`.
fn rise(d: f64, e: f64, p: f64, q: f64) -> f64 {
    let (a, b) = (q * d, p * e);
    a * a * b * b / (6.0 * (a + b) * p * q)
}

/// `made` is sound and `added` more than `before`.
fn adds(case: &str, before: &Brep, made: &Brep, added: f64) {
    sound(case, made);
    let got = vol(made) - vol(before);
    assert!(
        (got - added).abs() < 1e-6,
        "{case}: added {got}, not {added}"
    );
}

#[test]
fn an_inside_upright_ends_on_both_feet_at_any_size() {
    for (c, d) in [
        (3.0, 2.0),
        (3.0, 6.0),
        (3.0, 6.03),
        (3.0, 10.0),
        (1.0, 20.0),
    ] {
        let b = feet(&l_block(HEIGHT), 0.0, c);
        let made = chamfered(&b, &[edge_at(&b, [0.0, 0.0, 15.0])], d);
        let added = (HEIGHT - c) * d * d / 2.0 - rise(d, d, 1.0, 1.0);
        adds(&format!("foot {c}, upright {d}"), &b, &made, added);
    }
}

#[test]
fn feet_at_the_top_too_are_both_kept() {
    let b = feet(&feet(&l_block(HEIGHT), 0.0, 2.0), HEIGHT, 3.0);
    let made = chamfered(&b, &[edge_at(&b, [0.0, 0.0, 15.0])], 10.0);
    let added = (HEIGHT - 5.0) * 50.0 - 2.0 * rise(10.0, 10.0, 1.0, 1.0);
    adds("both ends", &b, &made, added);
}

/// `first` back from `e` along the face it shares with the edge at `near`, `second` along the other.
fn unequal(b: &Brep, e: EdgeId, near: [f64; 3], first: f64, second: f64) -> BlendAsk {
    let of = |x: EdgeId| -> Vec<_> { b.edge(x).unwrap().fins().map(|f| f.face).collect() };
    let other = of(edge_at(b, near));
    BlendAsk {
        edges: vec![e],
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(first),
            second: mm(second),
            along: of(e).into_iter().find(|f| other.contains(f)).unwrap(),
        }),
        section: Section::Chord,
    }
}

fn asked(b: &Brep, asks: &[BlendAsk]) -> Brep {
    with_cx(|cx| blend(b, asks, cx)).unwrap().done.body
}

/// Each foot 1 up its wall and 3 back along the bottom, the upright 12 and 7. Feet of unlike slants
/// are not this row's: the end closes on the squarer of the two alone (row `PF922`).
#[test]
fn slanted_feet_and_an_unequal_upright_keep_their_planes() {
    let l = l_block(HEIGHT);
    let foot = |p: [f64; 3]| unequal(&l, edge_at(&l, p), [p[0], p[1], HEIGHT], 1.0, 3.0);
    let b = asked(&l, &[foot([20.0, 0.0, 0.0]), foot([0.0, 20.0, 0.0])]);
    let up = edge_at(&b, [0.0, 0.0, 15.0]);
    let made = asked(&b, &[unequal(&b, up, [20.0, 0.0, HEIGHT], 12.0, 7.0)]);
    let rises = 1.0 / 3.0;
    let added = (HEIGHT - 1.0) * 42.0 - rise(12.0, 7.0, rises, rises);
    adds("slanted", &b, &made, added);
}

/// A round's section leaves out its quarter disc. Over what is left of the square, `min(X, Y)`
/// integrates to twice `r k^2 / 2 - k^3 / 3 - r^3 (pi / 8 - 1 / 4) + r^3 / (6 sqrt 2)`, `k` the
/// `r (1 - 1 / sqrt 2)` its middle stands off each wall.
#[test]
fn a_round_upright_ends_on_both_feet_at_any_size() {
    let b = feet(&l_block(HEIGHT), 0.0, 1.0);
    for r in [3.0_f64, 10.0, 20.0] {
        let k = r * (1.0 - FRAC_1_SQRT_2);
        let half =
            r * k * k / 2.0 - k * k * k / 3.0 + r * r * r * (FRAC_1_SQRT_2 / 6.0 - PI / 8.0 + 0.25);
        let up = edge_at(&b, [0.0, 0.0, 15.0]);
        let made = round(&b, &[up], r).unwrap();
        let added = (HEIGHT - 1.0) * r * r * (1.0 - PI / 4.0) - 2.0 * half;
        adds(&format!("round {r}"), &b, &made, added);
    }
}

#[test]
fn a_boss_s_upright_ends_on_both_fillings_of_its_foot() {
    let plate = block([-30.0, -30.0, -5.0], [100.0, 100.0, 5.0]);
    let b = union(&plate, &block([0.0; 3], [40.0, 40.0, HEIGHT]));
    let b = feet(&b, 0.0, 3.0);
    for d in [6.0, 10.0] {
        let made = chamfered(&b, &[edge_at(&b, [0.0, 0.0, 15.0])], d);
        let lost = 27.0 * d * d / 2.0 - rise(d, d, 1.0, 1.0);
        adds(&format!("boss {d}"), &b, &made, -lost);
    }
}

/// Lower edges that would meet on or above the block's top, or on or above the upper ones where the
/// top has feet too, make no one flat, and none is made.
#[test]
fn an_upright_too_wide_for_its_height_is_refused() {
    let low = feet(&l_block(10.0), 0.0, 3.0);
    let both = feet(&feet(&l_block(10.0), 0.0, 2.0), 10.0, 2.0);
    for (b, fits, most) in [(low, 13.9, 14.0), (both, 5.9, 6.0)] {
        let up = [edge_at(&b, [0.0, 0.0, 5.0])];
        // what the chamfer adds between the ends, each a foot at the bottom and, where there is one,
        // at the top
        let ends = if most > 10.0 { 1.0 } else { 2.0 };
        let feet = if most > 10.0 { 3.0 } else { 4.0 };
        let added = (10.0 - feet) * fits * fits / 2.0 - ends * rise(fits, fits, 1.0, 1.0);
        adds("just below", &b, &chamfered(&b, &up, fits), added);
        for d in [most, most + 1e-4, most + 4.0] {
            let size = Size::Chamfer(Chamfer::Equal(mm(d)));
            let made = blended(&b, &up, size, Section::Chord);
            assert!(made.is_err(), "{d}: {}", vol(&made.unwrap()));
        }
    }
}

/// A round's lower edges meet higher than the feet by what its middle stands off the walls, so at the radius that
/// brings them to the block's top they meet in the middle of the arc the round ends on there, `7`
/// off the straight line between its ends; with feet at the top too, where the upper edges meet. The
/// volume is right there and no two faces cross, but the round's face is pinched to a point.
///
/// On the planes, their nets, and turned, proved and sampled.
#[test]
fn a_round_whose_lower_edges_come_to_its_upper_end_is_refused() {
    let low = feet(&l_block(10.0), 0.0, 3.0);
    let both = feet(&feet(&l_block(10.0), 0.0, 2.0), 10.0, 2.0);
    let size = |k: f64| k / (1.0 - FRAC_1_SQRT_2);
    let turn = relations::turned();
    for (case, plain, most) in [("low", &low, 7.0), ("both", &both, 3.0)] {
        let nets = scx_bodyq::nurbs_twin(plain, &[]).unwrap().body;
        let turned = relations::moved(plain, &turn).unwrap();
        let middle = p3([0.0, 0.0, 5.0]);
        let bodies = [
            ("planes", plain, middle),
            ("nets", &nets, middle),
            ("turned", &turned, turn.point(middle)),
        ];
        // the nets are slow, and the feet at the top change nothing in how they are read
        for (on, b, up) in bodies
            .into_iter()
            .filter(|b| case == "low" || b.0 != "nets")
        {
            let up = [edge_at(b, [up.x, up.y, up.z])];
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let made = |off: f64| {
                    let ask = BlendAsk {
                        edges: up.to_vec(),
                        size: Size::Radius(mm(size(most + off))),
                        section: Section::Circle,
                    };
                    in_mode(proofs, |cx| blend(b, &[ask], cx)).map(|d| d.done.body)
                };
                for off in [-0.01, -1e-4] {
                    let at = format!("{case} {on} {proofs:?} {off}");
                    let m = made(off).unwrap_or_else(|e| panic!("{at}: {}", e.name()));
                    sound(&at, &m);
                    if case == "low" && off == -0.01 {
                        assert!(
                            (vol(&m) - 33_223.715_630_267).abs() < 1e-6,
                            "{at}: {}",
                            vol(&m)
                        );
                    }
                }
                for (off, why) in [
                    (-2e-6, "blend_end_faces"),
                    (0.0, "blend_end_faces"),
                    (2e-6, "blend_end_faces"),
                    (0.01, "blend_breaks_through"),
                    (0.5, "blend_breaks_through"),
                ] {
                    let at = format!("{case} {on} {proofs:?} {off}");
                    match made(off) {
                        Ok(m) => panic!("{at}: built, {}", vol(&m)),
                        Err(e) => assert_eq!(e.name(), why, "{at}"),
                    }
                }
            }
        }
    }
}

fn in_mode<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let settings = Settings::new().with_proofs(proofs);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}
