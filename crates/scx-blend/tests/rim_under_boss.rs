// Written for solidcorex. Apache-2.0.
//! A round of a bar's top rim that ends just inside the far side of a boss (row `PF9323`): the boss
//! hangs over the round by a slit a hair deep, which its walls carried down fill. The slit's tip,
//! where the round, the boss's underside and the filled column's end are within coincidence of each
//! other, is the column's end on the underside, and the round's piece there is inside the column.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, EdgeOverflow, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{cylinder, edge_at, mm, union, vol};

/// The bar's radius and height, and how far the boss stands off its axis.
const BAR: [f64; 2] = [12.0, 24.0];
const OFF: f64 = 0.5;

/// The boss's radius and the round's.
const SHAPES: [[f64; 2]; 2] = [[7.0, 4.6], [10.0, 1.6]];

/// How far under the bar's top a round of `r` lies at `rho` from the axis.
fn depth(r: f64, rho: f64) -> f64 {
    let t = (rho - (BAR[0] - r)).max(0.0);
    r - (r * r - t * t).sqrt()
}

/// The middle sum of `f` over `[a, b]`.
fn summed(n: u32, [a, b]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    let step = (b - a) / f64::from(n);
    let at = |i: u32| a + (f64::from(i) + 0.5) * step;
    (0..n).map(|i| f(at(i))).sum::<f64>() * step
}

/// The slit under a boss of radius `foot`: the round's depth over the boss's disc past the round's
/// contact circle, on the rays from the bar's axis.
fn slit([foot, r]: [f64; 2]) -> f64 {
    let contact = BAR[0] - r;
    2.0 * summed(20_000, [0.0, PI], |a| {
        let (s, c) = (fmath::sin(a), fmath::cos(a));
        let out = OFF * c + (foot * foot - OFF * OFF * s * s).sqrt();
        if out <= contact {
            return 0.0;
        }
        summed(40, [contact, out], |rho| depth(r, rho) * rho)
    })
}

/// The rounded bar alone.
fn bar(r: f64) -> f64 {
    let [big, high] = BAR;
    let taken = summed(200_000, [big - r, big], |rho| {
        2.0 * PI * rho * depth(r, rho)
    });
    PI * big * big * high - taken
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn clean(what: &str, b: &Brep, proofs: Proofs) {
    let found = under(proofs, |cx| {
        scx_check::check(b, cx, scx_check::Scope::Full).unwrap()
    });
    assert!(found.is_clean(), "{what}: {found:?}");
}

/// Upright, turned, and as nets: the slit is filled and the rest of the round is as asked, kept to the
/// boss's edges or rolled past them, in both modes.
#[test]
fn a_round_that_ends_a_hair_inside_a_boss_fills_the_slit_under_it() {
    let turn = Affine::rotation(Point3::new(3.0, -2.0, 1.0), Vec3::new(0.3, -0.5, 0.8), 0.7);
    let turn = turn.unwrap();
    let rim = Point3::new(-BAR[0], 0.0, BAR[1]);
    let turned_rim = turn.apply_line(rim, Vec3::new(0.0, 0.0, 1.0)).0;
    for shape @ [foot, r] in SHAPES {
        let boss = cylinder([OFF, 0.0, 21.0], [0.0, 0.0, 1.0], foot, 6.0);
        let made = union(&cylinder([0.0; 3], [0.0, 0.0, 1.0], BAR[0], BAR[1]), &boss);
        let want = bar(r) + 3.0 * PI * foot * foot + slit(shape);
        let turned = {
            let mut draft = made.edit();
            draft.transform(&turn, &Document::default()).unwrap();
            draft.finish(&Document::default()).unwrap().0
        };
        let nets = scx_bodyq::nurbs_twin(&made, &[]).unwrap().body;
        for (how, body, at) in [
            ("upright", &made, rim),
            ("turned", &turned, turned_rim),
            ("nets", &nets, rim),
        ] {
            let edge = edge_at(body, [at.x, at.y, at.z]);
            for edge_overflow in [EdgeOverflow::KeepEdges, EdgeOverflow::RollPast] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("boss {foot} round {r} {how} {edge_overflow:?} {proofs:?}");
                    let ask = BlendAsk {
                        edges: vec![edge],
                        size: Size::Radius(mm(r)),
                        section: Section::Circle,
                    };
                    let opts = BlendOptions {
                        edge_overflow,
                        ..BlendOptions::default()
                    };
                    let got = under(proofs, |cx| blend_with(body, &[ask], &opts, cx))
                        .unwrap_or_else(|e| panic!("{what}: {e}"));
                    let got = got.done.body;
                    // a tenth of the slit at most: 1.5e-4 and 6.2e-4 mm3
                    let off = vol(&got) - want;
                    assert!(off.abs() < 2e-5, "{what}: {off:e} off");
                    clean(&what, &got, proofs);
                }
            }
        }
    }
}

/// The step that lost it, alone: the rounded bar with the boss standing on it, over the slit, and the
/// column that fills the slit from below, in both orders.
#[test]
fn a_column_fills_the_slit_it_ends_on() {
    for shape @ [foot, r] in SHAPES {
        let alone = cylinder([0.0; 3], [0.0, 0.0, 1.0], BAR[0], BAR[1]);
        let edge = edge_at(&alone, [BAR[0], 0.0, BAR[1]]);
        let rounded = crate::sc::round(&alone, &[edge], r).unwrap();
        let on = |z: f64, h: f64| cylinder([OFF, 0.0, z], [0.0, 0.0, 1.0], foot, h);
        let bossed = union(&rounded, &on(24.0, 3.0));
        let column = on(10.0, 14.0);
        let want = bar(r) + 3.0 * PI * foot * foot + slit(shape);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (order, a, b) in [("bar", &bossed, &column), ("column", &column, &bossed)] {
                let what = format!("boss {foot} round {r}, {order} first, {proofs:?}");
                let got = under(proofs, |cx| boolean(a, b, BooleanOp::Union, cx))
                    .unwrap_or_else(|e| panic!("{what}: {e}"));
                let off = vol(&got.body) - want;
                assert!(off.abs() < 2e-5, "{what}: {off:e} off");
                clean(&what, &got.body, proofs);
            }
        }
    }
}
