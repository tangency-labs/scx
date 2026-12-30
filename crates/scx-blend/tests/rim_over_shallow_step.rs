// Written for solidcorex. Apache-2.0.
//! Row `PF12186`: a round that rests on the rim of a round ledge, or on the edge of a ledge that is a convex
//! cylinder, over a step so shallow that the ball would stand in the floor beyond it.
//!
//! **Truth**, by hand. In the section, `u` out from the wall, the ball of 3.25 touches the wall and passes through
//! the ledge's edge 1.5 out, so its middle is `h = sqrt(3.25² - 1.75²)` over that edge and its lowest place
//! `3.25 - h` = 0.511387 under it. A floor 0.8 under the edge is clear, one 0.3 under it is not. The fill
//! is `h - sqrt(3.25² - (3.25 - u)²)` high over a flat ledge.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::TAU;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, extrude_xy, mm, p2, sound, union, vol};

const R: f64 = 3.25;
const G: f64 = 1.5;
const UP: [f64; 3] = [0.0, 0.0, 1.0];

fn round(b: &Brep, at: [f64; 3], proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(b, at)],
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

/// The ball's height over the ledge's edge at `u`.
fn ball(u: f64) -> f64 {
    (R * R - (R - G) * (R - G)).sqrt() - (R * R - (R - u) * (R - u)).sqrt()
}

/// The sum over the ledge of `f(u)`.
fn over_ledge(f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    (0..n)
        .map(|i| {
            let s = (f64::from(i) + 0.5) / f64::from(n);
            f(G * s * s) * 2.0 * G * s / f64::from(n)
        })
        .sum()
}

/// `clear` takes the round and gains `fill`, or is only sound where that is not given; each of `held` is refused.
fn told(what: &str, at: [f64; 3], clear: &Brep, fill: Option<f64>, held: &[Brep]) {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let done = round(clear, at, proofs).unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e}"));
        let gained = vol(&done) - vol(clear);
        let off = (gained - fill.unwrap_or(gained)).abs();
        assert!(
            gained > 1.0 && off < 1e-4,
            "{what}, {proofs:?}: {gained}, off {off:e}"
        );
        sound(what, &done);
        for (i, b) in held.iter().enumerate() {
            let e = round(b, at, proofs).map(|d| vol(&d) - vol(b));
            assert!(e.is_err(), "{what}, {i}, {proofs:?}: {e:?}");
        }
    }
}

/// A boss of radius 8 on a round ledge 1.5 wide, `deep` over a plate.
fn boss(deep: f64) -> Brep {
    let plate = block([-30.0, -30.0, -10.0], [60.0, 60.0, 10.0 - deep]);
    let ledge = cylinder([0.0, 0.0, -5.0], UP, 8.0 + G, 5.0);
    union(
        &union(&plate, &ledge),
        &cylinder([0.0, 0.0, -5.0], UP, 8.0, 14.0),
    )
}

#[test]
fn a_boss_s_foot_on_a_round_ledge_is_clear_of_the_plate_under_it() {
    let fill = over_ledge(|u| ball(u) * TAU * (8.0 + u));
    // a low pad on the plate in one place, under the ball there
    let pad = union(&boss(0.8), &block([10.8, -0.5, -3.0], [1.0, 1.0, 2.7]));
    let foot = [0.0, 8.0, 0.0];
    told(
        "a boss",
        foot,
        &boss(0.8),
        Some(fill),
        &[boss(0.3), pad.clone()],
    );
    let twin = |b: &Brep| scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    told(
        "a boss of nets",
        foot,
        &twin(&boss(0.8)),
        Some(fill),
        &[twin(&boss(0.3))],
    );
}

/// A low boss over a plate's corner, its axis on the corner or beside it, so its foot is an open arc and the ball
/// rests on the top rim; on the boss a mast `inside` its rim.
#[test]
fn a_low_boss_s_foot_at_a_corner_is_clear_of_a_mast_on_the_boss() {
    for at in [30.0, 28.0] {
        let part = |inside: f64| {
            let b = union(
                &block([-30.0, -30.0, -10.0], [60.0, 60.0, 10.0]),
                &cylinder([at, at, 0.0], UP, 8.0, G),
            );
            union(&b, &cylinder([at, at, 0.0], UP, 8.0 - inside, 7.0))
        };
        let quarter = over_ledge(|z| ball(z) * TAU / 4.0 * (8.0 + 0.5 * ball(z)));
        let s = at - 8.0 * 0.5_f64.sqrt();
        let what = format!("a boss at {at}");
        let fill = (at > 29.0).then_some(quarter);
        told(&what, [s, s, 0.0], &part(0.8), fill, &[part(0.3)]);
    }
}

/// The corner of a counterbore, its shoulder 1.5 wide round a hole, with a shelf `deep` under it in the hole.
#[test]
fn a_counterbore_s_corner_on_a_narrow_shoulder_is_clear_of_a_shelf_in_the_hole() {
    // the last with the ball's centre as far from the axis as the ball is large
    for bore in [12.0, 2.0 * R] {
        let part = |deep: f64, shelf: f64| {
            let b = block([-20.0, -20.0, -20.0], [40.0, 40.0, 30.0]);
            let b = cut(&b, &cylinder([0.0, 0.0, 0.0], UP, bore, 11.0));
            let b = cut(&b, &cylinder([0.0, 0.0, -deep], UP, bore - G, 11.0));
            cut(&b, &cylinder([0.0, 0.0, -21.0], UP, shelf, 22.0))
        };
        let fill = over_ledge(|u| ball(u) * TAU * (bore - u));
        let at = [0.0, bore, 0.0];
        let what = format!("bore {bore}");
        told(&what, at, &part(0.8, 1.0), Some(fill), &[part(0.3, 1.0)]);
        // no shelf
        told(&what, at, &part(0.8, bore - G), Some(fill), &[]);
    }
}

/// A ledge that is a convex cylinder along the wall's foot, 0.1 lower at its edge, over a flat floor `deep` under
/// that edge.
#[test]
fn a_foot_on_a_rounded_ledge_is_clear_of_the_floor_under_it() {
    // the ledge's arc from the foot level to its edge, of radius 11.3
    let big = (G * G + 0.01) / 0.2;
    let part = |deep: f64| {
        let low = -0.1 - deep;
        extrude_xy(
            vec![
                Segment::line(p2(-6.0, -8.0), p2(20.0, -8.0)),
                Segment::line(p2(20.0, -8.0), p2(20.0, low)),
                Segment::line(p2(20.0, low), p2(G, low)),
                Segment::line(p2(G, low), p2(G, -0.1)),
                Segment::arc(p2(0.0, -big), p2(G, -0.1), p2(0.0, 0.0), Sense::Forward),
                Segment::line(p2(0.0, 0.0), p2(0.0, 9.0)),
                Segment::line(p2(0.0, 9.0), p2(-6.0, 9.0)),
                Segment::line(p2(-6.0, 9.0), p2(-6.0, -8.0)),
            ],
            vec![],
            0.0,
            20.0,
        )
    };
    let fill = 20.0 * over_ledge(|u| ball(u) - 0.1 + big - (big * big - u * u).sqrt());
    // a pad on the floor whose top is just under the lip. There, 0.04 under the edge, the ball reaches 4.936 out
    let pad = |x: f64| union(&part(0.8), &block([x, -1.5, 4.0], [0.2, 1.36, 11.0]));
    let foot = [0.0, 0.0, 10.0];
    let held = [part(0.3), pad(3.1), pad(4.6), pad(4.8)];
    told("a rounded ledge", foot, &part(0.8), Some(fill), &held);
    for x in [4.95, 5.1] {
        told("a pad past the ball", foot, &pad(x), Some(fill), &[]);
    }
}
