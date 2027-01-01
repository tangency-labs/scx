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
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, extrude_xy, mm, p2, sound, union, vol};

const R: f64 = 3.25;
const G: f64 = 1.5;
const UP: [f64; 3] = [0.0, 0.0, 1.0];

fn round(b: &Brep, at: [f64; 3], proofs: Proofs) -> Result<Brep, InsertError> {
    round_by(b, at, R, proofs)
}

fn round_by(b: &Brep, at: [f64; 3], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge_at(b, at)],
        size: Size::Radius(mm(r)),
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

/// A boss of radius 1.3 and 0.6 high on a disc of radius 17, its foot rounded by 3.6: the ball rests on the rim and
/// reaches over the axis and back. Upright or leaning the round is the same one, and a mast on the boss is in its way.
///
/// The ball's middle is 3.6 over the disc and `m = 1.3 + sqrt(3.6² - 3²)` = 3.289975 off the axis. The fill is turned
/// about the axis, `3.6 - sqrt(3.6² - (m - x)²)` high at `x` from it.
#[test]
fn a_boss_thinner_than_its_foot_s_ball_takes_it_however_it_stands() {
    let (ball, wide, high): (f64, f64, f64) = (3.6, 1.3, 0.6);
    let m = wide + (ball * ball - (ball - high) * (ball - high)).sqrt();
    let n = 20_000;
    let fill: f64 = (0..n)
        .map(|i| {
            let x = wide + (m - wide) * (f64::from(i) + 0.5) / f64::from(n);
            let height = ball - (ball * ball - (m - x) * (m - x)).sqrt();
            TAU * x * height * (m - wide) / f64::from(n)
        })
        .sum();
    for up in [UP, [0.48, -0.36, 0.8]] {
        // `far` along `up`, and `out` square to it
        let at = |far: f64, out: f64| {
            let side = (up[0] * up[0] + up[2] * up[2]).sqrt();
            [
                up[0] * far + up[2] / side * out,
                up[1] * far,
                up[2] * far - up[0] / side * out,
            ]
        };
        let part = union(
            &cylinder(at(-4.0, 0.0), up, 17.0, 4.0),
            &cylinder(at(-2.0, 0.0), up, wide, 2.0 + high),
        );
        let mast = union(&part, &cylinder(at(-1.0, 0.0), up, 0.5, 8.0));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let foot = at(0.0, wide);
            let done = round_by(&part, foot, ball, proofs)
                .unwrap_or_else(|e| panic!("{up:?}, {proofs:?}: {e}"));
            let off = vol(&done) - vol(&part) - fill;
            assert!(off.abs() < 1e-4, "{up:?}, {proofs:?}: off {off:e}");
            sound("a thin boss", &done);
            let held = round_by(&mast, foot, ball, proofs).map(|d| vol(&d) - vol(&mast));
            assert!(held.is_err(), "{up:?}, {proofs:?}: {held:?}");
        }
    }
}

/// The foot's fill of a boss of radius `wide` and `high`, by the ball of `r`, as a whole turn.
fn thin_fill(r: f64, wide: f64, high: f64) -> f64 {
    let s = (r * r - (r - high) * (r - high)).sqrt();
    let n = 20_000;
    (0..n)
        .map(|i| {
            let x = s * (f64::from(i) + 0.5) / f64::from(n);
            TAU * (wide + x) * (r - (r * r - (s - x) * (s - x)).sqrt()) * s / f64::from(n)
        })
        .sum()
}

/// `b` turned about a level line through the origin by `lean`, and where `p` goes.
fn leaning(b: &Brep, p: [f64; 3], lean: f64) -> (Brep, [f64; 3]) {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.6, 0.8, 0.0), lean).unwrap();
    let (doc, mut draft) = (Document::default(), b.clone().into_draft());
    draft.transform(&turn, &doc).unwrap();
    let p = turn.apply(Point3::new(p[0], p[1], p[2]));
    let b = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
    (b, [p.x, p.y, p.z])
}

/// `clear` gains `fill` by the ball of `r` at `at` and each of `held` is refused, upright and leaning, in both modes,
/// and as nets up to a lean of `nets_to`.
fn told_leaning(
    r: f64,
    at: [f64; 3],
    clear: &[(&str, Brep)],
    fill: f64,
    held: &[(&str, Brep)],
    nets_to: f64,
) {
    for lean in [0.0, 0.35, 0.8] {
        for (nets, proofs) in [
            (false, Proofs::Prove),
            (false, Proofs::Sample),
            (true, Proofs::Sample),
        ] {
            if nets && lean > nets_to {
                continue;
            }
            let stood = |b: &Brep| {
                let (b, p) = leaning(b, at, lean);
                if nets {
                    (scx_bodyq::nurbs_twin(&b, &[]).unwrap().body, p)
                } else {
                    (b, p)
                }
            };
            for (what, b) in clear {
                let what = format!("{what}, {lean}, nets {nets}, {proofs:?}");
                let (b, p) = stood(b);
                let done = round_by(&b, p, r, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
                let off = vol(&done) - vol(&b) - fill;
                assert!(off.abs() < 1e-4, "{what}: off {off:e}");
                sound(&what, &done);
            }
            for (what, b) in held {
                let (b, p) = stood(b);
                let e = round_by(&b, p, r, proofs).map(|d| vol(&d) - vol(&b));
                assert!(e.is_err(), "{what}, {lean}, nets {nets}, {proofs:?}: {e:?}");
            }
        }
    }
}

/// A boss of radius 0.5 and 0.1 high, its foot rounded by 3.6. The ball's middle is `0.5 + sqrt(3.6² - 3.5²)` =
/// 1.342615 off the axis, so it reaches 2.257385 past it, far over the boss's other side: a bar level with its
/// middle is in its way 1.4 from the axis and clear of it 2.6 from there.
#[test]
fn a_bar_beside_a_thin_boss_is_in_the_way_as_far_as_the_ball_reaches_past_the_axis() {
    let part = |to: f64| {
        let b = union(
            &cylinder([0.0, 0.0, -4.0], UP, 17.0, 4.0),
            &cylinder([0.0, 0.0, -1.0], UP, 0.5, 1.1),
        );
        let b = union(&b, &block([-12.0, -0.5, -1.0], [1.0, 1.0, 5.0]));
        union(&b, &block([-11.5, -0.2, 3.3], [11.5 - to, 0.4, 0.6]))
    };
    let fill = thin_fill(3.6, 0.5, 0.1);
    let clear = [("a bar clear of the ball", part(2.6))];
    let held = [("a bar in its way", part(1.4))];
    told_leaning(3.6, [0.0, 0.5, 0.0], &clear, fill, &held, 1.0);
}

/// A thin boss on a plate's corner, or on the corner of a notch in it, so that its foot is a quarter or three quarters
/// of a turn. The ball beside the foot's middle is over the boss's other side, where there is no foot.
#[test]
fn a_mast_across_the_axis_from_an_open_foot_is_in_the_ball_s_way() {
    let quarter = block([-17.0, -17.0, -4.0], [17.0, 17.0, 4.0]);
    let three = cut(
        &block([-17.0, -17.0, -4.0], [34.0, 34.0, 4.0]),
        &block([0.0, 0.0, -5.0], [18.0, 18.0, 6.0]),
    );
    for (plate, turn) in [(quarter, 0.25), (three, 0.75)] {
        let part = union(&plate, &cylinder([0.0; 3], UP, 1.3, 0.6));
        let mast = |x: f64| union(&part, &cylinder([x, x, 0.3], UP, 0.03, 7.0));
        // the ball reaches 0.310025 past the axis
        let clear = [("alone", part.clone()), ("a mast past it", mast(0.3))];
        let held = [("a mast in its way", mast(0.1))];
        let s = -1.3 * 0.5_f64.sqrt();
        let fill = turn * thin_fill(3.6, 1.3, 0.6);
        // a leaning mast of nets takes seconds to compare
        told_leaning(3.6, [s, s, 0.0], &clear, fill, &held, 0.0);
    }
    // three quarters of a boss thinner still: a post across the axis from the notch, where no part of the ball is that
    // reaches past the axis
    let three = cut(
        &block([-17.0, -17.0, -4.0], [34.0, 34.0, 4.0]),
        &block([0.0, 0.0, -5.0], [18.0, 18.0, 6.0]),
    );
    let part = union(&three, &cylinder([0.0; 3], UP, 0.5, 0.1));
    let post = |x: f64, y: f64| union(&part, &cylinder([x, y, -1.0], UP, 0.2, 9.0));
    let s = -0.5 * 0.5_f64.sqrt();
    let clear = [("a post across from the notch", post(-1.35, -1.35))];
    let held = [("a post across from the foot", post(-1.9, 0.6))];
    let fill = 0.75 * thin_fill(3.6, 0.5, 0.1);
    told_leaning(3.6, [s, s, 0.0], &clear, fill, &held, 1.0);
}

/// Too small a budget ends the round as a spent one, and a stop as a stop, also where the ball's part past the axis is
/// compared by itself.
#[test]
fn a_thin_boss_s_foot_ends_by_its_budget_or_its_stop() {
    let part = union(
        &block([-17.0, -17.0, -4.0], [17.0, 17.0, 4.0]),
        &cylinder([0.0; 3], UP, 1.3, 0.6),
    );
    let part = union(&part, &cylinder([0.3, 0.3, 0.3], UP, 0.03, 7.0));
    let s = -1.3 * 0.5_f64.sqrt();
    let run = |grant: u64, stopped: bool| {
        let settings = Settings::new().with_budget(grant);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: vec![edge_at(&part, [s, s, 0.0])],
            size: Size::Radius(mm(3.6)),
            section: Section::Circle,
        };
        blend(&part, &[ask], &mut cx).map(|d| d.done.body.faces().len())
    };
    let said = format!("{:?}", run(u64::MAX, true));
    assert!(said.contains("Stopped"), "{said}");
    let mut grant = 1_u64;
    while let Err(e) = run(grant, false) {
        let said = format!("{e:?}");
        assert!(said.contains("Exhausted"), "{grant}: {said}");
        grant += grant.div_ceil(9);
    }
    assert!(grant > 1000, "{grant}");
}
