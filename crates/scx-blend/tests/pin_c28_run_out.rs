// Written for solidcorex. Apache-2.0.
//! A round stops at the end of the span picked: the spans past a bore, a rib or a notch stay
//! sharp (row `PF7217`, solidcore's #34776). Its tests in `blend.rs` and `blend_room.rs`; those of
//! its planner's own readings (`limits`, `has_stops`, a carrier bent past its trim) have no
//! counterpart here and are held by what the blend leaves.
//!
//! One answer differs from solidcore's on purpose. Where a bore reaches less far past the foot
//! than the round does, the ordinary round runs on to the bore's farthest point and is capped
//! there (`docs/04`, 2026-12-03, row `LP1-NG4`), so what it takes grows evenly with its size;
//! solidcore fills to the bore's wall up to the size the bore closes, and past it stops flat at
//! the pick's end, y = 17.62. The span past the bore is sharp in both. One rule for both kinds of
//! end is row `PF7443`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::InsertError;
use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{Where, block, classify, cut, edge_at, frame, mm, round, sound, union, with_cx};

/// Every case of a test that went wrong, said together.
#[derive(Default)]
struct Wrong(Vec<String>);

impl Wrong {
    fn say(&mut self, what: String) {
        self.0.push(what);
    }

    /// `r` built and sound; what it is.
    fn built(&mut self, what: &str, r: Result<Brep, InsertError>) -> Option<Brep> {
        match r {
            Err(e) => {
                self.say(format!("{what}: refused: {e:.300}"));
                None
            }
            Ok(o) => {
                sound(what, &o);
                Some(o)
            }
        }
    }

    /// Each point of `at` in `b` is where it should be.
    fn hold(&mut self, what: &str, b: &Brep, at: &[([f64; 3], Where)]) {
        for &(p, want) in at {
            let got = classify(b, p);
            if got != want {
                self.say(format!("{what}: {p:?} is {got:?}, not {want:?}"));
            }
        }
    }

    /// `after` holds `want` more than `before`, within what the two volumes state of their own
    /// error and the closed form's rounding.
    fn gains(&mut self, what: &str, before: &Brep, after: &Brep, want: f64) {
        let [a, b] = [before, after].map(|x| {
            scx_mass::volume(
                x,
                scx_mass::RelAccuracy::new(1e-12).unwrap(),
                &mut scx_brep::op::Scratch::new(),
                &mut scx_num::budget::Budget::unlimited(),
                &scx_num::budget::Stop::new(),
            )
            .unwrap()
        });
        let stated = a.error + b.error;
        let off = b.value - a.value - want;
        if off.abs() > stated + 64.0 * f64::EPSILON * b.value {
            self.say(format!(
                "{what}: off {want} by {off:e}, past the stated {stated:e}"
            ));
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

use Where::{Inside, Outside};

fn round_at(b: &Brep, at: &[[f64; 3]], r: f64) -> Result<Brep, InsertError> {
    let edges: Vec<_> = at.iter().map(|&p| edge_at(b, p)).collect();
    round(b, &edges, r)
}

/// A bore of radius 3 along (1/2, 0, -cos 30) that meets the plane z = `z` in an ellipse about
/// (`x`, `y`), of half axes `3 / cos 30` along x and 3 along y.
fn bore(x: f64, y: f64, z: f64) -> Brep {
    let (s, c) = (0.5, 0.75_f64.sqrt());
    let base = [x - (36.0 - z) * s / c, y, 36.0];
    let f = frame(base, [s, 0.0, -c], [-c, 0.0, -s]);
    with_cx(|cx| scx_make::cylinder(&f, mm(3.0), mm(75.0), cx).unwrap().body)
}

/// How far the ellipse's centre is behind the foot it reaches 1.35 past.
fn behind() -> f64 {
    3.0 / 0.75_f64.sqrt() - 1.35
}

/// A shelf at z = 12 that meets a wall at x = 25, its foot along y from 0 to 40; a rib across the
/// foot from y = 7 to 11 if `rib`; and at each of `ports` a bore whose ellipse on the shelf
/// reaches 1.35 past the foot, between the two round sizes asked below.
fn bored_step(rib: bool, ports: &[f64]) -> Brep {
    let mut b = cut(
        &block([0.0; 3], [60.0, 40.0, 30.0]),
        &block([25.0, -1.0, 12.0], [36.0, 42.0, 19.0]),
    );
    if rib {
        b = union(&b, &block([24.0, 7.0, 11.0], [23.0, 4.0, 10.0]));
    }
    for &y in ports {
        b = cut(&b, &bore(25.0 - behind(), y, 12.0));
    }
    b
}

/// What a bore of [`bored_step`] keeps of a round `r` run up to its middle, y = `y` of the bore:
/// the round's section, `z` up to `r (1 - cos t)` at `r (1 - sin t)` past the foot, times how far
/// the bore's wall stands back from its middle there, `sqrt(9 - d^2)` at `d` across its axis (0
/// past the bore), by Simpson's rule on 20000 steps, its inner integral exact.
fn kept_by_bore(r: f64) -> f64 {
    let inner = |d: f64| {
        let d = d.min(3.0);
        0.5 * (d * (9.0 - d * d).sqrt() + 9.0 * fmath::asin(d / 3.0))
    };
    let f = |t: f64| {
        let (x, z) = (r * (1.0 - fmath::sin(t)), r * (1.0 - fmath::cos(t)));
        let d = (x + behind()) * 0.75_f64.sqrt();
        2.0 * (inner(d + 0.5 * z) - inner(d)) * r * fmath::cos(t)
    };
    let n = 20_000;
    let h = 0.5 * PI / f64::from(n);
    let weight = |i: i32| match i {
        i if i == 0 || i == n => 1.0,
        i if i % 2 == 1 => 4.0,
        _ => 2.0,
    };
    let sum: f64 = (0..=n).map(|i| weight(i) * f(h * f64::from(i))).sum();
    sum * h / 3.0
}

/// What a round `r` along `length` of the foot adds, `bores` of its ends run up to a bore's
/// middle.
fn filled(r: f64, length: f64, bores: f64) -> f64 {
    (1.0 - 0.25 * PI) * r * r * length - bores * kept_by_bore(r)
}

/// A point 0.2 off both faces of the foot: air beside a sharp corner, material under a round.
fn by_foot(y: f64) -> [f64; 3] {
    [25.2, y, 12.2]
}

fn foot(y: f64) -> [f64; 3] {
    [25.0, y, 12.0]
}

/// The pin's `a_round_run_out_leaves_the_unpicked_spans_of_its_line_sharp`. The round runs on
/// past the foot's end (y = 17.62) to the bore's wall, 17.86 on the line probed, at every size:
/// the bore closes 1.3499 whole, and a wider one is capped at the bore's middle (module docs).
#[test]
fn a_round_leaves_the_unpicked_spans_of_its_line_sharp() {
    let mut wrong = Wrong::default();
    for (rib, pick, want) in [
        (true, 34.0, [Outside, Outside, Inside]),
        (false, 6.0, [Inside, Inside, Outside]),
    ] {
        for r in [1.3499, 1.36, 1.5] {
            let what = format!("rib {rib} r {r}");
            let b = bored_step(rib, &[20.0]);
            if let Some(o) = wrong.built(&what, round_at(&b, &[foot(pick)], r)) {
                let at = [3.0, 15.0, 34.0].map(by_foot);
                wrong.hold(
                    &what,
                    &o,
                    &[(at[0], want[0]), (at[1], want[1]), (at[2], want[2])],
                );
                wrong.gains(&what, &b, &o, filled(r, 20.0, 1.0));
                if !rib {
                    wrong.hold(&what, &o, &[(by_foot(17.75), Inside)]);
                }
            }
        }
    }
    wrong.done();
}

/// The pin's `a_round_picked_either_side_of_a_bore_builds_alike_in_either_order`: the two rounds
/// meet across the bore where they are wider than it reaches.
#[test]
fn a_round_picked_either_side_of_a_bore_builds_alike_in_either_order() {
    let mut wrong = Wrong::default();
    let b = bored_step(false, &[20.0]);
    for r in [1.3499, 1.36, 1.5] {
        for picks in [[6.0, 34.0], [34.0, 6.0]] {
            let what = format!("r {r} {picks:?}");
            if let Some(o) = wrong.built(&what, round_at(&b, &picks.map(foot), r)) {
                wrong.hold(&what, &o, &[3.0, 15.0, 34.0].map(|y| (by_foot(y), Inside)));
                wrong.gains(&what, &b, &o, filled(r, 40.0, 2.0));
            }
        }
    }
    wrong.done();
}

/// The pin's `a_round_between_two_bores_stops_at_both_picked_ends`: the middle span's round runs
/// up to each bore and no farther; both outside spans picked leave the middle sharp.
#[test]
fn a_round_between_two_bores_stops_at_both_picked_ends() {
    let mut wrong = Wrong::default();
    let b = bored_step(false, &[12.0, 28.0]);
    if let Some(o) = wrong.built("middle", round_at(&b, &[foot(20.0)], 1.5)) {
        wrong.hold(
            "middle",
            &o,
            &[
                (by_foot(5.0), Outside),
                (by_foot(20.0), Inside),
                (by_foot(35.0), Outside),
            ],
        );
        wrong.gains("middle", &b, &o, filled(1.5, 16.0, 2.0));
    }
    if let Some(o) = wrong.built("ends", round_at(&b, &[foot(5.0), foot(35.0)], 1.5)) {
        wrong.hold("ends", &o, &[(by_foot(20.0), Outside)]);
        wrong.gains("ends", &b, &o, filled(1.5, 24.0, 2.0));
    }
    wrong.done();
}

/// The pin's `a_loose_chip_does_not_stop_a_through_selection` and
/// `a_through_fill_does_not_weld_a_loose_solid`: the picks end at y = 17.624 and 22.376, the
/// bore's wall is at 17.862 and 22.138 on the line probed. A chip loose in the bore, on the foot's
/// line, changes nothing; with an arm from 17.7 it is in the fill's way and each round ends with
/// its pick; an arm from 18.5 is not.
#[test]
fn a_loose_chip_in_the_bore_is_not_welded() {
    let mut wrong = Wrong::default();
    let whole = bored_step(false, &[20.0]);
    let chip = block([25.0, 19.5, 12.0], [0.1, 1.0, 0.1]);
    let armed = |from: f64| {
        union(
            &block([25.0, 19.5, 12.0], [0.3, 1.0, 0.3]),
            &block([25.15, from, 12.15], [0.1, 20.0 - from, 0.1]),
        )
    };
    for (what, loose, solids, past) in [
        ("bare", None, 1, Inside),
        ("chip", Some(chip), 2, Inside),
        ("arm from 17.7", Some(armed(17.7)), 2, Outside),
        ("arm from 18.5", Some(armed(18.5)), 2, Inside),
    ] {
        let b = loose.map_or_else(|| whole.clone(), |l| union(&whole, &l));
        for picks in [[6.0, 34.0], [34.0, 6.0]] {
            let what = format!("{what} {picks:?}");
            if let Some(o) = wrong.built(&what, round_at(&b, &picks.map(foot), 1.5)) {
                let n = o.regions().filter(|r| r.is_solid()).count();
                if n != solids {
                    wrong.say(format!("{what}: {n} solids"));
                }
                wrong.hold(
                    &what,
                    &o,
                    &[6.0, 17.5, 22.5, 34.0].map(|y| (by_foot(y), Inside)),
                );
                wrong.hold(&what, &o, &[17.65, 22.35].map(|y| (by_foot(y), past)));
            }
        }
    }
    wrong.done();
}

/// The pin's `a_stopped_round_reports_each_piece_of_its_end`, by where the round ends: a unit bore
/// 0.3 off the wall cuts the foot at `stop`. The pin's round ends square there; here (row PF7443,
/// Brett D161) each line of it runs on to the bore's wall, `20 - sqrt(1 - (u - x)^2)` at `u` off
/// the wall, and one that passes beside the bore to the plane through its middle, y = 20.
#[test]
fn a_round_stops_on_the_wall_and_at_the_middle_of_a_bore_in_the_wall_or_the_shelf() {
    let mut wrong = Wrong::default();
    let stop = 20.0 - 0.91_f64.sqrt();
    for (x, split) in [(24.7, false), (25.3, false), (24.7, true)] {
        let what = format!("bore at {x}, split {split}");
        let hole = |p: [f64; 2], r: f64| {
            let f = frame([p[0], p[1], -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(32.0), cx).unwrap().body)
        };
        let mut b = cut(&bored_step(false, &[]), &hole([x, 20.0], 1.0));
        if split {
            b = cut(&b, &hole([25.75, stop], 0.15));
        }
        let ends: &[(f64, f64)] = if split {
            &[(25.32, 12.25), (26.1, 12.025)]
        } else {
            &[(25.8, 12.06)]
        };
        if let Some(o) = wrong.built(&what, round_at(&b, &[foot(6.0)], 1.5)) {
            for &(u, z) in ends {
                let stop = 20.0 - (1.0 - (u - x) * (u - x)).max(0.0).sqrt();
                wrong.hold(
                    &what,
                    &o,
                    &[
                        ([u, stop - 0.001, z], Inside),
                        ([u, stop + 0.001, z], Outside),
                    ],
                );
            }
        }
    }
    wrong.done();
}

/// Where [`a_round_beside_a_thin_arm_stops_short_of_it_at_any_turn`]'s arm lies in the section:
/// from this far off both faces of the foot.
const THIN: f64 = 0.015;

/// `b` rounded 1.5 along the foot's edge at `at`, under `proofs`.
fn rounded_under(
    b: &Brep,
    at: [f64; 3],
    proofs: scx_brep::op::Proofs,
) -> Result<Brep, InsertError> {
    use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    let ask = BlendAsk {
        edges: vec![edge_at(b, at)],
        size: Size::Radius(mm(1.5)),
        section: scx_surface::blend::Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &BlendOptions::default(), cx).map(|d| d.done.body)
}

/// An arm 0.01 thick against the sharp corner the round fills, 0.015 off both faces of the foot,
/// from 17.635 into the bore. The wall there is at 17.64476 (the bore's ellipse), so the arm runs
/// through it once the round grows it, and the round stops with its pick at 17.624. From 18.5 it
/// is clear. Turned 45 degrees about y, the round's face starts `1.5 (sqrt 2 - 1)` = 0.6213 from
/// the corner along x, where its box ends too, and the whole arm lies within 0.0354: what a round
/// fills is not in its face's box. Loose and on the part, in both proof modes.
#[test]
fn a_round_beside_a_thin_arm_stops_short_of_it_at_any_turn() {
    use crate::sc::b5::moved;
    use scx_brep::op::Proofs;
    use scx_num::math::Affine;
    use scx_num::vector3d::{Point3, Vec3};
    let mut wrong = Wrong::default();
    for bridged in [false, true] {
        for (from, past) in [(17.635, Outside), (18.5, Inside)] {
            let mut arm = union(
                &block([25.0, 19.5, 12.0], [0.3, 1.0, 0.3]),
                &block([25.0 + THIN, from, 12.0 + THIN], [0.01, 20.0 - from, 0.01]),
            );
            if bridged {
                arm = union(&arm, &block([25.05, 19.75, 12.2], [0.2, 0.5, 8.8]));
                arm = union(&arm, &block([24.0, 19.75, 20.0], [1.25, 0.5, 1.0]));
            }
            let flat = union(&bored_step(false, &[20.0]), &arm);
            let solids = |b: &Brep| b.regions().filter(|r| r.is_solid()).count();
            let count = solids(&flat);
            assert_eq!(count, if bridged { 1 } else { 2 }, "bridged {bridged}");
            for turn in [0.0, 45.0, -45.0, 135.0_f64] {
                let turned = Affine::rotation(Point3::ORIGIN, Vec3::Y, turn.to_radians()).unwrap();
                let at = |p: [f64; 3]| {
                    let q = turned.apply(Point3::new(p[0], p[1], p[2]));
                    [q.x, q.y, q.z]
                };
                let b = moved(&flat, &turned);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what =
                        format!("bridged {bridged}, arm from {from}, turn {turn}, {proofs:?}");
                    if let Some(o) = wrong.built(&what, rounded_under(&b, at(foot(6.0)), proofs)) {
                        if solids(&o) != count {
                            wrong.say(format!("{what}: {} solids", solids(&o)));
                        }
                        wrong.hold(
                            &what,
                            &o,
                            &[
                                (at(by_foot(6.0)), Inside),
                                (at(by_foot(17.65)), past),
                                (at(by_foot(34.0)), Outside),
                            ],
                        );
                    }
                }
            }
        }
    }
    wrong.done();
}

/// How far each use of an edge with no record of its own stands from it, at 201 places, and what
/// the use states, its rounding with it, where that is more than rounding.
fn gaps(b: &Brep) -> Vec<(f64, f64)> {
    let mut got = Vec::new();
    for e in b.edges().filter(|e| e.accuracy().is_none()) {
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for u in e.uses() {
            let scx_brep::UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                continue;
            };
            let surface = u.face().surface();
            let off = (0..=200)
                .map(|i| interval.min() + interval.length() * f64::from(i) / 200.0)
                .map(|t| (surface.point(pc.point(t)) - curve.point(t)).length())
                .fold(0.0, f64::max);
            let rounding = 8.0 * scx_surface::standing_rounding(curve, surface, *interval);
            if off > rounding {
                let stated = u.bound().map_or(0.0, |r| r.acc.length().mm());
                got.push((off, stated + rounding));
            }
        }
    }
    got
}

/// Two rounds that meet across the bore share the first one's section, up to some 5e-8 off the
/// second's own (each round finds the bore's farthest point by itself): the second's use states it. What it states is in the volume's error far from the origin
/// too, where an unstated gap leaks by the body's place.
#[test]
fn rounds_that_meet_state_their_gap_wherever_the_part_stands() {
    use crate::sc::b5::moved;
    use scx_num::math::Affine;
    use scx_num::vector3d::Vec3;
    let mut wrong = Wrong::default();
    // a chip in the bore, on the foot's line: across an empty bore the two are one round, which
    // has no such section (row PF8894)
    let chip = block([25.0, 19.5, 12.0], [0.1, 1.0, 0.1]);
    let b = union(&bored_step(false, &[20.0]), &chip);
    let mut seen = 0;
    for r in [1.36, 1.5] {
        let Some(o) = wrong.built(&format!("r {r}"), round_at(&b, &[6.0, 34.0].map(foot), r))
        else {
            continue;
        };
        let gaps = gaps(&o);
        seen += gaps.len();
        if gaps.iter().any(|(off, stated)| off > stated) {
            wrong.say(format!("r {r}: gaps and what is stated {gaps:?}"));
        }
        for by in [[0.0; 3], [1000.0; 3], [-1000.0, 1000.0, 300.0]] {
            let to = Affine::translation(Vec3::new(by[0], by[1], by[2]));
            let what = format!("r {r}, moved by {by:?}");
            let [before, after] = [&b, &o].map(|x| moved(x, &to));
            wrong.gains(&what, &before, &after, filled(r, 40.0, 2.0));
        }
    }
    if seen == 0 {
        wrong.say("no gap to state".to_owned());
    }
    wrong.done();
}

/// One span picked beside something in the bore: an arm from 17.7 lies in what the round fills up
/// to the bore's wall, so the round stops with its pick; an arm from 18.5 does not. The arm is
/// loose, or hangs on the part by a bridge above the bore's mouth, where the solid is one.
/// Nothing crosses, in both proof modes.
#[test]
fn a_round_beside_an_arm_in_the_bore_stops_short_of_it() {
    use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
    use scx_brep::Document;
    use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
    let mut wrong = Wrong::default();
    for bridged in [false, true] {
        for (from, past) in [(17.7, Outside), (18.5, Inside)] {
            let mut arm = union(
                &block([25.0, 19.5, 12.0], [0.3, 1.0, 0.3]),
                &block([25.15, from, 12.15], [0.1, 20.0 - from, 0.1]),
            );
            if bridged {
                // a post up from the arm's block, joined to the wall x = 25 at z = 20, above the bore's mouth
                arm = union(&arm, &block([25.05, 19.75, 12.2], [0.2, 0.5, 8.8]));
                arm = union(&arm, &block([24.0, 19.75, 20.0], [1.25, 0.5, 1.0]));
            }
            let b = union(&bored_step(false, &[20.0]), &arm);
            let solids = |b: &Brep| b.regions().filter(|r| r.is_solid()).count();
            let count = solids(&b);
            assert_eq!(count, if bridged { 1 } else { 2 }, "bridged {bridged}");
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("bridged {bridged}, arm from {from}, {proofs:?}");
                let ask = BlendAsk {
                    edges: vec![edge_at(&b, foot(6.0))],
                    size: Size::Radius(mm(1.5)),
                    section: scx_surface::blend::Section::Circle,
                };
                let doc = Document::default();
                let settings = Settings::new().with_proofs(proofs);
                let (mut scratch, stop) = (Scratch::new(), scx_num::budget::Stop::new());
                let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let made = blend_with(&b, &[ask], &BlendOptions::default(), cx);
                if let Some(o) = wrong.built(&what, made.map(|d| d.done.body)) {
                    if solids(&o) != count {
                        wrong.say(format!("{what}: {} solids", solids(&o)));
                    }
                    wrong.hold(&what, &o, &[(by_foot(6.0), Inside), (by_foot(17.65), past)]);
                    wrong.hold(&what, &o, &[(by_foot(34.0), Outside)]);
                }
            }
        }
    }
    wrong.done();
}
