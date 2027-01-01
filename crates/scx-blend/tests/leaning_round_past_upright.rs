// Written for solidcorex. Apache-2.0.
//! A round on a leaning edge beside an earlier round of an upright one, where the leaning round's
//! rail on the wall ends on the curve of the earlier round's top edge, past that edge's own end
//! (row `PF11635`, issue #1309).
//!
//! The block `0..w x 0..20 x 0..10` with its side at `x = w` leaning in by `a` about `z = 0`, the
//! upright edge at `(0, 20)` rounded `r`, then the leaning edge at `y = 20` blended `r`. The top is
//! `w - 10 tan(a)` wide. At `2 r` the wall's rail ends on the circle of the upright round's top
//! arc a quarter turn on, and the round was cut by the upright round alone, 1.0017 mm3 too large
//! with a clean check.
//!
//! Where both cuts trim each other, integrate the sections at each height. At distance `s`
//! from one of its walls a round takes `r - sqrt(r^2 - (r - s)^2)` off the wall `y = 20`, a chamfer
//! `r - s`, `s` being `x` for the upright edge and `(w - z tan(a) - x) cos(a)` for the leaning
//! one, and where both reach the section loses the larger of the two. The sections for a foot
//! that rolls on instead are given with the two tests below (#3696).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_surface::blend::Section;

use crate::sc::{block, common, edges_at, extrude_in, frame, mm, p2, polygon, sound, vol, with_cx};

/// `points` of `body` blended `r` in one call, under `proofs`.
fn blended(body: &Brep, points: &[[f64; 3]], r: f64, chamfer: bool, proofs: Proofs) -> Brep {
    asked(body, points, r, chamfer, proofs).unwrap()
}

/// As [`blended`], `None` where it is refused.
fn asked(body: &Brep, points: &[[f64; 3]], r: f64, chamfer: bool, proofs: Proofs) -> Option<Brep> {
    let (size, section) = if chamfer {
        (Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord)
    } else {
        (Size::Radius(mm(r)), Section::Circle)
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges_at(body, points),
        size,
        section,
    };
    Some(blend(body, &[ask], &mut cx).ok()?.done.body)
}

/// The block's side view `0..w` wide at its foot, leaning in by `deg`, from `y = 0` to `20`.
fn leaning(w: f64, deg: f64) -> Brep {
    let top = w - 10.0 * fmath::tan(deg.to_radians());
    // x along x, y along z: the normal is -y
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let side = polygon(&[[0.0, 0.0], [w, 0.0], [top, 10.0], [0.0, 10.0]]);
    extrude_in(&f, side, vec![], -20.0, 0.0)
}

/// The points on the upright edge at `(0, 20)` and on the leaning one at `y = 20`.
fn picks(w: f64, deg: f64) -> [[f64; 3]; 2] {
    let x = w - 0.5 * fmath::tan(deg.to_radians());
    [[0.0, 20.0, 0.5], [x, 20.0, 0.5]]
}

fn is(what: &str, body: &Brep, volume: f64) {
    sound(what, body);
    let got = vol(body);
    assert!(
        (got - volume).abs() < 1e-9 * volume,
        "{what}: {got} for {volume}"
    );
}

#[test]
fn a_leaning_round_beside_an_upright_one_does_not_hang_on_the_order() {
    for (w, deg, r, chamfer, volume) in [
        (20.0, 45.0, 5.0, false, 2_870.502_717_329_283_8),
        (20.000_001, 45.0, 5.0, false, 2_870.502_917_278_257),
        (19.999_999, 45.0, 5.0, false, 2_870.502_517_380_321),
        (20.001, 45.0, 5.0, false, 2_870.702_666_334_164),
        (19.999, 45.0, 5.0, false, 2_870.302_768_398_553_3),
        (18.0, 45.0, 4.0, false, 2_517.118_362_010_641),
        (
            15.773_502_691_896_258,
            30.0,
            5.0,
            false,
            2_461.750_709_439_502_3,
        ),
        // the upright edge rounded, the leaning one chamfered
        (20.0, 45.0, 5.0, true, 2_769.472_075_621_879),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("w {w} deg {deg} r {r} chamfer {chamfer} {proofs:?}");
            let [up, lean] = picks(w, deg);
            let first = blended(&leaning(w, deg), &[up], r, false, proofs);
            let in_turn = blended(&first, &[lean], r, chamfer, proofs);
            is(&format!("{what} in turn"), &in_turn, volume);
            if chamfer {
                // In reverse the upright ball trims the already flat bevel.
                let first = blended(&leaning(w, deg), &[lean], r, true, proofs);
                let last = blended(&first, &[up], r, false, proofs);
                is(
                    &format!("{what} in reverse"),
                    &last,
                    2_769.690_217_946_784_7,
                );
            } else {
                let both = blended(&leaning(w, deg), &[up, lean], r, false, proofs);
                is(&format!("{what} together"), &both, volume);
            }
        }
    }
}

/// At the station whose sharp point is at height t, a distance s inwards on the wall gives
/// x = w - t - s / sqrt(2), z = t - s / sqrt(2). After the straight length p = sqrt(2)(w-t-R)
/// the wall section is an ellipse. Solve
/// `p + R integral(0..a) sqrt(1 + cos² u) du = 5`
/// for the foot (s, depth) = (p + sqrt(2) R sin a, R (1 - cos a)). Integrate the area between
/// its line to (0, 5) and the old wall, clipped to 0 <= z <= 10, against sqrt(2) dt. This also
/// gives the R = 5 chamfer above. At R = 10 - 5 / sqrt(2) the *other* foot just reaches the top
/// when this one changes face. With the chamfer made first the upright round trims its plane.
#[test]
fn the_setback_follows_the_wall_through_the_cut() {
    let at = 10.0 - 5.0 / 2.0_f64.sqrt();
    for (radius, volume, reverse) in [
        (6.45, 2_733.475_649_106_287, 2_734.657_466_868_901),
        (6.46, 2_733.195_204_180_630, 2_734.387_214_770_260),
        (at - 0.0001, 2_733.072_622_108_742_5, 2_734.269_099_345_492),
        (at, 2_733.069_813_540_927, 2_734.266_393_197_273),
        (at + 0.0001, 2_733.067_004_929_378, 2_734.263_687_010_539),
        (6.47, 2_732.914_321_867_243, 2_734.116_577_466_195),
        (6.5, 2_732.069_051_687_226, 2_733.302_355_804_190),
    ] {
        check_orders(20.0, radius, 5.0, true, volume, reverse);
    }
}

/// For a ball rolling on the upright cylinder the centre is
/// (R - D sin a, 20 - R + D cos a, w - R - sqrt(2) r + D sin a), D = R - r.
/// Slice parallel to the leaning plane at inward distance s. Each ball gives a disk of radius
/// p = sqrt(s (2r-s)). In that plane the centres have coordinates (sqrt(2) D sin a, R - D cos a)
/// along the edge from the change and in depth from y = 20. Add the outward unit normal times p
/// to get their envelope. Integrate the depth above the old wall along the edge and over s, stopping
/// at the top or at contact with the cylinder (s = r + r sin a / sqrt(2)). In reverse the larger
/// ball cannot roll in the smaller round. The two trim one another as in the module docs.
#[test]
fn the_ball_rolls_on_the_earlier_round_until_the_top_cuts_it() {
    for (w, big, r, volume, reverse) in [
        (22.5, 8.0, 5.0, 3_286.137_425_782_256, 3_286.832_505_281_283),
        (21.0, 6.0, 4.5, 3_061.184_787_432_243, 3_061.290_903_277_308),
        (22.2, 6.0, 5.0, 3_286.845_172_017_330, 3_286.870_893_928_868),
        (24.0, 8.0, 5.0, 3_586.763_165_046_007, 3_586.783_146_341_620),
        // The last 0.0711 of height at w = 25 costs only 0.000000384 mm³,
        // but the centre moves in by 3 - sqrt(9 - (5 sqrt(2) - 7)²) = 0.000842 mm.
        // Hold the original volume within the same tolerance as the other rows.
        (25.0, 8.0, 5.0, 3_786.781_617_645_607, 3_786.781_617_645_607),
    ] {
        check_orders(w, big, r, false, volume, reverse);
    }
}

/// The contact on the flat wall reaches the top at w = 10 + R + sqrt(2) r.
/// On the wide side each round just removes its own quarter-circle waste.
/// On the narrow side use the envelope above, even for a change within a zone.
#[test]
fn the_first_contact_at_the_top_keeps_a_solid() {
    let at = 18.0 + 5.0 * 2.0_f64.sqrt();
    for (w, volume, reverse) in [
        (at - 0.04, 3_792.995_179_953_530, 3_792.995_179_992_059),
        (at, 3_800.995_179_989_086, 3_800.995_179_989_086),
        (at + 0.04, 3_808.995_179_989_086, 3_808.995_179_989_086),
    ] {
        check_orders(w, 8.0, 5.0, false, volume, reverse);
    }
    let w = at - 0.01;
    let [up, lean] = picks(w, 45.0);
    let first = blended(&leaning(w, 45.0), &[up], 8.0, false, Proofs::Sample);
    is(
        "a roll within a zone",
        &blended(&first, &[lean], 5.0, false, Proofs::Sample),
        3_798.995_179_988_947,
    );
}

fn check_orders(w: f64, big: f64, r: f64, chamfer: bool, volume: f64, reverse: f64) {
    let proofs = Proofs::Sample;
    let [up, lean] = picks(w, 45.0);
    let sharp = leaning(w, 45.0);
    let what = format!("w {w} R {big} r {r} chamfer {chamfer}");
    let first = blended(&sharp, &[up], big, false, proofs);
    let made = blended(&first, &[lean], r, chamfer, proofs);
    is(&what, &made, volume);
    if !chamfer && w == 25.0 {
        assert_eq!(made.faces().len(), 9, "{what}");
    }
    let first = blended(&sharp, &[lean], r, chamfer, proofs);
    is(
        &format!("{what} in reverse"),
        &blended(&first, &[up], big, false, proofs),
        reverse,
    );
}

/// Rounds of `up` and `lean` in turn, the upright edge first or last.
fn turned(w: f64, deg: f64, [up, lean]: [f64; 2], upright_first: bool, side: f64) -> Brep {
    let [u, l] = picks(w, deg).map(|[x, _, z]| [x, side, z]);
    let steps = if upright_first {
        [(u, up), (l, lean)]
    } else {
        [(l, lean), (u, up)]
    };
    steps.iter().fold(leaning(w, deg), |b, &(at, r)| {
        blended(&b, &[at], r, false, Proofs::Sample)
    })
}

/// Row `PF12262` (the case lab's `leaning_side_rounds`, "fails at r 6 but not at 5.8"): the second
/// round's rail leaves the wall over the smooth end of the first one, whose radius is its own, so
/// its ball never rolls there and the two trim each other as in one blend. At `w` 20 and 45 degrees
/// that begins at 5.8579 (10 / (1 + cos 45)); past 7.0711 the leaning round takes the whole of the
/// wall's top edge. The wall has a foot left between the two up to 8.2843. On either wall.
#[test]
fn equal_rounds_of_one_wall_trim_each_other_while_some_of_it_is_left() {
    for (w, deg, r, volume) in [
        (20.0, 45.0, 5.85, 2_823.051_316_108_186),
        (20.0, 45.0, 5.86, 2_822.452_449_302_837_5),
        (20.0, 45.0, 6.0, 2_813.972_887_335_361),
        (20.0, 45.0, 7.5, 2_712.775_611_342_520_3),
        (20.0, 45.0, 8.2, 2_659.874_101_967_307),
        (16.0, 45.0, 6.0, 2_019.897_099_302_378),
        (26.0, 30.0, 12.0, 3_958.097_469_815_488),
        (24.0, 20.0, 11.0, 3_900.102_414_795_130_2),
    ] {
        for side in [20.0, 0.0] {
            let what = format!("w {w} deg {deg} r {r} at y {side}");
            for first in [true, false] {
                let body = turned(w, deg, [r, r], first, side);
                is(&format!("{what} upright first {first}"), &body, volume);
            }
            let at = picks(w, deg).map(|[x, _, z]| [x, side, z]);
            let both = blended(&leaning(w, deg), &at, r, false, Proofs::Sample);
            is(&format!("{what} together"), &both, volume);
        }
    }
    let [up, lean] = picks(20.0, 45.0);
    let first = blended(&leaning(20.0, 45.0), &[up], 6.0, false, Proofs::Prove);
    let body = blended(&first, &[lean], 6.0, false, Proofs::Prove);
    is("proved", &body, 2_813.972_887_335_361);
}

/// At `w` 20 and 45 degrees the leaning round beside an upright one of 5 leaves the wall a foot up to
/// `(20 - 5) cos 45`, 10.6066. Past that the size is refused, naming that one: it builds.
#[test]
fn a_round_that_takes_the_whole_wall_names_what_is_left_of_it() {
    let [up, lean] = picks(20.0, 45.0);
    let first = blended(&leaning(20.0, 45.0), &[up], 5.0, false, Proofs::Sample);
    let (doc, settings) = (
        Document::default(),
        Settings::new().with_proofs(Proofs::Sample),
    );
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges_at(&first, &[lean]),
        size: Size::Radius(mm(10.7)),
        section: Section::Circle,
    };
    let refused = blend(&first, &[ask], &mut cx).unwrap_err();
    let InsertError::TooLarge { fits, .. } = refused else {
        panic!("{refused:?}");
    };
    let left = (20.0 - 5.0) * fmath::cos(45_f64.to_radians());
    assert!(fits < left && left - fits < 0.03, "{fits} for {left}");
    let body = blended(&first, &[lean], fits, false, Proofs::Sample);
    sound("at the size named", &body);
}

/// A second round larger than the first does not fit in it either (row `PF12262`).
#[test]
fn a_larger_second_round_trims_the_first() {
    for (rounds, upright_first, volume) in [
        ([5.0, 8.0], true, 2_753.844_397_601_349_6),
        ([6.0, 5.0], false, 2_846.988_487_509_650_4),
    ] {
        for side in [20.0, 0.0] {
            let body = turned(20.0, 45.0, rounds, upright_first, side);
            is(&format!("{rounds:?} at y {side}"), &body, volume);
        }
    }
}

/// The same body with the upright corner drawn as an arc, on a sketch turned so that the arc runs
/// clear of its circle's own start, over it, from it, or up to it.
#[test]
fn where_the_earlier_arc_s_circle_starts_changes_nothing() {
    for spin in [0.0_f64, 90.0, 120.0, 135.0, 180.0] {
        let a = spin.to_radians();
        let (c, s) = (fmath::cos(a), fmath::sin(a));
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]);
        let at = |x: f64, y: f64| p2(c * x + s * y, c * y - s * x);
        let plan = vec![
            Segment::line(at(0.0, 0.0), at(20.0, 0.0)),
            Segment::line(at(20.0, 0.0), at(20.0, 20.0)),
            Segment::line(at(20.0, 20.0), at(5.0, 20.0)),
            Segment::arc(at(5.0, 15.0), at(5.0, 20.0), at(0.0, 15.0), Sense::Forward),
            Segment::line(at(0.0, 15.0), at(0.0, 0.0)),
        ];
        let first = common(
            &extrude_in(&f, plan, vec![], 0.0, 10.0),
            &leaning(20.0, 45.0),
        );
        // the first body by its own closed form: the block less the corner's spandrel
        is("the corner", &first, 3_000.0 - 250.0 * (1.0 - PI / 4.0));
        let round = blended(&first, &[picks(20.0, 45.0)[1]], 5.0, false, Proofs::Prove);
        is(&format!("spin {spin}"), &round, 2_870.502_717_329_283_8);
    }
}

/// The side a cone about the upright line through `(x, 20)`, `radius` at `z = 0` and leaning in by
/// `deg`, the top again twice the round wide along `y = 20`: the wall's rail ends on the earlier
/// round's circle as on a plane, and the body's loops crossed there. Without the proofs it is built;
/// with them the round's trace along the cone is not proved, and a body that comes must be this one.
///
/// The volumes, of the body and of its corner over `y = 20 - r` and `z = 8`, integrate at each
/// height what a ball of `r` rolling inside the wall `y = 20` and the cone reaches, less the upright
/// round. The round along the cone is a fitted surface.
#[test]
fn a_cone_leaning_beside_an_upright_round() {
    for (x, radius, deg, r, volume, corner) in [
        (
            -3.741_954_522_011_387,
            25.0,
            45.0,
            5.0,
            2_246.091_909_3,
            85.464_669_7,
        ),
        (
            -10.694_910_584_370_57,
            25.0,
            30.0,
            4.0,
            1_498.577_418_7,
            54.034_459_5,
        ),
        (
            -16.001_372_853_514_347,
            24.0,
            10.0,
            3.0,
            778.309_831_1,
            29.287_502_8,
        ),
    ] {
        let lean = fmath::tan(f64::to_radians(deg));
        let foot = frame([x, 20.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let radii = [mm(radius), mm(radius - 10.0 * lean)];
        let wall = with_cx(|cx| scx_make::cone(&foot, radii, mm(10.0), cx).unwrap().body);
        let sharp = common(&block([0.0; 3], [80.0, 20.0, 10.0]), &wall);
        let picks = [[0.0, 20.0, 0.5], [x + radius - 0.5 * lean, 20.0, 0.5]];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("cone {radius} deg {deg} r {r} {proofs:?}");
            let first = blended(&sharp, &picks[..1], r, false, proofs);
            let Some(body) = asked(&first, &picks[1..], r, false, proofs) else {
                assert!(proofs == Proofs::Prove, "{what}: refused");
                continue;
            };
            // checked as it was built: with the proofs one pair of faces of the second stays undecided
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let report = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
            let solid = report.is_clean() && report.class == Class::Solid;
            assert!(solid, "{what}: {report:?}");
            let got = vol(&body);
            assert!((got - volume).abs() < 1e-4, "{what}: {got} for {volume}");
            let cut = common(&body, &block([-1.0, 20.0 - r, 8.0], [40.0, r + 1.0, 3.0]));
            let got = vol(&cut);
            assert!(
                (got - corner).abs() < 1e-4,
                "{what}: corner {got} for {corner}"
            );
        }
    }
}
