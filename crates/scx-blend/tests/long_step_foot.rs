// Written for solidcorex. Apache-2.0.
//! Rows `PF11899`, `PF11205`: the round at the foot of a low step that runs on past the plate it stands
//! on, larger than what is flat of the step's wall under the round along its top.
//!
//! **The body.** The plate `x` 0..40, `y` 0..30, `z` -12..0; on it the step from `y` = 16 back, 9 high,
//! from `x` = -4 to 44; its top front edge rounded by 3.5, so the wall is flat up to 5.5. The foot `y` = 16,
//! `z` = 0 is rounded by `r`.
//!
//! **Truth**, by hand. In the section, `u` out from the wall and `z` up, the top round's axis is `A` =
//! (-3.5, 5.5). The ball touches the floor, so its centre `C` is at the height `r`, and the round,
//! so `C` is `r + 3.5` from `A`: its place is `u = sqrt((r + 3.5)² - (r - 5.5)²) - 3.5`. The fill is the
//! five-sided figure of the foot, the ball's place on the floor, `C`, `A` and the wall's end, less the ball's
//! sector and the round's; and it is as long as the plate.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, mm, sound, union, vol};

/// The fill's section.
fn section(r: f64) -> f64 {
    let (big, flat) = (3.5, 5.5);
    if r <= flat {
        return (1.0 - PI / 4.0) * r * r;
    }
    let rise = r - flat;
    let c = ((r + big) * (r + big) - rise * rise).sqrt() - big;
    let figure = [[0.0, 0.0], [c, 0.0], [c, r], [-big, flat], [0.0, flat]];
    let area: f64 = (0..5)
        .map(|i| {
            let ([a, b], [x, y]) = (figure[i], figure[(i + 1) % 5]);
            0.5 * (a * y - x * b)
        })
        .sum();
    // how far the line of the centres rises over the level
    let up = fmath::atan2(rise, c + big);
    area - 0.5 * r * r * (PI / 2.0 - up) - 0.5 * big * big * up
}

/// The plate with the step over `x`, its top front edge rounded.
fn part(x: [f64; 2]) -> Brep {
    let b = union(
        &block([0.0, 0.0, -12.0], [40.0, 30.0, 12.0]),
        &block([x[0], 16.0, 0.0], [x[1] - x[0], 14.0, 9.0]),
    );
    round(&b, [20.0, 16.0, 9.0], 3.5, Proofs::Prove).unwrap()
}

fn round(b: &Brep, at: [f64; 3], r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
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

const FOOT: [f64; 3] = [20.0, 16.0, 0.0];

/// Past both ends of the plate, past one, and as long as it; below the wall's flat, at it and past it.
#[test]
fn a_foot_s_round_past_the_flat_of_a_step_longer_than_the_plate_is_right() {
    for x in [[-4.0, 44.0], [0.0, 44.0], [-4.0, 40.0], [0.0, 40.0]] {
        let b = part(x);
        for r in [3.0, 5.5, 5.6, 6.5, 8.0, 10.0] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("step {x:?}, {r}, {proofs:?}");
                let done = round(&b, FOOT, r, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
                let off = (vol(&done) - vol(&b) - 40.0 * section(r)).abs();
                assert!(off < 1e-5, "{what}: off by {off:e}");
                sound(&what, &done);
            }
        }
    }
}

/// The part as nets.
#[test]
fn a_low_step_of_nets_rounds_as_its_planes_do() {
    let b = part([-4.0, 44.0]);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let done = round(&twin, FOOT, 6.5, proofs).unwrap();
        let off = (vol(&done) - vol(&b) - 40.0 * section(6.5)).abs();
        assert!(off < 1e-5, "{proofs:?}: off by {off:e}");
        sound("nets", &done);
    }
}

/// A hole that comes out of the wall, the floor or the top round where the fill would lie is never filled
/// unseen: such a round is refused, or leaves the hole open.
#[test]
fn a_hole_in_the_way_of_the_fill_is_not_filled_unseen() {
    let b = part([-4.0, 44.0]);
    // the fill is thin where the hole comes out of the top round: what stays open of it there is .00791, by
    // integration
    for (what, at, axis, open) in [
        ("wall", [20.0, 10.0, 3.0], [0.0, 1.0, 0.0], 0.1),
        ("floor", [20.0, 13.0, -13.0], [0.0, 0.0, 1.0], 0.1),
        ("top round", [20.0, 10.0, 6.2], [0.0, 1.0, 0.0], 0.0079),
    ] {
        let holed = cut(&b, &cylinder(at, axis, 0.5, 30.0));
        let foot = [8.0, 16.0, 0.0];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            if let Ok(done) = round(&holed, foot, 8.0, proofs) {
                let gained = vol(&done) - vol(&holed);
                assert!(gained < 40.0 * section(8.0) - open, "{what}: {gained}");
                sound(what, &done);
            }
        }
    }
}
