// Written for solidcorex. Apache-2.0.
//! Issue #3231: the two long top edges of a rib and its end edge blended at half the rib's width:
//! the long edges' blends meet in a ridge and leave the end edge's a point on the top.
//!
//! The rib is 2.4 wide, 20 long and 10 high against a block 20 by 20. At `d` below the top each
//! blend stands `w` in, so the section there is `2.4 - 2 w` by `20 - w`: its integral is the volume,
//! `w = s - d` for a chamfer of `s` and `w = r - sqrt(r^2 - (r - d)^2)` for a round of `r`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_surface::blend::Section;

use crate::sc::{block, edges_at, mm, rel, sound, union, vol};

const LONG: f64 = 20.0;
const HIGH: f64 = 10.0;

/// The rib `wide` against a block `wall` high, in one body.
fn rib(wide: f64, wall: f64) -> Brep {
    let post = block([-10.0, -10.0, 0.0], [10.0, 20.0, wall]);
    let arm = block([-1.0, -wide / 2.0, 0.0], [LONG + 1.0, wide, HIGH]);
    union(&post, &arm)
}

/// The volume with the blend of `s` on the three edges, `s` no more than half the width.
fn want(wide: f64, wall: f64, s: f64, round: bool) -> f64 {
    // the integrals over the blend's height of 1, w and w^2
    let (one, two) = if round {
        ((1.0 - PI / 4.0) * s * s, (5.0 / 3.0 - PI / 2.0) * s * s * s)
    } else {
        (s * s / 2.0, s * s * s / 3.0)
    };
    let top = wide * LONG * s - (wide + 2.0 * LONG) * one + 2.0 * two;
    400.0 / 2.0 * wall + wide * LONG * (HIGH - s) + top
}

fn blended(proofs: Proofs, part: &Brep, picks: &[[f64; 3]], s: f64, round: bool) -> Brep {
    let (size, section) = if round {
        (Size::Radius(mm(s)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(s))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: edges_at(part, picks),
        size,
        section,
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match blend(part, &[ask], &mut cx) {
        Ok(b) => b.done.body,
        Err(e) => panic!("{s}, round {round}, {proofs:?}, {picks:?}: {e:?}"),
    }
}

#[test]
fn three_edges_of_a_rib_blend_up_to_its_half_width() {
    let (wide, half) = (2.4, 1.2);
    let long = [[10.0, -half, HIGH], [10.0, half, HIGH]];
    let end = [LONG, 0.0, HIGH];
    // against a taller block, and one flush with its top
    for wall in [15.0, HIGH] {
        let part = rib(wide, wall);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for round in [false, true] {
                for (s, picks) in [
                    (1.19, [long[0], long[1], end]),
                    (half, [long[0], long[1], end]),
                    (half, [end, long[1], long[0]]),
                ] {
                    let case = format!("wall {wall}, {s}, round {round}, {proofs:?}, {picks:?}");
                    let made = blended(proofs, &part, &picks, s, round);
                    let (got, want) = (vol(&made), want(wide, wall, s, round));
                    assert!(rel(got, want) < 1e-9, "{case}: {got} for {want}");
                    sound(&case, &made);
                }
            }
        }
    }
    assert!((want(wide, 15.0, half, false) - 3450.624).abs() < 1e-9);
}
