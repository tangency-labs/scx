// Written for solidcorex. Apache-2.0.
//! Row `PF10632`: a step's foot on a ledge narrower than its round, asked in one blend with other edges. The
//! ball rests on the ledge's edge, as it does where the foot is asked alone.
//!
//! **The body.** The base `x` 0..36, `y` 0..24, `z` 0..10; on it the step from `y` = 1.6 back, 9 high. Asked are the
//! foot (`y` = 1.6, `z` = 10), the step's top front edge and the base's lower back edge.
//!
//! **Truth**, by hand. The ball touches the riser, so its centre is `r` out from it, `r - 1.6` past
//! the ledge's edge, and passes through that edge, so it is `h = sqrt(r² - (r - 1.6)²)` over the ledge. The fill
//! is the figure of the foot, the edge, the centre and the contact, less the ball's sector:
//! `h (1.6 + r) / 2 - r² acos((r - 1.6) / r) / 2`. A round on a square edge takes `(1 - π/4) r²`. The two rounds
//! on the riser keep apart while `h` is less than 9 less the top's radius.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::Brep;
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{block, edge_at, mm, sound, union, vol};

const LEDGE: f64 = 1.6;
const FOOT: [f64; 3] = [18.0, LEDGE, 10.0];
const TOP: [f64; 3] = [18.0, LEDGE, 19.0];
const BACK: [f64; 3] = [18.0, 24.0, 0.0];

fn part() -> Brep {
    union(
        &block([0.0, 0.0, 0.0], [36.0, 24.0, 10.0]),
        &block([0.0, LEDGE, 10.0], [36.0, 24.0 - LEDGE, 9.0]),
    )
}

fn fill(r: f64) -> f64 {
    let past = r - LEDGE;
    let h = (r * r - past * past).sqrt();
    36.0 * (0.5 * h * (LEDGE + r) - 0.5 * r * r * fmath::acos(past / r))
}

fn taken(r: f64) -> f64 {
    36.0 * (1.0 - PI / 4.0) * r * r
}

fn rounds(b: &Brep, picks: &[([f64; 3], f64)], proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks: Vec<BlendAsk> = picks
        .iter()
        .map(|&(at, r)| BlendAsk {
            edges: vec![edge_at(b, at)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    blend(b, &asks, &mut cx).map(|d| d.done.body)
}

/// With the top's round, small and so large that the two would not fit beside each other on the riser were the
/// foot's ball on the ledge; with an edge that has nothing to do with it; and with both. In any order, as planes and as nets.
#[test]
fn a_foot_on_a_narrow_ledge_rests_on_its_edge_whatever_is_asked_with_it() {
    let b = part();
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let v = 36.0 * (24.0 * 10.0 + (24.0 - LEDGE) * 9.0);
    for (what, b) in [("planes", &b), ("nets", &twin)] {
        for (foot, top) in [(3.0, 3.0), (3.0, 5.0), (4.5, 4.5), (5.0, 4.0), (5.0, 5.0)] {
            let (f, t, k) = ((FOOT, foot), (TOP, top), (BACK, 2.0));
            let alone = v + fill(foot);
            for (picks, want) in [
                (vec![f, t], alone - taken(top)),
                (vec![t, f], alone - taken(top)),
                (vec![f, k], alone - taken(2.0)),
                (vec![k, t, f], alone - taken(top) - taken(2.0)),
            ] {
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{what}, {picks:?}, {proofs:?}");
                    let done = rounds(b, &picks, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
                    let off = (vol(&done) - want).abs();
                    assert!(off < 1e-5, "{what}: off by {off:e} of {want}");
                    sound(&what, &done);
                }
            }
        }
    }
}

/// Asked in one ask of one radius, the foot with the top's round or with the edge that has nothing to do with it, in
/// either order: the same body as asked apart.
#[test]
fn a_foot_on_a_narrow_ledge_asked_in_one_ask_with_another_is_right_in_either_order() {
    let b = part();
    let v = 36.0 * (24.0 * 10.0 + (24.0 - LEDGE) * 9.0);
    for r in [2.25, 3.5, 4.25] {
        for (a, c) in [(FOOT, TOP), (TOP, FOOT), (FOOT, BACK), (BACK, FOOT)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{a:?} then {c:?}, {r}, {proofs:?}");
                let settings = Settings::new().with_proofs(proofs);
                let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: vec![edge_at(&b, a), edge_at(&b, c)],
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let done = blend(&b, &[ask], &mut cx).unwrap_or_else(|e| panic!("{what}: {e}"));
                let off = (vol(&done.done.body) - (v + fill(r) - taken(r))).abs();
                assert!(off < 1e-5, "{what}: off by {off:e}");
                sound(&what, &done.done.body);
            }
        }
    }
}
