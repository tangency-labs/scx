// Written for solidcorex. Apache-2.0.
//! A boss on a wall between a convex and a concave edge, its foot in the bands of both rounds (#3707):
//! it stands on what the convex round leaves, whichever edge is named first.
//!
//! The wall is 3 high, at y = 10 of a step 30 long and 20 deep. Each volume is held against the step
//! rounded without the boss, the boss joined to that.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, BlendOptions, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_surface::blend::Section;

use crate::sc::{block, cut, cylinder, edge_at, mm, sound, union, vol};

const TOP: [f64; 3] = [1.0, 10.0, 13.0];
const FOOT: [f64; 3] = [1.0, 10.0, 10.0];

fn step() -> Brep {
    union(
        &block([0.0; 3], [30.0, 20.0, 10.0]),
        &block([0.0, 10.0, 0.0], [30.0, 10.0, 13.0]),
    )
}

fn rounded(b: &Brep, picks: [[f64; 3]; 2], r: f64, proofs: Proofs) -> Result<Brep, String> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: picks.iter().map(|&p| edge_at(b, p)).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend_with(b, &[ask], &BlendOptions::default(), cx)
        .map(|m| m.done.body)
        .map_err(|e| format!("{e} | {e:?}"))
}

/// `boss`, deep enough to reach any round, on the step: joined before the rounds as after them.
#[track_caller]
fn stands(boss: &Brep, r: f64) {
    let want = vol(&union(
        &rounded(&step(), [TOP, FOOT], r, Proofs::Prove).unwrap(),
        boss,
    ));
    let part = union(&step(), boss);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for picks in [[TOP, FOOT], [FOOT, TOP]] {
            let what = format!("r {r} {proofs:?} {:?} first", picks[0]);
            let made = rounded(&part, picks, r, proofs).unwrap_or_else(|e| panic!("{what}: {e}"));
            sound(&what, &made);
            let got = vol(&made);
            assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
        }
    }
}

/// From r = 0.9 the pin's foot is in both bands.
#[test]
fn a_pin_stands_whichever_edge_is_named_first() {
    let pin = cylinder([15.0, 6.0, 11.5], [0.0, 1.0, 0.0], 0.6, 8.0);
    for r in [0.5, 0.89, 0.91, 1.0, 1.25, 1.5] {
        stands(&pin, r);
    }
}

#[test]
fn a_square_boss_and_a_bored_one_stand_whichever_edge_is_named_first() {
    let square = block([14.0, 6.0, 11.0], [2.0, 8.0, 1.0]);
    let pin = cylinder([15.0, 6.0, 11.5], [0.0, 1.0, 0.0], 0.6, 8.0);
    // a bore that ends before the wall
    let bored = cut(
        &pin,
        &cylinder([15.0, 5.0, 11.5], [0.0, 1.0, 0.0], 0.3, 3.0),
    );
    for r in [1.1, 1.2, 1.5] {
        stands(&square, r);
        stands(&bored, r);
    }
}

/// Two pins, one in the concave round's band alone.
#[test]
fn a_pin_beside_one_in_the_lower_band_alone_stands() {
    let at = |x: f64, z: f64| cylinder([x, 6.0, z], [0.0, 1.0, 0.0], 0.3, 8.0);
    for r in [1.0, 1.25, 1.5] {
        stands(&union(&at(10.0, 11.5), &at(20.0, 10.5)), r);
        stands(&union(&at(10.0, 10.5), &at(20.0, 11.5)), r);
    }
}

/// A boss 0.03 high with a bore in its top, which the lower round's fill covers in part: put back by its
/// column the bore would be filled up to the round. It is refused until the bore goes on up through.
#[test]
fn a_bore_the_fill_covers_is_never_filled() {
    let along = [0.0, 1.0, 0.0];
    let pin = cylinder([15.0, 9.97, 11.3], along, 0.4, 6.0);
    let bore = cylinder([15.0, 5.0, 11.3], along, 0.15, 4.99);
    let part = cut(&union(&step(), &pin), &bore);
    let bare = rounded(&step(), [TOP, FOOT], 1.5, Proofs::Prove).unwrap();
    let want = vol(&cut(&union(&bare, &pin), &bore));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        if let Ok(made) = rounded(&part, [FOOT, TOP], 1.5, proofs) {
            let got = vol(&made);
            assert!((got - want).abs() < 1e-6, "{proofs:?}: {got} for {want}");
        }
    }
}
