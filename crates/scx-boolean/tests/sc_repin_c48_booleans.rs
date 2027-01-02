// Written for solidcorex. Apache-2.0.
//! Booleans of the pin's repin-c48 range (9cfd7e8b9f), as geometry: each result checks clean at
//! Full and has the volume worked out here.
//!
//! - a rod through a ring of its own radius, the two axes a hair apart.
//! - a slanted hole that just clips a rod.
//!
//! scx built every one of these before the pin moved: tests alone.

use core::f64::consts::PI;

use scx_boolean::BooleanOp::{Subtract, Union};
use scx_brep::Brep;
use scx_num::fmath;

use crate::sc::{rod, run, volume};
use crate::sc_repin_c41_booleans::holds;

/// The axes stand `apart`, so the walls do by at most that much: on one side the rod is in the
/// ring by a crescent of 2 * radius * apart, on the other a gap of that size stays open. What is
/// thinner than 1e-5 may go, all round the ring at the most. What is thicker stays taken: at
/// 1.1e-5 apart that is 0.41 of the crescent, and more of it further apart, so the volume has to
/// fall short of the two bodies' own by over a quarter of the crescent. The uncut ring does not.
/// The sizes are related to the ones docs/12 tells of, not the same.
#[test]
fn a_rod_in_a_ring_of_its_own_radius_joins_and_cuts() {
    let (tall, long) = (6.0, 20.0);
    for radius in [5.0, 12.5] {
        for apart in [1.1e-5, 1.5e-5, 1.9e-5, 1e-4] {
            for turn in [0.0, 1.1] {
                let z = [0.0, 0.0, 1.0];
                let ring = run(
                    &rod([0.0; 3], z, radius + 4.0, tall),
                    &rod([0.0, 0.0, -1.0], z, radius, tall + 2.0),
                    Subtract,
                );
                let at = [apart * fmath::cos(turn), apart * fmath::sin(turn), -5.0];
                let pin = rod(at, z, radius, long);
                let wide = radius + 4.0;
                let ring_volume = PI * (wide * wide - radius * radius) * tall;
                let crescent = 2.0 * radius * apart * tall;
                let within = 1e-5 * 2.0 * PI * radius * tall;
                let what = format!("radius {radius}, {apart:e} apart, turned {turn}");
                let both = ring_volume + PI * radius * radius * long - crescent;
                let taken = |body: &Brep, of: f64| of - volume(body) > crescent / 4.0;
                let sum = both + crescent;
                for joined in [run(&ring, &pin, Union), run(&pin, &ring, Union)] {
                    holds(&joined, 1, both, within, &what);
                    assert!(
                        taken(&joined, sum),
                        "{what}: joined, the crescent counts twice"
                    );
                }
                let left = run(&ring, &pin, Subtract);
                holds(&left, 1, ring_volume - crescent, within, &what);
                assert!(
                    taken(&left, ring_volume),
                    "{what}: cut, the crescent is left on"
                );
                assert!(!taken(&ring, ring_volume), "{what}: the uncut ring passes");
            }
        }
    }
}

/// A hole of radius 1.5 runs `deep` into the top of a rod of radius 2, at a slant to it seen from
/// above. The lens it takes is no deeper than that and no larger than a box round it. Within a
/// third of that box's width and length each sag is at most `deep / 9 * 2`, so the lens is at
/// least `5 / 9` of `deep` thick over a ninth of the box: `5 / 81` of it, over the twentieth asked.
#[test]
fn a_slanted_hole_that_clips_a_rod_takes_a_lens() {
    let (radius, bore, long) = (2.0, 1.5, 30.0);
    let body = rod([0.0; 3], [1.0, 0.0, 0.0], radius, long);
    let whole = PI * radius * radius * long;
    for deep in [1.5e-5, 1e-4, 1e-3] {
        for degrees in [8.0_f64, 35.0] {
            let (s, c) = (
                fmath::sin(degrees.to_radians()),
                fmath::cos(degrees.to_radians()),
            );
            let hole = rod(
                [15.0 - 30.0 * c, 30.0 * s, radius + bore - deep],
                [c, -s, 0.0],
                bore,
                60.0,
            );
            // the lens lies where both sags together are under `deep`: in a slanted box, 2a by 2b
            let (a, b) = ((2.0 * radius * deep).sqrt(), (2.0 * bore * deep).sqrt());
            let most = deep * 4.0 * a * b / s;
            let what = format!("{deep:e} deep, {degrees} degrees");
            let left = run(&body, &hole, Subtract);
            holds(&left, 1, whole - most / 2.0, most / 2.0 + 1e-9, &what);
            // no margin here: a twentieth of the smallest box is 2.7e-10
            let taken = |body: &Brep| whole - volume(body) > most / 20.0;
            assert!(taken(&left), "{what}: the lens is left on");
            assert!(!taken(&body), "{what}: the uncut rod passes");
        }
    }
}
