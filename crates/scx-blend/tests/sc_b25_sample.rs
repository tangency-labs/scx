// Written for solidcorex. Apache-2.0.
//! SolidCraft's `sample_design_builds` (PF3018 batch B25, `crates/engine/src/tests.rs`),
//! restated on scx's makers, Booleans and rounds with no app script: the app's sample part, an
//! 80 x 50 x 8 plate with its four upright edges rounded to 6, two through holes of diameter 8
//! at (12, 25) and (68, 25), a boss of diameter 24 at (40, 25) up to z = 22, and a bore of
//! diameter 12 through the boss and plate. One solid, and its volume the closed form
//! `80 x 50 x 8 - 4 (36 - 9 pi) 8 - 2 pi 16 x 8 + pi 144 x 14 - pi 36 x 22` (SolidCraft held 1e-3;
//! here the measure's accuracy).
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use crate::sc::{block, cut, cylinder, edges_at, rel, round, sound, union, vol};

#[test]
fn sample_design_builds() {
    let plate = block([0.0; 3], [80.0, 50.0, 8.0]);
    let corners = edges_at(
        &plate,
        &[
            [0.0, 0.0, 4.0],
            [80.0, 0.0, 4.0],
            [80.0, 50.0, 4.0],
            [0.0, 50.0, 4.0],
        ],
    );
    let mut part = round(&plate, &corners, 6.0).unwrap();
    for x in [12.0, 68.0] {
        part = cut(
            &part,
            &cylinder([x, 25.0, -1.0], [0.0, 0.0, 1.0], 4.0, 10.0),
        );
    }
    part = union(
        &part,
        &cylinder([40.0, 25.0, 8.0], [0.0, 0.0, 1.0], 12.0, 14.0),
    );
    part = cut(
        &part,
        &cylinder([40.0, 25.0, -1.0], [0.0, 0.0, 1.0], 6.0, 24.0),
    );
    sound("sample", &part);
    assert_eq!(part.lumps().count(), 1);
    let want = 80.0 * 50.0 * 8.0 - 4.0 * (36.0 - PI * 9.0) * 8.0 - 2.0 * PI * 16.0 * 8.0
        + PI * 144.0 * 14.0
        - PI * 36.0 * 22.0;
    let v = vol(&part);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
}
