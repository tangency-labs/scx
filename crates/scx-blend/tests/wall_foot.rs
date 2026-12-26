// Written for solidcorex. Apache-2.0.
//! Row `PF5551`: one rule for the material under a wall's foot that a convex round's band
//! reaches. The round stops on the wall carried on down through the face it rolls on; the
//! material under the wall's foot stays (as `round_into_wall` and `keep_features` build it,
//! as the plate's round of PF5527, and as the pin builds each case here). A chamfer keeps the
//! owner's ruling d7 (2026-10-30): built as if the walls went on, what it takes cut from the
//! body. Each case is the minimal solid built from plain
//! values, asserted against its section integral (Pappus for the turned ones), Full clean.
//!
//! - The PF1559 block 40 x 30 x 20 with a 4 x 4 x 5 boss at y 6..10 astride the contact line
//!   of the front top edge's round of 8 (band y 0..8): the block less its round, the boss's
//!   80, and the column under the boss's footprint between the round and the top,
//!   `4 int_6^8 (8 - sqrt(64 - (8 - y)^2)) dy`, wherever the boss stands along x (t2's
//!   review 1218zl: before, 0.673 short where the boss covered the edge's middle). Its
//!   chamfer of 8 is left out: still 22808 at x 14 and 22800 at x 18, waiting on the chamfer
//!   decision (ruling d7 against the wall-whole rule).
//! - The stepped bar's profile turned about z (a cylinder of radius 10, 5 high, with a boss of
//!   radius 7 on it, 10 high in all): the rim's round `d` past the 3 wide annulus, stopped on
//!   the boss's cylinder carried down. By Pappus, what goes is
//!   `int_7^10 2 pi rho (5 - z(rho)) drho` with `z` the section's arc; the integral is taken
//!   by the midpoint rule, checked on the chamfer's line against its closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use core::f64::consts::PI;
use scx_num::fmath;

use scx_blend::{InsertError, Size};
use scx_brep::{Brep, EdgeId};
use scx_surface::blend::Section;

use crate::sc::{
    blended_past, block, edge_at, frame, mm, polygon, rel, revolve_in, round, round_cut_under,
    sound, union, vol,
};

/// A round of `r` rolled past a foot, so stopped on the wall: a foot that runs along the whole
/// edge is kept unasked (row `PF7858`).
fn round_past(b: &Brep, e: EdgeId, r: f64) -> Result<Brep, InsertError> {
    blended_past(b, &[e], Size::Radius(mm(r)), Section::Circle)
}

/// The stepped profile turned about z (WR-631's bar's).
const STEP: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [10.0, 0.0],
    [10.0, 5.0],
    [7.0, 5.0],
    [7.0, 10.0],
    [0.0, 10.0],
];

/// `int_0^u (8 - sqrt(64 - s^2)) ds`: the depth the round of 8 takes off the top, `u` in from
/// its contact line.
fn depth_under(u: f64) -> f64 {
    8.0 * u - (0.5 * u * (64.0 - u * u).sqrt() + 32.0 * fmath::asin(u / 8.0))
}

#[test]
fn a_boss_astride_the_contact_line_keeps_its_column_wherever_it_stands() {
    let rounded = 24000.0 - 40.0 * (1.0 - PI / 4.0) * 64.0 + 80.0 + 4.0 * depth_under(2.0);
    let top = block([0.0; 3], [40.0, 30.0, 20.0]);
    for x in [14.0, 15.9, 16.1, 18.0] {
        let boss = union(&top, &block([x, 6.0, 20.0], [4.0, 4.0, 5.0]));
        let e = edge_at(&boss, [2.0, 0.0, 20.0]);
        let got = round(&boss, &[e], 8.0).unwrap_or_else(|err| panic!("x {x}: {err:?}"));
        sound(&format!("boss at {x}"), &got);
        let v = vol(&got);
        assert!(
            rel(v, rounded) < 1e-9,
            "x {x}: volume {v} against {rounded}"
        );
        assert_eq!(got.faces().count(), 12, "x {x}");
    }
}

/// What the rim's blend of `d` takes off the stepped cylinder, the boss's foot kept: by
/// Pappus over `7 <= rho <= 10`, the section's height `5 - z(rho)` above its line (a chamfer)
/// or arc (a round about `(10 - d, 5 - d)`), by the midpoint rule over 200000 spans.
fn rim_taken(d: f64, chamfered: bool) -> f64 {
    let z = |rho: f64| {
        if chamfered {
            15.0 - d - rho
        } else {
            5.0 - d
                + (d * d - (rho - 10.0 + d) * (rho - 10.0 + d))
                    .max(0.0)
                    .sqrt()
        }
    };
    let n = 200_000;
    let h = 3.0 / f64::from(n);
    (0..n)
        .map(|i| {
            let rho = 7.0 + h * (f64::from(i) + 0.5);
            2.0 * PI * rho * (5.0 - z(rho)).max(0.0) * h
        })
        .sum()
}

#[test]
fn a_rim_round_past_its_annulus_stops_on_the_boss_carried_down() {
    let cyl = revolve_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&STEP),
    );
    let whole = PI * (100.0 + 49.0) * 5.0;
    let e = edge_at(&cyl, [10.0, 0.0, 5.0]);
    // the chamfer's in closed form: int_7^10 2 pi rho (rho - 10 + d) drho
    let closed = |d: f64| 2.0 * PI * ((1000.0 - 343.0) / 3.0 + (d - 10.0) * (100.0 - 49.0) / 2.0);
    for d in [3.5, 4.0] {
        assert!(
            rel(rim_taken(d, true), closed(d)) < 1e-9,
            "d {d}: quadrature"
        );
        let got = round_past(&cyl, e, d).unwrap_or_else(|err| panic!("d {d}: {err:?}"));
        sound(&format!("rim round {d}"), &got);
        let (v, want) = (vol(&got), whole - rim_taken(d, false));
        assert!(rel(v, want) < 1e-9, "d {d}: volume {v} against {want}");
        // unasked the boss's foot is kept (row PF7858): the ball, tangent to the disc's side,
        // passes through it, so its arc stands higher by what it had fallen below the foot
        let got = round(&cyl, &[e], d).unwrap_or_else(|err| panic!("d {d} kept: {err:?}"));
        sound(&format!("rim round {d} kept"), &got);
        let fallen = d - (d * d - (d - 3.0) * (d - 3.0)).sqrt();
        let (v, want) = (vol(&got), want + PI * (100.0 - 49.0) * fallen);
        assert!(rel(v, want) < 1e-9, "d {d} kept: volume {v} against {want}");
    }
}

/// t2's review 1218zz7: an R10 cylinder from z 0 to 5 under an R7 cylinder from z 5 to 10
/// on the parallel axis through `(d, 0)`, the outer top rim rounded at R4. Its contact
/// circle is R6, and at every offset here the boss's whole foot (radii `7 - |d|` to
/// `7 + |d|` from the rim's axis) lies inside the band 6..10: the material under the foot
/// stays, the round stopping on the boss carried down (before, every offset off zero took
/// the unrestricted rim cut, 2144.021105411, with six faces). The volumes are t2's: the
/// unrestricted cut plus what lies under the foot, for angle `theta` out to
/// `rho = d cos theta + sqrt(49 - d^2 sin^2 theta)`,
/// `int_0^2pi int_6^rho r (4 - sqrt(16 - (r - 6)^2)) dr dtheta`, by the radial
/// antiderivative at 4096 angular stations (cross-checked by the covered angle at each
/// radius within 2e-10), and the pin's (6ead6f50ca: five faces and these volumes at every
/// offset).
#[test]
fn an_off_axis_boss_on_a_rounded_rim_keeps_its_foot() {
    let side = |o: [f64; 3], pts: &[[f64; 2]]| {
        revolve_in(&frame(o, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]), polygon(pts))
    };
    let base = side(
        [0.0; 3],
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 5.0], [0.0, 5.0]],
    );
    for (d, want) in [
        (0.0, 2145.805411363),
        (0.0001, 2145.805411391),
        (0.01, 2145.805695268),
        (0.1, 2145.833807942),
        (0.5, 2146.519027211),
        (-0.5, 2146.519027211),
    ] {
        let boss = side(
            [d, 0.0, 0.0],
            &[[0.0, 5.0], [7.0, 5.0], [7.0, 10.0], [0.0, 10.0]],
        );
        let body = union(&base, &boss);
        let e = edge_at(&body, [10.0, 0.0, 5.0]);
        let got = round_past(&body, e, 4.0).unwrap_or_else(|err| panic!("d {d}: {err:?}"));
        sound(&format!("off-axis boss d {d}"), &got);
        let v = vol(&got);
        assert!((v - want).abs() < 1e-8, "d {d}: volume {v} against {want}");
        assert_eq!(got.faces().count(), 5, "d {d}");
    }
}

/// Row `PF5612` (Brett D69): the same rounds cut under the wall's foot
/// ([`scx_blend::WallFoot::CutUnder`]): the boss astride the round of 8 stands whole over the
/// round's whole cut, `24000 - 40 * 64 (1 - pi / 4) + 80` (23530.619298297, the prototype's
/// figure, PF5590), wherever it stands.
#[test]
fn a_boss_astride_a_round_cut_under_stands_over_the_whole_round() {
    let want = 24000.0 - 40.0 * (1.0 - PI / 4.0) * 64.0 + 80.0;
    assert!(rel(want, 23_530.619_298_297) < 1e-12, "{want}");
    let top = block([0.0; 3], [40.0, 30.0, 20.0]);
    for x in [14.0, 18.0] {
        let boss = union(&top, &block([x, 6.0, 20.0], [4.0, 4.0, 5.0]));
        let e = edge_at(&boss, [2.0, 0.0, 20.0]);
        let got = round_cut_under(&boss, &[e], 8.0).unwrap_or_else(|err| panic!("x {x}: {err:?}"));
        sound(&format!("boss at {x} cut under"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "x {x}: volume {v} against {want}");
    }
}

/// Row `PF5612`: the stepped cylinder's rim round of `d` past its annulus, cut under the
/// boss's foot: the whole ring by Pappus, `int_{10-d}^10 2 pi rho (5 - z(rho)) drho` by the
/// midpoint rule (2188.222927051 and 2144.021105411 left at 3.5 and 4, the prototype's
/// figures); and the off-axis boss of t2's 1218zz7 over the rim's round of 4 the same
/// 2144.021105411 at every offset.
#[test]
fn a_rim_round_cut_under_the_boss_takes_its_whole_ring() {
    let ring = |d: f64| {
        let n = 200_000;
        let h = d / f64::from(n);
        (0..n)
            .map(|i| {
                let rho = 10.0 - d + h * (f64::from(i) + 0.5);
                let u = rho - 10.0 + d;
                let z = 5.0 - d + (d * d - u * u).max(0.0).sqrt();
                2.0 * PI * rho * (5.0 - z) * h
            })
            .sum::<f64>()
    };
    let cyl = revolve_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&STEP),
    );
    let whole = PI * (100.0 + 49.0) * 5.0;
    let e = edge_at(&cyl, [10.0, 0.0, 5.0]);
    for (d, left) in [(3.5, 2_188.222_927_051), (4.0, 2_144.021_105_411)] {
        let want = whole - ring(d);
        assert!(rel(want, left) < 1e-9, "d {d}: {want} against {left}");
        let got = round_cut_under(&cyl, &[e], d).unwrap_or_else(|err| panic!("d {d}: {err:?}"));
        sound(&format!("rim round {d} cut under"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "d {d}: volume {v} against {want}");
    }
    let side = |o: [f64; 3], pts: &[[f64; 2]]| {
        revolve_in(&frame(o, [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]), polygon(pts))
    };
    let base = side(
        [0.0; 3],
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 5.0], [0.0, 5.0]],
    );
    for d in [0.0, 0.1, 0.5] {
        let boss = side(
            [d, 0.0, 0.0],
            &[[0.0, 5.0], [7.0, 5.0], [7.0, 10.0], [0.0, 10.0]],
        );
        let body = union(&base, &boss);
        let e = edge_at(&body, [10.0, 0.0, 5.0]);
        let got = round_cut_under(&body, &[e], 4.0).unwrap_or_else(|err| panic!("d {d}: {err:?}"));
        sound(&format!("off-axis boss d {d} cut under"), &got);
        let v = vol(&got);
        assert!(
            (v - 2_144.021_105_411).abs() < 1e-8,
            "d {d}: volume {v} against 2144.021105411"
        );
    }
}
