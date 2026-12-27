// Written for solidcorex. Apache-2.0.
//! Equal chamfers on the end of a ramped groove (row `PF9766`): a floor arc of radius 5 that starts flat and
//! runs on smoothly into a straight ramp. One end of the groove is on a disc's round wall, the
//! other on a flat side at a slant.
//!
//! **The truth.** Each foot stands the size asked from the edge along its own face's section,
//! in the plane square to the edge, at every station (ruling D59), and the chamfer is ruled
//! between the feet. The volumes taken are integrals of those sections along the edge with
//! their moment about it, made outside both kernels (research 88 "PF9766 as built") and refined
//! apart in the steps along a section and in the stations along the edge: refining either
//! further moves none of them by `2e-6`.
//!
//! **Three picks, three ends.**
//!
//! - The arc alone, today: the chamfer is carried on past the joint along the floor's own
//!   cylinder until it comes out of the ramp's plane ([`Row::run_on`]). This is the answer from
//!   before ruling D166, and what the first test holds.
//! - The arc alone, by D166: the chamfer stops square to the edge at the joint
//!   ([`Row::square`]). It becomes the default with row `PF9234`, which then changes
//!   [`Row::run_on`] for [`Row::square`] in the first test.
//! - The arc and the ramp's edge, both picked: one chamfer up the whole ramp. That is neither of
//!   the two above, and D166 does not change it.
//!
//! The ramp's edge picked alone already ends square at the joint.
//!
//! solidcore's volumes differ at every size: `bug:chamfer-single-edge-one-offset`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::{Brep, EdgeId};
use scx_num::fmath;

use super::sc::{
    arc, chamfer, cut, edge_at, extrude_in, extrude_xy, frame, line, rel, sound, union, vol,
};

/// The disc's radius.
const DISC: f64 = 18.0;
/// The floor arc's radius.
const FLOOR: f64 = 5.0;
/// The top of the disc.
const TOP: f64 = 10.0;
/// The tip the disc runs out to.
const TIP: [f64; 2] = [6.0, 25.0];

/// How near a volume taken must come to its truth, of itself: about three times the furthest of
/// these rows, `3.4e-6`: the ramp's edge alone, on the disc side at 0.5, which is also the worst of
/// both picks together (`1.3e-6`). The arc alone is worst on the flat side at 0.5 (`3.3e-6`).
const NEAR: f64 = 1e-5;

/// The end of the groove picked.
#[derive(Clone, Copy, Debug)]
enum End {
    /// On the disc's round wall.
    Round,
    /// On the tip's flat side.
    Flat,
}

/// A disc 20 high with a pointed tip, a groove across it whose floor turns up into a ramp of
/// `ramp` degrees, and a half disc on the low side in front of the groove.
fn body(ramp: f64) -> Brep {
    // where the tip's line touches the disc
    let far = fmath::hypot(TIP[0], TIP[1]);
    let at = fmath::atan2(TIP[1], TIP[0]) - fmath::acos(DISC / far);
    let touch = [DISC * fmath::cos(at), DISC * fmath::sin(at)];
    let pi = core::f64::consts::PI;
    let disc = extrude_xy(
        vec![
            arc([0.0, 0.0], DISC, pi, pi + at),
            line(touch, TIP),
            line(TIP, [-DISC, 0.0]),
        ],
        vec![],
        -TOP,
        TOP,
    );
    let (low, slope) = (joint(ramp), ramp.to_radians());
    let high = 15.0;
    let end = low[0] + (high - low[1]) / fmath::tan(slope);
    // the groove's profile in the y, z plane, pulled along x
    let groove = extrude_in(
        &frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        vec![
            arc([0.0, FLOOR], FLOOR, -0.5 * pi, slope),
            line(low, [end, high]),
            line([end, high], [-30.0, high]),
            line([-30.0, high], [-30.0, 0.0]),
            line([-30.0, 0.0], [0.0, 0.0]),
        ],
        vec![],
        -40.0,
        40.0,
    );
    let half = extrude_xy(
        vec![
            arc([0.0, 0.0], DISC, pi, pi),
            line([DISC, 0.0], [-DISC, 0.0]),
        ],
        vec![],
        0.0,
        TOP,
    );
    union(&cut(&disc, &groove), &half)
}

/// The y and z where the floor's arc runs on into the ramp.
fn joint(ramp: f64) -> [f64; 2] {
    let slope = ramp.to_radians();
    [FLOOR * fmath::sin(slope), FLOOR * (1.0 - fmath::cos(slope))]
}

/// The edge of the groove's `end` over the point (y, z) of its profile.
fn edge(b: &Brep, end: End, [y, z]: [f64; 2]) -> EdgeId {
    let x = match end {
        End::Round => (DISC * DISC - y * y).sqrt(),
        End::Flat => -DISC + (TIP[0] + DISC) / TIP[1] * y,
    };
    edge_at(b, [x, y, z])
}

/// The floor's arc at `end`, by its middle.
fn floor(b: &Brep, end: End, ramp: f64) -> EdgeId {
    edge(b, end, joint(0.5 * ramp))
}

/// The ramp's edge at `end`, by its middle.
fn slope(b: &Brep, end: End, ramp: f64) -> EdgeId {
    let low = joint(ramp);
    let top = low[0] + (TOP - low[1]) / fmath::tan(ramp.to_radians());
    edge(b, end, [0.5 * (low[0] + top), 0.5 * (low[1] + TOP)])
}

/// What a chamfer of `d` on `picks` takes off `b`, the body sound.
fn taken(case: &str, b: &Brep, picks: &[EdgeId], d: f64) -> f64 {
    let out = chamfer(b, picks, d).unwrap();
    sound(case, &out);
    vol(b) - vol(&out)
}

/// The volumes a chamfer of the floor's arc alone takes.
struct Row {
    ramp: f64,
    end: End,
    d: f64,
    /// Ended square to the edge at the joint.
    square: f64,
    /// Carried on until it comes out of the ramp's plane.
    run_on: f64,
}

const fn row(ramp: f64, end: End, d: f64, square: f64, run_on: f64) -> Row {
    Row {
        ramp,
        end,
        d,
        square,
        run_on,
    }
}

#[test]
fn a_chamfer_on_the_floors_arc_alone_holds_its_size_at_every_station() {
    for r in [
        row(30.0, End::Round, 1.0, 1.379_138, 2.282_085),
        row(45.0, End::Round, 1.5, 4.792_492, 7.308_169),
        row(60.0, End::Round, 0.5, 0.674_058, 0.823_707),
        row(60.0, End::Round, 2.0, 11.709_893, 16.864_804),
        row(60.0, End::Round, 3.0, 27.731_369, 42.546_315),
        row(80.0, End::Round, 2.0, 15.675_928, 20.697_409),
        row(60.0, End::Flat, 0.5, 0.781_625, 0.902_174),
        row(60.0, End::Flat, 2.0, 12.568_096, 16.764_120),
    ] {
        let b = body(r.ramp);
        let case = format!("ramp {} {:?} {}", r.ramp, r.end, r.d);
        let got = taken(&case, &b, &[floor(&b, r.end, r.ramp)], r.d);
        assert!(rel(got, r.run_on) < NEAR, "{case}: {got}, not {}", r.run_on);
        // the joint's far side is not empty: the two readings of the end are apart
        assert!(r.run_on - r.square > 0.1, "{case}");
    }
}

/// Both edges picked: one chamfer from the floor up the ramp and out through the top.
#[test]
fn a_chamfer_on_the_arc_and_the_ramp_holds_its_size_across_their_joint() {
    for (ramp, end, d, want) in [
        (60.0, End::Round, 0.5, 1.734_240),
        (80.0, End::Round, 2.0, 27.362_104),
        (30.0, End::Flat, 1.0, 13.528_360),
        (60.0, End::Flat, 2.0, 29.309_720),
    ] {
        let b = body(ramp);
        let case = format!("ramp {ramp} {end:?} {d}");
        let picks = [floor(&b, end, ramp), slope(&b, end, ramp)];
        let got = taken(&case, &b, &picks, d);
        assert!(rel(got, want) < NEAR, "{case}: {got}, not {want}");
    }
}

/// The ramp's edge alone ends square at the joint, so what both edges take and it does not is
/// the arc's chamfer ended square there.
#[test]
fn a_chamfer_on_the_ramp_alone_ends_square_at_the_joint() {
    for (end, d, both, arc_square) in [
        (End::Round, 0.5, 1.734_240, 0.674_058),
        (End::Flat, 0.5, 1.763_828, 0.781_625),
        (End::Flat, 2.0, 29.309_720, 12.568_096),
    ] {
        let b = body(60.0);
        let case = format!("{end:?} {d}");
        let got = taken(&case, &b, &[slope(&b, end, 60.0)], d);
        let want = both - arc_square;
        assert!(rel(got, want) < NEAR, "{case}: {got}, not {want}");
    }
}
