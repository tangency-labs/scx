// Written for solidcorex. Apache-2.0.
//! Issue 3356: the top rim of a hole and the block's long top edge beside it, blended in one call.
//!
//! A block 40 x 30 x 5 with a through hole of radius 5, `wall` of flat between the hole and the front
//! side. What the call asks for is the part less both blends. At a depth `h` under the top the edge's
//! blend stands `i(h)` in from the front and the rim's `j(h)` out from the hole, `r - sqrt(r^2 -
//! (r - h)^2)` for a round and `d - h` for a chamfer. So the section there is the block's rectangle
//! less a strip `i` wide and less a disc of radius `5 + j`, of which the part in the strip is counted
//! once: a segment of the disc in closed form. The volume is that area's integral over the height.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError};
use scx_brep::op::Settings;
use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_curve::Curve;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::vector3d::Vec3;

use crate::sc::b5::{
    block, chamfer_ask, cut, edge_at, frame, mm, p3, round_ask, vol, with_cx, with_settings,
};

const HOLE: f64 = 5.0;
const HIGH: f64 = 5.0;

/// Where a hole's seam stands, in degrees from +X: round angles, towards the edge and away from it,
/// and where SolidCraft puts it for a simple hole.
const SEAMS: [f64; 6] = [0.0, 27.6, 90.0, 180.0, 270.0, 35.1223];

/// A blend of one edge.
#[derive(Clone, Copy, Debug)]
enum Kind {
    Round(f64),
    Chamfer(f64),
}
use Kind::{Chamfer, Round};

impl Kind {
    fn size(self) -> f64 {
        match self {
            Round(r) => r,
            Chamfer(d) => d,
        }
    }

    /// How far in from the edge the blend stands at `h` under the flat.
    fn inset(self, h: f64) -> f64 {
        match self {
            Round(r) if h < r => r - (h * (2.0 * r - h)).sqrt(),
            Chamfer(d) if h < d => d - h,
            _ => 0.0,
        }
    }

    fn ask(self, e: EdgeId) -> BlendAsk {
        match self {
            Round(r) => round_ask(vec![e], r),
            Chamfer(d) => chamfer_ask(vec![e], d),
        }
    }
}

/// The area of the section `h` under the top.
fn area(wall: f64, rim: Kind, edge: Kind, h: f64) -> f64 {
    let (strip, radius) = (edge.inset(h), HOLE + rim.inset(h));
    let off = HOLE + wall - strip;
    let twice = if radius > off {
        radius * radius * fmath::acos(off / radius) - off * (radius * radius - off * off).sqrt()
    } else {
        0.0
    };
    40.0 * (30.0 - strip) - (PI * radius * radius - twice)
}

/// The volume of the part less both blends. The steps are finer towards the flat and towards where a
/// blend ends, by the substitution `t^3 (4 - 3t)`.
fn want(wall: f64, rim: Kind, edge: Kind) -> f64 {
    let (a, b) = (rim.size(), edge.size());
    let stops = [0.0, a.min(b), a.max(b)];
    let below = (HIGH - stops[2]) * area(wall, rim, edge, HIGH);
    let steps = 20_000;
    stops.windows(2).fold(below, |sum, w| {
        let at = |i: i32| {
            let t = f64::from(i) / f64::from(steps);
            w[0] + (w[1] - w[0]) * t * t * t * (4.0 - 3.0 * t)
        };
        let part = |i| area(wall, rim, edge, 0.5 * (at(i) + at(i + 1))) * (at(i + 1) - at(i));
        sum + (0..steps).map(part).sum::<f64>()
    })
}

/// The block with its hole, the seam at `seam` degrees.
fn part(wall: f64, seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let f = frame(p3(20.0, HOLE + wall, -1.0), Vec3::Z, Vec3::new(c, s, 0.0));
    let post = with_cx(|cx| scx_make::cylinder(&f, mm(HOLE), mm(HIGH + 2.0), cx).unwrap()).body;
    cut(&block([0.0; 3], [40.0, 30.0, HIGH]), &post)
}

/// The hole's top rim and the front top edge.
fn picks(b: &Brep) -> [EdgeId; 2] {
    let rim = b.edges().find(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
            if (c.frame().origin().z - HIGH).abs() < 1e-9)
    });
    [rim.unwrap().id(), edge_at(b, p3(3.0, 0.0, HIGH))]
}

fn blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    with_settings(&settings, |cx| scx_blend::blend(b, asks, cx)).map(|made| made.done.body)
}

/// Both orders of `rim` and `edge` build the part less both blends.
fn both_orders(wall: f64, rim: Kind, edge: Kind, seam: f64, proofs: Proofs) {
    let b = part(wall, seam);
    let [r, e] = picks(&b);
    let want = want(wall, rim, edge);
    for asks in [[rim.ask(r), edge.ask(e)], [edge.ask(e), rim.ask(r)]] {
        let what = format!("wall {wall} {rim:?} {edge:?} seam {seam} {proofs:?}");
        let made = blended(&b, &asks, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let got = vol(&made);
        assert!((got - want).abs() < 1e-5, "{what}: {got} for {want}");
        let settings = Settings::new().with_proofs(proofs);
        let checked = with_settings(&settings, |cx| scx_check::check(&made, cx, Scope::Full));
        assert!(checked.unwrap().is_clean(), "{what}");
    }
}

#[test]
fn the_volume_wanted_is_the_reported_one() {
    assert!((want(0.5, Round(0.5), Round(0.5)) - 5603.45443).abs() < 1e-5);
}

#[test]
fn a_rim_and_the_edge_beside_it_round_in_either_order_at_any_seam() {
    for seam in SEAMS {
        for (rim, edge) in [(0.5, 0.5), (0.5, 0.3)] {
            both_orders(0.5, Round(rim), Round(edge), seam, Proofs::Sample);
        }
    }
}

/// The wall is as thick as the edge's round is wide, so the hole's rim touches the round's contact line.
/// The place of the touch is told from the two of them, and at some seams the contact line ends there.
#[test]
fn a_wall_as_thick_as_the_edges_round_is_touched_once() {
    for seam in [27.6, 35.1223] {
        for rim in [0.2, 1.0] {
            both_orders(1.0, Round(rim), Round(1.0), seam, Proofs::Sample);
        }
    }
}

#[test]
fn a_wall_thinner_than_either_round_is_rounded_from_both_sides() {
    for wall in [0.1, 0.3, 0.45] {
        for seam in [90.0, 270.0, 35.1223] {
            both_orders(wall, Round(0.5), Round(0.5), seam, Proofs::Sample);
        }
    }
}

#[test]
fn chamfers_and_a_round_beside_a_chamfer_cross_the_same_way() {
    for wall in [0.3, 0.5] {
        for seam in [90.0, 35.1223] {
            for (rim, edge) in [
                (Chamfer(0.5), Chamfer(0.5)),
                (Round(0.5), Chamfer(0.3)),
                (Chamfer(0.3), Round(0.5)),
            ] {
                both_orders(wall, rim, edge, seam, Proofs::Sample);
            }
        }
    }
}

#[test]
fn both_picks_of_one_ask_are_the_same_two_blends() {
    let b = part(0.5, 0.0);
    let made = blended(&b, &[round_ask(picks(&b).to_vec(), 0.5)], Proofs::Sample).unwrap();
    assert!((vol(&made) - want(0.5, Round(0.5), Round(0.5))).abs() < 1e-5);
}

#[test]
fn the_two_orders_build_where_proofs_are_asked_for() {
    for wall in [0.3, 0.5] {
        both_orders(wall, Round(0.5), Round(0.5), 0.0, Proofs::Prove);
        both_orders(wall, Chamfer(0.5), Chamfer(0.5), 0.0, Proofs::Prove);
    }
}

/// A pocket cut from below, from y = 0.15 to 0.4, its roof higher than the edge's chamfer goes down: the
/// chamfer cuts into it, and neither the flat nor the two walls have an edge there. The part less both
/// blends and the pocket, what the chamfer and the pocket share counted once.
#[test]
fn a_pocket_from_below_that_enters_the_chamfer_is_cut_like_any_face() {
    let (wall, rim, edge) = (0.63, Chamfer(0.52), Chamfer(0.71));
    let plain = part(wall, 53.413);
    for roof in [4.6, 4.9, 4.99] {
        let b = cut(&plain, &block([2.0, 0.15, -1.0], [8.0, 0.4, roof]));
        let [r, e] = picks(&b);
        // over the pocket the chamfer's floor stands at 5 - 0.71 + y, under the roof up to `far`
        let far = (roof - HIGH + 0.71_f64).min(0.4);
        let top = roof - HIGH + 0.71;
        let shared = 6.0 * (top * (far - 0.15) - 0.5 * (far * far - 0.15 * 0.15));
        let want = want(wall, rim, edge) - 6.0 * 0.25 * roof + shared;
        for asks in [[rim.ask(r), edge.ask(e)], [edge.ask(e), rim.ask(r)]] {
            let made = blended(&b, &asks, Proofs::Sample).unwrap();
            let got = vol(&made);
            assert!((got - want).abs() < 1e-5, "roof {roof}: {got} for {want}");
            let checked = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap());
            assert!(checked.is_clean(), "roof {roof}");
        }
    }
}
