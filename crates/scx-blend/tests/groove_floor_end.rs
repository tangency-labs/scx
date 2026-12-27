// Written for solidcorex. Apache-2.0.
//! A round along the end of a groove's hollow floor, in the round wall of a disc, where the floor
//! runs on smoothly into a flat ramp whose own edge is not rounded (row `PF9719`).
//!
//! At the joint the ramp only touches the floor's cylinder, so the ball rolls on past it and still
//! cuts the solid, until it comes out of the ramp's plane. The round's rail on the wall meets that
//! plane twice, once before the joint on the plane carried back down, and once past it on
//! the ramp. A round that ended at the first left material standing, at sizes that hung on how far
//! the trace happened to run.
//!
//! These are the volumes of the floor's end picked alone, rounded on past the joint. Row `PF9234` will
//! have such a round stop square at the joint by default. With the ramp's edge picked too it is
//! another body, that edge rounded up to the top.

#![allow(clippy::unwrap_used)]

use super::sc::{arc, cut, cylinder, edge_at, extrude_in, frame, line, mm, rel, sound, vol};
use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::blend::Section;

/// A disc of radius 18 and height 20 about the z axis with a groove along x cut into its top: a
/// wall in the plane y = 0, a floor of radius 5 from (y, z) = (0, 0) turning up by `ramp` degrees, and
/// on from it a flat ramp to the top at z = 10, turned from the floor's end by `kink` radians. With the
/// edge of the floor on the disc's wall.
pub(crate) fn grooved(ramp: f64, kink: f64) -> (Brep, EdgeId) {
    let turn = ramp.to_radians();
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let low = [5.0 * s, 5.0 * (1.0 - c)];
    let up = turn + kink;
    let high = [
        low[0] + (15.0 - low[1]) * fmath::cos(up) / fmath::sin(up),
        15.0,
    ];
    let groove = extrude_in(
        &frame([-40.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        vec![
            arc([0.0, 5.0], 5.0, -core::f64::consts::FRAC_PI_2, turn),
            line(low, high),
            line(high, [0.0, 15.0]),
            line([0.0, 15.0], [0.0, 0.0]),
        ],
        vec![],
        0.0,
        80.0,
    );
    let disc = cylinder([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], 18.0, 20.0);
    let body = cut(&disc, &groove);
    let (y, z) = (
        5.0 * fmath::sin(0.5 * turn),
        5.0 * (1.0 - fmath::cos(0.5 * turn)),
    );
    let edge = edge_at(&body, [(18.0_f64 * 18.0 - y * y).sqrt(), y, z]);
    (body, edge)
}

/// `edge` of `body` rounded by `r`, its proofs made or sampled.
fn rounded(body: &Brep, edge: EdgeId, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &[ask], &mut cx).map(|made| made.done.body)
}

/// The volumes taken come from no kernel. Each is the flux of `(x - sqrt(18^2 - y^2), 0, 0)`, whose
/// divergence is one, through the round alone: it is zero on the disc's wall, the floor, the ramp and
/// the plane y = 0. The round is swept by the ball's arc between its feet, up to the joint all of it and
/// past it what lies on the solid's side of the ramp's plane, by Gauss sums that no longer move in the
/// digits given.
/// The short round was built only with sampled proofs; with full ones it was refused.
#[test]
fn a_round_on_a_groove_floors_end_runs_out_on_the_ramp_at_every_size() {
    let sizes = [
        (60.0, 1.4, 4.804_048_059_149),
        (60.0, 1.5, 5.662_047_088_867),
        (60.0, 2.0, 11.436_870_221_205),
        (60.0, 2.5, 20.230_542_618_601),
        (80.0, 0.5, 0.657_905_450_533),
    ];
    for (ramp, r, want) in sizes {
        let (body, edge) = grooved(ramp, 0.0);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("ramp {ramp}, r {r}, {proofs:?}");
            let out = rounded(&body, edge, r, proofs).unwrap();
            sound(&case, &out);
            let got = vol(&body) - vol(&out);
            assert!(rel(got, want) < 1e-5, "{case}: took {got}, not {want}");
        }
    }
}

/// The floor's end and the ramp's edge run straight on where the sine between them is within 1e-9. Just
/// inside that, either way, the round comes out on the ramp as at a smooth joint, which the turn
/// changes by less than 1e-7 of the volume (5.66168, by midpoint sums good to 2e-4). Outside, just or by a hundred
/// times, it may be refused, and is never cut short (row `PF9482` read the rail's end at the joint there: 2.0762).
#[test]
fn a_ramp_turned_a_hair_from_its_groove_floor_never_cuts_the_round_short() {
    for (kink, inside) in [
        (5e-10, true),
        (-5e-10, true),
        (2e-9, false),
        (-2e-9, false),
        (1e-7, false),
        (-1e-7, false),
    ] {
        let (body, edge) = grooved(60.0, kink);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("kink {kink}, {proofs:?}");
            let out = match rounded(&body, edge, 1.5, proofs) {
                Ok(out) => out,
                Err(e) => {
                    assert!(!inside, "{case}: {e}");
                    continue;
                }
            };
            sound(&case, &out);
            let got = vol(&body) - vol(&out);
            assert!(rel(got, 5.661_68) < 3e-4, "{case}: took {got}");
        }
    }
}
