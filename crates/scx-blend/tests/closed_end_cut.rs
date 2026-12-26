// Written for solidcorex. Apache-2.0.
//! A round of a wall's foot that ends on the wall of a bore through the foot (row PF9039). The
//! round's cylinder and the bore's meet in one closed curve, and two arcs of it join the ends
//! of the round's rails. The end was cut on the wrong one, out over a rail and round the
//! bore's far side, wherever the curve happened to close within the right one, which the
//! seam of the bore's wall moves: a body 0.4 mm3 short whose faces cross.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendOptions, Blended, InsertError};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;

use crate::sc::b5::round_ask;
use crate::sc::{block, cut, edge_at, frame, mm, sound, union, vol, with_cx};

/// The two pieces of the foot.
const PICKS: [[f64; 3]; 2] = [[14.7, 15.0, 20.0], [45.3, 15.0, 20.0]];

/// A step 60 x 30 x 20 with a wall 20 high from y = 15 back, its foot parted at x = 30 by a
/// bore of radius 1 rising `lean` degrees into the wall, its axis `off` out from the foot at the
/// shelf's height, its wall's seam `seam` round from x.
fn bored_foot(lean: f64, off: f64, seam: f64) -> Brep {
    let step = union(
        &block([0.0; 3], [60.0, 30.0, 20.0]),
        &block([0.0, 15.0, 0.0], [60.0, 15.0, 40.0]),
    );
    let [s, sin] = [lean.to_radians(), seam].map(fmath::sin);
    let [c, cos] = [lean.to_radians(), seam].map(fmath::cos);
    let from = [30.0, 15.0 + off - 60.0 * c, 20.0 - 60.0 * s];
    let f = frame(from, [0.0, c, s], [cos, -sin * s, sin * c]);
    let bore = with_cx(|cx| scx_make::cylinder(&f, mm(1.0), mm(160.0), cx).unwrap().body);
    cut(&step, &bore)
}

fn blended(
    body: &Brep,
    at: &[[f64; 3]],
    size: f64,
    proofs: Proofs,
) -> Result<Blended, InsertError> {
    let settings = Settings::new().with_proofs(proofs);
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let edges = at.iter().map(|p| edge_at(body, *p)).collect();
    scx_blend::blend_with(
        body,
        &[round_ask(edges, size)],
        &BlendOptions::default(),
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
}

/// Both pieces of the foot rounded, and each alone, where the end's curve closes on the
/// round's own arc of it. Expected: the integral over the round's section of 60 less the
/// bore's chord there, which the two pieces share evenly.
#[test]
fn a_foots_round_ends_on_the_bore_the_short_way_wherever_its_seam_lies() {
    let both = (&PICKS[..], 1.0);
    let each = [both, (&PICKS[..1], 0.5), (&PICKS[1..], 0.5)];
    let mut wrong = Vec::new();
    for (lean, off, size, seam, picked, expected) in [
        (45.0, 0.3, 1.0, 0.0, &each[..], 12.516_837),
        (45.0, 0.3, 1.0, -0.7, &each[..1], 12.516_837),
        (37.0, 0.45, 0.85, 3.1, &each[..1], 9.044_323),
    ] {
        let body = bored_foot(lean, off, seam);
        let whole = vol(&body);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for &(at, share) in picked {
                let case = format!("{proofs:?} lean {lean} seam {seam}, {} picked", at.len());
                let done =
                    blended(&body, at, size, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
                sound(&case, &done.done.body);
                let gave = vol(&done.done.body) - whole;
                if (gave - share * expected).abs() > 1e-5 {
                    wrong.push(format!("{case}: gave {gave}, not {}", share * expected));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
