// Written for solidcorex. Apache-2.0.
//! Two rounds of nearly one radius that trim each other on one wall (row `PF12464`), on the block of
//! [`leaning_round_past_upright`](crate::leaning_round_past_upright): `0..20 x 0..20 x 0..10`, its
//! side leaning in by 45 degrees, the upright edge at `(0, 20)` and the leaning one at `y = 20`.
//!
//! The rounds' cylinders both touch the wall `y = 20`. Where their radii are nearly equal they may meet
//! in a closed form: a rational quartic from the point where their lines of contact cross, round the
//! cylinders and back. On one span for each half its control points stand 1e4 mm off, and the check of a
//! curve's shape, whose limits come from that box, faulted the far side for a crease that uses the first five
//! hundredth: test 14 (radius) proving, test 12 (speed) sampling. The lobe has a short span at each end now (#2660).
//!
//! The volumes integrate the body's sections without a kernel, as that file's.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{edges_at, extrude_in, frame, mm, polygon, vol};

/// `body` with the edge at `at` rounded `r` under `proofs`.
fn rounded(body: &Brep, at: [f64; 3], r: f64, proofs: Proofs) -> Brep {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: edges_at(body, &[at]),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).unwrap().done.body
}

/// Every size builds and is clean, built and checked in either mode.
#[test]
fn a_crease_of_two_nearly_equal_rounds_is_clean_in_either_mode() {
    for (up, lean, upright_first, volume) in [
        (6.0, 6.0, true, 2_813.972_887_335_361),
        (6.0, 6.000_001, true, 2_813.972_851_484_966),
        (6.0, 6.000_005, true, 2_813.972_708_083_313),
        (6.0, 6.000_02, true, 2_813.972_170_326_324),
        (6.000_02, 6.0, false, 2_813.972_380_333_390),
        (6.0, 6.000_1, true, 2_813.969_302_267_8),
        (6.0, 6.01, true, 2_813.614_103_774_024),
        (6.0, 5.999_995, true, 2_813.973_066_587_273),
        (6.0, 5.999_999, true, 2_813.972_923_185_755),
        (7.5, 7.500_02, true, 2_712.774_753_322_728),
        (7.5, 7.500_1, true, 2_712.771_321_223_912),
        // built before the rounds of one wall were trimmed too, with the same fault
        (7.500_1, 7.5, false, 2_712.772_577_769_384),
    ] {
        // the block's top edge as drawn and as a tangent gives it, a rounding apart
        let tops = [10.0, 20.0 - 10.0 * fmath::tan(45.0_f64.to_radians())];
        for (top, proofs) in tops
            .into_iter()
            .flat_map(|top| [(top, Proofs::Sample), (top, Proofs::Prove)])
        {
            let what = format!("{up} and {lean}, upright first {upright_first}, {top} {proofs:?}");
            // x along x, y along z: the normal is -y
            let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
            let side = polygon(&[[0.0, 0.0], [20.0, 0.0], [top, 10.0], [0.0, 10.0]]);
            let block = extrude_in(&f, side, vec![], -20.0, 0.0);
            let (u, l) = (([0.0, 20.0, 0.5], up), ([19.5, 20.0, 0.5], lean));
            let steps = if upright_first { [u, l] } else { [l, u] };
            let body = (steps.iter()).fold(block, |b, &(at, r)| rounded(&b, at, r, proofs));
            for asked in [Proofs::Sample, Proofs::Prove] {
                let (doc, settings) = (Document::default(), Settings::new().with_proofs(asked));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let said = scx_check::check(&body, &mut cx, Scope::Full).unwrap();
                assert!(
                    said.is_clean() && said.class == Class::Solid,
                    "{what}, checked {asked:?}: {said:?}"
                );
            }
            let got = vol(&body);
            assert!((got - volume).abs() < 1e-9 * volume, "{what}: {got}");
        }
    }
}
