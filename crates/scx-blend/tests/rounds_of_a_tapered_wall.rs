// Written for solidcorex. Apache-2.0.
//! Two rounds of a wall's long top edges that trim each other, the wall a little tapered in plan
//! (row `PF13658`, #4329): 50 long, 30 high, 4.5 thick at `y = 0` and `thick` at `y = 50`. The edge
//! at `x = 0` is rounded first, by the smaller radius.
//!
//! Both rounds' cylinders touch the top, their axes a degree or two apart, so they cross in a lobe of
//! a rational quartic more than a hundred millimetres long, from the point where their lines of contact
//! cross. It turns back at the smaller cylinder's underside, on a radius of about `0.009` at `0.5` and `3.5`.
//! The crease of the two rounds is the lobe's first part, up to the wall's end or to the face at
//! `x = 0`, and turns nowhere so tightly; the check read the whole span and faulted it for the far tip.
//!
//! The volumes integrate the depth both rounds take over the wall's plan, without a kernel.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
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

/// The wall of ends `near` (at `y = 0`) and `far` thick.
fn wall(near: f64, far: f64) -> Brep {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plan = polygon(&[[0.0, 0.0], [near, 0.0], [far, 50.0], [0.0, 50.0]]);
    extrude_in(&f, plan, vec![], 0.0, 30.0)
}

/// The issue's seven sizes and one that was clean, the thick end at either end of the wall: clean
/// whichever mode builds and whichever checks, with the volume of the integral.
#[test]
fn two_rounds_that_trim_each_other_along_a_tapered_wall_are_clean() {
    for (first, thick, second, takes) in [
        (0.5, 3.6, 3.5, 131.455_935_195),
        (0.5, 6.0, 4.2, 189.363_672_613),
        (0.5, 6.0, 5.0, 268.210_094_234),
        (1.0, 3.6, 2.7, 78.235_006_726),
        (1.0, 3.6, 3.0, 96.578_483_502),
        (1.0, 6.0, 3.5, 131.502_761_248),
        (1.0, 6.0, 4.2, 189.327_653_099),
        (1.0, 20.0, 4.2, 198.156_235_615),
    ] {
        for ([near, far], proofs) in [[4.5, thick], [thick, 4.5]]
            .into_iter()
            .flat_map(|w| [(w, Proofs::Prove), (w, Proofs::Sample)])
        {
            let what = format!("{first} then {second} on {near} to {far}, {proofs:?}");
            let one = rounded(&wall(near, far), [0.0, 25.0, 30.0], first, proofs);
            let middle = [0.5 * (near + far), 25.0, 30.0];
            let both = rounded(&one, middle, second, proofs);
            for asked in [Proofs::Prove, Proofs::Sample] {
                let (doc, settings) = (Document::default(), Settings::new().with_proofs(asked));
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let said = scx_check::check(&both, &mut cx, Scope::Full).unwrap();
                assert!(
                    said.is_clean() && said.class == Class::Solid,
                    "{what}, checked {asked:?}: {said:?}"
                );
            }
            let took = vol(&one) - vol(&both);
            assert!((took - takes).abs() < 1e-6, "{what}: {took}");
        }
    }
}
