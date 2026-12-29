// Written for solidcorex. Apache-2.0.
//! Row `PF11417`: a notch with a hollow back wall, its flat side's top edge blended first and then its
//! back's, deeper. The back's blend ends on the side's blend and, below that, on the side itself. The side's
//! round carried on past its foot is no end for it, and neither is the upright plane the side's round ends on.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;

use crate::sc::b3::{
    block, chamfer_ask, cut, cylinder, edges_at, full_clean, op, p3, round_ask, vol,
};

/// A cube of 20 about the origin with the notch `y < 0`, `z > -2` cut out of it inside the upright cylinder
/// about `(b, -a)` that goes through the z axis.
fn notched([a, b]: [f64; 2]) -> Brep {
    let round = cylinder([b, -a, -2.0], [0.0, 0.0, 1.0], fmath::hypot(a, b), 60.0);
    let front = block([-60.0, -60.0, -3.0], [60.0, 0.0, 60.0]);
    let tool = op(&round, &front, scx_boolean::BooleanOp::Intersect);
    cut(&block([-10.0; 3], [10.0; 3]), &tool)
}

/// `b` with the top edges of the hollow back (`true`) and the flat side blended in the order of `steps`: each
/// a size, and whether it is a round.
fn blended(
    b: &Brep,
    [a, c]: [f64; 2],
    steps: [(bool, f64, bool); 2],
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let mut out = b.clone();
    for (back, size, round) in steps {
        let r = fmath::hypot(a, c);
        let pick = if back {
            p3(c - (r * r - (a - 5.0) * (a - 5.0)).sqrt(), -5.0, 10.0)
        } else {
            p3(5.0, 0.0, 10.0)
        };
        let edges = edges_at(&out, &[pick]);
        let ask: BlendAsk = if round {
            round_ask(edges, size)
        } else {
            chamfer_ask(edges, size)
        };
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        out = blend_with(&out, &[ask], &BlendOptions::default(), &mut cx)?
            .done
            .body;
    }
    Ok(out)
}

/// The side rounded by 1, then the back blended by 2: `taken` in all, by an integral without the kernel. The
/// back first is right. The side first is that body too, or it is refused.
fn is_right_or_refused(round: bool, taken: f64) {
    let at = [8.0, 15.0];
    let b = notched(at);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for back_first in [true, false] {
            let (back, side) = ((true, 2.0, round), (false, 1.0, true));
            let steps = if back_first {
                [back, side]
            } else {
                [side, back]
            };
            let what = format!("{proofs:?}, round {round}, back first {back_first}");
            match blended(&b, at, steps, proofs) {
                Ok(made) => {
                    let took = vol(&b) - vol(&made);
                    assert!((took - taken).abs() < 1e-5, "{what}: {took} for {taken}");
                    full_clean(&made, &what);
                }
                Err(e) => assert!(
                    !back_first && e.kind() == ErrorKind::Unsupported,
                    "{what}: {e:?}"
                ),
            }
        }
    }
}

#[test]
fn a_round_past_the_foot_of_the_round_beside_it_is_not_ended_on_it() {
    is_right_or_refused(true, 11.261_688_627);
}

#[test]
fn a_chamfer_past_the_foot_of_the_round_beside_it_is_not_ended_on_it() {
    is_right_or_refused(false, 23.163_977_488);
}

/// A side rounded by more than the back's blend is deep: the back's blend runs on out through the plane that
/// ends the side's round, over the wall that stands there, and takes 24.324871 with the side's round, by an
/// integral without the kernel. A chamfer of 0.6 beside a round of 3 comes out under that wall. It was cut on
/// the plane itself, carried on back into the block, and left a wedge of it standing: 1.80 taken where the
/// chamfer alone takes 2.23.
#[test]
fn a_blend_less_deep_than_the_round_beside_it_runs_on_over_its_end() {
    let at = [16.0, 12.0];
    let b = notched(at);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let steps = [(false, 3.5, true), (true, 0.5, true)];
        let made = blended(&b, at, steps, proofs).unwrap();
        let took = vol(&b) - vol(&made);
        assert!((took - 24.324_871_296).abs() < 1e-6, "{proofs:?}: {took}");
        full_clean(&made, "run on over the wall");
        let steps = [(false, 3.0, true), (true, 0.6, false)];
        let e = blended(&b, at, steps, proofs).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Unsupported, "{proofs:?}: {e:?}");
    }
}
