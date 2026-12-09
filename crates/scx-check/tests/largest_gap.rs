// Written for solidcorex. Apache-2.0.
//! `largest_gap` (PF2093, the pin's `record_check::largest_gap`, #27520): a block's curves lie
//! on its vertices and its pcurves on its curves to rounding; a body whose trims are moved off
//! their edges by a known offset, each with the bound it keeps, is measured at about that
//! offset, within its recorded accuracy, at a use.

#![allow(clippy::unwrap_used)]

use scx_brep::{Brep, Document, Draft};
use scx_check::{GapAt, largest_gap};
use scx_num::cert::{Basis, Owed};
use scx_testkit::bodies::{Kind, generate, loose};

fn finish(d: Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

#[test]
fn a_blocks_largest_gap_is_rounding() {
    let b = finish(generate(Kind::Block, 1, 1).unwrap().draft);
    let g = largest_gap(&b).unwrap();
    assert!(g.gap < 1e-9, "{g:?}");
    // the samples are the pin's fixed set: the figure is sampled, never a bound
    assert_eq!(
        g.basis,
        Basis::Sampled {
            owed: Owed::GapSamples
        }
    );
}

#[test]
fn trims_moved_off_their_edges_are_measured_within_their_bounds() {
    for k in [Kind::Block, Kind::Cylinder] {
        for offset in [1e-7, 1e-5] {
            let b = finish(loose(k, 3, 2, offset).unwrap());
            let g = largest_gap(&b).unwrap();
            // moved by the offset into the face and half of it along: in uv; on these kinds'
            // faces uv runs at unit speed or the radius's, so the gap is of the offset's order
            assert!(
                g.gap > 0.5 * offset && g.gap < 1e3 * offset,
                "{} {offset}: {g:?}",
                k.name()
            );
            assert!(matches!(g.at, GapAt::Use { .. }), "{g:?}");
            let acc = g.accuracy.unwrap().mm();
            assert!(g.gap <= acc, "{} {offset}: {g:?}", k.name());
        }
    }
}
