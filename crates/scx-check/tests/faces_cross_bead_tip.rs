// Written for solidcorex. Apache-2.0.
//! Issue 3458: the walls of a weld bead with rounded ends, read from its record. The bead's
//! path is the spline through (0, 0, 0), (10, 4, 0), (20, 0, 3) and (30, 4, 0), its section a
//! right triangle of legs 1.5 that shrinks to 3 % of its size at both ends, where a flat
//! triangle of legs 0.045 closes it. Its three walls are straight across and cubic along.
//!
//! Two pairs of walls meet beside the first vertex of the edge they share, 2.8e-6 mm from it,
//! where the walls are 0.045 wide. On 0.7.0 the check left both undecided with proofs on.
//! Since 0.8.0 (PF12738) the edge's pieces are halved until they are proved.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Findings, Scope, check};
use scx_num::budget::Stop;

fn read() -> Brep {
    let bytes = include_bytes!("data/bead_rounded_tip_3458.scxr");
    scx_record::decode(bytes, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn full(b: &Brep, proofs: Proofs) -> Findings {
    let (doc, stop) = (Document::default(), Stop::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(b, &mut cx, Scope::Full).unwrap()
}

#[test]
fn the_walls_beside_a_beads_rounded_tip_are_decided_with_proofs_on_and_off() {
    let b = read();
    assert_eq!(b.faces().count(), 5);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let found = full(&b, proofs);
        assert_eq!(found.class, Class::Solid, "{proofs:?}");
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{proofs:?}: {found:?}"
        );
    }
}
