// Written for solidcorex. Apache-2.0.
//! Issue 3458: the walls of a weld bead with rounded ends, read from its record. The bead's
//! path is the spline through (0, 0, 0), (10, 4, 0), (20, 0, 3) and (30, 4, 0), its section a
//! right triangle of legs 1.5 that shrinks to 3 % of its size at both ends, where a flat
//! triangle of legs 0.045 closes it. Its three walls are straight across and cubic along.
//!
//! With proofs on, two pairs of walls stay undecided, both beside the first vertex of the edge
//! they share: 2.8e-6 mm from it, where the walls are 0.045 wide. This holds today's answer.
//! A change that decides them empties the list here.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Findings, Scope, Undecided, check};
use scx_num::budget::Stop;
use scx_num::vector3d::Point3;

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
fn two_walls_beside_a_beads_rounded_tip_are_undecided_with_proofs_on() {
    let b = read();
    assert_eq!(b.faces().count(), 5);
    let found = full(&b, Proofs::Prove);
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
    // the leg's tip is 0.045 along each leg: up for the first pair, across for the second
    let tips = [
        ((0, 2), Point3::new(0.0, 0.0, 0.045)),
        ((1, 2), Point3::new(-0.016_713_5, 0.041_784_1, 0.0)),
    ];
    assert_eq!(found.undecided.len(), tips.len(), "{:?}", found.undecided);
    for (one, ((x, y), tip)) in found.undecided.iter().zip(tips) {
        let Undecided::SsiRefused { a, b, cause } = one else {
            panic!("{one:?}")
        };
        assert_eq!([*a, *b], [x, y].map(FaceId::from_raw));
        let scx_ssi::SsiError::Unresolved { at, size } = cause else {
            panic!("{cause:?}")
        };
        assert!(at.distance(tip) < 5e-6, "{at:?}");
        assert!(size.mm() < 1e-5, "{size:?}");
    }
}

#[test]
fn the_same_bead_is_clean_without_proofs() {
    let found = full(&read(), Proofs::Sample);
    assert_eq!(found.class, Class::Solid);
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
}
