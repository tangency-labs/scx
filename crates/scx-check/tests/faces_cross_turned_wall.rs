// Written for solidcorex. Apache-2.0.
//! Row `PF2652` (SolidCraft's PF2614 case 3, a modelled M3 thread in a side hole that runs
//! into a bore): the body as the Boolean built it before row `PF2691` (a seamless merged
//! cylinder group gets its own seam ruling), read from its record so that the test does not
//! depend on the Boolean. A block 80 x 50 x
//! 22, a bore of radius 6 down through it about `(40, 25)`, and a hole along y at `x = 40,
//! z = 4` through the block and the bore, of M3's minor radius up to the bore and of its
//! crest radius past it; an M3 thread (pitch 0.5) cut from `y = 29` out through the far
//! side, its crest on the far hole's wall, with SolidCraft's frames (and so its seams).
//!
//! The far wall (face 23, the crest pieces merged into it, each charted in its own turn) has a
//! uv box two and a half turns long, and the pcurve of its rim on the block's side is a chart's
//! turn over a closed run, whose enclosure is not finite. The rim strips kept the whole box
//! there, and the pair of the wall and the bore (face 9) was asked over all of it: the field
//! path had no NURBS form of a box past a period and refused it `Unresolved` of size 0,
//! beside the wall's seam vertex on the far mouth. The box is now cut to one period there as
//! on every other face, and the body is Full clean.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_check::Scope;
use scx_num::budget::{Budget, Stop};

fn read(bytes: &[u8]) -> Brep {
    scx_record::decode(bytes, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// The wall and the bore are decided, and so is every other pair: the body is Full clean.
#[test]
fn a_crest_wall_of_several_turns_against_a_bore_is_decided() {
    let b = read(include_bytes!("data/pf2652_thread_through_bore.scxr"));
    let pair = [(FaceId::from_raw(9), FaceId::from_raw(23))];
    let (list, undecided) =
        scx_check::faces_cross_pairs(&b, &pair, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(list.is_empty(), "{list:?}");
    assert!(undecided.is_empty(), "{undecided:?}");
    let found = scx_check::check(
        &b,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
}
