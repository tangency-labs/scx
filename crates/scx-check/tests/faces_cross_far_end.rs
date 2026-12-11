// Written for solidcorex. Apache-2.0.
//! Row `PF2850`: the crossing search on the tube flare's shell 6 thick (#21215, scx-offset
//! `offset_tube_flare`) as the offset's gate asks it, read from its record so that the test
//! does not depend on the offset. The tube's top (face 14, a plane) and the flare round's
//! offset (face 15, a net) meet tangentially along the line edge 35 into the split corner at
//! vertex 11, and the round's offset meets the flare's top (face 16) there too. Face 15's
//! other edge from the vertex (edge 40) ends 0.44 from it, where the ball's cap is: a ball
//! cut to the cap held that edge whole, its passage was not read, and the ball was open, so
//! the asks met the faces along the joint and the intersector refused them `Unresolved`. The
//! ball now stops short of the edge's end, its hole grows along the edge's dropped run
//! first, and both pairs are decided.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};

fn read(bytes: &[u8]) -> Brep {
    scx_record::decode(bytes, &Document::default(), scx_record::Limits::default()).unwrap()
}

#[test]
fn a_tangent_pair_into_a_corner_whose_other_edge_ends_at_the_cap_is_decided() {
    let b = read(include_bytes!("data/pf2850_tube_flare_six.scxr"));
    let pairs = [(14, 15), (15, 16)].map(|(x, y)| (FaceId::from_raw(x), FaceId::from_raw(y)));
    let (list, undecided) =
        scx_check::faces_cross_pairs(&b, &pairs, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(list.is_empty(), "{list:?}");
    assert!(undecided.is_empty(), "{undecided:?}");
}
