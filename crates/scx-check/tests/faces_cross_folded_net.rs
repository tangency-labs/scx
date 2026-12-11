// Written for solidcorex. Apache-2.0.
//! Row `PF2850`: the crossing search on the shell under a G2 corner 1.25 thick (#20961,
//! scx-offset `shell_under_g2_corner`) as the offset's gate asks it, read from its record so
//! that the test does not depend on the offset. Face 15 is the corner fill's offset, a dense
//! net whose parametrization is very uneven near its corners, and past its trim, outside
//! the face, the net folds over (its normal turns over 0.3 from vertex 8). The corner
//! balls with the walls at vertices 8 and 19 were open: the plane's coordinates were not
//! proved a chart over the ball's uv box, whose enclosed Jacobian held a singular matrix, and
//! the intersector refused the pairs `Unresolved`. The chart is now proved in pieces over a
//! convex polygon holding the face's parameters in the ball, short of the fold, and both
//! pairs are decided.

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
fn a_net_folded_past_its_trim_is_charted_over_its_own_parameters_at_a_corner() {
    let b = read(include_bytes!("data/pf2850_g2_corner_offset.scxr"));
    let pairs = [(6, 15), (4, 15)].map(|(x, y)| (FaceId::from_raw(x), FaceId::from_raw(y)));
    let (list, undecided) =
        scx_check::faces_cross_pairs(&b, &pairs, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(list.is_empty(), "{list:?}");
    assert!(undecided.is_empty(), "{undecided:?}");
}

/// Row `PF2850`: the fill's offset against the shell's top along edge 25, a G2 joint. The
/// top's pcurve leaves its box's side (0.5 off it by the edge's end), so its side band's
/// pieces hold that offset as slack past the allowance at every count, while the fill's
/// pcurve has a tube: the band was never proved and the pair, asked whole along the joint,
/// was refused. The slanted side now gets a tube beside a tube as beside a side band.
#[test]
fn a_slanted_side_beside_a_tube_gets_a_tube_along_a_g2_joint() {
    let b = read(include_bytes!("data/pf2850_g2_corner_offset.scxr"));
    let pairs = [(FaceId::from_raw(1), FaceId::from_raw(15))];
    let (list, undecided) =
        scx_check::faces_cross_pairs(&b, &pairs, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(list.is_empty(), "{list:?}");
    assert!(undecided.is_empty(), "{undecided:?}");
}
