// Written for solidcorex. Apache-2.0.
//! Rows `PF2615` and `PF2715`: SolidCraft's weld tab-slot cap round unioned with the round
//! along the slot's side, the operands as SolidCraft's `weld_tab_slot` test makes them
//! (`the_cap_round_a_thin_tab_lies_over_its_clearance`). The cap's corner face is a procedural
//! revolution whose generator meets its axis at a vertex on the side's plane, so its chart is
//! singular there: the corner ball at that vertex stayed open, and the pair (the cap's f4, the
//! side's plane f3) was asked of the intersector beside the apex and refused (`SsiPair`,
//! `Unresolved`). The ball is now proved by opposite half-spaces about the plane of the edge
//! the two faces share (scx-check's `corner` module doc, "A singular foot").
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

#[test]
fn the_cap_round_over_a_thin_tab_unions_with_the_side_round() {
    let a = read(include_str!("data/weld_tab_slot/cap.txt"));
    let b = read(include_str!("data/weld_tab_slot/side.txt"));
    let doc = Document::default();
    let union = boolean(&a, &b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let found = scx_check::check(&union, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{:?}", found.list);
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
}
