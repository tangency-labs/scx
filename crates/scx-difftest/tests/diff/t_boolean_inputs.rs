// Written for solidcorex. Apache-2.0.
//! The pin's Boolean tests whose operands are SMLib `.smb` bodies, replayed on the bodies
//! converted once with the pin (`tests/data/boolean-inputs`, `scx-pin-record`'s
//! `smb_to_record --boolean`): the near-tangent pairs of solidcraft#18166 that the pin's
//! `topology_intersector::curved_strip` and `duplicate_edge_run` exist for.
//!
//! - `issue_18166_g2_round_cut_by_carried_body.rs`: a G2 round less the body it was carried
//!   on. The carried body's cylinder is in G2 contact with the round's blend, so the two are
//!   within the tolerance over a band along the round's tangent edge (the pin's marching
//!   returned that edge twice, WR-647). The carried body lies inside the rounded one: the cut
//!   takes exactly its volume.
//! - `wr_614_coincident_strip_crossing.rs` `curved_strip_join_union_is_one_valid_solid`: a
//!   body with a cone face and a kept piece whose rolling-ball blend leaves that cone
//!   tangentially along an edge (the pin's curve inside the tolerance band, dropped by its
//!   strip certificate). The two touch along coincident faces and do not overlap: the union's
//!   volume is the sum of theirs.
//!
//! And one pair of the pin's own case corpus that the pin has since dropped with its fix:
//! - `arch_web`, the bodies of `booleans/37154-web-trimmed-at-an-arch-joins-the-arch`: solidcore
//!   joined them at 0b976da3bc and refuses again since e5dbdcde30 (its #40533).

use std::io::Read as _;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};

/// The body of `tests/data/boolean-inputs/<name>.json.gz` (the pin's record of its `.smb`),
/// opened by scx.
fn converted(name: &str) -> Brep {
    recorded(name, "b0")
}

/// The body `key` of `tests/data/boolean-inputs/<name>.json.gz`, opened by scx.
fn recorded(name: &str, key: &str) -> Brep {
    let path = format!(
        "{}/tests/data/boolean-inputs/{name}.json.gz",
        env!("CARGO_MANIFEST_DIR")
    );
    let gz = std::fs::File::open(&path).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let j: serde_json::Value = serde_json::from_str(&text).unwrap();
    let tree = super::pin_record::tree(&j[key]).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree).unwrap();
    let doc = Document::default();
    let built =
        scx_import_sc::build::build(&r, &doc, &mut Budget::unlimited(), &Stop::new()).unwrap();
    built.draft.finish(&doc).unwrap().0
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .map(|d| d.body)
        .unwrap()
}

/// One solid that keeps its contract.
fn solid(b: &Brep) {
    let doc = Document::default();
    let class = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused).unwrap();
}

/// The pin's `g2_round_minus_its_carried_body_cuts`: one solid of the rounded body's volume
/// less the carried body's (the pin's bar, 1e-8 of the rounded body's volume).
#[test]
fn a_g2_round_less_the_body_it_was_carried_on_cuts_exactly_that_body() {
    let rounded = converted("g2_round_rounded");
    let carried = converted("g2_round_carried");
    let cut = run(&rounded, &carried, BooleanOp::Subtract);
    solid(&cut);
    let (v_rounded, v_carried) = (vol(&rounded), vol(&carried));
    let want = v_rounded - v_carried;
    let v = vol(&cut);
    assert!(
        (v - want).abs() <= 1e-8 * v_rounded,
        "cut {v} vs {want} (rounded {v_rounded}, carried {v_carried})"
    );
}

/// The pin's `curved_strip_join_union_is_one_valid_solid`: one solid whose volume is the
/// operands' sum (the pin's bar, 0.12 of about 47685, 2.5e-6 of it).
#[test]
fn a_blend_leaving_a_cone_tangentially_joins_its_body_as_one_solid() {
    let body = converted("curved_strip_join_body");
    let kept = converted("curved_strip_join_kept");
    let joined = run(&body, &kept, BooleanOp::Union);
    solid(&joined);
    let (v_body, v_kept) = (vol(&body), vol(&kept));
    let want = v_body + v_kept;
    let v = vol(&joined);
    assert!(
        (v - want).abs() <= 2.5e-6 * want,
        "union {v} vs {want} (body {v_body}, kept {v_kept})"
    );
}

/// A web trimmed at an arched sheet and thickened, joined to the sheet thickened away from it.
/// The web crosses the crest at a slant, so its foot meets the arch along two curves that nearly
/// cross there. The volume is the case's own, pad and web less their overlap, integrated from the
/// definitions; its bar, 1e-6 of it, is what the thickened faces are fitted within.
#[test]
fn a_web_trimmed_at_an_arch_joins_the_arch() {
    let joined = run(
        &recorded("arch_web", "b10"),
        &recorded("arch_web", "b15"),
        BooleanOp::Union,
    );
    solid(&joined);
    let (v, want) = (vol(&joined), 52_497.902_925);
    assert!((v - want).abs() <= 1e-6 * want, "union {v} vs {want}");
}
