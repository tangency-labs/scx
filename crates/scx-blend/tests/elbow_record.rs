// Written for solidcorex. Apache-2.0.
//! Row PF3145: SolidCraft's mitred elbow (its gate-753 capture, `data/mitred_elbow_753.txt`):
//! two tubes of radius 40 mitred on the plane `x + z = 80`, the joint cut where the crease
//! turns over ([`scx_bodyq::crease_turns`], `scx_local::split_edge`, as SolidCraft's adapter
//! cuts it), at `(0, +-40, 80)` (vertices 12 and 13). Its inner (concave) half, edges 14 and
//! 20, meets the outer half's edges 19 and 16 there; tube A's seam ends between 14 and 20.
//! SolidCraft rounds that half r 5 (turn Mitre) and chamfers it 2.5 (turn Auto), as the pin's
//! `a_mitred_elbows_halves_are_blended_and_deleted_as_one_face_each` does on its own elbow:
//! one face, Full-clean, the round's volume the truth's (`mitre_elbow::truth_halves`, the
//! elbow plus the concave half's lens). Before PF3145 both refused `Trim { edge 16, vertex
//! 13 }`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamferCorner, Size, TurnChoice, blend_with};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::blend::{NetFit, Section};

use crate::mitre_elbow::truth_halves;

/// SolidCraft's operand (its capture, in scx record text).
fn body() -> Brep {
    let text = include_str!("data/mitred_elbow_753.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// SolidCraft's call on the inner half (edges 14 and 20) at `size`, `section` and `turn`:
/// one made face, Full-clean; the body.
fn inner_half(size: Size, section: Section, turn: TurnChoice, what: &str) -> Brep {
    let doc = Document::default();
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(14), EdgeId::from_raw(20)],
        size,
        section,
    };
    let opts = BlendOptions {
        setbacks: vec![],
        fit: NetFit::Exact,
        chamfer_corner: ChamferCorner::Mitre,
        turn,
        edge_turns: vec![],
        ..BlendOptions::default()
    };
    let done = blend_with(&body(), &[ask], &opts, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let mut faces: Vec<_> = done.made.iter().map(scx_blend::MadeFace::face).collect();
    faces.sort_unstable();
    faces.dedup();
    assert_eq!(faces.len(), 1, "{what}: made {faces:?}");
    let report =
        scx_check::check(&done.done.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    done.done.body
}

/// The capture's volume, and the concave lens of an r `rho` round on its joint (the same
/// elbow up to a rigid motion; `truth_halves`' leg cancels in the difference).
fn lens(rho: f64) -> f64 {
    truth_halves(40.0, FRAC_PI_2, rho, [false, true])
        - truth_halves(40.0, FRAC_PI_2, rho, [false, false])
}

#[test]
fn the_inner_half_of_solidcrafts_elbow_rounds_as_one_face() {
    let elbow = volume(&body());
    let done = inner_half(
        Size::Radius(Length::from_mm(5.0)),
        Section::Circle,
        TurnChoice::Mitre,
        "r 5 round",
    );
    // 2e-14 of the volume on 12-12 (1.9e-8 mm^3)
    let (v, t) = (volume(&done), elbow + lens(5.0));
    assert!((v - t).abs() < 1e-12 * t, "volume {v} against {t}");
}

#[test]
fn the_inner_half_of_solidcrafts_elbow_chamfers_as_one_face() {
    let elbow = volume(&body());
    let done = inner_half(
        Size::Chamfer(Chamfer::Equal(Length::from_mm(2.5))),
        Section::Chord,
        TurnChoice::Auto,
        "2.5 chamfer",
    );
    // a chamfer of a concave edge fills less than a round reaching as far: the lens of the
    // r 5 round reaches the faces at least as far as the 2.5 chamfer's legs do (12-12: the
    // chamfer adds 166.666666, the round's lens 268.442)
    let v = volume(&done);
    assert!(
        v > elbow && v < elbow + lens(5.0),
        "volume {v}, elbow {elbow}"
    );
}
