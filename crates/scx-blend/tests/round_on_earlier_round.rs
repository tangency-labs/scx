// Written for solidcorex. Apache-2.0.
//! Row PF3142: SolidCraft's second round on its fit-point spline slab
//! (`blend_fit::a_round_ending_on_an_earlier_round_meshes_every_face_at_ultra`, its record at
//! gate 753). The slab stands between two cubic spline walls, 10 high and 60 long; the r 5
//! round on the top edge of one wall (edge 1) is followed by an r 4 round on the top edge of the
//! other (edge 7), both under `Proofs::Defer` with `TurnChoice::MitreFirst`, as SolidCraft asks.
//! The second round's rail on its wall is a pcurve built on the net's stations
//! (`NetFeet::rail`, row PF2940); its traced rail held two knots `7.5e-15` apart at the
//! trace's seed (spine parameter 1.5), and the node standing for both read its derivative
//! after it on that hair-wide span (0.882 against the rail's 0.886). The Hermite then ran
//! `8e-6` off the rail in `u`, `2.4e-4` on the wall, which the Full check found
//! (`PcurveOffEdge` on edge 16, face 2) while the deferred record's stations missed it.
//!
//! Volumes: the rounds run past the walls' ends to the end planes, so the ball there rolls on
//! each wall's continuation past its last knot. scx continues a spline wall by its last
//! polynomial piece. The removed volume integrated in closed sections (the strip between the
//! wall and its offset by the arc's width at each height, cut by the end planes, the wall
//! continued by its last piece) is 474.708 - 0.025 for the first round and 303.805 + 0.008
//! for the second: slab 12000, then 11525.316992 and 11221.519867. Continued along its end
//! tangent, as the pin continues it, the same integral gives 11525.292192 and 11221.486912,
//! and the pin's first round reads 11525.292191.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Outcome, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::units::Length;
use scx_surface::blend::Section;

/// SolidCraft's slab before its first round (its capture, in scx record text).
fn slab() -> Brep {
    let text = include_str!("data/round_on_earlier_round.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// SolidCraft's call: a round of radius `r` on `edge` under `proofs`, turns mitred first.
fn round(body: &Brep, edge: u32, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![EdgeId::from_raw(edge)],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::MitreFirst,
        ..BlendOptions::default()
    };
    blend_with(body, &[ask], &opts, &mut cx).map(|d| d.body().clone())
}

/// `body` passes the Full check with nothing found and nothing undecided.
fn full_clean(body: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    assert!(report.undecided.is_empty(), "{:?}", report.undecided);
}

fn vol(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Both rounds under `Proofs::Defer`, SolidCraft's call: each body is Full-clean (before
/// PF3142 the second failed `PcurveOffEdge` on edge 16, face 2, gap 2.0e-4 to 2.5e-4) and
/// holds the integrated volume (module docs) within the deferred nets' reach (the removed
/// faces' area, about 550, times the 1e-5 tolerance, is 5.5e-3; 7.1e-5 is seen).
#[test]
fn a_round_ending_on_an_earlier_round_is_full_clean() {
    let first = round(&slab(), 1, 5.0, Proofs::Defer).unwrap();
    full_clean(&first);
    assert!(
        (vol(&first) - 11_525.316_992).abs() < 5e-3,
        "{}",
        vol(&first)
    );
    let second = round(&first, 7, 4.0, Proofs::Defer).unwrap();
    let counts = (
        second.faces().len(),
        second.edges().len(),
        second.vertices().len(),
    );
    assert_eq!(counts, (8, 18, 12));
    full_clean(&second);
    assert!(
        (vol(&second) - 11_221.519_867).abs() < 5e-3,
        "{}",
        vol(&second)
    );
}

/// The same rounds under `Proofs::Prove`: Full-clean, and the proved nets hold the
/// integrated volumes to 1e-5.
#[test]
fn a_round_ending_on_an_earlier_round_proved_is_full_clean() {
    let first = round(&slab(), 1, 5.0, Proofs::Prove).unwrap();
    let second = round(&first, 7, 4.0, Proofs::Prove).unwrap();
    full_clean(&second);
    assert!(
        (vol(&first) - 11_525.316_992).abs() < 1e-5,
        "{}",
        vol(&first)
    );
    assert!(
        (vol(&second) - 11_221.519_867).abs() < 1e-5,
        "{}",
        vol(&second)
    );
}
