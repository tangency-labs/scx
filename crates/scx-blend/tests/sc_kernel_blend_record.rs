// Written for solidcorex. Apache-2.0.
//! SolidCraft's blend definition record tests (`crates/kernel-solidcore/tests/blend_definition_record.rs`,
//! row PF3018) as scx library tests: the round on a bore's rim (a plane square to a
//! cylinder's axis, the exact circle class) is a torus by its definition; the body written to
//! its record and read back is the same body, number for number, its round still the same
//! torus; and a ray onto the round meets that face where the torus puts it. (SolidCraft's
//! saved design and SMLib rebuild are the app's and the pin's; scx's record is its save. The
//! shell of the reopened body is `crates/scx-offset/tests/sc_blend_record_shell.rs`.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::{Brep, Document, EntityKind, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::sc::{block, cut, cylinder, edges_at, round, sound};

/// SolidCraft's `rounded_bore`: a 30 x 30 x 10 block bored through by a cylinder of radius 5
/// at (15, 15), the bore's top rim rounded R0.3.
fn rounded_bore() -> Brep {
    let blk = block([0.0; 3], [30.0, 30.0, 10.0]);
    let bore = cylinder([15.0, 15.0, 0.0], [0.0, 0.0, 1.0], 5.0, 10.0);
    let drilled = cut(&blk, &bore);
    round(&drilled, &edges_at(&drilled, &[[20.0, 15.0, 10.0]]), 0.3).unwrap()
}

/// The faces of `b` that are tori, with their centre, major and minor radii.
fn tori(b: &Brep) -> Vec<(FaceId, Point3, f64, f64)> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some((f.id(), t.frame().origin(), t.major().mm(), t.minor().mm())),
            _ => None,
        })
        .collect()
}

/// `blend_definition_record.rs::a_rounds_definition_survives_save_reopen_and_rebuild`: the
/// round is the torus about the bore's axis at its rim (major 5.3, minor 0.3, centred at
/// (15, 15, 9.7)); written to its record and read back, the body's record is the same, byte
/// for byte, and its round the same torus.
#[test]
fn a_rounds_definition_survives_save_reopen_and_rebuild() {
    let body = rounded_bore();
    sound("rounded bore", &body);
    let rounds = tori(&body);
    assert!(!rounds.is_empty(), "the round is written by its definition");
    for &(_, o, major, minor) in &rounds {
        assert!((o - Point3::new(15.0, 15.0, 9.7)).length() < 1e-12, "{o:?}");
        assert!(
            (major - 5.3).abs() < 1e-12 && (minor - 0.3).abs() < 1e-12,
            "{major} {minor}"
        );
    }
    let bytes = scx_record::encode(&body).unwrap();
    let reopened =
        scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default()).unwrap();
    assert_eq!(
        scx_record::encode(&reopened).unwrap(),
        bytes,
        "saved and opened, number for number"
    );
    assert_eq!(
        tori(&reopened),
        rounds,
        "reopened, the same faces are the same tori"
    );
    sound("reopened", &reopened);
}

/// `blend_definition_record.rs::a_ray_onto_the_round_meets_its_blend_face_with_its_normal`:
/// halfway round the rim's torus, at 45 degrees between the top and the bore, the ray along
/// the round's inward normal from 10 out meets the torus face first, at depth 10, at the
/// point the torus puts there; the torus's normal there, `(point - tube centre) / 0.3`, is
/// the round's outward one, into the bore and up.
#[test]
fn a_ray_onto_the_round_meets_its_blend_face_with_its_normal() {
    let body = rounded_bore();
    let rounds = tori(&body);
    let h = 0.5f64.sqrt();
    let normal = Vec3::new(-h, 0.0, h);
    let point = Point3::new(15.0 + 5.3 - 0.3 * h, 15.0, 9.7 + 0.3 * h);
    let hits = scx_bodyq::pick(
        &body,
        point + normal * 10.0,
        normal * -1.0,
        EntityKind::Face,
        Length::from_mm(0.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let hit = hits.first().expect("the ray meets the round");
    let scx_brep::Entity::Face(face) = hit.entity else {
        panic!("{hit:?}")
    };
    let (_, o, major, minor) = rounds
        .iter()
        .copied()
        .find(|r| r.0 == face)
        .unwrap_or_else(|| panic!("face {face:?} is not one of the rounds {rounds:?}"));
    assert!((hit.at - point).length() < 1e-9, "{hit:?}");
    assert!((hit.depth - 10.0).abs() < 1e-9, "{hit:?}");
    let tube = o + Vec3::new(major, 0.0, 0.0);
    let n = (hit.at - tube) * (1.0 / minor);
    assert!((n - normal).length() < 1e-9, "{n:?}");
}
