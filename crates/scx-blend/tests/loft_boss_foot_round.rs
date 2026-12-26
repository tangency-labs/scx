// Written for solidcorex. Apache-2.0.
//! Row `PF3782`: the round of 1 at the foot of a radius 6 boss on a six-section loft (the
//! pin's `a_cylinder_foot_round_rolls_across_the_reported_six_section_loft`, #17016). Its rail
//! on the loft's top runs off it across two sharp edges, so the crease ring cuts the round by
//! the two faces beside the top. Each crease ends where the rail crosses an edge, nearly
//! tangent to it, so a net off the round by its allowance (5e-6 mm) meets the face 2e-3 mm
//! along the edge from there: Prove built the round and Sample refused it. The net is the exact
//! section at every such crossing.
//!
//! The volume is held to the pin's ([`PIN`]) in both modes, and Sample's to Prove's within
//! [`SAMPLED`]. Neither is a closed form: the loft has none.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, decided};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

/// The issue's body before the round: `issue_17016_six_section_loft_boss.brep` of
/// `scx-import-sc`'s tests (its origin and licence are in the README there), opened by that
/// crate and written by `scx_record::write_text`.
const BODY: &str = include_str!("data/six_section_loft_boss.txt");

/// The pin's volume after the round (mm^3), and how far from it either mode may be.
const PIN: f64 = 80_399.356_988;
const FROM_PIN: f64 = 5e-3;

/// How far Sample's volume may be from Prove's (mm^3), an estimate: the fit's 5e-6 mm over the
/// round's area, at most the rail's length on the boss's side of the ball's centres
/// (2 pi 7 = 44 mm) by a quarter turn of the ball (pi / 2), 69 mm^2.
const SAMPLED: f64 = 5e-6 * 69.0;

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 64.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

#[test]
fn a_boss_s_foot_round_over_two_loft_edges_builds_in_prove_and_sample() {
    let doc = Document::default();
    let stop = Stop::new();
    let before = scx_record::read_text(BODY, &doc, scx_record::Limits::default()).unwrap();
    let edge = edge_at(&before, Point3::new(6.0, 0.0, 33.0));
    let mut volumes = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(Length::from_mm(1.0)),
            section: Section::Circle,
        };
        let done = match blend(&before, &[ask], &mut cx) {
            Ok(d) => d.done.body,
            Err(e) => panic!("{proofs:?}: {e:?}"),
        };
        // the round, and the loft's top cut in two by it
        assert_eq!(
            done.faces().count(),
            before.faces().count() + 2,
            "{proofs:?}"
        );
        let traced = decided(&done).iter().any(|(_, o)| *o == Owed::SampledTrace);
        assert_eq!(traced, proofs == Proofs::Sample, "{proofs:?}");
        let v = vol(&done);
        assert!((v - PIN).abs() <= FROM_PIN, "{proofs:?}: volume {v}");
        volumes.push(v);
        // the check proves whatever the operation sampled. Full leaves a pair beside the
        // round's shallow crease undecided (G-25), so it is held to no finding, Import to clean
        let settings = Settings::new();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let full = scx_check::check(&done, &mut cx, Scope::Full).unwrap();
        assert!(full.list.is_empty(), "{proofs:?}: {full:?}");
        assert_eq!(full.class, Class::Solid, "{proofs:?}");
        let import = scx_check::check(&done, &mut cx, Scope::Import).unwrap();
        assert!(import.is_clean(), "{proofs:?}: {import:?}");
    }
    let [proved, sampled] = volumes.as_slice() else {
        panic!("{volumes:?}");
    };
    assert!((sampled - proved).abs() <= SAMPLED, "{sampled} {proved}");
}
