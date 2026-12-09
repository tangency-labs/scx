// Written for solidcorex. Apache-2.0.
//! The pin's `a_cylinder_foot_round_rolls_across_the_reported_six_section_loft` (#17016,
//! `solidcore-ops/tests/blend.rs`): the concave R1 round at the foot of a cylinder boss on
//! the top of a six-section loft, whose rail on the loft's top leaves it across two sharp
//! concave edges onto the faces rising beside it. The pin builds it (one made face, 16
//! faces to 18, volume 80392.326984 to 80399.356988); scx writes the run's closed net into
//! the faces it crosses ([`scx_blend`]'s crease ring). The check is the import scope's: the
//! full scope's crossing pairs beside the round's smooth joints and its 0.12 degree creases
//! are undecided (G-25, PF1483/PF1487) and take minutes.

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

const ISSUE_17016: &[u8] =
    include_bytes!("../../../scx-import-sc/tests/data/issue_17016_six_section_loft_boss.brep");

/// The pin's volume after the round (its probe, at pin 303f928276).
const PIN_VOLUME: f64 = 80_399.356_988;

fn body(doc: &Document) -> Brep {
    let saved =
        scx_import_sc::record::read(ISSUE_17016, &scx_import_sc::Limits::default()).unwrap();
    let built =
        scx_import_sc::build::build(&saved.solid, doc, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
    built.draft.finish(doc).unwrap().0
}

/// The edge whose curve passes nearest `at` (the pin's `nearest_edge`).
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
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

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_cylinder_foot_round_rolls_across_the_reported_six_section_loft() {
    let doc = Document::default();
    let before = body(&doc);
    assert_eq!(before.faces().count(), 16);
    let edge = edge_at(&before, [6.0, 0.0, 33.0]);
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(1.0)),
        section: Section::Circle,
    };
    let done = blend(&before, &[ask], &mut cx).unwrap();
    assert!(!done.made.is_empty());
    let after = done.done.body;
    // the pin's 18 faces; one edge and one vertex more than its 47 and 31: rail 1 is cut
    // where it crosses the cylinder's seam as well as at the rib, as scx's insert cuts a
    // closed rail (the section at the edge's vertex ends 0.035 off the seam)
    assert_eq!(
        [
            after.faces().count(),
            after.edges().count(),
            after.vertices().count()
        ],
        [18, 48, 32]
    );
    let v = volume(&after);
    assert!(v > volume(&before));
    assert!(
        (v - PIN_VOLUME).abs() <= 1e-6 * PIN_VOLUME,
        "volume {v}, the pin's {PIN_VOLUME}"
    );
    // the crease's end on face 8 lies past the loft's top, where the top's continuation and
    // face 8 nearly coincide: rail 0 is cut at its crossing of the top's boundary and the
    // vertex there covers the certified gap to the crease's end (row PF2397), 3.93e-5 mm
    let widest = after
        .vertices()
        .filter_map(|v| v.accuracy())
        .map(|r| r.acc.length().mm())
        .fold(0.0, f64::max);
    assert!(widest < 4.0e-5, "widest vertex accuracy {widest}");
    let findings = scx_check::check(&after, &mut cx, scx_check::Scope::Import).unwrap();
    assert!(findings.list.is_empty(), "{findings:?}");
    assert_eq!(findings.class, scx_check::Class::Solid);
    let bytes = scx_record::encode(&after).unwrap();
    let back = scx_record::decode(&bytes, &doc, scx_record::Limits::default()).unwrap();
    assert_eq!(back.faces().count(), after.faces().count());
    assert_eq!(scx_record::encode(&back).unwrap(), bytes);
}
