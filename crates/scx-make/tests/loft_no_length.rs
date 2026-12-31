// Written for solidcorex. Apache-2.0.
// After solidcore at commit 303f928276: `solidcore-sweep/src/sweep/loft_sections.rs`,
// `a_segment_of_no_length_is_left_out`.
// Changes: ported to scx's `loft`; the volume and the walls' sources are asserted where the pin
// asserted its matched loops.
//! A loft section holding a line of no length (a corner drawn twice, PF1368): the loft leaves
//! it out of the match, as the pin does, and the wall before it runs over it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
    Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
}

fn poly(at: &[(f64, f64)]) -> Vec<Segment> {
    (0..at.len())
        .map(|i| line(at[i], at[(i + 1) % at.len()]))
        .collect()
}

fn at(z: f64, segments: Vec<Segment>) -> Section {
    Section::new(
        Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap(),
        segments,
    )
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The rectangle with its corner (40, 0) drawn twice lofts as the plain rectangle: four walls,
/// the 40 x 20 x 10 block, and the wall before the doubled corner names both segments, in
/// either section.
#[test]
fn a_segment_of_no_length_is_left_out() {
    let rect = [(0.0, 0.0), (40.0, 0.0), (40.0, 20.0), (0.0, 20.0)];
    let mut twice = poly(&rect);
    twice.insert(1, line((40.0, 0.0), (40.0, 0.0)));
    let plain = poly(&rect);
    let doc = Document::default();
    for (k, secs) in [
        (0, [at(0.0, twice.clone()), at(10.0, plain.clone())]),
        (1, [at(0.0, plain.clone()), at(10.0, twice.clone())]),
    ] {
        let m = loft(
            &secs,
            &Loft::new(LoftRules::as_saved()),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        assert!(violations(&m.body.edit(), Tolerance::default()).is_empty());
        assert_eq!(m.faces.walls.len(), 4, "{k}");
        assert!(
            (volume(&m.body) - 8000.0).abs() < 1e-8,
            "{k}: {}",
            volume(&m.body)
        );
        let with = &m.faces.sources[k];
        assert!(with.iter().any(|w| w == &[0, 1]), "{k}: {with:?}");
        assert_eq!(m.faces.sources[1 - k].iter().flatten().count(), 4, "{k}");
    }
}

/// A section of nothing but lines of no length still has no area: refused, not left empty.
#[test]
fn a_section_of_points_only_is_refused() {
    let doc = Document::default();
    let dots = vec![line((1.0, 1.0), (1.0, 1.0)), line((1.0, 1.0), (1.0, 1.0))];
    let square = poly(&[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]);
    let made = loft(
        &[at(0.0, dots), at(5.0, square)],
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&doc),
    );
    assert!(made.is_err());
}
