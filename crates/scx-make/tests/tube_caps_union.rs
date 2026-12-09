// Written for solidcorex. Apache-2.0.
//! A square tube capped at both ends by a union of the three sheets (the pin's
//! `a_tube_closed_by_a_union_of_caps_stitches_to_a_solid`, `solidcore-ops/tests/stitch.rs`):
//! the union of the uncapped extrusion and the two cap sheets arrives closed but with no
//! material; stitched, the space it encloses is the solid, as for the unit cube.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

/// The frame of the plane `z`.
fn at(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The unit square's four sides, counter-clockwise from the origin.
fn sides() -> Vec<Segment> {
    let p = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)].map(|(x, y)| Point2::new(x, y));
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn tube(doc: &Document) -> Brep {
    let c = Polycurve::new(sides(), doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    scx_make::extrude_sheet(&c, &at(0.0), span, &mut PlainCx::new().cx(doc))
        .unwrap()
        .body
}

fn cap(z: f64, doc: &Document) -> Brep {
    let r = Region::new(sides(), vec![], doc.resolution()).unwrap();
    scx_make::sheet(&[r], &at(z), &mut PlainCx::new().cx(doc))
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The tube, its bottom cap and its top cap united in `order` (each an index into those
/// three), and that union stitched.
fn united(order: [usize; 3]) -> (Brep, Brep) {
    let doc = Document::default();
    let parts = [tube(&doc), cap(0.0, &doc), cap(1.0, &doc)];
    let [first, rest @ ..] = order.map(|i| &parts[i]);
    let merged = boolean_all(first, &rest, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let sewn = scx_stitch::sew_within(
        &merged,
        Length::from_mm(1e-6),
        scx_stitch::Want::Closed,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    assert!(sewn.open.is_empty());
    (merged, sewn.done.body)
}

/// The union keeps every sheet face, joined along the rims the caps share with the tube: one
/// closed shell with no material (the pin's union gives 6 faces, area 6, volume 0). Stitched,
/// the space it encloses is the solid, the unit cube, Full-clean.
#[test]
fn a_tube_closed_by_a_union_of_caps_stitches_to_a_solid() {
    let doc = Document::default();
    let (merged, s) = united([0, 1, 2]);
    assert!(!merged.regions().any(scx_brep::Region::is_solid));
    assert_eq!(counts(&merged), [6, 12, 8]);
    assert!(scx_stitch::open_edges(&merged).is_empty());
    assert_eq!(counts(&s), [6, 12, 8]);
    let v = volume(&s);
    assert!(v > 0.0 && (v - 1.0).abs() < 1e-9, "{v}");
    let found = scx_check::check(&s, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    assert_eq!(found.class, Class::Solid);
}

/// The same three sheets in any order unite to the same closed shell and stitch to the cube.
#[test]
fn the_caps_and_tube_in_any_order_close_the_same_cube() {
    for order in [[1, 2, 0], [2, 0, 1], [1, 0, 2]] {
        let (merged, s) = united(order);
        assert!(
            !merged.regions().any(scx_brep::Region::is_solid),
            "{order:?}"
        );
        assert_eq!(counts(&merged), [6, 12, 8], "{order:?}");
        assert_eq!(counts(&s), [6, 12, 8], "{order:?}");
        let v = volume(&s);
        assert!((v - 1.0).abs() < 1e-9, "{order:?}: {v}");
    }
}
