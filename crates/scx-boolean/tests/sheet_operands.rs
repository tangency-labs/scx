// Written for solidcorex. Apache-2.0.
//! A sheet as an operand of the Boolean (PF2252): a sheet's face has no material side, so it
//! is kept by the cell it lies in, as the pin keeps a face by the region of the other body it
//! lies in (`region_keep`, `merge/p4.rs`): a union keeps it out of the other operand, an
//! intersection in it. A block cut by a sheet across it keeps, as an intersection, the
//! square of the sheet inside it; united with a sheet that misses it, the block and the
//! whole sheet beside it.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, Region};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::block;
use scx_testkit::bodies::{Kind, generate};

/// The unit cube `[0, 1]³`.
fn cube(doc: &Document) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    block(&frame, [Length::from_mm(1.0); 3], doc).unwrap().body
}

/// The square `[-1, 2]²` at height `z`: the unit quad sheet scaled by 3 and moved.
fn square(z: f64, doc: &Document) -> Brep {
    let mut draft = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    let map = Affine::translation(Vec3::new(-1.0, -1.0, z))
        * Affine::uniform_scaling(Point3::ORIGIN, 3.0).unwrap();
    draft.transform(&map, doc).unwrap();
    draft.finish(doc).map_err(|u| u.cause).unwrap().0
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Whether every face of `b` has the void on both sides: a sheet's.
fn all_sheet(b: &Brep) -> bool {
    b.faces().all(|f| {
        [scx_brep::FaceSide::Front, scx_brep::FaceSide::Back]
            .into_iter()
            .all(|s| !f.shell(s).region().is_solid())
    })
}

#[test]
fn a_cube_by_a_sheet_across_it_keeps_the_square_inside() {
    let doc = Document::default();
    let (c, s) = (cube(&doc), square(0.5, &doc));
    for (a, b) in [(&c, &s), (&s, &c)] {
        let r = boolean(a, b, BooleanOp::Intersect, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        assert_eq!(r.faces().count(), 1);
        assert!(!r.regions().any(Region::is_solid));
        assert!(all_sheet(&r));
        assert!((area(&r) - 1.0).abs() < 1e-9, "{}", area(&r));
    }
}

#[test]
fn a_cube_and_a_sheet_that_misses_it_unite_side_by_side() {
    let doc = Document::default();
    let (c, s) = (cube(&doc), square(5.0, &doc));
    for (a, b) in [(&c, &s), (&s, &c)] {
        let r = boolean(a, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        assert_eq!(r.faces().count(), 7);
        assert_eq!(r.regions().filter(|g| g.is_solid()).count(), 1);
        // the cube's six unit faces and the sheet's 3 x 3 counted once
        assert!((area(&r) - 15.0).abs() < 1e-9, "{}", area(&r));
    }
}
