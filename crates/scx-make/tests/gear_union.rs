// Written for solidcorex. Apache-2.0.
//! PF2712: a double helical gear as the union of a twisted sweep of an involute gear's
//! outline and its mirror across their shared end cap. Each cap edge leaves its vertex on the
//! other half's wall at the wall's corner; stage 2's span there is the band about the vertex,
//! which the Boolean once read as a piece lying on the wall (a `LooseSpan` for one hand of
//! helix, an `UndecidedSpan` for the other).
#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, cylinder, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_teeth::InvoluteRack;
use scx_teeth::section::outline_loop;

/// The gear's length per half, mm; the halves meet at its end cap `z = LEN`.
const LEN: f64 = 5.0;

/// One half: the outline of a module 2 involute spur gear of `teeth`, swept `LEN` up `z` with
/// the twist of a helix angle of `helix_deg` at the pitch circle.
fn half(teeth: u32, helix_deg: f64) -> Brep {
    let doc = Document::default();
    let cut = InvoluteRack::spur(2.0, teeth)
        .cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let ring = outline_loop(
        &cut.outline().unwrap(),
        0.0,
        1e-3,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let region = Region::new(ring.segments, vec![], doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, LEN),
        }],
        doc.resolution(),
    )
    .unwrap();
    // The pitch radius is `teeth` (module 2): the twist is `LEN tan(helix) / r`.
    let shape = Shape {
        twist: LEN * helix_deg.to_radians().tan() / f64::from(teeth),
        ..Shape::PLAIN
    };
    sweep(
        &region,
        &plane,
        &path,
        &PathFrame::Shaped(shape),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// `a` mirrored across the end cap `z = LEN`.
fn mirrored(a: &Brep) -> Brep {
    let doc = Document::default();
    let m = Affine::reflection(Point3::new(0.0, 0.0, LEN), Vec3::Z).unwrap();
    let mut d = a.edit();
    d.transform(&m, &doc).unwrap();
    d.finish(&doc).unwrap().0
}

fn volume(body: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-8).unwrap());
    mass(
        body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
    .abs()
}

/// The union of `a` and its mirror: one solid the full check finds nothing in, twice `a`'s
/// volume.
#[track_caller]
fn doubles(a: &Brep) {
    let doc = Document::default();
    let b = mirrored(a);
    let made = boolean(a, &b, BooleanOp::Union, &mut PlainCx::new().cx(&doc)).unwrap();
    // The check leaves pairs of a twisted sweep's walls undecided at its precision, as it
    // does on one half alone: those are allowed here, findings are not.
    let check = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(
        check.list.is_empty() && check.class == Class::Solid,
        "{:?}",
        check.list
    );
    let (got, want) = (volume(&made.body), 2.0 * volume(a));
    assert!(
        (got - want).abs() <= 1e-6 * want,
        "volume {got}, twice a half {want}"
    );
}

#[test]
fn a_double_helical_gear_unions_its_mirrored_halves() {
    doubles(&half(6, 20.0));
}

#[test]
fn a_double_helical_gear_of_the_other_hand_unions_its_mirrored_halves() {
    doubles(&half(8, -15.0));
}

/// The halves with an off-centre bore cut through each before the union, as a part built
/// from the sketch cuts it.
#[test]
fn a_double_helical_gear_with_an_off_centre_bore_unions_its_mirrored_halves() {
    let doc = Document::default();
    let gear = half(8, -15.0);
    let at = Frame::new(Point3::new(2.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let bore = cylinder(
        &at,
        Length::from_mm(2.5),
        Length::from_mm(LEN + 2.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let a = boolean(
        &gear,
        &bore,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    doubles(&a);
}
