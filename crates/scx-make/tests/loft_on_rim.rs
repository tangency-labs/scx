// Written for solidcorex. Apache-2.0.
//! PF2714: a loft standing on a cylinder's end. Its first section is the cylinder's top rim
//! (radius 10 at z = 10), so the loft's wall leaves the rim upward: square to the end
//! (tangent to the cylinder's wall, `LoftEnd::Square`) or free. The cylinder lies below
//! z = 10 and the wall above it, so the two meet only along the rim, and their union is the
//! two solids joined across the shared disc: its volume is the sum of theirs. The Boolean
//! used to trace the cylinder against the wall and refuse the tangent run along the rim
//! (`Uncertified` at the rim's vertex); the pair is now proved to meet only along the rim
//! (`tangent_along::stands_clear`).
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::cylinder;
use scx_make::loft::{Loft, LoftEnd, LoftRules, Section, loft};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap());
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

/// The cylinder r 10, z 0..10 united with the loft from its top rim to the circle r 3 at
/// z = 30, the loft's first end as `start`.
fn joined(start: LoftEnd) -> (Brep, f64, usize) {
    let doc = Document::default();
    let stock = cylinder(
        &level(0.0),
        Length::from_mm(10.0),
        Length::from_mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let sections = [
        Section::new(level(10.0), circle(10.0)),
        Section::new(level(30.0), circle(3.0)),
    ];
    let neck = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()).with_ends(start, LoftEnd::Free),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let want = volume(&stock) + volume(&neck);
    // The shared disc goes: the cylinder's top and the loft's bottom.
    let faces = stock.faces().len() + neck.faces().len() - 2;
    let got = boolean(
        &stock,
        &neck,
        BooleanOp::Union,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{start:?}: {e}"))
    .body;
    (got, want, faces)
}

#[test]
fn a_loft_standing_on_a_cylinders_rim_joins_it() {
    for start in [
        LoftEnd::Square {
            weight: 1.0,
            order: 3,
        },
        LoftEnd::Square {
            weight: 1.0,
            order: 1,
        },
        LoftEnd::Free,
    ] {
        let (got, want, faces) = joined(start);
        let v = volume(&got);
        assert!(
            (v - want).abs() <= 1e-7 * want,
            "{start:?}: volume {v} vs {want}"
        );
        assert!(want > 1000.0 * PI, "{start:?}: the loft adds volume");
        assert_eq!(got.faces().len(), faces, "{start:?}");
        let found = scx_check::check(
            &got,
            &mut PlainCx::new().cx(&Document::default()),
            scx_check::Scope::Full,
        )
        .unwrap();
        assert!(
            found.is_clean(),
            "{start:?}: {:?} {:?}",
            found.list,
            found.undecided
        );
    }
}
