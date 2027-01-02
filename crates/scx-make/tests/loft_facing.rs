// Written for solidcorex. Apache-2.0.
//! The side a section's plane faces does not change the loft (research 81 §44, TP-geom-d).
//! The pin's `faces_back` decides, for each section after the first, whether its normal must
//! be turned to face along the loft: the normals of the section before and of this one must be
//! on the same side of the step between their middles. At a quarter turn the two normals are
//! square to each other whichever way the sections were drawn, so only the step tells. The
//! truth is the observable one: the two ways a section's plane can be given (a normal and its
//! opposite) are the same plane, so they make the same solid, whatever the angle between the
//! planes.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_brep::op::PlainCx;
use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftEnd, LoftRules, Section, loft};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_testkit::bodies::check::{Tolerance, violations};

/// The square of half-side `h` about the frame's origin, counter-clockwise.
fn square(h: f64) -> Vec<Segment> {
    let p = [
        Point2::new(-h, -h),
        Point2::new(h, -h),
        Point2::new(h, h),
        Point2::new(-h, h),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn solid(first: &Frame, second: &Frame) -> Mass {
    let m = loft(
        &[
            Section::new(*first, square(2.0)),
            Section::new(*second, square(1.5)),
        ],
        &Loft::new(LoftRules::as_saved()).with_ends(LoftEnd::Free, LoftEnd::Free),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let bad = violations(&m.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    measure(&m.body)
}

/// Loft sections on the plane `z = 0` and on a plane whose normal is `n` through `centre`,
/// given facing either way: the same volume and centroid. The planes meet at 0, 45, 90 and 135
/// degrees; the step to the second middle is along both normals' positive sides in each case.
#[test]
fn a_section_given_either_way_round_makes_the_same_loft() {
    let first = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    for (normal, hint, centre) in [
        // parallel
        (Vec3::Z, Vec3::X, Point3::new(1.0, 0.0, 10.0)),
        // a quarter turn: a plane x = 10, the middle ahead along z and along x
        (Vec3::X, Vec3::Y, Point3::new(10.0, 0.0, 10.0)),
        // the same plane approached from the other side of the first
        (Vec3::X, Vec3::Y, Point3::new(10.0, 0.0, -10.0)),
        // 45 degrees
        (
            Vec3::new(1.0, 0.0, 1.0),
            Vec3::Y,
            Point3::new(8.0, 0.0, 9.0),
        ),
        // 135 degrees
        (
            Vec3::new(1.0, 0.0, -1.0),
            Vec3::Y,
            Point3::new(8.0, 0.0, 9.0),
        ),
    ] {
        let along = Frame::new(centre, normal, hint).unwrap();
        let back = Frame::new(centre, -normal, hint).unwrap();
        let (a, b) = (solid(&first, &along), solid(&first, &back));
        assert!(a.volume > 0.0, "{normal:?} {centre:?}: {}", a.volume);
        assert!(
            (a.volume - b.volume).abs() <= 1e-8 * a.volume,
            "{normal:?} {centre:?}: {} vs {}",
            a.volume,
            b.volume
        );
        let (ca, cb) = (a.about + a.first / a.volume, b.about + b.first / b.volume);
        assert!(
            (ca - cb).length() <= 1e-7,
            "{normal:?} {centre:?}: {ca:?} {cb:?}"
        );
    }
}
