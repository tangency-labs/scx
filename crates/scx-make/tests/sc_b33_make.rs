// Written for solidcorex. Apache-2.0.
//! SolidCraft tests of PF3018 batch B33 restated over [`scx_make::sweep`], with no app session
//! (`crates/kernel-solidcore/src/issue_12126_tests.rs`, issue #12126: a sweep whose profile
//! reaches past the centre of a bend in its path):
//!
//! - `a_profile_reaching_far_from_where_it_starts_is_swept_whole_round_a_bend`: a 12.5 mm
//!   circle drawn from its point nearest the path, turned a quarter round a 1.5 mm bend. The
//!   two sides of the bend's axis turn into quarters on opposite sides of it, so the volume is a
//!   quarter turn of the circle's first moment about the axis, here integrated by Simpson's rule
//!   across the disc's width (independent of the kernel).
//! - `a_profile_touching_the_centre_of_a_bend_is_swept_whole`: a 4 mm square reaching 2 mm to
//!   the centre of a 2 mm bend after a 20 mm run: a 4 x 4 x 20 bar and a quarter turn of the
//!   square about its own edge's line (Pappus: area 16, centroid 2 from the axis).
//!
//! SolidCraft also counts the unions its sweep took (`UNION_LOAD`: none for a profile that
//! touches the axis); scx has no such counter and the closed-form volume with a clean `Full`
//! check holds the same claim.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::FRAC_PI_2;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

fn doc() -> Document {
    Document::default()
}

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The plane across the path's start: the origin, normal +x, its x axis world y, so its y axis
/// is world z (`across_start` in SolidCraft's test).
fn across_start() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap()
}

/// A square of side `side` about the plane's origin.
fn square(side: f64) -> Region {
    let h = side / 2.0;
    let c = [
        Point2::new(-h, -h),
        Point2::new(h, -h),
        Point2::new(h, h),
        Point2::new(-h, h),
    ];
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

/// A straight run along x of 20, then a quarter turn of `radius` toward +y about +z.
fn line_then_bend(radius: f64) -> Vec<Piece> {
    vec![
        Piece::Line {
            from: p3(0.0, 0.0, 0.0),
            to: p3(20.0, 0.0, 0.0),
        },
        Piece::Arc {
            centre: p3(20.0, radius, 0.0),
            axis: UnitVec3::Z,
            start: p3(20.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        },
    ]
}

fn swept(profile: &Region, pieces: &[Piece]) -> Brep {
    let path = Path::new(pieces, doc().resolution()).unwrap();
    sweep(
        profile,
        &across_start(),
        &path,
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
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

/// A clean solid at import scope.
fn checked(b: &Brep) {
    let d = doc();
    let mut plain = PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

#[track_caller]
fn close(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want,
        "{what}: {got} vs closed form {want}"
    );
}

/// `a_profile_reaching_far_from_where_it_starts_is_swept_whole_round_a_bend`.
#[test]
#[ignore = "PF3238: a lone bend a profile reaches past the axis of is refused TightArc; SolidCraft sweeps it by sides (#12126)"]
fn a_profile_reaching_far_from_where_it_starts_is_swept_whole_round_a_bend() {
    // A disc of radius 12.5 centred 12 out along the plane's x (world y), so it spans -0.5 to
    // 24.5 and its far side is 24.5 out; the bend's axis is 1.5 out. The cut along the axis
    // has to reach the far side, not only where the circle's one segment starts.
    let (cx, r, a) = (12.0, 12.5, 1.5);
    let circle = Region::new(
        vec![Segment::circle(Point2::new(cx, 0.0), r, Sense::Forward)],
        Vec::new(),
        doc().resolution(),
    )
    .unwrap();
    let bend = [Piece::Arc {
        centre: p3(0.0, a, 0.0),
        axis: UnitVec3::Z,
        start: Point3::ORIGIN,
        angle: FRAC_PI_2,
    }];
    let b = swept(&circle, &bend);
    checked(&b);
    // The integral of |x - a| over the disc, by Simpson's rule across its width.
    let n = 20_000_u32;
    let h = 2.0 * r / f64::from(n);
    let moment: f64 = (0..=n)
        .map(|i| {
            let x = cx - r + h * f64::from(i);
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * (x - a).abs() * 2.0 * (r * r - (x - cx) * (x - cx)).max(0.0).sqrt()
        })
        .sum::<f64>()
        * h
        / 3.0;
    close(
        volume(&b),
        FRAC_PI_2 * moment,
        1e-6,
        "circle round a tight bend",
    );
}

/// `a_profile_touching_the_centre_of_a_bend_is_swept_whole`.
#[test]
fn a_profile_touching_the_centre_of_a_bend_is_swept_whole() {
    // The square reaches 2 mm toward a 2 mm bend's centre: it touches the axis, crosses
    // nothing: a 4 x 4 x 20 bar (320) and a quarter turn of the square about the axis at its
    // edge, area 16 and centroid 2 from the axis: 16 * 2 * pi/2 = 16 pi / 1 ... 4 x 4 x 4 x pi/4.
    let b = swept(&square(4.0), &line_then_bend(2.0));
    checked(&b);
    close(
        volume(&b),
        320.0 + FRAC_PI_2 / 2.0 * 4.0 * 4.0 * 4.0,
        1e-9,
        "line then bend as tight as the profile",
    );
}
