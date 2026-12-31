// Written for solidcorex. Apache-2.0.
//! `Loft::with_corners`: a loft whose sections turn a corner is the skin through the sections
//! up to the corner and the skin from it, each exact where its sections are, the walls cut into
//! faces there; judged against the sheared prism the sections are slices of. Refusals of corners
//! that leave a piece too few sections, beside a square end, or on a loft that is not plain.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::MakeError;
use scx_make::loft::{Loft, LoftEnd, LoftError, LoftFaces, LoftRefusal, LoftRules, Section, loft};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

/// The section's centre along x at height `z`: still up to 3, then one along x per one up.
fn centre(z: f64) -> f64 {
    (z - 3.0).max(0.0)
}

/// The unit squares at heights 0 to 6 about `(centre(z), 0)`: slices of a prism standing
/// straight up to 3, then leaning 45 degrees along x, a corner in its walls at 3.
fn slices() -> Vec<Section> {
    (0..=6)
        .map(|k| {
            let z = f64::from(k);
            let frame = Frame::new(
                Point3::new(centre(z), 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let p = [
                Point2::new(-0.5, -0.5),
                Point2::new(0.5, -0.5),
                Point2::new(0.5, 0.5),
                Point2::new(-0.5, 0.5),
            ];
            Section::new(
                frame,
                (0..4)
                    .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
                    .collect(),
            )
        })
        .collect()
}

fn made(how: &Loft) -> scx_make::Made<LoftFaces> {
    loft(&slices(), how, &mut PlainCx::new().cx(&Document::default())).unwrap()
}

fn refused(sections: &[Section], how: &Loft) -> LoftError {
    match loft(sections, how, &mut PlainCx::new().cx(&Document::default())) {
        Err(MakeError::Loft(e)) => e,
        other => panic!("not a loft error: {other:?}"),
    }
}

/// The largest distance of a 21 x 21 grid of each wall's points from the prism's walls: a
/// point at height `z` is on the boundary of the unit square about `(centre(z), 0)`.
fn off_prism(b: &Brep, walls: &[scx_brep::FaceId]) -> f64 {
    let mut most: f64 = 0.0;
    for &w in walls {
        let Surface::Nurbs(s) = b.face(w).unwrap().surface() else {
            continue;
        };
        let d = s.domain();
        for i in 0..=20 {
            for j in 0..=20 {
                let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(i) / 20.0;
                let v = d.y_min() + (d.y_max() - d.y_min()) * f64::from(j) / 20.0;
                let p = s.point([u, v], [Approach::Above; 2]).unwrap();
                let side = (p[0] - centre(p[2])).abs().max(p[1].abs());
                most = most.max((side - 0.5).abs());
            }
        }
    }
    most
}

#[test]
fn a_loft_turning_a_corner_is_its_two_prisms() {
    let m = made(&Loft::new(LoftRules::as_saved()).with_corners(vec![3]));
    let bad = violations(&m.body.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
    // four walls, each cut at the corner
    assert_eq!(m.faces.walls.len(), 8);
    assert_eq!(m.faces.sources[0].len(), 8);
    let off = off_prism(&m.body, &m.faces.walls);
    assert!(off <= 1e-9, "a corner loft off its prism by {off}");
    // the sheared prism's volume is its height times the unit square; its centroid's x is
    // the mean of centre(z) over 0..6, (3^2 / 2) / 6
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let mass = mass(
        &m.body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!((mass.volume - 6.0).abs() <= 1e-9, "volume {}", mass.volume);
    let x = (mass.about + mass.first / mass.volume).x;
    assert!((x - 0.75).abs() <= 1e-9, "centroid x {x}");
    // without the corner the cubic through all seven rounds it off
    let plain = made(&Loft::new(LoftRules::as_saved()));
    let off = off_prism(&plain.body, &plain.faces.walls);
    assert!(off > 1e-3, "a plain loft keeps the corner within {off}");
}

#[test]
fn corners_that_leave_a_piece_short_are_refused() {
    for k in [0, 1, 2, 4, 6, 7] {
        let e = refused(
            &slices(),
            &Loft::new(LoftRules::as_saved()).with_corners(vec![k]),
        );
        assert!(
            matches!(e, LoftError::Refused(LoftRefusal::Corner { section }) if section == k),
            "corner {k}: {e:?}"
        );
    }
    // two corners need four sections between them as well
    let ten: Vec<Section> = (0..10)
        .map(|k| {
            let z = f64::from(k);
            let s = &slices()[0];
            Section::new(
                Frame::new(
                    Point3::new(0.0, 0.0, z),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(1.0, 0.0, 0.0),
                )
                .unwrap(),
                s.segments.clone(),
            )
        })
        .collect();
    let e = refused(
        &ten,
        &Loft::new(LoftRules::as_saved()).with_corners(vec![3, 5]),
    );
    assert!(
        matches!(e, LoftError::Refused(LoftRefusal::Corner { section: 5 })),
        "{e:?}"
    );
    let m = loft(
        &ten,
        &Loft::new(LoftRules::as_saved()).with_corners(vec![3, 6]),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_eq!(m.faces.walls.len(), 12);
}

#[test]
fn a_corner_beside_a_square_end_is_refused() {
    let square = LoftEnd::Square {
        weight: 1.0,
        order: 1,
    };
    let e = refused(
        &slices(),
        &Loft::new(LoftRules::as_saved())
            .with_ends(square, LoftEnd::Free)
            .with_corners(vec![3]),
    );
    assert!(
        matches!(e, LoftError::Refused(LoftRefusal::Corner { section: 3 })),
        "{e:?}"
    );
}
