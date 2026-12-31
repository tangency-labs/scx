// Written for solidcorex. Apache-2.0.
//! A peg with a B-spline wall in a bore: `scx_bodyq::contact`'s separating cylinder reads a
//! NURBS face's radial range piece by piece (`piece_radii`, the pin's `face_nurbs_radial_bounds`,
//! solidcore#23563; the pin has no focused test), and `scx-bodyq`'s own tests cannot build a
//! NURBS-faced body, so this rides here, where `scx-make` can.
//!
//! The peg is a loft through three circles of radius `r` about the bore's axis, their seam at 45
//! degrees, so its wall is one B-spline face of four knot spans (each a quarter arc centred on
//! an axis) with circular rims, through a plate 1 thick whose bore has radius 1. The peg clears
//! the bore's wall by `1 - r`, and the contact is asked to `Aim::Against(0.25)`, looser than the
//! clearance, so the gap's bracket keeps its lower end at 0 and the interiors must be proved
//! without it: the bore's cylinder keeps the peg in and the plate out (the same peg as an
//! analytic cylinder is `Interiors::Disjoint` that way). The wall's whole box has corners at
//! radius `r sqrt 2`, past the bore's 1 for `r` over 0.707.
//!
//! A piece's box over a rational quarter arc takes in its control points, whose apex lies at
//! `r sqrt 2` on the axis, so the per-span box's radial range reaches `r sqrt 2.5` (1.265 for
//! r 0.8), no tighter than the whole box (the pin's `face_nurbs_radial_bounds` reads the
//! same boxes). PF1846: each Bézier patch's certified radial range (`Surface::radius_range`)
//! is the arc's radius to rounding, so the wall is proved inside the bore.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::{Interiors, contact};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Aim, Surface};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A plate 4 x 4 x 1 with a bore of radius 1 about (2, 2).
fn plate() -> Brep {
    let d = Document::default();
    let rect = vec![
        Segment::line(p(0.0, 0.0), p(4.0, 0.0)),
        Segment::line(p(4.0, 0.0), p(4.0, 4.0)),
        Segment::line(p(4.0, 4.0), p(0.0, 4.0)),
        Segment::line(p(0.0, 4.0), p(0.0, 0.0)),
    ];
    let hole = vec![Segment::circle(p(2.0, 2.0), 1.0, Sense::Forward)];
    let region = Region::new(rect, vec![hole], d.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(1.0)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

/// The peg of radius `r` about (2, 2), from z = -1 to 2, lofted through three circles whose
/// seam is at 45 degrees: its wall is one B-spline face of four knot spans (each a quarter
/// arc centred on an axis) and two along the axis, its rims circles.
fn peg(r: f64) -> Brep {
    let d = Document::default();
    let sections: Vec<Section> = [-1.0, 0.5, 2.0]
        .iter()
        .map(|&z| {
            let frame =
                Frame::new(Point3::new(2.0, 2.0, z), Vec3::Z, Vec3::new(1.0, 1.0, 0.0)).unwrap();
            Section::new(frame, vec![Segment::circle(p(0.0, 0.0), r, Sense::Forward)])
        })
        .collect();
    let made = loft(
        &sections,
        &Loft::new(LoftRules::as_saved()),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap();
    // one wall, a B-spline: the premise of the test
    assert_eq!(made.faces.walls.len(), 1);
    assert!(matches!(
        made.body.face(made.faces.walls[0]).unwrap().surface(),
        Surface::Nurbs(_)
    ));
    made.body
}

fn meet(a: &Brep, b: &Brep, aim: Aim) -> scx_bodyq::Contact {
    contact(a, b, aim, &mut Budget::new(20_000_000), &Stop::new()).unwrap()
}

#[test]
fn a_peg_with_a_spline_wall_clearing_the_bore_is_disjoint() {
    let plate = plate();
    let r = 0.8;
    {
        let c = meet(&plate, &peg(r), Aim::Against(0.25));
        // the peg clears the bore's wall by 1 - r: within the aim, so the bodies "meet"
        assert_eq!(c.meets(0.25), Some(true), "r {r}: {c:?}");
        let g = c.closest.gap;
        assert!(
            g.lower() <= 1.0 - r + 1e-6 && 1.0 - r - 1e-6 <= g.upper(),
            "r {r}: {c:?}"
        );
        assert_eq!(c.interiors, Interiors::Disjoint, "r {r}: {c:?}");
    }
}
