// Written for solidcorex. Apache-2.0.
//! A loft through three closed splines, split by a plane, thickened, and its inner upper face
//! offset into a sheet (row PF9436): the image of an iso edge on the offset of a net of many
//! knots.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, Face, FaceId};
use scx_curve::Curve;
use scx_make::PatchSide;
use scx_make::loft::{
    Leave, Loft, LoftRules, MatchedSection, RunSection, Section, loft_sheet, matched_sections,
    section_runs,
};
use scx_mass::{RelAccuracy, area};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, Thicken, offset_sheets, thicken};
use scx_planar::Segment;
use scx_planar::spline::{Closure, fit_beziers};
use scx_surface::{Plane, Surface};

/// Each section's plane y and the four (x, z) its closed spline passes through.
const SECTIONS: [(f64, [[f64; 2]; 4]); 3] = [
    (
        -40.0,
        [[-30.0, 0.0], [0.0, -24.0], [30.0, 0.0], [0.0, 24.0]],
    ),
    (0.0, [[-32.0, 0.0], [0.0, -26.0], [33.0, 0.0], [0.0, 26.0]]),
    (40.0, [[-35.0, 0.0], [0.0, -28.0], [36.0, 0.0], [2.0, 29.0]]),
];

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The section in the plane `y`, its closed spline one drawn curve.
fn section(through: &[[f64; 2]; 4], y: f64) -> Section {
    let mut points: Vec<Point2> = through.iter().map(|p| Point2::new(p[0], p[1])).collect();
    points.push(points[0]);
    let pieces = fit_beziers(&points, Closure::Closed).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, y, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let segments = pieces
        .iter()
        .map(|&[a, b, c, d]| Segment::cubic(a, b, c, d));
    Section::new(frame.unwrap(), segments.collect()).with_joins(vec![true; 4])
}

/// The matched section's pieces in space, ready to be joined.
fn pieces(m: MatchedSection) -> RunSection {
    let bezier = || KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
    let curve = |s: &Segment| {
        let Segment::Cubic { start, c1, c2, end } = *s else {
            panic!("a spline's piece");
        };
        let at = |p: Point2| m.frame.to_world(Point3::new(p.x, p.y, 0.0));
        let net = [start, c1, c2, end].map(|p| [at(p).x, at(p).y, at(p).z]);
        NurbsCurve::new(bezier(), net.to_vec(), None).unwrap()
    };
    RunSection {
        pieces: m.segments.iter().map(curve).collect(),
        joins: m.joins,
    }
}

/// The loft split at z = 13 and thickened 2 inwards.
fn thickened(proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let drawn: Vec<_> = SECTIONS.iter().map(|(y, p)| section(p, *y)).collect();
        let drawn: Vec<_> = matched_sections(&drawn, &Loft::new(LoftRules::as_saved()), &[], cx)
            .unwrap()
            .into_iter()
            .map(pieces)
            .collect();
        let on = Extent1d::new(0.0, 1.0).unwrap();
        let sections: Vec<Vec<PatchSide>> = section_runs(&drawn, true, 1e-6)
            .unwrap()
            .into_iter()
            .map(|runs| {
                runs.into_iter()
                    .map(|r| PatchSide::new(Curve::Nurbs(r.curve.into()), on))
                    .collect()
            })
            .collect();
        let sheet = loft_sheet(&sections, 3, [Leave::default(); 2], cx)
            .unwrap()
            .body;
        let z = Vec3::new(0.0, 0.0, 1.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, 13.0), z, Vec3::new(1.0, 0.0, 0.0));
        let cut = Surface::Plane(Plane::new(frame.unwrap()));
        let all: Vec<_> = sheet.faces().map(Face::id).collect();
        let split = split_faces(&sheet, &all, &[Tool::Surface(&cut)], cx)
            .unwrap()
            .body;
        let how = Thicken::Toward {
            point: Point3::new(0.0, 0.0, 0.0),
            thickness: Length::from_mm(2.0),
        };
        thicken(&split, how, Join::Extend, cx).unwrap().body
    })
}

/// The area of the thickened loft's inner upper face moved by `d` into a sheet.
fn moved_area(body: &Brep, face: FaceId, d: f64, proofs: Proofs) -> f64 {
    let made = with_cx(proofs, |cx| {
        offset_sheets(body, &[(face, Length::from_mm(d))], 1e-3, cx)
    });
    let sheet = made.unwrap().done.body;
    assert_eq!(sheet.faces().count(), 1, "{d}");
    let rel = RelAccuracy::new(1e-7).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    area(&sheet, rel, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// PF9436: the face whose edge the split left runs aslant over a net of many knots, whose rail
/// took minutes. A surface moved by `d` along its normal has an area quadratic in `d` (Steiner:
/// `A - 2 H d + K d^2`, `H` and `K` its curvatures' integrals), so the unmoved face and two moves
/// give the third; the slanted edge is on the same `uv` at each.
#[test]
fn a_split_and_thickened_lofts_inner_face_moves_into_a_sheet() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let body = thickened(proofs);
        let pick = Point3::new(8.0, 0.0, 23.0);
        let all: Vec<_> = body.faces().map(Face::id).collect();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let near = scx_bodyq::closest_to_point(&body, &all, &[], pick, &mut budget, &stop);
        let Entity::Face(face) = near.unwrap().unwrap().member else {
            panic!("a face was asked for");
        };
        let [none, less, more, far] =
            [0.0, -0.6, 0.6, 3.0].map(|d| moved_area(&body, face, d, proofs));
        let slope = (more - less) / 1.2;
        let bend = (0.5 * (more + less) - none) / 0.36;
        let want = none + 3.0 * slope + 9.0 * bend;
        assert!(
            (far - want).abs() < 1e-3,
            "{proofs:?}: {far} against {want}"
        );
    }
}
