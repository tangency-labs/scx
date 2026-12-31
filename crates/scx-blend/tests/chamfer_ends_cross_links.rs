// Written for solidcorex. Apache-2.0.
//! A chamfer along several links whose one end face is carried on over the other end or over a
//! joint (issue 3094).
//!
//! The plate is the one of [`crate::chamfer_ends_cross`]. Its lower edge is parted, or its
//! underside runs smoothly on into a cylinder part way along. The chamfer is then several faces,
//! whose order and direction say nothing of which ends are the chain's.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{GeomError, InsertError};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::{Span, extrude};
use scx_num::cert::Proofs;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use crate::chamfer_ends_cross::Plate;

/// Which of two links to turn round: none, either and both.
const TURNS: [&[usize]; 4] = [&[], &[0], &[1], &[0, 1]];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `plate` with those of its links that `which` names running the other way.
fn turned(plate: &Plate, long: f64, degrees: f64, which: &[usize]) -> Plate {
    let mut draft = plate.body.clone().into_draft();
    for &i in which {
        draft.turn_edge(plate.edges[i]);
    }
    let body = draft.finish(&Document::default()).unwrap().0;
    Plate::of(body, long, degrees)
}

/// The plate parted at each of `at`, its underside flat up to the line `x = from + slant y` and a
/// cylinder of radius `r` tangent there beyond it.
fn rolled(long: f64, at: &[f64], (r, from, slant): (f64, f64, f64)) -> Plate {
    let frame = Frame::new(
        Point3::new(from, 0.0, 0.0),
        Vec3::new(slant, 1.0, 0.0),
        Vec3::new(1.0, -slant, 0.0),
    )
    .unwrap();
    let q = Point2::new;
    let up = r - (r * r - 100.0).sqrt();
    let segments = vec![
        Segment::line(q(-60.0, -30.0), q(10.0, -30.0)),
        Segment::line(q(10.0, -30.0), q(10.0, -up)),
        Segment::arc(q(0.0, -r), q(10.0, -up), q(0.0, 0.0), Sense::Forward),
        Segment::line(q(0.0, 0.0), q(-60.0, 0.0)),
        Segment::line(q(-60.0, 0.0), q(-60.0, -30.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(-60.0), mm(60.0));
    let tool = extrude(&region, &frame, span, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let body = boolean(
        &Plate::parted(long, at, 0.0).body,
        &tool,
        BooleanOp::Intersect,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    Plate::of(body, long, 0.0)
}

/// The edge parted at 3.5, each part running either way, and the cylinder's seam in several places:
/// the chamfer reaches over the far side and is refused with the size that fits.
#[test]
fn a_link_that_runs_backwards_is_refused_like_any_other() {
    for degrees in [0.0, 90.0, 180.0] {
        for which in TURNS {
            let plate = turned(&Plate::parted(3.9, &[3.5], degrees), 3.9, degrees, which);
            assert_eq!(plate.edges.len(), 2);
            for d in [9.0, 11.0] {
                let fits = plate.named(d, plate.chamfered(d, Proofs::Prove));
                let neck = plate.neck();
                assert!(fits <= neck && fits > neck - 1e-3, "{which:?} {d}: {fits}");
            }
        }
    }
}

/// On a plate of 5 the cylinder stays short of the far side. It runs over the place where the edge
/// is parted, but the chamfer goes on there in the same plane and is one face, so it is built.
#[test]
fn an_end_over_a_joint_in_one_plane_is_built_whole() {
    for which in TURNS {
        let plate = turned(&Plate::parted(5.0, &[3.5], 0.0), 5.0, 0.0, which);
        for d in [9.0, 11.0] {
            plate.holds(d, Proofs::Prove);
        }
    }
}

/// Refused for its ends, by whichever of the two names.
#[track_caller]
fn refused(plate: &Plate, d: f64, what: &str) {
    match plate.chamfered(d, Proofs::Prove) {
        Err(InsertError::Geom {
            cause: GeomError::PassesOverEndFace { .. } | GeomError::EndsCross { .. },
            ..
        }) => {}
        other => panic!("{what}, {d}: {other:?}"),
    }
}

/// The underside bends away from x = 3.5 on, on a line at a slant, so the chamfer rolls on over it
/// and its last piece stands behind all other faces. The cylinder reaches over the far side.
#[test]
fn a_chain_that_rolls_on_is_refused_too() {
    for which in TURNS {
        let plate = turned(&rolled(3.9, &[], (2000.0, 3.5, 0.03)), 3.9, 0.0, which);
        assert_eq!(plate.edges.len(), 2);
        for d in [9.0, 11.0] {
            refused(&plate, d, &format!("{which:?}"));
        }
    }
}

/// The cylinder stays short of the far side here and runs over the joint between two parts of the
/// chamfer that lie on two surfaces: the first part would be in two pieces.
#[test]
fn an_end_over_a_joint_of_two_surfaces_is_refused() {
    for (long, under, d) in [
        (5.0, (2000.0, 3.5, -0.03), 11.0),
        (4.2, (50.0, 3.5, 0.06), 9.0),
    ] {
        for which in TURNS {
            let plate = turned(&rolled(long, &[], under), long, 0.0, which);
            refused(&plate, d, &format!("{long} long, {which:?}"));
        }
    }
}

/// The same where the edge is parted again before that joint: the first two parts are one face, and
/// the joint is at the far end of the second.
#[test]
fn an_end_over_the_next_links_joint_is_refused() {
    let plate = rolled(4.2, &[3.3], (50.0, 3.5, 0.06));
    assert_eq!(plate.edges.len(), 3);
    refused(&plate, 9.0, "parted at 3.3");
}
