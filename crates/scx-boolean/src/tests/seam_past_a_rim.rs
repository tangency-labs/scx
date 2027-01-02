// Written for solidcorex. Apache-2.0.
//! #3604: the crossing of a wide ring's own seam with a narrow round, the seam deepest past that round's
//! rim, is given only whole: a grant that falls short, at whichever step, and a stop come out as themselves.

use core::f64::consts::FRAC_PI_2;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Contact, CurveSurfaceHit, Surface, SurfaceError};
use scx_testkit::bodies::made::{cylinder, torus};

use super::pt;
use crate::rim_crossings::seam_past_a_rim;
use crate::{BooleanOp, boolean};

/// The disc of 15 and the bore of 5, 9.9 beside its axis, both with the top at `z = 0`.
const DISC: f64 = 15.0;
const BORE: f64 = 5.0;
const APART: f64 = 9.9;
/// Their rounds.
const WIDE: f64 = 0.8;
const NARROW: f64 = 0.2;

/// The whole ring about the axis at `x`, its seam `turn` round from +x.
fn ring(x: f64, [major, minor]: [f64; 2], turn: f64, doc: Document) -> Brep {
    let (s, c) = fmath::sin_cos(turn);
    let frame = Frame::new(pt([x, 0.0, -minor]), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    torus(&frame, Length::from_mm(major), Length::from_mm(minor), &doc)
        .unwrap()
        .body
}

#[test]
fn a_crossing_past_a_rim_is_paid_for_and_stops() {
    let doc = Document::default();
    // the bore's ring as far as its rail, over which it is highest
    let (rail, wide) = (BORE + NARROW, DISC - WIDE);
    let post = cylinder(
        &Frame::new(pt([APART, 0.0, -1.0]), Vec3::Z, Vec3::Y).unwrap(),
        Length::from_mm(rail),
        Length::from_mm(2.0),
        &doc,
    )
    .unwrap()
    .body;
    let narrow = {
        let whole = ring(APART, [rail, NARROW], FRAC_PI_2, doc);
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(&whole, &post, BooleanOp::Intersect, &mut cx)
            .unwrap()
            .body
    };
    let round = (narrow.faces())
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap();
    let over = round.uv_box().unwrap();
    // the rails cross at `at` about the disc's axis, and the disc's seam is 0.01 degrees short of it
    let x = (APART * APART + wide * wide - rail * rail) / (2.0 * APART);
    let at = fmath::acos(x / wide) - 0.01_f64.to_radians();
    let disc = ring(0.0, [wide, WIDE], at, doc);
    // the meridian about the tube, not the parallel
    let seam = (disc.edges())
        .find(|e| {
            e.ends()
                .iter()
                .all(|v| (disc.vertex(*v).unwrap().point().z + WIDE).abs() < 1e-9)
                && middle(*e).z.abs() < WIDE + 1e-9
                && middle(*e).distance(disc.vertex(e.ends()[0]).unwrap().point()) < 3.0 * WIDE
        })
        .unwrap();
    let own = disc.faces().next().unwrap().surface().clone();
    let read = |budget: &mut Budget, stop: &Stop| {
        seam_past_a_rim(
            (&disc, seam, &own),
            (round, round.surface(), &over),
            (doc.resolution(), 0.0),
            budget,
            stop,
        )
    };
    let (mut spent, stop) = (Budget::unlimited(), Stop::new());
    let found = read(&mut spent, &stop).unwrap();
    let [(_, CurveSurfaceHit::Point { point, contact, .. })] = found[..] else {
        panic!("{found:?}");
    };
    // on both rings by their own equations, inside the bore's rail
    let off = |x: f64, [major, minor]: [f64; 2]| {
        let across = fmath::hypot(point.x - x, point.y) - major;
        fmath::hypot(across, point.z + minor) - minor
    };
    assert_eq!(contact, Contact::Crossing);
    assert!(off(0.0, [wide, WIDE]).abs() < 1e-9 && off(APART, [rail, NARROW]).abs() < 1e-9);
    assert!(fmath::hypot(point.x - APART, point.y) < rail, "{point:?}");

    let work = spent.used();
    assert_eq!(read(&mut Budget::new(work), &stop).unwrap(), found);
    for grant in (0..work).step_by(1 + work as usize / 400).chain([work - 1]) {
        assert!(
            matches!(
                read(&mut Budget::new(grant), &stop),
                Err(SurfaceError::Exhausted(_))
            ),
            "{grant} of {work}"
        );
    }
    stop.set();
    assert_eq!(
        read(&mut Budget::unlimited(), &stop).unwrap_err(),
        SurfaceError::Stopped
    );
}

fn middle(e: scx_brep::Edge<'_>) -> Point3 {
    let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
        panic!("a pole");
    };
    curve.point(interval.min() + 0.5 * interval.length())
}
