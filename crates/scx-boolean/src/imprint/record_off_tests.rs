// Written for solidcorex. Apache-2.0.
//! The far rim of a cylinder on a coaxial wall `1e-5` narrower, both turned about the axis so that
//! the distance reads a last digit past the resolution (issue #809, PF10284): what
//! [`super::record_off`] records of it, and that a search a budget or a stop ended is not read
//! as a distance.

#![allow(clippy::unwrap_used)]

use scx_brep::{Brep, Document, EdgeGeom, EdgeId, EdgeShape, VertexRecord};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::cylinder;

use super::{Draft, record_off};
use crate::error::BooleanError;
use crate::geom::{Operands, Side};

const R: f64 = 10.0;
const STEP: f64 = 1e-5;

/// The frame at height `z`, turned to the seam of the issue.
fn turned(z: f64) -> Frame {
    let (s, c) = fmath::sin_cos(0.6131);
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap()
}

/// The wall of radius [`R`], and a draft of the rim of radius `R + STEP` alone.
fn wall_and_rim() -> (Brep, Draft, EdgeId) {
    let mm = Length::from_mm;
    let low = cylinder(&turned(0.0), mm(R), mm(3.0 * R), &Document::default())
        .unwrap()
        .body;
    let circle = Curve::Circle(Circle::new(turned(6.0 * R), mm(R + STEP), Sense::Forward).unwrap());
    let mut draft = Draft::new();
    let v = draft
        .add_vertex(VertexRecord::new(circle.point(0.0)))
        .unwrap();
    let interval = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
    let shape = EdgeShape::Curve {
        curve: circle,
        interval,
    };
    let edge = draft.add_edge(EdgeGeom::new(shape, [v, v])).unwrap();
    (low, draft, edge)
}

/// The rim read against the wall: the answer, and the distance the edge records after it.
fn read(budget: &mut Budget, stop: &Stop) -> (Result<bool, BooleanError>, Option<f64>) {
    let (low, mut draft, edge) = wall_and_rim();
    let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
    let wall = low.faces().find(round).unwrap();
    let got = record_off(
        Operands { a: &low, b: &low },
        &mut draft,
        (edge, STEP),
        wall.surface(),
        (Side::A.operand(), wall.id()),
        STEP,
        budget,
        stop,
    );
    let held = draft.edge(edge).unwrap().accuracy();
    (got, held.map(|r| r.acc.length().mm()))
}

/// With work enough the rim records the distance that is proved: no less than the true one, and
/// more than it by no more than a 64th of the resolution.
#[test]
fn a_turned_rim_records_its_proved_distance() {
    let (got, held) = read(&mut Budget::unlimited(), &Stop::new());
    assert!(got.unwrap());
    let (held, true_gap) = (held.unwrap(), (R + STEP) - R);
    assert!(held >= true_gap, "{held:e} under {true_gap:e}");
    assert!(held <= true_gap + STEP / 64.0, "{held:e}");
}

/// Every grant too small for the search ends in the budget's own error, and the edge records
/// nothing; so does a stop.
#[test]
fn a_search_cut_short_is_no_distance() {
    let mut full = Budget::unlimited();
    read(&mut full, &Stop::new()).0.unwrap();
    let work = full.used();
    assert!(work > 0);
    for grant in (0..work.min(64)).chain([work - 1]) {
        let (got, held) = read(&mut Budget::new(grant), &Stop::new());
        assert!(
            matches!(got, Err(BooleanError::Exhausted { limit }) if limit == grant),
            "{grant} of {work}: {got:?}"
        );
        assert_eq!(held, None, "{grant} of {work}");
    }
    let stop = Stop::new();
    stop.set();
    let (got, held) = read(&mut Budget::unlimited(), &stop);
    assert!(matches!(got, Err(BooleanError::Cancelled)), "{got:?}");
    assert_eq!(held, None);
}
