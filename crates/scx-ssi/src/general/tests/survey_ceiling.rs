// Written for solidcorex. Apache-2.0.
//! The survey's own limit of work (row PF7135): two spindles a hair apart are nearly parallel
//! everywhere, so the search for their points of parallel normals halves them down to their
//! gap. With no limit from the caller it still ends, naming a place; a caller's smaller limit
//! stays the caller's.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{SpindlePart, Surface, TorusPart};

use super::{acc, res};
use crate::SsiError;
use crate::general::Survey;

/// The spindle of a circle of radius 109/6 about a point 91/6 across its axis (its tips 10
/// from the origin, its waist 3), the axis leaning `lean` from z towards x, as its net.
fn spindle(lean: f64) -> (Surface, Extent2d) {
    let (s, c) = (scx_num::fmath::sin(lean), scx_num::fmath::cos(lean));
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(s, 0.0, c), Vec3::new(c, 0.0, -s)).unwrap();
    let mm = Length::from_mm;
    let part = SpindlePart::new(&frame, mm(91.0 / 6.0), mm(109.0 / 6.0), TorusPart::Lemon).unwrap();
    (
        Surface::Nurbs(Arc::new(part.to_nurbs().unwrap())),
        part.over(),
    )
}

/// The limit the surveys here are given, in place of the default, which takes over a minute.
const WORK: u64 = 1 << 18;

/// The plans of two spindles whose axes are `lean` apart, on `budget`.
fn plans(lean: f64, budget: &mut Budget) -> Result<usize, SsiError> {
    let ((a, ae), (b, be)) = (spindle(0.0), spindle(lean));
    let stop = Stop::new();
    let survey = Survey::new(&a, &ae, &b, &be, acc(), res(), budget, &stop)?.with_work(WORK);
    survey.plans(budget, &stop).map(|p| p.len())
}

#[test]
fn a_survey_of_two_surfaces_a_hair_apart_ends_at_its_own_limit() {
    let mut budget = Budget::unlimited();
    match plans(3.4e-5, &mut budget) {
        Err(SsiError::Ceiling { at, size }) => {
            // On the spindles, whose farthest points are their tips.
            assert!((at - Point3::ORIGIN).length() <= 10.1, "{at:?}");
            assert!(size.mm() > 0.0 && size.mm() <= 20.0, "{size:?}");
        }
        r => panic!("{r:?}"),
    }
    // The survey's limit, and no more than it beside the cells'.
    assert!(budget.used() <= WORK + 10_000, "{}", budget.used());
}

#[test]
fn a_callers_smaller_limit_is_the_callers() {
    let limit = 5_000;
    match plans(3.4e-5, &mut Budget::new(limit)) {
        Err(SsiError::Budget(e)) => assert_eq!(e.limit, limit),
        r => panic!("{r:?}"),
    }
    // And so is what the caller's payer has, whatever the limit: nothing is charged that was not
    // done.
    let mut budget = Budget::within(1 << 30, limit);
    match plans(3.4e-5, &mut budget) {
        Err(SsiError::Budget(e)) => assert_eq!(e.limit, 1 << 30),
        r => panic!("{r:?}"),
    }
    assert_eq!(budget.charged(), limit + 1);
}
