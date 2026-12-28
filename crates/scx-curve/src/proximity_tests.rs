// Written for solidcorex. Apache-2.0.
//! The cuts a proof of nearness starts from, on straight splines of many spans.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::proximity::{MAX_PIECES, hull_breaks, proof_breaks};
use crate::{Curve, CurveError, Line};

/// The way from the origin to (1, 0, 0) in `n` spans over 0 to 1.
fn straight(n: usize) -> Curve {
    let at = |i: usize| i as f64 / n as f64;
    let mut knots = vec![0.0];
    knots.extend((0..=n).map(at));
    knots.push(1.0);
    let points = (0..=n).map(|i| [at(i), 0.0, 0.0]).collect();
    let knots = KnotVector::new(1, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// The first curve of a proof is declined as soon as it needs more than 4,096 pieces, whatever is
/// left of it: 100,000 spans are asked about no more often than 4,097. With 4,096 it is cut as the
/// open list cuts it, and the proof goes through. The open list still gives every cut.
#[test]
fn a_curve_of_too_many_spans_is_declined_while_its_cuts_are_read() {
    let polls = |n: usize| {
        let mut asked = 0;
        let cuts = proof_breaks(&straight(n), 0.0, 1.0, || {
            asked += 1;
            Ok::<(), CurveError>(())
        });
        (cuts.unwrap(), asked)
    };
    assert_eq!(
        polls(MAX_PIECES),
        (hull_breaks(&straight(MAX_PIECES), 0.0, 1.0), 16)
    );
    assert_eq!(polls(MAX_PIECES + 1), (None, 16));
    assert_eq!(polls(100_000), (None, 16));
    assert_eq!(
        straight(100_000).hull_breaks(0.0, 1.0).unwrap().len(),
        100_001
    );

    let x = Vec3::new(1.0, 0.0, 0.0);
    let line = Curve::Line(Line::new(Point3::ORIGIN, x).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let near = |n: usize, stop: &Stop| {
        let mut budget = Budget::unlimited();
        straight(n).proved_near(&over, &line, &over, 1e-5, &[], &mut budget, stop)
    };
    let (go, stop) = (Stop::new(), Stop::new());
    assert!(near(MAX_PIECES, &go).unwrap());
    // not proved, and no error of the caller's budget
    assert!(!near(MAX_PIECES + 1, &go).unwrap());
    assert!(!near(100_000, &go).unwrap());
    stop.set();
    assert!(matches!(near(100_000, &stop), Err(CurveError::Stopped)));
}

/// A stop set while the knots are read ends the reading at the next 256.
#[test]
fn a_stop_ends_the_reading_of_the_cuts() {
    let (curve, stop, mut asked) = (straight(4000), Stop::new(), 0);
    let cuts = proof_breaks(&curve, 0.0, 1.0, || {
        asked += 1;
        if asked == 2 {
            stop.set();
        }
        stop.check()
    });
    assert!(cuts.is_err());
    assert_eq!(asked, 2);
}
