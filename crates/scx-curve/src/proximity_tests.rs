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

use scx_num::interval::Ivl;

// Reference insertion rebuilding every row, including the unchanged tail.
fn insert(knots: &mut Vec<f64>, points: &mut Vec<[Ivl; 4]>, p: usize, u: f64) -> Option<()> {
    let n = points.len();
    if !(*knots.get(p)? < u && u < *knots.get(n)?) {
        return None;
    }
    let k = knots.iter().rposition(|&x| x <= u)?;
    let mut out = Vec::with_capacity(n + 1);
    for i in 0..=n {
        out.push(if i + p <= k {
            *points.get(i)?
        } else if i > k {
            *points.get(i - 1)?
        } else {
            let (ui, up) = (Ivl::from(*knots.get(i)?), Ivl::from(*knots.get(i + p)?));
            let alpha = Ivl::from(u).sub_ulp(ui).div_ulp(up.sub_ulp(ui));
            let beta = Ivl::from(1.0).sub_ulp(alpha);
            let mix = |x: Ivl, y: Ivl| alpha.mul_ulp(x).add_ulp(beta.mul_ulp(y));
            let ([x0, x1, x2, x3], [y0, y1, y2, y3]) = (*points.get(i)?, *points.get(i - 1)?);
            [mix(x0, y0), mix(x1, y1), mix(x2, y2), mix(x3, y3)]
        });
    }
    knots.insert(k + 1, u);
    *points = out;
    Some(())
}

#[test]
fn streamed_refinement_matches_successive_single_insertions() {
    for p in 1..=8 {
        let mut knots = vec![0.; p + 1];
        knots.extend([0.25, 0.75]);
        knots.extend(vec![1.; p + 1]);
        let mut other = vec![0.; p + 1];
        other.extend(
            [0.125, 0.5, 0.875]
                .into_iter()
                .flat_map(|u| std::iter::repeat_n(u, p)),
        );
        other.extend(vec![1.; p + 1]);
        let points: Vec<_> = (0..knots.len() - p - 1)
            .map(|i| {
                let t = i as f64;
                [t, -t * t, t + 0.1, 1. + t * 0.1].map(Ivl::from)
            })
            .collect();
        let extra = super::missing(&knots, &other);
        assert_eq!(extra.len(), 3 * p);
        let got = super::refine(&knots, points.clone(), p, extra.clone()).unwrap();
        let mut want = points;
        for u in extra {
            insert(&mut knots, &mut want, p, u).unwrap();
        }
        assert_eq!(got, (knots, want));
    }
}
