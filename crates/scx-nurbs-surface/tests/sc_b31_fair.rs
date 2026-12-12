// Written for solidcorex. Apache-2.0.
//! SolidCraft's `hostile_fairing_inputs_are_refused` (`crates/kernel-solidcore/src/fair.rs`,
//! PF3018 batch B31), restated on [`scx_nurbs_surface::fair`]: options out of range, control
//! points that are not finite, knots that do not fit, a degree past the supported maximum,
//! fewer than two free points, a net held through and a net too large are each refused by
//! name. The knot faults are refused where scx builds the knots ([`KnotVector::new`]), before
//! fairing. The singular half (a cubic whose last points lie "past the end of its domain") has
//! no scx form: a knot vector's domain is all of its span, so those points do move the curve.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_nurbs::{KnotVector, MAX_DEGREE};
use scx_nurbs_surface::Net;
use scx_nurbs_surface::fair::{
    FairError, FairOptions, Hold, MAX_FAIR_ITERATIONS, fair_net, fair_points,
};

/// The clamped uniform knots of `count` points of degree `p`.
fn clamped(p: usize, count: usize) -> KnotVector {
    KnotVector::new(p, clamped_knots(p, count)).unwrap()
}

fn clamped_knots(p: usize, count: usize) -> Vec<f64> {
    let inner = count - p;
    let mut k = vec![0.0; p + 1];
    k.extend((1..inner).map(|i| i as f64 / inner as f64));
    k.extend(std::iter::repeat_n(1.0, p + 1));
    k
}

#[test]
fn hostile_fairing_inputs_are_refused() {
    let knots = clamped(3, 6);
    let ctrl: Vec<[f64; 3]> = (0..6)
        .map(|i| {
            let t = f64::from(i) / 5.0;
            [10.0 * t, 4.0 * t, 2.0 * t]
        })
        .collect();
    let ok = FairOptions::new(1.0, 4, Hold::Boundary, 10.0).unwrap();
    for strength in [0.0, -0.25, 1.000_001, f64::NAN, f64::INFINITY] {
        let e = FairOptions::new(strength, 4, Hold::Boundary, 10.0).unwrap_err();
        assert!(
            matches!(e, FairError::Strength { .. }),
            "strength {strength}: {e:?}"
        );
    }
    for iterations in [0, MAX_FAIR_ITERATIONS + 1, usize::MAX] {
        let e = FairOptions::new(1.0, iterations, Hold::Boundary, 10.0).unwrap_err();
        assert!(
            matches!(e, FairError::Iterations { .. }),
            "iterations {iterations}: {e:?}"
        );
    }
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let e = FairOptions::new(1.0, 4, Hold::Boundary, tolerance).unwrap_err();
        assert!(
            matches!(e, FairError::Tolerance { .. }),
            "tolerance {tolerance}: {e:?}"
        );
    }
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut pts = ctrl.clone();
        pts[2][1] = bad;
        assert_eq!(
            fair_points(&knots, &pts, &ok).unwrap_err(),
            FairError::NotFinite,
            "{bad}"
        );
    }
    // Nine knots of degree three carry five points, not six.
    let nine = KnotVector::new(3, clamped_knots(3, 6)[..9].to_vec()).unwrap();
    let e = fair_points(&nine, &ctrl, &ok).unwrap_err();
    assert!(
        matches!(
            e,
            FairError::Count {
                points: 6,
                expected: 5
            }
        ),
        "{e:?}"
    );
    // Knots that decrease, or are not numbers, and a degree past the maximum, are not knots.
    assert!(KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 2.0, 1.0, 3.0, 4.0, 4.0, 4.0]).is_err());
    assert!(KnotVector::new(3, vec![f64::NAN; 10]).is_err());
    let p = MAX_DEGREE + 1;
    assert!(
        KnotVector::new(p, clamped_knots(p, p + 1)).is_err(),
        "degree {p}"
    );
    // One free point: the triangle of a quadratic.
    let triangle = [[0.0, 0.0, 0.0], [5.0, 2.0, 0.0], [10.0, 0.0, 1.0]];
    let e = fair_points(&clamped(2, 3), &triangle, &ok).unwrap_err();
    assert_eq!(e, FairError::TooFewFree { free: 1 });
    // A 3 by 3 net with two layers held at each side leaves nothing.
    let flat = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let kept = FairOptions::new(1.0, 4, Hold::Tangent, 1.0).unwrap();
    let net = Net::new(3, 3, vec![[0.0; 3]; 9]).unwrap();
    let e = fair_net(&flat, &flat, &net, &kept).unwrap_err();
    assert!(
        matches!(e, FairError::AllHeld { .. } | FairError::Flat),
        "{e:?}"
    );
    // 129 by 129 points: too many, refused before anything is allocated for them.
    let line = KnotVector::new(1, clamped_knots(1, 129)).unwrap();
    let huge = Net::new(129, 129, vec![[0.0; 3]; 129 * 129]).unwrap();
    let e = fair_net(&line, &line, &huge, &ok).unwrap_err();
    assert_eq!(e, FairError::TooManyPoints { points: 129 * 129 });
}
