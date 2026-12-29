// Written for solidcorex. Apache-2.0.
//! The volumes the case `twisted_bar` expects, against an integral of their own: the rounded slice
//! by rays, each to the furthest of the ball's discs, the ball found by its clearance to the walls.
//! Nothing is built here.

use scx_lab::case::Value;
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/twisted_bar.rhai");

/// The volume expected of the bar with its swept edges rounded, or none where only a clean check is.
fn expected([w, d, h, twist, size]: [f64; 5]) -> Option<f64> {
    let point: Point = [
        ("w", w),
        ("d", d),
        ("h", h),
        ("twist", twist),
        ("along_size", size),
    ]
    .into_iter()
    .map(|(name, v)| (name.to_string(), Value::Num(v)))
    .collect();
    let case = load(CASE, &point).expect("the case loads");
    case.expects
        .last()
        .expect("the rounded bar")
        .volume
        .map(|(volume, _)| volume)
}

#[test]
fn the_rounded_bar_s_volume_is_its_slice_s() {
    for (sizes, volume) in [
        ([8.0, 8.0, 10.0, 360.0, 1.0], 572.511_275_6),
        ([8.0, 16.0, 20.0, 90.0, 2.0], 2_472.439_444_5),
        ([20.0, 8.0, 10.0, 90.0, 1.5], 1_548.915_359_8),
        // the walls lean 89 degrees at the corners: even steps of the height came 1.4e-4 short
        ([40.0, 40.0, 1.0, 360.0, 0.05], 1_450.585_641_8),
        // from the ball's foot to its top the bar turns 351 degrees
        ([5.83, 5.83, 2.17, 272.8, 2.79], 58.321_939_2),
    ] {
        let got = expected(sizes).expect("a volume");
        assert!(
            (got - volume).abs() < 1e-5,
            "{sizes:?}: {got}, not {volume}"
        );
    }
}

/// Where the ball doesn't fit between the bar's turns, or none was found, no volume is claimed: 1099
/// was, of a bar of 64, and 6056 where the solve had not met.
#[test]
fn a_ball_that_does_not_fit_claims_no_volume() {
    for sizes in [
        [8.0, 8.0, 1.0, 360.0, 1.0],
        [8.0, 40.0, 10.0, 360.0, 1.0],
        // solved on another turn: between heights where the ball is inside it leaves the bar, by 0.19
        // and 0.026, and 8918 was claimed of a bar of 858
        [29.22, 29.22, 1.005, 360.0, 6.91],
        [30.1, 30.1, 1.157, 360.0, 9.69],
    ] {
        assert_eq!(expected(sizes), None, "{sizes:?}");
    }
}
