// Written for solidcorex. Apache-2.0.
//! `drum_wall_touch` (row `PF8568`): the countersunk hole that touches the drum's wall from inside,
//! at the touch and a micron either side of it, against the truths in the case's head.

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/drum_wall_touch.rhai");

/// The volumes of the case's head, clean under Sample. The round is `1.7e-3` small in all (row
/// `PF8822`), which the allowance holds; one of the two pieces beside the ruling is far more.
#[test]
fn the_touch_and_a_micron_either_side_of_it_are_clean() {
    for (y, truth) in [
        (16.999_999, 23_642.272_305_586),
        (17.0, 23_642.272_337_074),
        (17.000_001, 23_642.272_368_611),
    ] {
        let mut point = Point::default();
        point.insert("y".to_owned(), Value::Num(y));
        let case = load(CASE, &point).unwrap_or_default();
        assert!(!case.nodes.is_empty(), "the script makes no shape");
        for m in run(&case, &[Mode::Sample]).modes {
            assert!(m.not_made.is_none() && m.unmet.is_empty(), "y {y}: {m:?}");
            assert!(m.findings.is_empty() && m.undecided == 0, "y {y}: {m:?}");
            let got = m.volume.map_or(f64::NAN, |v| v.0);
            assert!((got - truth).abs() < 2e-3, "y {y}: {got}, not {truth}");
        }
    }
}
