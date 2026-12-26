// Written for solidcorex. Apache-2.0.
//! `post_pushed_back` (PF7643, PF7636): the volumes in closed form, and scx building each
//! regime at them, by the direct move and by the face offset, under Prove and Sample.
//!
//! Heights are from the end's start: the block's bottom is 7 above it, its top 27, the side
//! post's top 20, the hole's floor 12.

use core::f64::consts::PI;

use scx_lab::case::Value;
use scx_lab::run::{Mode, run};
use scx_lab::{Point, load};

const CASE: &str = include_str!("../cases/post_pushed_back.rhai");

/// What is left with the ends `up`: the block (8000, less the hole where there is one), and
/// of each post its part below the block, 7 less `up`, and beside it, 20 less `up`; less the
/// part of each post's area that is under the block, cut from 7 to `up`, where the hole takes
/// from 12 up what is in it already. From 20 nothing is left beside the block; from 27 the cut
/// is through it.
fn left(up: f64, beside: bool, hole: bool, two: bool) -> f64 {
    let (under, out) = if beside {
        (4.0 * 12.0, 8.0 * 12.0)
    } else {
        (36.0, 0.0)
    };
    let more = if two { 16.0 } else { 0.0 };
    let bore = if hole { PI * 1.5 * 1.5 } else { 0.0 };
    let below = (7.0 - up).max(0.0);
    let cut = (up - 7.0).clamp(0.0, 20.0);
    let bored = (up - 12.0).clamp(0.0, 15.0);
    8000.0 - 15.0 * bore
        + (under + more) * (below - cut)
        + out * (20.0 - up).max(0.0)
        + bored * bore
}

#[test]
fn the_closed_form_gives_the_figures_of_the_ruling() {
    for (up, beside, v) in [
        (6.99, true, 9249.44),
        (7.0, true, 9248.0),
        (7.01, true, 9246.56),
        (13.0, true, 8384.0),
        (20.0, true, 7376.0),
        (21.0, true, 7328.0),
        (27.0, true, 7040.0),
        (6.99, false, 8000.36),
        (7.0, false, 8000.0),
        (7.01, false, 7999.64),
        (13.0, false, 7784.0),
        (27.0, false, 7280.0),
    ] {
        assert!((left(up, beside, false, false) - v).abs() < 1e-9, "{up}");
    }
}

fn at(up: f64, choices: [(&str, &str); 4]) -> Point {
    choices
        .into_iter()
        .map(|(k, v)| (k.to_string(), Value::Text(v.to_string())))
        .chain([("push".to_string(), Value::Num(up))])
        .collect()
}

#[test]
fn only_the_picked_area_is_cut_at_every_push() {
    for up in [1.0, 6.99, 7.0, 7.01, 9.5, 13.0, 20.0, 21.0, 27.0] {
        for post in ["beside", "under"] {
            for (hole, ends) in [("none", "one"), ("above", "one"), ("none", "two")] {
                for how in ["push", "offset"] {
                    let point = at(
                        up,
                        [("post", post), ("hole", hole), ("ends", ends), ("how", how)],
                    );
                    let case = load(CASE, &point).unwrap_or_default();
                    let want = left(up, post == "beside", hole == "above", ends == "two");
                    let r = run(&case, &[Mode::Prove, Mode::Sample]);
                    assert_eq!(r.modes.len(), 2);
                    let said: &[&str] = match up {
                        u if u < 7.0 => &[],
                        7.0 => &["FaceUsedUp"],
                        _ => &["FaceUsedUp", "LeftStanding"],
                    };
                    for m in &r.modes {
                        // From flush on, the posts' walls under the block are used up, and that
                        // is said (row PF7500). Past it the block's bottom is left standing over the
                        // end (row PF8520). Nothing else is, and short of flush nothing at all.
                        assert!(
                            m.not_made.is_none()
                                && m.unmet.is_empty()
                                && m.outcome.rank == if up < 7.0 { 4 } else { 3 }
                                && m.warnings.iter().eq(said)
                                && m.volume.is_some_and(|(v, _)| (v - want).abs() < 1e-6),
                            "{up} {post} {hole} {ends} {how}: want {want}, {m:?}"
                        );
                    }
                }
            }
        }
    }
}
