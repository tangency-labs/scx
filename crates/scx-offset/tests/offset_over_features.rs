// Written for solidcorex. Apache-2.0.
//! A face moved until the round that follows it rolls over a pin or a hole on the face beside it:
//! the round is put back about the pin or hole, which stays (solidcore's
//! `offset_over_features.rs`, #37081; row PF7800). Each result is compared with the same part made
//! the other way round: moved first, rounded, and the pin joined or the hole cut last.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Brep;
use scx_check::{Class, Scope};

use crate::sc_b12::{block, cut, cylinder, fillet, offset_at, rel, union, vol, with_cx};

/// The top of the plate every case stands on.
const TOP: f64 = 12.0;
const UP: [f64; 3] = [0.0, 0.0, 1.0];

/// A feature with its middle at `(x, y)` on the plate's top, how it goes on, and whether it is
/// made last, once the round stands over its place (a cut then reaches up past the round).
type Feature = (&'static str, BooleanOp, fn(f64, f64, bool) -> Brep);

/// A post 0.8 square and `h` tall from `z`.
fn square(x: f64, y: f64, z: f64, h: f64) -> Brep {
    block([x - 0.4, y - 0.4, z], [0.8, 0.8, h])
}

fn rod(x: f64, y: f64, z: f64, r: f64, h: f64) -> Brep {
    cylinder([x, y, z], UP, r, h)
}

/// How far a cut's tool stands over the plate.
fn over(late: bool) -> f64 {
    if late { 5.0 } else { 1.0 }
}

const FEATURES: [Feature; 8] = [
    ("round pin", BooleanOp::Union, |x, y, _| {
        rod(x, y, 10.0, 0.4, 8.0)
    }),
    ("low square pin", BooleanOp::Union, |x, y, _| {
        square(x, y, 10.0, 2.3)
    }),
    ("blind hole", BooleanOp::Subtract, |x, y, late| {
        rod(x, y, 8.0, 0.4, 4.0 + over(late))
    }),
    ("square pocket", BooleanOp::Subtract, |x, y, late| {
        square(x, y, 8.0, 4.0 + over(late))
    }),
    ("counterbore", BooleanOp::Subtract, |x, y, late| {
        union(
            &rod(x, y, 8.0, 0.2, 3.8),
            &rod(x, y, TOP - 0.3, 0.4, 0.3 + over(late)),
        )
    }),
    ("through hole", BooleanOp::Subtract, |x, y, late| {
        rod(x, y, -1.0, 0.4, TOP + 1.0 + over(late))
    }),
    ("counterbore through", BooleanOp::Subtract, |x, y, late| {
        union(
            &rod(x, y, -1.0, 0.2, TOP),
            &rod(x, y, 9.0, 0.4, TOP - 9.0 + over(late)),
        )
    }),
    (
        "square over a round hole",
        BooleanOp::Subtract,
        |x, y, late| {
            union(
                &rod(x, y, -1.0, 0.2, TOP),
                &square(x, y, 9.0, TOP - 9.0 + over(late)),
            )
        },
    ),
];

fn with(b: &Brep, (_, how, make): &Feature, [x, y]: [f64; 2], late: bool) -> Brep {
    let tool = make(x, y, late);
    with_cx(|cx| boolean(b, &tool, *how, cx)).unwrap().body
}

/// `b` with its face at `at` moved `d`, against the volume of `want`: what is wrong.
fn moved(b: &Brep, at: [f64; 3], d: f64, want: f64) -> Option<String> {
    let b = match offset_at(b, &[(at, d)]) {
        Ok(b) => b,
        Err(e) => return Some(format!("{e:?}")),
    };
    let report = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}"));
    }
    (rel(vol(&b), want) > 1e-9).then(|| format!("{} against {want}", vol(&b)))
}

/// A plate with a wall to `y` on it, the wall's foot rounded 2.
fn wall(y: f64) -> Brep {
    let b = union(
        &block([0.0; 3], [20.0, 30.0, TOP]),
        &block([0.0, 0.0, TOP], [20.0, y, 9.0]),
    );
    fillet(&b, &[[1.0, y, TOP]], 2.0)
}

/// A plate with a round boss of radius `r` on it, its foot rounded 2.
fn boss(r: f64) -> Brep {
    let b = union(
        &block([-20.0, -20.0, 0.0], [40.0, 40.0, TOP]),
        &rod(0.0, 0.0, 10.0, r, 12.0),
    );
    fillet(&b, &[[-r, 0.0, TOP]], 2.0)
}

/// A straight wall moved toward a feature 2.45 in front of it: by 0.6 the round's edge crosses the
/// feature, by 1 and 1.5 it lies under the round.
#[test]
fn a_wall_moved_over_a_feature_keeps_it() {
    let mut wrong = Vec::new();
    for f in &FEATURES {
        for d in [0.6, 1.0, 1.5] {
            let at = [10.0, 12.45];
            let want = vol(&with(&wall(10.0 + d), f, at, true));
            let b = with(&wall(10.0), f, at, false);
            if let Some(e) = moved(&b, [1.0, 10.0, 18.0], d, want) {
                wrong.push(format!("{} by {d}: {e}", f.0));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A round boss grown toward a feature 2.45 from it, on the seam of the boss and its round, beside
/// it, and well clear of it.
#[test]
fn a_round_boss_grown_over_a_feature_keeps_it() {
    let mut wrong = Vec::new();
    for at in [[7.45, 0.0], [7.446, 0.25], [0.0, 7.45]] {
        for f in &FEATURES {
            let want = vol(&with(&boss(6.0), f, at, true));
            let b = with(&boss(5.0), f, at, false);
            if let Some(e) = moved(&b, [-5.0, 0.0, 18.0], 1.0, want) {
                wrong.push(format!("{} at {at:?}: {e}", f.0));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A pin 0.3 high, all of it under the round once the wall has moved 2, is inside the round and
/// does not stop the move.
#[test]
fn a_low_pin_the_round_covers_whole_is_inside_it() {
    let b = union(&wall(10.0), &rod(10.0, 12.45, 10.0, 0.4, 2.3));
    let e = moved(&b, [1.0, 10.0, 18.0], 2.0, vol(&wall(12.0)));
    assert!(e.is_none(), "{e:?}");
}

/// A pin that ends up touching the round's edge (its far side 2 from the wall) stands whole on the
/// result, or the move is refused; it is never lost.
#[test]
fn a_pin_the_rounds_edge_touches_is_not_lost() {
    let pin = rod(10.0, 12.45, 10.0, 0.4, 8.0);
    let b = union(&wall(10.0), &pin);
    if let Ok(got) = offset_at(&b, &[([1.0, 10.0, 18.0], 0.85)]) {
        let want = vol(&union(&wall(10.85), &pin));
        assert!(rel(vol(&got), want) < 1e-9, "{} against {want}", vol(&got));
    }
}

/// The hole kept is the one that was there: cut out of the plate, nothing of it is left filled.
#[test]
fn a_blind_hole_in_line_with_another_keeps_both() {
    let two = |b: &Brep, late: bool| {
        [6.0, 14.0].iter().fold(b.clone(), |b, &x| {
            cut(&b, &rod(x, 12.45, 8.0, 0.4, 4.0 + over(late)))
        })
    };
    let want = vol(&two(&wall(11.0), true));
    let e = moved(&two(&wall(10.0), false), [1.0, 10.0, 18.0], 1.0, want);
    assert!(e.is_none(), "{e:?}");
}

/// A hole through the plate leaning 16.3 degrees along the wall goes straight up from its mouth
/// through the round moved over it. The round's height is the same all along the wall, so the fill
/// left open is that of the same hole drilled on through the round.
#[test]
fn a_leaning_hole_through_the_plate_is_kept() {
    let lean = |b: &Brep, past: f64| {
        let foot = [10.0 - 0.28 * 14.0, 12.45, TOP - 0.96 * 14.0];
        cut(b, &cylinder(foot, [0.28, 0.0, 0.96], 0.4, 14.0 + past))
    };
    let want = vol(&lean(&wall(11.0), 5.0));
    let e = moved(&lean(&wall(10.0), 1.0), [1.0, 10.0, 18.0], 1.0, want);
    assert!(e.is_none(), "{e:?}");
}
