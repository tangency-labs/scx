// Written for solidcorex. Apache-2.0.
//! Row `PF10409`: a side moved beside a round it carries, on a work budget too short to read that
//! round. The reading was left undecided and named as a fault of the part, "not tangent", where
//! the work had run out.
#![allow(clippy::unwrap_used)]

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_local::Motion;
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_offset::direct::move_faces;
use scx_offset::{Join, offset_faces};

use crate::sc_b12::{block, cylinder, face_at, fillet, mm, rel, union, vol};

/// A plate 8 high with its far side at `x`, the corners on that side rounded 9, and a boss 7 wide
/// whose foot, rounded 2, runs over the side and one of the corners.
fn plate(x: f64) -> scx_brep::Brep {
    let mut b = block([-20.0, -25.0, 0.0], [x + 20.0, 50.0, 8.0]);
    for y in [25.0, -25.0] {
        b = fillet(&b, &[[x, y, 4.0]], 9.0);
    }
    let boss = cylinder([12.0, 15.2, 7.0], [0.0, 0.0, 1.0], 7.0, 7.0);
    fillet(&union(&b, &boss), &[[5.0, 15.2, 8.0]], 2.0)
}

/// The side moved in by 0.2, as a face offset and as a direct move, on budgets from one unit up:
/// `Exhausted` until the budget is enough, and then the part made at that size.
#[test]
fn a_side_moved_on_a_short_budget_says_the_work_ran_out() {
    let part = plate(20.0);
    let side = face_at(&part, [20.0, 0.0, 4.0]);
    let want = vol(&plate(19.8));
    let (doc, stop) = (Document::default(), Stop::new());
    for direct in [false, true] {
        let moved = |limit: u64| {
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            if direct {
                let by = Motion::Offset(mm(-0.2));
                move_faces(&part, &[side], by, &mut cx).map(|made| made.body)
            } else {
                let asks = [(side, mm(-0.2))];
                offset_faces(&part, &asks, Join::Extend, &mut cx).map(|made| made.body)
            }
        };
        let (mut limit, mut other) = (1, Vec::new());
        let made = loop {
            match moved(limit) {
                Ok(made) => break made,
                Err(e) if e.kind() == ErrorKind::Exhausted => {}
                Err(e) => other.push((limit, e)),
            }
            limit += limit / 8 + 1;
        };
        assert!(other.is_empty(), "{direct}: {other:?}");
        assert!(limit > 9);
        assert!(rel(vol(&made), want) < 1e-10, "{direct}: {}", vol(&made));
    }
}
