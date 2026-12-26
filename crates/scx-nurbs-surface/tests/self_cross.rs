// Written for solidcorex. Apache-2.0.
//! Whether a surface passes through itself (rows `PF7188`, `PF10009`), on a nodal cubic drawn out
//! into a sheet.
//!
//! **Truth.** `x = t^2 - a`, `y = t (t^2 - a)` is 0 at `t = -r` and `t = r`, `r = sqrt a`, and at no
//! other pair: `x` equal asks `t = -s`, and then `y` equal asks `s (s^2 - a) = 0`. So the curve
//! crosses itself once for `a > 0`, at the origin, and is simple for `a < 0`. The two strands leave
//! there along `(1, r)` and `(1, -r)`, and between them is a loop `a` long. Drawn out along z it is
//! a sheet that crosses itself along the z axis, or none.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_num::budget::Stop;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::self_cross::Crossing;
use scx_nurbs_surface::{Net, NurbsSurface};

const ZONE: f64 = 1.0e-5;

/// The sheet over `t` in `[-1.5, 1.5]`, 2 high, moved by `off`.
fn sheet(a: f64, off: [f64; 3]) -> NurbsSurface<3> {
    // The blossoms of 1, t^2 and t^3 at the ends taken 3 - i and i times.
    let e = 1.5;
    let points = (0..4_u8)
        .flat_map(|i| {
            let t: Vec<f64> = (0..3).map(|k| if k < i { e } else { -e }).collect();
            let square = (t[0] * t[1] + t[1] * t[2] + t[2] * t[0]) / 3.0;
            let (cube, line) = (t[0] * t[1] * t[2], (t[0] + t[1] + t[2]) / 3.0);
            [0.0, 2.0].map(|z| [square - a + off[0], cube - a * line + off[1], z + off[2]])
        })
        .collect();
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap()
}

fn asked(s: &NurbsSurface<3>) -> Option<Crossing> {
    s.crosses_itself(ZONE, &Stop::new()).unwrap()
}

#[test]
fn a_sheet_that_crosses_itself_is_found_where_it_does() {
    for off in [[0.0; 3], [3.0e4, -2.0e4, 5.0e4]] {
        for a in [1.0, 0.1, 0.01] {
            let s = sheet(a, off);
            let Some(found) = asked(&s) else {
                panic!("a = {a}, {off:?}: not found");
            };
            let mut at = found.at.map(|[u, _]| 3.0 * u - 1.5);
            at.sort_by(f64::total_cmp);
            let r = a.sqrt();
            // The places are found to a thousandth of the zone; along the strands that is no more
            // than as much over the speed, 2 r at the least.
            assert!(
                (at[0] + r).abs() < ZONE && (at[1] - r).abs() < ZONE,
                "{at:?}"
            );
            assert!(found.by > 2.0 * ZONE, "{found:?}");
        }
    }
}

#[test]
fn a_sheet_that_comes_near_itself_is_none() {
    for off in [[0.0; 3], [3.0e4, -2.0e4, 5.0e4]] {
        for a in [-1.0, -0.1, -0.01] {
            assert_eq!(asked(&sheet(a, off)), None, "a = {a}, {off:?}");
        }
    }
}

#[test]
fn a_loop_no_longer_than_the_zone_is_no_crossing() {
    // The loop is a long: no strand stands out of the other by twice the zone inside it.
    for a in [1.0e-5, 1.0e-6, 1.0e-8, 0.0] {
        assert_eq!(asked(&sheet(a, [0.0; 3])), None, "a = {a}");
    }
}

/// The loop is `2 |t (t^2 - a)|` across at `t`, at most `4 a sqrt(a) / 3 sqrt(3)`, 0.77 of
/// `a sqrt(a)`: the size said may not be more.
#[test]
fn a_shallow_loop_is_found_and_not_said_to_be_deeper() {
    for a in [1.0e-2, 3.0e-3, 2.0e-3] {
        let found = asked(&sheet(a, [0.0; 3])).unwrap_or_else(|| panic!("a = {a}"));
        assert!(found.by < 0.77 * a * a.sqrt(), "a = {a}: {found:?}");
    }
}
