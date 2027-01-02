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

use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::self_cross::Crossing;
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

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
    s.crosses_itself(ZONE, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// A flat strip with `count` spans of degree 1 along one parameter and one along the other.
fn strip(count: u32, turned: bool) -> NurbsSurface<3> {
    let long: Vec<f64> = (0..=count).map(f64::from).collect();
    let mut knots = vec![0.0];
    knots.extend(&long);
    knots.push(f64::from(count));
    let long_knots = KnotVector::new(1, knots).unwrap();
    let short = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = long.len();
    if turned {
        let points = [0.0, 1.0]
            .into_iter()
            .flat_map(|y| long.iter().map(move |&x| [x, y, 0.0]))
            .collect();
        NurbsSurface::new(short, long_knots, Net::new(2, rows, points).unwrap(), None).unwrap()
    } else {
        let points = long
            .iter()
            .flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]])
            .collect();
        NurbsSurface::new(long_knots, short, Net::new(rows, 2, points).unwrap(), None).unwrap()
    }
}

/// `s` with its `u` range in `count` spans, the same surface.
fn cut(s: &NurbsSurface<3>, count: u32) -> NurbsSurface<3> {
    let mut out = s.clone();
    for k in 1..count {
        out = out
            .insert_knot(ParamAxis::U, f64::from(k) / f64::from(count), 1)
            .unwrap();
    }
    out
}

/// Cut in more spans than the mesh has room for, the sheet that crosses itself is found by the
/// search of any number of them, and the one that is simple is not.
#[test]
fn a_crossing_is_found_on_any_number_of_spans() {
    let anywhere = |s: &NurbsSurface<3>| {
        s.crosses_itself_anywhere(ZONE, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
    };
    let (crossed, simple) = (sheet(1.0, [0.0; 3]), sheet(-0.1, [0.0; 3]));
    assert_eq!(anywhere(&crossed), asked(&crossed));
    for count in [63, 64, 700] {
        let s = cut(&crossed, count);
        assert_eq!(asked(&s).is_some(), count < 64, "{count}");
        let found = anywhere(&s).unwrap();
        let [x, y, _] = s.point(found.at[0], [Approach::Above; 2]).unwrap();
        assert!((x * x + y * y).sqrt() < 0.1, "{count}: {x} {y}");
        assert_eq!(anywhere(&cut(&simple, count)), None, "{count}");
    }
}

/// The strands cross where the search has lines of its mesh: at `t = -0.75` and `0.75`, a quarter and
/// three quarters of the way, and there is no point of it where the one is a little past the other. Found
/// at every size, with the crossing beside the lines too, and along either parameter.
#[test]
fn a_crossing_along_lines_of_the_mesh_is_found() {
    for a in [0.5625, 0.5626, 0.5624] {
        let plain = sheet(a, [0.0; 3]);
        for k in [0.01, 1.0, 10.0, 1000.0] {
            let points = plain.points().points().iter().map(|p| p.map(|x| x * k));
            let s = NurbsSurface::new(
                plain.knot_vector(ParamAxis::U).clone(),
                plain.knot_vector(ParamAxis::V).clone(),
                Net::new(4, 2, points.collect()).unwrap(),
                None,
            )
            .unwrap();
            for s in [s.swapped(), s] {
                let found = asked(&s).unwrap_or_else(|| panic!("{a} {k}"));
                let [x, y, _] = s.point(found.at[0], [Approach::Above; 2]).unwrap();
                assert!(
                    (x * x + y * y).sqrt() < 1e-4 * k.max(1.0),
                    "{a} {k}: {x} {y}"
                );
                let anywhere =
                    s.crosses_itself_anywhere(ZONE, &mut Budget::unlimited(), &Stop::new());
                assert!(anywhere.unwrap().is_some(), "{a} {k}");
            }
        }
    }
}

/// A strip through corners, 2 high.
fn corners(at: &[[f64; 2]]) -> NurbsSurface<3> {
    let last = (at.len() - 1) as f64;
    let mut knots = vec![0.0];
    knots.extend((0..at.len()).map(|i| i as f64));
    knots.push(last);
    let points = at.iter().flat_map(|&[x, y]| [0.0, 2.0].map(|z| [x, y, z]));
    let u = KnotVector::new(1, knots).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(at.len(), 2, points.collect()).unwrap(), None).unwrap()
}

/// Two strands with a corner each at the origin: where both go straight on there they cross, and where
/// both turn back to the side they came from they only touch.
#[test]
fn two_strands_that_touch_at_their_corners_do_not_cross() {
    let (o, far) = ([0.0, 0.0], [3.0, 0.0]);
    let through = [
        [-2.0, 1.0],
        o,
        [2.0, -1.0],
        far,
        [2.0, 1.0],
        o,
        [-2.0, -1.0],
    ];
    let touching = [
        [-2.0, 1.5],
        o,
        [2.0, 1.5],
        far,
        [2.0, -1.0],
        o,
        [-2.0, -1.0],
    ];
    for (at, crosses) in [(through, true), (touching, false)] {
        for s in [corners(&at), corners(&at).swapped()] {
            assert_eq!(asked(&s).is_some(), crosses, "{at:?}");
        }
    }
}

/// A side drawn to a point is one point of many cells that the sheet doesn't pass through: nothing is
/// found there. The point is the top of a pointed cap that goes most of the way round.
#[test]
fn a_side_drawn_to_a_point_is_no_crossing() {
    let round = [
        [1.0, 0.0],
        [1.0, 2.0],
        [-2.0, 2.0],
        [-2.0, -2.0],
        [0.5, -2.0],
    ];
    let cap = |top: f64| {
        let low = round.map(|[x, y]| [x, y, 0.0]);
        let points = [[[0.0, 0.0, top]; 5], low].concat();
        let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let knots = [[0.0; 4].as_slice(), &[0.5], &[1.0; 4]].concat();
        let v = KnotVector::new(3, knots).unwrap();
        NurbsSurface::new(u, v, Net::new(2, 5, points).unwrap(), None).unwrap()
    };
    for top in [0.0, 1.0, 5.0] {
        for s in [cap(top), cap(top).swapped()] {
            let mut budget = Budget::unlimited();
            let found = s.crosses_itself_anywhere(ZONE, &mut budget, &Stop::new());
            assert_eq!(found, Ok(None), "{top}");
        }
    }
}

/// More spans than the search has lines for: it ends before it reads or lists anything, whichever
/// way they run and with no work allowed.
#[test]
fn a_surface_of_too_many_spans_costs_nothing() {
    for turned in [false, true] {
        for (count, read) in [(65_536, false), (256, false), (127, true)] {
            let s = strip(count, turned);
            let mut budget = Budget::unlimited();
            assert_eq!(s.crosses_itself(ZONE, &mut budget, &Stop::new()), Ok(None));
            // 127 spans of 4 are 509 lines; along v, 255 of 2 would do.
            assert_eq!(budget.used() > 0, read, "{count} {turned}");
        }
        let s = strip(65_536, turned);
        assert_eq!(
            s.crosses_itself(ZONE, &mut Budget::new(0), &Stop::new()),
            Ok(None)
        );
    }
}

/// The work is charged as it is done: with as much as it takes the answer is the same, and with
/// less, down to none, it is said that the budget ran out, not that nothing was found.
#[test]
fn a_short_budget_is_said_to_have_run_out() {
    for a in [1.0, -1.0] {
        let s = sheet(a, [0.0; 3]);
        let stop = Stop::new();
        let mut all = Budget::unlimited();
        let found = s.crosses_itself(ZONE, &mut all, &stop);
        assert_eq!(found.map(|f| f.is_some()), Ok(a > 0.0));
        let used = all.used();
        assert!(used > 10, "{used}");
        let mut enough = Budget::new(used);
        assert_eq!(s.crosses_itself(ZONE, &mut enough, &stop), found);
        for limit in 0..used {
            assert_eq!(
                s.crosses_itself(ZONE, &mut Budget::new(limit), &stop),
                Err(NurbsSurfaceError::Exhausted(Exhausted { limit })),
                "a = {a}, {limit} of {used}"
            );
        }
        // What the caller spent before counts.
        let mut partly = Budget::new(used);
        partly.charge(1).unwrap();
        assert!(s.crosses_itself(ZONE, &mut partly, &stop).is_err());
    }
}

/// A strip that leans in over a cubic edge, its two ends `past` through the plane `x = 0` between
/// them at the far edge. All of it faces up.
fn mouth(past: f64) -> NurbsSurface<3> {
    let points = [[-2.0, 0.0], [-12.0, 20.0], [12.0, 20.0], [2.0, 0.0]]
        .into_iter()
        .zip([[past, 1.0], [-8.0, 16.0], [8.0, 16.0], [-past, 1.0]])
        .flat_map(|([x, y], [far, up])| [[x, y, 0.0], [far, up, 0.5]])
        .collect();
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(u, v, Net::new(4, 2, points).unwrap(), None).unwrap()
}

/// Two ends that meet round a turn, with no fold between them, are looked for by the search of any
/// number of spans alone. The two end lines meet a part `2 / (2 + past)` of the way across, and the
/// sheets cross from there to the far edge. The search pays for all it does.
#[test]
fn two_ends_that_meet_round_a_turn_are_found() {
    let anywhere = |s: &NurbsSurface<3>, budget: &mut Budget| {
        s.crosses_itself_anywhere(ZONE, budget, &Stop::new())
    };
    for past in [0.01, 0.1, 1.0] {
        let s = mouth(past);
        assert_eq!(asked(&s), None, "{past}");
        let mut all = Budget::unlimited();
        let found = anywhere(&s, &mut all).unwrap().unwrap();
        for [u, v] in found.at {
            let [x, ..] = s.point([u, v], [Approach::Above; 2]).unwrap();
            assert!(x.abs() < 1e-6, "{past}: {x}");
            assert!(v > 2.0 / (2.0 + past), "{past}: {v}");
        }
        let used = all.used();
        assert_eq!(anywhere(&s, &mut Budget::new(used)), Ok(Some(found)));
        for limit in 0..used {
            assert_eq!(
                anywhere(&s, &mut Budget::new(limit)),
                Err(NurbsSurfaceError::Exhausted(Exhausted { limit })),
                "{past}, {limit} of {used}"
            );
        }
    }
    for past in [-1.0, -0.1, -1.0e-5, 0.0] {
        let found = anywhere(&mouth(past), &mut Budget::unlimited());
        assert_eq!(found, Ok(None), "{past}");
    }
}

/// A ruled sheet folded over itself, its two parts through each other by little more than two zones,
/// 0.6 % of its length from one end. It is proved at each size, and by both searches in the same place.
#[test]
fn a_crossing_beside_a_border_is_proved() {
    let points = [
        [0.70, -0.50, 0.04],
        [0.68, -0.10, 1.04],
        [-0.93, 0.31, 0.07],
        [-0.73, 0.03, 1.07],
        [0.35, -0.58, -0.09],
        [0.26, -0.65, 0.91],
        [0.27, -0.36, 0.06],
        [0.19, -0.73, 1.06],
    ];
    for size in [1.0, 1.12, 1.15] {
        let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = points.map(|p| p.map(|x| x * size)).to_vec();
        let s = NurbsSurface::new(u, v, Net::new(4, 2, net).unwrap(), None).unwrap();
        let found = asked(&s).unwrap();
        assert!(found.by > 2.0 * ZONE, "{size}: {found:?}");
        let [p, q] = found
            .at
            .map(|at| s.point(at, [Approach::Above; 2]).unwrap());
        for (x, y) in p.iter().zip(&q) {
            assert!((x - y).abs() < 1.0e-7, "{size}: {found:?}");
        }
        let anywhere = s.crosses_itself_anywhere(ZONE, &mut Budget::unlimited(), &Stop::new());
        assert_eq!(anywhere, Ok(Some(found)), "{size}");
    }
}

#[test]
fn a_set_stop_ends_the_search_even_where_there_is_none() {
    let stop = Stop::new();
    stop.set();
    for s in [sheet(1.0, [0.0; 3]), strip(65_536, false)] {
        assert_eq!(
            s.crosses_itself(ZONE, &mut Budget::unlimited(), &stop),
            Err(NurbsSurfaceError::Stopped(Stopped))
        );
    }
}

/// Under a negative zone two heights on one side would pass for one on either.
#[test]
fn a_zone_below_zero_is_refused() {
    let s = sheet(-1.0, [0.0; 3]);
    for zone in [-1.0e-5, -1.0, f64::NEG_INFINITY, f64::INFINITY, f64::NAN] {
        let e = s
            .crosses_itself(zone, &mut Budget::unlimited(), &Stop::new())
            .unwrap_err();
        assert!(matches!(e, NurbsSurfaceError::Tolerance { .. }), "{e:?}");
    }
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
