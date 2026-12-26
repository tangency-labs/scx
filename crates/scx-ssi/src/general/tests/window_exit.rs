// Written for solidcorex. Apache-2.0.
//! A side that lies along the other patch and leaves it across that patch's own side at a shallow
//! angle (row PF7775): the place the side leaves at and the place the other patch's side meets
//! this patch at are one end, however far apart along the side the distance between the two
//! patches puts them.

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_surface::Contact;

use super::super::loops::Side;
use super::super::march::Rule;
use super::super::rim_curves::trace;
use super::super::rims::{Kind, RimPoint, is_an_end, ordered, rims};
use super::rims::{Patch, TOL, floor, frames, line, patch, place, res};

/// The wall's foot runs in `x` from 0 to 10 and in `y` at this slope, through `y = 0` at `x = 5`.
const SLOPE: f64 = 0.005;
/// How far the foot lies below the floor: inside the half of the coincidence that the curve of a
/// side along the other patch is held to.
const BELOW: f64 = 4e-7;
/// The wall's lean from the floor, in radians.
const LEAN: f64 = 1.0;

/// The floor over `y` from 0, and a wall leaning over it whose foot lies [`BELOW`] it.
fn walls(f: &scx_num::frame::Frame) -> [Patch; 2] {
    let (s, c) = fmath::sin_cos(LEAN);
    let wall = patch(f, [0.0, 10.0], [0.0, 1.0], |i, j| {
        let (x, v) = (line([0.0, 10.0], i), line([0.0, 1.0], j));
        [x, SLOPE * (x - 5.0) + c * v, s * v - BELOW]
    });
    [wall, floor(f, [-1.0, 11.0], [0.0, 3.0], 0.0)]
}

/// Where the floor's side `y = 0` meets the wall: the `x`, and the wall's `v`.
fn met() -> [f64; 2] {
    let (s, c) = fmath::sin_cos(LEAN);
    let v = BELOW / s;
    [5.0 - c * v / SLOPE, v]
}

/// The two places stand 50 tolerances apart, and the pair's section is one curve, the wall's
/// foot from where it comes onto the floor to its end: no second curve starts beside its end.
#[test]
fn a_side_that_leaves_the_other_patch_at_a_shallow_angle_is_one_curve() {
    let [x, _] = met();
    assert!(5.0 - x > 50.0 * TOL, "{x}");
    for f in frames() {
        let [wall, flat] = walls(&f);
        for [a, b] in [[&wall, &flat], [&flat, &wall]] {
            let (t, _) = trace(
                [&a.0, &b.0],
                [&a.1, &b.1],
                [Accuracy::ZERO; 2],
                None,
                res(),
                None,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
            assert_eq!(t.branches.len(), 1, "{:?}", t.branches);
            assert!(t.touches.is_empty() && t.coincident.is_empty());
            let (lo, hi) = t.branches[0].curve.knot_vector().ends();
            let c = Curve::Nurbs(Arc::clone(&t.branches[0].curve));
            let mut ends = [lo, hi].map(|at| c.point(at));
            let far = place(&f, [10.0, 5.0 * SLOPE, 0.0]);
            if (ends[0] - far).length() < 1.0 {
                ends.reverse();
            }
            assert!((ends[1] - far).length() <= 2.0 * TOL, "{ends:?}");
            // within the coincidence of the floor's side, wherever along it
            assert!((ends[0] - place(&f, [5.0, 0.0, 0.0])).length() <= 5.0 - x + 2.0 * TOL);
        }
    }
}

/// A start on the other patch's side that runs into it away from the stretch, one past the
/// stretch's end by more than the foot stays within the tolerance, and one on the stretch's
/// own side are curves of their own.
#[test]
fn a_start_that_leaves_a_stretch_s_end_behind_is_no_part_of_it() {
    for f in frames() {
        let [wall, flat] = walls(&f);
        for own in [0, 1] {
            let (s, e) = (
                ordered(own, [&wall.0, &flat.0]),
                ordered(own, [&wall.1, &flat.1]),
            );
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let zone = Length::from_mm(TOL);
            let found = rims(s, e, res(), zone, Rule::CERTIFIED, &mut budget, &stop)
                .unwrap()
                .unwrap();
            let [stretch] = &found.stretches[..] else {
                panic!("{:?}", found.stretches);
            };
            assert_eq!((stretch.on.0, stretch.kind), (own, Kind::Crossing));
            let is_end = |on: (usize, Side), x: f64| {
                let v = met()[1];
                let p = RimPoint {
                    on,
                    t: x,
                    point: place(&f, [x, 0.0, 0.0]),
                    uv: ordered(own, [Point2::new(x, v), Point2::new(x, 0.0)]),
                    gap: Length::ZERO,
                    meets: true,
                    contact: Contact::Crossing,
                    on_both: false,
                };
                is_an_end((s, e), &p, stretch, (res(), zone), &mut { budget }, &stop)
                    .is_ok_and(|end| end)
            };
            let (x, other) = (met()[0], 1 - own);
            assert!(is_end((other, Side::VLow), x));
            assert!(!is_end((other, Side::VHigh), x), "enters going away");
            assert!(!is_end((own, Side::VLow), x), "on the stretch's side");
            // the foot is SLOPE * 1 mm, five thousand tolerances, off the floor there
            assert!(!is_end((other, Side::VLow), x - 1.0), "far off");
        }
    }
}

/// The tolerance's share the second root starts at, and how fast the wall rises between the two.
const APART: f64 = 1.6;
const STEEP: f64 = 1e4;

/// The floor over `y` from 0, and a wall that goes through it twice, along its own foot `v = 0` and
/// again along `v = b`, both arcs that come over the floor's side for about 1 of `x` and go back:
/// `(x, g + v, STEEP v (v - b))` with `g = 0.01 x (1 - x)` and `b = APART TOL + g`. Each end of the
/// second is within the tolerance of the foot, 80 tolerances past the foot's own, and enters the
/// floor going to it. In the middle the two are 2.5e-3 apart.
fn twice(f: &scx_num::frame::Frame) -> [Patch; 2] {
    // the control values: each square by its two ends
    let two = |r: [f64; 2], i: usize| [[r[0]; 2], r, [r[1]; 2]][i];
    let wall = patch(f, [-0.01, 1.01], [0.0, 0.01], |i, j| {
        let ([x, y], [v, w]) = (two([-0.01, 1.01], i), two([0.0, 0.01], j));
        let g = 0.01 * (0.5 * (x + y) - x * y);
        let mid = 0.5 * (v + w);
        [
            0.5 * (x + y),
            g + mid,
            STEEP * (v * w - mid * (APART * TOL + g)),
        ]
    });
    [wall, floor(f, [-1.0, 2.0], [0.0, 1.0], 0.0)]
}

/// Two curves that leave the floor side by side are not taken for one, in either order: no start of
/// the second is an end of the first, and an answer has both.
#[test]
fn a_second_curve_beside_a_stretch_s_end_is_its_own() {
    for f in frames() {
        let [wall, flat] = twice(&f);
        for own in [0, 1] {
            let (s, e) = (
                ordered(own, [&wall.0, &flat.0]),
                ordered(own, [&wall.1, &flat.1]),
            );
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let zone = Length::from_mm(TOL);
            let found = rims(s, e, res(), zone, Rule::CERTIFIED, &mut budget, &stop)
                .unwrap()
                .unwrap();
            let [stretch] = &found.stretches[..] else {
                panic!("{:?}", found.stretches);
            };
            assert_eq!(
                (stretch.on, stretch.kind),
                ((own, Side::VLow), Kind::Crossing)
            );
            // the second curve's two ends: g = -APART TOL / 2, v = APART TOL / 2
            let half = 0.5 * APART * TOL;
            let past = 0.5 * ((1.0 + 400.0 * half).sqrt() - 1.0);
            for x in [-past, 1.0 + past] {
                let p = RimPoint {
                    on: (1 - own, Side::VLow),
                    t: x,
                    point: place(&f, [x, 0.0, 0.0]),
                    uv: ordered(own, [Point2::new(x, half), Point2::new(x, 0.0)]),
                    gap: Length::ZERO,
                    meets: true,
                    contact: Contact::Crossing,
                    on_both: false,
                };
                let off = (wall.0.point(Point2::new(x, half)) - p.point).length();
                assert!(off < 1e-3 * TOL, "{off}");
                let end = is_an_end((s, e), &p, stretch, (res(), zone), &mut budget, &stop);
                assert!(!end.is_ok_and(|end| end), "{x}");
            }
            let t = trace(
                s,
                e,
                [Accuracy::ZERO; 2],
                None,
                res(),
                None,
                &mut budget,
                &stop,
            );
            // an explicit refusal is as good
            if let Ok(Ok((t, _))) = t {
                assert_eq!(t.branches.len(), 2, "{:?}", t.branches);
            }
        }
    }
}

/// Where the one meeting's foot is over the wall at `x`, in tolerances ([`crossed`]).
fn rising(x: f64) -> f64 {
    0.2 + 0.03 * (x + 1000.0)
}

/// Lengths in tolerances: the floor over `y` from 0, and the wall
/// `(x, 0.0002 x + v, 0.004 (v - rising(x)))` over `x` from -1100 to 1200 and `v` from 0 to `wide`.
/// Its foot comes onto the floor at `x = 0` and stays within half a tolerance of it from there on.
fn crossed(f: &scx_num::frame::Frame, wide: f64) -> [Patch; 2] {
    let wall = patch(
        f,
        [-1100.0 * TOL, 1200.0 * TOL],
        [0.0, wide * TOL],
        |i, j| {
            let (x, v) = (line([-1100.0, 1200.0], i), line([0.0, wide], j));
            [x, 0.0002 * x + v, 0.004 * (v - rising(x))].map(|c| c * TOL)
        },
    );
    let flat = floor(f, [-2000.0 * TOL, 2000.0 * TOL], [0.0, 2000.0 * TOL], 0.0);
    [wall, flat]
}

/// The wall leans from the floor by so little that all of it is within the tolerance, and its foot is
/// no stretch, for the two surfaces cross far from it; so the foot's is made up for the rule here.
///
/// t2 1271V: the wall and the floor meet once at each `x`, along `v = rising(x)`, and that curve
/// starts on the floor's side at `x = -1000`, within the tolerance of the wall's foot and going to
/// the foot's stretch. It leaves the wall by its far side at `v = 20`, `x = -340`, and there is no
/// meeting at the stretch's end. On a wall wide enough to hold it, it goes by that end 30
/// tolerances off. Neither is the stretch's: its start is no end of it, in either order.
#[test]
fn a_curve_that_leaves_by_the_far_side_before_the_stretch_is_not_its() {
    for f in frames() {
        for wide in [20.0, 100.0] {
            let [wall, flat] = crossed(&f, wide);
            for own in [0, 1] {
                let (s, e) = (
                    ordered(own, [&wall.0, &flat.0]),
                    ordered(own, [&wall.1, &flat.1]),
                );
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let zone = Length::from_mm(TOL);
                let mut rims_of = |s, e| {
                    let found = rims(s, e, res(), zone, Rule::CERTIFIED, &mut budget, &stop);
                    found.unwrap().unwrap().stretches
                };
                // the meeting runs off from the foot, so the foot is no stretch (row PF7890)
                let foot = (own, Side::VLow);
                assert!(rims_of(s, e).iter().all(|found| found.on != foot));
                // a stretch of another pair, given all that the rule reads of the foot's: its
                // side, range, kind and ends
                let [a, b] = walls(&f);
                let mut stretch = rims_of([&a.0, &b.0], [&a.1, &b.1])[0].clone();
                stretch.on = (own, Side::VLow);
                stretch.kind = Kind::Crossing;
                stretch.over = Extent1d::new(0.0, 1200.0 * TOL).unwrap();
                stretch.ends[0].corner = false;
                stretch.ends[1].corner = true;
                let x = -1000.0;
                let p = RimPoint {
                    on: (1 - own, Side::VLow),
                    t: x * TOL,
                    point: place(&f, [x * TOL, 0.0, 0.0]),
                    uv: ordered(
                        own,
                        [Point2::new(x * TOL, 0.2 * TOL), Point2::new(x * TOL, 0.0)],
                    ),
                    gap: Length::ZERO,
                    meets: true,
                    contact: Contact::Crossing,
                    on_both: false,
                };
                let off = (wall.0.point(Point2::new(x * TOL, 0.2 * TOL)) - p.point).length();
                assert!(off < 1e-6 * TOL, "{off}");
                let end = is_an_end((s, e), &p, &stretch, (res(), zone), &mut budget, &stop);
                assert!(matches!(end, Ok(false)), "{own} {wide}");
            }
        }
    }
}
