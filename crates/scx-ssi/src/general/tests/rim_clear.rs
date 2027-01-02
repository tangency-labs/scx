// Written for solidcorex. Apache-2.0.
//! A round's rim on its support's plane, a rounding or more off it (row PF13152): no point of the
//! round is on the plane, and along the rim the two are within the coincidence, so they touch there as
//! they do where the rim lies in the plane to the last place.
//!
//! The round is `z = lift + 5 (1 - v)^2`, 10 long, with its rim `v = 1` at the height `lift` over the
//! plane `z = 0`, where it starts level.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Resolution, coincident};
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::feet::Meter;
use super::super::valley::{beside_rim, beside_rim_by};
use super::super::{Traced, intersect};
use super::{frame, mm};
use crate::SsiError;
use crate::analytic::Contact;

const TOL: f64 = 1e-5;

/// The round, its rim through the heights `lifts` at even steps over its length.
fn round(lifts: &[f64]) -> (Surface, Extent2d) {
    let last = (lifts.len() - 1) as f64;
    let columns = lifts.iter().enumerate().map(|(i, h)| {
        let x = 10.0 * i as f64 / last;
        [[x, 5.0, h + 5.0], [x, 2.5, *h], [x, 0.0, *h]]
    });
    net(columns.collect())
}

/// The net through `columns` at even steps of `u`, straight between them and quadratic in `v`.
fn net(columns: Vec<[[f64; 3]; 3]>) -> (Surface, Extent2d) {
    let n = columns.len();
    let at = |i: usize| i as f64 / (n - 1) as f64;
    let pts = columns.into_iter().flatten().collect();
    let inner = (0..n).map(at);
    let knots = [0.0].into_iter().chain(inner).chain([1.0]).collect();
    let s = NurbsSurface::new(
        KnotVector::new(1, knots).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 3, pts).unwrap(),
        None,
    )
    .unwrap();
    let e = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(s)), e)
}

fn with_plane(
    lifts: &[f64],
    swapped: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    net_with_plane(&round(lifts), swapped, budget, stop)
}

fn net_with_plane(
    net: &(Surface, Extent2d),
    swapped: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, SsiError> {
    let flat = Plane::new(frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]));
    let flat = (
        Surface::Plane(flat),
        Extent2d::from_bounds(-20.0, -20.0, 20.0, 20.0).unwrap(),
    );
    let [(a, ae), (b, be)] = if swapped { [&flat, net] } else { [net, &flat] };
    let res = Resolution::new(mm(TOL)).unwrap();
    let acc = [Accuracy::new(mm(TOL)).unwrap(); 2];
    let within = coincident(res, acc[0], acc[1]);
    intersect(a, ae, b, be, acc, res, within, budget, stop)
}

/// The stretch of `x` the one tangent curve of the answer runs over, along `y = 0`.
fn touched(lifts: &[f64], swapped: bool) -> [f64; 2] {
    let t = with_plane(lifts, swapped, &mut Budget::unlimited(), &Stop::new())
        .unwrap_or_else(|e| panic!("{lifts:?} {swapped}: {e}"));
    assert_eq!(t.branches.len(), 1, "{lifts:?} {swapped}");
    let b = &t.branches[0];
    assert_eq!(b.contact(), Contact::Tangent, "{lifts:?} {swapped}");
    let ends = [b.curve.points().first(), b.curve.points().last()].map(|p| *p.unwrap());
    for [_, y, z] in ends {
        assert!(y.abs() <= 1e-3 && z.abs() <= TOL, "{lifts:?}: {y} {z}");
    }
    let [[p, ..], [q, ..]] = ends;
    [p.min(q), p.max(q)]
}

#[test]
fn a_rim_within_the_coincidence_of_the_plane_touches_it_all_along() {
    for lift in [-3e-12, 0.0, 3e-12, 1e-9, 5e-6, 9e-6] {
        for swapped in [false, true] {
            let [from, to] = touched(&[lift; 2], swapped);
            assert!(
                from.abs() < 1e-6 && (to - 10.0).abs() < 1e-6,
                "{lift}: {from} {to}"
            );
        }
    }
}

#[test]
fn a_rim_past_the_coincidence_is_clear_of_the_plane() {
    for lift in [1.2e-5, 1e-3] {
        for swapped in [false, true] {
            let t =
                with_plane(&[lift; 2], swapped, &mut Budget::unlimited(), &Stop::new()).unwrap();
            assert!(t.branches.is_empty() && t.touches.is_empty(), "{lift}");
        }
    }
}

/// The rim is level to x = 5 and sinks from there to 1e-3 under the plane at x = 10: the round touches
/// the plane up to 5 and crosses it past there, along `y = 5 sqrt(depth / 5)`, whether the level part
/// lies in the plane or a rounding over it.
#[test]
fn a_rim_a_rounding_off_beside_a_part_that_crosses() {
    for lift in [0.0, 3e-12] {
        for swapped in [false, true] {
            let what = format!("{lift} {swapped}");
            let t = with_plane(
                &[lift, lift, -1e-3],
                swapped,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap_or_else(|e| panic!("{what}: {e}"));
            let past = t.branches.iter().flat_map(|b| b.curve.points());
            let far = past.fold([0.0; 3], |m: [f64; 3], p| if p[0] > m[0] { *p } else { m });
            let y = 5.0 * (1e-3_f64 / 5.0).sqrt();
            assert!((far[0] - 10.0).abs() < 1e-6, "{what}: {far:?}");
            assert!((far[1] - y).abs() < 5e-4, "{what}: {far:?} {y}");
            let meets = |c: Contact| t.branches.iter().any(|b| b.contact() == c);
            assert!(
                meets(Contact::Tangent) && meets(Contact::Transversal),
                "{what}"
            );
        }
    }
}

/// The work is paid for before it is done: the exact grant gives the answer, one unit less and a stop
/// come out as themselves.
#[test]
fn the_search_along_the_rim_is_paid_for_and_stops() {
    let ask = |units: u64| {
        let mut budget = Budget::new(units);
        let out = with_plane(&[3e-12; 2], false, &mut budget, &Stop::new());
        (out, budget.used())
    };
    let (out, spent) = ask(u64::MAX);
    assert!(out.is_ok() && spent > 0);
    assert!(ask(spent).0.is_ok());
    assert!(matches!(ask(spent - 1).0, Err(SsiError::Budget(_))));
    let stop = Stop::new();
    stop.set();
    let out = with_plane(&[3e-12; 2], false, &mut Budget::unlimited(), &stop);
    assert!(matches!(out, Err(SsiError::Stopped)));
}

/// A round of `3 n` spans whose low line lies half a micron inside its rim: 3e-4 off the plane at every
/// third column and a rounding off it at the two between.
fn dips(n: usize) -> (Surface, Extent2d) {
    let columns = (0..=3 * n).map(|i| {
        let x = 10.0 * i as f64 / (3 * n) as f64;
        let h = if i % 3 == 0 { 3e-4 } else { 3e-12 };
        [[x, 5.0, h + 5.0 - 1e-6], [x, 2.5, h - 5e-7], [x, 0.0, h]]
    });
    net(columns.collect())
}

/// What [`beside_rim`] says of `at` and the units it takes.
fn look(s: &(Surface, Extent2d), at: [f64; 2], grant: u64) -> (Result<bool, SsiError>, u64) {
    let mut budget = Budget::new(grant);
    let mut work = Meter {
        budget: &mut budget,
        stop: &Stop::new(),
    };
    let got = beside_rim(&s.0, &s.1, Point2::new(at[0], at[1]), TOL, &mut work);
    (got, budget.used())
}

/// The ends of the touches are each found beside the rim for the same work however many spans the net
/// has, and the whole search grows no faster than the net.
#[test]
fn many_lone_ends_take_work_in_step_with_the_net() {
    let mut whole = Vec::new();
    for n in [4, 16, 64] {
        let s = dips(n);
        // within the first level stretch, at the low line; and far from every side
        let u = 1.5 / (3 * n) as f64;
        let (near, units) = look(&s, [u, 1.0 - 1e-7], u64::MAX);
        assert!(near.unwrap());
        assert_eq!(units, 6, "{n}: the point, four sides and one span");
        let (near, units) = look(&s, [u, 0.5], u64::MAX);
        assert!(!near.unwrap());
        assert_eq!(units, 5, "{n}: the point and four sides");
        let mut budget = Budget::unlimited();
        for swapped in [false, true] {
            let t = net_with_plane(&s, swapped, &mut budget, &Stop::new()).unwrap();
            assert_eq!(t.branches.len(), n);
            assert!(t.branches.iter().all(|b| b.contact() == Contact::Tangent));
        }
        whole.push(budget.used());
    }
    for w in whole.windows(2) {
        assert!(w[1] < 5 * w[0], "{whole:?}");
    }
}

/// Every grant short of what the search takes ends it as out of budget, within the looks from its lone
/// ends too, and the exact one gives the answer.
#[test]
fn a_short_grant_anywhere_in_the_search_comes_out_as_itself() {
    let s = dips(4);
    let ask = |grant: u64| {
        let mut budget = Budget::new(grant);
        let out = net_with_plane(&s, false, &mut budget, &Stop::new());
        (out, budget.used())
    };
    let (out, spent) = ask(u64::MAX);
    assert!(out.is_ok());
    assert!(ask(spent).0.is_ok());
    for grant in 0..spent {
        let out = ask(grant).0;
        assert!(
            matches!(out, Err(SsiError::Budget(_))),
            "{grant} of {spent}"
        );
    }
}

/// A net of `n` spans along `u`, 5e-6 long in all: every span is read, and paid for, on the way to the
/// side.
fn short(n: usize) -> (Surface, Extent2d) {
    let columns = (0..=n).map(|i| {
        let x = 5e-6 * i as f64 / n as f64;
        [[x, 5.0, 0.0], [x, 2.5, 0.0], [x, 0.0, 0.0]]
    });
    net(columns.collect())
}

#[test]
fn a_way_of_many_spans_is_paid_for_span_by_span() {
    for n in [50, 200] {
        let s = short(n);
        // to the side u = 0: the point, that side and every span
        let all = n as u64 + 2;
        let (near, units) = look(&s, [1.0, 0.5], all);
        assert!(near.unwrap());
        // `at` lies on the side u = 1, which is asked second
        assert_eq!(units, all);
        for grant in [0, 1, 2, all / 2, all - 1] {
            let got = look(&s, [1.0, 0.5], grant).0;
            assert!(matches!(got, Err(SsiError::Budget(_))), "{n} {grant}");
        }
        // a stop set while a span is read ends the look at the next one
        for after in [0, 1, n / 2] {
            let stop = Stop::new();
            if after == 0 {
                stop.set();
            }
            let mut reads = 0;
            let mut work = Meter {
                budget: &mut Budget::unlimited(),
                stop: &stop,
            };
            let at = Point2::new(1.0, 0.5);
            let got = beside_rim_by(&s.0, &s.1, at, TOL, &mut work, |cell| {
                reads += 1;
                if reads == after {
                    stop.set();
                }
                s.0.box_over(cell)
            });
            assert!(matches!(got, Err(SsiError::Stopped)), "{n} {after}");
            assert_eq!(reads, after);
        }
    }
}

/// A band that comes back to where it starts: the far side's point is beside `at`, the way to it goes
/// all round, and the look leaves it at the first span past the coincidence.
#[test]
fn a_way_round_to_the_same_place_is_left_early() {
    for n in [16_usize, 64, 256] {
        let columns = (0..=n).map(|i| {
            let turn = core::f64::consts::TAU * (i % n) as f64 / n as f64;
            let (y, x) = scx_num::fmath::sin_cos(turn);
            [0.0, 2.5, 5.0].map(|z| [5.0 * x, 5.0 * y, z])
        });
        let s = net(columns.collect());
        let mut work = Meter {
            budget: &mut Budget::unlimited(),
            stop: &Stop::new(),
        };
        let at = Point2::new(1.0 - 1e-9, 0.5);
        let mut cells = Vec::new();
        let near = beside_rim_by(&s.0, &s.1, at, TOL, &mut work, |cell| {
            cells.push(cell);
            s.0.box_over(cell)
        });
        assert!(near.unwrap());
        // one span of the way round to u = 0, then the short way to u = 1
        assert_eq!(cells.len(), 2, "{n}");
        assert!(cells[0].x_min() == 0.0 && cells[1].x_max() == 1.0);
    }
}
