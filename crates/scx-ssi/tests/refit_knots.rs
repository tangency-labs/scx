// Written for solidcorex. Apache-2.0.
//! The refit's look for knot lines on nets of many full knots none of which is a corner: paid for
//! and stopped from its start, and no more than in proportion to the knots.

#![allow(missing_docs, clippy::unwrap_used, clippy::panic, clippy::print_stdout)]

use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_ssi::SsiError;
use scx_ssi::analytic::Contact;
use scx_ssi::general::refit;
use scx_surface::Surface;

/// `n` equal spans of degree one over `[0, 1]`, and where their ends are.
fn spans(n: u32) -> (KnotVector, Vec<f64>) {
    let at: Vec<f64> = (0..=n).map(|i| f64::from(i) / f64::from(n)).collect();
    let mut knots = vec![0.0];
    knots.extend(&at);
    knots.push(1.0);
    (KnotVector::new(1, knots).unwrap(), at)
}

/// The plane of `at` over the unit square, a net of `n` spans along `u` and one along `v`: each inner
/// knot is full, and the partials are the same on its two sides.
fn plane(n: u32, at: impl Fn(f64, f64) -> [f64; 3]) -> Surface {
    let (u, us) = spans(n);
    let (v, vs) = spans(1);
    let points = us
        .iter()
        .flat_map(|&u| vs.iter().map(move |&v| (u, v)))
        .map(|(u, v)| at(u, v))
        .collect();
    let net = Net::new(us.len(), vs.len(), points).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
}

/// The planes `z = 0` and `y = 0` of `n` spans along their crossing, the x axis, refitted along a
/// guide of `guide` spans on it: what came, and the units paid.
fn refitted(n: u32, guide: u32, limit: u64, stop: &Stop) -> (Result<usize, SsiError>, u64) {
    let (a, b) = (
        plane(n, |u, v| [u, v - 0.5, 0.0]),
        plane(n, |u, v| [u, 0.0, v - 0.5]),
    );
    let (kv, at) = spans(guide);
    let curve = NurbsCurve::new(
        kv.clone(),
        at.iter().map(|&t| [t, 0.0, 0.0]).collect(),
        None,
    );
    let image = NurbsCurve::new(kv, at.iter().map(|&t| [t, 0.5]).collect(), None);
    let image = Curve2::Nurbs(Arc::new(image.unwrap()));
    let mut budget = Budget::new(limit);
    let out = refit(
        &curve.unwrap(),
        &[image.clone(), image],
        Contact::Transversal,
        [&a, &b],
        5e-6,
        &mut budget,
        stop,
    );
    let spans = out.map(|r| (r.unwrap().0.points().len() - 1) / 3);
    (spans, budget.used())
}

const SIZES: [u32; 3] = [128, 512, 2048];

/// The guide has a knot on every line, or none: then each line passed is found by halving. Either
/// way the result is one span, and four times the knots cost no more than about four times the units.
#[test]
fn the_look_for_corners_costs_in_proportion_to_the_knots() {
    for on_lines in [true, false] {
        let used = SIZES.map(|n| {
            let guide = if on_lines { n } else { 1 };
            let (out, used) = refitted(n, guide, u64::MAX, &Stop::new());
            assert_eq!(out.unwrap(), 1, "{n}");
            // every knot of both nets is read, and paid for by the 64
            assert!(used >= u64::from(2 * n / 64), "{n}: {used}");
            used
        });
        println!("guide on the lines {on_lines}: {used:?}");
        for w in used.windows(2) {
            let [few, many] = w else { panic!() };
            assert!(*many <= 5 * few, "{used:?}");
        }
    }
}

/// A stop set before the call ends it before anything is read, and a grant of nothing or of half the
/// work ends it within a unit of the grant.
#[test]
fn the_look_for_corners_stops_and_runs_out_at_once() {
    for n in SIZES {
        for guide in [n, 1] {
            let stop = Stop::new();
            stop.set();
            let (out, used) = refitted(n, guide, u64::MAX, &stop);
            assert!(matches!(out, Err(SsiError::Stopped)), "{n}: {out:?}");
            assert_eq!(used, 0, "{n}");

            let (_, whole) = refitted(n, guide, u64::MAX, &Stop::new());
            for grant in [0, 1, whole / 2, whole - 1] {
                let (out, used) = refitted(n, guide, grant, &Stop::new());
                assert!(
                    matches!(out, Err(SsiError::Budget(_))),
                    "{n} {grant}: {out:?}"
                );
                assert_eq!(used, grant + 1, "{n}");
            }
            assert_eq!(refitted(n, guide, whole, &Stop::new()).0.unwrap(), 1, "{n}");
        }
    }
}
