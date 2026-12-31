// Written for solidcorex. Apache-2.0.
//! The line told and read: against [`NurbsSurface::iso`], and what it costs.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_nurbs_surface::Net;

use super::*;

#[derive(Debug, PartialEq)]
enum Halt {
    Spent,
    Stopped,
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// `n` even pieces of degree `p` over `[0, 1]`.
fn even(p: usize, n: usize) -> KnotVector {
    let inner = (1..n).map(|i| i as f64 / n as f64);
    let ends = |x: f64| std::iter::repeat_n(x, p + 1);
    KnotVector::new(p, ends(0.0).chain(inner).chain(ends(1.0)).collect()).unwrap()
}

/// A straight row of `n` pieces along x at `y`.
fn row(n: usize, y: f64) -> NurbsCurve<3> {
    let points = (0..=n).map(|i| [i as f64 / n as f64, y, 0.0]).collect();
    NurbsCurve::new(even(1, n), points, None).unwrap()
}

/// The flat strip of `n` pieces along x, y from 0 to 1.
fn strip(n: usize) -> NurbsSurface<3> {
    let points = (0..=n)
        .flat_map(|i| [0.0, 1.0].map(|y| [i as f64 / n as f64, y, 0.0]))
        .collect();
    NurbsSurface::new(
        even(1, n),
        even(1, 1),
        Net::new(n + 1, 2, points).unwrap(),
        None,
    )
    .unwrap()
}

/// What `beside` finds of a fit over all of `[0, 1]` along u at `v`, on `grant` units; and the units spent.
fn ask(
    net: &NurbsSurface<3>,
    fit: &NurbsCurve<3>,
    v: f64,
    grant: u64,
    stop_after: Option<u64>,
) -> (Result<Option<NurbsCurve<3>>, Halt>, u64) {
    let (mut budget, stop, mut paid) = (Budget::new(grant), Stop::new(), 0);
    let mut pay = |units: u64| {
        stop.check().map_err(|_| Halt::Stopped)?;
        budget.charge(units).map_err(|_| Halt::Spent)?;
        paid += units;
        if stop_after.is_some_and(|k| paid >= k) {
            stop.set();
        }
        Ok(())
    };
    let ends = [Point2::new(0.0, v), Point2::new(1.0, v)];
    let got = beside(net, fit, ext(0.0, 1.0), ends, 1e-6, &mut pay);
    (got, paid)
}

/// A look that finds nothing costs one unit however long the fit or the net is; a line found costs its own
/// points, not the fit's; one unit short ends as spent, and a stop between two units as stopped.
#[test]
fn a_line_costs_what_is_read_of_the_net() {
    for n in [32, 32_768] {
        // a long fit on a small net: the strip's own two points a side
        let (got, units) = ask(&strip(1), &row(n, 0.0), 0.0, u64::MAX, None);
        assert_eq!((got.unwrap().unwrap().points().len(), units), (2, 2), "{n}");
        // a short fit on a long net, equal lengths, and a fit off the net
        for (net, fit) in [
            (strip(n), row(1, 0.0)),
            (strip(n), row(n, 0.0)),
            (strip(1), row(n, 0.25)),
            (strip(1), row(n, -0.25)),
        ] {
            assert_eq!(ask(&net, &fit, 0.0, u64::MAX, None), (Ok(None), 1), "{n}");
        }
        // four times as many pieces in the fit as in the net
        let (net, fit) = (strip(n), row(4 * n, 0.0));
        let (got, units) = ask(&net, &fit, 0.0, u64::MAX, None);
        assert_eq!(got, Ok(Some(net.iso(ParamAxis::V, 0.0).unwrap())), "{n}");
        assert_eq!(units, 1 + (n as u64 + 1).div_ceil(32));
        assert!(ask(&net, &fit, 0.0, units, None).0.is_ok());
        assert_eq!(ask(&net, &fit, 0.0, units - 1, None).0, Err(Halt::Spent));
        assert_eq!(ask(&net, &fit, 0.0, 0, None), (Err(Halt::Spent), 0));
        for k in [1, units / 2].into_iter().filter(|&k| k > 0) {
            let halted = ask(&net, &fit, 0.0, u64::MAX, Some(k));
            assert_eq!(halted, (Err(Halt::Stopped), k), "{n}");
        }
    }
}

/// On a curved rational net, along either parameter, on a side and inside, over all of the net and over a
/// part of it that ends in a piece and on a knot, and run either way: the points of the net there.
#[test]
fn a_line_is_the_nets_own_points() {
    let (ku, kv) = (even(3, 5), even(2, 4));
    let (rows, cols) = (ku.point_count(), kv.point_count());
    let at = |i: usize, j: usize| {
        let (x, y) = (i as f64, j as f64);
        [
            x + 0.1 * y,
            y - 0.05 * x * x,
            0.3 * x * y - 0.02 * x * x * x,
        ]
    };
    let grid = || (0..rows).flat_map(|i| (0..cols).map(move |j| (i, j)));
    let points = Net::new(rows, cols, grid().map(|(i, j)| at(i, j)).collect()).unwrap();
    let weights = grid()
        .map(|(i, j)| 1.0 + 0.1 * ((i + 2 * j) % 3) as f64)
        .collect();
    let weights = Net::new(rows, cols, weights).unwrap();
    for weights in [None, Some(weights)] {
        let net = NurbsSurface::new(ku.clone(), kv.clone(), points.clone(), weights).unwrap();
        for (axis, f, over) in [
            (ParamAxis::V, 0.0, ext(0.0, 1.0)),
            (ParamAxis::V, 1.0, ext(0.25, 0.8)),
            (ParamAxis::V, 0.4, ext(0.0, 0.5)),
            (ParamAxis::U, 0.0, ext(0.1, 1.0)),
            (ParamAxis::U, 0.55, ext(0.25, 0.5)),
        ] {
            let iso = net.iso(axis, f).unwrap();
            // a fit of many pieces: the line itself with knots put in
            let mut fit = iso.trimmed(over).unwrap();
            for i in 1..64 {
                let t = over.min() + over.length() * f64::from(i) / 64.0;
                fit = fit.insert_knot(t, 1).unwrap();
            }
            for back in [false, true] {
                let turned = |t: f64| if back { -t } else { t };
                let (fit, over) = if back {
                    (fit.reversed(), ext(-over.max(), -over.min()))
                } else {
                    (fit.clone(), over)
                };
                let ends = [over.min(), over.max()].map(|t| match axis {
                    ParamAxis::U => Point2::new(f, turned(t)),
                    ParamAxis::V => Point2::new(turned(t), f),
                });
                let mut free = |_: u64| Ok::<(), Halt>(());
                let line = beside(&net, &fit, over, ends, 1e-6, &mut free)
                    .unwrap()
                    .unwrap();
                assert_eq!(line.domain(), over);
                assert!(line.knots().len() < 20);
                for i in 0..=40 {
                    let t = (over.min() + over.length() * f64::from(i) / 40.0).min(over.max());
                    let p = line.point(t, Approach::Below).unwrap();
                    let q = iso.point(turned(t), Approach::Below).unwrap();
                    let off = (0..3).map(|k| (p[k] - q[k]).abs()).fold(0.0, f64::max);
                    assert!(off < 1e-13, "{axis:?} {f} {over:?} {back} at {t}: {off}");
                }
                // clamped: the first and the last control point are the line's ends
                let ends =
                    [over.min(), over.max()].map(|t| line.point(t, Approach::Below).unwrap());
                for (p, q) in [line.points()[0], line.points()[line.points().len() - 1]]
                    .iter()
                    .zip(ends)
                {
                    assert!((0..3).all(|k| (p[k] - q[k]).abs() < 1e-13));
                }
            }
        }
    }
}
