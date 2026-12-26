// Written for solidcorex. Apache-2.0.
//! A plane against a straight bevel whose rail lies on the plane at both ends of a span and
//! dips under it between (row PF7363). The section leaves the rail at the one knot and
//! comes back to it at the other: inside the bevel, on the rim at both its ends, each a
//! corner of the span's square. No sign at a corner shows it.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::Survey;
use super::super::field;
use super::super::traced::Branch;

/// The bevel's slope across it at `x`: it changes along the rail, so that the bevel is no
/// extrusion and no closed form takes it.
fn slope(x: f64) -> f64 {
    0.3 + 0.1 * x
}

const TOL: f64 = 1e-5;

/// The bevel over two units of `x`, `v` across it from `y = 0` to 1 at height
/// `slope(x) y - h(x)`: `h` has the Bernstein coefficients `row` over each unit.
fn bevel(row: [f64; 5]) -> (Surface, Extent2d) {
    let mut knots = vec![0.0; 5];
    knots.extend([1.0; 4]);
    knots.extend([2.0; 5]);
    let mut points = Vec::new();
    for (i, x) in (0..9_u8).map(|i| (usize::from(i), f64::from(i) / 4.0)) {
        let h = row[if i > 4 { i - 4 } else { i }];
        points.extend([[x, 0.0, -h], [x, 1.0, slope(x) - h]]);
    }
    let net = NurbsSurface::new(
        KnotVector::new(4, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        None,
    );
    let uv = Extent2d::from_bounds(0.0, 0.0, 2.0, 1.0).unwrap();
    (Surface::Nurbs(Arc::new(net.unwrap())), uv)
}

/// The branches' feet on the bevel, by the field route alone and by [`crate::intersect`]:
/// one row of `[x, y]` per branch, or the refusal.
fn feet(row: [f64; 5], plane_first: bool) -> [Result<Vec<Vec<[f64; 2]>>, String>; 2] {
    let (net, uv) = bevel(row);
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let wide = Extent2d::from_bounds(-30.0, -30.0, 30.0, 30.0).unwrap();
    let (a, ae, b, be) = if plane_first {
        (&plane, &wide, &net, &uv)
    } else {
        (&net, &uv, &plane, &wide)
    };
    let exact = [Accuracy::new(Length::from_mm(0.0)).unwrap(); 2];
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let survey = Survey::new(a, ae, b, be, exact, res, &mut budget, &stop).unwrap();
    let found = survey.candidates();
    let read = |branches: &[Branch]| -> Vec<Vec<[f64; 2]>> {
        branches
            .iter()
            .map(|b| {
                let on = &b.pcurves[usize::from(plane_first)];
                let d = b.curve.domain();
                (0..=512_u32)
                    .map(|k| on.point(d.min() + (d.max() - d.min()) * f64::from(k) / 512.0))
                    .map(|p| [p.x, p.y])
                    .collect()
            })
            .collect()
    };
    let field = field::trace(
        found,
        [a, b],
        [ae, be],
        found.floor(),
        TOL,
        &[],
        &mut budget,
        &stop,
    )
    .map_err(|e| format!("{e:?}"))
    .and_then(|t| {
        t.map(|t| read(&t.branches))
            .ok_or_else(|| "no field".to_owned())
    });
    let whole = crate::intersect(
        a,
        ae,
        b,
        be,
        exact,
        res,
        Length::from_mm(TOL),
        &mut budget,
        &stop,
    )
    .map_err(|e| format!("{e:?}"))
    .map(|t| match t {
        crate::Answer::Traced(t) => read(&t.branches),
        crate::Answer::Closed(c) => panic!("{c:?}"),
    });
    [field, whole]
}

/// The Bernstein polynomial of `row` at `t`.
fn dip(row: [f64; 5], t: f64) -> f64 {
    let mut w = row;
    for level in 1..5 {
        for k in 0..5 - level {
            w[k] = (1.0 - t) * w[k] + t * w[k + 1];
        }
    }
    w[0]
}

/// What of the section `y = h(x) / slope(x)` the branches `rows` lose or misplace, where it lies
/// further from the rail than an eighth of the coincidence.
fn wrong(row: [f64; 5], rows: &[Vec<[f64; 2]>]) -> Option<String> {
    let graph = |x: f64| dip(row, if x < 1.0 { x } else { x - 1.0 }) / slope(x);
    let off = rows
        .iter()
        .flatten()
        .find(|p| (p[1] - graph(p[0]).max(0.0)).abs() > TOL / slope(p[0]));
    if let Some(p) = off {
        return Some(format!("a point off the section: {p:?}"));
    }
    (0..=1000_u32)
        .map(|k| f64::from(k) / 500.0)
        .find(|&x| {
            graph(x) > 0.125 * TOL
                && !rows.iter().any(|r| {
                    let (a, b) = (r[0][0], r[512][0]);
                    a.min(b) <= x + 1e-6 && a.max(b) >= x - 1e-6
                })
        })
        .map(|x| format!("nothing at x = {x} of {} branches", rows.len()))
}

/// Dips from under the coincidence to a fifth of a millimetre, leaving the plane at the knots
/// to second order or at an angle, the rail at the knots on the plane or `1e-9` to either
/// side of it: no answer is without the section.
#[test]
fn a_rail_that_dips_between_two_knots_on_the_plane_never_loses_its_section() {
    let mut bad = Vec::new();
    for most in [6e-6, 1e-4, 1e-2, 0.2] {
        for off in [0.0, 1e-9, -1e-9] {
            for (name, row) in [
                ("tangent", [0.0, 0.0, 16.0 * most / 6.0, 0.0, 0.0]),
                ("at an angle", [0.0, most, 4.0 * most / 3.0, most, 0.0]),
            ] {
                let row = row.map(|h| h - off);
                for first in [false, true] {
                    let got = feet(row, first);
                    for (route, got) in ["field", "whole"].into_iter().zip(got) {
                        if let Ok(rows) = &got
                            && let Some(w) = wrong(row, rows)
                        {
                            bad.push(format!("{most:e} {off:e} {name} {first} {route}: {w}"));
                        }
                        // the shallowest may be refused, as a rail that near the plane is
                        if most > TOL
                            && let Err(e) = &got
                        {
                            bad.push(format!("{most:e} {off:e} {name} {first} {route}: {e}"));
                        }
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}
