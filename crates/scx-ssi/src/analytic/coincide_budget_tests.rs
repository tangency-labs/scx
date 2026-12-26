// Written for solidcorex. Apache-2.0.
//! The decision site `CoincideBudget` ([`super::intersect_lens_under`], row PF4645): a bilinear
//! saddle net of 75 by 75 pieces and the same surface with a knot inserted in each `u` span
//! (150 by 75 pieces, so Stage 0's structural shortcut does not answer): 16875 pieces between
//! them, past the pin's 16384 units of exact work before the first cell is restricted. Under
//! Prove the pair is certified one surface; under Sample it is not (the pin's boolean then
//! reads it by its tolerance checks), and the decision carries the site's mark.

use std::sync::Arc;

use scx_num::cert::Proofs;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Closed, Surface};

use super::{Beyond, Intersection, Rims, ThinLens, intersect_lens_under};

const SPANS: u32 = 75;

/// The saddle's row at `x`, a pole every unit in `y`: `z = (x^2 - y^2) / 64`, exact.
fn row(x: f64) -> Vec<[f64; 3]> {
    (0..=SPANS)
        .map(|j| {
            let y = f64::from(j);
            [x, y, (x * x - y * y) / 64.0]
        })
        .collect()
}

/// A degree-one knot vector through `breaks`, its ends doubled.
fn knots(mut breaks: Vec<f64>) -> KnotVector {
    breaks.insert(0, 0.0);
    breaks.push(f64::from(SPANS));
    KnotVector::new(1, breaks).unwrap()
}

/// The net of `rows`, one per `u` break in `u`, over its whole domain.
fn net(u: Vec<f64>, rows: &[Vec<[f64; 3]>]) -> (Surface, Extent2d) {
    let s = NurbsSurface::new(
        knots(u),
        knots((0..=SPANS).map(f64::from).collect()),
        Net::new(rows.len(), (SPANS + 1) as usize, rows.concat()).unwrap(),
        None,
    )
    .unwrap();
    let end = f64::from(SPANS);
    (
        Surface::Nurbs(Arc::new(s)),
        Extent2d::from_bounds(0.0, 0.0, end, end).unwrap(),
    )
}

/// The saddle on unit spans, and the same with a knot in the middle of each `u` span (the
/// inserted row the mean of its neighbours, exact in binary).
fn pair() -> [(Surface, Extent2d); 2] {
    let u: Vec<f64> = (0..=SPANS).map(f64::from).collect();
    let rows: Vec<_> = u.iter().map(|&x| row(x)).collect();
    let mut fine_u = vec![0.0];
    let mut fine_rows = vec![row(0.0)];
    for (w, x) in rows.windows(2).zip(&u[1..]) {
        let [p, q] = w else { unreachable!() };
        let mid = p
            .iter()
            .zip(q)
            .map(|(p, q)| {
                [
                    0.5 * (p[0] + q[0]),
                    0.5 * (p[1] + q[1]),
                    0.5 * (p[2] + q[2]),
                ]
            })
            .collect();
        fine_u.extend([x - 0.5, *x]);
        fine_rows.extend([mid, q.clone()]);
    }
    [net(u, &rows), net(fine_u, &fine_rows)]
}

fn under(proofs: Proofs) -> (bool, bool) {
    let [(a, ae), (b, be)] = pair();
    let acc = Accuracy::new(Length::from_mm(1e-6)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let mut marked = false;
    let closed = intersect_lens_under(
        proofs,
        &a,
        &ae,
        &b,
        &be,
        [acc, acc],
        res,
        Rims::default(),
        ThinLens::Touch,
        Beyond::default(),
    )
    .settle_with(|_| marked = true);
    let one = matches!(closed, Closed::Solved(Intersection::Coincident(_)));
    (one, marked)
}

#[test]
fn a_coincidence_past_the_budget_is_read_by_the_general_method_under_sample() {
    assert_eq!(under(Proofs::Prove), (true, false));
    assert_eq!(under(Proofs::Sample), (false, true));
}
