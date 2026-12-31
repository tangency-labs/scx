// Written for solidcorex. Apache-2.0.
//! [`interpolate_level`] takes its knots in any order, and one given twice (row PF12341).

#![allow(clippy::unwrap_used)]

use scx_nurbs::KnotVector;
use scx_nurbs_surface::fit::{interpolate_level, interpolate_on};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

/// The net through a bent sheet at ten places along `u`, its inner knots 1 and 2 taken three
/// times, fitted level across `lu`.
fn fitted(lu: &[f64]) -> NurbsSurface<3> {
    let (ku, kv, u) = knots();
    interpolate_level(
        &grid(&u),
        [&ku, &kv],
        [&u, &[0.0, 1.0]],
        &[lu.to_vec(), vec![]],
    )
    .unwrap()
}

fn knots() -> (KnotVector, KnotVector, Vec<f64>) {
    let ku = [0., 0., 0., 0., 1., 1., 1., 2., 2., 2., 3., 3., 3., 3.];
    let u = (0..10).map(|i| f64::from(i) / 3.0).collect();
    (
        KnotVector::new(3, ku.to_vec()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        u,
    )
}

fn grid(u: &[f64]) -> Net<[f64; 3]> {
    let row = |&u: &f64| [0.0, 1.0].map(|v| [u, v, u * u * u * u]);
    Net::new(u.len(), 2, u.iter().flat_map(row).collect()).unwrap()
}

#[test]
fn the_knots_fitted_level_come_in_any_order_and_more_than_once() {
    let both = fitted(&[1.0, 2.0]);
    for lu in [&[2.0, 1.0][..], &[1.0, 1.0, 2.0], &[2.0, 1.0, 2.0]] {
        assert_eq!(fitted(lu), both, "{lu:?}");
    }
    assert_eq!(fitted(&[1.0, 1.0]), fitted(&[1.0]));
    assert_ne!(fitted(&[1.0]), both);
    // `level_lines` answers in the order it is asked in, and its answer goes in as it comes out
    let (ku, kv, u) = knots();
    let flat = u.iter().flat_map(|&u| [[u, 0.0, 0.0], [u, 1.0, 0.0]]);
    let flat = Net::new(u.len(), 2, flat.collect()).unwrap();
    let net = interpolate_on(&flat, &ku, &kv, &u, &[0.0, 1.0]).unwrap();
    let seen = net.level_lines(ParamAxis::U, &[2.0, 1.0], &mut |_| Ok::<_, ()>(()));
    let seen = seen.unwrap();
    assert_eq!(seen, [2.0, 1.0]);
    interpolate_level(&flat, [&ku, &kv], [&u, &[0.0, 1.0]], &[seen, vec![]]).unwrap();
}

/// No knot, one at an end, or one that is no number changes nothing.
#[test]
fn what_is_no_inner_knot_leaves_the_fit_alone() {
    let plain = fitted(&[]);
    for stray in [0.0, 3.0, 1.5, -4.0, 9.0, f64::NAN] {
        assert_eq!(fitted(&[stray]), plain, "{stray}");
    }
}
