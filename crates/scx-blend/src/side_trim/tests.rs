// Written for solidcorex. Apache-2.0.
//! What a foot's curve is shown to keep out of.

#![allow(clippy::unwrap_used)]

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::curve_stays_out;

/// The curve of degree 2 with poles `y` at x 0, -0.5 to -2 and `weights`, and whether it is shown to stay out of
/// the edge before its first point (`-y`) and of the face (`+x`), to `1e-5`.
fn out(y: [f64; 5], weights: Option<[f64; 5]>) -> bool {
    let knots = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let points: Vec<[f64; 3]> = (y.iter().zip([0.0, -0.5, -1.0, -1.5, -2.0]))
        .map(|(y, x)| [x, *y, 0.0])
        .collect();
    let knots = KnotVector::new(2, knots).unwrap();
    let curve = NurbsCurve::new(knots, points, weights.map(|w| w.to_vec())).unwrap();
    curve_stays_out(
        &Curve::Nurbs(curve.into()),
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::new(0.0, y[0], 0.0),
        [Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)],
        1e-5,
    )
}

/// A rational curve runs on its stored products over its weights, which are not its points where the products
/// round (t2's 1302Y): at u 0.5 the first of these comes back over the edge by 0.00024, among weights of a few
/// of the least numbers, and the second by 1.06e-5, far from the origin. Every pole of either is within 1e-5.
#[test]
fn a_rational_foot_is_held_by_its_stored_products() {
    let tiny = [1024, 1024, 1025, 1024, 1024].map(f64::from_bits);
    assert!(!out([0.25, 0.25, 0.25001, 0.375, 1.25], Some(tiny)));
    let far = 17_179_869_183.999_962;
    let y = [
        far,
        far,
        17_179_869_183.999_952,
        17_179_869_184.375,
        17_179_869_185.25,
    ];
    assert!(!out(y, Some([1.0, 1.0, 0.9, 1.0, 1.0])));
    // the same shape with nothing of that is shown to stay out, with weights and without
    let y = [0.25, 0.25, 0.25001, 0.375, 1.25];
    assert!(out(y, None));
    assert!(out(y, Some([1.0, 1.0, 0.9, 1.0, 1.0])));
    assert!(!out([0.25, 0.25, 0.2499, 0.375, 1.25], None));
}
