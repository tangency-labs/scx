// Written for solidcorex. Apache-2.0.
//! A net whose rim lies on a plane and that crosses the plane again a hair inside the rim
//! (PF7411; the wall of the pin's case `booleans/25632-square-spline-flare`): the wall leaves
//! its rim upwards, turns down and crosses the plane under the coincidence's depth. The answer
//! is the rim and the crossing, each where it is, not one contact between them.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Resolution};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::intersect;
use super::{frame, mm, points};

/// How near the branches are asked to the intersection.
const BAR: f64 = 5e-6;

/// The wall between `x = +-(4 - 3 v)` at `z = 4 - 3 v` and height
/// `y(v) = 0.006 v - 3.012 v^2 + 1.006 v^3`, at most 3.0e-6 before its root `t`.
fn wall() -> Surface {
    let column = [[4.0, 0.0], [3.0, 0.002], [2.0, -1.0], [1.0, -2.0]];
    let points = [1.0, -1.0]
        .into_iter()
        .flat_map(|s| column.map(|[r, y]| [s * r, y, r]))
        .collect();
    let ends = |degree: usize| {
        let knots = [0.0, 1.0].map(|k| vec![k; degree + 1]).concat();
        KnotVector::new(degree, knots).unwrap()
    };
    let net = Net::new(2, 4, points).unwrap();
    Surface::from(NurbsSurface::new(ends(1), ends(3), net, None).unwrap())
}

#[test]
fn a_wall_crossing_the_plane_beside_its_rim_answers_the_rim_and_the_crossing() {
    let wall = wall();
    let plane = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    let over = Extent2d::from_bounds(-10.0, -10.0, 10.0, 10.0).unwrap();
    let domain = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let t = (3.012 - f64::sqrt(3.012 * 3.012 - 4.0 * 1.006 * 0.006)) / 2.012;
    let traced = intersect(
        &plane,
        &over,
        &wall,
        &domain,
        [Accuracy::ZERO; 2],
        Resolution::new(mm(1e-5)).unwrap(),
        mm(BAR),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(traced.touches.is_empty() && traced.coincident.is_empty());
    assert_eq!(traced.branches.len(), 2);
    // The rim stands at z 4, the crossing at 4 - 3 t, 6.0e-3 inside it.
    let mut found = [false; 2];
    for p in points(&traced) {
        let at = [4.0, 4.0 - 3.0 * t].map(|z| (p.z - z).abs() <= BAR);
        assert!(at[0] || at[1], "{p:?}");
        assert!(p.y.abs() <= BAR, "{p:?}");
        found = [found[0] || at[0], found[1] || at[1]];
    }
    assert_eq!(found, [true; 2]);
}
