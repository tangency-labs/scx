// Written for solidcorex. Apache-2.0.
//! The enclosures of an extruded wall hold its generator as that is stored, its numerators `w P`
//! rounded (row PF9132). The truth is in rationals.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::powi;
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Extrusion, Procedural, Surface};
use scx_testkit::Rat;
use scx_testkit::nurbs as tk;

fn holds(b: Vec3<Ivl>, x: &[Rat; 3]) -> bool {
    let at = |x: f64| Rat::from_f64(x).unwrap();
    [b.x, b.y, b.z]
        .iter()
        .zip(x)
        .all(|(b, x)| b.is_finite() && at(b.lo) <= *x && *x <= at(b.hi))
}

/// A rational quadratic a millimetre long, 7e5 mm out, extruded along z: the wall's box and its
/// jet hold the exact point and partial along the generator at the ends and middle of 16 ranges.
/// The wall reads the generator's interval jet.
#[test]
fn an_extruded_walls_boxes_hold_its_stored_generator() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let (x, y) = (712_300.3, 391_000.1);
    let points = vec![[x, y, 0.0], [x + 0.5, y + 0.1, 0.0], [x + 1.0, y, 0.0]];
    let c = NurbsCurve::new(knots, points, Some(vec![0.7, 1.17, 0.9])).unwrap();
    let (h, w) = (c.weighted_points().unwrap(), c.weights().unwrap());
    let stored = tk::Curve::from_homogeneous(2, c.knots(), h, w).unwrap();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    let wall = Extrusion::new(&Curve::Nurbs(Arc::new(c.clone())), unit, Vec3::Z, unit).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(wall).unwrap()));
    for i in 0..8 {
        let (a, b) = (f64::from(i) / 8.0, f64::from(i + 1) / 8.0);
        for (a, b) in [(a, b), (a, a + 1.0 / 1024.0)] {
            let uv = Extent2d::from_bounds(a, 0.0, b, 0.0).unwrap();
            let j = s.swept_jet_over(uv).unwrap();
            let bx = s.box_over(uv).unwrap();
            let (lo, hi) = (bx.min(), bx.max());
            let bx = Vec3::new(
                Ivl::new(lo.x, hi.x),
                Ivl::new(lo.y, hi.y),
                Ivl::new(lo.z, hi.z),
            );
            for u in [a, a + (b - a) / 2.0, b] {
                let at = stored.derivs(u, tk::Side::Above, 1).unwrap();
                assert!(holds(j.p, &at[0].exact) && holds(bx, &at[0].exact), "{u}");
                assert!(holds(j.su, &at[1].exact), "{u}: {:?}", j.su);
            }
        }
    }
}

/// The same wall over a generator scaled eight times, whose control points and numerators have
/// drifted apart: the wall's jet reads the generator's interval jet, over a span short enough to
/// magnify the drift (row PF9132).
#[test]
fn a_wall_over_a_generator_scaled_again_and_again_keeps_its_partial() {
    let a = powi(2.0, -40);
    let knots = KnotVector::new(1, vec![0.0, 0.0, a, a]).unwrap();
    let points = vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
    let c = NurbsCurve::new(knots, points, Some(vec![1.0, 0.7])).unwrap();
    let c = (0..8).fold(c, |c, _| c.scaled([1.0 + f64::EPSILON, 1.0, 1.0]).unwrap());
    let (h, w) = (c.weighted_points().unwrap(), c.weights().unwrap());
    let stored = tk::Curve::from_homogeneous(1, c.knots(), h, w).unwrap();
    let (along, up) = (
        Extent1d::new(0.0, a).unwrap(),
        Extent1d::new(0.0, 1.0).unwrap(),
    );
    let wall = Extrusion::new(&Curve::Nurbs(Arc::new(c.clone())), along, Vec3::Z, up).unwrap();
    let s = Surface::Procedural(Arc::new(Procedural::new(wall).unwrap()));
    let (lo, hi) = (0.25 * a, 0.26 * a);
    let j = s
        .swept_jet_over(Extent2d::from_bounds(lo, 0.0, hi, 0.0).unwrap())
        .unwrap();
    for u in [lo, 0.5 * lo + 0.5 * hi, hi] {
        let at = stored.derivs(u, tk::Side::Above, 1).unwrap();
        assert!(holds(j.p, &at[0].exact), "{u}: {:?}", j.p);
        assert!(
            holds(j.su, &at[1].exact),
            "{u}: {:?}, {:?}",
            j.su,
            at[1].rounded
        );
    }
}
