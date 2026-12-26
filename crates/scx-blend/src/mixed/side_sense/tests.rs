// Written for solidcorex. Apache-2.0.
use std::sync::Arc;

use scx_curve::Line2;
use scx_num::frame::Frame;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::Net;
use scx_surface::Plane;

use super::*;
use crate::mixed::MixedError;

/// `S = (u (1 - w), w, 0)`, `w = a(u) v + (1 - a(u)) v^2` for the quadratic `a` with the
/// powers' coefficients `a`: one net on the unit square, its point side `v = 1`. Its Jacobian
/// is `(1 - w) w_v`, which on `v = 0` is `a(u)`.
fn plane_patch(a: [f64; 3]) -> NurbsSurface<3> {
    // the powers u^i v^j of x and of y
    let mut x = [[0.0; 3]; 4];
    let mut y = [[0.0; 3]; 4];
    x[1][0] = 1.0;
    for (i, a) in a.into_iter().enumerate() {
        let rest = if i == 0 { 1.0 - a } else { -a };
        y[i][1] = a;
        y[i][2] = rest;
        x[i + 1][1] = -a;
        x[i + 1][2] = -rest;
    }
    // a power's Bernstein coefficients: C(i, k) / C(n, k)
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..3 {
            let at = |c: &[[f64; 3]; 4]| {
                let mut sum = 0.0;
                for (k, row) in c.iter().enumerate().take(i + 1) {
                    for (l, c) in row.iter().enumerate().take(j + 1) {
                        sum += c * choose(i, k) / choose(3, k) * choose(j, l) / choose(2, l);
                    }
                }
                sum
            };
            points.push([at(&x), at(&y), 0.0]);
        }
    }
    let knots = |p: usize| {
        let mut k = vec![0.0; p + 1];
        k.extend(vec![1.0; p + 1]);
        KnotVector::new(p, k).unwrap()
    };
    NurbsSurface::new(knots(3), knots(2), Net::new(4, 3, points).unwrap(), None).unwrap()
}

fn read(net: &NurbsSurface<3>) -> Result<(), CornerError> {
    let plane = Arc::new(Surface::Plane(Plane::new(Frame::WORLD)));
    let along = Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap());
    let side = || Some((plane.clone(), along.clone()));
    let on = [side(), None, side(), side()];
    one_sense(net, &on, &mut Budget::unlimited(), &Stop::new())
}

fn step(r: Result<(), CornerError>) -> Option<ThreeTwoStep> {
    match r {
        Err(CornerError::Mixed(MixedError::ThreeTwo { step })) => Some(step),
        Err(e) => panic!("{e:?}"),
        Ok(()) => None,
    }
}

#[test]
fn the_patch_is_the_one_its_formula_gives() {
    let s = Surface::Nurbs(Arc::new(plane_patch([1.0, -3.96, 3.96])));
    for (u, v) in [(0.5, 0.25), (0.2, 0.9), (0.875, 0.5)] {
        let a = 1.0 - 3.96 * u * (1.0 - u);
        let w = a * v + (1.0 - a) * v * v;
        let p = Point3::new(u * (1.0 - w), w, 0.0);
        assert!(s.point(Point2::new(u, v)).distance(p) < 1e-14);
    }
}

/// `a = 1 - 3.96 u (1 - u)` falls to a hundredth of its largest and never to zero: the patch
/// covers its triangle once.
#[test]
fn a_rate_that_varies_a_hundredfold_is_no_fold() {
    assert_eq!(step(read(&plane_patch([1.0, -3.96, 3.96]))), None);
}

/// `a = (u - 3/8)^2 - 1/1024` is negative within 1/32 of 3/8 alone, where none of the
/// quarter points lies. The same dip a 64th wide, about 0.3, is off the even points too.
#[test]
fn a_narrow_turn_between_the_quarter_points_is_a_fold() {
    let dip = |at: f64, half: f64| plane_patch([at * at - half * half, -2.0 * at, 1.0]);
    for net in [dip(0.375, 1.0 / 32.0), dip(0.3, 1.0 / 128.0)] {
        assert_eq!(step(read(&net)), Some(ThreeTwoStep::Folded { side: 0 }));
    }
}

/// `a = (u - 0.3)^2` touches zero and shows no other sense: undecided, not a fold.
#[test]
fn a_rate_that_touches_zero_is_undecided() {
    assert_eq!(
        step(read(&plane_patch([0.09, -0.6, 1.0]))),
        Some(ThreeTwoStep::SenseUndecided { side: 0 })
    );
}
