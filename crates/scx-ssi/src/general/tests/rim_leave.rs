// Written for solidcorex. Apache-2.0.
//! A cylinder against a ruled wall whose rim lies on it to a few `1e-8`, the wall's box
//! starting `1e-7` inside that rim (row PF2765, from a thickened sheet's rounded rim). Over
//! the rim's first span the rim bulges out of the cylinder by `2.25e-8`, so the field along
//! the box's side holds zeros and the trace settles them as a rim run; over the second the
//! rim bulges in, the wall is proved inside the cylinder there and the trace finds no zero.
//! The run's end at the knot, inside the cylinder's box, is where the crossing leaves the
//! wall's box across its side: on the rim, not loose (main refused it `Unresolved`, size 0).
//! The rim's tangent is not along the axis. The field path answers it itself; before, only
//! the march's fallback did (the weld's own march refused as well).

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::Point3;
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Cylinder, Surface};

use super::super::field;
use super::super::{Survey, intersect};
use super::frame;

const R: f64 = 50.0;
/// The wall's width: its far side is its rim scaled toward the axis to radius `R - T`.
const T: f64 = 0.03;
/// The angle and height the rim's helix starts at, and their rates along its parameter.
const THETA: f64 = 0.45;
const DTHETA: f64 = 1e-3;
const Z: f64 = -10.0;
const DZ: f64 = -0.04;
/// How far the inner control points of each span move off the cylinder (out on the first
/// span, in on the second).
const BULGE: f64 = 3e-8;

fn helix(u: f64) -> ([f64; 3], [f64; 3]) {
    let a = THETA + DTHETA * u;
    let p = [R * fmath::cos(a), R * fmath::sin(a), Z + DZ * u];
    let d = [-R * DTHETA * fmath::sin(a), R * DTHETA * fmath::cos(a), DZ];
    (p, d)
}

/// `p` moved by `by` along the radius through it.
fn radial(p: [f64; 3], by: f64) -> [f64; 3] {
    let r = fmath::hypot(p[0], p[1]);
    [p[0] * (r + by) / r, p[1] * (r + by) / r, p[2]]
}

/// The wall: two cubic spans of the helix (each its Hermite cubic, the inner control points
/// moved by the bulge), ruled to the rim scaled toward the axis.
fn wall() -> Surface {
    let mut rim = Vec::new();
    for (span, by) in [(0.0, BULGE), (1.0, -BULGE)] {
        let (p0, d0) = helix(span);
        let (p1, d1) = helix(span + 1.0);
        let b1 = std::array::from_fn(|i| p0[i] + d0[i] / 3.0);
        let b2 = std::array::from_fn(|i| p1[i] - d1[i] / 3.0);
        if span == 0.0 {
            rim.push(p0);
        }
        rim.extend([radial(b1, by), radial(b2, by), p1]);
    }
    let mut points = Vec::new();
    for p in &rim {
        let s = (R - T) / R;
        points.extend([*p, [p[0] * s, p[1] * s, p[2]]]);
    }
    let made = (|| {
        let u = KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        )
        .ok()?;
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?;
        NurbsSurface::new(u, v, Net::new(rim.len(), 2, points).ok()?, None).ok()
    })();
    let Some(n) = made else {
        panic!("the wall is made")
    };
    Surface::Nurbs(Arc::new(n))
}

#[test]
fn a_rim_run_ending_where_the_wall_turns_inside_the_cylinder_leaves_the_box() {
    let c = Cylinder::new(
        frame([0.0, 0.0, 15.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(R),
        Sense::Reversed,
    )
    .unwrap();
    // The cylinder's box: the rim's feet, widened.
    let feet: Vec<_> = (0..=8)
        .map(|i| {
            let (p, _) = helix(f64::from(i) / 4.0);
            c.invert(Point3::new(p[0], p[1], p[2]), None).into_foot().at
        })
        .collect();
    let Some(h) = Extent2d::hull(feet) else {
        panic!("the feet")
    };
    let ae = Extent2d::from_bounds(
        h.x_min() - 1e-3,
        h.y_min() - 1e-3,
        h.x_max() + 1e-3,
        h.y_max() + 1e-3,
    );
    let be = Extent2d::from_bounds(0.0, 1e-7, 2.0, 1.0);
    let (Some(ae), Some(be)) = (ae, be) else {
        panic!("the boxes")
    };
    let (a, b) = (Surface::Cylinder(c), wall());
    let acc = Accuracy::new(Length::from_mm(5.6e-7)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let t = intersect(
        &a,
        &ae,
        &b,
        &be,
        [acc, acc],
        res,
        Length::from_mm(6.25e-7),
        &mut budget,
        &stop,
    )
    .unwrap();
    assert!(!t.branches.is_empty());
    let survey = Survey::new(&a, &ae, &b, &be, [acc, acc], res, &mut budget, &stop).unwrap();
    let found = survey.candidates();
    let f = field::trace(
        found,
        [&a, &b],
        [&ae, &be],
        found.floor(),
        6.25e-7,
        &mut budget,
        &stop,
    )
    .unwrap_or_else(|e| panic!("the field path: {e:?}"));
    assert!(f.is_some_and(|f| f.branches.len() == 1));
    for br in &t.branches {
        let d = br.curve.domain();
        for i in 0..=50 {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 50.0;
            let p = br.curve.point(s, Approach::Above).unwrap();
            let r = fmath::hypot(p[0], p[1]);
            assert!((r - R).abs() <= 1e-5, "{p:?} off the cylinder");
            let q = Point3::new(p[0], p[1], p[2]);
            let foot = b
                .invert(q, None, Some(&be), &mut budget, &stop)
                .unwrap()
                .into_foot();
            assert!(
                foot.distance <= 1e-5,
                "{p:?} {} off the wall",
                foot.distance
            );
        }
    }
}
