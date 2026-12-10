// Written for solidcorex. Apache-2.0.
//! A revolution reaching its axis at a pole against a plane through the axis, and against a
//! NURBS face across the plane of its end meridian (row PF2641: a bent sweep's stretch and
//! the bend's side wall). Both answered in closed form, the turned generator, where the net
//! of the revolution collapses at the pole.
//!
//! The revolution is a cone: the line from the apex `(0, 0, 1)` on the `z` axis out to
//! `(0, 2, 0)`, turned about `z` (the generator at `+y` where `u = 0`, at `-x` a quarter turn
//! on), its points those with `z = 1 - r / 2`. Truth is that equation and the other surface's
//! own: every answer's curve lies on both, and covers the meridian it must.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

mod common;

use common::*;
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_ssi::analytic::{self, Contact, Intersection, IntersectionCurve};
use scx_surface::{Closed, Plane, Procedural, Revolution, Surface};

const TOL: f64 = 1e-7;

fn cone() -> Surface {
    let g: Curve = Line::new(Point3::new(0.0, 0.0, 1.0), Vec3::new(0.0, 2.0, -1.0))
        .unwrap()
        .into();
    let r = Revolution::new(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

fn on_cone(p: Point3) -> bool {
    (p.z - (1.0 - 0.5 * (p.x * p.x + p.y * p.y).sqrt())).abs() <= TOL
}

fn turn(u0: f64, u1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, 0.0, u1, 1.0).unwrap()
}

fn ask(a: &Surface, ae: &Extent2d, b: &Surface, be: &Extent2d) -> Vec<IntersectionCurve> {
    let res = Resolution::new(Length::from_mm(TOL)).unwrap();
    let acc = Accuracy::new(Length::from_mm(TOL)).unwrap();
    match analytic::intersect(a, ae, b, be, [acc, acc], res) {
        Closed::Solved(Intersection::Pieces { curves, .. }) => curves,
        x => panic!("{x:?}"),
    }
}

/// Every curve on the cone and on `other`, and one of them along the meridian at `side`
/// (a unit square to the axis) from the apex out.
fn along(curves: &[IntersectionCurve], other: impl Fn(Point3) -> bool, sides: &[Vec3]) {
    assert_eq!(curves.len(), sides.len(), "{curves:?}");
    for c in curves {
        for k in 0..=8 {
            let t = c.span.min() + c.span.length() * f64::from(k) / 8.0;
            let p = c.curve.point(t);
            assert!(on_cone(p) && other(p), "{p:?}");
        }
    }
    for &side in sides {
        let far = Point3::ORIGIN + side * 2.0;
        let apex = Point3::new(0.0, 0.0, 1.0);
        assert!(
            curves.iter().any(|c| {
                let ends = [c.curve.point(c.span.min()), c.curve.point(c.span.max())];
                ends.iter().any(|e| (*e - far).length() <= TOL)
                    && ends.iter().any(|e| (*e - apex).length() <= TOL)
            }),
            "{side:?}: {curves:?}"
        );
    }
}

/// The plane `x = 0`, holding the axis: the generator turned to `+y` and to `-y`, each where
/// the face turns through it.
fn yz() -> (Surface, Extent2d) {
    let p = Plane::new(frame(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    ));
    (
        Surface::Plane(p),
        Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap(),
    )
}

#[test]
fn a_plane_through_the_axis_cuts_the_turned_generators() {
    let (p, pe) = yz();
    let in_plane = |q: Point3| q.x.abs() <= TOL;
    let (y, minus_y) = (Vec3::new(0.0, 1.0, 0.0), Vec3::new(0.0, -1.0, 0.0));
    let whole = ask(&cone(), &turn(0.0, 1.0), &p, &pe);
    along(&whole, in_plane, &[y, minus_y]);
    assert!(whole.iter().all(|c| c.contact == Contact::Transversal));
    // The plane first: the same pieces.
    along(
        &ask(&p, &pe, &cone(), &turn(0.0, 1.0)),
        in_plane,
        &[y, minus_y],
    );
    // A face over a third of a turn holds the `+y` meridian only.
    along(&ask(&cone(), &turn(0.0, 0.3), &p, &pe), in_plane, &[y]);
}

/// The bilinear patch over `x` in `0..1` and `y` in `0..2` with heights `z` at its corners
/// (`[x = 0, y = 0]`, `[0, 2]`, `[1, 0]`, `[1, 2]`): a plane piece on the side `x >= 0`.
fn patch(z: [f64; 4]) -> (Surface, Extent2d) {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, z[0]],
        [0.0, 2.0, z[1]],
        [1.0, 0.0, z[2]],
        [1.0, 2.0, z[3]],
    ];
    let net = Net::new(2, 2, points).unwrap();
    let s = NurbsSurface::new(knots.clone(), knots, net, None).unwrap();
    (
        Surface::Nurbs(Arc::new(s)),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

/// The face over the first quarter turn lies on the side `x <= 0` of its start plane `x = 0`;
/// a patch on the side `x >= 0` holding the `+y` meridian meets it only there: tangent where
/// the patch is the cone's tangent plane along it (`z = 1 - y / 2`), crossing where it tilts
/// up across it (`z = 1 - y / 2 + x`).
#[test]
fn a_patch_across_the_end_plane_meets_the_end_meridian() {
    let y = Vec3::new(0.0, 1.0, 0.0);
    for (z, contact) in [
        ([1.0, 0.0, 1.0, 0.0], Contact::Tangent),
        ([1.0, 0.0, 2.0, 1.0], Contact::Transversal),
    ] {
        let (n, ne) = patch(z);
        let on = |q: Point3| {
            (q.z - (z[0] + (z[1] - z[0]) * q.y / 2.0 + (z[2] - z[0]) * q.x)).abs() <= TOL
        };
        for (a, ae, b, be) in [
            (&cone(), &turn(0.0, 0.25), &n, &ne),
            (&n, &ne, &cone(), &turn(0.0, 0.25)),
        ] {
            let got = ask(a, ae, b, be);
            along(&got, on, &[y]);
            assert!(got.iter().all(|c| c.contact == contact), "{got:?}");
        }
    }
}
