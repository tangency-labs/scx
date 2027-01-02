// Written for solidcorex. Apache-2.0.
//! A flat net run on over a face beside it: proved on the two surfaces as they are, and refused
//! where the net leaves the face past its old end, however little.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use crate::error::SurfaceError;
use crate::{Plane, Surface};

/// Three times 64 ulps of 30 mm: the records' rounding the blend asks for.
const WITHIN: f64 = 3.0 * 64.0 * f64::EPSILON * 30.0;

fn uv(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The bilinear net on the corners `at(0, 0)`, `at(0, 1)`, `at(1, 0)`, `at(1, 1)`.
fn bilinear(at: [[f64; 3]; 4]) -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(k(), k(), Net::new(2, 2, at.to_vec()).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The point `x` along and `y` across a plane leaning on every axis, 20 mm from the origin.
fn at(x: f64, y: f64) -> [f64; 3] {
    let (a, b) = ([0.6, 0.64, 0.48], [-0.8, 0.48, 0.36]);
    [0, 1, 2].map(|k| [11.0, -13.0, 10.0][k] + a[k] * x + b[k] * y)
}

/// The leaning plane over `x` and `y`, its parameters 0 to 1 along them.
fn flat(x: [f64; 2], y: [f64; 2]) -> Surface {
    bilinear([
        at(x[0], y[0]),
        at(x[0], y[1]),
        at(x[1], y[0]),
        at(x[1], y[1]),
    ])
}

fn along(s: &Surface, o: &Surface, region: &Extent2d) -> Option<f64> {
    s.continued_along(o, region, WITHIN, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .map(|c| c.apart)
}

#[test]
fn a_flat_net_is_run_on_over_the_face_beside_it() {
    let wall = flat([0.0, 10.0], [0.0, 4.0]);
    // a cap 0.23 wide past its end; the same on parameters the other way round both ways (the
    // side out is the same); and one that reaches back over the wall
    for cap in [
        flat([10.0, 10.23], [0.5, 3.0]),
        flat([10.23, 10.0], [3.0, 0.5]),
        flat([9.0, 10.23], [0.0, 4.0]),
    ] {
        let got = along(&wall, &cap, &uv(0.0, 0.0, 1.0, 1.0)).unwrap();
        assert!(got <= WITHIN, "{got}");
    }
    // a cap on a plane's own record, and a net's face taken by a plane
    let f = Frame::new(
        Point3::new(11.0, -13.0, 10.0),
        Vec3::new(0.6, 0.64, 0.48).cross(Vec3::new(-0.8, 0.48, 0.36)),
        Vec3::new(0.6, 0.64, 0.48),
    )
    .unwrap();
    let plane = Surface::Plane(Plane::new(f));
    assert!(along(&wall, &plane, &uv(10.0, 0.5, 10.23, 3.0)).is_some());
    assert!(along(&plane, &wall, &uv(0.0, 0.0, 1.0, 1.0)).is_some());
}

/// The surface that comes back holds the region, on the parameters it had.
#[test]
fn the_grown_net_keeps_its_parameters_and_holds_the_cap() {
    let wall = flat([0.0, 10.0], [0.0, 4.0]);
    let cap = flat([10.0, 10.23], [0.5, 3.0]);
    let got = wall
        .continued_along(
            &cap,
            &uv(0.0, 0.0, 1.0, 1.0),
            WITHIN,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .unwrap()
        .surface;
    let d = got.domain();
    assert!(d.u.holds(1.023) && d.u.holds(0.0), "{d:?}");
    for (x, y) in [(0.0, 0.0), (10.0, 4.0), (10.23, 0.5), (10.23, 3.0)] {
        let p = at(x, y);
        let q = got.point(scx_num::vector2d::Point2::new(x / 10.0, y / 4.0));
        assert!((q - Point3::new(p[0], p[1], p[2])).length() <= WITHIN);
    }
}

#[test]
fn a_face_that_faces_the_other_way_or_stands_off_is_not_taken() {
    let wall = flat([0.0, 10.0], [0.0, 4.0]);
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    // one direction turned round: the other side out
    let turned = flat([10.23, 10.0], [0.5, 3.0]);
    assert_eq!(along(&wall, &turned, &whole), None);
    // asked for a face turned against the wall, it is the turned one that is taken
    let against = |o: &Surface| {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        wall.continued_facing(o, &whole, Sense::Reversed, WITHIN, budget, stop)
            .unwrap()
    };
    assert!(against(&turned).is_some());
    assert_eq!(against(&flat([10.0, 10.23], [0.5, 3.0])), None);
    // tilted by 2e-11 over its own width: past the records' rounding at its far end only
    let mut far = at(10.23, 3.0);
    far[2] += 2e-11;
    let tilted = bilinear([at(10.0, 0.5), at(10.0, 3.0), at(10.23, 0.5), far]);
    assert_eq!(along(&wall, &tilted, &whole), None);
}

/// A net flat over `x` in 0 to 10 with a further span, 10 to 12, that leaves the plane by up to
/// `bend / 4` in its middle and is back on it all round that span: every side of a cap on that
/// span lies on it, and only its inside shows the bend.
#[test]
fn a_bend_past_the_trim_under_the_cap_keeps_them_apart() {
    let net = |bend: f64| {
        let xs = [0.0, 5.0, 10.0, 11.0, 12.0];
        let ys = [0.0, 2.0, 4.0];
        let normal = [0.0, -0.6, 0.8];
        let mut points = Vec::new();
        for (i, x) in xs.iter().enumerate() {
            for (j, y) in ys.iter().enumerate() {
                let by = if (i, j) == (3, 1) { bend } else { 0.0 };
                let p = at(*x, *y);
                points.push([0, 1, 2].map(|k| p[k] + by * normal[k]));
            }
        }
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 10.0, 10.0, 12.0, 12.0, 12.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 4.0, 4.0, 4.0]).unwrap();
        let n = NurbsSurface::new(u, v, Net::new(5, 3, points).unwrap(), None).unwrap();
        Surface::Nurbs(Arc::new(n))
    };
    let cap = flat([10.0, 12.0], [0.0, 4.0]);
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    assert!(along(&net(0.0), &cap, &whole).is_some());
    for bend in [1e-7, 1e-10] {
        assert_eq!(along(&net(bend), &cap, &whole), None, "{bend}");
        assert_eq!(along(&cap, &net(bend), &uv(10.0, 0.0, 12.0, 4.0)), None);
    }
}

/// A flat net that turns back on itself past its end, but only away from the cap: over its far
/// half `x = u - a u^2 / 2` with `a` from 0 to `bend`, so at 0.95 `x` turns at `u = 1 / 0.95`
/// there.
fn turning(bend: f64) -> Surface {
    let row = |x: f64| [0.0, 0.5, 1.0].map(|y| [x, y, 1.0]);
    let mut points = [row(0.0), row(0.5), row(1.0)].concat();
    points[8][0] = 1.0 - 0.5 * bend;
    let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let n = NurbsSurface::new(u, v, Net::new(3, 3, points).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// A cap on the near half of [`turning`]'s net, where `x = u`, from its end at 1 to `to`.
fn beside_the_turn(to: f64) -> Surface {
    bilinear([
        [1.0, 0.0, 1.0],
        [1.0, 0.4, 1.0],
        [to, 0.0, 1.0],
        [to, 0.4, 1.0],
    ])
}

/// The cap is no more than a rounding from the net wherever it goes: it is the fold alone that
/// keeps them apart, and a cap that ends before it is taken.
#[test]
fn a_cap_on_a_net_that_folds_beside_it_is_not_taken() {
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    assert!(along(&turning(0.0), &beside_the_turn(1.25), &whole).is_some());
    assert!(along(&turning(0.95), &beside_the_turn(1.02), &whole).is_some());
    assert_eq!(along(&turning(0.95), &beside_the_turn(1.25), &whole), None);
}

/// The distance is measured before the fold is looked for, so its boxes are paid for on a net that
/// folds too: with one unit less, or a stop, that is what comes out, and not that the net folds.
#[test]
fn the_distance_from_a_net_that_folds_is_paid_for() {
    let whole = uv(0.0, 0.0, 1.0, 1.0);
    let (net, cap) = (turning(0.95), beside_the_turn(1.25));
    let run =
        |budget: &mut Budget, stop: &Stop| net.continued_along(&cap, &whole, WITHIN, budget, stop);
    let mut all = Budget::new(1 << 20);
    assert_eq!(run(&mut all, &Stop::new()), Ok(None));
    // the last unit is a box's: the foot alone takes fewer
    let mut foot = Budget::new(1 << 20);
    net.map_from(&cap, whole.evaluate(0.5, 0.5), &mut foot, &Stop::new())
        .unwrap()
        .unwrap();
    assert!(foot.used() < all.used());
    assert_eq!(run(&mut Budget::new(all.used()), &Stop::new()), Ok(None));
    let short = run(&mut Budget::new(all.used() - 1), &Stop::new());
    assert!(
        matches!(short, Err(SurfaceError::Exhausted(_))),
        "{short:?}"
    );
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run(&mut Budget::unlimited(), &stop),
        Err(SurfaceError::Stopped)
    );
}

/// A net run on over one face and then over the next, the two as wide to a rounding: the second
/// asks no more of the sides the first widened, and is proved as the first is.
#[test]
fn a_net_run_on_once_runs_on_again() {
    let strip = |x: f64| {
        bilinear([
            [x, 0.0, 1.0],
            [x, 1.0, 1.0],
            [x + 1.0, 0.0, 1.0],
            [x + 1.0, 1.0, 1.0],
        ])
    };
    let (budget, stop) = (&mut Budget::new(1 << 20), &Stop::new());
    let mut on = strip(0.0);
    for (x, e) in [(1.0, 1.1e-16), (2.0, 4.4e-16), (3.0, 2.2e-16)] {
        let region = uv(-1e-15, -e, 1.0 + 1e-15, 1.0 + 2.0 * e);
        let got = on
            .continued_along(&strip(x), &region, WITHIN, budget, stop)
            .unwrap()
            .unwrap_or_else(|| panic!("{x}"));
        assert!(got.apart <= WITHIN);
        on = got.surface;
    }
}
