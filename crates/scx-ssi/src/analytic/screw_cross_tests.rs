// Written for solidcorex. Apache-2.0.
//! A screw-swept flank cut by a cylinder crossing the screw's axis ([`super::screw_cross`],
//! row PF2651), checked against the definitions: the flank is the line `(5 + v, 0, v / 2)`,
//! `v` in `[0, 1]`, screwed about `z` at pitch 2 through two turns (heights `v / 2 +
//! theta / pi`); the cylinder of radius 20 lies along `x` with its axis at height -17.75, so
//! its top stands at heights 2.25 (over the axis) down to 1.33 (6 aside). The flank's rows
//! start inside it and rise out of it, the outer row first: the section crosses the strip from
//! row to row, as a thread's flank crosses a cross bore.

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Cylinder, Procedural, Screw, Surface, Sweep};

use super::{Intersection, IntersectionCurve, intersect};

const PITCH: f64 = 2.0;
/// The cylinder's axis height.
const HEIGHT: f64 = -17.75;
/// The cylinder's radius.
const RADIUS: f64 = 20.0;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn acc() -> [Accuracy; 2] {
    let a = Accuracy::new(Length::from_mm(1e-5)).unwrap();
    [a, a]
}

/// The flank `(5 + v, 0, v / 2)` screwed about `z` at pitch 2 through two turns.
fn flank() -> (Surface, Extent2d) {
    let turn = Extent1d::new(0.0, 2.0 * TAU).unwrap();
    let m = Screw::new(Point3::ORIGIN, Vec3::Z, PITCH, turn, None, res()).unwrap();
    let line = Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.5)).unwrap();
    let sweep = Sweep::new(&Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap(), m).unwrap();
    let w = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (w, Extent2d::from_bounds(0.0, 0.0, 2.0 * TAU, 1.0).unwrap())
}

/// The cylinder of radius `r` along `x` at height `h`, from `x = -10` to `10`.
fn cylinder(h: f64, r: f64) -> (Surface, Extent2d) {
    let f = Frame::new(Point3::new(-10.0, 0.0, h), Vec3::X, Vec3::Y).unwrap();
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, 0.0, TAU * r, 20.0).unwrap(),
    )
}

fn curves(r: &Closed<Intersection>) -> Vec<IntersectionCurve> {
    match r.as_solved() {
        Some(Intersection::Pieces { curves, .. }) => curves.clone(),
        other => panic!("{other:?}"),
    }
}

/// How far `p` is from the definition's flank: turned back by `theta`, the point against the
/// line's point at the same radius lifted `theta / pi`, least over `theta` near each turn of
/// its own angle (golden section, to rounding).
fn off_flank(p: Point3) -> f64 {
    let gap = |theta: f64| {
        let (s, c) = fmath::sin_cos(theta);
        let (x, y) = (p.x * c + p.y * s, p.y * c - p.x * s);
        let v = x - 5.0;
        fmath::hypot(y, p.z - v / 2.0 - PITCH * theta / TAU)
    };
    let own = fmath::atan2(p.y, p.x);
    (-1..=3)
        .map(|k| {
            let mid = own + TAU * f64::from(k);
            let (mut a, mut b) = (mid - 0.01, mid + 0.01);
            let g = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..200 {
                let (c, d) = (b - g * (b - a), a + g * (b - a));
                if gap(c) < gap(d) {
                    b = d;
                } else {
                    a = c;
                }
            }
            gap(0.5 * (a + b))
        })
        .fold(f64::INFINITY, f64::min)
}

/// How far `p` is from the cylinder of radius [`RADIUS`] along `x` at the height [`HEIGHT`].
fn off_cylinder(p: Point3) -> f64 {
    (fmath::hypot(p.y, p.z - HEIGHT) - RADIUS).abs()
}

fn samples(c: &IntersectionCurve) -> impl Iterator<Item = Point3> + '_ {
    (0..=64).map(|i| {
        c.curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 64.0)
    })
}

/// Curves from row to row, every point on the cylinder and the flank's definition within the
/// net's bound and the curve's stated `near`, each from the flank's inner row (radius 5) to its
/// outer one (radius 6), together crossing the strip an odd number of times (it starts inside
/// and ends outside).
#[test]
fn a_cylinder_across_the_axis_meets_a_screwed_flank_from_row_to_row() {
    let (w, we) = flank();
    let (c, ce) = cylinder(HEIGHT, RADIUS);
    let x = curves(&intersect(&w, &we, &c, &ce, acc(), res()));
    assert_eq!(x.len() % 2, 1, "{x:?}");
    let rho = |p: Point3| fmath::hypot(p.x, p.y);
    for k in &x {
        assert!(k.near.mm() < 1e-5, "{:?}", k.near);
        let pts: Vec<Point3> = samples(k).collect();
        for &q in &pts {
            assert!(
                off_cylinder(q) < 1e-5,
                "off the cylinder by {}",
                off_cylinder(q)
            );
            assert!(off_flank(q) < 1e-5, "off the flank by {}", off_flank(q));
        }
        let mut ends = [rho(pts[0]), rho(pts[pts.len() - 1])];
        ends.sort_by(f64::total_cmp);
        assert!(
            (ends[0] - 5.0).abs() < 1e-5 && (ends[1] - 6.0).abs() < 1e-5,
            "{ends:?}"
        );
    }
}

/// The cylinder first: the same curves run the other way.
#[test]
fn the_cylinder_first_runs_the_curves_the_other_way() {
    let (w, we) = flank();
    let (c, ce) = cylinder(HEIGHT, RADIUS);
    let ab = curves(&intersect(&w, &we, &c, &ce, acc(), res()));
    let ba = curves(&intersect(&c, &ce, &w, &we, acc(), res()));
    assert!(
        !ab.is_empty() && ab.len() == ba.len(),
        "{} against {}",
        ab.len(),
        ba.len()
    );
    let start = |c: &IntersectionCurve| c.curve.point(c.span.min());
    let end = |c: &IntersectionCurve| c.curve.point(c.span.max());
    for k in &ab {
        assert!(
            ba.iter()
                .any(|j| start(k).distance(end(j)) < 1e-9 && end(k).distance(start(j)) < 1e-9),
            "{k:?}"
        );
    }
}

/// A cylinder clear above the flank (heights 7 to 9, the flank's at most 4.5) meets it
/// nowhere, decided from the rows.
#[test]
fn a_cylinder_clear_of_the_flank_meets_it_nowhere() {
    let (w, we) = flank();
    let (c, ce) = cylinder(8.0, 1.0);
    let r = intersect(&w, &we, &c, &ce, acc(), res());
    assert!(matches!(r.as_solved(), Some(Intersection::Empty)), "{r:?}");
}

/// The radius of the cylinder far from the screw's axis.
const SMALL: f64 = 7.0;

/// The flank `(5 + v, 0, v / 2)`, `v` in `[0, 4]`, screwed about the upright axis at `x = far`
/// from the turn -0.37 to 0.33 at a pitch of a thousandth: one span of the net, nearly as wide as a
/// span gets, with the cylinder near its middle.
fn flank_about(far: f64) -> (Surface, Extent2d) {
    let turn = Extent1d::new(-0.37, 0.33).unwrap();
    let axis = Point3::new(far, 0.0, 0.0);
    let m = Screw::new(axis, Vec3::Z, 1e-3, turn, None, res()).unwrap();
    let line = Line::new(Point3::new(5.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.5)).unwrap();
    let sweep = Sweep::new(&Curve::Line(line), Extent1d::new(0.0, 4.0).unwrap(), m).unwrap();
    let w = Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()));
    (w, Extent2d::from_bounds(-0.37, 0.0, 0.33, 4.0).unwrap())
}

/// The cylinder of radius [`SMALL`] through the origin along `z`, 20 mm either way.
fn cylinder_along(z: Vec3) -> (Surface, Extent2d) {
    let z = z * (1.0 / z.length());
    let f = Frame::new(Point3::ORIGIN - z * 20.0, z, Vec3::Y).unwrap();
    let c = Cylinder::new(f, Length::from_mm(SMALL), Sense::Forward).unwrap();
    (
        Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, 0.0, TAU * SMALL, 40.0).unwrap(),
    )
}

/// The cylinders taken: along the screw's axis, and leaning from it by 31 degrees.
const ALONG: [Vec3; 2] = [Vec3::new(0.0, 0.0, 1.0), Vec3::new(0.6, 0.0, 1.0)];

/// How far `p` is from the cylinder of [`cylinder_along`]: the length across its axis, worked out
/// from `p` alone.
fn off_small(p: Point3, z: Vec3) -> f64 {
    (p.to_vec().cross(z).length() / z.length() - SMALL).abs()
}

/// The screw's axis ten metres from the cylinder: cut as ever, each curve as near to the cylinder as
/// it states, and on the flank, whose point as far from the screw's axis, `5 + v` at the turn 0, is
/// at the height `v / 2` and the lift of its turn.
#[test]
fn a_cylinder_ten_metres_from_the_screws_axis_is_cut() {
    let far = 1e4;
    let (w, we) = flank_about(far);
    for z in ALONG {
        let (c, ce) = cylinder_along(z);
        let x = curves(&intersect(&w, &we, &c, &ce, acc(), res()));
        assert!(!x.is_empty());
        for k in &x {
            let near = k.near.mm();
            assert!(near < 1e-5, "{z:?}: {near} stated");
            for p in samples(k) {
                let v = far - 5.0 - fmath::hypot(p.x - far, p.y);
                let turn = fmath::atan2(-p.y, far - p.x);
                let flank = (p.z - v / 2.0 - 1e-3 * turn / TAU).abs();
                assert!(
                    off_small(p, z) <= near && flank < 1e-5 && (-1e-5..4.00001).contains(&v),
                    "{z:?}: {} off the cylinder, {near} stated, {flank} off the flank at {v}: {p:?}",
                    off_small(p, z)
                );
            }
        }
    }
}

/// The screw's axis ten kilometres from the cylinder and more: the squares are of lengths of
/// millions of millimetres there and round by more than the tolerance allows near the cylinder.
/// Either the pair goes the general way, or its curves lie on the cylinder within the tolerance.
#[test]
fn a_cylinder_kilometres_from_the_screws_axis_is_not_cut_beside_it() {
    for far in [1e7, 1.1e7, 1.3e7, 1.7e7, 2e7, 2.3e7, 3e7] {
        let (w, we) = flank_about(far);
        for z in ALONG {
            let (c, ce) = cylinder_along(z);
            let r = intersect(&w, &we, &c, &ce, acc(), res());
            let Some(Intersection::Pieces { curves, .. }) = r.as_solved() else {
                assert!(r.as_solved().is_none(), "no curve at {far:e}, {z:?}: {r:?}");
                continue;
            };
            for k in curves {
                let off = samples(k).map(|p| off_small(p, z)).fold(0.0, f64::max);
                assert!(
                    off < 1e-5,
                    "{far:e}, {z:?}: {off:e} off the cylinder, {:?} stated",
                    k.near
                );
            }
        }
    }
}
