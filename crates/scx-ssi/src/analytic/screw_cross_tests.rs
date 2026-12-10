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
