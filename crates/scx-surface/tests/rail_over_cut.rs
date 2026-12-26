// Written for solidcorex. Apache-2.0.
//! A blend's stations and rail spans across the cut of a net that records its period (row
//! `PF7502`), against closed forms: the round of 1 inside the rim of a drum of 5, whose centre
//! runs on the circle of 4 and whose feet are at 4 on the top and at 5 on the side.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::TAU;
use std::sync::Arc;

use scx_curve::{Circle, Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::blend::{Blend, RailError, RailKnot, Section, Side, Size, Support};
use scx_surface::{Cylinder, Plane, Surface};

const LAP: f64 = 5.0 * TAU;

fn up(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The drum's side on a net of the whole turn from `from`, its period recorded.
fn side(from: f64) -> NurbsSurface<3> {
    let c = Cylinder::new(up(0.0), Length::from_mm(5.0), Sense::Forward).unwrap();
    c.to_nurbs(&Extent2d::from_bounds(from, 0.0, from + LAP, 4.0).unwrap())
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap()
}

fn spine() -> Curve {
    Curve::Circle(Circle::new(up(3.0), Length::from_mm(4.0), Sense::Forward).unwrap())
}

fn rim(n: &NurbsSurface<3>) -> Blend {
    let line = || Curve2::Line(Line2::new(Point2::ORIGIN, Vec2::new(1.0, 0.0)).unwrap());
    let on = |s: Surface| Support::new(Arc::new(s), Side::Back, line());
    Blend::new(
        [
            on(Surface::Plane(Plane::new(up(4.0)))),
            on(Surface::Nurbs(Arc::new(n.clone()))),
        ],
        spine(),
        Size::Constant(Length::from_mm(1.0)),
        Section::Circle,
    )
    .unwrap()
}

/// The point of `n` at `uv`, as every reader of points takes it.
fn at(n: &NurbsSurface<3>, uv: Point2) -> Point3 {
    let [x, y, z] = n.point([uv.x, uv.y], [Approach::Above; 2]).unwrap();
    Point3::new(x, y, z)
}

/// The foot on the side at the spine's `t`, by the round's own geometry.
fn foot(t: f64) -> Point3 {
    let c = spine().point(t);
    Point3::new(1.25 * c.x, 1.25 * c.y, 3.0)
}

/// The spine's parameter, its angle, where the side's line `u` stands. `u` is 5 times it on a
/// quarter of the circle only: a net's arcs are rational, and inside one at 0.4 of a quarter the
/// two are 0.041 apart along the side.
fn angle(n: &NurbsSurface<3>, u: f64) -> f64 {
    let p = at(n, Point2::new(u, 3.0));
    let a = scx_num::fmath::atan2(p.y, p.x);
    a + ((u / 5.0 - a) / TAU).round() * TAU
}

/// The rail's knot `d` along the side past the cut at `cut`: its station's foot on the side is
/// the geometry's foot, read on the net as points are, and the bound it states is a rounding.
fn knot(b: &Blend, n: &NurbsSurface<3>, cut: f64, d: f64) -> RailKnot {
    let t = angle(n, cut) + d / 5.0;
    let (p, f) = (spine().point(t), foot(t));
    let near = Surface::Nurbs(Arc::new(n.clone()));
    let u = near
        .invert(
            f,
            Some(Point2::new(cut, 3.0)),
            None,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .foot()
        .at
        .x;
    let u = u + ((cut - u) / LAP).round() * LAP;
    let s = b
        .station_from(t, [Point2::new(p.x, p.y), Point2::new(u, 3.0)])
        .unwrap();
    let off = at(n, s.uv()[1]).distance(f);
    assert!(
        off < 1e-12,
        "{cut} {d}: {off:e}, bound {:e}, {:?}",
        s.bound(),
        s.uv()
    );
    assert!(s.bound() < 1e-11, "{d}: {:e}", s.bound());
    b.rail_knot(&s, Approach::Above).unwrap()
}

/// Row `PF7502`: past the cut of a net with a period a station is proved on the piece points are
/// read on there. On the end span's polynomial carried on it stated 1.6e-5 at 0.04 past the cut.
/// A span with the cut inside it is refused as over a knot line, one on either side is proved
/// about its true points: the cut on a knot of the circle's net, and inside one of its quarters.
#[test]
fn a_rail_is_proved_on_the_copy_it_is_on() {
    for from in [0.0, 0.25 * LAP, 0.1 * LAP] {
        let n = side(from);
        let b = rim(&n);
        // the net's own two ends, and a cut a lap on
        for cut in [from, from + LAP, from + 2.0 * LAP] {
            let ends = [-0.06, -0.04, 0.04, 0.06].map(|d| knot(&b, &n, cut, d));
            for (i, j) in [(0, 2), (0, 3), (1, 2), (1, 3)] {
                let over = b.rail_span(&ends[i], &ends[j]);
                assert!(matches!(over, Err(RailError::KnotLine { .. })), "{over:?}");
            }
            for (i, j) in [(0, 1), (2, 3)] {
                let (p, q) = (&ends[i], &ends[j]);
                let s = b.rail_span(p, q).unwrap();
                let c = s.controls()[1];
                for k in 0..=16 {
                    let w = f64::from(k) / 16.0;
                    let v = 1.0 - w;
                    let f = [v * v * v, 3.0 * w * v * v, 3.0 * w * w * v, w * w * w];
                    let x = (0..4).map(|i| f[i] * c[i].x).sum();
                    let y = (0..4).map(|i| f[i] * c[i].y).sum();
                    let t = p.t() + w * (q.t() - p.t());
                    let off = at(&n, Point2::new(x, y)).distance(foot(t));
                    assert!(off <= s.bound()[1] + 1e-13, "{off:e} {:e}", s.bound()[1]);
                }
            }
        }
    }
}

/// Row `PF7502`: the rail crosses the cut as it crosses an inner knot line, by a joint on it, and
/// goes on over the next line of the copy it comes to.
#[test]
fn a_joint_carries_a_rail_over_the_cut() {
    // cut on a quarter, and inside one, where its end rows are a rounding apart
    for from in [0.0, 0.1 * LAP] {
        let n = side(from);
        let b = rim(&n);
        let crossed = |b: &Blend, line: f64, dir: f64| {
            let near = knot(b, &n, line, -0.01 * dir);
            let far = knot(b, &n, line, 0.01 * dir);
            let on = b.crossed_line(near.near().uv, far.near().uv).unwrap();
            assert_eq!((on.support, on.knot), (1, line));
            assert!(b.crosses_line(near.near().uv, far.near().uv));
            let j = b
                .rail_joint(on, near.t(), near.near().uv, dir)
                .unwrap_or_else(|e| panic!("{line}: {e:?}"));
            assert!((j.t - angle(&n, line)).abs() < 1e-9, "{} {line}", j.t);
            j.far
        };
        for cut in [from, from + LAP, from + 2.0 * LAP] {
            // the cut where the net writes it: a lap on, its line rounds
            let mut by = n.knot_lines(ParamAxis::U, cut - 1.0, cut + 1.0).unwrap();
            let cut = by.next().unwrap().at;
            assert!(by.next().is_none());
            let after = n
                .knot_lines(ParamAxis::U, cut, cut + LAP)
                .unwrap()
                .next()
                .unwrap();
            crossed(&crossed(&b, cut, 1.0), after.at, 1.0);
            let before = n
                .knot_lines(ParamAxis::U, cut - LAP, cut)
                .unwrap()
                .last()
                .unwrap();
            crossed(&crossed(&b, cut, -1.0), before.at, -1.0);
        }
    }
}
