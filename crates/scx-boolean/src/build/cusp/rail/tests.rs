// Written for solidcorex. Apache-2.0.
//! What a line's opening takes off is bounded all along ([`straight`], [`strip`]), not where it starts.
#![allow(clippy::unwrap_used)]

use super::*;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};

const ZONE: f64 = 1e-5;

/// A clamped curve of degree 6, one knot span of `a` exactly straight along x, then one to `b` that
/// runs on evenly in x with `h 64 t^3 (1 - t)^3` over it in y, then one straight to 1.
fn bumped(a: f64, b: f64, h: f64) -> Curve {
    // a Bezier piece a span: t^3 (1 - t)^3 has the one control t^3 (1 - t)^3 / 20 at the middle
    let mut p = Vec::new();
    for (i, (from, to, high)) in [(0.0, a, 0.0), (a, b, h * 64.0 / 20.0), (b, 1.0, 0.0)]
        .into_iter()
        .enumerate()
    {
        for k in 0..=6_u32 {
            if k == 0 && i > 0 {
                continue;
            }
            let x = from + (to - from) * f64::from(k) / 6.0;
            p.push([x, if k == 3 { high } else { 0.0 }, 0.0]);
        }
    }
    let knots = [(0.0, 7), (a, 6), (b, 6), (1.0, 7)];
    let knots = knots.iter().flat_map(|&(t, n)| vec![t; n]).collect();
    let knots = KnotVector::new(6, knots).unwrap();
    Curve::Nurbs(NurbsCurve::<3>::new(knots, p, None).unwrap().into())
}

fn tip(c: &Curve) -> Tip {
    let over = Extent1d::new(0.0, 1.0).unwrap();
    Tip::of(c, over, (EdgeId::from_raw(1), 0)).unwrap()
}

/// The jet at the line, the point where the end is cut and the new edge are the same whatever stands
/// between: only the stretch itself tells.
#[test]
fn a_side_that_bends_before_its_new_end_is_not_straight() {
    let cut = 3e-5;
    for h in [0.0, 1e-7, 2e-5, 1e-3, 1.0] {
        let c = bumped(0.5e-5, 2.5e-5, h);
        let t = tip(&c);
        assert_eq!((t.bend, t.direction), (0.0, Vec3::X), "{h}");
        assert!(c.point(cut).distance(Point3::new(cut, 0.0, 0.0)) < 1e-15);
        let got = straight(&c, &t, cut, ZONE);
        if h < 1e-6 {
            let long = got.unwrap();
            assert!((cut..1.1 * cut).contains(&long), "{h}: {long}");
        } else {
            assert_eq!(got, None, "{h}");
        }
        // short of the bump it is straight, whatever comes after
        let short = straight(&c, &t, 0.4e-5, ZONE).unwrap();
        assert!((short - 0.4e-5).abs() < 1e-12, "{h}: {short}");
    }
    let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::Y).unwrap());
    let long = straight(&line, &tip(&line), 0.25, ZONE).unwrap();
    assert!((long - 0.25).abs() < 1e-14);
}

/// A wall 10 long that leans over the plane z = 0 by a half, its middle `h` higher near the line at
/// x 0, its two ends and its line as without.
fn wall(h: f64) -> Surface {
    let up = |x: f64, y: f64| if x == 1e-5 && y == 5.0 { h } else { 0.0 };
    net(|x, y| 0.5 * x + up(x, y))
}

/// The net of [`wall`]'s knots with its controls at the heights `z`.
fn net(z: impl Fn(f64, f64) -> f64) -> Surface {
    let xs = [0.0, 1e-5, 2e-5, 1.0];
    let mut p = Vec::new();
    for x in xs {
        for y in [0.0, 5.0, 10.0] {
            p.push([x, y, z(x, y)]);
        }
    }
    let u = KnotVector::new(1, vec![0.0, 0.0, 1e-5, 2e-5, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    Surface::Nurbs(
        NurbsSurface::<3>::new(u, v, Net::new(4, 3, p).unwrap(), None)
            .unwrap()
            .into(),
    )
}

#[test]
fn a_wall_that_rises_between_two_straight_ends_is_seen() {
    let at = |x: f64| [Point2::new(x, 0.0), Point2::new(x, 1.0)];
    let [a, b] = at(0.0);
    let had = Curve2::Line(Line2::through(a, b).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let ask = |h: f64| strip(&wall(h), (&had, over), at(2e-5), (Point3::ORIGIN, Vec3::Z)).unwrap();
    let [wide, high] = ask(0.0);
    let long = 2e-5 * scx_num::vector3d::sqrt(1.25);
    assert!((long..1.001 * long).contains(&wide), "{wide}");
    assert!((1e-5..1.001e-5).contains(&high), "{high}");
    // the ends are the same, and the new line is on the wall all along: only its middle rises
    for h in [1e-5, 1e-3] {
        let [wide, high] = ask(h);
        assert!(wide > h && high > h + 0.5e-5, "{h}: {wide} {high}");
    }
}

/// An old use that stands off the line within the zone, 9e-6 in its middle, on a wall that rises faster
/// there (t2 1296M): what is taken off starts from the use's own place on the wall, not from the line.
#[test]
fn a_strip_is_measured_from_where_the_old_use_stands() {
    let wall = net(|x, y| if y == 5.0 { 1.125 * x + 9e-6 } else { 0.5 * x });
    let at = |x: f64| [Point2::new(x, 0.0), Point2::new(x, 1.0)];
    let [a, b] = at(0.0);
    let had = Curve2::Line(Line2::through(a, b).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let plane = (Point3::ORIGIN, Vec3::Z);
    let from = lifted(&wall, (&had, over), plane).unwrap();
    assert!((-1e-12..=0.0).contains(&from.lo), "{from:?}");
    assert!((9e-6..9.001e-6).contains(&from.hi), "{from:?}");
    let [_, high] = strip(&wall, (&had, over), at(2e-5), plane).unwrap();
    let top = wall.point(Point2::new(2e-5, 0.5)).z;
    assert!((top - 3.15e-5).abs() < 1e-15);
    // past the three zones that a strip may stand off
    assert!(high >= top && high > 3.0 * ZONE, "{high} {top}");
}

/// A rod of radius 2 beside its tangent plane, a strip about 0.01 wide and 4 long: it stands off as far
/// as the arc does, not as far as its slope at the far side would take it, and a line that starts off the
/// other side of the plane counts from there.
#[test]
fn a_wall_that_curves_away_is_read_in_parts() {
    use scx_num::{frame::Frame, units::Length};
    let rod = scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(2.0), Sense::Forward);
    let rod = Surface::Cylinder(rod.unwrap());
    let at = |x: f64| [Point2::new(x, 0.0), Point2::new(x, 4.0)];
    let [a, b] = at(0.0);
    let had = Curve2::Line(Line2::through(a, b).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let [near, end] = [0.0, 0.01].map(|u| rod.point(Point2::new(u, 0.0)));
    let (chord, sagitta) = (near.distance(end), near.x - end.x);
    for from in [0.0, 1e-5] {
        let plane = Point3::new(2.0 - from, 0.0, 0.0);
        let [wide, high] = strip(&rod, (&had, over), at(0.01), (plane, Vec3::X)).unwrap();
        assert!((chord..1.001 * chord).contains(&wide), "{wide} {chord}");
        // the arc goes to -x, a line on the +x side comes back over the plane first
        let far = (sagitta - from).max(from);
        assert!((far..far + 0.5 * sagitta).contains(&high), "{high} {far}");
    }
}
