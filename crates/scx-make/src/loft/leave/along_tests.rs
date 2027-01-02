// Written for solidcorex. Apache-2.0.
//! A turned end's angle read along the whole end, between the control points too.

use core::f64::consts::FRAC_1_SQRT_2;
use core::fmt::Write;

use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::Edge;
use scx_nurbs_surface::skin::{Skin, Skinned, skin};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::{AngleFrame, DEGREE, Drift, Leave, LeaveRule, Leaves, Left, Swell, across, left};
use crate::loft::error::End;

/// Four rational quarters in z = `z` round from `(-c, -c)`, the control point between two
/// corners `m` from the axis with the weight `w`.
fn quarters(z: f64, c: f64, m: f64, w: f64) -> NurbsCurve<3> {
    let points = [
        [-c, -c],
        [0.0, -m],
        [c, -c],
        [m, 0.0],
        [c, c],
        [0.0, m],
        [-c, c],
        [-m, 0.0],
        [-c, -c],
    ];
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    NurbsCurve::new(
        KnotVector::new(2, knots).unwrap(),
        points.iter().map(|&[x, y]| [x, y, z]).collect(),
        Some((0..9).map(|i| if i % 2 == 0 { 1.0 } else { w }).collect()),
    )
    .unwrap()
}

/// The circle of radius `r` about the z axis.
fn circle(z: f64, r: f64) -> NurbsCurve<3> {
    quarters(z, r * FRAC_1_SQRT_2, r / FRAC_1_SQRT_2, FRAC_1_SQRT_2)
}

/// The ellipse of half axes `a` along x and `b` along y: the circle of radius `a`, its y scaled.
fn ellipse(z: f64, a: f64, b: f64) -> NurbsCurve<3> {
    let c = circle(z, a);
    let points = c.points().iter().map(|&[x, y, z]| [x, y * b / a, z]);
    NurbsCurve::new(
        c.knot_vector().clone(),
        points.collect(),
        c.weights().map(<[f64]>::to_vec),
    )
    .unwrap()
}

/// The 20 x 20 square of arcs sagging in by `sag`.
fn concave(z: f64, sag: f64) -> NurbsCurve<3> {
    let (s, c) = fmath::sin_cos(2.0 * fmath::atan2(sag, 10.0));
    quarters(z, 10.0, 10.0 - 10.0 * s / c, c)
}

/// The rectangle of half sides `a` and `b` about `(d, 0)` in z = `z`, a closed polyline
/// counter-clockwise from `(d - a, -b)`.
fn rect(z: f64, a: f64, b: f64, d: f64) -> NurbsCurve<3> {
    let p = [
        [d - a, -b],
        [d + a, -b],
        [d + a, b],
        [d - a, b],
        [d - a, -b],
    ];
    let knots = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
    NurbsCurve::new(knots, p.iter().map(|&[x, y]| [x, y, z]).collect(), None).unwrap()
}

/// An open cubic in z = `z`, its inner points `lift` up y.
fn open_cubic(z: f64, lift: f64) -> NurbsCurve<3> {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let p = [
        [0.0, 0.0],
        [3.0, lift],
        [9.0, 2.0 * lift],
        [14.0, -lift],
        [18.0, 0.5 * lift],
    ];
    NurbsCurve::new(knots, p.iter().map(|&[x, y]| [x, y, z]).collect(), None).unwrap()
}

fn ask(degrees: f64, strength: f64) -> Leave {
    Leave {
        angle: degrees.to_radians(),
        strength,
    }
}

/// The free skin through `sections` at `v` and the one `leaves` turn.
fn both(sections: &[NurbsCurve<3>], v: &[f64], leaves: [Leave; 2]) -> [Skinned<3>; 2] {
    let (free, made) = turned(sections, v, leaves.into());
    [free, made.skin]
}

/// [`both`], with what is said of the turned one.
fn turned(sections: &[NurbsCurve<3>], v: &[f64], leaves: Leaves) -> (Skinned<3>, Left) {
    let wires = CompatibleCurves::from_curves(sections).unwrap();
    let open = Skin::Open {
        start: Edge::Point,
        end: Edge::Point,
    };
    let free = skin(&wires, v, (v.len() - 1).min(DEGREE), &open).unwrap();
    let made = left(
        &wires,
        v,
        &free,
        leaves,
        Swell::AsAsked,
        false,
        1e-5,
        &Stop::new(),
    )
    .unwrap();
    (free, made)
}

/// The end section `which` of `s` and the wall's leaving vector there, into the loft, as a
/// function of the section's parameter and the side its span is taken from.
fn leaving(s: &NurbsSurface<3>, which: End) -> (NurbsCurve<3>, impl Fn(f64, Approach) -> Vec3) {
    let sign = if which == End::Start { 1.0 } else { -1.0 };
    let field = across(s, which).unwrap();
    let kv = s.knot_vector(ParamAxis::U);
    let net = s.points();
    let col = if which == End::Start {
        0
    } else {
        net.ncols() - 1
    };
    let points: Vec<[f64; 3]> = (0..net.nrows())
        .map(|i| *net.get(i, col).unwrap())
        .collect();
    let column = |w: &scx_nurbs_surface::Net<f64>| -> Vec<f64> {
        (0..w.nrows()).map(|i| *w.get(i, col).unwrap()).collect()
    };
    let weights = s.weights().map(column);
    let section = NurbsCurve::new(kv.clone(), points, weights.clone()).unwrap();
    let scalar = |c: Vec<f64>| {
        NurbsCurve::new(kv.clone(), c.into_iter().map(|x| [x]).collect(), None).unwrap()
    };
    let weight = scalar(weights.unwrap_or_else(|| vec![1.0; net.nrows()]));
    let dw = scalar(field.iter().map(|d| d.w).collect());
    let dx = NurbsCurve::new(kv.clone(), field.iter().map(|d| d.xyz).collect(), None).unwrap();
    let at = section.clone();
    let leaves = move |u: f64, side: Approach| {
        let c = Vec3::from_array(at.point(u, side).unwrap());
        let [w] = weight.point(u, side).unwrap();
        let [o] = dw.point(u, side).unwrap();
        (Vec3::from_array(dx.point(u, side).unwrap()) - c * o) * (sign / w)
    };
    (section, leaves)
}

/// The farthest the turned wall's tangent plane at the end `which` is from the free wall's
/// turned by `angle` about the section's tangent (radians), and where along the section:
/// 32 steps of every span, each span's own ends included.
fn worst(free: &Skinned<3>, turned: &Skinned<3>, which: End, angle: f64) -> (f64, f64) {
    let sign = if which == End::Start { 1.0 } else { -1.0 };
    let (section, free_leaves) = leaving(&free.surface, which);
    let (_, turned_leaves) = leaving(&turned.surface, which);
    let field: Vec<_> = across(&free.surface, which)
        .unwrap()
        .iter()
        .map(|d| d.scale(sign))
        .collect();
    let frame = AngleFrame::of_end(&section, &field).unwrap().0;
    let (sin, cos) = fmath::sin_cos(angle);
    let mut most = (0.0_f64, 0.0_f64);
    for span in section.knots().windows(2) {
        let (a, b) = (span[0], span[1]);
        if b <= a {
            continue;
        }
        for i in 0..=32 {
            let (u, side) = match i {
                0 => (a, Approach::Above),
                32 => (b, Approach::Below),
                _ => (a + (b - a) * f64::from(i) / 32.0, Approach::Above),
            };
            let [_, along] = section.derivs::<2>(u, side).unwrap();
            let t = Vec3::from_array(along);
            let t = t / t.length();
            let (n, out) = (frame.n, frame.outward(t));
            let (l, d) = (free_leaves(u, side), turned_leaves(u, side));
            let (al, h) = (l.dot(out), l.dot(n));
            let want = out * (al * cos + h * sin) + n * (h * cos - al * sin);
            let got = d - t * d.dot(t);
            let off = fmath::atan2(want.cross(got).length(), want.dot(got));
            if off > most.0 {
                most = (off, u);
            }
        }
    }
    most
}

/// A loft with an asked angle: what, the sections, their parameters and the leaves.
type Case = (&'static str, Vec<NurbsCurve<3>>, Vec<f64>, [Leave; 2]);

/// Ends of lines and circular arcs with an asked angle.
fn cases() -> Vec<Case> {
    let two = vec![0.0, 1.0];
    vec![
        (
            "two equal circles, both turned in",
            vec![circle(0.0, 7.0), circle(18.0, 7.0)],
            two.clone(),
            [ask(-20.0, 1.2); 2],
        ),
        (
            "two circles of a frustum",
            vec![circle(0.0, 6.0), circle(11.0, 4.0)],
            two.clone(),
            [ask(20.0, 1.0), ask(-10.0, 1.3)],
        ),
        (
            "three circles, the first turned",
            vec![circle(0.0, 9.0), circle(8.0, 6.0), circle(19.0, 8.0)],
            vec![0.0, 0.4, 1.0],
            [ask(15.0, 1.0), Leave::default()],
        ),
        (
            "concave square (sag 2) to a circle",
            vec![concave(0.0, 2.0), circle(20.0, 5.0)],
            two.clone(),
            [ask(15.0, 1.0), ask(30.0, 1.0)],
        ),
        (
            "concave square (sag 4) to a circle",
            vec![concave(0.0, 4.0), circle(20.0, 5.0)],
            two.clone(),
            [ask(15.0, 1.0), ask(30.0, 1.0)],
        ),
        (
            "square of lines to a circle, the square turned",
            vec![rect(0.0, 12.0, 12.0, 0.0), circle(21.0, 7.0)],
            two.clone(),
            [ask(30.0, 1.0), Leave::default()],
        ),
        (
            "square of lines to a circle, the circle turned",
            vec![rect(0.0, 12.0, 12.0, 0.0), circle(21.0, 7.0)],
            two.clone(),
            [Leave::default(), ask(20.0, 1.0)],
        ),
        (
            "circle to a square of lines, the square turned",
            vec![circle(0.0, 7.0), rect(21.0, 12.0, 12.0, 0.0)],
            two.clone(),
            [Leave::default(), ask(30.0, 1.5)],
        ),
        (
            "rectangle off the axis to a circle, the rectangle turned",
            vec![rect(0.0, 12.0, 7.0, 3.0), circle(21.0, 6.0)],
            two,
            [ask(25.0, 1.0), Leave::default()],
        ),
    ]
}

/// A turned end's wall is the free wall turned by the asked angle about the section's tangent
/// at every point of the end, and an end left as it is keeps the free wall's tangent plane.
#[test]
fn an_asked_angle_holds_along_the_whole_end() {
    let mut table = String::new();
    let mut most = 0.0_f64;
    for (what, sections, v, leaves) in cases() {
        let [free, turned] = both(&sections, &v, leaves);
        let (du, dv) = (
            turned.surface.degree(ParamAxis::U),
            turned.surface.degree(ParamAxis::V),
        );
        for (which, leave) in [End::Start, End::End].into_iter().zip(leaves) {
            let (off, at) = worst(&free, &turned, which, leave.angle);
            writeln!(
                table,
                "{what} | {which:?} asked {:.0} | off {:.3e} deg at u {at:.4} | degree {du} x {dv}",
                leave.angle.to_degrees(),
                off.to_degrees(),
            )
            .unwrap();
            most = most.max(off);
        }
    }
    assert!(most < 1e-12, "\n{table}");
}

/// An end with a piece that is neither a line nor a circular arc (an ellipse, a free cubic)
/// is turned at its control points, as the pin turns it: its rows keep their degree and the
/// angle holds at the control points only. This test turns when such ends are taken along
/// the whole end too.
#[test]
fn an_end_of_other_curves_is_turned_at_its_control_points() {
    let v = [0.0, 1.0];
    let leaves = [ask(20.0, 1.0), Leave::default()];
    for (sections, degree, least) in [
        (
            [ellipse(0.0, 12.0, 7.0), circle(21.0, 5.0)],
            2,
            5f64.to_radians(),
        ),
        (
            [open_cubic(0.0, 3.0), open_cubic(16.0, 5.0)],
            3,
            3f64.to_radians(),
        ),
    ] {
        let [free, made] = both(&sections, &v, leaves);
        assert_eq!(made.surface.degree(ParamAxis::U), degree);
        let (off, _) = worst(&free, &made, End::Start, leaves[0].angle);
        assert!(off > least, "{off}");
        let (kept, _) = worst(&free, &made, End::End, 0.0);
        assert!(kept < 1e-12, "{kept}");
        // It is said so, with what is seen at the same places by another route.
        let [along, points] = [LeaveRule::AlongEnd, LeaveRule::ControlPoints]
            .map(|rule| turned(&sections, &v, Leaves::from(leaves).with_rule(rule)).1);
        assert_eq!(along.skin.surface, points.skin.surface);
        assert_eq!(points.off, []);
        let [
            Drift {
                end: End::Start,
                by,
                ..
            },
        ] = along.off[..]
        else {
            panic!("{:?}", along.off);
        };
        assert!((by - off).abs() < 1e-12, "{by} {off}");
    }
}

/// Rows that would pass the highest degree a net takes keep the sections', and both turned ends
/// are held at their control points and say how far off they are: two arcs with an
/// open curve of degree 28 between them.
#[test]
fn an_end_whose_rows_would_pass_the_highest_degree_says_so() {
    let arc = |z: f64| {
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[-10.0, 0.0, z], [0.0, 10.0, z], [10.0, 0.0, z]];
        NurbsCurve::new(knots, points, Some(vec![1.0, FRAC_1_SQRT_2, 1.0])).unwrap()
    };
    let middle = |degree: u32| {
        let ends = [0.0, 1.0].map(|k| vec![k; degree as usize + 1]);
        let points = (0..=degree).map(|i| {
            let x = f64::from(i) / f64::from(degree);
            [20.0 * x - 10.0, 14.0 * x * (1.0 - x), 10.0]
        });
        let knots = KnotVector::new(degree as usize, ends.concat()).unwrap();
        NurbsCurve::new(knots, points.collect(), None).unwrap()
    };
    let made = |degree: u32| {
        let leaves = [ask(10.0, 1.0), ask(12.0, 1.0)];
        let sections = [arc(0.0), middle(degree), arc(20.0)];
        turned(&sections, &[0.0, 0.5, 1.0], leaves.into())
    };
    let (_, held) = made(4);
    assert_eq!(held.off, []);
    let (free, off) = made(28);
    assert_eq!(off.skin.surface.degree(ParamAxis::U), 28);
    let seen: Vec<End> = off.off.iter().map(|d| d.end).collect();
    assert_eq!(seen, [End::Start, End::End]);
    for (d, angle) in off.off.iter().zip([10f64, 12.0]) {
        let (by, _) = worst(&free, &off.skin, d.end, angle.to_radians());
        assert!(by > 1e-6 && (d.by - by).abs() < 1e-11, "{} {by}", d.by);
    }
}

/// Two equal circles of radius 7, 18 apart, both ends turned 20 degrees in at strength 1.2:
/// the wall is the surface of revolution of the cubic from `(7, 0)` to `(7, 18)` in `(r, z)`
/// that leaves along `1.2 * 18 (-sin 20, cos 20)` and arrives along `1.2 * 18 (sin 20, cos 20)`,
/// at every point of every quarter.
#[test]
fn turned_circles_make_the_surface_of_revolution_of_their_cubic() {
    let (r, h, strength) = (7.0, 18.0, 1.2);
    let [_, turned] = both(
        &[circle(0.0, r), circle(h, r)],
        &[0.0, 1.0],
        [ask(-20.0, strength); 2],
    );
    let (sin, cos) = fmath::sin_cos(20f64.to_radians());
    for j in 0..=16 {
        let t = f64::from(j) / 16.0;
        let (from, to) = (t * (1.0 - t) * (1.0 - t), t * t * (t - 1.0));
        let out = r + strength * h * sin * (to - from);
        let up = h * t * t * (3.0 - 2.0 * t) + strength * h * cos * (from + to);
        for i in 0..=64 {
            let u = f64::from(i) / 64.0;
            let [x, y, z] = turned.surface.point([u, t], [Approach::Above; 2]).unwrap();
            let far = (x * x + y * y).sqrt();
            assert!((far - out).abs() < 1e-12 && (z - up).abs() < 1e-12);
        }
    }
}
