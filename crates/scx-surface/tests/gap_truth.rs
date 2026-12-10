// Written for solidcorex. Apache-2.0.
//! Gap brackets against closed forms and dense samples, for the cases the pin's
//! `curve_surface_gap` tests pose with NURBS curves and NURBS plane patches: a spike between
//! knots, a bow that leaves the plane between two ends on it, a rational line over a
//! multi-span patch, a pcurve whose edge slips against it in parameter, and a pcurve image
//! translated off its edge. Each truth is a closed form or a polynomial's grid maximum, and
//! every bracket must hold it.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_curve::{Circle, Circle2, Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{
    Aim, Bracket, Plane, Surface, curve_surface_gap, curve_surface_gap_then, pcurve_edge_gap,
    pcurve_of,
};

const W: f64 = 1e-9;

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1.0, 2.0, -3.0),
        Vec3::new(0.3, -0.2, 0.9),
        Vec3::new(1.0, 0.1, 0.0),
    )
    .unwrap()
}

fn at(f: &Frame, x: f64, y: f64, z: f64) -> Point3 {
    f.origin() + *f.x() * x + *f.y() * y + *f.z() * z
}

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn pts(f: &Frame, local: &[(f64, f64, f64)]) -> Vec<[f64; 3]> {
    local
        .iter()
        .map(|&(x, y, z)| {
            let p = at(f, x, y, z);
            [p.x, p.y, p.z]
        })
        .collect()
}

fn nurbs(degree: usize, knots: Vec<f64>, p: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> Curve {
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), p, w).unwrap(),
    ))
}

/// A flat patch of the frame's plane over local `[0, 1]^2` with an interior knot in `u`
/// (two spans), so a curve crosses a knot line: `(u, v)` is local `(x, y)`.
fn patch(f: &Frame) -> Surface {
    let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut p = Vec::new();
    for x in [0.0, 0.5, 1.0] {
        for y in [0.0, 1.0] {
            let q = at(f, x, y, 0.0);
            p.push([q.x, q.y, q.z]);
        }
    }
    Surface::from(NurbsSurface::new(u, v, Net::new(3, 2, p).unwrap(), None).unwrap())
}

fn holds(b: Bracket, truth: f64) {
    let slack = 1e-12 * (1.0 + truth.abs());
    assert!(
        b.lower() <= truth + slack && truth <= b.upper() + slack,
        "{b:?} does not hold {truth}"
    );
    assert!(b.width() <= W, "{b:?} wider than {W}");
}

fn gap(c: &Curve, o: Extent1d, s: &Surface) -> Bracket {
    let mut budget = Budget::new(50_000_000);
    curve_surface_gap(c, &o, s, Aim::Width(W), &mut budget, &Stop::new()).unwrap()
}

fn pgap(s: &Surface, p: &Curve2, c: &Curve, o: Extent1d) -> Bracket {
    let mut budget = Budget::new(50_000_000);
    pcurve_edge_gap(s, p, c, &o, Aim::Width(W), &mut budget, &Stop::new()).unwrap()
}

/// A cubic through four points in the plane has no gap from it, whatever its shape.
#[test]
fn a_nurbs_curve_lying_in_a_plane_has_no_gap() {
    let f = tilted();
    let c = nurbs(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        pts(
            &f,
            &[
                (1.0, 1.0, 0.0),
                (5.0, 9.0, 0.0),
                (12.0, 3.0, 0.0),
                (18.0, 15.0, 0.0),
            ],
        ),
        None,
    );
    let plane = Surface::Plane(Plane::new(f));
    let b = gap(&c, over(0.0, 1.0), &plane);
    assert!(b.lower() >= 0.0 && b.upper() < 1e-9, "{b:?}");
}

/// A degree-1 curve on the plane but for one knot's control point lifted: the gap is that
/// lift, though no sample at a uniform step would meet the knot.
#[test]
fn a_spike_between_knots_is_seen() {
    let f = tilted();
    let at_t = |t: f64, z: f64| (0.2 + 0.5 * t, 0.3 + 0.3 * t, z);
    let c = nurbs(
        1,
        vec![0.0, 0.0, 1.0 / 64.0, 1.0 / 32.0, 1.0, 1.0],
        pts(
            &f,
            &[
                at_t(0.0, 0.0),
                at_t(1.0 / 64.0, 1e-3),
                at_t(1.0 / 32.0, 0.0),
                at_t(1.0, 0.0),
            ],
        ),
        None,
    );
    let plane = Surface::Plane(Plane::new(f));
    holds(gap(&c, over(0.0, 1.0), &plane), 1e-3);
    holds(gap(&c, over(0.0, 1.0), &patch(&f)), 1e-3);
}

/// A quartic Bezier on the plane at both ends and bowing off it between: its height is
/// `k u (1 - u) (u^2 + eps)`, and the gap is that polynomial's maximum, which the ends
/// (both zero) do not show.
#[test]
fn a_piece_on_the_plane_at_both_ends_that_bows_off_it_has_its_peak_as_gap() {
    let f = tilted();
    let (k, eps) = (8.0e-4_f64, 1.0e-6_f64);
    let z = [
        0.0,
        k * eps / 4.0,
        k * eps / 3.0,
        k * (eps + 1.0) / 4.0,
        0.0,
    ];
    let local: Vec<(f64, f64, f64)> = z
        .iter()
        .enumerate()
        .map(|(i, &z)| (0.2 + 0.5 * i as f64 / 4.0, 0.5, z))
        .collect();
    let c = nurbs(
        4,
        vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        pts(&f, &local),
        None,
    );
    let peak = (0..=1_000_000)
        .map(|i| {
            let u = f64::from(i) / 1e6;
            k * u * (1.0 - u) * (u * u + eps)
        })
        .fold(0.0_f64, f64::max);
    // The grid's maximum is within 1e-18 of the polynomial's; the end values are zero.
    holds(
        gap(&c, over(0.0, 1.0), &Surface::Plane(Plane::new(f))),
        peak,
    );
    holds(gap(&c, over(0.0, 1.0), &patch(&f)), peak);
}

/// A line over a patch with an interior knot, rational or not, lifted by `h`: the gap is
/// `h` at every point, across the knot line or not.
#[test]
fn a_rational_line_across_a_knot_line_is_its_height() {
    let f = tilted();
    let h = 2.0e-7;
    for w1 in [1.0, 2.0] {
        let c = nurbs(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            pts(&f, &[(0.2, 0.3, h), (0.9, 0.8, h)]),
            Some(vec![1.0, w1]),
        );
        holds(gap(&c, over(0.0, 1.0), &patch(&f)), h);
    }
}

/// The pcurve is a straight line in uv and the edge a quadratic with the same ends whose
/// middle is moved so that the two reach the same points at other parameters: the gap is at
/// the same parameter, so the slip counts. Truth: the largest of `|S(p(t)) - C(t)|` over a
/// fine grid (a quadratic's difference, smooth).
#[test]
fn a_same_parameter_gap_counts_the_slip_of_the_edge() {
    let f = tilted();
    let (a, b) = ((0.2, 0.3), (0.7, 0.6));
    let lift = 3.0e-4;
    let pcurve =
        Curve2::Line(Line2::new(Point2::new(a.0, a.1), Vec2::new(b.0 - a.0, b.1 - a.1)).unwrap());
    let quad = |mid: (f64, f64)| {
        nurbs(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            pts(
                &f,
                &[(a.0, a.1, lift), (mid.0, mid.1, lift), (b.0, b.1, lift)],
            ),
            None,
        )
    };
    let truth = |mid: (f64, f64)| {
        (0..=100_000)
            .map(|i| {
                let t = f64::from(i) / 1e5;
                let (s, m, e) = ((1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t);
                let c = (s * a.0 + m * mid.0 + e * b.0, s * a.1 + m * mid.1 + e * b.1);
                let p = (a.0 + t * (b.0 - a.0), a.1 + t * (b.1 - a.1));
                fmath::hypot(fmath::hypot(p.0 - c.0, p.1 - c.1), lift)
            })
            .fold(0.0_f64, f64::max)
    };
    let plane = Surface::Plane(Plane::new(f));
    for s in [&plane, &patch(&f)] {
        // Its middle at the pcurve's point for the parameter 1/2 would be (0.45, 0.45); this
        // one is far off it: the points the two share are not at one parameter.
        let slipping = (0.2 + 0.7 * 0.5, 0.3 + 0.7 * 0.3);
        let t = truth(slipping);
        assert!(t > 100.0 * lift, "{t:e}");
        holds(pgap(s, &pcurve, &quad(slipping), over(0.0, 1.0)), t);
        // The middle at the line's own middle: the quadratic is the line at the same
        // parameters, and the gap is the lift.
        holds(pgap(s, &pcurve, &quad((0.45, 0.45)), over(0.0, 1.0)), lift);
    }
}

/// A half circle on the plane, its pcurve the half circle in uv: lifted off the plane by
/// `h`, or translated in the plane by `d`, the gap is that distance at every parameter,
/// over the whole arc and over a part.
#[test]
fn an_arc_over_its_uv_arc_is_its_height_and_a_translated_one_its_shift() {
    let f = tilted();
    let res = Resolution::new(Length::from_mm(1e-9)).unwrap();
    let plane = Surface::Plane(Plane::new(f));
    let circle = |cx: f64, cy: f64, cz: f64| {
        let fr = Frame::new(at(&f, cx, cy, cz), *f.z(), *f.x()).unwrap();
        Curve::Circle(Circle::new(fr, Length::from_mm(0.4), Sense::Forward).unwrap())
    };
    let o = over(0.0, PI);
    let edge = circle(0.45, 0.45, 0.0);
    let p = pcurve_of(&edge, &plane, o, res).unwrap();
    holds(pgap(&plane, &p, &edge, o), 0.0);
    for (moved, truth) in [
        (circle(0.45, 0.45, 3.0e-7), 3.0e-7),
        (circle(0.45 + 1.0e-4, 0.45, 0.0), 1.0e-4),
        (circle(0.45, 0.15, 4.0e-6), fmath::hypot(4.0e-6, 0.3)),
    ] {
        // (the last: moved by (0, -0.3) in the plane and 4e-6 off it)
        holds(pgap(&plane, &p, &moved, o), truth);
        holds(pgap(&plane, &p, &moved, over(0.3, 0.7)), truth);
    }
}

/// A half circle over the flat patch whose circle touches the patch's last row (`y = 1`) or
/// stays inside it, lifted by `h`, its pcurve the half circle in uv: the gap is `h`, the
/// patch's end tangent to the circle or not.
#[test]
fn an_arc_tangent_to_the_patchs_end_is_its_height() {
    let f = tilted();
    let h = 3.0e-7;
    let s = patch(&f);
    for cx in [0.45, 0.5] {
        let uv = Curve2::Circle(
            Circle2::new(
                Frame2::new(Point2::new(cx, 0.6), Vec2::new(1.0, 0.0)).unwrap(),
                Length::from_mm(0.4),
                Sense::Forward,
            )
            .unwrap(),
        );
        let fr = Frame::new(at(&f, cx, 0.6, h), *f.z(), *f.x()).unwrap();
        let edge = Curve::Circle(Circle::new(fr, Length::from_mm(0.4), Sense::Forward).unwrap());
        holds(pgap(&s, &uv, &edge, over(0.0, PI)), h);
    }
}

/// PM1-3b-e (the pin's #23142 ruling bound): a pcurve along a ruling `u = u0` of a net of
/// degree 3 in `u` and 1 in `v`, under an edge that is that ruling moved by `e0` at its start
/// and `e1` at its end, straight between. Both are straight in `t`, so their difference is
/// `(1 - t) e0 + t e1` and its length, convex, is largest at an end: the gap is
/// `max(|e0|, |e1|)`. The chord bound's second derivative is zero along the ruling, so the
/// search closes on its first cuts, as the pin's dedicated bound does.
#[test]
fn a_pcurve_along_a_ruling_has_the_larger_end_gap() {
    let f = tilted();
    let u = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let mut p = Vec::new();
    for i in 0..5 {
        let x = f64::from(i) * 0.25;
        for y in [0.0, 1.0] {
            let q = at(
                &f,
                x,
                y + 0.3 * x * x,
                0.4 * fmath::sin(3.0 * x) * (1.0 + y),
            );
            p.push([q.x, q.y, q.z]);
        }
    }
    let s = Surface::from(NurbsSurface::new(u, v, Net::new(5, 2, p).unwrap(), None).unwrap());
    for (u0, e0, e1) in [
        (
            0.3,
            Vec3::new(1e-4, -2e-4, 5e-5),
            Vec3::new(-3e-4, 1e-4, 2e-4),
        ),
        (0.4, Vec3::new(0.0, 0.0, 0.0), Vec3::new(2e-5, 0.0, 0.0)),
        (
            0.77,
            Vec3::new(-6e-6, 1e-6, 3e-6),
            Vec3::new(1e-6, 1e-6, 1e-6),
        ),
    ] {
        let a = s.point(Point2::new(u0, 0.0)) + e0;
        let b = s.point(Point2::new(u0, 1.0)) + e1;
        let edge = nurbs(
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![[a.x, a.y, a.z], [b.x, b.y, b.z]],
            None,
        );
        let pcurve = Curve2::Line(Line2::new(Point2::new(u0, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        let truth = e0.length().max(e1.length());
        let mut budget = Budget::new(50_000_000);
        let got = pcurve_edge_gap(
            &s,
            &pcurve,
            &edge,
            &over(0.0, 1.0),
            Aim::Width(W),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        holds(got, truth);
    }
}

/// A degree 1 net in the plane `x = 0`, its `u` knots `0, 1, 2, 3, 10` with the heights `z`
/// there: the point at `(u, v)` is `(0, v, z(u))`.
fn strip(z: [f64; 5]) -> Surface {
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 10.0, 10.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let p = z
        .iter()
        .flat_map(|&z| [[0.0, 0.0, z], [0.0, 1.0, z]])
        .collect();
    Surface::from(NurbsSurface::new(u, v, Net::new(5, 2, p).unwrap(), None).unwrap())
}

fn line3(a: [f64; 3], b: [f64; 3]) -> Curve {
    nurbs(1, vec![0.0, 0.0, 1.0, 1.0], vec![a, b], None)
}

fn line2(a: [f64; 2], b: [f64; 2]) -> Curve2 {
    polyline2(&[0.0, 1.0], vec![a, b])
}

/// The polyline through `p` at the parameters `t`.
fn polyline2(t: &[f64], p: Vec<[f64; 2]>) -> Curve2 {
    let mut knots = vec![t[0]];
    knots.extend_from_slice(t);
    knots.push(t[t.len() - 1]);
    Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(1, knots).unwrap(), p, None).unwrap(),
    ))
}

fn sampled(s: &Surface, p: &Curve2, c: &Curve) -> f64 {
    (0..=1000)
        .map(|i| f64::from(i) / 1000.0)
        .map(|t| (s.point(p.point(t)) - c.point(t)).length())
        .fold(0.0, f64::max)
}

/// The pin's `a_composed_trim_across_knots_is_cut_where_it_crosses_them`: a pcurve across
/// three cells under its own image has no gap, and moved off the surface has the move.
#[test]
fn a_pcurve_across_knots_is_its_image_or_its_height() {
    let s = strip([0.0, 1.0, 2.0, 3.0, 10.0]);
    let p = line2([0.25, 0.5], [2.75, 0.5]);
    for x in [0.0, 1e-3] {
        let c = line3([x, 0.5, 0.25], [x, 0.5, 2.75]);
        holds(pgap(&s, &p, &c, over(0.0, 1.0)), x);
    }
}

/// The pin's `a_composed_trim_past_its_patchs_neighbours_is_cut_at_the_knots_or_not_bounded`:
/// a surface that rises by 100 in its first cell, or its third, and is flat in the others.
/// The pcurve's ends in one cell say nothing of the rise in another.
#[test]
fn a_pcurve_over_cells_of_other_speeds_shows_the_rise_in_each() {
    let top = line3([0.0, 0.5, 100.0], [0.0, 0.5, 100.0 + 1e-9]);
    for (z, from, rise) in [
        ([0.0, 100.0, 100.0, 100.0, 100.0], 0.25, 75.0),
        ([0.0, 0.0, 0.0, 100.0, 100.0], 2.5, 50.0),
    ] {
        let s = strip(z);
        let p = line2([from, 0.5], [9.75, 0.5]);
        let b = pgap(&s, &p, &top, over(0.0, 1.0));
        assert!(sampled(&s, &p, &top) <= b.upper(), "{b:?}");
        assert!((b.upper() - rise).abs() < 2.0 * W, "{b:?} for {rise}");
    }
}

/// The pin's `a_trim_past_the_net_end_takes_the_slack`: a pcurve a rounding past the net's
/// end is bounded at its height over the surface.
#[test]
fn a_pcurve_a_rounding_past_the_nets_end_is_its_height() {
    let (u, v) = (
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
    );
    let net = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 1.0],
        [1.0, 1.0, 1.0],
    ];
    let ramp = Surface::from(NurbsSurface::new(u, v, Net::new(2, 2, net).unwrap(), None).unwrap());
    let (end, h) = (1.0 + 1e-10, 1e-6);
    let c = line3([0.5, 0.5, 0.5 + h], [end, 0.5, end + h]);
    let b = pgap(&ramp, &line2([0.5, 0.5], [end, 0.5]), &c, over(0.0, 1.0));
    // What is past the end is within the pcurve's own excess of the end.
    assert!(
        h - 2e-10 <= b.upper() && b.upper() <= h + 2e-10 + W,
        "{b:?}"
    );
}

/// The pin's `a_trim_that_is_its_curve_taken_back_through_the_net_is_bounded_by_the_composition`:
/// a polyline in uv through a rational cylinder's knots, under the row it runs along, has no
/// gap, and that takes the spans' halvings, not the thousands of pieces of a search. Its points a few roundings past the knots
/// make no gap; a curve off the side, and a point moved along it, do.
#[test]
fn a_pcurve_taken_back_through_the_net_is_proved_a_span_at_a_time() {
    let side = scx_surface::Cylinder::new(tilted(), Length::from_mm(12.5), Sense::Forward).unwrap();
    let turn = side.domain().u.period().unwrap();
    let box_ = scx_num::extent2d::Extent2d::from_bounds(0.0, 0.0, turn, 50.0).unwrap();
    let n = Surface::Cylinder(side).to_nurbs(&box_).unwrap();
    let us = n.knot_vector(ParamAxis::U).clone();
    let mut breaks = us.knots().to_vec();
    breaks.dedup();
    let net = n.points();
    let last = net.ncols() - 1;
    let row = |off: Vec3| {
        let points = (0..net.nrows())
            .map(|i| {
                let [x, y, z] = *net.get(i, last).unwrap();
                [x + off.x, y + off.y, z + off.z]
            })
            .collect();
        let w = n.weights().unwrap();
        let w = (0..net.nrows()).map(|i| *w.get(i, last).unwrap()).collect();
        Curve::Nurbs(Arc::new(
            NurbsCurve::new(us.clone(), points, Some(w)).unwrap(),
        ))
    };
    let v = *n.knots(ParamAxis::V).last().unwrap();
    let polyline = |us: &[f64]| polyline2(&breaks, us.iter().map(|&u| [u, v]).collect());
    let s = Surface::from(n.clone());
    let whole = over(0.0, turn);
    let gap = |c: &Curve, p: &Curve2| {
        let mut budget = Budget::new(300);
        pcurve_edge_gap(&s, p, c, &whole, Aim::Width(W), &mut budget, &Stop::new()).unwrap()
    };
    let on = row(Vec3::ZERO);
    assert!(gap(&on, &polyline(&breaks)).upper() <= W);
    for sign in [1.0, -1.0] {
        let mut past = breaks.clone();
        let inner = 1..past.len() - 1;
        for x in &mut past[inner] {
            *x += sign * 8.0 * f64::EPSILON * x.abs();
        }
        assert!(gap(&on, &polyline(&past)).upper() <= W);
    }
    let off = *tilted().z() * 1e-3;
    holds(gap(&row(off), &polyline(&breaks)), 1e-3);
    // A point moved along the side: at its knot the gap is the chord of the move.
    let step = 1e-3 * (breaks[2] - breaks[1]);
    let mut along = breaks.clone();
    along[2] += step;
    let b = gap(&on, &polyline(&along));
    let seen = (s.point(Point2::new(along[2], v)) - on.point(breaks[2])).length();
    assert!(seen > 0.5 * step && seen <= b.upper(), "{b:?}, {seen}");
}

/// A traced row's last span can be one ulp long after a triple knot (row PF1602,
/// pt-7985d500: a cone's rail row ends on `[9.412419878687347, 9.412419878687349]`). On a
/// rational curve the interval evaluator's weight box over such a span reaches zero, so its
/// point is the whole line, and a piece one ulp long cannot be cut: the gap was undecided
/// however near the curve lay. The control hull of positive weights bounds it: the gap of a
/// straight rational cubic along the plane's `x` axis from the line `v = 0` is decided, and
/// holds what is read at points.
#[test]
fn a_rational_edge_s_one_ulp_last_span_is_bounded_by_its_hull() {
    let a = 9.412419878687347_f64;
    let b = f64::from_bits(a.to_bits() + 1);
    let knots = vec![0.0, 0.0, 0.0, 0.0, 4.7, 4.7, 4.7, a, a, a, b, b, b, b];
    let n = knots.len() - 4;
    let points: Vec<[f64; 3]> = (0..n)
        .map(|i| [b * i as f64 / (n - 1) as f64, 0.0, 0.0])
        .collect();
    let weights: Vec<f64> = (0..n).map(|i| 1.0 + 0.1 * i as f64).collect();
    let curve = Curve::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, Some(weights)).unwrap(),
    ));
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let plane = Surface::Plane(Plane::new(frame));
    let along = |t: f64| plane.point(Point2::new(t, 0.0)) - plane.point(Point2::new(0.0, 0.0));
    let x = along(1.0);
    let pcurve =
        Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0 / x.length(), 0.0)).unwrap());
    let got = pcurve_edge_gap(
        &plane,
        &pcurve,
        &curve,
        &over(0.0, b),
        Aim::Against(100.0),
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(got.upper().is_finite() && got.upper() <= 100.0, "{got:?}");
    for t in [0.0, 1.0, 4.7, 8.0, a, b] {
        let d = (plane.point(pcurve.point(t)) - curve.point(t)).length();
        assert!(d <= got.upper(), "t {t}: {d} past {got:?}");
    }
}

/// One search asked an allowance's question and then a width (`curve_surface_gap_then`,
/// row SD157): past the allowance, the second bracket is the one a search to the width
/// alone ends at, to the bit, and it costs fewer units than the two searches apart; within
/// it, no second bracket is given. The bowed quartic above, on the plane and on the patch,
/// with the allowance under the gap, at it to within a width, and over it.
#[test]
fn a_search_asked_an_allowance_then_a_width_ends_where_the_width_alone_does() {
    let f = tilted();
    let (k, eps) = (8.0e-4_f64, 1.0e-6_f64);
    let z = [
        0.0,
        k * eps / 4.0,
        k * eps / 3.0,
        k * (eps + 1.0) / 4.0,
        0.0,
    ];
    let local: Vec<(f64, f64, f64)> = z
        .iter()
        .enumerate()
        .map(|(i, &z)| (0.2 + 0.5 * i as f64 / 4.0, 0.5, z))
        .collect();
    let c = nurbs(
        4,
        vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        pts(&f, &local),
        None,
    );
    let peak = (0..=1_000_000)
        .map(|i| {
            let u = f64::from(i) / 1e6;
            k * u * (1.0 - u) * (u * u + eps)
        })
        .fold(0.0_f64, f64::max);
    let o = over(0.0, 1.0);
    let stop = Stop::new();
    let width = 1e-3 * peak;
    for s in [Surface::Plane(Plane::new(f)), patch(&f)] {
        for allowance in [0.5 * peak, peak + 0.5 * width, 2.0 * peak] {
            let past = |b: Bracket| b.exceeds(allowance) != Some(false);
            let mut once = Budget::new(50_000_000);
            let (first, second) = curve_surface_gap_then(
                &c,
                &o,
                &s,
                Aim::Against(allowance),
                Aim::Width(width),
                past,
                &mut once,
                &stop,
            )
            .unwrap();
            let mut apart = Budget::new(50_000_000);
            let alone = curve_surface_gap(&c, &o, &s, Aim::Against(allowance), &mut apart, &stop);
            let alone = alone.unwrap();
            assert_eq!(
                first.exceeds(allowance),
                alone.exceeds(allowance),
                "{s:?} {allowance}"
            );
            if first.exceeds(allowance) == Some(false) {
                assert!(allowance >= peak, "{first:?} {allowance}");
                assert!(second.is_none());
                continue;
            }
            let second = second.expect("past the allowance, the width is asked");
            let fresh = curve_surface_gap(&c, &o, &s, Aim::Width(width), &mut apart, &stop);
            let fresh = fresh.unwrap();
            assert_eq!(
                (second.lower().to_bits(), second.upper().to_bits()),
                (fresh.lower().to_bits(), fresh.upper().to_bits()),
                "{s:?} {allowance}: {second:?} {fresh:?}"
            );
            assert!(
                second.lower() <= peak + 1e-15 && peak <= second.upper() + 1e-15,
                "{second:?} {peak}"
            );
            assert!(
                once.used() < apart.used(),
                "{s:?} {allowance}: {} once, {} apart",
                once.used(),
                apart.used()
            );
        }
    }
}

/// A traced edge of many short polynomial spans over its own pcurve on a plane, lifted off
/// it by `h` along the normal, has the gap `h` at every parameter (an affine map takes the
/// pcurve's control points to the edge's less the lift). Its interval jets are finite on
/// every piece, so the gap is bounded by them alone (row PF2578: the control hulls are met
/// only where they are not, as on a rational span one ulp long, the test above), and holds
/// `h` to the width asked, on and off the plane.
#[test]
fn a_traced_edge_over_its_pcurve_is_its_lift() {
    let f = tilted();
    let plane = Surface::Plane(Plane::new(f));
    let spans = 300;
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend([1.0; 4]);
    let n = knots.len() - 4;
    let uv: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let s = i as f64 / (n - 1) as f64;
            [3.0 * s, 0.4 * fmath::sin(7.0 * s) + 0.05 * (i % 3) as f64]
        })
        .collect();
    let pcurve = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots.clone()).unwrap(), uv.clone(), None).unwrap(),
    ));
    for h in [0.0, 1e-3, 0.25] {
        let local: Vec<(f64, f64, f64)> = uv.iter().map(|&[x, y]| (x, y, h)).collect();
        let edge = nurbs(3, knots.clone(), pts(&f, &local), None);
        holds(pgap(&plane, &pcurve, &edge, over(0.0, 1.0)), h);
    }
}
