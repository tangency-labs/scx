// Written for solidcorex. Apache-2.0.
//! The seam angle's truth tests: the pin's own cases (`query::seam_bound`'s tests) and
//! seams whose angle is known in closed form.

use std::f64::consts::{FRAC_PI_2, PI};

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;
use crate::gap::{Aim, Bracket, GapError};
use crate::{Cylinder, Surface, seam_angle};

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn line(p: Point3, d: Vec3) -> Curve {
    Curve::Line(Line::new(p, d).unwrap())
}

/// The x axis from 0 to 1 (with `over(0, 1)`).
fn x_axis() -> Curve {
    line(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
}

/// The graph `z = f(x, y)` over `x` in `[0, 1]`, `y` in `[y0, y1]`, a biquadratic Bezier
/// patch with `u = x`: exact for `f` of degree at most 2 in each.
fn graph(f: impl Fn(f64, f64) -> f64, y0: f64, y1: f64) -> NurbsSurface<3> {
    let xs = [0.0, 0.5, 1.0];
    let ys = [y0, y0 + (y1 - y0) / 2.0, y1];
    // the Bernstein coefficients of a quadratic from its values at 0, 1/2, 1
    let bern = |v: [f64; 3]| [v[0], 2.0 * v[1] - (v[0] + v[2]) / 2.0, v[2]];
    let vals: Vec<[f64; 3]> = xs.iter().map(|&x| bern(ys.map(|y| f(x, y)))).collect();
    let mut pts = Vec::new();
    // rows in u (x), along v (y): z control is bern in x of bern in y
    let mut z = [[0.0; 3]; 3];
    for j in 0..3 {
        let c = bern([vals[0][j], vals[1][j], vals[2][j]]);
        for i in 0..3 {
            z[i][j] = c[i];
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            pts.push([xs[i], ys[j], z[i][j]]);
        }
    }
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap()
}

/// The pin's leaning sheet `z = y (a + b x^2)`, `y` in `[-1, 1]`: along the x axis its
/// normal leans `atan(a + b x^2)` from the z axis.
fn leaning(a: f64, b: f64) -> NurbsSurface<3> {
    graph(|x, y| y * (a + b * x * x), -1.0, 1.0)
}

fn run(curve: &Curve, o: Extent1d, sides: [&NurbsSurface<3>; 2], aim: Aim) -> Bracket {
    seam_angle(
        curve,
        &o,
        sides,
        aim,
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap()
}

/// `b` holds `truth`, with the rounding of `truth` itself.
fn holds(b: Bracket, truth: f64) {
    let slack = 1e-13;
    assert!(
        b.lower() <= truth + slack && truth <= b.upper() + slack,
        "{b:?} does not hold {truth}"
    );
}

#[test]
fn two_planes() {
    let (flat, tilted) = (leaning(0.0, 0.0), leaning(1e-3, 0.0));
    let b = run(
        &x_axis(),
        over(0.0, 1.0),
        [&flat, &tilted],
        Aim::Width(1e-9),
    );
    holds(b, fmath::atan(1e-3));
    assert!(b.width() < 1e-9, "{b:?}");
}

#[test]
fn leaning_sides() {
    let (a, bb) = (1e-3, 2e-3);
    let (flat, lean) = (leaning(0.0, 0.0), leaning(a, bb));
    let most = fmath::atan(a + bb);
    let b = run(&x_axis(), over(0.0, 1.0), [&flat, &lean], Aim::Width(1e-8));
    holds(b, most);
    assert!(b.upper() <= most + 1e-7, "{b:?}");
    // over the first half the largest is at x = 1/2
    let half = fmath::atan(a + 0.25 * bb);
    let b = run(&x_axis(), over(0.0, 0.5), [&flat, &lean], Aim::Width(1e-8));
    holds(b, half);
    assert!(b.upper() < most, "{b:?}");
}

#[test]
fn turning_together() {
    // both sides turn with x; the angle between them is largest at x = 0, atan(e)
    let (bb, e) = (0.5, 1e-3);
    let (one, two) = (leaning(0.0, bb), leaning(e, bb));
    let truth = fmath::atan(e);
    let limit = 1.2 * truth;
    let b = run(&x_axis(), over(0.0, 1.0), [&one, &two], Aim::Against(limit));
    assert_eq!(b.exceeds(limit), Some(false), "{b:?}");
    holds(b, truth);
    // a short piece: the cones alone are wider than the limit, fact 4 closes it
    let (ta, tb) = (0.5, 0.5 + 1.0 / 64.0);
    let curve = x_axis();
    let field = Seam::new(&curve, [&one, &two], limit);
    let mut budget = Budget::new(1_000_000);
    let stop = Stop::new();
    let (_, fa) = field.at(ta, &mut budget, &stop).unwrap();
    let (_, fb) = field.at(tb, &mut budget, &stop).unwrap();
    let up = field.over((ta, fa), (tb, fb), &mut budget, &stop).unwrap();
    assert!(up <= limit, "{up}");
    let w = |f: Feet| f.uv.map(|p| [lift(p.x), lift(p.y)]);
    let hull = |k: usize| [w(fa)[k][0].hull(w(fb)[k][0]), w(fa)[k][1].hull(w(fb)[k][1])];
    let c = vec([Ivl::new(ta, tb), lift(0.0), lift(0.0)]);
    let [cone1, cone2] = field
        .both_cones([hull(0), hull(1)], [1e-15, 1e-15], c, &mut budget, &stop)
        .unwrap()
        .unwrap();
    let cones = cones_bracket(&cone1, &cone2).upper();
    assert!(cones > limit, "the cones alone close it: {cones}");
    // not proved below the truth
    let below = truth * (1.0 - 1e-6);
    let b = run(&x_axis(), over(0.0, 1.0), [&one, &two], Aim::Against(below));
    assert_eq!(b.exceeds(below), Some(true), "{b:?}");
}

#[test]
fn triangle_apex() {
    // a bilinear net whose v = 1 side is one point (1, 0, 0): the plane through (0, 0, 0),
    // (1, 0, 0), (0, 1, a), leaning atan(a), against the flat sheet
    let a = 2e-3;
    let apex = [1.0, 0.0, 0.0];
    let pts = vec![[0.0, 0.0, 0.0], apex, [0.0, 1.0, a], apex];
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let tri = NurbsSurface::new(k(), k(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    let flat = leaning(0.0, 0.0);
    let truth = fmath::atan(a);
    // near the apex the cones are fact 3's, each part's normal within about a / 32 of its
    // centre's, so the bracket is no narrower than that: asked against the pin's limit
    let limit = truth + 1e-4;
    let b = run(
        &x_axis(),
        over(0.0, 1.0),
        [&tri, &flat],
        Aim::Against(limit),
    );
    holds(b, truth);
    assert_eq!(b.exceeds(limit), Some(false), "{b:?}");
}

#[test]
fn nearest_box_narrows() {
    let flat = leaning(0.0, 0.0);
    let side = Side::new(&flat);
    // inside: x = u, y = 2 v - 1, the nearest point of (0.3, 0.3, 1e-3) is (0.3, 0.65)
    let c = vec([0.3, 0.3, 1e-3].map(lift));
    let b = nearest_box(&side, [Ivl::new(0.25, 0.35), Ivl::new(0.6, 0.7)], c);
    assert!(
        b[0].lo <= 0.3 && 0.3 <= b[0].hi && b[0].hi - b[0].lo < 1e-9,
        "{b:?}"
    );
    assert!(
        b[1].lo <= 0.65 && 0.65 <= b[1].hi && b[1].hi - b[1].lo < 1e-9,
        "{b:?}"
    );
    // past the u = 0 edge: the nearest point of (-1e-3, 0.3, 0) is on it, (0, 0.65)
    let c = vec([-1e-3, 0.3, 0.0].map(lift));
    let b = nearest_box(&side, [Ivl::new(-0.05, 0.05), Ivl::new(0.6, 0.7)], c);
    assert!(b[0].lo == 0.0 && b[0].hi < 1e-9, "{b:?}");
    assert!(
        b[1].lo <= 0.65 && 0.65 <= b[1].hi && b[1].hi - b[1].lo < 1e-9,
        "{b:?}"
    );
}

#[test]
fn right_angle_is_open() {
    let x = vec([1.0, 0.0, 0.0].map(lift));
    let y = vec([0.0, 1.0, 0.0].map(lift));
    let b = cones_bracket(&[Cone { n: x, delta: 0.0 }], &[Cone { n: y, delta: 0.0 }]);
    assert_eq!((b.lower(), b.upper()), (0.0, FRAC_PI_2));
}

#[test]
fn bad_aim() {
    let flat = leaning(0.0, 0.0);
    let r = seam_angle(
        &x_axis(),
        &over(0.0, 1.0),
        [&flat, &flat],
        Aim::Width(0.0),
        &mut Budget::new(1000),
        &Stop::new(),
    );
    assert!(matches!(r, Err(GapError::BadAim { .. })), "{r:?}");
}

#[test]
fn same_sheet_is_zero() {
    let lean = leaning(1e-3, 2e-3);
    let b = run(
        &x_axis(),
        over(0.0, 1.0),
        [&lean, &lean],
        Aim::Against(1e-9),
    );
    assert_eq!(b.exceeds(1e-9), Some(false), "{b:?}");
}

#[test]
fn cylinder_seam() {
    // a cylinder's two halves meet along the lines at angles 0 and pi: the angle there is 0
    let f = Frame::new(
        Point3::new(1.0, 2.0, -3.0),
        Vec3::new(0.3, -0.2, 0.9),
        Vec3::new(1.0, 0.1, 0.0),
    )
    .unwrap();
    let r = 2.0;
    let cyl = Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    let half = |a: f64, b: f64| cyl.to_nurbs(&Extent2d::from_bounds(a, 0.0, b, 3.0).unwrap());
    // u is arc length, period 2 pi r; the halves meet at u = pi r and at 0 = 2 pi r
    let p = PI * r;
    let (one, two) = (half(0.0, p).unwrap(), half(p, 2.0 * p).unwrap());
    for at in [p, 0.0] {
        let seam = line(cyl.point(Point2::new(at, 0.0)), *f.z());
        let b = run(&seam, over(0.0, 3.0), [&one, &two], Aim::Against(1e-6));
        assert_eq!(b.exceeds(1e-6), Some(false), "{b:?}");
        holds(b, 0.0);
    }
}

#[test]
fn kinked_join() {
    // two patches on either side of the x axis: flat for y > 0, and for y < 0 a sheet
    // leaving at slope s and curving away; the angle is atan(s) all along
    let s = 0.3;
    let flat = graph(|_, _| 0.0, 0.0, 1.0);
    let bent = graph(|x, y| -s * y + 0.4 * y * y * (1.0 + x), -1.0, 0.0);
    let truth = fmath::atan(s);
    let b = run(&x_axis(), over(0.0, 1.0), [&flat, &bent], Aim::Width(1e-8));
    holds(b, truth);
    assert!(b.width() < 1e-8, "{b:?}");
    // the same join, asked against a limit either side of the truth
    let b = run(
        &x_axis(),
        over(0.0, 1.0),
        [&flat, &bent],
        Aim::Against(truth * 1.001),
    );
    assert_eq!(b.exceeds(truth * 1.001), Some(false), "{b:?}");
    let b = run(
        &x_axis(),
        over(0.0, 1.0),
        [&flat, &bent],
        Aim::Against(truth * 0.999),
    );
    assert_eq!(b.exceeds(truth * 0.999), Some(true), "{b:?}");
}

#[test]
fn g1_join() {
    // two patches tangent along the x axis (the same z_y there), curving differently
    // away from it: angle 0, proved under a small limit
    let (a, bb) = (0.2, 0.1);
    let one = graph(|x, y| y * (a + bb * x * x) + 0.5 * y * y, 0.0, 1.0);
    let two = graph(
        |x, y| y * (a + bb * x * x) - 0.3 * y * y * (1.0 + x),
        -1.0,
        0.0,
    );
    let limit = 1e-6;
    let b = run(&x_axis(), over(0.0, 1.0), [&one, &two], Aim::Against(limit));
    assert_eq!(b.exceeds(limit), Some(false), "{b:?}");
    holds(b, 0.0);
}

#[test]
fn an_apex_is_regular_only_where_its_normal_has_a_limit() {
    // the triangle's v = 1 side: the row beside it spans a segment off the apex, so the
    // fan's normal is one line there
    let apex = [1.0, 0.0, 0.0];
    let k1 = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let pts = vec![[0.0, 0.0, 0.0], apex, [0.0, 1.0, 0.0], apex];
    let tri = NurbsSurface::new(k1(), k1(), Net::new(2, 2, pts).unwrap(), None).unwrap();
    let found = apexes(&tri);
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(found[0].regular, "{found:?}");
    // quadratic across: the row beside the apex starts at the apex, so `S_t` vanishes at
    // the u = 0 end of the side and the net proves nothing there
    let k2 = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = vec![
        [0.0, 0.0, 0.0],
        apex,
        apex,
        [0.0, 1.0, 0.0],
        [0.5, 1.0, 0.2],
        apex,
    ];
    let pinched = NurbsSurface::new(k1(), k2(), Net::new(2, 3, pts).unwrap(), None).unwrap();
    let found = apexes(&pinched);
    assert_eq!(found.len(), 1, "{found:?}");
    assert!(!found[0].regular, "{found:?}");
}

/// A positive proof and the search for a counterexample have different
/// stopping points. At x = 1 the last row is very short, not collapsed.
/// The point bound is open and cutting the whole seam cannot change it.
#[test]
fn a_station_can_preclude_a_rail_proof_without_proving_a_crease() {
    let k = || KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    let plane = |width| {
        let points = vec![[0., 0., 0.], [0., 1., 0.], [1., 0., 0.], [1., width, 0.]];
        NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap()
    };
    let test = |width, budget: &mut Budget, stop: &Stop| {
        crate::seam_proved_within(
            &x_axis(),
            &over(0., 1.),
            [&plane(1.), &plane(width)],
            5. * PI / 180.,
            budget,
            stop,
        )
    };
    let stop = Stop::new();
    assert!(!test(1e-16, &mut Budget::new(500), &stop).unwrap());
    // Both an ordinary trapezoid and an exactly collapsed, regular
    // apex can still be proved over the entire interval.
    for width in [0.25, 0.] {
        assert!(test(width, &mut Budget::new(500), &stop).unwrap());
    }
    assert!(matches!(
        test(1e-16, &mut Budget::new(0), &stop),
        Err(GapError::Undecided {
            why: Short::Exhausted(_),
            ..
        })
    ));
    stop.set();
    assert!(matches!(
        test(1e-16, &mut Budget::unlimited(), &stop),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        })
    ));
}

/// The short proof says yes exactly where the full two-sided search ends with its upper end
/// within the limit, whichever station is the open one: a point's upper end is never lowered,
/// so nothing the full search would prove is lost by ending early.
#[test]
fn a_rail_proof_is_yes_exactly_where_the_full_search_bounds_the_angle() {
    let limit = 5. * PI / 180.;
    let stop = Stop::new();
    let k = || KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
    // A flat strip along the x axis, its row at the middle knot or at an end `width` wide,
    // turned about the axis by `turn`.
    let strip = |widths: [f64; 3], turn: f64| {
        let (y, z) = (fmath::cos(turn), fmath::sin(turn));
        let rows = [0., 0.5, 1.].into_iter().zip(widths);
        let points = rows
            .flat_map(|(x, w)| [[x, 0., 0.], [x, w * y, w * z]])
            .collect();
        let along = KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap();
        NurbsSurface::new(along, k(), Net::new(3, 2, points).unwrap(), None).unwrap()
    };
    // the x axis cut at 0.5 where the middle row is, as an edge on that knot line would be
    let axis = Curve::Nurbs(
        scx_nurbs::NurbsCurve::new(
            KnotVector::new(1, vec![0., 0., 0.5, 1., 1.]).unwrap(),
            vec![[0., 0., 0.], [0.5, 0., 0.], [1., 0., 0.]],
            None,
        )
        .unwrap()
        .into(),
    );
    let flat = strip([1.; 3], PI);
    let mut answers = [0, 0];
    for widths in [
        [1., 1., 1.],
        [0.25, 1., 0.25],
        [1., 1., 0.],
        [1., 1., 1e-16],
        [1e-16, 1., 1.],
        [1., 1e-16, 1.],
        [1., 1., 1e-9],
    ] {
        for turn in [0., 0.5 * limit, 0.99 * limit, 1.01 * limit, 2. * limit, 1.] {
            let side = strip(widths, turn);
            let sides = [&flat, &side];
            let mut whole = Budget::new(1 << 20);
            let full = seam_angle(
                &axis,
                &over(0., 1.),
                sides,
                Aim::Against(limit),
                &mut whole,
                &stop,
            );
            let full = matches!(full, Ok(b) if b.exceeds(limit) == Some(false));
            let mut short = Budget::new(1 << 20);
            let got =
                crate::seam_proved_within(&axis, &over(0., 1.), sides, limit, &mut short, &stop);
            let got = matches!(got, Ok(true));
            assert_eq!(got, full, "{widths:?} turned {turn}");
            assert!(!got || turn < limit, "{widths:?} turned {turn}: a crease");
            assert!(short.used() <= whole.used(), "{widths:?} turned {turn}");
            answers[usize::from(got)] += 1;
        }
    }
    assert!(answers.iter().all(|&n| n > 5), "{answers:?}");
}
