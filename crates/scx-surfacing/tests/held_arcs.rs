// Written for solidcorex. Apache-2.0.
//! A boundary surface held against a face along an arc of more pieces than one (#3793): the
//! arc's weight has a kink where its pieces meet, the arc and the surface have none.
#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_curve::{Circle, Curve, Line};
use scx_make::{AcrossFace, Bound, EndOrder, PatchSide, loft_curves_across};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::certificate::SpanBound;
use scx_surface::{Cylinder, Sphere, Surface};
use scx_surfacing::bridge::{BoundaryCurve, CurveSource, boundary_surface};

/// The pipe's radius, the upper arc's, and its height over the rim.
const R: f64 = 10.0;
const TOP: f64 = 6.0;
const UP: f64 = 15.0;

fn frame(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

fn extent(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn edge_at(b: &Brep, at: Point3) -> EdgeId {
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let x = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                curve.point(x).distance(at) < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The parameter of `wall` at the angle `a` about z: it runs evenly only from quarter to quarter.
fn round(wall: &Cylinder, a: f64) -> f64 {
    let (mut lo, mut hi) = (-PI * R, PI * R);
    for _ in 0..200 {
        let mid = f64::midpoint(lo, hi);
        let p = wall.point(Point2::new(mid, 0.0));
        let at = p.y.atan2(p.x);
        if at < a {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    f64::midpoint(lo, hi)
}

/// The wall of a pipe about z from `-half` to `half`, 20 long, its rim at z = 0, held at the rim.
fn rim(half: f64, order: EndOrder) -> BoundaryCurve {
    let wall = Cylinder::new(frame(0.0), Length::from_mm(R), Sense::Forward).unwrap();
    let bound = Bound::Box(Extent2d::from_intervals(
        extent(round(&wall, -half), round(&wall, half)),
        extent(-20.0, 0.0),
    ));
    let body = scx_make::face(
        &Surface::Cylinder(wall),
        &bound,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    BoundaryCurve {
        source: CurveSource::Edge {
            edge: edge_at(&body, Point3::new(R, 0.0, 0.0)),
            body,
        },
        order,
        strength: None,
    }
}

fn free(curve: Curve, over: Extent1d) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(curve, over)),
        order: EndOrder::G0,
        strength: None,
    }
}

/// The upper arc from `-half` to `half`, its circle drawn from the angle `from`, where its
/// pieces meet.
fn top_from(half: f64, from: f64) -> BoundaryCurve {
    let (s, c) = from.sin_cos();
    let frame = Frame::new(Point3::new(0.0, 0.0, UP), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let c = Circle::new(frame, Length::from_mm(TOP), Sense::Forward).unwrap();
    free(Curve::Circle(c), extent(-half - from, half - from))
}

fn top(half: f64) -> BoundaryCurve {
    top_from(half, 0.0)
}

/// How far the refit of a curve that is run by its length may be off it: an eighth of the
/// resolution, and a rounding.
const REFIT: f64 = 1.25e-6 + 1e-8;

/// The surface runs on from the pipe: along the rim its normal is the pipe's, within the
/// 1e-4 its tangent across is fitted to.
fn runs_on_from_the_pipe(u: &[BoundaryCurve], v: &[BoundaryCurve], what: &str) {
    let made = boundary_surface(u, v, &mut PlainCx::new().cx(&Document::default())).unwrap();
    let face = made.body.face(made.faces.face).unwrap();
    for i in 0..=200 {
        let at = Point2::new(f64::from(i) / 200.0, 0.0);
        let sides = [
            if i == 200 {
                Approach::Below
            } else {
                Approach::Above
            },
            Approach::Above,
        ];
        let n = face.surface().normal(at, sides).unwrap().as_vec();
        let p = face.surface().point(at);
        let out = Vec3::new(p.x / R, p.y / R, 0.0);
        assert!(
            p.z.abs() < REFIT && (p.x.hypot(p.y) - R).abs() < REFIT,
            "{what}: {p:?}"
        );
        assert!(
            n.cross(out).length() < 2e-4,
            "{what} at {i}: {n:?}, not {out:?}"
        );
    }
}

/// The largest angle, in degrees, between the normals on both sides of the surface's knots along
/// the arcs, read at 101 places across: the full check looks for a crease at fewer.
fn turn(surface: &Surface) -> f64 {
    let Surface::Nurbs(net) = surface else {
        return 0.0;
    };
    let mut worst = 0.0_f64;
    for &u in net.knots(ParamAxis::U) {
        for i in 0..=100 {
            let at = Point2::new(u, (f64::from(i) / 100.0).clamp(1e-4, 1.0 - 1e-4));
            let on = |side| surface.normal(at, [side, Approach::Above]);
            if let (Some(a), Some(b)) = (on(Approach::Below), on(Approach::Above)) {
                let (a, b) = (a.as_vec(), b.as_vec());
                worst = worst.max(a.cross(b).length().atan2(a.dot(b)).to_degrees());
            }
        }
    }
    worst
}

/// The area of the surface through `u` and `v`, without a crease and its full check clean.
fn clean_area(u: &[BoundaryCurve], v: &[BoundaryCurve], what: &str) -> f64 {
    let doc = Document::default();
    let made = boundary_surface(u, v, &mut PlainCx::new().cx(&doc))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let check = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(check.list.is_empty(), "{what}: {:?}", check.list);
    let turn = turn(made.body.face(made.faces.face).unwrap().surface());
    assert!(turn < 1e-3, "{what}: a crease of {turn} degrees");
    assert!(check.undecided.is_empty(), "{what}: {:?}", check.undecided);
    area(
        &made.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::new(u64::MAX),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The area of the section `at(t) = (r, z, r', z')`, `t` from 0 to 1, turned through `angle`
/// about z: `angle` times the integral of `r |(r', z')|`, by the midpoint rule.
fn turned(angle: f64, at: impl Fn(f64) -> [f64; 4]) -> f64 {
    let n = 200_000;
    let sum: f64 = (0..n)
        .map(|i| {
            let [r, _, dr, dz] = at((f64::from(i) + 0.5) / f64::from(n));
            r * dr.hypot(dz)
        })
        .sum();
    angle * sum / f64::from(n)
}

/// The section of the neck over the pipe. It starts straight up with the chord's length
/// `c = sqrt(4^2 + 15^2)` and ends on the upper arc with nothing held there, so with G1 it is the
/// quadratic `r = 10 - 4 t^2`, `z = c t + (15 - c) t^2`; with G2 its curvature starts at 0, the
/// pipe's along its lines, so it is the cubic with `t^3` in place of `t^2`.
fn neck(order: EndOrder, t: f64) -> [f64; 4] {
    let c = (R - TOP).hypot(UP);
    let (p, dp) = if order == EndOrder::G2 {
        (t * t * t, 3.0 * t * t)
    } else {
        (t * t, 2.0 * t)
    };
    [
        R - (R - TOP) * p,
        c * t + (UP - c) * p,
        -(R - TOP) * dp,
        c + (UP - c) * dp,
    ]
}

/// The necks over a quarter, a third, half and three quarters of a pipe run on from it, with
/// the area of their section turned about the axis. The half pipe's two arcs are cut into the
/// same pieces, so there the surface is the section turned; elsewhere their parameters run
/// apart by a little between the pieces' ends, hence the wider bound.
#[test]
fn a_neck_held_at_a_pipes_rim() {
    for order in [EndOrder::G1, EndOrder::G2] {
        for (what, half, near) in [
            ("a quarter", 0.25 * PI, 1e-4),
            ("a third", PI / 3.0, 1e-4),
            ("half", 0.5 * PI, 1e-8),
            ("three quarters", 0.75 * PI, 1e-4),
        ] {
            let what = format!("{what}, {order:?}");
            let u = [rim(half, order), top(half)];
            let got = clean_area(&u, &[], &what);
            let want = turned(2.0 * half, |t| neck(order, t));
            assert!(
                (got - want).abs() < near * want,
                "{what}: {got}, not {want}"
            );
            runs_on_from_the_pipe(&u, &[], &what);
        }
    }
}

/// The upper circle drawn from another place: its pieces meet beside the rim's, from 30 degrees
/// away down to a rounding. It is the same arc, so the same neck. (80 degrees each way, so
/// that no arc ends beside the place where its circle is cut.)
#[test]
fn pieces_that_meet_beside_each_other() {
    let half = 80.0_f64.to_radians();
    let want = turned(2.0 * half, |t| neck(EndOrder::G1, t));
    for degrees in [
        30.0_f64, 1.0, 0.01, 1e-4, 3e-5, 1e-5, 6e-6, 3e-6, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12, 1e-14,
        -1e-5, -1e-6, -1.0,
    ] {
        let what = format!("drawn from {degrees} degrees");
        let u = [
            rim(half, EndOrder::G1),
            top_from(half, degrees.to_radians()),
        ];
        let got = clean_area(&u, &[], &what);
        assert!(
            (got - want).abs() < 1e-5 * want,
            "{what}: {got}, not {want}"
        );
        runs_on_from_the_pipe(&u, &[], &what);
    }
}

/// An arc at the height `z` of radius `r` over half the pipe, its circle drawn from `from`.
fn arc_over(r: f64, z: f64, from: f64) -> BoundaryCurve {
    let (s, c) = from.sin_cos();
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
    free(Curve::Circle(c), extent(-0.5 * PI - from, 0.5 * PI - from))
}

/// Arcs cut in as many ways have as many weights: the surface through them has no crease.
///
/// Through three the section is the cubic from (10, 0) by (9, 8) at 1/2 to (8, 16), starting
/// straight up with twice the step's length `c = sqrt(65)`: `r = 10 - 6 t^2 + 4 t^3` and
/// `z = 2 c t + (48 - 6 c) t^2 + (4 c - 32) t^3`.
#[test]
fn a_neck_through_arcs_cut_in_other_places() {
    let mut u = vec![rim(0.5 * PI, EndOrder::G1)];
    for i in 1..6 {
        let i = f64::from(i);
        u.push(arc_over(R - i, 8.0 * i, 0.2 * i));
        let what = format!("{} arcs", u.len());
        let got = clean_area(&u, &[], &what);
        if u.len() == 3 {
            let c = 65.0_f64.sqrt();
            let want = turned(PI, |t| {
                [
                    10.0 - 6.0 * t * t + 4.0 * t * t * t,
                    0.0,
                    -12.0 * t + 12.0 * t * t,
                    2.0 * c + 2.0 * (48.0 - 6.0 * c) * t + 3.0 * (4.0 * c - 32.0) * t * t,
                ]
            });
            assert!(
                (got - want).abs() < 1e-5 * want,
                "{what}: {got}, not {want}"
            );
        }
        runs_on_from_the_pipe(&u, &[], &what);
    }
}

/// More arcs cut in as many ways than a surface's degree could take the weights of (14 at the
/// most): run by their lengths they have no weights, and the surface has no crease.
#[test]
fn many_arcs_cut_in_other_places_are_one_smooth_surface() {
    for half in [0.35, 0.5 * PI] {
        let mut u = vec![rim(half, EndOrder::G1)];
        for i in 1..20 {
            let i = f64::from(i);
            let from = 0.05 * half * i;
            let (s, c) = from.sin_cos();
            let at = Point3::new(0.0, 0.0, 5.0 * i);
            let frame = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
            let arc = Circle::new(frame, Length::from_mm(R - 0.25 * i), Sense::Forward).unwrap();
            let over = extent(-half - from, half - from);
            u.push(free(Curve::Circle(arc), over));
            if [3, 10, 14, 15, 16, 20].contains(&u.len()) {
                let what = format!("{} arcs, half {half}", u.len());
                clean_area(&u, &[], &what);
                runs_on_from_the_pipe(&u, &[], &what);
            }
        }
    }
}

/// The upper arc as a spline of two pieces, a fifth and four fifths of it, that meet at the
/// parameter `knot`.
fn two_pieces(half: f64, knot: f64) -> BoundaryCurve {
    two_pieces_of(TOP, half, knot)
}

/// [`two_pieces`] of an arc of radius `r`.
fn two_pieces_of(r: f64, half: f64, knot: f64) -> BoundaryCurve {
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    let mut put = |a: f64, w: f64| {
        points.push([r * a.cos() / w, r * a.sin() / w, UP]);
        weights.push(w);
    };
    let cut = -0.6 * half;
    put(-half, 1.0);
    put(-0.8 * half, (0.2 * half).cos());
    put(cut, 1.0);
    put(0.2 * half, (0.8 * half).cos());
    put(half, 1.0);
    let knots = vec![0.0, 0.0, 0.0, knot, knot, 1.0, 1.0, 1.0];
    let knots = KnotVector::new(2, knots).unwrap();
    let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
    free(Curve::Nurbs(Arc::new(c)), extent(0.0, 1.0))
}

/// An arc of two pieces, a fifth and four fifths of it, is the same arc wherever in the parameter
/// they meet, also where one runs four times as fast as the other: the same neck, without a crease.
#[test]
fn a_curve_that_changes_its_speed() {
    for half in [0.35, 0.5 * PI] {
        let want = turned(2.0 * half, |t| neck(EndOrder::G1, t));
        for knot in [0.2, 0.5, 0.9] {
            let u = [rim(half, EndOrder::G1), two_pieces(half, knot)];
            let what = format!("half {half}, meeting at {knot}");
            let got = clean_area(&u, &[], &what);
            assert!(
                (got - want).abs() < 1e-5 * want,
                "{what}: {got}, not {want}"
            );
            runs_on_from_the_pipe(&u, &[], &what);
        }
    }
}

/// A pipe carried on by lines up from its rim to an arc of its own radius, in two pieces that keep
/// no pace: the sheet is the pipe, `10 (2 half) 15`. The line in the middle stands where the
/// pieces meet, a little beside that, and elsewhere.
#[test]
fn a_pipe_carried_on_through_lines_is_the_pipe() {
    let line = |a: f64| {
        let (y, x) = a.sin_cos();
        let points = [0.0, UP].map(|z| [R * x, R * y, z]).to_vec();
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(knots, points, None).unwrap();
        free(Curve::Nurbs(Arc::new(c)), extent(0.0, 1.0))
    };
    for half in [0.35, 0.25 * PI, 0.5 * PI] {
        for order in [EndOrder::G1, EndOrder::G2] {
            for beside in [0.0, 1e-14, 1e-9, 1e-7, 0.6 * half, 0.6131 * half] {
                let what = format!("half {half}, {order:?}, {beside} beside");
                let u = [rim(half, order), two_pieces_of(R, half, 0.5)];
                let v = [-half, -0.6 * half + beside, half].map(line);
                for v in [&v[..], &[v[2].clone(), v[1].clone(), v[0].clone()]] {
                    let got = clean_area(&u, v, &what);
                    let want = R * 2.0 * half * UP;
                    assert!(
                        (got - want).abs() < 1e-5 * want,
                        "{what}: {got}, not {want}"
                    );
                }
                runs_on_from_the_pipe(&u, &v, &what);
            }
        }
    }
}

/// A pipe's rim, the arc over it, and five lines up from the rim: at its ends, a quarter of the way
/// in from each, and in the middle, the fourth moved by `6 off` of the half angle.
fn five_lines(half: f64, order: EndOrder, off: f64) -> [Vec<BoundaryCurve>; 2] {
    let v = [-1.0, -0.5, 0.0, 0.5 + 6.0 * off, 1.0].map(|x| {
        let (s, c) = f64::sin_cos(half * x);
        let foot = Point3::new(R * c, R * s, 0.0);
        free(
            Curve::Line(Line::new(foot, Vec3::Z).unwrap()),
            extent(0.0, UP),
        )
    });
    let c = Circle::new(frame(UP), Length::from_mm(R), Sense::Forward).unwrap();
    let u = vec![
        rim(half, order),
        free(Curve::Circle(c), extent(-half, half)),
    ];
    [u, v.to_vec()]
}

/// The surface through `u` and `v`, which is the pipe carried on, `10 (2 half) 15`, its full check
/// clean, and the spans between its knots along the arcs.
fn carried_on(half: f64, [u, v]: &[Vec<BoundaryCurve>; 2], what: &str) -> (Surface, Vec<f64>) {
    let got = clean_area(u, v, what);
    let want = R * 2.0 * half * UP;
    assert!(
        (got - want).abs() < 1e-5 * want,
        "{what}: {got}, not {want}"
    );
    let made = boundary_surface(u, v, &mut PlainCx::new().cx(&Document::default())).unwrap();
    let surface = made.body.face(made.faces.face).unwrap().surface().clone();
    let Surface::Nurbs(n) = &surface else {
        panic!("{what}: a spline surface");
    };
    let at: Vec<f64> = n
        .knot_vector(ParamAxis::U)
        .breakpoints()
        .map(|b| b.0)
        .collect();
    let spans = at.iter().zip(at.iter().skip(1)).map(|(a, b)| b - a);
    let spans = spans.collect();
    (surface, spans)
}

/// A pipe carried on through five lines has no span a rounding wide: the middle knot across the
/// lines is the mean of three of their places, the arcs' own knot there is the middle itself, and
/// the two were a rounding apart (#4400). The full check called that span a crease or a kink.
#[test]
fn a_pipe_carried_on_through_five_lines_has_each_knot_once() {
    for half in [0.35, 1.25, 2.0] {
        for order in [EndOrder::G1, EndOrder::G2] {
            let what = format!("half {half}, {order:?}");
            let (_, spans) = carried_on(half, &five_lines(half, order, 0.0), &what);
            assert!(spans.iter().all(|s| *s > 1e-9), "{what}: {spans:?}");
        }
    }
}

/// With one line moved a little the mean of the three places lies beside the arcs' own knot. Up to
/// 1e-7 apart the surface has the arcs' knot only (#4463); farther apart it keeps both. It is the
/// pipe either way, and all these surfaces are within 0.00001 mm of the first. The one distance left
/// out for the narrowest pipe is [`the_surface_that_would_move_further_keeps_both_knots`].
#[test]
fn a_knot_beside_the_arcs_own_is_put_on_it() {
    for half in [0.35, 1.25, 2.0] {
        for order in [EndOrder::G1, EndOrder::G2] {
            let mut first: Option<Surface> = None;
            for off in [1e-14, 1e-12, 1e-10, 1e-8, 9.9e-8, 1.01e-7, 3e-7] {
                if half == 0.35 && off == 1e-12 {
                    continue;
                }
                let what = format!("half {half}, {order:?}, {off} beside");
                let (made, spans) = carried_on(half, &five_lines(half, order, off), &what);
                let both = spans.iter().any(|s| (s - off).abs() < 1e-3 * off + 1e-15);
                assert_eq!(both, off > 1e-7, "{what}: {spans:?}");
                let first = first.get_or_insert_with(|| made.clone());
                for i in 0..=60 {
                    for j in 0..=20 {
                        let at = Point2::new(f64::from(i) / 60.0, f64::from(j) / 20.0);
                        let moved = first.point(at).distance(made.point(at));
                        assert!(moved < 1e-5, "{what}, {at:?}: {moved:e}");
                    }
                }
            }
        }
    }
}

/// Five arcs over the angle `turn` on a pipe, at heights 0, 1/4, 1/2, 3/4 and 1 of it, the fourth
/// moved by `3 off` of the height, and a line up it at each of `lines`, a cubic in two pieces that
/// meet in the middle.
fn five_arcs(turn: f64, lines: &[f64], off: f64) -> [Vec<BoundaryCurve>; 2] {
    let u = [0.0, 0.25, 0.5, 0.75 + 3.0 * off, 1.0].map(|t| {
        let ring = Circle::new(frame(t * UP), Length::from_mm(R), Sense::Forward).unwrap();
        free(Curve::Circle(ring), extent(0.0, turn))
    });
    let v = lines.iter().map(|a| {
        let (y, x) = a.sin_cos();
        let heights = [0.0, 1.0 / 6.0, 0.5, 5.0 / 6.0, 1.0];
        let points = heights.map(|t| [R * x, R * y, UP * t]).to_vec();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0];
        let c = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        free(Curve::Nurbs(Arc::new(c)), extent(0.0, 1.0))
    });
    [u.to_vec(), v.collect()]
}

/// The lines' knot is taken too where the arcs are whole rings and where one line crosses them: the
/// middle knot across five arcs is the mean of three of their heights, and beside the lines' own
/// knot it left a thin span, which the full check could not decide on a tube. Up to 1e-7 apart the
/// surface has the lines' knot only, and it is the pipe, `10 turn 15`.
#[test]
fn five_arcs_round_a_pipe_take_the_knot_of_the_lines_up_it() {
    for (turn, lines) in [(2.0 * PI, &[0.6, 2.7, 4.8][..]), (2.0, &[0.9])] {
        for off in [4e-15, 1e-14, 1e-13, 1e-9, 9.9e-8, 1.01e-7] {
            let [u, v] = five_arcs(turn, lines, off);
            let what = format!("{turn} round, {off} beside");
            let got = clean_area(&u, &v, &what);
            let want = turn * R * UP;
            assert!(
                (got - want).abs() < 1e-5 * want,
                "{what}: {got}, not {want}"
            );
            let doc = Document::default();
            let made = boundary_surface(&u, &v, &mut PlainCx::new().cx(&doc)).unwrap();
            let Surface::Nurbs(n) = made.body.face(made.faces.face).unwrap().surface() else {
                panic!("{what}: a spline surface");
            };
            let up = n.knot_vector(ParamAxis::V).breakpoints();
            let up: Vec<f64> = up.map(|b| b.0).collect();
            let both = up.windows(2).any(|w| w[1] - w[0] < 2e-7);
            assert_eq!(both, off > 1e-7, "{what}: {up:?}");
        }
    }
}

/// A surface that would move by more than 0.00001 mm on the arcs' knot keeps both (#4463): half angle
/// 0.35, held G2, the knots 1e-12 apart. It would move by 0.0000121 mm. The points are 0.11.0's.
#[test]
fn the_surface_that_would_move_further_keeps_both_knots() {
    let before = [
        (
            54,
            [9.993_875_586_119, -0.349_928_568_148, 9.000_004_746_490],
        ),
        (
            57,
            [9.998_468_701_136, -0.174_991_122_424, 9.000_012_151_123],
        ),
        (
            63,
            [9.998_468_700_614, 0.174_991_125_374, 8.999_987_825_824],
        ),
        (
            66,
            [9.993_875_585_423, 0.349_928_572_082, 8.999_995_222_773],
        ),
    ];
    let [u, v] = five_lines(0.35, EndOrder::G2, 1e-12);
    let made = boundary_surface(&u, &v, &mut PlainCx::new().cx(&Document::default())).unwrap();
    let surface = made.body.face(made.faces.face).unwrap().surface();
    for (i, p) in before {
        let at = Point2::new(f64::from(i) / 120.0, 0.6);
        let moved = surface.point(at).distance(Point3::new(p[0], p[1], p[2]));
        assert!(moved < 1e-9, "{i}: {moved:e}");
    }
}

/// A ball's wall and its copy as a spline give the same surface: the copy's rim has weights of
/// another size than the arc over it, and a common factor of a curve's weights is not its shape.
#[test]
fn a_balls_rim_and_its_spline_copy() {
    let ball = Sphere::new(frame(0.0), Length::from_mm(11.0), Sense::Forward).unwrap();
    let over = Extent2d::from_intervals(extent(-0.125, 0.125), extent(0.2, 0.42));
    let exact = Surface::Sphere(ball);
    let copy = exact.to_nurbs(&over).unwrap();
    let whole = copy.domain();
    let rim = exact.point(Point2::new(0.0, 0.42));
    let area = |wall: &Surface, over: Extent2d, what: &str| {
        let body = scx_make::face(
            wall,
            &Bound::Box(over),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let held = BoundaryCurve {
            source: CurveSource::Edge {
                edge: edge_at(&body, rim),
                body,
            },
            order: EndOrder::G1,
            strength: None,
        };
        let arc = Circle::new(frame(rim.z + UP), Length::from_mm(TOP), Sense::Forward).unwrap();
        let quarter = extent(-0.25 * PI, 0.25 * PI);
        clean_area(&[held, free(Curve::Circle(arc), quarter)], &[], what)
    };
    let a = area(&exact, over, "a ball");
    let b = area(&Surface::Nurbs(Arc::new(copy)), whole, "its copy");
    assert!((a - b).abs() < 1e-5 * a, "{a} and {b}");
}

/// An arc that ends beside the place where its circle is cut, over a part of a pipe, and has a
/// piece next to none long at its one end or its other: the same neck as without it.
#[test]
fn an_arc_with_a_piece_next_to_none_long() {
    for half in [0.35, 0.25 * PI, 0.5 * PI] {
        let want = turned(2.0 * half, |t| neck(EndOrder::G1, t));
        for past in [1e-4_f64, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12, 1e-14] {
            for from in [half - past, past - half] {
                let what = format!("half {half}, drawn from {from}, {past} from its end");
                let u = [rim(half, EndOrder::G1), top_from(half, from)];
                let got = clean_area(&u, &[], &what);
                assert!(
                    (got - want).abs() < 2e-5 * want,
                    "{what}: {got}, not {want}"
                );
                runs_on_from_the_pipe(&u, &[], &what);
            }
        }
    }
}

/// The work is paid for before it is done: one unit short of what a neck takes is said as
/// itself, and so is any smaller grant and a stop.
#[test]
fn a_short_budget_and_a_stop_are_said() {
    let u = [rim(0.5 * PI, EndOrder::G1), top_from(0.5 * PI, 0.2)];
    let doc = Document::default();
    let made = |grant: u64| {
        let mut plain = PlainCx::with_budget(grant);
        boundary_surface(&u, &[], &mut plain.cx(&doc)).map(|_| ())
    };
    let (mut short, mut enough) = (0, 1 << 24);
    made(enough).unwrap();
    while enough - short > 1 {
        let mid = u64::midpoint(short, enough);
        if made(mid).is_ok() {
            enough = mid;
        } else {
            short = mid;
        }
    }
    for i in 0..=64 {
        let grant = short * i / 64;
        let said = made(grant);
        assert!(
            matches!(&said, Err(e) if e.kind() == ErrorKind::Exhausted),
            "{grant} of {enough}: {said:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let said = boundary_surface(&u, &[], &mut PlainCx::new().cx_stopping(&doc, &stop)).map(|_| ());
    assert!(
        matches!(&said, Err(e) if e.kind() == ErrorKind::Cancelled),
        "{said:?}"
    );
}

/// A flat sheet standing at x = 10, y from -5 to 5, held at its straight upper edge.
fn straight_edge(order: EndOrder) -> BoundaryCurve {
    let doc = Document::default();
    let at = |y: f64, z: f64| Point2::new(y, z);
    let outline = vec![
        Segment::line(at(-5.0, -20.0), at(5.0, -20.0)),
        Segment::line(at(5.0, -20.0), at(5.0, 0.0)),
        Segment::line(at(5.0, 0.0), at(-5.0, 0.0)),
        Segment::line(at(-5.0, 0.0), at(-5.0, -20.0)),
    ];
    let upright = Frame::new(Point3::new(R, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let body = scx_make::sheet(&[region], &upright, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    BoundaryCurve {
        source: CurveSource::Edge {
            edge: edge_at(&body, Point3::new(R, 0.0, 0.0)),
            body,
        },
        order,
        strength: None,
    }
}

/// A sheet's straight edge, a spline of the degree `n` and an arc of two pieces, and such a spline
/// over the rim of half a pipe: up to the most a curve's degree may be, with uneven weights and
/// without, the surface has no crease. Brought to one weight with the arc, a spline past degree 26
/// left a crease or was refused (Brennen Herbruck found that); run by its length it has none.
#[test]
fn a_spline_of_a_high_degree() {
    let curves = |n: usize, order, uneven: f64| {
        let points = (0..=n).map(|i| {
            let t = i as f64 / n as f64;
            [9.0 + 2.0 * t * (1.0 - t), -5.0 + 10.0 * t, 7.5]
        });
        let knots = [vec![0.0; n + 1], vec![1.0; n + 1]].concat();
        let knots = KnotVector::new(n, knots).unwrap();
        let weights = (0..=n).map(|i| 1.0 + uneven * i as f64 / n as f64);
        let weights = (uneven > 0.0).then(|| weights.collect());
        let c = NurbsCurve::new(knots, points.collect(), weights).unwrap();
        let spline = free(Curve::Nurbs(Arc::new(c)), extent(0.0, 1.0));
        [straight_edge(order), spline, top(0.35)]
    };
    for order in [EndOrder::G1, EndOrder::G2] {
        for n in [3, 24, 26, 27, 31] {
            for uneven in [0.0, 0.1] {
                let what = format!("degree {n}, weights {uneven}, {order:?}");
                let u = curves(n, order, uneven);
                clean_area(&u, &[], &what);
                let [_, spline, _] = u;
                let u = [rim(0.5 * PI, order), spline];
                clean_area(&u, &[], &format!("{what}, over a rim"));
            }
        }
    }
}

/// A plain spline, without weights, over the rim of half a pipe; and the other way round, an arc
/// over the straight edge of a flat sheet. The sheet stands at x = 10, 10 wide, and the arc is
/// the upper circle's from -0.35 to 0.35. With `d` the step from the edge to the arc and `T` its
/// length straight up and `d` along the edge, the surface is `P0 + T t + (d - T) t^2`; its area
/// is 111.19575 by the midpoint rule over 1500 by 1500 cells.
#[test]
fn a_plain_spline_and_an_arc() {
    let points = vec![
        [0.0, -7.0, UP],
        [9.0, -5.0, UP],
        [9.0, 5.0, UP],
        [0.0, 7.0, UP],
    ];
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let spline = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    for order in [EndOrder::G1, EndOrder::G2] {
        let what = format!("a spline over the rim, {order:?}");
        let u = [rim(0.5 * PI, order), free(spline.clone(), extent(0.0, 1.0))];
        clean_area(&u, &[], &what);
        runs_on_from_the_pipe(&u, &[], &what);
    }

    let edge = straight_edge(EndOrder::G1);
    let got = clean_area(&[edge, top(0.35)], &[], "an arc over a straight edge");
    assert!((got - 111.19575).abs() < 0.01, "{got}");
}

/// A flat sheet at `z` between the radii `r0` and `r1`, from `-half` to `half`, held at its edge
/// of radius 30.
fn ring_part(r0: f64, r1: f64, half: f64, z: f64) -> BoundaryCurve {
    let at = |r: f64, y: f64| {
        let (s, c) = (y * half).sin_cos();
        Point2::new(r * c, r * s)
    };
    let (o, doc) = (Point2::new(0.0, 0.0), Document::default());
    let outline = vec![
        Segment::arc(o, at(r1, -1.0), at(r1, 1.0), Sense::Forward),
        Segment::line(at(r1, 1.0), at(r0, 1.0)),
        Segment::arc(o, at(r0, 1.0), at(r0, -1.0), Sense::Reversed),
        Segment::line(at(r0, -1.0), at(r1, -1.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let body = scx_make::sheet(&[region], &frame(z), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    BoundaryCurve {
        source: CurveSource::Edge {
            edge: edge_at(&body, Point3::new(30.0, 0.0, z)),
            body,
        },
        order: EndOrder::G1,
        strength: None,
    }
}

/// Two flat sheets 10 apart, the lower inside the radius 30 and the upper outside it, joined
/// along that arc: the section leaves the lower outward and comes to the upper outward, each with
/// the length of the step, 10, so `r = 30 + 10 t (1 - t) (1 - 2 t)` and `z = 10 t^2 (3 - 2 t)`.
/// An arc of 90 degrees is one piece; the longer ones are more. The tangent across is fitted to
/// 1e-4 of its length, and it moves the wall by a tenth of that or less.
#[test]
fn a_wall_between_two_flat_arcs() {
    for degrees in [90.0_f64, 100.0, 120.0, 180.0, 270.0] {
        let half = 0.5 * degrees.to_radians();
        let what = format!("{degrees} degrees");
        let got = clean_area(
            &[
                ring_part(10.0, 30.0, half, 0.0),
                ring_part(30.0, 90.0, half, 10.0),
            ],
            &[],
            &what,
        );
        let want = turned(2.0 * half, |t| {
            [
                30.0 + 10.0 * t * (1.0 - t) * (1.0 - 2.0 * t),
                10.0 * t * t * (3.0 - 2.0 * t),
                10.0 * (1.0 - 6.0 * t + 6.0 * t * t),
                60.0 * t * (1.0 - t),
            ]
        });
        assert!(
            (got - want).abs() < 1e-5 * want,
            "{what}: {got}, not {want}"
        );
    }
}

/// The interval's half angle, the free arc's radius and height, and the plain spline over them.
const STEEP: (f64, f64, f64) = (0.35, 8.0, 7.5);

/// A smooth curve without weights, 15 up, that runs out from x = 6 to a peak and back beside the
/// parameter 1/2: its control points and its inner knots.
fn steep(points: Vec<[f64; 2]>, inner: &[f64]) -> Arc<NurbsCurve<3>> {
    let points = points.into_iter().map(|[x, y]| [x, y, UP]).collect();
    let knots = [&[0.0; 3][..], inner, &[1.0; 3]].concat();
    let knots = KnotVector::new(2, knots).unwrap();
    Arc::new(NurbsCurve::new(knots, points, None).unwrap())
}

/// The largest x that `at` gives from `lo` to `hi`, where it has one peak.
fn largest(at: impl Fn(f64) -> f64, mut lo: f64, mut hi: f64) -> f64 {
    for _ in 0..200 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if at(a) < at(b) {
            lo = a;
        } else {
            hi = b;
        }
    }
    at(0.5 * (lo + hi))
}

/// A smooth curve keeps its place where its knots lie beside the place where an arc's pieces meet
/// (the reviewer's curves). Only the middle control point draws it out, so its peak is
/// `6 + 4 h (top - 6) / (5 h + d)` by hand; with the knot `1/2 + d` moved to 1/2 it was 1.06e-5
/// further out for d = 3.3e-7, h = 0.0025, and 0.0016 for d = 1e-7, h = 1e-5. Through both makers;
/// the lower one's own bounds are finished and within the resolution.
#[test]
fn a_smooth_curve_beside_a_joint_keeps_its_place() {
    let doc = Document::default();
    let (half, r, z) = STEEP;
    for (h, beside, top, d) in [
        (0.0025, 0.25, 6.5, 0.0),
        (0.0025, 0.25, 6.5, 1e-13),
        (0.0025, 0.25, 6.5, 1e-9),
        (0.0025, 0.25, 6.5, 3.3e-7),
        (0.0025, 0.25, 6.5, 5e-7),
        (0.0025, 0.25, 6.5, -3.3e-7),
        (1e-5, 1.0, 7.0, 1e-7),
    ] {
        let what = format!("h {h}, d {d}");
        let points = vec![
            [6.0, -3.0],
            [6.0, -2.0],
            [6.0, -beside],
            [top, 0.0],
            [6.0, beside],
            [6.0, 2.0],
            [6.0, 3.0],
        ];
        let c = steep(points, &[0.5 - 3.0 * h, 0.5 - h, 0.5 + d, 0.5 + h]);
        let want = 6.0 + 4.0 * h * (top - 6.0) / (5.0 * h + d);
        let on = |t: f64| c.point(t, Approach::Above).unwrap()[0];
        let (lo, hi) = (0.5 - h, 0.5 + h);
        assert!(d < 0.0 || (largest(on, lo, hi) - want).abs() < 1e-9);
        let want = largest(on, lo, hi);

        let arc = Circle::new(frame(z), Length::from_mm(r), Sense::Forward).unwrap();
        let held = rim(half, EndOrder::G1);
        let over = [extent(-half, half), extent(0.0, 1.0)];
        let u = [
            held.clone(),
            free(Curve::Circle(arc), over[0]),
            free(Curve::Nurbs(c.clone()), over[1]),
        ];
        let made = boundary_surface(&u, &[], &mut PlainCx::new().cx(&doc)).unwrap();
        // the surface runs by length: the peak is near its middle, not within h of it
        let peak = |s: &Surface| largest(|x| s.point(Point2::new(x, 1.0)).x, 0.48, 0.52);
        let got = peak(made.body.face(made.faces.face).unwrap().surface());
        assert!((got - want).abs() < REFIT, "{what}: {got}, not {want}");
        if h > 1e-3 {
            let check = scx_check::check(&made.body, &mut PlainCx::new().cx(&doc), Scope::Full);
            let check = check.unwrap();
            assert!(
                check.list.is_empty() && check.undecided.is_empty(),
                "{what}: {check:?}"
            );
        }

        let CurveSource::Edge { body, edge } = &held.source else {
            panic!("the rim is an edge");
        };
        let EdgeShape::Curve {
            curve, interval, ..
        } = body.edge(*edge).unwrap().shape()
        else {
            panic!("the rim has a curve");
        };
        let sides = [
            PatchSide::new(curve.clone(), *interval),
            PatchSide::new(Curve::Circle(arc), over[0]),
            PatchSide::new(Curve::Nurbs(c.clone()), over[1]),
        ];
        let edges = [*edge];
        let across = AcrossFace {
            body,
            edges: &edges,
            order: EndOrder::G1,
            strength: None,
        };
        let made = loft_curves_across(&sides, [Some(across), None], &mut PlainCx::new().cx(&doc));
        let made = made.unwrap();
        for bound in &made.faces.curves {
            assert!(
                matches!(bound, SpanBound::Bounded(x) if x.mm() <= 5e-6),
                "{what}: {bound:?}"
            );
        }
        let got = peak(made.body.face(made.faces.face).unwrap().surface());
        assert!((got - want).abs() < REFIT, "{what}: {got}, not {want}");
    }
}

/// Two splines that are smooth over full knots 3e-7 of them apart, close beside simple ones: they
/// can't have one joint without one of them changing its shape by more than the resolution. Run by
/// their lengths they need none, and each stays where it was given, without a crease. (The full check
/// is not asked: these curves bend so sharply that it names the edge, as it does for a sheet that
/// holds them exactly as they are written.)
#[test]
fn curves_with_joints_beside_each_other_keep_their_places() {
    // the middle three control points are in one line, the joint on the middle one
    let curve = |d: f64| {
        let points = vec![
            [6.0, -4.0],
            [6.0, -3.0],
            [6.0, -2.0],
            [6.5, -1.0],
            [6.0, 0.0],
            [5.5, 1.0],
            [6.0, 2.0],
            [6.0, 3.0],
            [6.0, 4.0],
        ];
        let (h, j) = (1e-4, 0.5 + d);
        steep(
            points,
            &[0.5 - 2.0 * h, 0.5 - h, j, j, 0.5 + h, 0.5 + 2.0 * h],
        )
    };
    let arc = Circle::new(frame(STEEP.2), Length::from_mm(STEEP.1), Sense::Forward).unwrap();
    let mut u = vec![
        rim(STEEP.0, EndOrder::G1),
        free(Curve::Circle(arc), extent(-STEEP.0, STEEP.0)),
    ];
    for (i, d) in [0.0, 3e-7].into_iter().enumerate() {
        let c = curve(d);
        let lower = c.points().iter().map(|p| [p[0], p[1], UP + 5.0 * i as f64]);
        let c = NurbsCurve::new(c.knot_vector().clone(), lower.collect(), None).unwrap();
        u.push(free(Curve::Nurbs(Arc::new(c)), extent(0.0, 1.0)));
    }
    runs_on_from_the_pipe(&u, &[], "joints 3e-7 apart");
    let made = boundary_surface(&u, &[], &mut PlainCx::new().cx(&Document::default())).unwrap();
    assert!(
        matches!(made.faces.off, Some(SpanBound::Bounded(x)) if x.mm() <= 5e-6),
        "{:?}",
        made.faces.off
    );
    let turn = turn(made.body.face(made.faces.face).unwrap().surface());
    assert!(turn < 1e-3, "a crease of {turn} degrees");
}

/// An arc as a spline of three pieces, the last 1e-8 rad long and yet three tenths of the
/// parameters: without it the other two meet where the rim's pieces do, and the neck is the same.
#[test]
fn a_piece_next_to_none_long_over_many_parameters() {
    let half = 0.25 * PI;
    let want = turned(2.0 * half, |t| neck(EndOrder::G1, t));
    let cuts = [-half, 0.0, half - 1e-8, half];
    for turned_round in [false, true] {
        let (mut points, mut weights) = (Vec::new(), Vec::new());
        let mut put = |a: f64, w: f64| {
            let a = if turned_round { -a } else { a };
            points.push([TOP * a.cos() / w, TOP * a.sin() / w, UP]);
            weights.push(w);
        };
        put(cuts[0], 1.0);
        for w in cuts.windows(2) {
            put(0.5 * (w[0] + w[1]), (0.5 * (w[1] - w[0])).cos());
            put(w[1], 1.0);
        }
        let knots = vec![0.0, 0.0, 0.0, 0.35, 0.35, 0.7, 0.7, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(2, knots).unwrap();
        let c = NurbsCurve::new(knots, points, Some(weights)).unwrap();
        let u = [
            rim(half, EndOrder::G1),
            free(Curve::Nurbs(Arc::new(c)), extent(0.0, 1.0)),
        ];
        let what = format!("turned round: {turned_round}");
        let got = clean_area(&u, &[], &what);
        assert!(
            (got - want).abs() < 2e-5 * want,
            "{what}: {got}, not {want}"
        );
        runs_on_from_the_pipe(&u, &[], &what);
    }
}
