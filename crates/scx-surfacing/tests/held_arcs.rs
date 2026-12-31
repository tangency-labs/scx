// Written for solidcorex. Apache-2.0.
//! A boundary surface held against a face along an arc of more pieces than one (#3793): the
//! arc's weight has a kink where its pieces meet, the arc and the surface have none.
#![allow(clippy::unwrap_used, clippy::panic, clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_curve::{Circle, Curve};
use scx_make::{Bound, EndOrder, PatchSide};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Surface};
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
        strength: 1.0,
    }
}

fn free(curve: Curve, over: Extent1d) -> BoundaryCurve {
    BoundaryCurve {
        source: CurveSource::Side(PatchSide::new(curve, over)),
        order: EndOrder::G0,
        strength: 1.0,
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
            p.z.abs() < 1e-9 && (out.length() - 1.0).abs() < 1e-9,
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
        30.0_f64, 1.0, 0.01, 1e-4, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12, 1e-14, -1e-6, -1.0,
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

/// Three and four arcs cut in as many ways have as many weights: the surface through them has no
/// crease. Of more the weights are too many to be brought to one: held at the pipe's rim they
/// are refused, not built with a crease.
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
        if u.len() <= 4 {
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
        } else {
            let made = boundary_surface(&u, &[], &mut PlainCx::new().cx(&Document::default()));
            assert!(made.is_err(), "{what}: built");
        }
    }
}

/// Half a pipe under an arc that ends beside the place where its circle is cut, and has a piece
/// next to none long: built with a clean full check, or refused.
#[test]
fn an_arc_with_a_piece_next_to_none_long() {
    for degrees in [1e-3_f64, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12, 1e-14] {
        let u = [
            rim(0.5 * PI, EndOrder::G1),
            top_from(0.5 * PI, degrees.to_radians()),
        ];
        if boundary_surface(&u, &[], &mut PlainCx::new().cx(&Document::default())).is_ok() {
            let what = format!("drawn from {degrees} degrees");
            clean_area(&u, &[], &what);
            runs_on_from_the_pipe(&u, &[], &what);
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
    let edge = BoundaryCurve {
        source: CurveSource::Edge {
            edge: edge_at(&body, Point3::new(R, 0.0, 0.0)),
            body,
        },
        order: EndOrder::G1,
        strength: 1.0,
    };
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
        strength: 1.0,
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
