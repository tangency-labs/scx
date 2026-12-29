// Written for solidcorex. Apache-2.0.
//! Two top edges of a block blended in one request beside a rounded upright edge whose arc between
//! them is not picked (row `PF11647`, found by N3MI-DG on issue #1240). The two bands cross past the
//! ends of their edges, so they are built one after the other; the first cuts the arc down to a stub
//! as long as the upright's radius is larger than theirs. The second runs out of the part along that
//! arc as it was before the first, whatever is left of it: read over the stub, the arc passed for
//! straight, the second round stopped flat at it and left a step beside the corner.
//!
//! **Truth.** The part less what the blends take, by sections across the height: at the height where
//! the bands stand `d` in from the sides, the corner is the square one inset by `d`, less what lies
//! outside the upright's arc.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Loop};
use scx_check::{Finding, Scope};
use scx_curve::ShapeTest;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Section;
use scx_surface::{Cylinder, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const SIDE: f64 = 20.0;

#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    Round,
    Chamfer,
}

fn ask(edges: Vec<EdgeId>, kind: Kind, size: f64) -> BlendAsk {
    let mm = Length::from_mm(size);
    let (size, section) = match kind {
        Kind::Round => (Size::Radius(mm), Section::Circle),
        Kind::Chamfer => (Size::Chamfer(Chamfer::Equal(mm)), Section::Chord),
    };
    BlendAsk {
        edges,
        size,
        section,
    }
}

fn blended(b: &Brep, edges: Vec<EdgeId>, kind: Kind, size: f64, proofs: Proofs) -> Brep {
    all_blended(b, &[ask(edges, kind, size)], proofs)
}

fn all_blended(b: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What the Full check finds on `b`, a solid with nothing left undecided.
fn findings(b: &Brep, what: &str) -> Vec<Finding> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert!(report.undecided.is_empty(), "{what}: {report:?}");
    report.list
}

/// The one edge of `b` whose two ends pass `on`.
fn edge(b: &Brep, on: impl Fn(Point3) -> bool) -> EdgeId {
    let mut found = b
        .edges()
        .filter(|e| on(e.start().point()) && on(e.end().point()));
    let one = found.next().unwrap().id();
    assert!(found.next().is_none());
    one
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() < 1e-6
}

/// The block's walls that are blended at the top, in turn round it: `x = 0`, `y = 0`, `x = SIDE`.
const WALLS: [fn(Point3) -> bool; 3] =
    [|p| near(p.x, 0.0), |p| near(p.y, 0.0), |p| near(p.x, SIDE)];

/// The first `n` of [`WALLS`]' top edges.
fn tops(b: &Brep, n: usize) -> Vec<EdgeId> {
    let walls = WALLS.iter().take(n);
    walls
        .map(|w| edge(b, |p| w(p) && near(p.z, SIDE)))
        .collect()
}

/// The upright edges between the first `n` walls.
fn uprights(b: &Brep, n: usize) -> Vec<EdgeId> {
    let pairs = WALLS.windows(2).take(n - 1);
    pairs
        .map(|w| edge(b, |p| w.iter().all(|on| on(p))))
        .collect()
}

fn block() -> Brep {
    let p = Point2::new;
    prism([p(0.0, 0.0), p(SIDE, 0.0), p(SIDE, SIDE), p(0.0, SIDE)])
}

fn prism(at: [Point2; 4]) -> Brep {
    let doc = Document::default();
    let sides = (0..4)
        .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(SIDE));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The block with the top edges of `n` walls blended `r`, the uprights between them rounded `up`.
fn truth(n: usize, kind: Kind, r: f64, up: f64) -> f64 {
    let walls = f64::from(u32::try_from(n).unwrap());
    let corners = walls - 1.0;
    // what the section a depth in from the sides lacks beside the inset square's corner
    let beyond = |d: f64| {
        let u = up - d;
        if u * core::f64::consts::SQRT_2 <= up {
            return 0.0;
        }
        let w = (up * up - u * u).max(0.0).sqrt();
        let turn = fmath::asin((u / up).min(1.0)) - fmath::asin(w / up);
        u * u - u * w - 0.5 * up * up * turn
    };
    // over the angle of the round's section, or the chamfer's height: `d` and the height's rate
    let (last, at): (f64, &dyn Fn(f64) -> (f64, f64)) = match kind {
        Kind::Round => (core::f64::consts::FRAC_PI_2, &|a| {
            (r * (1.0 - fmath::cos(a)), r * fmath::cos(a))
        }),
        Kind::Chamfer => (r, &|a| (a, 1.0)),
    };
    let taken = |a: f64| {
        let (d, rate) = at(a);
        (walls * SIDE * d - corners * d * d + corners * beyond(d)) * rate
    };
    // Simpson's rule
    let steps = 20_000_u32;
    let h = last / f64::from(steps);
    let inner: f64 = (1..steps)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * taken(f64::from(i) * h))
        .sum();
    let top = (taken(0.0) + inner + taken(last)) * h / 3.0;
    let upright = (1.0 - core::f64::consts::FRAC_PI_4) * up * up * (SIDE - r);
    SIDE * SIDE * SIDE - corners * upright - top
}

/// Whether `f` is the radius test on the edge in which the upright's round and a top one cross, for a turn
/// of its curve that the edge does not reach. The two cylinders' axes pass `up - r` apart, so their whole
/// crossing is nearly two ellipses, and where those pass each other on the far side of the round, `2 r`
/// from the wall, it turns from one onto the other with a radius of `2 sqrt(r (up - r))`. The
/// edge itself ends beside the corner and stays on both cylinders, never tighter than the round.
fn turns_tight_past_its_edge(b: &Brep, f: &Finding, r: f64, up: f64) -> bool {
    let Finding::CurveShape {
        edge,
        test: ShapeTest::Radius,
        ..
    } = *f
    else {
        return false;
    };
    let mut radii = Vec::new();
    for x in b.faces() {
        if x.loops()
            .flat_map(Loop::uses)
            .any(|u| u.edge().id() == edge)
        {
            let Surface::Cylinder(c) = x.surface() else {
                return false;
            };
            radii.push(*c);
        }
    }
    radii.sort_by(|a, b| a.radius().mm().total_cmp(&b.radius().mm()));
    let [top, upright] = radii.as_slice() else {
        return false;
    };
    let is = |c: &Cylinder, r: f64| (c.radius().mm() - r).abs() < 1e-9;
    let EdgeShape::Curve { curve, interval } = b.edge(edge).unwrap().shape() else {
        return false;
    };
    let bend = |t: f64| {
        let j = curve.jet::<2>(t, Approach::Above);
        let speed = j.d[0].length();
        speed * speed * speed / j.d[0].cross(j.d[1]).length()
    };
    let on = |c: &Cylinder, p: Point3| {
        let (w, z) = (p - c.frame().origin(), Vec3::from(c.frame().z()));
        ((w - z * w.dot(z)).length() - c.radius().mm()).abs() < 1e-9
    };
    let of_edge = (0..1000).all(|i| {
        let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 1000.0;
        let p = curve.jet::<1>(t, Approach::Above).point;
        bend(t) > r && on(top, p) && on(upright, p)
    });
    // the middle of the whole curve is its far side
    let far = 0.0;
    let turn = 2.0 * (r * (up - r)).sqrt();
    let past = far < interval.min() || far > interval.max();
    is(top, r) && is(upright, up) && of_edge && past && (bend(far) / turn - 1.0).abs() < 1e-3
}

/// Both orders, each against the truth, with one face for each blend and none for a step.
fn both_orders(n: usize, kind: Kind, r: f64, up: f64) {
    let want = truth(n, kind, r, up);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let part = block();
        let first = blended(&part, uprights(&part, n), Kind::Round, up, proofs);
        let up_first = blended(&first, tops(&first, n), kind, r, proofs);
        let first = blended(&part, tops(&part, n), kind, r, proofs);
        let tops_first = blended(&first, uprights(&first, n), Kind::Round, up, proofs);
        for (order, b) in [("upright", up_first), ("tops", tops_first)] {
            let what = format!("{n} {kind:?} {r}, upright {up}, {order} first, {proofs:?}");
            let got = vol(&b);
            assert!((got - want).abs() < 2e-6, "{what}: {got} for {want}");
            assert_eq!(b.faces().count(), 6 + n + (n - 1), "{what}");
            // where the upright is less than 5e-4 wider the check may find one thing, on an edge of the
            // upright's round and a top one: a tight turn of the curve past the edge
            let tight = kind == Kind::Round && up - r < 5e-4;
            let found = findings(&b, &what);
            let only = |f: &Finding| tight && turns_tight_past_its_edge(&b, f, r, up);
            assert!(found.iter().all(only), "{what}: {found:?}");
        }
    }
}

#[test]
fn rounds_beside_an_upright_a_little_wider_do_not_depend_on_the_order() {
    for up in [2.5001, 2.501, 2.503, 2.505, 2.6] {
        both_orders(2, Kind::Round, 2.5, up);
    }
}

/// The step was the round's size: a stub is no longer beside a larger round.
#[test]
fn small_and_large_rounds_beside_an_upright_a_little_wider_build_in_either_order() {
    for (r, up) in [(1.0, 1.0001), (1.0, 1.001), (5.0, 5.0001), (5.0, 5.003)] {
        both_orders(2, Kind::Round, r, up);
    }
}

/// Three walls: the middle one's round is built last, between two stubs.
#[test]
fn three_rounds_beside_two_uprights_a_little_wider_build_in_either_order() {
    for up in [2.5001, 2.503] {
        both_orders(3, Kind::Round, 2.5, up);
    }
}

#[test]
fn chamfers_beside_an_upright_a_little_wider_do_not_depend_on_the_order() {
    for up in [2.5001, 2.503, 2.6] {
        both_orders(2, Kind::Chamfer, 2.5, up);
    }
}

/// A corner of 60 and of 120 degrees between the two walls, on a rhombus of the same sides. The volumes
/// are the same sections', the piece beyond the arc by an integral over the angle about its centre.
#[test]
fn rounds_at_a_corner_that_is_not_square_do_not_depend_on_the_order() {
    let p = Point2::new;
    for (degrees, up, want) in [
        (60.0_f64, 2.5001, 6_796.161_823),
        (120.0, 2.5001, 6_870.187_026),
        (120.0, 2.6, 6_869.685_677),
    ] {
        let (c, s) = (
            fmath::cos(degrees.to_radians()),
            fmath::sin(degrees.to_radians()),
        );
        let far = p(SIDE * c, SIDE * s);
        let part = prism([p(0.0, 0.0), p(SIDE, 0.0), p(SIDE + far.x, far.y), far]);
        let front = |p: Point3| near(p.y, 0.0);
        let slant = |p: Point3| near(p.x * s, p.y * c);
        let tops = |b: &Brep| {
            vec![
                edge(b, |p| front(p) && near(p.z, SIDE)),
                edge(b, |p| slant(p) && near(p.z, SIDE)),
            ]
        };
        let upright = |b: &Brep| vec![edge(b, |p| front(p) && slant(p))];
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let first = blended(&part, upright(&part), Kind::Round, up, proofs);
            let up_first = blended(&first, tops(&first), Kind::Round, 2.5, proofs);
            let first = blended(&part, tops(&part), Kind::Round, 2.5, proofs);
            let tops_first = blended(&first, upright(&first), Kind::Round, up, proofs);
            for (order, b) in [("upright", up_first), ("tops", tops_first)] {
                let what = format!("{degrees} degrees, upright {up}, {order} first, {proofs:?}");
                let got = vol(&b);
                assert!((got - want).abs() < 3e-6, "{what}: {got} for {want}");
                assert_eq!(b.faces().count(), 9, "{what}");
            }
        }
    }
}

/// An arc that is that short on the part itself, tangent to the edge picked: nothing cut it, its
/// bend is within the tolerance, and the round stops square where the arc starts.
#[test]
fn a_round_stops_square_before_an_arc_that_is_a_stub_by_itself() {
    let doc = Document::default();
    let p = Point2::new;
    // from the end of the picked side, a quarter circle's first 1e-3, then a side square to it
    let (centre, r, turn) = (p(10.0, 2.5), 2.5, 4e-4);
    let end = p(10.0 + r * fmath::sin(turn), 2.5 - r * fmath::cos(turn));
    let sides = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::arc(centre, p(10.0, 0.0), end, Sense::Forward),
        Segment::line(end, p(end.x, 10.0)),
        Segment::line(p(end.x, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(SIDE));
    let part = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let top = edge(&part, |p| {
        near(p.y, 0.0) && near(p.z, SIDE) && p.x < 10.0 + 1e-6
    });
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = blended(&part, vec![top], Kind::Round, 2.0, proofs);
        let taken = (1.0 - core::f64::consts::FRAC_PI_4) * 4.0 * 10.0;
        let off = vol(&part) - taken - vol(&made);
        assert!(off.abs() < 1e-7, "{proofs:?}: off by {off:e}");
        // the round and the flat it stops at
        assert_eq!(made.faces().count(), part.faces().count() + 2, "{proofs:?}");
    }
}

/// Chamfers and rounds that meet at one corner go in two passes, the chamfers first and the rounds as a
/// request of their own on what they leave. One of the chamfers cuts the arc of a wider upright at another
/// corner down to a stub, and the round beside it still runs out of the part there: each height's section
/// is the inset rectangle less what lies outside the two uprights' arcs.
#[test]
fn a_round_after_the_chamfers_of_a_corner_runs_out_along_a_stub() {
    // the sections' insets: of the wall `x = 0`, rounded 1.5, and of the three walls chamfered 2
    let (r, chamfer, up, corner) = (1.5, 2.0, 2.0001, 1.0);
    // what an inset corner has beyond an upright of radius `up`
    let beyond = |a: f64, b: f64, up: f64| {
        let (u, v) = (up - a, up - b);
        if u <= 0.0 || v <= 0.0 || u * u + v * v <= up * up {
            return 0.0;
        }
        let half = |x: f64| x * (up * up - x * x).max(0.0).sqrt();
        let turn = fmath::asin((v / up).min(1.0)) - fmath::acos((u / up).min(1.0));
        u * v - 0.5 * (half(u) + half(v) + up * up * turn)
    };
    let section = |round: f64, flat: f64| {
        (SIDE - round - flat) * (SIDE - 2.0 * flat)
            - beyond(round, flat, up)
            - beyond(round, flat, corner)
    };
    // Simpson's rule over the chamfer's height below the round, then over the round's angle
    let simpson = |last: f64, f: &dyn Fn(f64) -> f64| {
        let steps = 20_000_u32;
        let h = last / f64::from(steps);
        let inner: f64 = (1..steps)
            .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * f(f64::from(i) * h))
            .sum();
        (f(0.0) + inner + f(last)) * h / 3.0
    };
    let below = chamfer - r;
    let want = section(0.0, 0.0) * (SIDE - chamfer)
        + simpson(below, &|z| section(0.0, z))
        + simpson(core::f64::consts::FRAC_PI_2, &|a| {
            let (s, c) = (fmath::sin(a), fmath::cos(a));
            section(r * (1.0 - c), below + r * s) * r * c
        });

    let part = block();
    let far = |at: f64| near(at, SIDE);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let part = blended(&part, uprights(&part, 2), Kind::Round, up, proofs);
        let at = |on: fn(Point3) -> bool| edge(&part, on);
        let chamfers = vec![
            at(|p| near(p.y, 0.0) && near(p.z, SIDE)),
            at(|p| near(p.x, SIDE) && near(p.z, SIDE)),
            at(|p| near(p.y, SIDE) && near(p.z, SIDE)),
        ];
        let round = edge(&part, |p| near(p.x, 0.0) && far(p.z));
        let upright = edge(&part, |p| near(p.x, 0.0) && far(p.y));
        let asks = [
            ask(chamfers, Kind::Chamfer, chamfer),
            ask(vec![round], Kind::Round, r),
            ask(vec![upright], Kind::Round, corner),
        ];
        let made = all_blended(&part, &asks, proofs);
        let got = vol(&made);
        assert!((got - want).abs() < 2e-6, "{proofs:?}: {got} for {want}");
        assert_eq!(made.faces().count(), 12, "{proofs:?}");
        assert_eq!(findings(&made, "the corner"), [], "{proofs:?}");
    }
}
