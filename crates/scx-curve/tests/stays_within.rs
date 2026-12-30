// Written for solidcorex. Apache-2.0.
//! [`Curve::stays_within`] (`PF854`): whether a whole piece of a curve lies within a distance
//! of a point, proved on its hull. The first two are the pin's tests of `speck_on_vertex`.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, CurveError, Line};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

const TOL: f64 = 1e-5;
const VERTEX: Point3 = Point3::new(1.0, 2.0, 3.0);

/// Sixteen legs over `[0, 1]`: the even points (the points at `i / 8`) on the vertex, the
/// odd ones `bump` off it.
fn zigzag(bump: f64) -> Curve {
    let mut knots = vec![0.0];
    knots.extend((0..=16).map(|k| f64::from(k) / 16.0));
    knots.push(1.0);
    let y = |k: i32| VERTEX.y + if k % 2 == 1 { bump } else { 0.0 };
    let points = (0..=16).map(|k| [VERTEX.x, y(k), VERTEX.z]).collect();
    let knots = KnotVector::new(1, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

#[test]
fn a_curve_leaving_the_point_between_samples_does_not_stay() {
    let c = zigzag(100.0 * TOL);
    for i in 0..=8 {
        assert!(c.point(f64::from(i) / 8.0).distance(VERTEX) <= TOL);
    }
    assert!(!c.stays_within(0.0, 1.0, VERTEX, TOL));
    assert!(!c.stays_within(1.0, 0.0, VERTEX, TOL));
}

#[test]
fn a_speck_within_the_distance_stays() {
    let c = zigzag(0.5 * TOL);
    assert!(c.stays_within(0.0, 1.0, VERTEX, TOL));
    assert!(c.stays_within(1.0, 0.0, VERTEX, TOL));
    assert!(!c.stays_within(0.0, 1.0, VERTEX, 0.49 * TOL));
}

/// An arc reads its own distance, not its hull's: the control points of a quarter stand
/// farther out than the arc.
#[test]
fn a_conic_is_decided_to_its_own_distance() {
    let f = Frame::new(VERTEX, Vec3::Z, Vec3::X).unwrap();
    let c = Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap());
    let seam = c.point(0.0);
    // Whole: back at the seam, and a diameter from it between.
    assert!(!c.stays_within(0.0, TAU, seam, 3.9));
    assert!(c.stays_within(0.0, TAU, seam, 4.0 + 2e-5));
    assert!(c.stays_within(0.0, TAU, VERTEX, 2.0 + 1e-5));
    // Half: its far end is the diameter away.
    assert!(!c.stays_within(0.0, PI, seam, 4.0 - 1e-9));
    assert!(c.stays_within(0.0, PI, seam, 4.0 + 2e-5));
}

#[test]
fn a_line_and_a_single_parameter() {
    let l = Curve::Line(Line::new(VERTEX, Vec3::X).unwrap());
    assert!(l.stays_within(-1.0, 1.0, VERTEX, 1.0));
    assert!(!l.stays_within(-1.0, 1.1, VERTEX, 1.0));
    assert!(l.stays_within(0.5, 0.5, VERTEX, 0.5));
    assert!(!l.stays_within(0.5, 0.5, VERTEX, 0.4));
    assert!(!l.stays_within(0.0, f64::NAN, VERTEX, 1.0));
}

/// [`Curve::farthest_from_segment`] (`PF3671`): the largest distance of a piece from a
/// segment, read on its hull. A line's is its ends'; a zigzag's at least its odd points'
/// and within the rounding of them; a piece past the segment's end counts how far past.
#[test]
fn the_farthest_from_a_segment_is_read_on_the_hull() {
    let (p, q) = (
        Point3::new(VERTEX.x, VERTEX.y, VERTEX.z - 1.0),
        Point3::new(VERTEX.x, VERTEX.y, VERTEX.z + 1.0),
    );
    // A line beside the segment, 3e-5 off at one end and 1e-5 at the other.
    let line = Curve::Line(
        Line::through(
            Point3::new(VERTEX.x + 3e-5, VERTEX.y, VERTEX.z - 1.0),
            Point3::new(VERTEX.x + 1e-5, VERTEX.y, VERTEX.z + 1.0),
        )
        .unwrap(),
    );
    let d = line.farthest_from_segment(0.0, 1.0, p, q).unwrap();
    assert!((3e-5..3e-5 + 1e-12).contains(&d), "{d}");
    // The zigzag (along y, at the segment's middle): its odd points stand `bump` off.
    let bump = 100.0 * TOL;
    let d = zigzag(bump).farthest_from_segment(0.0, 1.0, p, q).unwrap();
    assert!((bump..bump + 1e-12).contains(&d), "{d}");
    // Past the segment's end by 0.5 along it.
    let past = Curve::Line(
        Line::through(VERTEX, Point3::new(VERTEX.x, VERTEX.y, VERTEX.z + 1.5)).unwrap(),
    );
    let d = past.farthest_from_segment(0.0, 1.0, p, q).unwrap();
    assert!((0.5..0.5 + 1e-12).contains(&d), "{d}");
}

/// Each piece with its own rounding still bounds the whole: a closed rational curve (a circle's
/// four arcs, far out), whole, cut inside its arcs, in one arc and at one parameter, is nowhere
/// farther than told, and no more is told than with the largest rounding on every piece.
#[test]
fn the_farthest_of_a_closed_curves_pieces_bounds_every_point() {
    let h = 0.5_f64.sqrt();
    let knots = vec![0., 0., 0., 1., 1., 2., 2., 3., 3., 4., 4., 4.];
    let (x, y) = (12_345.678, -9_876.543);
    let ring = [
        [1., 0.],
        [1., 1.],
        [0., 1.],
        [-1., 1.],
        [-1., 0.],
        [-1., -1.],
        [0., -1.],
        [1., -1.],
        [1., 0.],
    ];
    let net = ring.map(|[u, v]| [x + 3.0 * u, y + 3.0 * v, 0.7]).to_vec();
    let weights = [1., h, 1., h, 1., h, 1., h, 1.].to_vec();
    let c = NurbsCurve::new(KnotVector::new(2, knots).unwrap(), net, Some(weights)).unwrap();
    let c = Curve::Nurbs(Arc::new(c));
    let (p, q) = (Point3::new(x, y, 0.7), Point3::new(x + 1.0, y, 0.7));
    for (a, b) in [
        (0.0, 4.0),
        (0.3, 3.6),
        (1.0, 2.0),
        (1.2, 1.7),
        (2.5, 2.5),
        (4.0, 4.0),
    ] {
        let told = c.farthest_from_segment(a, b, p, q).unwrap();
        for i in 0..=400 {
            let at = c.point(a + (b - a) * f64::from(i) / 400.0);
            let along = (at.x - x).clamp(0.0, 1.0);
            let off = (at - Point3::new(x + along, y, 0.7)).length();
            assert!(off <= told + 1e-11, "{a} {b}: {off} past {told}");
        }
        let (hull, rounding) = c.hull_points(a, b).unwrap();
        let most = hull.iter().map(|h| {
            let along = (h.x - x).clamp(0.0, 1.0);
            (*h - Point3::new(x + along, y, 0.7)).length()
        });
        let most = most.fold(0.0, f64::max) + 2.0 * rounding + 1e-10;
        assert!(told <= most, "{a} {b}: {told} over {most}");
    }
}

/// [`Curve::walk_hull`] gives the hull of [`Curve::hull_points`] piece by piece. Its work is taken before it is
/// done: what is left of the budget bounds the pieces given, and a stop ends it before the next.
#[test]
fn a_walk_gives_the_hull_and_ends_with_its_budget_or_a_stop() {
    let (c, go) = (zigzag(TOL), Stop::new());
    let whole = c.hull_points(0.1, 0.9).unwrap();
    let mut got = (Vec::new(), 0.0_f64);
    let mut all = Budget::unlimited();
    let walked = c.walk_hull(0.1, 0.9, &mut all, &go, |p, by| {
        got.0.extend_from_slice(p);
        got.1 = got.1.max(by);
        true
    });
    assert_eq!((walked, got), (Ok(Some(true)), whole));
    // 13 knots inside, two ends, 14 pieces
    assert_eq!(all.used(), 29);
    for (limit, pieces) in [(0, 0), (14, 0), (15, 0), (16, 1), (28, 13)] {
        let (mut budget, mut n) = (Budget::new(limit), 0);
        let cut = c.walk_hull(0.1, 0.9, &mut budget, &go, |_, _| {
            n += 1;
            true
        });
        assert_eq!(
            (cut, n),
            (Err(CurveError::Exhausted(Exhausted { limit })), pieces)
        );
    }
    let (stop, mut n) = (Stop::new(), 0);
    let cut = c.walk_hull(0.1, 0.9, &mut Budget::unlimited(), &stop, |_, _| {
        n += 1;
        if n == 3 {
            stop.set();
        }
        true
    });
    assert_eq!((cut, n), (Err(CurveError::Stopped), 3));
}

/// [`Curve::near_segment`] halves a piece whose hull reaches too far, and pays for the cuts
/// before they are listed and for each piece before its hull is made.
#[test]
fn near_a_segment_is_told_by_halving_and_paid_for_before() {
    // a parabola: its middle pole 1 off the segment, its middle 0.5
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let net = vec![[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]];
    let bow = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap()));
    let ends = [Point3::ORIGIN, Point3::new(2.0, 0.0, 0.0)];
    let (over, go) = (Extent1d::new(0.0, 1.0).unwrap(), Stop::new());
    let near = |radius| bow.near_segment(&over, ends, radius, &mut Budget::unlimited(), &go);
    assert!(near(1.1).unwrap().is_some_and(|d| (1.0..1.1).contains(&d)));
    assert!(near(0.6).unwrap().is_some_and(|d| (0.5..0.6).contains(&d)));
    assert_eq!(near(0.49), Ok(None));
    assert_eq!(near(f64::NAN), Ok(None));

    // a long one: 13 knots inside, two ends, 14 pieces, none halved
    let (c, over) = (zigzag(TOL), Extent1d::new(0.1, 0.9).unwrap());
    let ends = [
        Point3::new(VERTEX.x, VERTEX.y, VERTEX.z - 1.0),
        Point3::new(VERTEX.x, VERTEX.y, VERTEX.z + 1.0),
    ];
    let mut all = Budget::unlimited();
    let whole = c.farthest_from_segment(0.1, 0.9, ends[0], ends[1]);
    assert_eq!(c.near_segment(&over, ends, 1.0, &mut all, &go), Ok(whole));
    assert_eq!(all.used(), 29);
    for (limit, used) in [(0, 15), (14, 15), (15, 16), (28, 29)] {
        let mut budget = Budget::new(limit);
        let cut = c.near_segment(&over, ends, 1.0, &mut budget, &go);
        assert_eq!(cut, Err(CurveError::Exhausted(Exhausted { limit })));
        assert_eq!(budget.used(), used);
    }
    go.set();
    let cut = c.near_segment(&over, ends, 1.0, &mut Budget::unlimited(), &go);
    assert_eq!(cut, Err(CurveError::Stopped));
}

/// A piece with no hull has been paid for, with those before it.
#[test]
fn a_walk_that_meets_a_piece_with_no_hull_pays_for_it() {
    let mut points = vec![[0.0; 3]; 17];
    points[12][0] = f64::MAX;
    points[13][0] = -f64::MAX;
    let mut knots = vec![0.0];
    knots.extend((0..=16).map(|k| f64::from(k) / 16.0));
    knots.push(1.0);
    let knots = KnotVector::new(1, knots).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
    assert!(c.hull_points(0.0, 1.0).is_none());
    let (mut budget, mut n) = (Budget::unlimited(), 0);
    let walked = c.walk_hull(0.0, 1.0, &mut budget, &Stop::new(), |_, _| {
        n += 1;
        true
    });
    assert_eq!(walked, Ok(None));
    assert!((11..=13).contains(&n), "{n}");
    assert_eq!(budget.used(), 17 + n + 1);
}
