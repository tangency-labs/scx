// Written for solidcorex. Apache-2.0.
//! The checks a solved crossing passes, each on the smallest geometry that decides it (row
//! `PF6266`, t2 review 1221zzTK): a ball's station on its edge, its contact with a face, and
//! its path at a round's end.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::{Document, Edge};
use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::Net as Points;

use super::super::{Cut, Round};
use super::*;

fn tol() -> f64 {
    Document::default().resolution().approx().mm()
}

fn block() -> Brep {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let one = Length::from_mm(1.0);
    scx_make::block(
        &frame,
        [one; 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// A round whose edge is `curve` over `[lo, hi]`, left from its low end where `forward`.
fn round(curve: Curve, [lo, hi]: [f64; 2], forward: bool) -> Round {
    Round {
        edge: block().edges().map(Edge::id).next().unwrap(),
        faces: [0, 1],
        radius: 1.0,
        curve,
        interval: Extent1d::new(lo, hi).unwrap(),
        forward,
    }
}

/// How far along `round`'s edge `target` is stationed, where it is.
fn at(round: &Round, target: Point3) -> f64 {
    match round.station(target, tol()) {
        Along::At(d) => d,
        other => panic!("{target:?}: {other:?}"),
    }
}

/// On the edge `x` from 0 to 1 (t2 review 1221zzUX, section 3), from either end of it: a target
/// over the far side cuts the whole edge, one behind the vertex none of it, and one over an
/// end, or well off to the side inside, is stationed there.
#[test]
fn a_target_past_an_edges_end_cuts_the_whole_edge() {
    let line = || Curve::from(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let ahead = round(line(), [0.0, 1.0], true);
    let back = round(line(), [0.0, 1.0], false);
    let over = |x: f64| Point3::new(x, 3.0, -4.0);
    let t = tol();
    for x in [2.0, 1.0 + 10.0 * t] {
        assert_eq!(ahead.station(over(x), t), Along::PastEnd, "over {x}");
        assert_eq!(back.station(over(x), t), Along::Behind, "over {x}");
    }
    for x in [-1.0, -10.0 * t] {
        assert_eq!(ahead.station(over(x), t), Along::Behind, "over {x}");
        assert_eq!(back.station(over(x), t), Along::PastEnd, "over {x}");
    }
    for x in [0.0, 0.25, 1.0] {
        let (a, b) = (at(&ahead, over(x)), at(&back, over(x)));
        assert!((a - x).abs() <= 2e-3 * t, "over {x}: {a}");
        assert!((b - (1.0 - x)).abs() <= 2e-3 * t, "over {x}: {b}");
    }
}

/// Along a circle of radius 10 from angle 0, a target at radius 7 and angle `a` is stationed
/// `10 a` along, however far round: Newton alone from the vertex leaves the arc past about 67
/// degrees, and runs away from the target past 90. One past an arc's end cuts it whole; one the
/// circle's axis holds (every plane square to the arc passes through it) has no station.
#[test]
fn a_target_far_round_an_arc_is_stationed_at_its_angle() {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let circle =
        Curve::from(scx_curve::Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap());
    let t = tol();
    let over = |deg: f64| {
        let (sin, cos) = scx_num::fmath::sin_cos(deg.to_radians());
        Point3::new(7.0 * cos, 7.0 * sin, 2.0)
    };
    let arc = |deg: f64, forward| round(circle.clone(), [0.0, deg.to_radians()], forward);
    for (end, deg) in [
        (170.0, 10.0),
        (170.0, 65.0),
        (170.0, 80.0),
        (170.0, 100.0),
        (170.0, 165.0),
        (300.0, 10.0),
        (300.0, 80.0),
        (300.0, 120.0),
    ] {
        let want = 10.0 * f64::to_radians(deg);
        let got = at(&arc(end, true), over(deg));
        assert!((got - want).abs() <= 1e-2 * t, "{deg} of {end}: {got}");
        let got = at(&arc(end, false), over(end - deg));
        assert!(
            (got - want).abs() <= 1e-2 * t,
            "{deg} of {end}, back: {got}"
        );
    }
    assert_eq!(arc(40.0, true).station(over(60.0), t), Along::PastEnd);
    assert_eq!(arc(40.0, true).station(over(-20.0), t), Along::Behind);
    let axis = Point3::new(0.0, 0.0, 2.0);
    assert_eq!(arc(170.0, true).station(axis, t), Along::Unresolved);
}

/// Beside the circle's axis the plane at the vertex passes within `4e-9` of targets whose
/// stations lie far off along the arc (t2 review 1221zzZR, item 5): each is stationed at its own
/// angle, `10 atan2(y, x)`, from either end, and one so near the axis that the points' rounding
/// alone moves its station past the resolution has none.
#[test]
fn a_target_beside_an_arcs_axis_is_stationed_along_it() {
    let circle = |c: Point3| {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(c, z, x).unwrap();
        Curve::from(scx_curve::Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap())
    };
    let t = tol();
    let turn = 1.5;
    for (x, y) in [
        (1e-3, 4e-9),
        (1e-3, 1e-9),
        (1e-3, 1e-3),
        (1e-5, 1e-11),
        (1e-7, 3e-8),
    ] {
        let want = 10.0 * scx_num::fmath::atan2(y, x);
        // the points' rounding, 3e-14 here, over the offset's rate, `|(x, y)| / 10`
        let held = 2e-3 * t + 3e-13 / scx_num::fmath::hypot(x, y);
        let ahead = round(circle(Point3::ORIGIN), [0.0, turn], true);
        let got = at(&ahead, Point3::new(x, y, 2.0));
        assert!((got - want).abs() <= held, "({x}, {y}): {got}, not {want}");
        // the same from the far end: the target as far short of the end's angle
        let (sin, cos) = scx_num::fmath::sin_cos(turn);
        let turned = Point3::new(x * cos + y * sin, x * sin - y * cos, 2.0);
        let back = round(circle(Point3::ORIGIN), [0.0, turn], false);
        let got = at(&back, turned);
        assert!(
            (got - want).abs() <= held,
            "({x}, {y}), back: {got}, not {want}"
        );
    }
    let arc = round(circle(Point3::ORIGIN), [0.0, turn], true);
    // 8 resolutions behind the vertex, and the arc's end as far short of the station
    assert_eq!(arc.station(Point3::new(1e-3, -4e-9, 0.0), t), Along::Behind);
    let short = round(circle(Point3::ORIGIN), [0.0, 0.1], true);
    let (sin, cos) = scx_num::fmath::sin_cos(0.1 + 4e-6);
    let past = Point3::new(1e-3 * cos, 1e-3 * sin, 0.0);
    assert_eq!(short.station(past, t), Along::PastEnd);
    for (x, y) in [(1e-9, 0.0), (1e-9, 1e-9), (1e-10, 3e-10)] {
        let got = arc.station(Point3::new(x, y, 0.0), t);
        assert_eq!(got, Along::Unresolved, "({x}, {y})");
    }
}

/// A straight spline run at an uneven speed (t2 review 1222aT, section 2): `x = 1e-5 t + t^2`
/// over the unit parameter, whose second derivative lies along it and moves no plane. A target
/// over `x` is stationed at `x` from the slow end and `1.00001 - x` from the other; past
/// either end the edge is cut whole or not at all.
#[test]
fn a_station_does_not_follow_the_parameters_speed() {
    let len = 1.000_01;
    let slow = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [5e-6, 0.0, 0.0], [len, 0.0, 0.0]],
        None,
    )
    .unwrap();
    let curve = Curve::from(slow);
    let t = tol();
    let (ahead, back) = (
        round(curve.clone(), [0.0, 1.0], true),
        round(curve, [0.0, 1.0], false),
    );
    for side in [0.0, 3.0] {
        let over = |x: f64| Point3::new(x, side, -side);
        for x in [0.0, 1e-9, 4e-6, 1e-4, 0.1, 0.5, 1.0, len] {
            let (a, b) = (at(&ahead, over(x)), at(&back, over(x)));
            assert!((a - x).abs() <= 1e-2 * t, "over {x}: {a}");
            assert!((b - (len - x)).abs() <= 1e-2 * t, "over {x}, back: {b}");
        }
        for past in [10.0 * t, 1.0] {
            assert_eq!(ahead.station(over(len + past), t), Along::PastEnd);
            assert_eq!(back.station(over(len + past), t), Along::Behind);
            assert_eq!(ahead.station(over(-past), t), Along::Behind);
            assert_eq!(back.station(over(-past), t), Along::PastEnd);
        }
    }
}

/// An edge hardly moving in its parameter at one end, and curved there (t2 review 1222bS):
/// `(1e-5 t + t^2, 1e-3 t^2)` over the unit parameter. The offset's rate at the slow end is
/// past `1e7`, which says nothing of where a target lies. One 0.1 ahead of the end's plane has
/// its station 0.103 along, where `(T - C) . C'` falls through zero (at `t = 0.3209308975`,
/// bisected apart, the lengths by Simpson's rule), from either end; one 0.1 behind that plane
/// is off the edge; and one the plane itself holds, its offset growing from there, has another
/// station 0.003 along, so from the slow end neither is taken.
#[test]
fn a_station_inside_an_edge_is_not_its_end() {
    let bent = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [5e-6, 0.0, 0.0], [1.000_01, 1e-3, 0.0]],
        None,
    )
    .unwrap();
    let curve = Curve::from(bent);
    let t = tol();
    let (ahead, back) = (
        round(curve.clone(), [0.0, 1.0], true),
        round(curve, [0.0, 1.0], false),
    );
    let over = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let near = |got: Along, want: f64| matches!(got, Along::At(d) if (d - want).abs() <= t);
    let got = [
        ahead.station(over(0.1, 3.0), t),
        back.station(over(0.1, 3.0), t),
        ahead.station(over(-0.1, -3.0), t),
        back.station(over(-0.1, -3.0), t),
        ahead.station(over(0.0, 3.0), t),
        back.station(over(0.0, 3.0), t),
    ];
    let holds = near(got[0], 0.102_999_901_763)
        && near(got[1], 0.897_010_598_232)
        && got[2] == Along::Behind
        && got[3] == Along::PastEnd
        && got[4] == Along::Unresolved
        && near(got[5], 0.997_010_775_368);
    assert!(holds, "{got:?}");
}

/// A far-centred arc passing beside the coordinates' origin is read from its centre: its points'
/// rounding is the centre's and the radius's, however small their own coordinates. At a radius
/// of `1e9` that is within the resolution and the station is found; at `1e11` it is past it,
/// and there is none, though the point and the target are millimetres from the origin.
#[test]
fn an_arc_far_from_its_centre_is_read_to_its_centres_rounding() {
    let arc = |r: f64| {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(Point3::new(-r, 0.0, 0.0), z, x).unwrap();
        let circle = scx_curve::Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
        round(Curve::from(circle), [0.0, 10.0 / r], true)
    };
    let target = Point3::new(0.0, 3.0, 1.0);
    let got = at(&arc(1e9), target);
    assert!((got - 3.0).abs() <= tol(), "{got}");
    assert_eq!(arc(1e11).station(target, tol()), Along::Unresolved);
}

/// What an edge's two crossings make of it: the farther is the edge's cut, one past its end
/// cuts it whole, and one not found is never read as no cut.
#[test]
fn a_crossing_not_found_is_never_no_cut() {
    let edge = block().edges().map(Edge::id).next().unwrap();
    let face = block().faces().map(scx_brep::Face::id).next().unwrap();
    let missed = Cut::Unresolved(face, CrossingMiss::NoStation);
    assert_eq!(Cut::To(1.0).farther(Cut::To(3.0)).least(edge), Ok(3.0));
    for cut in [Cut::To(0.0), Cut::To(3.0)] {
        for c in [cut.farther(Cut::Whole), Cut::Whole.farther(cut)] {
            assert_eq!(c.least(edge), Err(SetbackError::NoSetback { edge }));
        }
    }
    for cut in [Cut::To(3.0), Cut::Whole] {
        for c in [cut.farther(missed), missed.farther(cut)] {
            let why = CrossingMiss::NoStation;
            assert_eq!(c.least(edge), Err(SetbackError::NoCrossing { face, why }));
        }
    }
}

/// An edge bending square at a knot, `(0, 0) -> (1, 0) -> (1, 1)`: at the knot the curve is
/// read on the side walked from the vertex, so a target over the bend square to the first leg
/// is stationed there from the first leg's end, and one square to the second leg from the
/// other end.
#[test]
fn a_station_at_a_knot_reads_the_side_walked() {
    let bend = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let curve = Curve::from(bend);
    let t = tol();
    let over_first = Point3::new(1.0, -2.0, 0.0);
    let got = at(&round(curve.clone(), [0.0, 2.0], true), over_first);
    assert!((got - 1.0).abs() <= 2e-3 * t, "{got}");
    let over_second = Point3::new(3.0, 0.0, 0.0);
    let got = at(&round(curve, [0.0, 2.0], false), over_second);
    assert!((got - 1.0).abs() <= 2e-3 * t, "{got}");
}

/// The same bend, the target slightly to one side of the first leg's end (t2 review 1222bS).
/// Past it the offset jumps at the bend from ahead of one leg's plane to behind the other's,
/// and no plane square to the edge holds the target: opposite signs there are no station,
/// however near. Short of it the first leg's own plane does.
#[test]
fn an_offset_that_jumps_at_a_bend_is_no_station() {
    let bend = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let curve = Curve::from(bend);
    let t = tol();
    let (ahead, back) = (
        round(curve.clone(), [0.0, 2.0], true),
        round(curve, [0.0, 2.0], false),
    );
    for off in [1e-9, 1e-7, 1e-3] {
        let past = Point3::new(1.0 + off, -2.0, 0.0);
        let got = [ahead.station(past, t), back.station(past, t)];
        assert_eq!(got, [Along::Unresolved; 2], "past by {off}");
        let short = Point3::new(1.0 - off, -2.0, 0.0);
        let (a, b) = (at(&ahead, short), at(&back, short));
        assert!((a - (1.0 - off)).abs() <= 2e-3 * t, "short by {off}: {a}");
        assert!(
            (b - (1.0 + off)).abs() <= 2e-3 * t,
            "short by {off}, back: {b}"
        );
    }
}

/// The sheet over the polyline `run` in `z = 0`, drawn up `z` by 1, its normal out of the
/// material as `S_u x S_v` turns.
fn sheet(run: &[[f64; 2]]) -> Side {
    let mut knots = vec![0.0];
    knots.extend((0..run.len()).map(|i| f64::from(u32::try_from(i).unwrap())));
    knots.push(f64::from(u32::try_from(run.len() - 1).unwrap()));
    let points = run
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let surface = Surface::from(
        NurbsSurface::new(
            KnotVector::new(1, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Points::new(run.len(), 2, points).unwrap(),
            None,
        )
        .unwrap(),
    );
    Side {
        id: block().faces().map(scx_brep::Face::id).next().unwrap(),
        out: 1.0,
        seed: Point2::new(0.0, 0.0),
        reach: reach(&surface),
        surface,
    }
}

/// What [`Side::touches`] says of the ball of radius `r` touching `side` at `uv`.
fn touches(side: &Side, uv: Point2, r: f64) -> Result<(), SetbackError> {
    let st = side.at(uv).unwrap();
    let (c, _) = st.centre(r);
    let miss = |why| SetbackError::NoCrossing { face: side.id, why };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    side.touches(uv, &st, c, r, tol(), &miss, &mut budget, &stop)
}

fn why(got: Result<(), SetbackError>) -> Option<CrossingMiss> {
    match got {
        Ok(()) => None,
        Err(SetbackError::NoCrossing { why, .. }) => Some(why),
        Err(e) => panic!("{e:?}"),
    }
}

/// A face folded back on itself over a wall 0.015 thick: the ball of radius 0.01 on one sheet
/// has the other 0.005 from its centre, and is refused however large the corner's other rounds
/// are (the check knows only this ball's radius); with the wall 0.03 thick it touches.
#[test]
fn a_small_ball_is_held_to_its_own_radius() {
    let folded = |wall: f64| sheet(&[[0.0, 0.0], [1.0, 0.0], [1.0, wall], [0.0, wall]]);
    let uv = Point2::new(0.5, 0.5);
    let near = touches(&folded(0.015), uv, 0.01);
    assert_eq!(why(near), Some(CrossingMiss::NearerFoot));
    assert_eq!(why(touches(&folded(0.03), uv, 0.01)), None);
}

/// A contact the arithmetic cannot place to the resolution is refused, not passed: a flat
/// sheet running `1e12` either way (its points read to about `1e-2`), and a ball no larger
/// than the resolution on a small one.
#[test]
fn an_unresolved_contact_is_refused() {
    let uv = Point2::new(0.5, 0.5);
    let wide = sheet(&[[-1e12, 0.0], [1e12, 0.0]]);
    let small = sheet(&[[-1.0, 0.0], [1.0, 0.0]]);
    let unresolved = Some(CrossingMiss::Unresolved);
    assert_eq!(why(touches(&wide, uv, 0.01)), unresolved);
    assert_eq!(why(touches(&small, uv, tol())), unresolved);
    assert_eq!(why(touches(&small, uv, 0.01)), None);
}

/// A ball between two walls runs along their edge; one whose contact normals are the same or
/// opposed has no path to hold to it, one with nearly the same normals none that is known, and
/// one square to the edge runs neither way along it. A path leaning off the edge is one.
#[test]
fn a_path_needs_two_contact_normals() {
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let runs = |n: [Vec3; 2], along: Vec3| runs_along(n, 2.0 * ROUNDING, along, 1.0, tol());
    assert_eq!(runs([x, y], z), Ok(()));
    assert_eq!(runs([y, x], z), Ok(()), "either way round");
    assert_eq!(runs([x, x], z), Err(CrossingMiss::NoPath));
    assert_eq!(runs([x, -x], z), Err(CrossingMiss::NoPath));
    let nan = Vec3::new(f64::NAN, 0.0, 0.0);
    assert_eq!(runs([x, nan], z), Err(CrossingMiss::NoPath));
    // 1e-10 apart: the path's direction is known to about 3e-4, past the resolution
    let close = (x + y * 1e-10).normalized().unwrap().as_vec();
    assert_eq!(runs([x, close], z), Err(CrossingMiss::Unresolved));
    let lean = (z + x * 1e-3).normalized().unwrap().as_vec();
    assert_eq!(runs([x, y], lean), Ok(()));
    assert_eq!(runs([x, y], x), Err(CrossingMiss::Oblique));
}

/// Row `PF6266` (t2 review 1221zzUX): a tie, its faces read in either order. At a cube's corner,
/// its three edges rounded 1, each round clears at the same station (1) on both of its faces:
/// the first face read keeps the contact the least is taken at. The order changes no least,
/// and a blind bore of radius 0.3 into one face where its two rounds touch it (`(10, 9, 9)`)
/// is refused in both: at one station a round has one ball, so its two faces' contacts there
/// are the same pair whichever face named them.
#[test]
fn a_tie_reads_the_same_in_either_order_of_its_faces() {
    let doc = Document::default();
    let frame = |o, z| {
        let across = Vec3::new(0.0, 1.0, 0.0);
        Frame::new(o, z, across).unwrap()
    };
    let up = frame(Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
    let ten = Length::from_mm(10.0);
    let whole = scx_make::block(
        &frame(Point3::new(10.0, 0.0, 0.0), up.z().as_vec()),
        [ten; 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let far = whole
        .vertices()
        .map(scx_brep::Vertex::point)
        .max_by(|a, b| (a.x + a.y + a.z).total_cmp(&(b.x + b.y + b.z)))
        .unwrap();
    let into = frame(far + Vec3::new(-0.5, -1.0, -1.0), Vec3::new(1.0, 0.0, 0.0));
    let bore = scx_make::cylinder(
        &into,
        Length::from_mm(0.3),
        Length::from_mm(2.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let bored = scx_boolean::boolean(
        &whole,
        &bore,
        scx_boolean::BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    for (body, clear) in [(&whole, true), (&bored, false)] {
        let v = body.vertices().find(|v| (v.point() - far).length() < 1e-9);
        let v = v.unwrap().id();
        let edges = body.edges().filter(|e| e.ends().contains(&v));
        let asks = [BlendAsk {
            edges: edges.map(Edge::id).collect(),
            size: crate::Size::Radius(Length::from_mm(1.0)),
            section: scx_surface::blend::Section::Circle,
        }];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let res = doc.resolution().approx();
        let plan = crate::plan(body, &asks, res, &mut budget, &stop).unwrap();
        let corner = plan.corners().iter().find(|c| c.vertex() == v).unwrap();
        let mut net = net(body, &plan, &asks, corner, &mut budget, &stop).unwrap();
        for turned in [false, true] {
            if turned {
                net.sides.reverse();
                net.parts.faces.reverse();
                net.parts.rounds.reverse();
                for r in &mut net.parts.rounds {
                    r.faces = r.faces.map(|i| 2 - i);
                }
            }
            match net.least(&mut budget, &stop) {
                Ok(l) if clear => {
                    assert_eq!(l.len(), 3);
                    for d in l {
                        assert!((d - 1.0).abs() <= 2e-3 * tol(), "turned {turned}: {d}");
                    }
                }
                Err(SetbackError::NoCrossing {
                    why: CrossingMiss::OffFace,
                    ..
                }) if !clear => {}
                other => panic!("turned {turned}, clear {clear}: {other:?}"),
            }
        }
    }
}

/// A crossing is ahead, behind, or not told from either within what the pair's edges leave
/// open: then it claims as far as it may lie, and is never dropped.
#[test]
fn a_crossing_near_its_edge_s_start_claims_as_far_as_it_may_lie() {
    // the turned boxes' own, 1e-4 degrees off: 2.87e-7 ahead, known to a thousandth of `tol`
    assert_eq!(ahead(2.87e-7, 1e-3 * tol()), Ahead::Yes);
    assert_eq!(ahead(-2.87e-7, 1e-3 * tol()), Ahead::Behind);
    assert_eq!(ahead(1.0, 3.0), Ahead::Within(4.0));
    assert_eq!(ahead(-1.0, 3.0), Ahead::Within(2.0));
    assert_eq!(ahead(0.0, 0.0), Ahead::Within(0.0));
    // edges in one line leave their crossing anywhere
    let same = sine_between([Vec3::new(1.0, 0.0, 0.0); 2]);
    assert_eq!(ahead(1.0, 1e-9 / same), Ahead::Unresolved);
    // two lines started a hair either side of x and turned 15 degrees towards it cross at
    // `hair / sin 15` along each, within twice the hair over the sine of the 30 between them
    let hair = 1e-6;
    let turn = |deg: f64| {
        let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
        Vec3::new(c, s, 0.0)
    };
    let sine = sine_between([turn(15.0), turn(-15.0)]);
    let along = hair / scx_num::fmath::sin(15.0_f64.to_radians());
    assert!(along > 2.0 * hair && along < 2.0 * hair / sine);
}

/// A crossing past a net's end, 2 tolerances along its round, is let off only by a checked
/// crossing more than one tolerance farther on: not by one that may lie 4 along and may lie
/// behind, whichever comes first, nor by a tie.
#[test]
fn only_a_checked_crossing_lets_off_one_past_a_net_s_end() {
    let (tol, d) = (tol(), 2.0 * tol());
    let Ahead::Within(reach) = ahead(0.0, 4.0 * tol) else {
        panic!("told from behind")
    };
    assert!(reach > d + tol);
    let mut open = Claim::<u8>::default();
    open.within(reach);
    assert!(!open.clears(d, tol));
    assert_eq!((open.least(), open.contact()), (reach, None));
    // each order: (checked station, whether it lets the crossing off)
    for (far, clears) in [(2.0, false), (2.5, false), (3.5, true), (6.0, true)] {
        let far = far * tol;
        let mut first = Claim::default();
        first.within(reach);
        first.checked(far, 1_u8);
        let mut last = Claim::default();
        last.checked(far, 1_u8);
        last.within(reach);
        for claim in [first, last] {
            assert_eq!(claim.clears(d, tol), clears, "{claim:?}");
            // its contact is read though the other may lie farther
            assert_eq!(claim.contact(), Some(1));
            assert_eq!(claim.least(), far.max(reach));
        }
    }
    // exactly one tolerance farther is a tie
    let mut tie = Claim::default();
    tie.checked(d + tol, 1_u8);
    assert!(!tie.clears(d, tol));
}

/// The farther of two checked crossings gives the contact in either order; of two at one
/// station, the first.
#[test]
fn the_farthest_checked_crossing_gives_the_contact() {
    for order in [[(1.0, 'a'), (3.0, 'b')], [(3.0, 'b'), (1.0, 'a')]] {
        let mut claim = Claim::default();
        for (d, at) in order {
            claim.checked(d, at);
        }
        assert_eq!((claim.least(), claim.contact()), (3.0, Some('b')));
    }
    let mut claim = Claim::default();
    claim.checked(3.0, 'a');
    claim.checked(3.0, 'b');
    assert_eq!(claim.contact(), Some('a'));
}

/// A direction of no length has no sine, and the other's does not stand in for it.
#[test]
fn a_sine_that_is_not_known_is_not_dropped() {
    let x = Vec3::new(1.0, 0.0, 0.0);
    let none = sine_between([x, Vec3::new(0.0, 0.0, 0.0)]);
    let right = sine_between([x, Vec3::new(0.0, 1.0, 0.0)]);
    assert_eq!(right, 1.0);
    for sine in [lesser_sine(none, right), lesser_sine(right, none)] {
        assert_eq!(ahead(1.0, 1e-9 / sine), Ahead::Unresolved);
    }
    assert_eq!(lesser_sine(right, 0.5), 0.5);
}

/// Three rounds of 1e-3 at a block's corner, on its NURBS twin: each crossing lies 1e-3 along
/// both of its rounds. An edge that starts 6e-4 off the vertex leaves the crossing of the two
/// others, short as it is, where it was, and only its own are less well known.
#[test]
fn an_edge_that_misses_the_vertex_changes_no_other_pair_s_claim() {
    let doc = Document::default();
    let body = scx_bodyq::nurbs_twin(&block(), &[]).unwrap().body;
    let v = body.vertices().next().unwrap().id();
    let edges: Vec<EdgeId> = (body.edges())
        .filter(|e| e.ends().contains(&v))
        .map(Edge::id)
        .collect();
    let r = 1e-3;
    let asks = [BlendAsk {
        edges,
        size: crate::Size::Radius(Length::from_mm(r)),
        section: scx_surface::blend::Section::Circle,
    }];
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let plan = crate::plan(&body, &asks, doc.resolution().approx(), &mut budget, &stop).unwrap();
    let corner = plan.corners().iter().find(|c| c.vertex() == v).unwrap();
    let mut net = net(&body, &plan, &asks, corner, &mut budget, &stop).unwrap();
    let before = net.least(&mut budget, &stop).unwrap();
    assert_eq!(before.len(), 3);
    for l in &before {
        assert!((l - r).abs() <= 1e-3 * tol(), "{before:?}");
    }
    // the third edge moved across itself, along the first
    let along = net.parts.rounds[0].first().1.normalized().unwrap().as_vec();
    let third = &mut net.parts.rounds[2];
    let shift = Affine::translation(along * 6e-4);
    third.curve = third.curve.transformed(&shift).unwrap().0;
    let shared = net
        .sides
        .iter()
        .enumerate()
        .find(|(i, _)| !net.parts.rounds[2].faces.contains(i));
    assert!(shared.is_some(), "the first two rounds' own face");
    let after = net.least(&mut budget, &stop).unwrap();
    for k in 0..3 {
        // its own crossings are ahead by more than the 6e-4 they are known to
        assert!((after[k] - r).abs() <= 1e-3 * tol(), "{after:?}");
    }
    assert_eq!(after[..2], before[..2]);
}

/// Row `PF6552`: a ball of radius 3 rolling round a cylinder of radius `rho` against a plane
/// square to its axis. Its contact on the cylinder moves at `1 / (1 - s r k)` of its centre's
/// speed: `rho / (rho + 3)` outside it, `rho / (rho - 3)` inside, enclosed closely. The rib at a
/// corner divides by it, so it is refused by name where it is not proved clear of zero: on a
/// cylinder no thicker than the resolution; and where the ball fills the cylinder its centre
/// does not move, and no speed is given.
#[test]
fn a_contact_that_stands_still_is_refused() {
    let r = 3.0;
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let side = |surface: Surface, out: f64| Side {
        id: block().faces().next().unwrap().id(),
        reach: reach(&surface),
        surface,
        out,
        seed: Point2::new(0.0, 0.0),
    };
    let floor = side(Surface::Plane(scx_surface::Plane::new(frame)), 1.0);
    // `out` 1: the material is inside the cylinder and a concave round's ball outside it
    let speed = |rho: f64, inside: bool| {
        let rod = scx_surface::Cylinder::new(frame, Length::from_mm(rho), Sense::Forward).unwrap();
        let rod = side(Surface::Cylinder(rod), if inside { -1.0 } else { 1.0 });
        rail_speed(
            [
                (&rod, Point2::new(0.3, 2.0)),
                (&floor, Point2::new(5.0, 1.0)),
            ],
            -r,
            tol(),
        )
    };
    for (rho, inside, want) in [
        (10.0, false, 10.0 / 13.0),
        (0.1, false, 0.1 / 3.1),
        (10.0, true, 10.0 / 7.0),
        (3.5, true, 7.0),
    ] {
        let got = speed(rho, inside).unwrap();
        assert!(
            got.lo <= want && want <= got.hi,
            "{rho} {inside}: {got:?} {want}"
        );
        assert!(got.hi - got.lo <= 1e-2 * want, "{rho} {inside}: {got:?}");
        assert_eq!(moves(Some(got), r, tol()), Ok(()));
    }
    let thin = speed(0.5 * tol(), false);
    assert_eq!(
        moves(thin, r, tol()),
        Err(CrossingMiss::Unresolved),
        "{thin:?}"
    );
    let full = speed(r, true);
    assert_eq!(full, None);
    assert_eq!(moves(full, r, tol()), Err(CrossingMiss::Unresolved));
}
