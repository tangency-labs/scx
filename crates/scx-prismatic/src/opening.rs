// Written for solidcorex. Apache-2.0.
//! The faces that lie round a line through a body's air: whether an opening in them, cut across the
//! creases between them, closes round the line ([`faces_round`]).
//!
//! An opening inside one face is in that face's outline
//! ([`point_within_face_outline`](scx_bodyq::point_within_face_outline)). One cut across a crease is
//! a notch in each face there and inside none of them, but inside the faces taken as one: walked
//! from face to face over the edges they share, its rim is a closed loop. Whatever shape it has, it
//! is told by the turn of that loop about the line (issue #1378).

use std::collections::{BTreeMap, BTreeSet};

use core::f64::consts::{PI, TAU};

use scx_bodyq::BodyqError;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, FaceSide, Use};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::atan2;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

/// Halvings of an edge until a piece is told from the line: past them the edge meets it.
const HALVINGS: usize = 40;

/// Pays for the units of the next read before it is done, or says why it is not to be done.
type Pay<'a> = dyn FnMut(u64) -> Result<(), BodyqError> + 'a;

/// The uses of the faces taken as one, by the edge each is of.
type ByEdge<'a> = BTreeMap<EdgeId, Vec<Use<'a>>>;

/// The faces of `start` whose opening closes round the z axis of `at`, where the faces are taken as
/// one over the edges two of them share. Each of `start` has its normal out of the material leaning
/// against the axis, so seen against the axis each loop of their boundary runs with their material on
/// its left: the outer one once round counter-clockwise, and the rim of an opening round the axis
/// once clockwise.
///
/// The turn of each loop is proved: its edges are halved until each piece, by its enclosure, keeps
/// off the axis. A loop with an edge that meets the axis closes round nothing.
///
/// Each use of `start` is a unit when it is listed and one when it is asked for the boundary, each
/// step of a walk is one, those round a vertex over inner edges too, and each enclosure of a piece is
/// one for each span it reads. The stop is asked before each.
///
/// # Errors
///
/// [`BodyqError::Exhausted`] and [`BodyqError::Cancelled`].
pub(crate) fn faces_round(
    body: &Brep,
    start: &BTreeSet<FaceId>,
    at: &Frame,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, BodyqError> {
    round_paying(body, start, at, &mut |units| paid(budget, stop, units))
}

/// Asks for the stop, then charges `units`.
fn paid(budget: &mut Budget, stop: &Stop, units: u64) -> Result<(), BodyqError> {
    stop.check()?;
    Ok(budget.charge(units)?)
}

/// [`faces_round`], paying through `pay`.
fn round_paying(
    body: &Brep,
    start: &BTreeSet<FaceId>,
    at: &Frame,
    pay: &mut Pay<'_>,
) -> Result<BTreeSet<FaceId>, BodyqError> {
    let mut by_edge = ByEdge::new();
    for u in start
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
    {
        pay(1)?;
        by_edge.entry(u.edge().id()).or_default().push(u);
    }
    // The uses on the boundary of the faces taken as one that no walk has passed yet.
    let mut left: BTreeMap<(FaceId, usize, usize), Use<'_>> = BTreeMap::new();
    for &u in by_edge.values().flatten() {
        pay(1)?;
        if across(u, &by_edge).is_none() {
            left.insert(key(u), u);
        }
    }
    let mut found = BTreeSet::new();
    while let Some((_, first)) = left.pop_first() {
        let (mut turn, mut faces) = (Some(0.0), BTreeSet::new());
        let mut u = first;
        loop {
            pay(1)?;
            faces.insert(u.face().id());
            if let Some(sum) = turn {
                turn = turn_of(u, at, pay)?.map(|t| sum + if forward(u) { t } else { -t });
            }
            // On past each edge the next face shares, round the vertex where they meet.
            u = after(u);
            while let Some(over) = across(u, &by_edge) {
                pay(1)?;
                u = after(over);
            }
            if key(u) == key(first) || left.remove(&key(u)).is_none() {
                break;
            }
        }
        if turn.is_some_and(|t| (t + TAU).abs() < PI) {
            found.extend(faces);
        }
    }
    Ok(found)
}

/// Whether the walk runs `u`'s loop as it is stored: a loop has its face on its left seen from the
/// front, and the walk has it so seen from outside the material.
fn forward(u: Use<'_>) -> bool {
    !u.face().shell(FaceSide::Front).region().is_solid()
}

/// The use the walk runs after `u` in its loop.
fn after(u: Use<'_>) -> Use<'_> {
    if forward(u) { u.next() } else { u.prev() }
}

/// Where a use is: its face, its loop and its place there.
fn key(u: Use<'_>) -> (FaceId, usize, usize) {
    (u.face().id(), u.lp().index(), u.position())
}

/// The other use of `u`'s edge, where the edge lies between two of the faces listed in `by_edge` or
/// twice on one.
fn across<'a>(u: Use<'a>, by_edge: &ByEdge<'a>) -> Option<Use<'a>> {
    let edge = u.edge();
    // read off the list: `Edge::uses` looks through all the loops of each face for its use
    let &[a, b] = by_edge.get(&edge.id())?.as_slice() else {
        return None;
    };
    (edge.fins().len() == 2).then_some(if key(a) == key(u) { b } else { a })
}

/// How far `u`'s edge, run as its loop runs it, turns counter-clockwise about the axis of `at` seen
/// against it, or `None` where it is not told from meeting the axis.
fn turn_of(u: Use<'_>, at: &Frame, pay: &mut Pay<'_>) -> Result<Option<f64>, BodyqError> {
    let edge = u.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Some(0.0));
    };
    let turn = turn_over(curve, [interval.min(), interval.max()], at, pay)?;
    Ok(turn.map(|t| t * u.sense().sign()))
}

/// [`turn_of`] for `curve` from `a` to `b`.
fn turn_over(
    curve: &Curve,
    [a, b]: [f64; 2],
    at: &Frame,
    pay: &mut Pay<'_>,
) -> Result<Option<f64>, BodyqError> {
    // Seen against the axis: x by y runs clockwise there.
    let (x, y) = (at.x().as_vec(), -at.y().as_vec());
    let from_axis = |p: Point3<Ivl>| {
        let d = p - at.origin().map(Ivl::from);
        let along = |v: Vec3| d.dot(v.map(Ivl::from));
        [along(x), along(y)]
    };
    let mut sum = 0.0;
    let mut work = vec![(a, b, 0)];
    while let Some((a, b, depth)) = work.pop() {
        pay(curve.spans_over(a, b) as u64)?;
        // A box that holds the axis on none of its sides lies in a half plane beside it, so the
        // piece turns by less than half a turn: by the angle between its ends.
        let [u, v] = from_axis(curve.point_over(Ivl::new(a, b)));
        if u.lo > 0.0 || u.hi < 0.0 || v.lo > 0.0 || v.hi < 0.0 {
            pay(2)?;
            let [p, q] = [a, b].map(|t| from_axis(curve.point_over(Ivl::from(t))).map(Ivl::mid));
            sum += atan2(p[0] * q[1] - p[1] * q[0], p[0] * q[0] + p[1] * q[1]);
            continue;
        }
        let mid = 0.5 * (a + b);
        if depth >= HALVINGS || !(mid > a && mid < b) {
            return Ok(None);
        }
        work.push((mid, b, depth + 1));
        work.push((a, mid, depth + 1));
    }
    Ok(Some(sum))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_curve::Circle;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_num::units::Length;

    use super::*;

    /// `n` points round the z axis at the radius `r` and height `z`.
    fn ring(n: usize, r: f64, z: f64) -> impl Iterator<Item = Point3> {
        (0..n).map(move |i| {
            #[allow(clippy::cast_precision_loss, reason = "a small count")]
            let (sin, cos) = scx_num::fmath::sin_cos(TAU * (i as f64 + 0.25) / n as f64);
            Point3::new(r * cos, r * sin, z)
        })
    }

    fn made(corners: &[Point3], rings: &[Vec<usize>]) -> Brep {
        let doc = Document::default();
        scx_make::polyhedron(corners, rings, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The faces of `b` with every corner higher than `z`.
    fn above(b: &Brep, z: f64) -> BTreeSet<FaceId> {
        let high = |f: &Face<'_>| f.uses().all(|u| u.start().point().z > z);
        b.faces().filter(high).map(Face::id).collect()
    }

    /// Straight down at `(x, y)`.
    fn down(x: f64, y: f64) -> Frame {
        Frame::new(
            Point3::new(x, y, 0.0),
            Vec3::new(0.0, 0.0, -1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// A dish of `n` slopes that rise away from a pilot of `n` sides through its middle, and its
    /// slopes.
    fn dish(n: usize) -> (Brep, BTreeSet<FaceId>) {
        let corners: Vec<Point3> = ring(n, 10.0, 4.0)
            .chain(ring(n, 2.0, 0.0))
            .chain(ring(n, 10.0, -8.0))
            .chain(ring(n, 2.0, -8.0))
            .collect();
        let mut rings = Vec::new();
        for i in 0..n {
            let j = (i + 1) % n;
            let quad = |a: usize, b: usize| vec![a * n + i, a * n + j, b * n + j, b * n + i];
            // slope, wall of the pilot, underside, outer wall
            rings.extend([quad(0, 1), quad(1, 3), quad(3, 2), quad(2, 0)]);
        }
        let b = made(&corners, &rings);
        let slopes = above(&b, -1.0);
        assert_eq!(slopes.len(), n);
        (b, slopes)
    }

    /// A cone of `n` flat sides, and all of its sides but one.
    fn spire(n: usize) -> (Brep, BTreeSet<FaceId>) {
        let mut corners: Vec<Point3> = ring(n, 10.0, 0.0).collect();
        corners.push(Point3::new(0.0, 0.0, 5.0));
        let mut rings: Vec<Vec<usize>> = (0..n).map(|i| vec![i, (i + 1) % n, n]).collect();
        rings.push((0..n).rev().collect());
        let b = made(&corners, &rings);
        let up = |f: &Face<'_>| f.uses().any(|u| u.start().point().z > 1.0);
        let mut sides: BTreeSet<FaceId> = b.faces().filter(up).map(Face::id).collect();
        assert_eq!(sides.len(), n);
        sides.pop_last();
        (b, sides)
    }

    /// What `walk` pays, one entry a payment. A grant of all of it but the last unit, and any lesser
    /// one, runs out; a stop that comes before any one payment is the answer, and nothing after it is
    /// read.
    fn paid_and_halted<T: PartialEq + core::fmt::Debug>(
        walk: impl Fn(&mut Pay<'_>) -> Result<T, BodyqError>,
        want: &T,
    ) -> Vec<u64> {
        let mut costs = Vec::new();
        let got = walk(&mut |units| {
            costs.push(units);
            Ok(())
        });
        assert_eq!(&got.unwrap(), want);
        let (whole, go) = (costs.iter().sum::<u64>(), Stop::new());
        let mut exact = Budget::new(whole);
        assert_eq!(&walk(&mut |n| paid(&mut exact, &go, n)).unwrap(), want);
        for grant in [0, 1, whole / 3, whole / 2, whole - 1] {
            let mut budget = Budget::new(grant);
            let got = walk(&mut |n| paid(&mut budget, &go, n));
            assert!(matches!(got, Err(BodyqError::Exhausted { .. })), "{grant}");
        }
        for at in 0..costs.len() {
            let (stop, mut budget, mut asked) = (Stop::new(), Budget::unlimited(), 0);
            let got = walk(&mut |n| {
                if asked == at {
                    stop.set();
                }
                asked += 1;
                paid(&mut budget, &stop, n)
            });
            assert!(matches!(got, Err(BodyqError::Cancelled)), "{at}");
            assert_eq!(asked, at + 1);
        }
        costs
    }

    /// A pilot of 12 sides and one of 192 in a dish of as many slopes: found, for work that grows as
    /// the sides do.
    #[test]
    fn a_pilot_of_many_sides_over_as_many_creases_is_paid_side_by_side() {
        let whole = |n: usize| {
            let (b, slopes) = dish(n);
            let at = down(0.0, 0.0);
            let costs = paid_and_halted(|pay| round_paying(&b, &slopes, &at, pay), &slopes);
            // beside the pilot nothing closes round the axis but the outer edge
            let beside = down(6.0, 0.5);
            let none = faces_round(&b, &slopes, &beside, &mut Budget::unlimited(), &Stop::new());
            assert_eq!(none.unwrap(), BTreeSet::new());
            costs.iter().sum::<u64>()
        };
        let (few, many) = (whole(12), whole(192));
        // 4 uses a slope, each read twice, and two walks of a step a side and one over the crease
        assert!(many >= 12 * 192, "{many}");
        assert!((15 * few..=17 * few).contains(&many), "{few}, {many}");
    }

    /// The boundary of all the sides of a spire but one turns at its tip over every edge between
    /// them, in one step from use to use: each edge of that fan is paid and asked.
    #[test]
    fn a_long_fan_of_faces_round_one_corner_is_paid_edge_by_edge() {
        let whole = |n: usize| {
            let (b, sides) = spire(n);
            let at = down(1.0, 0.5);
            let costs = paid_and_halted(|pay| round_paying(&b, &sides, &at, pay), &BTreeSet::new());
            costs.iter().sum::<u64>()
        };
        let (few, many) = (whole(12), whole(192));
        // three uses a side, each read twice, and the fan
        assert!(many >= 7 * 190, "{many}");
        assert!(many <= 17 * few, "{few}, {many}");
    }

    /// A rim that is one spline of 200 spans is not read whole for one unit: each enclosure is paid
    /// by the spans in it.
    #[test]
    fn a_long_spline_is_paid_by_its_spans() {
        let at = down(0.0, 0.0);
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let round = Curve::Circle(Circle::new(up, Length::from_mm(2.0), Sense::Forward).unwrap());
        let mut rim = round.nurbs_over(Extent1d::new(0.0, TAU).unwrap()).unwrap();
        let [lo, hi] = [rim.domain().min(), rim.domain().max()];
        for i in 0..200 {
            let t = lo + (hi - lo) * (f64::from(i) + 0.37) / 200.0;
            rim = rim.insert_knot(t, 1).unwrap();
        }
        let rim = Curve::Nurbs(Arc::new(rim));
        let turn = turn_over(&rim, [lo, hi], &at, &mut |_| Ok(())).unwrap();
        // counter-clockwise from above, as it is seen against an axis that runs down
        assert!((turn.unwrap() - TAU).abs() < 1e-9, "{turn:?}");
        let costs = paid_and_halted(|pay| turn_over(&rim, [lo, hi], &at, pay), &turn);
        assert!(costs[0] >= 200, "{costs:?}");
        // the whole, and the pieces of at least one halving
        assert!(costs.iter().sum::<u64>() >= 400, "{costs:?}");
    }
}
