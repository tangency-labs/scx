// Written for solidcorex. Apache-2.0.
//! Whether a seam has the room to be laid on its wall (module [`laid`](super)).
//!
//! Laid, a line moves by as much as its gap. Beside a trim closer than that, or on a patch no wider,
//! it could come to lie on the other side of its neighbour, or turn about: past a ball's pole the
//! foot of its end is half a turn round. So it is laid only where
//!
//! - it is longer than twice the way it moves, and so is every edge that ends where it does;
//! - every other edge of the body is farther than that from the line as drawn and from the new one, over
//!   the whole of each (their boxes are, split where they are not: [`Room::apart`]), but for one that
//!   shares its corner. Each point of either line is within the move of one of the other (proved both
//!   ways before this is asked), so each point of a segment that joins two such is within half a move of
//!   one of its ends, and more than one and a half moves are left to what stays. The same holds for a
//!   point that a face names as a bound;
//! - an edge that shares its corner leaves that at 45 degrees or more from both lines ([`from_corner`]),
//!   seen on the wall, or in space where it is steep to the wall. As long as
//!   both turn by no more than 20 degrees from there, proved by their tangents' cones ([`Run`]), they
//!   are proved to meet at most once and near the corner, or within the zone of it, or not at all
//!   ([`parted`]). Their ends may lie apart: the line's end moves along the wall as well as onto it.
//!   Every other piece of that edge is farther than half the way the line moves from the line as drawn
//!   and from the new one: so it is not between the two, where each point is as near as that to one of
//!   them;
//! - the new line leaves its ends the way the old one did, seen on the wall;
//! - the wall is wider there than twice what the line may move to either side, or is at its pole
//!   ([`narrow`]).
//!
//! Which face an edge bounds, and what that lies on, is not asked: two surfaces that are not proved the
//! same may be so all the same (a cylinder's frame moved along its axis, a plane written as a spline), and
//! a line can come down on an edge of another face without crossing one of its own first, for it starts
//! off the wall. So an edge that crosses the wall near the seam holds it as well.
//!
//! Every edge is read as the file draws it, not as laid, so the order of the seams changes nothing. Two
//! that share no corner, both to be laid, stay apart, whichever of them is laid: the new line of the one
//! that moves the more, by `D`, is farther than `2 D` from the other's old line, and no point of the
//! other's new line is farther than `D` from that, so more than `D` is left between the two. Two that share one may start at different places: the
//! corner can lie off both, and each starts at the foot of its own end. Their new lines are compared with
//! each other before any is laid ([`both_compatible`]), and both stay as drawn where they are not proved
//! to go apart.

use core::f64::consts::{FRAC_PI_2, PI};
use core::ops::ControlFlow;
use std::collections::BTreeMap;

use scx_algo::box_tree::BoxTree;
use scx_brep::{EdgeId, VertexId};
use scx_curve::{Curve, Line};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::super::seam::Work;
use super::super::{Assembler, Result, box_over};
use super::{Laid, Proposal};

/// The cosine of the least angle at which a neighbour may leave the corner of a seam, and of the least
/// between it and the seam run on backwards for the two to count as crossing ways.
const LEAST_ANGLE: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// The most a run may turn, in radians: with [`LEAST_ANGLE`] between two of them, neither reaches the
/// other.
const TURN: f64 = 0.349;

/// The least angle between the tangents of two runs that go crossing ways, in radians: where they meet is
/// then no farther from the corner, along either, than twice what their ends are apart.
const CROSSING: f64 = core::f64::consts::FRAC_PI_6;

/// Less than the cosine of half the angle between a way and another reversed, 45 degrees at most
/// between them, and [`TURN`]: 42.5 degrees.
const ONWARD: f64 = 0.73;

/// The sine of the angle to the wall from which an edge is steep to it, 60 degrees: seen along the normal
/// it is too short to tell its way, and in space it is that far from every line on the wall.
const STEEP: f64 = 0.866;

/// How often a run is halved before it is said to turn too much.
const HALVINGS: u32 = 16;

/// The least cosine between the ways the old line and the new one leave an end.
const SAME_WAY: f64 = 0.8;

/// The share of the distance asked for below which pieces are not split any further: they are near.
const LEAST_PIECE: f64 = 1.0 / 16.0;

/// An edge as it is drawn, or a point that bounds a face: a line of no length, with no `id`.
struct Drawn {
    id: Option<EdgeId>,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
}

/// The edges of a body as they are drawn, to be asked which are near one.
pub(super) struct Room {
    edges: Vec<Drawn>,
    /// Each one's place there.
    place: BTreeMap<EdgeId, usize>,
    tree: BoxTree<Extent3d>,
    /// Whether an edge has no finite box: nothing is said then of what is near another.
    blind: bool,
}

/// The first stretch of a curve from a corner, over which it turns little.
struct Run {
    over: Extent1d,
    /// The way it goes there, seen along the wall's normal at the corner or in space. Every tangent of it,
    /// seen so, is within `turn` of that.
    way: Vec3,
    /// No more than [`TURN`].
    turn: f64,
}

/// An end of a seam.
struct End {
    vertex: VertexId,
    /// Whether the seam starts there.
    first: bool,
    /// The wall's normal there, where it has one.
    normal: Option<UnitVec3>,
}

/// A piece of a curve.
pub(super) type Piece<'a> = (&'a Curve, Extent1d);

impl Room {
    /// The edges of `asm` that `on` names, those that a face uses, and the points that bound a face.
    ///
    /// perf: a box for each and a tree of them, once for a body with a seam to be laid.
    pub(super) fn new(
        asm: &Assembler<'_>,
        on: &BTreeMap<EdgeId, Vec<usize>>,
        work: &mut Work<'_>,
    ) -> Result<Self> {
        let mut edges = Vec::new();
        let mut boxes = Vec::new();
        for e in &asm.edges {
            work.charge(weight(&e.curve))?;
            if !on.contains_key(&e.id) {
                continue;
            }
            let Some(b) = box_over(&e.curve, e.interval) else {
                return Ok(Self::blind());
            };
            edges.push(Drawn {
                id: Some(e.id),
                curve: e.curve.clone(),
                interval: e.interval,
                ends: e.ends,
            });
            boxes.push(b);
        }
        for f in &asm.faces {
            work.charge(1 + f.points.len())?;
            for &v in &f.points {
                let at = asm.vertex_point(v).and_then(|p| {
                    let here = Line::new(p, Vec3::X).ok()?;
                    Some((here, Extent1d::new(0.0, 0.0)?, Extent3d::from_point(p)?))
                });
                let Some((here, interval, b)) = at else {
                    return Ok(Self::blind());
                };
                edges.push(Drawn {
                    id: None,
                    curve: Curve::Line(here),
                    interval,
                    ends: [v, v],
                });
                boxes.push(b);
            }
        }
        work.charge(boxes.len())?;
        let place = (edges.iter().enumerate())
            .filter_map(|(k, e)| Some((e.id?, k)))
            .collect();
        Ok(Self {
            edges,
            place,
            tree: BoxTree::new(&boxes),
            blind: false,
        })
    }

    /// Of a body with an edge or a point that has no box.
    fn blind() -> Self {
        Self {
            edges: Vec::new(),
            place: BTreeMap::new(),
            tree: BoxTree::new(&[]),
            blind: true,
        }
    }

    /// Whether edge `id` may be put on `laid`, a line of `surface`, no point of it moving farther than `by`.
    ///
    /// perf: the edges and points whose boxes are near the seam's or its new line's, and pieces of those.
    pub(super) fn takes(
        &self,
        id: EdgeId,
        surface: &Surface,
        laid: &Laid,
        [by, zone]: [f64; 2],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        work.charge(1)?;
        if self.blind {
            return Ok(false);
        }
        let Some(edge) = self.place.get(&id).and_then(|&k| self.edges.get(k)) else {
            return Ok(false);
        };
        let old = (&edge.curve, edge.interval);
        let new = (&laid.curve, laid.over);
        let far = 2.0 * by;
        if laid
            .ends
            .iter()
            .any(|&p| narrow(surface, p, laid.across_u, [by, zone]))
        {
            return Ok(false);
        }
        let Some(own) = box_over(old.0, old.1).filter(|b| b.max_length() > far) else {
            return Ok(false);
        };
        let Some(own) = box_over(new.0, new.1).map(|b| b.union(own)) else {
            return Ok(false);
        };
        let mut ends: Vec<End> = Vec::new();
        for (k, v) in edge.ends.into_iter().enumerate() {
            let normal = laid
                .ends
                .get(k)
                .and_then(|&p| surface.normal(p, [Approach::Above; 2]));
            let t = if k == 0 { old.1.min() } else { old.1.max() };
            let at = [
                old.0.point(t),
                new.0.point(if k == 0 { new.1.min() } else { new.1.max() }),
            ];
            // at a pole there is no normal, and no way to tell the ways of two apart
            if let Some(n) = normal {
                let ways = [
                    run(old, k == 0, Some(n), work)?,
                    run(new, k == 0, Some(n), work)?,
                ];
                let [Some(a), Some(b)] = ways else {
                    return Ok(false);
                };
                if aside(at[1] - at[0], n) > by || a.way.dot(b.way) < SAME_WAY {
                    return Ok(false);
                }
            }
            ends.push(End {
                vertex: v,
                first: k == 0,
                normal,
            });
        }
        // Each box looked at is paid for before the next is, whether it is near or not.
        let walked = self.tree.visit_pruned(
            work,
            |_, _| false,
            |work, b| match work.charge(1) {
                Ok(()) => ControlFlow::Continue(!b.are_disjoint(&own, far)),
                Err(e) => ControlFlow::Break(Err(e)),
            },
            |work, k| {
                let clear = match self.edges.get(k) {
                    Some(other) if other.id != Some(id) => {
                        Self::clear_of(other, [old, new], &ends, by, zone, work)
                    }
                    _ => Ok(true),
                };
                match clear {
                    Ok(true) => ControlFlow::Continue(()),
                    not => ControlFlow::Break(not),
                }
            },
        );
        match walked {
            ControlFlow::Continue(()) => Ok(true),
            ControlFlow::Break(not) => not,
        }
    }

    /// Whether `other` leaves the seam the room to go from `old` to `new`.
    fn clear_of(
        other: &Drawn,
        [old, new]: [Piece<'_>; 2],
        ends: &[End],
        by: f64,
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let (piece, far) = ((&other.curve, other.interval), 2.0 * by);
        let corner = |v: &VertexId| ends.iter().any(|end| end.vertex == *v);
        if other.id.is_none() && other.ends.iter().any(corner) {
            // the seam's own corner
            return Ok(true);
        }
        // the stretches of the old line and of this edge that a corner parts, and those of the new line
        let (mut before, mut after) = (Vec::new(), Vec::new());
        for end in ends {
            for (first, v) in [(true, other.ends[0]), (false, other.ends[1])] {
                if v != end.vertex {
                    continue;
                }
                let Some(n) = end.normal else {
                    return Ok(false);
                };
                if aside(start(piece, first) - start(old, end.first), n) > by {
                    return Ok(false);
                }
                let two = (piece, first);
                let Some(was) = from_corner((old, end.first), two, n, zone, work)? else {
                    return Ok(false);
                };
                let Some(now) = from_corner((new, end.first), two, n, zone, work)? else {
                    return Ok(false);
                };
                before.push(was);
                after.push(now);
            }
        }
        if before.is_empty() {
            return Ok(Self::apart(old, piece, far, &[], work)?
                && Self::apart(new, piece, far, &[], work)?);
        }
        if box_over(piece.0, piece.1).is_none_or(|b| b.max_length() <= far) {
            return Ok(false);
        }
        Ok(Self::apart(old, piece, 0.5 * by, &before, work)?
            && Self::apart(new, piece, 0.5 * by, &after, work)?)
    }

    /// Whether every point of `a` is farther than `need` from every point of `b`, but for the pairs of
    /// stretches of the two in `but`. Proved by boxes, split in halves; `false` too where pieces of a sixteenth of
    /// `need` do not tell.
    ///
    /// perf: a unit, and one for each pole of a spline, for each pair of pieces.
    fn apart(
        a: Piece<'_>,
        b: Piece<'_>,
        need: f64,
        but: &[(Extent1d, Extent1d)],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let mut left = vec![(a.1, b.1)];
        while let Some((s, t)) = left.pop() {
            work.charge(weight(a.0) + weight(b.0))?;
            let (Some(p), Some(q)) = (box_over(a.0, s), box_over(b.0, t)) else {
                return Ok(false);
            };
            if p.min_distance(&q) > need || but.iter().any(|(a, b)| holds(a, &s) && holds(b, &t)) {
                continue;
            }
            let [x, y] = [p.max_length(), q.max_length()];
            if x.max(y) <= LEAST_PIECE * need {
                return Ok(false);
            }
            let (split, other) = if x >= y { (s, t) } else { (t, s) };
            let mid = split.min() + (split.max() - split.min()) / 2.0;
            let halves = [
                Extent1d::new(split.min(), mid),
                Extent1d::new(mid, split.max()),
            ];
            for half in halves {
                // a range that rounding cannot halve
                let Some(half) = half.filter(|h| *h != split) else {
                    return Ok(false);
                };
                left.push(if x >= y { (half, other) } else { (other, half) });
            }
        }
        Ok(true)
    }
}

/// Whether the lines proposed for two seams that share a corner are proved to leave each other there and
/// meet nowhere else: at each shared corner their first runs are [`parted`], from where each line starts,
/// and all the rest of one is farther than the zone from all the rest of the other.
///
/// The two are taken in an order of their own places, so it does not matter which is given first.
///
/// perf: the first runs at each shared corner, and pieces of the two lines where they are near.
pub(super) fn both_compatible(
    a: &Proposal,
    b: &Proposal,
    zone: f64,
    work: &mut Work<'_>,
) -> Result<bool> {
    work.charge(1)?;
    let places = |p: &Proposal| {
        // one zero, whatever its sign
        let of = |t: f64| {
            let q = p.laid.curve.point(t);
            [q.x, q.y, q.z].map(|x| x + 0.0)
        };
        [of(p.laid.over.min()), of(p.laid.over.max())]
    };
    let [x, y] = [places(a), places(b)];
    let order = (x.iter().flatten().zip(y.iter().flatten()))
        .map(|(p, q)| p.total_cmp(q))
        .find(|o| o.is_ne());
    let [a, b] = if order == Some(core::cmp::Ordering::Greater) {
        [b, a]
    } else {
        [a, b]
    };
    let [one, two]: [Piece<'_>; 2] = [a, b].map(|p| (&p.laid.curve, p.laid.over));
    let mut but = Vec::new();
    for (k, v) in a.ends.into_iter().enumerate() {
        for (l, w) in b.ends.into_iter().enumerate() {
            if v != w {
                continue;
            }
            // at a pole there is no way to tell the two apart
            let Some(n) =
                (a.laid.ends.get(k)).and_then(|&p| a.surface.normal(p, [Approach::Above; 2]))
            else {
                return Ok(false);
            };
            let Some(runs) = from_corner((one, k == 0), (two, l == 0), n, zone, work)? else {
                return Ok(false);
            };
            but.push(runs);
        }
    }
    Room::apart(one, two, zone, &but, work)
}

/// Where `piece` starts (`first`) or ends.
fn start(piece: Piece<'_>, first: bool) -> Point3 {
    let over = piece.1;
    piece.0.point(if first { over.min() } else { over.max() })
}

/// The first runs of `one`, a line along a wall with the normal `n` there, and `two` from a corner they
/// share, each from its start or its end, where they are proved [`parted`]; `None` where they are not.
///
/// Seen along the normal, two that do not meet there do not meet. One that leaves the wall [`STEEP`]ly is
/// a point seen so, or nearly: that is compared in space.
fn from_corner(
    (one, a): (Piece<'_>, bool),
    (two, b): (Piece<'_>, bool),
    n: UnitVec3,
    zone: f64,
    work: &mut Work<'_>,
) -> Result<Option<(Extent1d, Extent1d)>> {
    let Some(way) = run(two, b, None, work)?.map(|r| r.way) else {
        return Ok(None);
    };
    let view = (way.dot(*n).abs() < STEEP).then_some(n);
    let (Some(s), Some(t)) = (run(one, a, view, work)?, run(two, b, view, work)?) else {
        return Ok(None);
    };
    let off = start(two, b) - start(one, a);
    let off = view.map_or(off, |n| off - *n * off.dot(*n));
    Ok(parted(&s, &t, off, zone).then_some((s.over, t.over)))
}

/// What reading a piece of `curve` costs.
fn weight(curve: &Curve) -> usize {
    match curve {
        Curve::Nurbs(n) => 1 + n.points().len(),
        _ => 1,
    }
}

/// Whether `a` holds all of `b`.
fn holds(a: &Extent1d, b: &Extent1d) -> bool {
    a.min() <= b.min() && b.max() <= a.max()
}

/// How long `v` is, seen along `normal`.
fn aside(v: Vec3, normal: UnitVec3) -> f64 {
    (v - *normal * v.dot(*normal)).length()
}

/// Whether the runs `a` and `b`, `b` starting `off` from where `a` does, both seen along one normal or both in space, are
/// proved to meet nowhere but where two edges that share a corner may.
///
/// Where they meet, the way along `a` to there less the way along `b` is `off`. Each of the two ways is in
/// the cone of its run's tangents, which is convex. So, with `least` the least angle between two
/// tangents, one of these holds:
///
/// - the meeting is within `|off| / sin(least)` along `a`, or `|off|` where they are square or more. Within
///   the zone of the corner, that is the corner;
/// - going crossing ways, also with one of them reversed, no chord of one is along a chord of the other.
///   They meet at most once, and no farther along either than [`CROSSING`] says;
/// - going opposite ways, `off` is more than 42.5 degrees from the middle between the way of `a` and the
///   reverse of that of `b`: they meet nowhere. Where it is less, they run past each other for a stretch
///   and could meet there many times, so that is not said to be apart.
fn parted(a: &Run, b: &Run, off: Vec3, zone: f64) -> bool {
    let cos = a.way.dot(b.way).clamp(-1.0, 1.0);
    if cos > LEAST_ANGLE {
        return false;
    }
    let least = fmath::acos(cos) - (a.turn + b.turn);
    let apart = off.length();
    if apart < zone * fmath::sin(least.min(FRAC_PI_2)) {
        return true;
    }
    if cos >= -LEAST_ANGLE {
        let other = PI - fmath::acos(cos) - (a.turn + b.turn);
        return least.min(other) >= CROSSING;
    }
    let onward = a.way - b.way;
    off.dot(onward) < ONWARD * apart * onward.length()
}

/// The run of `piece` from its start (`first`) or its end, seen along `normal`, or in space: the whole of it, or a half,
/// a quarter and so on, the longest whose tangents are all proved within [`TURN`] of its chord. `None`
/// where none is.
///
/// A unit tangent in a cone of half angle `h` about the unit chord `c` is within `h` of `c`. Seen
/// along the normal, where `c` is `l` long, it is within `asin(h / l)` of the way of `c`.
///
/// perf: the hull of the curve over each stretch, as a piece's box.
fn run(
    (curve, over): Piece<'_>,
    first: bool,
    normal: Option<UnitVec3>,
    work: &mut Work<'_>,
) -> Result<Option<Run>> {
    let mut long = over.max() - over.min();
    for _ in 0..HALVINGS {
        work.charge(weight(curve))?;
        let part = if first {
            Extent1d::new(over.min(), (over.min() + long).min(over.max()))
        } else {
            Extent1d::new((over.max() - long).max(over.min()), over.max())
        };
        let Some(part) = part else {
            return Ok(None);
        };
        if let Some(cone) = curve.tangent_cone(part.min(), part.max()) {
            let chord = if first { cone.axis } else { -cone.axis };
            let flat = normal.map_or(chord, |n| chord - *n * chord.dot(*n));
            let seen = flat.length();
            if cone.half_angle <= seen * fmath::sin(TURN) {
                return Ok(Some(Run {
                    over: part,
                    way: flat / seen,
                    turn: fmath::asin(cone.half_angle / seen),
                }));
            }
        }
        long /= 2.0;
    }
    Ok(None)
}

/// Whether `surface` across a seam that ends at `end` is no wider than twice what the seam may move to
/// either side, `by`: the ring round it there, or the row of a patch. Not where that is one point to
/// the zone: the end is at the pole.
fn narrow(surface: &Surface, end: Point2, across_u: bool, [by, zone]: [f64; 2]) -> bool {
    let domain = surface.domain();
    let (over, at) = if across_u {
        (domain.u, end.x)
    } else {
        (domain.v, end.y)
    };
    let places = match over {
        ParamDomain::Periodic { period, .. } => [at + 0.25 * period, at + 0.5 * period, at],
        ParamDomain::Bounded(x) => [x.min(), x.min() + (x.max() - x.min()) / 2.0, x.max()],
        _ => return false,
    };
    let p = surface.point(end);
    let wide = places
        .map(|x| {
            surface.point(if across_u {
                Point2::new(x, end.y)
            } else {
                Point2::new(end.x, x)
            })
        })
        .into_iter()
        .fold(0.0, |m: f64, q| m.max(p.distance(q)));
    wide > zone && wide <= 4.0 * by
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Runs of two straight legs that turn as far as they may, either way, from starts a unit apart: two
    /// that are said to be parted meet at most once, and then within two units of the corner along either;
    /// two that go opposite ways nowhere. Some of the others meet twice.
    #[test]
    fn runs_said_to_be_parted_meet_at_most_once_and_near() {
        let way = |a: f64| Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let degrees = |k: u32, step: f64| (f64::from(k) * step).to_radians();
        // the legs of a run and how far along each starts
        let legs = |from: Vec3, a: f64, turn: f64, [p, q]: [f64; 2]| {
            let (first, second) = (way(a + turn) * p, way(a - turn) * q);
            [(from, first, 0.0), (from + first, second, p)]
        };
        let sizes = [0.3, 1.1, 5.0].map(|p| [0.4, 2.3, 30.0].map(|q| [p, q]));
        let (mut parts, mut opposite, mut twice) = (0, 0, 0);
        for (between, toward) in (0..=24).flat_map(|i| (0..24).map(move |j| (i, j))) {
            let angle = degrees(between, 7.5);
            let off = way(degrees(toward, 15.0) + 0.01);
            for turn in [0.0, 0.17, TURN] {
                let run = |a: f64| Run {
                    over,
                    way: way(a),
                    turn,
                };
                let told = parted(&run(0.0), &run(angle), off, 1e-5);
                let back = parted(&run(angle), &run(0.0), -off, 1e-5);
                assert_eq!(told, back, "{between} {toward} {turn}");
                parts += usize::from(told);
                for (s, t) in [(turn, turn), (turn, -turn), (-turn, turn), (-turn, -turn)] {
                    for (&x, &y) in (sizes.iter().flatten())
                        .flat_map(|x| sizes.iter().flatten().map(move |y| (x, y)))
                    {
                        let mut met = Vec::new();
                        for (p, d, l) in legs(Vec3::ZERO, 0.0, s, x) {
                            for (q, e, m) in legs(off, angle, t, y) {
                                let n = d.cross(e).z;
                                let (i, k) = ((q - p).cross(e).z / n, (q - p).cross(d).z / n);
                                if n.abs() > 1e-9
                                    && (0.0..1.0).contains(&i)
                                    && (0.0..1.0).contains(&k)
                                {
                                    met.push((l + i * d.length()).max(m + k * e.length()));
                                }
                            }
                        }
                        twice += usize::from(met.len() > 1);
                        if told {
                            assert!(met.len() <= 1, "{between} {toward} {turn}: {met:?}");
                            // two legs are longer than what they span by 1 / cos(turn) at most
                            let far = 2.0 / fmath::cos(turn) + 1e-9;
                            assert!(met.iter().all(|&l| l <= far), "{between} {toward}: {met:?}");
                            if angle > 0.75 * PI + 1e-9 {
                                opposite += 1;
                                assert_eq!(met.len(), 0, "{between} {toward} {turn}");
                            }
                        }
                    }
                }
            }
        }
        assert!(
            parts > 100 && opposite > 100 && twice > 100,
            "{parts} {opposite} {twice}"
        );
    }

    /// Starts a hair apart are one corner: any angle from 45 degrees on will do, and what is not less
    /// than the zone is no hair.
    #[test]
    fn runs_from_one_corner_are_parted_from_45_degrees_on() {
        let run = |a: f64| Run {
            over: Extent1d::new(0.0, 1.0).unwrap(),
            way: Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
            turn: 0.0,
        };
        let told =
            |deg: f64, off: f64| parted(&run(0.0), &run(deg.to_radians()), Vec3::X * off, 1e-5);
        for off in [0.0, 1e-15, 9e-6] {
            assert!(!told(0.0, off) && !told(44.9, off), "{off}");
            assert!(
                told(90.0, off) && told(135.1, off) && told(180.0, off),
                "{off}"
            );
        }
        assert!(told(45.1, 0.0) && told(180.0, -1.0));
        assert!(!told(180.0, 1e-5) && !told(180.0, 1.0));
    }
}
