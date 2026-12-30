// Written for solidcorex. Apache-2.0.
//! Where a face's surface goes on over its seams (row PF8112). A plane no deeper than the tolerance
//! past a wall's generator is read as touching it along one line, though it crosses the wall to
//! either side, up to `sqrt(2 r depth)` away. A face that holds such a side and not the line is cut
//! there where it ends in a corner, and is not where it goes on, over a seam, into a face that holds
//! the line: that pair reads the touch for both. One face's extent does not tell the two apart, so
//! the closed form is told the faces of the same surface beside it ([`Beyond`]).

use core::cell::OnceCell;
use core::mem::discriminant;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, PoisonError};

use scx_brep::{Brep, EdgeShape, Face, FaceId, UvSide, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::analytic::{Beyond, Pieces};
use scx_surface::{Surface, same_surface};

use crate::geom::{Operands, Side};

/// Each face read, with the faces of its own surface across its edges.
type Mates = BTreeMap<(Side, FaceId), Arc<[FaceId]>>;

/// The faces of one surface with a face across its edges, each face read once for the operation.
/// A memo of what the operands decide.
#[derive(Debug, Default)]
pub(crate) struct SeamMemo(Mutex<Mates>);

impl Clone for SeamMemo {
    fn clone(&self) -> Self {
        let read = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        Self(Mutex::new(read.clone()))
    }
}

impl PartialEq for SeamMemo {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl SeamMemo {
    // perf: a face's edges once per operation, their faces' surfaces compared by parameters.
    fn mates(&self, body: &Brep, side: Side, face: Face<'_>) -> Arc<[FaceId]> {
        let mut read = self.0.lock().unwrap_or_else(PoisonError::into_inner);
        Arc::clone(
            read.entry((side, face.id()))
                .or_insert_with(|| mates(body, face).into()),
        )
    }
}

/// The faces on `face`'s own surface across an edge of just the two: at an edge of more, solids
/// touch, and a face of the same surface may be another's, facing the other way.
fn mates(body: &Brep, face: Face<'_>) -> Vec<FaceId> {
    let mut out = Vec::new();
    // perf: found once, by the first neighbour that asks: it reads the whole rim, which a wall
    // of many holes would do again for each of them.
    let own = OnceCell::new();
    let own = || {
        *own.get_or_init(|| {
            #[cfg(test)]
            tests::read_own();
            face.bounding_box()
        })
    };
    for used in face.loops().flat_map(scx_brep::Loop::uses) {
        let fins = used.edge().fins();
        if fins.len() != 2 {
            continue;
        }
        for id in fins.map(|f| f.face).filter(|&id| id != face.id()) {
            let one = body
                .face(id)
                .is_some_and(|other| one_surface(body, (face, own), other));
            if one && !out.contains(&id) {
                out.push(id);
            }
        }
    }
    out
}

/// One surface's faces over the seams of a face of the pair.
#[derive(Debug)]
struct Held<'a> {
    body: &'a Brep,
    /// The pair's own face.
    own: FaceId,
    mates: Vec<(FaceId, &'a Surface, Extent2d)>,
}

impl Pieces for Held<'_> {
    fn pieces(&self) -> Vec<(&Surface, Extent2d)> {
        self.mates.iter().map(|&(_, s, uv)| (s, uv)).collect()
    }

    fn held(&self, i: Option<usize>, line: (Point3, Vec3), run: [f64; 2]) -> Vec<[f64; 2]> {
        let id = match i {
            None => Some(self.own),
            Some(i) => self.mates.get(i).map(|&(id, ..)| id),
        };
        id.map_or_else(Vec::new, |id| on_trim(self.body, id, line, run))
    }

    fn clear(&self, line: (Point3, Vec3), run: [f64; 2], by: f64) -> Vec<[f64; 2]> {
        let clear = |faces: &[FaceId]| {
            let Some(mut read) = Read::of(self.body, faces, line, run, by) else {
                return Vec::new();
            };
            read.on.clear();
            read.parts(UvSide::Outside)
        };
        let mut runs = clear(&[self.own]);
        // A seam that ends at a hole's rim in the strip hides, by the strip's width, where the hole
        // begins: where the faces over the seams hold nothing either, no edge between them counts.
        if !self.mates.is_empty() {
            runs.extend(clear(&self.faces()));
        }
        runs
    }

    fn rims(&self, line: (Point3, Vec3), run: [f64; 2], by: f64) -> Vec<[f64; 2]> {
        rims(self.body, &self.faces(), line, run, by).unwrap_or_default()
    }

    fn only_ends(&self, line: (Point3, Vec3), run: [f64; 2], by: f64) -> bool {
        only_ends(self.body, &self.faces(), line, run, by).unwrap_or(false)
    }
}

impl Held<'_> {
    /// The pair's own face and those over its seams.
    fn faces(&self) -> Vec<FaceId> {
        let mates = self.mates.iter().map(|&(id, ..)| id);
        core::iter::once(self.own).chain(mates).collect()
    }
}

/// The loop uses of `faces`, faces of one surface, that bound them as one, not the edges between two
/// of them; and whether the use's face has its normal the way the first of them has. With them the
/// foot of the line on the first, as unsure as the least sure of them all.
fn as_one<'a>(
    body: &'a Brep,
    faces: &[FaceId],
    ends: [Point3; 2],
    along: Vec3,
) -> Option<(FootLine, Vec<(scx_brep::Use<'a>, bool)>)> {
    let mut one: Option<FootLine> = None;
    let mut uses = Vec::new();
    for &id in faces {
        let face = body.face(id)?;
        let foot = FootLine::of(body, face, ends, along)?;
        let same = one.as_ref().is_none_or(|first| first.n.dot(foot.n) > 0.0);
        let slack = foot.slack;
        let first = one.get_or_insert(foot);
        first.slack = first.slack.max(slack);
        for used in face.loops().flat_map(scx_brep::Loop::uses) {
            let within = match *used.edge().fins().map(|f| f.face).collect::<Vec<_>>() {
                [a, b] => a != b && faces.contains(&a) && faces.contains(&b),
                _ => false,
            };
            if !within {
                uses.push((used, same));
            }
        }
    }
    Some((one?, uses))
}

/// A stretch of a curved edge in a strip.
struct Stretch {
    /// The run of the line it is beside.
    run: [f64; 2],
    /// Its ends, from the strip's one side towards the other, and the vertices it ends at.
    ends: [(Point3, Option<VertexId>); 2],
    /// Whether it is proved to go that way all along.
    on: bool,
}

/// `stretches` with those that go on across the strip through a vertex as one.
fn through(mut stretches: Vec<Stretch>) -> Vec<Stretch> {
    let next = |all: &[Stretch]| {
        all.iter().enumerate().find_map(|(i, x)| {
            let at = x.ends[1].1.filter(|_| x.on)?;
            let j = (all.iter()).position(|y| y.on && y.ends[0].1 == Some(at))?;
            (i != j).then_some((i, j))
        })
    };
    while let Some((i, j)) = next(&stretches) {
        let Some(x) = stretches.get(i) else { break };
        let (from, run) = (x.ends[0], x.run);
        if let Some(y) = stretches.get_mut(j) {
            y.ends[0] = from;
            y.run = [y.run[0].min(run[0]), y.run[1].max(run[1])];
        }
        stretches.swap_remove(i);
    }
    stretches
}

/// The parts of `run`, a run of the line `o + t d` beside `faces`, the pair's own face and those over
/// its seams read as one ([`as_one`]), where one rim of theirs crosses the strip `by` to either side of the line's foot from side to side, and no other edge
/// comes into the strip ([`Pieces::rims`]). A rim is one straight edge, or straight edges end to end
/// that are one line within the resolution, or one curve, or curves end to end, proved to go on across
/// the strip without turning back in it; an edge the face lies to both sides of is there twice, and is none. `None` where the
/// foot or an edge is not enclosed.
///
/// perf: as [`on_trim`], and the straight edges that come into the strip against each other.
fn rims(
    body: &Brep,
    faces: &[FaceId],
    line: (Point3, Vec3),
    [from, to]: [f64; 2],
    by: f64,
) -> Option<Vec<[f64; 2]>> {
    let ends = [from, to].map(|t| line.0 + line.1 * t);
    let (foot, uses) = as_one(body, faces, ends, line.1)?;
    let zone = body.resolution().zone().mm();
    // The run of each rim in the strip, and whether it crosses it.
    let mut met: Vec<([f64; 2], bool)> = Vec::new();
    let mut chains: Vec<Vec<Point3>> = Vec::new();
    let mut curved: Vec<Stretch> = Vec::new();
    for (used, _) in uses {
        let edge = used.edge();
        match edge.shape() {
            EdgeShape::Curve { curve, interval } if !matches!(curve, Curve::Line(_)) => {
                // Each stretch of the edge in the strip apart: a round rim crosses it twice.
                for (run, [a, b]) in foot.stretches(curve, *interval, (zone, by))? {
                    let speed = foot.speed_across(curve, [a, b]);
                    let start = (a <= interval.min()).then(|| edge.start().id());
                    let end = (b >= interval.max()).then(|| edge.end().id());
                    let mut ends = [(curve.point(a), start), (curve.point(b), end)];
                    if speed.hi < 0.0 {
                        ends.reverse();
                    }
                    let on = speed.lo > 0.0 || speed.hi < 0.0;
                    curved.push(Stretch { run, ends, on });
                }
            }
            _ => {
                let ends = [edge.start().point(), edge.end().point()];
                if foot.met_straight(ends, (zone, by))[0].is_some() {
                    chains.push(ends.to_vec());
                }
            }
        }
    }
    for one in through(curved) {
        let rim = one.on && foot.astride(one.ends.map(|(p, _)| p), by);
        met.push((one.run, rim));
    }
    for ends in in_lines(chains, zone) {
        let [run, _] = foot.met_straight(ends, (zone, by));
        met.extend(run.map(|run| (run, foot.astride(ends, by + zone))));
    }
    let alone = |&(i, &([lo, hi], rim)): &(usize, &([f64; 2], bool))| {
        rim && met
            .iter()
            .enumerate()
            .all(|(j, &([a, b], _))| i == j || b < lo || hi < a)
    };
    let back = |s: f64| from + (to - from) * (s / foot.len);
    let rims = met.iter().enumerate().filter(alone);
    Some(rims.map(|(_, (run, _))| run.map(back)).collect())
}

/// Whether `faces`, read as one as in [`rims`], only end in the strip `by` to either side of the foot of the line `o + t d`,
/// going from `run`'s first end to its last ([`Pieces::only_ends`]): each edge that comes into the
/// strip there has the face on its near side all along, so no way along the line comes into the face
/// over it. Straight edges the other way, or along the line, may move to the side by no more than the
/// resolution in the strip, all of them together: over that width alone a way comes in. `None` where the foot or an edge is not enclosed.
fn only_ends(
    body: &Brep,
    faces: &[FaceId],
    line: (Point3, Vec3),
    [from, to]: [f64; 2],
    by: f64,
) -> Option<bool> {
    let away = if to < from { -line.1 } else { line.1 };
    let ends = [from, to].map(|t| line.0 + line.1 * t);
    let (foot, uses) = as_one(body, faces, ends, away)?;
    let zone = body.resolution().zone().mm();
    let across = foot.d.cross(foot.n);
    let mut entered = 0.0;
    for (used, same) in uses {
        let edge = used.edge();
        // The face lies to the left of its use, along `n x T`: on the near side of an edge that runs
        // by the use's sense against `d x n`, `(n x T) . d` being `T . (d x n)`.
        let sense = used.sense().sign() * if same { 1.0 } else { -1.0 };
        match edge.shape() {
            EdgeShape::Curve { curve, interval } if !matches!(curve, Curve::Line(_)) => {
                for (_, [a, b]) in foot.stretches(curve, *interval, (zone, by))? {
                    let speed = foot.speed_across(curve, [a, b]);
                    let left = speed.hi * sense < 0.0 && speed.lo * sense < 0.0;
                    if !left {
                        return Some(false);
                    }
                }
            }
            _ => {
                let ends = [edge.start().point(), edge.end().point()];
                if foot.met_straight(ends, (zone, by))[0].is_none() {
                    continue;
                }
                let chord = ends[1] - ends[0];
                let Some(e) = chord.normalized() else {
                    return Some(false);
                };
                // What it moves to the side in the strip, over no more of the line than is asked.
                let (side, long) = (e.dot(across), e.dot(foot.d).abs());
                let most = foot.len + 2.0 * (by + zone + foot.slack);
                if side * sense >= 0.0 {
                    entered += side.abs() * chord.length().min(most / long);
                }
            }
        }
    }
    Some(entered <= zone)
}

/// The ends of straight edges, those of edges end to end in one line ([`one_line`]) as one.
fn in_lines(mut chains: Vec<Vec<Point3>>, zone: f64) -> Vec<[Point3; 2]> {
    while let Some((i, j, chain)) = one_line(&chains, zone) {
        // `i` is before `j`, so it stays where it is.
        chains.swap_remove(j);
        if let Some(first) = chains.get_mut(i) {
            *first = chain;
        }
    }
    let ends = chains
        .iter()
        .filter_map(|c| Some([*c.first()?, *c.last()?]));
    ends.collect()
}

/// Two of `chains`, each the vertices along it, that meet end to end and are one line within
/// `zone`, every vertex between their ends beside the chord and in order along it; and the two as
/// one.
fn one_line(chains: &[Vec<Point3>], zone: f64) -> Option<(usize, usize, Vec<Point3>)> {
    let turned = |c: &[Point3], back: bool| -> Vec<Point3> {
        if back {
            c.iter().rev().copied().collect()
        } else {
            c.to_vec()
        }
    };
    let straight = |c: &[Point3]| {
        let (Some(&a), Some(&b)) = (c.first(), c.last()) else {
            return false;
        };
        let Some(e) = (b - a).normalized() else {
            return false;
        };
        let along: Vec<f64> = c.iter().map(|&p| (p - a).dot(*e)).collect();
        along.is_sorted_by(|x, y| x < y)
            && c.iter()
                .zip(&along)
                .all(|(&p, &t)| p.distance(a + *e * t) <= zone)
    };
    for (i, first) in chains.iter().enumerate() {
        for (j, second) in chains.iter().enumerate().skip(i + 1) {
            for (x, y) in [(false, false), (false, true), (true, false), (true, true)] {
                let mut one = turned(first, x);
                let other = turned(second, y);
                if one.last() != other.first() {
                    continue;
                }
                one.extend(other.into_iter().skip(1));
                if straight(&one) {
                    return Some((i, j, one));
                }
            }
        }
    }
    None
}

/// The parts of `run`, a run of the line `o + t d` inside the uv box of the face `id`, that the
/// face's own trim holds, read along the line's foot on the face's surface ([`FootLine`]): the line
/// may stand off the surface by the tolerance, and beside a curved edge without coming near it in
/// space. A face that fills its box holds all of it. On any other, a part beside a straight edge is
/// on that edge; a part whose foot a curved edge may cross ([`FootLine::met`]) is not told and is
/// left out; the parts between meet no edge, so each lies whole on one side of the trim, read at its
/// middle.
///
/// perf: only for a line that stands for a crossing: the face's edges, a curved one halved towards
/// where the line crosses it, and a foot per part.
fn on_trim(body: &Brep, id: FaceId, line: (Point3, Vec3), [from, to]: [f64; 2]) -> Vec<[f64; 2]> {
    let Some(face) = body.face(id) else {
        return Vec::new();
    };
    if face
        .uv_box()
        .is_some_and(|uv| scx_bodyq::rectangular_trim(body, id, uv))
    {
        return vec![[from, to]];
    }
    Read::of(body, &[id], line, [from, to], 0.0)
        .map_or_else(Vec::new, |read| read.parts(UvSide::Inside))
}

/// A run of a line read against the edges of a face, or of faces of one surface as one ([`as_one`]),
/// along its foot ([`FootLine`]).
struct Read<'a> {
    body: &'a Brep,
    faces: &'a [FaceId],
    foot: FootLine,
    run: [f64; 2],
    /// The parts an edge may meet.
    told: Vec<[f64; 2]>,
    /// Of those, the parts that run along an edge, on it within the resolution.
    on: Vec<[f64; 2]>,
}

impl<'a> Read<'a> {
    /// The strip `by` wide to either side of the line, against each edge; `None` where the foot or
    /// an edge is not enclosed.
    fn of(
        body: &'a Brep,
        faces: &'a [FaceId],
        line: (Point3, Vec3),
        run: [f64; 2],
        by: f64,
    ) -> Option<Self> {
        let ends = run.map(|t| line.0 + line.1 * t);
        let (foot, uses) = as_one(body, faces, ends, line.1)?;
        let zone = body.resolution().zone().mm();
        let (mut told, mut on) = (Vec::new(), Vec::new());
        for (used, _) in uses {
            let edge = used.edge();
            match edge.shape() {
                EdgeShape::Curve { curve, interval } if !matches!(curve, Curve::Line(_)) => {
                    let [met, along] = foot.met(curve, *interval, (zone, by))?;
                    told.extend(met);
                    on.extend(along);
                }
                _ => {
                    let ends = [edge.start().point(), edge.end().point()];
                    let [met, along] = foot.met_straight(ends, (zone, by));
                    told.extend(met);
                    on.extend(along);
                }
            }
        }
        told.sort_by(|a, b| a[0].total_cmp(&b[0]));
        Some(Self {
            body,
            faces,
            foot,
            run,
            told,
            on,
        })
    }

    /// The parts of the run on an edge, and those between the edges on the `side` asked for (of faces
    /// as one the outside alone).
    fn parts(self, side: UvSide) -> Vec<[f64; 2]> {
        let FootLine { o, d, len, .. } = self.foot;
        let mut out = self.on;
        let mut at = 0.0;
        for [lo, hi] in self.told.iter().copied().chain([[len, len]]) {
            // A run that is a point is held where its foot is, but is clear of the face only where
            // no edge may meet the strip about it.
            if at < lo || (len == 0.0 && (side == UvSide::Inside || self.told.is_empty())) {
                let p = o + d * (0.5 * (at + lo));
                let beside = |&id: &FaceId| {
                    let mut budget = Budget::unlimited();
                    let foot = scx_bodyq::face_uv(self.body, id, p, &mut budget, &Stop::new());
                    foot.is_ok_and(|f| f.side == Some(side))
                };
                // Outside faces as one is outside each of them.
                if self.faces.iter().all(beside) {
                    out.push([at, lo]);
                }
            }
            at = at.max(hi);
        }
        // Back to the line's own parameter, its ends kept as given.
        let [from, to] = self.run;
        let back = |s: f64| match s {
            s if s <= 0.0 => from,
            s if s >= len => to,
            s => from + (to - from) * (s / len),
        };
        out.into_iter().map(|run| run.map(back)).collect()
    }
}

/// The foot on a face's surface of a stretch of a line beside it: the segment from `o` along the
/// unit `d`, `len` long, between the feet of the stretch's ends.
struct FootLine {
    o: Point3,
    d: Vec3,
    len: f64,
    /// The surface's unit normal along it: an edge stands off the surface along that alone.
    n: Vec3,
    /// How far the foot of any place of the stretch may lie from the same place of the segment, and
    /// an edge's foot from the edge's place along `n`, a recorded gap of the face's rim in it.
    slack: f64,
}

impl FootLine {
    /// The foot of the line from `ends[0]` to `ends[1]` along the unit `along`; `None` where it is
    /// not enclosed.
    ///
    /// On a plane the feet of a line are a line. On a cylinder or a cone they are held to the ruling
    /// under the end farther from the axis: the other end's foot is some `w` off that ruling, the
    /// chord between the two within `w` of it and so of the wall, and a place's foot within `2 w` of
    /// its place on the chord. Not where an end stands farther off the wall than its foot does off
    /// the axis: beside an apex that end's foot may lie to any side, so its gap is added. (Read from
    /// the ruling and not the ends' normals, of which an apex has none.) A net is asked only of its
    /// own rulings ([`Pieces::held`]).
    fn of(body: &Brep, face: Face<'_>, ends: [Point3; 2], along: Vec3) -> Option<Self> {
        let surface = face.surface();
        let zone = body.resolution().zone().mm();
        let foot = |p: Point3| {
            scx_bodyq::face_uv(body, face.id(), p, &mut Budget::unlimited(), &Stop::new()).ok()
        };
        let normal = |f: &scx_bodyq::FaceUv| surface.normal(f.uv, [Approach::Above; 2]).map(|n| *n);
        let [Some(p), Some(q)] = ends.map(foot) else {
            return None;
        };
        // From the ruling of a wall about `frame` that runs the way `to` gives from a foot.
        let ruled = |frame: &scx_num::frame::Frame, to: &dyn Fn(Point3) -> Vec3| {
            let rho = |p: Point3| {
                let r = p - frame.origin();
                fmath::hypot(r.dot(*frame.x()), r.dot(*frame.y()))
            };
            let (wide, other) = if rho(p.point) < rho(q.point) {
                (&q, &p)
            } else {
                (&p, &q)
            };
            let e = to(wide.point).normalized()?;
            let w = other.point - wide.point;
            let w = (w - *e * w.dot(*e)).length();
            if w > MOST_TURN * rho(wide.point) {
                return None;
            }
            let stray = |f: &scx_bodyq::FaceUv| {
                let gap = f.gap.mm();
                if rho(f.point) > gap { 0.0 } else { gap }
            };
            Some((normal(wide)?, 2.0 * w + stray(wide) + stray(other)))
        };
        let (n, slack) = match surface {
            Surface::Plane(_) => (normal(&p)?, 0.0),
            Surface::Cylinder(c) => ruled(c.frame(), &|_| *c.frame().z())?,
            Surface::Cone(c) => ruled(c.frame(), &|p| c.pole().point - p)?,
            Surface::Nurbs(_) => {
                let (np, nq) = (normal(&p)?, normal(&q)?);
                let turn = (nq - np).length();
                if turn > MOST_TURN {
                    return None;
                }
                (np, (p.gap.mm().max(q.gap.mm()) + zone) * turn)
            }
            _ => return None,
        };
        // A run shorter than the resolution has no direction of its own.
        let chord = q.point - p.point;
        let own = chord.normalized().filter(|_| chord.length() > zone);
        Some(Self {
            o: p.point,
            d: own.map_or(along, |d| *d),
            len: chord.length(),
            n,
            slack: slack + face.rim_accuracy().map_or(0.0, |a| a.length().mm()),
        })
    }

    /// The parts of the segment that `curve` over `over` may come within `by` of, its foot read, and
    /// those of them it runs along within the resolution; `None` where the curve is not enclosed.
    fn met(
        &self,
        curve: &Curve,
        over: Extent1d,
        (zone, by): (f64, f64),
    ) -> Option<[Vec<[f64; 2]>; 2]> {
        let (mut out, mut on) = (Vec::new(), Vec::new());
        for (run, [a, b], far) in self.halved(curve, over, (zone, by))? {
            out.push(run);
            // The curve passes over every place between its ends' feet.
            if far + self.slack <= zone {
                let [x, y] = [a, b].map(|t| (curve.point(t) - self.o).dot(self.d));
                on.extend(within([x.min(y), x.max(y)], self.len));
            }
        }
        Some([out, on])
    }

    /// The stretches of `curve` over `over` that may come within `by` of the segment, each the run
    /// of the segment it is beside and its interval of the curve's parameter.
    fn stretches(
        &self,
        curve: &Curve,
        over: Extent1d,
        to: (f64, f64),
    ) -> Option<Vec<([f64; 2], [f64; 2])>> {
        let mut pieces = self.halved(curve, over, to)?;
        pieces.sort_by(|(_, x, _), (_, y, _)| x[0].total_cmp(&y[0]));
        let mut out: Vec<([f64; 2], [f64; 2])> = Vec::new();
        for (run, [a, b], _) in pieces {
            match out.last_mut() {
                // The halves of one piece end on the same number.
                Some((all, last)) if last[1].to_bits() == a.to_bits() => {
                    *all = [all[0].min(run[0]), all[1].max(run[1])];
                    last[1] = b;
                }
                _ => out.push((run, [a, b])),
            }
        }
        Some(out)
    }

    /// The pieces of `curve` over `over` that may come within `by` of the segment, each with the run
    /// it may come there over, its interval, and the farthest a place of it lies to the side. The
    /// curve is halved until a piece is narrow beside the line, so that a round rim leaves out where
    /// the line crosses it and not all it runs round.
    #[expect(clippy::type_complexity, reason = "the pieces' three readings")]
    fn halved(
        &self,
        curve: &Curve,
        over: Extent1d,
        (zone, by): (f64, f64),
    ) -> Option<Vec<([f64; 2], [f64; 2], f64)>> {
        let mut out = Vec::new();
        let mut halvings = MOST_HALVINGS;
        let mut next = vec![[over.min(), over.max()]];
        while let Some([a, b]) = next.pop() {
            let piece = Piece::of(curve, Extent1d::new(a, b)?)?;
            let Some((run, half, far)) = self.near(&piece, (zone, by)) else {
                continue;
            };
            let m = 0.5 * (a + b);
            if half > NARROW * zone.max(by) && halvings > 0 && a < m && m < b {
                halvings -= 1;
                next.extend([[a, m], [m, b]]);
                continue;
            }
            out.push((run, [a, b], far));
        }
        Some(out)
    }

    /// Whether two points lie to the two sides of the strip `by` to either side of the segment.
    fn astride(&self, ends: [Point3; 2], by: f64) -> bool {
        let across = self.d.cross(self.n);
        let [x, y] = ends.map(|p| (p - self.o).dot(across));
        x.min(y) < -(by + self.slack) && x.max(y) > by + self.slack
    }

    /// The speed of `curve` across the segment on the surface, along `d x n`, over `[a, b]`.
    fn speed_across(&self, curve: &Curve, [a, b]: [f64; 2]) -> Ivl {
        let e = self.d.cross(self.n);
        let e = Vec3::new(Ivl::from(e.x), Ivl::from(e.y), Ivl::from(e.z));
        curve.enclose_jet_over(a, b).d[0].dot(e)
    }

    /// [`Self::met`] for the straight edge between `ends`: it may come near wherever the foot may
    /// be, and the segment is on it only where it is whichever way the foot is off.
    fn met_straight(&self, ends: [Point3; 2], (zone, by): (f64, f64)) -> [Option<[f64; 2]>; 2] {
        let beside = |reach: f64| {
            let run = beside_segment((self.o, self.d), ends, reach)?;
            within(run, self.len)
        };
        let sure = zone - self.slack;
        [
            beside(zone + self.slack + by),
            (sure >= 0.0).then(|| beside(sure)).flatten(),
        ]
    }

    /// Where along the segment a place of `piece` may lie within `by` of it, half its width across
    /// the line on the surface, and the farthest a place of it lies to that side; `None` where the
    /// box stays clear. Read in the line's own directions: `zone`, by which an edge stands off the
    /// surface, counts along the normal alone and takes nothing off the line's ends.
    fn near(&self, piece: &Piece, (zone, by): (f64, f64)) -> Option<([f64; 2], f64, f64)> {
        let along = |e: Vec3| piece.along(self.o, e);
        let (across, wide) = along(self.d.cross(self.n));
        let (off, deep) = along(self.n);
        let reach = self.slack + by;
        if across.abs() > wide + reach || off.abs() > deep + zone + reach {
            return None;
        }
        let (at, long) = along(self.d);
        let long = long + self.slack;
        within([at - long, at + long], self.len).map(|run| (run, wide, across.abs() + wide))
    }
}

/// Where a piece of a curve lies.
struct Piece {
    /// The middle of its box and half the box's sides.
    boxed: (Point3, Vec3),
    /// For an arc, the middle of its chord, half the chord, and how far it may leave that.
    arc: Option<(Point3, Vec3, f64)>,
}

impl Piece {
    /// An arc is held to its chord as well: a box of one that runs askew is as wide as it is long, and
    /// a rim steep to a line would take far more pieces than its crossing.
    fn of(curve: &Curve, over: Extent1d) -> Option<Self> {
        let (a, b) = (over.min(), over.max());
        let arc = match curve {
            Curve::Circle(c) if b - a <= 1.0 => {
                let [p, q] = [a, b].map(|t| curve.point(t));
                let (o, r) = (c.frame().origin(), c.radius().mm());
                let size = o.x.abs() + o.y.abs() + o.z.abs() + r;
                // `r (1 - cos x)` is at most `r x^2 / 2`, `x` half the angle.
                let bulge = 0.125 * r * (b - a) * (b - a) + scx_num::certified::gamma(32) * size;
                let half = (q - p) * 0.5;
                Some((p + half, half, bulge))
            }
            _ => None,
        };
        let b = crate::trim_dropped::curve_box(curve, over, 0.0)?;
        let side = (b.max() - b.min()) * 0.5;
        Some(Self {
            boxed: (b.min() + side, side),
            arc,
        })
    }

    /// The middle and half the length of what it spans along the unit `e` from `o`.
    fn along(&self, o: Point3, e: Vec3) -> (f64, f64) {
        let (m, s) = self.boxed;
        let (at, half) = (
            (m - o).dot(e),
            e.x.abs() * s.x + e.y.abs() * s.y + e.z.abs() * s.z,
        );
        let Some((m, chord, bulge)) = self.arc else {
            return (at, half);
        };
        let (mid, wide) = ((m - o).dot(e), chord.dot(e).abs() + bulge);
        // It lies in both spans.
        if at - half >= mid - wide && at + half <= mid + wide {
            return (at, half);
        }
        let (lo, hi) = ((at - half).max(mid - wide), (at + half).min(mid + wide));
        (0.5 * (lo + hi), (0.5 * (hi - lo)).max(0.0))
    }
}

/// The most a line may leave the ruling beside it for, as a part of the wall's radius, or the turn
/// of a net's normal along it: a line within the tolerance of a ruling all along is far straighter.
const MOST_TURN: f64 = 0.01;

/// A piece of a curved edge is not halved once its half width across the line is this part of the
/// resolution, or of the strip's half width where that is more: a strip's crossing is then some
/// ten pieces, however wide it is.
const NARROW: f64 = 0.125;

/// The most halvings of one edge ([`FootLine::met`]): a crossing takes some thirty, and an edge that
/// runs along the line for a way is left in the pieces it has, each not told.
const MOST_HALVINGS: usize = 512;

/// The part of a run in `[0, len]`.
fn within([lo, hi]: [f64; 2], len: f64) -> Option<[f64; 2]> {
    let run = [lo.max(0.0), hi.min(len)];
    (run[0] <= run[1]).then_some(run)
}

/// Where the line `o + t d`, `d` a unit, is within `reach` of the segment between `ends`: one run,
/// the segment being convex.
fn beside_segment((o, d): (Point3, Vec3), [a, b]: [Point3; 2], reach: f64) -> Option<[f64; 2]> {
    let mut span: Option<[f64; 2]> = None;
    let mut take = |[lo, hi]: [f64; 2]| {
        if lo <= hi {
            span = Some(span.map_or([lo, hi], |[x, y]| [x.min(lo), y.max(hi)]));
        }
    };
    // Beside its ends.
    for end in [a, b] {
        let t = (end - o).dot(d);
        let off = end.distance(o + d * t);
        if off <= reach {
            let half = ((reach - off) * (reach + off)).sqrt();
            take([t - half, t + half]);
        }
    }
    // Beside its inside: `|w0 + t w| <= reach` across it, the foot between the ends.
    let len = a.distance(b);
    if let Some(e) = (b - a).normalized() {
        let (r, along) = (o - a, d.dot(*e));
        let (w0, w) = (r - *e * r.dot(*e), d - *e * along);
        let mut run = if w.dot(w) == 0.0 {
            (w0.length() <= reach).then_some([f64::NEG_INFINITY, f64::INFINITY])
        } else {
            let t = -w0.dot(w) / w.dot(w);
            let off = (w0 + w * t).length();
            (off <= reach).then(|| {
                let half = ((reach - off) * (reach + off)).sqrt() / w.length();
                [t - half, t + half]
            })
        };
        if along == 0.0 {
            run = run.filter(|_| (0.0..=len).contains(&r.dot(*e)));
        } else {
            let feet = [0.0, len].map(|h| (h - r.dot(*e)) / along);
            run = run.map(|[lo, hi]| [lo.max(feet[0].min(feet[1])), hi.min(feet[0].max(feet[1]))]);
        }
        run.into_iter().for_each(&mut take);
    }
    span
}

/// The faces each of a pair's surfaces goes on into over its seams.
#[derive(Debug, Default)]
pub(crate) struct OverSeams<'a>(Option<[Held<'a>; 2]>);

impl<'a> OverSeams<'a> {
    /// `a`'s and `b`'s, found from face to face among those whose boxes come within `reach` of the
    /// other of the pair. None for a pair whose closed form does not ask: only a plane against a
    /// cylinder, a cone or a net, and a cylinder against a net, may read a crossing as a line.
    pub(crate) fn of(
        memo: &SeamMemo,
        ops: Operands<'a>,
        [a, b]: [Face<'a>; 2],
        reach: f64,
    ) -> Self {
        let asks = |x: &Surface, y: &Surface| {
            matches!(
                (x, y),
                (
                    Surface::Plane(_),
                    Surface::Cylinder(_) | Surface::Cone(_) | Surface::Nurbs(_)
                ) | (Surface::Cylinder(_), Surface::Nurbs(_))
            )
        };
        let (sa, sb) = (a.surface(), b.surface());
        if !asks(sa, sb) && !asks(sb, sa) {
            return Self::default();
        }
        Self(Some([
            beside(memo, ops.a, (Side::A, a), b, reach),
            beside(memo, ops.b, (Side::B, b), a, reach),
        ]))
    }

    /// The faces `side`'s goes on into, each with its extent.
    pub(crate) fn mates(&self, side: Side) -> impl Iterator<Item = (FaceId, Extent2d)> + '_ {
        let held = self.0.as_ref().map(|[a, b]| match side {
            Side::A => a,
            Side::B => b,
        });
        held.into_iter()
            .flat_map(|h| h.mates.iter().map(|&(id, _, uv)| (id, uv)))
    }

    /// As the closed form takes them.
    pub(crate) fn beyond(&self) -> Beyond<'_> {
        self.0
            .as_ref()
            .map_or_else(Beyond::default, |[a, b]| Beyond([a, b]))
    }
}

fn beside<'a>(
    memo: &SeamMemo,
    body: &'a Brep,
    (side, face): (Side, Face<'a>),
    other: Face<'_>,
    reach: f64,
) -> Held<'a> {
    let mut held = Held {
        body,
        own: face.id(),
        mates: Vec::new(),
    };
    let first = memo.mates(body, side, face);
    if first.is_empty() {
        return held;
    }
    let Some(near) = other.bounding_box().and_then(|x| x.expanded(reach)) else {
        return held;
    };
    let mut seen = vec![face.id()];
    let mut next = first.to_vec();
    while let Some(id) = next.pop() {
        if seen.contains(&id) {
            continue;
        }
        seen.push(id);
        let Some(mate) = body.face(id) else {
            continue;
        };
        if mate.bounding_box().is_none_or(|x| apart(&x, &near)) {
            continue;
        }
        // One surface with the pair's own face too: over many seams, each to within the
        // resolution, a surface can turn away.
        if !first.contains(&id) && !one_surface(body, (face, || face.bounding_box()), mate) {
            continue;
        }
        if let Some(uv) = mate.uv_box() {
            held.mates.push((id, mate.surface(), uv));
        }
        next.extend(memo.mates(body, side, mate).iter());
    }
    held
}

/// Whether two faces lie on one surface over both, to within the resolution; `own` is `face`'s box.
fn one_surface(
    body: &Brep,
    (face, own): (Face<'_>, impl Fn() -> Option<Extent3d>),
    other: Face<'_>,
) -> bool {
    // perf: the kinds first, before the boxes: a plate's edges mostly border walls.
    if discriminant(face.surface()) != discriminant(other.surface()) {
        return false;
    }
    let over = own().zip(other.bounding_box()).map(|(a, b)| a.union(b));
    over.is_some_and(|over| same_surface(face.surface(), other.surface(), &over, body.resolution()))
}

fn apart(a: &Extent3d, b: &Extent3d) -> bool {
    let clear = |lo: f64, hi: f64| lo > hi;
    let (al, ah, bl, bh) = (a.min(), a.max(), b.min(), b.max());
    clear(al.x, bh.x)
        || clear(bl.x, ah.x)
        || clear(al.y, bh.y)
        || clear(bl.y, ah.y)
        || clear(al.z, bh.z)
        || clear(bl.z, ah.z)
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{block, cylinder};

    use super::*;
    use crate::{BooleanOp, boolean};

    /// The threads on which a face's own box was read to find its mates, once for each reading.
    static OWN: Mutex<Vec<std::thread::ThreadId>> = Mutex::new(vec![]);

    /// Notes one reading.
    pub(super) fn read_own() {
        OWN.lock().unwrap().push(std::thread::current().id());
    }

    /// A wall's box reads its whole rim, and is read once to find the wall's mates, however many
    /// holes of its own kind of surface it has (#2478).
    #[test]
    fn a_walls_box_is_read_once_for_all_its_holes() {
        let me = std::thread::current().id();
        let readings = || OWN.lock().unwrap().iter().filter(|t| **t == me).count();
        let (doc, mm) = (Document::default(), Length::from_mm);
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
        let mut post = cylinder(&up, mm(20.0), mm(40.0), &doc).unwrap().body;
        for holes in 1..=6_u32 {
            let turn = f64::from(holes);
            let out = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
            let foot = Point3::new(0.0, 0.0, 20.0) + out * 15.0;
            let tool = Frame::new(foot, out, Vec3::Z).unwrap();
            let tool = cylinder(&tool, mm(1.0), mm(10.0), &doc).unwrap().body;
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            post = boolean(&post, &tool, BooleanOp::Subtract, cx).unwrap().body;
            let wall = post
                .faces()
                .find(|f| f.loops().len() > holes as usize)
                .unwrap();
            let before = readings();
            assert!(mates(&post, wall).is_empty());
            assert_eq!(readings() - before, 1, "{holes}");
        }
    }

    /// The runs in order, joined over gaps within the resolution, as they are read (`Clip::loses`).
    fn joined(mut runs: Vec<[f64; 2]>) -> Vec<[f64; 2]> {
        runs.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut out: Vec<[f64; 2]> = Vec::new();
        for [lo, hi] in runs {
            match out.last_mut() {
                Some(last) if lo <= last[1] + 1e-5 => last[1] = last[1].max(hi),
                _ => out.push([lo, hi]),
            }
        }
        out
    }

    /// A side `x = 1`, `y` from -7 to 0.001 and `z` from -6 to 14, with a notch open to its high
    /// `y` over `z` 3 to 5 and a round hole about `y = -3`, `z = 8`: a line is held where the side
    /// is, not where its uv box is.
    #[test]
    fn a_line_is_held_by_the_trim_and_not_by_its_box() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let at = |o: Point3| Frame::new(o, Vec3::Z, Vec3::X).unwrap();
        let made = |o: Point3, size: [f64; 3]| block(&at(o), size.map(mm), &doc).unwrap().body;
        let body = made(Point3::new(1.0, -7.0, -6.0), [9.0, 7.001, 20.0]);
        let notch = made(Point3::new(0.0, -1.0, 3.0), [3.0, 3.0, 2.0]);
        let along = Frame::new(Point3::new(0.0, -3.0, 8.0), Vec3::X, Vec3::Y).unwrap();
        let hole = cylinder(&along, mm(0.5), mm(3.0), &doc).unwrap().body;
        let body = boolean(&body, &notch, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let body = boolean(&body, &hole, BooleanOp::Subtract, cx).unwrap().body;
        let side = body
            .faces()
            .find(|f| {
                let b = f.surface_box().unwrap();
                b.min().x > 0.999 && b.max().x < 1.001
            })
            .unwrap()
            .id();
        let held = |y: f64| {
            let line = (Point3::new(1.0, y, 0.0), Vec3::Z);
            joined(on_trim(&body, side, line, [-6.0, 14.0]))
        };
        let near = |got: Vec<[f64; 2]>, want: &[[f64; 2]], what: &str| {
            assert_eq!(got.len(), want.len(), "{what}: {got:?}");
            for (g, w) in got.iter().flatten().zip(want.iter().flatten()) {
                assert!((g - w).abs() < 3e-5, "{what}: {got:?} not {want:?}");
            }
        };
        near(held(0.0), &[[-6.0, 3.0], [5.0, 14.0]], "through the notch");
        near(held(0.001), &[[-6.0, 3.0], [5.0, 14.0]], "along the side");
        near(held(-1.0), &[[-6.0, 14.0]], "along the notch's floor");
        near(held(-2.0), &[[-6.0, 14.0]], "clear of both");
        near(held(-3.0), &[[-6.0, 7.5], [8.5, 14.0]], "through the hole");
        near(held(0.1), &[], "off the side");
        // A cylinder's wall along a ruling off its seam: the whole of it, to its curved rims.
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let rod = cylinder(&up, mm(1.0), mm(8.0), &doc).unwrap().body;
        let wall = rod
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let line = (Point3::new(1.0, 0.0, 0.0), Vec3::Z);
        let runs = joined(on_trim(&rod, wall, line, [0.0, 8.0]));
        assert_eq!(runs.len(), 1, "{runs:?}");
        near(runs, &[[0.0, 8.0]], "along a wall");
    }

    /// A disc, its rim one circle that runs round all of it: held along a chord to the rim, however
    /// it is turned.
    #[test]
    fn a_line_across_a_disc_is_held_to_its_rim() {
        let mm = Length::from_mm;
        let doc = Document::default();
        for (axis, x) in [
            (Vec3::Z, Vec3::X),
            (Vec3::new(2.0, 3.0, 6.0), Vec3::new(3.0, -2.0, 0.0)),
        ] {
            let f = Frame::new(Point3::new(4.0, 5.0, 6.0), axis, x).unwrap();
            let rod = cylinder(&f, mm(3.0), mm(5.0), &doc).unwrap().body;
            let end = rod
                .faces()
                .find(|g| {
                    let b = g.surface_box().unwrap();
                    let middle = b.min() + (b.max() - b.min()) * 0.5;
                    matches!(g.surface(), Surface::Plane(_)) && middle.distance(f.origin()) < 0.1
                })
                .unwrap()
                .id();
            for (y, off) in [(0.0, 0.0), (0.0, 9e-6), (1.8, 0.0), (2.9, -9e-6)] {
                let half = (9.0_f64 - y * y).sqrt();
                let line = (f.origin() + *f.y() * y + *f.z() * off, *f.x());
                let runs = joined(on_trim(&rod, end, line, [-3.0, 3.0]));
                assert_eq!(runs.len(), 1, "{y} {off}: {runs:?}");
                // Past the rim, but for the strip's own width there, the disc holds nothing.
                let by = 1e-3;
                let faces = [end];
                let read = Read::of(&rod, &faces, line, [-3.0, 3.0], by);
                let mut past = read.unwrap();
                past.on.clear();
                let past = joined(past.parts(UvSide::Outside));
                let out = (9.0_f64 - (y - by) * (y - by)).max(0.0).sqrt();
                let want = if 3.0 - out > 1e-4 { 2 } else { 0 };
                assert_eq!(past.len(), want, "{y} {off}: {past:?}");
                for run in past {
                    let near = run.map(f64::abs).into_iter().fold(3.0, f64::min);
                    assert!((near - out).abs() < 1e-3, "{y} {off}: {near} not {out}");
                }
                // It goes on across the strip at both ends, through its own end too where that lies in
                // the strip (on the first line), but not where the strip holds its top.
                let crossed = |line| rims(&rod, &[end], line, [-3.0, 3.0], by).unwrap();
                assert_eq!(crossed(line).len(), 2, "{y} {off}");
                let top = (f.origin() + *f.y() * 2.9995, *f.x());
                assert!(crossed(top).is_empty());
                let [lo, hi] = runs[0];
                assert!(
                    (lo + half).abs() < 1e-5 && (hi - half).abs() < 1e-5,
                    "{y} {off}: {runs:?} not {half}"
                );
            }
        }
    }

    /// A side `x = 1 - 5e-6` beside the unit cylinder about Z, `y` from -7 to 8 and `z` from -25 to
    /// 25, with a round hole of radius 0.0005 about `y = 0`, `z = 12`, parted at `y = seam`.
    fn side_with_a_hole(seam: Option<f64>, doc: Document) -> Brep {
        holed(5e-4, seam, doc)
    }

    /// The same with a hole of radius `r`.
    fn holed(r: f64, seam: Option<f64>, doc: Document) -> Brep {
        let mm = Length::from_mm;
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let at = Frame::new(Point3::new(1.0 - 5e-6, -7.0, -25.0), Vec3::Z, Vec3::X).unwrap();
        let body = block(&at, [9.0, 15.0, 50.0].map(mm), &doc).unwrap().body;
        let into = Frame::new(Point3::new(0.5, 0.0, 12.0), Vec3::X, Vec3::Y).unwrap();
        let hole = cylinder(&into, mm(r), mm(1.0), &doc).unwrap().body;
        let body = boolean(&body, &hole, BooleanOp::Subtract, cx).unwrap().body;
        let Some(seam) = seam else { return body };
        let by = Frame::new(Point3::new(0.0, seam, 0.0), Vec3::Y, Vec3::X).unwrap();
        let by = Surface::Plane(scx_surface::Plane::new(by));
        let faces: Vec<_> = body.faces().map(Face::id).collect();
        crate::split_faces(&body, &faces, &[crate::Tool::Surface(&by)], cx)
            .unwrap()
            .body
    }

    /// The faces of `body` on the plane `x = 1 - 5e-6`, those at lower `y` first.
    fn on_side(body: &Brep) -> Vec<Face<'_>> {
        let low = |f: &Face<'_>| f.surface_box().unwrap().min().y;
        let mut out: Vec<_> = body
            .faces()
            .filter(|f| f.surface_box().unwrap().max().x < 1.0)
            .collect();
        out.sort_by(|a, b| low(a).total_cmp(&low(b)));
        out
    }

    /// The touch line `x = 1`, `y = 0` stands 5e-6 off the side and so off its hole's rim, though
    /// its foot runs through the hole: the hole is read at the foot.
    #[test]
    fn a_line_off_a_side_is_not_held_over_its_hole() {
        let doc = Document::default();
        for seam in [None, Some(1e-3)] {
            let body = side_with_a_hole(seam, doc);
            let side = on_side(&body)[0].id();
            for d in [1.0, -1.0] {
                let line = (Point3::new(1.0, 0.0, 0.0), Vec3::Z * d);
                let runs = joined(on_trim(&body, side, line, [-20.0, 20.0]));
                let at = 12.0 * d;
                let want = [[-20.0, at - 5e-4], [at + 5e-4, 20.0]];
                assert_eq!(runs.len(), 2, "{seam:?} {d}: {runs:?}");
                for (g, w) in runs.iter().flatten().zip(want.iter().flatten()) {
                    assert!((g - w).abs() < 3e-5, "{seam:?} {d}: {runs:?} not {want:?}");
                }
            }
        }
    }

    /// A side `x = 1` over `y` from -0.2 to 0.2, up from `z = 0` to a rim given by its corners, each
    /// `[y, z]`, and the strip 0.01 to either side of `y = 0`. A rim that leans is one all across it,
    /// in one edge or two. A step, a notch between the strip's middle and its side, and a hole
    /// beside the rim are not, though the rim ends the lines at the middle and both sides in line.
    #[test]
    fn a_leaning_rim_is_one_only_where_nothing_else_meets_the_strip() {
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::{Span, extrude};
        type Case<'a> = (&'a [[f64; 2]], Option<[[f64; 2]; 2]>, Option<[f64; 2]>);
        let mm = Length::from_mm;
        let doc = Document::default();
        let lean = Some([4.8, 5.2]);
        let cases: [Case<'_>; 8] = [
            (&[[0.2, 5.0], [-0.2, 5.0]], None, Some([5.0, 5.0])),
            (&[[0.2, 9.0], [-0.2, 1.0]], None, lean),
            (&[[0.2, 9.0], [0.0, 5.000_005], [-0.2, 1.0]], None, lean),
            // Bent at the line.
            (&[[0.2, 9.0], [0.0, 5.0], [-0.2, 3.0]], None, None),
            (
                &[
                    [0.2, 6.0],
                    [0.005, 6.0],
                    [0.005, 5.0],
                    [-0.005, 5.0],
                    [-0.005, 4.0],
                    [-0.2, 4.0],
                ],
                None,
                None,
            ),
            (
                &[
                    [0.2, 9.0],
                    [0.006, 5.12],
                    [0.006, 4.5],
                    [0.004, 4.5],
                    [0.004, 5.08],
                    [-0.2, 1.0],
                ],
                None,
                None,
            ),
            (
                &[[0.2, 9.0], [-0.2, 1.0]],
                Some([[0.002, 4.9], [0.008, 5.0]]),
                None,
            ),
            // A hole clear of the rim's own stretch takes nothing from it.
            (
                &[[0.2, 9.0], [-0.2, 1.0]],
                Some([[0.002, 3.0], [0.008, 3.5]]),
                lean,
            ),
        ];
        for (top, hole, want) in cases {
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let corners = [&[[-0.2, 0.0], [0.2, 0.0]][..], top].concat();
            let point = |[y, z]: [f64; 2]| scx_num::vector2d::Point2::new(y, z);
            let outline: Vec<_> = corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(&a, &b)| Segment::line(point(a), point(b)))
                .collect();
            let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
            let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
            let span = Span::new(mm(0.0), mm(1.0));
            let mut body = extrude(&region, &at, span, &doc).unwrap().body;
            if let Some([lo, hi]) = hole {
                let at = Frame::new(Point3::new(-1.0, lo[0], lo[1]), Vec3::Z, Vec3::X).unwrap();
                let size = [3.0, hi[0] - lo[0], hi[1] - lo[1]].map(mm);
                let tool = block(&at, size, &doc).unwrap().body;
                body = boolean(&body, &tool, BooleanOp::Subtract, cx).unwrap().body;
            }
            let side = body
                .faces()
                .find(|f| f.surface_box().unwrap().min().x > 0.999)
                .unwrap()
                .id();
            for d in [1.0, -1.0] {
                let line = (Point3::new(1.0, 0.0, 0.0), Vec3::Z * d);
                let run = if d > 0.0 { [2.0, 8.0] } else { [-8.0, -2.0] };
                let got = rims(&body, &[side], line, run, 0.01).unwrap();
                let runs = usize::from(want.is_some());
                assert_eq!(got.len(), runs, "{top:?} {hole:?} {d}: {got:?}");
                if let (Some(&[a, b]), Some([lo, hi])) = (got.first(), want) {
                    let (a, b) = ((a * d).min(b * d), (a * d).max(b * d));
                    let near = a <= lo && a > lo - 0.02 && b >= hi && b < hi + 0.02;
                    assert!(near, "{top:?} {hole:?} {d}: {got:?}");
                }
            }
        }
    }

    /// A side beside a wall of radius 1024, 2^20 out along its normal and 2^-30 past the generator,
    /// up to a rim that leans across the line at a slope of 100. The rim parts the touch and the
    /// crossing alone; a window in the wall within the rim's lean cuts the crossing, whose piece
    /// above it the touch line has no part beside. So does a window in the side itself, whose upper
    /// rim leans across the line past the wall's end there: the crossing alone comes to it.
    #[test]
    fn a_leaning_rim_covers_no_window_in_either_face() {
        use scx_planar::{Region, Segment};
        use scx_ssi::analytic::{Contact, Intersection, Rims, ThinLens, intersect_lens};
        use scx_testkit::bodies::made::{Span, extrude};
        let mm = Length::from_mm;
        let doc = Document::default();
        let acc = scx_num::units::Accuracy::new(mm(1e-5)).unwrap();
        let (far, r) = (1_048_576.0, 1024.0);
        let point = |[y, z]: [f64; 2]| scx_num::vector2d::Point2::new(y, z);
        let ring = |corners: [[f64; 2]; 4]| -> Vec<_> {
            corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(&a, &b)| Segment::line(point(a), point(b)))
                .collect()
        };
        let x = far + r - 1.0 / 1_073_741_824.0;
        let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
        let side_of = |outer, holes: Vec<_>| {
            let region = Region::new(outer, holes, doc.resolution()).unwrap();
            extrude(&region, &at, Span::new(mm(0.0), mm(1.0)), &doc)
                .unwrap()
                .body
        };
        let leant = side_of(
            ring([[-0.02, 0.0], [0.02, 0.0], [0.02, 6.0], [-0.02, 2.0]]),
            vec![],
        );
        let holed = side_of(
            ring([[-0.02, 0.0], [0.02, 0.0], [0.02, 8.0], [-0.02, 8.0]]),
            vec![ring([[-0.01, 2.0], [0.01, 2.0], [0.01, 3.2], [-0.01, 5.2]])],
        );
        // The wall's seam away from the line.
        let up = Frame::new(Point3::new(far, 0.0, 0.0), Vec3::Z, Vec3::Y).unwrap();
        // A wall 4.12 tall ends within the rim's lean itself.
        for (flat, tall, window) in [
            (&leant, 8.0, false),
            (&leant, 8.0, true),
            (&leant, 4.12, true),
            (&leant, 4.12, false),
            (&holed, 4.12, false),
        ] {
            let side = flat
                .faces()
                .find(|f| f.surface_box().unwrap().max().x < x + 1e-6)
                .unwrap();
            let mut rod = cylinder(&up, mm(r), mm(tall), &doc).unwrap().body;
            if window {
                let at = Point3::new(far + r - 1.0, -0.01, 4.04);
                let at = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
                let tool = block(&at, [2.0, 0.02, 0.05].map(mm), &doc).unwrap().body;
                let mut plain = PlainCx::new();
                let cx = &mut plain.cx(&doc);
                rod = boolean(&rod, &tool, BooleanOp::Subtract, cx).unwrap().body;
            }
            let wall = rod
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .unwrap();
            for (ops, [a, b]) in [
                (Operands { a: flat, b: &rod }, [side, wall]),
                (Operands { a: &rod, b: flat }, [wall, side]),
            ] {
                let memo = SeamMemo::default();
                let over = OverSeams::of(&memo, ops, [a, b], 1e-5);
                let got = intersect_lens(
                    a.surface(),
                    &a.uv_box().unwrap(),
                    b.surface(),
                    &b.uv_box().unwrap(),
                    [acc, acc],
                    doc.resolution(),
                    Rims::default(),
                    ThinLens::Touch,
                    scx_ssi::analytic::Places::AsStored,
                    over.beyond(),
                );
                let Some(Intersection::Pieces { curves, .. }) = got.as_solved() else {
                    panic!("{tall} {window}: {got:?}");
                };
                let kinds: Vec<_> = curves.iter().map(|c| c.contact).collect();
                let whole = !window && core::ptr::eq(flat, &raw const leant);
                let want: &[Contact] = if whole {
                    &[Contact::Tangent]
                } else {
                    &[Contact::Transversal; 2]
                };
                assert_eq!(kinds, want, "{tall} {window}: {curves:?}");
            }
        }
    }

    /// A side whose edge leans over the line, moving 0.001 to the side in the strip: going with the
    /// lean the face is come into, however many short edges the lean is parted in, each moving less
    /// than the resolution. The other way it only ends.
    #[test]
    fn a_leaning_side_is_come_into_in_one_edge_or_in_many() {
        use scx_planar::{Region, Segment};
        use scx_testkit::bodies::made::{Span, extrude};
        let mm = Length::from_mm;
        let doc = Document::default();
        for parts in [1_u32, 200] {
            // A hair bent, so that no two parts are one line.
            let lean = (0..=parts).map(|k| {
                let s = f64::from(k) / f64::from(parts);
                [1e-3 * (s - 0.5) + 2e-4 * s * (1.0 - s), 2.0 + 2.0 * s]
            });
            let mut corners = vec![[-0.2, 0.0], [-5e-4, 0.0]];
            corners.extend(lean);
            corners.extend([[5e-4, 6.0], [-0.2, 6.0]]);
            let point = |[y, z]: [f64; 2]| scx_num::vector2d::Point2::new(y, z);
            let outline: Vec<_> = corners
                .iter()
                .zip(corners.iter().cycle().skip(1))
                .map(|(&a, &b)| Segment::line(point(a), point(b)))
                .collect();
            let region = Region::new(outline, Vec::new(), doc.resolution()).unwrap();
            let at = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
            let body = extrude(&region, &at, Span::new(mm(0.0), mm(1.0)), &doc)
                .unwrap()
                .body;
            let side = body
                .faces()
                .find(|f| f.surface_box().unwrap().min().x > 0.999)
                .unwrap()
                .id();
            let line = (Point3::new(1.0, 0.0, 0.0), Vec3::Z);
            let ends = |run| only_ends(&body, &[side], line, run, 2e-3);
            assert_eq!(ends([1.0, 5.0]), Some(false), "{parts}");
            assert_eq!(ends([5.0, 1.0]), Some(true), "{parts}");
        }
    }

    /// A wall of radius 3 with a window over `z` 3 to 5, and the lid of the same rod with a round
    /// hole: going along a line, the face only ends over a rim it is left by, straight or round, and
    /// not over one it is come into by. A line along a straight edge crosses none.
    #[test]
    fn a_face_only_ends_where_its_rims_are_left() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let rod = cylinder(&up, mm(3.0), mm(8.0), &doc).unwrap().body;
        let at = Frame::new(Point3::new(2.0, -0.5, 3.0), Vec3::Z, Vec3::X).unwrap();
        let tool = block(&at, [2.0, 1.0, 2.0].map(mm), &doc).unwrap().body;
        let rod = boolean(&rod, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let at = Frame::new(Point3::new(0.0, 0.0, 6.0), Vec3::Z, Vec3::X).unwrap();
        let tool = cylinder(&at, mm(1.0), mm(3.0), &doc).unwrap().body;
        let rod = boolean(&rod, &tool, BooleanOp::Subtract, cx).unwrap().body;
        let find = |on: &dyn Fn(&Face<'_>) -> bool| rod.faces().find(on).unwrap().id();
        let wall = find(&|f| match f.surface() {
            Surface::Cylinder(c) => c.radius().mm() > 2.0,
            _ => false,
        });
        let lid = find(&|f| {
            matches!(f.surface(), Surface::Plane(_)) && f.surface_box().unwrap().min().z > 7.9
        });
        let window = find(&|f| {
            let b = f.surface_box().unwrap();
            matches!(f.surface(), Surface::Plane(_)) && b.min().y > 0.49 && b.max().y < 0.51
        });
        let up_wall = (Point3::new(3.0, 0.0, 0.0), Vec3::Z);
        let over_lid = (Point3::new(0.0, 0.0, 8.0), Vec3::X);
        // Along the window's side face, on its edge at the wall.
        let along_side = (Point3::new(8.75_f64.sqrt(), 0.5, 0.0), Vec3::Z);
        for (face, line, run, want) in [
            (wall, up_wall, [2.0, 4.0], true),
            (wall, up_wall, [4.0, 2.0], false),
            (wall, up_wall, [4.0, 6.0], false),
            (wall, up_wall, [6.0, 4.0], true),
            (wall, up_wall, [2.0, 6.0], false),
            (wall, up_wall, [7.0, 9.0], true),
            (wall, up_wall, [9.0, 7.0], false),
            (lid, over_lid, [0.0, 2.0], false),
            (lid, over_lid, [2.0, 0.0], true),
            (lid, over_lid, [2.0, 4.0], true),
            (lid, over_lid, [-2.0, -4.0], true),
            (lid, over_lid, [-2.0, 2.0], false),
            (window, along_side, [3.5, 4.5], true),
            (window, along_side, [4.5, 5.5], true),
        ] {
            for turn in [1.0, -1.0] {
                let line = (line.0, line.1 * turn);
                let got = only_ends(&rod, &[face], line, run.map(|t| t * turn), 1e-3);
                assert_eq!(got, Some(want), "{line:?} {run:?} {turn}");
            }
        }
    }

    /// The middle of the hole is off the face, but a strip wider than the hole about it meets the
    /// material round it: read as a point or as a short run, only the narrow strip is clear.
    #[test]
    fn a_point_in_a_hole_is_clear_only_for_a_strip_inside_it() {
        let doc = Document::default();
        for seam in [None, Some(1e-3)] {
            let body = side_with_a_hole(seam, doc);
            let held = Held {
                body: &body,
                own: on_side(&body)[0].id(),
                mates: Vec::new(),
            };
            let line = (Point3::new(1.0, 0.0, 0.0), Vec3::Z);
            for run in [[12.0, 12.0], [12.0, 12.0 + 1e-6]] {
                let got = held.clear(line, run, 3e-3);
                assert!(got.is_empty(), "{seam:?} {run:?}: {got:?}");
                assert_eq!(held.clear(line, run, 1e-4), [run], "{seam:?}");
                assert!(held.held(None, line, run).is_empty(), "{seam:?} {run:?}");
            }
        }
    }

    /// Beside a straight edge the foot's own doubt takes from what is on the edge and adds to what
    /// may meet it.
    #[test]
    fn a_doubtful_foot_is_on_a_straight_edge_only_where_it_is_so_all_the_same() {
        let zone = 1e-5;
        let read = |off: f64, slack: f64| {
            let foot = FootLine {
                o: Point3::ORIGIN,
                d: Vec3::X,
                len: 4.0,
                n: Vec3::Z,
                slack,
            };
            let ends = [Point3::new(-1.0, off, 0.0), Point3::new(5.0, off, 0.0)];
            foot.met_straight(ends, (zone, 0.0))
                .map(|run| run.is_some())
        };
        for (off, slack, want) in [
            (5e-6, 0.0, [true, true]),
            (5e-6, 4e-6, [true, true]),
            (8e-6, 4e-6, [true, false]),
            (1.2e-5, 4e-6, [true, false]),
            (0.0, 2e-5, [true, false]),
            (2.5e-5, 2e-5, [true, false]),
            (1.5e-5, 4e-6, [false, false]),
        ] {
            assert_eq!(read(off, slack), want, "{off} {slack}");
        }
    }

    /// The same side against the cylinder's wall: the touch line is interrupted by the hole, so it
    /// stands for no crossing, on the face that holds it or on the one past the seam. Each face is
    /// cut at `y = sqrt(1 - x^2)`, 0.00316 to either side of the line, where it lies there.
    #[test]
    fn a_hole_on_the_touch_line_leaves_the_crossing() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let up = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::Y).unwrap();
        let rod = cylinder(&up, mm(1.0), mm(40.0), &doc).unwrap().body;
        let wall = rod
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let acc = scx_num::units::Accuracy::new(mm(1e-5)).unwrap();
        let y = (5e-6_f64 * (2.0 - 5e-6)).sqrt();
        for seam in [None, Some(1e-3)] {
            let body = side_with_a_hole(seam, doc);
            let sides = on_side(&body);
            let want: Vec<Vec<f64>> = match seam {
                None => vec![vec![-y, y]],
                Some(_) => vec![vec![-y], vec![y]],
            };
            assert_eq!(sides.len(), want.len());
            for (&side, want) in sides.iter().zip(&want) {
                for (ops, [a, b]) in [
                    (Operands { a: &body, b: &rod }, [side, wall]),
                    (Operands { a: &rod, b: &body }, [wall, side]),
                ] {
                    let memo = SeamMemo::default();
                    let over = OverSeams::of(&memo, ops, [a, b], 1e-5);
                    let got = scx_ssi::analytic::intersect_lens(
                        a.surface(),
                        &a.uv_box().unwrap(),
                        b.surface(),
                        &b.uv_box().unwrap(),
                        [acc, acc],
                        body.resolution(),
                        scx_ssi::analytic::Rims::default(),
                        scx_ssi::analytic::ThinLens::Touch,
                        scx_ssi::analytic::Places::AsStored,
                        over.beyond(),
                    );
                    let Some(scx_ssi::analytic::Intersection::Pieces { curves, .. }) =
                        got.as_solved()
                    else {
                        panic!("{seam:?}: {got:?}");
                    };
                    for &w in want {
                        let long: f64 = curves
                            .iter()
                            .filter(|c| {
                                let ends = [c.span.min(), c.span.max()].map(|t| c.curve.point(t));
                                ends.iter().all(|p| (p.y - w).abs() < 1e-8)
                            })
                            .map(|c| c.span.max() - c.span.min())
                            .sum();
                        assert!((long - 40.0).abs() < 1e-4, "{seam:?} at {w}: {curves:?}");
                    }
                    assert_eq!(curves.len(), want.len(), "{seam:?}: {curves:?}");
                }
            }
        }
    }

    /// A round hole's rim crosses the strip about the line twice, whole or parted by a seam in the
    /// strip: read over the seam it is one rim, on either piece, and going into the hole both faces
    /// only end. A piece read alone has no rim across the strip, and going out of the hole over the
    /// same rim they do not end.
    #[test]
    fn a_round_rim_is_one_over_a_seam_in_the_strip() {
        let doc = Document::default();
        let (r, by) = (0.02, 0.003);
        for seam in [None, Some(1e-3), Some(-1e-3)] {
            let body = holed(r, seam, doc);
            let sides: Vec<_> = on_side(&body).iter().map(|f| f.id()).collect();
            let line = (Point3::new(1.0, 0.0, 0.0), Vec3::Z);
            let low = (r * r - by * by).sqrt();
            for (i, &own) in sides.iter().enumerate() {
                let mut faces = vec![own];
                faces.extend(sides.iter().copied().filter(|&id| id != own));
                let mut got = rims(&body, &faces, line, [-20.0, 20.0], by).unwrap();
                got.sort_by(|a, b| a[0].total_cmp(&b[0]));
                let want = [[12.0 - r, 12.0 - low], [12.0 + low, 12.0 + r]];
                assert_eq!(got.len(), 2, "{seam:?} {i}: {got:?}");
                for (g, w) in got.iter().flatten().zip(want.iter().flatten()) {
                    assert!((g - w).abs() < 1e-4, "{seam:?} {i}: {got:?} not {want:?}");
                }
                for [into, out] in [[want[0][0], want[0][1]], [want[1][1], want[1][0]]] {
                    assert_eq!(only_ends(&body, &faces, line, [into, out], by), Some(true));
                    assert_eq!(only_ends(&body, &faces, line, [out, into], by), Some(false));
                }
                if seam.is_some() {
                    let alone = rims(&body, &[own], line, [-20.0, 20.0], by).unwrap();
                    assert!(alone.is_empty(), "{seam:?} {i}: {alone:?}");
                }
            }
        }
    }

    /// A hole wider than the strip, on the line: the line stands for the crossing to either side of
    /// it, on both pieces of a side a seam parts in the strip as on a whole one.
    #[test]
    fn the_touch_line_stands_to_either_side_of_a_wide_hole() {
        use scx_ssi::analytic::Contact;
        let mm = Length::from_mm;
        let doc = Document::default();
        let up = Frame::new(Point3::new(0.0, 0.0, -20.0), Vec3::Z, Vec3::Y).unwrap();
        let rod = cylinder(&up, mm(1.0), mm(40.0), &doc).unwrap().body;
        let wall = (rod.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap();
        let acc = scx_num::units::Accuracy::new(mm(1e-5)).unwrap();
        for r in [0.02, 0.5] {
            for seam in [None, Some(1e-3), Some(-1e-3)] {
                let body = holed(r, seam, doc);
                for (i, side) in on_side(&body).into_iter().enumerate() {
                    for (ops, [a, b]) in [
                        (Operands { a: &body, b: &rod }, [side, wall]),
                        (Operands { a: &rod, b: &body }, [wall, side]),
                    ] {
                        let memo = SeamMemo::default();
                        let over = OverSeams::of(&memo, ops, [a, b], 1e-5);
                        let got = scx_ssi::analytic::intersect_lens(
                            a.surface(),
                            &a.uv_box().unwrap(),
                            b.surface(),
                            &b.uv_box().unwrap(),
                            [acc, acc],
                            body.resolution(),
                            scx_ssi::analytic::Rims::default(),
                            scx_ssi::analytic::ThinLens::Touch,
                            scx_ssi::analytic::Places::AsStored,
                            over.beyond(),
                        );
                        let crossed = match got.as_solved() {
                            Some(scx_ssi::analytic::Intersection::Pieces { curves, .. }) => {
                                curves.iter().any(|c| c.contact != Contact::Tangent)
                            }
                            Some(scx_ssi::analytic::Intersection::Empty) => false,
                            _ => true,
                        };
                        assert!(!crossed, "{r} {seam:?} {i}: {got:?}");
                    }
                }
            }
        }
    }

    /// A cone's wall 400 long and all but flat, along a ruling from its rim to its apex, where the
    /// wall has no normal: held all the way, and a touch of no length at the rim is held too.
    #[test]
    fn a_ruling_is_held_to_its_apex() {
        let mm = Length::from_mm;
        let doc = Document::default();
        let up = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::Y).unwrap();
        let tip = scx_testkit::bodies::made::cone(&up, [mm(400.0), mm(0.0)], mm(1.5), &doc);
        let body = tip.unwrap().body;
        let wall = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cone(_)))
            .unwrap()
            .id();
        let len = fmath::hypot(400.0, 1.5);
        let d = Vec3::new(-400.0 / len, 0.0, 1.5 / len);
        let line = (Point3::new(400.0, 0.0, 0.0), d);
        let runs = joined(on_trim(&body, wall, line, [0.0, len]));
        assert_eq!(runs.len(), 1, "{runs:?}");
        let [lo, hi] = runs[0];
        assert!(lo < 3e-5 && len - hi < 3e-5, "{runs:?} of {len}");
        for run in [[0.0, 0.0], [0.0, 3e-13]] {
            assert!(!on_trim(&body, wall, line, run).is_empty(), "{run:?}");
        }
    }
}
