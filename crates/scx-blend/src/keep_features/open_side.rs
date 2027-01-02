// Written for solidcorex. Apache-2.0.
//! A cut that is open at a side of the flat face a boss stands on (scx issue 4364).
//!
//! [`super::ahead`] reads a cut by its mouth, an inner loop of the support. The mouth of a pocket or a
//! slot that runs out at the support's side is no loop: it is a notch in the support's outline. So a blend
//! at the boss's foot knew nothing of it, and its fill, where it reached over the notch, closed it.
//!
//! **The mouth** ([`Outline::close`]) is read off the outline alone: the notch's run, one or more sides of the
//! outline that turn in, lies between two sides that go on across it. Those are two lines on one line or
//! two arcs of one circle, joined along it, or two lines that meet outside the notch, at the corner that
//! the cut took off. The run with what joins the two is the mouth, a [`Through`] as of a hole: its faces
//! are deleted, which carries the sides on over it, the part is blended, and the mouth's prism
//! opens the fill again, `R0 \ (C \ B)`.
//!
//! **Which cuts** ([`Foot::goes_past`]): those with a side of the run that the fill goes over past a corner between
//! two picked edges, in closed form: a round's ball turns about the corner, and a chamfer's strips go on to their
//! mitre. A cut that is only beside an edge is none of this module's: the blend rests on its rim, or says what size
//! has room (row PF11898). Nor is one that is not reached, or only touched. The blend is made as it was there.
//!
//! **Not read**: a notch whose two sides do not meet so (a line and an arc, two arcs of two circles), one with a
//! side that is smooth or rises, and one of more than [`NOTCH_SIDES`]. Where the fill along an edge goes over its
//! side, the blend's own rails leave the support there, and it is made or refused as it was. A ball that turns
//! about a corner has no rail over the support, and would roof the notch and not say so ([`Roofed`]): a blend that
//! is made there is **refused** by name ([`super::KeepError::SealedCut`]), and one that is refused keeps its own
//! reason. So it is with a notch that is read and whose faces are not told from the rest of the body.

use super::{
    BTreeMap, BTreeSet, Bend, BlendAsk, Brep, Budget, Character, Cx, FaceId, Feature, Frame,
    InsertError, Point2, Point3, Region, Segment, Size, Surface, Through, Vec2, Vec3, Walk, fmath,
    footprint, steps_inside, upright, widest,
};
use crate::TraceError;
use crate::wedge::{narrowest_wedge, widest_wedge_seen};
use scx_brep::{EdgeId, EdgeShape};

/// How far a wedge may stand from its bound, in radians.
const WEDGE_GAP: f64 = 1e-3;

/// The most sides a notch is looked for with, past the one that is reached.
const NOTCH_SIDES: usize = 64;

/// What the fill of a foot's edge does past an end of it.
#[derive(Clone, Copy)]
enum End {
    /// It ends there.
    Free,
    /// A ball turns about the corner, this far out, where it is ahead along both of these: past the one edge's end
    /// and before the other's start.
    Ball(f64, [Vec2; 2]),
    /// It goes on this far, to the mitre with the next one, past the corner in the same way.
    Mitre(f64, [Vec2; 2]),
    /// The next piece of the same edge starts there.
    Joint,
}

/// An edge of a foot on the support, in the support's frame, and how far off it its fill stands out of the
/// support ([`setback`]).
struct Foot {
    edge: EdgeId,
    shape: Shape,
    far: f64,
    /// What two things apart by no more are one.
    near: f64,
}

enum Shape {
    Line([Point2; 2], [End; 2]),
    Ring(Point2, f64),
}

/// What of the line `side` is more than `near` ahead of `c` along each of `ways`.
fn ahead_of(c: Point2, ways: [Vec2; 2], side: [Point2; 2], near: f64) -> Option<[Point2; 2]> {
    let [mut p, mut q] = side;
    for way in ways {
        let (a, b) = ((p - c).dot(way) - near, (q - c).dot(way) - near);
        let at = p + (q - p) * (a / (a - b));
        match (a > 0.0, b > 0.0) {
            (true, true) => {}
            (true, false) => q = at,
            (false, true) => p = at,
            (false, false) => return None,
        }
    }
    Some([p, q])
}

/// The least and the greatest distance from `c` to a point between `p` and `q`.
fn off_point(c: Point2, [p, q]: [Point2; 2]) -> [f64; 2] {
    let least = scx_num::line::distance_to_segment_2d(c, p, q);
    [least, c.distance(p).max(c.distance(q))]
}

/// Whether the line from `p` to `q` has a point with `lo < x < hi` in each of two measures, each given by its
/// values at the two ends.
fn goes_through(measures: [([f64; 2], [f64; 2]); 2]) -> bool {
    let (mut from, mut to) = (0.0_f64, 1.0_f64);
    for ([at, end], [lo, hi]) in measures {
        let run = end - at;
        if run == 0.0 {
            if at <= lo || at >= hi {
                return false;
            }
            continue;
        }
        let (a, b) = ((lo - at) / run, (hi - at) / run);
        from = from.max(a.min(b));
        to = to.min(a.max(b));
    }
    from < to
}

impl Foot {
    /// Whether its fill goes over a point within `slack` of the line `side`.
    fn reaches(&self, side: [Point2; 2], slack: f64) -> bool {
        self.goes_past(side, slack) || self.runs_over(side, slack)
    }

    /// Whether its fill past a corner with another edge of the foot does, where neither edge's own fill is.
    fn goes_past(&self, side: [Point2; 2], slack: f64) -> bool {
        self.turns_over(side, slack)
            || self.past_ends().any(|(c, end)| match end {
                End::Mitre(_, past) => (ahead_of(c, past, side, self.near - slack))
                    .is_some_and(|s| self.runs_over(s, slack)),
                End::Free | End::Joint | End::Ball(..) => false,
            })
    }

    /// Whether the fill of a ball that turns about one of its ends does.
    fn turns_over(&self, side: [Point2; 2], slack: f64) -> bool {
        self.past_ends().any(|(c, end)| match end {
            End::Ball(r, past) => (ahead_of(c, past, side, self.near - slack))
                .is_some_and(|s| off_point(c, s)[0] < r + slack),
            End::Free | End::Joint | End::Mitre(..) => false,
        })
    }

    /// The ends of a straight one.
    fn past_ends(&self) -> impl Iterator<Item = (Point2, End)> + use<> {
        let ends = match self.shape {
            Shape::Line([a, b], [from, to]) => Some([(a, from), (b, to)]),
            Shape::Ring(..) => None,
        };
        ends.into_iter().flatten()
    }

    /// Whether the fill along it does.
    fn runs_over(&self, side: [Point2; 2], slack: f64) -> bool {
        let far = self.far + slack;
        match &self.shape {
            Shape::Ring(c, r) => {
                let [least, most] = off_point(*c, side);
                least < r + far && most > r - far
            }
            Shape::Line([a, b], ends) => {
                let run = *b - *a;
                let long = run.length();
                let along = run * (1.0 / long);
                let past = |end: End| match end {
                    End::Mitre(on, _) => on,
                    End::Free | End::Joint | End::Ball(..) => 0.0,
                };
                let joint =
                    |c: Point2, end: End| matches!(end, End::Joint) && off_point(c, side)[0] < far;
                let of = |p: Point2| {
                    let v = p - *a;
                    (v.dot(along), along.cross(v))
                };
                let [(u0, v0), (u1, v1)] = side.map(of);
                let strip = [
                    (
                        [u0, u1],
                        [-past(ends[0]) - slack, long + past(ends[1]) + slack],
                    ),
                    ([v0, v1], [-far, far]),
                ];
                goes_through(strip) || joint(*a, ends[0]) || joint(*b, ends[1])
            }
        }
    }
}

/// A side of the support's outline.
struct Side {
    edge: EdgeId,
    /// The face across it.
    across: FaceId,
    /// Counter-clockwise about the support's own normal.
    segs: Vec<Segment>,
    asked: bool,
}

/// A notch's mouth.
struct Mouth {
    /// The first and the last side of its run.
    run: [usize; 2],
    /// What closes it, from the run's start to its end.
    closing: Vec<Segment>,
}

/// A mouth, and the edge of a foot whose fill goes over it.
type Reached = (EdgeId, Mouth);

/// The outline of a support, with the feet that stand on it.
struct Outline<'f> {
    sides: Vec<Side>,
    feet: &'f [Foot],
    /// What two things apart by no more are one.
    near: f64,
}

fn unit(v: Vec2) -> Option<Vec2> {
    v.length_and_unit().map(|(_, u)| u.into())
}

/// The sine of the angle by which `b` goes on from the end of `a`, left positive.
fn turn(a: &Segment, b: &Segment) -> f64 {
    match (unit(a.derivative_at(1.0)), unit(b.derivative_at(0.0))) {
        (Some(a), Some(b)) => a.cross(b),
        _ => 0.0,
    }
}

/// Whether `s`, with the support to its left, is bent into it.
fn bows_in(s: &Segment) -> bool {
    !matches!(s, Segment::Line { .. })
        && (s.end() - s.start()).cross(s.point_at(0.5) - s.start()) > 0.0
}

/// Whether the outline `sides` turns in anywhere, as it does at each notch.
///
/// # Errors
///
/// A spent budget and a stop.
fn notched(sides: &[Side], walk: &mut Walk<'_>) -> Result<bool, InsertError> {
    let mut last = sides.last().and_then(|s| s.segs.last());
    for side in sides {
        walk.step()?;
        walk.steps(side.segs.len())?;
        for s in &side.segs {
            if bows_in(s) || last.is_some_and(|l| turn(l, s) < -1e-9) {
                return Ok(true);
            }
            last = Some(s);
        }
    }
    Ok(false)
}

/// What goes on from the end of `a` to the start of `b`, the next one but the notch between them: along the line or
/// circle they both lie on, or to the corner of their two lines and back; `None` where they do not meet so.
fn joined(a: &Segment, b: &Segment, near: f64) -> Option<Vec<Segment>> {
    let (from, to) = (a.end(), b.start());
    match (*a, *b) {
        (Segment::Line { start, .. }, Segment::Line { end, .. }) => {
            let (s, t) = (unit(from - start)?, unit(end - to)?);
            let gap = to - from;
            let turn = s.cross(t);
            let long = gap.length() + (end - to).length();
            if s.dot(t) > 0.0 && turn.abs() * long <= near && s.cross(gap).abs() <= near {
                return (gap.dot(s) > near).then(|| vec![Segment::line(from, to)]);
            }
            if turn <= 0.0 {
                return None;
            }
            // the corner, past the end of `a` and short of `b`
            let on = gap.cross(t) / turn;
            let at = from + s * on;
            (on > near && (to - at).dot(t) > near)
                .then(|| vec![Segment::line(from, at), Segment::line(at, to)])
        }
        (
            Segment::Arc {
                centre,
                start,
                sense,
                ..
            },
            Segment::Arc {
                centre: other,
                end,
                sense: way,
                ..
            },
        ) => {
            let (r, q) = ((start - centre).length(), (end - other).length());
            let one = sense == way && (centre - other).length() <= near && (r - q).abs() <= near;
            one.then(|| vec![Segment::arc(centre, from, to, sense)])
        }
        _ => None,
    }
}

impl Outline<'_> {
    /// The edge of a foot whose fill goes over some of `seg`, as `over` says of it and a line.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn reached(
        &self,
        seg: &Segment,
        over: fn(&Foot, [Point2; 2], f64) -> bool,
        walk: &mut Walk<'_>,
    ) -> Result<Option<EdgeId>, InsertError> {
        let chords = if let Segment::Line { start, end } = seg {
            vec![*start, *end]
        } else {
            let pieces = seg.chord_count(self.near).unwrap_or(f64::INFINITY);
            // the most a polyline has, whatever is asked
            walk.steps(pieces.min(4096.0) as usize)?;
            match seg.polyline(self.near) {
                Some(points) => points,
                None => return Ok(self.feet.first().map(|f| f.edge)),
            }
        };
        // the chords of a large arc stand off it by more than the resolution: one a fill may go over is halved on the
        // arc until it does not
        let round = match *seg {
            Segment::Arc { centre, start, .. } => Some((centre, (start - centre).length())),
            Segment::Circle { centre, radius, .. } => Some((centre, radius)),
            _ => None,
        };
        let halved = |[a, b]: [Point2; 2]| {
            let (centre, r) = round?;
            let half = 0.5 * (b - a).length();
            let off = half * half / (r + (r * r - half * half).max(0.0).sqrt());
            let out = unit(a + (b - a) * 0.5 - centre)?;
            (off > self.near).then(|| (off, centre + out * r))
        };
        let mut left: Vec<[Point2; 2]> = Vec::new();
        for p in chords.windows(2) {
            if let &[a, b] = p {
                left.push([a, b]);
            }
            while let Some([a, b]) = left.pop() {
                let more = halved([a, b]);
                let slack = more.map_or(0.0, |(off, _)| off);
                for foot in self.feet {
                    walk.step()?;
                    if over(foot, [a, b], slack) {
                        let Some((_, middle)) = more else {
                            return Ok(Some(foot.edge));
                        };
                        left.extend([[middle, b], [a, middle]]);
                        break;
                    }
                }
            }
        }
        Ok(None)
    }

    /// The edge of a foot whose fill goes over some of `segs`, as `over` says of it and a line.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn any_reached(
        &self,
        segs: &[Segment],
        over: fn(&Foot, [Point2; 2], f64) -> bool,
        walk: &mut Walk<'_>,
    ) -> Result<Option<EdgeId>, InsertError> {
        for s in segs {
            if let Some(e) = self.reached(s, over, walk)? {
                return Ok(Some(e));
            }
        }
        Ok(None)
    }

    /// The segments of the sides from `run[0]` on to `run[1]`.
    fn run(&self, run: [usize; 2]) -> impl DoubleEndedIterator<Item = &Segment> {
        self.places(run)
            .filter_map(|i| self.sides.get(i))
            .flat_map(|s| &s.segs)
    }

    /// The sides from `from` on to `to`, by place.
    fn places(&self, [from, to]: [usize; 2]) -> impl DoubleEndedIterator<Item = usize> + use<> {
        let n = self.sides.len().max(1);
        (0..=(to + n - from) % n).map(move |k| (from + k) % n)
    }

    /// Whether the sides `run` leave the stretch `a` into the support, turn back and come so to `b`.
    fn turns_in(
        &self,
        (a, b): (&Segment, &Segment),
        run: [usize; 2],
        walk: &mut Walk<'_>,
    ) -> Result<bool, InsertError> {
        let mut segs = Vec::new();
        for s in self.run(run) {
            walk.step()?;
            segs.push(s);
        }
        let (Some(first), Some(last)) = (segs.first(), segs.last()) else {
            return Ok(false);
        };
        Ok(turn(a, first) > 1e-9
            && turn(last, b) > 1e-9
            && (segs.iter().any(|s| bows_in(s))
                || segs.windows(2).any(|p| match p {
                    [p, q] => turn(p, q) < -1e-9,
                    _ => false,
                })))
    }

    /// The edge of the foot whose ball, turning about a corner, goes over the side `i` where the outline turns in
    /// at it, at a corner or round a bend, and no fill along an edge does.
    ///
    /// # Errors
    ///
    /// A spent budget and a stop.
    fn roofed(&self, i: usize, walk: &mut Walk<'_>) -> Result<Option<EdgeId>, InsertError> {
        let n = self.sides.len();
        let of = |k: usize| self.sides.get(k % n.max(1)).map(|s| &s.segs);
        let Some(segs) = of(i) else {
            return Ok(None);
        };
        walk.steps(segs.len())?;
        // a corner, or one that is rounded: a smooth run on into a bend that bows in
        let corner = |a: Option<&Segment>, b: Option<&Segment>, next: Option<&Segment>| {
            let (Some(a), Some(b), Some(next)) = (a, b, next) else {
                return false;
            };
            let by = turn(a, b);
            by < -1e-9 || by <= 1e-9 && bows_in(next)
        };
        let prior = of(i + n - 1).and_then(|s| s.last());
        let next = of(i + 1).and_then(|s| s.first());
        let before = corner(prior, segs.first(), prior);
        let after = corner(segs.last(), next, next);
        if !before && !after && !segs.iter().any(bows_in) {
            return Ok(None);
        }
        for s in segs {
            if self.reached(s, Foot::runs_over, walk)?.is_some() {
                return Ok(None);
            }
        }
        for s in segs {
            if let Some(e) = self.reached(s, Foot::turns_over, walk)? {
                return Ok(Some(e));
            }
        }
        Ok(None)
    }

    /// The mouths of the notches that the feet's fills reach past a corner, each with the edge of such a foot, and the
    /// sides they reach so that are of none. `open` says of a side whether a cut may have it for a side of its mouth.
    ///
    /// # Errors
    ///
    /// Those of `open`, a spent budget and a stop.
    // perf: scx issue 4364: a support with no side in the blend's reach, as of every boss clear of its plate's sides,
    // is read once round, and its feet only where the outline turns in; one with a side there looks for the two sides
    // that go on over it, the nearest first
    fn close(
        &self,
        open: &mut dyn FnMut(EdgeId, &mut Walk<'_>) -> Result<bool, InsertError>,
        walk: &mut Walk<'_>,
    ) -> Result<(Vec<Reached>, Vec<usize>), InsertError> {
        // by the first side of each
        let (mut mouths, mut unread) = (BTreeMap::<usize, Reached>::new(), Vec::new());
        let mut covered = BTreeSet::new();
        for (at, side) in self.sides.iter().enumerate() {
            walk.step()?;
            if side.asked || covered.contains(&at) {
                continue;
            }
            let Some(edge) = self.any_reached(&side.segs, Foot::goes_past, walk)? else {
                continue;
            };
            let mut found = self.over(([at, at], 0), &covered, open, walk)?;
            // on to the next one round it, while the fill goes over what closes it too
            while let Some(mouth) = &found
                && self
                    .any_reached(&mouth.closing, Foot::reaches, walk)?
                    .is_some()
                && let Some(next) = self.over((mouth.run, 1), &covered, open, walk)?
            {
                found = Some(next);
            }
            let Some(mouth) = found else {
                unread.push(at);
                continue;
            };
            // the notches in this one go with it
            for k in self.places(mouth.run) {
                walk.step()?;
                covered.insert(k);
                mouths.remove(&k);
            }
            mouths.insert(mouth.run[0], (edge, mouth));
        }
        walk.steps(unread.len())?;
        unread.retain(|i| !covered.contains(i));
        Ok((mouths.into_values().collect(), unread))
    }

    /// The mouth of the least notch that has the sides `of` in its run, and `more` besides; its two sides are none in
    /// `covered`.
    ///
    /// # Errors
    ///
    /// Those of [`Self::close`].
    fn over(
        &self,
        ([first, last], more): ([usize; 2], usize),
        covered: &BTreeSet<usize>,
        open: &mut dyn FnMut(EdgeId, &mut Walk<'_>) -> Result<bool, InsertError>,
        walk: &mut Walk<'_>,
    ) -> Result<Option<Mouth>, InsertError> {
        let n = self.sides.len();
        // how far it may go each way: short of an asked edge, and of itself
        let most = (n + first - last - 1) % n;
        let most = most.min(NOTCH_SIDES);
        let mut room = [0; 2];
        for (way, room) in room.iter_mut().enumerate() {
            while *room < most {
                walk.step()?;
                let k = if way == 0 {
                    first + n - *room - 1
                } else {
                    last + *room + 1
                };
                if self.sides.get(k % n).is_none_or(|s| s.asked) {
                    break;
                }
                *room += 1;
            }
        }
        for long in more..most {
            for back in (long + 1).saturating_sub(room[1])..room[0].min(long + 1) {
                walk.step()?;
                let run = [(first + n - back) % n, (last + long - back) % n];
                let (i, j) = ((run[0] + n - 1) % n, (run[1] + 1) % n);
                let of = |k: usize| match self.sides.get(k).map(|s| &s.segs[..]) {
                    Some([one]) if !covered.contains(&k) => Some(one),
                    _ => None,
                };
                let (Some(a), Some(b)) = (of(i), of(j)) else {
                    continue;
                };
                let Some(closing) = joined(a, b, self.near) else {
                    continue;
                };
                if !self.turns_in((a, b), run, walk)? {
                    continue;
                }
                let mut all = true;
                for side in self.places(run).filter_map(|k| self.sides.get(k)) {
                    walk.step()?;
                    all = all && open(side.edge, walk)?;
                }
                if all {
                    return Ok(Some(Mouth { run, closing }));
                }
            }
        }
        Ok(None)
    }
}

/// How far off the concave edge `edge` its fill goes over `support`, and how far off a corner that of a ball about
/// it does, each less twice the resolution: a cut that ends there is touched, not reached. `None` where the edge is
/// not concave, is not between two faces, or its size is not read.
///
/// # Errors
///
/// A spent budget and a stop.
fn setback(
    body: &Brep,
    (ask, edge): (&BlendAsk, EdgeId),
    support: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<[f64; 2]>, InsertError> {
    let Some(fins) = crate::flat_corner::two_faces(body, edge) else {
        return Ok(None);
    };
    let size = match &ask.size {
        Size::Law(l) => {
            let Some(e) = body.edge(edge) else {
                return Ok(None);
            };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return Ok(None);
            };
            let from = curve.point(interval.min());
            let most = (e.bounding_box())
                .and_then(|all| widest(l, edge, e.ends(), curve, *interval, from, all));
            let Some(most) = most else {
                return Ok(None);
            };
            most
        }
        other => other.clone(),
    };
    let bend = crate::plan::character(body, edge, size.scale().mm(), budget, cx.stop)
        .map_err(InsertError::Plan)?;
    if bend != Character::Sharp(Bend::Concave) {
        return Ok(None);
    }
    // a stop ends each search early; it is the answer below. The wedges are those seen on the edge: what a bound on
    // them is past them would be a reach that the fill has not
    let stopped = |_| cx.stop.is_set();
    let wedges = narrowest_wedge(body, edge, WEDGE_GAP, &stopped, budget).and_then(|n| {
        let stopped = |_| cx.stop.is_set();
        widest_wedge_seen(body, edge, WEDGE_GAP, &stopped, budget).map(|w| [n.seen, w.seen])
    });
    cx.stop.check()?;
    let wedges = match wedges {
        Ok(w) => w,
        Err(TraceError::Exhausted(e)) => return Err(e.into()),
        Err(_) => return Ok(None),
    };
    let zone = body.resolution().zone().mm();
    let mut most = [0.0_f64; 2];
    for w in wedges {
        let Ok(at) = size.at_wedge(edge, fins, w, ask.section) else {
            return Ok(None);
        };
        let ([a, b], [c, d]) = (at.setbacks, at.offsets);
        let (floor, off) = if fins[1] == support { (b, d) } else { (a, c) };
        most = [most[0].max(floor), most[1].max(off)];
    }
    let most = most.map(|x| x - 2.0 * zone);
    Ok(most
        .iter()
        .all(|x| x.is_finite() && *x > 0.0)
        .then_some(most))
}

/// The sides of loop `l` of `support`, in `frame`; `None` where one is not read ([`footprint`]).
///
/// # Errors
///
/// A spent budget and a stop.
fn sides(
    body: &Brep,
    (support, l): (FaceId, scx_brep::Loop<'_>),
    (frame, normal): (&Frame, Vec3),
    asked: &BTreeSet<EdgeId>,
    walk: &mut Walk<'_>,
) -> Result<Option<Vec<Side>>, InsertError> {
    let zone = body.resolution().zone().mm();
    for u in l.uses() {
        walk.step()?;
        for _ in 0..super::poles(u.geom()).div_ceil(super::POLES_PER_UNIT) {
            walk.pay(1)?;
        }
    }
    let Some(segs) = footprint(l, frame, normal, zone) else {
        return Ok(None);
    };
    walk.steps(segs.len())?;
    let mut segs = segs.into_iter().map(|s| s.exact_form(zone)).peekable();
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let mut sides = Vec::new();
    for u in l.uses() {
        walk.step()?;
        let v = u.end().point() - frame.origin();
        let end = Point2::new(v.dot(x), v.dot(y));
        let e = u.edge();
        let fins = crate::flat_corner::two_faces(body, e.id());
        let Some(across) = fins.and_then(|f| f.into_iter().find(|&f| f != support)) else {
            return Ok(None);
        };
        // an edge's pieces run up to its end
        let mut own = Vec::new();
        for s in segs.by_ref() {
            own.push(s);
            if (s.end() - end).length() <= zone {
                break;
            }
        }
        sides.push(Side {
            edge: e.id(),
            across,
            segs: own,
            asked: asked.contains(&e.id()),
        });
    }
    Ok(segs.peek().is_none().then_some(sides))
}

/// The feet of `asks` that stand on the loop `sides`, each asked and concave.
///
/// # Errors
///
/// A spent budget and a stop.
fn feet_on(
    body: &Brep,
    (support, sides): (FaceId, &[Side]),
    asks: &BTreeMap<EdgeId, &BlendAsk>,
    near: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Foot>, InsertError> {
    let mut reads = Vec::with_capacity(sides.len());
    for s in sides {
        Walk::new(budget, cx.stop).step()?;
        let ask = asks.get(&s.edge);
        reads.push(match ask {
            Some(ask) => setback(body, (ask, s.edge), support, budget, cx)?
                .map(|far| (far, matches!(ask.size, Size::Chamfer(_)))),
            None => None,
        });
    }
    let n = sides.len();
    let mut walk = Walk::new(budget, cx.stop);
    let mut feet = Vec::new();
    for (i, (side, read)) in sides.iter().zip(&reads).enumerate() {
        walk.step()?;
        let &Some(([far, ball], flat)) = read else {
            continue;
        };
        // what the fill does past the corner to the side `j`, where the outline comes along `a` and goes on along `b`
        let end = |j: usize, a: Option<Vec2>, b: Option<Vec2>| {
            let (Some(Some(([other, _], _))), Some(a), Some(b)) =
                (reads.get(j), a.and_then(unit), b.and_then(unit))
            else {
                return End::Free;
            };
            // `tan` of half the turn
            let on = far.max(*other) * a.cross(b).abs() / (1.0 + a.dot(b)).max(1e-6);
            let past = [a, b * -1.0];
            if flat {
                End::Mitre(on, past)
            } else if far - ball > near {
                // a wall that leans out over the support: its corner leans out further
                End::Ball(fmath::hypot(far, on), past)
            } else {
                End::Ball(far, past)
            }
        };
        let of = |j: usize| sides.get(j).map(|s| &s.segs);
        let (before, after) = ((i + n - 1) % n, (i + 1) % n);
        let out = |j: usize| of(j).and_then(|s| s.last()).map(|s| s.derivative_at(1.0));
        let into = |j: usize| of(j).and_then(|s| s.first()).map(|s| s.derivative_at(0.0));
        let ends = [
            end(before, out(before), into(i)),
            end(after, out(i), into(after)),
        ];
        for (k, seg) in side.segs.iter().enumerate() {
            let mut push = |shape, far| {
                feet.push(Foot {
                    edge: side.edge,
                    shape,
                    far,
                    near,
                });
            };
            match *seg {
                Segment::Line { start, end } => {
                    let from = if k == 0 { ends[0] } else { End::Joint };
                    let to = if k + 1 == side.segs.len() {
                        ends[1]
                    } else {
                        End::Joint
                    };
                    push(Shape::Line([start, end], [from, to]), far);
                }
                // all round: where the arc is not, the boss or its next side is
                Segment::Arc { centre, start, .. } => {
                    push(Shape::Ring(centre, (start - centre).length()), far);
                }
                Segment::Circle { centre, radius, .. } => push(Shape::Ring(centre, radius), far),
                _ => {
                    // a hundredth of the reach too wide at most: a cut in doubt is taken
                    let bow = (0.01 * far).max(near);
                    let pieces = seg.chord_count(bow).unwrap_or(0.0);
                    walk.steps(pieces.min(4096.0) as usize)?;
                    for p in seg.polyline(bow).unwrap_or_default().windows(2) {
                        if let &[a, b] = p {
                            let far = far + bow;
                            push(Shape::Line([a, b], [End::Joint; 2]), far);
                        }
                    }
                }
            }
        }
    }
    Ok(feet)
}

/// The ways out of the faces that are planes, or nets proved ones, each read once.
struct Planes {
    known: BTreeMap<FaceId, Option<Vec3>>,
    promotes: bool,
}

impl Planes {
    /// The unit normal of `f` out of the body, and a point of `f`; `None` where it is no plane.
    fn of(
        &mut self,
        body: &Brep,
        f: FaceId,
        walk: &mut Walk<'_>,
    ) -> Result<Option<(Vec3, Point3)>, InsertError> {
        walk.step()?;
        let Some(face) = body.face(f) else {
            return Ok(None);
        };
        let out = if let Some(&out) = self.known.get(&f) {
            out
        } else {
            let tol = 1e-3 * body.resolution().zone().mm();
            let read = if self.promotes {
                crate::flat::read_as(body, f, tol, walk.budget, walk.stop)
                    .map_err(|h| InsertError::Plan(h.into()))?
            } else {
                Some(face.surface().clone())
            };
            let out = match read {
                Some(Surface::Plane(p)) => crate::runout::outward_of(body, f, &p),
                _ => None,
            };
            self.known.insert(f, out);
            out
        };
        Ok(out.and_then(|n| Some((n, face.uses().next()?.start().point()))))
    }

    /// Whether `f` is a plane that looks down, `up` being the way out of the support.
    fn looks_down(
        &mut self,
        body: &Brep,
        f: FaceId,
        up: Vec3,
        walk: &mut Walk<'_>,
    ) -> Result<bool, InsertError> {
        Ok((self.of(body, f, walk)?).is_some_and(|(n, _)| n.dot(up) < -1e-9))
    }

    /// Whether the planes of `f` and of one of `beside` are one.
    fn on_one_of(
        &mut self,
        body: &Brep,
        f: FaceId,
        beside: &[FaceId],
        walk: &mut Walk<'_>,
    ) -> Result<bool, InsertError> {
        let Some((n, p)) = self.of(body, f, walk)? else {
            return Ok(false);
        };
        let zone = body.resolution().zone().mm();
        let far =
            (body.face(f).and_then(scx_brep::Face::bounding_box)).map_or(1.0, |b| b.max_length());
        for &g in beside {
            if let Some((m, q)) = self.of(body, g, walk)?
                && n.dot(m) > 0.0
                && n.cross(m).length() * far <= zone
                && (q - p).dot(n).abs() <= zone
            {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The faces of the cut whose walls at the mouth are `walls`, and whether it ends in the body. `beside` are the
/// faces at the sides of its mouth, which it is open at. `None` where they are not told from the rest: where the cut
/// meets a third face of the part's side (a chamfer along the plate's rim), what it ends at is not read.
///
/// [`super::to_other_mouths`] does this for a hole, whose mouths are whole loops; an open cut's faces end at edges in
/// the outer loops of the faces beside it.
///
/// # Errors
///
/// A spent budget and a stop.
fn faces_of(
    body: &Brep,
    (support, o, up): (FaceId, Point3, Vec3),
    (walls, rims, beside): (&BTreeSet<FaceId>, &BTreeSet<EdgeId>, &[FaceId]),
    asked: &BTreeSet<EdgeId>,
    promotes: bool,
    walk: &mut Walk<'_>,
) -> Result<Option<(BTreeSet<FaceId>, bool)>, InsertError> {
    let mut planes = Planes {
        known: BTreeMap::new(),
        promotes,
    };
    // first all there is, then none that looks down: the far side of the part, where the cut goes through it
    'way: for whole in [true, false] {
        let mut faces = walls.clone();
        let mut front: Vec<FaceId> = walls.iter().copied().collect();
        let mut lowest: Option<(f64, FaceId)> = None;
        while let Some(f) = front.pop() {
            walk.step()?;
            let Some(face) = body.face(f) else {
                return Ok(None);
            };
            for u in face.uses() {
                walk.step()?;
                let h = (u.start().point() - o).dot(up);
                if lowest.is_none_or(|(l, _)| h < l) {
                    lowest = Some((h, f));
                }
                let e = u.edge();
                if rims.contains(&e.id()) {
                    continue;
                }
                // the foot of a boss on the far side of the part
                if asked.contains(&e.id()) {
                    if whole {
                        continue 'way;
                    }
                    return Ok(None);
                }
                for fin in e.fins() {
                    walk.step()?;
                    let g = fin.face;
                    if g == support {
                        if whole {
                            continue 'way;
                        }
                        return Ok(None);
                    }
                    if faces.contains(&g)
                        || beside.contains(&g)
                        || !whole && planes.looks_down(body, g, up, walk)?
                        || planes.on_one_of(body, g, beside, walk)?
                    {
                        continue;
                    }
                    faces.insert(g);
                    front.push(g);
                }
            }
        }
        // a part that is round has no other side by which its far side would lead on: it is that which is lowest
        if whole {
            let Some((low, _)) = lowest else {
                return Ok(None);
            };
            for &f in &faces {
                walk.step()?;
                let mut at = planes.looks_down(body, f, up, walk)?;
                for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                    walk.step()?;
                    let h = (u.start().point() - o).dot(up);
                    at &= h - low <= body.resolution().zone().mm();
                }
                if at {
                    continue 'way;
                }
            }
        }
        return Ok(Some((faces, whole)));
    }
    Ok(None)
}

/// The cut with the mouth `mouth` in the outline `sides` of `support`, `up` being the way out of it; `None` where
/// its mouth or its faces are not told.
///
/// # Errors
///
/// A spent budget and a stop.
fn feature(
    body: &Brep,
    (support, frame, up): (FaceId, &Frame, Vec3),
    (outline, mouth): (&Outline<'_>, &Mouth),
    asked: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Feature>, InsertError> {
    let (mut walls, mut rims) = (BTreeSet::new(), BTreeSet::new());
    let mut boxed = scx_num::extent3d::Hull3d::EMPTY;
    let mut walk = Walk::new(budget, cx.stop);
    for side in (outline.places(mouth.run)).filter_map(|i| outline.sides.get(i)) {
        walk.step()?;
        walk.steps(side.segs.len())?;
        walls.insert(side.across);
        rims.insert(side.edge);
        if let Some(b) = body.edge(side.edge).and_then(scx_brep::Edge::bounding_box) {
            boxed.add_extent(b);
        }
    }
    let n = outline.sides.len();
    let beside: Vec<FaceId> = [(mouth.run[0] + n - 1) % n, (mouth.run[1] + 1) % n]
        .into_iter()
        .filter_map(|i| outline.sides.get(i))
        .map(|s| s.across)
        .collect();
    let on = (support, frame.origin(), up);
    let told = if walls.iter().any(|w| beside.contains(w)) {
        None
    } else {
        faces_of(
            body,
            on,
            (&walls, &rims, &beside),
            asked,
            cx.promotes(),
            &mut walk,
        )?
    };
    let (Some((faces, blind)), Some(footbox)) = (told, boxed.finish()) else {
        return Ok(None);
    };
    walk.steps(mouth.closing.len())?;
    // out along what closes it, and back along its run
    let segs: Vec<Segment> = (mouth.closing.iter().copied())
        .chain(outline.run(mouth.run).rev().map(Segment::reversed))
        .collect();
    if Region::new(segs.clone(), Vec::new(), body.resolution()).is_err() {
        return Ok(None);
    }
    let normal = Vec3::from(frame.z());
    let on = (normal, frame, footbox);
    let inside = steps_inside(body, &faces, (&walls, &rims), on, &segs, budget, cx)?;
    // what the deletion fills ends at the sides of the part, which may lean out past the mouth
    let deep = body
        .bounding_box()
        .map_or(f64::INFINITY, |b| b.max_length());
    let tilt = body.resolution().zone().mm() / deep;
    let sides_lean = !beside.iter().all(|&f| upright(body, f, normal, tilt));
    Ok(Some(Feature {
        support,
        faces: faces.into_iter().collect(),
        column: None,
        through: Some(Through {
            frame: *frame,
            segs,
            blind,
            undercut: !inside || sides_lean,
            crossing: None,
            square: 1.0,
            along: Some(true),
            base: support,
            opened: None,
        }),
        bores: Vec::new(),
        mouths: Vec::new(),
        open: !blind,
        beside: None,
    }))
}

/// A cut that is not read and that a ball turning about a corner would roof: the face it is open on, the edge of the
/// foot, and a face of the cut.
pub(super) type Roofed = (FaceId, EdgeId, FaceId);

/// What [`cuts`] finds: the cuts that are read, each with an edge of a foot, and those that are not.
type Cuts = (Vec<(EdgeId, Feature)>, Vec<Roofed>);

/// The cuts open at a side of the faces that the feet in `asks` stand on, where a fill goes over them (module
/// docs), each with an asked edge of the foot, and those that are not read, or have a face in `taken`, one of
/// another cut.
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn cuts(
    body: &Brep,
    asks: &[BlendAsk],
    (asked, taken): (&BTreeSet<EdgeId>, &BTreeSet<FaceId>),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Cuts, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut of: BTreeMap<EdgeId, &BlendAsk> = BTreeMap::new();
    let mut supports = BTreeSet::new();
    let mut walk = Walk::new(budget, cx.stop);
    for (ask, &e) in asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (a, e)))
    {
        walk.step()?;
        of.insert(e, ask);
        supports.extend(crate::flat_corner::two_faces(body, e).into_iter().flatten());
    }
    let (mut found, mut closed) = (Vec::new(), Vec::new());
    for support in supports {
        let Some(face) = body.face(support) else {
            continue;
        };
        let plane = if cx.promotes() {
            crate::flat::read_as(body, support, 1e-3 * zone, budget, cx.stop)
                .map_err(|h| InsertError::Plan(h.into()))?
        } else {
            Some(face.surface().clone())
        };
        let Some(Surface::Plane(plane)) = plane else {
            continue;
        };
        let normal = Vec3::from(plane.frame().z());
        let frame = (face.uses().next())
            .and_then(|u| Frame::new(u.start().point(), normal, plane.frame().x().into()));
        let (Some(frame), Some(up)) = (frame, crate::runout::outward_of(body, support, &plane))
        else {
            continue;
        };
        // the outline, and only where it turns in somewhere the feet
        let mut outline = None;
        let one = face.loops().len() == 1;
        for (l, record) in face.loops().zip(&face.record().loops) {
            let mut walk = Walk::new(budget, cx.stop);
            walk.steps(record.uses.len())?;
            if one || walk.is_outer(record, face.surface())?.told() == Some(true) {
                outline = sides(body, (support, l), (&frame, normal), asked, &mut walk)?;
                break;
            }
        }
        let Some(sides) = outline else {
            continue;
        };
        if !notched(&sides, &mut Walk::new(budget, cx.stop))? {
            continue;
        }
        let mut feet = Vec::new();
        for l in face.loops() {
            let mut walk = Walk::new(budget, cx.stop);
            walk.steps(l.uses().len())?;
            if !l.uses().any(|u| asked.contains(&u.edge().id())) {
                continue;
            }
            if let Some(read) = self::sides(body, (support, l), (&frame, normal), asked, &mut walk)?
            {
                feet.extend(feet_on(body, (support, &read), &of, zone, budget, cx)?);
            }
        }
        if feet.is_empty() {
            continue;
        }
        let outline = Outline {
            sides,
            feet: &feet,
            near: zone,
        };
        let mut known: BTreeMap<EdgeId, bool> = BTreeMap::new();
        let mut open = |e: EdgeId, walk: &mut Walk<'_>| {
            if let Some(&k) = known.get(&e) {
                return Ok(k);
            }
            let bend = crate::plan::character(
                body,
                e,
                feet.first().map_or(1.0, |f| f.far),
                walk.budget,
                walk.stop,
            )
            .map_err(InsertError::Plan)?;
            let convex = bend == Character::Sharp(Bend::Convex);
            known.insert(e, convex);
            Ok(convex)
        };
        let mut walk = Walk::new(budget, cx.stop);
        let (mouths, mut unread) = outline.close(&mut open, &mut walk)?;
        for (edge, mouth) in mouths {
            let on = (support, &frame, up);
            match feature(body, on, (&outline, &mouth), asked, walk.budget, cx)? {
                Some(cut) if !cut.faces.iter().any(|f| taken.contains(f)) => {
                    found.push((edge, cut));
                }
                _ => unread.extend(outline.places(mouth.run)),
            }
        }
        // where a ball turns over a cut that is not read, the blend would roof it and not say so
        for i in unread {
            walk.step()?;
            let Some(side) = outline.sides.get(i) else {
                continue;
            };
            if open(side.edge, &mut walk)?
                && let Some(edge) = outline.roofed(i, &mut walk)?
            {
                closed.push((support, edge, side.across));
            }
        }
    }
    Ok((found, closed))
}

#[cfg(test)]
mod tests;
