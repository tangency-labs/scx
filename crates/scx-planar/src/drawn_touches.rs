// Written for solidcorex. Apache-2.0.
//! Where the loops of a drawing touch part way along their segments, for
//! [`Region::drawn`](crate::Region::drawn) (PF10442): a circle against the side of a slot, two
//! circles side by side, a hole's corner on another's side, an outline that comes back to
//! itself. Each such place gets a vertex in every segment through it, one point for all of them,
//! which is the form a region holds a touch in ([`crate::pinch`]).
//!
//! Nothing is proved here. A place found is where two segments meet as nearly as their numbers can
//! say; the region is built on the vertices only once its own checks have proved that the loops meet
//! nowhere else and do not cross there ([`crate::Region::with_pinches`]). A place not found, or one
//! those checks do not pass, is refused by them.
//!
//! - **Which places.** An end of one segment on the other, and the point where two of them run
//!   side by side: a line and an arc or a circle, two of those, and a curve of another kind
//!   against one of the three ([`crate::touch_split`]). Two curves of other kinds are not looked
//!   at.
//! - **What is a touch.** Its gap is read across itself from the numbers as they are stored
//!   ([`crate::touch_gap`]), and is a touch where it is at most the rounding of numbers the size
//!   of the narrower loop ([`Room`]): the last bits a drawing that was turned or scaled has lost.
//!   Neither where the drawing lies, nor how long a side is, nor how it is split changes that. A
//!   gap or an overlap of more is one the drawing has, and is left as it is: to close it would move
//!   a side, by an amount that hangs on which side. Far from the origin the doubles of a touch that
//!   is no whole number apart can themselves leave such a gap, and it is refused.
//! - **Which point.** The vertex a loop has there, else a point found on one of the segments: the
//!   least by `(x, y)` of those every circle on its own there can start at, else of all. Where a
//!   circle on its own starts is no vertex: neither that nor the order of the loops says which
//!   point it is.
//! - **Joints nearer the touch than the resolution** are all put at that one point: the two ends at a
//!   joint that are bits apart, the joints of two loops, a joint just beside the touch. It is the
//!   first of them, else the point found, that lies on the line or circle of every segment that ends
//!   there, to the gap a touch may have ([`slides`]), so that a joint moves along its sides and no
//!   side moves. Where none does, as at a corner beside the touch, the place is left out.
//! - **Writing it.** A point computed is rounded, and a straight side cut there is bent by that over
//!   the whole of its length. Of the doubles near it the one that bends the sides least is taken, and
//!   where that is still more than the rounding of the narrower loop's area, the place is left out
//!   ([`written`]). A vertex the drawing has is not moved.
//! - **A circle on its own** that meets the rest once starts there instead of at its seam: its
//!   wall begins and ends at the edge the touch makes, and is one wall wherever the circle was
//!   drawn from. Where no direction puts its start on the point to the last bit, and where it
//!   meets the rest more than once, it is arcs.
//! - **How much is looked at** ([`most`]) grows with the segments. A drawing that needs more is
//!   taken as given, so a touch in it is refused as one.

use scx_algo::box_tree::BoxTree;
use scx_base::union_find::{groups, join};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, Vec2};
use std::collections::BTreeMap;

use crate::region::Pending;
use crate::segment::Segment;
use crate::touch_gap::{self, Round, Twofold2};

/// The segments of the loops of a drawing with a vertex at every touch.
pub(crate) struct Met {
    pub(crate) loops: Vec<Pending>,
    /// For each loop, the segment given that each of its segments is or is a piece of.
    pub(crate) from: Vec<Vec<usize>>,
}

/// A segment by its loop and its place there.
type At = (usize, usize);

/// Two segments that touch, and the point of it on each.
struct Touch {
    at: [At; 2],
    on: [Point2; 2],
}

/// `loops`, a vertex put where they touch part way along a segment; `None` where they do not.
/// `zone` is the resolution's.
pub(crate) fn met(given: &[Pending], zone: f64) -> Option<Met> {
    // The two ends at a joint can be bits apart, and would be two vertices at one place.
    let mut loops = Vec::with_capacity(given.len());
    let mut sources = Vec::with_capacity(given.len());
    for l in given {
        let segments = l.segments.clone();
        let mut l = Pending { segments, ..*l };
        // a loop that is not closed is refused as it is given
        sources.push(crate::region::close(&mut l, zone).ok()?);
        loops.push(l);
    }
    let loops = loops.as_slice();
    let rooms: Vec<Room> = loops.iter().map(|l| Room::of(&l.segments)).collect();
    let touches = touches(loops, &rooms, zone)?;
    let places = Places::of(places(loops, &touches, &rooms, zone));
    if places.all.is_empty() {
        return None;
    }
    let mut out = Vec::with_capacity(loops.len());
    let mut from = Vec::with_capacity(loops.len());
    for (l, given) in loops.iter().enumerate() {
        let (segments, of) = through(l, &given.segments, &places, zone);
        out.push(Pending { segments, ..*given });
        let source = sources.get(l).and_then(Option::as_ref);
        let of = of.into_iter();
        from.push(match source {
            Some(source) => of.map(|i| source.get(i).copied().unwrap_or(i)).collect(),
            None => of.collect(),
        });
    }
    Some(Met { loops: out, from })
}

/// Every pair of segments that touch away from a joint they share, least pair first.
/// `None` where that takes more than [`most`].
fn touches(loops: &[Pending], rooms: &[Room], zone: f64) -> Option<Vec<Touch>> {
    let mut all: Vec<(At, &Segment)> = Vec::new();
    let mut boxes: Vec<Extent2d> = Vec::new();
    for (l, given) in loops.iter().enumerate() {
        for (i, s) in given.segments.iter().enumerate() {
            // A segment with no box has a number out of range, which the region refuses.
            let b = s.bounds()?;
            let grow = Vec2::new(zone, zone);
            boxes.extend(Extent2d::hull([b.min() - grow, b.max() + grow]));
            all.push(((l, i), s));
        }
    }
    if boxes.len() != all.len() {
        return None;
    }
    let mut left = most(all.len());
    // perf: the region goes through the same pairs of boxes in its contact test
    let mut pairs = BoxTree::new(&boxes)
        .self_pairs_until(0.0, || {
            left = left.checked_sub(1).ok_or(())?;
            Ok::<(), ()>(())
        })
        .ok()?;
    pairs.sort_unstable();
    let mut out = Vec::new();
    for (i, j) in pairs {
        let (Some(&(p, a)), Some(&(q, b))) = (all.get(i), all.get(j)) else {
            continue;
        };
        let own = loops.get(p.0).filter(|_| p.0 == q.0);
        if own.is_some_and(|l| next(&l.segments, p.1, q.1, zone)) {
            continue;
        }
        // a circle's start is none: it can be moved to another touch
        let vertex = |s: &Segment, p: Point2| {
            !matches!(s, Segment::Circle { .. }) && (s.start() == p || s.end() == p)
        };
        // where each has a vertex at the one point the loops are drawn as a region holds them
        let drawn = |on: &[Point2; 2]| on[0] == on[1] && vertex(a, on[0]) && vertex(b, on[1]);
        let (Some(m), Some(n)) = (rooms.get(p.0), rooms.get(q.0)) else {
            continue;
        };
        let on = pair(a, b, m.least(*n).gap, zone, &mut left).into_iter();
        let on = on.filter(|on| !drawn(on));
        out.extend(on.map(|on| Touch { at: [p, q], on }));
        if left == 0 {
            return None;
        }
    }
    Some(out)
}

/// The most steps the touches of `segments` segments are looked for with: a step of the search
/// for pairs of boxes that meet, such a pair, or a stretch of a curve. A plate of holes has a few
/// for each segment; the first term leaves small drawings every pair of theirs.
const fn most(segments: usize) -> usize {
    (1 << 16) + 64 * segments
}

/// Whether nothing longer than `zone` stands between segments `i < j` of a loop, one way round it
/// or the other: they meet at their joint, or at the short pieces it is drawn with.
fn next(segments: &[Segment], i: usize, j: usize, zone: f64) -> bool {
    let short = |s: &Segment| s.length_bound() <= zone;
    let between = segments.get(i + 1..j).unwrap_or_default();
    let mut round = segments.iter().skip(j + 1).chain(segments.iter().take(i));
    between.iter().all(short) || round.all(short)
}

/// What a loop leaves for rounding. Two loops that touch have the lesser of each.
#[derive(Clone, Copy)]
struct Room {
    /// The largest gap that is a touch: the rounding of numbers the size of the loop's width,
    /// `gamma(16)` of it. The width is four times the area over the length round the loop, a
    /// circle's diameter and near twice a long strip's. It is the same wherever the loop lies,
    /// wherever a circle starts and however a straight side is split.
    gap: f64,
    /// The most a straight side may be bent by the point written into it: `gamma(32)` of the
    /// loop's area.
    area: f64,
    /// The length round the loop.
    round: f64,
}

impl Room {
    fn of(segments: &[Segment]) -> Self {
        let area = crate::winding::signed_area(segments).0.abs();
        let round: f64 = segments.iter().map(Segment::length_bound).sum();
        let gap = gamma(16) * 4.0 * area / round;
        Self {
            gap: if gap.is_finite() { gap } else { 0.0 },
            area: gamma(32) * area,
            round,
        }
    }

    const fn least(self, o: Self) -> Self {
        Self {
            gap: self.gap.min(o.gap),
            area: self.area.min(o.area),
            round: self.round.min(o.round),
        }
    }
}

/// How far `s` is from `p`, on the numbers stored ([`crate::touch_gap`]), and its direction there.
/// `None` past an end of `s`.
fn apart(s: &Segment, p: Point2) -> Option<(f64, Vec2)> {
    if let Segment::Circle { centre, .. } = *s {
        let v = p - centre;
        let gap = Round::of(s)?.to_point(Twofold2::between(centre, p));
        return Some((gap, Vec2::new(-v.y, v.x)));
    }
    // about `p`, to find where on `s` it is; the gap is read from `s` itself
    let here = s.translated(Point2::ORIGIN - p);
    let t = here
        .closest_param(Point2::ORIGIN)
        .filter(|&t| t > 0.0 && t < 1.0)?;
    let along = here.derivative_at(t);
    let gap = match *s {
        Segment::Line { start, end } => touch_gap::line_to_point([start, end], p),
        Segment::Arc { centre, .. } => Round::of(s)?.to_point(Twofold2::between(centre, p)),
        _ => touch_gap::across(along, touch_gap::at(s, t, p)?),
    };
    Some((gap, along))
}

/// Whether `s` goes through `p` by no more than `most`. Past an end of `s`, only where `p` is that
/// end.
fn holds(s: &Segment, p: Point2, most: f64) -> bool {
    [s.start(), s.end()].contains(&p) || apart(s, p).is_some_and(|(gap, _)| gap <= most)
}

/// Whether the end of `s` that is within `zone` of `p` can be `p` instead and leave `s` where it is:
/// `p` is off its line or its circle by no more than `room` has for a touch, before the end or past
/// it, and bends a line by no more than it has for a point written. Of another curve, whether the end
/// is that near.
fn slides(s: &Segment, p: Point2, zone: f64, room: Room) -> bool {
    let near = |most: f64| [s.start(), s.end()].iter().any(|q| q.distance(p) <= most);
    if !near(zone) || s.length_bound() <= zone {
        return false;
    }
    match *s {
        Segment::Line { start, end } => {
            let side = [start, end];
            touch_gap::line_to_point(side, p) <= room.gap && touch_gap::bend(side, p) <= room.area
        }
        Segment::Arc { centre, .. } => {
            Round::of(s).is_some_and(|r| r.to_point(Twofold2::between(centre, p)) <= room.gap)
        }
        _ => near(room.gap),
    }
}

/// Whether the computed point `p` can be written into the curve `s`: off it by no more than a touch
/// is and what its own two doubles leave across `s`, and, for a curve longer than the loop `room`
/// is of, by as much less, so that the length is no lever.
fn takes(s: &Segment, p: Point2, room: Room) -> bool {
    let Some((gap, along)) = apart(s, p) else {
        return false;
    };
    let l = along.length();
    let written = gamma(2) * (along.y.abs() * p.x.abs() + along.x.abs() * p.y.abs()) / l;
    let longer = (s.length_bound() / room.round).max(1.0);
    l > 0.0 && gap * longer <= room.gap + written
}

/// The computed point `p` as it is written into every one of `through`: itself where that bends no
/// straight side, else of it and the doubles near it the one that bends them least, first among
/// those `starts` holds for (every circle on its own there can start at them). `None` where a
/// side would still be bent by more than `room` has, or a curve does not take the point.
///
/// The doubles are gone through nearest first and then by `(y, x)`, whichever way the sides run.
/// Along a side they are as good as `p`: a curve that touches it leaves it with the square of a
/// step.
fn written(
    p: Point2,
    through: &[&Segment],
    (room, zone): (Room, f64),
    starts: impl Fn(Point2) -> bool,
) -> Option<Point2> {
    let bent = |p: Point2| -> f64 {
        let sides = through.iter().filter_map(|s| match **s {
            Segment::Line { start, end } => Some(touch_gap::bend([start, end], p)),
            _ => None,
        });
        sides.sum()
    };
    let takes = |p: Point2| {
        through.iter().all(|s| match s {
            // its bend is judged, and here only that the point is between its ends
            Segment::Line { .. } => apart(s, p).is_some() || slides(s, p, zone, room),
            _ => takes(s, p, room) || slides(s, p, zone, room),
        })
    };
    if bent(p) == 0.0 {
        return takes(p).then_some(p);
    }
    let step = |v: f64, k: i32| {
        (0..k.abs()).fold(v, |v, _| if k < 0 { v.next_down() } else { v.next_up() })
    };
    let mut near: Vec<(i32, i32)> = (-REACH..=REACH)
        .flat_map(|j| (-REACH..=REACH).map(move |i| (j, i)))
        .collect();
    near.sort_by_key(|&(j, i)| i.abs().max(j.abs()));
    let mut best: Option<((bool, f64), Point2)> = None;
    for (j, i) in near {
        let q = Point2::new(step(p.x, i), step(p.y, j));
        let bend = bent(q);
        if bend > room.area || !takes(q) {
            continue;
        }
        let key = (!starts(q), bend);
        if best.is_none_or(|(b, _)| key < b) {
            best = Some((key, q));
        }
    }
    best.map(|(_, q)| q)
}

/// How many doubles to either side of a computed one [`written`] looks at.
const REACH: i32 = 4;

/// The point `by` from `from` towards `to` (away from it, for a `by` below zero).
fn towards(from: Point2, to: Point2, by: f64) -> Option<Point2> {
    let v = to - from;
    let l = v.length();
    (l > 0.0).then(|| from + v * (by / l))
}

/// The centre and the radius of an arc or a circle.
fn round(s: &Segment) -> Option<(Point2, f64)> {
    match *s {
        Segment::Arc { centre, start, .. } => Some((centre, centre.distance(start))),
        Segment::Circle { centre, radius, .. } => Some((centre, radius)),
        _ => None,
    }
}

/// The point of `s` nearest `p`. A circle's does not hang on where it starts.
fn near(s: &Segment, p: Point2) -> Option<Point2> {
    match *s {
        Segment::Circle { centre, radius, .. } => towards(centre, p, radius),
        _ => s.closest_param(p).map(|t| s.points().point(t)),
    }
}

/// Where `a` and `b` touch, their gap at most `most`: the point on each. What is looked at is taken
/// from `left`.
fn pair(a: &Segment, b: &Segment, most: f64, zone: f64, left: &mut usize) -> Vec<[Point2; 2]> {
    // Beside a piece's end the curves can meet where the piece has ended: its end is then the
    // place's vertex, and looked at as one.
    let on = |s: &Segment, p: Point2| near(s, p).is_some_and(|q| q.distance(p) < zone);
    let mut out = beside(a, b, most, zone, left);
    out.retain(|&[p, q]| on(a, p) && on(b, q));
    let ends = |s: &Segment| {
        let own = !matches!(s, Segment::Circle { .. });
        [s.start(), s.end()].into_iter().filter(move |_| own)
    };
    let on = |s: &Segment, p: Point2| holds(s, p, most);
    out.extend(ends(a).filter(|&p| on(b, p)).map(|p| [p, p]));
    out.extend(ends(b).filter(|&q| on(a, q)).map(|q| [q, q]));
    out
}

/// Where the curves `a` and `b` are pieces of touch side by side, their gap at most `most`: the
/// point on each, the same two whichever is given first.
fn beside(a: &Segment, b: &Segment, most: f64, zone: f64, left: &mut usize) -> Vec<[Point2; 2]> {
    let turned = |v: Vec<[Point2; 2]>| v.into_iter().map(|[p, q]| [q, p]).collect();
    if a.is_general() {
        // Where the gap is stationary is found on the two moved to the curve's own start. What it
        // is there is read from the curve as stored.
        let by = Point2::ORIGIN - a.start();
        let found = crate::touch_split::beside(&a.translated(by), &b.translated(by), zone, left);
        let point = |t: f64| {
            let (o, gap) = match *b {
                Segment::Line { start, end } => {
                    let v = touch_gap::at(a, t, start)?;
                    (start, touch_gap::line_to([start, end], v))
                }
                Segment::Arc { centre, .. } | Segment::Circle { centre, .. } => {
                    let v = touch_gap::at(a, t, centre)?;
                    (centre, Round::of(b)?.to_point(v))
                }
                _ => return None,
            };
            let p = touch_gap::at(a, t, o)?.from(o);
            (gap <= most).then_some([p, p])
        };
        return found.into_iter().filter_map(point).collect();
    }
    if b.is_general() {
        return turned(beside(b, a, most, zone, left));
    }
    let found = match (round(a), round(b), Round::of(a), Round::of(b)) {
        (None, Some((c, r)), _, Some(o)) => {
            let line = [a.start(), a.end()];
            (o.to_line(line) <= most)
                .then(|| touch_gap::foot(line, c))
                .and_then(|foot| Some([foot, towards(c, foot, r)?]))
        }
        (Some(_), None, ..) => return turned(beside(b, a, most, zone, left)),
        (Some((c, r)), Some((d, q)), Some(m), Some(o)) => {
            // inside, the smaller's point is away from the larger's centre
            let on = |outside: bool| {
                let by = |own: f64, other: f64| if outside || own > other { own } else { -own };
                Some([towards(c, d, by(r, q))?, towards(d, c, by(q, r))?])
            };
            m.to_round(o)
                .filter(|&(gap, _)| gap <= most)
                .and_then(|(_, outside)| on(outside))
        }
        _ => None,
    };
    found.into_iter().collect()
}

/// A place where segments touch: its one point, and the segments through it.
struct Place {
    at: Point2,
    through: Vec<At>,
}

/// The places of a drawing, and those each segment goes through.
struct Places {
    all: Vec<Place>,
    of: BTreeMap<At, Vec<usize>>,
}

impl Places {
    fn of(all: Vec<Place>) -> Self {
        let mut of: BTreeMap<At, Vec<usize>> = BTreeMap::new();
        for (k, place) in all.iter().enumerate() {
            for &at in &place.through {
                of.entry(at).or_default().push(k);
            }
        }
        Self { all, of }
    }

    /// The points of the places segment `at` goes through.
    fn on(&self, at: At) -> impl Iterator<Item = Point2> + '_ {
        let of = self.of.get(&at).into_iter().flatten();
        of.filter_map(|&k| self.all.get(k)).map(|q| q.at)
    }
}

/// The touches that are at one place, each place with its point ([module](self)).
///
/// They are gathered by the cells, a resolution wide, that their points lie in: those in one cell
/// or in two that meet are one place. Two real places are never that near, as the region asks more
/// than that between two joints, and one gathered from such two is left out.
fn places(loops: &[Pending], touches: &[Touch], rooms: &[Room], zone: f64) -> Vec<Place> {
    let segment = |(l, i): At| loops.get(l).and_then(|l| l.segments.get(i));
    #[allow(clippy::cast_possible_truncation, reason = "at most 1e9 over 1e-7")]
    let cell = |p: Point2| ((p.x / zone).floor() as i64, (p.y / zone).floor() as i64);
    // perf: nine looks into the cells for each point, whatever else is in the drawing
    let mut parent: Vec<usize> = (0..touches.len()).collect();
    let mut cells: BTreeMap<(i64, i64), usize> = BTreeMap::new();
    for (k, t) in touches.iter().enumerate() {
        for (x, y) in t.on.map(cell) {
            for dx in -1..=1 {
                for dy in -1..=1 {
                    if let Some(&other) = cells.get(&(x + dx, y + dy)) {
                        join(&mut parent, other, k);
                    }
                }
            }
            cells.entry((x, y)).or_insert(k);
        }
    }
    groups(&mut parent, touches.iter().enumerate())
        .into_iter()
        .filter_map(|here| {
            let mut through: Vec<At> = here.iter().flat_map(|t| t.at).collect();
            through.sort_unstable();
            through.dedup();
            let lone = |(l, _): At| {
                let one = loops.get(l).map(|l| l.segments.as_slice());
                matches!(one, Some([Segment::Circle { .. }]))
            };
            // perf: each point once, as all of them are held against every segment here
            let once = |mut of: Vec<Point2>| {
                of.sort_by(|a, b| a.value_cmp(*b));
                of.dedup();
                of
            };
            let found = once(here.iter().flat_map(|t| t.on).collect());
            let vertices: Vec<Point2> = through
                .iter()
                .filter(|&&at| !lone(at))
                .filter_map(|&at| segment(at))
                .flat_map(|s| [s.start(), s.end()])
                .filter(|p| found.iter().any(|q| q.distance(*p) < zone))
                .collect();
            let vertices = once(vertices);
            let least = |of: &[Point2]| {
                let of = of.iter().copied();
                of.min_by(|a, b| a.value_cmp(*b))
            };
            // a point found on one circle can be a bit off another, which then cannot start there
            let starts = |p: &Point2| {
                let alone = through.iter().filter(|&&at| lone(at));
                alone.filter_map(|&at| segment(at)).all(|s| match *s {
                    Segment::Circle {
                        centre,
                        radius,
                        sense,
                        ..
                    } => starting_at(centre, radius, *p, sense).is_some(),
                    _ => true,
                })
            };
            let room = through.iter().filter_map(|&(l, _)| rooms.get(l)).copied();
            let room = room.reduce(Room::least)?;
            let held = if vertices.is_empty() {
                through.clone()
            } else {
                with_neighbours(loops, &through, &found, zone)
            };
            let held: Vec<&Segment> = held.iter().filter_map(|&at| segment(at)).collect();
            // A vertex the drawing has is the point as it is given: its gap has passed as a touch.
            // Of more than one it is the first that every side has where it is: the other joints
            // slide to it along their sides. So they do to a point computed, where a joint only lies
            // beside the touch.
            let has = |p: &Point2| {
                let has = |s: &&Segment| holds(s, *p, room.gap) || slides(s, *p, zone, room);
                held.iter().all(has)
            };
            let on: Vec<Point2> = vertices.iter().copied().filter(has).collect();
            if let Some(at) = least(&on) {
                return Some(Place { at, through });
            }
            let whole: Vec<Point2> = found.iter().copied().filter(starts).collect();
            let at = least(&whole).or_else(|| least(&found))?;
            let at = written(at, &held, (room, zone), |p| starts(&p))?;
            Some(Place { at, through })
        })
        .collect()
}

/// `through` and the segments that share a joint within `zone` of one of `found` with one of them: a
/// joint that is moved moves them too.
fn with_neighbours(loops: &[Pending], through: &[At], found: &[Point2], zone: f64) -> Vec<At> {
    let here = |p: Point2| found.iter().any(|q| q.distance(p) < zone);
    let mut out = through.to_vec();
    for &(l, i) in through {
        let Some(segments) = loops.get(l).map(|l| &l.segments) else {
            continue;
        };
        let n = segments.len();
        if segments.get(i).is_some_and(|s| here(s.start())) {
            out.push((l, (i + n - 1) % n));
        }
        if segments.get(i).is_some_and(|s| here(s.end())) {
            out.push((l, (i + 1) % n));
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Loop `l`'s `segments` with a vertex at each of `places` they go through, and the segment
/// each piece is of.
fn through(
    l: usize,
    segments: &[Segment],
    places: &Places,
    zone: f64,
) -> (Vec<Segment>, Vec<usize>) {
    // a joint of the loop near a place is that place, whichever of its two segments it names
    let joint = |p: Point2, k: usize| places.on((l, k)).find(|q| q.distance(p) < zone);
    let n = segments.len();
    let (mut out, mut from) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for (i, s) in segments.iter().enumerate() {
        let on = places.on((l, i));
        if n == 1 && matches!(s, Segment::Circle { .. }) {
            let pieces = circle(s, on.collect());
            from.extend(pieces.iter().map(|_| i));
            out.extend(pieces);
            continue;
        }
        let ends = [
            joint(s.start(), i).or_else(|| joint(s.start(), (i + n - 1) % n)),
            joint(s.end(), i).or_else(|| joint(s.end(), (i + 1) % n)),
        ];
        let ends = [
            ends[0].unwrap_or_else(|| s.start()),
            ends[1].unwrap_or_else(|| s.end()),
        ];
        let mut cuts: Vec<(f64, Point2)> = on
            .filter(|q| !ends.contains(q))
            .filter_map(|q| Some((s.closest_param(q)?, q)))
            .filter(|&(t, _)| t > 0.0 && t < 1.0)
            .collect();
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        if cuts.is_empty() && ends == [s.start(), s.end()] {
            out.push(*s);
            from.push(i);
            continue;
        }
        let (mut t0, mut p0) = (0.0, ends[0]);
        for (t1, p1) in cuts.into_iter().chain([(1.0, ends[1])]) {
            let Some(piece) = s.part(t0, t1) else {
                continue;
            };
            let moved = piece.moved_to([p0, p1]);
            out.extend(moved.segments().iter().copied());
            from.extend(moved.segments().iter().map(|_| i));
            (t0, p0) = (t1, p1);
        }
    }
    (out, from)
}

/// The circle `s`, a loop on its own, through the points `at` ([module](self)).
fn circle(s: &Segment, at: Vec<Point2>) -> Vec<Segment> {
    let &Segment::Circle {
        centre,
        radius,
        sense,
        ..
    } = s
    else {
        return vec![*s];
    };
    let mut at: Vec<(f64, Point2)> = at
        .into_iter()
        .filter_map(|p| Some((s.closest_param(p)?, p)))
        .collect();
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    match at.as_slice() {
        [] => vec![*s],
        &[(_, p)] if s.start() == p => vec![*s],
        &[(_, p)] => {
            if let Some(whole) = starting_at(centre, radius, p, sense) {
                return vec![whole];
            }
            // the point across it, which a direction and a radius give
            let across = centre + (centre - p) * (radius / centre.distance(p));
            vec![
                Segment::arc(centre, p, across, sense),
                Segment::arc(centre, across, p, sense),
            ]
        }
        many => many
            .iter()
            .zip(many.iter().cycle().skip(1))
            .map(|(a, b)| Segment::arc(centre, a.1, b.1, sense))
            .collect(),
    }
}

/// The whole circle that starts at `p` to the last bit. The direction to `p` can give a start a
/// bit beside it; the directions to the points a few bits away are tried then.
fn starting_at(
    centre: Point2,
    radius: f64,
    p: Point2,
    sense: scx_num::frame::Sense,
) -> Option<Segment> {
    let steps = [0.0, 1.0, -1.0, 2.0, -2.0].map(|k| k * 0.25 * f64::EPSILON);
    let size = p.x.abs().max(p.y.abs()).max(radius);
    steps
        .iter()
        .flat_map(|dy| steps.iter().map(move |dx| Vec2::new(*dx, *dy)))
        .filter_map(|d| Segment::circle_seamed_at(centre, radius, p + d * size, sense))
        .find(|c| c.start() == p)
}
