// Written for solidcorex. Apache-2.0.
//! Closed loops and regions: an outer loop with holes, validated once when built; and
//! polycurves, the segments of one open or closed run end to end ([`Polycurve`]), validated as a
//! loop is.

use core::convert::Infallible;
use std::collections::BTreeMap;

use scx_algo::box_tree::BoxTree;
use scx_num::certified::Verdict;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::cert::{IP, Iv, at_least, greater, shorter};
use crate::contact::{Contact, Shape, Zone, contact, joint_reach, point_apart, point_clear};
use crate::error::{Degenerate, LoopId, PlanarError, SegmentRef};
use crate::segment::{Moved, Segment};
use crate::sources::SourceMap;
use crate::winding::{orientation, signed_area, winding, winding_paid};

mod one_circle;

/// A closed loop: each segment ends exactly where the next (cyclically) starts.
#[derive(Debug, Clone, PartialEq)]
pub struct Loop {
    segments: Vec<Segment>,
    sources: SourceMap,
}

impl Loop {
    /// Its segments in order.
    #[must_use]
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// Which segment given each of its segments came from, and whether the region turned it.
    #[must_use]
    pub const fn sources(&self) -> &SourceMap {
        &self.sources
    }

    /// The area it encloses, positive when counter-clockwise.
    #[must_use]
    pub fn signed_area(&self) -> f64 {
        signed_area(&self.segments).0
    }

    /// [`Loop::signed_area`] with a bound on its rounding: the true signed area lies within
    /// the bound of the value.
    #[must_use]
    pub fn signed_area_bounded(&self) -> (f64, f64) {
        signed_area(&self.segments)
    }

    /// `samples_per_segment` points sampled uniformly along each segment (`k / n` for
    /// `k in 0..samples_per_segment`), in loop order, each made as it is asked for. Empty when
    /// `samples_per_segment == 0`.
    pub fn sample(&self, samples_per_segment: usize) -> impl Iterator<Item = Point2> + '_ {
        let denom = samples_per_segment as f64;
        self.segments
            .iter()
            .flat_map(move |s| (0..samples_per_segment).map(move |k| s.point_at(k as f64 / denom)))
    }
}

/// Where a point lies against a region.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Place {
    /// Inside the outer loop and outside every hole, more than the resolution from each.
    Inside,
    /// Outside the outer loop or inside a hole, more than the resolution from each.
    Outside,
    /// Not proved more than the resolution from the boundary.
    Boundary,
}

/// An end of a line as [`Region::holds_lines`] holds it: where, its name, and whether it is
/// a joint of the loops.
#[derive(Clone, Copy)]
pub(crate) struct End {
    pub(crate) at: Point2,
    pub(crate) name: u32,
    pub(crate) joint: bool,
}

/// The distances asked between two calls of `pay` in [`held_ends`], and how many are one unit.
const NEAR: usize = 1024;
const NEAR_UNIT: u64 = 64;
/// The pairs held against each other between two calls of `pay` in [`Region::holds_ends`], a unit each.
const HELD: usize = 64;

/// The steps of a plain walk since `pay` was last asked: it is at each [`NEAR`] of them, one unit for
/// [`NEAR_UNIT`]. Kept from one walk to the next, so many short ones are asked for as one long one.
#[derive(Default)]
pub(crate) struct Pace(usize);

impl Pace {
    /// One step more.
    ///
    /// # Errors
    ///
    /// `pay`'s.
    pub(crate) fn step<E>(&mut self, pay: &mut impl FnMut(u64) -> Result<(), E>) -> Result<(), E> {
        self.0 += 1;
        if self.0 < NEAR {
            return Ok(());
        }
        self.0 = 0;
        pay(NEAR as u64 / NEAR_UNIT)
    }
}

/// The ends of `lines` as [`Region::holds_lines`] holds them beside the region's segments
/// `loops`, whatever order the lines are given in. The ends of one name that lie within `res` of
/// each other, or through others of that name, are one: held at the loops' joint where one of them
/// is on it, else at the least of their points, by x and then y. `None` where that is not one
/// place: an end near two joints, or one further than `res` from where it would be held.
///
/// Each end is held against each joint, and against the others of its name once.
///
/// # Errors
///
/// `pay`'s, asked before each [`NEAR`] distances.
pub(crate) fn held_ends<E>(
    loops: &[Segment],
    lines: &[InnerLine],
    res: f64,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<Vec<[End; 2]>>, E> {
    /// An end as given: where, the loops' joint it is on, and its place among the ends.
    type Given = (Point2, Option<Point2>, usize);
    let near = |a: Point2, b: Point2| a.distance(b) <= res;
    let mut names: BTreeMap<u32, Vec<Given>> = BTreeMap::new();
    let ends = lines.iter().flat_map(|l| {
        let ([a, b], [m, n], [p, q]) = (l.ends, l.names, l.on_loop);
        [(a, m, p), (b, n, q)]
    });
    for (i, (at, name, on_loop)) in ends.enumerate() {
        let mut joint: Option<Point2> = None;
        for some in loops.chunks(NEAR).filter(|_| on_loop) {
            pay(2 * some.len() as u64 / NEAR_UNIT)?;
            for p in some.iter().flat_map(|s| [s.start(), s.end()]) {
                if near(p, at) && *joint.get_or_insert(p) != p {
                    return Ok(None);
                }
            }
        }
        names.entry(name).or_default().push((at, joint, i));
    }
    let mut held: Vec<Option<End>> = vec![None; 2 * lines.len()];
    for (name, mut left) in names {
        while let Some(first) = left.pop() {
            // all that hang together with it, each asked once what is near it
            let mut cluster = vec![first];
            let mut asked = 0;
            while let Some(&(from, ..)) = cluster.get(asked) {
                asked += 1;
                let mut rest = Vec::with_capacity(left.len());
                for some in left.chunks(NEAR) {
                    pay(some.len() as u64 / NEAR_UNIT)?;
                    for &o in some {
                        let to = if near(from, o.0) {
                            &mut cluster
                        } else {
                            &mut rest
                        };
                        to.push(o);
                    }
                }
                left = rest;
            }
            pay(cluster.len() as u64 / NEAR_UNIT)?;
            let least = |a: Point2, b: Point2| if a.value_cmp(b).is_gt() { b } else { a };
            let mut joints = cluster.iter().filter_map(|o| o.1);
            let at = match joints.next() {
                Some(j) if joints.all(|k| k == j) => j,
                Some(_) => return Ok(None),
                None => cluster.iter().map(|o| o.0).fold(first.0, least),
            };
            for (p, joint, i) in cluster {
                if !near(p, at) {
                    return Ok(None);
                }
                if let Some(end) = held.get_mut(i) {
                    let joint = joint.is_some();
                    *end = Some(End { at, name, joint });
                }
            }
        }
    }
    let two = |two: &[Option<End>]| match *two {
        [Some(a), Some(b)] => Some([a, b]),
        _ => None,
    };
    Ok(held.chunks(2).map(two).collect())
}

/// A straight line drawn inside a region ([`Region::holds_lines`]), bounding nothing. It may
/// stand for several traces of one line, each a straight line itself.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InnerLine {
    /// Its ends.
    pub ends: [Point2; 2],
    /// A name for each end: two lines with an end of one name at one place share it.
    pub names: [u32; 2],
    /// Whether the end is a joint of the region's loops. One that only comes near a loop is
    /// not.
    pub on_loop: [bool; 2],
    /// How far an end of any trace it stands for lies from its own, at most: so no point of
    /// one is further from the line. 0 for a line drawn once.
    pub spread: f64,
}

/// A planar region: one outer loop, counter-clockwise, and holes inside it, clockwise;
/// no two segments cross or come closer than the resolution away from a shared joint, and no
/// hole lies in another. A region built by [`Region::with_pinches`] may have loops that
/// meet at single points, its [`pinches`](Region::pinches); one built by [`Region::new`]
/// has none.
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    outer: Loop,
    holes: Vec<Loop>,
    resolution: Resolution,
    holes_reversed: Vec<bool>,
    pinches: Vec<Point2>,
    /// Per pinch, the rays of the region's loops (as oriented) counter-clockwise round it.
    rays: Vec<Vec<crate::pinch::Ray>>,
    /// The pairs told apart by the rounding of their coordinates alone ([`Region::stands_in`]).
    rounded: Vec<Rounded>,
}

/// Two segments no farther than the resolution apart, taken as two places as the rounding of the numbers they are
/// drawn in says no better ([`Walls::Kept`]).
#[derive(Debug, Clone, PartialEq)]
struct Rounded {
    pair: [Segment; 2],
    joints: Vec<Point2>,
    /// They are the two sides of one loop ([`sliver`]).
    sliver: bool,
    /// As given.
    named: [SegmentRef; 2],
}

/// A region with lobes ([`Region::parts`], for [`Region::drawn`]): the region of the outer
/// loop and the holes inside it, and the loops given as holes that lie outside the outer
/// loop instead, each touching the rest only at pinches. A lobe bounds a region of its own
/// joined to the first at those points.
pub(crate) struct Parts {
    /// The outer loop and the holes inside it, with the pinches where two of them meet.
    pub(crate) region: Region,
    /// Each lobe: its index among the holes given, its loop counter-clockwise.
    pub(crate) lobes: Vec<(usize, Loop)>,
    /// The pinches where a lobe meets another loop, each with the rays of every loop
    /// counter-clockwise round it: the region's loops numbered as in it (the outer loop 0,
    /// hole `k` at `1 + k`), then the lobes in order.
    pub(crate) joints: Vec<(Point2, Vec<crate::pinch::Ray>)>,
}

/// How many entries one unit of work goes through, where they are only looked at.
pub(crate) const ENTRIES: usize = 64;

/// The units of work that going through `entries` once is.
pub(crate) const fn scan(entries: usize) -> u64 {
    entries.div_ceil(ENTRIES) as u64
}

/// Why no region was built where the work is paid for ([`Region::paid`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Halt<E> {
    /// The loops bound none.
    Refused(PlanarError),
    /// The next step was not granted.
    Ended(E),
}

impl<E> From<PlanarError> for Halt<E> {
    fn from(e: PlanarError) -> Self {
        Self::Refused(e)
    }
}

/// What was built where every step is granted.
fn granted<T>(built: Result<T, Halt<Infallible>>) -> Result<T, PlanarError> {
    built.map_err(|halt| match halt {
        Halt::Refused(e) => e,
        Halt::Ended(never) => match never {},
    })
}

/// A loop being checked: its id and its segments, and whether it is an open chain (no joint
/// from its last segment back to its first).
pub(crate) struct Pending {
    pub(crate) id: LoopId,
    pub(crate) segments: Vec<Segment>,
    pub(crate) open: bool,
}

/// `e`, naming each segment of `loops` as it was given.
fn as_given(e: PlanarError, loops: &[Pending], from: &[Option<Vec<usize>>]) -> PlanarError {
    if from.iter().all(Option::is_none) {
        return e;
    }
    e.renamed(|at| {
        let l = loops.iter().position(|l| l.id == at.in_loop);
        let from = l.and_then(|l| from.get(l)).and_then(Option::as_ref);
        let segment = from.and_then(|f| f.get(at.segment));
        SegmentRef {
            segment: segment.copied().unwrap_or(at.segment),
            ..at
        }
    })
}

/// A chain of segments end to end, open or closed, validated as [`Region::new`] validates a
/// loop: the profile of an open (uncapped) extrusion, whose walls make a sheet. Its segments
/// keep the order and direction they were given ([`Polycurve::sources`] where one was split).
#[derive(Debug, Clone, PartialEq)]
pub struct Polycurve {
    segments: Vec<Segment>,
    sources: SourceMap,
    closed: bool,
    resolution: Resolution,
}

impl Polycurve {
    /// The chain of `segments`, in order, at resolution `res`. It is closed when its last
    /// segment is proved to end within `res` of where its first starts (a whole circle is
    /// closed), else open.
    ///
    /// The checks are [`Region::new`]'s on one loop, in its order, with the joints of an
    /// open chain those between consecutive segments only: finite coordinates in range, not
    /// empty, a whole circle alone; each joint within `res`, then made exact
    /// ([`PlanarError::Open`] names a joint that misses); a general segment proved a line or
    /// an arc taken as one; no degenerate segment; no two segments crossing or touching
    /// away from a shared joint (an open chain's end within the resolution of another
    /// segment touches it; a closed pair thinner than the resolution touches itself).
    ///
    /// A cubic or Bézier whose tangent turns a half turn or more (a spline that leaves its first
    /// end square to an axis and comes back square to it) is held in halves that turn less, as
    /// [`Region::drawn`] holds it: pieces of the one segment given ([`Polycurve::sources`]), so
    /// a curve that crosses itself is found between them, and it still sweeps one wall. A cubic's
    /// own crossing is asked before, of the whole curve: between its halves a small loop is not
    /// found (issue #738).
    ///
    /// # Errors
    ///
    /// [`PlanarError::NotFinite`], [`PlanarError::OutOfRange`], [`PlanarError::Empty`],
    /// [`PlanarError::CircleWithOthers`], [`PlanarError::Open`],
    /// [`PlanarError::Degenerate`], [`PlanarError::Crossing`], [`PlanarError::Touching`],
    /// each with the loop [`LoopId::Outer`].
    pub fn new(segments: Vec<Segment>, res: Resolution) -> Result<Self, PlanarError> {
        let r = res.zone().mm();
        let mut l = Pending {
            id: LoopId::Outer,
            segments,
            open: false,
        };
        check_numbers(&l, true)?;
        l.open = match (l.segments.first(), l.segments.last()) {
            (Some(Segment::Circle { .. }), _) => false,
            (Some(first), Some(last)) => {
                let gap2 = IP::exact(last.end()).sub(IP::exact(first.start())).norm2();
                greater(gap2, Iv::exact(r).sq()) != Verdict::No
            }
            _ => true,
        };
        let mut from = close(&mut l, r)?;
        exact_forms(&mut l, r);
        let mut of = from
            .clone()
            .unwrap_or_else(|| (0..l.segments.len()).collect());
        let halved =
            crate::drawn::halve_turning(&mut l.segments, &mut of, r).map_err(|segment| {
                crate::drawn::touches_itself(SegmentRef {
                    in_loop: LoopId::Outer,
                    segment,
                })
            })?;
        if halved {
            from = Some(of);
        }
        let from = [from];
        let loops = [l];
        let [l] = &loops;
        check_degenerate(l, r)
            // A chain keeps no record of what the rounding of its numbers alone holds apart, so it takes nothing by it.
            .and_then(|()| worst_contact(contacts(&loops, r, Walls::Closed, &[])))
            .map_err(|e| as_given(e, &loops, &from))?;
        let ([l], [from]) = (loops, from);
        Ok(Self {
            sources: sources_of(l.segments.len(), from),
            segments: l.segments,
            closed: !l.open,
            resolution: res,
        })
    }

    /// Its segments in order, each joint exact.
    #[must_use]
    pub fn segments(&self) -> &[Segment] {
        &self.segments
    }

    /// Which segment given each of its segments came from.
    #[must_use]
    pub const fn sources(&self) -> &SourceMap {
        &self.sources
    }

    /// The chain, rebuilt from the segments `parent` holds, naming the segments given to `parent` as
    /// its own given ones ([`SourceMap::through`]).
    #[must_use]
    pub fn through(mut self, parent: &Self) -> Self {
        self.sources = self.sources.through(&parent.sources);
        self
    }

    /// The chain as if it were given the segments it holds.
    #[must_use]
    pub fn renumbered(mut self) -> Self {
        self.sources = SourceMap::as_given(self.segments.len());
        self
    }

    /// Whether its last segment ends where its first starts.
    #[must_use]
    pub const fn closed(&self) -> bool {
        self.closed
    }

    /// The area it encloses, positive when counter-clockwise, for a closed one (as
    /// [`Loop::signed_area`]); for an open one, the area between it and the chord back from
    /// its end to its start.
    #[must_use]
    pub fn signed_area(&self) -> f64 {
        signed_area(&self.segments).0
    }

    /// The resolution it was built at.
    #[must_use]
    pub const fn resolution(&self) -> Resolution {
        self.resolution
    }
}

impl Region {
    /// The region bounded by `outer` with `holes`, at resolution `res`.
    ///
    /// The checks run in this order, and the first that fails is the one cause returned:
    ///
    /// 1. every coordinate is finite ([`PlanarError::NotFinite`]) and in range
    ///    ([`PlanarError::OutOfRange`]), no loop is empty ([`PlanarError::Empty`]) and a
    ///    whole circle is alone in its loop ([`PlanarError::CircleWithOthers`]): closure
    ///    cannot be judged on a NaN, nor between a circle and another segment;
    /// 2. every loop closes ([`PlanarError::Open`]): each segment ends within `res` of
    ///    where the next starts, the outer loop first, then the holes, the first joint
    ///    first. The joints are then made exact: each segment's end becomes the next
    ///    segment's start, and an ellipse arc that would miss it and has no single rational
    ///    form is split ([`Segment::moved_to`]; [`Loop::sources`] says which segment given each
    ///    piece came from, and errors name that segment). A cubic or ellipse arc proved a line or a circular arc within
    ///    `res` is then that line or arc ([`Segment::exact_form`]), its ends kept;
    /// 3. no segment is degenerate ([`PlanarError::Degenerate`]). A line exactly as long
    ///    as the resolution is kept, also where the rounding of its coordinates leaves it a
    ///    hair shorter;
    /// 4. no two segments cross ([`PlanarError::Crossing`]) or touch
    ///    ([`PlanarError::Touching`]), within or between loops: a crossing anywhere is
    ///    reported before a touch, each as the least pair by loop and index. A loop of two
    ///    lines or arcs that lies within `res` of itself along its whole length (an arc and
    ///    its chord thinner than `res`) touches itself. Exactly `res` apart they do not touch (Brett's
    ///    D190), nor by less where the rounding of their coordinates along the separation says no better;
    /// 5. every hole is inside the outer loop ([`PlanarError::HoleOutside`]) and none is
    ///    inside another ([`PlanarError::HoleInHole`]), least index first;
    /// 6. each loop's orientation is decided by its signed area; the outer loop is made
    ///    counter-clockwise and the holes clockwise, reversing those given otherwise
    ///    ([`Region::outer_reversed`], [`Region::holes_reversed`]).
    pub fn new(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
    ) -> Result<Self, PlanarError> {
        Self::build(outer, holes, res, false)
    }

    /// [`Region::new`] for a caller that pays for its work: `go_on` is asked for every segment
    /// before anything is read of them, and as the pairs of segments that may touch are looked for
    /// and settled, a list that can grow as the square of the segments.
    ///
    /// # Errors
    ///
    /// The outer error is `go_on`'s, given as soon as it fails; the inner is as [`Region::new`]'s.
    pub fn new_until<E>(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
        mut go_on: impl FnMut() -> Result<(), E>,
    ) -> Result<Result<Self, PlanarError>, E> {
        for _ in outer.iter().chain(holes.iter().flatten()) {
            go_on()?;
        }
        let mut pay = |units: u64| (0..units).try_for_each(|_| go_on());
        match Self::paid(outer, holes, res, false, &mut pay) {
            Ok(region) => Ok(Ok(region)),
            Err(Halt::Refused(why)) => Ok(Err(why)),
            Err(Halt::Ended(e)) => Err(e),
        }
    }

    /// [`Region::new`], where loops may also meet at pinches (PF1656): a hole touching the
    /// outer loop, or another hole, at one point. A pinch is a point exactly where a segment
    /// of each of two or more loops starts, each loop passing it once (the pin's
    /// `join_touching_loops`, WR-405, joins such a hole into the loop it touches; here the
    /// loops stay apart and the point is recorded, [`Region::pinches`]).
    ///
    /// The checks are [`Region::new`]'s, with these differences ([`crate::pinch`]):
    ///
    /// - at step 4 two segments of different loops that both end at a pinch share it as a
    ///   joint, so they are proved apart everywhere past the joint's reach, as neighbours in a
    ///   loop are; every other pair is checked as before, so the pinch is the loops' only
    ///   contact. Then the loops' rays at each pinch are proved not to interleave round it
    ///   ([`PlanarError::Crossing`] where they are proved to, [`PlanarError::Touching`] where
    ///   the order is not decided: a ray that is an ellipse arc or a cubic, or one shorter
    ///   than the joint's reach);
    /// - at step 5 a loop is placed by a point of it that is not a pinch.
    ///
    /// # Errors
    ///
    /// As [`Region::new`].
    pub fn with_pinches(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
    ) -> Result<Self, PlanarError> {
        Self::build(outer, holes, res, true)
    }

    fn build(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
        pinched: bool,
    ) -> Result<Self, PlanarError> {
        Ok(Self::parts(outer, holes, res, Meet::made(pinched), &[])?.region)
    }

    /// [`Region::new`] (`pinched` false) or [`Region::with_pinches`] on work that is paid for:
    /// `pay` is asked for the units of each step before it is taken, and what it gives as an
    /// error ends the build there. A segment is a unit, and so is each pair of them whose boxes
    /// meet, once when it is found and once when it is checked; the rest goes through lists,
    /// [`ENTRIES`] to a unit.
    pub(crate) fn paid<E>(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
        pinched: bool,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Self, Halt<E>> {
        let how = (Meet::made(pinched), Walls::Kept);
        Ok(Self::parts_until(outer, holes, res, how, &[], pay)?.region)
    }

    /// The checks of [`Region::new`] or [`Region::with_pinches`], as `meet` has it, where hole
    /// `i` with `may_lobe[i]` may also lie outside the outer loop, a lobe ([`Parts`]): placed
    /// by a point of it that is not a pinch, outside the outer loop, with the outer loop
    /// outside it (a point of the outer loop that is not a pinch), and outside every other
    /// hole and lobe as a hole is. The contact, wedge and ring checks are over every loop,
    /// lobes included, so a lobe's only contact with the rest is at pinches, its wedge there
    /// clear of theirs.
    pub(crate) fn parts(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
        meet: Meet,
        may_lobe: &[bool],
    ) -> Result<Parts, PlanarError> {
        granted(Self::parts_until(
            outer,
            holes,
            res,
            (meet, Walls::Kept),
            may_lobe,
            &mut |_| Ok(()),
        ))
    }

    /// [`Region::parts`] as [`Region::paid`] pays for it, two segments exactly the resolution apart as
    /// `walls` has them.
    fn parts_until<E>(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
        how: (Meet, Walls),
        may_lobe: &[bool],
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Parts, Halt<E>> {
        let mut loops = pending(outer, holes);
        let r = res.zone().mm();
        for l in &loops {
            pay(scan(l.segments.len())).map_err(Halt::Ended)?;
            check_numbers(l, true)?;
        }
        let mut from = Vec::with_capacity(loops.len());
        for l in &mut loops {
            pay(scan(l.segments.len())).map_err(Halt::Ended)?;
            from.push(close(l, r)?);
            exact_forms(l, r);
        }
        match Self::checked(&loops, r, how, may_lobe, pay) {
            Ok(mut told) => {
                for r in &mut told.rounded {
                    let [a, b] = r.named;
                    if let PlanarError::Touching { a, b } =
                        as_given(PlanarError::Touching { a, b }, &loops, &from)
                    {
                        r.named = [a, b];
                    }
                }
                Self::assembled(loops, from, res, told, pay)
            }
            Err(Halt::Refused(e)) => Err(as_given(e, &loops, &from).into()),
            Err(ended) => Err(ended),
        }
    }

    /// The checks of [`Region::parts`] on loops closed exactly: their pinches, and which holes
    /// are lobes, and the pairs their rounding alone holds apart.
    fn checked<E>(
        loops: &[Pending],
        r: f64,
        (meet, walls): (Meet, Walls),
        may_lobe: &[bool],
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Told, Halt<E>> {
        for l in loops {
            pay(scan(l.segments.len())).map_err(Halt::Ended)?;
            check_degenerate(l, r)?;
        }
        let pinches = if meet != Meet::Nowhere {
            let segs: Vec<&[Segment]> = loops.iter().map(|l| l.segments.as_slice()).collect();
            crate::pinch::points(&segs)
        } else {
            Vec::new()
        };
        let mut rounded = Vec::new();
        let zones: &mut Zones<'_, E> = &mut |pair, _| Ok(walls.zones(r, pair));
        let found =
            contacts_noting(loops, r, zones, &pinches, pay, &mut rounded).map_err(Halt::Ended)?;
        worst_contact(found)?;
        if !pinches.is_empty() {
            let segs: Vec<(LoopId, &[Segment])> = loops
                .iter()
                .map(|l| (l.id, l.segments.as_slice()))
                .collect();
            crate::pinch::check_wedges(&segs, &pinches, r, meet == Meet::Drawn, pay)?;
            let plain: Vec<&[Segment]> = segs.iter().map(|(_, l)| *l).collect();
            if let Some(at) = crate::pinch::ring(&plain, &pinches, pay).map_err(Halt::Ended)? {
                // loops touching in a ring cut the region in two: no one face
                let through = |l: &Pending| {
                    l.segments
                        .iter()
                        .position(|s| s.start() == at)
                        .map(|segment| SegmentRef {
                            in_loop: l.id,
                            segment,
                        })
                };
                let mut refs = loops.iter().filter_map(through);
                if let (Some(a), Some(b)) = (refs.next(), refs.next()) {
                    return Err(PlanarError::Touching { a, b }.into());
                }
            }
        }
        let lobe = check_nesting(loops, &pinches, may_lobe, pay)?;
        Ok(Told {
            pinches,
            lobe,
            rounded,
        })
    }

    /// The parts of [`Region::parts`], from its checked loops, `from` the index each segment had
    /// where one of its loop was split.
    fn assembled<E>(
        loops: Vec<Pending>,
        from: Vec<Option<Vec<usize>>>,
        res: Resolution,
        told: Told,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Parts, Halt<E>> {
        let Told {
            pinches,
            lobe,
            rounded,
        } = told;
        let r = res.zone().mm();
        let all: usize = loops.iter().map(|l| l.segments.len()).sum();
        // Their turning senses, each point of theirs gone through.
        pay(scan(all)).map_err(Halt::Ended)?;
        let mut out = loops.into_iter().zip(from).map(|(l, from)| {
            let ccw = orientation(&l.segments).ok_or(PlanarError::Undecided { in_loop: l.id })?;
            let sources = sources_of(l.segments.len(), from);
            let whole = Loop {
                segments: l.segments,
                sources,
            };
            Ok::<_, PlanarError>((whole, ccw))
        });
        let (outer, outer_ccw) = out.next().ok_or(PlanarError::Empty {
            in_loop: LoopId::Outer,
        })??;
        let mut holes = Vec::new();
        let mut holes_reversed = Vec::new();
        let mut lobes = Vec::new();
        for (i, h) in out.enumerate() {
            let (h, ccw) = h?;
            if lobe.get(i).copied().unwrap_or(false) {
                lobes.push((i, oriented(h, ccw)));
            } else {
                holes.push(oriented(h, !ccw));
                holes_reversed.push(ccw);
            }
        }
        let outer = oriented(outer, outer_ccw);
        let starts = |l: &Loop, p: Point2| l.segments.iter().any(|s| s.start() == p);
        // the region's own pinches, where two of its loops meet; the joints, where a lobe
        // meets another loop
        let mut own: Vec<Point2> = Vec::new();
        for &p in &pinches {
            pay(scan(all)).map_err(Halt::Ended)?;
            let through = core::iter::once(&outer).chain(&holes);
            if through.filter(|l| starts(l, p)).count() >= 2 {
                own.push(p);
            }
        }
        let main: Vec<&[Segment]> = core::iter::once(outer.segments.as_slice())
            .chain(holes.iter().map(|h| h.segments.as_slice()))
            .collect();
        let mut rays = Vec::with_capacity(own.len());
        for &p in &own {
            pay(scan(all)).map_err(Halt::Ended)?;
            rays.push(crate::pinch::order(&main, p, r, pay)?);
        }
        let with_lobes: Vec<&[Segment]> = main
            .iter()
            .copied()
            .chain(lobes.iter().map(|(_, l)| l.segments.as_slice()))
            .collect();
        let mut joints = Vec::new();
        for &p in &pinches {
            if lobes.is_empty() {
                break;
            }
            pay(scan(all)).map_err(Halt::Ended)?;
            if lobes.iter().any(|(_, l)| starts(l, p)) {
                joints.push((p, crate::pinch::order(&with_lobes, p, r, pay)?));
            }
        }
        Ok(Parts {
            region: Self {
                outer,
                holes,
                resolution: res,
                holes_reversed,
                pinches: own,
                rays,
                rounded,
            },
            lobes,
            joints,
        })
    }

    /// The region of a lobe ([`Parts::lobes`]): its loop, counter-clockwise, checked with the
    /// rest by [`Region::parts`].
    pub(crate) const fn lobe(outer: Loop, res: Resolution) -> Self {
        Self {
            outer,
            holes: Vec::new(),
            resolution: res,
            holes_reversed: Vec::new(),
            pinches: Vec::new(),
            rays: Vec::new(),
            rounded: Vec::new(),
        }
    }

    /// A hole-free region whose outer loop the caller has proved valid without
    /// [`Region::new`]'s checks: closed exactly (each segment ends at the next one's start, a
    /// whole circle alone), counter-clockwise, no segment degenerate and no two touching at
    /// `res`. The cell planner's cells are copies of one checked outline moved by a lattice
    /// vector.
    pub(crate) const fn proved(outer: Vec<Segment>, res: Resolution) -> Self {
        Self {
            outer: Loop {
                sources: SourceMap::as_given(outer.len()),
                segments: outer,
            },
            holes: Vec::new(),
            resolution: res,
            holes_reversed: Vec::new(),
            pinches: Vec::new(),
            rays: Vec::new(),
            rounded: Vec::new(),
        }
    }

    /// The points where loops meet ([`Region::with_pinches`]), in `(x, y)` order: each
    /// exactly where a segment of every loop through it starts. Empty for a region built by
    /// [`Region::new`].
    #[must_use]
    pub fn pinches(&self) -> &[Point2] {
        &self.pinches
    }

    /// The segments at pinch `k` (an index into [`Region::pinches`]), counter-clockwise
    /// round it as certified when the region was built, each with whether it leaves the
    /// pinch (starts there) or arrives (ends there). Empty past the last pinch.
    #[must_use]
    pub fn pinch_rays(&self, k: usize) -> Vec<(SegmentRef, bool)> {
        let id = |l: usize| {
            if l == 0 {
                LoopId::Outer
            } else {
                LoopId::Hole(l - 1)
            }
        };
        self.rays.get(k).map_or_else(Vec::new, |rays| {
            rays.iter()
                .map(|r| {
                    (
                        SegmentRef {
                            in_loop: id(r.in_loop),
                            segment: r.segment,
                        },
                        r.leaving,
                    )
                })
                .collect()
        })
    }

    /// The region's boundary as the walks a face of it is bounded by: each loop on its own
    /// where it touches no other, and the loops that meet at pinches as one walk through each
    /// pinch once per loop there, the outer loop's walk first (the B-rep's form: a face's
    /// loops share no vertex, `scx_brep`'s `VertexOnTwoLoops`, as ISO 10303-42's bounds do
    /// not). Each step is a segment of a loop, in the region's orientation; at a pinch the
    /// walk takes the ray next clockwise from the one it arrived by, so the region stays on
    /// its left. A region with no pinch has one walk per loop, its segments in order.
    #[must_use]
    pub fn walks(&self) -> Vec<Vec<SegmentRef>> {
        let mut free = |_| Ok::<(), Infallible>(());
        let Ok(walks) = self.walks_paced(&mut Pace::default(), &mut free);
        walks
    }

    /// [`Region::walks`], each segment a step of `pace`.
    ///
    /// # Errors
    ///
    /// `pay`'s.
    pub(crate) fn walks_paced<E>(
        &self,
        pace: &mut Pace,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Vec<Vec<SegmentRef>>, E> {
        let loops: Vec<&[Segment]> = core::iter::once(self.outer.segments.as_slice())
            .chain(self.holes.iter().map(|h| h.segments.as_slice()))
            .collect();
        let id = |l: usize| {
            if l == 0 {
                LoopId::Outer
            } else {
                LoopId::Hole(l - 1)
            }
        };
        // At a pinch, after the segment that arrives comes the one that leaves next to it.
        let mut onward = BTreeMap::new();
        for rays in &self.rays {
            for (i, r) in rays.iter().enumerate() {
                pace.step(pay)?;
                let next = rays.get((i + rays.len() - 1) % rays.len());
                if let Some(next) = next.filter(|n| !r.leaving && n.leaving) {
                    let next = (next.in_loop, next.segment);
                    onward.entry((r.in_loop, r.segment)).or_insert(next);
                }
            }
        }
        let mut used: Vec<Vec<bool>> = Vec::with_capacity(loops.len());
        let mut total = 0;
        for l in &loops {
            pace.step(pay)?;
            used.push(vec![false; l.len()]);
            total += l.len();
        }
        let mut walks = Vec::new();
        for (l, segs) in loops.iter().enumerate() {
            if segs.is_empty() || used.get(l).and_then(|u| u.first()).copied().unwrap_or(true) {
                continue;
            }
            let start = (l, 0usize);
            let mut cur = start;
            let mut walk = Vec::new();
            // every segment once: the walk ends back at its start
            for _ in 0..total {
                pace.step(pay)?;
                if let Some(u) = used.get_mut(cur.0).and_then(|u| u.get_mut(cur.1)) {
                    *u = true;
                }
                walk.push(SegmentRef {
                    in_loop: id(cur.0),
                    segment: cur.1,
                });
                let n = loops.get(cur.0).map_or(1, |l| l.len().max(1));
                let next = onward
                    .get(&cur)
                    .copied()
                    .unwrap_or((cur.0, (cur.1 + 1) % n));
                if next == start {
                    break;
                }
                cur = next;
            }
            walks.push(walk);
        }
        Ok(walks)
    }

    /// The region, when it has no pinch: for an operation that holds each loop apart from
    /// the others.
    ///
    /// # Errors
    ///
    /// [`PlanarError::Pinched`] naming its first pinch.
    pub fn unpinched(&self) -> Result<&Self, PlanarError> {
        match self.pinches.first() {
            None => Ok(self),
            Some(&at) => Err(PlanarError::Pinched { at }),
        }
    }

    /// The region, when no two of its segments are told apart by the rounding of their coordinates alone: for an
    /// operation that does not say what its own places would be known to ([`Region::stands_in`]).
    ///
    /// # Errors
    ///
    /// [`PlanarError::Touching`] naming the first such pair.
    pub fn stands_unrounded(&self) -> Result<&Self, PlanarError> {
        match self.rounded.first() {
            None => Ok(self),
            Some(r) => Err(r.touching()),
        }
    }

    /// How many pairs of its segments are told apart by the rounding of their coordinates alone.
    #[must_use]
    pub fn told_by_rounding(&self) -> usize {
        self.rounded.len()
    }

    /// The region, where its walls stand also as a body has them that is made of it in the planes `frames`, or in any
    /// plane between two of them, up to `turned` radians off the nearer about the same axis.
    ///
    /// A wall of the resolution is stored a rounding over or under it. [`Region::new`] allows what the coordinates of
    /// the wall's own two sides round by. Moved, for one from far out to the origin, the wall is as thin and the numbers
    /// round by less, and the body's check calls it one place. So the same is asked with the coordinates of the places
    /// the outline's ends take there, the largest on each axis as that check has it, and no wider.
    ///
    /// # Errors
    ///
    /// [`PlanarError::Touching`] naming the first pair that is one place there.
    pub fn stands_in(&self, frames: &[Frame], turned: f64) -> Result<&Self, PlanarError> {
        let asked: Result<_, Infallible> = self.stands_in_paid(frames, turned, &mut |_| Ok(()));
        match asked {
            Ok(stands) => stands.map(|()| self),
            Err(never) => match never {},
        }
    }

    /// [`Region::stands_in`] on work that is paid for: `pay` is asked for the units of each step before it is taken,
    /// and what it gives as an error ends the look there. Each end of the outline in each plane is a unit, and so is
    /// each pair told apart by rounding in each plane, each asked for alone. A region without such a pair asks for
    /// nothing.
    ///
    /// # Errors
    ///
    /// What `pay` ended the look with; within, what [`Region::stands_in`] refuses.
    // perf: nothing but a look at an empty list, unless a wall is within a rounding of the resolution.
    pub fn stands_in_paid<E>(
        &self,
        frames: &[Frame],
        turned: f64,
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<Result<(), PlanarError>, E> {
        if self.rounded.is_empty() {
            return Ok(Ok(()));
        }
        let mut at = [0.0_f64; 3];
        let ends = core::iter::once(&self.outer)
            .chain(&self.holes)
            .flat_map(|l| l.segments.iter().map(Segment::start));
        for p in ends {
            for f in frames {
                pay(1)?;
                let q = f.origin() + f.x().as_vec() * p.x + f.y().as_vec() * p.y;
                for (m, x) in at.iter_mut().zip([q.x, q.y, q.z]) {
                    *m = m.max(x.abs());
                }
            }
        }
        let sharp = Zone::sharp(self.resolution.zone().mm());
        for r in &self.rounded {
            for f in frames {
                pay(1)?;
                let axes = [f.x().as_vec(), f.y().as_vec()];
                if !r.apart(&sharp.placed(axes, turned, at)) {
                    return Ok(Err(r.touching()));
                }
            }
        }
        Ok(Ok(()))
    }

    /// The region, where its walls stand also by the rounding of coordinates no larger than `far`: for an outline drawn
    /// in a surface's own parameters, which may start far off from where the body stands.
    ///
    /// # Errors
    ///
    /// [`PlanarError::Touching`] naming the first pair that is one place then.
    pub fn stands_within(&self, far: f64) -> Result<&Self, PlanarError> {
        let sharp = Zone::sharp(self.resolution.zone().mm());
        for r in &self.rounded {
            let [a, b] = &r.pair;
            if !r.apart(&sharp.known_to(reach_of([a, b]).map(|x| x.min(far)))) {
                return Err(r.touching());
            }
        }
        Ok(self)
    }

    /// The outer loop, counter-clockwise.
    #[must_use]
    pub const fn outer(&self) -> &Loop {
        &self.outer
    }

    /// The region with each cubic that lies within `zone` of its chord read as that line
    /// ([`Segment::read_line`]): the read a drafted profile takes (the pin's `prism::read`,
    /// #23378). The ends stay, so the loops, their order and orientation and the pinches are
    /// the region's; each segment moves by at most `zone`.
    #[must_use]
    pub fn lines_within(&self, zone: f64) -> Self {
        let mut read = self.clone();
        for l in core::iter::once(&mut read.outer).chain(read.holes.iter_mut()) {
            for s in &mut l.segments {
                *s = s.read_line(zone);
            }
        }
        read
    }

    /// The holes, clockwise, in the order given.
    #[must_use]
    pub fn holes(&self) -> &[Loop] {
        &self.holes
    }

    /// The resolution it was built at.
    #[must_use]
    pub const fn resolution(&self) -> Resolution {
        self.resolution
    }

    /// The outer loop was given clockwise and was reversed.
    #[must_use]
    pub const fn outer_reversed(&self) -> bool {
        self.outer.sources.turned()
    }

    /// The loop `id`; `None` past the last hole.
    #[must_use]
    pub fn in_loop(&self, id: LoopId) -> Option<&Loop> {
        match id {
            LoopId::Outer => Some(&self.outer),
            LoopId::Hole(k) => self.holes.get(k),
        }
    }

    /// The segment given that the region's segment `at` came from ([`Loop::sources`]); `None`
    /// past its loops or segments.
    #[must_use]
    pub fn given(&self, at: SegmentRef) -> Option<SegmentRef> {
        let segment = self.in_loop(at.in_loop)?.sources.given_index(at.segment)?;
        Some(SegmentRef { segment, ..at })
    }

    /// The region, rebuilt loop for loop from the segments `parent` holds, naming the segments
    /// given to `parent` as its own given ones ([`SourceMap::through`]).
    #[must_use]
    pub fn through(mut self, parent: &Self) -> Self {
        let own = core::iter::once(&mut self.outer).chain(&mut self.holes);
        for (l, of) in own.zip(core::iter::once(&parent.outer).chain(&parent.holes)) {
            l.sources = l.sources.through(&of.sources);
        }
        self.holes_reversed = self.holes.iter().map(|h| h.sources.turned()).collect();
        self
    }

    /// The region as if it were given the segments it holds, the way it holds them.
    #[must_use]
    pub fn renumbered(mut self) -> Self {
        for l in core::iter::once(&mut self.outer).chain(&mut self.holes) {
            l.sources = SourceMap::as_given(l.segments.len());
        }
        self.holes_reversed = vec![false; self.holes.len()];
        self
    }

    /// The region with the segments of each loop that share an entry of `same` (by loop, in the
    /// order given) marked as pieces of one ([`SourceMap::goes_on`]), still numbered apart.
    pub(crate) fn marked(mut self, same: Vec<Vec<usize>>) -> Self {
        let own = core::iter::once(&mut self.outer).chain(&mut self.holes);
        for (l, same) in own.zip(same) {
            if same.windows(2).any(|w| matches!(w, [a, b] if a == b)) {
                l.sources = l.sources.clone().marked(same);
            }
        }
        self
    }

    /// Per hole, it was given counter-clockwise and was reversed.
    #[must_use]
    pub fn holes_reversed(&self) -> &[bool] {
        &self.holes_reversed
    }

    /// The area: the outer loop's, less the holes'.
    #[must_use]
    pub fn area(&self) -> f64 {
        self.outer.signed_area() + self.holes.iter().map(Loop::signed_area).sum::<f64>()
    }

    /// Where `p` lies: [`Place::Boundary`] unless it is proved more than the resolution
    /// from every segment, then by winding number.
    ///
    /// # Errors
    /// [`PlanarError::PointNotFinite`] for a point with an infinite or NaN coordinate;
    /// [`PlanarError::Undecided`] where the winding number is not decided.
    pub fn classify(&self, p: Point2) -> Result<Place, PlanarError> {
        self.classify_within(p, self.resolution.zone().mm())
    }

    /// Whether every one of `lines` runs inside the region, more than the resolution from
    /// every segment of its loops and from every other line, but where two of them share an
    /// end ([`InnerLine`]): the whole line is held against each, by the test
    /// [`Region::new`] holds two neighbours of a loop to there and any other two segments to
    /// elsewhere. So is every trace a line stands for: each distance is asked to be greater by
    /// how far the two lines' traces, and an end moved onto its joint, may stand from them
    /// ([`InnerLine::spread`]). Beside an end two share, where that test sees no crossing, a
    /// line whose traces stray is asked to be further from the other than they do from the
    /// joint's reach on ([`joint_reach`]), so none crosses it past there; one no longer than
    /// that is not decided. Two lines are both asked it. The order of `lines` does not count: an
    /// end two share is held at one point chosen from all of its places. `false` also where that
    /// is not decided, or an end has no one such point.
    #[must_use]
    pub fn holds_lines(&self, lines: &[InnerLine]) -> bool {
        let res = self.resolution.zone().mm();
        let loops: Vec<Segment> = core::iter::once(&self.outer)
            .chain(&self.holes)
            .flat_map(|l| l.segments().iter().copied())
            .collect();
        let mut free = |_| Ok::<(), Infallible>(());
        let Ok(ends) = held_ends(&loops, lines, res, &mut free);
        let Some(ends) = ends else {
            return false;
        };
        let Ok(held) = self.holds_ends(&loops, lines, &ends, &mut free);
        held
    }

    /// [`Region::holds_lines`] with the `ends` that [`held_ends`] gave for the `lines` beside the
    /// region's segments `loops`.
    ///
    /// # Errors
    ///
    /// `pay`'s, asked before each [`HELD`] pairs of a line with a segment or another line, a unit for
    /// each. That is the price of the few times more a segment is gone over to place the line inside:
    /// there it is asked for nothing, after each [`NEAR`] of them.
    pub(crate) fn holds_ends<E>(
        &self,
        loops: &[Segment],
        lines: &[InnerLine],
        ends: &[[End; 2]],
        pay: &mut impl FnMut(u64) -> Result<(), E>,
    ) -> Result<bool, E> {
        let res = self.resolution.zone().mm();
        let held: Vec<([End; 2], Segment, f64)> = lines
            .iter()
            .zip(ends)
            .map(|(l, &two)| {
                let ([a, b], [from, to]) = (l.ends, two);
                // past the rounding of the distances
                let moved = from.at.distance(a).max(to.at.distance(b));
                let off = (l.spread + moved) * (1.0 + 8.0 * f64::EPSILON);
                (two, Segment::line(from.at, to.at), off)
            })
            .collect();
        let apart = |a: &Segment, b: &Segment, joints: &[Point2], off: f64| {
            let (a, b) = (Shape::new(a), Shape::new(b));
            // At the resolution too: a greater distance also forgives more beside a joint.
            [res, res + off]
                .iter()
                .all(|&r| contact(&a, &b, joints, &Zone::sharp(r)) == Contact::Apart)
        };
        // Two straight lines from one point never cross again, but their traces, moved onto it,
        // may: what `line` has past the reach of the ends it shares is held clear of `other`.
        let clear = |line: &Segment, other: &Segment, joints: &[Point2], off: f64| {
            if joints.is_empty() || off <= 0.0 {
                return true;
            }
            let (a, b) = (line.start(), line.end());
            let cut = joint_reach(0.0, res) / a.distance(b);
            let [t0, t1] = [a, b].map(|p| if joints.contains(&p) { cut } else { 0.0 });
            if t0 + t1 >= 1.0 {
                return false;
            }
            let rest = Segment::line(line.point_at(t0), line.point_at(1.0 - t1));
            // past the rounding of the two points
            let size = [a.x, a.y, b.x, b.y].map(f64::abs).into_iter().sum::<f64>();
            let off = off + 8.0 * f64::EPSILON * size;
            contact(
                &Shape::new(&rest),
                &Shape::new(other),
                &[],
                &Zone::sharp(off),
            ) == Contact::Apart
        };
        for (i, (ends, line, off)) in held.iter().enumerate() {
            let shared = |with: &dyn Fn(&End) -> bool| -> Vec<Point2> {
                ends.iter().filter(|e| with(e)).map(|e| e.at).collect()
            };
            for some in loops.chunks(HELD) {
                pay(some.len() as u64)?;
                if !some.iter().all(|s| {
                    let on = shared(&|e| e.joint && (e.at == s.start() || e.at == s.end()));
                    apart(line, s, &on, *off) && clear(line, s, &on, *off)
                }) {
                    return Ok(false);
                }
            }
            for some in held.get(i + 1..).unwrap_or_default().chunks(HELD) {
                pay(some.len() as u64)?;
                if !some.iter().all(|(others, other, more)| {
                    let one = |e: &End, o: &End| e.name == o.name && e.at == o.at;
                    let on = shared(&|e| others.iter().any(|o| one(e, o)));
                    let off = off + more;
                    // both ways round: the same answer whichever is given first
                    apart(line, other, &on, off)
                        && clear(line, other, &on, off)
                        && clear(other, line, &on, off)
                }) {
                    return Ok(false);
                }
            }
            let mut pace = Pace::default();
            let mut poll = || pace.step(&mut |_| pay(0));
            if self.classify_polled(line.point_at(0.5), res + off, false, &mut poll)?
                != Ok(Place::Inside)
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// [`Region::classify`] with the boundary band `r` in place of the region's resolution:
    /// [`Place::Boundary`] unless `p` is proved more than `r` from every segment.
    pub(crate) fn classify_within(&self, p: Point2, r: f64) -> Result<Place, PlanarError> {
        self.classify_band(p, r, false)
    }

    /// The Boolean must distinguish the two straight sides of a strip exactly
    /// one resolution wide. Ordinary point queries keep their closed band.
    pub(crate) fn classify_band(
        &self,
        p: Point2,
        r: f64,
        keep_limit: bool,
    ) -> Result<Place, PlanarError> {
        let Ok(place) = self.classify_polled(p, r, keep_limit, &mut || Ok::<(), Infallible>(()));
        place
    }

    /// [`Region::classify_within`], with `poll` asked before each segment it goes over.
    ///
    /// # Errors
    ///
    /// `poll`'s; the place's own are inside.
    fn classify_polled<E>(
        &self,
        p: Point2,
        r: f64,
        keep_limit: bool,
        poll: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<Result<Place, PlanarError>, E> {
        if !(p.x.is_finite() && p.y.is_finite()) {
            return Ok(Err(PlanarError::PointNotFinite));
        }
        let ip = IP::exact(p);
        let res = Iv::exact(r);
        // perf: a lone whole circle reads its seam distance and radial band once. The answer is
        // the loop's below: `point_apart` of a whole circle is the seam test and `radial_far`,
        // and `winding` of a circle is the sign of `radius^2 - |p - centre|^2`.
        if let [s @ Segment::Circle { centre, radius, .. }] = self.outer.segments.as_slice()
            && self.holes.is_empty()
        {
            let at = crate::contact::circle_position(ip, s.start(), *centre, *radius, res);
            return Ok(match at {
                None => Ok(Place::Boundary),
                Some(Verdict::Yes) => Ok(Place::Inside),
                Some(Verdict::No) => Ok(Place::Outside),
                Some(Verdict::Undecided) => Err(PlanarError::Undecided {
                    in_loop: LoopId::Outer,
                }),
            });
        }
        let all = core::iter::once(&self.outer).chain(&self.holes);
        for l in all {
            for s in &l.segments {
                poll()?;
                if line_box_far(s, p, r) {
                    continue;
                }
                let shape = Shape::new(s);
                let clear = if keep_limit {
                    point_clear(p, &shape, r)
                } else {
                    point_apart(ip, &shape, &Zone::sharp(r)) == Verdict::Yes
                };
                if !clear {
                    return Ok(Ok(Place::Boundary));
                }
            }
        }
        // Outside the outer loop, or inside a hole: the first loop that says so, or is undecided.
        let holes = self.holes.iter().enumerate();
        let holes = holes.map(|(i, h)| (h, LoopId::Hole(i)));
        for (l, in_loop) in core::iter::once((&self.outer, LoopId::Outer)).chain(holes) {
            let Some(turns) = winding_paid(&l.segments, p, |_| poll())? else {
                return Ok(Err(PlanarError::Undecided { in_loop }));
            };
            if (turns == 0) == (in_loop == LoopId::Outer) {
                return Ok(Ok(Place::Outside));
            }
        }
        Ok(Ok(Place::Inside))
    }
}

/// Whether `s` is a line whose box lies more than twice `r` from `p` on one axis, past the
/// rounding of the coordinates: `p` is then more than `r` from every point of the line, which
/// [`point_apart`] proves too (its enclosures are far narrower than `r`), so the certified test
/// is skipped. A point test against a long loop of chords meets mostly such lines.
fn line_box_far(s: &Segment, p: Point2, r: f64) -> bool {
    let Segment::Line { start, end } = *s else {
        return false;
    };
    let gap = |lo: f64, hi: f64, v: f64| (lo - v).max(v - hi);
    let far = gap(start.x.min(end.x), start.x.max(end.x), p.x).max(gap(
        start.y.min(end.y),
        start.y.max(end.y),
        p.y,
    ));
    let reach = start
        .x
        .abs()
        .max(end.x.abs())
        .max(start.y.abs())
        .max(end.y.abs());
    let rounding = 4.0 * f64::EPSILON * (reach + p.x.abs().max(p.y.abs()));
    far > 2.0 * r + rounding
}

/// Each general segment of the closed loop `l` as the line or arc it is proved within `r`
/// ([`Segment::exact_form`]): its ends are kept, so the loop stays closed exactly.
fn exact_forms(l: &mut Pending, r: f64) {
    for s in &mut l.segments {
        if s.is_general() {
            *s = s.exact_form(r);
        }
    }
}

fn oriented(l: Loop, keep: bool) -> Loop {
    if keep {
        return l;
    }
    Loop {
        segments: l.segments.iter().rev().map(Segment::reversed).collect(),
        sources: l.sources.reversed(),
    }
}

/// The map of a loop of `len` segments, `from` the index each had where one was split.
fn sources_of(len: usize, from: Option<Vec<usize>>) -> SourceMap {
    from.map_or_else(|| SourceMap::as_given(len), SourceMap::split)
}

/// The largest coordinate magnitude accepted: a kilometre's thousandfold, in millimetres.
const MAX_COORD: f64 = 1e9;
/// The least non-zero coordinate magnitude accepted, keeping the orientation sign exact.
const MIN_COORD: f64 = 1e-100;

/// The numbers of loop `l` checked, and (`circles_alone`) each whole circle alone in its loop.
pub(crate) fn check_numbers(l: &Pending, circles_alone: bool) -> Result<(), PlanarError> {
    if l.segments.is_empty() {
        return Err(PlanarError::Empty { in_loop: l.id });
    }
    for (i, s) in l.segments.iter().enumerate() {
        let at = SegmentRef {
            in_loop: l.id,
            segment: i,
        };
        let c = s.coordinates();
        if c.iter().any(|x| !x.is_finite()) {
            return Err(PlanarError::NotFinite { at });
        }
        if c.iter()
            .any(|x| *x != 0.0 && !(MIN_COORD..=MAX_COORD).contains(&x.abs()))
        {
            return Err(PlanarError::OutOfRange { at });
        }
    }
    if circles_alone
        && l.segments.len() > 1
        && let Some(segment) = l
            .segments
            .iter()
            .position(|s| matches!(s, Segment::Circle { .. }))
    {
        return Err(PlanarError::CircleWithOthers {
            at: SegmentRef {
                in_loop: l.id,
                segment,
            },
        });
    }
    Ok(())
}

/// Checks each joint of `l` closes within `res` and makes it exact: each segment ends where the
/// next starts, an ellipse arc split where it has to be to end there ([`Segment::moved_to`]), and
/// the segment after a whole circle starts at the circle's seam. Gives the index each segment had
/// where one was split, `None` where each is still one.
pub(crate) fn close(l: &mut Pending, res: f64) -> Result<Option<Vec<usize>>, PlanarError> {
    check_joints(l, res)?;
    let n = l.segments.len();
    let seam = |s: &Segment| matches!(s, Segment::Circle { .. }).then(|| s.start());
    // Where each starts: at the seam of a circle before it, else where it was given.
    let starts: Vec<Point2> = l
        .segments
        .iter()
        .zip(l.segments.iter().cycle().skip(n.saturating_sub(1)))
        .map(|(s, before)| match (seam(s), seam(before)) {
            (None, Some(at)) => at,
            _ => s.start(),
        })
        .collect();
    let joints = n.saturating_sub(usize::from(l.open));
    let mut split: Vec<(usize, Vec<Segment>)> = Vec::new();
    for (i, (s, (&start, &next))) in l
        .segments
        .iter_mut()
        .zip(starts.iter().zip(starts.iter().cycle().skip(1)))
        .enumerate()
    {
        let end = if i < joints { next } else { s.end() };
        match s.moved_to([start, end]) {
            Moved::One(one) => *s = one,
            Moved::Split(pieces) => split.push((i, pieces)),
        }
    }
    if split.is_empty() {
        return Ok(None);
    }
    let more: usize = split.iter().map(|(_, pieces)| pieces.len()).sum();
    let mut segments = Vec::with_capacity(n + more);
    let mut from = Vec::with_capacity(n + more);
    let mut split = split.into_iter().peekable();
    for (i, s) in core::mem::take(&mut l.segments).into_iter().enumerate() {
        match split.next_if(|&(at, _)| at == i) {
            Some((_, pieces)) => segments.extend(pieces),
            None => segments.push(s),
        }
        from.resize(segments.len(), i);
    }
    l.segments = segments;
    Ok(Some(from))
}

/// Whether a segment that ends at `end` and one that starts at `start` close within `res`: proved,
/// so a gap of `res` itself may not.
pub(crate) fn joint_closes(end: Point2, start: Point2, res: f64) -> bool {
    let gap2 = IP::exact(end).sub(IP::exact(start)).norm2();
    greater(gap2, Iv::exact(res).sq()) == Verdict::No
}

/// Whether each joint of `l` closes within `res`.
fn check_joints(l: &Pending, res: f64) -> Result<(), PlanarError> {
    let n = l.segments.len();
    let starts: Vec<Point2> = l.segments.iter().map(Segment::start).collect();
    // An open chain has no joint from its last segment back to its first.
    let joints = if l.open { n.saturating_sub(1) } else { n };
    for (j, (seg, next)) in l
        .segments
        .iter()
        .zip(starts.iter().cycle().skip(1))
        .take(joints)
        .enumerate()
    {
        if !joint_closes(seg.end(), *next, res) {
            return Err(PlanarError::Open {
                in_loop: l.id,
                joint: j,
                gap: seg.end().distance(*next),
            });
        }
    }
    debug_assert_eq!(starts.len(), n);
    Ok(())
}

fn check_degenerate(l: &Pending, res: f64) -> Result<(), PlanarError> {
    for (i, s) in l.segments.iter().enumerate() {
        let why = match *s {
            Segment::Line { start, end } => shorter(start, end, res).then_some(Degenerate::Short),
            _ => degenerate(s, &Zone::sharp(res)),
        };
        if let Some(why) = why {
            return Err(is_degenerate(l, i, why));
        }
    }
    Ok(())
}

fn is_degenerate(l: &Pending, segment: usize, why: Degenerate) -> PlanarError {
    let at = SegmentRef {
        in_loop: l.id,
        segment,
    };
    PlanarError::Degenerate { at, why }
}

/// Why `s` is degenerate: its radius and the distance of its ends each have to be more than `zone` has for places so
/// parted ([`Zone::along`]); every other size is held to the resolution.
fn degenerate(s: &Segment, zone: &Zone) -> Option<Degenerate> {
    let res = zone.res();
    let ires = Iv::exact(res);
    let least = |p: Point2, q: Point2| {
        if p == q {
            ires
        } else {
            zone.along(IP::exact(q).sub(IP::exact(p)))
        }
    };
    if let Segment::Circle { radius, .. } = *s {
        // No ends: only the radius can be degenerate, and it is stored as it is.
        return (greater(Iv::exact(radius), ires) != Verdict::Yes).then_some(Degenerate::Radius);
    }
    if let Segment::Arc {
        centre, start, end, ..
    } = *s
    {
        let c = IP::exact(centre);
        let rs = IP::exact(start).sub(c).norm2().sqrt();
        let re = IP::exact(end).sub(c).norm2().sqrt();
        if greater(rs, least(centre, start)) != Verdict::Yes
            || greater(re, least(centre, end)) != Verdict::Yes
        {
            return Some(Degenerate::Radius);
        }
        let dr = rs - re;
        if greater(dr, ires) == Verdict::Yes || greater(-dr, ires) == Verdict::Yes {
            return Some(Degenerate::EndOffCircle);
        }
    }
    if let Some(why) = crate::general::degenerate(s, res) {
        return Some(why);
    }
    let (p, q) = (s.start(), s.end());
    let short = if matches!(s, Segment::Line { .. }) {
        p == q || !at_least(p, q, least(p, q).0.lo)
    } else {
        let len2 = IP::exact(q).sub(IP::exact(p)).norm2();
        greater(len2, least(p, q).sq()) != Verdict::Yes
    };
    short.then_some(Degenerate::Short)
}

/// The pairs `i < j` of segments whose boxes (grown by the resolution's reach) overlap,
/// ascending, from `scx-algo`'s box tree: `O(n log n)` to build, and a self-join whose cost
/// follows the overlapping pairs in both axes (a sweep on one axis costs `O(n^2)` when every
/// box spans the same `x`, a comb on its side). Every box is finite (the numbers are checked
/// first); were one not, every pair is a candidate. Given up where `go_on` fails: it is asked at
/// least once for each pair.
fn candidate_pairs_until<E>(
    boxes: &[[f64; 4]],
    mut go_on: impl FnMut() -> Result<(), E>,
) -> Result<Vec<(usize, usize)>, E> {
    let extents: Option<Vec<Extent2d>> = boxes
        .iter()
        .map(|b| Extent2d::from_bounds(b[0], b[2], b[1], b[3]))
        .collect();
    match extents {
        Some(e) => BoxTree::new(&e).self_pairs_until(0.0, go_on),
        None => (0..boxes.len())
            .flat_map(|i| (i + 1..boxes.len()).map(move |j| (i, j)))
            .map(|pair| go_on().map(|()| pair))
            .collect(),
    }
}

/// The loops of a region as they are read.
fn pending(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Vec<Pending> {
    let hole = |(i, segments)| Pending {
        id: LoopId::Hole(i),
        segments,
        open: false,
    };
    core::iter::once(Pending {
        id: LoopId::Outer,
        segments: outer,
        open: false,
    })
    .chain(holes.into_iter().enumerate().map(hole))
    .collect()
}

/// The pairs of segments of `outer` and `holes` that touch without crossing
/// ([`PlanarError::Touching`]'s contact), every one of them, least pair first, whether or not
/// others cross: where [`Region::new`] reports a crossing before any touch, a caller that
/// names a touch first reads them here. The loops are first checked as [`Region::new`]
/// checks them before their contacts (numbers, closure, degenerate segments).
///
/// # Errors
///
/// [`PlanarError::NotFinite`], [`PlanarError::OutOfRange`], [`PlanarError::Empty`],
/// [`PlanarError::CircleWithOthers`], [`PlanarError::Open`], [`PlanarError::Degenerate`].
pub fn touching_pairs(
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    res: Resolution,
) -> Result<Vec<(SegmentRef, SegmentRef)>, PlanarError> {
    let mut loops = pending(outer, holes);
    let r = res.zone().mm();
    for l in &loops {
        check_numbers(l, true)?;
    }
    let mut from = Vec::with_capacity(loops.len());
    for l in &mut loops {
        from.push(close(l, r)?);
    }
    for l in &loops {
        check_degenerate(l, r).map_err(|e| as_given(e, &loops, &from))?;
    }
    let mut touching: Vec<(SegmentRef, SegmentRef)> = contacts(&loops, r, Walls::Kept, &[])
        .into_iter()
        .filter(|&(c, _, _)| c == Contact::Touching)
        .map(
            |(_, a, b)| match as_given(PlanarError::Touching { a, b }, &loops, &from) {
                PlanarError::Touching { a, b } => (a, b),
                _ => (a, b),
            },
        )
        .collect();
    touching.sort_unstable();
    touching.dedup();
    Ok(touching)
}

/// Whether `loops`, the outer first, bound a region of the plane of `frame`, whose coordinates they are in, as the
/// loops of a face of a body do: [`Region::new`]'s checks, where what is exactly the resolution stays (Brett's D190)
/// by the numbers the body is stored in. Two segments not proved farther apart than that, a segment that long and an
/// arc of that radius hold where they are proved so once the rounding of the body's places along the separation is
/// allowed: `places`, the largest `|x|`, `|y|` and `|z|` a place of the body has. Where that is no small part of the
/// resolution, it is that of the two's own places in space. Only what is thinner than both touches.
///
/// Where the plane's origin lies allows nothing: the check of a body reads its places alone. Coordinates about an
/// origin far off are rounded by more than that, and two that this puts nearer than they stand are a touch.
///
/// `places` is asked where something is that near, once for each, and is given `pay` for what it reads itself. `pay`
/// is asked for the units of each step before it is taken, as [`Region::new_until`]'s work is counted.
///
/// The answer is how many pairs, segments and arcs hold by that rounding alone. A verdict only: no region is made.
///
/// # Errors
///
/// What `pay` or `places` ends the look with; within, as [`Region::new`].
pub fn loops_hold<E>(
    loops: Vec<Vec<Segment>>,
    res: Resolution,
    frame: &Frame,
    mut places: impl FnMut(&mut dyn FnMut(u64) -> Result<(), E>) -> Result<[f64; 3], E>,
    mut pay: impl FnMut(u64) -> Result<(), E>,
) -> Result<Result<usize, PlanarError>, E> {
    let mut loops = loops.into_iter();
    let outer = loops.next().unwrap_or_default();
    let mut loops = pending(outer, loops.collect());
    let mut from = Vec::with_capacity(loops.len());
    let r = res.zone().mm();
    let axes = [frame.x().as_vec(), frame.y().as_vec()];
    let sharp = Zone::sharp(r);
    let mut zones = |pair: [&Segment; 2], pay: &mut dyn FnMut(u64) -> Result<(), E>| {
        let own = places_in(pair, frame);
        let [x, y, z] = places(pay)?;
        let all = [own[0].max(x), own[1].max(y), own[2].max(z)];
        Ok([
            Some(sharp.placed(axes, 0.0, all)),
            (all != own).then(|| sharp.placed(axes, 0.0, own)),
        ])
    };
    match held(&mut loops, &mut from, r, &mut zones, &mut pay) {
        Ok(by_rounding) => Ok(Ok(by_rounding)),
        Err(Halt::Refused(e)) => Ok(Err(as_given(e, &loops, &from))),
        Err(Halt::Ended(e)) => Err(e),
    }
}

/// [`loops_hold`]'s checks, `from` the index each segment had where one of its loop was split.
fn held<E>(
    loops: &mut [Pending],
    from: &mut Vec<Option<Vec<usize>>>,
    r: f64,
    zones: &mut Zones<'_, E>,
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<usize, Halt<E>> {
    for l in loops.iter() {
        pay(scan(l.segments.len())).map_err(Halt::Ended)?;
        check_numbers(l, true)?;
    }
    for l in loops.iter_mut() {
        pay(scan(l.segments.len())).map_err(Halt::Ended)?;
        from.push(close(l, r)?);
        exact_forms(l, r);
    }
    let sharp = Zone::sharp(r);
    let mut by_rounding = 0;
    for l in loops.iter() {
        pay(scan(l.segments.len())).map_err(Halt::Ended)?;
        for (i, s) in l.segments.iter().enumerate() {
            let Some(why) = degenerate(s, &sharp) else {
                continue;
            };
            let known = zones([s, s], pay).map_err(Halt::Ended)?;
            if known.iter().flatten().all(|z| degenerate(s, z).is_some()) {
                return Err(is_degenerate(l, i, why).into());
            }
            by_rounding += 1;
        }
    }
    let mut rounded = Vec::new();
    let found = contacts_noting(loops, r, zones, &[], pay, &mut rounded).map_err(Halt::Ended)?;
    worst_contact(found)?;
    check_nesting(loops, &[], &[], pay)?;
    for l in loops.iter() {
        pay(scan(l.segments.len())).map_err(Halt::Ended)?;
        orientation(&l.segments).ok_or(PlanarError::Undecided { in_loop: l.id })?;
    }
    Ok(by_rounding + rounded.len())
}

/// The error of the separation of `a` and `b` where they stand within `2 r` of each other: both
/// places' errors along the direction between them, the least over the places found (the ends,
/// the foot of a circle's centre on a line, the line of two centres, and any place of a line
/// beside a curve of another kind). A coordinate along the segments adds nothing. `None` where
/// no such place is found, as for two curves other than circles away from their ends.
///
/// `error(p, n)` is how far a stored place `p` may stand off along the unit direction `n`.
#[must_use]
pub fn separation_error(
    a: &Segment,
    b: &Segment,
    r: f64,
    error: impl Fn(Point2, Vec2) -> f64,
) -> Option<f64> {
    let round = |s: &Segment| match *s {
        Segment::Arc { centre, start, .. } => Some((centre, centre.distance(start))),
        Segment::Circle { centre, radius, .. } => Some((centre, radius)),
        _ => None,
    };
    let line = |s: &Segment| match *s {
        Segment::Line { start, end } => Some((start, end)),
        _ => None,
    };
    let onto = |s: &Segment, p: Point2| Some(s.point_at(s.closest_param(p)?));
    // Places of `a` and `b` that may be their nearest.
    let mut places: Vec<[Point2; 2]> = Vec::new();
    for p in [a.start(), a.end()] {
        places.extend(onto(b, p).map(|q| [p, q]));
    }
    for q in [b.start(), b.end()] {
        places.extend(onto(a, q).map(|p| [p, q]));
    }
    match (round(a), round(b), line(a), line(b)) {
        (Some((c, _)), None, None, Some(_)) => {
            places.extend(onto(b, c).and_then(|q| Some([onto(a, q)?, q])));
        }
        (None, Some((c, _)), Some(_), None) => {
            places.extend(onto(a, c).and_then(|p| Some([p, onto(b, p)?])));
        }
        (Some((c, s)), Some((k, _)), _, _) if c != k => {
            let u = (k - c) * (1.0 / c.distance(k));
            for p in [c + u * s, c - u * s] {
                places.extend(onto(b, p).and_then(|q| Some([onto(a, q)?, q])));
            }
        }
        _ => {}
    }
    let mut least: Option<f64> = None;
    let mut take = |e: f64| least = Some(least.map_or(e, |l: f64| l.min(e)));
    for [p, q] in places {
        let d = p.distance(q);
        if d > 0.0 && d <= 2.0 * r {
            let n = (q - p) * (1.0 / d);
            take(place_error(a, p, n, &error) + place_error(b, q, n, &error));
        }
    }
    for (l, c) in [(line(a), b), (line(b), a)] {
        let (Some((from, to)), None, None) = (l, round(c), line(c)) else {
            continue;
        };
        let along = to - from;
        let n = Vec2::new(-along.y, along.x) * (1.0 / along.length());
        // Where along the line is not known: the lesser of its ends' errors.
        let on_line = error(from, n).min(error(to, n));
        take(on_line + place_error(c, c.start(), n, &error));
    }
    least.filter(|e| e.is_finite())
}

/// How far the place `p` of `s` may stand off along `n` by the errors of what `s` is given by.
fn place_error(s: &Segment, p: Point2, n: Vec2, error: &impl Fn(Point2, Vec2) -> f64) -> f64 {
    let most = |at: &[Point2]| at.iter().map(|&c| error(c, n)).fold(0.0_f64, f64::max);
    match *s {
        Segment::Line { start, end } => {
            let t = s.closest_param(p).unwrap_or(0.0);
            (1.0 - t) * error(start, n) + t * error(end, n)
        }
        Segment::Arc { centre, start, .. } => {
            let u = (start - centre) * (1.0 / centre.distance(start));
            error(centre, n) + error(centre, u) + error(start, u)
        }
        Segment::Circle { centre, radius, .. } => error(centre, n) + f64::EPSILON * radius,
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => error(centre, n) + f64::EPSILON * major.length() * ratio.max(1.0),
        Segment::Cubic { start, c1, c2, end } => most(&[start, c1, c2, end]),
        Segment::Conic {
            start, apex, end, ..
        } => most(&[start, apex, end]),
        Segment::Bezier(b) => most(b.controls()),
    }
}

/// What the numbers of two segments found touching are known to, for the two: they are two places where one of these zones tells them apart. None: one place. What is read to tell it is
/// paid for by the caller's own payer.
type Zones<'a, E> = dyn FnMut([&Segment; 2], &mut dyn FnMut(u64) -> Result<(), E>) -> Result<[Option<Zone>; 2], E>
    + 'a;

/// Where the loops of a region may meet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Meet {
    /// Nowhere ([`Region::new`]).
    Nowhere,
    /// At pinches ([`Region::with_pinches`]). One that an operation made may stand for a contact: two
    /// sides that reach over each other by less than the resolution are one touch there (#1239).
    Made,
    /// At pinches of loops as somebody drew them ([`Region::drawn`]): what lines and circles shut in
    /// beside one is an overlap, however thin.
    Drawn,
}

impl Meet {
    /// At pinches where `pinched`, of a region that is not read from a drawing.
    const fn made(pinched: bool) -> Self {
        if pinched { Self::Made } else { Self::Nowhere }
    }
}

/// What two segments exactly the resolution apart are to [`contacts_until`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Walls {
    /// Two places, a wall between them (Brett's D190, row PF10945): only what is thinner is a touch, by
    /// more than the rounding of the outline's own coordinates along the separation ([`Zone::along`]).
    Kept,
    /// One place: a touch.
    Closed,
}

/// Every pair of segments not proved apart, with its contact, the lesser reference first.
pub(crate) fn contacts(
    loops: &[Pending],
    res: f64,
    walls: Walls,
    pinches: &[Point2],
) -> Vec<(Contact, SegmentRef, SegmentRef)> {
    match contacts_until(loops, res, walls, pinches, || Ok::<(), Infallible>(())) {
        Ok(found) => found,
        Err(never) => match never {},
    }
}

/// [`contacts`], given up where `go_on` fails: it is asked at every segment, at every pair of
/// boxes as it is found and again before its contact.
pub(crate) fn contacts_until<E>(
    loops: &[Pending],
    res: f64,
    walls: Walls,
    pinches: &[Point2],
    mut go_on: impl FnMut() -> Result<(), E>,
) -> Result<Vec<(Contact, SegmentRef, SegmentRef)>, E> {
    let zones: &mut Zones<'_, E> = &mut |pair, _| Ok(walls.zones(res, pair));
    contacts_noting(
        loops,
        res,
        zones,
        pinches,
        &mut |_| go_on(),
        &mut Vec::new(),
    )
}

impl Walls {
    /// The outline's own numbers, or nothing.
    fn zones(self, res: f64, pair: [&Segment; 2]) -> [Option<Zone>; 2] {
        // That of the two themselves: how far out the outline goes elsewhere says nothing about them.
        let own = (self == Self::Kept).then(|| Zone::sharp(res).known_to(reach_of(pair)));
        [own, None]
    }
}

/// [`contacts_until`], the pairs that the rounding of their coordinates alone holds apart put in `rounded`.
// perf: a pair found touching is looked at once more for each of its `zones`, asked for again, with the
// rounding of the coordinates allowed; no other pair costs more.
fn contacts_noting<E>(
    loops: &[Pending],
    res: f64,
    zones: &mut Zones<'_, E>,
    pinches: &[Point2],
    pay: &mut impl FnMut(u64) -> Result<(), E>,
    rounded: &mut Vec<Rounded>,
) -> Result<Vec<(Contact, SegmentRef, SegmentRef)>, E> {
    // Every segment, flattened, with its reference, its shape and its box.
    let mut refs = Vec::new();
    let mut shapes = Vec::new();
    let mut boxes = Vec::new();
    let mut lens = Vec::new();
    let mut reaches = Vec::new();
    for l in loops {
        lens.push(l.segments.len());
        for (i, s) in l.segments.iter().enumerate() {
            pay(1)?;
            let shape = Shape::new(s);
            refs.push(SegmentRef {
                in_loop: l.id,
                segment: i,
            });
            boxes.push(shape.bbox(3.0 * res));
            // Only a general segment's reach costs anything to find; the others' contact
            // finds its own.
            reaches.push(match shape {
                Shape::General(_) => Some(crate::general::reach(&shape, res)),
                _ => None,
            });
            shapes.push((shape, *s));
        }
    }
    let sharp = Zone::sharp(res);
    // The sides that end at a pinch, past the joints on them.
    let runs = if pinches.is_empty() {
        Vec::new()
    } else {
        let plain: Vec<&[Segment]> = loops.iter().map(|l| l.segments.as_slice()).collect();
        crate::run::runs(&plain, pinches, pay)?
    };
    let mut found = Vec::new();
    for (i, j) in candidate_pairs_until(&boxes, || pay(1))? {
        pay(1)?;
        let (Some(&ra), Some(&rb), Some((sa, ga)), Some((sb, gb))) =
            (refs.get(i), refs.get(j), shapes.get(i), shapes.get(j))
        else {
            continue;
        };
        let joints = shared_joints(ra, ga, rb, gb, loops, pinches);
        let decide = |zone: &Zone| match (
            reaches.get(i).copied().flatten(),
            reaches.get(j).copied().flatten(),
        ) {
            (None, None) => contact(sa, sb, &joints, zone),
            (ka, kb) => {
                let known =
                    |k: Option<f64>, s: &Shape| k.unwrap_or_else(|| crate::general::reach(s, res));
                let r = known(ka, sa).max(known(kb, sb));
                crate::general::contact_within(sa, sb, r, &joints, zone)
            }
        };
        let mut c = decide(&sharp);
        // perf: only for a pair found touching
        if c == Contact::Touching && ra.in_loop != rb.in_loop {
            let of = |k: usize| runs.get(k).into_iter().flatten().flatten();
            // The run tells nothing of two pieces where they are near the pinch: two that end at it
            // have to meet there alone (of the kinds with no proof the wedges ask), any other two to be
            // clear of each other.
            let ends = |s: &Segment, p: Point2| s.start() == p || s.end() == p;
            let own = |p: Point2| {
                if ends(ga, p) && ends(gb, p) {
                    let told = crate::run::known(ga) && crate::run::known(gb);
                    !told || crate::run::meet_once(ga, gb, p)
                } else {
                    crate::run::clear(sa, sb)
                }
            };
            for a in of(i) {
                for b in of(j).filter(|b| b.at == a.at) {
                    pay(1)?;
                    if !own(a.at) {
                        continue;
                    }
                    // Each piece is no farther from its run than the run's `off`.
                    let zone = Zone::sharp((res + a.off + b.off).next_up());
                    let [sa, sb] = [a, b].map(|r| Shape::new(&r.whole));
                    if contact(&sa, &sb, &[a.at], &zone) == Contact::Apart {
                        c = Contact::Apart;
                    }
                }
            }
        }
        if c == Contact::Touching {
            // The rounding tells a wall from a touch, never a touch from a crossing.
            for zone in zones([ga, gb], pay)?.iter().flatten() {
                pay(1)?;
                if decide(zone) == Contact::Apart {
                    c = Contact::Apart;
                    break;
                }
            }
            if c == Contact::Apart {
                rounded.push(Rounded {
                    pair: [*ga, *gb],
                    joints,
                    sliver: false,
                    named: if (ra.in_loop, ra.segment) <= (rb.in_loop, rb.segment) {
                        [ra, rb]
                    } else {
                        [rb, ra]
                    },
                });
            }
        }
        if c == Contact::Apart {
            continue;
        }
        let (a, b) = if ra <= rb { (ra, rb) } else { (rb, ra) };
        found.push((c, a, b));
    }
    for l in loops {
        let at = |segment| SegmentRef {
            in_loop: l.id,
            segment,
        };
        if let Some(pair) = sliver(l, &sharp) {
            let [a, b] = &pair;
            let known = zones([a, b], pay)?;
            if known.iter().flatten().any(|z| halves_apart(&pair, z)) {
                rounded.push(Rounded {
                    pair,
                    joints: Vec::new(),
                    sliver: true,
                    named: [at(0), at(1)],
                });
                continue;
            }
            found.push((Contact::Touching, at(0), at(1)));
        }
    }
    Ok(found)
}

/// The two sides of `l`, where it is a closed loop of two lines or arcs on the same two joints that lies within
/// `zone` of itself along its whole length. Both segments are symmetric about the bisector of
/// the chord they share, so their middles, both on it, are where they are farthest apart.
/// The pair test cannot see such a loop when every point is within the joints' reach (an arc
/// of large radius and its chord, PF1605): the events there belong to the joints.
fn sliver(l: &Pending, zone: &Zone) -> Option<[Segment; 2]> {
    let &[a, b] = l.segments.as_slice() else {
        return None;
    };
    let simple = |s: &Segment| matches!(s, Segment::Line { .. } | Segment::Arc { .. });
    if l.open || !simple(&a) || !simple(&b) || a.end() != b.start() || b.end() != a.start() {
        return None;
    }
    (!halves_apart(&[a, b], zone)).then_some([a, b])
}

/// Whether the middles of the two are proved apart by `zone`.
fn halves_apart([a, b]: &[Segment; 2], zone: &Zone) -> bool {
    let gap = IP::exact(a.point_at(0.5)).sub(IP::exact(b.point_at(0.5)));
    greater(gap.norm2(), zone.along(gap).sq()) == Verdict::Yes
}

impl Rounded {
    fn apart(&self, zone: &Zone) -> bool {
        if self.sliver {
            return halves_apart(&self.pair, zone);
        }
        let [a, b] = self.pair.map(|s| Shape::new(&s));
        contact(&a, &b, &self.joints, zone) == Contact::Apart
    }

    const fn touching(&self) -> PlanarError {
        let [a, b] = self.named;
        PlanarError::Touching { a, b }
    }
}

/// What [`Region::checked`] tells of the loops.
struct Told {
    pinches: Vec<Point2>,
    /// Which holes are lobes.
    lobe: Vec<bool>,
    rounded: Vec<Rounded>,
}

/// The largest coordinate on each axis that the two reach.
fn reach_of(pair: [&Segment; 2]) -> [f64; 2] {
    pair.map(|s| Shape::new(s).bbox(0.0))
        .iter()
        .fold([0.0; 2], |[x, y], b| {
            [
                x.max(b[0].abs()).max(b[1].abs()),
                y.max(b[2].abs()).max(b[3].abs()),
            ]
        })
}

/// The largest `|x|`, `|y|` and `|z|` of the places that the two take in the plane of `frame`: their ends, and three
/// places between them where they are bent, as the check of a body reads its edges. Each place is summed first, so
/// how far off the frame's origin lies counts for nothing.
fn places_in(pair: [&Segment; 2], frame: &Frame) -> [f64; 3] {
    let (o, a, b) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let mut at = [0.0_f64; 3];
    let mut take = |p: Point2| {
        let q = o + a * p.x + b * p.y;
        for (m, x) in at.iter_mut().zip([q.x, q.y, q.z]) {
            *m = m.max(x.abs());
        }
    };
    for s in pair {
        take(s.start());
        take(s.end());
        if !matches!(s, Segment::Line { .. }) {
            for t in [0.25, 0.5, 0.75] {
                take(s.point_at(t));
            }
        }
    }
    at
}

/// The worst of the contacts `found`, as the fault it is.
fn worst_contact(found: Vec<(Contact, SegmentRef, SegmentRef)>) -> Result<(), PlanarError> {
    let mut worst: Option<(Contact, SegmentRef, SegmentRef)> = None;
    for (c, a, b) in found {
        let better = match worst {
            None => true,
            Some((wc, wa, wb)) => c > wc || (c == wc && (a, b) < (wa, wb)),
        };
        if better {
            worst = Some((c, a, b));
        }
    }
    match worst {
        Some((Contact::Crossing, a, b)) => Err(PlanarError::Crossing { a, b }),
        Some((_, a, b)) => Err(PlanarError::Touching { a, b }),
        None => Ok(()),
    }
}

/// The loop `id` of `loops`: at its place where a region's loops stand, the outer one first; any
/// other caller's by its id.
fn loop_of(loops: &[Pending], id: LoopId) -> Option<&Pending> {
    let place = match id {
        LoopId::Outer => 0,
        LoopId::Hole(i) => i + 1,
    };
    let own = |l: &&Pending| l.id == id;
    let there = loops.get(place).filter(own);
    there.or_else(|| loops.iter().find(own))
}

/// The joints two segments share as neighbours in one loop: `a`'s end where `b` starts, or
/// `b`'s end where `a` starts (both, in a loop of two); for segments of two loops, the
/// pinches both end at.
fn shared_joints(
    ra: SegmentRef,
    ga: &Segment,
    rb: SegmentRef,
    gb: &Segment,
    loops: &[Pending],
    pinches: &[Point2],
) -> Vec<Point2> {
    if ra.in_loop != rb.in_loop {
        if pinches.is_empty() {
            return Vec::new();
        }
        return crate::pinch::shared(pinches, ga, gb);
    }
    let Some(l) = loop_of(loops, ra.in_loop) else {
        return Vec::new();
    };
    let n = l.segments.len();
    // `i` ends where `j` starts: the next one, and in a closed loop the first after the last.
    let follows = |i: usize, j: usize| i + 1 == j || (!l.open && (i + 1) % n == j);
    let mut joints = Vec::new();
    if follows(ra.segment, rb.segment) {
        joints.push(ga.end());
    }
    if follows(rb.segment, ra.segment) && !joints.contains(&gb.end()) {
        joints.push(gb.end());
    }
    joints
}

/// Checks every hole is inside the outer loop and none inside another; a hole `i` with
/// `may_lobe[i]` outside the outer loop is a lobe instead when the outer loop is outside it.
/// Returns which holes are lobes.
fn check_nesting<E>(
    loops: &[Pending],
    pinches: &[Point2],
    may_lobe: &[bool],
    pay: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Vec<bool>, Halt<E>> {
    let Some((outer, holes)) = loops.split_first() else {
        return Ok(Vec::new());
    };
    let mut lobe = vec![false; holes.len()];
    // A point of the loop: its first vertex, or where that is a pinch (on another loop),
    // the first vertex that is none, else its first segment's middle (a circle's).
    let vertex = |l: &Pending| {
        let first = l.segments.first()?;
        let pinched = |p: Point2| crate::pinch::position(pinches, p).is_some();
        if !pinched(first.start()) {
            return Some(first.start());
        }
        l.segments
            .iter()
            .map(Segment::start)
            .find(|&p| !pinched(p))
            .or_else(|| Some(first.point_at(0.5)))
    };
    let both = |a: &Pending, b: &Pending| scan(a.segments.len() + b.segments.len());
    for (i, h) in holes.iter().enumerate() {
        pay(both(outer, h)).map_err(Halt::Ended)?;
        let Some(p) = vertex(h) else { continue };
        let w = winding(&outer.segments, p).ok_or(PlanarError::Undecided {
            in_loop: LoopId::Outer,
        })?;
        if w != 0 {
            continue;
        }
        if !may_lobe.get(i).copied().unwrap_or(false) {
            return Err(PlanarError::HoleOutside { hole: i }.into());
        }
        // outside the outer loop, and the outer loop outside it: a lobe
        pay(both(outer, h)).map_err(Halt::Ended)?;
        let Some(q) = vertex(outer) else { continue };
        let w = winding(&h.segments, q).ok_or(PlanarError::Undecided {
            in_loop: LoopId::Hole(i),
        })?;
        if w != 0 {
            return Err(PlanarError::HoleOutside { hole: i }.into());
        }
        if let Some(slot) = lobe.get_mut(i) {
            *slot = true;
        }
    }
    // A hole in another has its box inside the other's, so the boxes overlap: the box tree's
    // pairs, both ways round, in the order of (outer, inner).
    pay(scan(holes.iter().map(|h| h.segments.len()).sum())).map_err(Halt::Ended)?;
    let boxes: Vec<[f64; 4]> = holes.iter().map(|h| loop_box(&h.segments)).collect();
    let within = |i: usize, j: usize| match (boxes.get(i), boxes.get(j)) {
        (Some(bi), Some(bj)) => {
            bi[0] <= bj[0] && bj[1] <= bi[1] && bi[2] <= bj[2] && bj[3] <= bi[3]
        }
        _ => false,
    };
    let mut nested: Vec<(usize, usize)> = candidate_pairs_until(&boxes, || pay(1))
        .map_err(Halt::Ended)?
        .into_iter()
        .flat_map(|(i, j)| [(i, j), (j, i)])
        .filter(|&(i, j)| within(i, j))
        .collect();
    nested.sort_unstable();
    for (i, j) in nested {
        let (Some(hi), Some(hj)) = (holes.get(i), holes.get(j)) else {
            continue;
        };
        pay(both(hi, hj)).map_err(Halt::Ended)?;
        let Some(p) = vertex(hj) else { continue };
        let w = winding(&hi.segments, p).ok_or(PlanarError::Undecided {
            in_loop: LoopId::Hole(i),
        })?;
        if w != 0 {
            return Err(PlanarError::HoleInHole { outer: i, inner: j }.into());
        }
    }
    Ok(lobe)
}

fn loop_box(segments: &[Segment]) -> [f64; 4] {
    segments.iter().map(|s| Shape::new(s).bbox(0.0)).fold(
        [
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ],
        |a, b| {
            [
                a[0].min(b[0]),
                a[1].max(b[1]),
                a[2].min(b[2]),
                a[3].max(b[3]),
            ]
        },
    )
}
