// Written for solidcorex. Apache-2.0.
//! Closed loops and regions: an outer loop with holes, validated once when built; and
//! polycurves, the segments of one open or closed run end to end ([`Polycurve`]), validated as a
//! loop is.

use scx_algo::box_tree::BoxTree;
use scx_num::certified::Verdict;
use scx_num::extent2d::Extent2d;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::cert::{IP, Iv, greater};
use crate::contact::{Contact, Shape, contact, point_apart};
use crate::error::{Degenerate, LoopId, PlanarError, SegmentRef};
use crate::segment::Segment;
use crate::winding::{orientation, signed_area, winding};

/// A closed loop: each segment ends exactly where the next (cyclically) starts.
#[derive(Debug, Clone, PartialEq)]
pub struct Loop {
    segments: Vec<Segment>,
}

impl Loop {
    /// Its segments in order.
    #[must_use]
    pub fn segments(&self) -> &[Segment] {
        &self.segments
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

    /// The number of turns it makes about `p` counter-clockwise, for a point off it.
    fn winding(&self, p: Point2) -> Option<i64> {
        winding(&self.segments, p)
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

/// A planar region: one outer loop, counter-clockwise, and holes inside it, clockwise;
/// no two segments cross or come within the resolution away from a shared joint, and no
/// hole lies in another. A region built by [`Region::with_pinches`] may have loops that
/// meet at single points, its [`pinches`](Region::pinches); one built by [`Region::new`]
/// has none.
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    outer: Loop,
    holes: Vec<Loop>,
    resolution: Resolution,
    outer_reversed: bool,
    holes_reversed: Vec<bool>,
    pinches: Vec<Point2>,
    /// Per pinch, the rays of the region's loops (as oriented) counter-clockwise round it.
    rays: Vec<Vec<crate::pinch::Ray>>,
}

/// A region with lobes ([`Region::parts`], for [`Region::drawn`]): the region of the outer
/// loop and the holes inside it, and the loops given as holes that lie outside the outer
/// loop instead, each touching the rest only at pinches. A lobe bounds a region of its own
/// joined to the first at those points.
pub(crate) struct Parts {
    /// The outer loop and the holes inside it, with the pinches where two of them meet.
    pub(crate) region: Region,
    /// Each lobe: its index among the holes given, its loop counter-clockwise, and whether
    /// that turned it.
    pub(crate) lobes: Vec<(usize, Loop, bool)>,
    /// The pinches where a lobe meets another loop, each with the rays of every loop
    /// counter-clockwise round it: the region's loops numbered as in it (the outer loop 0,
    /// hole `k` at `1 + k`), then the lobes in order.
    pub(crate) joints: Vec<(Point2, Vec<crate::pinch::Ray>)>,
}

/// A loop being checked: its id and its segments, and whether it is an open chain (no joint
/// from its last segment back to its first).
pub(crate) struct Pending {
    pub(crate) id: LoopId,
    pub(crate) segments: Vec<Segment>,
    pub(crate) open: bool,
}

/// A chain of segments end to end, open or closed, validated as [`Region::new`] validates a
/// loop: the profile of an open (uncapped) extrusion, whose walls make a sheet. Its segments
/// keep the order and direction they were given.
#[derive(Debug, Clone, PartialEq)]
pub struct Polycurve {
    segments: Vec<Segment>,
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
        close(&mut l, r)?;
        exact_forms(&mut l, r);
        check_degenerate(&l, r)?;
        let loops = [l];
        check_contacts(&loops, r, &[])?;
        let [l] = loops;
        Ok(Self {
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
    ///    segment's start. A cubic or ellipse arc proved a line or a circular arc within
    ///    `res` is then that line or arc ([`Segment::exact_form`]), its ends kept;
    /// 3. no segment is degenerate ([`PlanarError::Degenerate`]);
    /// 4. no two segments cross ([`PlanarError::Crossing`]) or touch
    ///    ([`PlanarError::Touching`]), within or between loops: a crossing anywhere is
    ///    reported before a touch, each as the least pair by loop and index. A loop of two
    ///    lines or arcs that lies within `res` of itself along its whole length (an arc and
    ///    its chord thinner than `res`) touches itself;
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
        Ok(Self::parts(outer, holes, res, pinched, &[])?.region)
    }

    /// The checks of [`Region::new`] (`pinched` false) or [`Region::with_pinches`], where hole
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
        pinched: bool,
        may_lobe: &[bool],
    ) -> Result<Parts, PlanarError> {
        let mut loops: Vec<Pending> = core::iter::once(Pending {
            id: LoopId::Outer,
            segments: outer,
            open: false,
        })
        .chain(holes.into_iter().enumerate().map(|(i, segments)| Pending {
            id: LoopId::Hole(i),
            segments,
            open: false,
        }))
        .collect();
        let r = res.zone().mm();
        for l in &loops {
            check_numbers(l, true)?;
        }
        for l in &mut loops {
            close(l, r)?;
            exact_forms(l, r);
        }
        for l in &loops {
            check_degenerate(l, r)?;
        }
        let pinches = if pinched {
            let segs: Vec<&[Segment]> = loops.iter().map(|l| l.segments.as_slice()).collect();
            crate::pinch::points(&segs)
        } else {
            Vec::new()
        };
        check_contacts(&loops, r, &pinches)?;
        if !pinches.is_empty() {
            let segs: Vec<(LoopId, &[Segment])> = loops
                .iter()
                .map(|l| (l.id, l.segments.as_slice()))
                .collect();
            crate::pinch::check_wedges(&segs, &pinches, r)?;
            let plain: Vec<&[Segment]> = segs.iter().map(|(_, l)| *l).collect();
            if let Some(at) = crate::pinch::ring(&plain, &pinches) {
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
                    return Err(PlanarError::Touching { a, b });
                }
            }
        }
        let lobe = check_nesting(&loops, &pinches, may_lobe)?;
        let mut out = loops.into_iter().map(|l| {
            let ccw = orientation(&l.segments).ok_or(PlanarError::Undecided { in_loop: l.id })?;
            Ok((l, ccw))
        });
        let (outer, outer_ccw) = out.next().ok_or(PlanarError::Empty {
            in_loop: LoopId::Outer,
        })??;
        let outer_reversed = !outer_ccw;
        let mut holes = Vec::new();
        let mut holes_reversed = Vec::new();
        let mut lobes = Vec::new();
        for (i, h) in out.enumerate() {
            let (h, ccw) = h?;
            if lobe.get(i).copied().unwrap_or(false) {
                lobes.push((i, oriented(h.segments, ccw), !ccw));
            } else {
                holes.push(oriented(h.segments, !ccw));
                holes_reversed.push(ccw);
            }
        }
        let outer = oriented(outer.segments, outer_ccw);
        let starts = |l: &Loop, p: Point2| l.segments.iter().any(|s| s.start() == p);
        // the region's own pinches, where two of its loops meet; the joints, where a lobe
        // meets another loop
        let own: Vec<Point2> = pinches
            .iter()
            .copied()
            .filter(|&p| {
                core::iter::once(&outer)
                    .chain(&holes)
                    .filter(|l| starts(l, p))
                    .count()
                    >= 2
            })
            .collect();
        let main: Vec<&[Segment]> = core::iter::once(outer.segments.as_slice())
            .chain(holes.iter().map(|h| h.segments.as_slice()))
            .collect();
        let mut rays = Vec::with_capacity(own.len());
        for &p in &own {
            rays.push(crate::pinch::order(&main, p, r)?);
        }
        let all: Vec<&[Segment]> = main
            .iter()
            .copied()
            .chain(lobes.iter().map(|(_, l, _)| l.segments.as_slice()))
            .collect();
        let mut joints = Vec::new();
        for &p in &pinches {
            if lobes.iter().any(|(_, l, _)| starts(l, p)) {
                joints.push((p, crate::pinch::order(&all, p, r)?));
            }
        }
        Ok(Parts {
            region: Self {
                outer,
                holes,
                resolution: res,
                outer_reversed,
                holes_reversed,
                pinches: own,
                rays,
            },
            lobes,
            joints,
        })
    }

    /// The region of a lobe ([`Parts::lobes`]): its loop, counter-clockwise, checked with the
    /// rest by [`Region::parts`], and whether that turned it.
    pub(crate) const fn lobe(outer: Loop, reversed: bool, res: Resolution) -> Self {
        Self {
            outer,
            holes: Vec::new(),
            resolution: res,
            outer_reversed: reversed,
            holes_reversed: Vec::new(),
            pinches: Vec::new(),
            rays: Vec::new(),
        }
    }

    /// A hole-free region whose outer loop the caller has proved valid without
    /// [`Region::new`]'s checks: closed exactly (each segment ends at the next one's start, a
    /// whole circle alone), counter-clockwise, no segment degenerate and no two touching at
    /// `res`. The cell planner's cells are copies of one checked outline moved by a lattice
    /// vector.
    pub(crate) const fn proved(outer: Vec<Segment>, res: Resolution) -> Self {
        Self {
            outer: Loop { segments: outer },
            holes: Vec::new(),
            resolution: res,
            outer_reversed: false,
            holes_reversed: Vec::new(),
            pinches: Vec::new(),
            rays: Vec::new(),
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
        let mut used: Vec<Vec<bool>> = loops.iter().map(|l| vec![false; l.len()]).collect();
        let mut walks = Vec::new();
        for (l, segs) in loops.iter().enumerate() {
            if segs.is_empty() || used.get(l).and_then(|u| u.first()).copied().unwrap_or(true) {
                continue;
            }
            let start = (l, 0usize);
            let mut cur = start;
            let mut walk = Vec::new();
            // every segment once: the walk ends back at its start
            let total: usize = loops.iter().map(|l| l.len()).sum();
            for _ in 0..total {
                if let Some(u) = used.get_mut(cur.0).and_then(|u| u.get_mut(cur.1)) {
                    *u = true;
                }
                walk.push(SegmentRef {
                    in_loop: id(cur.0),
                    segment: cur.1,
                });
                let n = loops.get(cur.0).map_or(1, |l| l.len().max(1));
                let end = loops
                    .get(cur.0)
                    .and_then(|l| l.get(cur.1))
                    .map(Segment::end);
                let at = end.and_then(|e| self.pinches.iter().position(|&p| p == e));
                let next = at
                    .and_then(|k| self.rays.get(k))
                    .and_then(|rays| {
                        let i = rays
                            .iter()
                            .position(|r| !r.leaving && r.in_loop == cur.0 && r.segment == cur.1)?;
                        let r = rays.get((i + rays.len() - 1) % rays.len())?;
                        r.leaving.then_some((r.in_loop, r.segment))
                    })
                    .unwrap_or((cur.0, (cur.1 + 1) % n));
                if next == start {
                    break;
                }
                cur = next;
            }
            walks.push(walk);
        }
        walks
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
        self.outer_reversed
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
        if !(p.x.is_finite() && p.y.is_finite()) {
            return Err(PlanarError::PointNotFinite);
        }
        let ip = IP::exact(p);
        let res = Iv::exact(self.resolution.zone().mm());
        let all = core::iter::once(&self.outer).chain(&self.holes);
        for l in all {
            for s in &l.segments {
                if point_apart(ip, &Shape::new(s), res) != Verdict::Yes {
                    return Ok(Place::Boundary);
                }
            }
        }
        let wind = |l: &Loop, id| l.winding(p).ok_or(PlanarError::Undecided { in_loop: id });
        if wind(&self.outer, LoopId::Outer)? == 0 {
            return Ok(Place::Outside);
        }
        for (i, h) in self.holes.iter().enumerate() {
            if wind(h, LoopId::Hole(i))? != 0 {
                return Ok(Place::Outside);
            }
        }
        Ok(Place::Inside)
    }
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

fn oriented(segments: Vec<Segment>, keep: bool) -> Loop {
    let segments = if keep {
        segments
    } else {
        segments.iter().rev().map(Segment::reversed).collect()
    };
    Loop { segments }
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

/// Checks each joint closes within `res` and makes it exact.
pub(crate) fn close(l: &mut Pending, res: f64) -> Result<(), PlanarError> {
    let n = l.segments.len();
    let res2 = Iv::exact(res).sq();
    let starts: Vec<Point2> = l.segments.iter().map(Segment::start).collect();
    // An open chain has no joint from its last segment back to its first.
    let joints = if l.open { n.saturating_sub(1) } else { n };
    for (j, (seg, next)) in l
        .segments
        .iter_mut()
        .zip(starts.iter().cycle().skip(1))
        .take(joints)
        .enumerate()
    {
        let gap2 = IP::exact(seg.end()).sub(IP::exact(*next)).norm2();
        if greater(gap2, res2) != Verdict::No {
            return Err(PlanarError::Open {
                in_loop: l.id,
                joint: j,
                gap: seg.end().distance(*next),
            });
        }
        *seg = seg.with_end(*next);
    }
    debug_assert_eq!(starts.len(), n);
    Ok(())
}

fn check_degenerate(l: &Pending, res: f64) -> Result<(), PlanarError> {
    let ires = Iv::exact(res);
    let res2 = ires.sq();
    for (i, s) in l.segments.iter().enumerate() {
        let at = SegmentRef {
            in_loop: l.id,
            segment: i,
        };
        let fail = |why| Err(PlanarError::Degenerate { at, why });
        if let Segment::Circle { radius, .. } = *s {
            // No ends: only the radius can be degenerate.
            if greater(Iv::exact(radius), ires) != Verdict::Yes {
                return fail(Degenerate::Radius);
            }
            continue;
        }
        if let Segment::Arc {
            centre, start, end, ..
        } = *s
        {
            let c = IP::exact(centre);
            let rs = IP::exact(start).sub(c).norm2().sqrt();
            let re = IP::exact(end).sub(c).norm2().sqrt();
            if greater(rs.hull(re), ires) != Verdict::Yes
                || greater(rs, ires) != Verdict::Yes
                || greater(re, ires) != Verdict::Yes
            {
                return fail(Degenerate::Radius);
            }
            let dr = rs - re;
            if greater(dr, ires) == Verdict::Yes || greater(-dr, ires) == Verdict::Yes {
                return fail(Degenerate::EndOffCircle);
            }
        }
        if let Some(why) = crate::general::degenerate(s, res) {
            return fail(why);
        }
        let len2 = IP::exact(s.end()).sub(IP::exact(s.start())).norm2();
        if greater(len2, res2) != Verdict::Yes {
            return fail(Degenerate::Short);
        }
    }
    Ok(())
}

/// The pairs `i < j` of segments whose boxes (grown by the resolution's reach) overlap,
/// ascending, from `scx-algo`'s box tree: `O(n log n)` to build, and a self-join whose cost
/// follows the overlapping pairs in both axes (a sweep on one axis costs `O(n^2)` when every
/// box spans the same `x`, a comb on its side). Every box is finite (the numbers are checked
/// first); were one not, every pair is a candidate.
pub(crate) fn candidate_pairs(boxes: &[[f64; 4]]) -> Vec<(usize, usize)> {
    let extents: Option<Vec<Extent2d>> = boxes
        .iter()
        .map(|b| Extent2d::from_bounds(b[0], b[2], b[1], b[3]))
        .collect();
    match extents {
        Some(e) => BoxTree::new(&e).self_pairs(0.0),
        None => (0..boxes.len())
            .flat_map(|i| (i + 1..boxes.len()).map(move |j| (i, j)))
            .collect(),
    }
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
    let mut loops: Vec<Pending> = core::iter::once(Pending {
        id: LoopId::Outer,
        segments: outer,
        open: false,
    })
    .chain(holes.into_iter().enumerate().map(|(i, segments)| Pending {
        id: LoopId::Hole(i),
        segments,
        open: false,
    }))
    .collect();
    let r = res.zone().mm();
    for l in &loops {
        check_numbers(l, true)?;
    }
    for l in &mut loops {
        close(l, r)?;
    }
    for l in &loops {
        check_degenerate(l, r)?;
    }
    let mut touching: Vec<(SegmentRef, SegmentRef)> = contacts(&loops, r, &[])
        .into_iter()
        .filter(|&(c, _, _)| c == Contact::Touching)
        .map(|(_, a, b)| (a, b))
        .collect();
    touching.sort_unstable();
    Ok(touching)
}

/// Every pair of segments not proved apart, with its contact, the lesser reference first.
fn contacts(
    loops: &[Pending],
    res: f64,
    pinches: &[Point2],
) -> Vec<(Contact, SegmentRef, SegmentRef)> {
    // Every segment, flattened, with its reference, its shape and its box.
    let mut refs = Vec::new();
    let mut shapes = Vec::new();
    let mut boxes = Vec::new();
    let mut lens = Vec::new();
    for l in loops {
        lens.push(l.segments.len());
        for (i, s) in l.segments.iter().enumerate() {
            let shape = Shape::new(s);
            refs.push(SegmentRef {
                in_loop: l.id,
                segment: i,
            });
            boxes.push(shape.bbox(3.0 * res));
            shapes.push((shape, *s));
        }
    }
    let mut found = Vec::new();
    for (i, j) in candidate_pairs(&boxes) {
        let (Some(&ra), Some(&rb), Some((sa, ga)), Some((sb, gb))) =
            (refs.get(i), refs.get(j), shapes.get(i), shapes.get(j))
        else {
            continue;
        };
        let joints = shared_joints(ra, ga, rb, gb, loops, pinches);
        let c = contact(sa, sb, &joints, res);
        if c == Contact::Apart {
            continue;
        }
        let (a, b) = if ra <= rb { (ra, rb) } else { (rb, ra) };
        found.push((c, a, b));
    }
    for l in loops {
        if sliver(l, res) {
            let at = |segment| SegmentRef {
                in_loop: l.id,
                segment,
            };
            found.push((Contact::Touching, at(0), at(1)));
        }
    }
    found
}

/// Whether `l` is a closed loop of two lines or arcs on the same two joints that lies within
/// `res` of itself along its whole length. Both segments are symmetric about the bisector of
/// the chord they share, so their middles, both on it, are where they are farthest apart.
/// The pair test cannot see such a loop when every point is within the joints' reach (an arc
/// of large radius and its chord, PF1605): the events there belong to the joints.
fn sliver(l: &Pending, res: f64) -> bool {
    let [a, b] = l.segments.as_slice() else {
        return false;
    };
    let simple = |s: &Segment| matches!(s, Segment::Line { .. } | Segment::Arc { .. });
    if l.open || !simple(a) || !simple(b) || a.end() != b.start() || b.end() != a.start() {
        return false;
    }
    let gap2 = IP::exact(a.point_at(0.5))
        .sub(IP::exact(b.point_at(0.5)))
        .norm2();
    greater(gap2, Iv::exact(res).sq()) != Verdict::Yes
}

fn check_contacts(loops: &[Pending], res: f64, pinches: &[Point2]) -> Result<(), PlanarError> {
    let mut worst: Option<(Contact, SegmentRef, SegmentRef)> = None;
    for (c, a, b) in contacts(loops, res, pinches) {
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
    let Some(l) = loops.iter().find(|l| l.id == ra.in_loop) else {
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
fn check_nesting(
    loops: &[Pending],
    pinches: &[Point2],
    may_lobe: &[bool],
) -> Result<Vec<bool>, PlanarError> {
    let Some((outer, holes)) = loops.split_first() else {
        return Ok(Vec::new());
    };
    let mut lobe = vec![false; holes.len()];
    // A point of the loop: its first vertex, or where that is a pinch (on another loop),
    // the first vertex that is none, else its first segment's middle (a circle's).
    let vertex = |l: &Pending| {
        let first = l.segments.first()?;
        if pinches.is_empty() || !pinches.contains(&first.start()) {
            return Some(first.start());
        }
        l.segments
            .iter()
            .map(Segment::start)
            .find(|p| !pinches.contains(p))
            .or_else(|| Some(first.point_at(0.5)))
    };
    for (i, h) in holes.iter().enumerate() {
        let Some(p) = vertex(h) else { continue };
        let w = winding(&outer.segments, p).ok_or(PlanarError::Undecided {
            in_loop: LoopId::Outer,
        })?;
        if w != 0 {
            continue;
        }
        if !may_lobe.get(i).copied().unwrap_or(false) {
            return Err(PlanarError::HoleOutside { hole: i });
        }
        // outside the outer loop, and the outer loop outside it: a lobe
        let Some(q) = vertex(outer) else { continue };
        let w = winding(&h.segments, q).ok_or(PlanarError::Undecided {
            in_loop: LoopId::Hole(i),
        })?;
        if w != 0 {
            return Err(PlanarError::HoleOutside { hole: i });
        }
        if let Some(slot) = lobe.get_mut(i) {
            *slot = true;
        }
    }
    // A hole in another has its box inside the other's, so the boxes overlap: the box tree's
    // pairs, both ways round, in the order of (outer, inner).
    let boxes: Vec<[f64; 4]> = holes.iter().map(|h| loop_box(&h.segments)).collect();
    let within = |i: usize, j: usize| match (boxes.get(i), boxes.get(j)) {
        (Some(bi), Some(bj)) => {
            bi[0] <= bj[0] && bj[1] <= bi[1] && bi[2] <= bj[2] && bj[3] <= bi[3]
        }
        _ => false,
    };
    let mut nested: Vec<(usize, usize)> = candidate_pairs(&boxes)
        .into_iter()
        .flat_map(|(i, j)| [(i, j), (j, i)])
        .filter(|&(i, j)| within(i, j))
        .collect();
    nested.sort_unstable();
    for (i, j) in nested {
        let (Some(hi), Some(p)) = (holes.get(i), holes.get(j).and_then(vertex)) else {
            continue;
        };
        let w = winding(&hi.segments, p).ok_or(PlanarError::Undecided {
            in_loop: LoopId::Hole(i),
        })?;
        if w != 0 {
            return Err(PlanarError::HoleInHole { outer: i, inner: j });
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
