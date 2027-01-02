// Written for solidcorex. Apache-2.0.
//! A region from loops as a sketch draws them ([`Region::drawn`], PF2595): the pin's profile
//! takes loop shapes that [`Region::new`] refuses, and here each is put in the form a
//! region holds, with a map from the region's segments back to the ones given.
//!
//! - **A whole circle in a loop with other segments**, the loop running into the circle at
//!   its seam, round it, and on from the same point (a hook whose opening touches the post:
//!   SolidCraft's profile finder joins a hole touching the outer loop into it, as the pin's
//!   `p2::join_touching_loops` does, WR-405). The pin builds that loop as it is, its boundary
//!   passing the vertex twice (its `prism::profile::simple_loops` splits such a loop where
//!   it repeats a point). Here the circle is taken out as a loop of its own touching the rest
//!   at its seam, a pinch ([`Region::with_pinches`]), which proves the touch is that one
//!   point and the two loops' wedges there do not interleave. The rest of the loop keeps its
//!   joint at the seam exactly.
//! - **A cubic or Bézier not proved to turn less than a half turn** (an SVG outline's cubic
//!   whose tangent sweeps past a half turn; the pin's `check_regions` asks only that a
//!   free-form piece is finite with its ends apart). It is halved
//!   (`profiles::halves`, at most `profiles::HALVINGS` deep) until each
//!   part is proved to turn less, the parts meeting exactly at the cuts. A part still not
//!   proved past that (a cusp, where the tangent vanishes inside) is kept and refused by
//!   name ([`Degenerate::Turns`](crate::Degenerate::Turns)), as before. A cubic that crosses
//!   itself is refused before it is halved ([`PlanarError::Touching`], the segment named
//!   twice): a small loop at the cut is within the reach of the halves' joint, which their
//!   contact does not look into (issue #738).
//!
//! - **Loops that touch part way along their segments** (PF10442: a hole against the side of a
//!   slot, two holes side by side, a hole's corner on the outline, an outline that comes back to
//!   its own side). Each gets a vertex at the touch ([`crate::drawn_touches`]), and the region a
//!   pinch there, as where the loops were drawn with that vertex. Joints at the touch, or beside it
//!   on the same line or circle, change nothing (PF13361). Only a touch to rounding is one:
//!   loops nearer each other than the resolution that do not meet are refused as before
//!   ([`PlanarError::Touching`]), as closing the gap would move a side. The pin's profile takes
//!   such loops as they are and puts no edge at the touch in the solid, which its own full check
//!   then refuses.
//!
//! A whole circle of the outer loop that lies outside it (a disc touching the outline from
//! outside, an outward lobe) is taken out the same way, and proved by the same checks to
//! touch the rest only at its seam, wedges clear, outside the outer loop with the outer loop
//! outside it. It bounds a region of its own ([`Drawn::lobes`]), joined to the first at the
//! seam ([`Drawn::joints`]): the pin's one face whose loop passes the vertex twice is two
//! faces sharing that vertex in scx's B-rep (a face's loop never passes a vertex twice).
//!
//! What is still refused, each by its typed cause: a loop of whole circles only, a circle
//! next to another circle, loops whose touches cut the region in two (a hole from one side of a plate
//! to the other) or join two parts of the material, and a circle that bounds neither a hole of the region touching its
//! loop nor a lobe (an island inside a hole, a circle from a hole's loop outside the outer
//! loop, a circle round the whole outline): [`PlanarError::CircleWithOthers`]. Errors from the region's checks name the segments as
//! given.

use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::error::{LoopId, PlanarError, SegmentRef};
use crate::own_crossing::crosses_itself;
use crate::region::{Meet, Pending, Region, check_numbers, close};
use crate::segment::Segment;

/// A region built from loops as drawn ([`Region::drawn`]): the region, and for each of its
/// segments the segment given that it was made from; and its lobes, whole circles of the
/// outer loop that lie outside it, each a region of its own joined to the rest at its seam.
#[derive(Debug, Clone, PartialEq)]
pub struct Drawn {
    region: Region,
    from: Vec<Vec<SegmentRef>>,
    lobes: Vec<Region>,
    lobe_from: Vec<SegmentRef>,
    joints: Vec<LobeJoint>,
}

/// A point where a lobe of a [`Drawn`] meets another of its loops ([`Drawn::joints`]), with
/// the segments of every component there counter-clockwise round it, as certified when the
/// profile was built (as [`Region::pinch_rays`] for one region's own pinches).
#[derive(Debug, Clone, PartialEq)]
pub struct LobeJoint {
    /// The point: exactly where a segment of each loop through it starts.
    pub at: Point2,
    /// The segments at it, counter-clockwise round it.
    pub rays: Vec<LobeRay>,
}

/// One segment at a [`LobeJoint`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct LobeRay {
    /// Its component: 0 the region ([`Drawn::region`]), `1 + j` lobe `j` ([`Drawn::lobes`]).
    pub component: usize,
    /// The segment, in its component's region as oriented there.
    pub at: SegmentRef,
    /// Whether it leaves the joint (starts there); else it arrives.
    pub leaving: bool,
}

impl Drawn {
    /// The region. Its loops and segments are numbered as given to [`Region::new`] (the
    /// outer loop, then the holes, each segment in the order the loop was built in, before
    /// the region turned any loop), which is how operations on it number their results
    /// (`scx_make::ExtrudeFaces::walls`); [`Drawn::given`] maps those numbers back.
    #[must_use]
    pub const fn region(&self) -> &Region {
        &self.region
    }

    /// The region, taken, when the profile is that one region.
    ///
    /// # Errors
    ///
    /// [`PlanarError::CircleWithOthers`] naming the first lobe's circle as given, when the
    /// profile has lobes ([`Drawn::lobes`]): the region alone is not all of it.
    pub fn into_region(self) -> Result<Region, PlanarError> {
        match self.lobe_from.first() {
            Some(&at) => Err(PlanarError::CircleWithOthers { at }),
            None => Ok(self.region),
        }
    }

    /// The lobes: the whole circles of the outer loop that lie outside it (a disc touching
    /// the outline from outside, drawn as one loop through the touch twice, as the pin's
    /// `prism::profile` builds it), each the region of its one circle, counter-clockwise. A
    /// lobe meets the rest only at its seam ([`Drawn::joints`]); the profile is the region
    /// and its lobes together, a shape whose components touch at points. Empty for a profile
    /// with none.
    #[must_use]
    pub fn lobes(&self) -> &[Region] {
        &self.lobes
    }

    /// The circle given that lobe `j` was taken out of. `None` past the last lobe.
    #[must_use]
    pub fn lobe_given(&self, j: usize) -> Option<SegmentRef> {
        self.lobe_from.get(j).copied()
    }

    /// The points where a lobe meets another loop, in `(x, y)` order, each with the segments
    /// of every component through it in radial order. A point where only the region's own
    /// loops meet is one of [`Region::pinches`], not a joint.
    #[must_use]
    pub fn joints(&self) -> &[LobeJoint] {
        &self.joints
    }

    /// The segment given that segment `segment` of loop `in_loop` (numbered as built,
    /// [`Drawn::region`]) was made from: itself where it was given as it is, the circle
    /// where a circle was taken out into a loop of its own, the cubic where it is one of its
    /// parts, the ellipse arc where it is one it was split into to end at its joint. `None` past the region's loops or segments.
    #[must_use]
    pub fn given(&self, at: SegmentRef) -> Option<SegmentRef> {
        let l = match at.in_loop {
            LoopId::Outer => 0,
            LoopId::Hole(k) => k + 1,
        };
        self.from.get(l)?.get(at.segment).copied()
    }

    /// For each loop as built and each of its segments, whether it is a later part of the
    /// same given segment as the one before it (the parts of a halved cubic or a split ellipse arc): the `joins`
    /// `scx_make::extrude_joined` takes, so the parts make the one wall the given cubic
    /// does. A loop's first segment never joins its last.
    #[must_use]
    pub fn joins(&self) -> Vec<Vec<bool>> {
        self.from
            .iter()
            .map(|l| {
                (0..l.len())
                    .map(|i| i > 0 && l.get(i - 1) == l.get(i))
                    .collect()
            })
            .collect()
    }
}

/// A loop being put in a region's form: its segments, each with the given segment it came
/// from.
struct Built {
    segments: Vec<Segment>,
    from: Vec<SegmentRef>,
}

impl Region {
    /// The region bounded by loops as a sketch draws them (PF2595): [`Region::new`]'s
    /// region, where a whole circle in a loop with other segments is taken out as a loop
    /// touching the rest at its seam ([`Region::pinches`]), and a cubic or Bézier not proved
    /// to turn less than a half turn is halved until each part is. A profile with neither
    /// is [`Region::new`]'s region, every segment its own. A whole circle of the outer loop
    /// that lies outside it is a lobe ([`Drawn::lobes`]), a region of its own joined to the
    /// rest at its seam ([`Drawn::joints`]).
    /// Loops that touch part way along their segments, or one that touches itself there, get a
    /// vertex at the touch, a pinch: the pieces of a segment on either side of it are both of the
    /// one given ([`Drawn::given`]).
    ///
    /// A vertex already in the drawing is kept. The side through it may move by the accepted gap. For a
    /// computed point the area change at that point is limited on straight sides. Curves use a distance
    /// test and their new controls are rounded. These tests give no total area error against the input.
    /// A touch may be refused if a suitable point or valid split cannot be found, also after a loop is
    /// rotated or reversed.
    ///
    /// # Errors
    ///
    /// As [`Region::new`], naming the segments and loops as given: a cubic that crosses itself
    /// is [`PlanarError::Touching`] with that cubic as both segments;
    /// [`PlanarError::CircleWithOthers`] for a loop of circles only, a circle next to
    /// another, or a circle taken out that is neither a hole of the region touching its loop
    /// nor a lobe outside the outer loop.
    pub fn drawn(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
    ) -> Result<Drawn, PlanarError> {
        let r = res.zone().mm();
        let read = Reading { tol: r, near: r };
        let given = numbered(outer, holes)?;
        let Some(met) = crate::drawn_touches::met(&given, r) else {
            return Self::drawn_loops(given, read, res, Meet::Drawn, |at| at);
        };
        let name = |at: SegmentRef| {
            let of = match at.in_loop {
                LoopId::Outer => met.from.first(),
                LoopId::Hole(k) => met.from.get(k + 1),
            };
            let segment = of.and_then(|l| l.get(at.segment)).copied();
            SegmentRef {
                segment: segment.unwrap_or(at.segment),
                ..at
            }
        };
        Self::drawn_loops(met.loops, read, res, Meet::Drawn, name).map_err(|e| e.renamed(name))
    }

    /// [`Region::drawn`] with the loops read at `read` ([`Reading`]): each loop closed within
    /// `read.near` and split where it passes a point twice by `read`'s rule; the region's
    /// checks are at `res`. A touch part way along a segment is not looked for: `read` says which
    /// points of such loops are one, past the resolution too, and two corners it reads as one can
    /// each lie nearer than the resolution to the side at the other. For the same reason two sides at a
    /// pinch are not asked whether they meet again beside it ([`Meet::Made`]).
    pub(crate) fn drawn_reading(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        read: Reading,
        res: Resolution,
    ) -> Result<Drawn, PlanarError> {
        Self::drawn_loops(numbered(outer, holes)?, read, res, Meet::Made, |at| at)
    }

    /// The region of [`Region::drawn`] and [`Region::drawn_reading`], of loops whose numbers are
    /// checked ([`numbered`]). `name` gives the segment given that one of `given` is or is a piece
    /// of; what the region records is by it, and an error names the segments of `given`. `meet` is
    /// how the region's loops may meet where they do.
    fn drawn_loops(
        given: Vec<Pending>,
        read: Reading,
        res: Resolution,
        meet: Meet,
        name: impl Fn(SegmentRef) -> SegmentRef,
    ) -> Result<Drawn, PlanarError> {
        let r = res.zone().mm();
        let mut loops: Vec<Built> = Vec::with_capacity(given.len());
        // the circles taken out, each with the loop it came from and its place there
        let mut out: Vec<(Segment, SegmentRef)> = Vec::new();
        // the holes split off a loop passing a point twice, and the points it was split at
        let mut extra: Vec<Built> = Vec::new();
        let mut seams: Vec<Point2> = Vec::new();
        for mut l in given {
            let id = l.id;
            let circle = |s: &Segment| matches!(s, Segment::Circle { .. });
            let n = l.segments.len();
            let circles = l.segments.iter().filter(|s| circle(s)).count();
            if n > 1 && circles > 0 {
                let first = l.segments.iter().position(circle).unwrap_or(0);
                let at = SegmentRef {
                    in_loop: id,
                    segment: first,
                };
                let next_is_circle = (0..n).any(|i| {
                    l.segments.get(i).is_some_and(circle)
                        && l.segments.get((i + 1) % n).is_some_and(circle)
                });
                if circles == n || next_is_circle {
                    return Err(PlanarError::CircleWithOthers { at });
                }
                // each joint within the reading's closure, made exact: the segment before a
                // circle now ends at its seam; the one after starts there too
                let from = closed_from(&mut l, read.near)?;
                let mut kept = Built {
                    segments: Vec::with_capacity(n - circles),
                    from: Vec::with_capacity(n - circles),
                };
                for (segment, s) in from.into_iter().zip(l.segments) {
                    let at = SegmentRef {
                        in_loop: id,
                        segment,
                    };
                    if circle(&s) {
                        out.push((s, at));
                    } else {
                        kept.segments.push(s);
                        kept.from.push(at);
                    }
                }
                loops.push(kept);
            } else if n > 2
                && let Some(split) = split_at_repeats(&l, read, r)
            {
                // a loop passing a point twice: its simple pieces, pinched there
                seams.extend(split.at);
                let mut pieces = split.pieces.into_iter();
                if let Some(first) = pieces.next() {
                    loops.push(first);
                }
                extra.extend(pieces);
            } else {
                // each joint within the reading's closure made exact, so the checks at the
                // resolution see the loop closed as it was read
                let from = closed_from(&mut l, read.near)?
                    .into_iter()
                    .map(|segment| SegmentRef {
                        in_loop: id,
                        segment,
                    })
                    .collect();
                loops.push(Built {
                    segments: l.segments,
                    from,
                });
            }
        }
        loops.append(&mut extra);
        let given_holes = loops.len() - 1;
        for &(c, at) in &out {
            loops.push(Built {
                segments: vec![c],
                from: vec![at],
            });
        }
        for l in &mut loops {
            halved(l, r)?;
        }
        let from: Vec<Vec<SegmentRef>> = loops.iter().map(|l| l.from.clone()).collect();
        let all: Vec<Vec<Segment>> = loops.into_iter().map(|l| l.segments).collect();
        let (outer, holes) = match all.split_first() {
            Some((o, h)) => (o.clone(), h.to_vec()),
            None => (Vec::new(), Vec::new()),
        };
        seams.extend(out.iter().map(|(c, _)| c.start()));
        // loops given meeting at a vertex of each: the pin's reader takes them as drawn
        seams.extend(shared_vertices(&all, r));
        // a circle taken out of the outer loop may lie outside it: a lobe
        let may_lobe: Vec<bool> = (0..given_holes)
            .map(|_| false)
            .chain(out.iter().map(|(_, at)| at.in_loop == LoopId::Outer))
            .collect();
        let built = if seams.is_empty() {
            Region::new(outer, holes, res).map(|region| (region, Vec::new(), Vec::new()))
        } else {
            Region::parts(outer, holes, res, meet, &may_lobe).and_then(|parts| {
                // a pinch away from a circle's seam is a touch the loops as given do not
                // draw: refused as Region::new refuses it
                let pinches = parts.region.pinches().iter();
                match pinches
                    .chain(parts.joints.iter().map(|(p, _)| p))
                    .find(|p| !seams.contains(p))
                {
                    Some(&p) => Err(touch_at(&all, p)),
                    None => Ok((parts.region, parts.lobes, parts.joints)),
                }
            })
        };
        let map = Map {
            from: &from,
            given_holes,
        };
        let (region, lobes, joints) = built.map_err(|e| map.error(e))?;
        let from: Vec<Vec<SegmentRef>> = from
            .iter()
            .map(|l| l.iter().map(|&at| name(at)).collect())
            .collect();
        // the region's loops: the outer loop and the holes that are not lobes
        let is_lobe = |k: usize| lobes.iter().any(|&(i, _)| i == k);
        let main_from: Vec<Vec<SegmentRef>> = from
            .iter()
            .enumerate()
            .filter(|&(l, _)| l == 0 || !is_lobe(l - 1))
            .map(|(_, f)| f.clone())
            .collect();
        let main_loops = main_from.len();
        let lobe_from: Vec<SegmentRef> = lobes
            .iter()
            .filter_map(|&(i, _)| from.get(i + 1).and_then(|f| f.first()).copied())
            .collect();
        let joints = joints
            .into_iter()
            .map(|(at, rays)| LobeJoint {
                at,
                rays: rays
                    .into_iter()
                    .map(|r| {
                        let (component, in_loop) = if r.in_loop < main_loops {
                            let id = if r.in_loop == 0 {
                                LoopId::Outer
                            } else {
                                LoopId::Hole(r.in_loop - 1)
                            };
                            (0, id)
                        } else {
                            (1 + r.in_loop - main_loops, LoopId::Outer)
                        };
                        LobeRay {
                            component,
                            at: SegmentRef {
                                in_loop,
                                segment: r.segment,
                            },
                            leaving: r.leaving,
                        }
                    })
                    .collect(),
            })
            .collect();
        let lobes = lobes
            .into_iter()
            .map(|(_, l)| Region::lobe(l, res))
            .collect();
        // numbers of the given segments along each loop, one for a run of pieces of one
        let runs = |l: &Vec<SegmentRef>| {
            let mut at = 0;
            l.iter()
                .enumerate()
                .map(|(i, s)| {
                    let on = i.checked_sub(1).and_then(|b| l.get(b)) == Some(s);
                    at += usize::from(i > 0 && !on);
                    at
                })
                .collect()
        };
        Ok(Drawn {
            region: region.marked(main_from.iter().map(runs).collect()),
            from: main_from,
            lobes,
            lobe_from,
            joints,
        })
    }
}

/// The loops given, each with its name, their numbers checked.
fn numbered(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Result<Vec<Pending>, PlanarError> {
    core::iter::once((LoopId::Outer, outer))
        .chain((0..).map(LoopId::Hole).zip(holes))
        .map(|(id, segments)| {
            let l = Pending {
                id,
                segments,
                open: false,
            };
            check_numbers(&l, false).map(|()| l)
        })
        .collect()
}

/// [`close`], giving the index every segment had.
fn closed_from(l: &mut Pending, near: f64) -> Result<Vec<usize>, PlanarError> {
    let from = close(l, near)?;
    Ok(from.unwrap_or_else(|| (0..l.segments.len()).collect()))
}

/// The vertices where two of `loops` meet, each loop's own (within `r` of a vertex of
/// another loop): where they touch there the touch is drawn, a pinch (PF4605).
fn shared_vertices(loops: &[Vec<Segment>], r: f64) -> Vec<Point2> {
    let mut starts: Vec<(Point2, usize)> = loops
        .iter()
        .enumerate()
        .flat_map(|(l, segs)| segs.iter().map(move |s| (s.start(), l)))
        .collect();
    starts.sort_by(|a, b| a.0.x.total_cmp(&b.0.x));
    let mut at = Vec::new();
    for (i, &(p, l)) in starts.iter().enumerate() {
        for &(q, k) in starts
            .iter()
            .skip(i + 1)
            .take_while(|(q, _)| q.x - p.x <= r)
        {
            if k != l && p.distance(q) <= r {
                at.extend([p, q]);
            }
        }
    }
    at
}

/// A loop passing a point twice, split there ([`split_at_repeats`]).
struct Split {
    /// The pieces, the one the region keeps the loop's place for first.
    pieces: Vec<Built>,
    /// The points it was split at.
    at: Vec<Point2>,
}

/// The loop `l`, closed within `r`, split where it passes a point twice into loops that pass
/// every point once, as the pin's `prism::sheet::region_loops_with_data` splits each loop of a
/// profile (`prism::profile::simple_loops_with_data`): where segment `j`'s start lies within
/// `r` of an earlier segment `i`'s, segments `i..j` close a loop of their own and the rest, from
/// `j` round to `i`, another; the joints there are made exactly the point where `i` starts, or
/// the one point of the two starts where they are an isolated pair ([`isolated_pairs`], PF9999).
/// The search goes on over the pieces with their starts moved; that a pair's point matches no other
/// start given is what its isolation says.
/// The pin's pieces turning the loop's way are material and the others holes. Here a pinch
/// keeps them apart ([`Region::with_pinches`]), so the split is taken only where it leaves
/// what one region holds: an outer loop of one piece turning its way and holes inside it, or
/// a hole of pieces all turning its way. `None` where the loop passes no point twice, or
/// where its pieces are none of those (material touching material, an island in a hole, a
/// piece whose turning is undecided): the loop is then kept whole and refused as before.
fn split_at_repeats(l: &Pending, read: Reading, zone: f64) -> Option<Split> {
    // closing moves only ends, so the starts read here are the pieces' starts
    if !passes_twice(&l.segments, read.near) {
        return None;
    }
    let runs = short_runs(&l.segments, read.near);
    let mut closed = Pending {
        id: l.id,
        segments: l.segments.clone(),
        open: false,
    };
    let from = closed_from(&mut closed, read.near).ok()?;
    // the pin's rule: starts of one run of short segments are one point within `tol`, any
    // other two within `near`
    let near = |(a, i): (Point2, usize), (b, j): (Point2, usize)| {
        let run = |k: usize| runs.get(k).copied().flatten();
        let within = if run(i).is_some() && run(i) == run(j) {
            read.tol
        } else {
            read.near
        };
        a.distance(b) <= within
    };
    let given: Vec<(Segment, SegmentRef)> = closed
        .segments
        .into_iter()
        .zip(from)
        .map(|(s, segment)| {
            (
                s,
                SegmentRef {
                    in_loop: l.id,
                    segment,
                },
            )
        })
        .collect();
    let whole = crate::winding::orientation(&given.iter().map(|(s, _)| *s).collect::<Vec<_>>())?;
    let pairs = isolated_pairs(&given, read.near, zone);
    let mut todo = vec![given];
    let mut done: Vec<Vec<(Segment, SegmentRef)>> = Vec::new();
    let mut at: Vec<Point2> = Vec::new();
    while let Some(mut segs) = todo.pop() {
        let m = segs.len();
        // neighbours share their joint; a piece of two segments is a lens, no split
        let repeat = (0..m).find_map(|i| {
            let (s, from) = segs.get(i)?;
            let a = s.start();
            (i + 2..m)
                .filter(|&j| !(i == 0 && j + 1 == m))
                .find(|&j| {
                    segs.get(j)
                        .is_some_and(|(s, to)| near((a, from.segment), (s.start(), to.segment)))
                })
                .map(|j| (i, j, a))
        });
        let Some((i, j, a)) = repeat else {
            done.push(segs);
            continue;
        };
        let b = segs.get(j).map(|(s, _)| s.start());
        let pair = pairs
            .iter()
            .find(|q| q.ends == [a, b.unwrap_or(a)] || q.ends == [b.unwrap_or(a), a]);
        let p = pair.map_or(a, |q| q.at);
        if !at.contains(&p) {
            at.push(p);
        }
        let mut rest: Vec<(Segment, SegmentRef)> = segs.split_off(j);
        let mut inner: Vec<(Segment, SegmentRef)> = segs.split_off(i);
        // the joints at the repeat made exactly that point, the pieces of a segment split to
        // end there keeping the segment they came from
        let named = |(s, from): (Segment, SegmentRef), ends| {
            let moved = s.moved_to(ends);
            let pieces = moved.segments().iter().map(|&s| (s, from));
            pieces.collect::<Vec<_>>()
        };
        if let Some(last) = inner.pop() {
            inner.extend(named(last, [last.0.start(), p]));
        }
        if let Some(&first) = rest.first() {
            rest.splice(..1, named(first, [p, first.0.end()]));
        }
        let mut rest: Vec<(Segment, SegmentRef)> = rest.into_iter().chain(segs).collect();
        if pair.is_some() {
            // the earlier start moves too: the segment leaving it and the one that ends there
            if let Some(&first) = inner.first() {
                inner.splice(..1, named(first, [p, first.0.end()]));
            }
            if let Some(last) = rest.pop() {
                rest.extend(named(last, [last.0.start(), p]));
            }
        }
        todo.push(inner);
        todo.push(rest);
    }
    if at.is_empty() {
        return None;
    }
    let mut same = Vec::new();
    let mut other = Vec::new();
    for piece in done {
        let turn = crate::winding::orientation(&piece.iter().map(|(s, _)| *s).collect::<Vec<_>>())?;
        if turn == whole {
            same.push(piece);
        } else {
            other.push(piece);
        }
    }
    let first = |p: &Vec<(Segment, SegmentRef)>| p.iter().map(|(_, a)| a.segment).min();
    same.sort_by_key(first);
    other.sort_by_key(first);
    let pieces = match l.id {
        // one outline and the holes it was joined to
        LoopId::Outer if same.len() == 1 => same.into_iter().chain(other).collect::<Vec<_>>(),
        // holes touching
        LoopId::Hole(_) if other.is_empty() => same,
        _ => return None,
    };
    // each piece from the given segment it holds first, so its numbering follows the given
    let pieces = pieces
        .into_iter()
        .map(|mut piece| {
            if let Some(k) = (0..piece.len()).min_by_key(|&k| piece.get(k).map(|(_, a)| a.segment))
            {
                piece.rotate_left(k);
            }
            let (segments, from) = piece.into_iter().unzip();
            Built { segments, from }
        })
        .collect();
    Some(Split { pieces, at })
}

/// Two starts of a loop read as one point, and that point.
struct Pair {
    ends: [Point2; 2],
    at: Point2,
}

/// The pairs of `segs`' starts more than `zone` and at most `near` apart that no other start has
/// to do with: none within `near` of either or of the point they are read as ([`opened_at`], else
/// their middle), nor the point of another such pair within `near` of theirs. These tests are what
/// keeps a pair's point from matching another of the starts given (one that [`Segment::moved_to`]
/// adds, splitting an ellipse, is not among them). The point is the same whichever way the loop runs
/// and wherever it starts (PF9999: the two ends of an opened corner, met in opposite orders on the two
/// faces of a cut). Any other group, three starts or a chain, keeps the first start its loop comes
/// to, and so depends on that order.
///
/// Read once from the starts as given, before any joint is moved; none where `near` is no more than
/// the zone, as in [`Region::drawn`].
fn isolated_pairs(segs: &[(Segment, SegmentRef)], near: f64, zone: f64) -> Vec<Pair> {
    if near <= zone {
        return Vec::new();
    }
    let starts: Vec<Point2> = segs.iter().map(|(s, _)| s.start()).collect();
    let within = |p: Point2| {
        let starts = starts.iter().enumerate();
        starts
            .filter(move |(_, q)| p.distance(**q) <= near)
            .map(|(k, _)| k)
    };
    let mut pairs = Vec::new();
    for (i, &a) in starts.iter().enumerate() {
        let mut others = within(a).filter(|&k| k != i);
        let (Some(j), None) = (others.next(), others.next()) else {
            continue;
        };
        let Some(&b) = starts.get(j).filter(|b| i < j && a.distance(**b) > zone) else {
            continue;
        };
        let at = opened_at(segs, [i, j], near, zone).unwrap_or_else(|| a.midpoint(b));
        if within(b).chain(within(at)).all(|k| k == i || k == j) {
            pairs.push(Pair { ends: [a, b], at });
        }
    }
    let points: Vec<Point2> = pairs.iter().map(|q| q.at).collect();
    pairs.retain(|q| points.iter().filter(|p| q.at.distance(**p) <= near).count() == 1);
    pairs
}

/// The point the corner was at whose two ends the starts `at` of `segs` are, where two thin ends of
/// material met there and were opened: each side of either end then stops short of that point, at its
/// own foot, and the four sides run on to it.
///
/// The two sides of an end stop at different feet, so whoever closed the loop moved one of them to
/// the other's: at both joints the side that leaves, or at both the one that arrives. The two sides
/// that kept their feet run on, past their ends, to meet at the corner; the two that were moved do
/// not. So the point is where the two arriving sides meet or the two leaving ones, whichever do so
/// beyond both their ends (by more than a hundredth of the zone, and within `near`). `None` where
/// neither pair does or both do. A side that bends is read by its tangent there. The side departs from
/// that by less than the square of `near` over its radius, which is the local deviation of one side and
/// no bound on the point: where the two sides cross at a small angle, the point's error can grow by the
/// reciprocal of the angle's sine.
///
/// Each end was taken back as far off its two sides as the other, so how far a side ran back and
/// the angle at its end say how far the other's did. Where that is off by more than the zone the four
/// sides never met in one point (a cut whose corner lay that much beside the line), the other
/// face would name another one, and the answer is `None` too.
///
/// The middle of the two starts is no substitute: with the moved sides the other way round, as on
/// the other face of the same cut, it is another point by up to the zone, and a line across a shallow
/// side then meets the two readings of it several zones apart.
fn opened_at(
    segs: &[(Segment, SegmentRef)],
    at: [usize; 2],
    near: f64,
    zone: f64,
) -> Option<Point2> {
    let (n, [i, j]) = (segs.len(), at);
    let unit =
        |v: Vec2| Some(v * (1.0 / v.length())).filter(|u| u.x.is_finite() && u.y.is_finite());
    // where a side of the joint at `k` ends there, and the way it would run on
    let arriving = |k: usize| {
        let (s, _) = segs.get((k + n - 1) % n)?;
        Some((s.end(), unit(s.derivative_at(1.0))?))
    };
    let leaving = |k: usize| {
        let (s, _) = segs.get(k)?;
        Some((s.start(), unit(s.derivative_at(0.0))? * -1.0))
    };
    // the tangent of half the angle the material fills at the joint at `k`
    let slope = |k: usize| {
        let ((_, u), (_, v)) = (arriving(k)?, leaving(k)?);
        Some((u - v).length() / (u + v).length())
    };
    let slopes = slope(i).zip(slope(j));
    let meet = |a: Option<(Point2, Vec2)>, b: Option<(Point2, Vec2)>| {
        let ((p, u), (q, v), (at_a, at_b)) = (a?, b?, slopes?);
        let (d, turn) = (q - p, u.cross(v));
        let (on_a, on_b) = (d.cross(v) / turn, d.cross(u) / turn);
        let beyond = |t: f64| t > 0.01 * zone && t <= near;
        let (as_b, as_a) = (on_b * at_b / at_a, on_a * at_a / at_b);
        let one = (on_a - as_b).abs() <= zone && (on_b - as_a).abs() <= zone;
        (beyond(on_a) && beyond(on_b) && one).then(|| p + u * on_a)
    };
    match (meet(arriving(i), arriving(j)), meet(leaving(i), leaving(j))) {
        (Some(p), None) | (None, Some(p)) => Some(p),
        _ => None,
    }
}

/// How near two points of a loop are read as one: the pin's reader
/// (`prism::sheet::region_loops_with_data`) closes each joint within `near` (its `tol * 10`,
/// the closure `check_regions` allows) and takes two starts within `near` as one point, but two
/// starts of one run of segments no longer than `near` (`short_runs`) only within `tol`, the
/// caller's tolerance: along such a run the loop runs between its two ends rather than
/// passing a point twice. [`Region::drawn`] reads at the resolution, both the zone.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Reading {
    pub(crate) tol: f64,
    pub(crate) near: f64,
}

/// For each segment of the closed loop `segs`, the run of segments no longer than `near`
/// ([`crate::is_short`]) its start belongs to, if any: a short segment's start and end share
/// the run, as do a chain of them (the pin's `prism::sheet::short_runs`).
fn short_runs(segs: &[Segment], near: f64) -> Vec<Option<usize>> {
    let n = segs.len();
    let mut runs: Vec<Option<usize>> = vec![None; n];
    if n < 2 {
        return runs;
    }
    for (k, s) in segs.iter().enumerate() {
        if !crate::is_short(s, near) {
            continue;
        }
        let next = (k + 1) % n;
        let run = runs.get(k).copied().flatten().unwrap_or(k);
        let old = runs.get(next).copied().flatten();
        for r in &mut runs {
            if r.is_some() && *r == old {
                *r = Some(run);
            }
        }
        for i in [k, next] {
            if let Some(r) = runs.get_mut(i) {
                *r = Some(run);
            }
        }
    }
    runs
}

/// Whether two segments of `segs` that are not neighbours start within `r` of each other: the
/// starts in `x` order, each against those after it within `r` in `x`.
fn passes_twice(segs: &[Segment], r: f64) -> bool {
    let n = segs.len();
    let mut starts: Vec<(Point2, usize)> = segs.iter().map(Segment::start).zip(0..).collect();
    starts.sort_by(|a, b| a.0.x.total_cmp(&b.0.x));
    let apart = |i: usize, j: usize| {
        let d = i.abs_diff(j);
        d > 1 && d + 1 < n
    };
    starts.iter().enumerate().any(|(k, &(a, i))| {
        starts
            .iter()
            .skip(k + 1)
            .take_while(|(b, _)| b.x - a.x <= r)
            .any(|&(b, j)| apart(i, j) && a.distance(b) <= r)
    })
}

/// The touch at `p`, a point where segments of two of `loops` (as built) start:
/// [`PlanarError::Touching`] naming the first two.
fn touch_at(loops: &[Vec<Segment>], p: Point2) -> PlanarError {
    let mut at = loops.iter().enumerate().filter_map(|(l, segs)| {
        let segment = segs.iter().position(|s| s.start() == p)?;
        let in_loop = if l == 0 {
            LoopId::Outer
        } else {
            LoopId::Hole(l - 1)
        };
        Some(SegmentRef { in_loop, segment })
    });
    let a = at.next().unwrap_or(SegmentRef {
        in_loop: LoopId::Outer,
        segment: 0,
    });
    let b = at.next().unwrap_or(a);
    PlanarError::Touching { a, b }
}

/// Each general segment of `l` that is not a line or arc within `r` and not proved to turn
/// less than a half turn, halved until its parts are (`profiles::halves`), each part
/// keeping the given segment it came from. [`touches_itself`] for one that crosses itself.
fn halved(l: &mut Built, r: f64) -> Result<(), PlanarError> {
    halve_turning(&mut l.segments, &mut l.from, r)
        .map(|_| ())
        .map_err(touches_itself)
}

/// The refusal of the segment `at`, as given, that crosses itself: what the contact of its halves
/// says where the loop is large enough for them to find it.
pub(crate) const fn touches_itself(at: SegmentRef) -> PlanarError {
    PlanarError::Touching { a: at, b: at }
}

/// Each of `segments` that is a cubic or Bézier, not a line or arc within `r` and not proved to
/// turn less than a half turn, halved until its parts are (`profiles::halves`), each part with
/// the entry of `from` of the segment it is of. Whether any was.
///
/// # Errors
///
/// The entry of `from` of the first of them that crosses itself in a loop larger than `r`
/// ([`crosses_itself`]), nothing halved: where the cut falls in a small loop, the crossing is
/// within the reach of the halves' joint, and no later check looks there.
pub(crate) fn halve_turning<T: Copy>(
    segments: &mut Vec<Segment>,
    from: &mut Vec<T>,
    r: f64,
) -> Result<bool, T> {
    let turns = |s: &Segment| {
        matches!(s, Segment::Cubic { .. } | Segment::Bezier(_))
            && s.exact_form(r).is_general()
            && !crate::general::cubic_turns_less_than_half(s)
    };
    if !segments.iter().any(turns) {
        return Ok(false);
    }
    // One that turns less than a half turn cannot meet itself again.
    if let Some((_, &at)) = segments
        .iter()
        .zip(from.iter())
        .find(|&(s, _)| turns(s) && crosses_itself(s, r))
    {
        return Err(at);
    }
    let mut parts = Vec::with_capacity(segments.len() + 1);
    let mut of = Vec::with_capacity(segments.len() + 1);
    for (&s, &at) in segments.iter().zip(from.iter()) {
        let before = parts.len();
        if turns(&s) {
            crate::profiles::halves(s, crate::profiles::HALVINGS, &mut parts);
        } else {
            parts.push(s);
        }
        of.extend(core::iter::repeat_n(at, parts.len() - before));
    }
    let any = parts.len() > segments.len();
    *segments = parts;
    *from = of;
    Ok(any)
}

/// The loops as built, with the given segment each segment came from; holes past
/// `given_holes` are circles taken out.
struct Map<'a> {
    from: &'a [Vec<SegmentRef>],
    given_holes: usize,
}

impl Map<'_> {
    fn index(id: LoopId) -> usize {
        match id {
            LoopId::Outer => 0,
            LoopId::Hole(k) => k + 1,
        }
    }

    fn at(&self, at: SegmentRef) -> SegmentRef {
        self.from
            .get(Self::index(at.in_loop))
            .and_then(|l| l.get(at.segment))
            .copied()
            .unwrap_or(at)
    }

    fn in_loop(&self, id: LoopId) -> LoopId {
        self.from
            .get(Self::index(id))
            .and_then(|l| l.first())
            .map_or(id, |s| s.in_loop)
    }

    /// The circle taken out as built hole `k`, if it is one.
    fn circle(&self, k: usize) -> Option<SegmentRef> {
        if k < self.given_holes {
            return None;
        }
        self.from.get(k + 1).and_then(|l| l.first()).copied()
    }

    /// `e`, naming the loops and segments as given.
    fn error(&self, e: PlanarError) -> PlanarError {
        match e {
            PlanarError::Empty { in_loop } => PlanarError::Empty {
                in_loop: self.in_loop(in_loop),
            },
            PlanarError::HoleOutside { hole } => match self.circle(hole) {
                Some(at) => PlanarError::CircleWithOthers { at },
                None => e,
            },
            PlanarError::HoleInHole { outer, inner } => {
                match self.circle(inner).or_else(|| self.circle(outer)) {
                    Some(at) => PlanarError::CircleWithOthers { at },
                    None => e,
                }
            }
            PlanarError::Undecided { in_loop } => PlanarError::Undecided {
                in_loop: self.in_loop(in_loop),
            },
            e => e.renamed(|at| self.at(at)),
        }
    }
}
