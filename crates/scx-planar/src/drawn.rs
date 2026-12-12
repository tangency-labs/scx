// Written for solidcorex. Apache-2.0.
//! A region from loops as a sketch draws them ([`Region::drawn`], PF2595): the pin's profile
//! takes two loop shapes that [`Region::new`] refuses, and here each is put in the form a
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
//!   name ([`Degenerate::Turns`](crate::Degenerate::Turns)), as before.
//!
//! A whole circle of the outer loop that lies outside it (a disc touching the outline from
//! outside, an outward lobe) is taken out the same way, and proved by the same checks to
//! touch the rest only at its seam, wedges clear, outside the outer loop with the outer loop
//! outside it. It bounds a region of its own ([`Drawn::lobes`]), joined to the first at the
//! seam ([`Drawn::joints`]): the pin's one face whose loop passes the vertex twice is two
//! faces sharing that vertex in scx's B-rep (a face's loop never passes a vertex twice).
//!
//! What is still refused, each by its typed cause: a loop of whole circles only, a circle
//! next to another circle, and a circle that bounds neither a hole of the region touching its
//! loop nor a lobe (an island inside a hole, a circle from a hole's loop outside the outer
//! loop, a circle round the whole outline): [`PlanarError::CircleWithOthers`]. Errors from the region's checks name the segments as
//! given.

use scx_num::units::Resolution;
use scx_num::vector2d::Point2;

use crate::error::{LoopId, PlanarError, SegmentRef};
use crate::region::{Pending, Region, check_numbers, close};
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
    /// parts. `None` past the region's loops or segments.
    #[must_use]
    pub fn given(&self, at: SegmentRef) -> Option<SegmentRef> {
        let l = match at.in_loop {
            LoopId::Outer => 0,
            LoopId::Hole(k) => k + 1,
        };
        self.from.get(l)?.get(at.segment).copied()
    }

    /// For each loop as built and each of its segments, whether it is a later part of the
    /// same given segment as the one before it (the parts of a halved cubic): the `joins`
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
    ///
    /// # Errors
    ///
    /// As [`Region::new`], naming the segments and loops as given;
    /// [`PlanarError::CircleWithOthers`] for a loop of circles only, a circle next to
    /// another, or a circle taken out that is neither a hole of the region touching its loop
    /// nor a lobe outside the outer loop.
    pub fn drawn(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
    ) -> Result<Drawn, PlanarError> {
        let r = res.zone().mm();
        let given: Vec<(LoopId, Vec<Segment>)> = core::iter::once((LoopId::Outer, outer))
            .chain(
                holes
                    .into_iter()
                    .enumerate()
                    .map(|(i, h)| (LoopId::Hole(i), h)),
            )
            .collect();
        let mut loops: Vec<Built> = Vec::with_capacity(given.len());
        // the circles taken out, each with the loop it came from and its place there
        let mut out: Vec<(Segment, SegmentRef)> = Vec::new();
        for (id, segments) in given {
            let mut l = Pending {
                id,
                segments,
                open: false,
            };
            check_numbers(&l, false)?;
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
                // each joint within the resolution, made exact: the segment before a circle
                // now ends at its seam; the one after starts there too
                close(&mut l, r)?;
                let mut segs = l.segments;
                for i in 0..n {
                    if let Some(&c @ Segment::Circle { .. }) = segs.get(i)
                        && let Some(after) = segs.get_mut((i + 1) % n)
                    {
                        *after = after.reversed().with_end(c.start()).reversed();
                    }
                }
                let mut kept = Built {
                    segments: Vec::with_capacity(n - circles),
                    from: Vec::with_capacity(n - circles),
                };
                for (i, s) in segs.into_iter().enumerate() {
                    let at = SegmentRef {
                        in_loop: id,
                        segment: i,
                    };
                    if circle(&s) {
                        out.push((s, at));
                    } else {
                        kept.segments.push(s);
                        kept.from.push(at);
                    }
                }
                loops.push(kept);
            } else {
                let from = (0..n)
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
        let given_holes = loops.len() - 1;
        for &(c, at) in &out {
            loops.push(Built {
                segments: vec![c],
                from: vec![at],
            });
        }
        for l in &mut loops {
            halved(l, r);
        }
        let from: Vec<Vec<SegmentRef>> = loops.iter().map(|l| l.from.clone()).collect();
        let all: Vec<Vec<Segment>> = loops.into_iter().map(|l| l.segments).collect();
        let (outer, holes) = match all.split_first() {
            Some((o, h)) => (o.clone(), h.to_vec()),
            None => (Vec::new(), Vec::new()),
        };
        let seams: Vec<_> = out.iter().map(|(c, _)| c.start()).collect();
        // a circle taken out of the outer loop may lie outside it: a lobe
        let may_lobe: Vec<bool> = (0..given_holes)
            .map(|_| false)
            .chain(out.iter().map(|(_, at)| at.in_loop == LoopId::Outer))
            .collect();
        let built = if seams.is_empty() {
            Region::new(outer, holes, res).map(|region| (region, Vec::new(), Vec::new()))
        } else {
            Region::parts(outer, holes, res, true, &may_lobe).and_then(|parts| {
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
        // the region's loops: the outer loop and the holes that are not lobes
        let is_lobe = |k: usize| lobes.iter().any(|&(i, _, _)| i == k);
        let main_from: Vec<Vec<SegmentRef>> = from
            .iter()
            .enumerate()
            .filter(|&(l, _)| l == 0 || !is_lobe(l - 1))
            .map(|(_, f)| f.clone())
            .collect();
        let main_loops = main_from.len();
        let lobe_from: Vec<SegmentRef> = lobes
            .iter()
            .filter_map(|&(i, _, _)| from.get(i + 1).and_then(|f| f.first()).copied())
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
            .map(|(_, l, turned)| Region::lobe(l, turned, res))
            .collect();
        Ok(Drawn {
            region,
            from: main_from,
            lobes,
            lobe_from,
            joints,
        })
    }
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
/// keeping the given segment it came from.
fn halved(l: &mut Built, r: f64) {
    let turns = |s: &Segment| {
        matches!(s, Segment::Cubic { .. } | Segment::Bezier(_))
            && s.exact_form(r).is_general()
            && !crate::general::cubic_turns_less_than_half(s)
    };
    if !l.segments.iter().any(turns) {
        return;
    }
    let mut segments = Vec::with_capacity(l.segments.len() + 1);
    let mut from = Vec::with_capacity(l.segments.len() + 1);
    for (&s, &at) in l.segments.iter().zip(&l.from) {
        let before = segments.len();
        if turns(&s) {
            crate::profiles::halves(s, crate::profiles::HALVINGS, &mut segments);
        } else {
            segments.push(s);
        }
        from.extend(core::iter::repeat_n(at, segments.len() - before));
    }
    l.segments = segments;
    l.from = from;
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
        let pair = |a: SegmentRef, b: SegmentRef| {
            let (a, b) = (self.at(a), self.at(b));
            if a <= b { (a, b) } else { (b, a) }
        };
        match e {
            PlanarError::NotFinite { at } => PlanarError::NotFinite { at: self.at(at) },
            PlanarError::OutOfRange { at } => PlanarError::OutOfRange { at: self.at(at) },
            PlanarError::Empty { in_loop } => PlanarError::Empty {
                in_loop: self.in_loop(in_loop),
            },
            PlanarError::CircleWithOthers { at } => {
                PlanarError::CircleWithOthers { at: self.at(at) }
            }
            PlanarError::Open {
                in_loop,
                joint,
                gap,
            } => {
                let at = self.at(SegmentRef {
                    in_loop,
                    segment: joint,
                });
                PlanarError::Open {
                    in_loop: at.in_loop,
                    joint: at.segment,
                    gap,
                }
            }
            PlanarError::Degenerate { at, why } => PlanarError::Degenerate {
                at: self.at(at),
                why,
            },
            PlanarError::Crossing { a, b } => {
                let (a, b) = pair(a, b);
                PlanarError::Crossing { a, b }
            }
            PlanarError::Touching { a, b } => {
                let (a, b) = pair(a, b);
                PlanarError::Touching { a, b }
            }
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
            PlanarError::Pinched { .. } | PlanarError::PointNotFinite => e,
        }
    }
}
