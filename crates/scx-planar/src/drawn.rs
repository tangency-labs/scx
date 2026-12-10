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
//! What is still refused, each by its typed cause: a loop of whole circles only, a circle
//! next to another circle, and a circle that does not bound a hole of the region touching its
//! loop (a lobe outward from the outer loop, an island inside a hole):
//! [`PlanarError::CircleWithOthers`]. Errors from the region's checks name the segments as
//! given.

use scx_num::units::Resolution;

use crate::error::{LoopId, PlanarError, SegmentRef};
use crate::region::{Pending, Region, check_numbers, close};
use crate::segment::Segment;

/// A region built from loops as drawn ([`Region::drawn`]): the region, and for each of its
/// segments the segment given that it was made from.
#[derive(Debug, Clone, PartialEq)]
pub struct Drawn {
    region: Region,
    from: Vec<Vec<SegmentRef>>,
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

    /// The region, taken.
    #[must_use]
    pub fn into_region(self) -> Region {
        self.region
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
    /// is [`Region::new`]'s region, every segment its own.
    ///
    /// # Errors
    ///
    /// As [`Region::new`], naming the segments and loops as given;
    /// [`PlanarError::CircleWithOthers`] for a loop of circles only, a circle next to
    /// another, or a circle taken out that is not a hole of the region touching its loop.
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
        let built = if seams.is_empty() {
            Region::new(outer, holes, res)
        } else {
            Region::with_pinches(outer, holes, res).and_then(|region| {
                // a pinch away from a circle's seam is a touch the loops as given do not
                // draw: refused as Region::new refuses it
                match region.pinches().iter().find(|p| !seams.contains(p)) {
                    Some(&p) => Err(touch_at(&all, p)),
                    None => Ok(region),
                }
            })
        };
        let map = Map {
            from: &from,
            given_holes,
        };
        match built {
            Ok(region) => Ok(Drawn { region, from }),
            Err(e) => Err(map.error(e)),
        }
    }
}

/// The touch at `p`, a point where segments of two of `loops` (as built) start:
/// [`PlanarError::Touching`] naming the first two.
fn touch_at(loops: &[Vec<Segment>], p: scx_num::vector2d::Point2) -> PlanarError {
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
            PlanarError::Pinched { .. } => e,
        }
    }
}
