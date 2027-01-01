// Written for solidcorex. Apache-2.0.
//! The offset of a region of lines and arcs as it is drafted, up to its first event
//! (research 78 §5, task TA1).
//!
//! A draft at angle `θ` moves every segment of a region to its left (into the region,
//! since the outer loop runs counter-clockwise and the holes clockwise) by `d = h·tan θ`
//! at height `h`: a positive angle narrows the region, a negative one widens it. A line
//! stays a line, `n·x = c + d`; an arc stays an arc about its centre, of radius `r - d`
//! counter-clockwise and `r + d` clockwise. Every carrier is linear in `d`.
//!
//! [`Corner`] is the single rule for a corner the offset opens: where the moved
//! segments overlap, every rule trims them at their meet; where they part, the rule
//! fills the gap. [`offset`] builds the moved loops once, and finds the first height
//! where their shape changes ([`Event`]): a piece shrinks to nothing, a vertex reaches
//! another piece, two pieces touch, a corner's carriers part, or an arc's radius reaches
//! 0. It names the two closings a taper builds ([`EventKind::Apex`] and
//! [`EventKind::Ridge`]); any other event is reported for the caller to refuse.
//!
//! Every event is three carriers through one point or two carriers touching, so its `d`
//! is a root of a polynomial of degree 1 or 2: the closed-form root, polished, is
//! certified by a sign change of the polynomial evaluated in intervals rounded outward
//! (research 71's method: a proved bracket, or a pseudo-zero when the root is double).
//! The polynomial's coefficients are the ones the carriers as built give: a line's unit
//! normal is rounded once from its ends, and the slope is `tan θ` rounded once.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `DraftCorner::{PreserveCurvature, Tangent, Round}`, ops' `OffsetCornerType::{CurveExtension, LinearExtension, FilletCorner}` | [`Corner::{Extend, Tangent, Round}`](Corner) |
//! | the wall closings sampled at 64 heights per wall and bisected 100 times | closed-form roots, certified |
//! | only a wall's length vanishing is an event | also a vertex reaching another piece, two pieces touching, a corner parting, a radius reaching 0 |
//! | an angle past 90° is read as the angle's tangent (DOC-5) | [`OffsetError::AngleOutOfRange`] for `|θ| >= 90°` |

use core::cmp::Ordering;
use core::convert::Infallible;
use core::f64::consts::{FRAC_PI_2, TAU};
use core::fmt;
use core::ops::{Add, Mul, Neg, Sub};
use std::collections::BinaryHeap;

use scx_num::budget::{Budget, Stop};
use scx_num::certified::Verdict;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};

use crate::boolean::RegionBooleanError;
use crate::cert::Iv;
use crate::error::{LoopId, SegmentRef};
use crate::general::SMOOTH;
use crate::pinch::position;
use crate::region::{Loop, Region};
use crate::segment::Segment;

#[cfg(test)]
mod joint_work;
mod past;

pub use past::{Above, PastError, PlanRef};

/// The draft: an angle from the vertical, positive inward (the region narrows as it
/// rises), negative outward. Only `|angle| < 90°` is a draft.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Draft {
    angle: f64,
    slope: f64,
}

impl Draft {
    /// The draft at `angle` radians. Refused unless `|angle| < π/2`.
    pub fn new(angle: f64) -> Result<Self, OffsetError> {
        if angle.abs() < FRAC_PI_2 {
            Ok(Self {
                angle,
                slope: fmath::tan(angle),
            })
        } else {
            Err(OffsetError::AngleOutOfRange { angle })
        }
    }

    /// The angle, radians.
    #[must_use]
    pub const fn angle(self) -> f64 {
        self.angle
    }

    /// `tan(angle)`, rounded once: how far each segment moves per unit of height.
    #[must_use]
    pub const fn slope(self) -> f64 {
        self.slope
    }
}

/// How a corner is filled where the moved segments part (a convex corner drafted
/// outward, a concave one inward). Where they overlap, every rule trims at their meet.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Corner {
    /// Each segment continues as itself (a line as a line, an arc as its circle) to
    /// their meet: the pin's `PreserveCurvature`, ops' `CurveExtension`. The continued
    /// carriers can part as the draft grows: [`EventKind::Apart`].
    #[default]
    Extend,
    /// Each segment continues along its end tangent: lines meet as with
    /// [`Corner::Extend`], an arc gains a straight piece. The pin's `Tangent`, ops'
    /// `LinearExtension`.
    Tangent,
    /// An arc about the corner of radius `|d|`, tangent to both moved segments: the
    /// pin's `Round`, ops' `FilletCorner`.
    Round,
}

/// What the first event is.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EventKind {
    /// The whole section shrinks to one point (a triangle at its incentre, a disc at its
    /// centre).
    Apex {
        /// The point.
        point: Point2,
    },
    /// The whole section shrinks to a segment longer than the resolution (a rectangle's
    /// hip-roof ridge).
    Ridge {
        /// One end.
        from: Point2,
        /// The other end.
        to: Point2,
    },
    /// Two pieces meet, or a piece shrinks to nothing, and the section goes on (or
    /// closes in a shape other than a point or a segment).
    WallsMeet {
        /// Where, at the event's height.
        at: Point2,
        /// The two segments whose moved pieces meet (equal for an arc whose radius
        /// reaches 0).
        between: [SegmentRef; 2],
    },
    /// The continued carriers of a corner part: [`Corner::Extend`] cannot fill it past
    /// this height.
    Apart {
        /// The corner, at the event's height.
        at: Point2,
        /// The segment ending at the corner, and the one starting there.
        between: [SegmentRef; 2],
    },
}

/// The first height at which the offset's shape changes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Event {
    /// The height, the polished closed-form root.
    pub height: f64,
    /// Heights proved to hold the root when [`Event::proved`], else a pseudo-zero: the
    /// polynomial's interval value holds 0 there (a double root).
    pub bracket: [f64; 2],
    /// The bracket is proved by a sign change.
    pub proved: bool,
    /// What happens.
    pub kind: EventKind,
}

/// The section of an offset at one height: the moved outer loop and holes, in the
/// region's orientation (outer counter-clockwise, holes clockwise). Loops that meet at a pinch
/// ([`Region::pinches`]) are one loop where the region narrows, as in [`Offset::plan`].
#[derive(Debug, Clone, PartialEq)]
pub struct Section {
    /// The outer loop.
    pub outer: Vec<Segment>,
    /// The holes, in the region's order.
    pub holes: Vec<Vec<Segment>>,
}

/// A moved piece's carrier at height 0. At height `h` the line is `normal·x = offset + d`
/// and the circle's radius is `radius - s·d`, with `d = h·tan θ` and `s` 1 for
/// [`Sense::Forward`] (counter-clockwise), -1 for [`Sense::Reversed`].
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PieceCarrier {
    /// The line `normal·x = offset`, `normal` the unit left normal of travel (into the
    /// region).
    Line {
        /// The unit normal.
        normal: Vec2,
        /// The offset along it.
        offset: f64,
    },
    /// The circle about `centre`; a radius of 0 is a corner rule's arc, which grows from
    /// the corner.
    Circle {
        /// The centre.
        centre: Point2,
        /// The radius at height 0.
        radius: f64,
        /// The sense of travel about the centre.
        sense: Sense,
    },
}

/// How the joint between two moved pieces moves as the draft grows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Joint {
    /// The pieces are tangent there: the joint moves along their common normal, on a line.
    Smooth,
    /// Two lines meet there: the joint moves on a line.
    Lines,
    /// A line and a circle, or two circles, meet there: the joint moves on a conic in
    /// `(x, y, h)`, a section of the circles' cones by a plane.
    Meet,
}

/// The joint at a piece's end: how it moves and where it starts.
///
/// Its two pieces' carriers pass through it within the resolution only;
/// [`JointPlan::through`] gives the ones it moves on.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JointPlan {
    /// How it moves.
    pub kind: Joint,
    /// Its place at height 0: the profile's corner (a corner rule's inserted pieces start
    /// there too, with no length).
    pub at: Point2,
}

impl JointPlan {
    /// The carriers the joint moves on, of its pieces' `between` (the one before it and the one
    /// after): their own where those meet at the joint within `res`; else their circles about the
    /// same centres, through the joint itself; and where the two touch there within `res`,
    /// touching.
    #[must_use]
    pub fn through(&self, between: [&PlanPiece; 2], res: Resolution) -> [PieceCarrier; 2] {
        let cars = between.map(|p| Carrier::of(p.carrier));
        // a piece put in at a corner has no length there
        let span = between.map(|p| p.base.as_ref().map_or(0.0, span));
        through(cars, V::of(self.at), span, res.zone().mm())
            .0
            .map(Carrier::plan)
    }
}

/// One moved piece of a ring, in the ring's order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlanPiece {
    /// The segment it moves, or the segment whose corner a corner rule filled with it.
    pub source: SegmentRef,
    /// The profile segment it moves, in the region's orientation; `None` for a piece the
    /// corner rule inserted (no length at height 0).
    pub base: Option<Segment>,
    /// Its carrier.
    pub carrier: PieceCarrier,
    /// The joint at its end, to the next piece; `None` for a whole circle.
    pub end: Option<JointPlan>,
}

/// One loop's moved pieces: the outer loop first, then the holes in the region's order. Loops
/// that meet at pinches ([`Region::pinches`]) are one ring where the region narrows, the
/// pieces in the order of [`Region::walks`].
#[derive(Debug, Clone, PartialEq)]
pub struct PlanRing {
    /// The loop, the first of several.
    pub in_loop: LoopId,
    /// Its pieces, in the region's orientation (outer counter-clockwise, holes clockwise).
    pub pieces: Vec<PlanPiece>,
}

/// Why an offset cannot be drafted or sectioned.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum OffsetError {
    /// The angle is not finite, or `|angle| >= 90°`.
    AngleOutOfRange {
        /// The angle, radians.
        angle: f64,
    },
    /// The height is negative or not finite.
    HeightOutOfRange {
        /// The height.
        height: f64,
    },
    /// The height is at or past the first event, where the section's shape has changed.
    PastEvent {
        /// The height asked for.
        height: f64,
        /// The lower end of the event's bracket.
        event: f64,
    },
    /// The height is past the reach the event search covered ([`offset_within`]).
    PastReach {
        /// The height asked for.
        height: f64,
        /// The reach.
        reach: f64,
    },
    /// The region has an ellipse arc or a cubic, which the offset does not move (a draft
    /// wall over one is built without it, research 78 `TA3b`).
    GeneralCurve {
        /// The first such segment.
        at: SegmentRef,
    },
}

impl OffsetError {
    /// The cause's kind (research 62 §10): the angle and the height are the caller's
    /// ([`ErrorKind::Refused`]); an ellipse arc or a cubic is a segment this offset does not
    /// move yet ([`ErrorKind::Unsupported`], as the planar Boolean's and the loop offset's own,
    /// row `PF3739`).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::AngleOutOfRange { .. }
            | Self::HeightOutOfRange { .. }
            | Self::PastEvent { .. }
            | Self::PastReach { .. } => ErrorKind::Refused,
            Self::GeneralCurve { .. } => ErrorKind::Unsupported,
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::AngleOutOfRange { .. } => "AngleOutOfRange",
            Self::HeightOutOfRange { .. } => "HeightOutOfRange",
            Self::PastEvent { .. } => "PastEvent",
            Self::PastReach { .. } => "PastReach",
            Self::GeneralCurve { .. } => "GeneralCurve",
        }
    }
}

impl fmt::Display for OffsetError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::AngleOutOfRange { angle } => {
                write!(f, "draft angle {angle} rad is not within 90 degrees")
            }
            Self::HeightOutOfRange { height } => {
                write!(f, "height {height} is negative or not finite")
            }
            Self::PastEvent { height, event } => {
                write!(
                    f,
                    "height {height} is at or past the first event at {event}"
                )
            }
            Self::PastReach { height, reach } => {
                write!(f, "height {height} is past the searched reach {reach}")
            }
            Self::GeneralCurve { at } => {
                write!(
                    f,
                    "{at} is an ellipse arc or a cubic, which no offset moves"
                )
            }
        }
    }
}

impl core::error::Error for OffsetError {}

/// A region's loops as they move under a draft, with their first event.
#[derive(Debug, Clone)]
pub struct Offset {
    slope: f64,
    tol: f64,
    res: Resolution,
    scale: f64,
    rings: Vec<Ring>,
    pieces: Vec<Piece>,
    verts: Vec<Vertex>,
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    first: Option<Event>,
    reach: f64,
    general: Option<SegmentRef>,
}

/// The offset of `region` under `draft`, its corners filled by `corner`, with its first
/// event found.
pub fn offset(region: &Region, draft: Draft, corner: Corner) -> Offset {
    offset_within(region, draft, corner, f64::INFINITY)
}

/// The offset of `region` as [`offset`], its first event looked for at heights up to
/// `reach` only: a taper whose span ends there needs no event beyond it, and the search,
/// which grows outward in height, stops sooner. Above `reach` nothing is known, and
/// [`Offset::section`] and [`Offset::joints_at`] refuse heights there
/// ([`OffsetError::PastReach`]). A `reach` not more than 0 (or NaN) is read as 0.
pub fn offset_within(region: &Region, draft: Draft, corner: Corner, reach: f64) -> Offset {
    match build(region, draft, corner, reach, &mut || {
        Ok::<(), Infallible>(())
    }) {
        Ok(o) => o,
        Err(never) => match never {},
    }
}

/// The offset of `region` as [`offset_within`], its joints paid for: two units each before it is
/// read, since the walls it moves on are read here and once more where its seam is written
/// ([`JointPlan::through`]). `stop` is asked
/// first, joints or none, and before each. The search for the first event is not
/// charged.
///
/// # Errors
///
/// [`PastError::Arrangement`] where the budget or the stop ends the work.
pub fn offset_charged(
    region: &Region,
    draft: Draft,
    corner: Corner,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Offset, PastError> {
    let ask = || stop.check().map_err(|_| RegionBooleanError::Stopped);
    ask().map_err(PastError::Arrangement)?;
    build(region, draft, corner, reach, &mut || {
        ask()?;
        budget.charge(2).map_err(RegionBooleanError::Exhausted)
    })
    .map_err(PastError::Arrangement)
}

/// The offset, with `pay` asked before each joint.
fn build<E>(
    region: &Region,
    draft: Draft,
    corner: Corner,
    reach: f64,
    pay: &mut impl FnMut() -> Result<(), E>,
) -> Result<Offset, E> {
    let reach = if reach > 0.0 { reach } else { 0.0 };
    let tol = region.resolution().zone().mm();
    let outer = region.outer().segments().to_vec();
    let holes: Vec<Vec<Segment>> = region
        .holes()
        .iter()
        .map(|l| l.segments().to_vec())
        .collect();
    let (scale, big) = extent(&outer);
    let mut o = Offset {
        slope: draft.slope(),
        tol,
        res: region.resolution(),
        scale: scale.max(tol),
        rings: Vec::new(),
        pieces: Vec::new(),
        verts: Vec::new(),
        outer: Vec::new(),
        holes: Vec::new(),
        first: None,
        reach,
        general: general_segment(region),
    };
    if o.general.is_some() {
        return Ok(o);
    }
    let dir = o.slope.signum();
    for ring in moving_loops(region, o.slope) {
        o.add_ring(&ring, region.pinches(), corner, dir, pay)?;
    }
    o.outer = outer;
    o.holes = holes;
    if o.slope != 0.0 && o.first.is_none() {
        o.first = o.find_first(64.0 * f64::EPSILON * big.max(1.0));
    }
    Ok(o)
}

/// The loops the draft moves, each segment with the one it is in the region. Where loops meet
/// at a pinch ([`Region::pinches`]) the joints a draft takes apart are not the loops' own if
/// the region narrows: the material between two loops there runs out, so the wedge of it on
/// either side of the pinch closes on its own, and the loops go on as one, along the region's
/// [`walks`](Region::walks) (a hole that reaches the side opens there). If it widens, the
/// openings part and each loop keeps to itself.
fn moving_loops(region: &Region, slope: f64) -> Vec<Vec<(Segment, SegmentRef)>> {
    let given = |at: SegmentRef| {
        let l = region.in_loop(at.in_loop)?;
        let segment = l.sources().given_index(at.segment).unwrap_or(at.segment);
        let seg = l.segments().get(at.segment)?;
        Some((*seg, SegmentRef { segment, ..at }))
    };
    let along = |l: Vec<SegmentRef>| l.into_iter().filter_map(given).collect();
    if slope > 0.0 && !region.pinches().is_empty() {
        return region.walks().into_iter().map(along).collect();
    }
    let own = |(in_loop, l): (LoopId, &Loop)| {
        let refs = (0..l.segments().len()).map(|segment| SegmentRef { in_loop, segment });
        along(refs.collect())
    };
    let holes = region.holes().iter().enumerate();
    core::iter::once((LoopId::Outer, region.outer()))
        .chain(holes.map(|(i, l)| (LoopId::Hole(i), l)))
        .map(own)
        .collect()
}

/// The first ellipse arc or cubic of the region, outer loop first.
fn general_segment(region: &Region) -> Option<SegmentRef> {
    core::iter::once((LoopId::Outer, region.outer()))
        .chain(
            region
                .holes()
                .iter()
                .enumerate()
                .map(|(i, l)| (LoopId::Hole(i), l)),
        )
        .find_map(|(in_loop, l)| {
            l.segments()
                .iter()
                .position(Segment::is_general)
                .and_then(|segment| region.given(SegmentRef { in_loop, segment }))
        })
}

impl Offset {
    /// The first event, or `None` when the shape never changes (an outward draft of a
    /// convex region, or a zero angle) up to the reach ([`offset_within`]; unbounded for
    /// [`offset`]).
    #[must_use]
    pub const fn first_event(&self) -> Option<&Event> {
        self.first.as_ref()
    }

    /// The section at `height`, below the first event.
    pub fn section(&self, height: f64) -> Result<Section, OffsetError> {
        if !(height.is_finite() && height >= 0.0) {
            return Err(OffsetError::HeightOutOfRange { height });
        }
        self.within_reach(height)?;
        if let Some(e) = &self.first
            && height >= e.bracket[0]
        {
            return Err(OffsetError::PastEvent {
                height,
                event: e.bracket[0],
            });
        }
        let d = height * self.slope;
        if d == 0.0 {
            return Ok(Section {
                outer: self.outer.clone(),
                holes: self.holes.clone(),
            });
        }
        let mut outer = Vec::new();
        let mut holes = Vec::new();
        for ring in &self.rings {
            let segs: Vec<Segment> = (ring.first..ring.first + ring.len)
                .filter_map(|k| self.piece_at(k, d))
                .collect();
            match ring.in_loop {
                LoopId::Outer => outer = segs,
                LoopId::Hole(_) => holes.push(segs),
            }
        }
        Ok(Section { outer, holes })
    }

    /// The heights the event search covered: every height up to here, or to the first
    /// event if that is lower.
    #[must_use]
    pub const fn reach(&self) -> f64 {
        self.reach
    }

    fn within_reach(&self, height: f64) -> Result<(), OffsetError> {
        if let Some(at) = self.general {
            return Err(OffsetError::GeneralCurve { at });
        }
        // The search covers the reach and its resolution: a first event found there is
        // reported, so heights up to it are known.
        let known = self
            .first
            .map_or(self.reach, |e| e.bracket[1].max(e.height).max(self.reach));
        if height > known + self.tol_height() {
            return Err(OffsetError::PastReach {
                height,
                reach: self.reach,
            });
        }
        Ok(())
    }

    /// The resolution as a height: the `d` it moves the segments, over the slope.
    fn tol_height(&self) -> f64 {
        if self.slope == 0.0 {
            0.0
        } else {
            self.tol / self.slope.abs()
        }
    }

    /// The moved loops' pieces and joints: what a builder of walls needs to know of the
    /// offset besides where the joints are ([`Offset::joints_at`]).
    #[must_use]
    pub fn plan(&self) -> Vec<PlanRing> {
        self.rings
            .iter()
            .map(|ring| PlanRing {
                in_loop: ring.in_loop,
                pieces: (ring.first..ring.first + ring.len)
                    .filter_map(|k| self.pieces.get(k))
                    .map(|pc| PlanPiece {
                        source: pc.src,
                        base: pc.base,
                        carrier: pc.car.plan(),
                        end: pc.to.and_then(|v| self.verts.get(v)).map(|v| JointPlan {
                            kind: match v.kind {
                                Vert::Smooth { .. } => Joint::Smooth,
                                Vert::LineLine => Joint::Lines,
                                Vert::Meet { .. } => Joint::Meet,
                            },
                            at: v.at.pt(),
                        }),
                    })
                    .collect(),
            })
            .collect()
    }

    /// Where each piece's end joint is at `height`, ring by ring in [`Offset::plan`]'s
    /// order (a whole circle's ring has none), up to and including the first event: at
    /// the event's height the joints of a closing coincide at its point or along its
    /// segment, within the rounding of their own formulas.
    pub fn joints_at(&self, height: f64) -> Result<Vec<Vec<Point2>>, OffsetError> {
        if !(height.is_finite() && height >= 0.0) {
            return Err(OffsetError::HeightOutOfRange { height });
        }
        self.within_reach(height)?;
        if let Some(e) = &self.first
            && height > e.bracket[1].max(e.height)
        {
            return Err(OffsetError::PastEvent {
                height,
                event: e.bracket[0],
            });
        }
        let d = height * self.slope;
        Ok(self
            .rings
            .iter()
            .map(|ring| {
                (ring.first..ring.first + ring.len)
                    .filter_map(|k| self.pieces.get(k)?.to)
                    .filter_map(|v| self.pos(v, d).map(V::pt))
                    .collect()
            })
            .collect())
    }

    fn piece_at(&self, k: usize, d: f64) -> Option<Segment> {
        let pc = self.pieces.get(k)?;
        let sense = |s: f64| {
            if s > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            }
        };
        match (pc.from, pc.to, pc.car) {
            (Some(f), Some(t), car) => {
                let a = self.pos(f, d)?.pt();
                let b = self.pos(t, d)?.pt();
                Some(match car {
                    Carrier::Line { .. } => Segment::line(a, b),
                    Carrier::Circle { c, s, .. } => Segment::arc(c.pt(), a, b, sense(s)),
                })
            }
            (_, _, Carrier::Circle { c, r, s }) => {
                // a whole circle offset keeps the seam of the circle it came from
                let seam = match pc.base {
                    Some(Segment::Circle { seam, .. }) => seam,
                    _ => UnitVec2::X,
                };
                Some(Segment::circle_from(c.pt(), r - s * d, seam, sense(s)))
            }
            _ => None,
        }
    }

    fn add_ring<E>(
        &mut self,
        segs: &[(Segment, SegmentRef)],
        pinches: &[Point2],
        corner: Corner,
        dir: f64,
        pay: &mut impl FnMut() -> Result<(), E>,
    ) -> Result<(), E> {
        let Some(&(_, SegmentRef { in_loop, .. })) = segs.first() else {
            return Ok(());
        };
        let first = self.pieces.len();
        if let [
            (
                Segment::Circle {
                    centre,
                    radius,
                    seam,
                    sense,
                },
                src,
            ),
        ] = segs
        {
            self.pieces.push(Piece {
                car: Carrier::Circle {
                    c: V::of(*centre),
                    r: *radius,
                    s: sigma(*sense),
                },
                src: *src,
                base: Some(Segment::circle_from(*centre, *radius, *seam, *sense)),
                from: None,
                to: None,
            });
            self.rings.push(Ring {
                in_loop,
                first,
                len: 1,
            });
            return Ok(());
        }
        for ((a, src), (b, src_b)) in segs.iter().zip(segs.iter().cycle().skip(1)) {
            pay()?;
            let left = self.pieces.len();
            self.pieces.push(Piece {
                car: carrier(a),
                src: *src,
                base: Some(*a),
                from: None,
                to: None,
            });
            let p = V::of(a.end());
            let t_in = tangent_at(a, true);
            let t_out = tangent_at(b, false);
            let (n_in, n_out) = (t_in.perp(), t_out.perp());
            let car_b = carrier(b);
            let (cars, touch) = through(
                [self.piece_car(left), car_b],
                p,
                [span(a), span(b)],
                self.tol,
            );
            let smooth = self.runs_on([self.piece_car(left), car_b], t_in, t_out);
            let mut turn = t_in.cross(t_out);
            // A cusp (the tangent reverses) has no turn to read by the cross product: it turns
            // a half turn, to the left where the region between the pieces is the wedge of
            // angle 0 (a horn, convex) and to the right where it is all but that wedge. Carriers
            // that touch within the resolution of the joint are one too, whatever sliver their
            // rounding draws there.
            let cusp = t_in.dot(t_out) < 0.0 && (touch || turn.abs() <= self.tol / self.scale);
            if cusp {
                turn = cusp_turn(a, b);
            }
            let gap = turn * dir < 0.0;
            // Two loops' corners tip to tip, and the wedge between them more than a half turn:
            // no corner rule says how the two tips go on past each other. A loop that keeps to
            // itself (`moving_loops`) turns a corner of its own there, as anywhere.
            let tips = src.in_loop != src_b.in_loop && gap && !smooth;
            if tips && self.first.is_none() && position(pinches, a.end()).is_some() {
                self.first = Some(Event {
                    height: 0.0,
                    bracket: [0.0; 2],
                    proved: true,
                    kind: EventKind::Apart {
                        at: a.end(),
                        between: [*src, *src_b],
                    },
                });
            }
            let next = |o: &Self| o.pieces.len();
            if smooth {
                self.push_vert(left, next(self), p, Vert::Smooth { n: n_in });
            } else if !gap || corner == Corner::Extend || (corner == Corner::Tangent && cusp) {
                // A cusp under `Tangent` has two parallel straight pieces, which never meet:
                // its carriers are read as `Extend`'s, whose parting at once is the event.
                let kind = meet_kind(cars, p, touch, cusp.then_some((t_out, gap)));
                self.push_vert(left, next(self), p, kind);
            } else if corner == Corner::Round {
                let ins = next(self);
                self.pieces.push(Piece {
                    car: Carrier::Circle {
                        c: p,
                        r: 0.0,
                        s: turn.signum(),
                    },
                    src: *src,
                    base: None,
                    from: None,
                    to: None,
                });
                self.push_vert(left, ins, p, Vert::Smooth { n: n_in });
                self.push_vert(ins, next(self), p, Vert::Smooth { n: n_out });
            } else {
                let mut l = left;
                if matches!(a, Segment::Arc { .. }) {
                    let ins = next(self);
                    self.pieces.push(Piece {
                        car: Carrier::Line {
                            n: n_in,
                            c: n_in.dot(p),
                        },
                        src: *src,
                        base: None,
                        from: None,
                        to: None,
                    });
                    self.push_vert(l, ins, p, Vert::Smooth { n: n_in });
                    l = ins;
                }
                if matches!(b, Segment::Arc { .. }) {
                    let ins = next(self);
                    self.pieces.push(Piece {
                        car: Carrier::Line {
                            n: n_out,
                            c: n_out.dot(p),
                        },
                        src: *src_b,
                        base: None,
                        from: None,
                        to: None,
                    });
                    self.push_vert(l, ins, p, Vert::LineLine);
                    self.push_vert(ins, next(self), p, Vert::Smooth { n: n_out });
                } else {
                    self.push_vert(l, next(self), p, Vert::LineLine);
                }
            }
        }
        // The last joint's right piece is the ring's first.
        let len = self.pieces.len() - first;
        if let Some(v) = self.verts.last_mut() {
            v.right = first;
        }
        // Each piece's ends, now that every piece of the ring exists.
        let verts: Vec<(usize, usize, usize)> = self
            .verts
            .iter()
            .enumerate()
            .filter(|(_, v)| v.left >= first)
            .map(|(i, v)| (i, v.left, v.right))
            .collect();
        for (i, left, right) in verts {
            if let Some(p) = self.pieces.get_mut(left) {
                p.to = Some(i);
            }
            if let Some(p) = self.pieces.get_mut(right) {
                p.from = Some(i);
            }
        }
        self.rings.push(Ring {
            in_loop,
            first,
            len,
        });
        Ok(())
    }

    /// Whether two pieces on `cars` whose tangents at their joint are `t` and `u` run on
    /// smoothly. A line meets a line or a circle in a seam of closed form at any turn, and does
    /// so above the one that parts their ends by the resolution over the loop's own size. Two
    /// circles that turn little are all but one: their ends, each moved along its own normal, are
    /// `moved |t - u|` apart after the draft asked for, however far that is, and within the
    /// resolution they run on as one, as [`smooth_joint_moved`](crate::smooth_joint_moved) reads a
    /// joint of any two curves. Under a draft without an end only one direction is smooth.
    fn runs_on(&self, cars: [Carrier; 2], t: V, u: V) -> bool {
        if t.dot(u) <= 0.0 {
            return false;
        }
        if let [Carrier::Circle { .. }, Carrier::Circle { .. }] = cars {
            let (moved, gap) = (self.reach * self.slope.abs(), t.sub(u).norm());
            return if moved.is_finite() {
                moved * gap <= self.tol
            } else {
                gap <= SMOOTH
            };
        }
        t.cross(u).abs() <= self.tol / self.scale
    }

    fn piece_car(&self, k: usize) -> Carrier {
        self.pieces.get(k).map_or(
            Carrier::Line {
                n: V::new(0.0, 0.0),
                c: 0.0,
            },
            |p| p.car,
        )
    }

    fn push_vert(&mut self, left: usize, right: usize, at: V, kind: Vert) {
        let v = self.verts.len();
        self.verts.push(Vertex {
            left,
            right,
            at,
            kind,
        });
        if let Some(p) = self.pieces.get_mut(left) {
            p.to = Some(v);
        }
        if let Some(p) = self.pieces.get_mut(right) {
            p.from = Some(v);
        }
    }

    /// A vertex's position at `d`; a meet past its parting is clamped to the tangency.
    fn pos(&self, v: usize, d: f64) -> Option<V> {
        let vx = self.verts.get(v)?;
        match vx.kind {
            Vert::Smooth { n } => Some(vx.at.add(n.scale(d))),
            Vert::LineLine => {
                let lp = self.lin::<f64>(v)?;
                Some(V::new(
                    (lp.ax + d * lp.bx) / lp.w,
                    (lp.ay + d * lp.by) / lp.w,
                ))
            }
            Vert::Meet {
                sgn, cars: [a, b], ..
            } => {
                let (m, h2, u) = meet_parts(&a, &b, d)?;
                Some(m.add(u.scale(sgn * h2.max(0.0).sqrt())))
            }
        }
    }

    /// A vertex that moves on a line: `(a + d·b) / w`.
    fn lin<T: Num>(&self, v: usize) -> Option<Lp<T>> {
        let vx = self.verts.get(v)?;
        match vx.kind {
            Vert::Smooth { n } => Some(Lp {
                ax: T::of(vx.at.x),
                ay: T::of(vx.at.y),
                bx: T::of(n.x),
                by: T::of(n.y),
                w: T::of(1.0),
            }),
            Vert::LineLine => Some(meet(
                gl(&self.piece_car(vx.left))?,
                gl(&self.piece_car(vx.right))?,
            )),
            Vert::Meet { .. } => None,
        }
    }

    /// The carriers a vertex moves on, its left piece's and its right one's: a meet's own
    /// ([`through`]).
    fn cars_at(&self, v: usize) -> Option<[Carrier; 2]> {
        let vx = self.verts.get(v)?;
        Some(match vx.kind {
            Vert::Meet { cars, .. } => cars,
            _ => [self.piece_car(vx.left), self.piece_car(vx.right)],
        })
    }

    /// The carrier `on` names.
    fn car_of(&self, on: On) -> Option<Carrier> {
        Some(match on {
            On::Piece(k) => self.piece_car(k),
            On::Before(v) => self.cars_at(v)?[0],
            On::After(v) => self.cars_at(v)?[1],
        })
    }

    /// The common point of vertex `v`'s carriers and `on` as a moving line point, and the
    /// carrier it must lie on.
    fn concur<T: Num>(&self, v: usize, on: On) -> Option<(Lp<T>, Carrier)> {
        let [a, b] = self.cars_at(v)?;
        let cars = [a, b, self.car_of(on)?];
        let (lines, circles): (Vec<Carrier>, Vec<Carrier>) =
            cars.iter().partition(|c| matches!(c, Carrier::Line { .. }));
        match (lines.as_slice(), circles.as_slice()) {
            ([a, b, c], []) => {
                let cr = |x: &Carrier, y: &Carrier| match (x, y) {
                    (Carrier::Line { n: m, .. }, Carrier::Line { n, .. }) => m.cross(*n).abs(),
                    _ => 0.0,
                };
                let (x, y, z) = [(a, b, c), (a, c, b), (b, c, a)]
                    .into_iter()
                    .max_by(|p, q| cr(p.0, p.1).total_cmp(&cr(q.0, q.1)))?;
                Some((meet(gl(x)?, gl(y)?), *z))
            }
            ([a, b], [c]) => Some((meet(gl(a)?, gl(b)?), *c)),
            ([a], [b, c]) => Some((meet(gl(a)?, radax(b, c)?), *b)),
            ([], [a, b, c]) => Some((meet(radax(a, b)?, radax(a, c)?), *a)),
            _ => None,
        }
    }

    fn eval<T: Num>(&self, poly: Poly, d: T) -> Option<T> {
        match poly {
            Poly::On { vert, on } => Some(on_carrier(&self.lin::<T>(vert)?, &self.car_of(on)?, d)),
            Poly::Equal { u, v, y } => {
                let (p, q) = (self.lin::<T>(u)?, self.lin::<T>(v)?);
                Some(if y {
                    (p.ay + d * p.by) * q.w - (q.ay + d * q.by) * p.w
                } else {
                    (p.ax + d * p.bx) * q.w - (q.ax + d * q.bx) * p.w
                })
            }
            Poly::Concur { vert, on } => {
                let (lp, car) = self.concur::<T>(vert, on)?;
                Some(on_carrier(&lp, &car, d))
            }
            Poly::Chord { vert } => {
                let [a, b] = self.cars_at(vert)?;
                chord(&a, &b, d)
            }
            Poly::Touch { a, b, mode } => touch(&self.piece_car(a), &self.piece_car(b), mode, d),
            Poly::Radius { piece } => match self.piece_car(piece) {
                Carrier::Circle { r, s, .. } => Some(T::of(r) - T::of(s) * d),
                Carrier::Line { .. } => None,
            },
        }
    }

    fn degree(&self, poly: Poly) -> u8 {
        let circ = |on: On| matches!(self.car_of(on), Some(Carrier::Circle { .. }));
        match poly {
            Poly::On { on, .. } => 1 + u8::from(circ(on)),
            Poly::Concur { vert, on } => self.concur::<f64>(vert, on).map_or(1, |(_, c)| {
                1 + u8::from(matches!(c, Carrier::Circle { .. }))
            }),
            Poly::Chord { .. } => 2,
            Poly::Equal { .. } | Poly::Touch { .. } | Poly::Radius { .. } => 1,
        }
    }

    /// The candidate events each piece and vertex has alone: a piece shrinks to nothing,
    /// a corner's carriers part, an arc's radius reaches 0.
    fn local_candidates(&self) -> Vec<(Poly, What)> {
        let mut out = Vec::new();
        for (k, pc) in self.pieces.iter().enumerate() {
            if let Carrier::Circle { r, .. } = pc.car
                && r > 0.0
            {
                out.push((Poly::Radius { piece: k }, What::Zero { piece: k }));
            }
            let (Some(u), Some(v)) = (pc.from, pc.to) else {
                continue;
            };
            if u == v {
                continue;
            }
            let (lu, lv) = (self.lin::<f64>(u), self.lin::<f64>(v));
            let poly = match (lu, lv) {
                (Some(p), Some(q)) => {
                    let dx = p.bx / p.w - q.bx / q.w;
                    let dy = p.by / p.w - q.by / q.w;
                    if dx.abs().max(dy.abs()) <= 1e-12 {
                        continue;
                    }
                    Poly::Equal {
                        u,
                        v,
                        y: dy.abs() > dx.abs(),
                    }
                }
                (Some(_), None) => Poly::On {
                    vert: u,
                    on: On::After(v),
                },
                (None, Some(_)) => Poly::On {
                    vert: v,
                    on: On::Before(u),
                },
                (None, None) => {
                    let on = On::After(v);
                    if !self.concur_ok(u, on) {
                        continue;
                    }
                    Poly::Concur { vert: u, on }
                }
            };
            out.push((poly, What::Collapse { piece: k }));
        }
        for (v, vx) in self.verts.iter().enumerate() {
            if matches!(vx.kind, Vert::Meet { .. }) {
                out.push((Poly::Chord { vert: v }, What::Apart { vert: v }));
            }
        }
        out
    }

    /// The candidate a vertex reaching a piece it does not end makes.
    fn split_candidate(&self, v: usize, k: usize, out: &mut Vec<(Poly, What)>) {
        let Some(vx) = self.verts.get(v) else {
            return;
        };
        if k == vx.left || k == vx.right {
            return;
        }
        let poly = if self.lin::<f64>(v).is_some() {
            Poly::On {
                vert: v,
                on: On::Piece(k),
            }
        } else {
            let on = On::Piece(k);
            if !self.concur_ok(v, on) {
                return;
            }
            Poly::Concur { vert: v, on }
        };
        out.push((poly, What::Split { vert: v, piece: k }));
    }

    /// The candidates two pieces that share no end make by touching away from their ends.
    fn touch_candidates(&self, a: usize, b: usize, out: &mut Vec<(Poly, What)>) {
        let (Some(pa), Some(pb)) = (self.pieces.get(a), self.pieces.get(b)) else {
            return;
        };
        let ends = [pa.from, pa.to];
        if [pb.from, pb.to]
            .iter()
            .any(|e| e.is_some() && ends.contains(e))
        {
            return;
        }
        let modes = match (pa.car, pb.car) {
            (Carrier::Line { .. }, Carrier::Line { .. }) => 0,
            (Carrier::Circle { .. }, Carrier::Circle { .. }) => 3,
            _ => 2,
        };
        for mode in 0..modes {
            out.push((Poly::Touch { a, b, mode }, What::Touch { a, b, mode }));
        }
    }

    /// The box a vertex sweeps while `d` runs from 0 to `e`, or `None` when unbounded.
    fn vert_box(&self, v: usize, e: f64) -> Option<Bx> {
        let vx = self.verts.get(v)?;
        if let Vert::Meet { cars: [a, b], .. } = vx.kind {
            // The meet lies on its first circle, or (clamped past its parting) at the
            // chord's midpoint; both distances from the centre are at most the larger of
            // the radius and the midpoint's offset, which move linearly in `d`, so their
            // ends bound them.
            let ((Carrier::Circle { c, r, s }, _) | (_, Carrier::Circle { c, r, s })) = (a, b)
            else {
                return None;
            };
            let reach = |d: f64| -> Option<f64> {
                let (m, _, _) = meet_parts(&a, &b, d)?;
                Some((r - s * d).abs().max(m.sub(c).norm()))
            };
            let r = reach(0.0)?.max(reach(e)?);
            return Bx::of(c, c).pad(r);
        }
        let (p, q) = (self.pos(v, 0.0)?, self.pos(v, e)?);
        Bx::of(p, q).finite()
    }

    /// The box a piece sweeps while `d` runs from 0 to `e`, given its ends' boxes.
    fn piece_box(&self, k: usize, e: f64, vb: &[Option<Bx>]) -> Option<Bx> {
        let pc = self.pieces.get(k)?;
        match pc.car {
            Carrier::Circle { c, r, s } => {
                let rho = r.abs().max((r - s * e).abs());
                Bx::of(c, c).pad(rho)
            }
            Carrier::Line { .. } => {
                let (u, v) = (pc.from?, pc.to?);
                Some((*vb.get(u)?)?.join((*vb.get(v)?)?))
            }
        }
    }

    /// The padded boxes the vertices and pieces sweep while `d` runs from 0 to `e`.
    fn boxes(&self, e: f64) -> Boxes {
        let pad = self.tol + 1e-9 * (self.scale + e.abs());
        let vb: Vec<Option<Bx>> = (0..self.verts.len())
            .map(|v| self.vert_box(v, e).and_then(|b| b.pad(pad)))
            .collect();
        let pb: Vec<Option<Bx>> = (0..self.pieces.len())
            .map(|k| self.piece_box(k, e, &vb).and_then(|b| b.pad(pad)))
            .collect();
        (vb, pb)
    }

    /// The pairs whose swept boxes meet while `d` runs from 0 to `e`, and did not over
    /// the previous window `before`, as candidates: by sweep and prune along x.
    ///
    /// `now` holds this window's boxes and `old` the previous window's: a pair that met
    /// there made its candidates in that round.
    fn pair_candidates(&self, now: &Boxes, old: Option<&Boxes>) -> Vec<(Poly, What)> {
        let (vb, pb) = now;
        let all = Bx::ALL;
        let met_before = |apiece: bool, j: usize, piece: bool, i: usize| {
            old.is_some_and(|o| boxes_meet(o, apiece, j, piece, i))
        };
        // Items: (box, is a piece, index); an unbounded box meets everything.
        let mut items: Vec<(Bx, bool, usize)> = vb
            .iter()
            .enumerate()
            .map(|(i, b)| (b.unwrap_or(all), false, i))
            .chain(
                pb.iter()
                    .enumerate()
                    .map(|(i, b)| (b.unwrap_or(all), true, i)),
            )
            .collect();
        items.sort_by(|p, q| p.0.lo.x.total_cmp(&q.0.lo.x));
        let mut out = Vec::new();
        let mut active: Vec<(Bx, bool, usize)> = Vec::new();
        for &(b, piece, i) in &items {
            active.retain(|a| a.0.hi.x >= b.lo.x);
            for &(a, apiece, j) in &active {
                if (apiece || piece) && a.meets(b) && !met_before(apiece, j, piece, i) {
                    self.pair_candidate(apiece, j, piece, i, &mut out);
                }
            }
            active.push((b, piece, i));
        }
        out
    }

    /// The candidates of every pair whose boxes did not meet in `old`, the boxes of the
    /// previous window (every pair when there is none): the rest of all pairs, taken by
    /// plain loops when a window's boxes are too crowded for the sweep to prune.
    fn rest_of_pairs(&self, old: Option<&Boxes>) -> Vec<(Poly, What)> {
        let met = |apiece: bool, j: usize, k: usize| {
            old.is_some_and(|o| boxes_meet(o, apiece, j, true, k))
        };
        let mut out = Vec::new();
        let (nv, np) = (self.verts.len(), self.pieces.len());
        // Pairs of one kind together: like polynomials in a row evaluate faster.
        for v in 0..nv {
            for k in 0..np {
                if !met(false, v, k) {
                    self.pair_candidate(false, v, true, k, &mut out);
                }
            }
        }
        for k in 0..np {
            for j in k + 1..np {
                if !met(true, j, k) {
                    self.pair_candidate(true, j, true, k, &mut out);
                }
            }
        }
        out
    }

    /// The candidates of one pair: a vertex and a piece, or two pieces.
    fn pair_candidate(
        &self,
        apiece: bool,
        j: usize,
        piece: bool,
        i: usize,
        out: &mut Vec<(Poly, What)>,
    ) {
        match (apiece, piece) {
            (false, true) => self.split_candidate(j, i, out),
            (true, false) => self.split_candidate(i, j, out),
            (true, true) => self.touch_candidates(j.min(i), j.max(i), out),
            (false, false) => {}
        }
    }

    fn concur_ok(&self, v: usize, on: On) -> bool {
        self.concur::<f64>(v, on).is_some_and(|(lp, _)| {
            let size = (lp.ax.abs() + lp.ay.abs()).max(self.scale) / self.scale;
            lp.w.abs() > 1e-12 * size
        })
    }

    /// The candidate's roots in `(zmin, limit]` along the draft, polished.
    fn push_roots(
        &self,
        poly: Poly,
        what: What,
        zmin: f64,
        limit: f64,
        cands: &mut BinaryHeap<Cand>,
        found: &mut usize,
    ) {
        let s = self.scale;
        let dir = self.slope.signum();
        let (Some(f0), Some(fp), Some(fm)) = (
            self.eval::<f64>(poly, 0.0),
            self.eval::<f64>(poly, s),
            self.eval::<f64>(poly, -s),
        ) else {
            return;
        };
        // A condition that already holds at the start (an inserted piece on its own
        // corner, say) is not an event: its root at 0 is taken as exact, so rounding
        // cannot split it into a spurious pair of roots ±√ε away.
        let f0 = match self.eval::<Iv>(poly, Iv::exact(0.0)) {
            Some(f) if f.0.lo <= 0.0 && f.0.hi >= 0.0 => 0.0,
            _ => f0,
        };
        let c1 = (fp - fm) / (2.0 * s);
        let c2 = if self.degree(poly) == 2 {
            ((fp + fm) / 2.0 - f0) / (s * s)
        } else {
            0.0
        };
        for r in roots(f0, c1, c2) {
            let r = self.polish(poly, r, c1, c2);
            if r * dir > zmin && r * dir <= limit {
                *found += 1;
                cands.push(Cand {
                    key: r * dir,
                    seq: *found,
                    r,
                    poly,
                    what,
                });
            }
        }
    }

    /// The first event, searched outward in `d`: the candidates each piece and vertex has
    /// alone, and those of the pairs whose swept boxes meet within the window `[0, e]`,
    /// the window growing until a candidate in it is certified and verified. A pair that
    /// meets at some `d` in the window has boxes that meet there, so the first event
    /// found is the first of all the candidates.
    fn find_first(&self, zmin: f64) -> Option<Event> {
        let dir = self.slope.signum();
        if let Some(event) = self.parts_at_once(dir) {
            return Some(event);
        }
        // Past the reach where a moved point's rounding (≈ 64ε·|d|) exceeds the
        // resolution, no meeting can be told from a near miss; and past the asked reach
        // (and its resolution) nothing is wanted.
        let limit =
            (self.tol / (64.0 * f64::EPSILON)).min(self.reach * self.slope.abs() + 2.0 * self.tol);
        // Candidates nearest first; one that fails is dropped.
        let mut cands = BinaryHeap::new();
        let mut found = 0;
        for (poly, what) in self.local_candidates() {
            self.push_roots(poly, what, zmin, limit, &mut cands, &mut found);
        }
        let mut before = None;
        let mut e = (self.scale / 64.0).min(limit);
        loop {
            let now = self.boxes(e * dir);
            // A window whose boxes mostly overlap in x would pair nearly everything, and
            // the sweep would cost more than it prunes: take the rest of all pairs at once,
            // over the whole reach.
            let new = if e < limit && crowded(&now) {
                e = limit;
                self.rest_of_pairs(before.as_ref())
            } else {
                self.pair_candidates(&now, before.as_ref())
            };
            for (poly, what) in new {
                self.push_roots(poly, what, zmin, limit, &mut cands, &mut found);
            }
            before = Some(now);
            let mut next = None;
            while let Some(c) = cands.peek() {
                if c.key > e {
                    next = Some(c.key);
                    break;
                }
                let c = *c;
                cands.pop();
                if let Some(ev) = self.event_at(c.poly, c.what, c.r) {
                    return Some(ev);
                }
            }
            if e >= limit {
                return None;
            }
            // Grow the window fourfold, or only to the next candidate if it is nearer.
            e = next.map_or(4.0 * e, |b| b.min(4.0 * e)).min(limit);
        }
    }

    /// The [`EventKind::Apart`] of a joint whose carriers touch at height 0 and part at once
    /// along the draft (the tip of a horn drafted outward: two circles touching there, whose
    /// radii then move the wrong way for them to meet). Its root is at 0, which the search
    /// below leaves out as a condition already holding at the start; here the sign of the
    /// chord just past 0 is proved negative in intervals.
    fn parts_at_once(&self, dir: f64) -> Option<Event> {
        let step = 1e-6 * self.scale * dir;
        self.verts.iter().enumerate().find_map(|(v, vx)| {
            let Vert::Meet { touch, .. } = vx.kind else {
                return None;
            };
            let poly = Poly::Chord { vert: v };
            let at = self.eval::<Iv>(poly, Iv::exact(0.0))?;
            let past = self.eval::<Iv>(poly, Iv::exact(step))?;
            let holds = touch || (at.0.lo <= 0.0 && at.0.hi >= 0.0);
            (holds && past.neg_sign() == Verdict::Yes)
                .then(|| self.event_at(poly, What::Apart { vert: v }, 0.0))
                .flatten()
        })
    }

    /// The event a candidate root makes, if it is certified and verified.
    fn event_at(&self, poly: Poly, what: What, r: f64) -> Option<Event> {
        let (bracket, proved) = self.certify(poly, r)?;
        let kind = self.verify(what, r)?;
        let kind = self.closing(r).unwrap_or(kind);
        let t = self.slope;
        let (lo, hi) = (bracket[0] / t, bracket[1] / t);
        Some(Event {
            // (`+ 0.0` turns a -0 into 0)
            height: r / t + 0.0,
            bracket: if lo <= hi { [lo, hi] } else { [hi, lo] },
            proved,
            kind,
        })
    }

    /// Two Newton steps on the polynomial itself.
    fn polish(&self, poly: Poly, mut r: f64, c1: f64, c2: f64) -> f64 {
        for _ in 0..2 {
            let (Some(f), df) = (self.eval::<f64>(poly, r), c1 + 2.0 * c2 * r) else {
                break;
            };
            if df == 0.0 || !f.is_finite() {
                break;
            }
            let next = r - f / df;
            if !next.is_finite() {
                break;
            }
            r = next;
        }
        r
    }

    /// A bracket about `r` over which the polynomial, in intervals, changes sign; or a
    /// pseudo-zero, where its interval value at `r` holds 0.
    fn certify(&self, poly: Poly, r: f64) -> Option<([f64; 2], bool)> {
        let mut delta = 4.0 * f64::EPSILON * r.abs().max(self.scale);
        for _ in 0..10 {
            let (lo, hi) = (r - delta, r + delta);
            let fl = self.eval::<Iv>(poly, Iv::exact(lo))?;
            let fh = self.eval::<Iv>(poly, Iv::exact(hi))?;
            let up = fl.neg_sign() == Verdict::Yes && fh.pos() == Verdict::Yes;
            let down = fl.pos() == Verdict::Yes && fh.neg_sign() == Verdict::Yes;
            if up || down {
                return Some(([lo, hi], true));
            }
            delta *= 8.0;
        }
        let f = self.eval::<Iv>(poly, Iv::exact(r))?;
        (f.0.lo <= 0.0 && f.0.hi >= 0.0).then_some(([r, r], false))
    }

    /// The event a root means, if the moved pieces really meet there.
    fn verify(&self, what: What, d: f64) -> Option<EventKind> {
        let tol = self.tol;
        let src = |k: usize| self.pieces.get(k).map(|p| p.src);
        match what {
            What::Collapse { piece } => {
                let pc = self.pieces.get(piece)?;
                let (u, v) = (pc.from?, pc.to?);
                let (a, b) = (self.pos(u, d)?, self.pos(v, d)?);
                let (vu, vv) = (self.verts.get(u)?, self.verts.get(v)?);
                (a.sub(b).norm() <= tol).then_some(EventKind::WallsMeet {
                    at: a.pt(),
                    between: [src(vu.left)?, src(vv.right)?],
                })
            }
            What::Split { vert, piece } => {
                let x = self.pos(vert, d)?;
                let vx = self.verts.get(vert)?;
                self.on_piece(piece, x, d).then_some(EventKind::WallsMeet {
                    at: x.pt(),
                    between: [src(vx.left)?, src(piece)?],
                })
            }
            What::Touch { a, b, mode } => {
                let x = self.contact(a, b, mode, d)?;
                (self.on_piece(a, x, d) && self.on_piece(b, x, d)).then_some(EventKind::WallsMeet {
                    at: x.pt(),
                    between: [src(a)?, src(b)?],
                })
            }
            What::Apart { vert } => {
                let vx = self.verts.get(vert)?;
                Some(EventKind::Apart {
                    at: self.pos(vert, d)?.pt(),
                    between: [src(vx.left)?, src(vx.right)?],
                })
            }
            What::Zero { piece } => match self.piece_car(piece) {
                Carrier::Circle { c, .. } => Some(EventKind::WallsMeet {
                    at: c.pt(),
                    between: [src(piece)?, src(piece)?],
                }),
                Carrier::Line { .. } => None,
            },
        }
    }

    /// Where two carriers touch at `d`.
    fn contact(&self, a: usize, b: usize, mode: u8, d: f64) -> Option<V> {
        match (self.piece_car(a), self.piece_car(b)) {
            (Carrier::Line { n, c }, Carrier::Circle { c: cc, .. })
            | (Carrier::Circle { c: cc, .. }, Carrier::Line { n, c }) => {
                let s = n.dot(cc) - (c + d);
                Some(cc.sub(n.scale(s)))
            }
            (
                Carrier::Circle {
                    c: c1,
                    r: r1,
                    s: s1,
                },
                Carrier::Circle { c: c2, .. },
            ) => {
                let rho = r1 - s1 * d;
                let dv = c2.sub(c1);
                let len = dv.norm();
                if len == 0.0 {
                    let pc = self.pieces.get(a)?;
                    return match pc.from {
                        Some(v) => self.pos(v, d),
                        None => Some(c1.add(V::new(rho, 0.0))),
                    };
                }
                let e = dv.scale(1.0 / len);
                Some(if mode == 2 {
                    c1.sub(e.scale(rho))
                } else {
                    c1.add(e.scale(rho))
                })
            }
            _ => None,
        }
    }

    /// `x` lies on piece `k` at `d`, within the resolution.
    fn on_piece(&self, k: usize, x: V, d: f64) -> bool {
        let tol = self.tol;
        let Some(pc) = self.pieces.get(k) else {
            return false;
        };
        let near = |p: V| x.sub(p).norm() <= tol;
        match (
            pc.from.and_then(|v| self.pos(v, d)),
            pc.to.and_then(|v| self.pos(v, d)),
        ) {
            (Some(a), Some(b)) => {
                if near(a) || near(b) {
                    return true;
                }
                match pc.car {
                    Carrier::Line { n, c } => {
                        let ab = b.sub(a);
                        let l = x.sub(a).dot(ab);
                        (n.dot(x) - c - d).abs() <= tol && l >= 0.0 && l <= ab.dot(ab)
                    }
                    Carrier::Circle { c, r, s } => {
                        let rho = r - s * d;
                        if rho <= tol {
                            return near(c);
                        }
                        let ang = |p: V| {
                            let (u, w) = (a.sub(c), p.sub(c));
                            fmath::atan2(s * u.cross(w), u.dot(w)).rem_euclid(TAU)
                        };
                        (x.sub(c).norm() - rho).abs() <= tol && ang(x) <= ang(b)
                    }
                }
            }
            _ => match pc.car {
                Carrier::Circle { c, r, s } => (x.sub(c).norm() - (r - s * d)).abs() <= tol,
                Carrier::Line { .. } => false,
            },
        }
    }

    /// The closing the whole section makes at `d`, if it shrinks to a point or a segment.
    fn closing(&self, d: f64) -> Option<EventKind> {
        let [ring] = self.rings.as_slice() else {
            return None;
        };
        let tol = self.tol;
        let range = ring.first..ring.first + ring.len;
        if let (
            1,
            Some(Piece {
                car: Carrier::Circle { c, r, s },
                from: None,
                ..
            }),
        ) = (ring.len, self.pieces.get(ring.first))
        {
            return ((r - s * d).abs() <= tol).then_some(EventKind::Apex { point: c.pt() });
        }
        let mut pts = Vec::new();
        for k in range {
            let pc = self.pieces.get(k)?;
            let (a, b) = (self.pos(pc.from?, d)?, self.pos(pc.to?, d)?);
            if let Carrier::Circle { r, s, .. } = pc.car
                && a.sub(b).norm() > tol
                && r - s * d > tol
            {
                return None;
            }
            pts.push(a);
        }
        let k = pts.len() as f64;
        let mean = pts
            .iter()
            .fold(V::new(0.0, 0.0), |m, p| m.add(*p))
            .scale(1.0 / k);
        if pts.iter().all(|p| p.sub(mean).norm() <= tol) {
            return Some(EventKind::Apex { point: mean.pt() });
        }
        let mut far = (0.0, mean, mean);
        for (i, p) in pts.iter().enumerate() {
            for q in pts.iter().skip(i + 1) {
                let l = p.sub(*q).norm();
                if l > far.0 {
                    far = (l, *p, *q);
                }
            }
        }
        let (len, from, to) = far;
        let u = to.sub(from).scale(1.0 / len);
        let on = |p: &V| {
            let w = p.sub(from);
            let t = w.dot(u);
            u.cross(w).abs() <= tol && t >= -tol && t <= len + tol
        };
        pts.iter().all(on).then_some(EventKind::Ridge {
            from: from.pt(),
            to: to.pt(),
        })
    }
}

#[derive(Debug, Clone, Copy)]
struct Ring {
    in_loop: LoopId,
    first: usize,
    len: usize,
}

#[derive(Debug, Clone, Copy)]
struct Piece {
    car: Carrier,
    src: SegmentRef,
    /// The profile segment it moves, `None` for a piece a corner rule inserted.
    base: Option<Segment>,
    from: Option<usize>,
    to: Option<usize>,
}

#[derive(Debug, Clone, Copy)]
struct Vertex {
    left: usize,
    right: usize,
    at: V,
    kind: Vert,
}

/// How a vertex moves: along the normal of a smooth joint, along the meet of two lines,
/// or on the branch of two carriers' meet that starts at the joint.
#[derive(Debug, Clone, Copy)]
enum Vert {
    Smooth {
        n: V,
    },
    LineLine,
    Meet {
        sgn: f64,
        /// The two pieces' carriers as they pass through the joint ([`through`]).
        cars: [Carrier; 2],
        /// Whether they touch there.
        touch: bool,
    },
}

/// A moved segment's carrier: `n·x = c + d`, or the circle about `c` of radius `r - s·d`.
#[derive(Debug, Clone, Copy)]
enum Carrier {
    Line { n: V, c: f64 },
    Circle { c: V, r: f64, s: f64 },
}

impl Carrier {
    const fn of(car: PieceCarrier) -> Self {
        match car {
            PieceCarrier::Line { normal, offset } => Self::Line {
                n: V::new(normal.x, normal.y),
                c: offset,
            },
            PieceCarrier::Circle {
                centre,
                radius,
                sense,
            } => Self::Circle {
                c: V::of(centre),
                r: radius,
                s: sigma(sense),
            },
        }
    }

    fn plan(self) -> PieceCarrier {
        match self {
            Self::Line { n, c } => PieceCarrier::Line {
                normal: Vec2::new(n.x, n.y),
                offset: c,
            },
            Self::Circle { c, r, s } => PieceCarrier::Circle {
                centre: c.pt(),
                radius: r,
                sense: if s > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            },
        }
    }
}

/// The boxes of the vertices and of the pieces over one window; `None` is unbounded.
type Boxes = (Vec<Option<Bx>>, Vec<Option<Bx>>);

/// Whether at least `CROWDED_NUM / CROWDED_DEN` of the pairs of boxes in `bs` overlap in
/// x: counted from the sorted left ends in O(n log n), before any pair is looked at.
fn crowded(bs: &Boxes) -> bool {
    let xs: Vec<(f64, f64)> =
        bs.0.iter()
            .chain(&bs.1)
            .map(|b| b.map_or((f64::NEG_INFINITY, f64::INFINITY), |b| (b.lo.x, b.hi.x)))
            .collect();
    let mut lo: Vec<f64> = xs.iter().map(|x| x.0).collect();
    lo.sort_by(f64::total_cmp);
    // Each overlapping pair is counted once, from the box whose left end comes first; a
    // pair with equal left ends is not counted, which only errs toward the sweep.
    let overlaps: usize = xs
        .iter()
        .map(|&(a, b)| {
            lo.partition_point(|&l| l <= b)
                .saturating_sub(lo.partition_point(|&l| l <= a))
        })
        .sum();
    let n = xs.len();
    overlaps.saturating_mul(CROWDED_DEN)
        >= (n * n.saturating_sub(1) / 2).saturating_mul(CROWDED_NUM)
}

/// The share of pairs of boxes overlapping in x at which a window counts as crowded.
const CROWDED_NUM: usize = 3;
const CROWDED_DEN: usize = 4;

/// Whether the boxes of two items (a vertex, or a piece when `piece`) meet in `bs`; an
/// unbounded box meets everything.
fn boxes_meet(bs: &Boxes, apiece: bool, j: usize, piece: bool, i: usize) -> bool {
    let get = |piece: bool, k: usize| {
        let list = if piece { &bs.1 } else { &bs.0 };
        list.get(k).copied().flatten().unwrap_or(Bx::ALL)
    };
    get(apiece, j).meets(get(piece, i))
}

/// A candidate root: `key` is its distance along the draft, `seq` its order found, which
/// breaks ties.
#[derive(Debug, Clone, Copy)]
struct Cand {
    key: f64,
    seq: usize,
    r: f64,
    poly: Poly,
    what: What,
}

impl PartialEq for Cand {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}

impl Eq for Cand {}

impl PartialOrd for Cand {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}

impl Ord for Cand {
    /// Reversed, so the max-heap pops the nearest (and first found) candidate.
    fn cmp(&self, o: &Self) -> Ordering {
        o.key.total_cmp(&self.key).then(o.seq.cmp(&self.seq))
    }
}

/// An axis-aligned box.
#[derive(Debug, Clone, Copy)]
struct Bx {
    lo: V,
    hi: V,
}

impl Bx {
    /// The unbounded box, which meets everything.
    const ALL: Self = Self {
        lo: V::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        hi: V::new(f64::INFINITY, f64::INFINITY),
    };

    fn meets(self, o: Self) -> bool {
        self.lo.x <= o.hi.x && o.lo.x <= self.hi.x && self.lo.y <= o.hi.y && o.lo.y <= self.hi.y
    }

    const fn of(p: V, q: V) -> Self {
        Self {
            lo: V::new(p.x.min(q.x), p.y.min(q.y)),
            hi: V::new(p.x.max(q.x), p.y.max(q.y)),
        }
    }

    const fn join(self, o: Self) -> Self {
        Self {
            lo: V::new(self.lo.x.min(o.lo.x), self.lo.y.min(o.lo.y)),
            hi: V::new(self.hi.x.max(o.hi.x), self.hi.y.max(o.hi.y)),
        }
    }

    /// Grown by `r` on every side; `None` when not finite.
    fn pad(self, r: f64) -> Option<Self> {
        Self {
            lo: V::new(self.lo.x - r, self.lo.y - r),
            hi: V::new(self.hi.x + r, self.hi.y + r),
        }
        .finite()
    }

    fn finite(self) -> Option<Self> {
        [self.lo.x, self.lo.y, self.hi.x, self.hi.y]
            .iter()
            .all(|x| x.is_finite())
            .then_some(self)
    }
}

#[derive(Debug, Clone, Copy)]
enum Poly {
    /// A vertex moving on a line lies on a carrier.
    On { vert: usize, on: On },
    /// Two vertices moving on lines coincide (one coordinate).
    Equal { u: usize, v: usize, y: bool },
    /// A meet's two carriers and a third through one point.
    Concur { vert: usize, on: On },
    /// A corner's meet has a zero half-chord.
    Chord { vert: usize },
    /// A line and a circle touch (`mode` 0, 1: either side), or two circles (0: outside,
    /// 1: the second inside, 2: the first inside).
    Touch { a: usize, b: usize, mode: u8 },
    /// A radius is 0.
    Radius { piece: usize },
}

/// Which carrier: a piece's own, or the one a vertex moves on, of the piece before it or after.
#[derive(Debug, Clone, Copy)]
enum On {
    Piece(usize),
    Before(usize),
    After(usize),
}

#[derive(Debug, Clone, Copy)]
enum What {
    Collapse { piece: usize },
    Split { vert: usize, piece: usize },
    Touch { a: usize, b: usize, mode: u8 },
    Apart { vert: usize },
    Zero { piece: usize },
}

/// The arithmetic the polynomials are evaluated in: floats for the roots, intervals for
/// their certificates.
trait Num:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self>
{
    fn of(x: f64) -> Self;
    fn root(self) -> Self;
}

impl Num for f64 {
    fn of(x: f64) -> Self {
        x
    }
    fn root(self) -> Self {
        self.max(0.0).sqrt()
    }
}

impl Num for Iv {
    fn of(x: f64) -> Self {
        Self::exact(x)
    }
    fn root(self) -> Self {
        self.sqrt()
    }
}

/// A line moving with `d`: `n·x = b0 + b1·d`.
#[derive(Debug, Clone, Copy)]
struct Gl<T> {
    nx: T,
    ny: T,
    b0: T,
    b1: T,
}

/// A point moving on a line with `d`: `(a + d·b) / w`.
#[derive(Debug, Clone, Copy)]
struct Lp<T> {
    ax: T,
    ay: T,
    bx: T,
    by: T,
    w: T,
}

fn gl<T: Num>(car: &Carrier) -> Option<Gl<T>> {
    match *car {
        Carrier::Line { n, c } => Some(Gl {
            nx: T::of(n.x),
            ny: T::of(n.y),
            b0: T::of(c),
            b1: T::of(1.0),
        }),
        Carrier::Circle { .. } => None,
    }
}

/// The radical axis of two moving circles: linear in `d`, since both radii are.
fn radax<T: Num>(a: &Carrier, b: &Carrier) -> Option<Gl<T>> {
    match (*a, *b) {
        (
            Carrier::Circle {
                c: c1,
                r: r1,
                s: s1,
            },
            Carrier::Circle {
                c: c2,
                r: r2,
                s: s2,
            },
        ) => {
            let (x1, y1, x2, y2) = (T::of(c1.x), T::of(c1.y), T::of(c2.x), T::of(c2.y));
            let (r1, r2) = (T::of(r1), T::of(r2));
            let two = T::of(2.0);
            Some(Gl {
                nx: two * (x2 - x1),
                ny: two * (y2 - y1),
                b0: (x2 * x2 + y2 * y2) - (x1 * x1 + y1 * y1) - r2 * r2 + r1 * r1,
                b1: two * (T::of(s2) * r2 - T::of(s1) * r1),
            })
        }
        _ => None,
    }
}

fn meet<T: Num>(g: Gl<T>, h: Gl<T>) -> Lp<T> {
    Lp {
        ax: g.b0 * h.ny - h.b0 * g.ny,
        bx: g.b1 * h.ny - h.b1 * g.ny,
        ay: h.b0 * g.nx - g.b0 * h.nx,
        by: h.b1 * g.nx - g.b1 * h.nx,
        w: g.nx * h.ny - g.ny * h.nx,
    }
}

/// How far a moving line point is off a carrier, scaled by `w` (`w^2` for a circle).
fn on_carrier<T: Num>(p: &Lp<T>, car: &Carrier, d: T) -> T {
    let (px, py) = (p.ax + d * p.bx, p.ay + d * p.by);
    match *car {
        Carrier::Line { n, c } => T::of(n.x) * px + T::of(n.y) * py - (T::of(c) + d) * p.w,
        Carrier::Circle { c, r, s } => {
            let (qx, qy) = (px - T::of(c.x) * p.w, py - T::of(c.y) * p.w);
            let rw = (T::of(r) - T::of(s) * d) * p.w;
            qx * qx + qy * qy - rw * rw
        }
    }
}

/// The squared half-chord of a corner's meet (times `4D^2` for two circles).
fn chord<T: Num>(a: &Carrier, b: &Carrier, d: T) -> Option<T> {
    match (*a, *b) {
        (Carrier::Line { n, c }, Carrier::Circle { c: cc, r, s })
        | (Carrier::Circle { c: cc, r, s }, Carrier::Line { n, c }) => {
            let sd = T::of(n.x) * T::of(cc.x) + T::of(n.y) * T::of(cc.y) - (T::of(c) + d);
            let rho = T::of(r) - T::of(s) * d;
            Some(rho * rho - sd * sd)
        }
        (
            Carrier::Circle {
                c: c1,
                r: r1,
                s: s1,
            },
            Carrier::Circle {
                c: c2,
                r: r2,
                s: s2,
            },
        ) => {
            let (dx, dy) = (T::of(c2.x) - T::of(c1.x), T::of(c2.y) - T::of(c1.y));
            let d2 = dx * dx + dy * dy;
            let p1 = T::of(r1) - T::of(s1) * d;
            let p2 = T::of(r2) - T::of(s2) * d;
            let k = d2 + p1 * p1 - p2 * p2;
            Some(T::of(4.0) * d2 * p1 * p1 - k * k)
        }
        _ => None,
    }
}

fn touch<T: Num>(a: &Carrier, b: &Carrier, mode: u8, d: T) -> Option<T> {
    match (*a, *b) {
        (Carrier::Line { n, c }, Carrier::Circle { c: cc, r, s })
        | (Carrier::Circle { c: cc, r, s }, Carrier::Line { n, c }) => {
            let sd = T::of(n.x) * T::of(cc.x) + T::of(n.y) * T::of(cc.y) - (T::of(c) + d);
            let rho = T::of(r) - T::of(s) * d;
            Some(if mode == 0 { sd - rho } else { sd + rho })
        }
        (
            Carrier::Circle {
                c: c1,
                r: r1,
                s: s1,
            },
            Carrier::Circle {
                c: c2,
                r: r2,
                s: s2,
            },
        ) => {
            let (dx, dy) = (T::of(c2.x) - T::of(c1.x), T::of(c2.y) - T::of(c1.y));
            let len = (dx * dx + dy * dy).root();
            let p1 = T::of(r1) - T::of(s1) * d;
            let p2 = T::of(r2) - T::of(s2) * d;
            Some(match mode {
                0 => len - p1 - p2,
                1 => len - p1 + p2,
                _ => len + p1 - p2,
            })
        }
        _ => None,
    }
}

/// The real roots of `c0 + c1·x + c2·x^2`, by the stable formula; a double root when
/// the discriminant is negative only by rounding.
fn roots(c0: f64, c1: f64, c2: f64) -> Vec<f64> {
    if c2 == 0.0 {
        return if c1 == 0.0 {
            Vec::new()
        } else {
            vec![-c0 / c1]
        };
    }
    let disc = c1 * c1 - 4.0 * c2 * c0;
    let size = c1 * c1 + (4.0 * c2 * c0).abs();
    if disc < 0.0 {
        return if -disc <= 1e-10 * size {
            vec![-c1 / (2.0 * c2)]
        } else {
            Vec::new()
        };
    }
    let q = -0.5 * (c1 + c1.signum() * disc.sqrt());
    if q == 0.0 {
        return vec![0.0];
    }
    vec![q / c2, c0 / q]
}

/// The meet of two carriers at `d`: the chord's midpoint, the squared half-chord, and
/// the unit direction along the chord.
fn meet_parts(a: &Carrier, b: &Carrier, d: f64) -> Option<(V, f64, V)> {
    match (*a, *b) {
        (Carrier::Line { n, c }, Carrier::Circle { c: cc, r, s })
        | (Carrier::Circle { c: cc, r, s }, Carrier::Line { n, c }) => {
            let sd = n.dot(cc) - (c + d);
            let rho = r - s * d;
            Some((cc.sub(n.scale(sd)), rho * rho - sd * sd, V::new(n.y, -n.x)))
        }
        (
            Carrier::Circle {
                c: c1,
                r: r1,
                s: s1,
            },
            Carrier::Circle {
                c: c2,
                r: r2,
                s: s2,
            },
        ) => {
            let dv = c2.sub(c1);
            let len = dv.norm();
            if len == 0.0 {
                return None;
            }
            let e = dv.scale(1.0 / len);
            let (p1, p2) = (r1 - s1 * d, r2 - s2 * d);
            let a = (len * len + p1 * p1 - p2 * p2) / (2.0 * len);
            Some((c1.add(e.scale(a)), p1 * p1 - a * a, e.perp()))
        }
        _ => None,
    }
}

/// The vertex of two carriers meeting at the joint `p`: on the branch through `p`.
///
/// At a cusp (`cusp` holds `b`'s tangent `t` there and whether the corner opens a gap) the
/// carriers touch at `p`: both branches start there, `p - m` is rounding, and the branch is
/// read from the corner instead (PF5996). Near the tip both pieces run along `t`, so any wedge
/// between them lies that way. Where the moved pieces overlap (no gap) the wedge's tip moves
/// into it, along `t`; where they part (a gap the carriers extend across) it moves back,
/// along `-t`. The meet moves by `sqrt(h2)` along `±u`, so the branch is the sign of `u`
/// on that direction.
fn meet_kind(cars: [Carrier; 2], p: V, touch: bool, cusp: Option<(V, bool)>) -> Vert {
    let [a, b] = cars;
    match meet_parts(&a, &b, 0.0) {
        Some((m, _, u)) => {
            let lean = match cusp {
                Some((t, gap)) => u.dot(if gap { t.scale(-1.0) } else { t }),
                None => p.sub(m).dot(u),
            };
            Vert::Meet {
                sgn: if lean < 0.0 { -1.0 } else { 1.0 },
                cars,
                touch,
            }
        }
        None => Vert::LineLine,
    }
}

/// `cars`, the carriers of the pieces before and after the joint `p`, as they pass through it,
/// and whether they touch there.
///
/// An arc's ends lie on its circle within the resolution only, and its carrier's radius is the
/// mean of theirs, so the carriers of two pieces need not meet at the joint they share. Where
/// they cross well they do within the resolution, and the joint moves on them. Where they all but
/// touch they miss each other by a rounding, or cross far to either side of it (`sqrt(2 r e)` for
/// `e` across), as circles about all but one centre do: the joint then moves on circles through
/// its own corner. Where the pieces run opposite ways there and the carriers' nearest point to a
/// touch is within the resolution of the joint, they touch: the circle's radius is the line's
/// distance, and two circles share what is between them. So they do where both pieces, `span`
/// long from end to end, run from the joint towards that point and past it: they would cross
/// again as far on the other side, with a sliver between that the resolution has no room for.
fn through(cars: [Carrier; 2], p: V, span: [f64; 2], tol: f64) -> ([Carrier; 2], bool) {
    let own = cars.map(|car| match car {
        Carrier::Circle { c, s, .. } => Carrier::Circle {
            c,
            r: p.sub(c).norm(),
            s,
        },
        Carrier::Line { .. } => car,
    });
    let [a, b] = own;
    let heading = |car: Carrier| match car {
        Carrier::Line { n, .. } => n.perp().scale(-1.0),
        Carrier::Circle { c, s, .. } => p.sub(c).perp().scale(s),
    };
    let on = heading(b);
    // the carriers as they are, where they meet at the joint
    let given = meet_parts(&cars[0], &cars[1], 0.0).is_some_and(|(m, h2, u)| {
        let to = p.sub(m);
        let side = if to.dot(u) < 0.0 { -1.0 } else { 1.0 };
        h2 >= 0.0 && to.sub(u.scale(side * h2.sqrt())).norm() <= tol
    });
    let crossing = (if given { cars } else { own }, false);
    let Some((m, h2, _)) = meet_parts(&a, &b, 0.0).filter(|_| heading(a).dot(on) < 0.0) else {
        return crossing;
    };
    let half = h2.max(0.0).sqrt();
    let again = on.dot(m.sub(p)) > 0.0 && span[0].min(span[1]) > 2.0 * half;
    // how far apart the two are between their crossings, at most: each arc's own height over
    // the chord there
    let sliver: f64 = own
        .iter()
        .map(|car| match car {
            Carrier::Circle { r, .. } if *r > 0.0 => h2.max(0.0) / r,
            _ => 0.0,
        })
        .sum();
    if !(half <= tol || (again && sliver <= tol)) {
        return crossing;
    }
    let set = |car: Carrier, r: f64| match car {
        Carrier::Circle { c, s, .. } => Carrier::Circle { c, r, s },
        Carrier::Line { .. } => car,
    };
    let to = match own {
        [Carrier::Line { n, c }, Carrier::Circle { c: cc, .. }]
        | [Carrier::Circle { c: cc, .. }, Carrier::Line { n, c }] => {
            let r = (n.dot(cc) - c).abs();
            [set(a, r), set(b, r)]
        }
        [
            Carrier::Circle { c: c1, r: r1, .. },
            Carrier::Circle { c: c2, r: r2, .. },
        ] => {
            let len = c2.sub(c1).norm();
            // side by side, or one inside the other
            let (beside, inside) = (len - (r1 + r2), len - (r1 - r2).abs());
            if beside.abs() <= inside.abs() {
                [set(a, r1 + 0.5 * beside), set(b, r2 + 0.5 * beside)]
            } else {
                let out = 0.5 * inside * if r1 > r2 { 1.0 } else { -1.0 };
                [set(a, r1 + out), set(b, r2 - out)]
            }
        }
        lines => lines,
    };
    (to, true)
}

/// The turn at a cusp where `a` ends and `b` starts, +1 or -1 (0 where the pieces agree to
/// second order, which no draft separates): in the frame of `b`'s tangent `t` and left normal
/// the piece `b` leans by `k_b s^2 / 2` at distance `s` along it and `a`, run back from the
/// tip, by `-k_a s^2 / 2` (`k` the signed curvature of travel, positive turning left). The
/// region is between them (a horn, convex, +1) where `a` leans further left than `b`, that is
/// where `k_a + k_b < 0`.
fn cusp_turn(a: &Segment, b: &Segment) -> f64 {
    let curvature = |seg: &Segment| match *seg {
        Segment::Arc { .. } | Segment::Circle { .. } => match carrier(seg) {
            Carrier::Circle { r, s, .. } if r > 0.0 => s / r,
            _ => 0.0,
        },
        _ => 0.0,
    };
    let k = curvature(a) + curvature(b);
    if k < 0.0 {
        1.0
    } else if k > 0.0 {
        -1.0
    } else {
        0.0
    }
}

/// How far apart a segment's ends are, a whole circle's its diameter.
fn span(s: &Segment) -> f64 {
    match *s {
        Segment::Circle { radius, .. } => 2.0 * radius,
        _ => V::of(s.end()).sub(V::of(s.start())).norm(),
    }
}

const fn sigma(s: Sense) -> f64 {
    match s {
        Sense::Forward => 1.0,
        Sense::Reversed => -1.0,
    }
}

fn carrier(seg: &Segment) -> Carrier {
    match *seg {
        // A general segment is not reached (`offset_within` stops at one): its chord.
        Segment::Line { .. }
        | Segment::Ellipse { .. }
        | Segment::Cubic { .. }
        | Segment::Conic { .. }
        | Segment::Bezier(_) => {
            let (a, b) = (V::of(seg.start()), V::of(seg.end()));
            let n = b.sub(a).unit().perp();
            Carrier::Line { n, c: n.dot(a) }
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let c = V::of(centre);
            let r = 0.5 * (V::of(start).sub(c).norm() + V::of(end).sub(c).norm());
            Carrier::Circle {
                c,
                r,
                s: sigma(sense),
            }
        }
        Segment::Circle {
            centre,
            radius,
            sense,
            ..
        } => Carrier::Circle {
            c: V::of(centre),
            r: radius,
            s: sigma(sense),
        },
    }
}

/// The unit tangent of travel at a segment's end (`at_end`) or start.
fn tangent_at(seg: &Segment, at_end: bool) -> V {
    match *seg {
        Segment::Line { start, end } => V::of(end).sub(V::of(start)).unit(),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let q = if at_end { end } else { start };
            V::of(q)
                .sub(V::of(centre))
                .unit()
                .perp()
                .scale(sigma(sense))
        }
        Segment::Circle { seam, sense, .. } => V::new(seam.x, seam.y).perp().scale(sigma(sense)),
        // Not reached: `offset_within` stops at a general segment.
        Segment::Ellipse { .. }
        | Segment::Cubic { .. }
        | Segment::Conic { .. }
        | Segment::Bezier(_) => V::of(seg.end()).sub(V::of(seg.start())).unit(),
    }
}

/// The diameter of a loop's box, and its largest coordinate magnitude.
fn extent(segs: &[Segment]) -> (f64, f64) {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    let mut grow = |x: f64, y: f64, r: f64| {
        b = [
            b[0].min(x - r),
            b[1].min(y - r),
            b[2].max(x + r),
            b[3].max(y + r),
        ];
    };
    for s in segs {
        match *s {
            Segment::Line { start, end } => {
                grow(start.x, start.y, 0.0);
                grow(end.x, end.y, 0.0);
            }
            Segment::Arc { centre, start, .. } => {
                grow(centre.x, centre.y, V::of(start).sub(V::of(centre)).norm());
            }
            Segment::Circle { centre, radius, .. } => grow(centre.x, centre.y, radius),
            Segment::Ellipse { .. }
            | Segment::Cubic { .. }
            | Segment::Conic { .. }
            | Segment::Bezier(_) => {
                let q = crate::general::bbox(s);
                grow(q[0], q[2], 0.0);
                grow(q[1], q[3], 0.0);
            }
        }
    }
    let diam = fmath::hypot(b[2] - b[0], b[3] - b[1]);
    let big = b.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    (diam, big)
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct V {
    x: f64,
    y: f64,
}

impl V {
    const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }
    const fn of(p: Point2) -> Self {
        Self { x: p.x, y: p.y }
    }
    const fn pt(self) -> Point2 {
        Point2::new(self.x, self.y)
    }
    fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y)
    }
    fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y)
    }
    fn scale(self, k: f64) -> Self {
        Self::new(self.x * k, self.y * k)
    }
    fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y
    }
    fn cross(self, o: Self) -> f64 {
        self.x * o.y - self.y * o.x
    }
    /// A quarter turn counter-clockwise: the left normal of a direction.
    fn perp(self) -> Self {
        Self::new(-self.y, self.x)
    }
    fn norm(self) -> f64 {
        fmath::hypot(self.x, self.y)
    }
    fn unit(self) -> Self {
        let l = self.norm();
        if l == 0.0 { self } else { self.scale(1.0 / l) }
    }
}
