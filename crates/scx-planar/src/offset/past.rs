// Written for solidcorex. Apache-2.0.
//! [`Offset::past`]: the regions an offset's section becomes at its first event, where
//! two walls meet and the section goes on in a new shape (research 78 §5, the staged
//! taper).
//!
//! At the event's height every moved piece is taken as it is there. A piece that has
//! shrunk to within the resolution (a wall's length vanishing, an arc's radius reaching 0)
//! is left out; the rest are cut where they meet, a stretch where two pieces run along
//! each other in opposite directions (a neck closing) is dropped, having material on
//! neither side, and what is left is traced into regions, material on the left, by the
//! arrangement [`boolean`](crate::boolean) uses. Events at one height within the
//! resolution are all taken at once. Each region's segments name the pieces they lie on,
//! so a builder carries every wall on above the event on the surface it had below. Where
//! walls meet in one point (a round hole reaching the side, or another hole) the region is
//! pinched there ([`Region::pinches`]), and its offset opens or closes at the pinch as the
//! draft goes on ([`offset`](super::offset)).
//!
//! The pin has no counterpart: its taper meets a wall collision with ruled surfaces of the
//! untrimmed offsets, merged and united (`surface_intersection_method`); here the section
//! above the event is the next stage's profile (research 88, make-primitives slice 2).

use core::fmt;

use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::vector2d::Point2;

use super::{EventKind, Offset, OffsetError};
use crate::boolean::directed_regions;
use crate::error::SegmentRef;
use crate::{Region, RegionBooleanError, Segment, is_short};

/// A moved piece of an offset: the piece at `piece` of the ring at `ring` of
/// [`Offset::plan`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PlanRef {
    /// The ring, in [`Offset::plan`]'s order.
    pub ring: usize,
    /// The piece, in the ring's order.
    pub piece: usize,
}

/// One region of an offset's section at its first event, as the section goes on above it.
#[derive(Debug, Clone)]
pub struct Above {
    /// The region, outer loop counter-clockwise and holes clockwise (no loop is reversed).
    pub region: Region,
    /// For each loop of the region (the outer first, then the holes in the region's order)
    /// and each of its segments, the moved pieces it lies on, least first: one, or several
    /// on one line or circle that the event joined (a neck's two sides once the neck is
    /// gone).
    pub sources: Vec<Vec<Vec<PlanRef>>>,
}

/// Why [`Offset::past`] has no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PastError {
    /// The offset has no event up to its reach: the section never changes there.
    NoEvent,
    /// The event closes the section ([`EventKind::Apex`] or [`EventKind::Ridge`]): nothing
    /// goes on above it.
    Closes {
        /// The event's height.
        height: f64,
    },
    /// The event is a corner's carriers parting ([`EventKind::Apart`]): the corner rule
    /// cannot fill the corner past it.
    Apart {
        /// The corner, at the event's height.
        at: Point2,
        /// The segment ending at the corner, and the one starting there.
        between: [SegmentRef; 2],
    },
    /// The offset cannot be taken at the event ([`OffsetError::GeneralCurve`]).
    Offset(OffsetError),
    /// The pieces at the event make no regions: a meet the arrangement cannot settle, or a
    /// touch whose loops cannot be told apart beside it ([`Region::with_pinches`]).
    Arrangement(RegionBooleanError),
}

impl PastError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoEvent | Self::Closes { .. } => ErrorKind::Refused,
            Self::Offset(e) => e.kind(),
            Self::Apart { .. } => ErrorKind::Unsupported,
            Self::Arrangement(e) => match e {
                RegionBooleanError::Exhausted(_) => ErrorKind::Exhausted,
                RegionBooleanError::Stopped => ErrorKind::Cancelled,
                RegionBooleanError::Defect => ErrorKind::Defect,
                _ => ErrorKind::Unsupported,
            },
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoEvent => "NoEvent",
            Self::Closes { .. } => "Closes",
            Self::Apart { .. } => "Apart",
            Self::Offset(e) => e.name(),
            Self::Arrangement(_) => "Arrangement",
        }
    }
}

impl fmt::Display for PastError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoEvent => f.write_str("the offset has no event within its reach"),
            Self::Closes { height } => write!(f, "the section closes at height {height}"),
            Self::Apart { at, between } => write!(
                f,
                "the corner of {} and {} at ({}, {}) parts past the event",
                between[0], between[1], at.x, at.y
            ),
            Self::Offset(e) => write!(f, "{e}"),
            Self::Arrangement(e) => write!(f, "the section at the event: {e}"),
        }
    }
}

impl core::error::Error for PastError {}

impl Offset {
    /// The regions the section becomes at the first event, where walls meet
    /// ([`EventKind::WallsMeet`]) and the section goes on: each the profile of the next
    /// stage, its segments naming the moved pieces they lie on. Empty where nothing is left
    /// beyond the resolution.
    ///
    /// # Errors
    ///
    /// [`PastError::NoEvent`] and [`PastError::Closes`] where there is no event to pass or
    /// it closes the section; [`PastError::Apart`] where a corner parts;
    /// [`PastError::Offset`] for an ellipse arc or a cubic; [`PastError::Arrangement`] where
    /// the section at the event makes no regions, or the budget or the stop ends the work
    /// (a unit per pair of pieces crossed).
    pub fn past(&self, budget: &mut Budget, stop: &Stop) -> Result<Vec<Above>, PastError> {
        if let Some(at) = self.general {
            return Err(PastError::Offset(OffsetError::GeneralCurve { at }));
        }
        let e = self.first.ok_or(PastError::NoEvent)?;
        match e.kind {
            EventKind::WallsMeet { .. } => {}
            EventKind::Apart { at, between } => return Err(PastError::Apart { at, between }),
            EventKind::Apex { .. } | EventKind::Ridge { .. } => {
                return Err(PastError::Closes { height: e.height });
            }
        }
        let d = e.height * self.slope;
        let mut tagged: Vec<(Segment, usize)> = Vec::new();
        let mut refs: Vec<PlanRef> = Vec::new();
        for (r, ring) in self.rings.iter().enumerate() {
            for p in 0..ring.len {
                let Some(s) = self.piece_at(ring.first + p, d) else {
                    continue;
                };
                let gone = match s {
                    Segment::Circle { radius, .. } => radius <= self.tol,
                    _ => is_short(&s, self.tol),
                };
                if !gone {
                    tagged.push((s, refs.len()));
                    refs.push(PlanRef { ring: r, piece: p });
                }
            }
        }
        if tagged.is_empty() {
            return Ok(Vec::new());
        }
        let built =
            directed_regions(&tagged, self.res, budget, stop).map_err(PastError::Arrangement)?;
        Ok(built
            .into_iter()
            .map(|(region, tags)| Above {
                region,
                sources: tags
                    .into_iter()
                    .map(|l| {
                        l.into_iter()
                            .map(|t| t.iter().filter_map(|&i| refs.get(i).copied()).collect())
                            .collect()
                    })
                    .collect(),
            })
            .collect())
    }
}
