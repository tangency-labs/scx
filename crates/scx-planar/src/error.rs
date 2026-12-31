// Written for solidcorex. Apache-2.0.
//! Why a region cannot be built, or a point cannot be placed in it.
//!
//! Errors follow research 62 §10: every cause has a kind ([`PlanarError::kind`]), a stable
//! name ([`PlanarError::name`]) and a Display of one frame. Every cause is the caller's
//! profile, kind `Refused`, except [`PlanarError::Undecided`], kind `Unsupported`: a valid
//! profile whose orientation or nesting the certified arithmetic cannot settle.
//!
//! [`Region::new`](crate::Region::new) reports one cause, found in a fixed order (research
//! 72 §14.6): numbers, then closure, then degenerate segments, then contacts between
//! segments, then nesting, then orientation.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `check_regions`: a NaN or a coordinate past `1e9` is `ProfileRefusal::FreeForm` | [`PlanarError::NotFinite`], [`PlanarError::OutOfRange`] |
//! | none: a whole circle is a curve of its own | [`PlanarError::CircleWithOthers`] for a circle in a loop with other segments |
//! | `check_regions`: a loop whose ends miss by more than the zone is refused | [`PlanarError::Open`] |
//! | `check_regions`: an arc of radius within the zone is refused | [`Degenerate::Radius`] |
//! | none: a segment shorter than the zone builds | [`Degenerate::Short`] |
//! | none: an arc whose ends lie on different circles builds | [`Degenerate::EndOffCircle`] |
//! | none: crossing and touching loops build | [`PlanarError::Crossing`], [`PlanarError::Touching`] |
//! | none: a hole outside the outer loop, or inside another hole, builds | [`PlanarError::HoleOutside`], [`PlanarError::HoleInHole`] |
//! | `ProfileRefusal::Budget` (`MAX_SEGMENTS`) | none: the contact test is sub-quadratic on profiles, 72 §14.6 |
//!
//! The profiles that build at the pin and bound no region are
//! `bug:planar-region-accepts-crossing-loops`.

use core::fmt;

use scx_num::error::ErrorKind;

/// Which loop of a profile: the outer loop, or a hole by its index in the holes given.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum LoopId {
    /// The outer loop.
    Outer,
    /// Hole `i`, in the order given.
    Hole(usize),
}

/// One segment of a profile: its loop and its index in that loop, as given.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SegmentRef {
    /// The loop.
    pub in_loop: LoopId,
    /// The index in the loop.
    pub segment: usize,
}

/// Why a segment is too small, or inconsistent, to be part of a profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Degenerate {
    /// A line shorter than the resolution, or a curve whose ends are not proved
    /// more than the resolution apart.
    Short,
    /// An arc whose radius is not proved more than the resolution.
    Radius,
    /// An arc whose ends are proved to lie on circles more than the resolution apart, or an
    /// ellipse arc whose ends are not proved within the resolution of its ellipse.
    EndOffCircle,
    /// A cubic whose tangent is not proved to turn less than a half turn (or whose end
    /// legs vanish), so it is not known to be simple.
    Turns,
    /// A loose arc past a whole turn by more than the resolution at its end
    /// ([`Segment::from_loose`](crate::Segment::from_loose)): it passes over itself.
    PastTurn,
    /// A loose conic whose weight is not above [`crate::MIN_CONIC_WEIGHT`]
    /// ([`Segment::from_loose`](crate::Segment::from_loose)).
    Weight,
}

/// Why a region cannot be built, or a point cannot be placed in it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PlanarError {
    /// A coordinate is infinite or NaN: closure cannot be judged.
    NotFinite {
        /// The first such segment.
        at: SegmentRef,
    },
    /// A point to place ([`Region::classify`](crate::Region::classify)) has a coordinate
    /// that is infinite or NaN: there is no place for it.
    PointNotFinite,
    /// A coordinate is outside `[1e-100, 1e9]` in magnitude (and not 0), where the exact
    /// orientation test would lose exactness to underflow or the resolution would drown in
    /// rounding.
    OutOfRange {
        /// The first such segment.
        at: SegmentRef,
    },
    /// A loop with no segments.
    Empty {
        /// The loop.
        in_loop: LoopId,
    },
    /// A loop does not close: segment `joint` ends further than the resolution from where
    /// the next segment (cyclically) starts, or is not proved within it.
    Open {
        /// The loop.
        in_loop: LoopId,
        /// The segment whose end misses.
        joint: usize,
        /// The distance left open, rounded.
        gap: f64,
    },
    /// A segment too small or inconsistent to be part of a profile.
    Degenerate {
        /// The segment.
        at: SegmentRef,
        /// Why.
        why: Degenerate,
    },
    /// A whole circle shares its loop with other segments: a circle is a loop on its own.
    CircleWithOthers {
        /// The first circle in the loop.
        at: SegmentRef,
    },
    /// Two segments are proved to cross at a point interior to both.
    Crossing {
        /// The lesser segment.
        a: SegmentRef,
        /// The greater segment.
        b: SegmentRef,
    },
    /// Two segments come within the resolution of each other away from a shared end (or
    /// are not proved apart there), and are not proved to cross.
    Touching {
        /// The lesser segment.
        a: SegmentRef,
        /// The greater segment.
        b: SegmentRef,
    },
    /// Hole `hole` is not inside the outer loop.
    HoleOutside {
        /// The hole's index.
        hole: usize,
    },
    /// Hole `inner` lies inside hole `outer`.
    HoleInHole {
        /// The enclosing hole.
        outer: usize,
        /// The enclosed hole.
        inner: usize,
    },
    /// The certified arithmetic cannot settle a loop's orientation or a winding number.
    Undecided {
        /// The loop.
        in_loop: LoopId,
    },
    /// The region's loops meet at a pinch ([`Region::with_pinches`](crate::Region::with_pinches)),
    /// which the operation does not hold: a valid region past the operation's reach.
    Pinched {
        /// The pinch (the region's first).
        at: scx_num::vector2d::Point2,
    },
}

impl PlanarError {
    /// The error with each segment it names given by `name`, a pair the lesser first.
    #[must_use]
    pub fn renamed(self, name: impl Fn(SegmentRef) -> SegmentRef) -> Self {
        let pair = |a: SegmentRef, b: SegmentRef| {
            let (a, b) = (name(a), name(b));
            if a <= b { (a, b) } else { (b, a) }
        };
        match self {
            Self::NotFinite { at } => Self::NotFinite { at: name(at) },
            Self::OutOfRange { at } => Self::OutOfRange { at: name(at) },
            Self::CircleWithOthers { at } => Self::CircleWithOthers { at: name(at) },
            Self::Open {
                in_loop,
                joint,
                gap,
            } => {
                let at = name(SegmentRef {
                    in_loop,
                    segment: joint,
                });
                Self::Open {
                    in_loop: at.in_loop,
                    joint: at.segment,
                    gap,
                }
            }
            Self::Degenerate { at, why } => Self::Degenerate { at: name(at), why },
            Self::Crossing { a, b } => {
                let (a, b) = pair(a, b);
                Self::Crossing { a, b }
            }
            Self::Touching { a, b } => {
                let (a, b) = pair(a, b);
                Self::Touching { a, b }
            }
            Self::PointNotFinite
            | Self::Empty { .. }
            | Self::HoleOutside { .. }
            | Self::HoleInHole { .. }
            | Self::Undecided { .. }
            | Self::Pinched { .. } => self,
        }
    }
}

impl PlanarError {
    /// The cause's kind (research 62 §10): the profile's fault, or a method's limit.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Undecided { .. } | Self::Pinched { .. } => ErrorKind::Unsupported,
            Self::NotFinite { .. }
            | Self::PointNotFinite
            | Self::OutOfRange { .. }
            | Self::Empty { .. }
            | Self::CircleWithOthers { .. }
            | Self::Open { .. }
            | Self::Degenerate { .. }
            | Self::Crossing { .. }
            | Self::Touching { .. }
            | Self::HoleOutside { .. }
            | Self::HoleInHole { .. } => ErrorKind::Refused,
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "NotFinite",
            Self::PointNotFinite => "PointNotFinite",
            Self::OutOfRange { .. } => "OutOfRange",
            Self::Empty { .. } => "Empty",
            Self::CircleWithOthers { .. } => "CircleWithOthers",
            Self::Open { .. } => "Open",
            Self::Degenerate { why, .. } => match why {
                Degenerate::Short => "Degenerate.Short",
                Degenerate::Radius => "Degenerate.Radius",
                Degenerate::EndOffCircle => "Degenerate.EndOffCircle",
                Degenerate::Turns => "Degenerate.Turns",
                Degenerate::PastTurn => "Degenerate.PastTurn",
                Degenerate::Weight => "Degenerate.Weight",
            },
            Self::Crossing { .. } => "Crossing",
            Self::Touching { .. } => "Touching",
            Self::HoleOutside { .. } => "HoleOutside",
            Self::HoleInHole { .. } => "HoleInHole",
            Self::Undecided { .. } => "Undecided",
            Self::Pinched { .. } => "Pinched",
        }
    }
}

impl fmt::Display for LoopId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Outer => f.write_str("the outer loop"),
            Self::Hole(i) => write!(f, "hole {i}"),
        }
    }
}

impl fmt::Display for SegmentRef {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "segment {} of {}", self.segment, self.in_loop)
    }
}

impl fmt::Display for PlanarError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { at } => write!(f, "{at} has a non-finite coordinate"),
            Self::PointNotFinite => f.write_str("the point has a non-finite coordinate"),
            Self::OutOfRange { at } => write!(f, "{at} has a coordinate out of range"),
            Self::Empty { in_loop } => write!(f, "{in_loop} has no segments"),
            Self::CircleWithOthers { at } => {
                write!(f, "{at} is a whole circle in a loop with other segments")
            }
            Self::Open {
                in_loop,
                joint,
                gap,
            } => write!(
                f,
                "{in_loop} does not close: segment {joint} ends {gap:e} from the next start"
            ),
            Self::Degenerate { at, why } => {
                let why = match why {
                    Degenerate::Short => "is too short at the resolution",
                    Degenerate::Radius => "has a radius not above the resolution",
                    Degenerate::EndOffCircle => "has its ends on different circles",
                    Degenerate::Turns => "is not proved to turn less than a half turn",
                    Degenerate::PastTurn => "is an arc past a whole turn",
                    Degenerate::Weight => "is a conic of weight not above 1e-9",
                };
                write!(f, "{at} {why}")
            }
            Self::Crossing { a, b } => write!(f, "{a} crosses {b}"),
            Self::Touching { a, b } => write!(f, "{a} touches {b} away from a shared end"),
            Self::HoleOutside { hole } => write!(f, "hole {hole} is not inside the outer loop"),
            Self::HoleInHole { outer, inner } => write!(f, "hole {inner} lies inside hole {outer}"),
            Self::Undecided { in_loop } => {
                write!(f, "the orientation or winding of {in_loop} is not decided")
            }
            Self::Pinched { at } => write!(
                f,
                "the loops meet at a pinch at ({}, {}), which this operation does not hold",
                at.x, at.y
            ),
        }
    }
}

impl core::error::Error for PlanarError {}
