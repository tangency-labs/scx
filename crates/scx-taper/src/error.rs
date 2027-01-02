// Written for solidcorex. Apache-2.0.
//! Why a tapered extrusion was not made (research 62 §10's kinds).

use core::fmt;

use scx_brep::TableFull;
use scx_curve::CurveError;
use scx_num::budget::Stopped;
use scx_num::error::ErrorKind;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;
use scx_planar::{PastError, SegmentRef};
use scx_surface::SurfaceError;

use scx_brep::PcurveWriteError;

/// Why no body was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TaperError {
    /// The input is wrong.
    Refused(TaperRefusal),
    /// The input is valid but this build does not make it.
    Unsupported(TaperUnsupported),
    /// The constructor's own fault.
    Defect(TaperDefect),
    /// A table ran out of ids.
    Full(TableFull),
    /// The caller stopped the constructor.
    Stopped(Stopped),
    /// At angle 0, the straight extrusion ([`scx_make::extrude`], the pin's route for an
    /// undrafted `extrude`) was not made, with its own cause.
    Straight(scx_make::MakeError),
}

/// What is wrong with the input.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TaperRefusal {
    /// The angle is not finite, or `|angle| >= 90°`: the one range rule.
    AngleOutOfRange {
        /// The angle, radians.
        angle: f64,
    },
    /// The region was built at a resolution other than the document's.
    Resolution {
        /// The region's.
        region: Resolution,
        /// The document's.
        document: Resolution,
    },
    /// A height is not finite, or the two are not more than the resolution apart.
    Span {
        /// The start's height.
        start: f64,
        /// The end's height.
        end: f64,
        /// The resolution.
        floor: Length,
    },
    /// The drafted wall of an ellipse arc or a cubic folds below the span's end: its offset
    /// passes a radius of curvature on its side ([`scx_surface::DraftWall`]'s fold check).
    Folds {
        /// The segment.
        segment: SegmentRef,
        /// About the height above the span's start where it folds: the radius over the slope. An
        /// estimate: a shorter span may fold too.
        at: Length,
        /// About the least radius of curvature on the side the wall leans to, near where the fold
        /// was found ([`scx_num::cert::Owed::FoldWall`]); another part of the segment, or another
        /// segment, may turn tighter.
        radius: Length,
    },
    /// The drafted wall of a cubic or a Bézier does not fold below the span's end, but ends so
    /// close to its fold that its top rim is not established to have the speed and the radius of
    /// curvature an edge of its size needs ([`scx_surface::ProceduralError::TightRow`]). The bound
    /// holds for every rigid placement in exact arithmetic, so the lowest heights refused have rims
    /// the check would pass.
    Rim {
        /// The segment.
        segment: SegmentRef,
        /// The rim's height above the span's start.
        at: Length,
    },
    /// A direction not square to the profile's plane ([`span_along`](crate::span_along)):
    /// the drafted extrusion runs along the plane's normal, and a direction only picks the
    /// side. Also a direction of no length or with a coordinate not finite.
    Oblique {
        /// The cosine of the angle between the direction and the plane's normal (`NaN` for a
        /// direction with no length or not finite).
        cos: f64,
    },
    /// The region with its joined straight runs merged ([`scx_make::straight_runs`]) is not
    /// a region: its checks' cause.
    Runs {
        /// Why.
        why: scx_planar::PlanarError,
    },
}

/// What this build does not make.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TaperUnsupported {
    /// A segment other than a line, an arc or a circle where the line-and-arc build met
    /// it. Since research 78 `TA3b` a region with an ellipse arc or a cubic takes the
    /// drafted-wall build instead, so [`extrude`](crate::extrude) does not return it.
    GeneralCurve {
        /// The segment.
        segment: SegmentRef,
    },
    /// The SSI's analytic section has no closed form for a corner's seam (a conic too
    /// long for its precision); or, in a region with an ellipse arc or a cubic, a corner
    /// under [`Corner::Extend`](scx_planar::Corner::Extend) other than two lines meeting,
    /// or one whose moved segments' crossing is not proved.
    Seam {
        /// The segment ending at the corner, and the one starting there.
        between: [SegmentRef; 2],
    },
    /// In a region with an ellipse arc or a cubic, two walls (or two parts of one) not
    /// proved apart below the span's end ([`scx_planar::walls_apart`]), or a drafted wall
    /// whose fold check stopped undecided: they may meet, and this build has no event
    /// search for them.
    Undecided {
        /// The two segments (equal for one).
        between: [SegmentRef; 2],
    },
    /// The walls of a corner [`Corner::Extend`](scx_planar::Corner::Extend) continues
    /// part below the span's end: there they no longer meet, and the rule has nothing to
    /// fill the gap with. Or corners out of one point stand at the end nearer to each other
    /// than the resolution, and no one corner stands for them all.
    CornerParts {
        /// The height above the span's start.
        at: Length,
        /// Where, in space.
        point: Point3,
        /// The segment ending at the corner, and the one starting there (of the region
        /// given, where the corner opened above an event).
        between: [SegmentRef; 2],
    },
    /// In a region with an ellipse arc or a cubic, a wall's length or an arc's radius
    /// reaches 0 below the span's end: that build has no event search and does not go on
    /// past it (a region of lines and arcs goes on in stages).
    WallsMeet {
        /// The height above the span's start.
        at: Length,
        /// Where, in space.
        point: Point3,
        /// The two segments whose walls meet (equal for an arc whose cone closes).
        between: [SegmentRef; 2],
    },
    /// Walls meet below the span's end and the section at that height makes no regions to
    /// go on from ([`PastError`]): a meet the arrangement cannot settle.
    Past {
        /// The event's height above the span's start.
        at: Length,
        /// Where the walls meet, in space.
        point: Point3,
        /// Why.
        why: PastError,
    },
}

/// The constructor's own fault.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TaperDefect {
    /// A part of the build failed as a constructor's would ([`scx_make::Defect`]).
    Build(scx_make::Defect),
    /// The section of two walls holds no piece through both ends of their seam.
    SeamMissing {
        /// The segment ending at the corner, and the one starting there.
        between: [SegmentRef; 2],
    },
    /// The offset's plan and its joints disagree in count.
    Plan,
}

impl TaperError {
    /// The error, which names segments as `region` holds them, naming the segments given.
    pub(crate) fn naming_given(self, region: &scx_planar::Region) -> Self {
        let name = |at: SegmentRef| region.given(at).unwrap_or(at);
        self.renamed(name, name)
    }

    /// The error with each segment it names given by `last`, but the later of two that meet at a
    /// corner, or on each side of a wall that closes, by `first`: where one is a run of several,
    /// the member at the corner. Two walls not proved apart meet at none, and are by `last` both.
    pub(crate) fn renamed(
        self,
        last: impl Fn(SegmentRef) -> SegmentRef,
        first: impl Fn(SegmentRef) -> SegmentRef,
    ) -> Self {
        let pair = |[a, b]: [SegmentRef; 2]| {
            if a == b {
                [last(a); 2]
            } else {
                [last(a), first(b)]
            }
        };
        match self {
            Self::Refused(e) => Self::Refused(match e {
                TaperRefusal::Folds {
                    segment,
                    at,
                    radius,
                } => TaperRefusal::Folds {
                    segment: last(segment),
                    at,
                    radius,
                },
                TaperRefusal::Rim { segment, at } => TaperRefusal::Rim {
                    segment: last(segment),
                    at,
                },
                TaperRefusal::Runs { why } => TaperRefusal::Runs {
                    why: why.renamed(last),
                },
                TaperRefusal::AngleOutOfRange { .. }
                | TaperRefusal::Resolution { .. }
                | TaperRefusal::Span { .. }
                | TaperRefusal::Oblique { .. } => e,
            }),
            Self::Unsupported(e) => Self::Unsupported(match e {
                TaperUnsupported::GeneralCurve { segment } => TaperUnsupported::GeneralCurve {
                    segment: last(segment),
                },
                TaperUnsupported::Seam { between } => TaperUnsupported::Seam {
                    between: pair(between),
                },
                TaperUnsupported::Undecided { between } => TaperUnsupported::Undecided {
                    between: between.map(last),
                },
                TaperUnsupported::CornerParts { at, point, between } => {
                    TaperUnsupported::CornerParts {
                        at,
                        point,
                        between: pair(between),
                    }
                }
                TaperUnsupported::WallsMeet { at, point, between } => TaperUnsupported::WallsMeet {
                    at,
                    point,
                    between: pair(between),
                },
                // walls that meet with no region to go on from: the cause names no segment
                TaperUnsupported::Past { .. } => e,
            }),
            Self::Defect(TaperDefect::SeamMissing { between }) => {
                Self::Defect(TaperDefect::SeamMissing {
                    between: pair(between),
                })
            }
            // the straight extrusion names the segments given itself
            Self::Straight(_) | Self::Defect(_) | Self::Full(_) | Self::Stopped(_) => self,
        }
    }

    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            // the cause's own: the work may have run out, whatever the outline
            Self::Unsupported(TaperUnsupported::Past { why, .. }) => why.kind(),
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Defect(_) => ErrorKind::Defect,
            Self::Full(_) => ErrorKind::Exhausted,
            Self::Stopped(e) => e.kind(),
            Self::Straight(e) => e.kind(),
        }
    }

    /// A stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(r) => match r {
                TaperRefusal::AngleOutOfRange { .. } => "AngleOutOfRange",
                TaperRefusal::Resolution { .. } => "Resolution",
                TaperRefusal::Span { .. } => "Span",
                TaperRefusal::Folds { .. } => "Folds",
                TaperRefusal::Rim { .. } => "Rim",
                TaperRefusal::Oblique { .. } => "Oblique",
                TaperRefusal::Runs { .. } => "Runs",
            },
            Self::Unsupported(u) => match u {
                TaperUnsupported::GeneralCurve { .. } => "GeneralCurve",
                TaperUnsupported::Seam { .. } => "Seam",
                TaperUnsupported::Undecided { .. } => "Undecided",
                TaperUnsupported::CornerParts { .. } => "CornerParts",
                TaperUnsupported::WallsMeet { .. } => "WallsMeet",
                TaperUnsupported::Past { .. } => "Past",
            },
            Self::Defect(d) => match d {
                TaperDefect::Build(_) => "Build",
                TaperDefect::SeamMissing { .. } => "SeamMissing",
                TaperDefect::Plan => "Plan",
            },
            Self::Full(_) => "Full",
            Self::Stopped(e) => e.name(),
            Self::Straight(e) => e.name(),
        }
    }
}

impl fmt::Display for TaperError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unsupported(TaperUnsupported::WallsMeet { at, .. }) => write!(
                f,
                "two walls meet at height {} mm, past which a region with an ellipse arc or a cubic is not built",
                at.mm()
            ),
            Self::Unsupported(TaperUnsupported::CornerParts { at, .. }) => {
                write!(f, "the walls at a corner part at height {} mm", at.mm())
            }
            Self::Unsupported(TaperUnsupported::Past { at, why, .. }) => {
                write!(
                    f,
                    "walls meet at height {} mm and the section there makes no regions: {why}",
                    at.mm()
                )
            }
            Self::Refused(TaperRefusal::Folds { at, radius, .. }) => write!(
                f,
                "the drafted wall of a segment folds at about height {} mm (radius {} mm)",
                at.mm(),
                radius.mm()
            ),
            Self::Refused(TaperRefusal::Rim { at, .. }) => write!(
                f,
                "the drafted wall of a segment is so close to its fold at height {} mm that its rim is not established to turn gently enough for an edge",
                at.mm()
            ),
            Self::Refused(TaperRefusal::Oblique { cos }) => write!(
                f,
                "the direction is not square to the profile's plane (cosine {cos} with its normal)"
            ),
            Self::Refused(TaperRefusal::AngleOutOfRange { angle }) => {
                write!(f, "taper angle {angle} rad is not within 90 degrees")
            }
            Self::Refused(TaperRefusal::Resolution { .. }) => {
                f.write_str("the region's resolution is not the document's")
            }
            Self::Refused(TaperRefusal::Span { start, end, floor }) => write!(
                f,
                "the heights {start} mm and {end} mm are not finite and more than the resolution {} mm apart",
                floor.mm()
            ),
            Self::Refused(TaperRefusal::Runs { why }) => {
                write!(f, "the profile with its joined straight runs merged: {why}")
            }
            Self::Unsupported(TaperUnsupported::GeneralCurve { .. }) => {
                f.write_str("a wall segment of a general curve is not drafted here")
            }
            Self::Unsupported(TaperUnsupported::Seam { .. }) => {
                f.write_str("the seam of two walls has no closed form")
            }
            Self::Unsupported(TaperUnsupported::Undecided { .. }) => {
                f.write_str("where two walls meet could not be decided")
            }
            Self::Defect(TaperDefect::Build(d)) => write!(f, "a part of the build failed: {d}"),
            Self::Defect(TaperDefect::SeamMissing { .. }) => f.write_str(
                "the section of two walls holds no piece through both ends of their seam",
            ),
            Self::Defect(TaperDefect::Plan) => {
                f.write_str("the offset's plan and its joints disagree in count")
            }
            Self::Full(e) => write!(f, "{e}"),
            Self::Stopped(_) => write!(f, "the construction was stopped"),
            Self::Straight(e) => write!(f, "the straight extrusion: {e}"),
        }
    }
}

impl core::error::Error for TaperError {}

impl From<scx_make::Defect> for TaperError {
    fn from(d: scx_make::Defect) -> Self {
        Self::Defect(TaperDefect::Build(d))
    }
}

impl From<Stopped> for TaperError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

impl From<TableFull> for TaperError {
    fn from(e: TableFull) -> Self {
        Self::Full(e)
    }
}

impl From<PcurveWriteError> for TaperError {
    fn from(e: PcurveWriteError) -> Self {
        scx_make::Defect::Pcurve(e).into()
    }
}

impl From<CurveError> for TaperError {
    fn from(e: CurveError) -> Self {
        scx_make::Defect::Curve(e).into()
    }
}

impl From<SurfaceError> for TaperError {
    fn from(e: SurfaceError) -> Self {
        scx_make::Defect::Surface(e).into()
    }
}

impl scx_brep::Located for TaperError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Unsupported(c0) => c0.loci(),
            Self::Refused(..)
            | Self::Defect(..)
            | Self::Full(..)
            | Self::Stopped(..)
            | Self::Straight(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for TaperUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::CornerParts { point, .. }
            | Self::WallsMeet { point, .. }
            | Self::Past { point, .. } => point.loci(),
            Self::GeneralCurve { .. } | Self::Seam { .. } | Self::Undecided { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    use scx_num::budget::Exhausted;
    use scx_planar::RegionBooleanError;

    use super::*;

    /// Where walls meet and no section goes on, the error has the kind of its cause: pieces that do
    /// not close are a defect, and not an outline that is not supported.
    #[test]
    fn walls_that_meet_with_no_section_above_have_the_kind_of_the_cause() {
        for (cause, kind) in [
            (RegionBooleanError::Undecided, ErrorKind::Unsupported),
            (
                RegionBooleanError::Exhausted(Exhausted { limit: 3 }),
                ErrorKind::Exhausted,
            ),
            (RegionBooleanError::Stopped, ErrorKind::Cancelled),
            (RegionBooleanError::Defect, ErrorKind::Defect),
        ] {
            let e = TaperError::Unsupported(TaperUnsupported::Past {
                at: Length::from_mm(1.0),
                point: Point3::ORIGIN,
                why: PastError::Arrangement(cause),
            });
            assert_eq!(e.kind(), kind, "{cause:?}");
        }
    }
}
