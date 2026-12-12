// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md §3.7, TE1, TE2, TE3).
//! [`TeethError`]: why teeth could not be made. Every refusal names a geometric cause
//! ([`TeethRefusal`]); counts that cap work go on the budget, not here (79 R8).

use core::fmt;

use scx_num::budget::{Exhausted, Stopped};
use scx_num::error::ErrorKind;
use scx_planar::{PlanarError, SegmentKind};

/// Why teeth could not be made.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum TeethError {
    /// The numbers describe teeth that cannot exist.
    Refused(TeethRefusal),
    /// What a proof had to decide lies within rounding of its edge: the doubles cannot
    /// settle it either way.
    NotProved(Proof),
    /// A segment of a kind the teeth's pieces do not read (they read lines, arcs and
    /// circles).
    Segment(SegmentKind),
    /// The work budget ran out.
    Exhausted(Exhausted),
    /// The caller stopped the work.
    Stopped(Stopped),
}

/// A proof [`TeethError::NotProved`] names.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Proof {
    /// Where an undercutting root fillet crosses the flank: the crossing lies within
    /// rounding of where the flank or the fillet ends, or two crossings cannot be told apart.
    Join,
    /// That each root fillet stays strictly between the middle of its tooth and the middle
    /// of the next space.
    FilletSeparation,
}

impl TeethError {
    /// The kind of failure, for callers that branch on the five kinds only.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::NotProved(_) | Self::Segment(_) => ErrorKind::Unsupported,
            Self::Exhausted(_) => ErrorKind::Exhausted,
            Self::Stopped(_) => ErrorKind::Cancelled,
        }
    }

    /// The refusal, when it is one.
    #[must_use]
    pub const fn refusal(&self) -> Option<TeethRefusal> {
        match self {
            Self::Refused(r) => Some(*r),
            _ => None,
        }
    }
}

impl From<Exhausted> for TeethError {
    fn from(e: Exhausted) -> Self {
        Self::Exhausted(e)
    }
}

impl From<Stopped> for TeethError {
    fn from(e: Stopped) -> Self {
        Self::Stopped(e)
    }
}

impl From<TeethRefusal> for TeethError {
    fn from(r: TeethRefusal) -> Self {
        Self::Refused(r)
    }
}

/// A number that a refusal by range names.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Quantity {
    /// The module, pitch diameter over count of teeth.
    Module,
    /// The count of teeth.
    Teeth,
    /// The pressure angle, in radians.
    PressureAngle,
    /// The addendum, in modules.
    Addendum,
    /// The dedendum, in modules.
    Dedendum,
    /// The profile shift, in modules.
    Shift,
    /// The radius of the rack's tip rounds, in modules.
    TipRound,
    /// What is taken from the tooth's thickness on the pitch circle.
    Thinning,
    /// The width of a hub's space on the pitch circle.
    SpaceWidth,
    /// The radius of a hub's tooth tips.
    MinorRadius,
    /// The radius of a hub's roots.
    MajorRadius,
    /// The radius of a hub's root rounds.
    FilletRadius,
    /// A radius asked about.
    Radius,
    /// The play between a hub's flanks and its shaft's, both sides together, as an arc on
    /// the pitch circle.
    SideClearance,
    /// How far a hub's teeth reach inward from the pitch circle, in modules.
    HubAddendum,
    /// The gap between a shaft's tips and its hub's roots.
    TipClearance,
    /// The least gap kept between a hub's tips and the start of its shaft's flanks.
    FormClearance,
    /// The aim of a certified distance: how wide the interval that holds it may be.
    Aim,
    /// A turn, in radians.
    Turn,
    /// A count of steps.
    Steps,
    /// An angle, in radians or degrees as the function says.
    Angle,
    /// A tooth's number.
    Tooth,
    /// A major diameter (the tips of a shaft's teeth, the bottoms of a hub's spaces).
    MajorDiameter,
    /// A minor diameter (the bottoms of a shaft's spaces, the tips of a hub's teeth).
    MinorDiameter,
    /// The width of a straight-sided tooth between its flanks.
    ToothWidth,
    /// The angle between the two flanks of a serration's tooth, in degrees.
    FlankAngle,
    /// How far down a flank a tip's chamfer starts.
    ChamferSize,
    /// The gap between a straight-sided shaft's major circle and its hub's spaces.
    MajorClearance,
    /// The gap between a straight-sided shaft's minor circle and its hub's teeth.
    MinorClearance,
    /// The distance between the axes of a pair of gears: above 0 (open).
    CentreDistance,
    /// The length of a round face along its axis: above 0.
    FaceLength,
    /// A coordinate of a point or a position along an axis.
    Coordinate,
}

/// Which member of a pair of gears a refusal concerns.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Member {
    /// The pinion: the external gear the pair is worked out from.
    Pinion,
    /// The wheel it meshes with, external or internal.
    Wheel,
}

/// Why the numbers describe teeth that cannot exist.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum TeethRefusal {
    /// A number outside the range where the teeth it describes exist: `value` is not in
    /// `low..=high` as each quantity's documentation states which ends are open.
    OutOfRange {
        /// Which number.
        what: Quantity,
        /// Its value.
        value: f64,
        /// The lowest value the quantity may approach.
        low: f64,
        /// The highest.
        high: f64,
    },
    /// A size the numbers fix (a radius, a thickness, a turn) is beyond the doubles' range.
    Overflow,
    /// The tooth's thickness on the pitch circle is not between zero and the pitch.
    ToothThickness,
    /// The rack's tip round reaches above its tip: the round is larger than the depth.
    RootAboveTipRound,
    /// The root circle reaches the axis or past it.
    RootInsideAxis,
    /// The two tip rounds of a rack tooth overlap.
    TipRoundsOverlap,
    /// The tip circle is not above the point where the flank begins: no flank is left.
    NoFlankLeft,
    /// The two flanks of a tooth meet below the tip circle (for a straight-sided tooth, or a
    /// chamfer or round takes the whole of its tip).
    PointedBelowTip,
    /// An undercutting root fillet never crosses the flank: every box of the two curves'
    /// parameters was shown to hold no crossing.
    NoJoin,
    /// The two root fillets of one tooth meet: the rack cuts through the tooth at its root.
    CutThrough,
    /// The root fillets of neighbouring teeth cross in the space between them.
    FilletsCross,
    /// A hub's spaces are as wide as the pitch or wider.
    SpacesAsWideAsPitch,
    /// A hub's tooth tips lie inside the base circle, where there is no involute.
    TipsBelowBase,
    /// A hub's root rounds would reach its tooth tips: no flank is left.
    RootsInsideRound,
    /// A hub's spaces meet at the tips of its teeth: the teeth are pointed.
    SpacesMeetAtTips,
    /// The two root rounds of a hub's space overlap.
    RootRoundsOverlap,
    /// A hub's teeth reach nearer the shaft's root fillets than the form clearance: their
    /// tips are not on the shaft's flanks.
    HubReachesFillet,
    /// A hub's root rounds reach its shaft's tip corners with the hub turned on the shaft as
    /// far as the side clearance lets it.
    HubRoundsReachTips,
    /// A straight-sided tooth's minor diameter is not below its major diameter.
    MinorNotBelowMajor,
    /// A straight flank never meets the major or the minor circle.
    FlankMissesCircles,
    /// The chamfer at a tip reaches past the major circle.
    ChamferTooLarge,
    /// The round at a tip's (or a hub space's root's) corner does not fit between the flank
    /// and the major circle.
    OuterRoundTooLarge,
    /// The flanks of neighbouring straight-sided teeth meet at or before the minor circle.
    TeethMeetAtRoot,
    /// A hub's teeth, kept the minor clearance off the shaft's minor circle, reach past the
    /// shaft's major circle.
    MinorClearanceTooLarge,
    /// A hub's root rounds come closer to its shaft's tip corners than the smallest clearance.
    HubRootRoundsTooClose,
    /// A hub's tip rounds come closer to its shaft's root corners than the smallest clearance.
    HubTipsTooClose,
    /// The hub touches its shaft at no turn within a pitch.
    TurnsFreely,
    /// The two parts overlap where they were to be clear.
    PartsOverlap,
    /// No joint of a part's pieces lies on the circle a master spline's arc is to lie on.
    NoCornerOnCircle,
    /// A master spline needs a shaft (material inside) and its hub (outside), of one count of
    /// teeth on one axis, turning as one.
    NotAShaftAndHub,
    /// The two gears of a pair have different base pitches: not one module and pressure angle.
    BasePitchesDiffer,
    /// An internal gear has no more teeth than the pinion inside it.
    InternalNotLarger,
    /// At this centre distance the teeth of the pair overlap: the backlash would be negative
    /// (or, for an external pair, the base circles overlap).
    TeethJam,
    /// No working pressure angle lets the pair's flanks touch on both sides at once.
    NoTightCentre,
    /// The path of contact is empty: the tip circles do not cross the line of action between
    /// the base circles' tangent points (or there is no line of action).
    NoContact,
    /// A tip meets the other member's flank past where the line of action touches that
    /// member's base circle, below its involute.
    InvoluteInterference {
        /// Whose flank.
        of: Member,
    },
    /// A tip meets the other member's flank beyond where its involute ends in the root
    /// fillet (for an internal wheel, the root round).
    TipReachesFillet {
        /// Whose flank.
        of: Member,
    },
    /// The other member's tip circle reaches this member's root circle.
    TipReachesRoot {
        /// Whose root.
        of: Member,
    },
    /// An internal pair's tips meet as the pinion's tooth leaves the wheel's space.
    TrochoidInterference,
    /// An axis has no direction: it is the zero vector, or a coordinate is not finite.
    NoAxis,
    /// An outline given as segments has a coordinate that is not finite.
    OutlineNotFinite,
    /// An outline given as segments encloses no area: its signed area is not proved above
    /// or below zero (a loop of two points, a loop that doubles back on itself).
    OutlineNoArea,
    /// An outline given as segments runs clockwise: a part's outline is counter-clockwise.
    OutlineClockwise,
    /// An outline given as segments does not close: the last segment ends further than the
    /// resolution ([`scx_num::units::Resolution::DEFAULT`]) from where the first starts, or a
    /// joint between consecutive segments misses.
    OutlineOpen,
    /// An outline given as segments is not simple: two of its segments cross, or come within
    /// the resolution of each other away from a shared joint.
    OutlineNotSimple,
    /// An outline given as segments has a segment [`scx_planar::Region::new`] would refuse
    /// for itself (a coordinate out of range, a segment shorter than the resolution, a whole
    /// circle in a loop with others): the planar cause is named.
    OutlineInvalid(PlanarError),
    /// A part is turned or placed by an angle that is not finite.
    AngleNotFinite,
    /// A part is placed with its axis at a point with a coordinate that is not finite.
    AxisNotFinite,
}

impl fmt::Display for Quantity {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Module => "module",
            Self::Teeth => "count of teeth",
            Self::PressureAngle => "pressure angle",
            Self::Addendum => "addendum",
            Self::Dedendum => "dedendum",
            Self::Shift => "profile shift",
            Self::TipRound => "tip round",
            Self::Thinning => "thinning",
            Self::SpaceWidth => "space width",
            Self::MinorRadius => "minor radius",
            Self::MajorRadius => "major radius",
            Self::FilletRadius => "fillet radius",
            Self::Radius => "radius",
            Self::SideClearance => "side clearance",
            Self::HubAddendum => "hub addendum",
            Self::TipClearance => "tip clearance",
            Self::FormClearance => "form clearance",
            Self::Aim => "aim",
            Self::Turn => "turn",
            Self::Steps => "count of steps",
            Self::Angle => "angle",
            Self::Tooth => "tooth",
            Self::MajorDiameter => "major diameter",
            Self::MinorDiameter => "minor diameter",
            Self::ToothWidth => "tooth width",
            Self::FlankAngle => "flank angle",
            Self::ChamferSize => "chamfer size",
            Self::MajorClearance => "major clearance",
            Self::MinorClearance => "minor clearance",
            Self::CentreDistance => "centre distance",
            Self::FaceLength => "face length",
            Self::Coordinate => "coordinate",
        })
    }
}

impl fmt::Display for Member {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Pinion => "pinion",
            Self::Wheel => "wheel",
        })
    }
}

impl fmt::Display for TeethRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutOfRange {
                what,
                value,
                low,
                high,
            } => write!(f, "{what} {value} is outside {low} to {high}"),
            Self::Overflow => f.write_str("a size is beyond the range of doubles"),
            Self::ToothThickness => {
                f.write_str("the tooth's thickness is not between zero and the pitch")
            }
            Self::RootAboveTipRound => f.write_str("the tip round is deeper than the rack"),
            Self::RootInsideAxis => f.write_str("the root circle reaches the axis"),
            Self::TipRoundsOverlap => f.write_str("the rack's tip rounds overlap"),
            Self::NoFlankLeft => f.write_str("no flank is left below the tip circle"),
            Self::PointedBelowTip => f.write_str("the tooth is pointed below the tip circle"),
            Self::NoJoin => f.write_str("the undercutting root fillet never crosses the flank"),
            Self::CutThrough => f.write_str("the rack cuts through the tooth at its root"),
            Self::FilletsCross => f.write_str("the root fillets of neighbouring teeth cross"),
            Self::SpacesAsWideAsPitch => f.write_str("the hub's spaces are as wide as the pitch"),
            Self::TipsBelowBase => f.write_str("the hub's tips are inside the base circle"),
            Self::RootsInsideRound => f.write_str("the hub's root rounds reach its tips"),
            Self::SpacesMeetAtTips => f.write_str("the hub's teeth are pointed"),
            Self::RootRoundsOverlap => f.write_str("the hub's root rounds overlap"),
            Self::HubReachesFillet => {
                f.write_str("the hub's teeth would reach into the shaft's root fillet")
            }
            Self::HubRoundsReachTips => {
                f.write_str("the hub's root rounds would reach the shaft's tip corners")
            }
            Self::MinorNotBelowMajor => f.write_str("the minor diameter is not below the major"),
            Self::FlankMissesCircles => {
                f.write_str("the flank never meets the major or minor circle")
            }
            Self::ChamferTooLarge => f.write_str("the chamfer reaches past the major circle"),
            Self::OuterRoundTooLarge => f.write_str("the round at the major circle does not fit"),
            Self::TeethMeetAtRoot => f.write_str("neighbouring teeth meet at the root"),
            Self::MinorClearanceTooLarge => {
                f.write_str("the hub's teeth reach past the shaft's major circle")
            }
            Self::HubRootRoundsTooClose => {
                f.write_str("the hub's root rounds come closer to the shaft than the clearance")
            }
            Self::HubTipsTooClose => {
                f.write_str("the hub's tips come closer to the shaft than the clearance")
            }
            Self::PartsOverlap => f.write_str("the parts overlap"),
            Self::TurnsFreely => f.write_str("the hub turns on its shaft without touching"),
            Self::NoCornerOnCircle => f.write_str("no joint of the pieces lies on that circle"),
            Self::NotAShaftAndHub => f.write_str("not a shaft and its hub turning as one"),
            Self::BasePitchesDiffer => f.write_str("the gears' base pitches differ"),
            Self::InternalNotLarger => {
                f.write_str("the internal gear has no more teeth than its pinion")
            }
            Self::TeethJam => f.write_str("the teeth overlap at this centre distance"),
            Self::NoTightCentre => f.write_str("no centre distance lets both flanks touch"),
            Self::NoContact => f.write_str("the path of contact is empty"),
            Self::InvoluteInterference { of } => {
                write!(f, "a tip meets the {of}'s flank below its base circle")
            }
            Self::TipReachesFillet { of } => {
                write!(f, "a tip meets the {of}'s flank beyond its involute")
            }
            Self::TipReachesRoot { of } => write!(f, "a tip circle reaches the {of}'s root"),
            Self::TrochoidInterference => {
                f.write_str("the tips meet as the pinion's tooth leaves the internal gear")
            }
            Self::NoAxis => f.write_str("the axis has no direction"),
            Self::OutlineNotFinite => {
                f.write_str("the outline has a coordinate that is not finite")
            }
            Self::OutlineNoArea => f.write_str("the outline encloses no area"),
            Self::OutlineClockwise => f.write_str("the outline runs clockwise"),
            Self::OutlineOpen => f.write_str("the outline does not close"),
            Self::OutlineNotSimple => f.write_str("the outline crosses or touches itself"),
            Self::OutlineInvalid(e) => write!(f, "the outline has an invalid segment: {e}"),
            Self::AngleNotFinite => f.write_str("the angle is not finite"),
            Self::AxisNotFinite => {
                f.write_str("the axis point has a coordinate that is not finite")
            }
        }
    }
}

impl fmt::Display for TeethError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => r.fmt(f),
            Self::NotProved(Proof::Join) => {
                f.write_str("where the root fillet crosses the flank cannot be proved in doubles")
            }
            Self::NotProved(Proof::FilletSeparation) => {
                f.write_str("that the root fillets stay apart cannot be proved in doubles")
            }
            Self::Segment(kind) => write!(f, "a {kind} segment is not read as a piece yet"),
            Self::Exhausted(e) => e.fmt(f),
            Self::Stopped(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for TeethError {}

/// `value` if finite and `low < value` (`low` open) and `value <= high`.
pub(crate) fn above(what: Quantity, value: f64, low: f64, high: f64) -> Result<f64, TeethError> {
    if value.is_finite() && value > low && value <= high {
        Ok(value)
    } else {
        Err(out_of_range(what, value, low, high))
    }
}

/// `value` if finite and `low <= value <= high`.
pub(crate) fn within(what: Quantity, value: f64, low: f64, high: f64) -> Result<f64, TeethError> {
    if value.is_finite() && value >= low && value <= high {
        Ok(value)
    } else {
        Err(out_of_range(what, value, low, high))
    }
}

pub(crate) const fn out_of_range(what: Quantity, value: f64, low: f64, high: f64) -> TeethError {
    TeethError::Refused(TeethRefusal::OutOfRange {
        what,
        value,
        low,
        high,
    })
}

pub(crate) const fn refused(why: TeethRefusal) -> TeethError {
    TeethError::Refused(why)
}
