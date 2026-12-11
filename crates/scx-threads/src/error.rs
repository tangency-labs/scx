// Written for solidcorex. Apache-2.0.
//! [`ThreadError`]: why a thread function gave no answer, as data.
//!
//! Every function of the crate is total: a refusal names what was wrong with typed fields
//! ([`Quantity`], [`Sought`], [`Broken`]), never free text. The words of
//! [`fmt::Display`] are the pin's (`ThreadFailure`), so a message reads the same.

use core::fmt;

use scx_num::error::ErrorKind;

/// `Result` with [`ThreadError`].
pub type Result<T, E = ThreadError> = core::result::Result<T, E>;

/// A number a thread function takes or works out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Quantity {
    /// A diameter (the nominal size, or a diameter a rule is asked about).
    Diameter,
    /// A pitch.
    Pitch,
    /// A limit of size.
    LimitOfSize,
    /// A limit of size in millimetres, from inches.
    LimitInMillimetres,
    /// A crest diameter tolerance (the major of an external thread, the minor of an internal).
    CrestTolerance,
    /// A pitch diameter tolerance.
    PitchTolerance,
    /// A number of threads per inch.
    ThreadsPerInch,
    /// A length of engagement.
    LengthOfEngagement,
    /// The allowance of an external thread.
    Allowance,
    /// A basic pitch diameter.
    BasicPitchDiameter,
    /// A basic minor diameter.
    BasicMinorDiameter,
    /// A major diameter.
    MajorDiameter,
    /// A major diameter tolerance.
    MajorTolerance,
    /// A minor diameter.
    MinorDiameter,
    /// A minor diameter tolerance.
    MinorTolerance,
    /// A class's pitch diameter tolerance (a factor times the class 2A tolerance).
    ClassTolerance,
    /// A pitch diameter.
    PitchDiameter,
    /// A root radius.
    RootRadius,
    /// A cell of a standard's table kept as printed.
    PrintedCell,
    /// A constant of a standard's table of constants.
    TableConstant,
    /// A number of the R40 series.
    R40Number,
    /// A fundamental deviation.
    Deviation,
    /// A dimension of a BA thread.
    BaDimension,
    /// A dimension of a pipe thread.
    PipeDimension,
    /// A nominal pipe size.
    PipeSize,
    /// The outside diameter of a pipe.
    OutsideDiameter,
    /// The hand-tight engagement of a taper pipe thread.
    HandTightEngagement,
    /// A nominal size of hose.
    HoseSize,
    /// The largest major diameter of a hose coupling nipple.
    NippleMajorDiameter,
    /// A dimension of a hose coupling thread.
    HoseDimension,
    /// Catalogue dimension.
    CatalogueDimension,
    /// A dimension of a Pg thread.
    PgDimension,
    /// The depth or radius of a Pg thread.
    PgDepth,
    /// An included angle.
    IncludedAngle,
    /// A crest clearance.
    CrestClearance,
    /// A drill's diameter.
    Drill,
    /// The diameter of a drilled hole.
    Hole,
    /// A figure of a tap drill table: a percentage of thread or a diameter in millimetres.
    TapDrillFigure,
    /// A pitch or a number of threads per inch, as the tap drill tables take either.
    PitchOrThreadsPerInch,
}

impl Quantity {
    /// The quantity's words, as the messages write them.
    #[must_use]
    pub const fn words(self) -> &'static str {
        match self {
            Self::Diameter => "diameter",
            Self::PgDimension => "a Pg thread dimension",
            Self::PgDepth => "a Pg thread depth or radius",
            Self::IncludedAngle => "included angle",
            Self::CrestClearance => "crest clearance",
            Self::Pitch => "pitch",
            Self::LimitOfSize => "a limit of size",
            Self::LimitInMillimetres => "a limit in millimetres",
            Self::CrestTolerance => "crest diameter tolerance",
            Self::PitchTolerance => "pitch diameter tolerance",
            Self::ThreadsPerInch => "threads per inch",
            Self::LengthOfEngagement => "length of engagement",
            Self::Allowance => "allowance",
            Self::BasicPitchDiameter => "basic pitch diameter",
            Self::BasicMinorDiameter => "basic minor diameter",
            Self::MajorDiameter => "major diameter",
            Self::MajorTolerance => "major diameter tolerance",
            Self::MinorDiameter => "minor diameter",
            Self::MinorTolerance => "minor diameter tolerance",
            Self::ClassTolerance => "class tolerance",
            Self::PitchDiameter => "pitch diameter",
            Self::RootRadius => "root radius",
            Self::PrintedCell => "a printed cell",
            Self::TableConstant => "constant of the standard's table",
            Self::R40Number => "R40 number",
            Self::Deviation => "deviation",
            Self::BaDimension => "a BA thread dimension",
            Self::PipeDimension => "a pipe thread dimension",
            Self::PipeSize => "nominal pipe size",
            Self::OutsideDiameter => "pipe outside diameter",
            Self::HandTightEngagement => "hand-tight engagement",
            Self::HoseSize => "hose size",
            Self::NippleMajorDiameter => "nipple major diameter",
            Self::HoseDimension => "a hose coupling thread dimension",
            Self::CatalogueDimension => "a catalogue dimension",
            Self::Drill => "drill diameter",
            Self::Hole => "hole diameter",
            Self::TapDrillFigure => "a figure of a tap drill table",
            Self::PitchOrThreadsPerInch => "pitch or threads per inch",
        }
    }
}

/// What a look-up was for, when there is none.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Sought {
    /// A metric thread of a profile with that diameter and pitch.
    MetricThread,
    /// A metric thread of a designation.
    MetricDesignation,
    /// A thread of a series with that diameter and pitch.
    ThreadInSeries,
    /// A grade of ISO 965-1 for a tolerance.
    Iso965Grade,
    /// A grade of a tolerance at a pitch finer than the grade's smallest.
    GradeAtFinePitch,
    /// A fundamental deviation of a position at a pitch finer than its smallest.
    DeviationAtFinePitch,
    /// A tolerance of a class at a pitch of the tables whose cell is empty.
    ClassToleranceAtPitch,
    /// A diameter range of ISO 965-1's tables 4 and 5.
    Iso965DiameterRange,
    /// A unified thread of a designation.
    UnifiedDesignation,
    /// A unified thread with that diameter and threads per inch, in any series.
    UnifiedThread,
    /// A UNJ thread of a designation.
    UnjDesignation,
    /// A UNJ thread in a series with that diameter and threads per inch.
    UnjThreadInSeries,
    /// A UNJ thread with that diameter and threads per inch, in any series.
    UnjThread,
    /// An STI thread of a designation.
    StiDesignation,
    /// An inch STI thread.
    InchSti,
    /// A metric STI thread.
    MetricSti,
    /// The limits of a metric STI thread, which no free source gives.
    MetricStiLimits,
    /// A buttress thread of a designation.
    ButtressDesignation,
    /// An inch buttress thread of the preferred list with that diameter and pitch.
    ButtressInchThread,
    /// A metric buttress thread of the series with that diameter and pitch.
    ButtressMetricThread,
    /// The limits of a metric buttress thread (no free source gives them).
    MetricButtressLimits,
    /// An Acme thread with that diameter and threads per inch.
    AcmeThread,
    /// An Acme thread of a designation.
    AcmeDesignation,
    /// A class of a thread.
    ClassOfThread,
    /// A knuckle thread of DIN 405 with that diameter and pitch.
    KnuckleThread,
    /// A knuckle thread of a designation.
    KnuckleDesignation,
    /// A trapezoidal thread of a designation.
    TrapezoidalDesignation,
    /// A trapezoidal thread of ISO 2902's general plan with that diameter and pitch.
    TrapezoidalPlanThread,
    /// A pitch of ISO 2902's list.
    Iso2902Pitch,
    /// A tolerance grade of ISO 2903 (7, 8 or 9).
    Iso2903Grade,
    /// A diameter range of ISO 2903's tables.
    Iso2903DiameterRange,
    /// A pitch diameter tolerance that a free page gives for a range, pitch and grade.
    PitchToleranceOnAFreePage,
    /// The minor diameter tolerance of a bolt in position H (a bolt has none).
    MinorToleranceInPositionH,
    /// The minor diameter tolerance of a bolt that a free page gives for a range and position.
    MinorToleranceOnAFreePage,
    /// A Whitworth or BA thread of a designation.
    WhitworthDesignation,
    /// The limits the handbook's tables print for a Whitworth size (they print none for this one).
    WhitworthTableLimits,
    /// The tolerance class of a BA thread (no free source gives them).
    BaTolerances,
    /// The truncated form of a BA thread.
    BaTruncatedForm,
    /// A BSW or BSF thread with that diameter and threads per inch.
    WhitworthThread,
    /// A BA thread with that diameter and pitch.
    BaThread,
    /// A BA number (0 to 25).
    BaNumber,
    /// A pipe thread of a designation.
    PipeDesignation,
    /// A class of a pipe thread.
    PipeClass,
    /// A pipe thread of a series with that size and threads per inch.
    PipeThreadBySizeAndTpi,
    /// A size of G and of the ISO pipe threads.
    IsoPipeSize,
    /// A size of ISO 7-1.
    Iso7Size,
    /// A taper ISO pipe thread (R or Rc).
    TaperIsoPipeThread,
    /// A class of G (internal, A or B).
    GClass,
    /// An NPT size.
    NptSize,
    /// A size of an American pipe thread series.
    AmericanPipeSize,
    /// A number of threads per inch of the taper pipe threads.
    TaperPipeThreadsPerInch,
    /// An NPT or NPTF thread.
    NptOrNptfThread,
    /// The NPSC, NPSF or NPSI rule for an NPT size and class.
    StraightPipeRule,
    /// A straight pipe thread and class.
    StraightPipeThreadAndClass,
    /// An NPSM size.
    NpsmSize,
    /// A straight pipe thread.
    StraightPipeThread,
    /// A hose coupling thread of a designation.
    HoseDesignation,
    /// A hose coupling thread of that hose size and threads per inch.
    HoseThreadBySizeAndTpi,
    /// A hose coupling thread with that number of threads per inch (a whole or half number).
    HoseThreadsPerInch,
    /// The limits of a hose coupling thread beyond the handbook's tables (NPSH over 2 in).
    HoseLimits,
    /// The tolerances of a hose coupling thread beyond the handbook's tables (NPSH over 2 in).
    HoseTolerances,
    /// A pitch diameter tolerance of table X.6 for a number of threads per inch.
    HoseTolerancePitch,
    /// Catalogue thread by numbers.
    CatalogueThreadByNumbers,
    /// Class of catalogue thread.
    ClassOfCatalogueThread,
    /// Thread in catalogue.
    ThreadInCatalogue,
    /// Thread of that family.
    ThreadOfThatFamily,
    /// Size by those numbers.
    SizeByThoseNumbers,
    /// Size to six decimals.
    SizeToSixDecimals,
    /// Inch size and tpi.
    InchSizeAndTpi,
    /// Catalogue designation.
    CatalogueDesignation,
    /// Metric coarse pitch.
    MetricCoarsePitch,
    /// Standard pitch of diameter.
    StandardPitchOfDiameter,
    /// Iso 2 9 0 2 trapezoidal pitch.
    Iso2902TrapezoidalPitch,
    /// Millimetre threads per inch.
    MillimetreThreadsPerInch,
    /// Rule for off list size.
    RuleForOffListSize,
    /// A camera filter thread (ISO 1948, JIS B 7111) with that diameter and pitch.
    CameraFilterThread,
    /// A camera filter thread of a designation.
    CameraFilterDesignation,
    /// A Pg thread.
    PgThread,
    /// A Pg thread of a designation.
    PgDesignation,
    /// A square thread of the table.
    SquareThread,
    /// A square thread of a designation.
    SquareDesignation,
    /// A custom thread of a designation.
    CustomDesignation,
    /// A custom thread profile by its symbol.
    CustomProfile,
    /// The thread a designation names in a tap drill table.
    TapDrillDesignation,
    /// The thread of a tap drill table at given numbers.
    TapDrillThread,
    /// The tap drills of a thread in a class.
    TapDrillsInClass,
    /// The ISO 2306 drill of a thread.
    Iso2306Drill,
}

impl Sought {
    /// The look-up's words, as the messages write them.
    #[must_use]
    pub const fn words(self) -> &'static str {
        match self {
            Self::MetricThread => "metric thread",
            Self::CameraFilterThread => "camera filter thread of that size",
            Self::CameraFilterDesignation => "camera filter thread of that designation",
            Self::PgThread => "Pg thread",
            Self::PgDesignation => "Pg thread of that designation",
            Self::SquareThread => "square thread of the table",
            Self::SquareDesignation => "square thread of that designation",
            Self::CustomDesignation => {
                "custom thread of that designation (Custom <d>x<P>x<angle> or Custom <symbol><d>x<P>)"
            }
            Self::CustomProfile => {
                "custom thread profile symbol (Tr, Acme, S, Butt or Square; a V is written by its angle)"
            }
            Self::MetricDesignation => "metric thread of that designation",
            Self::ThreadInSeries => "thread in this series",
            Self::Iso965Grade => "grade of that tolerance in ISO 965-1",
            Self::GradeAtFinePitch => "grade of that tolerance at so fine a pitch",
            Self::DeviationAtFinePitch => {
                "fundamental deviation of that position at so fine a pitch"
            }
            Self::ClassToleranceAtPitch => "ISO 965-1 tolerance of that class at this pitch",
            Self::Iso965DiameterRange => "diameter range of ISO 965-1",
            Self::UnifiedDesignation => "unified thread of that designation",
            Self::UnifiedThread => "unified thread",
            Self::UnjDesignation => "UNJ thread of that designation",
            Self::UnjThreadInSeries => "UNJ thread in this series",
            Self::UnjThread => "UNJ thread",
            Self::StiDesignation => "STI thread of that designation",
            Self::InchSti => "inch STI thread",
            Self::MetricSti => "metric STI thread",
            Self::MetricStiLimits => "limits of a metric STI thread (no free source gives them)",
            Self::ButtressDesignation => "buttress thread of that designation",
            Self::ButtressInchThread => "inch buttress thread of the preferred list",
            Self::ButtressMetricThread => "metric buttress thread of the series",
            Self::MetricButtressLimits => {
                "limits of a metric buttress thread (no free source gives them)"
            }
            Self::AcmeThread => "Acme thread of that diameter and pitch",
            Self::AcmeDesignation => "Acme thread of that designation",
            Self::ClassOfThread => "class of this thread",
            Self::KnuckleThread => "knuckle thread of DIN 405",
            Self::KnuckleDesignation => "knuckle thread of that designation",
            Self::TrapezoidalDesignation => "trapezoidal thread of that designation",
            Self::TrapezoidalPlanThread => "trapezoidal thread of ISO 2902's plan",
            Self::Iso2902Pitch => "pitch of ISO 2902's list",
            Self::Iso2903Grade => "tolerance grade of ISO 2903 (7, 8 or 9)",
            Self::Iso2903DiameterRange => "diameter range of ISO 2903's tables",
            Self::PitchToleranceOnAFreePage => {
                "pitch diameter tolerance on any free page for this range, pitch and grade"
            }
            Self::MinorToleranceInPositionH => "minor diameter tolerance of the bolt in position H",
            Self::MinorToleranceOnAFreePage => {
                "minor diameter tolerance of the bolt on any free page for this range and position"
            }
            Self::WhitworthDesignation => "Whitworth or BA thread of that designation",
            Self::WhitworthTableLimits => {
                "limits in the handbook's tables for this size (limits_by_rule computes them beyond the tables)"
            }
            Self::BaTolerances => {
                "tolerance class of a BA thread (no free source gives BA tolerances)"
            }
            Self::BaTruncatedForm => "truncated form of a BA thread",
            Self::WhitworthThread => "BSW or BSF thread",
            Self::BaThread => "BA thread",
            Self::BaNumber => "BA number (0 to 25)",
            Self::PipeDesignation => "pipe thread designation",
            Self::PipeClass => "class of this pipe thread",
            Self::PipeThreadBySizeAndTpi => "pipe thread of that size and threads per inch",
            Self::IsoPipeSize => "ISO pipe thread size",
            Self::Iso7Size => "ISO 7-1 pipe thread size",
            Self::TaperIsoPipeThread => "taper ISO pipe thread (R or Rc)",
            Self::GClass => "class of G (internal, A or B)",
            Self::NptSize => "NPT size",
            Self::AmericanPipeSize => "size of this American pipe thread series",
            Self::TaperPipeThreadsPerInch => "taper pipe threads per inch",
            Self::NptOrNptfThread => "NPT or NPTF thread",
            Self::StraightPipeRule => "NPSC, NPSF or NPSI rule for an NPT size and class",
            Self::StraightPipeThreadAndClass => "straight pipe thread and class",
            Self::NpsmSize => "NPSM size",
            Self::StraightPipeThread => "straight pipe thread",
            Self::HoseDesignation => "hose coupling thread of that designation",
            Self::HoseThreadBySizeAndTpi => {
                "hose coupling thread of that hose size and threads per inch"
            }
            Self::HoseThreadsPerInch => "hose coupling thread with that number of threads per inch",
            Self::HoseLimits => {
                "limits for this hose thread (tables X.2 and X.3 stop at 2 in for NPSH)"
            }
            Self::HoseTolerances => "tolerances for this hose thread",
            Self::TapDrillDesignation => "thread of a tap drill table with that designation",
            Self::TapDrillThread => "thread in this tap drill table",
            Self::TapDrillsInClass => "tap drills of this thread in this class",
            Self::Iso2306Drill => "ISO 2306 drill of this thread",
            Self::HoseTolerancePitch => {
                "pitch diameter tolerance for this number of threads per inch (table X.6 has 4, 6, 7 1/2, 8, 9, 11 1/2 and 14)"
            }
            Self::CatalogueThreadByNumbers => {
                "catalogue thread of that item, major diameter and pitch"
            }
            Self::ClassOfCatalogueThread => "class of this catalogue thread",
            Self::ThreadInCatalogue => "thread in the catalogue",
            Self::ThreadOfThatFamily => "thread of that family",
            Self::SizeByThoseNumbers => {
                "size of that item by those numbers (it has its listed sizes alone)"
            }
            Self::SizeToSixDecimals => {
                "millimetre size of those numbers to six decimals (whole nanometres)"
            }
            Self::InchSizeAndTpi => "inch size and threads per inch of those numbers",
            Self::CatalogueDesignation => "catalogue thread of that designation",
            Self::MetricCoarsePitch => "coarse pitch of that metric diameter (give the pitch)",
            Self::StandardPitchOfDiameter => "standard pitch of that diameter (give the pitch)",
            Self::Iso2902TrapezoidalPitch => "pitch of ISO 2902's list for a trapezoidal size",
            Self::MillimetreThreadsPerInch => "threads per inch of a millimetre thread",
            Self::RuleForOffListSize => "rule for a size off this item's series",
        }
    }
}

/// Which rule of a thread the numbers break.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Broken {
    /// No limit of size is given.
    NoLimit,
    /// A limit would not be a finite number above zero.
    LimitNotPositive,
    /// The largest limit of a diameter would be below its smallest.
    ZoneReversed,
    /// The diameters would not be in order, minor below pitch below major.
    LimitsOutOfOrder,
    /// The pitch is too coarse for the diameter: the root would not be above zero.
    PitchTooCoarse,
    /// The pitch is too fine for the diameter: the floats cannot tell the diameters apart.
    PitchTooFine,
    /// An MJ class is of position H or h only.
    MjPosition,
    /// ISO 965-1 gives the deviation f only at the pitches of its table.
    DeviationFOffTable,
    /// The rule gives the deviation e only from pitch 1 mm.
    DeviationEBelow1,
    /// The pitch is so fine that the rounded minor diameters of the external and internal
    /// threads would cross.
    MinorDiametersCross,
    /// The pitch is too coarse for the diameter: the smallest minor diameter would not be
    /// above zero.
    SmallestMinorNotPositive,
    /// A screw thread's pitch diameter tolerance is not larger than the amount the sheet
    /// takes off it.
    ToleranceBelowAmountOff,
    /// A minor diameter tolerance would not be above zero.
    MinorToleranceNotPositive,
    /// The threads per inch are not one of the handbook's preferred pitches.
    TpiNotPreferred,
    /// The pitch diameter tolerance would not be above zero.
    PitchToleranceNotPositive,
    /// The crest tolerance would not be above zero.
    CrestToleranceNotPositive,
    /// The allowance would not be above zero.
    AllowanceNotPositive,
    /// The pitch is too coarse for the diameter: the minor diameter would not be above zero (an inch thread).
    PitchTooCoarseForDiameter,
    /// The class is not one of the series.
    ClassNotInSeries,
    /// The centralizing classes begin at 1/2 in.
    CentralizingBelowHalfInch,
    /// The diameter is not a whole number of micrometres.
    DiameterNotWholeMicrometres,
    /// The diameter is outside the range the standard gives the class for.
    DiameterOutsideClassRange,
    /// The threads per inch are not a multiple of 1/8.
    TpiNotAMultipleOfEighth,
    /// The truncated screw's smallest major diameter would not be above zero.
    ScrewMajorNotPositive,
    /// A taper pipe thread has no limits of size: it is toleranced by gauging.
    TaperHasNoLimits,
    /// A parallel pipe thread has limits of size, not a taper tolerance.
    ParallelHasNoTaper,
    /// The pitch diameter at the small end of a taper pipe thread would not be above zero.
    E0NotPositive,
    /// The allowance is negative.
    AllowanceNegative,
    /// The tolerance on the nipple's major and the coupling's minor diameter would not be above zero.
    MajorMinorToleranceNotPositive,
    /// The deviation in lead would not be above zero.
    LeadDeviationNotPositive,
    /// Not a taper thread.
    NotATaperThread,
    /// Round form not a polygon.
    RoundFormNotAPolygon,
    /// Groove not a groove.
    GrooveNotAGroove,
    /// Modelled groove not a groove.
    ModelledGrooveNotAGroove,
    /// Class on the other side.
    ClassOnTheOtherSide,
    /// Taper takes no class.
    TaperTakesNoClass,
    /// Tapped hole class not internal.
    TappedHoleClassNotInternal,
    /// Tap drill not positive.
    TapDrillNotPositive,
    /// Lead not one to eight pitches.
    LeadNotOneToEightPitches,
    /// A custom V's included angle outside 20 to 90 degrees.
    VAngleOutOfRange,
    /// A custom V's angle that is no number.
    AngleNotANumber,
    /// A custom number with more than six decimals.
    TooManyDecimals,
    /// A custom designation of neither form.
    CustomForm,
    /// A custom diameter that is no decimal number.
    DiameterNotDecimal,
    /// A custom pitch that is no decimal number.
    PitchNotDecimal,
    /// A metric diameter or pitch is not a whole number of hundredths of a millimetre.
    NotWholeHundredths,
    /// A hole is not smaller than the major diameter.
    HoleNotBelowMajor,
    /// A hole is below the root of the basic thread: more than full thread.
    HoleBelowRoot,
}

impl Broken {
    /// The rule's words, as the messages write them.
    #[must_use]
    pub const fn words(self) -> &'static str {
        match self {
            Self::NoLimit => "no limit of size is given",
            Self::VAngleOutOfRange => "a custom V thread's included angle is from 20 to 90 degrees",
            Self::AngleNotANumber => {
                "a custom V thread's included angle, the number after its pitch, is not a number of degrees"
            }
            Self::TooManyDecimals => "a custom thread's numbers have at most six decimals",
            Self::CustomForm => {
                "a custom thread is written Custom <d>x<P>x<angle> for a V (Custom 10x1.5x60) or Custom <symbol><d>x<P> for another profile, its symbol Tr, Acme, S, Butt or Square (Custom Tr20x2.5)"
            }
            Self::DiameterNotDecimal => "the diameter of a custom thread is not a decimal number",
            Self::PitchNotDecimal => "the pitch of a custom thread is not a decimal number",
            Self::LimitNotPositive => "a limit would not be a finite number above zero",
            Self::ZoneReversed => "the largest limit of a diameter would be below its smallest",
            Self::LimitsOutOfOrder => {
                "the diameters would not be in order, minor below pitch below major"
            }
            Self::PitchTooCoarse => {
                "the pitch is too coarse for the diameter: the minor diameter would not be positive"
            }
            Self::PitchTooFine => {
                "the pitch is too fine for the diameter: the basic diameters would not be in order"
            }
            Self::MjPosition => {
                "an MJ thread has no fundamental deviation: its classes are of position H or h"
            }
            Self::DeviationFOffTable => {
                "ISO 965-1 gives the deviation f only for the pitches of its table"
            }
            Self::DeviationEBelow1 => "the deviation e is not given by the rule below pitch 1 mm",
            Self::MinorDiametersCross => {
                "the pitch is so fine that the rounded minor diameters of the external and internal threads would cross"
            }
            Self::SmallestMinorNotPositive => {
                "the pitch is too coarse for the diameter: the smallest minor diameter would not be positive"
            }
            Self::ToleranceBelowAmountOff => {
                "the screw thread's pitch diameter tolerance is not larger than the amount the sheet takes off"
            }
            Self::MinorToleranceNotPositive => {
                "the minor diameter tolerance would not be above zero"
            }
            Self::TpiNotPreferred => {
                "the threads per inch are not one of the handbook's preferred pitches (20, 16, 12, 10, 8, 6, 5, 4, 3, 2.5, 2, 1.5, 1.25, 1)"
            }
            Self::PitchToleranceNotPositive => {
                "the pitch diameter tolerance would not be above zero"
            }
            Self::CrestToleranceNotPositive => "the crest tolerance would not be above zero",
            Self::AllowanceNotPositive => "the allowance would not be above zero",
            Self::PitchTooCoarseForDiameter => "the pitch is too coarse for the diameter",
            Self::ClassNotInSeries => "the class is not one of the series",
            Self::CentralizingBelowHalfInch => "the centralizing classes begin at 1/2 in",
            Self::DiameterNotWholeMicrometres => {
                "the diameter is not a whole number of micrometres"
            }
            Self::DiameterOutsideClassRange => {
                "the diameter is outside the range the standard gives the class for"
            }
            Self::TpiNotAMultipleOfEighth => "the threads per inch are not a multiple of 1/8",
            Self::ScrewMajorNotPositive => {
                "the screw's smallest major diameter of the truncated form would not be positive"
            }
            Self::TaperHasNoLimits => {
                "a taper pipe thread has no limits of size; it is toleranced by gauging (Thread::taper)"
            }
            Self::ParallelHasNoTaper => {
                "a parallel pipe thread has limits of size, not a taper tolerance (Thread::limits)"
            }
            Self::E0NotPositive => "the pitch diameter at the small end is not positive",
            Self::AllowanceNegative => "the allowance is negative",
            Self::MajorMinorToleranceNotPositive => {
                "the major and minor diameter tolerance would not be above zero"
            }
            Self::LeadDeviationNotPositive => "the lead deviation would not be above zero",
            Self::NotATaperThread => "only a taper pipe thread is toleranced by gauging",
            Self::RoundFormNotAPolygon => "a knuckle thread's round form is not a polygon",
            Self::GrooveNotAGroove => {
                "the thread's basic groove would not be a groove: the pitch is too fine for its clearances"
            }
            Self::ModelledGrooveNotAGroove => "the middle of the class would make no groove",
            Self::ClassOnTheOtherSide => "the class is for the other side of the thread",
            Self::TaperTakesNoClass => {
                "a taper thread is toleranced by gauging: a modelled one takes no class"
            }
            Self::TappedHoleClassNotInternal => {
                "a tapped hole's class is one of the internal thread"
            }
            Self::TapDrillNotPositive => "the tap drill would not be a diameter above zero",
            Self::LeadNotOneToEightPitches => "the lead is not 1 to 8 times the pitch",
            Self::NotWholeHundredths => {
                "a metric diameter and pitch are whole hundredths of a millimetre"
            }
            Self::HoleNotBelowMajor => "the hole is not smaller than the major diameter",
            Self::HoleBelowRoot => {
                "the hole is below the root of the basic thread: more than full thread"
            }
        }
    }
}

/// Why a thread function gave no answer.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ThreadError {
    /// A number is not finite.
    NotFinite {
        /// Which.
        what: Quantity,
    },
    /// A number is outside the range a function takes, `above < value <= up_to`.
    OutOfRange {
        /// Which.
        what: Quantity,
        /// The number given.
        value: f64,
        /// The range's open lower end.
        above: f64,
        /// The range's closed upper end.
        up_to: f64,
    },
    /// The numbers make no thread.
    NotAThread {
        /// The rule they break.
        why: Broken,
    },
    /// There is no such thing.
    NotFound {
        /// What was looked for.
        what: Sought,
    },
    /// A value cannot be worked out exactly for these numbers (the exact rounding would
    /// overflow).
    Arithmetic {
        /// Which.
        what: Quantity,
    },
}

impl ThreadError {
    /// What the caller can do about it: change the input ([`ErrorKind::Refused`]), or,
    /// for [`ThreadError::Arithmetic`], nothing at these numbers
    /// ([`ErrorKind::Unsupported`]).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NotFinite { .. }
            | Self::OutOfRange { .. }
            | Self::NotAThread { .. }
            | Self::NotFound { .. } => ErrorKind::Refused,
            Self::Arithmetic { .. } => ErrorKind::Unsupported,
        }
    }

    /// The cause's stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NotFinite { .. } => "not_finite",
            Self::OutOfRange { .. } => "out_of_range",
            Self::NotAThread { .. } => "not_a_thread",
            Self::NotFound { .. } => "not_found",
            Self::Arithmetic { .. } => "arithmetic",
        }
    }
}

impl fmt::Display for ThreadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite { what } => write!(f, "the {} is not a finite number", what.words()),
            Self::OutOfRange {
                what,
                value,
                above,
                up_to,
            } => write!(
                f,
                "the {} {value} is outside the range above {above} up to {up_to}",
                what.words()
            ),
            Self::NotAThread { why } => write!(f, "not a thread: {}", why.words()),
            Self::NotFound { what } => write!(f, "no such {}", what.words()),
            Self::Arithmetic { what } => write!(
                f,
                "the {} cannot be worked out exactly for these numbers",
                what.words()
            ),
        }
    }
}

impl core::error::Error for ThreadError {}
