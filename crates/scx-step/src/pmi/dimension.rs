// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! Dimensions: sizes, distances and angles, with their limits.

use super::dimension_modifier::{DimensionModifier, Principle};
use super::format::Format;
use super::losses::trimmed;

/// Which of the two angles of one feature an [`Size::Angle`] is: an `ANGULAR_SIZE`'s
/// `angle_selection` (RP 4.1 §5.1.6). The value is the angle meant whatever this says; over a
/// half turn it is the reflex one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum AngleSide {
    Equal,
    Large,
    Small,
}

impl AngleSide {
    /// Its enumeration word.
    #[must_use]
    pub const fn word(self) -> &'static str {
        match self {
            Self::Equal => "EQUAL",
            Self::Large => "LARGE",
            Self::Small => "SMALL",
        }
    }

    /// The side an enumeration word names.
    #[must_use]
    pub fn of(word: &str) -> Option<Self> {
        [Self::Equal, Self::Large, Self::Small]
            .into_iter()
            .find(|s| s.word() == word)
    }
}

/// The size a `DIMENSIONAL_SIZE` gives: its name, one of RP 4.1 Table 4's, or the angle of an
/// `ANGULAR_SIZE`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum Size {
    CurveLength,
    Diameter,
    SphericalDiameter,
    Radius,
    SphericalRadius,
    ToroidalMinorDiameter,
    ToroidalMajorDiameter,
    ToroidalMinorRadius,
    ToroidalMajorRadius,
    ToroidalHighMajorDiameter,
    ToroidalLowMajorDiameter,
    ToroidalHighMajorRadius,
    ToroidalLowMajorRadius,
    Thickness,
    /// An angle of the feature itself, as a cone's: value and limits are radians.
    Angle(AngleSide),
}

/// Each size and its `dimensional_size.name` (RP 4.1 Table 4).
const SIZES: [(Size, &str); 14] = [
    (Size::CurveLength, "curve length"),
    (Size::Diameter, "diameter"),
    (Size::SphericalDiameter, "spherical diameter"),
    (Size::Radius, "radius"),
    (Size::SphericalRadius, "spherical radius"),
    (Size::ToroidalMinorDiameter, "toroidal minor diameter"),
    (Size::ToroidalMajorDiameter, "toroidal major diameter"),
    (Size::ToroidalMinorRadius, "toroidal minor radius"),
    (Size::ToroidalMajorRadius, "toroidal major radius"),
    (
        Size::ToroidalHighMajorDiameter,
        "toroidal high major diameter",
    ),
    (
        Size::ToroidalLowMajorDiameter,
        "toroidal low major diameter",
    ),
    (Size::ToroidalHighMajorRadius, "toroidal high major radius"),
    (Size::ToroidalLowMajorRadius, "toroidal low major radius"),
    (Size::Thickness, "thickness"),
];

impl Size {
    /// Its `dimensional_size.name`. RP 4.1 gives an angle none; it is `angle`, as in NIST's
    /// `ctc_04`.
    #[must_use]
    pub fn name(self) -> &'static str {
        if matches!(self, Self::Angle(_)) {
            return "angle";
        }
        SIZES
            .iter()
            .find(|(k, _)| *k == self)
            .map_or("", |(_, n)| n)
    }

    pub(super) fn of(name: &str) -> Option<Self> {
        SIZES.iter().find(|(_, n)| *n == name).map(|(k, _)| *k)
    }
}

/// How a `DIMENSIONAL_LOCATION` measures between its two features: its name, one of RP 4.1
/// Table 1 or Table 2. For features of circular cross section the end each distance runs
/// from or to (the centre, the inner or the outer side) is part of the name.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum Location {
    /// `linear distance`: straight; between circular features, from centre to centre.
    #[default]
    Linear,
    /// `curved distance`: along the feature's curve.
    Curved,
    CentreOuter,
    CentreInner,
    OuterCentre,
    OuterOuter,
    OuterInner,
    InnerCentre,
    InnerOuter,
    InnerInner,
    /// `linear distance centre`: one end a circular feature's centre, the other not circular.
    Centre,
    /// `linear distance inner`: one end a circular feature's inner side, the other not circular.
    Inner,
    /// `linear distance outer`: one end a circular feature's outer side, the other not circular.
    Outer,
}

/// Each location and its `dimensional_location.name` (RP 4.1 Tables 1 and 2).
const LOCATIONS: [(Location, &str); 13] = [
    (Location::Linear, "linear distance"),
    (Location::Curved, "curved distance"),
    (Location::CentreOuter, "linear distance centre outer"),
    (Location::CentreInner, "linear distance centre inner"),
    (Location::OuterCentre, "linear distance outer centre"),
    (Location::OuterOuter, "linear distance outer outer"),
    (Location::OuterInner, "linear distance outer inner"),
    (Location::InnerCentre, "linear distance inner centre"),
    (Location::InnerOuter, "linear distance inner outer"),
    (Location::InnerInner, "linear distance inner inner"),
    (Location::Centre, "linear distance centre"),
    (Location::Inner, "linear distance inner"),
    (Location::Outer, "linear distance outer"),
];

impl Location {
    /// Its `dimensional_location.name`.
    #[must_use]
    pub fn name(self) -> &'static str {
        LOCATIONS
            .iter()
            .find(|(k, _)| *k == self)
            .map_or("", |(_, n)| n)
    }

    pub(super) fn of(name: &str) -> Option<Self> {
        LOCATIONS.iter().find(|(_, n)| *n == name).map(|(k, _)| *k)
    }
}

/// What a dimension measures.
#[derive(Clone, Debug, PartialEq)]
pub enum Measured<I> {
    /// A size of one feature.
    Size {
        /// Which size.
        size: Size,
        /// The feature's items.
        items: Vec<I>,
    },
    /// One size of two or more like features (`4X Ø6`): the count is the number of features.
    Pattern {
        /// Which size.
        size: Size,
        /// Each feature's items.
        features: Vec<Vec<I>>,
    },
    /// A distance between two features.
    Distance {
        /// How it measures: [`Location::Linear`] unless it says otherwise.
        location: Location,
        /// One end's items.
        from: Vec<I>,
        /// The other end's items.
        to: Vec<I>,
    },
    /// An angle between two features: value and limits are radians.
    Angle {
        /// One side's items.
        from: Vec<I>,
        /// The other side's items.
        to: Vec<I>,
    },
}

/// A basic or a reference dimension.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Qualifier {
    /// Basic (ASME) or theoretically exact (ISO): no tolerance of its own.
    Theoretical,
    /// Reference (ASME) or auxiliary (ISO): for information.
    Auxiliary,
}

impl Qualifier {
    pub(crate) const fn word(self) -> &'static str {
        match self {
            Self::Theoretical => "theoretical",
            Self::Auxiliary => "auxiliary",
        }
    }

    pub(crate) fn of(word: &str) -> Option<Self> {
        let word = trimmed(word)?;
        [Self::Theoretical, Self::Auxiliary]
            .into_iter()
            .find(|q| q.word().eq_ignore_ascii_case(word))
    }
}

/// How a dimension's value is toleranced.
#[derive(Clone, Debug, PartialEq)]
pub enum Limits {
    /// Deviations from the nominal in its unit: `+0.1 / -0.05` is upper 0.1, lower -0.05.
    Deviations {
        /// The upper deviation.
        upper: f64,
        /// The lower deviation, at most the upper.
        lower: f64,
    },
    /// An ISO 286 class: `H7` is deviation `H`, grade `7`.
    Fit {
        /// The fundamental deviation's letters: upper case for a hole, lower for a shaft.
        deviation: String,
        /// The grade: `01`, `0`, `1` to `18`.
        grade: String,
    },
}

/// The word that makes a nominal value a limit (RP 4.1 §5.2.2, Table 6).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Bound {
    /// The value is the largest allowed; the smallest is not given.
    Maximum,
    /// The value is the smallest allowed; the largest is not given.
    Minimum,
    /// The value is an average.
    Average,
}

impl Bound {
    /// Its `type_qualifier.name`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Maximum => "maximum",
            Self::Minimum => "minimum",
            Self::Average => "average",
        }
    }

    /// The bound a `type_qualifier.name` gives; none for one of more than 200 bytes, the blanks
    /// around it counted.
    #[must_use]
    pub fn of(name: &str) -> Option<Self> {
        let name = trimmed(name)?;
        [Self::Maximum, Self::Minimum, Self::Average]
            .into_iter()
            .find(|b| b.name().eq_ignore_ascii_case(name))
    }
}

/// One end of a [`Range`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limit {
    /// The largest or the smallest value itself, no deviation.
    pub value: f64,
    /// How it is shown.
    pub format: Option<Format>,
}

/// A dimension's limits written as values (`9.95 - 10.1`, RP 4.1 §5.2.4), which a file has
/// beside the deviations or in their place.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Range {
    /// The smallest value.
    pub lower: Option<Limit>,
    /// The largest value.
    pub upper: Option<Limit>,
}

/// How a dimension's nominal value and its [`Limits::Deviations`] are shown.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Formats {
    /// The nominal value's format.
    pub value: Option<Format>,
    /// The upper deviation's.
    pub upper: Option<Format>,
    /// The lower deviation's.
    pub lower: Option<Format>,
}

/// Where the two ends of a distance or an angle in an assembly are (RP 4.1 §9.3.4). The items of
/// an end are those of the component's own part, which may be placed many times: this is the way to
/// the placement meant, from the assembly the dimension is of down to the component. Each is a
/// `NEXT_ASSEMBLY_USAGE_OCCURRENCE` by its entity id, as in [`Use::entity`](crate::Use::entity),
/// the outermost first; [`instances_along`](crate::callouts::instances_along) finds the end in the
/// product tree.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Placements {
    /// The way to the one end; empty where it is on the assembly itself.
    pub from: Vec<u64>,
    /// The way to the other end; empty where it is on the assembly itself.
    pub to: Vec<u64>,
}

/// A dimension.
#[derive(Clone, Debug, PartialEq)]
pub struct Dimension<I> {
    /// What it measures.
    pub measured: Measured<I>,
    /// Where its ends are, for a distance or an angle with one on a component of an assembly; none
    /// for a dimension of one part, whose items are where that part is. A dimension that has them is
    /// read and not written. Its [`path`](Self::path) is on the assembly itself.
    pub placements: Option<Placements>,
    /// The way it is measured along (RP 4.1 §5.1.7), the items of one feature; empty for a
    /// straight one. Only a size of one length or a distance has one.
    pub path: Vec<I>,
    /// Its nominal value: mm, or radians for an angle (more than π for a reflex one). None where
    /// a file gives none, though RP 4.1 §5.2.1 asks for it; such a dimension is not written.
    pub value: Option<f64>,
    /// Whether the value is itself a limit.
    pub bound: Option<Bound>,
    /// Its tolerance; none where the general tolerance covers it.
    pub limits: Option<Limits>,
    /// Its limits written as values.
    pub range: Option<Range>,
    /// How the value and the deviations are shown.
    pub formats: Formats,
    /// The tolerance principle it names for itself; none for its standard's.
    pub principle: Option<Principle>,
    /// Basic or reference; none for a plain dimension.
    pub qualifier: Option<Qualifier>,
    /// Its modifiers, each once, in their order.
    pub modifiers: Vec<DimensionModifier>,
    /// The letters of the datum a size's feature establishes: the size is then one
    /// `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE` and frames may name the letters.
    pub datum: Option<String>,
}

impl<I> Dimension<I> {
    /// The dimension of `measured` with the nominal `value` and nothing else.
    #[must_use]
    pub const fn new(measured: Measured<I>, value: f64) -> Self {
        Self {
            measured,
            placements: None,
            path: Vec::new(),
            value: Some(value),
            bound: None,
            limits: None,
            range: None,
            formats: Formats {
                value: None,
                upper: None,
                lower: None,
            },
            principle: None,
            qualifier: None,
            modifiers: Vec::new(),
            datum: None,
        }
    }

    /// Whether it is an angle, its numbers radians.
    #[must_use]
    pub const fn is_angle(&self) -> bool {
        self.measured.is_angle()
    }

    /// The smallest and the largest value it allows, each where it gives one: that of its
    /// range, or else what its deviations or its bound make of the nominal value. An ISO 286 class
    /// gives none, as its deviations are not in the record.
    #[must_use]
    pub fn extremes(&self) -> (Option<f64>, Option<f64>) {
        let range = self.range.unwrap_or_default();
        let (lower, upper) = match (&self.limits, self.bound) {
            (Some(Limits::Deviations { upper, lower }), _) => {
                (self.value.map(|v| v + lower), self.value.map(|v| v + upper))
            }
            (None, Some(Bound::Maximum)) => (None, self.value),
            (None, Some(Bound::Minimum)) => (self.value, None),
            _ => (None, None),
        };
        (
            range.lower.map(|l| l.value).or(lower),
            range.upper.map(|l| l.value).or(upper),
        )
    }
}

impl<I> Measured<I> {
    /// Whether it is an angle, between two features or of one.
    #[must_use]
    pub const fn is_angle(&self) -> bool {
        matches!(
            self,
            Self::Angle { .. }
                | Self::Size {
                    size: Size::Angle(_),
                    ..
                }
                | Self::Pattern {
                    size: Size::Angle(_),
                    ..
                }
        )
    }
}
