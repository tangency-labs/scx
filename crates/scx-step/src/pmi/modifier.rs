// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The modifiers of a geometric tolerance (CAx-IF recommended practice 4.1 §6.9.3, Table 14), and
//! those that edition 4 of AP242 added.

use super::datum::Material;
use super::losses::MAX_TEXT;

/// A modifier of a geometric tolerance: one of RP 4.1 Table 14's, or one of the ten that edition 4
/// of AP242 added to them, which are written in that edition alone.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ToleranceModifier {
    /// Ⓐ: the derived feature.
    CircleA,
    /// Ⓜ: maximum material.
    MaximumMaterial,
    /// Ⓛ: least material.
    LeastMaterial,
    /// Ⓡ: reciprocity.
    Reciprocity,
    /// ACS: any cross section.
    AnyCrossSection,
    /// Ⓕ: free state.
    FreeState,
    /// CZ: one zone for every feature.
    CommonZone,
    /// LD: minor diameter.
    MinorDiameter,
    /// MD: major diameter.
    MajorDiameter,
    /// PD: pitch diameter.
    PitchDiameter,
    /// LE: each line element.
    LineElement,
    /// NC: not convex.
    NotConvex,
    /// ST: statistical.
    Statistical,
    /// Ⓣ: tangent plane (ASME).
    TangentPlane,
    /// EACH RADIAL ELEMENT: each radial element.
    EachRadialElement,
    /// SEP REQT: separate requirement.
    SeparateRequirement,
    /// UF: the features as one.
    UnitedFeature,
    /// Ⓒ: associated minimax (Chebyshev) feature.
    AssociatedMinimax,
    /// Ⓖ: associated least squares (Gaussian) feature.
    AssociatedLeastSquares,
    /// Ⓝ: associated feature, Ⓝ (the schema names it minimum inscribed).
    AssociatedMinimumInscribed,
    /// Ⓣ: associated tangent feature (ISO).
    AssociatedTangent,
    /// Ⓧ: associated maximum inscribed feature.
    AssociatedMaximumInscribed,
    /// C: minimax reference feature.
    ReferenceMinimax,
    /// CE: minimax reference feature outside the material.
    ReferenceMinimaxExternal,
    /// CI: minimax reference feature inside the material.
    ReferenceMinimaxInternal,
    /// G: least squares reference feature.
    ReferenceLeastSquares,
    /// GE: least squares reference feature outside the material.
    ReferenceLeastSquaresExternal,
    /// GI: least squares reference feature inside the material.
    ReferenceLeastSquaresInternal,
    /// X: minimum circumscribed reference feature.
    ReferenceMinimumCircumscribed,
    /// N: maximum inscribed reference feature.
    ReferenceMaximumInscribed,
    /// T: total range of the deviations.
    TotalRange,
    /// P: peak height.
    PeakHeight,
    /// V: valley depth.
    ValleyDepth,
    /// Q: standard deviation.
    StandardDeviation,
    /// CF: the features as one continuous feature (edition 4).
    ContinuousFeatures,
    /// The derived feature, by a word of its own beside [`CircleA`](Self::CircleA) (edition 4).
    DerivedFeature,
    /// EACH ELEMENT: each element of a group of features (edition 4).
    EachElement,
    /// INDIVIDUALLY: each feature of a group by itself (edition 4).
    Individually,
    /// OZ: an offset zone (edition 4).
    OffsetZone,
    /// SZ: a zone of its own for every feature (edition 4).
    SeparateZones,
    /// Stock (edition 4).
    Stock,
    /// The zone is offset by an angle that is not specified (edition 4).
    UnspecifiedAngularOffset,
    /// OZ: the zone is offset by a length that is not specified (edition 4).
    UnspecifiedLinearOffset,
    /// The angle is variable (edition 4).
    VariableAngle,
    /// A modifier that is none of these, by its word: read and kept as it is. No edition of AP242
    /// has it, so it is left out of a file and listed
    /// ([`Omitted::Modifier`](crate::write::Omitted::Modifier)).
    Other(String),
}

/// Each modifier, its word in AP242's `geometric_tolerance_modifier` and its drawing symbol: the
/// 34 of the table, then the ten of edition 4. One of these without a symbol of its own that we
/// know of has its word.
const MODIFIERS: [(ToleranceModifier, &str, &str); 44] = [
    (ToleranceModifier::CircleA, "CIRCLE_A", "Ⓐ"),
    (
        ToleranceModifier::MaximumMaterial,
        "MAXIMUM_MATERIAL_REQUIREMENT",
        "Ⓜ",
    ),
    (
        ToleranceModifier::LeastMaterial,
        "LEAST_MATERIAL_REQUIREMENT",
        "Ⓛ",
    ),
    (
        ToleranceModifier::Reciprocity,
        "RECIPROCITY_REQUIREMENT",
        "Ⓡ",
    ),
    (
        ToleranceModifier::AnyCrossSection,
        "ANY_CROSS_SECTION",
        "ACS",
    ),
    (ToleranceModifier::FreeState, "FREE_STATE", "Ⓕ"),
    (ToleranceModifier::CommonZone, "COMMON_ZONE", "CZ"),
    (ToleranceModifier::MinorDiameter, "MINOR_DIAMETER", "LD"),
    (ToleranceModifier::MajorDiameter, "MAJOR_DIAMETER", "MD"),
    (ToleranceModifier::PitchDiameter, "PITCH_DIAMETER", "PD"),
    (ToleranceModifier::LineElement, "LINE_ELEMENT", "LE"),
    (ToleranceModifier::NotConvex, "NOT_CONVEX", "NC"),
    (
        ToleranceModifier::Statistical,
        "STATISTICAL_TOLERANCE",
        "ST",
    ),
    (ToleranceModifier::TangentPlane, "TANGENT_PLANE", "Ⓣ"),
    (
        ToleranceModifier::EachRadialElement,
        "EACH_RADIAL_ELEMENT",
        "EACH RADIAL ELEMENT",
    ),
    (
        ToleranceModifier::SeparateRequirement,
        "SEPARATE_REQUIREMENT",
        "SEP REQT",
    ),
    (ToleranceModifier::UnitedFeature, "UNITED_FEATURE", "UF"),
    (
        ToleranceModifier::AssociatedMinimax,
        "ASSOCIATED_MINMAX_FEATURE",
        "Ⓒ",
    ),
    (
        ToleranceModifier::AssociatedLeastSquares,
        "ASSOCIATED_LEAST_SQUARE_FEATURE",
        "Ⓖ",
    ),
    (
        ToleranceModifier::AssociatedMinimumInscribed,
        "ASSOCIATED_MINIMUM_INSCRIBED_FEATURE",
        "Ⓝ",
    ),
    (
        ToleranceModifier::AssociatedTangent,
        "ASSOCIATED_TANGENT_FEATURE",
        "Ⓣ",
    ),
    (
        ToleranceModifier::AssociatedMaximumInscribed,
        "ASSOCIATED_MAXIMUM_INSCRIBED_FEATURE",
        "Ⓧ",
    ),
    (
        ToleranceModifier::ReferenceMinimax,
        "REFERENCE_MINIMAX_FEATURE_WITHOUT_CONSTRAINT",
        "C",
    ),
    (
        ToleranceModifier::ReferenceMinimaxExternal,
        "REFERENCE_MINIMAX_FEATURE_WITH_EXTERNAL_MATERIAL_CONSTRAINT",
        "CE",
    ),
    (
        ToleranceModifier::ReferenceMinimaxInternal,
        "REFERENCE_MINIMAX_FEATURE_WITH_INTERNAL_MATERIAL_CONSTRAINT",
        "CI",
    ),
    (
        ToleranceModifier::ReferenceLeastSquares,
        "REFERENCE_LEAST_SQUARE_FEATURE_WITHOUT_CONSTRAINT",
        "G",
    ),
    (
        ToleranceModifier::ReferenceLeastSquaresExternal,
        "REFERENCE_LEAST_SQUARE_FEATURE_WITH_EXTERNAL_MATERIAL_CONSTRAINT",
        "GE",
    ),
    (
        ToleranceModifier::ReferenceLeastSquaresInternal,
        "REFERENCE_LEAST_SQUARE_FEATURE_WITH_INTERNAL_MATERIAL_CONSTRAINT",
        "GI",
    ),
    (
        ToleranceModifier::ReferenceMinimumCircumscribed,
        "REFERENCE_MINIMUM_CIRCUMSCRIBED_FEATURE",
        "X",
    ),
    (
        ToleranceModifier::ReferenceMaximumInscribed,
        "REFERENCE_MAXIMUM_INSCRIBED_FEATURE",
        "N",
    ),
    (ToleranceModifier::TotalRange, "TOTAL_RANGE_DEVIATIONS", "T"),
    (ToleranceModifier::PeakHeight, "PEAK_HEIGHT", "P"),
    (ToleranceModifier::ValleyDepth, "VALLEY_DEPTH", "V"),
    (
        ToleranceModifier::StandardDeviation,
        "STANDARD_DEVIATION",
        "Q",
    ),
    (
        ToleranceModifier::ContinuousFeatures,
        "CONTINUOUS_FEATURES",
        "CF",
    ),
    (
        ToleranceModifier::DerivedFeature,
        "DERIVED_FEATURE",
        "DERIVED_FEATURE",
    ),
    (
        ToleranceModifier::EachElement,
        "EACH_ELEMENT",
        "EACH ELEMENT",
    ),
    (
        ToleranceModifier::Individually,
        "INDIVIDUALLY",
        "INDIVIDUALLY",
    ),
    (ToleranceModifier::OffsetZone, "OFFSET_ZONE", "OZ"),
    (ToleranceModifier::SeparateZones, "SEPARATE_ZONES", "SZ"),
    (ToleranceModifier::Stock, "STOCK", "STOCK"),
    (
        ToleranceModifier::UnspecifiedAngularOffset,
        "UNSPECIFIED_ANGULAR_TOLERANCE_ZONE_OFFSET",
        "UNSPECIFIED_ANGULAR_TOLERANCE_ZONE_OFFSET",
    ),
    (
        ToleranceModifier::UnspecifiedLinearOffset,
        "UNSPECIFIED_LINEAR_TOLERANCE_ZONE_OFFSET",
        "OZ",
    ),
    (
        ToleranceModifier::VariableAngle,
        "VARIABLE_ANGLE",
        "VARIABLE_ANGLE",
    ),
];

/// Two words as RP 4.1 Table 14 spells them, against the schema's, which is what is written.
const SPELLINGS: [(&str, ToleranceModifier); 2] = [
    (
        "REFERENCE_LEAST_SQUARE_FEATURE_WITHOUT_CONTRAINT",
        ToleranceModifier::ReferenceLeastSquares,
    ),
    ("TOTAL_RANGE_DEVIATION", ToleranceModifier::TotalRange),
];

impl ToleranceModifier {
    /// Every modifier with a word in AP242: the 34 of RP 4.1 Table 14 in its order, then the ten
    /// that edition 4 added.
    #[must_use]
    pub fn table() -> [Self; 44] {
        MODIFIERS.map(|m| m.0)
    }

    /// Its AP242 word.
    #[must_use]
    pub fn word(&self) -> &str {
        match self {
            Self::Other(word) => word,
            m => MODIFIERS.iter().find(|x| x.0 == *m).map_or("", |x| x.1),
        }
    }

    /// Its symbol on a drawing; the word of one without a symbol or that is not in the table.
    #[must_use]
    pub fn symbol(&self) -> &str {
        match self {
            Self::Other(word) => word,
            m => MODIFIERS.iter().find(|x| x.0 == *m).map_or("", |x| x.2),
        }
    }

    /// The modifier `word` names, [`ToleranceModifier::Other`] for a word not in the table.
    #[must_use]
    pub fn of(word: &str) -> Self {
        let known = MODIFIERS.iter().find(|m| m.1 == word).map(|m| &m.0);
        known
            .or_else(|| SPELLINGS.iter().find(|m| m.0 == word).map(|m| &m.1))
            .map_or_else(|| Self::Other(word.to_owned()), Clone::clone)
    }

    /// The material modifier it is, if it is one.
    #[must_use]
    pub const fn material(&self) -> Option<Material> {
        match self {
            Self::MaximumMaterial => Some(Material::Maximum),
            Self::LeastMaterial => Some(Material::Least),
            _ => None,
        }
    }
}

impl ToleranceModifier {
    /// Whether it takes the elements its tolerance's feature is made of one by one. Edition 4's
    /// rules have one such modifier at most, on a group (`geometric_tolerance_with_modifiers` WR3,
    /// WR4); the editions before have the first alone, and no such rule.
    pub(crate) const fn one_by_one(&self) -> bool {
        matches!(
            self,
            Self::EachRadialElement | Self::EachElement | Self::Individually
        )
    }

    /// Whether an edition of AP242 has it: all but [`Self::Other`].
    pub(crate) const fn in_an_edition(&self) -> bool {
        !matches!(self, Self::Other(_))
    }
}

impl From<Material> for ToleranceModifier {
    fn from(m: Material) -> Self {
        match m {
            Material::Maximum => Self::MaximumMaterial,
            Material::Least => Self::LeastMaterial,
        }
    }
}

/// Whether `word` is one an enumeration of the exchange structure can hold (ISO 10303-21): upper
/// case letters, digits and `_`, no digit first. Not one longer than the reader keeps of a text.
pub(crate) fn is_word(word: &str) -> bool {
    word.len() <= MAX_TEXT
        && word.starts_with(|c: char| c.is_ascii_uppercase() || c == '_')
        && word
            .chars()
            .all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '_')
}
