// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The modifiers of a datum reference (CAx-IF recommended practice 4.1 §6.9.7, Table 15).

use super::datum::Material;

/// A modifier of a datum reference: one of RP 4.1 Table 15's, or one with a value.
#[derive(Clone, Debug, PartialEq)]
pub enum DatumModifier {
    /// Ⓕ: free state.
    FreeState,
    /// BSC: basic.
    Basic,
    /// ▷: translation.
    Translation,
    /// Ⓛ: least material.
    LeastMaterial,
    /// Ⓜ: maximum material.
    MaximumMaterial,
    /// PT: the point of the situation feature.
    Point,
    /// SL: the line of the situation feature.
    Line,
    /// PL: the plane of the situation feature.
    Plane,
    /// ><: orientation only.
    Orientation,
    /// ACS: any cross section.
    AnyCrossSection,
    /// ALS: any longitudinal section.
    AnyLongitudinalSection,
    /// CF: contacting feature.
    ContactingFeature,
    /// DV: variable distance.
    DistanceVariable,
    /// x: translation along x is constrained.
    ConstrainsX,
    /// y: translation along y is constrained.
    ConstrainsY,
    /// z: translation along z is constrained.
    ConstrainsZ,
    /// u: rotation about x is constrained.
    ConstrainsU,
    /// v: rotation about y is constrained.
    ConstrainsV,
    /// w: rotation about z is constrained.
    ConstrainsW,
    /// LD: minor diameter.
    MinorDiameter,
    /// MD: major diameter.
    MajorDiameter,
    /// PD: pitch diameter.
    PitchDiameter,
    /// A modifier with a value (`DATUM_REFERENCE_MODIFIER_WITH_VALUE`).
    Valued {
        /// What the value is.
        kind: DatumValue,
        /// The value, mm, positive.
        value_mm: f64,
    },
    /// A modifier that is none of these, by its word: read and kept as it is. No edition of AP242
    /// has it, so it is left out of a file and listed
    /// ([`Omitted::Modifier`](crate::write::Omitted::Modifier)).
    Other(String),
}

/// What the value of a [`DatumModifier::Valued`] is.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DatumValue {
    /// The diameter of a circular or cylindrical zone.
    CircularOrCylindrical,
    /// A distance.
    Distance,
    /// The length of a projected datum.
    Projected,
    /// The diameter of a spherical zone.
    Spherical,
    /// A kind that is none of these, by its word; not written, as [`DatumModifier::Other`].
    Other(String),
}

/// Each modifier, its word in AP242's `simple_datum_reference_modifier` and its drawing symbol.
const MODIFIERS: [(DatumModifier, &str, &str); 22] = [
    (DatumModifier::FreeState, "FREE_STATE", "Ⓕ"),
    (DatumModifier::Basic, "BASIC", "BSC"),
    (DatumModifier::Translation, "TRANSLATION", "▷"),
    (
        DatumModifier::LeastMaterial,
        "LEAST_MATERIAL_REQUIREMENT",
        "Ⓛ",
    ),
    (
        DatumModifier::MaximumMaterial,
        "MAXIMUM_MATERIAL_REQUIREMENT",
        "Ⓜ",
    ),
    (DatumModifier::Point, "POINT", "PT"),
    (DatumModifier::Line, "LINE", "SL"),
    (DatumModifier::Plane, "PLANE", "PL"),
    (DatumModifier::Orientation, "ORIENTATION", "><"),
    (DatumModifier::AnyCrossSection, "ANY_CROSS_SECTION", "ACS"),
    (
        DatumModifier::AnyLongitudinalSection,
        "ANY_LONGITUDINAL_SECTION",
        "ALS",
    ),
    (DatumModifier::ContactingFeature, "CONTACTING_FEATURE", "CF"),
    (DatumModifier::DistanceVariable, "DISTANCE_VARIABLE", "DV"),
    (
        DatumModifier::ConstrainsX,
        "DEGREE_OF_FREEDOM_CONSTRAINT_X",
        "x",
    ),
    (
        DatumModifier::ConstrainsY,
        "DEGREE_OF_FREEDOM_CONSTRAINT_Y",
        "y",
    ),
    (
        DatumModifier::ConstrainsZ,
        "DEGREE_OF_FREEDOM_CONSTRAINT_Z",
        "z",
    ),
    (
        DatumModifier::ConstrainsU,
        "DEGREE_OF_FREEDOM_CONSTRAINT_U",
        "u",
    ),
    (
        DatumModifier::ConstrainsV,
        "DEGREE_OF_FREEDOM_CONSTRAINT_V",
        "v",
    ),
    (
        DatumModifier::ConstrainsW,
        "DEGREE_OF_FREEDOM_CONSTRAINT_W",
        "w",
    ),
    (DatumModifier::MinorDiameter, "MINOR_DIAMETER", "LD"),
    (DatumModifier::MajorDiameter, "MAJOR_DIAMETER", "MD"),
    (DatumModifier::PitchDiameter, "PITCH_DIAMETER", "PD"),
];

/// Each kind of value and its word in AP242's `datum_reference_modifier_type`.
const VALUES: [(DatumValue, &str); 4] = [
    (DatumValue::CircularOrCylindrical, "CIRCULAR_OR_CYLINDRICAL"),
    (DatumValue::Distance, "DISTANCE"),
    (DatumValue::Projected, "PROJECTED"),
    (DatumValue::Spherical, "SPHERICAL"),
];

impl DatumValue {
    /// Every kind of the schema.
    #[must_use]
    pub fn table() -> [Self; 4] {
        VALUES.map(|v| v.0)
    }

    /// Its AP242 word.
    #[must_use]
    pub fn word(&self) -> &str {
        match self {
            Self::Other(word) => word,
            k => VALUES.iter().find(|x| x.0 == *k).map_or("", |x| x.1),
        }
    }

    /// The kind `word` names, [`DatumValue::Other`] for a word not in the schema.
    #[must_use]
    pub fn of(word: &str) -> Self {
        VALUES
            .iter()
            .find(|v| v.1 == word)
            .map_or_else(|| Self::Other(word.to_owned()), |v| v.0.clone())
    }
}

impl DatumModifier {
    /// Whether an edition of AP242 has it; every edition has the same.
    pub(crate) const fn in_an_edition(&self) -> bool {
        !matches!(
            self,
            Self::Other(_)
                | Self::Valued {
                    kind: DatumValue::Other(_),
                    ..
                }
        )
    }

    /// Every modifier of the table, in its order.
    #[must_use]
    pub fn table() -> [Self; 22] {
        MODIFIERS.map(|m| m.0)
    }

    /// Its AP242 word: of one with a value, the word of its kind.
    #[must_use]
    pub fn word(&self) -> &str {
        match self {
            Self::Other(word) => word,
            Self::Valued { kind, .. } => kind.word(),
            m => MODIFIERS.iter().find(|x| x.0 == *m).map_or("", |x| x.1),
        }
    }

    /// Its symbol on a drawing, without the brackets; the word of one that is not in the table.
    #[must_use]
    pub fn symbol(&self) -> &str {
        match self {
            Self::Other(_) | Self::Valued { .. } => self.word(),
            m => MODIFIERS.iter().find(|x| x.0 == *m).map_or("", |x| x.2),
        }
    }

    /// The modifier `word` names, [`DatumModifier::Other`] for a word not in the table.
    #[must_use]
    pub fn of(word: &str) -> Self {
        MODIFIERS
            .iter()
            .find(|m| m.1 == word)
            .map_or_else(|| Self::Other(word.to_owned()), |m| m.0.clone())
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

impl From<Material> for DatumModifier {
    fn from(m: Material) -> Self {
        match m {
            Material::Maximum => Self::MaximumMaterial,
            Material::Least => Self::LeastMaterial,
        }
    }
}
