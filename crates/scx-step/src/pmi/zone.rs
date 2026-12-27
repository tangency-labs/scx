// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The zone of a geometric tolerance (CAx-IF recommended practice 4.1 §6.9.2): its shape, how it
//! is projected and the planes it lies by.

use scx_num::frame::Frame;

use super::datum::Compartment;

/// The shape of a tolerance zone, one of RP 4.1 Table 13's.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Zone {
    /// Between two parallel lines or planes, or what the kind of the tolerance implies: no zone
    /// is written.
    Width,
    /// ⌀: a cylindrical or circular zone (`cylindrical or circular`).
    Diameter,
    /// S⌀: a spherical zone (`spherical`).
    SphericalDiameter,
    /// `within a circle`, a kind of ⌀.
    WithinCircle,
    /// `within a cylinder`, a kind of ⌀.
    WithinCylinder,
    /// `within a sphere`, a kind of S⌀.
    WithinSphere,
    /// `between two concentric circles`.
    BetweenConcentricCircles,
    /// `between two equidistant curves`.
    BetweenEquidistantCurves,
    /// `between two coaxial cylinders`.
    BetweenCoaxialCylinders,
    /// `between two equidistant surfaces`.
    BetweenEquidistantSurfaces,
    /// `non uniform`.
    NonUniform,
    /// `between two parallel circles on a conical surface`.
    BetweenCirclesOnACone,
    /// `between two parallel circles of the same diameter`.
    BetweenEqualCircles,
    /// `between two equidistant complex lines or two parallel straight lines`.
    BetweenEquidistantLines,
    /// `between two non-equidistant complex lines or two non-parallel straight lines`.
    BetweenNonEquidistantLines,
    /// `within a cone`.
    WithinCone,
    /// `within a single complex surface`.
    WithinComplexSurface,
    /// `between two equidistant complex surfaces or two parallel planes`.
    BetweenEquidistantPlanes,
    /// `between two non-equidistant complex surfaces or two non-parallel planes`.
    BetweenNonEquidistantPlanes,
    /// The file says that the zone is not known (`unknown`).
    Unknown,
    /// A form that is none of these, by its name without blanks around it: read, kept and written
    /// back as it is.
    Named(String),
}

/// Each zone and its `tolerance_zone_form.name` (RP 4.1 Table 13).
const ZONES: [(Zone, &str); 19] = [
    (Zone::Diameter, "cylindrical or circular"),
    (Zone::SphericalDiameter, "spherical"),
    (Zone::WithinCircle, "within a circle"),
    (Zone::WithinCylinder, "within a cylinder"),
    (Zone::WithinSphere, "within a sphere"),
    (
        Zone::BetweenConcentricCircles,
        "between two concentric circles",
    ),
    (
        Zone::BetweenEquidistantCurves,
        "between two equidistant curves",
    ),
    (
        Zone::BetweenCoaxialCylinders,
        "between two coaxial cylinders",
    ),
    (
        Zone::BetweenEquidistantSurfaces,
        "between two equidistant surfaces",
    ),
    (Zone::NonUniform, "non uniform"),
    (
        Zone::BetweenCirclesOnACone,
        "between two parallel circles on a conical surface",
    ),
    (
        Zone::BetweenEqualCircles,
        "between two parallel circles of the same diameter",
    ),
    (
        Zone::BetweenEquidistantLines,
        "between two equidistant complex lines or two parallel straight lines",
    ),
    (
        Zone::BetweenNonEquidistantLines,
        "between two non-equidistant complex lines or two non-parallel straight lines",
    ),
    (Zone::WithinCone, "within a cone"),
    (
        Zone::WithinComplexSurface,
        "within a single complex surface",
    ),
    (
        Zone::BetweenEquidistantPlanes,
        "between two equidistant complex surfaces or two parallel planes",
    ),
    (
        Zone::BetweenNonEquidistantPlanes,
        "between two non-equidistant complex surfaces or two non-parallel planes",
    ),
    (Zone::Unknown, "unknown"),
];

impl Zone {
    /// Every zone of the table, in the order of the variants.
    #[must_use]
    pub fn table() -> [Self; 19] {
        ZONES.map(|z| z.0)
    }

    /// Its `tolerance_zone_form.name`; none for a width, which has no form.
    #[must_use]
    pub fn name(&self) -> Option<&str> {
        match self {
            Self::Width => None,
            Self::Named(name) => Some(name),
            z => ZONES.iter().find(|x| x.0 == *z).map(|x| x.1),
        }
    }

    /// The zone a `tolerance_zone_form.name` gives, whatever its case and the space around it:
    /// [`Zone::Unknown`] for an empty one, [`Zone::Named`] for a name not in the table.
    #[must_use]
    pub fn of(name: &str) -> Self {
        let bare = name.trim();
        if bare.is_empty() {
            return Self::Unknown;
        }
        ZONES
            .iter()
            .find(|z| z.1.eq_ignore_ascii_case(bare))
            .map_or_else(|| Self::Named(bare.to_owned()), |z| z.0.clone())
    }

    /// Whether the value is a diameter (⌀).
    #[must_use]
    pub const fn is_diameter(&self) -> bool {
        matches!(
            self,
            Self::Diameter | Self::WithinCircle | Self::WithinCylinder
        )
    }

    /// Whether the value is a spherical diameter (S⌀).
    #[must_use]
    pub const fn is_spherical_diameter(&self) -> bool {
        matches!(self, Self::SphericalDiameter | Self::WithinSphere)
    }
}

/// A directed or oriented zone has its own datum system, independent of the frame's.
#[derive(Clone, Debug, PartialEq)]
pub struct ZoneWithDatum {
    /// How the zone relates to this system.
    pub direction: ZoneDirection,
    /// The zone's primary, secondary and tertiary references, as many as it has.
    pub datums: Vec<Compartment>,
}

/// ISO 10303-47 distinguishes a zone's direction from its orientation. Only the angular
/// orientation takes an angle in the AP242 mapping.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ZoneDirection {
    /// Directed parallel to the datum.
    DirectedParallel,
    /// Directed perpendicular to the datum.
    DirectedPerpendicular,
    /// Directed with the datum included.
    Including,
    /// Directed symmetrically to the datum.
    SymmetricalTo,
    /// Angular direction.
    DirectedAngular,
    /// Oriented parallel to the datum.
    OrientedParallel,
    /// Oriented perpendicular to the datum.
    OrientedPerpendicular,
    /// Angular orientation with its angle in radians.
    OrientedAngular(f64),
}

/// A runout zone definition. Its orientation may be given relative to a pair of features.
#[derive(Clone, Debug, PartialEq)]
pub struct Runout<I> {
    /// The orientation angle in radians.
    pub angle_rad: f64,
    /// The relationship defining the reference direction, when given.
    pub reference: Option<RunoutReference<I>>,
}

/// The ordered ends of the runout orientation's shape aspect relationship.
#[derive(Clone, Debug, PartialEq)]
pub struct RunoutReference<I> {
    /// The relationship's name.
    pub name: String,
    /// Its optional description.
    pub description: Option<String>,
    /// Items of the relating feature.
    pub relating: Vec<I>,
    /// Items of the related feature.
    pub related: Vec<I>,
}

/// A projected tolerance zone (Ⓟ, RP 4.1 §6.9.2.2): the zone is outside the toleranced feature.
#[derive(Clone, Debug, PartialEq)]
pub struct Projection<I> {
    /// How far it projects, mm, positive.
    pub length_mm: f64,
    /// The signed offset in mm, if stated. Zero is distinct from an absent offset.
    pub offset_mm: Option<f64>,
    /// The feature it projects from; a file may name none.
    pub from: Vec<I>,
}

/// An intersection or orientation plane a zone lies by (RP 4.1 §6.9.2.1).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AffectedPlane {
    /// The plane itself: the x-y plane of the frame (`representative plane element`).
    Plane(Frame),
    /// A line between two points, square to the plane (`representative line element`), mm.
    Line {
        /// Its start.
        from: [f64; 3],
        /// Its end.
        to: [f64; 3],
    },
}
