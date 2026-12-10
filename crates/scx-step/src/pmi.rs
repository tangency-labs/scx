// Written for solidcorex (docs/research/100-step-pmi.md). Ported from SolidCraft's STEP PMI
// adapter (`kernel-solidcore` `step_out/pmi.rs` and `step_in/pmi.rs`). Apache-2.0.
//! AP242 semantic PMI: datum features and datums, geometric tolerances with their datum
//! systems, and dimensions (sizes, distances, angles, a size of a pattern of like features),
//! each on the faces, edges and vertices it names.
//!
//! [`Pmi`] is the value both ways. The writer takes `Pmi<On>` per part
//! ([`Part::pmi`](crate::write::Part::pmi)) and writes every record
//! or refuses the whole file ([`WriteError::Pmi`](crate::write::WriteError::Pmi)): a file never
//! carries half an annotation. [`read`] gives each part's `Pmi<FileItem>` on the file's own
//! `ADVANCED_FACE`, `EDGE_CURVE` and `VERTEX_POINT` ids, and lists what it did not read with
//! why; [`on_bodies`] carries it onto the imported bodies.
//!
//! The entities follow the CAx-IF recommended practice for semantic PMI (RP 4.1) and the
//! AP242 ed4 long form's rules:
//! - a feature's items are one `GEOMETRIC_ITEM_SPECIFIC_USAGE` per representation, or an
//!   `ITEM_IDENTIFIED_REPRESENTATION_USAGE` with the set where it has several there (UR2: one
//!   usage per representation and aspect), the set a typed `SET_REPRESENTATION_ITEM`; the
//!   reader takes several usages too, and the items of a composite aspect's components
//!   (RP 4.1 §6.4, §6.5.1-2);
//! - a datum feature is a `DATUM_FEATURE` related to its `DATUM` (name `''`, WR4; the letters
//!   are its identification) by a `SHAPE_ASPECT_RELATIONSHIP`;
//! - a datum system is a `DATUM_SYSTEM` of `DATUM_REFERENCE_COMPARTMENT`s, primary first,
//!   named by its references (UR1 is name and shape); equal systems are one; a common datum
//!   (`A-B`) is a compartment whose base is a `COMMON_DATUM_LIST` of datum reference elements
//!   (RP 4.1 §6.9.8);
//! - a diameter or spherical zone is a `TOLERANCE_ZONE` with its `TOLERANCE_ZONE_FORM`; Ⓜ and
//!   Ⓛ are `GEOMETRIC_TOLERANCE_WITH_MODIFIERS` and simple datum reference modifiers;
//! - a size is a `DIMENSIONAL_SIZE`, a distance a `DIMENSIONAL_LOCATION`, an angle an
//!   `ANGULAR_LOCATION`; the nominal value is a `SHAPE_DIMENSION_REPRESENTATION`, deviations a
//!   `PLUS_MINUS_TOLERANCE` of a `TOLERANCE_VALUE` and an ISO 286 class one of a
//!   `LIMITS_AND_FITS`; a basic or reference dimension has a `dimensional note`;
//! - a size of like features (`4X Ø6`) is on a `COMPOSITE_GROUP_SHAPE_ASPECT` described as
//!   `pattern of features`, related to one shape aspect per feature (RP 4.1 §6.4.1);
//! - a distance from a hole's centre ends on a `CENTRE_OF_SYMMETRY` derived from its cylinder
//!   face, not product definitional, with no geometry of its own (the relationship says what
//!   it is);
//! - a size whose feature is a datum feature is one `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE`
//!   whose `applies_to` is itself (WR1).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::frame::Frame;
use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param};

use crate::import::Built;

pub mod counts;
pub mod elements;

/// A face, an edge or a vertex of a written body, or the centre of a cylinder face.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Item {
    /// A face.
    Face(FaceId),
    /// An edge.
    Edge(EdgeId),
    /// A vertex.
    Vertex(VertexId),
    /// The axis of a cylinder face (a hole or boss seen end on); only a distance's end, alone.
    Centre(FaceId),
}

/// An item of one body of a part: the body's index in the part (or in the imported bodies).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct On {
    /// The body's index.
    pub body: usize,
    /// The item.
    pub item: Item,
}

/// An item as the file names it: the entity id of an `ADVANCED_FACE`, `EDGE_CURVE` or
/// `VERTEX_POINT`, or the `ADVANCED_FACE` a centre of symmetry derives from.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum FileItem {
    /// An `ADVANCED_FACE`.
    Face(u64),
    /// An `EDGE_CURVE`.
    Edge(u64),
    /// A `VERTEX_POINT`.
    Vertex(u64),
    /// The centre of symmetry of an `ADVANCED_FACE`.
    Centre(u64),
    /// Supplemental geometry the file names instead of a face, an edge or a vertex (RP 4.1
    /// §6.8: a point, a curve or a curve set, a surface, an axis, or a whole solid), by its
    /// entity id. No imported body has it, so [`on_bodies`] leaves a record with it out.
    Geometry(u64),
}

/// A material modifier, on a tolerance or a datum reference.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Material {
    /// Ⓜ.
    Maximum,
    /// Ⓛ.
    Least,
}

impl Material {
    pub(crate) const fn word(self) -> &'static str {
        match self {
            Self::Maximum => "MAXIMUM_MATERIAL_REQUIREMENT",
            Self::Least => "LEAST_MATERIAL_REQUIREMENT",
        }
    }

    fn of(word: &str) -> Option<Self> {
        match word {
            "MAXIMUM_MATERIAL_REQUIREMENT" => Some(Self::Maximum),
            "LEAST_MATERIAL_REQUIREMENT" => Some(Self::Least),
            _ => None,
        }
    }
}

/// A datum feature and the datum it establishes.
#[derive(Clone, Debug, PartialEq)]
pub struct Datum<I> {
    /// The datum's letters (`A`, `AB`).
    pub letters: String,
    /// The items of its datum feature, at least one.
    pub items: Vec<I>,
}

/// One compartment of a datum system: one datum, or several of equal weight (a common datum
/// `A-B`, RP 4.1 §6.9.8), in order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Compartment(
    /// Its datums, at least one, each once.
    pub Vec<DatumRef>,
);

impl From<DatumRef> for Compartment {
    fn from(d: DatumRef) -> Self {
        Self(vec![d])
    }
}

/// A datum of a compartment.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DatumRef {
    /// The letters of a datum of the same part.
    pub letters: String,
    /// Its material modifier.
    pub material: Option<Material>,
}

/// The kind of a geometric tolerance.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(missing_docs)]
pub enum ToleranceKind {
    Straightness,
    Flatness,
    Roundness,
    Cylindricity,
    LineProfile,
    SurfaceProfile,
    Parallelism,
    Perpendicularity,
    Angularity,
    Position,
    Coaxiality,
    Concentricity,
    Symmetry,
    CircularRunout,
    TotalRunout,
}

const KINDS: [(ToleranceKind, &str); 15] = [
    (ToleranceKind::Straightness, "STRAIGHTNESS_TOLERANCE"),
    (ToleranceKind::Flatness, "FLATNESS_TOLERANCE"),
    (ToleranceKind::Roundness, "ROUNDNESS_TOLERANCE"),
    (ToleranceKind::Cylindricity, "CYLINDRICITY_TOLERANCE"),
    (ToleranceKind::LineProfile, "LINE_PROFILE_TOLERANCE"),
    (ToleranceKind::SurfaceProfile, "SURFACE_PROFILE_TOLERANCE"),
    (ToleranceKind::Parallelism, "PARALLELISM_TOLERANCE"),
    (
        ToleranceKind::Perpendicularity,
        "PERPENDICULARITY_TOLERANCE",
    ),
    (ToleranceKind::Angularity, "ANGULARITY_TOLERANCE"),
    (ToleranceKind::Position, "POSITION_TOLERANCE"),
    (ToleranceKind::Coaxiality, "COAXIALITY_TOLERANCE"),
    (ToleranceKind::Concentricity, "CONCENTRICITY_TOLERANCE"),
    (ToleranceKind::Symmetry, "SYMMETRY_TOLERANCE"),
    (ToleranceKind::CircularRunout, "CIRCULAR_RUNOUT_TOLERANCE"),
    (ToleranceKind::TotalRunout, "TOTAL_RUNOUT_TOLERANCE"),
];

impl ToleranceKind {
    /// Its entity.
    #[must_use]
    pub fn entity(self) -> &'static str {
        KINDS
            .iter()
            .find(|k| k.0 == self)
            .map_or("GEOMETRIC_TOLERANCE", |k| k.1)
    }

    fn of(entity: &str) -> Option<Self> {
        KINDS.iter().find(|k| k.1 == entity).map(|k| k.0)
    }

    /// Whether its entity is a `GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE`: one to three datums.
    #[must_use]
    pub const fn needs_datums(self) -> bool {
        matches!(
            self,
            Self::Parallelism
                | Self::Perpendicularity
                | Self::Angularity
                | Self::Coaxiality
                | Self::Concentricity
                | Self::Symmetry
                | Self::CircularRunout
                | Self::TotalRunout
        )
    }

    /// Whether it is a form tolerance, which has no datum (RP 4.1 Table 12).
    #[must_use]
    pub const fn takes_no_datums(self) -> bool {
        matches!(
            self,
            Self::Straightness | Self::Flatness | Self::Roundness | Self::Cylindricity
        )
    }
}

/// The shape of a tolerance zone.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Zone {
    /// Between two parallel lines or planes: no zone form is written.
    Width,
    /// Ø: a cylindrical or circular zone.
    Diameter,
    /// SØ: a spherical zone.
    SphericalDiameter,
}

/// A geometric tolerance.
#[derive(Clone, Debug, PartialEq)]
pub struct Tolerance<I> {
    /// Its kind.
    pub kind: ToleranceKind,
    /// Its name in the file (a frame's id, say); may be empty.
    pub name: String,
    /// The zone's size, mm, positive.
    pub value_mm: f64,
    /// The zone's shape.
    pub zone: Zone,
    /// Its material modifier.
    pub material: Option<Material>,
    /// Primary, secondary and tertiary, as many as it has.
    pub datums: Vec<Compartment>,
    /// The toleranced items, at least one.
    pub items: Vec<I>,
    /// The frames below this one in a composite tolerance (RP 4.1 §6.9.9, ASME Y14.5 composite
    /// position and profile): each is related to this frame as its lower frame, with its own
    /// items, datums and value. A chain of three frames is nested: the middle frame's `lower`
    /// holds the bottom one. Each frame is a geometric tolerance of its own and counts as one.
    pub lower: Vec<Tolerance<I>>,
}

impl<I> Tolerance<I> {
    /// This frame and every frame below it, each frame before the frames below it.
    #[must_use]
    pub fn frames(&self) -> Vec<&Self> {
        let mut out = vec![self];
        let mut k = 0;
        // A flat sweep, so a deep chain costs no recursion here.
        while let Some(at) = out.get(k).copied() {
            out.extend(at.lower.iter());
            k += 1;
        }
        out
    }
}

/// The size a `DIMENSIONAL_SIZE` gives: its name, one of RP 4.1 Table 4's.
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
    /// Its `dimensional_size.name`.
    #[must_use]
    pub fn name(self) -> &'static str {
        SIZES
            .iter()
            .find(|(k, _)| *k == self)
            .map_or("", |(_, n)| n)
    }

    fn of(name: &str) -> Option<Self> {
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

    fn of(name: &str) -> Option<Self> {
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

/// A dimension.
#[derive(Clone, Debug, PartialEq)]
pub struct Dimension<I> {
    /// What it measures.
    pub measured: Measured<I>,
    /// Its nominal value: mm, or radians for an angle (more than π for a reflex one).
    pub value: f64,
    /// Its tolerance; none where the general tolerance covers it.
    pub limits: Option<Limits>,
    /// Basic or reference; none for a plain dimension.
    pub qualifier: Option<Qualifier>,
    /// The letters of the datum a size's feature establishes: the size is then one
    /// `DIMENSIONAL_SIZE_WITH_DATUM_FEATURE` and frames may name the letters.
    pub datum: Option<String>,
}

/// The shape of a placed datum target (RP 4.1 §6.6.1, Table 10), sizes in mm.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TargetShape {
    /// A point of contact.
    Point,
    /// A line of contact, `length` along the placement's x axis.
    Line {
        /// Its length.
        length: f64,
    },
    /// A circular area, `diameter` across.
    Circle {
        /// Its diameter.
        diameter: f64,
    },
    /// The outline of a circle in the placement's x-y plane, `diameter` across.
    CircularCurve {
        /// Its diameter.
        diameter: f64,
    },
    /// A rectangular area, `length` along the placement's x axis and `width` along its y.
    Rectangle {
        /// Its length.
        length: f64,
        /// Its width.
        width: f64,
    },
}

impl TargetShape {
    /// The `description` of its `PLACED_DATUM_TARGET_FEATURE`.
    #[must_use]
    pub const fn word(self) -> &'static str {
        match self {
            Self::Point => "point",
            Self::Line { .. } => "line",
            Self::Circle { .. } => "circle",
            Self::CircularCurve { .. } => "circular curve",
            Self::Rectangle { .. } => "rectangle",
        }
    }

    /// The area the target is, mm²: a circle's or a rectangle's; none for a point, a line or
    /// a curve.
    #[must_use]
    pub fn area(self) -> Option<f64> {
        match self {
            Self::Circle { diameter } => Some(core::f64::consts::FRAC_PI_4 * diameter * diameter),
            Self::Rectangle { length, width } => Some(length * width),
            _ => None,
        }
    }

    /// The length the target is, mm: a line's, or a circular curve's circumference; none for
    /// the rest.
    #[must_use]
    pub fn length(self) -> Option<f64> {
        match self {
            Self::Line { length } => Some(length),
            Self::CircularCurve { diameter } => Some(core::f64::consts::PI * diameter),
            _ => None,
        }
    }
}

/// What a datum target is: a placed shape, or explicit geometry (RP 4.1 §6.6.1-2).
#[derive(Clone, Debug, PartialEq)]
pub enum TargetKind<I> {
    /// A point, line, circle, circular curve or rectangle placed by an `AXIS2_PLACEMENT_3D`
    /// named `orientation`, with its sizes.
    Placed {
        /// Which, and how big.
        shape: TargetShape,
        /// Where it is: the origin is its centre (a point, a circle, a rectangle), its
        /// start-to-end middle (a line), z the surface's normal pointing away from the
        /// material, x its length direction.
        at: Frame,
        /// The features it lies on (`FEATURE_FOR_DATUM_TARGET_RELATIONSHIP`); a file may name
        /// none.
        on: Vec<I>,
        /// The direction it may move in (`movable direction`, §6.6.4); none if fixed.
        movable: Option<[f64; 3]>,
    },
    /// An `area` target: the face or faces that are the area.
    Area(Vec<I>),
    /// A `curve` target: the curves that are the target.
    Curve(Vec<I>),
}

/// A datum target (RP 4.1 §6.6): a point, line or limited area of the part that takes part in
/// establishing a datum.
#[derive(Clone, Debug, PartialEq)]
pub struct Target<I> {
    /// The letters of the datum it helps establish, one of the part's datums.
    pub datum: String,
    /// Its number in the datum (`A1`'s `1`); not empty, each once per datum.
    pub id: String,
    /// What it is.
    pub kind: TargetKind<I>,
}

/// The dimensioning standard a part's PMI follows, one of the values RP 4.1 §4 (Figure 1)
/// accepts: a document named by its product and, for ASME, its edition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Standard {
    /// ASME Y14.5-2009.
    Asme2009,
    /// ASME Y14.5M-1994.
    Asme1994,
    /// ISO 1101 (ISO names the document, with no edition).
    Iso1101,
}

impl Standard {
    /// Every standard.
    pub const ALL: [Self; 3] = [Self::Asme2009, Self::Asme1994, Self::Iso1101];

    /// The document's product id.
    #[must_use]
    pub const fn product(self) -> &'static str {
        match self {
            Self::Asme2009 | Self::Asme1994 => "ASME Y14.5",
            Self::Iso1101 => "ISO 1101",
        }
    }

    /// The edition, the id of the product's formation; ISO has none and no formation.
    #[must_use]
    pub const fn edition(self) -> Option<&'static str> {
        match self {
            Self::Asme2009 => Some("ASME Y14.5-2009"),
            Self::Asme1994 => Some("ASME Y14.5M-1994"),
            Self::Iso1101 => None,
        }
    }

    /// The standard of a document's product and edition; an ASME edition may also be written
    /// with a colon (`ASME Y14.5:2009`, as NIST's `stc_07` does).
    fn of(product: &str, edition: Option<&str>) -> Option<Self> {
        let edition = edition.map(|e| e.replacen(':', "-", 1));
        Self::ALL
            .into_iter()
            .find(|s| s.product() == product && s.edition() == edition.as_deref())
    }
}

/// The semantic PMI of one part.
#[derive(Clone, Debug, PartialEq)]
pub struct Pmi<I> {
    /// The dimensioning standard, written and read with the part's records.
    pub standard: Option<Standard>,
    /// Its datums.
    pub datums: Vec<Datum<I>>,
    /// Its dimensions.
    pub dimensions: Vec<Dimension<I>>,
    /// Its geometric tolerances.
    pub tolerances: Vec<Tolerance<I>>,
    /// Its datum targets.
    pub targets: Vec<Target<I>>,
}

impl<I> Default for Pmi<I> {
    fn default() -> Self {
        Self {
            standard: None,
            datums: Vec::new(),
            dimensions: Vec::new(),
            tolerances: Vec::new(),
            targets: Vec::new(),
        }
    }
}

/// One record of a [`Pmi`], by its index in its list.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Record {
    /// A datum.
    Datum(usize),
    /// A dimension.
    Dimension(usize),
    /// A tolerance.
    Tolerance(usize),
    /// A datum target.
    Target(usize),
}

impl<I> Pmi<I> {
    /// Whether it has no record (a standard alone is not written).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.datums.is_empty()
            && self.dimensions.is_empty()
            && self.tolerances.is_empty()
            && self.targets.is_empty()
    }

    /// Each record with each item replaced by what `f` makes of it (none, one or several);
    /// a record with an item `f` refuses is left out, listed with the first refusal. The
    /// standard is kept.
    pub fn map<J, X>(
        &self,
        mut f: impl FnMut(&I) -> Result<Vec<J>, X>,
    ) -> (Pmi<J>, Vec<(Record, X)>) {
        let mut out = Pmi {
            standard: self.standard,
            ..Pmi::default()
        };
        let mut left = Vec::new();
        let mut all = |items: &[I]| -> Result<Vec<J>, X> {
            let mut v = Vec::new();
            for i in items {
                v.extend(f(i)?);
            }
            Ok(v)
        };
        for (k, d) in self.datums.iter().enumerate() {
            match all(&d.items) {
                Ok(items) => out.datums.push(Datum {
                    letters: d.letters.clone(),
                    items,
                }),
                Err(x) => left.push((Record::Datum(k), x)),
            }
        }
        for (k, d) in self.dimensions.iter().enumerate() {
            let measured = match &d.measured {
                Measured::Size { size, items } => {
                    all(items).map(|items| Measured::Size { size: *size, items })
                }
                Measured::Pattern { size, features } => features
                    .iter()
                    .map(|f| all(f))
                    .collect::<Result<Vec<_>, _>>()
                    .map(|features| Measured::Pattern {
                        size: *size,
                        features,
                    }),
                Measured::Distance { location, from, to } => all(from).and_then(|from| {
                    Ok(Measured::Distance {
                        location: *location,
                        from,
                        to: all(to)?,
                    })
                }),
                Measured::Angle { from, to } => {
                    all(from).and_then(|from| Ok(Measured::Angle { from, to: all(to)? }))
                }
            };
            match measured {
                Ok(measured) => out.dimensions.push(Dimension {
                    measured,
                    value: d.value,
                    limits: d.limits.clone(),
                    qualifier: d.qualifier,
                    datum: d.datum.clone(),
                }),
                Err(x) => left.push((Record::Dimension(k), x)),
            }
        }
        for (k, t) in self.tolerances.iter().enumerate() {
            match t.map(&mut all) {
                Ok(t) => out.tolerances.push(t),
                Err(x) => left.push((Record::Tolerance(k), x)),
            }
        }
        for (k, t) in self.targets.iter().enumerate() {
            let kind = match &t.kind {
                TargetKind::Placed {
                    shape,
                    at,
                    on,
                    movable,
                } => all(on).map(|on| TargetKind::Placed {
                    shape: *shape,
                    at: *at,
                    on,
                    movable: *movable,
                }),
                TargetKind::Area(items) => all(items).map(TargetKind::Area),
                TargetKind::Curve(items) => all(items).map(TargetKind::Curve),
            };
            match kind {
                Ok(kind) => out.targets.push(Target {
                    datum: t.datum.clone(),
                    id: t.id.clone(),
                    kind,
                }),
                Err(x) => left.push((Record::Target(k), x)),
            }
        }
        (out, left)
    }
}

impl<I> Tolerance<I> {
    /// This frame and the frames below it with each item replaced by what `all` makes of it;
    /// refused with the first item `all` refuses.
    fn map<J, X>(
        &self,
        all: &mut impl FnMut(&[I]) -> Result<Vec<J>, X>,
    ) -> Result<Tolerance<J>, X> {
        Ok(Tolerance {
            kind: self.kind,
            name: self.name.clone(),
            value_mm: self.value_mm,
            zone: self.zone,
            material: self.material,
            datums: self.datums.clone(),
            items: all(&self.items)?,
            lower: self
                .lower
                .iter()
                .map(|l| l.map(&mut *all))
                .collect::<Result<_, _>>()?,
        })
    }
}

/// Why the reader left an entity out.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Skip {
    /// A shape aspect no usage names an item of.
    NoItems,
    /// A usage names something that is not a face, an edge, a vertex or supplemental geometry.
    NotAnItem {
        /// The entity named.
        entity: u64,
    },
    /// A centre of symmetry not derived from one face.
    CentreNotOfOneFace,
    /// A datum feature with no datum letters, or a datum target related to no datum.
    NoLetters,
    /// A datum target whose description is none of the placed shapes (RP 4.1 Table 10) or the
    /// explicit `area` and `curve`.
    TargetKind(String),
    /// A size name not in RP 4.1 Table 4.
    SizeName(String),
    /// A location name not in RP 4.1 Table 1 or Table 2.
    LocationName(String),
    /// A pattern of features with fewer than two features.
    PatternTooSmall,
    /// A `GEOMETRIC_TOLERANCE_RELATIONSHIP` that is not `composite` (`precedence` and
    /// `simultaneity` are not recommended, RP 4.1 §6.9.9), or a composite one whose frames
    /// cannot be read as a chain below a frame (a cycle, a frame below two, or one too deep),
    /// or whose frame below was itself skipped (that frame is listed with its cause).
    ToleranceRelationship,
    /// A dimension with no nominal value, or one in the wrong unit.
    NoValue,
    /// A tolerance range that is neither a value nor an ISO 286 class.
    RangeKind,
    /// A tolerance with no length magnitude.
    NoMagnitude,
    /// A datum reference this reader does not read: one not on a `DATUM`, a nested common
    /// datum, or a common datum with a modifier of its own.
    DatumReference,
    /// An entity missing or of the wrong kind where a reference points.
    Broken,
}

/// An entity the reader left out, and why.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Skipped {
    /// The datum feature, dimension or tolerance.
    pub entity: u64,
    /// Why.
    pub why: Skip,
}

/// The PMI of one part of a file.
#[derive(Clone, Debug, PartialEq)]
pub struct PartPmi {
    /// The part's `PRODUCT_DEFINITION_SHAPE`.
    pub shape: u64,
    /// Its PMI on the file's entities.
    pub pmi: Pmi<FileItem>,
}

/// What [`read`] finds.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Read {
    /// Each part with PMI, in the order of its shape's id.
    pub parts: Vec<PartPmi>,
    /// What was not read.
    pub skipped: Vec<Skipped>,
}

/// The semantic PMI of `ex`, each part's on its own entities. A file with none reads as none;
/// what this reader does not understand is listed in [`Read::skipped`] and the rest is read.
#[must_use]
pub fn read(ex: &Exchange) -> Read {
    let r = Reader::new(ex);
    let mut parts: BTreeMap<u64, Pmi<FileItem>> = BTreeMap::new();
    let mut skipped = Vec::new();
    let mut done = Done::default();
    let shape_of = |aspect: u64| r.shape(aspect).unwrap_or(0);
    for (id, e) in ex.instances() {
        let is = |n: &str| e.has(n);
        if is("DATUM_FEATURE") && !is("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            match r.datum(id) {
                Ok(d) => parts.entry(shape_of(id)).or_default().datums.push(d),
                Err(why) => skipped.push(Skipped { entity: id, why }),
            }
        } else if is("DIMENSIONAL_SIZE")
            || is("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE")
            || is("DIMENSIONAL_LOCATION")
            || is("DIRECTED_DIMENSIONAL_LOCATION")
            || is("ANGULAR_LOCATION")
        {
            match r.dimension(id, e) {
                Ok((shape, d)) => parts.entry(shape).or_default().dimensions.push(d),
                Err(why) => skipped.push(Skipped { entity: id, why }),
            }
        } else if is("PLACED_DATUM_TARGET_FEATURE") || is("DATUM_TARGET") {
            match r.target(id, e) {
                Ok((shape, t)) => parts.entry(shape).or_default().targets.push(t),
                Err(why) => skipped.push(Skipped { entity: id, why }),
            }
        } else if let Some(kind) = e.records().iter().find_map(|x| ToleranceKind::of(&x.name)) {
            // A frame below another is read with it.
            if r.lowers.contains(&id) {
                continue;
            }
            match r.tolerance(id, e, kind) {
                Ok((shape, mut t)) => {
                    done.frames.insert(id);
                    r.lower_frames(id, &mut t, 0, &mut done, &mut skipped);
                    parts.entry(shape).or_default().tolerances.push(t);
                }
                Err(why) => {
                    r.skip_frames(id, &why, &mut done, &mut skipped);
                }
            }
        }
    }
    // What no chain led to: a cycle of frames below one another, or a relationship of one.
    for &id in &r.lowers {
        if done.frames.insert(id) {
            skipped.push(Skipped {
                entity: id,
                why: Skip::ToleranceRelationship,
            });
        }
    }
    for &(rel, _, _) in &r.composites {
        if done.relationships.insert(rel) {
            skipped.push(Skipped {
                entity: rel,
                why: Skip::ToleranceRelationship,
            });
        }
    }
    for &rel in &r.other_relationships {
        skipped.push(Skipped {
            entity: rel,
            why: Skip::ToleranceRelationship,
        });
    }
    if !parts.is_empty() {
        let standards = r.standards();
        for (&shape, pmi) in &mut parts {
            let pd = ex
                .get(shape)
                .and_then(|e| e.params().get(2))
                .and_then(Param::as_ref_id);
            pmi.standard = pd.and_then(|pd| standards.get(&pd).copied());
        }
    }
    Read {
        parts: parts
            .into_iter()
            .map(|(shape, pmi)| PartPmi { shape, pmi })
            .collect(),
        skipped,
    }
}

/// `pmi` on the imported bodies `built` (an [`Import`](crate::Import)'s `built`): each file
/// item becomes every item of every body that stands for it, a centre the one face it derives
/// from. A record with an item that came in as nothing is left out and listed with that item.
#[must_use]
pub fn on_bodies(pmi: &Pmi<FileItem>, built: &[Built]) -> (Pmi<On>, Vec<(Record, FileItem)>) {
    let mut faces: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    let mut edges: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    let mut vertices: BTreeMap<u64, Vec<On>> = BTreeMap::new();
    for (body, b) in built.iter().enumerate() {
        for &(id, f) in &b.faces {
            faces.entry(id).or_default().push(On {
                body,
                item: Item::Face(f),
            });
        }
        let mut seen = BTreeSet::new();
        for &(id, e) in &b.edges {
            if seen.insert((id, e)) {
                edges.entry(id).or_default().push(On {
                    body,
                    item: Item::Edge(e),
                });
            }
        }
        let mut seen = BTreeSet::new();
        for &(id, v) in &b.vertices {
            if seen.insert((id, v)) {
                vertices.entry(id).or_default().push(On {
                    body,
                    item: Item::Vertex(v),
                });
            }
        }
    }
    pmi.map(|item| {
        let found = match *item {
            FileItem::Face(id) => faces.get(&id).cloned(),
            FileItem::Edge(id) => edges.get(&id).cloned(),
            FileItem::Vertex(id) => vertices.get(&id).cloned(),
            FileItem::Geometry(_) => None,
            FileItem::Centre(id) => match faces.get(&id).map(Vec::as_slice) {
                Some(
                    [
                        On {
                            body,
                            item: Item::Face(f),
                        },
                    ],
                ) => Some(vec![On {
                    body: *body,
                    item: Item::Centre(*f),
                }]),
                _ => None,
            },
        };
        found.filter(|v| !v.is_empty()).ok_or(*item)
    })
}

/// The shape aspects whose items are their components' (ed4: `composite_shape_aspect` and its
/// subtypes, and `datum_feature`, a composite unit by RP 4.1 §6.5.2).
const COMPOSITES: [&str; 7] = [
    "COMPOSITE_SHAPE_ASPECT",
    "COMPOSITE_GROUP_SHAPE_ASPECT",
    "COMPOSITE_UNIT_SHAPE_ASPECT",
    "CONTINUOUS_SHAPE_ASPECT",
    "ALL_AROUND_SHAPE_ASPECT",
    "BETWEEN_SHAPE_ASPECT",
    "DATUM_FEATURE",
];

/// The geometric representation items a usage may name as supplemental geometry (RP 4.1 §6.8)
/// or, for a feature of a whole body, as its solid.
const SUPPLEMENTAL: [&str; 19] = [
    "CARTESIAN_POINT",
    "LINE",
    "CIRCLE",
    "ELLIPSE",
    "PARABOLA",
    "HYPERBOLA",
    "B_SPLINE_CURVE",
    "TRIMMED_CURVE",
    "COMPOSITE_CURVE",
    "POLYLINE",
    "GEOMETRIC_SET",
    "GEOMETRIC_CURVE_SET",
    "PLANE",
    "CYLINDRICAL_SURFACE",
    "B_SPLINE_SURFACE",
    "AXIS1_PLACEMENT",
    "AXIS2_PLACEMENT_3D",
    "MANIFOLD_SOLID_BREP",
    "BREP_WITH_VOIDS",
];

/// Push `item` unless `out` has it.
fn push_new(out: &mut Vec<FileItem>, item: FileItem) {
    if !out.contains(&item) {
        out.push(item);
    }
}

/// The file's relations the records need, gathered once.
struct Reader<'a> {
    ex: &'a Exchange,
    /// Each shape aspect's items, in file order.
    usages: BTreeMap<u64, Vec<u64>>,
    /// Shape aspect relationships, relating to related, in file order.
    related: BTreeMap<u64, Vec<u64>>,
    /// Derived shape aspect to the aspect it derives from.
    derived_from: BTreeMap<u64, u64>,
    /// Dimension to its value's `SHAPE_DIMENSION_REPRESENTATION`.
    values: BTreeMap<u64, u64>,
    /// Dimension to its `PLUS_MINUS_TOLERANCE` ranges.
    ranges: BTreeMap<u64, Vec<u64>>,
    /// Tolerance to its zone form.
    forms: BTreeMap<u64, u64>,
    /// Each `composite` `GEOMETRIC_TOLERANCE_RELATIONSHIP` (RP 4.1 §6.9.9): the relationship,
    /// then its relating (upper) and related (lower) frames.
    composites: Vec<(u64, u64, u64)>,
    /// The frames below another, by their entity ids.
    lowers: BTreeSet<u64>,
    /// The relationships that are not `composite`.
    other_relationships: Vec<u64>,
    /// Each property definition of a definition (a shape aspect), by the definition.
    properties: BTreeMap<u64, Vec<u64>>,
    /// Property definition to its `SHAPE_DEFINITION_REPRESENTATION`'s representation.
    shapes: BTreeMap<u64, u64>,
    /// Datum target to the feature aspect it lies on (`FEATURE_FOR_DATUM_TARGET_RELATIONSHIP`).
    target_features: BTreeMap<u64, u64>,
}

type Why<T> = Result<T, Skip>;

impl<'a> Reader<'a> {
    fn new(ex: &'a Exchange) -> Self {
        let mut r = Self {
            ex,
            usages: BTreeMap::new(),
            related: BTreeMap::new(),
            derived_from: BTreeMap::new(),
            values: BTreeMap::new(),
            ranges: BTreeMap::new(),
            forms: BTreeMap::new(),
            composites: Vec::new(),
            lowers: BTreeSet::new(),
            other_relationships: Vec::new(),
            properties: BTreeMap::new(),
            shapes: BTreeMap::new(),
            target_features: BTreeMap::new(),
        };
        for (id, e) in ex.instances() {
            let p = e.params();
            let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
            match e.name() {
                "PROPERTY_DEFINITION" => {
                    if let Some(definition) = at(2) {
                        r.properties.entry(definition).or_default().push(id);
                    }
                }
                "SHAPE_DEFINITION_REPRESENTATION" => {
                    if let (Some(property), Some(rep)) = (at(0), at(1)) {
                        r.shapes.insert(property, rep);
                    }
                }
                "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP" => {
                    if let (Some(feature), Some(target)) = (at(2), at(3)) {
                        r.target_features.entry(target).or_insert(feature);
                    }
                }
                "GEOMETRIC_TOLERANCE_RELATIONSHIP" => {
                    match (p.first().and_then(Param::as_str), at(2), at(3)) {
                        (Some("composite"), Some(upper), Some(lower)) => {
                            r.composites.push((id, upper, lower));
                            r.lowers.insert(lower);
                        }
                        _ => r.other_relationships.push(id),
                    }
                }
                "GEOMETRIC_ITEM_SPECIFIC_USAGE" | "ITEM_IDENTIFIED_REPRESENTATION_USAGE" => {
                    if let Some(aspect) = at(2) {
                        let items = r.usages.entry(aspect).or_default();
                        // A set of items is a `SET_REPRESENTATION_ITEM` (a defined type in a
                        // select, so typed: ISO 10303-21 §12.1.8); a bare list is read too.
                        let item = match p.get(4) {
                            Some(Param::Typed { name, value })
                                if name == "SET_REPRESENTATION_ITEM"
                                    || name == "LIST_REPRESENTATION_ITEM" =>
                            {
                                Some(&**value)
                            }
                            x => x,
                        };
                        match item {
                            Some(Param::List(l)) => {
                                items.extend(l.iter().filter_map(Param::as_ref_id));
                            }
                            Some(x) => items.extend(x.as_ref_id()),
                            None => {}
                        }
                    }
                }
                "SHAPE_ASPECT_RELATIONSHIP" => {
                    if let (Some(a), Some(b)) = (at(2), at(3)) {
                        r.related.entry(a).or_default().push(b);
                    }
                }
                "SHAPE_ASPECT_DERIVING_RELATIONSHIP" => {
                    if let (Some(a), Some(b)) = (at(2), at(3)) {
                        r.derived_from.insert(a, b);
                    }
                }
                "DIMENSIONAL_CHARACTERISTIC_REPRESENTATION" => {
                    if let (Some(a), Some(b)) = (at(0), at(1)) {
                        r.values.insert(a, b);
                    }
                }
                "PLUS_MINUS_TOLERANCE" => {
                    if let (Some(a), Some(b)) = (at(0), at(1)) {
                        r.ranges.entry(b).or_default().push(a);
                    }
                }
                "TOLERANCE_ZONE" => {
                    if let (Some(Param::List(l)), Some(form)) = (p.get(4), at(5)) {
                        for t in l.iter().filter_map(Param::as_ref_id) {
                            r.forms.insert(t, form);
                        }
                    }
                }
                _ => {}
            }
        }
        r
    }

    fn get(&self, id: u64) -> Why<&'a Instance> {
        self.ex.get(id).ok_or(Skip::Broken)
    }

    /// The dimensioning standard of each product definition that has one (RP 4.1 §4): a
    /// document applied to a context the product definition is associated with, equivalent to
    /// a standard's product (ISO) or edition (ASME). Another document is no standard. One pass
    /// over the file.
    fn standards(&self) -> BTreeMap<u64, Standard> {
        let refs_at = |e: &Instance, k: usize| -> Vec<u64> {
            match e.params().get(k) {
                Some(Param::List(l)) => l.iter().filter_map(Param::as_ref_id).collect(),
                Some(p) => p.as_ref_id().into_iter().collect(),
                None => Vec::new(),
            }
        };
        let (mut contexts, mut applied, mut equivalent) = (Vec::new(), Vec::new(), Vec::new());
        for (_, e) in self.ex.instances().filter(|(_, e)| !e.is_complex()) {
            let at = |k| refs_at(e, k);
            match e.name() {
                "PRODUCT_DEFINITION_CONTEXT_ASSOCIATION" => contexts.push((at(0), at(1))),
                "APPLIED_DOCUMENT_REFERENCE" => applied.push((at(0), at(2))),
                "DOCUMENT_PRODUCT_EQUIVALENCE" => equivalent.push((at(2), at(3))),
                _ => {}
            }
        }
        let str_at = |id: u64, k: usize| {
            self.ex
                .get(id)
                .and_then(|e| e.params().get(k))
                .and_then(Param::as_str)
        };
        let standard_of = |related: u64| {
            let e = self.ex.get(related)?;
            match e.name() {
                "PRODUCT" => Standard::of(str_at(related, 0)?, None),
                "PRODUCT_DEFINITION_FORMATION" => {
                    let product = e.params().get(2)?.as_ref_id()?;
                    Standard::of(str_at(product, 0)?, Some(str_at(related, 0)?))
                }
                _ => None,
            }
        };
        let mut out = BTreeMap::new();
        for (pd, context) in &contexts {
            let documents = applied
                .iter()
                .filter(|(_, items)| items.iter().any(|i| context.contains(i)))
                .flat_map(|(d, _)| d);
            let found = documents.into_iter().find_map(|d| {
                equivalent
                    .iter()
                    .filter(|(doc, _)| doc.contains(d))
                    .flat_map(|(_, related)| related)
                    .find_map(|&r| standard_of(r))
            });
            if let (Some(&pd), Some(standard)) = (pd.first(), found) {
                out.entry(pd).or_insert(standard);
            }
        }
        out
    }

    /// The datum a datum reference compartment or element `r` names, with its material
    /// modifier.
    fn datum_ref(&self, r: &Instance) -> Why<DatumRef> {
        let d = r
            .params()
            .get(4)
            .and_then(Param::as_ref_id)
            .and_then(|d| self.ex.get(d))
            .filter(|d| d.name() == "DATUM");
        let letters = d
            .and_then(|d| d.params().get(4))
            .and_then(Param::as_str)
            .ok_or(Skip::DatumReference)?
            .to_owned();
        let modifiers = r.params().get(5).and_then(Param::as_list).unwrap_or(&[]);
        let material = modifiers.iter().find_map(|m| match m {
            Param::Typed { name, value } if name == "SIMPLE_DATUM_REFERENCE_MODIFIER" => {
                value.as_enum().and_then(Material::of)
            }
            _ => None,
        });
        Ok(DatumRef { letters, material })
    }

    /// The shape aspect attributes of `id`: a simple instance's own, a complex one's
    /// `SHAPE_ASPECT` record.
    fn aspect(&self, id: u64) -> Option<&'a [Param]> {
        let e = self.ex.get(id)?;
        if e.is_complex() {
            e.record("SHAPE_ASPECT")
        } else {
            Some(e.params())
        }
    }

    /// The `of_shape` of the shape aspect `id`.
    fn shape(&self, id: u64) -> Option<u64> {
        self.aspect(id)?.get(2)?.as_ref_id()
    }

    /// The items of the shape aspect `aspect`, in file order, each once: those its usages
    /// name or, for a composite aspect with none (RP 4.1 §6.4, §6.5.2: a feature of several
    /// geometric elements, a group, all around, between), those of its component aspects.
    fn items(&self, aspect: u64) -> Why<Vec<FileItem>> {
        let mut out = Vec::new();
        self.gather(aspect, &mut out, &mut BTreeSet::new())?;
        if out.is_empty() {
            return Err(Skip::NoItems);
        }
        Ok(out)
    }

    fn gather(&self, aspect: u64, out: &mut Vec<FileItem>, seen: &mut BTreeSet<u64>) -> Why<()> {
        if !seen.insert(aspect) {
            return Ok(());
        }
        let e = self.get(aspect)?;
        if e.has("CENTRE_OF_SYMMETRY") {
            let source = self
                .derived_from
                .get(&aspect)
                .ok_or(Skip::CentreNotOfOneFace)?;
            return match self.usages.get(source).map(Vec::as_slice) {
                Some([face]) if self.get(*face)?.name() == "ADVANCED_FACE" => {
                    push_new(out, FileItem::Centre(*face));
                    Ok(())
                }
                _ => Err(Skip::CentreNotOfOneFace),
            };
        }
        if let Some(list) = self.usages.get(&aspect) {
            for &id in list {
                push_new(out, self.item(id)?);
            }
            return Ok(());
        }
        let parts = self.components(aspect);
        if !parts.is_empty() && COMPOSITES.iter().any(|n| e.has(n)) {
            for m in parts {
                self.gather(m, out, seen)?;
            }
            return Ok(());
        }
        // A datum feature with neither: some writers name its items on the `DATUM` it
        // establishes (NIST ctc_02, ftc_06, stc_08).
        if e.has("DATUM_FEATURE") {
            for d in self.related.get(&aspect).into_iter().flatten() {
                if self.get(*d)?.has("DATUM")
                    && let Some(list) = self.usages.get(d)
                {
                    for &id in list {
                        push_new(out, self.item(id)?);
                    }
                }
            }
            if !out.is_empty() {
                return Ok(());
            }
        }
        Err(Skip::NoItems)
    }

    /// The component aspects of `aspect`: what it relates to, but the `DATUM` a datum feature
    /// establishes.
    fn components(&self, aspect: u64) -> Vec<u64> {
        self.related
            .get(&aspect)
            .into_iter()
            .flatten()
            .copied()
            .filter(|m| self.ex.get(*m).is_some_and(|e| !e.has("DATUM")))
            .collect()
    }

    /// The face, edge or vertex `id`.
    fn item(&self, id: u64) -> Why<FileItem> {
        Ok(match self.get(id)?.name() {
            "ADVANCED_FACE" => FileItem::Face(id),
            "EDGE_CURVE" => FileItem::Edge(id),
            "VERTEX_POINT" => FileItem::Vertex(id),
            _ => {
                let e = self.get(id)?;
                if SUPPLEMENTAL.iter().any(|n| e.has(n)) {
                    FileItem::Geometry(id)
                } else {
                    return Err(Skip::NotAnItem { entity: id });
                }
            }
        })
    }

    /// The letters of the datum the datum feature `feature` establishes.
    fn letters(&self, feature: u64) -> Option<String> {
        self.related.get(&feature)?.iter().find_map(|d| {
            let e = self.ex.get(*d)?;
            if e.has("DATUM") {
                // A simple DATUM carries the identification after the shape aspect's four.
                let id = if e.is_complex() {
                    e.record("DATUM").and_then(|p| p.first())
                } else {
                    e.params().get(4)
                };
                id.and_then(Param::as_str)
                    .filter(|s| !s.is_empty())
                    .map(str::to_owned)
            } else {
                None
            }
        })
    }

    /// The datum target `id` (a `PLACED_DATUM_TARGET_FEATURE` or a `DATUM_TARGET`) and its
    /// part's shape: its datum's letters, its number, and a placed shape's placement and sizes
    /// (the `SHAPE_REPRESENTATION_WITH_PARAMETERS` of its property definition) or an explicit
    /// target's geometry (its usages).
    fn target(&self, id: u64, e: &Instance) -> Why<(u64, Target<FileItem>)> {
        let p = e.params();
        let shape = self.shape(id).ok_or(Skip::Broken)?;
        let word = p.get(1).and_then(Param::as_str).unwrap_or("");
        let number = p.get(4).and_then(Param::as_str).unwrap_or("").to_owned();
        let datum = self.letters(id).ok_or(Skip::NoLetters)?;
        let kind = match (e.has("DATUM_TARGET"), word) {
            (true, "area") => TargetKind::Area(self.items(id)?),
            (true, "curve") => TargetKind::Curve(self.items(id)?),
            (true, _) => return Err(Skip::TargetKind(word.to_owned())),
            (false, _) => self.placed(id, word)?,
        };
        Ok((
            shape,
            Target {
                datum,
                id: number,
                kind,
            },
        ))
    }

    /// A placed datum target of description `word`: where it is and how big, from the
    /// representation of its property definition (RP 4.1 §6.6.1, Table 10), and the feature it
    /// lies on.
    fn placed(&self, id: u64, word: &str) -> Why<TargetKind<FileItem>> {
        let rep = self
            .properties
            .get(&id)
            .into_iter()
            .flatten()
            .find_map(|property| self.shapes.get(property))
            .ok_or(Skip::Broken)?;
        let rep = self.get(*rep)?;
        let context = rep.params().get(2).and_then(Param::as_ref_id);
        let units = crate::units::resolve(self.ex, context, None)
            .map_err(|_| Skip::NoValue)?
            .units;
        let (mut at, mut movable) = (None, None);
        let (mut length, mut width, mut diameter) = (None, None, None);
        for item in rep
            .params()
            .get(1)
            .and_then(Param::as_list)
            .unwrap_or(&[])
            .iter()
            .filter_map(Param::as_ref_id)
        {
            let x = self.get(item)?;
            if x.name() == "AXIS2_PLACEMENT_3D" {
                if at.is_none() && x.params().first().and_then(Param::as_str) == Some("orientation")
                {
                    let placement = scx_p21::part42::read::Reader::new(self.ex, units)
                        .placement(item)
                        .map_err(|_| Skip::Broken)?;
                    at = Some(crate::geom::frame(&placement).ok_or(Skip::Broken)?);
                }
            } else if x.name() == "DIRECTION"
                && x.params().first().and_then(Param::as_str) == Some("movable direction")
            {
                let ratios = x.params().get(1).and_then(Param::as_list).unwrap_or(&[]);
                if let [a, b, c] = ratios {
                    movable = Some([
                        a.as_f64().ok_or(Skip::Broken)?,
                        b.as_f64().ok_or(Skip::Broken)?,
                        c.as_f64().ok_or(Skip::Broken)?,
                    ]);
                }
            } else if let Ok((v, label, false)) = self.measure(item) {
                match label.as_str() {
                    "target length" => length = Some(v),
                    "target width" => width = Some(v),
                    "target diameter" => diameter = Some(v),
                    _ => {}
                }
            }
        }
        let size = |v: Option<f64>| v.ok_or(Skip::NoValue);
        let shape = match word {
            "point" => TargetShape::Point,
            "line" => TargetShape::Line {
                length: size(length)?,
            },
            "circle" => TargetShape::Circle {
                diameter: size(diameter)?,
            },
            "circular curve" => TargetShape::CircularCurve {
                diameter: size(diameter)?,
            },
            "rectangle" => TargetShape::Rectangle {
                length: size(length)?,
                width: size(width)?,
            },
            other => return Err(Skip::TargetKind(other.to_owned())),
        };
        let on = match self.target_features.get(&id) {
            Some(feature) => self.items(*feature)?,
            None => Vec::new(),
        };
        Ok(TargetKind::Placed {
            shape,
            at: at.ok_or(Skip::Broken)?,
            on,
            movable,
        })
    }

    fn datum(&self, id: u64) -> Why<Datum<FileItem>> {
        let letters = self.letters(id).ok_or(Skip::NoLetters)?;
        Ok(Datum {
            letters,
            items: self.items(id)?,
        })
    }

    /// A measure's value in mm or radians, its representation item's name and whether it is a
    /// plane angle.
    fn measure(&self, id: u64) -> Why<(f64, String, bool)> {
        let e = self.get(id)?;
        let params = e
            .record("MEASURE_WITH_UNIT")
            .or_else(|| {
                e.records()
                    .iter()
                    .find(|r| r.name.ends_with("_MEASURE_WITH_UNIT") && !r.params.is_empty())
                    .map(|r| r.params.as_slice())
            })
            .ok_or(Skip::Broken)?;
        let (Some(Param::Typed { name, value }), Some(unit)) =
            (params.first(), params.get(1).and_then(Param::as_ref_id))
        else {
            return Err(Skip::Broken);
        };
        let v = value.as_f64().ok_or(Skip::Broken)?;
        let scale = unit_scale(self.ex, unit, 0).ok_or(Skip::NoValue)?;
        let label = e
            .record("REPRESENTATION_ITEM")
            .and_then(|p| p.first())
            .and_then(Param::as_str)
            .unwrap_or("")
            .to_owned();
        Ok((v * scale, label, name == "PLANE_ANGLE_MEASURE"))
    }

    fn dimension(&self, id: u64, e: &Instance) -> Why<(u64, Dimension<FileItem>)> {
        let size_of = |name: Option<&str>| {
            let name = name.unwrap_or("");
            Size::of(name).ok_or_else(|| Skip::SizeName(name.to_owned()))
        };
        let mut datum = None;
        let (shape, measured) = if e.has("DIMENSIONAL_SIZE_WITH_DATUM_FEATURE") {
            // Simple: the shape aspect's four, then `applies_to` and the size's name.
            let (name, shape) = match e.record("DIMENSIONAL_SIZE").filter(|_| e.is_complex()) {
                Some(p) => (
                    p.get(1).and_then(Param::as_str),
                    e.record("SHAPE_ASPECT")
                        .and_then(|p| p.get(2))
                        .and_then(Param::as_ref_id),
                ),
                None => (
                    e.params().get(5).and_then(Param::as_str),
                    e.params().get(2).and_then(Param::as_ref_id),
                ),
            };
            datum = Some(self.letters(id).ok_or(Skip::NoLetters)?);
            (
                shape.ok_or(Skip::Broken)?,
                Measured::Size {
                    size: size_of(name)?,
                    items: self.items(id)?,
                },
            )
        } else if e.has("DIMENSIONAL_SIZE") {
            let p = e.record("DIMENSIONAL_SIZE").unwrap_or_else(|| e.params());
            let size = size_of(p.get(1).and_then(Param::as_str))?;
            let aspect = p.first().and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
            let shape = self.shape(aspect).ok_or(Skip::Broken)?;
            let a = self.get(aspect)?;
            let pattern = a.has("COMPOSITE_GROUP_SHAPE_ASPECT")
                || (a.has("COMPOSITE_SHAPE_ASPECT")
                    && self
                        .aspect(aspect)
                        .and_then(|p| p.get(1))
                        .and_then(Param::as_str)
                        == Some("pattern of features"));
            if pattern {
                let members = self.components(aspect);
                if members.len() < 2 {
                    return Err(Skip::PatternTooSmall);
                }
                let features = members
                    .iter()
                    .map(|m| self.items(*m))
                    .collect::<Why<Vec<_>>>()?;
                (shape, Measured::Pattern { size, features })
            } else {
                (
                    shape,
                    Measured::Size {
                        size,
                        items: self.items(aspect)?,
                    },
                )
            }
        } else {
            let p = e.params();
            let (Some(from), Some(to)) = (
                p.get(2).and_then(Param::as_ref_id),
                p.get(3).and_then(Param::as_ref_id),
            ) else {
                return Err(Skip::Broken);
            };
            let shape = self.shape(from).ok_or(Skip::Broken)?;
            let (from, to) = (self.items(from)?, self.items(to)?);
            if e.has("ANGULAR_LOCATION") {
                (shape, Measured::Angle { from, to })
            } else {
                let name = p.first().and_then(Param::as_str).unwrap_or("");
                let location =
                    Location::of(name).ok_or_else(|| Skip::LocationName(name.to_owned()))?;
                (shape, Measured::Distance { location, from, to })
            }
        };
        let angle = matches!(measured, Measured::Angle { .. });
        let rep = self.values.get(&id).ok_or(Skip::NoValue)?;
        let (mut value, mut qualifier) = (None, None);
        let items = self.get(*rep)?.params().get(1).and_then(Param::as_list);
        for item in items.unwrap_or(&[]).iter().filter_map(Param::as_ref_id) {
            let x = self.get(item)?;
            if x.name() == "DESCRIPTIVE_REPRESENTATION_ITEM" {
                qualifier = match x.params().get(1).and_then(Param::as_str) {
                    Some("theoretical") => Some(Qualifier::Theoretical),
                    Some("auxiliary") => Some(Qualifier::Auxiliary),
                    _ => qualifier,
                };
            } else if let Ok((v, name, is_angle)) = self.measure(item)
                && name == "nominal value"
            {
                if is_angle != angle {
                    return Err(Skip::NoValue);
                }
                value = Some(v);
            }
        }
        let value = value.ok_or(Skip::NoValue)?;
        let mut limits = None;
        for range in self.ranges.get(&id).map_or(&[][..], Vec::as_slice) {
            let x = self.get(*range)?;
            let p = x.params();
            limits = Some(match x.name() {
                "TOLERANCE_VALUE" => {
                    let limit = |k: usize| {
                        p.get(k)
                            .and_then(Param::as_ref_id)
                            .ok_or(Skip::Broken)
                            .and_then(|l| self.measure(l))
                            .map(|m| m.0)
                    };
                    Limits::Deviations {
                        lower: limit(0)?,
                        upper: limit(1)?,
                    }
                }
                "LIMITS_AND_FITS" => {
                    let word = |k: usize| p.get(k).and_then(Param::as_str).unwrap_or("").to_owned();
                    Limits::Fit {
                        deviation: word(0),
                        grade: word(2),
                    }
                }
                _ => return Err(Skip::RangeKind),
            });
        }
        Ok((
            shape,
            Dimension {
                measured,
                value,
                limits,
                qualifier,
                datum,
            },
        ))
    }

    fn tolerance(
        &self,
        id: u64,
        e: &Instance,
        kind: ToleranceKind,
    ) -> Why<(u64, Tolerance<FileItem>)> {
        let gt = e
            .record("GEOMETRIC_TOLERANCE")
            .unwrap_or_else(|| e.params());
        let name = gt.first().and_then(Param::as_str).unwrap_or("").to_owned();
        let magnitude = gt
            .get(2)
            .and_then(Param::as_ref_id)
            .ok_or(Skip::NoMagnitude)?;
        let (value_mm, _, is_angle) = self.measure(magnitude)?;
        if is_angle {
            return Err(Skip::NoMagnitude);
        }
        let aspect = gt.get(3).and_then(Param::as_ref_id).ok_or(Skip::Broken)?;
        let shape = self.shape(aspect).ok_or(Skip::Broken)?;
        let items = self.items(aspect)?;
        // The datum system: a simple instance of a kind with datums carries it after the
        // inherited four; a complex one in its datum reference record.
        let system = match e.record("GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE") {
            Some(p) => p.first(),
            None if !e.is_complex() => e.params().get(4).filter(|p| p.as_list().is_some()),
            None => None,
        };
        let mut datums = Vec::new();
        for system in system
            .and_then(Param::as_list)
            .unwrap_or(&[])
            .iter()
            .filter_map(Param::as_ref_id)
        {
            let s = self.get(system)?;
            if s.name() != "DATUM_SYSTEM" {
                return Err(Skip::DatumReference);
            }
            let compartments = s.params().get(4).and_then(Param::as_list).unwrap_or(&[]);
            for c in compartments.iter().filter_map(Param::as_ref_id) {
                let c = self.get(c)?;
                // One datum, or a common datum: a `COMMON_DATUM_LIST` of datum reference
                // elements, each on one datum, with no modifier of the compartment's own.
                let compartment = match c.params().get(4) {
                    Some(Param::Typed { name, value }) if name == "COMMON_DATUM_LIST" => {
                        if !matches!(c.params().get(5), None | Some(Param::Unset)) {
                            return Err(Skip::DatumReference);
                        }
                        let elements = value.as_list().ok_or(Skip::DatumReference)?;
                        let datums = elements
                            .iter()
                            .map(|e| {
                                let e = e.as_ref_id().ok_or(Skip::DatumReference)?;
                                self.datum_ref(self.get(e)?)
                            })
                            .collect::<Why<Vec<_>>>()?;
                        Compartment(datums)
                    }
                    _ => self.datum_ref(c)?.into(),
                };
                datums.push(compartment);
            }
        }
        let material = e
            .record("GEOMETRIC_TOLERANCE_WITH_MODIFIERS")
            .and_then(|p| p.first())
            .and_then(Param::as_list)
            .unwrap_or(&[])
            .iter()
            .find_map(|m| m.as_enum().and_then(Material::of));
        let form = self.forms.get(&id).and_then(|f| self.ex.get(*f));
        let zone = match form
            .and_then(|f| f.params().first())
            .and_then(Param::as_str)
        {
            Some("cylindrical or circular") => Zone::Diameter,
            Some("spherical") => Zone::SphericalDiameter,
            _ => Zone::Width,
        };
        Ok((
            shape,
            Tolerance {
                kind,
                name,
                value_mm,
                zone,
                material,
                datums,
                items,
                lower: Vec::new(),
            },
        ))
    }

    /// The frames below the frame `id` (RP 4.1 §6.9.9) read onto `t`, each with the frames
    /// below it. A frame that cannot be read, or that is already below another, is listed in
    /// `skipped` with its relationship, and the frames below it with it.
    fn lower_frames(
        &self,
        id: u64,
        t: &mut Tolerance<FileItem>,
        depth: usize,
        done: &mut Done,
        skipped: &mut Vec<Skipped>,
    ) {
        for &(rel, upper, lower) in &self.composites {
            if upper != id {
                continue;
            }
            done.relationships.insert(rel);
            let read = if depth >= MAX_COMPOSITE_DEPTH || done.frames.contains(&lower) {
                Err(Skip::ToleranceRelationship)
            } else {
                self.frame(lower, depth + 1, done, skipped)
            };
            match read {
                Ok(frame) => t.lower.push(frame),
                Err(why) => {
                    skipped.push(Skipped {
                        entity: rel,
                        why: why.clone(),
                    });
                    self.skip_frames(lower, &why, done, skipped);
                }
            }
        }
    }

    /// The frame `id` with the frames below it; `Err` with its own cause where it is not read.
    fn frame(
        &self,
        id: u64,
        depth: usize,
        done: &mut Done,
        skipped: &mut Vec<Skipped>,
    ) -> Why<Tolerance<FileItem>> {
        let e = self.get(id)?;
        let kind = e
            .records()
            .iter()
            .find_map(|x| ToleranceKind::of(&x.name))
            .ok_or(Skip::Broken)?;
        let (_, mut t) = self.tolerance(id, e, kind)?;
        done.frames.insert(id);
        self.lower_frames(id, &mut t, depth, done, skipped);
        Ok(t)
    }

    /// Lists the frame `id` as skipped for `why`, and the frames below it, each once with its
    /// relationship. The frame `id` itself is listed unless it is already done.
    fn skip_frames(&self, id: u64, why: &Skip, done: &mut Done, skipped: &mut Vec<Skipped>) {
        let mut stack = vec![id];
        while let Some(f) = stack.pop() {
            if done.frames.insert(f) {
                skipped.push(Skipped {
                    entity: f,
                    why: why.clone(),
                });
            }
            for &(rel, upper, lower) in &self.composites {
                if upper == f && done.relationships.insert(rel) {
                    skipped.push(Skipped {
                        entity: rel,
                        why: why.clone(),
                    });
                    stack.push(lower);
                }
            }
        }
    }
}

/// What the composite chains of a read have taken so far.
#[derive(Default)]
struct Done {
    /// The frames read or skipped.
    frames: BTreeSet<u64>,
    /// The relationships read or skipped.
    relationships: BTreeSet<u64>,
}

/// The most frames below one another that are read: a chain longer than any drawing's.
const MAX_COMPOSITE_DEPTH: usize = 16;

/// How many mm (or radians, for a plane angle unit) one of `unit` is: an SI unit with its
/// prefix, or a conversion-based unit (an inch, a degree) through its measure.
fn unit_scale(ex: &Exchange, unit: u64, depth: u8) -> Option<f64> {
    let e = ex.get(unit)?;
    if let Some(si) = e.record("SI_UNIT") {
        let prefix = match si.first().and_then(Param::as_enum) {
            None => 1.0,
            Some("MILLI") => 1e-3,
            Some("CENTI") => 1e-2,
            Some("DECI") => 1e-1,
            Some("KILO") => 1e3,
            Some("MICRO") => 1e-6,
            Some(_) => return None,
        };
        return Some(if e.has("LENGTH_UNIT") {
            prefix * 1e3
        } else {
            prefix
        });
    }
    let conversion = e.record("CONVERSION_BASED_UNIT")?;
    if depth > 4 {
        return None;
    }
    let measure = ex.get(conversion.get(1)?.as_ref_id()?)?;
    let params = measure
        .record("MEASURE_WITH_UNIT")
        .unwrap_or_else(|| measure.params());
    Some(params.first()?.as_f64()? * unit_scale(ex, params.get(1)?.as_ref_id()?, depth + 1)?)
}
