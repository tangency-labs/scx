// Written for solidcorex. Apache-2.0.
//! What a comparison with a file's validation properties says ([`Report`]): one [`Answer`] per
//! value, each with one of four [`Outcome`]s, so that a value nobody could check is never taken
//! for one that passed.

use std::fmt;
use std::sync::Arc;

use super::attributes::AttributeCount;
use super::{Unchecked, apart};
use crate::pmi::counts::Count;
use crate::products::UseFault;

/// What a value is of.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum On {
    /// A part: its `PRODUCT_DEFINITION` (entity id).
    Part(u64),
    /// A part placed in an assembly: the `NEXT_ASSEMBLY_USAGE_OCCURRENCE` that places it (entity
    /// id). Its values are of all it places, in the assembly's coordinates.
    Occurrence(u64),
    /// Some of a part's geometry, bodies, faces or edges: the `SHAPE_ASPECT` that names them
    /// (entity id). Its values are their totals.
    Aspect(u64),
    /// A group of user attributes: the `PROPERTY_DEFINITION` that defines it (entity id).
    Group(u64),
    /// Anything else a file states a value of (the entity its `PROPERTY_DEFINITION` names;
    /// `None`: it names none). Its values are not compared.
    Other(Option<u64>),
}

/// Which value.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Kind {
    /// The solids' volume.
    Volume,
    /// The solids' surface area, every shell's.
    Area,
    /// The area of the solids' outer shells.
    WettedArea,
    /// The surface models' area.
    SheetArea,
    /// The solids' centre.
    Centre,
    /// The surface models' centre.
    SheetCentre,
    /// The length of edges.
    Length,
    /// The box about it with its sides along the axes, given by two opposite corners.
    BoundingBox,
    /// How many parts an assembly places itself, each use counted.
    Children,
    /// The centre of the notional solids of an assembly: the mean of the points (10, 10, 10) of
    /// all it places itself.
    NotionalCentre,
    /// How many triangles the tessellated shapes have, those with no area among them.
    Facets,
    /// The area of the tessellated shapes' triangles.
    MeshArea,
    /// The centre of that area.
    MeshCentre,
    /// How many segments the tessellated curves have, those with no length among them.
    Segments,
    /// The tessellated curves' length.
    CurveLength,
    /// The centre of that length.
    CurveCentre,
    /// The mean of the points of the tessellated point sets.
    PointsCentre,
    /// The box about the tessellated shapes, as [`Kind::BoundingBox`].
    MeshBox,
    /// A number of user attributes.
    Attributes(AttributeCount),
    /// A number of a part's PMI records.
    Pmi(Count),
    /// A value of another name, which this crate does not compare ([`Why::Unsupported`]).
    Other,
}

impl Kind {
    /// The kinds the items of a geometric validation property have names for.
    pub(super) const GEOMETRIC: [Self; 8] = [
        Self::Volume,
        Self::Area,
        Self::WettedArea,
        Self::SheetArea,
        Self::Centre,
        Self::SheetCentre,
        Self::Length,
        Self::BoundingBox,
    ];

    /// Those the items of a tessellated validation property have names for.
    pub(super) const TESSELLATED: [Self; 8] = [
        Self::Facets,
        Self::MeshArea,
        Self::MeshCentre,
        Self::Segments,
        Self::CurveLength,
        Self::CurveCentre,
        Self::PointsCentre,
        Self::MeshBox,
    ];

    /// The name of the item that states it.
    pub(crate) const fn item(self) -> &'static str {
        match self {
            Self::Volume => "volume measure",
            Self::Area => "surface area measure",
            Self::WettedArea => "wetted area measure",
            Self::SheetArea => "independent surface area measure",
            Self::Centre | Self::NotionalCentre => "centre point",
            Self::SheetCentre => "surface centre point",
            Self::Length => "curve length measure",
            Self::BoundingBox | Self::MeshBox => "bounding box corner point",
            Self::Children => "number of children",
            Self::Facets => "number of facets",
            Self::MeshArea => "tessellated surface area",
            Self::MeshCentre => "tessellated surface centre point",
            Self::Segments => "number of segments",
            Self::CurveLength => "tessellated curve length",
            Self::CurveCentre => "tessellated curve centre point",
            Self::PointsCentre => "tessellated point set centre point",
            Self::Attributes(count) => count.name(),
            Self::Pmi(count) => count.name(),
            Self::Other => "",
        }
    }

    /// The one of `kinds` an item named `name` states, whatever its case and the spaces around
    /// it.
    pub(super) fn of(name: &str, kinds: &[Self]) -> Option<Self> {
        let name = name.trim();
        kinds
            .iter()
            .copied()
            .find(|k| name.eq_ignore_ascii_case(k.item()))
    }

    /// How a message names it.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Volume => "volume",
            Self::Area => "surface area",
            Self::WettedArea => "outer surface area",
            Self::SheetArea => "sheet area",
            Self::Centre => "centre",
            Self::SheetCentre => "sheet centre",
            Self::Length => "length",
            Self::BoundingBox => "bounding box",
            Self::Children => "number of children",
            Self::NotionalCentre => "notional solids centroid",
            Self::Facets => "number of facets",
            Self::MeshArea => "tessellated area",
            Self::MeshCentre => "tessellated centre",
            Self::Segments => "number of segments",
            Self::CurveLength => "tessellated curve length",
            Self::CurveCentre => "tessellated curve centre",
            Self::PointsCentre => "point set centre",
            Self::MeshBox => "tessellated bounding box",
            Self::Attributes(count) => count.words(),
            Self::Pmi(count) => count.name(),
            Self::Other => "value",
        }
    }

    /// Whether the items that state it are points.
    pub(super) const fn is_point(self) -> bool {
        matches!(
            self,
            Self::Centre
                | Self::SheetCentre
                | Self::NotionalCentre
                | Self::BoundingBox
                | Self::MeshCentre
                | Self::CurveCentre
                | Self::PointsCentre
                | Self::MeshBox
        )
    }

    /// Whether two such points state it together.
    pub(super) const fn is_box(self) -> bool {
        matches!(self, Self::BoundingBox | Self::MeshBox)
    }

    /// Whether it is a count.
    pub(super) const fn is_count(self) -> bool {
        matches!(self, Self::Children | Self::Facets | Self::Segments)
    }

    /// The unit its values are given in here.
    const fn unit(self) -> &'static str {
        match self {
            Self::Volume => " mm³",
            Self::Area | Self::WettedArea | Self::SheetArea | Self::MeshArea => " mm²",
            Self::Centre
            | Self::SheetCentre
            | Self::NotionalCentre
            | Self::MeshCentre
            | Self::CurveCentre
            | Self::PointsCentre
            | Self::Length
            | Self::CurveLength
            | Self::BoundingBox
            | Self::MeshBox => " mm",
            Self::Children
            | Self::Facets
            | Self::Segments
            | Self::Attributes(_)
            | Self::Pmi(_)
            | Self::Other => "",
        }
    }
}

/// A value, in millimetres where it has a unit.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Value {
    /// A volume (mm³), an area (mm²) or a length (mm).
    Number(f64),
    /// A point (mm).
    Point([f64; 3]),
    /// A count.
    Count(u64),
    /// A box, by its least and its greatest corner (mm).
    Box([[f64; 3]; 2]),
}

impl Value {
    /// Whether it is a number, or all its coordinates are.
    pub(super) fn is_finite(self) -> bool {
        match self {
            Self::Number(x) => x.is_finite(),
            Self::Point(p) => p.iter().all(|x| x.is_finite()),
            Self::Box(corners) => corners.iter().flatten().all(|x| x.is_finite()),
            Self::Count(_) => true,
        }
    }

    /// How far apart two values are: the distance of two points, the difference of two numbers,
    /// the larger of the distances between two boxes' corners. `None` for values of two forms.
    #[must_use]
    pub fn distance(self, other: Self) -> Option<f64> {
        match (self, other) {
            (Self::Number(a), Self::Number(b)) => Some((a - b).abs()),
            (Self::Point(a), Self::Point(b)) => Some(apart(a, b)),
            (Self::Box([a, b]), Self::Box([c, d])) => {
                let (low, high) = (apart(a, c), apart(b, d));
                // `max` passes over one that is no number.
                let none = low.is_nan() || high.is_nan();
                Some(if none { f64::NAN } else { low.max(high) })
            }
            #[allow(clippy::cast_precision_loss)] // a count past 2^53 is told to some digits
            (Self::Count(a), Self::Count(b)) => Some(a.abs_diff(b) as f64),
            _ => None,
        }
    }
}

impl fmt::Display for Value {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Number(x) => write!(f, "{x:.6}"),
            Self::Point([x, y, z]) => write!(f, "({x:.4}, {y:.4}, {z:.4})"),
            Self::Box([a, b]) => write!(f, "{} to {}", Self::Point(*a), Self::Point(*b)),
            Self::Count(n) => write!(f, "{n}"),
        }
    }
}

/// Why a value was not checked.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Why {
    /// The file gives it in a unit whose size this reader does not know, or in none.
    Unit {
        /// The unit (entity id; [`unit_name`](super::unit_name) has its name): the measure's own,
        /// or for a point the representation context, which has no single length unit or one of
        /// no stated size. `None`: the file names no unit.
        unit: Option<u64>,
    },
    /// What the file writes there is not a value of this kind: another measure, no number, one
    /// that is not finite, a reference to nothing, or for a representation something in its list of
    /// items that is no reference.
    Unreadable {
        /// The entity that does not read.
        entity: u64,
    },
    /// This crate does not compare values of the name the file's item has.
    Unsupported,
    /// It is a value of nothing this crate compares values of ([`On::Other`]).
    NotOfAPart,
    /// The caller read no part of this definition, or gave no placements
    /// ([`Found::placed_by`](super::Found::placed_by)) to find the assembly or the occurrence in.
    NotRead,
    /// It is a volume, an area or a centre of an assembly: whether the file means all it places
    /// or its own bodies alone is not said.
    Assembly,
    /// The file gives no place for the part, or one that cannot be read.
    Unplaced {
        /// The occurrence that places it (entity id).
        occurrence: u64,
    },
    /// The part is placed by a map that does not scale every direction alike, so its area there
    /// does not follow from its own.
    Stretched {
        /// The occurrence that places it (entity id).
        occurrence: u64,
    },
    /// The digits the file writes the axes of its places with leave open whether the centre, or the
    /// bounding box, is right.
    /// It is over its limit, and by no more than they, and the rounding of the axes, may move it. That
    /// is the most they can; whether they do is known only of bodies that all stand in one place
    /// with rounded axes. So it is said of a centre behind several such places, of a notional
    /// solids centroid, where they allow more than what is placed is large, and where no directions
    /// are found that are written with the same digits and take the centre there. A place is that of an
    /// occurrence, of a mapped item, or of a tessellated item that has one of its own. A bounding box
    /// does not show how what is in it was turned, so it is said of any that they may explain. A value
    /// within its limit matches whatever the digits, and one that they cannot explain differs.
    FewDigits,
    /// The part is no assembly: it places nothing to have a notional solids centroid of.
    NoChildren,
    /// The file states it of an item no such value is compared for: one that is no body of the
    /// part, no face and no edge, or a volume of a face.
    Item {
        /// The item (entity id).
        item: u64,
    },
    /// The file states it of an aspect of the part that names no item.
    NoItem,
    /// The caller gave no size of the item ([`Found::sizes`](super::Found::sizes)).
    ItemUnmeasured {
        /// The face or edge (entity id).
        item: u64,
    },
    /// The caller gave no boxes of the bodies ([`Found::boxed`](super::Found::boxed)).
    NoBoxes,
    /// The caller gave no meshes ([`Found::meshes`](super::Found::meshes)).
    NoMeshes,
    /// The caller gave no user attributes ([`Found::attributes`](super::Found::attributes)).
    NoAttributes,
    /// The number is not the one found, and attributes the file may count another way make up
    /// for it: on a part it does not say, on items of several kinds or of none, on a geometric
    /// set the writing program keeps for itself, a material or a note written as an attribute, a
    /// whole number in a form that older files have for real numbers too, one the file gives
    /// twice, or one it has in several groups. Or one that may itself be a group's number of
    /// attributes: then also of the number it is, and where the number is the one found. Only those of the same part, or of a part the file
    /// does not say, are taken into account, each for the numbers it may be in.
    Attribute {
        /// The first such attribute ([`Attribute::entity`](crate::attributes::Attribute::entity)).
        entity: u64,
    },
    /// The caller gave no PMI ([`Found::pmi`](super::Found::pmi)).
    NoPmi,
    /// A tessellated item it is of did not read as a mesh, is not one a representation of a
    /// shape lists, or has no place in the part; or a mapped item that may have one was left out.
    Mesh {
        /// The item (entity id).
        item: u64,
    },
    /// The part has several alternative shapes with something the value could be of, and none in
    /// its main shape: which the file means is not said.
    Alternatives,
    /// A mapped item of the part's shape that may copy a body was left out
    /// ([`ProductTree::lacking`](crate::ProductTree::lacking)), so those read may not be all: it
    /// did not read, has no finite place or is too deep.
    LeftOut {
        /// The first such item (entity id).
        item: u64,
    },
    /// The value is not that of the bodies read, and the shape of the part, or of one it places,
    /// lists an item that is not in the file: that may be the body it lacks.
    Dangling {
        /// The first such item (entity id).
        item: u64,
    },
    /// The assembly places something that is not in the product tree, so what is there is not all
    /// it places.
    UseLeftOut {
        /// The first such occurrence (entity id).
        occurrence: u64,
        /// Why it is not there.
        why: UseFault,
    },
    /// The part's bodies of the kind the value is of (solids, or surface models) do not allow it.
    Bodies {
        /// What is wrong with them.
        why: Unchecked,
        /// The first body item at fault (entity id).
        item: u64,
    },
    /// The part has no body of the kind the value is of (a solid, or a surface model).
    NoBodies,
    /// The bodies have no volume (or area) to have a centre of.
    NoSize,
    /// What it is compared with, or how far the two are apart, is more than a number holds.
    TooLarge,
    /// It is so near its limit, or stands so far out, that rounding could decide whether it is
    /// right.
    Uncertain,
    /// The import does not have all that a part places (an assembly nested too deep is cut, and of
    /// a usage with a quantity one is placed), and the value depends on it.
    Incomplete {
        /// The part's definition (entity id).
        definition: u64,
    },
    /// The value is stated as the solids' area and is that of the solids and the sheets together,
    /// as files this crate wrote before it stated the two apart have it.
    AreaOfBoth,
    /// The value is of the outer shells alone, and a body has an inner one: only the area of all
    /// the shells is measured.
    InnerShells,
    /// The value is the centre of the surface models' area, and one of them came in as a closed
    /// solid, of which the centre of the volume is measured.
    CentreOfVolume,
    /// The file's validation properties list more items than it has entities, several times over,
    /// or its parts have more representations, items, bodies or meshes than are placed or measured,
    /// or more groups of attributes than are counted: the rest is not read.
    TooMany,
}

impl fmt::Display for Why {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unit { unit: None } => f.write_str("the file gives it no unit"),
            Self::Unit { unit: Some(unit) } => {
                write!(f, "the size of its unit #{unit} is not known")
            }
            Self::Unreadable { entity } => write!(f, "#{entity} does not read as one"),
            Self::Unsupported => f.write_str("scx does not compare values of that name"),
            Self::NotOfAPart => f.write_str("it is not a value of a part"),
            Self::NotRead => f.write_str("the part was not read"),
            Self::Assembly => f.write_str("it is a total over an assembly"),
            Self::Unplaced { occurrence } => write!(f, "#{occurrence} gives its part no place"),
            Self::Stretched { occurrence } => write!(f, "#{occurrence} stretches its part"),
            Self::FewDigits => {
                f.write_str("the axes of its placements are written with too few digits")
            }
            Self::NoChildren => f.write_str("the part is no assembly"),
            Self::Item { item } => write!(f, "scx does not compare one of #{item}"),
            Self::NoBoxes => f.write_str("the bodies' boxes were not given"),
            Self::NoMeshes => f.write_str("the tessellated shapes were not given"),
            Self::NoAttributes => f.write_str("the user attributes were not given"),
            Self::Attribute { entity } => {
                write!(f, "the file may count attribute #{entity} another way")
            }
            Self::NoPmi => f.write_str("the PMI was not given"),
            Self::Mesh { item } => write!(f, "its tessellated shape #{item} was not read"),
            Self::LeftOut { item } => write!(f, "mapped item #{item} was left out of the part"),
            Self::Alternatives => f.write_str("the part has several alternative shapes"),
            Self::NoItem => f.write_str("the file does not say which items it is of"),
            Self::ItemUnmeasured { item } => write!(f, "#{item} was not measured"),
            Self::Dangling { item } => {
                write!(
                    f,
                    "it is not that of what was read, and #{item} is not in the file"
                )
            }
            Self::UseLeftOut { occurrence, why } => {
                let why = match why {
                    UseFault::Cyclic => "it uses a part in itself",
                    UseFault::TooDeep => "it is too deep",
                    UseFault::TooMany => "the file places too many",
                };
                write!(f, "#{occurrence} below it was left out: {why}")
            }
            Self::Bodies { why, item } => {
                let why = match why {
                    Unchecked::NotImported => "was not imported",
                    Unchecked::Unmeasured => "could not be measured",
                    Unchecked::Opened => "came in as an open surface",
                };
                write!(f, "its body #{item} {why}")
            }
            Self::NoBodies => f.write_str("the part has no body it could be of"),
            Self::NoSize => f.write_str("its bodies have no size"),
            Self::TooLarge => f.write_str("it is of more than a number holds"),
            Self::Uncertain => f.write_str("rounding could decide it"),
            Self::Incomplete { definition } => {
                write!(f, "not all that #{definition} places was imported")
            }
            Self::AreaOfBoth => f.write_str("it is the area of the solids and the sheets together"),
            Self::InnerShells => f.write_str("a body has inner shells"),
            Self::CentreOfVolume => f.write_str("a surface came in as a solid"),
            Self::TooMany => f.write_str("the file lists too many"),
        }
    }
}

/// What a comparison of one value says.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Outcome {
    /// The file states it, and what was built has it, to within the limit it was compared by
    /// ([`Answer::compared`]).
    Matches,
    /// The file states it, and what was built differs.
    Differs {
        /// The file's value.
        stated: Value,
        /// What was built.
        found: Value,
    },
    /// The file states it, and it was not compared: neither a pass nor a difference.
    NotChecked {
        /// Why.
        why: Why,
    },
    /// The file does not state it.
    NotStated,
}

/// What the comparison says of one value.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Answer {
    /// What the value is of.
    pub on: On,
    /// The name of that, trimmed (empty: it has none, or was not read).
    pub name: Arc<str>,
    /// Which value.
    pub kind: Kind,
    /// The `PROPERTY_DEFINITION` that states it (entity id); `None` where none does.
    pub property: Option<u64>,
    /// The `REPRESENTATION` it is stated in (entity id), whose context gives a point its unit;
    /// `None` where none does.
    pub representation: Option<u64>,
    /// The item that states it (entity id); `None` where none does.
    pub item: Option<u64>,
    /// What the comparison says.
    pub outcome: Outcome,
    /// How far apart the file's value and what was built are, and how far they may be: a value
    /// that [`Matches`](Outcome::Matches) was compared to within that and no closer. `None` for a
    /// count, which has to be the same, and where nothing was compared.
    pub compared: Option<Compared>,
}

/// How near two values were compared, in the value's own unit (mm³, mm² or mm).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Compared {
    /// How far apart they are ([`Value::distance`]).
    pub off: f64,
    /// How far they may be ([`Limits`](super::Limits)); no number where the caller's limit is
    /// none or below 0.
    pub limit: f64,
}

impl fmt::Display for Answer {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.on, &*self.name) {
            (On::Part(_), "") => f.write_str("a part")?,
            (On::Part(_), name) => write!(f, "part '{name}'")?,
            (On::Occurrence(_), "") => f.write_str("a placed part")?,
            (On::Occurrence(_), name) => write!(f, "placed part '{name}'")?,
            (On::Aspect(id), "") => write!(f, "shape aspect #{id}")?,
            (On::Aspect(id), name) => write!(f, "shape aspect #{id} '{name}'")?,
            (On::Group(id), "") => write!(f, "attribute group #{id}")?,
            (On::Group(_), name) => write!(f, "attribute group '{name}'")?,
            (On::Other(Some(id)), _) => write!(f, "#{id}")?,
            (On::Other(None), _) => f.write_str("the file")?,
        }
        let (what, unit) = (self.kind.name(), self.kind.unit());
        match self.outcome {
            Outcome::Matches => match self.compared {
                None => write!(f, ": its {what} is as the file states"),
                Some(Compared { off, limit }) => write!(
                    f,
                    ": its {what} is as the file states, compared to within {limit:.6}{unit} ({off:.6}{unit} off)"
                ),
            },
            Outcome::NotStated => write!(f, ": the file does not state its {what}"),
            Outcome::NotChecked { why } => {
                write!(f, ": its {what}")?;
                if let (Kind::Other, Some(item)) = (self.kind, self.item) {
                    write!(f, " #{item}")?;
                }
                write!(f, " the file states was not checked: {why}")
            }
            Outcome::Differs { stated, found } => {
                write!(
                    f,
                    ": the file states its {what} as {stated}{unit}; it imported as {found}{unit}"
                )?;
                match (stated, stated.distance(found)) {
                    (Value::Number(s), Some(d)) if s != 0.0 => {
                        write!(f, " ({:.3}% off)", 100.0 * d / s.abs())
                    }
                    (Value::Point(_) | Value::Box(_), Some(d)) => write!(f, ", {d:.4} mm away"),
                    _ => Ok(()),
                }
            }
        }
    }
}

/// What a comparison with a file's validation properties says ([`compare`](super::compare)).
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Report {
    /// An answer for each value the file states, in the file's order (the geometric ones, those of
    /// assemblies, those of tessellated shapes, the numbers of user attributes, then those of
    /// PMI), then one
    /// ([`Outcome::NotStated`]) for each value the practice asks every file to state and this
    /// one does not.
    pub answers: Vec<Answer>,
}

impl Report {
    /// The outcome for the whole file: the first that [`Differs`](Outcome::Differs); with none,
    /// the first [`NotChecked`](Outcome::NotChecked); with none of those,
    /// [`Matches`](Outcome::Matches) if the file states a value at all, and
    /// [`NotStated`](Outcome::NotStated) if it states none. So `Matches` says that every value
    /// the file states was checked and is right, and not that it states all it should: the
    /// answers that are `NotStated` say what is missing.
    #[must_use]
    pub fn outcome(&self) -> Outcome {
        let first = |is: fn(&Outcome) -> bool| self.answers.iter().map(|a| a.outcome).find(is);
        first(|o| matches!(o, Outcome::Differs { .. }))
            .or_else(|| first(|o| matches!(o, Outcome::NotChecked { .. })))
            .or_else(|| first(|o| matches!(o, Outcome::Matches)))
            .unwrap_or(Outcome::NotStated)
    }
}
