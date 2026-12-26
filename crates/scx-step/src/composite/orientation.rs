// Written for solidcorex. Apache-2.0.
//! The basis directions ply angles are measured from (the practice's section 3.1.2.2).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_num::vector3d::Vec3;
use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::part42::geom::Placement;

use super::UnreadKind;
use super::graph::{Graph, items, representation, text};
use super::shape::{Geometry, Links, Outline, Unsaid};
use super::unit::{NoValue, angle, boolean, named, one_of};

/// A fibre angle of a ply and the basis it is measured from.
#[derive(Clone, Debug, PartialEq)]
pub struct Orientation {
    /// The `PLY_ANGLE_REPRESENTATION` (entity id).
    pub entity: u64,
    /// The angle's name, such as `45`; empty: none.
    pub name: String,
    /// The angle as stated (radians), right-handed about the direction from the base surface to
    /// the topmost ply.
    pub angle: f64,
    /// The basis (an index into [`Composites::rosettes`](super::Composites::rosettes)); `None`
    /// where the file gives none.
    pub rosette: Option<usize>,
}

/// A basis direction, commonly called a rosette (`REINFORCEMENT_ORIENTATION_BASIS`).
#[derive(Clone, Debug, PartialEq)]
pub struct Rosette {
    /// The basis (entity id).
    pub entity: u64,
    /// Its item's name, or its own where that is blank.
    pub name: String,
    /// The direction.
    pub basis: Basis,
    /// Its representation stands in another by a transformation, which is not applied: the
    /// direction is in its own coordinates, not the part's.
    pub transformed: bool,
}

/// Where the fibres of a ply of 0° run. In every kind the 33 direction is the normal of the
/// base surface at the point, from it towards the topmost ply, and a ply's angle turns the 11
/// direction about it.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Basis {
    /// `CARTESIAN_11`: along the placement's X, whose Z is the 33 direction.
    Placement(Placement),
    /// `CURVE_11`: along the curve's tangent.
    Curve {
        /// The curve.
        curve: Arc<Outline>,
        /// An angle added to every ply's (`fiber_11_offset`, radians); 0 where none is stated.
        offset: f64,
        /// The tangent is taken against the curve's sense.
        reverse: bool,
    },
    /// `CYLINDRICAL_11`: along the cylinder's surface in a plane through its centre line. The
    /// curve is that intersection.
    Cylinder(Arc<Outline>),
    /// `POLAR_11`: outwards from the placement's origin.
    Radial(Placement),
    /// A basis that is not read: [`Composites::unread`](super::Composites::unread) says what it
    /// is.
    Unread,
}

impl Rosette {
    /// The direction (a unit vector) the fibres of a ply at `angle` run, where it is the same at
    /// every point: for [`Basis::Placement`] with usable directions. `None` for the others, and
    /// for one that is [`transformed`](Self::transformed).
    #[must_use]
    pub fn fibre(&self, angle: f64) -> Option<Vec3> {
        let Basis::Placement(p) = &self.basis else {
            return None;
        };
        if self.transformed {
            return None;
        }
        let turned = crate::geom::frame(p)?.turned(angle)?;
        Some(turned.x().as_vec())
    }
}

/// The offset and sense of each `CURVE_11` read, or why there are none: bases can share one.
pub(super) struct Guides {
    read: BTreeMap<u64, Result<(f64, bool), UnreadKind>>,
    /// How many items of the representations that list curves may still be looked at.
    left: Links,
    /// The offsets and senses found (entity ids).
    pub used: BTreeSet<u64>,
}

impl Guides {
    pub fn new() -> Self {
        Self {
            read: BTreeMap::new(),
            left: Links(super::MAX_LINKS),
            used: BTreeSet::new(),
        }
    }
}

fn unread_basis(id: u64, name: String, transformed: bool) -> Rosette {
    Rosette {
        entity: id,
        name,
        basis: Basis::Unread,
        transformed,
    }
}

/// The basis `#id`; what of it is not read goes to `unread`.
pub(super) fn rosette(
    ex: &Exchange,
    graph: &Graph<'_>,
    geometry: &mut Geometry<'_>,
    guides: &mut Guides,
    id: u64,
    unread: &mut Unsaid,
) -> Option<Rosette> {
    let e = ex
        .get(id)
        .filter(|e| e.has("REINFORCEMENT_ORIENTATION_BASIS"))?;
    let p = representation(e)?;
    unread.takes(id);
    let transformed = graph.moved.contains(&id);
    if transformed {
        unread.say(id, UnreadKind::Transformed);
    }
    let context = p.get(2).and_then(Param::as_ref_id);
    // The schema has one item; the practice's figure 18 lists a curve's offset and sense beside
    // it.
    let mut listed = items(e).filter_map(|i| {
        let e = ex.get(i)?;
        let kind = BASES.iter().find(|k| e.has(k.0))?;
        Some((i, e, kind.1))
    });
    let item = listed.next();
    let several = listed.any(|(i, ..)| item.is_some_and(|first| first.0 != i));
    if let Some((i, ..)) = item.filter(|_| !several) {
        unread.takes(i);
    }
    let mut say = |entity, what| {
        unread.say(entity, what);
        Basis::Unread
    };
    let basis = match item {
        None => say(id, UnreadKind::OtherBasis),
        Some(_) if several => say(id, UnreadKind::SeveralBases),
        Some((_, _, Kind::PointArray)) => say(id, UnreadKind::PointArray),
        Some((_, _, Kind::UserDefined)) => say(id, UnreadKind::UserDefined),
        Some((i, e, kind)) => {
            let read = match kind {
                _ if geometry.dry && !matches!(kind, Kind::Curve) => Ok(Basis::Unread),
                Kind::Cartesian => geometry.placement(context, i).map(Basis::Placement),
                Kind::Polar => geometry.placement(context, i).map(Basis::Radial),
                Kind::Curve => {
                    let guide = guides.read.entry(i).or_insert_with(|| {
                        of_curve(ex, graph, i, e, &mut guides.left, &mut guides.used)
                    });
                    let (offset, reverse) = match guide {
                        Ok(g) => *g,
                        Err(what) => {
                            say(id, what.clone());
                            let name = geometry.copied(id, item_name(e));
                            return Some(unread_basis(id, name, transformed));
                        }
                    };
                    if geometry.dry {
                        Ok(Basis::Unread)
                    } else {
                        geometry.outline(context, i).map(|curve| Basis::Curve {
                            curve,
                            offset,
                            reverse,
                        })
                    }
                }
                _ => geometry.outline(context, i).map(Basis::Cylinder),
            };
            read.unwrap_or_else(|e| say(id, UnreadKind::of(e)))
        }
    };
    let name = item
        .filter(|_| !several)
        .map(|(_, e, _)| item_name(e))
        .filter(|n| !n.is_empty())
        .unwrap_or_else(|| text(p, 0));
    Some(Rosette {
        entity: id,
        name: geometry.copied(id, name),
        basis,
        transformed,
    })
}

/// The names of a curve's offset, the practice's first, and of its sense, as [`named`] gives them.
const OFFSET: [&str; 3] = ["fiber 11 offset", "fiber offset", "offset"];
const REVERSE: [&str; 1] = ["reverse"];

#[derive(Clone, Copy)]
enum Kind {
    Cartesian,
    Curve,
    Cylindrical,
    Polar,
    PointArray,
    UserDefined,
}

/// The members of the schema's `basis_11_direction_member`.
const BASES: [(&str, Kind); 6] = [
    ("CARTESIAN_11", Kind::Cartesian),
    ("CURVE_11", Kind::Curve),
    ("CYLINDRICAL_11", Kind::Cylindrical),
    ("POLAR_11", Kind::Polar),
    ("POINT_ARRAY", Kind::PointArray),
    ("USER_DEFINED_11", Kind::UserDefined),
];

/// The name of a representation item.
pub(super) fn item_name(e: &Instance) -> &str {
    if e.is_complex() {
        e.record("REPRESENTATION_ITEM").map_or("", |p| text(p, 0))
    } else {
        text(e.params(), 0)
    }
}

/// The offset (radians) and sense of the `CURVE_11` `#id`: its own measure (the practice's
/// example) and the plane angle and boolean of a representation that lists it (its figure 18).
/// One listed is the one named so, else one of no name; it and the curve's own have to agree. One
/// of another name is another value, a shape's that has the curve too, but in a basis it is not
/// known what it says.
fn of_curve(
    ex: &Exchange,
    graph: &Graph<'_>,
    id: u64,
    e: &Instance,
    left: &mut Links,
    used: &mut BTreeSet<u64>,
) -> Result<(f64, bool), UnreadKind> {
    let (mut offsets, mut senses) = (Vec::new(), Vec::new());
    let mut unknown = false;
    for rep in graph.curve_11.get(&id).map_or(&[][..], Vec::as_slice) {
        let rep = ex.get(*rep);
        let of_basis = rep.is_some_and(|e| e.has("REINFORCEMENT_ORIENTATION_BASIS"));
        let mut met = BTreeSet::new();
        for item in rep.into_iter().flat_map(items) {
            if !left.one() {
                return Err(UnreadKind::TooMany);
            }
            if !met.insert(item) {
                continue;
            }
            // The measure another basis is a subtype of is its own.
            let other = |e: &&Instance| !BASES.iter().any(|b| e.has(b.0));
            let Some(e) = ex.get(item).filter(other) else {
                continue;
            };
            let name = named(e);
            let is = |own: &[&str]| name.is_empty() || own.contains(&name.as_str());
            if let Some(a) = angle(ex, e) {
                if is(&OFFSET) {
                    offsets.push((name, a));
                    used.insert(item);
                } else {
                    unknown |= of_basis;
                }
            } else if let Some(b) = boolean(e) {
                if is(&REVERSE) {
                    senses.push((name, b));
                    used.insert(item);
                } else {
                    unknown |= of_basis;
                }
            }
        }
    }
    let offset = match (angle(ex, e), one_of(&offsets, "offset")) {
        (Some(own), Some(listed)) if own != listed => Err(NoValue),
        (own, listed) => own.or(listed).unwrap_or(Ok(0.0)),
    };
    let sense = one_of(&senses, "reverse").unwrap_or(Ok(false));
    match (offset, sense) {
        (Ok(offset), Ok(reverse)) if !unknown => Ok((offset, reverse)),
        _ => Err(UnreadKind::CurveOffset),
    }
}
