// Written for solidcorex. Apache-2.0.
//! The values a file states of some of a part's geometry: bodies, shells, faces and edges (the
//! CAx-IF practice for geometric and assembly validation properties 4.6, section 4.5).
//!
//! Such a value is a `geometric validation property` on a `SHAPE_ASPECT` of the part, and the
//! aspect names the geometry it is of in one of two ways, both read:
//! - a `GEOMETRIC_ITEM_SPECIFIC_USAGE` of one item, or an `ITEM_IDENTIFIED_REPRESENTATION_USAGE`
//!   of several;
//! - a `PROPERTY_DEFINITION` on the aspect with a `SHAPE_DEFINITION_REPRESENTATION` that lists
//!   them.
//!
//! A value of several items is their total. Bodies are the caller's, as a part's are. The areas
//! of faces and the lengths of edges come from [`measure_items`], which integrates those the
//! file states a value of and no other.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{EdgeId, FaceId};
use scx_mass::{Estimate, MassError, RelAccuracy, edge_length, face_area};
use scx_p21::Exchange;
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::product::representation_params;

use super::outcome::Why;
use super::{NAME, Walk, properties};
use crate::Built;
use crate::tessellated::{is_item, is_scan};

/// The kinds of item that are a body of a part.
const BODIES: [&str; 5] = [
    "MANIFOLD_SOLID_BREP",
    "BREP_WITH_VOIDS",
    "FACETED_BREP",
    "SHELL_BASED_SURFACE_MODEL",
    "FACE_BASED_SURFACE_MODEL",
];

/// Whether `#id` is an aspect of a part's shape.
pub(super) fn is_aspect(ex: &Exchange, id: u64) -> bool {
    ex.get(id).is_some_and(|e| e.has("SHAPE_ASPECT"))
}

/// The shape aspect `#id` is of (entity id).
pub(super) fn shape(ex: &Exchange, id: u64) -> Option<u64> {
    ex.get(id)?.record("SHAPE_ASPECT")?.get(2)?.as_ref_id()
}

/// The name of aspect `#id`; `None` for anything else.
pub(super) fn name(ex: &Exchange, id: u64) -> Option<&str> {
    ex.get(id)?.record("SHAPE_ASPECT")?.first()?.as_str()
}

/// The shells surface model `#id` lists; none for anything else. `Err`: its list does not read.
pub(super) fn shells(ex: &Exchange, id: u64) -> Result<&[Param], Why> {
    let model = ex.get(id).and_then(|e| {
        let own = ["SHELL_BASED_SURFACE_MODEL", "FACE_BASED_SURFACE_MODEL"]
            .into_iter()
            .find_map(|n| e.record(n))?;
        Some(own.get(usize::from(!e.is_complex())))
    });
    match model {
        Some(list) => list
            .and_then(Param::as_list)
            .ok_or(Why::Unreadable { entity: id }),
        None => Ok(&[]),
    }
}

/// The faces shell `e` lists, `None` for anything else. `Err`: its list does not read.
fn faces(e: &Instance, id: u64) -> Option<Result<&[Param], Why>> {
    let shell = ["OPEN_SHELL", "CLOSED_SHELL"]
        .into_iter()
        .find_map(|n| e.record(n))?;
    // A complex shell has them in the set of faces it is.
    let list = if e.is_complex() {
        e.record("CONNECTED_FACE_SET").and_then(<[Param]>::first)
    } else {
        shell.get(1)
    };
    let why = Why::Unreadable { entity: id };
    Some(list.and_then(Param::as_list).ok_or(why))
}

/// The kinds of item that are a face.
const FACES: [&str; 2] = ["ADVANCED_FACE", "FACE_SURFACE"];

/// The face `item` of shell `#shell` is, or that the oriented face it is turns. `Err`: it is
/// something else, whose size would be no area.
fn face(ex: &Exchange, shell: u64, item: &Param) -> Result<u64, Why> {
    let id = item.as_ref_id().ok_or(Why::Unreadable { entity: shell })?;
    // A simple one has a name and the bounds it derives before it.
    let turned = |e: &Instance| {
        e.record("ORIENTED_FACE")?
            .get(if e.is_complex() { 0 } else { 2 })?
            .as_ref_id()
    };
    let id = ex.get(id).and_then(turned).unwrap_or(id);
    let is_face = (ex.get(id)).is_some_and(|e| FACES.iter().any(|kind| e.has(kind)));
    is_face.then_some(id).ok_or(Why::Item { item: id })
}

/// What an aspect names, all of one kind.
#[derive(Clone, Debug)]
pub(super) enum Group {
    /// Bodies (entity ids).
    Bodies(BTreeSet<u64>),
    /// Faces, those of the shells it names among them.
    Faces(BTreeSet<u64>),
    /// Edges.
    Edges(BTreeSet<u64>),
    /// Tessellated items.
    Meshes(BTreeSet<u64>),
}

/// What the aspects of a file name: the parameters that hold the items, not yet looked at; `None`
/// for one the file does not have where it says there is one.
pub(super) struct Aspects<'e>(BTreeMap<u64, Vec<Option<&'e Param>>>);

impl<'e> Aspects<'e> {
    pub(super) fn new(ex: &'e Exchange) -> Self {
        let mut out: BTreeMap<u64, Vec<Option<&Param>>> = BTreeMap::new();
        for (_, e) in ex.instances() {
            // What a drawing or a requirement links to an aspect is none of its geometry; a
            // complex instance of such a link has the record of a usage all the same.
            let links = |r: &Record| r.name.ends_with("_ITEM_ASSOCIATION");
            if e.records().iter().any(links) {
                continue;
            }
            // A complex instance has what it takes from another entity in that one's record.
            let (usages, link): (&[&str], _) = if e.is_complex() {
                (
                    &["ITEM_IDENTIFIED_REPRESENTATION_USAGE"],
                    "PROPERTY_DEFINITION_REPRESENTATION",
                )
            } else {
                (
                    &[
                        "GEOMETRIC_ITEM_SPECIFIC_USAGE",
                        "ITEM_IDENTIFIED_REPRESENTATION_USAGE",
                    ],
                    "SHAPE_DEFINITION_REPRESENTATION",
                )
            };
            let usage = usages.iter().find_map(|n| e.record(n));
            let shape = e.has("SHAPE_DEFINITION_REPRESENTATION");
            let named = if let Some(usage) = usage {
                // A set of items is a `SET_REPRESENTATION_ITEM`, a defined type.
                let items = usage.get(4).map(|items| match items {
                    Param::Typed { value, .. } => &**value,
                    items => items,
                });
                usage
                    .get(2)
                    .and_then(Param::as_ref_id)
                    .map(|of| (of, items))
            } else if let Some(link) = e.record(link).filter(|_| shape) {
                let of = link
                    .first()
                    .and_then(|p| ex.get(p.as_ref_id()?))
                    .and_then(|p| p.record("PROPERTY_DEFINITION")?.get(2)?.as_ref_id());
                let items = link
                    .get(1)
                    .and_then(|r| representation_params(ex.get(r.as_ref_id()?)?)?.get(1));
                of.filter(|&of| is_aspect(ex, of)).map(|of| (of, items))
            } else {
                None
            };
            if let Some((aspect, items)) = named {
                out.entry(aspect).or_default().push(items);
            }
        }
        Self(out)
    }

    /// What aspect `#aspect` names; `Err`: nothing, or something no value is compared for.
    pub(super) fn group(&self, ex: &Exchange, aspect: u64, walk: &mut Walk) -> Result<Group, Why> {
        let (mut bodies, mut faces, mut edges, mut meshes) = (
            BTreeSet::new(),
            BTreeSet::new(),
            BTreeSet::new(),
            BTreeSet::new(),
        );
        let named = self.0.get(&aspect).map_or(&[][..], Vec::as_slice);
        for items in named {
            // The total of what does read would not be the value, here and below.
            let items = items.ok_or(Why::Unreadable { entity: aspect })?;
            let list = items
                .as_list()
                .unwrap_or_else(|| std::slice::from_ref(items));
            for item in list {
                if !walk.step() {
                    return Err(Why::TooMany);
                }
                let id = item.as_ref_id().ok_or(Why::Unreadable { entity: aspect })?;
                let e = ex.get(id).ok_or(Why::Item { item: id })?;
                let any = |kinds: &[&str]| kinds.iter().any(|k| e.has(k));
                if any(&BODIES) {
                    bodies.insert(id);
                } else if any(&FACES) {
                    faces.insert(id);
                } else if any(&["EDGE_CURVE"]) {
                    edges.insert(id);
                } else if is_item(e) && !is_scan(e) {
                    meshes.insert(id);
                } else if let Some(list) = self::faces(e, id) {
                    for item in list? {
                        if !walk.step() {
                            return Err(Why::TooMany);
                        }
                        faces.insert(face(ex, id, item)?);
                    }
                } else if !any(&["AXIS2_PLACEMENT_3D"]) {
                    // The origin a representation lists beside its items is none of them.
                    return Err(Why::Item { item: id });
                }
            }
        }
        // The first of each kind; one kind alone is a group.
        let first = |s: &BTreeSet<u64>| s.first().copied();
        match (first(&bodies), first(&faces), first(&edges), first(&meshes)) {
            (Some(_), None, None, None) => Ok(Group::Bodies(bodies)),
            (None, Some(_), None, None) => Ok(Group::Faces(faces)),
            (None, None, Some(_), None) => Ok(Group::Edges(edges)),
            (None, None, None, Some(_)) => Ok(Group::Meshes(meshes)),
            (None, None, None, None) => Err(Why::NoItem),
            (_, _, _, Some(item)) | (_, _, Some(item), None) | (_, Some(item), None, None) => {
                Err(Why::Item { item })
            }
        }
    }
}

/// The areas (mm²) of the faces and the lengths (mm) of the edges of `built` that `ex` states a
/// value of, by entity id: what [`Found::sizes`](super::Found::sizes) wants. `accuracy` is what
/// the integrals are asked for; a face or an edge they fail for, or whose estimate is past it,
/// is left out, and [`compare`](super::compare) says of its value that it was not checked.
///
/// A face or an edge of several bodies is measured in the first. An edge that several edges of
/// one body stand for (its faces were built apart and not all joined) is left out: whether they
/// are its pieces or its copies is not known here.
///
/// # Errors
///
/// [`MassError::Cancelled`] when the stop flag is set.
pub fn measure_items(
    ex: &Exchange,
    built: &[Built],
    accuracy: RelAccuracy,
    cx: &mut Cx<'_>,
) -> Result<BTreeMap<u64, f64>, MassError> {
    let mut out = BTreeMap::new();
    let (mut faces, mut edges) = (BTreeSet::new(), BTreeSet::new());
    let mut aspects = None;
    let mut walk = Walk::new(ex);
    let mut seen = BTreeSet::new();
    for of in properties(ex, NAME).iter().filter_map(|p| p.of) {
        if !is_aspect(ex, of) || !seen.insert(of) {
            continue;
        }
        let aspects = aspects.get_or_insert_with(|| Aspects::new(ex));
        match aspects.group(ex, of, &mut walk) {
            Ok(Group::Faces(more)) => faces.extend(more),
            Ok(Group::Edges(more)) => edges.extend(more),
            Ok(Group::Bodies(_) | Group::Meshes(_)) | Err(_) => {}
        }
    }
    if faces.is_empty() && edges.is_empty() {
        return Ok(out);
    }
    for b in built {
        let mut budget = cx.budget();
        let mut own_faces: BTreeMap<u64, BTreeSet<FaceId>> = BTreeMap::new();
        for (id, face) in b.faces.iter().filter(|(id, _)| faces.contains(id)) {
            own_faces.entry(*id).or_default().insert(*face);
        }
        let mut own_edges: BTreeMap<u64, BTreeSet<EdgeId>> = BTreeMap::new();
        for (id, edge) in b.edges.iter().filter(|(id, _)| edges.contains(id)) {
            own_edges.entry(*id).or_default().insert(*edge);
        }
        for (id, pieces) in own_faces {
            if out.contains_key(&id) {
                continue;
            }
            let mut area = Some(0.0);
            for face in pieces {
                let Some(face) = b.body.face(face) else {
                    area = None;
                    continue;
                };
                let one = face_area(face, accuracy, cx.scratch, &mut budget, cx.stop);
                area = area.zip(read(one, accuracy)?).map(|(a, b)| a + b);
            }
            out.extend(area.map(|a| (id, a)));
        }
        for (id, pieces) in own_edges {
            let (Some(edge), 1) = (pieces.first(), pieces.len()) else {
                continue;
            };
            if out.contains_key(&id) {
                continue;
            }
            if let Some(edge) = b.body.edge(*edge) {
                let one = edge_length(edge, accuracy, &mut budget, cx.stop);
                out.extend(read(one, accuracy)?.map(|l| (id, l)));
            }
        }
    }
    Ok(out)
}

/// The value of an estimate that is within `accuracy`.
fn read(
    estimate: Result<Estimate, MassError>,
    accuracy: RelAccuracy,
) -> Result<Option<f64>, MassError> {
    match estimate {
        Ok(e) => Ok(within(&e, accuracy).then_some(e.value)),
        Err(MassError::Cancelled) => Err(MassError::Cancelled),
        Err(_) => Ok(None),
    }
}

/// Whether an estimate is within `accuracy` of its value. That is enough to compare it; a figure
/// the writer states has an error that is a bound besides.
pub(crate) fn within(e: &Estimate, accuracy: RelAccuracy) -> bool {
    e.value.is_finite() && e.error <= accuracy.get() * e.value.abs()
}
