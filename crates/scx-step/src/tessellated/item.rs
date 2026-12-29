// Written for solidcorex. Apache-2.0.
//! The tessellated items a file's representations list, found before any geometry is read
//! ([`ListedMesh`]), and what each is once it is read ([`ImportedMesh`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::product::representation_params;
use scx_p21::units::UnitsFault;
use scx_p21::{Exchange, Instance, Param};

use super::facets::Reader;
use super::held::Holders;
use super::pieces::Form;
use super::reads::Reads;
use super::scanner::{self, Scanner};
use super::soup::TessellatedMesh;
use super::{
    Contexts, MAX_ITEMS, MAX_LOOK_UPS, NotPart, TessellatedError, is_item, kind_name, not_parts,
};
use crate::presentation::Style;

/// What kind of tessellated item a mesh is read from.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeshKind {
    /// `TESSELLATED_SOLID`.
    Solid,
    /// `TESSELLATED_SHELL`.
    Shell,
    /// `TRIANGULATED_FACE` or `COMPLEX_TRIANGULATED_FACE`, listed on its own.
    Face,
    /// `TRIANGULATED_SURFACE_SET` or `COMPLEX_TRIANGULATED_SURFACE_SET`.
    SurfaceSet,
    /// `TESSELLATED_CURVE_SET`.
    CurveSet,
    /// `TESSELLATED_POINT_SET`.
    PointSet,
    /// `TESSELLATED_WIRE`.
    Wire,
    /// `TESSELLATED_GEOMETRIC_SET`: any of these together, each where a
    /// `REPOSITIONED_TESSELLATED_ITEM` puts it.
    Set,
    /// `POINT_CLOUD_DATASET`, alone or with normals, colours or intensities, or
    /// `POINT_CLOUD_SUPERDATASET`.
    PointCloud,
    /// `SCAN_3D_MODEL`: the point clouds of a scan together.
    Scan,
    /// A tessellated item this crate does not read: its entity type.
    Other(String),
}

impl MeshKind {
    /// Whether it is points a scanner took, and no tessellated geometry.
    pub(crate) const fn is_scanned(&self) -> bool {
        matches!(self, Self::PointCloud | Self::Scan)
    }

    /// The kind of instance `e`, a tessellated item.
    pub(super) fn of(e: &Instance) -> Self {
        match Form::of(e) {
            Form::Solid => Self::Solid,
            Form::Shell => Self::Shell,
            Form::Facets { face: true, .. } => Self::Face,
            Form::Facets { face: false, .. } => Self::SurfaceSet,
            Form::Curves => Self::CurveSet,
            Form::Points => Self::PointSet,
            Form::Wire => Self::Wire,
            Form::Set => Self::Set,
            Form::Cloud | Form::Clouds => Self::PointCloud,
            Form::Scan => Self::Scan,
            Form::Edge | Form::Vertex | Form::CubicEdge | Form::Other => Self::Other(kind_name(e)),
        }
    }
}

/// A tessellated item a representation lists, not read yet
/// ([`Imported::meshes`](crate::Imported::meshes)).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ListedMesh {
    /// The item.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// What it is.
    pub kind: MeshKind,
    /// The first representation (entity id, in id order) that lists it.
    pub representation: u64,
    /// That representation's context (entity id), if it gives one.
    pub context: Option<u64>,
    /// Millimetres per length unit of that context, as
    /// [`ReadOptions::assume_units`](crate::ReadOptions::assume_units) where it names none. A
    /// mesh has no angles, so the angle unit is not asked for.
    pub mm: Result<f64, UnitsFault>,
    /// The scanner records unique to this scan, in entity id order. Empty for other items.
    pub scanners: Arc<[Scanner]>,
    /// What it is of, where that is no part, as [`Tessellated::of`](super::Tessellated::of) says:
    /// the product tree places no layer's
    /// mesh, and says of each it places for construction geometry alone that it does.
    pub of: Option<NotPart>,
}

impl ListedMesh {
    /// Item `entity`, `e`, listed by `representation` in `context`, whose length is `mm`.
    fn new(
        (entity, e): (u64, &Instance),
        (representation, context): (u64, Option<u64>),
        mm: Result<f64, UnitsFault>,
    ) -> Self {
        Self {
            entity,
            name: name_of(e).to_owned(),
            kind: MeshKind::of(e),
            representation,
            context,
            mm,
            scanners: Arc::default(),
            of: None,
        }
    }
}

/// A mesh of the file, read ([`Import::meshes`](crate::Import::meshes)).
///
/// A mesh is not a [`Brep`](scx_brep::Brep) and is not among the bodies: where the file gives
/// a part's shape both exactly and as a mesh, the one is in
/// [`Import::built`](crate::Import::built) and the other here, and
/// [`ImportedMesh::link`] ties them. The product tree places it
/// ([`ProductTree::meshes`](crate::ProductTree::meshes)).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct ImportedMesh {
    /// The tessellated item.
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// What it is.
    pub kind: MeshKind,
    /// The representation it is read in ([`ListedMesh::representation`]).
    pub representation: u64,
    /// What it is of, where that is no part ([`ListedMesh::of`]).
    pub of: Option<NotPart>,
    /// The exact body, shell, wire, face or surface it stands for (a solid's or face's
    /// `geometric_link`, a shell's `topological_link`, a wire's `geometric_model_link`), where
    /// the file gives one.
    pub link: Option<u64>,
    /// Its look, or that of what it stands for. A face with a look of its own
    /// ([`TessellatedFace::style`](super::TessellatedFace::style)) goes before it.
    pub style: Option<Arc<Style>>,
    /// The names of the layers it is assigned to, in the order of the layers' entity ids.
    pub layers: Vec<Arc<str>>,
    /// Whether the file marks it invisible.
    pub invisible: bool,
    /// The devices that took this scan, as in [`ListedMesh::scanners`].
    pub scanners: Arc<[Scanner]>,
    /// Its triangles, polylines and points, or why it has none.
    pub mesh: Result<TessellatedMesh, TessellatedError>,
}

/// The name of an instance that is a representation item.
pub(super) fn name_of(e: &Instance) -> &str {
    let params = if e.is_complex() {
        e.record("REPRESENTATION_ITEM").unwrap_or_default()
    } else {
        e.params()
    };
    params.first().and_then(Param::as_str).unwrap_or_default()
}

/// The items and context of an instance that is a representation of a shape: any but a
/// `DRAUGHTING_MODEL`, whose items are drawn annotations.
fn shape_representation(e: &Instance) -> Option<(&[Param], Option<u64>)> {
    let p = representation_params(e)?;
    if e.record("DRAUGHTING_MODEL").is_some() {
        return None;
    }
    Some((p.get(1)?.as_list()?, p.get(2).and_then(Param::as_ref_id)))
}

/// The items of `e`, a solid, shell, wire or set; nothing of any other item.
pub(crate) fn items_of(e: &Instance) -> &[Param] {
    match Form::of(e).children(e) {
        Some(Ok(items)) => items,
        _ => &[],
    }
}

/// A representation of a shape.
struct Representation<'a> {
    id: u64,
    context: Option<u64>,
    /// The tessellated items it lists.
    items: Vec<(u64, &'a Instance)>,
}

/// The file's representations of shapes, in id order.
fn representations(ex: &Exchange) -> Vec<Representation<'_>> {
    let all = ex.in_id_order();
    let read = |(id, e)| {
        let (listed, context) = shape_representation(e)?;
        let ids = listed.iter().filter_map(Param::as_ref_id);
        let items = ids.filter_map(|item| Some((item, ex.get(item).filter(|e| is_item(e))?)));
        Some(Representation {
            id,
            context,
            items: items.collect(),
        })
    };
    all.iter().filter_map(read).collect()
}

/// What a read of `meshes` answers for: each of a kind that is read, and the tessellated items a
/// solid, shell, wire or set of them has, itself or in a set.
pub(crate) fn parts(ex: &Exchange, meshes: &[ListedMesh]) -> BTreeSet<u64> {
    let read = meshes
        .iter()
        .filter(|m| !matches!(m.kind, MeshKind::Other(_)));
    let mut todo: Vec<u64> = read.map(|m| m.entity).collect();
    let mut parts = BTreeSet::new();
    while let Some(id) = todo.pop() {
        if let Some(e) = ex.get(id).filter(|e| is_item(e))
            && parts.insert(id)
        {
            todo.extend(items_of(e).iter().filter_map(Param::as_ref_id));
        }
    }
    parts.extend(
        meshes
            .iter()
            .flat_map(|m| m.scanners.iter().map(|s| s.entity)),
    );
    parts
}

/// Whether `e` is a drawn annotation.
fn is_drawn(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        matches!(
            r.name.as_str(),
            "TESSELLATED_ANNOTATION_OCCURRENCE" | "STYLED_TESSELLATED_ITEM_WITH_COLOURS"
        )
    })
}

/// The meshes of the file, by entity id: every tessellated item a representation lists but
/// the drawn annotations, and those that a solid, shell, wire or set beside them has already.
/// One that another representation lists alone is a mesh of its own, and so is one beside a
/// solid, shell, wire or set that does not read. With them, the solids, shells, wires and sets
/// that have a listed item, and which of these are taken to read.
///
/// Whether one reads is looked at with a budget of its own, and only for so many. `reads`, where
/// given, has what was read with the budget of the file, and reads those that were not.
pub(crate) fn listed(
    ex: &Exchange,
    contexts: &mut Contexts<'_>,
    mut reads: Option<&mut Reads<'_>>,
) -> (Vec<ListedMesh>, Holders, BTreeSet<u64>) {
    let representations = representations(ex);
    // What a callout is drawn with is no mesh of the part, where a representation lists it for
    // its unit (RP 4.1 §8.2). A solid, shell, face or wire stays one: `callouts` reads none.
    let read_drawn = |id: &u64| {
        let form = ex.get(*id).map(Form::of);
        matches!(
            form,
            Some(Form::Set | Form::Curves | Form::Facets { face: false, .. })
        )
    };
    let annotates = |e: &&Instance| e.has("TESSELLATED_ANNOTATION_OCCURRENCE");
    // A file that lists no tessellated item is not looked through for them.
    let some = representations.iter().any(|r| !r.items.is_empty());
    let annotations = some.then(|| ex.instances().map(|(_, e)| e).filter(annotates));
    let of_callouts: BTreeSet<u64> = annotations
        .into_iter()
        .flatten()
        .filter_map(|e| crate::callouts::styled(e).1)
        .filter(read_drawn)
        .collect();
    let drawn = |id: u64, e: &Instance| is_drawn(e) || of_callouts.contains(&id);
    let items: BTreeMap<u64, &Instance> = representations
        .iter()
        .flat_map(|r| r.items.iter().copied())
        // One that is no mesh takes the place of none.
        .filter(|(id, e)| !drawn(*id, e))
        .collect();
    let mut holders = Holders::new(ex, &items);
    let mut all = BTreeMap::new();
    let ids = |r: &Representation<'_>| r.items.iter().map(|(item, _)| *item).collect();
    let of: Vec<BTreeSet<u64>> = representations.iter().map(ids).collect();
    // Where the units do not read no item does, and one that has others says so for them.
    let mut nowhere = BTreeMap::new();
    for (at, (r, items)) in representations.iter().zip(&of).enumerate() {
        if contexts.length(r.context).is_err() {
            nowhere.insert(at, holders.had(items));
        }
    }
    let mut reader = Reader::new(ex);
    let mut left = MAX_LOOK_UPS;
    holders.keep_read(&of, &nowhere, |holder, at| {
        let Some((r, e)) = representations.get(at).zip(ex.get(holder)) else {
            return false;
        };
        let Ok(mm) = contexts.length(r.context) else {
            return false;
        };
        if let Some(reads) = reads.as_deref_mut() {
            return reads.reads(ListedMesh::new((holder, e), (r.id, r.context), Ok(mm)));
        }
        // All are looked through for as many items together; the rest is taken to read.
        let read = reader.reads(holder, mm, left);
        left -= left.min(MAX_ITEMS) - reader.items;
        read != Some(false)
    });
    for (at, (r, items)) in representations.iter().zip(&of).enumerate() {
        let had = nowhere.remove(&at).unwrap_or_else(|| holders.had(items));
        for &item in items.difference(&had) {
            // One that is read already stays where it was.
            let kept = reads.as_deref().and_then(|reads| reads.listed(item));
            let first = kept.map_or((r.id, r.context), |m| (m.representation, m.context));
            all.entry(item).or_insert(first);
        }
    }
    let read = holders.taken_to_read();
    // The tree asks again where it places those that are meshes.
    let holders = holders.only(|item| all.contains_key(item));
    let of = not_parts(ex, contexts.assume());
    let mut meshes: Vec<_> = all
        .into_iter()
        .filter_map(|(entity, from)| {
            let e = ex.get(entity).filter(|e| !drawn(entity, e))?;
            Some(ListedMesh {
                of: of.get(&entity).copied(),
                ..ListedMesh::new((entity, e), from, contexts.length(from.1))
            })
        })
        .collect();
    scanner::attach(ex, &mut meshes);
    (meshes, holders, read)
}
