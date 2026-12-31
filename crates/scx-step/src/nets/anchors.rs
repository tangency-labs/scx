// Written for solidcorex (scx#561). Apache-2.0.
//! The records that the import used, as the items the caller knows ([`Anchor`]).

use std::collections::BTreeMap;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::Stop;
use scx_p21::{Exchange, Instance, Param};

use super::{Anchor, PartRecord, UseRecord};
use crate::ImportedBody;
use crate::curves;
use crate::pmi;
use crate::read::Whole;
use crate::skeleton::is_face;

/// The kinds that only list others and that the import reads itself: the styled items, a layer,
/// what is hidden, and the representation of a drawing's models. A net has none of them, or all
/// they list would be one net.
const LISTS: [&str; 5] = [
    "INVISIBILITY",
    "MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION",
    "MECHANICAL_DESIGN_PRESENTATION_REPRESENTATION_WITH_DRAUGHTING",
    "MECHANICAL_DESIGN_SHADED_PRESENTATION_REPRESENTATION",
    "PRESENTATION_LAYER_ASSIGNMENT",
];

/// The face, edge or vertex that the record `#id` of a body is.
pub(super) fn item(ex: &Exchange, e: &Instance, id: u64) -> Option<Anchor> {
    Some(if is_face(ex, e) {
        Anchor::Face(id)
    } else if e.has("EDGE_CURVE") {
        Anchor::Edge(id)
    } else if e.has("VERTEX_POINT") {
        Anchor::Vertex(id)
    } else {
        return None;
    })
}

/// The bodies the read gives, those of layers and of construction geometry too.
pub(super) fn bodies(whole: &Whole) -> impl Iterator<Item = &ImportedBody> {
    let read = &whole.read;
    let lists = [&read.bodies, &read.layers, &read.construction];
    lists.into_iter().flatten()
}

/// The records of `ex` that the caller knows an item by, but for the faces, edges and vertices of
/// the bodies ([`item`]).
///
/// A set of curves or an item of construction geometry is one only where the read has all of it:
/// another is unused, or left out and said to be.
pub(super) fn of(ex: &Exchange, whole: &Whole) -> BTreeMap<u64, Anchor> {
    let mut out = BTreeMap::new();
    let mut put = |id: u64, anchor: Anchor| {
        out.entry(id).or_insert(anchor);
    };
    let read = &whole.read;
    for body in bodies(whole) {
        put(body.entity, Anchor::Body(body.entity));
    }
    for mesh in &read.meshes {
        put(mesh.entity, Anchor::Mesh(mesh.entity));
    }
    for part in &read.products.parts {
        for file in &part.external_files {
            put(file.document, Anchor::File(file.document));
        }
    }
    let ps = &whole.structure;
    let representation = |r: &usize| ps.representations.get(*r).map(|r| r.entity);
    for d in &ps.definitions {
        let definition = d.entity;
        let mut put = |id: Option<u64>, record: PartRecord| {
            if let Some(id) = id {
                put(id, Anchor::Part { definition, record });
            }
        };
        let product = d.product.and_then(|p| ps.products.get(p));
        put(Some(definition), PartRecord::Definition);
        put(d.formation, PartRecord::Version);
        put(product.map(|p| p.entity), PartRecord::Product);
        for shape in &d.shapes {
            put(representation(shape), PartRecord::Representation);
        }
    }
    for shape in &read.products.shapes {
        if let Some(part) = read.products.parts.get(shape.part) {
            let (definition, record) = (part.definition, PartRecord::Representation);
            put(shape.representation, Anchor::Part { definition, record });
        }
    }
    let listed = &whole.taken.listed;
    for set in &read.products.curves {
        if let Some(part) = set.part.and_then(|p| read.products.parts.get(p)) {
            let (definition, record) = (part.definition, PartRecord::Representation);
            put(set.representation, Anchor::Part { definition, record });
        }
        if listed.contains(&set.entity) {
            put(set.entity, Anchor::Curves(set.entity));
        }
    }
    for id in made_of_curves(ex, whole) {
        put(id, Anchor::Curves(id));
    }
    for i in &read.products.construction {
        if listed.contains(&i.entity) {
            put(i.entity, Anchor::Construction(i.entity));
        }
        put(i.representation, Anchor::Construction(i.representation));
    }
    for o in &ps.occurrences {
        let usage = o.entity;
        let mut put = |id, record| put(id, Anchor::Occurrence { usage, record });
        put(usage, UseRecord::Usage);
        for link in o.placements.iter().filter_map(|l| ps.links.get(*l)) {
            put(link.entity, UseRecord::Placement);
        }
    }
    for (id, e) in ex.instances() {
        let shape_of = e.record("PRODUCT_DEFINITION_SHAPE").and_then(|p| p.get(2));
        let shape_of = shape_of.and_then(Param::as_ref_id);
        match shape_of.and_then(|of| out.get(&of)) {
            Some(&Anchor::Part { definition, .. }) => {
                let record = PartRecord::Shape;
                out.entry(id).or_insert(Anchor::Part { definition, record });
            }
            Some(&Anchor::Occurrence { usage, .. }) => {
                let record = UseRecord::Shape;
                out.entry(id)
                    .or_insert(Anchor::Occurrence { usage, record });
            }
            _ if LISTS.iter().any(|k| e.has(k)) => {
                out.entry(id).or_insert(Anchor::List);
            }
            _ => {}
        }
    }
    for part in pmi::read(ex).parts {
        let shape = part.shape;
        for (id, (record, entity)) in part.ids.entities() {
            let anchor = Anchor::Pmi {
                shape,
                record,
                entity,
            };
            out.entry(id).or_insert(anchor);
        }
    }
    out
}

/// The curves and points that an import gives of the sets of curves, by the ids the caller knows.
/// One that it does not make, or does not come to before its bound, is a record like another: a
/// net on it has it.
fn made_of_curves(ex: &Exchange, whole: &Whole) -> Vec<u64> {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    // perf: makes the curves as an import does. What that gives depends on what each curve and
    // each name before it costs, so no shorter walk knows it.
    let (sets, _) = curves::make(ex, &whole.read.curves, &mut cx);
    let listed = &whole.taken.listed;
    let sets = sets.iter().filter(|s| listed.contains(&s.entity));
    let ids = sets.flat_map(|s| {
        let curves = s.curves.iter().map(|c| c.entity);
        curves.chain(s.points.iter().map(|p| p.entity))
    });
    ids.collect()
}
