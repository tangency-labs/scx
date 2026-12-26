// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The context a part's bodies are read in, where the file leaves no doubt of it. A placed datum
//! target in a length unit of a guessed size is at the right place on the body only if the body
//! is read at the same guess, so the answer is needed for certain or not at all.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::Param;
use scx_p21::product::{body_kind, representation_params};

use super::Reader;

/// A representation: its context, the bodies it lists, and whether it lists a mapped item.
struct Rep {
    context: Option<u64>,
    bodies: Vec<u64>,
    mapped: bool,
}

/// The file's representations and how they are related.
#[derive(Default)]
struct Reps {
    by_id: BTreeMap<u64, Rep>,
    /// The one context every representation that lists a body is in; `None` for two.
    listings: BTreeMap<u64, Option<u64>>,
    /// The representations each is related to, but by an assembly's placement.
    related: BTreeMap<u64, BTreeSet<u64>>,
    /// Those with a relationship that has a transformation, or an end the file does not say.
    unsure: BTreeSet<u64>,
}

impl Reps {
    /// The context of representation `id` and of every listing of its bodies; `None` where they
    /// differ, or it may hold more than it lists.
    fn alone(&self, id: u64) -> Option<(u64, bool)> {
        let rep = self.by_id.get(&id)?;
        let context = rep.context?;
        let same = |body| self.listings.get(body) == Some(&Some(context));
        (!rep.mapped && !self.unsure.contains(&id) && rep.bodies.iter().all(same))
            .then_some((context, !rep.bodies.is_empty()))
    }

    /// The one context of representation `id` and of those related to it, and whether they list a
    /// body; `None` where they are in two, or one of them is related to yet another.
    fn with_related(&self, id: u64) -> Option<(u64, bool)> {
        let (context, mut body) = self.alone(id)?;
        for next in self.related.get(&id).into_iter().flatten() {
            if self.related.get(next).is_some_and(|r| r.len() > 1) {
                return None;
            }
            let (other, has) = self.alone(*next)?;
            if other != context {
                return None;
            }
            body |= has;
        }
        Some((context, body))
    }
}

/// The context the bodies of a part are in, by each `PRODUCT_DEFINITION_SHAPE` (or other property)
/// of the part. All
/// the representations its definition is given, by any of its shapes, and those one relationship
/// away count. A part is left out where one of them is in another context, lists a mapped item, a
/// body that is listed in another context elsewhere, or is related to a representation further
/// away, or where none lists a body: what the part's bodies are read in is then not certain.
pub(super) fn body_contexts(r: &Reader<'_>) -> BTreeMap<u64, u64> {
    let mut all = Reps::default();
    // Shape, or another property a file gives a shape by, to what it is of; the shapes' representations; the relationships.
    let mut definitions = BTreeMap::new();
    let mut links = Vec::new();
    let mut relationships = Vec::new();
    let mut placing = BTreeSet::new();
    for (id, e) in r.all.iter() {
        let related = |name| match e.record(name)? {
            [_, _, a, b, ..] => Some((a.as_ref_id(), b.as_ref_id())),
            _ => None,
        };
        let ends = related("REPRESENTATION_RELATIONSHIP")
            .or_else(|| related("SHAPE_REPRESENTATION_RELATIONSHIP"))
            .or_else(|| related("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"));
        if let Some(ends) = ends {
            let moved = e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION");
            relationships.push((id, ends, moved));
        } else if e.has("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
            placing.extend(e.params().first().and_then(Param::as_ref_id));
        } else if e.has("SHAPE_DEFINITION_REPRESENTATION") {
            let p = e.record("PROPERTY_DEFINITION_REPRESENTATION");
            let p = p.unwrap_or_else(|| e.params());
            if let Some(shape) = p.first().and_then(Param::as_ref_id) {
                links.push((shape, p.get(1).and_then(Param::as_ref_id)));
            }
        } else if e.has("PRODUCT_DEFINITION_SHAPE") || e.has("PROPERTY_DEFINITION") {
            let p = e.record("PROPERTY_DEFINITION");
            let p = p.unwrap_or_else(|| e.params());
            let of = p.get(2).and_then(Param::as_ref_id);
            definitions.insert(id, of.unwrap_or(id));
        } else if let Some(p) = representation_params(e)
            && let Some(items) = p.get(1).and_then(Param::as_list)
        {
            let context = p.get(2).and_then(Param::as_ref_id);
            let (mut bodies, mut mapped) = (Vec::new(), false);
            for item in items.iter().filter_map(Param::as_ref_id) {
                let Some(e) = r.find(item) else { continue };
                mapped |= e.has("MAPPED_ITEM");
                if body_kind(e.name()).is_some() {
                    bodies.push(item);
                    let listed = all.listings.entry(item).or_insert(context);
                    if *listed != context {
                        *listed = None;
                    }
                }
            }
            all.by_id.insert(
                id,
                Rep {
                    context,
                    bodies,
                    mapped,
                },
            );
        }
    }
    for (id, ends, moved) in relationships {
        match ends {
            // An assembly's placement relates two parts, not two shapes of one.
            _ if moved && placing.contains(&id) => {}
            (Some(a), Some(b)) if !moved => {
                if a != b {
                    all.related.entry(a).or_default().insert(b);
                    all.related.entry(b).or_default().insert(a);
                }
            }
            (a, b) => all.unsure.extend(a.into_iter().chain(b)),
        }
    }
    let mut found: BTreeMap<u64, Option<(u64, bool)>> = BTreeMap::new();
    let mut parts: BTreeMap<u64, Option<(u64, bool)>> = BTreeMap::new();
    for (shape, rep) in links {
        let Some(part) = definitions.get(&shape) else {
            continue;
        };
        let new = rep.and_then(|rep| *found.entry(rep).or_insert_with(|| all.with_related(rep)));
        parts
            .entry(*part)
            .and_modify(|of| {
                *of = match (*of, new) {
                    (Some((a, x)), Some((b, y))) if a == b => Some((a, x || y)),
                    _ => None,
                };
            })
            .or_insert(new);
    }
    let context = |part| match parts.get(part) {
        Some(Some((context, true))) => Some(*context),
        _ => None,
    };
    (definitions.iter())
        .filter_map(|(shape, part)| Some((*shape, context(part)?)))
        .collect()
}
