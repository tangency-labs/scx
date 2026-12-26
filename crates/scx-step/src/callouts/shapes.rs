// Written for solidcorex. Apache-2.0.
//! Whose shape a representation is, and what a `DRAUGHTING_MODEL` shows: how a callout or a view
//! that names no part is a part's.

use std::collections::{BTreeMap, BTreeSet, VecDeque};

use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::product::representation_params;

/// Whether `id` is the shape of a part, and not of a shape aspect or an occurrence.
pub(crate) fn is_part(ex: &Exchange, id: u64) -> bool {
    ex.get(id).is_some_and(|s| {
        let own = if s.is_complex() {
            s.record("PROPERTY_DEFINITION").unwrap_or(&[])
        } else {
            s.params()
        };
        s.has("PRODUCT_DEFINITION_SHAPE")
            && own
                .get(2)
                .and_then(Param::as_ref_id)
                .and_then(|d| ex.get(d))
                .is_some_and(|d| d.name().starts_with("PRODUCT_DEFINITION"))
    })
}

/// The part whose shape each representation is.
#[derive(Default)]
pub(crate) struct Shapes {
    /// Itself: its `SHAPE_DEFINITION_REPRESENTATION`'s.
    parts: BTreeMap<u64, u64>,
    /// Through plain relationships to one of those, one or several: the nearest, and of two as
    /// near that of the lower representation.
    through: BTreeMap<u64, u64>,
    /// The parts of each context.
    contexts: BTreeMap<u64, BTreeSet<u64>>,
}

impl Shapes {
    pub(crate) fn new(ex: &Exchange) -> Self {
        let mut out = Self::default();
        for (_, e) in ex.in_id_order().iter() {
            let at = |k: usize| e.params().get(k).and_then(Param::as_ref_id);
            if e.name() != "SHAPE_DEFINITION_REPRESENTATION" {
                continue;
            }
            let part = at(0).filter(|s| is_part(ex, *s));
            let (Some(part), Some(rep)) = (part, at(1)) else {
                continue;
            };
            out.parts.entry(rep).or_insert(part);
            let context = ex
                .get(rep)
                .and_then(representation_params)
                .and_then(|r| r.get(2))
                .and_then(Param::as_ref_id);
            if let Some(context) = context {
                out.contexts.entry(context).or_default().insert(part);
            }
        }
        // Which representations are one shape is the product tree's to say. A file it does not
        // read has its parts' own.
        let Ok(products) = scx_p21::product::read(ex) else {
            return out;
        };
        let plain = crate::products::plain_links(|id| ex.get(id), &products);
        let entity = |k: usize| products.representations.get(k).map(|r| r.entity);
        let mut todo: VecDeque<(usize, u64)> = (0..products.representations.len())
            .filter_map(|k| Some((k, *out.parts.get(&entity(k)?)?)))
            .collect();
        while let Some((k, part)) = todo.pop_front() {
            // Parts that share a sketch are not one shape: the walk ends at construction geometry.
            if products.construction.binary_search(&k).is_ok() {
                continue;
            }
            for &next in plain.get(k).into_iter().flatten() {
                let Some(rep) = entity(next) else { continue };
                if !out.parts.contains_key(&rep) && !out.through.contains_key(&rep) {
                    out.through.insert(rep, part);
                    todo.push_back((next, part));
                }
            }
        }
        out
    }

    /// The part `rep` is the shape of itself.
    pub(crate) fn itself(&self, rep: u64) -> Option<u64> {
        self.parts.get(&rep).copied()
    }

    /// The part `rep` is the shape of, itself or through plain relationships.
    pub(crate) fn of(&self, rep: u64) -> Option<u64> {
        let part = self.parts.get(&rep).or_else(|| self.through.get(&rep));
        part.copied()
    }

    /// The part of `context`, where it is the only one.
    pub(crate) fn only(&self, context: u64) -> Option<u64> {
        one(self.contexts.get(&context)?.iter().copied())
    }
}

/// The one value `of` has, however often.
pub(super) fn one(mut of: impl Iterator<Item = u64>) -> Option<u64> {
    let first = of.next()?;
    of.all(|x| x == first).then_some(first)
}

/// The representation a `MAPPED_ITEM`, or the styled item of one, shows.
pub(crate) fn mapped(ex: &Exchange, e: &Instance) -> Option<u64> {
    let e = if e.has("STYLED_ITEM") || e.has("OVER_RIDING_STYLED_ITEM") {
        ex.get(super::styled(e).1?)?
    } else {
        e
    };
    if e.name() != "MAPPED_ITEM" {
        return None;
    }
    let map = ex.get(e.params().get(1)?.as_ref_id()?)?;
    (map.name() == "REPRESENTATION_MAP")
        .then(|| map.params().get(1)?.as_ref_id())
        .flatten()
}
