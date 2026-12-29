// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The `pmi validation property` as every reader of one finds it: the counts of a part, the
//! figures of a PMI element, of an annotation and of a view, and the text a drawing states.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::{Exchange, Instance, Param};
use scx_p21::product::representation_params;

use crate::validation::kind;

/// The name every PMI validation property carries.
pub(crate) const PROPERTY: &str = "pmi validation property";

/// Items the properties of any file may have together, one shared by several once for each.
const MAX_LISTED: usize = 1_000_000;

/// The items the properties of a file of `entities` may have together: [`MAX_LISTED`], and in a
/// larger file one for each entity. A file that states its values once has no more than that, so
/// nothing of it is left out whatever its size.
fn most_listed(entities: usize) -> usize {
    MAX_LISTED.max(entities)
}

/// The attributes of `e` if it is a PMI validation property ([`kind`]).
pub(crate) fn property(e: &Instance) -> Option<&[Param]> {
    let p = e.record("PROPERTY_DEFINITION")?;
    (kind(p) == Some(PROPERTY)).then_some(p)
}

/// What a file's PMI validation properties state, as one reader of them has it.
#[derive(Clone, Debug, PartialEq)]
pub struct Checks<T> {
    /// What they state.
    pub stated: Vec<T>,
    /// The properties (entity ids) of which something is not in `stated` because the file asks for
    /// more than is read of one, each once and in order. With none here `stated` is whole.
    pub left_out: Vec<u64>,
}

/// A representation that a property of `on` gives.
pub(crate) struct Given<'e, T> {
    /// What the property is of.
    pub on: T,
    /// The attributes of the representation; none where it does not read.
    pub representation: &'e [Param],
    /// Its items.
    pub items: &'e [Param],
}

/// What the PMI validation properties of `ex` state: `read` adds what it has of each
/// representation they give, in the order of the ids of the `PROPERTY_DEFINITION_REPRESENTATION`s
/// across the `DATA` sections, and says whether that is all of it. `on` tells what entity `#id` that a property is of is to the reader
/// (`None`: nothing of its).
///
/// Many of those may name one property, whose texts can be as long as the file, so each property
/// is asked about once. And many properties may name one representation, so a file made to asks for
/// the square of its size: past [`most_listed`] items a representation that would go over is left
/// out, and smaller ones after it are still read.
pub(crate) fn checks<'e, S, T: Copy>(
    ex: &'e Exchange,
    on: impl Fn(u64) -> Option<T>,
    mut read: impl FnMut(Given<'e, T>, &mut Vec<S>) -> bool,
) -> Checks<S> {
    let mut known: BTreeMap<u64, Option<T>> = BTreeMap::new();
    let mut left = most_listed(ex.len());
    let mut stated = Vec::new();
    let mut left_out = BTreeSet::new();
    for (_, link) in ex.in_id_order().iter() {
        let Some(link) = link.record("PROPERTY_DEFINITION_REPRESENTATION") else {
            continue;
        };
        let at = |k: usize| link.get(k).and_then(Param::as_ref_id);
        let (Some(id), Some(representation)) = (at(0), at(1)) else {
            continue;
        };
        let of = || on(property(ex.get(id)?)?.get(2)?.as_ref_id()?);
        let Some(on) = *known.entry(id).or_insert_with(of) else {
            continue;
        };
        let representation = ex.get(representation).and_then(representation_params);
        let representation = representation.unwrap_or_default();
        let items = representation.get(1).and_then(Param::as_list);
        let items = items.unwrap_or_default();
        let given = Given {
            on,
            representation,
            items,
        };
        let whole = match left.checked_sub(items.len()) {
            Some(less) => {
                left = less;
                read(given, &mut stated)
            }
            None => false,
        };
        if !whole {
            left_out.insert(id);
        }
    }
    Checks {
        stated,
        left_out: left_out.into_iter().collect(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_large_file_that_states_its_values_once_is_read_whole() {
        assert_eq!(most_listed(0), 1_000_000);
        assert_eq!(most_listed(1_000_000), 1_000_000);
        assert_eq!(most_listed(3_000_000), 3_000_000);
    }
}
