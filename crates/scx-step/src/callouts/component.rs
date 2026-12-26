// Written for solidcorex. Apache-2.0.
//! The way to a component of an assembly that a callout is about (RP 4.1 §9.3.4), and the uses of
//! a part in the product tree.

use scx_p21::exchange::{Exchange, Instance as Entity, Param};

use super::strokes::take;
use super::{Link, Read, Skip};
use crate::products::ProductTree;

/// The occurrences the `COMPONENT_PATH_SHAPE_ASPECT` `e` goes through, the outermost first: those
/// its `MULTI_LEVEL_REFERENCE_DESIGNATOR` lists, each of a part in the one before it.
pub(super) fn path(ex: &Exchange, e: &Entity, left: &mut usize) -> Result<Vec<u64>, Skip> {
    let location = if e.is_complex() {
        e.record("COMPONENT_PATH_SHAPE_ASPECT")
            .and_then(|p| p.first())
    } else {
        e.params().get(4)
    };
    let id = location.and_then(Param::as_ref_id).ok_or(Skip::Path)?;
    let location = ex.get(id).ok_or(Skip::Path)?;
    // One level has no need of a list.
    if ends(location).is_some() {
        return Ok(vec![id]);
    }
    let list = if location.is_complex() {
        location.record("MULTI_LEVEL_REFERENCE_DESIGNATOR")
    } else {
        location
            .has("MULTI_LEVEL_REFERENCE_DESIGNATOR")
            .then(|| location.params())
    };
    let list = list
        .and_then(|p| p.last()?.as_list())
        .filter(|l| !l.is_empty())
        .ok_or(Skip::Path)?;
    take(left, list.len())?;
    let mut out = Vec::with_capacity(list.len());
    let mut last = None;
    for o in list {
        let o = o.as_ref_id().ok_or(Skip::Path)?;
        let (within, of) = ex.get(o).and_then(ends).ok_or(Skip::Path)?;
        if last.is_some_and(|l| l != within) {
            return Err(Skip::Path);
        }
        last = Some(of);
        out.push(o);
    }
    Ok(out)
}

/// The definitions a `NEXT_ASSEMBLY_USAGE_OCCURRENCE` relates: the assembly's and the
/// component's.
fn ends(e: &Entity) -> Option<(u64, u64)> {
    let p = if e.is_complex() {
        e.record("PRODUCT_DEFINITION_RELATIONSHIP")
    } else {
        Some(e.params())
    };
    let p = p.filter(|_| e.has("NEXT_ASSEMBLY_USAGE_OCCURRENCE"))?;
    Some((p.get(3)?.as_ref_id()?, p.get(4)?.as_ref_id()?))
}

impl Read {
    /// The instances of `tree` (places in [`ProductTree::instances`]) that `link` is about: the
    /// component its way leads to ([`Read::paths`]), one for each use of the assembly it starts
    /// in. None for a link that is not about a component.
    #[must_use]
    pub fn components(&self, link: &Link, tree: &ProductTree) -> Vec<usize> {
        let Some(path) = self.paths.get(&link.definition) else {
            return Vec::new();
        };
        let at = |k: usize| tree.instances.get(k);
        let is = |k: usize| {
            let mut k = Some(k);
            path.iter().rev().all(|occurrence| {
                let i = k.and_then(at);
                k = i.and_then(|i| i.parent);
                i.and_then(|i| i.by.as_ref())
                    .is_some_and(|by| by.entity == *occurrence)
            })
        };
        (0..tree.instances.len()).filter(|k| is(*k)).collect()
    }
}

/// The `PRODUCT_DEFINITION`, or the occurrence, the `PRODUCT_DEFINITION_SHAPE` `shape` is of.
pub(crate) fn definition_of(ex: &Exchange, shape: u64) -> Option<u64> {
    let s = ex.get(shape)?;
    let p = if s.is_complex() {
        s.record("PROPERTY_DEFINITION")?
    } else {
        s.params()
    };
    p.get(2)?.as_ref_id()
}

/// The instances of `tree` (places in [`ProductTree::instances`]) of the part with the
/// `PRODUCT_DEFINITION_SHAPE` `shape`, a [`Callout::shape`](super::Callout::shape): what is given
/// in the part's own coordinates is in the world once for each, by its
/// [`world`](crate::Instance::world).
#[must_use]
pub fn instances_of(ex: &Exchange, shape: u64, tree: &ProductTree) -> Vec<usize> {
    let own = definition_of(ex, shape);
    let is = |part: usize| {
        let part = tree.parts.get(part);
        own.is_some() && part.map(|p| p.definition) == own
    };
    let all = tree.instances.iter().enumerate();
    all.filter(|(_, i)| is(i.part)).map(|(k, _)| k).collect()
}
