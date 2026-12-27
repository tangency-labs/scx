// Written for solidcorex. Apache-2.0.
//! The way to a component of an assembly that a callout is about or a dimension ends on (RP 4.1
//! §9.3.4), and the uses of a part in the product tree.

use scx_p21::exchange::{Exchange, Instance as Entity};

use super::strokes::take;
use super::{Link, Read, Skip};
use crate::products::ProductTree;

/// A shape aspect of an assembly that stands for one of a component.
pub(crate) const COMPONENT_PATH: &str = "COMPONENT_PATH_SHAPE_ASPECT";

/// Attribute `k` of the `COMPONENT_PATH_SHAPE_ASPECT` `e` beside those every shape aspect has.
fn own(e: &Entity, k: usize) -> Option<u64> {
    let p = if e.is_complex() {
        e.record(COMPONENT_PATH)?.get(k)
    } else {
        e.params().get(4 + k)
    };
    p?.as_ref_id()
}

/// What gives the way of the `COMPONENT_PATH_SHAPE_ASPECT` `e`: a
/// `MULTI_LEVEL_REFERENCE_DESIGNATOR`, or the one occurrence itself.
pub(crate) fn location_of(e: &Entity) -> Option<u64> {
    own(e, 0)
}

/// The shape aspect on the component's own part that the `COMPONENT_PATH_SHAPE_ASPECT` `e` is for.
pub(crate) fn aspect_of(e: &Entity) -> Option<u64> {
    own(e, 1)
}

/// The occurrences the `COMPONENT_PATH_SHAPE_ASPECT` `e` goes through, the outermost first: those
/// its `MULTI_LEVEL_REFERENCE_DESIGNATOR` lists, each of a part in the one before it.
pub(crate) fn path(ex: &Exchange, e: &Entity, left: &mut usize) -> Result<Vec<u64>, Skip> {
    let id = location_of(e).ok_or(Skip::Path)?;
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
pub(crate) fn ends(e: &Entity) -> Option<(u64, u64)> {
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
        let path = self.paths.get(&link.definition);
        path.map_or_else(Vec::new, |path| instances_along(path, tree))
    }
}

/// The instances of `tree` (places in [`ProductTree::instances`]) that the occurrences `path`, the
/// outermost first, lead to, as [`Read::paths`] and [`Placements`](crate::pmi::Placements) have
/// them: one for each use of the assembly the first is in. None for no occurrence.
#[must_use]
pub fn instances_along(path: &[u64], tree: &ProductTree) -> Vec<usize> {
    if path.is_empty() {
        return Vec::new();
    }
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
