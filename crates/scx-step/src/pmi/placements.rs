// Written for solidcorex. Apache-2.0.
//! The ends of a dimension on components of an assembly (RP 4.1 §9.3.4): each a
//! `COMPONENT_PATH_SHAPE_ASPECT` of the assembly, which names a shape aspect of the component's own
//! part and the occurrences from the assembly down to it.

use std::collections::BTreeSet;

use scx_p21::Exchange;
use scx_p21::product::MAX_ASSEMBLY_DEPTH;

use super::dimensions::ENTITIES;
use super::losses::{Room, attributes};
use super::{Placements, Reader, Skip, Why};
use crate::callouts::{self, COMPONENT_PATH, aspect_of, definition_of, ends, location_of};

/// An end on a component.
struct End {
    /// The shape aspect of the component's own part.
    aspect: u64,
    /// The occurrences to it, the outermost first.
    way: Vec<u64>,
    /// The definition of the assembly the first is in.
    root: u64,
}

impl Reader<'_> {
    /// The shape aspects that hold the items of a dimension's ends `from` and `to`, with the ways
    /// to them: the ends themselves and none where neither is on a component.
    pub(super) fn component_ends(
        &self,
        [from, to]: [u64; 2],
        room: &mut Room,
    ) -> Why<([u64; 2], Option<Placements>)> {
        let (one, other) = (self.on_component(from, room)?, self.on_component(to, room)?);
        let root = match (&one, &other) {
            (None, None) => return Ok(([from, to], None)),
            (Some(end), _) | (None, Some(end)) => end.root,
        };
        // An end without a way is on the assembly itself: on a part in it, it would be on every
        // placement of that part, and which is meant is not said.
        let at = |end: Option<End>, aspect: u64| {
            let held = if let Some(end) = end {
                (end.root == root).then_some((end.aspect, end.way))
            } else {
                self.get(aspect)?;
                (self.part_of(aspect) == Some(root)).then_some((aspect, Vec::new()))
            };
            held.ok_or(Skip::PlacementChain)
        };
        let ((from, one), (to, other)) = (at(one, from)?, at(other, to)?);
        let placements = Placements {
            from: one,
            to: other,
        };
        Ok(([from, to], Some(placements)))
    }

    /// The component's end the shape aspect `aspect` is; none where it is no
    /// `COMPONENT_PATH_SHAPE_ASPECT`.
    fn on_component(&self, aspect: u64, room: &mut Room) -> Why<Option<End>> {
        let Some(e) = self.find(aspect).filter(|e| e.has(COMPONENT_PATH)) else {
            return Ok(None);
        };
        let way = callouts::path(self.ex, e, &mut room.items).map_err(|why| match why {
            callouts::Skip::TooMuch => Skip::TooManyItems,
            _ => Skip::PlacementChain,
        })?;
        // One that leads on from the component is no aspect of its own part.
        let leads_on = |on: &u64| self.find(*on).is_some_and(|e| e.has(COMPONENT_PATH));
        let on = aspect_of(e).filter(|on| !leads_on(on));
        let on = on.ok_or(Skip::PlacementChain)?;
        let root = self.root_of(&way).ok_or(Skip::PlacementChain)?;
        if self.part_of(aspect) != Some(root.0) || self.part_of(on) != Some(root.1) {
            return Err(Skip::PlacementChain);
        }
        Ok(Some(End {
            aspect: on,
            way,
            root: root.0,
        }))
    }

    /// The definitions the occurrences `way` lead from and to; none where they come to one twice, as
    /// no assembly is in itself, or go deeper than the product tree.
    fn root_of(&self, way: &[u64]) -> Option<(u64, u64)> {
        if way.len() > MAX_ASSEMBLY_DEPTH {
            return None;
        }
        let used = |occurrence: &u64| self.find(*occurrence).and_then(ends);
        let (root, mut last) = used(way.first()?)?;
        let mut seen = BTreeSet::from([root]);
        for occurrence in way {
            last = used(occurrence)?.1;
            if !seen.insert(last) {
                return None;
            }
        }
        Some((root, last))
    }

    /// The definition of the part the shape aspect `aspect` is of.
    fn part_of(&self, aspect: u64) -> Option<u64> {
        definition_of(self.ex, self.shape(aspect)?)
    }
}

/// The ends on components of the dimensions that are read, each with what gives its way.
pub(crate) fn placed_ends(ex: &Exchange) -> BTreeSet<u64> {
    // Few files have one, and the reader's relations take a pass of their own.
    if !ex.instances().any(|(_, e)| e.has(COMPONENT_PATH)) {
        return BTreeSet::new();
    }
    let r = Reader::new(ex);
    let mut room = Room::new(ex.instances().count());
    let mut out = BTreeSet::new();
    let dimensions = r
        .all
        .iter()
        .filter(|(_, e)| ENTITIES.iter().any(|n| e.has(n)));
    for (id, e) in dimensions {
        let p = attributes(e, "SHAPE_ASPECT_RELATIONSHIP", 0);
        let ends = [2, 3].map(|k| {
            let end = p.get(k)?.as_ref_id()?;
            let e = r.find(end).filter(|e| e.has(COMPONENT_PATH))?;
            Some([Some(end), location_of(e)])
        });
        if ends.iter().any(Option::is_some) && r.dimension(id, e, &mut room).is_ok() {
            out.extend(ends.into_iter().flatten().flatten().flatten());
        }
    }
    out
}
