// Written for solidcorex. Apache-2.0.
//! The ends of a dimension on components of an assembly (RP 4.1 §9.3.4): each a
//! `COMPONENT_PATH_SHAPE_ASPECT` of the assembly, which names a shape aspect of the component's own
//! part and the occurrences from the assembly down to it.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::Param;
use scx_p21::product::MAX_ASSEMBLY_DEPTH;
use scx_p21::{Exchange, Instance};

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

/// What the file's representations are of.
#[derive(Default)]
pub(super) struct Shown {
    /// Each representation to the definitions whose shape it is.
    of: BTreeMap<u64, Vec<u64>>,
    /// Each representation to those that show the same shape: related, and not placed.
    beside: BTreeMap<u64, Vec<u64>>,
}

impl Shown {
    fn new(r: &Reader<'_>) -> Self {
        let mut all = Self::default();
        for (&property, &rep) in &r.shapes {
            if let Some(of) = definition_of(r.ex, property) {
                all.of.entry(rep).or_default().push(of);
            }
        }
        for (_, e) in r.all.iter() {
            if let Some((a, b)) = related(e) {
                all.beside.entry(a).or_default().push(b);
                all.beside.entry(b).or_default().push(a);
            }
        }
        all
    }
}

/// The two representations a relationship says are of one shape; none for a placement.
fn related(e: &Instance) -> Option<(u64, u64)> {
    let p = if e.is_complex() {
        e.record("REPRESENTATION_RELATIONSHIP")?
    } else {
        [
            "SHAPE_REPRESENTATION_RELATIONSHIP",
            "REPRESENTATION_RELATIONSHIP",
        ]
        .iter()
        .find_map(|n| e.record(n))?
    };
    let placed = e.has("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION");
    let at = |k: usize| p.get(k).and_then(Param::as_ref_id);
    (!placed).then_some((at(2)?, at(3)?))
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
            // Between two parts, with no word of where either is placed.
            (None, None) if !self.of_one_part(self.shape(from), to) => {
                return Err(Skip::PlacementChain);
            }
            (None, None) => return Ok(([from, to], None)),
            (Some(end), _) | (None, Some(end)) => end.root,
        };
        // An end without a way is on the assembly itself: on a part in it, it would be on every
        // placement of that part, and which is meant is not said.
        let mut at = |end: Option<End>, aspect: u64| {
            let held = if let Some(end) = end {
                (end.root == root).then_some((end.aspect, end.way))
            } else {
                self.get(aspect)?;
                let own =
                    self.part_of(aspect) == Some(root) && self.shown_of(aspect, root, room)?;
                own.then_some((aspect, Vec::new()))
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
        // The chain ends at an assembly, and the face is of a part placed further down.
        if !self.shown_of(on, root.1, room)? {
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

    /// Whether the shape aspect `aspect` may be of the part with the `PRODUCT_DEFINITION_SHAPE`
    /// `shape`: all but one that says it is of another.
    fn of_one_part(&self, shape: Option<u64>, aspect: u64) -> bool {
        let part = shape.and_then(|shape| definition_of(self.ex, shape));
        part.is_none() || self.part_of(aspect).is_none_or(|of| Some(of) == part)
    }

    /// Whether the items the shape aspect `aspect` names may be of the definition `part` itself:
    /// not where they are in a representation the file gives to others alone, as a face of a part
    /// that is placed in it. What it looks at comes out of the read's `room`.
    fn shown_of(&self, aspect: u64, part: u64, room: &mut Room) -> Why<bool> {
        let shown = self.shown.get_or_init(|| Shown::new(self));
        let Some(rep) = self.representations.get(&aspect) else {
            return Ok(true);
        };
        let beside = shown.beside.get(rep).map_or(&[][..], Vec::as_slice);
        room.take(beside.len())?;
        let mut others = false;
        for rep in beside.iter().chain([rep]) {
            let of = shown.of.get(rep).map_or(&[][..], Vec::as_slice);
            room.take(of.len())?;
            if of.contains(&part) {
                return Ok(true);
            }
            others |= !of.is_empty();
        }
        Ok(!others)
    }

    /// Whether the way the shape aspect `path` gives is one a dimension of `shape` is measured
    /// along: of the same part and, where the ends have `placements`, on the assembly itself, as
    /// the record has a placement for each end and none for the path.
    pub(super) fn path_fits(
        &self,
        path: u64,
        shape: u64,
        placements: Option<&Placements>,
        room: &mut Room,
    ) -> Why<bool> {
        let assembly = placements.and_then(|_| definition_of(self.ex, shape));
        let own = match assembly {
            Some(assembly) => self.shown_of(path, assembly, room)?,
            None => true,
        };
        Ok(own && self.of_one_part(Some(shape), path))
    }

    /// The definition of the part the shape aspect `aspect` is of.
    fn part_of(&self, aspect: u64) -> Option<u64> {
        definition_of(self.ex, self.shape(aspect)?)
    }
}

/// The ends on components of the dimensions that are read, each with what gives its way.
pub(crate) fn placed_ends(ex: &Exchange) -> BTreeSet<u64> {
    let all = ex.in_id_order();
    let end = |p: &Param| {
        let id = p.as_ref_id()?;
        let e = all.get(id).filter(|e| e.has(COMPONENT_PATH))?;
        Some([Some(id), location_of(e)])
    };
    let mut placed: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
    for (id, e) in all.iter() {
        if ENTITIES.iter().any(|n| e.has(n)) {
            let p = attributes(e, "SHAPE_ASPECT_RELATIONSHIP", 0);
            let ends = [p.get(2), p.get(3)].into_iter().flatten().filter_map(end);
            let ends: Vec<u64> = ends.flatten().flatten().collect();
            if !ends.is_empty() {
                placed.insert(id, ends);
            }
        }
    }
    // Few files have one, and the read takes passes of its own.
    if placed.is_empty() {
        return BTreeSet::new();
    }
    // The whole read, as the room a dimension finds depends on the records before it.
    let read = super::read(ex);
    let kept = read.parts.iter().flat_map(|p| &p.ids.dimension_entities);
    let ends = kept.filter_map(|id| placed.get(id)).flatten();
    ends.copied().collect()
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;

    use super::*;

    /// A distance between two placements, behind `before` distances of the plate, each on a list
    /// of 200 faces. One past the room still takes a little of it, so a thousand leave none.
    fn ends(before: u32) -> Vec<u64> {
        let faces = vec!["#21"; 200].join(",");
        let mut text = format!(
            "ISO-10303-21;
HEADER;
FILE_DESCRIPTION((''),'2;1');
FILE_NAME('','',(''),(''),'','','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));
ENDSEC;
DATA;
#1=PRODUCT_DEFINITION('plate','',$,$);
#2=PRODUCT_DEFINITION_SHAPE('','',#1);
#3=PRODUCT_DEFINITION('pair','',$,$);
#4=PRODUCT_DEFINITION_SHAPE('','',#3);
#11=NEXT_ASSEMBLY_USAGE_OCCURRENCE('1','','',#3,#1,$);
#12=NEXT_ASSEMBLY_USAGE_OCCURRENCE('2','','',#3,#1,$);
#20=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#21),$);
#21=ADVANCED_FACE('',(),$,.T.);
#31=SHAPE_ASPECT('',$,#2,.T.);
#32=GEOMETRIC_ITEM_SPECIFIC_USAGE('','',#31,#20,#21);
#33=SHAPE_ASPECT('',$,#2,.T.);
#34=ITEM_IDENTIFIED_REPRESENTATION_USAGE('','',#33,#20,SET_REPRESENTATION_ITEM(({faces})));
#60=COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#11,#31);
#61=COMPONENT_PATH_SHAPE_ASPECT('',$,#4,.T.,#12,#31);
"
        );
        for id in 1000..1000 + before {
            writeln!(
                text,
                "#{id}=DIMENSIONAL_LOCATION('linear distance','',#33,#31);"
            )
            .unwrap();
        }
        text += "#9000=DIMENSIONAL_LOCATION('linear distance','',#60,#61);
ENDSEC;
END-ISO-10303-21;
";
        let ex = scx_p21::parse(&text).unwrap().exchange;
        placed_ends(&ex).into_iter().collect()
    }

    /// The ends of a dimension the read has no room for are not used, as it is not read.
    #[test]
    fn the_ends_used_are_those_of_the_dimensions_the_read_keeps() {
        assert_eq!(ends(1), [11, 12, 60, 61]);
        assert_eq!(ends(1_000), Vec::<u64>::new());
    }
}
