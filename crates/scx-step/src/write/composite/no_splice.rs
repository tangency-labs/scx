// Written for solidcorex. Apache-2.0.
//! No-splice areas (CAx-IF Composite Materials 4.4, section 4.3, figure 34).

use std::collections::BTreeMap;

use scx_p21::part42::geom::Placement;
use scx_p21::part42::write as p42;

use super::{
    Basis, Composite, CompositeCause, Held, Outline, PlyKind, Record, WriteError, Writing,
    has_form, joinable, r, refs, s, writable,
};

/// The caller's key for one shape of one ply, kept with it across edits. It is no place in a list
/// and no STEP entity id, and the key of a deleted shape should not be given to another.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct PlyShapeId(pub u64);

/// A no-splice area, which edition 4 holds. One without its ply, outline or frame is left out with
/// a cause for each that is missing; the laminate and the other areas are written.
///
/// The practice says that a shape aspect may locate the area, and not of what. This writer's own
/// convention is an outline and a frame as the items of its representation, both in the part's
/// coordinates as the ply's shapes are: the frame does not move the outline.
#[derive(Clone, Debug)]
pub struct NoSpliceArea<'a> {
    /// The area's product definition id.
    pub id: &'a str,
    /// The key of the [`PlyShape`](super::PlyShape) the area is on. A key that two shapes have
    /// names neither, also where one of them is left out of the file. A ply made of pieces and a
    /// piece can each be named. A ply in the tables of two parts cannot, also where one of the tables
    /// is left out: the area would be of one of them, and nothing says of which.
    pub target: Option<PlyShapeId>,
    /// Its boundary in mm. The practice does not ask for a closed or a flat one (a ply can be
    /// curved), so neither is checked. The entity id in it is not used.
    pub outline: Option<Outline>,
    /// A frame that describes the area, in the part's coordinates before any placement of the part
    /// in an assembly.
    pub frame: Option<Placement>,
}

impl Held {
    /// Checks the areas, once it is known which tables are written and before the edition is
    /// chosen. A key counts on a ply that is left out too, and a part whose table is left out
    /// counts as one that has the ply: leaving out one of two must not move the area to the other.
    pub(crate) fn check_areas(&mut self, c: &Composite<'_>) {
        if c.no_splice_areas.is_empty() {
            return;
        }
        let parts = c.owners(|_| true);
        let written = c.owners(|i| self.holds(i));
        let mut targets = BTreeMap::new();
        for (i, p) in c.plies.iter().enumerate() {
            let part = parts
                .get(&i)
                .copied()
                .flatten()
                .filter(|_| p.kind == PlyKind::Ply && written.contains_key(&i));
            for key in p.shapes.iter().filter_map(|shape| shape.key) {
                targets.entry(key).and_modify(|v| *v = None).or_insert(part);
            }
        }
        for (area, a) in c.no_splice_areas.iter().enumerate() {
            let part = a.target.and_then(|k| targets.get(&k).copied().flatten());
            let mut keep = part;
            let mut omit = |cause| {
                self.left.push((part, Record::NoSpliceArea(area), cause));
                keep = None;
            };
            if part.is_none() {
                omit(CompositeCause::NoSplicePly { area });
            }
            if !a
                .outline
                .as_ref()
                .is_some_and(|o| joinable(o) && has_form(o))
            {
                omit(CompositeCause::NoSpliceOutline { area });
            }
            if !a.frame.is_some_and(|p| writable(&Basis::Placement(p))) {
                omit(CompositeCause::NoSpliceFrame { area });
            }
            self.areas.push(keep);
        }
    }
}

impl Writing<'_, '_> {
    /// Writes the areas: the shape of each is its ply's own representation, by which a reader
    /// finds the ply, and its outline and frame are an aspect of the area's shape.
    pub(super) fn no_splice_areas(
        &mut self,
        owner: &BTreeMap<usize, Option<usize>>,
    ) -> Result<(), WriteError> {
        for (area, a) in self.c.no_splice_areas.iter().enumerate() {
            let &(ply, target) = a
                .target
                .and_then(|k| self.targets.get(&k))
                .ok_or(CompositeCause::NoSplicePly { area })?;
            let formation = owner
                .get(&ply)
                .copied()
                .flatten()
                .and_then(|p| self.at.formations.get(p))
                .ok_or(CompositeCause::NoSplicePly { area })?;
            let outline = a
                .outline
                .as_ref()
                .ok_or(CompositeCause::NoSpliceOutline { area })?;
            let frame = a
                .frame
                .as_ref()
                .ok_or(CompositeCause::NoSpliceFrame { area })?;
            let d = self.definition("NO_SPLICE_AREA", a.id, "", *formation)?;
            let shape = self.simple("PRODUCT_DEFINITION_SHAPE", vec![s(""), s(""), r(d)])?;
            self.simple("SHAPE_DEFINITION_REPRESENTATION", vec![r(shape), r(target)])?;
            let items = [p42::placement(self.w, frame)?, self.outline(outline)?];
            let location = self.simple(
                "SHAPE_REPRESENTATION",
                vec![s(""), refs(&items), r(self.at.ctx)],
            )?;
            self.aspect(shape, "", location)?;
        }
        Ok(())
    }
}
