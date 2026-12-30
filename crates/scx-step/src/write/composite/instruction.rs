// Written for solidcorex. Apache-2.0.
//! The instructions for a region of a ply (CAx-IF Composite Materials 4.4, section 4, figures 32
//! to 34) and the documents that specify them.

use std::collections::BTreeMap;

use scx_p21::exchange::Param;
use scx_p21::part42::geom::{P3, Placement};
use scx_p21::part42::write as p42;

use super::{
    Basis, Composite, CompositeCause, Exchanged, Held, Outline, PlyKind, Record, WriteError,
    Writing, has_form, joinable, r, reads, refs, s, writable,
};
use crate::composite::{InstructionKind, Region, SPECIFICATION};

/// The caller's key for one shape of one ply, kept with it across edits. It is no place in a list
/// and no STEP entity id, and the key of a deleted shape should not be given to another.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct PlyShapeId(pub u64);

/// An instruction for a region of a ply, which edition 4 holds. One without its ply, or without what
/// its kind is located by ([`InstructionKind::region`]), is left out with a cause for each that is
/// missing; the laminate and the other instructions are written. The rest of `outline`, `frame` and
/// `point` is written beside it where it is given.
///
/// The practice says that a shape aspect may locate it, and not of what. This writer's own
/// convention is an outline and a frame, a curve, or a point as the items of its representation, all
/// in the part's coordinates as the ply's shapes are: the frame does not move the others.
#[derive(Clone, Debug)]
pub struct Instruction<'a> {
    /// Which one it is.
    pub kind: InstructionKind,
    /// The instruction's product definition id.
    pub id: &'a str,
    /// The key of the [`PlyShape`](super::PlyShape) the instruction is on. A key that two shapes
    /// have names neither, also where one of them is left out of the file. A ply made of pieces and a
    /// piece can each be named. A ply in the tables of two parts cannot, also where one of the tables
    /// is left out: the instruction would be of one of them, and nothing says of which.
    pub target: Option<PlyShapeId>,
    /// An area's boundary, or a line's curve, in mm. The practice does not ask for a closed or a flat
    /// boundary (a ply can be curved), so neither is checked. The entity id in it is not used.
    pub outline: Option<Outline>,
    /// A frame that describes it, in the part's coordinates before any placement of the part in an
    /// assembly.
    pub frame: Option<Placement>,
    /// The point in the part (mm), before any assembly placement.
    pub point: Option<P3>,
    /// The document that specifies it. `None` is no omission: most have none.
    pub document: Option<Document<'a>>,
}

impl<'a> Instruction<'a> {
    /// The instruction `id` of kind `kind`, with nothing else said of it.
    #[must_use]
    pub const fn new(kind: InstructionKind, id: &'a str) -> Self {
        Self {
            kind,
            id,
            target: None,
            outline: None,
            frame: None,
            point: None,
            document: None,
        }
    }
}

/// A document by its product's id and name and the id of its version. Only these are written:
/// no file is looked up, read or stored. Instructions with the same three share one version, and
/// two versions with the same id and name are versions of one product.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Document<'a> {
    /// Its id.
    pub id: &'a str,
    /// Its name.
    pub name: &'a str,
    /// The id of its version.
    pub version: &'a str,
}

impl Held {
    /// Checks the instructions, once it is known which tables are written and before the edition is
    /// chosen. A key counts on a ply that is left out too, and a part whose table is left out counts
    /// as one that has the ply: leaving out one of two must not move an instruction to the other.
    pub(crate) fn check_instructions(&mut self, c: &Composite<'_>) {
        if c.instructions.is_empty() {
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
        for (instruction, i) in c.instructions.iter().enumerate() {
            let part = i.target.and_then(|k| targets.get(&k).copied().flatten());
            let mut keep = part;
            let mut omit = |cause| {
                self.left
                    .push((part, Record::Instruction(instruction), cause));
                keep = None;
            };
            // What the region does not need may be missing, and must write where it is given.
            let region = i.kind.region();
            let outline = i.outline.as_ref().map(|o| joinable(o) && has_form(o));
            let frame = i.frame.map(|p| writable(&Basis::Placement(p)));
            let point = i.point.map(has_place);
            if part.is_none() {
                omit(CompositeCause::InstructionPly { instruction });
            }
            if !outline.unwrap_or(region == Region::Point) {
                omit(CompositeCause::InstructionOutline { instruction });
            }
            if !frame.unwrap_or(region != Region::Area) {
                omit(CompositeCause::InstructionFrame { instruction });
            }
            if !point.unwrap_or(region != Region::Point) {
                omit(CompositeCause::InstructionPoint { instruction });
            }
            self.instructions.push(keep);
        }
    }
}

/// Whether the point has a form in the file.
fn has_place(p: P3) -> bool {
    reads(|w| p42::point(w, p), |r, id| r.point(id).is_ok())
}

/// The products, versions and definitions of the documents written so far.
#[derive(Default)]
struct Documents<'a> {
    /// By the id and the name.
    products: BTreeMap<(&'a str, &'a str), u64>,
    versions: BTreeMap<Document<'a>, u64>,
    definitions: BTreeMap<(Document<'a>, InstructionKind), u64>,
}

impl<'a> Writing<'a, '_> {
    /// Use the same representation as the ply, even if another ply looks identical.
    /// The location belongs to an aspect of the instruction's shape, not the ply's.
    pub(super) fn instructions(
        &mut self,
        owner: &BTreeMap<usize, Option<usize>>,
    ) -> Result<(), WriteError> {
        let mut documents = Documents::default();
        for (instruction, i) in self.c.instructions.iter().enumerate() {
            let &(ply, target) = i
                .target
                .and_then(|k| self.targets.get(&k))
                .ok_or(CompositeCause::InstructionPly { instruction })?;
            let formation = owner
                .get(&ply)
                .copied()
                .flatten()
                .and_then(|p| self.at.formations.get(p))
                .ok_or(CompositeCause::InstructionPly { instruction })?;
            let d = self.definition(i.kind.entity(), i.id, "", *formation)?;
            let shape = self.simple("PRODUCT_DEFINITION_SHAPE", vec![s(""), s(""), r(d)])?;
            self.simple("SHAPE_DEFINITION_REPRESENTATION", vec![r(shape), r(target)])?;
            // `Held` made sure that the kind has what it is located by.
            let mut items = Vec::new();
            if let Some(frame) = &i.frame {
                items.push(p42::placement(self.w, frame)?);
            }
            if let Some(outline) = &i.outline {
                items.push(self.outline(outline)?);
            }
            if let Some(point) = i.point {
                items.push(p42::point(self.w, point)?);
            }
            let location = self.simple(
                "SHAPE_REPRESENTATION",
                vec![s(""), refs(&items), r(self.at.ctx)],
            )?;
            self.aspect(shape, "", location)?;
            if let Some(document) = i.document {
                let specification = self.document(document, i.kind, &mut documents)?;
                self.simple(
                    "PRODUCT_DEFINITION_RELATIONSHIP",
                    vec![s(""), s(""), Param::Unset, r(d), r(specification)],
                )?;
            }
        }
        Ok(())
    }

    /// The definition of `document` that specifies instructions of `kind`: the schema has an
    /// entity for each, which is no part of the product structure.
    fn document(
        &mut self,
        document: Document<'a>,
        kind: InstructionKind,
        known: &mut Documents<'a>,
    ) -> Exchanged<u64> {
        if let Some(&d) = known.definitions.get(&(document, kind)) {
            return Ok(d);
        }
        let version = if let Some(&v) = known.versions.get(&document) {
            v
        } else {
            let own = (document.id, document.name);
            let product = if let Some(&p) = known.products.get(&own) {
                p
            } else {
                let p = self.of_category(document.id, document.name, "document")?;
                known.products.insert(own, p);
                p
            };
            let v = self.version(document.version, product)?;
            known.versions.insert(document, v);
            v
        };
        let name = format!("{}{SPECIFICATION}", kind.entity());
        let d = self.definition(&name, document.id, "", version)?;
        known.definitions.insert((document, kind), d);
        Ok(d)
    }
}
