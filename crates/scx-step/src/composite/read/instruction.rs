// Written for solidcorex. Apache-2.0.
//! The instructions for a region of a ply (CAx-IF Composite Materials 4.4, section 4, figures 32
//! to 34) and the documents that specify them.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_p21::P21Error;
use scx_p21::exchange::{Instance, Param};
use scx_p21::part42::geom::{P3, Placement};

use super::super::Outline;
use super::super::instruction::{InstructionKind, Region, Rule, is_rule, rule};
use super::super::shape::is_curve;
use super::{PlyKind, Reading, UnreadKind, definition, product_of, representation, text};
use crate::skeleton::{self, wrong};

/// An instruction for a region of a ply, such as a `NO_SPLICE_AREA`. Its product definition shape
/// names a target representation. We can identify the ply when that very representation is given
/// to one ply alone. A table, similar material or a relationship to a specification is no
/// substitute.
///
/// The location is an aspect of the instruction's own shape. The outline, frame and point below
/// are its own items, in the units of their representation converted to mm. No assembly placement
/// is applied: [`ProductTree::instances`](crate::ProductTree::instances) has those of the part.
/// None of the ply's own geometry fills a
/// gap here.
#[derive(Clone, Debug, PartialEq)]
pub struct Instruction {
    /// The instruction (entity id).
    pub entity: u64,
    /// Which one it is, and so what it is to be located by ([`InstructionKind::region`]).
    pub kind: InstructionKind,
    /// The id of its definition, empty where the file leaves it blank.
    pub id: String,
    /// Its distinct target representations (entity ids), including broken links.
    pub targets: Vec<u64>,
    /// The definitions (entity ids) giving the same shape, even if a definition is missing.
    pub definitions: Vec<u64>,
    /// Index into [`Composites::plies`](crate::composite::Composites::plies), if unambiguous.
    pub ply: Option<usize>,
    /// Whether the file gives a location, and whether it reads.
    pub located: Located,
    /// The distinct aspect and representation pairs locating it, empty where none is given.
    pub locations: Vec<InstructionLocation>,
    /// The single curve, if it reads: an area's boundary, or a line's curve. This does not certify
    /// a closed or planar boundary.
    pub outline: Option<Arc<Outline>>,
    /// The single `AXIS2_PLACEMENT_3D` (entity id and placement), if it reads.
    pub frame: Option<(u64, Placement)>,
    /// The single `CARTESIAN_POINT` (entity id and coordinates), if it reads.
    pub point: Option<(u64, P3)>,
    /// The documents it is related to, in entity order; empty where none is given.
    pub documents: Vec<DocumentLink>,
}

/// Whether an [`Instruction`] is located. The practice leaves the location to the file, so one
/// that is not given is no fault of the file, unlike one that leads nowhere.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Located {
    /// The file gives no location.
    NotGiven,
    /// It gives one that is broken, ambiguous, or without what the instruction's
    /// [`Region`] needs.
    Unresolved,
    /// It has all its region needs.
    Read,
}

/// One shape aspect and its representation locating an instruction.
#[derive(Clone, Debug, PartialEq)]
pub struct InstructionLocation {
    /// The shape aspect (entity id).
    pub aspect: u64,
    /// Its representation (entity id).
    pub representation: u64,
    /// The item references as written, even to missing entities. A representation has a
    /// set of items: position alone cannot tell a missing frame from a missing curve.
    pub items: Vec<u64>,
}

/// A relationship of an instruction to the document that specifies it.
#[derive(Clone, Debug, PartialEq)]
pub struct DocumentLink {
    /// The `PRODUCT_DEFINITION_RELATIONSHIP` (entity id).
    pub entity: u64,
    /// The document; `None` where the relationship leads nowhere
    /// ([`UnreadKind::InstructionDocument`]).
    pub document: Option<Arc<Document>>,
}

/// A document as the file names it: a product of the category `document`, or one with a
/// definition made for a specification (`GUIDE_CURVE_LLAI_SPECIFICATION` and so on). Nothing is
/// looked up or opened by these names.
#[derive(Clone, Debug, PartialEq)]
pub struct Document {
    /// Its definition (entity id).
    pub definition: u64,
    /// Its product (entity id).
    pub product: u64,
    /// The product's id, empty where the file leaves it blank.
    pub id: String,
    /// The product's name.
    pub name: String,
    /// The id of its version.
    pub version: String,
}

/// What the other end of an instruction's relationship is: `None` for a definition that is no
/// document.
type Found = Result<Option<Arc<Document>>, P21Error>;

fn shape(e: &Instance) -> bool {
    e.records().iter().any(|r| {
        r.name.ends_with("SHAPE_REPRESENTATION") || r.name == "COMPOSITE_SHEET_REPRESENTATION"
    })
}

impl Reading<'_> {
    pub(super) fn instructions(&mut self) {
        let graph = self.graph;
        // The import gives none, so its own walk leaves their records to be named as unread.
        if graph.rules.is_empty() || self.geometry.dry {
            return;
        }

        // Index even dangling definitions. Filtering these out before checking uniqueness
        // could move an instruction to another ply that happens to share its shape. Another
        // instruction for the same ply gives that shape too, and is no ply.
        let mut owners = BTreeMap::<u64, BTreeSet<u64>>::new();
        for &d in graph.shapes.keys() {
            if !self.ex.get(d).is_some_and(is_rule) {
                for (_, property) in graph.shapes_of(d).filter(|(_, p)| p.shape_definition) {
                    owners.entry(property.representation).or_default().insert(d);
                }
            }
        }
        let mut documents = BTreeMap::new();
        let mut specifications = Vec::new();
        for &(entity, rule) in &graph.rules {
            let kind = match rule {
                Rule::Read(kind) => kind,
                Rule::Specification(name) => {
                    specifications.push((entity, name));
                    continue;
                }
                Rule::Named(name) => {
                    self.unread.say(entity, UnreadKind::Instruction(name));
                    continue;
                }
            };
            let mut of = Instruction {
                entity,
                kind,
                id: (self.ex.get(entity))
                    .map_or_else(String::new, |e| text(definition(e), 0).to_owned()),
                targets: Vec::new(),
                definitions: Vec::new(),
                ply: None,
                located: Located::NotGiven,
                locations: Vec::new(),
                outline: None,
                frame: None,
                point: None,
                documents: self.documents(entity, &mut documents),
            };
            let mut shapes = BTreeSet::new();
            let mut links = BTreeSet::new();
            for (shape, aspect, property) in graph
                .shape_links(entity)
                .filter(|(_, _, p)| p.shape_definition)
            {
                shapes.insert(shape);
                let rep = property.representation;
                // Count every contributing shape, but read and charge each link's items once.
                if !links.insert((aspect, rep)) {
                    continue;
                }
                let instance = match skeleton::get(self.ex, rep) {
                    Ok(e) => Some(e),
                    Err(why) => {
                        self.unread.say(rep, UnreadKind::of(why));
                        None
                    }
                };
                let Some(aspect) = aspect else {
                    of.targets.push(rep);
                    continue;
                };
                let mut location = InstructionLocation {
                    aspect,
                    representation: rep,
                    items: Vec::new(),
                };
                if let Some(list) = instance
                    .and_then(representation)
                    .and_then(|p| p.get(1))
                    .and_then(Param::as_list)
                {
                    // A partial list could make the first of several frames look unique.
                    if self.items.take(list.len()) {
                        location
                            .items
                            .extend(list.iter().filter_map(Param::as_ref_id));
                    } else {
                        self.unread.say(entity, UnreadKind::TooMany);
                    }
                }
                of.locations.push(location);
            }
            of.targets.sort_unstable();
            self.identify_ply(&mut of, &owners);
            // Never combine a target on one product definition shape with a location on another.
            self.locate(&mut of, shapes.len() == 1);
            let (outline, frame, point) = match kind.region() {
                Region::Area => (of.outline.is_some(), of.frame.is_some(), true),
                Region::Line => (of.outline.is_some(), true, true),
                Region::Point => (true, true, of.point.is_some()),
            };
            // An aspect without a representation is a location that leads nowhere.
            if outline && frame && point {
                of.located = Located::Read;
            } else if graph.has_aspect(entity) {
                of.located = Located::Unresolved;
            }
            for (read, what) in [
                (of.ply.is_some(), UnreadKind::InstructionPly),
                (outline, UnreadKind::InstructionOutline),
                (frame, UnreadKind::InstructionFrame),
                (point, UnreadKind::InstructionPoint),
            ] {
                if !read {
                    self.unread.say(entity, what);
                }
            }
            self.out.instructions.push(of);
        }
        for (entity, name) in specifications {
            if !documents.contains_key(&entity) {
                self.unread.say(entity, UnreadKind::Instruction(name));
            }
        }
    }

    /// The documents instruction `#entity` is related to; `known` has those met before, by their
    /// definition. A relationship to a definition that is no document is not one of these.
    fn documents(&mut self, entity: u64, known: &mut BTreeMap<u64, Found>) -> Vec<DocumentLink> {
        let mut out = Vec::new();
        let links = self.graph.related_to.get(&entity);
        for &(link, other) in links.into_iter().flatten() {
            let found = match other {
                Some(d) => match known.entry(d).or_insert_with(|| self.document(d)) {
                    Ok(None) => continue,
                    Ok(found) => found.clone(),
                    Err(why) => {
                        self.unread.say(d, UnreadKind::of(why.clone()));
                        None
                    }
                },
                None => None,
            };
            if found.is_none() {
                self.unread.say(link, UnreadKind::InstructionDocument);
            }
            out.push(DocumentLink {
                entity: link,
                document: found,
            });
        }
        out
    }

    /// The document whose definition `#d` is. A definition with a broken chain to its product is
    /// an error, since nothing says that it is no document.
    fn document(&self, d: u64) -> Found {
        let e = skeleton::get(self.ex, d)?;
        let own = matches!(rule(e), Some(Rule::Specification(_)));
        let formation = skeleton::reference(d, definition(e), 2)?;
        let version = skeleton::get(self.ex, formation)?;
        let expected = "a version of a product";
        let product = product_of(version).ok_or_else(|| wrong(version, formation, expected))?;
        let p = skeleton::get(self.ex, product)?;
        let of = self.graph.categories.get(&product);
        if !own && !of.is_some_and(|c| c.document) {
            return Ok(None);
        }
        let p = p
            .record("PRODUCT")
            .ok_or_else(|| wrong(p, product, "a product"))?;
        let version = version
            .record("PRODUCT_DEFINITION_FORMATION")
            .unwrap_or_else(|| version.params());
        Ok(Some(Arc::new(Document {
            definition: d,
            product,
            id: text(p, 0).to_owned(),
            name: text(p, 1).to_owned(),
            version: text(version, 0).to_owned(),
        })))
    }

    fn identify_ply(&mut self, of: &mut Instruction, owners: &BTreeMap<u64, BTreeSet<u64>>) {
        let mut found = BTreeSet::new();
        for rep in &of.targets {
            if let Some(definitions) = owners.get(rep) {
                if !self.steps.take(definitions.len()) {
                    self.unread.say(of.entity, UnreadKind::TooMany);
                    return;
                }
                found.extend(definitions);
            }
        }
        of.definitions = found.into_iter().collect();
        if let ([rep], [d]) = (of.targets.as_slice(), of.definitions.as_slice())
            && self.ex.get(*rep).is_some_and(shape)
            && let Some(&i) = self.plies.get(d)
            && self
                .out
                .plies
                .get(i)
                .is_some_and(|p| p.kind == PlyKind::Ply)
        {
            of.ply = Some(i);
        }
    }

    fn locate(&mut self, of: &mut Instruction, one_shape: bool) {
        let location = match of.locations.as_slice() {
            [location] if one_shape => Some(location),
            _ => None,
        };
        // Even when the location is ambiguous, each broken item link can be named.
        let mut curves = BTreeSet::new();
        let mut frames = BTreeSet::new();
        let mut points = BTreeSet::new();
        for &id in of.locations.iter().flat_map(|l| &l.items) {
            match skeleton::get(self.ex, id) {
                Err(why) => self.unread.say(id, UnreadKind::of(why)),
                Ok(_) if location.is_none() => {}
                Ok(item) if item.has("AXIS2_PLACEMENT_3D") => {
                    frames.insert(id);
                }
                Ok(item) if item.has("CARTESIAN_POINT") => {
                    points.insert(id);
                }
                Ok(item) if is_curve(item) => {
                    curves.insert(id);
                }
                Ok(_) => {}
            }
        }
        let Some(location) = location else {
            return;
        };
        let rep = location.representation;
        let Some(e) = self.ex.get(rep).filter(|e| shape(e)) else {
            return;
        };
        let context = representation(e)
            .and_then(|p| p.get(2))
            .and_then(Param::as_ref_id);
        if let Some(&id) = curves.first().filter(|_| curves.len() == 1) {
            match self.geometry.outline(context, id) {
                Ok(outline) => of.outline = Some(outline),
                Err(why) => self.unread.say(id, UnreadKind::of(why)),
            }
        }
        if let Some(&id) = frames.first().filter(|_| frames.len() == 1) {
            match self.geometry.placement(context, id) {
                Ok(frame) => of.frame = Some((id, frame)),
                Err(why) => self.unread.say(id, UnreadKind::of(why)),
            }
        }
        if let Some(&id) = points.first().filter(|_| points.len() == 1) {
            match self.geometry.point(context, id) {
                Ok(point) => of.point = Some((id, point)),
                Err(why) => self.unread.say(id, UnreadKind::of(why)),
            }
        }
    }
}
