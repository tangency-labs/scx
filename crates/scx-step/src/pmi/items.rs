// Written for solidcorex (docs/research/100-step-pmi.md). Apache-2.0.
//! The items a shape aspect of a file stands for (CAx-IF recommended practice 4.1 §5.1.4, §6.4,
//! §6.5): those its usages name, those of its component aspects, or a centre of symmetry of what
//! it derives from. Aspects may lead to one another in any way, so each is gone through once, with
//! no recursion, and the centres of one feature, which may share faces, within a room.

use std::collections::BTreeSet;

use super::losses::Room;
use super::{COMPOSITES, FileItem, Reader, Skip, Why};
use crate::callouts::COMPONENT_PATH;

/// What a walk over the aspects of one feature has found.
struct Found<'l> {
    items: Vec<FileItem>,
    /// The entities of the items that are no centres, and the faces of each that is.
    entities: BTreeSet<u64>,
    centres: BTreeSet<Vec<u64>>,
    /// The aspects gone through.
    seen: BTreeSet<u64>,
    /// An aspect that names no item.
    missing: bool,
    /// Something was found that is in no item: a face of a centre that lacks another.
    in_part: bool,
    /// How many aspects and items more are looked at.
    left: &'l mut usize,
    /// The definition of the part every item has to be of; none where that is not asked.
    part: Option<u64>,
    /// The representations found to be of that part.
    shown: BTreeSet<u64>,
}

impl<'l> Found<'l> {
    fn new(left: &'l mut usize) -> Self {
        Self {
            items: Vec::new(),
            entities: BTreeSet::new(),
            centres: BTreeSet::new(),
            seen: BTreeSet::new(),
            missing: false,
            in_part: false,
            left,
            part: None,
            shown: BTreeSet::new(),
        }
    }

    /// The same for items that are all of the definition `part`, where there is one.
    fn of(part: Option<u64>, left: &'l mut usize) -> Self {
        Self {
            part,
            ..Self::new(left)
        }
    }

    /// Counts `n` at once: a list is counted before it is gathered or gone through, as its first
    /// member may end the walk and any number of walks may come by it. One that is more than
    /// there is left is not taken from it.
    fn visits(&mut self, n: usize) -> Why<()> {
        *self.left = self.left.checked_sub(n).ok_or(Skip::TooManyItems)?;
        Ok(())
    }

    /// The items `ids`, each once.
    fn take(&mut self, r: &Reader<'_>, ids: &[u64]) -> Why<()> {
        self.visits(ids.len())?;
        for &id in ids {
            let item = r.item(id)?;
            if self.entities.insert(id) {
                self.items.push(item);
            }
        }
        Ok(())
    }
}

impl Reader<'_> {
    /// The items of the shape aspect `aspect`, in file order, each once: those its usages
    /// name or, for a composite aspect with none (RP 4.1 §6.4, §6.5.2: a feature of several
    /// geometric elements, a group, all around, between), those of its component aspects.
    pub(super) fn items(&self, aspect: u64, room: &mut Room) -> Why<Vec<FileItem>> {
        self.items_on_part(None, aspect, room)
    }

    /// [`Reader::items`], each of which has to be of the definition `part` itself, where there is
    /// one: [`Skip::PlacementChain`] where the file says that one, by any usage it is found by, is
    /// of another part, such as one placed in `part`.
    pub(super) fn items_on_part(
        &self,
        part: Option<u64>,
        aspect: u64,
        room: &mut Room,
    ) -> Why<Vec<FileItem>> {
        let most = room.items.min(self.most_items);
        let mut left = most;
        let mut found = Found::of(part, &mut left);
        let walked = self.walk(aspect, &mut found, false);
        let (items, missing) = (found.items, found.missing);
        room.items -= most - left;
        // Whatever else is missing, and in whichever order they are found.
        if matches!(walked, Err(Skip::PlacementChain)) {
            return Err(Skip::PlacementChain);
        }
        if missing || (walked.is_ok() && items.is_empty()) {
            return Err(Skip::NoItems);
        }
        walked.map(|()| items)
    }

    /// [`Reader::items`], with every list on the way (the relationships of an aspect, the entries
    /// of its usages) taken from `left` before it is walked; `None` where one is more than that:
    /// then no more is taken, and nothing of what was found before is given.
    pub(crate) fn items_within(&self, aspect: u64, left: &mut usize) -> Option<Why<Vec<FileItem>>> {
        self.items_on_part_within(None, aspect, left)
    }

    /// [`Reader::items_within`], each item of the definition `part` itself, where there is one, as
    /// in [`Reader::items_on_part`]. What that takes to ask comes from `left` too.
    pub(super) fn items_on_part_within(
        &self,
        part: Option<u64>,
        aspect: u64,
        left: &mut usize,
    ) -> Option<Why<Vec<FileItem>>> {
        let mut found = Found::of(part, left);
        let walked = self.walk(aspect, &mut found, false);
        Some(match walked {
            Err(Skip::TooManyItems) => return None,
            _ if found.missing => Err(Skip::NoItems),
            Ok(()) if found.items.is_empty() => Err(Skip::NoItems),
            walked => walked.map(|()| found.items),
        })
    }

    /// The items of the shape aspect `aspect`, which may stand for nothing at all: none then, and
    /// a cause where only a part of it does, or where its components only lead to one another.
    /// What it goes through is taken from `left`.
    pub(super) fn items_or_nothing(&self, aspect: u64, left: &mut usize) -> Why<Vec<FileItem>> {
        let mut found = Found::new(left);
        self.walk(aspect, &mut found, false)?;
        if found.in_part || found.items.is_empty() != found.missing {
            return Err(Skip::NoItems);
        }
        Ok(found.items)
    }

    /// Goes through `aspect` and its components, in file order. In a centre's source another
    /// centre is no face. The first aspect counts one, any other by the relationship to it.
    fn walk(&self, aspect: u64, found: &mut Found<'_>, in_centre: bool) -> Why<()> {
        found.visits(1)?;
        let mut stack = vec![aspect];
        while let Some(aspect) = stack.pop() {
            if !found.seen.insert(aspect) {
                continue;
            }
            let e = self.get(aspect)?;
            if found.part.is_some() && e.has(COMPONENT_PATH) {
                return Err(Skip::PlacementChain);
            }
            if e.has("CENTRE_OF_SYMMETRY") {
                if in_centre {
                    return Err(Skip::CentreNotOfOneFace);
                }
                self.centre(aspect, found)?;
                continue;
            }
            if let Some(ids) = self.usages.get(&aspect) {
                self.own(aspect, found)?;
                found.take(self, ids)?;
                found.missing |= ids.is_empty();
                continue;
            }
            if COMPOSITES.iter().any(|n| e.has(n)) {
                found.visits(self.related.get(&aspect).map_or(0, Vec::len))?;
                let mut parts = self.components(aspect)?;
                if !parts.is_empty() {
                    parts.reverse();
                    stack.append(&mut parts);
                    continue;
                }
            }
            // A datum feature with neither: some writers name its items on the `DATUM` it
            // establishes (NIST ctc_02, ftc_06, stc_08).
            let mut named = false;
            if e.has("DATUM_FEATURE") {
                // They are counted: it is one of the composites.
                for d in self.related.get(&aspect).into_iter().flatten() {
                    if self.get(*d)?.has("DATUM")
                        && let Some(ids) = self.usages.get(d)
                    {
                        self.own(*d, found)?;
                        found.take(self, ids)?;
                        named |= !ids.is_empty();
                    }
                }
            }
            found.missing |= !named;
        }
        Ok(())
    }

    /// Asks that what the usages of `aspect` name is of the part `found` is for: the aspect does not
    /// say it is of another, nor by a way of its own, and no usage names a representation the file
    /// gives to others alone.
    fn own(&self, aspect: u64, found: &mut Found<'_>) -> Why<()> {
        let Some(part) = found.part else {
            return Ok(());
        };
        let placed = self.find(aspect).is_some_and(|e| e.has(COMPONENT_PATH));
        if placed || self.part_of(aspect).is_some_and(|of| of != part) {
            return Err(Skip::PlacementChain);
        }
        let named = self.representations.get(&aspect);
        let named = named.map_or(&[][..], Vec::as_slice);
        found.visits(named.len())?;
        for &rep in named {
            if found.shown.insert(rep) && !self.shown_of(rep, part, found.left)? {
                return Err(Skip::PlacementChain);
            }
        }
        Ok(())
    }

    /// The centre of symmetry `aspect`, of the face or the faces together that it derives from:
    /// those of one feature, or of several it has a relationship to each of (a slot's sides).
    /// Another centre may share some, so what this one has is its own.
    fn centre(&self, aspect: u64, found: &mut Found<'_>) -> Why<()> {
        let sources = self
            .derived_from
            .get(&aspect)
            .map_or(&[][..], Vec::as_slice);
        found.visits(sources.len())?;
        let mut own = Found::of(found.part, found.left);
        for source in sources {
            match self.usages.get(source) {
                Some(ids) => {
                    self.own(*source, &mut own)?;
                    own.missing |= ids.is_empty();
                    own.take(self, ids)?;
                }
                None => self.walk(*source, &mut own, true)?,
            }
        }
        let (items, missing) = (own.items, own.missing);
        if missing {
            found.missing = true;
            found.in_part |= !items.is_empty();
            return Ok(());
        }
        let faces = items
            .into_iter()
            .map(|i| match i {
                FileItem::Face(f) => Ok(f),
                _ => Err(Skip::CentreNotOfOneFace),
            })
            .collect::<Why<Vec<_>>>()?;
        if found.centres.insert(faces.clone()) {
            found.items.push(match faces.as_slice() {
                [] => return Err(Skip::CentreNotOfOneFace),
                [face] => FileItem::Centre(*face),
                _ => FileItem::CentreOf(faces),
            });
        }
        Ok(())
    }

    /// [`Reader::components`], counted in the read's `room` before they are gathered.
    pub(super) fn components_within(&self, aspect: u64, room: &mut Room) -> Why<Vec<u64>> {
        room.take(self.related.get(&aspect).map_or(0, Vec::len))?;
        self.components(aspect)
    }

    /// The component aspects of `aspect`: what it relates to, but the `DATUM` a datum feature
    /// establishes. One the file does not have is a cause: the others are not all of it.
    fn components(&self, aspect: u64) -> Why<Vec<u64>> {
        let mut out = Vec::new();
        for &m in self.related.get(&aspect).into_iter().flatten() {
            if !self.get(m)?.has("DATUM") {
                out.push(m);
            }
        }
        Ok(out)
    }

    /// The face, edge or vertex `id`.
    fn item(&self, id: u64) -> Why<FileItem> {
        let e = self.get(id)?;
        if e.has("ADVANCED_FACE") {
            Ok(FileItem::Face(id))
        } else if e.has("EDGE_CURVE") {
            Ok(FileItem::Edge(id))
        } else if e.has("VERTEX_POINT") {
            Ok(FileItem::Vertex(id))
        } else if super::SUPPLEMENTAL.iter().any(|n| e.has(n)) {
            Ok(FileItem::Geometry(id))
        } else {
            Err(Skip::NotAnItem { entity: id })
        }
    }
}
