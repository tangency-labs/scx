// Written for solidcorex. Apache-2.0.
//! The numbers of a file's bodies and faces (PF13036, D210), and what became of each face the
//! file lists.
//!
//! Under [`Numbering::File`] a number is a place in a list of the file, counted from its text
//! before anything is decided about what reads or builds:
//!
//! - **Bodies.** The representations in id order, the items of each in its order, each solid or
//!   surface model the first time one lists it. A solid has one number, and a surface model one for
//!   each shell (or set of faces) it lists, as its shells may be read as one body or as several.
//! - **Faces.** The shells of the solid or model in its order, the faces of each in its order, one
//!   listed again counted again. A model read as several bodies has one count for all of them.
//!
//! The representations and the kinds of bodies counted are those [`representation_params`] and
//! [`body_kind`] knew when this rule was made. What either learns later must be numbered after all
//! of the places given here ([`BodyPlaces::listed`]), or the numbers of saved picks move.
//! A body of several types is such a one: it was known by its first alone ([`BodyPlaces::add_all`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Entity, EntityChanges, FaceId, Origin};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_p21::product::{BodyKind, body_kind, body_of, representation_params};
use scx_p21::{Exchange, Param};

use crate::geom::poll;
use crate::import::{BuildError, Built, Import};
use crate::products::{PlacedBody, ProductTree};
use crate::read::{Imported, ImportedBody};
use crate::skeleton::{ShellPlan, is_apart, own};
use crate::tessellated::PlacedMesh;

/// The rule by which the bodies of a file and the faces of each are numbered
/// ([`ImportedBody::number`], [`Built::face_numbers`]).
///
/// An application that saves such numbers saves the rule with them ([`code`](Self::code)) and
/// reads the file under it again: a number of one rule means nothing under another.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Numbering {
    /// The numbers 0.8.0 gave: the bodies and faces that were read, counted. A body 0.8.0 skipped, as
    /// one written as several types, has a number after all of those it read. One it read by the
    /// first of types that are not one body is left out now and leaves its number unused. A face
    /// 0.8.0 did not read has a number after all of those it did, and one it had that is left out
    /// now leaves its number unused ([`Built::face_numbers`]). Where it can't be told which face had
    /// a number, no face has it ([`Built::face_of_0_8`]).
    V0_8,
    /// The places in the file's own lists. A body or face left out leaves its number unused, and
    /// what the reader makes itself (the pieces of a split face, a wall it adds) is numbered after
    /// the last face the file lists. The default.
    #[default]
    File,
}

impl Numbering {
    /// The number an application saves for the rule. It never changes.
    #[must_use]
    pub const fn code(self) -> u32 {
        match self {
            Self::V0_8 => 1,
            Self::File => 2,
        }
    }

    /// The rule of the saved number `code`; `None` for one this version doesn't know.
    #[must_use]
    pub const fn from_code(code: u32) -> Option<Self> {
        match code {
            1 => Some(Self::V0_8),
            2 => Some(Self::File),
            _ => None,
        }
    }
}

/// Where a body stands in the file's lists: what its numbers and those of its faces are made of.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BodySource {
    numbering: Numbering,
    /// The faces its solid or model lists, by place: also those of its other bodies.
    listed: Arc<[u64]>,
    /// The places of those that are this body's, ascending.
    own: Vec<usize>,
    /// The body's numbers. Until the file's are given out, the places of its shells in the model.
    numbers: Vec<usize>,
    /// Whether the body is built by the rules of 0.8.0, to see which faces that kept
    /// ([`Self::as_in_0_8`]).
    as_in_0_8: bool,
}

impl BodySource {
    /// That of each body of `pieces`, all read from one solid or model.
    pub(crate) fn of_pieces<K>(numbering: Numbering, pieces: &[(K, Vec<ShellPlan>)]) -> Vec<Self> {
        let faces = || {
            let shells = pieces.iter().flat_map(|(_, shells)| shells);
            shells.flat_map(|s| &s.faces)
        };
        let mut listed = vec![0; faces().count()];
        for f in faces() {
            if let Some(slot) = listed.get_mut(f.place) {
                *slot = f.entity;
            }
        }
        // One list for all: a model may have many bodies.
        let listed: Arc<[u64]> = listed.into();
        (pieces.iter())
            .map(|(_, shells)| {
                let mut own: Vec<usize> = (shells.iter())
                    .flat_map(|s| s.faces.iter().map(|f| f.place))
                    .collect();
                own.sort_unstable();
                let mut numbers: Vec<usize> = shells.iter().map(|s| s.place).collect();
                numbers.sort_unstable();
                Self {
                    numbering,
                    listed: Arc::clone(&listed),
                    own,
                    numbers,
                    as_in_0_8: false,
                }
            })
            .collect()
    }

    /// The least of `places`, those of all the shells that make up the body this is of, which
    /// [`Self::of_shells`] numbers some of them by: looked for once for all the bodies made of them,
    /// a unit of `budget` for each. `None`, for nothing, where no number goes by it.
    ///
    /// # Errors
    ///
    /// [`BuildError::Cancelled`] and [`BuildError::Exhausted`].
    pub(crate) fn least_place(
        &self,
        places: impl Iterator<Item = usize>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, BuildError> {
        if self.numbering == Numbering::V0_8 || self.numbers.is_empty() {
            return Ok(None);
        }
        let mut least = None;
        for place in places {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            budget.charge(1).map_err(BuildError::Exhausted)?;
            least = Some(least.map_or(place, |l: usize| l.min(place)));
        }
        Ok(least)
    }

    /// That of a body of `some` of the shells that make up the body this is of. Under
    /// [`Numbering::V0_8`] such a body has the one number `counted`; under [`Numbering::File`]
    /// those of its shells, counted from the `least` place of them all ([`Self::least_place`]).
    /// Without one `some` are all of them.
    pub(crate) fn of_shells(
        &self,
        some: &[ShellPlan],
        least: Option<usize>,
        counted: usize,
    ) -> Self {
        let numbers = match (self.numbering, self.numbers.first()) {
            (_, None) => Vec::new(),
            (Numbering::V0_8, _) if counted == ImportedBody::UNNUMBERED => Vec::new(),
            (Numbering::V0_8, _) => vec![counted],
            (Numbering::File, Some(first)) => {
                let mut places: Vec<usize> = some.iter().map(|s| s.place).collect();
                places.sort_unstable();
                let least = least.or_else(|| places.first().copied());
                let least = least.unwrap_or_default();
                let of = |place: usize| first + place.saturating_sub(least);
                places.into_iter().map(of).collect()
            }
        };
        let faces = some.iter().flat_map(|s| &s.faces);
        let mut own: Vec<usize> = faces.map(|f| f.place).collect();
        own.sort_unstable();
        Self {
            numbering: self.numbering,
            listed: Arc::clone(&self.listed),
            own,
            numbers,
            as_in_0_8: self.as_in_0_8,
        }
    }

    /// This, of a body built by the rules of 0.8.0: what a later version reads is refused as it was
    /// then. Only the numbers of its faces are looked at, never the body.
    pub(crate) fn as_in_0_8(&self) -> Self {
        Self {
            numbering: self.numbering,
            listed: Arc::clone(&self.listed),
            own: Vec::new(),
            numbers: Vec::new(),
            as_in_0_8: true,
        }
    }

    /// Whether the body is built so ([`Self::as_in_0_8`]).
    pub(crate) const fn is_as_in_0_8(&self) -> bool {
        self.as_in_0_8
    }

    /// This, of a body that is none of an [`Imported`] file's.
    pub(crate) fn unnumbered(mut self) -> Self {
        self.numbers.clear();
        self
    }

    /// The rule the numbers are given by.
    #[must_use]
    pub const fn numbering(&self) -> Numbering {
        self.numbering
    }

    /// Every number the body has, ascending: more than one where several shells of a surface model
    /// are one body. [`ImportedBody::number`] is the first. None for a body without a number
    /// ([`ImportedBody::UNNUMBERED`]).
    #[must_use]
    pub fn numbers(&self) -> &[usize] {
        &self.numbers
    }

    /// How many faces the body's solid or surface model lists: the numbers from here on are of
    /// faces the reader made. None for a solid the file gives by its construction.
    #[must_use]
    pub fn listed(&self) -> usize {
        self.listed.len()
    }
}

/// The numbers of the file's solids and surface models, by entity: the first, and how many.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct BodyPlaces {
    of: BTreeMap<u64, (usize, usize)>,
    next: usize,
    /// The bodies of several types met, which are numbered after all others ([`Self::add_all`]).
    several: Vec<u64>,
}

impl BodyPlaces {
    /// Those the representations of `ex` list, whether anything uses the representation or not.
    ///
    /// These places are given out for good. A kind of representation or of body that is read only
    /// later is left out of this walk, and numbered by a second one after it.
    pub(crate) fn listed(ex: &Exchange) -> Self {
        let items = ex.instances().flat_map(|(_, e)| {
            let items = representation_params(e).and_then(|p| p.get(1)?.as_list());
            items.into_iter().flatten().filter_map(Param::as_ref_id)
        });
        let mut places = Self::default();
        places.add_all(
            ex,
            items.filter(|&id| ex.get(id).is_some_and(|e| body_of(e).is_some())),
        );
        places
    }

    /// Numbers `ids`, in turn. When this rule was made, an instance of several types had one number,
    /// whatever it lists, and none where its first type is no body's. The places of the others are
    /// still counted so; one that needs more, or had none, is numbered after them all, those of the
    /// file's unlisted topology with them ([`Self::number`]).
    pub(crate) fn add_all(&mut self, ex: &Exchange, ids: impl Iterator<Item = u64>) {
        for id in ids {
            let Some(e) = ex.get(id).filter(|e| is_apart(e)) else {
                self.add(ex, id);
                continue;
            };
            if body_kind(e.name()).is_some() {
                self.place(id, 1);
            }
            self.several.push(id);
        }
    }

    /// Numbers `id` after the others, where it has no number yet, or fewer than it needs.
    fn add(&mut self, ex: &Exchange, id: u64) {
        let shells = ex.get(id).and_then(|e| {
            // One whose first record has all the attributes was counted by it, whatever else it is.
            let kind = if is_apart(e) {
                body_of(e)
            } else {
                body_kind(e.name())
            };
            let model = match kind? {
                BodyKind::ShellBasedSurfaceModel => "SHELL_BASED_SURFACE_MODEL",
                BodyKind::FaceBasedSurfaceModel => "FACE_BASED_SURFACE_MODEL",
                _ => return None,
            };
            let (own, at) = if is_apart(e) {
                own(e, id, model, 1).ok()?
            } else {
                (e.params(), 1)
            };
            Some(own.get(at)?.as_list()?.len())
        });
        self.place(id, shells.unwrap_or(1).max(1));
    }

    /// Gives `id` the next `count` numbers, unless it has as many.
    fn place(&mut self, id: u64, count: usize) {
        if self.of.get(&id).is_none_or(|&(_, had)| had < count) {
            self.of.insert(id, (self.next, count));
            self.next += count;
        }
    }

    /// Gives every body of `lists` its numbers, and puts each list in their order.
    pub(crate) fn number(&mut self, ex: &Exchange, lists: [&mut Vec<ImportedBody>; 3]) {
        for id in core::mem::take(&mut self.several) {
            self.add(ex, id);
        }
        for list in lists {
            for b in &mut *list {
                self.add(ex, b.entity);
                let source = Arc::make_mut(&mut b.source);
                let (first, count) = self.of.get(&b.entity).copied().unwrap_or((0, 1));
                let sets = ex.get(b.entity).and_then(body_of);
                if sets == Some(BodyKind::FaceBasedSurfaceModel) {
                    // All its sets are the one shell.
                    source.numbers = (0..count).collect();
                } else if source.numbers.is_empty() {
                    source.numbers.push(0);
                } else if count == 1 {
                    // A solid's shells have the one number.
                    source.numbers = vec![0];
                }
                for n in &mut source.numbers {
                    *n += first;
                }
                b.number = source.numbers.first().copied().unwrap_or(first);
            }
            list.sort_by_key(|b| b.number);
        }
    }

    /// Gives every body of `lists` its number alone, as [`Numbering::V0_8`] counts them.
    pub(crate) fn as_counted(lists: [&mut Vec<ImportedBody>; 3]) {
        for b in lists.into_iter().flatten() {
            Arc::make_mut(&mut b.source).numbers = vec![b.number];
        }
    }

    /// The solid or model that has the number `number`.
    fn entity(&self, number: usize) -> Option<u64> {
        let has = |&(first, count): &(usize, usize)| (first..first + count).contains(&number);
        self.of.iter().find(|(_, of)| has(of)).map(|(&id, _)| id)
    }
}

/// Which placement of a body or mesh one is: the way to it through the file's product structure, by the
/// entities written there. No two of [`ProductTree::placed`] with one body have the same, and
/// neither what else is read of the file nor the order it is read in changes it. In the order of
/// the ids, the outermost first.
///
/// It is for the same file text, as the numbers are.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Occurrence {
    /// The `PRODUCT_DEFINITION` of the outermost assembly, or of the part where none uses it.
    pub root: u64,
    /// The assembly occurrences from there to the part, outermost first; none for the part itself.
    pub uses: Vec<u64>,
    /// The mapped items from the part's shape to the body, outermost first
    /// ([`PlacedBody::mapped_by`]).
    pub mapped_by: Vec<u64>,
}

impl ProductTree {
    /// Which placement `placed`, one of this tree, is. `None` where its instance is not of this
    /// tree.
    #[must_use]
    pub fn occurrence(&self, placed: &PlacedBody) -> Option<Occurrence> {
        self.way(placed.instance, &placed.mapped_by)
    }

    /// Which placement of its mesh `placed`, one of this tree, is. A mesh has no body number: its
    /// key is its entity ([`PlacedMesh::mesh`]) and this. `None` where its instance is not of this
    /// tree; a mesh no part places has no [`PlacedMesh`], so its entity alone is its key.
    ///
    /// No two placements of a mesh in one shape ([`PlacedMesh::shape`] says which) have the same,
    /// but where representations of different length units list it: those differ in
    /// [`PlacedMesh::representation`]. The main shape and an alternative can both have it, too.
    #[must_use]
    pub fn mesh_occurrence(&self, placed: &PlacedMesh) -> Option<Occurrence> {
        self.way(placed.instance, &placed.mapped_by)
    }

    /// The way to what `instance` has through the mapped items `mapped_by`.
    fn way(&self, instance: usize, mapped_by: &[u64]) -> Option<Occurrence> {
        let mut at = instance;
        let mut uses = Vec::new();
        loop {
            let instance = self.instances.get(at)?;
            uses.extend(instance.by.as_ref().map(|by| by.entity));
            match instance.parent {
                // An instance stands after the one it is used in, so the way ends.
                Some(parent) if parent < at => at = parent,
                Some(_) => return None,
                None => {
                    uses.reverse();
                    return Some(Occurrence {
                        root: self.parts.get(instance.part)?.definition,
                        uses,
                        mapped_by: mapped_by.to_vec(),
                    });
                }
            }
        }
    }
}

/// A body of the file where one placement puts it ([`Imported::all_placements`]).
#[derive(Clone, Debug)]
#[non_exhaustive]
pub struct BodyPlacement<'a> {
    /// The body's entity: a solid or a surface model.
    pub entity: u64,
    /// The body; `None` for one that was not read ([`Imported::skipped`]).
    pub body: Option<&'a ImportedBody>,
    /// The way to it: with [`number`](Self::number) the key of this placement. `None` for a body
    /// that is in no part's main shape, which is in the list once: one no product leads to, one of
    /// an alternative, of a layer or of construction geometry alone, one of the file's unlisted
    /// topology. Its number, or its entity, is its key.
    pub occurrence: Option<Occurrence>,
    /// Where that is; `None` where there is no [`occurrence`](Self::occurrence).
    pub placed: Option<&'a PlacedBody>,
    numbers: Numbers<'a>,
}

#[derive(Clone, Debug)]
enum Numbers<'a> {
    Read(&'a [usize]),
    Unread(Arc<[usize]>),
}

impl Numbers<'_> {
    fn get(&self) -> &[usize] {
        match self {
            Self::Read(n) => n,
            Self::Unread(n) => n,
        }
    }
}

impl BodyPlacement<'_> {
    /// The body's number ([`ImportedBody::number`]), also of one that was not read. `None` only
    /// for one not read under [`Numbering::V0_8`], which gives it no number.
    #[must_use]
    pub fn number(&self) -> Option<usize> {
        self.numbers().first().copied()
    }

    /// Every number of the body ([`BodySource::numbers`]). A surface model that was not read is one
    /// body here, with the numbers of all its shells.
    #[must_use]
    pub fn numbers(&self) -> &[usize] {
        self.numbers.get()
    }
}

/// The placements of one body, in the order of their occurrences.
type Ways<'a> = Vec<(Option<Occurrence>, &'a PlacedBody)>;

impl Imported {
    /// Every body of the file, read or not, at every place the parts' main shapes put it
    /// ([`ProductTree::placed`]), and once without a place where they put it nowhere
    /// ([`BodyPlacement::occurrence`]).
    ///
    /// No two have the same number and occurrence. They come in the order of the numbers, then of
    /// the occurrences: neither what is read or built nor the order of the lists of
    /// [`ProductTree`] changes which of two comes first. Save the number and the occurrence, not
    /// the place in this list: a surface model of several shells is one body or several. Under
    /// [`Numbering::V0_8`] the bodies that were not read, which have no number there, come last by
    /// their entities, and those that are not placed either are not in the list.
    pub fn all_placements(&self) -> impl Iterator<Item = BodyPlacement<'_>> {
        let mut ways: BTreeMap<u64, Ways<'_>> = BTreeMap::new();
        for p in &self.products.placed {
            let way = (self.products.occurrence(p), p);
            ways.entry(p.body).or_default().push(way);
        }
        for of in ways.values_mut() {
            of.sort_by(|a, b| a.0.cmp(&b.0));
        }
        let read = self.bodies.iter().chain(&self.layers);
        let mut all: Vec<BodyPlacement<'_>> = (read.chain(&self.construction))
            .map(|b| BodyPlacement {
                entity: b.entity,
                body: Some(b),
                occurrence: None,
                placed: None,
                numbers: Numbers::Read(b.source.numbers()),
            })
            .collect();
        let read: BTreeSet<u64> = all.iter().map(|b| b.entity).collect();
        let numbered = self.places.of.iter().map(|(&id, &of)| (id, of));
        // Those a rule without places left out.
        let placed = ways.keys().filter(|id| !self.places.of.contains_key(id));
        let unread = numbered.chain(placed.map(|&id| (id, (0, 0))));
        all.extend((unread.filter(|(id, _)| !read.contains(id))).map(
            |(entity, (first, count))| BodyPlacement {
                entity,
                body: None,
                occurrence: None,
                placed: None,
                numbers: Numbers::Unread((first..first + count).collect()),
            },
        ));
        all.sort_by_key(|b| (b.number().is_none(), b.number(), b.entity));
        let ways: BTreeMap<u64, Arc<Ways<'_>>> =
            ways.into_iter().map(|(id, w)| (id, Arc::new(w))).collect();
        // Made one by one: a model of many bodies may be placed many times.
        all.into_iter().flat_map(move |b| {
            let ways = ways.get(&b.entity).cloned();
            let count = ways.as_ref().map_or(1, |w| w.len());
            (0..count).map(move |k| {
                let way = ways.as_ref().and_then(|w| w.get(k));
                BodyPlacement {
                    occurrence: way.and_then(|w| w.0.clone()),
                    placed: way.map(|w| w.1),
                    ..b.clone()
                }
            })
        })
    }

    /// Every placement of the body that has the number `number`, read or not, among the bodies of
    /// the parts ([`ProductTree::placed`]), in the order of their occurrences.
    /// [`bodies`](Self::bodies) has a body once, however often it is placed: its number and an
    /// [`Occurrence`] name one placement. None for a body that is in no part's main shape
    /// ([`BodyPlacement::occurrence`]), and for one that was not read under [`Numbering::V0_8`].
    /// [`all_placements`](Self::all_placements) has those of all bodies in one pass.
    #[must_use]
    pub fn placements(&self, number: usize) -> Vec<(Occurrence, &PlacedBody)> {
        let read = || self.holding(&[number]).first().map(|b| b.entity);
        let Some(body) = self.places.entity(number).or_else(read) else {
            return Vec::new();
        };
        let placed = self.products.placements_of(body);
        let mut found: Vec<_> = placed
            .filter_map(|p| Some((self.products.occurrence(p)?, p)))
            .collect();
        found.sort_by(|a, b| a.0.cmp(&b.0));
        found
    }

    /// The bodies that have any of `numbers`, those a saved body had ([`BodySource::numbers`]).
    /// The saved body is the one given where there is one and it has the same numbers. Another
    /// answer says it changed: none, that it is not read; one with other numbers or several, that
    /// the shells of its surface model are now put together otherwise.
    ///
    /// This holds for the same file text. In a file that was changed a number may be that of
    /// another solid, and nothing here can tell: compare the shape. Each body comes once, however
    /// often it is placed ([`placements`](Self::placements)).
    #[must_use]
    pub fn holding(&self, numbers: &[usize]) -> Vec<&ImportedBody> {
        let wanted: BTreeSet<usize> = numbers.iter().copied().collect();
        let all = self.bodies.iter().chain(&self.layers);
        let mut found: Vec<_> = all
            .chain(&self.construction)
            .filter(|b| b.source.numbers.iter().any(|n| wanted.contains(n)))
            .collect();
        found.sort_by_key(|b| b.number);
        found
    }

    /// The solid or surface model of the file (its entity id) that has the body number `number`,
    /// read or not. `None` under [`Numbering::V0_8`], where only a body that was read has one.
    #[must_use]
    pub fn entity_numbered(&self, number: usize) -> Option<u64> {
        self.places.entity(number)
    }
}

impl Import {
    /// The number of each body that was read and not built, of a part, a layer or construction
    /// geometry, ascending. The bodies of one surface model share its entity, by which
    /// [`Unbuilt`](crate::Unbuilt) names them.
    #[must_use]
    pub fn unbuilt_numbers(&self) -> Vec<usize> {
        let built: BTreeSet<usize> = self.all_built().iter().map(|b| b.number).collect();
        let read = self.read.bodies.iter().chain(&self.read.layers);
        let mut left: Vec<usize> = (read.chain(&self.read.construction))
            .map(|b| b.number)
            .filter(|n| !built.contains(n))
            .collect();
        left.sort_unstable();
        left
    }
}

/// How a face of a body came of the face it is made from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Made {
    /// It is that face.
    Itself,
    /// It is a piece of it, cut by the assembly.
    Piece,
    /// It is a wall the assembly added beside it.
    Wall,
}

/// The face a face of a body came of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FaceOrigin {
    /// Its place among the faces given to the [`Assembler`](crate::assemble::Assembler); of a body
    /// read from a file, its place in the lists of the solid or model.
    pub place: usize,
    /// How the body's face came of it.
    pub made: Made,
    /// The body's face.
    pub face: FaceId,
}

/// `origins` after `changes`: a face kept, cut, merged or made anew of others is followed to every
/// face that has a share of it.
///
/// Where the body was made anew of `changes`' operands ([`Origin::Operand`]), as sewing does, a new face
/// may have the id another one had before: it is that one only where its origins say so. An id that no
/// new face has is not told from a kept one there: the caller drops those the body has not.
pub(crate) fn followed(changes: &EntityChanges<FaceId>, origins: &[FaceOrigin]) -> Vec<FaceOrigin> {
    // Each face before, and those it is in now.
    let mut onto: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for &gone in &changes.removed {
        onto.entry(gone).or_default();
    }
    let mut takes = |from: &Origin, to: FaceId| {
        if let Origin::Face(from) | Origin::Operand(_, Entity::Face(from)) = from {
            onto.entry(*from).or_default().push(to);
        }
    };
    for (made, of) in &changes.created {
        of.iter().for_each(|of| takes(of, *made));
    }
    for m in &changes.merged {
        m.taken.iter().for_each(|of| takes(of, m.survivor));
    }
    for m in &changes.merged {
        for &gone in &m.absorbed {
            onto.entry(gone).or_default().push(m.survivor);
        }
    }
    for s in &changes.split {
        onto.entry(s.from).or_default().extend(&s.pieces);
    }
    // One that gave a share and is still there has the rest.
    let gone = changes
        .removed
        .iter()
        .chain(changes.split.iter().map(|s| &s.from));
    let gone: BTreeSet<FaceId> = (gone.chain(changes.merged.iter().flat_map(|m| &m.absorbed)))
        .copied()
        .collect();
    let mut out = Vec::with_capacity(origins.len());
    for &o in origins {
        let is_new = changes.origins(o.face).is_some();
        match onto.get_mut(&o.face) {
            None if is_new => {}
            None => out.push(o),
            Some(now) => {
                if !is_new && !gone.contains(&o.face) {
                    now.push(o.face);
                }
                now.sort_unstable();
                now.dedup();
                out.extend(now.iter().map(|&face| FaceOrigin { face, ..o }));
            }
        }
    }
    out
}

/// Pays from `work` for [`followed`]: a unit for each origin, each change and each face it names.
///
/// # Errors
///
/// [`BuildError::Exhausted`] and [`BuildError::Cancelled`].
pub(crate) fn pay_followed(
    changes: &EntityChanges<FaceId>,
    origins: &[FaceOrigin],
    stop: &Stop,
    work: &mut Budget,
) -> Result<(), BuildError> {
    stop.check().map_err(|_| BuildError::Cancelled)?;
    let lists = [
        origins.len(),
        changes.removed.len(),
        changes.created.len(),
        changes.merged.len(),
        changes.split.len(),
    ];
    for n in lists {
        work.charge(n as u64).map_err(BuildError::Exhausted)?;
    }
    let created = changes.created.iter().map(|(_, of)| of.iter().count());
    let merged = (changes.merged.iter()).map(|m| m.taken.len() + m.absorbed.len());
    let split = changes.split.iter().map(|s| s.pieces.len());
    for (k, n) in created.chain(merged).chain(split).enumerate() {
        poll(k, stop).map_err(|_| BuildError::Cancelled)?;
        work.charge(n as u64).map_err(BuildError::Exhausted)?;
    }
    Ok(())
}

/// The faces `changes` changed, took out or cut.
pub(crate) fn touched(changes: &EntityChanges<FaceId>) -> BTreeSet<FaceId> {
    let replaced = changes.replaced.iter().map(|r| r.0);
    let merged =
        (changes.merged.iter()).flat_map(|m| m.absorbed.iter().copied().chain([m.survivor]));
    let split = changes.split.iter().map(|s| s.from);
    let gone = changes.removed.iter().copied();
    replaced.chain(merged).chain(split).chain(gone).collect()
}

/// What became of a face the file lists ([`Built::source_faces`]).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Became {
    /// This one face of the body, which is no other's.
    Face(FaceId),
    /// These pieces. Each has a number of its own ([`Built::face_numbers`]), and none the face's.
    Split(Vec<FaceId>),
    /// This face of the body together with others the file lists, or with the same face listed
    /// again. No step of this version makes one face of two different ones: neither the sewing nor
    /// the heal joins neighbours, also where they lie on one surface.
    Joined {
        /// The body's face. It has the lowest number of those joined.
        face: FaceId,
        /// The numbers of all that are in it, this one's too, ascending: one list for all of them.
        numbers: Arc<[usize]>,
    },
    /// No face of the body: it was left out, or not read. The body's
    /// [`notes`](Built::notes) and [`surfaces`](Built::surfaces) say why where a rule did it.
    LeftOut,
}

/// A face the file lists, and what became of it ([`Built::source_faces`]).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct SourceFace {
    /// Its number: its place in the file's lists.
    pub number: usize,
    /// Its entity.
    pub entity: u64,
    /// What became of it.
    pub became: Became,
    /// Whether the import-time heal changed it ([`Note::Healed`](crate::Note::Healed),
    /// [`Note::CuspsHealed`](crate::Note::CuspsHealed)).
    pub healed: bool,
}

/// A face number to save ([`Built::saved_face`]), with how many faces the file listed for the body:
/// the numbers of pieces and walls are counted from there, so that among more or fewer faces they
/// name something else.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct SavedFace {
    /// The number ([`Built::face_numbers`]).
    pub number: usize,
    /// [`BodySource::listed`] of the body it was saved from.
    pub listed: usize,
}

/// What a saved face number is in a body read now ([`Built::find_face`]).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum FoundFace {
    /// A face the file lists in this body, and what became of it.
    Listed(SourceFace),
    /// A face the reader made: a piece of the face the file lists at `of`, or a wall beside it
    /// (`None` for a face that is of none). Which piece has which number may change with the
    /// version where that face is cut otherwise.
    Made {
        /// The body's face.
        face: FaceId,
        /// The number of the face it came of.
        of: Option<usize>,
    },
    /// A face the reader made once and does not make now, of the face the file lists at `of`.
    NotMade {
        /// The number of that face.
        of: usize,
    },
    /// A face of another body of the same surface model ([`Imported::holding`]).
    OfAnotherBody,
    /// The number is not of this file text: the body's solid or model listed another count of faces
    /// when it was saved.
    NotComparable {
        /// How many it lists now.
        listed: usize,
    },
    /// No face: the file's lists do not go so far, or the body has no lists.
    None,
}

/// What a number 0.8.0 gave a face is now ([`Built::face_of_0_8`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum OldFace {
    /// The face with that number.
    Face(FaceId),
    /// 0.8.0 had, or may have had, a face with that number, and no face of the body is known to be
    /// that one: it has to be picked again.
    Unresolved(Unresolved),
    /// The body has no such number, and had none in 0.8.0.
    None,
}

/// Why no face is known to be the one 0.8.0 gave a number ([`OldFace::Unresolved`]).
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum Unresolved {
    /// That face is left out of the body now. It may be in another one of its model
    /// ([`ImportWarning::ClosedShellsApart`](crate::ImportWarning::ClosedShellsApart)).
    LeftOut,
    /// The face the file lists is several faces, or one with others, now or in 0.8.0, and none of
    /// them is the only one with that surface and boundary.
    Cut,
    /// A curve or surface of the body is nested deeper than the reader goes
    /// ([`MAX_GEOM_DEPTH`](scx_p21::part42::read::MAX_GEOM_DEPTH)). 0.8.0 read some of those, by the
    /// order the file lists them in, so it isn't known which faces it had. All numbers of the body are
    /// unresolved.
    TooDeep,
    /// Which faces 0.8.0 gave was not found out: a build by its rules ran out of budget. All
    /// numbers of the body are unresolved. With a larger budget they may not be.
    OutOfBudget(Exhausted),
    /// By the rules of 0.8.0 the body is not built, not as surfaces either, so that it should have
    /// no numbers. All numbers of the body are unresolved.
    Refused(Box<BuildError>),
}

/// The faces of a body that had numbers in 0.8.0.
#[derive(Clone, Debug)]
pub(crate) enum OldFaces {
    /// Those it has, in their order, but for the ones left out.
    Counted,
    /// 0.8.0 gave `count`. What each of the file's faces that are in this body is now, by its number
    /// there; the others are not in this body.
    Given {
        count: usize,
        faces: BTreeMap<usize, OldFace>,
    },
    /// It isn't known which.
    Unknown(Unresolved),
}

/// The first number of a body's faces where it isn't known which numbers 0.8.0 gave: past all of
/// them, as no file has that many faces, and one a 32-bit integer holds.
pub(crate) const NOT_OF_0_8: usize = 1 << 30;

impl Built {
    /// The place, among the faces the file lists, of each face of the body and how many times it
    /// was made: the numbers under [`Numbering::File`].
    pub(crate) fn numbers_by_file(&self) -> Vec<usize> {
        let listed = self.source.listed.len();
        if listed == 0 {
            return (0..self.body.faces().len()).collect();
        }
        // A face made by the reader has the place it came of, plus this once for each it is after:
        // the numbers of one face's pieces do not depend on those of another's. The place past the
        // last is of what came of no face.
        let stride = listed + 1;
        let mut of_place: BTreeMap<usize, usize> = BTreeMap::new();
        for o in self.origins.iter().filter(|o| o.made != Made::Wall) {
            *of_place.entry(o.place).or_default() += 1;
        }
        let mut made: BTreeMap<(usize, bool), usize> = BTreeMap::new();
        let mut numbers: BTreeMap<FaceId, usize> = BTreeMap::new();
        for o in self.origins.iter().filter(|o| o.place < listed) {
            let wall = o.made == Made::Wall;
            let number = if o.made == Made::Itself && of_place.get(&o.place) == Some(&1) {
                o.place
            } else {
                // Pieces after an odd count of lists, walls after an even one.
                let count = made.entry((o.place, wall)).or_default();
                *count += 1;
                o.place + stride * (2 * *count - usize::from(!wall))
            };
            let n = numbers.entry(o.face).or_insert(number);
            *n = number.min(*n);
        }
        let mut of_none = 0;
        (self.body.faces())
            .map(|f| {
                numbers.get(&f.id()).copied().unwrap_or_else(|| {
                    of_none += 1;
                    listed + stride * (2 * of_none - 1)
                })
            })
            .collect()
    }

    /// Every face the file lists in this body, in the order of the numbers, and what became of it.
    /// Empty for a solid the file gives by its construction, and under [`Numbering::V0_8`], whose
    /// numbers are no places in the file.
    ///
    /// For an application that saved a pick by its number ([`find_face`](Self::find_face) asks for
    /// one): a face that is not [`Became::Face`] is no longer what was picked, or no longer it alone.
    #[must_use]
    pub fn source_faces(&self) -> Vec<SourceFace> {
        if self.source.numbering != Numbering::File {
            return Vec::new();
        }
        let mut at: BTreeMap<usize, Vec<&FaceOrigin>> = BTreeMap::new();
        for o in self.origins.iter().filter(|o| o.made != Made::Wall) {
            at.entry(o.place).or_default().push(o);
        }
        // A face listed again and made once is that one face.
        let entity = |place: usize| self.source.listed.get(place).copied().unwrap_or_default();
        let mut made_at: BTreeMap<u64, usize> = BTreeMap::new();
        for &place in at.keys() {
            made_at.entry(entity(place)).or_insert(place);
        }
        let stands = |place: usize| {
            if at.contains_key(&place) {
                Some(place)
            } else {
                made_at.get(&entity(place)).copied()
            }
        };
        let mut shares: BTreeMap<FaceId, Vec<usize>> = BTreeMap::new();
        for &place in &self.source.own {
            for o in stands(place).and_then(|p| at.get(&p)).into_iter().flatten() {
                shares.entry(o.face).or_default().push(place);
            }
        }
        // One list for all in a face: a file may list one face any number of times.
        let shares: BTreeMap<FaceId, Arc<[usize]>> = (shares.into_iter())
            .map(|(face, of)| (face, of.into()))
            .collect();
        let became = |place: usize| {
            let Some(of) = stands(place).and_then(|p| at.get(&p)) else {
                return Became::LeftOut;
            };
            match of.as_slice() {
                &[
                    &FaceOrigin {
                        made: Made::Itself,
                        face,
                        ..
                    },
                ] => match shares.get(&face) {
                    Some(numbers) if numbers.len() > 1 => Became::Joined {
                        face,
                        numbers: Arc::clone(numbers),
                    },
                    _ => Became::Face(face),
                },
                pieces => Became::Split(pieces.iter().map(|o| o.face).collect()),
            }
        };
        (self.source.own.iter())
            .map(|&number| SourceFace {
                number,
                entity: entity(number),
                became: became(number),
                healed: self.healed.contains(&number),
            })
            .collect()
    }

    /// What to save of the face `face` of the body, to find it by [`find_face`](Self::find_face);
    /// `None` where the body has no such face.
    #[must_use]
    pub fn saved_face(&self, face: FaceId) -> Option<SavedFace> {
        let mut numbered = self.body.faces().zip(self.face_numbers());
        let (_, number) = numbered.find(|(f, _)| f.id() == face)?;
        let listed = self.source.listed();
        Some(SavedFace { number, listed })
    }

    /// What the face `saved` is in this body, under [`Numbering::File`]. `None` under
    /// [`Numbering::V0_8`], which cannot tell.
    ///
    /// The answer is of the same file text. One that was changed is told only where it lists
    /// another count of faces for the body ([`FoundFace::NotComparable`]): with as many, a place may
    /// be another face, and only its shape says so.
    #[must_use]
    pub fn find_face(&self, saved: SavedFace) -> Option<FoundFace> {
        if self.source.numbering != Numbering::File {
            return None;
        }
        let listed = self.source.listed();
        if saved.listed != listed {
            return Some(FoundFace::NotComparable { listed });
        }
        let number = saved.number;
        if number < listed {
            let found = self.source_faces().into_iter().find(|f| f.number == number);
            return Some(found.map_or(FoundFace::OfAnotherBody, FoundFace::Listed));
        }
        let numbers = self.face_numbers();
        let mut faces = self.body.faces().zip(numbers);
        let face = faces.find(|(_, n)| *n == number).map(|(f, _)| f.id());
        let of = (listed > 0).then(|| number % (listed + 1));
        let of = of.filter(|of| *of < listed);
        Some(match (face, of) {
            (Some(face), of) => FoundFace::Made { face, of },
            (None, Some(of)) if self.source.own.binary_search(&of).is_ok() => {
                FoundFace::NotMade { of }
            }
            (None, Some(_)) => FoundFace::OfAnotherBody,
            (None, None) => FoundFace::None,
        })
    }
}

#[cfg(test)]
mod tests {
    use scx_brep::{Merge, Operand, Origins, Split};

    use super::*;

    fn id(k: u32) -> FaceId {
        FaceId::from_raw(k)
    }

    fn whole(place: usize, face: u32) -> FaceOrigin {
        FaceOrigin {
            place,
            made: Made::Itself,
            face: id(face),
        }
    }

    /// Faces merged into a kept one or into a new one, cut, taken out and left alone: each listed
    /// face is followed to every face that has a share of it.
    #[test]
    fn a_face_is_followed_to_every_face_with_a_share_of_it() {
        let mut changes = EntityChanges::<FaceId>::default();
        changes.merged.push(Merge {
            survivor: id(0),
            absorbed: vec![id(1)],
            taken: Vec::new(),
        });
        changes.split.push(Split {
            from: id(2),
            pieces: vec![id(2), id(10)],
        });
        changes.removed = vec![id(3), id(4), id(5)];
        let of = |k| Origin::Operand(Operand::from_raw(0), Entity::Face(id(k)));
        changes.created = vec![
            (id(10), Origins::new(vec![Origin::Face(id(2))])),
            (id(11), Origins::new(vec![of(3), of(4)])),
        ];
        let before: Vec<FaceOrigin> = (0..7).map(|k| whole(k as usize, k)).collect();
        let want = [(0, 0), (1, 0), (2, 2), (2, 10), (3, 11), (4, 11), (6, 6)];
        let want = want.map(|(place, face)| whole(place, face));
        assert_eq!(followed(&changes, &before), want);
        let touched: Vec<FaceId> = touched(&changes).into_iter().collect();
        assert_eq!(touched, [0, 1, 2, 3, 4, 5].map(id));
    }

    /// Four faces sewn without the second: the others are made anew, with the ids 0, 1 and 2. None of
    /// them is the face that had its id before, and the second is no face.
    #[test]
    fn a_new_face_is_not_the_one_that_had_its_id() {
        let mut changes = EntityChanges::<FaceId>::default();
        changes.created = [0, 2, 3]
            .into_iter()
            .zip(0..)
            .map(|(old, new)| {
                let of = Origin::Operand(Operand::from_raw(0), Entity::Face(id(old)));
                (id(new), Origins::new(vec![of]))
            })
            .collect();
        let before: Vec<FaceOrigin> = (0..4).map(|k| whole(k as usize, k)).collect();
        let want = [(0, 0), (2, 1), (3, 2)].map(|(place, face)| whole(place, face));
        let mut got = followed(&changes, &before);
        // The body has no fourth face.
        got.retain(|o| o.face != id(3));
        assert_eq!(got, want);
    }

    /// Following faces costs a unit for each origin, each change and each face a change names: that
    /// much is enough, one less ends it as spent, and a set stop as stopped.
    #[test]
    fn following_faces_is_paid_for() {
        for n in [1, 4, 400] {
            let mut changes = EntityChanges::<FaceId>::default();
            changes.split = (0..n)
                .map(|k| Split {
                    from: id(k),
                    pieces: vec![id(k), id(n + k)],
                })
                .collect();
            changes.removed = (0..n).map(|k| id(2 * n + k)).collect();
            let origins: Vec<FaceOrigin> = (0..n).map(|k| whole(k as usize, k)).collect();
            let pay = |limit, stop: &Stop| {
                pay_followed(&changes, &origins, stop, &mut Budget::new(limit))
            };
            let cost = 5 * u64::from(n);
            assert!(pay(cost, &Stop::new()).is_ok(), "{n}");
            let short = pay(cost - 1, &Stop::new());
            assert!(matches!(short, Err(BuildError::Exhausted(_))), "{n}");
            let stop = Stop::new();
            stop.set();
            let stopped = pay(cost, &stop);
            assert!(matches!(stopped, Err(BuildError::Cancelled)), "{n}");
        }
    }
}
