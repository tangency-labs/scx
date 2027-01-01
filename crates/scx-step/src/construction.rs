// Written for solidcorex. Apache-2.0.
//! The construction geometry of a file's parts, a list of its own beside their bodies: what a
//! `CONSTRUCTIVE_GEOMETRY_REPRESENTATION` lists (CAx-IF recommended practice "Supplemental
//! Geometry" 1.3), the surfaces, curves, points, axes and sketches a design was made with.
//!
//! An item is listed with the part whose shape its representation is tied to, by its entity id
//! and its placement in that part ([`ConstructionItem`]). What a part's own representation lists
//! too stays a body or free geometry of the part as well.
//!
//! A surface model or a solid among it was read as a body of the file before. Its number then,
//! and those of the bodies about it, are kept ([`ImportedBody::number`](crate::ImportedBody)).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_num::key_bits;
use scx_num::math::Affine;
use scx_p21::error::Limit;
use scx_p21::product::{
    BodyKind, Item, ItemKind, Link, MAX_ASSEMBLY_DEPTH, MAX_VISITS, ProductStructure,
    Transformation, body_of,
};
use scx_p21::{Exchange, P21Error};

use crate::curves::{self, CurveSetKind, MAX_CURVE_SETS, PlacedCurves};
use crate::products::{Walk, World, after, composed, frame, mapped};
use crate::report::{ImportWarning, MappedFault};
use crate::shapes;
use crate::unused::{CURVES, SURFACES};
use crate::{Unplaced, tessellated};

/// The most items of construction geometry listed, of all parts together: parts may share a
/// representation, so without a bound a file could ask for the product of two of its counts.
/// Past it the rest are left out ([`ImportWarning::ConstructionLeftOut`]).
pub const MAX_CONSTRUCTION: usize = 100_000;

/// What an item of construction geometry is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConstructionKind {
    /// A solid or a surface model, read as an [`ImportedBody`](crate::ImportedBody) of
    /// [`Imported::construction`](crate::Imported::construction).
    Body(BodyKind),
    /// A surface, with bounds (a face or a shell) or without.
    Surface,
    /// A curve, with bounds (an edge) or without.
    Curve,
    /// A set of curves, points or surfaces, as a sketch is written.
    Set,
    /// A point.
    Point,
    /// A placement or an axis: a coordinate system.
    Placement,
    /// A tessellated item. Its triangles are in [`Import::meshes`](crate::Import::meshes), where
    /// they read.
    Tessellated,
    /// Any other entity.
    Other,
}

impl ConstructionKind {
    /// The kind of the entity `id`.
    fn of(ex: &Exchange, id: u64) -> Self {
        let Some(e) = ex.get(id) else {
            return Self::Other;
        };
        let is = |of: &dyn Fn(&str) -> bool| e.records().iter().any(|r| of(&r.name));
        if let Some(body) = body_of(e) {
            Self::Body(body)
        } else if is(&tessellated::is_name) {
            Self::Tessellated
        } else if is(&|n| n.contains("PLACEMENT")) {
            Self::Placement
        } else if is(&|n| n.ends_with("_SET")) {
            Self::Set
        } else if is(&|n| SURFACES.contains(&n)) {
            Self::Surface
        } else if is(&|n| CURVES.contains(&n)) {
            Self::Curve
        } else if is(&|n| n.ends_with("POINT") || n.starts_with("POINT_ON_")) {
            Self::Point
        } else {
            Self::Other
        }
    }
}

/// One item of a part's construction geometry.
#[derive(Clone, Debug, PartialEq)]
pub struct ConstructionItem {
    /// The item (entity id), as PMI names it too
    /// ([`FileItem::Geometry`](crate::pmi::FileItem::Geometry)).
    pub entity: u64,
    /// Its name.
    pub name: String,
    /// What it is.
    pub kind: ConstructionKind,
    /// The part (index into [`ProductTree::parts`](crate::ProductTree::parts)); `None` where
    /// the file ties its representation to no part's shape.
    pub part: Option<usize>,
    /// The representation that lists it here (entity id).
    pub representation: u64,
    /// The representation whose units its numbers are read in: the first that lists it, of the
    /// products' own if there is one, as with a body. One whose length unit does not read comes
    /// after those whose does.
    pub read_in: u64,
    /// The mapped items it is reached through, outermost first (entity ids).
    pub mapped_by: Vec<u64>,
    /// Where it is in the part's own frame (where relationships put its representation at
    /// several places, an entry for each), the item read in the units of
    /// [`read_in`](Self::read_in); [`ProductTree::construction_of`](crate::ProductTree::construction_of)
    /// gives it in the world.
    pub placement: World,
    /// The numbers it has among the file's bodies
    /// ([`ImportedBody::number`](crate::ImportedBody)): one for a solid or a surface model
    /// (several where its shells are read apart), none for any other item, nor for one that
    /// could not be read. Every use of an item shares the list.
    pub numbers: Arc<[usize]>,
}

/// The construction geometry of `walk`'s file by part, in the order of the parts, then of the
/// representations as they are tied, then of their items; what is tied to no part comes last.
/// With it, in the same order, the sets of curves the parts' own shapes list.
pub(crate) fn items(
    walk: &Walk<'_>,
    ex: &Exchange,
) -> (Vec<ConstructionItem>, Vec<PlacedCurves>, Vec<ImportWarning>) {
    let ps = walk.ps;
    let curves = curves::any(ps);
    if ps.construction.is_empty() && !curves {
        return Default::default();
    }
    let mut ties: Vec<Vec<(usize, Tie<'_>)>> = vec![Vec::new(); ps.representations.len()];
    let links = ps.links.iter().enumerate();
    let links = links.filter(|(i, _)| ps.placing.binary_search(i).is_err());
    let links = links.map(|(_, l)| (l.rep_1, l.rep_2, Tie::Link(l)));
    let items = ps.representations.iter().flat_map(|r| &r.items);
    let unread = items.filter(|i| matches!(i.kind, ItemKind::Unread(_)));
    let unread: BTreeSet<u64> = unread.map(|i| i.entity).collect();
    let mut unlocated = BTreeMap::new();
    let mut lost = Vec::new();
    for l in &ps.unlocated {
        if unread.contains(&l.entity) {
            unlocated.insert((l.from, l.entity), l.to);
        } else {
            lost.push((l.from, l.to, Tie::Lost(l.entity)));
        }
    }
    for (rep_1, rep_2, link) in links.chain(lost) {
        for (from, to) in [(rep_1, rep_2), (rep_2, rep_1)] {
            if ps.construction.binary_search(&to).is_ok()
                && let Some(ties) = ties.get_mut(from)
            {
                ties.push((to, link));
            }
        }
    }
    let mut list = List {
        walk,
        ex,
        ties,
        maps: maps(ps, &unlocated),
        unlocated,
        out: Vec::new(),
        sets: Vec::new(),
        curves: Vec::new(),
        seen: BTreeSet::new(),
        reached: vec![false; ps.representations.len()],
        listed: BTreeSet::new(),
        sets_listed: BTreeSet::new(),
        alternative: false,
        too_deep: BTreeSet::new(),
        cut: Vec::new(),
        unmapped: BTreeSet::new(),
        part: None,
        reach: Reach::default(),
    };
    let world = World::Placed(Affine::IDENTITY);
    if !ps.construction.is_empty() {
        list.parts();
        // What another one places is listed where that puts it, whichever stands first in the
        // file. What is left then is placed by one another, in a ring: the first of it starts.
        let placed = list.placed_by_others();
        for rings in [false, true] {
            for &rep in &ps.construction {
                if list.reached.get(rep) == Some(&false)
                    && (rings || placed.get(rep) == Some(&false))
                {
                    list.construction(rep, &world, &mut Vec::new());
                    list.leave_cut();
                }
            }
        }
    }
    let mut warnings = core::mem::take(&mut list.reach).warnings;
    if curves {
        // By a walk with a limit of its own, so that curves take nothing from the geometry above.
        // perf: a file with both goes through its parts' shapes twice.
        let of_sketches =
            core::mem::replace(&mut list.reached, vec![false; ps.representations.len()]);
        list.too_deep.clear();
        list.sets = sets(ps);
        list.parts();
        for rep in 0..list.sets.len() {
            if list.reached.get(rep) == Some(&false)
                && of_sketches.get(rep) == Some(&false)
                && list.sets.get(rep).is_some_and(|s| !s.is_empty())
            {
                list.curves(rep, &world, &[]);
            }
        }
        warnings.append(&mut list.reach.warnings);
    }
    (list.out, list.curves, warnings)
}

/// The sets of curves each representation that is no construction geometry lists, by their
/// places in it.
fn sets(ps: &ProductStructure) -> Vec<Vec<usize>> {
    let reps = ps.representations.iter().enumerate();
    reps.map(|(rep, r)| {
        if ps.construction.binary_search(&rep).is_ok() {
            return Vec::new();
        }
        let items = r.items.iter().enumerate();
        items
            .filter(|(_, i)| CurveSetKind::of_item(&i.kind).is_some())
            .map(|(k, _)| k)
            .collect()
    })
    .collect()
}

/// The mapped items of each representation, by their places in it.
fn maps(ps: &ProductStructure, unlocated: &BTreeMap<(usize, u64), usize>) -> Vec<Vec<usize>> {
    let reps = ps.representations.iter().enumerate();
    reps.map(|(rep, r)| {
        let is = |i: &Item| match i.kind {
            ItemKind::Mapped { .. } => true,
            ItemKind::Unread(_) => unlocated.contains_key(&(rep, i.entity)),
            _ => false,
        };
        let items = r.items.iter().enumerate();
        items.filter(|(_, i)| is(i)).map(|(k, _)| k).collect()
    })
    .collect()
}

/// What ties construction geometry to a representation.
#[derive(Clone, Copy)]
enum Tie<'a> {
    Link(&'a Link),
    /// A relationship (entity id) whose transformation cannot be read.
    Lost(u64),
}

/// A placement as a key: its matrix, `None` for what is not placed.
type Place = Option<[u64; 12]>;

fn place(world: &World) -> Place {
    let World::Placed(at) = world else {
        return None;
    };
    let mut key = [0; 12];
    let columns = [at.x_axis(), at.y_axis(), at.z_axis(), at.translation_part()];
    let numbers = columns.iter().flat_map(|v| [v.x, v.y, v.z]);
    for (key, n) in key.iter_mut().zip(numbers) {
        // `-0.0` is `0.0`.
        *key = key_bits(n);
    }
    Some(key)
}

/// What the walk has spent and said.
#[derive(Default)]
struct Reach {
    /// Ways and items looked at that are not listed.
    visits: usize,
    /// Whether [`MAX_VISITS`] or [`MAX_CONSTRUCTION`] has been met: nothing more is walked.
    full: bool,
    /// What was left out, in the order met.
    warnings: Vec<ImportWarning>,
}

/// An item, the mapped items it is reached through and where it was placed.
type Listed = (u64, Vec<u64>, Place);

/// The walk that lists construction geometry, from a part's own shape.
struct List<'a, 'w> {
    walk: &'w Walk<'a>,
    ex: &'a Exchange,
    /// The representations of construction geometry tied to each representation, with their
    /// relationships.
    ties: Vec<Vec<(usize, Tie<'a>)>>,
    maps: Vec<Vec<usize>>,
    /// What each mapped item whose placement cannot be read maps, by its representation.
    unlocated: BTreeMap<(usize, u64), usize>,
    out: Vec<ConstructionItem>,
    /// The sets of curves of each representation, by their places in it; empty while the
    /// construction geometry is listed.
    sets: Vec<Vec<usize>>,
    curves: Vec<PlacedCurves>,
    /// The representations gone through for the part, each through its mapped items and where it
    /// was placed.
    seen: BTreeSet<(usize, Vec<u64>, Place)>,
    /// The representations gone through for any part.
    reached: Vec<bool>,
    /// The items listed for the part, each through its mapped items and where it was placed.
    listed: BTreeSet<Listed>,
    /// The sets of curves listed for it likewise, each with whether an alternative lists it.
    sets_listed: BTreeSet<(bool, Listed)>,
    /// Whether the shape gone through is an alternative.
    alternative: bool,
    /// The representations (entity ids) said to be too deep.
    too_deep: BTreeSet<u64>,
    /// The same (indices), as far as they are not gone through another way.
    cut: Vec<usize>,
    /// The mapped items said to be left out.
    unmapped: BTreeSet<u64>,
    part: Option<usize>,
    reach: Reach,
}

impl List<'_, '_> {
    /// Goes through the shapes of every part, and leaves the walk at no part.
    fn parts(&mut self) {
        let (walk, world) = (self.walk, World::Placed(Affine::IDENTITY));
        for (part, definition) in walk.ps.definitions.iter().enumerate() {
            if self.reach.full {
                break;
            }
            self.of_part(Some(part));
            let mut reps = shapes::given(walk.ps, definition, walk.related, walk.alternatives);
            reps.retain(|g| !g.sketched);
            reps.sort_unstable_by_key(|g| g.rep);
            for given in reps {
                self.alternative = given.alternative;
                self.shape(given.rep, &world, &mut Vec::new());
            }
            self.alternative = false;
        }
        self.of_part(None);
        self.leave_cut();
    }

    fn of_part(&mut self, part: Option<usize>) {
        self.part = part;
        self.seen.clear();
        self.listed.clear();
        self.sets_listed.clear();
    }

    /// Whether the walk goes into `rep`: not a second time the same way to the same place, not too deep, and not
    /// past what one read walks.
    fn enters(&mut self, rep: usize, world: &World, via: &[u64]) -> bool {
        if self.reach.full {
            return false;
        }
        let id = self.entity(rep);
        // Every attempt counts, and only a way that is gone is kept.
        if !self.visits(id) {
            return false;
        }
        if via.len() > MAX_ASSEMBLY_DEPTH {
            if self.too_deep.insert(id) {
                self.cut.push(rep);
                let limit = MAX_ASSEMBLY_DEPTH;
                let error = P21Error::from(Limit::TooDeep { id, limit });
                self.reach.warnings.push(left_out(error));
            }
            return false;
        }
        if !self.seen.insert((rep, via.to_vec(), place(world))) {
            return false;
        }
        if let Some(reached) = self.reached.get_mut(rep) {
            *reached = true;
        }
        true
    }

    /// Marks what stands behind a way that was cut as gone through: it is a part's, left out and
    /// said, not geometry of no part.
    fn leave_cut(&mut self) {
        let mut open = core::mem::take(&mut self.cut);
        while let Some(rep) = open.pop() {
            #[cfg(test)]
            self.walk.step();
            match self.reached.get_mut(rep) {
                Some(reached) if !*reached => *reached = true,
                _ => continue,
            }
            // Each is marked once, so its own neighbours are enough.
            self.behind(rep, &mut open);
        }
    }

    /// Adds to `open` what `rep` leads to directly: what is tied to it, what its mapped items
    /// place and what is the same as it.
    fn behind(&self, rep: usize, open: &mut Vec<usize>) {
        open.extend(self.ties.get(rep).into_iter().flatten().map(|(to, _)| *to));
        self.mapped_from(rep, open);
        open.extend(self.walk.joined(rep));
    }

    /// Adds to `open` the representations the mapped items of `rep` place.
    fn mapped_from(&self, rep: usize, open: &mut Vec<usize>) {
        let ps = self.walk.ps;
        let Some(r) = ps.representations.get(rep) else {
            return;
        };
        for at in self.maps.get(rep).into_iter().flatten() {
            open.extend(r.items.get(*at).and_then(|i| match &i.kind {
                ItemKind::Mapped { map, .. } => Some(ps.maps.get(*map)?.representation),
                _ => self.unlocated.get(&(rep, i.entity)).copied(),
            }));
        }
    }

    /// Of the construction geometry not gone through yet, what a mapped item of another of it
    /// leads to.
    fn placed_by_others(&self) -> Vec<bool> {
        let mut open = Vec::new();
        for &rep in &self.walk.ps.construction {
            if self.reached.get(rep) == Some(&false) {
                self.mapped_from(rep, &mut open);
            }
        }
        let mut placed = vec![false; self.reached.len()];
        while let Some(rep) = open.pop() {
            match placed.get_mut(rep) {
                Some(placed) if !*placed => *placed = true,
                _ => continue,
            }
            self.behind(rep, &mut open);
        }
        placed
    }

    fn entity(&self, rep: usize) -> u64 {
        let reps = &self.walk.ps.representations;
        reps.get(rep).map_or(0, |r| r.entity)
    }

    /// Counts one more look at something of `id` that is not an item listed; `false` past
    /// [`MAX_VISITS`], after which nothing more is walked.
    fn visits(&mut self, id: u64) -> bool {
        if self.reach.full {
            return false;
        }
        self.reach.visits += 1;
        if self.reach.visits > MAX_VISITS {
            self.reach.full = true;
            let limit = MAX_VISITS;
            let error = P21Error::from(Limit::TooManyInstances { id, limit });
            self.reach.warnings.push(left_out(error));
        }
        !self.reach.full
    }

    /// Says, once, that the mapped item `item` is left out.
    fn unmapped(&mut self, item: u64, why: MappedFault) {
        if self.unmapped.insert(item) {
            let said = ImportWarning::MappedItemLeftOut { item, why };
            self.reach.warnings.push(said);
        }
    }

    /// The construction geometry tied to `rep`, one of the part's own shape placed by `world`,
    /// and to what its mapped items place.
    fn shape(&mut self, rep: usize, world: &World, via: &mut Vec<u64>) {
        if self.is_construction(rep) || !self.enters(rep, world, via) {
            return;
        }
        if self.sets.is_empty() {
            self.tied(rep, world, via);
        } else {
            self.curves(rep, world, via);
        }
        for k in 0..self.maps.get(rep).map_or(0, Vec::len) {
            if self.reach.full {
                return;
            }
            let at = self.maps.get(rep).and_then(|m| m.get(k));
            if let Some(&at) = at {
                self.mapped(rep, at, world, via, false);
            }
        }
    }

    /// The sets of curves `rep`, one of a part's own shape placed by `world`, lists.
    fn curves(&mut self, rep: usize, world: &World, via: &[u64]) {
        let Some(r) = self.walk.ps.representations.get(rep) else {
            return;
        };
        for k in 0..self.sets.get(rep).map_or(0, Vec::len) {
            if self.reach.full {
                return;
            }
            let at = self.sets.get(rep).and_then(|s| s.get(k));
            let Some(item) = at.and_then(|at| r.items.get(*at)) else {
                continue;
            };
            let placement = self.walk.sized(item.entity, r.entity, world);
            let set = (item.entity, via.to_vec(), place(&placement));
            if !self.sets_listed.insert((self.alternative, set)) {
                self.visits(r.entity);
                continue;
            }
            if self.curves.len() >= MAX_CURVE_SETS {
                let said = ImportWarning::CurveSetsLeftOut {
                    limit: MAX_CURVE_SETS,
                };
                if !self.reach.warnings.contains(&said) {
                    self.reach.warnings.push(said);
                }
                return;
            }
            self.curves.push(PlacedCurves {
                entity: item.entity,
                part: self.part,
                representation: r.entity,
                alternative: self.alternative,
                mapped_by: via.to_vec(),
                placement,
            });
        }
    }

    /// The construction geometry of `rep`, which `world` places, and what is tied to it in turn,
    /// however long the chain. Two ways to one representation that place it apart give two
    /// copies; a way back to one it came through gives none.
    fn construction(&mut self, rep: usize, world: &World, via: &mut Vec<u64>) {
        // Each representation gone into, and the way there: the one before (its place here).
        let mut way: Vec<(usize, Option<usize>)> = Vec::new();
        let mut entered = BTreeSet::new();
        let mut open = vec![(rep, *world, None)];
        while let Some((rep, world, before)) = open.pop() {
            if entered.contains(&rep) {
                let mut at = before;
                while let Some(&(through, before)) = at.and_then(|at| way.get(at)) {
                    if !self.visits(self.entity(rep)) {
                        return;
                    }
                    if through == rep {
                        break;
                    }
                    at = before;
                }
                if at.is_some() {
                    continue;
                }
            }
            if !self.enters(rep, &world, via) {
                continue;
            }
            entered.insert(rep);
            let here = way.len();
            way.push((rep, before));
            self.items(rep, &world, via);
            if self.reach.full {
                return;
            }
            let ties = self.ties.get(rep).into_iter().flatten().rev();
            open.extend(ties.map(|&(to, link)| (to, tie_placement(&world, link, to), Some(here))));
        }
    }

    /// The items `rep` lists.
    fn items(&mut self, rep: usize, world: &World, via: &mut Vec<u64>) {
        let ps = self.walk.ps;
        let Some(r) = ps.representations.get(rep) else {
            return;
        };
        for (k, item) in r.items.iter().enumerate() {
            if self.reach.full {
                return;
            }
            match &item.kind {
                ItemKind::Mapped { .. } => self.mapped(rep, k, world, via, true),
                ItemKind::Unread(why) => {
                    if self.visits(r.entity) && !self.unmapped.contains(&item.entity) {
                        self.unmapped(item.entity, MappedFault::Unread(why.clone()));
                    }
                    self.mapped(rep, k, world, via, true);
                }
                _ => {
                    let placement = self.walk.sized(item.entity, r.entity, world);
                    let listed = (item.entity, via.clone(), place(&placement));
                    if !self.listed.insert(listed) {
                        self.visits(r.entity);
                        continue;
                    }
                    if self.out.len() >= MAX_CONSTRUCTION {
                        self.reach.full = true;
                        let limit = MAX_CONSTRUCTION;
                        let said = ImportWarning::ConstructionLeftOut { limit };
                        self.reach.warnings.push(said);
                        return;
                    }
                    self.out.push(ConstructionItem {
                        entity: item.entity,
                        name: item.name.clone(),
                        kind: ConstructionKind::of(self.ex, item.entity),
                        part: self.part,
                        representation: r.entity,
                        read_in: self.walk.read_in(item.entity).unwrap_or(r.entity),
                        mapped_by: via.clone(),
                        placement,
                        numbers: Arc::default(),
                    });
                }
            }
        }
    }

    /// The representations of construction geometry tied to `rep`, of a part's own shape.
    fn tied(&mut self, rep: usize, world: &World, via: &mut Vec<u64>) {
        for k in 0..self.ties.get(rep).map_or(0, Vec::len) {
            if self.reach.full {
                return;
            }
            let tie = self.ties.get(rep).and_then(|t| t.get(k));
            if let Some(&(to, link)) = tie {
                self.construction(to, &tie_placement(world, link, to), via);
            }
        }
    }

    /// What the mapped item at `at` of `rep` places: `listed` where it stands among
    /// construction geometry, else of the part's own shape.
    fn mapped(&mut self, rep: usize, at: usize, world: &World, via: &mut Vec<u64>, listed: bool) {
        let ps = self.walk.ps;
        let item = ps.representations.get(rep).and_then(|r| r.items.get(at));
        let Some(item) = item else {
            return;
        };
        let entity = item.entity;
        let (to, world) = match &item.kind {
            ItemKind::Mapped { map, target } => {
                let Some(map) = ps.maps.get(*map) else {
                    return;
                };
                let world = mapped(world, target, &map.origin, entity);
                if world.is_none() && listed && self.visits(entity) {
                    self.unmapped(entity, MappedFault::NotFinite);
                }
                let nowhere = World::Unplaced(Unplaced::Degenerate { entity });
                (map.representation, world.unwrap_or(nowhere))
            }
            _ => match self.unlocated.get(&(rep, entity)) {
                Some(&to) => (to, unread(world, entity)),
                None => return,
            },
        };
        via.push(entity);
        for next in self.walk.shape_of(to) {
            if self.reach.full {
                break;
            }
            if listed {
                self.construction(next, &world, via);
            } else {
                self.shape(next, &world, via);
            }
        }
        via.pop();
    }

    fn is_construction(&self, rep: usize) -> bool {
        self.walk.ps.construction.binary_search(&rep).is_ok()
    }
}

/// Where what `link` ties to a shape placed by `world` is: with the shape itself, or moved by
/// the relationship's transformation, which takes `rep_1` into `rep_2`. `to` is the side of
/// the construction geometry.
fn tie_placement(world: &World, tie: Tie<'_>, to: usize) -> World {
    let link = match tie {
        Tie::Link(link) => link,
        Tie::Lost(entity) => return unread(world, entity),
    };
    let Some(transformation) = &link.transformation else {
        return *world;
    };
    let World::Placed(shape) = world else {
        return *world;
    };
    let forward = link.rep_1 == to;
    let local = match transformation {
        Transformation::Frame(f) => {
            frame(f).and_then(|f| if forward { Some(f) } else { f.inverse() })
        }
        Transformation::Items { item_1, item_2, .. } => {
            let (from, onto) = if forward {
                (item_1, item_2)
            } else {
                (item_2, item_1)
            };
            frame(onto)
                .zip(frame(from).and_then(|f| f.inverse()))
                .and_then(|(onto, from)| after(&onto, &from))
        }
    };
    local.map_or(
        World::Unplaced(Unplaced::Degenerate {
            entity: link.entity,
        }),
        |local| composed(shape, &local, link.entity),
    )
}

/// Where what `entity` places in `world` is, its placement not read.
fn unread(world: &World, entity: u64) -> World {
    match world {
        World::Placed(_) => World::Unplaced(Unplaced::Unread { entity }),
        unplaced @ World::Unplaced(_) => *unplaced,
    }
}

fn left_out(error: P21Error) -> ImportWarning {
    ImportWarning::AssemblyLeftOut(Box::new(error))
}
