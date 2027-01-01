// Written for solidcorex. Apache-2.0.
//! What the product tree does not have of a file's parts, where that may be a body: the uses of
//! parts it leaves out ([`uses`]), and which of what a shape lists brings a body ([`Bringing`]).
//! A total of bodies is one only where nothing with a body is missing.
//!
//! Solids and surface models are told apart ([`Kinds`]), as totals are of either alone.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::exchange::Param;
use scx_p21::product::{
    BodyKind, Definition, Item, ItemKind, MAX_ASSEMBLY_DEPTH, Node, Occurrence, ProductStructure,
    body_kind, body_of, representation_params,
};
use scx_p21::{Exchange, Instance};

use crate::products::related::Related;
use crate::products::{LackingUses, LeftOutUse, UseFault};
use crate::shapes::{Alternatives, given};
use crate::validation::is_occurrence;

/// Something of the solids and of the shell-based surface models; then of the face-based ones, of
/// the solids by construction, of the solids of trees, of the copies of solids, of the swept
/// discs and of the bodies of several types ([`Later`]), each of which are placed by a walk of their
/// own ([`TURNS`]).
pub(crate) type Kinds<T> = [T; 8];

/// None of them.
pub(crate) const NONE: Kinds<bool> = [false; 8];

/// All of them.
pub(crate) const ALL: Kinds<bool> = [true; 8];

/// The turns after the first ([`turn`]), and which kinds of body each has.
pub(crate) const TURNS: [(u8, Kinds<bool>); 6] = [
    (1, [false, false, true, false, false, false, false, false]),
    (2, [false, false, false, true, false, false, false, false]),
    (3, [false, false, false, false, true, false, false, false]),
    (5, [false, false, false, false, false, true, false, false]),
    (6, [false, false, false, false, false, false, true, false]),
    (
        SEVERAL_TYPES,
        [false, false, false, false, false, false, false, true],
    ),
];

/// The turn in which bodies of `kind` came to be read, 0 for those read from the start. What was
/// saved of a file names a body by its number, so those of a turn are numbered after all of the
/// turns before, and change nothing of what is read of them.
pub(crate) const fn turn(kind: BodyKind) -> u8 {
    match kind {
        BodyKind::FaceBasedSurfaceModel => 1,
        BodyKind::CsgSolid => 3,
        BodyKind::SolidReplica => 5,
        BodyKind::SweptDiskSolid => WITH_DISC,
        kind if kind.is_constructed() => 2,
        _ => 0,
    }
}

/// The turn of the solids of trees with an operation, by which the bodies alone are numbered: those
/// of the turn of their kind ([`turn`]) were read before them. A place was numbered for either.
pub(crate) const WITH_OPERATION: u8 = 4;

/// The turn of the swept discs, by which the solids of trees and the copies that one stands in are
/// numbered too: they were skipped before.
pub(crate) const WITH_DISC: u8 = 6;

/// The turn of the bodies written as several types, which were skipped before, whatever their kind.
/// By the count of the bodies read it is also that of a solid by construction that was skipped for one
/// of these in its tree, or in one before it, where that put what is read again past its limit; it had
/// its places all the same.
pub(crate) const SEVERAL_TYPES: u8 = 7;

/// The turn in which `e` came to be listed as a body ([`turn`]); `None` for anything else. One of
/// several types was known by its first alone: where that is a body's it had a place, read or not,
/// in the turn of that kind.
pub(crate) fn turn_of(e: &Instance) -> Option<u8> {
    let kind = body_of(e)?;
    if !e.is_complex() || kind.is_constructed() {
        return Some(turn(kind));
    }
    Some(body_kind(e.name()).map_or(SEVERAL_TYPES, turn))
}

/// The bodies of a file whose turn is not told by their kind, by entity: those of several types
/// ([`turn_of`]).
#[derive(Clone, Debug, Default)]
pub(crate) struct Later(BTreeMap<u64, u8>);

impl Later {
    /// None: the turn of every body is that of its kind.
    pub(crate) const NONE: Self = Self(BTreeMap::new());

    /// Those that the representations of `ps`, read from `ex`, list.
    pub(crate) fn of(ex: &Exchange, ps: &ProductStructure) -> Self {
        let mut later = BTreeMap::new();
        for item in ps.representations.iter().flat_map(|r| &r.items) {
            if matches!(item.kind, ItemKind::Body(_))
                && !later.contains_key(&item.entity)
                && let Some(e) = ex.get(item.entity).filter(|e| e.is_complex())
                && let Some(turn) = turn_of(e)
            {
                later.insert(item.entity, turn);
            }
        }
        Self(later)
    }

    /// The turn of body `#id`, of `kind`.
    pub(crate) fn turn(&self, id: u64, kind: BodyKind) -> u8 {
        self.0.get(&id).copied().unwrap_or_else(|| turn(kind))
    }

    /// The turn of `item`, 0 also for one that is no body.
    pub(crate) fn turn_of(&self, item: &Item) -> u8 {
        match item.kind {
            ItemKind::Body(kind) => self.turn(item.entity, kind),
            _ => 0,
        }
    }

    /// Whether `item` is a body that was not read from the start.
    pub(crate) fn is_new(&self, item: &Item) -> bool {
        self.turn_of(item) > 0
    }

    /// Which of them body `#id`, of `kind`, is.
    pub(crate) fn kinds(&self, id: u64, kind: BodyKind) -> Kinds<bool> {
        if self.turn(id, kind) == SEVERAL_TYPES {
            return [false, false, false, false, false, false, false, true];
        }
        is(kind)
    }
}

/// Whether a body of `kind` was not read from the start.
pub(crate) const fn is_new(kind: BodyKind) -> bool {
    turn(kind) > 0
}

/// Which of them a body of `kind` is.
const fn is(kind: BodyKind) -> Kinds<bool> {
    match kind {
        BodyKind::ShellBasedSurfaceModel => [false, true, false, false, false, false, false, false],
        BodyKind::FaceBasedSurfaceModel => [false, false, true, false, false, false, false, false],
        BodyKind::CsgSolid => [false, false, false, false, true, false, false, false],
        BodyKind::SolidReplica => [false, false, false, false, false, true, false, false],
        BodyKind::SweptDiskSolid => [false, false, false, false, false, false, true, false],
        kind if kind.is_constructed() => [false, false, false, true, false, false, false, false],
        _ => [true, false, false, false, false, false, false, false],
    }
}

/// Whether `kinds` has solids, and surface models, of either sort. A body of several types may be
/// either.
pub(crate) const fn either(kinds: Kinds<bool>) -> [bool; 2] {
    let [
        solids,
        shells,
        faces,
        constructed,
        trees,
        copies,
        discs,
        several,
    ] = kinds;
    let solids = solids || constructed || trees || copies || discs;
    [solids || several, shells || faces || several]
}

/// Which representations of a file bring a body: they list one, or a mapped item that copies one
/// of a shape that does. What is not known to bring none is said to bring every kind.
/// What only construction geometry leads to is no body of a part, so it brings none.
pub(crate) struct Bringing {
    /// The shape a mapped item of each representation copies, as a number.
    shape: Vec<usize>,
    /// Whether each such shape has a body.
    shapes: Vec<Kinds<bool>>,
    /// Whether each representation has.
    representations: Vec<Kinds<bool>>,
    /// The representation that a mapped item copies which did not read, where the file says.
    copies: BTreeMap<u64, usize>,
    /// The first item of a representation that is not in the file.
    absent: BTreeMap<usize, u64>,
    later: Later,
}

impl Bringing {
    /// Where nobody asks what is missing.
    pub(crate) const NONE: Self = Self {
        shape: Vec::new(),
        shapes: Vec::new(),
        representations: Vec::new(),
        copies: BTreeMap::new(),
        absent: BTreeMap::new(),
        later: Later::NONE,
    };

    /// `related` has the representations that are one shape, and `apart` tells the alternatives
    /// among them ([`crate::shapes::apart`]); `later` has the turns of its bodies.
    pub(crate) fn new(
        ex: &Exchange,
        ps: &ProductStructure,
        related: &Related,
        apart: &[usize],
        later: &Later,
    ) -> Self {
        let mut numbers: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        let mut shape = Vec::with_capacity(ps.representations.len());
        for (rep, &apart) in (0..ps.representations.len()).zip(apart) {
            let next = numbers.len();
            let own = related.own_group(rep);
            shape.push(*numbers.entry((own, apart)).or_insert(next));
        }
        let mut out = Self {
            shape,
            shapes: vec![NONE; numbers.len()],
            representations: vec![NONE; ps.representations.len()],
            copies: BTreeMap::new(),
            absent: BTreeMap::new(),
            later: later.clone(),
        };
        // The representations that list a mapped item of each shape.
        let mut listing: Vec<Vec<usize>> = vec![Vec::new(); out.shapes.len()];
        let mut bringing: Vec<(usize, Kinds<bool>)> = Vec::new();
        // An item that is not in the file is among what the structure left out.
        let whole = ps.left_out.is_empty();
        for (at, r) in ps.representations.iter().enumerate() {
            if ps.construction.binary_search(&at).is_ok() {
                continue;
            }
            if let Some(item) = (!whole).then(|| absent(ex, r.entity)).flatten() {
                out.absent.insert(at, item);
                bringing.push((at, ALL));
            }
            for item in &r.items {
                if matches!(item.kind, ItemKind::Unread(_))
                    && let Some(copied) = copied(ex, ps, item.entity)
                {
                    out.copies.insert(item.entity, copied);
                }
                match out.has(ps, item) {
                    Has::Body(kinds) => bringing.push((at, kinds)),
                    Has::Shape(shape) => {
                        if let Some(listing) = listing.get_mut(shape) {
                            listing.push(at);
                        }
                    }
                }
            }
        }
        while let Some((at, kinds)) = bringing.pop() {
            let new = newly(&mut out.representations, at, kinds);
            let Some(&shape) = out.shape.get(at) else {
                continue;
            };
            let new = newly(&mut out.shapes, shape, new);
            if new != NONE {
                let listing = listing.get(shape).into_iter().flatten();
                bringing.extend(listing.map(|&at| (at, new)));
            }
        }
        out
    }

    /// Whether representation `rep` brings a body.
    pub(crate) fn representation(&self, rep: usize) -> Kinds<bool> {
        self.representations.get(rep).copied().unwrap_or_default()
    }

    /// Whether `item` of a representation does.
    pub(crate) fn item(&self, ps: &ProductStructure, item: &Item) -> Kinds<bool> {
        match self.has(ps, item) {
            Has::Body(kinds) => kinds,
            Has::Shape(shape) => self.shapes.get(shape).copied().unwrap_or_default(),
        }
    }

    /// The first item that representation `rep` lists and that is not in the file.
    pub(crate) fn absent(&self, rep: usize) -> Option<u64> {
        self.absent.get(&rep).copied()
    }

    fn has(&self, ps: &ProductStructure, item: &Item) -> Has {
        let copied = match item.kind {
            ItemKind::Body(kind) => return Has::Body(self.later.kinds(item.entity, kind)),
            ItemKind::Mapped { map, .. } => ps.maps.get(map).map(|m| m.representation),
            ItemKind::Unread(_) => self.copies.get(&item.entity).copied(),
            _ => return Has::Body(NONE),
        };
        let shape = copied.and_then(|rep| self.shape.get(rep));
        shape.map_or(Has::Body(ALL), |&shape| Has::Shape(shape))
    }

    /// Whether each definition has a body in its main shape: what only an alternative of it has is
    /// in no total. `related` and `alternatives` tell the two apart ([`given`]).
    pub(crate) fn main(
        &self,
        ps: &ProductStructure,
        related: &Related,
        alternatives: &Alternatives,
    ) -> Vec<Kinds<bool>> {
        // By the group of those that are one shape.
        let mut groups = vec![NONE; self.representations.len()];
        for (rep, &kinds) in self.representations.iter().enumerate() {
            newly(&mut groups, related.own_group(rep), kinds);
        }
        let marked: BTreeSet<u64> = alternatives.iter().map(|&(d, _)| d).collect();
        let main = |d: &Definition| {
            let mut own = [NONE];
            if marked.contains(&d.entity) {
                // Its alternatives may be among those related to its main shape.
                let all = given(ps, d, related, alternatives).into_iter();
                for g in all.filter(|g| !g.alternative && !g.sketched) {
                    newly(&mut own, 0, self.representation(g.rep));
                }
            } else {
                for &shape in &d.shapes {
                    let of = groups.get(related.own_group(shape)).copied();
                    newly(&mut own, 0, of.unwrap_or_default());
                }
            }
            let [own] = own;
            own
        };
        ps.definitions.iter().map(main).collect()
    }
}

/// Whether each definition brings a body, in its main shape (`main`) or by what it places.
fn definitions(ps: &ProductStructure, main: &[Kinds<bool>]) -> Vec<Kinds<bool>> {
    let mut parents: Vec<Vec<usize>> = vec![Vec::new(); ps.definitions.len()];
    for o in ps.occurrences.iter().filter(|o| o.is_placement()) {
        if let Some(parents) = parents.get_mut(o.child) {
            parents.push(o.parent);
        }
    }
    let mut todo: Vec<(usize, Kinds<bool>)> = main.iter().copied().enumerate().collect();
    let mut brings = vec![NONE; ps.definitions.len()];
    while let Some((d, kinds)) = todo.pop() {
        let new = newly(&mut brings, d, kinds);
        if new != NONE {
            let parents = parents.get(d).into_iter().flatten();
            todo.extend(parents.map(|&parent| (parent, new)));
        }
    }
    brings
}

/// Sets `kinds` in `known` at `at`; those of them that were not.
fn newly(known: &mut [Kinds<bool>], at: usize, kinds: Kinds<bool>) -> Kinds<bool> {
    let mut new = NONE;
    let known = known.get_mut(at).into_iter().flatten();
    for ((known, is), new) in known.zip(kinds).zip(&mut new) {
        *new = is && !core::mem::replace(known, true);
    }
    new
}

/// What an item of a representation has of bodies.
enum Has {
    /// These, or they may be.
    Body(Kinds<bool>),
    /// Those of the shape of this number.
    Shape(usize),
}

/// The first item that representation `#rep` lists and that is not in the file.
fn absent(ex: &Exchange, rep: u64) -> Option<u64> {
    let items = representation_params(ex.get(rep)?)?.get(1)?.as_list()?;
    let mut items = items.iter().filter_map(Param::as_ref_id);
    items.find(|&item| ex.get(item).is_none())
}

/// The representation that mapped item `#item`, which did not read, copies.
fn copied(ex: &Exchange, ps: &ProductStructure, item: u64) -> Option<usize> {
    let map = ex.get(item)?.params().get(1)?.as_ref_id()?;
    let map = ex.get(map).filter(|m| m.name() == "REPRESENTATION_MAP")?;
    let rep = map.params().get(1)?.as_ref_id()?;
    let at = ps.representations.binary_search_by_key(&rep, |r| r.entity);
    at.ok()
}

/// The uses that are not among `nodes`, what `ps` expands to, by the node of the definition they
/// are in. `main` gives which parts have a body in their main shape ([`Bringing::main`]).
pub(crate) fn uses<'a>(
    ex: &Exchange,
    ps: &ProductStructure,
    nodes: &[Node],
    main: impl FnOnce() -> &'a [Kinds<bool>],
) -> Vec<LackingUses> {
    let mut placed: Vec<Vec<usize>> = vec![Vec::new(); nodes.len()];
    for n in nodes {
        if let Some((parent, o)) = n.parent.zip(n.occurrence)
            && let Some(placed) = placed.get_mut(parent)
        {
            placed.push(o);
        }
    }
    let all = within(ps, |_| true);
    let short = |(instance, node): (usize, &Node)| {
        let all = all.get(node.definition).map_or(0, Vec::len);
        let placed = placed.get(instance).map_or(0, Vec::len);
        (placed < all).then_some(instance)
    };
    let short: Vec<usize> = nodes.iter().enumerate().filter_map(short).collect();
    if short.is_empty() {
        return Vec::new();
    }
    // Those counted, and those that bring a body of a kind, apart: the first of each that is
    // missing is then found among as many as are not, and one more.
    let brings = definitions(ps, main());
    let brings = |o: &Occurrence| either(brings.get(o.child).copied().unwrap_or_default());
    let counted = within(ps, |o| is_occurrence(ex, o.entity));
    let mut counts = vec![false; ps.occurrences.len()];
    for &o in counted.iter().flatten() {
        if let Some(counts) = counts.get_mut(o) {
            *counts = true;
        }
    }
    let solids = within(ps, |o| brings(o)[0]);
    let sheets = within(ps, |o| brings(o)[1]);
    let lacking = |instance: usize| {
        let node = nodes.get(instance)?;
        let placed = placed.get(instance)?;
        let first = |of: &[Vec<usize>]| {
            let mut uses = of.get(node.definition)?.iter();
            let &o = uses.find(|o| placed.binary_search(o).is_err())?;
            let o = ps.occurrences.get(o)?;
            Some(LeftOutUse {
                occurrence: o.entity,
                why: fault(nodes, instance, o.child),
            })
        };
        let there = placed.iter().filter(|&&o| counts.get(o) == Some(&true));
        let all = counted.get(node.definition).map_or(0, Vec::len);
        Some(LackingUses {
            instance,
            counted: first(&counted),
            number: all.saturating_sub(there.count()),
            solids: first(&solids),
            sheets: first(&sheets),
        })
    };
    let some = |l: &LackingUses| [l.counted, l.solids, l.sheets] != [None; 3];
    short.into_iter().filter_map(lacking).filter(some).collect()
}

/// The uses in each definition that `keep` is true of, in order. A higher usage is none of them: it
/// names a placement that others make ([`Occurrence::is_placement`]), and has no node.
fn within(ps: &ProductStructure, keep: impl Fn(&Occurrence) -> bool) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = vec![Vec::new(); ps.definitions.len()];
    for (at, o) in ps.occurrences.iter().enumerate() {
        if let Some(uses) = out
            .get_mut(o.parent)
            .filter(|_| o.is_placement() && keep(o))
        {
            uses.push(at);
        }
    }
    out
}

/// Why `child` is not below node `at` ([`ProductStructure::instances`]).
fn fault(nodes: &[Node], at: usize, child: usize) -> UseFault {
    let up = |n: &&Node| n.parent.and_then(|p| nodes.get(p));
    let mut above = 0;
    for node in std::iter::successors(nodes.get(at), up) {
        if node.definition == child {
            return UseFault::Cyclic;
        }
        above += 1;
    }
    if above > MAX_ASSEMBLY_DEPTH {
        UseFault::TooDeep
    } else {
        UseFault::TooMany
    }
}
