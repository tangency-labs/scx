// Written for solidcorex. Apache-2.0.
//! Which representations a file says are one shape, found once for a file.
//!
//! A relationship without a transformation says that its two representations are the same shape,
//! and such relationships join on: in chains, in rings, and in stars. The walk of the product tree
//! asks for all of a shape at every use of a part and at every mapped item, and a file needs a few
//! bytes for a representation and few for a use. So the groups they form are found in one pass
//! over the relationships, and each question about one is answered from them.
//!
//! The order the representations of a mapped shape are walked in is that of a search from the one
//! mapped ([`Searches`]): it is made once for each representation it starts at.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;
#[cfg(test)]
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_p21::Instance;
use scx_p21::product::ProductStructure;

/// The groups of a file's representations that are one shape each, and the shapes of its
/// definitions. Representations and definitions are indices into those of the
/// [`ProductStructure`] it was made from.
pub(crate) struct Related {
    /// The representations a relationship relates each to, each once, in the order of the
    /// relationships.
    links: Vec<Vec<usize>>,
    /// The group of each representation: the least one in it.
    group: Vec<usize>,
    /// The groups of each definition's shapes, ascending.
    parts: Vec<Vec<usize>>,
    /// What of that is so without going on through construction geometry.
    own: Own,
    /// How many representations were looked at to answer, which the tests bound.
    #[cfg(test)]
    looked_at: AtomicUsize,
}

impl Related {
    /// Those of `ps`; `get` gives the records of the file it is read from.
    pub(crate) fn new<'a>(
        get: impl Fn(u64) -> Option<&'a Instance>,
        ps: &ProductStructure,
    ) -> Self {
        let links = plain_links(get, ps);
        let group = groups(&links, |_| false);
        let own = Own::new(ps, &links, &group);
        let mut out = Self {
            links,
            group,
            parts: Vec::new(),
            own,
            #[cfg(test)]
            looked_at: AtomicUsize::new(0),
        };
        let groups = |shapes: &[usize]| {
            let mut groups: Vec<usize> = shapes.iter().map(|&s| out.group(s)).collect();
            groups.sort_unstable();
            groups.dedup();
            groups
        };
        out.parts = ps.definitions.iter().map(|d| groups(&d.shapes)).collect();
        out
    }

    /// The group of `rep`: the least representation that is one shape with it.
    pub(crate) fn group(&self, rep: usize) -> usize {
        self.group.get(rep).copied().unwrap_or(rep)
    }

    /// [`Self::group`] without going on through construction geometry, each of which is a group of
    /// its own.
    pub(crate) fn own_group(&self, rep: usize) -> usize {
        self.own.group(rep)
    }

    /// The representations a relationship relates to `rep`.
    pub(crate) fn links(&self, rep: usize) -> &[usize] {
        self.links.get(rep).map_or(&[][..], Vec::as_slice)
    }

    /// Whether `rep` is one of the representations of the shapes of `definition`.
    pub(super) fn is_of_part(&self, rep: usize, definition: usize) -> bool {
        self.parts
            .get(definition)
            .is_some_and(|groups| groups.binary_search(&self.group(rep)).is_ok())
    }

    /// Whether `rep` is `start` or one shape with it by relationships that do not go on through
    /// construction geometry: such a representation is met, and none is met from it. So this
    /// depends on which of the two is the start. Parts that share a sketch are not one shape.
    pub(super) fn is_own(&self, start: usize, rep: usize) -> bool {
        let group = self.own.group(start);
        self.own.group(rep) == group || self.own.met_from(rep).binary_search(&group).is_ok()
    }

    /// Whether construction geometry leads to some of `reps`, representations of one shape,
    /// whichever of them the start is.
    pub(super) fn sketched(&self, reps: &[usize]) -> bool {
        let first = reps.first().map(|&r| self.own.group(r));
        reps.iter()
            .any(|&r| Some(self.own.group(r)) != first || self.own.met_from.contains_key(&r))
    }

    /// [`Self::is_of_part`] without going on through construction geometry ([`Self::is_own`]).
    pub(super) fn is_of_part_itself(&self, rep: usize, definition: usize) -> bool {
        let groups = self
            .own
            .parts
            .get(definition)
            .map_or(&[][..], Vec::as_slice);
        let has = |group: usize| groups.binary_search(&group).is_ok();
        has(self.own.group(rep)) || self.own.met_from(rep).iter().any(|&g| has(g))
    }

    #[cfg(test)]
    pub(crate) fn looked_at(&self, more: usize) {
        self.looked_at.fetch_add(more, Ordering::Relaxed);
    }

    /// How many have been looked at.
    #[cfg(test)]
    pub(super) fn looked(&self) -> usize {
        self.looked_at.load(Ordering::Relaxed)
    }

    #[cfg(not(test))]
    #[allow(clippy::unused_self)]
    pub(crate) const fn looked_at(&self, _: usize) {}
}

/// The groups that relationships form without going on through construction geometry.
struct Own {
    /// The group of each representation: the least one in it. One of construction geometry is a
    /// group of its own.
    group: Vec<usize>,
    /// The groups that each of construction geometry is related to directly, ascending; those of
    /// construction geometry are not among them, as nothing is met from these.
    met_from: BTreeMap<usize, Vec<usize>>,
    /// The groups of each definition's shapes, ascending.
    parts: Vec<Vec<usize>>,
}

impl Own {
    /// Those of `links`, which without construction geometry have the groups `all`.
    fn new(ps: &ProductStructure, links: &[Vec<usize>], all: &[usize]) -> Self {
        let constructs = |rep: usize| ps.construction.binary_search(&rep).is_ok();
        let group = if ps.construction.is_empty() {
            all.to_vec()
        } else {
            groups(links, constructs)
        };
        let of = |reps: &mut dyn Iterator<Item = usize>| {
            let mut of: Vec<usize> = reps.filter_map(|r| group.get(r).copied()).collect();
            of.sort_unstable();
            of.dedup();
            of
        };
        let met_from = ps.construction.iter().map(|&sketch| {
            let near = links.get(sketch).into_iter().flatten().copied();
            (sketch, of(&mut near.filter(|&r| !constructs(r))))
        });
        let met_from = met_from.collect();
        let shapes = ps.definitions.iter().map(|d| &d.shapes);
        let parts = shapes.map(|s| of(&mut s.iter().copied())).collect();
        Self {
            group,
            met_from,
            parts,
        }
    }

    fn group(&self, rep: usize) -> usize {
        self.group.get(rep).copied().unwrap_or(rep)
    }

    /// The groups from which `rep`, of construction geometry, is met; none for any other.
    fn met_from(&self, rep: usize) -> &[usize] {
        self.met_from.get(&rep).map_or(&[][..], Vec::as_slice)
    }
}

/// The shapes a mapped item can copy: a group of [`Related`] each, or the part of one that is kept
/// apart from the rest of it, as an alternative of a part is from its main shape.
pub(super) struct Copies {
    /// The shape of each representation.
    of: Vec<usize>,
    /// The representations of each shape, ascending.
    members: Vec<Vec<usize>>,
    /// The representations of its own shape each is related to, in the order of the relationships.
    own: Vec<Vec<usize>>,
    /// Whether a search of each shape need look at its own representations only: they are joined
    /// among themselves, and no way out of the shape leads back to another of them. What a search
    /// passes outside then finds none of them, and leaves their order as it is.
    closed: Vec<bool>,
}

impl Copies {
    /// Those of `related`, two of one group kept apart where `apart` has another number for each.
    pub(super) fn new(related: &Related, apart: &[usize]) -> Self {
        let mut numbers = BTreeMap::new();
        let mut members: Vec<Vec<usize>> = Vec::new();
        let mut of = Vec::with_capacity(related.links.len());
        for rep in 0..related.links.len() {
            let new = members.len();
            let key = (related.group(rep), apart.get(rep));
            let shape = *numbers.entry(key).or_insert(new);
            if shape == new {
                members.push(Vec::new());
            }
            if let Some(all) = members.get_mut(shape) {
                all.push(rep);
            }
            of.push(shape);
        }
        let inside = |rep: usize| {
            let next = related.links(rep).iter().copied();
            next.filter(|&next| of.get(next) == of.get(rep)).collect()
        };
        let own: Vec<Vec<usize>> = (0..of.len()).map(inside).collect();
        let closed = closed(related, &of, &members, &own);
        Self {
            of,
            members,
            own,
            closed,
        }
    }

    /// The shape of `rep`.
    pub(super) fn shape(&self, rep: usize) -> usize {
        self.of.get(rep).copied().unwrap_or(usize::MAX)
    }

    /// What a mapped item of `rep` copies: it and those of its shape, ascending.
    pub(super) fn copied(&self, rep: usize) -> &[usize] {
        let members = self.members.get(self.shape(rep));
        members.map_or(&[][..], Vec::as_slice)
    }

    /// The representations of the shape of `start`, in the order a search from it finds them:
    /// those related to it, then those related to the first of these, and so on; and of which
    /// [`Duplicates`] it is not certain that they are placed as that order has them. Where the way can lead through other shapes, each
    /// relationship looked at is taken from `left`. Where that does not suffice for all, the search
    /// goes on until it has the listings of each of `duplicates` whose order counts; the rest follow
    /// in the order of the file, which then changes no placement.
    ///
    /// `seen` has for each representation the start of the last search that met it. No two searches
    /// with one such list have the same start, so what those before have met needs no clearing.
    /// It has a place for every one that can be met: [`plain_links`] relates only those of the file.
    fn search(
        &self,
        related: &Related,
        start: usize,
        left: &mut Left,
        seen: &mut Vec<usize>,
        duplicates: impl FnOnce() -> Rc<Duplicates>,
    ) -> (Vec<usize>, Unsettled) {
        let shape = self.shape(start);
        let closed = self.closed.get(shape) == Some(&true);
        let all = self.copied(start);
        let mut met = vec![start];
        let mut found = vec![start];
        // perf: with nothing to look for no list is made.
        if found.len() < all.len() {
            seen.resize(self.of.len(), usize::MAX);
            if let Some(seen) = seen.get_mut(start) {
                *seen = start;
            }
        }
        let mut duplicates = Some(duplicates);
        // Once the work for all does not suffice: the duplicates, and how many listings
        // of each are to be found yet, of those with any.
        let mut open: Option<(Rc<Duplicates>, BTreeMap<usize, usize>)> = None;
        let mut unsettled = Unsettled::default();
        let mut at = 0;
        while let Some(&r) = met.get(at).filter(|_| found.len() < all.len()) {
            at += 1;
            let next = if closed {
                self.own.get(r).map_or(&[][..], Vec::as_slice)
            } else {
                let next = related.links(r);
                if let Some(more) = left.all.checked_sub(next.len()) {
                    left.all = more;
                } else {
                    left.all = 0;
                    if let Some(duplicates) = duplicates.take() {
                        let of = duplicates();
                        let needed = of.all.iter().map(|d| d.needed).enumerate();
                        let mut needed = needed.collect();
                        for &r in &found {
                            of.found(r, &mut needed);
                        }
                        open = Some((of, needed));
                    }
                    let Some((of, needed)) = open.as_ref().filter(|o| !o.1.is_empty()) else {
                        break;
                    };
                    let Some(more) = left.duplicates.checked_sub(next.len()) else {
                        left.duplicates = 0;
                        for d in needed.keys().filter_map(|&d| of.all.get(d)) {
                            unsettled.first |= !d.in_order;
                            unsettled.order |= d.in_order;
                        }
                        break;
                    };
                    left.duplicates = more;
                }
                next
            };
            related.looked_at(next.len());
            for &next in next {
                let seen = seen.get_mut(next).filter(|seen| **seen != start);
                if let Some(seen) = seen {
                    *seen = start;
                    met.push(next);
                    if self.shape(next) == shape {
                        found.push(next);
                        if let Some((of, needed)) = &mut open {
                            of.found(next, needed);
                        }
                    }
                }
            }
        }
        if found.len() < all.len() {
            found.extend(all.iter().filter(|&&r| seen.get(r) != Some(&start)));
        }
        (found, unsettled)
    }
}

/// What several representations of one shape list so that the order of the listings changes what is
/// placed.
#[derive(Default)]
pub(super) struct Duplicates {
    all: Vec<Duplicate>,
    /// Those each representation lists, by their places in `all`.
    listed: BTreeMap<usize, Vec<usize>>,
}

struct Duplicate {
    /// How many of its listings a search has to find.
    needed: usize,
    /// Whether each listing can place it, so that the order of all counts. Otherwise one does.
    in_order: bool,
}

/// Which [`Duplicates`] a search did not settle.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Unsettled {
    /// Some that one listing places.
    pub(super) first: bool,
    /// Some whose listings count in their order.
    pub(super) order: bool,
}

/// One listing of [`Duplicates::new`].
pub(super) struct Listing<P, U> {
    /// What is listed (entity id).
    pub(super) item: u64,
    /// The representation that lists it.
    pub(super) rep: usize,
    /// How it is placed by that, where only the first listing places it.
    pub(super) place: Option<P>,
    /// The unit it is placed in by that, where each listing places it whose unit is not one with
    /// that of another that has placed it.
    pub(super) unit: Option<U>,
}

impl Duplicates {
    /// Those of `listings`. `one` says of two units, the lesser first, whether they are one; of
    /// three it can hold for the first two and the last two alone, so that all are placed or the
    /// one between them, by their order. `sketches` is whether construction geometry leads to
    /// some of the representations and not to others: a listing of the others then counts before
    /// one of those, so the first of all is not enough.
    pub(super) fn new<P: PartialEq, U: Ord + Copy>(
        listings: impl Iterator<Item = Listing<P, U>>,
        one: impl Fn(U, U) -> bool,
        sketches: bool,
    ) -> Self {
        struct Of<P, U> {
            reps: Vec<usize>,
            place: Option<P>,
            differ: bool,
            units: BTreeSet<U>,
        }
        let mut by_item: BTreeMap<u64, Of<P, U>> = BTreeMap::new();
        for listing in listings {
            let of = by_item.entry(listing.item).or_insert_with(|| Of {
                reps: Vec::new(),
                place: None,
                differ: false,
                units: BTreeSet::new(),
            });
            of.reps.push(listing.rep);
            of.units.extend(listing.unit);
            if of.place.is_none() {
                of.place = listing.place;
            } else {
                of.differ |= of.place != listing.place;
            }
        }
        let mut out = Self::default();
        for of in by_item.into_values() {
            // The one that is found last, or not found, is after all others: with all but one the
            // order of all is known.
            if of.differ {
                let needed = if sketches { of.reps.len() - 1 } else { 1 };
                out.add(&of.reps, needed, false);
            }
            let next = of.units.iter().skip(1);
            if of.units.iter().zip(next).any(|(&a, &b)| one(a, b)) {
                out.add(&of.reps, of.reps.len() - 1, true);
            }
        }
        out
    }

    fn add(&mut self, reps: &[usize], needed: usize, in_order: bool) {
        for &rep in reps {
            self.listed.entry(rep).or_default().push(self.all.len());
        }
        self.all.push(Duplicate { needed, in_order });
    }

    /// Takes the listings of `rep` from those `needed` of each duplicate, and the duplicates that
    /// need no more.
    fn found(&self, rep: usize, needed: &mut BTreeMap<usize, usize>) {
        for &d in self.listed.get(&rep).into_iter().flatten() {
            if let Some(n) = needed.get_mut(&d) {
                *n -= 1;
                if *n == 0 {
                    needed.remove(&d);
                }
            }
        }
    }
}

/// The relationships that searches whose way can lead through other shapes may look at yet.
struct Left {
    /// For the order of all representations of a shape.
    all: usize,
    /// After that, for the listings of its [`Duplicates`].
    duplicates: usize,
}

/// [`Copies::closed`], in one pass. Pieces of shapes that are joined inside are nodes, and the
/// relationships between them edges. A piece with one edge at most is taken away with its edge,
/// and so on. All edges of a piece that goes so are the only way between their two sides; it is
/// closed if it is all of its shape. One that stays may have a loop through it.
fn closed(
    related: &Related,
    of: &[usize],
    members: &[Vec<usize>],
    own: &[Vec<usize>],
) -> Vec<bool> {
    let mut piece: Vec<Option<usize>> = vec![None; own.len()];
    let mut pieces: Vec<Vec<usize>> = Vec::new();
    for start in 0..own.len() {
        let mut all = Vec::new();
        let mut todo = vec![start];
        while let Some(r) = todo.pop() {
            let Some(free) = piece.get_mut(r).filter(|p| p.is_none()) else {
                continue;
            };
            *free = Some(pieces.len());
            all.push(r);
            todo.extend(own.get(r).into_iter().flatten());
        }
        if !all.is_empty() {
            pieces.push(all);
        }
    }
    let outside = |piece: &[usize]| -> Vec<usize> {
        let next = piece.iter().flat_map(|&r| {
            let next = related.links(r).iter().copied();
            next.filter(move |&next| of.get(next) != of.get(r))
        });
        next.collect()
    };
    let mut edges: Vec<usize> = pieces.iter().map(|p| outside(p).len()).collect();
    let mut gone = vec![false; pieces.len()];
    let mut closed = vec![false; members.len()];
    let mut todo: Vec<usize> = (0..pieces.len()).collect();
    while let Some(p) = todo.pop() {
        let (Some(all), Some(gone)) = (pieces.get(p), gone.get_mut(p)) else {
            continue;
        };
        if *gone || edges.get(p).is_none_or(|&n| n > 1) {
            continue;
        }
        *gone = true;
        let shape = all.first().and_then(|&r| of.get(r)).copied();
        if let Some(shape) = shape
            && let Some(closed) = closed.get_mut(shape)
        {
            *closed = members.get(shape).map(Vec::len) == Some(all.len());
        }
        for next in outside(all) {
            if let Some(p) = piece.get(next).copied().flatten()
                && let Some(n) = edges.get_mut(p)
            {
                *n = n.saturating_sub(1);
                todo.push(p);
            }
        }
    }
    closed
}

/// The searches a walk has made, by the representation each starts at.
///
/// The walk bounds what they hold. It visits all that a search found before it asks for the next
/// beside it, and the visits have a limit, past which it asks for none; so what is held is at most
/// that many representations, one search more for each level of mapped items it is in, and the
/// shapes first met past the depth limit. These count no visit, but each shape comes there once, so
/// they are at most the representations of the file. The marks of what a search has met are a number
/// for each representation of the file, kept from one search to the next.
pub(super) struct Searches {
    made: BTreeMap<usize, Rc<[usize]>>,
    left: Left,
    /// The start of the last search that met each representation, `usize::MAX` if none did; empty
    /// before the first that looks for any. Each start is searched from once ([`Self::made`]).
    seen: Vec<usize>,
    /// The duplicates of each shape they were asked of.
    duplicates: BTreeMap<usize, Rc<Duplicates>>,
}

impl Searches {
    /// None yet, with `limit` relationships to look at for all of each shape and as many for its
    /// duplicates.
    pub(super) const fn new(limit: usize) -> Self {
        Self {
            made: BTreeMap::new(),
            left: Left {
                all: limit,
                duplicates: limit,
            },
            seen: Vec::new(),
            duplicates: BTreeMap::new(),
        }
    }

    /// What a mapped item of `rep` copies, in the order of a search from it as far as the limits
    /// let it be made ([`Copies::search`]): all of them are there either way. With it, the duplicates
    /// that may be placed in another way than that order has them; said when the search is made. `duplicates` has those of the representations given.
    pub(super) fn from(
        &mut self,
        related: &Related,
        copies: &Copies,
        rep: usize,
        duplicates: impl FnOnce(&[usize]) -> Duplicates,
    ) -> (Rc<[usize]>, Unsettled) {
        if let Some(found) = self.made.get(&rep) {
            return (Rc::clone(found), Unsettled::default());
        }
        let known = self.duplicates.entry(copies.shape(rep));
        let of = || Rc::clone(known.or_insert_with(|| Rc::new(duplicates(copies.copied(rep)))));
        let (found, unsettled) = copies.search(related, rep, &mut self.left, &mut self.seen, of);
        let found: Rc<[usize]> = found.into();
        self.made.insert(rep, Rc::clone(&found));
        (found, unsettled)
    }
}

/// The group of each representation, the least one that `links` join it to, where none is met
/// from one that `ends`.
fn groups(links: &[Vec<usize>], ends: impl Fn(usize) -> bool) -> Vec<usize> {
    let mut group: Vec<Option<usize>> = vec![None; links.len()];
    let mut todo = Vec::new();
    for least in 0..links.len() {
        if ends(least) {
            if let Some(own) = group.get_mut(least) {
                *own = Some(least);
            }
            continue;
        }
        todo.push(least);
        while let Some(r) = todo.pop() {
            let Some(free) = group.get_mut(r).filter(|g| g.is_none()) else {
                continue;
            };
            *free = Some(least);
            let next = links.get(r).into_iter().flatten().copied();
            todo.extend(next.filter(|&next| !ends(next)));
        }
    }
    group.into_iter().flatten().collect()
}

/// The representations related to each by a relationship without a transformation, each once, in
/// the order of the relationships.
pub(crate) fn plain_links<'a>(
    get: impl Fn(u64) -> Option<&'a Instance>,
    ps: &ProductStructure,
) -> Vec<Vec<usize>> {
    let mut plain: Vec<Vec<usize>> = vec![Vec::new(); ps.representations.len()];
    let mut joined: BTreeSet<(usize, usize)> = BTreeSet::new();
    // A relationship a CONTEXT_DEPENDENT_SHAPE_REPRESENTATION gives an occurrence places a
    // component; it does not say two representations are one shape, even without a
    // transformation, or where the occurrence itself was left out.
    for (i, link) in ps.links.iter().enumerate() {
        if link.transformation.is_some() || ps.placing.binary_search(&i).is_ok() {
            continue;
        }
        // Nor does one that ties construction geometry to a shape. A complex instance of it was
        // read as a plain relationship before it was told apart: it is walked still, for the
        // numbers of the bodies placed then, and what it leads to is told apart by the walk.
        if link.construction && !get(link.entity).is_some_and(Instance::is_complex) {
            continue;
        }
        let (a, b) = (link.rep_1, link.rep_2);
        if a == b || a.max(b) >= plain.len() || !joined.insert((a.min(b), a.max(b))) {
            continue;
        }
        for (one, other) in [(a, b), (b, a)] {
            if let Some(l) = plain.get_mut(one) {
                l.push(other);
            }
        }
    }
    plain
}

#[cfg(test)]
mod tests;
