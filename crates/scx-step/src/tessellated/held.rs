// Written for solidcorex. Apache-2.0.
//! Which items the file lists beside a solid, shell, wire or set that has them already, itself
//! or in a set of its own, at the same place.

use std::collections::{BTreeMap, BTreeSet};

use scx_p21::{Exchange, Instance, Param};

use super::MAX_LOOK_UPS;
use super::item::items_of;

/// The solids, shells, wires and sets that have an item the file lists too.
#[derive(Debug, Default)]
pub(crate) struct Holders {
    /// Those of each such item and of each such set in another, in id order.
    of: BTreeMap<u64, Vec<u64>>,
    /// Those of them that are in another.
    nested: BTreeMap<u64, Vec<u64>>,
    /// All of them that are listed.
    all: BTreeSet<u64>,
    /// The items that are asked about.
    items: BTreeSet<u64>,
    /// The items and the solids, shells, wires and sets that have them, each after those it has;
    /// none that has itself, however deep.
    order: Vec<u64>,
    /// The look-ups there are left.
    left: usize,
    /// Whether they did not suffice.
    short: bool,
}

impl Holders {
    /// Those of `items`, all the file's representations list but drawn annotations, by entity id.
    pub(super) fn new(ex: &Exchange, items: &BTreeMap<u64, &Instance>) -> Self {
        let mut of: BTreeMap<u64, Vec<u64>> = BTreeMap::new();
        // How many of the items each has are not known to be free of loops.
        let mut open: BTreeMap<u64, usize> = BTreeMap::new();
        let mut met: BTreeSet<u64> = items.keys().copied().collect();
        let mut todo: Vec<(u64, &Instance)> = items.iter().map(|(&id, &e)| (id, e)).collect();
        while let Some((holder, e)) = todo.pop() {
            // What is in a repositioned item is not where it is alone.
            if e.record("REPOSITIONED_TESSELLATED_ITEM").is_some() {
                continue;
            }
            let has = items_of(e).iter().filter_map(Param::as_ref_id);
            let has = has.filter_map(|item| Some((item, ex.get(item)?)));
            let has: BTreeMap<u64, &Instance> = has
                .filter(|(item, e)| items.contains_key(item) || !items_of(e).is_empty())
                .filter(|(item, _)| *item != holder)
                .collect();
            for (item, e) in has {
                of.entry(item).or_default().push(holder);
                *open.entry(holder).or_default() += 1;
                if met.insert(item) {
                    todo.push((item, e));
                }
            }
        }
        let mut free: Vec<u64> = of.keys().copied().collect();
        free.retain(|item| !open.contains_key(item));
        let mut order = Vec::with_capacity(free.len());
        while let Some(item) = free.pop() {
            order.push(item);
            for holder in of.get(&item).into_iter().flatten() {
                if let Some(n) = open.get_mut(holder) {
                    *n -= 1;
                    if *n == 0 {
                        open.remove(holder);
                        free.push(*holder);
                    }
                }
            }
        }
        for holders in of.values_mut() {
            holders.sort_unstable();
        }
        let nested = |holders: &[u64]| -> Vec<u64> {
            let nested = holders.iter().filter(|h| of.contains_key(h));
            nested.copied().collect()
        };
        let nested = of.iter().map(|(&item, holders)| (item, nested(holders)));
        Self {
            nested: nested.filter(|(_, holders)| !holders.is_empty()).collect(),
            // One that is not among the items does not stand beside any.
            all: of
                .values()
                .flatten()
                .filter(|holder| items.contains_key(holder))
                .copied()
                .collect(),
            // Sets that have each other are refused, each by itself.
            items: items
                .keys()
                .filter(|item| of.contains_key(item) && !open.contains_key(item))
                .copied()
                .collect(),
            order,
            of,
            left: MAX_LOOK_UPS,
            short: false,
        }
    }

    /// Those of `listed`, items listed together, that another of them has. An item is not among
    /// them where the look-ups did not suffice to find that out ([`Holders::short`]).
    pub(crate) fn had(&mut self, listed: &BTreeSet<u64>) -> BTreeSet<u64> {
        if self.items.is_empty() {
            return BTreeSet::new();
        }
        let beside: Vec<u64> = listed.intersection(&self.all).copied().collect();
        if beside.is_empty() {
            return BTreeSet::new();
        }
        let mut had: BTreeSet<u64> = listed.intersection(&self.items).copied().collect();
        had.retain(|&item| self.is_in(item, &beside));
        had
    }

    /// Whether one of `beside`, in id order, has `item`, itself or in a set.
    fn is_in(&mut self, item: u64, beside: &[u64]) -> bool {
        let mut met = BTreeSet::new();
        let mut todo = vec![item];
        while let Some(item) = todo.pop() {
            let of = self.of.get(&item).map_or(&[][..], Vec::as_slice);
            // Each of the fewer is looked up among the more.
            let (few, many) = if of.len() < beside.len() {
                (of, beside)
            } else {
                (beside, of)
            };
            for holder in few {
                if self.left == 0 {
                    self.short = true;
                    return false;
                }
                self.left -= 1;
                if many.binary_search(holder).is_ok() && self.all.contains(holder) {
                    return true;
                }
            }
            for &holder in self.nested.get(&item).into_iter().flatten() {
                if self.left == 0 {
                    self.short = true;
                    return false;
                }
                self.left -= 1;
                if met.insert(holder) {
                    todo.push(holder);
                }
            }
        }
        false
    }

    /// The solids, shells, wires and sets that have an item that is asked about.
    fn asked(&self) -> BTreeSet<u64> {
        let mut met = BTreeSet::new();
        let mut todo: Vec<u64> = self.items.iter().copied().collect();
        while let Some(item) = todo.pop() {
            let of = self.of.get(&item).into_iter().flatten();
            todo.extend(of.copied().filter(|&holder| met.insert(holder)));
        }
        met
    }

    /// Leaves out the solids, shells, wires and sets that do not read, so that an item that only
    /// they have is in none. `listed` has the items of each representation; `known`, by the place
    /// of one there, those of them that another has whatever reads; and `reads` says whether one
    /// reads in the representation at a place.
    pub(super) fn keep_read(
        &mut self,
        listed: &[BTreeSet<u64>],
        known: &BTreeMap<usize, BTreeSet<u64>>,
        mut reads: impl FnMut(u64, usize) -> bool,
    ) {
        let asked = self.asked();
        let mut places: BTreeMap<u64, Vec<usize>> = BTreeMap::new();
        for (at, items) in listed.iter().enumerate() {
            for &holder in items.intersection(&asked) {
                places.entry(holder).or_default().push(at);
            }
        }
        let beside = |items: &BTreeSet<u64>| items.intersection(&self.all).copied().collect();
        let beside: Vec<Vec<u64>> = listed.iter().map(beside).collect();
        // One that is not in the order has itself, or one that does.
        let order = core::mem::take(&mut self.order);
        let sound: BTreeSet<u64> = order.iter().copied().collect();
        self.all.retain(|holder| sound.contains(holder));
        // Each before those it has, which are read in the first representation where it, or
        // another that reads, does not stand beside them. One that is nowhere read is in one that
        // is.
        for holder in order.into_iter().rev() {
            let mut places = places.get(&holder).into_iter().flatten();
            let read_in = places.find(|at| match (known.get(at), beside.get(**at)) {
                (Some(had), _) => !had.contains(&holder),
                (None, Some(beside)) => !self.is_in(holder, beside),
                (None, None) => true,
            });
            if read_in.is_some_and(|&at| !reads(holder, at)) {
                self.all.remove(&holder);
            }
        }
        self.left = MAX_LOOK_UPS;
    }

    /// Those listed that have an item that is asked about, but the ones that do not read
    /// ([`Holders::keep_read`]).
    pub(super) fn taken_to_read(&self) -> BTreeSet<u64> {
        let asked = self.asked();
        asked.intersection(&self.all).copied().collect()
    }

    /// These, asked about no item but those `kept`, and with all the look-ups again.
    pub(super) fn only(mut self, kept: impl Fn(&u64) -> bool) -> Self {
        self.items.retain(kept);
        self.left = MAX_LOOK_UPS;
        self
    }

    /// Takes `n` of the look-ups there are left, and says whether they suffice.
    pub(crate) fn take(&mut self, n: usize) -> bool {
        let enough = n <= self.left;
        self.short |= !enough;
        self.left = self.left.saturating_sub(n);
        enough
    }

    /// Whether nothing has an item it is asked about.
    pub(crate) fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// Whether an item may be beside a solid or set that has it without [`Holders::had`] saying
    /// so.
    pub(crate) const fn short(&self) -> bool {
        self.short
    }
}
