// Written for solidcorex.
//! Which of a relationship's two sides lists an item, where a side is more than the one
//! representation the relationship names.
//!
//! A relationship without a transformation says that its two representations are one shape: many
//! files give a product an empty `SHAPE_REPRESENTATION` and list its body and placements in the
//! one plainly linked to it. So a side is every representation such links join to the named one.
//! The groups are found once per file (a ring of links is one group like any other), and an
//! item is looked up among them, not searched for in the lists.
//!
//! What the groups list may leave the order open: each lists both items, or one lists both and the
//! other neither. The two representations named are asked then, and where they do not answer
//! for both items the order is not guessed ([`Order::Unclear`]). ISO 10303-43 wants each item among
//! those of the named representation itself, so there what that one lists outranks what is only
//! linked to it.

use super::Representation;
use crate::units::Unit;

/// The order in which a file has the two items of an `ITEM_DEFINED_TRANSFORMATION`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Order {
    /// As ISO 10303-43 has them: the first is an item of `rep_1`.
    AsWritten,
    /// Crossed: the first is an item of `rep_2`.
    Crossed,
    /// The lists contradict each other.
    Unclear,
}

/// What the lists say of the two items: whether one is of the side that crosses them, and whether
/// one is of the side ISO has it on.
struct Says {
    crossed: bool,
    written: bool,
}

impl Says {
    /// `only(one, other, item)`: `one` lists `item` and `other` does not.
    fn new(
        only: impl Fn(usize, usize, u64) -> bool,
        (one, two): (usize, usize),
        (item_1, item_2): (u64, u64),
    ) -> Self {
        Self {
            crossed: only(two, one, item_1) || only(one, two, item_2),
            written: only(one, two, item_1) || only(two, one, item_2),
        }
    }

    /// The order, where every item that says something says the same.
    fn order(&self) -> Option<Order> {
        match (self.crossed, self.written) {
            (true, false) => Some(Order::Crossed),
            (false, true) => Some(Order::AsWritten),
            _ => None,
        }
    }
}

/// Who lists what: (item's entity id, who lists it, the length unit of the representations it does
/// so by), sorted, one entry for an item and who lists it.
struct Listed(Vec<(u64, usize, Unit)>);

impl Listed {
    /// The items of `reps`, each listed by `who` of its representation's index.
    fn new(reps: &[Representation], who: impl Fn(usize) -> usize) -> Self {
        let mut all: Vec<(u64, usize, Unit)> = Vec::new();
        for (r, rep) in reps.iter().enumerate() {
            let who = who(r);
            let unit = rep.units.length;
            all.extend(rep.items.iter().map(|i| (i.entity, who, unit)));
        }
        all.sort_by_key(|&(item, who, _)| (item, who));
        let same = |a: &(u64, usize, Unit), b: &(u64, usize, Unit)| (a.0, a.1) == (b.0, b.1);
        let units = all.chunk_by(same).filter_map(|listers| {
            let &(item, who, _) = listers.first()?;
            Some((item, who, agreed(listers.iter().map(|l| l.2))))
        });
        Self(units.collect())
    }

    /// The length unit `who` lists `item` in; none where it does not list it.
    fn by(&self, who: usize, item: u64) -> Option<Unit> {
        let at = self
            .0
            .binary_search_by_key(&(item, who), |&(i, w, _)| (i, w));
        self.0.get(at.ok()?).map(|&(_, _, unit)| unit)
    }

    /// Whether `one` lists `item` and `other` does not.
    fn only_by(&self, one: usize, other: usize, item: u64) -> bool {
        self.by(one, item).is_some() && self.by(other, item).is_none()
    }
}

/// The groups of a file's representations and the items each lists.
pub(super) struct Sides {
    /// Each representation's group: the least index of a representation in it.
    group: Vec<usize>,
    by_group: Listed,
    by_one: Listed,
}

impl Sides {
    /// The groups `plain` joins `reps` into: the two representations (indices into `reps`) of
    /// each relationship that says they are one shape.
    pub(super) fn new(
        reps: &[Representation],
        plain: impl IntoIterator<Item = (usize, usize)>,
    ) -> Self {
        let mut group: Vec<usize> = (0..reps.len()).collect();
        for (a, b) in plain {
            let (a, b) = (first(&mut group, a), first(&mut group, b));
            if let Some(g) = group.get_mut(a.max(b)) {
                *g = a.min(b);
            }
        }
        for r in 0..group.len() {
            first(&mut group, r);
        }
        let of = |r: usize| group.get(r).copied().unwrap_or(r);
        Self {
            by_group: Listed::new(reps, of),
            by_one: Listed::new(reps, |r| r),
            group,
        }
    }

    /// The order of the items `(item_1, item_2)` a file has for the representations `(rep_1,
    /// rep_2)`.
    ///
    /// What one side lists and the other does not decides, a side being the whole group. Where
    /// plain links join the two sides themselves, their one group tells nothing apart, and the two
    /// representations are asked alone. They are asked too where the groups leave it open. If only
    /// one item looks crossed there, it may be an origin the products share, which says neither;
    /// the items are crossed where each of the two representations lists the one that crossing
    /// gives it. That is then the only order in which each lists its own, and ISO 10303-43 wants
    /// an item among those of the named representation itself: a linked one that lists it on the
    /// other side too is no evidence against that.
    pub(super) fn order(&self, reps: (usize, usize), items: (u64, u64)) -> Order {
        let by_one = |one, other, item| self.by_one.only_by(one, other, item);
        let named = Says::new(by_one, reps, items);
        let groups = (self.group_of(reps.0), self.group_of(reps.1));
        if groups.0 == groups.1 {
            return named.order().unwrap_or(Order::AsWritten);
        }
        let by_group = |one, other, item| self.by_group.only_by(one, other, item);
        if let Some(order) = Says::new(by_group, groups, items).order() {
            return order;
        }
        let lists = |rep, item| self.by_one.by(rep, item).is_some();
        let each_lists_its_own = lists(reps.1, items.0) && lists(reps.0, items.1);
        match named.order() {
            Some(Order::Crossed) if !each_lists_its_own => Order::Unclear,
            Some(order) => order,
            None => Order::AsWritten,
        }
    }

    /// The length unit `item` is listed in on the side of representation `rep`, where `rep` itself
    /// does not list it: the one all the linked representations that do and name one agree on.
    pub(super) fn linked_unit(&self, rep: usize, item: u64) -> Unit {
        if self.by_one.by(rep, item).is_some() {
            return Unit::Missing;
        }
        self.by_group
            .by(self.group_of(rep), item)
            .unwrap_or_default()
    }

    fn group_of(&self, rep: usize) -> usize {
        self.group.get(rep).copied().unwrap_or(rep)
    }
}

/// The unit the representations that list one item name for it, whatever their order: the least
/// factor any names, where the greatest is the same but for the rounding of a conversion (an inch
/// by way of the metre). Those that name none say nothing.
fn agreed(units: impl Iterator<Item = Unit>) -> Unit {
    let mut named: Option<(f64, f64)> = None;
    for unit in units {
        match unit {
            Unit::Missing => {}
            Unit::Named(x) => {
                named = Some(named.map_or((x, x), |(least, most)| (least.min(x), most.max(x))));
            }
            Unit::Conflicting => return Unit::Conflicting,
        }
    }
    match named {
        None => Unit::Missing,
        Some((least, most)) if most - least <= 4.0 * f64::EPSILON * most => Unit::Named(least),
        Some(_) => Unit::Conflicting,
    }
}

/// The first representation of the group `r` is in. Every step leads to a lower index, so a ring
/// of links ends too; the way there is shortened to one step, so the next asking is short.
fn first(group: &mut [usize], r: usize) -> usize {
    let next = |group: &[usize], r: usize| group.get(r).copied().unwrap_or(r);
    let mut top = r;
    while next(group, top) != top {
        top = next(group, top);
    }
    let mut at = r;
    while at != top {
        let up = next(group, at);
        if let Some(g) = group.get_mut(at) {
            *g = top;
        }
        at = up;
    }
    top
}
