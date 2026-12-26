// Written for solidcorex. Apache-2.0.
//! How many groups of attributes a part may have where the file names several groups for one
//! attribute, or for one group: what has several is in one of them, or in more.
//!
//! The part then has at least the groups that are there whichever ones it is in, and at most all
//! that can be come to. A stated number outside of that is a difference for certain.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet};

use scx_p21::Exchange;

use super::attributes::{Counted, Groups, is_at};

/// The property of an attribute: how sure it is one, and the groups it may be in.
pub(super) struct Member {
    /// The part it counts at.
    pub(super) part: Option<u64>,
    pub(super) sure: Counted,
    /// The group the reader has it in.
    pub(super) first: Option<u64>,
    /// All the file may have it in; `None`: it may be in none.
    pub(super) options: BTreeSet<Option<u64>>,
}

/// How many groups a part may have.
pub(super) struct Range {
    /// No fewer, those of the attributes the reader lost among them. The part can have more in every
    /// case: of attributes that may share groups one is counted.
    pub(super) least: u64,
    /// No more.
    pub(super) most: u64,
    /// Whether the reader lost one for certain.
    pub(super) lost: bool,
    /// The first attribute for which the file leaves it open.
    pub(super) entity: u64,
}

/// Takes `n` of the steps left; `None`: there are not so many.
fn spend(steps: &mut usize, n: usize) -> Option<()> {
    let left = steps.checked_sub(n);
    *steps = left.unwrap_or(0);
    left.map(|_| ())
}

/// The groups that the members of one part can be in.
struct Graph {
    /// Each group to those it may be in, the one the reader takes first.
    parents: BTreeMap<u64, Vec<u64>>,
    /// Each to those that may be in it.
    children: BTreeMap<u64, Vec<u64>>,
}

impl Graph {
    fn new(
        ex: &Exchange,
        groups: &Groups,
        part: u64,
        members: &[&Member],
        steps: &mut usize,
    ) -> Option<Self> {
        let mut out = Self {
            parents: BTreeMap::new(),
            children: BTreeMap::new(),
        };
        let mut next: Vec<u64> = members
            .iter()
            .flat_map(|m| m.options.iter().copied().flatten())
            .collect();
        while let Some(group) = next.pop() {
            if out.parents.contains_key(&group) {
                continue;
            }
            spend(steps, 1)?;
            let (mut known, mut parents) = (BTreeSet::new(), Vec::new());
            for parent in groups.around(ex, group, groups.general(group), Some(part)) {
                spend(steps, 1)?;
                if known.insert(parent) {
                    parents.push(parent);
                    out.children.entry(parent).or_default().push(group);
                    next.push(parent);
                }
            }
            out.parents.insert(group, parents);
        }
        Some(out)
    }

    fn of(map: &BTreeMap<u64, Vec<u64>>, id: u64) -> &[u64] {
        map.get(&id).map_or(&[], Vec::as_slice)
    }

    fn parents(&self, id: u64) -> &[u64] {
        Self::of(&self.parents, id)
    }

    /// Gives `then` each group all of whose parents were given or are among `first`, those first.
    /// Those in a circle are not given. Stops where `then` says so.
    fn down(
        &self,
        first: Vec<u64>,
        steps: &mut usize,
        mut then: impl FnMut(u64) -> bool,
    ) -> Option<()> {
        let mut open: BTreeMap<u64, usize> = BTreeMap::new();
        let mut given: BTreeSet<u64> = first.iter().copied().collect();
        let mut next = first;
        while let Some(id) = next.pop() {
            spend(steps, 1)?;
            if then(id) {
                return Some(());
            }
            for &child in Self::of(&self.children, id) {
                spend(steps, 1)?;
                let left = open
                    .entry(child)
                    .or_insert_with(|| self.parents(child).len());
                *left = left.saturating_sub(1);
                if *left == 0 && given.insert(child) {
                    next.push(child);
                }
            }
        }
        Some(())
    }

    /// The groups that are there whichever ones the `known` members are in.
    fn certain(
        &self,
        known: &BTreeSet<&BTreeSet<Option<u64>>>,
        steps: &mut usize,
    ) -> Option<BTreeSet<u64>> {
        // Those come to with no choice.
        let mut certain = BTreeSet::new();
        let sole = |options: &BTreeSet<Option<u64>>| match options.len() {
            1 => options.first().copied().flatten(),
            _ => None,
        };
        let mut next: Vec<u64> = known.iter().filter_map(|options| sole(options)).collect();
        while let Some(id) = next.pop() {
            if certain.insert(id)
                && let &[only] = self.parents(id)
            {
                next.push(only);
            }
        }
        // And those on every way up: what can only end in one of them has it for certain.
        let choices: Vec<_> = known.iter().filter(|o| o.len() > 1).collect();
        for &id in self.parents.keys() {
            if certain.contains(&id) {
                continue;
            }
            let (mut below, mut met) = (BTreeSet::new(), false);
            self.down(vec![id], steps, |child| {
                below.insert(child);
                met = certain.contains(&child);
                met
            })?;
            for options in &choices {
                if met {
                    break;
                }
                spend(steps, 1)?;
                met = options
                    .iter()
                    .all(|o| o.is_some_and(|o| below.contains(&o)));
            }
            if met {
                certain.insert(id);
            }
        }
        Some(certain)
    }

    /// The fewest groups of `open` that are on a way up from each group, itself among them. For one
    /// in a circle, or below one, it is itself alone, which is no more than there are.
    fn fewest(&self, open: &BTreeSet<u64>, steps: &mut usize) -> Option<BTreeMap<u64, u64>> {
        let of = |id: u64| u64::from(open.contains(&id));
        let mut fewest: BTreeMap<u64, u64> = self.parents.keys().map(|&id| (id, of(id))).collect();
        let tops = self.parents.iter().filter(|(_, p)| p.is_empty());
        let tops = tops.map(|(&id, _)| id).collect();
        self.down(tops, steps, |id| {
            let above = self.parents(id).iter().filter_map(|p| fewest.get(p)).min();
            let n = of(id) + above.copied().unwrap_or(0);
            fewest.insert(id, n);
            false
        })?;
        Some(fewest)
    }

    /// The groups of `open` that can be come to from `options`.
    fn reached(
        &self,
        options: &BTreeSet<Option<u64>>,
        open: &BTreeSet<u64>,
        steps: &mut usize,
    ) -> Option<BTreeSet<u64>> {
        let mut seen = BTreeSet::new();
        let mut next: Vec<u64> = options.iter().copied().flatten().collect();
        while let Some(id) = next.pop() {
            spend(steps, 1)?;
            if seen.insert(id) {
                next.extend(self.parents(id));
            }
        }
        Some(seen.intersection(open).copied().collect())
    }
}

impl Range {
    /// Of part `#part` with these `members`; `None` where that takes more than the `steps` left.
    pub(super) fn new(
        ex: &Exchange,
        groups: &Groups,
        part: u64,
        entity: u64,
        members: &[&Member],
        steps: &mut usize,
    ) -> Option<Self> {
        spend(steps, members.len())?;
        let graph = Graph::new(ex, groups, part, members, steps)?;
        // Those that are attributes for certain; many are in the same groups.
        let known = members.iter().filter(|m| m.sure != Counted::Perhaps);
        let known: BTreeSet<_> = known.map(|m| &m.options).collect();
        let certain = graph.certain(&known, steps)?;
        let here = graph.parents.keys().copied();
        let here: BTreeSet<u64> = here.filter(|&id| is_at(ex, id, part)).collect();
        let open: BTreeSet<u64> = here.difference(&certain).copied().collect();

        let mut read = BTreeSet::new();
        for member in members.iter().filter(|m| m.sure == Counted::Read) {
            let mut next = member.first;
            while let Some(id) = next.filter(|&id| read.insert(id)) {
                next = graph.parents(id).first().copied();
            }
        }

        // Members that share no group have the fewest of each.
        let fewest = graph.fewest(&open, steps)?;
        let mut choices: Vec<_> = known
            .iter()
            .filter_map(|&options| {
                let of = |o: &Option<u64>| o.and_then(|id| fewest.get(&id)).copied().unwrap_or(0);
                let n = options.iter().map(of).min()?;
                (n > 0).then_some((Reverse(n), options))
            })
            .collect();
        choices.sort();
        let at = certain.intersection(&here).count();
        let mut least = u64::try_from(at).unwrap_or(u64::MAX);
        let mut taken = BTreeSet::new();
        for (Reverse(n), options) in choices {
            let mut reached = graph.reached(options, &open, steps)?;
            if reached.is_disjoint(&taken) {
                least = least.saturating_add(n);
                taken.append(&mut reached);
            }
        }
        Some(Self {
            least,
            most: u64::try_from(graph.parents.len()).unwrap_or(u64::MAX),
            lost: certain
                .iter()
                .any(|id| here.contains(id) && !read.contains(id)),
            entity,
        })
    }
}
