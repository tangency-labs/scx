// Written for solidcorex. Apache-2.0.
//! Disjoint sets of indices as a forest in a slice: `parent[i]` is the index above `i` in its
//! set, and a root is its own parent. A caller starts from `(0..n).collect()`, each index a set
//! of its own. The indices are of any integer type: `usize`, or `u32` where a list is long and
//! half the memory counts.
//!
//! [`join`] keeps the lower of two roots, so where every join is by it a set's root is its
//! lowest index, whatever the order of the joins and of their arguments. A caller that has to
//! keep another root writes that parent itself and reads the sets by [`root`] all the same.
//! [`groups`] lists what is in each set.
//!
//! [`Sets`] is the same for keys that are no indices from zero up: ids of faces or vertices, of
//! which only some are in it.

use std::collections::BTreeMap;

/// Where `i` is in a list. One that no `usize` holds is outside every list.
#[inline]
fn place<T: TryInto<usize>>(i: T) -> usize {
    i.try_into().unwrap_or(usize::MAX)
}

/// The root of `i`'s set, halving the path to it: each index passed is hung from the one two
/// above it, which changes no set and no root. An index outside `parent` is its own root.
#[inline]
pub fn root<T: Copy + Eq + TryInto<usize>>(parent: &mut [T], mut i: T) -> T {
    while let Some(&p) = parent.get(place(i)) {
        if p == i {
            break;
        }
        let up = parent.get(place(p)).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(place(i)) {
            *slot = up;
        }
        i = up;
    }
    i
}

/// Makes the sets of `a` and `b` one, under the lower of their roots. It joins nothing where a
/// root is outside `parent`.
#[inline]
pub fn join<T: Copy + Eq + TryInto<usize>>(parent: &mut [T], a: T, b: T) {
    let (a, b) = (root(parent, a), root(parent, b));
    let (low, high) = if place(a) < place(b) { (a, b) } else { (b, a) };
    if let Some(slot) = parent.get_mut(place(high)) {
        *slot = low;
    }
}

/// The `items`, each given with its index, in the sets of `parent`: the sets by ascending root, the
/// items of each in the order given. A set that no item is in is left out. An index outside
/// `parent` is a set of its own, as [`root`] reads it.
///
/// A root is the lowest index of its set only where every join was by [`join`]. Where a caller
/// keeps other roots, the sets come in the order of those.
pub fn groups<I>(parent: &mut [usize], items: impl IntoIterator<Item = (usize, I)>) -> Vec<Vec<I>> {
    let mut sets: BTreeMap<usize, Vec<I>> = BTreeMap::new();
    for (i, item) in items {
        sets.entry(root(parent, i)).or_default().push(item);
    }
    sets.into_values().collect()
}

/// Disjoint sets of keys, each set named by its lowest key.
///
/// It holds the keys it was given ([`Sets::add`]) or asked to join ([`Sets::join`]). Any other
/// key is a set of its own and stays out of [`Sets::keys`]: reading adds nothing.
///
/// The smaller of two sets is hung below the larger, so no key is more than `log2 n` steps from
/// its root whatever the order of the joins, and reading needs no `&mut`.
#[derive(Debug, Clone)]
pub struct Sets<K>(BTreeMap<K, Node<K>>);

/// A key's place in the forest. A root is its own `up`; `least` and `size` are its set's, and
/// are kept at the root alone.
#[derive(Debug, Clone, Copy)]
struct Node<K> {
    up: K,
    least: K,
    size: usize,
}

impl<K: Copy> Node<K> {
    /// The node of a key that is a set by itself.
    const fn alone(key: K) -> Self {
        Self {
            up: key,
            least: key,
            size: 1,
        }
    }
}

impl<K> Default for Sets<K> {
    fn default() -> Self {
        Self(BTreeMap::new())
    }
}

impl<K: Copy + Ord> Sets<K> {
    /// Makes `key` a set of its own, where it is in none yet.
    pub fn add(&mut self, key: K) {
        self.0.entry(key).or_insert_with(|| Node::alone(key));
    }

    /// Whether `key` was added or joined.
    #[must_use]
    pub fn contains(&self, key: K) -> bool {
        self.0.contains_key(&key)
    }

    /// The keys added or joined, ascending.
    pub fn keys(&self) -> impl Iterator<Item = K> + '_ {
        self.0.keys().copied()
    }

    /// The lowest key of `key`'s set.
    #[must_use]
    pub fn root(&self, key: K) -> K {
        self.top(key).map_or(key, |(_, node)| node.least)
    }

    /// The sets by their lowest key, the keys of each ascending.
    #[must_use]
    pub fn groups(&self) -> Vec<Vec<K>> {
        let mut sets: BTreeMap<K, Vec<K>> = BTreeMap::new();
        for key in self.keys() {
            sets.entry(self.root(key)).or_default().push(key);
        }
        sets.into_values().collect()
    }

    /// Makes the sets of `a` and `b` one, and says whether they were two.
    pub fn join(&mut self, a: K, b: K) -> bool {
        let ((a, x), (b, y)) = (self.top_or_add(a), self.top_or_add(b));
        if a == b {
            return false;
        }
        let ((low, below), high) = if x.size < y.size {
            ((a, x), b)
        } else {
            ((b, y), a)
        };
        self.0.insert(low, Node { up: high, ..below });
        self.0.insert(
            high,
            Node {
                up: high,
                least: x.least.min(y.least),
                size: x.size.saturating_add(y.size),
            },
        );
        true
    }

    /// As [`Self::top`], with `key` made a set of its own where it was not held.
    fn top_or_add(&mut self, key: K) -> (K, Node<K>) {
        self.top(key).unwrap_or_else(|| {
            let node = Node::alone(key);
            self.0.insert(key, node);
            (key, node)
        })
    }

    /// The root `key` hangs from, and its node; `None` for a key not held.
    fn top(&self, mut key: K) -> Option<(K, Node<K>)> {
        loop {
            let node = *self.0.get(&key)?;
            if node.up == key {
                return Some((key, node));
            }
            key = node.up;
        }
    }
}

impl<K: Copy + Ord> FromIterator<K> for Sets<K> {
    /// Each key a set of its own.
    fn from_iter<I: IntoIterator<Item = K>>(keys: I) -> Self {
        let mut sets = Self::default();
        for key in keys {
            sets.add(key);
        }
        sets
    }
}

#[cfg(test)]
mod tests {
    use super::{Sets, groups, join, root};
    use crate::hash::Rng;

    fn roots(parent: &mut [usize]) -> Vec<usize> {
        (0..parent.len()).map(|i| root(parent, i)).collect()
    }

    /// Against sets kept as a label for each index, every join relabelling the whole list:
    /// after each of many joins the same indices are together, and each set's root is its
    /// lowest index.
    #[test]
    fn sets_are_named_by_their_lowest_index() {
        let mut draw = Rng::new(7);
        for n in [1_usize, 2, 5, 40] {
            let mut parent: Vec<usize> = (0..n).collect();
            let mut label = parent.clone();
            for _ in 0..2 * n {
                let mut one = || usize::try_from(draw.next_u64() % n as u64).unwrap_or(0);
                let (a, b) = (one(), one());
                join(&mut parent, a, b);
                let (x, y) = (label[a], label[b]);
                for l in &mut label {
                    if *l == x || *l == y {
                        *l = x.min(y);
                    }
                }
                assert_eq!(roots(&mut parent), label);
            }
        }
    }

    /// A chain the length of the list is read to its end, and is half as long after.
    #[test]
    fn a_long_path_is_halved() {
        let mut parent: Vec<usize> = (0..101_usize).map(|i| i.saturating_sub(1)).collect();
        assert_eq!(root(&mut parent, 100), 0);
        let (mut at, mut steps) = (100, 0);
        while parent[at] != at {
            at = parent[at];
            steps += 1;
        }
        assert_eq!(steps, 50);
    }

    /// The same joins and questions on a list of `u32`, some of them outside it: after each the
    /// two lists are equal, so every root and every halved path is.
    #[test]
    fn a_list_of_u32_is_read_as_one_of_usize() {
        let mut draw = Rng::new(13);
        for n in [0_u32, 1, 2, 5, 40, 300] {
            let mut short: Vec<u32> = (0..n).collect();
            let mut long: Vec<usize> = (0..n as usize).collect();
            for _ in 0..4 * n + 4 {
                let mut one = || u32::try_from(draw.next_u64() % (u64::from(n) + 2)).unwrap_or(0);
                let (a, b, c) = (one(), one(), one());
                join(&mut short, a, b);
                join(&mut long, a as usize, b as usize);
                assert_eq!(root(&mut short, c) as usize, root(&mut long, c as usize));
                assert!(short.iter().map(|&p| p as usize).eq(long.iter().copied()));
            }
            assert_eq!(root(&mut short, u32::MAX), u32::MAX);
        }
    }

    /// An index that no `usize` holds is outside, as any other past the end.
    #[test]
    fn an_index_below_zero_is_outside() {
        let mut parent = vec![0_i32, 0];
        assert_eq!(root(&mut parent, -1), -1);
        join(&mut parent, -1, 1);
        join(&mut parent, 1, -1);
        assert_eq!(parent, [0, 0]);
    }

    #[test]
    fn an_index_outside_is_its_own_root() {
        let mut parent = vec![0, 0];
        assert_eq!(root(&mut parent, 9), 9);
        // (no parent to write: nothing joins)
        join(&mut parent, 0, 9);
        assert_eq!(parent, [0, 0]);
        join(&mut parent, 9, 0);
        assert_eq!(parent, [0, 0]);
        join(&mut parent, 8, 9);
        assert_eq!(parent, [0, 0]);
    }

    #[test]
    fn empty_and_singleton_slices_behave_cleanly() {
        let mut empty: Vec<usize> = Vec::new();
        assert_eq!(root(&mut empty, 0), 0);
        join(&mut empty, 0, 1);
        assert!(empty.is_empty());

        let mut one = vec![0];
        assert_eq!(root(&mut one, 0), 0);
        join(&mut one, 0, 0);
        assert_eq!(one, [0]);
    }

    #[test]
    fn join_is_symmetric_idempotent_and_order_independent() {
        let pairs = [(5, 1), (3, 7), (7, 5), (2, 4), (4, 6), (8, 9), (1, 1)];
        let run = |iter: Vec<(usize, usize)>| {
            let mut p: Vec<usize> = (0..10).collect();
            for (a, b) in iter {
                join(&mut p, a, b);
            }
            roots(&mut p)
        };
        let forward = run(pairs.to_vec());
        let reversed = run(pairs.iter().copied().rev().collect());
        let swapped = run(pairs.iter().map(|&(a, b)| (b, a)).collect());
        assert_eq!(forward, [0, 1, 2, 1, 2, 1, 2, 1, 8, 8]);
        assert_eq!(reversed, forward);
        assert_eq!(swapped, forward);
    }

    #[test]
    fn root_preserves_caller_assigned_non_minimum_root() {
        // Chain 3 -> 1 -> 0 -> 2 where 2 is the chosen root (not the minimum index).
        let mut parent = vec![2, 0, 2, 1];
        assert_eq!(root(&mut parent, 3), 2);
        assert_eq!(roots(&mut parent), [2, 2, 2, 2]);
    }

    /// Against a label kept for each index: after each of many joins the groups are the items of
    /// one label, by ascending label and in the order given. The items are of indices in no order,
    /// some more than once, some not at all and some outside the list.
    #[test]
    fn groups_are_the_items_of_each_set() {
        let mut draw = Rng::new(17);
        for n in [0_usize, 1, 2, 5, 40] {
            let mut parent: Vec<usize> = (0..n).collect();
            let mut label: Vec<usize> = (0..n + 2).collect();
            for _ in 0..=2 * n {
                let mut one = || usize::try_from(draw.next_u64() % (n as u64 + 2)).unwrap_or(0);
                let (a, b) = (one(), one());
                join(&mut parent, a, b);
                if a < n && b < n {
                    let (x, y) = (label[a], label[b]);
                    for l in &mut label {
                        if *l == x || *l == y {
                            *l = x.min(y);
                        }
                    }
                }
                let items: Vec<(usize, usize)> = (0..n + 3).map(|k| (one(), k)).collect();
                let mut expected: Vec<Vec<usize>> = vec![Vec::new(); n + 2];
                for &(i, k) in &items {
                    expected[label[i]].push(k);
                }
                expected.retain(|set| !set.is_empty());
                assert_eq!(groups(&mut parent, items), expected);
            }
        }
    }

    #[test]
    fn groups_keep_the_order_given_and_leave_out_empty_sets() {
        // the sets {0, 2, 5}, {1, 4} and {3}
        let mut parent: Vec<usize> = (0..6).collect();
        for (a, b) in [(5, 2), (4, 1), (2, 0)] {
            join(&mut parent, a, b);
        }
        let names = ["a", "b", "c", "d", "e", "f"];
        let all = names.iter().copied().enumerate();
        assert_eq!(
            groups(&mut parent, all.clone()),
            [vec!["a", "c", "f"], vec!["b", "e"], vec!["d"]]
        );
        assert_eq!(
            groups(&mut parent, all.clone().rev()),
            [vec!["f", "c", "a"], vec!["e", "b"], vec!["d"]]
        );
        // without its lowest index a set stands where it did, and one with no item is gone
        assert_eq!(
            groups(&mut parent, all.filter(|&(i, _)| i > 3)),
            [["f"], ["e"]]
        );
        let none: Vec<Vec<&str>> = groups(&mut parent, []);
        assert!(none.is_empty());
    }

    #[test]
    fn an_index_outside_is_a_group_of_its_own() {
        let mut parent = vec![0, 0];
        let items = [(9, 'a'), (1, 'b'), (7, 'c'), (0, 'd'), (9, 'e')];
        assert_eq!(
            groups(&mut parent, items),
            [vec!['b', 'd'], vec!['c'], vec!['a', 'e']]
        );
        assert_eq!(groups(&mut [], [(3, 'a'), (0, 'b')]), [['b'], ['a']]);
    }

    /// Roots a caller chose, none the lowest of its set: the sets come by those roots.
    #[test]
    fn groups_come_in_the_order_of_the_roots_kept() {
        // {0, 3} under 3 and {1, 2} under 2
        let mut parent = vec![3, 2, 2, 3];
        let items = (0..4).map(|i| (i, i));
        assert_eq!(groups(&mut parent, items), [[1, 2], [0, 3]]);
    }

    /// Keys far apart and in no order, joined at random: at every step the same keys are
    /// together as with a label kept for each, each set is named by its lowest key, and `join`
    /// says whether two sets became one. The list version, on the keys' places, agrees.
    #[test]
    fn keyed_sets_are_named_by_their_lowest_key() {
        let mut draw = Rng::new(11);
        for n in [1_usize, 2, 5, 40] {
            let mut keys: Vec<u64> = (0..n as u64).map(|i| i * 977 + 13).collect();
            for i in (1..n).rev() {
                keys.swap(i, usize::try_from(draw.next_u64() % n as u64).unwrap_or(0));
            }
            let mut sorted = keys.clone();
            sorted.sort_unstable();
            let mut sets: Sets<u64> = keys.iter().copied().collect();
            let mut label = sorted.clone();
            let mut parent: Vec<usize> = (0..n).collect();
            for _ in 0..3 * n {
                let mut one = || usize::try_from(draw.next_u64() % n as u64).unwrap_or(0);
                let (a, b) = (one(), one());
                let (x, y) = (label[a], label[b]);
                assert_eq!(sets.join(sorted[a], sorted[b]), x != y);
                join(&mut parent, a, b);
                for l in &mut label {
                    if *l == x || *l == y {
                        *l = x.min(y);
                    }
                }
                let got: Vec<u64> = sorted.iter().map(|&k| sets.root(k)).collect();
                assert_eq!(got, label);
                let listed: Vec<u64> = roots(&mut parent).iter().map(|&i| sorted[i]).collect();
                assert_eq!(got, listed);
                assert_eq!(
                    sets.groups(),
                    groups(&mut parent, sorted.iter().copied().enumerate())
                );
            }
            assert!(sets.keys().eq(sorted));
        }
    }

    /// What is held: a key added or joined, joined with itself too, and none that was only
    /// asked about.
    #[test]
    fn only_added_and_joined_keys_are_held() {
        let mut sets = Sets::default();
        assert_eq!((sets.root(7), sets.contains(7)), (7, false));
        assert_eq!(sets.keys().count(), 0);
        sets.add(5);
        sets.add(5);
        assert!(!sets.join(9, 9));
        assert!(sets.join(4, 2));
        assert!(!sets.join(2, 4));
        assert_eq!(sets.keys().collect::<Vec<_>>(), [2, 4, 5, 9]);
        // adding a key again takes it out of no set
        sets.add(4);
        assert_eq!([2, 4, 5, 9, 7].map(|k| sets.root(k)), [2, 2, 5, 9, 7]);
        assert!(!sets.contains(7));
        assert_eq!(sets.groups(), [vec![2, 4], vec![5], vec![9]]);
        assert!(Sets::<u32>::default().groups().is_empty());
    }

    /// The ends and pairs a caller has by name: any key that is copied and ordered will do.
    #[test]
    fn keys_may_be_pairs() {
        let mut sets = Sets::default();
        sets.join(("b", 1), ("a", 2));
        sets.join(("c", 0), ("b", 1));
        assert_eq!(sets.root(("c", 0)), ("a", 2));
        assert_eq!(sets.root(("c", 1)), ("c", 1));
    }

    /// Chains joined from either end, from the middle out and in pairs of pairs: no key is
    /// further than `log2 n` steps from its root. Hung below the lower root alone, the falling
    /// chain is as deep as it is long.
    #[test]
    fn no_order_of_joins_makes_a_deep_set() {
        let n = 1_u32 << 10;
        let rising: Vec<(u32, u32)> = (1..n).map(|i| (i - 1, i)).collect();
        let falling: Vec<(u32, u32)> = rising.iter().copied().rev().collect();
        let outward: Vec<(u32, u32)> = (1..n / 2)
            .flat_map(|i| [(n / 2 - i, n / 2 - i + 1), (n / 2 + i - 1, n / 2 + i)])
            .collect();
        let halves: Vec<(u32, u32)> = (0..10)
            .flat_map(|k| {
                (0..n)
                    .step_by(2 << k)
                    .map(move |i| (i + (1 << k) - 1, i + (1 << k)))
            })
            .collect();
        for joins in [rising, falling, outward, halves] {
            for turn in [false, true] {
                let mut sets = Sets::default();
                for &(a, b) in &joins {
                    assert!(if turn {
                        sets.join(b, a)
                    } else {
                        sets.join(a, b)
                    });
                }
                let least = sets.keys().next().unwrap_or(0);
                for key in sets.keys() {
                    let (mut at, mut steps) = (key, 0);
                    while sets.0[&at].up != at {
                        at = sets.0[&at].up;
                        steps += 1;
                    }
                    assert!(steps <= 10, "{key} is {steps} deep");
                    assert_eq!(sets.root(key), least);
                }
            }
        }
    }
}
