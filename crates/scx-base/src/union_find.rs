// Written for solidcorex. Apache-2.0.
//! Disjoint sets of indices as a forest in a slice: `parent[i]` is the index above `i` in its
//! set, and a root is its own parent. A caller starts from `(0..n).collect()`, each index a set
//! of its own.
//!
//! [`join`] keeps the lower of two roots, so where every join is by it a set's root is its
//! lowest index, whatever the order of the joins and of their arguments. A caller that has to
//! keep another root writes that parent itself and reads the sets by [`root`] all the same.

/// The root of `i`'s set, halving the path to it: each index passed is hung from the one two
/// above it, which changes no set and no root. An index outside `parent` is its own root.
#[inline]
pub fn root(parent: &mut [usize], mut i: usize) -> usize {
    while let Some(&p) = parent.get(i) {
        if p == i {
            break;
        }
        let up = parent.get(p).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(i) {
            *slot = up;
        }
        i = up;
    }
    i
}

/// Makes the sets of `a` and `b` one, under the lower of their roots.
#[inline]
pub fn join(parent: &mut [usize], a: usize, b: usize) {
    let (a, b) = (root(parent, a), root(parent, b));
    if let Some(slot) = parent.get_mut(a.max(b)) {
        *slot = a.min(b);
    }
}

#[cfg(test)]
mod tests {
    use super::{join, root};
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
}
