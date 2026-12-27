// Written for solidcorex. Apache-2.0.
//! Pieces of loops chained end to start.

use std::collections::{BTreeMap, VecDeque};

/// What is made of two pieces left that start where a chain has come to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Fork {
    /// The first of them goes on.
    First,
    /// There is no answer.
    Refused,
}

/// The pieces `ends` (each where it starts and where it ends) as closed chains, by index: each
/// chain from the first piece left, on to a piece that starts where the last one ends, until it is
/// back at its start. `None` where one does not close, or at a [`Fork::Refused`].
pub fn closed_chains<K: Copy + Ord>(ends: &[[K; 2]], fork: Fork) -> Option<Vec<Vec<usize>>> {
    // The pieces left at each start, in order. The first piece left of all is the first at its own.
    let mut left: BTreeMap<K, VecDeque<usize>> = BTreeMap::new();
    for (i, [start, _]) in ends.iter().enumerate() {
        left.entry(*start).or_default().push_back(i);
    }
    let mut taken = vec![false; ends.len()];
    let mut out = Vec::new();
    for (i, &[start, mut at]) in ends.iter().enumerate() {
        if taken.get(i) == Some(&true) {
            continue;
        }
        left.get_mut(&start)?.pop_front();
        let mut chain = vec![i];
        while at != start {
            let here = left.get_mut(&at)?;
            if fork == Fork::Refused && here.len() > 1 {
                return None;
            }
            let k = here.pop_front()?;
            *taken.get_mut(k)? = true;
            chain.push(k);
            at = ends.get(k)?[1];
        }
        out.push(chain);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::{Fork, closed_chains};

    #[test]
    fn chains_run_from_the_first_piece_left() {
        let ends = [[1, 2], [5, 5], [3, 1], [8, 7], [2, 3], [7, 8]];
        let chains = vec![vec![0, 4, 2], vec![1], vec![3, 5]];
        assert_eq!(closed_chains(&ends, Fork::First), Some(chains.clone()));
        assert_eq!(closed_chains(&ends, Fork::Refused), Some(chains));
        assert_eq!(closed_chains(&[[1, 2], [2, 3]], Fork::First), None);
        assert_eq!(closed_chains::<u8>(&[], Fork::First), Some(vec![]));
    }

    /// Two loops through one vertex: the first piece there goes on, or none.
    #[test]
    fn a_fork_takes_the_first_or_none() {
        let ends = [[1, 2], [2, 3], [2, 1], [3, 2]];
        let first = Some(vec![vec![0, 1, 3, 2]]);
        assert_eq!(closed_chains(&ends, Fork::First), first);
        assert_eq!(closed_chains(&ends, Fork::Refused), None);
        // only the pieces left are looked at: here one of the two at 1 begins the chain
        let ends = [[1, 2], [2, 1], [1, 1]];
        let both = Some(vec![vec![0, 1], vec![2]]);
        assert_eq!(closed_chains(&ends, Fork::Refused), both);
    }
}
