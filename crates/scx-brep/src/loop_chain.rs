// Written for solidcorex. Apache-2.0.
//! Pieces of loops chained end to start.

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
    // The pieces by where they start, those of one start in order. The first piece left of all is
    // the first left at its own start, so the ones taken there are always the first of them.
    let mut starts: Vec<(K, usize)> = ends.iter().enumerate().map(|(i, e)| (e[0], i)).collect();
    starts.sort_unstable();
    // How many are taken at each start, kept where its first piece is.
    let mut gone = vec![0usize; starts.len()];
    let first_at = |at: K| starts.partition_point(|s| s.0 < at);
    let left = |k: usize, at: K| starts.get(k).filter(|s| s.0 == at).map(|s| s.1);
    let mut taken = vec![false; ends.len()];
    let mut out = Vec::new();
    for (i, &[start, mut at]) in ends.iter().enumerate() {
        if taken.get(i) == Some(&true) {
            continue;
        }
        *gone.get_mut(first_at(start))? += 1;
        let mut chain = vec![i];
        while at != start {
            let first = first_at(at);
            let n = gone.get_mut(first)?;
            let k = left(first + *n, at)?;
            if fork == Fork::Refused && left(first + *n + 1, at).is_some() {
                return None;
            }
            *n += 1;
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
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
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

    /// The rule as written: the first piece left begins a chain, and every piece left is looked at
    /// for the next.
    fn by_looking(ends: &[[u64; 2]], fork: Fork) -> Option<Vec<Vec<usize>>> {
        let mut left: Vec<usize> = (0..ends.len()).collect();
        let mut out = Vec::new();
        while !left.is_empty() {
            let mut chain = vec![left.remove(0)];
            let start = ends[chain[0]][0];
            let mut at = ends[chain[0]][1];
            while at != start {
                let here: Vec<usize> = (0..left.len())
                    .filter(|&k| ends[left[k]][0] == at)
                    .collect();
                if here.len() > 1 && fork == Fork::Refused {
                    return None;
                }
                let k = left.remove(*here.first()?);
                at = ends[k][1];
                chain.push(k);
            }
            out.push(chain);
        }
        Some(out)
    }

    /// Lists of up to 12 pieces between a few places, so forks, repeated pieces, pieces closed on
    /// themselves and loops through one place are common; most of them close, some do not.
    #[test]
    fn chains_are_those_found_by_looking_at_every_piece_left() {
        let mut rng = scx_num::hash::Rng::new(1003);
        let mut pick = |n: u64| rng.next_u64() % n;
        let mut closed = [0; 2];
        for _ in 0..20_000 {
            let places = 1 + pick(8);
            let mut ends: Vec<[u64; 2]> = Vec::new();
            for _ in 0..=pick(3) {
                let ring: Vec<u64> = (0..=pick(4)).map(|_| pick(places)).collect();
                let next = ring.iter().cycle().skip(1);
                ends.extend(ring.iter().zip(next).map(|(&a, &b)| [a, b]));
            }
            for i in (1..ends.len()).rev() {
                let j = usize::try_from(pick(i as u64 + 1)).unwrap();
                ends.swap(i, j);
            }
            if pick(8) == 0 {
                ends.pop();
            }
            for (n, fork) in [Fork::First, Fork::Refused].into_iter().enumerate() {
                let chains = closed_chains(&ends, fork);
                assert_eq!(chains, by_looking(&ends, fork), "{ends:?} {fork:?}");
                closed[n] += usize::from(chains.is_some());
            }
        }
        assert!(
            closed.iter().all(|&n| (1_000..20_000).contains(&n)),
            "{closed:?}"
        );
    }
}
