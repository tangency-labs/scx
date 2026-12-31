// Written for solidcorex. Apache-2.0.
//! Where a seam's run goes in its face's loop once a rail crosses it
//! ([`Insert::carry_seam`](super::Insert::carry_seam)): the order alone, read from the ends.

use core::ops::Range;

use scx_num::budget::{Budget, Stop};

use super::{InsertError, ring};

/// What becomes of a loop's order at the crossing `q`.
#[derive(Debug, PartialEq)]
pub(super) enum Carried {
    /// The seam does not leave `q` in this loop, or its run stands where it belongs.
    Stays,
    /// The places of the uses, in their new order.
    Moved(Vec<usize>),
    /// No use outside the run comes to `q`.
    Alone,
    /// The run does not come back to `q`, or more than one use outside it comes there.
    Unread,
}

/// Whether one rail alone goes through `q`, `uses` being the ends of every use of the pieces that go
/// into the seam's face later: it comes there once and leaves once. Where two do (two rounds' ways
/// back that share the vertex), which of them the seam is carried across is not told by it.
pub(super) fn one_rail_through<V: Copy + PartialEq>(uses: &[[V; 2]], q: V) -> bool {
    let there = uses.iter().flatten().filter(|&&v| v == q).count();
    (1..=2).contains(&there)
}

/// The order of a loop of `n` uses once the run of its seam (`is_seam`) that leaves `q` follows the
/// one other use that comes to `q`. `span` is a use's start and end, where the draft holds its edge.
///
/// The run goes from the seam's use leaving `q` to the seam's own way back, where that comes to
/// `q`: another rail that one ball rolls may pass `q` too (row `PF11549`, a rim in two edges).
/// Else it goes to the first use back at `q`. Its joins are not read: another rail crossing the
/// seam at its far end may not have re-ended it yet, so the seam's far end can still be the old
/// vertex there while the use after it starts on that rail (PF3064, a notched half torus's rims).
///
/// A fixed number of walks of the loop, paid for before the first and polled at every place.
pub(super) fn carried<V: Copy + PartialEq>(
    n: usize,
    is_seam: impl Fn(usize) -> bool,
    span: impl Fn(usize) -> Option<[V; 2]>,
    q: V,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Carried, InsertError> {
    ring::pay(n, budget, stop)?;
    let first =
        |places: &mut Range<usize>, takes: &dyn Fn(usize) -> bool| first(places, takes, stop);
    let comes = |k: usize| span(k).is_some_and(|[_, b]| b == q);
    let leaves = |k: usize| span(k).is_some_and(|[a, _]| a == q);
    let Some(s0) = first(&mut (0..n), &|k| is_seam(k) && leaves(k))? else {
        return Ok(Carried::Stays);
    };
    let at = |along: usize| (s0 + along) % n;
    let own = first(&mut (1..n), &|j| is_seam(at(j)) && comes(at(j)))?;
    let last = match own {
        Some(j) => Some(j),
        None => first(&mut (0..n), &|j| span(at(j)).is_none_or(|[_, b]| b == q))?,
    };
    let Some(last) = last else {
        return Ok(Carried::Unread);
    };
    // the one other use that comes to `q`: where two do, which of them the seam follows is not
    // decided by the vertex (row PF7074)
    let mut others = last + 1..n;
    let Some(p) = first(&mut others, &|j| comes(at(j)))? else {
        return Ok(Carried::Alone);
    };
    if first(&mut others, &|j| comes(at(j)))?.is_some() {
        return Ok(Carried::Unread);
    }
    if p + 1 == n {
        return Ok(Carried::Stays);
    }
    let mut order = Vec::with_capacity(n);
    for k in 0..n {
        ring::look(stop)?;
        // how far along from the seam's use the place is
        let along = (k + n - s0) % n;
        if along > last {
            order.push(k);
            if along == p {
                order.extend((0..=last).map(at));
            }
        }
    }
    Ok(Carried::Moved(order))
}

/// The first of `places` that `takes`, the places after it left in `places`.
fn first(
    places: &mut Range<usize>,
    takes: &dyn Fn(usize) -> bool,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    for k in places {
        ring::look(stop)?;
        if takes(k) {
            return Ok(Some(k));
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::super::ring::tests::stopped_after;
    use super::*;

    /// The ends of a loop's uses, and which of them are the seam's.
    type Loop = (Vec<[u32; 2]>, Vec<bool>);

    const Q: u32 = 0;

    /// The seam from `Q` to 1, the far rail back to `Q` and on in `pieces` pieces from `Q` to 1, the
    /// seam's way back, and then the rail's piece that comes to `Q` between two others.
    fn long(pieces: u32) -> Loop {
        let mut ends = vec![[Q, 1], [1, Q]];
        let mut from = Q;
        for k in 0..pieces {
            let to = if k + 1 == pieces { 1 } else { 10 + k };
            ends.push([from, to]);
            from = to;
        }
        ends.extend([[1, Q], [2, 3], [3, Q], [Q, 2]]);
        let back = ends.len() - 4;
        let seam = (0..ends.len()).map(|k| k == 0 || k == back).collect();
        (ends, seam)
    }

    fn turned((ends, seam): &Loop, by: usize) -> Loop {
        let (mut ends, mut seam) = (ends.clone(), seam.clone());
        ends.rotate_left(by);
        seam.rotate_left(by);
        (ends, seam)
    }

    fn run((ends, seam): &Loop, budget: &mut Budget, stop: &Stop) -> Result<Carried, InsertError> {
        carried(ends.len(), |k| seam[k], |k| Some(ends[k]), Q, budget, stop)
    }

    /// The whole run of the seam, the far rail in it, goes behind the use that comes to `Q`,
    /// wherever the loop begins, and costs what the loop is long.
    #[test]
    fn a_long_run_is_carried_whole_wherever_the_loop_begins() {
        let one = long(10_000);
        let n = one.0.len();
        for by in [0, 1, 5_000, n - 4, n - 2, n - 1] {
            let l = turned(&one, by);
            let mut budget = Budget::new(n as u64);
            let Ok(Carried::Moved(order)) = run(&l, &mut budget, &Stop::new()) else {
                panic!("turned by {by}");
            };
            let mut places = order.clone();
            places.sort_unstable();
            assert!(places.into_iter().eq(0..n), "turned by {by}");
            // from the seam's use on: its run as it was, then the two others in turn
            let start = order.iter().position(|&k| k == (n - by) % n).unwrap();
            let got: Vec<usize> = (0..n).map(|j| (order[(start + j) % n] + by) % n).collect();
            let want: Vec<usize> = (0..n - 3).chain([n - 1, n - 3, n - 2]).collect();
            assert_eq!(got, want, "turned by {by}");
        }
    }

    /// A run that never comes back, seen at the last place only, and two uses that come to `Q`.
    #[test]
    fn a_late_miss_is_not_read() {
        let (mut ends, seam) = long(10_000);
        for e in &mut ends {
            if e[1] == Q {
                e[1] = 5;
            }
        }
        let read = |ends: Vec<[u32; 2]>| {
            run(
                &(ends, seam.clone()),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
        };
        assert_eq!(read(ends), Carried::Unread);
        let (mut alone, _) = long(10_000);
        let last = alone.len() - 2;
        alone[last][1] = 5;
        assert_eq!(read(alone), Carried::Alone);
        let (mut two, _) = long(10_000);
        let n = two.len();
        two[n - 1][1] = Q;
        assert_eq!(read(two), Carried::Unread);
    }

    /// One rail through `Q`, in one piece or in two that end there, whichever way each runs, and none
    /// or two of them.
    #[test]
    fn two_ways_back_through_one_vertex_are_not_told_apart() {
        let one = [[1, Q], [Q, 2]];
        let other = [[3, Q], [Q, 4]];
        assert!(one_rail_through(&one, Q) && one_rail_through(&other, Q));
        assert!(one_rail_through(&[[1, Q]], Q));
        assert!(!one_rail_through(&[[1, 2], [3, 4]], Q));
        // two whole ways through, each in one stretch cut there: four ends; a way through beside one
        // that only ends there: three
        assert!(!one_rail_through(&[[1, Q], [Q, 2], [3, Q], [Q, 4]], Q));
        assert!(!one_rail_through(&[[1, Q], [Q, 2], [Q, 4]], Q));
        // one rail whose start and end are both at `Q`, as two seam ends on it are: two, whichever way
        // round its uses are told, and three where another only ends there too
        for ring in [
            &[[Q, 1], [1, 2], [2, Q]][..],
            &[[2, Q], [1, 2], [Q, 1]],
            &[[Q, Q]],
        ] {
            assert!(one_rail_through(ring, Q), "{ring:?}");
            assert!(
                !one_rail_through(&[ring, &[[Q, 4]]].concat(), Q),
                "{ring:?}"
            );
        }
        let mut both = [one, other].concat();
        for _ in 0..both.len() {
            both.rotate_left(1);
            assert!(!one_rail_through(&both, Q));
            // the second only ends there
            assert!(!one_rail_through(&both[..3], Q));
            for k in 0..both.len() {
                let mut turned = both.clone();
                turned[k].reverse();
                assert!(!one_rail_through(&turned, Q));
            }
        }
    }

    /// A budget one short of the loop stops it before the first place, and a stop set during
    /// the walk is seen in it.
    #[test]
    fn a_short_grant_and_a_stop_end_the_walk() {
        let l = long(10_000);
        let mut short = Budget::new(l.0.len() as u64 - 1);
        assert!(matches!(
            run(&l, &mut short, &Stop::new()),
            Err(InsertError::Exhausted(_))
        ));
        for looks in [1, 5_000, 10_010, 20_000] {
            let stop = Stop::new();
            let got = stopped_after(&stop, looks, || run(&l, &mut Budget::unlimited(), &stop));
            assert!(matches!(got, Err(InsertError::Stopped)), "after {looks}");
        }
    }
}
