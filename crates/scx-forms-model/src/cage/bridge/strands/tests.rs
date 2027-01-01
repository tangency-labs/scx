// Written for solidcorex. Apache-2.0.

use super::*;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

#[test]
fn segments_are_nearest_inside_or_at_an_end() {
    let along = [p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0)];
    for (other, wanted) in [
        // Square over it, over it beyond its end, beside it, and through it.
        ([p(1.0, -1.0, 2.0), p(1.0, 1.0, 2.0)], 2.0),
        ([p(7.0, -1.0, 4.0), p(7.0, 1.0, 4.0)], 5.0),
        ([p(1.0, 3.0, 0.0), p(2.0, 3.0, 0.0)], 3.0),
        ([p(1.0, -1.0, 0.0), p(1.0, 1.0, 0.0)], 0.0),
        // In one line, apart and over each other.
        ([p(6.0, 0.0, 0.0), p(9.0, 0.0, 0.0)], 2.0),
        ([p(3.0, 0.0, 0.0), p(9.0, 0.0, 0.0)], 0.0),
    ] {
        let [c, d] = other;
        for other in [[c, d], [d, c]] {
            assert!((between(along, other) - wanted).abs() < 1e-15, "{other:?}");
            assert!((between(other, along) - wanted).abs() < 1e-15, "{other:?}");
        }
    }
}

/// Strands side by side: none meet, and the work grows with their number and not its square.
#[test]
fn strands_side_by_side_are_searched_in_step_with_their_number() {
    let row = |n: usize| {
        let strands: Vec<Vec<Corner>> = (0..n)
            .map(|i| {
                (0..4)
                    .map(|k| (4 * i + k, p(i as f64, 0.0, k as f64)))
                    .collect()
            })
            .collect();
        let mut work = 0;
        let found = meet_anywhere(&strands, 0, |size| {
            work += size;
            Ok::<(), CageError>(())
        });
        assert!(!found.unwrap());
        work
    };
    let (short, long) = (row(64), row(256));
    assert!(long < 5 * short, "{short} and {long}");
}

/// Parallel strands from (x, i gap, 0) to (x, i gap, `high`) in `rows` rows.
fn parallel(n: usize, x: f64, gap: f64, high: f64, rows: usize) -> Vec<Vec<Corner>> {
    let strand = |i: usize| {
        let corner = |k: usize| {
            let height = high * k as f64 / rows as f64;
            (i * (rows + 1) + k, p(x, gap * i as f64, height))
        };
        (0..=rows).map(corner).collect()
    };
    (0..n).map(strand).collect()
}

/// How many pieces are held against each other, and all the work told.
fn looked_at(strands: &[Vec<Corner>]) -> (usize, usize) {
    let (mut pairs, mut work) = (0, 0);
    let mut ask = |size: usize| {
        work += size;
        Ok::<(), CageError>(())
    };
    let search = Search::of(strands, &mut ask).unwrap();
    let met = search.any_near(ask, |_, _| {
        pairs += 1;
        false
    });
    assert!(!met.unwrap());
    (pairs, work)
}

/// Strands a ten-thousandth apart and a hundredth long, at the origin and far from it. The gap is
/// far wider than a millionth of the opening, so no two pieces are near each other in either
/// place.
#[test]
fn a_bridge_far_from_the_origin_is_searched_like_one_at_it() {
    for n in [16, 64] {
        let at = |x: f64| looked_at(&parallel(n, x, 1e-4, 0.01, 16));
        let ((pairs, work), (moved_pairs, moved_work)) = (at(0.0), at(10_000.0));
        println!("{n} strands: {pairs} pairs, work {work}; moved {moved_pairs}, {moved_work}");
        assert_eq!((pairs, moved_pairs), (0, 0));
        assert!(
            work.abs_diff(moved_work) * 50 <= work,
            "{work}, {moved_work}"
        );
    }
}

/// Slanted strands of one row: every two boxes meet, and no two strands do. All 130,816 pairs are
/// looked at, each told before, and a stop ends the search there.
#[test]
fn a_stop_is_heard_while_close_strands_are_searched() {
    let slanted: Vec<Vec<Corner>> = (0..512)
        .map(|i| {
            let aside = 1e-3 * i as f64;
            vec![
                (2 * i, p(aside, -aside, 0.0)),
                (2 * i + 1, p(aside + 9.0, 9.0 - aside, 9.0)),
            ]
        })
        .collect();
    let (pairs, work) = looked_at(&slanted);
    assert_eq!(pairs, 512 * 511 / 2);
    assert!(work > pairs);
    for stop in [0, 1, 600, 5_000, work / 2] {
        let mut told = 0;
        let ended = meet_anywhere(&slanted, 1024, |size| {
            if told + size > stop {
                return Err(super::super::crossed());
            }
            told += size;
            Ok(())
        });
        assert!(ended.is_err() && told <= stop, "{stop}: {told}");
    }
}

/// The same strands with each second one led across its neighbour: the first crossing ends the
/// search, before the other pairs are looked for.
#[test]
fn an_early_crossing_ends_the_search_of_close_strands() {
    let crossing: Vec<Vec<Corner>> = (0..512_usize)
        .map(|i| {
            let (from, to) = (1e-3 * i as f64, 1e-3 * (i ^ 1) as f64);
            vec![
                (2 * i, p(from, -from, 0.0)),
                (2 * i + 1, p(to + 9.0, 9.0 - to, 9.0)),
            ]
        })
        .collect();
    let mut work = 0;
    let met = meet_anywhere(&crossing, 1024, |size| {
        work += size;
        Ok::<(), CageError>(())
    });
    assert!(met.unwrap());
    // The corners, the pieces, and a few steps: not the 130,816 pairs.
    assert!(work < 1024 + 512 + 1_000, "{work}");
}
