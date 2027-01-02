// Written for solidcorex. Apache-2.0.
//! [`simple_loops`] against the same splits made on copies of the whole segments.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Mutex;

use scx_num::vector2d::Point2;
use scx_profile::{Loop2, Seg2, simple_loops};

/// The line that stands for segment `k`.
fn line(k: usize) -> Seg2 {
    let x = f64::from(u32::try_from(k).unwrap_or(u32::MAX));
    Seg2::Line {
        a: Point2::new(x, 0.0),
        b: Point2::new(x + 1.0, 1.0),
    }
}

/// The loops as lists of segments, and every pair of keys asked about, in order: each loop is split
/// at its first key that comes again, and the part after the repeat is split first.
fn by_copies(keys: &[i32], same: impl Fn(i32, i32) -> bool) -> (Vec<Vec<usize>>, Vec<[i32; 2]>) {
    let (mut out, mut asked) = (Vec::new(), Vec::new());
    let mut todo = vec![keys.iter().copied().enumerate().collect::<Vec<_>>()];
    while let Some(ring) = todo.pop() {
        let mut repeat = None;
        'all: for (i, a) in ring.iter().enumerate() {
            for (j, b) in ring.iter().enumerate().skip(i + 1) {
                asked.push([a.1, b.1]);
                if same(a.1, b.1) {
                    repeat = Some((i, j));
                    break 'all;
                }
            }
        }
        if let Some((i, j)) = repeat {
            todo.push(ring[i..j].to_vec());
            todo.push([&ring[j..], &ring[..i]].concat());
        } else {
            out.push(ring.iter().map(|&(k, _)| k).collect());
        }
    }
    (out, asked)
}

/// What a segment carries: it can be moved and not copied.
#[derive(Debug, PartialEq)]
struct Tag(usize);

/// The same loops in the same order, each segment with its data, from the same questions. Also
/// where `same` is a nearness, so that a is b and b is c but a is not c.
#[test]
fn loops_are_split_as_copies_of_the_segments_would_be() {
    let mut seed = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = |below: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 20) % below
    };
    let mut split = 0;
    for round in 0..2_000 {
        let (count, kinds) = (next(24), 1 + next(30));
        let keys: Vec<i32> = (0..count)
            .map(|_| i32::try_from(next(kinds)).unwrap_or(0))
            .collect();
        let near = round % 2;
        let same = |a: i32, b: i32| (a - b).abs() <= near;
        let (loops, questions) = by_copies(&keys, same);

        let asked = Mutex::new(Vec::new());
        let segs = keys.iter().enumerate();
        let segs = segs.map(|(k, &key)| (key, line(k), Tag(k))).collect();
        let got = simple_loops(segs, |&a, &b| {
            asked.lock().unwrap().push([a, b]);
            same(a, b)
        });
        let expected: Vec<(Loop2, Vec<Tag>)> = loops
            .into_iter()
            .map(|l| {
                let segs = l.iter().map(|&k| line(k)).collect();
                (Loop2 { segs }, l.into_iter().map(Tag).collect())
            })
            .collect();
        split += usize::from(got.len() > 1);
        assert_eq!(got, expected, "{keys:?}");
        assert_eq!(asked.into_inner().unwrap(), questions, "{keys:?}");
    }
    assert!(split > 1_000, "{split}");
}
