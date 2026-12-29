// Written for solidcorex. Apache-2.0.
//! How far a Bezier piece's offset moves with its end ([`moved_end_bound`]): never less than a dense
//! walk of the two offsets shows, close to it, and refused where an offset folds.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_curve::End;
use scx_curve::offset_moved_end::{MAX_MOVED_DEGREE, NoBound, moved_end_bound};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;

type P = [f64; 2];

fn bound(controls: &[P], end: End, to: P, d: f64) -> Result<f64, NoBound> {
    moved_end_bound(
        controls,
        end,
        to,
        d,
        &mut Budget::new(1 << 16),
        &Stop::new(),
    )
}

/// The point at `t` of the offset of `c` by `d`, to the right of its way.
fn offset_at(c: &[P], d: f64, t: f64) -> P {
    let mut p = c.to_vec();
    while p.len() > 2 {
        p = p
            .windows(2)
            .map(|w| [0, 1].map(|i| w[0][i] + (w[1][i] - w[0][i]) * t))
            .collect();
    }
    let v = [p[1][0] - p[0][0], p[1][1] - p[0][1]];
    let l = v[0].hypot(v[1]);
    [
        p[0][0] + v[0] * t + d * v[1] / l,
        p[0][1] + v[1] * t - d * v[0] / l,
    ]
}

/// The farthest a point of the offset moves, over a thousand places.
fn walked(c: &[P], end: End, to: P, d: f64) -> f64 {
    let mut moved = c.to_vec();
    *match end {
        End::Start => &mut moved[0],
        End::End => moved.last_mut().unwrap(),
    } = to;
    (0..=1000)
        .map(|i| {
            let t = f64::from(i) / 1000.0;
            let (a, b) = (offset_at(c, d, t), offset_at(&moved, d, t));
            (a[0] - b[0]).hypot(a[1] - b[1])
        })
        .fold(0.0, f64::max)
}

fn ends(c: &[P], end: End) -> P {
    if end == End::Start {
        c[0]
    } else {
        c[c.len() - 1]
    }
}

const BOW: [P; 4] = [[0.0, 0.0], [3.0, 4.0], [7.0, 4.0], [10.0, 0.0]];
const PIECES: [&[P]; 5] = [
    &[[0.0, 0.0], [8.0, 6.0]],
    &[[0.0, 0.0], [5.0, 6.0], [10.0, 0.0]],
    &BOW,
    &[[0.0, 0.0], [4.0, 5.0], [6.0, -5.0], [10.0, 0.0]],
    &[
        [0.0, 0.0],
        [2.0, 1.0],
        [5.0, 3.0],
        [7.0, 2.0],
        [9.0, 2.0],
        [12.0, 5.0],
    ],
];

#[test]
fn a_straight_piece_s_end_moves_as_its_closed_form_says() {
    let line = [[2.0, 1.0], [12.0, 1.0]];
    // along itself: the offset's end moves by the move alone, whatever the distance
    for d in [0.0, 3.0, -50.0] {
        let b = bound(&line, End::End, [12.5, 1.0], d).unwrap();
        assert!((0.5..0.5 * 1.02).contains(&b), "{d}: {b}");
    }
    // aside by h over a length l: h - d (1 - cos a) across and d sin a along, tan a = h / l
    for (end, to) in [(End::End, [12.0, 1.3]), (End::Start, [2.0, 0.7])] {
        for d in [2.0, -2.0] {
            let a = 0.3_f64.atan2(10.0);
            let truth = [-1.0, 1.0].map(|s| (0.3 + s * 2.0 * (1.0 - a.cos())).hypot(2.0 * a.sin()));
            let b = bound(&line, end, to, d).unwrap();
            assert!(b >= truth[0] && b <= truth[1] * 1.02, "{b} {truth:?}");
        }
    }
}

#[test]
fn no_place_of_the_offset_moves_farther_than_the_bound() {
    for c in PIECES {
        for end in [End::Start, End::End] {
            for d in [0.0, 0.4, -0.4, 1.0, -1.0] {
                for (k, size) in [1e-1, 1e-3, 1e-6].into_iter().enumerate() {
                    for turn in 0..6 {
                        let a = f64::from(turn) + k as f64;
                        let e = ends(c, end);
                        let to = [e[0] + size * a.cos(), e[1] + size * a.sin()];
                        let b = bound(c, end, to, d).unwrap();
                        let made = walked(c, end, to, d);
                        assert!(
                            b >= made * (1.0 - 1e-9),
                            "{c:?} {end:?} {d} {size}: {b} < {made}"
                        );
                        // and the bound is brought near the farthest of them
                        assert!(
                            b <= made * 1.02 + 1e-13,
                            "{c:?} {end:?} {d} {size}: {b} > {made}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn turned_moved_run_back_and_mirrored_pieces_have_the_same_bound() {
    let to = [10.0006, -0.0008];
    let plain = bound(&BOW, End::End, to, 1.5).unwrap();
    let near = |b: f64, slack: f64| assert!((b - plain).abs() <= slack * plain, "{b} {plain}");
    let mut back = BOW;
    back.reverse();
    near(bound(&back, End::Start, to, -1.5).unwrap(), 1e-9);
    let flip = |p: P| [p[0], -p[1]];
    near(
        bound(&BOW.map(flip), End::End, flip(to), -1.5).unwrap(),
        1e-9,
    );
    for (a, x, y) in [(0.6_f64, 0.0, 0.0), (2.2, -40.0, 9.0)] {
        let place = |p: P| {
            [
                p[0] * a.cos() - p[1] * a.sin() + x,
                p[0] * a.sin() + p[1] * a.cos() + y,
            ]
        };
        near(
            bound(&BOW.map(place), End::End, place(to), 1.5).unwrap(),
            1e-2,
        );
    }
    // a million out the end's two places are doubles 1e-10 apart: the bound is of the move made
    let far = |p: P| [p[0] + 1e6, p[1] - 1e6];
    near(bound(&BOW.map(far), End::End, far(to), 1.5).unwrap(), 1e-5);
}

#[test]
fn an_end_that_stays_moves_nothing() {
    for c in PIECES {
        assert_eq!(bound(c, End::End, ends(c, End::End), 0.5), Ok(0.0));
    }
}

#[test]
fn an_offset_past_the_least_radius_is_refused_on_that_side_alone() {
    // y = x (10 - x) / 5 turns right all along, tightest on top with radius 2.5
    let arch = [[0.0, 0.0], [5.0, 10.0], [10.0, 0.0]];
    let to = [10.0, 1e-6];
    let ask = |d: f64| bound(&arch, End::End, to, d);
    assert!(ask(2.49).is_ok() && ask(-2.51).is_ok() && ask(-100.0).is_ok());
    for d in [2.5, 2.51, 40.0] {
        assert_eq!(ask(d), Err(NoBound::GivenFolds), "{d}");
    }
    // the cusp comes with the move: the top's radius goes from 2.5 to under 2.4
    assert!(bound(&arch, End::End, [9.0, 0.0], -2.4).is_ok());
    assert_eq!(
        bound(&arch, End::End, [9.0, 0.0], 2.4),
        Err(NoBound::MovedFolds)
    );
}

#[test]
fn a_piece_that_stops_is_refused() {
    let to = [3.0, 1e-6];
    let at_end = [[0.0, 0.0], [1.0, 2.0], [3.0, 0.0], [3.0, 0.0]];
    assert_eq!(bound(&at_end, End::End, to, 0.1), Err(NoBound::GivenFolds));
    let cusp = [[0.0, 0.0], [3.0, 3.0], [0.0, 3.0], [3.0, 0.0]];
    assert_eq!(bound(&cusp, End::End, to, 0.0), Err(NoBound::GivenFolds));
    let point = [[1.0, 1.0]; 3];
    assert_eq!(bound(&point, End::End, to, 0.0), Err(NoBound::GivenFolds));
    // the end moved onto its neighbour, and a line turned about: the move is what is too much
    let e = bound(&BOW, End::End, BOW[2], 0.0);
    assert_eq!(e, Err(NoBound::MovedFolds));
    let line = [[0.0, 0.0], [1.0, 0.0]];
    assert_eq!(
        bound(&line, End::End, [-1.0, 0.0], 0.5),
        Err(NoBound::MoveTooLarge)
    );
}

#[test]
fn what_is_no_input_is_refused() {
    let to = [1.0, 0.0];
    for (c, d) in [
        (vec![], 1.0),
        (vec![[0.0, 0.0]], 1.0),
        (vec![[0.0, 0.0], [f64::NAN, 0.0]], 1.0),
        (vec![[0.0, 0.0], [2.0, 0.0]], f64::INFINITY),
        (vec![[0.0, 0.0]; 80], 1.0),
    ] {
        assert_eq!(bound(&c, End::End, to, d), Err(NoBound::Input));
    }
    // one point more than a piece may have, and the most it may
    let row = |n: usize| (0..n).map(|i| [i as f64, 0.0]).collect::<Vec<_>>();
    let (most, over) = (row(MAX_MOVED_DEGREE + 1), row(MAX_MOVED_DEGREE + 2));
    let last = |c: &[[f64; 2]]| [c[c.len() - 1][0], 1e-3];
    // the last leg, 1 long, turns by 0.001: the end moves that far across, and its offset by 1 as
    // far along again
    let made = 1e-3_f64.hypot(1e-3_f64.atan().sin());
    let b = bound(&most, End::End, last(&most), 1.0).unwrap();
    assert!((made * (1.0 - 1e-6)..1.02 * made).contains(&b), "{b}");
    assert_eq!(
        bound(&over, End::End, last(&over), 1.0),
        Err(NoBound::Input)
    );
    let nowhere = [f64::INFINITY, 0.0];
    assert_eq!(bound(&BOW, End::End, nowhere, 1.0), Err(NoBound::Input));
}

#[test]
fn every_budget_short_of_the_work_and_a_set_stop_end_it() {
    let run = |limit: u64, stop: &Stop| {
        let mut budget = Budget::new(limit);
        let b = moved_end_bound(PIECES[4], End::End, [12.0, 5.001], 0.8, &mut budget, stop);
        (b, budget.used())
    };
    let (whole, used) = run(1 << 20, &Stop::new());
    assert!(whole.is_ok() && used < 2_000, "{used}");
    assert_eq!(run(used, &Stop::new()), (whole, used));
    for limit in 0..used {
        let e = run(limit, &Stop::new()).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {used}: {e:?}");
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(run(1 << 20, &stop).0, Err(NoBound::Stopped));
}
