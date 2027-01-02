// Written for solidcorex. Apache-2.0.
//! The sector rows on a bump (the pin's `convexity.rs` tests): one way of it is convex, the
//! other not, and the scan's cheap bound skips no violated row.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use scx_algo::bernstein::Bernstein2;
use scx_make::PatchError;
use scx_num::budget::{Budget, Stop};
use scx_num::qp::{QpError, QpRows};
use scx_num::vector3d::Vec3;

use super::{Curvatures, DIRECTIONS, SectorRows, curvatures};
use crate::fill::FillError;
use crate::planar_fill::affine::AffinePatch;
use crate::planar_fill::{HomNet, Work};

/// The curvatures of `patches` along `e`, none of which folds.
fn curved(patches: &[AffinePatch], e: Vec3) -> Vec<Curvatures> {
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let work = &mut Work { budget, stop };
    curvatures(patches, e, 6, work).unwrap().unwrap()
}

/// The rows of `patches` over `particular + sum_f t_f directions[f]`, within `limit`, and what they
/// charged.
fn rows_within(
    patches: &[AffinePatch],
    curv: &[Curvatures],
    kernel: &[Option<f64>],
    particular: &[f64],
    directions: &[Vec<f64>],
    limit: u64,
) -> (Result<SectorRows, FillError>, u64) {
    let (mut budget, stop) = (Budget::new(limit), &Stop::new());
    let work = &mut Work {
        budget: &mut budget,
        stop,
    };
    let rows = SectorRows::new(patches, curv, kernel, particular, directions, 1.0, work);
    (rows, budget.charged())
}

/// [`rows_within`] no limit.
fn rows_of(
    patches: &[AffinePatch],
    curv: &[Curvatures],
    kernel: &[Option<f64>],
    particular: &[f64],
    directions: &[Vec<f64>],
) -> SectorRows {
    let rows = rows_within(patches, curv, kernel, particular, directions, u64::MAX);
    rows.0.unwrap()
}

/// A planar degree (2, 2) net over the unit square, moved along z by one unknown times the
/// bump `u^2 + v^2` (Bernstein coefficients `b_i + b_j`, `b = (0, 0, 1)`).
fn bump() -> AffinePatch {
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            pts.push([f64::from(i) / 2.0, f64::from(j) / 2.0, 0.0, 1.0]);
        }
    }
    let b = [0.0, 0.0, 1.0];
    let z = b
        .iter()
        .flat_map(|bi| b.iter().map(move |bj| bi + bj))
        .collect();
    AffinePatch {
        base: HomNet { p: 2, q: 2, pts },
        shares: vec![(0, Bernstein2::new(2, 2, z).unwrap())],
    }
}

/// Every row of the source, dense.
fn dense(rows: &SectorRows) -> Vec<(Vec<f64>, f64)> {
    let mut out = Vec::new();
    let mut row = Vec::new();
    for slot in 0..rows.slot_count() {
        if let Some(b) = rows.row(slot, &mut row) {
            out.push((row.clone(), b));
        }
    }
    out
}

fn met(rows: &[(Vec<f64>, f64)], t: f64) -> bool {
    rows.iter().all(|(c, b)| c[0] * t >= *b)
}

#[test]
fn a_bump_is_convex_one_way_only() {
    let patches = [bump()];
    let e = Vec3::new(0.0, 0.0, 1.0);
    let curv = curved(&patches, e);
    assert_eq!(curv[0].side.abs(), 1.0);
    let rows = rows_of(&patches, &curv, &[None], &[0.0], &[vec![1.0]]);
    // 4 pieces, the fan of 16 directions and its closing one in pairs
    // at the largest degrees of l, m and n
    let (dp, dq) = curv[0]
        .fundamentals
        .at_zero
        .iter()
        .map(Bernstein2::degrees)
        .fold((0, 0), |(a, b), (p, q)| (a.max(p), b.max(q)));
    assert_eq!((dp, dq), (7, 7));
    assert_eq!(rows.slot_count(), 4 * (dp + 1) * (dq + 1) * 2 * DIRECTIONS);
    let all = dense(&rows);
    assert!(!all.is_empty());
    // z = t (u^2 + v^2) bends one way for t > 0 and the other for t < 0: exactly one meets
    // every row, and the flat patch, held a little inside, meets none of them all
    assert_ne!(met(&all, 1.0), met(&all, -1.0));
    assert!(!met(&all, 0.0));
}

#[test]
fn the_scan_finds_every_violated_row() {
    let patches = [bump()];
    let e = Vec3::new(0.0, 0.0, 1.0);
    let curv = curved(&patches, e);
    let rows = rows_of(&patches, &curv, &[Some(0.3)], &[0.0], &[vec![1.0]]);
    let taken = vec![false; rows.slot_count()];
    // a fan with a singular direction: two rows to each of its steps
    let pairs = 2 * (DIRECTIONS + 1);
    for t in [-1.0, -1.0e-3, 0.0, 1.0e-3, 1.0] {
        let mut row = Vec::new();
        // violated by more than any rounding, and at all
        let (mut expected, mut violated) = (Vec::new(), BTreeSet::new());
        for slot in 0..rows.slot_count() {
            if let Some(b) = rows.row(slot, &mut row) {
                let slack = row[0] * t - b;
                if slack < -1.0e-9 {
                    expected.push(slot);
                }
                if slack < 0.0 {
                    violated.insert(slot);
                }
            }
        }
        let found: Vec<usize> = rows
            .violated(&[t], 0.0, &taken)
            .unwrap()
            .into_iter()
            .map(|(_, s)| s)
            .collect();
        // one row of each coefficient that has a violated one, and no row that is met
        let of: BTreeSet<usize> = found.iter().map(|s| s / pairs).collect();
        assert_eq!(of.len(), found.len(), "t {t}");
        assert!(expected.iter().all(|s| of.contains(&(s / pairs))), "t {t}");
        assert!(found.iter().all(|slot| violated.contains(slot)), "t {t}");
    }
}

/// The rows' coefficients are paid for by their size before they are made: four times the patch's
/// heights cost about four times as much, and each limit short of the cost ends as out of budget.
#[test]
fn the_rows_pay_for_their_coefficients() {
    let within = |heights: usize, limit| {
        let mut patch = bump();
        let z = patch.shares[0].1.clone();
        patch.shares = (0..heights).map(|h| (h, z.clone())).collect();
        let patches = [patch];
        let curv = curved(&patches, Vec3::new(0.0, 0.0, 1.0));
        let (at, way) = (vec![0.0; heights], vec![1.0; heights]);
        rows_within(&patches, &curv, &[None], &at, &[way], limit)
    };
    let (few, many) = (within(100, u64::MAX).1, within(400, u64::MAX).1);
    assert!(
        few >= 3 && many > 3 * few && many <= 4 * few,
        "{few} {many}"
    );
    for limit in 0..many {
        let (out, used) = within(400, limit);
        assert!(
            matches!(&out, Err(FillError::Patch(PatchError::Exhausted(x))) if x.limit == limit),
            "{limit} of {many}"
        );
        assert!(used > limit && used <= many, "{used} of {limit}");
    }
    assert!(within(400, many).0.is_ok());
}

/// The scan pays for a patch's bounds before them and for each row before it is built, so one that
/// can't pay for a row builds no more. At this tolerance no bound decides a row that isn't met.
#[test]
fn the_scan_pays_for_each_row_before_it_is_built() {
    let patches = [bump()];
    let e = Vec3::new(0.0, 0.0, 1.0);
    let curv = curved(&patches, e);
    let taken = vec![false; 4 * 64 * 2 * DIRECTIONS];
    let scan = |afford: usize| {
        let rows = rows_of(&patches, &curv, &[None], &[0.0], &[vec![1.0]]);
        let mut asked = Vec::new();
        let out = rows.violated_paid(&[0.0], 1.0, &taken, &mut |products| {
            if asked.len() == afford {
                return Err(QpError::Defect);
            }
            asked.push(products);
            Ok(())
        });
        (out, asked, rows.rows_built())
    };
    let (all, asked, built) = scan(usize::MAX);
    assert_eq!(all, Ok(Vec::new()));
    assert!(built > 2, "{built}");
    // the one height and its size, the shares of `l`, `m` and `n` in 4 pieces of 64 coefficients;
    // then three weights a slot of each coefficient, three values an unknown where its rows are
    // first asked for, four products a row and one for its slack
    assert_eq!(asked[..4], [2, 256, 256, 256]);
    let count = |of: u64| asked.iter().filter(|a| **a == of).count();
    assert_eq!(count(3 * 2 * DIRECTIONS as u64), 256);
    assert_eq!((count(4), count(1)), (built, built));
    assert_eq!(4 + 256 + count(3) + 2 * built, asked.len());
    for afford in [0, 1, 3, 4, 5, 6, 7, 8, 40, asked.len() - 1] {
        let (out, paid, built) = scan(afford);
        assert_eq!(out, Err(QpError::Defect), "{afford}");
        let rows = paid.iter().filter(|a| **a == 4).count();
        assert_eq!(built, rows, "{afford}");
    }
}

/// A slack past the doubles says nothing of its row: the scan gives each such row, the one held
/// beside the patches' too, and none for met.
#[test]
fn a_slack_that_overflows_is_not_taken_for_met() {
    let mut patch = bump();
    let z = patch.shares[0].1.clone();
    patch.shares.push((1, z));
    let patches = [patch];
    let curv = curved(&patches, Vec3::new(0.0, 0.0, 1.0));
    let ways = [vec![1.0, 0.0], vec![0.0, 1.0]];
    let mut rows = rows_of(&patches, &curv, &[None], &[0.0; 2], &ways);
    rows.hold(vec![1.0, 1.0], 0.0);
    let taken = vec![false; rows.slot_count()];
    for t in [1.5e308, -1.5e308] {
        let found = rows.violated(&[t, t], 0.0, &taken).unwrap();
        let mut row = Vec::new();
        let mut past = 0;
        for slot in 0..rows.slot_count() {
            let Some(b) = rows.row(slot, &mut row) else {
                continue;
            };
            let size = b.abs() + row.iter().map(|c| (c * t).abs()).sum::<f64>();
            if !size.is_finite() {
                past += 1;
                assert!(found.iter().any(|&(_, s)| s == slot), "{t}: slot {slot}");
            }
        }
        assert!(past > 1, "{t}: {past}");
        assert!(found.iter().any(|&(_, s)| s + 1 == rows.slot_count()));
    }
}

/// The held row's terms of opposite signs cancel while the sum of their sizes overflows: it is given
/// too, where it holds (`y0 + y1 >= 0`) and where it misses by 1 (`y0 + y1 + y2 >= 0`). With `y`
/// small it is judged by its slack.
#[test]
fn a_held_row_whose_terms_cancel_past_the_doubles_is_not_taken_for_met() {
    let last = |y: &[f64]| {
        let mut patch = bump();
        let z = patch.shares[0].1.clone();
        patch.shares = (0..y.len()).map(|f| (f, z.clone())).collect();
        let patches = [patch];
        let curv = curved(&patches, Vec3::new(0.0, 0.0, 1.0));
        let ways: Vec<Vec<f64>> = (0..y.len())
            .map(|f| (0..y.len()).map(|g| f64::from(u8::from(f == g))).collect())
            .collect();
        let at = vec![0.0; y.len()];
        let mut rows = rows_of(&patches, &curv, &[None], &at, &ways);
        rows.hold(vec![1.0; y.len()], 0.0);
        let taken = vec![false; rows.slot_count()];
        let found = rows.violated(y, 0.0, &taken).unwrap();
        found
            .into_iter()
            .find(|&(_, s)| s + 1 == rows.slot_count())
            .map(|(slack, _)| slack)
    };
    assert_eq!(last(&[1.5e308, -1.5e308]), Some(f64::INFINITY));
    assert_eq!(last(&[1.5e308, -1.0, -1.5e308]), Some(f64::INFINITY));
    assert_eq!(last(&[1.5, -1.5]), None);
    assert!(last(&[1.5, -1.0, -1.5]).is_some_and(|slack| (slack + 1.0).abs() < 1e-14));
}
