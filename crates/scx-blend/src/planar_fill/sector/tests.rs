// Written for solidcorex. Apache-2.0.
//! The sector rows on a bump (the pin's `convexity.rs` tests): one way of it is convex, the
//! other not, and the scan's cheap bound skips no violated row.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_algo::bernstein::Bernstein2;
use scx_num::qp::{QpError, QpRows};
use scx_num::vector3d::Vec3;

use super::{DIRECTIONS, SectorRows, curvatures};
use crate::planar_fill::HomNet;
use crate::planar_fill::affine::AffinePatch;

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
    let curv = curvatures(&patches, e, 6).unwrap().unwrap();
    assert_eq!(curv[0].side.abs(), 1.0);
    let rows = SectorRows::new(&patches, &curv, &[None], &[0.0], &[vec![1.0]], 1.0).unwrap();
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
    let curv = curvatures(&patches, e, 6).unwrap().unwrap();
    let rows = SectorRows::new(&patches, &curv, &[Some(0.3)], &[0.0], &[vec![1.0]], 1.0).unwrap();
    let taken = vec![false; rows.slot_count()];
    for t in [-1.0, -1.0e-3, 0.0, 1.0e-3, 1.0] {
        let mut row = Vec::new();
        let mut expected = Vec::new();
        for slot in 0..rows.slot_count() {
            if let Some(b) = rows.row(slot, &mut row) {
                let slack = row[0] * t - b;
                if slack < -1.0e-9 {
                    expected.push(slot);
                }
            }
        }
        let found: Vec<usize> = rows
            .violated(&[t], 0.0, &taken)
            .unwrap()
            .into_iter()
            .map(|(_, s)| s)
            .collect();
        for slot in &expected {
            assert!(found.contains(slot), "t {t}: slot {slot} missed");
        }
    }
}

/// The scan pays for a patch's bounds before them and for each row before it is built, so one that
/// can't pay for a row builds no more.
#[test]
fn the_scan_pays_for_each_row_before_it_is_built() {
    let patches = [bump()];
    let e = Vec3::new(0.0, 0.0, 1.0);
    let curv = curvatures(&patches, e, 6).unwrap().unwrap();
    let rows = SectorRows::new(&patches, &curv, &[None], &[0.0], &[vec![1.0]], 1.0).unwrap();
    let taken = vec![false; rows.slot_count()];
    let scan = |afford: usize| {
        let (before, mut asked) = (rows.rows_built(), Vec::new());
        let out = rows.violated_paid(&[0.0], 0.0, &taken, &mut |products| {
            if asked.len() == afford {
                return Err(QpError::Defect);
            }
            asked.push(products);
            Ok(())
        });
        (out, asked, rows.rows_built() - before)
    };
    let (all, asked, built) = scan(usize::MAX);
    assert_eq!(all, rows.violated(&[0.0], 0.0, &taken));
    assert!(built > 2, "{built}");
    // three values over one unknown and three weights a slot, then five products a row
    let slots = rows.slot_count();
    let bounds = 3 * (slots / (2 * DIRECTIONS) + slots) as u64;
    assert_eq!(asked[0], bounds);
    assert_eq!(asked[1..], vec![5; built]);
    for afford in [0, 1, 3] {
        let (out, _, built) = scan(afford);
        assert_eq!(
            (out, built),
            (Err(QpError::Defect), afford.saturating_sub(1))
        );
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
    let curv = curvatures(&patches, Vec3::new(0.0, 0.0, 1.0), 6)
        .unwrap()
        .unwrap();
    let ways = [vec![1.0, 0.0], vec![0.0, 1.0]];
    let mut rows = SectorRows::new(&patches, &curv, &[None], &[0.0; 2], &ways, 1.0).unwrap();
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
        let curv = curvatures(&patches, Vec3::new(0.0, 0.0, 1.0), 6)
            .unwrap()
            .unwrap();
        let ways: Vec<Vec<f64>> = (0..y.len())
            .map(|f| (0..y.len()).map(|g| f64::from(u8::from(f == g))).collect())
            .collect();
        let at = vec![0.0; y.len()];
        let mut rows = SectorRows::new(&patches, &curv, &[None], &at, &ways, 1.0).unwrap();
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
