// Written for solidcorex. Apache-2.0.
//! The dual method on programmes of known answer, and its working set over a source of rows
//! (the pin's `qp.rs` tests, on the one solve path).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use scx_base::hash::Rng;

use super::{DenseRows, LANES, QpOutcome, QpRows, Solve, dual_qp, scan, violation};
use crate::matrix::Matrix;

/// Every other slot holds no row, so slots and dense rows differ.
struct SparseRows {
    dense: Vec<(Vec<f64>, f64)>,
}

impl QpRows for SparseRows {
    fn slot_count(&self) -> usize {
        2 * self.dense.len()
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        if slot & 1 == 1 {
            return None;
        }
        let (c, b) = &self.dense[slot / 2];
        scratch.clear();
        scratch.extend_from_slice(c);
        Some(*b)
    }
}

fn square(n: usize, v: &[f64]) -> Matrix {
    Matrix::from_row_major(n, n, v.to_vec()).unwrap()
}

/// The same programme over the sparse source and over its dense rows.
fn compare(gm: &[f64], g: &[f64], rows: &SparseRows) -> QpOutcome {
    let n = g.len();
    let c: Vec<f64> = rows.dense.iter().flat_map(|(c, _)| c.clone()).collect();
    let b: Vec<f64> = rows.dense.iter().map(|(_, b)| *b).collect();
    let cm = Matrix::from_row_major(b.len(), n, c).unwrap();
    let dense = dual_qp(
        &square(n, gm),
        g,
        &DenseRows::new(&cm, &b).unwrap(),
        1.0e-13,
    )
    .unwrap();
    let streamed = dual_qp(&square(n, gm), g, rows, 1.0e-13).unwrap();
    assert_eq!(streamed.outcome, dense.outcome);
    streamed.outcome
}

#[test]
fn rows_keep_their_slots_skips_and_ties() {
    let rows = SparseRows {
        dense: vec![(vec![1.0], 1.0); 4],
    };
    let mut taken = vec![false; rows.slot_count()];
    // the slack -1 less its rounding bound
    let s = violation(&[1.0], 1.0, &[0.0]);
    assert_eq!(s, -1.0 + 2.0 * f64::EPSILON);
    assert_eq!(
        rows.violated(&[0.0], 1.0e-13, &taken).unwrap(),
        vec![(s, 0), (s, 2), (s, 4), (s, 6)]
    );
    taken[0] = true;
    assert_eq!(
        rows.violated(&[0.0], 1.0e-13, &taken).unwrap(),
        vec![(s, 2), (s, 4), (s, 6)]
    );
    assert_eq!(compare(&[1.0], &[0.0], &rows), QpOutcome::Solved(vec![1.0]));
}

#[test]
fn infeasible_rows_are_proven_and_an_indefinite_g_refused() {
    let rows = SparseRows {
        dense: vec![(vec![1.0], 1.0), (vec![-1.0], 0.0)],
    };
    assert_eq!(
        compare(&[1.0], &[0.0], &rows),
        QpOutcome::Infeasible { proven: true }
    );
    assert_eq!(compare(&[0.0], &[0.0], &rows), QpOutcome::NotDefinite);
}

/// An infinite pivot is refused, in the first row and after it. Its unknown came out as 0.
#[test]
fn a_g_with_an_infinite_pivot_is_refused() {
    let rows = SparseRows {
        dense: vec![(vec![1.0, 0.0], -1.0)],
    };
    let inf = f64::INFINITY;
    for gm in [[inf, 0.0, 0.0, 1.0], [1.0, 0.0, 0.0, inf]] {
        assert_eq!(compare(&gm, &[1.0, 1.0], &rows), QpOutcome::NotDefinite);
    }
}

/// A row that `y = 1e15` meets is `proven` infeasible: the outcome's doc says so.
#[test]
fn a_row_of_a_very_small_coefficient_is_proven_only_near_the_origin() {
    let rows = SparseRows {
        dense: vec![(vec![1e-15], 1.0)],
    };
    assert_eq!(
        compare(&[1.0], &[0.0], &rows),
        QpOutcome::Infeasible { proven: true }
    );
}

/// `y = 0.9` meets both rows. The quotient of a multiplier and its step overflows, so the
/// method has no step, but the multiplier is positive and shows nothing.
#[test]
fn a_step_that_overflows_proves_nothing() {
    let rows = SparseRows {
        dense: vec![(vec![1e290], 0.5e290), (vec![1e-7], 0.8e-7)],
    };
    assert_eq!(
        compare(&[1e302], &[0.0], &rows),
        QpOutcome::Infeasible { proven: false }
    );
}

#[test]
fn a_solution_is_finite_and_its_rows_are_shown_met() {
    let solve = |gm: f64, g: f64, c: f64, b: f64, tol: f64| {
        let cm = Matrix::from_row_major(1, 1, vec![c]).unwrap();
        dual_qp(
            &square(1, &[gm]),
            &[g],
            &DenseRows::new(&cm, &[b]).unwrap(),
            tol,
        )
        .unwrap()
        .outcome
    };
    let none = QpOutcome::Infeasible { proven: false };
    // a NaN in `g`, in a row, in its right-hand side and in the tolerance
    assert_eq!(solve(1.0, f64::NAN, 1.0, 0.0, 0.0), none);
    assert_eq!(solve(1.0, 0.0, f64::NAN, 0.0, 0.0), none);
    assert_eq!(solve(1.0, 0.0, 1.0, f64::NAN, 0.0), none);
    assert_eq!(solve(1.0, 0.0, 1.0, 5.0, f64::NAN), none);
    // `y` overflows, on the side where the row does not hold and on the side where it does
    assert_eq!(solve(1e-300, 1e200, 1.0, 0.0, 0.0), none);
    assert_eq!(solve(1e-300, -1e200, 1.0, 0.0, 0.0), none);
    // `y = -1e200` is finite, and the row's slack there overflows
    assert_eq!(solve(1.0, 1e200, 1e200, 0.0, 0.0), none);
    assert_eq!(
        solve(1.0, 1e200, 1.0, 0.0, 0.0),
        QpOutcome::Solved(vec![0.0])
    );
}

/// The terms of `1e308 (y0 - y1) >= 0` are finite at `y = (1, 1)` and cancel, but the sum of their
/// sizes, the norm the rounding bound is taken from, overflows: the row holds, and is not shown to.
/// The same row at the size of 1 is met, and the solution is that of the free programme.
#[test]
fn a_row_whose_sizes_overflow_in_their_sum_is_not_shown_met() {
    let solve = |c: f64| {
        let rows = SparseRows {
            dense: vec![(vec![c, -c], 0.0)],
        };
        compare(&[1.0, 0.0, 0.0, 1.0], &[-1.0, -1.0], &rows)
    };
    assert_eq!(solve(1e308), QpOutcome::Infeasible { proven: false });
    assert_eq!(solve(1.0), QpOutcome::Solved(vec![1.0, 1.0]));
}

/// `1e308 y >= 1.5e308` is `y >= 1.5`, but the size of its slack's terms is past the doubles: that
/// says nothing of the row, so it is not taken for met: in the first scan (`y = 1` misses it), nor,
/// for `1e150 y >= 1.5e308`, in the working set's, by one row or by four side by side.
#[test]
fn a_row_whose_slack_overflows_is_not_taken_for_met() {
    let solve = |g: f64, rows: usize, c: f64, b: f64| {
        let cm = Matrix::from_row_major(rows, 1, vec![c; rows]).unwrap();
        let b = vec![b; rows];
        let rows = DenseRows::new(&cm, &b).unwrap();
        dual_qp(&square(1, &[1.0]), &[g], &rows, 1e-13)
            .unwrap()
            .outcome
    };
    // (g, then a row and the same row scaled, whose least y is the last)
    for (g, [c, b], [least, unit]) in [
        (-1.0, [1e308, 1.5e308], [1.5, 1.0]),
        (0.0, [1e150, 1.5e308], [1.5e158, 1.0]),
    ] {
        for rows in [1, LANES, LANES + 1] {
            assert_eq!(
                solve(g, rows, c, b),
                QpOutcome::Infeasible { proven: false },
                "{c} {rows}"
            );
            let QpOutcome::Solved(y) = solve(g, rows, unit, least) else {
                panic!("{c} {rows}")
            };
            assert!((y[0] / least - 1.0).abs() < 1e-15, "{c} {rows}: {y:?}");
        }
    }
}

#[test]
fn a_row_is_violated_only_past_its_rounding() {
    let b = f64::from_bits(1.0_f64.to_bits() + 1);
    let rows = SparseRows {
        dense: vec![(vec![1.0], b)],
    };
    let taken = vec![false; rows.slot_count()];
    // short of b by one ulp: within the dot product's rounding
    assert!(rows.violated(&[1.0], 0.0, &taken).unwrap().is_empty());
    let y = [0.5];
    assert_eq!(
        rows.violated(&y, 0.0, &taken).unwrap(),
        vec![(violation(&[1.0], b, &y), 0)]
    );
    assert!(violation(&[1.0], b, &y) > 0.5 - b);
}

/// `min (y0 - 1)^2 + (y1 - 2)^2` subject to `y0 + y1 <= 2` and `y0 >= 0.75`: the projection of
/// `(1, 2)` onto the line is `(0.5, 1.5)`, outside the second row, so both bind at
/// `(0.75, 1.25)`, with multipliers `1.5` and `1` (the KKT conditions checked).
#[test]
fn a_two_row_programme_meets_its_kkt_conditions() {
    let gm = square(2, &[2.0, 0.0, 0.0, 2.0]);
    let g = [-2.0, -4.0];
    let cm = Matrix::from_row_major(2, 2, vec![-1.0, -1.0, 1.0, 0.0]).unwrap();
    let b = [-2.0, 0.75];
    let Solve { outcome, work } =
        dual_qp(&gm, &g, &DenseRows::new(&cm, &b).unwrap(), 1.0e-13).unwrap();
    let QpOutcome::Solved(y) = outcome else {
        panic!("feasible");
    };
    assert!(
        (y[0] - 0.75).abs() <= 1.0e-15 && (y[1] - 1.25).abs() <= 1.0e-15,
        "{y:?}"
    );
    // gradient G y + g = C' u with u >= 0: (-0.5, -1.5) = u0 (-1, -1) + u1 (1, 0)
    let grad = [2.0 * y[0] - 2.0, 2.0 * y[1] - 4.0];
    let u0 = -grad[1];
    let u1 = grad[0] + u0;
    assert!(u0 > 0.0 && u1 > 0.0, "{u0} {u1}");
    assert!(work.steps >= 2);
    // with only the first row, its projection
    let one = Matrix::from_row_major(1, 2, vec![-1.0, -1.0]).unwrap();
    let solved = dual_qp(&gm, &g, &DenseRows::new(&one, &b[..1]).unwrap(), 1.0e-13).unwrap();
    let QpOutcome::Solved(y) = solved.outcome else {
        panic!("feasible");
    };
    assert!(
        (y[0] - 0.5).abs() <= 1.0e-15 && (y[1] - 1.5).abs() <= 1.0e-15,
        "{y:?}"
    );
}

/// The terms of `1e308 y >= 1.5e308` at `y = 0.5` are finite, but their rounding bound is not. An
/// infinite bound does not show the row met: it needs `y >= 1.5`.
#[test]
fn a_row_whose_rounding_bound_overflows_is_not_shown_met() {
    let y = [0.5];
    assert_eq!(violation(&[1.0e308], 1.5e308, &y), f64::INFINITY);
    let rows = SparseRows {
        dense: vec![(vec![1.0e308], 1.5e308)],
    };
    assert_eq!(
        rows.violated(&y, 1.0e-13, &[false; 2]).unwrap(),
        vec![(f64::INFINITY, 0)]
    );
    assert_eq!(
        compare(&[1.0], &[-0.5], &rows),
        QpOutcome::Infeasible { proven: false }
    );
}

/// `y = (1, 0)` meets each row exactly. In the check, `r_a b_a` are about `2e16` and `-2e16`: their
/// sum rounds by more than the relative slack, so it proves nothing.
#[test]
fn rows_whose_terms_cancel_are_not_proven_infeasible() {
    let rows = SparseRows {
        dense: vec![
            (vec![1.0, -1.0e8], 1.0),
            (vec![-7.0e8, 0.0], -7.0e8),
            (vec![1.0e8, 0.5], 1.0e8),
        ],
    };
    for (c, b) in &rows.dense {
        assert_eq!(c[0] * 1.0 + c[1] * 0.0, *b);
    }
    assert_ne!(
        compare(&[1.0, 0.0, 0.0, 1.0], &[0.0, 0.5], &rows),
        QpOutcome::Infeasible { proven: true }
    );
}

/// Records the slots taken at each scan. The first family's rows all hold `x >= 1`; once they
/// bind, the second family's hold `y - x >= 0`.
struct BlockRows {
    scans: Mutex<Vec<Vec<usize>>>,
}

impl QpRows for BlockRows {
    fn slot_count(&self) -> usize {
        8002
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        if slot & 1 == 1 {
            return None;
        }
        scratch.clear();
        if slot < 4002 {
            scratch.extend_from_slice(&[1.0, 0.0]);
            Some(1.0)
        } else {
            scratch.extend_from_slice(&[-1.0, 1.0]);
            Some(0.0)
        }
    }

    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> super::Result<Vec<(f64, usize)>> {
        self.scans.lock().unwrap().push(
            taken
                .iter()
                .enumerate()
                .filter_map(|(i, &v)| v.then_some(i))
                .collect(),
        );
        let mut out = Vec::new();
        for (slot, &selected) in taken.iter().enumerate() {
            if selected || slot & 1 == 1 {
                continue;
            }
            let (c, b) = if slot < 4002 {
                ([1.0, 0.0], 1.0)
            } else {
                ([-1.0, 1.0], 0.0)
            };
            let s = violation(&c, b, y);
            if s < -tol {
                out.push((s, slot));
            }
        }
        Ok(out)
    }
}

#[test]
fn the_working_set_takes_blocks_of_two_thousand_and_continues() {
    let rows = BlockRows {
        scans: Mutex::new(Vec::new()),
    };
    let gm = square(2, &[1.0, 0.0, 0.0, 1.0]);
    let Solve { outcome, work } = dual_qp(&gm, &[0.0, 0.0], &rows, 1.0e-13).unwrap();
    let cm = Matrix::from_row_major(2, 2, vec![1.0, 0.0, -1.0, 1.0]).unwrap();
    let reference = dual_qp(
        &gm,
        &[0.0, 0.0],
        &DenseRows::new(&cm, &[1.0, 0.0]).unwrap(),
        1.0e-13,
    )
    .unwrap();
    assert_eq!(outcome, reference.outcome);
    let QpOutcome::Solved(y) = outcome else {
        panic!("feasible two-row programme");
    };
    assert!(y.iter().all(|&v| (v - 1.0).abs() <= 4.0 * f64::EPSILON));
    assert_eq!(work.peak_rows_held, 4000);
    assert!(work.steps > 0);
    let scans = rows.scans.lock().unwrap();
    assert_eq!(scans.len(), 3);
    assert!(scans[0].is_empty());
    assert_eq!(scans[1], (0..4000).step_by(2).collect::<Vec<_>>());
    assert_eq!(scans[2].len(), 4000);
    assert!(!scans[2].contains(&4000));
    assert_eq!(
        &scans[2][2000..],
        &(4002..8002).step_by(2).collect::<Vec<_>>()
    );
}

#[test]
fn mismatched_dimensions_are_refused() {
    let gm = square(2, &[1.0, 0.0, 0.0, 1.0]);
    let cm = Matrix::from_row_major(1, 3, vec![1.0, 0.0, 0.0]).unwrap();
    let rows = DenseRows::new(&cm, &[1.0]).unwrap();
    assert_eq!(
        dual_qp(&gm, &[0.0], &rows, 0.0),
        Err(super::QpError::Dimensions)
    );
    assert_eq!(
        dual_qp(&gm, &[0.0, 0.0], &rows, 0.0),
        Err(super::QpError::Dimensions)
    );
    assert!(DenseRows::new(&cm, &[]).is_none());
}

/// The scan of four rows side by side gives each row's [`violation`] to the bit, on full
/// blocks of four and on a last block of fewer (the pin's `scan_rows` against `violation`):
/// rows of mixed signs and magnitudes, so their sums round.
#[test]
fn the_four_row_scan_is_each_rows_violation_to_the_bit() {
    let n = 7;
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        // in [-1, 1) times a power of ten from 1e-3 to 1e3
        let unit = (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0;
        unit * [1e-3, 1e-2, 1e-1, 1.0, 1e1, 1e2, 1e3][(seed % 7) as usize]
    };
    let m = 11;
    let cm: Vec<f64> = (0..m * n).map(|_| next()).collect();
    let b: Vec<f64> = (0..m).map(|_| next()).collect();
    let y: Vec<f64> = (0..n).map(|_| next()).collect();
    let mut i = 0;
    while i < m {
        let lanes = LANES.min(m - i);
        let values = scan(&cm, &b, &y, i, lanes, n).unwrap();
        for (j, v) in values.iter().take(lanes).enumerate() {
            let row = &cm[(i + j) * n..(i + j + 1) * n];
            assert_eq!(
                v.to_bits(),
                violation(row, b[i + j], &y).to_bits(),
                "row {}",
                i + j
            );
        }
        i += lanes;
    }
    // a block of four read past the table's end is the solver's fault, not a panic
    assert!(scan(&cm, &b, &y, m - 2, LANES, n).is_err());
}

/// Dense rows that count how often they are asked which of them are violated: once a round of
/// [`dual_qp`], and once more to end it.
struct AskedRows<'a> {
    dense: DenseRows<'a>,
    asked: AtomicUsize,
}

impl QpRows for AskedRows<'_> {
    fn slot_count(&self) -> usize {
        self.dense.slot_count()
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        self.dense.row(slot, scratch)
    }

    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> super::Result<Vec<(f64, usize)>> {
        self.asked.fetch_add(1, Ordering::Relaxed);
        self.dense.violated(y, tol, taken)
    }
}

/// The point that meets the KKT conditions of the programme, found by trying every set of at most
/// `n` rows as the ones that bind: `G y + g = C' u`, those rows met exactly, `u >= 0` and every row
/// held. `None` where no set gives one, which is where the rows leave no point. For the small whole
/// numbers below, a miss, a multiplier or a pivot that is not zero is above `3e-8`, so `1e-9` tells
/// them from rounding.
fn by_every_set_of_rows(gm: &[f64], g: &[f64], cm: &[f64], b: &[f64]) -> Option<Vec<f64>> {
    let n = g.len();
    let dot = |c: &[f64], y: &[f64]| -> f64 { c.iter().zip(y).map(|(c, y)| c * y).sum() };
    (0..1_usize << b.len()).find_map(|set| {
        let held: Vec<usize> = (0..b.len()).filter(|i| set >> i & 1 == 1).collect();
        if held.len() > n {
            return None;
        }
        // the rows of `[G -C'; C 0] [y; u] = [-g; b]`, the right-hand side last
        let size = n + held.len();
        let mut m = vec![vec![0.0; size + 1]; size];
        for r in 0..n {
            m[r][..n].copy_from_slice(&gm[r * n..(r + 1) * n]);
            m[r][size] = -g[r];
            for (k, &i) in held.iter().enumerate() {
                m[r][n + k] = -cm[i * n + r];
                m[n + k][r] = cm[i * n + r];
                m[n + k][size] = b[i];
            }
        }
        for c in 0..size {
            let p = (c..size).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs()))?;
            if m[p][c].abs() < 1e-9 {
                return None;
            }
            m.swap(c, p);
            let pivot = m[c].clone();
            for (r, row) in m.iter_mut().enumerate() {
                if r != c {
                    let f = row[c] / pivot[c];
                    row.iter_mut().zip(&pivot).for_each(|(x, p)| *x -= f * p);
                }
            }
        }
        let x: Vec<f64> = (0..size).map(|r| m[r][size] / m[r][r]).collect();
        let (y, u) = x.split_at(n);
        let met = (0..b.len()).all(|i| dot(&cm[i * n..(i + 1) * n], y) >= b[i] - 1e-9);
        (met && u.iter().all(|&u| u >= -1e-9)).then(|| y.to_vec())
    })
}

/// `min |y|^2 / 2` subject to `y1 >= 1` and `y0 + y1 >= 3`, the second row a tenth of its size. At
/// `y = 0` the first row is missed by more, so it is held first. With both held the first one's
/// multiplier is negative, so it has to leave again: the answer is the second row's own, `(1.5, 1.5)`.
#[test]
fn a_row_held_first_leaves_where_the_answer_does_not_rest_on_it() {
    let cm = Matrix::from_row_major(2, 2, vec![0.0, 1.0, 0.1, 0.1]).unwrap();
    let solved = |b: [f64; 2]| {
        let rows = DenseRows::new(&cm, &b).unwrap();
        let gm = square(2, &[1.0, 0.0, 0.0, 1.0]);
        dual_qp(&gm, &[0.0, 0.0], &rows, 1e-13).unwrap()
    };
    let near = |solve: Solve, want: [f64; 2]| {
        let QpOutcome::Solved(y) = solve.outcome else {
            panic!("{:?}", solve.outcome);
        };
        // both rows joined: the first scan, two steps that take a row and one that finds none
        assert_eq!(solve.work.steps, 4);
        assert!(
            y.iter().zip(want).all(|(y, w)| (y - w).abs() < 1e-14),
            "{y:?}"
        );
    };
    near(solved([1.0, 0.3]), [1.5, 1.5]);
    // with `y1 >= 2` the first row stays, and both bind
    near(solved([2.0, 0.3]), [1.0, 2.0]);
}

/// Programmes of two to four unknowns and up to seven rows, in small whole numbers so that parallel,
/// opposite and repeated rows come up: the answer is the one point that meets the KKT conditions, and
/// where no set of rows gives one the programme is proven infeasible. In many of them more rows joined
/// than bind at the answer, so rows left again.
#[test]
fn small_programmes_have_the_answer_of_trying_every_set_of_rows() {
    let mut rng = Rng::new(0x5d8f_31c6_a94e_702b);
    let mut upto = |n: u64| (rng.next_u64() >> 20) % n;
    let (mut solved, mut none, mut left) = (0, 0, 0);
    for case in 0..6000 {
        let n = 2 + case % 3;
        let rows = 2 + upto(6) as usize;
        let mut whole = |half: u64| upto(2 * half + 1) as f64 - half as f64;
        // `G = I + A' A`
        let a: Vec<f64> = (0..n * n).map(|_| whole(1)).collect();
        let gm: Vec<f64> = (0..n * n)
            .map(|k| {
                let (r, c) = (k / n, k % n);
                let one = if r == c { 1.0 } else { 0.0 };
                one + (0..n).map(|i| a[i * n + r] * a[i * n + c]).sum::<f64>()
            })
            .collect();
        let g: Vec<f64> = (0..n).map(|_| whole(4)).collect();
        let c: Vec<f64> = (0..rows * n).map(|_| whole(3)).collect();
        let b: Vec<f64> = (0..rows).map(|_| whole(5)).collect();
        let cm = Matrix::from_row_major(rows, n, c.clone()).unwrap();
        let held = AskedRows {
            dense: DenseRows::new(&cm, &b).unwrap(),
            asked: AtomicUsize::new(0),
        };
        let Solve { outcome, work } = dual_qp(&square(n, &gm), &g, &held, 1e-12).unwrap();
        let want = by_every_set_of_rows(&gm, &g, &c, &b);
        let told = format!("{case}: G {gm:?}, g {g:?}, C {c:?}, b {b:?}");
        match (outcome, want) {
            (QpOutcome::Solved(y), Some(want)) => {
                assert!(
                    y.iter().zip(&want).all(|(y, w)| (y - w).abs() < 1e-9),
                    "{told}: {y:?}, not {want:?}"
                );
                // a step for the first scan, and in each round one for each row that joins and one that
                // finds no more: the rows are asked once a round and once at the end
                let joined = work.steps - held.asked.into_inner();
                let binding = (0..rows)
                    .filter(|i| {
                        let at: f64 = (0..n).map(|k| c[i * n + k] * y[k]).sum();
                        (at - b[*i]).abs() < 1e-9
                    })
                    .count();
                solved += 1;
                left += usize::from(joined > binding);
            }
            (QpOutcome::Infeasible { proven: true }, None) => none += 1,
            (outcome, want) => panic!("{told}: {outcome:?}, not {want:?}"),
        }
    }
    assert!(
        solved > 1000 && none > 1000 && left > 100,
        "{solved} {none} {left}"
    );
}
