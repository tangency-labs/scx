// Written for solidcorex. Apache-2.0.
//! The dual method on programmes of known answer, and its working set over a source of rows
//! (the pin's `qp.rs` tests, on the one solve path).

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

use super::{
    DenseRows, LANES, Meter, QpOutcome, QpRows, Solve, dual_qp, dual_qp_until, kept, scan,
    violation,
};
use crate::budget::{Budget, Exhausted, PRODUCTS_A_UNIT, Stop};
use crate::error::ErrorKind;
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

/// Rows that set a stop while the programme runs, and count what is asked of them after it.
struct Stopping<'a> {
    dense: DenseRows<'a>,
    stop: &'a Stop,
    /// The call, a scan or a row built, that sets the stop, counted from 1.
    at: usize,
    calls: AtomicUsize,
    after: AtomicUsize,
}

impl Stopping<'_> {
    fn count(&self) {
        if self.stop.is_set() {
            self.after.fetch_add(1, Ordering::Relaxed);
        }
        if self.calls.fetch_add(1, Ordering::Relaxed) + 1 == self.at {
            self.stop.set();
        }
    }
}

impl QpRows for Stopping<'_> {
    fn slot_count(&self) -> usize {
        self.dense.slot_count()
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        self.count();
        self.dense.row(slot, scratch)
    }

    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> super::Result<Vec<(f64, usize)>> {
        self.count();
        self.dense.violated(y, tol, taken)
    }
}

/// `y_k >= 1` for 40 unknowns, each row joining at a step of its own: a scan, the 40 rows built,
/// the steps, and the scan that finds all met. A stop set before the solve ends it before the first
/// scan, and one set by the last row built ends it in the steps, before the last scan. Neither is
/// an answer about the programme, and a clear one changes nothing.
#[test]
fn a_stop_set_while_the_programme_runs_ends_it() {
    let n = 40;
    let unit: Vec<f64> = (0..n * n).map(|i| f64::from(i % (n + 1) == 0)).collect();
    let gm = square(n, &unit);
    let (b, g) = (vec![1.0; n], vec![0.0; n]);
    let dense = DenseRows::new(&gm, &b).unwrap();
    let run = |stop: &Stop, at| {
        let rows = Stopping {
            dense,
            stop,
            at,
            calls: AtomicUsize::new(0),
            after: AtomicUsize::new(0),
        };
        let free = &mut Budget::unlimited();
        let out = dual_qp_until(&gm, &g, &rows, 1.0e-13, free, stop);
        (out, rows.calls.into_inner(), rows.after.into_inner())
    };
    let (clear, calls, _) = run(&Stop::new(), 0);
    assert_eq!(clear, dual_qp(&gm, &g, &dense, 1.0e-13));
    let Solve { outcome, work } = clear.unwrap();
    assert_eq!(outcome, QpOutcome::Solved(vec![1.0; n]));
    assert_eq!((work.steps, calls), (n + 2, n + 2));
    let stopped = Err(super::QpError::Stopped);
    let set = Stop::new();
    set.set();
    assert_eq!(run(&set, 0), (stopped.clone(), 0, 0));
    assert_eq!(run(&Stop::new(), n + 1), (stopped, n + 1, 0));
    assert_eq!(super::QpError::Stopped.kind(), ErrorKind::Cancelled);
}

/// A source that sets a stop in its call `at`, counted from 1 (0: never).
struct SetsAt<'a, R> {
    rows: &'a R,
    stop: &'a Stop,
    at: usize,
    calls: AtomicUsize,
}

impl<R> SetsAt<'_, R> {
    fn count(&self) {
        if self.calls.fetch_add(1, Ordering::Relaxed) + 1 == self.at {
            self.stop.set();
        }
    }
}

impl<R: QpRows> QpRows for SetsAt<'_, R> {
    fn slot_count(&self) -> usize {
        self.count();
        self.rows.slot_count()
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        self.count();
        self.rows.row(slot, scratch)
    }

    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> super::Result<Vec<(f64, usize)>> {
        self.count();
        self.rows.violated(y, tol, taken)
    }
}

/// The outcome of `min 1/2 a y^2 + g y` over `rows`, a stop set by their call `at`, and the calls.
fn set_at(a: f64, g: f64, rows: &impl QpRows, at: usize) -> (super::Result<QpOutcome>, usize) {
    let stop = Stop::new();
    let rows = SetsAt {
        rows,
        stop: &stop,
        at,
        calls: AtomicUsize::new(0),
    };
    let free = &mut Budget::unlimited();
    let out = dual_qp_until(&square(1, &[a]), &[g], &rows, 1e-13, free, &stop);
    (out.map(|s| s.outcome), rows.calls.into_inner())
}

/// Rows that are all met, of which each scan names one more: the rounds end before the rows do.
struct OneMore;

impl QpRows for OneMore {
    fn slot_count(&self) -> usize {
        300
    }

    fn row(&self, _: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        scratch.clear();
        scratch.push(1.0);
        Some(-1.0)
    }

    fn violated(&self, _: &[f64], _: f64, taken: &[bool]) -> super::Result<Vec<(f64, usize)>> {
        let next = taken.iter().position(|t| !t);
        Ok(next.map(|i| (-1.0, i)).into_iter().collect())
    }
}

/// A stop set by any call of the source is a stop, or comes after the solution was there: never one
/// of the outcomes of a programme without a solution.
#[test]
fn a_stop_is_never_a_programme_without_a_solution() {
    fn each_call(a: f64, g: f64, rows: &impl QpRows, want: &QpOutcome) {
        let (clear, calls) = set_at(a, g, rows, 0);
        assert_eq!(clear.as_ref(), Ok(want));
        for at in 1..=calls {
            let (out, _) = set_at(a, g, rows, at);
            let solved = matches!(want, QpOutcome::Solved(_)) && out == clear;
            assert!(
                solved || out == Err(super::QpError::Stopped),
                "{want:?}, call {at} of {calls}: {out:?}"
            );
        }
    }
    let rows = |rows: &[(f64, f64)]| SparseRows {
        dense: rows.iter().map(|&(c, b)| (vec![c], b)).collect(),
    };
    let none = |proven| QpOutcome::Infeasible { proven };
    each_call(
        1.0,
        0.0,
        &rows(&[(1.0, 1.0)]),
        &QpOutcome::Solved(vec![1.0]),
    );
    each_call(
        1.0,
        -1e12,
        &rows(&[(1.0, -1.0); 5]),
        &QpOutcome::Solved(vec![1e12]),
    );
    each_call(1.0, 0.0, &rows(&[(1.0, 1.0), (-1.0, 1.0)]), &none(true));
    // a slack that is not finite
    each_call(1.0, 2.0, &rows(&[(f64::MAX, 0.0)]), &none(false));
    // a miss that the last look at a far `y` finds
    let far = Counted {
        rows: rows(&[(1.0, 1.1e12)]),
        skips: true,
        built: AtomicUsize::new(0),
    };
    each_call(1.0, -1e12, &far, &none(false));
    each_call(1.0, 0.0, &OneMore, &none(false));
    each_call(0.0, 0.0, &rows(&[(0.0, 1.0)]), &QpOutcome::NotDefinite);
}

/// A stop set before the call ends it before the setup, which would refuse `G = [0]`.
#[test]
fn a_stop_set_before_the_call_reads_no_row() {
    let stop = Stop::new();
    stop.set();
    let dense = square(1, &[0.0]);
    let rows = SetsAt {
        rows: &DenseRows::new(&dense, &[1.0]).unwrap(),
        stop: &stop,
        at: 0,
        calls: AtomicUsize::new(0),
    };
    let free = &mut Budget::unlimited();
    let out = dual_qp_until(&dense, &[0.0], &rows, 1e-13, free, &stop);
    assert_eq!(out, Err(super::QpError::Stopped));
    assert_eq!(rows.calls.into_inner(), 0);
}

/// The last look at a far `y` builds each row, and asks the stop before each.
#[test]
fn a_stop_ends_the_last_look_at_a_far_y() {
    let c = Matrix::from_row_major(5, 1, vec![1.0; 5]).unwrap();
    let rows = DenseRows::new(&c, &[-1.0; 5]).unwrap();
    let run = |at| set_at(1.0, -1e12, &rows, at);
    // the count of the slots, the same for the scan's price, the scan, the count again, and the five rows
    assert_eq!(run(0), (Ok(QpOutcome::Solved(vec![1e12])), 9));
    for at in 1..=8 {
        assert_eq!(run(at), (Err(super::QpError::Stopped), at), "{at}");
    }
}

/// What a solve of `G` the identity and `g = 0` came to within `limit`, and what it charged.
fn limited(n: usize, rows: &impl QpRows, limit: u64) -> (super::Result<Solve>, u64) {
    let unit: Vec<f64> = (0..n * n).map(|i| f64::from(i % (n + 1) == 0)).collect();
    let (gm, g) = (square(n, &unit), vec![0.0; n]);
    let mut budget = Budget::new(limit);
    let out = dual_qp_until(&gm, &g, rows, 1.0e-13, &mut budget, &Stop::new());
    (out, budget.charged())
}

/// One unknown and a budget of 0, a stop that is set while the one row is read and met, and a row of
/// a million numbers: out of budget, stopped, and refused before the row is paid for or copied.
#[test]
fn the_smallest_programme_pays_and_hears_the_stop_and_a_wide_row_is_not_read() {
    let (zero, one) = (square(1, &[0.0]), square(1, &[1.0]));
    let (cm, b) = (square(1, &[1.0]), [-3.0]);
    let dense = DenseRows::new(&cm, &b).unwrap();
    let run = |gm: &Matrix, rows: &DenseRows<'_>, limit| {
        let mut budget = Budget::new(limit);
        let out = dual_qp_until(gm, &[1.0], rows, 0.0, &mut budget, &Stop::new());
        (out, budget.charged())
    };
    let spent = Err(super::QpError::Exhausted(Exhausted { limit: 0 }));
    assert_eq!(run(&zero, &dense, 0), (spent, 1));
    let solved = run(&one, &dense, u64::MAX).0.unwrap();
    assert_eq!(solved.outcome, QpOutcome::Solved(vec![-1.0]));

    let stop = Stop::new();
    let rows = Stopping {
        dense,
        stop: &stop,
        at: 1,
        calls: AtomicUsize::new(0),
        after: AtomicUsize::new(0),
    };
    let out = dual_qp_until(&one, &[1.0], &rows, 0.0, &mut Budget::unlimited(), &stop);
    assert_eq!(out, Err(super::QpError::Stopped));

    let wide = Matrix::from_row_major(1, 1_000_000, vec![0.0; 1_000_000]).unwrap();
    let wide = DenseRows::new(&wide, &b).unwrap();
    // the start and the scan, a unit each
    let refused = Err(super::QpError::Dimensions);
    assert_eq!(run(&one, &wide, u64::MAX), (refused, 2));
    let mut asked = 0;
    let mut pay = |_| {
        asked += 1;
        Ok(())
    };
    let out = wide.violated_paid(&[0.0], 0.0, &[false], &mut pay);
    assert_eq!((out, asked), (Err(super::QpError::Dimensions), 0));
}

/// `y_k >= 1` for 40 unknowns, one row joining a step: the units are the steps, the two scans and
/// the products by 2^14, counted here from the sizes. A budget that pays the start alone reads no
/// row, one that pays the first scan too builds none, and one more unit pays for the 40 rows.
#[test]
fn a_programme_pays_for_its_work_by_its_size() {
    let n = 40;
    let unit: Vec<f64> = (0..n * n).map(|i| f64::from(i % (n + 1) == 0)).collect();
    let (cm, b) = (square(n, &unit), vec![1.0; n]);
    let dense = DenseRows::new(&cm, &b).unwrap();
    // the slots' marks with the start; the 40 rows found sorted, each looked at six times
    let start = n * n * n / 3 * 2 + 2 * n * n + n;
    let sorted = 6 * n;
    // two scans, the rows that join, and the held ones read at each step
    let read = (2 + 1 + n + 1) * n * n;
    let steps: usize = (0..n)
        .map(|q| n * (2 * n - q + 3) + q * q / 2 + 4 * n * (n - 1 - q))
        .sum();
    let filled = (start + sorted + read + steps) as u64 / PRODUCTS_A_UNIT;
    assert!(filled > 10, "{filled}");
    let (out, used) = limited(n, &dense, u64::MAX);
    assert_eq!(out.unwrap().work.steps, n + 2);
    assert_eq!(used, (n + 2 + 2) as u64 + filled);
    let paid = 1 + start as u64 / PRODUCTS_A_UNIT;
    for (limit, calls) in [
        (0, 0),
        (paid - 1, 0),
        (paid, 0),
        (paid + 1, 1),
        (paid + 2, 1 + n),
    ] {
        let stop = Stop::new();
        let rows = Stopping {
            dense,
            stop: &stop,
            at: 0,
            calls: AtomicUsize::new(0),
            after: AtomicUsize::new(0),
        };
        let out = limited(n, &rows, limit).0;
        assert_eq!(out, Err(super::QpError::Exhausted(Exhausted { limit })));
        assert_eq!(rows.calls.into_inner(), calls, "{limit}");
    }
}

/// 60 rows `c . y >= b` in 12 unknowns, the point `(3, ...)` well inside of them, and the same with
/// a row against the first. Within each limit short of its cost a programme is `Exhausted`, whether
/// it has a solution or none; at its cost it comes to the bits it has without a limit.
#[test]
fn a_programme_short_of_its_cost_is_exhausted() {
    let (n, m) = (12, 60);
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    };
    let mut c: Vec<f64> = (0..m * n).map(|_| next()).collect();
    let mut b: Vec<f64> = c
        .chunks(n)
        .map(|row| 3.0 * row.iter().sum::<f64>() - 0.1)
        .collect();
    for feasible in [true, false] {
        if !feasible {
            let against: Vec<f64> = c[..n].iter().map(|x| -x).collect();
            c.extend(against);
            b.push(1.0 - b[0]);
        }
        let cm = Matrix::from_row_major(b.len(), n, c.clone()).unwrap();
        let rows = DenseRows::new(&cm, &b).unwrap();
        let (free, cost) = limited(n, &rows, u64::MAX);
        let solve = free.clone().unwrap();
        assert_eq!(matches!(solve.outcome, QpOutcome::Solved(_)), feasible);
        // more rows joined than can be held at once: some left again
        assert!(!feasible || solve.work.steps > n + 4, "{:?}", solve.work);
        for limit in 0..cost {
            let (out, used) = limited(n, &rows, limit);
            assert_eq!(out, Err(super::QpError::Exhausted(Exhausted { limit })));
            assert!(used > limit && used <= cost, "{used} of {limit}");
        }
        assert_eq!(limited(n, &rows, cost), (free, cost));
    }
    let out = super::QpError::Exhausted(Exhausted { limit: 7 });
    assert_eq!(out.kind(), ErrorKind::Exhausted);
}

/// Slots that no scan names, whose solution is far out: one in two has a row, and each is met.
struct Far(usize);

impl QpRows for Far {
    fn slot_count(&self) -> usize {
        self.0
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        scratch.clear();
        scratch.resize(12, 1.0);
        slot.is_multiple_of(2).then_some(-1.0)
    }

    fn violated(&self, _: &[f64], _: f64, _: &[bool]) -> super::Result<Vec<(f64, usize)>> {
        Ok(Vec::new())
    }
}

/// The last look at a far `y` pays for each slot before it is read, a slot without a row too: near by,
/// the same programme costs only its scan. Short of its cost it is `Exhausted`, not solved.
#[test]
fn the_last_look_at_a_far_y_is_paid_by_the_slot() {
    let unit: Vec<f64> = (0..144).map(|i| f64::from(i % 13 == 0)).collect();
    let gm = square(12, &unit);
    let run = |slots: usize, g: f64, limit: u64| {
        let mut budget = Budget::new(limit);
        let out = dual_qp_until(&gm, &[g; 12], &Far(slots), 1e-13, &mut budget, &Stop::new());
        (out.map(|s| s.outcome), budget.charged())
    };
    let look = |slots: usize| {
        let ((near, scan), (far, all)) = (run(slots, 0.0, u64::MAX), run(slots, -1e12, u64::MAX));
        assert!(matches!(near, Ok(QpOutcome::Solved(_))));
        assert_eq!(far, Ok(QpOutcome::Solved(vec![1e12; 12])));
        all - scan
    };
    let n = 1 << 14;
    assert_eq!(look(n), (super::SHOWN * 12) as u64);
    assert_eq!(look(4 * n), 4 * look(n));
    let (out, cost) = run(n, -1e12, u64::MAX);
    for limit in 0..cost {
        let short = Err(super::QpError::Exhausted(Exhausted { limit }));
        assert_eq!(run(n, -1e12, limit).0, short);
    }
    assert_eq!(run(n, -1e12, cost), (out, cost));
}

/// A count of products at its end is charged as one, and wraps to nothing smaller.
#[test]
fn a_count_of_products_ends_at_its_end() {
    assert_eq!(super::products(usize::MAX, 0), 0);
    // past the count where a usize has 64 bits, inside it where it has 32
    let square = u64::try_from((usize::MAX as u128).pow(2)).unwrap_or(u64::MAX);
    assert_eq!(super::products(usize::MAX, usize::MAX), square);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let mut meter = Meter {
        budget: &mut budget,
        stop: &stop,
        rest: 1,
    };
    meter.part(u64::MAX).unwrap();
    assert_eq!(budget.charged(), u64::MAX / PRODUCTS_A_UNIT);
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

/// The outcome over dense rows, each as `(C_i, b_i)`.
fn outcome(gm: &[f64], g: &[f64], rows: &[(&[f64], f64)]) -> QpOutcome {
    let dense = rows.iter().map(|(c, b)| (c.to_vec(), *b)).collect();
    compare(gm, g, &SparseRows { dense })
}

/// No point meets the rows, and the second has no part across the first but rounding. Where a step
/// is taken along it, the last `y` is near 5e15 and misses the first row by more than 1: that is no
/// solution, whatever the size of `G`.
#[test]
fn rows_that_contradict_have_no_solution_at_a_far_y() {
    let rows: [(&[f64], f64); 2] = [(&[0.6, 0.7], 1.0), (&[-0.6, -0.7], 0.0)];
    for exponent in [-60, -20, 0, 20, 60] {
        let scale = crate::fmath::powi(2.0, exponent);
        let gm = [3e-6, 1e-6, 1e-6, 2e-6].map(|x| x * scale);
        let got = outcome(&gm, &[0.0, 0.0], &rows);
        assert!(
            matches!(got, QpOutcome::Infeasible { .. }),
            "2^{exponent}: {got:?}"
        );
    }
}

/// Near `(1e12, 1e12)` the rounding of each row is about 1e-3, more than the 2e-5 by which the two
/// contradict: each slack counts as rounding, but the limit for a solution does not grow with `y`.
#[test]
fn a_far_y_does_not_hide_a_contradiction() {
    let rows: [(&[f64], f64); 2] = [(&[1.0, -1.0], 1e-5), (&[-1.0, 1.0], 1e-5)];
    assert_eq!(
        outcome(&[1.0, 0.0, 0.0, 1.0], &[-1e12, -1e12], &rows),
        QpOutcome::Infeasible { proven: false }
    );
    // a far `y` that meets its row is a solution
    assert_eq!(
        outcome(&[1.0], &[-1e12], &[(&[1.0], 0.0)]),
        QpOutcome::Solved(vec![1e12])
    );
}

/// The third row is the first but for its sign, and the second binds without a part in the
/// contradiction.
#[test]
fn a_row_that_binds_apart_does_not_hide_a_contradiction() {
    let rows: [(&[f64], f64); 3] = [
        (&[5.0, 4.0, 0.0], 4.0),
        (&[-3.0, 1.0, 1.0], 3.0),
        (&[-5.0, -4.0, 0.0], -3.0),
    ];
    assert_eq!(
        outcome(
            &[6401.0, 5600.0, 0.0, 5600.0, 4901.0, 2.0, 0.0, 2.0, 5.0],
            &[0.0, -2.0, -5.0],
            &rows
        ),
        QpOutcome::Infeasible { proven: true }
    );
}

/// The check of the rows refuses a `y` or passes it: it never changes one. The minima are
/// `(2, -5, -5)` and `(2, -2)`, and the method reaches them only as near as this.
#[test]
fn a_solution_is_the_steps_own_to_the_bit() {
    let d = 1.0 / 1_048_576.0;
    let rows: [(&[f64], f64); 4] = [
        (&[-3.0, -4.0, 1.0], 9.0),
        (&[3.0, -2.0, 5.0], -11.0),
        (&[-2.0, 2.0, 3.0], -29.0),
        (&[-2.0, -2.0, 5.0], -22.0),
    ];
    let solved = outcome(
        &[4.0 + d, 6.0, 4.0, 6.0, 9.0 + d, 6.0, 4.0, 6.0, 4.0 + d],
        &[15.0 - 2.0 * d, 27.0 + 5.0 * d, 51.0 + 5.0 * d],
        &rows,
    );
    assert_eq!(
        solved,
        QpOutcome::Solved(vec![
            1.999_999_996_194_668_8,
            -4.999_999_997_896_825_5,
            -5.000_000_003_003_294_5
        ])
    );

    let (a, d) = (262_144.0, 1.0 / 1_073_741_824.0);
    let rows: [(&[f64], f64); 2] = [(&[a, a], 0.0), (&[-a + d, -a], 2.0 * d)];
    let solved = outcome(&[1.0, 0.0, 0.0, 1.0], &[0.0, 0.0], &rows);
    assert_eq!(
        solved,
        QpOutcome::Solved(vec![2.074_179_891_480_543_6, -2.074_179_891_480_543_6])
    );
}

/// The sizes of the terms grow with the unknowns, but the terms cancel without rounding: the row is
/// met exactly, and no number of unknowns makes that a miss.
#[test]
fn many_far_terms_that_cancel_are_not_a_miss() {
    for n in [40, 300] {
        let mut gm = vec![0.0; n * n];
        for i in 0..n {
            gm[i * n + i] = 1.0;
        }
        let row: Vec<f64> = (0..n)
            .map(|k| if k % 2 == 0 { 1.0 } else { -1.0 })
            .collect();
        assert_eq!(
            outcome(&gm, &vec![-1e6; n], &[(&row, 0.0)]),
            QpOutcome::Solved(vec![1e6; n]),
            "{n}"
        );
    }
}

/// A source that counts the rows built outside of its scan; `skips`: its scan names no row.
struct Counted {
    rows: SparseRows,
    skips: bool,
    built: AtomicUsize,
}

impl QpRows for Counted {
    fn slot_count(&self) -> usize {
        self.rows.slot_count()
    }

    fn row(&self, slot: usize, scratch: &mut Vec<f64>) -> Option<f64> {
        self.built.fetch_add(1, Ordering::Relaxed);
        self.rows.row(slot, scratch)
    }

    fn violated(&self, y: &[f64], tol: f64, taken: &[bool]) -> super::Result<Vec<(f64, usize)>> {
        if self.skips {
            return Ok(Vec::new());
        }
        self.rows.violated(y, tol, taken)
    }
}

/// `y >= b` three times from the minimum `at`, and the rows built outside of the scan.
fn counted(at: f64, b: f64, skips: bool) -> (QpOutcome, usize) {
    let rows = Counted {
        rows: SparseRows {
            dense: vec![(vec![1.0], b); 3],
        },
        skips,
        built: AtomicUsize::new(0),
    };
    let solve = dual_qp(&square(1, &[1.0]), &[-at], &rows, 1e-13).unwrap();
    (solve.outcome, rows.built.load(Ordering::Relaxed))
}

/// The last look at the rows costs a build of each, so only a far `y` pays for it.
#[test]
fn a_solution_builds_the_rows_again_only_where_it_is_far() {
    assert_eq!(counted(1e6, -1.0, false), (QpOutcome::Solved(vec![1e6]), 0));
    // half of the slots have no row
    assert_eq!(
        counted(1e12, -1.0, false),
        (QpOutcome::Solved(vec![1e12]), 6)
    );
}

/// At a far `y` the bound by which a source skips a row can be of any size, so the last look does
/// not take the source's word.
#[test]
fn a_row_that_its_source_skips_is_looked_at_where_y_is_far() {
    assert_eq!(counted(1e12, 1.0, true).0, QpOutcome::Solved(vec![1e12]));
    assert_eq!(
        counted(1e12, 1.1e12, true).0,
        QpOutcome::Infeasible { proven: false }
    );
}

/// A row's own miss counts, at the limit of a part 1e-6 of its largest numbers, and not the size of
/// its terms; a number that is not finite is never met.
#[test]
fn a_row_is_kept_by_its_exact_miss() {
    let far = 1_152_921_504_606_846_976.0; // 2^60
    assert!(kept(&[1.0, -1.0], 0.0, &[far, far], 0.0));
    assert!(!kept(&[1.0, -1.0], 0.0, &[far, far + 256.0], 0.0));
    assert!(kept(&[1.0, -1.0], 0.0, &[far, far + 256.0], 256.0));
    // the products are not exact: (2^30 + 1)^2 - 2^60 - 2^31 = 1
    let side = 1_073_741_825.0;
    let y = [side, far, 2_147_483_648.0];
    assert!(kept(&[side, -1.0, -1.0], 1.0, &y, 0.0));
    assert!(!kept(&[-side, 1.0, 1.0], 1e4, &y, 0.0));
    // the limit: 1e-6 of 1 + 1
    assert!(kept(&[1.0], 1.0, &[1.0 - 1.99e-6], 0.0));
    assert!(!kept(&[1.0], 1.0, &[1.0 - 2.01e-6], 0.0));

    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(!kept(&[bad, 1.0], 0.0, &[1.0, 1.0], 1e-13), "{bad}");
        assert!(!kept(&[1.0, 1.0], bad, &[1.0, 1.0], 1e-13), "{bad}");
        assert!(!kept(&[1.0, 1.0], 0.0, &[1.0, bad], 1e-13), "{bad}");
    }
    assert!(!kept(&[1.0], 0.0, &[1.0], f64::NAN));
    // terms that overflow
    assert!(!kept(&[1e300, -1e300], 0.0, &[1e10, 1e10], 1e-13));
}

/// A `y` whose sizes add up to 1000 or less meets these rows, so they are never `proven`
/// infeasible, though the large `G` leaves no step to it: `y = at` for one row of a very small
/// coefficient, and `(t, -t)` for two rows at a very small angle.
#[test]
fn rows_that_a_usual_y_meets_are_not_proven_infeasible() {
    let one = |at: f64| outcome(&[1e6], &[0.0], &[(&[1e-9], 1e-9 * at)]);
    for at in [2.0, 10.0, 500.0, 999.0, 1000.0] {
        assert_eq!(one(at), QpOutcome::Infeasible { proven: false }, "{at}");
    }
    assert_eq!(one(1100.0), QpOutcome::Infeasible { proven: true });

    let d = 1.0 / 1_073_741_824.0;
    for t in [16.0, 128.0, 499.0] {
        let rows: [(&[f64], f64); 2] = [(&[1.0, 1.0], 0.0), (&[-1.0 + d, -1.0], d * t)];
        assert_eq!(
            outcome(&[1e6, 0.0, 0.0, 1e6], &[0.0, 0.0], &rows),
            QpOutcome::Infeasible { proven: false },
            "{t}"
        );
    }
}
