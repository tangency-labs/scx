// Written for solidcorex. Apache-2.0.
//! The face's boundary boxes a tube piece's claims are checked against, binned in a grid so
//! a piece reads only the boxes near its hull `H` and near `H`'s moves by whole periods
//! (row `PF2579`, `SD295`). The `tube` module's claims and their verdicts are unchanged: a box
//! left out is one the full scan ([`Near::scan`]) would pass without reading it.
//!
//! - **Unmoved.** A box disjoint from `H` is clear (the claim's first test), so only the
//!   boxes whose grid cells meet `H` are read. A box meeting `H` shares a cell with it: the
//!   cell of a coordinate is monotone in it, so the two cell ranges overlap.
//! - **Moved by whole periods** (the `tube` module doc, "Closed surfaces"). A box `x` is
//!   moved by the periods `k` of its own range (`each_lift`), each within one more than the
//!   moves that bring it to `H`; that range lies inside the one from the hull of all the
//!   boxes, so the moves read here are a superset of every box's. Moved by `s`, `x` meets
//!   `H` only if `x` meets `H` moved by `-s` and widened by the rounding of the move (below),
//!   so only the boxes in the grid cells of those moved hulls are lifted and read; every
//!   other box has no lift meeting `H`, and so none to fail.
//! - **The same refusals.** Where `H` spans a period, or a box's moves would not fit in
//!   whole numbers, `each_lift` refuses at the first box and the piece is not banded: both are
//!   decided here from `H` and the hull before any box is read (monotone in the box's
//!   ends, so the hull's extremes bound every box). Where the moves to read outnumber the
//!   boxes, every box is lifted as the scan does.
//! - **Paid.** The caller's `go` is asked before each box is read, and again before each of its
//!   moves past the first [`NEAR_MOVES`]: a box may span any number of periods. The moved
//!   hulls past that many are asked for one by one too, and so is every box a moved hull's
//!   query hands over, also one that an earlier move handed over: that one is passed by, so
//!   each box is lifted once and no more ids are kept than there are boxes. What one query of
//!   the grid does before it hands over its boxes is neither divided nor paid here.

use std::collections::BTreeSet;

use scx_num::extent2d::Extent2d;

use super::{Lifts, NEAR_MOVES, each_lift, span};

/// The rounding a box's move by `s` may carry, as a multiple of `ε (|x| + |H| + |s|)` with
/// `|x|` and `|H|` the largest magnitudes of the boxes and of `H` on that axis. The move
/// (`each_lift`) rounds the sum, its widening `2 ε (|s| + |x|)` and the difference, and the
/// moved hull rounds its own two sums: under `4 ε (|x| + |H| + |s|)` together, so twice that
/// holds it. A rounding bound, not a tolerance: it only adds boxes to read.
const ROUNDING: f64 = 8.0;

/// The cells of the grid written for one read: a cell takes a number, a read compares two boxes.
const CELLS: usize = 16;

/// The boxes, a tube's own pieces first, and their grid.
pub(super) struct Near {
    boxes: Vec<Extent2d>,
    /// How many of `boxes` are the edge's own pieces.
    own: usize,
    periods: [Option<f64>; 2],
    /// Per axis: the least and most low end, and the least and most high end, of the boxes.
    ends: [[f64; 4]; 2],
    /// Per axis, the largest magnitude of a box's ends.
    most: [f64; 2],
    grid: scx_algo::box_grid2d::BoxGrid2d,
}

impl Near {
    /// The boxes of the edge's own pieces `own` and the rest of the boundary `others`, on a
    /// surface with `periods` (`u` then `v`). `go` is asked with the reads about to be made, one a
    /// box and one for every [`CELLS`] cells it is laid in; `None` once it says no.
    pub(super) fn new(
        own: &[Extent2d],
        others: &[Extent2d],
        periods: [Option<f64>; 2],
        mut go: impl FnMut(usize) -> bool,
    ) -> Option<Self> {
        let mut boxes = Vec::with_capacity(own.len() + others.len());
        let mut ends = [[
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ]; 2];
        let mut most = [0.0_f64; 2];
        for b in own.iter().chain(others) {
            if !go(1) {
                return None;
            }
            boxes.push(*b);
            for (axis, (e, m)) in ends.iter_mut().zip(most.iter_mut()).enumerate() {
                let (lo, hi) = span(*b, axis);
                *e = [e[0].min(lo), e[1].max(lo), e[2].min(hi), e[3].max(hi)];
                *m = m.max(lo.abs()).max(hi.abs());
            }
        }
        let mut cells = 0;
        let grid = scx_algo::box_grid2d::BoxGrid2d::with_bounds_while(
            &boxes,
            [ends[0][0], ends[1][0]],
            [ends[0][3], ends[1][3]],
            f64::MIN_POSITIVE,
            |row| {
                cells += row;
                let reads = cells / CELLS;
                cells %= CELLS;
                go(reads)
            },
        )?;
        Some(Self {
            boxes,
            own: own.len(),
            periods,
            ends,
            most,
            grid,
        })
    }

    /// Whether every box, and on a closed surface every lift of every box that meets `h`, is
    /// clear, the own pieces' copies that `skip` names left out: the verdict of
    /// [`Near::scan`], reading only the boxes near `h` and its moves. `skip(i, [k_u, k_v])`
    /// names own piece `i` moved by `k_u` and `k_v` whole periods (`[0, 0]` unmoved). `clear`
    /// must hold for every box disjoint from `h` (the module doc). `go` is asked before each read
    /// (the module doc, "Paid"), and its `false` ends the reading, not clear.
    pub(super) fn all_clear(
        &self,
        h: Extent2d,
        mut go: impl FnMut() -> bool,
        skip: impl Fn(usize, [i64; 2]) -> bool,
        clear: impl Fn(&Extent2d) -> bool,
    ) -> bool {
        let mut read = Vec::new();
        self.grid.near_extent(h, &mut read);
        if !self.read_clear(&read, &mut go, &skip, &clear) {
            return false;
        }
        if self.periods.iter().all(Option::is_none) {
            return true;
        }
        let every = 0..self.boxes.len();
        let [ku, kv] = match self.moves(h) {
            Moves::Refused => return false,
            Moves::Every => return self.lifts_clear(h, every, &mut go, &skip, &clear),
            Moves::Back(ranges) => ranges,
        };
        // The boxes lifted so far: a wide one is near many of the moves.
        let (mut lifted, mut tried) = (BTreeSet::new(), 0);
        for i in ku {
            for j in kv.clone() {
                if i == 0 && j == 0 {
                    continue;
                }
                tried += 1;
                if tried > NEAR_MOVES && !go() {
                    return false;
                }
                // Not formed only where a bound is not finite: every box is lifted then.
                let Some(q) = self.back(h, [i, j]) else {
                    return self.lifts_clear(h, every, &mut go, &skip, &clear);
                };
                read.clear();
                self.grid.near_extent(q, &mut read);
                for &x in &read {
                    if !go() || (lifted.insert(x) && !self.lift_clear(h, x, &mut go, &skip, &clear))
                    {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// The full scan: every box but the own pieces in `skip` clear, and on a closed surface
    /// every lift of every box meeting `h` clear (the `tube` module's claims as stated).
    #[cfg(test)]
    pub(super) fn scan(
        &self,
        h: Extent2d,
        skip: impl Fn(usize, [i64; 2]) -> bool,
        clear: impl Fn(&Extent2d) -> bool,
    ) -> bool {
        let all: Vec<usize> = (0..self.boxes.len()).collect();
        self.read_clear(&all, &mut || true, &skip, &clear)
            && (self.periods.iter().all(Option::is_none)
                || self.lifts_clear(h, 0..self.boxes.len(), &mut || true, &skip, &clear))
    }

    fn read_clear(
        &self,
        read: &[usize],
        go: &mut impl FnMut() -> bool,
        skip: &impl Fn(usize, [i64; 2]) -> bool,
        clear: &impl Fn(&Extent2d) -> bool,
    ) -> bool {
        read.iter().all(|&i| {
            go() && ((i < self.own && skip(i, [0, 0])) || self.boxes.get(i).is_none_or(clear))
        })
    }

    fn lifts_clear(
        &self,
        h: Extent2d,
        read: impl IntoIterator<Item = usize>,
        go: &mut impl FnMut() -> bool,
        skip: &impl Fn(usize, [i64; 2]) -> bool,
        clear: &impl Fn(&Extent2d) -> bool,
    ) -> bool {
        read.into_iter()
            .all(|i| go() && self.lift_clear(h, i, go, skip, clear))
    }

    /// Whether every lift of box `i` that meets `h` is clear; its own read is the caller's to ask for.
    fn lift_clear(
        &self,
        h: Extent2d,
        i: usize,
        go: &mut impl FnMut() -> bool,
        skip: &impl Fn(usize, [i64; 2]) -> bool,
        clear: &impl Fn(&Extent2d) -> bool,
    ) -> bool {
        self.boxes.get(i).is_none_or(|x| {
            let each = |y: &Extent2d, k| (i < self.own && skip(i, k)) || clear(y);
            each_lift(*x, h, self.periods, go, each) == Lifts::All
        })
    }

    /// The whole-period moves a box may be lifted by to meet `h` (the module doc).
    fn moves(&self, h: Extent2d) -> Moves {
        let ok = |k: f64| k.is_finite() && k.abs() < f64::from(i32::MAX);
        let mut ranges = [0..=0_i64, 0..=0_i64];
        for (axis, r) in ranges.iter_mut().enumerate() {
            let Some(&Some(p)) = self.periods.get(axis) else {
                continue;
            };
            let (h0, h1) = span(h, axis);
            if !(p > 0.0 && h1 - h0 < p) {
                return Moves::Refused;
            }
            // As `each_lift` counts them: low from the box's high end, high from its low end,
            // each monotone, so the boxes' extremes bound every box's.
            let Some(&[lo_min, lo_max, hi_min, hi_max]) = self.ends.get(axis) else {
                return Moves::Every;
            };
            let low = |a1: f64| ((h0 - a1) / p).ceil() - 1.0;
            let high = |a0: f64| ((h1 - a0) / p).floor() + 1.0;
            let (k0, k1) = (low(hi_max), high(lo_min));
            if !(ok(k0) && ok(low(hi_min)) && ok(high(lo_max)) && ok(k1)) {
                return Moves::Refused;
            }
            #[expect(
                clippy::cast_possible_truncation,
                reason = "whole and in range, checked"
            )]
            {
                *r = (k0 as i64)..=(k1 as i64);
            }
        }
        let count = |r: &core::ops::RangeInclusive<i64>| {
            usize::try_from(r.end().saturating_sub(*r.start()).saturating_add(1)).unwrap_or(0)
        };
        if count(&ranges[0]).saturating_mul(count(&ranges[1])) > self.boxes.len() {
            return Moves::Every;
        }
        Moves::Back(ranges)
    }

    /// `h` moved back by `by` whole periods, widened by the move's rounding (the module doc);
    /// `None` where a bound is not finite.
    fn back(&self, h: Extent2d, by: [i64; 2]) -> Option<Extent2d> {
        let hm = [span(h, 0), span(h, 1)].map(|(a, b)| a.abs().max(b.abs()));
        let back = |axis: usize, k: i64| {
            let s = self
                .periods
                .get(axis)
                .copied()
                .flatten()
                .map_or(0.0, |p| k as f64 * p);
            let (h0, h1) = span(h, axis);
            let m = self.most.get(axis).copied().unwrap_or(f64::INFINITY);
            let hm = hm.get(axis).copied().unwrap_or(f64::INFINITY);
            let w = ROUNDING * f64::EPSILON * (m + hm + s.abs());
            (h0 - s - w, h1 - s + w)
        };
        let ((u0, u1), (v0, v1)) = (back(0, by[0]), back(1, by[1]));
        Extent2d::from_bounds(u0, v0, u1, v1)
    }
}

/// The whole-period moves of the boxes a hull `H` reads ([`Near::moves`]).
enum Moves {
    /// `each_lift` refuses some box: `H` spans a period, or a move is not a whole number in range.
    Refused,
    /// The moves outnumber the boxes: every box is lifted, as the scan does.
    Every,
    /// Per axis, the periods `H` is moved back by ([`Near::back`]).
    Back([core::ops::RangeInclusive<i64>; 2]),
}

#[cfg(test)]
mod tests {
    use core::sync::atomic::{AtomicU64, Ordering};

    use scx_num::budget::{Budget, Stop};

    use super::super::{Walk, lifts, narrowed};
    use super::*;
    use crate::cross::band::walk::BLOCK;

    /// The grid of boxes that need no paying for.
    fn laid(own: &[Extent2d], others: &[Extent2d], periods: [Option<f64>; 2]) -> Near {
        Near::new(own, others, periods, |_| true).unwrap()
    }

    fn b(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
    }

    /// The grid's reads and the full scan agree, verdict for verdict (row PF2579): small
    /// boxes along loops on open, `u`-closed and doubly closed domains, hulls near the seams
    /// and in the middle, some spanning a period, and boxes a period plus or minus an ulp from
    /// a hull's ends; `clear` a box disjoint from the hull or one off a slanted strip, as the
    /// tube's claim reads.
    #[test]
    fn the_grid_reads_give_the_full_scans_verdicts() {
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut next = move || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            #[expect(clippy::cast_precision_loss, reason = "a spread of numbers in [0, 1)")]
            let r = (seed >> 11) as f64 / (1_u64 << 53) as f64;
            r
        };
        let tau = core::f64::consts::TAU;
        let (mut agreed, mut failed, mut lifted) = (0, 0, 0);
        for periods in [
            [None, None],
            [Some(tau), None],
            [None, Some(1.0)],
            [Some(tau), Some(tau)],
        ] {
            let width = |axis: usize| periods.get(axis).copied().flatten().unwrap_or(3.0);
            for _ in 0..60 {
                // A loop of small boxes over the domain, some at its ends exactly.
                let count = 20 + (next() * 200.0) as usize;
                let mut boxes = Vec::new();
                for k in 0..count {
                    let t = k as f64 / count as f64;
                    let (u, v) = (
                        width(0) * t,
                        width(1) * (0.05 + 0.9 * (2.0 * (7.0 * t).fract() - 1.0).abs()),
                    );
                    let (du, dv) = (0.03 * next() + 1e-9, 0.03 * next() + 1e-9);
                    boxes.push(b(u, v, u + du, v + dv));
                }
                boxes.push(b(width(0), 0.2, width(0), 0.4));
                boxes.push(b(0.0, width(1), 0.1, width(1)));
                let own = count / 3;
                let near = laid(&boxes[..own], &boxes[own..], periods);
                for _ in 0..40 {
                    let (cu, cv) = (width(0) * (1.2 * next() - 0.1), width(1) * next());
                    let reach = if next() < 0.1 {
                        1.1 * width(0)
                    } else {
                        0.2 * next()
                    };
                    let h = b(cu - reach, cv - 0.1, cu + reach, cv + 0.1);
                    // Hulls ending exactly a period from a box's end, and an ulp past it.
                    let h = match (next() * 4.0) as usize {
                        0 => b(
                            boxes[0].x_max() - width(0),
                            cv,
                            cu.max(boxes[0].x_max() - width(0)),
                            cv + 0.2,
                        ),
                        1 => b(
                            f64::from_bits((boxes[0].x_max() - width(0)).to_bits() + 1),
                            cv,
                            cu.max(0.0) + 0.1,
                            cv + 0.2,
                        ),
                        _ => h,
                    };
                    let slope = next() - 0.5;
                    let level = cv + 0.3 * (next() - 0.5);
                    let clear = |x: &Extent2d| {
                        x.are_disjoint(&h, 0.0)
                            || x.y_min() - slope * x.x_max() > level
                            || x.y_max() - slope * x.x_min() < level - 0.05
                    };
                    let a = 2 + (next() * 5.0) as usize;
                    // Unmoved own pieces in a range, and one lifted copy of another.
                    let skip = |i: usize, k: [i64; 2]| {
                        (k == [0, 0] && (a..a + 3).contains(&i)) || (k == [1, 0] && i == a + 5)
                    };
                    let fast = near.all_clear(h, || true, skip, clear);
                    let full = near.scan(h, skip, clear);
                    assert_eq!(fast, full, "{periods:?} {h:?}");
                    agreed += 1;
                    failed += usize::from(!full);
                    lifted += usize::from(
                        periods.iter().any(Option::is_some)
                            && boxes
                                .iter()
                                .any(|x| lifts(*x, h, periods).is_some_and(|l| !l.is_empty())),
                    );
                }
            }
        }
        // Both verdicts, and lifts that meet the hull, are exercised.
        assert!(
            failed > 100 && agreed - failed > 100,
            "{failed} of {agreed} failed"
        );
        assert!(lifted > 100, "{lifted}");
    }

    /// A box a period from the hull is read through its lift, and not on an open domain; a
    /// hull spanning a period refuses as `each_lift` does.
    #[test]
    fn a_box_a_period_away_is_read_through_its_lift() {
        let own = [b(0.4, 0.45, 0.6, 0.55)];
        let others = [b(0.995, 0.45, 1.005, 0.55)];
        let near = laid(&own, &others, [Some(1.0), None]);
        let h = b(-0.01, 0.4, 0.02, 0.6);
        // The far box's lift meets `h` and is read: failing it fails the verdict.
        assert!(!near.all_clear(h, || true, |_, _| false, |x| x.are_disjoint(&h, 0.0)));
        assert!(!near.all_clear(b(-0.5, 0.4, 0.6, 0.6), || true, |_, _| false, |_| true));
        let open = laid(&own, &others, [None, None]);
        assert!(open.all_clear(h, || true, |_, _| false, |x| x.are_disjoint(&h, 0.0)));
    }

    /// A walk of a wide box's moves with `grant` units, and a stop set at the look number `stop_at`
    /// (none: never): whether all was clear, what the walk says of its end, the units used and the
    /// boxes looked at. `way` is the grid's or the narrow tube's.
    fn walked(way: Way, k: u32, grant: u64, stop_at: Option<u64>) -> (bool, bool, u64, u64) {
        let (k, h) = (f64::from(k), b(0.0, 0.0, 0.1, 0.3));
        let (mut budget, stop, looked) = (Budget::new(grant), Stop::new(), AtomicU64::new(0));
        let look = || {
            let now = looked.fetch_add(1, Ordering::Relaxed) + 1;
            if stop_at == Some(now) {
                stop.set();
            }
        };
        let mut walk = Walk::new(&mut budget, &stop);
        let periods = [Some(1.0), None];
        let all = match way {
            Way::Clear => {
                let near = laid(&[], &[b(0.0, 0.0, k, 0.3)], periods);
                let clear = |_: &Extent2d| {
                    look();
                    true
                };
                near.all_clear(h, || walk.read(1).is_some(), |_, _| false, clear)
            }
            Way::Rejected => {
                // Above the hull on `v`, which is open: no move of it meets the hull.
                let x = b(0.0, 0.5, k, 0.6);
                let go = &mut || {
                    look();
                    walk.read(1).is_some()
                };
                each_lift(x, h, periods, go, |_, _| unreachable!()) == Lifts::All
            }
            Way::Narrow => {
                let go = || {
                    look();
                    walk.read(1).is_some()
                };
                let (d, x) = (scx_num::vector2d::Vec2::new(0.0, 1.0), b(0.0, 0.35, k, 0.4));
                narrowed(0.2, h, d, 1.0, &[x], periods, go).is_some()
            }
        };
        let ended = walk.ended();
        (all, ended, budget.used(), looked.load(Ordering::Relaxed))
    }

    #[derive(Clone, Copy, Debug)]
    enum Way {
        Clear,
        Rejected,
        Narrow,
    }

    /// One box over `k` periods has some `k` moves to a hull: they are paid by the block, those
    /// that miss the hull too; a grant one short ends the walk, and so does a stop, within a block
    /// of where it is set; and a walk that ended is not one that was clear.
    #[test]
    fn a_box_over_many_periods_is_walked_in_paid_blocks() {
        for way in [Way::Clear, Way::Rejected, Way::Narrow] {
            for k in [2_048, 8_192] {
                let units = u64::from(k) / BLOCK;
                let (all, ended, used, looked) = walked(way, k, u64::MAX, None);
                assert!(all && !ended, "{way:?} {k}");
                // The first moves are the box's own read.
                assert!(used + 1 == units || used == units, "{way:?} {k}: {used}");
                assert!(looked + 20 > u64::from(k), "{way:?} {k}: {looked}");
                assert_eq!(walked(way, k, used, None), (true, false, used, looked));
                let (all, ended, _, short) = walked(way, k, used - 1, None);
                assert!(!all && ended && short < looked, "{way:?} {k}: {short}");
                for at in [1, 700, u64::from(k) / 2] {
                    let (all, ended, _, seen) = walked(way, k, u64::MAX, Some(at));
                    assert!(!all && ended, "{way:?} {k} {at}");
                    assert!(seen <= at + BLOCK + 20, "{way:?} {k} {at}: {seen}");
                }
            }
        }
    }

    /// `n` boxes, each near all of the hull's `n` moves, with `grant` units and a stop set at the
    /// read number `stop_at`: whether all was clear, what the walk says of its end, the units used,
    /// the reads asked for, and how many of those had been asked for at the last box looked at.
    fn gathered(n: u32, grant: u64, stop_at: Option<u64>) -> (bool, bool, u64, u64, u64) {
        let wide = b(0.0, 0.15, f64::from(n - 3), 0.15);
        let near = laid(&[], &vec![wide; n as usize], [Some(1.0), None]);
        let h = b(0.0, 0.0, 0.1, 0.3);
        assert!(matches!(near.moves(h), Moves::Back([u, _]) if u.clone().count() == n as usize));
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let (asked, looked) = (AtomicU64::new(0), AtomicU64::new(0));
        let mut walk = Walk::new(&mut budget, &stop);
        let go = || {
            if Some(asked.fetch_add(1, Ordering::Relaxed) + 1) == stop_at {
                stop.set();
            }
            walk.read(1).is_some()
        };
        let clear = |_: &Extent2d| {
            looked.store(asked.load(Ordering::Relaxed), Ordering::Relaxed);
            true
        };
        let all = near.all_clear(h, go, |_, _| false, clear);
        let ended = walk.ended();
        let [asked, looked] = [asked, looked].map(AtomicU64::into_inner);
        (all, ended, budget.used(), asked, looked)
    }

    /// Boxes that every move of the hull is near are lifted once each, and each time one comes up
    /// again is a read: a grant one short ends the walk, and a stop is heard within a block, among
    /// the lifts and among the boxes that come up again.
    #[test]
    fn boxes_near_every_move_are_lifted_once_and_paid_each_time() {
        for n in [128, 512, 2_048] {
            let (all, ended, used, asked, looked) = gathered(n, u64::MAX, None);
            assert!(all && !ended, "{n}");
            let (k, first) = (u64::from(n), NEAR_MOVES as u64);
            // The boxes unmoved; the far moves; every box at every move; the far lifts of each box
            // once, of its `n - 1` moves.
            let reads = k + (k - 1 - first) + k * (k - 1) + k * (k - 1 - first);
            assert_eq!((asked, used), (reads, reads / BLOCK), "{n}");
            // After the last lift only boxes that come up again are left: all moves but the first.
            assert!(asked - looked >= k * (k - 2), "{n}: {looked} of {asked}");
            assert_eq!(gathered(n, used, None), (true, false, used, asked, looked));
            let (all, ended, _, short, _) = gathered(n, used - 1, None);
            assert!(!all && ended && short == used * BLOCK, "{n}: {short}");
            for at in [1, looked / 2, looked + 1, u64::midpoint(looked, asked)] {
                let (all, ended, _, seen, _) = gathered(n, u64::MAX, Some(at));
                assert!(!all && ended, "{n} {at}");
                assert!(seen < at + BLOCK, "{n} {at}: {seen}");
            }
        }
    }

    /// A box narrower than a period, on a surface closed both ways, is paid by its own read wherever
    /// it lies.
    #[test]
    fn a_narrow_boxs_moves_are_its_own_read() {
        for (x, y) in [(0.0, 0.0), (0.005, 0.995), (-7.3, 12.9)] {
            for w in [0.0, 0.5, 0.999] {
                let (at, h) = (b(x, y, x + w, y + w), b(0.0, 0.0, 0.999, 0.999));
                let never = &mut || -> bool { unreachable!() };
                let got = each_lift(at, h, [Some(1.0); 2], never, |_, _| true);
                assert_eq!(got, Lifts::All);
            }
        }
    }

    /// Laying the boxes reads one each and one for every 16 cells, asked before it is done.
    #[test]
    fn laying_the_boxes_is_paid_by_the_block() {
        let wide = vec![b(0.0, 0.0, 1.0, 1.0); 900];
        let lay = |grant, stop: &Stop| {
            let mut budget = Budget::new(grant);
            let mut walk = Walk::new(&mut budget, stop);
            let near = Near::new(&[], &wide, [None; 2], |n| walk.read(n).is_some());
            let ended = walk.ended();
            (near.is_some(), ended, budget.used())
        };
        // 30 x 30 cells each.
        let units = (900 + 900 * 900 / CELLS as u64) / BLOCK;
        assert_eq!(lay(units, &Stop::new()), (true, false, units));
        assert_eq!(lay(units - 1, &Stop::new()), (false, true, units));
        let stop = Stop::new();
        stop.set();
        assert_eq!(lay(units, &stop), (false, true, 0));
    }
}
