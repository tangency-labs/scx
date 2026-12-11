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
//!   moved by the periods `k` of its own range (`lifts`), each within one more than the
//!   moves that bring it to `H`; that range lies inside the one from the hull of all the
//!   boxes, so the moves read here are a superset of every box's. Moved by `s`, `x` meets
//!   `H` only if `x` meets `H` moved by `-s` and widened by the rounding of the move (below),
//!   so only the boxes in the grid cells of those moved hulls are lifted and read; every
//!   other box has no lift meeting `H`, and so none to fail.
//! - **The same refusals.** Where `H` spans a period, or a box's moves would not fit in
//!   whole numbers, `lifts` refuses at the first box and the piece is not banded: both are
//!   decided here from `H` and the hull before any box is read (monotone in the box's
//!   ends, so the hull's extremes bound every box). Where the moves to read outnumber the
//!   boxes, every box is lifted as the scan does.

use scx_num::extent2d::Extent2d;

use super::{lifts, span};

/// The rounding a box's move by `s` may carry, as a multiple of `ε (|x| + |H| + |s|)` with
/// `|x|` and `|H|` the largest magnitudes of the boxes and of `H` on that axis. The move
/// (`lifts`) rounds the sum, its widening `2 ε (|s| + |x|)` and the difference, and the
/// moved hull rounds its own two sums: under `4 ε (|x| + |H| + |s|)` together, so twice that
/// holds it. A rounding bound, not a tolerance: it only adds boxes to read.
const ROUNDING: f64 = 8.0;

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
    grid: Grid,
}

impl Near {
    /// The boxes of the edge's own pieces `own` and the rest of the boundary `others`, on a
    /// surface with `periods` (`u` then `v`).
    pub(super) fn new(own: &[Extent2d], others: &[Extent2d], periods: [Option<f64>; 2]) -> Self {
        let boxes: Vec<Extent2d> = own.iter().chain(others).copied().collect();
        let mut ends = [[
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ]; 2];
        let mut most = [0.0_f64; 2];
        for b in &boxes {
            for (axis, (e, m)) in ends.iter_mut().zip(most.iter_mut()).enumerate() {
                let (lo, hi) = span(*b, axis);
                *e = [e[0].min(lo), e[1].max(lo), e[2].min(hi), e[3].max(hi)];
                *m = m.max(lo.abs()).max(hi.abs());
            }
        }
        let grid = Grid::new(&boxes, ends);
        Self {
            boxes,
            own: own.len(),
            periods,
            ends,
            most,
            grid,
        }
    }

    /// Whether every box, and on a closed surface every lift of every box that meets `h`, is
    /// clear, the own pieces' copies that `skip` names left out: the verdict of
    /// [`Near::scan`], reading only the boxes near `h` and its moves. `skip(i, [k_u, k_v])`
    /// names own piece `i` moved by `k_u` and `k_v` whole periods (`[0, 0]` unmoved). `clear`
    /// must hold for every box disjoint from `h` (the module doc).
    pub(super) fn all_clear(
        &self,
        h: Extent2d,
        skip: impl Fn(usize, [i64; 2]) -> bool,
        clear: impl Fn(&Extent2d) -> bool,
    ) -> bool {
        let mut read = Vec::new();
        self.grid.near(h, &mut read);
        if !self.read_clear(&read, &skip, &clear) {
            return false;
        }
        if self.periods.iter().all(Option::is_none) {
            return true;
        }
        let moves = match self.moves(h) {
            Moves::Refused => return false,
            Moves::Every => return self.lifts_clear(h, 0..self.boxes.len(), &skip, &clear),
            Moves::Back(moves) => moves,
        };
        read.clear();
        for q in moves {
            self.grid.near(q, &mut read);
        }
        read.sort_unstable();
        read.dedup();
        self.lifts_clear(h, read, &skip, &clear)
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
        self.read_clear(&all, &skip, &clear)
            && (self.periods.iter().all(Option::is_none)
                || self.lifts_clear(h, 0..self.boxes.len(), &skip, &clear))
    }

    fn read_clear(
        &self,
        read: &[usize],
        skip: &impl Fn(usize, [i64; 2]) -> bool,
        clear: &impl Fn(&Extent2d) -> bool,
    ) -> bool {
        read.iter()
            .filter(|&&i| !(i < self.own && skip(i, [0, 0])))
            .all(|&i| self.boxes.get(i).is_none_or(clear))
    }

    fn lifts_clear(
        &self,
        h: Extent2d,
        read: impl IntoIterator<Item = usize>,
        skip: &impl Fn(usize, [i64; 2]) -> bool,
        clear: &impl Fn(&Extent2d) -> bool,
    ) -> bool {
        read.into_iter().all(|i| {
            self.boxes.get(i).is_none_or(|x| {
                lifts(*x, h, self.periods).is_some_and(|l| {
                    l.iter()
                        .all(|(y, k)| (i < self.own && skip(i, *k)) || clear(y))
                })
            })
        })
    }

    /// `h` moved back by every whole-period move a box may be lifted by, but none, each
    /// widened by the move's rounding (the module doc).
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
            // As `lifts` counts them: low from the box's high end, high from its low end,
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
        let mut out = Vec::new();
        for i in ranges[0].clone() {
            for j in ranges[1].clone() {
                if i == 0 && j == 0 {
                    continue;
                }
                let ((u0, u1), (v0, v1)) = (back(0, i), back(1, j));
                // Not formed only where a bound is not finite: every box is lifted then.
                let Some(q) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                    return Moves::Every;
                };
                out.push(q);
            }
        }
        Moves::Back(out)
    }
}

/// The whole-period moves of the boxes a hull `H` reads ([`Near::moves`]).
enum Moves {
    /// `lifts` refuses some box: `H` spans a period, or a move is not a whole number in range.
    Refused,
    /// The moves outnumber the boxes: every box is lifted, as the scan does.
    Every,
    /// `H` moved back by each move, widened by its rounding.
    Back(Vec<Extent2d>),
}

/// The boxes by the cells of a grid they meet: about one box a cell, as scx-hlr's cover
/// grid lays its spans. A box meeting another shares a cell with it, since a coordinate's
/// cell is monotone in it (clamped at the grid's edges, which is monotone too).
struct Grid {
    lo: [f64; 2],
    cell: [f64; 2],
    n: usize,
    cells: Vec<Vec<usize>>,
}

impl Grid {
    fn new(boxes: &[Extent2d], ends: [[f64; 4]; 2]) -> Self {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            clippy::cast_precision_loss,
            reason = "a cell count: any rounding will do"
        )]
        let n = ((boxes.len() as f64).sqrt().ceil() as usize).clamp(1, 1024);
        #[expect(clippy::cast_precision_loss, reason = "at most 1024")]
        let k = n as f64;
        let lo = ends.map(|e| e[0]);
        let cell = ends.map(|e| ((e[3] - e[0]) / k).max(f64::MIN_POSITIVE));
        let mut grid = Self {
            lo,
            cell,
            n,
            cells: vec![Vec::new(); n * n],
        };
        for (i, b) in boxes.iter().enumerate() {
            let ([x0, y0], [x1, y1]) = grid.range(*b);
            for y in y0..=y1 {
                for x in x0..=x1 {
                    if let Some(c) = grid.cells.get_mut(y * n + x) {
                        c.push(i);
                    }
                }
            }
        }
        grid
    }

    /// The cells `b` meets, `[x0, y0]` to `[x1, y1]`.
    fn range(&self, b: Extent2d) -> ([usize; 2], [usize; 2]) {
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "clamped into the grid first"
        )]
        let at = |v: f64, k: usize| {
            let (lo, cell) = (
                self.lo.get(k).copied().unwrap_or(0.0),
                self.cell.get(k).copied().unwrap_or(1.0),
            );
            (((v - lo) / cell).floor().max(0.0) as usize).min(self.n - 1)
        };
        (
            [at(b.x_min(), 0), at(b.y_min(), 1)],
            [at(b.x_max(), 0), at(b.y_max(), 1)],
        )
    }

    /// The boxes whose cells meet `b`, appended to `out` sorted and once each.
    fn near(&self, b: Extent2d, out: &mut Vec<usize>) {
        let ([x0, y0], [x1, y1]) = self.range(b);
        for y in y0..=y1 {
            for x in x0..=x1 {
                if let Some(c) = self.cells.get(y * self.n + x) {
                    out.extend_from_slice(c);
                }
            }
        }
        out.sort_unstable();
        out.dedup();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
                let near = Near::new(&boxes[..own], &boxes[own..], periods);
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
                    let fast = near.all_clear(h, skip, clear);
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
    /// hull spanning a period refuses as `lifts` does.
    #[test]
    fn a_box_a_period_away_is_read_through_its_lift() {
        let own = [b(0.4, 0.45, 0.6, 0.55)];
        let others = [b(0.995, 0.45, 1.005, 0.55)];
        let near = Near::new(&own, &others, [Some(1.0), None]);
        let h = b(-0.01, 0.4, 0.02, 0.6);
        // The far box's lift meets `h` and is read: failing it fails the verdict.
        assert!(!near.all_clear(h, |_, _| false, |x| x.are_disjoint(&h, 0.0)));
        assert!(!near.all_clear(b(-0.5, 0.4, 0.6, 0.6), |_, _| false, |_| true));
        let open = Near::new(&own, &others, [None, None]);
        assert!(open.all_clear(h, |_, _| false, |x| x.are_disjoint(&h, 0.0)));
    }
}
