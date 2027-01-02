// Written for solidcorex. Apache-2.0.
//! Uniform 2D spatial grid for axis-aligned bounding boxes.
//!
//! Each finite box is inserted into every cell it touches on an `n × n` grid
//! (`n = ceil(sqrt(len)).clamp(1, 1024)`). Because cell indices are monotone in each
//! coordinate (and clamped at the grid edges), any two overlapping finite boxes share at
//! least one cell, if each has its corners in order (`x_min <= x_max` and `y_min <= y_max`).
//! A finite box or query with its corners exchanged covers no cell in an axis where its
//! first cell is after its last, so a query can miss it. Non-finite boxes are stored in a
//! fallback list returned by every query, and a non-finite query returns every present item.

use scx_num::extent2d::Extent2d;

/// Maximum cells per axis (`1024 × 1024`).
const MAX_CELLS: usize = 1024;

/// A uniform 2D grid indexing axis-aligned boxes `[x_min, y_min, x_max, y_max]`
/// (the pin's grid in its hidden-line `cover`). A finite box needs `x_min <= x_max` and
/// `y_min <= y_max`, else a query can miss it.
#[derive(Debug, Clone)]
pub struct BoxGrid2d {
    lo: [f64; 2],
    cell: [f64; 2],
    n: usize,
    cells: Vec<Vec<usize>>,
    /// Present items whose box is not finite, or all present items where a corner or a cell
    /// width of the grid is not finite (returned by every query).
    everywhere: Vec<usize>,
    /// Every present item, in order (returned by a query that is not finite).
    present: Vec<usize>,
}

impl BoxGrid2d {
    /// Builds a grid over `boxes` (`None` entries are omitted). Each cell is at least
    /// `least` wide ([`f64::MIN_POSITIVE`] if `least` is non-finite or below that).
    #[must_use]
    pub fn new(boxes: &[Option<[f64; 4]>], least: f64) -> Self {
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for &[x0, y0, x1, y1] in boxes.iter().flatten().filter(|b| is_finite_box(**b)) {
            lo = [lo[0].min(x0), lo[1].min(y0)];
            hi = [hi[0].max(x1), hi[1].max(y1)];
        }
        let mut grid = Self::empty(boxes.len(), lo, hi, least);
        for (i, b) in boxes.iter().enumerate() {
            if let &Some(b) = b {
                let _ = grid.lay(i, b, &mut |_| true);
            }
        }
        grid
    }

    /// Builds a grid over `boxes` with the domain `[lo, hi]` the caller already has, and minimum
    /// cell width `least`. A box past the domain is held by the cells at its edge.
    #[must_use]
    pub fn with_bounds(boxes: &[Extent2d], lo: [f64; 2], hi: [f64; 2], least: f64) -> Self {
        let mut grid = Self::empty(boxes.len(), lo, hi, least);
        for (i, &b) in boxes.iter().enumerate() {
            let _ = grid.lay(i, sides(b), &mut |_| true);
        }
        grid
    }

    /// [`Self::with_bounds`] for a caller that pays for the work or can be stopped: `go` is asked
    /// before each row of cells a box is laid in, with the number of them, at most
    /// 1,024. `None` once it says no.
    #[must_use]
    pub fn with_bounds_while(
        boxes: &[Extent2d],
        lo: [f64; 2],
        hi: [f64; 2],
        least: f64,
        mut go: impl FnMut(usize) -> bool,
    ) -> Option<Self> {
        let mut grid = Self::empty(boxes.len(), lo, hi, least);
        for (i, &b) in boxes.iter().enumerate() {
            if !grid.lay(i, sides(b), &mut go) {
                return None;
            }
        }
        Some(grid)
    }

    /// The grid for `len` boxes over `[lo, hi]`, with none laid yet.
    fn empty(len: usize, lo: [f64; 2], hi: [f64; 2], least: f64) -> Self {
        let least = if least.is_finite() {
            least.max(f64::MIN_POSITIVE)
        } else {
            f64::MIN_POSITIVE
        };
        let n = cell_count(len);
        let k = n as f64;
        let cell = [
            ((hi[0] - lo[0]) / k).max(least),
            ((hi[1] - lo[1]) / k).max(least),
        ];
        Self {
            lo,
            cell,
            n,
            cells: vec![Vec::new(); n * n],
            everywhere: Vec::new(),
            present: Vec::with_capacity(len),
        }
    }

    /// Lays box `i`; `false` where `go`, asked before each row of cells with their number, says no.
    fn lay(&mut self, i: usize, b: [f64; 4], go: &mut impl FnMut(usize) -> bool) -> bool {
        self.present.push(i);
        let finite = self.lo.iter().chain(&self.cell).all(|v| v.is_finite());
        if !(finite && is_finite_box(b)) {
            self.everywhere.push(i);
            return true;
        }
        let ([x0, y0], [x1, y1]) = self.range(b);
        for y in y0..=y1 {
            if !go(x1 - x0 + 1) {
                return false;
            }
            for x in x0..=x1 {
                if let Some(c) = self.cells.get_mut(y * self.n + x) {
                    c.push(i);
                }
            }
        }
        true
    }

    /// Cell range `[x0, y0]` to `[x1, y1]` overlapped by `b`.
    fn range(&self, [x0, y0, x1, y1]: [f64; 4]) -> ([usize; 2], [usize; 2]) {
        let at = |v: f64, lo: f64, cell: f64| {
            (((v - lo) / cell).floor().max(0.0) as usize).min(self.n - 1)
        };
        (
            [
                at(x0, self.lo[0], self.cell[0]),
                at(y0, self.lo[1], self.cell[1]),
            ],
            [
                at(x1, self.lo[0], self.cell[0]),
                at(y1, self.lo[1], self.cell[1]),
            ],
        )
    }

    /// Appends every present item whose cells meet `b`, and every one kept beside the cells
    /// because its box or the grid is not finite (or every present item when `b` is not finite)
    /// into `out`, sorted and deduplicated. No present box that meets `b` is left out, if both
    /// have their corners in order; the caller judges the items found, as some do not meet `b`.
    pub fn near(&self, b: [f64; 4], out: &mut Vec<usize>) {
        if !is_finite_box(b) {
            out.extend_from_slice(&self.present);
            out.sort_unstable();
            out.dedup();
            return;
        }
        out.extend_from_slice(&self.everywhere);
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

    /// [`Self::near`] for an [`Extent2d`].
    pub fn near_extent(&self, b: Extent2d, out: &mut Vec<usize>) {
        self.near(sides(b), out);
    }
}

fn sides(b: Extent2d) -> [f64; 4] {
    [b.x_min(), b.y_min(), b.x_max(), b.y_max()]
}

fn cell_count(len: usize) -> usize {
    ((len as f64).sqrt().ceil() as usize).clamp(1, MAX_CELLS)
}

fn is_finite_box(b: [f64; 4]) -> bool {
    b.iter().all(|v| v.is_finite())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ext(x0: f64, y0: f64, x1: f64, y1: f64) -> Extent2d {
        Extent2d::from_bounds(x0, y0, x1, y1).unwrap_or_else(|| unreachable!())
    }

    #[test]
    fn finds_every_overlapping_box_and_deduplicates() {
        let boxes = vec![
            Some([0.0, 0.0, 2.0, 2.0]),
            None,
            Some([1.5, 1.5, 4.0, 4.0]),
            Some([10.0, 10.0, 12.0, 12.0]),
            Some([f64::NAN, 0.0, 1.0, 1.0]),
        ];
        let grid = BoxGrid2d::new(&boxes, 1e-6);
        let mut out = Vec::new();

        // Overlaps boxes 0 and 2, plus non-finite box 4; skips omitted box 1 and far box 3.
        grid.near([1.0, 1.0, 2.5, 2.5], &mut out);
        assert_eq!(out, vec![0, 2, 4]);

        // Non-finite query returns every present item (never omitted index 1), sorted & deduped.
        out.clear();
        out.push(3);
        grid.near([f64::INFINITY, 0.0, 1.0, 1.0], &mut out);
        assert_eq!(out, vec![0, 2, 3, 4]);
    }

    #[test]
    fn with_bounds_handles_extents_out_of_bounds_and_hostile_least() {
        // 16 boxes -> 4x4 grid over [0, 10]^2 (cell width 2.5).
        let mut boxes = vec![ext(0.0, 0.0, 1.0, 1.0); 14];
        boxes.push(ext(4.5, 4.5, 5.5, 5.5)); // index 14 (cells 1..=2)
        boxes.push(ext(9.0, 9.0, 10.0, 10.0)); // index 15 (cell 3)
        for least in [0.0, -1.0, f64::NAN, f64::MIN_POSITIVE] {
            let grid = BoxGrid2d::with_bounds(&boxes, [0.0, 0.0], [10.0, 10.0], least);
            let mut out = Vec::new();
            grid.near_extent(ext(4.6, 4.6, 5.4, 5.4), &mut out);
            assert_eq!(out, vec![14], "least={least}");

            // Query beyond grid edge clamps cleanly to the edge cell without panicking.
            out.clear();
            grid.near_extent(ext(9.5, 9.5, 20.0, 20.0), &mut out);
            assert_eq!(out, vec![15], "least={least}");
        }
    }

    /// A grid laid while the caller says go is the one laid at once; every cell is asked for before
    /// it is written, at most a row at a time, and a no ends the laying there.
    #[test]
    fn a_grid_laid_while_told_to_is_the_same() {
        let mut boxes = vec![ext(0.0, 0.0, 10.0, 10.0); 3];
        boxes.extend((0..97).map(|i| ext(f64::from(i % 10), 1.0, f64::from(i % 10), 2.0)));
        let (lo, hi) = ([0.0, 0.0], [10.0, 10.0]);
        let whole = BoxGrid2d::with_bounds(&boxes, lo, hi, 1e-6);
        let mut asked = Vec::new();
        let paid = BoxGrid2d::with_bounds_while(&boxes, lo, hi, 1e-6, |n| {
            asked.push(n);
            true
        })
        .unwrap();
        assert_eq!(whole.cells, paid.cells);
        assert_eq!(whole.present, paid.present);
        let held: usize = paid.cells.iter().map(Vec::len).sum();
        assert_eq!(asked.iter().sum::<usize>(), held);
        assert!(asked.iter().all(|&n| n <= paid.n), "{asked:?}");
        for last in [0, 1, asked.len() - 1] {
            let mut turns = 0;
            let none = BoxGrid2d::with_bounds_while(&boxes, lo, hi, 1e-6, |_| {
                turns += 1;
                turns <= last
            });
            assert!(none.is_none());
            assert_eq!(turns, last + 1);
        }
    }

    /// No box that meets the query is left out, as judged against every box, and a grid with the
    /// caller's bounds answers as one that finds them itself.
    #[test]
    fn leaves_out_no_box_that_meets_the_query() {
        let at = |i: usize, step: usize, of: usize| ((i * step) % of) as f64 / of as f64;
        let boxes: Vec<[f64; 4]> = (0..300)
            .map(|i| {
                let (x, y) = (10.0 * at(i, 37, 101), 5.0 * at(i, 53, 97));
                [x, y, x + at(i, 7, 13), y + 2.0 * at(i, 5, 11)]
            })
            .collect();
        let own = BoxGrid2d::new(&boxes.iter().copied().map(Some).collect::<Vec<_>>(), 1e-6);
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for &[x0, y0, x1, y1] in &boxes {
            lo = [lo[0].min(x0), lo[1].min(y0)];
            hi = [hi[0].max(x1), hi[1].max(y1)];
        }
        let extents: Vec<Extent2d> = boxes.iter().map(|b| ext(b[0], b[1], b[2], b[3])).collect();
        let given = BoxGrid2d::with_bounds(&extents, lo, hi, 1e-6);
        let mut left_out = 0;
        for (q, e) in boxes.iter().zip(&extents) {
            let (mut found, mut same) = (Vec::new(), Vec::new());
            own.near(*q, &mut found);
            given.near_extent(*e, &mut same);
            assert_eq!(found, same);
            for (i, b) in boxes.iter().enumerate() {
                let meets = b[0] <= q[2] && q[0] <= b[2] && b[1] <= q[3] && q[1] <= b[3];
                assert!(!meets || found.contains(&i), "{i} {q:?}");
            }
            left_out += boxes.len() - found.len();
        }
        assert!(left_out > 200 * boxes.len(), "{left_out}");
    }
}
