// Written for solidcorex. Apache-2.0.
//! Uniform 2D spatial grid for axis-aligned bounding boxes.
//!
//! Each finite box is inserted into every cell it touches on an `n × n` grid
//! (`n = ceil(sqrt(len)).clamp(1, 1024)`). Because cell indices are monotone in each
//! coordinate (and clamped at the grid edges), any two overlapping finite boxes share at
//! least one cell. Non-finite boxes are stored in a fallback list returned by every query,
//! and a non-finite query returns every present item.

use scx_num::extent2d::Extent2d;

/// Maximum cells per axis (`1024 × 1024`).
const MAX_CELLS: usize = 1024;

/// A uniform 2D grid indexing axis-aligned boxes `[x_min, y_min, x_max, y_max]`.
#[derive(Debug, Clone)]
pub struct BoxGrid2d {
    lo: [f64; 2],
    cell: [f64; 2],
    n: usize,
    cells: Vec<Vec<usize>>,
    /// Present items whose box is not finite (returned by every query).
    everywhere: Vec<usize>,
    /// Indices omitted (`None`) when built with [`Self::new`]; sorted.
    omitted: Vec<usize>,
    /// Total number of slots (`boxes.len()`).
    count: usize,
}

impl BoxGrid2d {
    /// Builds a grid over `boxes` (`None` entries are omitted). Each cell is at least
    /// `least` wide (clamped to [`f64::MIN_POSITIVE`] if non-finite or non-positive).
    #[must_use]
    pub fn new(boxes: &[Option<[f64; 4]>], least: f64) -> Self {
        let min_cell = if least.is_finite() {
            least.max(f64::MIN_POSITIVE)
        } else {
            f64::MIN_POSITIVE
        };
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for &[x0, y0, x1, y1] in boxes.iter().flatten().filter(|b| is_finite_box(**b)) {
            lo = [lo[0].min(x0), lo[1].min(y0)];
            hi = [hi[0].max(x1), hi[1].max(y1)];
        }
        let n = cell_count(boxes.len());
        let k = n as f64;
        let cell = [
            ((hi[0] - lo[0]) / k).max(min_cell),
            ((hi[1] - lo[1]) / k).max(min_cell),
        ];
        let mut grid = Self {
            lo,
            cell,
            n,
            cells: vec![Vec::new(); n * n],
            everywhere: Vec::new(),
            omitted: Vec::new(),
            count: boxes.len(),
        };
        let laid =
            lo[0].is_finite() && lo[1].is_finite() && cell[0].is_finite() && cell[1].is_finite();
        for (i, b) in boxes.iter().enumerate() {
            let Some(&b) = b.as_ref() else {
                grid.omitted.push(i);
                continue;
            };
            if !(laid && is_finite_box(b)) {
                grid.everywhere.push(i);
                continue;
            }
            grid.insert(i, b);
        }
        grid
    }

    /// Builds a grid over `boxes` with explicit domain bounds `[lo, hi]` and minimum cell
    /// width `least`.
    #[must_use]
    pub fn with_bounds(boxes: &[Extent2d], lo: [f64; 2], hi: [f64; 2], least: f64) -> Self {
        let min_cell = if least.is_finite() {
            least.max(f64::MIN_POSITIVE)
        } else {
            f64::MIN_POSITIVE
        };
        let n = cell_count(boxes.len());
        let k = n as f64;
        let cell = [
            ((hi[0] - lo[0]) / k).max(min_cell),
            ((hi[1] - lo[1]) / k).max(min_cell),
        ];
        let mut grid = Self {
            lo,
            cell,
            n,
            cells: vec![Vec::new(); n * n],
            everywhere: Vec::new(),
            omitted: Vec::new(),
            count: boxes.len(),
        };
        let laid =
            lo[0].is_finite() && lo[1].is_finite() && cell[0].is_finite() && cell[1].is_finite();
        for (i, &b) in boxes.iter().enumerate() {
            let arr = [b.x_min(), b.y_min(), b.x_max(), b.y_max()];
            if !(laid && is_finite_box(arr)) {
                grid.everywhere.push(i);
                continue;
            }
            grid.insert(i, arr);
        }
        grid
    }

    fn insert(&mut self, i: usize, b: [f64; 4]) {
        let ([x0, y0], [x1, y1]) = self.range(b);
        for y in y0..=y1 {
            for x in x0..=x1 {
                if let Some(c) = self.cells.get_mut(y * self.n + x) {
                    c.push(i);
                }
            }
        }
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

    /// Appends every present item whose cells meet `b` (or every present item when `b` is
    /// not finite) into `out`, sorted and deduplicated.
    pub fn near(&self, b: [f64; 4], out: &mut Vec<usize>) {
        if !is_finite_box(b) {
            if self.omitted.is_empty() {
                out.extend(0..self.count);
            } else {
                out.extend((0..self.count).filter(|i| self.omitted.binary_search(i).is_err()));
            }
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
        self.near([b.x_min(), b.y_min(), b.x_max(), b.y_max()], out);
    }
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
}
