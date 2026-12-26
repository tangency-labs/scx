// Written for solidcorex. Apache-2.0.
//! Whether a surface passes through itself (rows `PF10009`, `PF10010`, `PF10040`).
//!
//! **The search** is by samples (`find`): a mesh of the surface, finer where it turns, and the
//! pairs of its cells that cross. Blocks of cells are passed over where their boxes are apart, or
//! where they lie side by side and all face one way. A crossing smaller than a cell of the mesh may
//! be missed, so finding none is no claim that there is none. The mesh, the pairs of blocks read,
//! the pairs tried and the steps at each are all limited by constants; a surface that reaches a
//! limit gets the same answer as one where nothing is found.
//!
//! **A crossing** is what is proved at a pair (`cross::proved`): one sheet passes through a patch
//! of the other from more than two zones on one side of it to as much on the other.

mod cross;
mod find;
mod sheet;

use scx_num::budget::{Stop, Stopped};

use crate::NurbsSurface;
use sheet::Sheet;

/// How many crossings are proved, for the one that stands out farthest.
const PROVED: usize = 4;

/// A range of a parameter.
type Range = [f64; 2];
/// A box of the domain, its `u` and its `v` range.
type Cell = [Range; 2];

/// Two sheets of a surface that are proved to cross.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Crossing {
    /// About where on the surface: two places that are one point in space.
    pub at: [[f64; 2]; 2],
    /// A distance the one sheet is proved to stand out of the other by, on both sides.
    pub by: f64,
}

impl NurbsSurface<3> {
    /// A place where the surface is proved to pass through itself by more than twice `zone`; `None`
    /// where the search finds none, which does not say that there is none.
    ///
    /// # Errors
    ///
    /// `stop`.
    // perf: asked of every loft (PF10040): 0.2 M instructions on two squares and 0.4 M on two circles,
    // 15 % and 10 % of the op. A surface that all but touches itself in a tight turn costs up to some 60 ms.
    pub fn crosses_itself(&self, zone: f64, stop: &Stop) -> Result<Option<Crossing>, Stopped> {
        let Some(sheet) = Sheet::new(self, zone) else {
            return Ok(None);
        };
        let mut best: Option<Crossing> = None;
        let mut proved = 0;
        for pair in find::pairs(&sheet, stop)? {
            stop.check()?;
            let [a, b] = pair.cells;
            if let Some(found) = cross::proved(&sheet, a, b) {
                proved += 1;
                if best.is_none_or(|b| b.by < found.by) {
                    best = Some(found);
                }
                if proved >= PROVED {
                    break;
                }
            }
        }
        Ok(best)
    }
}
