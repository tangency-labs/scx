// Written for solidcorex. Apache-2.0.
//! Whether a surface passes through itself (rows `PF10009`, `PF10010`, `PF10040`).
//!
//! **The search** is by samples (`find`): a mesh of the surface, finer where it turns, and the
//! pairs of its cells that cross. Blocks of cells are passed over where their boxes are apart, or
//! where they lie side by side and all face one way. Such a pair may still meet round a turn, as the
//! two ends of a flat ring cut open that is more than a full turn: only
//! [`NurbsSurface::crosses_itself_anywhere`] looks for that, and passes over blocks side by side
//! where no way along `u` in them is with or against one along `v`. A crossing smaller than a cell
//! of the mesh may be missed, so finding none is no claim that there is none. The mesh, the pairs
//! of blocks read, the pairs tried and the pieces enclosed for them are all limited by constants; a
//! surface that reaches a limit gets the same answer as one where nothing is found. One with too
//! many spans for the mesh is known by its knots, before anything is read
//! ([`NurbsSurface::crosses_itself_anywhere`] searches it on fewer lines). Everything else is charged to the
//! caller's budget as it is done, and running out of that is an error, as a stop is.
//!
//! **A crossing** is what is proved at a pair (`cross::proved`): one sheet passes through a patch
//! of the other from more than two zones on one side of it to as much on the other.

mod cross;
mod find;
mod sheet;

use scx_num::budget::{Budget, Stop};

use crate::{NurbsSurface, NurbsSurfaceError, Result};
use sheet::Sheet;

/// How many crossings are proved, for the one that stands out farthest.
const PROVED: usize = 4;
/// The most pieces enclosed in one search.
const PIECES: u32 = 1 << 18;
/// The small steps to a unit of the caller's budget: a point of the surface at a low degree, a block
/// of the mesh or a pair of blocks takes a small part of the time an enclosed piece does.
const STEPS: usize = 16;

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

/// Why there is no proof.
enum Halt {
    /// It does not hold here, or a limit of the search's own is reached.
    Unproved,
    /// The caller's budget or stop.
    Outside(NurbsSurfaceError),
}

impl From<NurbsSurfaceError> for Halt {
    fn from(e: NurbsSurfaceError) -> Self {
        Self::Outside(e)
    }
}

/// `made`, with `None` for what is not proved.
fn settled<T>(made: core::result::Result<T, Halt>) -> Result<Option<T>> {
    match made {
        Ok(made) => Ok(Some(made)),
        Err(Halt::Unproved) => Ok(None),
        Err(Halt::Outside(e)) => Err(e),
    }
}

/// What the search may still spend.
struct Work<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The small steps left of the last unit charged for them.
    steps: usize,
    /// The pieces that may still be enclosed.
    pieces: u32,
    /// Sets the stop in the test below, once this much is charged.
    #[cfg(test)]
    stopped_at: u64,
}

impl Work<'_> {
    /// Asked before work of `units`.
    fn spend(&mut self, units: usize) -> Result<()> {
        #[cfg(test)]
        if self.budget.used() >= self.stopped_at {
            self.stop.set();
        }
        self.stop.check().map_err(NurbsSurfaceError::Stopped)?;
        self.budget
            .charge(units as u64)
            .map_err(NurbsSurfaceError::Exhausted)
    }

    /// Asked before `count` small steps: a unit for each [`STEPS`] begun.
    fn step(&mut self, count: usize) -> Result<()> {
        let more = count.saturating_sub(self.steps).div_ceil(STEPS);
        self.spend(more)?;
        self.steps = self.steps + more * STEPS - count;
        Ok(())
    }

    /// Asked before a piece is enclosed, of `units`.
    fn piece(&mut self, units: usize) -> core::result::Result<(), Halt> {
        self.pieces = self.pieces.checked_sub(1).ok_or(Halt::Unproved)?;
        Ok(self.spend(units)?)
    }
}

impl NurbsSurface<3> {
    /// A place where the surface is proved to pass through itself by more than twice `zone`; `None`
    /// where the search finds none, which does not say that there is none.
    ///
    /// `budget` is charged a unit for each piece of the surface enclosed, and one for every
    /// sixteen points of it, blocks of the mesh, pairs of blocks read and cells whose lines' ways are
    /// asked for; more above degree 3 by 3.
    /// `stop` is polled once for each batch of them, before it is paid and read. A batch can be
    /// some 8,000 points, or all cells of the mesh.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Tolerance`] for a `zone` that is negative or not finite;
    /// [`NurbsSurfaceError::Exhausted`] and [`NurbsSurfaceError::Stopped`] by `budget` and `stop`.
    // perf: asked of every loft (PF10040): 0.2 M instructions on two squares and 0.4 M on two circles,
    // 15 % and 10 % of the op. A surface that all but touches itself in a tight turn costs up to some 60 ms.
    pub fn crosses_itself(
        &self,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Crossing>> {
        self.sought(zone, false, budget, stop)
    }

    /// [`NurbsSurface::crosses_itself`] over all of a surface of any number of spans: where it has
    /// too many for the mesh, the mesh begins with lines spread evenly over the domain, not one on
    /// each knot line, and is finer where the surface turns as ever. The mesh covers the domain, and
    /// may have no line in a span. It also finds a surface that comes back through itself round a turn
    /// with all of it facing one way.
    ///
    /// # Errors
    ///
    /// As [`NurbsSurface::crosses_itself`].
    pub fn crosses_itself_anywhere(
        &self,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Crossing>> {
        self.sought(zone, true, budget, stop)
    }

    fn sought(
        &self,
        zone: f64,
        any: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Crossing>> {
        if !(zone.is_finite() && zone >= 0.0) {
            return Err(NurbsSurfaceError::Tolerance { value: zone });
        }
        let found = self.searched(
            zone,
            any,
            &mut Work {
                budget,
                stop,
                steps: 0,
                pieces: PIECES,
                #[cfg(test)]
                stopped_at: u64::MAX,
            },
        )?;
        stop.check().map_err(NurbsSurfaceError::Stopped)?;
        Ok(found)
    }

    fn searched(&self, zone: f64, any: bool, work: &mut Work<'_>) -> Result<Option<Crossing>> {
        // Before anything is read or listed.
        if !any && !find::fits(self) {
            return Ok(None);
        }
        let Some(sheet) = Sheet::new(self, zone, work)? else {
            return Ok(None);
        };
        let mut best: Option<Crossing> = None;
        let mut proved = 0;
        for pair in find::pairs(&sheet, any, work)? {
            if let Some(found) = settled(cross::proved(&sheet, pair.cells, pair.turned, work))? {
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

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::budget::{Budget, Stop, Stopped};
    use scx_nurbs::KnotVector;

    use super::{PIECES, Work};
    use crate::{Net, NurbsSurface, NurbsSurfaceError};

    /// A stop set at any point of the search, in its mesh, its blocks, its pairs or its proof, ends
    /// it before anything more is charged.
    #[test]
    fn a_stop_during_the_search_ends_it_there() {
        let strip = |degree: usize, u: Vec<f64>, points: Vec<[f64; 3]>| {
            NurbsSurface::new(
                KnotVector::new(degree, u).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(points.len() / 2, 2, points).unwrap(),
                None,
            )
            .unwrap()
        };
        // A flat strip that goes out, round and back through itself.
        let back = [[0.0, 0.0], [4.0, 0.0], [4.0, 3.0], [2.0, 3.0], [2.0, -2.0]]
            .into_iter()
            .flat_map(|[x, z]| [[x, 0.0, z], [x, 1.0, z]])
            .collect();
        // One that all faces up, its two ends through each other round a turn.
        let round = [
            [[-2.0, 0.0], [1.0, 1.0]],
            [[-12.0, 20.0], [-8.0, 16.0]],
            [[12.0, 20.0], [8.0, 16.0]],
            [[2.0, 0.0], [-1.0, 1.0]],
        ]
        .into_iter()
        .flat_map(|[[x, y], [far, up]]| [[x, y, 0.0], [far, up, 0.5]])
        .collect();
        let made = [
            (
                strip(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0], back),
                false,
            ),
            (strip(3, [[0.0; 4], [1.0; 4]].concat(), round), true),
        ];
        for (s, any) in made {
            let run = |stopped_at: u64| {
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut work = Work {
                    budget: &mut budget,
                    stop: &stop,
                    steps: 0,
                    pieces: PIECES,
                    stopped_at,
                };
                let found = s.searched(1.0e-5, any, &mut work);
                (found, budget.used())
            };
            let (found, used) = run(u64::MAX);
            assert!(found.unwrap().is_some(), "{any}");
            // The most charged at once is a line of the mesh.
            let line = 4;
            assert!(used > 20, "{any}: {used}");
            for at in 0..used - line {
                let (found, charged) = run(at);
                assert_eq!(found, Err(NurbsSurfaceError::Stopped(Stopped)), "{at}");
                assert!((at..at + line).contains(&charged), "{at}: {charged}");
            }
        }
    }
}
