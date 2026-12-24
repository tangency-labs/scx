// Written for solidcorex. Apache-2.0.
//! A NURBS face that folds over itself (rows `PF3003`, `PF6936`, `PF7027`): [`run`] lists each
//! face whose surface lies over itself inside its trims as [`Finding::FaceFolds`].
//!
//! The pin has no counterpart: it accepts a planar spline face that folds (its plane edit
//! builds one, the dart of row `PF2987`'s review), and no test of `AssertValid` sees it. A
//! face's region must be one sheet; a fold covers part of it twice.
//!
//! **The faces asked.** Every face on a [`Surface::Nurbs`] with clamped knots and positive
//! weights, whatever its trims: a net may fold outside its face (`PF2850`), and the part cut away
//! does not count.
//!
//! **The test**, for a net within a slab thinner than the body's zone, is
//! [`NurbsSurface::planar_fold`], and for any other [`NurbsSurface::curved_fold`]: one disc wider
//! than the zone proved covered by two sheets of opposite orientation, joined inside the trims.
//! A curved face is clean where the search of its folds ended with none: that is no proof of
//! none, and two parts of a face that cross each other are not looked for. A fold that turns back by less is no fold here, as
//! points closer than the zone are one point. A face the search cannot settle is
//! [`Undecided::FaceFolds`].
//!
//! The work charged is each net's size, and the search's own as it goes: one that would pass the
//! check's budget ends there.
//!
//! [`NurbsSurface::curved_fold`]: scx_nurbs_surface::NurbsSurface::curved_fold
//! [`NurbsSurface::planar_fold`]: scx_nurbs_surface::NurbsSurface::planar_fold

use scx_brep::{Brep, UvSide};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_nurbs_surface::{CurvedFold, NurbsSurfaceError, PlanarFold, TrimSide};
use scx_surface::Surface;

use crate::error::CheckError;
use crate::findings::{Finding, Undecided};

/// The faces proved to fold, and those not settled.
#[derive(Default)]
pub(crate) struct Folds {
    pub(crate) list: Vec<Finding>,
    pub(crate) undecided: Vec<Undecided>,
}

/// The faces of `body` that fold over themselves.
pub(crate) fn run(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Folds, CheckError> {
    let zone = body.resolution().zone().mm();
    let exhausted = |e: Exhausted| CheckError::Exhausted { limit: e.limit };
    let mut out = Folds::default();
    for face in body.faces() {
        let Surface::Nurbs(net) = face.surface() else {
            continue;
        };
        stop.check().map_err(|_| CheckError::Cancelled)?;
        budget
            .charge(net.points().points().len() as u64)
            .map_err(exhausted)?;
        let mut cells = face.cell_sides();
        let mut side = |cell| match cells.side_of(cell) {
            Some(UvSide::Inside) => TrimSide::Inside,
            Some(UvSide::Outside) => TrimSide::Outside,
            Some(UvSide::Near) | None => TrimSide::Near,
        };
        let face = face.id();
        let found = match net.planar_fold(zone, &mut side, stop, budget) {
            Ok(PlanarFold::NotPlanar) => net.curved_fold(zone, &mut side, stop, budget),
            Ok(PlanarFold::Unfolded) => Ok(CurvedFold::NotFound),
            Ok(PlanarFold::Folds(at)) => Ok(CurvedFold::Folds(at)),
            Ok(PlanarFold::Undecided) => Ok(CurvedFold::Undecided),
            Err(e) => Err(e),
        };
        match found {
            Ok(CurvedFold::NotAsked | CurvedFold::NotFound) => {}
            Ok(CurvedFold::Folds(at)) => out.list.push(Finding::FaceFolds { face, at }),
            Err(NurbsSurfaceError::Exhausted(e)) => return Err(exhausted(e)),
            Err(NurbsSurfaceError::Stopped(_)) => return Err(CheckError::Cancelled),
            Ok(CurvedFold::Undecided) | Err(_) => {
                out.undecided.push(Undecided::FaceFolds { face });
            }
        }
    }
    Ok(out)
}
