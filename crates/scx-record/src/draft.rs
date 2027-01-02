// Written for solidcorex. Apache-2.0.
//! A drafted wall's record (row `PF1498`): a procedural [`DraftWall`] (a tapered extrusion's
//! wall) stored as its definition, so it reads back as the same procedural surface, to the
//! bit, and not as a bare net.
//!
//! The record is the reversals that take the face back to the surface its definition builds
//! (as a screw sweep's, the `sweep` module), then the generator (its kind's tag and data),
//! its range in the definition's own `u` (whole quarter arcs for a conic), the unit
//! direction it rises along, the slope, the heights, the aim its net is fitted within, and
//! whether a transform placed it, with the placement (the map's three axes and translation)
//! if so. Nothing derived is stored: the profile, the fold check and the net are built again
//! by [`DraftWall::from_generator`] and [`Procedural::new`], each through its own checks, and
//! a placed wall is then moved by [`Procedural::transformed`], which maps the net as the
//! transform that placed it did. The pin keeps the wall as a B-spline net
//! (`taper_walls::wall_curve`, `sm_DraftWall`); here the definition is the surface and the
//! net follows from it.
//!
//! A wall moved more than once keeps its unplaced surface and maps that once by the whole
//! placement, as the reader does, so it reads back too (row PF7730). A face whose
//! definition, built again and placed, does not give the same bits is
//! `WriteCause::NoRecord`: nothing is written that would not read back to the bit.

use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_surface::{Definition, DraftWall, Procedural, Surface, SurfaceError, UvMap};

use crate::error::{ReadError, WriteError};
use crate::generator;
use crate::geom::{
    face_range, face_refused, no_record, not_canonical, put_all, put_vec, surface_at, take_n,
    take_vec, unit_vec,
};
use crate::offset::{put_place, take_place};
use crate::sweep::{canonical_face, first_flip};
use crate::wire::{Sink, Source};

/// The face a record of `w` reads back as before its reversals: `w`'s definition with no
/// placement, built, then placed by `w`'s placement unless that is the identity. `None`
/// where any step refuses, `budget` runs out, `stop` is set, or the placement moves the
/// parameters.
fn rebuilt(w: &DraftWall, budget: &mut Budget, stop: &Stop) -> Option<Procedural> {
    let wall = DraftWall::from_generator_within(
        &w.generator(),
        w.range(),
        w.up(),
        w.slope(),
        w.heights(),
        w.aim(),
        budget,
        stop,
    )
    .ok()?;
    let base = Procedural::new_within(wall, budget, stop).ok()?;
    if *w.place() == Affine::IDENTITY {
        return Some(base);
    }
    let (placed, map) = base.transformed(w.place()).ok()?;
    (map == UvMap::IDENTITY).then_some(placed)
}

/// Whether `q` is the face its record reads back as, to the bit.
fn reads_back(q: &Procedural, budget: &mut Budget, stop: &Stop) -> bool {
    match q.definition() {
        Definition::DraftWall(w) => rebuilt(w, budget, stop).is_some_and(|b| b == *q),
        _ => false,
    }
}

/// A drafted wall's face: the reversals that take it back to the surface its record reads
/// back as, then its definition, as described in the [module](self) docs. A face no
/// reversal takes back is `WriteCause::NoRecord`.
pub(crate) fn put_face<S: Sink>(w: &mut S, p: &Procedural) -> Result<(), WriteError> {
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let Some(([fu, fv], q)) = first_flip(p, |q| reads_back(q, budget, stop)) else {
        return Err(no_record(w, "draft_wall"));
    };
    let Definition::DraftWall(d) = q.definition() else {
        return Err(no_record(w, "draft_wall"));
    };
    w.bool(fu);
    w.bool(fv);
    generator::put(w, &d.generator())?;
    let (range, heights) = (d.range(), d.heights());
    put_all(w, &[range.min(), range.max()])?;
    put_vec(w, d.up().as_vec())?;
    put_all(w, &[d.slope(), heights.min(), heights.max(), d.aim()])?;
    let placed = *d.place() != Affine::IDENTITY;
    w.bool(placed);
    if placed {
        put_place(w, d.place())?;
    }
    Ok(())
}

/// The face [`put_face`] wrote: its definition built, placed, then reversed as the record
/// says. A record whose direction is not unit to the bit, that states the identity as a
/// placement, or that states reversals an earlier choice would also have reached
/// ([`canonical_face`]), is not the writer's (`ReadCause::NonCanonical`).
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let flips = [r.bool()?, r.bool()?];
    let generator = generator::take(r)?;
    let [lo, hi] = take_n::<2, R>(r)?;
    let up = take_vec(r)?;
    let [slope, h0, h1, aim] = take_n::<4, R>(r)?;
    let place = if r.bool()? {
        Some(take_place(r)?)
    } else {
        None
    };
    let refused = face_refused(at);
    let up = unit_vec(up, at, "draft_wall")?;
    let range = face_range(lo, hi, at)?;
    let heights = face_range(h0, h1, at)?;
    let (budget, stop) = r.work();
    let wall =
        DraftWall::from_generator_within(&generator, range, up, slope, heights, aim, budget, stop)
            .map_err(refused)?;
    let mut base = Procedural::new_within(wall, budget, stop).map_err(refused)?;
    if let Some(place) = place {
        if place == Affine::IDENTITY {
            return Err(not_canonical(at, "draft_wall"));
        }
        let (placed, map) = base.transformed(&place).map_err(surface_at(at))?;
        if map != UvMap::IDENTITY {
            return Err(not_canonical(at, "draft_wall"));
        }
        base = placed;
    }
    let chosen = |q: &Procedural| reads_back(q, budget, stop);
    let face = canonical_face(&base, flips, chosen, at, "draft_wall")?;
    // A comparison that ended in between says nothing about the reversals.
    stop.check()
        .map_err(|_| surface_at(at)(SurfaceError::Stopped))?;
    budget
        .charge(0)
        .map_err(|e| surface_at(at)(SurfaceError::Exhausted(e)))?;
    Ok(face)
}
