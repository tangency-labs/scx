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
//! [`WriteCause::NoRecord`]: nothing is written that would not read back to the bit.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::vector3d::UnitVec3;
use scx_surface::{
    Definition, DraftWall, Procedural, ProceduralError, Surface, SurfaceError, UvMap,
};

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::generator::{self, put_vec, take_vec};
use crate::geom::{put_all, surface_at, take_n};
use crate::offset::{put_place, take_place};
use crate::sweep::{FLIPS, flipped};
use crate::wire::{Sink, Source};

fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), WriteCause::NoRecord { record })
}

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
/// reversal takes back is [`WriteCause::NoRecord`].
pub(crate) fn put_face<S: Sink>(w: &mut S, p: &Procedural) -> Result<(), WriteError> {
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let base = FLIPS.iter().find_map(|&f| {
        Some((f, flipped(p, f, false))).filter(|(_, q)| reads_back(q, budget, stop))
    });
    let Some(([fu, fv], q)) = base else {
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
/// placement, or that states reversals an earlier choice of [`FLIPS`] would also have
/// reached, is not the writer's ([`ReadCause::NonCanonical`]).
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
    let refused = |e: SurfaceError| surface_at(at)(e);
    let procedural = |e: ProceduralError| refused(SurfaceError::Procedural(e));
    let not_canonical = || {
        ReadError::new(
            at,
            ReadCause::NonCanonical {
                record: "draft_wall",
            },
        )
    };
    let up = UnitVec3::checked(up).ok_or_else(not_canonical)?;
    let range = Extent1d::new(lo, hi)
        .ok_or_else(|| procedural(ProceduralError::Range { min: lo, max: hi }))?;
    let heights = Extent1d::new(h0, h1)
        .ok_or_else(|| procedural(ProceduralError::Range { min: h0, max: h1 }))?;
    let (budget, stop) = r.work();
    let wall =
        DraftWall::from_generator_within(&generator, range, up, slope, heights, aim, budget, stop)
            .map_err(procedural)?;
    let mut base = Procedural::new_within(wall, budget, stop).map_err(procedural)?;
    if let Some(place) = place {
        if place == Affine::IDENTITY {
            return Err(not_canonical());
        }
        let (placed, map) = base.transformed(&place).map_err(refused)?;
        if map != UvMap::IDENTITY {
            return Err(not_canonical());
        }
        base = placed;
    }
    let p = flipped(&base, flips, true);
    for &f in FLIPS.iter().take_while(|&&f| f != flips) {
        if reads_back(&flipped(&p, f, false), budget, stop) {
            return Err(not_canonical());
        }
        // (one that ended in between says nothing about the reversals)
        stop.check().map_err(|_| refused(SurfaceError::Stopped))?;
        budget
            .charge(0)
            .map_err(|e| refused(SurfaceError::Exhausted(e)))?;
    }
    Ok(Surface::Procedural(Arc::new(p)))
}
