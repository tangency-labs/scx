// Written for solidcorex. Apache-2.0.
//! A NURBS, procedural or horn torus tool of [`split`](crate::split) and
//! [`split_faces`](crate::split_faces) as a sheet: one face on the surface over its whole
//! domain, written by scx-brep's iso-line writer ([`scx_brep::iso_face`]) from the surface's
//! exact NURBS image (the surface itself for a NURBS surface; a procedural surface's
//! [`Surface::to_nurbs`] over its domain, in the same uv), the face carrying that image (the
//! pin's `split_body` and `cut_face` take any tool surface as `sheet_on` makes it,
//! `O/split.rs:423`, `:140`, and the pin's procedural surface is its NURBS net). A surface
//! closed in a parameter over its whole domain (a tube, a whole torus) is the seamed sheet
//! the writer makes, its seam one edge used twice, as a cylinder's face is.
//!
//! Unlike a quadric's (the `quadric` module), this sheet is not cut down to the body's box or
//! grown past it: it covers the tool's own domain, as the pin's does, so a tool that ends
//! inside the body does not divide it ([`SplitRefusal::DoesNotDivide`](crate::SplitRefusal))
//! and a cut that ends inside a face stops short. Its front is the side of the surface's
//! normal, as a plane tool's is.

use std::sync::Arc;

use scx_brep::iso_face::{IsoFaceError, box_loops, iso_sheet};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::Budget;
use scx_num::cert::Owed;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_surface::{Definition, Procedural, Surface, SurfaceKind};

use crate::error::{BooleanDefect, BooleanError, BooleanUnsupported};
use crate::split::SplitUnsupported;

/// Whether `by` is a tool [`sheet`] writes: a NURBS or a procedural surface, or a horn torus.
pub(crate) fn takes(by: &Surface) -> bool {
    match by {
        Surface::Nurbs(_) | Surface::Procedural(_) => true,
        Surface::Torus(t) => t.pole().is_some(),
        _ => false,
    }
}

fn unsupported(by: &Surface) -> BooleanError {
    BooleanError::Unsupported(BooleanUnsupported::Split(SplitUnsupported::Surface(
        SurfaceKind::of(by),
    )))
}

/// Whether the procedural surface `p` has no exact NURBS image: its net is a fit of the
/// definition within [`Procedural::bound`](scx_surface::Procedural::bound), and a sheet on it
/// owes [`Owed::FitNetRead`].
pub(crate) fn fitted(p: &Procedural) -> bool {
    matches!(
        p.definition(),
        Definition::Sweep(_)
            | Definition::InVolume(_)
            | Definition::Offset(_)
            | Definition::DraftWall(_)
    )
}

/// What a sheet [`sheet`] writes for `by` owes: [`Owed::FitNetRead`] for a procedural tool
/// written on its fitted net, else nothing.
pub(crate) fn owed(by: &Surface) -> Option<Owed> {
    match by {
        Surface::Procedural(p) if fitted(p) => Some(Owed::FitNetRead),
        _ => None,
    }
}

/// One direction of a domain as a range: a period from its base, or a bounded range.
fn range(d: &ParamDomain) -> Option<Extent1d> {
    match *d {
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        ParamDomain::Bounded(e) => Some(e),
        _ => None,
    }
}

/// The sheet of `by` over its whole domain and its one face, `None` for a surface
/// [`takes`] refuses.
///
/// # Errors
///
/// [`SplitUnsupported::Surface`] (as [`BooleanUnsupported::Split`]) for a domain with no end
/// in a direction, an image that cannot be made, or a boundary that meets itself other than as a whole closed surface's (the iso-line writer's [`IsoFaceError::MeetsItself`]); a
/// defect otherwise.
pub(crate) fn sheet(by: &Surface, doc: Document) -> Result<Option<(Brep, FaceId)>, BooleanError> {
    let nurbs = match by {
        Surface::Nurbs(n) => Arc::clone(n),
        // A horn torus: its exact image over the whole domain (the pin's torus is its net,
        // whose natural box `sheet_on` takes), the pole an iso-line collapsed inside the face.
        Surface::Torus(t) if t.pole().is_some() => {
            let d = by.domain();
            let (Some(u), Some(v)) = (range(&d.u), range(&d.v)) else {
                return Err(unsupported(by));
            };
            let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())
                .ok_or_else(|| unsupported(by))?;
            Arc::new(t.to_nurbs(&over).map_err(|_| unsupported(by))?)
        }
        // A procedural kind whose net is a fit of its definition (a sweep, a surface in a
        // volume, an offset, a draft wall), decided from the kind up front: written on that
        // net over its own box, the domain's base box, as the pin's `cut_face` intersects its
        // procedural tool as its net (PF1455). The net lies within `Procedural::bound` of the
        // definition, so the cuts lie within that bound of the tool, not on it: the caller
        // owes FitNetRead on its result.
        Surface::Procedural(p) if fitted(p) => Arc::clone(p.shared_net()),
        Surface::Procedural(_) => {
            let d = by.domain();
            let (Some(u), Some(v)) = (range(&d.u), range(&d.v)) else {
                return Err(unsupported(by));
            };
            let over = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max())
                .ok_or_else(|| unsupported(by))?;
            Arc::new(by.to_nurbs(&over).map_err(|_| unsupported(by))?)
        }
        _ => return Ok(None),
    };
    let loops = box_loops(&nurbs.domain()).map_err(|_| unsupported(by))?;
    // The face carries the image itself, decided from the tool's kind up front: a NURBS
    // tool is its own image, and a procedural one is written on its exact image in the same
    // uv, as the pin's procedural surface is its net (its boolean runs on the net). The
    // geometry is the same; the walls are NURBS faces, whose pcurves the fitter writes.
    let on = Surface::Nurbs(Arc::clone(&nurbs));
    // a box has no oblique side, so nothing is charged
    match iso_sheet(&on, &nurbs, loops, true, &mut Budget::unlimited(), doc) {
        Ok(made) => Ok(Some(made)),
        Err(IsoFaceError::UvBox { .. } | IsoFaceError::MeetsItself) => Err(unsupported(by)),
        Err(_) => Err(BooleanError::Defect(BooleanDefect::Draft)),
    }
}
