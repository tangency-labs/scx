// Written for solidcorex. Apache-2.0.
//! A surface of revolution's record (row `PF1086`): a procedural [`Revolution`] stored as its
//! definition, so it reads back as the same procedural surface, to the bit, and not as a
//! bare net.
//!
//! The record is the reversals that take the face back to the surface its definition builds
//! (as a screw sweep's, the `sweep` module), then the generator (its kind's tag and data),
//! its range in the generator's own parameter, the axis's point and its unit direction.
//! Nothing derived is stored: the profile and the net are built again by
//! [`Revolution::new`] and [`Procedural::new`], each through its own checks, so none can
//! disagree with the definition.
//!
//! Any generator is written (the shared generator record, `generator` module): a spindle
//! torus's outer arc and an ellipse arc revolved (scx-make `revolve`), a STEP revolution of a
//! B-spline profile, and a STEP revolution of a line or conic on no quadric (a skew line's
//! hyperboloid, a tilted circle's or an ellipse's turn; row `PF1509`). Version 6 to 10 records
//! wrote only the NURBS kind, under the same code. A face whose definition, written and built
//! again, would not give the same bits is `WriteCause::NoRecord`: nothing is written that
//! would not read back to the bit.

use scx_surface::{Definition, Procedural, Revolution, Surface};

use crate::error::{ReadError, WriteError};
use crate::generator;
use crate::geom::{
    face_range, face_refused, no_record, put_all, put_point, put_vec, take_n, take_point, take_vec,
    unit_vec,
};
use crate::sweep::{built, canonical_face, first_flip};
use crate::wire::{Sink, Source};

/// A revolution's face: the reversals that take it back to the surface its definition
/// builds, then that definition, as described in the [module](self) docs. A face no
/// reversal takes back (its definition does not build again to the same bits) is
/// `WriteCause::NoRecord`.
pub(crate) fn put_face<S: Sink>(w: &mut S, p: &Procedural) -> Result<(), WriteError> {
    let Some(([fu, fv], q)) = first_flip(p, built) else {
        return Err(no_record(w, "revolution"));
    };
    let Definition::Revolution(r) = q.definition() else {
        return Err(no_record(w, "revolution"));
    };
    w.bool(fu);
    w.bool(fv);
    generator::put(w, &r.generator())?;
    let range = r.range();
    put_all(w, &[range.min(), range.max()])?;
    put_point(w, r.origin())?;
    put_vec(w, r.axis().as_vec())
}

/// The face [`put_face`] wrote: its definition built, then reversed as the record says. A
/// record whose axis is not unit to the bit, or that states reversals an earlier choice would
/// also have reached ([`canonical_face`]), is not the writer's (`ReadCause::NonCanonical`).
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let flips = [r.bool()?, r.bool()?];
    let generator = generator::take(r)?;
    let [lo, hi] = take_n::<2, R>(r)?;
    let origin = take_point(r)?;
    let axis = take_vec(r)?;
    let refused = face_refused(at);
    let axis = unit_vec(axis, at, "revolution")?;
    let range = face_range(lo, hi, at)?;
    let rev = Revolution::from_generator(&generator, range, origin, axis).map_err(refused)?;
    let base = Procedural::new(Definition::Revolution(rev)).map_err(refused)?;
    canonical_face(&base, flips, built, at, "revolution")
}
