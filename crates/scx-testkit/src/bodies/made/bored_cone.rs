// Written for solidcorex. Apache-2.0.
//! [`bored_cone`]: a cone on a flat floor, bored along its axis up to where the bore meets the
//! cone. One cone, one coaxial cylinder and one plane through the cone's own origin: the body
//! `scx-mass` measures along the cone's axis (PF10322).

use scx_brep::{Brep, Document};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_surface::{Cone, Cylinder, Plane, Surface};

use super::assembly::Assembly;
use super::cylinder::rim;
use super::error::{self, Dimension, MakeError};

/// The cone about `frame`'s z axis from radius `base` at `z = 0`, narrowing to `bore` at
/// `z = height`, less the cylinder of radius `bore`. Its faces in order: the cone, the floor,
/// the bore.
///
/// # Errors
///
/// [`Refusal::Size`](super::Refusal::Size) for a bore, a height, or a base less the bore not above the
/// document's resolution.
pub fn bored_cone(
    frame: &Frame,
    base: Length,
    bore: Length,
    height: Length,
    doc: &Document,
) -> Result<Brep, MakeError> {
    let floor = doc.resolution().zone();
    let r = error::size(Dimension::Radius, bore, floor)?;
    let h = error::size(Dimension::Height, height, floor)?;
    let wide = error::size(Dimension::BaseRadius, base, floor)?;
    error::size(Dimension::BaseRadius, Length::from_mm(wide - r), floor)?;
    let mut asm = Assembly::new(doc)?;
    let (low, b) = asm.circle(*frame, wide)?;
    let (high, t) = asm.circle(rim(frame, h, 1.0)?, r)?;
    let (foot, f) = asm.circle(*frame, r)?;
    let (slant, up) = asm.line(b, t)?;
    let (seam, rise) = asm.line(f, t)?;
    asm.face(
        Surface::Cone(Cone::new(
            *frame,
            Length::from_mm(wide),
            fmath::atan((r - wide) / h),
            Sense::Forward,
        )?),
        &[vec![
            (low, Sense::Forward),
            (slant, up),
            (high, Sense::Reversed),
            (slant, up.reversed()),
        ]],
    )?;
    asm.face(
        Surface::Plane(Plane::new(rim(frame, 0.0, -1.0)?)),
        &[vec![(low, Sense::Reversed)], vec![(foot, Sense::Forward)]],
    )?;
    asm.face(
        Surface::Cylinder(Cylinder::new(*frame, Length::from_mm(r), Sense::Reversed)?),
        &[vec![
            (high, Sense::Forward),
            (seam, rise.reversed()),
            (foot, Sense::Reversed),
            (seam, rise),
        ]],
    )?;
    asm.finish()
}
