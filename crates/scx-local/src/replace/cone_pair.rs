// Written for solidcorex. Apache-2.0.
//! Two cone bands turned together ([`Work::seam_start`](super::Work::seam_start), row
//! `PF10795`): whether a replaced cone shares a complete rim with another that turns with it.
//!
//! Their seam vertex on that rim is common even where the two zero angles differ. If the two
//! frames turn together, each seam keeps its own angle. A band replaced on its own is left to
//! the usual placement, and so is a pair whose new zero angles already meet at the rim. This
//! places a seam and proves nothing of the rim: the vertex, the curves and the loops are met and
//! checked as ever.
//!
//! The answer hangs on the face and the replacement alone, not on the seam, so a plan reads a
//! face's uses once, however many pieces its seam is in.

use std::collections::BTreeMap;

use crate::error::LocalError;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::Vec3;
use scx_surface::{Cone, Surface};

/// The faces decided in one plan, a miss too. Only a finished reading is kept.
#[derive(Default)]
pub(crate) struct ConePairs(BTreeMap<FaceId, bool>);

impl ConePairs {
    /// Whether the cone band `f` turns together with a cone band beyond one of its complete
    /// rims, `new` the replaced faces' surfaces. Its first reading charges a unit for each use
    /// of the face and each fin beyond it, taken or not, and polls `stop` at each.
    ///
    /// # Errors
    ///
    /// [`LocalError::Stopped`], or the spent budget's cause; nothing is kept then.
    pub(crate) fn turned(
        &mut self,
        body: &Brep,
        new: &BTreeMap<FaceId, Surface>,
        f: FaceId,
        tol: f64,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, LocalError> {
        if let Some(&told) = self.0.get(&f) {
            return Ok(told);
        }
        let told = read(body, new, f, tol, (budget, stop))?;
        self.0.insert(f, told);
        Ok(told)
    }
}

/// The reading [`ConePairs::turned`] keeps.
fn read(
    body: &Brep,
    new: &BTreeMap<FaceId, Surface>,
    f: FaceId,
    tol: f64,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<bool, LocalError> {
    let Some(face) = body.face(f) else {
        return Ok(false);
    };
    let Some(own) = same_cone(face.surface(), new.get(&f)) else {
        return Ok(false);
    };
    for u in face.uses() {
        crate::seams::turn(budget, stop)?;
        let e = u.edge();
        let EdgeShape::Curve {
            curve: Curve::Circle(rim),
            ..
        } = e.shape()
        else {
            continue;
        };
        if e.start().id() != e.end().id() {
            continue;
        }
        for fin in e.fins() {
            crate::seams::turn(budget, stop)?;
            if fin.face != f
                && let Some(other) = body
                    .face(fin.face)
                    .and_then(|g| same_cone(g.surface(), new.get(&fin.face)))
                && together(own, other, rim.radius().mm(), tol)
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// A cone's frames before and after, where the new surface is the same cone placed anew.
fn same_cone<'a>(old: &'a Surface, new: Option<&'a Surface>) -> Option<[&'a Frame; 2]> {
    let (Surface::Cone(a), Some(Surface::Cone(b))) = (old, new) else {
        return None;
    };
    let shape = |c: &Cone| (c.sense(), c.radius(), c.half_angle());
    (shape(a) == shape(b)).then_some([a.frame(), b.frame()])
}

/// Whether the axes of two cones stand to each other after as before, told within rounding,
/// and their new zero angles do not meet at a rim of radius `rim`.
fn together([a, b]: [&Frame; 2], [c, d]: [&Frame; 2], rim: f64, tol: f64) -> bool {
    let on = |t: &Frame, v: Vec3| {
        Vec3::new(
            t.x().as_vec().dot(v),
            t.y().as_vec().dot(v),
            t.z().as_vec().dot(v),
        )
    };
    let agrees = |x: Vec3, y: Vec3| (on(a, x) - on(b, y)).length() <= scx_num::certified::gamma(32);
    (b.x().as_vec() - d.x().as_vec()).length() * rim > tol
        && agrees(c.x().as_vec(), d.x().as_vec())
        && agrees(c.z().as_vec(), d.z().as_vec())
}

#[cfg(test)]
#[path = "cone_pair_tests.rs"]
mod tests;
