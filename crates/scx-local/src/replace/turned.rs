// Written for solidcorex. Apache-2.0.
//! A tangent wall turned about its round by less than the resolution can tell in depth (row
//! `PF9517`).
//!
//! A plane tangent to a cylinder, turned by a small angle `a`, cuts it no deeper than
//! `r (1 - cos a)`, which goes with the angle's square; the two rulings it cuts it in stand
//! `2 r sin a` apart, which goes with the angle. Below a depth of the resolution the closed form
//! reads one touch midway between them, and at a radius of 4 that is up to 9e-3 off either. As a
//! section that is no farther off the two surfaces than the resolution; as the edge that was asked
//! for it is off its place. So where the wall has turned against the round, the edge gets the two
//! rulings, and the side of the round's axis its face lies on ([`super::beside`]) picks between
//! them, as it does where the cut is deeper.
//!
//! It is the turn that tells, not the depth: a round and a wall that touched and move together keep
//! the touch they had, to whatever accuracy they had it. A wall that crossed the round has no touch
//! to keep: moved until it nearly parts, it ends on the ruling on its face's side. A wall turned
//! and moved out to a true touch has its rulings within the resolution of each other, and keeps
//! the one line. Both are read from the surfaces' own normals at the edge, so a body held as nets
//! is read alike.

use scx_brep::{EdgeId, FaceId};
use scx_curve::{Curve, Line};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_ssi::SsiError;
use scx_ssi::analytic::{Contact, IntersectionCurve};
use scx_surface::Surface;

use super::beside::{beside, touches};
use super::flip::plane;
use super::{SIDES, Work};
use crate::error::LocalError;

/// A round and a plane that meet in rulings.
struct Turn {
    /// A point of the round's new axis, and its direction.
    round: (Point3, Vec3),
    /// A point of the new plane, and its normal.
    wall: (Point3, Vec3),
    /// The round's new radius.
    r: f64,
}

impl Work<'_, '_> {
    /// The two rulings in which the new surfaces of `a` and `b` meet at the edge `e`, where the
    /// closed form's section `pieces` is one touch and the faces, a round and a wall, have turned
    /// against each other or did not touch before. `None` where the touch stands.
    ///
    /// # Errors
    ///
    /// [`ReplaceUnsupported::Section`](super::ReplaceUnsupported::Section) where the wall leans
    /// along the round too, so that the section is not two rulings within the resolution.
    pub(super) fn turned_touch(
        &self,
        e: EdgeId,
        (a, b): (FaceId, FaceId),
        pieces: &[IntersectionCurve],
    ) -> Result<Option<Vec<IntersectionCurve>>, LocalError> {
        let [touch] = pieces else {
            return Ok(None);
        };
        let (Curve::Line(line), Contact::Tangent) = (&touch.curve, touch.contact) else {
            return Ok(None);
        };
        let Some(turn) = [(a, b), (b, a)]
            .into_iter()
            .find_map(|(round, wall)| self.turn(e, round, wall))
        else {
            return Ok(None);
        };
        let Turn { round, wall, r } = turn;
        let ((at, axis), (on, normal)) = (round, wall);
        let square = normal - axis * normal.dot(axis);
        let s = square.length();
        let out = square * (1.0 / s);
        // Across the axis at a point of the line: how far the wall stands from the axis, and half
        // the chord the round leaves on it.
        let hit = |t: f64| {
            let foot = at + axis * (line.point(t) - at).dot(axis);
            let off = (on - foot).dot(normal) / s;
            let half = sqrt((r - off.abs()) * (r + off.abs()).max(0.0));
            (foot, off, half)
        };
        let span = touch.span;
        let (_, off, half) = hit(span.mid());
        if half <= self.tol {
            return Ok(None);
        }
        // The wall may lean along the round by the closed form's own allowance. The two rulings
        // stand for the section only while it stays within the resolution of them.
        let holds = [span.min(), span.max()].into_iter().all(|t| {
            let (_, o, h) = hit(t);
            fmath::hypot(o - off, h - half) <= self.tol
        });
        let (foot, _, _) = hit(0.0);
        let lines: Option<Vec<_>> = [half, -half]
            .into_iter()
            .map(|h| {
                let from = foot + out * off + axis.cross(out) * h;
                let line = Line::new(from, line.direction()).ok()?;
                let curve = Curve::Line(line);
                Some(IntersectionCurve::new(curve, span, Contact::Transversal))
            })
            .collect();
        match lines.filter(|_| holds) {
            Some(lines) => Ok(Some(lines)),
            None => Err(super::section_error(
                e,
                SsiError::Uncertified {
                    at: line.point(span.mid()),
                },
            )),
        }
    }
    /// `round`, a cylinder now, and `wall`, a plane now, that met along `e`. `None` where they
    /// were tangent there and the place the wall touches has not moved round the cylinder by more
    /// than the resolution.
    fn turn(&self, e: EdgeId, round: FaceId, wall: FaceId) -> Option<Turn> {
        let Surface::Cylinder(c) = self.surface(round)? else {
            return None;
        };
        let (on, normal) = plane(self.surface(wall)?)?;
        let was = |f: FaceId| {
            let face = self.body.face(f)?;
            face.surface().normal(beside(face, e)?.0, SIDES)
        };
        let (old, own) = (*was(wall)?, *was(round)?);
        let (r, axis) = (c.radius().mm(), c.frame().z().as_vec());
        let square = |n: Vec3| (n - axis * n.dot(axis)).normalized();
        let turned = r * square(old)?.cross(*square(normal)?).length();
        let touched = touches(r, old.cross(own).length(), self.tol);
        (!touched || turned > self.tol).then_some(Turn {
            round: (c.frame().origin(), axis),
            wall: (on, normal),
            r,
        })
    }
}
