// Written for solidcorex. Apache-2.0.
//! The side of a round's edge on which a tangent wall, moved in, meets the round (row `PF7800`,
//! solidcore #37586).
//!
//! A plane tangent to a cylinder or a cone along a ruling, moved in parallel to itself, meets it
//! again on both sides of that ruling: in two rulings of a cylinder, in the two arms of a
//! parabola on a cone (a rolling ball round whose radius grows evenly along its edge). The round
//! stands on one side only, so its wall runs on to that one, whichever crossing is nearer the
//! old corner. On a cylinder cut square the two are as near as each other. On a cone they are
//! not: the section across it is an ellipse, and the wall's end moves along the ruling too.
//!
//! A plane that crosses the round there meets it in a second ruling already, and runs on from its
//! own: such a cut keeps the ordinary order. The two are told apart by how far apart those rulings
//! are, never by how long they are.

use scx_brep::{EdgeShape, FaceId, UseGeom, VertexId};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::flip::plane;
use super::{SIDES, Work};

impl Work<'_, '_> {
    /// For each ruling at the vertex `v` between a cylinder or cone that keeps its surface and a
    /// plane tangent to it there, moved parallel to itself: the direction into the round's
    /// face, square to the ruling.
    pub(super) fn round_sides(&self, v: VertexId) -> Vec<Vec3> {
        let Some(vx) = self.body.vertex(v) else {
            return Vec::new();
        };
        vx.edges()
            .filter_map(|e| {
                let fins: Vec<FaceId> = e.fins().map(|fin| fin.face).collect();
                let &[a, b] = fins.as_slice() else {
                    return None;
                };
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let ends = curve
                    .as_line()
                    .map(|l| [interval.min(), interval.max()].map(|t| l.point(t)))?;
                [(a, b), (b, a)]
                    .into_iter()
                    .find_map(|(round, wall)| self.round_side(round, wall, (e.id(), ends)))
            })
            .collect()
    }

    /// [`Self::round_sides`] for one ruling between its `ends`.
    fn round_side(
        &self,
        round: FaceId,
        wall: FaceId,
        (edge, ends): (scx_brep::EdgeId, [Point3; 2]),
    ) -> Option<Vec3> {
        let after = self.new.get(&wall).and_then(plane)?.1.normalized()?;
        let before = plane(self.body.face(wall)?.surface())?.1.normalized()?;
        if self.new.contains_key(&round) || !super::same_direction(*before, *after) {
            return None;
        }
        let face = self.body.face(round)?;
        let s = face.surface();
        // the radius of the section across the ruling, a cone's at its wide end
        let bend = match s {
            Surface::Cylinder(c) => c.radius().mm(),
            Surface::Cone(c) => {
                let (o, axis) = (c.frame().origin(), c.frame().z().as_vec());
                let off = ends.map(|p| (p - o).cross(axis).length());
                off[0].max(off[1]) / fmath::cos(c.half_angle())
            }
            _ => return None,
        };
        let u = face.uses().find(|u| u.edge().id() == edge)?;
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        // The face is on the left of a forward use, seen from the surface's front.
        let along = curve.jet::<1>(interval.mid(), Approach::Above).d[0];
        let left = u.sense().sign();
        let j = s.jet::<1>(curve.point(interval.mid()), SIDES);
        let into = (j.get(1, 0)? * -along.y + j.get(0, 1)? * along.x) * left;
        let along = (ends[1] - ends[0]).normalized()?;
        let into = (into - *along * into.dot(*along)).normalized()?;
        // Tangent there: the plane holds the direction round the round. One that turns from it by
        // `a` meets the section again `2 bend sin a` on; half of that is what
        // [`super::continues_circle_cut`] holds to the same tolerance.
        (into.dot(*before).abs() * bend <= self.tol).then_some(*into)
    }
}
