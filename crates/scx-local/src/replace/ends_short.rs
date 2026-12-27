// Written for solidcorex. Apache-2.0.
//! An unchanged edge that a moved face leaves behind (row `PF8710`).
//!
//! An edge of a curved face that stays ends on the moved face, and its new end is where it
//! crosses the new surface. Where that surface cuts into the edge, the crossing is on the
//! edge's own run, and comes before any on the curve past it. Where a plane moves parallel to
//! itself off the end instead, the edge runs on to it, and a crossing on the run is another
//! place: a coil's edge comes round to the plane of its own end once more in each turn, an arc of
//! more than half a turn once on its far side. Read as the end, that crossing took a whole turn
//! off the coil, the body clean.
//!
//! Only planes moved parallel to themselves are read, the two recorded normals the same numbers or
//! each other's negatives: there any point of the new plane tells the side of the edge's end, past
//! the rounding of its distance. Of a plane turned by a few roundings a far point does not: over
//! 2^34 mm a turn of 2^-47 is 1.2e-4 mm. On a curved wall the nearest point to the old end can lie
//! on the other side of the old normal than the wall went (a cylinder of radius 5 about (3, -4)
//! put about (4, 4), over the x axis from 0: the cut is at 1, on the run). There, and at a
//! plane turned, the run keeps its precedence.
//!
//! An inward shell's cavity comes out through the opened faces, the only ones it keeps, and its
//! walls cut their edges back however the ends stand: a chamfer in the valley between a ball and
//! a tube, its wall moved in below the valley, opens the tube down to where the two meet again on
//! the tube's far side. There the run keeps its precedence.

use scx_brep::{EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::flip::plane;
use super::{SQUARE, Work};

/// How the crossings on an unchanged edge's run stand to those past it.
#[derive(Clone, Copy)]
pub(super) enum OnRun<'r> {
    /// The end of the line enters or leaves the old cylinder.
    /// Two crossings follow the line's parameter order.
    Chord { run: &'r Extent1d, start: bool },
    /// They come first.
    First(&'r Extent1d),
    /// None of them is the edge's end.
    Never(&'r Extent1d),
}

impl Work<'_, '_> {
    /// On a line meeting a cylinder twice, the ends keep their order
    /// until the chord collapses. If both ends are on this face their
    /// order is known. A second cut can split the wall into separate
    /// faces, one of which stays put. Then read the old crossing from
    /// the sign of the derivative of squared distance to the axis:
    /// the lesser root enters the cylinder and the greater leaves it.
    /// Keep the usual preference at a grazing or uncertain crossing.
    pub(super) fn chord_start(
        &self,
        e: EdgeId,
        v: VertexId,
        f: FaceId,
        to: &Surface,
    ) -> Option<bool> {
        if self.inverts || !self.new.contains_key(&f) || !matches!(to, Surface::Cylinder(_)) {
            return None;
        }
        let Surface::Cylinder(wall) = self.body.face(f)?.surface() else {
            return None;
        };
        let edge = self.body.edge(e)?;
        let [a, b] = edge.ends();
        let other = match (a == v, b == v) {
            (true, false) => b,
            (false, true) => a,
            _ => return None,
        };
        if self
            .body
            .vertex(other)?
            .edges()
            .any(|edge| edge.fins().any(|fin| fin.face == f))
        {
            return Some(a == v);
        }
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return None;
        };
        let line = curve.as_line()?;
        let frame = wall.frame();
        let z = frame.z().as_vec();
        let vertex = self.body.vertex(v)?;
        let d = vertex.point() - frame.origin();
        let speed = line.direction().normalized()?.as_vec().cross(z);
        let slope = d.cross(z).dot(speed);
        let sure = self.tol
            + vertex.accuracy().map_or(0.0, |r| r.acc.length().mm())
            + edge.accuracy().map_or(0.0, |r| r.acc.length().mm())
            + 8.0 * f64::EPSILON * d.length();
        (slope.abs() > sure.max(SQUARE * wall.radius().mm())).then_some(slope < 0.0)
    }

    /// Whether the unchanged edge `e` must run on past its end `v` to meet `to`, the plane that
    /// `f`'s moves to, parallel to itself: `v` is on the side of `to` that the edge is on, by more
    /// than the tolerance. The edge's side is the one it leaves the old plane to. `false` for any
    /// other surface or move, where the edge leaves along the plane or has `v` at both ends, and in
    /// an inward shell that opens faces (module docs).
    pub(super) fn ends_short(&self, e: EdgeId, v: VertexId, f: FaceId, to: &Surface) -> bool {
        if self.inverts || !self.new.contains_key(&f) {
            return false;
        }
        let body = self.body;
        let (Some(edge), Some(face), Some(vertex)) = (body.edge(e), body.face(f), body.vertex(v))
        else {
            return false;
        };
        let (Some((_, n)), Some((at, m))) = (plane(face.surface()), plane(to)) else {
            return false;
        };
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return false;
        };
        let (t, side, way) = match edge.ends().map(|x| x == v) {
            [true, false] => (interval.min(), Approach::Above, 1.0),
            [false, true] => (interval.max(), Approach::Below, -1.0),
            _ => return false,
        };
        let Some(leaves) = (curve.jet::<1>(t, side).d[0] * way).normalized() else {
            return false;
        };
        let lean = leaves.as_vec().dot(n);
        let to_plane = at - vertex.point();
        let moved = to_plane.dot(n);
        let sure = self.tol + 8.0 * f64::EPSILON * to_plane.length();
        (m == n || m == -n) && lean.abs() > SQUARE && moved.abs() > sure && moved * lean < 0.0
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::collections::BTreeMap;

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath::powi;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};

    use super::super::reach_extent_tests::beside_open;

    /// Review 1284I: a rod's seam, its top at z = 0, and the top put on a plane. The answer is the
    /// plane's, whatever point and sense it is recorded with: turned by 2^-47, a point 2^34 mm away
    /// stands 2^-14 above the top and the plane at the rod 2^-14 below it.
    #[test]
    fn the_side_is_the_planes_whatever_point_it_is_recorded_from() {
        let foot = Frame::new(Point3::new(0.0, 0.0, -4.0), Vec3::Z, Vec3::X).unwrap();
        let [r, h] = [0.1, 4.0].map(Length::from_mm);
        let rod = scx_make::cylinder(&foot, r, h, &mut PlainCx::new().cx(&Document::default()));
        let rod = rod.unwrap().body;
        let v = rod.vertices().find(|x| x.point().z.abs() < 1e-9);
        let v = v.unwrap().id();
        let seam = rod.edges().find(|e| {
            let ends = e.ends();
            ends[0] != ends[1] && ends.contains(&v)
        });
        let seam = seam.unwrap().id();
        let end = rod.faces().find(|f| match f.surface() {
            Surface::Plane(p) => p.frame().origin().z.abs() < 1e-9,
            _ => false,
        });
        let end = end.unwrap().id();
        let (far, turn, up) = (powi(2.0, 34), powi(2.0, -47), powi(2.0, -14));
        let turned = Vec3::new(turn, 0.0, 1.0);
        let cases = [
            (turned, Point3::new(-far, 0.0, up), false),
            (turned, Point3::new(0.0, 0.0, -up), false),
            (Vec3::Z, Point3::new(-far, 0.0, 1.0), true),
            (Vec3::Z, Point3::new(0.0, 0.0, 1.0), true),
            (Vec3::Z, Point3::new(-far, 0.0, -1.0), false),
            (Vec3::Z, Point3::new(0.0, 0.0, -1.0), false),
        ];
        for (n, at, short) in cases {
            for n in [n, -n] {
                let to = Surface::Plane(Plane::new(Frame::new(at, n, Vec3::Y).unwrap()));
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let new = BTreeMap::from([(end, to.clone())]);
                let work = beside_open(&rod, new, end, &mut budget, &stop);
                assert_eq!(work.ends_short(seam, v, end, &to), short, "{n:?} {at:?}");
            }
        }
    }
}
