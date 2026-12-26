// Written for solidcorex. Apache-2.0.
//! A single end has cleared its conical land. Where the cylinder has
//! one ruling seam, keep the entire opposite trim in the same chart.
use super::{Brep, EPS, FaceId, FaceSide, Frame, Surface};
use crate::{OffsetDefect, OffsetError};
use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, VertexId, VertexRecord};
use scx_curve::{Circle, Curve};
use scx_num::{extent1d::Extent1d, frame::Sense, math::Affine, vector3d::Point3};
use std::collections::BTreeSet;

pub(super) struct Disk {
    pub wall: FaceId,
    pub cap: FaceId,
    pub bevel: FaceId,
    pub centre: Point3,
}

pub(super) struct Cut {
    end: Disk,
    edges: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
    path: Vec<(EdgeId, Sense)>,
    split: usize,
    ring: Circle,
    at: Point3,
    interval: Extent1d,
    surface: Surface,
}

impl Disk {
    pub(super) fn cut(self, b: &Brep, tick: &mut dyn FnMut() -> Option<()>) -> Option<Cut> {
        let wall = b.face(self.wall)?;
        let cap = b.face(self.cap)?;
        let cone = b.face(self.bevel)?;
        let Surface::Cylinder(c) = wall.surface() else {
            return None;
        };
        let (p, n) = super::outward_plane(cap)?;
        if wall.loops().len() != 1 {
            return None;
        }
        let mut edges = BTreeSet::new();
        let mut vertices = BTreeSet::new();
        for u in cap.uses().chain(cone.uses()) {
            tick()?;
            let edge = u.edge();
            if edge.fins().len() != 2
                || edge
                    .fins()
                    .any(|fin| ![self.cap, self.bevel, self.wall].contains(&fin.face))
            {
                return None;
            }
            edges.insert(edge.id());
            vertices.extend(edge.ends());
        }
        // Read the loop starting with the use that climbs to the old end.
        // A single run of departing edges lies between the two seam uses.
        let mut path = Vec::new();
        let mut first = None;
        for u in wall.uses() {
            tick()?;
            let e = u.edge();
            if !edges.contains(&e.id()) && vertices.contains(&u.end().id()) {
                if first.is_some() || e.fins().len() != 2 || e.fins().any(|f| f.face != self.wall) {
                    return None;
                }
                first = Some(path.len());
            }
            path.push((e.id(), u.sense()));
        }
        path.rotate_left(first?);
        let &(seam, sense) = path.first()?;
        let split = path.iter().skip(1).position(|(e, _)| !edges.contains(e))? + 1;
        let &(down, back) = path.get(split)?;
        if split < 2
            || down != seam
            || back == sense
            || path.iter().skip(split + 1).any(|(e, _)| edges.contains(e))
        {
            return None;
        }
        let edge = b.edge(seam)?;
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            interval,
        } = edge.shape()
        else {
            return None;
        };
        let dir = line.direction();
        if edge.accuracy().is_some() || dir.cross(n).length() > EPS * dir.length() {
            return None;
        }
        let t = (self.centre - line.origin()).dot(n) / dir.dot(n);
        // At last contact the seam may already terminate on the new
        // circle. Intersect its supporting line, retaining the fixed end.
        let interval = if sense == Sense::Forward {
            Extent1d::new(interval.min(), t)?
        } else {
            Extent1d::new(t, interval.max())?
        };
        if interval.length() * dir.length() <= b.resolution().zone().mm() {
            return None;
        }
        let at = line.point(t);
        let frame = Frame::new(self.centre, n, at - self.centre)?;
        let ring = Circle::new(frame, c.radius(), Sense::Forward).ok()?;
        let lift = n * (self.centre - p).dot(n);
        let surface = cap
            .surface()
            .transformed(&Affine::translation(lift))
            .ok()?
            .0;
        Some(Cut {
            end: self,
            edges,
            vertices,
            path,
            split,
            ring,
            at,
            interval,
            surface,
        })
    }
}

impl Cut {
    pub(super) fn apply(self, b: &Brep, cx: &super::Cx<'_>) -> Result<Draft, OffsetError> {
        let Self {
            end,
            edges,
            vertices,
            mut path,
            split,
            ring,
            at,
            interval,
            surface,
        } = self;

        let absent = || OffsetError::Defect(OffsetDefect::Geometry);
        let doc = cx.doc;
        let &(seam, sense) = path.first().ok_or_else(absent)?;
        let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
        let pcurve = |e| OffsetError::Defect(OffsetDefect::Pcurve(e));
        let cap = b.face(end.cap).ok_or_else(absent)?;
        let wall = b.face(end.wall).ok_or_else(absent)?;
        let mut d = b.edit();
        let mut kept = d.kept_uses(end.wall, doc).ok_or_else(absent)?;
        kept.forget(seam);
        let v = d.add_vertex(VertexRecord::new(at)).map_err(table)?;
        let geom = d.edge_mut(seam).ok_or_else(absent)?;
        let [start, finish] = &mut geom.ends;
        if sense == Sense::Forward {
            *finish = v;
        } else {
            *start = v;
        }
        let EdgeShape::Curve { interval: new, .. } = &mut geom.shape else {
            return Err(absent());
        };
        *new = interval;
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(ring),
            interval: Extent1d::new(0., std::f64::consts::TAU).ok_or_else(absent)?,
        };
        let circle = d.add_edge(EdgeGeom::new(shape, [v, v])).map_err(table)?;
        let cap_sense = if cap.shell(FaceSide::Front).region().is_solid() {
            Sense::Reversed
        } else {
            Sense::Forward
        };
        let wall_sense = if wall.shell(FaceSide::Front).region().is_solid() {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        path.splice(1..split, [(circle, wall_sense)]);
        let loops = d
            .exact_loops_kept(wall.surface(), &[path], doc, &mut kept)
            .map_err(pcurve)?;
        d.edit_face(end.wall, |r| r.loops = loops)
            .ok_or_else(absent)?;
        let loops = d
            .exact_loops(&surface, &[vec![(circle, cap_sense)]], doc)
            .map_err(pcurve)?;
        d.edit_face(end.cap, |r| {
            r.surface = surface;
            r.loops = loops;
        })
        .ok_or_else(absent)?;
        d.remove_face(end.bevel).ok_or_else(absent)?;
        for e in edges {
            d.remove_edge(e).ok_or_else(absent)?;
        }
        for v in vertices {
            d.remove_vertex(v).ok_or_else(absent)?;
        }
        Ok(d)
    }
}
