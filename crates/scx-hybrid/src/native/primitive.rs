// Written for solidcorex. Apache-2.0.
//! Exact support recognition for a limited family of validated closed solids.
//! No fitting, angular thresholds or inference from tessellation.
use super::{Aabb, Brep, Error, Interval, NativeSolid, Vec3, cylinder_face, outward_plane};
use crate::Cylinder;
use scx_field::{BoxField, Field, Sphere};
use scx_num::{eft::two_sum, fmath::hypot};

pub(super) struct Primitive {
    shape: Shape,
    vertices: Box<[Vec3]>,
    zone: f64,
}

enum Shape {
    Block(BoxField),
    Ball(Sphere),
    Round(Cylinder, usize),
}

fn axis(direction: Vec3) -> Option<usize> {
    match direction.map(f64::abs) {
        [1., 0., 0.] => Some(0),
        [0., 1., 0.] => Some(1),
        [0., 0., 1.] => Some(2),
        _ => None,
    }
}

fn swap(mut p: Vec3, axis: usize) -> Vec3 {
    p.swap(axis, 2);
    p
}

// Reject a floating midpoint or half length that would move either plane.
fn dimensions(low: f64, high: f64) -> Option<(f64, f64)> {
    let mid = low.midpoint(high);
    let half = high - mid;
    (half.is_finite()
        && half > 0.
        && two_sum(mid, half) == (high, 0.)
        && two_sum(mid, -half) == (low, 0.))
        .then_some((mid, half))
}

impl Shape {
    fn recognize(body: &Brep, vertices: &[Vec3]) -> Option<Self> {
        // A closed embedded boundary made of one exact spherical face
        // covers the whole sphere. A proper patch would have a boundary.
        // Require the maker's seam and two collapsed pole layout, with
        // no accuracy record on either the face or its rim.
        if body.faces().len() == 1 {
            let face = body.faces().next()?;
            let scx_surface::Surface::Sphere(s) = face.surface() else {
                return None;
            };
            if body.regions().len() != 2
                || body.shells().len() != 2
                || body.edges().len() != 3
                || vertices.len() != 2
                || face.loops().count() != 1
                || face.uses().count() != 4
                || face.rim_accuracy().is_some()
                || body
                    .edges()
                    .filter(|e| matches!(e.geometry().shape, scx_brep::EdgeShape::Collapsed))
                    .count()
                    != 2
            {
                return None;
            }
            return Some(Self::Ball(Sphere {
                center: s.frame().origin().to_array(),
                radius: s.radius().mm(),
            }));
        }
        // In a bounded, valid solid with only these outward-facing supports,
        // crossing any support outward can only leave material. The six
        // planes (or two planes and the outer wall) thus bound the whole
        // intersection. Refuse split, perforated or approximate layouts.
        if body.regions().len() != 2
            || body.shells().len() != 2
            || body.edges().any(|edge| edge.fins().len() != 2)
            || !matches!(
                (body.faces().len(), body.edges().len(), vertices.len()),
                (6, 12, 8) | (3, 3, 2)
            )
        {
            return None;
        }
        let mut low = [None; 3];
        let mut high = [None; 3];
        let mut wall = None;
        for face in body.faces() {
            if face.loops().count() != 1 || face.rim_accuracy().is_some() {
                return None;
            }
            if let Ok(plane) = outward_plane(body, face.id()) {
                // Each cap must have a single closed rim, and a block has
                // four distinct sides per plane. Counts alone also admit
                // non-canonical seam and pole layouts.
                if body.faces().len() == 3 {
                    let edge = face.uses().next()?.edge();
                    if face.uses().count() != 1 || edge.start().id() != edge.end().id() {
                        return None;
                    }
                } else if face.uses().count() != 4 {
                    return None;
                }
                let n = plane.outward.to_point().to_array();
                let i = axis(n)?;
                let slot = if *n.get(i)? > 0. { &mut high } else { &mut low };
                if slot
                    .get_mut(i)?
                    .replace(*plane.point.to_array().get(i)?)
                    .is_some()
                {
                    return None;
                }
            } else {
                let c = cylinder_face(body, face.id()).ok()?;
                if face.uses().count() != 4 || !c.material_toward_axis || wall.replace(c).is_some()
                {
                    return None;
                }
            }
        }
        let extent = |i| dimensions((*low.get(i)?)?, (*high.get(i)?)?);
        if let Some(c) = wall {
            if body.faces().len() != 3 {
                return None;
            }
            let i = axis(c.axis.to_point().to_array())?;
            let (mid, half) = extent(i)?;
            let mut center = swap(c.axis_point.to_array(), i);
            let [x, y, _] = center;
            let mut ends = [false; 2];
            for &vertex in vertices {
                let [u, v, z] = swap(vertex, i);
                if hypot(u - x, v - y) != c.radius.mm() {
                    return None;
                }
                if z == mid - half {
                    ends[0] = true;
                } else if z == mid + half {
                    ends[1] = true;
                }
            }
            if ends != [true, true] {
                return None;
            }
            center[2] = mid;
            return Some(Self::Round(
                Cylinder::new(center, c.radius.mm(), half).ok()?,
                i,
            ));
        }
        let [(x, a), (y, b), (z, c)] = [extent(0)?, extent(1)?, extent(2)?];
        // A tolerant join can carry the right plane normals while its
        // corners differ. Verify all eight corners before using the box.
        let mut corners = 0_u8;
        for &vertex in vertices {
            let mut index = 0;
            for ((v, l), h) in vertex.into_iter().zip(low).zip(high) {
                index <<= 1;
                if v == h? {
                    index |= 1;
                } else if v != l? {
                    return None;
                }
            }
            corners |= 1 << index;
        }
        if corners != u8::MAX {
            return None;
        }
        Some(Self::Block(BoxField {
            center: [x, y, z],
            half: [a, b, c],
        }))
    }
}

impl Primitive {
    pub(super) fn recognize(body: &Brep) -> Option<Self> {
        // Vertex IDs can be sparse. Walk the slot table only at registration
        // and use the same live coordinates for recognition and queries.
        let live = body.vertices();
        if !matches!(live.len(), 2 | 8) {
            return None;
        }
        let vertices: Box<[_]> = live.map(|v| v.point().to_array()).collect();
        Some(Self {
            shape: Shape::recognize(body, &vertices)?,
            vertices,
            zone: body.resolution().zone().mm(),
        })
    }

    pub(super) fn sample(&self, p: Vec3) -> Result<f64, Error> {
        match &self.shape {
            Shape::Block(b) => b.sample(p),
            Shape::Ball(s) => s.sample(p),
            Shape::Round(c, i) => c.signed_distance(swap(p, *i)),
        }
    }

    // A seam foot can give only an upper estimate from the trim search.
    // Check the numerical witness against an independently computed unique
    // projection. No tolerance-based tie breaking on the medial axis.
    pub(super) fn matches_projection(&self, p: Vec3, foot: Vec3, distance: f64) -> bool {
        let (Ok(d), Ok(n)) = (self.sample(p), self.gradient(p)) else {
            return false;
        };
        d.abs() == distance
            && p.into_iter()
                .zip(n)
                .zip(foot)
                .all(|((x, g), q)| x - d * g == q)
    }

    pub(super) fn gradient(&self, p: Vec3) -> Result<Vec3, Error> {
        match &self.shape {
            Shape::Block(b) => b.gradient(p),
            Shape::Ball(s) => s.gradient(p),
            Shape::Round(c, i) => Ok(swap(c.normal(swap(p, *i))?, *i)),
        }
    }

    pub(super) fn bounds(&self, b: Aabb) -> Result<Interval, Error> {
        let mut range = match &self.shape {
            Shape::Block(source) => source.bounds(b),
            Shape::Ball(s) => s.bounds(b),
            Shape::Round(c, i) => c.distance_range(Aabb {
                min: swap(b.min, *i),
                max: swap(b.max, *i),
            }),
        }?;
        // The kernel tests vertex coincidence along each axis (docs/12,
        // vertex-box-band). A diagonal gap can exceed one zone. Recognised
        // primitives have at most eight vertices and no rim accuracy records.
        let zone = self.zone;
        if self.vertices.iter().any(|&v| {
            b.min
                .into_iter()
                .zip(b.max)
                .zip(v)
                .all(|((lo, hi), x)| lo - x <= zone && x - hi <= zone)
        }) {
            range.lo = range.lo.min(0.);
            range.hi = range.hi.max(0.);
        }
        Ok(range)
    }
}
