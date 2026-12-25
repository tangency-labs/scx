// Written for solidcorex. Apache-2.0.
//! A revisioned triangle field in millimetres, for exactly represented mesh geometry.
//!
//! The mesh itself defines the solid. A display tessellation cannot substitute for
//! its original curved surface in a clearance proof. Only a single embedded outward
//! shell is accepted. Concave shapes and through-holes are allowed.
//!
//! Validation has a separate caller-supplied contact-pair limit. Every subsequent
//! point, normal or enclosure query charges one unit per visited triangle to the
//! caller's shared budget. This reference path is linear, with no hidden cache.

use crate::{NativeSolid, Registry, Solid, point};
use scx_field::{Aabb, Error, Graph, Interval, Node, Vec3, charge};
use scx_field_mesh::Mesh;
use scx_mesh::TriMesh;
use scx_num::{
    budget::{Budget, Stop},
    interval::{Ivl, norm3_upper},
    predicates::{orient2d, orient3d},
    vector2d::Point2,
    vector3d::{Point3, Vec3 as Vector},
};
use std::cmp::Ordering::{self, Equal};

/// Static bound for the reference implementation's audit and scan.
pub const MAX_TRIANGLES: usize = 65_536;

/// Immutable, validated snapshot of an indexed triangle shell.
pub struct TriangleSolid {
    faces: Vec<[Point3; 3]>,
    max_width_mm: f64,
}

impl Registry {
    /// Bind a raw mesh revision. An older graph must be explicitly rebound.
    pub fn insert_triangles(
        &mut self,
        id: u64,
        revision: u64,
        mesh: TriangleSolid,
    ) -> Result<Solid, Error> {
        let graph = Solid::from_graph(Graph {
            nodes: vec![Node::External { id, revision }],
            root: 0,
        })?;
        self.insert(id, revision, mesh, 0.)?;
        Ok(graph)
    }
}

impl TriangleSolid {
    /// Check closure, embedding and shell direction before binding. A nonzero
    /// coordinate uncertainty is unsupported. The numerical width limit controls
    /// scalar answers only, never enlarges the mesh and never shrinks an enclosure.
    pub fn metered_only(
        mesh: &TriMesh,
        pair_limit: usize,
        max_width_mm: f64,
    ) -> Result<Self, Error> {
        if !max_width_mm.is_finite() || max_width_mm <= 0. {
            return Err(Error::Invalid);
        }
        if mesh.triangles().len() > MAX_TRIANGLES || mesh.positions().len() > 3 * MAX_TRIANGLES {
            return Err(Error::Limit);
        }
        if mesh.accuracy().mm() != 0. || mesh.check_closed().is_err() || mesh.triangles().is_empty()
        {
            return Err(Error::Unsupported);
        }
        let audit = Mesh {
            vertices: mesh.positions().iter().map(|v| v.to_array()).collect(),
            triangles: mesh
                .triangles()
                .iter()
                .map(|t| t.map(|id| id.index() as u32))
                .collect(),
            ..Mesh::default()
        };
        let shells = audit
            .shell_orientations(pair_limit)
            .map_err(|_| Error::Unknown)?;
        if !matches!(shells.as_slice(), [s] if s.outward) {
            return Err(Error::Unsupported);
        }
        let at = |v: scx_mesh::VertexId| {
            mesh.positions()
                .get(v.index())
                .copied()
                .ok_or(Error::Invalid)
        };
        let mut faces = Vec::with_capacity(audit.triangles.len());
        for &[a, b, c] in mesh.triangles() {
            faces.push([at(a)?, at(b)?, at(c)?]);
        }
        Ok(Self {
            faces,
            max_width_mm,
        })
    }

    fn query(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Query, Error> {
        point(p)?;
        let p = Point3::from_array(p);
        let mut best = Ivl::from(f64::INFINITY);
        let mut normal = None;
        let mut inside = false;
        for &face in &self.faces {
            charge(budget, stop, 1)?;
            let [a, b, c] = face;
            let side = orient3d(a, b, c, p);
            if side == Equal && on_face(face, p) {
                return Ok(Query {
                    signed: Ivl::from(0.),
                    normal: None,
                });
            }
            inside ^= forward_hit(face, p, side);
            let (d, direction) = distance(face, p)?;
            // Only an isolated closest face with a strictly interior foot yields
            // a normal here. Tied triangles even on a planar seam are undecided.
            if d.hi < best.lo {
                normal = direction;
            } else if d.lo <= best.hi {
                normal = None;
            }
            best = minimum(best, d);
        }
        let signed = if inside {
            Ivl::new(-best.hi, -best.lo)
        } else {
            best
        };
        Ok(Query { signed, normal })
    }
}

struct Query {
    signed: Ivl,
    normal: Option<Vec3>,
}

impl NativeSolid for TriangleSolid {
    fn signed_distance(&self, _p: Vec3) -> Result<f64, Error> {
        Err(Error::Refused)
    }
    fn normal(&self, _p: Vec3) -> Result<Vec3, Error> {
        Err(Error::Refused)
    }
    fn distance_range(&self, _cell: Aabb) -> Result<Interval, Error> {
        Err(Error::Refused)
    }

    fn signed_distance_with(
        &self,
        p: Vec3,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, Error> {
        let d = self.query(p, budget, stop)?.signed;
        if !d.is_finite() || (d.hi - d.lo).next_up() > self.max_width_mm {
            return Err(Error::Unknown);
        }
        if d.lo == 0. && d.hi == 0. {
            return Ok(0.);
        }
        if d.lo <= 0. && d.hi >= 0. {
            return Err(Error::Unknown);
        }
        Ok(d.lo.midpoint(d.hi))
    }

    fn normal_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        self.query(p, budget, stop)?.normal.ok_or(Error::Unknown)
    }

    fn distance_range_with(
        &self,
        b: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interval, Error> {
        b.validate()?;
        let [x, y, z] = b.min;
        let [u, v, w] = b.max;
        let axes = [(x, u), (y, v), (z, w)];
        let mid = axes.map(|(lo, hi)| lo.midpoint(hi));
        let d = self.query(mid, budget, stop)?.signed;
        // Signed distance to a closed solid is 1-Lipschitz. Use the actual
        // rounded midpoint and the larger reach on each side of it.
        let radius = norm3_upper(
            axes.map(|(lo, hi)| Ivl::new(lo, hi).sub_ulp(Ivl::from(lo.midpoint(hi))).mag()),
        );
        let range = d.add_ulp(Ivl::new(-radius, radius));
        if !range.is_finite() {
            return Err(Error::Unknown);
        }
        Ok(Interval {
            lo: range.lo,
            hi: range.hi,
        })
    }
}

fn edges<T: Copy>([a, b, c]: [T; 3]) -> [(T, T); 3] {
    [(a, b), (b, c), (c, a)]
}

// Coplanarity already proved. Any nondegenerate projection preserves membership.
fn on_face(face: [Point3; 3], p: Point3) -> bool {
    let projections: [fn(Point3) -> Point2; 3] = [
        |q| Point2::new(q.y, q.z),
        |q| Point2::new(q.z, q.x),
        |q| Point2::new(q.x, q.y),
    ];
    for project in projections {
        let [a, b, c] = face.map(project);
        let winding = orient2d(a, b, c);
        if winding != Equal {
            return edges([a, b, c])
                .iter()
                .all(|&(u, v)| orient2d(u, v, project(p)) != winding.reverse());
        }
    }
    false
}

// Ray +X. Perturb its projected origin to (y+ε, z+ε²), symbolically.
// If an edge function vanishes, its first two coefficients are -Δz, Δy.
// A coplanar off-face point cannot acquire a hit for sufficiently small ε.
// Faces parallel to the ray are missed by that same perturbation.
fn forward_hit(face: [Point3; 3], p: Point3, side: Ordering) -> bool {
    let yz = |q: Point3| Point2::new(q.y, q.z);
    let [a, b, c] = face.map(yz);
    let winding = orient2d(a, b, c);
    if winding == Equal || side != winding {
        return false;
    }
    edges([a, b, c]).iter().all(|&(u, v)| {
        let edge = orient2d(u, v, yz(p))
            .then_with(|| u.y.partial_cmp(&v.y).unwrap_or(Equal))
            .then_with(|| v.x.partial_cmp(&u.x).unwrap_or(Equal));
        edge == winding
    })
}

fn minimum(a: Ivl, b: Ivl) -> Ivl {
    Ivl::new(a.lo.min(b.lo), a.hi.min(b.hi))
}

type Position = Point3<Ivl>;

fn segment(p: Position, a: Position, b: Position) -> Ivl {
    let edge = b - a;
    let h = (p - a).dot(edge) / edge.norm_squared();
    let t = Ivl::new(h.lo.clamp(0., 1.), h.hi.clamp(0., 1.));
    ((p - a) - edge * t).norm()
}

// Interval subtraction starts from the original point coordinates. Widening
// after subtracting in f64 would lose the error in the coordinate difference.
fn distance(face: [Point3; 3], p: Point3) -> Result<(Ivl, Option<Vec3>), Error> {
    let p = p.map(Ivl::from);
    let [a, b, c] = face.map(|q| q.map(Ivl::from));
    let n = (b - a).cross(c - a);
    let side = edges([a, b, c]).map(|(u, v)| (p - u).dot(n.cross(v - u)));
    let edge = edges([a, b, c])
        .into_iter()
        .map(|(u, v)| segment(p, u, v))
        .fold(Ivl::from(f64::INFINITY), minimum);
    let plane = (p - a).dot(n) / n.norm();
    let (d, normal) = if side.iter().any(|s| s.hi < 0.) {
        (edge, None)
    } else if side.iter().all(|s| s.lo > 0.) {
        let normal = n
            .unit()
            .filter(|v| v.to_array().iter().all(|x| x.hi - x.lo <= 1e-10))
            .and_then(|v| v.map(Ivl::mid).normalized())
            .map(|v| Vector::from(v).to_array());
        (Ivl::new(plane.mig(), plane.mag().min(edge.hi)), normal)
    } else {
        (Ivl::new(plane.mig().min(edge.lo), edge.hi), None)
    };
    if !d.is_finite() {
        return Err(Error::Unknown);
    }
    Ok((Ivl::new(d.lo.max(0.), d.hi), normal))
}
