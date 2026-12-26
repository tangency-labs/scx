// Written for solidcorex. Apache-2.0.
//! A revisioned triangle field in millimetres, for exactly represented mesh geometry.
//!
//! The mesh itself defines the solid. A display tessellation cannot substitute for
//! its original curved surface in a clearance proof. Only a single embedded outward
//! shell is accepted. Concave shapes and through-holes are allowed.
//!
//! Validation has a separate caller-supplied contact-pair limit. Every subsequent
//! point, normal or enclosure query charges the caller's shared budget. Small
//! shells use a direct scan. Larger shells charge each tested node and item box.

use crate::{NativeSolid, Registry, Solid, point};
use scx_field::{Aabb, Error, Graph, Interval, Node, Vec3};
use scx_field_mesh::Mesh;
use scx_mesh::{ShellIndex, ShellSample, TriMesh};
use scx_num::{
    budget::{Budget, Stop},
    extent3d::Extent3d,
    interval::Ivl,
    vector3d::{Point3, Vec3 as Vector},
};

/// Static bound for the shell audit and index build.
pub const MAX_TRIANGLES: usize = 65_536;

/// Immutable, validated snapshot of an indexed triangle shell.
pub struct TriangleSolid {
    mesh: ShellIndex,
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
        Ok(Self {
            mesh: ShellIndex::new(mesh.clone()).map_err(|e| crate::kernel_error(e.kind()))?,
            max_width_mm,
        })
    }

    fn query(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<ShellSample, Error> {
        point(p)?;
        self.mesh
            .sample_shell(Point3::from_array(p), budget, stop)
            .map_err(|e| crate::kernel_error(e.kind()))?
            .ok_or(Error::Unknown)
    }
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
        self.query(p, budget, stop)?
            .normal
            .filter(|v| v.to_array().iter().all(|x| x.hi - x.lo <= 1e-10))
            .and_then(|v| v.map(Ivl::mid).normalized())
            .map(|v| Vector::from(v).to_array())
            .ok_or(Error::Unknown)
    }

    fn distance_range_with(
        &self,
        b: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Interval, Error> {
        b.validate()?;
        let [min, max] = b.corners();
        let cell = Extent3d::from_corners(min, max).ok_or(Error::Invalid)?;
        let mid = [
            min.x.midpoint(max.x),
            min.y.midpoint(max.y),
            min.z.midpoint(max.z),
        ];
        let d = self.query(mid, budget, stop)?.signed;
        // Signed distance to this closed solid is 1-Lipschitz.
        let radius = cell.radius_upper(Point3::from_array(mid));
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
