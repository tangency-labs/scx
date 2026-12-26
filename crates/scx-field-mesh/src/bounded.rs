// Written for solidcorex.
//! Coverage evidence tied to a single extraction.
use super::{
    Aabb, Coarsening, Error, Field, Mesh, MeshError, Settings, Work, adaptive::adapt, extract, sub,
};
use scx_field::Metric;
use scx_num::budget::{Budget, Stop};

/// Immutable preview with conditional distance bounds in millimetres.
/// These describe the field at extraction time, independent of later edits.
#[derive(Debug)]
pub struct BoundedMesh {
    mesh: Mesh,
    domain: Aabb,
    forward: f64,
    reverse: f64,
}

impl BoundedMesh {
    /// Original closed domain used for the surface-to-mesh bound.
    pub fn domain(&self) -> Aabb {
        self.domain
    }
    /// Audited triangle data.
    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }
    /// Drop the bounds to obtain an editable mesh.
    pub fn into_mesh(self) -> Mesh {
        self.mesh
    }
    /// Maximum distance from any triangle point to the full zero set, rounded up.
    pub fn mesh_to_surface_bound(&self) -> f64 {
        self.forward
    }
    /// Upper bound on distance from the zero set inside the domain to the mesh.
    pub fn surface_to_mesh_bound(&self) -> f64 {
        self.reverse
    }
}

/// Extract a fresh, closed preview and bound both directed distances.
/// Requires a stable exact signed-distance field, conservative query intervals
/// and IEEE binary64 with gradual underflow. The maximum bounds Hausdorff
/// distance only if the domain contains the entire zero set. No topological
/// equivalence or absence of self-intersections follows from small distances.
///
/// Empty, unresolved and nonmanifold previews yield `Error::Unknown`.
pub fn mesh_with_bounds(
    field: &dyn Field,
    domain: Aabb,
    settings: Settings,
) -> Result<BoundedMesh, MeshError> {
    coverage(field, domain, settings, &mut Work::Legacy)
}

/// As [`mesh_with_bounds`], sharing one budget and stop flag across
/// extraction, the manifold audit and the directed distance bounds.
pub fn mesh_with_bounds_and_budget(
    field: &dyn Field,
    domain: Aabb,
    settings: Settings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BoundedMesh, MeshError> {
    coverage(field, domain, settings, &mut Work::Shared(budget, stop))
}

/// Coarsen a signed-distance preview and enclose both directed distances.
/// The forward bound uses the final triangles. The reverse bound adds
/// the displacement allowance to the fine leaf coverage bound with an
/// outward rounding step. The same assumptions as [`mesh_with_bounds`]
/// apply. Cancellation or exhaustion anywhere aborts the operation.
pub fn mesh_adaptive_with_bounds(
    field: &dyn Field,
    domain: Aabb,
    settings: Settings,
    options: Coarsening,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BoundedMesh, MeshError> {
    let mut work = Work::Shared(budget, stop);
    work.poll()?;
    if field.metric() != Metric::SignedDistance {
        return Err(MeshError::Field(Error::Unsupported));
    }
    let (preview, diagonal) = adapt(field, domain, settings, options, true, &mut work)?;
    let reverse =
        (diagonal.ok_or(MeshError::Precision)? + preview.displacement_bound().mm()).next_up();
    if !reverse.is_finite() {
        return Err(MeshError::Precision);
    }
    let mesh = preview.into_mesh();
    let forward = mesh.distance_bound(field, &mut work)?;
    Ok(BoundedMesh {
        mesh,
        domain,
        forward,
        reverse,
    })
}

fn coverage(
    field: &dyn Field,
    domain: Aabb,
    settings: Settings,
    work: &mut Work,
) -> Result<BoundedMesh, MeshError> {
    work.poll()?;
    if field.metric() != Metric::SignedDistance {
        return Err(MeshError::Field(Error::Unsupported));
    }
    let (mesh, reverse) = extract(
        field,
        domain,
        settings,
        super::Purpose::Distance,
        0,
        work,
        None,
    )?;
    // The link audit requires a nonempty triangle fan at *every* vertex.
    // With no unresolved leaves, every unpruned leaf contributed one such
    // vertex inside its own box. Any zero there is within one leaf diagonal.
    mesh.check_closed(work)?;
    let forward = mesh.distance_bound(field, work)?;
    Ok(BoundedMesh {
        mesh,
        domain,
        forward,
        reverse: reverse.ok_or(MeshError::Precision)?,
    })
}

// Monotone upper endpoints. Scaling keeps squared lengths in range even
// when world-space lengths would overflow or underflow on squaring.
pub(super) fn diagonal(b: Aabb) -> Result<f64, MeshError> {
    let widths = sub(b.max, b.min).map(f64::next_up);
    let scale = widths.into_iter().fold(0.0_f64, f64::max);
    let mut sum = 0.0_f64;
    for width in widths {
        let x = (width / scale).next_up();
        sum = (sum + (x * x).next_up()).next_up();
    }
    let d = (scale * sum.sqrt().next_up()).next_up();
    if d.is_finite() {
        Ok(d)
    } else {
        Err(MeshError::Precision)
    }
}
