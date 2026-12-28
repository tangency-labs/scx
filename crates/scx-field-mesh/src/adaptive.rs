// Written for solidcorex.
//! Bottom-up adaptation of dual cells. A collapse changes every incident
//! triangle, including those spanning an octree boundary.
mod links;
mod preview;
use super::{
    Aabb, Error, Field, Grid, Mesh, MeshError, Settings, Work, embedding::Contact, extract,
};
use links::Complex;
pub use preview::{AdaptivePreview, mesh_adaptive_preview};
use scx_num::{
    budget::{Budget, Stop},
    units::Length,
};

/// Controls for bottom-up dual contouring. The fine sampling resolution
/// remains governed by [`Settings`].
#[derive(Debug, Copy, Clone)]
pub struct Coarsening {
    /// Maximum movement of any original dual vertex.
    pub max_displacement: Length,
    /// Number of ancestor levels allowed for merging, from 1 to 30.
    pub levels: u32,
    /// Minimum cosine between incident triangle normals for a removable
    /// vertex, also applied to each changed face. Must be in (0,1].
    /// A value of 1 additionally requires exact coplanarity.
    pub min_cosine: f64,
    /// Extra interval queries to resolve equal-sign leaves, as in
    /// [`crate::mesh_refined`].
    pub refinement_queries: usize,
}

impl Coarsening {
    fn check(self) -> Result<(), MeshError> {
        let length = self.max_displacement.mm();
        if length.is_finite()
            && length >= 0.
            && (1..=super::MAX_OCTREE_DEPTH).contains(&self.levels)
            && self.min_cosine > 0.
            && self.min_cosine <= 1.
        {
            Ok(())
        } else {
            Err(MeshError::InvalidInput)
        }
    }
}

/// Closed, contact-checked preview and an error bound relative to the
/// original piecewise linear triangulation. No field topology claim.
#[derive(Debug)]
pub struct AdaptiveMesh {
    mesh: Mesh,
    original: usize,
    displacement: Length,
}

impl AdaptiveMesh {
    /// Result with all transitions sharing the same indexed vertices.
    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }
    /// Number of triangles in the fine reference triangulation.
    pub fn original_triangles(&self) -> usize {
        self.original
    }
    /// Upper bound on both directed distances to the fine triangulation.
    pub fn displacement_bound(&self) -> Length {
        self.displacement
    }
    /// Discard the adaptation evidence to edit the mesh.
    pub fn into_mesh(self) -> Mesh {
        self.mesh
    }
}

fn audit(mesh: &Mesh, work: &mut Work) -> Result<(), MeshError> {
    mesh.check_closed(work)?;
    if mesh.contacts(usize::MAX, work)? != Contact::Clear {
        return Err(MeshError::Field(Error::Unknown));
    }
    work.poll()
}

/// Extract the fine dual surface and adapt triangle density within octree
/// ancestors. Keep creases and ambiguous contractions at fine resolution.
/// Both input and output must be closed and free of excess contacts.
/// Unknown or unresolved geometry fails the operation. The operation
/// spends from the same work counter throughout extraction and auditing.
///
/// The resulting bound describes displacement from the fine mesh. Missed
/// field features, domain coverage and shell nesting are separate concerns.
pub fn mesh_adaptive(
    field: &dyn Field,
    domain: Aabb,
    settings: Settings,
    options: Coarsening,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<AdaptiveMesh, MeshError> {
    Ok(adapt(
        field,
        domain,
        settings,
        options,
        false,
        &mut Work::Shared(budget, stop),
    )?
    .0)
}

pub(super) fn adapt(
    field: &dyn Field,
    domain: Aabb,
    settings: Settings,
    options: Coarsening,
    measure: bool,
    work: &mut Work,
) -> Result<(AdaptiveMesh, Option<f64>), MeshError> {
    options.check()?;
    let mut cells = Vec::<Grid>::new();
    let (fine, reverse) = extract(
        field,
        domain,
        settings,
        if measure {
            super::Purpose::Distance
        } else {
            super::Purpose::Preview
        },
        options.refinement_queries,
        work,
        Some(&mut cells),
    )?;
    audit(&fine, work)?;
    let original = fine.triangles.len();
    let mut surface = Complex::new(&fine, cells, options.min_cosine, work)?;
    surface.coarsen(options, None, work)?;
    let (mesh, bound) = surface.finish(fine.visited_cells, work)?;
    audit(&mesh, work)?;
    Ok((
        AdaptiveMesh {
            mesh,
            original,
            displacement: Length::from_mm(bound),
        },
        reverse,
    ))
}

#[cfg(test)]
mod tests;
