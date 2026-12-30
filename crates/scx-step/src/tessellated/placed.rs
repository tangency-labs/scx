// Written for solidcorex. Apache-2.0.
//! The meshes of a file placed by its product tree, beside the bodies.

use crate::products::{ProductTree, World};
use crate::turned::{Through, Turned};

/// The most meshes the tree places, as many as it places bodies
/// ([`MAX_PLACED`](crate::MAX_PLACED)) and counted apart from them. Past it the rest are left
/// out ([`ImportWarning::MeshesLeftOut`](crate::ImportWarning::MeshesLeftOut)).
pub const MAX_PLACED_MESHES: usize = crate::MAX_PLACED;

/// A mesh listed by the product structure, and where it is.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct PlacedMesh {
    /// The mesh (entity id), one of [`Imported::meshes`](crate::Imported::meshes).
    pub mesh: u64,
    /// The representation that lists it here (entity id).
    pub representation: u64,
    /// The instance whose shape it is part of (index into
    /// [`ProductTree::instances`](crate::ProductTree::instances)), so its part.
    pub instance: usize,
    /// Which representation of that part's shape it is from (index into
    /// [`ProductTree::shapes`](crate::ProductTree::shapes)), which says its name and whether it
    /// is an alternative to the main shape.
    pub shape: usize,
    /// The mapped items it is reached through, outermost first (entity ids), as for a body
    /// ([`PlacedBody::mapped_by`](crate::PlacedBody::mapped_by)).
    pub mapped_by: Vec<u64>,
    /// Where it is.
    pub world: World,
    /// Whether only construction geometry places it here: it is no part of the shape, and is in
    /// [`ProductTree::construction`](crate::ProductTree::construction) too. A sketch that is tied
    /// to the part by a simple relationship of construction geometry places no mesh.
    pub construction: bool,
    /// How far the mapped items may put it from where the file does.
    pub(crate) turned: Turned,
    /// How far the digits of their placements leave open where it is.
    pub(crate) through: Through,
}

impl ProductTree {
    /// The placed meshes of the instance `instance`, in order.
    pub fn meshes_of(&self, instance: usize) -> impl Iterator<Item = &PlacedMesh> {
        self.meshes.iter().filter(move |p| p.instance == instance)
    }

    /// The placements of the mesh `mesh` (entity id), one per use, in order.
    pub fn placements_of_mesh(&self, mesh: u64) -> impl Iterator<Item = &PlacedMesh> {
        self.meshes.iter().filter(move |p| p.mesh == mesh)
    }
}
