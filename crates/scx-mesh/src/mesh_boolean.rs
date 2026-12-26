// Written for solidcorex. Apache-2.0.
//! [`mesh_boolean`]: a Boolean of a body with a closed triangle mesh, for tools that come as
//! meshes (a thread's swept groove, an imported part), the body keeping its exact faces (row
//! KC-8; `SolidCraft`'s kernel crate `faceted_boolean`, `crates/kernel/src/polybool.rs`).
//!
//! | `SolidCraft` | here |
//! |---|---|
//! | `welded`: corners at the very same point made one vertex | the caller's [`TriMesh`] (by [`crate::weld`] with [`crate::Weld::Exact`], the same rule) |
//! | `coplanar_groups(tol)`, `group_faces`, `sew_touching_with_sources` | [`faceted`]: a face per run of triangles within the resolution of their seed's plane, accepted by the two-sided proof at `fit` |
//! | `crate::boolean` | [`scx_boolean::boolean`] of the body and the faceted body |
//! | the history over `[a, b]` with the tool's faces put back as triangles (`tool_history`) | [`MeshBoolean`]: the Boolean's changes over the body and the faceted body, and the faceted body's faces with their triangles, so a caller reads a result face back to triangles in one step |
//! | `MAX_TRIANGLES` cap | none: the work is charged to the budget |
//!
//! Deviation (truth over the app's shape): `SolidCraft` joins triangles into one face when their
//! corners lie within `tol` of their neighbours' plane, so a face may stand for triangles up to
//! `tol` off it; here a face joins only triangles coincident with its seed's plane, and `fit` is
//! the bound the faceted body is proved within, never a widening of the faces. A mesh whose
//! near-coplanar triangles `SolidCraft` would merge gives more, smaller faces here, each exact.

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::Brep;
use scx_brep::op::{Cx, Done, Outcome, WarningKind};

use crate::distance::Fit;
use crate::error::MeshError;
use crate::faceted::{FacetedFaces, faceted};
use crate::mesh::TriMesh;

/// The Boolean of a body with a mesh, and the faceted body the mesh stood as.
#[derive(Debug)]
pub struct MeshBoolean {
    /// The Boolean of the body (first operand) and the faceted body (second), its changes over
    /// both.
    pub done: Done<NoItems>,
    /// The faceted body the mesh was made into, the second operand.
    pub tool: Brep,
    /// The faceted body's faces, each with the mesh triangles it stands for.
    pub faces: FacetedFaces,
}

/// `body op mesh`: the closed `mesh` made into its faceted body ([`faceted`] at `fit`), then the
/// Boolean of `body` with it. Needles taken out of the mesh ([`faceted`]) are said in the
/// Boolean's warnings.
///
/// # Errors
///
/// As [`faceted`] (a mesh that is not closed, a fit below the resolution, the proof); the
/// Boolean's refusals and failures as [`MeshError::Boolean`]; a stop or the budget.
pub fn mesh_boolean(
    body: &Brep,
    mesh: &TriMesh,
    op: BooleanOp,
    fit: Fit,
    cx: &mut Cx<'_>,
) -> Result<MeshBoolean, MeshError> {
    let tool = faceted(mesh, fit, cx)?;
    let made = tool.made;
    let mut done = boolean(body, &made.body, op, cx).map_err(MeshError::Boolean)?;
    done.report
        .warnings
        .extend(made.warnings().iter().filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { .. } => Some(*w),
            _ => None,
        }));
    Ok(MeshBoolean {
        done,
        tool: made.body,
        faces: made.faces,
    })
}
