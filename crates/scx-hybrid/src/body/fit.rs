// Written for solidcorex. Apache-2.0.
//! Measured reconstruction, deliberately separate from native replay.
use super::{BodyError, check};
use scx_brep::{
    Document,
    op::{PlainCx, Warning},
};
use scx_check::Proved;
use scx_field::{Aabb, Error, charge};
use scx_field_mesh::{BoundedMesh, Mesh};
use scx_mesh::{FaceSource, Fit, Form, Proof, TriMesh};
use scx_num::{
    budget::{Budget, Stop},
    units::Length,
    vector3d::Point3,
};

/// Reconstruction of a particular triangle set. There is no field error bound here.
#[derive(Debug)]
pub struct PreviewBody {
    /// Closed and outward under the manifold contact policy.
    pub checked: Proved,
    /// Recognition result. Inspect this even for small deviations, since
    /// reconstruction can fall back to a faceted body.
    pub form: Form,
    /// Source triangle assignments in face order.
    pub faces: Vec<FaceSource>,
    /// Reconstruction warnings, including features removed below resolution.
    pub warnings: Vec<Warning>,
    /// Proven two-sided distance bound between body boundary and triangles.
    pub deviation: Length,
}

/// Reconstruct a single outward shell. Require a two-sided mesh fit and the
/// kernel's manifold contract. Welding only identifies identical coordinates.
/// The input may be an edited preview. Its distance to a field is unknown.
pub fn fit_preview(
    mesh: &Mesh,
    fit: Fit,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<PreviewBody, BodyError> {
    charge(budget, stop, 0)?;
    if mesh.triangles.len() > scx_mesh::MAX_TRIANGLES
        || mesh.vertices.len() > 3 * scx_mesh::MAX_TRIANGLES
    {
        return Err(Error::Limit.into());
    }
    if !fit.deviation.mm().is_finite() || fit.deviation.mm() < doc.resolution().zone().mm() {
        return Err(Error::Invalid.into());
    }
    let shells = mesh
        .shell_orientations_with_budget(budget, stop)
        .map_err(BodyError::Preview)?;
    if !matches!(shells.as_slice(), [shell] if shell.outward) {
        return Err(Error::Unsupported.into());
    }
    let mut soup = Vec::with_capacity(mesh.triangles.len());
    for &tri in &mesh.triangles {
        charge(budget, stop, 1)?;
        // All indices were checked by the shell audit above.
        let [Some(a), Some(b), Some(c)] = tri.map(|id| mesh.vertices.get(id as usize).copied())
        else {
            return Err(Error::Defect.into());
        };
        soup.push([a, b, c].map(Point3::from));
    }
    let import = |e| BodyError::Mesh(Box::new(e));
    let indexed = TriMesh::weld_closed_exact(&soup, budget, stop).map_err(import)?;
    charge(budget, stop, 0)?;
    let mut plain = PlainCx::with_budget(budget.remaining());
    let made =
        scx_mesh::reconstruct_with_budget(&indexed, fit, &mut plain.cx_stopping(doc, stop), budget)
            .map_err(import)?;
    let Proof::Proven { deviation, .. } = made.proof else {
        return Err(BodyError::Fit(made.proof));
    };
    if !deviation.mm().is_finite() || deviation.mm() > fit.deviation.mm() {
        return Err(Error::Unknown.into());
    }
    Ok(PreviewBody {
        checked: check(&made.body, *doc, budget, stop)?,
        form: made.form,
        faces: made.faces,
        warnings: made.warnings,
        deviation,
    })
}

/// Triangle inequality applied to one immutable extraction and its fitted body.
/// These bounds inherit the assumptions of [`BoundedMesh`]. They cannot
/// establish feature preservation or topological equivalence.
#[derive(Debug)]
pub struct BoundedBody {
    /// Reconstruction evidence.
    pub fitted: PreviewBody,
    /// The extraction box. The field-to-body bound covers only this domain.
    pub domain: Aabb,
    /// Distance from any point on the boundary to the full zero set.
    pub body_to_surface: Length,
    /// Distance from any zero inside the extraction box to the boundary.
    pub surface_to_body: Length,
}

/// Request a total allowance for both directed distances. Reserve the larger
/// extraction bound first, then fit against the remaining allowance. Refuse
/// if it cannot cover the document resolution. A loose extraction may fail
/// this test even when the actual geometry happens to be close.
pub fn fit_bounded(
    source: &BoundedMesh,
    total: Length,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BoundedBody, BodyError> {
    charge(budget, stop, 0)?;
    if !total.mm().is_finite() || total.mm() <= 0. {
        return Err(Error::Invalid.into());
    }
    let forward = source.mesh_to_surface_bound();
    let reverse = source.surface_to_mesh_bound();
    let available = (total.mm() - forward.max(reverse)).next_down();
    if available < doc.resolution().zone().mm() {
        return Err(Error::Unknown.into());
    }
    let fitted = fit_preview(
        source.mesh(),
        Fit {
            deviation: Length::from_mm(available),
        },
        doc,
        budget,
        stop,
    )?;
    let add = |d: f64| {
        let sum = (d + fitted.deviation.mm()).next_up();
        if sum.is_finite() && sum <= total.mm() {
            Ok(Length::from_mm(sum))
        } else {
            Err(Error::Unknown)
        }
    };
    Ok(BoundedBody {
        domain: source.domain(),
        body_to_surface: add(forward)?,
        surface_to_body: add(reverse)?,
        fitted,
    })
}
