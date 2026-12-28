// Written for solidcorex.
//! Field-driven display meshes with shared vertices at Boolean intersections.
use super::{Aabb, Budget, Mesh, MeshError, Registry, Settings, Solid, Stop};
use scx_field::{Field, branch, charge};

impl Solid {
    /// Split this solid into scalar supports and clip their zero surfaces
    /// together. Intersections use the same vertex indices on both patches.
    /// Pass a domain with positive clearance on every side. The grid
    /// tolerance controls the sampling scale, not a surface error bound.
    ///
    /// This is an opt-in alternative to [`Self::preview_with_budget`] for
    /// Boolean creases. Expansion, plan node counts and the mesh share the
    /// caller's limits. A support may have a singularity that the original
    /// evaluation did not encounter. Oversized decompositions, coincident
    /// patches and open complexes may fail. No fallback hides a failure.
    ///
    /// **Surfaces can cross.** This call always fits the vertices to the
    /// zero surfaces. Each surface moves by itself, so two walls much
    /// closer than a cell can come to cross where the clipped mesh kept
    /// them apart, and even that one can cross at the scale of its
    /// coordinates' rounding. A caller that needs clearance must check
    /// [`Mesh::unresolved`] and require [`Mesh::self_contact`] to answer
    /// clear. That check can itself be left unresolved, which is no
    /// clearance.
    pub fn preview_creases_with_budget(
        &self,
        registry: &Registry,
        domain: Aabb,
        settings: Settings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Mesh, MeshError> {
        let supports = branch::lower(self.graph(), budget, stop).map_err(MeshError::Field)?;
        let mut plans = Vec::with_capacity(supports.fields.len());
        for graph in supports.fields {
            charge(budget, stop, graph.nodes.len() as u64).map_err(MeshError::Field)?;
            // Resolve exactly the reachable revisions of each lowered graph.
            plans.push(Self(graph).bind(registry).map_err(MeshError::Field)?);
        }
        let fields: Vec<&dyn Field> = plans.iter().map(|plan| plan as &dyn Field).collect();
        scx_field_mesh::branch::fitted_with_budget(
            &fields,
            &supports.program,
            domain,
            settings,
            budget,
            stop,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_field::{Error, Graph, Node};

    const DOMAIN: Aabb = Aabb {
        min: [-1.6; 3],
        max: [1.6; 3],
    };
    const SETTINGS: Settings = Settings {
        tolerance: 0.4,
        max_cells: 10_000,
    };

    #[test]
    fn two_spheres_share_their_cut_after_reopening() -> Result<(), MeshError> {
        let ball = |x| {
            Solid::from_graph(Graph {
                nodes: vec![Node::Sphere {
                    center: [x, 0., 0.],
                    radius: 1.,
                }],
                root: 0,
            })
        };
        let cut = ball(-0.51)
            .and_then(|a| a.difference(ball(0.39)?))
            .map_err(MeshError::Field)?;
        let bytes = cut.graph().to_bytes().map_err(MeshError::Field)?;
        let restored = Solid::reopen(&bytes).map_err(MeshError::Field)?;
        let stop = Stop::new();
        let refs = Registry::new();
        let mut budget = Budget::unlimited();
        let preview =
            restored.preview_creases_with_budget(&refs, DOMAIN, SETTINGS, &mut budget, &stop)?;
        assert!(!preview.triangles.is_empty());
        let mut seam = 0;
        for &[x, y, z] in &preview.vertices {
            if (x + 0.06).abs() < 0.002 {
                let r2 = y * y + z * z;
                if (r2 - 0.7975).abs() < 0.02 {
                    seam += 1;
                }
            }
        }
        assert!(seam > 12);
        let mut short = Budget::new(budget.used() - 1);
        assert!(matches!(
            cut.preview_creases_with_budget(&refs, DOMAIN, SETTINGS, &mut short, &stop),
            Err(MeshError::Field(Error::Limit))
        ));
        stop.set();
        assert!(matches!(
            restored.preview_creases_with_budget(
                &refs,
                DOMAIN,
                SETTINGS,
                &mut Budget::unlimited(),
                &stop
            ),
            Err(MeshError::Field(Error::Cancelled))
        ));
        Ok(())
    }

    #[test]
    fn missing_external_support_is_not_silently_dropped() -> Result<(), MeshError> {
        let s = Solid::from_graph(Graph {
            nodes: vec![Node::External { id: 7, revision: 3 }],
            root: 0,
        })
        .map_err(MeshError::Field)?;
        assert!(matches!(
            s.preview_creases_with_budget(
                &Registry::new(),
                DOMAIN,
                SETTINGS,
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Err(MeshError::Field(Error::Missing))
        ));
        Ok(())
    }
}
