// Written for solidcorex. Apache-2.0.
//! Whether a mesh as it stands bounds a solid ([`TriMesh::check_bounds_solid`]), with no body
//! made of it.
//!
//! The mesh's shells are its components through shared sides. Which way each one faces is the
//! exact sign of its volume, and which others hold it is by exact winding, both as
//! [`faceted`](crate::faceted()) reads them. One held by none or by two must face out, one held by
//! one or by three in.
//!
//! Units of work charged: one per triangle, one per pair of shells, then those of
//! [`crate::nesting`] for the shells whose boxes meet.

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;

use crate::error::{MeshError, MeshRefusal};
use crate::faceted::{charge, components, neighbours, nested};
use crate::mesh::{TriMesh, TriangleId};
use crate::nesting::{Slack, met_shells};

impl TriMesh {
    /// Whether the mesh bounds a solid: it is closed, every shell of it has a volume, no two cross,
    /// and each faces out or in as it is nested. Shells may touch where it can be told which side
    /// of the other each is on.
    ///
    /// A shell that crosses itself is not looked for.
    ///
    /// # Errors
    ///
    /// - [`MeshRefusal::OpenEdge`], [`MeshRefusal::Empty`], [`MeshRefusal::NoVolume`],
    ///   [`MeshRefusal::InsideOut`]; [`MeshRefusal::ShellsCross`] for any two shells that cross;
    ///   [`MeshRefusal::ShellsMeet`] where it cannot be told which side of another a shell is on.
    /// - [`MeshError::Stopped`] and [`MeshError::Exhausted`].
    pub fn check_bounds_solid(
        &self,
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), MeshError> {
        self.check_closed()?;
        if self.triangles().is_empty() {
            return Err(MeshError::Refused(MeshRefusal::Empty));
        }
        let zone = doc.resolution().zone().mm();
        let near = neighbours(self);
        let parts = components(self, &near, budget, stop)?;
        let shells = parts.members.len();
        charge(budget, shells.saturating_mul(shells))?;
        if shells > 1 {
            let all: Vec<usize> = (0..shells).collect();
            let slack = Slack::of(self, zone);
            let met = met_shells(
                self,
                &near,
                &parts.members,
                [&all, &all],
                slack,
                budget,
                stop,
            )?;
            for (shell, beside) in met.iter().enumerate() {
                if let Some((&other, seen)) = beside.iter().find(|(_, seen)| seen.crosses()) {
                    let least = |s: usize| {
                        let first = parts.members.get(s).and_then(|m| m.first());
                        TriangleId(first.copied().unwrap_or(0))
                    };
                    return Err(MeshError::Refused(MeshRefusal::ShellsCross {
                        cavity: least(shell),
                        solid: least(other),
                        depth: Length::from_mm(seen.depth),
                    }));
                }
            }
        }
        nested(self, &parts, zone, budget, stop).map(|_| ())
    }
}
