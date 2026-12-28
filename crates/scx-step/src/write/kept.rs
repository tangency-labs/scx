// Written for solidcorex (docs/research/88-pin-port-inventory.md, PF5146). Apache-2.0.
//! A held chamfer is built and cut as its net. Only the writer substitutes its cone.
//! Decide once per face, before writing the context: the distance to the cone belongs
//! in the file's uncertainty, and a face shared by two solids needs the same proof in both.

use std::collections::BTreeMap;

use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_num::interval::round_up;
use scx_surface::{Cone, Surface};

use super::{Composite, Part, WriteError};

/// A body's cones by face, each with the accuracy of its rim on the cone, in mm.
pub(super) type Cones = BTreeMap<FaceId, (Cone, f64)>;

/// Face ids are local to a body, also in a ply's shapes.
#[derive(Default)]
pub(super) struct Chamfers {
    pub parts: BTreeMap<(usize, usize), Cones>,
    pub plies: BTreeMap<(usize, usize, usize), Cones>,
}

impl Chamfers {
    /// Only the bodies that will be written, including the plies of the retained tables.
    pub fn of(
        parts: &[Part<'_>],
        order: &[usize],
        laminates: &Composite<'_>,
        uncertainty: &mut f64,
        cx: &Cx<'_>,
    ) -> Result<Self, WriteError> {
        let mut kept = Self::default();
        for &i in order {
            if let Some(part) = parts.get(i) {
                for (j, b) in part.bodies.iter().enumerate() {
                    let cones = proved(b.body, uncertainty, cx)?;
                    if !cones.is_empty() {
                        kept.parts.insert((i, j), cones);
                    }
                }
            }
        }
        for (i, ply) in laminates.plies.iter().enumerate() {
            for (j, shape) in ply.shapes.iter().enumerate() {
                for (k, b) in shape.bodies.iter().enumerate() {
                    let cones = proved(b, uncertainty, cx)?;
                    if !cones.is_empty() {
                        kept.plies.insert((i, j, k), cones);
                    }
                }
            }
        }
        Ok(kept)
    }
}

fn proved(b: &Brep, uncertainty: &mut f64, cx: &Cx<'_>) -> Result<Cones, WriteError> {
    let mut cones = Cones::new();
    for face in b.faces() {
        if cx.stop.is_set() {
            return Err(WriteError::Cancelled);
        }
        // The definition alone is not a certificate. `kept_chamfer` proves distance over the
        // face's box and checks that the two natural normals point to the same side.
        let Some((Surface::Cone(cone), gap)) = scx_bodyq::kept_chamfer(face, cx) else {
            continue;
        };
        // The edge curves stay where they were. A missing edge or vertex record already
        // allows the body's resolution. Add the proved shift to this rim alone, then
        // take the worst across faces. A coarse record elsewhere must not grow with it.
        let zone = b.resolution().zone().mm();
        let rim = face
            .rim_accuracy()
            .map_or(zone, |a| a.length().mm().max(zone));
        let accuracy = if gap.mm() > 0.0 {
            round_up(rim + gap.mm())
        } else {
            rim
        };
        if accuracy.is_finite() {
            *uncertainty = uncertainty.max(accuracy);
            cones.insert(face.id(), (cone, accuracy));
        }
    }
    Ok(cones)
}
