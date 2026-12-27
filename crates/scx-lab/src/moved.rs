// Written for solidcorex. Apache-2.0.
//! Copies of shapes mirrored, moved and scaled, a profile swept along a screw, and several
//! bodies shown side by side (PF9590: the later stages of the CAD acid tests).
//!
//! - `mirrored(shape, point, normal)`: a copy mirrored in the plane through `point` square to
//!   `normal`.
//! - `moved(shape, by)`: a copy moved by the vector `by`.
//! - `scaled(shape, point, factor)`: a copy scaled about `point` by the same factor each way.
//! - `screw(frame, profile, pitch, turns)`: the profile in the frame's `x, z` half plane, its
//!   points `[distance from the axis, height along it]`, turned right-handed about the frame's
//!   `z` while it rises `pitch` a turn: a thread's groove.
//! - `bodies([a, b, ...])`: the shapes as one result, each a body of its own. Nothing is joined, so
//!   two of them may touch (the halves of a split). Every body is checked by itself; the volume
//!   and the counts are the totals, so a script expects each body's own beside them.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `mirrored`, `moved`, `scaled` | `Draft::transform` of a copy | `Body::transform` of a copy, the same matrix |
//! | `screw(...)` | `scx_paths::sweep_helix` | `solidcore_ops::sweep::screw_sweep`, its walls within 1e-5 |
//! | `bodies(...)` | `scx_brep::compound` | the records joined by the pin's own `part::compound` |

use scx_brep::op::Cx;
use scx_brep::{Brep, IdMap};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{Caused, Helix};
use scx_planar::Region;

use crate::revolved::Revolved;
use crate::run::NotMade;

/// How a copy is placed (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum How {
    /// Mirrored in the plane through `point` square to `normal`.
    Mirrored {
        /// A point of the plane.
        point: [f64; 3],
        /// Its normal, any length but zero.
        normal: [f64; 3],
    },
    /// Moved by a vector (mm).
    Shifted {
        /// The vector.
        by: [f64; 3],
    },
    /// Scaled about `point`.
    Scaled {
        /// The point that stays.
        point: [f64; 3],
        /// The factor, above 0.
        factor: f64,
    },
}

/// A copy of a shape placed elsewhere (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Moved {
    /// The shape's node.
    pub body: usize,
    /// Where its copy stands.
    pub how: How,
}

impl Moved {
    /// The placing as a map. `None` for a mirror plane with no normal or a factor of nothing.
    #[must_use]
    pub fn map(&self) -> Option<Affine> {
        let at = |[x, y, z]: [f64; 3]| Point3::new(x, y, z);
        let along = |[x, y, z]: [f64; 3]| Vec3::new(x, y, z);
        match self.how {
            How::Mirrored { point, normal } => Affine::reflection(at(point), along(normal)).ok(),
            How::Shifted { by } => Some(Affine::translation(along(by))),
            How::Scaled { point, factor } => Affine::uniform_scaling(at(point), factor).ok(),
        }
    }
}

fn refused(node: usize, name: &str) -> NotMade {
    NotMade {
        node,
        kind: "refused".to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    }
}

/// `body` placed by `m` on scx, every id kept. A failure is node `node`'s.
///
/// # Errors
///
/// `lab_move_degenerate` for a placing that is no map, `lab_move_refused` where the kernel
/// refuses it.
pub fn moved(body: &Brep, m: &Moved, node: usize, cx: &Cx<'_>) -> Result<Brep, NotMade> {
    let map = m
        .map()
        .ok_or_else(|| refused(node, "lab_move_degenerate"))?;
    let mut draft = body.edit();
    draft
        .transform(&map, cx.doc)
        .map_err(|_| refused(node, "lab_move_refused"))?;
    draft
        .finish(cx.doc)
        .map(|(b, _)| b)
        .map_err(|_| refused(node, "lab_move_refused"))
}

/// A profile swept along a screw (module docs).
#[derive(Debug, Clone, PartialEq)]
pub struct Threaded {
    /// The frame and the profile, as a turned solid has them.
    pub section: Revolved,
    /// The rise a turn (mm).
    pub pitch: f64,
    /// The turns.
    pub turns: f64,
}

/// `t` built on scx. A failure is node `node`'s, by the kernel's name.
///
/// # Errors
///
/// `lab_frame_degenerate`, `lab_profile_degenerate`, and the region's and the sweep's errors.
pub fn screw(t: &Threaded, node: usize, cx: &mut Cx<'_>) -> Result<Brep, NotMade> {
    let f = t
        .section
        .frame()
        .ok_or_else(|| refused(node, "lab_frame_degenerate"))?;
    let segments = t
        .section
        .profile
        .segments()
        .ok_or_else(|| refused(node, "lab_profile_degenerate"))?;
    let named = |kind: &str, name: &str| NotMade {
        node,
        kind: kind.to_string(),
        name: name.to_string(),
        entities: Vec::new(),
    };
    let region = Region::new(segments, Vec::new(), cx.doc.resolution())
        .map_err(|e| named(e.kind().name(), e.name()))?;
    let helix = Helix {
        pitch: t.pitch,
        turns: t.turns,
        law: &[],
    };
    scx_paths::sweep_helix(&region, &f, f.origin(), f.y().as_vec(), &helix, cx)
        .map(|m| m.body)
        .map_err(|e| named(e.kind().name(), e.name()))
}

/// The bodies `parts` as one, and where each one's entities went. A failure is node `node`'s.
///
/// # Errors
///
/// `lab_bodies_refused` where they cannot be held together.
pub fn bodies(parts: &[&Brep], node: usize, cx: &Cx<'_>) -> Result<(Brep, Vec<IdMap>), NotMade> {
    scx_brep::compound(parts, cx.doc).map_err(|_| refused(node, "lab_bodies_refused"))
}
