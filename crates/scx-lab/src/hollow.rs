// Written for solidcorex. Apache-2.0.
//! Shells and drafts of a body in the case lab, and the faces and edges a point picks
//! (PF7686 to PF7690).
//!
//! - `shell(body, open, wall)` hollows `body` to a wall of `wall` mm inside its faces, the
//!   faces at the points `open` left open (`[]`: a closed void);
//! - `draft(body, faces, frame, deg)` drafts the faces at the points `faces` about their trace
//!   on the frame's `x, y` plane, pulled along its z: a positive angle leans a wall in as it
//!   rises, as SolidCraft's draft signs it, and adds to the lean it has;
//! - `edges_at([[x, y, z], ...])` is the selection of the edges at the points, for a blend;
//! - `outline_at([[x, y, z], ...])` is that of every edge of the outer boundary of the faces at the
//!   points: a rim is named by its face, however short one of its edges is (PF11176).
//!
//! A point picks the face (or edge) nearest it, as a click in SolidCraft does, and must say
//! which it means: it lies within [`REACH`] of it and at least [`settles`]' gap nearer than
//! the next one. Else the pick is refused (`lab_pick_missed`, `lab_pick_undecided`), so a case
//! never edits a face or an edge its script did not mean. Picks are read by one rule on both
//! kernels' bodies: the pin's is opened into scx first.
//!
//! | lab | scx | pin |
//! |---|---|---|
//! | `shell` | `scx_offset::shell`, the wall inward, `Join::Extend` | `solidcore_ops::offset::shell` |
//! | `draft` | `scx_offset::draft_faces` | `solidcore_ops::offset::draft` |
//!
//! These are the calls SolidCraft makes on each kernel.

use rhai::Array;
use scx_bodyq::pick_at;
use scx_brep::{Brep, EdgeId, Entity, EntityKind, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::case::Place;
use crate::sheet::settles;

/// How far from the face or edge it picks a point may lie (mm): the scripts compute their
/// points on it, so only their roundings and a round trip through a file's digits part them.
pub const REACH: f64 = 1e-3;

/// The work one pick may take.
const WORK: u64 = 1 << 24;

/// A shell of an earlier shape.
#[derive(Debug, Clone, PartialEq)]
pub struct Shell {
    /// The body hollowed.
    pub body: usize,
    /// A point on each face left open.
    pub open: Vec<[f64; 3]>,
    /// The wall's thickness, inside the faces.
    pub wall: f64,
}

/// A draft of an earlier shape's faces.
#[derive(Debug, Clone, PartialEq)]
pub struct Draft {
    /// The body drafted.
    pub body: usize,
    /// A point on each face drafted.
    pub faces: Vec<[f64; 3]>,
    /// The neutral plane (its `x, y`) and the pull (its z).
    pub at: Place,
    /// The angle in degrees, positive leaning a wall in as it rises.
    pub angle: f64,
}

/// The entity of kind `want` of `body` that `p` picks (module docs), by its lab refusal's name.
fn at(body: &Brep, p: [f64; 3], want: EntityKind) -> Result<Entity, &'static str> {
    // the window is wide enough to see the next nearest up to the gap that settles a pick
    let rows = pick_at(
        body,
        &[Point3::new(p[0], p[1], p[2])],
        want,
        Length::from_mm(4.0 * REACH),
        &mut Budget::new(WORK),
        &Stop::new(),
    )
    .map_err(|_| "lab_pick_unread")?;
    let near = rows.first().map_or(&[][..], Vec::as_slice);
    match near {
        [a, ..] if a.distance > REACH => Err("lab_pick_missed"),
        [a, b, ..] if !settles(a.distance, b.distance) => Err("lab_pick_undecided"),
        [a, ..] => Ok(a.entity),
        [] => Err("lab_pick_missed"),
    }
}

/// The faces of `body` at `points`, in id order, once each.
///
/// # Errors
///
/// `lab_pick_missed`, `lab_pick_undecided` (module docs) or `lab_pick_unread` where the
/// kernel's pick refuses.
pub fn faces_at(body: &Brep, points: &[[f64; 3]]) -> Result<Vec<FaceId>, &'static str> {
    let mut out = Vec::with_capacity(points.len());
    for &p in points {
        let Entity::Face(f) = at(body, p, EntityKind::Face)? else {
            return Err("lab_pick_unread");
        };
        out.push(f);
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// The edges of `body` at `points`, in id order, once each.
///
/// # Errors
///
/// As [`faces_at`].
pub fn edges_at(body: &Brep, points: &[[f64; 3]]) -> Result<Vec<EdgeId>, &'static str> {
    let mut out = Vec::with_capacity(points.len());
    for &p in points {
        let Entity::Edge(e) = at(body, p, EntityKind::Edge)? else {
            return Err("lab_pick_unread");
        };
        out.push(e);
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// The edges of the outer boundary of each face of `body` at `points`, in id order, once each.
///
/// # Errors
///
/// As [`faces_at`], and `lab_pick_unread` where a face's outer boundary is not told.
pub fn outline_at(body: &Brep, points: &[[f64; 3]]) -> Result<Vec<EdgeId>, &'static str> {
    let mut out = Vec::new();
    for f in faces_at(body, points)? {
        let face = body.face(f).ok_or("lab_pick_unread")?;
        for l in &face.record().loops {
            if l.is_outer(face.surface()).ok_or("lab_pick_unread")? {
                out.extend(l.uses.iter().map(|u| u.edge));
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

/// The points of a script's list.
pub(crate) fn points_of(a: &Array, what: &str) -> Result<Vec<[f64; 3]>, Box<rhai::EvalAltResult>> {
    a.iter().map(|p| crate::script::point3(p, what)).collect()
}
