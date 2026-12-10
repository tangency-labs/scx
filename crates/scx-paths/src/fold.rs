// Written for solidcorex. Apache-2.0.
//! A sweep that folds through itself, kept for a cut that removes the fold (PF2591 (a)).
//!
//! A profile square to the path that reaches past a bend's centre of curvature makes walls
//! that stop and fold back on the side towards the bend (module `bend`).
//! [`crate::sweep_point_path`] refuses such a path up front (`Refusal::TightArc`, PF1091).
//! The pin does not: its curve sweep skins the stations whatever the bend, and its boolean
//! (`solidcore_ops::boolean`'s `after_boolean`) then runs `shrink_folded_faces` on the result
//! (#26959): each B-spline face whose control net doubles back (the surface check's test 5)
//! is shrunk to the part of its surface its trim curves use. A cut whose fold lies outside
//! the body it cuts (in a hole, in open space) keeps only the wall's unfolded side, and the
//! shrunk surface no longer folds; a join keeps the fold, and the check refuses it (SolidCraft
//! adds "folds through itself").
//!
//! Here the fold is asked for, and marked: [`crate::sweep_point_path_with`] under
//! [`SweepFold::Allow`] builds the folded skin and lists each tight piece as a [`Fold`] on
//! [`crate::PathSwept::folds`]. [`combine_folded`] is the one way to use a marked sweep:
//! only a subtract takes it, the result's folding faces are shrunk as the pin shrinks them,
//! and a fold that survives is [`PathSweepCause::Folds`]. Any other operation with a marked
//! sweep is that refusal too. A sweep with no folds combines by the plain boolean, so an
//! unmarked operand takes the same route, at the same cost, as before.
//!
//! The pin shrinks every boolean result; here only the results of [`combine_folded`] with a
//! marked sweep (ruled 12-09 coordinator, for review): no other operand can carry a fold,
//! since every other route refuses one up front.

use std::sync::Arc;

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId, Operand};
use scx_make::Made;
use scx_num::extent2d::Extent2d;
use scx_num::math::EFF_ZERO_PARAM;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Flaw, Surface, nurbs_health};

use crate::path_sweep::{PathSweepCause, PathSwept};

/// What a sweep does with a piece of path that bends tighter than the profile reaches.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum SweepFold {
    /// Refuse it (`Refusal::TightArc`): the walls would fold through themselves.
    #[default]
    Refuse,
    /// Build the folded skin and mark each tight piece ([`crate::PathSwept::folds`]), for
    /// [`combine_folded`] to cut with.
    Allow,
}

/// A piece of path that bends tighter than the profile reaches: the swept walls fold
/// through themselves on the side towards its centre of curvature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fold {
    /// The path segment.
    pub piece: usize,
    /// Its least radius of curvature (mm): an arc's radius, a free-form span's least
    /// radius met.
    pub radius: f64,
    /// How far the profile reaches from the path (mm), more than `radius` within the zone.
    pub reach: f64,
    /// The path's point at the tightest bend (an arc's start).
    pub at: Point3,
    /// The unit direction from `at` towards the centre of curvature, the side the walls
    /// fold on; `None` where the bend has no direction (a straight point).
    pub toward: Option<Vec3>,
}

/// The pin's snap of a shrunk face's domain onto its surface's: an end within this part of
/// the new domain's diagonal of the surface's end is the surface's end (`face::p1::
/// shrink_geometry`, "snapping to the surface domain within a thousandth of the new domain's
/// diagonal").
const SNAP: f64 = 1e-3;

/// `body` combined by `op` with the sweep `tool` (module docs): the plain boolean when `tool`
/// has no folds; for a marked sweep, a subtract whose result's folding faces are shrunk to
/// their trim curves.
///
/// # Errors
///
/// [`PathSweepCause::Folds`] (the tool's first fold) for a marked sweep and an operation
/// other than a subtract, or a fold that survives the shrink; [`PathSweepCause::Boolean`]
/// for the boolean's own failure; [`PathSweepCause::Shrink`] where a face's surface cannot
/// be cut to its trim curves.
pub fn combine_folded(
    body: &Brep,
    tool: &Made<PathSwept>,
    op: BooleanOp,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, PathSweepCause> {
    let done = boolean(body, &tool.body, op, cx).map_err(PathSweepCause::Boolean);
    let Some(&first) = tool.faces.folds.first() else {
        return done;
    };
    if op != BooleanOp::Subtract {
        return Err(PathSweepCause::Folds(first));
    }
    let done = done?;
    let (shrunk, still) = shrink_folded_faces(&done.body, cx)?;
    if !still.is_empty() {
        return Err(PathSweepCause::Folds(first));
    }
    let Some((body, changes)) = shrunk else {
        return Ok(done);
    };
    let changes = done.changes.then(changes, &body, |o: Operand| o);
    Ok(Done::new(body, changes, done.report))
}

/// A shrunk body and its changes.
type Shrunk = (Brep, scx_brep::Changes);

/// The faces of `body` whose NURBS surface folds (the surface check's test 5,
/// [`Flaw::Folds`]) each with its surface cut to the box of its trim curves, keeping its
/// parameters, so the face's points, pcurves and edges do not move (the pin's
/// `shrink_folded_faces`). The shrunk body and its changes, `None` when no face folds; and
/// the faces whose shrunk surface still folds.
fn shrink_folded_faces(
    body: &Brep,
    cx: &mut Cx<'_>,
) -> Result<(Option<Shrunk>, Vec<FaceId>), PathSweepCause> {
    let mut cuts = Vec::new();
    let mut still = Vec::new();
    for face in body.faces() {
        let Surface::Nurbs(n) = face.surface() else {
            continue;
        };
        if !folds(n) {
            continue;
        }
        let window = face
            .uv_extent()
            .and_then(|uv| snapped(uv, n))
            .ok_or_else(|| PathSweepCause::Shrink(face.id()))?;
        let cut = n
            .restrict(&window)
            .map_err(|_| PathSweepCause::Shrink(face.id()))?;
        if folds(&cut) {
            still.push(face.id());
        }
        cuts.push((face.id(), cut));
    }
    if cuts.is_empty() {
        return Ok((None, still));
    }
    let mut draft = body.edit();
    for (id, cut) in cuts {
        let face = draft.face_mut(id).ok_or(PathSweepCause::Shrink(id))?;
        face.surface = Surface::Nurbs(Arc::new(cut));
    }
    let done = draft.finish(cx.doc).map_err(|_| PathSweepCause::Station)?;
    Ok((Some(done), still))
}

/// Whether the surface's net doubles back, as the check's surface health reads it.
fn folds(n: &NurbsSurface<3>) -> bool {
    nurbs_health(n).flaws.contains(&Flaw::Folds)
}

/// The face's uv extent `uv` within the surface `n`'s domain, each end within [`SNAP`] of
/// the extent's diagonal of the domain's end taken as that end, and then each end within
/// rounding of a knot (`EFF_ZERO_PARAM * (1 + |t|)`) taken as the knot: the pin's
/// `TrimOptions::snap_roundoff_to_knots` (tangency-labs/solidcore#472), so a trim curve
/// ending a few ulps past a knot cuts no sliver span, whose one-sided tangents the check
/// reads as a crease. The pin's default shrink moves such an end away from the knot
/// instead, leaving a wider sliver; the snap is the more correct of its two rules. `None`
/// when nothing is left.
fn snapped(uv: Extent2d, n: &NurbsSurface<3>) -> Option<Extent2d> {
    let domain = n.domain();
    let snap = SNAP * Vec2::new(uv.x_max() - uv.x_min(), uv.y_max() - uv.y_min()).length();
    let end = |t: f64, axis: ParamAxis, lo: f64, hi: f64| {
        let t = if t - lo <= snap {
            lo
        } else if hi - t <= snap {
            hi
        } else {
            t
        };
        let zero = EFF_ZERO_PARAM * (1.0 + t.abs());
        n.knot_vector(axis)
            .knots()
            .iter()
            .copied()
            .find(|k| (k - t).abs() <= zero)
            .unwrap_or(t)
    };
    let (u0, u1) = (domain.x_min(), domain.x_max());
    let (v0, v1) = (domain.y_min(), domain.y_max());
    Extent2d::from_bounds(
        end(uv.x_min().max(u0), ParamAxis::U, u0, u1),
        end(uv.y_min().max(v0), ParamAxis::V, v0, v1),
        end(uv.x_max().min(u1), ParamAxis::U, u0, u1),
        end(uv.y_max().min(v1), ParamAxis::V, v0, v1),
    )
}
