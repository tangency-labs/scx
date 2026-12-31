// Written for solidcorex. Apache-2.0.
//! Where a face was made ([`MadeOver`]), kept through a turn of its seam (rows PF12617 and PF12807).
//!
//! The box names a patch of the surface in `u` and `v`, so on the turned surface it must be the
//! same patch's box. A turn moves the start of `u` and nothing else: `v` is kept to the bit. Round
//! the axis the angle moves by the turn, but `u` is not the angle: it runs on rational quarter
//! arcs ([`Arcs`]) and its period is the surface's own (`2 pi r` on a cylinder, 1 on the
//! others). So each end of the box is read as an angle, turned, and read as a `u` again; one shift
//! is right for both ends only where the turn is a whole number of quarters.
//!
//! The turned ends name the patch up to whole periods. The operations that read the box join it to
//! the face's own region, so it takes the copy the region is on: the period between where a point of
//! an edge that did not move is and where its old place turns to.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;

use super::seam_frame;
use crate::draft::Draft;
use crate::id::FaceId;
use crate::record::{EdgeUse, FaceRecord, MadeOver, UseGeom};

/// How far short of its period, as a share of it, a side of a box still is the whole turn: the
/// roundings of its two ends.
const ROUNDED: f64 = 1e-9;

/// How far off its turned place, as a share of the turn, a point may be read that did not move: the
/// gap of a fitted pcurve, and far less than any turn of a seam.
const STAYED: f64 = 1e-3;

/// Writes on `face`, whose surface and pcurves `draft` has turned from those of `was`, the box it was
/// made over on the surface as it is now; none where `was` has none.
pub(super) fn carry(draft: &mut Draft, face: FaceId, was: &FaceRecord) {
    let turned = draft
        .face(face)
        .and_then(|f| turned_box(was, f.record(), face));
    draft.edit_face(face, |r| {
        r.made_over = turned.map(|uv| Arc::new(MadeOver::new(r.surface.clone(), uv)));
    });
}

/// The box `was` was made over, on the surface of `now` (module doc). Both are records of `face`.
// perf: the extent of the face as it was, a search along each of its curved pcurves (milliseconds for a
// traced one), where it keeps no box; else a few points of its pcurves.
fn turned_box(was: &FaceRecord, now: &FaceRecord, face: FaceId) -> Option<Extent2d> {
    let made = was.made_for_pieces()?;
    let period = was.surface.domain().u.period()?;
    let whole = made.x_max() - made.x_min() >= period * (1.0 - ROUNDED);
    if whole && let Some(start) = wraps(now, period) {
        // All round, and so is the face: from the face's own seam.
        return Extent2d::from_bounds(start, made.y_min(), start + period, made.y_max());
    }
    let arcs = Arcs::turn(period);
    let x = seam_frame(&was.surface, face).ok()?.x().as_vec();
    let to = seam_frame(&now.surface, face).ok()?;
    let by = fmath::atan2(x.dot(to.y().as_vec()), x.dot(to.x().as_vec()));
    // The axes turn by `-by`: an angle from the new start is `by` more than from the old.
    let turned = |u: f64| arcs.parameter(arcs.angle(u) + by);
    let stayed = was.loops.iter().flat_map(|l| &l.uses).find_map(|u| {
        let (old, new) = middle(u, now)?;
        let turns = (new - turned(old)) / period;
        let copy = turns.round();
        ((turns - copy).abs() <= STAYED).then_some(copy * period)
    });
    let Some(copy) = stayed else {
        // No edge that stayed: all round the axis is the same patch from any start.
        return whole.then_some(made);
    };
    Extent2d::from_bounds(
        turned(made.x_min()) + copy,
        made.y_min(),
        turned(made.x_max()) + copy,
        made.y_max(),
    )
}

/// The low side of `face`'s region where it runs all round the axis: the `u` of the seam it is cut
/// open along, an edge it uses twice, a period apart. `None` for a face that does not.
fn wraps(face: &FaceRecord, period: f64) -> Option<f64> {
    let mut seen = BTreeMap::new();
    face.loops.iter().flat_map(|l| &l.uses).find_map(|u| {
        let (at, _) = at_middle(u)?;
        let other = seen.insert(u.edge, at)?;
        let apart = (at - other).abs();
        ((apart - period).abs() <= STAYED * period).then_some(at.min(other))
    })
}

/// The `u` of the middle of `u`'s edge, and the interval it is the middle of; `None` for a collapsed one.
fn at_middle(u: &EdgeUse) -> Option<(f64, Extent1d)> {
    match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let t = interval.min() + 0.5 * interval.length();
            Some((curve.point(t).x, *interval))
        }
        UseGeom::Point(_) => None,
    }
}

/// The `u` of the middle of `old`'s edge as `old` has it and as `now` does. `None` for a collapsed edge
/// and for one that `now` uses twice, not at all or over another interval.
fn middle(old: &EdgeUse, now: &FaceRecord) -> Option<(f64, f64)> {
    let mut uses = (now.loops.iter())
        .flat_map(|l| &l.uses)
        .filter(|u| u.edge == old.edge);
    let (Some(new), None) = (uses.next(), uses.next()) else {
        return None;
    };
    let ((a, over), (b, now_over)) = (at_middle(old)?, at_middle(new)?);
    (over == now_over).then_some((a, b))
}
