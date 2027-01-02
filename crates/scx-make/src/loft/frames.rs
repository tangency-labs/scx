// Written for solidcorex. Apache-2.0.
// After solidcore at 08ddd4cd09: `solidcore-sweep/src/sweep/loft_end_frames.rs`
// (`EndAt`, `EndFrame`, `loft_end_frames`, `nearest_on_end`, `end_frame`) and
// `solidcore-ops/src/sweep.rs` (`loft_end_frames`, `loft_sheet_end_frames`, `end_frames`).
// Upstream record (verbatim from the first): The frames a loft's end leaves act on: what the
// loft with no end condition does at a point of an end section (its leaving direction and
// speed, the section's tangent, its plane's normal towards the loft and its outward normal),
// read off the free skin the leaves are measured against, for an application to draw them.
// Changes: the skin is the one the leaves condition (`leave::left`'s today), read as one
// surface, not face by face; the point is found on the end section's curve, which is the
// skin's end row; the plane and winding are the leave's own (`AngleFrame::of_end`), so a frame
// and a leave cannot read an end two ways. The pin's `EndAt` is a `SectionPoint`. Errors are
// typed.
//! The frames a loft's end leaves act on ([`Leave`](super::Leave), task `PF123`): what the loft
//! with no end condition does at a point of an end section, for an application to draw its end
//! handles ([`loft_end_frames`], [`loft_sheet_end_frames`]).
//!
//! The skin read is the one a leave conditions, through the same matched sections at the same
//! parameters. The given point is found on the end section's curve (the skin's end row) by the
//! pin's search ([`nearest_on_curve`]) and must lie on it within [`ON_END`] (relative to its
//! size); the frame is the skin's exact first partials there.

use core::ops::Range;

use scx_brep::op::Cx;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_nurbs::{Approach, CompatibleCurves};
use scx_nurbs_surface::NurbsSurface;

use super::build::{Loft, LoftEnd, Plan};
use super::connect::SectionPoint;
use super::error::{End, LoftError, LoftRefusal};
use super::leave::{AngleFrame, across};
use super::points::{nearest_on_curve, side};
use super::rules::LoftRules;
use super::section::{Holds, Section, Way};
use super::sheet::free_sheet_of;
use crate::PatchSide;
use crate::error::MakeError;

/// How far (mm, or relative to the point's size beyond 1000 mm) a point given at an end may lie
/// from the loft's end: the pin's `MODEL_TOL`, or 1e-9 of the point's distance from the origin.
pub const ON_END: f64 = 1.0e-7;

/// What a loft with no end condition does at a point of an end section: what a
/// [`Leave`](super::Leave) turns and scales there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EndFrame {
    /// The point, on the skin.
    pub foot: Point3,
    /// The direction the skin leaves the section in, into the loft: its derivative across the
    /// section, reversed at the last section, where the derivative points out.
    pub leaving: UnitVec3,
    /// The derivative's length, per the whole parameter range across the sections.
    pub speed: f64,
    /// The section's tangent there, along the skin's parameter along the section.
    pub tangent: UnitVec3,
    /// The section plane's normal towards the loft (the side the skin leaves to, summed over the
    /// section's control points); `None` where an angle is refused there: the section not in a
    /// plane ([`LoftRefusal::LeaveOffPlane`]) or the skin leaving along it
    /// ([`LoftRefusal::LeaveTurnedFlat`]).
    pub normal: Option<UnitVec3>,
    /// The section's outward normal in its plane there (from its winding about `normal` when it
    /// closes, `tangent × normal` when open); `None` with `normal`.
    pub outward: Option<UnitVec3>,
}

/// The frames at `at` (`at[0]` on the first section, `at[1]` on the last) of the loft through
/// `sections` with `how`'s connectors and no end condition: the skin [`loft`](super::loft)'s
/// leaves are measured against.
///
/// # Errors
///
/// [`LoftRefusal::TooFewSections`]; [`LoftRefusal::PointOffSection`] for a point whose segment
/// is not there, whose fraction is not in `[0, 1]`, or that is not on the loft's end within
/// [`ON_END`]; [`LoftRefusal::EndNoDerivative`]; those of the loft's matching and skin.
pub fn loft_end_frames(
    sections: &[Section],
    how: &Loft,
    at: [SectionPoint; 2],
    cx: &mut Cx<'_>,
) -> Result<[EndFrame; 2], MakeError> {
    how.rules.check()?;
    let last = last_of(sections.len())?;
    let foot = |k: usize, p: SectionPoint| -> Result<Point3, LoftError> {
        let off = || LoftError::Refused(LoftRefusal::PointOffSection { section: k });
        let s = sections.get(k).ok_or_else(off)?;
        let seg = s.segments.get(p.segment).ok_or_else(off)?;
        if !(0.0..=1.0).contains(&p.fraction) {
            return Err(off());
        }
        let q = seg.point_at(p.fraction);
        Ok(s.frame.origin() + *s.frame.x() * q.x + *s.frame.y() * q.y)
    };
    let feet = [foot(0, at[0])?, foot(last, at[1])?];
    let to = Holds {
        unguided: false,
        apex: None,
        connectors: &how.connectors,
        corners: &[],
        motions: &[],
        rails: &[],
        way: Way::Step,
        within: 0.0,
        piecewise: false,
        uncapped: false,
        // the wall the leaves turn, made again where the loft's is
        again: how.rules.leave_from_free && how.folds.iter().all(Range::is_empty),
        rules: how.rules,
    };
    let mut budget = cx.budget();
    let plan = Plan::build(
        sections,
        [LoftEnd::Free; 2],
        to,
        *cx.doc,
        &mut budget,
        cx.stop,
    );
    cx.scratch.note_charged(budget.used());
    let plan = plan?;
    plan.owe(cx);
    Ok(frames(
        &plan.curves,
        &plan.v,
        &plan.plain.surface,
        feet,
        last,
    )?)
}

/// [`loft_end_frames`] for the sheet [`loft_sheet`](super::loft_sheet) through `sections` at
/// `degree` measures its leaves against: `at[k].segment` is a curve of the end section and
/// `at[k].fraction` the fraction of its parameter interval.
///
/// # Errors
///
/// As [`loft_end_frames`], and those of [`loft_sheet`](super::loft_sheet) for the sections and
/// the degree.
pub fn loft_sheet_end_frames(
    sections: &[Vec<PatchSide>],
    degree: usize,
    at: [SectionPoint; 2],
    cx: &mut Cx<'_>,
) -> Result<[EndFrame; 2], MakeError> {
    loft_sheet_end_frames_by(sections, degree, at, LoftRules::as_saved(), cx)
}

/// [`loft_sheet_end_frames`] of the sheet [`loft_sheet_by`](super::loft_sheet_by) makes by the
/// same `rules`.
///
/// # Errors
///
/// As [`loft_sheet_end_frames`].
pub fn loft_sheet_end_frames_by(
    sections: &[Vec<PatchSide>],
    degree: usize,
    at: [SectionPoint; 2],
    rules: LoftRules,
    cx: &mut Cx<'_>,
) -> Result<[EndFrame; 2], MakeError> {
    rules.check()?;
    let last = last_of(sections.len())?;
    let (free, feet) = free_sheet_of(sections, degree, [(0, at[0]), (last, at[1])], rules, cx)?;
    Ok(frames(
        &free.wires,
        &free.v,
        &free.made.surface,
        feet,
        last,
    )?)
}

/// The last section's index, of at least two.
fn last_of(count: usize) -> Result<usize, LoftError> {
    count
        .checked_sub(1)
        .filter(|l| *l >= 1)
        .ok_or(LoftError::Refused(LoftRefusal::TooFewSections { count }))
}

/// The frames of `skin` (through `wires` at `v`) at its ends nearest `feet`; `last` is the last
/// section's index as given.
fn frames(
    wires: &CompatibleCurves<3>,
    v: &[f64],
    skin: &NurbsSurface<3>,
    feet: [Point3; 2],
    last: usize,
) -> Result<[EndFrame; 2], LoftError> {
    let (Some(&v0), Some(&v1)) = (v.first(), v.last()) else {
        return Err(LoftError::Refused(LoftRefusal::TooFewSections {
            count: v.len(),
        }));
    };
    let range = v1 - v0;
    let rows = wires.count().saturating_sub(1);
    let [first, end] = [
        (End::Start, 0, 0, v0, feet[0]),
        (End::End, rows, last, v1, feet[1]),
    ]
    .map(|(which, row, section, at_v, foot)| {
        frame(wires, skin, which, row, section, at_v, foot, range)
    });
    Ok([first?, end?])
}

/// The frame at end `which` of `skin` (its row `row`, section `section` as given, at `at_v`) at
/// its point nearest `foot`; `range` is the skin's parameter range across the sections.
#[allow(clippy::too_many_arguments)]
fn frame(
    wires: &CompatibleCurves<3>,
    skin: &NurbsSurface<3>,
    which: End,
    row: usize,
    section: usize,
    at_v: f64,
    foot: Point3,
    range: f64,
) -> Result<EndFrame, LoftError> {
    let off = || LoftError::Refused(LoftRefusal::PointOffSection { section });
    let none = || LoftError::Refused(LoftRefusal::EndNoDerivative { end: which });
    let curve = wires.curve(row).ok_or_else(off)?;
    let (u, gap) = nearest_on_curve(&curve, foot).ok_or_else(off)?;
    if gap.is_nan() || gap > ON_END.max(1e-9 * foot.to_vec().length()) {
        return Err(off());
    }
    let (v_side, sign) = match which {
        End::Start => (Approach::Above, 1.0),
        End::End => (Approach::Below, -1.0),
    };
    let jet = skin.jet::<1>([u, at_v], [side(&curve, u), v_side])?;
    let (Some(point), Some(along), Some(cross)) = (jet.get(0, 0), jet.get(1, 0), jet.get(0, 1))
    else {
        return Err(none());
    };
    let leaving = scx_num::vector3d::Vec3::from_array(cross) * sign;
    let speed = leaving.length() * range;
    let leaving = leaving.normalized().ok_or_else(none)?;
    let tangent = scx_num::vector3d::Vec3::from_array(along)
        .normalized()
        .ok_or_else(none)?;
    if !speed.is_finite() {
        return Err(none());
    }
    // The plane and winding a leave reads at this end: today's derivative across the section at
    // each control point, into the loft.
    let into: Vec<_> = across(skin, which)
        .ok_or_else(none)?
        .into_iter()
        .map(|d| d.scale(sign))
        .collect();
    let frame = AngleFrame::of_end(&curve, &into).ok().map(|(f, _)| f);
    Ok(EndFrame {
        foot: Point3::from_array(point),
        leaving,
        speed,
        tangent,
        normal: frame.and_then(|f| f.n.normalized()),
        outward: frame.and_then(|f| f.outward(tangent.as_vec()).normalized()),
    })
}
