// Written for solidcorex. Apache-2.0.
// After SolidCraft's kernel crate at the pin (303f928276): `surfaces.rs` `faced_by_curves` and
// `faced_at_section`.
// Changes: the faces are judged by `scx_bodyq::faces_against` (the pin's `Query::faces_against`
// without its `accept` length: coincidence is the body's own) and turned by
// `Draft::turn_over` (the pin's `Parts::of` with the turned flags), keeping every face id.
// Errors are typed.
//! The side of a sheet (KC-21): [`face_by_profile`] turns the faces of a sheet swept or lofted
//! from a planar profile so that each faces the side its curve gives it, the curve's direction
//! crossed with the profile plane's normal, as an extruded sheet's walls face. A closed profile's
//! direction is counted counter-clockwise about the normal, so the walls face out of the region
//! it bounds whichever way round it was drawn; an open one's is the way it runs.
//!
//! `scx_offset::thicken` and the sheet blends read a sheet's side from its faces, so the side
//! is part of the result: SolidCraft gives an uncapped revolve and an uncapped loft this side.
//! scx's makers give each wall the side its segment's direction gives it as the profile was
//! drawn (a revolve), or as the loft's sections run (a loft), which differs from it for a
//! profile drawn clockwise or sections given last first.
//!
//! Each segment is sampled at its middle (its parameter's, [`Segment::point_at`]`(0.5)`), and
//! the faces through each sample vote ([`scx_bodyq::faces_against`]); a face no sample lies on
//! keeps its side, and a body with a region besides the outside is left as it is: a solid, and a
//! closed sheet that records its inside, whose up side is the outside whichever way its faces look
//! (row `PF12274`).
//!
//! [`closed_walls_face_out`] is the side of a swept sheet that closes on itself: outward.

use core::fmt;

use scx_brep::Document;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, EdgeUse, FaceId, FaceRecord, FinishCause, ReverseError, UseGeom};
use scx_curve::Curve2;
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Polycurve, Segment};
use scx_surface::Surface;

use crate::error::{Defect, MakeError, Refusal, Unsupported};

/// Why [`face_by_profile`] gave no body.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SideError {
    /// The faces could not be judged.
    Query(scx_bodyq::BodyqError),
    /// A face to turn is not a sheet face, or its edges or pcurves could not follow.
    Turn(ReverseError),
    /// The turned draft is not a body: our bug.
    Finish(FinishCause),
}

impl SideError {
    /// The error's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Query(e) => e.kind(),
            Self::Turn(e) => e.kind(),
            Self::Finish(e) => e.kind(),
        }
    }

    /// A short stable name for the cause.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Query(e) => e.name(),
            Self::Turn(e) => e.name(),
            Self::Finish(_) => "finish",
        }
    }
}

impl fmt::Display for SideError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Query(e) => write!(f, "the sheet's faces could not be judged: {e}"),
            Self::Turn(e) => write!(f, "the sheet's faces could not be turned: {e}"),
            Self::Finish(e) => write!(f, "the turned sheet is not a body: {e}"),
        }
    }
}

impl core::error::Error for SideError {}

/// `body`, a sheet swept or lofted from `profile` drawn in `frame`'s `x, y` plane (where it
/// lies on the sheet: a revolve's frame turned to the revolve's start, see [`turned_about_y`]),
/// with each face turned over where it faces against the side its curves give it, a body with a
/// region besides the outside left as it is ([module](self)). Face ids are kept; a turned face's surface is reversed.
///
/// # Errors
///
/// [`SideError`]: a refusal of the faces' judgement
/// (budget, stop), or a face to turn that is not a sheet face.
pub fn face_by_profile(
    body: &Brep,
    frame: &Frame,
    profile: &Polycurve,
    cx: &mut Cx<'_>,
) -> Result<Brep, SideError> {
    if body.regions().any(|r| !r.is_outside()) {
        return Ok(body.clone());
    }
    let backwards = profile.closed() && profile.signed_area() < 0.0;
    let samples: Vec<(Point3, Vec3)> = profile
        .segments()
        .iter()
        .map(|s| sample(frame, s, backwards))
        .collect();
    let mut budget = cx.budget();
    let against =
        scx_bodyq::faces_against(body, frame.z().as_vec(), &samples, &mut budget, cx.stop)
            .map_err(SideError::Query)?;
    if against.is_empty() {
        return Ok(body.clone());
    }
    let mut draft = body.clone().edit();
    draft.turn_over(cx.doc, &against).map_err(SideError::Turn)?;
    let (turned, _) = draft
        .finish(cx.doc)
        .map_err(|u| SideError::Finish(u.cause))?;
    Ok(turned)
}

/// How many edges are read, or faces turned, between two looks at the caller's stop and budget.
const AT_ONCE: usize = 64;

/// How far a unit plane normal's product with a unit direction may be off, rounding alone.
const CROSSING_ROUNDING: f64 = 1e-12;

/// `body`, the walls a sweep made of `profile` drawn in `plane`, turned over where they close and
/// look into what they enclose (`PF11954`): a sheet closed on itself looks outward as made,
/// whichever way its profile and path run, as the pin's does (its closed walls come out as a
/// solid's skin). Face ids are kept. An open profile's walls, a sheet with a free edge, and a body
/// with a region besides the outside ([module](self)) are left as they are.
///
/// `along` is the unit direction in which the path carries the middle of the profile's area as it
/// leaves `plane`, and an allowance for how far off that direction is. Profile, plane and direction are to be
/// those the walls were made of, all at one place of the path: a profile drawn part way along a
/// bend and carried back to its start crosses another way where it was drawn.
///
/// The side is read from the profile, where the sweep made it, never from the finished faces: a
/// wall's front is on the right of its segment as seen against the way the plane is crossed, and
/// what the closed walls enclose is what the profile's inside sweeps. So the front looks out where
/// the profile's signed area and the normal's product with `along` have one sign, wherever in
/// space the sheet is and whichever segment is first.
///
/// That is so of a simple tube: one whose sections do not run into each other. That no edge is
/// free says the walls close, not that they are such a tube, and nothing is claimed or checked
/// here of walls that cross themselves, fold back, cover themselves twice or branch.
///
/// # Errors
///
/// [`Refusal::ClosedSide`] where the walls close and that sign is not told past the area's rounding and
/// that allowance;
/// [`Unsupported::SideWork`] and [`MakeError::Stopped`] for the caller's budget (a unit for each
/// segment, edge, face and loop read, and for each edge use, pole and pcurve point turned) and
/// stop; [`Defect::Turn`] and [`Defect::Finish`] where the turned sheet is not written.
pub fn closed_walls_face_out(
    body: Brep,
    profile: &Polycurve,
    plane: &Frame,
    along: (Vec3, f64),
    cx: &mut Cx<'_>,
) -> Result<Brep, MakeError> {
    if !profile.closed() {
        return Ok(body);
    }
    let mut budget = cx.budget();
    let mut pay = |work: usize| -> Result<(), MakeError> {
        cx.stop.check()?;
        cx.scratch.note_charged(work as u64);
        budget
            .charge(work as u64)
            .map_err(|e| MakeError::Unsupported(Unsupported::SideWork(e)))
    };
    face_out(body, profile, plane, along, *cx.doc, &mut pay)
}

/// [`closed_walls_face_out`] of a closed profile's walls, `pay` asked before each step of its work.
fn face_out(
    body: Brep,
    profile: &Polycurve,
    plane: &Frame,
    (along, off): (Vec3, f64),
    doc: Document,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<Brep, MakeError> {
    pay(profile.segments().len() + body.regions().len())?;
    if body.regions().any(|r| !r.is_outside()) {
        return Ok(body);
    }
    let count = body.edges().len();
    if has_free_edge(&body, pay)? {
        return Ok(body);
    }
    let (area, rounding) = scx_planar::loop_signed_area(profile.segments());
    let area_along = area * plane.z().as_vec().dot(along);
    let bound = rounding + area.abs() * (CROSSING_ROUNDING + off);
    if area_along > bound {
        return Ok(body);
    }
    if area_along.is_nan() || bound.is_nan() || area_along >= -bound {
        return Err(MakeError::Refused(Refusal::ClosedSide {
            area: area_along,
            bound,
        }));
    }
    pay(body.faces().len())?;
    let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    let mut draft = body.edit();
    for some in faces.chunks(AT_ONCE) {
        for &id in some {
            if let Some(f) = draft.face(id) {
                pay_for(f.record(), pay)?;
            }
        }
        draft
            .turn_over(&doc, some)
            .map_err(|e| MakeError::Defect(Defect::Turn(Box::new(e))))?;
    }
    pay(faces.len() + count)?;
    let (turned, _) = draft
        .finish(&doc)
        .map_err(|u| MakeError::Defect(Defect::Finish(u.cause)))?;
    Ok(turned)
}

/// Whether an edge of `body` has one side only, each part of its edges paid for before it is read.
fn has_free_edge(
    body: &Brep,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<bool, MakeError> {
    let free =
        |e: scx_brep::Edge<'_>| !matches!(e.shape(), EdgeShape::Collapsed) && e.fins().len() == 1;
    let mut edges = body.edges();
    let mut left = edges.len();
    while left > 0 {
        let some = left.min(AT_ONCE);
        pay(some)?;
        if edges.by_ref().take(some).any(free) {
            return Ok(true);
        }
        left -= some;
    }
    Ok(false)
}

/// Pays for turning `face`: its loops, then their uses, then the points of its net and of the
/// uses' pcurves, each before it is read.
fn pay_for(
    face: &FaceRecord,
    pay: &mut dyn FnMut(usize) -> Result<(), MakeError>,
) -> Result<(), MakeError> {
    pay(1 + face.loops.len())?;
    pay(face.loops.iter().map(|l| l.uses.len()).sum())?;
    let pcurve = |u: &EdgeUse| match &u.geom {
        UseGeom::Pcurve {
            curve: Curve2::Nurbs(c),
            ..
        } => c.points().len(),
        _ => 0,
    };
    let uses = face.loops.iter().flat_map(|l| &l.uses);
    pay(uses.map(pcurve).sum::<usize>() + poles(&face.surface))
}

/// How many poles a net has; nothing for any other surface.
fn poles(s: &Surface) -> usize {
    let Surface::Nurbs(net) = s else { return 0 };
    let along = |axis| net.knot_vector(axis).point_count();
    along(ParamAxis::U).saturating_mul(along(ParamAxis::V))
}

/// The segment's middle in space and its direction there, turned for a `backwards` loop.
fn sample(frame: &Frame, s: &Segment, backwards: bool) -> (Point3, Vec3) {
    let (p, d) = (s.point_at(0.5), s.derivative_at(0.5));
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let along = x * d.x + y * d.y;
    (
        frame.origin() + x * p.x + y * p.y,
        if backwards { -along } else { along },
    )
}

/// `frame` turned by `angle` (radians, right-handed) about its own y axis through its origin:
/// where a revolve about that axis carries the profile at the start angle of a partial turn.
/// `None` for an angle that is not finite.
#[must_use]
pub fn turned_about_y(frame: &Frame, angle: f64) -> Option<Frame> {
    let (s, c) = scx_num::fmath::sin_cos(angle);
    let (x, z) = (frame.x().as_vec(), frame.z().as_vec());
    // about y: x -> x cos - z sin, z -> x sin + z cos
    let nx = x * c - z * s;
    let nz = x * s + z * c;
    Frame::new(frame.origin(), nz, nx)
}

impl scx_brep::Located for SideError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Turn(c0) => c0.loci(),
            Self::Finish(c0) => c0.loci(),
            Self::Query(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests;
