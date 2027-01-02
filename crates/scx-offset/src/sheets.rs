// Written for solidcorex. Apache-2.0.
//! The offset surface as a body (research 80 row OF7, the pin's `offset_surface`): faces of a
//! body copied out at a distance, each on its surface's offset ([`offset_surfaces`]), then
//! joined where their edges meet.
//!
//! Each asked face becomes a sheet of one face on its offset surface. Its edges are the
//! source's moved with it: the image of an edge is the offset surface at the edge's pcurve
//! carried by the surface step's [`UvMap`](scx_surface::UvMap), a point
//! `S(p(t)) + d n(p(t))`. For the kinds the surface step gives in closed form that image is
//! a line or a circle (a plane's edge is translated, a cylinder's ruling and rim and a
//! sphere's circle are scaled about the axis or the centre), so the sheet's edge is one of
//! those, built in closed form from the source edge and shown to be the image by the
//! structure of the pair (both on the axis, a ruling, a meridian), refused by name otherwise
//! (`certified_image`). The pcurves are
//! then the exact ones of [`Draft::exact_loops`](scx_brep::Draft::exact_loops) on the new
//! surface. The sheets are joined by [`scx_stitch::stitch_along`] the edges their faces share
//! in the body, within the caller's tolerance: neighbours whose images of such an edge meet
//! within it (moved to the same place, or across a hairline kink) keep sharing it, across a
//! sharp edge they come apart, and a set of faces that closes up is a solid. Edges that only
//! come to lie on each other are not joined.
//!
//! A face whose offset is the [`Defined`](Route::Defined) or [`Identity`](Route::Identity)
//! route is on a procedural offset: each edge's image is the certified cubic fit of
//! `t -> S(map(p(t)))` over its pcurve `p`, and the pcurve under the map is kept (the pin's
//! `offset_surface_rail`, row PF1107; [`rail`]). A seam's two sides stay one edge where the
//! offset still closes there, and are two edges where it does not ([`Sheet::seams`]). On a cone
//! or torus, whose offsets are in closed form, an edge that is neither a line nor a circle (a
//! hole's rim) is fitted from its pcurve the same way ([`is_bent`]). Any other edge of a
//! closed-form offset whose image has no closed form is refused by name.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use core::fmt;

use scx_base::union_find;
use scx_brep::op::{Cx, Done, Event, Outcome, marked, note_owed};
use scx_brep::{
    Brep, Changes, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId,
    FaceRecord, FinishCause, Given, LoopRecord, Operand, Origin, PcurveWriteError, RegionId,
    ShellRecord, SplitError, TableFull, UseGeom, VertexId, VertexRecord,
};
use scx_check::CheckError;
use scx_curve::{Circle, Curve, Curve2, Line, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::FitError;
use scx_stitch::{
    NoItems, Seam, SolidFault, StitchError, StitchRefusal, StitchReport, Want, stitch_along,
};

use scx_surface::{
    Aim, Flaw, GapError, Short, Surface, UvMap, pcurve_edge_gap, procedural_health, revolution_axis,
};

use crate::error::{OffsetError, OffsetFacesError};
use crate::faces::{FaceOffset, surfaces_with};
use crate::surface::{Apex, Route};

mod apex_rim;
mod corner;
mod rail;

use apex_rim::{Rim, RimEdge};
pub use corner::{NotJoined, SheetCorners};
pub use rail::Rail;
pub(crate) use rail::carried;

/// How closely a curve must keep to the structure the image proof needs (parallel to the
/// axis, on it, through the apex, in a meridian plane), relative to its size (at least 1 mm).
const IMAGE: f64 = 1e-9;

/// One offset face in an [`OffsetSheets`].
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct SheetFace {
    /// The face's offset surface, with the distance, uv map and route that made it.
    pub offset: FaceOffset,
    /// The face in the result.
    pub face: FaceId,
    /// The balls closing the rims its apexes left, a face each ([`offset_sheets`]).
    pub caps: Vec<FaceId>,
}

/// Faces offset into a body ([`offset_sheets`]).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct OffsetSheets {
    /// The body (sheets, or a solid when they close), its changes (sheet `i` is operand `i`)
    /// and the stitch's report.
    pub done: Done<NoItems>,
    /// Whether the faces close up into a solid: every edge has two faces and the body is
    /// oriented, its material inside.
    pub closed: bool,
    /// What the stitch joined.
    pub joined: StitchReport,
    /// Each asked face's offset and its face in the result, in the order asked.
    pub faces: Vec<SheetFace>,
}

impl Outcome for OffsetSheets {
    fn body(&self) -> &Brep {
        &self.done.body
    }

    fn changes(&self) -> Cow<'_, Changes> {
        Cow::Borrowed(&self.done.changes)
    }

    fn warnings(&self) -> Cow<'_, [scx_brep::op::Warning]> {
        Cow::Borrowed(&self.done.report.warnings)
    }

    fn into_body(self) -> Brep {
        self.done.body
    }
}

/// Why an edge's image on the offset surface is no edge here.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum EdgeImage {
    /// The edge's curve is neither a line nor a circle.
    Kind {
        /// The curve's kind.
        kind: &'static str,
    },
    /// The offset of this kind of curve on this kind of surface is not a line or circle
    /// (closed form, [`offset_sheets`]'s table): a torus's Villarceau circle, a circle on a
    /// cylinder or cone not about its axis, a line on a sphere or torus.
    Off {
        /// The source face's surface kind.
        surface: &'static str,
        /// The edge's curve kind.
        curve: &'static str,
    },
    /// The edge has a curve but its use on the face is a point, so there is no pcurve to carry:
    /// the source body's record is broken.
    NoPcurve,
    /// A face turned all the way round is moved off its axis at a point the body puts off the
    /// surface's own tip by more than the resolution: no ball about one point closes the circle.
    OffTip,
    /// On a procedural offset, the edge's image has no certified fit ([`Rail`]).
    Rail(Rail),
}

/// Why faces have no offset body ([`offset_sheets`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum OffsetSheetsError {
    /// No face asked.
    NoFaces,
    /// The `aim` is not finite and above zero.
    NotAim {
        /// The value.
        aim: f64,
    },
    /// A face has no offset surface ([`offset_surfaces`]).
    Faces(OffsetFacesError),
    /// The face's offset is a revolution of a fitted meridian ([`Route::Revolved`]) on which
    /// an edge's pcurve needs a fit past the resolution: its edges need a curve on the surface
    /// (research 77, `PK2`'s Open).
    NeedsEdgeCurves {
        /// The face.
        face: FaceId,
        /// The route that made its surface.
        route: Route,
    },
    /// An edge of the face has no line or circle image on the offset surface.
    Edge {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
        /// Why.
        why: EdgeImage,
    },
    /// The edges' exact pcurves on the offset surface could not be written: the image stands
    /// off the surface or the loop does not close.
    Pcurves {
        /// The face.
        face: FaceId,
        /// Why.
        cause: PcurveWriteError,
    },
    /// The face closes on itself with a corner across a seam, and moved this way its two sides
    /// there cross each other farther apart than the tolerance they may be joined at: left
    /// open, the sheet would run through itself. Moved the other way, or stitched at a
    /// tolerance that holds the gap, it builds.
    SidesCross {
        /// The face.
        face: FaceId,
        /// The two parameters on its offset surface that meet.
        at: [[f64; 2]; 2],
    },
    /// Under [`SheetCorners::Extended`], two faces that share the sharp edge `edge` of the body
    /// can't be brought to meet there.
    Corner {
        /// The body's edge.
        edge: EdgeId,
        /// The two faces.
        faces: [FaceId; 2],
        /// Why.
        why: Box<NotJoined>,
    },
    /// Under [`SheetCorners::Extended`], two moved faces pass through each other, or it couldn't be
    /// decided whether they do. The sheet would run through itself; each face moved on its own
    /// ([`SheetCorners::Apart`]) still builds.
    FacesCross {
        /// The two faces of the body.
        faces: [FaceId; 2],
        /// A point where they cross; `None` where it couldn't be decided.
        at: Option<Point3>,
    },
    /// Under [`SheetCorners::Extended`], joining the offsets or the look for crossing faces did not
    /// finish: the budget ran out, or the caller stopped it.
    Check(CheckError),
    /// The stitch refused or could not finish.
    Stitch(Box<StitchError>),
    /// The sheet's draft did not finish, a table ran out of ids, or the stitch lost a face:
    /// the operation's own fault.
    Defect(Box<DefectCause>),
}

/// The operation's own failures ([`OffsetSheetsError::Defect`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum DefectCause {
    /// A sheet's draft did not finish.
    Finish(FinishCause),
    /// An edge two sheets share a part of could not be cut there.
    Cut(SplitError),
    /// A table ran out of ids.
    Full,
    /// A source record is missing an entity it names.
    Absent,
    /// A result face of the stitch could not be found for a sheet.
    FaceLost {
        /// The sheet's place in the asked order.
        sheet: usize,
    },
}

impl OffsetSheetsError {
    /// The cause's kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::NoFaces
            | Self::NotAim { .. }
            | Self::Pcurves { .. }
            | Self::SidesCross { .. }
            | Self::FacesCross { at: Some(_), .. } => ErrorKind::Refused,
            Self::Faces(e) => e.kind(),
            Self::Edge {
                why: EdgeImage::Rail(Rail::Fit(FitError::Exhausted(_))),
                ..
            } => ErrorKind::Exhausted,
            Self::Edge {
                why: EdgeImage::Rail(Rail::Fit(FitError::Stopped(_))),
                ..
            } => ErrorKind::Cancelled,
            Self::NeedsEdgeCurves { .. }
            | Self::Edge { .. }
            | Self::FacesCross { at: None, .. } => ErrorKind::Unsupported,
            Self::Corner { why, .. } => why.kind(),
            Self::Check(e) => e.kind(),
            Self::Stitch(e) => stitch_kind(e),
            Self::Defect(_) => ErrorKind::Defect,
        }
    }

    /// The cause's stable name (62 D6).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::NoFaces => "offset_sheets_no_faces",
            Self::NotAim { .. } => "offset_sheets_not_aim",
            Self::Faces(e) => e.name(),
            Self::NeedsEdgeCurves { .. } => "offset_sheets_needs_edge_curves",
            Self::Edge { .. } => "offset_sheets_edge_image",
            Self::Pcurves { .. } => "offset_sheets_pcurves",
            Self::SidesCross { .. } => "offset_sheets_sides_cross",
            Self::Corner { .. } => "offset_sheets_corner",
            Self::FacesCross { .. } => "offset_sheets_faces_cross",
            Self::Check(_) => "offset_sheets_check",
            Self::Stitch(_) => "offset_sheets_stitch",
            Self::Defect(_) => "offset_sheets_defect",
        }
    }
}

const fn stitch_kind(e: &StitchError) -> ErrorKind {
    match e {
        StitchError::Refused(_) => ErrorKind::Refused,
        StitchError::Unsupported(_) => ErrorKind::Unsupported,
        StitchError::Exhausted { .. } => ErrorKind::Exhausted,
        StitchError::Cancelled => ErrorKind::Cancelled,
        _ => ErrorKind::Defect,
    }
}

impl fmt::Display for DefectCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Finish(c) => write!(f, "a sheet's draft did not finish: {c}"),
            Self::Cut(c) => write!(f, "an edge could not be cut where the other ends: {c}"),
            Self::Full => f.write_str("a table ran out of ids"),
            Self::Absent => f.write_str("a source record is missing an entity it names"),
            Self::FaceLost { .. } => f.write_str("a result face of the stitch is lost for a sheet"),
        }
    }
}

impl fmt::Display for OffsetSheetsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoFaces => f.write_str("no face to offset"),
            Self::NotAim { aim } => write!(f, "the aim {aim} is not finite and above zero"),
            Self::Faces(_) => f.write_str("a face has no offset surface"),
            Self::NeedsEdgeCurves { route, .. } => write!(
                f,
                "a face's offset is a {} surface, whose edges need a curve on the surface",
                route.name()
            ),
            Self::Edge { why, .. } => match why {
                EdgeImage::Kind { kind } => {
                    write!(f, "an edge of a face: a {kind} has no closed-form image")
                }
                EdgeImage::Off { surface, curve } => write!(
                    f,
                    "an edge of a face: the offset of a {curve} on a {surface} is not \
                     a line or circle"
                ),
                EdgeImage::NoPcurve => {
                    write!(f, "an edge of a face: no pcurve to carry")
                }
                EdgeImage::OffTip => f.write_str(
                    "an edge of a face: the point it is moved from is not the surface's tip",
                ),
                EdgeImage::Rail(r) => match r {
                    Rail::NotProcedural => {
                        f.write_str("an edge of a face: the offset is not procedural")
                    }
                    Rail::Unmapped => f.write_str(
                        "an edge of a face: its pcurve has no image under the offset's uv map",
                    ),
                    Rail::Unproven { bound, ended } => write!(
                        f,
                        "an edge of a face: its image's fit ends {bound} mm off, past the aim \
                         ({ended})"
                    ),
                    Rail::Fit(e) => write!(f, "an edge of a face: its image's fit: {e}"),
                    Rail::OnNet => {
                        f.write_str("an edge of a face: its image on the offset net is not fitted")
                    }
                },
            },
            Self::Pcurves { .. } => {
                write!(f, "a face has no exact pcurves on the offset surface")
            }
            Self::SidesCross { .. } => f.write_str(
                "the two sides of a face's seam cross each other when it is moved, farther \
                 apart than the tolerance joins",
            ),
            Self::Corner { edge, faces, why } => write!(
                f,
                "the offsets of faces {} and {} can't be made to meet at edge {}: {why}",
                faces[0].index(),
                faces[1].index(),
                edge.index()
            ),
            Self::FacesCross { faces: [a, b], at } => {
                let (a, b) = (a.index(), b.index());
                match at {
                    Some(p) => write!(
                        f,
                        "the offsets of faces {a} and {b} pass through each other at ({}, {}, {})",
                        p.x, p.y, p.z
                    ),
                    None => write!(
                        f,
                        "whether the offsets of faces {a} and {b} pass through each other could \
                         not be decided"
                    ),
                }
            }
            Self::Check(e) => write!(f, "joining the offsets did not finish: {e}"),
            Self::Stitch(_) => f.write_str("the offset faces could not be stitched"),
            Self::Defect(c) => write!(f, "offset_sheets defect: {c}"),
        }
    }
}

impl std::error::Error for OffsetSheetsError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Faces(e) => Some(e),
            Self::Pcurves { cause, .. } => Some(cause),
            Self::Corner { why, .. } => Some(&**why),
            Self::Check(e) => Some(e),
            Self::Stitch(e) => Some(&**e),
            _ => None,
        }
    }
}

impl From<TableFull> for OffsetSheetsError {
    fn from(_: TableFull) -> Self {
        Self::Defect(Box::new(DefectCause::Full))
    }
}

fn absent() -> OffsetSheetsError {
    OffsetSheetsError::Defect(Box::new(DefectCause::Absent))
}

/// The faces `asks` of `body` copied out at their distances (away from the material, as
/// [`offset_surfaces`]) as one body: each on its offset surface, its edges moved with it, the
/// results joined and sewn along the edges the faces share in `body`, each where its images
/// on them lie within `aim` of each other (the document's coincidence at least).
///
/// Which edges are sewn follows from `body`'s own edges, never from where the moved ones happen
/// to lie: free edges that land on each other, and a face that lands on another, are left as
/// they are (PF7474, the pin's #33587).
///
/// Neighbours moved to the same place along their shared edge keep sharing it, and so do
/// neighbours across a kink whose offsets' edges lie within `aim` (a sheet kinked 5e-4 rad,
/// moved by 2, at 0.01: PF5869), the shared edge's accuracy raised to the gap it bridges;
/// across a sharp edge they come apart (a block's two faces, moved by 1, have 8 edges and
/// none shared). A distance of zero copies the face. Faces that close up make a solid
/// ([`OffsetSheets::closed`]); otherwise the body is sheets. `body` is not changed.
///
/// A face turned about an axis it meets at an angle (a cone to its tip) and moved away from that
/// axis has a circle where the point was. A face all the way round it is closed there by the
/// ball about the point, a face of its own ([`SheetFace::caps`]); one part of the way round is
/// left open along its arc (row PF7215).
///
/// `aim` is the stitch's tolerance, and the fit tolerance [`offset_surfaces`] takes for the
/// surfaces it has to fit, here a revolution's meridian, held to the resolution's
/// approximation at most: the sheet's edges lie on its surface. It must be finite and above
/// zero.
///
/// # Errors
///
/// - [`OffsetSheetsError::NoFaces`], [`OffsetSheetsError::NotAim`], before any work;
/// - [`OffsetSheetsError::Faces`] for a face with no offset surface, a repeated or absent
///   face, a collapse or fold (the first in the order asked);
/// - [`OffsetSheetsError::NeedsEdgeCurves`] and [`OffsetSheetsError::Edge`] (Unsupported)
///   for a face or edge this step does not carry yet;
/// - [`OffsetSheetsError::Pcurves`] where an image does not lie on its surface;
/// - [`OffsetSheetsError::SidesCross`] where a seam the offset opens past `aim` has sides
///   found to cross each other (a sheet given open is not proved clear of itself);
/// - [`OffsetSheetsError::Stitch`] for the stitch's refusals, budget and stop;
/// - [`OffsetSheetsError::Defect`] for the operation's own fault.
pub fn offset_sheets(
    body: &Brep,
    asks: &[(FaceId, Length)],
    aim: f64,
    cx: &mut Cx<'_>,
) -> Result<OffsetSheets, OffsetSheetsError> {
    offset_sheets_with(body, asks, SheetCorners::Apart, aim, cx)
}

/// [`offset_sheets`], with what becomes of the sharp edges two asked faces share: left open, or
/// the two offsets brought to meet there ([`SheetCorners`]).
///
/// Only faces that share an edge are brought to meet. Others aren't cut where their offsets cross:
/// two walls that lean together, moved far enough, are refused under [`SheetCorners::Extended`]. Each
/// face takes a distance of its own, zero and below zero included.
///
/// Under [`SheetCorners::Extended`] a face on a spline that is a plane, cylinder or cone is moved as
/// that surface, where the document lets geometry be promoted. Along every edge two asked faces share
/// they are joined in the result, smooth ones too, or the call is refused: no sheet comes back half joined.
///
/// That is one edge for one edge as a rule, and not always. A closed rim on which both faces have a
/// seam is cut where each begins. A ball's rim is cut where the ball's seam meets it after the move, so
/// two arcs that both bound the same flat face may come back as one edge, and one edge as two. The edges
/// of such a rim are new: [`Changes`](scx_brep::Changes) doesn't say which edges of `body` they came of.
/// What the report says of an edge, it says of the result's.
///
/// # Errors
///
/// As [`offset_sheets`], and [`OffsetSheetsError::Corner`] for a sharp edge the two offsets can't
/// be brought to meet at, [`OffsetSheetsError::FacesCross`] for two offsets that pass through each
/// other or that can't be told apart, [`OffsetSheetsError::Check`] where the look for those did not
/// finish. A pair the check takes without a proof is noted as owed on the result.
pub fn offset_sheets_with(
    body: &Brep,
    asks: &[(FaceId, Length)],
    corners: SheetCorners,
    aim: f64,
    cx: &mut Cx<'_>,
) -> Result<OffsetSheets, OffsetSheetsError> {
    if asks.is_empty() {
        return Err(OffsetSheetsError::NoFaces);
    }
    if !(aim.is_finite() && aim > 0.0) {
        return Err(OffsetSheetsError::NotAim { aim });
    }
    if corners == SheetCorners::Apart {
        return offset_on(body, asks, corners, aim, &mut cx.budget(), cx);
    }
    // One balance for the whole call: each step made of an operation of its own starts on what is left
    // ([`corner::on_balance`]). The report and the scratch both state all of it, once.
    cx.counted(|cx| {
        let mut budget = cx.budget();
        let mut made = offset_on(body, asks, corners, aim, &mut budget, cx);
        if let Ok(made) = &mut made {
            let report = &mut made.done.report;
            report.work = budget.used();
        }
        (made, budget.used())
    })
}

/// [`offset_sheets_with`] on `budget`.
fn offset_on(
    body: &Brep,
    asks: &[(FaceId, Length)],
    corners: SheetCorners,
    aim: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<OffsetSheets, OffsetSheetsError> {
    let joining = corners == SheetCorners::Extended;
    // The debts of every step from here on are the result's.
    let began = cx.scratch.owed_mark();
    let read_as = corner::read_as(body, corners, budget, cx)?;
    let body = read_as.as_ref().unwrap_or(body);
    // The pin stitches the offsets at the caller's tolerance, the body's own at least
    // (SolidCraft's `kernel-solidcore surfaces::offset_faces`: `stitched_offsets(..,
    // tolerance.max(brep.tolerance))`, `StitchFaces` at that tolerance), and undoes what that
    // sews off the sources' shared edges (its `Sewing`, #33587): a hairline kink's
    // offsets, apart by about the distance times the angle, are one edge again (PF5869).
    let sew = Length::from_mm(aim);
    let aim = aim.min(body.resolution().approx().mm());
    let zone = body.resolution().zone().mm();
    let made = surfaces_with(body, asks, Apex::Rim(zone), aim, budget, cx.stop)
        .map_err(OffsetSheetsError::Faces)?;
    let mut sheets = Vec::with_capacity(made.len());
    let mut sheet_faces = Vec::with_capacity(made.len());
    // Each source edge's image on each sheet that has it.
    let mut images: BTreeMap<EdgeId, Vec<(usize, EdgeId)>> = BTreeMap::new();
    for (k, m) in made.iter().enumerate() {
        // The first sheet answers for the features `body` left out; the stitch carries them
        // to the result (PF2821).
        let written = sheet_of(body, m, aim, k == 0, *cx.doc, budget, cx.stop)?;
        for (source, image) in written.images {
            images.entry(source).or_default().push((k, image));
        }
        sheets.push(written.sheet);
        sheet_faces.push((written.face, written.caps));
    }
    let meetings = match corners {
        SheetCorners::Apart => corner::Meetings::default(),
        SheetCorners::Extended => {
            corner::meet(body, &mut sheets, &made, &mut images, sew.mm(), budget, cx)?
        }
    };
    // The images of one edge on the faces it joined, and nothing else, are sewn: a moved edge
    // or corner that comes to lie on another face's is an accident of the distance (#33587).
    let mut seams = Vec::new();
    for on in images.values() {
        if joining {
            corner::pay(budget, cx.stop, on.len() * on.len())?;
        }
        for (n, &(i, a)) in on.iter().enumerate() {
            seams.extend(on.iter().skip(n + 1).map(|&(j, b)| Seam {
                sheets: [i, j],
                edges: [a, b],
            }));
        }
    }
    seams.extend(meetings.halves);
    let refs: Vec<&Brep> = sheets.iter().collect();
    let mut stitch = |want| {
        if joining {
            cx.trace.event(Event::Phase(corner::STITCH));
            corner::on_balance(
                budget,
                cx,
                |cx| stitch_along(&refs, &seams, sew, want, cx),
                |made| made.as_ref().ok().map(|s| &s.done.report),
            )
        } else {
            Ok(stitch_along(&refs, &seams, sew, want, cx))
        }
    };
    let (stitched, closed) = match stitch(Want::Solid)? {
        Err(StitchError::Refused(StitchRefusal::NotSolid {
            why: SolidFault::Open,
            ..
        })) => (stitch(Want::Sheets)?, false),
        made => (made, true),
    };
    let stitched = stitched.map_err(|e| {
        let spent = joining.then(|| corner::unfinished(stitch_kind(&e), budget.limit()));
        spent
            .flatten()
            .unwrap_or_else(|| OffsetSheetsError::Stitch(Box::new(e)))
    })?;
    if joining {
        // perf: each sheet's face is looked for among the faces made
        let looks = made.len() * (stitched.done.changes.faces.created.len() + 1);
        corner::pay(budget, cx.stop, looks)?;
    }
    let mut faces = Vec::with_capacity(made.len());
    for (i, (offset, (sheet_face, caps))) in made.into_iter().zip(&sheet_faces).enumerate() {
        let made_of = |f: &FaceId| {
            result_face(&stitched.done.changes, i, *f).ok_or_else(|| {
                OffsetSheetsError::Defect(Box::new(DefectCause::FaceLost { sheet: i }))
            })
        };
        let face = made_of(sheet_face)?;
        uncrossed(body, &offset, &stitched.done.body, face)?;
        let caps = caps.iter().map(made_of).collect::<Result<_, _>>()?;
        faces.push(SheetFace { offset, face, caps });
    }
    let mut done = stitched.done;
    if joining {
        corner::all_joined(&meetings.met, &faces, &done.body, sew.mm(), budget, cx.stop)?;
        corner::said(meetings.said, &mut done, budget, cx.stop)?;
        for owed in corner::none_cross(&faces, &done.body, budget, cx)? {
            cx.scratch.owe(owed, None);
        }
        let mut warnings = std::mem::take(&mut done.report.warnings);
        warnings.extend(note_owed(&mut done.body, cx.scratch, began).unwrap_or_default());
        done.report.warnings = marked(warnings, &done.body);
    }
    done.rest_on_poles_of(body, asks.iter().map(|a| a.0));
    Ok(OffsetSheets {
        done,
        closed,
        joined: stitched.report,
        faces,
    })
}

/// Refuses the moved face `face` of the result `made` where the stitch left a seam of its source
/// open and its surface crosses itself: the two sides of a corner across the seam, moved to its
/// far side, pass each other (row PF7493). Joined, the crossing lies within the seam edge's
/// accuracy; open, nothing holds it and the sheet runs through itself. The pin gives that sheet.
///
/// A crossing found is refused. None found is no proof that the open sheet is clear of itself:
/// the search may miss one or be cut short, and the sheet is then given.
// perf: one search of the surface for a crossing, only where a seam is left open
fn uncrossed(
    body: &Brep,
    offset: &FaceOffset,
    made: &Brep,
    face: FaceId,
) -> Result<(), OffsetSheetsError> {
    let seams = |b: &Brep, f| -> Result<usize, OffsetSheetsError> {
        let mut seen = BTreeSet::new();
        let uses = b.face(f).ok_or_else(absent)?;
        Ok(uses.uses().filter(|u| !seen.insert(u.edge().id())).count())
    };
    let Surface::Procedural(p) = &offset.offset.surface else {
        return Ok(());
    };
    if seams(made, face)? >= seams(body, offset.face)? {
        return Ok(());
    }
    for flaw in procedural_health(p).flaws {
        if let Flaw::SelfIntersecting { at } = flaw {
            return Err(OffsetSheetsError::SidesCross {
                face: offset.face,
                at,
            });
        }
    }
    Ok(())
}

/// Sheet `i`'s face in the stitched body: sheet 0 is edited in place and keeps its ids; the
/// others' faces are new, with the sheet's face as their operand origin.
fn result_face(changes: &Changes, i: usize, sheet_face: FaceId) -> Option<FaceId> {
    if i == 0 {
        return Some(sheet_face);
    }
    let operand = Operand::from_raw(u32::try_from(i).ok()?);
    changes
        .faces
        .created
        .iter()
        .find(|(_, o)| o.contains(Origin::Operand(operand, Entity::Face(sheet_face))))
        .map(|&(f, _)| f)
}

/// Each source edge with its image on a sheet, in the order written.
type Images = Vec<(EdgeId, EdgeId)>;

/// A face moved, as a body of its own ([`sheet_of`]).
struct Written {
    sheet: Brep,
    /// The moved face in it.
    face: FaceId,
    /// The balls closing its rims.
    caps: Vec<FaceId>,
    images: Images,
}

/// The face `made` of `body` as a sheet of one face on its offset surface, its edges moved
/// with it, and the balls closing the rims its apexes left. The `first` sheet carries the
/// features `body` left out.
fn sheet_of(
    body: &Brep,
    made: &FaceOffset,
    aim: f64,
    first: bool,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Written, OffsetSheetsError> {
    let route = made.offset.route;
    let source = body.face(made.face).ok_or_else(absent)?;
    let rec = source.record();
    let mut sheet = Sheet {
        body,
        draft: Draft::new(),
        vertices: BTreeMap::new(),
        edges: BTreeMap::new(),
        images: Vec::new(),
        apart: BTreeSet::new(),
        ready: BTreeMap::new(),
        rims: BTreeMap::new(),
        arcs: Vec::new(),
        rails: (matches!(route, Route::Defined | Route::Identity | Route::Revolved)
            || route == Route::Closed && bends(&rec.surface))
        .then_some(aim),
        route,
        given: Vec::new(),
    };
    if first {
        sheet.draft.carry(body);
    }
    let shell = sheet.draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    sheet.seams(made, &rec.loops, budget, stop)?;
    sheet.rims(made, &rec.loops)?;
    let corners = corners(body, &rec.loops, &sheet.apart, &sheet.rims)?;
    let mut corners = corners.iter();
    let mut loops: Vec<Vec<(EdgeId, Sense)>> = Vec::with_capacity(rec.loops.len());
    let mut copied: Vec<LoopRecord> = Vec::new();
    for lp in &rec.loops {
        let mut uses = Vec::with_capacity(lp.uses.len());
        let mut kept = Vec::with_capacity(lp.uses.len());
        for u in &lp.uses {
            let at = *corners.next().ok_or_else(absent)?;
            let edge = match sheet.edges.get(&u.edge) {
                Some(&e) if !sheet.apart.contains(&u.edge) => {
                    sheet.again(made, u, e)?;
                    e
                }
                _ => sheet.edge_of(made, u, at, budget, stop)?,
            };
            uses.push((edge, u.sense));
            let mut moved = EdgeUse::new(edge, u.sense, u.geom.clone());
            moved.bound.clone_from(&u.bound);
            kept.push(moved);
        }
        loops.push(uses);
        copied.push(LoopRecord::new(kept));
    }
    // Asked before the loops are written: where the edge is not at the tip they may not close.
    let mut whole = Vec::new();
    for run in apex_rim::closed_runs(std::mem::take(&mut sheet.arcs)) {
        let first = run.first().ok_or_else(absent)?;
        let tip = apex_rim::tip(first, &run, body.resolution().zone().mm())
            .map_err(|(edge, why)| fail_at(made.face, edge, why))?;
        whole.push((run, tip));
    }
    let surface = made.offset.surface.clone();
    // A distance of zero keeps the surface, so the pcurves carry over as they are, whatever
    // the surface is; a moved one gets the exact pcurves of its new edges.
    let records = if route == Route::Unmoved {
        copied
    } else {
        let written = if route == Route::Closed && sheet.given.is_empty() {
            sheet.draft.exact_loops(&surface, &loops, &doc)
        } else if matches!(route, Route::Revolved | Route::Closed) {
            // A fitted meridian's revolution, or a cone or torus with an edge that is no line or
            // circle: a fitted edge's use takes its image's pcurve and record; a closed-form
            // image's use is fitted onto the surface.
            let fitted = sheet.draft.fitted_loops(
                &surface,
                &loops,
                &sheet.given,
                &doc,
                scx_brep::op::Proofs::Prove,
                budget,
                stop,
            );
            if let Ok((_, fits)) = &fitted
                && fits.iter().any(|f| f.raise.is_some())
            {
                return Err(OffsetSheetsError::NeedsEdgeCurves {
                    face: made.face,
                    route,
                });
            }
            fitted.map(|(records, _)| records)
        } else if sheet.rails.is_some() {
            // A procedural offset: every curve edge's use takes its rail's pcurve and record.
            sheet
                .draft
                .fitted_loops(
                    &surface,
                    &loops,
                    &sheet.given,
                    &doc,
                    scx_brep::op::Proofs::Prove,
                    budget,
                    stop,
                )
                .map(|(records, _)| records)
        } else {
            sheet.draft.exact_loops(&surface, &loops, &doc)
        };
        written.map_err(|cause| OffsetSheetsError::Pcurves {
            face: made.face,
            cause,
        })?
    };
    let face = sheet
        .draft
        .add_face(FaceRecord::new(surface, [shell, shell], records))?;
    let mut caps = Vec::new();
    for (run, tip) in &whole {
        caps.push(apex_rim::cap(
            run,
            &mut sheet.draft,
            *tip,
            made,
            shell,
            doc,
        )?);
    }
    let images = std::mem::take(&mut sheet.images);
    let (sheet, _) = sheet
        .draft
        .finish(&doc)
        .map_err(|u| OffsetSheetsError::Defect(Box::new(DefectCause::Finish(u.cause))))?;
    Ok(Written {
        sheet,
        face,
        caps,
        images,
    })
}

/// `why` the image of `face`'s edge `edge` cannot be made.
const fn fail_at(face: FaceId, edge: EdgeId, why: EdgeImage) -> OffsetSheetsError {
    OffsetSheetsError::Edge { face, edge, why }
}

/// Each use's groups at its edge's start and end, the uses in loop order: the corners of
/// `loops` at one source vertex that are still one vertex once the seams `apart` are two edges
/// have one group. Two corners are held together by an edge that stays one and ends at both,
/// and by a collapsed edge, one point; a vertex no such seam ends at is one group. A collapsed
/// edge of `rims` is a point no longer and holds nothing together: the two ends of a rim are one
/// corner only where a seam ends at both.
fn corners(
    body: &Brep,
    loops: &[LoopRecord],
    apart: &BTreeSet<EdgeId>,
    rims: &BTreeMap<EdgeId, Rim>,
) -> Result<Vec<[usize; 2]>, OffsetSheetsError> {
    let mut ends = Vec::new();
    for l in loops {
        let (first, n) = (ends.len(), l.uses.len());
        for (k, u) in l.uses.iter().enumerate() {
            let (from, to) = (first + k, first + (k + 1) % n);
            ends.push(match u.sense {
                Sense::Forward => [from, to],
                Sense::Reversed => [to, from],
            });
        }
    }
    if apart.is_empty() && rims.is_empty() {
        return Ok(vec![[0; 2]; ends.len()]);
    }
    let mut group: Vec<usize> = (0..ends.len()).collect();
    let mut seen: BTreeMap<EdgeId, [usize; 2]> = BTreeMap::new();
    let mut opened: BTreeSet<VertexId> = BTreeSet::new();
    let mut at = Vec::with_capacity(ends.len());
    for (u, &[a, b]) in loops.iter().flat_map(|l| &l.uses).zip(&ends) {
        let geom = body.edge(u.edge).ok_or_else(absent)?.geometry();
        at.push(geom.ends);
        if apart.contains(&u.edge) || rims.contains_key(&u.edge) {
            opened.extend(geom.ends);
            continue;
        }
        if matches!(geom.shape, EdgeShape::Collapsed) {
            union_find::join(&mut group, a, b);
        }
        if let Some([c, d]) = seen.insert(u.edge, [a, b]) {
            union_find::join(&mut group, a, c);
            union_find::join(&mut group, b, d);
        }
    }
    let mut named = |v: VertexId, corner: usize| {
        if opened.contains(&v) {
            union_find::root(&mut group, corner) + 1
        } else {
            0
        }
    };
    Ok(ends
        .iter()
        .zip(at)
        .map(|(&[a, b], [v, w])| [named(v, a), named(w, b)])
        .collect())
}

/// A sheet being written: its draft and the source's vertices and edges as the draft has
/// them.
struct Sheet<'b> {
    body: &'b Brep,
    draft: Draft,
    /// By the source vertex and the group of its corners ([`corners`]).
    vertices: BTreeMap<(VertexId, usize), VertexId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    /// Every image written of a source edge: two of a seam taken `apart`, sewn as any edge
    /// two faces share.
    images: Images,
    /// The seams whose two sides the offset takes apart ([`Sheet::seams`]).
    apart: BTreeSet<EdgeId>,
    /// The images of the seams' first uses, fitted to tell whether they stay closed.
    ready: BTreeMap<EdgeId, rail::Image>,
    /// The collapsed edges the offset opens to a circle ([`Sheet::rims`]).
    rims: BTreeMap<EdgeId, Rim>,
    /// The rims' edges, in loop order: a ball closes each run of them that goes all the way round,
    /// one edge or several ([`apex_rim::closed_runs`]).
    arcs: Vec<RimEdge>,
    /// On a procedural offset or a fitted revolution, the aim its edges' images are fitted
    /// to ([`rail`]).
    rails: Option<f64>,
    /// The route that made the offset surface.
    route: Route,
    /// On a procedural offset, each curve edge's use with its pcurve under the uv map.
    given: Vec<Given>,
}

impl Sheet<'_> {
    /// Which seams of the face's `loops` the offset takes apart, on a route whose edges take a
    /// fitted image: an edge the face uses twice whose image by its second use's pcurve is not
    /// proved within the writer's tube (the edge's reach and the zone, both the zone here) of
    /// its image by the first. A sheet that closes with a corner across its seam, however
    /// slight, moves its two sides apart by about the distance times the turn (a cubic through
    /// 41 stations round a circle of 8 turns 1.4e-3 at the seam: 2.8e-5 at 0.02, row PF7493).
    /// Each side is then its own edge, and the stitch at the caller's tolerance makes one of
    /// them again, its accuracy the gap, or leaves the sheet open there, as the pin does, which
    /// moves each face on its own and stitches it at that tolerance.
    // perf: one more gap search a seam that stays closed (the writer's own follows)
    fn seams(
        &mut self,
        made: &FaceOffset,
        loops: &[LoopRecord],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetSheetsError> {
        let Some(aim) = self.rails else {
            return Ok(());
        };
        let zone = self.body.resolution().zone().mm();
        let source = &self
            .body
            .face(made.face)
            .ok_or_else(absent)?
            .record()
            .surface;
        let mut seen: BTreeMap<EdgeId, &EdgeUse> = BTreeMap::new();
        for u in loops.iter().flat_map(|l| &l.uses) {
            let Some(first) = seen.insert(u.edge, u) else {
                continue;
            };
            let edge = self.body.edge(u.edge).ok_or_else(absent)?;
            let (
                EdgeShape::Curve { curve, interval },
                UseGeom::Pcurve { curve: one, .. },
                UseGeom::Pcurve { curve: two, .. },
            ) = (edge.shape(), &first.geom, &u.geom)
            else {
                continue;
            };
            if !fitted_on(self.route, source, curve, *interval, made.along.mm()) {
                continue;
            }
            let fail = |r| OffsetSheetsError::Edge {
                face: made.face,
                edge: u.edge,
                why: EdgeImage::Rail(r),
            };
            let (surface, map) = (&made.offset.surface, &made.offset.map);
            let image =
                rail::image(surface, map, one, *interval, aim, budget, stop).map_err(fail)?;
            let two = map.carried(two).ok_or_else(|| fail(Rail::Unmapped))?;
            let tube = Aim::Decide {
                allowance: 2.0 * zone,
                width: zone / 64.0,
            };
            let gap = pcurve_edge_gap(surface, &two, &image.curve, interval, tube, budget, stop);
            let together = match gap {
                Ok(b) => b.upper() <= 2.0 * zone,
                Err(GapError::Undecided { reached, why }) => match why {
                    Short::Exhausted(x) => return Err(fail(Rail::Fit(x.into()))),
                    Short::Stopped => {
                        stop.check().map_err(|e| fail(Rail::Fit(e.into())))?;
                        false
                    }
                    _ => reached.upper() <= 2.0 * zone,
                },
                Err(_) => false,
            };
            if !together {
                self.apart.insert(u.edge);
            }
            self.ready.insert(u.edge, image);
        }
        Ok(())
    }

    /// Which collapsed edges of the face's `loops` the offset takes off the axis, each with its
    /// rim ([`Rim::of`]).
    fn rims(&mut self, made: &FaceOffset, loops: &[LoopRecord]) -> Result<(), OffsetSheetsError> {
        let zone = self.body.resolution().zone().mm();
        let source = &self
            .body
            .face(made.face)
            .ok_or_else(absent)?
            .record()
            .surface;
        for u in loops.iter().flat_map(|l| &l.uses) {
            let edge = self.body.edge(u.edge).ok_or_else(absent)?;
            if !matches!(edge.shape(), EdgeShape::Collapsed) {
                continue;
            }
            let rim = Rim::of(source, made, u, zone).map_err(|why| OffsetSheetsError::Edge {
                face: made.face,
                edge: u.edge,
                why,
            })?;
            if let Some(rim) = rim {
                self.rims.insert(u.edge, rim);
            }
        }
        Ok(())
    }

    /// The edge on the circle `rim` the collapsed edge `u` uses became, between the groups `at` of
    /// its ends' corners at the source vertex `apex`.
    fn rim_edge(
        &mut self,
        rim: Rim,
        u: &EdgeUse,
        apex: VertexId,
        at: [usize; 2],
    ) -> Result<EdgeId, OffsetSheetsError> {
        let closed = at[0] == at[1];
        let shape = rim.shape(closed).ok_or_else(absent)?;
        let ends = rim.ends();
        let a = self.vertex((apex, at[0]), ends[0])?;
        let b = self.vertex((apex, at[1]), ends[1])?;
        let id = self.draft.add_edge(EdgeGeom::new(shape, [a, b]))?;
        self.edges.insert(u.edge, id);
        self.arcs.push(RimEdge {
            rim,
            source: u.edge,
            edge: id,
            sense: u.sense,
            ends: [a, b],
        });
        Ok(id)
    }

    /// The vertex for the corner `v` (a source vertex and its group), made at `at` the first
    /// time.
    fn vertex(&mut self, v: (VertexId, usize), at: Point3) -> Result<VertexId, OffsetSheetsError> {
        if let Some(&w) = self.vertices.get(&v) {
            return Ok(w);
        }
        let w = self.draft.add_vertex(VertexRecord::new(at))?;
        self.vertices.insert(v, w);
        Ok(w)
    }

    /// The draft's edge for the source edge `use`d, moved with the surface: the source's
    /// own for a distance of zero, else its image. `at` is the groups of its ends' corners
    /// ([`corners`]).
    fn edge_of(
        &mut self,
        made: &FaceOffset,
        u: &EdgeUse,
        at: [usize; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<EdgeId, OffsetSheetsError> {
        let geom = self.body.edge(u.edge).ok_or_else(absent)?.geometry();
        let fail = |why| OffsetSheetsError::Edge {
            face: made.face,
            edge: u.edge,
            why,
        };
        let moved = made.offset.route != Route::Unmoved;
        let image = |t: f64, pc: &Curve2| {
            let at = made.offset.map.apply(pc.point(t));
            made.offset.surface.point(at)
        };
        let corner = [(geom.ends[0], at[0]), (geom.ends[1], at[1])];
        let source = &self
            .body
            .face(made.face)
            .ok_or_else(absent)?
            .record()
            .surface;
        if let Some(&rim) = self.rims.get(&u.edge) {
            return self.rim_edge(rim, u, geom.ends[0], at);
        }
        let new = match (&geom.shape, &u.geom) {
            (EdgeShape::Collapsed, use_geom) => {
                let p = match use_geom {
                    UseGeom::Point(p) => *p,
                    // A pole's edge runs along the surface's `u` at one `v`: one point in space.
                    UseGeom::Pcurve { curve, interval } => curve.point(interval.min()),
                };
                let at = if moved {
                    point_image(made, p)
                } else {
                    self.body
                        .vertex(geom.ends[0])
                        .ok_or_else(absent)?
                        .record()
                        .point
                };
                let v = self.vertex(corner[0], at)?;
                EdgeGeom::new(EdgeShape::Collapsed, [v, v])
            }
            (EdgeShape::Curve { curve, interval }, UseGeom::Pcurve { curve: pc, .. })
                if let Some(aim) = self.rails
                    && fitted_on(self.route, source, curve, *interval, made.along.mm()) =>
            {
                let fit = match self.ready.remove(&u.edge) {
                    Some(fit) => fit,
                    None => rail::image(
                        &made.offset.surface,
                        &made.offset.map,
                        pc,
                        *interval,
                        aim,
                        budget,
                        stop,
                    )
                    .map_err(|r| fail(EdgeImage::Rail(r)))?,
                };
                let ends = [
                    fit.curve.point(interval.min()),
                    fit.curve.point(interval.max()),
                ];
                let [a, b] = corner;
                let va = self.vertex(a, ends[0])?;
                let vb = if a == b { va } else { self.vertex(b, ends[1])? };
                let id = self.draft.add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: fit.curve,
                        interval: *interval,
                    },
                    [va, vb],
                ))?;
                self.given.push(Given {
                    edge: id,
                    sense: u.sense,
                    pcurve: fit.pcurve,
                    interval: *interval,
                    bound: fit.recorded,
                });
                self.edges.insert(u.edge, id);
                self.images.push((u.edge, id));
                return Ok(id);
            }
            (EdgeShape::Curve { curve, interval }, use_geom) => {
                let (shape, ends) = if moved {
                    let UseGeom::Pcurve { curve: pc, .. } = use_geom else {
                        return Err(fail(EdgeImage::NoPcurve));
                    };
                    let moved_start = image(interval.min(), pc);
                    let (c, iv) =
                        certified_image(source, curve, *interval, moved_start).map_err(fail)?;
                    let ends = [c.point(iv.min()), c.point(iv.max())];
                    (
                        EdgeShape::Curve {
                            curve: c,
                            interval: iv,
                        },
                        ends,
                    )
                } else {
                    let ends = [curve.point(interval.min()), curve.point(interval.max())];
                    (geom.shape.clone(), ends)
                };
                let [a, b] = corner;
                let va = self.vertex(a, self.start_point(moved, a.0, ends[0])?)?;
                let vb = if a == b {
                    va
                } else {
                    self.vertex(b, self.start_point(moved, b.0, ends[1])?)?
                };
                EdgeGeom::new(shape, [va, vb])
            }
        };
        let id = self.draft.add_edge(new)?;
        self.edges.insert(u.edge, id);
        self.images.push((u.edge, id));
        Ok(id)
    }

    /// A second use of a source edge whose image `edge` is made (a seam's other side): on a
    /// procedural offset its own pcurve under the uv map, with no record, so the writer
    /// finds that pcurve's own gap from the image (the rail was fitted to the first use's).
    fn again(
        &mut self,
        made: &FaceOffset,
        u: &EdgeUse,
        edge: EdgeId,
    ) -> Result<(), OffsetSheetsError> {
        // Only an edge whose first use took a fitted image ([`fitted_on`]) gives its second
        // use a pcurve.
        if self.rails.is_none() || !self.given.iter().any(|g| g.edge == edge) {
            return Ok(());
        }
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return Ok(());
        };
        let pcurve = made
            .offset
            .map
            .carried(curve)
            .ok_or(OffsetSheetsError::Edge {
                face: made.face,
                edge: u.edge,
                why: EdgeImage::Rail(Rail::Unmapped),
            })?;
        self.given.push(Given {
            edge,
            sense: u.sense,
            pcurve,
            interval: *interval,
            bound: None,
        });
        Ok(())
    }

    /// Where a vertex goes: the image's end for a moved face, the source's own point else.
    fn start_point(
        &self,
        moved: bool,
        v: VertexId,
        image: Point3,
    ) -> Result<Point3, OffsetSheetsError> {
        if moved {
            return Ok(image);
        }
        Ok(self.body.vertex(v).ok_or_else(absent)?.record().point)
    }
}

/// Whether an edge on `curve` over `interval` of the face on `surface` takes the fitted image
/// of its pcurve ([`rail::image`]) on an offset by `d` mm made by `route`: every curve on a
/// procedural offset (`Defined`, `Identity`); in closed form (`Closed`) the curves of a cone or torus
/// its offset bends ([`is_bent`]); on a fitted revolution (`Revolved`) every curve
/// but a circle and a line the offset is proved to translate ([`translated`]), whose images are
/// in closed form or refused by name ([`certified_image`]). Any other line on a revolution (a
/// ruling of a hyperboloid) has normals that turn along it, so its image is no line. Decided
/// from the curve, the surface and the distance, before any fit.
pub(crate) fn fitted_on(
    route: Route,
    surface: &Surface,
    curve: &Curve,
    interval: Extent1d,
    d: f64,
) -> bool {
    match route {
        Route::Defined | Route::Identity => true,
        Route::Revolved => match curve {
            Curve::Circle(_) => false,
            Curve::Line(l) => !translated(surface, l, interval, d),
            _ => true,
        },
        Route::Closed => is_bent(surface, curve),
        _ => false,
    }
}

/// Whether the offset of `surface`, an analytic one, is no affine map of space on it: a cone's or a
/// torus's.
const fn bends(surface: &Surface) -> bool {
    matches!(surface, Surface::Cone(_) | Surface::Torus(_))
}

/// Whether the offset of `surface` bends `curve`, an edge on it: one that is neither a line nor a
/// circle on a cone or torus, a hole's rim say. Its image has no closed form and is fitted from its
/// pcurve ([`spline_rim::kept_image`](crate::spline_rim::kept_image)).
pub(crate) const fn is_bent(surface: &Surface, curve: &Curve) -> bool {
    bends(surface) && !matches!(curve, Curve::Line(_) | Curve::Circle(_))
}

/// Whether the offset by `d` mm of a revolution ([`revolution_axis`]) is proved to move every
/// point of its line `l` over `interval` by one vector, to [`IMAGE`] mm: a meridian of a cylinder
/// or cone, or a line across a flat part.
///
/// At the line's point `p` the surface holds the line's direction `c` and the parallel's
/// `z x (p - o)`, `z` the axis's direction and `o` a point of it, so its normal is along
/// `N = c x (z x (p - o))`. `N` is linear along the line: its direction turns one way from one
/// end's to the other's and never leaves the angle between them, so the two ends' unit normals
/// apart by `t` bound the difference between any two moves by `|d| t`.
///
/// All of it is enclosed from the line and the axis as they are stored, so what an end's point
/// loses where a far origin and a long way along the line cancel is counted. So is the rounding
/// of the line's image as [`certified_image`] stores it: that of the point its move is read at,
/// and of the moved origin. A line or an axis stored so far off that this is not proved is
/// fitted. The axis is the one the surface is read by: a net's own distance from its revolution
/// is not counted here.
fn translated(surface: &Surface, l: &Line, interval: Extent1d, d: f64) -> bool {
    let Some((o, z)) = revolution_axis(surface) else {
        return false;
    };
    let lift = |v: Vec3| v.map(Ivl::from);
    let (o, z, c) = (lift(o.to_vec()), lift(z), lift(l.direction()));
    let start = l.point_over(Ivl::from(interval.min())).to_vec();
    let end = l.point_over(Ivl::from(interval.max())).to_vec();
    let [Some(n0), Some(n1)] = [start, end].map(|p| {
        let n = c.cross(z.cross(p - o));
        let length = (n.x.square() + n.y.square() + n.z.square()).sqrt();
        length.is_positive().then(|| n / length)
    }) else {
        return false;
    };
    let turn = n0 - n1;
    let apart = (turn.x.square() + turn.y.square() + turn.z.square()).sqrt();
    let size = |v: Vec3| Ivl::from(v.x.abs()) + Ivl::from(v.y.abs()) + Ivl::from(v.z.abs());
    let width = |x: Ivl| Ivl::from(x.hi) - Ivl::from(x.lo);
    let d = Ivl::from(d.abs());
    let stored = width(start.x)
        + width(start.y)
        + width(start.z)
        + (size(l.origin().to_vec()) + d) * Ivl::from(f64::EPSILON);
    // ends turned further than this may be opposite, with `N` through zero between them
    apart.hi < 1.0 && (d * apart + stored).hi <= IMAGE
}

/// The fitted image ([`rail::image`]) of the edge whose use runs along `pcurve` over `over`,
/// on the offset `surface` reached through `map`, with its certified gap: a thickened
/// sheet's layer takes an edge on a procedural face's offset as `offset_sheets` does (row
/// `PF5015`). `None` where the rail refuses.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`], the fit's.
pub(crate) fn rail_image(
    surface: &Surface,
    map: &UvMap,
    pcurve: &Curve2,
    over: Extent1d,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<crate::spline_rim::Fitted>, OffsetError> {
    match rail::image(surface, map, pcurve, over, aim, budget, stop) {
        Ok(fit) => Ok(Some(crate::spline_rim::Fitted {
            curve: fit.curve,
            bound: fit.recorded,
        })),
        Err(Rail::Fit(e)) => OffsetError::of_spent(e.kind()).map_or(Ok(None), Err),
        Err(_) => Ok(None),
    }
}

/// The offset surface's point for the source's `uv`.
fn point_image(made: &FaceOffset, uv: Point2) -> Point3 {
    made.offset.surface.point(made.offset.map.apply(uv))
}

/// The image of a source edge's `curve` over `interval` on the offset surface, proved in
/// closed form: the offset moves a point `x` of the source `surface` to `x + d n(x)`, so for
/// the pairs below the image of a line or circle is again one, at the same parameter, and is
/// built from the source curve and the image `start'` of its start point (the surface step's
/// own, through the face's pcurve). Nothing is sampled.
///
/// | surface | curve | image |
/// |---|---|---|
/// | plane | line, circle | translated by `start' - start` |
/// | cylinder | ruling (parallel to the axis) | translated |
/// | cone | ruling (through the apex) | translated: the normal is constant along it |
/// | cylinder, cone, torus | circle about the axis | centre moved along the axis, radius changed, by the start's move in its meridian |
/// | sphere | any circle | scaled about the centre by `|start' - c| / |start - c|` |
/// | torus | meridian circle (the tube's) | scaled about its own centre |
/// | revolution ([`revolution_axis`]) | circle about the axis | as on a cylinder |
/// | revolution | circle in a plane through the axis (a meridian) | scaled about its own centre |
/// | revolution | line whose normals are proved one vector ([`translated`]) | translated |
/// | plane | any other curve | translated ([`similar_image`]) |
/// | sphere | any other curve | scaled about the centre ([`similar_image`]) |
/// | cylinder | any other curve | scaled square to the axis, about it ([`similar_image`]) |
///
/// Every other pair is [`EdgeImage::Off`] (a torus's Villarceau circle, a circle on a
/// cylinder or cone that is not about the axis, a line on a sphere or torus): its image is
/// not a line or circle, or the pair is not an edge of the surface. The structural tests
/// (parallel, on the axis, in a meridian plane) hold to [`IMAGE`] of the curve's size, the
/// resolution the body's own validity check applies to the edge lying on its surface.
pub(crate) fn certified_image(
    surface: &Surface,
    curve: &Curve,
    interval: Extent1d,
    moved_start: Point3,
) -> Result<(Curve, Extent1d), EdgeImage> {
    let start = curve.point(interval.min());
    let delta = moved_start - start;
    let off = |s: &'static str, c: &'static str| EdgeImage::Off {
        surface: s,
        curve: c,
    };
    let sname = surface_name(surface);
    let image = match curve {
        Curve::Line(l) => {
            let ruling = match surface {
                Surface::Plane(_) => true,
                Surface::Cylinder(k) => parallel(l.direction(), *k.frame().z()),
                Surface::Cone(k) => {
                    let apex = k.frame().origin()
                        + *k.frame().z() * (k.sense().sign() * -k.radius().mm() / k.slope());
                    through(l.origin(), l.direction(), apex)
                }
                _ => translated(surface, l, interval, delta.length()),
            };
            if !(ruling && delta.length().is_finite()) {
                return Err(off(sname, "line"));
            }
            Curve::Line(
                Line::new(l.origin() + delta, l.direction()).map_err(|_| off(sname, "line"))?,
            )
        }
        Curve::Circle(c) => circle_image(surface, c, start, moved_start)
            .ok_or_else(|| off(sname, "circle"))
            .map(Curve::Circle)?,
        _ => {
            let (image, shift) = similar_image(surface, curve, start, moved_start)?;
            let interval = shift
                .extent(interval)
                .ok_or_else(|| off(sname, "ellipse"))?;
            return Ok((image, interval));
        }
    };
    Ok((image, interval))
}

/// The image of a curve that is not a line or circle on a plane, sphere or cylinder, whose
/// offset is an affine map of space on the surface: a plane's moves every point by
/// `start' - start`, a sphere's scales every point about the centre by
/// `|start' - c| / |start - c|` (the normal at `x` is `(x - c) / R`, so
/// `x + d n(x) = c + (x - c)(R + d) / R`), and a cylinder's scales every point's part square
/// to the axis by `|start' - a| / |start - a|`, `a` its foot on the axis (the normal at `x` is
/// `(x - a) / R`, so `x + d n(x) = a + (x - a)(R + d) / R`, the axial part kept; row
/// `PF2760`, the weld sheets on a tube). The curve mapped by it is the exact image at the same
/// parameter (row `PF1466`): a NURBS curve's control points are mapped, its knots and weights
/// kept ([`Curve::transformed`]). An ellipse's image is told from its own longer axis, which the
/// rounding of its frame can turn a little against the image of the old one, and the rounder the
/// ellipse the more: the shift of its angle is given with it, for the caller to move the interval by.
/// Any other curve whose parameter would shift is refused. Every other surface is [`EdgeImage::Kind`]: its offset bends
/// the curve, so the image is fitted elsewhere or refused.
fn similar_image(
    surface: &Surface,
    curve: &Curve,
    start: Point3,
    moved: Point3,
) -> Result<(Curve, ParamShift), EdgeImage> {
    let kind = match curve {
        Curve::Ellipse(_) => "ellipse",
        Curve::Parabola(_) => "parabola",
        Curve::Hyperbola(_) => "hyperbola",
        Curve::Nurbs(_) => "nurbs curve",
        _ => "curve",
    };
    let refuse = || EdgeImage::Kind { kind };
    let map = match surface {
        Surface::Plane(_) => Affine::translation(moved - start),
        Surface::Sphere(k) => {
            let c = k.frame().origin();
            let (a, b) = (start - c, moved - c);
            let factor = b.length() / a.length();
            let same_way = a.dot(b) > 0.0 && a.cross(b).length() <= IMAGE * a.length() * b.length();
            if !(same_way && factor.is_finite() && factor > 0.0) {
                return Err(EdgeImage::Off {
                    surface: "sphere",
                    curve: kind,
                });
            }
            Affine::uniform_scaling(c, factor).map_err(|_| refuse())?
        }
        Surface::Cylinder(k) => {
            let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
            let square = |p: Point3| {
                let v = p - o;
                v - z * v.dot(z)
            };
            let (a, b) = (square(start), square(moved));
            let factor = b.length() / a.length();
            let same_way = a.dot(b) > 0.0 && a.cross(b).length() <= IMAGE * a.length() * b.length();
            let level = (moved - start).dot(z).abs() <= IMAGE * (moved - start).length();
            if !(same_way && level && factor.is_finite() && factor > 0.0) {
                return Err(EdgeImage::Off {
                    surface: "cylinder",
                    curve: kind,
                });
            }
            // `A = factor I + (1 - factor) z zT` about the axis's point `o`.
            let col = |e: Vec3| e * factor + z * ((1.0 - factor) * z.dot(e));
            let (x, y, w) = (col(Vec3::X), col(Vec3::Y), col(Vec3::Z));
            let shift = o.to_vec() - (x * o.x + y * o.y + w * o.z);
            Affine::from_axes(x, y, w, shift.to_point())
        }
        _ => return Err(refuse()),
    };
    match curve.transformed(&map) {
        // Every point goes to its own image: at its own parameter, or an ellipse's at the shifted one.
        Ok((image, shift)) if shift == ParamShift::NONE || matches!(curve, Curve::Ellipse(_)) => {
            Ok((image, shift))
        }
        _ => Err(refuse()),
    }
}

fn surface_name(s: &Surface) -> &'static str {
    match s {
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Cone(_) => "cone",
        Surface::Sphere(_) => "sphere",
        Surface::Torus(_) => "torus",
        _ => "surface",
    }
}

/// Whether `a` and `b` are parallel (or opposite) to [`IMAGE`].
fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= IMAGE * a.length() * b.length()
}

/// Whether the line `origin + t dir` passes through `p`, to [`IMAGE`] of its distance.
fn through(origin: Point3, dir: Vec3, p: Point3) -> bool {
    let d = p - origin;
    d.length() <= IMAGE || d.cross(dir).length() <= IMAGE * d.length().max(1.0) * dir.length()
}

/// The circle `c`'s image, its frame and parameter kept (so each point moves to the image
/// of that point), where the surface's offset takes it to a circle: see [`certified_image`].
fn circle_image(surface: &Surface, c: &Circle, start: Point3, moved: Point3) -> Option<Circle> {
    let (f, r) = (c.frame(), c.radius().mm());
    let (centre, axis_c) = (f.origin(), *f.z());
    let scale = 1.0_f64
        .max(r)
        .max(centre.max_dimension())
        .max(start.max_dimension());
    let about = |s: Point3| {
        // Scaled about `s` by the ratio of the start's distances.
        let (a, b) = (start - s, moved - s);
        let k = b.length() / a.length();
        let same_way = a.dot(b) > 0.0 && a.cross(b).length() <= IMAGE * a.length() * b.length();
        (same_way && k.is_finite() && k > 0.0).then(|| (s + (centre - s) * k, r * k))
    };
    let about_axis = |o: Point3, z: Vec3| {
        // Coaxial: the plane is across the axis and the centre on it.
        let on_axis =
            parallel(axis_c, z) && (centre - o).cross(z).length() <= IMAGE * scale * z.length();
        if !on_axis {
            return None;
        }
        // The start moves in its meridian plane: along the radius and the axis.
        let z = z.normalized()?;
        let shift = z.as_vec() * (moved - start).dot(*z);
        let centre2 = centre + shift;
        let (e0, e1) = (start - centre, moved - centre2);
        let radial_ok = e1.dot(*z).abs() <= IMAGE * scale
            && e0.dot(e1) > 0.0
            && e0.cross(e1).length() <= IMAGE * e0.length() * e1.length();
        radial_ok.then(|| (centre2, e1.length()))
    };
    let (centre2, radius2) = match surface {
        Surface::Plane(_) => {
            // A translation.
            (centre + (moved - start), r)
        }
        Surface::Cylinder(k) => about_axis(k.frame().origin(), *k.frame().z())?,
        Surface::Cone(k) => about_axis(k.frame().origin(), *k.frame().z())?,
        Surface::Sphere(k) => about(k.frame().origin())?,
        Surface::Torus(k) => {
            let (o, z) = (k.frame().origin(), *k.frame().z());
            if let Some(x) = about_axis(o, z) {
                x
            } else {
                // The tube's circle: its centre is on the core circle (distance `R` from the
                // axis, in the equator), its plane holds the axis and the radius is the tube's.
                let d = centre - o;
                let perp = d - z * d.dot(z);
                let on_core = d.dot(z).abs() <= IMAGE * scale
                    && (perp.length() - k.major().mm()).abs() <= IMAGE * scale
                    && (r - k.minor().mm()).abs() <= IMAGE * scale;
                let holds_axis =
                    axis_c.dot(z).abs() <= IMAGE && axis_c.dot(perp).abs() <= IMAGE * perp.length();
                if !(on_core && holds_axis) {
                    return None;
                }
                about(centre)?
            }
        }
        _ => {
            let (o, z) = revolution_axis(surface)?;
            if let Some(x) = about_axis(o, z) {
                x
            } else {
                // A meridian: its plane holds the axis, and so the normals along it.
                let holds_axis = axis_c.dot(z).abs() <= IMAGE * z.length()
                    && (o - centre).dot(axis_c).abs() <= IMAGE * scale;
                if !holds_axis {
                    return None;
                }
                about(centre)?
            }
        }
    };
    if !(radius2.is_finite() && radius2 > 0.0) {
        return None;
    }
    let frame = Frame::new(centre2, axis_c, *f.x())?;
    Circle::new(frame, Length::from_mm(radius2), c.sense()).ok()
}

impl scx_brep::Located for DefectCause {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Finish(c0) => c0.loci(),
            Self::Cut(_) | Self::Full | Self::Absent | Self::FaceLost { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for OffsetSheetsError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Faces(c0) => c0.loci(),
            Self::NeedsEdgeCurves { face, .. } | Self::SidesCross { face, .. } => face.loci(),
            Self::Edge { face, edge, .. } => [face.loci(), edge.loci()].concat(),
            Self::Pcurves { face, cause } => [face.loci(), cause.loci()].concat(),
            Self::Corner { edge, faces, why } => {
                [edge.loci(), faces[0].loci(), faces[1].loci(), why.loci()].concat()
            }
            Self::FacesCross { faces, at } => {
                let mut on = [faces[0].loci(), faces[1].loci()].concat();
                on.extend(at.iter().flat_map(scx_brep::Located::loci));
                on
            }
            Self::Stitch(c0) => c0.loci(),
            Self::Defect(c0) => c0.loci(),
            Self::NoFaces | Self::NotAim { .. } | Self::Check(_) => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_curve::Ellipse;
    use scx_num::fmath;
    use scx_surface::{Sphere, Torus};

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn circle(origin: Point3, z: Vec3, x: Vec3, r: f64) -> Curve {
        let f = Frame::new(origin, z, x).unwrap();
        Curve::Circle(Circle::new(f, mm(r), Sense::Forward).unwrap())
    }

    fn iv() -> Extent1d {
        Extent1d::new(0.0, core::f64::consts::TAU).unwrap()
    }

    /// A torus's tube circle at azimuth 0.7 grows into the tube's circle of radius `r + d`
    /// about the same centre: every point of the image is on the offset torus, from the
    /// closed form alone.
    #[test]
    fn a_torus_meridian_scales_about_its_centre() {
        let (big, r, d) = (5.0, 2.0, 0.5);
        let t = Surface::Torus(Torus::new(Frame::WORLD, mm(big), mm(r), Sense::Forward).unwrap());
        let (s, c) = fmath::sin_cos(0.7);
        let (radial, centre) = (Vec3::new(c, s, 0.0), Point3::new(big * c, big * s, 0.0));
        let tube = circle(centre, Vec3::new(-s, c, 0.0), radial, r);
        let moved = centre + radial * (r + d);
        let (img, _) = certified_image(&t, &tube, iv(), moved).unwrap();
        let Curve::Circle(k) = img else {
            panic!("a circle")
        };
        assert!((k.radius().mm() - (r + d)).abs() < 1e-12);
        assert!((k.frame().origin() - centre).length() < 1e-12);
        for i in 0..9 {
            let p = k.point(f64::from(i) * 0.7);
            let rho = fmath::hypot(p.x, p.y);
            assert!(((rho - big) * (rho - big) + p.z * p.z - (r + d) * (r + d)).abs() < 1e-11);
        }
    }

    /// A sphere's small circle scales about the centre: its image lies on the sphere of
    /// radius `R + d`, and the line (which no sphere holds) and a circle across a torus's
    /// tube that is neither a parallel nor a meridian are `Off`, by kind.
    #[test]
    fn a_sphere_circle_scales_and_the_rest_are_off_by_name() {
        let (rad, d) = (6.0, 1.5);
        let sph = Surface::Sphere(Sphere::new(Frame::WORLD, mm(rad), Sense::Forward).unwrap());
        let (h, z) = (2.0, Vec3::new(0.0, 0.0, 1.0));
        let ring = (rad * rad - h * h).sqrt();
        let small = circle(Point3::new(0.0, 0.0, h), z, Vec3::new(1.0, 0.0, 0.0), ring);
        let start = Point3::new(ring, 0.0, h);
        let k = (rad + d) / rad;
        let moved = Point3::new(start.x * k, 0.0, start.z * k);
        let (img, _) = certified_image(&sph, &small, iv(), moved).unwrap();
        let Curve::Circle(c) = img else {
            panic!("a circle")
        };
        for i in 0..9 {
            let p = c.point(f64::from(i) * 0.7);
            assert!((p.to_vec().length() - (rad + d)).abs() < 1e-11);
        }

        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        assert_eq!(
            certified_image(&sph, &line, unit, Point3::new(1.0, 0.0, 0.0)).unwrap_err(),
            EdgeImage::Off {
                surface: "sphere",
                curve: "line"
            }
        );
        let t = Surface::Torus(Torus::new(Frame::WORLD, mm(5.0), mm(2.0), Sense::Forward).unwrap());
        let slanted = circle(
            Point3::ORIGIN,
            Vec3::new(0.0, -0.3, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
            5.0,
        );
        assert_eq!(
            certified_image(&t, &slanted, iv(), Point3::new(5.5, 0.0, 0.0)).unwrap_err(),
            EdgeImage::Off {
                surface: "torus",
                curve: "circle"
            }
        );
    }

    /// The section of a cylinder of radius 100 m that leans by 0.0003, nearly round: an arc of it moved
    /// out by a tenth starts and ends where the arc's own ends go. Told from its principal axes it keeps
    /// its angles. Told from axes turned by 0.001 in its plane, a curve within 4.5e-6 mm of the cylinder,
    /// its image is told from other axes, and the ends are right only at the shifted angles.
    #[test]
    fn an_ellipses_arc_keeps_its_ends_where_its_image_is_told_from_turned_axes() {
        use scx_surface::Cylinder;
        let (r, lean) = (1e5, 3e-4);
        let (s, c) = fmath::sin_cos(0.12);
        let normal = Vec3::new(-lean * c, -lean * s, 1.0);
        let long = mm(r * (1.0 + lean * lean).sqrt());
        let wall = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(r), Sense::Forward).unwrap());
        let out = |p: Point3| Point3::new(p.x * 1.1, p.y * 1.1, p.z);
        for turn in [0.0, 1e-3] {
            let (sn, cs) = fmath::sin_cos(turn);
            let x = Vec3::new(c, s, lean) * cs + Vec3::new(-s, c, 0.0) * sn;
            let frame = Frame::new(Point3::ORIGIN, normal, x).unwrap();
            let rim = Curve::Ellipse(Ellipse::new(frame, long, mm(r), Sense::Forward).unwrap());
            for (a, b) in [(0.0, 1.0), (1.3, 4.0), (0.0, core::f64::consts::TAU)] {
                let over = Extent1d::new(a, b).unwrap();
                let (image, iv) = certified_image(&wall, &rim, over, out(rim.point(a))).unwrap();
                assert_eq!(iv == over, turn == 0.0, "turn {turn}: {iv:?}");
                for (at, from) in [(iv.min(), a), (iv.mid(), over.mid()), (iv.max(), b)] {
                    let miss = (image.point(at) - out(rim.point(from))).length();
                    assert!(miss < 1e-9, "{turn}, {a} to {b} at {from}: {miss:e}");
                }
            }
        }
    }

    /// The revolution of the segment `a b` about the axis along z stored at the height `z`, and
    /// the line of the segment.
    fn turned(a: Point3, b: Point3, z: f64) -> (Surface, Curve) {
        use scx_surface::{Procedural, Revolution};
        let g = Curve::Line(Line::through(a, b).unwrap());
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let r = Revolution::new(&g, over, Point3::new(0.0, 0.0, z), Vec3::new(0.0, 0.0, 1.0));
        let s = Procedural::new(r.unwrap()).unwrap();
        (Surface::Procedural(std::sync::Arc::new(s)), g)
    }

    /// Row PF7472: a line of a revolution with one normal along it (a cone's meridian, a line of
    /// a flat part) is moved as it is, wherever on its axis the axis is stored.
    #[test]
    fn a_revolutions_straight_meridian_is_moved_as_it_is() {
        for z in [0.0, 1000.0] {
            let (a, b) = (Point3::new(3.0, 0.0, 0.0), Point3::new(4.0, 0.0, 2.0));
            let (cone, meridian) = turned(a, b, z);
            let over = Extent1d::new(0.0, 1.0).unwrap();
            assert!(
                !fitted_on(Route::Revolved, &cone, &meridian, over, 1.5),
                "{z}"
            );
            // the cone's normal along that meridian, (2, 0, -1) / sqrt 5
            let step = Vec3::new(2.0, 0.0, -1.0) * (1.5 / 5.0_f64.sqrt());
            let start = meridian.point(0.0);
            let (img, on) = certified_image(&cone, &meridian, over, start + step).unwrap();
            assert_eq!(on, over);
            for t in [0.0, 0.5, 1.0] {
                assert!((img.point(t) - (meridian.point(t) + step)).length() < 1e-12);
            }
            let (disc, across) = turned(Point3::new(1.0, 0.5, 7.0), Point3::new(3.0, 1.0, 7.0), z);
            let over = Extent1d::new(0.0, 1.0).unwrap();
            assert!(
                !fitted_on(Route::Revolved, &disc, &across, over, 1.5),
                "{z}"
            );
        }
    }

    /// Row PF7472: a line skew to the axis has normals that turn along it, and takes the fitted
    /// image. Which point of the axis is stored does not decide it: the segment from
    /// `(0, 0.01, 0)` by `(0.01, 0, 0.01)` has the end normals `(0, 1, 0)` and
    /// `(1, 1, -1) / sqrt 3`, and a plane test scaled by the distance to a stored point 1.7e7
    /// away took it for a meridian. One a hair skew is fitted once the two moves differ.
    #[test]
    fn a_skew_ruling_is_fitted_wherever_the_axis_is_stored() {
        use scx_surface::{Procedural, Revolution};
        for z in [0.0, -1000.0, -16_777_216.0] {
            let (a, b) = (Point3::new(0.0, 0.01, 0.0), Point3::new(0.01, 0.01, 0.01));
            let (s, ruling) = turned(a, b, z);
            let over = Extent1d::new(0.0, 1.0).unwrap();
            for d in [0.001, -1.0] {
                assert!(fitted_on(Route::Revolved, &s, &ruling, over, d), "{z} {d}");
                let moved = a + Vec3::new(0.0, d, 0.0);
                assert!(
                    certified_image(&s, &ruling, over, moved).is_err(),
                    "{z} {d}"
                );
            }
        }
        // Its origin is far off and its trim near the axis, `2^19` along it: a product's last
        // place, `2^-34`, is lost where the two cancel. The ends' normals differ by 4e-9 along
        // `(-1, 1, 0)`; from the rounded points they seem to by 3e-11.
        let (far, e, r) = (524_288.0, 1.0 / 17_179_869_184.0, 1.0 / 256.0);
        let a = far + 1.0;
        let l = Line::new(
            Point3::new(r - a - far * e, r - a, -a),
            Vec3::new(1.0 + e, 1.0, 1.0),
        );
        let l = Curve::Line(l.unwrap());
        let over = Extent1d::new(a, a + 1.0).unwrap();
        let r = Revolution::new(&l, over, Point3::ORIGIN, Vec3::Z).unwrap();
        let s = Surface::Procedural(std::sync::Arc::new(Procedural::new(r).unwrap()));
        assert!(fitted_on(Route::Revolved, &s, &l, over, 1.0));
        // 10 out and 10 long, leaning `e` sideways: the end normals `e / 10` radians apart
        for (e, fit) in [(1e-6, true), (1e-10, false)] {
            let (s, l) = turned(Point3::new(10.0, 0.0, 0.0), Point3::new(10.0, e, 10.0), 0.0);
            let over = Extent1d::new(0.0, 1.0).unwrap();
            assert_eq!(fitted_on(Route::Revolved, &s, &l, over, 1.0), fit, "{e}");
        }
    }

    /// Row PF1466: a spline rim on a sphere goes to its scaling about the centre and on a
    /// plane to its translation, each point to its own image at the same parameter; row
    /// PF2760: on a cylinder to its scaling square to the axis. On a torus (whose offset bends
    /// it) it stays refused by kind.
    #[test]
    fn a_spline_on_a_sphere_plane_or_cylinder_moves_by_the_affine_map() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        use scx_surface::{Cylinder, Plane};
        use std::sync::Arc;
        let (rad, d) = (52.5, 0.03);
        let pts = vec![
            [14.9, 0.0, 47.7],
            [14.9, 1.0, 47.7],
            [14.0, 2.0, 48.0],
            [13.0, 2.6, 48.2],
        ];
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 2.0]).unwrap();
        let w = Some(vec![1.0, 0.9, 0.8, 1.0]);
        let spline = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, w).unwrap()));
        let span = Extent1d::new(0.0, 2.0).unwrap();
        let start = spline.point(0.0);
        let sph = Surface::Sphere(Sphere::new(Frame::WORLD, mm(rad), Sense::Forward).unwrap());
        let k = (start.to_vec().length() + d) / start.to_vec().length();
        let (img, iv) =
            certified_image(&sph, &spline, span, Point3::ORIGIN + start.to_vec() * k).unwrap();
        assert_eq!(iv, span);
        for i in 0..=8 {
            let t = f64::from(i) * 0.25;
            let want = Point3::ORIGIN + spline.point(t).to_vec() * k;
            assert!((img.point(t) - want).length() < 1e-12);
        }

        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let shift = Vec3::new(0.0, 0.0, d);
        let (img, _) = certified_image(&plane, &spline, span, start + shift).unwrap();
        for i in 0..=8 {
            let t = f64::from(i) * 0.25;
            assert!((img.point(t) - (spline.point(t) + shift)).length() < 1e-12);
        }

        // Row PF2760: on a cylinder about Z, every point's part square to the axis scaled by
        // the start's; a start moved along the axis is no offset of it.
        let cyl = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(rad), Sense::Forward).unwrap());
        let square = |p: Point3| Vec3::new(p.x, p.y, 0.0);
        let k = (square(start).length() + d) / square(start).length();
        let moved = start + square(start) * (k - 1.0);
        let (img, iv) = certified_image(&cyl, &spline, span, moved).unwrap();
        assert_eq!(iv, span);
        for i in 0..=8 {
            let t = f64::from(i) * 0.25;
            let p = spline.point(t);
            let want = Point3::new(p.x * k, p.y * k, p.z);
            assert!((img.point(t) - want).length() < 1e-12);
        }
        assert_eq!(
            certified_image(&cyl, &spline, span, start + shift).unwrap_err(),
            EdgeImage::Off {
                surface: "cylinder",
                curve: "nurbs curve"
            }
        );
        let torus =
            Surface::Torus(Torus::new(Frame::WORLD, mm(rad), mm(5.0), Sense::Forward).unwrap());
        assert_eq!(
            certified_image(&torus, &spline, span, start + shift).unwrap_err(),
            EdgeImage::Kind {
                kind: "nurbs curve"
            }
        );
    }
}
