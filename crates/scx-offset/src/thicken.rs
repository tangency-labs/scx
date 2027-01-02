// Written for solidcorex. Apache-2.0.
//! The thicken (research 80 §6e, row `OF5`; research 74 §91, row `CO11`): [`thicken`]
//! makes a sheet into a solid of one thickness.
//!
//! **Built:** a connected, orientable sheet of any number of faces on any surface
//! `offset_surfaces` offsets, whose faces face one way: neighbours run along every edge they
//! share in opposite senses, so the faces' natural normals are one side ("up"), which `Out`
//! names. A sheet whose faces face different ways is refused, naming two of them
//! ([`SheetWhy::FacingApart`], the pin's `thicken`, row `PF3086`): a one-way growth honours
//! only one of their sides. The solid is the sheet swept along
//! up between two heights, built as two layers and the walls between them:
//!
//! - each layer's faces are the sheet's faces offset (in closed form for the analytic
//!   kinds, a certified fit otherwise);
//! - an edge where two faces meet smoothly (or a seam) is the image of the edge on the
//!   offset; an edge where they meet at an angle (a crease) is the line where the two
//!   offset planes meet ([`Join::Extend`]), or, between faces not both planes, the closed-form
//!   curve (a line, circle or ellipse) where their offsets meet (row `PF1049`), its ends on
//!   the wall plane at the rim or on a third face's offset plane;
//! - a face on a spline (a NURBS or procedural surface) is put on its offset's certified net,
//!   and its edges on the net's iso curves where they lie on iso lines of the face, a rim off
//!   them on the net at its pcurve (exact on a line, else a certified fit; row `PF718`)
//!   (`crate::spline_rim`);
//! - each rim edge has a wall, the surface its face's normal sweeps along it: a plane on a
//!   line, and on a circle a cylinder (normal parallel to the axis), a plane (normal
//!   radial) or a cone (between). On a spline face's rim it is a plane where the rim and its
//!   normals are in one, else the ruled surface between the rim's two images. Consecutive
//!   rim edges whose walls are one plane share one wall face, so a bracket's side is one face
//!   across its crease.
//!
//! A closed sheet (no rim) bounds a void: the inner layer faces a cavity. Where the sheet's record
//! already parts the space inside from the outside (a solid with its material taken out, rows
//! `PF11421`, `PF11450`), the sheet is not built in layers: it is the shell of the solid it encloses
//! ([`crate::closed`]). The records carry
//! their lineage: the new layer's records are [`Origin::Offset`] of the sheet's, each wall
//! [`Origin::Edge`] of its first rim edge and each edge between the layers
//! [`Origin::Vertex`] of its vertex. [`Thicken::Both`] moves the sheet's own records to the
//! low layer (modified, not created).
//!
//! Spline faces may be on several surfaces, or beside faces of other kinds (row `PF715`): each
//! surface's faces are proved clear of themselves swept (`crate::sweep`) and the built solid is
//! checked for faces crossing, as any sheet not on one surface is. A crease between a spline
//! face and another is met on their nets by the general intersector, its image's pcurves
//! fitted.
//!
//! A sheet with an edge of three or more faces, a floor with a rib on it, is thickened as one
//! piece where the wall is the same on both sides (row `PF7243`, `crate::shared_edge`), and one
//! whose walls pair into bends round the edge with any wall (row `PF12774`).
//!
//! **Not built** (research 74 §91 Open): a crease whose offsets meet past a spline face's
//! net (the convex side of a crease beside a spline face: the net is not extended); a spline
//! face's smooth edge or seam off its iso lines; a crease sharp over part of its length only
//! (the hood corner's, smooth at its ends);
//! a crease ending at a vertex that is not met by a plane, or a closed crease met by more than
//! smooth edges (one met only by its faces' seams, as round a ring of polygonal section, ends
//! where a seam's image crosses its image, row `PF2720`); [`Join::Round`]; a layer whose topology changes
//! (a face collapsing, an edge turning back) is refused, not trimmed, except for a sheet
//! of revolution, which is read in a meridian half-plane instead
//! (`thick_section`: a bend thickened toward its centre past its radius), and a face whose
//! offset collapses whole that is a strip between two neighbours with an open edge at each
//! end (a bend of an open sheet thickened toward its axis by its radius or more, row
//! `PF5727`, the pin's `collapsed_faces` and `side_walls_to_apexes`): the layer has no face
//! for it, its neighbours' offsets meet in a crease across it, and each open edge's wall closes
//! on the apex where that crease meets the wall. Its neighbours may be spline faces (their
//! crease met as any spline crease's, row `PF5777`), and a [`Thicken::Both`] whose kept layer
//! collapses and whose new layer does not keeps the new one instead (scx's choice: the pin's
//! symmetric thicken takes a fixed half step back and shells across; scx keeps whichever
//! layer keeps every face, at either sign and unequal distances). Its open edges' walls must
//! be surfaces known from the sheet (a plane or cone through the apex) or ruled: a ruled open
//! wall (a bend cut by a tilted plane, row `PF5880`) is the cone over the rim to the apex, as
//! the pin's `build_side_wall_to_apex` builds every such wall. A spline strip (row
//! `PF5878`), a collapse on both layers, or any other collapsing face stays the collapse's
//! refusal.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::BodyqError;
use scx_brep::op::{Cx, Done, Raise, Report, Warning, WarningKind, record_owed};
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, FaceRecord, FaceSide, Fin,
    FirstUses, Given, LoopRecord, Origin, RegionId, ShellId, ShellRecord, UseGeom, UvSide,
    VertexId, VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, BoundSite, Debts, DecisionSite, Mark, Owed, Recorded};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::invert::Foot;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    Cone, Cylinder, OffsetError as SurfaceOffsetError, Plane, Surface, SurfaceError, UvMap,
    WholeBox,
};

use crate::between::read;
use crate::closed;
use crate::error::{
    JoinWhy, OffsetDefect, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
    Part, SheetWhy,
};
use crate::join::{Join, gate, gate_except};
use crate::sheets::{carried, certified_image, fitted_on as sheets_fitted_on, is_bent, rail_image};
use crate::spline_rim::{self, Image, Kept, Place, WallEdges, is_spline, kept_image};
use crate::stations::{
    Far, Parting, breaks_and_middles, moved_breaks, near_tangent_meet, parting, sampled_record,
    station_meet,
};
use crate::surface::{Apex, clamped, fold_on, offset_with};
use crate::sweep::{self, Sweeps};
use crate::thick_tip::{self, Tip};

/// Which way, and how far, a sheet is thickened: along its up side (`Out`: the faces'
/// natural normals, which face one way), against it (`In`), or both.
///
/// **A sheet that records its inside.** Where every face lies between one shell of the outside and one
/// shell of another empty region (a solid with its material taken out, or its faces stitched), the up
/// side is the outside, whichever way the faces look: after a mirror or a turn of the normals `Out`
/// still adds outside, and in a bore, which is outside too, so the bore gets narrower. A closed sheet
/// with one shell round both sides of its faces records no inside, and its up side is its faces': a tube
/// swept or revolved until it closes looks outward as made, so `Out` adds outside; with its normals
/// turned `Out` adds inside (ruled: the caller who turns a sheet's normals chooses that side).
///
/// **Walls that make bends round one line** (four or more, none running on into another): the up side is
/// inside the bends, where each has less than a half turn between its walls, whichever way the faces look
/// and in whatever order they were stitched. A [`Thicken::Toward`] point does not say a side there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Thicken {
    /// The solid on the natural normal's side of the sheet, this thick; outside a sheet that records
    /// its inside.
    Out(Length),
    /// The solid on the other side, this thick; inside a sheet that records its inside.
    In(Length),
    /// The solid on the side of the sheet that `point` is on (read at the sheet's point
    /// nearest it), this thick. The side is named by a place, not by the surface's natural
    /// normal, so the result moves with the sheet: a mirror turns the natural normal to the
    /// image of the old back side (a sheet records no side of its own), but the image of
    /// `point` is on the image of the side. For a sheet that records its inside the side is the space
    /// `point` is in, inside or outside, wherever the sheet's nearest point to it is.
    Toward {
        /// A point off the sheet's plane, by more than the resolution; for a sheet that records its
        /// inside, off its faces.
        point: Point3,
        /// The thickness.
        thickness: Length,
    },
    /// The solid on both sides: `out` along the natural normal, `inside` against it; `out` outside
    /// and `inside` inside a sheet that records its inside.
    Both {
        /// The part along the natural normal, or outside.
        out: Length,
        /// The part against it, or inside.
        inside: Length,
    },
}

impl Thicken {
    /// The solid's span along the natural normal, from the sheet: `[low, high]`, mm.
    pub(crate) fn span(self) -> [f64; 2] {
        match self {
            Self::Out(t) => [0.0, t.mm()],
            Self::In(t) => [-t.mm(), 0.0],
            // The side is read at the sheet; the span is the thickness on the up side.
            Self::Toward { thickness, .. } => [0.0, thickness.mm()],
            Self::Both { out, inside } => [-inside.mm(), out.mm()],
        }
    }

    /// The parts as given, each of which must be finite and not negative.
    pub(crate) fn parts(self) -> [f64; 2] {
        match self {
            Self::Out(t) | Self::In(t) | Self::Toward { thickness: t, .. } => [t.mm(), t.mm()],
            Self::Both { out, inside } => [out.mm(), inside.mm()],
        }
    }
}

/// The result kind of [`thicken`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Thickened {}

impl scx_brep::op::NoSkips for Thickened {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// The sheet's one face and its plane's natural normal: a body of no solid, one face on a
/// plane, every edge a line or a circle used once.
pub(crate) fn one_plane(body: &Brep) -> Result<(FaceId, Vec3), OffsetError> {
    if body.regions().any(scx_brep::Region::is_solid) {
        return Err(OffsetError::NotSheet);
    }
    let count = body.faces().len();
    let face = match body.faces().next() {
        Some(f) if count == 1 => f,
        _ => return Err(sheet(SheetWhy::Faces { count })),
    };
    let Surface::Plane(pl) = face.surface() else {
        return Err(sheet(SheetWhy::NotPlane { face: face.id() }));
    };
    for edge in body.edges() {
        let kind = matches!(
            edge.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_) | Curve::Circle(_),
                ..
            }
        );
        if !kind || edge.fins().len() != 1 {
            return Err(sheet(SheetWhy::Edge { edge: edge.id() }));
        }
    }
    Ok((face.id(), pl.frame().z().as_vec()))
}

fn sheet(why: SheetWhy) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::Sheet(why))
}

fn defect() -> OffsetError {
    OffsetError::Defect(OffsetDefect::Geometry)
}

/// One layer of the sheet moved, or (a face collapsing in a sheet of revolution) the whole
/// thickened solid read from its meridian.
enum Moved {
    Layer(Box<Layer>),
    Whole(Box<Done<Thickened>>),
}

/// `sheet` made a solid `how` thick (module docs). `join` is how the offsets of two faces
/// meet across a sharp edge of the sheet: [`Join::Extend`] extends them until they meet;
/// [`Join::Round`] is refused.
///
/// The work in the report is one unit per record written (the sheet's own records, moved
/// back for [`Thicken::Both`], are not counted), and what looking for bends of two walls of different
/// heights was charged. For a sheet with an edge of three or more faces, or with such a bend, it
/// is that of its parts and of their unions, with the units reading the sheet and taking it apart
/// were charged; for a sheet that records its inside, all that its shell, offsets and differences
/// took, and the reads between them.
///
/// # Errors
///
/// - [`OffsetError::Thickness`] for a part not finite or negative, a total within the
///   resolution of zero, or a total within the section tolerance
///   ([`scx_surface::SECTION_TOL`]) where a rim's wall is ruled (its two sides would run
///   together); [`OffsetError::OtherDocument`]; [`OffsetError::NotSheet`] for a
///   body with a solid; [`OffsetError::SideOnPlane`] for a [`Thicken::Toward`] point on
///   the sheet;
/// - [`OffsetError::Faces`] for a face whose offset collapses (a cylinder, sphere or tube
///   thickened past its radius, a cone past its apex), unless the sheet is one of
///   revolution turning a whole turn whose thickened meridian is one region off the axis
///   (built from that), or the
///   face is a strip between two neighbours with open ends, mated across (module docs, row
///   `PF5727`), and
///   for a NURBS face whose offset is proved to fold on the face ([`Part::Fold`](crate::Part::Fold),
///   the pin's fold test, row `PF2686`);
/// - [`OffsetError::Unsupported`]: [`SheetWhy`] for a sheet not built, [`Join::Round`],
///   [`OffsetUnsupported::TopologyChanges`] where the thickened faces cross, an edge of the
///   offset turns back, or a spline sheet is not proved clear of itself (it folds, it meets
///   itself, or it comes within a few hundredths of doing so); also, before anything is
///   built, for a sphere or tube shrunk to a positive size whose rim would be no edge (an
///   open rim's ends within the zone), and for a closed rim of a shrunk cylinder, sphere or
///   tube read within the zone but not proved to collapse whole (row `PF5878`);
/// - [`OffsetError::NoRoom`] for a closed sheet thickened toward the space it encloses where
///   the thicken is refused otherwise and the room test finds no room for the wall
///   ([`crate::room`], the pin's `thicken_closed`, row `PF4474`);
/// - [`OffsetError::Exhausted`], [`OffsetError::Stopped`], [`OffsetError::Defect`].
pub fn thicken(
    sheet_body: &Brep,
    how: Thicken,
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    thicken_part(sheet_body, how, join, UnevenBends::Apart, cx)
}

/// What a thicken does with a bend one wall of which goes on past the other's end.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum UnevenBends {
    /// The sheet is taken apart at every such bend (`crate::uneven_bend`).
    Apart,
    /// It is refused, having no corner in the ordinary thicken: the sheet is a part of one taken apart
    /// already, so the two do not call each other without end.
    Refused,
}

/// [`thicken`] of a sheet or of a part of one, `uneven` handed on to the parts it is taken into.
pub(crate) fn thicken_part(
    sheet_body: &Brep,
    how: Thicken,
    join: Join,
    uneven: UnevenBends,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    // The arguments are checked on the sheet as given, before it is read again.
    arguments(sheet_body, how, join, *cx.doc)?;
    // One budget for the whole operation: the reading, the thicken and its gate draw on it.
    // The operation's own charges are noted on the scratch once, however it ends, for a
    // caller metering its budget across it ([`Cx::metered`]); the gate's, metered inside,
    // noted their own.
    let mut budget = cx.budget();
    let mut nested = 0;
    let mut made = metered_thicken(
        sheet_body,
        (how, join, uneven),
        &mut budget,
        &mut nested,
        cx,
    );
    // Three or more faces on an edge, found by the walk every sheet takes ([`one_way`]): the
    // sheet is thickened part by part and joined.
    if let Err(e) = &made
        && many_faced(sheet_body, e)
    {
        let as_said = (how, join, uneven);
        made = crate::shared_edge::thickened(sheet_body, as_said, &mut budget, &mut nested, cx);
    }
    cx.scratch
        .note_charged(budget.used().saturating_sub(nested));
    made
}

/// Whether `e` is the refusal of a sheet for an edge three or more of its faces meet in.
fn many_faced(body: &Brep, e: &OffsetError) -> bool {
    let OffsetError::Unsupported(OffsetUnsupported::Sheet(SheetWhy::Edge { edge })) = e else {
        return false;
    };
    (body.edge(*edge)).is_some_and(|e| crate::shared_edge::shared(&e))
}

/// [`thicken`] of a sheet whose arguments passed, on the operation's `budget`; `nested`
/// gains the work of the calls metered on it that noted their own.
fn metered_thicken(
    sheet_body: &Brep,
    (how, join, uneven): (Thicken, Join, UnevenBends),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    // The sheet's NURBS faces that are a plane, cone, cylinder or sphere are read as that
    // surface, every id kept, as the pin's thicken reads its input through
    // `CopyAndAddAnalytics` (row `PF5878`): a bend that is a rational net of a circular arc
    // is its cylinder, which collapses whole past its radius and is mated across. That
    // reading is geometry promotion (PF6194): with it disabled the sheet is thickened as given.
    let read_as = if cx.promotes() {
        scx_boolean::with_analytics(sheet_body, cx.doc, cx.settings.proofs, budget, cx.stop)
            .map_err(|e| match e.kind() {
                ErrorKind::Cancelled => OffsetError::Stopped,
                ErrorKind::Exhausted => OffsetError::Exhausted,
                _ => defect(),
            })?
    } else {
        None
    };
    let sheet_body = read_as.as_ref().unwrap_or(sheet_body);
    // A closed sheet that says what it encloses is the shell of that solid, with the shell's own
    // refusals, its room's among them.
    if let Some(region) = sheet_body.enclosed_region(|n| read(budget, n, cx.stop))? {
        return closed::thicken_closed(sheet_body, region, how, (budget, nested), cx);
    }
    let made = thickened(sheet_body, (how, join, uneven), budget, nested, cx);
    // The pin tests a closed sheet's room before an inward thicken (`thicken_closed`'s
    // `bare_room`, `NoRoom`); here the room is read only on the refusal path, so no thicken
    // that builds pays for it. Argument refusals, a round join, a defect, and running out
    // keep their own names, and so does a sheet that is not one piece facing one way: it has no
    // one inside to read the room of.
    match made {
        Err(e)
            if !many_faced(sheet_body, &e)
                && !matches!(
                    e,
                    OffsetError::Thickness { .. }
                        | OffsetError::OtherDocument
                        | OffsetError::NotSheet
                        | OffsetError::SideOnPlane { .. }
                        | OffsetError::Unsupported(
                            OffsetUnsupported::Join { .. }
                                | OffsetUnsupported::Sheet(
                                    SheetWhy::Pieces { .. }
                                        | SheetWhy::FacingApart { .. }
                                        | SheetWhy::NotOrientable { .. }
                                )
                        )
                )
                && !matches!(
                    e.kind(),
                    ErrorKind::Cancelled | ErrorKind::Exhausted | ErrorKind::Defect
                ) =>
        {
            match no_room(sheet_body, how, budget, cx)? {
                Some(no_room) => Err(no_room),
                None => Err(e),
            }
        }
        made => made,
    }
}

/// [`OffsetError::NoRoom`] where `sheet_body` is a closed sheet that `how` grows toward the
/// space it encloses and the room test ([`crate::room::wall_room`], on the solid the sheet
/// encloses, every face a wall) shows no room for that part of the thickness; `None` where
/// it shows room, or the sheet encloses no one region on one side of every face.
fn no_room(
    sheet_body: &Brep,
    how: Thicken,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<OffsetError>, OffsetError> {
    let faces: Vec<FaceId> = sheet_body.faces().map(scx_brep::Face::id).collect();
    // (a side the point does not name keeps the thicken's own refusal)
    let how = match side_of(sheet_body, &faces, how, budget, cx.stop) {
        Ok(how) => how,
        Err(e @ (OffsetError::Stopped | OffsetError::Exhausted)) => return Err(e),
        Err(_) => return Ok(None),
    };
    let [lo, hi] = how.span();
    // A closed sheet: every edge between two face uses (a seam's both on its face).
    if sheet_body.edges().any(|e| e.fins().count() != 2) {
        return Ok(None);
    }
    // The solid the sheet encloses (the pin's `orient_closed_sheet_outward`): a solid region on
    // every face's front where the volume its shell bounds is positive, else on every back.
    let (on_fronts, solid) = match enclosed(sheet_body, FaceSide::Front, cx, budget)? {
        Some(Enclosed::Solid(solid)) => (true, solid),
        Some(Enclosed::OtherSide) => match enclosed(sheet_body, FaceSide::Back, cx, budget)? {
            Some(Enclosed::Solid(solid)) => (false, solid),
            _ => return Ok(None),
        },
        None => return Ok(None),
    };
    // The part grown into the enclosed side: along the natural normal where the fronts face it.
    let wall = if on_fronts { hi } else { -lo };
    if wall <= 0.0 {
        return Ok(None);
    }
    // perf: the room search (closest-point solves from up to 2048 samples) runs only here,
    // on a thicken already refused; measured in the PF4474 slice report.
    Ok(
        match crate::room::wall_room(&solid, &[], wall, budget, cx.stop)? {
            Some(crate::room::WallRoom::NotShown { needs, deepest, .. }) => {
                Some(OffsetError::NoRoom {
                    wall: Length::from_mm(wall),
                    needs: Length::from_mm(needs),
                    deepest: deepest.map(Length::from_mm),
                })
            }
            _ => None,
        },
    )
}

/// A closed sheet read as the solid on one side of its faces ([`enclosed`]).
enum Enclosed {
    /// The solid, facing out.
    Solid(Brep),
    /// The material is on the faces' other side.
    OtherSide,
}

/// `sheet` (closed) with a solid region on every face's `side`: the solid where the volume
/// its shell bounds is positive, [`Enclosed::OtherSide`] where it is negative; `None` where
/// the body cannot be written or the sign is not decided.
fn enclosed(
    sheet: &Brep,
    side: FaceSide,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<Enclosed>, OffsetError> {
    let mut draft = sheet.edit();
    let Ok(region) = draft.add_region(true) else {
        return Ok(None);
    };
    let Ok(shell) = draft.add_shell(ShellRecord::new(region)) else {
        return Ok(None);
    };
    let ids: Vec<FaceId> = sheet.faces().map(scx_brep::Face::id).collect();
    for f in ids {
        let Some(rec) = draft.face_mut(f) else {
            return Ok(None);
        };
        match side {
            FaceSide::Front => rec.sides[0] = shell,
            FaceSide::Back => rec.sides[1] = shell,
        }
    }
    let Ok((body, _)) = draft.finish_unoriented(cx.doc) else {
        return Ok(None);
    };
    let mut scratch = scx_brep::op::Scratch::new();
    match scx_mass::volume_sign(&body, shell, &mut scratch, budget, cx.stop) {
        Ok(scx_mass::Sign::Positive) => Ok(Some(Enclosed::Solid(body))),
        Ok(scx_mass::Sign::Negative) => Ok(Some(Enclosed::OtherSide)),
        Ok(scx_mass::Sign::Zero) => Ok(None),
        Err(e) => match e.kind() {
            ErrorKind::Cancelled => Err(OffsetError::Stopped),
            ErrorKind::Exhausted => Err(OffsetError::Exhausted),
            _ => Ok(None),
        },
    }
}

/// `how` with a [`Thicken::Toward`] read as [`Thicken::Out`] or [`Thicken::In`]: the side of
/// the nearest of `faces` that the point is on, along that face's natural normal.
pub(crate) fn side_of(
    body: &Brep,
    faces: &[FaceId],
    how: Thicken,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Thicken, OffsetError> {
    let Thicken::Toward { point, thickness } = how else {
        return Ok(how);
    };
    if !point.is_finite() {
        return Err(OffsetError::SideOnPlane { distance: f64::NAN });
    }
    let near = scx_bodyq::closest_to_point(body, faces, &[], point, budget, stop)
        .map_err(side_unread)?
        .ok_or_else(defect)?;
    let Entity::Face(f) = near.member else {
        return Err(defect());
    };
    let surface = body.face(f).ok_or_else(defect)?.surface();
    let zone = body.resolution().zone().mm();
    let distance = if let Some(cone) = thick_tip::cone_to(surface, near.point, zone) {
        thick_tip::side(cone, point).ok_or_else(defect)?
    } else {
        (point - near.point).dot(normal_at(surface, near.point, budget, stop)?)
    };
    if !distance.is_finite() || distance.abs() <= body.resolution().zone().mm() {
        Err(OffsetError::SideOnPlane { distance })
    } else if distance > 0.0 {
        Ok(Thicken::Out(thickness))
    } else {
        Ok(Thicken::In(thickness))
    }
}

/// Why the side was not read: the query's stop and budget as they are, a face or edge it cannot measure as the
/// sheet's own reason, and all else a defect, as the query was asked of the sheet's own faces.
fn side_unread(e: BodyqError) -> OffsetError {
    match e {
        BodyqError::Cancelled => OffsetError::Stopped,
        BodyqError::Exhausted { .. } => OffsetError::Exhausted,
        BodyqError::Unsupported(why) => sheet(SheetWhy::Side(why)),
        e => OffsetError::Defect(OffsetDefect::Query(e)),
    }
}

/// The thicken's own refusals of its arguments, read on the sheet as given: a thickness not
/// finite, below zero or within the zone in all, a sheet of another document, a round join,
/// a body with a solid region.
fn arguments(
    sheet_body: &Brep,
    how: Thicken,
    join: Join,
    doc: scx_brep::Document,
) -> Result<(), OffsetError> {
    let [low, high] = how.span();
    for p in how.parts() {
        if !p.is_finite() || p < 0.0 {
            return Err(OffsetError::Thickness { value: p });
        }
    }
    if high - low <= sheet_body.resolution().zone().mm() {
        return Err(OffsetError::Thickness { value: high - low });
    }
    if sheet_body.resolution() != doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    if join == Join::Round {
        return Err(OffsetError::Unsupported(OffsetUnsupported::Join {
            edge: None,
            why: JoinWhy::Round,
        }));
    }
    if sheet_body.regions().any(scx_brep::Region::is_solid) {
        return Err(OffsetError::NotSheet);
    }
    Ok(())
}

/// The thicken of a sheet whose arguments passed ([`arguments`]), drawing on `budget`.
fn thickened(
    sheet_body: &Brep,
    (how, join, uneven): (Thicken, Join, UnevenBends),
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<Thickened>, OffsetError> {
    let stop = cx.stop;
    let mark = cx.scratch.owed_mark();
    cx.rest_on_poles(sheet_body);
    // A cone's tip off the rim has no normal for a layer to move it by: such a sheet is read in
    // its meridian, or refused by the tip (row `PF9352`).
    if let Some(tip) = thick_tip::lone(sheet_body) {
        let faces: Vec<FaceId> = sheet_body.faces().map(scx_brep::Face::id).collect();
        one_way(sheet_body, &faces)?;
        // the meridian's strips do not mitre a crease, as a layer's walls do
        if !smooth_joins(sheet_body, budget, stop)? {
            return Err(sheet(SheetWhy::Corner { vertex: tip }));
        }
        let how = side_of(sheet_body, &faces, how, budget, stop)?;
        return crate::thick_section::revolved(sheet_body, how.span(), budget, nested, cx)?
            .ok_or_else(|| sheet(SheetWhy::Corner { vertex: tip }));
    }
    // Flat walls on nets that meet in a crease go on past it only on their planes.
    let given = sheet_body;
    let planes = flat_nets(given, budget, stop)?;
    let flattened;
    let sheet_body = if planes.is_empty() {
        given
    } else {
        let mut copy = given.edit();
        onto_planes(&mut copy, &planes, cx, budget)?;
        flattened = copy
            .finish(cx.doc)
            .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?
            .0;
        &flattened
    };
    // Where one wall of a bend ends and the other goes on along the bend's line, the sheet is taken
    // apart: decided here, from the sheet.
    let before = budget.used();
    if uneven == UnevenBends::Apart {
        let mut ask = |n| crate::shared_edge::pay(n, budget, stop);
        let bends = crate::uneven_bend::found(sheet_body, &mut ask)?;
        if !bends.is_empty() {
            let faces: Vec<FaceId> = sheet_body.faces().map(scx_brep::Face::id).collect();
            one_way(sheet_body, &faces)?;
            let as_said = (how, join, mark);
            return crate::uneven_bend::thickened(sheet_body, bends, as_said, budget, nested, cx);
        }
    }
    // What that took is in the report of a sheet thickened as it is. One taken apart has it with the rest it
    // was charged for.
    let looked = budget.used().saturating_sub(before);
    let whole = |mut done: Done<Thickened>| {
        done.report = done.report.plus_work(looked);
        done
    };
    let mut read = Read::of(sheet_body, how, cx.settings.proofs, budget, stop)?;
    // The decision site PartingSamples: each near-G1 edge read by samples (under Sample) is
    // marked on the result.
    for (e, m) in core::mem::take(&mut read.parted) {
        cx.settle_mark(m, Some(Entity::Edge(e)));
    }
    let how = read.side(sheet_body, how, budget, stop)?;
    let [lo, hi] = how.span();
    // A ruled rim wall's two sides are the rim and its image, the thickness apart all along:
    // within the health check's section tolerance they run together (`SidesOverlap`), so no
    // such wall passes Full; refused up front, not built (row `PF2769`).
    if hi - lo <= scx_surface::SECTION_TOL
        && read.chains.iter().any(|c| matches!(c.wall, Wall::Ruled))
    {
        return Err(OffsetError::Thickness { value: hi - lo });
    }
    // The sheet's own records hold one layer: the sheet where it is, or (both sides grown)
    // the sheet moved back to `lo`, modified with every id kept.
    let (kept, new) = if lo < 0.0 && hi > 0.0 {
        (lo, hi)
    } else if hi > 0.0 {
        (0.0, hi)
    } else {
        (0.0, lo)
    };
    // The creases met on extended offsets (row `PF1465`), decided up front; their faces'
    // groups are swept over the base extended as far as the farther layer's extension.
    let ended = read.tangent_ended(sheet_body)?;
    let reach = lo.abs().max(hi.abs());
    for group in &read.splines {
        let creases: Vec<EdgeId> = ended
            .iter()
            .filter(|(_, pair)| pair.iter().any(|f| group.contains(f)))
            .map(|(&e, _)| e)
            .collect();
        let grown = creases
            .iter()
            .map(|&e| read.extension(e, reach))
            .fold(0.0_f64, f64::max);
        let ext = (!creases.is_empty()).then_some((grown, creases.as_slice()));
        // The bound site ThickenSweep (row PF4462): under Prove the sweep is proved one to one
        // (`Read::sweep`); under Defer and Sample it is owed, noted on the group's first face,
        // and each face's fold is tested by its layer's own offset (`Read::layer`), as the pin
        // tests each face's offset as it is made. A sweep Prove leaves undecided is owed too
        // (row PF6570), on the same face.
        // perf: under Prove the sweep was 73% of SolidCraft's thicken-3b1f3295fa38 (470G, the
        // pin 147G certified), docs/research/88 "PF4462 thicken as built".
        let first = group.first().copied().map(Entity::Face);
        let swept = cx
            .fork_bound(
                BoundSite::ThickenSweep,
                &mut *budget,
                |cx, b| {
                    let swept = Read::sweep(sheet_body, group, [lo, hi], ext, b, stop);
                    Ok::<_, core::convert::Infallible>(swept.map(|found| {
                        if found == Sweeps::Undecided {
                            // the note the sampled arm makes: the proof was asked, not found
                            let _ = cx.defer_at(Owed::ThickenSweep, first);
                        }
                    }))
                },
                |_, lic, _| crate::sampled::unswept(lic),
            )
            .unwrap_or_else(|never| match never {});
        let (swept, _stamp) = cx.settle_bound(swept, first);
        swept?;
    }
    let mut draft = given.edit();
    if !planes.is_empty() {
        onto_planes(&mut draft, &planes, cx, budget)?;
    }
    // A face whose offset collapses (a bend thickened toward its centre past its radius):
    // a sheet of revolution is read in its meridian instead (`crate::thick_section`), else
    // the collapse is the refusal.
    // Under Defer and Sample each layer's face fits are the pin's sampled fit, owed (row
    // PF4504); under Prove they are certified.
    let proofs = cx.settings.proofs;
    let mut layer = |d: f64, budget: &mut Budget, nested: &mut u64| match read
        .layer(sheet_body, d, proofs, budget, stop)
    {
        Ok(l) => Ok(Moved::Layer(Box::new(l))),
        Err(e @ OffsetError::Faces(_)) => {
            crate::thick_section::revolved(sheet_body, [lo, hi], budget, nested, cx)?
                .map(|done| Moved::Whole(Box::new(done)))
                .ok_or(e)
        }
        Err(e) => Err(e),
    };
    let mut kept_layer = if kept == 0.0 {
        Layer::own(sheet_body)
    } else {
        match layer(kept, budget, nested)? {
            Moved::Layer(l) => *l,
            Moved::Whole(done) => return Ok(whole(*done)),
        }
    };
    let mut new_layer = match layer(new, budget, nested)? {
        Moved::Layer(l) => *l,
        Moved::Whole(done) => return Ok(whole(*done)),
    };
    // The kept layer is written over the sheet's own records, ids kept, so it needs a face for
    // each of the sheet's. Grown both ways with a face collapsing on the low side only (a
    // bend thickened both ways, its axis's side by its radius or more, row `PF5777`), the
    // high layer is the one kept and the low one is mated across the collapse. This is scx's
    // choice: scx keeps whichever layer keeps every face, at either sign and unequal
    // distances. A collapse on both sides stays the refusal.
    let (kept, new) = if kept != 0.0
        && !kept_layer.collapse.faces.is_empty()
        && new_layer.collapse.faces.is_empty()
    {
        core::mem::swap(&mut kept_layer, &mut new_layer);
        (new, kept)
    } else {
        (kept, new)
    };
    if !kept_layer.collapse.faces.is_empty() {
        return Err(kept_layer.collapse.refusal());
    }
    let kept_parted = if kept == 0.0 {
        BTreeMap::new()
    } else {
        kept_layer.write_over(&mut draft, sheet_body, &read.faces, &read.kinds, cx, budget)?
    };
    let built = build(
        &mut draft,
        sheet_body,
        &read,
        [&kept_layer, &new_layer],
        [kept, new],
        &kept_parted,
        cx,
        budget,
    )?;
    // A face fitted under Defer or Sample (row PF4504): its bound is an estimate no record of
    // the body carries, so the face carries the note, as the shell's join's does (row
    // PF2852): the kept layer's faces keep their ids, the new layer's are the built ones.
    let deferred = kept_layer.deferred.iter().map(|&(f, o)| Ok((f, o))).chain(
        new_layer
            .deferred
            .iter()
            .map(|&(f, o)| built.faces.get(&f).map(|&n| (n, o)).ok_or_else(defect)),
    );
    let mut raised = Vec::new();
    for at in deferred {
        let (face, fit) = at?;
        let entity = Entity::Face(face);
        let at = Some(entity);
        match fit {
            LayerFit::Net => {
                let _ = cx.defer_at(Owed::OffsetFit, at);
            }
            LayerFit::Meridian => {
                let _ = cx.defer_at(Owed::FitWithin, at);
            }
            // the face's net was fitted again (the retry, owed whatever its bound): where its
            // bound lies past the body's aim its accuracy is reported raised to it
            LayerFit::Refit { bound } => {
                cx.scratch.owe(Owed::PinRetry, at);
                let aim = sheet_body.resolution().approx().mm();
                let accuracy = |x: f64| Accuracy::new(Length::from_mm(x));
                if bound > aim
                    && let (Some(before), Some(after)) = (accuracy(aim), accuracy(bound))
                {
                    raised.push(Raise {
                        entity,
                        before,
                        after,
                    });
                }
            }
        }
    }
    let work = built.work.saturating_add(looked);
    let (mut made, changes) = draft
        .finish(cx.doc)
        .map_err(|un| OffsetError::Defect(OffsetDefect::Finish(un.cause)))?;
    // A single plane face's prism cannot cross itself and a spline sheet's is proved not to
    // before it is built; any other result is checked for faces passing through each other
    // (a concave fold thickened past its room).
    // perf: on a cylinder sheet with spline rims (row PF2760) the gate's general intersections
    // of the ruled walls are about 2.75e9 instructions of a 2.79e9 thicken (SolidCraft's weld
    // zones); the layers and walls themselves are about 3.4e7.
    if !read.single_plane && !read.one_surface {
        let decided = read.decided(&ended, &built, (sheet_body, &made, kept != 0.0), budget, cx)?;
        // On what the operation's budget has left; the gate notes its work itself.
        let before = budget.used();
        let gated = cx.metered(budget, |inner| {
            if decided.is_empty() {
                gate(&mut made, inner)
            } else {
                gate_except(&mut made, &decided, inner)
            }
        });
        *nested += budget.used().saturating_sub(before);
        gated?;
    }
    let mut report = Report::empty(work);
    for r in &raised {
        report.warnings.push(Warning {
            entity: r.entity,
            kind: WarningKind::AccuracyRaised,
        });
    }
    report.raised = raised;
    // A crease image taken by a sampled method (the pin's span test, `traced_meet`, or the
    // station meet) owes its bound, each by its own kind.
    let owed: BTreeSet<Owed> = [&kept_layer, &new_layer]
        .iter()
        .flat_map(|l| l.records.values())
        // a Deferred or Decided layer record was made by a fork or deferral of this op, whose
        // note is already in the scratch (research 105 §3.2.1)
        .flat_map(|r| r.basis.debts().sampled())
        .collect();
    for o in owed {
        cx.scratch.owe(o, None);
    }
    if let Some(warnings) = record_owed(&mut made, cx.scratch, mark) {
        report.warnings.extend(warnings);
    }
    Ok(Done::new(made, changes, report))
}

/// Two unit vectors are one direction (a smooth join, one normal at a vertex).
const SAME: f64 = 1e-8;

/// Where the image `curve` of a sharp edge crosses the wall plane `pl`, the one nearest `near`
/// on a conic; `None` where a line runs along the plane or there is no crossing.
fn on_plane(
    curve: &Curve,
    pl: &Plane,
    near: Point3,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, OffsetError> {
    let n = pl.frame().z().as_vec();
    Ok(match curve {
        Curve::Line(line) => {
            let across = line.direction().dot(n);
            if across.abs() <= SAME * line.direction().length() {
                return Ok(None);
            }
            let t = (pl.frame().origin() - line.origin()).dot(n) / across;
            Some(line.point(t))
        }
        Curve::Circle(_) | Curve::Ellipse(_) => conic_on_plane(curve, pl.frame().origin(), n, near),
        Curve::Nurbs(_) => nurbs_on_plane(curve, pl, near, res, budget, stop)?,
        _ => None,
    })
}

fn same_dir(a: Vec3, b: Vec3) -> bool {
    (a - b).length() <= SAME
}

/// The one point of `crease` where every one of `joints` crosses it, all within `zone`: the
/// crossings along the crease, and each joint's distance there. Joints that leave the crease at
/// small slants pass close to one another's crossing while the crossings lie far apart, so that
/// distance alone does not tell. The middle of the crossings, whichever joint is given first.
///
/// `None` where they do not agree, there is no joint, or a joint runs so nearly along the crease
/// that the rounding of its stored place moves its crossing by more than `zone`.
fn crossing(crease: &Line, joints: &[Line], zone: f64) -> Option<Point3> {
    let (at, d) = (crease.origin(), crease.direction());
    let off = |w: Vec3, d: Vec3| w - d * (w.dot(d) / d.dot(d));
    let far = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let mut span: Option<[f64; 2]> = None;
    for joint in joints {
        let j = joint.direction();
        let across = off(d, j);
        let sine = across.length() / d.length();
        if sine <= SAME {
            return None;
        }
        // the crease's point nearest the joint's line
        let t = off(joint.origin() - at, j).dot(across) / across.dot(across);
        let p = at + d * t;
        let size = far(at).max(far(joint.origin())).max(far(p));
        let rounding = scx_num::tol::rounding_of_copies(size).mm();
        if off(p - joint.origin(), j).length() > zone || rounding > zone * sine {
            return None;
        }
        span = Some(span.map_or([t, t], |[lo, hi]| [lo.min(t), hi.max(t)]));
    }
    let [lo, hi] = span?;
    ((hi - lo) * d.length() <= zone).then(|| at + d * (lo + (hi - lo) / 2.0))
}

/// How an edge of the sheet is thickened.
#[derive(Debug, Clone, Copy)]
enum Kind {
    /// A pole: collapsed in every layer.
    Collapsed,
    /// On the rim: the face's, with a wall.
    Rim(FaceId),
    /// Between faces (or a seam) whose normals agree along it: its image on the first
    /// face's offset.
    Smooth(FaceId),
    /// Between two faces whose normals differ along it: the meet of their offsets.
    Crease([FaceId; 2]),
}

/// A rim edge travelled with the solid's up side on its left: along its face's loop when
/// the face's natural normal is up, else against it.
#[derive(Debug, Clone, Copy)]
struct Rim {
    edge: EdgeId,
    travel: Sense,
    from: VertexId,
    to: VertexId,
}

/// How a wall's run of rim edges closes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Ends {
    /// Between two up edges, at its first edge's start and last edge's end.
    Open,
    /// Round a whole rim loop on a periodic wall: one up edge, its seam.
    Seam,
    /// Round a whole rim loop on a plane: a ring of two loops, no up edge.
    Ring,
}

/// The surface of a wall.
#[derive(Debug, Clone)]
enum Wall {
    /// Known from the sheet.
    On(Surface),
    /// Ruled between its one rim edge's images on the two layers.
    Ruled,
    /// The procedural extrusion of its one rim edge's curve along `along`, a unit vector (the
    /// plane face's up direction or its opposite, whichever puts the front away from the
    /// material), over the layers' heights: an ellipse rim on a plane (row `PF3013`).
    Extruded {
        /// The direction the curve is slid along.
        along: Vec3,
        /// The extrusion's `v` at the layer at height `h` is `rate h`: `1` along up, `-1`
        /// against it.
        rate: f64,
    },
}

/// One wall face: a run of rim edges whose walls are one surface.
#[derive(Debug, Clone)]
struct Chain {
    uses: Vec<Rim>,
    wall: Wall,
    ends: Ends,
}

impl Chain {
    fn first(&self) -> Result<Rim, OffsetError> {
        self.uses.first().copied().ok_or_else(defect)
    }

    fn last(&self) -> Result<Rim, OffsetError> {
        self.uses.last().copied().ok_or_else(defect)
    }
}

/// What the thicken reads off the sheet, the same for every layer.
struct Read {
    faces: Vec<FaceId>,
    /// The up direction at each vertex on each face round it.
    ups: BTreeMap<VertexId, Vec<(FaceId, Vec3)>>,
    /// The vertices at a face's smooth pole, whose up there is the normals' limit
    /// ([`poles_round`]).
    poles: BTreeSet<(VertexId, FaceId)>,
    /// The tips of cones on the rim (row `PF9352`): no one up direction, and in the moved layer an
    /// arc with a vertex at each end.
    tips: BTreeMap<VertexId, Tip>,
    kinds: BTreeMap<EdgeId, Kind>,
    /// The edges whose image is on a spline face's net, each with its place (an iso line or
    /// its pcurve) on the face its kind names.
    places: BTreeMap<EdgeId, Place>,
    /// Where the pcurves of the loose rims may run past their nets.
    loose: BTreeMap<EdgeId, spline_rim::Reach>,
    chains: Vec<Chain>,
    /// The wall plane through a rim vertex where sharp edges end inside one wall.
    walls_at: BTreeMap<VertexId, Surface>,
    /// Each rim vertex a crease ends at between two planar walls that are not one, with the two
    /// rim edges there, the one that comes to it first, and their walls (row `PF8955`).
    skewed: BTreeMap<VertexId, [(Rim, Surface); 2]>,
    single_plane: bool,
    /// The spline faces, one group per surface (row `PF715`: the pin's shell executive
    /// thickens a sheet of spline faces on several surfaces, or beside other kinds).
    splines: Vec<Vec<FaceId>>,
    /// Every face is on one spline surface: its sweep, proved one to one, leaves no pair of
    /// faces to check for crossing.
    one_surface: bool,
    /// The creases of near-G1 joins ([`near_g1`], row `PF4144`): tangent at their ends and
    /// middles, parting between them within the pin's tangent sector; met with their tangent
    /// stations carried ([`near_tangent_meet`]), each with a bound of the widest its faces'
    /// offsets part across it.
    near: BTreeMap<EdgeId, Parting>,
    /// The edges whose kind, smooth or a near-G1 crease, the sampled parting read decided
    /// (`DecisionSite::PartingSamples`, under Sample), with the fork's mark: each owes
    /// [`Owed::PartingSamples`] on the result.
    parted: Vec<(EdgeId, Mark)>,
    /// The farther layer's height the partings in `near` are read at.
    reach: f64,
    /// The faces parted by a smooth edge off their one surface's iso lines, each with the
    /// first of the faces it is joined to so, through one or several: those take one offset
    /// ([`shared_offsets`]).
    shared: BTreeMap<FaceId, FaceId>,
    /// Where each edge and corner lies on its faces.
    first: FirstUses,
}

/// Where a layer's crease ends between two walls ([`Read::parted_end`]).
struct Ended {
    near: Point3,
    /// The farther point, where the walls cut the crease apart, with the rim edge that ends there.
    far: Option<(EdgeId, Point3)>,
    /// How far rounding may have moved the two from one another, or either from the sheet's vertex.
    rounding: f64,
}

/// A use of an edge the offset bends, with its pcurve on the moved face ([`Layer::given`]).
type BentUse = (EdgeId, Sense, scx_curve::Curve2);

/// One layer of the solid: the sheet's records moved to a height along the up side.
struct Layer {
    faces: BTreeMap<FaceId, Surface>,
    edges: BTreeMap<EdgeId, EdgeShape>,
    points: BTreeMap<VertexId, Point3>,
    /// Where a crease ends between two walls that cut its image apart ([`Read::skewed`]): the
    /// farther of the two points, with the rim edge whose image ends there. The nearer one is
    /// the vertex's own, where the crease's image ends.
    apart: BTreeMap<VertexId, (EdgeId, Point3)>,
    /// How far rounding may have moved the point of each such vertex ([`Ended::rounding`]).
    rounding: BTreeMap<VertexId, f64>,
    /// The recorded gap of each edge whose image on its spline face's net is fitted, for its
    /// use there (the pcurve is the source's).
    bounds: BTreeMap<EdgeId, Arc<Recorded>>,
    /// The uses on each face of the edges a cone's or torus's offset bends ([`is_bent`]), each with
    /// its pcurve on the moved face; their gap is in `bounds`.
    given: BTreeMap<FaceId, Vec<BentUse>>,
    /// The record of each crease image traced and taken by the pin's sampled span test
    /// ([`traced_meet`]), for its edge.
    records: BTreeMap<EdgeId, Arc<Recorded>>,
    /// Each face whose offset was fitted under Defer or Sample, unproved (row PF4504).
    deferred: Vec<(FaceId, LayerFit)>,
    /// The faces whose offsets collapse whole, mated across (row `PF5727`).
    collapse: Box<Collapse>,
    /// The cones' tips on the rim, moved (row `PF9352`).
    tips: BTreeMap<VertexId, thick_tip::Moved>,
}

/// The faces of a layer whose offsets collapse whole (a bend thickened toward its axis by its
/// radius or more), the pin's executive's `collapsed_faces` and `open_collapsed_faces` (row
/// `PF5727`, solidcraft#13704): each is a strip between two neighbours, whose offsets are
/// mated across it (they meet in a crease, as at a sharp edge), with an open edge at each end,
/// whose wall closes on the point where that crease meets the wall (the apex). The layer has
/// no face for it, one edge for its two edges to its neighbours, none for its open edges and
/// one vertex, the apex, for the two ends of each open edge.
#[derive(Debug, Default)]
struct Collapse {
    /// The collapsed faces.
    faces: BTreeSet<FaceId>,
    /// Each collapsed face's first edge to a neighbour, the crease of its two neighbours'
    /// offsets: that neighbour's, then the other's (across the collapsed face).
    mated: BTreeMap<EdgeId, [FaceId; 2]>,
    /// Each collapsed face's other edge to a neighbour: the mated edge whose image it shares,
    /// and whether it runs against it.
    same: BTreeMap<EdgeId, (EdgeId, bool)>,
    /// The collapsed faces' open edges: no image; each one's wall closes on the apex.
    closed: BTreeSet<EdgeId>,
    /// Each end of an open edge: the end of the mated edge whose image (the apex) it shares
    /// (itself for that end).
    apex: BTreeMap<VertexId, VertexId>,
    /// The first collapsed face and its cause: the refusal where the collapse cannot be
    /// built.
    cause: Option<(FaceId, OffsetSurfaceError)>,
}

impl Collapse {
    /// The refusal of the first collapsed face, as before the mating.
    fn refusal(&self) -> OffsetError {
        match self.cause {
            Some((face, cause)) => OffsetError::Faces(OffsetFacesError::Face { face, cause }),
            None => defect(),
        }
    }

    /// The other end of the open edge at `v`, an end of a collapsed face's open edge.
    fn partner(&self, v: VertexId) -> Option<VertexId> {
        let rep = *self.apex.get(&v)?;
        if rep == v {
            self.apex
                .iter()
                .find(|&(&w, &r)| r == v && w != v)
                .map(|(&w, _)| w)
        } else {
            Some(rep)
        }
    }

    /// The vertex whose image `v`'s is: the apex's representative, else `v`.
    fn vertex(&self, v: VertexId) -> VertexId {
        self.apex.get(&v).map_or(v, |&r| r)
    }

    /// `e`'s use in a neighbour's loop, `sense` there, on the layer: the mated edge (and the
    /// sense turned where it runs against it) for its twin, else `e` as it is; `None` for an
    /// open edge.
    fn use_of(&self, e: EdgeId, sense: Sense) -> Option<(EdgeId, Sense)> {
        if self.closed.contains(&e) {
            return None;
        }
        Some(match self.same.get(&e) {
            Some(&(m, true)) => (m, sense.reversed()),
            Some(&(m, false)) => (m, sense),
            None => (e, sense),
        })
    }
}

/// Which of a layer face's fits was deferred (row PF4504), or fitted again coarser.
#[derive(Debug, Clone, Copy, PartialEq)]
enum LayerFit {
    /// The offset's net (`Owed::OffsetFit`).
    Net,
    /// A revolution's meridian (`Owed::FitWithin`).
    Meridian,
    /// The offset's net held to the coarsest aim, after its fit at the body's ran away or ended
    /// at its cap (the pin's retry, `Owed::PinRetry`, #33805: [`crate::surface::refit_coarse`]):
    /// the face is its net, within `bound` of the exact offset, past the body's aim, so its
    /// accuracy is reported raised to it (the pin raises the face's tolerance).
    Refit {
        /// The net's bound (certified, or the sampled fit's estimate).
        bound: f64,
    },
}

/// The net of a face's offset `made` and the fit it defers, if one: a net fitted under Defer
/// or Sample is the face as fitted (the pin's sampled fit), never fitted again to be
/// certified; else the certified net ([`spline_rim::net_of`]). `None` where none is had.
///
/// A net fitted again at the coarsest aim after its fit at `aim` ran away
/// ([`crate::surface::refit_aim`]) is held to that aim, as the pin raises the face's
/// tolerance to it; a deferred net is taken only where its fit finished within its aim.
///
/// # Errors
///
/// [`spline_rim::net_of`]'s stop and budget.
fn layer_net(
    made: &crate::surface::SurfaceOffset,
    aim: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, Option<LayerFit>)>, OffsetError> {
    let within = crate::surface::refit_aim(&made.surface, aim).unwrap_or(aim);
    if let Surface::Procedural(p) = &made.surface
        && let scx_surface::Definition::Offset(o) = p.definition()
        && o.proof().deferred().is_some()
    {
        let taken = o.proof().is_deferred_within() && o.bound() <= within;
        return Ok(taken.then(|| {
            (
                Surface::Nurbs(Arc::clone(o.shared_net())),
                Some(LayerFit::Net),
            )
        }));
    }
    // an offset moved back onto its base is the base, a net already
    if let Surface::Nurbs(_) = &made.surface {
        return Ok(Some((made.surface.clone(), None)));
    }
    Ok(spline_rim::net_of(&made.surface, within, budget, stop)?.map(|n| (n, None)))
}

/// The note of a face whose offset `made` became its net fitted again past `aim`
/// ([`LayerFit::Refit`]), with the net's bound; `None` for any other.
fn refit_of(made: &Surface, aim: f64) -> Option<LayerFit> {
    crate::surface::refit_aim(made, aim)?;
    match made {
        Surface::Procedural(p) => match p.definition() {
            scx_surface::Definition::Offset(o) => Some(LayerFit::Refit { bound: o.bound() }),
            _ => None,
        },
        _ => None,
    }
}

/// What becomes of a face whose offset shrinks ([`shrunk_away`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Shrunk {
    /// Every rim of the face stays an edge: the face is kept.
    Kept,
    /// A face that holds nothing once shrunk (a cylinder below `aim / 10`, a sphere or tube
    /// at zero, or a cylinder whose rim is no edge): the face collapses and its neighbours are
    /// mated across it, or the sheet is read in its meridian.
    Away,
    /// Evidence that a rim of the face would be no edge (an open rim's ends within the zone)
    /// on a face that cannot be deleted: a sphere or tube whose size is still above zero. The
    /// face is neither kept nor deleted, and its offset is the refusal (row `PF5878`).
    Unbuilt,
    /// A closed rim read within the zone by its samples only (or not read at all): not proved
    /// to collapse whole, so not deleted, and not proved to stay an edge, so not kept. The
    /// conservative refusal, kept apart from [`Shrunk::Unbuilt`]'s evidence.
    Unresolved,
}

/// What becomes of `face` on its offset `made` once shrunk: a cylinder whose radius falls,
/// a sphere whose radius falls or a torus whose tube does. A cylinder below `aim / 10` holds
/// nothing (the pin's `offset_collapses` with `approx_tol_3d / 10`): its neighbours are mated
/// across it. A sphere or tube holds nothing only at zero (within the rounding of the
/// subtraction, `4 eps` of the size it had): one with a positive size left, however small, is
/// read by its rims like any other, since deleting it would move the neighbours' meet off
/// the closed form along their whole length (t2 1220zzKA: the cup's wall came in by half the
/// tube's residual). Else each edge use's
/// actual trim (its pcurve on the face over its interval, moved by the offset's [`UvMap`]
/// onto it) is read against the `zone` a finished edge is held to:
///
/// - an open use (two vertices): its ends' separation, exact (vertices within the zone
///   coincide). The sampled chord sum and widest pair (16 even spans) are no smaller, so the
///   ends decide alone (row `PF5878`: a quarter rim's ends are `sqrt 2 r` apart, under the
///   zone before its length is);
/// - a closed use (a pole, a point by design, is no rim): its sampled chord sum and widest pair, which only bound the trim from
///   below. Where one is within the zone, a cylinder's rim is shown wholly within it by the
///   analytic span of its trim (every point on the radius, its heights within the
///   pcurve's [`scx_curve::Curve2::extent_over`] moved onto the offset): then the face is
///   away, else unresolved (a sphere's or tube's closed rim is always unresolved there).
///
/// Any open use within the zone sends a cylinder away (it is mated across). A sphere or torus
/// whose rim fails the zone is unbuilt, never deleted: mating across a shrunk sphere or tube
/// is not built (`Read::mated` reads cylinders' strips). A sphere or tube at zero is away, a
/// whole collapse (a hemisphere thickened to its centre is read in its meridian). A surface
/// that grows, or any other, is kept here.
fn shrunk_away(
    face: scx_brep::Face<'_>,
    made: &crate::surface::SurfaceOffset,
    (aim, zone): (f64, f64),
) -> Shrunk {
    const SPANS: u32 = 16;
    // the offset's least size (a cylinder's or sphere's radius, a torus's tube), whether it is
    // a cylinder (deleted where it holds nothing)
    let (now, was, cylinder) = match (face.surface(), &made.surface) {
        (Surface::Cylinder(was), Surface::Cylinder(now)) if now.radius() < was.radius() => {
            (now.radius().mm(), was.radius().mm(), true)
        }
        (Surface::Sphere(was), Surface::Sphere(now)) if now.radius() < was.radius() => {
            (now.radius().mm(), was.radius().mm(), false)
        }
        (Surface::Torus(was), Surface::Torus(now)) if now.minor() < was.minor() => {
            (now.minor().mm(), was.minor().mm(), false)
        }
        _ => return Shrunk::Kept,
    };
    let zero = if cylinder {
        aim / 10.0
    } else {
        4.0 * f64::EPSILON * was
    };
    if now <= zero {
        return Shrunk::Away;
    }
    let failed = if cylinder {
        Shrunk::Away
    } else {
        Shrunk::Unbuilt
    };
    for u in face.uses() {
        let edge = u.edge();
        // a pole (a sphere's) is a point by design, no rim
        if matches!(edge.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let open = u.start().id() != u.end().id();
        for eu in edge.uses().filter(|eu| eu.face().id() == face.id()) {
            let UseGeom::Pcurve { curve, interval } = eu.geom() else {
                continue;
            };
            let at = |t: f64| made.surface.point(made.map.apply(curve.point(t)));
            if open {
                let ends = (at(interval.max()) - at(interval.min())).length();
                if ends.is_nan() {
                    return Shrunk::Unresolved;
                }
                if ends <= zone {
                    return failed;
                }
                continue;
            }
            let q: Vec<Point3> = (0..=SPANS)
                .map(|k| at(interval.min() + interval.length() * f64::from(k) / f64::from(SPANS)))
                .collect();
            let length: f64 = q
                .iter()
                .zip(q.iter().skip(1))
                .map(|(a, b)| (*b - *a).length())
                .sum();
            let extent = q
                .iter()
                .flat_map(|a| q.iter().map(move |b| (*b - *a).length()))
                .fold(0.0_f64, f64::max);
            if length.is_nan() || extent.is_nan() {
                return Shrunk::Unresolved;
            }
            if length.min(extent) > zone {
                continue;
            }
            // Within the zone by samples only: a cylinder's whole trim is within its diameter
            // across and its heights' span along, so it is within the zone where that span is
            // within the height `room` the diameter leaves (its box read to a quarter of it).
            let room = zone * zone - 4.0 * now * now;
            let within = cylinder
                && room > 0.0
                && height_span(curve, *interval, made.map, room.sqrt() / 4.0)
                    .is_some_and(|h| h <= room.sqrt());
            return if within {
                Shrunk::Away
            } else {
                Shrunk::Unresolved
            };
        }
    }
    Shrunk::Kept
}

/// The span of heights (`v`, in length on a cylinder) the pcurve `curve` reaches over
/// `interval` once moved by `map`: its uv box ([`scx_curve::Curve2::extent_over`], each side
/// within `tol` of the extreme, widened by `tol`) mapped corner by corner. `None` where the
/// box is not had.
fn height_span(curve: &scx_curve::Curve2, interval: Extent1d, map: UvMap, tol: f64) -> Option<f64> {
    let b = curve.extent_over(interval.min(), interval.max(), tol)?;
    let (lo, hi) = (b.min(), b.max());
    let vs = [
        (lo.x - tol, lo.y - tol),
        (lo.x - tol, hi.y + tol),
        (hi.x + tol, lo.y - tol),
        (hi.x + tol, hi.y + tol),
    ]
    .map(|(u, v)| map.apply(Point2::new(u, v)).y);
    let span = vs.iter().fold(f64::NEG_INFINITY, |m, &v| m.max(v))
        - vs.iter().fold(f64::INFINITY, |m, &v| m.min(v));
    span.is_finite().then_some(span)
}

/// The fit `made` defers where it is taken as it is (its surface the face): a deferred net
/// or meridian, if one.
fn deferred_fit(made: &crate::surface::SurfaceOffset) -> Option<LayerFit> {
    if made.deferred.is_some() {
        return Some(LayerFit::Meridian);
    }
    match &made.surface {
        Surface::Procedural(p) => match p.definition() {
            scx_surface::Definition::Offset(o) if o.proof().deferred().is_some() => {
                Some(LayerFit::Net)
            }
            _ => None,
        },
        _ => None,
    }
}

/// Whether the two faces of every edge of a sheet of revolution have one normal at its middle: along
/// an edge about the axis, or on a ruling, that is all of it.
fn smooth_joins(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<bool, OffsetError> {
    let zone = body.resolution().zone().mm();
    let first = first_uses(body, budget, stop)?;
    for e in body.edges() {
        let fins: Vec<Fin> = e.fins().collect();
        let (EdgeShape::Curve { interval, .. }, [a, b]) = (e.shape(), fins.as_slice()) else {
            continue;
        };
        if a.face == b.face {
            continue;
        }
        let mid = interval.min() + 0.5 * interval.length();
        let mut up = |f: FaceId| {
            let face = body.face(f).ok_or_else(defect)?;
            normal_along(&first, face, e, mid, zone, budget, stop)
        };
        if !same_dir(up(a.face)?, up(b.face)?) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether an edge of `f` is collapsed at `v`.
fn fin_collapsed(v: scx_brep::Vertex<'_>, f: FaceId) -> bool {
    v.edges()
        .any(|e| matches!(e.shape(), EdgeShape::Collapsed) && e.fins().any(|fin| fin.face == f))
}

/// The natural normal of `s` at its point nearest `p`.
fn normal_at(
    s: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec3, OffsetError> {
    let foot = foot_on(s, p, budget, stop)?.ok_or_else(defect)?;
    natural_normal(s, foot.at)
}

/// The natural normal of `face` at `p`, a point of its edge or corner whose place on it is `uv`
/// and whose accuracy is `acc`: at the foot on that part of the surface. Two normals are held
/// alike to [`SAME`], which a pcurve's own place does not give. Where the foot is not proved on that
/// part the sheet is refused by `why`: another part may face the other way.
fn normal_by(
    face: scx_brep::Face<'_>,
    (p, uv): (Point3, Point2),
    acc: Option<Accuracy>,
    (zone, why): (f64, SheetWhy),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec3, OffsetError> {
    let s = face.surface();
    let tol = Length::from_mm(zone.max(acc.map_or(0.0, |a| a.length().mm())));
    let at = s
        .foot_by(p, (uv, tol), budget, stop)
        .map_err(|e| match e {
            SurfaceError::Stopped => OffsetError::Stopped,
            SurfaceError::Exhausted(_) => OffsetError::Exhausted,
            _ => defect(),
        })?
        .ok_or_else(|| sheet(why))?;
    natural_normal(s, at)
}

/// The natural normal of `s` at `uv`.
fn natural_normal(s: &Surface, uv: Point2) -> Result<Vec3, OffsetError> {
    s.normal(uv, [Approach::Above; 2])
        .map(scx_num::vector3d::UnitVec3::as_vec)
        .ok_or_else(defect)
}

/// The faces with a smooth pole at `v`, each with its normal's limit there (row `PF9136`): a face on a
/// net is a point all along a side there, which its collapsed edge runs along, and the net's own
/// normal at the point is none, or one of roundings.
fn poles_round(v: scx_brep::Vertex<'_>) -> Result<Vec<(FaceId, Vec3)>, OffsetError> {
    let mut out: Vec<(FaceId, Vec3)> = Vec::new();
    for e in v.edges() {
        if !matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        for u in e.uses() {
            let at = match u.geom() {
                UseGeom::Pcurve { curve, interval } => curve.point(interval.min()),
                UseGeom::Point(at) => *at,
            };
            let face = u.face();
            if out.iter().any(|(f, _)| *f == face.id()) {
                continue;
            }
            let up = face.surface().pole_normal(at).map_err(|e| {
                OffsetError::Faces(OffsetFacesError::Face {
                    face: face.id(),
                    cause: OffsetSurfaceError::Surface(SurfaceOffsetError::Definition(e)),
                })
            })?;
            out.extend(up.map(|n| (face.id(), n.as_vec())));
        }
    }
    Ok(out)
}

/// Where the edges and corners of every face of `body` lie on it, charged a unit for each use.
fn first_uses(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<FirstUses, OffsetError> {
    let mut first = FirstUses::default();
    for face in body.faces() {
        first.read(face, || {
            stop.check().map_err(|_| OffsetError::Stopped)?;
            budget.charge(1).map_err(|_| OffsetError::Exhausted)
        })?;
    }
    Ok(first)
}

/// The normal of `face` along its edge `e` at the parameter `t`, by the edge's own place on it
/// (`first`): at a cone's tip, where the surface has none, that of the ruling the edge runs along.
fn normal_along(
    first: &FirstUses,
    face: scx_brep::Face<'_>,
    e: scx_brep::Edge<'_>,
    t: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec3, OffsetError> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return Err(defect());
    };
    let s = face.surface();
    let t = if matches!(curve, Curve::Line(_)) && thick_tip::at_tip(s, curve.point(t), zone) {
        interval.min() + interval.length() / 2.0
    } else {
        t
    };
    let uv = first.uv_on_edge(face, e.id(), t).ok_or_else(defect)?;
    let acc = e.accuracy().map(|r| r.acc);
    let why = (zone, SheetWhy::Edge { edge: e.id() });
    normal_by(face, (curve.point(t), uv), acc, why, budget, stop)
}

/// Reads [`Tip::sides`]: every other edge at the tip `v` leaves along the first or the last
/// ruling's normal, on each of its faces.
fn tip_sides(
    (body, first): (&Brep, &FirstUses),
    v: scx_brep::Vertex<'_>,
    tip: &mut Tip,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), OffsetError> {
    let fail = || sheet(SheetWhy::Corner { vertex: v.id() });
    let zone = body.resolution().zone().mm();
    for e in v.edges().filter(|e| e.id() != tip.edge) {
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            return Err(fail());
        };
        let [a, b] = e.ends();
        let t = match (a == v.id(), b == v.id()) {
            (true, false) => interval.min(),
            (false, true) => interval.max(),
            _ => return Err(fail()),
        };
        let mut side = None;
        for fin in e.fins() {
            let face = body.face(fin.face).ok_or_else(defect)?;
            let n = normal_along(first, face, e, t, zone, budget, stop)?;
            let of = tip
                .ups
                .iter()
                .position(|u| same_dir(*u, n))
                .ok_or_else(fail)?;
            if side.is_some_and(|s| s != of) {
                return Err(fail());
            }
            side = Some(of);
        }
        tip.sides.insert(e.id(), side.ok_or_else(fail)?);
    }
    Ok(())
}

/// The point of `s` nearest `p`, `None` where `s` has no inversion. A stop or a spent budget is
/// an error, never `None`.
fn foot_on(
    s: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot<Point2>>, OffsetError> {
    match s.invert(p, None, None, budget, stop) {
        Ok(i) => Ok(Some(i.into_foot())),
        Err(SurfaceError::Stopped) => Err(OffsetError::Stopped),
        Err(SurfaceError::Exhausted(_)) => Err(OffsetError::Exhausted),
        Err(_) => Ok(None),
    }
}

/// Whether `p` lies on `s` within `zone` ([`foot_on`]).
fn on(
    s: &Surface,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    Ok(foot_on(s, p, budget, stop)?.is_some_and(|f| f.distance <= zone))
}

/// The one up direction of `round`, where every face agrees.
fn one_up(round: &[(FaceId, Vec3)]) -> Option<Vec3> {
    let (_, first) = round.first()?;
    round
        .iter()
        .all(|(_, u)| same_dir(*u, *first))
        .then_some(*first)
}

/// Whether the face is smooth across its seam `e`: its normals at the seam's two uses agree
/// at three points along it. Its ends on the face's pole (`poles`, by the edge's ends) are one point
/// of the face, whose normals have one limit there.
fn smooth_seam(e: scx_brep::Edge<'_>, interval: Extent1d, poles: [bool; 2]) -> bool {
    let [start, end] = poles;
    (0..3).all(|k| {
        if (k == 0 && start) || (k == 2 && end) {
            return true;
        }
        let t = interval.min() + interval.length() * f64::from(k) / 2.0;
        let mut first: Option<Vec3> = None;
        e.uses().all(|u| {
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return false;
            };
            let n = u
                .face()
                .surface()
                .normal(curve.point(t), [Approach::Above; 2]);
            n.is_some_and(|n| same_dir(*first.get_or_insert(n.as_vec()), n.as_vec()))
        })
    })
}

/// How the offsets part across the edge `e` between two faces, tangent at its ends and
/// middle, once its faces are moved `reach` (rows `PF4144`, `PF4188`, [`parting`]: proved over
/// the whole edge on both pcurves; the Prove arm of the decision site `PartingSamples`, whose
/// Sample arm reads the parting at the stations, `crate::sampled::parting`). Two patches joined near G1 only (SolidCraft's Forms box,
/// normals up to 1.9e-3 rad apart beside the ends) leave their offsets that far apart across
/// the edge: its image on one face's offset lies off the other's, so the edge is a crease.
/// Within the sector it is met as a near-G1 join ([`near_tangent_meet`]); past it, as a crease
/// bent between tangent ends (row `PF1465`). An edge without two pcurves, or with a point
/// whose normal is not enclosed (a pole), is read as before (smooth); a piece whose normals
/// are not enclosed over it is halved, and a crease outside the sector if it stays so.
///
/// # Errors
///
/// As [`parting`].
fn near_g1(
    e: scx_brep::Edge<'_>,
    (curve, interval): (&Curve, Extent1d),
    reach: f64,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Parting>, OffsetError> {
    let Some(faces) = edge_faces(e) else {
        return Ok(None);
    };
    parting((curve, interval), faces, reach, zone, budget, stop)
}

/// The decision site `PartingSamples` for the edge `e` (row `PF4188`): under Sample its
/// parting read at the stations (`crate::sampled::parting`, owed), otherwise proved over the
/// whole edge ([`near_g1`]); an edge without two pcurves takes the proved arm, which reads
/// nothing. So does one whose normals don't agree at its middle (`agreed`): it parts there, and
/// reads that find it within the zone say nothing of a wider place between them.
fn parting_site(
    proofs: Proofs,
    (e, agreed): (scx_brep::Edge<'_>, bool),
    span: (&Curve, Extent1d),
    (reach, zone): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> scx_num::cert::Decision<Result<Option<Parting>, OffsetError>> {
    let faces = edge_faces(e);
    proofs
        .fork_decision_when(
            DecisionSite::PartingSamples,
            budget,
            (),
            |_, ()| Ok(agreed && faces.is_some()),
            |b, ()| Ok(near_g1(e, span, reach, zone, b, stop)),
            |b, lic, ()| crate::sampled::parting(lic, span, faces, (reach, zone), b, stop),
        )
        .unwrap_or_else(|never: core::convert::Infallible| match never {})
}

/// How far the moved faces of `e` may part for its image on one face's offset to be taken for the
/// other's too. The image stands off the other offset by that parting, by what the two faces are apart on
/// the edge itself and by the errors of the two offsets' nets: half of what the edge's own gap leaves
/// of the `zone` is the parting's, half the nets'. The gap is read at the breaks and between them: it
/// only says which way the image is made, and the finish holds the image to both faces.
///
/// Only between two NURBS faces, which have the other way, a line between the two offsets
/// ([`near_tangent_meet`]). Any other pair keeps the whole zone.
fn smooth_within(
    e: scx_brep::Edge<'_>,
    (curve, over): (&Curve, Extent1d),
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, OffsetError> {
    let Some(faces @ [(Surface::Nurbs(_), _), (Surface::Nurbs(_), _)]) = edge_faces(e) else {
        return Ok(zone);
    };
    let breaks = moved_breaks(curve, faces, over, budget, stop)?;
    let mut own = 0.0_f64;
    for t in breaks_and_middles(&breaks, (over.min(), over.max())) {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(1).map_err(|_| OffsetError::Exhausted)?;
        let [p, q] = faces.map(|(s, on)| s.point(on.point(t)));
        own = own.max(p.distance(q));
    }
    // an edge recorded wider than the zone is read as before
    Ok(if own < zone { 0.5 * (zone - own) } else { zone })
}

/// The edge's two faces' surfaces and its pcurves on them; `None` for an edge without two
/// uses that are both pcurves.
fn edge_faces(e: scx_brep::Edge<'_>) -> Option<[(&Surface, &scx_curve::Curve2); 2]> {
    let uses: Vec<_> = e.uses().collect();
    let [ua, ub] = uses[..] else {
        return None;
    };
    let (UseGeom::Pcurve { curve: pa, .. }, UseGeom::Pcurve { curve: pb, .. }) =
        (ua.geom(), ub.geom())
    else {
        return None;
    };
    Some([(ua.face().surface(), pa), (ub.face().surface(), pb)])
}

/// The sheet's spline faces, one group per surface in face order: the faces of a group share
/// its uv, so its sweep is proved over one box (`Read::sweep`).
fn spline_groups(body: &Brep) -> Vec<Vec<FaceId>> {
    let mut groups: Vec<(&Surface, Vec<FaceId>)> = Vec::new();
    for f in body.faces().filter(|f| is_spline(f.surface())) {
        match groups.iter_mut().find(|(s, _)| *s == f.surface()) {
            Some((_, g)) => g.push(f.id()),
            None => groups.push((f.surface(), vec![f.id()])),
        }
    }
    groups.into_iter().map(|(_, g)| g).collect()
}

/// The faces of `pairs`, each pair two pieces of one surface joined by a smooth edge off its iso
/// lines, with the first face of all it is joined to. The offset of a spline surface is a net
/// fitted over the box it is asked on, so each piece's own is another net, and the edge's image
/// would lie on one of them only: the pieces joined so take one offset, over all their boxes.
fn shared_offsets(pairs: &[[FaceId; 2]]) -> BTreeMap<FaceId, FaceId> {
    let mut first: BTreeMap<FaceId, FaceId> = pairs.iter().flatten().map(|&f| (f, f)).collect();
    for &[a, b] in pairs {
        if let (Some(&x), Some(&y)) = (first.get(&a), first.get(&b)) {
            let (keep, gone) = (x.min(y), x.max(y));
            for k in first.values_mut().filter(|k| **k == gone) {
                *k = keep;
            }
        }
    }
    first
}

impl Read {
    fn of(
        body: &Brep,
        how: Thicken,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, OffsetError> {
        let [low, high] = how.span();
        let reach = low.abs().max(high.abs());
        let zone = body.resolution().zone().mm();
        let mut near = BTreeMap::new();
        let mut parted = Vec::new();
        let faces: Vec<FaceId> = body.faces().map(scx_brep::Face::id).collect();
        one_way(body, &faces)?;
        let single_plane = faces.len() == 1
            && body
                .faces()
                .all(|f| matches!(f.surface(), Surface::Plane(_)));
        let first = first_uses(body, budget, stop)?;
        let splines = spline_groups(body);
        let one_surface = matches!(splines.as_slice(), [g] if g.len() == faces.len());
        // The up direction at every vertex, on each face round it.
        let mut ups: BTreeMap<VertexId, Vec<(FaceId, Vec3)>> = BTreeMap::new();
        let mut poles = BTreeSet::new();
        let mut tips = BTreeMap::new();
        for v in body.vertices() {
            let tip =
                thick_tip::tip_at(body, v).map_err(|vertex| sheet(SheetWhy::Corner { vertex }))?;
            let mut round = poles_round(v)?;
            poles.extend(round.iter().map(|&(f, _)| (v.id(), f)));
            for e in v.edges() {
                for fin in e.fins() {
                    // a cone has no one normal at its tip
                    if round.iter().any(|(f, _)| *f == fin.face)
                        || tip.as_ref().is_some_and(|t| t.face == fin.face)
                    {
                        continue;
                    }
                    let face = body.face(fin.face).ok_or_else(defect)?;
                    let at = first.uv_at_corner(face, v.id()).ok_or_else(defect)?;
                    let acc = v.accuracy().map(|r| r.acc);
                    let why = (zone, SheetWhy::Corner { vertex: v.id() });
                    let n = match normal_by(face, (v.point(), at), acc, why, budget, stop) {
                        // a surface of another kind drawn to a point (a cone's net) has none there
                        Err(OffsetError::Defect(OffsetDefect::Geometry))
                            if fin_collapsed(v, fin.face) =>
                        {
                            return Err(sheet(SheetWhy::Corner { vertex: v.id() }));
                        }
                        n => n?,
                    };
                    round.push((fin.face, n));
                }
            }
            ups.insert(v.id(), round);
            if let Some(mut tip) = tip {
                tip_sides((body, &first), v, &mut tip, budget, stop)?;
                // Both layers moved, one of them folds there.
                if low < 0.0 && high > 0.0 {
                    return Err(sheet(SheetWhy::Corner { vertex: v.id() }));
                }
                tips.insert(v.id(), tip);
            }
        }
        // the wall that stands on the sheet's own rims: none where both layers move off it
        let wall = (low == 0.0 || high == 0.0).then_some(reach);
        let mut kinds = BTreeMap::new();
        let mut places = BTreeMap::new();
        let mut loose = BTreeMap::new();
        let mut parting_uv: Vec<[FaceId; 2]> = Vec::new();
        for e in body.edges() {
            let id = e.id();
            let bad = || sheet(SheetWhy::Edge { edge: id });
            let fins: Vec<Fin> = e.fins().collect();
            let image =
                spline_rim::image_of(e, body.resolution().zone(), wall).map_err(|()| bad())?;
            if let Some(reach) = spline_rim::reach_of(e, body.resolution().zone(), budget, stop)? {
                loose.insert(id, reach);
            }
            let on_pole = |f: FaceId| e.ends().map(|v| poles.contains(&(v, f)));
            let kind = match (e.shape(), fins.as_slice()) {
                (EdgeShape::Collapsed, [_, ..]) => Kind::Collapsed,
                (EdgeShape::Curve { curve, .. }, [one]) => {
                    let affine = || {
                        body.face(one.face)
                            .map(scx_brep::Face::surface)
                            .is_some_and(|s| moves_affine(s) || is_bent(s, curve))
                    };
                    if image.is_none()
                        && !matches!(curve, Curve::Line(_) | Curve::Circle(_))
                        && !affine()
                    {
                        return Err(bad());
                    }
                    Kind::Rim(one.face)
                }
                (EdgeShape::Curve { curve, interval }, [a, b]) => {
                    if a.face == b.face {
                        if image.is_some() && !smooth_seam(e, *interval, on_pole(a.face)) {
                            return Err(sheet(SheetWhy::Crease { edge: id }));
                        }
                        Kind::Smooth(a.face)
                    } else {
                        let (fa, fb) = (
                            body.face(a.face).ok_or_else(defect)?,
                            body.face(b.face).ok_or_else(defect)?,
                        );
                        let mut agree = [false; 3];
                        let mut at_mid = [Vec3::ZERO; 2];
                        for (k, at) in agree.iter_mut().enumerate() {
                            let t = interval.min() + interval.length() * k as f64 / 2.0;
                            // the edge's end here, where it has one
                            let end = match k {
                                0 => Some(e.ends()[0]),
                                2 => Some(e.ends()[1]),
                                _ => None,
                            };
                            let mut at_face = |f: scx_brep::Face<'_>| {
                                let limit = end
                                    .filter(|&v| poles.contains(&(v, f.id())))
                                    .and_then(|v| ups.get(&v)?.iter().find(|u| u.0 == f.id()));
                                if let Some(&(_, up)) = limit {
                                    Ok(up)
                                } else {
                                    normal_along(&first, f, e, t, zone, budget, stop)
                                }
                            };
                            let (na, nb) = (at_face(fa)?, at_face(fb)?);
                            *at = same_dir(na, nb);
                            if k == 1 {
                                at_mid = [na, nb];
                            }
                        }
                        let [ma, mb] = at_mid.map(|n| n * reach);
                        // The middle is one point of the edge, and no more exact than the rest: a
                        // face held tangent by a fit is so at the fit's own points, which need not
                        // be there. Normals within the tangent sector leave it to the whole edge.
                        let near_mid = agree[1] || crate::smooth::near_tangent(ma, mb, zone);
                        match agree {
                            // tangent at the ends and near it at the middle: smooth where the
                            // moved faces part by no more than the zone anywhere; by more
                            // (row `PF4144`), a near-G1 join, met as a crease tangent at its ends
                            [true, _, true] if near_mid => {
                                // Along a ruling to a cone's tip (row `PF9352`) both normals
                                // stand still, and at the tip there is none to enclose.
                                let read = if thick_tip::still(body, e, zone) {
                                    let widest = (ma - mb).length();
                                    Some(Parting {
                                        smooth: widest <= zone,
                                        widest,
                                        at: interval.mid(),
                                        sector: crate::smooth::near_tangent(ma, mb, zone),
                                    })
                                } else {
                                    // The decision site PartingSamples: under Sample the
                                    // parting is read at the stations (the old read, owed);
                                    // otherwise it is proved over the whole edge.
                                    let limit =
                                        smooth_within(e, (curve, *interval), zone, budget, stop)?;
                                    let decided = parting_site(
                                        proofs,
                                        (e, agree[1]),
                                        (curve, *interval),
                                        (reach, limit),
                                        budget,
                                        stop,
                                    );
                                    decided.settle_with(|m| parted.push((id, m)))?
                                };
                                match read {
                                    // not read: as the middle says
                                    None if !agree[1] => Kind::Crease([a.face, b.face]),
                                    None => Kind::Smooth(a.face),
                                    Some(p) if p.smooth => Kind::Smooth(a.face),
                                    Some(p) => {
                                        if p.sector {
                                            near.insert(id, p);
                                        }
                                        Kind::Crease([a.face, b.face])
                                    }
                                }
                            }
                            // a crease tangent at its ends and bent between them (row
                            // `PF1465`, a loft's span seam): met by `station_meet`
                            [false, false, false] | [true, false, true] => {
                                Kind::Crease([a.face, b.face])
                            }
                            _ => return Err(sheet(SheetWhy::Crease { edge: id })),
                        }
                    }
                }
                _ => return Err(bad()),
            };
            // An edge of a spline face: the face its image is on, and every refusal of its
            // layer that the sheet alone decides, before an offset is fitted. A crease's
            // image is its faces' offsets' meet, on their nets (`Read::layer`).
            let kind = match (kind, image) {
                (kind @ (Kind::Rim(_) | Kind::Smooth(_)), Some(image)) => {
                    // A rim's image is cut where a crease ending at its vertex meets its
                    // wall (`Read::layer`); a smooth edge's is not.
                    for v in e.ends() {
                        let round = ups.get(&v).ok_or_else(defect)?;
                        if matches!(kind, Kind::Smooth(_)) && one_up(round).is_none() {
                            return Err(sheet(SheetWhy::Corner { vertex: v }));
                        }
                    }
                    match (kind, image) {
                        (Kind::Rim(f), Image::Net(_, place)) => {
                            places.insert(id, place);
                            Kind::Rim(f)
                        }
                        // A smooth edge off the iso lines lies on both faces' nets only where
                        // the two are one: pieces of one surface, which take one offset (row
                        // `PF7527`, a lofted tube split by a plane along its length). Two
                        // surfaces' nets are not built here. Nor is a procedural surface: a
                        // revolution's circle or straight ruling moves in closed form there,
                        // and that image is not asked how far the uses' pcurves, which the
                        // layer keeps, lie from it. A net's offset is always a net, whose
                        // image is made from the one pcurve and proved for the other.
                        (_, Image::Net(f, place @ Place::Pcurve(_))) => {
                            let [a, b] = fins.as_slice() else {
                                return Err(bad());
                            };
                            let one = |g: &Vec<FaceId>| g.contains(&a.face) && g.contains(&b.face);
                            let net = body
                                .face(f)
                                .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
                            if !(net && splines.iter().any(one)) {
                                return Err(bad());
                            }
                            parting_uv.push([a.face, b.face]);
                            places.insert(id, place);
                            Kind::Smooth(f)
                        }
                        (_, Image::Net(f, place)) => {
                            places.insert(id, place);
                            Kind::Smooth(f)
                        }
                        (_, Image::Closed(f)) => Kind::Smooth(f),
                    }
                }
                (kind, _) => kind,
            };
            kinds.insert(id, kind);
        }
        let mut read = Self {
            faces,
            ups,
            poles,
            tips,
            kinds,
            places,
            loose,
            chains: Vec::new(),
            walls_at: BTreeMap::new(),
            skewed: BTreeMap::new(),
            single_plane,
            splines,
            one_surface,
            near,
            parted,
            reach,
            shared: shared_offsets(&parting_uv),
            first,
        };
        read.chains(body, budget, stop)?;
        Ok(read)
    }

    /// No NURBS face of `group` folds moved to either height of `[lo, hi]` along its up side
    /// ([`fold_on`] over the face's box, as each layer's offset reads it). A face with no box
    /// is left to the sweep's refusal.
    fn folds(
        body: &Brep,
        group: &[FaceId],
        [lo, hi]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), OffsetError> {
        // The fold check of face `f` moved to `h`: `None` for a face no fold check reads.
        let mut check =
            |f: FaceId, h: f64| -> Result<Option<Result<(), OffsetSurfaceError>>, OffsetError> {
                let face = body.face(f).ok_or_else(defect)?;
                if !matches!(face.surface(), Surface::Nurbs(_)) {
                    return Ok(None);
                }
                let Some(over) = face.uv_box().and_then(|b| clamped(b, face.surface())) else {
                    return Ok(None);
                };
                Ok(Some(fold_on(
                    face.surface(),
                    Length::from_mm(h),
                    over,
                    &WholeBox,
                    budget,
                    stop,
                )))
            };
        for (i, &f) in group.iter().enumerate() {
            for h in [lo, hi] {
                if h == 0.0 {
                    continue;
                }
                let Some(Err(cause)) = check(f, h)? else {
                    continue;
                };
                // A fold names the least largest wall over this face and the group's faces
                // after it at the same height (the pin's `least_fold_of_faces`, #33649): the
                // faces before it passed. Any other refusal is returned as it is.
                // perf: on the fold refusal path only, the later faces' fold checks run.
                let wall = |c: &OffsetSurfaceError| match c {
                    OffsetSurfaceError::Collapses {
                        part: Part::Fold { .. },
                        at,
                        ..
                    } => Some(at.abs()),
                    _ => None,
                };
                let (mut face, mut cause) = (f, cause);
                if let Some(mut least) = wall(&cause) {
                    for &g in group.get(i + 1..).unwrap_or_default() {
                        if let Some(Err(c)) = check(g, h)?
                            && let Some(w) = wall(&c).filter(|&w| crate::faces::below(w, least))
                        {
                            (least, face, cause) = (w, g, c);
                        }
                    }
                }
                return Err(OffsetError::Faces(OffsetFacesError::Face { face, cause }));
            }
        }
        Ok(())
    }

    /// The faces of `group`, on one spline surface, do not meet themselves swept along their
    /// up side over `span` (`crate::sweep`): proved, or left undecided. A sweep found to meet
    /// itself is the refusal. Faces on other surfaces are checked against them on the built
    /// solid (`gate`).
    fn sweep(
        body: &Brep,
        group: &[FaceId],
        [lo, hi]: [f64; 2],
        extended: Option<(f64, &[EdgeId])>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Sweeps, OffsetError> {
        let first = *group.first().ok_or_else(defect)?;
        let no_net = || sheet(SheetWhy::Net { face: first });
        let own = body.face(first).ok_or_else(defect)?.surface();
        let mut over: Option<scx_num::extent2d::Extent2d> = None;
        for &f in group {
            let b = body
                .face(f)
                .ok_or_else(defect)?
                .uv_extent()
                .ok_or_else(no_net)?;
            over = Some(over.map_or(b, |o| o.union(b)));
        }
        // A group with a face met on its extended offset (row `PF1465`) is swept over the
        // base extended as that offset's is ([`extended_base`]), so the proof holds the
        // offset's part past the source face too. That part lies past the tangent-ended
        // creases only, within the extension's reach of them (row `PF1951`): the box takes
        // each crease's uv extent on the group's faces grown by the extension's step, not the
        // whole face's, whose far sides and corners the built faces never reach.
        let wide = match extended {
            Some((reach, creases)) => {
                Some((extended_base(own, reach).ok_or_else(no_net)?, creases))
            }
            None => None,
        };
        let (surface, over) = match &wide {
            Some(((wide, step), creases)) => {
                let mut grown = over;
                for &e in *creases {
                    let past = crease_extent(body, e, group).ok_or_else(no_net)?;
                    let past = past.expanded_vec(*step).ok_or_else(no_net)?;
                    grown = grown.map(|b| b.union(past));
                }
                (wide, grown)
            }
            None => (own, over),
        };
        let over = over.and_then(|b| clamped(b, surface)).ok_or_else(no_net)?;
        let Swept {
            surface: swept,
            over: swept_over,
            at: moved,
        } = swept_net(surface, &over).ok_or_else(no_net)?;
        // An edge closes the surface where both its uses are on the group's faces.
        let mut closed = [false; 2];
        for e in body.edges() {
            if !e.fins().all(|fin| group.contains(&fin.face)) {
                continue;
            }
            match spline_rim::closes(e) {
                Some(ParamAxis::U) => closed[0] = true,
                Some(ParamAxis::V) => closed[1] = true,
                None => {}
            }
        }
        let heights = [lo, hi].map(|h| h + moved);
        // the box swept runs over the faces' holes and past their rims: only a point inside a
        // face is the solid's (the net swept is read at the faces' own uv)
        let kept = |cell| {
            group
                .iter()
                .filter_map(|&f| body.face(f))
                .any(|f| f.side_of_cell(cell) == Some(UvSide::Inside))
        };
        let found = sweep::one_to_one(&swept, swept_over, closed, heights, &kept, budget, stop)?;
        if found == Sweeps::OneToOne {
            return Ok(found);
        }
        // The pin runs its fold test on each face's offset before anything is built
        // (`refuse_singular_or_folding_offset`, WR-718). Here the sweep comes first and the
        // fold test runs only to name its refusal: a group thickened past a radius of
        // curvature on a face is refused as that fold (row `PF2686`). A sweep that passes
        // leaves the fold to each layer's own offset, the same test over the same box, so
        // which refusal is made does not depend on the order.
        Self::folds(body, group, [lo, hi], budget, stop)?;
        if found == Sweeps::Undecided {
            return Ok(found);
        }
        Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: group.to_vec(),
                cause: None,
            },
        ))
    }

    /// The pairs of the built solid's faces decided by construction, left out of its gate
    /// (row `PF1465`; [`gate_except`]), chosen before the gate asks anything:
    ///
    /// - each face of a swept spline group ([`Read::sweep`]) against its own image in the
    ///   other layer: both lie in the sweep's image at different heights, which the sweep
    ///   proved one to one (as for a sheet of one surface, whose gate is not run at all);
    /// - the two offsets of a tangent-ended crease ([`Read::tangent_ended`]), in each moved
    ///   layer: they meet along the station meet ([`station_meet`]), which is that pair's
    ///   evidence that they meet nowhere else near the crease. That is sampled, not proved:
    ///   recorded `Owed::CreaseStations` on the meet's edge (the pin asks no such pair).
    /// - the two walls at a corner where their planes differ, once their corners are read to lie on the
    ///   two sides of the plane between them ([`Read::parts_keep_apart`]).
    fn decided(
        &self,
        ended: &BTreeMap<EdgeId, [FaceId; 2]>,
        built: &Built,
        (body, made, kept_moved): (&Brep, &Brep, bool),
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<BTreeSet<(FaceId, FaceId)>, OffsetError> {
        let new = |f: FaceId| built.faces.get(&f).copied().ok_or_else(defect);
        let mut out = BTreeSet::new();
        for group in &self.splines {
            for &f in group {
                out.insert((f, new(f)?));
            }
        }
        for (&e, &[f, g]) in ended {
            out.insert((new(f)?, new(g)?));
            let image = built.edges.get(&e).copied().ok_or_else(defect)?;
            cx.scratch
                .owe(Owed::CreaseStations, Some(Entity::Edge(image)));
            if kept_moved {
                out.insert((f, g));
                cx.scratch.owe(Owed::CreaseStations, Some(Entity::Edge(e)));
            }
        }
        if self.skewed.is_empty() {
            return Ok(out);
        }
        // the wall that begins, and the one that ends, with each rim edge
        let (mut begins, mut ends) = (BTreeMap::new(), BTreeMap::new());
        for (chains, walls) in self.chains.chunks(256).zip(built.walls.chunks(256)) {
            crate::shared_edge::pay(chains.len(), budget, cx.stop)?;
            for (chain, &wall) in chains.iter().zip(walls) {
                begins.insert(chain.first()?.edge, wall);
                ends.insert(chain.last()?.edge, wall);
            }
        }
        for (&v, [(before, _), (after, _)]) in &self.skewed {
            let two = (ends.get(&before.edge), begins.get(&after.edge));
            let ((Some(&a), Some(&b)), Some(at)) = (two, built.corners.get(&v)) else {
                continue;
            };
            let uses = [a, b]
                .iter()
                .filter_map(|&f| made.face(f))
                .flat_map(scx_brep::Face::loops)
                .map(|lp| lp.uses().len())
                .sum();
            crate::shared_edge::pay(uses, budget, cx.stop)?;
            if self.parts_keep_apart((body, made), (v, at), [a, b]) == Some(true) {
                out.insert((a.min(b), a.max(b)));
            }
        }
        Ok(out)
    }

    /// Whether the walls `faces`, one ending and one beginning at the corner `v`, lie each on its own
    /// side of the plane the two faces' parts meet in there: that of the crease and the way its images
    /// go, `f + g`. Every edge of both is straight, so each is within the hull of its corners, and
    /// those are read. Their corners `at` that corner, the ends of the edges between the layers there,
    /// lie on the plane to half the zone, on one line through `v` for each wall. Any other corner,
    /// however near, stands off it by more than the zone. The walls then come within the zone of each
    /// other only along those edges.
    ///
    /// Two walls that turn by a hair lie nearly in one plane along their whole length, where the search
    /// for their crossing may not end.
    fn parts_keep_apart(
        &self,
        (body, made): (&Brep, &Brep),
        (v, at): (VertexId, &[VertexId]),
        faces: [FaceId; 2],
    ) -> Option<bool> {
        let [(_, f), (_, g)] = *self.ups.get(&v)?.as_slice() else {
            return None;
        };
        let corner = body.vertex(v)?;
        let crease = corner
            .edges()
            .find(|e| matches!(self.kinds.get(&e.id()), Some(Kind::Crease(_))))?;
        let [from, to] = crease
            .ends()
            .map(|v| body.vertex(v).map(scx_brep::Vertex::point));
        let across = (to? - from?).cross(f + g).normalized()?.as_vec();
        let res = body.resolution();
        let mut sides = [0.0; 2];
        for (side, &face) in sides.iter_mut().zip(&faces) {
            for u in made.face(face)?.loops().flat_map(scx_brep::Loop::uses) {
                let line = matches!(
                    u.edge().shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                );
                if !line {
                    return None;
                }
                for w in u.edge().ends() {
                    let off = (made.vertex(w)?.point() - corner.point()).dot(across);
                    if at.contains(&w) {
                        if off.abs() > res.approx().mm() {
                            return Some(false);
                        }
                        continue;
                    }
                    if off.abs() <= res.zone().mm() || off * *side < 0.0 {
                        return Some(false);
                    }
                    *side = off;
                }
            }
        }
        let [a, b] = sides;
        Some((a < 0.0 && b > 0.0) || (a > 0.0 && b < 0.0))
    }

    /// The up direction at `v` on face `f`.
    fn up(&self, v: VertexId, f: FaceId) -> Result<Vec3, OffsetError> {
        self.ups
            .get(&v)
            .and_then(|r| r.iter().find(|(g, _)| *g == f))
            .map(|(_, u)| *u)
            .ok_or_else(defect)
    }

    /// The creases between two spline faces whose up sides agree at both ends and part
    /// between them (row `PF1465`, a loft's span seams): decided up front from the ups, each
    /// with its pair of faces. Their meet lies past the seam on both offsets, so it is met on
    /// the offsets of the faces' surfaces extended ([`extended_offset`]), station by station
    /// along the source crease ([`station_meet`]).
    fn tangent_ended(&self, body: &Brep) -> Result<BTreeMap<EdgeId, [FaceId; 2]>, OffsetError> {
        let mut out = BTreeMap::new();
        for (&id, &kind) in &self.kinds {
            let Kind::Crease([f, g]) = kind else {
                continue;
            };
            let splines = [f, g].iter().all(|&k| {
                body.face(k)
                    .is_some_and(|face| matches!(face.surface(), Surface::Nurbs(_)))
            });
            let [a, b] = body.edge(id).ok_or_else(defect)?.ends();
            if splines
                && same_dir(self.up(a, f)?, self.up(a, g)?)
                && same_dir(self.up(b, f)?, self.up(b, g)?)
            {
                out.insert(id, [f, g]);
            }
        }
        Ok(out)
    }

    /// How far the faces of the tangent-ended crease `e` are extended for a layer at height
    /// `h` ([`extended_base`]): `|h|` (row `PF1465`: the meet of a crease bent between tangent
    /// ends lies past the seam on both offsets, up to the height away); for a near-G1 join
    /// (row `PF4144`) the widest its offsets part across it at that height, their read
    /// parting scaled to `h`: there the meet lies between the two faces' moves of the edge,
    /// within half their distance of each (the offsets' sections across the edge turn by the
    /// small angle between the normals), so this is twice what it needs.
    fn extension(&self, e: EdgeId, h: f64) -> f64 {
        match self.near.get(&e) {
            Some(p) if self.reach > 0.0 => p.widest * h.abs() / self.reach,
            _ => h.abs(),
        }
    }

    /// Which end of the arc a tip at `v` becomes the edge `e` there has; 0 for any other vertex.
    fn side_at(&self, v: VertexId, e: EdgeId) -> usize {
        self.tips
            .get(&v)
            .and_then(|t| t.sides.get(&e))
            .copied()
            .unwrap_or(0)
    }

    /// The one up direction at `v`, where every face round it agrees; none at a cone's tip.
    fn smooth_up(&self, v: VertexId) -> Option<Vec3> {
        if self.tips.contains_key(&v) {
            return None;
        }
        one_up(self.ups.get(&v)?)
    }

    /// The rim loops cut into wall runs (`self.chains`), and the wall plane at each rim
    /// vertex where sharp edges end inside a run (`self.walls_at`).
    fn chains(&mut self, body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<(), OffsetError> {
        let mut out_of: BTreeMap<VertexId, Rim> = BTreeMap::new();
        for (&edge, kind) in &self.kinds {
            if !matches!(kind, Kind::Rim(_)) {
                continue;
            }
            let e = body.edge(edge).ok_or_else(defect)?;
            let fin = e.fins().next().ok_or_else(defect)?;
            let travel = fin.sense;
            let [a, b] = e.ends();
            let (from, to) = if travel == Sense::Forward {
                (a, b)
            } else {
                (b, a)
            };
            let rim = Rim {
                edge,
                travel,
                from,
                to,
            };
            if out_of.insert(from, rim).is_some() {
                return Err(sheet(SheetWhy::Corner { vertex: from }));
            }
        }
        let mut left: BTreeSet<VertexId> = out_of.keys().copied().collect();
        while let Some(start) = left.pop_first() {
            let mut cycle: Vec<Rim> = Vec::new();
            let mut v = start;
            loop {
                let rim = *out_of
                    .get(&v)
                    .ok_or_else(|| sheet(SheetWhy::Corner { vertex: v }))?;
                cycle.push(rim);
                v = rim.to;
                if v == start {
                    break;
                }
                if !left.remove(&v) {
                    return Err(sheet(SheetWhy::Corner { vertex: v }));
                }
            }
            let walls = cycle
                .iter()
                .map(|r| self.wall(body, r, budget, stop))
                .collect::<Result<Vec<_>, _>>()?;
            self.cut(&cycle, &walls)?;
        }
        Ok(())
    }

    /// One rim loop and its walls cut into runs at every change of wall.
    fn cut(&mut self, cycle: &[Rim], walls: &[Wall]) -> Result<(), OffsetError> {
        let pairs: Vec<(Rim, &Wall)> = cycle.iter().copied().zip(walls).collect();
        let n = pairs.len();
        let (Some(&(first, first_wall)), Some(&(_, last_wall))) = (pairs.first(), pairs.last())
        else {
            return Err(defect());
        };
        // A run starts where the wall differs from the one before it (round the loop): the
        // walls of adjacent rim edges that lie in one plane are one planar face, so a flat end
        // or a box's lip is one face, not one per rim edge as the pin builds them (ruled 12-14,
        // "thicken rim walls, final").
        let mut breaks: Vec<usize> = Vec::new();
        if n > 1 {
            let mut before = last_wall;
            for (i, (r, w)) in pairs.iter().enumerate() {
                if !same_plane(before, w) || self.tips.contains_key(&r.from) {
                    breaks.push(i);
                }
                before = w;
            }
        }
        let corner = |v| sheet(SheetWhy::Corner { vertex: v });
        let Some(&start) = breaks.first() else {
            let ends = if matches!(first_wall, Wall::On(Surface::Plane(_))) {
                Ends::Ring
            } else {
                if self.smooth_up(first.from).is_none() {
                    return Err(corner(first.from));
                }
                Ends::Seam
            };
            for (k, r) in cycle.iter().enumerate() {
                let inside = k > 0 || ends == Ends::Ring;
                if inside
                    && self.smooth_up(r.from).is_none()
                    && let Wall::On(w) = first_wall
                {
                    self.walls_at.insert(r.from, w.clone());
                }
            }
            self.chains.push(Chain {
                uses: cycle.to_vec(),
                wall: first_wall.clone(),
                ends,
            });
            return Ok(());
        };
        for (k, &b) in breaks.iter().enumerate() {
            let next = breaks.get(k + 1).copied().unwrap_or(start + n);
            let run: Vec<(Rim, &Wall)> = pairs
                .iter()
                .cycle()
                .skip(b)
                .take(next - b)
                .copied()
                .collect();
            let Some(&(head, wall)) = run.first() else {
                return Err(defect());
            };
            if self.smooth_up(head.from).is_none() && !self.tips.contains_key(&head.from) {
                let before = (b + n).checked_sub(1).and_then(|i| pairs.get(i % n));
                let &(tail, last) = before.ok_or_else(defect)?;
                let (Wall::On(p @ Surface::Plane(_)), Wall::On(q @ Surface::Plane(_))) =
                    (last, wall)
                else {
                    return Err(corner(head.from));
                };
                let two = [(tail, p.clone()), (head, q.clone())];
                self.skewed.insert(head.from, two);
            }
            for (r, _) in run.iter().skip(1) {
                if self.smooth_up(r.from).is_none()
                    && let Wall::On(w) = wall
                {
                    self.walls_at.insert(r.from, w.clone());
                }
            }
            self.chains.push(Chain {
                uses: run.iter().map(|(r, _)| *r).collect(),
                wall: wall.clone(),
                ends: Ends::Open,
            });
        }
        Ok(())
    }

    /// The wall on a rim edge: the surface its face's up direction sweeps along it, its
    /// front away from the face's material.
    fn wall(
        &self,
        body: &Brep,
        rim: &Rim,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Wall, OffsetError> {
        let e = body.edge(rim.edge).ok_or_else(defect)?;
        let Some(Kind::Rim(f)) = self.kinds.get(&rim.edge).copied() else {
            return Err(defect());
        };
        let face = body.face(f).ok_or_else(defect)?;
        let surface = face.surface().clone();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Err(defect());
        };
        // The face's up side at the rim's parameter `t`.
        let zone = body.resolution().zone().mm();
        let up_at =
            |t: f64, budget: &mut Budget| normal_along(&self.first, face, e, t, zone, budget, stop);
        let fail = || sheet(SheetWhy::Wall { edge: rim.edge });
        let sign = rim.travel.sign();
        // Four samples along the edge (the last is the first again on a closed one).
        let ts: [f64; 4] = core::array::from_fn(|k| {
            interval.min() + interval.length() * f64::from(u8::try_from(k).unwrap_or(0)) / 3.0
        });
        // at an end on a pole of the face, the normals' limit there
        let [start, end] = e.ends();
        let limit = |v| {
            self.poles
                .contains(&(v, f))
                .then(|| self.up(v, f))
                .transpose()
        };
        let limits = [limit(start)?, None, None, limit(end)?];
        let mut ups = [Vec3::new(0.0, 0.0, 0.0); 4];
        let from = body.vertex(rim.from).ok_or_else(defect)?.point();
        if let Some(place) = self.places.get(&rim.edge) {
            for ((u, &t), limit) in ups.iter_mut().zip(&ts).zip(limits) {
                *u = if let Some(up) = limit {
                    up
                } else {
                    let n = surface.normal(place.uv(t), [Approach::Above; 2]);
                    n.ok_or_else(fail)?.as_vec()
                };
            }
            let at = ts.iter().copied().zip(ups);
            // The plane has to hold the rim's images too, which are made from its pcurve: a rim that lies
            // off its face in the plane of the normals may have a pcurve that leaves that plane, and
            // is ruled then. Read at the four samples; [`Read::layer`] holds the images to the plane.
            let aim = body.resolution().approx().mm();
            let holds = |p: &Plane| {
                let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
                let off = |t: f64| (surface.point(place.uv(t)) - o).dot(z).abs();
                ts.iter().all(|&t| off(t) <= aim)
            };
            match spline_rim::plane(curve, *interval, from, sign, at, SAME) {
                Some(p) if holds(&p) || !spline_rim::rules(curve, *interval) => {
                    return Ok(Wall::On(Surface::Plane(p)));
                }
                Some(_) => return Ok(Wall::Ruled),
                // A circle on a revolution (a parallel) has its image on each layer in closed
                // form, a circle about the axis (`certified_image`, as in `crate::sheets`), so
                // its normals sweep a cylinder or cone, read below as on a surface of
                // revolution in closed form: a parallel where the meridian runs square to the
                // axis has axial normals and a cylinder wall (row `PF5015`, the dome's top).
                None if matches!(curve, Curve::Circle(_)) && is_revolution(&surface) => {}
                // Any other rim, a circle on a net among them (row `PF12208`, a crowned patch
                // trimmed round): ruled between the rim and its image.
                None if spline_rim::rules(curve, *interval) => return Ok(Wall::Ruled),
                None => return Err(fail()),
            }
        } else {
            for (u, &t) in ups.iter_mut().zip(&ts) {
                *u = up_at(t, budget)?;
            }
        }
        match curve {
            Curve::Line(l) => {
                if !ups.iter().all(|u| same_dir(*u, ups[0])) {
                    return Err(fail());
                }
                let d = l.direction() * sign;
                let frame = Frame::new(from, d.cross(ups[0]), d).ok_or_else(fail)?;
                Ok(Wall::On(Surface::Plane(Plane::new(frame))))
            }
            Curve::Circle(c) => {
                let cf = c.frame();
                let (o, r) = (cf.origin(), c.radius().mm());
                let axis = cf.z().as_vec();
                let turn = axis * c.sense().sign();
                // The normal in the circle's frame at each sample: axial, radial, along.
                let parts: Vec<[f64; 2]> = ts
                    .iter()
                    .zip(&ups)
                    .map(|(&t, u)| {
                        let p = curve.point(t);
                        let radial = (p - o) * (1.0 / r);
                        let along = turn.cross(radial);
                        (u.dot(along).abs() <= SAME).then(|| [u.dot(axis), u.dot(radial)])
                    })
                    .collect::<Option<Vec<_>>>()
                    .ok_or_else(fail)?;
                let [alpha, beta] = *parts.first().ok_or_else(fail)?;
                if !parts
                    .iter()
                    .all(|p| (p[0] - alpha).abs() <= SAME && (p[1] - beta).abs() <= SAME)
                {
                    return Err(fail());
                }
                let mid_t = interval.min() + interval.length() / 2.0;
                let mid = curve.point(mid_t);
                let mid_up = up_at(mid_t, budget)?;
                let mid_along = turn.cross((mid - o) * (1.0 / r)) * sign;
                let outward = mid_along.cross(mid_up);
                let x = from - o;
                let mut candidates: Vec<Surface> = Vec::new();
                if alpha.abs() <= SAME {
                    let z = if axis.dot(outward) >= 0.0 {
                        axis
                    } else {
                        -axis
                    };
                    let frame = Frame::new(o, z, x).ok_or_else(fail)?;
                    candidates.push(Surface::Plane(Plane::new(frame)));
                } else {
                    for z in [axis, -axis] {
                        let frame = Frame::new(o, z, x).ok_or_else(fail)?;
                        for sense in [Sense::Forward, Sense::Reversed] {
                            if beta.abs() <= SAME {
                                if let Ok(k) = Cylinder::new(frame, c.radius(), sense) {
                                    candidates.push(Surface::Cylinder(k));
                                }
                            } else {
                                // A cone's sense also turns which way its height runs, so
                                // both signs of the opening are tried with each.
                                let half = scx_num::fmath::atan(beta / alpha).abs();
                                // The one that opens as the normals do is asked for by its sign:
                                // on a wall near flat the other, its mirror image, passes within
                                // the resolution of the samples below too.
                                for h in [half, -half] {
                                    if let Ok(k) = Cone::new(frame, c.radius(), h, sense)
                                        && k.slope_along_z() * alpha * z.dot(axis) * beta > 0.0
                                    {
                                        candidates.push(Surface::Cone(k));
                                    }
                                }
                            }
                        }
                    }
                }
                for w in candidates {
                    let mut holds = true;
                    for (&t, u) in ts.iter().zip(&ups) {
                        let p = curve.point(t);
                        holds =
                            on(&w, p, zone, budget, stop)? && on(&w, p + *u, zone, budget, stop)?;
                        if !holds {
                            break;
                        }
                    }
                    if holds && normal_at(&w, mid, budget, stop)?.dot(outward) > 0.0 {
                        return Ok(Wall::On(w));
                    }
                }
                Err(fail())
            }
            // An ellipse rim on a plane (row `PF3013`, a plane sheet cut by a cylinder off its
            // axis): every up is the plane's one normal, so the wall is the rim slid along it,
            // the procedural extrusion of the ellipse itself, exact at any length of arc (the
            // circle's cylinder above, an elliptic one here). Its `v` runs along the up
            // direction or against it, whichever turns its front away from the material.
            Curve::Ellipse(_) if matches!(surface, Surface::Plane(_)) => {
                let up = ups[0];
                let mid_t = interval.min() + interval.length() / 2.0;
                let tangent = *curve
                    .jet::<1>(mid_t, Approach::Above)
                    .d
                    .first()
                    .ok_or_else(fail)?;
                let outward = (tangent * sign).cross(up);
                // `S = G(u) + v d`: its natural normal is `G' x d`.
                let rate = if tangent.cross(up).dot(outward) > 0.0 {
                    1.0
                } else {
                    -1.0
                };
                let along = (up * rate).normalized().ok_or_else(fail)?.as_vec();
                Ok(Wall::Extruded { along, rate })
            }
            // Any other rim on a plane, sphere or cylinder: its image is the rim moved by the
            // offset's affine map (`certified_image`), at the rim's own parameter, so the
            // normals sweep a plane where they and the rim lie in one, else the surface ruled
            // between the rim and its image (rows `PF1466`, `PF2760`).
            // So is a rim on a cone or torus, by the fit of its image (`is_bent`).
            _ if moves_affine(&surface) || is_bent(&surface, curve) => {
                let at = ts.iter().copied().zip(ups);
                match spline_rim::plane(curve, *interval, from, sign, at, SAME) {
                    Some(p) => Ok(Wall::On(Surface::Plane(p))),
                    None if spline_rim::rules(curve, *interval) => Ok(Wall::Ruled),
                    None => Err(fail()),
                }
            }
            _ => Err(sheet(SheetWhy::Edge { edge: rim.edge })),
        }
    }

    /// `how` with a [`Thicken::Toward`] resolved to `Out` or `In` by the side of the sheet
    /// its point is on, read at the sheet's nearest point.
    fn side(
        &self,
        body: &Brep,
        how: Thicken,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Thicken, OffsetError> {
        side_of(body, &self.faces, how, budget, stop)
    }

    /// The sheet moved `h` along its up side: each face on its offset, each smooth or rim
    /// edge on its closed-form image, each sharp edge on the meet of its faces' offsets,
    /// each vertex moved along its normal or, where sharp edges end, at their meet.
    #[expect(
        clippy::too_many_lines,
        reason = "one layer: its faces, edges and vertices are placed in turn, each from the ones before"
    )]
    fn layer(
        &self,
        body: &Brep,
        h: f64,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Layer, OffsetError> {
        let aim = body.resolution().approx().mm();
        let zone = body.resolution().zone().mm();
        let mut faces = BTreeMap::new();
        // the exact offsets of the faces met on their extended offsets, for the stations
        let mut exact = BTreeMap::new();
        let mut deferred = Vec::new();
        let mut routes = BTreeMap::new();
        // the uv map of each face moved in closed form, for the edges its offset bends
        let mut maps = BTreeMap::new();
        let ended = self.tangent_ended(body)?;
        let mut collapsed: Vec<(FaceId, OffsetSurfaceError)> = Vec::new();
        for &f in &self.faces {
            let face = body.face(f).ok_or_else(defect)?;
            // A piece of a surface whose offset is made already (row `PF7527`): the same one, with
            // what it owes.
            let shared = self.shared.get(&f).copied();
            if let Some(first) = shared.filter(|&first| first != f) {
                if let Some(&(_, cause)) = collapsed.iter().find(|(k, _)| *k == first) {
                    collapsed.push((f, cause));
                    continue;
                }
                let surface = faces.get(&first).cloned().ok_or_else(defect)?;
                faces.insert(f, surface);
                if let Some(&made) = routes.get(&first) {
                    routes.insert(f, made);
                }
                let owes: Vec<LayerFit> = deferred
                    .iter()
                    .filter(|(k, _)| *k == first)
                    .map(|&(_, fit)| fit)
                    .collect();
                deferred.extend(owes.into_iter().map(|fit| (f, fit)));
                continue;
            }
            let along = h;
            let creases = || ended.iter().filter(|(_, pair)| pair.contains(&f));
            let grown = creases()
                .map(|(&e, _)| self.extension(e, h))
                .reduce(f64::max);
            // a face whose tangent-ended creases are near-G1 joins only (row `PF4144`): its
            // net, as any face's, extended past its sides by their partings below
            let near_only = creases().all(|(e, _)| self.near.contains_key(e));
            // one piece's surface is not extended past a side the others do not have
            let pieces = || {
                self.shared
                    .iter()
                    .filter(|&(_, first)| Some(*first) == shared)
            };
            if shared.is_some()
                && ended
                    .values()
                    .flatten()
                    .any(|g| pieces().any(|(k, _)| k == g))
            {
                return Err(sheet(SheetWhy::Net { face: f }));
            }
            if let Some(grown) = grown.filter(|_| !near_only) {
                let (surface, offset, fit) = extended_offset(
                    face.surface(),
                    (along, grown),
                    (aim, zone, proofs),
                    budget,
                    stop,
                )?
                .ok_or_else(|| sheet(SheetWhy::Net { face: f }))?;
                // the retry first: a later Sampled note joined over the deferral would absorb
                // it (`Brep::owe`), placed after it the deferral takes another edge
                deferred.extend(refit_of(&offset, aim).map(|k| (f, k)));
                deferred.extend(fit.map(|k| (f, k)));
                faces.insert(f, surface);
                exact.insert(f, offset);
                continue;
            }
            let reach = || match face.surface() {
                Surface::Cone(_) => face.uv_extent(),
                // every piece's, where the offset is all of theirs; a fold in the box refuses as
                // the group's sweep, proved over one box too, would
                _ if shared.is_some() => pieces()
                    .map(|(&k, _)| body.face(k)?.uv_box())
                    .reduce(|a, b| Some(a?.union(b?)))?,
                _ => face.uv_box(),
            };
            let made = match offset_with(
                face.surface(),
                Length::from_mm(along),
                (reach, None),
                Apex::Carried,
                (aim, Some(zone), proofs),
                budget,
                stop,
            ) {
                // A cylinder shrunk until it holds no face (the pin's `offset_collapses`
                // below `aim / 10`, `OffsetGeometryCreation`), or until an edge of the face
                // on it would be no longer than the zone (an arc of the bend's rim, rows
                // `PF5878`): the face collapses and its neighbours are mated across it; where
                // its edges stay, the face is kept. Decided before the layer is built, from
                // the face's own edges moved onto its offset.
                Ok(made) => match shrunk_away(face, &made, (aim, zone)) {
                    Shrunk::Kept => made,
                    Shrunk::Away => {
                        let part = match face.surface() {
                            Surface::Torus(_) => Part::Tube,
                            _ => Part::Radius,
                        };
                        let cause = OffsetSurfaceError::Collapses {
                            part,
                            radius: 0.0,
                            at: along,
                        };
                        collapsed.push((f, cause));
                        continue;
                    }
                    // A rim that is no edge on a face that cannot be deleted (a shrunk sphere
                    // or tube), or a closed rim not proved within the zone: the offset's
                    // topology changes (an edge's ends meet), refused before anything is
                    // built. Not a collapse: the face keeps its size, so the meridian route
                    // (which reads only a collapse) does not take it (row `PF5878`).
                    Shrunk::Unbuilt | Shrunk::Unresolved => {
                        return Err(OffsetError::Unsupported(
                            OffsetUnsupported::TopologyChanges {
                                faces: vec![f],
                                cause: None,
                            },
                        ));
                    }
                },
                // A face whose offset collapses whole (a bend thickened toward its axis by its
                // radius or more) has no offset face: its neighbours are mated across it
                // (`Read::mated`, row `PF5727`), as the pin's executive puts it in
                // `collapsed_faces`; this is the closed form's answer for the face, read as
                // the pin reads its offset's `None`, not a retry.
                Err(
                    cause @ OffsetSurfaceError::Collapses {
                        part: Part::Radius | Part::Tube | Part::Round | Part::Everywhere,
                        ..
                    },
                ) => {
                    collapsed.push((f, cause));
                    continue;
                }
                Err(cause) => {
                    return Err(OffsetError::Faces(OffsetFacesError::Face {
                        face: f,
                        cause,
                    }));
                }
            };
            if made.route == crate::surface::Route::Closed {
                maps.insert(f, made.map);
            }
            // A revolution's offset is already its fitted net (`Route::Revolved`).
            let (surface, fit) = if h != 0.0
                && is_spline(face.surface())
                && made.route != crate::surface::Route::Revolved
            {
                layer_net(&made, aim, budget, stop)?
                    .ok_or_else(|| sheet(SheetWhy::Net { face: f }))?
            } else {
                (made.surface.clone(), deferred_fit(&made))
            };
            // the retry first, so the deferral keeps an edge of its own (as above)
            deferred.extend(refit_of(&made.surface, aim).map(|k| (f, k)));
            deferred.extend(fit.map(|k| (f, k)));
            // A face left on a procedural surface (a revolution's offset, `Route::Revolved`):
            // its edges' images are taken as `crate::sheets` takes them on it.
            if matches!(surface, Surface::Procedural(_)) {
                routes.insert(f, (made.route, made.map));
            }
            // A near-G1 join's meet lies past one face's offset or both, by up to half the
            // offsets' parting there (row `PF4144`): the net is continued ruled past its sides
            // by the parting ([`Read::extension`]). The meet is solved on the exact offset of
            // the face's own surface, read past its sides on its end pieces run on
            // ([`near_tangent_meet`]), not on the offset of the surface continued ruled, as a
            // crease bent between tangent ends is ([`extended_offset`]): offsetting the
            // continued surface costs 10 to 25 times the face's own offset here (its fold
            // check and fit run over a continuation a parting wide).
            let surface = match grown {
                Some(grown) => {
                    let (wide, _) = extended_base(&surface, grown)
                        .ok_or_else(|| sheet(SheetWhy::Net { face: f }))?;
                    exact.insert(f, made.surface.clone());
                    wide
                }
                None => surface,
            };
            faces.insert(f, surface);
        }
        // The faces whose offsets collapse whole, mated across (row `PF5727`); a collapse
        // that cannot be mated is the refusal, as before.
        let collapse = match collapsed.first() {
            None => Collapse::default(),
            Some(&(face, cause)) => {
                let set = collapsed.iter().map(|&(f, _)| f).collect();
                self.mated(body, set, (face, cause))
                    .ok_or(OffsetError::Faces(OffsetFacesError::Face { face, cause }))?
            }
        };
        let mut points = BTreeMap::new();
        let mut apart: BTreeMap<VertexId, (EdgeId, Point3)> = BTreeMap::new();
        let mut rounding: BTreeMap<VertexId, f64> = BTreeMap::new();
        // the creases whose image is the crease itself, moved
        let mut moved: BTreeSet<EdgeId> = BTreeSet::new();
        for v in body.vertices() {
            if collapse.apex.contains_key(&v.id()) {
                continue;
            }
            if let Some(u) = self.smooth_up(v.id()) {
                points.insert(v.id(), v.point() + u * h);
            }
        }
        let mut tips = BTreeMap::new();
        for (&v, tip) in &self.tips {
            let moved = tip
                .moved(h)
                .ok_or_else(|| sheet(SheetWhy::Corner { vertex: v }))?;
            tips.insert(v, moved);
        }
        // Where the edge `e` ends at `v`, once known.
        let end_at =
            |points: &BTreeMap<VertexId, Point3>, v: VertexId, e: EdgeId| match tips.get(&v) {
                Some(t) => t.ends.get(self.side_at(v, e)).copied(),
                None => points.get(&v).copied(),
            };
        let mut edges = BTreeMap::new();
        let mut bounds = BTreeMap::new();
        let mut given: BTreeMap<FaceId, Vec<BentUse>> = BTreeMap::new();
        let mut records = BTreeMap::new();
        let mut refit = Vec::new();
        for (&id, &kind) in &self.kinds {
            let e = body.edge(id).ok_or_else(defect)?;
            let [a, b] = e.ends();
            // A collapsed face's open edges close on the apex, and of the two edges it has to
            // its neighbours the first is their crease, the other its twin.
            if collapse.closed.contains(&id) || collapse.same.contains_key(&id) {
                continue;
            }
            // the layer's edge keeps the pcurve of a loose rim and no record of its gap
            if let Some(reach) = self.loose.get(&id)
                && let Some(surface) = faces.get(&reach.face)
                && !reach.held_on(surface, zone, budget, stop)?
            {
                return Err(sheet(SheetWhy::Edge { edge: id }));
            }
            if let Some(&[f, g]) = collapse.mated.get(&id) {
                let (Some(sf), Some(sg), Some(EdgeShape::Curve { curve, interval })) =
                    (faces.get(&f), faces.get(&g), Some(e.shape()))
                else {
                    return Err(collapse.refusal());
                };
                // each end's hint between where the two neighbours move it, `f` at the end
                // itself and `g` at its partner across the collapsed face
                let hint = |v: VertexId| -> Result<Point3, OffsetError> {
                    let w = collapse.partner(v).ok_or_else(defect)?;
                    let pv = body.vertex(v).ok_or_else(defect)?.point() + self.up(v, f)? * h;
                    let pw = body.vertex(w).ok_or_else(defect)?.point() + self.up(w, g)? * h;
                    Ok(pv + (pw - pv) * 0.5)
                };
                let (ha, hb) = (hint(a)?, hint(b)?);
                let met = if let Some(line) = plane_meet(sf, sg, ha, hb - ha) {
                    Some(Met {
                        curve: Curve::Line(line),
                        interval: *interval,
                        record: None,
                    })
                } else {
                    let boxes = [f, g].map(|k| body.face(k).and_then(scx_brep::Face::uv_box));
                    crease_meet(
                        [sf, sg],
                        boxes,
                        (curve, *interval),
                        [ha, hb],
                        body.resolution(),
                        budget,
                        stop,
                    )?
                };
                let met = met.ok_or_else(|| collapse.refusal())?;
                refit.push(id);
                if let Some(r) = met.record {
                    records.insert(id, r);
                }
                edges.insert(
                    id,
                    EdgeShape::Curve {
                        curve: met.curve,
                        interval: met.interval,
                    },
                );
                continue;
            }
            let shape = match (kind, e.shape()) {
                (Kind::Collapsed, _) => match tips.get(&a) {
                    Some(t) if self.tips.get(&a).is_some_and(|t| t.edge == id) => t.arc.clone(),
                    _ => EdgeShape::Collapsed,
                },
                // On a procedural layer face, a line or circle the offset moves in closed form
                // takes the closed-form arm below, as in `crate::sheets` (`fitted_on`).
                (Kind::Rim(f) | Kind::Smooth(f), EdgeShape::Curve { curve, interval })
                    if let Some(place) = self.places.get(&id)
                        && routes.get(&f).is_none_or(|(route, _)| match body.face(f) {
                            Some(face) => {
                                sheets_fitted_on(*route, face.surface(), curve, *interval, h)
                            }
                            None => true,
                        }) =>
                {
                    let image = match (faces.get(&f), routes.get(&f)) {
                        (Some(Surface::Nurbs(net)), _) => place
                            .image(net, *interval, aim, budget, stop)?
                            .ok_or_else(|| sheet(SheetWhy::Edge { edge: id }))?,
                        // The fitted image of the edge's pcurve on the procedural offset, the
                        // one `offset_sheets` makes (`rail::image`, row `PF5015`). Its uses keep
                        // the source's pcurves, so only a map that leaves uv as it is serves.
                        (Some(s), Some((_, map))) if *map == UvMap::IDENTITY => {
                            let pcurve = e
                                .uses()
                                .filter(|u| u.face().id() == f)
                                .find_map(|u| match u.geom() {
                                    UseGeom::Pcurve { curve, .. } => Some(curve.clone()),
                                    UseGeom::Point(_) => None,
                                })
                                .ok_or_else(defect)?;
                            rail_image(s, map, &pcurve, *interval, aim, budget, stop)?
                                .ok_or_else(|| sheet(SheetWhy::Edge { edge: id }))?
                        }
                        (Some(_), Some(_)) => return Err(sheet(SheetWhy::Edge { edge: id })),
                        _ => return Err(defect()),
                    };
                    let held = match (image.bound, place) {
                        // The image is made from one use's pcurve; the record both uses take
                        // is proved for the other's own.
                        (b, Place::Pcurve(first)) => {
                            let on = faces.get(&f).ok_or_else(defect)?;
                            let mut held = b;
                            for u in e.uses() {
                                let UseGeom::Pcurve { curve: other, .. } = u.geom() else {
                                    continue;
                                };
                                if other != first {
                                    held = spline_rim::also_holds(
                                        held.as_ref(),
                                        (on, other, &image.curve),
                                        *interval,
                                        aim,
                                        budget,
                                        stop,
                                    )?
                                    .map(Some)
                                    .ok_or_else(|| sheet(SheetWhy::Edge { edge: id }))?;
                                }
                            }
                            held
                        }
                        (b, _) => b,
                    };
                    if let Some(b) = held {
                        bounds.insert(id, b);
                    }
                    if end_at(&points, a, id).is_none() || end_at(&points, b, id).is_none() {
                        refit.push(id);
                    }
                    EdgeShape::Curve {
                        curve: image.curve,
                        interval: *interval,
                    }
                }
                // A hole's rim on a cone or torus, whose offset bends it: fitted from its pcurve
                // on the moved surface, as `offset_sheets` fits it, and held for every other use.
                (Kind::Rim(f) | Kind::Smooth(f), EdgeShape::Curve { curve, interval })
                    if body.face(f).is_some_and(|k| is_bent(k.surface(), curve)) =>
                {
                    let refused = || sheet(SheetWhy::Edge { edge: id });
                    let mut on: Vec<Kept<'_>> = Vec::new();
                    let mut uses = Vec::new();
                    for u in e.uses() {
                        let g = u.face().id();
                        let (Some(s), Some(map), UseGeom::Pcurve { curve: own, .. }) =
                            (faces.get(&g), maps.get(&g), u.geom())
                        else {
                            return Err(refused());
                        };
                        let moved = carried(map, own, budget)
                            .map_err(|_| OffsetError::Exhausted)?
                            .ok_or_else(refused)?;
                        on.push((s, moved.clone()));
                        uses.push((g, (id, u.sense(), moved)));
                    }
                    let image = kept_image(&on, *interval, (aim, zone), (budget, stop))?
                        .ok_or_else(refused)?;
                    bounds.extend(image.bound.map(|b| (id, b)));
                    for (g, used) in uses {
                        given.entry(g).or_default().push(used);
                    }
                    if end_at(&points, a, id).is_none() || end_at(&points, b, id).is_none() {
                        refit.push(id);
                    }
                    EdgeShape::Curve {
                        curve: image.curve,
                        interval: *interval,
                    }
                }
                (Kind::Rim(f) | Kind::Smooth(f), EdgeShape::Curve { curve, interval }) => {
                    let face = body.face(f).ok_or_else(defect)?;
                    let surface = face.surface();
                    let start = curve.point(interval.min());
                    // The up side at the curve's own start, not at its vertex: an edge curve
                    // held within its accuracy of the vertex (a traced rim) starts off it, and
                    // the vertex's normal then names an image the surface's offset does not
                    // take the start to (row `PF5015`, a spot mark cut by a column).
                    // the face's up side, read at the start
                    // (a cone's tip has one along each ruling)
                    let n = normal_along(&self.first, face, e, interval.min(), zone, budget, stop)?;
                    let up = match self.tips.get(&a) {
                        Some(_) => n,
                        None => self.up(a, f)?,
                    };
                    let moved = start + if n.dot(up) < 0.0 { -n } else { n } * h;
                    // A wall ruled between the rim and its image runs along both on the rim's own
                    // interval, so an image on another is refused.
                    let (c, iv) = certified_image(surface, curve, *interval, moved)
                        .ok()
                        .filter(|&(_, iv)| iv == *interval)
                        .ok_or_else(|| sheet(SheetWhy::Edge { edge: id }))?;
                    if end_at(&points, a, id).is_none() || end_at(&points, b, id).is_none() {
                        refit.push(id);
                    }
                    EdgeShape::Curve {
                        curve: c,
                        interval: iv,
                    }
                }
                (Kind::Crease([f, g]), EdgeShape::Curve { curve, interval }) => {
                    let (Some(sf), Some(sg)) = (faces.get(&f), faces.get(&g)) else {
                        return Err(defect());
                    };
                    let start = curve.point(interval.min());
                    let end = curve.point(interval.max());
                    let hint = start + (self.up(a, f)? + self.up(a, g)?) * (h / 2.0);
                    let met = if ended.contains_key(&id) {
                        let hint_b = end + (self.up(b, f)? + self.up(b, g)?) * (h / 2.0);
                        let (Some(xf), Some(xg)) = (exact.get(&f), exact.get(&g)) else {
                            return Err(defect());
                        };
                        let r = if let Some(parting) = self.near.get(&id) {
                            let uses: Vec<_> = e.uses().collect();
                            let pcurve = |k: FaceId| {
                                uses.iter().find(|u| u.face().id() == k).and_then(|u| {
                                    match u.geom() {
                                        UseGeom::Pcurve { curve, .. } => {
                                            Some((u.face().surface(), curve))
                                        }
                                        UseGeom::Point(_) => None,
                                    }
                                })
                            };
                            let (Some(pf), Some(pg)) = (pcurve(f), pcurve(g)) else {
                                return Err(defect());
                            };
                            near_tangent_meet(
                                [xf, xg],
                                [sf, sg],
                                aim,
                                (curve, *interval),
                                [pf, pg],
                                (h, parting.at),
                                (hint, hint_b),
                                body.resolution(),
                                budget,
                                stop,
                            )?
                        } else {
                            station_meet(
                                [xf, xg],
                                aim,
                                (curve, *interval),
                                (hint, 0.0),
                                Far::At(hint_b),
                                body.resolution(),
                                budget,
                                stop,
                            )?
                        };
                        r.map(|s| Met {
                            curve: s.curve,
                            interval: *interval,
                            record: Some(s.record),
                        })
                    } else if let Some((line, by)) = flat_meet(
                        [sf, sg],
                        curve,
                        [start, end],
                        [self.up(a, f), self.up(a, g)],
                        h,
                        hint,
                    ) {
                        if by == Flat::Moved {
                            moved.insert(id);
                        }
                        Some(Met {
                            curve: Curve::Line(line),
                            interval: *interval,
                            record: None,
                        })
                    } else {
                        let hint_b = end + (self.up(b, f)? + self.up(b, g)?) * (h / 2.0);
                        let boxes = [f, g].map(|k| body.face(k).and_then(scx_brep::Face::uv_box));
                        crease_meet(
                            [sf, sg],
                            boxes,
                            (curve, *interval),
                            [hint, hint_b],
                            body.resolution(),
                            budget,
                            stop,
                        )?
                    };
                    let met = met.ok_or_else(|| sheet(SheetWhy::Crease { edge: id }))?;
                    refit.push(id);
                    if let Some(r) = met.record {
                        records.insert(id, r);
                    }
                    EdgeShape::Curve {
                        curve: met.curve,
                        interval: met.interval,
                    }
                }
                _ => return Err(defect()),
            };
            edges.insert(id, shape);
        }
        // Where a collapsed face's open edges close: the apex.
        if !collapse.mated.is_empty()
            && !self.apexes(body, &collapse, (&faces, &edges), &mut points, budget, stop)?
        {
            return Err(collapse.refusal());
        }
        // Where sharp edges end: the meet of one with a wall or a third face's offset.
        for v in body.vertices() {
            if points.contains_key(&v.id()) || tips.contains_key(&v.id()) {
                continue;
            }
            let p = match self.skewed.get(&v.id()) {
                Some(rims) => {
                    let end =
                        self.parted_end(body, v, rims, (&edges, &moved), zone, budget, stop)?;
                    if let Some(far) = end.far {
                        apart.insert(v.id(), far);
                    }
                    rounding.insert(v.id(), end.rounding);
                    end.near
                }
                None => self.corner(body, v.id(), &faces, &edges, zone, budget, stop)?,
            };
            points.insert(v.id(), p);
        }
        for id in refit {
            let e = body.edge(id).ok_or_else(defect)?;
            let [a, b] = e.ends();
            let end = |v: VertexId| match apart.get(&v) {
                Some(&(rim, far)) if rim == id => Some(far),
                _ => end_at(&points, v, id),
            };
            let (Some(pa), Some(pb)) = (end(a), end(b)) else {
                return Err(defect());
            };
            let Some(EdgeShape::Curve { curve, interval }) = edges.get_mut(&id) else {
                return Err(defect());
            };
            // A NURBS image ends inside its domain: an end past it (an offset that would
            // have to be extended to meet it) has no foot on the curve.
            let reach = |f: Option<(f64, f64)>| {
                f.filter(|&(_, d)| !matches!(curve, Curve::Nurbs(_)) || d <= zone)
                    .map(|(t, _)| t)
            };
            let ta = reach(curve_foot(curve, pa, budget, stop)?);
            let tb = reach(curve_foot(curve, pb, budget, stop)?);
            let (Some(ta), Some(tb)) = (ta, tb) else {
                return Err(sheet(SheetWhy::Corner { vertex: a }));
            };
            // On a conic each end is read in the turn nearest the image's interval so far (the
            // edge's own, or the crease's ends moved up, `crease_meet`).
            // A closed crease (row `PF2720`) runs one whole turn from its vertex.
            let closed = a == b && matches!(curve, Curve::Circle(_) | Curve::Ellipse(_));
            let (ta, tb) = match curve {
                _ if closed => {
                    let ta = nearest_turn(ta, interval.min());
                    (ta, ta + core::f64::consts::TAU)
                }
                Curve::Circle(_) | Curve::Ellipse(_) => (
                    nearest_turn(ta, interval.min()),
                    nearest_turn(tb, interval.max()),
                ),
                _ => (ta, tb),
            };
            let long = match curve {
                _ if closed => true,
                Curve::Line(l) => (tb - ta) * l.direction().length() > zone,
                _ => tb > ta && (pb - pa).length() > zone,
            };
            match Extent1d::new(ta, tb) {
                Some(iv) if long => *interval = iv,
                _ => {
                    let faces = e.fins().map(|f| f.face).collect();
                    return Err(OffsetError::Unsupported(
                        OffsetUnsupported::TopologyChanges { faces, cause: None },
                    ));
                }
            }
        }
        // A planar wall holds the rim's image on a net, not only the normals it was read at.
        for chain in &self.chains {
            let Wall::On(Surface::Plane(plane)) = &chain.wall else {
                continue;
            };
            for r in chain
                .uses
                .iter()
                .filter(|r| self.places.contains_key(&r.edge))
            {
                let Some(EdgeShape::Curve { curve, interval }) = edges.get(&r.edge) else {
                    return Err(defect());
                };
                if spline_rim::off_plane(curve, *interval, plane) > aim {
                    return Err(sheet(SheetWhy::Wall { edge: r.edge }));
                }
            }
        }
        Ok(Layer {
            faces,
            edges,
            points,
            apart,
            rounding,
            bounds,
            given,
            records,
            deferred,
            collapse: Box::new(collapse),
            tips,
        })
    }

    /// Where the image of the one crease that ends at `v` meets the two walls there: the point the
    /// sheet reaches with both its faces, and the farther one with the rim edge it is on, where
    /// the two are apart. Between two plane faces only.
    ///
    /// Each face's part of the solid is the face slid along its normal, up to the plane both
    /// parts meet in, which holds the crease and its image. A rim edge's wall is square to its
    /// face, so where the rim edges are not both square to the crease their walls cut its image
    /// at two points: past the nearer one a part ends in the open, in a triangle on that plane.
    ///
    /// Two points less than the zone apart are one ([`thinner`]; exactly the zone stays, however
    /// slant the walls): the point between them as near to the one wall as to the other, and so
    /// within half the zone of both.
    #[allow(clippy::too_many_arguments)]
    fn parted_end(
        &self,
        body: &Brep,
        v: scx_brep::Vertex<'_>,
        rims: &[(Rim, Surface); 2],
        (edges, moved): (&BTreeMap<EdgeId, EdgeShape>, &BTreeSet<EdgeId>),
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Ended, OffsetError> {
        let fail = || sheet(SheetWhy::Corner { vertex: v.id() });
        let mut sharp = v.edges().filter_map(|e| match self.kinds.get(&e.id()) {
            Some(&Kind::Crease(two)) => Some((e, two)),
            _ => None,
        });
        let (Some((e, two)), None) = (sharp.next(), sharp.next()) else {
            return Err(fail());
        };
        let plane = |f: FaceId| match body.face(f)?.surface() {
            Surface::Plane(p) => Some(p.frame()),
            _ => None,
        };
        let round = self.ups.get(&v.id()).ok_or_else(defect)?;
        let Some(EdgeShape::Curve { curve, .. }) = edges.get(&e.id()) else {
            return Err(fail());
        };
        let (Curve::Line(line), 2, [Some(f), Some(g)]) = (curve, round.len(), two.map(plane))
        else {
            return Err(fail());
        };
        // How far from zero what the planes and the crease were made from lies: the planes' own
        // origins and the far ends of the edges here. A corner may stand at zero all the same, and
        // keeps their rounding, not the little of its own coordinates.
        let mut reach = v.point().to_vec().length();
        let mut stands = |p: Point3| reach = reach.max(p.to_vec().length());
        stands(f.origin());
        stands(g.origin());
        for end in v.edges().flat_map(scx_brep::Edge::ends) {
            stands(body.vertex(end).ok_or_else(defect)?.point());
        }
        let mut met = [v.point(); 2];
        let mut slant = [0.0; 2];
        let mut lean = [Vec3::ZERO; 2];
        for (((p, slant), lean), (_, wall)) in
            met.iter_mut().zip(&mut slant).zip(&mut lean).zip(rims)
        {
            let Surface::Plane(wall) = wall else {
                return Err(defect());
            };
            *p = on_plane(curve, wall, v.point(), body.resolution(), budget, stop)?
                .ok_or_else(fail)?;
            stands(wall.frame().origin());
            stands(*p);
            // the sine of the crease against the wall, above zero where it crosses it
            let (z, way) = (wall.frame().z().as_vec(), line.direction());
            *slant = way.dot(z).abs() / way.length();
            // how far the place runs along the crease for each unit the crease moves aside
            *lean = z * (way.length() / way.dot(z));
        }
        let ([p, q], [on_p, on_q]) = (met, slant);
        // of the way from `p` to `q`, the point as far from the one's wall as from the other's
        let between = on_q / (on_p + on_q);
        // the way the crease runs from `v`, on the edge and so on its image
        let [a, b] = e.ends();
        let ends = [a, b].map(|v| body.vertex(v).map(scx_brep::Vertex::point));
        let [Some(from), Some(to)] = ends else {
            return Err(defect());
        };
        let inward = if a == v.id() { to - from } else { from - to };
        let along = (q - p).dot(line.direction()) * line.direction().dot(inward);
        let [(first, _), (second, _)] = rims;
        // The crease is where two planes meet that turn by `sine`: a rounding of theirs moves it aside
        // by one over that, and `p` from `q` by as much more as the two walls lean apart. Where it is
        // the sheet's own crease moved ([`level_meet`]) nothing was divided.
        let sine = f.z().as_vec().cross(g.z().as_vec()).length();
        let aside = if moved.contains(&e.id()) {
            1.0
        } else {
            1.0 / sine
        };
        let [lean_p, lean_q] = lean;
        let times = 1.0 / on_p.min(on_q) + aside * (lean_p - lean_q).length();
        let rounding = 16.0 * f64::EPSILON * reach * times;
        // decided on the two places as they were met, before either moves
        if thinner((q - p).length(), rounding, zone) {
            return Ok(Ended {
                near: p + (q - p) * between,
                far: None,
                rounding,
            });
        }
        // they stay two: `q` moves by a rounding at most, so that the edge between can be written
        let q = held_apart(p, q, zone);
        let (near, far) = if along > 0.0 {
            (q, (first.edge, p))
        } else {
            (p, (second.edge, q))
        };
        Ok(Ended {
            near,
            far: Some(far),
            rounding,
        })
    }

    /// The offset of vertex `v` where sharp edges end: a sharp edge's image met with the
    /// wall plane there (on the rim) or with the offset plane of a third face round it; it
    /// must lie on every face's offset round it.
    #[allow(clippy::too_many_arguments)]
    fn corner(
        &self,
        body: &Brep,
        v: VertexId,
        faces: &BTreeMap<FaceId, Surface>,
        edges: &BTreeMap<EdgeId, EdgeShape>,
        zone: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Point3, OffsetError> {
        let fail = || sheet(SheetWhy::Corner { vertex: v });
        let vertex = body.vertex(v).ok_or_else(defect)?;
        let (e, [f, g]) = vertex
            .edges()
            .find_map(|e| match self.kinds.get(&e.id()) {
                Some(Kind::Crease(fg)) => Some((e.id(), *fg)),
                _ => None,
            })
            .ok_or_else(fail)?;
        let Some(EdgeShape::Curve { curve, .. }) = edges.get(&e) else {
            return Err(fail());
        };
        let round = self.ups.get(&v).ok_or_else(defect)?;
        let first = match self.walls_at.get(&v) {
            Some(w) => Some(w),
            None => round
                .iter()
                .find(|(k, _)| *k != f && *k != g)
                .and_then(|(k, _)| faces.get(k)),
        };
        // Where the crease's image crosses `target`, if that is on every face's offset round `v`.
        let mut on_target = |target: &Surface| -> Result<Option<Point3>, OffsetError> {
            let Surface::Plane(pl) = target else {
                return Ok(None);
            };
            let near = vertex.point();
            let Some(p) = on_plane(curve, pl, near, body.resolution(), budget, stop)? else {
                return Ok(None);
            };
            for (k, _) in round {
                let s = faces.get(k).ok_or_else(defect)?;
                if !on(s, p, zone, budget, stop)? {
                    return Ok(None);
                }
            }
            Ok(Some(p))
        };
        // A vertex on the way of one crease, two edges of it between the same two faces: it ends
        // nothing, and its offset is where the plane square to the crease there crosses the image
        // (row `PF10683`).
        if first.is_none()
            && let Some(square) = self.on_the_way(body, vertex, e, [f, g])
        {
            return on_target(&square)?.ok_or_else(fail);
        }
        if let Some(first) = first {
            if let Some(p) = on_target(first)? {
                return Ok(p);
            }
            // A plane that runs on from `f` or `g` holds a straight crease's image: it ends
            // nothing. Another face round the vertex may, or the joints there.
            if self.walls_at.contains_key(&v) || !matches!(curve, Curve::Line(_)) {
                return Err(fail());
            }
            let up_on = |k: FaceId| round.iter().find(|(o, _)| *o == k).map(|&(_, up)| up);
            let ups = [up_on(f), up_on(g)];
            let ends = |&&(k, up): &&(FaceId, Vec3)| {
                let holds = matches!(faces.get(&k), Some(Surface::Plane(_)))
                    && ups.iter().flatten().any(|&u| same_dir(u, up));
                k != f && k != g && !holds
            };
            if let Some(next) = round.iter().find(ends).and_then(|(k, _)| faces.get(k)) {
                return on_target(next)?.ok_or_else(fail);
            }
        }
        // A closed crease met only by smooth edges (a seam of each face beside it, as round
        // a hexagonal ring's crease circles, row `PF2720`), or a straight one that runs on through
        // the joint of two flat halves: no wall or third face ends it, so the vertex's offset is
        // where a smooth edge's image (a line on its face's offset) crosses the crease's image, in
        // closed form.
        let p = self
            .seam_on_crease(body, v, curve, edges)
            .or_else(|| self.joint_on_crease(body, v, curve, edges, zone))
            .ok_or_else(fail)?;
        for (k, _) in round {
            let s = faces.get(k).ok_or_else(defect)?;
            if !on(s, p, zone, budget, stop)? {
                return Err(fail());
            }
        }
        Ok(p)
    }

    /// The plane through `v` square to the crease `e` between the faces `of`, where `v` is met by that
    /// and one other edge alone, a crease between the same two that goes on from it the same way.
    fn on_the_way(
        &self,
        body: &Brep,
        v: scx_brep::Vertex<'_>,
        e: EdgeId,
        of: [FaceId; 2],
    ) -> Option<Surface> {
        let leaves = |e: scx_brep::Edge<'_>| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            match e.ends() {
                [a, b] if a == b => None,
                [a, _] if a == v.id() => curve.tangent_dir(interval.min(), Approach::Above),
                _ => (curve.tangent_dir(interval.max(), Approach::Below)).map(|t| -t),
            }
        };
        let mut others = v.edges().filter(|o| o.id() != e);
        let (Some(next), None) = (others.next(), others.next()) else {
            return None;
        };
        let Some(Kind::Crease([f, g])) = self.kinds.get(&next.id()) else {
            return None;
        };
        if ![[*f, *g], [*g, *f]].contains(&of) {
            return None;
        }
        let (a, b) = (leaves(body.edge(e)?)?, leaves(next)?);
        if a.as_vec().dot(b.as_vec()) > -scx_num::fmath::cos(scx_surface::sweep_along::SMOOTH_ANGLE)
        {
            return None;
        }
        let (_, up) = *self.ups.get(&v.id())?.first()?;
        let square = Frame::new(v.point(), a.as_vec(), up)?;
        Some(Surface::Plane(Plane::new(square)))
    }

    /// The faces `faces` whose offsets collapse whole, mated across (the pin's executive,
    /// p2.rs, `collapsed_faces` with `open_collapsed_faces`, row `PF5727`): each a strip of
    /// one loop of four edges, two to neighbours that stay (not on a spline: their loops take
    /// the mated edge) between two open edges, each open edge from an end of one to an end of
    /// the other, and each open edge's wall a surface known from the sheet between up edges
    /// or ruled (built to the apex, row `PF5880`). `None` for any other collapse, which stays
    /// the refusal (`cause`).
    fn mated(
        &self,
        body: &Brep,
        faces: BTreeSet<FaceId>,
        cause: (FaceId, OffsetSurfaceError),
    ) -> Option<Collapse> {
        let mut out = Collapse {
            cause: Some(cause),
            ..Collapse::default()
        };
        for &c in &faces {
            let face = body.face(c)?;
            if is_spline(face.surface()) {
                return None;
            }
            let mut loops = face.loops();
            let (Some(lp), None) = (loops.next(), loops.next()) else {
                return None;
            };
            let uses: Vec<scx_brep::Edge<'_>> = lp.uses().map(scx_brep::Use::edge).collect();
            let open: Vec<bool> = uses
                .iter()
                .map(|e| matches!(self.kinds.get(&e.id()), Some(Kind::Rim(_))))
                .collect();
            let [e1, r1, e2, r2] = match (open.as_slice(), uses.as_slice()) {
                ([false, true, false, true], &[a, b, c, d]) => [a, b, c, d],
                ([true, false, true, false], &[a, b, c, d]) => [b, c, d, a],
                _ => return None,
            };
            let across = |e: scx_brep::Edge<'_>| -> Option<FaceId> {
                let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
                let n = match fins.as_slice() {
                    [p, q] if *p == c => *q,
                    [p, q] if *q == c => *p,
                    _ => return None,
                };
                let stays = n != c && !faces.contains(&n);
                stays.then_some(n)
            };
            let (n1, n2) = (across(e1)?, across(e2)?);
            let ([a, b], [c0, c1]) = (e1.ends(), e2.ends());
            if n1 == n2 || a == b || c0 == c1 {
                return None;
            }
            // each open edge from an end of the mated edge to an end of its twin
            let mut partner = BTreeMap::new();
            for r in [r1, r2] {
                let [p, q] = r.ends();
                let (x, y) = if [a, b].contains(&p) && [c0, c1].contains(&q) {
                    (p, q)
                } else if [a, b].contains(&q) && [c0, c1].contains(&p) {
                    (q, p)
                } else {
                    return None;
                };
                if partner.insert(y, x).is_some() {
                    return None;
                }
                let chain = self
                    .chains
                    .iter()
                    .find(|ch| ch.uses.iter().any(|u| u.edge == r.id()))?;
                if !matches!(chain.wall, Wall::On(_) | Wall::Ruled) || chain.ends != Ends::Open {
                    return None;
                }
                out.closed.insert(r.id());
            }
            let against = match (partner.get(&c0), partner.get(&c1)) {
                (Some(&x), Some(&y)) if x == a && y == b => false,
                (Some(&x), Some(&y)) if x == b && y == a => true,
                _ => return None,
            };
            for (y, x) in [(a, a), (b, b)].into_iter().chain(partner) {
                if out.apex.insert(y, x).is_some() {
                    return None;
                }
            }
            out.mated.insert(e1.id(), [n1, n2]);
            out.same.insert(e2.id(), (e1.id(), against));
        }
        out.faces = faces;
        Some(out)
    }

    /// The apexes of the collapsed faces' open edges, written to `points` for both ends of
    /// each: the pin's `apex_of_open_collapsed_edge` (p2.rs). At each end of a mated edge, and
    /// at its partner across the open edge, the point where the mated crease's image meets
    /// the wall plane of the neighbour's open edge there; it must lie on both neighbours'
    /// offsets and the open edge's own wall (one known from the sheet; a ruled one is built
    /// through it) within the zone, every neighbour's open edge's
    /// image must pass within ten times the approximation tolerance (or the zone, the larger:
    /// the pin's `10 * max(approximation tol, body tol)`) of it, and the two points must agree
    /// as closely (the offsets of the open edges beside the collapsed edge end in one point).
    /// `false` where they do not: the collapse is then refused.
    fn apexes(
        &self,
        body: &Brep,
        collapse: &Collapse,
        (faces, edges): (&BTreeMap<FaceId, Surface>, &BTreeMap<EdgeId, EdgeShape>),
        points: &mut BTreeMap<VertexId, Point3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let zone = body.resolution().zone().mm();
        let tol = 10.0 * body.resolution().approx().mm().max(zone);
        // the wall of the rim edge of face `n` at `v`, and that edge
        let rim_at = |v: VertexId, n: FaceId| {
            self.chains.iter().find_map(|ch| {
                ch.uses
                    .iter()
                    .find(|u| {
                        (u.from == v || u.to == v)
                            && matches!(self.kinds.get(&u.edge), Some(Kind::Rim(k)) if *k == n)
                    })
                    .map(|u| (&ch.wall, u.edge))
            })
        };
        for (&m, &[f, g]) in &collapse.mated {
            let Some(EdgeShape::Curve { curve, .. }) = edges.get(&m) else {
                return Ok(false);
            };
            let (Some(sf), Some(sg)) = (faces.get(&f), faces.get(&g)) else {
                return Err(defect());
            };
            for a in body.edge(m).ok_or_else(defect)?.ends() {
                let w = collapse.partner(a).ok_or_else(defect)?;
                let mut corners = Vec::with_capacity(2);
                for (v, n) in [(a, f), (w, g)] {
                    let Some((Wall::On(Surface::Plane(pl)), rim)) = rim_at(v, n) else {
                        return Ok(false);
                    };
                    let near = body.vertex(v).ok_or_else(defect)?.point();
                    let Some(p) = on_plane(curve, pl, near, body.resolution(), budget, stop)?
                    else {
                        return Ok(false);
                    };
                    let Some(EdgeShape::Curve { curve: image, .. }) = edges.get(&rim) else {
                        return Ok(false);
                    };
                    let passes = curve_foot(image, p, budget, stop)?.is_some_and(|(_, d)| d <= tol);
                    if !passes {
                        return Ok(false);
                    }
                    corners.push(p);
                }
                let [p, q] = corners[..] else {
                    return Err(defect());
                };
                if (p - q).length() > tol {
                    return Ok(false);
                }
                // on both neighbours' offsets and on the open edge's own wall
                let open = collapse.closed.iter().find_map(|&r| {
                    let ends = body.edge(r)?.ends();
                    (ends == [a, w] || ends == [w, a]).then_some(r)
                });
                // a ruled wall is the cone over the open edge to the apex, through it by
                // construction (row `PF5880`)
                let wall = open.and_then(|r| {
                    self.chains
                        .iter()
                        .find(|ch| ch.uses.iter().any(|u| u.edge == r))
                        .and_then(|ch| match &ch.wall {
                            Wall::On(s) => Some(Some(s)),
                            Wall::Ruled => Some(None),
                            Wall::Extruded { .. } => None,
                        })
                });
                let Some(wall) = wall else {
                    return Err(defect());
                };
                for s in [sf, sg].into_iter().chain(wall) {
                    if !on(s, p, zone, budget, stop)? {
                        return Ok(false);
                    }
                }
                points.insert(a, p);
                points.insert(w, p);
            }
        }
        Ok(true)
    }

    /// Where a straight crease runs on through `v`, at the joint of two faces that are one plane
    /// (a floor in two halves with a wall along its end, row `PF7243`): where the images of the
    /// smooth edges at `v`, all lines, cross its image `crease` ([`crossing`]). `None` where one of
    /// them is no line.
    fn joint_on_crease(
        &self,
        body: &Brep,
        v: VertexId,
        crease: &Curve,
        edges: &BTreeMap<EdgeId, EdgeShape>,
        zone: f64,
    ) -> Option<Point3> {
        let Curve::Line(crease) = crease else {
            return None;
        };
        let joints = body
            .vertex(v)?
            .edges()
            .filter(|e| matches!(self.kinds.get(&e.id()), Some(Kind::Smooth(_))))
            .map(|e| match edges.get(&e.id()) {
                Some(EdgeShape::Curve {
                    curve: Curve::Line(joint),
                    ..
                }) => Some(*joint),
                _ => None,
            })
            .collect::<Option<Vec<_>>>()?;
        crossing(crease, &joints, zone)
    }

    /// Where the image of a smooth edge at `v` (a line on its face's offset) crosses the
    /// image `crease` of the closed crease there, a circle or an ellipse: the conic's point on
    /// the plane through the line and the conic's centre (a line meeting a conic lies in
    /// one such plane, which cuts the conic at two points opposite each other), the one on
    /// the line. `None` where the crease is not closed, no smooth edge's image at `v` is a
    /// line, or the line passes through the centre along the conic's plane.
    fn seam_on_crease(
        &self,
        body: &Brep,
        v: VertexId,
        crease: &Curve,
        edges: &BTreeMap<EdgeId, EdgeShape>,
    ) -> Option<Point3> {
        if !matches!(crease, Curve::Circle(_) | Curve::Ellipse(_)) {
            return None;
        }
        let vertex = body.vertex(v)?;
        let closed = vertex.edges().any(|e| {
            matches!(self.kinds.get(&e.id()), Some(Kind::Crease(_))) && e.ends() == [v, v]
        });
        if !closed {
            return None;
        }
        let half = core::f64::consts::FRAC_PI_2;
        let (p0, p1, p2) = (
            crease.point(0.0),
            crease.point(half),
            crease.point(core::f64::consts::PI),
        );
        let centre = p0 + (p2 - p0) * 0.5;
        let across = (p0 - centre).cross(p1 - centre);
        let line = vertex.edges().find_map(|e| match self.kinds.get(&e.id()) {
            Some(Kind::Smooth(_)) => match edges.get(&e.id()) {
                Some(EdgeShape::Curve {
                    curve: Curve::Line(l),
                    ..
                }) => Some(*l),
                _ => None,
            },
            _ => None,
        })?;
        let d = line.direction();
        let to_centre = centre - line.origin();
        // The plane through the line and the centre; through the line across the conic's
        // plane where the line passes through the centre.
        let mut n = d.cross(to_centre);
        if n.length() <= SAME * d.length() * to_centre.length().max(1.0) {
            n = d.cross(across);
        }
        let size = n.length();
        if size <= SAME * d.length() * across.length() {
            return None;
        }
        let n = n * (1.0 / size);
        let foot = |q: Point3| {
            let w = q - line.origin();
            (w - d * (w.dot(d) / d.dot(d))).length()
        };
        let near = line.origin();
        let p = conic_on_plane(crease, line.origin(), n, near)?;
        // The other crossing is the point opposite; take the one on the line.
        let q = centre + (centre - p);
        Some(if foot(q) < foot(p) { q } else { p })
    }
}

/// That the sheet's faces face one way, in one piece. Two faces that run along an edge they
/// share the same way face apart: refused, naming them ([`SheetWhy::FacingApart`]; the pin's
/// `thicken` through `record_check::faces_facing_apart`, row `PF3086`, which takes the first
/// such edge), not turned to agree: a stitched sheet already faces one way (the stitch turns
/// its faces, row `PF3566`), and a sheet given with a face turned on purpose keeps it. A seam
/// whose two fins on one face run one way is [`SheetWhy::NotOrientable`]; faces not joined
/// across their edges are [`SheetWhy::Pieces`]. An edge of three or more faces has no one way:
/// [`SheetWhy::Edge`], on which [`thicken`] takes the sheet part by part.
fn one_way(body: &Brep, faces: &[FaceId]) -> Result<(), OffsetError> {
    let twins = |e: &scx_brep::Edge<'_>| match e.fins().collect::<Vec<Fin>>().as_slice() {
        [a, b] => Some((*a, *b)),
        _ => None,
    };
    for e in body.edges() {
        if crate::shared_edge::shared(&e) {
            return Err(sheet(SheetWhy::Edge { edge: e.id() }));
        }
        if let Some((a, b)) = twins(&e)
            && a.face != b.face
            && a.sense == b.sense
        {
            return Err(sheet(SheetWhy::FacingApart {
                faces: [a.face.min(b.face), a.face.max(b.face)],
            }));
        }
    }
    for e in body.edges() {
        if let Some((a, b)) = twins(&e)
            && a.face == b.face
            && a.sense == b.sense
        {
            return Err(sheet(SheetWhy::NotOrientable { edge: e.id() }));
        }
    }
    let mut seen: BTreeSet<FaceId> = BTreeSet::new();
    let mut pieces = 0;
    for &first in faces {
        if !seen.insert(first) {
            continue;
        }
        pieces += 1;
        let mut stack = vec![first];
        while let Some(f) = stack.pop() {
            let face = body.face(f).ok_or_else(defect)?;
            for lp in face.loops() {
                for u in lp.uses() {
                    if let Some((a, b)) = twins(&u.edge()) {
                        for other in [a.face, b.face] {
                            if seen.insert(other) {
                                stack.push(other);
                            }
                        }
                    }
                }
            }
        }
    }
    if pieces != 1 {
        return Err(sheet(SheetWhy::Pieces { count: pieces }));
    }
    Ok(())
}

/// Whether `s` is a procedural surface of revolution, whose offset is a revolution again
/// (`Route::Revolved`): a circle about its axis moves to a circle about it.
fn is_revolution(s: &Surface) -> bool {
    matches!(s, Surface::Procedural(p) if matches!(p.definition(), scx_surface::Definition::Revolution(_)))
}

/// Whether the offset of `s` is an affine map of space on it (a plane's a translation, a
/// sphere's a scaling about its centre, a cylinder's a scaling square to its axis), so that
/// any rim curve on it has its image in closed form (`certified_image`).
fn moves_affine(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_)
    )
}

/// Whether two walls are one plane, facing one way.
fn same_plane(a: &Wall, b: &Wall) -> bool {
    let (Wall::On(Surface::Plane(p)), Wall::On(Surface::Plane(q))) = (a, b) else {
        return false;
    };
    let (n, m) = (p.frame().z().as_vec(), q.frame().z().as_vec());
    let size = 1.0_f64
        .max(p.frame().origin().max_dimension())
        .max(q.frame().origin().max_dimension());
    same_dir(n, m) && (q.frame().origin() - p.frame().origin()).dot(n).abs() <= SAME * size
}

/// The line where two offset planes meet, nearest `hint`, running along `along`.
fn plane_meet(a: &Surface, b: &Surface, hint: Point3, along: Vec3) -> Option<Line> {
    let (Surface::Plane(p), Surface::Plane(q)) = (a, b) else {
        return None;
    };
    let (n1, n2) = (p.frame().z().as_vec(), q.frame().z().as_vec());
    let c = n1.dot(n2);
    let det = 1.0 - c * c;
    if det <= SAME {
        return None;
    }
    let r1 = (p.frame().origin() - hint).dot(n1);
    let r2 = (q.frame().origin() - hint).dot(n2);
    let (s, t) = ((r1 - c * r2) / det, (r2 - c * r1) / det);
    let point = hint + n1 * s + n2 * t;
    let dir = n1.cross(n2).normalized()?.as_vec();
    let dir = if dir.dot(along) < 0.0 { -dir } else { dir };
    Line::new(point, dir).ok()
}

/// Whether `width`, the distance of two places, is less than the `zone` by more than their `rounding`
/// ([`Ended::rounding`]): exactly the zone stays (D190). No more than a thousandth of the zone is
/// taken for rounding, however far out or slant.
fn thinner(width: f64, rounding: f64, zone: f64) -> bool {
    width < zone - rounding.min(zone / 1024.0)
}

/// `q`, or where it is no farther than the `zone` from `p`, the place on the line of the two that is
/// the zone from `p`, their coordinates' last digits more: an edge no longer than the resolution to
/// the last digit is refused by the body's own reading. Only for two places that [`thinner`] has
/// already told apart, so that `q` moves by a rounding and nothing thin is made longer.
fn held_apart(p: Point3, q: Point3, zone: f64) -> Point3 {
    let way = q - p;
    let width = way.length();
    let digits = 16.0 * f64::EPSILON * p.to_vec().length().max(q.to_vec().length());
    let least = zone + digits.min(zone / 1024.0);
    if width >= least {
        return q;
    }
    p + way * (least / width)
}

/// How [`flat_meet`] found its line.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Flat {
    /// The sheet's own crease, moved ([`level_meet`]).
    Moved,
    /// Solved from the two planes ([`plane_meet`]).
    Solved,
}

/// The line where the offsets `surfaces` at height `h` of two plane faces meet at the crease `source`,
/// which runs between `ends`.
///
/// That is the crease moved ([`level_meet`]) wherever it lies on both offsets to the rounding of their
/// coordinates: solving two planes for their meet divides that rounding by the sine of their turn, and
/// moves the line aside by as much. A crease that is farther from its planes (walls sewn over a gap)
/// says less about the meet than the planes do, and they are solved, down to the turn of 1e-4 that
/// [`plane_meet`] goes to; under it the crease moved is all there is.
fn flat_meet(
    surfaces: [&Surface; 2],
    source: &Curve,
    ends: [Point3; 2],
    ups: [Result<Vec3, OffsetError>; 2],
    h: f64,
    hint: Point3,
) -> Option<(Line, Flat)> {
    let [a, b] = surfaces;
    let moved = level_meet(surfaces, source, ups, h);
    if let Some(line) = moved.filter(|l| on_both(surfaces, l, ends)) {
        return Some((line, Flat::Moved));
    }
    let [start, end] = ends;
    let solved = plane_meet(a, b, hint, end - start).map(|l| (l, Flat::Solved));
    solved.or_else(|| moved.map(|l| (l, Flat::Moved)))
}

/// Whether `line`, along the stretch beside `ends`, lies on both planes to the rounding of the
/// coordinates ([`scx_num::tol::rounding_of_copies`]).
fn on_both(surfaces: [&Surface; 2], line: &Line, ends: [Point3; 2]) -> bool {
    let way = line.direction();
    let along = |p: Point3| (p - line.origin()).dot(way) / way.dot(way);
    let feet = ends.map(|p| line.origin() + way * along(p));
    surfaces.iter().all(|s| {
        let Surface::Plane(plane) = s else {
            return false;
        };
        let (origin, normal) = (plane.frame().origin(), plane.frame().z().as_vec());
        let reach = |far: f64, p: &Point3| far.max(p.to_vec().length());
        let far = feet.iter().fold(origin.to_vec().length(), reach);
        let rounding = scx_num::tol::rounding_of_copies(far).mm();
        feet.iter()
            .all(|&p| (p - origin).dot(normal).abs() <= rounding)
    })
}

/// The crease `source` of two plane faces moved by the one vector that is `h` along both up
/// directions `ups`: the line where the offsets at height `h` meet, with no angle divided by. It lies
/// as near both offsets as the crease lies to both faces.
///
/// `None` unless both are planes, the crease a line and the ups less than a right angle apart.
fn level_meet(
    surfaces: [&Surface; 2],
    source: &Curve,
    ups: [Result<Vec3, OffsetError>; 2],
    h: f64,
) -> Option<Line> {
    let ([Surface::Plane(_), Surface::Plane(_)], Curve::Line(line), [Ok(a), Ok(b)]) =
        (surfaces, source, ups)
    else {
        return None;
    };
    let c = a.dot(b);
    if c <= 0.0 {
        return None;
    }
    Line::new(line.origin() + (a + b) * (h / (1.0 + c)), line.direction()).ok()
}

/// Where the offsets `surfaces` of two faces meeting at a crease meet, not both planes (row
/// `PF1049`; the pin's shell executive meets every pair of moved neighbours by its surface
/// intersector): the closed-form intersection curve nearest the crease's ends moved up
/// (`hints`), turned to run as the source edge `source` does, with its span between the hints. Each offset is read over its
/// face's uv box (a closed-form offset keeps its source's uv) and the hints' feet, half as
/// large again on each side; the meet is looked for there only.
///
/// Where the pair has no closed form, the general intersector's branch ([`traced_meet`]).
///
/// `None` where the offsets do not cross there, the nearest closed-form piece is not a line,
/// circle or ellipse, or no branch is taken: the crease is then refused.
///
/// # Errors
///
/// The stop and the budget, in the feet of the hints and [`traced_meet`]'s.
fn crease_meet(
    surfaces: [&Surface; 2],
    boxes: [Option<scx_num::extent2d::Extent2d>; 2],
    source: (&Curve, Extent1d),
    hints: [Point3; 2],
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Met>, OffsetError> {
    use scx_ssi::analytic::{Contact, Intersection, intersect};
    // Each hint's foot, turned by whole periods to lie nearest the face's box (a face turned
    // over has its box in another period than the foot the inversion gives: a torus run the
    // other way along v, row `PF3566`).
    let extent = |s: &Surface, uv_box: Option<scx_num::extent2d::Extent2d>, budget: &mut Budget| {
        let near = uv_box.map(|b| b.mid());
        let mut feet = Vec::with_capacity(hints.len());
        for p in hints {
            match s.chart_parameters(p, near, f64::INFINITY, budget, stop) {
                Ok(Some(foot)) => feet.push(foot),
                Err(SurfaceError::Stopped) => return Err(OffsetError::Stopped),
                Err(SurfaceError::Exhausted(_)) => return Err(OffsetError::Exhausted),
                Ok(None) | Err(_) => return Ok(None),
            }
        }
        Ok(scx_num::extent2d::Extent2d::hull(feet).and_then(|hull| {
            let over = uv_box.map_or(hull, |b| b.union(hull));
            clamped(over.expanded_relative(0.5)?, s)
        }))
    };
    let ([sa, sb], [ba, bb]) = (surfaces, boxes);
    let (Some(ea), Some(eb)) = (extent(sa, ba, budget)?, extent(sb, bb, budget)?) else {
        return Ok(None);
    };
    let far = |c: &Curve, budget: &mut Budget| -> Result<Option<f64>, OffsetError> {
        let mut sum = 0.0;
        for &p in &hints {
            let Some((_, d)) = curve_foot(c, p, budget, stop)? else {
                return Ok(None);
            };
            sum += d;
        }
        Ok(Some(sum))
    };
    let (met, record) = match intersect(sa, &ea, sb, &eb, [Accuracy::ZERO; 2], res) {
        scx_surface::Closed::Solved(Intersection::Pieces { curves, .. }) => {
            let mut nearest: Option<(f64, Curve)> = None;
            for c in curves.into_iter().filter(|c| {
                c.contact == Contact::Transversal
                    && matches!(
                        c.curve,
                        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)
                    )
            }) {
                if let Some(d) = far(&c.curve, budget)?
                    && nearest.as_ref().is_none_or(|(n, _)| d < *n)
                {
                    nearest = Some((d, c.curve));
                }
            }
            let Some((_, met)) = nearest else {
                return Ok(None);
            };
            (met, None)
        }
        scx_surface::Closed::General => {
            match traced_meet([sa, sb], [&ea, &eb], far, res, budget, stop)? {
                Some(m) => m,
                None => return Ok(None),
            }
        }
        _ => return Ok(None),
    };
    turned(met, record, source, hints, budget, stop)
}

/// The offset by `along` of the spline `surface` extended on every side, ruled, keeping its
/// parameters (the pin's `get_create_extended_surface` of an offset face: the offset of its
/// base extended, `reach::extended_by_margin`), as its certified net. Each side goes on by
/// `grown` in length ([`extended_base`], [`Read::extension`]): `|along|` at least as far as two offsets meet past a crease between
/// tangent ends (by `|along| tan(theta / 2)` for a bend `theta` under a right angle), or a
/// near-G1 join's parting (row `PF4144`).
///
/// With it, the exact offset it stands in for, on which the crease's stations are solved
/// ([`station_meet`]).
///
/// `None` where the surface is not a NURBS surface, the extension or the offset is refused,
/// or the net cannot be certified within `aim`.
///
/// # Errors
///
/// The offset's stop and budget, and the net's.
fn extended_offset(
    surface: &Surface,
    (along, grown): (f64, f64),
    (aim, zone, proofs): (f64, f64, Proofs),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, Surface, Option<LayerFit>)>, OffsetError> {
    let Some((wide, _)) = extended_base(surface, grown) else {
        return Ok(None);
    };
    let Surface::Nurbs(n) = &wide else {
        return Ok(None);
    };
    let ext = n.domain();
    let made = match offset_with(
        &wide,
        Length::from_mm(along),
        (|| Some(ext), None),
        Apex::Carried,
        (aim, Some(zone), proofs),
        budget,
        stop,
    ) {
        Ok(made) => made,
        Err(e) => return e.halt().map_or(Ok(None), Err),
    };
    Ok(layer_net(&made, aim, budget, stop)?.map(|(net, fit)| (net, made.surface, fit)))
}

/// The surface [`Read::sweep`] proves the swept sheet one to one on, the box it is read over,
/// and the height the surface stands at on it (row `PF716`).
struct Swept {
    surface: Surface,
    over: scx_num::extent2d::Extent2d,
    at: f64,
}

/// The surface whose sweep along its normal is `surface`'s over `over` (row `PF716`):
///
/// - exact ([`exact_swept`]): the surface's own exact net, or an unplaced offset's base;
/// - else, for a procedural surface with no exact net (a sweep, an in-volume surface, a
///   drafted wall, a placed or flipped offset), the surface itself at height 0, read from its
///   definition ([`scx_surface::Procedural::defining_jet_over`]): the proof is the
///   definition's own, not its fitted net's, whose normals are not bounded against it. The
///   pin reads the net (`OffsetExecutive::shell_brep`) and checks the built faces in pairs.
///
/// `None` where neither holds (`SheetWhy::Net`).
fn swept_net(surface: &Surface, over: &scx_num::extent2d::Extent2d) -> Option<Swept> {
    if let Some((net, at)) = exact_swept(surface, over) {
        return Some(Swept {
            over: net.domain(),
            surface: Surface::Nurbs(Arc::new(net)),
            at,
        });
    }
    matches!(surface, Surface::Procedural(_)).then(|| Swept {
        surface: surface.clone(),
        over: *over,
        at: 0.0,
    })
}

/// The exact net whose sweep along its normal is `surface`'s, over `over`, and the height
/// `surface` stands at on it (row `PF716`): the surface's own exact net at height 0, or, for
/// a procedural offset `B + d N_B` (no exact net of its own: its net is a fit), its base's
/// net at height `d`, the base read so again where it is an offset too. Then
/// `S + s N_S = B + (d + s) N_B` exactly, so the sweep of `S` over heights `[lo, hi]` is the
/// base's over `[d + lo, d + hi]`: `N_S` is `N_B` where both factors `1 - k d` are positive,
/// which the offset's fold check proved over its box, `over` inside it
/// ([`Surface::unmoved_offset`], `Surface::offset`'s own fold). An offset placed or flipped, or unproved free of folds over `over`, and every
/// other procedural with no exact net, have none here ([`swept_net`] reads their fitted net).
fn exact_swept(
    surface: &Surface,
    over: &scx_num::extent2d::Extent2d,
) -> Option<(scx_nurbs_surface::NurbsSurface<3>, f64)> {
    let Some(o) = surface.unmoved_offset(*over) else {
        return surface.to_nurbs(over).ok().map(|n| (n, 0.0));
    };
    let (net, at) = exact_swept(o.base(), over)?;
    Some((net, at + o.distance().mm()))
}

/// The uv extent of the tangent-ended crease `edge` on the faces of `group` that use it, its
/// pcurves' boxes joined (closed form for lines, conics, a certified search otherwise:
/// [`scx_curve::Curve2::extent_over`]). `None` where a use has no pcurve or its extent is
/// not found, which refuses the sweep.
fn crease_extent(
    body: &Brep,
    edge: EdgeId,
    group: &[FaceId],
) -> Option<scx_num::extent2d::Extent2d> {
    let mut out: Option<scx_num::extent2d::Extent2d> = None;
    for &f in group {
        for u in body.face(f)?.uses() {
            if u.edge().id() != edge {
                continue;
            }
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return None;
            };
            let scale = [interval.min(), interval.max()]
                .map(|t| curve.point(t))
                .iter()
                .fold(1.0_f64, |m, p| m.max(p.x.abs()).max(p.y.abs()));
            let e = curve.extent_over(interval.min(), interval.max(), 1e-12 * scale)?;
            out = Some(out.map_or(e, |o| o.union(e)));
        }
    }
    out
}

/// A NURBS `surface` extended ruled past each side by `reach` in length, keeping its
/// parameters, with its parameter step each way: the base [`extended_offset`] offsets and
/// [`Read::sweep`] sweeps. The step across a side is `reach` over the least speed across it
/// along the side ([`least_speeds`], a Taylor-form enclosure on its one-point-wide boxes), so the
/// ruled run on is at least `reach` long all along;
/// where that speed is not proved above zero, `reach` over the side's chord across.
///
/// Row `PF4144`: the chord alone made the run on short where the surface is slower at a side
/// than on average (the Forms box's corners, knots bunched): a near-G1 meet past the side by
/// half its parting then lay up to 1.9e-4 mm past the net's end, off its face.
fn extended_base(surface: &Surface, reach: f64) -> Option<(Surface, Vec2)> {
    let Surface::Nurbs(n) = surface else {
        return None;
    };
    let d = n.domain();
    let (u, v) = (d.x_interval(), d.y_interval());
    let p = |a: f64, b: f64| surface.point(Point2::new(a, b));
    let across_u = (p(u.max(), v.min()) - p(u.min(), v.min()))
        .length()
        .min((p(u.max(), v.max()) - p(u.min(), v.max())).length());
    let across_v = (p(u.min(), v.max()) - p(u.min(), v.min()))
        .length()
        .min((p(u.max(), v.max()) - p(u.max(), v.min())).length());
    if across_u <= 0.0 || across_v <= 0.0 {
        return None;
    }
    let [least_u, least_v] = least_speeds(n);
    let step = |least: Option<f64>, chord: f64| {
        reach / least.filter(|&s| s > 0.0).map_or(chord, |s| s.min(chord))
    };
    let step = Vec2::new(
        step(least_u, across_u / u.length()),
        step(least_v, across_v / v.length()),
    );
    let ext = d.expanded_vec(step)?;
    let wide = n
        .extended_over(ext, scx_nurbs_surface::SideContinuity::Ruled)
        .ok()?;
    Some((Surface::Nurbs(Arc::new(wide)), step))
}

/// The least speed of `n` across each pair of its sides, along them (`[u, v]`: `|S_u|` along
/// the two sides `u` constant, `|S_v|` along the two `v` constant), each a proved lower bound:
/// the smallest, over the side's knot spans, of the length's lower end of the enclosure of the
/// partial over the span ([`scx_nurbs_surface::NurbsSurface::partials_over_piece_tight`]), to
/// the rounding of the length's sum. Each box is one point wide across its side, where the
/// Bernstein form is not available, so the enclosure is the Taylor form's
/// (`partials_over_piece_tight`'s fallback), not the Bernstein form's. `None` for an axis whose
/// enclosure is not available.
// perf: one first-order Bernstein enclosure per knot span of each of the four sides
fn least_speeds(n: &scx_nurbs_surface::NurbsSurface<3>) -> [Option<f64>; 2] {
    use scx_num::interval::Ivl;
    let spans = |axis: ParamAxis| -> Vec<(usize, f64, f64)> {
        let k = n.knots(axis);
        k.windows(2)
            .enumerate()
            .filter_map(|(i, w)| match *w {
                [a, b] if a < b => Some((i, a, b)),
                _ => None,
            })
            .collect()
    };
    let (su, sv) = (spans(ParamAxis::U), spans(ParamAxis::V));
    let length = |c: [Ivl; 3]| c.iter().map(|x| x.mig() * x.mig()).sum::<f64>().sqrt();
    // across u: the sides u = first and last, read along each v span
    let across = |axis: ParamAxis| -> Option<f64> {
        let (ends, along) = match axis {
            ParamAxis::U => (&su, &sv),
            ParamAxis::V => (&sv, &su),
        };
        let (first, last) = (ends.first()?, ends.last()?);
        let mut least = f64::INFINITY;
        for (end, at) in [(first.0, first.1), (last.0, last.2)] {
            for &(j, a, b) in along {
                let (span, uv, (i, jj)) = match axis {
                    ParamAxis::U => ([end, j], [Ivl::new(at, at), Ivl::new(a, b)], (1, 0)),
                    ParamAxis::V => ([j, end], [Ivl::new(a, b), Ivl::new(at, at)], (0, 1)),
                };
                let jet = n.partials_over_piece_tight::<1>(span, uv).ok()?;
                least = least.min(length(jet.get(i, jj)?));
            }
        }
        least.is_finite().then_some(least)
    };
    [across(ParamAxis::U), across(ParamAxis::V)]
}

/// The meet `met` turned to run as the source edge does at its start, with its span between
/// the hints (the second on past the first round a conic).
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] for a NURBS meet's inversion.
fn turned(
    met: Curve,
    record: Option<Arc<Recorded>>,
    (curve, interval): (&Curve, Extent1d),
    hints: [Point3; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Met>, OffsetError> {
    let Some(&along) = curve.jet::<1>(interval.min(), Approach::Above).d.first() else {
        return Ok(None);
    };
    let Some((at, _)) = curve_foot(&met, hints[0], budget, stop)? else {
        return Ok(None);
    };
    let Some(&ahead) = met.jet::<1>(at, Approach::Above).d.first() else {
        return Ok(None);
    };
    let met = if ahead.dot(along) < 0.0 {
        met.reversed()
    } else {
        met
    };
    let (Some((ta, _)), Some((tb, _))) = (
        curve_foot(&met, hints[0], budget, stop)?,
        curve_foot(&met, hints[1], budget, stop)?,
    ) else {
        return Ok(None);
    };
    let tb = match met {
        Curve::Circle(_) | Curve::Ellipse(_) if tb <= ta => tb + core::f64::consts::TAU,
        _ => tb,
    };
    Ok(Extent1d::new(ta, tb).map(|interval| Met {
        interval,
        curve: met,
        record,
    }))
}

/// The foot of `p` on `c`, a NURBS curve's by the certified search charged to `budget`
/// ([`Curve::invert_within`]): its parameter and distance. `None` where the curve has no
/// foot (a NURBS curve with a weight that is not positive), which refuses the crease.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] for the search's stop and budget.
fn curve_foot(
    c: &Curve,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, f64)>, OffsetError> {
    match c.invert_within(p, None, budget, stop) {
        Ok(i) => {
            let f = i.foot();
            Ok(Some((f.at, f.distance)))
        }
        Err(scx_curve::CurveError::Stopped) => Err(OffsetError::Stopped),
        Err(scx_curve::CurveError::Exhausted(_)) => Err(OffsetError::Exhausted),
        Err(_) => Ok(None),
    }
}

/// A crease's image on the new layer: its curve, its span, and the record of a traced one
/// taken by the pin's sampled span test (`None`: exact, or within the resolution).
struct Met {
    curve: Curve,
    interval: Extent1d,
    record: Option<Arc<Recorded>>,
}

/// The share of the approximation tolerance the general intersector is asked to trace a
/// crease's meet within (scx-local replace's `TRACE_ASK`: its chords' sag is held within half
/// of what it is asked, and its bound a few times that sag).
const TRACE_ASK: f64 = 0.25;

/// A traced crease meet: its curve and the record of one taken by the sampled span test.
type Traced = (Curve, Option<Arc<Recorded>>);

/// Where two offsets with no closed-form meet cross (row `PF1049`; the pin's shell executive
/// meets them by its surface intersector, `SurfaceIntersector`, which marches the curve and
/// takes each span by its sampled test `test_span_accuracy`): the general intersector's
/// branch nearest the crease's ends moved up (`far`, the sum of their distances).
///
/// The pin makes no certified attempt: it takes every span by its sampled test. scx traces
/// the branch certified first (an scx improvement over the pin, not a retry: the branch is
/// one trace, read once). A branch within [`TRACE_ASK`] of the approximation tolerance is
/// taken as certified, with no record. A looser one is taken only where the pin's sampled
/// span test passes on its Hermite refit ([`general::refit`]), recorded Sampled owing
/// `Owed::TracedSpan` with its sampled deviation, as scx-local replace and the Boolean take
/// one (rows `BO40`, `PT16b`); a branch where the surfaces touch is not taken.
///
/// `None` (the crease refused) where the intersector refuses the pair, no branch is near,
/// or the refit's test fails.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`] for the intersector's or the
/// refit's stop and budget; [`crate::OffsetDefect::NotFinite`] where the refit deviates by
/// no finite distance (PF1549).
fn traced_meet(
    [sa, sb]: [&Surface; 2],
    [ea, eb]: [&scx_num::extent2d::Extent2d; 2],
    far: impl Fn(&Curve, &mut Budget) -> Result<Option<f64>, OffsetError>,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, OffsetError> {
    use scx_ssi::SsiError;
    use scx_ssi::analytic::Contact;
    use scx_ssi::general::{self, OnSurface};
    // The intersector's refusal of the pair refuses the crease; a stop or a spent budget is
    // the call's.
    let ended = |e: SsiError| match e {
        SsiError::Stopped => Err(OffsetError::Stopped),
        SsiError::Budget(_) => Err(OffsetError::Exhausted),
        _ => Ok(None),
    };
    let within = res.approx();
    let traced = match general::intersect(
        sa,
        ea,
        sb,
        eb,
        [Accuracy::ZERO; 2],
        res,
        within * TRACE_ASK,
        budget,
        stop,
    ) {
        Ok(t) => t,
        Err(e) => return ended(e),
    };
    let mut nearest = None;
    for b in traced
        .branches
        .iter()
        .filter(|b| b.contact() == Contact::Transversal)
    {
        if let Some(d) = far(&Curve::Nurbs(Arc::clone(&b.curve)), budget)?
            && nearest.is_none_or(|(n, _)| d < n)
        {
            nearest = Some((d, b));
        }
    }
    let Some((_, branch)) = nearest else {
        return Ok(None);
    };
    let c = &branch.certificate;
    let loose = c.curve.to_surfaces() > within
        || c.on_surface
            .iter()
            .any(|o| matches!(o, OnSurface::Within(w) if *w > within));
    // What the tracing owes, a node's arm that was read among it, the crease owes: which branch it
    // is, whatever its own certificate or refit says (row PF8202).
    let owes = traced.debts().fold(Debts::default(), |all, owed| {
        all.with(Debts::of(Basis::Sampled { owed }))
    });
    if !loose {
        let record = match (owes.basis(), Accuracy::new(c.curve.to_surfaces())) {
            (None, _) => None,
            (Some(basis), Some(acc)) => Some(Arc::new(Recorded { acc, basis })),
            (Some(_), None) => return Ok(None),
        };
        return Ok(Some((Curve::Nurbs(Arc::clone(&branch.curve)), record)));
    }
    // Owed::TracedSpan: the pin's sampled span test, not a bound (module `sampled` of
    // scx-ssi's general intersector).
    let refit = match general::refit(
        &branch.curve,
        &branch.pcurves,
        branch.contact(),
        [sa, sb],
        within.mm(),
        budget,
        stop,
    ) {
        Ok(r) => r,
        Err(e) => return ended(e),
    };
    let Some((fit, _, taken)) = refit.filter(|(_, _, t)| t.owed == Owed::TracedSpan) else {
        return Ok(None);
    };
    // a non-finite deviation is a failed trace, refused as a defect: never a missing meet,
    // never a zero (exact) claim (PF1549)
    let record = sampled_record(taken.dev, Owed::TracedSpan)?;
    let record = Arc::new(Recorded {
        acc: record.acc,
        basis: (owes.with(record.basis.debts()).basis()).unwrap_or(record.basis),
    });
    Ok(Some((Curve::Nurbs(Arc::new(fit)), Some(record))))
}

/// Where a traced crease image `curve` (a NURBS curve over its whole domain) crosses the plane
/// `pl`: the crossing nearest `near` (the source vertex), by the certified curve-surface
/// intersector. The plane is searched over a square about `near`'s foot as wide as the
/// curve's ends are from `near`. `None` where it does not cross.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`]; the intersector's other
/// refusals refuse the corner (`None`).
fn nurbs_on_plane(
    curve: &Curve,
    pl: &Plane,
    near: Point3,
    res: scx_num::units::Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, OffsetError> {
    use scx_surface::CurveSurfaceHit;
    let Curve::Nurbs(n) = curve else {
        return Ok(None);
    };
    let span = n.domain();
    let reach = [span.min(), span.max()]
        .map(|t| (curve.point(t) - near).length())
        .into_iter()
        .fold(0.0, f64::max);
    let foot = pl.invert(near, None).foot().at;
    let Some(on) = scx_num::extent2d::Extent2d::from_bounds(
        foot.x - reach,
        foot.y - reach,
        foot.x + reach,
        foot.y + reach,
    ) else {
        return Ok(None);
    };
    let hits = match scx_surface::intersect_curve(
        curve,
        &span,
        &Surface::Plane(*pl),
        &on,
        res,
        budget,
        stop,
    ) {
        Ok(h) => h,
        Err(SurfaceError::Stopped) => return Err(OffsetError::Stopped),
        Err(SurfaceError::Exhausted(_)) => return Err(OffsetError::Exhausted),
        Err(_) => return Ok(None),
    };
    Ok(hits
        .into_iter()
        .filter_map(|h| match h {
            CurveSurfaceHit::Point { point, .. } => Some(point),
            CurveSurfaceHit::Overlap { .. } => None,
        })
        .min_by(|a, b| (*a - near).length().total_cmp(&(*b - near).length())))
}

/// The fitted pcurves of a layer's face, each accepted only where its certified gap is within
/// D10's sum, so no edge's accuracy is raised (as the Boolean's `imprint::certified` takes
/// them): an unproven fit, or one past the edge's reach plus the zone, refuses the crease,
/// named by its sheet edge (`back` of the fitted edge).
fn held_fits(
    fitted: &[scx_brep::FittedUse],
    back: impl Fn(EdgeId) -> EdgeId,
) -> Result<(), OffsetError> {
    match fitted.iter().find(|u| !u.proved || u.raise.is_some()) {
        Some(u) => Err(sheet(SheetWhy::Crease { edge: back(u.edge) })),
        None => Ok(()),
    }
}

/// Whether the face has a crease's use.
fn creased(face: scx_brep::Face<'_>, kinds: &BTreeMap<EdgeId, Kind>) -> bool {
    face.loops()
        .flat_map(scx_brep::Loop::uses)
        .any(|u| matches!(kinds.get(&u.edge().id()), Some(Kind::Crease(_))))
}

/// `t` moved by whole turns to lie nearest `to`.
fn nearest_turn(t: f64, to: f64) -> f64 {
    let turn = core::f64::consts::TAU;
    t + ((to - t) / turn).round() * turn
}

/// The point where the circle or ellipse `conic` crosses the plane through `origin` across
/// `n`, nearest `near`; `None` where it does not cross it (it misses it, or lies in a plane
/// parallel to it). The conic is read as `c + X cos t + Y sin t`, the frame its own points at
/// `0`, `pi / 2` and `pi` give, so the crossing is the closed form of
/// `n . (c - origin) + (n . X) cos t + (n . Y) sin t = 0`.
fn conic_on_plane(conic: &Curve, origin: Point3, n: Vec3, near: Point3) -> Option<Point3> {
    use scx_num::fmath::{acos, atan2, cos, hypot, sin};
    let half = core::f64::consts::FRAC_PI_2;
    let (p0, p1, p2) = (
        conic.point(0.0),
        conic.point(half),
        conic.point(core::f64::consts::PI),
    );
    let c = p0 + (p2 - p0) * 0.5;
    let (x, y) = (p0 - c, p1 - c);
    let (a, b) = (n.dot(x), n.dot(y));
    let r = hypot(a, b);
    if r <= SAME * x.length().max(y.length()) {
        return None;
    }
    let k = -n.dot(c - origin) / r;
    if k.abs() > 1.0 {
        return None;
    }
    let (phi, w) = (atan2(b, a), acos(k));
    [phi + w, phi - w]
        .into_iter()
        .map(|t| c + x * cos(t) + y * sin(t))
        .min_by(|p, q| (*p - near).length().total_cmp(&(*q - near).length()))
}

impl Layer {
    /// The sheet's own geometry.
    fn own(body: &Brep) -> Self {
        let faces = body
            .faces()
            .map(|f| (f.id(), f.surface().clone()))
            .collect();
        let edges = body.edges().map(|e| (e.id(), e.shape().clone())).collect();
        let points = body.vertices().map(|v| (v.id(), v.point())).collect();
        Self {
            faces,
            edges,
            points,
            apart: BTreeMap::new(),
            rounding: BTreeMap::new(),
            bounds: BTreeMap::new(),
            given: BTreeMap::new(),
            records: BTreeMap::new(),
            deferred: Vec::new(),
            collapse: Box::default(),
            tips: BTreeMap::new(),
        }
    }

    /// Writes this layer over the sheet's own records in `draft` (ids kept), and the faces'
    /// pcurves on it.
    fn write_over(
        &self,
        draft: &mut Draft,
        body: &Brep,
        faces: &[FaceId],
        kinds: &BTreeMap<EdgeId, Kind>,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<BTreeMap<VertexId, Parted>, OffsetError> {
        for (&v, &p) in &self.points {
            let rec = draft.vertex_mut(v).ok_or_else(defect)?;
            rec.point = p;
            scx_brep::op::rewrite(&mut rec.accuracy, None);
        }
        for (&e, shape) in &self.edges {
            let rec = draft.edge_mut(e).ok_or_else(defect)?;
            rec.shape = shape.clone();
            scx_brep::op::rewrite(&mut rec.accuracy, self.records.get(&e).cloned());
        }
        for (&f, s) in &self.faces {
            draft.face_mut(f).ok_or_else(defect)?.surface = s.clone();
        }
        let mut parted = BTreeMap::new();
        for &v in self.apart.keys() {
            let end = self.parted(draft, v, v)?;
            let ends = &mut draft.edge_mut(end.rim).ok_or_else(defect)?.ends;
            for at in ends.iter_mut().filter(|at| **at == v) {
                *at = end.vertex;
            }
            parted.insert(v, end);
        }
        for &f in faces {
            // A spline face's net is on the source's uv: its pcurves are the source's, each
            // use of a fitted image recording the fit's gap.
            if let Some(surface) = self.faces.get(&f).filter(|s| is_spline(s)) {
                let face = body.face(f).ok_or_else(defect)?;
                if creased(face, kinds) {
                    let loops = self.spline_loops(draft, face, surface, kinds, Some, cx, budget)?;
                    draft.face_mut(f).ok_or_else(defect)?.loops = loops;
                    continue;
                }
                let rec = draft.face_mut(f).ok_or_else(defect)?;
                for u in rec.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
                    if let Some(b) = self.bounds.get(&u.edge) {
                        u.bound = Some(Arc::clone(b));
                    }
                    // A rim cut short where a crease meets its wall runs over part of it.
                    if let (
                        UseGeom::Pcurve { interval, .. },
                        Some(EdgeShape::Curve { interval: here, .. }),
                    ) = (&mut u.geom, self.edges.get(&u.edge))
                    {
                        *interval = *here;
                    }
                }
                continue;
            }
            // The face of a rim edge that ends apart from its neighbour's takes the short edge
            // between the two in its loop.
            let face = body.face(f).ok_or_else(defect)?;
            let given = self.given_on(f, |e, sense| Some((e, sense)));
            if face
                .loops()
                .flat_map(scx_brep::Loop::uses)
                .any(|u| parted.values().any(|p| p.rim == u.edge().id()))
            {
                let surface = self.faces.get(&f).ok_or_else(defect)?;
                let loops = parted_loops(face, &parted, |e, sense| Some((e, sense)))?;
                let records = draft
                    .fitted_loops(
                        surface,
                        &loops,
                        &given,
                        cx.doc,
                        cx.settings.proofs,
                        budget,
                        cx.stop,
                    )
                    .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))
                    .and_then(|(records, fitted)| held_fits(&fitted, |e| e).map(|()| records))?;
                // the short edge's use there is a new one
                draft
                    .edit_face(f, |face| face.loops = records)
                    .ok_or_else(defect)?;
                continue;
            }
            // A traced crease image has no exact pcurve: it is fitted (a use with an exact
            // one does no fitting work).
            let fitted = draft
                .write_pcurves_fitting_given(f, &given, cx.doc, cx.settings.proofs, budget, cx.stop)
                .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
            held_fits(&fitted, |e| e)?;
        }
        Ok(parted)
    }

    /// The pcurves the face `f` of the sheet has on this layer already ([`Layer::given`]), its edges
    /// and senses named by `id`.
    fn given_on(
        &self,
        f: FaceId,
        id: impl Fn(EdgeId, Sense) -> Option<(EdgeId, Sense)>,
    ) -> Vec<Given> {
        let uses = self.given.get(&f).into_iter().flatten();
        uses.filter_map(|(e, sense, pcurve)| {
            let Some(EdgeShape::Curve { interval, .. }) = self.edges.get(e) else {
                return None;
            };
            let (edge, sense) = id(*e, *sense)?;
            Some(Given {
                edge,
                sense,
                pcurve: pcurve.clone(),
                interval: *interval,
                bound: self.bounds.get(e).cloned(),
            })
        })
        .collect()
    }

    /// Writes the farther point of the parted end at `v` ([`Layer::apart`]) and the short edge from
    /// it to the nearer one, which `draft` holds as `near`.
    fn parted(
        &self,
        draft: &mut Draft,
        v: VertexId,
        near: VertexId,
    ) -> Result<Parted, OffsetError> {
        let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
        let lineage = |e| OffsetError::Defect(OffsetDefect::Lineage(e));
        let &(rim, far) = self.apart.get(&v).ok_or_else(defect)?;
        let vertex = draft.add_vertex(VertexRecord::new(far)).map_err(table)?;
        let from = Origin::Offset(Entity::Vertex(v));
        draft.derive(vertex, from).map_err(lineage)?;
        let short = straight(draft, [far, self.point(v)?], [vertex, near])?;
        draft.derive(short, from).map_err(lineage)?;
        Ok(Parted { rim, vertex, short })
    }

    /// The loops of the spline face `face` on this layer's net `surface`, its edges named by
    /// `id`. The net is on the source's uv: each use keeps the source's pcurve over its edge's
    /// interval here (a rim cut short where a crease meets its wall runs over part of it), with
    /// the gap of a fitted image. A crease's image is its offsets' meet, off the source's uv:
    /// a face with one has its loops written by the fitting writer, the other uses given
    /// (row `PF715`).
    #[allow(clippy::too_many_arguments)]
    fn spline_loops(
        &self,
        draft: &Draft,
        face: scx_brep::Face<'_>,
        surface: &Surface,
        kinds: &BTreeMap<EdgeId, Kind>,
        id: impl Fn(EdgeId) -> Option<EdgeId>,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Vec<LoopRecord>, OffsetError> {
        // A neighbour's edge to a collapsed face is the crease where it meets the neighbour
        // across (row `PF5777`): its image is a meet, not its own pcurve moved.
        let gone = &self.collapse;
        let mated = |e: EdgeId| gone.mated.contains_key(&e) || gone.same.contains_key(&e);
        let crease = |e: EdgeId| matches!(kinds.get(&e), Some(Kind::Crease(_))) || mated(e);
        let geom = |e: EdgeId, g: &UseGeom| match (g, self.edges.get(&e)) {
            (UseGeom::Pcurve { curve, .. }, Some(EdgeShape::Curve { interval, .. })) => {
                UseGeom::Pcurve {
                    curve: curve.clone(),
                    interval: *interval,
                }
            }
            _ => g.clone(),
        };
        let meets = face
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .any(|u| mated(u.edge().id()));
        if !creased(face, kinds) && !meets {
            return face
                .loops()
                .map(|lp| {
                    lp.uses()
                        .map(|u| {
                            let e = u.edge().id();
                            let mut used = EdgeUse::new(id(e)?, u.sense(), geom(e, u.geom()));
                            used.bound = self.bounds.get(&e).cloned();
                            Some(used)
                        })
                        .collect::<Option<Vec<_>>>()
                        .map(LoopRecord::new)
                })
                .collect::<Option<Vec<_>>>()
                .ok_or_else(defect);
        }
        let mut given = Vec::new();
        let mut loops = Vec::new();
        for lp in face.loops() {
            let mut uses = Vec::new();
            for u in lp.uses() {
                let e = u.edge().id();
                let (at, sense) = gone.use_of(e, u.sense()).ok_or_else(defect)?;
                let to = id(at).ok_or_else(defect)?;
                uses.push((to, sense));
                if crease(e) {
                    continue;
                }
                if let UseGeom::Pcurve { curve, interval } = geom(e, u.geom()) {
                    given.push(Given {
                        edge: to,
                        sense: u.sense(),
                        pcurve: curve,
                        interval,
                        bound: self.bounds.get(&e).cloned(),
                    });
                }
            }
            loops.push(uses);
        }
        let (records, fitted) = draft
            .fitted_loops(
                surface,
                &loops,
                &given,
                cx.doc,
                cx.settings.proofs,
                budget,
                cx.stop,
            )
            .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
        held_fits(&fitted, |n| {
            face.loops()
                .flat_map(scx_brep::Loop::uses)
                .map(|u| u.edge().id())
                .find(|&e| id(e) == Some(n))
                .unwrap_or(n)
        })?;
        Ok(records)
    }

    fn point(&self, v: VertexId) -> Result<Point3, OffsetError> {
        self.points.get(&v).copied().ok_or_else(defect)
    }

    /// The diagonal of the box round this layer's vertices and its edges' midpoints.
    fn size(&self) -> f64 {
        let mut pts: Vec<Point3> = self.points.values().copied().collect();
        pts.extend(self.edges.values().filter_map(mid_point));
        diagonal(&pts)
    }

    /// The diagonal of the box round this layer's images of the rim edges `uses` (their
    /// ends and midpoints).
    fn run_size(&self, uses: &[Rim]) -> f64 {
        let mut pts = Vec::new();
        for r in uses {
            if let Some(EdgeShape::Curve { curve, interval }) = self.edges.get(&r.edge) {
                for k in 0..4 {
                    pts.push(curve.point(interval.min() + interval.length() * f64::from(k) / 4.0));
                }
            }
        }
        diagonal(&pts)
    }
}

fn mid_point(shape: &EdgeShape) -> Option<Point3> {
    match shape {
        EdgeShape::Curve { curve, interval } => {
            Some(curve.point(interval.min() + interval.length() / 2.0))
        }
        EdgeShape::Collapsed => None,
    }
}

/// The diagonal of the box round `pts`.
fn diagonal(pts: &[Point3]) -> f64 {
    Extent3d::hull(pts.iter().copied()).map_or(f64::INFINITY, |b| b.size().length())
}

/// The farther point of a parted end ([`Layer::apart`]) as written.
struct Parted {
    /// The rim edge whose image ends there.
    rim: EdgeId,
    vertex: VertexId,
    /// From the farther point to the nearer one, along the crease's image.
    short: EdgeId,
}

/// The edges between the layers where the two walls of a skewed corner meet apart on one layer or
/// on both, each running up. The walls' planes and the plane the two faces' parts meet in share one
/// point, the sheet's own vertex, so each wall ends there in one straight line through it.
struct Forked {
    /// The sheet's own vertex there.
    middle: VertexId,
    /// Of the rim edge that comes to the corner, from the low layer to the high one.
    before: Vec<EdgeId>,
    /// Of the one that leaves it.
    after: Vec<EdgeId>,
}

/// The loops of `face` with the short edge of each parted end beside the rim edge that ends there,
/// every other edge named by `name`.
fn parted_loops(
    face: scx_brep::Face<'_>,
    parted: &BTreeMap<VertexId, Parted>,
    name: impl Fn(EdgeId, Sense) -> Option<(EdgeId, Sense)>,
) -> Result<Vec<Vec<(EdgeId, Sense)>>, OffsetError> {
    face.loops()
        .map(|lp| {
            let mut to = Vec::with_capacity(lp.uses().len());
            for u in lp.uses() {
                let e = u.edge().id();
                let [a, b] = u.edge().ends();
                let forward = u.sense() == Sense::Forward;
                let (from, onto) = if forward { (a, b) } else { (b, a) };
                let short = |v| {
                    let p: &Parted = parted.get(&v)?;
                    (p.rim == e).then_some(p.short)
                };
                to.extend(short(from).map(|s| (s, Sense::Reversed)));
                to.push(name(e, u.sense())?);
                to.extend(short(onto).map(|s| (s, Sense::Forward)));
            }
            Some(to)
        })
        .collect::<Option<Vec<_>>>()
        .ok_or_else(defect)
}

/// The planes of the faces of `body` on flat nets (each proved within the tolerance a layer's own
/// nets are fitted to, [`scx_num::units::Resolution::approx`], of its plane) that meet
/// another flat face in a crease. A net ends at its sides, where the offsets of two walls that turn
/// away from each other have yet to meet.
fn flat_nets(
    body: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, Plane>, OffsetError> {
    let within = body.resolution().approx().mm();
    let on_net = |f: FaceId| {
        body.face(f)
            .is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)))
    };
    // each face beside a net, read once: its plane where it is flat
    let mut read: BTreeMap<FaceId, Option<Plane>> = BTreeMap::new();
    let mut out = BTreeMap::new();
    for e in body.edges() {
        crate::shared_edge::pay(1, budget, stop)?;
        let fins: Vec<Fin> = e.fins().take(3).collect();
        let ([a, b], EdgeShape::Curve { curve, interval }) = (fins.as_slice(), e.shape()) else {
            continue;
        };
        let two = [a.face, b.face];
        if a.face == b.face || !two.into_iter().any(on_net) {
            continue;
        }
        let along = curve.point(interval.max()) - curve.point(interval.min());
        for f in two {
            if read.contains_key(&f) {
                continue;
            }
            let face = body.face(f).ok_or_else(defect)?;
            let plane = match face.surface() {
                Surface::Plane(p) => Some(*p),
                Surface::Nurbs(net) => {
                    let poles = net.points().points().len();
                    crate::shared_edge::pay(poles, budget, stop)?;
                    plane_of(face, net, along, within)
                }
                _ => None,
            };
            read.insert(f, plane);
        }
        let flat = |f: FaceId| read.get(&f).copied().flatten().map(|p| (f, p));
        if let (Some(a), Some(b)) = (flat(two[0]), flat(two[1]))
            && !same_dir(a.1.frame().z().as_vec(), b.1.frame().z().as_vec())
        {
            out.extend([a, b].into_iter().filter(|&(f, _)| on_net(f)));
        }
    }
    Ok(out)
}

/// The plane the net of `face` is proved `within` of, facing as the net does in its middle; its
/// frame's `x` along `along`.
///
/// That bounds how far the net's points are from the plane, over its whole domain, and nothing else:
/// not its derivatives, so neither how its parameters run nor its normal at any other place. Trims
/// are written anew on the plane for that reason.
fn plane_of(
    face: scx_brep::Face<'_>,
    net: &scx_nurbs_surface::NurbsSurface<3>,
    along: Vec3,
    within: f64,
) -> Option<Plane> {
    let form = scx_ssi::general::Implicit::planar(face.surface(), &net.domain())?;
    let (at, normal, off) = form.plane()?;
    let up = natural_normal(face.surface(), face.uv_box()?.mid()).ok()?;
    let normal = if normal.dot(up) < 0.0 {
        -normal
    } else {
        normal
    };
    (off <= within)
        .then(|| Frame::new(at, normal, along).map(Plane::new))
        .flatten()
}

/// Puts the faces of `planes` on them in `draft`, ids and edges kept.
fn onto_planes(
    draft: &mut Draft,
    planes: &BTreeMap<FaceId, Plane>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<(), OffsetError> {
    for (&f, plane) in planes {
        draft.face_mut(f).ok_or_else(defect)?.surface = Surface::Plane(*plane);
        let fitted = draft
            .write_pcurves_fitting(f, cx.doc, cx.settings.proofs, budget, cx.stop)
            .map_err(|e| OffsetError::Defect(OffsetDefect::Pcurve(e)))?;
        held_fits(&fitted, |e| e)?;
    }
    Ok(())
}

/// The straight edge from `p` to `q`.
pub(crate) fn straight(
    draft: &mut Draft,
    [p, q]: [Point3; 2],
    ends: [VertexId; 2],
) -> Result<EdgeId, OffsetError> {
    let line = Line::new(p, q - p).map_err(|_| defect())?;
    let interval = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
    let curve = Curve::Line(line);
    draft
        .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
        .map_err(|e| OffsetError::Defect(OffsetDefect::Table(e)))
}

/// Writes the solid into `draft`: the new layer's records, the sides of both layers, the
/// up edges and the walls. `layers` is `[kept, new]`; `kept_low` says the kept layer is
/// the low one, and `kept_parted` its parted ends, already written. Returns the records written.
#[allow(clippy::too_many_arguments)]
#[expect(
    clippy::too_many_lines,
    reason = "one solid written in order: vertices, edges, faces and walls share their new ids"
)]
fn build(
    draft: &mut Draft,
    body: &Brep,
    read: &Read,
    layers: [&Layer; 2],
    [kept_h, new_h]: [f64; 2],
    kept_parted: &BTreeMap<VertexId, Parted>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Result<Built, OffsetError> {
    let kept_low = kept_h < new_h;
    let table = |e| OffsetError::Defect(OffsetDefect::Table(e));
    let lineage = |e| OffsetError::Defect(OffsetDefect::Lineage(e));
    let pcurve = |e| OffsetError::Defect(OffsetDefect::Pcurve(e));
    let [kept, new] = layers;
    let outside = body.faces().next().ok_or_else(defect)?.record().sides[0];
    let region: RegionId = draft.add_region(true).map_err(table)?;
    let solid: ShellId = draft.add_shell(ShellRecord::new(region)).map_err(table)?;
    let mut work: u64 = 2;
    // A closed sheet bounds a void: its inner layer faces a cavity, a second shell of the
    // solid on the other side.
    let closed = read.chains.is_empty();
    let (material, cavity) = if closed {
        let material = draft.add_shell(ShellRecord::new(region)).map_err(table)?;
        work += 1;
        let void = draft.add_region(false).map_err(table)?;
        let cavity = draft.add_shell(ShellRecord::new(void)).map_err(table)?;
        work += 2;
        (material, cavity)
    } else {
        (solid, outside)
    };
    let (low, high) = if kept_low { (kept, new) } else { (new, kept) };
    let outer_low = closed && low.size() > high.size();
    let sides = |is_low: bool| {
        let (out, mat) = if closed && is_low != outer_low {
            (cavity, material)
        } else {
            (outside, solid)
        };
        // The faces' natural normals are up: the high layer's fronts face out.
        let front_out = !is_low;
        if front_out { [out, mat] } else { [mat, out] }
    };
    // A collapsed face (row `PF5727`) has no face on the new layer, its open edges no edge,
    // its twin edge the mated edge's and each open edge's two ends one vertex, the apex.
    let gone = &new.collapse;
    // (a cone's tip on the rim has two vertices on the new layer, one at each end of its arc)
    let mut nv: BTreeMap<(VertexId, usize), VertexId> = BTreeMap::new();
    for v in body.vertices() {
        if gone.vertex(v.id()) != v.id() {
            continue;
        }
        let ends = match new.tips.get(&v.id()) {
            Some(tip) => tip.ends.to_vec(),
            None => vec![new.point(v.id())?],
        };
        for (side, p) in ends.into_iter().enumerate() {
            let id = draft.add_vertex(VertexRecord::new(p)).map_err(table)?;
            draft
                .derive(id, Origin::Offset(Entity::Vertex(v.id())))
                .map_err(lineage)?;
            nv.insert((v.id(), side), id);
            work += 1;
        }
    }
    for (&v, &rep) in &gone.apex {
        let id = nv.get(&(rep, 0)).copied().ok_or_else(defect)?;
        nv.insert((v, 0), id);
    }
    // The farther points of the parted ends, each with the short edge from it to the nearer one.
    work += 2 * u64::try_from(kept_parted.len()).unwrap_or(u64::MAX);
    let mut parted: BTreeMap<VertexId, Parted> = BTreeMap::new();
    for &v in new.apart.keys() {
        let near = nv.get(&(v, 0)).copied().ok_or_else(defect)?;
        parted.insert(v, new.parted(draft, v, near)?);
        work += 2;
    }
    let mut ne: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut nf: BTreeMap<FaceId, FaceId> = BTreeMap::new();
    for e in body.edges() {
        if gone.closed.contains(&e.id()) || gone.same.contains_key(&e.id()) {
            continue;
        }
        let [a, b] = e.ends();
        let sides = match read.tips.get(&a) {
            Some(t) if t.edge == e.id() => [0, 1],
            _ => [read.side_at(a, e.id()), read.side_at(b, e.id())],
        };
        let (Some(&na), Some(&nb), Some(shape)) = (
            nv.get(&(a, sides[0])),
            nv.get(&(b, sides[1])),
            new.edges.get(&e.id()),
        ) else {
            return Err(defect());
        };
        let end = |v: VertexId, own: VertexId| match parted.get(&v) {
            Some(p) if p.rim == e.id() => p.vertex,
            _ => own,
        };
        let mut geom = EdgeGeom::new(shape.clone(), [end(a, na), end(b, nb)]);
        geom.accuracy = new.records.get(&e.id()).cloned();
        let id = draft.add_edge(geom).map_err(table)?;
        draft
            .derive(id, Origin::Offset(Entity::Edge(e.id())))
            .map_err(lineage)?;
        ne.insert(e.id(), id);
        work += 1;
    }
    for (&twin, &(m, _)) in &gone.same {
        let id = ne.get(&m).copied().ok_or_else(defect)?;
        ne.insert(twin, id);
    }
    for face in body.faces() {
        let f = face.id();
        if gone.faces.contains(&f) {
            draft.face_mut(f).ok_or_else(defect)?.sides = sides(kept_low);
            continue;
        }
        let surface = new.faces.get(&f).ok_or_else(defect)?.clone();
        let records = if is_spline(&surface) {
            new.spline_loops(
                draft,
                face,
                &surface,
                &read.kinds,
                |e| ne.get(&e).copied(),
                cx,
                budget,
            )?
        } else {
            let named = |e, sense| {
                let (e, sense) = gone.use_of(e, sense)?;
                Some((ne.get(&e).copied()?, sense))
            };
            let loops = parted_loops(face, &parted, named)?;
            let given = new.given_on(f, named);
            // A traced crease image has no exact pcurve: it is fitted (a use with an exact
            // one does no fitting work, and is written as `exact_loops` writes it).
            let (records, fitted) = draft
                .fitted_loops(
                    &surface,
                    &loops,
                    &given,
                    cx.doc,
                    cx.settings.proofs,
                    budget,
                    cx.stop,
                )
                .map_err(pcurve)?;
            held_fits(&fitted, |n| {
                ne.iter()
                    .find_map(|(&old, &new)| (new == n).then_some(old))
                    .unwrap_or(n)
            })?;
            records
        };
        let id = draft
            .add_face(FaceRecord::new(surface, sides(!kept_low), records))
            .map_err(table)?;
        nf.insert(f, id);
        draft
            .derive(id, Origin::Offset(Entity::Face(f)))
            .map_err(lineage)?;
        work += 1;
        draft.face_mut(f).ok_or_else(defect)?.sides = sides(kept_low);
    }
    let low_v = |at: (VertexId, usize)| {
        if kept_low {
            Some(at.0)
        } else {
            nv.get(&at).copied()
        }
    };
    let high_v = |at: (VertexId, usize)| {
        if kept_low {
            nv.get(&at).copied()
        } else {
            Some(at.0)
        }
    };
    let place = |layer: &Layer, at: (VertexId, usize)| match layer.tips.get(&at.0) {
        Some(tip) => tip.ends.get(at.1).copied().ok_or_else(defect),
        None => layer.point(at.0),
    };
    // The end of a rim edge, and which of a tip's two.
    let from = |r: Rim| (r.from, read.side_at(r.from, r.edge));
    let to = |r: Rim| (r.to, read.side_at(r.to, r.edge));
    let low_e = |e: EdgeId| {
        if kept_low {
            Some(e)
        } else {
            ne.get(&e).copied()
        }
    };
    let high_e = |e: EdgeId| {
        if kept_low {
            ne.get(&e).copied()
        } else {
            Some(e)
        }
    };
    // The up edges where two walls part, and the triangle each part ends in past the nearer point
    // of a parted end: on the plane the two parts meet in, its front away from the solid.
    let layer_parted = if kept_low {
        [kept_parted, &parted]
    } else {
        [&parted, kept_parted]
    };
    let mut forks: BTreeMap<VertexId, Forked> = BTreeMap::new();
    let mut triangles = Vec::new();
    let at_parted: BTreeSet<VertexId> = kept_parted.keys().chain(parted.keys()).copied().collect();
    for v in at_parted {
        let [(before, _), _] = read.skewed.get(&v).ok_or_else(defect)?;
        let on = body.vertex(v).ok_or_else(defect)?.point();
        let near = [
            (low.point(v)?, low_v((v, 0)).ok_or_else(defect)?),
            (high.point(v)?, high_v((v, 0)).ok_or_else(defect)?),
        ];
        // The sheet's own vertex, where the walls cross: a layer's where that layer is the sheet, or
        // less than the zone from it and ends the crease in one point.
        let zone = body.resolution().zone().mm();
        // The sheet itself is on it to the last digit, and has no rounding of its own.
        let rounding = [low, high].map(|l| l.rounding.get(&v).copied().unwrap_or(0.0));
        let own = near.iter().zip(layer_parted.into_iter().zip(rounding));
        let own = own
            .filter(|(_, (parted, _))| !parted.contains_key(&v))
            .find(|&(&(p, _), (_, by))| thinner((p - on).length(), by, zone));
        let (apex, middle) = if let Some((&at, _)) = own {
            at
        } else {
            // on the line of the walls there, a rounding off where a layer's end is the zone away;
            // an end that is nearer stays so, and the edge to it is refused
            let mut clear = on;
            for ((p, _), (layer, by)) in near.iter().zip([low, high].into_iter().zip(rounding)) {
                let far = layer.apart.get(&v).map(|&(_, far)| far);
                for p in [Some(*p), far].into_iter().flatten() {
                    if !thinner((p - on).length(), by, zone) {
                        clear = held_apart(p, clear, zone);
                    }
                }
            }
            let on = clear;
            let id = draft.add_vertex(VertexRecord::new(on)).map_err(table)?;
            draft.derive(id, Origin::Vertex(v)).map_err(lineage)?;
            work += 1;
            (on, id)
        };
        let mut fork = Forked {
            middle,
            before: Vec::new(),
            after: Vec::new(),
        };
        for ((is_low, layer), (parted, (p, id))) in [(true, low), (false, high)]
            .into_iter()
            .zip(layer_parted.into_iter().zip(near))
        {
            if id == middle {
                continue;
            }
            let mut up = |(p, id): (Point3, VertexId)| {
                let (points, ends) = if is_low {
                    ([p, apex], [id, middle])
                } else {
                    ([apex, p], [middle, id])
                };
                let e = straight(draft, points, ends)?;
                draft.derive(e, Origin::Vertex(v)).map_err(lineage)?;
                work += 1;
                Ok::<_, OffsetError>(e)
            };
            let Some(end) = parted.get(&v) else {
                let near_up = up((p, id))?;
                fork.before.push(near_up);
                fork.after.push(near_up);
                continue;
            };
            let &(_, far) = layer.apart.get(&v).ok_or_else(defect)?;
            let (far_up, near_up) = (up((far, end.vertex))?, up((p, id))?);
            let first = before.edge == end.rim;
            let ([from, onto], [a, b]) = if first {
                ([far_up, near_up], [far, p])
            } else {
                ([near_up, far_up], [p, far])
            };
            fork.before.push(from);
            fork.after.push(onto);
            // against the way each wall runs along it, and against the layer's own face
            let run = |forward| {
                let sense = if forward {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                (end.short, sense)
            };
            let (down, back) = ((from, Sense::Reversed), (onto, Sense::Forward));
            let (lp, [a, b]) = if is_low {
                (vec![down, run(first), back], [a, b])
            } else {
                (vec![down, back, run(!first)], [b, a])
            };
            let normal = (a - apex).cross(b - apex);
            let frame = Frame::new(apex, normal, a - apex).ok_or_else(defect)?;
            let plane = Surface::Plane(Plane::new(frame));
            triangles.push((v, plane, lp));
        }
        forks.insert(v, fork);
    }
    // Every vertex the two walls at a skewed corner have there, one or both of them.
    let mut corners: BTreeMap<VertexId, Vec<VertexId>> = BTreeMap::new();
    for &v in read.skewed.keys() {
        let mut at: Vec<VertexId> = [low_v((v, 0)), high_v((v, 0))]
            .into_iter()
            .flatten()
            .collect();
        at.extend(forks.get(&v).map(|f| f.middle));
        at.extend(layer_parted.iter().filter_map(|p| Some(p.get(&v)?.vertex)));
        corners.insert(v, at);
        work += 1;
    }
    // The up edges, one per vertex where walls change (shared by the two walls there).
    let mut ups: BTreeMap<(VertexId, usize), EdgeId> = BTreeMap::new();
    for chain in &read.chains {
        let ends: Vec<(VertexId, usize)> = match chain.ends {
            Ends::Ring => Vec::new(),
            Ends::Seam => vec![from(chain.first()?)],
            Ends::Open => vec![from(chain.first()?), to(chain.last()?)],
        };
        for v in ends {
            if ups.contains_key(&v) || forks.contains_key(&v.0) {
                continue;
            }
            let (p, q) = (place(low, v)?, place(high, v)?);
            let line = Line::new(p, q - p).map_err(|_| defect())?;
            let unit = Extent1d::new(0.0, 1.0).ok_or_else(defect)?;
            let (Some(a), Some(b)) = (low_v(v), high_v(v)) else {
                return Err(defect());
            };
            let up = draft
                .add_edge(EdgeGeom::new(
                    EdgeShape::Curve {
                        curve: Curve::Line(line),
                        interval: unit,
                    },
                    [a, b],
                ))
                .map_err(table)?;
            draft.derive(up, Origin::Vertex(v.0)).map_err(lineage)?;
            ups.insert(v, up);
            work += 1;
        }
    }
    // The walls, each with its front away from the solid.
    let mut walls = Vec::with_capacity(read.chains.len());
    for chain in &read.chains {
        let extruded;
        let wall = match &chain.wall {
            Wall::On(s) => s,
            Wall::Extruded { along, rate } => {
                // The rim's own curve slid along `along` over the layers' heights read on it.
                let r = chain.first()?;
                let Some(EdgeShape::Curve { curve, interval }) =
                    body.edge(r.edge).map(scx_brep::Edge::shape)
                else {
                    return Err(defect());
                };
                let (a, b) = (kept_h * rate, new_h * rate);
                let heights = Extent1d::new(a.min(b), a.max(b)).ok_or_else(defect)?;
                // A closed rim (its one edge round the whole loop, `Ends::Seam`) is a whole
                // turn of the ellipse, a fact of the topology; its interval is one turn only to
                // the rounding of its ends (a trim on a plane tilted about a general axis gives
                // `2 pi` plus or minus an ulp), which the extrusion read as past a turn or as
                // short of closing round the seam. Its wall is the extrusion over exactly one
                // turn from the rim's start, stated as such (`min + 2 pi`): periodic, its seam
                // at the rim's.
                let range = if chain.ends == Ends::Seam {
                    let from = interval.min();
                    Extent1d::new(from, from + core::f64::consts::TAU).ok_or_else(defect)?
                } else {
                    *interval
                };
                let e = scx_surface::Extrusion::new(curve, range, *along, heights)
                    .map_err(|_| sheet(SheetWhy::Wall { edge: r.edge }))?;
                extruded = Surface::Procedural(Arc::new(
                    scx_surface::Procedural::new(e)
                        .map_err(|_| sheet(SheetWhy::Wall { edge: r.edge }))?,
                ));
                &extruded
            }
            Wall::Ruled => {
                let r = chain.first()?;
                let (Some(&start), Some(&end)) = (ups.get(&from(r)), ups.get(&to(r))) else {
                    return Err(defect());
                };
                // Each layer's side: the rim's image there with its edge, or (an open edge of
                // a face collapsed on the new layer, row `PF5880`) the apex its wall closes on,
                // with the collapsed edge there: the pin's `build_side_wall_to_apex` (p1.rs).
                let mut sides = Vec::with_capacity(2);
                for (layer, image, v) in [
                    (low, low_e(r.edge), low_v(from(r))),
                    (high, high_e(r.edge), high_v(from(r))),
                ] {
                    sides.push(match (image, layer.edges.get(&r.edge)) {
                        (Some(id), Some(EdgeShape::Curve { curve, interval })) => {
                            (spline_rim::Ruled::Rim(curve), id, Some(*interval))
                        }
                        (None, None) if gone.closed.contains(&r.edge) => {
                            let apex = v.ok_or_else(defect)?;
                            let id = draft
                                .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [apex, apex]))
                                .map_err(table)?;
                            draft
                                .derive(id, Origin::Offset(Entity::Edge(r.edge)))
                                .map_err(lineage)?;
                            work += 1;
                            (spline_rim::Ruled::Apex(layer.point(r.from)?), id, None)
                        }
                        _ => return Err(defect()),
                    });
                }
                let [(a, low_id, low_iv), (b, high_id, high_iv)] = sides[..] else {
                    return Err(defect());
                };
                let interval = low_iv.or(high_iv).ok_or_else(defect)?;
                let edges = WallEdges {
                    low: low_id,
                    high: high_id,
                    start,
                    end,
                };
                let within = body.resolution().approx().mm();
                let (surface, lp) =
                    spline_rim::ruled([a, b], interval, r.travel, &edges, within, budget, cx.stop)?
                        .ok_or_else(|| sheet(SheetWhy::Wall { edge: r.edge }))?;
                let w = draft
                    .add_face(FaceRecord::new(surface, [outside, solid], vec![lp]))
                    .map_err(table)?;
                draft.derive(w, Origin::Edge(r.edge)).map_err(lineage)?;
                walls.push(w);
                work += 1;
                continue;
            }
        };
        // an open edge of a collapsed face has no image: its wall closes on the apex there
        let low_run = chain
            .uses
            .iter()
            .filter(|r| kept_low || !gone.closed.contains(&r.edge))
            .map(|r| low_e(r.edge).map(|e| (e, r.travel)))
            .collect::<Option<Vec<_>>>()
            .ok_or_else(defect)?;
        let high_run = chain
            .uses
            .iter()
            .rev()
            .filter(|r| !kept_low || !gone.closed.contains(&r.edge))
            .map(|r| high_e(r.edge).map(|e| (e, r.travel.reversed())))
            .collect::<Option<Vec<_>>>()
            .ok_or_else(defect)?;
        let loops = match chain.ends {
            Ends::Ring => {
                // The outer loop first: the wider of the two rims.
                if low.run_size(&chain.uses) >= high.run_size(&chain.uses) {
                    vec![low_run, high_run]
                } else {
                    vec![high_run, low_run]
                }
            }
            Ends::Seam | Ends::Open => {
                let (first, last) = (chain.first()?, chain.last()?);
                let up = |at: (VertexId, usize)| ups.get(&at).map(core::slice::from_ref);
                // a run ends at a corner as the rim edge that comes to it, and begins as the other
                let up_b = match forks.get(&last.to) {
                    Some(fork) => Some(fork.before.as_slice()),
                    None => up(to(last)),
                };
                let up_a = match forks.get(&first.from) {
                    Some(fork) => Some(fork.after.as_slice()),
                    None => up(from(first)),
                };
                let (Some(up_a), Some(up_b)) = (up_a, up_b) else {
                    return Err(defect());
                };
                let mut lp = low_run;
                lp.extend(up_b.iter().map(|&e| (e, Sense::Forward)));
                lp.extend(high_run);
                lp.extend(up_a.iter().rev().map(|&e| (e, Sense::Reversed)));
                vec![lp]
            }
        };
        let records = draft.exact_loops(wall, &loops, cx.doc).map_err(pcurve)?;
        let w = draft
            .add_face(FaceRecord::new(wall.clone(), [outside, solid], records))
            .map_err(table)?;
        draft
            .derive(w, Origin::Edge(chain.first()?.edge))
            .map_err(lineage)?;
        walls.push(w);
        work += 1;
    }
    for (v, plane, lp) in triangles {
        let records = draft.exact_loops(&plane, &[lp], cx.doc).map_err(pcurve)?;
        let t = draft
            .add_face(FaceRecord::new(plane, [outside, solid], records))
            .map_err(table)?;
        draft.derive(t, Origin::Vertex(v)).map_err(lineage)?;
        work += 1;
    }
    // At a cone's tip one more wall closes the solid, from the tip to the arc it became. Its
    // front is towards the solid.
    for (&v, tip) in &new.tips {
        let arc = read
            .tips
            .get(&v)
            .and_then(|t| ne.get(&t.edge))
            .copied()
            .ok_or_else(defect)?;
        let (Some(&first), Some(&last)) = (ups.get(&(v, 0)), ups.get(&(v, 1))) else {
            return Err(defect());
        };
        let point = draft
            .add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))
            .map_err(table)?;
        draft.derive(point, Origin::Vertex(v)).map_err(lineage)?;
        // The edges between the layers run from the low one to the high one.
        let away = if kept_low {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let ([left, right], back) = if tip.forward {
            ([first, last], Sense::Reversed)
        } else {
            ([last, first], Sense::Forward)
        };
        let lp = vec![
            (point, Sense::Forward),
            (right, away),
            (arc, back),
            (left, away.reversed()),
        ];
        let records = draft
            .exact_loops(&tip.wall, &[lp], cx.doc)
            .map_err(pcurve)?;
        let w = draft
            .add_face(FaceRecord::new(tip.wall.clone(), [solid, outside], records))
            .map_err(table)?;
        draft.derive(w, Origin::Vertex(v)).map_err(lineage)?;
        work += 2;
    }
    Ok(Built {
        work,
        faces: nf,
        edges: ne,
        walls,
        corners,
    })
}

/// What [`build`] made: its work, the new layer's face and edge for each of the sheet's, the walls
/// and their corners.
struct Built {
    work: u64,
    faces: BTreeMap<FaceId, FaceId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    /// The wall of each of [`Read::chains`].
    walls: Vec<FaceId>,
    /// At each skewed corner of the sheet ([`Read::skewed`]) the vertices of the two walls' edges
    /// between the layers.
    corners: BTreeMap<VertexId, Vec<VertexId>>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// A flat sheet: a face of `n` sides and `n` faces round it, one across each side.
    fn ringed(n: usize) -> Brep {
        let at = |r: f64, k: usize| {
            let a = core::f64::consts::TAU * (k % n) as f64 / n as f64;
            Point2::new(r * scx_num::fmath::cos(a), r * scx_num::fmath::sin(a))
        };
        let doc = scx_brep::Document::default();
        let piece = |corners: Vec<Point2>| {
            let next = corners.iter().cycle().skip(1);
            let sides = corners.iter().zip(next);
            let sides = sides.map(|(a, b)| scx_planar::Segment::line(*a, *b));
            let region = scx_planar::Region::new(sides.collect(), vec![], doc.resolution());
            let mut cx = scx_brep::op::PlainCx::new();
            scx_make::sheet(&[region.unwrap()], &Frame::WORLD, &mut cx.cx(&doc))
                .unwrap()
                .body
        };
        let mut parts = vec![piece((0..n).map(|k| at(1.0, k)).collect())];
        parts.extend(
            (0..n).map(|k| piece(vec![at(1.0, k), at(2.0, k), at(2.0, k + 1), at(1.0, k + 1)])),
        );
        let parts: Vec<&Brep> = parts.iter().collect();
        let mut cx = scx_brep::op::PlainCx::new();
        scx_stitch::stitch(&parts, scx_stitch::Want::Sheets, &mut cx.cx(&doc))
            .unwrap()
            .done
            .body
    }

    /// Two joints 0.001 mm apart along the crease, each within 1.1e-6 mm of the other's crossing
    /// (review 1379S), are no one place, whichever is given first; two that cross in one are.
    #[test]
    fn joints_that_cross_a_crease_apart_give_no_corner() {
        let line = |at: [f64; 3], d: [f64; 3]| {
            let [x, y, z] = at;
            let [a, b, c] = d;
            Line::new(Point3::new(x, y, z), Vec3::new(a, b, c)).unwrap()
        };
        let crease = line([0.0, 1.0, 1.0], [1.0, 0.0, 0.0]);
        let zone = 1e-5;
        let on_floor = line([0.0, 0.0, 1.0], [1000.0, 1.0, 0.0]);
        let apart = line([0.0, 1.0, 0.0], [1000.001, 0.0, 1.0]);
        let same = line([0.0, 1.0, 0.0], [1000.0, 0.0, 1.0]);
        // 2e-6 apart: one place, between the two
        let near = line([0.0, 1.0, 0.0], [1_000.000_002, 0.0, 1.0]);
        for turn in [false, true] {
            let at =
                |a: Line, b: Line| crossing(&crease, &if turn { [b, a] } else { [a, b] }, zone);
            assert_eq!(at(on_floor, apart), None);
            for (other, x) in [(same, 1000.0), (near, 1_000.000_001)] {
                let p = at(on_floor, other).unwrap();
                assert!((p - Point3::new(x, 1.0, 1.0)).length() < 1e-9, "{p:?}");
            }
        }
        // each alone crosses, and one beside the crease or along it does not
        assert!(crossing(&crease, &[apart], zone).is_some());
        let beside = line([0.0, 0.0, 1.0001], [1000.0, 1.0, 0.0]);
        assert_eq!(crossing(&crease, &[beside], zone), None);
        assert_eq!(crossing(&crease, &[crease], zone), None);
        // so slight a slant that the stored place of the joint does not tell where
        let slight = line([0.0, 1.0 - 1e-4, 1.0], [1000.0, 2e-5, 0.0]);
        assert_eq!(crossing(&crease, &[slight], zone), None);
        assert_eq!(crossing(&crease, &[], zone), None);
    }

    /// Where the edges of a sheet lie on its faces is found in one walk of each face, however many
    /// edges ask: `n` joins on one face cost a unit for each use of the sheet, not the square of
    /// them, and the walk ends at the budget and at a stop (review 1344F).
    #[test]
    fn a_face_of_many_joins_is_walked_once() {
        let mut each = Vec::new();
        for n in [12_usize, 48] {
            let sheet = ringed(n);
            let uses = sheet.faces().flat_map(scx_brep::Face::uses).count();
            assert_eq!((sheet.faces().count(), uses), (n + 1, 5 * n));
            let read = |budget: &mut Budget, stop: &Stop| smooth_joins(&sheet, budget, stop);
            let mut budget = Budget::unlimited();
            assert_eq!(read(&mut budget, &Stop::new()), Ok(true));
            assert_eq!(budget.used(), uses as u64);
            assert_eq!(
                read(&mut Budget::new(budget.used() - 1), &Stop::new()),
                Err(OffsetError::Exhausted)
            );
            let stop = Stop::new();
            stop.set();
            let mut none = Budget::unlimited();
            assert_eq!(read(&mut none, &stop), Err(OffsetError::Stopped));
            assert_eq!(none.used(), 0);

            let how = Thicken::Out(Length::from_mm(0.25));
            let whole = |budget: &mut Budget, stop: &Stop| {
                Read::of(&sheet, how, Proofs::Prove, budget, stop).map(|r| r.kinds.len())
            };
            let mut budget = Budget::unlimited();
            assert_eq!(whole(&mut budget, &Stop::new()), Ok(3 * n));
            each.push((budget.used(), n as u64));
            assert_eq!(
                whole(&mut Budget::unlimited(), &stop),
                Err(OffsetError::Stopped)
            );
            assert_eq!(
                whole(&mut Budget::new(uses as u64 - 1), &Stop::new()),
                Err(OffsetError::Exhausted)
            );
        }
        // four times the joins, four times the work
        assert_eq!(each[0].0 * each[1].1, each[1].0 * each[0].1);
    }

    /// A point on a spline sheet: a budget that runs out, or a stop, before its foot is found
    /// is the answer, not that the point is off the sheet.
    #[test]
    fn a_point_not_read_out_is_not_off_the_surface() {
        let kv = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = (0..3).flat_map(|i| {
            (0..3).map(move |j| [f64::from(i), f64::from(j), f64::from(i * j) * 0.2])
        });
        let net = Net::new(3, 3, points.collect()).unwrap();
        let s = Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()));
        let p = s.point(Point2::new(0.3, 0.6));
        let budget = &mut Budget::unlimited();
        assert_eq!(on(&s, p, 1e-9, budget, &Stop::new()), Ok(true));
        let off = p + Vec3::new(0.0, 0.0, 1.0);
        assert_eq!(on(&s, off, 1e-9, budget, &Stop::new()), Ok(false));
        let none = &mut Budget::new(0);
        assert_eq!(
            on(&s, p, 1e-9, none, &Stop::new()),
            Err(OffsetError::Exhausted)
        );
        let stop = Stop::new();
        stop.set();
        assert_eq!(on(&s, p, 1e-9, budget, &stop), Err(OffsetError::Stopped));
    }

    /// The side a point lies on, read under a stop, is stopped, and past the budget exhausted.
    #[test]
    fn a_side_read_under_a_stop_is_stopped() {
        let sheet = ringed(4);
        let faces: Vec<FaceId> = sheet.faces().map(scx_brep::Face::id).collect();
        let how = Thicken::Toward {
            point: Point3::new(0.2, 0.1, 3.0),
            thickness: Length::from_mm(0.5),
        };
        let stop = Stop::new();
        let short = side_of(&sheet, &faces, how, &mut Budget::new(0), &stop);
        assert_eq!(short.unwrap_err(), OffsetError::Exhausted);
        stop.set();
        let stopped = side_of(&sheet, &faces, how, &mut Budget::unlimited(), &stop);
        assert_eq!(stopped.unwrap_err(), OffsetError::Stopped);
    }

    /// A face the query cannot measure is named and no defect; a face the sheet does not have is one.
    #[test]
    fn a_side_not_read_keeps_the_querys_class() {
        use scx_brep::Located;
        let at = Entity::Face(FaceId::from_raw(3));
        let unread = side_unread(BodyqError::Unsupported(
            scx_bodyq::BodyqUnsupported::Nurbs { at },
        ));
        assert_eq!(unread.kind(), ErrorKind::Unsupported);
        assert_eq!(unread.loci(), at.loci());
        let absent = BodyqError::Refused(scx_bodyq::BodyqRefusal::NoEntity { entity: at });
        assert_eq!(side_unread(absent).kind(), ErrorKind::Defect);
        assert_eq!(side_unread(BodyqError::Cancelled), OffsetError::Stopped);
        let spent = side_unread(BodyqError::Exhausted { limit: 7 });
        assert_eq!(spent, OffsetError::Exhausted);
    }
}
