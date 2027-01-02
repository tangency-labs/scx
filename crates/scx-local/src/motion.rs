// Written for solidcorex. Apache-2.0.
//! Faces moved by a rigid motion or an offset (research 78 LO4, R12): [`move_faces`] computes
//! each face's moved surface and gives them to [`replace_faces`](crate::replace_faces),
//! which closes the body around them.
//!
//! - **[`Motion::Translate`], [`Motion::Rotate`] and [`Motion::TurnThenShift`]** map each
//!   face's surface by the rigid map ([`Surface::transformed`]): an exact image of a plane, cylinder, cone, sphere or torus.
//! - **[`Motion::Offset`]** is `scx_surface`'s closed-form offset (research 80 `OF2a`) along the
//!   face's outward normal, the side the material is not on: a positive distance grows the
//!   solid at that face, a negative one cuts into it. The outward side of a closed sheet that records the
//!   space it encloses is the one away from it; any other sheet's face has none
//!   ([`MoveRefusal::NoMaterialSide`]). An offset that collapses its surface (a radius to
//!   zero) is [`MoveRefusal::OffsetCollapses`], carrying the distance at which it collapses.
//!   A NURBS face's offset is PK2's certified `Definition::Offset` (`LO4n`), made over the
//!   face's uv box grown by a quarter each side; the net of its fit,
//!   proved within the document's approximation tolerance of the exact offset, is the face's
//!   new surface (the sections are traced against it, as for any NURBS face). An offset past a
//!   radius of curvature is [`MoveRefusal::OffsetFolds`]; a fit or fold check that did not
//!   finish is [`MoveUnsupported::OffsetFit`] or [`MoveUnsupported::OffsetUnproven`]. A
//!   procedural revolution's is the revolution of its offset meridian (row PF2964), any other
//!   procedural face's PK2's definition as for a NURBS face.
//!
//! **No reblend (ruling F).** A face a move would tear from a face it is tangent to is a
//! blend's: its fillet would have to be rebuilt. Each edge with exactly one face moved is
//! [`MoveRefusal::TouchesBlend`] when a face across it is read as a round by its stored
//! definition (`BL19`'s first route: a procedural face on `Definition::Blend`, its net
//! certified, the edge one of its rails to a support; no proof runs), naming that face; or when
//! a curved analytic face is on one side and the two faces' normals are within
//! [`TANGENT_ANGLE`] all along it (proved by `scx_bodyq::tangent_all_along`; an undecided edge
//! counts as tangent), naming the curved faces. A NURBS face with no definition is not read as
//! a round (as `identify` does not read it), but beside a face that [`move_faces`] offsets a net proved to be a cylinder,
//! cone, sphere or torus is read as that. Moving a blend with its tangent
//! neighbours together keeps its tangency (a rigid motion of both, or an offset of both) and
//! is not refused. The remedy is to remove the fillets first (`LO6`) or to move with reblend
//! (research 80's entry in `scx-offset`, translate and rotate), which composes remove, move and
//! reblend; this crate does neither.
//!
//! **A plane moved rigidly beside a cylinder round (PF1430, amends ruling F).** The pin's
//! `transform_face` runs its local operation on the face alone, with no reblend: the round's
//! cylinder stays, and the moved plane meets it again or steps away from it. So a translation
//! or rotation of a plane face across a ruling of an analytic cylinder it was tangent to is
//! decided up front ([`beside_round`]) from the moved plane and the cylinder, both parallel to
//! the ruling:
//! - the plane cuts the cylinder (the axis nearer it than the radius, on the material's side):
//!   the edge is a section, met as any other (the top lowered into its round);
//! - the plane is parallel to where it was and clear of the cylinder on the side it was on: a
//!   step wall closes the gap (the replacement's [`step`](crate::replace) across the edge, as
//!   the pin's local operation steps it: the top lifted beside its round);
//! - the plane is clear of the cylinder but turned: [`MoveRefusal::LooseTangentEdge`], with the
//!   gap, the pin's `LooseTangentEdge` (nothing closes the gap).
//!
//! **A round in an inside corner (PF11620).** That is for a round on an outside edge. A round
//! between a flat face moved straight and a wall that rises from it goes with the face, in and out
//! ([`foot`]), as the pin's `transform_face` takes it since #37981 and #42585. A turned face still
//! meets the round where it is. An offset ([`Motion::Offset`]) of flats that all go one way is that translation and
//! takes such rounds along too, but where a round on an outside edge is beside them, or they go different
//! ways, it is refused as below (`offset_foot`).
//!
//! Anything else (any other offset, a moved face that is not a plane, a round that is not an analytic
//! cylinder or is a stored blend, a plane that turns off the ruling's direction, one tangent to
//! the cylinder again) stays [`MoveRefusal::TouchesBlend`].
//!
//! **Rigid carry (LO3s).** A translation or rotation is passed on with the moved faces: an
//! edge between two of them, and a vertex all of whose faces move, is carried by the map
//! instead of met again. So a blend moved with its tangent sides keeps its tangent edges
//! without a tangent meet, and every face moved is `Draft::transform`'s body to the bit with
//! no intersection. An offset has no map and is met as before.
//!
//! **The offset's passes (PF3485).** An offset, or a translation of plane faces, first reads
//! the faces that close on the way and the planes that land ([`crate::passes`], the reading
//! `scx-offset` makes), so a move and an offset of the same planes by the same distance make
//! the same body: a face left under the resolution is gone with a warning and a record, not
//! refused.
//!
//! **Procedural walls (PF8753).** A moved face's neighbours on procedural surfaces other than
//! blends (a coil's swept walls) are met on their nets, as an offset meets them
//! ([`crate::read_nets`], the pin's `replace_implicit_offsets`).
//!
//! The cost is the tangency proofs of the edges between a moved and an unmoved face when one
//! of the two is curved (none for planes alone), plus the replacement's own work, which
//! carry lowers. When all the parallel ends of a straight extrusion turn
//! together, `ends` uses the same scale as replacement: one section
//! and one vertex hit per end rim edge.

mod at_plate;
mod cap;
mod ends;
mod foot;
mod keep_size;
mod offset_foot;
mod past_end;
mod s_foot;
mod steps_off;
#[cfg(test)]
mod tests;
mod unread;
pub use at_plate::AtPlate;
pub(crate) use at_plate::{Tilt, Tilted, plane_by, stop_named, tilted};
pub use cap::clip_end;
pub(crate) use cap::closing_end;
pub use keep_size::{
    KeptStrip, KeptStrips, StoredStrip, kept_strips, kept_their_size, no_room_for, owe_reading,
    stored_kept_their_size,
};
pub use past_end::{MoveOptions, MovedChamfers, PastEnd};
pub use unread::replace_faces_unread;

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, Tangency, tangent_all_along};
use scx_brep::op::{Cx, Done, Event, Report, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, Entity, FaceId};
use scx_check::{CheckError, Finding, Undecided};
use scx_num::budget::{Budget, Exhausted};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{
    ApproximateError, Definition, OffsetError, ProceduralError, RevolvedError, ScrewedError,
    Surface, SurfaceError, same_surface,
};

use crate::blend::stored_supports;
use crate::draft::out_side;
use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::left_standing::{Goes, say_left_standing};
use crate::nets_back::NetsRead;
use crate::passes::{PassError, Squeezed};
use crate::read_nets::{Pick, Read};
use crate::replace::{Carry, GapCause, ReplaceRefusal, absent, replace_carrying};
use crate::runs_on::{EndsPassed, Meter, say_runs_on};
use crate::swept::{Apart, Search, Swept};
use unread::{pay, step};

/// The most the normals of two faces across an edge may differ, radians, for the edge to be
/// taken as a tangent joint of a blend.
pub const TANGENT_ANGLE: f64 = 1.0e-8;

/// The result kind of [`move_faces`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Moved {}

impl scx_brep::op::NoSkips for Moved {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// How faces move.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Motion {
    /// Every named face moves by this vector.
    Translate(Vec3),
    /// Every named face turns by `angle` radians, right-handed about the line through `point`
    /// along `axis`.
    Rotate {
        /// A point of the axis.
        point: Point3,
        /// The axis's direction.
        axis: UnitVec3,
        /// The turn, radians.
        angle: f64,
    },
    /// Every named face turns as [`Motion::Rotate`] does, then moves by `shift`: the pin's
    /// `FaceMotion` (`transform_face`'s rotation about the axis, then its translation), one
    /// rigid map.
    TurnThenShift {
        /// A point of the axis.
        point: Point3,
        /// The axis's direction.
        axis: UnitVec3,
        /// The turn, radians.
        angle: f64,
        /// The move after the turn.
        shift: Vec3,
    },
    /// Every named face moves along its outward normal by this distance: positive grows the
    /// solid there.
    Offset(Length),
}

impl Motion {
    /// The translation requested where there is no turn.
    #[must_use]
    pub fn translation(self) -> Option<Vec3> {
        match self {
            Self::Translate(t)
            | Self::TurnThenShift {
                angle: 0.0,
                shift: t,
                ..
            } => Some(t),
            _ => None,
        }
    }

    /// Whether it moves anything: not by nothing, nor about no angle.
    #[must_use]
    pub fn goes_anywhere(self) -> bool {
        match self {
            Self::Offset(d) => d.mm() != 0.0,
            Self::Translate(t) => t != Vec3::ZERO,
            Self::Rotate { angle, .. } => angle != 0.0,
            Self::TurnThenShift { angle, shift, .. } => angle != 0.0 || shift != Vec3::ZERO,
        }
    }

    /// The rigid map it is; `None` for an offset, or a turn that is not finite.
    #[must_use]
    pub fn rigid(self) -> Option<Affine> {
        let turn =
            |point, axis: UnitVec3, angle| Affine::rotation(point, axis.as_vec(), angle).ok();
        match self {
            Self::Translate(v) => Some(Affine::translation(v)),
            Self::Rotate { point, axis, angle } => turn(point, axis, angle),
            Self::TurnThenShift {
                point,
                axis,
                angle,
                shift,
            } => Some(Affine::translation(shift) * turn(point, axis, angle)?),
            Self::Offset(_) => None,
        }
    }
}

/// Why a move is refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum MoveRefusal {
    /// The motion has a number that is not finite (or a translation too large to represent).
    NotFinite,
    /// The face has solid on both sides or neither, so it has no outward normal to offset along.
    NoMaterialSide {
        /// The face.
        face: FaceId,
    },
    /// The offset would collapse the face's surface (a radius or tube to zero or less).
    OffsetCollapses {
        /// The face.
        face: FaceId,
        /// The signed distance at which it collapses along the surface's own normal; the face's
        /// outward distance is this times the face's side.
        at: f64,
    },
    /// The offset of a NURBS face folds over the face: the distance is past a radius of
    /// curvature, so the offset is not a surface (`LO4n`).
    OffsetFolds {
        /// The face.
        face: FaceId,
        /// The least radius of curvature found on the offset's side.
        radius: f64,
    },
    /// The offset's size or origin is past what a number holds.
    OffsetOverflow {
        /// The face.
        face: FaceId,
    },
    /// The move would tear a face from a curved face it is tangent to: a blend. Remove the
    /// fillets first (`LO6`), or move with reblend (research 80's entry in `scx-offset`).
    TouchesBlend {
        /// The curved faces of the tangent edges the move would break, in id order.
        faces: Vec<FaceId>,
    },
    /// A chamfer beside the moved face keeps its size ([`MovedChamfers::KeepSize`]) and can't be made again
    /// where it would stand then. It can be left in its plane for this move
    /// ([`MovedChamfers::KeepPlane`]).
    ChamferSize {
        /// The chamfer.
        strip: FaceId,
        /// The two faces it runs between.
        between: [FaceId; 2],
    },
    /// A plane moved rigidly off a cylinder round it was tangent to, turned so that no step
    /// closes the gap (module docs; the pin's `LooseTangentEdge`).
    LooseTangentEdge {
        /// The tangent edge.
        edge: EdgeId,
        /// The farther of the edge's ends from the moved plane, mm.
        gap: f64,
    },
    /// The move would cut the body into more pieces than it has: a floor moved out through a
    /// side leaves the part in two.
    Separates {
        /// The faces moved.
        faces: Vec<FaceId>,
    },
    /// The move leaves nothing at all: a block's face pushed right through the block. Where
    /// another lump is left the move is made, and that lump is the body.
    NoSolid {
        /// The faces moved.
        faces: Vec<FaceId>,
    },
    /// The move would leave the body meeting itself along a line or at a point: a wall of no
    /// thickness between the moved face and another.
    Touches {
        /// The faces moved.
        faces: Vec<FaceId>,
    },
    /// The move would take a face through another that it is not to meet, and the space it
    /// sweeps is not one this build makes.
    PassesThrough {
        /// Two faces of the moved body that cross.
        faces: [FaceId; 2],
    },
    /// One face adds material where another cuts it, past other faces of the body, and where
    /// each is to end does not say which stands there.
    SweepsOverlap {
        /// The faces moved.
        faces: Vec<FaceId>,
    },
    /// A moved face would go past the floor of a hole in it, the top of a boss on it or, moved into
    /// the material, the end of a wall at its outline, and past other faces: what stood under the
    /// floor would be left as a step over the moved face, or a pit over the boss. So too where faces
    /// move to different sides and a boss on one comes out past its edge ([`crate::without_cut_open`]).
    PassesEnd {
        /// The faces moved. After an end that went round two faces beside it, those two in the order come to.
        faces: Vec<FaceId>,
    },
    /// A moved face goes past the end of a face beside it, and the way chosen there ([`PastEnd`]) is not built. It is
    /// never made the other way in its place.
    PastFold {
        /// The moved face.
        face: FaceId,
        /// The edge at which its neighbour ends.
        edge: EdgeId,
        /// The neighbour.
        beside: FaceId,
        /// The face past that edge.
        past: FaceId,
        /// The way chosen.
        way: PastEnd,
        /// The defect that making it that way came to, where it was one.
        cause: Option<Box<LocalError>>,
    },
    /// The floor of a hollow would go up past the whole of a flat wall beside it and out over the chamfer or another face
    /// behind that wall, and the body made has the floor grown past the wall's plane, where the hollow never was.
    /// Such a floor that keeps its outline is made, and that face named
    /// ([`WarningKind::EndRunsOn`](scx_brep::op::WarningKind::EndRunsOn)).
    PastRim {
        /// The faces moved.
        faces: Vec<FaceId>,
        /// The face behind the wall.
        rim: FaceId,
    },
    /// A moved face, or one beside it, is a net, the move passes other faces, and a net that a face has to
    /// keep does not go back on the body made: the space it sweeps is made only of analytic faces, and the
    /// plain move would leave a wrong body. With geometry promotion off ([`Cx::promotes`]) every net is
    /// kept, and with it on a flat one that a Boolean does not read as a plane.
    PassesAsNet {
        /// The faces moved.
        faces: Vec<FaceId>,
    },
    /// Two walls beside a moved face meet before they reach it, past the face they end on, and
    /// what stands there is not made to end on that face ([`crate::without_web_tips`]).
    WebOver {
        /// The walls, and the face they stop at.
        walls: Vec<FaceId>,
        /// The face they end on.
        face: FaceId,
    },
}

/// What a move does not do yet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MoveUnsupported {
    /// Not enough work remains to carry all records of a straight extrusion.
    CarryExhausted,
    /// The chosen straight-extrusion clip could not close its section.
    ClipSection {
        /// The moving end.
        face: FaceId,
    },
    /// A tilted section ran out of work.
    ClipBudget {
        /// The moving end.
        face: FaceId,
    },
    /// The top of a block turned or drafted below the face of the plate it stands on, asked to stop
    /// there ([`AtPlate::Stop`]). The clip takes a rectangular block about a line along one side,
    /// with up to two separate through holes, or a second rectangular block and at most one
    /// through hole. Alone, it can also lose one wall to a hinge oblique to its sides.
    /// [`AtPlate::CutIn`] may make the tilt.
    StopAtPlate {
        /// The block's top.
        face: FaceId,
    },
    /// The round or chamfer round a post's foot would be left hanging over the edge of its plate, with an
    /// underside of its own ([`hanging_foot`](crate::hanging_foot)).
    HangingFoot {
        /// The round or chamfer.
        face: FaceId,
    },
    /// A NURBS or procedural face with no bounded box to offset over.
    NurbsOffset {
        /// The face.
        face: FaceId,
    },
    /// A NURBS face's offset could not be fitted: the base has no normal at a corner of the
    /// box, or the fit or the fold check met its own limits (`LO4n`). A spent budget is told as such.
    OffsetFit {
        /// The face.
        face: FaceId,
    },
    /// A NURBS face's offset was made but not proved within the document's tolerance: its fit
    /// ended past the aim or its fold check left a piece undecided (`LO4n`).
    OffsetUnproven {
        /// The face.
        face: FaceId,
    },
    /// The offset would make a spindle torus.
    SpindleOffset {
        /// The face.
        face: FaceId,
    },
    /// The budget ran out before a tangent edge was decided.
    TangencyUndecided {
        /// The edge.
        edge: EdgeId,
    },
}

/// `body` with each of `faces` moved by `by` and the body closed around them (module docs). A
/// motion that leaves every surface as it was returns the body as it was, and nothing is said of it.
/// Which steps count:
/// - a translation moves a plane or another analytic surface from exactly the resolution on, wherever
///   the body stands; one that takes the surface off itself by less leaves it ([`Motion::steps_off`]);
/// - a turn is judged by the two surfaces as they are stored ([`same_surface`]). One that they show
///   within the resolution leaves the face; far from the origin their rounding has a part in that;
/// - a spline surface, and a procedural one that is no revolution, is moved by any motion that changes
///   what is stored of it;
/// - an [`Motion::Offset`] is made at any distance.
///
/// One end of a right prism turned until it reaches the other end, or past it, is made as the
/// prism clipped by the turned plane (#741): the walls it runs out on go, each run of them with a
/// [`WarningKind::FaceUsedUp`](scx_brep::op::WarningKind::FaceUsedUp) warning.
///
/// The top of a block that stands on a plate, turned below the plate's face, cuts on into the plate, but
/// for one that takes no more than a corner off the foot ([`AtPlate::AsBefore`]). That is for moves saved
/// before there was a choice. A new feature asks for one of [`AtPlate::OFFERED`] and passes it to
/// [`move_faces_with`]: its [`AtPlate::CutIn`] cuts in at the corner too.
///
/// A closed sheet that records the space it encloses moves as that space's solid, and stays a sheet
/// ([`with_sheet_filled`](crate::with_sheet_filled)).
///
/// Where a face goes past the end of one beside it, it stops there: it reaches no further than the plane of that
/// one, and a [`WarningKind::StoppedAtEnd`](scx_brep::op::WarningKind::StoppedAtEnd) names what stays
/// ([`PastEnd::Stop`]). **To make a saved feature again that was made before there was a choice, call
/// [`move_faces_with`] with [`PastEnd::AsBefore`]:** this function may give it another shape.
///
/// A chamfer beside a moved face goes along and keeps its size ([`MovedChamfers::KeepSize`]), whoever made it: it
/// is known by its shape ([`scx_bodyq::chamfer_shape`]). A strip that may be one or not stays in its plane, and a
/// [`WarningKind::StripKeptPlane`](scx_brep::op::WarningKind::StripKeptPlane) names it.
///
/// The work in the report is [`replace_faces`](crate::replace_faces)' and the reading of the
/// faces left standing ([`say_left_standing`]), of the parts of faces gone ([`say_part_gone`](crate::say_part_gone)) and of a second stop passed (row PF11267). The reading for `EndRunsOn` has a grant of its own, 20,000 units, which is
/// outside the work reported; where it ends early `EndRunsOnUnread` says so.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`], [`LocalRefusal::NoFaces`], [`LocalRefusal::NoFace`],
/// [`ReplaceRefusal::Repeated`] and [`LocalRefusal::Move`] ([`MoveRefusal`]);
/// [`LocalCause::Move`](crate::LocalCause::Move) ([`MoveUnsupported`]); every error of
/// [`replace_faces`](crate::replace_faces); [`LocalError::Stopped`].
pub fn move_faces(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    move_faces_with(body, faces, by, MoveOptions::default(), cx)
}

/// [`move_faces`] with the choices of `options` ([`MoveOptions`]; an [`AtPlate`] or a [`PastEnd`] alone
/// will do).
///
/// The flat top of a block that is turned below the face of the plate it stands on goes on from there as
/// [`AtPlate`] says: on into the plate, or no farther. Under [`AtPlate::Stop`] no turn takes the space a face
/// sweeps out of others. A face that goes past the end of one beside it reaches there as far as [`PastEnd`] says.
///
/// # Errors
///
/// As [`move_faces`], [`MoveUnsupported::StopAtPlate`] where stopping at the plate is not made, and
/// [`MoveRefusal::PastFold`] where the cut through past an end is not.
pub fn move_faces_with(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    options: impl Into<MoveOptions>,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let options = options.into();
    crate::with_sheet_filled(body, cx, core::convert::identity, |body, cx| {
        moved_and_said(body, faces, by, options, cx)
    })
}

/// [`move_faces_with`] of a body that says where its material is.
fn moved_and_said(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    options: MoveOptions,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let chamfers = options.chamfers;
    let mut budget = cx.budget();
    let kept = if chamfers == MovedChamfers::KeepSize && by.goes_anywhere() {
        let asks: Vec<_> = faces.iter().map(|&f| (f, by)).collect();
        kept_strips(body, &asks, &mut budget, cx)
    } else {
        Ok(KeptStrips::default())
    };
    let kept = kept.and_then(|kept| {
        let beside = kept.strips.iter().map(|s| s.face);
        if kept.way.is_some() && !kept.strips.is_empty() && matches!(by, Motion::Offset(_)) {
            no_round_torn(body, (faces, beside.collect()), by, &mut budget, cx)?;
        }
        Ok(kept)
    });
    let looked = budget.used();
    if looked == 0 {
        return made_with(body, faces, by, options, kept?, cx);
    }
    // The move has what the look left.
    let made = kept.and_then(|kept| {
        cx.metered(&mut budget, |cx| {
            made_with(body, faces, by, options, kept, cx)
        })
    });
    cx.scratch.note_charged(looked);
    match made {
        Ok(mut done) => {
            done.report.work = done.report.work.saturating_add(looked);
            Ok(done)
        }
        Err(e) => {
            cx.scratch.note_unreported(looked);
            Err(e)
        }
    }
}

/// [`moved_and_said`] with the strips `kept` beside the faces.
fn made_with(
    body: &Brep,
    picked: &[FaceId],
    by: Motion,
    options: MoveOptions,
    kept: KeptStrips,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let MoveOptions {
        at_plate, past_end, ..
    } = options;
    let faces = picked;
    let KeptStrips {
        strips,
        way,
        unclear,
        flat,
        stored,
        ..
    } = kept;
    // The strips go along as if they had been picked too.
    let all: Vec<FaceId> = faces
        .iter()
        .copied()
        .chain(strips.iter().map(|s| s.face))
        .collect();
    let faces = all.as_slice();
    let by = way.map_or(by, Motion::Translate);
    let own = if way.is_none() {
        strips.as_slice()
    } else {
        &[]
    };
    let ask = |i: usize| {
        let f = *faces.get(i)?;
        if let Some(strip) = own.get(i.wrapping_sub(picked.len())) {
            return Some((f, Goes::Onto(strip.to.clone())));
        }
        let goes = |f| Goes::of(f, by);
        Some((f, body.face(f).map_or(Goes::Somewhere, goes)))
    };
    let mut ends = EndsPassed::read(body, (faces.len(), ask), past_end, cx)?;
    let make = |cx: &mut Cx<'_>| {
        if own.is_empty() {
            moved(body, faces, by, (Sweep::Asked, at_plate), cx)?
                .ok_or_else(|| LocalError::from(LocalDefect::Boundary))
        } else {
            moved_beside(body, (picked, own), flat.as_ref(), (by, at_plate), cx)
        }
    };
    let before = cx.scratch.charged();
    let made = ends
        .settle(body, make, EndsPassed::open, cx)
        .and_then(core::convert::identity);
    let done = match made {
        Ok(done) => done,
        Err(e) if strips.is_empty() => return Err(e),
        Err(e) => {
            let mut budget = cx.budget();
            budget.record_counted(cx.scratch.charged().saturating_sub(before));
            let spent = budget.used();
            let e = keep_size::named(body, &strips, e, &mut budget, cx.stop);
            let spent = budget.used() - spent;
            cx.scratch.note_charged(spent);
            cx.scratch.note_unreported(spent);
            return Err(e?);
        }
    };
    let mut done = done.say_used_up(body, picked, || {
        cx.stop.check().map_err(|_| LocalError::Stopped)
    })?;
    if !unclear.is_empty() {
        done.report.warnings.extend(unclear);
        done.report.warnings.sort();
    }
    let mut done = no_hanging_foot(body, done, cx)?;
    size_kept(&mut done, (&strips, &stored), cx)?;
    if faces.len() > picked.len() {
        let work = done.report.work;
        let read = ends.none_where_all_stays(body, &done, faces, cx);
        if read.is_err() {
            cx.scratch.note_unreported(work);
        }
        read?;
    }
    let asks: Vec<_> = (0..faces.len()).filter_map(ask).collect();
    let done = say_left_standing(done, body, &asks, cx);
    let done = ends.said(done);
    let work = done.report.work;
    let done = crate::say_part_gone(done, body, &asks, cx)
        .inspect_err(|_| cx.scratch.note_unreported(work))?;
    let work = done.report.work;
    let said = say_runs_on(done, body, &asks, cx);
    if said.is_err() {
        cx.scratch.note_unreported(work);
    }
    said
}

/// Refuses the offset `by` of `faces` with the strips `beside` them where a round beside one of them would be torn, as
/// the offset of the faces alone is refused. It is made as a translation of them all, and that one cuts a round
/// straight.
///
/// # Errors
///
/// [`MoveRefusal::TouchesBlend`]; the budget's end and a stop.
fn no_round_torn(
    body: &Brep,
    (faces, beside): (&[FaceId], Vec<FaceId>),
    by: Motion,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), LocalError> {
    let mut all = BTreeSet::new();
    let mut asks = Vec::with_capacity(faces.len());
    for &f in faces {
        pay(budget, cx.stop)?;
        all.insert(f);
        let goes = body.face(f).map_or(Goes::Somewhere, |f| Goes::of(f, by));
        asks.push((f, goes));
    }
    for f in beside {
        pay(budget, cx.stop)?;
        all.insert(f);
    }
    let torn = torn_by_offset(body, &all, budget, cx)?;
    // (those of an inside corner go along)
    if torn.is_empty() || rounds_go_along(body, &asks, budget, cx)? {
        return Ok(());
    }
    Err(MoveRefusal::TouchesBlend { faces: torn }.into())
}

/// The rounds, on nets too, that the faces `moved` would tear, each put on its offset.
fn torn_by_offset(
    body: &Brep,
    moved: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    let none = BTreeSet::new();
    let torn = touches_blend(body, (moved, &none, &none), (&[], false), budget, cx)?;
    if torn.is_empty() {
        return offset_foot::torn_on_nets(body, moved, budget, cx);
    }
    Ok(torn)
}

/// Refuses a move in which one of `strips` didn't keep its size ([`kept_their_size`]), or one of the `stored`
/// ([`stored_kept_their_size`]); the look is the move's work.
fn size_kept(
    done: &mut Done<Moved>,
    (strips, stored): (&[KeptStrip], &[StoredStrip]),
    cx: &mut Cx<'_>,
) -> Result<(), LocalError> {
    if strips.is_empty() && stored.is_empty() {
        return Ok(());
    }
    let mut budget = cx.budget();
    budget.record(done.report.work);
    let before = budget.used();
    let made = (&done.body, &done.changes);
    let kept = kept_their_size(made, strips, &mut budget, cx.stop)
        .and_then(|()| stored_kept_their_size(made, stored, &mut budget, cx.stop));
    let spent = budget.used() - before;
    cx.scratch.note_charged(spent);
    done.report.work = done.report.work.saturating_add(spent);
    if kept.is_err() {
        cx.scratch.note_unreported(done.report.work);
        return kept;
    }
    owe_reading(done, strips, cx);
    Ok(())
}

/// The move `by` of `faces` with the chamfers `strips` beside them, each put on its own surface ([`KeptStrips`]):
/// no one translation does for them all.
///
/// The faces that close on the way and the planes that land are read first, as for any offset, each face with its own
/// distance; then the space they sweep, or the replacement.
fn moved_beside(
    body: &Brep,
    (faces, strips): (&[FaceId], &[KeptStrip]),
    flat: Option<&keep_size::Flat>,
    (by, at): (Motion, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let since = cx.scratch.unreported();
    let mut budget = cx.budget();
    let made = match flat {
        None => moved_beside_on(body, (faces, strips), (by, at), &mut budget, cx),
        // Made on the planes that its nets are, and put back on the nets.
        Some(flat) => {
            let read = (faces, flat.strips.as_slice());
            moved_beside_on(&flat.nets.body, read, (by, at), &mut budget, cx).and_then(|done| {
                flat.nets.back(done, &mut budget, cx)?.ok_or_else(|| {
                    let faces = faces.to_vec();
                    MoveRefusal::PassesAsNet { faces }.into()
                })
            })
        }
    };
    cx.scratch.take_unreported(since);
    let mut done = match made {
        Ok(done) => done,
        Err(e) => {
            cx.scratch.note_unreported(budget.used());
            return Err(e);
        }
    };
    done.report.work = done.report.work.max(budget.used());
    let all: Vec<FaceId> = faces
        .iter()
        .copied()
        .chain(strips.iter().map(|s| s.face))
        .collect();
    something_left(&done.body, &all)?;
    if matches!(by, Motion::Offset(_)) {
        done.rest_on_poles_of(body, faces.iter().copied());
    }
    Ok(done)
}

fn moved_beside_on(
    body: &Brep,
    (faces, strips): (&[FaceId], &[KeptStrip]),
    (by, at): (Motion, AtPlate),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let asks = level_asks(body, faces, by, &mut Meter::new(budget, cx.stop))?;
    let outs: Option<Vec<_>> = strips
        .iter()
        .map(|s| s.out.map(|out| (s.face, out)))
        .collect();
    let squeezed = match (asks, outs) {
        (Some(mut asks), Some(outs)) => {
            asks.extend(outs);
            step(
                budget,
                cx,
                |cx| crate::passes::squeezed::<Moved>(body, &asks, cx).map_err(pass_error),
                |made| match made {
                    Some(Squeezed::Closed(done) | Squeezed::Landed(done)) => done.report.work,
                    None => 0,
                },
            )?
        }
        _ => None,
    };
    let pre = match squeezed {
        Some(Squeezed::Landed(done)) => return Ok(done),
        Some(Squeezed::Closed(pre)) => Some(pre),
        None => None,
    };
    let on = pre.as_ref().map_or(body, |pre| &pre.body);
    let mut with: Vec<(FaceId, Surface)> = Vec::new();
    for &f in faces {
        pay(budget, cx.stop)?;
        if let Some(face) = on.face(f) {
            with.push((f, moved_surface(on, face.id(), by, budget, cx)?));
        }
    }
    with.extend(
        strips
            .iter()
            .filter(|s| on.face(s.face).is_some())
            .map(|s| (s.face, s.to.clone())),
    );
    let res = cx.doc.resolution();
    let over = on.bounding_box();
    let changed: BTreeSet<FaceId> = with
        .iter()
        .filter(|(f, s)| {
            on.face(*f)
                .map(scx_brep::Face::surface)
                .is_some_and(|old| old != s && !over.is_some_and(|o| same_surface(old, s, &o, res)))
        })
        .map(|(f, _)| *f)
        .collect();
    if changed.is_empty() {
        let same = Done::new(
            on.clone(),
            scx_brep::Changes::default(),
            Report::empty(budget.used()),
        );
        return Ok(pre.map_or_else(|| same.clone(), |pre| pre.then(same.clone())));
    }
    let none = BTreeSet::new();
    let torn = torn_by_offset(on, &changed, budget, cx)?;
    if !torn.is_empty() {
        return Err(MoveRefusal::TouchesBlend { faces: torn }.into());
    }
    let faces: Vec<FaceId> = with.iter().map(|w| w.0).collect();
    let done = step(
        budget,
        cx,
        |cx| {
            let rest = (faces.as_slice(), with, changed);
            met_around(on, rest, (by, None), (Sweep::Asked, &none, at), cx)
        },
        |done| told(done.as_ref()),
    )?
    .ok_or(LocalDefect::Boundary)?;
    Ok(match pre {
        Some(pre) => pre.then(done),
        None => done,
    })
}

/// `done`, the move of `body`, with no foot blend left hanging ([`crate::hanging_foot`]).
///
/// # Errors
///
/// [`MoveUnsupported::HangingFoot`]; a stop and a spent budget.
fn no_hanging_foot<K>(
    body: &Brep,
    mut done: Done<K>,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let mut budget = cx.budget();
    let found = crate::hanging_foot(body, (&done.body, &done.changes), (&mut budget, cx.stop));
    cx.scratch.note_charged(budget.used());
    if let Some(face) = found? {
        return Err(MoveUnsupported::HangingFoot { face }.into());
    }
    done.report = done.report.plus_work(budget.used());
    Ok(done)
}

/// [`move_faces`] for a caller that reads the result's crossings itself (`scx-offset`'s direct
/// edit, which opens or names them, and a round's carrying): a face that passes through another
/// is neither refused nor resolved, unless its swept space says so. The faces used up on the way
/// are stated in the report ([`Report::closed`](scx_brep::op::Report)) and not yet said: the
/// operation made of this step says them of its own operand, once.
///
/// # Errors
///
/// As [`move_faces`], but for [`MoveRefusal::PassesThrough`].
pub fn move_faces_unread(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    moved(body, faces, by, (Sweep::Unread, AtPlate::AsBefore), cx)?
        .ok_or_else(|| LocalDefect::Boundary.into())
}

/// [`move_faces_unread`], each face only moved and the faces beside it met: no space a flat face
/// sweeps is taken from the body or added to it, and no hollow or lump it reaches is put right. For
/// a caller that has read what the face passes and cuts or closes it itself, or whose `body` is not
/// yet a solid, its openings taken off to be made again.
///
/// # Errors
///
/// As [`move_faces_unread`].
pub fn move_faces_alone(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    moved(body, faces, by, (Sweep::Alone, AtPlate::CutIn), cx)?
        .ok_or_else(|| LocalDefect::Boundary.into())
}

/// [`move_faces_unread`] where what the faces pass is known: taken with the space, or nothing but
/// hollows and lumps apart, which are put right after. `None`, before any edit, where the space of
/// one is not made ([`crate::moved_through`]) or a face closes or lands on the way, so that
/// something could be passed whole and go unnamed.
///
/// # Errors
///
/// As [`move_faces_unread`].
pub fn move_faces_through(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    moved(body, faces, by, (Sweep::Known, AtPlate::CutIn), cx)
}

/// What becomes of the space a flat face sweeps through faces it is not beside, and of a face
/// that crosses another where that space is not made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sweep {
    /// Taken where it is made; else a crossing is refused ([`move_faces`]).
    Asked,
    /// Taken where it is made; else a crossing is the caller's ([`move_faces_unread`]).
    Unread,
    /// Taken; one not made ends the move ([`move_faces_through`]).
    Known,
    /// Not read ([`move_faces_alone`]).
    Alone,
}

/// The move with its swept space as `sweep` says: `None` only for [`Sweep::Known`].
/// The faces used up on the way are stated in the report and not yet said. Every public move
/// comes back through here, so a move that leaves nothing is refused here, read off the body it
/// made whatever route made it (row `PF8394`).
fn moved(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    sweep: (Sweep, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    let since = cx.scratch.unreported();
    // The other sweeps are steps of a caller that has read this itself. The whole body moved as one goes past
    // nothing, and no move does either.
    let still = match by {
        Motion::Offset(d) => d.mm() == 0.0,
        Motion::Translate(t) => t == Vec3::ZERO,
        _ => false,
    };
    let look = sweep.0 == Sweep::Asked && !still && faces.len() < body.faces().len();
    let mut budget = cx.budget();
    if look {
        match off_bevels(body, faces, by, sweep, &mut budget, cx) {
            Ok(None) => {}
            Ok(done) => return Ok(done),
            Err(e) => {
                cx.scratch.take_unreported(since);
                cx.scratch.note_unreported(budget.used());
                return Err(e);
            }
        }
    }
    let looked = budget.used();
    let made = cx.metered(&mut budget, |cx| moved_by_route(body, faces, by, sweep, cx));
    if made.is_err() {
        cx.scratch.note_unreported(looked);
    }
    let mut done = made?;
    if let Some(done) = &mut done {
        // What the look for a notched bevel cost is the move's too.
        done.report.work = done.report.work.saturating_add(looked);
    }
    if let Some(done) = &mut done {
        // What was read on the way, and is in no step's report yet, is this move's.
        done.report.work += cx.scratch.take_unreported(since);
        something_left(&done.body, faces)?;
        // a spline face's offset is given as the net fitted to it, which says nothing of its base
        if matches!(by, Motion::Offset(_)) {
            done.rest_on_poles_of(body, faces.iter().copied());
        }
    }
    Ok(done)
}

/// The faces `first` of `faces` moved, and then the others on what that makes
/// ([`crate::notched_bevel::Unbevelled::first`]).
fn after(
    body: &Brep,
    faces: &[FaceId],
    first: &BTreeSet<FaceId>,
    (by, sweep): (Motion, (Sweep, AtPlate)),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let step = |body: &Brep, faces: &[FaceId], budget: &mut Budget, cx: &mut Cx<'_>| {
        let before = budget.used();
        // The move's work is in its report, the scratch's sum has a part of it alone.
        let done = cx.metered(budget, |cx| moved(body, faces, by, sweep, cx))?;
        let work = done.as_ref().map_or(0, |d| d.report.work);
        budget
            .charge(work.saturating_sub(budget.used() - before))
            .map_err(scx_curve::CurveError::Exhausted)?;
        done.ok_or_else(|| -> LocalError {
            MoveRefusal::PassesEnd {
                faces: faces.to_vec(),
            }
            .into()
        })
    };
    if first.is_empty() {
        return step(body, faces, budget, cx);
    }
    crate::notched_bevel::pay(faces.len(), budget, cx)?;
    let (one, rest): (Vec<_>, Vec<_>) = faces.iter().copied().partition(|f| first.contains(f));
    let done = step(body, &one, budget, cx)?;
    let rest = crate::notched_bevel::went(&done.changes, rest, budget, cx)?;
    let rest: Vec<FaceId> = rest.into_iter().map(|(now, _)| now).collect();
    let mut done = if rest.is_empty() {
        done
    } else {
        let next = step(&done.body, &rest, budget, cx)?;
        done.then(next)
    };
    done.report.work = budget.used().max(done.report.work);
    Ok(done)
}

/// The move of an end that passes the roof of a notch in a bevel beside it, made with the bevel's corner
/// filled, and the bevel cut again (row PF11454, [`crate::notched_bevel`]); `None` for any other move.
/// The steps share `budget`, which has paid for the look whatever comes of it.
fn off_bevels(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    sweep: (Sweep, AtPlate),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    let Some(asks) = levels(body, faces, by) else {
        return Ok(None);
    };
    let without = cx.metered(budget, |cx| {
        crate::notched_bevel::without_notched_bevels(body, &asks, true, |_, _| Ok(true), cx)
    })?;
    let without = match without {
        crate::notched_bevel::Notched::No => return Ok(None),
        // The steps of this move have no way past it: level with the notch's floor they ran the bevel on
        // through the block.
        crate::notched_bevel::Notched::Corner => {
            return Err(MoveRefusal::PassesEnd {
                faces: faces.to_vec(),
            }
            .into());
        }
        crate::notched_bevel::Notched::Filled(without) => without,
    };
    let done = after(
        without.body(),
        faces,
        without.first(),
        (by, sweep),
        budget,
        cx,
    );
    // A refusal names faces of a body the caller never saw. What stops this move is the notch's floor.
    let done = match done {
        Err(LocalError::Refused(_)) => {
            return Err(MoveRefusal::PassesEnd {
                faces: faces.to_vec(),
            }
            .into());
        }
        done => done?,
    };
    let mut done = cx.metered(budget, |cx| without.bevelled(body, done, cx))?;
    done.report.work = budget.used().max(done.report.work);
    Ok(Some(done))
}

/// How far each of the flat `faces` goes out of the material by a motion that turns none, mm; `None` for
/// any other motion or face.
fn levels(body: &Brep, faces: &[FaceId], by: Motion) -> Option<Vec<(FaceId, f64)>> {
    faces
        .iter()
        .map(|&f| {
            let (_, out) = crate::notched_bevel::outward(body.face(f)?)?;
            match by {
                Motion::Offset(d) => Some((f, d.mm())),
                Motion::Translate(v) => Some((f, out.dot(v))),
                _ => None,
            }
        })
        .collect()
}

/// [`moved`] by the route its motion and faces choose.
fn moved_by_route(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    sweep: (Sweep, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    if faces.is_empty() {
        return Err(LocalRefusal::NoFaces.into());
    }
    let mut moved: BTreeSet<FaceId> = BTreeSet::new();
    for &f in faces {
        body.face(f).ok_or(LocalRefusal::NoFace(f))?;
        if !moved.insert(f) {
            return Err(ReplaceRefusal::Repeated { face: f }.into());
        }
    }
    let map = match by {
        Motion::Translate(d) => {
            if !d.is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            Some(Affine::translation(d))
        }
        Motion::Rotate { point, axis, angle } => Some(
            Affine::rotation(point, axis.as_vec(), angle)
                .map_err(|_| LocalError::from(MoveRefusal::NotFinite))?,
        ),
        Motion::TurnThenShift {
            point,
            axis,
            angle,
            shift,
        } => {
            if !shift.is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            let turn = Affine::rotation(point, axis.as_vec(), angle)
                .map_err(|_| LocalError::from(MoveRefusal::NotFinite))?;
            let map = Affine::translation(shift) * turn;
            if !map.is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            Some(map)
        }
        Motion::Offset(d) => {
            if !d.mm().is_finite() {
                return Err(MoveRefusal::NotFinite.into());
            }
            None
        }
    };
    // The rounds in the inside corners of a flat face moved straight go with it (row PF11620). A step
    // of another operation has taken its rounds off or named them all.
    let straight = by.translation();
    // No round is left behind by the whole body moved as one, nor by no move.
    let whole = moved.len() == body.faces().len();
    let asked = |t: &Vec3| sweep.0 == Sweep::Asked && !whole && *t != Vec3::ZERO;
    let offset = match by {
        Motion::Offset(d) if sweep.0 == Sweep::Asked && !whole && d.mm() != 0.0 => Some(d),
        _ => None,
    };
    let straight = straight.filter(asked);
    if straight.is_none() && offset.is_none() {
        return by_passes(body, faces, (by, map), sweep, cx);
    }
    // The reading and the move share one budget: its work is told once, on either way out.
    let since = cx.scratch.unreported();
    let mut budget = cx.budget();
    let way = match (straight, offset) {
        (Some(t), _) => Ok(Some(t)),
        (None, Some(d)) => offset_foot::one_way(body, &moved, d, &mut budget, cx),
        (None, None) => Ok(None),
    };
    let mut made = way.and_then(|way| match way {
        Some(t) => with_rounds(body, (faces, &moved), t, (by, map), &mut budget, cx),
        None => step(
            &mut budget,
            cx,
            |cx| by_passes(body, faces, (by, map), sweep, cx),
            |done| told(done.as_ref()),
        ),
    });
    cx.scratch.take_unreported(since);
    if let Ok(Some(done)) = &mut made {
        done.report.work = budget.used();
    } else {
        cx.scratch.note_unreported(budget.used());
    }
    made
}

/// A move straight on: no tilt, so what is said of a plate has no part in it.
const PUSHED: (Sweep, AtPlate) = (Sweep::Asked, AtPlate::CutIn);

/// The move by `t`, on `budget`, of `faces` and of the rounds in their inside corners, if any.
fn with_rounds(
    body: &Brep,
    (faces, moved): (&[FaceId], &BTreeSet<FaceId>),
    t: Vec3,
    (by, map): (Motion, Option<Affine>),
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    if let Some(done) = s_foot::s_foot(body, moved, t, budget, cx)? {
        return Ok(Some(done));
    }
    match foot::foot(body, moved, t, budget, cx)? {
        // (an offset beside a round is that translation: [`offset_foot`])
        Some(foot) => {
            let rigid = match map {
                Some(map) => (by, map),
                None => (Motion::Translate(t), Affine::translation(t)),
            };
            with_foot(body, faces, (rigid.0, Some(rigid.1)), &foot, budget, cx).map(Some)
        }
        None => step(
            budget,
            cx,
            |cx| by_passes(body, faces, (by, map), PUSHED, cx),
            |done| told(done.as_ref()),
        ),
    }
}

/// The work `done` reports.
fn told(done: Option<&Done<Moved>>) -> u64 {
    done.map_or(0, |done| done.report.work)
}

/// The move `by` of `faces` with the rounds of `foot`.
///
/// What the faces pass on the way is asked first, the rounds left where they are: a face that closes or
/// lands on the way can take its rounds with it, and the body is then the same whichever way they
/// went. A pocket's floor that goes out through the far side leaves a through hole and what is left of
/// its rounds, as before ([`foot::are_floors`]). Where else the faces pass something that does not go with
/// them, the round would have to be made again, which is refused by name.
///
/// A body with nets is moved as its planes and cylinders, as one whose faces pass others is
/// ([`swept`]): two loops that cross on a net are not seen. With promotion off ([`Cx::promotes`]) that
/// is for its answer alone, and the nets are moved. A move that takes its rounds with it, or goes out through
/// the far side, is made of the body given whatever the setting, as one without a round is.
fn with_foot(
    body: &Brep,
    faces: &[FaceId],
    (by, map): (Motion, Option<Affine>),
    foot: &foot::Foot,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let own = body;
    let body = foot.read.as_ref().unwrap_or(own);
    let torn = || {
        LocalError::from(MoveRefusal::TouchesBlend {
            faces: foot.rounds.iter().copied().collect(),
        })
    };
    let passed = |budget: &mut Budget, cx: &mut Cx<'_>, gone: &[FaceId]| {
        let done = step(
            budget,
            cx,
            |cx| by_passes(own, faces, (by, map), PUSHED, cx),
            |done| told(done.as_ref()),
        )?
        .ok_or_else(torn)?;
        let kept = (done.changes.faces).kept_index(|_| pay(budget, cx.stop))?;
        for &f in gone {
            pay(budget, cx.stop)?;
            if kept.of(f).next().is_some() {
                return Err(torn());
            }
        }
        Ok(done)
    };
    let asks = level_asks(body, faces, by, &mut Meter::new(budget, cx.stop))?;
    if let Some(asks) = asks {
        let squeezed = step(
            budget,
            cx,
            |cx| crate::passes::squeezed::<Moved>(body, &asks, cx).map_err(pass_error),
            |made| match made {
                Some(Squeezed::Closed(done) | Squeezed::Landed(done)) => done.report.work,
                None => 0,
            },
        )?;
        if squeezed.is_some() {
            let rounds: Vec<FaceId> = foot.rounds.iter().copied().collect();
            return passed(budget, cx, &rounds);
        }
    }
    let mut with = Vec::with_capacity(faces.len());
    if let Some(map) = &map {
        for &f in faces {
            pay(budget, cx.stop)?;
            let face = body.face(f).ok_or_else(|| absent(f.into()))?;
            with.push((f, face.surface().transformed(map)?.0));
        }
    }
    let swept = step(
        budget,
        cx,
        |cx| {
            let mut search = Search::new(cx.budget());
            swept(body, &with, by, map.as_ref(), &mut search, cx)
        },
        |swept| match swept {
            Swept::Made(done) => done.report.work,
            Swept::Clear | Swept::Unread => 0,
        },
    )?;
    if let Swept::Made(done) = swept {
        let kept = (done.changes.faces).kept_index(|_| pay(budget, cx.stop))?;
        let mut through = true;
        for &f in faces {
            pay(budget, cx.stop)?;
            through = through && kept.of(f).next().is_none();
        }
        if through && foot::are_floors(body, faces, budget, cx)? {
            return if foot.read.is_some() {
                passed(budget, cx, faces)
            } else {
                Ok(*done)
            };
        }
        let Some(slid) = &foot.slid else {
            return Err(torn());
        };
        // Only what goes with the faces may stand in their way: a corner's patch, or the next
        // wall's round, which they meet at a point.
        let moved: BTreeSet<FaceId> = faces.iter().copied().collect();
        for f in body.faces().map(scx_brep::Face::id) {
            pay(budget, cx.stop)?;
            let along = moved.contains(&f) || foot.rounds.contains(&f) || slid.still.contains(&f);
            if !along && kept.of(f).count() != 1 {
                return Err(torn());
            }
        }
    }
    let slid = foot.slid.as_ref().ok_or_else(torn)?;
    let all: Vec<FaceId> = faces.iter().chain(&foot.rounds).copied().collect();
    let by = (
        Motion::Translate(slid.by),
        Some(Affine::translation(slid.by)),
    );
    let how = (PUSHED.0, &slid.still, PUSHED.1);
    // perf: the move is made twice on a body with nets where they are to stay nets.
    let twice = foot.read.is_some() && !cx.promotes();
    let mut made = |body: &Brep| {
        step(
            budget,
            cx,
            |cx| moved_as_given(body, &all, by, how, cx),
            |done| told(done.as_ref()),
        )?
        .ok_or_else(torn)
    };
    let done = made(body)?;
    if twice { made(own) } else { Ok(done) }
}

/// The move of `faces`, those that close on the way and the planes that land read first.
fn by_passes(
    body: &Brep,
    faces: &[FaceId],
    (by, map): (Motion, Option<Affine>),
    sweep: (Sweep, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    // The faces that close on the way and the planes that land are read first, as the offset
    // reads them (row PF3485, [`crate::passes`]): a move and an offset of the same planes by
    // the same distance make the same body. Chosen from the motion and the faces, up front.
    // One grant for all of it, counted however it ends.
    let mut read = cx.budget();
    let asks = level_asks(body, faces, by, &mut Meter::new(&mut read, cx.stop));
    let squeezed = match asks {
        Ok(Some(asks)) => {
            crate::passes::squeezed_on::<Moved>(body, &asks, &mut read, cx).map_err(pass_error)
        }
        Ok(None) => Ok(None),
        Err(e) => Err(e),
    };
    cx.scratch.note_unreported(read.used());
    if let Some(squeezed) = squeezed? {
        match squeezed {
            _ if sweep.0 == Sweep::Known => return Ok(None),
            Squeezed::Landed(done) => return Ok(Some(done)),
            Squeezed::Closed(pre) => {
                // The planes that landed are gone; the rest move on, on the body the passes
                // leave.
                let rest: Vec<FaceId> = faces
                    .iter()
                    .copied()
                    .filter(|&f| pre.body.face(f).is_some())
                    .collect();
                if rest.is_empty() {
                    return Ok(Some(pre));
                }
                let done = moved_as_given(
                    &pre.body,
                    &rest,
                    (by, map),
                    (sweep.0, &BTreeSet::new(), sweep.1),
                    cx,
                )?;
                return Ok(done.map(|done| pre.then(done)));
            }
        }
    }
    moved_as_given(
        body,
        faces,
        (by, map),
        (sweep.0, &BTreeSet::new(), sweep.1),
        cx,
    )
}

/// [`MoveRefusal::NoSolid`] naming `faces` where `made` has no face left.
pub(crate) fn something_left(made: &Brep, faces: &[FaceId]) -> Result<(), MoveRefusal> {
    if made.faces().next().is_some() {
        return Ok(());
    }
    let faces: BTreeSet<FaceId> = faces.iter().copied().collect();
    Err(MoveRefusal::NoSolid {
        faces: faces.into_iter().collect(),
    })
}

/// The asks the passes read for a move ([`crate::passes::squeezed`]): an offset moves every
/// face by its distance along its outward normal, as `scx-offset` asks; a translation moves
/// a plane face onto its plane offset by the translation's part along its outward normal,
/// the same plane, so a translation of plane faces is read as that offset. `None` for a
/// rotation, or a translation of a face that is no plane, nor a flat net, or has no material side: those are
/// met as given. What a net's read costs is paid on `meter`.
fn level_asks(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    meter: &mut Meter<'_>,
) -> Result<Option<Vec<(FaceId, Length)>>, LocalError> {
    match by {
        Motion::Offset(d) => Ok(Some(faces.iter().map(|&f| (f, d)).collect())),
        Motion::Translate(t) => {
            let mut asks = Vec::with_capacity(faces.len());
            for &f in faces {
                let face = body.face(f).ok_or(LocalRefusal::NoFace(f))?;
                let out = match face.surface() {
                    Surface::Plane(p) => out_side(body, f)?.map(|out| p.frame().z().as_vec() * out),
                    Surface::Nurbs(_) => {
                        let zone = body.resolution().zone().mm();
                        let spend = |n| meter.spend(usize::try_from(n).unwrap_or(usize::MAX));
                        crate::loops::flat_face_by(face, zone, spend)?.map(|(_, out)| out)
                    }
                    _ => None,
                };
                let Some(out) = out else {
                    return Ok(None);
                };
                asks.push((f, Length::from_mm(out.dot(t))));
            }
            Ok(Some(asks))
        }
        Motion::Rotate { .. } | Motion::TurnThenShift { .. } => Ok(None),
    }
}

/// A pass's error as a move's: a gap that does not close is
/// [`ReplaceRefusal::GapDoesNotClose`] naming the faces, as the replacement names the faces
/// whose gap it cannot close; a record that did not finish the body
/// [`LocalDefect::Finish`]; the deletion's own error as it is.
fn pass_error(e: PassError) -> LocalError {
    match e {
        PassError::DoesNotClose { faces, closes } => ReplaceRefusal::GapDoesNotClose {
            faces,
            cause: GapCause::FaceCloses { face: closes },
        }
        .into(),
        PassError::Finish(cause) => LocalDefect::Finish(cause).into(),
        PassError::Local(e) => e,
        PassError::Stopped => LocalError::Stopped,
    }
}

/// [`crate::swept::read_through`] of a move, its flat nets read as the planes they are: the sweep
/// reads heights over planes, and a flat net moved past another face is no less wrong for being
/// one, or for standing between walls that are nets. The body is read as a Boolean writes its
/// result, and flat nets of any structure as planes ([`NetsRead`]: only a net proved to be the surface
/// over its whole domain, every id kept) and that goes into the Booleans: on the nets themselves
/// they give the same solid, but the walls' ids go. So each face of the result is on what a
/// Boolean would leave it on; a straight edge between two faces read is a line too, where a Boolean
/// leaves it a net curve.
///
/// With promotion off ([`Cx::promotes`]) the body is swept as it stands where its space can be made
/// so. Else the reading is swept, and its nets are put back. Where they do not go back the move, which
/// passes other faces, is refused ([`MoveRefusal::PassesAsNet`]).
///
/// perf: that reading, only where a moved face or one beside it is a net.
fn swept(
    body: &Brep,
    with: &[(FaceId, Surface)],
    by: Motion,
    map: Option<&Affine>,
    search: &mut Search,
    cx: &mut Cx<'_>,
) -> Result<Swept<Moved>, LocalError> {
    // A side of the space is put on the face beside it, and closes only on a surface with no end.
    let net = |f: &FaceId| {
        body.face(*f)
            .is_some_and(|x| matches!(x.surface(), Surface::Nurbs(_)))
    };
    let beside = with
        .iter()
        .filter_map(|(f, _)| body.face(*f))
        .flat_map(|x| x.uses().collect::<Vec<_>>())
        .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>());
    if !with.iter().map(|w| w.0).chain(beside).any(|f| net(&f)) {
        return crate::swept::read_through(body, with, Apart::Left, search, cx);
    }
    if !cx.promotes() {
        let done = crate::swept::read_through(body, with, Apart::Left, search, cx)?;
        if !matches!(done, Swept::Unread) {
            return Ok(done);
        }
    }
    let before = search.budget.used();
    let read = NetsRead::of(body, &mut search.budget, cx);
    cx.scratch.note_unreported(search.budget.used() - before);
    let Some(nets) = read? else {
        // No net of it is another surface: it is swept as it stands, or not at all.
        return if cx.promotes() {
            crate::swept::read_through(body, with, Apart::Left, search, cx)
        } else {
            Ok(Swept::Unread)
        };
    };
    let read = &nets.body;
    let mut onto = Vec::with_capacity(with.len());
    for (f, to) in with {
        let Some(Surface::Plane(p)) = read.face(*f).map(scx_brep::Face::surface) else {
            return Ok(Swept::Unread);
        };
        // each has its own place: a strip doesn't go as far along its normal as the face beside it
        if let Surface::Plane(_) = to {
            onto.push((*f, to.clone()));
            continue;
        }
        let by = match (map, by) {
            (Some(a), _) => *a,
            (None, Motion::Offset(d)) => {
                let out = out_side(read, *f)?.ok_or(MoveRefusal::NoMaterialSide { face: *f })?;
                Affine::translation(p.frame().z().as_vec() * (out * d.mm()))
            }
            (None, _) => return Err(MoveRefusal::NotFinite.into()),
        };
        onto.push((*f, Surface::Plane(*p).transformed(&by)?.0));
    }
    search.forget();
    let made = match crate::swept::read_through(read, &onto, Apart::LeftOfNets, search, cx)? {
        Swept::Made(done) => *done,
        other => return Ok(other),
    };
    let before = search.budget.used();
    let back = nets.back(made, &mut search.budget, cx);
    cx.scratch.note_unreported(search.budget.used() - before);
    let done = back?.ok_or_else(|| MoveRefusal::PassesAsNet {
        faces: with.iter().map(|w| w.0).collect(),
    })?;
    Ok(Swept::Made(Box::new(done)))
}

/// The move of the flat faces of `ends`, which go past the ends of faces beside them, with each stopped there: the
/// body with the spaces they sweep added or cut, each reaching as far as the planes beside its face do. One way for
/// every kind of body and every call, so that none decides the shape. `None` where a space is not made, and for a face
/// with a round in its inside corner: the space would leave the round behind (row PF11879).
///
/// # Errors
///
/// As [`moved_through`](crate::moved_through), [`MoveRefusal::PassesAsNet`].
pub(crate) fn stopped_at_ends(
    body: &Brep,
    ends: &EndsPassed,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    let mut search = Search::stopping(cx.budget(), ends.beside().clone());
    let since = cx.scratch.unreported();
    let made = stopped_within(body, ends, &mut search, cx)?;
    Ok(made.map(|mut done| {
        let more = cx.scratch.take_unreported(since);
        done.report.work = done.report.work.saturating_add(more);
        done
    }))
}

fn stopped_within(
    body: &Brep,
    ends: &EndsPassed,
    search: &mut Search,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    let onto = |body: &Brep,
                stop: &scx_num::budget::Stop|
     -> Result<Option<Vec<(FaceId, Surface)>>, LocalError> {
        let mut with = Vec::with_capacity(ends.asks().len());
        for (f, goes) in ends.asks() {
            stop.check().map_err(|_| LocalError::Stopped)?;
            let Some(to) = body.face(*f).and_then(|x| goes.onto(body, x)) else {
                return Ok(None);
            };
            with.push((*f, to));
        }
        Ok(Some(with))
    };
    let made = |done| match done {
        Swept::Made(done) => Some(*done),
        Swept::Clear | Swept::Unread => None,
    };
    let before = search.budget.used();
    let rounds = rounds_go_along(body, ends.asks(), &mut search.budget, cx);
    cx.scratch.note_unreported(search.budget.used() - before);
    if rounds? {
        return Ok(None);
    }
    let net = |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Nurbs(_));
    let before = search.budget.used();
    let looked = Meter::new(&mut search.budget, cx.stop).spend(body.face_slots());
    cx.scratch.note_unreported(search.budget.used() - before);
    looked?;
    let nets = if body.faces().any(net) {
        let before = search.budget.used();
        let read = NetsRead::of(body, &mut search.budget, cx);
        cx.scratch.note_unreported(search.budget.used() - before);
        read?
    } else {
        None
    };
    let read = nets.as_ref().map_or(body, |n| &n.body);
    let Some(with) = onto(read, cx.stop)? else {
        return Ok(None);
    };
    let done = crate::swept::read_through(read, &with, Apart::Counted, search, cx)?;
    let Some(done) = made(done) else {
        return Ok(None);
    };
    let Some(nets) = &nets else {
        return Ok(Some(done));
    };
    let before = search.budget.used();
    let back = nets.back(done, &mut search.budget, cx);
    cx.scratch.note_unreported(search.budget.used() - before);
    let done = back?.ok_or_else(|| MoveRefusal::PassesAsNet {
        faces: with.iter().map(|w| w.0).collect(),
    })?;
    Ok(Some(done))
}

/// Whether a flat face of `asks` has a round in an inside corner that would have to go with it ([`foot::foot`]).
fn rounds_go_along(
    body: &Brep,
    asks: &[(FaceId, Goes)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, LocalError> {
    pay(budget, cx.stop)?;
    for (f, goes) in asks {
        pay(budget, cx.stop)?;
        let Some(face) = body.face(*f) else { continue };
        let Some((at, out, _)) = Meter::new(budget, cx.stop).flat(face)? else {
            continue;
        };
        let Some((to, _)) = goes.plane((at, out)) else {
            continue;
        };
        let by = out * (to - at).dot(out);
        if foot::foot(body, &BTreeSet::from([*f]), by, budget, cx)?.is_some() {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`move_faces`] on `faces` as given, after the passes: each face's moved surface given to
/// the replacement, `map` the rigid motion's, `None` for an offset. `still` are the faces the map
/// leaves in place beside the rounds it takes along ([`foot`]). `None` where `sweep` ends the move.
fn moved_as_given(
    body: &Brep,
    faces: &[FaceId],
    (by, map): (Motion, Option<Affine>),
    (sweep, still, at): (Sweep, &BTreeSet<FaceId>, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    let mut budget = cx.budget();
    let mut with: Vec<(FaceId, Surface)> = Vec::with_capacity(faces.len());
    for &f in faces {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        let surface = match (&map, by) {
            (Some(a), _) => face.surface().transformed(a)?.0,
            (None, Motion::Offset(d)) => offset_surface(body, f, d, &mut budget, cx)?,
            (None, _) => return Err(MoveRefusal::NotFinite.into()),
        };
        with.push((f, surface));
    }
    // A face moved onto its own surface (equal, or by a rigid motion the same surface, its
    // frame slid or turned in it) is no change; only the others can tear a blend. A motion
    // that changes no face's surface leaves the body as it was (the pin's `transform_face` on
    // an invariant support).
    let over = body.bounding_box();
    let res = cx.doc.resolution();
    let changed: BTreeSet<FaceId> = with
        .iter()
        .filter(|(f, s)| {
            body.face(*f)
                .map(scx_brep::Face::surface)
                .is_some_and(|old| {
                    // A step of one resolution counts (#2653), and less does not, by the translation
                    // itself. A turn is judged by where the two surfaces are stored.
                    old != s
                        && by.steps_off(old, res).unwrap_or_else(|| {
                            map.is_none() || !over.is_some_and(|o| same_surface(old, s, &o, res))
                        })
                })
        })
        .map(|(f, _)| *f)
        .collect();
    if changed.is_empty() {
        return Ok(Some(Done::new(
            body.clone(),
            scx_brep::Changes::default(),
            Report::empty(budget.used()),
        )));
    }
    let rigid = map.is_some();
    let mut torn = touches_blend(
        body,
        (&changed, still, &BTreeSet::new()),
        (&with, rigid),
        &mut budget,
        cx,
    )?;
    // perf: a net beside an offset face is read as the round it is (#3891), and the whole body with it
    if torn.is_empty() && !rigid && sweep == Sweep::Asked {
        torn = offset_foot::torn_on_nets(body, &changed, &mut budget, cx)?;
    }
    if !torn.is_empty() {
        return Err(MoveRefusal::TouchesBlend { faces: torn }.into());
    }
    let rest = (faces, with, changed);
    // A turn has no common distance for the passes to read, but an end of a prism that reaches
    // the other end is told from the plane asked for alone.
    let before = budget.used();
    let mut stopping = None;
    let turns = matches!(by, Motion::Rotate { .. } | Motion::TurnThenShift { .. });
    if turns
        && sweep == Sweep::Asked
        && let Some(done) = closing_end(body, &rest.1, cx, &mut budget)?
    {
        return Ok(Some(done));
    }
    // So is a block's top that reaches the plate, whether or not the caller reads crossings.
    if turns && matches!(sweep, Sweep::Asked | Sweep::Unread) {
        let carried = budget.used();
        match tilted(body, &rest.1, (Tilt::Turn, at), cx, &mut budget) {
            Ok(Tilted::Made(done)) => {
                cx.scratch.note_charged(before);
                return Ok(Some(*done));
            }
            Ok(Tilted::Stopping(face)) => stopping = Some(face),
            Ok(Tilted::Plain) => {}
            Err(e) => {
                cx.scratch.note_charged(before);
                cx.scratch.note_unreported(carried);
                return Err(e);
            }
        }
    }
    let how = (sweep, still, at);
    let read = budget.used() - before;
    if read == 0 {
        return stop_named(met_around(body, rest, (by, map), how, cx), stopping);
    }
    // What the reading cost comes off the next method's budget and goes into its report.
    let mut made = cx.metered(&mut budget, |cx| {
        stop_named(met_around(body, rest, (by, map), how, cx), stopping)
    });
    if let Ok(Some(done)) = &mut made {
        done.report.work = done.report.work.saturating_add(read);
    } else {
        cx.scratch.note_unreported(read);
    }
    made
}

/// The surface of the face `f` of `body` once it has moved by `by`.
///
/// # Errors
///
/// A motion that is not finite, an offset that isn't made, the budget's end and a stop.
pub fn moved_surface(
    body: &Brep,
    f: FaceId,
    by: Motion,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Surface, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    match (by.rigid(), by) {
        (Some(map), _) => Ok(face.surface().transformed(&map)?.0),
        (None, Motion::Offset(d)) => offset_surface(body, f, d, budget, cx),
        (None, _) => Err(MoveRefusal::NotFinite.into()),
    }
}

/// The surface of the face `f` offset by `d` out of the material.
fn offset_surface(
    body: &Brep,
    f: FaceId,
    d: Length,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Surface, LocalError> {
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    let out = out_side(body, f)?.ok_or(MoveRefusal::NoMaterialSide { face: f })?;
    if !face.surface().is_analytic() {
        let aim = cx.doc.resolution().approx().mm();
        let by = Length::from_mm(out * d.mm());
        // A procedural revolution (a revolved Bezier, conic or spline profile) is
        // offset as the revolution of its offset meridian, as `scx-offset` takes it
        // (the pin's face is a NURBS net its offset reads as a revolution,
        // `derive_revolution`); every other procedural and NURBS face by PK2's
        // definition over its box (row PF2964).
        let s = if face.surface().offsets_as_revolution() {
            revolved_offset(face.surface(), f, by, aim, budget, cx.stop)?
        } else {
            nurbs_offset(face.surface(), f, by, aim, budget, cx.stop)?
        };
        return Ok(s);
    }
    let over = unit_box().ok_or_else(|| LocalError::from(LocalDefect::NoBox))?;
    Ok(face
        .surface()
        .offset(Length::from_mm(out * d.mm()), over, 0.0, budget, cx.stop)
        .map_err(|e| offset_cause(e, f))?
        .0)
}

/// [`moved_as_given`] of the faces `changed` among `faces`, whose new surfaces are `with`: the
/// space they sweep, or the replacement.
fn met_around(
    body: &Brep,
    (faces, with, changed): (&[FaceId], Vec<(FaceId, Surface)>, BTreeSet<FaceId>),
    (by, map): (Motion, Option<Affine>),
    (sweep, still, at): (Sweep, &BTreeSet<FaceId>, AtPlate),
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    let moved: BTreeSet<FaceId> = faces.iter().copied().collect();
    let rigid = map.is_some();
    // Flat faces that pass other faces on the way (a pocket's floor through the underside, or
    // past a bore) take the space they sweep instead (#36456, [`crate::swept`]).
    let since = cx.scratch.unreported();
    // A face that slides in its own plane sweeps nothing.
    let sweeps: Vec<(FaceId, Surface)> = with
        .iter()
        .filter(|w| changed.contains(&w.0))
        .cloned()
        .collect();
    // One grant for the search round the moved faces: the walls passed, the nets read, the spaces.
    let mut search = Search::new(cx.budget());
    if sweep != Sweep::Alone {
        let clear = search.none_left_behind(body, &sweeps, cx.stop);
        cx.scratch.note_unreported(search.budget.used());
        clear?;
    }
    // The whole body moved as one stands to itself as it did.
    let clear = sweep == Sweep::Alone
        || rigid && with.len() == body.faces().len()
        || match swept(body, &sweeps, by, map.as_ref(), &mut search, cx)? {
            // A turn asked to stop at the plate takes nothing out of a face it passes.
            Swept::Made(done) if at == AtPlate::Stop => {
                let before = search.budget.used();
                cx.trace.event(Event::Phase("swept.feet"));
                let mut meter = Meter::new(&mut search.budget, cx.stop);
                // Nor does one that only used up a wall of the block, down to its foot.
                let past = match tilts(body, &sweeps, &mut meter) {
                    Ok(true) => crate::swept::past_the_plate(body, &done.body, &sweeps, &mut meter),
                    told => told.map(|_| None),
                };
                (cx.scratch).note_unreported(search.budget.used().saturating_sub(before));
                if matches!(past, Ok(None)) {
                    return Ok(Some(*done));
                }
                // No report carries the space that is not taken.
                cx.scratch.note_unreported(done.report.work);
                let face = past?.ok_or(LocalDefect::Boundary)?;
                return Err(MoveUnsupported::StopAtPlate { face }.into());
            }
            Swept::Made(mut done) => {
                // Such a turn was refused before there was a choice, and is told as `tilted` tells its own.
                if at == AtPlate::AsBefore
                    && matches!(by, Motion::Rotate { .. } | Motion::TurnThenShift { .. })
                {
                    let before = search.budget.used();
                    cx.trace.event(Event::Phase("swept.feet"));
                    let mut meter = Meter::new(&mut search.budget, cx.stop);
                    let cuts =
                        crate::swept::cuts_inside_feet(body, &done.body, &sweeps, &mut meter);
                    (cx.scratch).note_unreported(search.budget.used().saturating_sub(before));
                    if cuts.is_err() {
                        // No report carries the space made.
                        cx.scratch.note_unreported(done.report.work);
                    }
                    let cuts = cuts?;
                    if !cuts.is_empty() {
                        let warnings = &mut done.report.warnings;
                        warnings.extend(cuts.into_iter().map(|(face, plate)| Warning {
                            entity: Entity::Face(face),
                            kind: WarningKind::CutIntoPlate { plate },
                        }));
                        warnings.sort();
                    }
                }
                return Ok(Some(*done));
            }
            Swept::Clear => true,
            Swept::Unread if sweep == Sweep::Known => return Ok(None),
            Swept::Unread => false,
        };
    let faces: Vec<FaceId> = changed.iter().copied().collect();
    // What the reading cost is the plain move's to report.
    let read = cx.scratch.take_unreported(since);
    // perf: a turn of all parallel ends can carry each shared wall once.
    // A shift after the turn is already in the target plane origins.
    let turn = matches!(by, Motion::Rotate { .. } | Motion::TurnThenShift { .. });
    if with.len() >= 2 && changed.len() == with.len() && turn {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        let plan = ends::plan(body, &with, cx);
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        if let Some(plan) = plan {
            let mut done = plan.apply(body, cx)?;
            done.report.work += read;
            return settled(body, &faces, done, sweep, clear, cx).map(Some);
        }
    }
    // A rigid motion carries the edges and vertices between the faces it moves (LO3s).
    let carry = map.map(|map| Carry {
        map,
        faces: moved,
        still: still.clone(),
        promotes: cx.promotes(),
    });
    let mut done = match read_beside(body, &with, cx)? {
        Some(nets) => {
            let done = replace_carrying(&nets.body, &with, carry, cx)?;
            nets.back(|_| false, done, cx)?
        }
        None => replace_carrying(body, &with, carry, cx)?,
    };
    done.report.work += read;
    // The replacement already read this body's records in Done::new.
    // A clean report has exactly the work the move returns. For any
    // other report rebuild the move's own warnings as before.
    let done = if done.report.is_clean() {
        done.kind()
    } else {
        Done::new(done.body, done.changes, Report::empty(done.report.work))
    };
    settled(body, &faces, done, sweep, clear, cx).map(Some)
}

/// Whether one of the planes `with` leans against the face it is given to: no push does. One unit
/// for each, and the points of a net.
pub(crate) fn tilts(
    body: &Brep,
    with: &[(FaceId, Surface)],
    meter: &mut Meter<'_>,
) -> Result<bool, LocalError> {
    let zone = body.resolution().zone().mm();
    let mut pay = |n: u64| meter.spend(usize::try_from(n).unwrap_or(usize::MAX));
    for (f, to) in with {
        pay(1)?;
        let from = match body.face(*f) {
            Some(f) => crate::loops::flat_face_by(f, zone, &mut pay)?,
            None => None,
        };
        let leans = match (from, plane_by(to, zone, &mut pay)?) {
            (Some((_, a)), Some((_, b))) => a.cross(b).length() > 1e-12,
            _ => true,
        };
        if leans {
            return Ok(true);
        }
    }
    Ok(false)
}

/// `body` with the procedural faces beside the faces of `with`, none of them moved itself, put on
/// their nets ([`crate::read_nets`], row `PF8753`), as an offset reads them; `None` where there is
/// none. A blend is not read: its definition holds it to its supports
/// ([`MoveRefusal::TouchesBlend`] where the move would tear it).
fn read_beside(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &Cx<'_>,
) -> Result<Option<Read>, LocalError> {
    let moved: BTreeSet<FaceId> = with.iter().map(|w| w.0).collect();
    let mut beside = BTreeSet::new();
    for face in moved.iter().filter_map(|&f| body.face(f)) {
        for u in face.uses() {
            beside.extend(u.edge().fins().map(|x| x.face));
        }
    }
    let blend = |f: FaceId| {
        matches!(body.face(f).map(scx_brep::Face::surface), Some(Surface::Procedural(p))
            if matches!(p.definition(), Definition::Blend(_)))
    };
    let picks = beside
        .into_iter()
        .filter(|f| !moved.contains(f) && !blend(*f))
        .map(|face| Pick {
            face,
            estimated: false,
        });
    crate::read_nets::read(body, picks, cx).map_err(|c| LocalDefect::Finish(c).into())
}

/// The plain move `done` of `body` put right: a boss it cut open is whole again (PF8548), the
/// hollows and lumps the faces passed or cut go with the space they swept (PF7269), and a crossing is asked for where the way is not `clear`.
/// A face moved alone is left as it is: its caller cuts what it reaches, and a hollow put right
/// here too would be opened twice.
fn settled(
    body: &Brep,
    faces: &[FaceId],
    done: Done<Moved>,
    sweep: Sweep,
    clear: bool,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, LocalError> {
    let done = crate::cut_open::without_cut_open(body, faces, done, cx)?;
    let done = crate::web_tip::without_web_tips(body, done, cx)?;
    if sweep == Sweep::Alone {
        return Ok(done);
    }
    let done = crate::engulfed::without_engulfed(body, done, cx)?;
    if clear || sweep != Sweep::Asked {
        Ok(done)
    } else {
        asked(body, done, cx)
    }
}

/// `done`, the plain move of `body`, asked whether a face it changed crosses another (row
/// PF7238): the replacement looks at no face but those beside the moved ones. A crossing refuses,
/// and starts no other way of making the move: the swept spaces are chosen before it
/// ([`crate::swept`]). A pair the search does not settle is no crossing and no proof of none: the
/// body stands, owing [`Owed::EditPairs`].
///
/// perf: the pairs of the changed faces are searched, where the swept space did not say that the
/// way is clear: curved faces, and flat ones beside one another.
fn asked(body: &Brep, mut done: Done<Moved>, cx: &mut Cx<'_>) -> Result<Done<Moved>, LocalError> {
    let since = scx_check::pairs_since(&done.body, body);
    let pairs: BTreeSet<(FaceId, FaceId)> = since.into_iter().collect();
    let found = match scx_check::faces_cross_of(&done.body, &pairs, cx) {
        Ok(found) => found,
        Err(CheckError::Cancelled) => return Err(LocalError::Stopped),
        // Not asked to the end: owed as a pair left open is.
        Err(_) => return Ok(crate::engulfed::owed(done, cx)),
    };
    let crossing = found.list.iter().find_map(|f| match f {
        Finding::FacesCross { a, b, .. } => Some([*a, *b]),
        _ => None,
    });
    let Some(faces) = crossing else {
        done.report.work += found.spent.work;
        let open = found.undecided.iter().any(|u| {
            matches!(
                u,
                Undecided::FacesCross { .. }
                    | Undecided::SsiRefused { .. }
                    | Undecided::FacesTangent { .. }
            )
        });
        return Ok(if open {
            crate::engulfed::owed(done, cx)
        } else {
            done
        });
    };
    Err(MoveRefusal::PassesThrough { faces }.into())
}

/// The share of a NURBS face's uv width its offset is made past each side of the face: the
/// reach of the neighbours' sections past the face's edges.
const MARGIN: f64 = 0.25;

/// A NURBS face's offset by `d` along its surface's own normal (`LO4n`): PK2's
/// `Definition::Offset` over the surface's uv box grown by [`MARGIN`] each side, and the net of that definition as the
/// face's surface once proved within `aim` of the definition.
fn nurbs_offset(
    s: &Surface,
    face: FaceId,
    d: Length,
    aim: f64,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Surface, LocalError> {
    use scx_surface::OffsetProof;
    let (base, over) = continued(s, face)?;
    let (made, _) = base
        .offset(d, over, aim, budget, stop)
        .map_err(|e| nurbs_offset_cause(e, face, budget.limit()))?;
    let Surface::Procedural(p) = &made else {
        return Ok(made);
    };
    let Definition::Offset(o) = p.definition() else {
        return Err(MoveUnsupported::OffsetFit { face }.into());
    };
    match o.proof() {
        OffsetProof::Certified if o.bound() <= aim => {}
        _ => return Err(MoveUnsupported::OffsetUnproven { face }.into()),
    }
    Ok(Surface::Nurbs(std::sync::Arc::clone(o.shared_net())))
}

/// A procedural revolution's offset by `d` along its own normal: the revolution of its offset
/// meridian over the whole surface, fitted and proved within `aim` ([`Surface::offset`]'s
/// revolution route, the one `scx-offset` takes; row PF2964), after the revolution is
/// continued along its generator as a NURBS face is ([`continued`]): an offset toward the
/// axis moves the meridian's ends off the end faces, and the continued meridian still meets
/// them.
fn revolved_offset(
    s: &Surface,
    face: FaceId,
    d: Length,
    aim: f64,
    budget: &mut Budget,
    stop: &scx_num::budget::Stop,
) -> Result<Surface, LocalError> {
    // The route reads the whole (continued) surface; the box is not read.
    let (base, over) = continued(s, face)?;
    match base.offset(d, over, aim, budget, stop) {
        // The replacement traces NURBS faces, not procedural ones: the revolution's net (its
        // exact rational image, its control data rounded once, within `bound` of it), as the
        // pin's face is that net, where the bound is within `aim`.
        Ok((Surface::Procedural(p), _)) if p.bound() <= aim => {
            Ok(Surface::Nurbs(std::sync::Arc::clone(p.shared_net())))
        }
        Err(OffsetError::Revolved(
            RevolvedError::Fold { radius, .. } | RevolvedError::Collapses { radius },
        )) => Err(MoveRefusal::OffsetFolds { face, radius }.into()),
        Ok((Surface::Procedural(_), _))
        | Err(OffsetError::Revolved(
            RevolvedError::Undecided { .. } | RevolvedError::NotWithin { .. },
        )) => Err(MoveUnsupported::OffsetUnproven { face }.into()),
        Ok((made, _)) => Ok(made),
        Err(e) => Err(nurbs_offset_cause(e, face, budget.limit())),
    }
}

/// `s` continued by [`MARGIN`] of its uv width past each side that is not periodic (LO1,
/// where it continues), and the box it is continued over; `s` and its own box where the
/// continuation is refused. The offset is then made over that box: the traced sections of
/// the new surface and its neighbours lie inside one smooth piece, not along the knot lines
/// a later continuation would put on the old edges, and an offset that moves the surface's
/// edges inward still reaches its neighbours.
fn continued(s: &Surface, face: FaceId) -> Result<(Surface, Extent2d), LocalError> {
    use scx_num::domain::ParamDomain;
    use scx_surface::extend;
    let dom = s.domain();
    // A net closed in a direction runs over one period of it, from its cut.
    let whole = |d: ParamDomain| match d {
        ParamDomain::Bounded(e) => Some(e),
        ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
        _ => None,
    };
    let (Some(u), Some(v)) = (whole(dom.u), whole(dom.v)) else {
        return Err(MoveUnsupported::NurbsOffset { face }.into());
    };
    let margin = |d: ParamDomain, e: Extent1d| match d {
        ParamDomain::Periodic { .. } => 0.0,
        _ => MARGIN * e.length(),
    };
    let (w, h) = (margin(dom.u, u), margin(dom.v, v));
    let own = Extent2d::from_intervals(u, v);
    let to = own.expanded_vec(Vec2::new(w, h));
    let (base, over) = match to.and_then(|to| extend(s, to).ok().map(|x| (x.surface, to))) {
        Some(x) => x,
        None => (s.clone(), own),
    };
    Ok((base, over))
}

/// Why `face` has no offset. The stop, and the caller's budget of `limit` spent, are told as such; a fit past its
/// aim and a check past its own halvings have the kind [`ErrorKind::Exhausted`] too, and are the move's cause.
fn nurbs_offset_cause(e: OffsetError, face: FaceId, limit: u64) -> LocalError {
    match e {
        OffsetError::NotFinite { .. } => MoveRefusal::NotFinite.into(),
        OffsetError::Overflow => MoveRefusal::OffsetOverflow { face }.into(),
        OffsetError::Definition(ProceduralError::SelfIntersecting { radius, .. }) => {
            MoveRefusal::OffsetFolds { face, radius }.into()
        }
        OffsetError::Definition(ProceduralError::Fit(ApproximateError::Exhausted(_)))
        | OffsetError::Revolved(RevolvedError::Exhausted)
        | OffsetError::Screwed(ScrewedError::Exhausted) => {
            SurfaceError::Exhausted(Exhausted { limit }).into()
        }
        e if e.kind() == ErrorKind::Cancelled => LocalError::Stopped,
        _ => MoveUnsupported::OffsetFit { face }.into(),
    }
}

/// A box of uv the analytic offsets do not read.
fn unit_box() -> Option<Extent2d> {
    Some(Extent2d::from_intervals(
        Extent1d::new(0.0, 1.0)?,
        Extent1d::new(0.0, 1.0)?,
    ))
}

fn offset_cause(e: OffsetError, face: FaceId) -> LocalError {
    match e {
        OffsetError::NotFinite { .. } => MoveRefusal::NotFinite.into(),
        OffsetError::Collapses { at, .. } => MoveRefusal::OffsetCollapses { face, at }.into(),
        OffsetError::Spindle { .. } => MoveUnsupported::SpindleOffset { face }.into(),
        OffsetError::Overflow => MoveRefusal::OffsetOverflow { face }.into(),
        e => LocalDefect::Offset(e).into(),
    }
}

/// The blends torn by moving `moved`: across each edge between a face of `moved` and a face
/// outside it, a round read by its stored definition whose support is the face across, and
/// the curved analytic faces of the edges proved tangent. Those of `flat` are nets known to be planes, and
/// count as analytic.
fn touches_blend(
    body: &Brep,
    (moved, still, flat): (&BTreeSet<FaceId>, &BTreeSet<FaceId>, &BTreeSet<FaceId>),
    (with, rigid): (&[(FaceId, Surface)], bool),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<FaceId>, LocalError> {
    let tol = cx.doc.resolution().zone().mm();
    let mut edges: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in moved {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        edges.extend(face.uses().map(|u| u.record().edge));
    }
    let mut torn: BTreeSet<FaceId> = BTreeSet::new();
    for e in edges {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let fins: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
        let [a, b] = fins[..] else { continue };
        if moved.contains(&a) == moved.contains(&b) || still.contains(&a) || still.contains(&b) {
            continue;
        }
        let (Some(sa), Some(sb)) = (body.face(a), body.face(b)) else {
            continue;
        };
        // A round by its stored definition (BL19's first route): the edge is a rail when the
        // face across is one of its supports. No proof runs.
        let rail = |x: FaceId, y: FaceId| stored_supports(body, x).is_some_and(|s| s.contains(&y));
        let (ra, rb) = (rail(a, b), rail(b, a));
        if ra || rb {
            torn.extend([(a, ra), (b, rb)].into_iter().filter(|x| x.1).map(|x| x.0));
            continue;
        }
        let curved = |s: &Surface| s.is_analytic() && !matches!(s, Surface::Plane(_));
        let (ca, cb) = (curved(sa.surface()), curved(sb.surface()));
        let known = |f: FaceId, s: &Surface| s.is_analytic() || flat.contains(&f);
        if !(ca || cb) || !known(a, sa.surface()) || !known(b, sb.surface()) {
            continue;
        }
        match tangent_all_along(body, e, TANGENT_ANGLE, budget, cx.stop) {
            Ok(Tangency::NotTangent { .. }) => {}
            Ok(_) => {
                // A plane moved rigidly beside a cylinder round: decided up front (PF1430).
                let (m, r) = if moved.contains(&a) { (a, b) } else { (b, a) };
                let new = with.iter().find(|x| x.0 == m).map(|x| &x.1);
                let at = edge_ends(&edge);
                let met = match (rigid, new, at) {
                    (true, Some(new), Some(at)) => {
                        body.face(m).zip(body.face(r)).and_then(|(fm, fr)| {
                            beside_round(fm.surface(), new, fr.surface(), at, tol)
                        })
                    }
                    _ => None,
                };
                match met {
                    Some(Beside::Section | Beside::Step) => {}
                    Some(Beside::Loose { gap }) => {
                        return Err(MoveRefusal::LooseTangentEdge { edge: e, gap }.into());
                    }
                    None => {
                        torn.extend([(a, ca), (b, cb)].into_iter().filter(|x| x.1).map(|x| x.0));
                    }
                }
            }
            Err(BodyqError::Cancelled) => return Err(LocalError::Stopped),
            Err(BodyqError::Exhausted { .. }) => {
                return Err(MoveUnsupported::TangencyUndecided { edge: e }.into());
            }
            Err(other) => return Err(LocalDefect::Tangency(other).into()),
        }
    }
    Ok(torn.into_iter().collect())
}

/// The ends of a straight edge's curve, or `None` for another edge.
fn edge_ends(edge: &scx_brep::Edge<'_>) -> Option<[Point3; 2]> {
    match &edge.geometry().shape {
        scx_brep::EdgeShape::Curve {
            curve: scx_curve::Curve::Line(l),
            interval,
        } => Some([l.point(interval.min()), l.point(interval.max())]),
        _ => None,
    }
}

/// How a plane moved rigidly beside a cylinder round meets it again ([`beside_round`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Beside {
    /// The moved plane cuts the cylinder: the edge is a section.
    Section,
    /// The moved plane is parallel to the old one and clear of the cylinder on the old side:
    /// a step wall closes the gap.
    Step,
    /// The moved plane is clear of the cylinder but turned: nothing closes the gap.
    Loose {
        /// The farther of the edge's ends from the moved plane, mm.
        gap: f64,
    },
}

/// How the plane `old`, moved rigidly to `new`, meets again the cylinder `round` it was
/// tangent to along the straight edge `at` (module docs, PF1430). `None` where this is not that
/// case: a surface that is not a plane or not a cylinder, an edge off the cylinder's ruling's
/// direction, a moved plane not parallel to the axis or past it to the other side, or one
/// tangent to the cylinder again (within `tol`, the document's zone).
pub(crate) fn beside_round(
    old: &Surface,
    new: &Surface,
    round: &Surface,
    at: [Point3; 2],
    tol: f64,
) -> Option<Beside> {
    let (Surface::Plane(op), Surface::Plane(np), Surface::Cylinder(c)) = (old, new, round) else {
        return None;
    };
    let z = *c.frame().z();
    let run = at[1] - at[0];
    let len = run.length();
    if len <= tol || z.cross(run).length() > tol {
        return None;
    }
    let (n0, p0) = (*op.frame().z(), op.frame().origin());
    let (n, p) = (*np.frame().z(), np.frame().origin());
    // Parallel to the axis over the edge's length.
    if n.dot(z).abs() * len > tol {
        return None;
    }
    let o = c.frame().origin();
    let r = c.radius().mm();
    let (side0, side) = ((o - p0).dot(n0), (o - p).dot(n));
    if side0 * side <= 0.0 {
        return None;
    }
    let d = side.abs();
    if d < r - tol {
        return Some(Beside::Section);
    }
    if d <= r + tol {
        return None;
    }
    let off = |q: Point3| (q - p).dot(n).abs();
    let gap = off(at[0]).max(off(at[1]));
    // Parallel to where it was over the edge and the radius.
    if n.cross(n0).length() * len.max(r) <= tol {
        Some(Beside::Step)
    } else {
        Some(Beside::Loose { gap })
    }
}

impl scx_brep::Located for MoveRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NoMaterialSide { face }
            | Self::OffsetCollapses { face, .. }
            | Self::OffsetFolds { face, .. }
            | Self::OffsetOverflow { face } => face.loci(),
            Self::TouchesBlend { faces }
            | Self::Separates { faces }
            | Self::NoSolid { faces }
            | Self::Touches { faces }
            | Self::SweepsOverlap { faces }
            | Self::PassesEnd { faces }
            | Self::PastRim { faces, .. }
            | Self::PassesAsNet { faces } => faces.loci(),
            Self::PassesThrough { faces } => faces.to_vec().loci(),
            Self::WebOver { walls, face } => {
                let mut loci = walls.loci();
                loci.extend(face.loci());
                loci
            }
            Self::LooseTangentEdge { edge, .. } => edge.loci(),
            Self::ChamferSize {
                strip,
                between: [a, b],
            } => vec![*strip, *a, *b].loci(),
            Self::PastFold {
                face,
                edge,
                beside,
                past,
                ..
            } => {
                let mut loci = edge.loci();
                loci.extend(vec![*face, *beside, *past].loci());
                loci
            }
            Self::NotFinite => Vec::new(),
        }
    }
}

impl scx_brep::Located for MoveUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NurbsOffset { face }
            | Self::OffsetFit { face }
            | Self::OffsetUnproven { face }
            | Self::ClipSection { face }
            | Self::StopAtPlate { face }
            | Self::HangingFoot { face }
            | Self::ClipBudget { face }
            | Self::SpindleOffset { face } => face.loci(),
            Self::CarryExhausted => Vec::new(),
            Self::TangencyUndecided { edge } => edge.loci(),
        }
    }
}
