// Written for solidcorex. Apache-2.0.
//! The offset's reading of the faces that close on the way and the planes that land
//! ([`scx_local::passes`], rows `PF875`, `PF3448`, `PF3486`; read below the offset so a move and
//! an offset of the same faces read the same events, row PF3485), with the outcome as the
//! offset's: a gap that does not close is [`OffsetUnsupported::TopologyChanges`].

use scx_brep::FaceId;
use scx_brep::op::{Cx, Done};
use scx_local::GapCause;
use scx_local::passes::PassError;
use scx_num::units::Length;

use crate::error::{OffsetDefect, OffsetError, OffsetUnsupported, TopologyCause};
use crate::join::Offset;

pub(crate) use scx_local::passes::closes;

/// What [`squeezed`] made of the move ([`scx_local::passes::Squeezed`]).
pub(crate) type Squeezed = scx_local::passes::Squeezed<Offset>;

/// [`scx_local::passes::squeezed`] with its errors as the offset's ([`offset_error`]).
pub(crate) fn squeezed(
    body: &scx_brep::Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Squeezed>, OffsetError> {
    scx_local::passes::squeezed(body, asks, cx).map_err(offset_error)
}

/// [`scx_local::passes::deleted_before_gate`] with its errors as the offset's ([`offset_error`]): the
/// offset goes on with the body, and [`crate::join::gate_moved`] reads the loops of what comes out.
pub(crate) fn deleted(
    body: &scx_brep::Brep,
    faces: &[FaceId],
    moved: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    scx_local::passes::deleted_before_gate(body, faces, moved, cx).map_err(offset_error)
}

/// [`scx_local::passes::deleted`] with its errors as the offset's ([`offset_error`]): the flats beside the
/// gap are read at once.
pub(crate) fn deleted_for_good(
    body: &scx_brep::Brep,
    faces: &[FaceId],
    moved: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    scx_local::passes::deleted(body, faces, moved, cx).map_err(offset_error)
}

/// A pass's error as the offset's: a gap that does not close is
/// [`OffsetUnsupported::TopologyChanges`] naming the faces, a record that did not finish the
/// body [`OffsetDefect::Finish`], the deletion's own error [`OffsetError::Local`].
fn offset_error(e: PassError) -> OffsetError {
    match e {
        PassError::DoesNotClose { faces, closes } => {
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
                faces,
                cause: Some(TopologyCause::Gap(GapCause::FaceCloses { face: closes })),
            })
        }
        PassError::Finish(cause) => OffsetError::Defect(OffsetDefect::Finish(cause)),
        PassError::Stopped => OffsetError::Stopped,
        PassError::Local(e) => OffsetError::Local(e),
    }
}
