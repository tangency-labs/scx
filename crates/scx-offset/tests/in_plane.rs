// Written for solidcorex. Apache-2.0.
//! The moves of faces with the chamfers beside them left in their planes, as the plain functions made them before row
//! `PF13486`: for tests of how such a chamfer grows, shrinks and is used up. What a chamfer does that keeps its size is
//! in `moved_chamfer_size`.

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::{Motion, Moved, MovedChamfers};
use scx_num::units::Length;
use scx_offset::{Join, Offset, OffsetError};

pub use scx_offset::direct::*;

const PLANE: MovedChamfers = MovedChamfers::KeepPlane;

pub fn move_faces(
    body: &Brep,
    faces: &[FaceId],
    by: Motion,
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    move_faces_with(body, faces, by, PLANE, cx)
}

pub fn offset_faces(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    scx_offset::offset_faces_with(body, asks, join, PLANE, cx)
}

/// The local move.
pub mod local {
    use super::{Brep, Cx, Done, FaceId, Motion, Moved, PLANE};

    pub fn move_faces(
        body: &Brep,
        faces: &[FaceId],
        by: Motion,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Moved>, scx_local::LocalError> {
        scx_local::move_faces_with(body, faces, by, PLANE, cx)
    }
}

/// A prepared move whose chamfers stay in their planes.
pub struct Prepared<'a>(scx_offset::direct::Prepared<'a>);

impl<'a> core::ops::Deref for Prepared<'a> {
    type Target = scx_offset::direct::Prepared<'a>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl Prepared<'_> {
    pub fn apply(&self, by: Motion, cx: &mut Cx<'_>) -> Result<Done<Moved>, OffsetError> {
        self.0.apply_with(by, PLANE, cx)
    }
}

pub fn prepare<'a>(
    body: &'a Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Prepared<'a>, OffsetError> {
    scx_offset::direct::prepare(body, faces, cx).map(Prepared)
}
