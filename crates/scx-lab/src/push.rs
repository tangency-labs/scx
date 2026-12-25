// Written for solidcorex. Apache-2.0.
//! Faces pushed along their outward normals (PF7643): `push(body, face, d)`, a direct move
//! ([`scx_offset::direct::move_faces`], the pin's `transform_face`), and
//! `offset_faces(body, face, d)`, a face offset ([`scx_offset::offset_faces`], the pin's
//! `offset_faces`). A positive `d` is out of the material, a negative one into it.

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId};
use scx_local::{Motion, Moved};
use scx_num::units::Length;
use scx_offset::OffsetError;

use crate::case::Pick;

/// Which of a kernel's two operations moves the faces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Way {
    /// The direct move, evaluated on the body as given.
    Push,
    /// The face offset.
    Offset,
}

impl Way {
    /// The function a script writes.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Push => "push",
            Self::Offset => "offset_faces",
        }
    }
}

/// Faces of a shape moved along their outward normals.
#[derive(Debug, Clone, PartialEq)]
pub struct Pushed {
    /// The shape.
    pub body: usize,
    /// Its faces that move, by origin: every face each pick takes, one at least.
    pub faces: Vec<Pick>,
    /// How far, out of the material.
    pub by: f64,
    /// By which operation.
    pub way: Way,
}

/// `faces` of `body` moved as `p` says.
///
/// # Errors
///
/// The operation's own.
pub fn build(
    p: &Pushed,
    body: &Brep,
    faces: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Moved>, OffsetError> {
    let by = Length::from_mm(p.by);
    match p.way {
        Way::Push => scx_offset::direct::move_faces(body, faces, Motion::Offset(by), cx),
        Way::Offset => {
            let asks: Vec<(FaceId, Length)> = faces.iter().map(|&f| (f, by)).collect();
            scx_offset::offset_faces(body, &asks, scx_offset::Join::Extend, cx).map(Done::kind)
        }
    }
}
