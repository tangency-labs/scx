// Written for solidcorex. Apache-2.0.
//! Cutting a sheet back: faces removed with the edges and vertices only they used.

use scx_brep::{Brep, Document, FaceId};

use super::error::SheetBlendError;
use crate::error::{Defect, MakeError};

/// `body` without the faces `gone`, nor the edges no other face uses, nor the vertices left
/// on no edge.
pub(super) fn keep_faces(
    body: &Brep,
    gone: &[FaceId],
    doc: Document,
) -> Result<Brep, SheetBlendError> {
    match body.without_faces(gone, &doc) {
        Ok(b) => Ok(b),
        Err(un) => Err(SheetBlendError::Make(MakeError::Defect(Defect::Finish(
            un.cause,
        )))),
    }
}
