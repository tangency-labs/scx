// Written for solidcorex. Apache-2.0.
//! [`remove_faces`]: faces taken away with the gap left open (research 78 LO2; the pin's
//! `remove_faces` over `p5::remove_faces_notified`, `A/surfaces.rs:2355`, and its
//! `DeleteFace` with region nesting, `brep::p3::delete_face` and the batch
//! `delete_faces_batch`).
//!
//! **What is built.** One draft of the input body, with no copy ([`remove_faces`](scx_brep::Draft::remove_faces), which
//! the stitch of a sheet onto a solid shares, row PF7385):
//!
//! 1. the named faces go, with their fins ([`Draft::remove_face`](scx_brep::Draft::remove_face));
//! 2. an edge only the named faces used goes, unless [`remove_faces_keeping`] was asked to
//!    keep it as a wire edge, and so does a vertex only such edges ended at;
//! 3. the regions on the two sides of each named face become one region, as the pin's
//!    `DeleteFace` merges them: the outside where it is one of them, else the lowest; it is
//!    solid when both were. So a solid opened to the outside joins the outside and its faces
//!    left become sheet faces, while a wall between two solid cells goes and the two cells
//!    become one solid;
//! 4. each shell splits into its connected pieces (faces that share an edge or a vertex,
//!    the two sides of a face in one region, wires and lone vertices at their vertices), and
//!    the shells of regions merged are joined where a face between them went.
//!
//! **The open edges** are the edges that bounded a named face and a face left: exactly the
//! named faces' boundary with the rest. Each is now used by the faces left alone on one side.
//!
//! **What is kept.** Every face left keeps its surface, loops, edges and pcurves; only the
//! shells of its two sides may change, and each piece keeps the lowest shell it was in that no
//! other piece took, so a shell that is still what it was is not rewritten. A solid that no
//! named face bounded is left as it is, and so are the body's wires and lone vertices.
//!
//! **Difference from the pin: one void.** Two void regions that a face left parts are made
//! one too, so the face becomes a sheet face: a cavity whose solid was opened to the outside
//! is a closed sheet in the outside, not a void region in the outside, as the pin leaves it.
//! The space is the same; one void region is the form this crate's sheets take. A region is
//! merged whole: a region with two outer shells (a build gives each lump its own region) is
//! one region on both.
//!
//! **Why not heal.** The gap is left open on purpose; closing it is `delete_faces` (LO5).

use std::borrow::Cow;
use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done, Outcome, Report};
use scx_brep::{Brep, Changes, EdgeId, FaceId, Voids};

use crate::error::{LocalDefect, LocalError, LocalRefusal};

/// A local operation has no items to skip: it finishes whole or fails.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoItems {}

impl scx_brep::op::NoSkips for NoItems {
    fn never<T>(self) -> T {
        match self {}
    }
}

/// The body with faces taken away, and the edges left open.
#[derive(Debug, Clone)]
pub struct Removal {
    /// The body, what changed and the work done.
    pub done: Done<NoItems>,
    /// The open edges, ascending: the edges that bounded both a removed face and a face left.
    pub open: Vec<EdgeId>,
}

impl Outcome for Removal {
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

/// `body` less `faces`, built in `body.edit()`: [`remove_faces_keeping`] with no wire kept.
///
/// # Errors
///
/// Those of [`remove_faces_keeping`].
pub fn remove_faces(body: &Brep, faces: &[FaceId], cx: &mut Cx<'_>) -> Result<Removal, LocalError> {
    remove_faces_keeping(body, faces, &[], cx)
}

/// `body` less `faces` (module docs), the edges of `wires` that only the removed faces used
/// kept as wire edges; built in `body.edit()`.
///
/// `faces` and `wires` may list an id twice and in any order. The result is the same for
/// every order. An edge of `wires` that a face left still uses stays as it is.
///
/// # Errors
///
/// - [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
///   `cx.doc`'s, [`LocalRefusal::NoFaces`] for none, [`LocalRefusal::NoFace`] for an id the
///   body does not hold, [`LocalRefusal::EveryFace`] when nothing would be left and
///   [`LocalRefusal::NoEdge`] for a wire the body does not hold.
/// - A [`LocalDefect`] when the body does not finish, or an id table is full.
pub fn remove_faces_keeping(
    body: &Brep,
    faces: &[FaceId],
    wires: &[EdgeId],
    cx: &mut Cx<'_>,
) -> Result<Removal, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalError::Refused(LocalRefusal::OtherDocument));
    }
    if faces.is_empty() {
        return Err(LocalError::Refused(LocalRefusal::NoFaces));
    }
    let mut removed = BTreeSet::new();
    for &f in faces {
        if body.face(f).is_none() {
            return Err(LocalError::Refused(LocalRefusal::NoFace(f)));
        }
        removed.insert(f);
    }
    if removed.len() == body.faces().len() {
        return Err(LocalError::Refused(LocalRefusal::EveryFace));
    }
    let mut keep = BTreeSet::new();
    for &e in wires {
        if body.edge(e).is_none() {
            return Err(LocalError::Refused(LocalRefusal::NoEdge(e)));
        }
        keep.insert(e);
    }
    let mut draft = body.edit();
    let open = draft.remove_faces(&removed, &keep, &BTreeSet::new(), Voids::Joined)?;
    let (out, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::Defect(LocalDefect::Finish(u.cause)))?;
    Ok(Removal {
        done: Done::new(out, changes, Report::empty(0)),
        open,
    })
}
