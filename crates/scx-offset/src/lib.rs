// Written for solidcorex. Apache-2.0.
//! solidcorex layer 11: offset faces, shell and thicken (research 80, tasks OF1-OF7).
//!
//! Built so far (OF2): the offset surface of each face, a distance per face, by kind
//! ([`offset_surfaces`], [`offset_surface`]): the closed forms of the analytic kinds (80
//! `OF2a`), a blend's offset as a blend where the identity holds (80 `OF1`), and the
//! procedural [`Definition::Offset`](scx_surface::Definition::Offset) (77 `PK2`) for every
//! other surface, other blends included. A collapse is a typed refusal
//! ([`OffsetSurfaceError::Collapses`], naming the [`Part`]). The executive that joins the
//! offset faces (`OF3a`'s `offset_faces` with its `Join`; `OF4`'s [`Join::Round`], the extended
//! join rounded by `scx_blend` where the offsets part) builds on this step, and `OF5` builds
//! the shell, the thicken and the sheet offset on the executive ([`shell`], [`thicken`],
//! [`offset_sheet`]), a wall that does not fit being [`OffsetError::WallTooThin`].
//!
//! The `OF7` fronts: [`offset_sheets`], the faces of a body copied out at a distance and
//! stitched where they meet (the pin's `offset_surface`), and [`certified_offset_net`], the
//! B-spline net that stands in for an offset surface within a tolerance.

// The sampled boundary (scx-num `cert::Owing`): a must-use answer is not dropped by `let _ =`.
#![warn(clippy::let_underscore_must_use)]

mod apex;
mod blends;
mod by_shell;
mod closes;
mod consumed;
mod draft;
mod drop;
mod error;
mod extinct;
mod faces;
mod features;
mod holes;
mod join;
mod lens;
mod margin;
mod meets;
mod moved_round;
mod net;
mod open_lens;
mod outline;
mod overhang;
mod passed;
mod passes;
mod planar;
mod reach;
mod read_nets;
mod regions;
mod revolved;
mod round;
mod seams;
mod sheets;
mod shell;
mod smooth;
mod spline_rim;
mod standing;
mod stations;
mod strip;
mod surface;
mod sweep;
mod terms;
mod thick_section;
mod thicken;
mod thin;

pub use draft::draft_faces;
pub use error::{
    BlendWhy, JoinWhy, NetWhy, OffsetDefect, OffsetError, OffsetFacesError, OffsetSurfaceError,
    OffsetUnsupported, Part, SheetWhy, ShellWhy, WallContact,
};
pub use faces::{FaceOffset, offset_surfaces};
pub use join::{Join, Offset, offset_faces};
pub use net::{OffsetNet, OffsetNetError, certified_offset_net};
pub use outline::{OutlineTouch, outline_touch};
pub use sheets::{
    DefectCause, EdgeImage, OffsetSheets, OffsetSheetsError, Rail, SheetFace, offset_sheets,
};
pub use shell::{Shelled, offset_sheet, shell};
pub use surface::{Route, SurfaceOffset, offset_surface};
pub use thicken::{Thicken, Thickened, thicken};
