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

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod abuts;
mod apex;
mod bend_holes;
mod between;
mod blends;
mod bosses;
mod breakthrough;
mod by_shell;
mod capped;
mod caps;
mod closed;
mod closes;
mod coincident;
mod consumed;
mod convex_round;
pub mod direct;
mod draft;
mod drop;
mod edges_meet;
mod error;
mod extinct;
mod faces;
mod features;
mod gone;
mod holes;
mod join;
mod landing;
mod law_end;
mod law_wall;
mod ledge;
mod lens;
mod margin;
mod meeting;
mod meets;
mod mid_surface;
mod moved_round;
mod net;
mod open_lens;
mod outline;
mod overhang;
mod parted_bars;
mod passed;
mod passes;
mod past_opening;
mod pieces;
mod pinch;
mod planar;
mod pockets;
mod polygons;
mod reach;
mod read_nets;
mod regions;
mod revolved;
mod ring_step;
mod room;
mod round;
mod round_end;
mod round_left;
mod rounded_seam;
mod run_on_tip;
mod run_out;
mod runs_back;
mod sampled;
mod seams;
mod shared_edge;
mod sharpen;
mod sheets;
mod shell;
mod shells_meet;
mod skins;
mod smooth;
mod smooth_opening;
mod spline_rim;
mod spline_seams;
mod standing;
mod stations;
mod straddle;
mod strip;
mod surface;
mod sweep;
mod terms;
mod thick_section;
mod thick_tip;
mod thicken;
mod thin;
mod thread_bands;
mod thread_separator;
mod tip;
pub mod under;
mod uneven_bend;
mod unsplit;
mod used_up;

pub use draft::{draft_faces, draft_faces_with};
pub use error::{
    BlendWhy, HoleWhy, JoinWhy, KindWhy, NetWhy, OffsetDefect, OffsetError, OffsetFacesError,
    OffsetSurfaceError, OffsetUnsupported, Part, SharedWhy, SheetWhy, ShellWhy, TopologyCause,
    WallContact, WallLimit,
};
pub use faces::{FaceOffset, offset_surfaces};
/// The offset gate's reading of a recorded contact (t2 1221zzQD), for the rig's recorded
/// controls only.
#[doc(hidden)]
pub use join::contact_kept;
pub use join::{Join, Offset, offset_faces, offset_faces_with};
pub use mid_surface::{MidSurface, MidSurfaceError, mid_surface};
pub use net::{OffsetNet, OffsetNetError, certified_offset_net};
pub use outline::{OutlineTouch, outline_touch};
pub use scx_local::{MoveOptions, PastEnd};
pub use sheets::{
    DefectCause, EdgeImage, NotJoined, OffsetSheets, OffsetSheetsError, Rail, SheetCorners,
    SheetFace, offset_sheets, offset_sheets_with,
};
pub use shell::{Shelled, offset_sheet, shell};
pub use surface::{Route, SurfaceOffset, offset_surface};
pub use thicken::{Thicken, Thickened, thicken};
pub use under::{NoCroppedSlab, SlabUnderError, slab_under};
