// Written for solidcorex. Apache-2.0.
//! Stitching sheets into one body (74 §4.3, ST1 to ST3).
//!
//! [`stitch`] gathers finished sheets into one body: sheet 0 edited in place, every other
//! sheet copied in, and the vertices of different sheets that lie within coincidence
//! identified as one vertex, by 04's merged-points row as its step-4 amendment rules (each
//! sheet's own clearance refused per operand; a chain anchored to its sheet's vertices).
//! Before that, each sheet's own pass (the 12-06 PF1467 ruling, the pin's `StitchFaces`
//! within one face) makes its own vertices within coincidence of each other one vertex, and
//! its own coincident open edges with the same ends one seam its faces use twice.
//!
//! The edge stage then cuts each edge at the other sheets' vertices within coincidence of
//! its inside, and joins each pair of edges of two sheets with the same ends whose
//! certified symmetric Hausdorff distance is within coincidence (both directed gaps from
//! `scx_surface`, SU6). A pair no budget share decides, or an edge with two possible
//! partners, is left open in [`StitchReport::left`] ([`Left`]), never guessed. A join or cut
//! that is proved but cannot be made yet answers [`StitchUnsupported::Edges`] with its
//! [`EdgePending`].
//!
//! For [`Want::Solid`] the stitched sheets are then oriented (ST3): each closed, connected
//! set of faces is labelled by parity across its edges, its material side read from MA4's
//! certified volume sign, and closed sheets inside others made cavities by point
//! classification (its ray certified against NURBS faces too, research 77 RY2/RY3 and 88 PT400;
//! a procedural face with no net within the zone is still refused). An open edge is refused
//! ([`StitchRefusal::NotSolid`]), or unsupported when the edge stage left it undecided.
//! A sheet joined to the edges a solid's faces already share closes off a space with them (row
//! `PF6547`, the pin's `close_onto_shared_edges`): for `Want::Solid` and `Want::Closed` the
//! space becomes material and the faces left inside go ([`StitchReport::inside`]).
//! A result left as sheets has each connected set of its faces turned to face one way, as
//! the pin's stitch orients what it sews (row `PF3566`), and sheets that run on smoothly into
//! each other across an edge of three or more face as the first given (row `PF7242`).
//! Where the joins would close a one-sided ring, a band with half a turn in it, a caller may ask
//! for the joint to stay open or for the ring to be named ([`OneSided`], issue 4480).
//! Everything is deterministic: the same sheets give the same bits, and the merged points
//! and kept curves do not depend on the sheets' order.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod alongside;
mod edges;
mod error;
mod merge;
mod orient;
mod own;
mod points;
mod preview;
mod rebase;
mod report;
mod runs_on;
mod single;
mod sliver;
mod stitch;
mod touch;

pub use alongside::{Run, alongside};
pub use error::{
    EdgePending, NestingPending, SignPending, SolidFault, StitchDefect, StitchError, StitchRefusal,
    StitchUnsupported,
};
pub use merge::{
    Covered, MergeLeft, MergeReport, Merged, NotOneLine, NotOneSurface, join_lines, merge_faces,
};
pub use preview::{RebasePreview, rebase_preview};
pub use rebase::{PastResolution, RebaseReport, Rebased, rebase};
pub use report::{
    Identified, Joined, Left, NoItems, OneSided, Split, StitchReport, Stitched, Want, Wanted,
};
pub use single::{Sewn, gather, open_edges, sew, sew_within};
pub use stitch::{Seam, ends_off, stitch, stitch_along, stitch_within};
pub use touch::{Touching, join_touching};
