// Written for solidcorex. Apache-2.0.
//! Certified repair of bodies (research 75, tasks RP1-RP8): [`heal`] with items per defect,
//! [`sew`] within a gap, [`patch_holes`], [`rebuild_analytic`], and [`repair`]'s list of
//! steps; none needing Booleans.
//!
//! - [`heal`] does each [`Item`] only when every edit it makes is certified within the
//!   accuracies the body records, so the result is valid by construction and no accuracy
//!   grows. RP1 builds the short-edge [`Cluster`]: vertices within coincidence joined by
//!   edges, merged at one point, on lines and planes exactly. RP2 re-ends NURBS edges by
//!   their end control points and cuts their [`EmptyPieces`], certified on the check's gaps.
//!   RP3 builds the [`Sliver`]: a face of two edges within coincidence, collapsed onto one
//!   of them, and the sliver a cluster leaves, collapsed with it.
//! - [`sew`] makes one of each pair of open edges within a gap, over `scx-stitch` (RP5): the
//!   kept edge's accuracy is the certified gap, recorded; a pair past it is
//!   [`SewCause::TooFar`].
//! - [`patch_holes`] fills each loop of open edges (RP6): a plane face where the loop is
//!   certified on one plane, otherwise MK11's patch, joined in place; each join to
//!   the neighbours is a [`Join`] whose tangency is proved G1 or recorded `Unproven`.
//!   [`patch_on_face`] closes one picked loop by a cap on another body's face, its surface
//!   kept as it is (KC-19).
//! - [`hold_gaps`] gives each edge off its face, or with a use off it, the accuracy that
//!   covers its certified gap within a caller's limit (the pin's `heal::bad_gaps`): an
//!   accuracy it measurably has, recorded as [`sew`]'s is; [`heal`] still grows none.
//! - [`heal_cusps`] mends each edge whose NURBS curve fails the radius test by an exact
//!   trim, reparametrization or split, certified on the check's questions (PF2083, the
//!   pin's `heal::curve_cusps`).
//! - [`repair`] runs [`Step`]s in order and composes their changes: the app's Repair Part (RP8).
//! - Items are in order and an [`OnItemFailure`] says what a failing one does (01 §5.2).
//! - [`rebuild_analytic`] (RP7) puts each NURBS face a certificate proves a plane, cylinder,
//!   cone, sphere or torus on that surface, its pcurves written again; a refuted or
//!   undecided face is kept and named in [`Rebuild::faces`].
//! - Errors are [`RepairError`] in 01 §5.1's shape; an item's cause is a [`HealCause`] or a
//!   [`RebuildCause`] or a [`PatchCause`].

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod centre;
mod cusps;
mod error;
mod heal;
mod hold;
mod loops;
mod patch;
mod rebuild;
mod repair;
mod sew;
mod sliver;
mod snap;
mod tighten;

pub use centre::centre_wide_vertices;
pub use cusps::{CuspsHealed, CuspsKept, heal_cusps, heal_cusps_found, heal_cusps_kept, mends};
pub use error::{
    CentreCause, CuspCause, HealCause, HoldCause, LoopCause, PatchCause, RebuildCause, RepairCause,
    RepairDefect, RepairError, SewCause,
};
pub use heal::{Cluster, EmptyPieces, Item, OnItemFailure, heal, items, squeezed_into};
pub use hold::hold_gaps;
pub use loops::heal_loops;
pub use patch::{
    Continuity, Fill, Hole, Join, Matched, Patched, crown_sheet, patch_holes, patch_loop,
    patch_on_face,
};
pub use rebuild::{FaceRebuild, Outcome, Rebuild, rebuild_analytic, rebuild_items};
pub use repair::{Step, StepCause, repair};
pub use sew::sew;
pub use sliver::Sliver;
pub use tighten::narrowed;
