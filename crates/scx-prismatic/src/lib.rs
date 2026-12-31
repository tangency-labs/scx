// Written for solidcorex. Apache-2.0.
//! Prismatic features: cuts and bosses made from extruded or revolved tools (research 86 §3,
//! tasks FE1, FE2 and FE6; research 89).
//!
//! A feature composes core operations into a body and computes no geometry itself (R18). This
//! crate holds its features' frame and the features: [`to_next`] (FE2) cuts walls or an
//! extension where they first meet other bodies; [`hole`], [`pocket`] and [`extrude_cut`]
//! (`FE6a`) subtract a revolved or extruded tool in one Boolean; [`extrude_to_next`] (`FE6a`) extrudes
//! a profile, and [`prism_to_next`] a prism, up to the first solid in its way, [`straight_wall`]
//! making the prism of a rib grown along any direction; [`pattern`] (`FE6b`) lays out copies of a cut
//! or boss and makes them in one n-ary Boolean. The other feature families (gears, plastic,
//! surfacing, paths) are crates of their own, each with its own errors and results.
//!
//! - [`Featured`] is what a feature returns: the body as [`scx_check::Proved`], what changed,
//!   and the report. A feature builds one only through [`exit`], which runs
//!   [`scx_check::contract`] on the body (R19), or [`exit_since`] for an edit of a proved
//!   body, which proves only what the edit touched ([`scx_check::contract_since`], 74 CF7),
//!   so a `Featured` is always a proved body.
//! - [`FeatureError`] is the failure as data: which [`StepName`] failed and a typed cause.
//!   A feature's own cause enum (implementing [`Caused`]) is the `C` of `FeatureError<C>`;
//!   a feature with no enum of its own uses [`Cause`], an error kind and a stable name.
//! - [`Params`] is a feature's parameters as a canonical record (R24). [`Canonical::of`]
//!   writes them through `scx-record`'s binary encoding behind a header and the feature's
//!   tag, so equal parameters give equal bytes and a caller's memo can key on them. The
//!   bytes keep every bit, so `0.0` and `-0.0` are two keys (a missed reuse, never a wrong
//!   one). The memo is the caller's value: a feature holds no state.
//!
//! A feature is a pure function of its inputs: bodies by `&Brep`, [`Params`] and the
//! [`Cx`](scx_brep::op::Cx), whose document and settings belong to the key. Nothing here
//! reads the clock, a random source or a global.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod cut;
mod error;
mod exit;
mod extrude_cut;
mod extrude_to_next;
mod hole;
mod opening;
mod params;
mod pattern;
mod pocket;
mod straight_wall;
mod to_next;

pub use cut::{CutCause, Order, Quantity};
pub use error::{Cause, Caused, FeatureError, Stage, StepName};
pub use exit::{Featured, contacts_of, exit, exit_since};
pub use extrude_cut::{Extent, ExtrudeCut, extrude_cut};
pub use extrude_to_next::{
    CAP_ANGLE, MAX_BODIES, MixedStart, Next, NextFace, PrismEnds, UpTo, UpToCause, extrude_to_next,
    prism_to_next,
};
pub use hole::{Depth, Hole, Shape, hole};
pub use params::{Canonical, Feature, MAGIC, ParamError, Params};
pub use pattern::{
    FacesTool, Layout, Leg, LegFault, MOST_INSTANCES, Op, Orient, Pattern, PatternCause, Seed,
    Skip, Spacing, faces_tool, pattern,
};
pub use pocket::{Pocket, pocket};
pub use scx_boolean::stop::{DEPTH, Side, TOUCH, Work, side};
pub use straight_wall::{
    StraightWall, WallCause, WallDraft, WallError, WallFaces, WallPart, WallPlane, straight_wall,
};
pub use to_next::{
    ON_PAST, Reach, SIDE_SAMPLES, Start, ToNext, ToNextCause, stop_extension, to_next,
};
