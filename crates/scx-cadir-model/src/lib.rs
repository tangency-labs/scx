// Written for solidcorex. Apache-2.0.
//! The neutral CAD model's data types and entity keys, with no dependencies (PF1645).
//!
//! [`Model`] is plain data with public fields: bodies, regions, shells, faces, loops, coedges,
//! edges and vertices, each named by the source's string id and referring to the others by id,
//! over curves and surfaces held as carriers by kind. Its topology is STEP's (ISO 10303-42), which
//! is also CADIR's, so an application converts its own neutral model to this one a field at a
//! time and makes no judgement on the way: a placed carrier stays placed, a cone stays a cone, and
//! a kind scx does not read is [`CurveCarrier::Other`] or [`SurfaceCarrier::Other`] with its name.
//! Nothing here is checked when it is built: every id may dangle and every number may be
//! hostile. scx-cadir's reader checks each one and refuses with a typed cause; the model stays a
//! value a test can write directly.
//!
//! A surface that is more than its net, a round, an offset, a screw wall, holds both, and what the
//! writer says of the distance between them ([`definition`], PF10818).
//!
//! [`json`] writes a model as JSON text and reads it back, the same value bit for bit (PF4968),
//! so an application can keep or send a model without a serialisation of its own.
//!
//! The crate is the standard library only, so a kernel adapter that is not scx can write and
//! read a model without linking scx's kernel crates. scx-cadir (the reader and writer)
//! re-exports everything here, so its paths (`scx_cadir::Model`, `scx_cadir::key::key`) are
//! unchanged.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod definition;
pub mod geometry;
pub mod json;
pub mod key;
pub mod model;

pub use definition::{CurveForm, Defined, SurfaceDefinition};
pub use geometry::{
    Curve, CurveCarrier, Frame, NurbsCurve, NurbsPcurve, NurbsSurface, Pcurve, Placement, Surface,
    SurfaceCarrier,
};
pub use key::Kind;
pub use model::{
    Body, BodyKind, Boundary, Coedge, Edge, EdgeCarrier, Face, FaceLoops, LengthUnit, Loop, Model,
    Region, Sense, Shell, Vertex,
};
