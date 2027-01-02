// Written for solidcorex. Apache-2.0.
//! scx's neutral CAD model: plain data types and their JSON form, with no kernel and no
//! dependencies.
//!
//! [`Model`] is plain data with public fields: bodies, regions, shells, faces, loops, coedges,
//! edges and vertices, each named by the source's string id and referring to the others by id,
//! over curves and surfaces held as carriers by kind. Its topology is STEP's (ISO 10303-42), so an
//! application converts its own neutral model to this one a field at a time and makes no judgement
//! on the way: a placed carrier stays placed, a cone stays a cone, and a kind the model has no
//! variant for goes in as [`CurveCarrier::Other`] or [`SurfaceCarrier::Other`] with its name.
//!
//! ```
//! use scx_cadir_model::{LengthUnit, Model, Vertex, json};
//!
//! let model = Model {
//!     units: LengthUnit::Millimetre,
//!     tolerance: None,
//!     description: vec![],
//!     bodies: vec![],
//!     regions: vec![],
//!     shells: vec![],
//!     faces: vec![],
//!     loops: vec![],
//!     coedges: vec![],
//!     edges: vec![],
//!     vertices: vec![Vertex {
//!         id: "corner".into(),
//!         point: [0.0, 1.5, 0.1],
//!         tolerance: None,
//!     }],
//!     curves: vec![],
//!     surfaces: vec![],
//!     sources: vec![],
//! };
//! let text = json::write(&model).unwrap();
//! assert!(text.starts_with(r#"{"format":"scx-cadir-model/1""#));
//! assert_eq!(json::read(&text).unwrap(), model);
//! ```
//!
//! Making a model, and reading one from JSON, checks no geometry: every id may dangle and every
//! number may be hostile. A few helpers check some properties when asked
//! ([`definition::faults`], [`definition::similarity`]). What builds bodies from a model has to
//! check it; in scx that is the reader in the `scx-cadir` crate, "the reader" in these pages.
//! So the model stays a value a test can write directly.
//!
//! The model can hold more than scx reads. At this version scx's reader takes a face on a carrier
//! [`SurfaceCarrier::Defined`] by its net, and an edge on a [`CurveCarrier::Form`] by its, and says
//! for each that the rest was left out and why. One definition is read: a ball patch is the sphere it
//! states, where the net is shown to lie on it. Points multiplied by their weights
//! (`NurbsWeighted`) are divided by them.
//!
//! A surface that is more than its net, a round, an offset, a screw wall, holds both, and what the
//! writer says of the distance between them ([`definition`]).
//!
//! [`json`] writes a model as JSON text and reads that text back as the same model, every number to
//! the bit, so an application can keep or send a model without a serialisation of its own. A model
//! that holds a number that is not finite has no text.
//!
//! **Versions.** The structs are made by writing out their fields. A new field or variant is
//! therefore a new minor version (0.N+1.0 after 0.N.x), and gets a new format name in the text.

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

/// The README's example, compiled with the documentation's.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct Readme;
