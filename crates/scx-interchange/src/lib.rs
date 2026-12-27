// Written for solidcorex. Apache-2.0.
//! Geometry services for interchange (IFC) source geometry: placements and profile sweeps
//! ([`geometry`], [`extrusion`], [`sweep`]), geometry decoded from a file's numbers
//! ([`decode`]), ear-clip triangulation ([`triangulate`]), planar faces recovered from source
//! facets ([`faces`], [`boundary`]) and the triangle mesh they share ([`mesh`]). The pin's
//! `faceted_exchange`.
//!
//! Pure number-level geometry: it reads `scx-num` and `scx-algo` only, so the tessellator and
//! the exchange readers above it can both use it. Every outcome is independent of hash order;
//! sums run in a fixed order.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

/// A hash map with a fixed hasher: the same layout on every run and platform.
pub(crate) type Map<K, V> = std::collections::HashMap<K, V, scx_base::hash::FixedState>;
/// A hash set with a fixed hasher.
pub(crate) type Set<K> = std::collections::HashSet<K, scx_base::hash::FixedState>;

pub mod boundary;
pub mod decode;
pub mod difference;
pub mod error;
pub mod extrusion;
pub mod faces;
pub mod facets;
pub mod geometry;
pub mod mend;
pub mod mesh;
pub mod repair;
pub mod sweep;
pub mod triangulate;
pub mod winding;

pub use error::{DecodeRefusal, FaceRefusal, MeshRefusal, RepairRefusal, SweepRefusal};
pub use extrusion::ProfileExtrusion;
pub use geometry::Placement;
pub use mesh::Mesh;
pub use winding::{Oriented, orient_like_source};
