// Written for solidcorex. Apache-2.0.
//! Path features: space paths, sweeps along points or a helix, lofts to a point and
//! projection onto a face (research 88 PT41; research 89).
//!
//! A feature composes core operations and computes no new geometry kind of its own (R18):
//! [`SpaceBezier`] and [`catmull_rom`] give a path's pieces; [`PointPath`] lays sections
//! along a path and [`sweep_point_path`] sweeps them; [`sweep_helix`] and [`loft_to_point`]
//! sweep along a helix or loft to an apex; [`project_onto_face`] projects curves onto a face.
//! Each cause implements [`Caused`]: its error kind and stable name.
//!
//! The crate depends on core crates only, never on another feature crate (research 89).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod arc_fit;
mod bend;
mod chord_step;
mod crease;
mod error;
mod fold;
mod helix;
mod kink;
mod lean_wall;
mod path_ends;
mod path_shape;
mod path_sweep;
mod pin_stations;
mod point_path;
mod project;
mod smooth_chain;
mod space_path;
mod turned_back;

pub use arc_fit::{MIN_ARC_TURN, arc_leaving, biarc, corner_setback, fit_arcs};
pub use chord_step::{
    BISECTIONS, ChordCopy, ChordRun, ChordStepError, MAX_REACH_STEPS, PROBES_PER_STEP,
    chord_copies, next_station,
};
pub use error::Caused;
pub use fold::{Fold, SweepFold, combine_folded};
pub use helix::{
    ApexLoft, Helix, HelixCause, MAX_PITCH, MAX_TURNS, MESH_CORNERS, MESH_STATIONS, MESH_TURNS,
    loft_to_point, loft_to_point_with_rails, sweep_helix, sweep_helix_mesh,
};
pub use lean_wall::{LeanWall, slid_off, turn_share};
pub use path_ends::{SweepEnd, SweepEndFault};
pub use path_shape::{ArcPath, LinePath, path_as_arc, path_as_line};
pub use path_sweep::{
    MAX_PATH_SEGMENTS, PathSweepCause, PathSwept, SUBSTEPS, sweep_point_path,
    sweep_point_path_ended, sweep_point_path_joined, sweep_point_path_open,
    sweep_point_path_open_joined, sweep_point_path_with,
};
pub use point_path::{
    PathCause, PathPiece, PointPath, SectionCause, along_path, along_segs, curve_path, curve_segs,
    edge_path, edge_segs, face_section_along,
};
pub use project::{ProjectCause, Projection, project_onto_face};
pub use smooth_chain::{Arms, smooth_chain};
pub use space_path::{
    ArcTable, MAX_BEZIER_CTRL, MAX_BEZIER_DEGREE, MAX_SPAN_CHORDS, MAX_TURN_CHORDS, MIN_CHORD_TURN,
    PathSeg, SpaceBezier, catmull_rom, runs_square_to,
};
