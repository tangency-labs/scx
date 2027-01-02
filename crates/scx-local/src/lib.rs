// Written for solidcorex. Apache-2.0.
//! solidcorex layer 9: local operations on bodies (research 78, tasks LO1-LO11): move,
//! replace and delete faces with the gap healed, fillet identification and removal, untrim,
//! extend, dome and the face draft.
//!
//! Built so far:
//!
//! - [`remove_faces`] (LO2): faces taken away with the gap left open, the regions they parted
//!   merged.
//! - [`replace_faces`] (LO3): analytic faces put on new analytic surfaces, the body closed
//!   around them with its topology kept.
//! - [`local_events`] (PF5831, the pin's #33272): the topology events a rigid move of planar
//!   faces causes (edges that vanish, faces that close, planes that become one) and at what
//!   fraction of the move, read before anything is built.
//! - [`move_faces`] (LO4): analytic faces moved by a rigid motion or offset along their
//!   outward normal, over [`replace_faces`]; faces tangent to a blend are refused.
//! - [`delete_faces`] (LO5): faces taken away and the gap closed by the neighbours: a
//!   hole loop dropped, or the neighbours extended to their closed-form meet;
//!   [`delete_faces_within`] (PT39) bounds how far each neighbour grows.
//! - [`stranded_faces`], [`emptied_rounds`] and [`fallen_lump`] (PF4915): the faces an app's
//!   Delete Face may take along when the plain pick refuses (the pin's grown pick), with
//!   [`stands`] and [`open_direction`] deciding whether a lump short of faces closes round.
//! - [`defeature`] (PT1700): features taken off in turn by the deletion's closure, a gap
//!   closed by the neighbours or capped by its plane, the features that do not come off kept.
//!   [`separate`] takes one off and gives its own body as well.
//! - [`blend::identify`] and [`blend::remove`] (LO6): the chain of analytic rounds through a
//!   face read by exact predicates, and chains deleted with the gap closed by their supports.
//!   [`blend::smooth_run`] (PF9356): the rounds that carry on smoothly from one, for a caller
//!   that wants to select them all.
//! - [`dome`] (LO9): a planar face raised into an exact rational cap on its own edges.
//! - [`extend_sheet`] (LO8): a sheet grown past line and arc boundary edges on planes and
//!   cylinders, the neighbours carried along.
//! - [`draft_faces`] (LO11): planar, cylindrical and conical faces drafted about their trace
//!   on a neutral plane in closed form, with break-through into other faces refused.
//! - [`ring`] (PF3900, the pin's #27064): a whole cylinder wall between planes square to its
//!   axis moved by one Boolean with the ring between its radii.
//! - [`untrim`] (LO7): a face's holes taken away and its outer loop put back on the natural
//!   boundary of its surface.
//! - [`move_face_cvs`] and [`move_face_net`] (PT22): an untrimmed NURBS face's control
//!   points moved, its net neighbours' seams kept shut and its planar neighbours following,
//!   exactly; [`face_net`] and [`tied_points`] read the nets and their ties;
//!   [`face_net_check`] finds a net's near points, uneven creases and removable knots;
//!   [`convert_faces`] puts faces on NURBS surfaces, each on its own net where it has one.
//!
//! Every operation takes `&Brep`, builds one [`Draft`](scx_brep::Draft), does not run the
//! result contract (research 78 R11) and fails with the crate's one [`LocalError`].

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod beyond;
pub mod blend;
mod closed_sheet;
mod closing;
mod corner_stop;
mod crevice;
mod crossing;
mod cut_open;
mod cvs;
mod defeature;
mod delete;
pub mod dome;
mod draft;
mod edge_edit;
mod engulfed;
mod error;
mod events;
mod extend;
mod fans;
mod feet;
mod grown;
mod hanging_foot;
mod junction;
mod least_gap;
mod left_standing;
mod loops;
mod merge;
mod motion;
mod net_check;
mod nets_back;
mod notched_bevel;
pub mod paid;
mod part;
mod part_gone;
pub mod passes;
mod places;
mod plug;
mod project_trim;
mod reach;
pub mod read_nets;
mod remove;
mod replace;
pub mod ring;
mod roof;
pub mod room;
mod runs_on;
mod s_joint;
mod seams;
mod subdivide;
mod swept;
mod touch_edges;
mod turns;
mod untrim;
mod web_tip;
mod wedge;

pub use beyond::{BEYOND_PIECES, beyond_surface, covers, outward_normal};
pub use closed_sheet::with_sheet_filled;
pub use closing::{Closing, ClosingError, WhyOpen, closing_faces};
pub use crevice::{Halted, part_loops, split_lobes};
pub use crossing::{
    Cavity, Resolved, cut_past_opening, resolve_crossing_loops,
    resolve_plane_loops_crossing_themselves,
};
pub use cut_open::without_cut_open;
pub use cvs::{
    Converted, EDIT_MAX_SAMPLES, EdgeEdited, EdgeKind, EditLimits, EditReport, Edited,
    FaceConverted, FaceEdited, FaceNet, FacePoint, FaceRebuild, NetMoved, NetRefusal, NetShape,
    NetUnsupported, NurbsForm, REBUILD_MAX_SAMPLES, Rebuilt, SurfaceNet, TiedEdge, convert_faces,
    edit_faces, face_net, field_face, field_of_moves, move_face_cvs, move_face_net, rebuild_face,
    surface_net, tied_points,
};
pub use defeature::{Feature, FeatureBody, Separated, defeature, separate};
pub use delete::{
    ChordEnds, DeleteRefusal, DeleteUnsupported, Deleted, LeftFlats, NoClosure, Rebuild,
    chord_ends, delete_as_step, delete_before_gate, delete_cut_flat, delete_faces,
    delete_faces_before_gate, delete_faces_within, delete_picks_alone, delete_picks_and_ends,
    name_ends_left, one_band_alone, stands_in_reach, wall_range,
};
pub use dome::{DomeDefect, DomeRefusal, DomeShape, DomeUnsupported, Domed, Profile, dome};
pub use draft::{
    AXIS_ALONG_PULL, CutThrough, DraftAngle, DraftPicks, DraftRefusal, DraftUnsupported, Drafted,
    HINGE_CONDITION, MissedWall, PLANE_ACROSS_PULL, PULL_ACROSS_PLANE, THROUGH_POINTS, draft_faces,
    draft_faces_with, draft_picks, draft_surfaces, missed_wall,
};
pub use edge_edit::{
    EdgeEditRefusal, EdgeInFace, EdgeInFaceError, EdgeSplit, SplitAt, make_edge_in_face, split_edge,
};
pub use engulfed::{without_engulfed, without_engulfed_on};
pub use error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
pub use events::{Decision, EventKind, LocalEvent, LocalEvents, Unclassified, local_events};
pub use extend::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, Measure, MeetRefusal,
    MeetUnsupported, extend_each_other, extend_sheet, extend_sheet_to_cut, mate_sheet_edge,
    mate_sheet_edges, meet_sheet_edges,
};
pub use fans::{FanRefusal, FanUnsupported, FansSplit, join_vertex_fans, split_vertex_fans};
pub use grown::{LumpBound, emptied_rounds, fallen_lump, open_direction, stands, stranded_faces};
pub use hanging_foot::hanging_foot;
pub use junction::{remove_crossing_pair, remove_round_junction};
pub use least_gap::LeastGap;
pub use left_standing::{Goes, say_left_standing};
pub use loops::{flat_face, nurbs_spans};
pub use motion::{
    AtPlate, Motion, MoveOptions, MoveRefusal, MoveUnsupported, Moved, PastEnd, TANGENT_ANGLE,
    clip_end, move_faces, move_faces_alone, move_faces_through, move_faces_unread, move_faces_with,
    move_faces_with_parted, parted_rounds, replace_faces_unread,
};
pub use net_check::{KnotCheck, KnotSkip, NetCheck, RemovedKnot, face_net_check};
pub use nets_back::NetsRead;
pub use notched_bevel::{Notched, Unbevelled, pay, went, without_notched_bevels};
pub use part::{touches_apart, touching_edges};
pub use part_gone::say_part_gone;
pub use project_trim::{
    ProjectTrim, ProjectTrimError, ProjectTrimRefusal, ProjectTrimUnsupported, ProjectTrimmed,
    project_and_trim,
};
pub use reach::SupportReach;
pub use remove::{NoItems, Removal, remove_faces, remove_faces_keeping};
pub use replace::{
    Fit, GapCause, Offsetting, ReplaceRefusal, ReplaceUnsupported, Replaced, replace_faces,
    replace_faces_crossing, replace_faces_given, replace_faces_opened, replace_faces_walled,
    touching_loops_hold,
};
pub use runs_on::{
    Along, AlongBy, EndPassed, EndsPassed, Meter, MoveReach, move_reach, only_a_lip, say_runs_on,
};
pub use s_joint::{NoRoll, Opening, Rolled, SJoint, edge_look, met as s_joint, wall_used_up};
pub use seams::ball::{ball_in_one, ball_run_on};
pub use seams::common_ray;
pub use seams::poles::{poles_off_rims, restore_sphere_cap};
pub use subdivide::{KnotLines, SubdivideError, SubdivideRefusal, Subdivided, subdivide_face};
pub use swept::{
    Steps, least_step, leaves_a_stub, moved_through, none_left_behind, none_lost_beside,
    resolution_along, walls_turned,
};
pub use touch_edges::{
    TouchSide, TouchSplit, join_touching_edges, split_touching_edge, split_touching_edge_keeping,
};
pub use untrim::{Holes, LoopId, Untrim, Untrimmed, untrim};
pub use web_tip::without_web_tips;
