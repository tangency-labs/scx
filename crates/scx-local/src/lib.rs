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
//! - [`move_faces`] (LO4): analytic faces moved by a rigid motion or offset along their
//!   outward normal, over [`replace_faces`]; faces tangent to a blend are refused.
//! - [`delete_faces`] (LO5): faces taken away and the gap closed by the neighbours: a
//!   hole loop dropped, or the neighbours extended to their closed-form meet;
//!   [`delete_faces_within`] (PT39) bounds how far each neighbour grows.
//! - [`defeature`] (PT1700): features taken off in turn by the deletion's closure, a gap
//!   closed by the neighbours or capped by its plane, the features that do not come off kept.
//!   [`separate`] takes one off and gives its own body as well.
//! - [`blend::identify`] and [`blend::remove`] (LO6): the chain of analytic rounds through a
//!   face read by exact predicates, and chains deleted with the gap closed by their supports.
//! - [`dome`] (LO9): a planar face raised into an exact rational cap on its own edges.
//! - [`extend_sheet`] (LO8): a sheet grown past line and arc boundary edges on planes and
//!   cylinders, the neighbours carried along.
//! - [`draft_faces`] (LO11): planar, cylindrical and conical faces drafted about their trace
//!   on a neutral plane in closed form, with break-through into other faces refused.
//! - [`untrim`] (LO7): a face's holes taken away and its outer loop put back on the natural
//!   boundary of its surface.
//! - [`move_face_cvs`] and [`move_face_net`] (PT22): an untrimmed NURBS face's control
//!   points moved, its net neighbours' seams kept shut and its planar neighbours following,
//!   exactly; [`face_net`] and [`tied_points`] read the nets and their ties.
//!
//! Every operation takes `&Brep`, builds one [`Draft`](scx_brep::Draft), does not run the
//! result contract (research 78 R11) and fails with the crate's one [`LocalError`].

mod beyond;
pub mod blend;
mod crossing;
mod cvs;
mod defeature;
mod delete;
pub mod dome;
mod draft;
mod edge_edit;
mod error;
mod extend;
mod fans;
mod feet;
mod junction;
mod loops;
mod motion;
mod part;
mod project_trim;
mod reach;
mod remove;
mod replace;
mod roof;
mod seams;
mod subdivide;
mod untrim;
mod wedge;

pub use beyond::{BEYOND_PIECES, beyond_surface, outward_normal};
pub use crossing::{Resolved, resolve_crossing_loops};
pub use cvs::{
    FaceNet, FacePoint, NetMoved, NetRefusal, NetUnsupported, REBUILD_MAX_SAMPLES, Rebuilt,
    SurfaceNet, TiedEdge, face_net, move_face_cvs, move_face_net, rebuild_face, surface_net,
    tied_points,
};
pub use defeature::{Feature, FeatureBody, Separated, defeature, separate};
pub use delete::{
    DeleteRefusal, DeleteUnsupported, Deleted, NoClosure, Rebuild, delete_faces,
    delete_faces_within,
};
pub use dome::{DomeDefect, DomeRefusal, DomeShape, DomeUnsupported, Domed, Profile, dome};
pub use draft::{
    AXIS_ALONG_PULL, DraftRefusal, DraftUnsupported, Drafted, HINGE_CONDITION, MissedWall,
    PLANE_ACROSS_PULL, PULL_ACROSS_PLANE, draft_faces, draft_surfaces, missed_wall,
};
pub use edge_edit::{
    EdgeEditRefusal, EdgeInFace, EdgeInFaceError, EdgeSplit, SplitAt, make_edge_in_face, split_edge,
};
pub use error::{LocalCause, LocalDefect, LocalError, LocalRefusal};
pub use extend::{
    Continuation, ExtendRefusal, ExtendUnsupported, Extended, extend_sheet, mate_sheet_edge,
};
pub use fans::{FanRefusal, FanUnsupported, FansSplit, join_vertex_fans, split_vertex_fans};
pub use junction::{remove_crossing_pair, remove_round_junction};
pub use loops::nurbs_spans;
pub use motion::{Motion, MoveRefusal, MoveUnsupported, Moved, TANGENT_ANGLE, move_faces};
pub use project_trim::{
    ProjectTrim, ProjectTrimError, ProjectTrimRefusal, ProjectTrimUnsupported, ProjectTrimmed,
    project_and_trim,
};
pub use reach::SupportReach;
pub use remove::{NoItems, Removal, remove_faces, remove_faces_keeping};
pub use replace::{
    Offsetting, ReplaceRefusal, ReplaceUnsupported, Replaced, replace_faces,
    replace_faces_crossing, replace_faces_given, replace_faces_opened, touching_loops_hold,
};
pub use subdivide::{KnotLines, SubdivideError, SubdivideRefusal, Subdivided, subdivide_face};
pub use untrim::{Holes, LoopId, Untrim, Untrimmed, untrim};
