// Written for solidcorex. Apache-2.0.
//! Lofts through planar sections (research 75 §4): the pairing of their vertices ([`pair`],
//! task MK9), the loft itself ([`loft`]) and the loft held to rails by stations certified on
//! every span ([`loft_guided`], task MK10), with its rails' maps ([`loft_rails`] for one rail
//! or more, [`sweep_two_rails`] for a profile along two; task `MK10b`). Segments that are one drawn
//! curve make one wall ([`Section::with_joins`], [`section_runs`]; task `PF123`), and connectors
//! say which points of the sections the walls join ([`Loft::with_connectors`],
//! [`loft_connectors`]). [`matched_sections`] hands the match to a caller that builds the walls
//! itself (task PF1635). [`loft_sheet_planar_g1`] is the sheet through two closed sections that
//! leaves one tangent to the step between them (task PF1636).
//!
//! A new loft and one made before are not made by the same [`LoftRules`]. What was decided about how a
//! loft curves, and on which cases, is in `docs/17-loft-decisions.md`. Read that page before you change
//! how a loft is spaced.

mod apart;
mod build;
mod centerline;
mod connect;
mod crossing;
mod dome;
mod draft;
mod error;
mod flat;
mod folds;
mod frames;
mod free;
mod g1;
mod grid;
mod guide;
mod handles;
mod held;
mod holes;
mod hull;
mod leave;
mod lies_back;
mod matching;
mod mixed;
mod nurbs;
mod pair;
mod parted;
mod parts;
mod passes;
mod pierce;
mod points;
mod rail_turns;
mod rails;
mod reverse;
mod rolled;
mod rules;
mod runs;
mod scale;
mod section;
mod sheet;
mod sides;
mod slab;
mod slices;
mod space;
mod space_points;
mod spiral;
mod stack;
mod stations;
mod strip;
mod tangent;
mod touches;
mod two_rails;
mod wall_fold;
mod warp;
mod winding;

pub use build::{
    DRAFT_MOST_ANGLE, Loft, LoftCertificate, LoftEnd, LoftFaces, Motion, RailHeld, RailSpan,
    SQUARE_MOST_ORDER, loft, loft_piecewise, loft_to_point, loft_to_point_by, loft_uncapped,
};
pub use centerline::{
    Centerline, CenterlinePiece, CenterlinePlane, centerline_crossings, loft_centerline,
    loft_centerline_by, loft_centerline_sheet, loft_centerline_sheet_by, rail_through_middles,
    straightened,
};
pub use connect::{Connector, SectionPoint, loft_connectors};
pub use dome::{dome_wall_net, loft_to_point_tangent};
pub use error::{Apart, Crossed, DraftMiss, End, LoftDefect, LoftError, LoftRefusal};
pub use frames::{
    EndFrame, ON_END, loft_end_frames, loft_sheet_end_frames, loft_sheet_end_frames_by,
};
pub use g1::loft_sheet_planar_g1;
pub use guide::{Guides, MAX_WIRES, RailNode, Wire, WireAt, loft_guided};
pub use handles::{
    EndArrows, EndArrowsGiven, arrow_angle, end_arrows, outline_lengths, outline_place,
};
pub use holes::{HoledSection, MAX_HOLES, pair_holes};
pub use hull::{ApexFaces, HullFaces, loft_hull, loft_hull_to_point};
pub use leave::{
    LEAVE_MOST_ANGLE, LEAVE_STRENGTH_BELOW, Leave, LeaveRule, Leaves, LimitedSwell, Swell,
};
pub use matching::{MatchedSection, matched_sections};
pub use mixed::{
    OpenSection, SpaceSection, loft_open_space, loft_open_space_by, open_space_curves,
    open_space_curves_by,
};
pub use pair::{
    Alignment, Event, MAX_CELLS, Optimality, PairError, PairRefusal, Pairing, align, align_banded,
    pair,
};
pub use points::{loft_paired_points, loft_section_point, profile_fraction, profile_point};
pub use rails::{MAX_RAILS, loft_rails, loft_rails_to_point, loft_rails_to_point_by};
pub use rules::LoftRules;
pub use runs::{
    RunSection, SectionRun, joined_pieces, section_runs, section_runs_by, unify_columns,
};
pub use section::Section;
pub use sheet::{
    LoftCapped, LoftSheet, MAX_SECTION_CURVES, SectionCurve, SheetFace, loft_capped,
    loft_capped_loops, loft_open, loft_open_by, loft_sheet, loft_sheet_by, loft_sheet_round,
    loft_sheet_with_corners, loft_sheet_with_ends, loft_sheet_with_ends_by, open_connectors,
    open_connectors_by,
};
pub use space::{
    CurveSection, SegmentsNearest, SpaceEnds, SpaceLoft, SpaceSkin, loft_rails_space,
    loft_rails_space_by, segment_nearest,
};
pub use space_points::{
    loft_open_space_paired_points, loft_open_space_paired_points_by, space_profile_fraction,
    space_profile_point, space_section_point,
};
pub use spiral::{Spiral, loft_spirals};
pub use stations::{MAX_STATIONS, StationEnds, StationFaces, sweep_stations};
pub use strip::{loft_strip_without_area, points_on_a_line};
pub use two_rails::{RailSheet, sweep_two_rails};
