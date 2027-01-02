// Written for solidcorex. Apache-2.0.
//! solidcorex layer 10: fillet and chamfer (research 80, tasks BL1-BL27).
//!
//! BL6, the trace: [`Chain::new`] reads a tangent-continuous run of edges, [`sides`] decides
//! which side of each face a ball rolls on from the geometry at the edge (the knife-edge
//! rule: first-order into-face directions, then normal curvature at a cusp, naming a smooth
//! or osculating edge), and [`trace`] marches a constant-size round's rails along each edge
//! by certified spans. Each step is decided before its span is solved, as the least of three
//! limits: the Hermite remainder from the station series' fourth coefficient meets the
//! tolerance, the spine turns at most an eighth of a radian, and the span's Krawczyk
//! contraction, measured over a short probe at the knot, stays near 0.15. Each span's box is
//! seeded with the sweep of its end stations' feet and proved with a form centred in the
//! spine's parameter. A span that is not certified is a typed error, never retried with a
//! smaller step (research 80 R11, R12). A span over the tolerance stands
//! with its certified bound reported. Each rail ends where it is proved to leave its face
//! (bracketed to the tolerance), at the chain's next edge, or where the spine runs out of
//! its reach past an open end (WR-609: twice the feet's distance plus the radius). Reads take
//! `&Brep`.
//!
//! `BL7a`, the intersector on analytic supports: [`leaves`] finds where each rail that ends on
//! its face's boundary crosses it, as a [`Leave`]: the boundary edge, the face across it (the
//! one the section meets at the rail's end), the crossing's spine parameter certified as the
//! unique root of the neighbour's implicit form along the rail by interval Newton, and the
//! crossing's point on both the rail and the edge within a certified bound. A NURBS
//! neighbour (row `BL7n`) is crossed where Krawczyk's test proves the rail's foot on its
//! surface; a procedural support or neighbour is refused by name.
//!
//! `BL8a`, the plan: [`plan`] reads the asked edges ([`BlendAsk`]) of a `&Brep` into chains
//! (asked edges linked where exactly two meet tangentially, of one convexity and one size and
//! section), traces each and finds its leaves, and names the event at every vertex an asked
//! edge ends at ([`CornerKind`]) and every rail that leaves its face before its corner
//! ([`Overflow`]), in a fixed order. It builds nothing: which builder takes a corner is row
//! `BL9`'s `classify`, and how an overflow is built and ordered is row `BL16`'s.
//!
//! `BL8b`, the face geometry: [`faces`] reads one planned chain into a [`BlendFace`] per run:
//! the surface (the analytic round where the definition is one, else the certified net as a
//! procedural blend surface), each rail as a curve by the spine parameter with its pcurves on
//! the face and on the support (closed forms where they hold, else the traced rail with its
//! bound), and each end as the shared section where the chain runs on, the round cut by the
//! end face in closed form where it ends on one, or the corner step's. A NURBS support takes
//! the traced rail (`BL8n`); a procedural one is refused by name. It builds nothing:
//! insertion is row `BL8c`'s.
//!
//! `BL8c`, the operation: [`blend`] plans the asks, reads each chain's faces and inserts them
//! in one draft: the rails replace each edge in its supports, the other edges at its corners
//! are trimmed back to the rails, each end face takes its rib, and each face is added on its
//! rails and ribs. It returns the body with a [`MadeFace`] for each face made (the edge it
//! rounds, the ask, and the blend definition), the record that replaces the pin's face log.
//! It builds constant-size circular rounds on analytic supports whose ends join or are cut
//! by one end face; every other corner, an overflow and another section are refused by name
//! with the row that builds them ([`InsertError::row`]) before the draft is written.
//!
//! `BL9`, corners: [`classify`] routes every planned corner, totally, to the builder that
//! takes it ([`CornerRoute`]): built here in closed form (an end cut by its end face, a plain
//! join, a mitre where two equal plane rounds turn on a sharp edge, a ball where three equal
//! plane rounds of one convexity meet, and, in two passes with the concave rounds first, a
//! corner of both convexities, row `BL11`), the vertex blend's from the setbacks, filled (row `BL14d`),
//! or another row's. [`setbacks`] gives each round's least, default and chosen setback in
//! closed form for plane rounds, honouring the setbacks asked in [`BlendOptions`].
//! [`blend_with`] solves each built corner after every chain's rails, from all its rounds,
//! and inserts every face, the balls' included, in the one draft.
//!
//! `BL14a`, the Setback's geometry: [`setback_hole`] gives the hole a setback corner of
//! plane rounds leaves, each round's section arc and each face's spring parabola in one
//! loop, and [`search_scale`] finds the least scale of the setbacks on a grid at which a
//! predicate holds, claiming the least only where the predicate is proved monotone
//! ([`ScaleClaim`]).
//!
//! `BL35m`, first step: [`mixed_vertices`] places the six vertices of the Mixed corner where
//! two blends of opposite convexity cross on a common plane (the corner refused as
//! `blend_rails_cross`), in closed form, with the room the corner needs.
//!
//! `BL14b`, the Setback's G1 fill: [`setback_fill`] fills that hole with scx-make's n-sided
//! patch made tangent to each round's cylinder and each face's plane, with the certificate
//! of the normals' angle along every side and inside ([`SetbackFill::is_g1`]), and
//! [`g1_scale`] is the scale search with that as its predicate, not proved monotone.
//!
//! Between faces (issue 610): [`blend_between`] rounds between two faces that share no edge.
//! It takes the faces of each side ([`BetweenAsk`]) instead of an edge, fills the gap between
//! two boss walls, or a boss and a flat wall, and gives a [`MadeBetween`] for each round, as
//! [`blend`] gives a [`MadeFace`].
//!
//! Between three faces (issue 669): [`blend_full`] replaces the face between two walls with the
//! round of the one ball that touches all three ([`FullAsk`]). No size is asked: it reads the
//! radius from the faces, hands the middle face's edges to [`blend`] and gives a [`MadeFull`]
//! for each face made. [`BlendedFull`] reports the design radii separately from the travel
//! needed to reach the wall contacts at the ends of a wedge.

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

mod angle_feet;
mod apart;
mod arched_top;
mod asked_rail;
mod balance;
mod ball_crease;
mod ball_ends;
mod ball_filled;
mod ball_seam;
pub(crate) mod band_cut;
mod behind_front;
mod bend_corner;
mod between;
mod blended_fans;
mod by_radius;
mod came_apart;
mod capped_foot;
mod carried;
mod carried_down;
mod carried_end;
mod carry_on;
mod chain;
mod chamfer_section;
mod cliff;
mod closed;
mod closed_rim;
mod closed_turn;
mod common_foot;
mod cone_flat;
mod cone_join;
mod cone_post;
mod cone_wall;
mod corner;
mod corner_face;
mod crease;
mod crease_end;
mod crease_net;
mod crease_ring;
mod crease_sheet;
mod crease_trim;
mod crossing_ends;
mod cut_edges;
mod delete_later;
mod earlier_cut;
mod edge_reach;
mod end_face;
mod end_fits;
mod end_notes;
mod end_past_corner;
mod end_read;
mod end_sheet;
mod end_solid;
mod end_tight;
mod end_trim;
#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod end_unread;
mod ends;
mod ends_clear;
mod ends_shown;
mod enters_past_end;
mod error;
mod far_edge;
mod fill;
mod fill_ends;
mod fill_past_rim;
mod fit;
pub mod fit_search;
mod flat;
mod flat_corner;
mod flat_end;
mod floor_section;
mod foot;
mod foot_on_foot;
mod free_cap;
mod full;
pub mod full_exact;
pub mod full_trace;
mod gap_under;
mod geom;
mod graze;
mod groove_net;
mod groove_rim;
mod groove_ring;
mod groove_tip;
mod handoff;
mod held_corner;
mod insert;
mod join_gap;
pub mod keep_edge;
mod keep_features;
mod kept;
mod kept_first;
mod law_ball;
mod law_coons;
mod law_corner;
mod law_hole;
mod law_split;
mod law_turn;
mod leave;
mod link_edge;
mod long_step;
mod low_corner;
mod low_step;
mod made_corner;
mod made_merge;
mod meridian;
mod mixed;
mod mixed_order;
mod narrow_end;
mod narrow_split;
mod narrowing;
mod nested;
mod net_wall;
pub mod normal_form;
mod off_judge;
mod on_edge;
mod one_face;
mod open_corners;
mod open_end;
mod opening;
mod opposite;
mod outline;
mod overflow;
mod own_plane;
mod own_splits;
mod own_turn;
mod passed_strip;
mod past_ends;
mod past_first;
mod past_mouth;
mod past_opening;
mod past_part;
mod past_seam_end;
mod past_voids;
mod past_wall;
mod patched_corners;
mod pick_pieces;
mod picked_wedge;
mod pieces;
mod pinched_end;
mod pinched_wall;
mod plan;
mod planar_bands;
mod planar_fill;
mod pole_fault;
mod pole_in_band;
mod prismatic;
mod query;
mod rail_apart;
mod rail_line;
mod rail_split;
pub mod reader;
mod refusal_names;
mod region_writer;
mod retried;
mod rib_march;
mod rim_after_rim;
mod rim_beside_edge;
mod rim_cone;
mod rim_corner;
mod rims;
mod rolled_end;
pub mod rolling_corner;
mod rollover;
mod room;
mod round_into_wall;
mod round_room;
pub mod rules;
mod run_on;
mod runout;
mod saddle_mitre;
mod seam_passed;
mod seam_pieces;
mod seam_through;
mod section_out;
mod set_aside;
mod setback;
mod short_box;
mod short_seam;
mod side_by_side;
mod side_strip;
mod side_trim;
mod size;
mod slot_end;
mod split_back;
mod split_support;
mod square_end;
mod square_fill;
mod square_run;
mod stand_in;
pub mod state_machine;
mod steady_turn;
mod stepped_line;
mod still_line;
mod straight_on;
mod strip;
mod strip_end;
mod strip_inside;
mod swallowed;
mod swath;
mod taken_whole;
mod tangent_roll;
mod tangent_split;
pub mod tier3;
mod tight;
mod too_small;
mod touch;
mod touch_strip;
mod touching;
mod touching_faces;
mod touching_rims;
mod trace;
mod turn;
mod turn_first;
mod turned_back;
mod turned_wall;
mod turns_passed;
mod two_distance;
mod unroll;
mod upright_first;
mod used_foot;
mod used_up;
mod vertex_chamfer;
mod wedge;
mod whole_rim;
mod width_held;

pub use band_cut::BAND_CUT_BASIS;
pub use bend_corner::BendLimit;
pub use between::{BetweenAsk, BetweenError, BlendedBetween, MadeBetween, blend_between};
pub use capped_foot::{CappedFootError, FootPart};
pub use carried::{
    BehindOther, CarriedFace, CarryError, LEAN, OtherTurns, SQUARE, behind_other, carried_faces,
    past_edge_outline, plane_face_survives, rolled_off_other_face, slab_outline,
};
pub use chain::{Chain, Link, seam_continuation, sides};
pub use corner::curved::certify::CurvedFillWhy;
pub use corner::{
    BlendOptions, ChamferCorner, ChamfersMeet, CornerAt, CornerChoice, CornerError, CornerEvent,
    CornerRoute, CrossingMiss, EdgeExtension, EdgeOverflow, EdgeSetback, EdgeTurn, EndPickWhy,
    Fallback, LeastSetback, LeastSetbackError, MixedChamfers, MixedPatch, NamedFit, NetGoal,
    Order2Fill, PastSide, SetBack, SetbackError, SetbackStyleWhy, SetbackWhy, SmallTurns,
    SurfaceExtension, SweptRefusal, TakenWhole, TurnChoice, TurnKind, WallFoot, classify,
    least_setback, patch_sphere, setbacks, vertex_least_setback,
};
pub use crease::CreaseError;
pub use crease_sheet::{CreaseSheet, Inside, Lies, SheetFace, crease_sheet};
pub use delete_later::delete_faces_past_later_round;
pub use end_face::EndFaceStep;
pub use end_notes::{ends_by_choice, ends_that_follow};
pub use ends::{
    BlendEnd, EndAt, EndAtWhy, EndChoice, EndRecord, EndStyle, EndsNow, NoChoice, OldRule,
    RunOnWhy, blend_ends,
};
pub use ends_shown::{EndsShown, Kept, ends_shown};
pub use error::{PlanError, TraceError};
pub use fill::{FillError, FillMade, GraphMade, SetbackFill, TooShortWhy, g1_scale, setback_fill};
pub use fill_past_rim::{FillPastRim, FillPastRimError, RimBound, Unplanned, fill_past_rim};
pub use fit::FIT_BASIS;
pub use flat_end::{
    FlatEnd, ends_stay, flat_ends, name_ends_left, say_ends_gone, with_flat_ends,
    with_flat_ends_covered,
};
pub use foot::Unread;
pub use full::{BlendedFull, FullAsk, FullError, MadeFull, blend_full};
pub use geom::{
    BlendFace, CapPiece, Crest, FaceEnd, FaceRail, FarCut, GeomError, Lens, NextValley, Rib,
    SharedFoot, SideGap, Spoke, ValleyCap, faces, faces_under,
};
pub use groove_tip::GrooveTipError;
pub use insert::{
    Blended, CornerPickWhy, EdgeRoll, FitSite, InsertError, MadeBlend, MadeFace, NoItems,
    OverOpeningWhy, RollRefusedWhy, RunOutWhy, SwallowedWhy, blend, blend_step, blend_with,
};
pub use keep_features::KeepError;
pub use kept::kept;
pub use leave::{Leave, leaves};
pub use made_corner::{CornerShape, MadeCorner};
pub use made_merge::OneNet;
pub use mixed::{
    ConcaveNxNStep, ConvexNxNStep, MixedError, MixedPoint, MixedStep, MixedVertices, ThreeTwoPoint,
    ThreeTwoStep, mixed_vertices,
};
pub use normal_form::NormSummary;
pub use one_face::OneFaceError;
pub use open_corners::{Hole, HoleEdge, OpenBlended, OpenError, blend_open};
pub use overflow::{NoRoomWhy, OverflowPlan, Roll, RollWhy, SeamsHeld, WallCause, plan_overflow};
pub use past_opening::lone_piece::BesideWhy;
pub use past_voids::Voids;
pub use patched_corners::{
    BlendPatched, CornerPatch, CornerPatchSpec, JumpBasis, PatchedError, ReportedJump, ShortCorner,
    blend_patched, blend_patched_sizes,
};
pub use picked_wedge::{Wedge, WedgePick, WedgeWhy};
pub use pieces::EdgePieces;
pub use plan::{
    Bend, BlendAsk, Corner, CornerKind, EndKind, JoinKind, Overflow, Plan, Planned, Reads, plan,
    plan_across_seams, plan_under,
};
pub use planar_fill::PlanarFillRefusal;
pub use pole_fault::{DraftFault, PoleFault, PoleLink};
pub use query::{
    SIDES_CHAIN_TURN, SIDES_LEAN_APART, edge_faces_along, sides_kept_along_chains,
    wedge_faces_along,
};
pub use reader::{
    CornerNodeFact, EdgeFacts, EdgeUndecidedCause, FootStretchFact, NetworkFitFact, PartFacts,
    ReaderError,
};
pub use region_writer::RegionError;
pub use rim_cone::{EndChamfered, RimConeError, ThreadEnd, chamfer_end_by_cone};
pub use rim_corner::RimCorner;
pub use room::{Breaker, BreaksThrough};
pub use rules::{
    BendSense, CornerFact, CornerPolicy, CornerRule, EndFact, EndRule, FitFact, FitRule,
    FootDecision, FootFact, LegacyEndRule, MixedOverlapPolicy, ObstacleFact, ObstacleRule,
    OverflowPolicy, ResolvedEndStyle, RuleSetPolicy, StripFootRule, StripPairRule,
    UnreadFact as RuleUnreadFact, WallFootPolicy, decide_corner, decide_end, decide_fit,
    decide_foot, decide_strip_pair, resolve_end_style,
};
pub use setback::{
    CurvedFace, HoleError, HoleSection, Monotone, ScaleClaim, ScaleFound, ScaleGrid, ScaleProof,
    ScaleSearch, ScaleWhy, SectionForm, SetbackHole, Spring, SpringForm, SpringWhy, open_scale,
    scaled_options, search_scale, setback_hole,
};
pub use size::{AtWedge, Chamfer, EdgeLaw, LAW_VALUES_MAX, Size, SizeError, law_at_wedge};
pub use split_back::BackError;
pub use square_end::{SquareEnd, folds_back, square_end_at, square_ends, square_ends_of};
pub use state_machine::{
    EdgeRuleSummary, ExecutionPlan, KeepFeatureDispatch, MixedOverlapDispatch, PlanDispatch,
    PlanStage, RuleRefusal, plan_blend_rules, plan_execution, plan_execution_with_policy,
    read_blend_facts,
};
pub use tangent_roll::ROLL_BASIS;
pub use tier3::{
    FullRoundTouchEvent, Gear1Flag, Gear1Verdict, RefinedPlan, SpatialPolicy, Tier3Diagnosis,
    UnreadFact, UnreadReason, UnsolvedCliffEvent, UnsolvedCliffReason, blend_tier3,
    blend_with_options_and_oracle, blend_with_oracle, diagnose_tier3,
};
pub use too_small::{least_round, radius_supported};
pub use touching_faces::TouchingError;
pub use trace::{Run, Trace, TraceEnd, trace, trace_across_seams, trace_past};
pub use turn::SectionMiss;
pub use two_distance::two_distance_conic;
pub use unroll::unrolled_like;
pub use vertex_chamfer::{
    VertexChamfer, VertexChamferRefusal, VertexCorner, VertexCornerEdge, VertexCut, corner_cuts,
    vertex_chamfers, vertex_corner,
};
