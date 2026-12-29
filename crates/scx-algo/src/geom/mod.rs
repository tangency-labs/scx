// Moved from solidcore `solidcore/crates/solidcore/src/geom/geom_utility.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: `source/SMLib/src/SmGeomUtility.cpp`,
// `source/SMLib/inc/SmGeomUtility.h`. The file is split over several plan units
// (`geom.geom_utility_p1`, `_p2`, ...); each lives in its own submodule.
// Changes: the numbered partitions `p1` and `p2` become modules named by what they hold
// (`plane`, `line`, `polygon`, `fit`); the sort helpers moved to `crate::sort`. The
// matrix helpers, `solve_quadratic_eqn` and `vector_project_to_plane` are not moved: scx-num
// and `crate::polynomial` hold them already. Results unchanged except where each module's
// Deviations say.
//! Free geometric helpers (`smgu_*`): planes, lines and segments, polygons and triangles,
//! best fits.
//!
//! Upstream: `source/SMLib/src/SmGeomUtility.cpp`, `source/SMLib/inc/SmGeomUtility.h`.
//!
//! Where the pin's `smgu_*` functions went:
//!
//! | Upstream | Here |
//! |---|---|
//! | `smgu_IntersectThreePlanes`, `smgu_IntersectTwoPlanes`, `smgu_PlanePointDistance`, `smgu_PointProjectToPlane` | [`plane`] |
//! | `smgu_LinePointDistance`, `smgu_LineClosestPoint`, `smgu_LineLineClosestPoint`, `smgu_LinePlaneIntersect` (both), `smgu_SegmentPointDistance`, `smgu_SegmentPointAngleDegToPerp` | [`line`] |
//! | `smgu_PolygonArea`, `smgu_TriangleAreaSquared`, `smgu_TriangleDecomposition`, `smgu_ParallelogramCrossVectors` | [`polygon`] |
//! | `smgu_BestFitPointToPoints`, `smgu_BestFitLineToPoints`, `smgu_BestFitPlaneToPoints` | [`fit`] |
//! | `smgu_AddSorted`, `smgu_ShellSort_double_array`, `smgu_DoubleLessThan` | [`crate::sort`] |
//! | `smgu_VecTripleProduct`, `smgu_3x3Determinate`, `smgu_3x3Inverse`, `smgu_4x4Determinate`, `smgu_4x4Inverse`, `smgu_4x4Multiply` | `scx_num::small_matrix` (already there) |
//! | `smgu_Determinant3Vectors` | `scx_num::vector3d::Vec3::triple_product` (`a · (b × c)`: the same value, rounded differently from the six-term expansion; `crate::pseudo_box` keeps the six terms where a point on a face must classify as upstream's does) |
//! | `smgu_3x3Copy`, `smgu_4x4Copy` | none: arrays are `Copy` |
//! | `smgu_SolveQuadraticEqn` | [`crate::polynomial::solve_quadratic`] (the pin's is a one-line forward to it) |
//! | `smgu_VectorProjectToPlane` | `scx_num::vector3d::Vec3::project_to_plane` (the same expression) |
//!
//! Not from `smgu_*`: [`ball`] is the smallest ball holding a point set (the pin's
//! `geom::Ball`, Welzl); [`align_321`] is the pin's 3-2-1 datum alignment of measured points
//! (`scan_align`, #14353); [`datum`] holds the pin's construction datums (`geom::datum`, #23716),
//! the planes, lines and points built from other geometry with typed refusals;
//! [`datum_system`] makes one frame of an ordered list of them and says which motions stay free;
//! [`endpoint_incidence`] indexes edge ends for degree-two walks (#25630); [`footprint`]
//! decides whether a path runs through a profile's inside; [`polyline`]
//! thins a 3-D stroke and [`segment_band`] finds where a trace touches an eraser's band (the
//! pin's `geom::polyline` and `geom::segment_band`, #23588). [`paper_line`] measures runs of
//! points on a drawing (SolidCraft's `cad_geom::vec_geom`). [`flat_face`] (a flat face's
//! outline, flush on another or carried onto a plane) and [`plane_gap`] (a shape's distance from
//! an endless plane) are SolidCraft's `cad_geom::plane_geom` (PF5069), and [`loop_flatten`] (nearly
//! flat measured loops put onto their planes) its `cad_geom::loop_flatten` (PF5074). [`chain`]
//! joins curves and joints end to end from their ends alone, SolidCraft's `cad_geom::chain` and
//! `run::joined` (PF5072). [`placement_chain`] proves the range a chain of shifts, turns and fixed
//! placements ends in while its numbers vary, SolidCraft's `cad_geom::placement_chain` (issue 522).
//! [`least_width`] is the least distance between two parallel planes with a set of points between
//! them, proved from both sides (PF11642).

pub mod align_321;
pub mod ball;
pub mod chain;
pub mod cylinder_circle;
pub mod datum;
pub mod datum_system;
pub mod endpoint_incidence;
pub mod fit;
pub mod flat_face;
pub mod footprint;
pub mod least_width;
pub mod line;
pub mod loop_flatten;
pub mod paper_line;
pub mod placement_chain;
pub mod plane;
pub mod plane_gap;
pub mod polygon;
pub mod polyline;
pub mod segment_band;
pub mod triangle;

#[cfg(test)]
mod tests;
