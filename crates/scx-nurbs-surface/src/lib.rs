// Written for solidcorex. Apache-2.0.
//! solidcorex layer 2: NURBS surfaces as plain data over `scx-nurbs`.
//!
//! - [`Net`]: a control net in one row-major buffer, row `i` the points of u index `i`;
//! - [`NurbsSurface`]: a validated tensor-product surface in `D` dimensions, polynomial or
//!   rational, on one [`KnotVector`](scx_nurbs::KnotVector) per direction ([`ParamAxis`]);
//! - [`NurbsSurfaceError`]: why a net or a surface cannot be built or evaluated;
//! - evaluation: [`NurbsSurface::point`], [`NurbsSurface::jet`] (the partials to a fixed
//!   total order, a [`scx_num::jet::SurfaceJet`]) and [`NurbsSurface::eval_many`];
//! - enclosures: [`NurbsSurface::partials_over`] and [`NurbsSurface::partials_over_piece`],
//!   every partial to a total order over a box of parameters as intervals, about the point
//!   [`About`] picks;
//! - [`iges`]: IGES entity 128 to and from a surface.
//! - [`bezier`]: the Bézier patches of the knot spans, read off by blossoming with each
//!   coefficient's certified error bound;
//! - [`hull`]: the certified convex-hull ranges of those patches ([`hull::Hulls`]), built
//!   once per surface and kept on it ([`NurbsSurface::hulls`], shared by clones, SD48);
//!   [`bezier::Patch::radial_sq_range`], a patch's certified squared distance from an axis,
//!   exact to rounding on a rational arc about it (PF1846).
//!
//! The knot vectors, their degree cap ([`scx_nurbs::MAX_DEGREE`]), [`scx_nurbs::Approach`]
//! and the homogeneous storage of rational points are `scx-nurbs`'s; this crate adds the
//! tensor product and nothing parallel (research 63 §2.2). A surface that exists is valid:
//! every check runs once, in [`NurbsSurface::new`] or [`NurbsSurface::from_homogeneous`].
//!
//! - [`NurbsSurface::iso`], [`NurbsSurface::restrict`]: the exact iso-curve and the exact piece
//!   over a box of parameters;
//! - [`CompatibleSurfaces`]: surfaces sharing one knot vector and degree along an axis;
//! - [`fair`]: curves and control nets faired to a lower thin-plate energy, the boundary
//!   held (PT31);
//! - [`fit`]: tensor interpolation and least squares at given parameters (CN3);
//! - [`skin`]: the surface through compatible section curves, open or closed, with a
//!   certified bound of how far it misses them (CN4);
//! - [`matching`]: a boundary's control rows moved so it meets another surface's boundary
//!   at G0, G1 or G2, or its own mirror in a plane (PT21); [`Boundary`],
//!   [`NurbsSurface::turned`], [`NurbsSurface::with_points`] and [`Net::row_mut`] are the net
//!   edits it shares with control-point editing;
//! - [`net_edit`]: control-point editing (PT22): the points tied in one surface
//!   ([`NurbsSurface::net_ties`]) and across a seam ([`net_edit::seam_twins`]), points moved
//!   to places and soft moves with a falloff;
//! - [`offset_field`]: a displacement over a surface's parameter box kept apart from it, added
//!   to the surface again after it changed upstream (Edit Face, PF6090);
//! - [`net_check`]: findings on a control net for a client's hints, nearly coincident points
//!   and uneven crease runs ([`NurbsSurface::net_findings`], the pin's `nurbs::net_check`);
//! - [`NurbsSurface::bernstein_over`]: the Bernstein form of one polynomial piece, for the
//!   certificates;
//! - [`NurbsSurface::collapse`], [`NurbsSurface::collapsed`]: the directions an iso-line is
//!   one point along (poles), certified on the control points, and
//!   [`NurbsSurface::pole_normal`], the normal approached at one (PT64);
//! - [`sweeps`]: the swung surface, the translational sweep and the derivative strip of a
//!   vector field, exact nets of curves (R10K5);
//! - [`NurbsSurface::certify_no_fold`]: a continued surface proved not to fold past its
//!   natural domain (PT66);
//! - [`NurbsSurface::remove_knot`], [`NurbsSurface::remove_knots`], [`NurbsSurface::joined`]:
//!   knots removed within a certified bound ([`SurfaceRemoval`]), two surfaces joined along a
//!   side, and [`NurbsSurface::distance_along`], a certified bound on how far apart two
//!   surfaces with paired lines are, and [`NurbsSurface::distance`] for any two;
//! - [`NurbsSurface::extended_side`]: a side extended by a G1, G2 or ruled continuation.
//! - [`constants`]: a surface's size constants for a mesher, chord heights and turning
//!   angles from its control net ([`NurbsSurface::net_constants`]) or a grid of evaluations;
//! - [`NurbsSurface::length_across_side`]: how far a surface runs past one side of a box,
//!   as a certified enclosure ([`across`], PT47).
//! - [`ruled`]: the double curve of a net of degree 1 in `v` (a ruled sheet), certified
//!   over the whole ordered parameter triangle, with its pinches and triple points (PF5490).
//! - [`coincide`]: two nets certified one surface where both are, under an identity or
//!   dihedral map of their parameters, in exact arithmetic (the pin's
//!   `certify_nurbs_full_coincidence`, PF4463).
//!
//! The by-value edits (insertion, elevation, splitting, reversal, swapping, transformation)
//! and the enclosures build on these types (research 63 §2.5 and §2.6, NS3 and NS4).

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

pub mod across;
#[cfg(test)]
mod across_tests;
mod bernstein;
pub mod bezier;
#[cfg(test)]
mod bezier_tests;
pub mod canal;
#[cfg(test)]
mod canal_tests;
pub mod closure;
pub mod coincide;
mod collapse;
mod compatible;
pub mod constants;
#[cfg(test)]
mod construct_tests;
pub mod coons;
mod deviation;
mod edit;
mod enclose;
mod error;
mod eval;
mod eval_over;
mod extend_exact;
mod extend_side;
pub mod fair;
#[cfg(test)]
mod fair_tests;
pub mod fit;
#[cfg(test)]
mod fit_tests;
mod fold;
pub mod hull;
pub mod iges;
mod iso;
mod jets;
pub mod matching;
mod net;
pub mod net_check;
#[cfg(test)]
mod net_check_tests;
pub mod net_edit;
pub mod offset_field;
pub mod parameter_line;
pub mod patch_tree;
pub mod planar_chart;
pub mod pole_factor;
mod radial;
pub mod rebuild;
mod removal;
pub mod rim_coincidence;
pub mod ruled;
pub mod seam_normals;
mod seconds;
pub mod self_cross;
pub mod skin;
#[cfg(test)]
mod skin_tests;
mod slice_gap;
mod slice_scale;
mod step;
mod surface;
pub mod sweeps;
#[cfg(test)]
mod sweeps_tests;
mod toward;
mod turns;
mod weight_zeros;

pub use across::{Across, AcrossError, SideDiameter};
pub use bernstein::BernsteinForm;
pub use canal::{Canal, CanalError, SpineMap};
pub use collapse::{
    Collapse, MEAN_BASIS, ON_RANGE_SLACK, OntoKnots, PoleNormal, PoleNormalRead,
    RATIONAL_BOUND_LEVELS, RowsRounding,
};
pub use compatible::CompatibleSurfaces;
pub use enclose::{About, Expansion};
pub use error::{
    CollapseCause, EnclosureCause, ExtendCause, NetCause, NurbsSurfaceError, RestrictCause,
    WeightCause,
};
pub use extend_exact::{
    ExactContinuity, Growth, MAX_MIRROR_STEPS, SideExtension, SideRows, rows_moved_within,
    square_to, uneven_by,
};
pub use extend_side::{EXTEND_REMOVAL, KNOT_SNAP, MAX_EXTEND_DEPTH, SideContinuity};
pub use fold::{
    CurvedFold, FoldCertificate, MAX_REGULARITY_PATCHES, NotProvedReason, PlanarFold, Regularity,
    TrimSide,
};
pub use jets::Jets;
pub use net::Net;
pub use pole_factor::{CornerTerms, PlaneReading, PoleFactor, SmoothPole};
pub use removal::SurfaceRemoval;
pub use slice_scale::{ScaleCell, SliceScale};
pub use surface::{Boundary, CopySpan, KnotLine, NurbsSurface, ParamAxis, SideOrigin};
pub use toward::{BesidePole, PoleParam};

/// `Result` with [`NurbsSurfaceError`].
pub type Result<T> = core::result::Result<T, NurbsSurfaceError>;

// Every public type is shareable across threads (57 §5.2).
const _: () = {
    const fn ok<T: Send + Sync>() {}
    ok::<Net<[f64; 3]>>();
    ok::<NurbsSurface<3>>();
    ok::<ParamAxis>();
    ok::<Boundary>();
    ok::<matching::Matched>();
    ok::<matching::MatchError>();
    ok::<Jets<'static, 3, 1>>();
    ok::<NurbsSurfaceError>();
    ok::<NetCause>();
    ok::<WeightCause>();
    ok::<EnclosureCause>();
    ok::<About<3>>();
    ok::<Expansion<'static, 3, 2>>();
    ok::<CompatibleSurfaces<3>>();
    ok::<RestrictCause>();
    ok::<fair::FairOptions>();
    ok::<fair::FairReport>();
    ok::<fair::FairError>();
    ok::<BernsteinForm<3>>();
    ok::<fit::SurfaceFitError>();
    ok::<fit::Edge<3>>();
    ok::<skin::Skin<3>>();
    ok::<skin::Skinned<3>>();
    ok::<skin::SkinError>();
    ok::<sweeps::SweepError>();
    ok::<constants::NetConstants>();
    ok::<constants::ConstantsRequest>();
};
