// Written for solidcorex. Apache-2.0.
//! [`Procedural`]: a surface held as its definition (a generator curve revolved about an
//! axis, extruded along a vector, or swept by a screw motion, or a surface carried through a
//! volume map) and the rational net of that definition, built once per value (research 75
//! §13.27, §13.29, §13.63).
//!
//! The definition is the surface: [`Procedural::point`], [`Procedural::jet`] and
//! [`Procedural::eval`] (any [`Ranged`] scalar: `f64` and intervals) read it in closed form.
//! The net is the definition's exact NURBS image, its control data rounded once: every
//! point of the net over its knots' box is within [`Procedural::bound`] of the definition's
//! point at the same `uv` (the rounding of the control data only; each side's own
//! evaluation rounds on top). The calls that need control points (certified boxes and
//! hulls, inversion, `to_nurbs`) read the net inside its box, its bound added where the
//! answer must hold the definition ([`Procedural::net_over`]); outside the box they read
//! the definition.
//!
//! A revolution's and an extrusion's net is the definition's exact NURBS image. A sweep's
//! ([`Sweep`], its [`Motion::Screw`]) is not: its turn is cut into spans at its stations,
//! each an exact rational arc of the turn but not of the lift or the radial law, and its
//! bound adds the certified gap of that approximation ([`Screw::approx`]) to the
//! rounding, so `to_nurbs` refuses it ([`ProceduralError::Inexact`]).
//!
//! A path sweep's ([`Motion::Path`], [`PathMotion`]: a profile carried in a path's
//! rotation-minimising frame, with a twist and an end scale) is `FT7`'s cubic fit of the
//! definition over its domain, aimed at the resolution, its work bounded by `FT7`'s constant
//! cap; where the certificate stops past the aim the net is kept with the bound reached
//! ([`NetProof::Unproven`]). `to_nurbs` refuses it. Its `u` is the path's arc length.
//!
//! An in-volume surface's ([`InVolume`]: a surface through a
//! [`VolumeMap`](crate::VolumeMap) where no rule names an exact image) is a cubic B-spline
//! fitted to the definition over the face's uv box by `approximate`, its bound certified
//! there; `to_nurbs` refuses it too, and it has no net outside that box. Its uv is the base
//! surface's, so a face's pcurves carry over unchanged.
//!
//! An offset ([`Offset`]: any surface moved a distance along its unit normal) is fitted the
//! same way, in the base's uv. Before the fit a curvature enclosure decides the box: where
//! the offset would fold (the distance at or past a principal radius) it is refused
//! ([`ProceduralError::SelfIntersecting`]); where the enclosure cannot decide in its pieces,
//! or the fit ends past its aim, the offset is made [`OffsetProof::Unproven`], its net's
//! bound still certified. A procedural base nests to [`base::MAX_NESTING`] levels.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `SurfOfRevolution` / `SurfOfExtrusion`: the generator, the axis or direction, and a NURB rebuilt on demand under a per-call `NetScope` | [`Definition::Revolution`] / [`Definition::Extrusion`]: the generator's data and the net, built once in [`Procedural::new`], read by every query |
//! | the NURB built from the generator's NURB, its rounding unstated | the net built from exact control data in `f64` and, alongside, in intervals; the gap is [`Procedural::bound`] |
//! | `ProceduralSweep` beside the B-spline wall `sweep::screw` builds, riding on a `Nurbs` surface | [`Definition::Sweep`]: its own arm, the net built from the definition in [`Procedural::new`] |
//! | a deformed face rebuilt as an approximate NURB, its pcurves refitted | [`Definition::InVolume`]: the base, the map and a fitted net with a certified bound, in the base's uv |
//! | `OffsetSurface` over any base, a nested offset folded into one distance and an offset nested twice refused, no fold check | [`Definition::Offset`]: the base, the distance and a fitted net with a certified bound; a fold refused by a curvature enclosure; nesting to three levels |
//! | the generator any curve | a line, a circle or ellipse over any part of a turn (in closed form, PF1758), or a NURBS curve over its domain; a parabola or hyperbola is [`ProceduralError::Generator`] for now |
//!
//! # The uv
//!
//! A revolution's `u` is the turn about the axis in the pin's quarter-arc parameter
//! (63 D13), periodic over `[0, 1]`, `u = 0` at the generator itself; its `v` is the
//! generator's parameter. An extrusion's `u` is the generator's parameter and its `v`
//! multiplies the extrusion vector. A line's and a NURBS curve's parameter is the curve's
//! own; a circle's or ellipse's is the quarter-arc parameter of its angle (a turn over
//! `[0, 1]`, as the torus's `v`), not the curve's radians, so the net is exact in the same
//! uv.
//!
//! A sweep's `u` is the net's parameter across the turn in radians, bounded by its first and
//! last station ([`Screw::turn_at`] is the definition's angle there, equal at the stations);
//! its `v` is the generator's parameter.

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};
use core::fmt;
use std::sync::{Arc, OnceLock};

use scx_curve::Curve;
use scx_curve::arcs::{ArcTrig, Arcs};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Reads, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::eft::two_prod;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::jet::{CurveJet, SurfaceJet};
use scx_num::math::Affine;
use scx_num::ring::Ring;
use scx_num::trig::{Ranged, Trig};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis};

use crate::Pole;
use crate::approximate::{ApproximateError, BoxJet, Ended, NetCells};
use crate::blend::NetError;
use crate::edit::{UvMap, scale_of, similar};
use crate::enclose;
use crate::error::SurfaceError;
use crate::extend::within;
use crate::invert::{self, Closest, Inversion, Periods};
use crate::patch::generator_jets;

pub(crate) mod base;
mod blend;

mod draft;
pub(crate) mod dual;
mod fold;
mod generator_pieces;
mod in_volume;
mod meridian;
pub(crate) mod offset;
mod path;
mod revolved;
mod same_revolution;
mod screw;
mod screwed;
mod series;
mod smoothness;
mod turned_twin;

use base::{Depth, Top};
pub use blend::BlendSurface;
pub use draft::{DraftWall, MAX_DRAFT_PIECES};
use dual::D1;
pub use generator_pieces::{Lines, MAX_WALL_ORDER, TurnSeries};
pub use in_volume::InVolume;
use meridian::Meridian;
pub use meridian::SectionFault;
pub use offset::{
    Coarser, FINE_FIT_LARGEST, FaceRegion, Fold, FoldProof, MAX_FOLD_PIECES, MAX_SUPPORT_SPANS,
    OFFSET_FIT_MOST_BODY_TOLERANCES, OFFSET_FIT_RELATIVE, Offset, OffsetProof, OffsetWritten,
    Place, WholeBox, fit_floor,
};
pub use path::{Carry, PathMotion, RailPiece};
pub use revolved::{
    MAX_PIECES as MAX_REVOLVED_PIECES, NetRevolution, PLANE as REVOLVED_PLANE,
    RECOGNISED as REVOLVED_RECOGNISED, RevolvedError, RevolvedOffset, Turning,
    collapses_everywhere, continued_along_meridian, net_revolution, net_revolution_proved,
    offset_revolved, offset_revolved_rimmed, revolution_axis, turning,
};
pub(crate) use revolved::{longest, net_revolution_proved_paid, revolution_offset};
pub use same_revolution::same_revolution;
pub use screw::{RadialLaw, Screw};
pub use screwed::{
    FlankLine, MeridianError, NetScrew, OverRadii, RECOGNISED as SCREW_RECOGNISED, Rail, ScrewLine,
    ScrewedError, ScrewedOffset, Separator, ThreadGroove, as_screw, as_screw_within,
    continued_along_profile, controls_in_meridian, meridian_rail, net_screw, net_screw_within,
    offset_screwed, screw_line,
};
pub use smoothness::Smoothness;
pub use turned_twin::{Climb, RevolutionTwin, climb, revolution_twin};

/// The turn about a revolution's axis, and a conic generator's angle: four quarter arcs over
/// `[0, 1]`.
pub(crate) const TURN: Arcs = Arcs::turn(1.0);

/// The roundings within which a generator is taken to lie on the axis, or a line to run
/// along the extrusion.
pub(crate) const FLAT: f64 = 16.0 * f64::EPSILON;

/// The most quarter arcs a covering net (`to_nurbs` past the base turn) may span.
const MAX_QUARTERS: i64 = 8;

/// The most control points of a sweep's net.
const MAX_NET_POINTS: usize = 4_000_000;

/// The most Newton steps polishing a sweep's foot on its definition.
const POLISH_STEPS: usize = 8;

// ---------------------------------------------------------------- errors

/// Why a procedural surface cannot be built. Errors follow research 62 §10: a kind, a
/// stable name, a one-frame Display.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ProceduralError {
    /// The generator is a kind not built yet (a parabola or hyperbola branch). `Unsupported`.
    Generator {
        /// The kind's name.
        kind: &'static str,
    },
    /// The generator's range (or an extrusion's `v` range) is a single value, not finite,
    /// past one turn of a conic, or not a NURBS curve's domain.
    /// `Refused`.
    Range {
        /// Its low end.
        min: f64,
        /// Its high end.
        max: f64,
    },
    /// The axis point, the axis or the extrusion vector is not finite, or the net's bound
    /// is not. `Refused`.
    NotFinite,
    /// The axis direction or the extrusion vector is zero. `Refused`.
    ZeroDirection,
    /// Every point of the generator lies on the axis: the revolution is a line. `Refused`.
    OnAxis,
    /// The extrusion runs along the generator's line or in the conic's plane: the surface
    /// is flat or folded. `Refused`.
    Flat,
    /// The net could not be built (overflow, for sizes near the largest double). A context
    /// frame: the cause through [`std::error::Error::source`].
    Net(NurbsSurfaceError),
    /// A radial law with no points, points of different counts, a value not finite, angles
    /// not strictly ascending, or a direction that is zero or not square to the axis; or a
    /// path motion's upright direction that the path's tangent runs along somewhere.
    /// `Refused`.
    Law,
    /// A screw of no pitch and no law: that is a [`Revolution`]. `Refused`.
    ZeroPitch,
    /// A screw's stations leave out an angle of its radial law inside its turn, so a span
    /// would run across the law's break on one stretch. `Refused`.
    UnstationedBreak {
        /// The law's angle, strictly inside the turn, that no station holds.
        angle: f64,
    },
    /// The resolution needs more spans of a screw's turn, or more control points of its
    /// net, than are built. `Exhausted`.
    TooFine {
        /// The spans the turn needed when it stopped.
        spans: usize,
    },
    /// A sweep's or an in-volume surface's net is not its definition's exact image:
    /// `to_nurbs` refuses it. `Unsupported`.
    Inexact {
        /// The net's bound.
        bound: f64,
    },
    /// An in-volume surface's net could not be fitted. A context frame: the cause through
    /// [`std::error::Error::source`].
    Fit(ApproximateError),
    /// An in-volume surface's fit ended past its aim. `Exhausted`.
    NotWithin {
        /// The fit's bound when it stopped.
        bound: f64,
        /// Why the search stopped.
        ended: Ended,
    },
    /// A net given for an offset is not within the bound stated with it: somewhere over the
    /// box it is surely farther from the offset. `Refused`.
    NotAsStated {
        /// The bound stated, in the model's units.
        stated: f64,
        /// The certified bound when the check stopped, past it.
        bound: f64,
    },
    /// A net given for an offset covers more than its base's domain. `Refused`.
    PastBase {
        /// The direction.
        axis: ParamAxis,
    },
    /// An offset folds over its box: at `at` (the base's uv) a factor `1 - k d` of the
    /// offset's area element is not proved positive even as a point ([`Offset`]). `Refused`.
    SelfIntersecting {
        /// The middle of the piece where the fold was found.
        at: Point2,
        /// The least radius of curvature on the offset's side: for a drafted wall's fold about the
        /// least on the piece it was found on, and for an offset's fold the least the pin's wall
        /// search reached over the box (the wall a move must
        /// stay under).
        radius: f64,
        /// The proof `radius` owes: `Some` where it is sampled, not a certified minimum
        /// (an offset's wall search, a drafted wall's estimate, `FoldWall`).
        owed: Option<scx_num::cert::Owed>,
    },
    /// An offset's base has no normal at `at` (the base's uv), a corner of its box or of a
    /// piece of the fold check: its partials there are parallel or zero (a pole), so the
    /// offset is not defined ([`Offset`]). `Refused`.
    NoNormal {
        /// The point without a normal.
        at: Point2,
    },
    /// An offset's base comes to one point at its side `side` only to rounding, and neither its
    /// numbers nor what it was made of say whether that side is a point or a very short edge, whose
    /// normal is another (row `PF7215`; [`Offset`]). `Refused`.
    PoleUnstated {
        /// The side.
        side: scx_nurbs_surface::Boundary,
    },
    /// An offset's fit ended with a cell over which its definition has no finite enclosure:
    /// the base's normal is not proved away from zero there (a pole, or a continuation past
    /// the face that turns back on itself), so the offset is not proved defined over the cell,
    /// whatever the fit ([`Offset`]; PF2625). The first such cell in the fit's order, `u` span
    /// first. `Refused`.
    Unbounded {
        /// The cell, in the base's uv.
        cell: Extent2d,
    },
    /// A chain of bases would hold more offsets than are read ([`Offset`]). `Unsupported`.
    Nested {
        /// The offsets the chain would hold.
        depth: usize,
    },
    /// A path motion's path has a corner: the swept surface is not one smooth surface (a
    /// sweep mitres it into one per smooth run). `Refused`.
    Corner {
        /// The fraction of the path's length at the first corner.
        fraction: f64,
    },
    /// A path motion's end scale is not finite and positive. `Refused`.
    EndScale {
        /// The scale given.
        scale: f64,
    },
    /// A blend's net could not be built or edited ([`BlendNet::edited`]). Its kind.
    BlendNet(NetError),
    /// A drafted wall ruled between offset rows (row `PF2469`) has a row with no proved fit:
    /// the offset folds, needs too many spans or is not proved within the aim
    /// ([`scx_curve::OffsetError::Hermite`]), or the aim is under the rows' rounding. Its
    /// kind. Nothing falls back to another fit.
    DraftRow(scx_curve::CurveError),
    /// A drafted wall's row at a height, close under its fold, for which the speed and the radius of
    /// curvature the body check asks of an edge of its size (test 14's tolerance,
    /// [`scx_curve::bounded_radius_tol`], in the box that is largest however the wall is placed) are
    /// not established. The wall does not fold. Most such rows do turn tighter; the first of them,
    /// just under the bound, would pass the check as they lie. `Refused`.
    TightRow {
        /// The row's height.
        height: f64,
        /// The least radius of curvature the row must keep, mm.
        least: f64,
    },
    /// A screw wall's meridian section is refused ([`SectionFault`]): `Exhausted` where its
    /// fit stopped past its aim, else `Refused`.
    Section(SectionFault),
}

impl ProceduralError {
    /// The kind (62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Generator { .. } | Self::Inexact { .. } | Self::Nested { .. } => {
                ErrorKind::Unsupported
            }
            Self::Range { .. }
            | Self::NotFinite
            | Self::ZeroDirection
            | Self::OnAxis
            | Self::Flat
            | Self::TightRow { .. }
            | Self::Law
            | Self::ZeroPitch
            | Self::UnstationedBreak { .. }
            | Self::Corner { .. }
            | Self::EndScale { .. }
            | Self::NotAsStated { .. }
            | Self::PastBase { .. }
            | Self::SelfIntersecting { .. }
            | Self::NoNormal { .. }
            | Self::PoleUnstated { .. }
            | Self::Unbounded { .. } => ErrorKind::Refused,
            Self::TooFine { .. } | Self::NotWithin { .. } => ErrorKind::Exhausted,
            Self::Net(e) => e.kind(),
            Self::Fit(e) => e.kind(),
            Self::BlendNet(e) => e.kind(),
            Self::DraftRow(e) => e.kind(),
            Self::Section(f) => f.kind(),
        }
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Generator { .. } => "procedural_generator_unsupported",
            Self::Range { .. } => "procedural_range",
            Self::NotFinite => "procedural_not_finite",
            Self::ZeroDirection => "procedural_zero_direction",
            Self::OnAxis => "procedural_on_axis",
            Self::Flat => "procedural_flat",
            Self::Net(_) => "procedural_net",
            Self::Law => "procedural_law",
            Self::ZeroPitch => "procedural_zero_pitch",
            Self::UnstationedBreak { .. } => "procedural_unstationed_break",
            Self::TooFine { .. } => "procedural_too_fine",
            Self::Inexact { .. } => "procedural_not_exact",
            Self::Fit(_) => "procedural_fit",
            Self::NotWithin { .. } => "procedural_not_within",
            Self::NotAsStated { .. } => "procedural_not_as_stated",
            Self::PastBase { .. } => "procedural_past_base",
            Self::SelfIntersecting { .. } => "procedural_self_intersecting",
            Self::NoNormal { .. } => "procedural_no_normal",
            Self::PoleUnstated { .. } => "procedural_pole_unstated",
            Self::Unbounded { .. } => "procedural_unbounded",
            Self::Nested { .. } => "procedural_nested",
            Self::Corner { .. } => "procedural_path_corner",
            Self::EndScale { .. } => "procedural_end_scale",
            Self::BlendNet(_) => "procedural_blend_net",
            Self::DraftRow(_) => "procedural_draft_row",
            Self::TightRow { .. } => "procedural_tight_row",
            Self::Section(f) => f.name(),
        }
    }
}

impl fmt::Display for ProceduralError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Generator { kind } => {
                write!(
                    f,
                    "a {kind} generator is not supported for a procedural surface"
                )
            }
            Self::Range { min, max } => write!(
                f,
                "the range [{min}, {max}] is not a usable range of the generator or extrusion"
            ),
            Self::NotFinite => f.write_str("the axis, extrusion vector or net is not finite"),
            Self::ZeroDirection => f.write_str("the axis or extrusion vector is zero"),
            Self::OnAxis => f.write_str("the generator lies on the axis of revolution"),
            Self::Flat => f.write_str("the extrusion runs within the generator's line or plane"),
            Self::Net(_) => f.write_str("the procedural surface's net could not be built"),
            Self::Law => f.write_str("the radial law is not a usable law for the screw"),
            Self::ZeroPitch => f.write_str("a screw with no pitch and no law is a revolution"),
            Self::UnstationedBreak { angle } => write!(
                f,
                "the screw's stations leave out its radial law's angle {angle} inside the turn"
            ),
            Self::TooFine { spans } => {
                write!(
                    f,
                    "the resolution needs {spans} or more spans of the screw's turn"
                )
            }
            Self::Inexact { bound } => write!(
                f,
                "the net is within {bound} of its definition, not its exact image"
            ),
            Self::Fit(_) => f.write_str("the in-volume surface's net could not be fitted"),
            Self::NotWithin { bound, ended } => write!(
                f,
                "the in-volume surface's fit stopped ({ended}) at {bound}, past its aim"
            ),
            Self::NotAsStated { stated, bound } => write!(
                f,
                "the offset's net is stated to be within {stated} of it and is not (proved within {bound})"
            ),
            Self::PastBase { axis } => {
                write!(
                    f,
                    "the offset's net runs past its base's domain along {axis}"
                )
            }
            Self::SelfIntersecting { at, radius, .. } => write!(
                f,
                "the offset folds at ({}, {}), where the radius of curvature is {radius}",
                at.x, at.y
            ),
            Self::NoNormal { at } => {
                write!(f, "the offset's base has no normal at ({}, {})", at.x, at.y)
            }
            Self::PoleUnstated { side } => write!(
                f,
                "the offset's base is one point at its {side} side only to rounding: it may be a very short edge, and its normal there is not known"
            ),
            Self::Unbounded { cell } => write!(
                f,
                "the offset has no finite enclosure over the base's uv [{}, {}] x [{}, {}]: its normal is not proved nonzero there",
                cell.x_min(),
                cell.x_max(),
                cell.y_min(),
                cell.y_max()
            ),
            Self::Nested { depth } => write!(
                f,
                "a chain of {depth} nested offsets is past the {} read",
                base::MAX_NESTING
            ),
            Self::Corner { fraction } => write!(
                f,
                "the sweep's path has a corner at {fraction} of its length"
            ),
            Self::EndScale { scale } => {
                write!(f, "the end scale {scale} is not finite and positive")
            }
            Self::BlendNet(_) => f.write_str("the blend's net could not be built"),
            Self::DraftRow(_) => f.write_str("a drafted wall's offset row has no proved fit"),
            Self::TightRow { height, least } => write!(
                f,
                "a drafted wall's row at height {height} mm, just short of its fold, is not established to turn no tighter than {least} mm and to keep its speed"
            ),
            Self::Section(cause) => write!(f, "{cause}"),
        }
    }
}

impl std::error::Error for ProceduralError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Net(e) => Some(e),
            Self::Fit(e) => Some(e),
            Self::BlendNet(e) => Some(e),
            Self::DraftRow(e) => Some(e),
            _ => None,
        }
    }
}

// ---------------------------------------------------------------- the generator

/// A generator in closed form, evaluable over any [`Ring`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Closed {
    /// `o + d t`.
    Line { o: Point3, d: Vec3 },
    /// `o + a cos w(t) + b sin w(t)`, `w` the quarter-arc angle of [`TURN`]; `a` and `b` are
    /// conjugate semi-diameters (square and of one length for a circle).
    Conic { o: Point3, a: Vec3, b: Vec3 },
}

impl Closed {
    fn point<T: Ring>(&self, t: T, near: f64) -> Point3<T> {
        match *self {
            Self::Line { o, d } => o.map(T::lift) + d.map(T::lift) * t,
            Self::Conic { o, a, b } => {
                let (c, s) = TURN.cos_sin(t, TURN.piece(near, Approach::Above));
                o.map(T::lift) + a.map(T::lift) * c + b.map(T::lift) * s
            }
        }
    }

    /// [`Self::point`] as a box jet in `u` over `t`, a conic's from its Taylor coefficients
    /// in closed form ([`Arcs::cos_sin_taylor`]).
    fn box_jet<const W: usize>(&self, t: Ivl, near: f64) -> Point3<BoxJet<W>> {
        match *self {
            Self::Line { .. } => self.point(BoxJet::variable(t, 0), near),
            Self::Conic { o, a, b } => {
                let cs = TURN.cos_sin_taylor::<W>(t, TURN.piece(near, Approach::Above));
                let axis = |o: f64, a: f64, b: f64| {
                    let mut x = cs.map(|(c, s)| Ivl::from(a) * c + Ivl::from(b) * s);
                    if let Some(p) = x.first_mut() {
                        *p = Ivl::from(o) + *p;
                    }
                    BoxJet::along_u(x)
                };
                Point3::new(
                    axis(o.x, a.x, b.x),
                    axis(o.y, a.y, b.y),
                    axis(o.z, a.z, b.z),
                )
            }
        }
    }

    fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet<D> {
        match *self {
            Self::Line { o, d } => CurveJet {
                point: o + d * t,
                d: core::array::from_fn(|k| if k == 0 { d } else { Vec3::splat(0.0) }),
            },
            Self::Conic { o, a, b } => {
                let tr = TURN.trig::<D>(t, side);
                let (c, s) = tr.value;
                CurveJet {
                    point: o + a * c + b * s,
                    d: core::array::from_fn(|k| {
                        let (c, s) = tr.nth(k + 1);
                        a * c + b * s
                    }),
                }
            }
        }
    }

    fn reversed(self) -> Self {
        match self {
            Self::Line { o, d } => Self::Line { o, d: -d },
            Self::Conic { o, a, b } => Self::Conic { o, a, b: -b },
        }
    }

    fn transformed(self, m: &Affine) -> Self {
        match self {
            Self::Line { o, d } => Self::Line {
                o: m.apply(o),
                d: m.apply_vec(d),
            },
            Self::Conic { o, a, b } => Self::Conic {
                o: m.apply(o),
                a: m.apply_vec(a),
                b: m.apply_vec(b),
            },
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
enum Shape {
    Closed(Closed),
    Nurbs(Arc<NurbsCurve<3>>),
    /// A screw wall's meridian section: its fit is the net's generator.
    Meridian(Arc<Meridian>),
}

/// A generator over its range: for a conic, any part of one turn of the quarter-arc
/// parameter (whole quarter arcs `[k0 / 4, k1 / 4]`, or an arc of any extent, PF1758); for a
/// NURBS curve, its domain.
#[derive(Debug, Clone, PartialEq)]
struct Profile {
    shape: Shape,
    range: Extent1d,
}

/// The control data of a generator, or of the turn about an axis, in `T`.
pub(crate) struct Controls<T> {
    pub(crate) degree: usize,
    pub(crate) knots: Vec<f64>,
    pub(crate) pts: Vec<Point3<T>>,
    pub(crate) w: Vec<T>,
}

/// The degree, knots and enclosed control points `(w P, w)` of a generator
/// ([`Revolution::generator_in`]).
pub(crate) type HomogeneousControls = (usize, Vec<f64>, Vec<[Ivl; 4]>);

/// The cosine and sine of `k` quarter turns, exactly.
const fn quarter_turn(k: i64) -> (f64, f64) {
    match k.rem_euclid(4) {
        0 => (1.0, 0.0),
        1 => (0.0, 1.0),
        2 => (-1.0, 0.0),
        _ => (0.0, -1.0),
    }
}

/// The standard rational quarter arcs `k0..k1` of the unit circle (63 D13): breaks at the
/// exact quarter points with weight 1, corners at their sums with weight `cos(pi/4)`
/// (`root_half`, its enclosure in intervals); knots `k / 4`, doubled inside.
fn turn_controls<T: Ring>(k0: i64, k1: i64, root_half: T) -> (Vec<f64>, Vec<(T, T, T)>) {
    let at = |k: i64| k as f64 / 4.0;
    let mut knots = vec![at(k0); 3];
    let mut ctrl = Vec::with_capacity(2 * (k1 - k0).unsigned_abs() as usize + 1);
    let one = T::lift(1.0);
    for k in k0..k1 {
        let (c0, s0) = quarter_turn(k);
        let (c1, s1) = quarter_turn(k + 1);
        ctrl.push((T::lift(c0), T::lift(s0), one));
        ctrl.push((T::lift(c0 + c1), T::lift(s0 + s1), root_half));
        if k + 1 < k1 {
            knots.extend([at(k + 1); 2]);
        }
    }
    let (c, s) = quarter_turn(k1);
    ctrl.push((T::lift(c), T::lift(s), one));
    knots.extend([at(k1); 3]);
    (knots, ctrl)
}

/// The arcs of a turn an exact net covers along a direction.
#[derive(Clone, Copy, Debug)]
enum Cover {
    /// The whole quarter arcs `k0..k1` ([`turn_controls`]).
    Quarters(i64, i64),
    /// This range alone, an end a rounding past a break on the arc before it
    /// ([`Arcs::bezier`]).
    Range(Extent1d),
}

/// The unit circle's controls over `cover`: `(knots, (c, s, w))`.
fn cover_controls<T: Ring>(cover: Cover, root_half: T) -> (Vec<f64>, Vec<(T, T, T)>) {
    match cover {
        Cover::Quarters(k0, k1) => turn_controls(k0, k1, root_half),
        Cover::Range(range) => {
            let (knots, ctrl) = TURN.bezier(range.min(), range.max());
            let pad = |x: f64| T::lift(x).join_padded(T::lift(x), ARC_PAD);
            let ctrl = ctrl.iter().map(|&(c, s, w)| (pad(c), pad(s), pad(w)));
            (knots, ctrl.collect())
        }
    }
}

/// The quarter arcs `t` (radians) is a whole number of, to four roundings.
fn quarters_of(t: f64) -> Option<i64> {
    let k = (t / FRAC_PI_2).round();
    let ok = k.abs() < 1e9 && (t - k * FRAC_PI_2).abs() <= 4.0 * f64::EPSILON * t.abs().max(1.0);
    ok.then_some(k as i64)
}

/// The range in the quarter-arc parameter of a conic over the angles `min < max`
/// (radians): whole quarter arcs `k / 4` exactly where both ends are whole quarters (to four
/// roundings), else the parameter of each angle on the turn ([`Arcs::parameter`]); `None`
/// past one turn (PF1758: an arc of any extent keeps the closed form). Angles given as
/// `max = min + 2 pi` exactly, as a caller states a closed conic's whole turn (the curve's
/// own seam, row `PF3013`), are one whole turn from `min`'s parameter, `[lo, lo + 1]`,
/// wherever `min` is: periodic ([`Profile::domain`]). Read from the two angles' own
/// parameters, a turn from an angle off the quarter arcs comes out a rounding past or short
/// of one.
fn conic_range(min: f64, max: f64) -> Option<Extent1d> {
    let at = |t: f64| quarters_of(t).map_or_else(|| TURN.parameter(t), |k| k as f64 / 4.0);
    if max == min + core::f64::consts::TAU {
        let lo = at(min);
        let fits = lo.is_finite() && lo.abs() < 1e9;
        return fits.then(|| Extent1d::new(lo, whole_turn(lo))).flatten();
    }
    let (lo, hi) = (at(min), at(max));
    let fits = lo.is_finite() && hi.is_finite() && lo.abs() < 1e9 && lo < hi && hi - lo <= 1.0;
    fits.then(|| Extent1d::new(lo, hi)).flatten()
}

/// The end of the whole turn of the quarter-arc parameter from `lo`: `lo + 1` as computed,
/// the one value that marks a range a whole turn ([`conic_range`], [`Profile::domain`]).
fn whole_turn(lo: f64) -> f64 {
    lo + 1.0
}

/// Whether `range` is a usable range of a conic generator in the quarter-arc parameter: within
/// one turn (or exactly the whole turn from its start, [`whole_turn`]), finite, not a single
/// value.
fn conic_fits(range: Extent1d) -> bool {
    let (lo, hi) = (range.min(), range.max());
    lo.is_finite()
        && hi.is_finite()
        && lo.abs() < 1e9
        && lo < hi
        && (hi - lo <= 1.0 || hi == whole_turn(lo))
}

/// The exact NURBS image of a conic `o + a cos + b sin` over `range` of the quarter-arc
/// parameter (PF1758), in the same parameter: the quarter arcs' controls ([`Arcs::bezier`],
/// knots at the breaks), each coordinate and weight padded by [`ARC_PAD`] in a ring of ranges
/// for the rounding of their `f64` construction.
fn arc_controls<T: Ring>(o: Point3<T>, a: Vec3, b: Vec3, range: Extent1d) -> Controls<T> {
    let (knots, ctrl) = cover_controls(Cover::Range(range), T::lift(1.0));
    let (a, b) = (a.map(T::lift), b.map(T::lift));
    Controls {
        degree: 2,
        knots,
        pts: ctrl.iter().map(|&(c, s, _)| o + a * c + b * s).collect(),
        w: ctrl.iter().map(|&(_, _, w)| w).collect(),
    }
}

/// The rounding allowed each unit-circle coordinate and weight of a part arc's controls
/// ([`Arcs::bezier`]: a handful of `f64` operations on values of at most 2): 16 roundings.
const ARC_PAD: f64 = 16.0 * f64::EPSILON;

impl Profile {
    /// The generator `curve` over `range` (in the curve's own parameter: radians for a
    /// conic).
    fn new(curve: &Curve, range: Extent1d) -> Result<Self, ProceduralError> {
        let (min, max) = (range.min(), range.max());
        let bad = ProceduralError::Range { min, max };
        if !(min.is_finite() && max.is_finite()) || min >= max {
            return Err(bad);
        }
        let conic = |o: Point3, a: Vec3, b: Vec3| {
            let range = conic_range(min, max).ok_or(bad)?;
            Ok(Self {
                shape: Shape::Closed(Closed::Conic { o, a, b }),
                range,
            })
        };
        match curve {
            Curve::Line(l) => Ok(Self {
                shape: Shape::Closed(Closed::Line {
                    o: l.origin(),
                    d: l.direction(),
                }),
                range,
            }),
            Curve::Circle(c) => {
                let (f, r) = (c.frame(), c.radius().mm());
                let b = r * c.sense().sign();
                conic(f.origin(), f.x().as_vec() * r, f.y().as_vec() * b)
            }
            Curve::Ellipse(e) => {
                let f = e.frame();
                let b = e.semi_y().mm() * e.sense().sign();
                conic(
                    f.origin(),
                    f.x().as_vec() * e.semi_x().mm(),
                    f.y().as_vec() * b,
                )
            }
            Curve::Nurbs(n) => {
                if !n.domain().are_same(&range) {
                    return Err(bad);
                }
                Ok(Self {
                    shape: Shape::Nurbs(Arc::clone(n)),
                    range,
                })
            }
            Curve::Parabola(_) => Err(ProceduralError::Generator { kind: "parabola" }),
            Curve::Hyperbola(_) => Err(ProceduralError::Generator { kind: "hyperbola" }),
            _ => Err(ProceduralError::Generator { kind: "curve" }),
        }
    }

    /// The quarter arcs of a conic's range, where it is whole quarter arcs (not a part arc,
    /// PF1758).
    fn quarters(&self) -> Option<(i64, i64)> {
        match self.shape {
            Shape::Closed(Closed::Conic { .. }) => {
                let (k0, k1) = (4.0 * self.range.min(), 4.0 * self.range.max());
                (k0.fract() == 0.0 && k1.fract() == 0.0).then_some((k0 as i64, k1 as i64))
            }
            _ => None,
        }
    }

    /// The direction's domain: periodic for a conic's whole turn (from any start: whole
    /// quarter arcs, `k1 - k0 = 4`, or [`whole_turn`] from an angle off them), else the range.
    fn domain(&self) -> ParamDomain {
        let whole = match self.quarters() {
            Some((k0, k1)) => k1 - k0 == 4,
            None => {
                matches!(self.shape, Shape::Closed(Closed::Conic { .. }))
                    && self.range.max() == whole_turn(self.range.min())
            }
        };
        if whole {
            ParamDomain::periodic(1.0, self.range.min()).unwrap_or(ParamDomain::Bounded(self.range))
        } else {
            ParamDomain::Bounded(self.range)
        }
    }

    /// The arcs a box over this direction is cut at.
    fn arcs(&self) -> Option<Arcs> {
        matches!(self.shape, Shape::Closed(Closed::Conic { .. })).then_some(TURN)
    }

    /// Whether the generator is a NURBS curve without weights: its reading divides by its knots'
    /// spans alone.
    fn is_plain(&self) -> bool {
        matches!(&self.shape, Shape::Nurbs(n) if !n.is_rational())
    }

    fn point<T: Trig>(&self, t: T, near: f64) -> Point3<T> {
        self.point_on(t, near, Approach::Above)
    }

    /// [`Profile::point`] with a NURBS generator's span at a knot picked by `side`.
    fn point_on<T: Trig>(&self, t: T, near: f64, side: Approach) -> Point3<T> {
        match &self.shape {
            Shape::Closed(c) => c.point(t, near),
            Shape::Nurbs(n) => Point3::from_array(n.point_over(t, side)),
            Shape::Meridian(m) => m.point(t, side),
        }
    }

    /// [`Self::point_on`] as a box jet in `u` over `t`, from above at a knot.
    fn box_jet<const W: usize>(&self, t: Ivl, near: f64) -> Point3<BoxJet<W>> {
        match &self.shape {
            Shape::Closed(c) => c.box_jet(t, near),
            Shape::Nurbs(_) | Shape::Meridian(_) => {
                self.point_on(BoxJet::variable(t, 0), near, Approach::Above)
            }
        }
    }

    /// [`Profile::point`] for `t` inside `piece`, a stretch between two of the generator's
    /// breaks: read on that piece alone, its ends' knots included; undefined where a knot lies
    /// inside it ([`NurbsCurve::point_within`]).
    fn point_within<T: Trig>(&self, t: T, piece: (f64, f64)) -> Point3<T> {
        match &self.shape {
            Shape::Closed(c) => c.point(t, 0.5 * (piece.0 + piece.1)),
            Shape::Nurbs(n) => Point3::from_array(n.point_within(t, piece)),
            Shape::Meridian(m) => m.point_within(t, piece),
        }
    }

    fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet<D> {
        match &self.shape {
            Shape::Closed(c) => c.jet(t, side),
            Shape::Nurbs(n) => match n.jet::<D>(t, side) {
                Ok((p, d)) => CurveJet {
                    point: Point3::from_array(p),
                    d: d.map(Vec3::from_array),
                },
                Err(_) => CurveJet {
                    point: Point3::new(f64::NAN, f64::NAN, f64::NAN),
                    d: [Vec3::splat(f64::NAN); D],
                },
            },
            Shape::Meridian(m) => m.jet::<D>(t, side),
        }
    }

    /// The control data over the range, or (a conic) over the quarter arcs `quarters`.
    fn controls<T: Ring>(&self, root_half: T, over: Option<Cover>) -> Controls<T> {
        self.controls_from(root_half, over, |p| p.map(T::lift))
    }

    /// [`Profile::controls`] with each point the definition states read by `place`: a line's or
    /// conic's origin, a net's control points.
    fn controls_from<T: Ring>(
        &self,
        root_half: T,
        over: Option<Cover>,
        place: impl Fn(Point3) -> Point3<T>,
    ) -> Controls<T> {
        match &self.shape {
            Shape::Closed(Closed::Line { o, d }) => {
                let (lo, hi) = (self.range.min(), self.range.max());
                let at = |t: f64| place(*o) + d.map(T::lift) * T::lift(t);
                Controls {
                    degree: 1,
                    knots: vec![lo, lo, hi, hi],
                    pts: vec![at(lo), at(hi)],
                    w: vec![T::lift(1.0); 2],
                }
            }
            Shape::Closed(Closed::Conic { o, a, b }) => {
                let whole = || self.quarters().map(|(k0, k1)| Cover::Quarters(k0, k1));
                let Some(over) = over.or_else(whole) else {
                    return arc_controls(place(*o), *a, *b, self.range);
                };
                let (knots, ctrl) = cover_controls(over, root_half);
                let (o, a, b) = (place(*o), a.map(T::lift), b.map(T::lift));
                Controls {
                    degree: 2,
                    knots,
                    pts: ctrl.iter().map(|&(c, s, _)| o + a * c + b * s).collect(),
                    w: ctrl.iter().map(|&(_, _, w)| w).collect(),
                }
            }
            Shape::Nurbs(n) => nurbs_controls(n, place),
            Shape::Meridian(m) => nurbs_controls(m.fit(), place),
        }
    }

    /// The same generator run the other way, `G'(-t) = G(t)`, exactly.
    fn reversed(&self) -> Self {
        let shape = match &self.shape {
            Shape::Closed(c) => Shape::Closed(c.reversed()),
            Shape::Nurbs(n) => Shape::Nurbs(Arc::new(n.reversed())),
            Shape::Meridian(m) => Shape::Meridian(Arc::new(m.reversed())),
        };
        let range = Extent1d::new(-self.range.max(), -self.range.min()).unwrap_or(self.range);
        Self { shape, range }
    }

    /// The image under `m`: the control data mapped, the parameter kept. A meridian section
    /// is mapped with its screw ([`Profile::screw_transformed`]).
    fn transformed(&self, m: &Affine) -> Result<Self, SurfaceError> {
        let shape = match &self.shape {
            Shape::Closed(c) => Shape::Closed(c.transformed(m)),
            Shape::Nurbs(n) => {
                let pts = n
                    .points()
                    .iter()
                    .map(|&p| m.apply(Point3::from_array(p)).to_array())
                    .collect();
                let w = n.weights().map(<[f64]>::to_vec);
                let c = NurbsCurve::new(n.knot_vector().clone(), pts, w)
                    .map_err(|_| SurfaceError::MapNotFinite)?;
                Shape::Nurbs(Arc::new(c))
            }
            Shape::Meridian(_) => return Err(SurfaceError::NotSimilar),
        };
        Ok(Self {
            shape,
            range: self.range,
        })
    }

    /// The image under the similarity `m` of scale `scale` of a screw sweep's generator,
    /// `screw` the image's screw: a meridian section mapped and certified again, any other
    /// as [`Profile::transformed`].
    fn screw_transformed(
        &self,
        m: &Affine,
        scale: f64,
        screw: &Screw,
    ) -> Result<Self, SurfaceError> {
        let Shape::Meridian(s) = &self.shape else {
            return self.transformed(m);
        };
        let moved = s
            .transformed(|p| m.apply(p), |v| m.apply_vec(v), scale, screw)
            .map_err(SurfaceError::Procedural)?;
        Ok(Self {
            shape: Shape::Meridian(Arc::new(moved)),
            range: self.range,
        })
    }
}

/// A NURBS curve's control data in `T`, its points read by `place`.
fn nurbs_controls<T: Ring>(n: &NurbsCurve<3>, place: impl Fn(Point3) -> Point3<T>) -> Controls<T> {
    Controls {
        degree: n.degree(),
        knots: n.knots().to_vec(),
        pts: n
            .points()
            .iter()
            .map(|p| place(Point3::from_array(*p)))
            .collect(),
        w: n.weights().map_or_else(
            || vec![T::lift(1.0); n.points().len()],
            |w| w.iter().map(|&w| T::lift(w)).collect(),
        ),
    }
}

// ---------------------------------------------------------------- definitions

/// A generator's own curve, in the form the definition holds it (research 86 CD3): what a
/// writer needs to state a revolution or an extrusion by its definition. The range the
/// definition uses is [`Revolution::range`] or [`Extrusion::range`]; the curve is the whole
/// line, conic or NURBS curve it is part of.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Generator {
    /// The line `origin + direction t`.
    Line {
        /// A point of it.
        origin: Point3,
        /// Its direction, the size of one unit of `t`.
        direction: Vec3,
    },
    /// The conic `origin + a cos t + b sin t` for the angle `t` in radians, `a` and `b`
    /// conjugate semi-diameters (square for a circle or for an ellipse in its own axes,
    /// but not required to be).
    Conic {
        /// Its centre.
        origin: Point3,
        /// The semi-diameter at `t = 0`.
        a: Vec3,
        /// The semi-diameter at `t = pi/2`.
        b: Vec3,
    },
    /// A NURBS curve over its domain.
    Nurbs(Arc<NurbsCurve<3>>),
    /// A screw wall's meridian section (a sweep's only): the profile `source` carried back by
    /// the screw into the half-plane along `radial`, with the fitted generator `fit` (the net's)
    /// and the `aim` it was fitted for, whose distance is certified again when it is read.
    Meridian {
        /// The profile curve, over the stretch the sweep's range names.
        source: Arc<NurbsCurve<3>>,
        /// The unit radial direction of the section's half-plane, square to the axis.
        radial: UnitVec3,
        /// The fitted generator: a polynomial cubic over the stretch.
        fit: Arc<NurbsCurve<3>>,
        /// The distance the fit was asked to meet.
        aim: f64,
    },
}

impl Generator {
    /// The conic `origin + a cos t + b sin t` over the angles `angles` (radians, at most one
    /// turn) as a procedural generator holds it, in closed form at any extent (PF1758): its
    /// range in the definition's own parameter (the quarter-arc parameter, whole quarters
    /// `k / 4` exactly at quarter angles) and its exact NURBS image in that same parameter,
    /// the curve an edge along the generator takes so that the walls' pcurves along it are
    /// lines. Build the surface by [`Sweep::from_generator`] (or the revolution's and the
    /// extrusion's) with the conic and the range.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::NotFinite`] for a centre or semi-diameter that is not finite;
    /// [`ProceduralError::Range`] for angles past one turn or not finite.
    pub fn conic_arc(
        origin: Point3,
        a: Vec3,
        b: Vec3,
        angles: Extent1d,
    ) -> Result<(Self, Extent1d, NurbsCurve<3>), ProceduralError> {
        if !(origin.is_finite() && a.is_finite() && b.is_finite()) {
            return Err(ProceduralError::NotFinite);
        }
        let (min, max) = (angles.min(), angles.max());
        let range = conic_range(min, max).ok_or(ProceduralError::Range { min, max })?;
        let profile = Profile {
            shape: Shape::Closed(Closed::Conic { o: origin, a, b }),
            range,
        };
        let c = profile.controls(FRAC_1_SQRT_2, None);
        let nurbs = KnotVector::new(c.degree, c.knots)
            .ok()
            .and_then(|k| {
                NurbsCurve::new(k, c.pts.iter().map(|p| p.to_array()).collect(), Some(c.w)).ok()
            })
            .ok_or(ProceduralError::NotFinite)?;
        Ok((Self::Conic { origin, a, b }, range, nurbs))
    }
}

impl Profile {
    /// The generator over its range as a NURBS curve, exactly, in the definition's own
    /// parameter (the quarter-arc parameter for a conic): `None` where the controls make no
    /// NURBS curve (a value that is not finite).
    fn nurbs(&self) -> Option<NurbsCurve<3>> {
        let c = self.controls(FRAC_1_SQRT_2, None);
        NurbsCurve::new(
            KnotVector::new(c.degree, c.knots).ok()?,
            c.pts.iter().map(|p| p.to_array()).collect(),
            Some(c.w),
        )
        .ok()
    }

    /// The generator a definition states ([`Generator`]) over `range` in the definition's own
    /// parameter (the quarter-arc parameter for a conic, within one turn): the profile a record states,
    /// rebuilt to the bit.
    fn of_generator(generator: &Generator, range: Extent1d) -> Result<Self, ProceduralError> {
        let (min, max) = (range.min(), range.max());
        let bad = ProceduralError::Range { min, max };
        if !(min.is_finite() && max.is_finite()) || min >= max {
            return Err(bad);
        }
        let shape = match generator {
            Generator::Line { origin, direction } => {
                if !(origin.is_finite() && direction.is_finite()) {
                    return Err(ProceduralError::NotFinite);
                }
                if direction.length() == 0.0 {
                    return Err(ProceduralError::ZeroDirection);
                }
                Shape::Closed(Closed::Line {
                    o: *origin,
                    d: *direction,
                })
            }
            Generator::Conic { origin, a, b } => {
                if !(origin.is_finite() && a.is_finite() && b.is_finite()) {
                    return Err(ProceduralError::NotFinite);
                }
                if !conic_fits(range) {
                    return Err(bad);
                }
                Shape::Closed(Closed::Conic {
                    o: *origin,
                    a: *a,
                    b: *b,
                })
            }
            Generator::Nurbs(n) => {
                if !n.domain().are_same(&range) {
                    return Err(bad);
                }
                Shape::Nurbs(Arc::clone(n))
            }
            // A section needs its screw: [`Sweep::from_generator`] builds it.
            Generator::Meridian { .. } => {
                return Err(ProceduralError::Generator { kind: "meridian" });
            }
        };
        Ok(Self { shape, range })
    }

    fn generator(&self) -> Generator {
        match &self.shape {
            Shape::Closed(Closed::Line { o, d }) => Generator::Line {
                origin: *o,
                direction: *d,
            },
            Shape::Closed(Closed::Conic { o, a, b }) => Generator::Conic {
                origin: *o,
                a: *a,
                b: *b,
            },
            Shape::Nurbs(n) => Generator::Nurbs(Arc::clone(n)),
            Shape::Meridian(m) => Generator::Meridian {
                source: Arc::clone(m.source()),
                radial: m.radial(),
                fit: Arc::clone(m.fit()),
                aim: m.aim(),
            },
        }
    }
}

/// A generator revolved a whole turn about an axis.
#[derive(Debug, Clone, PartialEq)]
pub struct Revolution {
    profile: Profile,
    origin: Point3,
    axis: UnitVec3,
}

/// A generator extruded along a vector: `S(u, v) = G(u) + v along`.
#[derive(Debug, Clone, PartialEq)]
pub struct Extrusion {
    profile: Profile,
    along: Vec3,
    v: Extent1d,
}

/// How a sweep's profile moves: a screw, or a path's rotation-minimising frame.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Motion {
    /// A screw about an axis, with a radial law.
    Screw(Screw),
    /// Along a path of lines, arcs and helices in its rotation-minimising frame, with a
    /// twist and an end scale.
    Path(PathMotion),
}

/// A generator carried by a motion: `S(u, v)` is the generator's point at `v` moved by the
/// motion at `u`.
#[derive(Debug, Clone, PartialEq)]
pub struct Sweep {
    profile: Profile,
    motion: Motion,
}

/// What a procedural surface is. Revolution, extrusion, sweep, a surface carried through a
/// volume map and an offset now; the other procedural kinds join as variants.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Definition {
    /// A surface of revolution.
    Revolution(Revolution),
    /// A surface of linear extrusion.
    Extrusion(Extrusion),
    /// A swept surface.
    Sweep(Sweep),
    /// A surface carried through a volume map with no exact image by rule.
    InVolume(InVolume),
    /// A blend's face: its certified net, the blend its record ([`BlendSurface`]).
    Blend(BlendSurface),
    /// A surface moved along its normal by a distance.
    Offset(Offset),
    /// A generator raised along a direction with each point leaning to its left in
    /// proportion to the height: a drafted extrusion's wall.
    DraftWall(DraftWall),
}

impl Revolution {
    /// `generator` over `range` (its own parameter; radians for a circle or ellipse, whole
    /// quarter turns) revolved about the line through `origin` along `axis`, `u` turning
    /// right-handed about `axis`.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Generator`] (`Unsupported`) for a parabola or hyperbola;
    /// `Refused`: [`ProceduralError::Range`], [`ProceduralError::NotFinite`],
    /// [`ProceduralError::ZeroDirection`] for an axis too short to point, and
    /// [`ProceduralError::OnAxis`] where every control point of the generator is on the axis.
    pub fn new(
        generator: &Curve,
        range: Extent1d,
        origin: Point3,
        axis: Vec3,
    ) -> Result<Self, ProceduralError> {
        if !(origin.is_finite() && axis.is_finite()) {
            return Err(ProceduralError::NotFinite);
        }
        let axis = axis.normalized().ok_or(ProceduralError::ZeroDirection)?;
        Self::checked(Profile::new(generator, range)?, origin, axis)
    }

    /// The revolution of a generator stated as its definition holds it
    /// ([`Revolution::generator`]), over `range` in the definition's own `v`
    /// ([`Revolution::range`]: the quarter-arc parameter for a conic), about the line
    /// through `origin` along the unit `axis`: the definition a record states, rebuilt to the
    /// bit.
    ///
    /// # Errors
    ///
    /// As [`Revolution::new`]; [`ProceduralError::NotFinite`] for a generator or origin that
    /// is not finite, [`ProceduralError::ZeroDirection`] for a line's zero direction, and
    /// [`ProceduralError::Range`] for a conic's range past one turn.
    pub fn from_generator(
        generator: &Generator,
        range: Extent1d,
        origin: Point3,
        axis: UnitVec3,
    ) -> Result<Self, ProceduralError> {
        if !origin.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        Self::checked(Profile::of_generator(generator, range)?, origin, axis)
    }

    /// The revolution of `profile`, refused where every control point is on the axis.
    fn checked(profile: Profile, origin: Point3, axis: UnitVec3) -> Result<Self, ProceduralError> {
        let r = Self {
            profile,
            origin,
            axis,
        };
        let c = r.profile.controls(FRAC_1_SQRT_2, None);
        let (mut off, mut far) = (0.0_f64, 0.0_f64);
        for &g in &c.pts {
            let w = g - origin;
            off = off.max(r.radial(w).length());
            far = far.max(w.length());
        }
        if off <= FLAT * far {
            return Err(ProceduralError::OnAxis);
        }
        Ok(r)
    }

    /// A point of the axis.
    #[must_use]
    pub const fn origin(&self) -> Point3 {
        self.origin
    }

    /// The axis: `u` turns right-handed about it.
    #[must_use]
    pub const fn axis(&self) -> UnitVec3 {
        self.axis
    }

    /// The generator's range in the surface's `v`.
    #[must_use]
    pub const fn range(&self) -> Extent1d {
        self.profile.range
    }

    /// The generator's curve.
    #[must_use]
    pub fn generator(&self) -> Generator {
        self.profile.generator()
    }

    /// The generator over its range as a NURBS curve, exactly: its own net, a line's two
    /// ends, a conic's rational quadratic arcs over its range. `None` where
    /// the controls make no NURBS curve (a value that is not finite).
    #[must_use]
    pub fn generator_nurbs(&self) -> Option<NurbsCurve<3>> {
        self.profile.nurbs()
    }

    /// The most control points [`Self::generator_nurbs`] has, without making it: for a caller that
    /// pays for them first.
    #[must_use]
    pub fn generator_points(&self) -> usize {
        match &self.profile.shape {
            Shape::Closed(Closed::Line { .. }) => 2,
            // a turn at most, in quarters
            Shape::Closed(Closed::Conic { .. }) => 9,
            Shape::Nurbs(n) => n.points().len(),
            Shape::Meridian(m) => m.fit().points().len(),
        }
    }

    /// The generator over its range in the coordinates `f . (p - origin)`, one for each `f` of
    /// `frame`: its degree, its knots, and its control points `(w x, w y, w z, w)`, all enclosed.
    ///
    /// The axis point is taken off what the definition states, a line's or conic's origin or a
    /// net's control points, before anything is added to it, so a lean too small to show in the
    /// coordinates of points far from the world's origin is kept. A net with weights states its
    /// points twice: a point of the curve is read from the stored `w P`
    /// ([`NurbsCurve::weighted_points`]), its derivatives from the stored `P`, and each is the
    /// other rounded. What is returned holds both, `w P - w origin` and `w (P - origin)`.
    /// `None` for a screw's section, which no revolution has.
    pub(crate) fn generator_in(&self, frame: [Vec3<Ivl>; 3]) -> Option<HomogeneousControls> {
        let from = self.origin.map(Ivl::from);
        let stored = match &self.profile.shape {
            Shape::Meridian(_) => return None,
            Shape::Nurbs(n) => n.weights().zip(n.weighted_points()).unwrap_or_default(),
            Shape::Closed(_) => Default::default(),
        };
        let root_half = Ivl::from(0.5).sqrt();
        let c = self.profile.controls_from(root_half, None, |p| {
            Point3::from_array((p.map(Ivl::from) - from).to_array())
        });
        let mut pts: Vec<_> = c
            .pts
            .iter()
            .zip(&c.w)
            .map(|(p, &w)| (p.to_array().map(|x| w * x), w))
            .collect();
        for ((p, _), (&w, q)) in pts.iter_mut().zip(stored.0.iter().zip(stored.1)) {
            for ((x, &h), o) in p.iter_mut().zip(q).zip(self.origin.to_array()) {
                // the product with its error, exactly: far out an enclosure of it hides any lean
                let (whole, rest) = two_prod(w, o);
                *x = x.hull(Ivl::from(h) - Ivl::from(whole) - Ivl::from(rest));
            }
        }
        let framed = pts.into_iter().map(|(p, w)| {
            let [x, y, z] = frame.map(|f| f.dot(Vec3::from_array(p)));
            [x, y, z, w]
        });
        Some((c.degree, c.knots, framed.collect()))
    }

    /// The unit radial direction `g` of the half-plane of the axis that holds the NURBS
    /// curve `c` (the generator, or a piece of it): every control point within `slack` of
    /// that half-plane (off it across, or behind the axis) and every weight positive, so the
    /// curve lies in it (in its points' hull), its distance from the axis `g . (C - origin)`
    /// to `slack`. `g` is the farthest control point's radial direction. `None` otherwise,
    /// or where every control point is on the axis.
    #[must_use]
    pub fn half_plane(&self, c: &NurbsCurve<3>, slack: f64) -> Option<Vec3> {
        if c.weights()
            .is_some_and(|w| w.iter().any(|&x| x.is_nan() || x <= 0.0))
        {
            return None;
        }
        let radial: Vec<Vec3> = c
            .points()
            .iter()
            .map(|&p| self.radial(Point3::from_array(p) - self.origin))
            .collect();
        let far = radial
            .iter()
            .copied()
            .max_by(|p, q| p.length().total_cmp(&q.length()))?;
        let g = far.normalized()?.as_vec();
        let across = self.axis.as_vec().cross(g);
        radial
            .iter()
            .all(|r| r.dot(across).abs() <= slack && r.dot(g) >= -slack)
            .then_some(g)
    }

    /// The turn `u` in `[0, period)` that carries the radial unit `g` to the radial unit `e`
    /// (both square to the axis): the turn's parameter of `e`'s direction seen from `g`, with
    /// no transcendental function (an axis direction exactly).
    #[must_use]
    pub fn turn_to(&self, g: Vec3, e: Vec3) -> f64 {
        let across = self.axis.as_vec().cross(g);
        TURN.of_direction(e.dot(g), e.dot(across))
    }

    /// The turn `u` moved by whole periods into `ue`, to the rounding of its ends (then
    /// clamped into it); `None` where no such copy lies in `ue`.
    #[must_use]
    pub fn turn_within(u: f64, ue: Extent1d) -> Option<f64> {
        let period = TURN.length();
        let slack = 8.0 * f64::EPSILON * (1.0 + ue.min().abs().max(ue.max().abs()));
        let u = u + period * ((ue.min() - slack - u) / period).ceil();
        (u <= ue.max() + slack).then(|| u.clamp(ue.min(), ue.max()))
    }

    /// The point `p` turned to the surface's `u`, as [`Procedural::point`] turns the
    /// generator's.
    #[must_use]
    pub fn turned_point(&self, p: Point3, u: f64) -> Point3 {
        self.turned(u, u, p)
    }

    /// The NURBS curve `c` turned to the surface's `u` (each control point turned as
    /// [`Procedural::point`] turns the generator's: a rigid map commutes with the rational
    /// basis), so the generator turned is the surface's line of `u`. `None` where the turned
    /// points make no curve (a value that is not finite).
    #[must_use]
    pub fn turned_curve(&self, c: &NurbsCurve<3>, u: f64) -> Option<NurbsCurve<3>> {
        let points = c
            .points()
            .iter()
            .map(|&p| self.turned_point(Point3::from_array(p), u).to_array())
            .collect();
        NurbsCurve::new(
            c.knot_vector().clone(),
            points,
            c.weights().map(<[f64]>::to_vec),
        )
        .ok()
    }

    /// The poles: each end of the generator's range whose point lies on the axis, within
    /// `1e-9 (1 + |d|)` of it for its distance `|d|` from the axis's origin (solidcore's
    /// `axis` of a placed revolution); the pole is that point's foot on the axis, where the
    /// line of `u` at that `v` collapses. Lowest `v` first.
    #[must_use]
    pub fn poles(&self) -> Vec<Pole> {
        let range = self.profile.range;
        [range.min(), range.max()]
            .into_iter()
            .filter_map(|v| {
                let d = self.profile.point(v, v) - self.origin;
                let h = d.dot(self.axis.as_vec());
                (self.radial(d).length() <= 1e-9 * (1.0 + d.length())).then_some(Pole {
                    v,
                    point: self.origin + self.axis.as_vec() * h,
                })
            })
            .collect()
    }

    /// Where a line generator meets the axis (within `1e3` epsilons of its size, as
    /// [`crate::intersect_curve`] reads a revolved line as a cone): the cone's apex, its own
    /// parameter there. Past it the surface turns over itself, on the far nappe. `None` for a
    /// conic or NURBS generator, a line parallel or square to the axis, or one skew to it (a
    /// hyperboloid, which has no apex). Row `PF1766`.
    #[must_use]
    pub fn line_apex(&self) -> Option<f64> {
        let Shape::Closed(Closed::Line { o, d }) = self.profile.shape else {
            return None;
        };
        let a = self.axis.as_vec();
        let (rw, rd) = (self.radial(o - self.origin), self.radial(d));
        let dl = d.length();
        let eps = 1e3 * f64::EPSILON;
        if rd.length() <= eps * dl || d.dot(a).abs() <= eps * dl {
            return None;
        }
        let t = -rw.dot(rd) / rd.dot(rd);
        let size = (o - self.origin).length() + dl;
        ((rw + rd * t).length() <= eps * size).then_some(t)
    }

    /// The part of `w` square to the axis.
    fn radial<T: Ring>(&self, w: Vec3<T>) -> Vec3<T> {
        let z = self.axis.as_vec().map(T::lift);
        w - z * w.dot(z)
    }

    /// `g` turned by the angle whose cosine and sine are `(c, s)`:
    /// `g + r (c - 1) + (Z x r) s`, `r` the radial part of `g - O`. Exactly `g` at `(1, 0)`,
    /// and linear in `(c, s)`, so a quarter arc's corner `(1, 1)` gives its control point.
    fn at<T: Ring>(&self, c: T, s: T, g: Point3<T>) -> Point3<T> {
        let z = self.axis.as_vec().map(T::lift);
        let r = self.radial(g - self.origin.map(T::lift));
        g + r * (c - T::lift(1.0)) + z.cross(r) * s
    }

    /// The generator's point `g` turned to the surface's `u`, on the quarter arc of the turn
    /// that holds `near_u`: `S(u, v)` for `g = G(v)` in any [`Ring`] (an enclosure carrying
    /// partials turns them with it).
    pub(crate) fn turned<T: Ring>(&self, u: T, near_u: f64, g: Point3<T>) -> Point3<T> {
        let (c, s) = TURN.cos_sin(u, TURN.piece(near_u, Approach::Above));
        self.at(c, s, g)
    }

    /// `S_u . d` over the box `(u, v)`, on the arc of the turn and the span of the generator that hold
    /// `near`. `S_u = r c' + (Z x r) s'` ([`Self::at`]) and `r = w - Z (w . Z)`, `w = G - O`, so it is
    /// `c' (w . (d - Z (Z . d))) + s' (w . (d x Z))`, whatever the length of `Z` as it is stored. Both
    /// vectors are small where `d` is near the axis, and with them all of it, on a box of any width.
    pub(crate) fn turn_along(&self, (u, v): (Ivl, Ivl), near: Point2, d: Vec3) -> Ivl {
        let arc = TURN.piece(near.x, Approach::Above);
        let (c, s) = TURN.cos_sin(D1::u(u), arc);
        let w = self.profile.point(v, near.y) - self.origin.map(Ivl::from);
        let [z, d] = [self.axis.as_vec(), d].map(|x| x.map(Ivl::from));
        c.du * w.dot(d - z * z.dot(d)) + s.du * w.dot(d.cross(z))
    }
}

impl Extrusion {
    /// `generator` over `range` (its own parameter; radians for a circle or ellipse, whole
    /// quarter turns) swept along `along` for `v` in `v`: `S(u, v) = G(u) + v along`.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Generator`] (`Unsupported`) for a parabola or hyperbola;
    /// `Refused`: [`ProceduralError::Range`] (either range), [`ProceduralError::NotFinite`],
    /// [`ProceduralError::ZeroDirection`] for a zero vector, and [`ProceduralError::Flat`]
    /// for a line generator along `along` or a conic whose plane holds it.
    pub fn new(
        generator: &Curve,
        range: Extent1d,
        along: Vec3,
        v: Extent1d,
    ) -> Result<Self, ProceduralError> {
        Self::checked(Profile::new(generator, range)?, along, v)
    }

    /// The extrusion of a generator stated as its definition holds it
    /// ([`Extrusion::generator`]), over `range` in the definition's own `u`
    /// ([`Extrusion::range`]: the quarter-arc parameter for a conic), along `along` for `v`
    /// in `v`: the definition a record states, rebuilt to the bit.
    ///
    /// # Errors
    ///
    /// As [`Extrusion::new`]; [`ProceduralError::NotFinite`] for a generator that is not
    /// finite, and [`ProceduralError::Range`] for a conic's range that is not 1 to 4 whole
    /// quarter arcs.
    pub fn from_generator(
        generator: &Generator,
        range: Extent1d,
        along: Vec3,
        v: Extent1d,
    ) -> Result<Self, ProceduralError> {
        Self::checked(Profile::of_generator(generator, range)?, along, v)
    }

    /// The extrusion of `profile` along `along` over `v`, both checked, refused where the
    /// generator lies along `along`.
    fn checked(profile: Profile, along: Vec3, v: Extent1d) -> Result<Self, ProceduralError> {
        if !along.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        let (v0, v1) = (v.min(), v.max());
        if !(v0.is_finite() && v1.is_finite()) || v0 >= v1 {
            return Err(ProceduralError::Range { min: v0, max: v1 });
        }
        let len = along.length();
        if len == 0.0 {
            return Err(ProceduralError::ZeroDirection);
        }
        let flat = match profile.shape {
            Shape::Closed(Closed::Line { d, .. }) => {
                d.cross(along).length() <= FLAT * d.length() * len
            }
            Shape::Closed(Closed::Conic { a, b, .. }) => Self::conic_runs_flat(a, b, along),
            Shape::Nurbs(_) | Shape::Meridian(_) => false,
        };
        if flat {
            return Err(ProceduralError::Flat);
        }
        Ok(Self { profile, along, v })
    }

    /// Whether the conic `o + a cos t + b sin t` extruded along `along` runs within its own
    /// plane, to 16 roundings of the angle: the extrusion [`Extrusion::new`] refuses as
    /// [`ProceduralError::Flat`]. Its sweep is then a part of that plane, so a caller decides
    /// up front to write it as plane strips instead.
    #[must_use]
    pub fn conic_runs_flat(a: Vec3, b: Vec3, along: Vec3) -> bool {
        let n = a.cross(b);
        n.dot(along).abs() <= FLAT * n.length() * along.length()
    }

    /// The extrusion vector: `S_v`.
    #[must_use]
    pub const fn along(&self) -> Vec3 {
        self.along
    }

    /// The generator's range in the surface's `u`.
    #[must_use]
    pub const fn range(&self) -> Extent1d {
        self.profile.range
    }

    /// The generator's curve.
    #[must_use]
    pub fn generator(&self) -> Generator {
        self.profile.generator()
    }

    /// The generator over its range as a NURBS curve, exactly, in the surface's own `u` (as
    /// [`Revolution::generator_nurbs`]): its own net, a line's two ends, a conic's rational
    /// quadratic arcs over its range. `None` where the controls make no NURBS curve.
    #[must_use]
    pub fn generator_nurbs(&self) -> Option<NurbsCurve<3>> {
        self.profile.nurbs()
    }

    /// The range of `v`.
    #[must_use]
    pub const fn v_range(&self) -> Extent1d {
        self.v
    }

    /// The generator's point `g` moved to the surface's `v`: `S(u, v)` for `g = G(u)` in any
    /// [`Ring`] (an enclosure carrying partials moves them with it).
    pub(crate) fn at<T: Ring>(&self, v: T, g: Point3<T>) -> Point3<T> {
        g + self.along.map(T::lift) * v
    }

    /// The same extrusion with its generator's seam moved to its parameter `t`: the
    /// generator closed and smooth across its ends, cut at `t` and joined the other way
    /// round ([`NurbsSurface::seam_moved`] on the extrusion's own net, whose `u` lines are the
    /// generator's), over the shifted range (the pin's `surface::spline_seam::spline_seam_at`,
    /// its extrusion arm). The point set is the same.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Generator`] (`Unsupported`) for a line or conic generator, whose
    /// seam is not moved here; [`ProceduralError::Net`] over the move's refusal
    /// ([`NurbsSurfaceError::NotClosed`], [`NurbsSurfaceError::SeamCrease`],
    /// [`NurbsSurfaceError::Edit`] for a `t` not strictly inside the range).
    pub fn seam_moved(&self, t: f64) -> Result<Self, ProceduralError> {
        let Shape::Nurbs(g) = &self.profile.shape else {
            return Err(ProceduralError::Generator {
                kind: "line or conic",
            });
        };
        // The generator's net and the same moved by `along`: degree 1 across.
        let rows = g.points().len();
        let mut pts = Vec::with_capacity(2 * rows);
        for p in g.points() {
            let p = Point3::from_array(*p);
            pts.extend([p.to_array(), (p + self.along).to_array()]);
        }
        let w = g
            .weights()
            .map(|w| Net::new(rows, 2, w.iter().flat_map(|&x| [x, x]).collect()))
            .transpose()
            .map_err(ProceduralError::Net)?;
        let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(|cause| {
            ProceduralError::Net(NurbsSurfaceError::Edit {
                axis: ParamAxis::V,
                cause,
            })
        })?;
        let net = Net::new(rows, 2, pts).map_err(ProceduralError::Net)?;
        let moved = NurbsSurface::new(g.knot_vector().clone(), across, net, w)
            .and_then(|s| s.seam_moved(ParamAxis::U, t))
            .and_then(|s| s.iso(ParamAxis::V, 0.0))
            .map_err(ProceduralError::Net)?;
        let range = moved.domain();
        Self::new(&Curve::Nurbs(Arc::new(moved)), range, self.along, self.v)
    }
}

impl Sweep {
    /// `generator` over `range` (its own parameter; radians for a circle or ellipse, whole
    /// quarter turns) carried by `motion`: `S(u, v)` the generator's point at `v` moved by
    /// the motion at `u`.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Generator`] (`Unsupported`) for a parabola or hyperbola;
    /// `Refused`: [`ProceduralError::Range`], and [`ProceduralError::OnAxis`] where every
    /// control point of the generator is on a screw's axis and no law moves it off;
    /// [`ProceduralError::TooFine`] (`Exhausted`) for a net of more than 4 000 000 control
    /// points.
    pub fn new(
        generator: &Curve,
        range: Extent1d,
        motion: impl Into<Motion>,
    ) -> Result<Self, ProceduralError> {
        Self::checked(Profile::new(generator, range)?, motion.into())
    }

    /// The sweep of a generator stated as its definition holds it ([`Sweep::generator`]),
    /// over `range` in the definition's own `v` ([`Sweep::range`]: the quarter-arc parameter
    /// for a conic, within one turn), carried by `motion`: the definition a record states, rebuilt
    /// to the bit.
    ///
    /// # Errors
    ///
    /// As [`Sweep::new`]; [`ProceduralError::NotFinite`] for a generator that is not
    /// finite, [`ProceduralError::ZeroDirection`] for a line's zero direction, and
    /// [`ProceduralError::Range`] for a conic's range past one turn.
    pub fn from_generator(
        generator: &Generator,
        range: Extent1d,
        motion: impl Into<Motion>,
    ) -> Result<Self, ProceduralError> {
        let motion = motion.into();
        if let Generator::Meridian {
            source,
            radial,
            fit,
            aim,
        } = generator
        {
            let Motion::Screw(screw) = &motion else {
                return Err(ProceduralError::Generator { kind: "meridian" });
            };
            let m = Meridian::restored(
                Arc::clone(source),
                range,
                screw,
                *radial,
                Arc::clone(fit),
                *aim,
            )?;
            return Self::meridian_of(m, range, motion);
        }
        Self::checked(Profile::of_generator(generator, range)?, motion)
    }

    /// The screw sweep of the meridian section of `source` over `stretch` (its own
    /// parameter, the sweep's `v`) about the unit `radial` direction, square to the screw's
    /// axis: the wall the screw makes of the profile, in the chart where the profile is
    /// carried back into the half-plane along `radial` (a regular chart where the motion runs
    /// along the profile, which the profile's own chart is not). The section's fit is held
    /// within `aim` of it; the net's bound adds it to the screw's. The section is continued
    /// past each end of `stretch` until it stands `reach` from that end's point (past the
    /// source's domain, its end piece's polynomial): the sweep's `v` range is the grown
    /// stretch, so a face ending at `stretch` has its surface beyond its sides, and the
    /// stretch's ends are nodes of the fit (their rows are the section's helices).
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Section`] for a section refused ([`SectionFault`]); those of
    /// [`Sweep::new`].
    pub fn meridian(
        source: &NurbsCurve<3>,
        stretch: Extent1d,
        radial: UnitVec3,
        aim: f64,
        reach: f64,
        screw: Screw,
    ) -> Result<Self, ProceduralError> {
        let m = Meridian::new(source, stretch, &screw, radial, aim, reach)?;
        let range = m.fit().domain();
        Self::meridian_of(m, range, Motion::Screw(screw))
    }

    fn meridian_of(m: Meridian, range: Extent1d, motion: Motion) -> Result<Self, ProceduralError> {
        Self::checked(
            Profile {
                shape: Shape::Meridian(Arc::new(m)),
                range,
            },
            motion,
        )
    }

    /// Where the definition changes its formula, by `u` and `v`, increasing: the motion's joints (a
    /// path's pieces', a screw's inner stations) and the profile's breaks inside its range. A joint may
    /// be outside the domain. The net has a knot at each joint in it, none for a break, and more of
    /// its own where the fit asked for them.
    pub(crate) fn breaks(&self) -> [Vec<f64>; 2] {
        let (joints, _) = path::motion_joints(&self.motion);
        [joints, path::profile_breaks(&self.profile)]
    }

    /// `[S_u . d, S_v . d, S_u . e, S_v . e]` over the box `[u, v]` inside one piece of the
    /// definition, by the mean value from its middle, `mid` in `u`. A path's motion is a map
    /// `b(u) + A(u) (g - g0)`, so with `q = w A` each partial along `w` is a sum of `q`'s
    /// derivatives in `u` alone times the profile's in `v` alone. `None` for another motion or
    /// profile, and where the box is not inside one piece.
    // perf: a sixth of what the second partials took in a dual of both parameters
    pub(crate) fn slopes_over(
        &self,
        [u, v]: [Ivl; 2],
        mid: f64,
        along: [Vec3<Ivl>; 2],
    ) -> Option<[Ivl; 4]> {
        let (Motion::Path(m), Shape::Nurbs(n)) = (&self.motion, &self.profile.shape) else {
            return None;
        };
        // the mean value is one piece's: a middle rounded to an end is maybe the next one's
        if !(u.lo < mid && mid < u.hi) {
            return None;
        }
        let [over, middle] = m.along([u, Ivl::from(mid)], along)?;
        let start = m.start.map(Ivl::from).to_vec();
        let ([g, g1, g2], (v_mid, [g_mid, g1_mid])) = generator_jets(n, v)?;
        let (h, h_mid) = (g - start, g_mid - start);
        let (du, dv) = (u - Ivl::from(mid), v - Ivl::from(v_mid));
        // both hold it
        let meet = |a: Ivl, b: Ivl| {
            if a.lo <= b.hi && b.lo <= a.hi {
                Ivl::new(a.lo.max(b.lo), a.hi.min(b.hi))
            } else {
                a
            }
        };
        let read = |k: usize| {
            let (([b1, b2], [q, q1, q2]), ([b1_mid, _], [q_mid, q1_mid, _])) =
                (*over.get(k)?, *middle.get(k)?);
            let across = q1.dot(g1);
            let su = b1_mid + q1_mid.dot(h_mid) + (b2 + q2.dot(h)) * du + across * dv;
            let sv = q_mid.dot(g1_mid) + across * du + q.dot(g2) * dv;
            Some([meet(su, b1 + q1.dot(h)), meet(sv, q.dot(g1))])
        };
        let ([ud, vd], [ue, ve]) = (read(0)?, read(1)?);
        let all = [ud, vd, ue, ve];
        all.iter().all(|x| x.is_finite()).then_some(all)
    }

    /// The certified distance of a meridian section's fit from the section; `None` for any
    /// other generator.
    #[must_use]
    pub fn section_bound(&self) -> Option<f64> {
        match &self.profile.shape {
            Shape::Meridian(m) => Some(m.bound()),
            _ => None,
        }
    }

    /// The sweep of `profile` by `motion`, its screw checked.
    fn checked(profile: Profile, motion: Motion) -> Result<Self, ProceduralError> {
        let c = profile.controls(FRAC_1_SQRT_2, None);
        match &motion {
            Motion::Screw(s) => {
                let k = s.axis().as_vec();
                let (mut off, mut far) = (0.0_f64, 0.0_f64);
                for &g in &c.pts {
                    let w = g - s.origin();
                    off = off.max((w - k * w.dot(k)).length());
                    far = far.max(w.length());
                }
                let moved = s.law().is_some_and(|l| !l.is_nought());
                if off <= FLAT * far && !moved {
                    return Err(ProceduralError::OnAxis);
                }
                let rows = 2 * s.spans() + 1;
                if rows.saturating_mul(c.pts.len()) > MAX_NET_POINTS {
                    return Err(ProceduralError::TooFine { spans: s.spans() });
                }
            }
            // The fit's cap bounds its net; nothing more to check here.
            Motion::Path(_) => {}
        }
        Ok(Self { profile, motion })
    }

    /// The motion.
    #[must_use]
    pub const fn motion(&self) -> &Motion {
        &self.motion
    }

    /// The generator's range in the surface's `v`.
    #[must_use]
    pub const fn range(&self) -> Extent1d {
        self.profile.range
    }

    /// The generator's curve.
    #[must_use]
    pub fn generator(&self) -> Generator {
        self.profile.generator()
    }

    /// The generator over its range as a NURBS curve, exactly, as
    /// [`Revolution::generator_nurbs`] gives it.
    #[must_use]
    pub fn generator_nurbs(&self) -> Option<NurbsCurve<3>> {
        self.profile.nurbs()
    }

    /// A path sweep placed by a map ([`Procedural::transformed`]): the same sweep with no
    /// placement, and the placement (the identity for one never moved). `None` for a screw
    /// sweep. The records of a moved or patterned path sweep hold the two, and
    /// [`Procedural::placed_path`] puts them together again.
    #[must_use]
    pub fn unplaced(&self) -> Option<(Self, Affine)> {
        let m = self.path()?;
        let sweep = Self {
            profile: self.profile.clone(),
            motion: Motion::Path(m.unplaced()),
        };
        Some((sweep, *m.place()))
    }

    /// A path sweep over a range of `u` that covers `u`: its path run on past its ends by its
    /// own definition, as [`extend`](crate::extend) carries a wall on (row PF7718). The same
    /// sweep where its range covers `u` already, and for a screw sweep, whose range is its
    /// stations'.
    ///
    /// # Errors
    ///
    /// `Refused`: [`ProceduralError::NotFinite`] for an end of `u` not finite;
    /// [`ProceduralError::EndScale`] where the scale does not stay positive so far on;
    /// [`ProceduralError::Law`] for an upright carry run on along a helix.
    pub fn run_on(self, u: Extent1d) -> Result<Self, ProceduralError> {
        let on = match self.path() {
            Some(m) => m.spanned_to(u)?,
            None => None,
        };
        Ok(match on {
            Some(m) => Self {
                motion: Motion::Path(m),
                ..self
            },
            None => self,
        })
    }

    /// Whether `self` and `other`, two path sweeps, are equal once each is run on over the
    /// other's range.
    pub(crate) fn one_run(&self, other: &Self) -> bool {
        let (Some(m), Some(n)) = (self.path(), other.path()) else {
            return false;
        };
        self.profile.one_run(&other.profile) && m.one_run(n)
    }

    const fn screw(&self) -> Option<&Screw> {
        match &self.motion {
            Motion::Screw(s) => Some(s),
            Motion::Path(_) => None,
        }
    }

    const fn path(&self) -> Option<&PathMotion> {
        match &self.motion {
            Motion::Path(m) => Some(m),
            Motion::Screw(_) => None,
        }
    }
}

impl From<Screw> for Motion {
    fn from(s: Screw) -> Self {
        Self::Screw(s)
    }
}

impl From<Offset> for Definition {
    fn from(o: Offset) -> Self {
        Self::Offset(o)
    }
}

impl From<DraftWall> for Definition {
    fn from(w: DraftWall) -> Self {
        Self::DraftWall(w)
    }
}

impl From<PathMotion> for Motion {
    fn from(m: PathMotion) -> Self {
        Self::Path(m)
    }
}

impl From<InVolume> for Definition {
    fn from(v: InVolume) -> Self {
        Self::InVolume(v)
    }
}

impl From<BlendSurface> for Definition {
    fn from(b: BlendSurface) -> Self {
        Self::Blend(b)
    }
}

impl From<Sweep> for Definition {
    fn from(s: Sweep) -> Self {
        Self::Sweep(s)
    }
}

impl From<Revolution> for Definition {
    fn from(r: Revolution) -> Self {
        Self::Revolution(r)
    }
}

impl From<Extrusion> for Definition {
    fn from(e: Extrusion) -> Self {
        Self::Extrusion(e)
    }
}

// ---------------------------------------------------------------- the net

/// A net's control data in `T`: rows along `u`, row-major.
struct NetData<T> {
    ku: (usize, Vec<f64>),
    kv: (usize, Vec<f64>),
    cols: usize,
    pts: Vec<Point3<T>>,
    w: Vec<T>,
}

/// The definition's control net in `T`, over its range or over the quarter arcs `uq`, `vq`
/// of its periodic directions.
fn net_data<T: Trig>(
    def: &Definition,
    root_half: T,
    uq: Option<Cover>,
    vq: Option<Cover>,
) -> NetData<T> {
    match def {
        Definition::Revolution(r) => {
            let (knots, turn) = cover_controls(uq.unwrap_or(Cover::Quarters(0, 4)), root_half);
            let g = r.profile.controls(root_half, vq);
            let mut pts = Vec::with_capacity(turn.len() * g.pts.len());
            let mut w = Vec::with_capacity(pts.capacity());
            for &(c, s, wu) in &turn {
                for (&p, &wv) in g.pts.iter().zip(&g.w) {
                    pts.push(r.at(c, s, p));
                    w.push(wu * wv);
                }
            }
            NetData {
                ku: (2, knots),
                kv: (g.degree, g.knots),
                cols: g.pts.len(),
                pts,
                w,
            }
        }
        Definition::Extrusion(e) => {
            let g = e.profile.controls(root_half, uq);
            let (v0, v1) = (e.v.min(), e.v.max());
            let mut pts = Vec::with_capacity(2 * g.pts.len());
            let mut w = Vec::with_capacity(pts.capacity());
            for (&p, &wu) in g.pts.iter().zip(&g.w) {
                pts.push(e.at(T::lift(v0), p));
                pts.push(e.at(T::lift(v1), p));
                w.extend([wu, wu]);
            }
            NetData {
                ku: (g.degree, g.knots),
                kv: (1, vec![v0, v0, v1, v1]),
                cols: 2,
                pts,
                w,
            }
        }
        Definition::Sweep(Sweep {
            profile,
            motion: Motion::Screw(screw),
        }) => {
            let g = profile.controls(root_half, vq);
            let (knots, pts, w) = screw.rows(&g.pts, &g.w);
            NetData {
                ku: (2, knots),
                kv: (g.degree, g.knots),
                cols: g.pts.len(),
                pts,
                w,
            }
        }
        // No closed-form net: `build` takes the fit the definition holds, and a path
        // sweep's is fitted in `Procedural::new`.
        Definition::InVolume(_)
        | Definition::Blend(_)
        | Definition::Offset(_)
        | Definition::DraftWall(_)
        | Definition::Sweep(Sweep {
            motion: Motion::Path(_),
            ..
        }) => NetData {
            ku: (0, Vec::new()),
            kv: (0, Vec::new()),
            cols: 0,
            pts: Vec::new(),
            w: Vec::new(),
        },
    }
}

/// Each pole of revolution `r` ([`Revolution::poles`]: an end of the generator on the axis)
/// with the one point its net has there: the first of the end's column in `held`, the net over
/// the whole turn and generator (row PF3210). Turned in `f64`, an end that is on the axis only
/// to within rounding gives copies spread by that rounding (2e-11 at 2e5 mm), a net whose side
/// is nearly but not one point, which a reader of the net (a STEP file of the body) takes for a
/// nearly singular side. An end whose copies are further apart than the pole's own test of the
/// first is no pole of the net: a rim just inside [`Revolution::poles`]' reach, whose opposite
/// copies are twice its radius apart, or a generator whose first control point is not its end.
///
/// Only the whole column decides: over a part of the turn a rim's copies are nearer each other
/// than its size (review 1227H), and joining them would move its points.
fn net_poles(r: &Revolution, held: &NetData<f64>) -> Vec<(f64, Point3)> {
    let (range, cols) = (r.profile.range, held.cols);
    let one = |pole: &Pole| {
        let col = end_column(pole.v, range, cols)?;
        let first = *held.pts.get(col)?;
        let reach = 1e-9 * (1.0 + (first - r.origin).length());
        held.pts
            .chunks(cols.max(1))
            .filter_map(|row| row.get(col))
            .all(|p| (*p - first).length() <= reach)
            .then_some((pole.v, first))
    };
    r.poles().iter().filter_map(one).collect()
}

/// The column of a net of `cols` columns over `range` along the generator that is its end `v`.
fn end_column(v: f64, range: Extent1d, cols: usize) -> Option<usize> {
    if v == range.min() {
        Some(0)
    } else if v == range.max() {
        cols.checked_sub(1)
    } else {
        None
    }
}

/// Makes each of `poles` ([`net_poles`]) that ends `range`, the net `f`'s own along the
/// generator, its one point in every row of `f`. The rows are turned copies of that end, within
/// the pole's test of its point, and the gap from the exact net that [`build`] bounds holds the
/// move.
fn join_poles(poles: &[(f64, Point3)], range: Extent1d, f: &mut NetData<f64>) {
    let cols = f.cols;
    for &(v, at) in poles {
        let Some(col) = end_column(v, range, cols) else {
            continue;
        };
        for row in f.pts.chunks_mut(cols.max(1)) {
            if let Some(p) = row.get_mut(col) {
                *p = at;
            }
        }
    }
}

/// The net in `f64` and the bound of its gap from the exact net, over the given quarter
/// arcs (`None`: the range).
///
/// With `P~, w~` the rounded control data and `P, W` the exact, the net's point is a
/// convex combination of the `P~` (with the weights `N w~`) inside its knots' box, so
/// `|S~ - S| <= delta + eps / (1 - eps) D`, for `delta` the largest `|P~ - P|`, `eps` the
/// largest `|w~ / W - 1|` and `D` a bound on the exact points' spread (research 75 §13.27).
/// The effective `P~` is the net's own homogeneous point over its weight, so the rounding of
/// `w~ P~` is in `delta`. All of it in outward intervals, the upper end taken. A sweep's
/// exact net is within [`Screw::approx`] of its definition, which the bound adds. An
/// in-volume definition's net is the fit it holds, with its certified bound.
fn build(
    def: &Definition,
    uq: Option<Cover>,
    vq: Option<Cover>,
) -> Result<(Arc<NurbsSurface<3>>, f64), ProceduralError> {
    // A fitted definition holds its net already: the surface shares it (AR-6), no copy.
    match def {
        Definition::InVolume(v) => return Ok((Arc::clone(v.shared_net()), v.bound())),
        Definition::Offset(o) => return Ok((Arc::clone(o.shared_net()), o.bound())),
        Definition::Blend(b) => return Ok((Arc::clone(b.shared_net()), b.bound())),
        _ => {}
    }
    let mut f = net_data::<f64>(def, FRAC_1_SQRT_2, uq, vq);
    if let Definition::Revolution(r) = def {
        let over = match vq {
            None => Some(r.profile.range),
            Some(Cover::Range(over)) => Some(over),
            Some(Cover::Quarters(..)) => None,
        };
        if let Some(over) = over {
            let poles = if uq.is_none() && vq.is_none() {
                net_poles(r, &f)
            } else if r.poles().is_empty() {
                Vec::new()
            } else {
                net_poles(r, &net_data::<f64>(def, FRAC_1_SQRT_2, None, None))
            };
            join_poles(&poles, over, &mut f);
        }
    }
    let x = net_data::<Ivl>(def, Ivl::from(0.5).sqrt(), uq, vq);
    let rational = f.w.iter().any(|&w| w != 1.0);
    let (mut d2, mut eps) = (Ivl::from(0.0), 0.0_f64);
    let mut hull: Option<[Ivl; 3]> = None;
    for ((p, &w), (q, &wx)) in f.pts.iter().zip(&f.w).zip(x.pts.iter().zip(&x.w)) {
        let eff = |c: f64| {
            if rational {
                Ivl::from(c * w) / Ivl::from(w)
            } else {
                Ivl::from(c)
            }
        };
        let e = [eff(p.x) - q.x, eff(p.y) - q.y, eff(p.z) - q.z];
        let e2 = e.iter().fold(Ivl::from(0.0), |s, c| {
            let m = Ivl::from(c.mag());
            s + m * m
        });
        d2 = Ivl::new(d2.lo.max(e2.lo), d2.hi.max(e2.hi));
        eps = eps.max((Ivl::from(w) / wx - Ivl::from(1.0)).mag());
        let qa = [q.x, q.y, q.z];
        hull = Some(match hull {
            None => qa,
            Some(h) => [h[0].hull(qa[0]), h[1].hull(qa[1]), h[2].hull(qa[2])],
        });
    }
    let delta = Ivl::from(d2.hi).sqrt();
    let spread = hull.map_or_else(
        || Ivl::from(0.0),
        |h| {
            h.iter().fold(Ivl::from(0.0), |s, c| {
                let wdt = Ivl::from(c.hi) - Ivl::from(c.lo);
                s + wdt * wdt
            })
        },
    );
    let dm = Ivl::from(spread.hi).sqrt() + delta + delta;
    let e = Ivl::from(eps);
    // A meridian section's fit adds its distance from the section: the screw moves both
    // rigidly, so the two gaps add.
    let approx = match def {
        Definition::Sweep(s) => {
            s.screw().map_or(0.0, Screw::approx) + s.section_bound().unwrap_or(0.0)
        }
        _ => 0.0,
    };
    let bound = (delta + e / (Ivl::from(1.0) - e) * dm + Ivl::from(approx)).hi;
    if !(bound.is_finite() && eps < 1.0) {
        return Err(ProceduralError::NotFinite);
    }
    let net_err = ProceduralError::Net;
    let knots = |axis, (deg, k): (usize, Vec<f64>)| {
        KnotVector::new(deg, k)
            .map_err(|cause| net_err(NurbsSurfaceError::BadKnots { axis, cause }))
    };
    let ku = knots(ParamAxis::U, f.ku)?;
    let kv = knots(ParamAxis::V, f.kv)?;
    let rows = f.pts.len() / f.cols.max(1);
    let pts =
        Net::new(rows, f.cols, f.pts.iter().map(|p| p.to_array()).collect()).map_err(net_err)?;
    let w = if rational {
        Some(Net::new(rows, f.cols, f.w).map_err(net_err)?)
    } else {
        None
    };
    let net = NurbsSurface::new(ku, kv, pts, w).map_err(net_err)?;
    Ok((Arc::new(net), bound))
}

// ---------------------------------------------------------------- the surface

/// A procedural surface: its [`Definition`] and the definition's exact net, built once
/// (research 75 §13.27). See the module docs for which calls read which.
#[derive(Clone)]
pub struct Procedural {
    def: Definition,
    /// Shared with the definition's own net where it holds one (an offset, in-volume or
    /// blend fit), and with every [`crate::read_as`] read of the surface (AR-6).
    net: Arc<NurbsSurface<3>>,
    bound: f64,
    ended: Ended,
    /// How many stored numbers one evaluation of the definition may read
    /// ([`Procedural::reads`]), counted once from a base's own count: a function of `def`.
    reads: usize,
    /// [`Procedural::domain`], taken once from a base's own: a function of `def`, so a reversed
    /// surface keeps its reversed definition's.
    domain: UvDomain,
    /// What building the definition again is known to give ([`Procedural::rebuilds_exactly`]).
    rebuilt: Rebuilt,
    /// The proved gap of a net whose bound is an estimate, once asked for
    /// ([`Procedural::proved_gap`]): knowledge about the value, no part of it.
    proved: Proved,
}

/// [`Procedural::proved_gap`]'s answer, kept with the work it took: a later ask is charged the
/// same, so nothing depends on whether an earlier one ran.
#[derive(Debug, Clone, Copy)]
struct ProvedGap {
    gap: f64,
    work: u64,
}

/// What has been proved of a net whose bound is an estimate: its whole gap, and the gap over each
/// of its cells asked for ([`Procedural::proved_gap_about`]).
#[derive(Debug, Clone, Default)]
struct Proved {
    whole: OnceLock<ProvedGap>,
    cells: OnceLock<Option<ProvedCells>>,
}

/// The pieces of a net and the proved gap of each asked for.
#[derive(Debug, Clone)]
struct ProvedCells {
    cells: NetCells,
    gaps: Box<[OnceLock<ProvedGap>]>,
}

/// [`Procedural::domain`] of a definition being made; a base gives the one it keeps.
fn domain_of(def: &Definition) -> UvDomain {
    match def {
        Definition::Revolution(r) => UvDomain::new(
            ParamDomain::periodic(1.0, 0.0).unwrap_or(ParamDomain::Unbounded),
            r.profile.domain(),
        ),
        Definition::Extrusion(e) => UvDomain::new(e.profile.domain(), ParamDomain::Bounded(e.v)),
        Definition::Sweep(s) => {
            let u = match &s.motion {
                Motion::Screw(m) => m.turn(),
                Motion::Path(m) => m.turn(),
            };
            UvDomain::new(ParamDomain::Bounded(u), s.profile.domain())
        }
        Definition::InVolume(iv) => iv.domain(),
        Definition::Blend(b) => b.domain(),
        Definition::Offset(o) => o.domain(),
        Definition::DraftWall(w) => {
            let u = w.turn().unwrap_or_else(|| w.profile.domain());
            UvDomain::new(u, ParamDomain::Bounded(w.heights()))
        }
    }
}

/// The surface's value: its definition, net, bound and how its fit ended. What is known
/// about building it again ([`Rebuilt`]) is knowledge about the value, not part of it.
impl PartialEq for Procedural {
    fn eq(&self, other: &Self) -> bool {
        self.def == other.def
            && self.net == other.net
            && self.bound == other.bound
            && self.ended == other.ended
    }
}

/// What [`Procedural::rebuilds_exactly`] knows from how the value was made, so it need not fit
/// the definition again (row PF4165: a record writer's proof, and so a mass memo's key, fitted
/// every path sweep's net again). Each case holds to the bit: it is set only where the value
/// is the construction's own output.
#[derive(Clone)]
enum Rebuilt {
    /// Nothing known: the proof builds the definition again.
    Unknown,
    /// The value is [`Procedural::new`]'s of its definition, to the bit.
    Fitted,
    /// A path sweep a map placed: the surface held is [`Procedural::new`]'s of its unplaced
    /// sweep, to the bit (its placement the identity's bits), so the placed proof maps that
    /// net and does not fit it again.
    ///
    /// A drafted wall a map placed: the surface held is the unplaced wall's, whose net mapped
    /// once by the whole placement is this one's, so that the next map maps it again and not
    /// the net already mapped (row PF7730). It is [`Procedural::new`]'s, or that reversed as
    /// this wall is: a reversed definition fitted again can differ from the net reversed in
    /// the last bit. Every placed drafted wall holds one.
    Placed(Arc<Procedural>),
}

/// The value's fields, as [`PartialEq`] reads them: the same text as before [`Rebuilt`] was
/// kept, which is not part of the value.
#[allow(clippy::missing_fields_in_debug)]
impl fmt::Debug for Procedural {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Procedural")
            .field("def", &self.def)
            .field("net", &self.net)
            .field("bound", &self.bound)
            .field("ended", &self.ended)
            .finish()
    }
}

/// A net's failed map, as the definition's error.
fn map_error(e: SurfaceError) -> ProceduralError {
    match e {
        SurfaceError::Procedural(e) => e,
        SurfaceError::Nurbs(e) => ProceduralError::Net(e),
        _ => ProceduralError::NotFinite,
    }
}

/// Whether `a` is the identity map to the bit (no negative zero), as
/// [`PathMotion::unplaced`] states it.
fn identity_bits(a: &Affine) -> bool {
    let id = Affine::IDENTITY;
    [
        (a.x_axis(), id.x_axis()),
        (a.y_axis(), id.y_axis()),
        (a.z_axis(), id.z_axis()),
        (a.translation_part(), id.translation_part()),
    ]
    .iter()
    .all(|(p, q)| {
        [(p.x, q.x), (p.y, q.y), (p.z, q.z)]
            .iter()
            .all(|(x, y)| x.to_bits() == y.to_bits())
    })
}

/// How far a procedural surface's net is from its definition ([`Procedural::proof`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NetProof {
    /// Certified within the net's aim: every point of the net over its box is within
    /// `bound` of the definition at the same `uv`, every rounding included.
    Certified {
        /// The bound.
        bound: f64,
    },
    /// The certificate did not come within the aim (a fitted net whose search stopped
    /// first). `bound` is the certificate reached, still an upper bound of the gap,
    /// possibly infinite; a caller records it and warns (04, 11-27).
    Unproven {
        /// The bound reached.
        bound: f64,
        /// Why the fit's search stopped.
        ended: Ended,
    },
    /// Built under [`scx_num::Proofs::Defer`] (research 99 §9.2, row PF2482): the
    /// refinement-only proof was skipped at the caller's choice, and `estimate` is the
    /// construction's own sampled distance, not a bound. A reader that needs a proved bound
    /// takes it as it takes [`NetProof::Unproven`]; one that records it records `basis`.
    Deferred {
        /// The construction's estimate (not a bound).
        estimate: f64,
        /// [`Basis::Deferred`], naming the proof skipped.
        basis: Basis,
    },
}

/// A closed-form view of a revolution or extrusion whose generator is a line or conic: its
/// formula over any [`Ring`] (the enclosure's ring of values with partials among them).
pub(crate) enum ClosedForm<'a> {
    Revolution(&'a Revolution, Closed),
    Extrusion(&'a Extrusion, Closed),
}

impl ClosedForm<'_> {
    pub(crate) fn eval<T: Ring>(&self, u: T, v: T, near: Point2) -> Point3<T> {
        match *self {
            Self::Revolution(r, shape) => r.turned(u, near.x, shape.point(v, near.y)),
            Self::Extrusion(e, shape) => e.at(v, shape.point(u, near.x)),
        }
    }
}

fn contains(outer: &Extent2d, inner: &Extent2d) -> bool {
    let (a, b) = (outer.min(), outer.max());
    let (c, d) = (inner.min(), inner.max());
    a.x <= c.x && a.y <= c.y && d.x <= b.x && d.y <= b.y
}

impl Procedural {
    /// The surface of `def`, its net built and bounded.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::NotFinite`] where the bound is not finite, and
    /// [`ProceduralError::Net`] where the net cannot be built (overflow).
    pub fn new(def: impl Into<Definition>) -> Result<Self, ProceduralError> {
        Self::new_within(def, &mut Budget::unlimited(), &Stop::new())
    }

    /// [`Self::new`] with the fit of a drafted wall's or a path sweep's net within `budget`, one
    /// unit for each evaluation of the definition, or for a polynomial curve's wall one for each
    /// piece tried, each span or half of one its turn proofs read and each number of its
    /// generator, its rows and its net before they are walked, until `stop`, which a wall's is
    /// asked once more when its net is made. The other definitions take neither: an in-volume
    /// surface's net is fitted under its own cap, as by [`Self::new`].
    ///
    /// # Errors
    ///
    /// As [`Self::new`]; [`ProceduralError::Fit`] of kind `Exhausted` when the budget runs out and
    /// `Cancelled` when `stop` is set.
    pub fn new_within(
        def: impl Into<Definition>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, ProceduralError> {
        let def = def.into();
        if let Definition::Sweep(s) = &def
            && let Some(m) = s.path()
        {
            let (net, bound, ended) = path::fit(&s.profile, &s.motion, m, budget, stop)?;
            return Ok(Self {
                reads: enclose::numbers_read(&def),
                domain: domain_of(&def),
                def,
                net: Arc::new(net),
                bound,
                ended,
                rebuilt: Rebuilt::Fitted,
                proved: Proved::default(),
            }
            .with_net_periods());
        }
        if let Definition::DraftWall(w) = &def {
            if *w.place() != Affine::IDENTITY {
                // As a record reads it back: the unplaced wall fitted, its net mapped once.
                let base = Arc::new(Self::new_within(w.placed(Affine::IDENTITY), budget, stop)?);
                draft::pay(budget, stop, base.net.points().points().len())?;
                let placed = Self::placed_wall(base, w, *w.place()).map_err(map_error)?;
                draft::pay(budget, stop, 0)?;
                return Ok(placed);
            }
            let (net, bound, ended) = draft::fit(w, budget, stop)?;
            draft::pay(budget, stop, net.points().points().len())?;
            let made = Self {
                reads: enclose::numbers_read(&def),
                domain: domain_of(&def),
                def,
                net: Arc::new(net),
                bound,
                ended,
                rebuilt: Rebuilt::Fitted,
                proved: Proved::default(),
            }
            .with_net_periods();
            // a stop set since the last asking is no success either
            draft::pay(budget, stop, 0)?;
            return Ok(made);
        }
        let (net, bound) = build(&def, None, None)?;
        // A blend's unproven span has no `Ended` of its own: its cause is
        // `BlendNet::undecided`, and the bound is infinite. So is a closing span's
        // (`BlendNet::backward`, research 80 `BL52d`): its gap is a backward bound only.
        let ended = match &def {
            Definition::Blend(b)
                if b.base().undecided().is_some() || b.base().backward().is_some() =>
            {
                Ended::Floor
            }
            Definition::Offset(o) => o.proof().ended(),
            _ => Ended::Within,
        };
        Ok(Self {
            reads: enclose::numbers_read(&def),
            domain: domain_of(&def),
            def,
            net,
            bound,
            ended,
            rebuilt: Rebuilt::Fitted,
            proved: Proved::default(),
        }
        .with_net_periods())
    }

    /// A path sweep that a map placed, as a record holds it: `sweep` (a path sweep with no
    /// placement and not reversed) moved by `place`, its net the one given (already placed,
    /// as [`Procedural::transformed`] leaves it: the unplaced net mapped, once or more) and
    /// said to be within `bound` of the definition. The unplaced sweep is fitted again (the
    /// same net as the surface was made from) and mapped once by `place`; the net given is
    /// accepted where it has that net's knots and weights, its control points are within a
    /// distance `d` of the mapped net's (so the surface is within `d` of the mapped one,
    /// every convex combination of the points moving no farther), and `bound` is at least
    /// the mapped net's bound grown by `d`, rounding outward. What a record can only take
    /// from the surface it describes is the bound's slack: a surface whose own bound is
    /// smaller than that proof gives is [`ProceduralError::NotAsStated`], and its record
    /// refuses to be written (`scx-record`).
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Generator`] for a sweep that is not a path sweep, or is reversed
    /// or placed; [`ProceduralError::NotFinite`] for a place or a bound not finite and
    /// non-negative; those of [`Procedural::new`] for the unplaced sweep;
    /// [`ProceduralError::NotAsStated`] for a net that is not the mapped net's shape, or not
    /// as near it as `bound` allows.
    pub fn placed_path(
        sweep: Sweep,
        place: Affine,
        net: NurbsSurface<3>,
        bound: f64,
    ) -> Result<Self, ProceduralError> {
        let placed = Self::placed_sweep(&sweep, place, bound)?;
        let base = Self::new(sweep)?;
        Self::placed_over(placed, Arc::new(base), &place, net, bound)
    }

    /// [`Self::placed_path`]'s and [`Self::path_written`]'s checks of `sweep`, `place` and
    /// `bound`, and `sweep` placed by `place`.
    fn placed_sweep(sweep: &Sweep, place: Affine, bound: f64) -> Result<Sweep, ProceduralError> {
        let not_path = ProceduralError::Generator {
            kind: "path sweep that is placed or reversed",
        };
        let Some(m) = sweep.path() else {
            return Err(not_path);
        };
        if m.flipped() || *m.place() != Affine::IDENTITY {
            return Err(not_path);
        }
        if !(place.is_finite() && bound.is_finite() && bound >= 0.0) {
            return Err(ProceduralError::NotFinite);
        }
        Ok(Sweep {
            profile: sweep.profile.clone(),
            motion: Motion::Path(m.with_place(place)),
        })
    }

    /// [`Self::placed_path`]'s proof: `placed` (checked by [`Self::placed_sweep`]) with `net`
    /// and `bound`, where `base` is [`Self::new`]'s surface of the unplaced sweep. The result
    /// keeps `base` for a later proof ([`Rebuilt::Placed`]) where `base` is that surface to the
    /// bit: made by [`Self::new`], its placement the identity's bits.
    fn placed_over(
        placed: Sweep,
        base: Arc<Self>,
        place: &Affine,
        net: NurbsSurface<3>,
        bound: f64,
    ) -> Result<Self, ProceduralError> {
        let (mapped, grown) = base::mapped_net(&base.net, base.bound, place).map_err(map_error)?;
        let unproved = |bound: f64| ProceduralError::NotAsStated {
            stated: bound,
            bound: f64::INFINITY,
        };
        let same_shape = [ParamAxis::U, ParamAxis::V].iter().all(|&a| {
            net.knot_vector(a) == mapped.knot_vector(a) && net.period(a) == mapped.period(a)
        }) && match (net.weights(), mapped.weights()) {
            (None, None) => true,
            (Some(a), Some(b)) => a == b,
            _ => false,
        };
        if !same_shape {
            return Err(unproved(bound));
        }
        let (g, h) = (net.points().points(), mapped.points().points());
        if g.len() != h.len() {
            return Err(unproved(bound));
        }
        // The farthest a given point is from the mapped net's, rounded outward.
        let d2 = g.iter().zip(h).fold(Ivl::from(0.0), |m, (p, q)| {
            let s = p.iter().zip(q).fold(Ivl::from(0.0), |s, (&x, &y)| {
                // equal coordinates differ by exactly nothing, not by the interval's rounding
                if x == y {
                    s
                } else {
                    s + (Ivl::from(x) - Ivl::from(y)).sqr()
                }
            });
            Ivl::new(m.lo.max(s.lo), m.hi.max(s.hi))
        });
        // A net that is exactly the mapped one needs exactly the mapped bound.
        let needed = if d2.hi == 0.0 {
            grown
        } else {
            (Ivl::from(grown) + Ivl::from(d2.hi).sqrt()).hi
        };
        if !needed.is_finite() {
            return Err(ProceduralError::NotFinite);
        }
        if bound < needed {
            return Err(ProceduralError::NotAsStated {
                stated: bound,
                bound: needed,
            });
        }
        let keep = matches!(base.rebuilt, Rebuilt::Fitted)
            && matches!(&base.def, Definition::Sweep(s)
                if s.path().is_some_and(|m| identity_bits(m.place())));
        let def = Definition::Sweep(placed);
        Ok(Self {
            reads: enclose::numbers_read(&def),
            domain: domain_of(&def),
            def,
            net: Arc::new(net),
            bound,
            ended: base.ended,
            rebuilt: if keep {
                Rebuilt::Placed(base)
            } else {
                Rebuilt::Unknown
            },
            proved: Proved::default(),
        })
    }

    /// A path sweep as a record holds it with its net (row PF4175): `sweep` (a path sweep with
    /// no placement and not reversed) placed by `place` (the identity for one never moved),
    /// its net the one given (already placed), said to be within `stated` of the definition,
    /// its fit having stopped as `ended`. The net is not made again from the definition (a fit
    /// is what the record saves its reader), and the bound is not taken on the writer's word:
    /// the net is proved against the placed definition by the certificate the fit accepts its
    /// own net by, on the net's own cells, as an offset's record is ([`Offset::from_written`]).
    /// The surface keeps `stated` and `ended` where that proof comes within `stated`. Elsewhere
    /// its bound is the proof's: with `ended` where that is within the sweep's aim, all that
    /// [`NetProof::Certified`] says (two readings of one net differ by a rounding, two versions'
    /// certificates by more: a certified bound may grow on reading, never past the aim), and
    /// [`Ended::Floor`] past it. What is written can only take a certificate away, never give
    /// one.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Generator`] for a sweep that is not a path sweep, or is reversed or
    /// placed; [`ProceduralError::NotFinite`] for a place or a bound not finite and
    /// non-negative; [`ProceduralError::NotAsStated`] for a net whose domain is not the
    /// sweep's box, or with a point surely farther than `stated` from the definition;
    /// [`ProceduralError::Fit`] over the certificate's refusals.
    pub fn path_written(
        sweep: &Sweep,
        place: Affine,
        net: NurbsSurface<3>,
        stated: f64,
        ended: Ended,
    ) -> Result<Self, ProceduralError> {
        let placed = Self::placed_sweep(sweep, place, stated)?;
        let Some(m) = placed.path() else {
            return Err(ProceduralError::Generator { kind: "path sweep" });
        };
        let proved = path::net_bound(&placed.profile, &placed.motion, m, &net, stated)?;
        if proved.past {
            return Err(ProceduralError::NotAsStated {
                stated,
                bound: proved.bound,
            });
        }
        let (bound, ended) = if proved.bound <= stated {
            (stated, ended)
        } else if proved.bound <= m.aim() {
            (proved.bound, ended)
        } else {
            (proved.bound, Ended::Floor)
        };
        let def = Definition::Sweep(placed);
        Ok(Self {
            reads: enclose::numbers_read(&def),
            domain: domain_of(&def),
            def,
            net: Arc::new(net),
            bound,
            ended,
            rebuilt: Rebuilt::Unknown,
            proved: Proved::default(),
        }
        .with_net_periods())
    }

    /// The drafted wall `wall` placed by `place`: `base`'s net mapped once by the whole
    /// placement, `base` the surface of `wall` with no placement (as [`Self::new`] fits it, or
    /// that reversed), which the result keeps ([`Rebuilt::Placed`]). However many maps make up
    /// `place`, the net is the one a record of the wall reads back as (row PF7730), and its
    /// bound grows by one map's norm. A placement that is the identity again gives `base`.
    fn placed_wall(base: Arc<Self>, wall: &DraftWall, place: Affine) -> Result<Self, SurfaceError> {
        if place == Affine::IDENTITY {
            return Ok(Self::clone(&base));
        }
        let (net, bound) = base::mapped_net(&base.net, base.bound, &place)?;
        let def = Definition::DraftWall(wall.placed(place));
        Ok(Self {
            reads: enclose::numbers_read(&def),
            domain: domain_of(&def),
            def,
            net: Arc::new(net),
            bound,
            ended: base.ended,
            rebuilt: Rebuilt::Placed(base),
            proved: Proved::default(),
        })
    }

    /// Whether the surface is the one its definition builds again, to the bit, as a record
    /// reads it back: [`Self::new`]'s surface of the definition, or for a path sweep a map
    /// placed, [`Self::placed_path`]'s of its unplaced sweep, its placement, its net and its
    /// bound. Where the value is known to be that construction's output (it was made by it, or
    /// placed from a surface made by it) the answer follows without fitting the definition
    /// again (row PF4165); otherwise the definition is built again and compared. Either way
    /// the answer is the comparison's.
    #[must_use]
    pub fn rebuilds_exactly(&self) -> bool {
        let placed = match &self.def {
            Definition::Sweep(s) => s.unplaced().filter(|(_, place)| *place != Affine::IDENTITY),
            _ => None,
        };
        let Some((s, place)) = placed else {
            return match self.rebuilt {
                // `new` is deterministic, so building the definition again gives these bits:
                // the comparison is the value's with itself (false only for a value not
                // equal to itself).
                Rebuilt::Fitted => PartialEq::eq(self, self),
                _ => Self::new(self.def.clone()).is_ok_and(|b| b == *self),
            };
        };
        let Ok(swept) = Self::placed_sweep(&s, place, self.bound) else {
            return false;
        };
        let base = match &self.rebuilt {
            Rebuilt::Placed(b) if matches!(&b.def, Definition::Sweep(bs) if *bs == s) => {
                Arc::clone(b)
            }
            _ => match Self::new(s) {
                Ok(b) => Arc::new(b),
                Err(_) => return false,
            },
        };
        Self::placed_over(
            swept,
            base,
            &place,
            NurbsSurface::clone(&self.net),
            self.bound,
        )
        .is_ok_and(|b| b == *self)
    }

    /// The surface with its net's period recorded along each axis where the definition's
    /// domain is periodic, the net's domain is exactly one period long there, and
    /// [`NurbsSurface::with_period`] proves the net closes across its ends (PF1158). Elsewhere
    /// the net keeps what it had: a fit over part of a turn, or a net whose ends do not meet
    /// to the rounding scale, has no period. Then a query past the net's cut reads the net's
    /// copies a period on, as it reads the definition's.
    fn with_net_periods(mut self) -> Self {
        let domain = self.domain();
        let net_box = self.net.domain();
        for (axis, own, len) in [
            (ParamAxis::U, domain.u, net_box.max().x - net_box.min().x),
            (ParamAxis::V, domain.v, net_box.max().y - net_box.min().y),
        ] {
            if self.net.period(axis).is_none()
                && own.period() == Some(len)
                && let Ok(net) = NurbsSurface::clone(&self.net).with_period(axis)
            {
                self.net = Arc::new(net);
            }
        }
        self
    }

    /// Whether the net's bound is certified within its aim: always for a net built in
    /// closed form or an in-volume fit (which refuses past its aim); a path sweep's or an
    /// offset's fit may stop past it ([`NetProof::Unproven`]). An offset's fold check is
    /// [`Offset::proof`]'s, not this.
    /// A blend net built under [`scx_num::Proofs::Defer`] is [`NetProof::Deferred`], with its
    /// largest sampled distance ([`crate::blend::BlendNet::deferred`]).
    /// So is an offset's net fitted under it ([`OffsetProof::Deferred`]), with its estimate.
    /// What the definition itself rests on is [`Self::rests_on`].
    #[must_use]
    pub fn proof(&self) -> NetProof {
        if let Definition::Blend(b) = &self.def
            && let Some((estimate, basis)) = b.base().deferred()
        {
            return NetProof::Deferred { estimate, basis };
        }
        // an offset fitted under `Proofs::Defer` (row PF2827)
        if let Definition::Offset(o) = &self.def
            && let Some(basis) = o.proof().deferred()
        {
            return NetProof::Deferred {
                estimate: self.bound,
                basis,
            };
        }
        match self.ended {
            Ended::Within => NetProof::Certified { bound: self.bound },
            ended => NetProof::Unproven {
                bound: self.bound,
                ended,
            },
        }
    }

    /// The net's bound as a use records it where an edge's curve is one of the net's rows
    /// (or `u` columns) and the face is this surface, evaluated by its definition: the
    /// pcurve's image runs within the net's bound of the row ([`Claim::PcurveOnSurface`],
    /// certified where the fit came within its aim, else [`Basis::Unproven`] with the
    /// certificate reached, or [`Basis::Deferred`] with the estimate of a net built under
    /// [`scx_num::Proofs::Defer`]; [`Self::proof`]). `None` for a bound that is not finite, which
    /// no record can carry; the caller refuses the edge. 01 §2.1: `None` on a use claims
    /// the form exact, so a row's uses must carry this (PF2371, PF2389).
    #[must_use]
    pub fn row_record(&self) -> Option<Recorded> {
        self.use_record(|net| net)
    }

    /// A meridian screw wall's pcurve of its profile placed at the turn `phase`
    /// ([`Sweep::meridian`]): `(u, v)` over `over`, a part of the profile's parameter (the
    /// sweep's `v`), its
    /// image within `aim` of the placed profile, and the record its use carries: the net's
    /// bound ([`Self::row_record`]) with that certified distance added.
    ///
    /// # Errors
    ///
    /// [`ProceduralError::Generator`] for a surface that is not a meridian screw sweep;
    /// [`ProceduralError::Section`] and [`ProceduralError::NotFinite`] where the pcurve is
    /// not certified within `aim`, or the record's bound is not finite.
    pub fn placed_section(
        &self,
        phase: f64,
        over: Extent1d,
        aim: f64,
    ) -> Result<(NurbsCurve<2>, Recorded), ProceduralError> {
        let not = ProceduralError::Generator { kind: "meridian" };
        let Definition::Sweep(sweep) = &self.def else {
            return Err(not);
        };
        let (Shape::Meridian(m), Some(screw)) = (&sweep.profile.shape, sweep.screw()) else {
            return Err(not);
        };
        let (curve, bound) = m.placed(screw, phase, over, aim)?;
        let record = self
            .use_record(|net| (Ivl::from(net) + Ivl::from(bound)).hi)
            .ok_or(ProceduralError::NotFinite)?;
        Ok((curve, record))
    }

    /// [`Self::row_record`] with the bound `of` the net's (mm, certified).
    fn use_record(&self, of: impl FnOnce(f64) -> f64) -> Option<Recorded> {
        let (net, proved, deferred) = match self.proof() {
            NetProof::Certified { bound } => (bound, true, None),
            NetProof::Unproven { bound, .. } => (bound, false, None),
            NetProof::Deferred { estimate, basis } => (estimate, false, Some(basis)),
        };
        let bound = of(net);
        let acc = Accuracy::new(Length::from_mm(bound))?;
        let cert = Cert {
            claim: Claim::PcurveOnSurface,
            bound: acc.length(),
            method: Method::Interval,
            reads: Reads::NONE,
        };
        Some(Recorded {
            acc,
            basis: match deferred {
                Some(basis) => basis,
                None if proved => Basis::Certified(cert),
                None => Basis::Unproven(cert),
            },
        })
    }

    /// What the definition rests on without proof ([`Offset::rests_on`]), its own or that of a surface it
    /// is made on (a blend's supports, the base carried through a volume map): what is read of the
    /// surface owes it, however near the net is proved to be.
    #[must_use]
    pub fn rests_on(&self) -> Option<scx_num::cert::Owed> {
        match &self.def {
            Definition::Offset(o) => o.rests_on(),
            Definition::Blend(b) => {
                (b.base().blend().supports().iter()).find_map(|s| s.surface().rests_on())
            }
            Definition::InVolume(v) => v.base().rests_on(),
            Definition::Revolution(_)
            | Definition::Extrusion(_)
            | Definition::Sweep(_)
            | Definition::DraftWall(_) => None,
        }
    }

    /// The definition.
    #[must_use]
    pub const fn definition(&self) -> &Definition {
        &self.def
    }

    /// The exact net: the definition's NURBS image over the domain's base box, its control
    /// data rounded once.
    #[must_use]
    pub fn net(&self) -> &NurbsSurface<3> {
        &self.net
    }

    /// [`Procedural::net`] as the shared value the surface holds: a reader that wants the
    /// net as a surface of its own ([`crate::Surface::Nurbs`]) clones the `Arc`, not the net.
    #[must_use]
    pub const fn shared_net(&self) -> &Arc<NurbsSurface<3>> {
        &self.net
    }

    /// The bound of the net's gap from the definition at the same `uv`, inside the net's
    /// knots' box: the rounding of the control data, not of either evaluation.
    #[must_use]
    pub const fn bound(&self) -> f64 {
        self.bound
    }

    /// The net and its bound, for a query over `uv` that reads control points: `Some` where
    /// `uv` lies in the net's knots' box (the bound holds there), `None` past it, where the
    /// query reads the definition. The bound is 0 for a surface that is exactly its net
    /// ([`Procedural::exact_net`]): its points are the net's, and [`Procedural::bound`] (a
    /// blend's gap to the rolling-ball surface it stands for, infinite where unproven) says
    /// nothing of where they lie (research 74 §89).
    #[must_use]
    pub fn net_over(&self, uv: &Extent2d) -> Option<(&Arc<NurbsSurface<3>>, f64)> {
        contains(&self.net.domain(), uv).then_some((&self.net, self.net_pad()))
    }

    /// [`Procedural::net_over`] where the pad is a bound: `None` for an offset's net fitted
    /// under [`scx_num::Proofs::Defer`] or `Sample`, whose pad is twice the largest distance
    /// seen at samples ([`NetProof::Deferred`]) and holds nothing between them (row PF7055). A
    /// blend's placed net is the surface itself, whatever its fit to the rolling ball owes.
    pub(crate) fn proved_net_over(&self, uv: &Extent2d) -> Option<(&Arc<NurbsSurface<3>>, f64)> {
        if self.pad_is_estimate() {
            None
        } else {
            self.net_over(uv)
        }
    }

    /// Whether [`Procedural::net_pad`] is an estimate and no bound: the net of an offset fitted
    /// under [`scx_num::Proofs::Defer`] or `Sample` ([`NetProof::Deferred`]). Never for a blend,
    /// which is its placed net.
    #[must_use]
    pub fn pad_is_estimate(&self) -> bool {
        self.exact_net().is_none() && matches!(self.proof(), NetProof::Deferred { .. })
    }

    /// The basis of [`Procedural::net_pad`] where it is an estimate `proofs` takes as stated: an
    /// acceptance point of [`BoundSite::OffsetFit`](scx_num::cert::BoundSite::OffsetFit) (row
    /// PF7071). What is read of the net then owes that basis. `None` for a net whose pad is a
    /// bound, and where the estimate is to be proved first ([`Procedural::proved_gap`]).
    #[must_use]
    pub fn stated_estimate(&self, proofs: scx_num::Proofs) -> Option<Basis> {
        let NetProof::Deferred { basis, .. } = self.proof() else {
            return None;
        };
        let taken = proofs.accepts(scx_num::cert::BoundSite::OffsetFit, &basis);
        (taken && self.pad_is_estimate()).then_some(basis)
    }

    /// How far this surface's points lie from its net's at the same parameters, proved over the
    /// net's box: [`Procedural::net_pad`] where that is a bound, else the certificate of the net
    /// against its definition (row PF7071), infinite where there is none. Proved at the first
    /// ask and kept with the surface; a later ask charges `budget` the same work. The definition may
    /// itself rest on an estimate, which no distance to it says: ask [`Self::rests_on`] beside it.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::Exhausted`] and [`SurfaceError::Stopped`]; nothing is kept then.
    pub fn proved_gap(&self, budget: &mut Budget, stop: &Stop) -> Result<f64, SurfaceError> {
        let Definition::Offset(o) = &self.def else {
            return Ok(self.net_pad());
        };
        if !self.pad_is_estimate() {
            return Ok(self.net_pad());
        }
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        if let Some(p) = self.proved.whole.get() {
            budget.charge(p.work).map_err(SurfaceError::Exhausted)?;
            return Ok(p.gap);
        }
        let before = budget.used();
        let gap = match o.net_gap(budget, stop) {
            Ok(gap) => gap,
            Err(ApproximateError::Exhausted(e)) => return Err(SurfaceError::Exhausted(e)),
            Err(ApproximateError::Stopped(_)) => return Err(SurfaceError::Stopped),
            // the net or its definition has no enclosure somewhere: no bound is proved
            Err(_) => f64::INFINITY,
        };
        let work = budget.used().saturating_sub(before);
        // two threads that prove it at once find the same
        Ok(self
            .proved
            .whole
            .get_or_init(|| ProvedGap { gap, work })
            .gap)
    }

    /// [`Procedural::proved_gap`] at the parameters in `boxes` alone (inside the net's box; row
    /// PF7877): the certificate of the net's pieces ([`NetCells`]) that meet them. What the fit's samples missed
    /// in the middle of a face says nothing of its rim. Each piece is proved at the first ask for
    /// it and kept with the surface; a later ask charges `budget` the same work. Infinite where
    /// the boxes meet no piece: what was not looked at is not proved.
    ///
    /// # Errors
    ///
    /// As [`Procedural::proved_gap`].
    pub(crate) fn proved_gap_about(
        &self,
        boxes: &[Extent2d],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<f64, SurfaceError> {
        let Definition::Offset(o) = &self.def else {
            return Ok(self.net_pad());
        };
        if !self.pad_is_estimate() {
            return Ok(self.net_pad());
        }
        let known = self.proved.cells.get_or_init(|| {
            let cells = o.net_cells()?;
            let gaps = (0..cells.len()).map(|_| OnceLock::new()).collect();
            Some(ProvedCells { cells, gaps })
        });
        let Some(ProvedCells { cells, gaps }) = known else {
            return Ok(f64::INFINITY);
        };
        // perf: every piece proved before, so nothing is set up to prove one: the same charges
        // and the same answer as below
        let kept = |at: usize| gaps.get(at).and_then(OnceLock::get);
        let mut places = cells.places(boxes).peekable();
        if places.peek().is_none() {
            return Ok(f64::INFINITY);
        }
        if let Some(known) = places.map(kept).collect::<Option<Vec<_>>>() {
            let mut most = 0.0_f64;
            for p in known {
                stop.check().map_err(|_| SurfaceError::Stopped)?;
                budget.charge(p.work).map_err(SurfaceError::Exhausted)?;
                most = most.max(p.gap);
                if most == f64::INFINITY {
                    break;
                }
            }
            return Ok(most);
        }
        let got = o.net_gap_about(
            (cells, boxes),
            &|at, budget, prove| {
                let slot = gaps.get(at);
                if let Some(p) = slot.and_then(OnceLock::get) {
                    budget.charge(p.work)?;
                    return Ok(p.gap);
                }
                let before = budget.used();
                let gap = match prove(budget) {
                    Err(e @ (ApproximateError::Exhausted(_) | ApproximateError::Stopped(_))) => {
                        return Err(e);
                    }
                    // no enclosure of the net or its definition there: no bound is proved
                    got => got.unwrap_or(f64::INFINITY),
                };
                let work = budget.used().saturating_sub(before);
                // two threads that prove it at once find the same
                Ok(slot.map_or(gap, |s| s.get_or_init(|| ProvedGap { gap, work }).gap))
            },
            budget,
            stop,
        );
        match got {
            Ok(gap) => Ok(gap),
            Err(ApproximateError::Exhausted(e)) => Err(SurfaceError::Exhausted(e)),
            Err(ApproximateError::Stopped(_)) => Err(SurfaceError::Stopped),
            Err(_) => Ok(f64::INFINITY),
        }
    }

    /// How far this surface's points lie from its net's at the same parameters, over the
    /// net's box: 0 for a surface that is exactly its net ([`Procedural::exact_net`], a
    /// blend's, whose [`Procedural::bound`] is its gap to the rolling-ball surface it stands
    /// for and says nothing of where its points lie, research 74 §89), else
    /// [`Procedural::bound`]. What a reader of the net's control points (a hull, a patch, a
    /// distance floor) widens them by.
    #[must_use]
    pub fn net_pad(&self) -> f64 {
        if self.exact_net().is_some() {
            0.0
        } else {
            self.bound
        }
    }

    /// The NURBS surface whose points this surface's are exactly, where its definition
    /// evaluates as one: a blend's placed net ([`Procedural::eval`] reads it). `None` for
    /// every other definition, whose net is a fit within [`Procedural::bound`]. A query
    /// that needs the surface's own points or partials (a gap, a normal box) reads it as a
    /// NURBS surface.
    #[must_use]
    pub fn exact_net(&self) -> Option<&NurbsSurface<3>> {
        match &self.def {
            Definition::Blend(b) => Some(b.net()),
            Definition::Revolution(_)
            | Definition::Extrusion(_)
            | Definition::Sweep(_)
            | Definition::InVolume(_)
            | Definition::Offset(_)
            | Definition::DraftWall(_) => None,
        }
    }

    /// [`Procedural::exact_net`] as the shared value the blend holds: a reader that wants it
    /// as a surface of its own ([`crate::Surface::Nurbs`]) clones the `Arc`, not the net (AR-6).
    #[must_use]
    pub fn exact_shared_net(&self) -> Option<&Arc<NurbsSurface<3>>> {
        match &self.def {
            Definition::Blend(b) => Some(b.shared_net()),
            _ => None,
        }
    }

    /// A screw sweep's meridian section and its derivative enclosed over its parameter `t`
    /// (the sweep's `v`); `None` for any other generator.
    pub(crate) fn section_over(&self, t: Ivl) -> Option<(Point3<Ivl>, Vec3<Ivl>)> {
        match &self.profile()?.shape {
            Shape::Meridian(m) => Some(m.over(t)),
            _ => None,
        }
    }

    /// How many pieces of the definition its partials over `u` by `v`, one arc of each direction
    /// at most, are read from: the generator's spans and the motion's legs or stations. Told by
    /// bisection, none read.
    pub(crate) fn pieces_over(&self, u: Ivl, v: Ivl) -> usize {
        let spans = |knots: &[f64], t: Ivl| {
            let past = knots.partition_point(|&k| k <= t.lo);
            1 + knots.partition_point(|&k| k < t.hi).saturating_sub(past)
        };
        let t = match &self.def {
            Definition::Extrusion(_) | Definition::DraftWall(_) => u,
            _ => v,
        };
        let generator = self.profile().map_or(1, |p| match &p.shape {
            Shape::Closed(_) => 1,
            Shape::Nurbs(n) => spans(n.knots(), t),
            Shape::Meridian(m) => spans(m.source_knots(), t),
        });
        let motion = match &self.def {
            Definition::Sweep(s) => match &s.motion {
                Motion::Path(m) => m.legs_over(u.lo, u.hi),
                Motion::Screw(m) => m.spans_over(u.lo, u.hi),
            },
            _ => 0,
        };
        generator + motion
    }

    /// The closed form of a revolution or extrusion of a line or conic; `None` for a NURBS
    /// generator and for a sweep (its angle is not a ring's: [`Procedural::eval`] reads it).
    pub(crate) fn closed_form(&self) -> Option<ClosedForm<'_>> {
        let shape = match &self.profile()?.shape {
            Shape::Closed(c) => *c,
            Shape::Nurbs(_) | Shape::Meridian(_) => return None,
        };
        match &self.def {
            Definition::Revolution(r) => Some(ClosedForm::Revolution(r, shape)),
            Definition::Extrusion(e) => Some(ClosedForm::Extrusion(e, shape)),
            Definition::Sweep(_)
            | Definition::InVolume(_)
            | Definition::Blend(_)
            | Definition::Offset(_)
            | Definition::DraftWall(_) => None,
        }
    }

    /// A revolution's parallel at the generator's `v`, in intervals:
    /// `S(u, v) = K + R cos phi + Q sin phi` for `u` the parameter of the angle `phi` on the
    /// turn's quarter arcs ([`TURN`]), with `K` the parallel's centre on the axis, `R` the
    /// generator's point less `K` and `Q = Z x R`: the definition's own turn
    /// ([`Revolution::at`], linear in the cosine and sine), so every point of the parallel is
    /// enclosed, rounding included. `None` for any other definition (row `PF1620`: the gap of
    /// a rim's angle line, `gap` module doc).
    pub(crate) fn parallel(&self, v: f64) -> Option<(Point3<Ivl>, Vec3<Ivl>, Vec3<Ivl>)> {
        let Definition::Revolution(r) = &self.def else {
            return None;
        };
        let g = r.profile.point(Ivl::from(v), v);
        let rad = r.radial(g - r.origin.map(Ivl::lift));
        let z = r.axis.as_vec().map(Ivl::lift);
        Some((g - rad, rad, z.cross(rad)))
    }

    /// The generator; `None` for an in-volume surface, which has none.
    fn profile(&self) -> Option<&Profile> {
        match &self.def {
            Definition::Revolution(r) => Some(&r.profile),
            Definition::Extrusion(e) => Some(&e.profile),
            Definition::Sweep(s) => Some(&s.profile),
            Definition::DraftWall(w) => Some(&w.profile),
            Definition::InVolume(_) | Definition::Blend(_) | Definition::Offset(_) => None,
        }
    }

    /// The lines strictly inside `lo..hi` across `axis` where the surface's first partials
    /// step (row `PF3424`): a sweep's kinks in `u`, its path's joints (a line leg meeting an
    /// arc, whose `S_u` differs either side) or a screw's stations where `theta'` steps. Empty
    /// for every other definition and across `v`, where none is recorded.
    #[must_use]
    pub fn kinks_inside(&self, axis: ParamAxis, lo: f64, hi: f64) -> Vec<f64> {
        let Definition::Sweep(Sweep { motion, .. }) = &self.def else {
            return Vec::new();
        };
        if axis != ParamAxis::U {
            return Vec::new();
        }
        let (_, kinks) = path::motion_joints(motion);
        kinks.into_iter().filter(|&k| lo < k && k < hi).collect()
    }

    /// The arcs a path sweep's uv is cut at for its own formula ([`Procedural::eval`]) where
    /// each part is one smooth formula: its path one piece (no arcs in `u`), or a screw
    /// smooth across its stations ([`Screw::smooth_across_stations`], row PF1756: a straight
    /// twisted sweep's walls), and its generator a line, a conic's quarter arcs, or a NURBS
    /// curve of one span (row PF1739). `None` for any other definition, a path of several
    /// pieces, a screw with a law, or a generator with interior knots.
    pub(crate) fn one_piece_sweep_arcs(&self) -> Option<(Option<Arcs>, Option<Arcs>)> {
        let Definition::Sweep(Sweep { profile, motion }) = &self.def else {
            return None;
        };
        let smooth = match motion {
            Motion::Path(m) => m.joints().is_empty(),
            Motion::Screw(m) => m.smooth_across_stations(),
        };
        if !smooth {
            return None;
        }
        let ((u, _), (v, _)) = self.cuts(1);
        if v.is_none() {
            let c = profile.controls(FRAC_1_SQRT_2, None);
            let ends = c.knots.first().copied().zip(c.knots.last().copied())?;
            if c.knots.iter().any(|&k| k > ends.0 && k < ends.1) {
                return None;
            }
        }
        Some((u, v))
    }

    /// The arcs a pcurve's gap to this surface is read by its own formula at, asked brackets
    /// as narrow as `fine`
    /// ([`crate::pcurve_edge_gap`]), decided up front: a one-piece path sweep always (row
    /// PF1739); a screw smooth across its stations only where its net is too coarse for
    /// the ask, twice its bound past `fine` (row PF1756), since through the net a gap reads
    /// in closed form off the control points, and by the formula only by a search. `None`
    /// for the net.
    pub(crate) fn formula_arcs_for(&self, fine: f64) -> Option<(Option<Arcs>, Option<Arcs>)> {
        let arcs = self.one_piece_sweep_arcs()?;
        (!self.is_screw_sweep() || 2.0 * self.bound() > fine).then_some(arcs)
    }

    /// Whether a pcurve's gap to this surface is read by the definition's own formula, never
    /// through the net, whatever the pcurve, wherever the net is too coarse for the ask
    /// ([`crate::pcurve_edge_gap`], [`Procedural::formula_arcs_for`]): a one-piece path
    /// sweep or a screw smooth across its stations ([`Procedural::one_piece_sweep_arcs`]).
    /// Its brackets are then not held to the net's bound (row PF1756).
    #[must_use]
    pub fn gap_by_definition(&self) -> bool {
        self.one_piece_sweep_arcs().is_some()
    }

    /// Whether this is a sweep turned and pushed along a fixed axis ([`Motion::Screw`]): a
    /// definition that runs on past its stations' ends unchanged, so a curve traced on it
    /// may be read past its ends by its end piece continued (row PF1756).
    #[must_use]
    pub fn is_screw_sweep(&self) -> bool {
        matches!(
            &self.def,
            Definition::Sweep(Sweep {
                motion: Motion::Screw(_),
                ..
            })
        )
    }

    /// A bound on how far `S_u` jumps at a point strictly inside the box `u` x `v` where the
    /// definition's own formula is not C1 though [`Procedural::one_piece_sweep_arcs`] reads
    /// it as one: a screw's stations of widths equal only to their rounding
    /// ([`Screw::su_jump`]), nought for every other kind (row PF1756).
    pub(crate) fn su_jump(&self, u: Ivl, v: Ivl, near: Point2) -> f64 {
        match &self.def {
            Definition::Sweep(Sweep {
                profile,
                motion: Motion::Screw(m),
            }) => m.su_jump(u, profile.point(v, near.y)),
            _ => 0.0,
        }
    }

    /// How many stored numbers (knots, control points, stations, path pieces, volume maps) one
    /// evaluation of the definition over a box may read, its bases' included, at least 1. Read,
    /// not counted: no list and no base is visited.
    #[must_use]
    pub const fn reads(&self) -> usize {
        self.reads
    }

    /// The arcs a box is cut at in each direction (`None`: no breaks), each arc in `per`.
    /// An in-volume surface cuts at its base's breaks itself ([`Procedural::eval`]).
    pub(crate) fn cuts(&self, per: usize) -> ((Option<Arcs>, usize), (Option<Arcs>, usize)) {
        let g = self.profile().and_then(Profile::arcs);
        match &self.def {
            Definition::Revolution(_) => ((Some(TURN), per), (g, per)),
            Definition::Extrusion(_) | Definition::DraftWall(_) => ((g, per), (None, 1)),
            Definition::Sweep(_) => ((None, per), (g, per)),
            Definition::InVolume(_) | Definition::Blend(_) | Definition::Offset(_) => {
                ((None, per), (None, per))
            }
        }
    }

    /// The arcs whose formula [`Procedural::eval`] picks by its `near` in each direction
    /// `[u, v]` (a revolution's turn, a conic generator's arcs): `None` where the definition
    /// reads no `near` there. An enclosure over values on two arcs of one direction is read on
    /// one arc's formula only, so a caller that evaluates over intervals breaks them at
    /// these arcs' breaks first (row `PF1147`).
    #[must_use]
    pub fn near_arcs(&self) -> [Option<Arcs>; 2] {
        let ((u, _), (v, _)) = self.cuts(1);
        [u, v]
    }

    /// The point and partials to order 2 over every `(u, v)` in `uv`, certified, of an offset
    /// whose base is a net: from the definition, by the base's Taylor form about the middle of
    /// each of its pieces in the box, so the excess falls with the box's size. [`Procedural::eval`]
    /// over a jet reads the net in its basis form, whose second derivative's excess does not
    /// (row PF7151).
    ///
    /// `None` for any other definition, for a box of no width along an axis that stands on an
    /// inner knot of the base there (its two sides may part, and only one is read), and where a
    /// partial has no finite enclosure.
    #[must_use]
    pub fn offset_jet_over(&self, uv: Extent2d) -> Option<crate::patch::Jet> {
        match self.definition() {
            Definition::Offset(o) => o.jet_beside(uv),
            _ => None,
        }
    }

    /// `S(u, v)` from the definition.
    #[must_use]
    pub fn point(&self, uv: Point2) -> Point3 {
        self.eval(uv.x, uv.y, uv)
    }

    /// `S(u, v)` from the definition in any [`Trig`] scalar (`f64`, an enclosure in
    /// [`Ivl`]), with the arcs that hold `near`; an in-volume surface cuts a box at its
    /// base's breaks itself and reads no `near`.
    #[must_use]
    pub fn eval<T: Trig>(&self, u: T, v: T, near: Point2) -> Point3<T> {
        self.eval_at::<T, Top>(u, v, near)
    }

    /// The generator and the direction it runs in (`u` for an extrusion, `v` for a
    /// revolution and a sweep), for a kind that places a point of it by a formula
    /// ([`Procedural::placed`]); `None` for a drafted wall, an in-volume surface, a blend and
    /// an offset.
    pub(crate) fn generator_along(&self) -> Option<(Generator, ParamAxis)> {
        match &self.def {
            Definition::Revolution(r) => Some((r.profile.generator(), ParamAxis::V)),
            Definition::Extrusion(e) => Some((e.profile.generator(), ParamAxis::U)),
            Definition::Sweep(s) => Some((s.profile.generator(), ParamAxis::V)),
            Definition::DraftWall(_)
            | Definition::InVolume(_)
            | Definition::Blend(_)
            | Definition::Offset(_) => None,
        }
    }

    /// `S(u, v)` from the definition with the generator's point `g` read by the caller (at
    /// the parameter [`Procedural::generator_along`] names): a revolution's turn, an
    /// extrusion's rise and a path sweep's motion, each a formula in `T`, so a dual number
    /// carries the partials of `u`, `v` and `g` through it. A screw sweep's turn is its spans'
    /// closed form (`Screw::eval`: each span `u` meets, joined with their partials), so it
    /// places too (PF1756: a blend's stations on a twisted sweep's screw walls). `None` for
    /// the kinds with no generator.
    pub(crate) fn placed<T: Trig>(
        &self,
        u: T,
        v: T,
        g: Point3<T>,
        near: Point2,
    ) -> Option<Point3<T>> {
        match &self.def {
            Definition::Revolution(r) => {
                let (c, s) = TURN.cos_sin(u, TURN.piece(near.x, Approach::Above));
                Some(r.at(c, s, g))
            }
            Definition::Extrusion(e) => Some(e.at(v, g)),
            Definition::Sweep(s) => match &s.motion {
                Motion::Path(m) => Some(m.eval(u, g, Approach::Above)),
                Motion::Screw(m) => Some(m.eval(u, g)),
            },
            Definition::DraftWall(_)
            | Definition::InVolume(_)
            | Definition::Blend(_)
            | Definition::Offset(_) => None,
        }
    }

    /// [`Procedural::eval`] with the offsets a chain of bases may still hold bounded by `N`
    /// (the `base` module's nesting docs).
    pub(crate) fn eval_at<T: Trig, N: Depth>(&self, u: T, v: T, near: Point2) -> Point3<T> {
        match &self.def {
            Definition::Revolution(r) => {
                let (c, s) = TURN.cos_sin(u, TURN.piece(near.x, Approach::Above));
                r.at(c, s, r.profile.point(v, near.y))
            }
            Definition::Extrusion(e) => e.at(v, e.profile.point(u, near.x)),
            Definition::Sweep(s) => {
                let g = s.profile.point(v, near.y);
                match &s.motion {
                    Motion::Screw(m) => m.eval(u, g),
                    Motion::Path(m) => m.eval(u, g, Approach::Above),
                }
            }
            Definition::InVolume(iv) => iv.eval_at::<T, N>(u, v),
            Definition::Blend(b) => b.eval(u, v),
            Definition::Offset(o) => N::offset(o, u, v),
            Definition::DraftWall(w) => w.eval(u, v, near.x, Approach::Above),
        }
    }

    /// The partials `S^(i,j)` for every `i + j <= D`, from the definition; at a break,
    /// `side` picks the piece in each direction.
    #[must_use]
    pub fn jet<const D: usize>(&self, uv: Point2, side: [Approach; 2]) -> SurfaceJet<Vec3, D> {
        let zero = Vec3::splat(0.0);
        match &self.def {
            Definition::Revolution(r) => {
                revolution_jet(r, uv.x, side[0], &r.profile.jet::<D>(uv.y, side[1]))
            }
            Definition::Extrusion(e) => {
                let g = e.profile.jet::<D>(uv.x, side[0]);
                SurfaceJet::from_fn(|i, j| match (i, j) {
                    (0, 0) => g.point.to_vec() + e.along * uv.y,
                    (0, 1) => e.along,
                    (i, 0) => g.d.get(i - 1).copied().unwrap_or(zero),
                    _ => zero,
                })
            }
            Definition::Sweep(Sweep {
                profile,
                motion: Motion::Path(m),
            }) => {
                let near = if side[1] == Approach::Below {
                    uv.y.next_down()
                } else {
                    uv.y
                };
                // perf: the series' own sums to the first order, without its loops: the same numbers
                // where no divisor has partials, as a weighted profile's has
                if D <= 1 && profile.is_plain() {
                    let g = profile.point(D1::v(uv.y), near);
                    let p = m.eval(D1::u(uv.x), g, side[0]);
                    let of = |f: fn(D1<f64>) -> f64| Vec3::new(f(p.x), f(p.y), f(p.z));
                    return SurfaceJet::from_fn(|i, j| match (i, j) {
                        (0, 0) => of(|x| x.v),
                        (1, 0) => of(|x| x.du),
                        _ => of(|x| x.dv),
                    });
                }
                series::jet::<D>(
                    &PathAt {
                        m,
                        profile,
                        near,
                        side: side[0],
                    },
                    uv,
                )
            }
            Definition::Sweep(Sweep {
                profile,
                motion: Motion::Screw(s),
            }) => screw_jet(s, uv.x, side[0], &profile.jet::<D>(uv.y, side[1])),
            Definition::InVolume(iv) => iv.jet::<D>(uv, side),
            Definition::Blend(b) => b.jet::<D>(uv, side),
            Definition::Offset(o) => o.jet::<D>(uv, side),
            Definition::DraftWall(w) => {
                let line = WallLine::of::<D>(w, uv.x, side[0]);
                line.jet::<D>(w, uv.y)
            }
        }
    }

    /// A drafted wall's line at `u` ([`WallLine`]), for [`Procedural::jet_on_line`]; `None`
    /// for every other kind.
    pub(crate) fn wall_line<const D: usize>(&self, u: f64, side: Approach) -> Option<WallLine> {
        match &self.def {
            Definition::DraftWall(w) => Some(WallLine::of::<D>(w, u, side)),
            _ => None,
        }
    }

    /// [`Procedural::jet`] at `(u, v)` from the wall's line at `u` ([`Procedural::wall_line`],
    /// read with the same `D` and on the `u` side asked), bit for bit; `None` for a kind
    /// with no such line.
    pub(crate) fn jet_on_line<const D: usize>(
        &self,
        line: &WallLine,
        v: f64,
    ) -> Option<SurfaceJet<Vec3, D>> {
        match &self.def {
            Definition::DraftWall(w) => Some(line.jet::<D>(w, v)),
            _ => None,
        }
    }
}

/// A path sweep's point read in series ([`Procedural::jet`]): the motion at `u` on the `u`
/// side picked, of the profile's point at `v` read on the piece holding `near`.
struct PathAt<'a> {
    m: &'a PathMotion,
    profile: &'a Profile,
    near: f64,
    side: Approach,
}

impl series::SeriesPoint for PathAt<'_> {
    fn point<const W: usize>(
        &self,
        u: series::Ser<f64, W>,
        v: series::Ser<f64, W>,
    ) -> Point3<series::Ser<f64, W>> {
        self.m.eval(u, self.profile.point(v, self.near), self.side)
    }
}

/// A drafted wall's line at one `u`, `S(u, v) = g + v w` ([`DraftWall::column`]) read as
/// truncated series in `u` to the jet's order: the generator is read once per `u`, and each
/// `v` along it costs one product and one sum. The jet from it is [`Procedural::jet`]'s, bit
/// for bit, since that reads its wall through this too.
///
/// The series are stored to the order the jet asks (a first-order jet in a series of total
/// order 1, a second-order one in order 2), not to [`series::MAX`]: the work of each series
/// operation grows with the storage, and reading the generator was most of the cost of a
/// wall's mass (PF1689). A first-order line is seeded from the generator's own jet
/// ([`DraftWall::column_first`]); a higher one reads the generator in a dual of series.
#[derive(Debug, Clone, Copy)]
#[allow(
    clippy::large_enum_variant,
    reason = "one a line of samples, held on the stack while they are read: no allocation"
)]
pub(crate) enum WallLine {
    /// Stored to total order 1 (a jet of order 0 or 1).
    First(Line<2>),
    /// Stored to total order 2.
    Second(Line<3>),
    /// Stored to [`series::MAX`].
    Full(Line<{ series::MAX + 1 }>),
}

/// [`WallLine`]'s generator point and rise, as series stored to total order `W - 1`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Line<const W: usize> {
    g: Point3<series::Ser<f64, W>>,
    w: Vec3<series::Ser<f64, W>>,
}

impl<const W: usize> Line<W> {
    fn of(wall: &DraftWall, u: f64, side: Approach, order: usize) -> Self {
        let u_ser = series::Ser::<f64, W>::variable(u, 1.0, 0, order);
        let near = if side == Approach::Below {
            u.next_down()
        } else {
            u
        };
        let (g, w) = wall.column(u_ser, near, side);
        Self { g, w }
    }

    fn jet<const D: usize>(&self, wall: &DraftWall, v: f64, order: usize) -> SurfaceJet<Vec3, D> {
        let v = series::Ser::<f64, W>::variable(v, 1.0, 1, order);
        let p = wall.at(self.g, self.w, v);
        SurfaceJet::from_fn(|i, j| {
            if i + j > series::MAX {
                return Vec3::splat(f64::NAN);
            }
            Vec3::new(p.x.partial(i, j), p.y.partial(i, j), p.z.partial(i, j))
        })
    }
}

impl WallLine {
    fn of<const D: usize>(wall: &DraftWall, u: f64, side: Approach) -> Self {
        let (u, side) = wall.home_at(u, side);
        let order = D.min(series::MAX);
        match order {
            0 | 1 => {
                let (g, w) = wall.column_first(u, side);
                Self::First(Line { g, w })
            }
            2 => Self::Second(Line::of(wall, u, side, order)),
            _ => Self::Full(Line::of(wall, u, side, order)),
        }
    }

    fn jet<const D: usize>(&self, wall: &DraftWall, v: f64) -> SurfaceJet<Vec3, D> {
        let order = D.min(series::MAX);
        match self {
            Self::First(l) => {
                let [p, su, sv] = wall.at_first(l.g, l.w, v);
                SurfaceJet::from_fn(|i, j| match (i, j) {
                    (0, 0) => p,
                    (1, 0) => su,
                    (0, 1) => sv,
                    _ => Vec3::splat(f64::NAN),
                })
            }
            Self::Second(l) => l.jet::<D>(wall, v, order),
            Self::Full(l) => l.jet::<D>(wall, v, order),
        }
    }
}

impl Procedural {
    /// Whether the jet reads one profile at `v` and turns it by `u` ([`Procedural::profile_jet`]).
    #[must_use]
    pub fn has_profile_jet(&self) -> bool {
        matches!(
            &self.def,
            Definition::Revolution(_)
                | Definition::Sweep(Sweep {
                    motion: Motion::Screw(_),
                    ..
                })
        )
    }

    /// The profile's jet at `v` on the piece `side` picks, for the kinds whose jet reads the
    /// profile at `v` alone and turns it by `u` (a revolution, a screw sweep); `None` for the
    /// others. The same value [`Procedural::jet`] reads, so a caller may keep it across `u`
    /// ([`Procedural::jet_from_profile`]).
    #[must_use]
    pub fn profile_jet<const D: usize>(&self, v: f64, side: Approach) -> Option<CurveJet<D>> {
        match &self.def {
            Definition::Revolution(r) => Some(r.profile.jet::<D>(v, side)),
            Definition::Sweep(Sweep {
                profile,
                motion: Motion::Screw(_),
            }) => Some(profile.jet::<D>(v, side)),
            _ => None,
        }
    }

    /// [`Procedural::jet`] at `(u, v)` from the profile's jet `g` at `v` ([`Procedural::profile_jet`]),
    /// bit for bit; `None` for a kind with no such profile.
    #[must_use]
    pub fn jet_from_profile<const D: usize>(
        &self,
        u: f64,
        side: Approach,
        g: &CurveJet<D>,
    ) -> Option<SurfaceJet<Vec3, D>> {
        match &self.def {
            Definition::Revolution(r) => Some(revolution_jet(r, u, side, g)),
            Definition::Sweep(Sweep {
                motion: Motion::Screw(s),
                ..
            }) => Some(screw_jet(s, u, side, g)),
            _ => None,
        }
    }

    /// The turn at `u` ([`TurnAt`]) for [`Procedural::jet_from_profile_at`]; `None` for a
    /// kind with no profile jet, or a screw's order past what it keeps.
    pub(crate) fn turn_at<const D: usize>(&self, u: f64, side: Approach) -> Option<TurnAt<D>> {
        match &self.def {
            Definition::Revolution(_) => Some(TurnAt::Revolution(TURN.trig::<D>(u, side))),
            Definition::Sweep(Sweep {
                motion: Motion::Screw(s),
                ..
            }) => s.turns(u, side, D).map(TurnAt::Screw),
            _ => None,
        }
    }

    /// [`Procedural::jet_from_profile`] at the `u` and side `turn` was read at
    /// ([`Procedural::turn_at`]), bit for bit; `None` for a kind with no such profile, or a
    /// turn of another kind.
    pub(crate) fn jet_from_profile_at<const D: usize>(
        &self,
        turn: &TurnAt<D>,
        g: &CurveJet<D>,
    ) -> Option<SurfaceJet<Vec3, D>> {
        match (&self.def, turn) {
            (Definition::Revolution(r), TurnAt::Revolution(tu)) => {
                Some(revolution_jet_at(r, tu, g))
            }
            (
                Definition::Sweep(Sweep {
                    motion: Motion::Screw(s),
                    ..
                }),
                TurnAt::Screw(t),
            ) => Some(screw_jet_with(s, g, |i, j, pj| s.partial_on(t, i, j, pj))),
            _ => None,
        }
    }

    /// The unit normal along `S_u x S_v`, from the pieces `side` picks; `None` where the
    /// cross product is too short to point (the generator meeting the axis).
    #[must_use]
    pub fn normal(&self, uv: Point2, side: [Approach; 2]) -> Option<UnitVec3> {
        let j = self.jet::<1>(uv, side);
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        su.cross(sv).normalized()
    }

    /// The domain: a revolution's `u` periodic over `[0, 1]`; a generator's direction
    /// periodic for a conic's whole turn, else its range; an extrusion's `v` its range; a
    /// drafted wall's `u` periodic where it closes smoothly ([`DraftWall::closes`]). Read, not
    /// worked out: no base is visited.
    #[must_use]
    pub const fn domain(&self) -> UvDomain {
        self.domain
    }

    /// The exact NURBS image over `over`, in the same uv: the net restricted to `over`
    /// where `over` lies in its box; past it along a periodic direction, a net built over
    /// the quarter arcs that cover `over` (at most two turns), restricted. An end of `over` a
    /// rounding past a quarter arc's break opens no span of its own: the arc before it runs
    /// on to that end, as an analytic kind's does ([`Arcs::bezier`]).
    ///
    /// # Errors
    ///
    /// `Refused`: [`SurfaceError::EmptyExtent`], and [`SurfaceError::OutsideDomain`] past a
    /// bounded direction or over more than a period; [`SurfaceError::Procedural`] or
    /// [`SurfaceError::Nurbs`] only on overflow; [`SurfaceError::Procedural`] with
    /// [`ProceduralError::Inexact`] (`Unsupported`) for a sweep, whose net is not exact.
    pub fn to_nurbs(&self, over: &Extent2d) -> Result<NurbsSurface<3>, SurfaceError> {
        self.image(over, |n| crate::to_nurbs::restrict(n, over))
    }

    /// [`Procedural::to_nurbs`] over a box that encloses a trimmed region
    /// ([`Surface::to_nurbs_about`](crate::Surface::to_nurbs_about)).
    pub(crate) fn to_nurbs_about(
        &self,
        over: &Extent2d,
        trim: &crate::to_nurbs::Enclosed,
    ) -> Result<NurbsSurface<3>, SurfaceError> {
        self.image(over, |n| crate::to_nurbs::restrict_about(n, over, trim))
    }

    /// The exact net that covers `over`, cut to it by `cut`.
    fn image(
        &self,
        over: &Extent2d,
        cut: impl Fn(&NurbsSurface<3>) -> Result<NurbsSurface<3>, SurfaceError>,
    ) -> Result<NurbsSurface<3>, SurfaceError> {
        if matches!(
            self.def,
            Definition::Sweep(_)
                | Definition::InVolume(_)
                | Definition::Offset(_)
                | Definition::DraftWall(_)
        ) {
            return Err(SurfaceError::Procedural(ProceduralError::Inexact {
                bound: self.bound,
            }));
        }
        let d = self.domain();
        let [ur, vr] = [
            self.runs_on(ParamAxis::U, over.x_interval(), d.u),
            self.runs_on(ParamAxis::V, over.y_interval(), d.v),
        ];
        if !(ur || vr)
            && let Some((n, _)) = self.net_over(over)
        {
            return cut(n);
        }
        let have = self.net.domain();
        let cover = |axis, want: Extent1d, pd: ParamDomain, have: Extent1d| {
            let (min, max) = (want.min(), want.max());
            if min == max {
                return Err(SurfaceError::EmptyExtent { axis, at: min });
            }
            if have.min() <= min && max <= have.max() {
                return Ok(None);
            }
            let outside = SurfaceError::OutsideDomain { axis, min, max };
            match pd {
                ParamDomain::Periodic { period, .. } if max - min <= period => {
                    let (k0, k1) = ((4.0 * min).floor(), (4.0 * max).ceil());
                    if !(k0.abs() < 1e9 && k1.abs() < 1e9) || k1 - k0 > MAX_QUARTERS as f64 {
                        return Err(outside);
                    }
                    Ok(Some(Cover::Quarters(k0 as i64, k1 as i64)))
                }
                _ => Err(outside),
            }
        };
        let along = |axis, runs: bool, want: Extent1d, pd, have| {
            if runs {
                Ok(Some(Cover::Range(want)))
            } else {
                cover(axis, want, pd, have)
            }
        };
        let uq = along(ParamAxis::U, ur, over.x_interval(), d.u, have.x_interval())?;
        let vq = along(ParamAxis::V, vr, over.y_interval(), d.v, have.y_interval())?;
        let (n, _) = build(&self.def, uq, vq).map_err(SurfaceError::Procedural)?;
        cut(&n)
    }

    /// Whether `want` along `axis`, inside the domain `pd`, passes a quarter arc's break by a
    /// rounding at either end, so that the arc before the break runs on to that end
    /// ([`Arcs::runs_on`]). Cut out of whole quarter arcs, such an end would keep a span of its
    /// own a few ulps long, on which no Newton step or box test can place a point. Only where the
    /// net then keeps the definition's points at the same uv ([`crate::to_nurbs::SAME_UV`]): many
    /// turns from zero the ulps of the parameter are a real part of an arc, and the quarter arcs
    /// stay.
    fn runs_on(&self, axis: ParamAxis, want: Extent1d, pd: ParamDomain) -> bool {
        let (min, max) = (want.min(), want.max());
        let inside = match pd {
            ParamDomain::Periodic { .. } => true,
            ParamDomain::Bounded(b) => b.min() <= min && max <= b.max(),
            _ => false,
        };
        inside
            && min.abs().max(max.abs()) < 1e9
            && self
                .arcs_along(axis)
                .is_some_and(|a| a.runs_on(min, max, crate::to_nurbs::SAME_UV))
    }

    /// The quarter arcs the exact net is made of along `axis`: a revolution's turn, and a
    /// conic generator of a revolution or an extrusion.
    fn arcs_along(&self, axis: ParamAxis) -> Option<Arcs> {
        match (&self.def, axis) {
            (Definition::Revolution(_), ParamAxis::U) => Some(TURN),
            (Definition::Revolution(r), ParamAxis::V) => r.profile.arcs(),
            (Definition::Extrusion(e), ParamAxis::U) => e.profile.arcs(),
            _ => None,
        }
    }

    /// The point and partials to order 2 over every `(u, v)` in `uv`, certified, read from the
    /// definition itself (not its net): a sweep, a drafted wall, an in-volume surface or an
    /// offset, each cut at its breaks and enclosed as its certified fit encloses it. `None` for
    /// a revolution, an extrusion and a blend (their enclosures are
    /// [`Surface::swept_jet_over`](crate::Surface::swept_jet_over)'s and their exact nets'),
    /// and where a part is not enclosed.
    #[must_use]
    pub fn defining_jet_over(&self, uv: Extent2d) -> Option<crate::patch::Jet> {
        match &self.def {
            Definition::Sweep(s) => path::defining_jet(&s.profile, &s.motion, uv),
            Definition::DraftWall(w) => draft::defining_jet(w, uv),
            Definition::InVolume(iv) => iv.defining_jet(uv),
            Definition::Offset(o) => o.defining_jet(uv),
            Definition::Revolution(_) | Definition::Extrusion(_) | Definition::Blend(_) => None,
        }
    }

    /// A NURBS image of the definition over `over`, in the same uv, and the certified bound of
    /// its gap from the definition at the same uv: the exact image ([`Procedural::to_nurbs`])
    /// at bound 0 where there is one; for a kind with none (a drafted wall, a sweep, an
    /// in-volume surface and an offset), its own certified fit over `over` alone aimed at
    /// `within`, with the definition's breaks, joints and kinks inside `over` its own (row
    /// `PF2045`: a corner patch on the surface reads its partials along a side, which the
    /// whole net, aimed at the resolution, holds only to its bound over its cells' size); a
    /// sweep's of degree five along its motion, so its second derivatives hold too (row
    /// `PF2526`, `path::WINDOW_ALONG`).
    ///
    /// # Errors
    ///
    /// [`Procedural::to_nurbs`]'s for an exact kind; for a fitted kind,
    /// [`SurfaceError::OutsideDomain`] for `over` past its net's box,
    /// [`SurfaceError::Procedural`] over the fit's refusals, and
    /// [`ProceduralError::Inexact`] with the bound reached where the certificate stops past
    /// `within`.
    pub fn fit_over(
        &self,
        over: &Extent2d,
        within: f64,
    ) -> Result<(NurbsSurface<3>, f64), SurfaceError> {
        if let Definition::Revolution(_) | Definition::Extrusion(_) | Definition::Blend(_) =
            &self.def
        {
            return self.to_nurbs(over).map(|n| (n, 0.0));
        }
        let have = self.net.domain();
        for (axis, want, have) in [
            (ParamAxis::U, over.x_interval(), have.x_interval()),
            (ParamAxis::V, over.y_interval(), have.y_interval()),
        ] {
            let (min, max) = (want.min(), want.max());
            if !(have.min() <= min && max <= have.max()) {
                return Err(SurfaceError::OutsideDomain { axis, min, max });
            }
        }
        // (the cap on a net bounds the work of these)
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let fitted = match &self.def {
            Definition::DraftWall(w) => draft::fit_over(w, *over, within, budget, stop),
            Definition::Sweep(s) => {
                let along = path::WINDOW_ALONG;
                path::fit_over(&s.profile, &s.motion, *over, within, along, budget, stop)
            }
            Definition::InVolume(iv) => iv.fit_over(*over, within),
            Definition::Offset(o) => o.fit_over(*over, within),
            Definition::Revolution(_) | Definition::Extrusion(_) | Definition::Blend(_) => {
                return self.to_nurbs(over).map(|n| (n, 0.0));
            }
        };
        let (net, bound, ended) = fitted.map_err(SurfaceError::Procedural)?;
        if ended != Ended::Within {
            return Err(SurfaceError::Procedural(ProceduralError::Inexact { bound }));
        }
        Ok((net, bound))
    }

    /// Whether [`Self::invert`]'s foot is the net's, not polished on the definition after.
    pub(crate) const fn foot_is_nets(&self) -> bool {
        !matches!(
            self.def,
            Definition::Sweep(_)
                | Definition::InVolume(_)
                | Definition::Offset(_)
                | Definition::DraftWall(_)
        )
    }

    /// The nearest point of the surface to `p`, placed against `domain` (`None`: the net's
    /// box): the net's foot, and for a sweep (whose net is not exact) that foot polished on
    /// the definition by Newton steps within the net's box, each kept only where it comes
    /// nearer.
    pub(crate) fn invert(
        &self,
        p: Point3,
        near: Option<Point2>,
        domain: Option<&Extent2d>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Inversion<Point2>, SurfaceError> {
        let inv = crate::nurbs_invert::invert(&self.net, p, near, domain, budget, stop)?;
        if self.foot_is_nets() {
            return Ok(inv);
        }
        let start = inv.foot().at;
        if !(start.x.is_finite() && start.y.is_finite()) {
            return Ok(inv);
        }
        let uv = self.polish(p, start);
        let at = |uv: Point2| invert::foot(p, uv, self.point(uv));
        Ok(invert::invert(
            Closest::One(at(uv)),
            Periods::NONE,
            domain,
            at,
        ))
    }

    /// A point of the surface near `p` by Newton alone from `start` (no search): on the
    /// net ([`crate::nurbs_invert::local_foot`]), then, for a definition whose net is not
    /// exact, polished on the definition as [`Self::invert`] polishes its foot. `None` where
    /// `p` is not finite. Its distance from `p` bounds the nearest distance above; it may be
    /// a local nearest only (see [`crate::Surface::point_near`]).
    pub(crate) fn point_near(
        &self,
        p: Point3,
        start: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        let Some((uv, _)) = crate::nurbs_invert::local_foot(&self.net, p, start, budget, stop)?
        else {
            return Ok(None);
        };
        Ok(Some(
            if matches!(
                self.def,
                Definition::Sweep(_)
                    | Definition::InVolume(_)
                    | Definition::Offset(_)
                    | Definition::DraftWall(_)
            ) {
                self.polish(p, uv)
            } else {
                uv
            },
        ))
    }

    /// Newton on `|S - p|^2` from `uv`, within the net's box.
    fn polish(&self, p: Point3, mut uv: Point2) -> Point2 {
        let side = [Approach::Above, Approach::Above];
        let bx = self.net.domain();
        let mut best = (self.point(uv) - p).length_squared();
        for _ in 0..POLISH_STEPS {
            let j = self.jet::<2>(uv, side);
            let get = |i, k| j.get(i, k).unwrap_or(Vec3::splat(0.0));
            let (d, su, sv) = (get(0, 0) - p.to_vec(), get(1, 0), get(0, 1));
            let (suu, suv, svv) = (get(2, 0), get(1, 1), get(0, 2));
            let (gu, gv) = (su.dot(d), sv.dot(d));
            let (a, b, c) = (
                su.dot(su) + suu.dot(d),
                su.dot(sv) + suv.dot(d),
                sv.dot(sv) + svv.dot(d),
            );
            let det = a * c - b * b;
            if !(det.is_finite() && det > 0.0) {
                break;
            }
            let (du, dv) = ((c * gu - b * gv) / det, (a * gv - b * gu) / det);
            let next = bx.clamp_point(Point2::new(uv.x - du, uv.y - dv));
            let dist = (self.point(next) - p).length_squared();
            if dist.is_nan() || dist >= best {
                break;
            }
            (uv, best) = (next, dist);
        }
        uv
    }

    /// The same surface run the other way along `axis`, `S'(-u, v) = S(u, v)` (or in `v`),
    /// exactly: a revolution's turn by negating its axis, a generator's direction by the
    /// generator reversed, an extrusion's `v` by its vector negated, a screw's turn by its
    /// axis, stations and law's angles negated ([`Screw`]'s gap kept), an in-volume surface's
    /// by its direction flipped ([`InVolume::flip`]). The net is the
    /// original's reversed ([`NurbsSurface::reversed`], exact), with the same bound.
    #[must_use]
    pub fn reversed(&self, axis: ParamAxis) -> (Self, UvMap) {
        let def = match (&self.def, axis) {
            (Definition::Revolution(r), ParamAxis::U) => Definition::Revolution(Revolution {
                axis: -r.axis,
                ..r.clone()
            }),
            (Definition::Revolution(r), ParamAxis::V) => Definition::Revolution(Revolution {
                profile: r.profile.reversed(),
                ..r.clone()
            }),
            (Definition::Extrusion(e), ParamAxis::U) => Definition::Extrusion(Extrusion {
                profile: e.profile.reversed(),
                ..e.clone()
            }),
            (Definition::Extrusion(e), ParamAxis::V) => Definition::Extrusion(Extrusion {
                along: -e.along,
                v: Extent1d::new(-e.v.max(), -e.v.min()).unwrap_or(e.v),
                ..e.clone()
            }),
            (Definition::Sweep(s), ParamAxis::U) => Definition::Sweep(Sweep {
                motion: match &s.motion {
                    Motion::Screw(m) => Motion::Screw(m.reversed()),
                    Motion::Path(m) => Motion::Path(m.reversed()),
                },
                ..s.clone()
            }),
            (Definition::Sweep(s), ParamAxis::V) => Definition::Sweep(Sweep {
                profile: s.profile.reversed(),
                ..s.clone()
            }),
            (Definition::InVolume(iv), axis) => Definition::InVolume(iv.reversed(axis)),
            (Definition::Blend(b), axis) => Definition::Blend(b.reversed(axis)),
            (Definition::Offset(o), axis) => Definition::Offset(o.reversed(axis)),
            (Definition::DraftWall(w), axis) => Definition::DraftWall(w.reversed(axis)),
        };
        let s = Self {
            reads: enclose::numbers_read(&def),
            domain: domain_of(&def),
            def,
            net: Arc::new(self.net.reversed(axis)),
            bound: self.bound,
            ended: self.ended,
            // a placed wall's unplaced one is reversed with it (never fitted again)
            rebuilt: match (&self.def, &self.rebuilt) {
                (Definition::DraftWall(_), Rebuilt::Placed(b)) => {
                    Rebuilt::Placed(Arc::new(b.reversed(axis).0))
                }
                _ => Rebuilt::Unknown,
            },
            proved: Proved::default(),
        };
        (s, UvMap::negating(axis))
    }

    /// The image under `a`, on the same uv ([`UvMap::IDENTITY`]): an extrusion under any
    /// affine map (its generator's control data and vector mapped), a revolution or a sweep
    /// under a similarity (its axis the image's, turned for a mirror so `u` keeps its points;
    /// a screw's pitch and law scaled, its stations kept). The net is built again, except an
    /// in-volume surface's ([`InVolume`]) under any affine map: its fitted net's control
    /// points are mapped and its bound grown by the map's norm and the mapped points'
    /// rounding, with no refit. A drafted wall's is its unplaced net mapped once by the whole
    /// placement, however many maps placed it.
    ///
    /// # Errors
    ///
    /// [`SurfaceError::MapNotFinite`]; [`SurfaceError::NotSimilar`] (`Unsupported`) for a
    /// revolution or screw sweep under a map that is not a similarity (a path sweep takes any
    /// map); [`SurfaceError::Procedural`] for an image the definition refuses (flattened by
    /// the map).
    pub fn transformed(&self, a: &Affine) -> Result<(Self, UvMap), SurfaceError> {
        if !a.is_finite() {
            return Err(SurfaceError::MapNotFinite);
        }
        let axes = [a.x_axis(), a.y_axis(), a.z_axis()];
        let det = axes[0].cross(axes[1]).dot(axes[2]);
        let def = match &self.def {
            Definition::Revolution(r) => {
                if !similar(&axes) {
                    return Err(SurfaceError::NotSimilar);
                }
                let z = a.apply_vec(r.axis.as_vec()) * det.signum();
                Definition::Revolution(Revolution {
                    profile: r.profile.transformed(a)?,
                    origin: a.apply(r.origin),
                    axis: z.normalized().ok_or(SurfaceError::MapFlattens)?,
                })
            }
            Definition::Extrusion(e) => {
                let along = a.apply_vec(e.along);
                if along.length() == 0.0 {
                    return Err(SurfaceError::MapFlattens);
                }
                Definition::Extrusion(Extrusion {
                    profile: e.profile.transformed(a)?,
                    along,
                    v: e.v,
                })
            }
            Definition::Sweep(Sweep {
                profile,
                motion: Motion::Path(m),
            }) => {
                let (net, bound) = base::mapped_net(&self.net, self.bound, a)?;
                let def = Definition::Sweep(Sweep {
                    profile: profile.clone(),
                    motion: Motion::Path(m.transformed(a)),
                });
                // The unplaced sweep's surface, where this one is it to the bit or holds it.
                let rebuilt = match &self.rebuilt {
                    Rebuilt::Fitted if !m.flipped() && identity_bits(m.place()) => {
                        Rebuilt::Placed(Arc::new(self.clone()))
                    }
                    Rebuilt::Placed(b) => Rebuilt::Placed(Arc::clone(b)),
                    _ => Rebuilt::Unknown,
                };
                let s = Self {
                    reads: enclose::numbers_read(&def),
                    domain: domain_of(&def),
                    def,
                    net: Arc::new(net),
                    bound,
                    ended: self.ended,
                    rebuilt,
                    proved: Proved::default(),
                };
                return Ok((s, UvMap::IDENTITY));
            }
            Definition::Sweep(Sweep {
                profile,
                motion: Motion::Screw(s),
            }) => {
                if !similar(&axes) {
                    return Err(SurfaceError::NotSimilar);
                }
                let scale = scale_of(a, &[axes[0].length()]);
                let z = a.apply_vec(s.axis().as_vec()) * det.signum();
                let screw = s
                    .transformed(a.apply(s.origin()), z, scale, det < 0.0, |d| a.apply_vec(d))
                    .map_err(SurfaceError::Procedural)?;
                let profile = profile.screw_transformed(a, scale, &screw)?;
                Definition::Sweep(Sweep {
                    profile,
                    motion: Motion::Screw(screw),
                })
            }
            Definition::InVolume(iv) => Definition::InVolume(iv.transformed(a)?),
            Definition::Blend(b) => Definition::Blend(b.transformed(a)?),
            Definition::Offset(o) => Definition::Offset(o.transformed(a)?),
            Definition::DraftWall(w) => {
                let base = match &self.rebuilt {
                    Rebuilt::Placed(b) => Arc::clone(b),
                    // not placed: the wall itself, as fitted or reversed
                    Rebuilt::Fitted | Rebuilt::Unknown => Arc::new(self.clone()),
                };
                let s = Self::placed_wall(base, w, *a * *w.place())?;
                return Ok((s, UvMap::IDENTITY));
            }
        };
        let s = Self::new(def).map_err(SurfaceError::Procedural)?;
        Ok((s, UvMap::IDENTITY))
    }
}

// ---------------------------------------------------------------- extension

/// A NURBS generator's failed continuation, as the surface's error along `axis`.
fn edit_error(axis: ParamAxis) -> impl Fn(scx_nurbs::NurbsError) -> SurfaceError {
    move |cause| SurfaceError::Nurbs(NurbsSurfaceError::Edit { axis, cause })
}

impl Profile {
    /// The generator over a range that covers `to` (direction `axis` of the surface), with
    /// the old ends a NURBS generator was continued past; `None` where `to` lies in the
    /// direction's domain already. A line's range is widened; a conic's goes to the whole
    /// quarter arcs that cover it, at most a turn (the same conic, exactly); a NURBS
    /// generator is continued by its end pieces ([`NurbsCurve::extended`]).
    fn extended(
        &self,
        axis: ParamAxis,
        to: Extent1d,
    ) -> Result<Option<(Self, Vec<f64>)>, SurfaceError> {
        let domain = self.domain();
        if within(domain, to) {
            return Ok(None);
        }
        let outside = SurfaceError::OutsideDomain {
            axis,
            min: to.min(),
            max: to.max(),
        };
        let wide = self.range.union(to);
        match &self.shape {
            // A whole turn holds every `to` up to a period long; past that, no conic does.
            _ if domain.period().is_some() => Err(outside),
            Shape::Closed(Closed::Line { .. }) => Ok(Some((
                Self {
                    shape: self.shape.clone(),
                    range: wide,
                },
                Vec::new(),
            ))),
            Shape::Closed(Closed::Conic { .. }) => {
                let (k0, k1) = ((4.0 * wide.min()).floor(), (4.0 * wide.max()).ceil());
                if k1 - k0 > 4.0 {
                    return Err(outside);
                }
                let range = Extent1d::new(k0 / 4.0, k1 / 4.0).ok_or(outside)?;
                let shape = self.shape.clone();
                Ok(Some((Self { shape, range }, Vec::new())))
            }
            Shape::Nurbs(n) => {
                let c = n.extended(to).map_err(edit_error(axis))?;
                let (lo, hi) = (self.range.min(), self.range.max());
                let joints = [(to.min() < lo).then_some(lo), (to.max() > hi).then_some(hi)];
                let range = c.domain();
                Ok(Some((
                    Self {
                        shape: Shape::Nurbs(Arc::new(c)),
                        range,
                    },
                    joints.into_iter().flatten().collect(),
                )))
            }
            // the section is certified over its stretch only
            Shape::Meridian(_) => Err(outside),
        }
    }

    /// Whether the two generators are one curve, each over a range of its own: one line or
    /// conic, or two NURBS curves equal once each is continued over the other's range.
    fn one_run(&self, other: &Self) -> bool {
        let (Shape::Nurbs(a), Shape::Nurbs(b)) = (&self.shape, &other.shape) else {
            return self.shape == other.shape;
        };
        let on = |c: &NurbsCurve<3>, to: Extent1d| c.extended(c.domain().union(to));
        matches!((on(a, other.range), on(b, self.range)), (Ok(a), Ok(b)) if a == b)
    }
}

/// The joints an extension left: each continued NURBS generator end, as (direction, old end).
type Joints = Vec<(ParamAxis, f64)>;

impl Procedural {
    /// [`Procedural::extended_paid`] on no budget.
    #[cfg(test)]
    pub(crate) fn extended(&self, to: Extent2d) -> Result<Option<(Self, Joints)>, SurfaceError> {
        self.extended_paid(to, &mut Budget::unlimited(), &Stop::new())
    }

    /// The same surface over a domain that covers `to`, with the joints a continued NURBS
    /// generator left (direction, old end): a revolution's generator, an extrusion's
    /// generator and `v`, a sweep's generator, each by its definition ([`Profile`]'s
    /// rules), a screw sweep's turn by stations past its ends ([`Screw`]'s own kept), a path
    /// sweep's by its end legs run on ([`PathMotion::spanned_to`]); `None` where `to` lies in
    /// the domain.
    ///
    /// # Errors
    ///
    /// `Refused`: [`SurfaceError::OutsideDomain`] for more than a period of a periodic
    /// direction (a revolution's turn, a conic's whole turn) or more than a turn of a conic
    /// generator; `Unsupported`: [`SurfaceError::NotExtendable`] past a surface carried
    /// through a volume map or an offset (its fitted box); [`SurfaceError::Nurbs`] for a
    /// NURBS generator whose continuation is refused; [`SurfaceError::Procedural`] past a
    /// path sweep's ends where its law does not carry on ([`PathMotion::spanned_to`]) and
    /// where the extended definition's net cannot be built (overflow,
    /// [`ProceduralError::TooFine`]); a blend's march on the caller's budget and stop.
    pub(crate) fn extended_paid(
        &self,
        to: Extent2d,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Self, Joints)>, SurfaceError> {
        let (tu, tv) = (to.x_interval(), to.y_interval());
        let d = self.domain();
        let outside = |axis: ParamAxis, e: Extent1d| SurfaceError::OutsideDomain {
            axis,
            min: e.min(),
            max: e.max(),
        };
        let mut joints = Vec::new();
        let mut note = |axis: ParamAxis, at: Vec<f64>| {
            joints.extend(at.into_iter().map(|t| (axis, t)));
        };
        let def = match &self.def {
            Definition::Revolution(r) => {
                if !within(d.u, tu) {
                    return Err(outside(ParamAxis::U, tu));
                }
                r.profile.extended(ParamAxis::V, tv)?.map(|(profile, at)| {
                    note(ParamAxis::V, at);
                    Definition::Revolution(Revolution {
                        profile,
                        ..r.clone()
                    })
                })
            }
            Definition::Extrusion(e) => {
                let profile = e.profile.extended(ParamAxis::U, tu)?;
                let v = (!within(ParamDomain::Bounded(e.v), tv)).then(|| e.v.union(tv));
                if profile.is_none() && v.is_none() {
                    None
                } else {
                    let profile = profile.map_or_else(
                        || e.profile.clone(),
                        |(p, at)| {
                            note(ParamAxis::U, at);
                            p
                        },
                    );
                    Some(Definition::Extrusion(Extrusion {
                        profile,
                        along: e.along,
                        v: v.unwrap_or(e.v),
                    }))
                }
            }
            Definition::Sweep(sw) => {
                // A screw is continued past its turn by stations past its ends (the same screw,
                // its own stations kept); a path by its first and last legs run on past its
                // ends, as its definition reads them (row PF5521, [`PathMotion::spanned_to`]).
                let motion = if within(d.u, tu) {
                    None
                } else {
                    match &sw.motion {
                        Motion::Screw(m) => m
                            .turned_to(tu)
                            .map_err(SurfaceError::Procedural)?
                            .map(Motion::Screw),
                        Motion::Path(m) => m
                            .spanned_to(tu)
                            .map_err(SurfaceError::Procedural)?
                            .map(Motion::Path),
                    }
                };
                let profile = sw.profile.extended(ParamAxis::V, tv)?;
                if motion.is_none() && profile.is_none() {
                    None
                } else {
                    let profile = profile.map_or_else(
                        || sw.profile.clone(),
                        |(p, at)| {
                            note(ParamAxis::V, at);
                            p
                        },
                    );
                    let motion = motion.unwrap_or_else(|| sw.motion.clone());
                    // A path sweep refits its net in `Self::new`, under the fit's cap.
                    if let Motion::Screw(screw) = &motion {
                        let spans = screw.spans();
                        let points = profile.controls(FRAC_1_SQRT_2, None).pts.len();
                        if (2 * spans + 1).saturating_mul(points) > MAX_NET_POINTS {
                            return Err(SurfaceError::Procedural(ProceduralError::TooFine {
                                spans,
                            }));
                        }
                    }
                    Some(Definition::Sweep(Sweep { profile, motion }))
                }
            }
            Definition::InVolume(_) | Definition::Offset(_) => {
                let kind = if matches!(self.def, Definition::Offset(_)) {
                    "offset surface"
                } else {
                    "surface carried through a volume map"
                };
                for (axis, dom, e) in [(ParamAxis::U, d.u, tu), (ParamAxis::V, d.v, tv)] {
                    if !within(dom, e) {
                        return Err(SurfaceError::NotExtendable { axis, kind });
                    }
                }
                None
            }
            Definition::Blend(b) => b.extended(to, budget, stop)?.map(Definition::Blend),
            Definition::DraftWall(w) => w.extended(to)?.map(|(w, at)| {
                note(ParamAxis::U, at);
                Definition::DraftWall(w)
            }),
        };
        match def {
            None => Ok(None),
            Some(def) => Ok(Some((
                Self::new(def).map_err(SurfaceError::Procedural)?,
                joints,
            ))),
        }
    }
}

/// A revolution's jet at angle `u` from its profile's jet `g`.
fn revolution_jet<const D: usize>(
    r: &Revolution,
    u: f64,
    side: Approach,
    g: &CurveJet<D>,
) -> SurfaceJet<Vec3, D> {
    revolution_jet_at(r, &TURN.trig::<D>(u, side), g)
}

/// [`revolution_jet`] from the turn's trig at `u`, read once.
fn revolution_jet_at<const D: usize>(
    r: &Revolution,
    tu: &ArcTrig<D>,
    g: &CurveJet<D>,
) -> SurfaceJet<Vec3, D> {
    let zero = Vec3::splat(0.0);
    let z = r.axis.as_vec();
    let w0 = g.point - r.origin;
    SurfaceJet::from_fn(|i, j| {
        let gj = match j.checked_sub(1) {
            None => w0,
            Some(k) => g.d.get(k).copied().unwrap_or(zero),
        };
        let rj = r.radial(gj);
        let qj = z.cross(rj);
        let (c, s) = tu.nth(i);
        if i == 0 {
            let base = if j == 0 { g.point.to_vec() } else { gj };
            base + rj * (c - 1.0) + qj * s
        } else {
            rj * c + qj * s
        }
    })
}

/// A screw sweep's jet at `u` from its profile's jet `g`.
fn screw_jet<const D: usize>(
    s: &Screw,
    u: f64,
    side: Approach,
    g: &CurveJet<D>,
) -> SurfaceJet<Vec3, D> {
    // The turn is read once for every term (row PF2729: a span search, a tangent, a sine and
    // cosine and an arctangent per term made a coil's node normals 15% of its display plan),
    // bit for bit as each term would read it.
    match s.turns(u, side, D) {
        Some(t) => screw_jet_with(s, g, |i, j, pj| s.partial_on(&t, i, j, pj)),
        None => screw_jet_with(s, g, |i, j, pj| s.partial(u, side, i, j, pj)),
    }
}

/// [`screw_jet`] with the term `S^(i, j)` from `P^(j)` read by `partial`.
fn screw_jet_with<const D: usize>(
    s: &Screw,
    g: &CurveJet<D>,
    partial: impl Fn(usize, usize, Vec3) -> Vec3,
) -> SurfaceJet<Vec3, D> {
    let zero = Vec3::splat(0.0);
    SurfaceJet::from_fn(|i, j| {
        let pj = match j.checked_sub(1) {
            None => g.point - s.origin(),
            Some(k) => g.d.get(k).copied().unwrap_or(zero),
        };
        partial(i, j, pj)
    })
}

/// A turned kind's turn at one `u`, read once for a run of samples there
/// ([`Procedural::turn_at`]): a revolution's trig, a screw's `u` derivatives.
#[derive(Debug, Clone, Copy)]
#[allow(
    clippy::large_enum_variant,
    reason = "one a line of samples, held on the stack while they are read: no allocation"
)]
pub(crate) enum TurnAt<const D: usize> {
    /// A revolution's.
    Revolution(ArcTrig<D>),
    /// A screw sweep's.
    Screw(screw::Turns),
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Cylinder, Surface, Torus};
    use scx_base::hash::Rng;
    use scx_curve::{Circle, Ellipse, Line};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Length, Resolution};
    use scx_nurbs::KnotVector;

    const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

    fn ext(a: f64, b: f64) -> Extent1d {
        Extent1d::new(a, b).unwrap()
    }

    fn line(a: Point3, b: Point3) -> Curve {
        Curve::Line(Line::through(a, b).unwrap())
    }

    fn rev(g: &Curve, range: Extent1d) -> Procedural {
        Procedural::new(Revolution::new(g, range, Point3::ORIGIN, Vec3::Z).unwrap()).unwrap()
    }

    /// The pin's `cone()`: the line (2, 0, 0) to (1, 0, 3) about the z axis.
    fn cone() -> Procedural {
        rev(
            &line(Point3::new(2.0, 0.0, 0.0), Point3::new(1.0, 0.0, 3.0)),
            ext(0.0, 1.0),
        )
    }

    /// A surface is analytic by how it is held: a revolved line is a cone's points and a
    /// cylinder's net a cylinder's, and neither is; only the net has an exact net.
    #[test]
    fn a_net_or_a_revolution_of_an_analytic_shape_is_not_analytic() {
        let turned = Surface::Procedural(Arc::new(cone()));
        assert!(!turned.is_analytic() && turned.exact_net().is_none());
        let wall = Cylinder::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            Length::from_mm(2.0),
            Sense::Forward,
        )
        .unwrap();
        let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 3.0).unwrap();
        let net = Arc::new(wall.to_nurbs(&over).unwrap());
        let held = Surface::Nurbs(Arc::clone(&net));
        assert!(!held.is_analytic());
        assert!(std::ptr::eq(held.exact_net().unwrap(), &raw const *net));
    }

    /// The pin's `bezier()`: a cubic, not planar.
    fn bezier() -> Curve {
        let k = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [2.0, 0.0, 0.0],
            [2.5, 0.4, 0.5],
            [3.2, -0.2, 1.7],
            [2.7, 0.3, 3.0],
        ];
        Curve::Nurbs(Arc::new(NurbsCurve::new(k, pts, None).unwrap()))
    }

    fn grid() -> Vec<Point2> {
        let mut out = Vec::new();
        for i in 0..=24 {
            for j in 0..=10 {
                out.push(Point2::new(f64::from(i) / 24.0, f64::from(j) / 10.0));
            }
        }
        out
    }

    fn near(a: Point3, b: Point3, tol: f64) -> bool {
        (a - b).length() <= tol
    }

    fn samples(p: &Procedural) -> Vec<Point2> {
        let e = p.net().domain();
        let (lo, hi) = (e.min(), e.max());
        grid()
            .into_iter()
            .map(|t| Point2::new(lo.x + (hi.x - lo.x) * t.x, lo.y + (hi.y - lo.y) * t.y))
            .collect()
    }

    /// A revolution's pole lines are its generator's ends on the axis
    /// ([`Revolution::poles`]): a line to the axis has one at its end, a parabola's spline
    /// from its vertex one at its start, and each pole's iso line is that one point; a
    /// generator off the axis has none.
    #[test]
    fn a_revolutions_pole_lines_are_its_generators_ends_on_the_axis() {
        let apex = Point3::new(0.0, 0.0, 3.0);
        let s = Surface::Procedural(Arc::new(rev(
            &line(Point3::new(2.0, 0.0, 0.0), apex),
            ext(0.0, 1.0),
        )));
        assert_eq!(
            s.pole_lines(),
            [
                Some(Pole {
                    v: 1.0,
                    point: apex
                }),
                None
            ]
        );
        let k = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [4.0, 0.0, 4.0]];
        let bowl = NurbsCurve::new(k, pts, None).unwrap();
        let b = Surface::Procedural(Arc::new(rev(&Curve::Nurbs(Arc::new(bowl)), ext(0.0, 1.0))));
        let [Some(pole), None] = b.pole_lines() else {
            panic!("{:?}", b.pole_lines())
        };
        assert_eq!(pole.v, 0.0);
        for i in 0..8 {
            let p = b.point(Point2::new(f64::from(i) / 8.0, pole.v));
            assert!(near(p, pole.point, 1e-15), "{p:?}");
        }
        let off = Surface::Procedural(Arc::new(cone()));
        assert_eq!(off.pole_lines(), [None, None]);
    }

    /// Ported from the pin's `canonical_line_is_a_cone`: the line's revolution is the cone
    /// `x^2 + y^2 = (2 - z / 3)^2`, point for point, the quarter turn half way up at
    /// (0, 1.5, 1.5).
    #[test]
    fn a_line_revolved_is_a_cone() {
        let s = cone();
        let p = s.point(Point2::new(0.25, 0.5));
        assert!(near(p, Point3::new(0.0, 1.5, 1.5), 1e-15), "{p:?}");
        for uv in grid() {
            let p = s.point(uv);
            let rho = (p.x * p.x + p.y * p.y).sqrt();
            assert!((rho - (2.0 - p.z / 3.0)).abs() <= 1e-14, "{uv:?}");
            assert!((p.z - 3.0 * uv.y).abs() <= 1e-15);
            // The angle is the torus's quarter-arc turn of u.
            let want = TURN.angle(uv.x);
            let got = fmath::atan2(p.y, p.x).rem_euclid(core::f64::consts::TAU);
            let d = (got - want).abs();
            assert!(
                d <= 1e-13 || (d - core::f64::consts::TAU).abs() <= 1e-13,
                "{uv:?}"
            );
        }
        assert_eq!(s.domain().v, ParamDomain::Bounded(ext(0.0, 1.0)));
    }

    /// Ported from the pin's `sweep_iso_curve_is_a_circle`: the iso line along `u` at
    /// `v = 0.5` is the circle of radius 1.5 at height 1.5, and along `v` the generator.
    #[test]
    fn the_sweep_iso_line_is_a_circle() {
        let s = cone();
        for i in 0..=40 {
            let p = s.point(Point2::new(f64::from(i) / 40.0, 0.5));
            assert!((p.z - 1.5).abs() <= 1e-15);
            assert!(((p.x * p.x + p.y * p.y).sqrt() - 1.5).abs() <= 1e-14);
            let g = s.point(Point2::new(0.0, f64::from(i) / 40.0));
            let t = f64::from(i) / 40.0;
            assert!(near(g, Point3::new(2.0 - t, 0.0, 3.0 * t), 1e-15));
        }
    }

    /// Ported from the pin's `generator_rotation_and_equality`: the cubic turned a quarter
    /// is at (0, 2, 0) at `v = 0`; a copy is equal, a reversal is not.
    #[test]
    fn a_generator_turns_and_a_copy_is_equal() {
        let s = rev(&bezier(), ext(0.0, 1.0));
        let p = s.point(Point2::new(0.25, 0.0));
        assert!(near(p, Point3::new(0.0, 2.0, 0.0), 1e-15), "{p:?}");
        assert_eq!(s.clone(), s);
        let (r, _) = s.reversed(ParamAxis::U);
        assert_ne!(r, s);
        assert_eq!(r.reversed(ParamAxis::U).0, s);
        // Every point is the generator's point turned about z by the quarter-arc angle.
        let Curve::Nurbs(g) = bezier() else {
            unreachable!()
        };
        for uv in grid() {
            let q = g.point(uv.y, Approach::Above).unwrap();
            let (c, sn) = TURN.cos_sin(uv.x, TURN.piece(uv.x, Approach::Above));
            let want = Point3::new(q[0] * c - q[1] * sn, q[0] * sn + q[1] * c, q[2]);
            assert!(near(s.point(uv), want, 1e-14), "{uv:?}");
        }
    }

    /// An off-axis circle revolved is the torus, to the rounding.
    #[test]
    fn an_off_axis_circle_revolved_is_a_torus() {
        let (big, small) = (3.0, 1.25);
        let f = Frame::new(Point3::new(big, 0.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
        // x = X, y = Z: the tube's circle from the outer equator, upward.
        assert!(near(
            f.y().as_vec().to_point(),
            Point3::new(0.0, 0.0, 1.0),
            1e-15
        ));
        let c = Curve::Circle(Circle::new(f, Length::from_mm(small), Sense::Forward).unwrap());
        let s = rev(&c, ext(0.0, core::f64::consts::TAU));
        let t = Torus::new(
            Frame::WORLD,
            Length::from_mm(big),
            Length::from_mm(small),
            Sense::Forward,
        )
        .unwrap();
        for uv in grid() {
            assert!(near(s.point(uv), t.point(uv), 1e-14), "{uv:?}");
            let n = s.normal(uv, ABOVE).unwrap();
            assert!((*n - *t.normal(uv)).length() <= 1e-12, "{uv:?}");
        }
        assert!(matches!(s.domain().v, ParamDomain::Periodic { .. }));
    }

    /// A skew line revolved is the hyperboloid `x^2 + y^2 - (z tan a)^2 = r^2`.
    #[test]
    fn a_skew_line_revolved_is_a_hyperboloid() {
        let (r, a) = (1.5_f64, 0.6_f64);
        let g = Curve::Line(
            Line::new(
                Point3::new(r, 0.0, 0.0),
                Vec3::new(0.0, fmath::sin(a), fmath::cos(a)),
            )
            .unwrap(),
        );
        let s = rev(&g, ext(-2.0, 2.0));
        for uv in grid() {
            let uv = Point2::new(uv.x, 4.0 * uv.y - 2.0);
            let p = s.point(uv);
            let lhs = p.x * p.x + p.y * p.y - fmath::powi(p.z * fmath::tan(a), 2);
            assert!((lhs - r * r).abs() <= 1e-13, "{uv:?} {lhs}");
        }
    }

    /// An ellipse extruded is the elliptic cylinder `x^2 / a^2 + y^2 / b^2 = 1`.
    #[test]
    fn an_ellipse_extruded_is_an_elliptic_cylinder() {
        let (a, b) = (3.0, 2.0);
        let e = Ellipse::new(
            Frame::WORLD,
            Length::from_mm(a),
            Length::from_mm(b),
            Sense::Forward,
        )
        .unwrap();
        let along = Vec3::new(0.5, 0.0, 4.0);
        let d = Extrusion::new(
            &Curve::Ellipse(e),
            ext(0.0, core::f64::consts::TAU),
            along,
            ext(0.0, 1.0),
        )
        .unwrap();
        let s = Procedural::new(d).unwrap();
        for uv in grid() {
            let p = s.point(uv);
            let q = p - along * uv.y;
            assert!((q.x * q.x / (a * a) + q.y * q.y / (b * b) - 1.0).abs() <= 1e-14);
            assert!(q.z.abs() <= 1e-15);
            let j = s.jet::<2>(uv, ABOVE);
            assert_eq!(j.get(0, 1).unwrap(), along);
            assert_eq!(j.get(1, 1).unwrap(), Vec3::splat(0.0));
        }
    }

    /// A whole turn stated from an angle off the quarter arcs, `[a, a + 2 pi]` (a closed
    /// ellipse rim's seam, row `PF3013`), is one turn of `u` from `a`'s parameter: periodic,
    /// and the record's range rebuilds to the bit. A turn read from two angles a rounding
    /// apart is not one turn: past it is refused, short of it is bounded.
    #[test]
    fn a_whole_turn_from_any_angle_is_periodic() {
        let e = Curve::Ellipse(
            Ellipse::new(
                Frame::WORLD,
                Length::from_mm(3.0),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let (along, v) = (Vec3::new(0.5, 0.0, 4.0), ext(0.0, 1.0));
        for a in [2.2066, 4.0766, -1.0, 0.0, core::f64::consts::PI] {
            let tau = core::f64::consts::TAU;
            let d = Extrusion::new(&e, ext(a, a + tau), along, v).unwrap();
            let r = d.range();
            assert_eq!(r.max(), r.min() + 1.0, "{a}");
            let again = Extrusion::from_generator(&d.generator(), r, along, v).unwrap();
            assert_eq!(again, d, "{a}");
            let s = Procedural::new(d).unwrap();
            assert!(
                matches!(s.domain().u, ParamDomain::Periodic { period, .. } if period == 1.0),
                "{a}"
            );
            // The seam closes: the turn's two ends are one point.
            let (p, q) = (
                s.point(Point2::new(r.min(), 0.5)),
                s.point(Point2::new(r.max(), 0.5)),
            );
            assert!(near(p, q, 1e-14), "{a}");
            if a == 2.2066 {
                let past = Extrusion::new(&e, ext(a, (a + tau).next_up()), along, v);
                assert!(matches!(past, Err(ProceduralError::Range { .. })), "{a}");
                let short = Extrusion::new(&e, ext(a, (a + tau).next_down()), along, v).unwrap();
                let s = Procedural::new(short).unwrap();
                assert!(matches!(s.domain().u, ParamDomain::Bounded(_)), "{a}");
            }
        }
    }

    fn all() -> Vec<Procedural> {
        let circle = |o: Point3, z: Vec3, r: f64| {
            let f = Frame::new(o, z, Vec3::new(0.3, 1.0, 0.2)).unwrap();
            Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Reversed).unwrap())
        };
        let mut out = vec![
            cone(),
            rev(&bezier(), ext(0.0, 1.0)),
            rev(
                &circle(Point3::new(4.0, 1.0, 2.0), Vec3::new(0.2, 1.0, 0.1), 1.0),
                ext(-FRAC_PI_2, core::f64::consts::PI),
            ),
        ];
        let e = Extrusion::new(
            &bezier(),
            ext(0.0, 1.0),
            Vec3::new(1.0, -2.0, 0.5),
            ext(-1.0, 2.0),
        );
        out.push(Procedural::new(e.unwrap()).unwrap());
        let e = Extrusion::new(
            &circle(Point3::new(1e3, -2e3, 5e2), Vec3::Z, 250.0),
            ext(0.0, core::f64::consts::TAU),
            Vec3::new(0.0, 1.0, 30.0),
            ext(0.0, 1.0),
        );
        out.push(Procedural::new(e.unwrap()).unwrap());
        let r = Revolution::new(
            &line(Point3::new(1.0, 2.0, 3.0), Point3::new(-1.0, 5.0, 4.0)),
            ext(-0.5, 2.0),
            Point3::new(0.5, 0.25, -1.0),
            Vec3::new(1.0, 1.0, 1.0),
        );
        out.push(Procedural::new(r.unwrap()).unwrap());
        out
    }

    fn scale(p: &Procedural) -> f64 {
        p.net()
            .points()
            .points()
            .iter()
            .flatten()
            .fold(1.0_f64, |m, x| m.max(x.abs()))
    }

    /// The net is the definition to its bound (plus each side's own evaluation rounding),
    /// and the bound is a few roundings of the size.
    #[test]
    fn the_net_is_the_definition_within_its_bound() {
        for s in all() {
            let sc = scale(&s);
            assert!(
                s.bound() > 0.0 && s.bound() <= 64.0 * f64::EPSILON * sc,
                "{}",
                s.bound()
            );
            for uv in samples(&s) {
                let n = s.net().point(uv.to_array(), ABOVE).unwrap();
                let gap = (Point3::from_array(n) - s.point(uv)).length();
                assert!(gap <= s.bound() + 64.0 * f64::EPSILON * sc, "{uv:?} {gap}");
            }
        }
    }

    /// The jet's partials are the definition's: central differences of the point.
    #[test]
    fn the_jet_is_the_derivative_of_the_point() {
        for s in all() {
            let sc = scale(&s);
            for uv in samples(&s).into_iter().step_by(7) {
                let j = s.jet::<2>(uv, ABOVE);
                // The jet's point is the same formula by another evaluation order.
                let p0 = j.get(0, 0).unwrap().to_point();
                assert!(
                    p0.distance(s.point(uv)) <= 8.0 * f64::EPSILON * sc,
                    "{uv:?}"
                );
                let h = 1e-6;
                for (i, d) in [(1, 0), (0, 1)] {
                    let e = Point2::new(h * f64::from(i), h * f64::from(d));
                    let fd = (s.point(Point2::new(uv.x + e.x, uv.y + e.y))
                        - s.point(Point2::new(uv.x - e.x, uv.y - e.y)))
                        * (0.5 / h);
                    let got = j.get(i as usize, d as usize).unwrap();
                    assert!((fd - got).length() <= 1e-6 * sc * 10.0, "{uv:?} {i}{d}");
                }
            }
        }
    }

    /// A revolution's `u` range past the seam by a rounding (a face's seam pcurve at
    /// `-1e-16`) is one turn: its box is the net's over the turn, not the definition's
    /// interval form over a NURBS generator's spans. A range across the seam is the two
    /// pieces' boxes, each the net's (research 74 §99).
    #[test]
    fn a_revolution_box_past_its_seam_is_the_turns() {
        let s = rev(&bezier(), ext(0.0, 1.0));
        let surf = Surface::from(s.clone());
        let turn = surf.box_over(Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap());
        let past = Extent2d::from_bounds(-2.2e-16, 0.0, 1.0 + 4.4e-16, 1.0).unwrap();
        assert!(turn.is_some());
        assert_eq!(surf.box_over(past), turn);
        let across = Extent2d::from_bounds(-0.25, 0.0, 0.25, 1.0).unwrap();
        let (b, halves) = (
            surf.box_over(across).unwrap(),
            [(0.75, 1.0), (0.0, 0.25)].map(|(a, c)| {
                surf.box_over(Extent2d::from_bounds(a, 0.0, c, 1.0).unwrap())
                    .unwrap()
            }),
        );
        let joined = halves[0].union(halves[1]);
        for (m, n) in [(b.min(), joined.min()), (b.max(), joined.max())] {
            assert!((m - n).length() <= 1e-12, "{b:?} {joined:?}");
        }
    }

    /// The certified box holds the definition's points, inside the net's box and past it.
    #[test]
    fn boxes_and_hulls_hold_the_definition() {
        let mut rng = Rng::new(0x9e0c);
        for s in all() {
            let surf = Surface::from(s.clone());
            let e = s.net().domain();
            let (lo, hi) = (e.min(), e.max());
            for k in 0..20 {
                let pick = |rng: &mut Rng, a: f64, b: f64| a + (b - a) * rng.next_f64();
                let (u0, v0) = (pick(&mut rng, lo.x, hi.x), pick(&mut rng, lo.y, hi.y));
                let (u1, v1) = (pick(&mut rng, u0, hi.x), pick(&mut rng, v0, hi.y));
                // Every fifth box reaches past the net's box (a periodic `u` past a turn).
                let past = if k % 5 == 0 { 0.6 } else { 0.0 };
                let uv = Extent2d::from_bounds(u0, v0, u1 + past, v1).unwrap();
                let b = surf.box_over(uv).unwrap();
                let a = surf.range_along(Vec3::new(0.3, -1.0, 0.7), uv).unwrap();
                for i in 0..=6 {
                    for j in 0..=6 {
                        let t = Point2::new(
                            u0 + (u1 + past - u0) * f64::from(i) / 6.0,
                            v0 + (v1 - v0) * f64::from(j) / 6.0,
                        );
                        let p = s.point(t);
                        let (m, n) = (b.min(), b.max());
                        assert!(
                            m.x <= p.x
                                && p.x <= n.x
                                && m.y <= p.y
                                && p.y <= n.y
                                && m.z <= p.z
                                && p.z <= n.z,
                            "{t:?}"
                        );
                        let d = Vec3::new(0.3, -1.0, 0.7).dot(p.to_vec());
                        assert!(a.lo <= d && d <= a.hi, "{t:?}");
                    }
                }
            }
            let h = surf.hulls().unwrap();
            for uv in samples(&s) {
                let at = Extent2d::from_bounds(uv.x, uv.y, uv.x, uv.y).unwrap();
                // A cell is half open: the net's top edge is in none.
                let Some((_, cell)) = h.containing(&at) else {
                    let top = s.net().domain().max();
                    assert!(uv.x == top.x || uv.y == top.y, "{uv:?}");
                    continue;
                };
                let p = s.point(uv);
                let b = cell.bbox().unwrap();
                let (lo, hi) = (b.min(), b.max());
                assert!(
                    lo.x <= p.x
                        && p.x <= hi.x
                        && lo.y <= p.y
                        && p.y <= hi.y
                        && lo.z <= p.z
                        && p.z <= hi.z,
                    "{uv:?}"
                );
            }
        }
    }

    /// `to_nurbs` is the definition over the box, inside the net's box and past it along a
    /// periodic `u`; a bounded direction past its range is refused.
    #[test]
    fn to_nurbs_inside_and_past_the_net() {
        for s in all() {
            let e = s.net().domain();
            let (lo, hi) = (e.min(), e.max());
            let sc = scale(&s);
            let inside = Extent2d::from_bounds(
                lo.x + 0.1 * (hi.x - lo.x),
                lo.y,
                lo.x + 0.8 * (hi.x - lo.x),
                lo.y + 0.5 * (hi.y - lo.y),
            )
            .unwrap();
            let mut boxes = vec![inside];
            if matches!(s.definition(), Definition::Revolution(_)) {
                boxes.push(Extent2d::from_bounds(0.6, lo.y, 1.4, hi.y).unwrap());
                boxes.push(Extent2d::from_bounds(-0.3, lo.y, 0.2, hi.y).unwrap());
            }
            for b in boxes {
                let n = s.to_nurbs(&b).unwrap();
                assert!(n.domain().are_same(&b));
                for t in grid() {
                    let uv = Point2::new(
                        b.min().x + (b.max().x - b.min().x) * t.x,
                        b.min().y + (b.max().y - b.min().y) * t.y,
                    );
                    let p = Point3::from_array(n.point(uv.to_array(), ABOVE).unwrap());
                    assert!(near(p, s.point(uv), 1e-13 * sc), "{uv:?}");
                }
            }
            let past = Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y + 1.0).unwrap();
            if !matches!(s.domain().v, ParamDomain::Periodic { .. }) {
                let err = s.to_nurbs(&past).unwrap_err();
                assert_eq!(err.name(), "extent_outside_domain");
            }
        }
    }

    /// A box whose ends pass quarter turns by a rounding (a face's uv box, PF7160) gives a net
    /// over the whole of it, in as many spans as the quarters it covers, none a sliver: each
    /// at least half a quarter arc long. Its points are the definition's, the ends' included.
    #[test]
    fn a_box_a_rounding_past_its_quarters_opens_no_sliver_span() {
        let (mut turns, mut parts) = (0, 0);
        for s in all() {
            let (d, e, sc) = (s.domain(), s.net().domain(), scale(&s));
            for (axis, pd) in [(ParamAxis::U, d.u), (ParamAxis::V, d.v)] {
                if s.arcs_along(axis).is_none() {
                    continue;
                }
                for (from, to) in [(0, 1), (0, 2), (0, 3), (1, 3), (-2, 1), (3, 5)] {
                    for (below, above) in [(3.5e-16, 6.7e-16), (0.0, 6.7e-16), (3.5e-16, 0.0)] {
                        let (lo, hi) = (f64::from(from) / 4.0 - below, f64::from(to) / 4.0 + above);
                        match pd {
                            ParamDomain::Periodic { .. } => turns += 1,
                            ParamDomain::Bounded(b) if b.min() <= lo && hi <= b.max() => parts += 1,
                            _ => continue,
                        }
                        let b = match axis {
                            ParamAxis::U => Extent2d::from_bounds(lo, e.min().y, hi, e.max().y),
                            ParamAxis::V => Extent2d::from_bounds(e.min().x, lo, e.max().x, hi),
                        }
                        .unwrap();
                        let n = s.to_nurbs(&b).unwrap();
                        assert_eq!(n.domain(), b, "{axis:?} {from}..{to}");
                        let mut knots = n.knots(axis).to_vec();
                        knots.dedup();
                        assert_eq!(knots.len(), usize::try_from(to - from).unwrap() + 1);
                        assert!(
                            knots.windows(2).all(|w| w[1] - w[0] >= 0.125),
                            "{axis:?} {from}..{to}: {knots:?}"
                        );
                        let ends = [Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)];
                        for t in grid().into_iter().chain(ends) {
                            let at =
                                |a: f64, b: f64, t: f64| if t < 1.0 { a + (b - a) * t } else { b };
                            let uv = Point2::new(
                                at(b.min().x, b.max().x, t.x),
                                at(b.min().y, b.max().y, t.y),
                            );
                            let p = Point3::from_array(n.point(uv.to_array(), ABOVE).unwrap());
                            assert!(near(p, s.point(uv), 1e-13 * sc), "{axis:?} {uv:?}");
                        }
                    }
                }
            }
        }
        assert!(turns > 0 && parts > 0, "{turns} {parts}");
    }

    /// Many turns from zero, 60 ulps of the parameter are a real part of an arc: run on over them,
    /// the arc would be 2.5e-5 mm off at a radius of 1e6 at the same uv (review 1225P). The box keeps its
    /// quarter arcs there, whichever end passes, both, and on the reversed surface.
    #[test]
    fn a_box_many_turns_from_zero_keeps_its_points_at_the_same_uv() {
        let g = line(Point3::new(1e6, 0.0, 0.0), Point3::new(1e6, 0.0, 1.0));
        let s = rev(&g, ext(0.0, 1.0));
        let a = 134_217_728.0_f64; // 2^27
        let d = 60.0 * (a.next_up() - a);
        let far = [
            (a, a + 0.25 + d),
            (a - d, a + 0.25),
            (a - d, a + 0.25 + d),
            (-a - 0.25 - d, -a),
            (-a - 0.25, -a + d),
        ];
        for s in [s.clone(), s.reversed(ParamAxis::U).0] {
            for (lo, hi) in far {
                assert!(!s.runs_on(ParamAxis::U, ext(lo, hi), s.domain().u));
                let b = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
                let n = s.to_nurbs(&b).unwrap();
                assert_eq!(n.domain(), b);
                for i in 0..=64 {
                    let uv = Point2::new((lo + (hi - lo) * f64::from(i) / 64.0).min(hi), 0.5);
                    let p = Point3::from_array(n.point(uv.to_array(), ABOVE).unwrap());
                    assert!(near(p, s.point(uv), 1e-13 * scale(&s)), "{lo}..{hi} {uv:?}");
                }
            }
        }
    }

    /// A rim 0.0006 mm round the axis at a height of 1e6 is within the reach of
    /// [`Revolution::poles`], but its opposite points are not within it of each other: the whole
    /// net keeps it open, and so does a box of a part of the turn, though its few rows are that
    /// near each other (review 1227H: joined, they were 4.6e-4 mm off). At either end of the
    /// generator, from zero and from a later break, cut from the whole net and built anew.
    #[test]
    fn a_box_of_a_turn_makes_no_pole_the_whole_turn_has_not() {
        let rim = Point3::new(0.0006, 0.0, 1e6);
        let top = Point3::new(2.0, 0.0, 1e6 + 1.0);
        let past = 6.7e-16;
        let turns = [
            (0.0, 0.25),
            (0.0, 0.25 + past),
            (0.25 - past, 0.5),
            (0.5, 0.75 + past),
            (0.9, 1.1),
        ];
        for (g, v) in [(line(rim, top), 0.0), (line(top, rim), 1.0)] {
            let s = rev(&g, ext(0.0, 1.0));
            for (lo, hi) in turns {
                let b = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
                let n = s.to_nurbs(&b).unwrap();
                for i in 0..=16 {
                    let uv = Point2::new((lo + (hi - lo) * f64::from(i) / 16.0).min(hi), v);
                    let p = Point3::from_array(n.point(uv.to_array(), ABOVE).unwrap());
                    assert!(near(p, s.point(uv), 1e-13 * scale(&s)), "{lo}..{hi} {uv:?}");
                }
            }
        }
    }

    /// A true pole, on the axis to within rounding, is the same one point in the net of every box
    /// built anew, whichever part of the turn it covers and at either end of the generator. A box
    /// cut out of quarter arcs has it to the rounding of the cut's own knot insertions.
    #[test]
    fn a_pole_is_one_point_and_the_same_in_every_box() {
        let f = Frame::new(
            Point3::new(3e4, 1e5, -2e4),
            Vec3::new(0.2, 1.0, 0.1),
            Vec3::X,
        )
        .unwrap();
        let g = Curve::Circle(Circle::new(f, Length::from_mm(7.0), Sense::Forward).unwrap());
        let half = ext(0.0, core::f64::consts::PI);
        let r = Revolution::new(&g, half, f.origin(), f.x().as_vec()).unwrap();
        let s = Procedural::new(r).unwrap();
        let ParamDomain::Bounded(d) = s.domain().v else {
            unreachable!()
        };
        let column = |u: (f64, f64), last: bool| -> Vec<[f64; 3]> {
            let b = Extent2d::from_bounds(u.0, d.min(), u.1, d.max()).unwrap();
            let n = s.to_nurbs(&b).unwrap();
            let at = |r: &[[f64; 3]]| if last { r.last() } else { r.first() }.copied();
            n.points().rows().filter_map(at).collect()
        };
        for last in [false, true] {
            let whole = column((0.0, 1.0), last);
            let pole = whole[0];
            for (u, cut) in [
                ((0.0, 1.0), 0.0),
                ((0.0, 0.25 + 6.7e-16), 0.0),
                ((0.25 - 6.7e-16, 0.5), 0.0),
                ((0.5, 0.75 + 6.7e-16), 0.0),
                ((0.9, 1.1), 4.0 * f64::EPSILON * scale(&s)),
            ] {
                let points = column(u, last);
                let near = |p: &[f64; 3]| p.iter().zip(&pole).all(|(a, b)| (a - b).abs() <= cut);
                assert!(points.iter().all(near), "{u:?} {points:?}");
            }
        }
    }

    /// Such a box from a pole keeps the pole one point of the net, as the whole net does: a
    /// half circle turned about its own diameter, from its pole to a rounding past its middle.
    #[test]
    fn a_box_a_rounding_past_a_quarter_keeps_its_pole_one_point() {
        let f = Frame::new(
            Point3::new(3e4, 1e5, -2e4),
            Vec3::new(0.2, 1.0, 0.1),
            Vec3::X,
        )
        .unwrap();
        let g = Curve::Circle(Circle::new(f, Length::from_mm(7.0), Sense::Forward).unwrap());
        let r = Revolution::new(
            &g,
            ext(0.0, core::f64::consts::PI),
            f.origin(),
            f.x().as_vec(),
        );
        let s = Procedural::new(r.unwrap()).unwrap();
        let n = s
            .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25 + 6.7e-16).unwrap())
            .unwrap();
        let mut knots = n.knots(ParamAxis::V).to_vec();
        knots.dedup();
        assert_eq!(knots, [0.0, 0.25 + 6.7e-16]);
        let points: Vec<_> = n
            .points()
            .rows()
            .filter_map(|r| r.first().copied())
            .collect();
        assert_eq!(points.len(), 9);
        assert!(
            points.iter().all(|p| Some(p) == points.first()),
            "{points:?}"
        );
    }

    /// Reversal is exact and its own inverse; a transform maps every point.
    #[test]
    fn reversal_and_transform_map_every_point() {
        let maps = [
            Affine::rotation(Point3::new(1.0, 2.0, 0.5), Vec3::new(0.3, 1.0, -0.2), 0.7).unwrap(),
            Affine::uniform_scaling(Point3::new(-1.0, 0.0, 2.0), 2.5).unwrap(),
            Affine::reflection(Point3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.5, 0.0)).unwrap(),
        ];
        let shear = Affine::from_axes(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.7, 1.0, 0.0),
            Vec3::new(0.0, 0.2, 1.5),
            Point3::new(1.0, 1.0, 1.0),
        );
        for s in all() {
            let sc = scale(&s);
            for axis in [ParamAxis::U, ParamAxis::V] {
                let (r, m) = s.reversed(axis);
                assert_eq!(r.reversed(axis).0, s);
                for uv in samples(&s) {
                    assert!(
                        near(r.point(m.apply(uv)), s.point(uv), 1e-15 * sc),
                        "{uv:?}"
                    );
                }
            }
            let mut all_maps = maps.to_vec();
            if matches!(s.definition(), Definition::Extrusion(_)) {
                all_maps.push(shear);
            } else {
                assert_eq!(s.transformed(&shear).unwrap_err().name(), "map_not_similar");
            }
            for a in &all_maps {
                let (t, m) = s.transformed(a).unwrap();
                assert_eq!(m, UvMap::IDENTITY);
                for uv in samples(&s).into_iter().step_by(5) {
                    let want = a.apply(s.point(uv));
                    assert!(near(t.point(uv), want, 1e-13 * sc * 3.0), "{uv:?}");
                }
            }
        }
    }

    /// Inversion reads the net: a point on the surface inverts to itself within the bound.
    #[test]
    fn inversion_finds_points_on_the_surface() {
        for s in all() {
            let surf = Surface::from(s.clone());
            let sc = scale(&s);
            for uv in samples(&s).into_iter().step_by(17) {
                let p = s.point(uv);
                let inv = surf
                    .invert(p, None, None, &mut Budget::new(1_000_000), &Stop::new())
                    .unwrap();
                let f = inv.foot();
                assert!(f.distance <= 1e-9 * sc, "{uv:?} {}", f.distance);
            }
        }
    }

    #[test]
    fn refusals_are_typed() {
        let l = line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 1.0));
        let on = Revolution::new(&l, ext(0.0, 1.0), Point3::ORIGIN, Vec3::Z).unwrap_err();
        assert_eq!(
            (on.name(), on.kind()),
            ("procedural_on_axis", ErrorKind::Refused)
        );
        let z = Revolution::new(&l, ext(0.0, 1.0), Point3::ORIGIN, Vec3::splat(0.0)).unwrap_err();
        assert_eq!(z, ProceduralError::ZeroDirection);
        let flat = Extrusion::new(&l, ext(0.0, 1.0), Vec3::new(0.0, 0.0, 2.0), ext(0.0, 1.0));
        assert_eq!(flat.unwrap_err(), ProceduralError::Flat);
        let c =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
        // past one turn (a part arc is taken since PF1758, `part_arcs_keep_the_closed_form`)
        let past = Revolution::new(&c, ext(0.0, 7.0), Point3::new(5.0, 0.0, 0.0), Vec3::Y);
        assert!(matches!(past.unwrap_err(), ProceduralError::Range { .. }));
        let b = bezier();
        let short = Revolution::new(&b, ext(0.0, 0.5), Point3::ORIGIN, Vec3::Z).unwrap_err();
        assert_eq!(short.name(), "procedural_range");
        let e = SurfaceError::Procedural(short);
        assert_eq!(
            (e.kind(), e.name()),
            (ErrorKind::Refused, "procedural_failed")
        );
        assert!(std::error::Error::source(&e).is_some());
        assert!(!ProceduralError::Flat.to_string().is_empty());
    }

    /// PF1758: a conic over any part of a turn keeps its closed form. `Generator::conic_arc`
    /// gives the range in the quarter-arc parameter (whole quarters exactly at quarter
    /// angles) and the exact NURBS image in the same parameter; a revolution of a part arc
    /// reads the circle at that parameter, and its net agrees with the definition.
    #[test]
    fn part_arcs_keep_the_closed_form() {
        let (o, a, b) = (Point3::new(5.0, 0.0, 0.0), Vec3::X, Vec3::Y);
        let (g, whole, _) = Generator::conic_arc(o, a, b, ext(0.0, FRAC_PI_2)).unwrap();
        assert_eq!((whole.min(), whole.max()), (0.0, 0.25));
        assert!(matches!(g, Generator::Conic { .. }));
        for (lo, hi) in [(0.0, 1.0), (0.3, 2.0), (-0.4, 0.2), (0.1, 6.0)] {
            let (g, range, n) = Generator::conic_arc(o, a, b, ext(lo, hi)).unwrap();
            assert!(n.domain().are_same(&range), "{lo} {hi}");
            for i in 0..=16 {
                let t = range.min() + (range.max() - range.min()) * f64::from(i) / 16.0;
                let phi = TURN.angle(t);
                let want = o + a * fmath::cos(phi) + b * fmath::sin(phi);
                let got = Point3::from_array(n.point(t, Approach::Above).unwrap());
                assert!(
                    got.distance(want) <= 1e-14,
                    "{lo} {hi} {t}: {got:?} {want:?}"
                );
            }
            let r = Revolution::from_generator(&g, range, Point3::ORIGIN, UnitVec3::Y).unwrap();
            let s = Procedural::new(r).unwrap();
            for i in 0..=8 {
                let v = range.min() + (range.max() - range.min()) * f64::from(i) / 8.0;
                let uv = Point2::new(0.0, v);
                let side = [Approach::Above; 2];
                let on_net = Point3::from_array(s.net().point([0.0, v], side).unwrap());
                assert!(
                    on_net.distance(s.point(uv)) <= s.bound() + 1e-14,
                    "{lo} {hi} {v}"
                );
                let phi = TURN.angle(v);
                let want = o + a * fmath::cos(phi) + b * fmath::sin(phi);
                assert!(s.point(uv).distance(want) <= 1e-14);
            }
        }
        let c =
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
        let part = Revolution::new(&c, ext(0.3, 2.0), Point3::new(5.0, 0.0, 0.0), Vec3::Y);
        assert_eq!(part.unwrap().range().min(), TURN.parameter(0.3));
        let past = Generator::conic_arc(o, a, b, ext(0.0, 7.0)).unwrap_err();
        assert_eq!(past.name(), "procedural_range");
    }

    // ------------------------------------------------------------ the screw sweep

    fn screw(o: Point3, k: Vec3, pitch: f64, turn: Extent1d, law: Option<RadialLaw>) -> Screw {
        Screw::new(o, k, pitch, turn, law, Resolution::DEFAULT).unwrap()
    }

    fn swept(g: &Curve, range: Extent1d, m: Screw) -> Procedural {
        Procedural::new(Sweep::new(g, range, m).unwrap()).unwrap()
    }

    fn the_screw(p: &Procedural) -> &Screw {
        let Definition::Sweep(s) = p.definition() else {
            unreachable!()
        };
        let Motion::Screw(m) = s.motion() else {
            unreachable!()
        };
        m
    }

    /// A line with a law, a cubic about a skew axis, and a coil: the circle in a plane of
    /// the axis, two whole turns.
    fn sweeps() -> Vec<Procedural> {
        let law = RadialLaw::new(Vec3::X, vec![0.0, 2.0], vec![0.0, 0.5]).unwrap();
        let a = swept(
            &line(Point3::new(4.0, 0.0, 0.0), Point3::new(5.0, 0.0, 1.0)),
            ext(0.0, 1.0),
            screw(Point3::ORIGIN, Vec3::Z, 1.5, ext(0.0, 3.0), Some(law)),
        );
        let b = swept(
            &bezier(),
            ext(0.0, 1.0),
            screw(
                Point3::new(0.5, 0.25, -1.0),
                Vec3::new(1.0, 1.0, 1.0),
                -2.0,
                ext(-1.0, 2.0),
                None,
            ),
        );
        let f = Frame::new(Point3::new(6.0, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap();
        let c = Curve::Circle(Circle::new(f, Length::from_mm(1.5), Sense::Forward).unwrap());
        let coil = swept(
            &c,
            ext(0.0, core::f64::consts::TAU),
            screw(
                Point3::ORIGIN,
                Vec3::Z,
                3.0,
                ext(0.0, 2.0 * core::f64::consts::TAU),
                None,
            ),
        );
        vec![a, b, coil]
    }

    /// Along an iso-`u` line a screw sweep's turn is read once (PF1689: a coil's mass read a
    /// tangent, a sine and cosine and an arctangent at every inner sample), and a
    /// revolution's trig: every jet from the line is the surface's own to the bit, to the
    /// first and the second order, at the stations from either side and between them, with
    /// a law and without.
    #[test]
    fn an_iso_u_line_reads_a_turned_kinds_jet_bit_for_bit() {
        fn check<const D: usize>(p: &Procedural, us: &[f64]) -> usize {
            let sides = [Approach::Below, Approach::Above];
            let surface = Surface::Procedural(Arc::new(p.clone()));
            let mut jets = surface.jets::<D>();
            let mut n = 0;
            for &u in us {
                for su in sides {
                    let mut line = jets.iso_u(u, su);
                    for v in [0.0, 0.3, 0.5, 1.0] {
                        for sv in sides {
                            let got = line.jet(v, sv);
                            let want = p.jet::<D>(Point2::new(u, v), [su, sv]);
                            for i in 0..=D {
                                for j in 0..=D - i {
                                    let (g, w) = (got.get(i, j).unwrap(), want.get(i, j).unwrap());
                                    assert_eq!(
                                        [g.x, g.y, g.z].map(f64::to_bits),
                                        [w.x, w.y, w.z].map(f64::to_bits),
                                        "({u}, {v}) {su:?} {sv:?} ({i}, {j})"
                                    );
                                    n += 1;
                                }
                            }
                        }
                    }
                }
            }
            n
        }
        let mut n = 0;
        for p in sweeps() {
            let m = the_screw(&p);
            let mut us: Vec<f64> = m.stations().to_vec();
            let turn = m.turn();
            us.extend([0.37, 0.61].map(|f| turn.min() + f * (turn.max() - turn.min())));
            n += check::<1>(&p, &us) + check::<2>(&p, &us);
        }
        let r = rev(&bezier(), ext(0.0, 1.0));
        n += check::<1>(&r, &[0.0, 0.25, 0.4, 1.0]) + check::<2>(&r, &[0.0, 0.25, 0.4, 1.0]);
        assert!(n > 1000, "{n}");
    }

    /// The screw of a point is the helix, and of a line along the axis the cylinder: on the
    /// line (3, 0, 0) to (3, 0, 1) about z with pitch `pi`, `S(u, v)` is
    /// `(3 cos theta, 3 sin theta, v + theta / 2)`, `theta` the definition's angle at `u`, the
    /// stations' angles their own.
    #[test]
    fn a_point_screwed_is_the_helix_and_a_line_the_cylinder() {
        let m = screw(
            Point3::ORIGIN,
            Vec3::Z,
            core::f64::consts::PI,
            ext(0.0, 5.0),
            None,
        );
        let s = swept(
            &line(Point3::new(3.0, 0.0, 0.0), Point3::new(3.0, 0.0, 1.0)),
            ext(0.0, 1.0),
            m,
        );
        let m = the_screw(&s);
        for &t in m.stations() {
            assert_eq!(m.turn_at(t), t);
        }
        let mut last = f64::NEG_INFINITY;
        for i in 0..=2000 {
            let u = 5.0 * f64::from(i) / 2000.0;
            let th = m.turn_at(u);
            assert!(th > last && (th - u).abs() <= 0.1, "{u}");
            last = th;
            for j in 0..=4 {
                let v = f64::from(j) / 4.0;
                let p = s.point(Point2::new(u, v));
                let (sn, c) = fmath::sin_cos(th);
                let want = Point3::new(3.0 * c, 3.0 * sn, v + 0.5 * th);
                assert!(near(p, want, 1e-14), "{u} {v} {p:?}");
                assert!(((p.x * p.x + p.y * p.y).sqrt() - 3.0).abs() <= 1e-14);
            }
        }
        assert_eq!(s.domain().u, ParamDomain::Bounded(ext(0.0, 5.0)));
        assert_eq!(s.domain().v, ParamDomain::Bounded(ext(0.0, 1.0)));
        assert!(s.closed_form().is_none());
    }

    /// The law moves the radius: the line's foot at (4, 0, 0) is at radius `4 + 0.5 theta / 2`
    /// on the law's first stretch and `4.5` past it.
    #[test]
    fn the_law_moves_the_radius() {
        let s = sweeps().swap_remove(0);
        let m = the_screw(&s);
        for i in 0..=300 {
            let u = 3.0 * f64::from(i) / 300.0;
            let th = m.turn_at(u);
            let p = s.point(Point2::new(u, 0.0));
            let want = 4.0 + m.law().unwrap().offset(th);
            assert!(
                ((p.x * p.x + p.y * p.y).sqrt() - want).abs() <= 1e-14,
                "{u}"
            );
            assert!(
                (p.z - 1.5 * th / core::f64::consts::TAU).abs() <= 1e-14,
                "{u}"
            );
        }
        assert_eq!(m.law().unwrap().offset(1.0), 0.25);
        assert_eq!(m.law().unwrap().offset(2.5), 0.5);
    }

    /// The net is the definition within the screw's gap plus the net's rounding; the gap is
    /// inside the resolution's approximation and reached (a dense look at a widest span finds
    /// at least half of it).
    #[test]
    fn the_net_is_the_screw_within_its_gap() {
        let goal = Resolution::DEFAULT.approx().mm();
        for s in sweeps() {
            let m = the_screw(&s);
            let sc = scale(&s);
            // The sweep's net rounds its trigonometry at every station.
            let round = 256.0 * f64::EPSILON * sc;
            assert!(m.approx() > 0.0 && m.approx() <= goal, "{}", m.approx());
            assert!(
                s.bound() >= m.approx() && s.bound() <= m.approx() + round,
                "{} {} {round}",
                s.bound(),
                m.approx()
            );
            let st = m.stations();
            let widest = st.windows(2).enumerate().fold((0, 0.0_f64), |b, (i, w)| {
                if w[1] - w[0] > b.1 {
                    (i, w[1] - w[0])
                } else {
                    b
                }
            });
            let mut seen = 0.0_f64;
            let e = s.net().domain();
            let vr = ext(e.min().y, e.max().y);
            for i in 0..m.spans() {
                let dense = if i == widest.0 { 400 } else { 4 };
                for a in 0..=dense {
                    let u = st[i] + (st[i + 1] - st[i]) * f64::from(a) / f64::from(dense);
                    for b in 0..=6 {
                        let uv = Point2::new(u, vr.min() + vr.length() * f64::from(b) / 6.0);
                        let n = s.net().point(uv.to_array(), ABOVE).unwrap();
                        let gap = (Point3::from_array(n) - s.point(uv)).length();
                        assert!(gap <= s.bound() + round, "{uv:?} {gap} {}", s.bound());
                        seen = seen.max(gap);
                    }
                }
            }
            assert!(seen >= 0.5 * m.approx(), "{seen} {}", m.approx());
        }
    }

    /// Whether `u` is clear of every station by `h` (the turn's second partials step there).
    fn clear(m: &Screw, u: f64, h: f64) -> bool {
        m.stations().iter().all(|&s| (s - u).abs() > h)
    }

    /// The jet's partials are central differences of the point (first order) and of the
    /// first-order jet (second), away from the stations; at a station the side picks the span.
    #[test]
    fn the_sweep_jet_is_the_derivative_of_the_point() {
        let h = 1e-6;
        for s in sweeps() {
            let sc = scale(&s);
            let m = the_screw(&s).clone();
            let diff = |uv: Point2, du: bool, of: (usize, usize)| -> Vec3 {
                let e = if du {
                    Point2::new(h, 0.0)
                } else {
                    Point2::new(0.0, h)
                };
                let at = |q: Point2| s.jet::<1>(q, ABOVE).get(of.0, of.1).unwrap();
                (at(Point2::new(uv.x + e.x, uv.y + e.y)) - at(Point2::new(uv.x - e.x, uv.y - e.y)))
                    * (0.5 / h)
            };
            for uv in samples(&s).into_iter().step_by(7) {
                // The generator's knots step its second partials too (a quarter arc's).
                let vk = s.net().knots(ParamAxis::V);
                if !clear(&m, uv.x, 4.0 * h) || vk.iter().any(|&k| (k - uv.y).abs() <= 4.0 * h) {
                    continue;
                }
                let j = s.jet::<2>(uv, ABOVE);
                let p0 = j.get(0, 0).unwrap().to_point();
                assert!(
                    p0.distance(s.point(uv)) <= 16.0 * f64::EPSILON * sc,
                    "{uv:?}"
                );
                let checks = [
                    ((1, 0), true, (0, 0)),
                    ((0, 1), false, (0, 0)),
                    ((2, 0), true, (1, 0)),
                    ((1, 1), false, (1, 0)),
                    ((0, 2), false, (0, 1)),
                ];
                for (want, du, of) in checks {
                    let fd = diff(uv, du, of);
                    let got = j.get(want.0, want.1).unwrap();
                    assert!(
                        (fd - got).length() <= 1e-5 * sc,
                        "{uv:?} {want:?} {fd:?} {got:?}"
                    );
                }
            }
            // At an inner station the two sides are each their span's.
            if let Some(&t) = m.stations().get(1) {
                let e = s.net().domain();
                let vr = ext(e.min().y, e.max().y);
                let uv = Point2::new(t, vr.min() + 0.3 * vr.length());
                for side in [Approach::Above, Approach::Below] {
                    let j = s.jet::<1>(uv, [side, Approach::Above]);
                    let off = if side == Approach::Above { 1e-7 } else { -1e-7 };
                    let fd = (s.point(Point2::new(t + off, uv.y)) - s.point(uv)) * (1.0 / off);
                    assert!(
                        (fd - j.get(1, 0).unwrap()).length() <= 1e-5 * sc,
                        "{side:?}"
                    );
                }
            }
        }
    }

    /// The certified box and the range along a direction hold the definition's points.
    #[test]
    fn sweep_boxes_hold_the_definition() {
        let mut rng = Rng::new(0x5c3e);
        let dir = Vec3::new(0.3, -1.0, 0.7);
        for s in sweeps() {
            let surf = Surface::from(s.clone());
            let e = s.net().domain();
            let (lo, hi) = (e.min(), e.max());
            for k in 0..20 {
                let pick = |rng: &mut Rng, a: f64, b: f64| a + (b - a) * rng.next_f64();
                let (u0, v0) = (pick(&mut rng, lo.x, hi.x), pick(&mut rng, lo.y, hi.y));
                let (u1, v1) = if k % 4 == 0 {
                    (u0, v0)
                } else {
                    (pick(&mut rng, u0, hi.x), pick(&mut rng, v0, hi.y))
                };
                let uv = Extent2d::from_bounds(u0, v0, u1, v1).unwrap();
                let b = surf.box_over(uv).unwrap();
                let a = surf.range_along(dir, uv).unwrap();
                for i in 0..=8 {
                    for j in 0..=8 {
                        let t = Point2::new(
                            u0 + (u1 - u0) * f64::from(i) / 8.0,
                            v0 + (v1 - v0) * f64::from(j) / 8.0,
                        );
                        let p = s.point(t);
                        let (m, n) = (b.min(), b.max());
                        assert!(
                            m.x <= p.x
                                && p.x <= n.x
                                && m.y <= p.y
                                && p.y <= n.y
                                && m.z <= p.z
                                && p.z <= n.z,
                            "{t:?}"
                        );
                        let d = dir.dot(p.to_vec());
                        assert!(a.lo <= d && d <= a.hi, "{t:?}");
                    }
                }
            }
        }
    }

    /// The net is not the definition, so a sweep's exact NURBS is refused by name.
    #[test]
    fn a_sweep_has_no_exact_nurbs() {
        for s in sweeps() {
            let e = s.net().domain();
            let err = s.to_nurbs(&e).unwrap_err();
            assert_eq!(
                (err.name(), err.kind()),
                ("procedural_failed", ErrorKind::Unsupported)
            );
            let SurfaceError::Procedural(ProceduralError::Inexact { bound }) = err else {
                unreachable!("{err:?}")
            };
            assert_eq!(bound, s.bound());
        }
    }

    /// Reversal is exact and its own inverse; a similarity maps every point; a shear is
    /// refused.
    #[test]
    fn sweep_reversal_and_transform_map_every_point() {
        let maps = [
            Affine::rotation(Point3::new(1.0, 2.0, 0.5), Vec3::new(0.3, 1.0, -0.2), 0.7).unwrap(),
            Affine::uniform_scaling(Point3::new(-1.0, 0.0, 2.0), 2.5).unwrap(),
            Affine::reflection(Point3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.5, 0.0)).unwrap(),
        ];
        let shear = Affine::from_axes(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.7, 1.0, 0.0),
            Vec3::new(0.0, 0.2, 1.5),
            Point3::new(1.0, 1.0, 1.0),
        );
        for s in sweeps() {
            let sc = scale(&s);
            for axis in [ParamAxis::U, ParamAxis::V] {
                let (r, m) = s.reversed(axis);
                assert_eq!(r.reversed(axis).0, s);
                for uv in samples(&s) {
                    assert!(
                        near(r.point(m.apply(uv)), s.point(uv), 8.0 * f64::EPSILON * sc),
                        "{axis:?} {uv:?}"
                    );
                }
            }
            assert_eq!(s.transformed(&shear).unwrap_err().name(), "map_not_similar");
            for a in &maps {
                let (t, m) = s.transformed(a).unwrap();
                assert_eq!(m, UvMap::IDENTITY);
                for uv in samples(&s).into_iter().step_by(5) {
                    let want = a.apply(s.point(uv));
                    assert!(near(t.point(uv), want, 3e-13 * sc), "{uv:?}");
                }
            }
        }
    }

    /// A point on the sweep inverts to itself, to the definition, not to the net's gap.
    #[test]
    fn sweep_inversion_finds_points_on_the_surface() {
        for s in sweeps() {
            let surf = Surface::from(s.clone());
            let sc = scale(&s);
            for uv in samples(&s).into_iter().step_by(17) {
                let p = s.point(uv);
                let inv = surf
                    .invert(p, None, None, &mut Budget::new(1_000_000), &Stop::new())
                    .unwrap();
                let f = inv.foot();
                assert!(f.distance <= 1e-9 * sc, "{uv:?} {}", f.distance);
            }
        }
    }

    #[test]
    fn sweep_refusals_are_typed() {
        let m = screw(Point3::ORIGIN, Vec3::Z, 1.0, ext(0.0, 1.0), None);
        let on = line(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 1.0));
        let e = Sweep::new(&on, ext(0.0, 1.0), m.clone()).unwrap_err();
        assert_eq!(
            (e.name(), e.kind()),
            ("procedural_on_axis", ErrorKind::Refused)
        );
        // A law that moves the axis line off it is a sweep.
        let law = RadialLaw::new(Vec3::X, vec![0.0, 1.0], vec![1.0, 2.0]).unwrap();
        let moved = screw(Point3::ORIGIN, Vec3::Z, 1.0, ext(0.0, 1.0), Some(law));
        assert!(Sweep::new(&on, ext(0.0, 1.0), moved).is_ok());
        let zero = Screw::new(
            Point3::ORIGIN,
            Vec3::Z,
            0.0,
            ext(0.0, 1.0),
            None,
            Resolution::DEFAULT,
        );
        assert_eq!(zero.unwrap_err().name(), "procedural_zero_pitch");
        let tilt =
            RadialLaw::new(Vec3::new(1.0, 0.0, 1.0), vec![0.0, 1.0], vec![0.0, 1.0]).unwrap();
        let tilted = Screw::new(
            Point3::ORIGIN,
            Vec3::Z,
            1.0,
            ext(0.0, 1.0),
            Some(tilt),
            Resolution::DEFAULT,
        );
        assert_eq!(tilted.unwrap_err(), ProceduralError::Law);
        let fine = Resolution::new(Length::from_mm(1e-12)).unwrap();
        let many = Screw::new(Point3::ORIGIN, Vec3::Z, 1e3, ext(0.0, 1e3), None, fine).unwrap_err();
        assert_eq!(
            (many.name(), many.kind()),
            ("procedural_too_fine", ErrorKind::Exhausted)
        );
        let e = SurfaceError::Procedural(ProceduralError::Inexact { bound: 1e-7 });
        assert_eq!(e.kind(), ErrorKind::Unsupported);
        assert!(!ProceduralError::ZeroPitch.to_string().is_empty());
    }

    fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
        Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
    }

    fn extended(p: &Procedural, to: Extent2d) -> (Procedural, Joints) {
        p.extended(to).unwrap().unwrap()
    }

    /// A line generator is widened: the extended cone is the cone `r = 2 - z / 3` past its
    /// old `v`, the same surface on it.
    #[test]
    fn an_extended_line_revolution_is_its_cone() {
        let c = cone();
        let (e, joints) = extended(&c, boxed(0.0, -0.5, 1.0, 1.5));
        assert!(joints.is_empty());
        assert_eq!(e.domain().v, ParamDomain::Bounded(ext(-0.5, 1.5)));
        for i in 0..=20 {
            for j in 0..=20 {
                let uv = Point2::new(f64::from(i) / 20.0, -0.5 + 2.0 * f64::from(j) / 20.0);
                let p = e.point(uv);
                let r = fmath::hypot(p.x, p.y);
                assert!((r - (2.0 - p.z / 3.0)).abs() <= 1e-14 * 8.0, "{uv:?}");
                if (0.0..=1.0).contains(&uv.y) {
                    assert_eq!(p, c.point(uv), "the same surface on the old domain");
                }
            }
        }
    }

    /// A NURBS generator is continued by its end pieces (a joint at each old end) and an
    /// extrusion's `v` widened: the same surface, bit for bit on the old domain.
    #[test]
    fn an_extended_nurbs_extrusion_is_the_same_surface() {
        let along = Vec3::new(1.0, -2.0, 0.5);
        let x = Extrusion::new(&bezier(), ext(0.0, 1.0), along, ext(-1.0, 2.0)).unwrap();
        let s = Procedural::new(x).unwrap();
        let (e, joints) = extended(&s, boxed(-0.5, -2.0, 1.5, 3.0));
        assert_eq!(joints, vec![(ParamAxis::U, 0.0), (ParamAxis::U, 1.0)]);
        let d = e.domain();
        assert_eq!(d.u, ParamDomain::Bounded(ext(-0.5, 1.5)));
        assert_eq!(d.v, ParamDomain::Bounded(ext(-2.0, 3.0)));
        for i in 0..=20 {
            for j in 0..=10 {
                let uv = Point2::new(-0.5 + 2.0 * f64::from(i) / 20.0, -2.0 + f64::from(j) / 2.0);
                let (p, q) = (e.point(uv), s.point(uv));
                if (0.0..=1.0).contains(&uv.x) {
                    assert_eq!(p, q, "bit for bit on the old domain at {uv:?}");
                } else {
                    assert!((p - q).length() <= 1e-12, "the end piece at {uv:?}");
                }
            }
        }
        // Only `v`: no joint.
        let (_, joints) = extended(&s, boxed(0.0, -3.0, 1.0, 2.0));
        assert!(joints.is_empty());
    }

    /// PF1158: a net records its period only along a direction where the definition's domain
    /// is periodic and the net, one period long there, closes: a revolution's turn (`u`), and a
    /// whole-turn conic generator's `v` (revolved) or `u` (extruded); part of a turn of the conic
    /// has no period there, and an extrusion's `v` none.
    #[test]
    fn a_net_has_its_definitions_period_where_it_closes() {
        let c = cone();
        assert_eq!(c.net().period(ParamAxis::U), Some(1.0));
        assert_eq!(c.net().period(ParamAxis::V), None);
        let f = Frame::new(
            Point3::new(4.0, 1.0, 2.0),
            Vec3::new(0.2, 1.0, 0.1),
            Vec3::X,
        )
        .unwrap();
        let circle = Curve::Circle(Circle::new(f, Length::from_mm(1.0), Sense::Reversed).unwrap());
        let whole = rev(&circle, ext(0.0, core::f64::consts::TAU));
        assert_eq!(whole.domain().v.period(), Some(1.0));
        assert_eq!(whole.net().period(ParamAxis::U), Some(1.0));
        assert_eq!(whole.net().period(ParamAxis::V), Some(1.0));
        let part = rev(&circle, ext(-FRAC_PI_2, core::f64::consts::PI));
        assert_eq!(part.net().period(ParamAxis::U), Some(1.0));
        assert_eq!(part.net().period(ParamAxis::V), None);
        let along = Vec3::new(0.5, 0.0, 4.0);
        let tube = |range| {
            Procedural::new(Extrusion::new(&circle, range, along, ext(0.0, 2.0)).unwrap()).unwrap()
        };
        let e = tube(ext(0.0, core::f64::consts::TAU));
        assert_eq!(e.net().period(ParamAxis::U), Some(1.0));
        assert_eq!(e.net().period(ParamAxis::V), None);
        let e = tube(ext(0.0, core::f64::consts::PI));
        assert_eq!(e.net().period(ParamAxis::U), None);
        // Past the cut the net reads its copy, the definition a turn back.
        let net_at =
            |uv: Point2| Point3::from_array(whole.net().point([uv.x, uv.y], ABOVE).unwrap());
        let (on, back) = (Point2::new(1.15, 0.3), Point2::new(0.15, 0.3));
        assert!(near(net_at(on), whole.point(back), 1e-12));
    }

    /// A conic generator goes out to whole quarter arcs (here a whole turn, so periodic), the
    /// same conic; more than a turn, or more than a revolution's period, is refused.
    #[test]
    fn an_extended_conic_revolution_keeps_its_conic() {
        let f = Frame::new(
            Point3::new(4.0, 1.0, 2.0),
            Vec3::new(0.2, 1.0, 0.1),
            Vec3::X,
        )
        .unwrap();
        let circle = Curve::Circle(Circle::new(f, Length::from_mm(1.0), Sense::Reversed).unwrap());
        let s = rev(&circle, ext(-FRAC_PI_2, core::f64::consts::PI));
        assert_eq!(s.domain().v, ParamDomain::Bounded(ext(-0.25, 0.5)));
        let (e, joints) = extended(&s, boxed(0.0, -0.25, 1.0, 0.7));
        assert!(joints.is_empty());
        assert_eq!(e.domain().v.period(), Some(1.0));
        let form = s.closed_form().unwrap();
        for i in 0..=16 {
            for j in 0..=24 {
                let uv = Point2::new(f64::from(i) / 16.0, -0.25 + 0.95 * f64::from(j) / 24.0);
                let want = form.eval(uv.x, uv.y, uv);
                assert!((e.point(uv) - want).length() <= 1e-13 * 8.0, "{uv:?}");
            }
        }
        let refused = |to: Extent2d, axis: ParamAxis| {
            let err = s.extended(to).unwrap_err();
            assert!(
                matches!(err, SurfaceError::OutsideDomain { axis: a, .. } if a == axis),
                "{err:?}"
            );
        };
        refused(boxed(0.0, -0.6, 1.0, 0.7), ParamAxis::V);
        refused(boxed(-0.1, 0.0, 1.0, 0.5), ParamAxis::U);
        assert!(s.extended(boxed(0.2, -0.25, 1.2, 0.5)).unwrap().is_none());
    }
}
