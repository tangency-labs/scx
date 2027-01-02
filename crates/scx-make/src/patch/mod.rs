// Written for solidcorex. Apache-2.0.
//! Patches bounded by given curves (research 75 MK11; the pin's `surface::boundary` and
//! `surface::n_sided`): the Coons patch of four curves, one face, and the n-sided patch of
//! three to 64, a sheet of n four-sided faces round a centre written with its shared sides
//! known, so nothing is stitched.
//!
//! **The curves.** Each [`PatchSide`] is a curve over an interval. The sides meet end to end
//! round one loop in the order given, each running either way: it is turned to run on from
//! the one before (the pin's rule). Every join must be within the document's zone, otherwise
//! [`PatchRefusal::Gap`] names it with its distance. Each side takes its exact NURBS form (a
//! line's degree 1, a circle's, an ellipse's or a hyperbola's rational quadratic arcs, a
//! parabola's quadratic Bezier, a NURBS curve restricted).
//!
//! **Made compatible exactly.** The forms are worked in homogeneous coordinates `(w P, w)` as
//! polynomial curves in four dimensions, so a rational side is blended as its numerator and
//! weight together (the rational Coons patch). Each is mapped affinely onto `[0, 1]`; a
//! rational side whose end weights are not 1 is put in standard form by the rational linear
//! change of parameter that makes them 1 (the same point set, its homogeneous points scaled
//! by the blossom of the denominator); its corner points are set to the corner, the middle
//! of the two ends that meet there (each moved at most half the join's gap). Opposite sides
//! are then made compatible by knot insertion and degree elevation
//! ([`CompatibleCurves`](scx_nurbs::CompatibleCurves)), nothing moved.
//!
//! **The Coons net.** With the bottom `b(u)` and top `t(u)` on one knot vector `U`, the left
//! `l(v)` and right `r(v)` on `V`, the patch `S = R_v + R_u - B` (the two ruled surfaces less
//! the bilinear map of the corners) is written straight onto `U x V`: a function linear in
//! `v` has the Greville abscissae `xi_j` as its B-spline coefficients, so
//! `S_ij = (1 - xi_j) b_i + xi_j t_i + (1 - eta_i) (l_j - L_j) + eta_i (r_j - R_j)`, where `L_j`
//! and `R_j` are the side's own ends blended by `xi_j`. Every row and column at the border is
//! the side itself: bit for bit along `v = 0` and `v = 1`, to one rounding along `u = 0` and
//! `u = 1`.
//!
//! **The n-sided patch, G1 inside.** Its faces are bicubically blended Coons patches
//! (`hermite`): each takes its four sides and the derivative across each. Round the centre
//! the spokes `e_j` are the first harmonic of the side middles (an affine regular n-gon, so
//! `e_(j-1) + e_(j+1) = 2 cos(2 pi / n) e_j`), each inner curve a quartic from its middle
//! that ends at the centre along `-e_j` with no curvature, and the two derivatives across
//! it sum to `beta(t) L'(t)` with `beta = -2 cos(2 pi / n) t`; the centre's twists close
//! that relation round the centre for every `n`. Each of the two is the mean of its own cubic,
//! from its patch's side of the middle, and what the other's cubic leaves it, so the patch does
//! not depend on which way round its sides are given. In homogeneous coordinates the sum is
//! `D+ + D- = beta L'` with the weights' terms the same multiple, which projects to the two
//! tangent planes being one along the curve: G1 by construction, where each side is smooth
//! at its middle.
//!
//! **Certified.** The distance between each given curve and the patch is bounded by
//! [`span_bound`](scx_surface::certificate::span_bound) between the corners (75 §13.18), every
//! rounding counted; it covers the corner moves too. Across the n-sided patch's inner sides
//! G0 holds by construction (one edge, both faces' sides the same homogeneous line) and the
//! angle of the normals is bounded over each piece of the side ([`Tangency`]), from the
//! Bernstein coefficients of the normals and their cross product where the piece is a whole
//! span of both patches, from a second-order Taylor form enclosed by intervals elsewhere:
//! proved within [`G1_ANGLE`] or reported
//! [`Tangency::Unproven`], never assumed.
//!
//! **G1 to the neighbours too** ([`n_sided_tangent`], research 80 `BL14b`). Given the surface each side
//! lies on ([`Neighbour`]: a plane or a cylinder), the derivative across each outer side is
//! made tangent to it: the bicubic blend takes the side's derivative at its corners (the
//! next side's, tangent there where the sides meet at the neighbours' common edge) and the
//! middle's lead (the inner curve's first derivative) and twist, which are projected onto the
//! neighbour's tangent directions: for a plane, `(D - D_w P) . n = 0`, linear and the same
//! at every point of it, so the cubic between valid ends stays valid; for a cylinder, the
//! axis with weight 0, tangent at every point of it. The inner sides stay G1 for any lead
//! and twist. The angle between each outer side's normals and the neighbour's closed-form
//! normal is bounded from Bernstein coefficients ([`OuterJoin`]), every piece a whole span.
//!
//! **At a cusp** (row `PF7557`), where two sides on two planes run into a corner along one line
//! (a sharp edge that fades out into a blend's corner), the patch between them is narrow, and
//! projected square to the planes its two inner curves can be drawn over that line, and the patch
//! can fold. The corner is made otherwise where a square lead puts its curve's second control point
//! past the sharp edge's bisector plane, and every curve led anew is proved to go forward to the
//! centre; both are read from the sides before anything is built. At such a corner a middle's lead
//! and twist are projected along the planes' bisector where square would lead them in to the edge,
//! the twist into the narrow patch is the bilinear one of its corners, and that patch takes three
//! quarters of its own cubic across both inner sides, not half. A side with a cusp at each end keeps
//! the square projection and the half share, and gets the bilinear twists. Every other corner is
//! made as one without a cusp. This is no proof that a patch does not fold: it cured the folds of
//! the corners looked at (research 88, `PF7557`), and the Full check is what finds one. The shape
//! jumps where a corner passes from one law to the other.

mod across;
mod bicubic;
mod coons;
mod curvature;
mod dome;
mod folds;
mod gordon;
mod hermite;
mod iso;
mod join;
mod matched;
mod monotone;
mod n_sided;
mod on_curved;
mod pace;
mod ring;
mod rolling;
mod weighted;

impl scx_brep::Located for PatchError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Make(c0) => c0.loci(),
            Self::Refused(..)
            | Self::Unsupported(..)
            | Self::Compatible(..)
            | Self::Surface(..)
            | Self::Fit(..)
            | Self::Certificate(..)
            | Self::Exhausted(..)
            | Self::Stopped
            | Self::Defect { .. } => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests;

use core::fmt;
use std::sync::Arc;

use scx_brep::{Document, EdgeId, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Exhausted, Halted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::coons::{CoonsError, surface_of_net};
use scx_nurbs_surface::fit::SurfaceFitError;
use scx_nurbs_surface::{NurbsSurface, NurbsSurfaceError};
use scx_surface::SurfaceError;
use scx_surface::certificate::{Node, SpanBound, SpanCertificate, span_bound};

use crate::error::MakeError;
use crate::nurbs_form::{
    FormFault, ellipse_form, exact_form, held_piece, skin_form, without_end_slivers,
};

pub use join::G1_ANGLE;

/// The surface an n-sided patch's side lies on, for [`n_sided_tangent`]: the patch is made
/// tangent to it along the side.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Neighbour {
    /// The plane with this normal (any length but zero; the sign is not used).
    Plane {
        /// The normal.
        normal: Vec3,
    },
    /// The cylinder of this axis (the line through `origin` along `axis`, any length but
    /// zero); its radius is the side's distance from it.
    Cylinder {
        /// A point of the axis.
        origin: Point3,
        /// The axis direction.
        axis: Vec3,
    },
    /// The surface swept by moving the side along `axis` (any length but zero): the side is
    /// its profile and lies in a plane square to `axis`, as a round's section between two
    /// planes does along a straight edge (research 80 `BL14c`). Its normal at a point of the
    /// side is `axis x T`, `T` the side's tangent there; a [`Neighbour::Cylinder`] is the
    /// sweep of a circle.
    Sweep {
        /// The direction of the sweep.
        axis: Vec3,
    },
    /// The cone (a cylinder where `slope` is zero) of the unit `axis` through `origin`, of
    /// radius `radius + slope h` at `h` along the axis from `origin`: a face's surface, which
    /// the side lies on and may run on any way (a setback's spring beside a curved face, the
    /// pin's `FaceKind::Cone` and `FaceKind::Cylinder`, #2343). Its outward normal at a point
    /// `Y` from `origin` is half the gradient of
    /// `|Y - (Y . a) a|^2 - (radius + slope (Y . a))^2`,
    /// `Y - ((1 + slope^2) (Y . a) + slope radius) a`, polynomial in the point. The side's
    /// cross derivative is taken into the tangent plane at each point (unlike
    /// [`Neighbour::Cylinder`]'s, along the axis only).
    Cone {
        /// A point of the axis.
        origin: Point3,
        /// The axis, a unit vector (as a frame's z).
        axis: Vec3,
        /// The radius at `origin`.
        radius: f64,
        /// The change of radius per unit along the axis.
        slope: f64,
    },
    /// The sphere about `centre`: its outward normal at a point is the point less the centre.
    /// The side lies on it and may run on any way (a setback's spring beside a sphere, #2343).
    Sphere {
        /// The centre.
        centre: Point3,
    },
    /// The normals of a ball rolling along the side (row `PF6552`): at the side's parameter `t`
    /// in `[0, 1]` the outward normal is the side's point less the cubic Bezier `centre` at
    /// `t`, polynomial along the side whatever the centre's path. The side may run along the
    /// round as well as across it. It is a round's own normal only as nearly as the caller has
    /// proved the cubic to be its ball's centre.
    ///
    /// The side's point is the given curve's, `t` its interval's fraction as given: the patch is
    /// proved against that field, whatever its own boundary is off the curve by. A side and its
    /// centre both turned round are the same side. The two must run by one parameter: a side that
    /// is not one Bezier piece, or whose end weights differ, is refused
    /// ([`PatchUnsupported::BallSide`]).
    Ball {
        /// The centre's cubic Bezier control points.
        centre: [Point3; 4],
    },
}

/// The point halfway between two.
fn midway(a: Point3, b: Point3) -> Point3 {
    a + (b - a) * 0.5
}

impl Neighbour {
    /// The neighbour along the lower and the upper half of its side, each half's parameter
    /// `[0, 1]` again: a ball's centre path cut at its middle (de Casteljau), every other kind
    /// as it is.
    pub(super) fn halves(&self) -> [Self; 2] {
        let Self::Ball {
            centre: [a, b, c, d],
        } = *self
        else {
            return [*self; 2];
        };
        let (ab, bc, cd) = (midway(a, b), midway(b, c), midway(c, d));
        let (abc, bcd) = (midway(ab, bc), midway(bc, cd));
        let m = midway(abc, bcd);
        [
            Self::Ball {
                centre: [a, ab, abc, m],
            },
            Self::Ball {
                centre: [m, bcd, cd, d],
            },
        ]
    }

    /// The neighbour as seen along its side the other way: a [`Neighbour::Ball`]'s centre path
    /// turned round, any other as it is.
    pub(super) fn reversed(&self) -> Self {
        match *self {
            Self::Ball {
                centre: [a, b, c, d],
            } => Self::Ball {
                centre: [d, c, b, a],
            },
            other => other,
        }
    }

    /// The outward normal, not of unit length, at the side's point `p` of parameter `t`:
    /// [`Self::surface_normal`], or from a [`Neighbour::Ball`]'s centre there.
    pub(super) fn normal_on_side(&self, p: Point3, t: f64) -> Option<Vec3> {
        match self {
            Self::Ball { centre } => Some(p - on_curved::centre_at(centre, t).0),
            _ => self.surface_normal(p),
        }
    }

    /// The neighbour's normal curvature (1/mm) in the direction across the side, square to
    /// it in the tangent plane, the same at every point of the side: zero for a plane, a
    /// cylinder and a sweep. A plane has none; a cylinder's and a sweep's direction across
    /// their side is the axis (the side lies square to it), a ruling, along which the normal
    /// does not turn. `None` for a [`Neighbour::Cone`], a [`Neighbour::Sphere`] or a [`Neighbour::Ball`], whose side
    /// runs any way on them: no G2 patch is made against them
    /// ([`PatchUnsupported::CurvedNeighbour`]).
    #[must_use]
    pub const fn cross_curvature(&self) -> Option<f64> {
        match self {
            Self::Plane { .. } | Self::Cylinder { .. } | Self::Sweep { .. } => Some(0.0),
            Self::Cone { .. } | Self::Sphere { .. } | Self::Ball { .. } => None,
        }
    }

    /// The outward normal, not of unit length, at the point `p` of a [`Neighbour::Cone`] or a
    /// [`Neighbour::Sphere`] (each one's docs); `None` for the other kinds (a
    /// [`Neighbour::Ball`]'s is read by the side's parameter too).
    #[must_use]
    pub fn surface_normal(&self, p: Point3) -> Option<Vec3> {
        match *self {
            Self::Cone {
                origin,
                axis,
                radius,
                slope,
            } => {
                let y = p - origin;
                let h = y.dot(axis);
                Some(y - axis * ((1.0 + slope * slope) * h + slope * radius))
            }
            Self::Sphere { centre } => Some(p - centre),
            Self::Plane { .. } | Self::Cylinder { .. } | Self::Sweep { .. } | Self::Ball { .. } => {
                None
            }
        }
    }
}

/// An outer side of an n-sided patch made tangent to its [`Neighbour`]: the two edges it is
/// and their faces.
#[derive(Debug, Clone, PartialEq)]
pub struct OuterJoin {
    /// The edges, from the side's start to its middle and from its middle on (as the side
    /// runs in the patch's loop).
    pub edges: [EdgeId; 2],
    /// The faces of those edges.
    pub faces: [FaceId; 2],
    /// The angle between the faces' normals and the neighbour's along both edges.
    pub tangency: Tangency,
    /// Whether the faces' normals face against the neighbour's outward normal (a cylinder's
    /// away from its axis; a plane's as given), measured at the side's middle.
    pub flipped: bool,
}

/// An n-sided patch made tangent to its neighbours ([`n_sided_tangent`]).
#[derive(Debug, Clone, PartialEq)]
pub struct TangentFaces {
    /// The patch, its certificates and inner joins, as [`n_sided`] gives.
    pub fill: NSidedFaces,
    /// For each side in the order given, its tangency to its neighbour.
    pub outer: Vec<OuterJoin>,
}

impl TangentFaces {
    /// Whether every side, inner and outer, is proved within [`G1_ANGLE`].
    #[must_use]
    pub fn is_g1(&self) -> bool {
        let within = |t: &Tangency| matches!(t, Tangency::Within { .. });
        self.fill.joins.iter().all(|j| within(&j.tangency))
            && self.outer.iter().all(|j| within(&j.tangency))
    }
}

/// How far the normal curvatures on the two sides of an edge differ in the direction across
/// it ([`n_sided_curvature`]): the curvature jump that G2 would make zero.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum CurvatureJump {
    /// Bounded: at every point of the edge the two normal curvatures across it differ by at
    /// most `jump` (1/mm), every rounding counted.
    Within {
        /// The bound (1/mm).
        jump: f64,
        /// The largest jump measured at the pieces' middles (1/mm), a measurement.
        sampled: f64,
    },
    /// No bound: a piece's enclosure stayed unbounded (a normal or a weight not proved away
    /// from zero) within its limit of halving.
    Unbounded {
        /// The largest jump measured at the pieces' middles (1/mm), a measurement.
        sampled: f64,
    },
}

impl CurvatureJump {
    /// The bound, where there is one.
    #[must_use]
    pub const fn bound(&self) -> Option<f64> {
        match self {
            Self::Within { jump, .. } => Some(*jump),
            Self::Unbounded { .. } => None,
        }
    }

    /// The largest jump measured.
    #[must_use]
    pub const fn sampled(&self) -> f64 {
        match self {
            Self::Within { sampled, .. } | Self::Unbounded { sampled } => *sampled,
        }
    }
}

/// An n-sided patch made tangent to its neighbours with the curvature jump across every
/// side bounded ([`n_sided_curvature`]). Nothing here makes it G2: the jumps are measured
/// and bounded, never assumed zero.
#[derive(Debug, Clone, PartialEq)]
pub struct CurvedFaces {
    /// The patch and its tangency certificates, as [`n_sided_tangent`] gives.
    pub tangent: TangentFaces,
    /// For each side in the order given, the jump to its neighbour's normal curvature.
    pub outer: Vec<CurvatureJump>,
    /// For each inner side (as [`NSidedFaces::joins`]), the jump between its two faces.
    pub inner: Vec<CurvatureJump>,
}

impl CurvedFaces {
    /// The largest bound over every side, outer and inner; `None` where any side has none.
    #[must_use]
    pub fn jump(&self) -> Option<f64> {
        self.outer
            .iter()
            .chain(&self.inner)
            .try_fold(0.0_f64, |m, j| j.bound().map(|b| m.max(b)))
    }
}

/// The fewest sides of an n-sided patch.
pub const MIN_SIDES: usize = 3;
/// The most sides of an n-sided patch (the pin's limit).
pub const MAX_SIDES: usize = 64;

/// A curve and the interval of it that is one side of a patch.
#[derive(Debug, Clone, PartialEq)]
pub struct PatchSide {
    /// The curve.
    pub curve: Curve,
    /// The interval of its parameter.
    pub interval: Extent1d,
}

impl PatchSide {
    /// The side along `curve` over `interval`.
    #[must_use]
    pub const fn new(curve: Curve, interval: Extent1d) -> Self {
        Self { curve, interval }
    }
}

/// A Coons patch's face and how far each given curve is from it.
#[derive(Debug, Clone, PartialEq)]
pub struct CoonsFaces {
    /// The face.
    pub face: FaceId,
    /// For each side in the order given, the proved bound of the distance between the curve
    /// and the patch's side.
    pub sides: [SpanBound; 4],
}

/// The tangent planes of two faces across their shared edge.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Tangency {
    /// Proved: at every point of the edge the two faces' normals are at most `angle`
    /// (radians) apart, `angle <= G1_ANGLE`.
    Within {
        /// The proved bound.
        angle: f64,
    },
    /// Not proved within [`G1_ANGLE`]: the enclosures stayed wider than it within their
    /// limit, the normals are apart by more at a sampled point, or a sampled point has no
    /// normal on one side. `sampled` is the largest
    /// angle measured between the two normals at the pieces' middles (a measurement, not a
    /// bound).
    Unproven {
        /// The largest measured angle (radians).
        sampled: f64,
    },
}

/// An inner side of an n-sided patch: the edge two faces share.
#[derive(Debug, Clone, PartialEq)]
pub struct InnerJoin {
    /// The edge, from a side's middle to the centre.
    pub edge: EdgeId,
    /// The two faces, the one whose `u = 0` side it is first.
    pub faces: [FaceId; 2],
    /// Their tangent planes across it.
    pub tangency: Tangency,
}

/// An n-sided patch's faces, certificates and inner joins.
#[derive(Debug, Clone, PartialEq)]
pub struct NSidedFaces {
    /// One face per side: face `i` runs from side `i`'s middle to side `i + 1`'s.
    pub faces: Vec<FaceId>,
    /// For each side in the order given, the proved bound of the distance between the curve
    /// and the two faces' sides it is.
    pub sides: Vec<SpanBound>,
    /// The inner sides, `joins[i]` from side `i`'s middle to the centre.
    pub joins: Vec<InnerJoin>,
}

/// Which input is wrong.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PatchRefusal {
    /// Side `join`'s end and the next side's start (the last's, the first's) are further
    /// apart than the zone, whichever way the next runs.
    Gap {
        /// The side before the join.
        join: usize,
        /// The least distance between the ends.
        gap: Length,
    },
    /// A side's interval is not finite, or not inside its NURBS curve's domain.
    Interval(usize),
    /// A side's two ends are within the zone of each other.
    Closed(usize),
    /// A ring round a tube ([`tube`]) whose ends are further apart than the zone.
    Open(usize),
    /// An n-sided patch of fewer than [`MIN_SIDES`] or more than [`MAX_SIDES`] sides.
    Count {
        /// The number given.
        given: usize,
    },
    /// A Gordon network with a family of no curve or more than [`MAX_CURVES`], of one curve
    /// where the other has fewer than [`MIN_CURVES`], or held against faces with a family of
    /// one curve not held, or held both ways.
    Curves {
        /// The number of u-curves given.
        us: usize,
        /// The number of v-curves given.
        vs: usize,
    },
    /// A u-curve and a v-curve of a Gordon network do not cross exactly once within the zone.
    Crossings {
        /// The u-curve.
        u: usize,
        /// The v-curve.
        v: usize,
        /// How many crossings were found.
        count: usize,
    },
    /// A u-curve and a v-curve of a Gordon network run within the zone of each other along
    /// more than a point: the crossing search passed its limit.
    Touching {
        /// The u-curve.
        u: usize,
        /// The v-curve.
        v: usize,
    },
    /// A Gordon curve's crossings are not in the order of the other family, either way (the
    /// u-curves counted first, then the v-curves).
    Order(usize),
    /// A Gordon family of one curve crosses the other family's curves at the end of some and
    /// partway along others, so they cannot be lined up through it (the pin's
    /// `CrossEndAndPartway`).
    CrossEndAndPartway,
    /// A Gordon family of one curve crosses the other family's curves at the start of one and
    /// the end of another, so they cannot be lined up through it (the pin's
    /// `CrossOppositeEnds`, #24164).
    CrossOppositeEnds {
        /// The one curve (the u-curves counted first, then the v-curves).
        curve: usize,
    },
    /// A curve across a network's one held curve does not start on it (the pin's
    /// `MustStartOn`): each curve across a family of one curve runs from it.
    MustStartOn {
        /// The curve across (the u-curves counted first, then the v-curves).
        v: usize,
        /// The held curve.
        u: usize,
    },
    /// A network with more than one curve collapsed to a point, or one in each family (the
    /// pin's `PointMisplaced`): a point is one side of a three-sided patch.
    PointMisplaced,
    /// A curve of a network collapsed to a point that is not the first or last of its family
    /// (the pin's `PointInside`): the curve.
    PointInside(usize),
    /// A held curve of a network collapsed to a point (the pin's `PointConditioned`): a point
    /// has no edge to hold against.
    PointHeld(usize),
    /// [`n_sided_tangent`] given a different number of neighbours than sides.
    Neighbours {
        /// The sides.
        sides: usize,
        /// The neighbours.
        given: usize,
    },
    /// A neighbour's normal or axis is zero or not finite, or its origin not finite.
    Neighbour(usize),
    /// A curve held against a face names no edge, an edge not of the body, or one with no
    /// curve.
    NotEdge {
        /// The curve.
        curve: usize,
    },
    /// A curve held against a face runs along an edge that does not bound exactly one face
    /// (the pin's "G1 and G2 need an open edge").
    NotOpen {
        /// The curve.
        curve: usize,
    },
    /// A held curve's face has no normal at a point of it, or the curve runs along the normal
    /// there (the pin's `end_frame`).
    OffFace {
        /// The curve.
        curve: usize,
    },
    /// Which side of a knot of its surface a face beside a held curve or a filled side lies on is
    /// not determined, and the surface is another past it: the edge's pcurve stands still there,
    /// its numbers are past exact arithmetic, or a crease crosses the edge there and what goes on
    /// from the face comes from both of its sides, or from neither.
    NoSide {
        /// The curve, or the side.
        curve: usize,
    },
    /// The tangent across a held curve would turn back over its face (the pin's `scale`), or
    /// a cross curve of a network turns back over the face of the held curve it meets (the
    /// pin's "turns back over the face"; the cross curve).
    TurnsBack {
        /// The curve.
        curve: usize,
    },
    /// A cross curve of a network does not leave the face of the held curve it meets tangent
    /// to it, within 0.0175 rad (the pin's "must leave the face tangent to it").
    CrossNotTangent {
        /// The cross curve.
        curve: usize,
    },
    /// A cross curve of a network meets a G2 held curve with a normal curvature not within 2%
    /// of the face's (or of `1 / size`) (the pin's "must follow the face's curvature").
    CrossCurvature {
        /// The cross curve.
        curve: usize,
    },
    /// Where held curves of both families meet, their faces have no common tangent plane:
    /// their normals are more than 0.0175 rad apart (the pin's `CreasedCorner`, #23840), so no
    /// surface is tangent to both.
    CreasedCorner {
        /// The held u-curve.
        u: usize,
        /// The held v-curve.
        v: usize,
        /// The angle between the two tangent planes, in degrees.
        degrees: f64,
    },
    /// A held curve's tangent strength is not a number from
    /// [`MIN_STRENGTH`](across::MIN_STRENGTH) to [`MAX_STRENGTH`](across::MAX_STRENGTH) (the
    /// pin's `StrengthOutOfRange`).
    StrengthOutOfRange {
        /// The held curve.
        curve: usize,
        /// The strength given.
        strength: f64,
    },
    /// A tangent strength would fold the surface. One above 1: its normal vanishes (to the
    /// field's fitting tolerance) where the surface at strength 1 is shown regular (the pin's
    /// `StrengthFolds`, #24168; `folds`). On a loft also any other, where the full check would
    /// name the surface as folded; where none was given, no shortened one was found that fits.
    StrengthFolds {
        /// The held curve whose strength makes the fold: the checked one nearest it.
        curve: usize,
        /// The strength given, 1 where none was.
        strength: f64,
        /// The largest strength found to fit there: above 1 an estimate, the other strengths
        /// above 1 brought toward 1 in the same proportion; else found by building the surface
        /// at it ([`STRENGTH_STEP`](across::STRENGTH_STEP)), and where none fits beside the other
        /// curve's tangent, with that one brought down to it too. 0 where none was found.
        largest: f64,
    },
    /// The surface through a network's curves turns back on itself (#4531): beside this place its
    /// normals are more than a right angle apart. Every curve is met; it is the sheet between them
    /// that folds. Not every sheet that runs through itself is found, and a smooth bend that isn't
    /// told from a turn within 1/4096 of a patch may be refused too (module docs of `gordon`, "It runs
    /// on").
    SurfaceTurnsBack {
        /// The surface's parameters there.
        uv: [f64; 2],
    },
    /// The surface through a network's curves runs through itself (#4531) without turning back: one
    /// part of it is proved to stand out of another on both sides. Every curve is met. Not every such
    /// surface is found (module docs of `gordon`, "It runs on").
    SurfaceCrossesItself {
        /// The surface's parameters about where the two parts meet, one place on each.
        at: [[f64; 2]; 2],
        /// By how much at least, in mm.
        by: f64,
    },
    /// No Gordon surface was proved within the zone of every curve, the refit at its most
    /// points included: the largest bound reached. Or a held loft whose curves were brought to
    /// one weight isn't proved within the zone of a curve as it was given: that curve's bound.
    PastTolerance {
        /// The bound.
        bound: SpanBound,
    },
    /// A curve of [`coons_bicubic`] is not on its family's domain (the bottom's for the top
    /// and the derivatives across the bottom and the top, the left's for the others).
    Domain(CoonsCurve),
    /// A derivative across, given [`Corners::Checked`], is further than
    /// [`CORNER_TOLERANCE`] at its end `end` (0 the start) from the side's derivative there.
    CornerDerivative {
        /// The derivative across.
        curve: CoonsCurve,
        /// Its end.
        end: usize,
        /// The distance between the two derivatives.
        gap: f64,
    },
    /// The two twists at a corner of [`coons_bicubic`], given [`Corners::Checked`], are
    /// further apart than [`TWIST_TOLERANCE`] (the corners `(u0, v0)`, `(u1, v0)`, `(u0, v1)`,
    /// `(u1, v1)` counted 0 to 3).
    Twist {
        /// The corner.
        corner: usize,
        /// The distance between the twists.
        gap: f64,
    },
    /// The side of [`cross_derivative`] has no derivative at an end (0 the start), or runs
    /// along the normal given there, so it has no direction across.
    NoTangent {
        /// The end.
        end: usize,
    },
    /// A derivative across given to [`fit_cross_ends`] has a zero end vector or second
    /// point at an end (0 the start), or its moved point there is zero.
    ZeroAcross {
        /// The end.
        end: usize,
    },
    /// The knot [`fit_cross_ends`] would insert near an end (0 the start) falls outside its
    /// end span.
    EndKnot {
        /// The end.
        end: usize,
    },
    /// The angle given to [`fit_cross_ends`] is not in `(0, pi]`.
    AcrossAngle,
    /// A tolerance given to [`fill_matched`] is not a positive number, or a station asks G2
    /// with no curvature tolerance given.
    MatchSpec,
    /// More than [`MAX_FILL_POINTS`] points given to [`fill_matched`], or one not finite.
    MatchPoints {
        /// How many.
        given: usize,
    },
    /// A point given to [`fill_matched`] (its index) is not over the inside of the loop: its
    /// projection onto the fill's plane is outside the loop's.
    PointOutside(usize),
    /// The crowned [`iso_fill`] no longer passes within the tolerance of its points: the
    /// farthest (the pin's "the crowned fill does not meet the guide tolerance").
    CrownMissesPoints {
        /// The farthest point's distance from the crowned fill.
        points: f64,
    },
}

/// What this build does not make.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PatchUnsupported {
    /// The blended weights of a rational patch are not all positive.
    Weights,
    /// An n-sided patch's centre (the mean of the sides' middles) is within the zone of a
    /// side's middle.
    Centre,
    /// An n-sided patch's centre has no tangent plane: the first harmonic of the sides'
    /// middles about it spans less than a plane (the middles on a line through it, within the
    /// zone).
    CentrePlane,
    /// A side's middle lead, projected onto its neighbour's tangent directions, is within
    /// the zone's share of nothing: the line from the middle to the centre runs along the
    /// neighbour's normal (a cylinder's, square to its axis).
    Lead(usize),
    /// A G2 patch asked against a [`Neighbour::Cone`] or a [`Neighbour::Sphere`] (the side
    /// given): the pin fills beside a curved face only G1 (#2343, `fill_hole_with`), and
    /// these neighbours carry no cross curvature here.
    CurvedNeighbour(usize),
    /// A side beside a [`Neighbour::Cone`] or a [`Neighbour::Sphere`] whose halves are not each
    /// one polynomial piece of degree at most 9, or where the neighbour's normal or the side's
    /// tangent vanishes at a half's end: the derivative across it is built exactly tangent
    /// over one piece (the side given).
    CurvedSide(usize),
    /// A side beside a [`Neighbour::Ball`] that is not one Bezier piece with equal end weights:
    /// the ball's centre is not read at such a side's parameter (the side given).
    BallSide(usize),
    /// A side beside a [`Neighbour::Cone`] not shown to keep off its apex and its other
    /// nappe: a control point of the side where the cone's radius, `radius + slope h`, is not
    /// positive (the side given). The cone has no normal at its apex, so no patch is tangent
    /// to it there.
    ConeApex(usize),
    /// A curve held G3 against a face: the pin holds G1 and G2 only.
    AcrossOrder,
    /// The derivatives across a held curve do not fit within `1e-4` of their size in 512
    /// spans (the pin's `fit_direction`).
    AcrossFit {
        /// The curve.
        curve: usize,
    },
    /// The curves of a held loft that go into it as they are written, one with a kink in its weight
    /// (an arc of more pieces than one), have different weights of too high a degree together to be
    /// brought to one: built as they are, the surface could have a crease where the kink is. Their
    /// one weight is the product of the different ones, the derivatives across are cubics times
    /// that product, and the degree is at most 31 ([`scx_nurbs::MAX_DEGREE`]). Curves that are
    /// refitted to run by their lengths have no weights, so only two curves that keep pace as they
    /// are written, of degrees 29 and up together, can come to this.
    HeldWeights {
        /// The curve whose weight is one too many.
        curve: usize,
    },
    /// A held loft with a curve of more pieces than one would have a crease of more than a degree
    /// where the pieces meet: a curve runs on there at another speed than it came, and another
    /// curve doesn't. A curve that changes its speed is refitted to run by its length, so this
    /// guards the curves that are kept as they are written.
    HeldSpeed {
        /// Where along the curves, from 0 to 1.
        at: f64,
    },
    /// Held curves of both families, where one is held G2 (the pin's `CurvatureBothWays`:
    /// the corners of G2 on both are not built).
    CurvatureBothWays,
    /// With held curves of both families, the weighted residuals do not fit within the
    /// tolerances in 512 more breaks a direction (the pin's `CornerNotFitted`): the corner
    /// nearest the worst misfit.
    CornerFit {
        /// The held u-curve there.
        u: usize,
        /// The held v-curve there.
        v: usize,
    },
    /// A tangent strength above 1 that the fold check could not decide: the surface is not
    /// shown regular there nor shown to fold while strength 1 is shown regular, the check's
    /// work ran out, or the surface's degree is too high for the check to read (above 32, above 16
    /// with weights) (the pin's `StrengthNotProved`, #24168).
    StrengthNotProved {
        /// The held curve.
        curve: usize,
        /// The strength given.
        strength: f64,
        /// The largest strength shown to fit where the check could decide (an estimate); 1
        /// where it could not.
        largest: f64,
    },
    /// A curve of [`coons_bicubic`] is rational (the pin's too: a derivative across a
    /// rational side is not the homogeneous derivative the blend needs).
    Rational(CoonsCurve),
    /// The curve given to [`cross_derivative`] or [`fit_cross_ends`] is rational.
    RationalAcross,
    /// The side given to [`cross_derivative`] is only continuous at an inner knot: its
    /// derivative, so the derivative across, jumps there.
    Kinked,
    /// A loop given to [`fill_matched`] bounds no height field over its plane: it runs along
    /// the plane's normal, folds back or crosses itself seen along it, or encloses no area.
    NotHeightField,
    /// A face beside a loop given to [`fill_matched`] stands along the plane's normal: no
    /// height field is tangent to it.
    StandsAlong,
    /// No grid of [`fill_matched`] up to [`MAX_MATCHED_SPANS`] spans meets the tolerances:
    /// the closest one's distance from the loop, normal angle (radians) and curvature miss
    /// (1/mm) at its stations.
    MatchShort {
        /// The distance from the loop.
        deviation: f64,
        /// The largest normal angle to a neighbour.
        angle: f64,
        /// The largest curvature miss.
        curvature: f64,
    },
    /// No grid of [`dome_loop`] follows a loop with a corner that points inward without its control
    /// net turning back on itself, not even with the slower rise such a corner needs. A lower crown,
    /// or a corner that points in less, may do.
    InwardCorner {
        /// The widest angle the loop opens to inside (radians, past pi).
        angle: f64,
        /// The closest dome's distance from the loop, or from its own shape inside where that is
        /// what turns it away; within the tolerance where its net folds.
        deviation: f64,
    },
    /// The closest grid of [`fill_matched`] met the loop's tolerances but passed no closer
    /// than `deviation` to its points (along the plane's normal).
    PointsOff {
        /// The largest distance from a point.
        deviation: f64,
    },
    /// No space of [`iso_fill`] up to [`MAX_ISO_SPANS`] spans each way meets the angle
    /// tolerance at its held stations, passes within the tolerance of its points and does
    /// not fold (the pin's general fill's refusal): the finest one's angle beyond the edges'
    /// own lean (radians), its farthest point, and whether it folds.
    IsoShort {
        /// The largest angle beyond the edges' lean at a held station.
        angle: f64,
        /// The farthest point.
        points: f64,
        /// Whether the patch folds.
        folded: bool,
    },
    /// A ring of [`iso_fill`] has a corner between two faces of one tangent plane that stand up
    /// from the opening, their common way into the fill more than 45 degrees off the chord to
    /// the ring's inner corner (a tube's wavy end): held to both, its cap would start with the
    /// walls' own curvature and rise far off its rim.
    IsoRimCorner {
        /// How far (radians) the rim turns there.
        turn: f64,
    },
    /// A point of a sample of [`iso_fill`]'s ring (9 by 9 a patch) stands past the heights of
    /// the rim's control points by more than its tolerance and than its angle tolerance over
    /// the rim's size, though no face across and no point pulls it there. Read on the fill
    /// before a crown is put on it. Not a certificate: a ring that passes may still stray
    /// between the sample's points.
    IsoStrays {
        /// How far past the rim's heights, along the rim's area vector, the farthest of them.
        past: f64,
    },
    /// A solve of [`iso_fill`]'s inside met a pivot not positive and finite, or gave a result not
    /// finite, or a rim gives equations near that: through points, a side of several edges beside a
    /// crease the rim turns out of its plane by. It doesn't say why, nor that no fill exists.
    IsoSingular,
    /// A loop [`iso_fill`] has no layout for: fewer than three corners not in four pieces
    /// (the pin's ring takes four); the sides given and the corners among them.
    IsoLayout {
        /// The sides given.
        sides: usize,
        /// The vertices where the loop turns by more than the corner turn.
        corners: usize,
    },
    /// A crown asked of an [`iso_fill`] whose patches have no control point clear of the
    /// rows its conditions hold (the pin's "a crown on a fill with no room inside its held
    /// rows"), or of a [`fill_matched`] height field whose net, refined to its finest, has
    /// none clear of the loop (the pin's "crowning a patch whose loop leaves no room inside
    /// it").
    CrownRoom,
    /// A crowned [`fill_matched`] height field moved a sample of its loop (the pin's
    /// "crowning a patch whose loop the fill cannot keep clear").
    CrownLoop {
        /// The farthest a loop sample moved.
        drift: f64,
    },
    /// An [`iso_fill`] patch creases across a knot: the one-sided tangents of an iso line
    /// turn there by more than half a degree and the normals by more than one (test 4 of the
    /// surface check, [`scx_surface::crease`]). The pin's stitch refuses the same sheet in its
    /// check ("a G1 or C0 discontinuity across a knot value", 303f928276): a crown moving the
    /// control points either side of a joint of a side of several edges apart, or a side's own
    /// C0 knot (a rational arc's double knot) a crown or the solve leaves creased.
    Creased {
        /// The direction whose knot it is.
        axis: ParamAxis,
        /// The knot.
        knot: f64,
    },
}

/// Why no patch was made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum PatchError {
    /// The input is wrong.
    Refused(PatchRefusal),
    /// The input is valid but this build does not make it.
    Unsupported(PatchUnsupported),
    /// The forms could not be made compatible, or put in standard form, exactly.
    Compatible(NurbsError),
    /// The constructor's own fault: the net was refused as a surface.
    Surface(NurbsSurfaceError),
    /// The constructor's own fault: a fit through the crossings failed.
    Fit(SurfaceFitError),
    /// A certificate's own error.
    Certificate(SurfaceError),
    /// The budget ran out.
    Exhausted(Exhausted),
    /// The stop was set.
    Stopped,
    /// The face's or the finished body's constructor refused.
    Make(MakeError),
    /// The constructor's own fault.
    Defect {
        /// Where.
        why: &'static str,
    },
}

impl PatchError {
    /// The kind.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Refused(_) => ErrorKind::Refused,
            Self::Unsupported(_) => ErrorKind::Unsupported,
            Self::Compatible(e) => e.kind(),
            Self::Certificate(e) => e.kind(),
            Self::Exhausted(e) => e.kind(),
            Self::Stopped => ErrorKind::Cancelled,
            Self::Make(e) => e.kind(),
            Self::Surface(_) | Self::Fit(_) | Self::Defect { .. } => ErrorKind::Defect,
        }
    }

    /// This error of [`coons`], whose sides are numbered round its loop, with each side `k`
    /// named `side(k)`: for a caller that placed the sides itself. A [`PatchRefusal::Gap`]'s
    /// join lies between two sides and is left as it is.
    #[must_use]
    pub fn with_sides(self, side: impl Fn(usize) -> usize) -> Self {
        use PatchRefusal as R;
        let r = match self {
            Self::Refused(r) => r,
            // these number no side of a loop of four
            e @ (Self::Unsupported(_)
            | Self::Compatible(_)
            | Self::Surface(_)
            | Self::Fit(_)
            | Self::Certificate(_)
            | Self::Exhausted(_)
            | Self::Stopped
            | Self::Make(_)
            | Self::Defect { .. }) => return e,
        };
        Self::Refused(match r {
            R::Interval(k) => R::Interval(side(k)),
            R::Closed(k) => R::Closed(side(k)),
            // Listed one by one, so that a new refusal with a number is looked at here: these
            // name no side, or `coons` does not raise them.
            r @ (R::Gap { .. }
            | R::Open(_)
            | R::Count { .. }
            | R::Curves { .. }
            | R::Crossings { .. }
            | R::Touching { .. }
            | R::Order(_)
            | R::CrossEndAndPartway
            | R::CrossOppositeEnds { .. }
            | R::MustStartOn { .. }
            | R::PointMisplaced
            | R::PointInside(_)
            | R::PointHeld(_)
            | R::Neighbours { .. }
            | R::Neighbour(_)
            | R::NotEdge { .. }
            | R::NotOpen { .. }
            | R::OffFace { .. }
            | R::NoSide { .. }
            | R::TurnsBack { .. }
            | R::CrossNotTangent { .. }
            | R::CrossCurvature { .. }
            | R::CreasedCorner { .. }
            | R::StrengthOutOfRange { .. }
            | R::StrengthFolds { .. }
            | R::SurfaceTurnsBack { .. }
            | R::SurfaceCrossesItself { .. }
            | R::PastTolerance { .. }
            | R::Domain(_)
            | R::CornerDerivative { .. }
            | R::Twist { .. }
            | R::NoTangent { .. }
            | R::ZeroAcross { .. }
            | R::EndKnot { .. }
            | R::AcrossAngle
            | R::MatchSpec
            | R::MatchPoints { .. }
            | R::PointOutside(_)
            | R::CrownMissesPoints { .. }) => r,
        })
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Refused(PatchRefusal::Gap { .. }) => "patch_gap",
            Self::Refused(PatchRefusal::Interval(_)) => "patch_interval",
            Self::Refused(PatchRefusal::Closed(_)) => "patch_closed_side",
            Self::Refused(PatchRefusal::Open(_)) => "patch_open_ring",
            Self::Refused(PatchRefusal::Count { .. }) => "patch_side_count",
            Self::Refused(PatchRefusal::Curves { .. }) => "patch_curve_count",
            Self::Refused(PatchRefusal::Crossings { .. }) => "patch_crossings",
            Self::Refused(PatchRefusal::Touching { .. }) => "patch_touching",
            Self::Refused(PatchRefusal::Order(_)) => "patch_order",
            Self::Refused(PatchRefusal::CrossEndAndPartway) => "patch_cross_end_and_partway",
            Self::Refused(PatchRefusal::CrossOppositeEnds { .. }) => "patch_cross_opposite_ends",
            Self::Refused(PatchRefusal::MustStartOn { .. }) => "patch_must_start_on",
            Self::Refused(PatchRefusal::PointMisplaced) => "patch_point_misplaced",
            Self::Refused(PatchRefusal::PointInside(_)) => "patch_point_inside",
            Self::Refused(PatchRefusal::PointHeld(_)) => "patch_point_held",
            Self::Refused(PatchRefusal::Neighbours { .. }) => "patch_neighbour_count",
            Self::Refused(PatchRefusal::Neighbour(_)) => "patch_neighbour",
            Self::Refused(PatchRefusal::PastTolerance { .. }) => "patch_past_tolerance",
            Self::Refused(PatchRefusal::NotEdge { .. }) => "patch_held_not_edge",
            Self::Refused(PatchRefusal::NotOpen { .. }) => "patch_held_not_open",
            Self::Refused(PatchRefusal::OffFace { .. }) => "patch_held_off_face",
            Self::Refused(PatchRefusal::NoSide { .. }) => "patch_held_no_side",
            Self::Refused(PatchRefusal::TurnsBack { .. }) => "patch_held_turns_back",
            Self::Refused(PatchRefusal::CrossNotTangent { .. }) => "patch_cross_not_tangent",
            Self::Refused(PatchRefusal::CrossCurvature { .. }) => "patch_cross_curvature",
            Self::Refused(PatchRefusal::CreasedCorner { .. }) => "patch_creased_corner",
            Self::Refused(PatchRefusal::StrengthOutOfRange { .. }) => "patch_strength_range",
            Self::Refused(PatchRefusal::StrengthFolds { .. }) => "patch_strength_folds",
            Self::Refused(PatchRefusal::SurfaceTurnsBack { .. }) => "patch_surface_turns_back",
            Self::Refused(PatchRefusal::SurfaceCrossesItself { .. }) => {
                "patch_surface_crosses_itself"
            }
            Self::Refused(PatchRefusal::Domain(_)) => "patch_coons_domain",
            Self::Refused(PatchRefusal::CornerDerivative { .. }) => "patch_corner_derivative",
            Self::Refused(PatchRefusal::Twist { .. }) => "patch_twist",
            Self::Refused(PatchRefusal::NoTangent { .. }) => "patch_cross_no_tangent",
            Self::Refused(PatchRefusal::ZeroAcross { .. }) => "patch_across_zero",
            Self::Refused(PatchRefusal::EndKnot { .. }) => "patch_across_end_knot",
            Self::Refused(PatchRefusal::AcrossAngle) => "patch_across_angle",
            Self::Refused(PatchRefusal::MatchSpec) => "patch_match_spec",
            Self::Refused(PatchRefusal::MatchPoints { .. }) => "patch_match_points",
            Self::Refused(PatchRefusal::PointOutside(_)) => "patch_point_outside",
            Self::Refused(PatchRefusal::CrownMissesPoints { .. }) => "patch_crown_points",
            Self::Unsupported(PatchUnsupported::Weights) => "patch_weights",
            Self::Unsupported(PatchUnsupported::Centre) => "patch_centre",
            Self::Unsupported(PatchUnsupported::CentrePlane) => "patch_centre_plane",
            Self::Unsupported(PatchUnsupported::Lead(_)) => "patch_lead",
            Self::Unsupported(PatchUnsupported::CurvedNeighbour(_)) => "patch_curved_neighbour",
            Self::Unsupported(PatchUnsupported::CurvedSide(_)) => "patch_curved_side",
            Self::Unsupported(PatchUnsupported::BallSide(_)) => "patch_ball_side",
            Self::Unsupported(PatchUnsupported::ConeApex(_)) => "patch_cone_apex",
            Self::Unsupported(PatchUnsupported::AcrossOrder) => "patch_held_order",
            Self::Unsupported(PatchUnsupported::AcrossFit { .. }) => "patch_held_fit",
            Self::Unsupported(PatchUnsupported::HeldWeights { .. }) => "patch_held_weights",
            Self::Unsupported(PatchUnsupported::HeldSpeed { .. }) => "patch_held_speed",
            Self::Unsupported(PatchUnsupported::CurvatureBothWays) => "patch_held_g2_both_ways",
            Self::Unsupported(PatchUnsupported::CornerFit { .. }) => "patch_held_corner_fit",
            Self::Unsupported(PatchUnsupported::StrengthNotProved { .. }) => {
                "patch_strength_not_proved"
            }
            Self::Unsupported(PatchUnsupported::Rational(_)) => "patch_coons_rational",
            Self::Unsupported(PatchUnsupported::RationalAcross) => "patch_across_rational",
            Self::Unsupported(PatchUnsupported::Kinked) => "patch_cross_kink",
            Self::Unsupported(PatchUnsupported::NotHeightField) => "patch_not_height_field",
            Self::Unsupported(PatchUnsupported::StandsAlong) => "patch_stands_along",
            Self::Unsupported(PatchUnsupported::MatchShort { .. }) => "patch_match_short",
            Self::Unsupported(PatchUnsupported::InwardCorner { .. }) => "patch_inward_corner",
            Self::Unsupported(PatchUnsupported::PointsOff { .. }) => "patch_points_off",
            Self::Unsupported(PatchUnsupported::IsoShort { .. }) => "patch_iso_short",
            Self::Unsupported(PatchUnsupported::IsoRimCorner { .. }) => "patch_iso_rim_corner",
            Self::Unsupported(PatchUnsupported::IsoStrays { .. }) => "patch_iso_strays",
            Self::Unsupported(PatchUnsupported::IsoSingular) => "patch_iso_singular",
            Self::Unsupported(PatchUnsupported::IsoLayout { .. }) => "patch_iso_layout",
            Self::Unsupported(PatchUnsupported::CrownRoom) => "patch_crown_room",
            Self::Unsupported(PatchUnsupported::CrownLoop { .. }) => "patch_crown_loop",
            Self::Unsupported(PatchUnsupported::Creased { .. }) => "patch_creased",
            Self::Compatible(_) => "patch_not_compatible",
            Self::Surface(_) => "patch_surface",
            Self::Fit(_) => "patch_fit",
            Self::Certificate(_) => "patch_certificate",
            Self::Exhausted(_) => "patch_exhausted",
            Self::Stopped => "patch_stopped",
            Self::Make(e) => e.name(),
            Self::Defect { .. } => "patch_defect",
        }
    }
}

impl fmt::Display for PatchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(_) => write!(f, "patch: refused: {}", self.name()),
            Self::Unsupported(PatchUnsupported::InwardCorner { angle, .. }) => write!(
                f,
                "patch: unsupported: {}: no smooth crown follows this loop, whose corner opens to \
                 {:.0} degrees inside; a lower crown, or a corner that points in less, may work",
                self.name(),
                angle.to_degrees()
            ),
            Self::Unsupported(_) => write!(f, "patch: unsupported: {}", self.name()),
            Self::Compatible(e) => write!(f, "patch: the sides cannot be made compatible: {e}"),
            Self::Surface(e) => write!(f, "patch: the net is not a surface: {e}"),
            Self::Fit(e) => write!(f, "patch: a fit through the crossings failed: {e}"),
            Self::Certificate(e) => write!(f, "patch: certificate: {e}"),
            Self::Exhausted(e) => write!(f, "patch: {e}"),
            Self::Stopped => write!(f, "patch: stopped"),
            Self::Make(e) => write!(f, "patch: {e}"),
            Self::Defect { why } => write!(f, "patch: internal defect: {why}"),
        }
    }
}

impl core::error::Error for PatchError {}

impl From<MakeError> for PatchError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}

impl From<SurfaceError> for PatchError {
    fn from(e: SurfaceError) -> Self {
        match e {
            SurfaceError::Exhausted(x) => Self::Exhausted(x),
            SurfaceError::Stopped => Self::Stopped,
            other => Self::Certificate(other),
        }
    }
}

impl From<Halted> for PatchError {
    fn from(e: Halted) -> Self {
        match e {
            Halted::Exhausted(x) => Self::Exhausted(x),
            Halted::Stopped => Self::Stopped,
        }
    }
}

/// What a fill's equations are paid by ([`scx_num::budget::Meter::charge`]): it takes the count of
/// products about to be made, and its error ends the fill.
type Pay<'a> = dyn FnMut(u64) -> Result<(), Halted> + 'a;

/// `a * b` as a count of products: at the end of the count where it is past it.
const fn products(a: usize, b: usize) -> u64 {
    (a as u64).saturating_mul(b as u64)
}

const fn defect(why: &'static str) -> PatchError {
    PatchError::Defect { why }
}

pub use across::{
    AcrossFace, HeldLoftFaces, MAX_STRENGTH, MIN_STRENGTH, STRENGTH_STEP, loft_curves_across,
};
pub use bicubic::{
    CORNER_TOLERANCE, CoonsCurve, CoonsData, Corners, TWIST_TOLERANCE, coons_bicubic,
    cross_derivative, fit_cross_ends,
};
pub use coons::{coons, coons_by_length, coons_chamfer};
pub use dome::{LoopDome, LoopPointFn, MAX_CONTACT, dome_loop};
pub use folds::surface_turns_back;
pub use gordon::rings::{Seamed, is_ring, seamed, tube};
pub use gordon::{
    GordonFaces, GordonFit, HeldGordonFaces, LoftCurvesFaces, MAX_CURVES, MIN_CURVES, gordon,
    gordon_across, gordon_across_or_flat, gordon_or_flat, loft_curves,
};
pub use iso::{
    IsoAchieved, IsoFaces, IsoLayout, IsoSpec, MAX_CROWN, MAX_ISO_SPANS, MIN_CROWN, SpokeFoot,
    iso_fill, spoke_foot,
};
pub use matched::{
    Across as MatchedAcross, FADE_SHARE, FIRST_SIDE_STATIONS, MAX_FILL_POINTS, MAX_MATCHED_SIDES,
    MAX_MATCHED_SPANS, MatchedFill, MatchedSpec, Station as MatchedStation,
    StationsFn as MatchedStationsFn, fill_matched, fill_matched_held, stands_as_height_field,
};
pub use n_sided::{n_sided, n_sided_curvature, n_sided_tangent};
pub use ring::{RING_LENGTH_SAMPLES, RingBreak, RingEdge, ring_breaks};

/// A homogeneous point `(w x, w y, w z, w)`.
type H = [f64; 4];

/// A side ready for the net: its given form turned to run round the loop (the rail the
/// certificate reads), and the working curve: homogeneous, on `[0, 1]`, in standard form,
/// its ends the loop's corners with weight 1.
#[derive(Clone)]
struct Side {
    rail: NurbsCurve<3>,
    work: NurbsCurve<4>,
    /// The standard form's parameter change: the unit parameter is
    /// `rho s / (1 + (rho - 1) s)` at the working parameter `s`.
    rho: f64,
    /// Whether the rail runs against the side as given.
    turned: bool,
}

impl Side {
    /// The working curve run the other way, on `[0, 1]`, its ends the work's swapped: the
    /// rail's reversal (exact, [`NurbsCurve::reversed`]) put on `[0, 1]` in standard form,
    /// one rounding of its knots, as every other side's. Reversing the working curve instead
    /// rounds a knot twice (onto `[0, 1]`, then back onto it), so a side run the other way
    /// round the loop from its opposite, on the same knots (the two arcs of a patch between
    /// heights), came back a rounding off them: the compatible pair then held both knots, a
    /// span of no length between them, which the check reads as a crease and an inner pole
    /// (row PF3066).
    fn back(&self) -> Result<NurbsCurve<4>, PatchError> {
        let pts = self.work.points();
        let (Some(&start), Some(&end)) = (pts.first(), pts.last()) else {
            return Err(defect("a curve without points"));
        };
        let (back, _) = standard(&unit(&homogeneous(&self.rail.reversed())?)?)?;
        with_ends(&back, end, start)
    }

    /// The rail's parameter at the working parameter `s`.
    fn rail_at(&self, s: f64) -> f64 {
        let d = self.rail.domain();
        let u = if self.rho == 1.0 {
            s
        } else {
            self.rho * s / (1.0 + (self.rho - 1.0) * s)
        };
        if s == 1.0 {
            d.max()
        } else {
            d.min() + (d.max() - d.min()) * u
        }
    }
}

/// The curve's point at `t`.
fn at(c: &NurbsCurve<3>, t: f64) -> Result<Point3, PatchError> {
    c.point(t, Approach::Above)
        .map(Point3::from_array)
        .map_err(PatchError::Compatible)
}

/// The ends of a curve.
fn ends(c: &NurbsCurve<3>) -> Result<[Point3; 2], PatchError> {
    let d = c.domain();
    Ok([at(c, d.min())?, at(c, d.max())?])
}

/// Which NURBS form a side's circle takes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ArcForm<'a> {
    /// The quarter grid from the circle's frame (an arc across a quarter joint has a double
    /// knot there): the pin's `forms::curve`, which its geometry-level fills are given, and
    /// the form SMLib holds a whole circle's edge in.
    Exact,
    /// The pin's held form of an arc edge, which its kernel's general fill reads
    /// (`kernel::fill::iso_edge` on the edge's NURBS parameters, SMLib's
    /// `N_CreateCircArcTol`): equal rational quadratic spans of at most a quarter turn over
    /// the side's interval, so an arc under a quarter turn is one span (row PF2814). For sides
    /// that are whole arc edges only: a piece of an edge is [`ArcForm::Pieces`].
    Held,
    /// Side `k` a piece of the arc edge over `edges[k]` (its interval inside it): the pin's
    /// held form of the whole edge cut to the piece, as its kernel's general fill reads the
    /// pieces of a loop of one or two edges (`kernel::fill::loop_pieces`, `iso_edge`: the
    /// edge's held NURBS segmented; row PF4868). A circle side with no edge given is refused
    /// as [`PatchRefusal::Interval`].
    Pieces(&'a [Extent1d]),
}

/// `sides` as forms (circles' arcs in `arcs`), turned to run round one loop, put in
/// standard form on `[0, 1]` and met at their corners (module docs).
/// With `sections`, a circle side's exact form has an end span that is a sliver taken into the
/// span beside it ([`without_end_slivers`], the n-sided patch's: row `PF5992`).
fn looped(
    sides: &[PatchSide],
    zone: f64,
    arcs: ArcForm<'_>,
    sections: bool,
) -> Result<Vec<Side>, PatchError> {
    looped_paid(sides, zone, arcs, sections, &mut |_| Ok(()))
}

/// The knots a side's form is made from: a spline's inside the side, and those its two cuts read.
fn form_knots(s: &PatchSide) -> usize {
    match &s.curve {
        Curve::Nurbs(c) => {
            let (knots, over) = (c.knots(), s.interval);
            let inside = knots.partition_point(|k| *k <= over.max())
                - knots.partition_point(|k| *k < over.min());
            inside + 2 * (c.degree() + 1)
        }
        _ => 1,
    }
}

/// [`looped`], `pay` asked before each side is made into its form, for the knots it is made from
/// ([`form_knots`]), and again before it is put in standard form.
fn looped_paid(
    sides: &[PatchSide],
    zone: f64,
    arcs: ArcForm<'_>,
    sections: bool,
    pay: &mut dyn FnMut(usize) -> Result<(), PatchError>,
) -> Result<Vec<Side>, PatchError> {
    let mut forms = Vec::with_capacity(sides.len());
    for (k, s) in sides.iter().enumerate() {
        pay(form_knots(s))?;
        let form = form_of(k, s, zone, true, arcs)?;
        forms.push(match (&s.curve, arcs) {
            (Curve::Circle(c), ArcForm::Exact) if sections => {
                without_end_slivers(form, c, s.interval)
            }
            _ => form,
        });
    }
    let gap = |join, d: f64| {
        PatchError::Refused(PatchRefusal::Gap {
            join,
            gap: Length::from_mm(d),
        })
    };
    // The first runs towards an end of the second.
    let (Some(first), Some(second)) = (forms.first(), forms.get(1)) else {
        return Err(PatchError::Refused(PatchRefusal::Count {
            given: sides.len(),
        }));
    };
    let ([a0, a1], [b0, b1]) = (ends(first)?, ends(second)?);
    let near = |p: Point3| p.distance(b0).min(p.distance(b1));
    let all = forms.iter().map(ends).collect::<Result<Vec<_>, _>>()?;
    // which sides are turned, the first as told
    let chain = |first: bool| -> Result<Vec<bool>, PatchError> {
        let start = if first { a1 } else { a0 };
        let mut prev = if first { a0 } else { a1 };
        let mut turned = vec![first];
        for (k, [s, e]) in all.iter().enumerate().skip(1) {
            let (ds, de) = (s.distance(prev), e.distance(prev));
            if ds > zone && de > zone {
                return Err(gap(k - 1, ds.min(de)));
            }
            turned.push(ds > zone);
            prev = if ds > zone { *s } else { *e };
        }
        let closing = prev.distance(start);
        if closing > zone {
            return Err(gap(all.len() - 1, closing));
        }
        Ok(turned)
    };
    let turned = match (near(a0) <= zone, near(a1) <= zone) {
        (false, false) => return Err(gap(0, near(a1).min(near(a0)))),
        (true, false) => chain(true)?,
        (false, true) => chain(false)?,
        // both its ends lie on the second's (two sides between the same two points, the others
        // collapsed): as given, or the other way where only that closes
        (true, true) => chain(false).or_else(|e| chain(true).map_err(|_| e))?,
    };
    for (f, turned) in forms.iter_mut().zip(&turned) {
        if *turned {
            *f = f.reversed();
        }
    }
    // The corners: corner k is where side k starts.
    let n = forms.len();
    let mut corners = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(before), Some(this)) = (forms.get((k + n - 1) % n), forms.get(k)) else {
            return Err(defect("a corner's sides"));
        };
        let (e, s) = (ends(before)?[1], ends(this)?[0]);
        corners.push(e.lerp(s, 0.5));
    }
    let mut out = Vec::with_capacity(n);
    for (k, (rail, turned)) in forms.into_iter().zip(turned).enumerate() {
        let (Some(&p), Some(&q)) = (corners.get(k), corners.get((k + 1) % n)) else {
            return Err(defect("a side's corners"));
        };
        pay(1)?;
        let (work, rho) = standard(&unit(&homogeneous(&rail)?)?)?;
        let work = with_ends(&work, lift(p, 1.0), lift(q, 1.0))?;
        out.push(Side {
            rail,
            work,
            rho,
            turned,
        });
    }
    Ok(out)
}

/// Side `k`'s exact NURBS form over its interval, open or closed.
fn raw_form(k: usize, s: &PatchSide, arcs: ArcForm<'_>) -> Result<NurbsCurve<3>, PatchError> {
    if !(s.interval.min().is_finite() && s.interval.max().is_finite()) {
        return Err(PatchError::Refused(PatchRefusal::Interval(k)));
    }
    match &s.curve {
        // The pin's held form of an ellipse's edge: its arc as made (row PF1849).
        Curve::Ellipse(e) => ellipse_form(e, s.interval),
        c @ Curve::Circle(circle) => match arcs {
            ArcForm::Exact => exact_form(c, s.interval),
            ArcForm::Held => skin_form(c, s.interval),
            ArcForm::Pieces(edges) => match edges.get(k) {
                Some(&whole) => held_piece(circle, whole, s.interval),
                None => Err(FormFault::Interval),
            },
        },
        c => exact_form(c, s.interval),
    }
    .map_err(|f| match f {
        FormFault::Nurbs(e) => PatchError::Compatible(e),
        FormFault::Interval => PatchError::Refused(PatchRefusal::Interval(k)),
    })
}

/// [`raw_form`], refused where the side's ends meet.
fn form_of(
    k: usize,
    s: &PatchSide,
    zone: f64,
    point_ok: bool,
    arcs: ArcForm<'_>,
) -> Result<NurbsCurve<3>, PatchError> {
    let f = raw_form(k, s, arcs)?;
    let [a, b] = ends(&f)?;
    // A side that is one point (every control point within the zone of the first) is the apex
    // of a three-sided patch, where `point_ok`.
    let point = f.points().iter().all(|q| {
        let d = [q[0] - a.x, q[1] - a.y, q[2] - a.z];
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt() <= zone
    });
    if a.distance(b) <= zone && !(point_ok && point) {
        return Err(PatchError::Refused(PatchRefusal::Closed(k)));
    }
    Ok(f)
}

/// The sides `sides` chained into one: each takes its exact NURBS form, each turned to run on
/// from the one before (the first to run into the second), and the forms joined end to start
/// within the zone ([`NurbsCurve::joined`]: the lower degree raised, the joint a knot of
/// multiplicity `p`, the curve C0 there). The one side runs over the whole of the joined
/// curve. A chain of one side is that side's form. This is a boundary of a patch made of
/// several edges (the pin chains them into one curve).
///
/// # Errors
///
/// [`PatchError::Refused`] for an interval not finite, [`PatchError::Compatible`] for sides
/// that do not meet within the zone (end to start) or cannot be joined; no sides is
/// [`PatchRefusal::Curves`].
pub fn chain_side(sides: &[PatchSide], doc: &Document) -> Result<PatchSide, PatchError> {
    let zone = doc.resolution().zone().mm();
    let forms: Vec<NurbsCurve<3>> = sides
        .iter()
        .enumerate()
        .map(|(k, s)| {
            if !(s.interval.min().is_finite() && s.interval.max().is_finite()) {
                return Err(PatchError::Refused(PatchRefusal::Interval(k)));
            }
            exact_form(&s.curve, s.interval).map_err(|f| match f {
                FormFault::Nurbs(e) => PatchError::Compatible(e),
                FormFault::Interval => PatchError::Refused(PatchRefusal::Interval(k)),
            })
        })
        .collect::<Result<_, _>>()?;
    let mut chain = forms.into_iter();
    let first = chain
        .next()
        .ok_or(PatchError::Refused(PatchRefusal::Curves { us: 0, vs: 0 }))?;
    let rest: Vec<NurbsCurve<3>> = chain.collect();
    let Some(second) = rest.first() else {
        let domain = first.domain();
        return Ok(PatchSide::new(Curve::Nurbs(Arc::new(first)), domain));
    };
    // The first runs into the second: its end is the nearer to either end of the second.
    let [s0, s1] = ends(second)?;
    let [a0, a1] = ends(&first)?;
    let near = |p: Point3| p.distance(s0).min(p.distance(s1));
    let mut joined = if near(a1) <= near(a0) {
        first
    } else {
        first.reversed()
    };
    for next in rest {
        let [e0, e1] = ends(&joined)?;
        let _ = e0;
        let [n0, n1] = ends(&next)?;
        let next = if n0.distance(e1) <= n1.distance(e1) {
            next
        } else {
            next.reversed()
        };
        joined = joined.joined(&next, zone).map_err(PatchError::Compatible)?;
    }
    let domain = joined.domain();
    Ok(PatchSide::new(Curve::Nurbs(Arc::new(joined)), domain))
}

/// The surface of a homogeneous net of `nu` by `nv` points on `ku` by `kv`: polynomial where
/// every weight is 1, refused where one is not positive
/// ([`scx_nurbs_surface::coons::surface_of_net`]).
fn from_net(
    ku: KnotVector,
    kv: KnotVector,
    nu: usize,
    nv: usize,
    homogeneous: &[H],
) -> Result<NurbsSurface<3>, PatchError> {
    if homogeneous.len() != nu * nv {
        return Err(defect("the net's size"));
    }
    surface_of_net(ku, kv, nu, nv, homogeneous).map_err(|e| match e {
        CoonsError::Weights => PatchError::Unsupported(PatchUnsupported::Weights),
        CoonsError::Surface(e) => PatchError::Surface(e),
        _ => defect("the net's surface"),
    })
}

/// `p` with weight `w`, homogeneous.
const fn lift(p: Point3, w: f64) -> H {
    [p.x * w, p.y * w, p.z * w, w]
}

/// The point of a homogeneous point.
fn project(h: H) -> Point3 {
    let [x, y, z, w] = h;
    Point3::new(x / w, y / w, z / w)
}

/// `c` as a polynomial curve of its homogeneous points (unit weights where polynomial).
fn homogeneous(c: &NurbsCurve<3>) -> Result<NurbsCurve<4>, PatchError> {
    let points: Vec<H> = match (c.weighted_points(), c.weights()) {
        (Some(wp), Some(w)) => wp
            .iter()
            .zip(w)
            .map(|(p, &w)| [p[0], p[1], p[2], w])
            .collect(),
        _ => c.points().iter().map(|p| [p[0], p[1], p[2], 1.0]).collect(),
    };
    NurbsCurve::new(c.knot_vector().clone(), points, None).map_err(PatchError::Compatible)
}

/// `c` with its parameter mapped affinely onto `[0, 1]`, the ends exactly 0 and 1.
fn unit<const D: usize>(c: &NurbsCurve<D>) -> Result<NurbsCurve<D>, PatchError> {
    let d = c.domain();
    let (a, b) = (d.min(), d.max());
    if a == 0.0 && b == 1.0 {
        return Ok(c.clone());
    }
    let knots: Vec<f64> = c
        .knots()
        .iter()
        .map(|&k| {
            if k <= a {
                0.0
            } else if k >= b {
                1.0
            } else {
                (k - a) / (b - a)
            }
        })
        .collect();
    let kv = KnotVector::new(c.degree(), knots).map_err(PatchError::Compatible)?;
    NurbsCurve::new(kv, c.points().to_vec(), c.weights().map(<[f64]>::to_vec))
        .map_err(PatchError::Compatible)
}

/// The homogeneous curve `c` on `[0, 1]` in standard form, its end weights 1, and the
/// parameter change's `rho`: at the new parameter `s` it is the old one's
/// `rho s / (1 + (rho - 1) s)`, so the homogeneous curve is the old one's times
/// `(1 + (rho - 1) s)^p` and its control points the old ones' times the blossom of that
/// factor at their knots, `prod_j (1 + (rho - 1) s_(i + j))`. With
/// `rho = (w_0 / w_n)^(1/p)` the end weights become equal, then 1 by one scaling.
fn standard(c: &NurbsCurve<4>) -> Result<(NurbsCurve<4>, f64), PatchError> {
    let pts = c.points();
    let (Some(first), Some(last)) = (pts.first(), pts.last()) else {
        return Err(defect("a curve without points"));
    };
    let (w0, wn) = (first[3], last[3]);
    if w0 == 1.0 && wn == 1.0 {
        return Ok((c.clone(), 1.0));
    }
    let p = c.degree();
    if w0 == wn {
        let scaled = pts.iter().map(|q| q.map(|x| x / w0)).collect();
        let c = NurbsCurve::new(c.knot_vector().clone(), scaled, None)
            .map_err(PatchError::Compatible)?;
        return Ok((c, 1.0));
    }
    let rho = scx_num::fmath::powf(w0 / wn, 1.0 / p as f64);
    let knots: Vec<f64> = c
        .knots()
        .iter()
        .map(|&u| {
            if u <= 0.0 {
                0.0
            } else if u >= 1.0 {
                1.0
            } else {
                u / (rho - (rho - 1.0) * u)
            }
        })
        .collect();
    let mut out = Vec::with_capacity(pts.len());
    for (i, q) in pts.iter().enumerate() {
        let mut lambda = 1.0;
        for j in 1..=p {
            let s = knots
                .get(i + j)
                .copied()
                .ok_or(defect("a knot of a control point"))?;
            lambda *= 1.0 + (rho - 1.0) * s;
        }
        out.push(q.map(|x| x * lambda / w0));
    }
    let kv = KnotVector::new(p, knots).map_err(PatchError::Compatible)?;
    let c = NurbsCurve::new(kv, out, None).map_err(PatchError::Compatible)?;
    Ok((c, rho))
}

/// `c` with its first and last control points `start` and `end`.
fn with_ends(c: &NurbsCurve<4>, start: H, end: H) -> Result<NurbsCurve<4>, PatchError> {
    let mut pts = c.points().to_vec();
    if let Some(f) = pts.first_mut() {
        *f = start;
    }
    if let Some(l) = pts.last_mut() {
        *l = end;
    }
    NurbsCurve::new(c.knot_vector().clone(), pts, None).map_err(PatchError::Compatible)
}

/// The proved bound of the distance between the side's rail between the working parameters
/// `s0` and `s1` and `surface` between `uv0` and `uv1`.
fn side_bound(
    surface: &NurbsSurface<3>,
    side: &Side,
    s: [f64; 2],
    uv: [Point2; 2],
    zone: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SpanBound, PatchError> {
    let a = Node {
        t: side.rail_at(s[0]),
        uv: uv[0],
    };
    let b = Node {
        t: side.rail_at(s[1]),
        uv: uv[1],
    };
    if side.rho == 1.0 {
        return Ok(span_bound(surface, &side.rail, a, b, zone, budget, stop)?);
    }
    // The certificate pairs points straight between two nodes, and the standard form's parameter is
    // not straight in the rail's: halved until the pairing is off by an eighth of the zone at most.
    let width = side.rail.domain().max() - side.rail.domain().min();
    let within = 0.125 * zone.length().mm();
    let node = |f: f64| Node {
        t: side.rail_at(s[0] + (s[1] - s[0]) * f),
        uv: uv[0].lerp(uv[1], f),
    };
    let mut certificate = SpanCertificate::new(surface, &side.rail);
    let mut out = SpanBound::Bounded(Length::from_mm(0.0));
    let mut open = vec![(0.0, a, 1.0, b, 0)];
    while let Some((x, a, y, b, halvings)) = open.pop() {
        stop.check().map_err(|_| PatchError::Stopped)?;
        let z = 0.5 * (x + y);
        let mid = node(z);
        let own = (mid.t - side.rail.domain().min()) / width;
        let fast = pace::speed(&side.rail, own, Approach::Above)? / width;
        let off = (mid.t - 0.5 * (a.t + b.t)).abs() * fast;
        if off <= within || halvings == pace::MOST_HALVINGS {
            out = worse(out, certificate.bound(a, b, zone, budget, stop)?);
        } else {
            budget.charge(1).map_err(PatchError::Exhausted)?;
            open.push((z, mid, y, b, halvings + 1));
            open.push((x, a, z, mid, halvings + 1));
        }
    }
    Ok(out)
}

/// The larger of two bounds; unbounded if either is.
fn worse(a: SpanBound, b: SpanBound) -> SpanBound {
    match (a, b) {
        (SpanBound::Bounded(x), SpanBound::Bounded(y)) => SpanBound::Bounded(x.max(y)),
        _ => SpanBound::Unbounded,
    }
}

/// The document's zone as the certificate's target.
fn target(doc: Document) -> Result<Accuracy, PatchError> {
    Accuracy::new(doc.resolution().zone()).ok_or(defect("the zone as an accuracy"))
}

/// The target of a sheet with a curve refitted to run by its length ([`pace`]): half the zone. The
/// face or edge the curve was taken from may be off by as much on its own side, and the two are sewn
/// within the zone.
fn target_by_length(doc: Document) -> Result<Accuracy, PatchError> {
    Accuracy::new(Length::from_mm(0.5 * doc.resolution().zone().mm()))
        .ok_or(defect("half the zone as an accuracy"))
}

/// The surface as the kind a face holds.
fn held(s: NurbsSurface<3>) -> scx_surface::Surface {
    scx_surface::Surface::Nurbs(Arc::new(s))
}
