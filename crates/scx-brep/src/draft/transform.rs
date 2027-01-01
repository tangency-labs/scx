// Written for solidcorex. Apache-2.0.
//! A body moved by an affine map (research 63 §6.5 BR6, §6.12): [`Draft::transform`].
//!
//! Each record is mapped by its kind's own edit: a vertex's point by the map, an edge's
//! curve by `Curve::transformed` (CU5) and a face's surface by `Surface::transformed`
//! (SU7). The topology is kept: the same ids, loops, uses and senses. What follows the
//! map:
//!
//! - **Parameters.** An edge's interval moves by its curve's [`ParamShift`]. A use's
//!   pcurve is kept where its surface's [`UvMap`] is the identity and its edge's shift is
//!   none (a sphere, a torus or a NURBS face under any map it takes, a curve that keeps its
//!   parameter): `S'(p(t)) = A S(p(t)) = A C(t) = C'(t)`. Otherwise a line in uv (every
//!   planar line's and every ruling's pcurve, and a pole's segment) is mapped by the
//!   `UvMap`, an affine map of uv that keeps the line a line and its parameter; a conic,
//!   angle line or wave, or NURBS pcurve is mapped by a diagonal `UvMap` as its kind allows
//!   (`mapped`); an exact pcurve through a chart (`OnChart`, a traced edge's) is the moved
//!   curve through the moved chart, its lift carried by the `UvMap` (row PF4213); any other
//!   pcurve is made again by `pcurve_of` on the new curve and surface and moved by whole
//!   periods to start where the `UvMap` takes the old one's start, so the loop keeps its
//!   period window.
//! - **Orientation.** A map whose determinant is negative (a mirror) turns the surface's
//!   natural normal to the image of the old back side: `S_u' x S_v'` is `det(A) A^-T`
//!   times `S_u x S_v` over the `UvMap`'s determinant, positive for every kind. So each
//!   face's two sides swap, and each edge's radial order reverses (counter-clockwise about
//!   the direction becomes clockwise). The loops, use senses and pcurves stay: the uv
//!   orientation is the `UvMap`'s, which keeps it. This is the pin's mirror (the faceuse
//!   shells swap and the radial order of the edge uses reverses).
//! - **Accuracy.** A distance grows by at most the map's largest scale: for a similarity
//!   its scale, otherwise the Frobenius norm of its linear part (an upper bound). Every
//!   recorded bound is that times its reach (the recorded one, or the resolution for
//!   `None`). An edge keeps its record at any size (row PF8011): the mass integrals close
//!   its faces' gap only where a record says there is one, so a blend's edge that lost a
//!   record of 1e-6 in a turn moved the volume by 3.9e-3 mm^3 for a point 1000 mm away,
//!   against 8e-7 stated. A vertex's is `None` at or under the resolution. A similarity (a rigid motion, a
//!   mirror, a uniform scale) maps every distance by its scale exactly, so a certificate on
//!   an edge or a vertex, and on a use whose pcurve the map carried exactly (kept, or mapped
//!   by the `UvMap`), stays certified with its bound times the scale, and is kept at any
//!   size, as the identity keeps it (row PF1628: the record says the edge is a fit, which
//!   routes the blend's trace, so a turned body routes as the unmoved one). The kept bound
//!   also takes the map's own arithmetic (row PF1662, [`Rounding`]): the edits build each
//!   image as a similarity once the map is one to [`SIMILAR`], and round the coordinates they
//!   map, so the image of a point `x` is within `lin |x| + base` of `A x + t`. That is added
//!   to the bound at the entity's reach (its farthest point from the origin, plus the origin
//!   of the frame its kind is built on), and the bound's own scale is taken from above. A
//!   certified use on a path sweep (row PF4157) keeps its certificate too: the image keeps
//!   the profile and the motion, its placement composed with the map (`fl(A P)`), so the
//!   image surface stands from the exact image of the old one by that product's rounding
//!   alone, which is added at the use's points ([`placed_error`]); the distance itself is
//!   carried by the scale as for any kind. A certified use on any other procedural face,
//!   whose definition's frames this does not reach, is kept as `Unproven`. Under any other
//!   map, and for a pcurve made again, the certificate read other geometry, so it is kept
//!   as `Unproven`, scaled.
//! - **A gap as wide as its record (row PF12855).** A record that is no certificate of the image,
//!   one that was none or whose pcurve the map rounded or made again, is the source's scaled, and
//!   the images are rounded besides. Where a hole just touches a side face the gap is the whole
//!   record, and the image's gap passed the scaled one by its last digits. So under a similarity a
//!   use whose record, or whose edge's, is such a length is read again on the images, at the
//!   points `finish` reads ([`seen_gap`]), and where the gap comes within the rounding of the
//!   use's or the edge's own length, scaled, that record takes the rounding ([`Bounds::seen`]).
//!   Those points only choose; they prove nothing between them, and the basis stays. A vertex needs none:
//!   its reach is only ever read with its edge's added, a resolution or more. No record on both
//!   the use and the edge is not read again: a gap there is one no operation recorded.
//! - **What a kept certificate reads (row PF4190).** Every claim is a distance between two
//!   images the map rounds on its own: a use's curve and surface, a vertex's point and its
//!   edges' curve ends, and an edge's curve and each of its faces' surfaces. So the rounding
//!   is taken twice, at the farther reach of the two, and an edge's bound reads its faces'
//!   surfaces as a use's does (their frames' origins, a NURBS face's control points, a placed
//!   path sweep's own error); an edge on any other procedural face keeps its certificate as
//!   `Unproven`. A pcurve mapped by a `UvMap` whose products round (a scale not a power of
//!   two) is moved by that rounding, which no bound here reads, so its use keeps a
//!   certificate as `Unproven`, as for a pcurve made again. An intersection claim
//!   ([`Claim::CurveToIntersection`]) says where two surfaces meet, which moves by their
//!   images' rounding over the sine of their angle; no bound here reads that angle. So it is
//!   kept only where both faces' images are exact (a signed permutation whose shift adds to
//!   every frame origin, control point or placement exactly, [`exact_image`]), and is
//!   otherwise kept as the claim on each surface ([`Claim::CurveOnSurfaces`]), certified.
//!
//! - **Ends at rest (row PF6632).** An edge's NURBS curve that stops at an end along a straight
//!   line (its end control point twice, the next two on one line through it, exactly) stops so
//!   in the image too: rounded on their own the points would make a cusp there, whose radius
//!   falls to zero. [`Curve::transformed_within`] puts them back on one line and says how far
//!   the curve moved, once for both ends. Each coordinate's step is set by its own size, so far from
//!   the origin the move, and the map's rounding beside it, can pass the resolution. So the
//!   image's record of every entity that reads the curve (the edge, its uses, the vertices at
//!   its ends) covers all of it ([`Bounds::map_use`]), by the source's record alone:
//!   - **a record**, where a similarity carried the entity exactly and its reach is known: the
//!     bound scaled, both images' rounding and the move, as a certificate takes them, whatever
//!     the basis, which stays;
//!   - **a record** otherwise (a pcurve made again or rounded, a map that is not a similarity, a
//!     procedural face): the bound scaled and the move, and no less than the image's gap,
//!     measured;
//!   - **none**: what the map makes of the resolution (none, or [`Bounds::widened_zone`]), and
//!     no less than the image's gap, measured. A use always gets that; an edge or a vertex with
//!     none keeps none where the gap is within the resolution, which none says.
//! - **A crossing's run (#652).** A vertex's [`CrossingRun`]s move with it under a similarity: the
//!   point and the walls by the arithmetic that moves the vertex and the faces, so they still equal
//!   them, and the length as a certificate's bound. Two pairs of walls a rounding apart whose images
//!   are equal become one run, the longer. Any other map leaves them out. A map of a part
//!   of the body that moves the vertex or a wall without the other leaves a run that matches nothing.
//! - **Refit (04 row 128, FT6).** A cylinder, cone, sphere or torus under a map that is not
//!   a similarity has no image of its kind. Its face becomes the exact NURBS image
//!   `to_nurbs(box)` mapped by its control points, over the box of the face's uses (their
//!   pcurves' certified enclosures, padded by 1/64 of the width where the domain has
//!   room, at most a period in a turn, inside a half turn and on the apex's side of a cone),
//!   with the identity `UvMap`: the image keeps the kind's uv (63 D13). So a pcurve whose
//!   edge's parameter is unshifted is kept, `S'(p(t)) = A S(p(t)) = A C(t) = C'(t)`, and no
//!   pcurve is fitted for it. A shifted one (a circle become an ellipse on its principal
//!   axes) is moved onto the new parameter exactly (FT6b): a line's, an angle line's or
//!   wave's coefficients, a NURBS curve's knots, and an `OnChart`'s own shift
//!   ([`OnChart::reparametrized`](scx_curve::OnChart::reparametrized): the chart's uv of
//!   the old curve at `stretch t' - by`). So no pcurve is fitted and no search runs: the
//!   transform does no budgeted work. A procedural revolution stays refused (`map_not_similar`,
//!   [`ErrorKind::Unsupported`]; 04 PK1), as does a face with no loops whose domain is
//!   unbounded.
//!
//! The transform is all or nothing: every new record is made first and written only when
//! all are, through the draft's writes, so each face's and edge's cells are reset and
//! [`Draft::finish`] reports every moved record as `replaced` with `Touch::Geometry`.

use core::cell::OnceCell;
use core::fmt;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_curve::arcs::Arcs;
use scx_curve::{
    AngleAxis, AngleLine2, AngleWave2, BoostLine2, Circle2, Curve, Curve2, CurveError, Ellipse2,
    Hyperbola2, Line2, OnChart, ParamShift,
};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Cert, Claim, Recorded};
use scx_num::domain::{ParamDomain, UvDomain};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame2, Sense};
use scx_num::interval::Ivl;
use scx_num::math::{Affine, square_and_even, square_range};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    Definition, Motion, PathMotion, PcurveError, Surface, SurfaceError, UvMap, pcurve_of,
    vertex_curve_gap,
};

use super::Draft;
use crate::check::geometry::{SEGMENTS, params};
use crate::document::Document;
use crate::id::{EdgeId, Entity, FaceId, VertexId};
use crate::line_piece::LinePiece;
use crate::op::Removed;
use crate::pcurve::{certified_gap, gap_budget};
use crate::record::{
    CrossingRun, CrossingRuns, EdgeShape, EdgeUse, FaceRecord, LoopRecord, MadeOver, UseGeom,
};
use crate::table::{Id, Table};
use crate::tables::{Along, Stood, surfaces_at};

/// Why [`Draft::transform`] refused. The draft is unchanged.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum TransformError {
    /// The caller stopped it ([`Draft::transform_until`]).
    Stopped,
    /// The map has an entry that is not finite.
    MapNotFinite,
    /// The map is not proved regular: it may flatten a direction.
    MapSingular,
    /// An edge's curve is not attached yet.
    Pending {
        /// The edge.
        edge: EdgeId,
    },
    /// A face's surface refused the map, or its refit image could not be made: a procedural
    /// revolution under a map that is not a similarity is [`SurfaceError::NotSimilar`]
    /// (unsupported), as is an analytic face with no loops and an unbounded domain; a refit
    /// box `to_nurbs` refuses gives its cause.
    Surface {
        /// The face.
        face: FaceId,
        /// The surface's refusal.
        cause: SurfaceError,
    },
    /// An edge's curve refused the map.
    Curve {
        /// The edge.
        edge: EdgeId,
        /// The curve's refusal.
        cause: CurveError,
    },
    /// A use's pcurve could not be made on the moved face.
    Pcurve {
        /// The face.
        face: FaceId,
        /// The use's edge.
        edge: EdgeId,
        /// Why `pcurve_of` refused.
        cause: PcurveError,
    },
    /// A use's pcurve is of a kind that cannot follow the face's parameters: a pole's
    /// segment that is not a line, or a pcurve that must move by whole periods and is
    /// neither a line nor an angle line.
    PcurveKind {
        /// The face.
        face: FaceId,
        /// The use's edge.
        edge: EdgeId,
    },
    /// A face's use names an edge the draft does not hold (a dangling reference, which
    /// `finish` would also refuse).
    MissingEdge {
        /// The face.
        face: FaceId,
        /// The missing edge.
        edge: EdgeId,
    },
    /// A point, an interval or an accuracy of the entity overflows under the map.
    Overflow {
        /// The entity.
        entity: Entity,
    },
    /// The area or the volume bound of a feature left out overflows under the map.
    RemovedOverflow {
        /// The feature's index in [`Brep::removed`](crate::Brep::removed).
        feature: usize,
    },
}

impl TransformError {
    /// The kind: the surface's, curve's or pcurve's own for theirs (so a surface of
    /// revolution under a map that is not a similarity is [`ErrorKind::Unsupported`]),
    /// [`ErrorKind::Unsupported`] for a pcurve kind, and [`ErrorKind::Refused`] otherwise.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Surface { cause, .. } => cause.kind(),
            Self::Curve { cause, .. } => cause.kind(),
            Self::Pcurve { cause, .. } => cause.kind(),
            Self::PcurveKind { .. } => ErrorKind::Unsupported,
            Self::Stopped => ErrorKind::Cancelled,
            Self::MapNotFinite
            | Self::MapSingular
            | Self::Pending { .. }
            | Self::MissingEdge { .. }
            | Self::Overflow { .. }
            | Self::RemovedOverflow { .. } => ErrorKind::Refused,
        }
    }

    /// The stable name: the cause's own where there is one (`map_not_similar` for a
    /// surface of revolution under a map that is not a similarity).
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Stopped => "stopped",
            Self::MapNotFinite => "map_not_finite",
            Self::MapSingular => "map_singular",
            Self::Pending { .. } => "edge_pending",
            Self::Surface { cause, .. } => cause.name(),
            Self::Curve { cause, .. } => cause.name(),
            Self::Pcurve { cause, .. } => cause.name(),
            Self::PcurveKind { .. } => "pcurve_kind_unmapped",
            Self::MissingEdge { .. } => "use_edge_missing",
            Self::Overflow { .. } | Self::RemovedOverflow { .. } => "transform_overflow",
        }
    }
}

impl fmt::Display for TransformError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Stopped => f.write_str("transform: the caller stopped it"),
            Self::MapNotFinite => f.write_str("transform: the map is not finite"),
            Self::MapSingular => f.write_str("transform: the map is not proved regular"),
            Self::Pending { edge } => write!(f, "transform: edge {edge} has no curve yet"),
            Self::Surface { face, cause } => write!(f, "transform: face {face}: {cause}"),
            Self::Curve { edge, cause } => write!(f, "transform: edge {edge}: {cause}"),
            Self::Pcurve { face, edge, cause } => {
                write!(f, "transform: face {face}, use of edge {edge}: {cause}")
            }
            Self::PcurveKind { face, edge } => write!(
                f,
                "transform: face {face}, use of edge {edge}: this pcurve kind cannot follow \
                 the face's parameters"
            ),
            Self::MissingEdge { face, edge } => {
                write!(
                    f,
                    "transform: face {face} uses edge {edge}, which is not in the draft"
                )
            }
            Self::Overflow { entity } => write!(f, "transform: {entity} overflows"),
            Self::RemovedOverflow { feature } => {
                write!(
                    f,
                    "transform: the bound of removed feature {feature} overflows"
                )
            }
        }
    }
}

impl core::error::Error for TransformError {}

type Result<T> = core::result::Result<T, TransformError>;

/// The roundings within which the map is taken as a similarity, as the curve and surface
/// edits take it (research 63 §3.9).
const SIMILAR: f64 = 16.0 * f64::EPSILON;

/// How far the map can stretch a distance, and whether it is a similarity: the scale of a
/// similarity (one within [`SIMILAR`] of one, so a rigid motion leaves every bound as it
/// was), and otherwise the Frobenius norm of the linear part, which is at least its largest
/// singular value.
fn stretch(a: &Affine) -> (f64, bool) {
    let axes = [a.x_axis(), a.y_axis(), a.z_axis()];
    if square_and_even(&axes) {
        let k = mean_length(&axes);
        (if (k - 1.0).abs() <= SIMILAR { 1.0 } else { k }, true)
    } else {
        (frobenius(&axes), false)
    }
}

/// The mean length of a map's columns: a similarity's scale.
fn mean_length(axes: &[Vec3; 3]) -> f64 {
    let by = square_range(axes);
    axes.iter().map(|v| (*v * by).length()).sum::<f64>() / 3.0 / by
}

/// The Frobenius norm of a map's linear part, its columns' squares taken where they fit.
fn frobenius(axes: &[Vec3; 3]) -> f64 {
    let by = square_range(axes);
    let sum: f64 = axes.iter().map(|v| (*v * by).length_squared()).sum();
    sum.sqrt() / by
}

/// The unit roundoff.
const UNIT: f64 = f64::EPSILON / 2.0;

/// `γ_n = n u / (1 - n u)`, the relative error of an `n`-term inner product in floating
/// point (Higham, *Accuracy and Stability of Numerical Algorithms*, §3.1).
fn gamma(n: f64) -> f64 {
    n * UNIT / (1.0 - n * UNIT)
}

/// What a similarity's edits add to a kept certificate (row PF1662, module docs, Accuracy):
/// the image of a point `x` they build is within `lin |x| + base` of the exact `A x + t`, and
/// a distance grows by at most `scale`.
///
/// - **Rounding.** Each mapped coordinate is a four-term inner product, `t_i + Σ a_ij x_j`,
///   so it is within `γ_4 (|t_i| + Σ |a_ij| |x_j|)`, and the point within
///   `γ_4 (|t| + |A|_F |x|)`. The stretch an edit scales a size by (a square root of a dot
///   product) and that product are within the same `γ_4 |A|_F` per unit of size.
/// - **Similarity.** An edit builds a similarity image (a circle stays a circle, a cylinder a
///   cylinder) once its frame axes' images are square and of one length to [`SIMILAR`]
///   (`|p·p - q·q| <= S (p·p + q·q)`, `|p·q| <= S (p·p + q·q)`): their lengths are then
///   within `S k` of their mean `k` and their cosines within `2 S`, so the frame it builds by
///   Gram-Schmidt has its axes within `S k`, `3 S k` and `5 S k` of their images, and the
///   linear part is within `√35 S k < 6 S k` of the similarity built. That is `6 S k` per unit
///   of distance from the frame's origin, and 0 where the columns are square and of one length
///   exactly (a quarter turn written as a signed permutation, a power-of-two scale, a mirror in a
///   world plane), not for a turn whose sines and cosines are rounded. A turn keeps the sizes
///   and uv as they were ([`Affine::keeps_sizes`], row PF7245), its `k` within `S / 2` of one:
///   less than `S` more per unit of size, so `7 S k`.
/// - **Scale.** The largest stretch is within `3 S` of `k` for such a map (the Gram matrix's
///   eigenvalues, Gershgorin), and `k` is within `S` of the scale used where it is snapped to
///   one, so `grow (1 + 6 S)` bounds it; `k (1 + γ_4)` where the columns are exact, `k` as it is
///   before any snap, for so little is left for rounding there that a snap would pass it.
struct Rounding {
    lin: f64,
    base: f64,
    scale: f64,
}

impl Rounding {
    fn new(a: &Affine, grow: f64) -> Self {
        let axes = [a.x_axis(), a.y_axis(), a.z_axis()];
        // out of an `f64`'s range for squares every pair would read as square and of one length
        let by = square_range(&axes);
        let ranged = axes.map(|v| v * by);
        let exact = ranged.iter().enumerate().all(|(i, p)| {
            ranged
                .iter()
                .skip(i + 1)
                .all(|q| p.dot(*q) == 0.0 && p.dot(*p) == q.dot(*q))
        });
        let norm = frobenius(&axes) * (1.0 + gamma(4.0));
        let k = mean_length(&axes);
        let keeps = a.keeps_sizes();
        let (drift, scale) = if exact && !(keeps && k != 1.0) {
            (0.0, k * (1.0 + gamma(4.0)))
        } else {
            let edits = if keeps { 7.0 } else { 6.0 };
            (edits * SIMILAR * grow, grow * (1.0 + 6.0 * SIMILAR))
        };
        Self {
            lin: drift + gamma(4.0) * norm,
            base: gamma(4.0) * a.translation_part().length() * (1.0 + gamma(4.0)),
            scale,
        }
    }

    /// A kept bound `b` after the map, at an entity whose reach is `r.at`, plus the surface
    /// image's own error `r.own`: rounded up. A claim is a distance between two images (row
    /// PF4190): an edge's curve and each of its faces' surfaces, a vertex's point and its
    /// edges' curve ends, a use's curve and its surface at the pcurve (a pcurve the map
    /// carried exactly, [`Carried::Exact`]). Each is rounded on its own, within `lin at + base`
    /// of its exact image, so the distance takes that twice.
    fn kept(&self, b: f64, r: Reach) -> f64 {
        let rounded = 2.0 * (self.lin * r.at + self.base);
        let kept = (b * self.scale + rounded) * (1.0 + gamma(4.0));
        if r.own == 0.0 {
            kept
        } else {
            (kept + r.own) * (1.0 + gamma(2.0))
        }
    }
}

/// Where a kept certificate reads the map's arithmetic ([`Rounding::kept`]).
#[derive(Debug, Clone, Copy)]
struct Reach {
    /// How far the geometry the images are built from reaches (module docs, Accuracy).
    at: f64,
    /// How far the image surface's own definition stands from the map's exact image of the
    /// old one at the entity's points, past what `at` covers: 0 but for a placed path sweep,
    /// whose placement is composed with the map ([`placed_error`]); and, for an image that is not
    /// measured, a mended curve's move ([`Bounds::unmeasured`]).
    own: f64,
}

/// How far a placed path sweep's image, placed by `fl(A P)` (the map `a` composed with its
/// placement `p` in floating point, as the surface's image is built), stands
/// from the exact image `A (P x0 + t_P) + t_A` of the old surface at its points `x` within
/// `near` of the origin, where `x = P x0 + t_P` (row PF4157). The unplaced point `x0` is
/// evaluated alike on both sides, so the gap is the composition's rounding only:
///
/// - each column of the linear part is a three-term product, within `γ_3 |A| |p_j|`, so the
///   whole is within `γ_3 |A|_F |P|_F |x0|`; the shift, `fl(A t_P) + t_A`, within
///   `γ_4 (|A|_F |t_P| + |t_A|)`;
/// - `|x0| <= |x - t_P| / σ_min(P)` and `σ_min >= |det P| / (σ_1 σ_2) >= 2 |det P| / |P|_F²`.
///
/// 0 for the identity placement (`A I` is `A` exactly); `None` where `P`'s determinant is not
/// proved away from 0. Every sum and product is an interval, so the answer is rounded up.
fn placed_error(a: &Affine, p: &Affine, near: f64) -> Option<f64> {
    if *p == Affine::IDENTITY {
        return Some(0.0);
    }
    let v = |w: Vec3| [Ivl::from(w.x), Ivl::from(w.y), Ivl::from(w.z)];
    let dot = |x: [Ivl; 3], y: [Ivl; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let frob = |m: &Affine| {
        let axes = [m.x_axis(), m.y_axis(), m.z_axis()].map(v);
        axes.iter()
            .map(|&x| dot(x, x))
            .fold(Ivl::from(0.0), |s, q| s + q)
    };
    let [px, py, pz] = [p.x_axis(), p.y_axis(), p.z_axis()].map(v);
    let cross = [
        py[1] * pz[2] - py[2] * pz[1],
        py[2] * pz[0] - py[0] * pz[2],
        py[0] * pz[1] - py[1] * pz[0],
    ];
    let det = dot(px, cross);
    let det_lo = if det.lo > 0.0 {
        det.lo
    } else if det.hi < 0.0 {
        -det.hi
    } else {
        return None;
    };
    let (af, pf2) = (frob(a).sqrt(), frob(p));
    let tp = dot(v(p.translation_part()), v(p.translation_part())).sqrt();
    let ta = dot(v(a.translation_part()), v(a.translation_part())).sqrt();
    let x0 = pf2 * (Ivl::from(near) + tp) / (Ivl::from(2.0) * Ivl::from(det_lo));
    let own = Ivl::from(gamma(3.0)) * af * pf2.sqrt() * x0 + Ivl::from(gamma(4.0)) * (af * tp + ta);
    own.hi.is_finite().then_some(own.hi)
}

/// An edge's reach ([`curve_reach`] over its interval); `None` for a collapsed edge, which
/// has no curve.
fn edge_reach(g: &crate::record::EdgeGeom) -> Option<f64> {
    match &g.shape {
        EdgeShape::Curve { curve, interval } => Some(curve_reach(curve, *interval)),
        EdgeShape::Collapsed => None,
    }
}

/// How far the geometry a curve's image is built from reaches over `over`: its farthest
/// point from the origin there (a NURBS curve's control hull there, whose points the map
/// rounds), plus the origin of the frame a line or conic is built on, `|x - o| <= |x| + |o|`.
fn curve_reach(curve: &Curve, over: Extent1d) -> f64 {
    let b = curve.enclose_over(over.min(), over.max());
    let (x, y, z) = (b.x.mag(), b.y.mag(), b.z.mag());
    let far = (x * x + y * y + z * z).sqrt();
    let origin = match curve {
        Curve::Line(l) => l.origin().to_vec().length(),
        Curve::Circle(c) => c.frame().origin().to_vec().length(),
        Curve::Ellipse(c) => c.frame().origin().to_vec().length(),
        Curve::Parabola(c) => c.frame().origin().to_vec().length(),
        Curve::Hyperbola(c) => c.frame().origin().to_vec().length(),
        _ => 0.0,
    };
    (far + origin) * (1.0 + gamma(4.0))
}

/// How far a use's pcurve is seen to reach from its uv's origin, at the points `finish` reads: a
/// plane's and a cylinder's uv are lengths, so a number of theirs the map rounds moves the lift by
/// at most its own rounding. 0 for a pcurve through a chart, which stores no uv to round. Points and
/// no enclosure: a box round a curve that meets a cone's apex has no finite uv.
fn trim_reach(geom: &UseGeom) -> f64 {
    match geom {
        UseGeom::Pcurve { curve, interval } if !matches!(curve, Curve2::OnChart(_)) => {
            let mut uvs = [Point2::ORIGIN; SEGMENTS + 1];
            curve.eval_many(&params(*interval), &mut uvs);
            uvs.iter().map(|p| p.to_vec().length()).fold(0.0, f64::max)
        }
        UseGeom::Pcurve { .. } | UseGeom::Point(_) => 0.0,
    }
}

/// How far a use's lift is seen from its edge's curve (mm), at the points `finish` reads both;
/// 0 for a pole's use, whose point `finish` holds to the sum of three reaches.
fn seen_gap(surface: &Surface, geom: &UseGeom, edge: &EdgeShape) -> f64 {
    let (
        UseGeom::Pcurve {
            curve: on,
            interval,
        },
        EdgeShape::Curve { curve, .. },
    ) = (geom, edge)
    else {
        return 0.0;
    };
    let ts = params(*interval);
    let mut uvs = [Point2::ORIGIN; SEGMENTS + 1];
    on.eval_many(&ts, &mut uvs);
    let mut lifts = [Point3::ORIGIN; SEGMENTS + 1];
    surface.eval_many(&uvs, &mut lifts);
    let far = |(&t, p): (&f64, &Point3)| (*p - curve.point(t)).length();
    ts.iter().zip(&lifts).map(far).fold(0.0, f64::max)
}

/// How far the geometry a surface's image is built from reaches about points `near` from the
/// origin: `near` plus the origin of an analytic kind's frame, or a NURBS surface's farthest
/// control point; `near` for a path sweep, whose own error is apart ([`surface_own`]). `None`
/// for any other procedural surface, whose definition's frames are not read here.
fn surface_reach(surface: &Surface, near: f64) -> Option<f64> {
    let origin = |f: &scx_num::frame::Frame| f.origin().to_vec().length();
    let r = match surface {
        Surface::Plane(s) => near + origin(s.frame()),
        Surface::Cylinder(s) => near + origin(s.frame()),
        Surface::Cone(s) => near + origin(s.frame()),
        Surface::Sphere(s) => near + origin(s.frame()),
        Surface::Torus(s) => near + origin(s.frame()),
        Surface::Nurbs(n) => n
            .points()
            .points()
            .iter()
            .map(|p| (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt())
            .fold(near, f64::max),
        // A path sweep: the curve's rounding at `near`, its own image's error apart
        // ([`surface_own`]).
        Surface::Procedural(_) if path_motion(surface).is_some() => near,
        _ => return None,
    };
    Some(r * (1.0 + gamma(4.0)))
}

/// The surface image's own error at points within `near` of the origin ([`Reach::own`]): a
/// placed path sweep's ([`placed_error`]), 0 for the kinds [`surface_reach`] covers; `None`
/// for any other procedural surface, whose definition's frames are not read here.
fn surface_own(surface: &Surface, a: &Affine, near: f64) -> Option<f64> {
    match surface {
        Surface::Procedural(_) => placed_error(a, path_motion(surface)?.place(), near),
        _ => Some(0.0),
    }
}

/// A path sweep's motion; `None` for any other surface.
fn path_motion(surface: &Surface) -> Option<&PathMotion> {
    let Surface::Procedural(q) = surface else {
        return None;
    };
    match q.definition() {
        Definition::Sweep(s) => match s.motion() {
            Motion::Path(m) => Some(m),
            _ => None,
        },
        _ => None,
    }
}

/// Whether the linear part is a signed permutation: each axis's image a world axis or its
/// negation, each world axis taken once. Its products and sums are then exact (each
/// coordinate of `A x` is one of `x`'s, maybe negated), so only the shift can round.
fn signed_permutation(a: &Affine) -> bool {
    let axes = [a.x_axis(), a.y_axis(), a.z_axis()].map(|v| [v.x, v.y, v.z]);
    let mut taken = [false; 3];
    axes.iter().all(|v| {
        let mut ones = v.iter().enumerate().filter(|(_, x)| **x != 0.0);
        match (ones.next(), ones.next()) {
            (Some((i, x)), None) if x.abs() == 1.0 => {
                let fresh = taken.get(i).is_some_and(|t| !t);
                if let Some(t) = taken.get_mut(i) {
                    *t = true;
                }
                fresh
            }
            _ => false,
        }
    })
}

/// Whether `a` moves `x` (a point, or a placement's shift) exactly: `A x + t` with no
/// rounding, for a signed permutation `a`, whose `A x` is exact. Each coordinate's sum is
/// checked by its error term (Knuth's two-sum), which is 0 only for an exact sum.
fn moves_exactly(a: &Affine, x: Vec3) -> bool {
    let (ax, t) = (a.apply_vec(x), a.translation_part());
    [(ax.x, t.x), (ax.y, t.y), (ax.z, t.z)]
        .iter()
        .all(|&(p, q)| {
            let s = p + q;
            let bb = s - p;
            s.is_finite() && (p - (s - bb)) + (q - bb) == 0.0
        })
}

/// Whether the face's surface image under the signed permutation `a` is the exact image of
/// the old one (row PF4190): the frame an analytic kind is built on moved exactly (its axes
/// are, [`Frame::transformed`](scx_num::frame::Frame::transformed)'s exact path), every
/// control point of a polynomial NURBS surface moved exactly (a rational one's homogeneous
/// points are formed again from the moved points, so only an unshifted map keeps them), a
/// path sweep's placement shift moved exactly (`A P`'s columns are). False for any other
/// procedural surface, whose definition's frames are not read here.
fn exact_image(surface: &Surface, a: &Affine) -> bool {
    let unshifted = a.translation_part() == Vec3::ZERO;
    let frame = |f: &scx_num::frame::Frame| moves_exactly(a, f.origin().to_vec());
    match surface {
        Surface::Plane(s) => frame(s.frame()),
        Surface::Cylinder(s) => frame(s.frame()),
        Surface::Cone(s) => frame(s.frame()),
        Surface::Sphere(s) => frame(s.frame()),
        Surface::Torus(s) => frame(s.frame()),
        Surface::Nurbs(n) if n.weights().is_some() => unshifted,
        Surface::Nurbs(n) => n
            .points()
            .points()
            .iter()
            .all(|p| moves_exactly(a, Vec3::new(p[0], p[1], p[2]))),
        _ => path_motion(surface).is_some_and(|m| moves_exactly(a, m.place().translation_part())),
    }
}

/// An edge's record with its intersection claim kept as the claim on each surface (row
/// PF4190, as a face moved under the edge keeps it, `scx-blend`'s `farther`); any other
/// record as it is.
fn on_surfaces(rec: Arc<Recorded>) -> Arc<Recorded> {
    let demoted = |c: Cert| match c.claim {
        Claim::CurveToIntersection => Some(Cert {
            claim: Claim::CurveOnSurfaces,
            ..c
        }),
        _ => None,
    };
    let basis = match rec.basis {
        Basis::Certified(c) => demoted(c).map(Basis::Certified),
        Basis::Unproven(c) => demoted(c).map(Basis::Unproven),
        Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_) => None,
    };
    match basis {
        Some(basis) => Arc::new(Recorded {
            acc: rec.acc,
            basis,
        }),
        None => rec,
    }
}

/// Whether the linear part's determinant is negative, for a map proved regular.
///
/// The products of its entries leave the range of `f64` where the entries do not: at a scale below
/// about 1e-108 all are 0, and above about 1e103 the difference of two can be of infinities, no
/// number at all (#1460). So the image of each axis is first scaled by the power of two that takes
/// its largest entry to 1 or more and below 2: exact but for entries far below that one, and no
/// change of the sign.
///
/// The products are then no smaller than those of [`Affine::is_regular`], which scales all three
/// images by one power of two, and round by no more than it allows for. So where the sign could
/// be lost still, one row of the map so far above the others that the products vanish or the
/// images nearly in one plane, the map isn't proved regular and never comes here.
fn mirrors(a: &Affine) -> bool {
    let [x, y, z] = [a.x_axis(), a.y_axis(), a.z_axis()].map(|v| {
        let largest = v.to_array().iter().fold(0.0_f64, |m, c| m.max(c.abs()));
        // The exponent as stored, up to 2046. A subnormal's is 0: it is taken to 2^-51 or more.
        #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)] // 11 bits
        let stored = (largest.to_bits() >> 52) as i32;
        v * fmath::powi(2.0, 1023 - stored)
    });
    x.dot(y.cross(z)) < 0.0
}

/// The recorded bounds after the map.
struct Bounds {
    grow: f64,
    /// The map is a similarity: it scales every distance by `grow` exactly.
    similar: bool,
    zone: Length,
    /// `None`'s image where the map stretches: one record shared by every entity.
    widened_zone: Option<Arc<Recorded>>,
    /// What the map's arithmetic adds to a kept certificate.
    rounding: Rounding,
    /// The linear part is a signed permutation ([`signed_permutation`]).
    permutes: bool,
}

impl Bounds {
    fn new(a: &Affine, zone: Length) -> Option<Self> {
        let (grow, similar) = stretch(a);
        let rounding = Rounding::new(a, grow);
        let widened = zone * grow;
        let widened_zone = if grow > 1.0 {
            Some(Arc::new(Recorded {
                acc: Accuracy::new(widened)?,
                basis: Basis::Measured,
            }))
        } else {
            None
        };
        Some(Self {
            grow,
            similar,
            zone,
            widened_zone,
            rounding,
            permutes: signed_permutation(a),
        })
    }

    /// The image of an edge's or a vertex's record: [`Bounds::map_use`]'s for geometry the map
    /// carried exactly. An edge keeps it at any size (module docs, Accuracy). A vertex, which no
    /// integral reads, has no record where the map changed it and took it within the resolution
    /// (never for a Sampled or Deferred record: dropping it would read as a bound; never for a certificate
    /// a similarity keeps: the identity keeps it at any size, module docs). What a mended curve
    /// adds is charged before that is asked.
    fn map(
        &self,
        rec: Option<&Arc<Recorded>>,
        entity: Entity,
        mended: Option<f64>,
        reach: impl FnOnce() -> Option<Reach>,
    ) -> Result<Image> {
        let image = self.map_use(rec, entity, Carried::Exact, mended, reach)?;
        let changed = !matches!(entity, Entity::Edge(_))
            && rec.is_some_and(|r| self.grow != 1.0 || matches!(r.basis, Basis::Certified(_)));
        let stays = |r: &Arc<Recorded>| {
            !changed || r.beyond(self.zone) || matches!(r.basis, Basis::Certified(_))
        };
        Ok(Image {
            rec: image.rec.filter(stays),
            ..image
        })
    }

    /// A use's bound after the map, kept at any size: a use's `None` says its pcurve is exact
    /// (01 §2.1). A certificate stays one under a similarity where `carried` is
    /// [`Carried::Exact`] and `reach` gives the entity's reach (module docs): its bound then
    /// takes the map's arithmetic ([`Rounding::kept`]), and the surface image's own error
    /// where its definition is rebuilt from mapped data ([`Reach::own`]). `Overflow` naming
    /// `entity` where the scaled bound is not finite.
    ///
    /// `mended`: the entity reads a curve put back on a stop's line, which moved it by that much
    /// where the entity reads it (0 at an end that stayed). Any record there takes the map's
    /// arithmetic as a certificate does, and the move ([`charged`]); where that is not all the
    /// image can be off by, [`Image::covers`] is false (module docs, Ends at rest). `reach` is
    /// read only for these and for a certificate.
    fn map_use(
        &self,
        rec: Option<&Arc<Recorded>>,
        entity: Entity,
        carried: Carried,
        mended: Option<f64>,
        reach: impl FnOnce() -> Option<Reach>,
    ) -> Result<Image> {
        let Some(rec) = rec else {
            let rec = self.widened_zone.clone();
            return Ok(Image {
                allowed: self.reach(rec.as_ref()),
                rec,
                covers: mended.is_none(),
            });
        };
        // a zero beside a debt states no accuracy: the image is that of none, still owing
        if rec.stated().is_none() {
            let rec = match &self.widened_zone {
                Some(wide) => Arc::new(Recorded {
                    acc: wide.acc,
                    basis: rec.basis,
                }),
                None => Arc::clone(rec),
            };
            return Ok(Image {
                allowed: self.reach(Some(&rec)),
                rec: Some(rec),
                covers: mended.is_none(),
            });
        }
        let certified = matches!(rec.basis, Basis::Certified(_));
        let read = certified || mended.is_some();
        let kept_at = if self.similar && carried == Carried::Exact && read {
            reach()
        } else {
            None
        };
        let scaled = if let Some(r) = kept_at {
            let kept = |b: Length| Length::from_mm(self.rounding.kept(b.mm(), r));
            rebound(rec, rec.basis, kept, entity)?
        } else if self.grow == 1.0 && !certified {
            Arc::clone(rec)
        } else {
            let basis = match rec.basis {
                Basis::Certified(c) => Basis::Unproven(c),
                b @ (Basis::Unproven(_)
                | Basis::Measured
                | Basis::Stated
                | Basis::Sampled { .. }
                | Basis::Deferred { .. }
                | Basis::Decided { .. }
                | Basis::Several(_)) => b,
            };
            rebound(rec, basis, |b| b * self.grow, entity)?
        };
        Ok(Image {
            allowed: self.reach(Some(&scaled)),
            rec: Some(charged(scaled, mended.unwrap_or(0.0), entity)?),
            covers: mended.is_none() || kept_at.is_some(),
        })
    }

    /// The image of a crossing's run at a vertex whose image is `at` (#652): the images of its
    /// two walls, as a face on one gets it, and its length as a certificate's bound is kept
    /// ([`Rounding::kept`]) at the reach of the points and of the walls' frames. `None` under a
    /// map that is not a similarity, whose images are no cylinders, and where an image or the
    /// length is refused: the run is left out, which claims nothing.
    fn run(&self, r: &CrossingRun, a: &Affine) -> Option<CrossingRun> {
        if !self.similar {
            return None;
        }
        let walls = r.walls().map(Surface::Cylinder);
        let near = (r.at().to_vec().length() + r.length().mm()) * (1.0 + gamma(5.0));
        let [p, q] = [&walls[0], &walls[1]].map(|w| {
            let Ok((Surface::Cylinder(image), _)) = w.transformed(a) else {
                return None;
            };
            Some((image, surface_reach(w, near)?))
        });
        let ((p, near_p), (q, near_q)) = (p?, q?);
        let reach = Reach {
            at: near_p.max(near_q),
            own: 0.0,
        };
        let length = Length::from_mm(self.rounding.kept(r.length().mm(), reach));
        CrossingRun::new(a.apply(r.at()), [p, q], length)
    }

    /// The length a source's record `rec` states, scaled, and that with the images' rounding: its
    /// own length however small, not floored at the resolution as [`Bounds::reach`] is. Of a record
    /// that states none, or none, the resolution's.
    fn rounded(&self, rec: Option<&Arc<Recorded>>, r: Reach) -> [f64; 2] {
        let stated = rec.and_then(|r| r.stated());
        let from = stated.map_or(self.zone, Accuracy::length).mm();
        [from * self.grow, self.rounding.kept(from, r)]
    }

    /// `image`, the image of the record `source`, where the gap it stands for was `seen` on the
    /// images (row PF12855): the length scaled covers the exact image of the gap, and the images
    /// are rounded. Where what is seen comes within that rounding of the scaled length, as where a
    /// hole just touches a side face and the gap is the whole record, the record takes the rounding
    /// too ([`Bounds::rounded`]) and keeps its basis. Any other stays as it is, so a body scaled up
    /// and back holds the resolution again and not a last digit more. So does a record the gap
    /// passes by more than the rounding: the map did not do that, and `finish` judges it as before.
    /// A certificate has the rounding already, and a zero stays one: the rounding alone is nowhere
    /// near the resolution `finish` allows, and an operation may read whether there is a length.
    ///
    /// The points `seen` was read at only choose whether the rounding is added. They prove nothing
    /// of the gap between them.
    fn seen(
        &self,
        image: Option<Arc<Recorded>>,
        source: Option<&Arc<Recorded>>,
        (seen, r): (f64, Reach),
        entity: Entity,
    ) -> Result<Option<Arc<Recorded>>> {
        let proved = |i: &Arc<Recorded>| matches!(i.basis, Basis::Certified(_));
        let [scaled, full] = self.rounded(source, r);
        // no record is read as the resolution, however far down the map scales
        let least = if source.is_some_and(|s| s.stated().is_some()) {
            scaled
        } else {
            scaled.max(self.zone.mm())
        };
        let settled = scaled == 0.0 || image.as_ref().is_some_and(proved);
        if settled || seen <= least - (full - scaled) || seen > full {
            return Ok(image);
        }
        raised(image, full, entity).map(Some)
    }

    /// How far an image that was not measured can be off, from its source's record `rec`: the
    /// recorded length, or the resolution where that is more or there was none, scaled, both
    /// images' rounding and the move, which `r` holds. `r` reads the source's geometry.
    fn unmeasured(&self, rec: Option<&Arc<Recorded>>, r: Reach) -> f64 {
        self.rounding.kept(self.reach(rec).mm(), r)
    }

    /// A left-out feature's figures after the map `a` of the whole body, rounded up; `None` where
    /// one is not finite.
    ///
    /// - **Area.** A map stretches an area by at most the square of its largest stretch.
    /// - **Volume.** By its determinant: the cube of a similarity's scale. Any other map's is read
    ///   from its columns; the triple product's terms are at most the columns' lengths multiplied,
    ///   four times over, and the scale is at least each of those.
    /// - A signed permutation is an isometry exactly and keeps both as they are. No other map is
    ///   proved one: a turn whose sines and cosines are rounded has columns of length one only to
    ///   that rounding, as a scale near one has, and both take the scale they may have.
    fn removed(&self, r: &Removed, a: &Affine) -> Option<Removed> {
        if self.permutes {
            return Some(*r);
        }
        let s = self.rounding.scale * (1.0 + gamma(16.0));
        // Up by a step, so an underflow is no zero; what is zero stays so.
        let by = |x: f64, k: f64| if x > 0.0 { (x * k).next_up() } else { x };
        let area = by(by(r.area, s), s);
        let bound = if self.similar {
            by(by(by(r.bound, s), s), s)
        } else {
            let det = a.x_axis().dot(a.y_axis().cross(a.z_axis())).abs();
            by(
                r.bound,
                (det + gamma(32.0) * s * s * s) * (1.0 + gamma(4.0)),
            )
        };
        (area.is_finite() && bound.is_finite()).then_some(Removed {
            how: r.how,
            area,
            bound,
            owed: r.owed,
        })
    }

    /// The length a bound reaches: the recorded one, at least the resolution.
    fn reach(&self, rec: Option<&Arc<Recorded>>) -> Length {
        rec.map_or(self.zone, |r| r.acc.length().max(self.zone))
    }
}

/// What a draft did to the shape at a contact before a map ([`Draft::contact_edits`]).
struct ContactEdit {
    /// The feature's bound was left behind ([`super::outgrown`]).
    outgrown: bool,
    /// Every edge is still there, none took another in, and the contact's two walls are at each.
    known: bool,
    /// A face on each of the walls, in their order: whose surface is the wall once moved. Another
    /// face may stand at the edges too, so what is there after the move does not say which two they
    /// are.
    walls: Vec<FaceId>,
    /// How long each straight edge was when the bound was last known to hold ([`super::length_was`]).
    lengths: Vec<(EdgeId, f64)>,
}

/// A record's image ([`Bounds::map_use`]).
struct Image {
    rec: Option<Arc<Recorded>>,
    /// The length the source's record reaches scaled, before the move is charged, and at least
    /// the resolution.
    allowed: Length,
    /// Whether `rec` (none being the resolution's, or a use's exact pcurve's) covers all the
    /// map did to the entity. False only for one that reads a mended curve: it is then raised to
    /// the image's gap ([`raised`]).
    covers: bool,
}

/// `rec` with `basis`, its accuracy and its certificate's bound taken through `to`.
fn rebound(
    rec: &Recorded,
    basis: Basis,
    to: impl Fn(Length) -> Length,
    entity: Entity,
) -> Result<Arc<Recorded>> {
    let cert = |c: Cert| Cert {
        bound: to(c.bound),
        ..c
    };
    let basis = match basis {
        Basis::Certified(c) => Basis::Certified(cert(c)),
        Basis::Unproven(c) => Basis::Unproven(cert(c)),
        b @ (Basis::Measured
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Decided { .. }
        | Basis::Several(_)) => b,
    };
    let acc = Accuracy::new(to(rec.acc.length())).ok_or(TransformError::Overflow { entity })?;
    Ok(Arc::new(Recorded { acc, basis }))
}

/// An image's record charged with how far the image curve it reads was moved past the map's own
/// rounding ([`EdgeImage::moved`]): added to its accuracy and its certificate's bound, whatever
/// the basis, which stays.
fn charged(rec: Arc<Recorded>, moved: f64, entity: Entity) -> Result<Arc<Recorded>> {
    if moved == 0.0 {
        return Ok(rec);
    }
    let more = |b: Length| Length::from_mm((b.mm() + moved) * (1.0 + gamma(4.0)));
    rebound(&rec, rec.basis, more, entity)
}

/// `rec` no less than the image's `gap` (mm), its basis kept; a first record where there is none.
fn raised(rec: Option<Arc<Recorded>>, gap: f64, entity: Entity) -> Result<Arc<Recorded>> {
    let gap = Length::from_mm(gap);
    match rec {
        None => measured(gap, entity),
        Some(rec) if rec.acc.length() >= gap => Ok(rec),
        Some(rec) => rebound(&rec, rec.basis, |b| b.max(gap), entity),
    }
}

/// How far the ends of `image` over its edge's `interval` were moved past the map's own
/// rounding, of a curve moved by at most `moved`: read on the end's control point where the
/// curve is clamped and the edge ends there, and `moved` where not.
fn ends_moved(
    source: &Curve,
    image: &Curve,
    interval: Extent1d,
    a: &Affine,
    moved: f64,
) -> [f64; 2] {
    let (Curve::Nurbs(from), Curve::Nurbs(to)) = (source, image) else {
        return [moved; 2];
    };
    let (d, clamped) = (from.domain(), from.knot_vector().is_clamped());
    let read = |p: Option<&[f64; 3]>, q: Option<&[f64; 3]>, at_end: bool| match (p, q) {
        (Some(p), Some(q)) if clamped && at_end => {
            let off = (Point3::from(*q) - a.apply(Point3::from(*p))).length();
            (off * (1.0 + gamma(8.0))).min(moved)
        }
        _ => moved,
    };
    let (p, q) = (from.points(), to.points());
    [
        read(p.first(), q.first(), interval.min() == d.min()),
        read(p.last(), q.last(), interval.max() == d.max()),
    ]
}

/// A first record of `gap`. Measured: it is read on the image as built, and what the
/// entity had no record of before the map is not proved by it.
fn measured(gap: Length, entity: Entity) -> Result<Arc<Recorded>> {
    Recorded::measured(gap)
        .map(Arc::new)
        .ok_or(TransformError::Overflow { entity })
}

/// The gap of a use's lift from its edge's curve, from above, searched to a 64th of `zone`;
/// `None` where nothing bounds it.
fn lift_gap(
    surface: &Surface,
    on: &Curve2,
    curve: &Curve,
    over: Extent1d,
    zone: f64,
) -> Option<f64> {
    let (mut budget, stop) = (gap_budget(surface, on, curve, &over), Stop::new());
    let gap = certified_gap(surface, on, curve, &over, zone / 64.0, &mut budget, &stop).ok()?;
    Some(gap.upper()).filter(|g| g.is_finite())
}

/// How far the image of the use `u` of the face `f` stands from its edge's mended image curve
/// (mm): its lift's gap, measured on the images `surface` and `geom` ([`lift_gap`]). Where nothing
/// bounds that, what the use's record, or none, leaves it ([`Bounds::unmeasured`]), and no less
/// than `written`, the reach a pcurve made again keeps to.
fn use_gap(
    bounds: &Bounds,
    a: &Affine,
    (f, u): (&FaceRecord, &EdgeUse),
    (surface, geom): (&Surface, &UseGeom),
    image: &EdgeImage,
    written: Length,
) -> f64 {
    let found = match (geom, &image.shape) {
        (UseGeom::Pcurve { curve: on, .. }, EdgeShape::Curve { curve, interval }) => {
            lift_gap(surface, on, curve, *interval, bounds.zone.mm())
        }
        _ => None,
    };
    found.unwrap_or_else(|| {
        let off = bounds.reach(u.bound.as_ref()).mm();
        let points = (image.near + off) * (1.0 + gamma(1.0));
        // A procedural surface whose frames are not read is taken at the points alone.
        let r = Reach {
            at: surface_reach(&f.surface, points).unwrap_or(points),
            own: surface_own(&f.surface, a, points).unwrap_or(0.0) + image.moved,
        };
        bounds.unmeasured(u.bound.as_ref(), r).max(written.mm())
    })
}

/// The reach a use's pcurve is made to: the larger of the use's and the edge's own, scaled
/// (either can part it from the surface), and the move of the curve, once.
fn written_reach(remade: &Image, edge: &EdgeImage) -> Length {
    remade.allowed.max(edge.allowed) + Length::from_mm(edge.moved)
}

/// An edge's new geometry part, and how its parameter moved.
pub(super) struct EdgeImage {
    pub(super) id: EdgeId,
    pub(super) shape: EdgeShape,
    accuracy: Option<Arc<Recorded>>,
    pub(super) shift: ParamShift,
    /// How far the image curve was moved past the map's own rounding
    /// ([`Curve::transformed_within`]).
    moved: f64,
    /// How far each end of the edge was, at most that ([`ends_moved`]).
    ends_moved: [f64; 2],
    /// [`Image::allowed`] and [`Image::covers`] of the edge's record.
    allowed: Length,
    covers: bool,
    /// How far the source curve reaches ([`edge_reach`]), where the image was moved; else 0.
    near: f64,
}

impl EdgeImage {
    /// The edge `id` as it is, its geometry `g`: the image where nothing maps it. `zone` is the
    /// resolution.
    pub(super) fn still(id: EdgeId, g: &crate::record::EdgeGeom, zone: Length) -> Self {
        let allowed = g.accuracy.as_deref().map(|r| r.acc.length().max(zone));
        Self {
            id,
            shape: g.shape.clone(),
            accuracy: g.accuracy.clone(),
            shift: ParamShift::NONE,
            moved: 0.0,
            ends_moved: [0.0; 2],
            allowed: allowed.unwrap_or(zone),
            covers: true,
            near: 0.0,
        }
    }

    /// How far the curve was mended, where it was ([`Bounds::map_use`]).
    fn mended(&self) -> Option<f64> {
        (self.moved > 0.0).then_some(self.moved)
    }
}

#[derive(Default)]
struct Patch {
    faces: BTreeSet<FaceId>,
    edges: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
}

// Retain table order for both paths. In particular edge_image relies on
// increasing ids, including on bodies with vacant slots.
fn records<'a, I: Id + Ord + 'a, T>(
    table: &'a Table<I, T>,
    selected: Option<&'a BTreeSet<I>>,
) -> impl Iterator<Item = (I, &'a T)> {
    let all = selected
        .is_none()
        .then(|| table.iter())
        .into_iter()
        .flatten();
    let some = selected
        .into_iter()
        .flatten()
        .filter_map(|&id| Some((id, table.get(id)?)));
    all.chain(some)
}

impl Draft {
    /// Moves the whole body by `a`, in place: every vertex, edge and face mapped by its
    /// kind's edit, the topology kept, and under a mirror each face's sides swapped and each
    /// edge's radial order reversed (module docs). Recorded bounds scale with the map, the
    /// resolution taken from `doc` for those within it.
    ///
    /// The identity writes nothing. A [`Draft::finish`] after it reports every record the
    /// map moved as replaced with [`Touch::Geometry`](crate::Touch::Geometry).
    ///
    /// # Errors
    ///
    /// [`TransformError`], leaving the draft unchanged: a map not finite or not proved
    /// regular, an edge with no curve, and a record whose edit refuses the map, among them
    /// a procedural revolution under a map that is not a similarity (`map_not_similar`,
    /// unsupported).
    pub fn transform(&mut self, a: &Affine, doc: &Document) -> Result<()> {
        self.transform_records(a, *doc, None, &|| Ok(()))
    }

    /// [`Self::transform`], asking `stop` before each vertex, edge, face and edge use of a face: the
    /// move of a large body can be stopped while the new records are made. Each of them is made
    /// whole, and once all are made they are written without another question.
    ///
    /// # Errors
    ///
    /// As for [`Self::transform`], and [`TransformError::Stopped`] once `stop` is set. The draft is
    /// unchanged then too.
    pub fn transform_until(&mut self, a: &Affine, doc: &Document, stop: &Stop) -> Result<()> {
        self.transform_records(a, *doc, None, &|| {
            if stop.is_set() {
                Err(TransformError::Stopped)
            } else {
                Ok(())
            }
        })
    }

    /// Translate the given faces and their bounding edges and vertices once.
    /// As with other draft writes, the caller must reconnect the rest of the
    /// body before finishing. In particular, remake the uses of shared edges
    /// on the stationary surfaces and retrim edges ending on moved vertices.
    ///
    /// # Errors
    ///
    /// As for [`Self::transform`]. Only live faces in the selection are moved.
    pub fn translate_patch(
        &mut self,
        faces: &BTreeSet<FaceId>,
        delta: Vec3,
        doc: &Document,
    ) -> Result<()> {
        let mut selected = Patch::default();
        for &id in faces {
            let Some(f) = self.face(id) else { continue };
            selected.faces.insert(id);
            for u in f.uses() {
                let edge = u.record().edge;
                if selected.edges.insert(edge)
                    && let Some(e) = self.edge(edge)
                {
                    selected.vertices.extend(e.ends());
                }
            }
        }
        self.transform_records(&Affine::translation(delta), *doc, Some(&selected), &|| {
            Ok(())
        })
    }

    // Certificates read ALL incident edges, even across a moving
    // boundary. Ask for the stars together so a cold draft needs
    // at most one edge walk, not one per certified vertex.
    // The records at the ends of a mended curve (`mended`) are read like them.
    fn certified_reaches(
        &self,
        patch: Option<&Patch>,
        mended: &BTreeMap<VertexId, f64>,
    ) -> BTreeMap<VertexId, f64> {
        let mut reaches = records(&self.t.vertices, patch.map(|p| &p.vertices))
            .filter(|(id, v)| {
                v.accuracy.as_ref().is_some_and(|r| {
                    matches!(r.basis, Basis::Certified(_)) || mended.contains_key(id)
                })
            })
            .map(|(id, _)| (id, 0.0_f64))
            .collect::<BTreeMap<_, _>>();
        let ids = reaches.keys().copied().collect::<Vec<_>>();
        for e in self.touched.star(&self.t, &ids) {
            let Some(g) = self.t.edges.get(e) else {
                continue;
            };
            if let Some(near) = edge_reach(g) {
                for v in g.ends {
                    if let Some(r) = reaches.get_mut(&v) {
                        *r = r.max(near);
                    }
                }
            }
        }
        reaches
    }

    /// The records of `patch`, or all, mapped by `a`. `go_on` is asked before each is made, and what
    /// it refuses ends the move with the draft unchanged.
    fn transform_records(
        &mut self,
        a: &Affine,
        doc: Document,
        patch: Option<&Patch>,
        go_on: &dyn Fn() -> Result<()>,
    ) -> Result<()> {
        go_on()?;
        if *a == Affine::IDENTITY {
            return Ok(());
        }
        if !a.is_finite() {
            return Err(TransformError::MapNotFinite);
        }
        if !a.is_regular(0.0).is_yes() {
            return Err(TransformError::MapSingular);
        }
        if let Some(&edge) = self.pending.first() {
            return Err(TransformError::Pending { edge });
        }
        let mirror = mirrors(a);
        let zone = doc.resolution().zone();
        let bounds = Bounds::new(a, zone).ok_or(TransformError::MapNotFinite)?;

        // The faces that use an edge, as its radial fins name them.
        let faces_of = |e: EdgeId| {
            self.t
                .adjacency
                .get(e)
                .into_iter()
                .flat_map(|adj| adj.fins.iter().map(|fin| fin.face))
        };

        // The faces whose images are exact, read once each (only a signed permutation has
        // any).
        let exact_faces: BTreeSet<FaceId> = if bounds.permutes {
            // The intersection certificate also depends on stationary
            // faces using a boundary edge. Include these in the proof
            // without putting them in the set of transformed records.
            let incident: Option<BTreeSet<_>> =
                patch.map(|p| p.edges.iter().flat_map(|&e| faces_of(e)).collect());
            records(&self.t.faces, incident.as_ref())
                .map(|(id, f)| {
                    go_on()?;
                    Ok(exact_image(&f.surface, a).then_some(id))
                })
                .filter_map(Result::transpose)
                .collect::<Result<_>>()?
        } else {
            BTreeSet::new()
        };

        // Make every new record first: nothing is written unless all are made.
        let mut edges = records(&self.t.edges, patch.map(|p| &p.edges))
            .map(|(id, g)| {
                go_on()?;
                let overflow = || TransformError::Overflow { entity: id.into() };
                let (shape, shift, moved, ends_moved) = match &g.shape {
                    EdgeShape::Curve { curve, interval } => {
                        let (image, shift, moved) = curve
                            .transformed_within(a)
                            .map_err(|cause| TransformError::Curve { edge: id, cause })?;
                        let interval = shift.extent(*interval).ok_or_else(overflow)?;
                        let ends = if moved > 0.0 {
                            ends_moved(curve, &image, interval, a, moved)
                        } else {
                            [0.0; 2]
                        };
                        let curve = image;
                        (EdgeShape::Curve { curve, interval }, shift, moved, ends)
                    }
                    EdgeShape::Collapsed => (EdgeShape::Collapsed, ParamShift::NONE, 0.0, [0.0; 2]),
                };
                // The edge's claim reads its curve and its faces' surfaces near it (row PF4190):
                // both images' reach, and each surface image's own error. A collapsed edge has
                // no curve to build; its faces are read at its vertex.
                let reach = || {
                    let near = edge_reach(g).or_else(|| {
                        let v = self.t.vertices.get(g.ends[0])?;
                        Some(v.point.to_vec().length() * (1.0 + gamma(4.0)))
                    })?;
                    let off = g.accuracy.as_deref().map_or(0.0, |r| r.acc.length().mm());
                    let points = (near + off) * (1.0 + gamma(1.0));
                    let mut r = Reach { at: near, own: 0.0 };
                    for f in faces_of(id) {
                        let surface = &self.t.faces.get(f)?.surface;
                        r.at = r.at.max(surface_reach(surface, points)?);
                        r.own = r.own.max(surface_own(surface, a, points)?);
                    }
                    Some(r)
                };
                let mended = (moved > 0.0).then_some(moved);
                let image = bounds.map(g.accuracy.as_ref(), id.into(), mended, reach)?;
                // Where the two surfaces meet moves by up to their images' error over the
                // sine of their angle there, which no bound here reads: an intersection claim
                // holds only where both images are exact (row PF4190), and is otherwise kept
                // as the claim on each surface, which the bound above covers.
                let exact = bounds.permutes && faces_of(id).all(|f| exact_faces.contains(&f));
                let accuracy = if exact {
                    image.rec
                } else {
                    image.rec.map(on_surfaces)
                };
                let near = mended.and_then(|_| edge_reach(g)).unwrap_or(0.0);
                Ok(EdgeImage {
                    id,
                    shape,
                    accuracy,
                    shift,
                    moved,
                    ends_moved,
                    allowed: image.allowed,
                    covers: image.covers,
                    near,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        // The vertices at the ends of mended curves, and how far the most moved end there was.
        let mut at_vertex = BTreeMap::<VertexId, f64>::new();
        for e in edges.iter().filter(|e| e.moved > 0.0) {
            let ends = self.t.edges.get(e.id).map(|g| g.ends);
            for (v, moved) in ends.into_iter().flatten().zip(e.ends_moved) {
                let most = at_vertex.entry(v).or_insert(0.0);
                *most = most.max(moved);
            }
        }
        let mut reaches = None;
        // Those whose records are to be raised to their images' gaps, in table order.
        let mut open = Vec::new();
        let mut vertices = records(&self.t.vertices, patch.map(|p| &p.vertices))
            .map(|(id, v)| {
                go_on()?;
                let overflow = || TransformError::Overflow { entity: id.into() };
                let point = a.apply(v.point);
                if !point.is_finite() {
                    return Err(overflow());
                }
                // A vertex's claim reads its point and the ends of its edges' curves.
                let reach = || {
                    let point = v.point.to_vec().length() * (1.0 + gamma(4.0));
                    let near =
                        reaches.get_or_insert_with(|| self.certified_reaches(patch, &at_vertex));
                    let at = point.max(*near.get(&id)?);
                    Some(Reach { at, own: 0.0 })
                };
                let mended = at_vertex.get(&id).copied();
                let image = bounds.map(v.accuracy.as_ref(), id.into(), mended, reach)?;
                if !image.covers {
                    open.push(id);
                }
                let runs = (v.crossing_runs().iter())
                    .filter_map(|r| bounds.run(r, a))
                    .collect::<CrossingRuns>();
                Ok((id, point, image.rec, runs))
            })
            .collect::<Result<Vec<_>>>()?;
        let edge_image = |id: EdgeId| {
            edges
                .binary_search_by_key(&id, |e| e.id)
                .ok()
                .and_then(|i| edges.get(i))
        };
        // The least gap of a use's lift from an open edge's image, on each face.
        let mut lifts = BTreeMap::<(EdgeId, FaceId), f64>::new();
        // What the uses show of an edge's gap, each with the reach it was read at.
        let mut seen = BTreeMap::<EdgeId, Vec<(f64, Reach)>>::new();
        let faces = records(&self.t.faces, patch.map(|p| &p.faces))
            .map(|(id, f)| {
                go_on()?;
                // A surface of revolution under a map that is not a similarity: its exact
                // NURBS image over the box of its uses, in the same uv (module docs, Refit).
                let (surface, uv, refit) = match f.surface.transformed(a) {
                    Ok((s, uv)) => (s, uv, false),
                    Err(SurfaceError::NotSimilar) => {
                        (refit_image(id, f, a)?, UvMap::IDENTITY, true)
                    }
                    Err(cause) => return Err(TransformError::Surface { face: id, cause }),
                };
                let [[p, q], [r, s]] = uv.matrix();
                let swap = mirror != (p * s - q * r < 0.0);
                // perf: a NURBS face's points are walked once, not once a use.
                let hull = OnceCell::new();
                let reach_of = |near: f64| match &f.surface {
                    Surface::Nurbs(_) => {
                        let far = *hull.get_or_init(|| surface_reach(&f.surface, 0.0));
                        far.map(|far| far.max(near * (1.0 + gamma(4.0))))
                    }
                    other => surface_reach(other, near),
                };
                let loops = f
                    .loops
                    .iter()
                    .map(|l| {
                        let uses = l
                            .uses
                            .iter()
                            .map(|u| {
                                go_on()?;
                                let image =
                                    edge_image(u.edge).ok_or(TransformError::MissingEdge {
                                        face: id,
                                        edge: u.edge,
                                    })?;
                                // The reach a made pcurve keeps to reads the use's bound as
                                // a pcurve made again takes it (the certificate is kept
                                // only where the pcurve was carried exactly).
                                let remade = bounds.map_use(
                                    u.bound.as_ref(),
                                    u.edge.into(),
                                    Carried::Remade,
                                    image.mended(),
                                    || None,
                                )?;
                                // The use's claim reads the edge's curve and the face's
                                // surface near it: both images' reach. A pole's use reads
                                // the surface at its point.
                                let near = || {
                                    let near = match &u.geom {
                                        UseGeom::Point(p) => f.surface.point(*p).to_vec().length(),
                                        UseGeom::Pcurve { .. } => {
                                            edge_reach(self.t.edges.get(u.edge)?)?
                                        }
                                    };
                                    // The surface's points at the use lie within the use's
                                    // bound of the curve.
                                    let off =
                                        u.bound.as_deref().map_or(0.0, |r| r.acc.length().mm());
                                    Some((near + off) * (1.0 + gamma(1.0)))
                                };
                                // A length that is no certificate on the image is held to what
                                // the images show ([`Bounds::seen`]); a mended curve's is
                                // measured below.
                                let states = |r: Option<&Arc<Recorded>>| {
                                    r.is_some_and(|r| r.stated().is_some())
                                };
                                let of_edge =
                                    self.t.edges.get(u.edge).and_then(|g| g.accuracy.as_ref());
                                // perf: nine points of the pcurve, the face and the edge a use,
                                // only where a record was made: a part of 9 faces that was
                                // scaled before takes about 8 us more for the next map, of
                                // some 45 us with `finish`.
                                let looked = if bounds.similar
                                    && image.mended().is_none()
                                    && (states(u.bound.as_ref()) || states(of_edge))
                                {
                                    near().map(|near| {
                                        // a rigid motion keeps the uv
                                        let near = if near_identity(&uv) {
                                            near
                                        } else {
                                            near.max(trim_reach(&u.geom))
                                        };
                                        // A procedural surface whose frames are not read is
                                        // taken at the points alone.
                                        Reach {
                                            at: reach_of(near).unwrap_or(near),
                                            own: surface_own(&f.surface, a, near).unwrap_or(0.0),
                                        }
                                    })
                                } else {
                                    None
                                };
                                let mut written = written_reach(&remade, image);
                                if let Some(r) = looked {
                                    // each source's own length and its images' rounding
                                    let [_, of_use] = bounds.rounded(u.bound.as_ref(), r);
                                    let [_, of_edge] = bounds.rounded(of_edge, r);
                                    let most = of_use.max(of_edge);
                                    written = written.max(Length::from_mm(most));
                                }
                                // `pcurve_of` reads the approximation tolerance, half the zone.
                                // A reach is at least the zone, so the fallback to the document's
                                // resolution never fires.
                                let res = Resolution::new(written * 2.0)
                                    .unwrap_or_else(|| doc.resolution());
                                let (geom, carried) = if refit {
                                    (refit_use(id, u, image)?, Carried::Exact)
                                } else {
                                    use_image(id, u, image, &surface, &uv, Some(a), res)?
                                };
                                let entity = u.edge.into();
                                let kept = match carried {
                                    Carried::Exact => {
                                        let reach = || {
                                            let points = near()?;
                                            Some(Reach {
                                                at: reach_of(points)?,
                                                own: surface_own(&f.surface, a, points)?,
                                            })
                                        };
                                        bounds.map_use(
                                            u.bound.as_ref(),
                                            entity,
                                            carried,
                                            image.mended(),
                                            reach,
                                        )?
                                    }
                                    Carried::Remade | Carried::Rounded => remade,
                                };
                                let mut bound = kept.rec;
                                if !kept.covers || !image.covers {
                                    let images = (&surface, &geom);
                                    let gap = use_gap(&bounds, a, (f, u), images, image, written);
                                    let least = lifts.entry((u.edge, id)).or_insert(f64::INFINITY);
                                    *least = least.min(gap);
                                    if !kept.covers {
                                        bound = Some(raised(bound, gap, entity)?);
                                    }
                                }
                                let open = |r: Option<&Arc<Recorded>>| {
                                    states(r)
                                        && r.is_some_and(|r| {
                                            !matches!(r.basis, Basis::Certified(_))
                                        })
                                };
                                if let Some(r) = looked
                                    && (open(bound.as_ref()) || open(image.accuracy.as_ref()))
                                {
                                    let gap = (seen_gap(&surface, &geom, &image.shape), r);
                                    bound = bounds.seen(bound, u.bound.as_ref(), gap, entity)?;
                                    seen.entry(u.edge).or_default().push(gap);
                                }
                                let mut out = EdgeUse::new(u.edge, u.sense, geom);
                                out.bound = bound;
                                Ok(out)
                            })
                            .collect::<Result<Vec<_>>>()?;
                        Ok(LoopRecord::new(uses))
                    })
                    .collect::<Result<Vec<_>>>()?;
                let sides = if swap {
                    [f.sides[1], f.sides[0]]
                } else {
                    f.sides
                };
                // Where the face was made, on the image surface: its box mapped by the
                // `UvMap` (an affine map of uv, so the box of its corners' images).
                let made = f.made_box().filter(|_| !refit).and_then(|b| {
                    let [[p, q], [r, s]] = uv.matrix();
                    let [cu, cv] = uv.offset();
                    let corners = [
                        (b.x_min(), b.y_min()),
                        (b.x_max(), b.y_min()),
                        (b.x_min(), b.y_max()),
                        (b.x_max(), b.y_max()),
                    ]
                    .map(|(x, y)| (p * x + q * y + cu, r * x + s * y + cv));
                    let lo = corners.iter().fold((f64::INFINITY, f64::INFINITY), |m, c| {
                        (m.0.min(c.0), m.1.min(c.1))
                    });
                    let hi = corners
                        .iter()
                        .fold((f64::NEG_INFINITY, f64::NEG_INFINITY), |m, c| {
                            (m.0.max(c.0), m.1.max(c.1))
                        });
                    Extent2d::from_bounds(lo.0, lo.1, hi.0, hi.1)
                });
                let mut record = FaceRecord::new(surface, sides, loops);
                record.made_over = made.map(|b| Arc::new(MadeOver::new(record.surface.clone(), b)));
                Ok((id, record))
            })
            .collect::<Result<Vec<_>>>()?;

        // The vertices' gaps, from the ends of every edge there, read before the edges change.
        let mut gaps = BTreeMap::<VertexId, f64>::new();
        for e in self.touched.star(&self.t, &open) {
            go_on()?;
            let (Some(image), Some(g)) = (edge_image(e), self.t.edges.get(e)) else {
                continue;
            };
            let EdgeShape::Curve { curve, interval } = &image.shape else {
                continue;
            };
            for (v, t) in g.ends.into_iter().zip([interval.min(), interval.max()]) {
                let found = vertices.binary_search_by_key(&v, |x| x.0).ok();
                if open.binary_search(&v).is_ok()
                    && let Some((_, point, ..)) = found.and_then(|i| vertices.get(i))
                {
                    let gap = vertex_curve_gap(*point, curve, t)
                        .map_err(|_| TransformError::Overflow { entity: v.into() })?;
                    let most = gaps.entry(v).or_insert(0.0);
                    *most = most.max(gap.upper());
                }
            }
        }
        for (id, _, accuracy, _) in &mut vertices {
            if let Some(&gap) = gaps.get(id)
                && (accuracy.is_some() || gap > zone.mm())
            {
                *accuracy = Some(raised(accuracy.take(), gap, (*id).into())?);
            }
        }
        // An edge's gap is the largest over its faces of the least of a use's lift there, which
        // bounds the curve's from the face. A face the map does not move (a patch's neighbour)
        // is not measured.
        for e in edges.iter_mut().filter(|e| !e.covers) {
            let slack = || {
                let rec = self.t.edges.get(e.id).and_then(|g| g.accuracy.as_ref());
                let r = Reach {
                    at: e.near,
                    own: e.moved,
                };
                bounds.unmeasured(rec, r)
            };
            let gap = faces_of(e.id)
                .map(|f| lifts.get(&(e.id, f)).copied().unwrap_or_else(slack))
                .fold(0.0, f64::max);
            if e.accuracy.is_some() || gap > zone.mm() {
                e.accuracy = Some(raised(e.accuracy.take(), gap, e.id.into())?);
            }
        }

        // An edge's record is its curve's distance from its faces, which a lift is no nearer than. It
        // takes the rounding of its own length alone, whatever its uses record, and gets no first
        // record from a use.
        for e in edges.iter_mut().filter(|e| e.accuracy.is_some()) {
            for &gap in seen.get(&e.id).into_iter().flatten() {
                let was = self.t.edges.get(e.id).and_then(|g| g.accuracy.as_ref());
                e.accuracy = bounds.seen(e.accuracy.take(), was, gap, e.id.into())?;
            }
        }

        // The figures of what was left out, of the whole body.
        let removed = match &self.t.left_out {
            Some(left) if patch.is_none() => (left.removed.iter().enumerate())
                .map(|(feature, r)| {
                    let overflow = TransformError::RemovedOverflow { feature };
                    bounds.removed(r, a).ok_or(overflow)
                })
                .collect::<Result<Vec<_>>>()?,
            _ => Vec::new(),
        };

        // What the draft did to the shape at each contact before this map, read before it is written.
        let edits = self.contact_edits(zone.mm());

        // How large the numbers are that the images are made of, and which edges were too short with them.
        let [x, y, z] = crate::check::farthest_vertex(&self.t);
        let axes =
            [(x, Vec3::X), (y, Vec3::Y), (z, Vec3::Z)].map(|(most, n)| a.apply_vec(n) * most);
        // on each axis, the largest of the four terms an image's coordinate is the sum of
        let terms = axes
            .into_iter()
            .chain([a.apply(Point3::ORIGIN).to_vec()])
            .fold([0.0_f64; 3], |[x, y, z], v| {
                [x.max(v.x.abs()), y.max(v.y.abs()), z.max(v.z.abs())]
            });
        let before = self.short_before(doc.resolution());

        // Write them, through the writes that log each record and reset its cells. Nothing ends the
        // move from here on.
        go_on()?;
        for (id, point, accuracy, runs) in vertices {
            if let Some(v) = self.vertex_mut(id) {
                v.point = point;
                v.accuracy = accuracy;
                v.set_crossing_runs(runs);
            }
        }
        for e in edges {
            if let Some(g) = self.edge_mut(e.id) {
                g.shape = e.shape;
                g.accuracy = e.accuracy;
            }
            if mirror {
                self.touched.fins(&self.t, e.id);
            }
            if mirror && let Some(adj) = self.t.adjacency.get_mut(e.id) {
                adj.fins.reverse();
            }
        }
        for (id, record) in faces {
            self.put_face(id, record);
        }
        self.move_left_out(a, removed, &bounds, &edits, patch);
        self.record_rounding_of_map(&before, terms, doc.resolution());
        Ok(())
    }

    /// What the draft did, so far, to the shape at each contact of what it left out, in their order.
    fn contact_edits(&self, reach: f64) -> Vec<ContactEdit> {
        let (t, log) = (&self.t, &self.log);
        let as_noted = |x: &Along, e: EdgeId| {
            let walls = || x.supported(&surfaces_at(&[e], &t.adjacency, &t.faces));
            t.edges.get(e).is_some() && !log.took_in(e.into()) && walls()
        };
        let face_on = |x: &Along, w: &Surface| {
            let fins = x.edges.iter().filter_map(|&e| t.adjacency.get(e));
            let mut at = fins.flat_map(|adj| adj.fins.iter().map(|fin| fin.face));
            at.find(|&f| t.faces.get(f).is_some_and(|r| r.surface == *w))
        };
        let edit = |x: &Along| ContactEdit {
            outgrown: super::outgrown(x, t, log, reach),
            known: x.edges.iter().all(|&e| as_noted(x, e)),
            walls: x.walls.iter().filter_map(|w| face_on(x, w)).collect(),
            lengths: (x.edges.iter())
                .filter_map(|&e| {
                    let now = || t.edges.get(e).and_then(super::length);
                    Some((e, super::length_was(x, e, log).or_else(now)?))
                })
                .collect(),
        };
        t.along().iter().map(edit).collect()
    }

    /// Moves what the body left out (PF6251) with the records just moved by `a`: the figures to
    /// `removed` (of a whole body), and each contact with its walls.
    ///
    /// - **The whole body, by a similarity**, or a patch that holds every face at a contact's edges:
    ///   the feature is the same one moved, and its contact, figures and walls go on together.
    /// - **Any other map.** A volume scales by its determinant, but nothing says how wide the
    ///   feature stands on a wall stretched one way: its contact is dropped, so no later operation
    ///   takes its record for filled.
    /// - **A patch that takes some of a contact's edges or faces.** The walls no longer stand as
    ///   the figures read them: the contact is dropped and the body owes the figure
    ///   ([`Owed::LensBound`](scx_num::cert::Owed::LensBound)). A contact it does not touch stays.
    ///
    /// The map writes every record at a contact, so the draft's log no longer tells an edit of its
    /// shape from the move. The body therefore owes the figure here for what the draft did before
    /// (`edits`), and a contact that goes on takes what it stood at with it ([`Stood`]), for what the
    /// draft does after. Where an edge of it is gone, took another in or lost a wall, what the edit
    /// was is not certain: the body owes the figure and the contact is dropped.
    fn move_left_out(
        &mut self,
        a: &Affine,
        removed: Vec<Removed>,
        bounds: &Bounds,
        edits: &[ContactEdit],
        patch: Option<&Patch>,
    ) {
        let Some(left) = &mut self.t.left_out else {
            return;
        };
        if patch.is_none() {
            left.removed = removed;
        }
        // An operand's contacts are read on the finished body's edges in that operand's space.
        left.carried.clear();
        let (faces, adjacency) = (&self.t.faces, &self.t.adjacency);
        let mut owes = false;
        let along = (left.along().iter().zip(edits)).filter_map(|(x, edit)| {
            let whole = match patch {
                None => bounds.similar,
                Some(p) => {
                    let mut at = (x.edges.iter())
                        .filter_map(|&e| adjacency.get(e))
                        .flat_map(|adj| adj.fins.iter().map(|fin| p.faces.contains(&fin.face)));
                    let all = at.clone().all(|x| x);
                    if !all && !at.any(|x| x) && !x.edges.iter().any(|e| p.edges.contains(e)) {
                        return Some(x.clone());
                    }
                    owes |= !all;
                    all
                }
            };
            owes |= edit.outgrown || !edit.known;
            let piece = LinePiece::new(x.piece.ends().map(|p| a.apply(p)))
                .filter(|_| whole && edit.known)?;
            let scaled = |&(e, was): &(EdgeId, f64)| (e, was * bounds.rounding.scale);
            let at: BTreeSet<FaceId> = (x.edges.iter())
                .filter_map(|&e| adjacency.get(e))
                .flat_map(|adj| adj.fins.iter().map(|fin| fin.face))
                .collect();
            // Noted where no face was yet: the walls are read now, as they are when it is noted.
            let walls = if x.walls.is_empty() {
                surfaces_at(&x.edges, adjacency, faces)
            } else {
                let on = edit.walls.iter().filter_map(|&f| faces.get(f));
                on.map(|r| r.surface.clone()).collect()
            };
            if !walls.is_empty() && walls.len() != 2 {
                return None;
            }
            let stood = Stood {
                lengths: edit.lengths.iter().map(scaled).collect(),
                faces: (at.into_iter())
                    .filter_map(|f| Some((f, faces.get(f)?.surface.clone())))
                    .collect(),
            };
            Some(Along {
                feature: x.feature,
                piece,
                edges: x.edges.clone(),
                walls,
                stood: Some(Box::new(stood)),
            })
        });
        let along = along.collect();
        left.set_along(along);
        if owes {
            self.t.note(super::LENS_OWED);
        }
    }

    /// Puts `record` in the face's place as [`Draft::face_mut`] writes it, logged, with fresh
    /// cells, but without copying the record it replaces.
    fn put_face(&mut self, id: FaceId, record: FaceRecord) {
        self.touched.face(&self.t, id);
        if let Some(face) = self.t.faces.get_mut(id) {
            self.log.face_written(id, face);
            *face = Arc::new(record);
        }
    }
}

/// How a use's pcurve came through the map.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Carried {
    /// Kept, or mapped by a `UvMap` that multiplies exactly ([`exact_uv`]) (or onto the
    /// moved parameter): `S'(p'(t)) = A S(p(t))`.
    Exact,
    /// Mapped by a `UvMap` whose products round (a scale that is not a power of two): the
    /// pcurve's coefficients moved by their rounding, which no bound here covers (row
    /// PF4190), so a certificate is kept as for a pcurve made again.
    Rounded,
    /// Made again by `pcurve_of` on the moved curve and surface.
    Remade,
}

/// A use's image in its moved face's uv (module docs, Parameters), and how it was carried.
/// `map` is the body's map where the edit moves the space (a transform), `None` where it
/// keeps it (a sheet reversed).
pub(super) fn use_image(
    face: FaceId,
    u: &EdgeUse,
    edge: &EdgeImage,
    surface: &Surface,
    uv: &UvMap,
    map: Option<&Affine>,
    res: Resolution,
) -> Result<(UseGeom, Carried)> {
    let kind = || TransformError::PcurveKind { face, edge: u.edge };
    // A pcurve or point mapped by `uv` is its exact image where `uv` multiplies exactly
    // (row PF4190); otherwise its coefficients are rounded, by a part this does not bound.
    let mapped_by = if exact_uv(uv) {
        Carried::Exact
    } else {
        Carried::Rounded
    };
    let (curve, interval) = match &u.geom {
        UseGeom::Point(p) => return Ok((UseGeom::Point(uv.apply(*p)), mapped_by)),
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let unshifted = edge.shift == ParamShift::NONE;
    if unshifted && near_identity(uv) {
        return Ok((u.geom.clone(), Carried::Exact));
    }
    if unshifted && let Curve2::Line(l) = curve {
        let [[p, q], [r, s]] = uv.matrix();
        let d = l.direction();
        let line = Line2::new(
            uv.apply(l.origin()),
            Vec2::new(p * d.x + q * d.y, r * d.x + s * d.y),
        )
        .map_err(|cause| TransformError::Curve {
            edge: u.edge,
            cause,
        })?;
        return Ok((
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval,
            },
            mapped_by,
        ));
    }
    if unshifted && let Some(mapped) = mapped(curve, uv, &surface.domain()) {
        return Ok((
            UseGeom::Pcurve {
                curve: mapped,
                interval,
            },
            mapped_by,
        ));
    }
    if unshifted
        && let (Curve2::OnChart(on), Some(a)) = (curve, map)
        && let Some(made) =
            on_chart_image(on, surface, uv, a).map_err(|cause| TransformError::Curve {
                edge: u.edge,
                cause,
            })?
    {
        return Ok((
            UseGeom::Pcurve {
                curve: Curve2::OnChart(Arc::new(made)),
                interval,
            },
            Carried::Remade,
        ));
    }
    let EdgeShape::Curve {
        curve: moved,
        interval: over,
    } = &edge.shape
    else {
        return Err(kind());
    };
    let made = pcurve_of(moved, surface, *over, res).map_err(|cause| TransformError::Pcurve {
        face,
        edge: u.edge,
        cause,
    })?;
    let at = uv.apply(start(curve, interval, u.sense));
    let made = aligned(made, *over, u.sense, at, &surface.domain()).ok_or_else(kind)?;
    Ok((
        UseGeom::Pcurve {
            curve: made,
            interval: *over,
        },
        Carried::Remade,
    ))
}

/// An exact pcurve's image under a similarity `a` (row PF4213): its 3-D curve mapped by `a`
/// seen through the image surface's chart, the lift's reference mapped by `uv`
/// ([`OnChart::carried`](scx_curve::OnChart::carried)). The chart's inverse follows the
/// surface's map, `chart'⁻¹(A p) = uv(chart⁻¹(p))`, so this is the pcurve `pcurve_of` would
/// make on the moved curve and surface, with the old lift carried over rather than found
/// again; `pcurve_of` has no closed form for some curves the old pcurve was made for (a
/// traced NURBS curve on a cylinder, `NoClosedForm`). It reads the curve through the chart
/// as a made pcurve does, so it is carried as [`Carried::Remade`]. `None` (made again by
/// `pcurve_of`) where the map shifts the 3-D curve's parameter, the image surface has no
/// chart, `uv` has a shear or an offset (a plane under a map that is not a similarity), or a
/// plane's pcurve is held in another frame than the face's, as a placement before this one that
/// kept the pcurve leaves it, and the map is not a similarity (rows PF7850, PF12856).
fn on_chart_image(
    on: &OnChart,
    surface: &Surface,
    uv: &UvMap,
    a: &Affine,
) -> core::result::Result<Option<OnChart>, CurveError> {
    let [[_, q], [r, _]] = uv.matrix();
    let Some(chart) = surface.chart() else {
        return Ok(None);
    };
    if q != 0.0 || r != 0.0 || uv.offset() != [0.0, 0.0] {
        return Ok(None);
    }
    // A previous rigid motion with identity UV kept this pcurve
    // verbatim. Its embedded curve and inverse chart still live in
    // that earlier frame. Carry them together, using only the image
    // surface's sizes. Pairing the old curve with the current face's
    // frame would apply the earlier motion to just one of them.
    let Some((frame, handedness)) = on.chart().frame().transformed(a) else {
        return Ok(None);
    };
    let even = || square_and_even(&[a.x_axis(), a.y_axis(), a.z_axis()]);
    if matches!(surface, Surface::Plane(_)) && frame != *chart.frame() && !even() {
        // Even equal scales in the image plane say nothing about
        // a shear along its normal acting on the earlier frame.
        // Rebuild on the placed plane from the actual moved edge.
        // A similarity scales every plane alike, so the curve and its
        // frame go together. Rebuilt it could be refused: an arc that
        // stands off the plane within the edge's bound, as where a hole
        // touches a side, has no closed form there.
        return Ok(None);
    }
    let sense = match handedness {
        Sense::Forward => on.chart().sense(),
        Sense::Reversed => on.chart().sense().reversed(),
    };
    let chart = scx_curve::Chart::new(frame, sense, chart.kind())?;
    let (curve, shift) = on.curve().transformed(a)?;
    if shift != ParamShift::NONE {
        return Ok(None);
    }
    on.carried(curve, chart, |p| uv.apply(p)).map(Some)
}

/// `uv` applied to `curve` where the image is of the same kind with the same parameter
/// (FU1, 63 §6.12 open question 2), for an edge whose parameter the map kept: then the image
/// pcurve is `uv ∘ p`, exactly as for a line, and needs no `pcurve_of`.
///
/// - A circle, an ellipse or a hyperbola's branch under a scale `(±k, ±k)`, `k > 0` (a plane
///   under a similarity; a face turned over, `(1, -1)`, row PF5391): the centre mapped, the
///   semi-axes times `k`, the x axis mapped and scaled back by `k`, and the sense flipped where
///   the map mirrors (`p s < 0`). With `D` the map, `D y = k y'` for the image frame's y when
///   the signs agree (`D = ±k I`) and `-k y'` when they differ, so the image of
///   `c + a cos t x ± b sin t y` is `D c + k a cos t x' ± (∓) k b sin t y'` at the same `t`.
/// - An angle line or an angle wave under a diagonal map (a cylinder's `(k, k)`, a cone's
///   `(1, k)`): the angle coordinate keeps its angle, on the new surface's arcs, when its
///   scale is the ratio of the new period to the old to [`SIMILAR`] and it has no offset; the
///   other coordinate is mapped as a line's.
/// - A NURBS pcurve under a diagonal map with no offset (a cylinder's `(k, k)`, a cone's
///   `(1, k)`, a plane's `(k, k)` under a similarity, a NURBS face turned over by
///   [`Draft::turn_over`](super::Draft::turn_over)): its control points scaled, the image
///   of the curve under the map (row PF4213).
///
/// `None` for anything else (a parabola, whose parameter a scale stretches, so its edge is
/// shifted; a NURBS pcurve under a map with an offset; a map with a shear), which
/// `pcurve_of` makes again.
fn mapped(curve: &Curve2, uv: &UvMap, domain: &UvDomain) -> Option<Curve2> {
    let [[p, q], [r, s]] = uv.matrix();
    if q != 0.0 || r != 0.0 {
        return None;
    }
    let [cu, cv] = uv.offset();
    // A scale by `k` in each direction, either mirrored: a conic keeps its kind and parameter.
    let k = p.abs();
    let conformal = k == s.abs() && k > 0.0;
    let placed = |frame: &Frame2, sense: Sense| -> Option<(Frame2, Sense)> {
        let x = frame.x().as_vec();
        let x = Vec2::new(p.signum() * x.x, s.signum() * x.y);
        let frame = Frame2::from_axis(uv.apply(frame.origin()), x).ok()?;
        let sense = if p * s < 0.0 {
            flip_sense(sense)
        } else {
            sense
        };
        Some((frame, sense))
    };
    match curve {
        Curve2::Circle(c) if conformal => {
            let (frame, sense) = placed(c.frame(), c.sense())?;
            Circle2::new(frame, c.radius() * k, sense)
                .ok()
                .map(Curve2::Circle)
        }
        Curve2::Ellipse(e) if conformal => {
            let (frame, sense) = placed(e.frame(), e.sense())?;
            Ellipse2::new(frame, e.semi_x() * k, e.semi_y() * k, sense)
                .ok()
                .map(Curve2::Ellipse)
        }
        Curve2::Hyperbola(h) if conformal => {
            let (frame, sense) = placed(h.frame(), h.sense())?;
            Hyperbola2::new(frame, h.semi_x() * k, h.semi_y() * k, sense)
                .ok()
                .map(Curve2::Hyperbola)
        }
        Curve2::AngleLine(l) => {
            let (scale, shift, other, at, period) = match l.axis() {
                AngleAxis::U => (p, cu, s, cv, domain.u.period()),
                AngleAxis::V => (s, cv, p, cu, domain.v.period()),
            };
            let arcs = rescaled(l.arcs(), scale, shift, period)?;
            AngleLine2::new(
                arcs,
                l.axis(),
                l.start(),
                l.sense(),
                other * l.other() + at,
                other * l.rate(),
            )
            .ok()
            .map(Curve2::AngleLine)
        }
        // The map's coordinate is a spline's own parameter: kept only where the map leaves
        // it as it is.
        Curve2::BoostLine(l) => {
            let (scale, shift, other, at) = match l.axis() {
                AngleAxis::U => (p, cu, s, cv),
                AngleAxis::V => (s, cv, p, cu),
            };
            if scale != 1.0 || shift != 0.0 {
                return None;
            }
            BoostLine2::new(
                l.boosts(),
                l.axis(),
                l.start(),
                l.sense(),
                other * l.other() + at,
                other * l.rate(),
            )
            .ok()
            .map(Curve2::BoostLine)
        }
        Curve2::AngleWave(w) => {
            let arcs = rescaled(w.arcs(), p, cu, domain.u.period())?;
            let (ac, asin) = w.amplitudes();
            AngleWave2::new(
                arcs,
                w.start(),
                w.sense(),
                s * w.mean() + cv,
                s * ac,
                s * asin,
            )
            .ok()
            .map(Curve2::AngleWave)
        }
        // Each coordinate scaled (a cylinder's arc length and height, a cone's height, a
        // plane's two under a similarity; row PF4213) or kept or negated (a face turned over,
        // `Draft::turn_over`, row `PF3566`): the control points and a rational curve's stored
        // homogeneous points are multiplied as they are (`NurbsCurve::scaled`), so the image
        // is the old pcurve's to one rounding of each coefficient, and exact, bit for bit,
        // where the scales are signed powers of two ([`exact_uv`]).
        Curve2::Nurbs(n) if [cu, cv] == [0.0; 2] => scaled_trim(n, [p, s], exact_uv(uv))
            .map(Arc::new)
            .map(Curve2::Nurbs),
        _ => None,
    }
}

/// A rounded change of parameter can scale Cartesian points and homogeneous
/// numerators to a pair that neither of the two record encodings represents.
/// Preserve the evaluated rational polynomial (all numerators and weights)
/// and derive the Cartesian cache only if neither encoding is exact.
fn scaled_trim(
    net: &scx_nurbs::NurbsCurve<2>,
    factors: [f64; 2],
    exact: bool,
) -> Option<scx_nurbs::NurbsCurve<2>> {
    let image = net.scaled(factors)?;
    if !exact && let (Some(w), Some(h)) = (image.weights(), image.weighted_points()) {
        let pairs = h.iter().zip(w).zip(image.points());
        let cartesian = pairs.clone().all(|((q, t), a)| {
            a.iter()
                .zip(q)
                .all(|(x, y)| (x * t).to_bits() == y.to_bits())
        });
        if !cartesian
            && !pairs.clone().all(|((q, t), a)| {
                a.iter()
                    .zip(q)
                    .all(|(x, y)| (y / t).to_bits() == x.to_bits())
            })
        {
            return scx_nurbs::NurbsCurve::from_homogeneous(
                image.knot_vector().clone(),
                h.to_vec(),
                w.to_vec(),
            )
            .ok();
        }
    }
    Some(image)
}

/// The arcs of the new surface's angle direction, where the map scales that coordinate by
/// `scale` with no offset, and that is the ratio of its new period to the old (a turn), or
/// one (the coordinate kept).
fn rescaled(arcs: Arcs, scale: f64, shift: f64, period: Option<f64>) -> Option<Arcs> {
    if shift != 0.0 {
        return None;
    }
    // The angle coordinate left as it is (a face turned over along its other direction, row
    // PF5391, on a surface whose domain carries no period, as a procedural blend's): the
    // same arcs.
    if scale == 1.0 {
        return Some(arcs);
    }
    if !arcs.is_turn() {
        return (scale == 1.0 && period.is_none()).then_some(arcs);
    }
    let period = period?;
    ((scale * arcs.length() - period).abs() <= SIMILAR * period).then(|| Arcs::turn(period))
}

/// Whether `uv` maps every coordinate exactly: no shear and no offset, and each scale a
/// signed power of two, so every coefficient it multiplies is moved to the bit. (A product
/// under the smallest normal number can round, by at most `2^-1074`, which the doubled
/// rounding of [`Rounding::kept`] covers many times over.)
fn exact_uv(uv: &UvMap) -> bool {
    let [[p, q], [r, s]] = uv.matrix();
    let power_of_two = |x: f64| x.is_normal() && x.abs().to_bits() & ((1_u64 << 52) - 1) == 0;
    q == 0.0 && r == 0.0 && uv.offset() == [0.0, 0.0] && power_of_two(p) && power_of_two(s)
}

/// Whether `uv` is the identity to [`SIMILAR`]: a rigid motion's, whose scale is the mean
/// of lengths each within rounding of one. The pcurve kept under it is off by at most
/// `16 eps |uv|`, under the rounding of evaluating the surface there; made again by
/// `pcurve_of` it would be no nearer, at twenty times the cost.
fn near_identity(uv: &UvMap) -> bool {
    let [[p, q], [r, s]] = uv.matrix();
    let near = |x: f64, to: f64| (x - to).abs() <= SIMILAR;
    near(p, 1.0) && near(s, 1.0) && near(q, 0.0) && near(r, 0.0) && uv.offset() == [0.0, 0.0]
}

/// Where a use in `sense` over `interval` starts on `curve`.
fn start(curve: &Curve2, interval: Extent1d, sense: Sense) -> Point2 {
    match sense {
        Sense::Forward => curve.point(interval.min()),
        Sense::Reversed => curve.point(interval.max()),
    }
}

/// `curve` moved by whole periods of `domain` so that a use in `sense` over `interval`
/// starts at `at`; `None` for a kind that cannot move.
fn aligned(
    curve: Curve2,
    interval: Extent1d,
    sense: Sense,
    at: Point2,
    domain: &UvDomain,
) -> Option<Curve2> {
    let gap = at - start(&curve, interval, sense);
    let whole = |g: f64, p: Option<f64>| p.map_or(0.0, |p| (g / p).round());
    let (pu, pv) = (domain.u.period(), domain.v.period());
    let m = [whole(gap.x, pu), whole(gap.y, pv)];
    if m == [0.0, 0.0] {
        return Some(curve);
    }
    crate::pcurve::shifted(&curve, m, [pu, pv])
}

/// How much of its width a refit image's box reaches past its uses' on each side, where
/// the kind's domain leaves room: slack for an edit that later works near the face's edge.
const PAD: f64 = 1.0 / 64.0;

/// How many pieces each use's pcurve is enclosed over, for its box: the first, and finer
/// where the box comes out wider than a turn.
const PIECES: [u32; 3] = [8, 64, 512];

/// The relative rounding past a period a box may have and still be one turn.
const TURN_SLACK: f64 = 1e-12;

/// The NURBS image under `a` of a face's cylinder, cone, sphere or torus (module docs,
/// Refit): `to_nurbs` over [`image_box`], in the kind's own uv, then the NURBS surface's
/// own transform. Any other kind keeps `NotSimilar` (a procedural revolution, PK1).
fn refit_image(face: FaceId, f: &FaceRecord, a: &Affine) -> Result<Surface> {
    let refuse = |cause| TransformError::Surface { face, cause };
    let analytic = matches!(
        f.surface,
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    );
    if !analytic {
        return Err(refuse(SurfaceError::NotSimilar));
    }
    let over = image_box(f).ok_or_else(|| refuse(SurfaceError::NotSimilar))?;
    let n = f.surface.to_nurbs(&over).map_err(refuse)?;
    let (image, _) = Surface::Nurbs(Arc::new(n)).transformed(a).map_err(refuse)?;
    Ok(image)
}

/// The uv box a refit image covers: the certified enclosure of every use's pcurve and
/// point, padded by [`PAD`] of its width where the domain has room (a turn's box at most
/// one period, centred on the uses), and clamped to the domain's ends (a half turn's, a
/// cone's apex). A face with no loops covers its domain where that is bounded or periodic
/// in both directions; `None` where it is not (an unbounded face has no finite image).
fn image_box(f: &FaceRecord) -> Option<Extent2d> {
    let domain = f.surface.domain();
    let over_turn = |d: &ParamDomain, e: Ivl| match *d {
        ParamDomain::Periodic { period, .. } => e.hi - e.lo > period * (1.0 + TURN_SLACK),
        _ => false,
    };
    // The enclosure of a curved pcurve is loose by its pieces' width: where a periodic
    // direction comes out wider than a turn, cut finer (a face's true uv is at most one).
    let mut hull = None;
    for pieces in PIECES {
        hull = uses_hull(f, pieces);
        match hull {
            Some([x, y]) if over_turn(&domain.u, x) || over_turn(&domain.v, y) => {}
            _ => break,
        }
    }
    let Some([x, y]) = hull else {
        let whole = |d: &ParamDomain| match *d {
            ParamDomain::Bounded(e) => Some(e),
            ParamDomain::Periodic { period, base, .. } => Extent1d::new(base, base + period),
            _ => None,
        };
        return Some(Extent2d::from_intervals(
            whole(&domain.u)?,
            whole(&domain.v)?,
        ));
    };
    // Still wider than a turn: a loop that winds a whole turn (a cap's pole segment, a
    // seam's two uses) has its ends a period apart, and they are exact; the face's uv is
    // that turn.
    let ends = ends_hull(f);
    let turn = |d: &ParamDomain, e: Ivl, w: Option<Ivl>| match (*d, w) {
        (ParamDomain::Periodic { period, .. }, Some(w)) if over_turn(d, e) => {
            let width = w.hi - w.lo;
            if (width - period).abs() <= period * TURN_SLACK {
                w
            } else {
                e
            }
        }
        _ => e,
    };
    let (x, y) = (
        turn(&domain.u, x, ends.map(|e| e[0])),
        turn(&domain.v, y, ends.map(|e| e[1])),
    );
    Some(Extent2d::from_intervals(
        direction(&domain.u, x)?,
        direction(&domain.v, y)?,
    ))
}

/// The hull of every use's ends in uv (its point, or its pcurve's start and end).
fn ends_hull(f: &FaceRecord) -> Option<[Ivl; 2]> {
    let mut hull: Option<[Ivl; 2]> = None;
    let mut take = |p: Point2| {
        let (x, y) = (Ivl::from(p.x), Ivl::from(p.y));
        hull = Some(match hull {
            Some([hx, hy]) => [hx.hull(x), hy.hull(y)],
            None => [x, y],
        });
    };
    for u in f.loops.iter().flat_map(|l| &l.uses) {
        match &u.geom {
            UseGeom::Point(p) => take(*p),
            UseGeom::Pcurve { curve, interval } => {
                take(curve.point(interval.min()));
                take(curve.point(interval.max()));
            }
        }
    }
    hull
}

/// The hull of every use's point and of its pcurve's enclosures over `pieces` equal
/// pieces; `None` for a face with no uses.
fn uses_hull(f: &FaceRecord, pieces: u32) -> Option<[Ivl; 2]> {
    let mut hull: Option<[Ivl; 2]> = None;
    let mut take = |x: Ivl, y: Ivl| {
        hull = Some(match hull {
            Some([hx, hy]) => [hx.hull(x), hy.hull(y)],
            None => [x, y],
        });
    };
    for u in f.loops.iter().flat_map(|l| &l.uses) {
        match &u.geom {
            UseGeom::Point(p) => take(Ivl::from(p.x), Ivl::from(p.y)),
            UseGeom::Pcurve { curve, interval } => {
                let (lo, hi) = (interval.min(), interval.max());
                let at = |k: u32| lo + (hi - lo) * f64::from(k) / f64::from(pieces);
                for k in 0..pieces {
                    let b = curve.enclose_over(at(k), at(k + 1));
                    take(b.x, b.y);
                }
            }
        }
    }
    hull
}

/// One direction of [`image_box`]: the enclosure `e`, padded and clamped to `d`.
fn direction(d: &ParamDomain, e: Ivl) -> Option<Extent1d> {
    if !e.is_finite() {
        return None;
    }
    let (lo, hi) = (e.lo, e.hi);
    let pad = (hi - lo) * PAD;
    let (lo, hi) = match *d {
        ParamDomain::Periodic { period, .. } => {
            // At most a period, centred on the uses; a box wider than a period is left
            // for `to_nurbs` to refuse.
            let slack = (period - (hi - lo)).max(0.0);
            let grow = pad.min(0.5 * slack);
            let (a, b) = (lo - grow, hi + grow);
            if b - a <= period {
                (a, b)
            } else if hi - lo <= period * (1.0 + TURN_SLACK) {
                // A whole turn, past it only by rounding.
                (lo, lo + period)
            } else {
                (lo, hi)
            }
        }
        ParamDomain::Bounded(r) => ((lo - pad).max(r.min()), (hi + pad).min(r.max())),
        ParamDomain::AtLeast { from, .. } => ((lo - pad).max(from), hi + pad),
        ParamDomain::AtMost { to, .. } => (lo - pad, (hi + pad).min(to)),
        ParamDomain::Unbounded => (lo - pad, hi + pad),
    };
    Extent1d::new(lo, hi)
}

/// A use's image on its face's refit NURBS image, which keeps the old uv (module docs,
/// Refit): the pcurve kept where the edge's parameter is unshifted, else moved onto the
/// shifted parameter exactly ([`Curve2::reparametrized`]).
fn refit_use(face: FaceId, u: &EdgeUse, edge: &EdgeImage) -> Result<UseGeom> {
    let (curve, interval) = match &u.geom {
        UseGeom::Point(_) => return Ok(u.geom.clone()),
        UseGeom::Pcurve { curve, interval } => (curve, *interval),
    };
    let shift = edge.shift;
    if shift == ParamShift::NONE {
        return Ok(u.geom.clone());
    }
    let moved = shift
        .extent(interval)
        .ok_or_else(|| TransformError::Overflow {
            entity: u.edge.into(),
        })?;
    let curve = curve
        .reparametrized(shift)
        .ok_or(TransformError::PcurveKind { face, edge: u.edge })?;
    Ok(UseGeom::Pcurve {
        curve,
        interval: moved,
    })
}

impl crate::Located for TransformError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Pending { edge } | Self::Curve { edge, .. } => edge.loci(),
            Self::Surface { face, .. } => face.loci(),
            Self::Pcurve { face, edge, .. }
            | Self::PcurveKind { face, edge }
            | Self::MissingEdge { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::Overflow { entity } => entity.loci(),
            Self::Stopped
            | Self::MapNotFinite
            | Self::MapSingular
            | Self::RemovedOverflow { .. } => Vec::new(),
        }
    }
}

/// The other sense.
const fn flip_sense(s: Sense) -> Sense {
    match s {
        Sense::Forward => Sense::Reversed,
        Sense::Reversed => Sense::Forward,
    }
}

#[cfg(test)]
mod turned_over {
    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs_surface::ParamAxis;
    use scx_surface::Plane;

    #[test]
    fn rounded_trim_preserves_numerators_and_recovers_a_single_encoding() {
        use scx_nurbs::{KnotVector, NurbsCurve};
        let net = NurbsCurve::new(
            KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap(),
            vec![[0.9, 0.1], [1.1, 0.7]],
            Some(vec![0.3, 0.7]),
        )
        .unwrap();
        let scale = [1.25, 0.75];
        let raw = net.scaled(scale).unwrap();
        let a = raw.points()[0][0];
        let q = raw.weighted_points().unwrap()[0][0];
        assert_ne!((a * 0.3).to_bits(), q.to_bits());
        assert_ne!((q / 0.3).to_bits(), a.to_bits());
        let mapped = scaled_trim(&net, scale, false).unwrap();
        assert_eq!(mapped.knot_vector(), net.knot_vector());
        assert_eq!(mapped.weights(), raw.weights());
        assert_eq!(mapped.weighted_points(), raw.weighted_points());
        for ((h, w), point) in mapped
            .weighted_points()
            .unwrap()
            .iter()
            .zip(mapped.weights().unwrap())
            .zip(mapped.points())
        {
            assert_eq!(h.map(|q| (q / w).to_bits()), point.map(f64::to_bits));
        }
        let mirror = [-2., 0.5];
        assert_eq!(scaled_trim(&net, mirror, true), net.scaled(mirror));
        assert_eq!(scaled_trim(&net, [1., 1.], false).unwrap(), net);
    }

    /// A face turned over along `v`: `(u, v) -> (u, -v)`, the map a reversed plane gives.
    fn turned() -> UvMap {
        Plane::new(Frame::WORLD).reversed(ParamAxis::V).1
    }

    /// `image` is `uv` of `curve` at each parameter, to the rounding of evaluating both.
    fn carried(curve: &Curve2, image: &Curve2, uv: &UvMap) {
        for i in 0..=16 {
            let t = -3.0 + 0.4 * f64::from(i);
            let (want, got) = (uv.apply(curve.point(t)), image.point(t));
            assert!(want.distance(got) <= 1e-14, "t {t}: {want:?} {got:?}");
        }
    }

    /// Row PF5391: a pattern's copy of a round is taken out and turned over, and the round's
    /// rim on its procedural blend face has a circle in uv on one face and an angle line on
    /// the blend. Under `(u, -v)` the circle is the mirrored circle (centre mapped, x axis
    /// mirrored, the other sense), at the same parameter, and an angle line along `u` keeps
    /// its arcs with `v` negated, on a domain with no period (a blend's). Neither is made again
    /// by `pcurve_of`, which has no closed form of a circle on a procedural surface.
    #[test]
    fn a_turned_over_face_keeps_its_circles_and_angle_lines() {
        let uv = turned();
        let frame = Frame2::new(Point2::new(1.0, 2.0), Vec2::new(0.6, -0.8)).unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let circle = Curve2::Circle(Circle2::new(frame, Length::from_mm(1.5), sense).unwrap());
            let image = mapped(
                &circle,
                &uv,
                &UvDomain::new(ParamDomain::TURN, ParamDomain::TURN),
            );
            let Some(Curve2::Circle(c)) = &image else {
                panic!("{image:?}")
            };
            assert_ne!(c.sense(), sense, "a mirror runs it the other way");
            carried(&circle, image.as_ref().unwrap(), &uv);
            let ellipse = Curve2::Ellipse(
                Ellipse2::new(frame, Length::from_mm(2.5), Length::from_mm(0.5), sense).unwrap(),
            );
            let image = mapped(
                &ellipse,
                &uv,
                &UvDomain::new(ParamDomain::TURN, ParamDomain::TURN),
            );
            carried(&ellipse, image.as_ref().unwrap(), &uv);
        }
        let blend = UvDomain::new(
            ParamDomain::Bounded(Extent1d::new(0.0, 1.5).unwrap()),
            ParamDomain::Bounded(Extent1d::new(-1.0, 1.0).unwrap()),
        );
        let rim = Curve2::AngleLine(
            AngleLine2::new(
                Arcs::turn(core::f64::consts::TAU),
                AngleAxis::U,
                0.0,
                Sense::Forward,
                0.25,
                0.0,
            )
            .unwrap(),
        );
        let image = mapped(&rim, &uv, &blend);
        assert!(matches!(image, Some(Curve2::AngleLine(_))), "{image:?}");
        carried(&rim, image.as_ref().unwrap(), &uv);
    }
}

/// Row PF6632: what [`Bounds`] makes of a record that reads a mended curve.
#[cfg(test)]
mod mended {
    use super::*;

    const ZONE: Length = Length::from_mm(1.0e-5);

    fn entity() -> Entity {
        Entity::Edge(EdgeId::from_raw(0))
    }

    fn of(mm: f64) -> Arc<Recorded> {
        measured(Length::from_mm(mm), entity()).unwrap()
    }

    /// The map `k x + (0, 0, z)`.
    fn map(k: f64, z: f64) -> (Affine, Bounds) {
        let scale = Affine::uniform_scaling(Point3::ORIGIN, k).unwrap();
        let a = Affine::translation(Vec3::new(0.0, 0.0, z)) * scale;
        (a, Bounds::new(&a, ZONE).unwrap())
    }

    /// Where the image is not measured, what stands for its gap is the source's own bound, or the
    /// resolution, scaled, the move and both images' rounding of the source where it lies: a
    /// source far out brought back to the origin was rounded at its far coordinates.
    #[test]
    fn an_unmeasured_image_takes_the_sources_bound_scaled_and_its_rounding() {
        let moved = 2.0e-6;
        for k in [0.5, 1.0, 1.125, 25.4] {
            for (at, z) in [(10.0, 0.0), (1.0e10, -1.0e10 * k)] {
                let (_, bounds) = map(k, z);
                let r = Reach { at, own: moved };
                // each image is rounded by up to half a unit of its last place
                let round = k * at * UNIT;
                for (rec, from) in [
                    (None, 1.0e-5),
                    (Some(3.0e-6), 1.0e-5),
                    (Some(4.0e-5), 4.0e-5),
                ] {
                    let got = bounds.unmeasured(rec.map(of).as_ref(), r);
                    let least = k * from + moved + 2.0 * round;
                    assert!(got >= least, "{k} {at:e} {rec:?}: {got:e} under {least:e}");
                    // four terms a coordinate and the shift, and a similarity's drift
                    let most = (k * from + moved) * (1.0 + 1e-12) + 400.0 * round;
                    assert!(got <= most, "{k} {at:e} {rec:?}: {got:e} over {most:e}");
                }
            }
        }
    }

    /// A record made only to carry a debt states no accuracy: a map that stretches makes of it
    /// what it makes of none, the resolution stretched, and keeps the debt. Read as a zero it
    /// would stay one, and claim the image exact. A stated accuracy is stretched as it is.
    #[test]
    fn a_zero_that_owes_is_stretched_as_no_record_is() {
        let basis = Basis::Decided {
            owed: scx_num::cert::Owed::PointClass,
        };
        let owes = |mm: f64| {
            Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
                basis,
            })
        };
        for (k, from, to) in [
            (100.0, 0.0, 1.0e-3),
            (100.0, 2.0e-5, 2.0e-3),
            (1.0, 0.0, 0.0),
            (0.5, 0.0, 0.0),
        ] {
            let (_, bounds) = map(k, 0.0);
            for got in [
                bounds.map(Some(&owes(from)), entity(), None, || None),
                bounds.map_use(Some(&owes(from)), entity(), Carried::Exact, None, || None),
            ] {
                let rec = got.unwrap().rec.unwrap();
                assert_eq!(rec.basis, basis, "{k} {from:e}");
                let acc = rec.acc.length().mm();
                assert!((acc - to).abs() <= 1e-12 * to, "{k} {from:e}: {acc:e}");
            }
        }
    }

    /// A pcurve made again reads the larger of the use's and the edge's reaches, scaled, and the
    /// curve's move once, though each of their images' records was charged it.
    #[test]
    fn a_made_pcurves_reach_takes_the_move_once() {
        let moved = 3.0e-6;
        for (k, on_use, on_edge, scaled) in [
            (1.0, None, None, 1.0e-5),
            (1.0, Some(4.0e-5), None, 4.0e-5),
            (1.0, Some(2.0e-5), Some(6.0e-5), 6.0e-5),
            (2.0, None, None, 2.0e-5),
            (2.0, Some(4.0e-5), Some(3.0e-5), 8.0e-5),
            (0.5, Some(4.0e-5), Some(1.6e-5), 2.0e-5),
            (0.5, None, Some(1.6e-5), 1.0e-5),
        ] {
            let (_, bounds) = map(k, 0.0);
            let image = |rec: Option<f64>, carried| {
                let rec = rec.map(of);
                bounds
                    .map_use(rec.as_ref(), entity(), carried, Some(moved), || None)
                    .unwrap()
            };
            let (of_use, of_edge) = (
                image(on_use, Carried::Remade),
                image(on_edge, Carried::Exact),
            );
            assert!(!of_use.covers && !of_edge.covers);
            let edge = EdgeImage {
                id: EdgeId::from_raw(0),
                shape: EdgeShape::Collapsed,
                accuracy: of_edge.rec,
                shift: ParamShift::NONE,
                moved,
                ends_moved: [0.0; 2],
                allowed: of_edge.allowed,
                covers: false,
                near: 0.0,
            };
            let got = written_reach(&of_use, &edge).mm();
            assert!(
                (got - scaled - moved).abs() < 1e-18,
                "{k} {on_use:?} {on_edge:?}: {got:e}"
            );
        }
    }

    /// A vertex's record a scale takes under the resolution is dropped only where what the mended
    /// curve was moved by leaves it there: that is charged first. An edge's is kept either way.
    #[test]
    fn a_record_is_dropped_only_after_the_move_is_charged() {
        let (_, half) = map(0.5, 0.0);
        let had = of(1.2e-5);
        let reach = || Some(Reach { at: 50.0, own: 0.0 });
        for (moved, kept) in [(1.0e-10, false), (1.4386e-5, true)] {
            for (of, kept) in [
                (Entity::Vertex(VertexId::from_raw(0)), kept),
                (entity(), true),
            ] {
                let i = half.map(Some(&had), of, Some(moved), reach).unwrap();
                assert!(i.covers);
                assert_eq!(i.rec.is_some(), kept, "{of:?} {moved:e}");
                if let Some(r) = i.rec {
                    assert!(r.acc.length().mm() >= 0.6e-5 + moved);
                    assert_eq!(r.basis, Basis::Measured);
                }
            }
        }
    }

    /// An edge's certificate on a face whose definition the map does not follow (no reach) is no
    /// longer a proof, but its length stays on the edge: the mass integrals close the gap by it.
    /// None there would say there is no gap to close (row PF8011).
    #[test]
    fn an_edge_keeps_the_length_of_a_proof_the_map_does_not_follow() {
        let bound = Length::from_mm(1.0e-6);
        let had = Arc::new(Recorded {
            acc: Accuracy::new(bound).unwrap(),
            basis: Basis::Certified(Cert {
                claim: Claim::CurveOnSurfaces,
                bound,
                method: scx_num::cert::Method::Interval,
                reads: scx_num::cert::Reads::NONE,
            }),
        });
        for k in [0.5, 1.0, 2.0] {
            let (_, bounds) = map(k, 30.0);
            let image = bounds.map(Some(&had), entity(), None, || None).unwrap();
            let rec = image.rec.unwrap();
            assert!(matches!(rec.basis, Basis::Unproven(_)), "{k}");
            let mm = rec.acc.length().mm();
            assert!((mm - 1.0e-6 * k).abs() <= 1e-18, "{k}: {mm:e}");
            // beside a piece that records nothing the two still differ as they did, so a joined
            // edge takes the length for both no more than before the map; scaled up, the other
            // piece records the resolution grown, which covers both
            let none = bounds.map(None, entity(), None, || None).unwrap().rec;
            let covers = Recorded::larger_covers(Some(&rec), none.as_deref(), bounds.zone);
            assert_eq!(covers, k > 1.0, "{k}");
        }
        let zone = map(1.0, 30.0).1.zone;
        assert!(!Recorded::larger_covers(Some(&had), None, zone));
    }

    /// The four things a record can be before the map, and what its image is where it reads a
    /// mended curve: none, scaled, kept with both images' rounding (at an end that stayed too),
    /// raised to the measured gap.
    #[test]
    fn an_image_says_whether_it_covers_what_the_map_did() {
        let far = 6.0e10;
        let (_, up) = map(1.125, far);
        let (_, rigid) = map(1.0, far);
        let reach = || Some(Reach { at: 50.0, own: 0.0 });
        let image = |b: &Bounds, rec: Option<f64>, mended, reach: &dyn Fn() -> Option<Reach>| {
            let rec = rec.map(of);
            b.map_use(rec.as_ref(), entity(), Carried::Exact, mended, reach)
                .unwrap()
        };
        let mm = |i: &Image| i.rec.as_ref().map(|r| r.acc.length().mm());
        // nothing mended: as it was
        assert_eq!(mm(&image(&rigid, None, None, &reach)), None);
        assert!(image(&rigid, None, None, &reach).covers);
        assert_eq!(mm(&image(&rigid, Some(1.0e-5), None, &reach)), Some(1.0e-5));
        // no record: the resolution's image, which is not enough
        for (b, want) in [(&rigid, None), (&up, Some(1.0e-5 * 1.125))] {
            let i = image(b, None, Some(1.0e-10), &reach);
            assert_eq!(mm(&i), want);
            assert!(!i.covers);
            let i = raised(i.rec, 1.526e-5, entity()).unwrap();
            assert_eq!(i.acc.length().mm().to_bits(), 1.526e-5_f64.to_bits());
        }
        // a record: both images' rounding, half a step of numbers of this size each
        for (b, k) in [(&rigid, 1.0), (&up, 1.125)] {
            for moved in [0.0, 1.0e-10] {
                let i = image(b, Some(1.0e-5), Some(moved), &reach);
                assert!(i.covers);
                assert!(mm(&i).unwrap() >= 1.0e-5 * k + moved + 7.6e-6);
                // its reach is not known: scaled and the move, and never lowered
                let i = image(b, Some(1.0e-5), Some(moved), &|| None);
                assert!(!i.covers);
                let least = mm(&i).unwrap();
                assert!((least - 1.0e-5 * k - moved).abs() < 1e-18);
                let i = raised(i.rec, 1.0e-6, entity()).unwrap();
                assert_eq!(i.acc.length().mm().to_bits(), least.to_bits());
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a kept certificate reads of the map holds at every size: a map that stretches x by 1.5
    /// and y by 1 (on their diagonals) is no similarity, and what it adds is never lost to squares
    /// that overflow or vanish.
    #[test]
    fn a_maps_growth_is_read_at_any_size() {
        let c = core::f64::consts::FRAC_1_SQRT_2;
        let map = |k: f64| {
            Affine::from_axes(
                Vec3::new(1.5 * k * c, -k * c, 0.0),
                Vec3::new(1.5 * k * c, k * c, 0.0),
                Vec3::new(0.0, 0.0, k),
                Point3::ORIGIN,
            )
        };
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.74)
            .unwrap_or(Affine::IDENTITY);
        let part = |x: f64, to: f64| (x / to - 1.0).abs() <= 8.0 * f64::EPSILON;
        for k in [
            1e-300, 1e-170, 1e-162, 1e-3, 1.0, 1e6, 1e153, 1e154, 1e160, 1e300,
        ] {
            // the norm of diag(1.5, 1, 1)
            let (grow, similar) = stretch(&map(k));
            assert!(
                !similar && part(grow, 4.25_f64.sqrt() * k),
                "{k:e}: {grow:e}"
            );
            let r = Rounding::new(&map(k), grow);
            assert!(r.lin > 6.0 * SIMILAR * k && r.scale > 1.5 * k, "{k:e}");
            let axes = [turn.x_axis(), turn.y_axis(), turn.z_axis()].map(|v| v * k);
            let even = Affine::from_axes(axes[0], axes[1], axes[2], Point3::ORIGIN);
            let (grow, similar) = stretch(&even);
            assert!(similar && part(grow, k), "{k:e}: {grow:e}");
            let r = Rounding::new(&even, grow);
            assert!(
                r.lin > 6.0 * SIMILAR * k * 0.999 && r.lin < 8.0 * SIMILAR * k,
                "{k:e}: {:e}",
                r.lin
            );
        }
    }

    /// Whether a map turns a body inside out is told at every size (#1460): diag(-k, k, k) does,
    /// diag(k, k, k) doesn't, nor with both turned off the axes.
    #[test]
    fn a_mirror_is_one_at_any_size() {
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.74)
            .unwrap_or(Affine::IDENTITY);
        assert_ne!(turn, Affine::IDENTITY);
        let map = |x: f64, k: f64| {
            Affine::from_axes(
                Vec3::new(x, 0.0, 0.0),
                Vec3::new(0.0, k, 0.0),
                Vec3::new(0.0, 0.0, k),
                Point3::ORIGIN,
            )
        };
        let mut wrong = Vec::new();
        for e in -150..=150 {
            let k = fmath::powi(10.0, e);
            for (what, x) in [("mirror", -k), ("scale", k)] {
                let a = map(x, k);
                for (how, a) in [("", a), (" turned", turn * a)] {
                    if mirrors(&a) != (x < 0.0) {
                        wrong.push(format!("{what}{how} 1e{e}"));
                    }
                }
            }
            // two that lean, of determinant -3 and 3 times the size's cube
            for (x, y, want) in [
                ([1.0, 2.0], [2.0, 1.0], true),
                ([2.0, 1.0], [1.0, 2.0], false),
            ] {
                let [x, y] = [x, y].map(|[a, b]| Vec3::new(a, b, 0.0) * k);
                let a = Affine::from_axes(x, y, Vec3::Z * k, Point3::ORIGIN);
                for (how, a) in [("", a), (" turned", turn * a)] {
                    if mirrors(&a) != want {
                        wrong.push(format!("leaning, {want}{how} 1e{e}"));
                    }
                }
            }
        }
        // each axis at a size of its own, the axes' images square to each other
        let sizes = [1e-150, 1e-75, 1.0, 1e75, 1e150];
        for x in sizes {
            for y in sizes {
                for z in sizes {
                    for sign in [-1.0, 1.0] {
                        let [p, q, r] = [turn.x_axis(), turn.y_axis(), turn.z_axis()];
                        let even = Affine::from_axes(
                            Vec3::X * (sign * x),
                            Vec3::Y * y,
                            Vec3::Z * z,
                            Point3::ORIGIN,
                        );
                        let turned =
                            Affine::from_axes(p * (sign * x), q * y, r * z, Point3::ORIGIN);
                        for (how, a) in [("", even), (" turned", turned)] {
                            if mirrors(&a) != (sign < 0.0) {
                                wrong.push(format!("{sign} {x:e} {y:e} {z:e}{how}"));
                            }
                        }
                    }
                }
            }
        }
        assert!(wrong.is_empty(), "{} wrong: {wrong:?}", wrong.len());
    }

    /// Scales that differ after a turn: every image has its large entry in one row, and the
    /// products vanish where the other two rows are small enough. Each such map is refused as not
    /// proved regular before a mirror is asked for, and of those that pass each is told right.
    #[test]
    fn a_mirror_that_stretches_after_a_turn_is_told_or_refused() {
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.74)
            .unwrap_or(Affine::IDENTITY);
        assert_ne!(turn, Affine::IDENTITY);
        let after = |[x, y, z]: [f64; 3]| {
            Affine::from_axes(Vec3::X * x, Vec3::Y * y, Vec3::Z * z, Point3::ORIGIN) * turn
        };
        assert!(!after([-1e150, 1e-150, 1e-150]).is_regular(0.0).is_yes());
        let (mut told, mut refused) = (0, 0);
        for i in 0..=165 {
            for j in 0..=165 {
                // the small rows down to 1e-330 of the large one
                let small = [i, j].map(|e| fmath::powi(10.0, 150 - 2 * e));
                for large in 0..3 {
                    for sign in [-1.0, 1.0] {
                        let mut rows = [0.0; 3];
                        rows[(large + 1) % 3] = small[1];
                        rows[(large + 2) % 3] = small[0];
                        rows[large] = sign * 1e150;
                        let a = after(rows);
                        if a.is_regular(0.0).is_yes() {
                            told += 1;
                            assert_eq!(mirrors(&a), sign < 0.0, "{rows:?}");
                        } else {
                            refused += 1;
                        }
                    }
                }
            }
        }
        assert!(told > 50_000 && refused > 50_000, "{told} {refused}");
    }

    /// A draft of a cylinder of radius 2 and height 10: two vertices, three edges, and three faces
    /// with six uses of them.
    fn cylinder(doc: Document) -> Draft {
        use crate::{EdgeGeom, RegionId, ShellRecord, VertexRecord};
        use Sense::{Forward, Reversed};
        use core::f64::consts::TAU;
        use scx_curve::{Circle, Line};
        use scx_num::budget::Budget;
        use scx_num::cert::Proofs;
        use scx_num::frame::Frame;
        use scx_surface::{Cylinder, Plane};

        let mut d = Draft::new();
        let solid = d.add_region(true).unwrap();
        let inner = d.add_shell(ShellRecord::new(solid)).unwrap();
        let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let frame = |z, up| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z * up, Vec3::X).unwrap();
        let point = |z| Point3::new(2.0, 0.0, z);
        let bottom = d.add_vertex(VertexRecord::new(point(0.0))).unwrap();
        let top = d.add_vertex(VertexRecord::new(point(10.0))).unwrap();
        let radius = Length::from_mm(2.0);
        let rim = |z| Curve::Circle(Circle::new(frame(z, 1.0), radius, Forward).unwrap());
        let mut edge = |curve, end, ends| {
            let interval = Extent1d::new(0.0, end).unwrap();
            d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                .unwrap()
        };
        let low = edge(rim(0.0), TAU, [bottom, bottom]);
        let high = edge(rim(10.0), TAU, [top, top]);
        let line = Curve::Line(Line::new(point(0.0), Vec3::Z * 10.0).unwrap());
        let seam = edge(line, 1.0, [bottom, top]);
        let wall = Cylinder::new(frame(0.0, 1.0), radius, Forward).unwrap();
        let around = vec![
            (low, Forward),
            (seam, Forward),
            (high, Reversed),
            (seam, Reversed),
        ];
        let cap = |z, up| Surface::Plane(Plane::new(frame(z, up)));
        for (surface, uses) in [
            (Surface::Cylinder(wall), around),
            (cap(0.0, -1.0), vec![(low, Reversed)]),
            (cap(10.0, 1.0), vec![(high, Forward)]),
        ] {
            let (proofs, mut all, stop) = (Proofs::Prove, Budget::unlimited(), Stop::new());
            let (loops, _) = d
                .fitted_loops(&surface, &[uses], &[], &doc, proofs, &mut all, &stop)
                .unwrap();
            d.add_face(FaceRecord::new(surface, [outer, inner], loops))
                .unwrap();
        }
        d
    }

    /// A move stopped at any of its questions asks no other, and leaves the draft as it was: moved
    /// after that it is the body it would have been.
    #[test]
    fn a_move_stopped_on_the_way_writes_nothing() {
        use core::sync::atomic::{AtomicUsize, Ordering::Relaxed};

        let doc = Document::default();
        let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.3, -0.5, 0.8), 0.74).unwrap();
        // The second keeps the axes, so the faces are looked at once more.
        for a in [turn, Affine::translation(Vec3::new(3.0, -2.0, 5.0))] {
            let text = |d: Draft| format!("{:?}", d.finish(&doc).unwrap().0.tables());
            let mut whole = cylinder(doc);
            whole.transform(&a, &doc).unwrap();
            let (was, whole) = (text(cylinder(doc)), text(whole));
            assert_ne!(was, whole);
            let on = |d: &mut Draft, at: usize| {
                let asked = AtomicUsize::new(0);
                let made = d.transform_records(&a, doc, None, &|| {
                    if asked.fetch_add(1, Relaxed) + 1 == at {
                        Err(TransformError::Stopped)
                    } else {
                        Ok(())
                    }
                });
                (made, asked.into_inner())
            };
            let mut d = cylinder(doc);
            let (made, all) = on(&mut d, usize::MAX);
            assert_eq!(made, Ok(()));
            assert_eq!(text(d), whole);
            // Two vertices, three edges, three faces and six uses, and once before and after.
            assert!(all >= 16, "{all}");
            for at in 1..=all {
                let mut d = cylinder(doc);
                assert_eq!(on(&mut d, at), (Err(TransformError::Stopped), at));
                assert_eq!(text(d.clone()), was, "{at}");
                d.transform(&a, &doc).unwrap();
                assert_eq!(text(d), whole, "{at}");
            }
        }
    }
}
