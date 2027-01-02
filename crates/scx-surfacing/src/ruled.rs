// Written for solidcorex. Apache-2.0.
//! A ruled surface off a body's edge chain (row `KC-23`; SolidCraft's kernel
//! `surface_ruled`, the logic its Surface > Ruled command ran on the pin): a strip hanging off
//! each edge of an open or closed chain, a given width out from it, as one sheet. Each strip
//! is ruled by straight lines from its edge in a direction set by the face beside it
//! ([`Rulings`]): along its normal, continuing it, at an angle from a reference direction (a
//! draft), or along a fixed vector.
//!
//! A strip is exact where the rulings move the edge by an affine map: a constant ruling (a
//! plane, or the ruled surface between the edge and its translate), or an arc whose rulings
//! keep their angle to its axis (a plane ring, a cylinder, or a cone, which is made as the
//! cone by revolving its start ruling). Rulings that turn any other way end on an offset curve
//! with no exact NURBS form; such a strip's far edge is a curve fitted to the rulings' ends within
//! the approximation tolerance all along the edge ([`follow`]; Sampled, [`Owed::RuledFarCurve`]),
//! its interior control points movable by the caller ([`far_handles`], [`RuledStrip::handles`]),
//! and the strip is exactly the ruled surface
//! between the edge and it. Strips share their side edges where their rulings agree; at a
//! sharp corner they are mitred (each carried on along its far edge until they meet, or cut
//! back where they overlap) or rounded (a planar or conical sector revolved from one ruling to
//! the other; an inside corner is always cut back).
//!
//! Every strip and corner face is made on its own by the core's makers ([`scx_make::ruled`],
//! [`scx_make::sheet`], [`scx_make::revolve_open`]) and the faces are stitched along the side
//! edges they share ([`scx_stitch::stitch`], which proves each join): the pin's route.
//!
//! | SolidCraft kernel at the pin (`surface_ruled.rs`) | here |
//! |---|---|
//! | `ruled_surface`, `ruled_surface_with`, `built` | [`ruled_strip`] (whole) |
//! | `ruled_far_handles` | [`far_handles`] (whole) |
//! | `ruled_surface_close` (the law extension's strips) | [`ruled_strip_close`] (whole): the same strips within a stated tolerance |
//! | `planned`: the chain, the face beside each edge, the readings, the far curves, the fold check | `plan` (whole); the chain by edges, not by picked points (the pin's `picked_chain` by points is app level): [`chain`] |
//! | `Ruled`, `RuledMode`, `RuledCorners` | [`RuledStrip`], [`Rulings`], [`Corners`] |
//! | `Field::ruling`, `Rulings::at`, `Sampled::of`, `affine`, `Affine` | `ruling`, `reading`, `sampled`, `affine` (whole) |
//! | `base_curve`, `cubic_if_straight`, `without_smooth_joints`, `halved`, `halved_to` | `base_form` over [`scx_curve::Curve::nurbs_over`]; `cubic_if_straight` by exact degree elevation; `without_smooth_joints` by the certified knot removal; `follow`'s rounds and `knots_for`, by Boehm insertion |
//! | `followed`, `far_curves` with `close`, `rational_basis` (#40705) | [`follow`] (Sampled): banded, one strip at a time, more knots at a joint of the edge where the far edge needs them |
//! | `far_curves` faired, `chosen`'s smoother strip where one that follows folds or crosses itself | not ported: that strip is not as wide as asked and nothing says so. Refused: [`StripRefusal::Folds`], [`StripRefusal::CrossesItself`] |
//! | `fold_limit` (#41196): the widest strip and where, a note on a strip that is built | [`fold_measured`]: the same two values for a strip that is refused, from the edge's bend itself |
//! | `turns_back` (#42061), `crossed_face_loops` | [`clear`]: a flat strip's rows and outline, a strip along one direction by its edge seen along it, any other by samples ([`Owed::RuledStripClear`]) |
//! | `Joint::new`, `side`, `corner_faces`, `Strip::face`, `revolved`, `polygon`, `face_of` | `joint`, `Joint::side`, `corner_faces`, `strip_face` over the core makers (whole) |
//! | `sheet_of` (SMLib stitching) | [`scx_stitch::stitch`] with [`Want::Sheets`] |
//!
//! A free far curve is refined by a stated bound (the edge taken on more knots while the curve
//! strays past the tolerance, a bounded number of rounds, then a typed refusal): not a retry.
//!
//! The pin's constants are kept and named where they are used (`SAMPLES`, `SAME_RULING`,
//! `CLOSE_PER_SPAN`); the pin's `eps` (`1e-9 (1 + size + distance)`) is kept as its classification
//! tolerance.

mod clear;
mod follow;
mod room;

use core::fmt;
use std::sync::Arc;

use scx_bodyq::{BodyqError, face_normal_at, face_surface};
use scx_brep::op::{Cx, Done, Mm, Warning, WarningKind};
use scx_brep::{Brep, EdgeId, EdgeShape, Entity, FaceId, VertexId};
use scx_curve::Curve;
use scx_make::{Join, MakeError, RuledError, RuledSide, Turn, revolve_open, ruled, sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Polycurve, Region, Segment};
use scx_stitch::{NoItems, StitchError, Want, stitch};
use scx_surface::Surface;

pub use room::{MeasuredFold, fold_measured};

/// Samples along an edge when classifying its strip (the pin's `SAMPLES`).
const SAMPLES: usize = 16;
/// Samples in each span of a net edge, or of the net beside an edge, when classifying its strip.
const PER_SPAN: usize = 4;
/// Rulings closer than this (as unit vectors) agree: their strips share a side edge (the
/// pin's `SAME_RULING`).
const SAME_RULING: f64 = 1e-7;
/// Most control points one far curve is fitted on (the pin's 1200 are of a dense system; this one is
/// banded).
pub const MAX_FREE: usize = 8192;
/// Closeness samples inside each knot span where a close far curve is fitted (the pin's
/// `CLOSE_PER_SPAN`).
const CLOSE_PER_SPAN: usize = 6;
/// A strip is narrower than this, a kilometre (the pin's `1e6` mm).
const WIDEST: f64 = 1e6;

/// The direction a strip leaves its edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Rulings {
    /// Along the normal of the face beside the edge (out of its material).
    Normal,
    /// Continuing the face beside the edge, square to the edge.
    Tangent,
    /// `angle` (radians) from `reference` (default: the face's normal), turned away from the
    /// face about the edge: 0 is the reference, a right angle square to it.
    Angle {
        /// The angle, at most a full turn either way.
        angle: f64,
        /// The reference direction (any length), or the face's normal.
        reference: Option<Vec3>,
    },
    /// Along a fixed vector (any length).
    Direction(Vec3),
}

/// How strips meet at a sharp corner of the chain.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Corners {
    /// Carried on (or cut back) until they meet.
    #[default]
    Mitre,
    /// Joined by a sector turning one ruling into the other (inside corners are cut back).
    Round,
}

/// A ruled strip's settings.
#[derive(Clone, Debug, PartialEq)]
pub struct RuledStrip {
    /// How far the strip reaches along its rulings (mm, positive).
    pub distance: f64,
    /// The rulings' direction.
    pub rulings: Rulings,
    /// The strip on the other side: every ruling reversed.
    pub flip: bool,
    /// How strips meet at a sharp corner.
    pub corners: Corners,
    /// The face the directions are taken from, for the edges it borders; elsewhere the face
    /// beside the most chain edges (the first in id order on a tie), carried on along the
    /// chain to the faces meeting it smoothly.
    pub face: Option<FaceId>,
    /// The interior control points of each free strip's far curve, in chain order, as
    /// [`far_handles`] lists them; `None` or missing: the fitted curve.
    pub handles: Vec<Option<Vec<Point3>>>,
}

impl RuledStrip {
    /// A strip `distance` wide along `rulings`, mitred, from the face beside the most edges.
    #[must_use]
    pub const fn new(distance: f64, rulings: Rulings) -> Self {
        Self {
            distance,
            rulings,
            flip: false,
            corners: Corners::Mitre,
            face: None,
            handles: Vec::new(),
        }
    }
}

/// What a ruled strip refuses, as data.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StripRefusal {
    /// The distance is not positive and finite (below the pin's `1e6`).
    Distance(f64),
    /// The angle is not finite or is more than a full turn.
    Angle(f64),
    /// A reference direction or a fixed vector has no length.
    NoDirection,
    /// No edges, or more than the pin's 10 000.
    Edges(usize),
    /// An edge the body does not have, or a collapsed one.
    NotAnEdge(EdgeId),
    /// The edges branch at a vertex: they are not one chain.
    Branches(VertexId),
    /// The edges form more than one chain or loop.
    NotOneChain,
    /// A chain edge has no face beside it.
    NoFace(EdgeId),
    /// The face beside a chain edge has no normal at a point of it.
    NoNormal(EdgeId),
    /// The face beside a chain edge runs along it (no direction away from it).
    FaceAlongEdge(EdgeId),
    /// The reference direction runs along a chain edge.
    ReferenceAlongEdge(EdgeId),
    /// A ruling runs along its edge.
    RulingAlongEdge(EdgeId),
    /// A chain edge has a point with no direction.
    NoTangent(EdgeId),
    /// Handles for a strip that is exact (its far edge is its edge's image).
    HandlesForExact {
        /// The strip's place in the chain.
        strip: usize,
    },
    /// A handle list of the wrong length, or not finite.
    Handles {
        /// The strip's place in the chain.
        strip: usize,
        /// How many interior control points it takes.
        want: usize,
    },
    /// More free control points than [`MAX_FREE`].
    TooManyFree(usize),
    /// The free far curves' system is singular.
    Singular,
    /// The corners cut a strip away entirely.
    CutAway {
        /// The strip's place in the chain.
        strip: usize,
    },
    /// At a corner the strips' far edges do not meet (try round corners).
    FarEdgesApart(Point3),
    /// At a corner the strips cross.
    StripsCross(Point3),
    /// At a round corner the strips turn back on each other.
    TurnBack(Point3),
    /// A close strip's tolerance is not finite and positive ([`ruled_strip_close`]).
    Tolerance(f64),
    /// Handles given to [`ruled_strip_close`], whose far curves follow the rulings' ends.
    HandlesForClose,
    /// A free strip's far edge still strays past the tolerance from its rulings' ends after every
    /// round of more knots (the pin's refusal: try a shorter distance or a smaller angle).
    FarStrays {
        /// The strip's place in the chain (the first still straying).
        strip: usize,
        /// The tolerance asked.
        tol: f64,
    },
    /// A strip folds over itself: its far edge runs against its edge, so its rulings
    /// cross before they end (try a shorter distance or a smaller angle; [`fold_measured`]
    /// measures where, and how wide a strip fits there).
    Folds {
        /// The strip's place in the chain.
        strip: usize,
    },
    /// A strip that folds nowhere lies on or passes through itself, as one off an edge that bends
    /// round towards itself does (try a shorter distance or another direction).
    CrossesItself {
        /// The strip's place in the chain.
        strip: usize,
        /// Where it does.
        at: Point3,
    },
    /// A free strip that neither folds nor crosses itself is so near the width at which its rulings
    /// meet, or they turn such a corner, that its far edge turns with a radius below the resolution
    /// whatever its knots, or so near it that it can't be told (try a shorter distance or a smaller
    /// angle). The radius is a reading, not a bound: it can be above the resolution where the far
    /// edge is only not proved to stay above it.
    BendsTooTightly {
        /// The strip's place in the chain.
        strip: usize,
        /// The smallest radius read, in the far edge that bends the least tightly of those tried.
        radius: f64,
        /// Where it does.
        at: Point3,
    },
}

/// What this build does not make yet.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StripUnsupported {
    /// A chain edge whose curve has no exact NURBS form here (a parabola).
    Curve(EdgeId),
    /// Cutting back a curved strip at an inside corner (the pin's refusal).
    CutBackCurved(Point3),
    /// A planar strip whose edge is neither a line nor an arc, with a mitre's bent side.
    BentSide {
        /// The strip's place in the chain.
        strip: usize,
    },
}

/// Why a ruled strip was not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum StripError {
    /// The input is wrong.
    Refused(StripRefusal),
    /// The input is valid but this build does not make it.
    Unsupported(StripUnsupported),
    /// A body read failed (exhausted, cancelled or refused).
    Body(BodyqError),
    /// A strip face's maker failed.
    Make(MakeError),
    /// A strip's ruled face failed.
    Ruled(RuledError),
    /// A NURBS step (a form, a degree elevation, a knot removal) failed.
    Nurbs(NurbsError),
    /// The faces did not stitch.
    Stitch(StitchError),
    /// A close strip's check could not evaluate its far edge or its rulings' ends.
    Check(scx_surface::ruled_strip::StripError),
}

/// A point's coordinates, in mm.
fn point_at(f: &mut fmt::Formatter<'_>, what: &str, p: Point3) -> fmt::Result {
    write!(f, "{what} at ({}, {}, {})", p.x, p.y, p.z)
}

impl fmt::Display for StripRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Distance(d) => write!(
                f,
                "the distance {d} is not finite, positive and under a kilometre"
            ),
            Self::Angle(a) => write!(f, "the angle {a} is not finite and within a full turn"),
            Self::NoDirection => f.write_str("the ruling direction has no length"),
            Self::Edges(n) => write!(f, "{n} edges do not make a chain"),
            Self::NotAnEdge(_) => f.write_str("a chain edge has no curve"),
            Self::Branches(_) => f.write_str("the chain branches at a vertex"),
            Self::NotOneChain => f.write_str("the edges are not one chain"),
            Self::NoFace(_) => f.write_str("no face lies beside a chain edge"),
            Self::NoNormal(_) => f.write_str("the face has no normal along a chain edge"),
            Self::FaceAlongEdge(_) => f.write_str("the face's normal runs along a chain edge"),
            Self::ReferenceAlongEdge(_) => {
                f.write_str("the reference direction runs along a chain edge")
            }
            Self::RulingAlongEdge(_) => f.write_str("the rulings run along a chain edge"),
            Self::NoTangent(_) => f.write_str("a chain edge has no tangent"),
            Self::HandlesForExact { strip } => {
                write!(f, "strip {strip} is exact and takes no handles")
            }
            Self::Handles { strip, want } => write!(f, "strip {strip} takes {want} finite handles"),
            Self::TooManyFree(n) => write!(f, "{n} free control points, more than {MAX_FREE}"),
            Self::Singular => f.write_str("the free far curves' system is singular"),
            Self::CutAway { strip } => write!(f, "the corners cut strip {strip} away"),
            Self::FarEdgesApart(p) => point_at(
                f,
                "the far edges do not meet at a corner (try round corners)",
                *p,
            ),
            Self::StripsCross(p) => point_at(f, "the strips cross", *p),
            Self::TurnBack(p) => point_at(f, "the chain turns back", *p),
            Self::Tolerance(t) => write!(f, "the tolerance {t} is not finite and positive"),
            Self::HandlesForClose => {
                f.write_str("a close strip's far curves follow its rulings: it takes no handles")
            }
            Self::FarStrays { strip, tol } => write!(
                f,
                "strip {strip}'s far edge can't be made to follow its rulings within {tol} mm: \
                 try a shorter distance or a smaller angle"
            ),
            Self::Folds { strip } => write!(
                f,
                "strip {strip} would fold over itself (its rulings cross before they end): \
                 use a shorter distance or a smaller angle"
            ),
            Self::CrossesItself { strip, at } => write!(
                f,
                "strip {strip} would lie on itself or pass through itself at ({}, {}, {}): use a \
                 shorter distance or another direction",
                at.x, at.y, at.z
            ),
            Self::BendsTooTightly { strip, radius, at } => write!(
                f,
                "strip {strip}'s far edge would bend with a radius of {radius:e} mm at ({}, {}, {}), \
                 below the resolution or too near it to tell: use a shorter distance or a smaller \
                 angle",
                at.x, at.y, at.z
            ),
        }
    }
}

impl fmt::Display for StripUnsupported {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Curve(_) => f.write_str("a chain edge's curve has no exact NURBS form"),
            Self::CutBackCurved(p) => {
                point_at(f, "cutting back a curved strip at an inside corner", *p)
            }
            Self::BentSide { strip } => write!(
                f,
                "planar strip {strip} on a free curve with a mitre's bent side"
            ),
        }
    }
}

impl fmt::Display for StripError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "ruled strip refused: {r}"),
            Self::Unsupported(u) => write!(f, "ruled strip unsupported: {u}"),
            Self::Body(e) => write!(f, "ruled strip: {e}"),
            Self::Make(e) => write!(f, "ruled strip: {e}"),
            Self::Ruled(e) => write!(f, "ruled strip: {e}"),
            Self::Nurbs(e) => write!(f, "ruled strip: {e}"),
            Self::Stitch(e) => write!(f, "ruled strip: {e}"),
            Self::Check(e) => {
                use scx_surface::ruled_strip::StripError as Check;
                f.write_str(match e {
                    Check::NotEvaluated => {
                        "ruled strip: a close strip's far edge or ruling end can't be evaluated"
                    }
                    Check::NotANumber => {
                        "ruled strip: a close strip's distance from its rulings is not a number"
                    }
                    _ => "ruled strip: a close strip's check has no answer",
                })
            }
        }
    }
}

impl std::error::Error for StripError {}

impl StripError {
    /// What the caller can do about it, read from the cause (a nested one's own kind, so a
    /// stop or a spent budget inside a maker reads as such, never as a refusal).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Unsupported(_)
            | Self::Check(scx_surface::ruled_strip::StripError::NotEvaluated) => {
                ErrorKind::Unsupported
            }
            Self::Refused(_) | Self::Check(_) => ErrorKind::Refused,
            Self::Body(e) => e.kind(),
            Self::Make(e) => e.kind(),
            Self::Ruled(e) => e.kind(),
            Self::Nurbs(e) => e.kind(),
            Self::Stitch(e) => e.kind(),
        }
    }
}

impl From<BodyqError> for StripError {
    fn from(e: BodyqError) -> Self {
        Self::Body(e)
    }
}
impl From<MakeError> for StripError {
    fn from(e: MakeError) -> Self {
        Self::Make(e)
    }
}
impl From<RuledError> for StripError {
    fn from(e: RuledError) -> Self {
        Self::Ruled(e)
    }
}
impl From<NurbsError> for StripError {
    fn from(e: NurbsError) -> Self {
        Self::Nurbs(e)
    }
}
impl From<StitchError> for StripError {
    fn from(e: StitchError) -> Self {
        Self::Stitch(e)
    }
}

const fn refused<T>(r: StripRefusal) -> Result<T, StripError> {
    Err(StripError::Refused(r))
}

/// What a piece of the sheet stands for: operand `i` of the stitch is piece `i`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Piece {
    /// The strip on a chain edge.
    Strip(EdgeId),
    /// A corner face (a mitre's triangle or a round sector) between the chain edges meeting
    /// at a joint (one at a free end).
    Corner([Option<EdgeId>; 2]),
}

/// A finished ruled strip.
#[derive(Debug, Clone)]
pub struct Ruled {
    /// The sheet, its changes (operand `i` is [`Ruled::pieces`]`[i]`) and report; owes
    /// [`Owed::RuledFarCurve`] where a free strip's far edge is fitted. A fitted one turns with a radius
    /// of the resolution or more all along each of its spans, proved; one given by [`RuledStrip::handles`]
    /// and the far edge of an exact strip, its edge's image, are not held to that. Where one bends so tightly that
    /// the full check lists it, the report names the edge it is ruled off, the smallest radius read and its
    /// place ([`WarningKind::FarEdgeBendsTightly`]).
    pub done: Done<NoItems>,
    /// What each operand stands for.
    pub pieces: Vec<Piece>,
    /// Whether each strip (chain order) has a fitted far edge of its own.
    pub free: Vec<bool>,
}

/// The chain the edges make, in order, each with whether it runs along its own direction,
/// and whether it is closed (the pin's `picked_chain`, given edges instead of points). An open
/// chain starts at its first open end met in the order given; a closed one with the last edge
/// given.
///
/// # Errors
///
/// [`StripRefusal::Edges`] for none or too many, [`StripRefusal::NotAnEdge`],
/// [`StripRefusal::Branches`] where three edge ends meet, [`StripRefusal::NotOneChain`].
pub fn chain(body: &Brep, edges: &[EdgeId]) -> Result<(Vec<(EdgeId, bool)>, bool), StripError> {
    chained(body, edges, &mut Budget::unlimited(), &Stop::new())
}

/// [`chain`], paid for before the edges are read: once each to tell the repeated ones apart, for
/// their ends, for an open one and along the chain.
fn chained(
    body: &Brep,
    edges: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<(EdgeId, bool)>, bool), StripError> {
    if edges.is_empty() || edges.len() > 10_000 {
        return refused(StripRefusal::Edges(edges.len()));
    }
    follow::pay_list(4 * edges.len(), budget, stop)?;
    let mut seen = std::collections::BTreeSet::new();
    let mut pool: Vec<(EdgeId, [VertexId; 2])> = Vec::new();
    for &e in edges.iter().filter(|e| seen.insert(**e)) {
        let edge = body
            .edge(e)
            .ok_or(StripError::Refused(StripRefusal::NotAnEdge(e)))?;
        if matches!(edge.shape(), EdgeShape::Collapsed) {
            return refused(StripRefusal::NotAnEdge(e));
        }
        pool.push((e, [edge.start().id(), edge.end().id()]));
    }
    // the edges that end at each vertex, in the order given: a ring twice at its one
    let mut at_vertex: std::collections::BTreeMap<VertexId, Vec<usize>> =
        std::collections::BTreeMap::new();
    for (k, (_, ends)) in pool.iter().enumerate() {
        for v in ends {
            at_vertex.entry(*v).or_default().push(k);
        }
    }
    if let Some((&v, _)) = at_vertex.iter().find(|(_, of)| of.len() > 2) {
        return refused(StripRefusal::Branches(v));
    }
    let open = pool.iter().enumerate().find_map(|(k, (_, ends))| {
        let alone = |v: &VertexId| at_vertex.get(v).is_some_and(|of| of.len() == 1);
        ends.iter().position(alone).map(|side| (k, side == 0))
    });
    let closed = open.is_none();
    let mut next = Some(open.unwrap_or((pool.len() - 1, true)));
    let mut used = vec![false; pool.len()];
    let mut out = Vec::with_capacity(pool.len());
    while let Some((k, forward)) = next {
        let (Some(&(e, [a, z])), Some(used_up)) = (pool.get(k), used.get_mut(k)) else {
            break;
        };
        *used_up = true;
        out.push((e, forward));
        let at = if forward { z } else { a };
        next = at_vertex
            .get(&at)
            .into_iter()
            .flatten()
            .find(|&&k| used.get(k) == Some(&false))
            .map(|&k| (k, pool.get(k).is_some_and(|(_, ends)| ends[0] == at)));
    }
    if out.len() < pool.len() {
        return refused(StripRefusal::NotOneChain);
    }
    Ok((out, closed))
}

fn unit(v: Vec3) -> Option<Vec3> {
    v.normalized().map(Vec3::from)
}

/// A point of an edge with the rulings read there: the point, the edge's unit tangent (chain
/// direction), the face's normal and the unit ruling.
#[derive(Clone, Copy, Debug)]
struct Reading {
    p: Point3,
    tan: Vec3,
    n: Vec3,
    ruling: Vec3,
}

/// How the rulings are set at a point of an edge (the pin's `Field`).
#[derive(Clone, Copy, Debug)]
struct Field {
    rulings: Rulings,
    flip: bool,
    distance: f64,
}

impl Field {
    /// The unit ruling where the edge runs along `t` (unit, chain direction), the face's
    /// normal is `n` and `out` (unit) points away from the face, square to the edge.
    fn ruling(&self, t: Vec3, n: Vec3, out: Vec3, edge: EdgeId) -> Result<Vec3, StripError> {
        let dir = match self.rulings {
            Rulings::Normal => n,
            Rulings::Tangent => out,
            Rulings::Angle { angle, reference } => {
                let r = reference.unwrap_or(n);
                let r = unit(r - t * r.dot(t))
                    .ok_or(StripError::Refused(StripRefusal::ReferenceAlongEdge(edge)))?;
                // square to the reference and the edge, turned away from the face
                let mut w = t.cross(r);
                if w.dot(out + n) < 0.0 {
                    w = -w;
                }
                {
                    let (sin, cos) = fmath::sin_cos(angle);
                    r * cos + w * sin
                }
            }
            Rulings::Direction(v) => v,
        };
        let dir = if self.flip { -dir } else { dir };
        // the pin's 1e-6: a ruling within it of the edge's direction runs along the edge
        if dir.cross(t).length() < 1e-6 {
            return refused(StripRefusal::RulingAlongEdge(edge));
        }
        Ok(dir)
    }
}

/// One chain edge's rulings: its NURBS form run along the chain, its face beside it and on
/// which side, and the field.
struct Edge<'b> {
    id: EdgeId,
    body: &'b Brep,
    face: FaceId,
    /// Whether the face's loop runs the edge the chain's way.
    runs: bool,
}

/// The point and derivative of `c` a fraction `f` of the way along its domain.
fn point_tangent(c: &NurbsCurve<3>, f: f64) -> Option<(Point3, Vec3)> {
    let d = c.domain();
    let t = d.min() + (d.max() - d.min()) * f;
    let side = if f >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let [p, dp] = c.derivs::<2>(t, side).ok()?;
    Some((Point3::from_array(p), Vec3::from(dp)))
}

fn point(c: &NurbsCurve<3>, f: f64) -> Option<Point3> {
    point_tangent(c, f).map(|(p, _)| p)
}

impl Edge<'_> {
    /// The reading a fraction `f` of the way along `base` (this edge's form).
    fn at(
        &self,
        base: &NurbsCurve<3>,
        field: &Field,
        f: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Reading, StripError> {
        let (p, der) =
            point_tangent(base, f).ok_or(StripError::Refused(StripRefusal::NoTangent(self.id)))?;
        self.read(p, der, field, budget, stop)
    }

    /// The reading at the point `p` of the edge, which runs along `der` there.
    fn read(
        &self,
        p: Point3,
        der: Vec3,
        field: &Field,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Reading, StripError> {
        let e = self.id;
        let tan = unit(der).ok_or(StripError::Refused(StripRefusal::NoTangent(e)))?;
        let n = face_normal_at(self.body, self.face, p, budget, stop)?
            .and_then(unit)
            .ok_or(StripError::Refused(StripRefusal::NoNormal(e)))?;
        // away from the face: its loop runs counter-clockwise about its surface's natural
        // normal, so the face lies left of a use running with the loop
        let fs = face_surface(self.body, self.face)?;
        let foot = fs.closest_point(p, None, budget, stop)?;
        let natural = fs
            .normal(foot.uv)?
            .and_then(unit)
            .ok_or(StripError::Refused(StripRefusal::NoNormal(e)))?;
        let out = if self.runs {
            tan.cross(natural)
        } else {
            natural.cross(tan)
        };
        let out = unit(out).ok_or(StripError::Refused(StripRefusal::FaceAlongEdge(e)))?;
        Ok(Reading {
            p,
            tan,
            n,
            ruling: field.ruling(tan, n, out, e)?,
        })
    }
}

/// An affine map taking each point of an edge to the end of its ruling (the pin's `Affine`).
#[derive(Clone, Copy, Debug)]
enum Affine {
    Translate(Vec3),
    /// Points scaled by `scale` about the axis through `c` along `a` (in its square plane),
    /// then moved by `shift`.
    Radial {
        c: Point3,
        a: Vec3,
        scale: f64,
        shift: Vec3,
    },
}

impl Affine {
    /// Whether the map takes each reading's point to the end of its ruling within `tol`; one about
    /// an axis is made by turning the first ruling, and each reading has to lie on that too.
    fn holds(&self, samples: &[Reading], d: f64, tol: f64) -> bool {
        let end = |s: &Reading| s.p + s.ruling * d;
        let turned = match *self {
            Self::Translate(_) => true,
            Self::Radial { c, a, .. } => {
                let of = |p: Point3| {
                    let along = (p - c).dot(a);
                    ((p - c - a * along).length(), along)
                };
                let off = |p: Point3, q: Point3| {
                    let ((r, h), (s, k)) = (of(p), of(q));
                    fmath::hypot(r - s, h - k)
                };
                samples.first().is_some_and(|f| {
                    samples
                        .iter()
                        .all(|s| off(s.p, f.p) <= tol && off(end(s), end(f)) <= tol)
                })
            }
        };
        turned
            && samples
                .iter()
                .all(|s| self.apply(s.p).distance(end(s)) <= tol)
    }

    fn apply(&self, p: Point3) -> Point3 {
        match *self {
            Self::Translate(v) => p + v,
            Self::Radial { c, a, scale, shift } => {
                let q = p - c;
                let along = q.dot(a);
                c + (q - a * along) * scale + a * along + shift
            }
        }
    }
}

/// The affine map the rulings (scaled by `d`) make of the sampled edge, when there is one: a
/// constant ruling translates; on a circular arc, rulings keeping their radial and axial parts
/// (and none along the arc) scale about its axis and shift along it (the pin's `affine`).
fn affine(samples: &[Reading], d: f64, eps: f64) -> Option<Affine> {
    let first = samples.first()?;
    if samples
        .iter()
        .all(|s| (s.ruling - first.ruling).length() * d <= eps)
    {
        return Some(Affine::Translate(first.ruling * d));
    }
    let k = samples.len();
    let (a, b, c) = (
        samples.get(k / 6)?.p,
        samples.get(k / 2)?.p,
        samples.get(k - 1 - k / 6)?.p,
    );
    let (u, v) = (b - a, c - a);
    let w = u.cross(v);
    let ww = w.dot(w);
    // the pin's 1e-24: three points on one line have no circle
    if ww.partial_cmp(&1e-24) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    let centre = a + (v.cross(w) * u.dot(u) + w.cross(u) * v.dot(v)) * (1.0 / (2.0 * ww));
    let axis = unit(w)?;
    let radius = (a - centre).length();
    let (mut radial, mut along) = (None, None);
    for s in samples {
        let q = s.p - centre;
        if q.dot(axis).abs() > eps || (q.length() - radius).abs() > eps {
            return None;
        }
        let rho = unit(q)?;
        let (x, y) = (s.ruling.dot(rho) * d, s.ruling.dot(axis) * d);
        if (s.ruling.dot(s.tan) * d).abs() > eps
            || radial.is_some_and(|x0: f64| (x - x0).abs() > eps)
            || along.is_some_and(|y0: f64| (y - y0).abs() > eps)
        {
            return None;
        }
        radial.get_or_insert(x);
        along.get_or_insert(y);
    }
    Some(Affine::Radial {
        c: centre,
        a: axis,
        scale: 1.0 + radial? / radius,
        shift: axis * along?,
    })
}

/// What reading the rulings along an edge found (the pin's `Sampled`).
#[derive(Clone, Copy, Debug)]
struct Sampled {
    first: Reading,
    last: Reading,
    planar: bool,
    affine: Option<Affine>,
}

/// The fractions of an edge (0 and 1 included, rising) its rulings are read at: [`SAMPLES`] even
/// ones, or [`PER_SPAN`] for each span of the face beside it where that is a net, and
/// [`PER_SPAN`] inside each span of the edge itself where it is one, with its knots: a bend
/// between two even places is on some span of either.
fn watched(
    edge: &Edge<'_>,
    base: &NurbsCurve<3>,
    curve: &Curve,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, StripError> {
    let beside = edge.body.face(edge.face).map_or(0, |f| match f.surface() {
        Surface::Nurbs(n) => [ParamAxis::U, ParamAxis::V]
            .map(|a| n.knot_vector(a).knots().len())
            .iter()
            .sum(),
        _ => 0,
    });
    // the knots read, and the places listed of each and sorted
    let listed = (1 + PER_SPAN) * (beside + base.knots().len()) + SAMPLES;
    follow::pay_list(listed, budget, stop)?;
    let spans = |k: &KnotVector| k.breakpoints().count().saturating_sub(1);
    let face = edge.body.face(edge.face).map_or(0, |f| match f.surface() {
        Surface::Nurbs(n) => [ParamAxis::U, ParamAxis::V]
            .map(|a| spans(n.knot_vector(a)))
            .iter()
            .sum(),
        _ => 0,
    });
    let even = SAMPLES.max(PER_SPAN * face + 1);
    let mut at: Vec<f64> = (0..even).map(|k| k as f64 / (even - 1) as f64).collect();
    if matches!(curve, Curve::Nurbs(_)) {
        let d = base.domain();
        let breaks: Vec<f64> = base.knot_vector().breakpoints().map(|(t, _)| t).collect();
        for w in breaks.windows(2) {
            if let [a, z] = *w {
                at.extend((0..PER_SPAN).map(|q| {
                    let t = a + (z - a) * q as f64 / PER_SPAN as f64;
                    ((t - d.min()) / (d.max() - d.min())).clamp(0.0, 1.0)
                }));
            }
        }
        at.sort_by(f64::total_cmp);
        at.dedup();
    }
    Ok(at)
}

/// The rulings at the places of `watch`, and the affine map of the strip if there is one: found
/// within `eps`, as the pin's, and kept only where it is as wide as asked, within `near`.
#[allow(
    clippy::too_many_arguments,
    reason = "the edge, its field, the two tolerances and the work"
)]
fn sampled(
    edge: &Edge<'_>,
    base: &NurbsCurve<3>,
    field: &Field,
    [eps, near]: [f64; 2],
    watch: &[f64],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Sampled, StripError> {
    let d = field.distance;
    let mut samples = Vec::with_capacity(watch.len());
    for &f in watch {
        samples.push(edge.at(base, field, f, budget, stop)?);
    }
    let (Some(&first), Some(&last)) = (samples.first(), samples.last()) else {
        return refused(StripRefusal::NoTangent(edge.id));
    };
    // a plane through the edge and its rulings, when everything lies in one
    let planar = unit(first.tan.cross(first.ruling)).is_some_and(|nn| {
        samples
            .iter()
            .flat_map(|s| [s.p, s.p + s.ruling * d])
            .all(|q| (q - first.p).dot(nn).abs() <= eps.min(near))
    });
    Ok(Sampled {
        first,
        last,
        planar,
        affine: affine(&samples, d, eps).filter(|m| m.holds(&samples, d, near)),
    })
}

/// An edge's form along the chain, its curve and the curve's interval.
type Form = (NurbsCurve<3>, Curve, Extent1d);

/// The edge's exact NURBS form over its interval, run along the chain: a net's numbers are paid for
/// before they are cut, copied and turned round.
fn base_form(
    body: &Brep,
    e: EdgeId,
    forward: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Form, StripError> {
    let edge = body
        .edge(e)
        .ok_or(StripError::Refused(StripRefusal::NotAnEdge(e)))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return refused(StripRefusal::NotAnEdge(e));
    };
    if matches!(curve, Curve::Parabola(_)) {
        return Err(StripError::Unsupported(StripUnsupported::Curve(e)));
    }
    let numbers = match curve {
        Curve::Nurbs(c) => c.knots().len() + 4 * c.points().len(),
        // a few arcs at most
        _ => 1,
    };
    follow::pay_list(3 * numbers, budget, stop)?;
    let form = curve
        .nurbs_over(*interval)
        .map_err(|_| StripError::Unsupported(StripUnsupported::Curve(e)))?;
    Ok((
        if forward { form } else { form.reversed() },
        curve.clone(),
        *interval,
    ))
}

/// A straight edge's form (degree 1, one span) as the cubic it also is, by exact degree
/// elevation; any other curve as it is (the pin's `cubic_if_straight`).
fn cubic_if_straight(c: NurbsCurve<3>) -> Result<NurbsCurve<3>, StripError> {
    if c.degree() == 1 && c.points().len() == 2 {
        return Ok(c.elevate(2)?);
    }
    Ok(c)
}

/// `c` without the joints it does not need: at each interior knot repeated to its degree, one
/// copy removed while the certified bound of the whole move from `c` stays within `tol` (the pin's
/// `without_smooth_joints`). A rational curve stays as it is, as the pin leaves it.
fn without_smooth_joints(
    c: &NurbsCurve<3>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsCurve<3>, StripError> {
    follow::pay_list(c.knots().len(), budget, stop)?;
    let mut curve = c.clone();
    if c.weights().is_some() {
        return Ok(curve);
    }
    let (p, d) = (c.degree(), c.domain());
    for (t, m) in c.knot_vector().breakpoints() {
        if m < p || t <= d.min() || t >= d.max() {
            continue;
        }
        follow::pay(1 + curve.points().len() / 64, budget, stop)?;
        if let Ok(r) = curve.remove_knot_against(c, t, 1, tol)
            && r.removed == 1
        {
            curve = r.curve;
        }
    }
    Ok(curve)
}

/// The rational basis of `c` at `t` and its first two derivatives: (control point index,
/// [R, R', R'']) (the pin's `rational_basis`).
fn rational_basis(c: &NurbsCurve<3>, t: f64) -> Option<Vec<(usize, [f64; 3])>> {
    let d = c.domain();
    let t = t.clamp(d.min(), d.max());
    let side = if t >= d.max() {
        Approach::Below
    } else {
        Approach::Above
    };
    let b = c.knot_vector().basis_derivs::<3>(t, side).ok()?;
    let first = b.first();
    let p = c.degree();
    let w = |j: usize| {
        c.weights()
            .and_then(|w| w.get(first + j).copied())
            .unwrap_or(1.0)
    };
    let nd = |j: usize, k: usize| b.row(k).and_then(|r| r.get(j)).copied().unwrap_or(0.0);
    let weight = |k: usize| (0..=p).map(|j| nd(j, k) * w(j)).sum::<f64>();
    let (w0, w1, w2) = (weight(0), weight(1), weight(2));
    if w0.abs().partial_cmp(&1e-300) != Some(core::cmp::Ordering::Greater) {
        return None;
    }
    Some(
        (0..=p)
            .map(|j| {
                let r = nd(j, 0) * w(j) / w0;
                let r1 = (nd(j, 1) * w(j) - r * w1) / w0;
                let r2 = (nd(j, 2) * w(j) - 2.0 * r1 * w1 - r * w2) / w0;
                (first + j, [r, r1, r2])
            })
            .collect(),
    )
}

/// `c` with the Cartesian control points `pts`, its knots and weights kept.
fn with_points(c: &NurbsCurve<3>, pts: &[Point3]) -> Result<NurbsCurve<3>, StripError> {
    Ok(NurbsCurve::new(
        c.knot_vector().clone(),
        pts.iter().map(|p| p.to_array()).collect(),
        c.weights().map(<[f64]>::to_vec),
    )?)
}

/// One end of a strip, in the chain's direction.
#[derive(Clone, Copy, Debug)]
struct End {
    at: Point3,
    ruling: Vec3,
    top: Point3,
    /// The unit tangent of the strip's far edge there, and the face's normal.
    tangent: Vec3,
    normal: Vec3,
}

/// The strip on one edge (the pin's `Strip`).
struct Strip {
    edge: EdgeId,
    /// The edge's own curve, and its NURBS form run along the chain.
    curve: Curve,
    base: NurbsCurve<3>,
    /// The far edge (from the start's ruling end to the end's).
    top: NurbsCurve<3>,
    /// The plane's frame of a planar strip.
    plane: Option<(Point3, Vec3, Vec3)>,
    /// A plane through a straight edge: its far edge is the line between its corners.
    line: bool,
    /// The axis (a point, a direction) of a strip that is a piece of a cone, or of a cylinder
    /// (a circle moved along its own axis): the face is revolved about it.
    cone: Option<(Point3, Vec3)>,
    /// The scale of a radial strip (a ring's or a cone's).
    scale: f64,
    /// How far the centre of an arc's far edge is from the arc's.
    shift: Vec3,
    start: End,
    end: End,
}

impl Strip {
    fn new(
        edge: EdgeId,
        curve: Curve,
        base: NurbsCurve<3>,
        top: NurbsCurve<3>,
        s: &Sampled,
        d: f64,
        eps: f64,
    ) -> Self {
        let (first, last) = (s.first, s.last);
        let line = s.planar && matches!(curve, Curve::Line(_)) && s.affine.is_some();
        let tangent = |f: f64| {
            point_tangent(&top, f)
                .and_then(|(_, t)| unit(t))
                .unwrap_or(first.tan)
        };
        let end = |r: Reading, tan: Vec3| End {
            at: r.p,
            ruling: r.ruling,
            top: r.p + r.ruling * d,
            tangent: tan,
            normal: r.n,
        };
        let (cone, scale) = match s.affine {
            // the pin's 1e-12: a scale of one is a cylinder (ruled), not a cone
            Some(Affine::Radial { c, a, scale, .. })
                if !s.planar && (scale - 1.0).abs() > 1e-12 =>
            {
                (Some((c, a)), scale)
            }
            Some(Affine::Radial { scale, .. }) => (None, scale),
            // a circle moved along its own axis is a piece of the circle's cylinder: decided
            // from the edge's form and the one ruling (within the tolerance that found it
            // constant), and revolved as a cone of one scale is (the pin builds the ruled
            // NURBS form of the same surface)
            Some(Affine::Translate(v)) if !s.planar => match &curve {
                Curve::Circle(c) => {
                    let axis = Vec3::from(c.frame().z());
                    let off = v - axis * v.dot(axis);
                    (
                        (off.length() <= eps && v.dot(axis).abs() > eps)
                            .then_some((c.frame().origin(), axis)),
                        1.0,
                    )
                }
                _ => (None, 1.0),
            },
            _ => (None, 1.0),
        };
        Self {
            edge,
            curve,
            start: end(first, tangent(0.0)),
            end: end(last, tangent(1.0)),
            plane: s.planar.then_some((first.p, first.tan, first.ruling)),
            base,
            top,
            line,
            cone,
            scale,
            shift: match s.affine {
                Some(Affine::Translate(v)) => v,
                _ => Vec3::ZERO,
            },
        }
    }
}

/// Which strip of a joint: the one ending there or the one starting there.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Side {
    In,
    Out,
}

/// How the strips meet at a vertex of the chain (or end at a free end of it).
#[derive(Clone, Copy, Debug)]
enum Joint {
    /// One side edge from the vertex up the ruling to `top`.
    Shared { at: Point3, top: Point3 },
    /// Mitred: the edge from the vertex to where the far edges meet (`m`); a curved strip
    /// keeps its own side edge and gets a triangle up to `m`.
    Mitre {
        at: Point3,
        m: Point3,
        incoming: Option<Point3>,
        outgoing: Option<Point3>,
    },
    /// Rounded: each strip's own side edge and the sector revolved from one into the other
    /// about `axis` through the vertex by `turn`.
    Round {
        at: Point3,
        incoming: Point3,
        axis: Vec3,
        turn: f64,
        outgoing: Point3,
    },
}

fn joint(
    a: Option<&Strip>,
    b: Option<&Strip>,
    rulings: &Rulings,
    corners: Corners,
    eps: f64,
) -> Result<Joint, StripError> {
    let (a, b) = match (a, b) {
        (Some(a), Some(b)) => (a, b),
        (Some(a), None) => {
            return Ok(Joint::Shared {
                at: a.end.at,
                top: a.end.top,
            });
        }
        (None, Some(b)) => {
            return Ok(Joint::Shared {
                at: b.start.at,
                top: b.start.top,
            });
        }
        (None, None) => return refused(StripRefusal::Edges(0)),
    };
    let (ea, eb) = (&a.end, &b.start);
    let vertex = ea.at;
    if (ea.ruling - eb.ruling).length() <= SAME_RULING {
        return Ok(Joint::Shared {
            at: vertex,
            top: ea.top.midpoint(eb.top),
        });
    }
    // where the far edges, carried on straight, meet: lam along the incoming one past its
    // end, mu along the outgoing one past its start (the pin's 1e-12, 100 eps and 1e3 reach)
    let meet = || -> Option<(Point3, f64, f64)> {
        let (p, q, u, v) = (ea.top, eb.top, ea.tangent, eb.tangent);
        let w = p - q;
        let (uu, uv, vv, uw, vw) = (u.dot(u), u.dot(v), v.dot(v), u.dot(w), v.dot(w));
        let den = uu * vv - uv * uv;
        if den < 1e-12 {
            return None;
        }
        let (lam, mu) = ((uv * vw - vv * uw) / den, (uu * vw - uv * uw) / den);
        let (x, y) = (p + u * lam, q + v * mu);
        (x.distance(y) <= eps * 100.0 && lam.abs() < 1e3 * (1.0 + ea.at.distance(ea.top)))
            .then(|| (x.midpoint(y), lam, mu))
    };
    // an inside corner (the strips overlap) is cut back where the far edges meet
    let inside = eb.ruling.dot(ea.tangent) - ea.ruling.dot(eb.tangent) < -1e-9;
    if corners == Corners::Mitre || inside {
        let (m, lam, mu) =
            meet().ok_or(StripError::Refused(StripRefusal::FarEdgesApart(vertex)))?;
        let convex = lam > 0.0 && mu < 0.0;
        let concave = lam < 0.0 && mu > 0.0;
        if !(convex || concave) {
            return refused(StripRefusal::StripsCross(vertex));
        }
        if concave && !(a.line && b.line) {
            return Err(StripError::Unsupported(StripUnsupported::CutBackCurved(
                vertex,
            )));
        }
        // a strip that is not a plane keeps its side edge and gets a triangle up to the mitre
        let own = |s: &Strip, e: &End| s.plane.is_none().then_some(e.top);
        return Ok(Joint::Mitre {
            at: vertex,
            m,
            incoming: own(a, ea),
            outgoing: own(b, eb),
        });
    }
    // rounded: the incoming ruling turned into the outgoing one about an axis both keep the
    // same angle to (the reference direction, or the faces' normal: a cone), else about the
    // axis square to both (a flat sector)
    let mut axes: Vec<Vec3> = Vec::new();
    if let Rulings::Angle {
        reference: Some(r), ..
    } = rulings
    {
        axes.extend(unit(*r));
    }
    let flat = |x: Vec3, ax: Vec3| x - ax * x.dot(ax);
    let turn_about = |ax: Vec3| {
        let (pa, pb) = (flat(ea.ruling, ax), flat(eb.ruling, ax));
        fmath::atan2(pa.cross(pb).dot(ax), pa.dot(pb))
    };
    // most a corner turns: past it the strips turn back on each other
    let most = core::f64::consts::PI - 1e-6;
    // the line halfway between the two normals takes rulings along them into each other by
    // half a turn, the long way: the flat sector between them is meant there. The answer jumps at
    // that limit: at normals square to each other, rulings that lean alike out of the normals'
    // plane by less than some 3.5e-7 get the sector, past it the cone about this line. A
    // reference asked for goes first either way
    axes.extend(unit(ea.normal + eb.normal).filter(|ax| turn_about(*ax).abs() < most));
    let axis = axes
        .into_iter()
        .find(|ax| {
            (ea.ruling.dot(*ax) - eb.ruling.dot(*ax)).abs() <= 1e-9
                && flat(ea.ruling, *ax).length() > 1e-6
                && flat(eb.ruling, *ax).length() > 1e-6
        })
        .or_else(|| unit(ea.ruling.cross(eb.ruling)))
        .ok_or(StripError::Refused(StripRefusal::TurnBack(vertex)))?;
    let turn = turn_about(axis);
    let (axis, turn) = if turn < 0.0 {
        (-axis, -turn)
    } else {
        (axis, turn)
    };
    if !(turn > 1e-9 && turn < most) {
        return refused(StripRefusal::TurnBack(vertex));
    }
    Ok(Joint::Round {
        at: vertex,
        incoming: ea.top,
        axis,
        turn,
        outgoing: eb.top,
    })
}

impl Joint {
    /// The points a strip's side runs through from the joint's vertex up, and the point its
    /// far edge starts or ends at.
    fn side(&self, which: Side, s: &Strip) -> (Vec<Point3>, Point3) {
        match *self {
            Self::Shared { at, top } => (vec![at, top], top),
            Self::Round {
                at,
                incoming,
                outgoing,
                ..
            } => {
                let top = if which == Side::In {
                    incoming
                } else {
                    outgoing
                };
                (vec![at, top], top)
            }
            Self::Mitre {
                at,
                m,
                incoming,
                outgoing,
            } => {
                if let Some(top) = if which == Side::In {
                    incoming
                } else {
                    outgoing
                } {
                    return (vec![at, top], top);
                }
                if s.line {
                    return (vec![at, m], m);
                }
                // a plane under a curved far edge: on along the mitre's far edge to it
                let top = if which == Side::In {
                    s.end.top
                } else {
                    s.start.top
                };
                (vec![at, m, top], top)
            }
        }
    }
}

/// The face of `pts` (three, in order) on their plane, as a sheet.
fn polygon(pts: &[Point3], cx: &mut Cx<'_>) -> Result<Brep, StripError> {
    let (Some(&a), Some(&b), Some(&c)) = (pts.first(), pts.get(1), pts.get(2)) else {
        return refused(StripRefusal::Edges(pts.len()));
    };
    let frame =
        plane_frame(a, b - a, c - a).ok_or(StripError::Refused(StripRefusal::NoDirection))?;
    let segs: Vec<Segment> = pts
        .iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(&s, &e)| Segment::Line {
            start: flat(&frame, s),
            end: flat(&frame, e),
        })
        .collect();
    planar_sheet(segs, &frame, cx)
}

/// The frame of the plane through `o` spanned by `u` (its x) and `v`.
fn plane_frame(o: Point3, u: Vec3, v: Vec3) -> Option<Frame> {
    Frame::new(o, unit(u.cross(v))?, u)
}

/// `p` in a frame's x, y plane.
fn flat(frame: &Frame, p: Point3) -> Point2 {
    let q = p - frame.origin();
    Point2::new(q.dot(Vec3::from(frame.x())), q.dot(Vec3::from(frame.y())))
}

fn planar_sheet(outer: Vec<Segment>, frame: &Frame, cx: &mut Cx<'_>) -> Result<Brep, StripError> {
    let region = Region::new(outer, Vec::new(), cx.doc.resolution())
        .map_err(|e| StripError::Make(MakeError::from(e)))?;
    Ok(sheet(core::slice::from_ref(&region), frame, cx)?.body)
}

/// The face revolved from the line `from -> to` about the axis through `c` along `axis`
/// (unit) by `turn` (radians, right-handed), as a sheet: a cone, a cone sector with its apex
/// on the axis, or a flat sector.
fn revolved(
    c: Point3,
    axis: Vec3,
    from: Point3,
    to: Point3,
    turn: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, StripError> {
    let radial = |p: Point3| {
        let q = p - c;
        q - axis * q.dot(axis)
    };
    let Some(x) = unit(radial(from)).or_else(|| unit(radial(to))) else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(c, x.cross(axis), x) else {
        return Ok(None);
    };
    let at = |p: Point3| {
        let q = p - c;
        Point2::new(q.dot(x), q.dot(axis))
    };
    let profile = Polycurve::new(
        vec![Segment::Line {
            start: at(from),
            end: at(to),
        }],
        cx.doc.resolution(),
    )
    .map_err(|e| StripError::Make(MakeError::from(e)))?;
    let made = revolve_open(
        &profile,
        &[false],
        &frame,
        Turn::Partial {
            from: 0.0,
            to: turn,
        },
        cx,
    )?;
    Ok(Some(made.body))
}

/// A 2D arc segment of the circle about `centre` (3D, in the plane) from `a` to `b`, running
/// as `tangent` (at `a`) says.
fn arc(frame: &Frame, centre: Point3, a: Point3, b: Point3, tangent: Vec3) -> Segment {
    let (c2, a2, b2) = (flat(frame, centre), flat(frame, a), flat(frame, b));
    let t2 = (
        tangent.dot(Vec3::from(frame.x())),
        tangent.dot(Vec3::from(frame.y())),
    );
    let r = (a2.x - c2.x, a2.y - c2.y);
    let sense = if r.0 * t2.1 - r.1 * t2.0 >= 0.0 {
        Sense::Forward
    } else {
        Sense::Reversed
    };
    Segment::Arc {
        centre: c2,
        start: a2,
        end: b2,
        sense,
    }
}

/// The strip's face on its own, as a sheet: the edge, up the end side (`up_end`, from the
/// edge's end to `top_end`), back along the far edge, down the start side (the pin's
/// `Strip::face`).
fn strip_face(
    s: &Strip,
    k: usize,
    up_start: &[Point3],
    up_end: &[Point3],
    top_start: Point3,
    top_end: Point3,
    cx: &mut Cx<'_>,
) -> Result<Brep, StripError> {
    // a piece of a cone between straight rulings: the start's ruling turned about the cone's
    // axis through the arc's angle, a cone face as the cone
    if let (Some((c, axis)), [_, _], [_, _]) = (s.cone, up_start, up_end)
        && let Some(f) = cone_face(s, c, axis, top_start, cx)?
    {
        return Ok(f);
    }
    let bs = s.start.at;
    let be = s.end.at;
    if let Some((o, t, r)) = s.plane {
        let circle = match &s.curve {
            Curve::Circle(c) => Some(c.frame().origin()),
            _ => None,
        };
        if s.line || circle.is_some() {
            let frame =
                plane_frame(o, t, r).ok_or(StripError::Refused(StripRefusal::NoDirection))?;
            let mut segs = Vec::new();
            let line = |a: Point3, b: Point3| Segment::Line {
                start: flat(&frame, a),
                end: flat(&frame, b),
            };
            match circle {
                Some(c) => segs.push(arc(&frame, c, bs, be, s.start.tangent)),
                None => segs.push(line(bs, be)),
            }
            for (&a, &b) in up_end.iter().zip(up_end.iter().skip(1)) {
                segs.push(line(a, b));
            }
            match circle {
                // the far edge of a ring: the arc's image, about the same centre (the ring is
                // planar, so the shift is within the classification tolerance); of an arc moved
                // in its plane: about the centre moved with it
                Some(c) => {
                    let back = if s.scale >= 0.0 {
                        -s.end.tangent
                    } else {
                        s.end.tangent
                    };
                    segs.push(arc(&frame, c + s.shift, top_end, top_start, back));
                }
                None => segs.push(line(top_end, top_start)),
            }
            for (&a, &b) in up_start.iter().zip(up_start.iter().skip(1)).rev() {
                segs.push(line(b, a));
            }
            return planar_sheet(segs, &frame, cx);
        }
    }
    if up_start.len() != 2 || up_end.len() != 2 {
        return Err(StripError::Unsupported(StripUnsupported::BentSide {
            strip: k,
        }));
    }
    // the ruled surface between the edge's form and the far edge, on their shared knots
    let interval = s.base.domain();
    let a = RuledSide::new(Curve::Nurbs(Arc::new(s.base.clone())), interval);
    let top = if s.line {
        NurbsCurve::new(
            KnotVector::new(
                1,
                vec![
                    interval.min(),
                    interval.min(),
                    interval.max(),
                    interval.max(),
                ],
            )?,
            vec![top_start.to_array(), top_end.to_array()],
            None,
        )?
    } else {
        s.top.clone()
    };
    let b = RuledSide::new(Curve::Nurbs(Arc::new(top)), interval);
    Ok(ruled(&a, &b, Join::Same, cx)?.body)
}

/// The strip's faces: one, or for a strip on a closed edge (its ends one point) its two
/// halves at its form's middle parameter, sharing the side between them (a face here is
/// bounded by distinct ends; the pin's one face with a seam is two here, stitched along it).
fn strip_faces(
    s: &Strip,
    k: usize,
    up_start: &[Point3],
    up_end: &[Point3],
    top_start: Point3,
    top_end: Point3,
    cx: &mut Cx<'_>,
) -> Result<Vec<Brep>, StripError> {
    let zone = cx.doc.resolution().zone().mm();
    if s.start.at.distance(s.end.at) > zone {
        return Ok(vec![strip_face(
            s, k, up_start, up_end, top_start, top_end, cx,
        )?]);
    }
    let d = s.base.domain();
    let mid = 0.5 * (d.min() + d.max());
    let (b0, b1) = s.base.split(mid)?;
    let (t0, t1) = s.top.split(mid)?;
    let at = point(&s.base, 0.5).ok_or(StripError::Refused(StripRefusal::NoTangent(s.edge)))?;
    let top = point(&s.top, 0.5).ok_or(StripError::Refused(StripRefusal::NoTangent(s.edge)))?;
    let ruling = unit(top - at).ok_or(StripError::Refused(StripRefusal::NoTangent(s.edge)))?;
    let far = point_tangent(&s.top, 0.5)
        .and_then(|(_, t)| unit(t))
        .unwrap_or(s.start.tangent);
    let middle = End {
        at,
        ruling,
        top,
        tangent: far,
        normal: s.start.normal,
    };
    let half = |base: NurbsCurve<3>, top: NurbsCurve<3>, start: End, end: End| Strip {
        edge: s.edge,
        curve: s.curve.clone(),
        base,
        top,
        plane: s.plane,
        line: s.line,
        cone: s.cone,
        scale: s.scale,
        shift: s.shift,
        start,
        end,
    };
    let first = half(b0, t0, s.start, middle);
    let second = half(b1, t1, middle, s.end);
    let side = [at, top];
    Ok(vec![
        strip_face(&first, k, up_start, &side, top_start, top, cx)?,
        strip_face(&second, k, &side, up_end, top, top_end, cx)?,
    ])
}

/// A cone strip's face: its start ruling revolved about the axis through the arc's turn.
fn cone_face(
    s: &Strip,
    c: Point3,
    axis: Vec3,
    top_start: Point3,
    cx: &mut Cx<'_>,
) -> Result<Option<Brep>, StripError> {
    let (bs, be) = (s.start.at, s.end.at);
    let Some(pm) = point(&s.base, 0.5) else {
        return Ok(None);
    };
    let radial = |p: Point3| {
        let q = p - c;
        q - axis * q.dot(axis)
    };
    let angle_to = |p: Point3| {
        let (a, b) = (radial(bs), radial(p));
        fmath::atan2(a.cross(b).dot(axis), a.dot(b))
    };
    // the turn to the end, the way the edge runs (through its middle); a closed arc is a turn
    let half = angle_to(pm);
    let mut turn = angle_to(be);
    let tau = core::f64::consts::TAU;
    if bs.distance(be) <= 1e-9 * (1.0 + radial(bs).length()) {
        turn = tau.copysign(half);
    } else if half > 0.0 && turn < 0.0 {
        turn += tau;
    } else if half < 0.0 && turn > 0.0 {
        turn -= tau;
    }
    let (axis, turn) = if turn < 0.0 {
        (-axis, -turn)
    } else {
        (axis, turn)
    };
    revolved(c, axis, bs, top_start, turn, cx)
}

/// The joint's own faces: a round corner's sector, a mitre's triangles.
fn corner_faces(j: &Joint, cx: &mut Cx<'_>) -> Result<Vec<Brep>, StripError> {
    match *j {
        Joint::Shared { .. } => Ok(Vec::new()),
        Joint::Mitre {
            at,
            m,
            incoming,
            outgoing,
        } => {
            let mut out = Vec::new();
            if let Some(top) = incoming {
                out.push(polygon(&[at, m, top], cx)?);
            }
            if let Some(top) = outgoing {
                out.push(polygon(&[at, top, m], cx)?);
            }
            Ok(out)
        }
        Joint::Round {
            at,
            incoming,
            axis,
            turn,
            ..
        } => Ok(revolved(at, axis, at, incoming, turn, cx)?
            .into_iter()
            .collect()),
    }
}

/// The strips of a ruled surface and its chain, before its joints.
struct Plan {
    chain: Vec<(EdgeId, bool)>,
    closed: bool,
    eps: f64,
    strips: Vec<Strip>,
    free: Vec<bool>,
    /// Whether each is proved not to meet itself.
    proved: Vec<bool>,
    /// The bend of each far edge that is too tight for the full check.
    bends: Vec<Option<follow::Bend>>,
}

fn checked(r: &RuledStrip) -> Result<Rulings, StripError> {
    let d = r.distance;
    if !(d.is_finite() && d > 0.0 && d < WIDEST) {
        return refused(StripRefusal::Distance(d));
    }
    let direction = |v: Vec3| {
        unit(v)
            .filter(|u| u.is_finite())
            .ok_or(StripError::Refused(StripRefusal::NoDirection))
    };
    Ok(match r.rulings {
        Rulings::Angle { angle, reference } => {
            if !(angle.is_finite() && angle.abs() <= core::f64::consts::TAU) {
                return refused(StripRefusal::Angle(angle));
            }
            Rulings::Angle {
                angle,
                reference: reference.map(direction).transpose()?,
            }
        }
        Rulings::Direction(v) => Rulings::Direction(direction(v)?),
        m => m,
    })
}

/// The chain of `edges`, each edge's rulings read, and its strips with their far edges (the
/// pin's `planned`): a free strip on `r`'s handles, or with a far edge that follows its rulings'
/// ends within `tol` ([`follow`]; `None`: the approximation tolerance, or a thousandth of a strip
/// narrower than that allows). One that folds over or lies on itself is refused.
fn plan(
    body: &Brep,
    edges: &[EdgeId],
    r: &RuledStrip,
    tol: Option<f64>,
    cx: &mut Cx<'_>,
) -> Result<Plan, StripError> {
    let mut budget = cx.budget();
    let made = planned(
        body,
        edges,
        r,
        tol,
        cx.doc.resolution(),
        &mut budget,
        cx.stop,
    );
    // the plan has no report of its own
    cx.scratch.note_unreported(budget.used());
    made
}

/// A chain of edges, each one's form run along the chain, and the face beside it.
struct Beside<'b> {
    chain: Vec<(EdgeId, bool)>,
    closed: bool,
    forms: Vec<Form>,
    sides: Vec<Edge<'b>>,
}

/// The chain of `edges` and the face the directions are taken from beside each: `face` where the
/// edge borders it ([`RuledStrip::face`]).
fn beside<'b>(
    body: &'b Brep,
    edges: &[EdgeId],
    face: Option<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Beside<'b>, StripError> {
    let (chain, closed) = chained(body, edges, budget, stop)?;
    let mut picks = Picks::of(body, &chain, closed, face, budget, stop)?;
    let mut forms = Vec::with_capacity(chain.len());
    for &(e, forward) in &chain {
        forms.push(base_form(body, e, forward, budget, stop)?);
    }
    picks.carry(
        None,
        &mut |j, _, _| Ok(forms.get(j).and_then(ends_of)),
        budget,
        stop,
    )?;
    let sides = (0..chain.len())
        .map(|j| picks.side(j))
        .collect::<Result<_, _>>()?;
    Ok(Beside {
        chain,
        closed,
        forms,
        sides,
    })
}

/// The points a form starts and ends at.
fn ends_of((form, ..): &Form) -> Option<[Point3; 2]> {
    Some([point(form, 0.0)?, point(form, 1.0)?])
}

/// The faces beside each edge of a chain and the one chosen among them.
struct Picks<'b, 'c> {
    body: &'b Brep,
    chain: &'c [(EdgeId, bool)],
    closed: bool,
    /// The faces beside each edge, and whether each one's loop runs it the chain's way.
    around: Vec<Vec<(FaceId, bool)>>,
    chosen: Vec<Option<usize>>,
}

impl<'b, 'c> Picks<'b, 'c> {
    /// `face` beside each edge that borders it; where none does, the face beside most of the chain.
    fn of(
        body: &'b Brep,
        chain: &'c [(EdgeId, bool)],
        closed: bool,
        face: Option<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, StripError> {
        let mut around: Vec<Vec<(FaceId, bool)>> = Vec::with_capacity(chain.len());
        for &(e, forward) in chain {
            let edge = body
                .edge(e)
                .ok_or(StripError::Refused(StripRefusal::NotAnEdge(e)))?;
            // read here, counted and compared
            follow::pay_list(3 * edge.fins().len(), budget, stop)?;
            around.push(
                edge.fins()
                    .map(|fin| (fin.face, (fin.sense == Sense::Forward) == forward))
                    .collect(),
            );
        }
        let mut chosen: Vec<Option<usize>> = around
            .iter()
            .map(|list| list.iter().position(|(f, _)| Some(*f) == face))
            .collect();
        if chosen.iter().all(Option::is_none) {
            let mut count: std::collections::BTreeMap<FaceId, usize> =
                std::collections::BTreeMap::new();
            for (f, _) in around.iter().flatten() {
                *count.entry(*f).or_default() += 1;
            }
            chosen = around
                .iter()
                .map(|list| {
                    (0..list.len()).max_by_key(|k| {
                        list.get(*k).map(|(f, _)| {
                            (count.get(f).copied().unwrap_or(0), core::cmp::Reverse(*f))
                        })
                    })
                })
                .collect();
        }
        Ok(Self {
            body,
            chain,
            closed,
            around,
            chosen,
        })
    }

    /// The edges before and after edge `j`.
    fn neighbours(&self, j: usize) -> [Option<usize>; 2] {
        let n = self.chain.len();
        [
            j.checked_sub(1).or_else(|| self.closed.then(|| n - 1)),
            (j + 1 < n)
                .then_some(j + 1)
                .or_else(|| self.closed.then_some(0)),
        ]
    }

    /// Carries the choice on from a chosen neighbour across the vertex they share, to the face whose
    /// normal agrees best; `ends` gives the points an edge starts and ends at.
    ///
    /// Round after round along the chain, each edge asked again only once a neighbour was chosen
    /// since: nothing else changes what it finds. Done at once when edge `only` has its face.
    fn carry(
        &mut self,
        only: Option<usize>,
        ends: &mut impl FnMut(usize, &mut Budget, &Stop) -> Result<Option<[Point3; 2]>, StripError>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StripError> {
        follow::pay_list(self.chosen.len(), budget, stop)?;
        let is_open = |chosen: &[Option<usize>], j: usize| chosen.get(j) == Some(&None);
        let mut round: std::collections::BTreeSet<usize> = (0..self.chosen.len())
            .filter(|&j| is_open(&self.chosen, j))
            .filter(|&j| {
                let known = |k: usize| !is_open(&self.chosen, k);
                self.neighbours(j).into_iter().flatten().any(known)
            })
            .collect();
        let settled = |chosen: &[Option<usize>]| only.is_some_and(|j| !is_open(chosen, j));
        while !round.is_empty() && !settled(&self.chosen) {
            let mut later = std::collections::BTreeSet::new();
            while !settled(&self.chosen)
                && let Some(j) = round.pop_first()
            {
                let Some(points) = ends(j, budget, stop)? else {
                    continue;
                };
                let Some(pick) = self.agreeing(j, points, budget, stop)? else {
                    continue;
                };
                if let Some(slot) = self.chosen.get_mut(j) {
                    *slot = Some(pick);
                }
                for k in self.neighbours(j).into_iter().flatten() {
                    if is_open(&self.chosen, k) {
                        let into = if k > j { &mut round } else { &mut later };
                        into.insert(k);
                    }
                }
            }
            round = later;
        }
        Ok(())
    }

    /// The face beside edge `j` whose normal agrees best with that of a chosen neighbour's at the
    /// one of `points` they share: the last of those that agree as well.
    fn agreeing(
        &self,
        j: usize,
        points: [Point3; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<usize>, StripError> {
        for (k, p) in self.neighbours(j).into_iter().zip(points) {
            let Some(&(face, _)) = k.and_then(|k| {
                let chosen = self.chosen.get(k).copied().flatten()?;
                self.around.get(k)?.get(chosen)
            }) else {
                continue;
            };
            let Some(want) = face_normal_at(self.body, face, p, budget, stop)? else {
                continue;
            };
            let mut best: Option<(usize, f64)> = None;
            for (i, (f, _)) in self.around.get(j).into_iter().flatten().enumerate() {
                let dot = face_normal_at(self.body, *f, p, budget, stop)?
                    .map_or(f64::NEG_INFINITY, |n| n.dot(want));
                if best.is_none_or(|(_, b)| dot >= b) {
                    best = Some((i, dot));
                }
            }
            if let Some((i, _)) = best {
                return Ok(Some(i));
            }
        }
        Ok(None)
    }

    /// Edge `j` with the face chosen beside it.
    fn side(&self, j: usize) -> Result<Edge<'b>, StripError> {
        let &(id, _) = self
            .chain
            .get(j)
            .ok_or(StripError::Refused(StripRefusal::Edges(j)))?;
        let (face, runs) = self
            .chosen
            .get(j)
            .copied()
            .flatten()
            .and_then(|k| self.around.get(j)?.get(k).copied())
            .ok_or(StripError::Refused(StripRefusal::NoFace(id)))?;
        Ok(Edge {
            id,
            body: self.body,
            face,
            runs,
        })
    }
}

fn planned(
    body: &Brep,
    edges: &[EdgeId],
    r: &RuledStrip,
    tol: Option<f64>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Plan, StripError> {
    let rulings = checked(r)?;
    let d = r.distance;
    let handles = &r.handles;
    if handles.len() > 10_000 {
        return refused(StripRefusal::Handles { strip: 0, want: 0 });
    }
    // the entries themselves, those with no list or an empty one too
    follow::pay_list(handles.len(), budget, stop)?;
    if tol.is_some() && handles.iter().any(Option::is_some) {
        return refused(StripRefusal::HandlesForClose);
    }
    if handles.iter().flatten().any(|h| h.len() > 100_000) {
        return refused(StripRefusal::Handles { strip: 0, want: 0 });
    }
    let listed = handles.iter().flatten().map(Vec::len).sum::<usize>();
    follow::pay_list(listed, budget, stop)?;
    if handles.iter().flatten().flatten().any(|p| !p.is_finite()) {
        return refused(StripRefusal::Handles { strip: 0, want: 0 });
    }
    let size = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length());
    // the pin's classification tolerance
    let eps = 1e-9 * (1.0 + size + d);
    let tol = tol.unwrap_or_else(|| res.approx().mm().min(1e-3 * d));
    // what a strip taken as exact may be off the width asked: no less than a coordinate is rounded
    let largest = body.bounding_box().map_or(0.0, |b| {
        let of = |p: Point3| {
            p.to_array()
                .into_iter()
                .fold(0.0, |m: f64, x| m.max(x.abs()))
        };
        of(b.min()).max(of(b.max()))
    });
    let near = tol.max(32.0 * f64::EPSILON * (largest + d));
    let Beside {
        chain,
        closed,
        forms,
        sides,
    } = beside(body, edges, r.face, budget, stop)?;
    let n = chain.len();
    let field = Field {
        rulings,
        flip: r.flip,
        distance: d,
    };
    let mut readings = Vec::with_capacity(n);
    let mut watches = Vec::with_capacity(n);
    for (side, (form, curve, _)) in sides.iter().zip(&forms) {
        let watch = watched(side, form, curve, budget, stop)?;
        let tols = [eps, near];
        readings.push(sampled(side, form, &field, tols, &watch, budget, stop)?);
        watches.push(watch);
    }
    let zone = res.zone().mm();
    let mut far = Vec::with_capacity(n);
    let mut bends = Vec::with_capacity(n);
    for (k, (((form, _, _), s), (side, watch))) in forms
        .iter()
        .zip(&readings)
        .zip(sides.iter().zip(&watches))
        .enumerate()
    {
        let given = handles.get(k).and_then(Option::as_ref);
        // an exact strip's far edge is its edge's image
        if let Some(m) = s.affine {
            if given.is_some() {
                return refused(StripRefusal::HandlesForExact { strip: k });
            }
            follow::pay_list(4 * form.points().len(), budget, stop)?;
            let pts: Vec<Point3> = form
                .points()
                .iter()
                .map(|p| m.apply(Point3::from_array(*p)))
                .collect();
            far.push((form.clone(), with_points(form, &pts)?));
            bends.push(None);
            continue;
        }
        // a free strip's far curve lies in its edge's spline space: a straight edge is taken as
        // its cubic, and an edge's joints it does not need are removed (the pin's notes)
        follow::pay_list(form.points().len(), budget, stop)?;
        let own = cubic_if_straight(form.clone())?;
        let needed = without_smooth_joints(&own, eps.min(tol), budget, stop)?;
        let ends = [s.first, s.last];
        far.push(if let Some(given) = given {
            let base = follow::knots_for(side, &own, &needed, given.len() + 2, budget, stop)?
                .ok_or_else(|| {
                    StripError::Refused(StripRefusal::Handles {
                        strip: k,
                        want: needed.points().len().saturating_sub(2),
                    })
                })?;
            let [a, b] = ends.map(|r| r.p + r.ruling * d);
            let pts: Vec<Point3> = core::iter::once(a)
                .chain(given.iter().copied())
                .chain([b])
                .collect();
            let top = with_points(&base, &pts)?;
            bends.push(Some(follow::tightest(&base, &top, budget, stop)?));
            (base, top)
        } else {
            let free = follow::Free {
                edge: side,
                own: &own,
                field: &field,
                place: k,
                ends,
                watch,
            };
            let found = follow::followed(&free, &needed, tol, zone, budget, stop)?;
            bends.push(Some(found.bend));
            (found.base, found.top)
        });
    }
    let mut strips = Vec::with_capacity(n);
    let mut free = Vec::with_capacity(n);
    let mut proved = Vec::with_capacity(n);
    for (k, s) in readings.iter().enumerate() {
        let (base, top) = far
            .get(k)
            .cloned()
            .ok_or(StripError::Refused(StripRefusal::Edges(0)))?;
        let curve = forms
            .get(k)
            .map(|f| f.1.clone())
            .ok_or(StripError::Refused(StripRefusal::Edges(0)))?;
        let e = chain
            .get(k)
            .map(|c| c.0)
            .ok_or(StripError::Refused(StripRefusal::Edges(0)))?;
        let given = handles.get(k).is_some_and(Option::is_some);
        free.push(s.affine.is_none());
        let strip = Strip::new(e, curve, base, top, s, d, eps.min(0.5 * near));
        // Handles are the caller's own far curve: its rulings need not stand square to the edge.
        proved.push(clear::clear(
            &clear::Asked {
                base: &strip.base,
                top: &strip.top,
                place: k,
                along: match s.affine {
                    Some(Affine::Translate(v)) => Some(v),
                    _ => None,
                },
                given,
                plain: strip.line
                    || strip.cone.is_some()
                    || matches!(
                        (&s.affine, &strip.plane),
                        (Some(Affine::Radial { .. }), Some(_))
                    ),
                zone,
            },
            budget,
            stop,
        )?);
        // a strip that folds or crosses itself has been refused as that; the caller's own handles are kept
        if let Some(slot) = bends.get_mut(k)
            && let Some(bend) = slot
        {
            if !bend.over && !given {
                return refused(StripRefusal::BendsTooTightly {
                    strip: k,
                    radius: bend.radius,
                    at: bend.at,
                });
            }
            follow::pay_list(3 * strip.top.points().len(), budget, stop)?;
            if bend.radius >= scx_curve::curve_radius_tol(&strip.top) {
                *slot = None;
            }
        }
        strips.push(strip);
    }
    Ok(Plan {
        chain,
        closed,
        eps,
        strips,
        free,
        proved,
        bends,
    })
}

/// The interior control points of each strip's far curve, in chain order: `None` for an
/// exact strip (its far edge is its edge's image), else the fitted curve's: the handles a
/// caller may move and give back in [`RuledStrip::handles`] (the pin's `ruled_far_handles`).
///
/// # Errors
///
/// As [`ruled_strip`], before any face is made.
pub fn far_handles(
    body: &Brep,
    edges: &[EdgeId],
    r: &RuledStrip,
    cx: &mut Cx<'_>,
) -> Result<Vec<Option<Vec<Point3>>>, StripError> {
    let plan = plan(body, edges, r, None, cx)?;
    Ok(plan
        .strips
        .iter()
        .zip(&plan.free)
        .map(|(s, free)| {
            free.then(|| {
                let pts = s.top.points();
                pts.iter()
                    .skip(1)
                    .take(pts.len().saturating_sub(2))
                    .map(|p| Point3::from_array(*p))
                    .collect()
            })
        })
        .collect())
}

/// The ruled surface off the chain of `body`'s `edges` (open or closed, any order), as one
/// sheet (module docs; the pin's `ruled_surface_with`).
///
/// # Errors
///
/// - [`StripError::Refused`] for the settings, the chain, the faces beside it, handles and
///   corners the pin refuses ([`StripRefusal`]).
/// - [`StripError::Unsupported`] for a parabola edge, cutting back a curved strip, and a
///   planar strip on a free curve with a bent side ([`StripUnsupported`]).
/// - The body reads', makers' and stitch's errors, exhausted and cancelled among them.
pub fn ruled_strip(
    body: &Brep,
    edges: &[EdgeId],
    r: &RuledStrip,
    cx: &mut Cx<'_>,
) -> Result<Ruled, StripError> {
    built(body, edges, r, None, cx)
}

/// The ruled surface off the chain of `body`'s `edges` whose free strips' far curves pass
/// within `tol` of their rulings' ends (the pin's `ruled_surface_close`, the law extension's
/// strip): [`ruled_strip`] at a tolerance of the caller's, and without handles.
///
/// # Errors
///
/// As [`ruled_strip`], and [`StripRefusal::Tolerance`] for a `tol` not finite and positive,
/// [`StripRefusal::HandlesForClose`] for handles given, [`StripRefusal::FarStrays`] for a far
/// curve still straying when the rounds run out.
pub fn ruled_strip_close(
    body: &Brep,
    edges: &[EdgeId],
    r: &RuledStrip,
    tol: f64,
    cx: &mut Cx<'_>,
) -> Result<Ruled, StripError> {
    if !(tol.is_finite() && tol > 0.0) {
        return refused(StripRefusal::Tolerance(tol));
    }
    built(body, edges, r, Some(tol), cx)
}

/// The strips of `plan` (within `tol`), their joints and corner faces, stitched into one sheet
/// (the pin's `built`).
fn built(
    body: &Brep,
    edges: &[EdgeId],
    r: &RuledStrip,
    tol: Option<f64>,
    cx: &mut Cx<'_>,
) -> Result<Ruled, StripError> {
    let mark = cx.scratch.owed_mark();
    let Plan {
        chain,
        closed,
        eps,
        strips,
        free,
        proved,
        bends,
    } = plan(body, edges, r, tol, cx)?;
    let rulings = checked(r)?;
    let n = chain.len();
    let mut joints = Vec::with_capacity(n + 1);
    for j in 0..n + usize::from(!closed) {
        let incoming = if j > 0 {
            strips.get(j - 1)
        } else if closed {
            strips.last()
        } else {
            None
        };
        let outgoing = strips.get(j).filter(|_| closed || j < n);
        joints.push(joint(incoming, outgoing, &rulings, r.corners, eps)?);
    }
    let mut sheets: Vec<Brep> = Vec::new();
    let mut pieces: Vec<Piece> = Vec::new();
    for (j, s) in strips.iter().enumerate() {
        let start = joints
            .get(j)
            .ok_or(StripError::Refused(StripRefusal::Edges(0)))?;
        let end = joints
            .get(if closed { (j + 1) % n } else { j + 1 })
            .ok_or(StripError::Refused(StripRefusal::Edges(0)))?;
        let (up_start, top_start) = start.side(Side::Out, s);
        let (up_end, top_end) = end.side(Side::In, s);
        if s.line && scx_surface::ruled_strip::cut_away(top_end - top_start, s.start.tangent, eps) {
            return refused(StripRefusal::CutAway { strip: j });
        }
        for face in strip_faces(s, j, &up_start, &up_end, top_start, top_end, cx)? {
            sheets.push(face);
            pieces.push(Piece::Strip(s.edge));
        }
        if free.get(j).copied().unwrap_or(false) {
            // Sampled: the far edge is the pin's fit to the rulings' ends (Owed doc)
            cx.scratch.owe(Owed::RuledFarCurve, None);
        }
        if !proved.get(j).copied().unwrap_or(false) {
            // Sampled: it was searched for places where it meets itself and none was found
            cx.scratch.owe(Owed::RuledStripClear, None);
        }
    }
    for (j, jt) in joints.iter().enumerate() {
        let before = if j > 0 {
            Some(j - 1)
        } else if closed {
            n.checked_sub(1)
        } else {
            None
        };
        let near =
            [before, (j < n).then_some(j)].map(|k| k.and_then(|k| chain.get(k)).map(|c| c.0));
        for f in corner_faces(jt, cx)? {
            sheets.push(f);
            pieces.push(Piece::Corner(near));
        }
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let sewn = stitch(&refs, Want::Sheets, cx)?;
    if let Some(spent) = sewn.report.spent() {
        // Two faces may meet there: the work ran out before that was known.
        cx.scratch.note_unreported(sewn.done.report.work);
        return Err(StripError::Stitch(spent.into()));
    }
    let mut done = sewn.done;
    done.settle(cx.scratch, mark);
    let tight = chain.iter().zip(&bends).filter_map(|((e, _), bend)| {
        let bend = bend.as_ref()?;
        Some(Warning {
            entity: Entity::Edge(*e),
            kind: WarningKind::FarEdgeBendsTightly {
                radius: Mm::new(bend.radius),
                at: bend.at.to_array().map(Mm::new),
            },
        })
    });
    done.report.warnings.extend(tight);
    done.report.warnings.sort();
    Ok(Ruled { done, pieces, free })
}

impl scx_brep::Located for StripError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Refused(c0) => c0.loci(),
            Self::Unsupported(c0) => c0.loci(),
            Self::Body(c0) => c0.loci(),
            Self::Make(c0) => c0.loci(),
            Self::Ruled(c0) => c0.loci(),
            Self::Stitch(c0) => c0.loci(),
            Self::Nurbs(..) | Self::Check(..) => Vec::new(),
        }
    }
}

impl scx_brep::Located for StripRefusal {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::NotAnEdge(c0)
            | Self::NoFace(c0)
            | Self::NoNormal(c0)
            | Self::FaceAlongEdge(c0)
            | Self::ReferenceAlongEdge(c0)
            | Self::RulingAlongEdge(c0)
            | Self::NoTangent(c0) => c0.loci(),
            Self::Branches(c0) => c0.loci(),
            Self::FarEdgesApart(c0)
            | Self::StripsCross(c0)
            | Self::TurnBack(c0)
            | Self::CrossesItself { at: c0, .. }
            | Self::BendsTooTightly { at: c0, .. } => c0.loci(),
            Self::Distance(..)
            | Self::Angle(..)
            | Self::NoDirection
            | Self::Edges(..)
            | Self::NotOneChain
            | Self::HandlesForExact { .. }
            | Self::Handles { .. }
            | Self::TooManyFree(..)
            | Self::Singular
            | Self::CutAway { .. }
            | Self::Tolerance(..)
            | Self::HandlesForClose
            | Self::FarStrays { .. }
            | Self::Folds { .. } => Vec::new(),
        }
    }
}

impl scx_brep::Located for StripUnsupported {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Curve(c0) => c0.loci(),
            Self::CutBackCurved(c0) => c0.loci(),
            Self::BentSide { .. } => Vec::new(),
        }
    }
}
