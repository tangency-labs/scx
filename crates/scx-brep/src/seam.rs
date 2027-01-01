// Written for solidcorex. Apache-2.0.
//! A closed face's seam, placed in the widest free gap of a region and turned there, and
//! turned back after (research 80 SE1, SE1a): [`seam_room`], [`turn_seam`], [`turn_back`].
//!
//! **Angles.** Every angle here is in turns about the face's axis, measured from where the
//! face's seam is now (the x axis of [`cut_frame`]) toward the frame's y axis, the
//! way the kind's `u` runs. A turn is a dyadic fraction `m / 2^k` of a turn, so its sine and
//! cosine come from [`fmath::sincosd`] of an exact number of degrees: exact on the quarter
//! lines, correctly rounded elsewhere, and the turned frame is built from that one pair.
//!
//! **The certified angular hull ([`Hull`]).** The angles a set of curves covers about the
//! axis, as arcs. Each curve is cut into pieces whose control polygon encloses it: a line's
//! ends; a conic's arc of at most a quarter of its parameter (a circle's or an ellipse's) or
//! any arc whose tangent turns by less than a half turn, enclosed by its ends and the
//! meeting point of its end tangents (a convex arc lies in that triangle); a NURBS curve
//! with positive weights by its control points (Piegl and Tiller, the strong convex hull
//! property). Where a piece's points stand in an open half-plane through the axis, the
//! angles of the piece lie between its points' extreme angles; that wedge is widened by the
//! angle the reach (the zone, the edge's accuracy and a rounding term) spans at the
//! smallest radius the wedge's points reach along its bisector. A piece whose points do not
//! fit a half-plane is halved, to a depth of [`SPLIT_DEPTH`]; past it the hull is the whole
//! turn (the conservative bound, never a narrower unproved one). A control point within the
//! reach of the axis is the face's pole or apex: it takes no angle (every angle meets the
//! axis there, at that vertex), and the hull records that it touched the axis.
//!
//! **The turn.** Each kind is turned by turning its frame about its own axis: the point
//! set is the same, the parameterisation moves. In scx a turn of a cylinder's, cone's,
//! sphere's or torus's `u` is not a shift of `u` (the angle runs on quarter-arc rational
//! parameters), so every pcurve of the face is written again by the exact writer
//! ([`Draft::write_pcurves`]), never fitted. A face with no seam edge in `u` (it does not
//! wrap about the axis) changes only its surface and pcurves: ids and topology stay. A face
//! that wraps has its seam edges turned rigidly about the axis with their off-axis end
//! vertices, and each closed circle about the axis that those vertices sit on (a rim, or a
//! torus's tube-start circle) starts again at the turned vertex: the same ids, so the turn
//! records `Modified` geometry and no new names.
//!
//! **A rim of several edges** (a notch breaks it; [`Region::Features`]). Where the seam ends
//! between two arcs of one circle about the axis, its end vertex slides along them: one arc
//! grows, the other shrinks by the same angle, and every id stays. The rim's other edges are
//! in the region's hull and cover the rest of the turn, so a gap always lies over the two
//! arcs. A seam that ends on any other broken rim is refused ([`SeamError::SeamShape`]), and
//! so is one that would have to leave its two arcs (that, or [`SeamError::Crossing`]).
//!
//! **A closed B-spline** (#19691). No rotation is the identity on a B-spline's point set,
//! so [`seam_frame`] has none for it; [`seam_room`] and [`turn_seam`] place and move its seam
//! in the parameter instead, the gap read in turns of the period from its loops' pcurves and
//! the net cut and joined again at the new place (the `spline` module).

// `!(x > bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use core::fmt;
use std::collections::{BTreeMap, BTreeSet};

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::math::Affine;
use scx_num::trig::Trig;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cone, Cylinder, Definition, Sphere, Surface, SurfaceError, Torus};

use crate::brep::Brep;
use crate::document::Document;
use crate::draft::{Draft, EdgeJoin, Refusal, SplitError};
use crate::id::{EdgeId, FaceId, VertexId};
use crate::op::{Event, Trace};
use crate::pcurve::PcurveWriteError;
use crate::record::{EdgeShape, FaceRecord};

mod across;
mod chain;
mod lift;
mod made;
mod onto;
mod read;
mod spline;
mod split;
mod through;

pub use across::{crossings, crossings_off_ends, plane_crossings_at};
pub use lift::LiftGone;
pub use onto::turn_seam_onto;
pub use read::{
    Bound, Contacts, EndOn, Event as SeamEvent, Found, Met, OnWall, SeamEdge, SeamPiece,
    SeamSpeeds, SeamUse, Stand, Turn, Undecided, Unproved, Unread, is_slit, seam_edges,
    seam_edges_paid,
};
pub use split::{SeamSplit, SplitJoin, join_across_seam, seam_split};
pub use through::{turn_seam_through, turn_seam_through_fitting};

/// How many times a piece of a curve is halved before its hull is taken as the whole turn.
pub const SPLIT_DEPTH: u32 = 12;

/// The rounding term of the reach, relative to the coordinates' size: a projection, a
/// tangent meeting point and an angle each round a few times.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// What the seam must clear on a face.
#[derive(Debug, Clone, PartialEq)]
pub enum Region {
    /// The face's own loops (the STEP placement's region). The face's seam edges, and the
    /// closed circles about the axis that its seam ends on, are not in it: a seam crosses
    /// those at its vertex wherever it is put.
    Loops,
    /// [`Region::Loops`], and where the seam ends between two arcs of one rim broken by
    /// other edges (a notch), those other edges: the seam's end slides along its two arcs.
    /// A cylinder's, cone's or sphere's seam that ends on those other edges themselves (the
    /// dip a notch's wall cuts) moves off them onto the rim's arc at its new place (#24728;
    /// the sphere's meridian, row `PF39`).
    Features,
    /// The convex hull of these points (another body's box corners, say).
    Footprint(Vec<Point3>),
    /// The curves of these edges, each widened by `margin`.
    Band {
        /// The edges.
        edges: Vec<EdgeId>,
        /// The distance from them the seam keeps.
        margin: Length,
    },
}

/// An arc of angles, in turns from the face's seam: from `start`, `width` long.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gap {
    start: f64,
    width: f64,
}

impl Gap {
    /// The whole turn.
    pub const WHOLE: Self = Self {
        start: 0.0,
        width: 1.0,
    };

    /// Where it starts, in `[0, 1)` turns.
    #[must_use]
    pub const fn start(&self) -> f64 {
        self.start
    }

    /// How wide it is, in turns.
    #[must_use]
    pub const fn width(&self) -> f64 {
        self.width
    }

    /// Whether the angle `t` (turns, any period) lies within the gap's middle third.
    #[must_use]
    pub fn middle_third_holds(&self, t: f64) -> bool {
        let off = (t - self.start).rem_euclid(1.0);
        off >= self.width / 3.0 && off <= 2.0 * self.width / 3.0
    }
}

/// Where a closed face's seam can go.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SeamRoom {
    /// The seam is already in the middle third of the widest gap: no turn.
    Clear {
        /// The widest gap.
        gap: Gap,
    },
    /// Turn the seam by `by` turns, a dyadic fraction inside the gap's middle third.
    Turn {
        /// The turn, in turns, in `(0, 1)`.
        by: f64,
        /// The widest gap.
        gap: Gap,
    },
}

/// Why a seam was not placed or turned. The draft is unchanged.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SeamError {
    /// The body holds no such face or edge.
    Absent {
        /// The entity asked for.
        entity: crate::Entity,
    },
    /// An edge whose curve is still pending.
    Pending {
        /// The edge.
        edge: EdgeId,
    },
    /// A face whose surface has no period: it has no seam.
    NotClosed {
        /// The face.
        face: FaceId,
    },
    /// A closed NURBS face asked for what only a rotation gives: its [`seam_frame`], or
    /// room clear of a footprint or band ([`Region::Footprint`], [`Region::Band`]).
    ClosedBSpline {
        /// The face.
        face: FaceId,
    },
    /// A closed procedural face other than a revolution: it has no axis to turn about.
    NoAxis {
        /// The face.
        face: FaceId,
    },
    /// The region covers the whole turn, or its hull is the conservative whole turn, or
    /// its widest gap is narrower than three tolerance angles.
    NoGap {
        /// The face.
        face: FaceId,
    },
    /// The region reaches a pole of the face's surface: a turn about the axis keeps it.
    PoleInBand {
        /// The face.
        face: FaceId,
    },
    /// The region reaches a cone's apex, where the angle is undefined.
    ApexInRegion {
        /// The face.
        face: FaceId,
    },
    /// A wrapping face whose turned seam would cross one of its own edges.
    Crossing {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// A wrapping face whose seam ends on something other than a closed circle about the
    /// axis or a pole, or whose seam edge is used by another face: the turn would have to
    /// split or join edges (Open, research 80 `SE1a` as built).
    SeamShape {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// A cylinder, cone, sphere or torus face cut open along an edge that is not proved to
    /// lie on one half-plane from the axis with its other cuts: the cut has no one angle to
    /// measure a turn from.
    CutShape {
        /// The face.
        face: FaceId,
        /// The edge.
        edge: EdgeId,
    },
    /// Whether, or where, an edge of the face crosses its seam is not decided, or the seam cut
    /// there would part the face ([`cut_across_holes`]).
    Undecided {
        /// The face.
        face: FaceId,
        /// The piece of the seam.
        seam: EdgeId,
        /// The edge (the piece itself where no one edge is to blame).
        edge: EdgeId,
    },
    /// The face's edges were not all read against its seam ([`cut_across_holes`]).
    Unread {
        /// The face.
        face: FaceId,
        /// Whether the caller asked to stop; else the budget ran out.
        stopped: bool,
    },
    /// A cylinder's seam asked through a vertex ([`turn_seam_through`]) that is not on the
    /// face's loop, lies on the axis, or that the turned ruling does not reach.
    OffRuling {
        /// The face.
        face: FaceId,
        /// The vertex.
        vertex: VertexId,
    },
    /// The turned surface could not be made.
    Surface {
        /// The face.
        face: FaceId,
        /// The constructor's cause.
        cause: SurfaceError,
    },
    /// A seam edge's curve could not be turned.
    Curve {
        /// The edge.
        edge: EdgeId,
        /// The edit's cause.
        cause: CurveError,
    },
    /// The exact writer refused a pcurve on a turned face.
    Pcurves {
        /// The face.
        face: FaceId,
        /// The writer's cause.
        cause: PcurveWriteError,
    },
    /// A closed B-spline's net could not be moved to the new seam, or read along it
    /// ([`scx_nurbs_surface::NurbsSurface::seam_moved`], its iso lines).
    Spline {
        /// The face.
        face: FaceId,
        /// The net's cause.
        cause: scx_nurbs_surface::NurbsSurfaceError,
    },
    /// A seam end carried back off the rim's arc left the arc's two pieces at the vertex it
    /// landed on, and the join refused them ([`Draft::join_edges_at_anew`]).
    Join {
        /// The face.
        face: FaceId,
        /// The join's refusal.
        cause: Refusal,
    },
    /// A split seam put back across the face's holes found no id left for a piece
    /// ([`Draft::split_edge`]; the cuts are decided strictly inside their edges).
    Split {
        /// The face.
        face: FaceId,
        /// The split's refusal.
        cause: SplitError,
    },
}

impl SeamError {
    /// The class: `Unsupported` for the cases left out by name, `Refused` for an absent
    /// entity or a face with no seam, the cause's own class otherwise.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Absent { .. } | Self::Pending { .. } | Self::NotClosed { .. } => {
                ErrorKind::Refused
            }
            Self::ClosedBSpline { .. }
            | Self::NoAxis { .. }
            | Self::NoGap { .. }
            | Self::PoleInBand { .. }
            | Self::ApexInRegion { .. }
            | Self::Crossing { .. }
            | Self::SeamShape { .. }
            | Self::CutShape { .. }
            | Self::Undecided { .. }
            | Self::Join { .. } => ErrorKind::Unsupported,
            Self::Unread { stopped: true, .. } => ErrorKind::Cancelled,
            Self::Unread { stopped: false, .. } => ErrorKind::Exhausted,
            Self::OffRuling { .. } => ErrorKind::Refused,
            Self::Surface { cause, .. } => cause.kind(),
            Self::Curve { cause, .. } => cause.kind(),
            Self::Pcurves { cause, .. } => cause.kind(),
            Self::Spline { cause, .. } => cause.kind(),
            Self::Split { cause, .. } => cause.kind(),
        }
    }
}

impl fmt::Display for SeamError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Absent { .. } => write!(f, "seam: the body holds no such face or edge"),
            Self::Pending { .. } => write!(f, "seam: the edge has no curve yet"),
            Self::NotClosed { .. } => write!(f, "seam: the face is not closed"),
            Self::ClosedBSpline { .. } => write!(f, "seam: the face is a closed B-spline"),
            Self::NoAxis { .. } => write!(f, "seam: the face has no axis"),
            Self::NoGap { .. } => write!(f, "seam: no gap on the face"),
            Self::PoleInBand { .. } => write!(f, "seam: the region reaches a pole of the face"),
            Self::ApexInRegion { .. } => {
                write!(f, "seam: the region reaches the apex of the face")
            }
            Self::Crossing { .. } => {
                write!(f, "seam: the turned seam of the face crosses the edge")
            }
            Self::SeamShape { .. } => {
                write!(
                    f,
                    "seam: the face's seam meets the edge, which a turn cannot carry"
                )
            }
            Self::CutShape { .. } => {
                write!(
                    f,
                    "seam: the face is cut open along an edge that leaves the axis's half-plane"
                )
            }
            Self::Undecided { .. } => {
                write!(
                    f,
                    "seam: where the edge crosses the face's seam is not decided"
                )
            }
            Self::Unread { stopped, .. } => {
                write!(
                    f,
                    "seam: the face's edges were not all read against its seam: {}",
                    if *stopped { "stopped" } else { "out of budget" }
                )
            }
            Self::OffRuling { .. } => {
                write!(
                    f,
                    "seam: the face's seam cannot be turned through the vertex"
                )
            }
            Self::Surface { cause, .. } => write!(f, "seam: the face: {cause}"),
            Self::Curve { cause, .. } => write!(f, "seam: the edge: {cause}"),
            Self::Pcurves { cause, .. } => write!(f, "seam: the face: {cause}"),
            Self::Spline { cause, .. } => write!(f, "seam: the face's net: {cause}"),
            Self::Join { cause, .. } => {
                write!(f, "seam: the rim's arc at the face's seam end: {cause}")
            }
            Self::Split { cause, .. } => write!(f, "seam: putting the seam back: {cause}"),
        }
    }
}

impl core::error::Error for SeamError {}

/// `turn`, the answer of a step whose caller leaves the seam in place where it is refused: a
/// [`SeamError::CutShape`] goes to `trace` ([`Event::SeamLeft`]) on the way.
///
/// # Errors
///
/// `turn`'s own.
pub fn or_left<T>(turn: Result<T, SeamError>, trace: &dyn Trace) -> Result<T, SeamError> {
    if let Err(SeamError::CutShape { face, edge }) = &turn {
        trace.event(Event::SeamLeft {
            face: *face,
            edge: *edge,
        });
    }
    turn
}

/// The closed B-spline a seam move reads on `surface` ([`seam_room`], [`turn_seam`]): its
/// net (the surface's own, or a linear extrusion's exact net over its closed generator) and
/// the `u` range of one period from where its domain starts; `None` for any other surface.
/// A move to `u` in that range is the [`SeamRoom::Turn`] by `(u - start) / period`.
#[must_use]
pub fn closed_spline(
    surface: &Surface,
) -> Option<(std::sync::Arc<scx_nurbs_surface::NurbsSurface<3>>, Extent1d)> {
    let c = spline::closed(surface)?;
    Some((c.net(), c.period_range()?))
}

/// The frame of a closed face's surface: the origin on its axis, `z` along the axis, `x`
/// toward the seam (where `u = 0`), `y = z x x` the way `u` runs.
///
/// # Errors
///
/// [`SeamError::NotClosed`] for a surface with no period; [`SeamError::ClosedBSpline`]
/// for a closed NURBS surface, [`SeamError::NoAxis`] for a closed procedural surface other
/// than a revolution (or a revolution whose `u = 0` meridian lies on its axis).
pub fn seam_frame(surface: &Surface, face: FaceId) -> Result<Frame, SeamError> {
    match surface {
        Surface::Cylinder(c) => Ok(*c.frame()),
        Surface::Cone(c) => Ok(*c.frame()),
        Surface::Sphere(s) => Ok(*s.frame()),
        Surface::Torus(t) => Ok(*t.frame()),
        Surface::Plane(_) => Err(SeamError::NotClosed { face }),
        Surface::Nurbs(_) => Err(if surface.domain().u.period().is_some() {
            SeamError::ClosedBSpline { face }
        } else {
            SeamError::NotClosed { face }
        }),
        Surface::Procedural(p) => {
            if surface.domain().u.period().is_none() {
                return Err(SeamError::NotClosed { face });
            }
            let Definition::Revolution(r) = p.definition() else {
                return Err(SeamError::NoAxis { face });
            };
            // The `u = 0` meridian's direction: the radial part of its farthest sample.
            let (o, z) = (r.origin(), r.axis().as_vec());
            let range = r.range();
            let mut best = Vec3::ZERO;
            for k in 0..=4_u8 {
                let v = range.min() + range.length() * f64::from(k) / 4.0;
                let w = surface.point(Point2::new(0.0, v)) - o;
                let radial = w - z * w.dot(z);
                if radial.length_squared() > best.length_squared() {
                    best = radial;
                }
            }
            Frame::new(o, z, best).ok_or(SeamError::NoAxis { face })
        }
        _ => Err(if surface.domain().u.period().is_some() {
            SeamError::NoAxis { face }
        } else {
            SeamError::NotClosed { face }
        }),
    }
}

/// The sine and cosine of `t` turns, `t` a dyadic fraction: from an exact number of
/// degrees, exact on the quarter lines.
fn sin_cos_turns(t: f64) -> (f64, f64) {
    fmath::sincosd(t * 360.0)
}

/// The turn by `by` turns about `frame`'s axis.
#[derive(Debug, Clone, Copy)]
struct Rotation {
    frame: Frame,
    c: f64,
    s: f64,
}

impl Rotation {
    fn new(frame: Frame, by: f64) -> Self {
        let (s, c) = sin_cos_turns(by);
        Self { frame, c, s }
    }

    /// The frame's x axis turned: where the new seam is.
    fn x(&self) -> Vec3 {
        self.frame.x().as_vec() * self.c + self.frame.y().as_vec() * self.s
    }

    /// The turned point, through the frame's coordinates.
    fn point(&self, p: Point3) -> Point3 {
        let (x, y, z) = (
            self.frame.x().as_vec(),
            self.frame.y().as_vec(),
            self.frame.z().as_vec(),
        );
        let w = p - self.frame.origin();
        let (a, b, h) = (w.dot(x), w.dot(y), w.dot(z));
        self.frame.origin() + x * (self.c * a - self.s * b) + y * (self.s * a + self.c * b) + z * h
    }

    /// The turn as a map, for a curve's edit.
    fn affine(&self) -> Affine {
        let o = self.frame.origin();
        let lin = |e: Vec3| self.point(o + e) - o;
        let (cx, cy, cz) = (
            lin(Vec3::new(1.0, 0.0, 0.0)),
            lin(Vec3::new(0.0, 1.0, 0.0)),
            lin(Vec3::new(0.0, 0.0, 1.0)),
        );
        let ov = o.to_vec();
        let t = ov - (cx * ov.x + cy * ov.y + cz * ov.z);
        Affine::from_axes(cx, cy, cz, t.to_point())
    }

    /// The turned surface, by the map: a procedural one's, whose start no frame holds.
    fn surface(&self, surface: &Surface, face: FaceId) -> Result<Surface, SeamError> {
        let err = |cause| SeamError::Surface { face, cause };
        Ok(surface.transformed(&self.affine()).map_err(err)?.0)
    }
}

/// `surface` with its seam turned by `by` turns about its axis: the same point set.
fn turned_surface(
    surface: &Surface,
    frame: &Frame,
    by: f64,
    face: FaceId,
) -> Result<Surface, SeamError> {
    let rot = Rotation::new(*frame, by);
    if matches!(surface, Surface::Procedural(_)) {
        return rot.surface(surface, face);
    }
    let to = Frame::from_axes(frame.origin(), rot.x(), frame.z().as_vec())
        .map_err(|_| SeamError::NoAxis { face })?;
    on_frame(surface, to, face)
}

/// `surface` on `frame`, its own turned about its axis.
fn on_frame(surface: &Surface, frame: Frame, face: FaceId) -> Result<Surface, SeamError> {
    let err = |cause| SeamError::Surface { face, cause };
    Ok(match surface {
        Surface::Cylinder(c) => {
            Surface::Cylinder(Cylinder::new(frame, c.radius(), c.sense()).map_err(err)?)
        }
        Surface::Cone(c) => {
            Surface::Cone(Cone::new(frame, c.radius(), c.half_angle(), c.sense()).map_err(err)?)
        }
        Surface::Sphere(s) => {
            Surface::Sphere(Sphere::new(frame, s.radius(), s.sense()).map_err(err)?)
        }
        Surface::Torus(t) => Surface::Torus(if t.pole().is_some() {
            Torus::horn(frame, t.minor(), t.sense()).map_err(err)?
        } else {
            Torus::new(frame, t.major(), t.minor(), t.sense()).map_err(err)?
        }),
        _ => return Err(SeamError::NotClosed { face }),
    })
}

/// A piece's wedge of angles.
enum Wedge {
    /// From `start`, `width` long (turns), already widened; `widen` the widening.
    Arc { start: f64, width: f64, widen: f64 },
    /// Every point within the reach of the axis.
    Axis,
    /// The points do not fit an open half-plane through the axis, or stand too near it to
    /// bound the widening: halve the piece.
    Wide,
}

/// The wedge of `points` about `frame`'s axis, widened by `reach` plus rounding; the reach
/// with rounding where a point stood within it of the axis.
fn wedge(frame: &Frame, points: &[Point3], reach: f64) -> (Wedge, Option<f64>) {
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let scale = points
        .iter()
        .map(|&p| (p - o).length() + o.to_vec().length())
        .fold(0.0, f64::max);
    let reach = reach + ROUNDING * scale;
    let mut on_axis = None;
    let mut at: Vec<(f64, f64)> = Vec::with_capacity(points.len());
    for &p in points {
        let w = p - o;
        let (a, b) = (w.dot(x), w.dot(y));
        let r = fmath::hypot(a, b);
        if !r.is_finite() {
            return (Wedge::Wide, on_axis);
        }
        if r <= reach {
            // The point's own distance from the axis, with rounding: the piece's exact
            // curve lies within it of the sector over the other points (its tolerance is
            // the corner every edge at the pole's vertex shares, not a crossing).
            let off = r + ROUNDING * scale;
            on_axis = Some(on_axis.map_or(off, |a: f64| a.max(off)));
            continue;
        }
        let t = (fmath::atan2(b, a) / TAU).rem_euclid(1.0);
        at.push((t, r));
    }
    if at.is_empty() {
        return (Wedge::Axis, on_axis);
    }
    at.sort_by(|p, q| p.0.total_cmp(&q.0));
    // The widest gap between neighbouring angles, the last to the first through a turn.
    let n = at.len();
    let (mut gap, mut after) = (0.0_f64, 0_usize);
    for (i, (&(a, _), &(b, _))) in at.iter().zip(at.iter().cycle().skip(1)).enumerate() {
        let g = if i + 1 == n { b + 1.0 - a } else { b - a };
        if g > gap {
            gap = g;
            after = (i + 1) % n;
        }
    }
    let span = 1.0 - gap;
    if n == 1 {
        // One direction: the span is nought.
        gap = 1.0;
    }
    let span = if n == 1 { 0.0 } else { span };
    if span >= 0.5 - 1e-9 || gap <= 0.5 {
        return (Wedge::Wide, on_axis);
    }
    let Some(&(start, _)) = at.get(after) else {
        return (Wedge::Wide, on_axis);
    };
    let mid = start + span / 2.0;
    let rho = at
        .iter()
        .map(|&(t, r)| r * fmath::cos(TAU * (t - mid)))
        .fold(f64::INFINITY, f64::min);
    if !(rho > 2.0 * reach) {
        return (Wedge::Wide, on_axis);
    }
    // The angle the reach spans at the smallest radius, and the atan2's own rounding.
    let widen = fmath::asin(reach / rho) / TAU + 8.0 * f64::EPSILON;
    (
        Wedge::Arc {
            start: (start - widen).rem_euclid(1.0),
            width: span + 2.0 * widen,
            widen,
        },
        on_axis,
    )
}

/// The certified angular hull of curves and points about an axis: the arcs of angles they
/// may cover, in turns from the seam (module docs).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Hull {
    arcs: Vec<(f64, f64)>,
    whole: bool,
    on_axis: bool,
    axis_reach: f64,
    widen: f64,
}

impl Hull {
    /// The empty hull.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Whether the hull is the whole turn (also the conservative bound past the budget).
    #[must_use]
    pub const fn is_whole(&self) -> bool {
        self.whole
    }

    /// Whether a point stood within the reach of the axis (a pole or an apex).
    #[must_use]
    pub const fn touches_axis(&self) -> bool {
        self.on_axis
    }

    /// The largest widening any piece took, in turns: the tolerance angle.
    #[must_use]
    pub const fn tolerance_angle(&self) -> f64 {
        self.widen
    }

    /// The arcs, `(start, width)` in turns, as added.
    #[must_use]
    pub fn arcs(&self) -> &[(f64, f64)] {
        &self.arcs
    }

    /// The largest distance from the axis (mm, with rounding) of a point taken as on it,
    /// that is, how far a piece through the axis may stand off it; nought for a hull that
    /// does not touch it.
    #[must_use]
    pub const fn axis_reach(&self) -> f64 {
        self.axis_reach
    }

    /// Adds what `other`, on the same frame, holds. Its widening is in its arcs already: a
    /// margin, not a tolerance a gap is measured by.
    fn join(&mut self, other: &Self) {
        self.arcs.extend_from_slice(&other.arcs);
        self.whole |= other.whole;
        self.on_axis |= other.on_axis;
        self.axis_reach = self.axis_reach.max(other.axis_reach);
    }

    fn push(&mut self, (w, axis): (Wedge, Option<f64>)) -> bool {
        if let Some(r) = axis {
            self.on_axis = true;
            self.axis_reach = self.axis_reach.max(r);
        }
        match w {
            Wedge::Arc {
                start,
                width,
                widen,
            } => {
                self.widen = self.widen.max(widen);
                if width >= 1.0 {
                    self.whole = true;
                } else {
                    self.arcs.push((start, width));
                }
                true
            }
            Wedge::Axis => true,
            Wedge::Wide => false,
        }
    }

    /// Adds the convex hull of `points`, widened by `reach` (mm).
    pub fn add_points(&mut self, frame: &Frame, points: &[Point3], reach: f64) {
        if !self.push(wedge(frame, points, reach)) {
            self.whole = true;
        }
    }

    /// Adds `curve` over `interval`, widened by `reach` (mm): its pieces' wedges, each
    /// halved to [`SPLIT_DEPTH`] where it does not fit a half-plane; past that the whole
    /// turn.
    pub fn add_curve(&mut self, frame: &Frame, curve: &Curve, interval: Extent1d, reach: f64) {
        let (lo, hi) = (interval.min(), interval.max());
        match curve {
            Curve::Line(_) => self.line(frame, curve, lo, hi, reach, 0),
            Curve::Circle(_) | Curve::Ellipse(_) => {
                // Pieces of at most a quarter turn: their end tangents meet.
                let n = ((hi - lo) / FRAC_PI_2).ceil().max(1.0);
                // A finite interval of a closed conic is a few turns at most.
                let n = if n.is_finite() && n <= 64.0 {
                    n as u32
                } else {
                    64
                };
                for i in 0..n {
                    let a = lo + (hi - lo) * f64::from(i) / f64::from(n);
                    let b = if i + 1 == n {
                        hi
                    } else {
                        lo + (hi - lo) * f64::from(i + 1) / f64::from(n)
                    };
                    self.conic(frame, curve, a, b, reach, 0);
                }
            }
            Curve::Parabola(_) | Curve::Hyperbola(_) => {
                self.conic(frame, curve, lo, hi, reach, 0);
            }
            Curve::Nurbs(n) => self.nurbs(frame, n, lo, hi, reach),
            // A kind this hull has no enclosure for: the conservative whole turn.
            _ => self.whole = true,
        }
    }

    fn line(&mut self, frame: &Frame, curve: &Curve, a: f64, b: f64, reach: f64, depth: u32) {
        let pts = [curve.point(a), curve.point(b)];
        if !self.push(wedge(frame, &pts, reach)) {
            self.halve(frame, curve, a, b, reach, depth, Self::line);
        }
    }

    fn conic(&mut self, frame: &Frame, curve: &Curve, a: f64, b: f64, reach: f64, depth: u32) {
        let controls = Controls::new(curve, a, b).and_then(|c| c.points());
        let fits = controls.is_some_and(|(points, off)| {
            let (w, axis) = wedge(frame, &points, reach + off);
            self.push((w, axis.map(|r| r + off)))
        });
        if !fits {
            self.halve(frame, curve, a, b, reach, depth, Self::conic);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn halve(
        &mut self,
        frame: &Frame,
        curve: &Curve,
        a: f64,
        b: f64,
        reach: f64,
        depth: u32,
        piece: fn(&mut Self, &Frame, &Curve, f64, f64, f64, u32),
    ) {
        let m = 0.5 * (a + b);
        if depth >= SPLIT_DEPTH || !(a < m && m < b) {
            self.whole = true;
            return;
        }
        piece(self, frame, curve, a, m, reach, depth + 1);
        piece(self, frame, curve, m, b, reach, depth + 1);
    }

    fn nurbs(&mut self, frame: &Frame, n: &scx_nurbs::NurbsCurve<3>, lo: f64, hi: f64, reach: f64) {
        if n.weights().is_some_and(|w| w.iter().any(|&w| !(w > 0.0))) {
            // A weight not positive: no convex hull property.
            self.whole = true;
            return;
        }
        let Some(piece) = restricted(n, lo, hi) else {
            self.whole = true;
            return;
        };
        self.nurbs_piece(frame, &piece, reach, 0);
    }

    fn nurbs_piece(&mut self, frame: &Frame, n: &scx_nurbs::NurbsCurve<3>, reach: f64, depth: u32) {
        let pts: Vec<Point3> = n
            .points()
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect();
        if self.push(wedge(frame, &pts, reach)) {
            return;
        }
        let dom = n.domain();
        let m = 0.5 * (dom.min() + dom.max());
        if depth >= SPLIT_DEPTH || !(dom.min() < m && m < dom.max()) {
            self.whole = true;
            return;
        }
        match n.split(m) {
            Ok((l, r)) => {
                self.nurbs_piece(frame, &l, reach, depth + 1);
                self.nurbs_piece(frame, &r, reach, depth + 1);
            }
            Err(_) => self.whole = true,
        }
    }

    /// Whether the angle `t` (turns) lies in the hull.
    #[must_use]
    pub fn holds(&self, t: f64) -> bool {
        self.whole || self.arcs.iter().any(|&(s, w)| (t - s).rem_euclid(1.0) <= w)
    }

    /// The arcs of angles the hull leaves free, by where they start round from the seam, the
    /// one the seam may lie in last: the whole turn for an empty hull, none for a whole one.
    fn gaps(&self) -> Vec<Gap> {
        if self.whole {
            return Vec::new();
        }
        let mut arcs = self.arcs.clone();
        arcs.sort_by(|p, q| p.0.total_cmp(&q.0));
        // Sweep once round, from the first arc's start, keeping the covered end. An arc that runs
        // on past the whole turn covers the angles after the seam too.
        let past = arcs.iter().map(|&(s, w)| s + w - 1.0).fold(0.0, f64::max);
        let Some(&(first, w0)) = arcs.first() else {
            return vec![Gap::WHOLE];
        };
        let mut gaps = Vec::new();
        let mut end = (first + w0).max(past);
        let ends = arcs.iter().skip(1).copied().chain([(first + 1.0, 0.0)]);
        for (s, w) in ends {
            if s > end {
                gaps.push(Gap {
                    start: end.rem_euclid(1.0),
                    width: s - end,
                });
            }
            end = end.max(s + w);
        }
        gaps
    }

    /// The widest arc of angles the hull leaves free: the whole turn for an empty hull,
    /// `None` for a whole one.
    #[must_use]
    pub fn widest_gap(&self) -> Option<Gap> {
        self.gaps()
            .into_iter()
            .reduce(|best, g| if g.width > best.width { g } else { best })
    }

    /// The gap a seam is placed in: the widest, or as wide a one that the seam is in the middle
    /// third of already. Each end of a gap is short of the free arc's by up to the tolerance
    /// angle, so two gaps within two of those of each other are as wide as can be told, and a
    /// seam is not turned from one to the other on their rounding (a half sphere between two
    /// meridians, the seam midway round either side). A gap with no room for a seam
    /// ([`Self::has_room`]) keeps none.
    fn gap_for_seam(&self) -> Option<Gap> {
        let widest = self.widest_gap()?;
        let own = self.gaps().into_iter().find(|g| {
            g.middle_third_holds(0.0)
                && self.has_room(g)
                && g.width >= widest.width - 2.0 * self.tolerance_angle()
        });
        Some(own.unwrap_or(widest))
    }

    /// Whether a seam may be placed in `gap`: it is wider than three tolerance angles.
    fn has_room(&self, gap: &Gap) -> bool {
        gap.width > 3.0 * self.tolerance_angle()
    }
}

/// `n` over the part of `[lo, hi]` inside its domain. `None` where a split refuses.
fn restricted(n: &scx_nurbs::NurbsCurve<3>, lo: f64, hi: f64) -> Option<scx_nurbs::NurbsCurve<3>> {
    let dom = n.domain();
    let mut piece = n.clone();
    if lo > dom.min() {
        piece = piece.split(lo).ok()?.1;
    }
    if hi < dom.max() {
        piece = piece.split(hi).ok()?.0;
    }
    Some(piece)
}

/// The three control points of an arc of a conic as a rational quadratic, all of positive
/// weight, so their triangle holds the arc: its ends, and the point where its end tangents meet.
/// That point is read from the conic's own form, never solved from the tangents in space: there
/// the rounding of a large coordinate reaches the others (a parabola's low arc 2^42 up the axis).
struct Controls {
    /// The conic's own frame.
    own: Frame,
    /// Each control's coordinates along the frame's x and y, enclosed.
    at: [[Ivl; 2]; 3],
}

impl Controls {
    /// Of `curve` over `[a, b]`. `None` for a curve that is not a conic, and for an arc of a
    /// circle or an ellipse of half a turn or more, whose end tangents do not meet ahead of it.
    fn new(curve: &Curve, a: f64, b: f64) -> Option<Self> {
        let [from, to] = [a, b].map(Ivl::from);
        let half = Ivl::from(0.5);
        let (mid, span) = ((from + to) * half, (to - from) * half);
        let scaled = |[p, q]: [f64; 2], [u, v]: [Ivl; 2]| [Ivl::from(p) * u, Ivl::from(q) * v];
        // `axes` times the functions `at` at the ends, and between them at the middle over the
        // even one at half the span, the middle control's weight.
        let round = |own: &Frame, axes: [f64; 2], at: fn(Ivl) -> [Ivl; 2]| {
            let [weight, _] = at(span);
            let middle = at(mid).map(|c| c / weight);
            Self {
                own: *own,
                at: [at(from), middle, at(to)].map(|c| scaled(axes, c)),
            }
        };
        let circular = |t: Ivl| {
            let (s, c) = Trig::sin_cos(t);
            [c, s]
        };
        let hyperbolic = |t: Ivl| {
            let (s, c) = Trig::sinh_cosh(t);
            [c, s]
        };
        let below_half_turn = span.hi < FRAC_PI_2;
        match curve {
            Curve::Circle(c) if below_half_turn => {
                let r = c.radius().mm();
                Some(round(c.frame(), [r, r * c.sense().sign()], circular))
            }
            Curve::Ellipse(e) if below_half_turn => {
                let axes = [e.semi_x().mm(), e.semi_y().mm() * e.sense().sign()];
                Some(round(e.frame(), axes, circular))
            }
            Curve::Hyperbola(h) => {
                let axes = [h.semi_x().mm(), h.semi_y().mm() * h.sense().sign()];
                Some(round(h.frame(), axes, hyperbolic))
            }
            // `F t^2` and `2 F t`: the middle control has `F a b` and `F (a + b)`.
            Curve::Parabola(p) => {
                let f = p.focal().mm();
                let axes = [f, f * p.sense().sign()];
                let at = [[from, from], [from, to], [to, to]].map(|[p, q]| [p * q, p + q]);
                Some(Self {
                    own: *p.frame(),
                    at: at.map(|c| scaled(axes, c)),
                })
            }
            _ => None,
        }
    }

    /// Each control's distance from `origin` along `dir`, enclosed.
    fn along(&self, origin: Point3, dir: Vec3) -> [Ivl; 3] {
        let dot = |v: Vec3| {
            Ivl::from(v.x) * Ivl::from(dir.x)
                + Ivl::from(v.y) * Ivl::from(dir.y)
                + Ivl::from(v.z) * Ivl::from(dir.z)
        };
        let (from, to) = (origin.to_vec(), self.own.origin().to_vec());
        let base = (Ivl::from(to.x) - Ivl::from(from.x)) * Ivl::from(dir.x)
            + (Ivl::from(to.y) - Ivl::from(from.y)) * Ivl::from(dir.y)
            + (Ivl::from(to.z) - Ivl::from(from.z)) * Ivl::from(dir.z);
        let (x, y) = (dot(self.own.x().as_vec()), dot(self.own.y().as_vec()));
        self.at.map(|[u, v]| base + x * u + y * v)
    }

    /// The controls, and how far (mm) each may stand from its point here. `None` where a
    /// coordinate is not finite.
    ///
    // perf: enclosing the controls costs a hull's piece about 3 times the tangents' meeting point
    // it replaces (PF6514).
    fn points(&self) -> Option<([Point3; 3], f64)> {
        let [x, y] = [self.own.x(), self.own.y()].map(|v| v.as_vec().map(Ivl::from));
        let o = self.own.origin().map(Ivl::from);
        let mut off = 0.0_f64;
        let mut points = [Point3::ORIGIN; 3];
        for (p, [u, v]) in points.iter_mut().zip(self.at) {
            let q = o + x * u + y * v;
            let at = [q.x, q.y, q.z];
            if !at.iter().all(|c| c.is_finite()) {
                return None;
            }
            let [px, py, pz] = at.map(Ivl::mid);
            *p = Point3::new(px, py, pz);
            // The whole width: more than the distance from a rounded middle to either end.
            off = off.max(norm3_upper(at.map(|c| (c - Ivl::from(c.lo)).hi)));
        }
        Some((points, off))
    }
}

/// The place for a seam in `hull`'s widest gap: [`SeamRoom::Clear`] for an empty hull
/// (every angle is free, the seam stays) or a seam already in the middle third of that gap or
/// of one as wide within the hull's tolerance angles, else
/// the coarsest dyadic turn inside the middle third, nearest its middle.
///
/// # Errors
///
/// [`SeamError::NoGap`] (naming `face`) for a whole hull or a widest gap no wider than
/// three of its tolerance angles.
pub fn place(hull: &Hull, face: FaceId) -> Result<SeamRoom, SeamError> {
    let gap = hull.gap_for_seam().ok_or(SeamError::NoGap { face })?;
    if gap.width >= 1.0 {
        return Ok(SeamRoom::Clear { gap });
    }
    if !hull.has_room(&gap) {
        return Err(SeamError::NoGap { face });
    }
    // The coarsest dyadic fraction of a turn inside the middle third, nearest the middle;
    // a whole turn (k = 0) is the seam where it is.
    let mid = gap.start + gap.width / 2.0;
    // d = 2^-k, k = 0..=52, halved exactly.
    let mut d = 1.0_f64;
    for _ in 0..=52 {
        let t = (mid / d).round() * d;
        if gap.middle_third_holds(t) {
            let by = t.rem_euclid(1.0);
            return Ok(if by == 0.0 {
                SeamRoom::Clear { gap }
            } else {
                SeamRoom::Turn { by, gap }
            });
        }
        d *= 0.5;
    }
    Err(SeamError::NoGap { face })
}

/// One edge of a face, as read for the hull and the turn.
#[derive(Debug, Clone)]
struct FaceEdge {
    id: EdgeId,
    shape: EdgeShape,
    ends: [VertexId; 2],
    reach: f64,
    uses: usize,
}

/// A face read from a body or a draft: its record's surface, where it is cut open, and its
/// edges, once each.
#[derive(Clone)]
struct FaceRead {
    surface: Surface,
    cut: Cut,
    edges: Vec<FaceEdge>,
}

impl FaceRead {
    /// The surface every angle is measured on: the record's, its angle started where the face
    /// is cut open. The record's own is what a turn back restores.
    ///
    /// # Errors
    ///
    /// `CutShape` for a face whose cut has no one angle.
    fn cut_surface(&self, face: FaceId) -> Result<&Surface, SeamError> {
        match &self.cut {
            Cut::AtStart => Ok(&self.surface),
            Cut::Off(surface) => Ok(surface),
            Cut::Unplaced(edge) => Err(SeamError::CutShape { face, edge: *edge }),
        }
    }
}

/// Where a face is cut open ([`cut_of`]).
#[derive(Debug, Clone, PartialEq)]
enum Cut {
    /// At its surface's `u = 0`, or nowhere off the axis.
    AtStart,
    /// On another half-plane from the axis: the same surface with its `u = 0` there.
    Off(Surface),
    /// Along an edge not proved to lie on one half-plane with the others.
    Unplaced(EdgeId),
}

fn read_record(
    rec: &FaceRecord,
    face: FaceId,
    zone: f64,
    mut edge: impl FnMut(EdgeId) -> Result<(EdgeShape, [VertexId; 2], f64), SeamError>,
) -> Result<FaceRead, SeamError> {
    let mut edges: Vec<FaceEdge> = Vec::new();
    let mut places: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for u in rec.loops.iter().flat_map(|l| l.uses.iter()) {
        if let Some(e) = places.get(&u.edge).and_then(|&i| edges.get_mut(i)) {
            e.uses += 1;
            continue;
        }
        places.insert(u.edge, edges.len());
        let (shape, ends, acc) = edge(u.edge)?;
        edges.push(FaceEdge {
            id: u.edge,
            shape,
            ends,
            reach: zone.max(acc),
            uses: 1,
        });
    }
    Ok(FaceRead {
        cut: cut_of(&rec.surface, &edges, face),
        surface: rec.surface.clone(),
        edges,
    })
}

/// Where a face on `surface` with `edges` is cut open: along the edges it uses twice, but for
/// circles about the axis. A face merged from pieces of one surface is left closed along
/// whichever of their edges went last, which need not be the surface's `u = 0` (row `PF6373`:
/// a cone imprinted at its seam and at +-90 deg, its pieces merged again). Every angle of this
/// module runs from the cut, so such a face is read on a frame that starts there, taken from
/// the cuts' point farthest off the axis; each cut is then proved to lie on that half-plane
/// whole ([`spread_on`]). So is a face whose cuts stand off `u = 0` within their reach, where
/// they lie on one half-plane exactly; where they lie on none exactly, what they stand off by
/// is carried into every test of the turned seam ([`cut_spread_of`]). A surface with no
/// [`seam_frame`] (a plane, a closed B-spline, an extrusion) has no half-plane to measure from:
/// its callers refuse it by that frame, or read it as a spline.
fn cut_of(surface: &Surface, edges: &[FaceEdge], face: FaceId) -> Cut {
    let Ok(frame) = seam_frame(surface, face) else {
        return Cut::AtStart;
    };
    let cuts: Vec<(&FaceEdge, &Curve, Extent1d)> = edges
        .iter()
        .filter_map(|e| match &e.shape {
            EdgeShape::Curve { curve, interval }
                if e.uses >= 2 && !about_axis(curve, &frame, e.reach) =>
            {
                Some((e, curve, *interval))
            }
            _ => None,
        })
        .collect();
    // The cuts' spread on a frame, or the first cut not proved within its reach of it.
    let spread = |frame: &Frame| {
        cuts.iter().try_fold(Spread::NONE, |s, (e, curve, over)| {
            spread_on(curve, *over, frame, e.reach)
                .map(|d| s.and(d))
                .ok_or(e.id)
        })
    };
    let own = spread(&frame);
    if own.is_ok_and(|s| s.on) {
        return Cut::AtStart;
    }
    let z = frame.z().as_vec();
    let mut far = Vec3::ZERO;
    for (_, curve, over) in &cuts {
        for t in [over.mid(), over.min(), over.max()] {
            let w = curve.point(t) - frame.origin();
            let radial = w - z * w.dot(z);
            if radial.length_squared() > far.length_squared() {
                far = radial;
            }
        }
    }
    let placed = match Frame::new(frame.origin(), z, far) {
        Some(to) => spread(&to).map(|s| (to, s)),
        None => own.map(|s| (frame, s)),
    };
    match (own, placed) {
        // Within their reach of `u = 0`, and on no half-plane exactly.
        (Ok(_), Err(_)) => Cut::AtStart,
        (Ok(_), Ok((_, s))) if !s.on => Cut::AtStart,
        (_, Ok((to, _))) => started_at(surface, &frame, to, face).map_or_else(
            |_| own.map_or_else(Cut::Unplaced, |_| Cut::AtStart),
            Cut::Off,
        ),
        (Err(_), Err(edge)) => Cut::Unplaced(edge),
    }
}

/// `surface`, whose [`seam_frame`] is `frame`, with its angle started at `to`'s x axis.
fn started_at(
    surface: &Surface,
    frame: &Frame,
    to: Frame,
    face: FaceId,
) -> Result<Surface, SeamError> {
    if !matches!(surface, Surface::Procedural(_)) {
        return on_frame(surface, to, face);
    }
    let x = to.x().as_vec();
    let rot = Rotation {
        frame: *frame,
        c: x.dot(frame.x().as_vec()),
        s: x.dot(frame.y().as_vec()),
    };
    rot.surface(surface, face)
}

/// How far a cut may stand to either side of a half-plane from the axis ([`spread_on`]).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Spread {
    /// The bound (mm), rounding included: every hull the cut is placed or tested by is built
    /// this much wider, whatever `on` says.
    most: f64,
    /// Whether nothing but the rounding of the coordinates where it runs sets it off the
    /// half-plane: there is then no better half-plane to look for.
    on: bool,
}

impl Spread {
    /// Of no cut.
    const NONE: Self = Self {
        most: 0.0,
        on: true,
    };

    /// Of this cut and `o`.
    fn and(self, o: Self) -> Self {
        Self {
            most: self.most.max(o.most),
            on: self.on && o.on,
        }
    }
}

/// How far `curve` over `over` may stand to either side of `frame`'s half-plane from its axis
/// through its x axis, where it is proved to lie within `reach` of it: `|y| <= reach` and
/// `x >= -reach`, a convex set. A line lies in the set with its ends, a NURBS curve with
/// positive weights with its control points over the interval (its hull), a circle or an ellipse
/// where the ranges of its two coordinates do, an arc of a parabola or a hyperbola with its
/// three controls ([`Controls`]), each coordinate enclosed. `None` where that is not proved, and
/// for any other curve.
///
/// The rounding of a coordinate is that of its own terms, point by point: a distance along the
/// axis counts only by the axis's part in that coordinate, and a far end of a cut says nothing
/// of its near one. A line is read where it passes nearest the frame's origin too, between
/// which and its ends the terms grow in proportion.
fn spread_on(curve: &Curve, over: Extent1d, frame: &Frame, reach: f64) -> Option<Spread> {
    let (o, x, y) = (frame.origin(), frame.x().as_vec(), frame.y().as_vec());
    let sizes = |v: Vec3| Vec3::new(v.x.abs(), v.y.abs(), v.z.abs());
    // A point's coordinates across and along the half-plane, enclosed, with the size of the
    // terms they were summed from.
    let one = |a: Ivl, b: Ivl, terms: Vec3, rounding: f64| {
        let (terms, off) = (terms + sizes(o.to_vec()), fmath::hypot(a.mag(), b.mag()));
        let pad = |dir: Vec3| rounding * (off + terms.dot(sizes(dir)));
        let most = b.mag() + pad(y);
        // Not a comparison a NaN passes.
        (a.lo - pad(x) >= -reach && most <= reach).then_some(Spread {
            most,
            on: b.mag() <= pad(y),
        })
    };
    // Points, each with the size of the terms its coordinates were summed from.
    let hull = |points: &mut dyn Iterator<Item = (Point3, Vec3)>, rounding: f64| {
        let mut all = Spread::NONE;
        for (p, terms) in points {
            let w = p - o;
            let [a, b] = [x, y].map(|dir| Ivl::from(w.dot(dir)));
            all = all.and(one(a, b, terms, rounding)?);
        }
        Some(all)
    };
    // The circle or ellipse about `own`'s origin with signed semi-axes `axes` along its x and y.
    let round = |own: &Frame, axes: [f64; 2]| {
        let (left, _) = round_along(own, axes, over, o, x);
        let (lo, hi) = round_along(own, axes, over, o, y);
        let [a, b] = axes.map(f64::abs);
        let terms = sizes(own.origin().to_vec())
            + sizes(o.to_vec())
            + sizes(own.x().as_vec()) * a
            + sizes(own.y().as_vec()) * b;
        let pad = |dir: Vec3| ROUNDING * (a.max(b) + terms.dot(sizes(dir)));
        let side = hi.max(-lo);
        let most = side + pad(y);
        (left - pad(x) >= -reach && most <= reach).then_some(Spread {
            most,
            on: side <= pad(y),
        })
    };
    match curve {
        Curve::Line(l) => {
            let (from, d) = (l.origin(), l.direction());
            let foot = (o - from).dot(d) / d.length_squared();
            let at = |t: f64| (l.point(t), sizes(from.to_vec()) + sizes(d * t));
            hull(
                &mut [over.min(), foot.clamp(over.min(), over.max()), over.max()]
                    .into_iter()
                    .map(at),
                ROUNDING,
            )
        }
        Curve::Circle(c) => {
            let r = c.radius().mm();
            round(c.frame(), [r, r * c.sense().sign()])
        }
        Curve::Ellipse(e) => round(
            e.frame(),
            [e.semi_x().mm(), e.semi_y().mm() * e.sense().sign()],
        ),
        Curve::Parabola(_) | Curve::Hyperbola(_) => {
            let c = Controls::new(curve, over.min(), over.max())?;
            let [arm_x, arm_y] = [c.own.x(), c.own.y()].map(|v| sizes(v.as_vec()));
            let centre = sizes(c.own.origin().to_vec());
            let mut all = Spread::NONE;
            for ((a, b), [u, v]) in c.along(o, x).into_iter().zip(c.along(o, y)).zip(c.at) {
                let terms = centre + arm_x * u.mag() + arm_y * v.mag();
                all = all.and(one(a, b, terms, ROUNDING)?);
            }
            Some(all)
        }
        Curve::Nurbs(n) => {
            let points = |n: &scx_nurbs::NurbsCurve<3>, terms: Option<Vec3>, rounding: f64| {
                hull(
                    &mut n.points().iter().map(|&[a, b, c]| {
                        let p = Point3::new(a, b, c);
                        (p, terms.unwrap_or_else(|| sizes(p.to_vec())))
                    }),
                    rounding,
                )
            };
            let dom = n.domain();
            // Cutting a rational curve rounds its points by up to the ratio of its weights, and
            // sums each from points of the whole curve.
            let (light, heavy) = n.weights().map_or((1.0, 1.0), |w| {
                w.iter()
                    .fold((f64::INFINITY, 0.0_f64), |(a, b), &w| (a.min(w), b.max(w)))
            });
            if !(light > 0.0 && dom.min() <= over.min() && over.max() <= dom.max()) {
                return None;
            }
            points(n, None, ROUNDING).or_else(|| {
                let whole = n.points().iter().fold(Vec3::ZERO, |m, &[a, b, c]| {
                    Vec3::new(m.x.max(a.abs()), m.y.max(b.abs()), m.z.max(c.abs()))
                });
                points(
                    &restricted(n, over.min(), over.max())?,
                    Some(whole),
                    ROUNDING * (heavy / light),
                )
            })
        }
        _ => None,
    }
}

/// The range of the coordinate from `origin` along `dir`, over the angles `over`, on the circle
/// or ellipse about `own`'s origin with signed semi-axes `axes` along its x and y:
/// `m + a cos t + b sin t`, whose extremes are at the interval's ends and where `t` is the
/// angle of `(a, b)`, or opposite it, inside the interval. An extreme that rounding leaves in
/// doubt is taken to be inside: the range is never short of it by more than the arithmetic of
/// the coordinate itself.
fn round_along(
    own: &Frame,
    axes: [f64; 2],
    over: Extent1d,
    origin: Point3,
    dir: Vec3,
) -> (f64, f64) {
    let m = (own.origin() - origin).dot(dir);
    let a = axes[0] * own.x().as_vec().dot(dir);
    let b = axes[1] * own.y().as_vec().dot(dir);
    let at = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        m + a * c + b * s
    };
    let (from, to) = (over.min(), over.max());
    let (p, q) = (at(from), at(to));
    let (top, size) = (fmath::atan2(b, a), fmath::hypot(a, b));
    // `t - from` is rounded to within `EPSILON / 2` of itself, and reducing it by the rounded
    // `TAU` leaves the difference of the two for each turn, `EPSILON / 4` of the angle: all
    // under `EPSILON` of the largest angle here, of which four are taken either side. Past an
    // angle of about 1e15 that is a turn, and every extreme is inside.
    let slack = 4.0 * f64::EPSILON * (from.abs().max(to.abs()) + TAU);
    let inside = |t: f64| (t - from + slack).rem_euclid(TAU) <= to - from + 2.0 * slack;
    (
        if inside(top + PI) { m - size } else { p.min(q) },
        if inside(top) { m + size } else { p.max(q) },
    )
}

/// How far the seam edges `seams` of `read` may stand to either side of `frame`'s half-plane
/// (mm), wherever a turn takes them. The turn is rigid, so a seam is clear of a curve at the
/// angle its frame is turned by where the curve, taken that much wider, does not reach the
/// angle: the margin every hull a seam is placed or tested by is built with.
///
/// # Errors
///
/// `CutShape` for a seam not proved within its reach of the half-plane.
fn cut_spread_of(
    read: &FaceRead,
    frame: &Frame,
    seams: &[usize],
    face: FaceId,
) -> Result<Spread, SeamError> {
    let mut all = Spread::NONE;
    for e in seams.iter().filter_map(|&i| read.edges.get(i)) {
        let EdgeShape::Curve { curve, interval } = &e.shape else {
            continue;
        };
        match spread_on(curve, *interval, frame, e.reach) {
            Some(s) => all = all.and(s),
            None => return Err(SeamError::CutShape { face, edge: e.id }),
        }
    }
    Ok(all)
}

fn read_body(body: &Brep, face: FaceId) -> Result<FaceRead, SeamError> {
    let f = body.face(face).ok_or_else(|| SeamError::Absent {
        entity: face.into(),
    })?;
    read_record(f.record(), face, body.resolution().zone().mm(), |id| {
        let e = body
            .edge(id)
            .ok_or_else(|| SeamError::Absent { entity: id.into() })?;
        Ok((
            e.shape().clone(),
            e.ends(),
            e.accuracy().map_or(0.0, |a| a.acc.length().mm()),
        ))
    })
}

fn read_draft(draft: &Draft, face: FaceId, zone: f64) -> Result<FaceRead, SeamError> {
    let f = draft.face(face).ok_or_else(|| SeamError::Absent {
        entity: face.into(),
    })?;
    read_record(f.record(), face, zone, |id| {
        let e = draft
            .edge(id)
            .ok_or_else(|| SeamError::Absent { entity: id.into() })?;
        let shape = e.shape().ok_or(SeamError::Pending { edge: id })?;
        Ok((
            shape.clone(),
            e.ends(),
            e.accuracy().map_or(0.0, |a| a.acc.length().mm()),
        ))
    })
}

/// Whether `curve` is a circle about `frame`'s axis: its centre on it, its plane square
/// to it, within `reach` ([`circle_about`]).
fn about_axis(curve: &Curve, frame: &Frame, reach: f64) -> bool {
    circle_about(curve, frame, reach).is_some()
}

/// The circle about `frame`'s axis that `curve`, an edge of a face of revolution about that
/// axis, runs on: its height along the axis and its radius. A circle whose centre lies on the
/// axis and whose plane is square to it, within `reach`; or a NURBS curve with positive
/// weights whose control points stand within `reach` of one plane square to the axis (row
/// `PF4669`: a rim kept as the exact rational circle a Boolean copied, the pin's merge
/// copying edge curves as they are). Such a curve lies in that slab (the strong convex hull
/// property), and on the face's surface within its accuracy, whose section by a plane square
/// to its axis is circles about the axis; the curve is connected, so it runs on one of them,
/// whose radius its start gives. `None` for any other curve.
fn circle_about(curve: &Curve, frame: &Frame, reach: f64) -> Option<(f64, f64)> {
    let (o, z) = (frame.origin(), frame.z().as_vec());
    let radial = |p: Point3| {
        let w = p - o;
        (w - z * w.dot(z)).length()
    };
    match curve {
        Curve::Circle(c) => {
            let off = radial(c.frame().origin());
            let tilt = c.frame().z().as_vec().cross(z).length() * c.radius().mm();
            (off <= reach && tilt <= reach)
                .then(|| ((c.frame().origin() - o).dot(z), c.radius().mm()))
        }
        Curve::Nurbs(n) => {
            if n.weights().is_some_and(|w| w.iter().any(|&w| !(w > 0.0))) {
                return None;
            }
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for &[x, y, h] in n.points() {
                let t = (Point3::new(x, y, h) - o).dot(z);
                lo = lo.min(t);
                hi = hi.max(t);
            }
            let start = curve.point(n.domain().min());
            let radius = radial(start);
            (hi - lo <= reach && radius > reach && radius.is_finite())
                .then_some((0.5 * (lo + hi), radius))
        }
        _ => None,
    }
}

/// A face's edges sorted for the turn: its seam edges in `u`, the closed circles about the
/// axis its seam ends on (rims, and a torus's tube-start circle), and the rest.
struct Layout {
    seams: Vec<usize>,
    rims: Vec<usize>,
    rest: Vec<usize>,
    moved: Vec<VertexId>,
}

fn layout(read: &FaceRead, frame: &Frame) -> Layout {
    let edge_curve = |e: &FaceEdge| match &e.shape {
        EdgeShape::Curve { curve, .. } => Some(curve.clone()),
        EdgeShape::Collapsed => None,
    };
    let mut seams = Vec::new();
    for (i, e) in read.edges.iter().enumerate() {
        if e.uses >= 2
            && let Some(c) = edge_curve(e)
            && !about_axis(&c, frame, e.reach)
        {
            seams.push(i);
        }
    }
    let mut moved: Vec<VertexId> = Vec::new();
    for e in seams.iter().filter_map(|&i| read.edges.get(i)) {
        if let EdgeShape::Curve { curve, interval } = &e.shape {
            for (k, v) in e.ends.into_iter().enumerate() {
                let t = if k == 0 {
                    interval.min()
                } else {
                    interval.max()
                };
                let w = curve.point(t) - frame.origin();
                let z = frame.z().as_vec();
                if (w - z * w.dot(z)).length() > e.reach && !moved.contains(&v) {
                    moved.push(v);
                }
            }
        }
    }
    let (mut rims, mut rest) = (Vec::new(), Vec::new());
    for (i, e) in read.edges.iter().enumerate() {
        if seams.contains(&i) {
            continue;
        }
        if e.ends.iter().any(|v| moved.contains(v)) {
            rims.push(i);
        } else {
            rest.push(i);
        }
    }
    Layout {
        seams,
        rims,
        rest,
        moved,
    }
}

/// The other arc of the broken rim that `arc` slides on, with the vertex they meet at: the
/// one other rim of `lay` there, on the same circle about the axis, and no moved vertex at
/// either arc's far end. `None` where `arc` does not end between two such arcs.
fn partner<'r>(
    read: &'r FaceRead,
    frame: &Frame,
    lay: &Layout,
    arc: &FaceEdge,
) -> Option<(&'r FaceEdge, VertexId)> {
    let moved_end = |e: &FaceEdge| {
        let [a, b] = e.ends;
        match (lay.moved.contains(&a), lay.moved.contains(&b)) {
            (true, false) => Some(a),
            (false, true) => Some(b),
            _ => None,
        }
    };
    let v = moved_end(arc)?;
    let mut at = lay
        .rims
        .iter()
        .filter_map(|&i| read.edges.get(i))
        .filter(|e| e.id != arc.id && e.ends.contains(&v));
    let other = at.next()?;
    if at.next().is_some() || moved_end(other) != Some(v) {
        return None;
    }
    let reach = arc.reach.max(other.reach);
    let (EdgeShape::Curve { curve: ca, .. }, EdgeShape::Curve { curve: cb, .. }) =
        (&arc.shape, &other.shape)
    else {
        return None;
    };
    // Two circles, or two NURBS curves on one circle about the axis (row `PF4669`).
    if matches!(ca, Curve::Circle(_)) != matches!(cb, Curve::Circle(_)) {
        return None;
    }
    let (Some((ha, ra)), Some((hb, rb))) = (
        circle_about(ca, frame, reach),
        circle_about(cb, frame, reach),
    ) else {
        return None;
    };
    let one = (ha - hb).abs() <= reach && (ra - rb).abs() <= reach;
    one.then_some((other, v))
}

/// How far `arc`'s moved end runs along its parameter when the vertex `v` slides to the
/// seam's new place, and whether that is the arc's first end: the one way round (`by` turns,
/// or `by - 1`) that leaves both arcs longer than the reach. The two arcs cover at most one
/// turn, so at most one way does.
fn slide(
    arc: &FaceEdge,
    other: &FaceEdge,
    v: VertexId,
    frame: &Frame,
    by: f64,
) -> Option<(f64, bool)> {
    // The end's step for one radian about the axis, the arc's length and its radius.
    let read = |e: &FaceEdge| {
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = &e.shape
        else {
            return None;
        };
        let along = if c.frame().z().as_vec().dot(frame.z().as_vec()) > 0.0 {
            1.0
        } else {
            -1.0
        };
        Some((
            along,
            e.ends[0] == v,
            interval.max() - interval.min(),
            c.radius().mm(),
        ))
    };
    let stays = |e: &FaceEdge, turn: f64| {
        read(e).is_some_and(|(along, first, length, radius)| {
            let grown = if first { -along * turn } else { along * turn };
            (length + grown) * radius > e.reach
        })
    };
    let (along, first, ..) = read(arc)?;
    [by, by - 1.0]
        .into_iter()
        .map(|t| t * TAU)
        .find(|&t| stays(arc, t) && stays(other, t))
        .map(|t| (along * t, first))
}

/// The rims a turn may carry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Rims {
    /// Closed circles about the axis only.
    Closed,
    /// Those, and two arcs of one circle about the axis that meet at the seam's end.
    Broken,
}

/// Whether the turn can carry `lay` as it is, before any hull or record is built: every
/// seam edge is a curve used by `face` alone, every rim is one that `rims` allows, and only
/// the seam edges and the rims meet a moved vertex in the whole body (`edges`: each edge's
/// id, ends, and whether a face other than `face` uses it).
///
/// # Errors
///
/// `SeamShape`, naming the first edge the turn cannot carry.
fn carried(
    read: &FaceRead,
    frame: &Frame,
    lay: &Layout,
    face: FaceId,
    rims: Rims,
    edges: impl Iterator<Item = (EdgeId, [VertexId; 2], bool)>,
) -> Result<(), SeamError> {
    let shape_err = |edge| SeamError::SeamShape { face, edge };
    if lay.seams.is_empty() {
        return Ok(());
    }
    let ours: Vec<EdgeId> = lay
        .seams
        .iter()
        .chain(&lay.rims)
        .filter_map(|&i| read.edges.get(i).map(|e| e.id))
        .collect();
    for e in lay.seams.iter().filter_map(|&i| read.edges.get(i)) {
        if !matches!(e.shape, EdgeShape::Curve { .. }) {
            return Err(shape_err(e.id));
        }
    }
    for e in lay.rims.iter().filter_map(|&i| read.edges.get(i)) {
        let EdgeShape::Curve { curve, .. } = &e.shape else {
            return Err(shape_err(e.id));
        };
        let held = if e.ends[0] == e.ends[1] {
            // A closed circle about the axis, started at a moved vertex.
            about_axis(curve, frame, e.reach)
        } else {
            rims == Rims::Broken && partner(read, frame, lay, e).is_some()
        };
        if !held {
            return Err(shape_err(e.id));
        }
    }
    for (id, ends, shared) in edges {
        let seam = lay
            .seams
            .iter()
            .any(|&i| read.edges.get(i).is_some_and(|e| e.id == id));
        if (seam && shared) || (ends.iter().any(|v| lay.moved.contains(v)) && !ours.contains(&id)) {
            return Err(shape_err(id));
        }
    }
    Ok(())
}

/// The hull of `edges` about `frame`'s axis.
fn hull_of(read: &FaceRead, frame: &Frame, edges: &[usize], margin: f64) -> Hull {
    let mut hull = Hull::new();
    for e in edges.iter().filter_map(|&i| read.edges.get(i)) {
        if let EdgeShape::Curve { curve, interval } = &e.shape {
            hull.add_curve(frame, curve, *interval, e.reach + margin);
        }
    }
    hull
}

/// Whether a seam at `at` (turns) stays clear of `hull`'s pieces that stand on the axis
/// beyond the tolerance of the face's vertex there (decision 5 of `SE1a`, made a condition
/// in `SE1b`, tightened in `SE1b2`). A piece through the axis lies within `off` (its
/// points' distance from the axis, [`Hull::axis_reach`]) of the sector over its other
/// points, so a seam `delta` from the hull can meet the piece's exact curve only within
/// `2 off / sin delta` of the axis; that radius, as a distance from the
/// pole or apex along the surface's meridian, must lie within the tolerance of every
/// vertex of the face on the axis. A hull off the axis is clear; one on it with no vertex
/// there, or on a surface whose meridian near the axis has no bound here, is not.
/// A seam `spread` to either side of its angle adds that to `off`. `tolerance` gives a
/// vertex's point and tolerance (mm).
fn axis_clear(
    read: &FaceRead,
    frame: &Frame,
    hull: &Hull,
    (at, spread): (f64, f64),
    tolerance: impl Fn(VertexId) -> Option<(Point3, f64)>,
) -> bool {
    if !hull.touches_axis() {
        return true;
    }
    if hull.is_whole() {
        return false;
    }
    // The angle from the seam to the nearest arc, radians, a quarter turn at most.
    let quarter = FRAC_PI_2;
    let mut delta = quarter;
    for &(s, w) in hull.arcs() {
        if (at - s).rem_euclid(1.0) <= w {
            return false;
        }
        let d = (s - at).rem_euclid(1.0).min((at - s - w).rem_euclid(1.0));
        delta = delta.min(d * TAU);
    }
    // The bound is grown by a part in 10^12 to cover its own rounding.
    let radius = 2.0 * (hull.axis_reach() + spread) / fmath::sin(delta) * (1.0 + 1e-12);
    // From the radius off the axis to the distance from the pole or apex: a cone's
    // meridian leaves the apex at its half-angle, a sphere's square to the axis, so a point
    // within a quarter turn of the pole lies within sqrt 2 of its radius.
    let per = match &read.surface {
        Surface::Sphere(_) => core::f64::consts::SQRT_2,
        Surface::Cone(c) => 1.0 / fmath::sin(c.half_angle().abs()),
        _ => return false,
    };
    let distance = radius * per;
    if !distance.is_finite() {
        return false;
    }
    let (o, z) = (frame.origin(), frame.z().as_vec());
    let mut any = false;
    for v in read.edges.iter().flat_map(|e| e.ends) {
        let Some((p, tol)) = tolerance(v) else {
            return false;
        };
        let w = p - o;
        if (w - z * w.dot(z)).length() > hull.axis_reach().max(tol) {
            continue;
        }
        any = true;
        if distance > tol {
            return false;
        }
    }
    any
}

/// Names the refusal of a region that reaches the axis, by the surface's kind.
fn axis_refusal(surface: &Surface, face: FaceId) -> SeamError {
    match surface {
        Surface::Sphere(_) | Surface::Procedural(_) => SeamError::PoleInBand { face },
        Surface::Torus(t) if t.pole().is_some() => SeamError::PoleInBand { face },
        Surface::Cone(_) => SeamError::ApexInRegion { face },
        _ => SeamError::NoGap { face },
    }
}

/// The frame `face` of `body` is read on here: its surface's [`seam_frame`], its x axis toward
/// where the face is cut open even where that is not the surface's `u = 0`; and how far the cut
/// may stand to either side of that x axis, nought but for a cut kept within its accuracy only.
/// A band given to [`seam_room_beside`] or [`seam_room_clear_of`] is built on the frame, its
/// reach widened by that much.
///
/// # Errors
///
/// `Absent`, `CutShape`, and as [`seam_frame`].
pub fn cut_frame(body: &Brep, face: FaceId) -> Result<(Frame, Length), SeamError> {
    let read = read_body(body, face)?;
    let frame = seam_frame(read.cut_surface(face)?, face)?;
    let spread = cut_spread_of(&read, &frame, &layout(&read, &frame).seams, face)?.most;
    Ok((frame, Length::from_mm(spread)))
}

/// Where `face`'s seam can go so that it clears `region`: [`SeamRoom::Clear`] where it
/// already sits in the middle third of the widest gap, else the dyadic turn into it. A
/// closed B-spline's turn is in turns of its period, read from its pcurves (module docs).
///
/// # Errors
///
/// [`SeamError`]: an absent face or edge; a face with no seam or none a turn can move
/// (`NotClosed`, `NoAxis`; `ClosedBSpline` for a closed B-spline asked to clear a footprint
/// or band); a region whose hull is the whole turn, or whose
/// widest gap is under three tolerance angles (`NoGap`); a footprint or band that reaches
/// a pole (`PoleInBand`) or a cone's apex (`ApexInRegion`); for [`Region::Loops`] and
/// [`Region::Features`], a face whose seam the turn cannot carry (`SeamShape`), refused
/// before its hull is built.
pub fn seam_room(body: &Brep, face: FaceId, region: &Region) -> Result<SeamRoom, SeamError> {
    room_beside(body, face, region, &Hull::new())
}

/// [`seam_room`] of [`Region::Features`], clear as well of `band`, a hull built on the face's
/// [`cut_frame`] (a closed B-spline's by [`period_band`]). The gap is the widest that is clear
/// of both.
///
/// # Errors
///
/// As [`seam_room`].
pub fn seam_room_beside(body: &Brep, face: FaceId, band: &Hull) -> Result<SeamRoom, SeamError> {
    room_beside(body, face, &Region::Features, band)
}

/// [`seam_room`] of [`Region::Loops`], clear as well of `band`, a hull built on the face's
/// [`cut_frame`]: a stretch of the face a caller is about to cut away (a replacement's lens,
/// where a moved face passes the face's far rim). The gap is the widest that is clear of both.
///
/// # Errors
///
/// As [`seam_room`].
pub fn seam_room_clear_of(body: &Brep, face: FaceId, band: &Hull) -> Result<SeamRoom, SeamError> {
    room_beside(body, face, &Region::Loops, band)
}

/// The band about edges of the closed B-spline `face`, for [`seam_room_beside`]: the hull, in
/// turns of the face's period from where its seam is, of each edge of `on` on the face and of
/// each vertex of `ends` on its loops, each widened along the face's `u` by a part of a turn
/// whose sampled point is its reach (mm) away: a choice of where the seam may go, not a
/// proved clearance from the edges.
/// `None` for a face that is no closed B-spline ([`seam_frame`] reads the others). A reach
/// that no part of a turn spans makes the hull whole.
#[must_use]
pub fn period_band(
    body: &Brep,
    face: FaceId,
    on: &[(EdgeId, f64)],
    ends: &[(VertexId, f64)],
) -> Option<Hull> {
    let f = body.face(face)?;
    let c = spline::closed(f.surface())?;
    spline::band(body, f.record(), &c, on, ends)
}

/// [`seam_room`]; `band` ([`seam_room_beside`]) is read for a region of the face's own only.
fn room_beside(
    body: &Brep,
    face: FaceId,
    region: &Region,
    band: &Hull,
) -> Result<SeamRoom, SeamError> {
    let read = read_body(body, face)?;
    if let Some(c) = spline::closed(&read.surface) {
        let rec = body.face(face).ok_or_else(|| SeamError::Absent {
            entity: face.into(),
        })?;
        let edges = body.edges().map(|e| (e.id(), e.ends()));
        return spline::room(&read, rec.record(), &c, face, region, band, edges);
    }
    let frame = seam_frame(read.cut_surface(face)?, face)?;
    let zone = body.resolution().zone().mm();
    let spread =
        || cut_spread_of(&read, &frame, &layout(&read, &frame).seams, face).map(|s| s.most);
    let hull = match region {
        Region::Loops | Region::Features => {
            let edges = || {
                body.edges()
                    .map(|e| (e.id(), e.ends(), e.fins().any(|f| f.face != face)))
            };
            let tolerance = |v: VertexId| {
                body.vertex(v).map(|v| {
                    (
                        v.point(),
                        v.accuracy().map_or(zone, |a| a.acc.length().mm().max(zone)),
                    )
                })
            };
            let rec = body.face(face).map(crate::view::Face::record);
            return own_room(&read, &frame, rec, face, region, band, edges, tolerance);
        }
        Region::Footprint(points) => {
            let mut hull = Hull::new();
            hull.add_points(&frame, points, zone + spread()?);
            if hull.touches_axis() || hull.is_whole() {
                return Err(footprint_refusal(&read.surface, &frame, points, zone, face));
            }
            hull
        }
        Region::Band { edges, margin } => {
            let mut hull = Hull::new();
            let spread = spread()?;
            for &id in edges {
                let e = body
                    .edge(id)
                    .ok_or_else(|| SeamError::Absent { entity: id.into() })?;
                if let EdgeShape::Curve { curve, interval } = e.shape() {
                    let acc = e.accuracy().map_or(0.0, |a| a.acc.length().mm());
                    hull.add_curve(
                        &frame,
                        curve,
                        *interval,
                        zone.max(acc) + margin.mm() + spread,
                    );
                }
            }
            if hull.touches_axis() {
                return Err(axis_refusal(&read.surface, face));
            }
            hull
        }
    };
    place(&hull, face)
}

/// The room of [`Region::Loops`] or [`Region::Features`] (any other region reads as
/// [`Region::Loops`]) on a face read as `read`, its record `rec`, beside `band`: `edges`
/// lists every edge of the body or draft (its id, ends and whether a face other than `face`
/// uses it), `tolerance` each vertex's point and the distance it is held within.
#[allow(clippy::too_many_arguments)]
fn own_room<I>(
    read: &FaceRead,
    frame: &Frame,
    rec: Option<&FaceRecord>,
    face: FaceId,
    region: &Region,
    band: &Hull,
    edges: impl Fn() -> I,
    tolerance: impl Fn(VertexId) -> Option<(Point3, f64)>,
) -> Result<SeamRoom, SeamError>
where
    I: Iterator<Item = (EdgeId, [VertexId; 2], bool)>,
{
    let mut lay = layout(read, frame);
    // A face the turn cannot carry is refused before its hull is built; a seam
    // its loops split is carried whole.
    if let Err(e) = carried(read, frame, &lay, face, Rims::Closed, edges()) {
        if let Some(chain) = chain::split_seam(read, frame, &lay, edges()) {
            lay = chain.lay;
        } else if *region == Region::Features {
            if let Err(e) = carried(read, frame, &lay, face, Rims::Broken, edges()) {
                lay = rec
                    .and_then(|rec| lift::off_feature(rec, read, frame, &lay, face, &edges))
                    .ok_or(e)?
                    .lay;
            }
        } else {
            return Err(e);
        }
    }
    let spread = cut_spread_of(read, frame, &lay.seams, face)?.most;
    let mut hull = hull_of(read, frame, &lay.rest, spread);
    hull.join(band);
    let room = place(&hull, face)?;
    let at = match room {
        SeamRoom::Clear { .. } => 0.0,
        SeamRoom::Turn { by, .. } => by,
    };
    if !axis_clear(read, frame, &hull, (at, spread), tolerance) {
        return Err(axis_refusal(&read.surface, face));
    }
    Ok(room)
}

/// [`seam_room`] of [`Region::Features`] for a face of a draft (row `PF5460`: a Boolean's
/// result, before it is finished), its vertices held within the zone of `doc` or their
/// recorded accuracy. A closed B-spline face is refused ([`SeamError::ClosedBSpline`]).
///
/// # Errors
///
/// As [`seam_room`]; [`SeamError::Pending`] for a face with an edge still pending.
pub fn seam_room_in_draft(
    draft: &Draft,
    face: FaceId,
    doc: &Document,
) -> Result<SeamRoom, SeamError> {
    let zone = doc.resolution().zone().mm();
    let read = read_draft(draft, face, zone)?;
    if spline::closed(&read.surface).is_some() {
        return Err(SeamError::ClosedBSpline { face });
    }
    let frame = seam_frame(read.cut_surface(face)?, face)?;
    let edges = || {
        draft
            .edges()
            .map(|e| (e.id(), e.ends(), e.fins().any(|f| f.face != face)))
    };
    let tolerance = |v: VertexId| {
        draft.vertex(v).map(|v| {
            (
                v.point(),
                v.accuracy().map_or(zone, |a| a.acc.length().mm().max(zone)),
            )
        })
    };
    let rec = draft.face(face).map(crate::view::Face::record);
    own_room(
        &read,
        &frame,
        rec,
        face,
        &Region::Features,
        &Hull::new(),
        edges,
        tolerance,
    )
}

/// A footprint whose hull meets the axis: a pole or apex refusal where the footprint's
/// height along the axis reaches one, `NoGap` otherwise.
fn footprint_refusal(
    surface: &Surface,
    frame: &Frame,
    points: &[Point3],
    zone: f64,
    face: FaceId,
) -> SeamError {
    let z = frame.z().as_vec();
    let h = |p: Point3| (p - frame.origin()).dot(z);
    let (lo, hi) = points
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &p| {
            (a.min(h(p)), b.max(h(p)))
        });
    let poles: Vec<Point3> = match surface {
        Surface::Sphere(s) => s.poles().iter().map(|p| p.point).collect(),
        Surface::Cone(c) => vec![c.pole().point],
        Surface::Torus(t) => t.pole().map(|p| p.point).into_iter().collect(),
        _ => Vec::new(),
    };
    if poles
        .iter()
        .any(|&p| h(p) >= lo - zone && h(p) <= hi + zone)
    {
        axis_refusal(surface, face)
    } else {
        SeamError::NoGap { face }
    }
}

/// A face turned by [`turn_seam`]: what [`turn_back`] needs to undo it.
#[derive(Debug, Clone, PartialEq)]
pub struct Turned {
    face: FaceId,
    by: f64,
    was: Surface,
    /// `was` as the turn read it, its angle started where the face was cut open.
    from: Surface,
    now: Surface,
    edges: Vec<(EdgeId, EdgeShape, EdgeShape)>,
    vertices: Vec<(VertexId, Point3, Point3)>,
    neighbours: Vec<FaceId>,
    joins: Vec<EdgeJoin>,
    carried_whole: bool,
    slid: bool,
    lifted: Option<(lift::Lifted, EdgeShape)>,
    spline: Option<spline::Back>,
}

impl Turned {
    /// The face.
    #[must_use]
    pub const fn face(&self) -> FaceId {
        self.face
    }

    /// The turn, in turns; `0` for a face left where it was ([`SeamRoom::Clear`]).
    #[must_use]
    pub const fn by(&self) -> f64 {
        self.by
    }

    /// The face's surface before the turn.
    #[must_use]
    pub const fn was(&self) -> &Surface {
        &self.was
    }

    /// The edges the turn moved (a wrapping face's seam edges and the circles its seam
    /// ends on), each with its shape before and after.
    #[must_use]
    pub fn edges(&self) -> &[(EdgeId, EdgeShape, EdgeShape)] {
        &self.edges
    }

    /// The other faces whose pcurves the turn wrote again (those using a moved edge).
    #[must_use]
    pub fn neighbours(&self) -> &[FaceId] {
        &self.neighbours
    }

    /// The edges joined where the face's loops split its seam: once the seam is carried
    /// whole past them, the edges at each inner vertex of the split seam that run on are
    /// joined there (`Draft::join_edges_at`).
    #[must_use]
    pub fn joins(&self) -> &[EdgeJoin] {
        &self.joins
    }

    /// Whether the face's loops were rebuilt or its split seam carried as one edge:
    /// [`turn_back`] puts a cylinder's back across the holes it crossed, and keeps any
    /// other's turned seam.
    #[must_use]
    pub const fn carried_whole(&self) -> bool {
        self.carried_whole
    }

    /// Whether an end of the seam slid along two arcs of a broken rim, or moved off a
    /// feature onto an arc of the rim ([`Region::Features`]).
    #[must_use]
    pub const fn slid(&self) -> bool {
        self.slid
    }

    /// Whether an end of the seam moved off a feature onto an arc of the rim
    /// ([`Region::Features`]); [`turn_back`] carries it back and joins the arc again.
    #[must_use]
    pub const fn lifted(&self) -> bool {
        self.lifted.is_some()
    }

    /// Where an end of the seam moved off a feature: the rim's arc it split, and the new
    /// edge from the landed vertex on to the arc's old end (row `PF39`: an asked arc's ask
    /// takes both).
    #[must_use]
    pub fn split_arc(&self) -> Option<[EdgeId; 2]> {
        self.lifted.as_ref().map(|(l, _)| l.split())
    }
}

/// What a write changed, to restore on a later refusal: the records as they were.
struct Saved {
    faces: Vec<(FaceId, FaceRecord)>,
    edges: Vec<(EdgeId, EdgeShape)>,
    vertices: Vec<(VertexId, Point3)>,
}

impl Saved {
    fn restore(self, draft: &mut Draft) {
        for (id, rec) in self.faces {
            draft.edit_face(id, |r| *r = rec);
        }
        for (id, shape) in self.edges {
            if let Some(g) = draft.edge_mut(id) {
                g.shape = shape;
            }
        }
        for (id, p) in self.vertices {
            if let Some(v) = draft.vertex_mut(id) {
                v.point = p;
            }
        }
    }
}

/// Writes `faces`' surfaces and pcurves, `edges`' shapes and `vertices`' points, all or
/// nothing: on a writer's refusal everything is put back.
fn write_all(
    draft: &mut Draft,
    doc: Document,
    surface: (FaceId, Surface),
    neighbours: &[FaceId],
    edges: &[(EdgeId, EdgeShape)],
    vertices: &[(VertexId, Point3)],
) -> Result<(), SeamError> {
    write_all_fitting(
        draft,
        doc,
        surface,
        neighbours,
        edges,
        vertices,
        Proofs::Prove,
        None,
    )
}

/// [`write_all`], a face whose exact writer asks for a fit ([`PcurveWriteError::NeedsFit`])
/// written by the fitting writer instead ([`Draft::write_pcurves_fitting`]) where `fit` gives
/// its budget: every fitted use proved with no raise (its gap certified within D10's sum,
/// its edge's reach, the zone and its certified off-surface gap), else the
/// exact writer's refusal stands. A face carrying a fitted pcurve (an intersection curve
/// the Boolean fitted) turns so; its fitted uses are the same curves on the same surface,
/// turned. The exact writer runs under the caller's `proofs` ([`Draft::write_pcurves_under`]).
#[allow(clippy::too_many_arguments)]
fn write_all_fitting(
    draft: &mut Draft,
    doc: Document,
    surface: (FaceId, Surface),
    neighbours: &[FaceId],
    edges: &[(EdgeId, EdgeShape)],
    vertices: &[(VertexId, Point3)],
    proofs: Proofs,
    mut fit: Option<(&mut Budget, &Stop)>,
) -> Result<(), SeamError> {
    let mut saved = Saved {
        faces: Vec::new(),
        edges: Vec::new(),
        vertices: Vec::new(),
    };
    for &f in core::iter::once(&surface.0).chain(neighbours) {
        if let Some(v) = draft.face(f) {
            saved.faces.push((f, v.record().clone()));
        }
    }
    for (id, shape) in edges {
        if let Some(g) = draft.edge_mut(*id) {
            saved
                .edges
                .push((*id, core::mem::replace(&mut g.shape, shape.clone())));
        }
    }
    for &(id, p) in vertices {
        if let Some(v) = draft.vertex_mut(id) {
            saved
                .vertices
                .push((id, core::mem::replace(&mut v.point, p)));
        }
    }
    let (face, s) = surface;
    draft.edit_face(face, |r| r.surface = s);
    for &f in core::iter::once(&face).chain(neighbours) {
        let fit_now = fit.as_mut().map(|(budget, stop)| (&mut **budget, *stop));
        if let Err(cause) = write_one_fitting(draft, f, doc, proofs, fit_now) {
            saved.restore(draft);
            return Err(match &fit {
                Some((budget, _)) => unwritten(f, cause, budget),
                None => SeamError::Pcurves { face: f, cause },
            });
        }
    }
    if let Some((_, was)) = saved.faces.first().filter(|(f, _)| *f == face) {
        made::carry(draft, face, was);
    }
    Ok(())
}

/// The pcurves of face `f` written exactly, or, where the exact writer asks for a fit and `fit`
/// gives its budget, by the fitting writer, every fitted use proved with no raise
/// ([`write_all_fitting`]'s rule); else the refusal, the face possibly written.
fn write_one_fitting(
    draft: &mut Draft,
    f: FaceId,
    doc: Document,
    proofs: Proofs,
    fit: Option<(&mut Budget, &Stop)>,
) -> Result<(), PcurveWriteError> {
    let cause = match draft.write_pcurves_under(f, &doc, proofs) {
        Err(cause @ PcurveWriteError::NeedsFit { .. }) => cause,
        done => return done,
    };
    let Some((budget, stop)) = fit else {
        return Err(cause);
    };
    let fitted = draft.write_pcurves_fitting(f, &doc, Proofs::Prove, budget, stop)?;
    if fitted.iter().all(|u| u.proved && u.raise.is_none()) {
        Ok(())
    } else {
        Err(cause)
    }
}

/// Turns `face`'s seam as `room` places it: the surface's frame turned about its axis and
/// every pcurve of the face written again exactly; for a face that wraps about the axis,
/// its seam edges turned with their off-axis vertices and the closed circles about the axis
/// they end on started again there (or, on a rim broken by other edges, the two arcs they
/// end between grown and shrunk to meet there), with the pcurves of every face using those
/// written again. The face's id and every other id are kept: [`Draft::finish`] reports the
/// face (and a wrapping face's moved edges, vertices and neighbours) as modified. A
/// [`SeamRoom::Clear`] writes nothing. A closed B-spline face's seam moves in the parameter
/// instead (module docs), its other pcurves moved by whole periods.
///
/// # Errors
///
/// [`SeamError`], the draft unchanged: an absent face or pending edge; a face no rotation
/// turns; a closed B-spline whose net does not move (`Spline`); a wrapping face whose turned seam would cross one of its edges (`Crossing`) or
/// whose seam meets an edge the turn cannot carry (`SeamShape`); the exact writer's refusal
/// (`Pcurves`).
pub fn turn_seam(
    draft: &mut Draft,
    face: FaceId,
    room: &SeamRoom,
    doc: &Document,
) -> Result<Turned, SeamError> {
    turn_seam_with(draft, face, room, *doc, None)
}

/// [`turn_seam`], a face or neighbour whose exact writer asks for a fit
/// ([`PcurveWriteError::NeedsFit`]: an edge on a traced curve) written by the fitting writer
/// within `budget` ([`write_all_fitting`]: every fitted use proved with no raise, else the
/// exact writer's refusal stands). A seam split by the loops or lifted off a feature is
/// written exactly, as by [`turn_seam`] ([`lift_seam_fitting`] lifts one by fitting).
///
/// # Errors
///
/// As [`turn_seam`].
pub fn turn_seam_fitting(
    draft: &mut Draft,
    face: FaceId,
    room: &SeamRoom,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Turned, SeamError> {
    turn_seam_with(draft, face, room, *doc, Some((budget, stop)))
}

fn turn_seam_with(
    draft: &mut Draft,
    face: FaceId,
    room: &SeamRoom,
    doc: Document,
    fit: Option<(&mut Budget, &Stop)>,
) -> Result<Turned, SeamError> {
    let zone = doc.resolution().zone().mm();
    let read = read_draft(draft, face, zone)?;
    let spline = spline::closed(&read.surface);
    if let (Some(c), SeamRoom::Turn { by, .. }) = (&spline, room) {
        return spline::turn(draft, face, read, c, *by, doc);
    }
    if spline.is_none() {
        seam_frame(read.cut_surface(face)?, face)?;
    }
    let SeamRoom::Turn { by, .. } = *room else {
        return Ok(Turned {
            face,
            by: 0.0,
            was: read.surface.clone(),
            from: read.cut_surface(face)?.clone(),
            now: read.surface,
            edges: Vec::new(),
            vertices: Vec::new(),
            neighbours: Vec::new(),
            joins: Vec::new(),
            carried_whole: false,
            lifted: None,
            spline: None,
            slid: false,
        });
    };
    let frame = seam_frame(read.cut_surface(face)?, face)?;
    let now = turned_surface(read.cut_surface(face)?, &frame, by, face)?;
    let lay = layout(&read, &frame);
    let rot = Rotation::new(frame, by);
    let mut slid = false;
    let (edges, vertices, neighbours) = if lay.seams.is_empty() {
        (Vec::new(), Vec::new(), Vec::new())
    } else {
        match wrapping_moves(draft, &read, &frame, &lay, &rot, by, face, Rims::Closed) {
            Err(e @ SeamError::SeamShape { .. }) => {
                let edges = draft
                    .edges()
                    .map(|e| (e.id(), e.ends(), e.fins().any(|f| f.face != face)));
                if let Some(chain) = chain::split_seam(&read, &frame, &lay, edges) {
                    return turn_split(draft, face, &frame, &chain, now, &rot, by, doc, e);
                }
                slid = true;
                match wrapping_moves(draft, &read, &frame, &lay, &rot, by, face, Rims::Broken) {
                    Err(e @ SeamError::SeamShape { .. }) => {
                        return turn_lifted(
                            draft,
                            face,
                            &frame,
                            &lay,
                            (read, now),
                            &rot,
                            by,
                            doc,
                            e,
                            None,
                            true,
                        );
                    }
                    moves => moves?,
                }
            }
            moves => moves?,
        }
    };
    write_all_fitting(
        draft,
        doc,
        (face, now.clone()),
        &neighbours,
        &edges
            .iter()
            .map(|(id, _, after)| (*id, after.clone()))
            .collect::<Vec<_>>(),
        &vertices
            .iter()
            .map(|&(id, _, after)| (id, after))
            .collect::<Vec<_>>(),
        Proofs::Prove,
        fit,
    )?;
    Ok(Turned {
        face,
        by,
        from: read.cut_surface(face)?.clone(),
        was: read.surface,
        now,
        edges,
        vertices,
        neighbours,
        joins: Vec::new(),
        carried_whole: false,
        lifted: None,
        spline: None,
        slid,
    })
}

/// [`turn_seam`] for a seam the face's loops split ([`chain`]): the seam carried whole as
/// its first piece, the loops rebuilt, the records written as for a seam that is whole,
/// and the edges joined at the split seam's inner vertices. All or nothing: on a refusal
/// the draft is put back as it was.
#[allow(clippy::too_many_arguments)]
fn turn_split(
    draft: &mut Draft,
    face: FaceId,
    frame: &Frame,
    chain: &chain::Chain,
    now: Surface,
    rot: &Rotation,
    by: f64,
    doc: Document,
    refusal: SeamError,
) -> Result<Turned, SeamError> {
    let from = chain.read.cut_surface(face)?.clone();
    let (edges, vertices, neighbours) =
        moves(draft, &chain.read, frame, &chain.lay, rot, by, face)?;
    let rims: Vec<EdgeId> = chain
        .lay
        .rims
        .iter()
        .filter_map(|&i| chain.read.edges.get(i).map(|e| e.id))
        .collect();
    let rec = draft
        .face(face)
        .ok_or_else(|| SeamError::Absent {
            entity: face.into(),
        })?
        .record()
        .clone();
    let loops = chain::rebuilt_loops(
        &rec,
        chain,
        |id| draft.edge(id).map(super::view::Edge::ends),
        |id| {
            rims.contains(&id)
                || draft
                    .edge(id)
                    .is_some_and(|e| matches!(e.shape(), Some(EdgeShape::Collapsed)))
        },
    )
    .ok_or(refusal)?;
    let backup = draft.clone();
    chain::carry(draft, face, chain, loops);
    if let Err(e) = write_all(
        draft,
        doc,
        (face, now.clone()),
        &neighbours,
        &edges
            .iter()
            .map(|(id, _, after)| (*id, after.clone()))
            .collect::<Vec<_>>(),
        &vertices
            .iter()
            .map(|&(id, _, after)| (id, after))
            .collect::<Vec<_>>(),
    ) {
        *draft = backup;
        return Err(e);
    }
    let joins = chain::join_inner(draft, &chain.inner, doc);
    Ok(Turned {
        face,
        by,
        was: chain.read.surface.clone(),
        from,
        now,
        edges,
        vertices,
        neighbours,
        joins,
        carried_whole: true,
        slid: false,
        lifted: None,
        spline: None,
    })
}

/// [`turn_seam`] of a face whose seam ends on a feature, moved off it onto the rim's arc at
/// the turned place ([`lift`]; [`Region::Features`], as [`turn_seam`] moves it where its
/// rim's arcs cannot carry it), written by the fitting writer on `budget`
/// ([`write_all_fitting`]: a Boolean's fitted section, row `PF5460`), and the feature's
/// edges left apart at the vertex the seam left: the caller joins them (a Boolean joins the
/// vertex as it joins every merged point held by two edges). All or nothing.
///
/// # Errors
///
/// [`SeamError`], the draft unchanged: as [`turn_seam`]; a [`SeamRoom::Clear`] room or a
/// closed B-spline face (`ClosedBSpline`), and a seam that is not one to lift off a feature
/// (`SeamShape`), are refused.
pub fn lift_seam_fitting(
    draft: &mut Draft,
    face: FaceId,
    room: &SeamRoom,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Turned, SeamError> {
    let doc = *doc;
    let read = read_draft(draft, face, doc.resolution().zone().mm())?;
    if spline::closed(&read.surface).is_some() {
        return Err(SeamError::ClosedBSpline { face });
    }
    let frame = seam_frame(read.cut_surface(face)?, face)?;
    let SeamRoom::Turn { by, .. } = *room else {
        return Err(SeamError::NoGap { face });
    };
    let now = turned_surface(read.cut_surface(face)?, &frame, by, face)?;
    let lay = layout(&read, &frame);
    let refusal = match lay.seams.first().and_then(|&i| read.edges.get(i)) {
        Some(e) => SeamError::SeamShape { face, edge: e.id },
        None => SeamError::NotClosed { face },
    };
    let rot = Rotation::new(frame, by);
    turn_lifted(
        draft,
        face,
        &frame,
        &lay,
        (read, now),
        &rot,
        by,
        doc,
        refusal,
        Some((budget, stop)),
        false,
    )
}

/// [`turn_seam`] for a seam that ends on a feature ([`lift`]): the seam's end moved along
/// its ruling onto the rim's arc at the new place, where the arc is split, and the feature's
/// edges joined at the vertex the seam left where `join` is set. All or nothing, as
/// [`turn_split`]; written by the fitting writer where `fit` gives a budget
/// ([`write_all_fitting`]).
#[allow(clippy::too_many_arguments)]
fn turn_lifted(
    draft: &mut Draft,
    face: FaceId,
    frame: &Frame,
    lay: &Layout,
    (read, now): (FaceRead, Surface),
    rot: &Rotation,
    by: f64,
    doc: Document,
    refusal: SeamError,
    fit: Option<(&mut Budget, &Stop)>,
    join: bool,
) -> Result<Turned, SeamError> {
    let rec = draft
        .face(face)
        .ok_or_else(|| SeamError::Absent {
            entity: face.into(),
        })?
        .record()
        .clone();
    let edges = || {
        draft
            .edges()
            .map(|e| (e.id(), e.ends(), e.fins().any(|f| f.face != face)))
    };
    let Some(lift) = lift::off_feature(&rec, &read, frame, lay, face, edges) else {
        return Err(refusal);
    };
    let Some((onto, grown)) = lift.onto(&read, frame, rot) else {
        return Err(refusal);
    };
    let (edges, vertices, neighbours) = moves(draft, &grown, frame, &lift.lay, rot, by, face)?;
    // The seam's shape before the turn, for the turn back: `edges` holds it grown.
    let Some(input) = read.edges.get(lift.seam_index()).map(|e| e.shape.clone()) else {
        return Err(refusal);
    };
    let backup = draft.clone();
    let mut fit = fit;
    let write = |draft: &mut Draft, fit: Option<(&mut Budget, &Stop)>| {
        let Some(lifted) = lift.carry(draft, face, onto) else {
            return Err(refusal);
        };
        let shapes: Vec<_> = edges.iter().map(|(id, _, to)| (*id, to.clone())).collect();
        let points: Vec<_> = vertices.iter().map(|&(id, _, to)| (id, to)).collect();
        write_all_fitting(
            draft,
            doc,
            (face, now.clone()),
            &neighbours,
            &shapes,
            &points,
            Proofs::Prove,
            fit,
        )
        .map(|()| lifted)
    };
    let lifted = match write(draft, fit.as_mut().map(|(b, s)| (&mut **b, *s))) {
        Ok(l) => l,
        Err(e) => {
            *draft = backup;
            return Err(e);
        }
    };
    let joins = if join {
        chain::join_left(draft, lift.left, doc)
    } else {
        Vec::new()
    };
    Ok(Turned {
        face,
        by,
        from: read.cut_surface(face)?.clone(),
        was: read.surface,
        now,
        edges,
        vertices,
        neighbours,
        joins,
        carried_whole: false,
        slid: true,
        lifted: Some((lifted, input)),
        spline: None,
    })
}

type Moves = (
    Vec<(EdgeId, EdgeShape, EdgeShape)>,
    Vec<(VertexId, Point3, Point3)>,
    Vec<FaceId>,
);

/// The records a wrapping face's turn moves, checked: the seam edges turned, the rims
/// started at the turned vertices, the vertices turned, and the faces using a rim.
#[allow(clippy::too_many_arguments)]
fn wrapping_moves(
    draft: &Draft,
    read: &FaceRead,
    frame: &Frame,
    lay: &Layout,
    rot: &Rotation,
    by: f64,
    face: FaceId,
    rims: Rims,
) -> Result<Moves, SeamError> {
    carried(
        read,
        frame,
        lay,
        face,
        rims,
        draft
            .edges()
            .map(|e| (e.id(), e.ends(), e.fins().any(|f| f.face != face))),
    )?;
    moves(draft, read, frame, lay, rot, by, face)
}

/// The records of [`wrapping_moves`], for a layout already checked.
fn moves(
    draft: &Draft,
    read: &FaceRead,
    frame: &Frame,
    lay: &Layout,
    rot: &Rotation,
    by: f64,
    face: FaceId,
) -> Result<Moves, SeamError> {
    // The new seam must cross none of the face's other edges, wherever it stands about its
    // angle.
    let spread = cut_spread_of(read, frame, &lay.seams, face)?.most;
    for &i in &lay.rest {
        if let Some(e) = read.edges.get(i)
            && hull_of(read, frame, &[i], spread).holds(by)
        {
            return Err(SeamError::Crossing { face, edge: e.id });
        }
    }
    let shape_err = |edge| SeamError::SeamShape { face, edge };
    let affine = rot.affine();
    let mut edges = Vec::new();
    for e in lay.seams.iter().filter_map(|&i| read.edges.get(i)) {
        let EdgeShape::Curve { curve, interval } = &e.shape else {
            return Err(shape_err(e.id));
        };
        let (c, shift) = curve
            .transformed(&affine)
            .map_err(|cause| SeamError::Curve { edge: e.id, cause })?;
        let iv = shift.extent(*interval).ok_or_else(|| shape_err(e.id))?;
        edges.push((
            e.id,
            e.shape.clone(),
            EdgeShape::Curve {
                curve: c,
                interval: iv,
            },
        ));
    }
    let mut vertices = Vec::new();
    for &v in &lay.moved {
        let p = draft
            .vertex(v)
            .ok_or_else(|| SeamError::Absent { entity: v.into() })?
            .record()
            .point;
        vertices.push((v, p, rot.point(p)));
    }
    let mut neighbours: Vec<FaceId> = Vec::new();
    for e in lay.rims.iter().filter_map(|&i| read.edges.get(i)) {
        let EdgeShape::Curve { curve, interval } = &e.shape else {
            return Err(shape_err(e.id));
        };
        let landed = |v: VertexId, t: f64| {
            vertices
                .iter()
                .find(|(w, _, _)| *w == v)
                .is_some_and(|&(_, _, to)| (curve.point(t) - to).length() <= e.reach)
        };
        if let Curve::Nurbs(n) = curve {
            // Row `PF4669`: a rim the Boolean kept as a NURBS curve on its circle about the
            // axis, as the pin's merge copies an edge's curve.
            let moved = nurbs_rim_moved(read, frame, lay, e, n, *interval, &vertices, &affine)
                .ok_or_else(|| shape_err(e.id))?;
            edges.push((e.id, e.shape.clone(), moved));
            if let Some(v) = draft.edge(e.id) {
                for f in v.fins() {
                    if f.face != face && !neighbours.contains(&f.face) {
                        neighbours.push(f.face);
                    }
                }
            }
            continue;
        }
        let (lo, hi) = (interval.min(), interval.max());
        let (at, t, iv) = if e.ends[0] == e.ends[1] {
            // The circle runs with or against the axis: try both shifts, keep the one that
            // lands on the turned vertex.
            let Some(&(_, _, to)) = vertices.iter().find(|(v, _, _)| *v == e.ends[0]) else {
                return Err(shape_err(e.id));
            };
            let step = TAU * by;
            let lands = |d: f64| (curve.point(lo + d) - to).length();
            let d = if lands(step) <= lands(-step) {
                step
            } else {
                -step
            };
            (e.ends[0], lo + d, Extent1d::new(lo + d, hi + d))
        } else {
            // An arc of a broken rim: its end at the moved vertex slides.
            let (other, v) = partner(read, frame, lay, e).ok_or_else(|| shape_err(e.id))?;
            let (d, first) = slide(e, other, v, frame, by).ok_or_else(|| shape_err(e.id))?;
            if first {
                (v, lo + d, Extent1d::new(lo + d, hi))
            } else {
                (v, hi + d, Extent1d::new(lo, hi + d))
            }
        };
        if !landed(at, t) {
            return Err(shape_err(e.id));
        }
        let iv = iv.ok_or_else(|| shape_err(e.id))?;
        edges.push((
            e.id,
            e.shape.clone(),
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: iv,
            },
        ));
        if let Some(v) = draft.edge(e.id) {
            for f in v.fins() {
                if f.face != face && !neighbours.contains(&f.face) {
                    neighbours.push(f.face);
                }
            }
        }
    }
    Ok((edges, vertices, neighbours))
}

/// The work a NURBS rim's inversion of the seam's new end may take ([`nurbs_rim_moved`]):
/// the bound the closed B-spline's rim joins take (`spline::JOIN_FIT_WORK`).
const RIM_INVERT_WORK: u64 = 1_000_000;

/// The parameter of `curve` over `over` at `p`: the foot of `p` inside `over` within `reach`
/// of it, and more than `reach` from either end. `None` where `p` is off the curve, at or
/// past an end, or the search runs out of its work ([`RIM_INVERT_WORK`]).
fn nurbs_at(curve: &Curve, over: Extent1d, p: Point3, reach: f64) -> Option<f64> {
    let (mut budget, stop) = (Budget::new(RIM_INVERT_WORK), Stop::new());
    let inv = curve
        .invert_within(p, Some(&over), &mut budget, &stop)
        .ok()?;
    let scx_num::invert::Inversion::Inside(foot) = inv else {
        return None;
    };
    let inside = foot.distance <= reach
        && (curve.point(over.min()) - p).length() > reach
        && (curve.point(over.max()) - p).length() > reach;
    inside.then_some(foot.at)
}

/// A rim of `lay` that is a NURBS curve `n` over `interval` on its circle about the axis,
/// moved with the seam (row `PF4669`), as the pin's `turn_seam` leaves it: its
/// `complete_merged_face_seam` splits the rim where the turned seam meets it, and
/// `delete_topological_vertex_joining` joins the two pieces at the vertex the seam left.
/// - A closed rim (both ends at the seam's vertex) is turned rigidly about the axis with the
///   vertex: a circle about the axis turned about it is the same point set, started at the
///   turned vertex (the split and the join, done at once).
/// - An arc of a broken rim, its end at the moved vertex `v` between it and its [`partner`],
///   is cut back to the turned vertex where that lies on it, or run on along the partner's
///   piece from `v` to it ([`NurbsCurve::joined`](scx_nurbs::NurbsCurve::joined), the joint a
///   knot of full multiplicity). The turned vertex must lie on one of the two, inside it by
///   more than the reach from either end.
///
/// The moved edge's shape, its interval the new curve's domain; `None` where the rim is
/// neither, the turned vertex lies on neither arc, or a cut or join refuses.
#[allow(clippy::too_many_arguments)]
fn nurbs_rim_moved(
    read: &FaceRead,
    frame: &Frame,
    lay: &Layout,
    e: &FaceEdge,
    n: &scx_nurbs::NurbsCurve<3>,
    interval: Extent1d,
    vertices: &[(VertexId, Point3, Point3)],
    affine: &Affine,
) -> Option<EdgeShape> {
    let to = |v: VertexId| {
        vertices
            .iter()
            .find(|(w, _, _)| *w == v)
            .map(|&(_, _, to)| to)
    };
    if e.ends[0] == e.ends[1] {
        let to = to(e.ends[0])?;
        let (c, shift) = Curve::Nurbs(n.clone().into()).transformed(affine).ok()?;
        let iv = shift.extent(interval)?;
        return ((c.point(iv.min()) - to).length() <= e.reach).then_some(EdgeShape::Curve {
            curve: c,
            interval: iv,
        });
    }
    let (other, v) = partner(read, frame, lay, e)?;
    let p = to(v)?;
    let EdgeShape::Curve {
        curve: Curve::Nurbs(m),
        interval: over,
    } = &other.shape
    else {
        return None;
    };
    let reach = e.reach.max(other.reach);
    let own = n.trimmed(interval).ok()?;
    let theirs = m.trimmed(*over).ok()?;
    // `own` and `theirs` run as a chain far -> v -> far: `own` ending at `v`, `theirs`
    // leaving it.
    let own_ends_at_v = e.ends[1] == v;
    let theirs_leaves_v = other.ends[0] == v;
    let chain_own = if own_ends_at_v { own } else { own.reversed() };
    let chain_theirs = if theirs_leaves_v {
        theirs
    } else {
        theirs.reversed()
    };
    let on = |c: &scx_nurbs::NurbsCurve<3>| {
        nurbs_at(&Curve::Nurbs(c.clone().into()), c.domain(), p, reach)
    };
    let chain_new = if let Some(t) = on(&chain_own) {
        // The turned vertex lies on this arc: cut back to it.
        chain_own.split(t).ok()?.0
    } else {
        // On the partner: run on along its piece from `v` to it.
        let t = on(&chain_theirs)?;
        let piece = chain_theirs.split(t).ok()?.0;
        chain_own.joined(&piece, reach).ok()?
    };
    let new = if own_ends_at_v {
        chain_new
    } else {
        chain_new.reversed()
    };
    let iv = new.domain();
    let curve = Curve::Nurbs(new.into());
    let landed = if own_ends_at_v { iv.max() } else { iv.min() };
    ((curve.point(landed) - p).length() <= reach).then_some(EdgeShape::Curve {
        curve,
        interval: iv,
    })
}

/// Why [`turn_back`] keeps a face's turned seam, decided before anything is written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Kept {
    /// The face's split seam was carried whole past its loops ([`Turned::carried_whole`]), and
    /// the face no longer has it on both sides.
    CarriedWhole,
    /// Where the face's edges cross the input seam is not decided ([`SeamError::Undecided`]).
    Undecided {
        /// The edge, where one is to blame.
        edge: Option<EdgeId>,
    },
    /// The face is gone, or no longer holds the surface the turn gave it.
    Replaced,
    /// An edge or vertex the turn moved has changed since.
    Moved,
    /// A face that did not wrap about its axis wraps now: it has a seam edge the turn did
    /// not make.
    Wraps,
    /// The input seam would cross this edge of the face now.
    Crossing {
        /// The edge.
        edge: EdgeId,
    },
    /// The input seam would not clear the face's pieces on its axis.
    OnAxis,
    /// A seam end moved off a feature ([`Turned::lifted`]) cannot be carried back.
    Lift(LiftGone),
}

/// What [`turn_back`] did: the faces turned back, and those that keep the turned seam, each
/// with why.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TurnedBack {
    /// The faces turned back, in the order given.
    pub back: Vec<FaceId>,
    /// The turned faces that keep the turned seam, in the order given. A face the turn left
    /// where it was ([`SeamRoom::Clear`]) is in neither list.
    pub kept: Vec<(FaceId, Kept)>,
}

/// How one face is turned back, decided from the draft alone.
enum Plan {
    /// A face whose seam ends were not lifted: its records as they were.
    Plain,
    /// A face whose seam end is carried back off the rim's arc first.
    Lifted(lift::Back),
    /// A closed B-spline face whose seam was moved in the parameter ([`spline`]).
    Spline,
    /// A face whose split seam was carried whole: the input ruling put back across the
    /// holes it crosses ([`across`]).
    Across(across::Across),
}

/// Whether the face of `record` has the edge `id` on both its sides, as it has a seam.
fn twice(record: &FaceRecord, id: EdgeId) -> bool {
    let uses = record.loops.iter().flat_map(|l| &l.uses);
    uses.filter(|u| u.edge == id).count() == 2
}

/// The put-back of `t`'s seam across the face's holes ([`across`]): its pieces the moved edges
/// the face uses twice. `None` where nothing crosses it.
///
/// # Errors
///
/// [`Kept::Undecided`] where a crossing is not decided, or only by a reading that owes a proof: the
/// face then keeps the turned seam, which the turn put clear of its edges.
fn across_of(draft: &Draft, t: &Turned, res: Resolution) -> Result<Option<across::Across>, Kept> {
    let f = draft.face(t.face).ok_or(Kept::Replaced)?;
    let skip: Vec<EdgeId> = t.edges.iter().map(|(id, _, _)| *id).collect();
    let seams: Vec<(EdgeId, EdgeShape)> = t
        .edges
        .iter()
        .filter(|(id, _, _)| twice(f.record(), *id))
        .map(|(id, before, _)| (*id, before.clone()))
        .collect();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let first = seams.first().map(|(e, _)| *e);
    let Some(seams) = across::turned_edges(draft, (t.face, &t.from), &seams, res) else {
        return Err(Kept::Undecided { edge: first });
    };
    let of = (t.face, Some(&t.from));
    let speeds = &mut SeamSpeeds::default();
    match across::plan(
        draft,
        of,
        (&seams, speeds),
        None,
        &skip,
        res,
        (&mut budget, &stop, false),
    ) {
        Ok((plan, owed)) if owed.is_empty() => Ok(plan),
        Err(SeamError::Undecided { edge, .. }) => Err(Kept::Undecided { edge: Some(edge) }),
        Ok(_) | Err(_) => Err(Kept::Undecided { edge: first }),
    }
}

/// Whether `t`'s face can be turned back now, and how (see [`turn_back`]); `past` where a hole that
/// only touches the seam is to stay a loop of its own ([`turn_back_past`]).
fn plan_back(
    draft: &Draft,
    t: &Turned,
    past: bool,
    res: Resolution,
) -> Result<Result<Plan, Kept>, SeamError> {
    let zone = res.zone().mm();
    let Some(f) = draft.face(t.face) else {
        return Ok(Err(Kept::Replaced));
    };
    if *f.surface() != t.now {
        return Ok(Err(Kept::Replaced));
    }
    let untouched = t
        .edges
        .iter()
        .all(|(id, _, after)| draft.edge(*id).and_then(super::view::Edge::shape) == Some(after))
        && t.vertices
            .iter()
            .all(|&(id, _, after)| draft.vertex(id).is_some_and(|v| v.record().point == after));
    if !untouched {
        return Ok(Err(Kept::Moved));
    }
    if t.carried_whole {
        // (a seam the face no longer has on both sides has no place to go back to)
        let whole = t.edges.iter().all(|(e, ..)| twice(f.record(), *e));
        return Ok(across_of(draft, t, res).and_then(|p| match p {
            Some(a) if past && a.touches_only() => Ok(Plan::Plain),
            Some(a) => Ok(Plan::Across(a)),
            None if whole => Ok(Plan::Plain),
            None => Err(Kept::CarriedWhole),
        }));
    }
    if let Some(back) = &t.spline {
        // A lifted end is read first: the join at the vertex it left moves the loop's uses.
        if let Some((l, _)) = &t.lifted
            && let Err(gone) = lift::plan_back(draft, t.face, l)
        {
            return Ok(Err(Kept::Lift(gone)));
        }
        return Ok(spline::plan_back(draft, t.face, back).map(|()| Plan::Spline));
    }
    let read = read_draft(draft, t.face, zone)?;
    // The face holds the surface the turn gave it, which starts at the turned seam.
    let frame = seam_frame(&t.now, t.face)?;
    let lay = layout(&read, &frame);
    if t.edges.is_empty() {
        if !lay.seams.is_empty() {
            return Ok(Err(Kept::Wraps));
        }
    } else {
        let input = (-t.by).rem_euclid(1.0);
        // The seams the turn moved stand about the input angle as about the turned one.
        let moved: Vec<usize> = lay
            .seams
            .iter()
            .copied()
            .filter(|&i| {
                (read.edges.get(i)).is_some_and(|e| t.edges.iter().any(|(id, ..)| *id == e.id))
            })
            .collect();
        let Ok(Spread { most: spread, .. }) = cut_spread_of(&read, &frame, &moved, t.face) else {
            return Ok(Err(Kept::Moved));
        };
        // A lifted seam's input ruling ends on the features at the vertex it left.
        let rest: Vec<usize> = lay
            .rest
            .iter()
            .copied()
            .filter(|&i| {
                t.lifted.as_ref().is_none_or(|(l, _)| {
                    read.edges
                        .get(i)
                        .is_none_or(|e| !e.ends.contains(&l.left()))
                })
            })
            .collect();
        if let Some(e) = rest
            .iter()
            .find(|&&i| hull_of(&read, &frame, &[i], spread).holds(input))
            .and_then(|&i| read.edges.get(i))
        {
            // A hole the round left across the input ruling: cut it there, as the pin does.
            if t.lifted.is_none() {
                match across_of(draft, t, res) {
                    Ok(Some(a)) if past && a.touches_only() => return Ok(Ok(Plan::Plain)),
                    Ok(Some(a)) => return Ok(Ok(Plan::Across(a))),
                    Ok(None) => {}
                    Err(kept) => return Ok(Err(kept)),
                }
            }
            return Ok(Err(Kept::Crossing { edge: e.id }));
        }
        // The seam back at its input place must clear the pieces on the axis too.
        let tolerance = |v: VertexId| {
            draft.vertex(v).map(|v| {
                (
                    v.point(),
                    v.accuracy().map_or(zone, |a| a.acc.length().mm().max(zone)),
                )
            })
        };
        if !axis_clear(
            &read,
            &frame,
            &hull_of(&read, &frame, &rest, spread),
            (input, spread),
            tolerance,
        ) {
            return Ok(Err(Kept::OnAxis));
        }
    }
    Ok(match &t.lifted {
        Some((l, _)) => lift::plan_back(draft, t.face, l)
            .map(Plan::Lifted)
            .map_err(Kept::Lift),
        None => Ok(Plan::Plain),
    })
}

/// Turns each face of `turned` back to its input seam, where it can be, deciding each face
/// from the draft before writing anything ([`Kept`] says why a face keeps the turned seam):
/// the face still holds the surface the turn gave it, and, for a face that wrapped, its
/// moved edges and vertices are as the turn left them and its input seam crosses none of
/// its other edges now. A face that does not wrap has no seam edge in scx, so nothing blocks
/// its turn back. On an untouched face the turn back restores every record bit for bit (the
/// exact writer writes the same pcurves again), so a turn and its turn back leave no change.
/// A cylinder whose split seam was carried whole ([`Turned::carried_whole`]) gets its input
/// ruling back across the holes it crosses, cut there again and each hole's loop merged into
/// the seam's loop ([`across`]: the pin's `turn_seam` back, decided from certified crossings
/// before anything is written), or back whole where none crosses it any more. A seam whose end moved off a feature ([`Turned::lifted`]) is carried back to the
/// vertex it left and the rim's arc joined again where it landed, as the pin's `seams_back`
/// turns every seam back to its input ruling and joins at the turned seam's ends; the
/// features at the vertex it left do not block it, and a face where that vertex is gone, or
/// the landed vertex holds other edges, keeps the turned seam ([`Kept::Lift`]).
///
/// # Errors
///
/// [`SeamError::Pcurves`] where the exact writer refuses the face again (the operation gave
/// it an edge with no exact pcurve on the input surface), and [`SeamError::Join`] where the
/// rim's arc a lifted seam end is carried back from does not join again; faces turned back
/// before it stay turned back, the refused one is unchanged.
pub fn turn_back(
    draft: &mut Draft,
    turned: &[Turned],
    doc: &Document,
) -> Result<TurnedBack, SeamError> {
    turn_back_past(draft, turned, &BTreeSet::new(), doc)
}

/// [`turn_back`], a hole that only touches the input seam of a face in `past` left a loop of its own,
/// the seam running past it whole, where [`turn_back`] joins the two at the touch.
///
/// # Errors
///
/// As [`turn_back`].
pub fn turn_back_past(
    draft: &mut Draft,
    turned: &[Turned],
    past: &BTreeSet<FaceId>,
    doc: &Document,
) -> Result<TurnedBack, SeamError> {
    let mut out = TurnedBack::default();
    for t in turned {
        if t.by == 0.0 {
            continue;
        }
        let plan = match plan_back(draft, t, past.contains(&t.face), doc.resolution())? {
            Ok(plan) => plan,
            Err(kept) => {
                out.kept.push((t.face, kept));
                continue;
            }
        };
        let shapes: Vec<_> = t
            .edges
            .iter()
            .map(|(id, before, _)| match &t.lifted {
                Some((l, input)) if *id == l.seam() => (*id, input.clone()),
                _ => (*id, before.clone()),
            })
            .collect();
        let points: Vec<_> = t
            .vertices
            .iter()
            .map(|&(id, before, _)| (id, before))
            .collect();
        let write = |draft: &mut Draft| {
            write_all(
                draft,
                *doc,
                (t.face, t.was.clone()),
                &t.neighbours,
                &shapes,
                &points,
            )
        };
        match plan {
            Plan::Spline => {
                if let Some(back) = &t.spline {
                    // the face is left unchanged on a refusal
                    let before = draft.clone();
                    let done = spline::write_back(draft, t, back, *doc).and_then(|()| {
                        // A lifted end goes back to the vertex it left, read from the
                        // records as they were, and the rim's arc is joined again.
                        let Some((l, _)) = &t.lifted else {
                            return Ok(());
                        };
                        let joint = lift::plan_back(draft, t.face, l)
                            .map_err(|_| SeamError::SeamShape {
                                face: t.face,
                                edge: l.seam(),
                            })?
                            .carry(draft, t.face);
                        joint
                            .join_running_on(draft, *doc)
                            .map(|_| ())
                            .map_err(|cause| SeamError::Join {
                                face: t.face,
                                cause,
                            })
                    });
                    if let Err(e) = done {
                        *draft = before;
                        return Err(e);
                    }
                }
            }
            Plan::Plain => write(draft)?,
            Plan::Across(across) => {
                // Written on a copy, kept once the exact writer takes every face.
                let mut next = draft.clone();
                let turned = next.face(t.face).map(|f| f.record().clone());
                next.edit_face(t.face, |r| r.surface = t.was.clone());
                for (id, shape) in &shapes {
                    if let Some(g) = next.edge_mut(*id) {
                        g.shape = shape.clone();
                    }
                }
                for &(id, p) in &points {
                    if let Some(v) = next.vertex_mut(id) {
                        v.point = p;
                    }
                }
                let left = across::write(&mut next, t.face, &across, &mut |_, _| Ok(()))?;
                for &f in core::iter::once(&t.face).chain(&t.neighbours) {
                    next.write_pcurves(f, doc)
                        .map_err(|cause| SeamError::Pcurves { face: f, cause })?;
                }
                if let Some(turned) = &turned {
                    made::carry(&mut next, t.face, turned);
                }
                chain::join_inner(&mut next, &left, *doc);
                *draft = next;
            }
            Plan::Lifted(back) => {
                // the face is left unchanged on a refusal
                let before = draft.clone();
                let joint = back.carry(draft, t.face);
                let done = write(draft).and_then(|()| {
                    joint.join(draft, *doc).map_err(|cause| SeamError::Join {
                        face: t.face,
                        cause,
                    })
                });
                if let Err(e) = done {
                    *draft = before;
                    return Err(e);
                }
            }
        }
        out.back.push(t.face);
    }
    Ok(out)
}

/// What [`cut_across_holes`] did.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SeamCut {
    /// Whether the seam was cut; else nothing crosses it, and the draft is unchanged.
    pub cut: bool,
    /// What the reading owes, cut or not, each once.
    pub owed: Vec<Owed>,
}

/// A closed face's own seam that runs through holes of the face, cut across them where it
/// crosses each (rows `PF2138`, `PF7087`; the pin's `seams_back` cuts a turned seam the same
/// way). A blend whose band runs across a support's seam leaves the face its seam and the
/// band's rail a hole the seam passes through: a face whose own edges cross. Every piece of
/// the seam is cut there (a cylinder's, cone's or sphere's, each of a torus's two, or a closed
/// spline's or revolution's planar one, whole or split by other features): the crossed edges
/// split, the seam's stretches inside the holes dropped, each hole's loop merged into the
/// seam's loop. The crossings are decided before anything is written ([`across`]). A split
/// keeps each use's pcurve as the restriction of the one it had, so the faces across the
/// holes keep theirs; the face's own are written again on its surface, exactly or, where an edge
/// has no exact pcurve there (a rail on a net, PF6147), by a fit proved with no raise. A stretch whose two ends
/// both lie on two loops of the face cannot be kept on one face and is left out, and an edge the
/// seam ended on there is whole again. Not cut, the draft unchanged, where the face has no seam or
/// nothing crosses it.
///
/// # Errors
///
/// [`SeamError::Undecided`] where a crossing is not decided or the cut would part the face,
/// those of [`across`]'s writer, and [`SeamError::Pcurves`] where the face's pcurves are
/// refused again; the draft is then unchanged.
pub fn cut_across_holes(
    draft: &mut Draft,
    face: FaceId,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SeamCut, SeamError> {
    cut_across_holes_with(draft, face, doc, budget, stop, &mut SeamSpeeds::default())
}

/// [`cut_across_holes`] sharing proved wall speeds between faces.
///
/// # Errors
///
/// As [`cut_across_holes`].
pub fn cut_across_holes_with(
    draft: &mut Draft,
    face: FaceId,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
    speeds: &mut SeamSpeeds,
) -> Result<SeamCut, SeamError> {
    cut_across_holes_cached(draft, face, doc, budget, stop, speeds, None)
}

/// [`cut_across_holes_with`] also retaining proved cylinder strips in the
/// caller's scratch. No crossing or decision is reused.
///
/// # Errors
///
/// As [`cut_across_holes`].
pub fn cut_across_holes_cached(
    draft: &mut Draft,
    face: FaceId,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
    speeds: &mut SeamSpeeds,
    scratch: Option<&mut crate::op::Scratch>,
) -> Result<SeamCut, SeamError> {
    // perf: the reading of the seams, the plan's walks and the first writing of the draft are not paid
    // for ([`cut_across_holes_paid`])
    let read =
        |draft: &Draft, _: &mut Budget| seam_edges(draft, face, doc.resolution().zone().mm());
    cut_holes(
        draft,
        face,
        *doc,
        (budget, stop, false),
        (speeds, scratch),
        read,
    )
}

/// [`cut_across_holes`] for a caller that pays for the whole of it: also for the reading of the face's
/// seams ([`seam_edges_paid`], which does not read every wall), each use read against each piece of
/// them, the face's uses and the draft's edges, whose table is copied to be written.
///
/// # Errors
///
/// As [`cut_across_holes`], and [`SeamError::Unread`] where the budget does not reach or the caller
/// asked to stop.
pub fn cut_across_holes_paid(
    draft: &mut Draft,
    face: FaceId,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SeamCut, SeamError> {
    let read = |draft: &Draft, budget: &mut Budget| paid_seams(draft, face, *doc, budget, stop);
    cut_holes(
        draft,
        face,
        *doc,
        (budget, stop, true),
        (&mut SeamSpeeds::default(), None),
        read,
    )
}

/// The seams of `face` for [`cut_across_holes_paid`] and [`crossed_by_holes`]: the face's uses and the
/// draft's edges are paid for, then each step of the reading before it is done.
fn paid_seams(
    draft: &Draft,
    face: FaceId,
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<SeamEdge>, SeamError> {
    let mut pay = |n: u64| pay_cut(face, n, budget, stop);
    let uses = paid_uses(draft, face, &mut pay)?;
    pay((uses + draft.edge_slots()) as u64)?;
    seam_edges_paid(draft, face, doc.resolution().zone().mm(), &mut pay)?
}

/// How many uses the loops of `face` have, its loops paid for.
fn paid_uses(
    draft: &Draft,
    face: FaceId,
    pay: &mut dyn FnMut(u64) -> Result<(), SeamError>,
) -> Result<usize, SeamError> {
    let loops = draft.face(face).map(|f| f.record().loops.as_slice());
    let loops = loops.unwrap_or_default();
    pay(loops.len() as u64)?;
    Ok(loops.iter().map(|l| l.uses.len()).sum())
}

/// The refusal of `face`'s pcurves for `cause`; [`SeamError::Unread`] where that is the stop, or the
/// spent `budget`: neither says anything of the face.
fn unwritten(face: FaceId, cause: PcurveWriteError, budget: &Budget) -> SeamError {
    match cause.kind() {
        ErrorKind::Cancelled => SeamError::Unread {
            face,
            stopped: true,
        },
        ErrorKind::Exhausted if budget.remaining() == 0 => SeamError::Unread {
            face,
            stopped: false,
        },
        _ => SeamError::Pcurves { face, cause },
    }
}

/// `n` units for the cut of `face`'s seam, the stop asked first.
fn pay_cut(face: FaceId, n: u64, budget: &mut Budget, stop: &Stop) -> Result<(), SeamError> {
    #[cfg(test)]
    across::tick(stop);
    let unread = |stopped| SeamError::Unread { face, stopped };
    stop.check().map_err(|_| unread(true))?;
    budget.charge(n).map_err(|_| unread(false))
}

/// [`cut_across_holes`], the face's seams read by `read`; its walks and first writing are paid for where
/// `pays`.
fn cut_holes(
    draft: &mut Draft,
    face: FaceId,
    doc: Document,
    (budget, stop, pays): (&mut Budget, &Stop, bool),
    (speeds, scratch): (&mut SeamSpeeds, Option<&mut crate::op::Scratch>),
    read: impl FnOnce(&Draft, &mut Budget) -> Result<Vec<SeamEdge>, SeamError>,
) -> Result<SeamCut, SeamError> {
    let (a, owed) = read_across(
        draft,
        face,
        doc,
        (&mut *budget, stop, pays),
        (speeds, scratch),
        read,
    )?;
    let Some(a) = a else {
        return Ok(SeamCut { cut: false, owed });
    };
    let mut next = draft.clone();
    let left = across::write(&mut next, face, &a, &mut |n, again| {
        // the stop is asked either way
        let n = if pays || again { n as u64 } else { 0 };
        pay_cut(face, n, budget, stop)
    })?;
    // perf: a fit of each edge the cut face's surface has no exact pcurve of (a rail on a net)
    write_one_fitting(
        &mut next,
        face,
        doc,
        Proofs::Prove,
        Some((&mut *budget, stop)),
    )
    .map_err(|cause| unwritten(face, cause, budget))?;
    chain::join_inner(&mut next, &left, doc);
    *draft = next;
    Ok(SeamCut { cut: true, owed })
}

/// Whether [`cut_across_holes_paid`] would cut the seam of `face`, and what the reading owes. The draft
/// is only read, and paid for as that cut's reading is.
///
/// # Errors
///
/// [`SeamError::Undecided`] where a crossing is not decided or the cut would part the face, those of
/// the reading, and [`SeamError::Unread`] where the budget does not reach or the caller asked to stop.
pub fn crossed_by_holes(
    draft: &Draft,
    face: FaceId,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(bool, Vec<Owed>), SeamError> {
    let read = |draft: &Draft, budget: &mut Budget| paid_seams(draft, face, *doc, budget, stop);
    let (a, owed) = read_across(
        draft,
        face,
        *doc,
        (budget, stop, true),
        (&mut SeamSpeeds::default(), None),
        read,
    )?;
    Ok((a.is_some(), owed))
}

/// The crossings [`cut_across_holes`] cuts at, the face's seams read by `read` and the walks paid for
/// where `pays`; `None` where there are none.
fn read_across(
    draft: &Draft,
    face: FaceId,
    doc: Document,
    (budget, stop, pays): (&mut Budget, &Stop, bool),
    (speeds, scratch): (&mut SeamSpeeds, Option<&mut crate::op::Scratch>),
    read: impl FnOnce(&Draft, &mut Budget) -> Result<Vec<SeamEdge>, SeamError>,
) -> Result<(Option<across::Across>, Vec<Owed>), SeamError> {
    let Some(f) = draft.face(face) else {
        return Ok((None, Vec::new()));
    };
    let domain = f.surface().domain();
    if domain.u.period().is_none() && domain.v.period().is_none() {
        return Ok((None, Vec::new()));
    }
    let seams = read(draft, budget)?;
    if seams.is_empty() {
        return Ok((None, Vec::new()));
    }
    across::plan(
        draft,
        (face, None),
        (&seams, speeds),
        scratch,
        &[],
        doc.resolution(),
        (budget, stop, pays),
    )
}

impl crate::Located for SeamError {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Absent { entity } => entity.loci(),
            Self::Pending { edge } | Self::Curve { edge, .. } => edge.loci(),
            Self::NotClosed { face }
            | Self::ClosedBSpline { face }
            | Self::NoAxis { face }
            | Self::NoGap { face }
            | Self::PoleInBand { face }
            | Self::ApexInRegion { face }
            | Self::Surface { face, .. }
            | Self::Spline { face, .. }
            | Self::Unread { face, .. } => face.loci(),
            Self::Crossing { face, edge }
            | Self::SeamShape { face, edge }
            | Self::CutShape { face, edge } => [face.loci(), edge.loci()].concat(),
            Self::Undecided { face, seam, edge } => {
                [face.loci(), seam.loci(), edge.loci()].concat()
            }
            Self::OffRuling { face, vertex } => [face.loci(), vertex.loci()].concat(),
            Self::Pcurves { face, cause } => [face.loci(), cause.loci()].concat(),
            Self::Join { face, cause } => [face.loci(), cause.loci()].concat(),
            Self::Split { face, cause } => [face.loci(), cause.loci()].concat(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::{Circle, Ellipse, Hyperbola, Line, Parabola};
    use scx_num::frame::Sense;

    fn frame() -> Frame {
        Frame::WORLD
    }

    fn circle(r: f64, z: f64) -> Curve {
        let f = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        Circle::new(f, Length::from_mm(r), Sense::Forward)
            .unwrap()
            .into()
    }

    fn arc(h: &mut Hull, r: f64, from: f64, to: f64) {
        h.add_curve(
            &frame(),
            &circle(r, 0.0),
            Extent1d::new(from.to_radians(), to.to_radians()).unwrap(),
            1e-6,
        );
    }

    /// A meridian through the pole: the seam half a turn away is clear of it only within the
    /// pole's vertex's tolerance (`SE1b`). A body's own tolerance is at least the zone, so only
    /// this reaches the refusal.
    #[test]
    fn a_seam_clears_a_piece_on_the_axis_only_within_the_vertex_tolerance() {
        let sphere = Sphere::new(frame(), Length::from_mm(2.0), Sense::Forward).unwrap();
        let upright = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
        let meridian: Curve = Circle::new(upright, Length::from_mm(2.0), Sense::Forward)
            .unwrap()
            .into();
        let interval = Extent1d::new(0.0, FRAC_PI_2).unwrap();
        let read = FaceRead {
            cut: Cut::AtStart,
            surface: sphere.into(),
            edges: vec![FaceEdge {
                id: EdgeId::from_raw(0),
                shape: EdgeShape::Curve {
                    curve: meridian.clone(),
                    interval,
                },
                ends: [VertexId::from_raw(0), VertexId::from_raw(1)],
                reach: 1e-6,
                uses: 1,
            }],
        };
        let hull = hull_of(&read, &frame(), &[0], 0.0);
        assert!(hull.touches_axis() && !hull.is_whole());
        let clear = |tol: f64| {
            axis_clear(&read, &frame(), &hull, (0.5, 0.0), |v| {
                let t = if v == VertexId::from_raw(0) {
                    interval.min()
                } else {
                    interval.max()
                };
                Some((meridian.point(t), tol))
            })
        };
        assert!(clear(1e-5));
        assert!(!clear(0.0));
    }

    /// A refusal of a cut with no one angle is reported on its way to a caller that leaves the
    /// seam in place; any other refusal, and a turn made, is not.
    #[test]
    fn a_seam_left_for_its_shape_is_traced() {
        struct Seen(std::sync::Mutex<Vec<Event>>);
        impl Trace for Seen {
            fn event(&self, event: Event) {
                self.0.lock().unwrap().push(event);
            }
        }
        let (face, edge) = (FaceId::from_raw(3), EdgeId::from_raw(7));
        let seen = Seen(std::sync::Mutex::default());
        let left = SeamError::CutShape { face, edge };
        assert_eq!(or_left::<()>(Err(left.clone()), &seen), Err(left));
        let crossed = SeamError::Crossing { face, edge };
        assert_eq!(or_left::<()>(Err(crossed.clone()), &seen), Err(crossed));
        assert_eq!(or_left(Ok(1), &seen), Ok(1));
        let seen = seen.0.into_inner().unwrap();
        assert_eq!(seen, [Event::SeamLeft { face, edge }]);
    }

    /// A circle's arc is on the half-plane only where its highest point over the interval is
    /// proved there, however large the angles: over this one ulp the sine at the ends is
    /// -0.194 and 0.721 with both cosines positive, so the arc passes `cos t = 1`, where it
    /// stands 1.01e-5 off a half-plane it is asked to keep within 1e-5 of.
    #[test]
    fn an_arc_past_its_highest_point_at_a_large_angle_is_off_the_half_plane() {
        let y = 1.01e-5_f64;
        let x = Vec3::new((1.0 - y * y).sqrt(), y, 0.0);
        let own = Frame::from_axes(Point3::ORIGIN, x, x.cross(Vec3::Z)).unwrap();
        assert!((own.y().as_vec() - Vec3::Z).length() < 1e-15, "{own:?}");
        let c = Circle::new(own, Length::from_mm(1.0), Sense::Forward).unwrap();
        let (from, to) = (4_999_999_999_999_562.0, 4_999_999_999_999_563.0);
        let ((s0, c0), (s1, c1)) = (fmath::sin_cos(from), fmath::sin_cos(to));
        assert!(s0 < 0.0 && s1 > 0.0 && c0 > 0.0 && c1 > 0.0);
        let over = Extent1d::new(from, to).unwrap();
        assert_eq!(spread_on(&c.into(), over, &frame(), 1e-5), None);
    }

    /// A wall of radius 1 about z, `surface`'s, cut open along the line `line` over `over`
    /// (recorded within 3e-5), and an arc on it 1 up the axis from the angle of `from` on
    /// (recorded within 1e-6).
    fn far_ruling(surface: Frame, line: Line, over: Extent1d, from: f64) -> FaceRead {
        let up = Frame::from_axes(
            surface.origin() + surface.z().as_vec(),
            surface.x().as_vec(),
            surface.z().as_vec(),
        )
        .unwrap();
        let arc = Circle::new(up, Length::from_mm(1.0), Sense::Forward).unwrap();
        let edge = |id, curve, interval, reach, uses| FaceEdge {
            id: EdgeId::from_raw(id),
            shape: EdgeShape::Curve { curve, interval },
            ends: [2 * id, 2 * id + 1].map(VertexId::from_raw),
            reach,
            uses,
        };
        let edges = vec![
            edge(0, line.into(), over, 3e-5, 2),
            edge(1, arc.into(), Extent1d::new(from, 1.0).unwrap(), 1e-6, 1),
        ];
        let wall = Cylinder::new(surface, Length::from_mm(1.0), Sense::Forward).unwrap();
        let face = FaceId::from_raw(0);
        let surface: Surface = wall.into();
        FaceRead {
            cut: cut_of(&surface, &edges, face),
            surface,
            edges,
        }
    }

    /// The rounding at a seam's far end does not hide how far it stands off `u = 0` beside an
    /// obstacle near its start: a ruling 1e-5 round from `u = 0` and 1e9 long keeps that 1e-5
    /// in every hull an obstacle is tested by, on a wall along z and on a tilted one, where
    /// the far end's own coordinates round by about as much. Its wall is read from the ruling
    /// itself where the ruling's points agree on one. The ruling on `u = 0` is on its half-plane and holds nothing of the arc back.
    #[test]
    fn a_long_seam_off_its_start_is_kept_clear_near_its_start() {
        let tilted = Frame::new(
            Point3::ORIGIN,
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(3.0, -1.0, 1.0),
        )
        .unwrap();
        let face = FaceId::from_raw(0);
        for surface in [frame(), tilted] {
            let (x, y) = (surface.x().as_vec(), surface.y().as_vec());
            let line = |off: f64| {
                let at = x * (1.0 - off * off).sqrt() + y * off;
                Line::new(Point3::ORIGIN + at, surface.z().as_vec()).unwrap()
            };
            for (span, long) in [
                ([0.0, 1e9], true),
                ([-1e9, 1e9], true),
                ([0.0, 10.0], false),
            ] {
                let over = Extent1d::new(span[0], span[1]).unwrap();
                let read = far_ruling(surface, line(0.0), over, 9e-6);
                assert_eq!(read.cut, Cut::AtStart, "{span:?}");
                let spread = cut_spread_of(&read, &surface, &[0], face).unwrap();
                assert!(spread.on, "{span:?}: {spread:?}");
                if surface == frame() || !long {
                    assert!(!hull_of(&read, &surface, &[1], spread.most).holds(0.0));
                }

                // turned by nought, the seam's own ruling runs into an arc from 9e-6 on
                let read = far_ruling(surface, line(1e-5), over, 9e-6);
                let spread = cut_spread_of(&read, &surface, &[0], face).unwrap();
                assert!(!spread.on && spread.most >= 1e-5, "{span:?}: {spread:?}");
                assert!(hull_of(&read, &surface, &[1], spread.most).holds(0.0));
                assert!(!hull_of(&read, &surface, &[1], 0.0).holds(0.0));
                // rounded at the tilted far end, it lies on no one half-plane to the last bit
                let far_tilt = long && surface != frame();
                let own = match &read.cut {
                    Cut::Off(own) => own,
                    Cut::AtStart if far_tilt => continue,
                    cut => panic!("{span:?}: {cut:?}"),
                };
                let own = seam_frame(own, face).unwrap();
                assert!((own.x().as_vec().dot(y) - 1e-5).abs() < 1e-6, "{span:?}");
                let at_own = cut_spread_of(&read, &own, &[0], face).unwrap();
                assert!(hull_of(&read, &own, &[1], at_own.most).holds(0.0));
            }
        }
    }

    /// A low arc 2^42 up the axis, its ends on `u = 0` and the point between them 1.197e-5 to
    /// the side: the height's rounding is far more than the arc's rise, and says nothing of what
    /// it stands off by. Refused within 1e-5, and held by the bound within 3e-5.
    #[test]
    fn an_open_conic_s_low_arc_is_bounded_whatever_its_height() {
        let h = fmath::exp2(-12.0);
        let x = Vec3::new(0.8 * h, 0.2, 1.0).normalized().unwrap();
        let y = Vec3::new(1.0, 0.0, -0.8 * h).normalized().unwrap();
        let z = x.as_vec().cross(y.as_vec());
        let side = x.as_vec().y;
        let at = |down: f64| {
            let o = Point3::new(5.0, -down * side, fmath::exp2(42.0));
            Frame::from_axes(o, x.as_vec(), z).unwrap()
        };
        let (f, a) = (Length::from_mm(1024.0), Length::from_mm(2048.0));
        let low: Curve = Parabola::new(at(1024.0 * h * h), f, Sense::Forward)
            .unwrap()
            .into();
        let branch: Curve = Hyperbola::new(at(2048.0 * fmath::cosh(h)), a, a, Sense::Forward)
            .unwrap()
            .into();
        let over = Extent1d::new(-h, h).unwrap();
        for c in [low, branch] {
            assert!(c.point(h).y.abs() < 1e-11 && c.point(-h).y.abs() < 1e-11);
            let off = c.point(0.0).y.abs();
            assert!(off > 1.19e-5 && off < 1.2e-5, "{off}");
            assert_eq!(spread_on(&c, over, &frame(), 1e-5), None);
            let s = spread_on(&c, over, &frame(), 3e-5).unwrap();
            assert!(!s.on && s.most >= off, "{s:?}");
            // a bound no wider than the controls': twice the rise
            assert!(s.most < 2.01 * off, "{s:?}");
        }
    }

    /// An arc near the axis of a parabola whose vertex is 2^42 off to the side: its points round
    /// by up to 2^-11 there, more than the reach, and the hull holds the exact ones.
    #[test]
    fn a_hull_holds_an_arc_far_from_its_conic_s_vertex() {
        // F t^2 = n / 2^20 for whole numbers, so the exact height is at hand.
        let k = (1_u64 << 21) + 23;
        let n = u128::from(k) * u128::from(k) * ((1 << 20) + 1);
        let top = 1024.0 * ((n + 512) / 1024) as f64;
        let exact = (n as i128 - top as i128) as f64 / fmath::exp2(20.0);
        assert!(exact < -4e-4 && exact > -5e-4, "{exact}");
        let own = Frame::from_axes(
            Point3::new(5.0, -top / fmath::exp2(20.0), 0.0),
            Vec3::Y,
            Vec3::X,
        )
        .unwrap();
        let focal = Length::from_mm(1.0 + fmath::exp2(-20.0));
        let c: Curve = Parabola::new(own, focal, Sense::Forward).unwrap().into();
        let from = k as f64;
        assert_eq!(c.point(from).y, 0.0);
        let mut h = Hull::new();
        let over = Extent1d::new(from, from + fmath::exp2(-20.0)).unwrap();
        h.add_curve(&frame(), &c, over, 1e-6);
        let angle = fmath::atan2(exact, 5.0) / TAU;
        assert!(!h.is_whole() && h.holds(angle.rem_euclid(1.0)));
        assert!(h.holds(0.05) && !h.holds(0.5));
    }

    /// Each conic's hull holds the angles of its points, and not much more: an arc beside the
    /// axis leaves the far side free.
    #[test]
    fn a_conic_s_hull_holds_its_points() {
        let own = Frame::new(
            Point3::new(6.0, 1.0, -2.0),
            Vec3::new(0.3, -0.2, 1.0),
            Vec3::new(1.0, 0.4, 0.0),
        )
        .unwrap();
        let mm = Length::from_mm;
        for sense in [Sense::Forward, Sense::Reversed] {
            let curves: [Curve; 4] = [
                Circle::new(own, mm(2.0), sense).unwrap().into(),
                Ellipse::new(own, mm(3.0), mm(1.0), sense).unwrap().into(),
                Parabola::new(own, mm(0.5), sense).unwrap().into(),
                Hyperbola::new(own, mm(1.0), mm(2.0), sense).unwrap().into(),
            ];
            for c in curves {
                let mut h = Hull::new();
                h.add_curve(&frame(), &c, Extent1d::new(-0.9, 1.3).unwrap(), 1e-6);
                assert!(!h.is_whole() && !h.holds(0.5), "{c:?}");
                for i in 0..=22 {
                    let p = c.point(-0.9 + 0.1 * f64::from(i));
                    let angle = (fmath::atan2(p.y, p.x) / TAU).rem_euclid(1.0);
                    assert!(h.holds(angle), "{c:?} {i}");
                }
            }
        }
    }

    /// A circle about the axis covers its own angles, widened by the reach's angle.
    #[test]
    fn circle_about_the_axis_covers_its_arc() {
        let mut h = Hull::new();
        arc(&mut h, 2.0, 30.0, 120.0);
        let g = h.widest_gap().unwrap();
        let w = h.tolerance_angle();
        assert!(w > 0.0 && w < 1e-6);
        assert!((g.start() - 120.0 / 360.0).abs() <= 2.0 * w);
        assert!((g.width() - 270.0 / 360.0).abs() <= 3.0 * w);
        assert!(h.holds(75.0 / 360.0) && !h.holds(200.0 / 360.0));
    }

    /// The gaps are the angles no arc holds, and a seam is placed in one, also where an arc runs
    /// on past the whole turn and over the first one after it.
    #[test]
    fn the_gaps_are_free_where_an_arc_runs_past_the_whole_turn() {
        for arcs in [
            // the last arc ends at a fifth of a turn, past the first
            &[(0.01, 0.02), (0.35, 0.25), (0.6, 0.25), (0.95, 0.25)][..],
            // before the first, and at its middle
            &[(0.1, 0.02), (0.35, 0.25), (0.95, 0.1)],
            &[(0.1, 0.1), (0.35, 0.25), (0.95, 0.2)],
            // two of them, the longer not the last
            &[(0.01, 0.02), (0.5, 0.2), (0.9, 0.25), (0.95, 0.1)],
            // one arc alone
            &[(0.9, 0.2)],
        ] {
            let mut h = Hull::new();
            for &(from, width) in arcs {
                arc(&mut h, 2.0, from * 360.0, (from + width) * 360.0);
            }
            let gaps = h.gaps();
            for i in 0..1000 {
                let t = (f64::from(i) + 0.5) / 1000.0;
                let free = gaps.iter().any(|g| (t - g.start).rem_euclid(1.0) < g.width);
                assert_eq!(free, !h.holds(t), "{arcs:?} at {t}");
            }
            match place(&h, FaceId::from_raw(0)).unwrap() {
                SeamRoom::Turn { by, .. } => assert!(!h.holds(by), "{arcs:?}: {by}"),
                SeamRoom::Clear { .. } => assert!(!h.holds(0.0), "{arcs:?}"),
            }
        }
    }

    /// Every set of three arcs that start and end on an eighth of a turn (exact in a float): the
    /// gaps are the runs of eighths no arc covers, one over the seam in one piece, and none where
    /// the arcs close the circle.
    #[test]
    fn the_gaps_of_arcs_on_eighths_are_the_runs_left_uncovered() {
        let arcs: Vec<(u32, u32)> = (0..8).flat_map(|s| (1..8).map(move |w| (s, w))).collect();
        let covers = |&(s, w): &(u32, u32)| (0..w).fold(0_u32, |m, i| m | 1 << ((s + i) % 8));
        let eighths = |n: u32| f64::from(n) / 8.0;
        for p in &arcs {
            for q in &arcs {
                for r in &arcs {
                    let set = [p, q, r];
                    let covered = set.iter().fold(0, |m, a| m | covers(a));
                    let free = |i: u32| covered & 1 << (i % 8) == 0;
                    let mut want: Vec<(f64, f64)> = (0..8)
                        .filter(|&i| free(i) && !free(i + 7))
                        .map(|i| (eighths(i), eighths((1..8).find(|&n| !free(i + n)).unwrap())))
                        .collect();
                    let h = Hull {
                        arcs: set.map(|&(s, w)| (eighths(s), eighths(w))).to_vec(),
                        ..Hull::new()
                    };
                    let mut got: Vec<(f64, f64)> =
                        h.gaps().iter().map(|g| (g.start, g.width)).collect();
                    got.sort_by(|a, b| a.0.total_cmp(&b.0));
                    want.sort_by(|a, b| a.0.total_cmp(&b.0));
                    assert_eq!(got, want, "{set:?}");
                }
            }
        }
    }

    /// A line beside the axis covers the angles between its ends; a ruling one angle.
    #[test]
    fn lines_cover_the_angles_between_their_ends() {
        let mut h = Hull::new();
        let l: Curve = Line::new(Point3::new(1.0, 0.0, 0.0), Vec3::new(-1.0, 1.0, 0.0))
            .unwrap()
            .into();
        h.add_curve(&frame(), &l, Extent1d::new(0.0, 1.0).unwrap(), 1e-6);
        assert!(h.holds(0.125) && h.holds(0.0) && h.holds(0.25) && !h.holds(0.5));
        let mut r = Hull::new();
        let ruling: Curve = Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::new(0.0, 0.0, 1.0))
            .unwrap()
            .into();
        r.add_curve(&frame(), &ruling, Extent1d::new(0.0, 3.0).unwrap(), 1e-6);
        let g = r.widest_gap().unwrap();
        assert!(g.width() > 1.0 - 1e-6 && r.holds(0.25) && !r.holds(0.26));
    }

    /// A rational quarter circle as NURBS (weights 1, 1/sqrt 2, 1) covers its quarter.
    #[test]
    fn rational_bspline_quarter_covers_its_quarter() {
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let n = scx_nurbs::NurbsCurve::new(
            knots,
            vec![[3.0, 0.0, 1.0], [3.0, 3.0, 1.0], [0.0, 3.0, 1.0]],
            Some(vec![1.0, s, 1.0]),
        )
        .unwrap();
        let mut h = Hull::new();
        h.add_curve(
            &frame(),
            &Curve::Nurbs(std::sync::Arc::new(n)),
            Extent1d::new(0.0, 1.0).unwrap(),
            1e-6,
        );
        let g = h.widest_gap().unwrap();
        assert!((g.start() - 0.25).abs() < 1e-6 && (g.width() - 0.75).abs() < 1e-6);
    }

    /// A whole circle about the axis covers the turn; a line through the axis its two sides.
    #[test]
    fn a_whole_circle_is_the_whole_turn() {
        let mut h = Hull::new();
        arc(&mut h, 1.0, 0.0, 360.0);
        assert!(h.widest_gap().is_none() || h.widest_gap().unwrap().width() < 1e-6);
        let mut n = Hull::new();
        // A NURBS line through the axis covers the two angles of its ends' sides only, and
        // touches the axis (where every angle meets it).
        let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c = scx_nurbs::NurbsCurve::new(knots, vec![[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]], None)
            .unwrap();
        n.add_curve(
            &frame(),
            &Curve::Nurbs(std::sync::Arc::new(c)),
            Extent1d::new(0.0, 1.0).unwrap(),
            1e-6,
        );
        assert!(!n.is_whole() && n.touches_axis());
        assert!(n.holds(0.0) && n.holds(0.5) && !n.holds(0.25) && !n.holds(0.75));
    }

    /// Two gaps as wide as each other within the hull's own widening: the seam stays in the one
    /// it is in. A wider gap by more than that still takes it.
    #[test]
    fn a_seam_stays_in_one_of_two_gaps_as_wide() {
        let face = FaceId::from_raw(0);
        let room = |from: f64, to: f64| {
            let mut h = Hull::new();
            for degrees in [from, to] {
                let (s, c) = fmath::sincosd(degrees);
                h.add_points(&frame(), &[Point3::new(c, s, 0.0)], 1e-6);
            }
            place(&h, face).unwrap()
        };
        for (from, to) in [(90.0, 270.0), (90.0, 270.0 - 1e-5), (90.0, 270.0 + 1e-5)] {
            assert!(matches!(room(from, to), SeamRoom::Clear { .. }), "{to}");
        }
        assert!(matches!(room(90.0, 271.0), SeamRoom::Turn { by: 0.5, .. }));
        assert!(matches!(room(90.0, 269.0), SeamRoom::Clear { .. }));
    }

    /// A seam is kept in a gap only where one may be placed: over three tolerance angles.
    /// Else it takes the widest gap, and only where that has no room either is there none.
    #[test]
    fn a_seam_is_not_kept_in_a_gap_too_narrow_for_one() {
        // the gap round the seam and the one half a turn on, in turns
        let room = |widen: f64, own: f64, other: f64| {
            let width = 0.5 - 0.5 * (own + other);
            let hull = Hull {
                arcs: vec![(0.5 * own, width), (0.5 + 0.5 * other, width)],
                widen,
                ..Hull::default()
            };
            place(&hull, FaceId::from_raw(0))
        };
        let turned = |r| matches!(r, Ok(SeamRoom::Turn { by: 0.5, .. }));
        let stays = |r| matches!(r, Ok(SeamRoom::Clear { .. }));
        assert!(turned(room(0.01, 0.025, 0.04)));
        assert!(stays(room(0.01, 0.035, 0.04)));
        // dyadic widths, so that three tolerance angles are met exactly
        let t = 1.0 / 128.0;
        let above = 3.0 * t + 1.0 / f64::from(1 << 30);
        assert!(turned(room(t, 3.0 * t, 4.0 * t)));
        assert!(stays(room(t, above, 4.0 * t)));
        assert!(matches!(
            room(t, 3.0 * t, 3.0 * t),
            Err(SeamError::NoGap { .. })
        ));
    }

    /// The placement: the coarsest dyadic turn in the middle third, exact sines on the
    /// quarter lines.
    #[test]
    fn placement_is_dyadic_in_the_middle_third() {
        let mut h = Hull::new();
        arc(&mut h, 1.0, 90.0, 180.0);
        // Gap 180..450: middle 315 degrees, 7/8 of a turn.
        match place(&h, FaceId::from_raw(0)).unwrap() {
            SeamRoom::Turn { by, gap } => {
                assert_eq!(by, 0.875);
                assert!(gap.middle_third_holds(by));
            }
            r @ SeamRoom::Clear { .. } => panic!("{r:?}"),
        }
        let mut c = Hull::new();
        arc(&mut c, 1.0, 100.0, 200.0);
        assert!(matches!(
            place(&c, FaceId::from_raw(0)).unwrap(),
            SeamRoom::Clear { .. }
        ));
        assert_eq!(sin_cos_turns(0.25), (1.0, 0.0));
        assert_eq!(sin_cos_turns(0.5), (0.0, -1.0));
        let mut full = Hull::new();
        arc(&mut full, 1.0, 0.0, 359.9999);
        assert!(matches!(
            place(&full, FaceId::from_raw(0)),
            Err(SeamError::NoGap { .. })
        ));
    }
}
