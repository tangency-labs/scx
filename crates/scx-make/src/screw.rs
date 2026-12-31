// Written for solidcorex. Apache-2.0.
//! The screw: a planar region turned about an axis in its plane while it rises along it,
//! and moved radially by a law, with one wall per profile segment and a planar cap at each
//! end (research 75 §3.6, task MK6; the pin's screw sweep).
//!
//! The region is in the frame's `x, y` plane and the axis is the frame's y axis through its
//! origin, as for [`revolve`](crate::revolve). A point `(x, y)` of the region is at radius
//! `rho = |x|` and height `h = y`. At the angle `theta` (right-handed about the axis, zero
//! at the region's own plane) it is at radius `rho + delta(theta)` and height
//! `h + pitch theta / (2 pi)`, where `delta` is the radial law.
//!
//! - **One motion for every wall.** The walls are procedural sweeps
//!   ([`scx_surface::Sweep`]) of one [`scx_surface::Screw`]. The screw chooses its own
//!   stations to hold its net within the resolution, so every wall's net has the same `u`
//!   knots. A profile vertex's path, the net's row through it
//!   ([`scx_surface::Screw::path`]), is the one edge that both walls beside it share.
//! - **Built exactly where it can be.** A line along the axis (its ends' radii within the
//!   resolution) sweeps a cylinder wherever the law holds its offset: the path rows lie on
//!   the cylinder exactly and the lines are its rulings. Every other wall is the procedural
//!   sweep, whose net turns exactly and lifts to within `approx` of the definition.
//! - **Faces.** A wall's face is a `uv` rectangle of its surface between two stations. It is
//!   bounded by the profile placed at each station (an exact line, or the arc's, circle's or
//!   other curve's rational form) and by the paths of its two vertices. A wall breaks only
//!   at the law's angles, because the surface creases there: one face per surface piece,
//!   no construction splits (`PF1713`), so a Boolean that keeps an operand's own edges
//!   (`PF1686`) keeps no seam the screw made for itself. A cylinder face runs on round as
//!   many turns as the wall does: its helical sides never meet in a coil that stays apart,
//!   and its pcurves are the turns' continuous lifts (the pin breaks a cylinder at half
//!   turns, its bounded cylinder's domain; `scx_surface::Cylinder` is periodic).
//! - **Any curve** (PF1045; the pin's screw takes any B-spline). An ellipse arc, a cubic, a
//!   hyperbola arc or a Bézier sweeps the procedural sweep of its exact NURBS form
//!   (`segment_nurbs`) over `[0, 1]`. Its reach (side of the axis, clearance, height) is the
//!   certified extent of that form ([`scx_curve::Curve2::extent_over`]) widened by the
//!   resolution, as the pin decides on Bézier hulls (`reaches_past`). It may touch the axis
//!   only at an end, every other control point of its form off it (`touches_at_an_end`);
//!   one reaching it otherwise is [`ScrewFault::Axis`].
//! - **Caps** are the region placed at each end of the turn, in the meridian planes there.
//! - **Pinches** (`Region::with_pinches`, PF1656; the pin's `join_touching_loops`, WR-405,
//!   whose screw sweep builds such profiles). Where loops meet at a point, every wall
//!   through it shares the point's vertex at each station and its path: one helical edge
//!   per surface piece, its fins put in the radial order the region certified round the
//!   pinch ([`Region::pinch_rays`]). Each cap is bounded by the region's walks
//!   ([`Region::walks`]). A pinch on a profile that touches the axis, or in turns that
//!   meet, is still refused by name ([`scx_planar::PlanarError::Pinched`]).
//! - **The fronts face away from the solid.** A hole sweeps an inner wall of the same
//!   shell, which the caps join to the outer walls.
//! - **On the axis (the pin's #24205).** With no law offset nothing moves the profile off
//!   the axis, so it may touch it: at a vertex, or along a line on it (an end within the
//!   resolution of the axis is placed on it). A vertex on the axis rises along it, and a
//!   line on it sweeps only a stretch of it, no face. The walls and caps beside meet on the
//!   axis, which is cut into one run of edges at every height a path or a cap's edge ends
//!   there. The profile touches the axis in one run of vertices joined by lines on it; a
//!   second run, or an arc or circle reaching the axis inside it, is [`ScrewFault::Axis`].
//! - **Turns that meet** (research 88 `PF656`; the pin's #24205). Where a profile with no law
//!   is as tall along the axis as the pitch, its copies a pitch apart in a half-plane may
//!   touch or overlap. The coil is then the union of its turns: the walls are the stretches
//!   of the profile no other turn covers, broken at the coil's two ends' half-planes, and the
//!   caps are the ends less
//!   the turns beside them. Turns that only touch are refused ([`MeetingFault::Touch`]).
//!
//! **Any axis** ([`ScrewAxis`], research 88 `PT41b`; the pin's `helix::sweep_helix`, whose
//! screw sweep takes a profile in any plane). An axis in the region's plane is the case
//! above: the region is moved rigidly into the meridian frame (origin on the axis, y along
//! it). An axis out of the plane sweeps the profile across the helix, built the same way (the
//! walls are the same procedural sweeps of the profile's segments placed in space, the caps
//! the profile's plane at each end), after these checks:
//!
//! - **The motion crosses the plane one way.** A point `p` moves with the velocity (per
//!   radian) `t(p) = k x (p - o) + lambda k`; across the plane with normal `n` that is
//!   `t . n`, affine in `p`, so its range over the region is read exactly from the
//!   segments' reach (as `sweep_screw`'s lean). It must keep one sign, more than the
//!   resolution from zero ([`ScrewFault::Along`]); the sign decides which way the generators
//!   run, as the side of the axis does in a meridian plane.
//! - **One way at every turn: exact** (`PF1755`). Turned by any angle, a point crosses the
//!   plane at `lambda k . n + (turned w) . (n x k)`, `w` its offset from the axis. Where
//!   `|lambda k . n|` is more than a bound on `|w|` over the region (its box's farthest corner)
//!   times `|n x k|`, by more than the resolution, every copy crosses the plane the same way,
//!   so no copy meets another at any turns, however far round the axis the region reaches:
//!   the reach and coil checks below are skipped. An axis through the region square to its
//!   plane is so (a twisted extrusion; SolidCraft's twisted sweep of a notched disk). The pin's
//!   screw sweep has no reach or coil check across the helix at all.
//! - **Touching the axis at a vertex** (`PF5007`; SolidCraft's coil cut from an end face's
//!   sectors). One way, with every segment a line, an arc or a circle, the profile may touch
//!   the axis where it meets the plane at one vertex: a line or arc reaching it at one end
//!   only (`clearance`). The vertex is placed on the axis and rises along it, one run of the
//!   axis the walls beside it meet along, as on the axis in a meridian plane. The pin's
//!   screw sweep has no clearance check across the helix: its walls' nets hold a row on the
//!   axis there. A pinch there is refused by name, and a segment reaching the axis inside it
//!   is [`ScrewFault::Axis`].
//! - **Sampled, owed `HelixTilt`.** The rest is read at points along each segment (the pin's
//!   own check reads eight a segment): the clearance from the axis ([`ScrewFault::Axis`]),
//!   how far round the axis the profile reaches (under half a turn, [`ScrewFault::Around`]),
//!   and the profile's extent along the axis once the motion carries each point back to the
//!   half-plane of the first, `h - lambda theta` (the pin's `along`), against the pitch
//!   ([`ScrewFault::Coils`]). The faces report [`Basis::Sampled`] with [`Owed::HelixTilt`].
//! - **No radial law.** A law moves the profile within its half-plane, which a profile
//!   across the helix has not (the pin refuses it so): [`ScrewFault::LawAcross`].

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use core::fmt;
use scx_brep::op::Cx;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{EdgeId, EdgeUse, FaceId, Fin, LoopRecord, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line, Line2};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{LoopId, Region, Segment, SegmentRef, seam_axis};
use scx_surface::{
    Cylinder, Plane, Procedural, ProceduralError, RadialLaw, SectionFault, Surface, SurfaceError,
    Sweep,
};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{general_reach, segment_nurbs};

mod fold;
mod meeting;

pub use fold::FoldFault;
use meeting::Meeting;
pub use meeting::MeetingFault;

/// A point of a screw's radial law.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LawPoint {
    /// Where the point is, in whole turns from the start, in `[0, turns]`.
    pub turn: f64,
    /// The offset (mm) away from the axis, along the radial direction.
    pub offset: f64,
}

/// The motion of a [`screw`].
#[derive(Debug, Clone, PartialEq)]
pub struct Screw {
    /// The rise along the axis per whole turn (mm). It is signed: positive is a right-hand
    /// screw about the frame's y axis.
    pub pitch: f64,
    /// How many turns (whole or not) the profile makes, above zero.
    pub turns: f64,
    /// The radial law: the offset is linear in the turn between its points and held beyond
    /// its ends. With no points there is no offset.
    pub law: Vec<LawPoint>,
}

impl Screw {
    /// The most turns a screw takes: the pin's `sweep::SCREW_MAX_TURNS` (1500,
    /// solidcore-sweep `screw::MAX_TURNS`: its 12 000 stations in all over the eight spans of
    /// a turn at the widest span). scx bounds the spans per whole turn
    /// ([`scx_surface::Screw::most_spans`], PF1732), so this is the pin's bound on the turns,
    /// kept as it is; a motion past it is [`ScrewFault::TooManyTurns`], decided before
    /// anything is placed.
    ///
    /// Public for SolidCraft's helix and screw sweeps (kernel `helix::MAX_HELIX_TURNS`, smlib
    /// `core::sweep`), which bound the turns they hand on by it.
    pub const MAX_TURNS: f64 = 1500.0;
}

/// Why a screw's motion is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum ScrewFault {
    /// The pitch is not finite, or it is zero with no offset: that is a revolve.
    Pitch {
        /// The pitch given (mm).
        pitch: f64,
    },
    /// The turns are not finite or not above zero, or they move the profile's farthest
    /// point no more than the resolution.
    Turns {
        /// The turns given.
        turns: f64,
    },
    /// The turns are more than [`Screw::MAX_TURNS`], the pin's bound on a screw's turns.
    TooManyTurns {
        /// The turns given.
        turns: f64,
    },
    /// Law point `index` is not finite, lies outside `[0, turns]`, or does not come after
    /// the point before it.
    Law {
        /// The point.
        index: usize,
    },
    /// The profile, moved by the law, comes within the resolution of the axis or crosses
    /// it, at the segment `at`. With no law offset it may touch the axis in one run of
    /// vertices joined by lines on it (module docs); a second run, or an arc or circle
    /// reaching the axis inside it, is refused here.
    Axis {
        /// The segment.
        at: SegmentRef,
    },
    /// The turn is a whole turn or more, and the profile is no less tall along the axis
    /// than the pitch by more than the resolution, so its coils may meet. Only a motion with
    /// a radial law, or an axis out of the region's plane, is refused so; any other's turns
    /// are built as their union (module docs).
    Coils {
        /// The profile's extent along the axis (mm).
        height: f64,
        /// The pitch (mm).
        pitch: f64,
    },
    /// The turns meet, and their union is not built.
    Meeting(MeetingFault),
    /// Holding the walls within the resolution needs more spans of the turn than are built.
    TooFine {
        /// The spans the turn needed when it stopped.
        spans: usize,
    },
    /// The axis has no direction, or its point or direction is not finite.
    AxisLine,
    /// The axis is out of the region's plane and the motion runs along the plane somewhere
    /// on the region: its velocity across the plane changes sign there, or comes within the
    /// resolution of zero.
    Along,
    /// The axis is out of the region's plane, some copy could cross its plane back (no exact
    /// one-way bound, module docs), and the region reaches half a turn or more
    /// round it.
    Around {
        /// The angle the region spans about the axis (radians), as sampled.
        span: f64,
    },
    /// The axis is out of the region's plane and the motion has a radial law, which moves
    /// a profile only within its half-plane of the axis.
    LawAcross,
    /// The axis is out of the region's plane, the motion runs along the profile, and its
    /// meridian chart is not built ([`FoldFault`]).
    Fold(FoldFault),
    /// A wall's meridian section is refused ([`SectionFault`]).
    Section(SectionFault),
}

impl ScrewFault {
    /// The stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Pitch { .. } => "pitch",
            Self::Turns { .. } => "turns",
            Self::TooManyTurns { .. } => "too_many_turns",
            Self::Law { .. } => "law",
            Self::Axis { .. } => "axis",
            Self::Coils { .. } => "coils",
            Self::Meeting(e) => e.name(),
            Self::TooFine { .. } => "too_fine",
            Self::AxisLine => "axis_line",
            Self::Along => "along",
            Self::Around { .. } => "around",
            Self::LawAcross => "law_across",
            Self::Fold(f) => f.name(),
            Self::Section(f) => f.name(),
        }
    }
}

impl fmt::Display for ScrewFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Pitch { pitch } => write!(
                f,
                "the pitch {pitch} mm is not finite, or is zero with no offset (a revolve)"
            ),
            Self::Turns { turns } => write!(
                f,
                "{turns} turns is not finite and above zero, or moves the profile no more than the resolution"
            ),
            Self::TooManyTurns { turns } => write!(
                f,
                "{turns} turns is more than the {} a screw takes",
                Screw::MAX_TURNS
            ),
            Self::Law { index } => write!(
                f,
                "law point {index} is not finite, outside the turns, or not after the one before"
            ),
            Self::Axis { at } => write!(
                f,
                "{at} comes within the resolution of the axis, or crosses it"
            ),
            Self::Coils { height, pitch } => write!(
                f,
                "the profile is {height} mm tall along the axis, not less than the pitch {pitch} mm: the coils would meet"
            ),
            Self::Meeting(e) => write!(f, "the turns meet: {e}"),
            Self::TooFine { spans } => write!(
                f,
                "the turn needs more than {spans} spans to hold the walls within the resolution"
            ),
            Self::AxisLine => f.write_str("the axis has no direction or is not finite"),
            Self::Along => {
                f.write_str("the motion runs along the profile's plane somewhere on the profile")
            }
            Self::Around { span } => write!(
                f,
                "the profile reaches {span} radians round the axis, half a turn or more"
            ),
            Self::LawAcross => f.write_str(
                "a radial law moves a profile within its half-plane; the axis is out of its plane",
            ),
            Self::Fold(e) => write!(f, "{e}"),
            Self::Section(e) => write!(f, "{e}"),
        }
    }
}

/// The faces of a [`screw`], by role.
#[derive(Debug, Clone, PartialEq)]
pub struct ScrewFaces {
    /// The cap at the turn's start, its front facing back along the turn: one face, or where
    /// the turns meet (module docs) one for each piece of the region no other turn covers.
    pub start: Vec<FaceId>,
    /// The cap at the turn's end, as the start's.
    pub end: Vec<FaceId>,
    /// The faces of each segment's wall along the turn, `[loop][segment][piece]`. Loop 0 is
    /// the outer loop and loop `1 + k` is hole `k`. Each segment is at its index as given
    /// to [`Region::new`], whichever way the region turned the loop, and its pieces run in
    /// the order of the turn. A line on the axis has no faces. Where the turns meet, a
    /// segment's faces are the pieces of its sweep no turn covers, and a piece that two turns
    /// share is the earlier one's.
    pub walls: Vec<Vec<Vec<FaceId>>>,
    /// `Some(Basis::Sampled { owed: Owed::HelixTilt })` for an axis out of the region's
    /// plane, whose checks are read at sample points (the module docs); `None` otherwise.
    pub basis: Option<Basis>,
}

/// The line a [`screw`] turns about: a point on it and its direction (of any length).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ScrewAxis {
    /// A point on the axis.
    pub origin: Point3,
    /// The direction: the motion is right-handed about it and rises along it.
    pub direction: Vec3,
}

impl ScrewAxis {
    /// The y axis of `frame` through its origin: the meridian placement, the region's `x` its
    /// signed radius and `y` its height.
    #[must_use]
    pub fn of(frame: &Frame) -> Self {
        Self {
            origin: frame.origin(),
            direction: *frame.y(),
        }
    }

    /// The unit direction; [`ScrewFault::AxisLine`] when it has no direction or its point or
    /// direction is not finite.
    fn unit(self) -> Result<Vec3, MakeError> {
        Ok(self
            .direction
            .normalized()
            .filter(|_| self.origin.is_finite() && self.direction.is_finite())
            .ok_or_else(|| refused(ScrewFault::AxisLine))?
            .as_vec())
    }

    /// Whether the axis (unit direction `k`) lies in `plane`'s `x, y` plane: square to its
    /// normal, and its point within `zone` of the plane. [`screw`] turns a region about such
    /// an axis in its meridian frame.
    fn in_plane(self, plane: &Frame, k: Vec3, zone: f64) -> bool {
        k.dot(*plane.z()).abs() <= 1e-9
            && (self.origin - plane.origin()).dot(*plane.z()).abs() <= zone
    }
}

/// Whether `region`, placed in `plane`'s `x, y` plane, lies in one half-plane through `axis`:
/// the axis is in the region's plane and the region reaches it from one side only, touching it
/// at most (within the region's resolution). An axis out of the plane holds no section.
///
/// This is [`screw`]'s own reading: the same test of the axis against the plane, and the
/// side read from each segment's exact reach across the axis, so a caller's check and the
/// screw judge a region alike. The pin's `sweep::screw_section_holds_axis` (solidcore-sweep
/// `screw::holds_axis`) reads the side from control points, so an arc bulging towards the
/// axis but keeping clear of it is held here and not there.
///
/// Public for SolidCraft's helix sweep (kernel `helix`: `require_unfolded_screw_section` and
/// `check_turns` skip their turn checks for a section that holds the axis, through smlib
/// `screw_section_holds_axis`).
///
/// # Errors
///
/// - [`Refusal::Screw`] with [`ScrewFault::AxisLine`] for an axis with no direction or one
///   that is not finite, and with [`ScrewFault::Axis`] at the first segment reaching past the
///   axis, by more than the resolution, on the side away from the region's farthest point:
///   a region across the axis, which [`screw`] refuses so too.
/// - [`Unsupported::Segment`] for a segment whose reach is not read.
pub fn screw_holds_axis(
    region: &Region,
    plane: &Frame,
    axis: ScrewAxis,
) -> Result<bool, MakeError> {
    let zone = region.resolution().zone().mm();
    let k = axis.unit()?;
    if !axis.in_plane(plane, k, zone) {
        return Ok(false);
    }
    // The signed radius, `(p - o) . r` with `r` the meridian frame's x (`k x n`), is affine in
    // the plane's coordinates: `f0 + grad . p`.
    let r = k
        .cross(*plane.z())
        .normalized()
        .ok_or_else(|| refused(ScrewFault::AxisLine))?
        .as_vec();
    let grad = Vec2::new(plane.x().dot(r), plane.y().dot(r));
    let f0 = (plane.origin() - axis.origin).dot(r);
    let loops: Vec<_> = core::iter::once(region.outer())
        .chain(region.holes())
        .collect();
    let mut reaches = Vec::new();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (l, lp) in loops.iter().enumerate() {
        for (i, s) in lp.segments().iter().enumerate() {
            let at = given_ref(region, l, i);
            let (a, b) = reach_along(s, grad, zone)
                .ok_or(MakeError::Unsupported(Unsupported::Segment(at)))?;
            lo = lo.min(f0 + a);
            hi = hi.max(f0 + b);
            reaches.push((at, f0 + a, f0 + b));
        }
    }
    if hi <= zone || lo >= -zone {
        return Ok(true);
    }
    let across = reaches
        .into_iter()
        .find(|&(_, a, b)| if hi >= -lo { a < -zone } else { b > zone });
    Err(refused(ScrewFault::Axis {
        at: across.map_or_else(|| given_ref(region, 0, 0), |(at, _, _)| at),
    }))
}

/// Whether [`screw`] turns `region` (in `plane`'s `x, y` plane) about an `axis` square to the
/// plane (to the zone over the region's reach) with nothing sampled and no refusal from the region's shape: every segment a line, an
/// arc or a circle keeping more than the resolution off the axis, read in closed form as
/// [`screw`] reads it. With the axis square to the plane every copy crosses it one way, so
/// these are the only checks the region meets. [`crate::sweep`] routes a straight twisted
/// sweep to the screw on it (`PF1756`), decided up front.
pub(crate) fn twists_exactly(region: &Region, plane: &Frame, axis: ScrewAxis) -> bool {
    let zone = region.resolution().zone().mm();
    let Ok(k) = axis.unit() else {
        return false;
    };
    if region.unpinched().is_err() {
        return false;
    }
    let loops: Vec<_> = core::iter::once(region.outer())
        .chain(region.holes())
        .collect();
    let refs = |l: usize, i: usize| given_ref(region, l, i);
    // Square within the resolution over the region: no point's distance from the axis
    // changes by more than the zone as it turns.
    let lean = plane.z().cross(k).length();
    let Ok(reach) = farthest_bound(&loops, &refs, plane, axis.origin, k, zone) else {
        return false;
    };
    if reach * lean > zone {
        return false;
    }
    matches!(
        clearance(&loops, &refs, plane, axis.origin, k, zone, false),
        Some(Ok(None))
    )
}

/// Segment `i` of `region`'s stored loop `l` (the outer loop, then the holes), named in the
/// order the region was given (a loop the region turned is counted from its other end).
fn given_ref(region: &Region, l: usize, i: usize) -> SegmentRef {
    let lp = core::iter::once(region.outer())
        .chain(region.holes())
        .nth(l);
    let n = lp.map_or(0, |lp| lp.segments().len());
    let turned = turned_loops(region).get(l).copied().unwrap_or(false);
    SegmentRef {
        in_loop: if l == 0 {
            LoopId::Outer
        } else {
            LoopId::Hole(l - 1)
        },
        segment: if turned { n - 1 - i } else { i },
    }
}

/// Turns `region`, placed in `plane`'s `x, y` plane, about `axis` by `motion`: a solid
/// whose walls are the segments' screw sweeps and whose caps are the region at each end.
///
/// With the axis in the plane ([`ScrewAxis::of`] the plane is the meridian placement) the
/// region lies on one side of the axis, and stays more than the resolution from it as the
/// law moves it. With the axis out of the plane, the motion crosses the plane one way over
/// the region, there is no law, and either every copy crosses the plane one way or the
/// region reaches less than half a turn round the axis (the module docs).
///
/// # Errors
///
/// - [`Unsupported::Profile`] ([`scx_planar::PlanarError::Pinched`]) for a region with a pinch
///   (`Region::with_pinches`) that touches the axis or whose turns meet (module docs).
/// - [`Refusal::Resolution`] when the region was built at a resolution other than `doc`'s.
/// - [`Refusal::Screw`] for a motion that is refused ([`ScrewFault`]).
/// - [`Unsupported::Segment`] for a segment kind it does not take (every kind is taken: a
///   line, an arc, a circle, and as its exact NURBS form an ellipse arc, a cubic, a
///   hyperbola arc or a Bézier).
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
pub fn screw(
    region: &Region,
    plane: &Frame,
    axis: ScrewAxis,
    motion: &Screw,
    cx: &mut Cx<'_>,
) -> Result<Made<ScrewFaces>, MakeError> {
    let mut made = screwed(region, plane, axis, motion, cx)
        .map_err(|e| crate::pieces::error_of_region(e, region))?;
    // The faces of each piece, as those of the segment given that it is of.
    let loops = core::iter::once(region.outer()).chain(region.holes());
    for (walls, l) in made.faces.walls.iter_mut().zip(loops) {
        if l.sources().is_split() {
            let built = l.sources().by_given(core::mem::take(walls));
            *walls = built.into_iter().map(|of| of.concat()).collect();
        }
    }
    Ok(made)
}

/// [`screw`], its walls and refusals by the region's pieces.
fn screwed(
    region: &Region,
    plane: &Frame,
    axis: ScrewAxis,
    motion: &Screw,
    cx: &mut Cx<'_>,
) -> Result<Made<ScrewFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    region.stands_unrounded()?;
    let zone = doc.resolution().zone().mm();
    let k = axis.unit()?;
    let n = *plane.z();
    if axis.origin == plane.origin() && axis.direction == *plane.y() {
        return build(region, plane, None, motion, cx);
    }
    if axis.in_plane(plane, k, zone) {
        // In the plane: the region moved into the meridian frame, its walls given back in the
        // caller's segment order.
        let frame =
            Frame::new(axis.origin, n, k.cross(n)).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        let moved = moved_region(region, plane, &frame)?;
        moved
            .stands_unrounded()
            .map_err(|e| given_error(e.into(), region))?;
        let mut made =
            build(&moved, &frame, None, motion, cx).map_err(|e| given_error(e, region))?;
        given_walls(&mut made.faces.walls, region);
        return Ok(made);
    }
    build(
        region,
        plane,
        Some(Tilted {
            origin: axis.origin,
            axis: k,
        }),
        motion,
        cx,
    )
}

/// An axis out of the region's plane: a point on it and its unit direction.
#[derive(Debug, Clone, Copy)]
struct Tilted {
    origin: Point3,
    axis: Vec3,
}

/// Each loop's turn as the region took it: the outer loop then the holes.
fn turned_loops(region: &Region) -> Vec<bool> {
    core::iter::once(region.outer_reversed())
        .chain(region.holes_reversed().iter().copied())
        .collect()
}

/// The walls of a region rebuilt from `region`'s own loops (each given as `region` holds it)
/// back in the order `region` was given.
fn given_walls(walls: &mut [Vec<Vec<FaceId>>], region: &Region) {
    for (w, turned) in walls.iter_mut().zip(turned_loops(region)) {
        if turned {
            w.reverse();
        }
    }
}

/// A refusal naming a segment of the moved region, named in `region`'s given order.
fn given_error(e: MakeError, region: &Region) -> MakeError {
    let turned = turned_loops(region);
    let fix = |at: SegmentRef| {
        let l = match at.in_loop {
            LoopId::Outer => 0,
            LoopId::Hole(h) => h + 1,
        };
        let n = core::iter::once(region.outer())
            .chain(region.holes())
            .nth(l)
            .map_or(0, |lp| lp.segments().len());
        if turned.get(l).copied().unwrap_or(false) {
            SegmentRef {
                in_loop: at.in_loop,
                segment: n - 1 - at.segment,
            }
        } else {
            at
        }
    };
    match e {
        MakeError::Refused(Refusal::Screw(ScrewFault::Axis { at })) => {
            refused(ScrewFault::Axis { at: fix(at) })
        }
        MakeError::Unsupported(Unsupported::Segment(at)) => {
            MakeError::Unsupported(Unsupported::Segment(fix(at)))
        }
        e => e,
    }
}

/// `region` of `plane` as a region of `to`, which shares its plane: each point moved rigidly.
fn moved_region(region: &Region, plane: &Frame, to: &Frame) -> Result<Region, MakeError> {
    let map = |p: Point2| {
        let w = plane.origin() + *plane.x() * p.x + *plane.y() * p.y - to.origin();
        Point2::new(w.dot(*to.x()), w.dot(*to.y()))
    };
    // A circle's seam turned with it; one seamed at angle 0 keeps it where the frames' axes
    // agree.
    let turned = |seam: UnitVec2| {
        if seam == UnitVec2::X && plane.x() == to.x() {
            return Some(seam);
        }
        let w = seam_axis(*plane.x(), *plane.y(), seam);
        Vec2::new(w.dot(*to.x()), w.dot(*to.y())).normalized()
    };
    let carried = |l: usize, segs: &[Segment]| -> Result<Vec<Segment>, MakeError> {
        segs.iter()
            .enumerate()
            .map(|(i, s)| {
                Ok(match *s {
                    Segment::Line { start, end } => Segment::line(map(start), map(end)),
                    Segment::Arc {
                        centre,
                        start,
                        end,
                        sense,
                    } => Segment::arc(map(centre), map(start), map(end), sense),
                    Segment::Circle {
                        centre,
                        radius,
                        seam,
                        sense,
                    } => Segment::circle_from(
                        map(centre),
                        radius,
                        turned(seam).ok_or(MakeError::Defect(Defect::PlaneFrame))?,
                        sense,
                    ),
                    Segment::Ellipse {
                        centre,
                        major,
                        ratio,
                        start,
                        end,
                        sense,
                    } => {
                        let c = map(centre);
                        Segment::ellipse(
                            c,
                            map(centre + major) - c,
                            ratio,
                            [map(start), map(end)],
                            sense,
                        )
                    }
                    Segment::Cubic { start, c1, c2, end } => {
                        Segment::cubic(map(start), map(c1), map(c2), map(end))
                    }
                    Segment::Conic {
                        start,
                        apex,
                        end,
                        weight,
                    } => Segment::Conic {
                        start: map(start),
                        apex: map(apex),
                        end: map(end),
                        weight,
                    },
                    Segment::Bezier(b) => {
                        let moved: Vec<Point2> = b.controls().iter().map(|&p| map(p)).collect();
                        Segment::bezier(&moved).ok_or(MakeError::Defect(Defect::Interval))?
                    }
                    _ => {
                        let in_loop = if l == 0 {
                            LoopId::Outer
                        } else {
                            LoopId::Hole(l - 1)
                        };
                        return Err(MakeError::Unsupported(Unsupported::Segment(SegmentRef {
                            in_loop,
                            segment: i,
                        })));
                    }
                })
            })
            .collect()
    };
    let outer = carried(0, region.outer().segments()).map_err(|e| given_error(e, region))?;
    let holes = region
        .holes()
        .iter()
        .enumerate()
        .map(|(h, lp)| carried(h + 1, lp.segments()).map_err(|e| given_error(e, region)))
        .collect::<Result<Vec<_>, _>>()?;
    // a pinch moves with its loops: each loop's point there is moved alike, to the bit
    if region.pinches().is_empty() {
        Region::new(outer, holes, region.resolution())
    } else {
        Region::with_pinches(outer, holes, region.resolution())
    }
    .map_err(|_| MakeError::Defect(Defect::PlaneFrame))
}

/// The screw of a region placed in `frame`: about `frame`'s y axis, or across the helix.
fn build(
    region: &Region,
    frame: &Frame,
    tilt: Option<Tilted>,
    motion: &Screw,
    cx: &mut Cx<'_>,
) -> Result<Made<ScrewFaces>, MakeError> {
    let doc = cx.doc;
    let plan = match Plan::decide(region, frame, tilt, motion, cx)? {
        Planned::Apart(plan) => plan,
        Planned::Meeting(turns) => return turns.build(*doc),
    };
    if let Some(f) = &plan.fold {
        return fold::build(&plan, f, cx);
    }
    let mut build = Build {
        plan: &plan,
        asm: Assembly::new(doc)?,
        vertices: BTreeMap::new(),
        profiles: BTreeMap::new(),
        paths: BTreeMap::new(),
        axis: AxisRun::default(),
    };
    build.axis_points()?;
    let walls = build.walls()?;
    let start = build.cap(false)?;
    let end = build.cap(true)?;
    let basis = plan.sampled.then_some(Basis::Sampled {
        owed: Owed::HelixTilt,
    });
    Ok(Made {
        body: build.asm.finish()?,
        faces: ScrewFaces {
            start: vec![start],
            end: vec![end],
            walls,
            basis,
        },
    })
}

const fn refused(fault: ScrewFault) -> MakeError {
    MakeError::Refused(Refusal::Screw(fault))
}

/// A procedural error from a motion already validated: only the spans' limit and the
/// meridian section are the caller's; anything else is our defect. Also the screw sweep's
/// ([`crate::sweep_screw`]), whose walls are the same screw's (row `PF2645`).
pub(crate) fn procedural(e: ProceduralError) -> MakeError {
    match e {
        ProceduralError::TooFine { spans } => refused(ScrewFault::TooFine { spans }),
        ProceduralError::Section(f) => refused(ScrewFault::Section(f)),
        e => MakeError::Defect(Defect::Surface(SurfaceError::Procedural(e))),
    }
}

/// How a wall's profile is placed: its edge at a station.
#[derive(Debug, Clone)]
enum Form {
    /// The line from `a` to `b`, over `[0, 1]`.
    Line { a: Point3, b: Point3 },
    /// A rational form over `[0, 1]`: an arc's, or a circle's quarter arcs.
    Nurbs(NurbsCurve<3>),
}

/// One segment's wall, its generator running so the wall's front faces away from the
/// solid.
#[derive(Debug, Clone)]
struct WallPlan {
    /// The generator for the sweep and its range; its `v` runs over `[0, 1]`.
    generator: Curve,
    range: Extent1d,
    form: Form,
    /// The generator's start: the wall's first vertex, at angle zero.
    start: Point3,
    /// For a line along the axis, or an arc centred on it square to it, the cylinder's
    /// radius and sense.
    axial: Option<(f64, Sense)>,
    /// Whether the start is on the axis: its path is a stretch of the axis.
    start_on_axis: bool,
    /// Whether the wall is a line on the axis, which sweeps no face.
    on_axis: bool,
}

/// Where a screw takes points and directions, exactly.
struct Carry {
    origin: Point3,
    axis: Vec3,
    /// The radial direction at angle zero: the frame's x times the side.
    radial: Vec3,
    /// The rise per radian.
    lambda: f64,
    law: Option<RadialLaw>,
}

/// A screw decided before anything is built: its turns apart, or meeting.
#[allow(clippy::large_enum_variant)]
enum Planned {
    Apart(Plan),
    Meeting(Meeting),
}

/// The screw of a profile whose turns are apart.
struct Plan {
    carry: Carry,
    motion: scx_surface::Screw,
    /// Each loop's walls, in the order the generators run.
    loops: Vec<Vec<WallPlan>>,
    /// Each loop's walls' given segment indices.
    given: Vec<Vec<usize>>,
    /// The station indices every wall breaks at: the turn's ends and the law's angles.
    breaks: Vec<usize>,
    /// For an axis out of the region's plane, the cap's plane at angle zero.
    cap: Option<TiltCap>,
    /// Whether a check of an axis out of the region's plane was read at sample points.
    sampled: bool,
    /// The resolution's zone (mm): heights on the axis this near are one.
    zone: f64,
    /// The region's pinches ([`Pinches`]).
    pinches: Pinches,
    /// Across the helix, where the motion runs along the profile: the walls' meridian chart
    /// ([`fold`]).
    fold: Option<fold::Fold>,
}

/// A wall through a pinch, `(loop, wall, sense)`: the sense it uses the pinch's path in.
type Ray = (usize, usize, Sense);

/// A region's pinches as the plan's walls (`(loop, wall)`, in the order the generators run)
/// meet them.
#[derive(Default)]
struct Pinches {
    /// By `(loop, wall)`: the first wall (by loop, then wall) whose generator starts at the
    /// same pinch as this wall's does, whose vertices and path every such wall shares; each
    /// wall not starting at a pinch is its own.
    shared: BTreeMap<(usize, usize), (usize, usize)>,
    /// For each pinch, its key in `shared`, and the walls through it with the sense each uses
    /// the pinch's path in (forward where the generator starts there, so its bottom side runs
    /// with the turn), counter-clockwise about the path as the turn runs.
    fins: Vec<((usize, usize), Vec<Ray>)>,
    /// The cap's loops ([`Region::walks`]) as `(loop, wall)` steps in the order the generators
    /// run; `None` with no pinch (each loop is its own).
    walks: Option<Vec<Vec<(usize, usize)>>>,
}

impl Pinches {
    /// The pinches of `region` for walls laid out with the loops (`along`) or against them:
    /// wall `w` of a loop of `n` segments is segment `w`, or `n - 1 - w`. The rays at a pinch
    /// are counter-clockwise about the region's plane normal, which the turn crosses against
    /// where the generators run with the loops (`t . n < 0`, the module docs), so the order
    /// about the path is turned then.
    fn of(region: &Region, along: bool) -> Result<Self, MakeError> {
        if region.pinches().is_empty() {
            return Ok(Self::default());
        }
        let count = |l: usize| {
            core::iter::once(region.outer())
                .chain(region.holes())
                .nth(l)
                .map_or(0, |lp| lp.segments().len())
        };
        let wall_of = |at: SegmentRef| -> Result<(usize, usize), MakeError> {
            let l = match at.in_loop {
                LoopId::Outer => 0,
                LoopId::Hole(h) => h + 1,
            };
            let n = count(l);
            if at.segment >= n {
                return Err(MakeError::Defect(Defect::Interval));
            }
            Ok((
                l,
                if along {
                    at.segment
                } else {
                    n - 1 - at.segment
                },
            ))
        };
        let mut shared = BTreeMap::new();
        let mut fins = Vec::with_capacity(region.pinches().len());
        for k in 0..region.pinches().len() {
            let mut rays = Vec::new();
            let mut starts = Vec::new();
            for (at, leaving) in region.pinch_rays(k) {
                let (l, w) = wall_of(at)?;
                // the generator starts where the segment does when it runs with the loop
                let start = leaving == along;
                rays.push((
                    l,
                    w,
                    if start {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                ));
                if start {
                    starts.push((l, w));
                }
            }
            let key = *starts
                .iter()
                .min()
                .ok_or(MakeError::Defect(Defect::Interval))?;
            for &s in &starts {
                shared.insert(s, key);
            }
            if along {
                rays.reverse();
            }
            fins.push((key, rays));
        }
        let walks = region
            .walks()
            .into_iter()
            .map(|walk| {
                let mut steps = walk
                    .into_iter()
                    .map(wall_of)
                    .collect::<Result<Vec<_>, _>>()?;
                if !along {
                    steps.reverse();
                }
                Ok(steps)
            })
            .collect::<Result<Vec<_>, MakeError>>()?;
        Ok(Self {
            shared,
            fins,
            walks: Some(walks),
        })
    }

    /// The wall whose vertices and path wall `(l, w)`'s start uses.
    fn key(&self, l: usize, w: usize) -> (usize, usize) {
        self.shared.get(&(l, w)).copied().unwrap_or((l, w))
    }
}

/// The start cap of a screw across the helix: the region's plane, its normal facing back
/// along the turn.
#[derive(Debug, Clone, Copy)]
struct TiltCap {
    origin: Point3,
    x: Vec3,
    normal: Vec3,
}

/// How many points of each segment the sampled checks of a tilted screw read.
const TILT_SAMPLES: usize = 32;

/// A tilted screw's checks: the radial direction at angle zero, whether the generators run
/// with the loops, and the start cap.
struct Across {
    radial: Vec3,
    along: bool,
    cap: TiltCap,
    /// Whether any check was read at sample points (`Owed::HelixTilt`).
    sampled: bool,
    /// Where the profile touches the axis at a vertex (exact clearance only, PF5007): the
    /// point where the axis meets the plane, in the plane's coordinates, and how near in the
    /// plane a vertex is to be on it (the zone over `|k . n|`).
    touch: Option<(Point2, f64)>,
}

/// The checks of a screw of `loops` (in `frame`'s plane) about the tilted axis (module docs).
#[allow(clippy::too_many_arguments)]
fn across(
    loops: &[&scx_planar::Loop],
    refs: &impl Fn(usize, usize) -> SegmentRef,
    frame: &Frame,
    tilt: Tilted,
    pitch: f64,
    turns: f64,
    zone: f64,
) -> Result<Across, MakeError> {
    let total = TAU * turns;
    let (o, k) = (tilt.origin, tilt.axis);
    let n = *frame.z();
    let lambda = pitch / TAU;
    // The velocity across the plane, `t(p) . n = (p - o) . (n x k) + lambda k . n`: affine in
    // the plane's coordinates, its range over a segment its reach along the gradient.
    let g = n.cross(k);
    let grad = Vec2::new(frame.x().dot(g), frame.y().dot(g));
    let f0 = (frame.origin() - o).dot(g) + lambda * k.dot(n);
    let (mut flo, mut fhi) = (f64::INFINITY, f64::NEG_INFINITY);
    for (l, lp) in loops.iter().enumerate() {
        for (i, s) in lp.segments().iter().enumerate() {
            let (lo, hi) = reach_along(s, grad, zone)
                .ok_or_else(|| MakeError::Unsupported(Unsupported::Segment(refs(l, i))))?;
            flo = flo.min(f0 + lo);
            fhi = fhi.max(f0 + hi);
        }
    }
    if !(fhi < -zone || flo > zone) {
        return Err(refused(ScrewFault::Along));
    }
    let along = fhi < -zone;
    // Exact, before the samples (PF1755): across the plane a point turned by any angle moves
    // at `lambda k . n + (turned w) . (n x k)`, its offset `w` from the axis turned too. Where
    // the rise across the plane outruns the most the turning can add, `|lambda k . n| > rho
    // |n x k|` with `rho` a bound on the region's distance from the axis, every copy of the
    // region crosses the plane the same way at every angle: the sweep never comes back to a
    // place it passed, at any turns or however far round the axis the region reaches (an
    // axis through the region square to its plane is a twisted extrusion). The pin's screw
    // sweep has no such check (it builds and then reads the solid); its reach and coil checks
    // below are this module's own sampled reading and are then not needed.
    let speed = (lambda * k.dot(n)).abs()
        - farthest_bound(loops, refs, frame, o, k, zone)? * n.cross(k).length();
    let one_way = speed > zone;
    let lift = |p: Point2| frame.origin() + *frame.x() * p.x + *frame.y() * p.y;
    let split = |p: Point2| {
        let w = lift(p) - o;
        let h = w.dot(k);
        (w - k * h, h)
    };
    // The first segment start off the axis: a profile may touch it at a vertex (PF5007).
    let first = loops
        .iter()
        .flat_map(|lp| lp.segments())
        .map(|s| split(s.point_at(0.0)).0)
        .find(|w| w.length() > zone)
        .and_then(Vec3::normalized)
        .ok_or_else(|| refused(ScrewFault::Axis { at: refs(0, 0) }))?
        .as_vec();
    let cap = TiltCap {
        origin: frame.origin(),
        x: *frame.x(),
        normal: if along { n } else { -n },
    };
    // One way, the clearance from the axis read exactly too where every segment is a line, an
    // arc or a circle (PF1756): then nothing is sampled. A point `p` of the plane is at least
    // `|p - q| |k . n|` from the axis, `q` where the axis meets the plane, since `p - q` lies
    // in the plane; the least `|p - q|` over a segment is read in closed form. Every point
    // moves across the plane at least `speed` per radian, so the turn moves it at least
    // `speed` times the turn. The profile may touch the axis at a vertex there (PF5007, the
    // pin's screw sweep, which has no clearance check across the helix): the vertex rises
    // along the axis and the walls beside it meet there, as on the axis in a meridian plane.
    if one_way && let Some(clear) = clearance(loops, refs, frame, o, k, zone, true) {
        let touch = clear?;
        if total * speed <= zone {
            return Err(refused(ScrewFault::Turns { turns }));
        }
        return Ok(Across {
            radial: first,
            along,
            cap,
            sampled: false,
            touch,
        });
    }
    // The samples: each point's offset from the axis and height along it.
    let side = k.cross(first);
    let (mut th_lo, mut th_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut a_lo, mut a_hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut rho_max = 0.0_f64;
    for (l, lp) in loops.iter().enumerate() {
        for (i, s) in lp.segments().iter().enumerate() {
            for j in 0..TILT_SAMPLES {
                let (perp, h) = split(s.point_at(j as f64 / TILT_SAMPLES as f64));
                if perp.length() <= zone {
                    return Err(refused(ScrewFault::Axis { at: refs(l, i) }));
                }
                rho_max = rho_max.max(perp.length());
                let theta = fmath::atan2(perp.dot(side), perp.dot(first));
                th_lo = th_lo.min(theta);
                th_hi = th_hi.max(theta);
                let a = h - lambda * theta;
                a_lo = a_lo.min(a);
                a_hi = a_hi.max(a);
            }
        }
    }
    let span = th_hi - th_lo;
    if !one_way && span >= PI {
        return Err(refused(ScrewFault::Around { span }));
    }
    if total * rho_max <= zone {
        return Err(refused(ScrewFault::Turns { turns }));
    }
    // Two coils meet where a point's angle differs from another's by the turn and a whole turn:
    // possible once the turn and the profile's span reach a whole turn.
    let height = a_hi - a_lo;
    if !one_way && total + span >= TAU && height >= pitch.abs() - zone {
        return Err(refused(ScrewFault::Coils { height, pitch }));
    }
    Ok(Across {
        radial: first,
        along,
        cap,
        sampled: true,
        touch: None,
    })
}

/// Whether every segment of `loops` (in `frame`'s plane) keeps more than `zone` off the axis
/// through `o` along the unit `k`, which crosses the plane, read in closed form: `None` where
/// a segment is no line, arc or circle (or the axis runs along the plane), else
/// [`ScrewFault::Axis`] at the first segment that comes within `zone`.
///
/// With `ends`, a line or arc may touch the axis at one of its ends (PF5007): the point `q`
/// where the axis meets the plane is then given back with the plane distance `zone / |k . n|`
/// within which an end is on it, `Some((q, tol))`. A line or an arc touches the point `q` at
/// most once (a circle through `q` passes it once), so one end within `tol` of `q` and the
/// other farther is a touch at that end alone; both ends at `q`, a circle, or a segment
/// reaching `q` inside it is still [`ScrewFault::Axis`].
fn clearance(
    loops: &[&scx_planar::Loop],
    refs: &impl Fn(usize, usize) -> SegmentRef,
    frame: &Frame,
    o: Point3,
    k: Vec3,
    zone: f64,
    ends: bool,
) -> Option<Result<Option<(Point2, f64)>, MakeError>> {
    let n = *frame.z();
    let kn = k.dot(n);
    if kn == 0.0 {
        return None;
    }
    let q3 = o + k * ((frame.origin() - o).dot(n) / kn) - frame.origin();
    let q = Point2::new(q3.dot(*frame.x()), q3.dot(*frame.y()));
    let tol = zone / kn.abs();
    let mut out = Ok(None);
    for (l, lp) in loops.iter().enumerate() {
        for (i, s) in lp.segments().iter().enumerate() {
            let d = plane_distance(s, q)?;
            if out.is_err() || d * kn.abs() > zone {
                continue;
            }
            let at_an_end = ends
                && matches!(s, Segment::Line { .. } | Segment::Arc { .. })
                && ((dist(s.start(), q) <= tol) != (dist(s.end(), q) <= tol));
            out = if at_an_end {
                Ok(Some((q, tol)))
            } else {
                Err(refused(ScrewFault::Axis { at: refs(l, i) }))
            };
        }
    }
    Some(out)
}

/// The least distance from `q` to a line, arc or circle segment, in closed form; `None` for
/// any other kind.
fn plane_distance(s: &Segment, q: Point2) -> Option<f64> {
    match *s {
        Segment::Line { start, end } => {
            let d = end - start;
            let len2 = d.x * d.x + d.y * d.y;
            let t = if len2 > 0.0 {
                (((q - start).x * d.x + (q - start).y * d.y) / len2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            Some(dist(q, start + d * t))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (first, last) = match sense {
                Sense::Forward => (start, end),
                Sense::Reversed => (end, start),
            };
            let r = 0.5 * (dist(first, centre) + dist(last, centre));
            let a0 = fmath::atan2(first.y - centre.y, first.x - centre.x);
            let sweep = ccw_sweep(first - centre, last - centre);
            let towards = fmath::atan2(q.y - centre.y, q.x - centre.x);
            let ends = dist(q, first).min(dist(q, last));
            Some(if within(towards, a0, sweep) {
                (dist(q, centre) - r).abs().min(ends)
            } else {
                ends
            })
        }
        Segment::Circle { centre, radius, .. } => Some((dist(q, centre) - radius).abs()),
        _ => None,
    }
}

/// A bound on how far `loops` (in `frame`'s plane) reach from the axis through `o` along the
/// unit `k`: the distance from the axis is convex in the plane's coordinates (the length of
/// an affine map), so its greatest over the loops' box ([`reach`], exact for a line, arc or
/// circle and an enclosure for any other kind) is at one of the box's corners.
/// [`Unsupported::Segment`] for a segment whose reach is not read.
fn farthest_bound(
    loops: &[&scx_planar::Loop],
    refs: &impl Fn(usize, usize) -> SegmentRef,
    frame: &Frame,
    o: Point3,
    k: Vec3,
    zone: f64,
) -> Result<f64, MakeError> {
    let (mut x, mut y) = (
        (f64::INFINITY, f64::NEG_INFINITY),
        (f64::INFINITY, f64::NEG_INFINITY),
    );
    for (l, lp) in loops.iter().enumerate() {
        for (i, s) in lp.segments().iter().enumerate() {
            let (Some(a), Some(b)) = (reach(s, 0, zone), reach(s, 1, zone)) else {
                return Err(MakeError::Unsupported(Unsupported::Segment(refs(l, i))));
            };
            x = (x.0.min(a.0), x.1.max(a.1));
            y = (y.0.min(b.0), y.1.max(b.1));
        }
    }
    let rho = |px: f64, py: f64| {
        let w = frame.origin() + *frame.x() * px + *frame.y() * py - o;
        (w - k * w.dot(k)).length()
    };
    Ok([(x.0, y.0), (x.0, y.1), (x.1, y.0), (x.1, y.1)]
        .into_iter()
        .map(|(px, py)| rho(px, py))
        .fold(0.0, f64::max))
}

/// The least and greatest of `u . p` a segment reaches: exactly for a line, arc or circle,
/// and for any other kind an enclosure within `tol` ([`general_reach`]); `None` for a kind
/// not swept here.
fn reach_along(s: &Segment, u: Vec2, tol: f64) -> Option<(f64, f64)> {
    let coord = |p: Point2| u.x * p.x + u.y * p.y;
    let size = fmath::hypot(u.x, u.y);
    match *s {
        Segment::Line { start, end } => {
            let (a, b) = (coord(start), coord(end));
            Some((a.min(b), a.max(b)))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (first, last) = match sense {
                Sense::Forward => (start, end),
                Sense::Reversed => (end, start),
            };
            let r = 0.5 * (dist(first, centre) + dist(last, centre));
            let a0 = fmath::atan2(first.y - centre.y, first.x - centre.x);
            let sweep = ccw_sweep(first - centre, last - centre);
            let hi_at = fmath::atan2(u.y, u.x);
            let c = coord(centre);
            let (mut lo, mut hi) = (coord(first).min(coord(last)), coord(first).max(coord(last)));
            if within(hi_at, a0, sweep) {
                hi = hi.max(c + r * size);
            }
            if within(hi_at + PI, a0, sweep) {
                lo = lo.min(c - r * size);
            }
            Some((lo, hi))
        }
        Segment::Circle { centre, radius, .. } => {
            let c = coord(centre);
            Some((c - radius * size, c + radius * size))
        }
        _ => general_reach(s, u, tol),
    }
}

/// The least and greatest of `x` (`dir` 0) or `y` (`dir` 1) a segment reaches: exactly for a
/// line, arc or circle, and for any other kind an enclosure within `tol`
/// ([`general_reach`]); `None` for a kind not swept here.
fn reach(s: &Segment, dir: usize, tol: f64) -> Option<(f64, f64)> {
    let coord = |p: Point2| if dir == 0 { p.x } else { p.y };
    match *s {
        Segment::Line { start, end } => {
            let (a, b) = (coord(start), coord(end));
            Some((a.min(b), a.max(b)))
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (first, last) = match sense {
                Sense::Forward => (start, end),
                Sense::Reversed => (end, start),
            };
            let r = 0.5 * (dist(first, centre) + dist(last, centre));
            let a0 = fmath::atan2(first.y - centre.y, first.x - centre.x);
            let sweep = ccw_sweep(first - centre, last - centre);
            let (lo_at, hi_at) = if dir == 0 {
                (PI, 0.0)
            } else {
                (-FRAC_PI_2, FRAC_PI_2)
            };
            let c = coord(centre);
            let (mut lo, mut hi) = (coord(first).min(coord(last)), coord(first).max(coord(last)));
            if within(hi_at, a0, sweep) {
                hi = hi.max(c + r);
            }
            if within(lo_at, a0, sweep) {
                lo = lo.min(c - r);
            }
            Some((lo, hi))
        }
        Segment::Circle { centre, radius, .. } => {
            let c = coord(centre);
            Some((c - radius, c + radius))
        }
        _ => general_reach(
            s,
            if dir == 0 {
                Vec2::new(1.0, 0.0)
            } else {
                Vec2::new(0.0, 1.0)
            },
            tol,
        ),
    }
}

/// Refuses a profile touching the axis in more than one run of vertices joined by lines on
/// it ([`ScrewFault::Axis`] at the segment starting the second): a second run would sweep a
/// stretch of the axis that four faces meet along. An end within `zone` of the axis is on it.
fn axis_runs(
    loops: &[&scx_planar::Loop],
    refs: &impl Fn(usize, usize) -> SegmentRef,
    zone: f64,
) -> Result<(), MakeError> {
    let on = |p: Point2| p.x.abs() <= zone;
    let start = |s: &Segment| !matches!(s, Segment::Circle { .. }) && on(s.start());
    let along = |s: &Segment| matches!(*s, Segment::Line { start, end } if on(start) && on(end));
    let mut runs = 0;
    for (l, lp) in loops.iter().enumerate() {
        let segs = lp.segments();
        let before = segs.iter().cycle().skip(segs.len().saturating_sub(1));
        for (i, (s, prev)) in segs.iter().zip(before).enumerate() {
            if start(s) && !along(prev) {
                runs += 1;
                if runs > 1 {
                    return Err(refused(ScrewFault::Axis { at: refs(l, i) }));
                }
            }
        }
    }
    Ok(())
}

/// Whether segment `s`, on the side `side` of the axis and reaching it, touches it only at an
/// end (within `zone`): a line always, an arc only from an end and not reaching it inside.
///
/// Any other curve (PF1045; the pin's screw takes one touching the axis only at an end, its
/// `refuse_crossing` refusing only a curve past it) when an end is on the axis and every
/// other control point of its exact NURBS form ([`segment_nurbs`]) is more than `zone` off
/// the axis on `side`. The curve is a convex combination of its control points with
/// positive weights, so away from its ends it keeps more than `zone` off: decided on the
/// form, not sampled. A bound, not the exact touch: a curve leaving the axis tangent to it
/// (its second control point on the axis too) is refused though it touches only at its end.
fn touches_at_an_end(s: &Segment, side: f64, zone: f64) -> bool {
    match *s {
        Segment::Line { .. } => true,
        Segment::Arc { start, end, .. } => {
            (start.x.abs() <= zone || end.x.abs() <= zone) && inner_clearance(s, side) > zone
        }
        _ if s.is_general() => {
            let at = SegmentRef {
                in_loop: LoopId::Outer,
                segment: 0,
            };
            let Ok(c) = segment_nurbs(s, &|p: Point2| [p.x, p.y], at) else {
                return false;
            };
            let pts = c.points();
            let n = pts.len();
            let on = |p: &[f64; 2]| p[0].abs() <= zone;
            let off = |p: &[f64; 2]| side * p[0] > zone;
            let (Some(first), Some(last)) = (pts.first(), pts.last()) else {
                return false;
            };
            (on(first) || on(last))
                && (on(first) || off(first))
                && (on(last) || off(last))
                && pts.iter().take(n - 1).skip(1).all(off)
        }
        _ => false,
    }
}

/// The least distance from the axis (`x = 0`) that segment `s`, on the side `side` of it,
/// reaches strictly inside it, where that is nearer than both its ends: an arc's or circle's
/// nearest point. Infinite for a line, whose nearest point is an end.
fn inner_clearance(s: &Segment, side: f64) -> f64 {
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (first, last) = match sense {
                Sense::Forward => (start, end),
                Sense::Reversed => (end, start),
            };
            let r = 0.5 * (dist(first, centre) + dist(last, centre));
            let a0 = fmath::atan2(first.y - centre.y, first.x - centre.x);
            let sweep = ccw_sweep(first - centre, last - centre);
            let toward = if side > 0.0 { PI } else { 0.0 };
            if within(toward, a0, sweep) {
                side * centre.x - r
            } else {
                f64::INFINITY
            }
        }
        Segment::Circle { centre, radius, .. } => side * centre.x - radius,
        _ => f64::INFINITY,
    }
}

/// `s` with its ends moved by `snap` (an arc keeps its centre, an ellipse arc its ellipse,
/// a cubic, a hyperbola arc or a Bézier its inner control points).
fn snapped(s: &Segment, snap: impl Fn(Point2) -> Point2) -> Segment {
    match *s {
        Segment::Line { start, end } => Segment::line(snap(start), snap(end)),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => Segment::arc(centre, snap(start), snap(end), sense),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } => Segment::Ellipse {
            centre,
            major,
            ratio,
            start: snap(start),
            end: snap(end),
            sense,
        },
        Segment::Cubic { start, c1, c2, end } => Segment::cubic(snap(start), c1, c2, snap(end)),
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => Segment::Conic {
            start: snap(start),
            apex,
            end: snap(end),
            weight,
        },
        Segment::Bezier(b) => Segment::Bezier(
            b.reversed()
                .with_end(snap(b.start()))
                .reversed()
                .with_end(snap(b.end())),
        ),
        other => other,
    }
}

fn dist(p: Point2, q: Point2) -> f64 {
    fmath::hypot(p.x - q.x, p.y - q.y)
}

/// The counter-clockwise angle from `u` to `w`, in `(0, 2 pi]`.
pub(crate) fn ccw_sweep(u: Vec2, w: Vec2) -> f64 {
    let s = fmath::atan2(u.x * w.y - u.y * w.x, u.x * w.x + u.y * w.y);
    if s <= 0.0 { s + TAU } else { s }
}

/// Whether the direction at angle `phi` lies strictly inside the counter-clockwise arc from
/// angle `a0` over `sweep`.
fn within(phi: f64, a0: f64, sweep: f64) -> bool {
    let off = (phi - a0).rem_euclid(TAU);
    off > 0.0 && off < sweep
}

/// `p`, or where it is within `zone` of the axis the point of it at its height.
fn on_axis(p: Point2, zone: f64) -> Point2 {
    if p.x.abs() <= zone {
        Point2::new(0.0, p.y)
    } else {
        p
    }
}

const fn rising(up: bool) -> Sense {
    if up { Sense::Forward } else { Sense::Reversed }
}

/// The radius and sense of the cylinder the line from `p` to `q` sweeps in a meridian plane,
/// where its ends are at one radius within `zone`.
fn axial_line(p: Point2, q: Point2, side: f64, zone: f64) -> Option<(f64, Sense)> {
    let (rp, rq) = (side * p.x, side * q.x);
    ((rp - rq).abs() <= zone).then(|| (0.5 * (rp + rq), rising(q.y > p.y)))
}

impl Carry {
    /// Where the motion takes `p` (at angle zero) at the angle `t`.
    fn place(&self, p: Point3, t: f64) -> Point3 {
        let k = self.axis;
        let w = p - self.origin;
        let z = w.dot(k);
        let r = w - k * z;
        let (s, c) = fmath::sin_cos(t);
        let mut turned = r * c + k.cross(r) * s;
        if let Some(l) = &self.law {
            let e = self.radial;
            turned += (e * c + k.cross(e) * s) * l.offset(t);
        }
        self.origin + k * (z + self.lambda * t) + turned
    }

    /// `v` turned by the angle `t` about the axis.
    fn turn(&self, v: Vec3, t: f64) -> Vec3 {
        let k = self.axis;
        let (s, c) = fmath::sin_cos(t);
        v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c))
    }

    /// The radial direction at the angle `t`.
    fn radial_at(&self, t: f64) -> Vec3 {
        let (s, c) = fmath::sin_cos(t);
        self.radial * c + self.axis.cross(self.radial) * s
    }

    /// The frame of a meridian plane's cap at the angle `t`: its front facing back along the
    /// turn at the start, on along it at the `end`.
    fn cap_frame(&self, t: f64, end: bool) -> Option<Frame> {
        let radial = self.radial_at(t);
        let normal = if end {
            self.axis.cross(radial)
        } else {
            radial.cross(self.axis)
        };
        Frame::new(self.origin, normal, radial)
    }

    /// The cylinder of wall `wall` between stations `a` and `b`: a line along the axis
    /// where the law's offset is the same at both (the piece is within one stretch of it).
    fn cylinder(&self, wall: &WallPlan, a: f64, b: f64) -> Result<Option<Surface>, MakeError> {
        let Some((r, sense)) = wall.axial else {
            return Ok(None);
        };
        let d = match &self.law {
            None => 0.0,
            Some(l) => {
                let (d0, d1) = (l.offset(a), l.offset(b));
                if d0 != d1 {
                    return Ok(None);
                }
                d0
            }
        };
        let frame = Frame::new(self.origin, self.axis, self.radial)
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        Ok(Some(Surface::Cylinder(Cylinder::new(
            frame,
            Length::from_mm(r + d),
            sense,
        )?)))
    }

    /// A wall's profile at the angle `t`, over `[0, 1]`.
    fn profile(&self, form: &Form, t: f64) -> Result<Curve, MakeError> {
        Ok(match form {
            Form::Line { a, b } => {
                let (a, b) = (self.place(*a, t), self.place(*b, t));
                Curve::Line(Line::new(a, b - a)?)
            }
            Form::Nurbs(n) => {
                let pts = n
                    .points()
                    .iter()
                    .map(|&p| self.place(Point3::from_array(p), t).to_array())
                    .collect();
                let c = NurbsCurve::new(
                    n.knot_vector().clone(),
                    pts,
                    n.weights().map(<[f64]>::to_vec),
                )
                .map_err(CurveError::Nurbs)?;
                Curve::Nurbs(Arc::new(c))
            }
        })
    }
}

impl Plan {
    /// The screw's checks and its layout, or the layout of turns that meet.
    #[allow(clippy::too_many_lines)]
    fn decide(
        region: &Region,
        frame: &Frame,
        tilt: Option<Tilted>,
        motion: &Screw,
        cx: &mut Cx<'_>,
    ) -> Result<Planned, MakeError> {
        let doc = cx.doc;
        if region.resolution() != doc.resolution() {
            return Err(MakeError::Refused(Refusal::Resolution {
                region: region.resolution(),
                document: doc.resolution(),
            }));
        }
        let zone = doc.resolution().zone().mm();
        let Screw {
            pitch,
            turns,
            ref law,
        } = *motion;
        if !pitch.is_finite() {
            return Err(refused(ScrewFault::Pitch { pitch }));
        }
        if !(turns.is_finite() && turns > 0.0) {
            return Err(refused(ScrewFault::Turns { turns }));
        }
        if turns > Screw::MAX_TURNS {
            return Err(refused(ScrewFault::TooManyTurns { turns }));
        }
        let mut before = f64::NEG_INFINITY;
        for (index, p) in law.iter().enumerate() {
            let ok = p.turn.is_finite()
                && p.offset.is_finite()
                && p.turn >= 0.0
                && p.turn <= turns
                && p.turn > before;
            if !ok {
                return Err(refused(ScrewFault::Law { index }));
            }
            before = p.turn;
        }
        if pitch == 0.0 && law.iter().all(|p| p.offset == 0.0) {
            return Err(refused(ScrewFault::Pitch { pitch }));
        }
        // The law's least and greatest offsets (held beyond its ends, so these bound it).
        let first = law.first().map_or(0.0, |p| p.offset);
        let (least, most) = law.iter().fold((first, first), |(lo, hi), p| {
            (lo.min(p.offset), hi.max(p.offset))
        });

        let loops: Vec<_> = core::iter::once(region.outer())
            .chain(region.holes())
            .collect();
        let refs = |l: usize, i: usize| given_ref(region, l, i);
        let total = TAU * turns;
        let lift = |p: Point2| frame.origin() + *frame.x() * p.x + *frame.y() * p.y;
        let (origin, axis, radial, along, cap, sampled, touch) = if let Some(t) = tilt {
            if !law.is_empty() {
                return Err(refused(ScrewFault::LawAcross));
            }
            let a = across(&loops, &refs, frame, t, pitch, turns, zone)?;
            if a.touch.is_some() {
                // a pinch on a profile on the axis is not held yet: refused by name
                region.unpinched()?;
            }
            (
                t.origin,
                t.axis,
                a.radial,
                a.along,
                Some(a.cap),
                a.sampled,
                a.touch,
            )
        } else {
            // Which side of the axis the region is on, how near and far it reaches, and its
            // height along the axis.
            let mut reaches = Vec::with_capacity(loops.iter().map(|lp| lp.segments().len()).sum());
            let (mut h_lo, mut h_hi) = (f64::INFINITY, f64::NEG_INFINITY);
            let mut far = f64::MIN;
            for (l, lp) in loops.iter().enumerate() {
                for (i, s) in lp.segments().iter().enumerate() {
                    let at = refs(l, i);
                    let (Some(x), Some(y)) = (reach(s, 0, zone), reach(s, 1, zone)) else {
                        return Err(MakeError::Unsupported(Unsupported::Segment(at)));
                    };
                    h_lo = h_lo.min(y.0);
                    h_hi = h_hi.max(y.1);
                    far = far.max(x.1);
                    reaches.push((at, x, s));
                }
            }
            let side = if far > zone { 1.0 } else { -1.0 };
            let mut rho_max = 0.0_f64;
            let mut touched = false;
            for &(at, (lo, hi), s) in &reaches {
                let (near, out) = if side > 0.0 { (lo, hi) } else { (-hi, -lo) };
                if near + least <= zone {
                    // Touching the axis with no law: at an end, never inside an arc or circle
                    // nor across it.
                    if matches!(s, Segment::Circle { .. })
                        || !(near >= -zone
                            && least == 0.0
                            && most == 0.0
                            && law.iter().all(|p| p.offset == 0.0)
                            && touches_at_an_end(s, side, zone))
                    {
                        return Err(refused(ScrewFault::Axis { at }));
                    }
                    touched = true;
                }
                rho_max = rho_max.max(out);
            }
            if touched {
                // a pinch on a profile on the axis is not held yet: refused by name
                region.unpinched()?;
                axis_runs(&loops, &refs, zone)?;
            }
            if total * (rho_max + most) <= zone {
                return Err(refused(ScrewFault::Turns { turns }));
            }
            let height = h_hi - h_lo;
            if total >= TAU && height >= pitch.abs() - zone {
                if !law.is_empty() {
                    return Err(refused(ScrewFault::Coils { height, pitch }));
                }
                let carry = Carry {
                    origin: frame.origin(),
                    axis: *frame.y(),
                    radial: *frame.x() * side,
                    lambda: pitch / TAU,
                    law: None,
                };
                if let Some(m) = Meeting::new(region, frame, carry, side, (turns, rho_max), cx)? {
                    // a pinch in turns that meet is not held yet: refused by name
                    region.unpinched()?;
                    return Ok(Planned::Meeting(m));
                }
            }
            (
                frame.origin(),
                *frame.y(),
                *frame.x() * side,
                side > 0.0,
                None,
                false,
                None,
            )
        };
        // A line's wall is a cylinder where the line runs along the axis: in a meridian plane,
        // its ends at one radius; across the helix, its direction along the axis.
        let side = if along { 1.0 } else { -1.0 };
        // With no law offset the profile may touch the axis (module docs): an end within the
        // resolution of it is placed on it.
        // Across the helix (PF5007) a vertex within the zone of the axis is placed where the
        // axis meets the plane.
        let still = tilt.is_none() && law.iter().all(|p| p.offset == 0.0);
        let snap = |p: Point2| match touch {
            _ if still => on_axis(p, zone),
            Some((q, tol)) if dist(p, q) <= tol => q,
            _ => p,
        };
        let on = |p: Point2| (still && p.x == 0.0) || touch.is_some_and(|(q, _)| p == q);
        let axial = |p: Point2, q: Point2| -> Option<(f64, Sense)> {
            if tilt.is_none() {
                return axial_line(p, q, side, zone);
            }
            let (a, b) = (lift(p), lift(q));
            let d = b - a;
            let dk = d.dot(axis);
            let rho = |x: Point3| {
                let w = x - origin;
                (w - axis * w.dot(axis)).length()
            };
            ((d - axis * dk).length() <= zone).then(|| (0.5 * (rho(a) + rho(b)), rising(dk > 0.0)))
        };
        // An arc's wall is a cylinder where the arc is centred on the axis in a plane square to
        // it (across the helix only; PF1756): the motion turns the arc along its own circle
        // while it rises, so every point stays at the arc's radius. The cylinder's front is
        // the sweep's, `S_u x S_v`: with `S_u = k x w + lambda k` and the arc's tangent
        // `sigma s k x w` (`sigma` the plane's normal along the axis, `s` the arc's sense as
        // the generator runs), that is `-lambda sigma s w`, outward where `lambda sigma s < 0`.
        // Square to the axis within the resolution over the arc: its points' distances from
        // the axis stay within the zone of `r` (`r` times the lean).
        let lean = frame.z().cross(axis).length();
        let sigma = frame.z().dot(axis).signum();
        let lambda = pitch / TAU;
        let round = |c: Point2, r: f64, sense: Sense| -> Option<(f64, Sense)> {
            let w = lift(c) - origin;
            if tilt.is_none() || r * lean > zone || (w - axis * w.dot(axis)).length() > zone {
                return None;
            }
            Some((r, rising(lambda * sigma * sense.sign() < 0.0)))
        };
        let law = if law.is_empty() {
            None
        } else {
            Some(
                RadialLaw::new(
                    radial,
                    law.iter().map(|p| TAU * p.turn).collect(),
                    law.iter().map(|p| p.offset).collect(),
                )
                .map_err(procedural)?,
            )
        };
        let turn = Extent1d::new(0.0, total).ok_or_else(|| refused(ScrewFault::Turns { turns }))?;
        let screw =
            scx_surface::Screw::new(origin, axis, pitch, turn, law.clone(), doc.resolution())
                .map_err(procedural)?;

        // The walls, in the order the generators run: the loop's own on the `+x` side, the
        // other way round (each segment reversed) on the `-x` side, so the front of the
        // sweep faces away from the solid either way.
        let mut plans = Vec::with_capacity(loops.len());
        let mut given = Vec::with_capacity(loops.len());
        for (l, lp) in loops.iter().enumerate() {
            let n = lp.segments().len();
            let mut out = Vec::with_capacity(n);
            let mut idx = Vec::with_capacity(n);
            for w in 0..n {
                let i = if side > 0.0 { w } else { n - 1 - w };
                let at = refs(l, i);
                let s = lp
                    .segments()
                    .get(i)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                out.push(wall(
                    &snapped(s, snap),
                    at,
                    along,
                    frame,
                    &lift,
                    &axial,
                    &round,
                    &on,
                )?);
                idx.push(at.segment);
            }
            plans.push(out);
            given.push(idx);
        }
        // The breaks: the turn's ends and the law's angles inside it, which are stations.
        let stations = screw.stations();
        let last = stations.len().saturating_sub(1);
        let mut breaks = BTreeSet::from([0, last]);
        if let Some(l) = &law {
            for &a in l.angles() {
                if let Some(i) = stations.iter().position(|&s| s == a) {
                    breaks.insert(i);
                }
            }
        }
        // Across the helix the motion may run along the profile: the walls then take their
        // meridian chart (`fold`).
        let folded = match tilt {
            Some(_) => fold::decide(&plans, origin, axis, pitch / TAU, *frame.z(), radial)?,
            None => None,
        };
        if folded.is_some() {
            // a pinch in the meridian chart is not held yet: refused by name
            region.unpinched()?;
        }
        Ok(Planned::Apart(Self {
            carry: Carry {
                origin,
                axis,
                radial,
                lambda: pitch / TAU,
                law,
            },
            motion: screw,
            loops: plans,
            given,
            breaks: breaks.into_iter().collect(),
            cap,
            sampled,
            zone,
            pinches: Pinches::of(region, along)?,
            fold: folded,
        }))
    }

    /// The station `i`'s angle.
    fn station(&self, i: usize) -> Result<f64, MakeError> {
        self.motion
            .stations()
            .get(i)
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    fn wall(&self, l: usize, w: usize) -> Result<&WallPlan, MakeError> {
        self.loops
            .get(l)
            .and_then(|lp| lp.get(w))
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    fn count(&self, l: usize) -> usize {
        self.loops.get(l).map_or(0, Vec::len)
    }

    /// The stations every wall, and so every vertex's path, breaks at.
    fn breaks(&self) -> &[usize] {
        &self.breaks
    }
}

/// Segment `s`'s wall, its generator run along the loop (`along`, the `+x` side of a meridian
/// plane) or against it; `axial` gives a line's cylinder from its ends as the generator runs,
/// `round` an arc's or circle's from its centre, radius and sense, and `on` whether a point
/// is on the axis.
fn wall(
    s: &Segment,
    at: SegmentRef,
    along: bool,
    frame: &Frame,
    lift: &impl Fn(Point2) -> Point3,
    axial: &impl Fn(Point2, Point2) -> Option<(f64, Sense)>,
    round: &impl Fn(Point2, f64, Sense) -> Option<(f64, Sense)>,
    on: &impl Fn(Point2) -> bool,
) -> Result<WallPlan, MakeError> {
    let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
    match *s {
        Segment::Line { start, end } => {
            let (p, q) = if along { (start, end) } else { (end, start) };
            let (a, b) = (lift(p), lift(q));
            let on_axis = on(p) && on(q);
            Ok(WallPlan {
                generator: Curve::Line(Line::new(a, b - a)?),
                range: unit,
                form: Form::Line { a, b },
                start: a,
                axial: if on_axis { None } else { axial(p, q) },
                start_on_axis: on(p),
                on_axis,
            })
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (p, q, sense) = if along {
                (start, end, sense)
            } else {
                (end, start, sense.reversed())
            };
            let arc = arc_nurbs(centre, p, q, sense, lift)?;
            Ok(WallPlan {
                generator: Curve::Nurbs(Arc::new(arc.clone())),
                range: unit,
                form: Form::Nurbs(arc),
                start: lift(p),
                axial: round(centre, 0.5 * (dist(p, centre) + dist(q, centre)), sense),
                start_on_axis: on(p),
                on_axis: false,
            })
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let sense = if along { sense } else { sense.reversed() };
            let o = lift(centre);
            let cf = Frame::new(o, *frame.z(), seam_axis(*frame.x(), *frame.y(), seam))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            let circle = Circle::new(cf, Length::from_mm(radius), sense)?;
            let a = *cf.x() * radius;
            let b = *cf.y() * (radius * sense.sign());
            let range = Extent1d::new(0.0, TAU).ok_or(MakeError::Defect(Defect::Interval))?;
            Ok(WallPlan {
                generator: Curve::Circle(circle),
                range,
                form: Form::Nurbs(circle_nurbs(o, a, b)?),
                start: o + a,
                axial: round(centre, radius, sense),
                start_on_axis: false,
                on_axis: false,
            })
        }
        // An ellipse arc, a cubic, a hyperbola arc or a Bézier: its exact NURBS form (PF1045).
        // It touches the axis only at an end (`touches_at_an_end`), snapped onto it.
        _ => {
            let s = if along { *s } else { s.reversed() };
            let curve = unit_domain(segment_nurbs(&s, &|p| lift(p).to_array(), at)?)?;
            Ok(WallPlan {
                generator: Curve::Nurbs(Arc::new(curve.clone())),
                range: unit,
                form: Form::Nurbs(curve),
                start: lift(s.start()),
                axial: None,
                start_on_axis: on(s.start()),
                on_axis: false,
            })
        }
    }
}

/// `c` over `[0, 1]`, every wall's profile parameter: its knots scaled, the same curve.
fn unit_domain(c: NurbsCurve<3>) -> Result<NurbsCurve<3>, MakeError> {
    let d = c.domain();
    let (lo, span) = (d.min(), d.max() - d.min());
    if lo == 0.0 && span == 1.0 {
        return Ok(c);
    }
    let knots = c.knots().iter().map(|&k| (k - lo) / span).collect();
    let k = KnotVector::new(c.degree(), knots)
        .map_err(|e| MakeError::Defect(Defect::Curve(CurveError::Nurbs(e))))?;
    NurbsCurve::new(k, c.points().to_vec(), c.weights().map(<[f64]>::to_vec))
        .map_err(|e| MakeError::Defect(Defect::Curve(CurveError::Nurbs(e))))
}

fn nurbs(knots: Vec<f64>, pts: &[Point3], w: Vec<f64>) -> Result<NurbsCurve<3>, MakeError> {
    let k = KnotVector::new(2, knots)
        .map_err(|e| MakeError::Defect(Defect::Curve(CurveError::Nurbs(e))))?;
    NurbsCurve::new(k, pts.iter().map(|p| p.to_array()).collect(), Some(w))
        .map_err(|e| MakeError::Defect(Defect::Curve(CurveError::Nurbs(e))))
}

/// The arc about `c` from `p` to `q` in `sense`, lifted to space: rational quadratic pieces
/// of equal angle, at most a quarter turn each, over `[0, 1]`, its ends `p` and `q`
/// exactly.
pub(crate) fn arc_nurbs(
    c: Point2,
    p: Point2,
    q: Point2,
    sense: Sense,
    lift: &impl Fn(Point2) -> Point3,
) -> Result<NurbsCurve<3>, MakeError> {
    let r = 0.5 * (dist(p, c) + dist(q, c));
    let a0 = fmath::atan2(p.y - c.y, p.x - c.x);
    let ccw = ccw_sweep(p - c, q - c);
    let sweep = match sense {
        Sense::Forward => ccw,
        // A whole circle (`p` is `q`) turns clockwise as far.
        Sense::Reversed if ccw == TAU => -TAU,
        Sense::Reversed => ccw - TAU,
    };
    let n = ((sweep.abs() / FRAC_PI_2) - 1e-9).ceil().max(1.0) as usize;
    let d = sweep / n as f64;
    let h = fmath::cos(0.5 * d);
    let at = |a: f64, s: f64| {
        let (sn, cs) = fmath::sin_cos(a);
        lift(Point2::new(c.x + s * cs, c.y + s * sn))
    };
    let mut knots = vec![0.0; 3];
    let mut pts = Vec::with_capacity(2 * n + 1);
    let mut w = Vec::with_capacity(2 * n + 1);
    for i in 0..n {
        let a = a0 + d * i as f64;
        pts.push(if i == 0 { lift(p) } else { at(a, r) });
        w.push(1.0);
        pts.push(at(a + 0.5 * d, r / h));
        w.push(h);
        if i > 0 {
            let k = i as f64 / n as f64;
            knots.extend([k, k]);
        }
    }
    pts.push(lift(q));
    w.push(1.0);
    knots.extend([1.0; 3]);
    nurbs(knots, &pts, w)
}

/// The circle `o + a cos + b sin` as its four standard rational quarter arcs over `[0, 1]`:
/// a procedural sweep's own form of a circle generator, the parameter its quarter-arc one.
pub(crate) fn circle_nurbs(o: Point3, a: Vec3, b: Vec3) -> Result<NurbsCurve<3>, MakeError> {
    let cs = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    let pts: Vec<Point3> = cs.iter().map(|&(c, s)| o + a * c + b * s).collect();
    let w = (0..9)
        .map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
        .collect();
    let knots = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    nurbs(knots, &pts, w)
}

/// The body being written from a plan.
struct Build<'p, 'd> {
    plan: &'p Plan,
    asm: Assembly<'d>,
    /// By `(loop, wall, station)`: the vertex at the start of a wall's profile.
    vertices: BTreeMap<(usize, usize, usize), VertexId>,
    /// By `(loop, wall, station)`: a wall's profile placed at a station, running with its
    /// generator.
    profiles: BTreeMap<(usize, usize, usize), EdgeId>,
    /// By `(loop, wall)`: the path of the wall's first vertex, its edges by the station
    /// each starts at, with the station it ends at.
    paths: BTreeMap<(usize, usize), BTreeMap<usize, (EdgeId, usize)>>,
    axis: AxisRun,
}

/// The stretch of the axis on a body's boundary.
#[derive(Default)]
struct AxisRun {
    /// Its vertices by height, rising: wherever a path along it or a cap's edge on it ends.
    points: Vec<(f64, VertexId)>,
    /// By the index of its lower end in `points`: the edge up to the next.
    edges: BTreeMap<usize, EdgeId>,
}

impl AxisRun {
    /// The run of `carry`'s axis cut at `heights`, those within `zone` of one another made
    /// one midway between them.
    fn new(
        mut heights: Vec<f64>,
        carry: &Carry,
        zone: f64,
        asm: &mut Assembly<'_>,
    ) -> Result<Self, MakeError> {
        heights.sort_by(f64::total_cmp);
        let mut points = Vec::new();
        let mut rest = heights.as_slice();
        while let Some(&low) = rest.first() {
            let (one, above) = rest.split_at(rest.partition_point(|&h| h - low <= zone));
            let h = low.midpoint(one.last().copied().unwrap_or(low));
            points.push((h, asm.vertex(carry.origin + carry.axis * h)?));
            rest = above;
        }
        Ok(Self {
            points,
            edges: BTreeMap::new(),
        })
    }

    /// The index in `points` of the height `h`.
    fn index(&self, h: f64, zone: f64) -> Result<usize, MakeError> {
        let i = self.points.partition_point(|&(a, _)| a < h);
        [i.checked_sub(1), Some(i)]
            .into_iter()
            .flatten()
            .filter_map(|j| self.points.get(j).map(|&(a, _)| (j, (a - h).abs())))
            .filter(|&(_, d)| d <= zone)
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(j, _)| j)
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    /// The vertex at the height `h`.
    fn vertex(&self, h: f64, zone: f64) -> Result<VertexId, MakeError> {
        self.points
            .get(self.index(h, zone)?)
            .map(|&(_, v)| v)
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    /// The edges from height `from` to height `to`, in order, each with its sense that way
    /// and its interval.
    fn run(
        &mut self,
        from: f64,
        to: f64,
        carry: &Carry,
        zone: f64,
        asm: &mut Assembly<'_>,
    ) -> Result<Vec<(EdgeId, Sense, Extent1d)>, MakeError> {
        let (a, b) = (self.index(from, zone)?, self.index(to, zone)?);
        let sense = rising(a < b);
        let mut out = Vec::with_capacity(a.abs_diff(b));
        for j in a.min(b)..a.max(b) {
            let (&(h0, v0), &(h1, v1)) = self
                .points
                .get(j)
                .zip(self.points.get(j + 1))
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let interval = Extent1d::new(h0, h1).ok_or(MakeError::Defect(Defect::Interval))?;
            let e = if let Some(&e) = self.edges.get(&j) {
                e
            } else {
                let line = Line::new(carry.origin, carry.axis)?;
                let e = asm.edge(Curve::Line(line), interval, [v0, v1])?;
                self.edges.insert(j, e);
                e
            };
            out.push((e, sense, interval));
        }
        if a > b {
            out.reverse();
        }
        Ok(out)
    }

    /// The path of the point at height `z` of the axis (at angle zero) from height `from` to
    /// height `to` of it: `u = (h - z) / lambda`, as on the axis the motion has no law and
    /// rises. The run's two ends take the `u` of `from` and `to` themselves, which their
    /// vertices may stand off by up to the zone, so the uses fill the wall's turn. Where both
    /// are one vertex the path is a collapsed edge of the wall's own.
    #[allow(clippy::too_many_arguments)]
    fn path(
        &mut self,
        z: f64,
        from: f64,
        to: f64,
        carry: &Carry,
        zone: f64,
        asm: &mut Assembly<'_>,
    ) -> Result<Vec<PathUse>, MakeError> {
        let du = 1.0 / carry.lambda;
        let run = self.run(from, to, carry, zone, asm)?;
        let Some(last) = run.len().checked_sub(1) else {
            let [u0, u1] = [from, to].map(|h| (h - z) * du);
            return Ok(vec![PathUse {
                edge: asm.collapsed(self.vertex(from, zone)?)?,
                sense: Sense::Forward,
                interval: Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?,
                u0,
                du: u1 - u0,
                row: false,
            }]);
        };
        Ok(run
            .into_iter()
            .enumerate()
            .map(|(i, (edge, sense, interval))| {
                let mut ends = [interval.min(), interval.max()];
                if sense == Sense::Reversed {
                    ends.reverse();
                }
                let [h0, h1] = ends;
                let u0 = (if i == 0 { from } else { h0 } - z) * du;
                let u1 = (if i == last { to } else { h1 } - z) * du;
                let du = (u1 - u0) / (h1 - h0);
                PathUse {
                    edge,
                    sense,
                    interval,
                    u0: u0 - h0 * du,
                    du,
                    row: false,
                }
            })
            .collect())
    }
}

/// One edge of a vertex's path, used as the turn runs: its sense that way, its interval,
/// and its parameter's `u` on the wall's surface, `u0 + du s`. A collapsed edge's interval is
/// `[0, 1]`. `row`: the edge is the screw's net row through the vertex ([`Screw::path`]),
/// within the walls' net bound of their definitions (PF2389), not a line on the axis.
#[derive(Debug, Clone, Copy)]
struct PathUse {
    edge: EdgeId,
    sense: Sense,
    interval: Extent1d,
    u0: f64,
    du: f64,
    row: bool,
}

impl PathUse {
    /// The use on a wall's surface along `v` (0 the bottom, 1 the top), run with the turn
    /// or against it; a net row's use records `row_bound`, the wall's net bound
    /// ([`scx_surface::Procedural::row_record`]): the wall is read by its definition.
    fn on_wall(self, v: f64, with: bool, row_bound: &Arc<Recorded>) -> Result<EdgeUse, MakeError> {
        let curve = Line2::new(Point2::new(self.u0, v), Vec2::new(self.du, 0.0))?;
        let sense = if with {
            self.sense
        } else {
            self.sense.reversed()
        };
        let mut u = EdgeUse::new(
            self.edge,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Line(curve),
                interval: self.interval,
            },
        );
        if self.row {
            u.bound = Some(Arc::clone(row_bound));
        }
        Ok(u)
    }
}

/// The procedural sweep of `wall`'s generator by `motion`.
fn swept(wall: &WallPlan, motion: &scx_surface::Screw) -> Result<Arc<Procedural>, MakeError> {
    let s = Sweep::new(&wall.generator, wall.range, motion.clone())
        .and_then(Procedural::new)
        .map_err(procedural)?;
    Ok(Arc::new(s))
}

/// The edges round a wall's face over the turn `[ta, tb]`: its uv rectangle's sides.
struct WallSides {
    turn: [f64; 2],
    /// The paths of the generator's first and last ends, as the turn runs.
    bottom: Vec<PathUse>,
    top: Vec<PathUse>,
    /// The profiles at `ta` and `tb`, over `[0, 1]`, with their senses along the generator.
    left: (EdgeId, Sense),
    right: (EdgeId, Sense),
}

impl WallSides {
    fn on_cylinder(&self, cyl: Surface, asm: &mut Assembly<'_>) -> Result<FaceId, MakeError> {
        let mut uses: Vec<(EdgeId, Sense)> =
            self.bottom.iter().map(|p| (p.edge, p.sense)).collect();
        uses.push(self.right);
        uses.extend(self.top.iter().rev().map(|p| (p.edge, p.sense.reversed())));
        uses.push((self.left.0, self.left.1.reversed()));
        asm.face(cyl, &[uses])
    }

    /// The rectangle `[ta, tb] x [0, 1]` counter-clockwise in the sweep's uv.
    fn on_sweep(&self, wall: Arc<Procedural>, asm: &mut Assembly<'_>) -> Result<FaceId, MakeError> {
        let [ta, tb] = self.turn;
        let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
        let profile = |u: f64, (edge, sense): (EdgeId, Sense), with: bool| {
            let line = match sense {
                Sense::Forward => Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0))?,
                Sense::Reversed => Line2::new(Point2::new(u, 1.0), Vec2::new(0.0, -1.0))?,
            };
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: unit,
            };
            let sense = if with { sense } else { sense.reversed() };
            Ok::<_, MakeError>(EdgeUse::new(edge, sense, geom))
        };
        let row_bound = Arc::new(
            wall.row_record()
                .ok_or_else(|| procedural(ProceduralError::NotFinite))?,
        );
        let mut uses = Vec::with_capacity(self.bottom.len() + self.top.len() + 2);
        for p in &self.bottom {
            uses.push(p.on_wall(0.0, true, &row_bound)?);
        }
        uses.push(profile(tb, self.right, true)?);
        for p in self.top.iter().rev() {
            uses.push(p.on_wall(1.0, false, &row_bound)?);
        }
        uses.push(profile(ta, self.left, false)?);
        asm.face_records(Surface::Procedural(wall), vec![LoopRecord::new(uses)])
    }
}

impl Build<'_, '_> {
    /// The height along the axis that the start of wall `w` reaches at station `i`, when it
    /// is on the axis.
    fn axis_height(&self, l: usize, w: usize, i: usize) -> Result<Option<f64>, MakeError> {
        let plan = self.plan;
        let wall = plan.wall(l, w % plan.count(l).max(1))?;
        if !wall.start_on_axis {
            return Ok(None);
        }
        let z = (wall.start - plan.carry.origin).dot(plan.carry.axis);
        Ok(Some(z + plan.carry.lambda * plan.station(i)?))
    }

    /// The vertices on the axis: every height a path along it breaks at, those within the
    /// zone of one another made one.
    fn axis_points(&mut self) -> Result<(), MakeError> {
        let plan = self.plan;
        let mut heights = Vec::new();
        for l in 0..plan.loops.len() {
            for w in 0..plan.count(l) {
                if !plan.wall(l, w)?.start_on_axis {
                    continue;
                }
                for &i in plan.breaks() {
                    if let Some(h) = self.axis_height(l, w, i)? {
                        heights.push(h);
                    }
                }
            }
        }
        self.axis = AxisRun::new(heights, &plan.carry, plan.zone, &mut self.asm)?;
        Ok(())
    }

    fn vertex(&mut self, l: usize, w: usize, i: usize) -> Result<VertexId, MakeError> {
        // a pinch's vertex is shared by every wall through it
        let (l, w) = self.plan.pinches.key(l, w % self.plan.count(l).max(1));
        if let Some(&v) = self.vertices.get(&(l, w, i)) {
            return Ok(v);
        }
        if let Some(h) = self.axis_height(l, w, i)? {
            let v = self.axis.vertex(h, self.plan.zone)?;
            self.vertices.insert((l, w, i), v);
            return Ok(v);
        }
        let t = self.plan.station(i)?;
        let p = self.plan.carry.place(self.plan.wall(l, w)?.start, t);
        let v = self.asm.vertex(p)?;
        self.vertices.insert((l, w, i), v);
        Ok(v)
    }

    /// Wall `w`'s profile at station `i`.
    fn profile(&mut self, l: usize, w: usize, i: usize) -> Result<EdgeId, MakeError> {
        if let Some(&e) = self.profiles.get(&(l, w, i)) {
            return Ok(e);
        }
        let t = self.plan.station(i)?;
        let ends = [self.vertex(l, w, i)?, self.vertex(l, w + 1, i)?];
        let curve = self.plan.carry.profile(&self.plan.wall(l, w)?.form, t)?;
        let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
        let e = self.asm.edge(curve, unit, ends)?;
        self.profiles.insert((l, w, i), e);
        Ok(e)
    }

    /// The path edges of vertex `w` from station `a` to station `b`, in order. A vertex on
    /// the axis rises along it: its edges are the axis's, their parameter its height.
    fn path(&mut self, l: usize, w: usize, a: usize, b: usize) -> Result<Vec<PathUse>, MakeError> {
        // a pinch's path is shared by every wall through it
        let (l, w) = self.plan.pinches.key(l, w % self.plan.count(l).max(1));
        if let (Some(ha), Some(hb)) = (self.axis_height(l, w, a)?, self.axis_height(l, w, b)?) {
            let plan = self.plan;
            let z = (plan.wall(l, w)?.start - plan.carry.origin).dot(plan.carry.axis);
            let (carry, zone) = (&plan.carry, plan.zone);
            return self.axis.path(z, ha, hb, carry, zone, &mut self.asm);
        }
        if !self.paths.contains_key(&(l, w)) {
            let plan = self.plan;
            let row = plan
                .motion
                .path(plan.wall(l, w)?.start)
                .map_err(procedural)?;
            let row = Curve::Nurbs(Arc::new(row));
            let breaks = plan.breaks();
            let mut edges = BTreeMap::new();
            for pair in breaks.windows(2) {
                let &[i, j] = pair else { continue };
                let ends = [self.vertex(l, w, i)?, self.vertex(l, w, j)?];
                let interval = Extent1d::new(plan.station(i)?, plan.station(j)?)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                let e = self.asm.edge(row.clone(), interval, ends)?;
                edges.insert(i, (e, j));
            }
            self.paths.insert((l, w), edges);
        }
        let edges = self
            .paths
            .get(&(l, w))
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let mut out = Vec::new();
        let mut at = a;
        while at < b {
            let &(e, next) = edges.get(&at).ok_or(MakeError::Defect(Defect::Interval))?;
            let interval = Extent1d::new(self.plan.station(at)?, self.plan.station(next)?)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            out.push(PathUse {
                edge: e,
                sense: Sense::Forward,
                interval,
                u0: 0.0,
                du: 1.0,
                row: true,
            });
            at = next;
        }
        Ok(out)
    }

    /// Every wall's faces, `[loop][given segment][piece]`.
    fn walls(&mut self) -> Result<Vec<Vec<Vec<FaceId>>>, MakeError> {
        let plan = self.plan;
        let mut made = Vec::with_capacity(plan.loops.len());
        for l in 0..plan.loops.len() {
            made.push(
                (0..plan.count(l))
                    .map(|w| self.wall_faces(l, w))
                    .collect::<Result<Vec<_>, _>>()?,
            );
        }
        self.pinch_fins(&made)?;
        let mut out = Vec::with_capacity(plan.loops.len());
        for (l, walls) in made.into_iter().enumerate() {
            let n = plan.count(l);
            let mut faces = vec![Vec::new(); n];
            for (w, pieces) in walls.into_iter().enumerate() {
                let given = plan
                    .given
                    .get(l)
                    .and_then(|g| g.get(w))
                    .copied()
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                if let Some(slot) = faces.get_mut(given) {
                    *slot = pieces;
                }
            }
            out.push(faces);
        }
        Ok(out)
    }

    /// Puts the fins of each pinch's path edges in the radial order the plan read off the
    /// region ([`Pinches`]): along each surface piece, the piece's face of every wall through
    /// the pinch. `made` holds each wall's faces by piece, `[loop][wall][piece]`.
    fn pinch_fins(&mut self, made: &[Vec<Vec<FaceId>>]) -> Result<(), MakeError> {
        let plan = self.plan;
        for ((kl, kw), rays) in &plan.pinches.fins {
            let edges: Vec<EdgeId> = self
                .paths
                .get(&(*kl, *kw))
                .ok_or(MakeError::Defect(Defect::Interval))?
                .values()
                .map(|&(e, _)| e)
                .collect();
            for (piece, &edge) in edges.iter().enumerate() {
                let fins = rays
                    .iter()
                    .map(|&(l, w, sense)| {
                        let face = *made
                            .get(l)
                            .and_then(|walls| walls.get(w))
                            .and_then(|pieces| pieces.get(piece))
                            .ok_or(MakeError::Defect(Defect::Interval))?;
                        Ok(Fin { face, sense })
                    })
                    .collect::<Result<Vec<_>, MakeError>>()?;
                self.asm.set_fins(edge, fins)?;
            }
        }
        Ok(())
    }

    /// Wall `w`'s faces along the turn.
    fn wall_faces(&mut self, l: usize, w: usize) -> Result<Vec<FaceId>, MakeError> {
        let plan = self.plan;
        let wall = plan.wall(l, w)?;
        if wall.on_axis {
            return Ok(Vec::new());
        }
        let breaks = plan.breaks();
        let mut sweep: Option<Arc<Procedural>> = None;
        let mut out = Vec::with_capacity(breaks.len().saturating_sub(1));
        for pair in breaks.windows(2) {
            let &[a, b] = pair else { continue };
            let (ta, tb) = (plan.station(a)?, plan.station(b)?);
            let bottom = self.path(l, w, a, b)?;
            let top = self.path(l, w + 1, a, b)?;
            let right = self.profile(l, w, b)?;
            let left = self.profile(l, w, a)?;
            let sides = WallSides {
                turn: [ta, tb],
                bottom,
                top,
                left: (left, Sense::Forward),
                right: (right, Sense::Forward),
            };
            if let Some(cyl) = plan.carry.cylinder(wall, ta, tb)? {
                out.push(sides.on_cylinder(cyl, &mut self.asm)?);
                continue;
            }
            let surface = if let Some(s) = &sweep {
                s.clone()
            } else {
                let s = swept(wall, &plan.motion)?;
                sweep = Some(s.clone());
                s
            };
            out.push(sides.on_sweep(surface, &mut self.asm)?);
        }
        Ok(out)
    }

    /// The cap at the turn's start (`end` false) or its end: the region placed there, in
    /// the meridian plane, its front facing back along the turn at the start and on along
    /// it at the end.
    fn cap(&mut self, end: bool) -> Result<FaceId, MakeError> {
        let plan = self.plan;
        let i = if end {
            plan.breaks().last().copied().unwrap_or(0)
        } else {
            0
        };
        let t = plan.station(i)?;
        let frame = if let Some(cap) = plan.cap {
            // Across the helix: the region's plane carried by the motion (the law moves it
            // without turning it).
            let normal = plan.carry.turn(cap.normal, t) * if end { -1.0 } else { 1.0 };
            Frame::new(
                plan.carry.place(cap.origin, t),
                normal,
                plan.carry.turn(cap.x, t),
            )
        } else {
            plan.carry.cap_frame(t, end)
        }
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        // Seen from the start cap's front the half-plane's `(rho, h)` turn
        // counter-clockwise, so its loops run with the generators; the end cap's against.
        let mut loops = Vec::with_capacity(plan.loops.len());
        if let Some(walks) = &plan.pinches.walks {
            // Pinched: the region's walks, each a loop of the cap (no wall is on the axis).
            for walk in walks {
                let mut uses = walk
                    .iter()
                    .map(|&(l, w)| Ok((self.profile(l, w, i)?, Sense::Forward)))
                    .collect::<Result<Vec<_>, MakeError>>()?;
                if end {
                    uses.reverse();
                    for u in &mut uses {
                        u.1 = u.1.reversed();
                    }
                }
                loops.push(uses);
            }
            return self.asm.face(Surface::Plane(Plane::new(frame)), &loops);
        }
        for l in 0..plan.loops.len() {
            let mut uses = Vec::with_capacity(plan.count(l));
            for w in 0..plan.count(l) {
                if plan.wall(l, w)?.on_axis {
                    // A line on the axis: the stretch of it between its ends there.
                    let (Some(from), Some(to)) =
                        (self.axis_height(l, w, i)?, self.axis_height(l, w + 1, i)?)
                    else {
                        return Err(MakeError::Defect(Defect::Interval));
                    };
                    let run = self
                        .axis
                        .run(from, to, &plan.carry, plan.zone, &mut self.asm)?;
                    uses.extend(run.into_iter().map(|(e, s, _)| (e, s)));
                    continue;
                }
                uses.push((self.profile(l, w, i)?, Sense::Forward));
            }
            if end {
                uses.reverse();
                for u in &mut uses {
                    u.1 = u.1.reversed();
                }
            }
            loops.push(uses);
        }
        self.asm.face(Surface::Plane(Plane::new(frame)), &loops)
    }
}
