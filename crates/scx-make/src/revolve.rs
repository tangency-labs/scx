// Written for solidcorex. Apache-2.0.
//! The revolve: a planar region turned about an axis in its plane, one wall face per
//! segment of each loop (two where a segment touches the axis inside itself), and a planar
//! cap at each end of a partial turn (research 75 §3.6, Q3, Q10; task MK4). A run of arcs
//! of one circle that meet end to end is one segment here, so it turns to one wall (the
//! pin's `join_profile_arcs`, #18538; `arc_runs`).
//!
//! The region is in the frame's `x, y` plane and the axis is the frame's y axis through its
//! origin. A point `(x, y)` of the region is at radius `rho = |x|` and height `h = y`; the
//! turn is right-handed about the axis, from the region's own plane at angle zero.
//!
//! - **Built exactly, chosen before building** (75 R4, R5). A line revolves to a plane
//!   normal to the axis when its ends' heights are within the resolution of each other
//!   (the plane snap rule, Q10), to a cylinder when their radii are, and otherwise to a
//!   cone however low; an arc revolves to a sphere when its centre is on the axis, a ring
//!   torus when its circle stays off the axis, and a horn torus when its circle touches the
//!   axis. An arc whose circle crosses the axis outside the arc (a spindle torus's outer
//!   part), or that ends on the axis beside the touch, revolves to the exact procedural
//!   revolution of the arc, as an ellipse arc does. A circle that misses touching the axis by
//!   up to the resolution is made to touch it only where the arc comes by that place.
//!   An ellipse arc revolves to the exact procedural revolution of the ellipse itself: a
//!   spheroid when the ellipse is about an axis of its own (its centre on the axis and a
//!   semi-axis along it), otherwise a general surface of revolution; every edge is a line
//!   in its `(u, v)` and its pcurves are written out, not fitted. A cubic Bezier segment (row
//!   `PT1004`, the pin's revolve of a B-spline profile), a hyperbola and a Bezier of higher
//!   degree (row `PF1274`, the pin's conic and B-spline profiles) revolve the same way, the
//!   exact procedural revolution of the curve, its generator parameter `[0, 1]`; one whose
//!   control polygon's inner points reach the axis (a tangent touch) is
//!   [`Unsupported::Segment`]; an end on the axis is a pole, as an ellipse arc's is. An
//!   ellipse that touches the axis inside itself, or leaves it tangent at an end, is
//!   [`Unsupported::EllipseTouch`].
//! - **Poles.** A profile vertex on the axis is one vertex of the body: each face round it
//!   (a cone's apex, a sphere's or a horn torus's pole) has its own collapsed edge there,
//!   and a plane's loop passes through it. A segment along the axis is no face; its line is
//!   shared by the two caps of a partial turn.
//! - **Touches and crossings** (Q3). An arc whose circle touches the axis inside the arc
//!   (a horn torus) is split at the touch, which is a pole vertex of both pieces; a whole
//!   circle touching the axis is seamed at the touch instead, so its one face has a pole at
//!   each end. A profile that reaches more than the resolution across the axis crosses it
//!   and is [`Refusal::CrossesAxis`].
//! - **Faces.** Every wall's front faces away from the solid. The loops are given in the
//!   orientation the front needs and the writer gives each use its exact pcurve.

use core::f64::consts::{FRAC_PI_2, PI, TAU};
use scx_brep::op::{Cx, Removed};
use std::collections::BTreeMap;

use scx_brep::{Document, EdgeId, EdgeUse, FaceId, LoopRecord, ShellId, UseGeom, VertexId};
use scx_curve::arcs::Arcs;
use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, Line2};
use scx_num::certified::gamma;
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{LoopId, MAX_BEZIER_CTRL, Polycurve, Region, Segment, SegmentRef};
use scx_surface::{
    Cone, Cylinder, Plane, Procedural, ProceduralError, Revolution, Sphere, Surface, SurfaceError,
    Torus,
};
use std::sync::Arc;

use crate::Made;
use crate::arc_runs;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{Arcs as ArcRuns, general_reach};
use crate::flat_side::{Slid, Turned, ends_slid, flattened, lies_flat, onto_axis, sizes, touches};

/// How far a revolve turns about its axis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Turn {
    /// The whole turn: a closed solid with no caps.
    Full,
    /// From angle `from` to angle `to` (radians, right-handed about the axis, zero at the
    /// region's own plane), `from < to` and less than a whole turn apart.
    Partial {
        /// The start cap's angle.
        from: f64,
        /// The end cap's angle.
        to: f64,
    },
}

/// What one profile segment revolved to.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Wall {
    /// The segment lies on the axis: it sweeps no face.
    OnAxis,
    /// The segment's faces lie inside the rest of the body and are not faces of it: a
    /// sweep's bend side past the bend's axis buried by the stretches either side (module
    /// `sweep::bent`), or a wall the union of a sweep's parts leaves no face of (the inner
    /// walls round a closed path whose sides meet, module `sweep::cornered`). A revolve
    /// itself never names one.
    Buried,
    /// The segment's one face.
    Face(FaceId),
    /// The segment touches the axis inside itself and is split there: the face of the part
    /// from its start (as given) to the touch, and of the part from the touch to its end. Or
    /// the two faces left of a sweep's wall that a bend's axis cuts (module `sweep::bent`, the
    /// side nearer the path first) or another leg runs through (modules `sweep::cornered` and
    /// `sweep::ends`), whose order then says nothing of where the two lie.
    Split {
        /// The part from the segment's start to the touch.
        before: FaceId,
        /// The part from the touch to the segment's end.
        after: FaceId,
    },
    /// More than two faces: a sweep's bend cut (module `sweep::bent`) leaves the segment in
    /// pieces on a side, each piece its own face named by the segment, as the pin's
    /// `smlib_sweeps::halves_across` names each piece of the cut by the profile piece it lies
    /// on (any number of faces a segment); the side nearer the path first, each side's in the
    /// order its loop runs. Or a segment the region holds as several pieces
    /// ([`scx_planar::SourceMap`]) whose walls are not one: two faces or more, first to last as
    /// the segment was given, from a revolve too. Or what other legs of a sweep's path leave of
    /// a wall they run through (modules `sweep::cornered` and `sweep::ends`), in no order that
    /// says where each lies.
    Pieces(Vec<FaceId>),
}

impl Wall {
    /// The wall's faces in order: none on the axis or buried, the one face, a split's
    /// `before` then `after`, or the pieces'.
    #[must_use]
    pub fn faces(&self) -> Vec<FaceId> {
        match self {
            Wall::OnAxis | Wall::Buried => Vec::new(),
            Wall::Face(f) => vec![*f],
            Wall::Split { before, after } => vec![*before, *after],
            Wall::Pieces(fs) => fs.clone(),
        }
    }

    /// How many [`Wall::faces`] gives.
    pub(crate) const fn count(&self) -> usize {
        match self {
            Wall::OnAxis | Wall::Buried => 0,
            Wall::Face(_) => 1,
            Wall::Split { .. } => 2,
            Wall::Pieces(fs) => fs.len(),
        }
    }
}

/// The faces of a [`revolve`], by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RevolveFaces {
    /// The cap at the turn's start, its front facing back along the turn; none for a full
    /// turn.
    pub start: Option<FaceId>,
    /// The cap at the turn's end; none for a full turn.
    pub end: Option<FaceId>,
    /// The wall of each segment, `[loop][segment]`: loop 0 is the outer loop and loop
    /// `1 + k` hole `k`, each segment at its index as given to [`Region::new`], whichever way
    /// the region turned the loop. The arcs of one run of a circle name the run's one wall.
    pub walls: Vec<Vec<Wall>>,
}

/// The faces of a [`revolve_sheet`]: its walls, as [`RevolveFaces::walls`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RevolveSheetFaces {
    /// The wall of each segment, `[loop][segment]`.
    pub walls: Vec<Vec<Wall>>,
}

/// Revolves `region`, placed in `frame`'s `x, y` plane, about `frame`'s y axis by `turn`:
/// a solid whose walls are the segments' surfaces of revolution and, for a partial turn,
/// whose caps are the region at each end.
///
/// The region lies on one side of the axis, touching it at most: a vertex, a segment or an
/// arc's inside point within the resolution of the axis is on it.
///
/// # Errors
///
/// - [`Unsupported::Profile`] ([`scx_planar::PlanarError::Pinched`]) for a region with a pinch
///   (`Region::with_pinches`), not held here yet.
/// - [`Refusal::Resolution`] when the region was built at a resolution other than `doc`'s.
/// - [`Refusal::Turn`] for a partial turn whose angles are not finite, not increasing, a
///   whole turn or more apart, or whose caps the region's farthest point does not take
///   more than the resolution apart (either way round).
/// - [`Refusal::CrossesAxis`] when the region reaches more than the resolution across the
///   axis, at the first segment that does.
/// - [`Unsupported::Segment`] for a segment kind other than a line, an arc, a circle, an
///   ellipse arc, or a cubic, hyperbola or Bezier whose inner control points are off the
///   axis, [`Unsupported::EllipseTouch`] for an ellipse, or an arc whose circle crosses the
///   axis outside it, that touches the axis, and [`Unsupported::SpindleTorus`] for a whole
///   circle that crosses it.
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
pub fn revolve(
    region: &Region,
    frame: &Frame,
    turn: Turn,
    cx: &mut Cx<'_>,
) -> Result<Made<RevolveFaces>, MakeError> {
    revolve_arcs_joined(region, &[], frame, turn, cx)
}

/// [`revolve`] with the region's segments known by the curves they were drawn as, each arc
/// turned as a wall of its own (the pin's `Brep::revolve`, which SolidCraft calls for its
/// revolve, row PF4679): `joins[l][i]` where segment `i` of loop `l` (numbered as in
/// [`RevolveFaces::walls`], as given to [`Region::new`]) goes on the curve of segment `i - 1`
/// (a loop's first on its last), as the pieces of one ellipse or spline do. A missing entry
/// is `false`. [`revolve_arcs_joined`] also joins the runs of arcs of one circle.
///
/// Each run of segments of one curve turns as one wall, the run cut where the pin's revolve
/// cuts it (`cut_where_pin_parts` with lines parted: kept only between free-form pieces of
/// one degree that go on smoothly; a line, an arc or a circle turns as its own wall): the
/// exact procedural revolution of the one B-spline the run's pieces are
/// ([`joined_pieces`](crate::loft::joined_pieces), raised to the run's highest degree where
/// pieces differ), [`RevolveFaces::walls`] giving each segment its run's wall: the pin's
/// `ops::sweep::join_profile_pieces`, which SolidCraft's revolve joins its runs with
/// (`kernel::smlib_sweeps::revolution_curves`). A loop that is one run all round turns as its
/// two halves (two walls), so every wall has two ends.
///
/// # Errors
///
/// As [`revolve`]; [`Unsupported::Segment`] (at a run's first segment) for a run whose
/// B-spline's inner control points come within the resolution of the axis or cross it; and
/// the joining's refusals ([`MakeError::Loft`]) for a run whose pieces cannot be one
/// B-spline.
pub fn revolve_joined(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    turn: Turn,
    cx: &mut Cx<'_>,
) -> Result<Made<RevolveFaces>, MakeError> {
    revolve_joined_noted(
        region,
        joins,
        frame,
        turn,
        ArcRuns::AsGiven,
        Notes::Made,
        cx,
    )
    .map(|(made, _)| made)
}

/// [`revolve_joined`] with each run of arcs of one circle (one centre and sense, end to end)
/// turned as that circle's one exact wall (the pin's `join_profile_arcs`, #18538, its Revolve
/// feature's default; [`revolve`] does the same with no joins). [`RevolveFaces::walls`] still
/// names a wall for each segment as given: the arcs of one run name the run's wall. A run
/// whose joined arc would split at an axis touch, or not revolve, turns as its arcs.
///
/// # Errors
///
/// As [`revolve_joined`].
pub fn revolve_arcs_joined(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    turn: Turn,
    cx: &mut Cx<'_>,
) -> Result<Made<RevolveFaces>, MakeError> {
    revolve_joined_noted(region, joins, frame, turn, ArcRuns::Join, Notes::Made, cx)
        .map(|(made, _)| made)
}

/// Whose numbers say what the walls leave out or fill (PF7446, PF7684).
#[derive(Clone, Copy)]
pub(crate) enum Notes<'a> {
    /// The profile's own.
    Made,
    /// The caller's: its profile is one it moved and cut, whose numbers carry that rounding
    /// (`sweep::bent`, which knows the segments as drawn). It reads what the straight sides leave
    /// out itself; of the curved ones it says here how they were drawn. All of it is the caller's
    /// to record.
    Caller(&'a dyn AsDrawn),
}

/// How the curved sides of a profile its caller moved and cut were drawn, for
/// [`Notes::Caller`].
pub(crate) trait AsDrawn {
    /// How far off the axis `q` was drawn at most, a point now within the resolution of it: 0 only
    /// where it is proved on it.
    fn off(&self, q: Point2) -> f64;

    /// Whether the circle about `centre` of `radius` was drawn touching the axis, proved
    /// ([`touches`]).
    fn touches(&self, centre: Point2, radius: f64) -> bool;
}

impl Notes<'_> {
    /// How far off the axis `q` was drawn, a point now within the resolution of it.
    fn off(&self, q: Point2) -> f64 {
        match self {
            Notes::Made => q.x.abs(),
            Notes::Caller(drawn) => drawn.off(q),
        }
    }
}

/// [`revolve_joined`], and what the walls of curved sides leave out that the body does not say, for the caller to
/// ([`Notes::Caller`]); nothing where the body says it.
pub(crate) fn revolve_joined_noted(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    turn: Turn,
    arcs: ArcRuns,
    notes: Notes<'_>,
    cx: &mut Cx<'_>,
) -> Result<(Made<RevolveFaces>, Vec<Removed>), MakeError> {
    // a pinch (`Region::with_pinches`) is not held here yet: refused by name
    region.unpinched()?;
    let doc = cx.doc;
    crate::stands::stands_turned(region, frame, turn, cx)?;
    let plan = Plan::new(
        &Loops::of_region(region),
        &crate::pieces::joins_of_region(region, joins),
        frame,
        turn,
        false,
        (arcs, notes),
        *doc,
    )
    .map_err(|e| crate::pieces::error_of_region(e, region))?;
    let mut build = Build::new(&plan, Assembly::new(doc)?, false);
    build.left = matches!(notes, Notes::Caller(_)).then(Vec::new);
    let walls = crate::pieces::walls_of_region(region, build.walls()?);
    let (start, end) = if plan.partial {
        (Some(build.cap(false)?), Some(build.cap(true)?))
    } else {
        (None, None)
    };
    let left = build.left.take().unwrap_or_default();
    let made = Made {
        body: build.asm.finish()?,
        faces: RevolveFaces { start, end, walls },
    };
    Ok((made, left))
}

/// Revolves `region` as [`revolve`] does but makes only its walls, as a sheet: each face has
/// the outside on both sides, and a partial turn has no caps.
///
/// # Errors
///
/// As [`revolve`].
pub fn revolve_sheet(
    region: &Region,
    frame: &Frame,
    turn: Turn,
    cx: &mut Cx<'_>,
) -> Result<Made<RevolveSheetFaces>, MakeError> {
    region_sheet(region, &[], ArcRuns::Join, frame, turn, cx)
}

/// [`revolve_sheet`] with the region's segments known by the curves they were drawn as
/// (`joins` as [`revolve_joined`] reads them: a run of one curve's pieces turns as one wall)
/// and each arc turned as a wall of its own: the walls [`revolve_joined`] makes, as a sheet.
/// It is the pin's `sweep::revolve` with `cap` false, which SolidCraft's uncapped revolve
/// calls with no arc joining (row PF4682). [`revolve_sheet`] joins runs of arcs of one circle
/// as [`revolve`] does.
///
/// # Errors
///
/// As [`revolve_joined`].
pub fn revolve_sheet_joined(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    turn: Turn,
    cx: &mut Cx<'_>,
) -> Result<Made<RevolveSheetFaces>, MakeError> {
    region_sheet(region, joins, ArcRuns::AsGiven, frame, turn, cx)
}

/// [`revolve_sheet`] or [`revolve_sheet_joined`], arcs as `arcs` says.
fn region_sheet(
    region: &Region,
    joins: &[Vec<bool>],
    arcs: ArcRuns,
    frame: &Frame,
    turn: Turn,
    cx: &mut Cx<'_>,
) -> Result<Made<RevolveSheetFaces>, MakeError> {
    // a pinch (`Region::with_pinches`) is not held here yet: refused by name
    region.unpinched()?;
    let doc = cx.doc;
    crate::stands::stands_turned(region, frame, turn, cx)?;
    let plan = Plan::new(
        &Loops::of_region(region),
        &crate::pieces::joins_of_region(region, joins),
        frame,
        turn,
        false,
        (arcs, Notes::Made),
        *doc,
    )
    .map_err(|e| crate::pieces::error_of_region(e, region))?;
    let mut build = Build::new(&plan, Assembly::sheets(doc), true);
    let walls = crate::pieces::walls_of_region(region, build.walls()?);
    Ok(Made {
        body: build.asm.finish()?,
        faces: RevolveSheetFaces { walls },
    })
}

/// The open (uncapped) revolve of `profile`, placed in `frame`'s `x, y` plane, about
/// `frame`'s y axis by `turn`: its walls alone, as one sheet (the outside on both sides of
/// each face), the pin's `revolve` with `cap` false (`create_rotational_sweep`, a face per
/// curve). Each segment turns to the wall [`revolve`] gives it, a run of arcs of one circle
/// one wall, and `joins[i]` where segment `i` goes on the curve of segment `i - 1` (the
/// pieces of one spline: one wall, as [`revolve_joined`]); an open chain's first segment
/// always starts a run. An open chain's ends each sweep a parallel (or are a pole on the
/// axis), the sheet's free boundary with, for a partial turn, the profile at each end
/// angle; a closed one sweeps a band with no ends, open only at a partial turn's ends.
///
/// The walls' fronts are on the right of the chain as it runs. Walls that close (a whole turn of
/// a closed chain, or of one from the axis back to it) face out of what they enclose, whichever
/// way the chain runs, as the pin's do.
///
/// # Errors
///
/// As [`revolve`], the polycurve's resolution checked as a region's.
pub fn revolve_open(
    profile: &Polycurve,
    joins: &[bool],
    frame: &Frame,
    turn: Turn,
    cx: &mut Cx<'_>,
) -> Result<Made<RevolveSheetFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let plan = Plan::new(
        &Loops::of_chain(profile),
        &[crate::pieces::joins_of_chain(profile, joins).into_owned()],
        frame,
        turn,
        false,
        (ArcRuns::Join, Notes::Made),
        *doc,
    )
    .map_err(|e| crate::pieces::error_of_chain(e, profile))?;
    let mut build = Build::new(&plan, Assembly::sheets(doc), true);
    let walls = build
        .walls()?
        .into_iter()
        .map(|w| crate::pieces::walls_of_chain(profile, w))
        .collect();
    Ok(Made {
        body: build.asm.finish()?,
        faces: RevolveSheetFaces { walls },
    })
}

/// What a revolve turns: a region's loops (the outer one first, each as the region stores it,
/// and whether the region turned it from the order given), or one chain of segments.
struct Loops<'a> {
    segments: Vec<&'a [Segment]>,
    /// Each loop's segments against the ones given.
    sources: Vec<&'a scx_planar::SourceMap>,
    turned: Vec<bool>,
    ids: Vec<LoopId>,
    /// Whether the one loop is a chain, its walls a sheet; and whether that chain is open.
    chain: bool,
    open: bool,
    resolution: Resolution,
}

impl<'a> Loops<'a> {
    fn of_region(region: &'a Region) -> Self {
        Self {
            segments: core::iter::once(region.outer())
                .chain(region.holes())
                .map(scx_planar::Loop::segments)
                .collect(),
            sources: core::iter::once(region.outer())
                .chain(region.holes())
                .map(scx_planar::Loop::sources)
                .collect(),
            turned: core::iter::once(region.outer_reversed())
                .chain(region.holes_reversed().iter().copied())
                .collect(),
            ids: core::iter::once(LoopId::Outer)
                .chain((0..region.holes().len()).map(LoopId::Hole))
                .collect(),
            chain: false,
            open: false,
            resolution: region.resolution(),
        }
    }

    fn of_chain(chain: &'a Polycurve) -> Self {
        Self {
            segments: vec![chain.segments()],
            sources: vec![chain.sources()],
            turned: vec![false],
            ids: vec![LoopId::Outer],
            chain: true,
            open: !chain.closed(),
            resolution: chain.resolution(),
        }
    }
}

/// The walls of `region` turned a whole turn as the lining of a hollow in the solid `asm` is
/// writing: the same walls [`revolve`] makes, each facing into the region (its front the
/// void, its back the solid), in a void region of their own. Returns the assembly with the
/// walls written, the walls by segment, and a bound on where they reach (see
/// [`Plan::reach`]).
pub(crate) fn revolve_cavity<'d>(
    asm: Assembly<'d>,
    region: &Region,
    frame: &Frame,
    doc: Document,
) -> Result<(Assembly<'d>, Vec<Wall>, Reach), MakeError> {
    let plan = Plan::new(
        &Loops::of_region(region),
        &[],
        frame,
        Turn::Full,
        true,
        (ArcRuns::Join, Notes::Made),
        doc,
    )
    .map_err(|e| crate::pieces::error_of_region(e, region))?;
    let reach = plan.reach();
    let mut build = Build::new(&plan, asm, false);
    let mut walls = crate::pieces::walls_of_region(region, build.walls()?);
    let walls = if walls.is_empty() {
        Vec::new()
    } else {
        walls.swap_remove(0)
    };
    Ok((build.asm, walls, reach))
}

/// A bound on where a revolve reaches: the greatest radius from its axis and the least and
/// greatest height along it, from the pieces' circles and ellipses taken whole.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Reach {
    pub(crate) rho: f64,
    pub(crate) h: [f64; 2],
}

impl Plan {
    /// A bound on where the walls reach, never less than they do.
    fn reach(&self) -> Reach {
        let mut r = Reach {
            rho: 0.0,
            h: [f64::MAX, f64::MIN],
        };
        let mut take = |rho: f64, lo: f64, hi: f64| {
            r.rho = r.rho.max(rho);
            r.h = [r.h[0].min(lo), r.h[1].max(hi)];
        };
        for p in self.loops.iter().flatten() {
            for q in [p.a, p.b] {
                take(q.r, q.h, q.h);
            }
            match p.shape {
                Shape::Line { .. } => {}
                Shape::Arc { c, radius, .. } => take(c.r + radius, c.h - radius, c.h + radius),
                Shape::Ellipse { c, a, b, .. } => {
                    let (er, eh) = (fmath::hypot(a.0, b.0), fmath::hypot(a.1, b.1));
                    take(c.r + er, c.h - eh, c.h + eh);
                }
                // The control polygon's hull holds the curve.
                Shape::Bezier { pts, n, .. } => {
                    for q in pts.iter().take(n) {
                        take(q.r, q.h, q.h);
                    }
                }
                Shape::Spline { id, .. } => {
                    for q in self.splines.get(id).map_or(&[][..], NurbsCurve::points) {
                        take(q[0], q[1], q[1]);
                    }
                }
            }
        }
        r
    }
}

/// A point of the profile in the half-plane: its radius from the axis and its height.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Rh {
    r: f64,
    h: f64,
}

impl Rh {
    /// The height on the axis as far from `self` as from `o`; `None` where the two stand at one
    /// height.
    fn through(self, o: Self) -> Option<f64> {
        let (dr, dh) = self.minus(o);
        (dh != 0.0).then(|| 0.5 * (self.h + o.h) + 0.5 * dr * (self.r + o.r) / dh)
    }

    fn minus(self, o: Self) -> (f64, f64) {
        (self.r - o.r, self.h - o.h)
    }

    fn distance(self, o: Self) -> f64 {
        let (dr, dh) = self.minus(o);
        fmath::hypot(dr, dh)
    }
}

/// A piece's path from its start to its end.
#[derive(Debug, Clone, Copy)]
enum Shape {
    /// `given` is how far the ends stood from the axis in the profile, before one within the
    /// resolution of it was put on it.
    Line { given: [f64; 2] },
    /// Round the circle about `c` of `radius`, counter-clockwise in `(rho, h)` when `ccw`,
    /// over `sweep` (a whole turn for a whole circle, whose ends are one point).
    Arc {
        c: Rh,
        radius: f64,
        ccw: bool,
        sweep: f64,
    },
    /// The ellipse `c + a cos(phi) + b sin(phi)` in `(rho, h)` (the semi-axes `a` and `b`
    /// as `(dr, dh)`), from `phi[0]` to `phi[1]` along the piece, rising or falling.
    Ellipse {
        c: Rh,
        a: (f64, f64),
        b: (f64, f64),
        phi: [f64; 2],
    },
    /// The Bezier of the first `n` of these control points in `(rho, h)`, with these weights
    /// (all 1 for a polynomial one: a cubic or a [`Segment::Bezier`]; the middle one a
    /// [`Segment::Conic`]'s for that conic), from the first to the last: a generator
    /// whose parameter runs `[0, 1]` along the piece, none of its inner control points on
    /// the axis.
    Bezier {
        pts: [Rh; MAX_BEZIER_CTRL],
        w: [f64; MAX_BEZIER_CTRL],
        n: usize,
    },
    /// A run of segments of one curve as the one B-spline they are
    /// ([`Plan::splines`]`[id]`, in `(rho, h, 0)`), from the run's start to its end over
    /// `[0, len]`: a generator, none of its inner control points on the axis.
    Spline { id: usize, len: f64 },
}

impl Shape {
    /// The generator's parameter span for the shapes that revolve as a procedural surface:
    /// an ellipse's angle, a cubic's `[0, 1]`, both from the piece's start to its end.
    const fn phi(&self) -> Option<[f64; 2]> {
        match *self {
            Self::Ellipse { phi, .. } => Some(phi),
            Self::Bezier { .. } => Some([0.0, 1.0]),
            Self::Spline { len, .. } => Some([0.0, len]),
            _ => None,
        }
    }
}

/// The surface a piece revolves to.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    OnAxis,
    /// A plane normal to the axis at height `h`.
    Plane {
        h: f64,
    },
    /// A cylinder of radius `r`.
    Cylinder {
        r: f64,
    },
    Cone,
    Sphere,
    /// A ring torus, or a horn torus whose tube meets the axis.
    Torus {
        horn: bool,
    },
    /// An ellipse's surface of revolution: a spheroid when the ellipse is about an axis of
    /// its own (its centre on the axis, a semi-axis along it), otherwise a general surface
    /// of revolution. Exact either way: the procedural revolution of the ellipse itself.
    Ellipse,
}

/// Which part of its segment a piece is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Part {
    Whole,
    /// The part before (0) or after (1) the touch, along the loop as stored.
    Of(usize),
}

/// A run of the profile that revolves to one face: a segment, or part of one split at an
/// axis touch, from `a` to `b` along the loop as the region stores it.
#[derive(Debug, Clone, Copy)]
struct Piece {
    at: SegmentRef,
    part: Part,
    a: Rh,
    b: Rh,
    shape: Shape,
    kind: Kind,
    /// What putting a curved segment on the axis there moved, `None` where nothing moved: of a
    /// split one said once, by its first part.
    slid: Option<Slid>,
}

/// The revolve decided before anything is built: the placement, the turn and every piece.
struct Plan {
    origin: Point3,
    /// The axis, the frame's y.
    axis: Vec3,
    /// The radial direction at the start angle and at the end angle (the same for a full
    /// turn).
    radial: [Vec3; 2],
    /// Whether the turn is partial, and its sweep (a whole turn for a full one).
    partial: bool,
    sweep: f64,
    /// Which way the walls face, `+1` when the region is on the frame's `+x` side and `-1` on
    /// its `-x` side (then the half-plane is the mirror image and every loop runs the other
    /// way in it) for a solid, whose fronts are away from the region's inside; the other sign
    /// for a cavity, whose fronts are into it, and for a chain drawn clockwise whose walls
    /// close.
    facing: f64,
    /// Whether the region is a cavity: its walls line a hollow of a solid made apart.
    cavity: bool,
    /// Whether the profile is an open chain ([`revolve_open`]): its one loop's last piece
    /// does not end where its first starts, so the piece after the last is the chain's end
    /// (index `count`), with vertices and a parallel of its own.
    open: bool,
    /// The pieces of each loop, in the region's stored order.
    loops: Vec<Vec<Piece>>,
    /// Each loop's segment count and whether the region turned it.
    given: Vec<(usize, bool)>,
    /// Each loop's segments, as given, turned in a run with another, and that segment: the
    /// run's wall is the wall of both.
    shared: Vec<Vec<(usize, usize)>>,
    /// The joined runs' B-splines ([`Shape::Spline`]), in `(rho, h, 0)`, over `[0, len]`.
    splines: Vec<NurbsCurve<3>>,
}

impl Plan {
    #[allow(clippy::too_many_lines)]
    fn new(
        profile: &Loops<'_>,
        joins: &[Vec<bool>],
        frame: &Frame,
        turn: Turn,
        cavity: bool,
        (arcs, notes): (ArcRuns, Notes<'_>),
        doc: Document,
    ) -> Result<Self, MakeError> {
        if profile.resolution != doc.resolution() {
            return Err(MakeError::Refused(Refusal::Resolution {
                region: profile.resolution,
                document: doc.resolution(),
            }));
        }
        let zone = doc.resolution().zone().mm();
        let (loops, turned, ids) = (&profile.segments, &profile.turned, &profile.ids);
        let refs = |l: usize, i: usize| {
            let n = loops.get(l).map_or(0, |lp| lp.len());
            SegmentRef {
                in_loop: ids.get(l).copied().unwrap_or(LoopId::Outer),
                segment: if turned.get(l).copied().unwrap_or(false) {
                    n - 1 - i
                } else {
                    i
                },
            }
        };
        // Which side of the axis the region is on, and whether it reaches across.
        let mut reaches = Vec::new();
        for (l, &lp) in loops.iter().enumerate() {
            for (i, s) in lp.iter().enumerate() {
                let at = refs(l, i);
                reaches.push((
                    at,
                    reach_x(s, zone).ok_or(MakeError::Unsupported(Unsupported::Segment(at)))?,
                ));
            }
        }
        let far = reaches.iter().fold(f64::MIN, |m, (_, (_, hi))| m.max(*hi));
        let side = if far > zone { 1.0 } else { -1.0 };
        let mut rho_max = 0.0_f64;
        for &(at, (lo, hi)) in &reaches {
            let (near, out) = if side > 0.0 { (lo, hi) } else { (-hi, -lo) };
            if near < -zone {
                return Err(MakeError::Refused(Refusal::CrossesAxis { at }));
            }
            rho_max = rho_max.max(out);
        }
        let (partial, from, sweep) = match turn {
            Turn::Full => (false, 0.0, TAU),
            Turn::Partial { from, to } => {
                let sweep = to - from;
                let apart = |a: f64| a * rho_max > zone;
                if !(from.is_finite()
                    && to.is_finite()
                    && sweep > 0.0
                    && sweep < TAU
                    && apart(sweep)
                    && apart(TAU - sweep))
                {
                    return Err(MakeError::Refused(Refusal::Turn { from, to }));
                }
                (true, from, sweep)
            }
        };
        // Walls that close turn their fronts out of what they enclose, whichever way round the
        // profile was drawn (PF11954, the pin's). A region's outer loop is stored that way
        // round; a chain is read here, one from the axis back to it closed along the axis, which
        // adds nothing to its area about its own start. The walls are made with the points within
        // the zone of the axis put on it, which moves the area by what that moves them
        // ([`put_on_axis`]): by nothing for points on it as drawn.
        let mut inward = false;
        if let (true, false, true, Some(lp)) =
            (profile.chain, partial, rho_max > zone, loops.first())
        {
            let on_axis = |p: Option<Point2>| p.is_some_and(|p| p.x.abs() <= zone);
            if !profile.open
                || (on_axis(lp.first().map(Segment::start)) && on_axis(lp.last().map(Segment::end)))
            {
                let (area, rounding) = scx_planar::loop_signed_area(lp);
                let bound = rounding + put_on_axis(lp, zone);
                if area.is_nan() || area.abs() <= bound {
                    return Err(MakeError::Refused(Refusal::ClosedSide { area, bound }));
                }
                inward = area < 0.0;
            }
        }
        let axis = *frame.y();
        let d0 = *frame.x() * side;
        let w0 = axis.cross(d0);
        let start = d0 * fmath::cos(from) + w0 * fmath::sin(from);
        let end = if partial {
            start * fmath::cos(sweep) + axis.cross(start) * fmath::sin(sweep)
        } else {
            start
        };
        // Each run of arcs of one circle turns as that circle's one wall (the pin's
        // `join_profile_arcs`, #18538); a run whose joined arc would split at an axis touch,
        // or not revolve, turns as its arcs.
        let how = Reading { side, zone, notes };
        let mut pieces = Vec::with_capacity(loops.len());
        let mut shared = Vec::with_capacity(loops.len());
        let mut splines = Vec::new();
        for (l, &lp) in loops.iter().enumerate() {
            let mut out = Vec::with_capacity(lp.len());
            let mut same = Vec::new();
            let runs = if arcs == ArcRuns::Join {
                arc_runs::join_circle_arcs(lp)
            } else {
                arc_runs::lone(lp)
            };
            let n = lp.len();
            let given_joins = joins.get(l).map_or(&[][..], Vec::as_slice);
            let mut joined = crate::extrude::joins_in_loop(
                given_joins,
                turned.get(l).copied().unwrap_or(false),
                n,
            );
            // An open chain's first segment starts a run: nothing comes before it.
            if profile.open
                && let Some(first) = joined.first_mut()
            {
                *first = false;
            }
            // The pin's Revolve joins only free-form pieces of one degree the caller calls one
            // curve (`kernel-solidcore` `revolved`, `free_form_degree`), and lines never: a
            // line turns as its own plane or cone, and arcs of one circle join only through
            // `ArcRuns::Join` above (PF2636).
            // Pieces of one segment given turn as one wall where the run's B-spline can: its
            // control points off the axis ([`spline_piece`]). Else each turns as its own.
            let clear = |i: usize| {
                lp.get(i).is_some_and(|s| {
                    let rho = |p: Point2| [side * p.x, p.y, 0.0];
                    crate::extrude::piece_nurbs(s, &rho, refs(l, i))
                        .is_ok_and(|c| c.points().iter().all(|p| p[0] > zone))
                })
            };
            let cuts: Vec<bool> = (0..n)
                .map(|i| {
                    profile.sources.get(l).is_some_and(|m| m.goes_on(i))
                        && clear(i)
                        && i.checked_sub(1).is_some_and(clear)
                })
                .collect();
            crate::extrude::cut_where_pin_parts(
                &mut joined,
                lp,
                zone,
                crate::extrude::Lines::Part,
                &cuts,
            );
            for item in curve_runs(runs, &joined, lp, profile.open) {
                let run = match item {
                    Item::Arcs(run) => run,
                    Item::Curve(members) => {
                        let piece =
                            spline_piece(lp, &members, &|i| refs(l, i), &how, &mut splines)?;
                        let first = piece.at.segment;
                        same.extend(members.iter().skip(1).map(|&i| (refs(l, i).segment, first)));
                        out.push(piece);
                        continue;
                    }
                };
                if let [first, rest @ ..] = run.members.as_slice()
                    && !rest.is_empty()
                {
                    let at = refs(l, *first);
                    let mut joined = Vec::with_capacity(2);
                    let drawn: Vec<Segment> = (run.members.iter())
                        .filter_map(|&i| lp.get(i).copied())
                        .collect();
                    if pieces_of(&run.segment, &drawn, at, &how, &mut joined).is_ok()
                        && joined.iter().all(|p| p.part == Part::Whole)
                    {
                        out.extend(joined);
                        same.extend(rest.iter().map(|&i| (refs(l, i).segment, at.segment)));
                        continue;
                    }
                }
                for &i in &run.members {
                    let s = lp.get(i).ok_or(MakeError::Defect(Defect::Interval))?;
                    pieces_of(s, core::slice::from_ref(s), refs(l, i), &how, &mut out)?;
                }
            }
            pieces.push(out);
            shared.push(same);
        }
        let given = loops
            .iter()
            .zip(turned.iter())
            .map(|(lp, &t)| (lp.len(), t))
            .collect();
        Ok(Self {
            origin: frame.origin(),
            axis,
            radial: [start, end],
            partial,
            sweep,
            facing: if cavity || inward { -side } else { side },
            cavity,
            open: profile.open,
            loops: pieces,
            given,
            shared,
            splines,
        })
    }

    /// Where `p` lands at the start angle (`k = 0`) or the end angle (`k = 1`).
    fn at(&self, p: Rh, k: usize) -> Point3 {
        if p.r == 0.0 {
            return self.origin + self.axis * p.h;
        }
        self.origin + (self.axis * p.h + self.radial_at(k) * p.r)
    }

    /// The direction `(dr, dh)` of the half-plane at angle `k`, in space.
    fn dir(&self, (dr, dh): (f64, f64), k: usize) -> Vec3 {
        self.radial_at(k) * dr + self.axis * dh
    }

    fn radial_at(&self, k: usize) -> Vec3 {
        self.radial.get(k).copied().unwrap_or(self.radial[0])
    }

    /// The angle indices of a wall's start and end meridians.
    const fn ends(&self) -> [usize; 2] {
        if self.partial { [0, 1] } else { [0, 0] }
    }

    /// A frame at height `h` on the axis, its z the axis and its x the start's radial.
    fn axial(&self, h: f64) -> Result<Frame, MakeError> {
        Frame::new(self.origin + self.axis * h, self.axis, self.radial[0])
            .ok_or(MakeError::Defect(Defect::PlaneFrame))
    }

    /// The surface `p` revolves to, its front away from the solid: the solid lies left of
    /// the loop's travel in the half-plane when `side` is `+1`, right of it otherwise.
    fn surface(&self, p: &Piece) -> Result<Surface, MakeError> {
        let o = self.facing;
        let sense = |forward: bool| {
            if forward {
                Sense::Forward
            } else {
                Sense::Reversed
            }
        };
        let (dr, dh) = p.b.minus(p.a);
        Ok(match (p.kind, p.shape) {
            (Kind::Plane { h }, _) => {
                // The front is right of the travel: `-o dr` along the axis.
                let z = self.axis * (-o * dr.signum());
                let frame = Frame::new(self.origin + self.axis * h, z, self.radial[0])
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                Surface::Plane(Plane::new(frame))
            }
            (Kind::Cylinder { r }, _) => Surface::Cylinder(Cylinder::new(
                self.axial(p.a.h)?,
                Length::from_mm(r),
                sense(o * dh > 0.0),
            )?),
            (Kind::Cone, _) => {
                // The frame at the wider end; the cone's height runs along the axis times
                // the sense, so the half-angle is measured against that.
                let s = sense(o * dh > 0.0);
                let (big, small) = if p.a.r >= p.b.r {
                    (p.a, p.b)
                } else {
                    (p.b, p.a)
                };
                let half_angle = fmath::atan((small.r - big.r) / (s.sign() * (small.h - big.h)));
                Surface::Cone(Cone::new(
                    self.axial(big.h)?,
                    Length::from_mm(big.r),
                    half_angle,
                    s,
                )?)
            }
            (Kind::Sphere, Shape::Arc { c, radius, ccw, .. }) => Surface::Sphere(Sphere::new(
                self.axial(c.h)?,
                Length::from_mm(radius),
                sense(o * if ccw { 1.0 } else { -1.0 } > 0.0),
            )?),
            (Kind::Torus { horn }, Shape::Arc { c, radius, ccw, .. }) => {
                let frame = self.axial(c.h)?;
                let s = sense(o * if ccw { 1.0 } else { -1.0 } > 0.0);
                Surface::Torus(if horn {
                    Torus::horn(frame, Length::from_mm(radius), s)?
                } else {
                    Torus::new(frame, Length::from_mm(c.r), Length::from_mm(radius), s)?
                })
            }
            (Kind::Ellipse, shape) if shape.phi().is_some() => {
                let phi = shape.phi().unwrap_or([0.0, 1.0]);
                let reversed = (phi[1] - phi[0]).signum() * o < 0.0;
                self.ellipse_surface(p, reversed)?
            }
            _ => return Err(MakeError::Defect(Defect::Interval)),
        })
    }

    /// The ellipse piece's arc as an exact rational quadratic NURBS curve in the meridian
    /// plane at angle `k`, over `[0, n]` for `n` pieces of at most a quarter of the
    /// parameter each, running up `phi` (down it when `reversed`). Its ends are the piece's
    /// own, so a vertex on the axis is exactly on it.
    fn ellipse_curve(
        &self,
        p: &Piece,
        k: usize,
        reversed: bool,
    ) -> Result<NurbsCurve<3>, MakeError> {
        if let Shape::Bezier { pts, w, n } = p.shape {
            let mut at: Vec<[f64; 3]> = pts
                .iter()
                .take(n)
                .map(|q| self.at(*q, k).to_array())
                .collect();
            let mut weights: Vec<f64> = w.iter().copied().take(n).collect();
            if reversed {
                at.reverse();
                weights.reverse();
            }
            let degree = n.saturating_sub(1);
            let mut knots = vec![0.0; n];
            knots.resize(2 * n, 1.0);
            let knots = KnotVector::new(degree, knots).map_err(scx_curve::CurveError::Nurbs)?;
            let weights = weights.iter().any(|&x| x != 1.0).then_some(weights);
            return Ok(NurbsCurve::new(knots, at, weights).map_err(scx_curve::CurveError::Nurbs)?);
        }
        if let Shape::Spline { id, len } = p.shape {
            let spline = self
                .splines
                .get(id)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            let at = |q: &[f64; 3]| self.at(Rh { r: q[0], h: q[1] }, k).to_array();
            let mut points: Vec<[f64; 3]> = spline.points().iter().map(at).collect();
            let mut weights = spline.weights().map(<[f64]>::to_vec);
            let mut knots = spline.knot_vector().knots().to_vec();
            if reversed {
                // the same curve run back over the same `[0, len]`: the knots mirrored
                points.reverse();
                if let Some(w) = weights.as_mut() {
                    w.reverse();
                }
                knots = knots.iter().rev().map(|u| len - u).collect();
            }
            let knots =
                KnotVector::new(spline.degree(), knots).map_err(scx_curve::CurveError::Nurbs)?;
            return Ok(
                NurbsCurve::new(knots, points, weights).map_err(scx_curve::CurveError::Nurbs)?
            );
        }
        let Shape::Ellipse { c, a, b, phi } = p.shape else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        let up = phi[1] > phi[0];
        let (lo, hi) = (phi[0].min(phi[1]), phi[0].max(phi[1]));
        let on = |t: f64, scale: f64| {
            let (sn, cs) = fmath::sin_cos(t);
            Rh {
                r: c.r + scale * (a.0 * cs + b.0 * sn),
                h: c.h + scale * (a.1 * cs + b.1 * sn),
            }
        };
        let n = ((hi - lo) / FRAC_PI_2).ceil().max(1.0);
        let pieces = n as usize;
        let step = (hi - lo) / n;
        let w = fmath::cos(0.5 * step);
        let (first, last) = if up { (p.a, p.b) } else { (p.b, p.a) };
        let mut pts = Vec::with_capacity(2 * pieces + 1);
        let mut weights = Vec::with_capacity(2 * pieces + 1);
        let mut knots = vec![0.0; 3];
        pts.push(self.at(first, k).to_array());
        weights.push(1.0);
        for i in 0..pieces {
            let t = lo + step * i as f64;
            pts.push(self.at(on(t + 0.5 * step, 1.0 / w), k).to_array());
            let end = if i + 1 == pieces {
                last
            } else {
                on(t + step, 1.0)
            };
            pts.push(self.at(end, k).to_array());
            weights.extend([w, 1.0]);
            let knot = (i + 1) as f64;
            knots.extend(if i + 1 == pieces {
                [knot; 3].to_vec()
            } else {
                [knot; 2].to_vec()
            });
        }
        if reversed {
            pts.reverse();
            weights.reverse();
        }
        let knots = KnotVector::new(2, knots).map_err(scx_curve::CurveError::Nurbs)?;
        Ok(NurbsCurve::new(knots, pts, Some(weights)).map_err(scx_curve::CurveError::Nurbs)?)
    }

    /// The revolution of an ellipse piece's arc about the axis, a whole-turn surface whose
    /// `u` is a turn and whose `v` is the generator's own parameter. The generator runs so
    /// that the surface's normal, the right of the generator's travel in `(rho, h)`, is the
    /// wall's front: along the piece's travel on the `+x` side, against it on the mirrored
    /// side (`reversed`: the generator runs down the ellipse's parameter).
    fn ellipse_surface(&self, p: &Piece, reversed: bool) -> Result<Surface, MakeError> {
        let curve = self.ellipse_curve(p, 0, reversed)?;
        let range = curve.domain();
        let defect =
            |e: ProceduralError| MakeError::Defect(Defect::Surface(SurfaceError::Procedural(e)));
        let rev = Revolution::new(
            &Curve::Nurbs(Arc::new(curve)),
            range,
            self.origin,
            self.axis,
        )
        .map_err(defect)?;
        Ok(Surface::Procedural(Arc::new(
            Procedural::new(rev).map_err(defect)?,
        )))
    }
}

/// The least and greatest `x` a segment reaches; `None` for a kind not swept here. A cubic,
/// conic or Bezier is read by its control hull, which holds it; where the hull reaches more than
/// `zone` across the axis on both sides, by the curve's certified extent instead
/// ([`general_reach`], widened by `zone`) when that lies wholly on one side, so a curve whose
/// hull crosses but which stays off the axis is built (PF1847; the pin halves the curve).
fn reach_x(s: &Segment, zone: f64) -> Option<(f64, f64)> {
    let curved = |hull: (f64, f64)| {
        if hull.0 >= -zone || hull.1 <= zone {
            return hull;
        }
        match general_reach(s, Vec2::new(1.0, 0.0), zone) {
            Some((lo, hi)) if lo > 0.0 || hi < 0.0 => (lo, hi),
            _ => hull,
        }
    };
    match *s {
        Segment::Line { start, end } => Some((start.x.min(end.x), start.x.max(end.x))),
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
            let r = 0.5 * (dist2(first, centre) + dist2(last, centre));
            let a0 = fmath::atan2(first.y - centre.y, first.x - centre.x);
            let sweep = ccw_sweep(
                (first.x - centre.x, first.y - centre.y),
                (last.x - centre.x, last.y - centre.y),
            );
            let mut lo = first.x.min(last.x);
            let mut hi = first.x.max(last.x);
            if within(0.0, a0, sweep) {
                hi = hi.max(centre.x + r);
            }
            if within(PI, a0, sweep) {
                lo = lo.min(centre.x - r);
            }
            Some((lo, hi))
        }
        Segment::Circle { centre, radius, .. } => Some((centre.x - radius, centre.x + radius)),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            ..
        } => {
            let (phi0, sweep) = s.ellipse_angles()?;
            let (lo, sweep) = if sweep < 0.0 {
                (phi0 + sweep, -sweep)
            } else {
                (phi0, sweep)
            };
            let minor_x = -major.y * ratio;
            let top = fmath::atan2(minor_x, major.x);
            let mut lo_x = start.x.min(end.x);
            let mut hi_x = start.x.max(end.x);
            let radius = fmath::hypot(major.x, minor_x);
            if within(top, lo, sweep) {
                hi_x = hi_x.max(centre.x + radius);
            }
            if within(top + PI, lo, sweep) {
                lo_x = lo_x.min(centre.x - radius);
            }
            Some((lo_x, hi_x))
        }
        // The control polygon's hull holds the curve (a hyperbola's weight is positive).
        Segment::Cubic { start, c1, c2, end } => Some(curved(hull_x(&[start, c1, c2, end]))),
        Segment::Conic {
            start, apex, end, ..
        } => Some(curved(hull_x(&[start, apex, end]))),
        Segment::Bezier(ref b) => Some(curved(hull_x(b.controls()))),
        _ => None,
    }
}

/// The least and greatest `x` of `pts`.
fn hull_x(pts: &[Point2]) -> (f64, f64) {
    (
        pts.iter().map(|p| p.x).fold(f64::MAX, f64::min),
        pts.iter().map(|p| p.x).fold(f64::MIN, f64::max),
    )
}

fn dist2(p: Point2, q: Point2) -> f64 {
    fmath::hypot(p.x - q.x, p.y - q.y)
}

/// The counter-clockwise angle from `u` to `w`, in `(0, 2 pi]`.
fn ccw_sweep(u: (f64, f64), w: (f64, f64)) -> f64 {
    let s = fmath::atan2(u.0 * w.1 - u.1 * w.0, u.0 * w.0 + u.1 * w.1);
    if s <= 0.0 { s + TAU } else { s }
}

/// Whether the direction at angle `phi` lies strictly inside the counter-clockwise arc from
/// angle `a0` over `sweep`.
fn within(phi: f64, a0: f64, sweep: f64) -> bool {
    let off = (phi - a0).rem_euclid(TAU);
    off > 0.0 && off < sweep
}

/// By how much the area `chain` encloses, closed along the axis where it is open, may differ once
/// [`Reading::rh`] and [`arc_kind`] have put on the axis what is within `zone` of it. For a line
/// that is exact: half of what both ends move, over its height. For a curve it is an allowance, its
/// length times twice what its ends, its centre and its circle are moved towards the axis. It
/// doesn't cover every refit: a sphere's centre put on the axis is also slid along it to go through
/// the arc's ends ([`Rh::through`]), by more than this where those ends are at nearly one height.
fn put_on_axis(chain: &[Segment], zone: f64) -> f64 {
    let off = |p: Point2| {
        let x = p.x.abs();
        if x <= zone { x } else { 0.0 }
    };
    let line = |a: Point2, b: Point2| 0.5 * (off(a) + off(b)) * (b.y - a.y).abs();
    // a circle that nearly touches the axis is made to touch it, by half of what it misses by
    let circle = |c: Point2, r: f64| {
        let miss = (c.x.abs() - r).abs();
        off(c) + if miss <= zone { 0.5 * miss } else { 0.0 }
    };
    let one = |s: &Segment| {
        let (a, b) = (s.start(), s.end());
        let by = off(a)
            + off(b)
            + match *s {
                Segment::Line { .. } => return line(a, b),
                Segment::Arc { centre, .. } => {
                    circle(centre, a.distance(centre)).max(circle(centre, b.distance(centre)))
                }
                Segment::Circle { centre, radius, .. } => circle(centre, radius),
                Segment::Ellipse { centre, .. } => off(centre),
                _ => 0.0,
            };
        2.0 * by * (s.length_bound() + 4.0 * by)
    };
    let back = match (chain.first(), chain.last()) {
        (Some(first), Some(last)) => line(last.end(), first.start()),
        _ => 0.0,
    };
    chain.iter().map(one).sum::<f64>() + back
}

/// How a profile's segments are read into the half-plane of `side`.
struct Reading<'a> {
    side: f64,
    zone: f64,
    notes: Notes<'a>,
}

/// How the wall of an arc follows its circle.
#[derive(Debug, Clone, Copy)]
enum As {
    /// It is the circle's, wherever the arc's ends stand, its centre slid along the axis by this
    /// much ([`Rh::through`]).
    Circle(f64),
    /// It is the arc's own, which goes through its ends: off the circle where they are.
    Itself,
    /// Its circle was made to touch the axis: its centre's distance `at` and its `radius` before.
    Horn { at: f64, radius: f64 },
}

impl Reading<'_> {
    /// `p` in the half-plane, put on the axis where it is within the resolution of it.
    fn rh(&self, p: Point2) -> Rh {
        Rh {
            r: if p.x.abs() <= self.zone {
                0.0
            } else {
                self.side * p.x
            },
            h: p.y,
        }
    }

    /// How far [`Reading::rh`] moves `p`: 0 where it leaves it.
    fn off(&self, p: Point2) -> f64 {
        if p.x.abs() <= self.zone {
            self.notes.off(p)
        } else {
            0.0
        }
    }

    /// What turning the arc `s` about `c` of `radius`, over `sweep` from `ends[0]` to `ends[1]`,
    /// moves (PF7684): its ends or its centre put on the axis, and what `turned` says of its
    /// circle. `drawn` are the profile's segments it is made of. `None` where nothing moved,
    /// proved.
    fn arc_slid(
        &self,
        (s, drawn): (&Segment, &[Segment]),
        (c, radius, sweep): (Rh, f64, f64),
        ends: [Rh; 2],
        turned: As,
    ) -> Option<Slid> {
        let (centre, ends_off) = match *s {
            Segment::Arc {
                centre, start, end, ..
            } => (centre, [start, end].map(|p| self.off(p))),
            Segment::Circle { centre, .. } => (centre, [0.0; 2]),
            _ => return None,
        };
        let centre_off = self.off(centre);
        let still = centre_off == 0.0 && ends_off == [0.0; 2];
        // the ends of the arcs joined into this one need not be on its circle
        let miss = drawn.iter().filter(|d| matches!(d, Segment::Arc { .. }));
        let miss = miss
            .flat_map(|d| [d.start(), d.end()])
            .map(|p| (self.rh(p).distance(c) - radius).abs())
            .fold(0.0, f64::max);
        let kept = match turned {
            As::Itself => miss <= gamma(16) * (c.r.abs() + c.h.abs() + radius),
            As::Circle(_) => true,
            As::Horn { radius, .. } => self.touches(centre, radius, drawn),
        };
        if still && kept {
            return None;
        }
        let slid = Turned {
            centre: (c.r, c.h),
            radius,
            sweep,
            ends: ends.map(|p| (p.r, p.h)),
            centre_off,
            ends_off,
            tangent: match turned {
                As::Horn { at, .. } => (c.r - at).abs(),
                As::Circle(slid) => slid,
                As::Itself => 0.0,
            },
            miss,
        };
        Some(slid.slid())
    }

    /// Whether the circle about `centre` of `radius` that the arcs `drawn` make was drawn touching
    /// the axis, proved: each of them on one that does.
    fn touches(&self, centre: Point2, radius: f64, drawn: &[Segment]) -> bool {
        match self.notes {
            Notes::Made => {
                let off = Expansion::of(centre.x);
                drawn.iter().all(|d| {
                    matches!(*d, Segment::Arc { centre: c, .. } | Segment::Circle { centre: c, .. } if c == centre)
                        && touches(d, &off)
                })
            }
            Notes::Caller(caller) => caller.touches(centre, radius),
        }
    }
}

/// The pieces of segment `s` (`at`) read into the half-plane as `how` says, its points within the
/// resolution of the axis put on it, appended to `out`; `drawn` the profile's segments it is made
/// of, itself or the arcs joined into it.
fn pieces_of(
    s: &Segment,
    drawn: &[Segment],
    at: SegmentRef,
    how: &Reading<'_>,
    out: &mut Vec<Piece>,
) -> Result<(), MakeError> {
    let &Reading { side, zone, .. } = how;
    let rh = |p: Point2| how.rh(p);
    // A mirror turns an arc's sense in the half-plane.
    let ccw_of = |sense: Sense| (sense == Sense::Forward) == (side > 0.0);
    match *s {
        Segment::Line { start, end } => {
            let (a, b) = (rh(start), rh(end));
            let kind = if a.r == 0.0 && b.r == 0.0 {
                Kind::OnAxis
            } else if lies_flat(a.h, b.h, zone) {
                Kind::Plane {
                    h: 0.5 * (a.h + b.h),
                }
            } else if (a.r - b.r).abs() <= zone {
                Kind::Cylinder {
                    r: 0.5 * (a.r + b.r),
                }
            } else {
                Kind::Cone
            };
            out.push(Piece {
                at,
                part: Part::Whole,
                a,
                b,
                shape: Shape::Line {
                    given: [start.x.abs(), end.x.abs()],
                },
                kind,
                slid: None,
            });
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let (a, b) = (rh(start), rh(end));
            let ccw = ccw_of(sense);
            let c = rh(centre);
            // The circle as drawn, before an end was put on the axis, and whether the arc holds
            // that circle's point nearest the axis inside it.
            let drawn_at = |p: Point2| Rh {
                r: side * p.x,
                h: p.y,
            };
            let (from, to) = (drawn_at(start), drawn_at(end));
            let circle = 0.5 * (from.distance(c) + to.distance(c));
            let (first, last) = if ccw { (from, to) } else { (to, from) };
            let round = ccw_sweep(first.minus(c), last.minus(c));
            let holds_near = {
                let (fr, fh) = first.minus(c);
                within(PI, fmath::atan2(fh, fr), round)
            };
            // Past the touch the wall stops there, short of an end put on the axis, so such an end
            // says nothing of its circle: the mean with it would move all of the wall.
            let radius = if holds_near {
                circle
            } else {
                0.5 * (a.distance(c) + b.distance(c))
            };
            // A spindle torus's outer arc, or one that ends on the axis beside the place its
            // circle comes nearest it: the exact revolution of the arc itself, as an ellipse
            // arc's (both semi-axes its radius). `None` where it meets the axis other than by
            // crossing it at an end.
            let turned_itself = || {
                let (sr, sh) = from.minus(c);
                let phi0 = fmath::atan2(sh, sr);
                let phi = [phi0, if ccw { phi0 + round } else { phi0 - round }];
                let (ax, bx) = ((circle, 0.0), (0.0, circle));
                (!touches_axis(c, ax, bx, phi, [a, b], zone)).then(|| Piece {
                    at,
                    part: Part::Whole,
                    a,
                    b,
                    shape: Shape::Ellipse {
                        c,
                        a: ax,
                        b: bx,
                        phi,
                    },
                    kind: Kind::Ellipse,
                    slid: how.arc_slid((s, drawn), (c, circle, round), [a, b], As::Itself),
                })
            };
            let was = As::Horn { at: c.r, radius };
            // How far short of the axis the circle stops, and whether that is more than the
            // rounding of the magnitudes it is made of.
            let short = c.r - circle;
            let apart = short.abs() > gamma(8) * (c.r.abs() + c.h.abs() + circle);
            let on_axis = a.r == 0.0 || b.r == 0.0;
            let (c, radius, kind) = match arc_kind(c, radius, zone, at) {
                // The arc does not come by the place its circle nearly touches the axis at, so
                // the wall is the arc's own and no horn torus, which would move all of it by up
                // to half of what the circle misses the axis by (PF3400, PF7796).
                Ok((_, _, Kind::Torus { horn: true })) if !holds_near && (apart || on_axis) => {
                    if short > 0.0 && apart && !on_axis {
                        (c, circle, Kind::Torus { horn: false })
                    } else if let Some(piece) = turned_itself() {
                        out.push(piece);
                        return Ok(());
                    } else {
                        // its end on the axis is where the circle nearly touches it
                        arc_kind(c, radius, zone, at)?
                    }
                }
                Err(MakeError::Unsupported(Unsupported::SpindleTorus { .. })) => {
                    out.push(
                        turned_itself()
                            .ok_or(MakeError::Unsupported(Unsupported::EllipseTouch { at }))?,
                    );
                    return Ok(());
                }
                made => made?,
            };
            // A sphere whose arc is centred beside the axis goes through the arc's ends. With the
            // centre only put on the axis it would miss them both, by up to half of how far that
            // was, and cross a side that ends tangent to it there (PF7798).
            let aside = centre.x.abs() > gamma(8) * (c.h.abs() + circle);
            let (c, radius, slid_by) = match a.through(b) {
                Some(h) if kind == Kind::Sphere && aside => {
                    let on = Rh { r: 0.0, h };
                    let radius = 0.5 * (a.distance(on) + b.distance(on));
                    (on, radius, (h - c.h).abs())
                }
                _ => (c, radius, 0.0),
            };
            let sweep_of = |p: Rh, q: Rh| {
                let (first, last) = if ccw { (p, q) } else { (q, p) };
                ccw_sweep(first.minus(c), last.minus(c))
            };
            let touch = Rh { r: 0.0, h: c.h };
            let turned = if kind == (Kind::Torus { horn: true }) {
                was
            } else {
                As::Circle(slid_by)
            };
            let slid = how.arc_slid((s, drawn), (c, radius, sweep_of(a, b)), [a, b], turned);
            // Past the touch an end on the axis stands beside it: what runs there is within the
            // resolution of the axis all along, and lies on it.
            let clear = |p: Rh| p.r != 0.0 || (p.h - c.h).abs() > zone;
            let inside = kind == Kind::Torus { horn: true } && holds_near && clear(a) && clear(b);
            let arc = |p: Rh, q: Rh| Shape::Arc {
                c,
                radius,
                ccw,
                sweep: sweep_of(p, q),
            };
            if inside {
                let mut slid = slid;
                let split = a.r != 0.0 && b.r != 0.0;
                for (k, (p, q)) in [(a, touch), (touch, b)].into_iter().enumerate() {
                    let gone = p.r == 0.0 && q.r == 0.0;
                    out.push(Piece {
                        at,
                        part: if split { Part::Of(k) } else { Part::Whole },
                        a: p,
                        b: q,
                        shape: if gone {
                            Shape::Line { given: [0.0; 2] }
                        } else {
                            arc(p, q)
                        },
                        kind: if gone { Kind::OnAxis } else { kind },
                        slid: slid.take(),
                    });
                }
            } else {
                out.push(Piece {
                    at,
                    part: Part::Whole,
                    a,
                    b,
                    shape: arc(a, b),
                    kind,
                    slid,
                });
            }
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let was = As::Horn {
                at: rh(centre).r,
                radius,
            };
            let (c, radius, kind) = arc_kind(rh(centre), radius, zone, at)?;
            // The seam where the region puts it (a mirror turns its `x`), or at the touch
            // of a horn torus.
            let seam = if kind == (Kind::Torus { horn: true }) {
                Rh { r: 0.0, h: c.h }
            } else if seam == UnitVec2::X {
                Rh {
                    r: c.r + side * radius,
                    h: c.h,
                }
            } else {
                Rh {
                    r: c.r + side * radius * seam.x,
                    h: c.h + radius * seam.y,
                }
            };
            out.push(Piece {
                at,
                part: Part::Whole,
                a: seam,
                b: seam,
                shape: Shape::Arc {
                    c,
                    radius,
                    ccw: ccw_of(sense),
                    sweep: TAU,
                },
                kind,
                slid: how.arc_slid(
                    (s, drawn),
                    (c, radius, TAU),
                    [seam; 2],
                    if kind == (Kind::Torus { horn: true }) {
                        was
                    } else {
                        As::Circle(0.0)
                    },
                ),
            });
        }
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            ..
        } => {
            let (phi0, sweep) = s
                .ellipse_angles()
                .ok_or(MakeError::Unsupported(Unsupported::Segment(at)))?;
            let (a, b) = (rh(start), rh(end));
            let minor = (-major.y * ratio, major.x * ratio);
            // A mirror turns each semi-axis's `x` and leaves the parameter alone.
            let (ax, bx) = ((side * major.x, major.y), (side * minor.0, minor.1));
            let phi = [phi0, phi0 + sweep];
            let c = rh(centre);
            if touches_axis(c, ax, bx, phi, [a, b], zone) {
                return Err(MakeError::Unsupported(Unsupported::EllipseTouch { at }));
            }
            // the whole ellipse moves with its centre, and its ends besides
            let e = how.off(centre) + how.off(start).max(how.off(end));
            let long = fmath::hypot(major.x, major.y) * ratio.max(1.0) * sweep.abs();
            let far = c.r + fmath::hypot(ax.0, bx.0);
            out.push(Piece {
                at,
                part: Part::Whole,
                a,
                b,
                shape: Shape::Ellipse {
                    c,
                    a: ax,
                    b: bx,
                    phi,
                },
                kind: Kind::Ellipse,
                slid: (e != 0.0).then(|| Slid::across(e, long, long, far)),
            });
        }
        Segment::Cubic { start, c1, c2, end } => {
            bezier_piece(&[start, c1, c2, end], &[1.0; 4], how, at, out)?;
        }
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => bezier_piece(&[start, apex, end], &[1.0, weight, 1.0], how, at, out)?,
        Segment::Bezier(ref b) => {
            let c = b.controls();
            bezier_piece(c, &vec![1.0; c.len()], how, at, out)?;
        }
        _ => return Err(MakeError::Unsupported(Unsupported::Segment(at))),
    }
    Ok(())
}

/// A loop's runs as the revolve turns them: a run of arcs ([`arc_runs`]), or a run of
/// segments of one curve (stored indices in loop order) that turns as one B-spline.
enum Item {
    Arcs(arc_runs::ArcRun),
    Curve(Vec<usize>),
}

/// The loop of `n` segments' runs of arcs `arcs` with the runs of one curve that `joins` (in
/// loop order) asks for laid over them, in loop order (an `open` chain's from its first
/// segment). A run of one curve whose segments are
/// all in one run of arcs is left to that run (the circle's exact wall); a run of arcs that
/// shares a segment with a run of one curve is broken into its segments. A loop that is one
/// run all round is its two halves, so every run has two ends.
fn curve_runs(
    arcs: Vec<arc_runs::ArcRun>,
    joins: &[bool],
    segments: &[Segment],
    open: bool,
) -> Vec<Item> {
    let n = segments.len();
    let mut curves: Vec<Vec<usize>> = crate::extrude::runs_of(joins, n)
        .into_iter()
        .filter(|run| {
            run.len() > 1
                && !arcs
                    .iter()
                    .any(|a| run.iter().all(|i| a.members.contains(i)))
        })
        .collect();
    if let [whole] = curves.as_slice()
        && whole.len() == n
        && joins.iter().take(n).all(|&j| j)
    {
        let half = whole.len() / 2;
        let (a, b) = whole.split_at(half);
        curves = [a.to_vec(), b.to_vec()]
            .into_iter()
            .filter(|r| r.len() > 1)
            .collect();
    }
    let Some(base) = curves.first().and_then(|r| r.first()).copied() else {
        return arcs.into_iter().map(Item::Arcs).collect();
    };
    let owned = |i: usize| curves.iter().any(|r| r.contains(&i));
    let mut items: Vec<(usize, Item)> = Vec::with_capacity(n);
    for run in arcs {
        if run.members.iter().any(|&i| owned(i)) {
            for &i in run.members.iter().filter(|&&i| !owned(i)) {
                if let Some(&segment) = segments.get(i) {
                    let lone = arc_runs::ArcRun {
                        segment,
                        members: vec![i],
                    };
                    items.push((i, Item::Arcs(lone)));
                }
            }
        } else if let Some(&first) = run.members.first() {
            items.push((first, Item::Arcs(run)));
        }
    }
    for run in curves {
        if let Some(&first) = run.first() {
            items.push((first, Item::Curve(run)));
        }
    }
    // An open chain's runs never cross its start: they stay in the chain's order.
    let base = if open { 0 } else { base };
    items.sort_by_key(|&(first, _)| (first + n - base) % n.max(1));
    items.into_iter().map(|(_, item)| item).collect()
}

/// The piece of a run `members` of `segments` (stored indices in loop order; `refs` their
/// references) drawn as one curve: the one B-spline its pieces are in the half-plane of
/// `how` ([`joined_pieces`](crate::loft::joined_pieces), within its `zone`), pushed on
/// `splines`, its ends put exactly at the run's ends in `(rho, h)` (on the axis within
/// `zone`). As [`bezier_piece`], its exact procedural revolution; an inner control point
/// within `zone` of the axis or across it is [`Unsupported::Segment`] at the run's first
/// segment.
fn spline_piece(
    segments: &[Segment],
    members: &[usize],
    refs: &dyn Fn(usize) -> SegmentRef,
    how: &Reading<'_>,
    splines: &mut Vec<NurbsCurve<3>>,
) -> Result<Piece, MakeError> {
    let (Some(&first), Some(&last)) = (members.first(), members.last()) else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let at = refs(first);
    let &Reading { side, zone, .. } = how;
    let segment = |i: usize| segments.get(i).ok_or(MakeError::Defect(Defect::Interval));
    // the half-plane's `(rho, h)`, affine, so each piece's form is exact
    let lift = |p: Point2| [side * p.x, p.y, 0.0];
    let pieces = members
        .iter()
        .map(|&i| crate::extrude::piece_nurbs(segment(i)?, &lift, refs(i)))
        .collect::<Result<Vec<_>, _>>()?;
    let joined = crate::loft::joined_pieces(&pieces, zone)?;
    let ends = [segment(first)?.start(), segment(last)?.end()];
    let [a, b] = ends.map(|p| how.rh(p));
    let mut pts = joined.points().to_vec();
    let count = pts.len();
    if count < 3
        || pts
            .iter()
            .skip(1)
            .take(count - 2)
            .any(|q| q[0].is_nan() || q[0] <= zone)
    {
        return Err(MakeError::Unsupported(Unsupported::Segment(at)));
    }
    if let Some(p0) = pts.first_mut() {
        *p0 = [a.r, a.h, 0.0];
    }
    if let Some(pn) = pts.last_mut() {
        *pn = [b.r, b.h, 0.0];
    }
    let e = ends.map(|p| how.off(p));
    let slid = ends_slid(e[0].max(e[1]), pts.iter().map(|q| (q[0], q[1])));
    let domain = joined.domain();
    let knots: Vec<f64> = joined
        .knot_vector()
        .knots()
        .iter()
        .map(|k| k - domain.min())
        .collect();
    let knots = KnotVector::new(joined.degree(), knots).map_err(scx_curve::CurveError::Nurbs)?;
    let curve = NurbsCurve::new(knots, pts, joined.weights().map(<[f64]>::to_vec))
        .map_err(scx_curve::CurveError::Nurbs)?;
    let len = curve.domain().max();
    splines.push(curve);
    Ok(Piece {
        at,
        part: Part::Whole,
        a,
        b,
        shape: Shape::Spline {
            id: splines.len() - 1,
            len,
        },
        kind: Kind::Ellipse,
        slid,
    })
}

/// The piece of a Bezier segment (a cubic, a hyperbola or a [`Segment::Bezier`]) of
/// `controls` and `weights` in the profile plane, read into `(rho, h)` as `how` says: its
/// exact procedural revolution (the pin's revolve of a B-spline or conic profile, rows
/// PT1004, PF1274). An end on the axis is a pole the curve crosses the axis at: its tangent
/// there runs to the next control point, off the axis. An inner control point on the axis
/// leaves a tangent touch this does not build ([`Unsupported::Segment`]); the inner points
/// off the axis, with positive weights, keep the curve off it between its ends. An inner point
/// across the axis is built only where the curve's certified reach keeps it off ([`reach_x`]):
/// the curve's own polynomial is the same whichever side a control point lies.
fn bezier_piece(
    controls: &[Point2],
    weights: &[f64],
    how: &Reading<'_>,
    at: SegmentRef,
    out: &mut Vec<Piece>,
) -> Result<(), MakeError> {
    let n = controls.len();
    let mut pts = [Rh { r: 0.0, h: 0.0 }; MAX_BEZIER_CTRL];
    let mut w = [1.0; MAX_BEZIER_CTRL];
    for (slot, (&c, &wt)) in pts
        .iter_mut()
        .zip(w.iter_mut())
        .zip(controls.iter().zip(weights))
    {
        *slot.0 = how.rh(c);
        *slot.1 = wt;
    }
    let (Some(&a), Some(&b), Some(inner)) = (
        pts.first(),
        pts.get(n.wrapping_sub(1)),
        pts.get(1..n.saturating_sub(1)),
    ) else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    if !(3..=MAX_BEZIER_CTRL).contains(&n) || inner.iter().any(|q| q.r == 0.0) {
        return Err(MakeError::Unsupported(Unsupported::Segment(at)));
    }
    let off = |p: Option<&Point2>| p.map_or(0.0, |&p| how.off(p));
    let e = off(controls.first()).max(off(controls.last()));
    let slid = ends_slid(e, pts.iter().take(n).map(|q| (q.r, q.h)));
    out.push(Piece {
        at,
        part: Part::Whole,
        a,
        b,
        shape: Shape::Bezier { pts, w, n },
        kind: Kind::Ellipse,
        slid,
    });
    Ok(())
}

/// The least rate, against the speed along it, at which a profile curve with an end on the
/// axis must leave it to cross it there ([`touches_axis`]); at most this it touches it.
pub(crate) const CROSSING_RATE: f64 = 1e-6;

/// Whether an ellipse arc `c + a cos(phi) + b sin(phi)` (in `(rho, h)`) over `phi` meets the
/// axis other than by crossing it at an end: it touches the axis inside itself, or an end on
/// the axis leaves it tangent to it.
fn touches_axis(
    c: Rh,
    a: (f64, f64),
    b: (f64, f64),
    phi: [f64; 2],
    ends: [Rh; 2],
    zone: f64,
) -> bool {
    let (lo, hi) = (phi[0].min(phi[1]), phi[0].max(phi[1]));
    let reach = fmath::hypot(a.0, b.0);
    // The nearest approach to the axis is at `top + pi`, where `rho = c.r - reach`.
    let top = fmath::atan2(b.0, a.0);
    if within(top + PI, lo, hi - lo) && c.r - reach <= zone {
        return true;
    }
    // An end on the axis must cross it: its `rho` changes at a rate that is not
    // negligible against the speed along the arc.
    [(ends[0], phi[0]), (ends[1], phi[1])]
        .into_iter()
        .any(|(p, t)| {
            let (sn, cs) = fmath::sin_cos(t);
            let drho = -a.0 * sn + b.0 * cs;
            let dh = -a.1 * sn + b.1 * cs;
            p.r == 0.0 && drho.abs() <= CROSSING_RATE * fmath::hypot(drho, dh)
        })
}

/// An arc's surface from its circle: a sphere (the centre on the axis, put there), a ring
/// torus, or a horn torus (the circle touching the axis, its centre's radius and its own
/// made one, their mean); otherwise [`Unsupported::SpindleTorus`].
fn arc_kind(c: Rh, radius: f64, zone: f64, at: SegmentRef) -> Result<(Rh, f64, Kind), MakeError> {
    if c.r == 0.0 {
        Ok((c, radius, Kind::Sphere))
    } else if c.r > radius + zone {
        Ok((c, radius, Kind::Torus { horn: false }))
    } else if (c.r - radius).abs() <= zone {
        let m = 0.5 * (c.r + radius);
        Ok((Rh { r: m, h: c.h }, m, Kind::Torus { horn: true }))
    } else {
        Err(MakeError::Unsupported(Unsupported::SpindleTorus { at }))
    }
}

/// The body being written from a plan: the vertices, parallels and meridians made so far.
struct Build<'p, 'd> {
    plan: &'p Plan,
    asm: Assembly<'d>,
    /// By `(loop, piece, angle)`: the vertex at a piece's start. One on the axis is at
    /// angle 0 only.
    vertices: BTreeMap<(usize, usize, usize), VertexId>,
    /// By `(loop, piece)`: the parallel through a piece's start, running with the turn.
    parallels: BTreeMap<(usize, usize), EdgeId>,
    /// By `(loop, piece, angle)`: a piece's meridian edge, with the sense of a use along
    /// the piece.
    meridians: BTreeMap<(usize, usize, usize), (EdgeId, Sense)>,
    /// By loop, then by piece: the shells in front of and behind its walls. A hole of a
    /// full turn sweeps a closed hollow of its own, apart from the outer loop's shell; so
    /// does each run of a loop's pieces between two of its pieces on the axis, but the one
    /// spanning the widest stretch of the axis (a half annulus on its diameter turns to a
    /// ball with a ball-shaped hollow).
    sides: Vec<Vec<[ShellId; 2]>>,
    /// Whether the walls are a sheet's.
    sheet: bool,
    /// What the curved sides leave out, where the caller records it ([`Notes::Caller`]).
    left: Option<Vec<Removed>>,
}

impl<'p, 'd> Build<'p, 'd> {
    const fn new(plan: &'p Plan, asm: Assembly<'d>, sheet: bool) -> Self {
        Self {
            plan,
            asm,
            vertices: BTreeMap::new(),
            parallels: BTreeMap::new(),
            meridians: BTreeMap::new(),
            sides: Vec::new(),
            sheet,
            left: None,
        }
    }

    fn piece(&self, l: usize, j: usize) -> Result<Piece, MakeError> {
        self.plan
            .loops
            .get(l)
            .and_then(|lp| lp.get(j))
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    fn count(&self, l: usize) -> usize {
        self.plan.loops.get(l).map_or(0, Vec::len)
    }

    /// The piece after piece `j` of loop `l`: round the loop, or for an open chain's last
    /// piece the chain's end, `count`.
    fn next(&self, l: usize, j: usize) -> usize {
        if self.plan.open {
            j + 1
        } else {
            (j + 1) % self.count(l)
        }
    }

    /// Where piece `j` of loop `l` starts; an open chain's end (`j` its count) is where its
    /// last piece ends.
    fn start(&self, l: usize, j: usize) -> Result<Rh, MakeError> {
        if self.plan.open && j > 0 && j == self.count(l) {
            return Ok(self.piece(l, j - 1)?.b);
        }
        Ok(self.piece(l, j)?.a)
    }

    /// The vertex at piece `j`'s start, at angle `k`.
    fn vertex(&mut self, l: usize, j: usize, k: usize) -> Result<VertexId, MakeError> {
        let p = self.start(l, j)?;
        let k = if p.r == 0.0 { 0 } else { k };
        if let Some(&v) = self.vertices.get(&(l, j, k)) {
            return Ok(v);
        }
        let v = self.asm.vertex(self.plan.at(p, k))?;
        self.vertices.insert((l, j, k), v);
        Ok(v)
    }

    /// The parallel through piece `j`'s start: the arc round the axis over the turn, or the
    /// whole circle of a full turn.
    fn parallel(&mut self, l: usize, j: usize) -> Result<EdgeId, MakeError> {
        if let Some(&e) = self.parallels.get(&(l, j)) {
            return Ok(e);
        }
        let p = self.start(l, j)?;
        let [k0, k1] = self.plan.ends();
        let ends = [self.vertex(l, j, k0)?, self.vertex(l, j, k1)?];
        let circle = Circle::new(self.plan.axial(p.h)?, Length::from_mm(p.r), Sense::Forward)?;
        let interval =
            Extent1d::new(0.0, self.plan.sweep).ok_or(MakeError::Defect(Defect::Interval))?;
        let e = self.asm.edge(Curve::Circle(circle), interval, ends)?;
        self.parallels.insert((l, j), e);
        Ok(e)
    }

    /// Piece `j`'s meridian edge at angle `k`, with the sense of a use from its start to its
    /// end.
    fn meridian(&mut self, l: usize, j: usize, k: usize) -> Result<(EdgeId, Sense), MakeError> {
        if let Some(&m) = self.meridians.get(&(l, j, k)) {
            return Ok(m);
        }
        let p = self.piece(l, j)?;
        let next = self.next(l, j);
        let (va, vb) = (self.vertex(l, j, k)?, self.vertex(l, next, k)?);
        let m = match p.shape {
            Shape::Line { .. } => self.asm.line(va, vb)?,
            Shape::Arc {
                c,
                radius,
                ccw,
                sweep,
            } => {
                let (first, ends, sense) = if ccw {
                    (p.a, [va, vb], Sense::Forward)
                } else {
                    (p.b, [vb, va], Sense::Reversed)
                };
                let plan = self.plan;
                let normal = plan.radial_at(k).cross(plan.axis);
                let frame = Frame::new(plan.at(c, k), normal, plan.dir(first.minus(c), k))
                    .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
                let interval =
                    Extent1d::new(0.0, sweep).ok_or(MakeError::Defect(Defect::Interval))?;
                (self.asm.edge(Curve::Circle(circle), interval, ends)?, sense)
            }
            Shape::Ellipse { .. } | Shape::Bezier { .. } | Shape::Spline { .. } => {
                let phi = p.shape.phi().unwrap_or([0.0, 1.0]);
                // The edge runs up the parameter; a use runs the piece's way.
                let (ends, sense) = if phi[1] > phi[0] {
                    ([va, vb], Sense::Forward)
                } else {
                    ([vb, va], Sense::Reversed)
                };
                let curve = self.plan.ellipse_curve(&p, k, false)?;
                let interval = curve.domain();
                (
                    self.asm
                        .edge(Curve::Nurbs(Arc::new(curve)), interval, ends)?,
                    sense,
                )
            }
        };
        self.meridians.insert((l, j, k), m);
        Ok(m)
    }

    /// Every wall, in the record's order.
    fn walls(&mut self) -> Result<Vec<Vec<Wall>>, MakeError> {
        let mut walls: Vec<Vec<Wall>> = self
            .plan
            .given
            .iter()
            .map(|&(n, _)| vec![Wall::OnAxis; n])
            .collect();
        for l in 0..self.plan.loops.len() {
            // A sheet's loops are pieces apart; a solid's holes are apart from its outer
            // loop only when the turn is whole (a partial turn's caps join them). A whole
            // turn's runs between pieces on the axis are apart too (not a cavity's lining,
            // which is written as one hollow).
            let runs = if self.plan.partial || self.plan.cavity {
                vec![0; self.count(l)]
            } else {
                self.axis_runs(l)?
            };
            let outer = self.widest_run(l, &runs)?;
            let n = runs.iter().max().map_or(0, |&r| r + 1);
            let mut shells = Vec::with_capacity(n);
            for r in 0..n {
                shells.push(if self.sheet {
                    self.asm.sheet_shell()?
                } else if self.plan.partial || (l == 0 && !self.plan.cavity && r == outer) {
                    self.asm.sides()?
                } else {
                    self.asm.hollow()?
                });
            }
            let by_piece = runs
                .iter()
                .map(|&r| shells.get(r).copied())
                .collect::<Option<Vec<_>>>()
                .ok_or(MakeError::Defect(Defect::Interval))?;
            self.sides.push(by_piece);
        }
        for l in 0..self.plan.loops.len() {
            let turned = self.plan.given.get(l).is_some_and(|&(_, t)| t);
            let mut split: Option<FaceId> = None;
            for j in 0..self.count(l) {
                let p = self.piece(l, j)?;
                self.note_left_out(&p);
                if p.kind == Kind::OnAxis {
                    continue;
                }
                let face = self.wall(l, j, &p)?;
                let slot = walls
                    .get_mut(l)
                    .and_then(|w| w.get_mut(p.at.segment))
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                match p.part {
                    Part::Whole => *slot = Wall::Face(face),
                    Part::Of(0) => split = Some(face),
                    Part::Of(_) => {
                        let first = split.take().ok_or(MakeError::Defect(Defect::Interval))?;
                        // The stored order is the given one unless the region turned the
                        // loop.
                        let (before, after) = if turned { (face, first) } else { (first, face) };
                        *slot = Wall::Split { before, after };
                    }
                }
            }
        }
        for (w, same) in walls.iter_mut().zip(&self.plan.shared) {
            for &(i, of) in same {
                let wall = w
                    .get(of)
                    .cloned()
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                *w.get_mut(i).ok_or(MakeError::Defect(Defect::Interval))? = wall;
            }
        }
        Ok(walls)
    }

    /// Records what a curved piece's wall leaves out or fills, an end or its circle's centre put on
    /// the axis or its circle made to touch it (PF7684, [`Piece::slid`]), and what a straight one's
    /// does (PF7446): laid on the plane at its
    /// middle height ([`flattened`]), or with an end within the resolution of the axis put on it
    /// ([`onto_axis`]). By the profile's own numbers alone: a side is square to the axis where its
    /// ends' heights are one number, an end on it where its distance is 0. Where the frame stands
    /// decides nothing.
    fn note_left_out(&mut self, p: &Piece) {
        let turn = self.plan.sweep;
        if let Some(slid) = p.slid {
            match &mut self.left {
                Some(left) => left.push(slid.turned(turn)),
                None => self.asm.note_removed(slid.turned(turn)),
            }
        }
        let Shape::Line { given } = p.shape else {
            return;
        };
        if self.left.is_some() || p.a.h == p.b.h {
            return;
        }
        let [a, b] = [p.a, p.b].map(|e| Point3::new(e.r, 0.0, e.h));
        if matches!(p.kind, Kind::Plane { .. }) {
            let axis = (Point3::ORIGIN, Vec3::new(0.0, 0.0, 1.0));
            self.asm
                .note_removed(flattened([a, b], axis, turn, sizes(&[a, b])));
        }
        let e = given
            .iter()
            .zip([p.a.r, p.b.r])
            .filter(|&(_, put)| put == 0.0)
            .fold(0.0, |m: f64, (&g, _)| m.max(g));
        let far = given[0].max(given[1]);
        if let Some(r) = onto_axis(e, far, p.a.h - p.b.h, turn) {
            self.asm.note_removed(r);
        }
    }

    /// The wall of piece `j` of loop `l`.
    fn wall(&mut self, l: usize, j: usize, p: &Piece) -> Result<FaceId, MakeError> {
        let surface = self.plan.surface(p)?;
        if let Some(phi) = p.shape.phi() {
            return self.ellipse_wall(l, j, p, surface, phi);
        }
        let next = self.next(l, j);
        let flip = self.plan.facing < 0.0;
        let turn = |s: Sense| if flip { s.reversed() } else { s };
        let plane = matches!(p.kind, Kind::Plane { .. });
        if plane && !self.plan.partial {
            // A whole annulus or disc: a circle per end off the axis, the wider first.
            let mut rings = Vec::with_capacity(2);
            for (v, r, s) in [(j, p.a.r, Sense::Forward), (next, p.b.r, Sense::Reversed)] {
                if r != 0.0 {
                    rings.push((r, vec![(self.parallel(l, v)?, turn(s))]));
                }
            }
            rings.sort_by(|x, y| y.0.total_cmp(&x.0));
            let loops: Vec<_> = rings.into_iter().map(|(_, u)| u).collect();
            return self.asm.face_between(surface, &loops, self.sides(l, j)?);
        }
        // For a loop with the solid on its left in the half-plane: along the start's
        // parallel with the turn, out along the end meridian, back along the end's
        // parallel, back along the start meridian. A pole is the face's own collapsed
        // edge; a plane passes through it.
        let [k0, k1] = self.plan.ends();
        let mut uses = Vec::with_capacity(4);
        self.rim(&mut uses, l, j, p.a, Sense::Forward, plane)?;
        uses.push(self.meridian(l, j, k1)?);
        self.rim(&mut uses, l, next, p.b, Sense::Reversed, plane)?;
        let (e, s) = self.meridian(l, j, k0)?;
        uses.push((e, s.reversed()));
        if flip {
            uses.reverse();
            for u in &mut uses {
                u.1 = u.1.reversed();
            }
        }
        self.asm.face_between(surface, &[uses], self.sides(l, j)?)
    }

    /// The wall of an ellipse piece on its procedural revolution, with its pcurves written
    /// out: `u` turns about the axis from the start meridian, `v` runs the generator, so
    /// every edge is a line in uv. The loop is counter-clockwise in uv (front outside):
    /// along the lower parallel, up the end meridian, back along the upper parallel and
    /// down the start meridian. The generator runs with the piece on the `+x` side, so the
    /// piece's start is the lower end there and the upper end on the mirrored side.
    fn ellipse_wall(
        &mut self,
        l: usize,
        j: usize,
        p: &Piece,
        surface: Surface,
        phi: [f64; 2],
    ) -> Result<FaceId, MakeError> {
        let plan = self.plan;
        let next = self.next(l, j);
        let s = (phi[1] - phi[0]).signum() * plan.facing;
        let mirrored = plan.facing < 0.0;
        // `v` is the generator's parameter over `[0, n]`, which runs up the ellipse's `phi`
        // for `s > 0` and down it otherwise.
        // `v`'s span: the ellipse's rational pieces (a quarter of its parameter at most), a
        // Bezier's `[0, 1]`, a joined run's `[0, len]`.
        let n = match p.shape {
            Shape::Spline { len, .. } => len,
            _ => ((phi[1] - phi[0]).abs() / FRAC_PI_2).ceil().max(1.0),
        };
        let (lo, hi) = if mirrored {
            ((next, p.b), (j, p.a))
        } else {
            ((j, p.a), (next, p.b))
        };
        let (v_lo, v_hi) = (0.0, n);
        let [k0, k1] = plan.ends();
        let sweep = plan.sweep;
        let arcs = Arcs::turn(1.0);
        // The surface's `u` is the turn's rational arc parameter, not the angle: a whole
        // turn ends at 1, a partial one at the parameter of its end angle.
        let end_u = if plan.partial {
            arcs.parameter(sweep)
        } else {
            1.0
        };
        let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
        let turn = Extent1d::new(0.0, sweep).ok_or(MakeError::Defect(Defect::Interval))?;
        let line = |o: [f64; 2], d: [f64; 2]| {
            Line2::new(Point2::new(o[0], o[1]), Vec2::new(d[0], d[1]))
                .map_err(|e| MakeError::Defect(Defect::Curve(e)))
        };
        let pc = |curve: Line2, interval: Extent1d| UseGeom::Pcurve {
            curve: Curve2::Line(curve),
            interval,
        };
        // A parallel at `v` over the angle from the start meridian, in its own parameter
        // (the angle), run forward (`up`) or back; a pole is a collapsed edge, whose use
        // runs the way the loop does.
        let ring = |this: &mut Self, (at, q): (usize, Rh), v: f64, up: bool| {
            let along = |start: f64, sense: Sense| {
                AngleLine2::new(arcs, AngleAxis::U, start, sense, v, 0.0)
                    .map(|a| UseGeom::Pcurve {
                        curve: Curve2::AngleLine(a),
                        interval: turn,
                    })
                    .map_err(|e| MakeError::Defect(Defect::Curve(e)))
            };
            Ok::<_, MakeError>(if q.r == 0.0 {
                let vertex = this.vertex(l, at, 0)?;
                let edge = this.asm.collapsed(vertex)?;
                // A line in `u` from one meridian to the other, over the edge's `[0, 1]`.
                let (from, d) = if up { (0.0, end_u) } else { (end_u, -end_u) };
                let geom = pc(line([from, v], [d, 0.0])?, unit);
                EdgeUse::new(edge, Sense::Forward, geom)
            } else {
                let edge = this.parallel(l, at)?;
                let sense = if up { Sense::Forward } else { Sense::Reversed };
                EdgeUse::new(edge, sense, along(0.0, Sense::Forward)?)
            })
        };
        let (edge_0, along) = self.meridian(l, j, k0)?;
        let (edge_1, _) = self.meridian(l, j, k1)?;
        // Up the meridian is along the piece's travel on the `+x` side, against it mirrored.
        let up = if mirrored { along.reversed() } else { along };
        let meridian = Extent1d::new(0.0, n).ok_or(MakeError::Defect(Defect::Interval))?;
        let v0 = if s > 0.0 { 0.0 } else { n };
        let bottom = ring(self, lo, v_lo, true)?;
        let top = ring(self, hi, v_hi, false)?;
        let uses = vec![
            bottom,
            EdgeUse::new(edge_1, up, pc(line([end_u, v0], [0.0, s])?, meridian)),
            top,
            EdgeUse::new(
                edge_0,
                up.reversed(),
                pc(line([0.0, v0], [0.0, s])?, meridian),
            ),
        ];
        let sides = self.sides(l, j)?;
        self.asm
            .face_records_between(surface, vec![LoopRecord::new(uses)], sides)
    }

    fn sides(&self, l: usize, j: usize) -> Result<[ShellId; 2], MakeError> {
        self.sides
            .get(l)
            .and_then(|s| s.get(j))
            .copied()
            .ok_or(MakeError::Defect(Defect::Interval))
    }

    /// Loop `l`'s pieces numbered by run: a run is the pieces between two pieces on the axis
    /// (those are numbered 0, unused: they have no wall). A loop with at most one piece on the axis is
    /// one run, 0. An open chain's runs are numbered from its start, a run ending at each piece
    /// on the axis.
    fn axis_runs(&self, l: usize) -> Result<Vec<usize>, MakeError> {
        let n = self.count(l);
        let on = |j: usize| self.piece(l, j).map(|p| p.kind == Kind::OnAxis);
        let mut first = None;
        for j in 0..n {
            if on(j)? {
                first = Some(j);
                break;
            }
        }
        let mut runs = vec![0; n];
        let Some(first) = first else {
            return Ok(runs);
        };
        if self.plan.open {
            // An open chain's runs are in its order: nothing joins its end to its start.
            let (mut r, mut seen) = (0, false);
            for (j, slot) in runs.iter_mut().enumerate() {
                if on(j)? {
                    r += usize::from(seen);
                    seen = false;
                } else {
                    *slot = r;
                    seen = true;
                }
            }
            return Ok(runs);
        }
        let mut r = 0;
        let mut seen = false;
        for j in (first + 1..n).chain(0..=first) {
            if on(j)? {
                r += usize::from(seen);
                seen = false;
            } else {
                if let Some(slot) = runs.get_mut(j) {
                    *slot = r;
                }
                seen = true;
            }
        }
        Ok(runs)
    }

    /// The run of `runs` whose pieces' ends span the widest stretch along the axis: the one
    /// the others lie inside.
    fn widest_run(&self, l: usize, runs: &[usize]) -> Result<usize, MakeError> {
        let mut span: Vec<(f64, f64)> = Vec::new();
        for (j, &r) in runs.iter().enumerate() {
            let p = self.piece(l, j)?;
            if p.kind == Kind::OnAxis {
                continue;
            }
            if span.len() <= r {
                span.resize(r + 1, (f64::INFINITY, f64::NEG_INFINITY));
            }
            if let Some(s) = span.get_mut(r) {
                *s = (s.0.min(p.a.h).min(p.b.h), s.1.max(p.a.h).max(p.b.h));
            }
        }
        Ok(span
            .iter()
            .enumerate()
            .max_by(|a, b| (a.1.1 - a.1.0).total_cmp(&(b.1.1 - b.1.0)))
            .map_or(0, |(r, _)| r))
    }

    /// The use at vertex `j` (at `p`) of a wall: its parallel in `sense`, or on the axis a
    /// collapsed edge of its own (none for a plane).
    fn rim(
        &mut self,
        uses: &mut Vec<(EdgeId, Sense)>,
        l: usize,
        j: usize,
        p: Rh,
        sense: Sense,
        plane: bool,
    ) -> Result<(), MakeError> {
        if p.r != 0.0 {
            uses.push((self.parallel(l, j)?, sense));
        } else if !plane {
            let v = self.vertex(l, j, 0)?;
            uses.push((self.asm.collapsed(v)?, Sense::Forward));
        }
        Ok(())
    }

    /// A partial turn's cap at its start or its end: the region's own loops at that angle,
    /// the outer one first, its front facing out of the turn.
    fn cap(&mut self, end: bool) -> Result<FaceId, MakeError> {
        let k = usize::from(end);
        let plan = self.plan;
        let radial = plan.radial_at(k);
        let normal = if end {
            plan.axis.cross(radial)
        } else {
            radial.cross(plan.axis)
        };
        let frame =
            Frame::new(plan.origin, normal, radial).ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        // Seen from the start cap's front the half-plane's `(rho, h)` turn counter-clockwise,
        // so the loops run as the region's on the `+x` side; the end cap is the other way.
        let along = (plan.facing > 0.0) != end;
        let mut loops = Vec::with_capacity(plan.loops.len());
        for l in 0..plan.loops.len() {
            let mut uses = Vec::with_capacity(self.count(l));
            for j in 0..self.count(l) {
                uses.push(self.meridian(l, j, k)?);
            }
            if !along {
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
