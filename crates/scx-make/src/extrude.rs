// Written for solidcorex. Apache-2.0.
//! The extrusion: a planar region swept along its frame's z axis between two heights, one
//! wall face per segment of each loop and a planar cap at each height (research 72 §4.2).
//!
//! The region is in the frame's `x, y` plane; a point `(x, y)` of it at height `z` is
//! `origin + x X + y Y + z Z`. Each loop gives a ring of vertices at each height, one per
//! segment start (a whole circle has its one at its seam), the rim edges between them, and a
//! vertical edge at each vertex. A line's wall is a plane, an arc's or a circle's a cylinder
//! about the vertical through its centre, convex (`Forward`) for a counter-clockwise arc and
//! concave for a clockwise one, so that every wall's front faces away from the solid.
//!
//! An ellipse arc or a cubic (research 72 MK18) is the exact NURBS curve it is: a cubic its
//! Bézier over `[0, 1]`, an ellipse arc rational quadratic pieces over `[0, n]`, each at most
//! a quarter of its parameter. Its rims are that curve placed at each height, and its wall
//! the surface of linear extrusion of the curve along the z axis, `S(u, v) = G(u) + v z`,
//! written as the exact NURBS surface it is: the curve's knots in `u`, degree 1 in `v` over
//! the heights, its net the curve's control points at each height (so its `v = lo, hi` iso
//! curves are the rims to the bit, and two runs give records `Brep::same_content` can
//! compare: a procedural surface compares by address). Every pcurve on it is a line: the
//! rims `v` constant, the uprights `u` constant.
//! Its front, `S_u x S_v`, is right of the direction of travel, as every other wall's.

use core::f64::consts::{FRAC_PI_2, TAU};
use scx_brep::op::Cx;
use std::sync::Arc;

use scx_brep::{Brep, Document, EdgeId, EdgeUse, FaceId, Fin, LoopRecord, UseGeom, VertexId};
use scx_curve::{Circle, Curve, Curve2, Line2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Drawn, LoopId, Polycurve, Region, Segment, SegmentRef};
use scx_surface::{Cylinder, Plane, Surface, SurfaceError};

use crate::Made;
use crate::assembly::Assembly;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::face_nurbs::face_surface;

/// The two heights an extrusion runs between, along its frame's z axis (mm). Either order:
/// an end below the start extrudes along `-z`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Span {
    /// The height of the start cap.
    pub start: Length,
    /// The height of the end cap.
    pub end: Length,
}

impl Span {
    /// From `start` to `end`.
    #[must_use]
    pub const fn new(start: Length, end: Length) -> Self {
        Self { start, end }
    }
}

/// The faces of an extrusion, by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ExtrudeFaces {
    /// The cap at the span's start: its front faces away from the end.
    pub start: FaceId,
    /// The cap at the span's end.
    pub end: FaceId,
    /// The wall of each segment, `[loop][segment]`: loop 0 is the outer loop and loop
    /// `1 + k` hole `k`, each segment at its index as given to
    /// [`Region::new`], whichever way the region turned the loop. The segments of one run
    /// ([`extrude_joined`]) share their run's one wall, so a wall covers exactly the
    /// segments that name it.
    pub walls: Vec<Vec<FaceId>>,
}

/// Extrudes `region`, placed in `frame`'s `x, y` plane, along `frame`'s z axis from
/// `span.start` to `span.end`.
///
/// # Errors
///
/// - [`Refusal::Resolution`] when the region was built at a resolution other than `doc`'s.
/// - [`Refusal::Span`] when a height is not finite or they are not more than the
///   resolution apart.
/// - [`Unsupported::Segment`] for a segment kind other than a line, an arc, a circle, an
///   ellipse arc or a cubic.
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
///
/// A profile the planar layer refuses never reaches here: `Region::new`'s error converts to
/// [`MakeError`] by `?`, as [`Refusal::Profile`] or, undecided,
/// [`Unsupported::Profile`](crate::Unsupported::Profile).
pub fn extrude(
    region: &Region,
    frame: &Frame,
    span: Span,
    cx: &mut Cx<'_>,
) -> Result<Made<ExtrudeFaces>, MakeError> {
    extrude_joined(region, &[], frame, span, cx)
}

/// [`extrude`] with the region's segments known by the curves they were drawn as:
/// `joins[l][i]` where segment `i` of loop `l` (numbered as in [`ExtrudeFaces::walls`],
/// as given to [`Region::new`]) goes on the curve of segment `i - 1` (a loop's first on its
/// last), as the pieces of one ellipse or spline do. A missing entry is `false`.
///
/// Each run of segments of one curve makes one wall, the run cut where the pin's extrusion
/// cuts a drawn curve ([`cut_where_pin_parts`]: kept only between lines that carry on
/// straight, whose wall is the one plane of the one line they are, and between free-form
/// pieces of one degree that go on smoothly; a line, an arc or a circle keeps its own plane or
/// cylinder): any other run's wall is the linear extrusion of the one
/// B-spline the run's pieces are, exactly ([`joined_pieces`](crate::loft::joined_pieces),
/// raised to the run's highest degree where pieces differ), with one rim edge at each height
/// and uprights only where runs meet; a loop that is one run all round makes one wall with
/// one seam, at its first segment's start. [`ExtrudeFaces::walls`] gives each segment its
/// run's wall (the pin's `ops::sweep::join_profile_pieces`, which SolidCraft's extrusion
/// joins its runs with, `kernel::smlib_sweeps::curves`).
///
/// # Errors
///
/// As [`extrude`]; and the joining's refusals ([`MakeError::Loft`]) for a run whose pieces
/// cannot be one B-spline.
pub fn extrude_joined(
    region: &Region,
    joins: &[Vec<bool>],
    frame: &Frame,
    span: Span,
    cx: &mut Cx<'_>,
) -> Result<Made<ExtrudeFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    if region.resolution() != doc.resolution() {
        return Err(MakeError::Refused(Refusal::Resolution {
            region: region.resolution(),
            document: doc.resolution(),
        }));
    }
    let floor = doc.resolution().zone();
    let (start, end) = (span.start.mm(), span.end.mm());
    let apart = (end - start).abs();
    // NaN is not finite and not above the floor, so it is refused here too.
    if !(start.is_finite() && end.is_finite() && apart.is_finite() && apart > floor.mm()) {
        return Err(MakeError::Refused(Refusal::Span { start, end, floor }));
    }
    let (lo, hi) = if start < end {
        (start, end)
    } else {
        (end, start)
    };
    let place = Place::of(frame);
    let mut asm = Assembly::new(doc)?;
    let faces = extrude_into(&mut asm, region, joins, &place, [lo, hi], start < end)?;
    Ok(Made {
        body: asm.finish()?,
        faces,
    })
}

/// The faces of an open extrusion ([`extrude_sheet`]).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SheetWalls {
    /// The wall of each segment of the polycurve, in its order.
    pub walls: Vec<FaceId>,
}

/// The open (uncapped) extrusion of `profile`, placed in `frame`'s `x, y` plane, along
/// `frame`'s z axis from `span.start` to `span.end`: the walls alone, as one sheet (the
/// outside on both sides of each face), with no caps (the pin's `sweep::extrude` with `cap`
/// false, straight: `create_linear_sweep`, a wall per curve). Each segment sweeps its wall
/// as [`extrude`]'s do (a line a plane, an arc or a circle a cylinder, an ellipse arc or a
/// cubic its exact surface of linear extrusion), between a rim edge at each height; an
/// upright joins the rims at each joint and, for an open polycurve, at each end, where the
/// sheet's free boundary runs. A closed polycurve sweeps a tube open at both ends.
///
/// # Errors
///
/// - [`Refusal::Resolution`] when the polycurve was built at a resolution other than
///   `doc`'s.
/// - [`Refusal::Span`] when a height is not finite or they are not more than the
///   resolution apart.
/// - [`Unsupported::Segment`] for a segment kind other than a line, an arc, a circle, an
///   ellipse arc or a cubic.
/// - A [`Defect`] when the body does not finish, or [`MakeError::Full`].
pub fn extrude_sheet(
    profile: &Polycurve,
    frame: &Frame,
    span: Span,
    cx: &mut Cx<'_>,
) -> Result<Made<SheetWalls>, MakeError> {
    extrude_sheet_joined(profile, &[], frame, span, cx)
}

/// [`extrude_sheet`] with the segments that continue the one before them as one curve:
/// `joins[i]` where segment `i` starts at a joint within one piece (the Bézier spans of one
/// NURBS curve), so the two make one run with one wall each and no upright between them, as
/// [`extrude_joined`] does for a region's loops. Missing entries are false; an open
/// polycurve's first segment always starts a run.
///
/// # Errors
///
/// As [`extrude_sheet`].
pub fn extrude_sheet_joined(
    profile: &Polycurve,
    joins: &[bool],
    frame: &Frame,
    span: Span,
    cx: &mut Cx<'_>,
) -> Result<Made<SheetWalls>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    if profile.resolution() != doc.resolution() {
        return Err(MakeError::Refused(Refusal::Resolution {
            region: profile.resolution(),
            document: doc.resolution(),
        }));
    }
    let floor = doc.resolution().zone();
    let (start, end) = (span.start.mm(), span.end.mm());
    let apart = (end - start).abs();
    // NaN is not finite and not above the floor, so it is refused here too.
    if !(start.is_finite() && end.is_finite() && apart.is_finite() && apart > floor.mm()) {
        return Err(MakeError::Refused(Refusal::Span { start, end, floor }));
    }
    let (lo, hi) = if start < end {
        (start, end)
    } else {
        (end, start)
    };
    let place = Place::of(frame);
    let mut asm = Assembly::one_sheet(doc)?;
    let at = |segment: usize| SegmentRef {
        in_loop: LoopId::Outer,
        segment,
    };
    let ring = ring(
        &mut asm,
        &place,
        profile.segments(),
        joins,
        [lo, hi],
        &at,
        profile.closed(),
        Lines::Part,
        &mut Pins::none(),
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: SheetWalls { walls: ring.walls },
    })
}

/// The walls [`extrude`] makes of `region` between heights `lo < hi`, without caps, as one
/// sheet (the outside on both sides of each face).
pub(crate) fn extrude_walls(
    region: &Region,
    frame: &Frame,
    [lo, hi]: [f64; 2],
    doc: Document,
) -> Result<Brep, MakeError> {
    // the walls alone are a sheet whose loops' walls would meet at a pinch's upright
    region.unpinched()?;
    let place = Place::of(frame);
    let mut asm = Assembly::one_sheet(&doc)?;
    for (l, turned, in_loop) in loops_of(region) {
        let n = l.segments().len();
        let at = |i: usize| given(in_loop, turned, n, i);
        ring(
            &mut asm,
            &place,
            l.segments(),
            &[],
            [lo, hi],
            &at,
            true,
            Lines::Part,
            &mut Pins::none(),
        )?;
    }
    asm.finish()
}

/// The loops of `region` as the writer takes them, each with whether the region turned it
/// and its id, in the order outer, holes.
pub(crate) fn loops_of(region: &Region) -> impl Iterator<Item = (&scx_planar::Loop, bool, LoopId)> {
    let loops = core::iter::once(region.outer()).chain(region.holes());
    let reversed =
        core::iter::once(region.outer_reversed()).chain(region.holes_reversed().iter().copied());
    let ids = core::iter::once(LoopId::Outer).chain((0..region.holes().len()).map(LoopId::Hole));
    loops.zip(reversed).zip(ids).map(|((l, t), id)| (l, t, id))
}

/// Which segments of a loop of `n` go on the curve of the one before them, in the order the
/// region runs the loop, from `given` in the order [`Region::new`] was given it (a missing
/// entry `false`). Turned, region segment `k` is given segment `n - 1 - k`, and the one
/// before it given segment `n - k`, which goes on it when given `n - k` joins.
pub(crate) fn joins_in_loop(given: &[bool], turned: bool, n: usize) -> Vec<bool> {
    let at = |i: usize| given.get(i % n.max(1)).copied().unwrap_or(false);
    (0..n)
        .map(|k| if turned { at(n - k) } else { at(k) })
        .collect()
}

/// The free-form degree of `s` as the pin reads it (`kernel-solidcore`'s `free_form_degree`):
/// a conic or an ellipse arc 2 (the pin joins an ellipse's rational quarters), a cubic 3, a
/// Bezier its degree; a line, an arc or a circle none.
#[must_use]
pub(crate) fn free_form_degree(s: &Segment) -> Option<usize> {
    match s {
        Segment::Conic { .. } | Segment::Ellipse { .. } => Some(2),
        Segment::Cubic { .. } => Some(3),
        Segment::Bezier(b) => Some(b.degree()),
        _ => None,
    }
}

/// Whether the pin goes on as one wall from `before` to `here` where its caller says they are
/// pieces of one curve (`kernel-solidcore`'s `whole_side_pieces`): both free-form of one
/// degree ([`free_form_degree`]). A line or an arc keeps its own plane, cylinder or torus, and
/// mixed degrees part. The pin reads no tangent here; the caller's word is the joint.
#[must_use]
pub(crate) fn one_curve_kinds(before: &Segment, here: &Segment) -> bool {
    free_form_degree(before).is_some_and(|d| free_form_degree(here) == Some(d))
}

/// The pin's bar, relative to the lengths, within which a line carries on from the one before
/// it in one straight line (`solidcraft_math::numbered::continues_straight`): the gap at their
/// joint and the cross product of their directions.
const STRAIGHT_ON: f64 = 1e-9;

/// Whether the line `b` carries on from the line `a` in the same straight line, the pin's
/// `continues_straight` (#1788), which `whole_side_pieces` merges into one line: the joint
/// within [`STRAIGHT_ON`] of both lengths, the directions alike and their turn within
/// rounding of none. Anything but two lines is not.
#[must_use]
pub(crate) fn continues_straight(a: &Segment, b: &Segment) -> bool {
    let (Segment::Line { start: a0, end: a1 }, Segment::Line { start: b0, end: b1 }) = (*a, *b)
    else {
        return false;
    };
    let (u, v) = (a1 - a0, b1 - b0);
    let (lu, lv) = (u.length(), v.length());
    lu > 0.0
        && lv > 0.0
        && (b0 - a1).length() <= STRAIGHT_ON * (lu + lv)
        && u.x * v.x + u.y * v.y > 0.0
        && (u.x * v.y - u.y * v.x).abs() <= STRAIGHT_ON * lu * lv
}

/// Whether lines that carry on straight join ([`cut_where_pin_parts`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Lines {
    /// They make one wall, the plane of the one line they are: a solid's walls, the pin's
    /// `extrude_whole_sides` (`merged_lines(continues_straight)`, #1788).
    Merge,
    /// Each keeps its own wall: a sheet's, the pin's `extrude_sheet_whole_curves`, which
    /// joins only free-form pieces.
    Part,
}

/// Whether one of `before` and `here` is a line and the other free-form ([`free_form_degree`]):
/// with the joint asked (one drawn curve) and the curvature going on across it
/// ([`scx_planar::one_wall_across`]: zero on the free-form side), the line is a straight span
/// of that spline. A region reads a cubic span that lies along its chord as its line
/// ([`Segment::exact_form`], row `PF1126`), where the pin's pieces of a drawn spline stay its
/// cubics, so the spline is still one wall (rows `PF2665`, `PF2666`: SolidCraft's extruded
/// spline edge and curling sheet, cut at their straight spans by `PF2619`). A line meeting a
/// cubic at a tangent with the cubic still turning keeps its own plane.
fn straight_span(before: &Segment, here: &Segment) -> bool {
    let line = |s: &Segment| matches!(s, Segment::Line { .. });
    (line(before) && free_form_degree(here).is_some())
        || (free_form_degree(before).is_some() && line(here))
}

/// `joins` (in loop order) kept only where the pin's extrusion keeps one wall across the
/// joint (`kernel-solidcore`'s `whole_side_pieces`, then `p3::sweeps::joined_free_form`): two
/// lines that carry on straight ([`continues_straight`]), which the run's wall sweeps as the
/// one line they are, into one plane (only for [`Lines::Merge`]); two free-form pieces of one degree
/// ([`one_curve_kinds`]), or a spline's straight span and its neighbour ([`straight_span`]),
/// where one wall goes on across the joint ([`scx_planar::one_wall_across`]). Every other
/// joint is cut, so a line keeps its plane and an arc its cylinder, also between arcs of one
/// circle or at an arc's G2 joint with a cubic.
pub(crate) fn cut_where_pin_parts(
    joins: &mut [bool],
    segments: &[Segment],
    zone: f64,
    lines: Lines,
) {
    let n = segments.len();
    for (i, joined) in joins.iter_mut().enumerate().take(n) {
        if !*joined {
            continue;
        }
        let (Some(before), Some(here)) = (segments.get((i + n - 1) % n), segments.get(i)) else {
            continue;
        };
        *joined = (lines == Lines::Merge && continues_straight(before, here))
            || ((one_curve_kinds(before, here) || straight_span(before, here))
                && scx_planar::one_wall_across(before, here, zone));
    }
}

/// The runs of a loop of `n` segments (`joins` in loop order): each its segments' indices in
/// loop order, a run starting at a segment that does not join the one before it. A loop
/// whose every segment joins is one run from segment 0.
pub(crate) fn runs_of(joins: &[bool], n: usize) -> Vec<Vec<usize>> {
    let joined = |i: usize| joins.get(i).copied().unwrap_or(false);
    let Some(first) = (0..n).find(|&i| !joined(i)) else {
        return if n == 0 {
            Vec::new()
        } else {
            vec![(0..n).collect()]
        };
    };
    let mut runs: Vec<Vec<usize>> = Vec::new();
    for i in (first..n).chain(0..first) {
        match runs.last_mut() {
            Some(run) if joined(i) => run.push(i),
            _ => runs.push(vec![i]),
        }
    }
    runs
}

/// Segment `i` of a loop of `n` as `Region::new` was given it, `turned` when the region ran
/// the loop the other way.
pub(crate) const fn given(in_loop: LoopId, turned: bool, n: usize, i: usize) -> SegmentRef {
    SegmentRef {
        in_loop,
        segment: if turned { n - 1 - i } else { i },
    }
}

/// Writes the solid of `region` between heights `[lo, hi]` into the solid `asm` is on: the
/// walls, then the two caps. `ascending` is whether the span started at `lo`.
pub(crate) fn extrude_into(
    asm: &mut Assembly<'_>,
    region: &Region,
    joins: &[Vec<bool>],
    place: &Place,
    [lo, hi]: [f64; 2],
    ascending: bool,
) -> Result<ExtrudeFaces, MakeError> {
    let mut pins = Pins::of(region.pinches());
    let (faces, rings) = component_into(asm, region, joins, place, [lo, hi], ascending, &mut pins)?;
    pins.order(
        asm,
        |p| {
            let k = region
                .pinches()
                .iter()
                .position(|&q| q == p)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            region
                .pinch_rays(k)
                .into_iter()
                .map(|(at, leaving)| Ok((wall_of(&rings, at)?, leaving)))
                .collect()
        },
        [lo, hi],
    )?;
    Ok(faces)
}

/// The wall of segment `at` (numbered as the region orients it) among a region's `rings`
/// (outer loop first).
fn wall_of(rings: &[Ring], at: SegmentRef) -> Result<FaceId, MakeError> {
    let l = match at.in_loop {
        LoopId::Outer => 0,
        LoopId::Hole(h) => h + 1,
    };
    rings
        .get(l)
        .and_then(|r| r.walls.get(at.segment))
        .copied()
        .ok_or(MakeError::Defect(Defect::Interval))
}

/// [`extrude_into`]'s walls and caps of `region`, each vertex at one of `pins` shared with
/// whatever else goes through it; the uprights there are put in order by the caller, once
/// every face through them is made. Returns the faces and the rings.
fn component_into(
    asm: &mut Assembly<'_>,
    region: &Region,
    joins: &[Vec<bool>],
    place: &Place,
    [lo, hi]: [f64; 2],
    ascending: bool,
    pins: &mut Pins,
) -> Result<(ExtrudeFaces, Vec<Ring>), MakeError> {
    let mut rings = Vec::with_capacity(1 + region.holes().len());
    let mut walls = Vec::with_capacity(1 + region.holes().len());
    for (k, (l, turned, in_loop)) in loops_of(region).enumerate() {
        let n = l.segments().len();
        let at = |i: usize| given(in_loop, turned, n, i);
        let joined = joins_in_loop(joins.get(k).map_or(&[], Vec::as_slice), turned, n);
        let ring = ring(
            asm,
            place,
            l.segments(),
            &joined,
            [lo, hi],
            &at,
            true,
            Lines::Merge,
            pins,
        )?;
        let mut as_given = ring.walls.clone();
        if turned {
            as_given.reverse();
        }
        walls.push(as_given);
        rings.push(ring);
    }
    let top_frame = Frame::new(place.at(Point2::new(0.0, 0.0), hi), place.z, place.x)
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let top_loops: Vec<Vec<(EdgeId, Sense)>> = if region.pinches().is_empty() {
        rings.iter().map(|r| r.top.clone()).collect()
    } else {
        walked(&region.walks(), &rings, |r| &r.top)?
    };
    let top = asm.face(Surface::Plane(Plane::new(top_frame)), &top_loops)?;
    let bottom_frame = Frame::new(place.at(Point2::new(0.0, 0.0), lo), place.z * -1.0, place.x)
        .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
    let bottom_loops: Vec<Vec<(EdgeId, Sense)>> = if region.pinches().is_empty() {
        rings.iter().map(|r| r.bottom.clone()).collect()
    } else {
        walked(&region.walks(), &rings, |r| &r.bottom)?
    }
    .into_iter()
    .map(|l| l.iter().rev().map(|&(e, s)| (e, s.reversed())).collect())
    .collect();
    let bottom = asm.face(Surface::Plane(Plane::new(bottom_frame)), &bottom_loops)?;
    let (start, end) = if ascending {
        (bottom, top)
    } else {
        (top, bottom)
    };
    Ok((ExtrudeFaces { start, end, walls }, rings))
}

/// The faces of an extruded profile as drawn ([`extrude_drawn`]): its region's, and each
/// lobe's, by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DrawnFaces {
    /// The region's ([`Drawn::region`]), its walls numbered as built there
    /// ([`Drawn::given`] maps them to the segments given).
    pub region: ExtrudeFaces,
    /// Each lobe's ([`Drawn::lobes`]), in order: its own two caps and its circle's wall
    /// (`walls[0][0]`; [`Drawn::lobe_given`] names the circle given).
    pub lobes: Vec<ExtrudeFaces>,
}

/// Extrudes a profile as drawn ([`scx_planar::Region::drawn`]), placed in `frame`'s `x, y`
/// plane, along `frame`'s z axis from `span.start` to `span.end`: [`extrude_joined`] of its
/// region with [`Drawn::joins`], and each lobe's extrusion beside it in the same solid.
///
/// A lobe meets the rest only at points ([`Drawn::joints`]), so its caps are faces of their
/// own (a face is connected), sharing the joint's vertex at each height with the region's
/// caps; the joint's upright is one straight edge that every wall through it uses, its fins
/// in the radial order the profile certified, as a region's own pinches are
/// ([`Region::with_pinches`]). The solid is one body: an outward lobe extrudes to a cylinder
/// touching the prism along one line, as the pin's one face whose loop passes the joint
/// twice extrudes.
///
/// # Errors
///
/// As [`extrude_joined`].
pub fn extrude_drawn(
    drawn: &Drawn,
    frame: &Frame,
    span: Span,
    cx: &mut Cx<'_>,
) -> Result<Made<DrawnFaces>, MakeError> {
    let doc = cx.doc;
    cx.stop.check()?;
    let region = drawn.region();
    if region.resolution() != doc.resolution() {
        return Err(MakeError::Refused(Refusal::Resolution {
            region: region.resolution(),
            document: doc.resolution(),
        }));
    }
    let floor = doc.resolution().zone();
    let (start, end) = (span.start.mm(), span.end.mm());
    let apart = (end - start).abs();
    // NaN is not finite and not above the floor, so it is refused here too.
    if !(start.is_finite() && end.is_finite() && apart.is_finite() && apart > floor.mm()) {
        return Err(MakeError::Refused(Refusal::Span { start, end, floor }));
    }
    let (lo, hi) = if start < end {
        (start, end)
    } else {
        (end, start)
    };
    let place = Place::of(frame);
    let mut asm = Assembly::new(doc)?;
    let mut at: Vec<Point2> = region.pinches().to_vec();
    for j in drawn.joints() {
        if !at.contains(&j.at) {
            at.push(j.at);
        }
    }
    let mut pins = Pins::of(&at);
    let joins = drawn.joins();
    let ascending = start < end;
    let (faces, rings) = component_into(
        &mut asm,
        region,
        &joins,
        &place,
        [lo, hi],
        ascending,
        &mut pins,
    )?;
    let mut lobes = Vec::with_capacity(drawn.lobes().len());
    let mut lobe_rings = Vec::with_capacity(drawn.lobes().len());
    for lobe in drawn.lobes() {
        let (f, r) = component_into(&mut asm, lobe, &[], &place, [lo, hi], ascending, &mut pins)?;
        lobes.push(f);
        lobe_rings.push(r);
    }
    pins.order(
        &mut asm,
        |p| {
            if let Some(j) = drawn.joints().iter().find(|j| j.at == p) {
                return j
                    .rays
                    .iter()
                    .map(|r| {
                        let rings = match r.component.checked_sub(1) {
                            None => &rings,
                            Some(l) => lobe_rings
                                .get(l)
                                .ok_or(MakeError::Defect(Defect::Interval))?,
                        };
                        Ok((wall_of(rings, r.at)?, r.leaving))
                    })
                    .collect();
            }
            let k = region
                .pinches()
                .iter()
                .position(|&q| q == p)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            region
                .pinch_rays(k)
                .into_iter()
                .map(|(at, leaving)| Ok((wall_of(&rings, at)?, leaving)))
                .collect()
        },
        [lo, hi],
    )?;
    Ok(Made {
        body: asm.finish()?,
        faces: DrawnFaces {
            region: faces,
            lobes,
        },
    })
}

/// A cap's loops along the region's walks ([`Region::walks`]): each step's run's rim edge
/// (`rims` of its loop's ring), a run once however many of its segments the walk takes.
fn walked(
    walks: &[Vec<SegmentRef>],
    rings: &[Ring],
    rims: impl Fn(&Ring) -> &Vec<(EdgeId, Sense)>,
) -> Result<Vec<Vec<(EdgeId, Sense)>>, MakeError> {
    let loop_index = |id: LoopId| match id {
        LoopId::Outer => 0,
        LoopId::Hole(h) => h + 1,
    };
    let mut out = Vec::with_capacity(walks.len());
    for walk in walks {
        let mut steps: Vec<(usize, usize)> = Vec::with_capacity(walk.len());
        for at in walk {
            let k = loop_index(at.in_loop);
            let ring = rings.get(k).ok_or(MakeError::Defect(Defect::Interval))?;
            let run = *ring
                .run_of
                .get(at.segment)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            if steps.last() != Some(&(k, run)) {
                steps.push((k, run));
            }
        }
        // a run that wraps past the walk's start
        if steps.len() > 1 && steps.first() == steps.last() {
            steps.pop();
        }
        let uses = steps
            .iter()
            .map(|&(k, run)| {
                rings
                    .get(k)
                    .and_then(|r| rims(r).get(run).copied())
                    .ok_or(MakeError::Defect(Defect::Interval))
            })
            .collect::<Result<Vec<_>, _>>()?;
        out.push(uses);
    }
    Ok(out)
}

/// The vertices at a region's pinches (`Region::with_pinches`, PF1656), shared by every
/// loop through each: one vertex at each height, so the loops' uprights there are one
/// straight edge ([`Assembly::line`] makes it once) that every wall through the pinch uses,
/// its fins put in radial order once the faces are made. A region with no pinch has none,
/// and the rings make their vertices as before.
pub(crate) struct Pins {
    at: Vec<(Point2, [Option<VertexId>; 2])>,
}

impl Pins {
    /// No pinches.
    pub(crate) const fn none() -> Self {
        Self { at: Vec::new() }
    }

    /// The pinches `at`, no vertex made yet.
    pub(crate) fn of(at: &[Point2]) -> Self {
        Self {
            at: at.iter().map(|&p| (p, [None, None])).collect(),
        }
    }

    /// Whether `p` is a pinch.
    fn is(&self, p: Point2) -> bool {
        self.at.iter().any(|(q, _)| *q == p)
    }

    /// The vertex at `p` at height `z` (`high` the upper one): the pinch's, made the first
    /// time, where `p` is a pinch; else a new one.
    fn vertex(
        &mut self,
        asm: &mut Assembly<'_>,
        place: &Place,
        p: Point2,
        z: f64,
        high: bool,
    ) -> Result<VertexId, MakeError> {
        let Some((_, made)) = self.at.iter_mut().find(|(q, _)| *q == p) else {
            return asm.vertex(place.at(p, z));
        };
        let slot = made
            .get_mut(usize::from(high))
            .ok_or(MakeError::Defect(Defect::Interval))?;
        if let Some(v) = *slot {
            return Ok(v);
        }
        let v = asm.vertex(place.at(p, z))?;
        *slot = Some(v);
        Ok(v)
    }

    /// Puts the fins of each pinch's upright in radial order: the order of the segments
    /// round the pinch that the profile certified (`rays` of the pinch's point: each
    /// segment's wall, and whether the segment leaves the pinch, counter-clockwise; from
    /// [`Region::pinch_rays`] or [`Drawn::joints`]). A wall goes up the upright at its
    /// segment's end and down it at its start, so a segment arriving at the pinch uses the
    /// upright in the sense it runs from the low vertex to the high one, a leaving one the
    /// other. Counter-clockwise about the plane's normal is counter-clockwise about the
    /// upright when that runs up; else the order is turned.
    fn order(
        &self,
        asm: &mut Assembly<'_>,
        rays: impl Fn(Point2) -> Result<Vec<(FaceId, bool)>, MakeError>,
        [lo, hi]: [f64; 2],
    ) -> Result<(), MakeError> {
        for &(p, made) in &self.at {
            let [Some(low), Some(high)] = made else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            let (edge, up) = asm.line(low, high)?;
            let mut fins: Vec<Fin> = rays(p)?
                .into_iter()
                .map(|(face, leaving)| {
                    let sense = if leaving { up.reversed() } else { up };
                    Fin { face, sense }
                })
                .collect();
            if (up == Sense::Forward) != (hi > lo) {
                fins.reverse();
            }
            asm.set_fins(edge, fins)?;
        }
        Ok(())
    }
}

/// Where a point of the region lands in space.
pub(crate) struct Place {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
}

impl Place {
    /// The placement of `frame`'s axes.
    pub(crate) fn of(frame: &Frame) -> Self {
        Self {
            origin: frame.origin(),
            x: *frame.x(),
            y: *frame.y(),
            z: *frame.z(),
        }
    }

    /// `(p, z)` in the frame, placed once as the sum of its offsets added to the origin.
    pub(crate) fn at(&self, p: Point2, z: f64) -> Point3 {
        self.origin + (self.x * p.x + self.y * p.y + self.z * z)
    }

    /// The in-plane direction `(x, y)` in space.
    fn dir(&self, x: f64, y: f64) -> Vec3 {
        self.x * x + self.y * y
    }

    /// A whole circle's seam direction in space ([`Segment::Circle`]): the frame's own `x`
    /// for the seam at angle 0, so such a circle is placed as before it had a seam.
    pub(crate) fn seam_axis(&self, seam: UnitVec2) -> Vec3 {
        scx_planar::seam_axis(self.x, self.y, seam)
    }
}

/// One loop's rim edges at each height, as uses along the loop, and its walls in the
/// region's segment order.
struct Ring {
    bottom: Vec<(EdgeId, Sense)>,
    top: Vec<(EdgeId, Sense)>,
    walls: Vec<FaceId>,
    /// The run of each segment, by its index in `bottom` and `top`.
    run_of: Vec<usize>,
}

/// The ring of one loop: a vertex at each height at the start of each run of segments
/// (`joins` in loop order, [`runs_of`]), the rim edge of each run at each height, an upright at
/// each vertex, and each run's wall; the walls come back one per segment, a run's segments
/// each with its wall. An open chain (`closed` false) has no joint from its last segment to
/// its first: its first segment starts a run, and its last segment's end has its own
/// vertices and upright, so its rims are paths, not loops. A vertex at one of `pins` is
/// the pinch's, shared with the other loops through it.
#[allow(clippy::too_many_arguments)]
fn ring(
    asm: &mut Assembly<'_>,
    place: &Place,
    segments: &[Segment],
    joins: &[bool],
    [lo, hi]: [f64; 2],
    at: &dyn Fn(usize) -> SegmentRef,
    closed: bool,
    lines: Lines,
    pins: &mut Pins,
) -> Result<Ring, MakeError> {
    let mut joins = joins.to_vec();
    if !closed && let Some(first) = joins.first_mut() {
        *first = false;
    }
    cut_where_pin_parts(
        &mut joins,
        segments,
        asm.doc().resolution().zone().mm(),
        lines,
    );
    // a pinch's vertex starts a run: its upright is shared with the other loops there
    for (j, s) in joins.iter_mut().zip(segments) {
        if pins.is(s.start()) {
            *j = false;
        }
    }
    let runs = runs_of(&joins, segments.len());
    let mut run_of = vec![0; segments.len()];
    for (r, run) in runs.iter().enumerate() {
        for &i in run {
            if let Some(slot) = run_of.get_mut(i) {
                *slot = r;
            }
        }
    }
    let n = runs.len();
    let segment = |i: usize| segments.get(i).ok_or(MakeError::Defect(Defect::Interval));
    let mut low = Vec::with_capacity(n + 1);
    let mut high = Vec::with_capacity(n + 1);
    for run in &runs {
        let first = segment(*run.first().ok_or(MakeError::Defect(Defect::Interval))?)?;
        low.push(pins.vertex(asm, place, first.start(), lo, false)?);
        high.push(pins.vertex(asm, place, first.start(), hi, true)?);
    }
    if !closed {
        let last = segments.last().ok_or(MakeError::Defect(Defect::Interval))?;
        low.push(asm.vertex(place.at(last.end(), lo))?);
        high.push(asm.vertex(place.at(last.end(), hi))?);
    }
    // The vertex after each run's first: the next run's, cyclically in a closed loop (one
    // vertex per run), the chain's end vertex after its last run in an open one.
    let next = |v: &[VertexId]| -> Vec<VertexId> {
        let m = v.len().max(1);
        (0..n).filter_map(|r| v.get((r + 1) % m).copied()).collect()
    };
    let (low_next, high_next) = (next(&low), next(&high));
    let mut bottom = Vec::with_capacity(n);
    let mut top = Vec::with_capacity(n);
    let mut uprights = Vec::with_capacity(n);
    // Each run of more than one segment as the one curve it is, at each height.
    let mut curves: Vec<Option<[NurbsCurve<3>; 2]>> = Vec::with_capacity(n);
    for (r, run) in runs.iter().enumerate() {
        let (Some(&b), Some(&bn), Some(&t), Some(&tn), Some(&i)) = (
            low.get(r),
            low_next.get(r),
            high.get(r),
            high_next.get(r),
            run.first(),
        ) else {
            return Err(MakeError::Defect(Defect::Interval));
        };
        if let Some(s) = straight_run(segments, run)? {
            bottom.push(rim(asm, place, &s, lo, [b, bn], at(i))?);
            top.push(rim(asm, place, &s, hi, [t, tn], at(i))?);
            curves.push(None);
        } else if run.len() == 1 {
            let s = segment(i)?;
            bottom.push(rim(asm, place, s, lo, [b, bn], at(i))?);
            top.push(rim(asm, place, s, hi, [t, tn], at(i))?);
            curves.push(None);
        } else {
            let [bot, tip] = joined_run(*asm.doc(), place, segments, run, [lo, hi], at)?;
            bottom.push((
                asm.edge(Curve::Nurbs(Arc::new(bot.clone())), bot.domain(), [b, bn])?,
                Sense::Forward,
            ));
            top.push((
                asm.edge(Curve::Nurbs(Arc::new(tip.clone())), tip.domain(), [t, tn])?,
                Sense::Forward,
            ));
            curves.push(Some([bot, tip]));
        }
        uprights.push(asm.line(b, t)?);
    }
    if !closed && let (Some(&b), Some(&t)) = (low.last(), high.last()) {
        uprights.push(asm.line(b, t)?);
    }
    let m = uprights.len().max(1);
    let uprights_next: Vec<(EdgeId, Sense)> = (0..n)
        .filter_map(|r| uprights.get((r + 1) % m).copied())
        .collect();
    let mut walls: Vec<Option<FaceId>> = vec![None; segments.len()];
    for (((((run, curve), &b), &t), &(here, up)), &(there, up_next)) in runs
        .iter()
        .zip(curves)
        .zip(&bottom)
        .zip(&top)
        .zip(&uprights)
        .zip(&uprights_next)
    {
        let i = *run.first().ok_or(MakeError::Defect(Defect::Interval))?;
        let s = match straight_run(segments, run)? {
            Some(line) => line,
            None => *segment(i)?,
        };
        let s = &s;
        let face = if let Some(rims) = curve {
            extruded_wall(asm, rims, [lo, hi], [b, t], [(here, up), (there, up_next)])?
        } else if s.is_general() {
            general_wall(
                asm,
                place,
                s,
                [lo, hi],
                [b, t],
                [(here, up), (there, up_next)],
                at(i),
            )?
        } else {
            let surface = wall(place, s, lo, at(i))?;
            // Seen from the front: along the bottom, up at the segment's end, back along the
            // top, down at its start.
            let uses = vec![
                b,
                (there, up_next),
                (t.0, t.1.reversed()),
                (here, up.reversed()),
            ];
            asm.face(surface, &[uses])?
        };
        for &j in run {
            if let Some(w) = walls.get_mut(j) {
                *w = Some(face);
            }
        }
    }
    let walls = walls
        .into_iter()
        .collect::<Option<Vec<FaceId>>>()
        .ok_or(MakeError::Defect(Defect::Interval))?;
    Ok(Ring {
        bottom,
        top,
        walls,
        run_of,
    })
}

/// A run of more than one segment, all lines ([`cut_where_pin_parts`] keeps only lines that
/// carry on straight together), as the one line from its first start to its last end, as the
/// pin's `merged_lines` makes it; none for any other run.
fn straight_run(segments: &[Segment], run: &[usize]) -> Result<Option<Segment>, MakeError> {
    let (Some(&first), Some(&last)) = (run.first(), run.last()) else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    if run.len() < 2 {
        return Ok(None);
    }
    let lines = run
        .iter()
        .all(|&i| matches!(segments.get(i), Some(Segment::Line { .. })));
    let (Some(a), Some(b)) = (segments.get(first), segments.get(last)) else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    Ok(lines.then(|| Segment::line(a.start(), b.end())))
}

/// The run `run` of `segments` as the one B-spline its pieces are, at `lo` and at `hi`: the
/// pieces joined at `lo` ([`joined_pieces`](crate::loft::joined_pieces), within the
/// document's zone), and the same curve on the same knots and weights moved up to `hi`, so
/// the wall's net holds both rims to the bit.
fn joined_run(
    doc: Document,
    place: &Place,
    segments: &[Segment],
    run: &[usize],
    [lo, hi]: [f64; 2],
    at: &dyn Fn(usize) -> SegmentRef,
) -> Result<[NurbsCurve<3>; 2], MakeError> {
    let pieces = run
        .iter()
        .map(|&i| {
            let s = segments.get(i).ok_or(MakeError::Defect(Defect::Interval))?;
            piece_curve(place, s, lo, at(i))
        })
        .collect::<Result<Vec<_>, _>>()?;
    let bot = crate::loft::joined_pieces(&pieces, doc.resolution().zone().mm())?;
    let up = place.z * (hi - lo);
    let points: Vec<[f64; 3]> = bot
        .points()
        .iter()
        .map(|&[x, y, z]| [x + up.x, y + up.y, z + up.z])
        .collect();
    let tip = NurbsCurve::new(
        bot.knot_vector().clone(),
        points,
        bot.weights().map(<[f64]>::to_vec),
    )
    .map_err(scx_curve::CurveError::Nurbs)?;
    Ok([bot, tip])
}

/// A piece of a run at height `z` as the exact NURBS curve it is ([`piece_nurbs`]).
fn piece_curve(
    place: &Place,
    s: &Segment,
    z: f64,
    at: SegmentRef,
) -> Result<NurbsCurve<3>, MakeError> {
    piece_nurbs(s, &|p| place.at(p, z).to_array(), at)
}

/// A piece of a run, its points carried by the affine `lift`, as the exact NURBS curve it
/// is: a line as its degree-1 span, an arc as the circle's rational quadratic pieces (an
/// ellipse arc with equal axes), any other as [`segment_nurbs`]. A whole circle is a loop of
/// its own, never a piece ([`Unsupported::Segment`]).
pub(crate) fn piece_nurbs<const D: usize>(
    s: &Segment,
    lift: &impl Fn(Point2) -> [f64; D],
    at: SegmentRef,
) -> Result<NurbsCurve<D>, MakeError> {
    match *s {
        Segment::Line { start, end } => {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])
                .map_err(scx_curve::CurveError::Nurbs)?;
            let pts = vec![lift(start), lift(end)];
            Ok(NurbsCurve::new(k, pts, None).map_err(scx_curve::CurveError::Nurbs)?)
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let ellipse = Segment::Ellipse {
                centre,
                major: Vec2::new(start.x - centre.x, start.y - centre.y),
                ratio: 1.0,
                start,
                end,
                sense,
            };
            segment_nurbs(&ellipse, lift, at)
        }
        Segment::Circle { .. } => Err(MakeError::Unsupported(Unsupported::Segment(at))),
        _ => segment_nurbs(s, lift, at),
    }
}

/// An arc's circle: from its counter-clockwise-first end over `sweep`, the radius the mean
/// of its two ends' distances (they agree within the resolution).
struct ArcGeom {
    centre: Point2,
    from: (f64, f64),
    radius: f64,
    sweep: f64,
}

fn arc_geom(centre: Point2, start: Point2, end: Point2, sense: Sense) -> ArcGeom {
    let (first, last) = match sense {
        Sense::Forward => (start, end),
        Sense::Reversed => (end, start),
    };
    let u = (first.x - centre.x, first.y - centre.y);
    let w = (last.x - centre.x, last.y - centre.y);
    let radius = 0.5 * ((u.0 * u.0 + u.1 * u.1).sqrt() + (w.0 * w.0 + w.1 * w.1).sqrt());
    let mut sweep = fmath::atan2(u.0 * w.1 - u.1 * w.0, u.0 * w.0 + u.1 * w.1);
    if sweep <= 0.0 {
        sweep += TAU;
    }
    ArcGeom {
        centre,
        from: u,
        radius,
        sweep,
    }
}

/// The rim edge of `s` at height `z` between `ends` (its start's vertex and its end's), as
/// the use that runs along the segment.
pub(crate) fn rim(
    asm: &mut Assembly<'_>,
    place: &Place,
    s: &Segment,
    z: f64,
    [from, to]: [VertexId; 2],
    at: SegmentRef,
) -> Result<(EdgeId, Sense), MakeError> {
    match *s {
        Segment::Line { .. } => asm.line(from, to),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let g = arc_geom(centre, start, end, sense);
            let frame = Frame::new(place.at(centre, z), place.z, place.dir(g.from.0, g.from.1))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            let circle = Circle::new(frame, Length::from_mm(g.radius), Sense::Forward)?;
            let interval =
                Extent1d::new(0.0, g.sweep).ok_or(MakeError::Defect(Defect::Interval))?;
            let ends = match sense {
                Sense::Forward => [from, to],
                Sense::Reversed => [to, from],
            };
            Ok((asm.edge(Curve::Circle(circle), interval, ends)?, sense))
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let frame = Frame::new(place.at(centre, z), place.z, place.seam_axis(seam))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            let circle = Circle::new(frame, Length::from_mm(radius), Sense::Forward)?;
            let turn = Extent1d::new(0.0, TAU).ok_or(MakeError::Defect(Defect::Interval))?;
            Ok((asm.edge(Curve::Circle(circle), turn, [from, from])?, sense))
        }
        Segment::Ellipse { .. }
        | Segment::Cubic { .. }
        | Segment::Conic { .. }
        | Segment::Bezier(_) => {
            let c = general_curve(place, s, z, at)?;
            let along = c.domain();
            Ok((
                asm.edge(Curve::Nurbs(Arc::new(c)), along, [from, to])?,
                Sense::Forward,
            ))
        }
        _ => Err(MakeError::Unsupported(Unsupported::Segment(at))),
    }
}

/// An ellipse arc, a cubic, a hyperbola arc or a Bézier placed at height `z` as the exact
/// NURBS curve it is ([`segment_nurbs`]).
fn general_curve(
    place: &Place,
    s: &Segment,
    z: f64,
    at: SegmentRef,
) -> Result<NurbsCurve<3>, MakeError> {
    segment_nurbs(s, &|p| place.at(p, z).to_array(), at)
}

/// An ellipse arc, a cubic, a hyperbola arc or a Bézier, its points carried by the affine
/// `lift`, as the exact NURBS curve it is, running the way the segment runs: a cubic, a
/// Bézier or a hyperbola arc (its rational quadratic) as its Bézier over `[0, 1]`; an ellipse
/// arc as `n` rational quadratic pieces over `[0, n]`, each a `n`-th of its sweep and at most
/// a quarter turn of its parameter, the weight of each middle point `cos` of half the
/// piece's sweep. Any other kind is [`Unsupported::Segment`] at `at`.
pub(crate) fn segment_nurbs<const D: usize>(
    s: &Segment,
    lift: &impl Fn(Point2) -> [f64; D],
    at: SegmentRef,
) -> Result<NurbsCurve<D>, MakeError> {
    let (knots, pts, weights, degree) = match *s {
        Segment::Cubic { start, c1, c2, end } => (
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
            vec![lift(start), lift(c1), lift(c2), lift(end)],
            None,
            3,
        ),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => {
            let (phi0, sweep) = s
                .ellipse_angles()
                .ok_or(MakeError::Unsupported(Unsupported::Segment(at)))?;
            let minor = Vec2::new(-major.y * ratio, major.x * ratio);
            let on = |phi: f64, scale: f64| {
                let (sn, cs) = fmath::sin_cos(phi);
                Point2::new(
                    centre.x + scale * (major.x * cs + minor.x * sn),
                    centre.y + scale * (major.y * cs + minor.y * sn),
                )
            };
            let n = (sweep.abs() / FRAC_PI_2).ceil().max(1.0);
            // At most four pieces: the sweep is within a turn.
            let pieces = n as usize;
            let step = sweep / n;
            let w = fmath::cos(0.5 * step);
            let mut knots = Vec::with_capacity(2 * pieces + 4);
            knots.extend([0.0; 3]);
            let mut pts = Vec::with_capacity(2 * pieces + 1);
            pts.push(lift(on(phi0, 1.0)));
            let mut weights = Vec::with_capacity(2 * pieces + 1);
            weights.push(1.0);
            for i in 0..pieces {
                let a = phi0 + step * i as f64;
                pts.push(lift(on(a + 0.5 * step, 1.0 / w)));
                pts.push(lift(on(a + step, 1.0)));
                weights.extend([w, 1.0]);
                let k = (i + 1) as f64;
                if i + 1 == pieces {
                    knots.extend([k; 3]);
                } else {
                    knots.extend([k; 2]);
                }
            }
            (knots, pts, Some(weights), 2)
        }
        Segment::Conic {
            start,
            apex,
            end,
            weight,
        } => (
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![lift(start), lift(apex), lift(end)],
            Some(vec![1.0, weight, 1.0]),
            2,
        ),
        Segment::Bezier(b) => {
            let n = b.degree();
            let knots = [vec![0.0; n + 1], vec![1.0; n + 1]].concat();
            (
                knots,
                b.controls().iter().map(|&p| lift(p)).collect(),
                None,
                n,
            )
        }
        _ => return Err(MakeError::Unsupported(Unsupported::Segment(at))),
    };
    let k = KnotVector::new(degree, knots).map_err(scx_curve::CurveError::Nurbs)?;
    Ok(NurbsCurve::new(k, pts, weights).map_err(scx_curve::CurveError::Nurbs)?)
}

/// The reach of an ellipse arc, a cubic, a hyperbola arc or a Bézier along `u` (the least and
/// greatest `u . p`), widened to enclose it: its exact NURBS form carried onto the line along
/// `u` ([`segment_nurbs`]) and its extent found by the certified search of
/// [`Curve2::extent_over`] within `tol`, each side then moved out by `tol` (the pin's
/// `reaches_past` decides on the same Bézier hulls). `None` where the search fails.
pub(crate) fn general_reach(s: &Segment, u: Vec2, tol: f64) -> Option<(f64, f64)> {
    let at = SegmentRef {
        in_loop: LoopId::Outer,
        segment: 0,
    };
    let c = segment_nurbs(s, &|p: Point2| [u.x * p.x + u.y * p.y, 0.0], at).ok()?;
    let d = c.domain();
    let e = Curve2::Nurbs(Arc::new(c)).extent_over(d.min(), d.max(), tol)?;
    Some((e.min().x - tol, e.max().x + tol))
}

/// The wall of an ellipse arc or a cubic between `[lo, hi]`: the linear extrusion of its
/// curve, with the face's one loop written with its pcurves. `rims` are the uses along the
/// segment at the bottom and the top (each forward along its NURBS edge), `seams` the
/// uprights at the segment's start and end as the uses from bottom to top.
fn general_wall(
    asm: &mut Assembly<'_>,
    place: &Place,
    s: &Segment,
    [lo, hi]: [f64; 2],
    rims: [(EdgeId, Sense); 2],
    seams: [(EdgeId, Sense); 2],
    at: SegmentRef,
) -> Result<FaceId, MakeError> {
    let curves = [
        general_curve(place, s, lo, at)?,
        general_curve(place, s, hi, at)?,
    ];
    extruded_wall(asm, curves, [lo, hi], rims, seams)
}

/// The wall between `[lo, hi]` whose rims are `bot` at `lo` and `tip` at `hi` (one curve on
/// one knot vector, `tip` `bot` moved up): the linear extrusion of the curve
/// ([`ruled_net`]), with the face's one loop written with its pcurves ([`ruled_loop`]).
fn extruded_wall(
    asm: &mut Assembly<'_>,
    [bot, tip]: [NurbsCurve<3>; 2],
    [lo, hi]: [f64; 2],
    rims: [(EdgeId, Sense); 2],
    seams: [(EdgeId, Sense); 2],
) -> Result<FaceId, MakeError> {
    let along = bot.domain();
    let surface = ruled_net([&bot, &tip], [lo, hi])?;
    let record = ruled_loop(along, [lo, hi], rims, seams)?;
    asm.face_records(face_surface(Arc::new(surface)), vec![record])
}

/// The ruled surface from `bot` at `v = lo` to `tip` at `v = hi`, two curves on one knot
/// vector with the same weights (`tip` an affine image of `bot`, as a moved or mitred
/// section is): row `i` the control point `i` of `bot` then of `tip`, the same numbers as
/// the rims', so the surface's `v = lo, hi` iso curves are the rims to the bit. Where `tip`
/// is `bot` carried along one direction (an extrusion, or a sweep's line piece between two
/// mitres), every ruling is along it and the surface is that cylinder over the curve (the
/// pin's `BSplineSurface::create_ruled_surface` between two such rails, as a step wall is).
///
/// # Errors
///
/// [`MakeError`] where the curves' control data do not make a net (rows of other lengths, a
/// `[lo, hi]` that is no interval).
pub fn ruled_net(
    [bot, tip]: [&NurbsCurve<3>; 2],
    [lo, hi]: [f64; 2],
) -> Result<NurbsSurface<3>, MakeError> {
    let rows = bot.points().len();
    let mut points = Vec::with_capacity(2 * rows);
    for (p, q) in bot.points().iter().zip(tip.points()) {
        points.extend([*p, *q]);
    }
    let nurbs = |e| SurfaceError::Nurbs(e);
    let weights = match bot.weights() {
        Some(w) => {
            let w: Vec<f64> = w.iter().flat_map(|&w| [w, w]).collect();
            Some(Net::new(rows, 2, w).map_err(nurbs)?)
        }
        None => None,
    };
    let v = KnotVector::new(1, vec![lo, lo, hi, hi]).map_err(scx_curve::CurveError::Nurbs)?;
    let net = Net::new(rows, 2, points).map_err(nurbs)?;
    Ok(NurbsSurface::new(bot.knot_vector().clone(), v, net, weights).map_err(nurbs)?)
}

/// The one loop of a [`ruled_net`] wall over `along x [lo, hi]`, with its pcurves. `rims`
/// are the uses along the curve at the bottom and the top (each forward along its NURBS
/// edge, the rim curve's own parameter the surface's `u`), `seams` the straight uprights at
/// the curve's start and end as the uses from bottom to top (each a line edge over `[0, 1]`
/// from its lower vertex id to its higher, as [`Assembly::line`] makes them).
pub(crate) fn ruled_loop(
    along: Extent1d,
    [lo, hi]: [f64; 2],
    [bottom, top]: [(EdgeId, Sense); 2],
    [start, end]: [(EdgeId, Sense); 2],
) -> Result<LoopRecord, MakeError> {
    let (u0, u1) = (along.min(), along.max());
    let pcurve = |e: EdgeId, sense: Sense, from: Point2, dir: Vec2, interval: Extent1d| {
        Ok::<_, MakeError>(EdgeUse::new(
            e,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Line(Line2::new(from, dir)?),
                interval,
            },
        ))
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or(MakeError::Defect(Defect::Interval))?;
    // An upright's line runs over `[0, 1]` from its lower vertex id to its higher: up when
    // the use from bottom to top is forward.
    let seam = |(e, up): (EdgeId, Sense), u: f64, sense: Sense| {
        if up == Sense::Forward {
            pcurve(e, sense, Point2::new(u, lo), Vec2::new(0.0, hi - lo), unit)
        } else {
            pcurve(e, sense, Point2::new(u, hi), Vec2::new(0.0, lo - hi), unit)
        }
    };
    let flat = Vec2::new(1.0, 0.0);
    // Seen from the front: along the bottom, up at the end, back along the top, down at the
    // start; in uv, counter-clockwise round `[u0, u1] x [lo, hi]`.
    let uses = vec![
        pcurve(bottom.0, bottom.1, Point2::new(0.0, lo), flat, along)?,
        seam(end, u1, end.1)?,
        pcurve(top.0, top.1.reversed(), Point2::new(0.0, hi), flat, along)?,
        seam(start, u0, start.1.reversed())?,
    ];
    Ok(LoopRecord::new(uses))
}

/// The wall surface of `s`, its front away from the solid: right of the direction of
/// travel, which is outward for the counter-clockwise outer loop and into the hole for a
/// clockwise hole.
fn wall(place: &Place, s: &Segment, lo: f64, at: SegmentRef) -> Result<Surface, MakeError> {
    let cylinder = |centre: Point2, x: Vec3, radius: f64, sense: Sense| {
        let frame = Frame::new(place.at(centre, lo), place.z, x)
            .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
        Ok::<_, MakeError>(Surface::Cylinder(Cylinder::new(
            frame,
            Length::from_mm(radius),
            sense,
        )?))
    };
    match *s {
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let g = arc_geom(centre, start, end, sense);
            cylinder(g.centre, place.dir(g.from.0, g.from.1), g.radius, sense)
        }
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => cylinder(centre, place.seam_axis(seam), radius, sense),
        Segment::Line { start: a, end: b } => {
            let (dx, dy) = (b.x - a.x, b.y - a.y);
            let frame = Frame::new(place.at(a, lo), place.dir(dy, -dx), place.dir(dx, dy))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
            Ok(Surface::Plane(Plane::new(frame)))
        }
        _ => Err(MakeError::Unsupported(Unsupported::Segment(at))),
    }
}
