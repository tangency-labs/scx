// Written for solidcorex. Apache-2.0.
//! A sheet grown past its boundary edges (research 78 LO8, §2.1 Extend):
//! [`extend_sheet`] for line, arc, ellipse and spline edges on planes (the pin's
//! `trim_extend`), and for the edges of cylinders, cones, spheres and tori whose curves at a
//! distance are again closed-form curves (`LO8n`).
//!
//! Each picked edge `e` on face `f` (surface `S`) moves `by` outward across `f`, the
//! distance measured along `S` (geodesically; on a plane, straight): it becomes
//! the curve where `S` meets a **wall** `W_e`, built in closed form from `e`'s curve and the
//! outward direction `o = t × N` (`t` the loop's direction along `e`, `N` the natural normal;
//! the face lies to the left of its uses):
//!
//! - a line on a plane: the plane through the line moved `by·o`, square to `o`; the new edge
//!   is the line moved `by·o`;
//! - an arc on a plane: the cylinder about the arc's axis of radius `r ± by`; the new edge is
//!   the circle of that radius (refused where the radius would reach the centre);
//! - an ellipse arc or a NURBS curve on a plane: the new edge is its offset in the plane over
//!   the edge's interval ([`Curve::planar_offset`], proved within a tenth of the tolerance as
//!   the pin's `trim_extend::offset` asked, else [`ExtendUnsupported::Offset`]), its wall
//!   that offset raised square to the plane through the work box, as the exact net of the
//!   extrusion; a NURBS curve within the tolerance of a line ([`Curve::line_within`], the
//!   pin's `is_straight`) moves as that line;
//! - a cross-section circle of a cylinder: the plane square to the axis moved `by` along
//!   it; the new edge is the circle moved so;
//! - a ruling of a cylinder: the ruling turned `by/r` about the axis, its wall the plane
//!   through the axis and the new ruling (a turn of a full period or more wraps the face onto
//!   itself and is refused);
//! - a parallel of a cone: the circle moved `by` along the generators (its height changes by
//!   `by/√(1 + k²)`, `k` the slope), its wall the plane square to the axis there;
//! - any circle on a sphere: the circle whose polar angle about its own axis through the
//!   centre changes by `by/R`, its wall the plane square to that axis;
//! - a parallel of a torus: the parallel whose tube angle changes by `by/r`, its wall the
//!   plane square to the axis where the tube's tangent is steep (`|cos w| ≥ 1/√2`), else the
//!   coaxial cylinder through it, so the wall always crosses the meridians at 45° or more.
//!
//! - a ruling of a cone or a meridian of a torus or sphere: the curve turned about the axis so that
//!   the length across at the edge's middle, along the parallel there, is `by` (the pin's
//!   `one_face`, which extends the surface's box by `extended_by_distance`, measured at the
//!   side's middle); its wall the plane through the axis and the new curve.
//!
//! Each but the offset is exact, and each but the last two is the curve at a constant
//! geodesic distance from the edge (the surface's symmetry carries one to the other); a
//! cone's ruling and a torus's or sphere's meridian have none, and move as the pin's box
//! does. A circle
//! off a cone's or torus's axis has no closed-form curve at a distance and is unsupported,
//! as are NURBS faces of several faces, holes or picked edges.
//!
//! A sheet of **one NURBS face** that is its surface's whole box, one edge picked along a
//! side of it, grows as the pin's `one_face` / `surface_grown` grows it: the
//! surface continued past that side by [`scx_surface::extend_by_distance`] (the length across
//! the side's middle is `by`, to `1e-9 by`), the picked edge moved to the new side and the
//! edges along the two sides beside it run on along their iso curves. The box sides are read
//! exactly from the uses' straight pcurves (the pin samples them within ten tolerances).
//! Tangent and Curvature are the pin's mirror constructions, which start at the net's end:
//! a side inside the net is [`ExtendUnsupported::Continuation`]. As in the pin, a holed
//! face and more than one picked edge are not grown.
//!
//! A centre or pole reached, or passed, is refused ([`ExtendRefusal::PastCentre`]).
//!
//! The surfaces themselves are extended through LO1 ([`scx_surface::extend`]), which is the
//! identity on analytic kinds: an analytic face stores no uv box, so only its trim moves, and
//! the trim moves exactly. On an analytic surface every [`Continuation`] is the surface
//! itself (it is `C∞`), so all three give one result.
//!
//! **The sides** follow the edges (LO3's engine: [`intersect_curve`] within the work box,
//! and each edge's interval between its moved ends with the curve kept running its way). At
//! each end `v` of a picked edge:
//!
//! - a **seam** (an edge shared by two faces of the sheet) at `v` runs on as its own curve to
//!   the wall; every boundary edge at `v` is then picked too, so the whole side rises from
//!   any one pick, and the corner must lie on each of their walls;
//! - a picked **neighbour** meets it where the moved curve crosses the neighbour's wall;
//! - an unpicked **straight neighbour** is lengthened along its line to the wall (a NURBS
//!   one within the tolerance of a line on a plane becomes that line);
//! - an unpicked **conic neighbour on a curved face** is lengthened along its own conic: a
//!   line or conic with an arc on an algebraic surface lies on it whole (a cylinder's or
//!   torus's circles, a cone's rulings, a sphere's meridians); a NURBS one is unsupported;
//! - an unpicked **curved neighbour on a plane** is kept, and a straight edge is added from
//!   `v` along its end tangent to the wall (`G1`, the pin's `trim_extend`);
//! - a closed picked edge takes its vertex onto its moved curve.
//!
//! A neighbour is followed forward only, away from its own edge, and only within the work
//! box (the body's box grown by its diagonal and twice `by`, not a reach constant): one that
//! never meets the wall there, or meets it only behind `v`, is refused
//! ([`ExtendRefusal::NeverMeets`]). Where the wall meets the surface in a second curve (a
//! torus's, a cylinder ruling's plane), only hits on the new curve count. An edge whose ends
//! cross is refused ([`ExtendRefusal::Flips`]); a neighbour arc grown to a full turn wraps
//! ([`ExtendRefusal::Wraps`]). Each plane face's new loops are checked for crossings exactly
//! ([`scx_planar::Region::new`]), and a curved face's likewise in its uv when every pcurve is
//! straight there and no loop crosses a seam (any other curved face is not checked); a
//! crossing is [`ExtendRefusal::Crosses`].
//!
//! **The mate** ([`mate_sheet_edge`], the pin's `MateLaminaEdgeToSurface`) moves one
//! boundary edge onto a given surface instead of a distance: the given surface is the wall,
//! and the edge's new curve is the piece of the face's surface's section with it
//! (`scx_ssi`, closed forms first, else the general method's certified branches) nearest the
//! edge's middle; only hits on that piece count. The face may shrink as well as grow: each
//! neighbour is first cut back on its own curve where it crosses the surface between its
//! ends (the nearest crossing to the moved corner), and only then followed forward as above.
//! A corner already on the surface stays. The face's surface is one of the analytic kinds
//! above (its continuation is itself), or the NURBS surface of a one-face sheet that is its
//! whole box, the edge one side of it: that face takes the pin's own route, its surface
//! extended ruled past every side and its neighbours run on along their isos (`mate_net`,
//! row `PF1896`). The pin samples the edge's distance to the
//! surface at 21 points, extends the face's surface by 1.5 times it and its neighbours' uv
//! curves ten times their length, and takes the first section curve both extended
//! neighbours hit; here the work box bounds the search and the piece is picked by distance,
//! with no sampled step or factor. The pin's `uv_curve_extension_factor` is unused upstream
//! and not taken.
//!
//! The result contract is not run (research 78 R11); the input is read only.

use core::f64::consts::{FRAC_1_SQRT_2, PI, TAU};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Owing, Raise, Report, record_owed, sampled_warnings};
use scx_brep::{
    Brep, EdgeGeom, EdgeId, EdgeShape, EdgeUse, Entity, FaceId, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, CurveError, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Basis;
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, Boundary, NurbsSurface, ParamAxis};
use scx_planar::{PlanarError, Region};
use scx_surface::{
    CurveSurfaceHit, Cylinder, Definition, Extrusion, Plane, Procedural, Surface, SurfaceError,
    intersect_curve,
};

use crate::error::{LocalDefect, LocalError, LocalRefusal};
use crate::loops::{plane_region_loops, uv_loops};
use crate::replace::{NewCurve, Work, absent};

mod mate_net;

/// How the surface is continued past its old trim. On a plane or a cylinder each is the
/// surface itself: it is smooth to every order, so it meets the old face with any continuity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Continuation {
    /// The surface's own continuation.
    Natural,
    /// Tangent to the old face across the old edge.
    Tangent,
    /// Curvature-continuous across the old edge.
    Curvature,
}

impl From<Continuation> for scx_surface::ContinueAs {
    fn from(how: Continuation) -> Self {
        match how {
            Continuation::Natural => Self::Natural,
            Continuation::Tangent => Self::Tangent,
            Continuation::Curvature => Self::Curvature,
        }
    }
}

/// Nothing is skipped by an extension: the type of the cause of its skipped items.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Extended {}

/// Why an extension is refused: the input asks for a sheet that cannot be grown.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExtendRefusal {
    /// No edge was picked.
    NoEdges,
    /// The body has no such edge.
    NoEdge(EdgeId),
    /// An edge is picked twice.
    Repeated(EdgeId),
    /// The edge is not on the sheet's boundary (it has other than one face).
    NotBoundary(EdgeId),
    /// The distance is not finite or not positive.
    NotPositive,
    /// The distance is within the resolution: the edge would not move.
    BelowResolution,
    /// The arc would shrink to its centre or past it; a circle on a cone, sphere or torus
    /// would reach the apex, a pole or the axis.
    PastCentre(EdgeId),
    /// The face would wrap round its surface onto itself: the edge would turn a whole turn
    /// or more round the axis or the tube, or a neighbour carried round its circle would
    /// close on itself.
    Wraps(EdgeId),
    /// The neighbour, followed forward from its end, never meets the moved edge's wall
    /// within the work box (it runs along the picked edge's line, or turns away).
    NeverMeets(EdgeId),
    /// The side's picked edges move to walls that do not meet on the seam at this vertex.
    WallsDisagree(VertexId),
    /// The edge's moved ends meet or cross: the neighbours cross before the distance.
    Flips(EdgeId),
    /// A NURBS face's surface cannot be continued that far past the edge's side: a continued
    /// weight would not be positive, or the length across never reaches the distance (the
    /// pin's `TooFar`).
    TooFar(EdgeId),
    /// The face's grown loops cross or touch.
    Crosses(FaceId),
    /// The face's surface does not meet the mating surface within the work box
    /// ([`mate_sheet_edge`]; the pin's `NoMatingCurve`).
    NoSection(EdgeId),
    /// The face's surface is the mating surface.
    OnMating(EdgeId),
}

/// What an extension does not do yet.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum ExtendUnsupported {
    /// The face is on a procedural surface, or on a NURBS surface beside faces other than
    /// planes (or beside planes and other NURBS faces), with holes, or with more than one
    /// edge picked: no distance across it is built (research 78, `LO8n` as built; a one-face
    /// NURBS sheet grows by its surface's extension, the pin's `surface_grown`, and a sheet of
    /// NURBS faces that are the pieces of one surface by that surface's, the pin's
    /// `pieces_extended`).
    Surface(FaceId),
    /// The sheet's faces are all NURBS but not the pieces of one surface, as a split leaves
    /// them (the pin's kernel `one_surface`): a face with holes or that is not its surface's
    /// whole box, boxes that do not tile one grid of parameters, or a piece that does not
    /// continue its neighbour exactly. The edge is the one picked.
    NotPieces(EdgeId),
    /// A NURBS face asked to continue other than naturally past a side inside its net: the
    /// pin's Tangent and Curvature mirrors start at the net's end.
    Continuation(FaceId),
    /// The picked edge of a one-face NURBS sheet is not all of one side of its surface's box,
    /// or a side of the box is not on the face's edges (the face is not its surface's whole
    /// box), or a side beside the grown one is collapsed to a point.
    NotSide(EdgeId),
    /// The length across a NURBS face's side could not be measured to the stop (the pin's
    /// `NotExact`).
    NotExact(EdgeId),
    /// The picked edge is not one whose curves at a distance `by` on this face's kind are
    /// known in closed form: on a curved face, a cone's ruling, a torus's meridian or other
    /// circle off its axis, a conic other than a circle, a NURBS curve, or a circle off a
    /// cylinder's or cone's axis.
    Curve(EdgeId),
    /// The picked curved edge on a plane has no offset proved within a tenth of the
    /// tolerance (the pin's `NotConverged`): its offset jumps at a tangent break, its tangent
    /// runs along the plane's normal, or the fit was not proved.
    Offset(EdgeId),
    /// The neighbour is a NURBS curve and the face is not a plane: carried on, it would
    /// leave the surface.
    Neighbour(EdgeId),
    /// The vertex has more than one seam, a closed neighbour, or an arrangement of edges
    /// this build does not follow.
    Vertex(VertexId),
    /// The plane face has an edge other than a line, an arc, an ellipse arc, a polynomial
    /// NURBS curve of degree at most 3 or a rational quadratic one proved a circle's arc, so
    /// its loops are not checked for crossings.
    Unchecked(FaceId),
}

/// `sheet` grown by `by` past each of `edges` (module docs), the neighbours carried along.
/// `how` is honoured exactly: on an analytic surface every continuation is the surface.
///
/// The work in the report is the curve-surface intersections made.
///
/// # Errors
///
/// [`LocalRefusal::OtherDocument`] for a body finished under another resolution than
/// `cx.doc`'s; [`LocalRefusal::Extend`] for edges, a distance or a shape that cannot be
/// grown ([`ExtendRefusal`]); [`LocalCause::Extend`](crate::LocalCause::Extend) for faces,
/// edges and vertices not built yet ([`ExtendUnsupported`]); a [`LocalDefect`] when a stage
/// fails its own postcondition; [`LocalError::Stopped`] when the stop flag was set.
pub fn extend_sheet(
    sheet: &Brep,
    edges: &[EdgeId],
    by: Length,
    how: Continuation,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    // Every continuation of an analytic surface is the surface itself.
    match how {
        Continuation::Natural | Continuation::Tangent | Continuation::Curvature => {}
    }
    let res = cx.doc.resolution();
    if sheet.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let d = by.mm();
    if !d.is_finite() || d <= 0.0 {
        return Err(ExtendRefusal::NotPositive.into());
    }
    if d <= res.zone().mm() {
        return Err(ExtendRefusal::BelowResolution.into());
    }
    if edges.is_empty() {
        return Err(ExtendRefusal::NoEdges.into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut picked: BTreeSet<EdgeId> = BTreeSet::new();
    for &e in edges {
        let edge = sheet.edge(e).ok_or(ExtendRefusal::NoEdge(e))?;
        if !picked.insert(e) {
            return Err(ExtendRefusal::Repeated(e).into());
        }
        if edge.fins().len() != 1 {
            return Err(ExtendRefusal::NotBoundary(e).into());
        }
    }
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let mut x = Grow::new(sheet, res, &mut budget, cx.stop, d, None);
    x.corners = x.corners()?;
    let plan = if nurbs_and_planes(sheet) || one_procedural(sheet) {
        x.nurbs(&picked, how)?
    } else if several_nurbs(sheet) {
        x.pieces(&picked, how)?
    } else {
        x.plan(picked)?
    };
    let calls = x.work.calls;
    let owed = core::mem::take(&mut x.owed);
    let (mut made, changes, _) = build(sheet, &plan, cx)?;
    check_loops(&made, &plan.faces)?;
    for o in owed {
        cx.scratch.owe(o.owed, o.at);
    }
    // a retry taken (a face grown by a shorter ask, RD4) is recorded and warned of
    let report = match record_owed(&mut made, cx.scratch, mark) {
        Some(mut warnings) => {
            warnings.extend(sampled_warnings(&made));
            Report::new(warnings, Vec::new(), Vec::new(), calls)
        }
        None => Report::empty(calls),
    };
    Ok(Done::new(made, changes, report))
}

/// `sheet`'s boundary edge `edge` moved onto `mating` (the pin's `MateLaminaEdgeToSurface`,
/// `brep::p2`): the edge becomes the piece of its face's surface's section with `mating`
/// nearest its middle, and its neighbours run on along their own curves, or are cut back on
/// them, to where they cross `mating` (module docs, the mate). A corner already on `mating`
/// stays, so an edge on it is left as it is.
///
/// The work in the report is the sections and curve-surface intersections made.
///
/// # Errors
///
/// As [`extend_sheet`], less the distance's; [`ExtendRefusal::NoSection`] where the surfaces
/// do not meet within the work box, [`ExtendRefusal::OnMating`] where they are one.
pub fn mate_sheet_edge(
    sheet: &Brep,
    edge: EdgeId,
    mating: &Surface,
    cx: &mut Cx<'_>,
) -> Result<Done<Extended>, LocalError> {
    let res = cx.doc.resolution();
    if sheet.resolution() != res {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let e = sheet.edge(edge).ok_or(ExtendRefusal::NoEdge(edge))?;
    if e.fins().len() != 1 {
        return Err(ExtendRefusal::NotBoundary(edge).into());
    }
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let face = e
        .fins()
        .next()
        .ok_or(ExtendRefusal::NotBoundary(edge))?
        .face;
    let on_net = matches!(
        sheet
            .face(face)
            .ok_or_else(|| absent(face.into()))?
            .surface(),
        Surface::Nurbs(_)
    ) || one_procedural(sheet);
    let mark = cx.scratch.owed_mark();
    let mut budget = cx.budget();
    let mut x = Grow::new(sheet, res, &mut budget, cx.stop, 0.0, Some(mating.clone()));
    let plan = if on_net {
        x.mated_net(edge, face, mating)?
    } else {
        // The work box reaches past the farther corner's distance from the surface.
        for v in e.ends() {
            let p = sheet.vertex(v).ok_or_else(|| absent(v.into()))?.point();
            let (_, dist) = x.work.foot(mating, p)?;
            x.d = x.d.max(dist);
        }
        x.corners = x.corners()?;
        x.plan(BTreeSet::from([edge]))?
    };
    let calls = x.work.calls;
    let owed = core::mem::take(&mut x.owed);
    let (mut made, changes, raised) = build(sheet, &plan, cx)?;
    check_loops(&made, &plan.faces)?;
    for o in owed {
        cx.scratch.owe(o.owed, o.at);
    }
    // fitted pcurves that raised a degree are reported, as the replace's are
    let report = match record_owed(&mut made, cx.scratch, mark) {
        Some(mut warnings) => {
            warnings.extend(sampled_warnings(&made));
            Report::new(warnings, Vec::new(), raised, calls)
        }
        None => Report::new(Vec::new(), Vec::new(), raised, calls),
    };
    Ok(Done::new(made, changes, report))
}

/// What the extension reads while it plans.
struct Grow<'a, 'b> {
    work: Work<'a, 'b>,
    /// The distance, mm.
    d: f64,
    corners: [Point3; 8],
    /// The straight NURBS neighbours carried as their lines, each with its line.
    lines: BTreeMap<EdgeId, Curve>,
    /// Edges moved by their own distance rather than `d`: a plane leg's edge beside a grown
    /// NURBS face, moved through the corner the face's seam runs on to ([`Grow::nurbs`]).
    through: BTreeMap<EdgeId, f64>,
    /// The surface a mate moves the edges onto ([`mate_sheet_edge`]); `None` for an
    /// extension.
    mating: Option<Surface>,
    /// The retries taken (a surface grown by a shorter ask, RD4), each with the face it grew:
    /// noted on the operation when it finishes (`Scratch::owe`).
    owed: Vec<Owing>,
}

/// An edge's middle and the directions across it there ([`Grow::outward`]).
struct Outward {
    p: Point3,
    o: Vec3,
    n: UnitVec3,
    sense: Sense,
}

/// A picked edge's move.
struct Moved {
    face: FaceId,
    curve: Curve,
    wall: Surface,
}

/// A straight edge added along a curved neighbour's end tangent.
struct Added {
    /// The neighbour's end, which stays.
    at: VertexId,
    /// Where the added edge meets the wall: the picked edge's new end.
    to: Point3,
    /// The picked edge.
    edge: EdgeId,
    /// Where the added edge's use goes in the face: `(loop, position, sense)`.
    face: FaceId,
    slot: (usize, usize, Sense),
}

/// The geometry the draft is given.
struct Plan {
    vertices: BTreeMap<VertexId, Point3>,
    added: Vec<Added>,
    /// Every edge whose curve or ends change, with its new curve and interval; a picked
    /// edge with an added neighbour ends at the added vertex, given by `added`.
    edges: BTreeMap<EdgeId, (Curve, Extent1d)>,
    /// The faces whose trim changes.
    faces: BTreeSet<FaceId>,
    /// The faces whose surface changes, with the new surface.
    surfaces: BTreeMap<FaceId, Surface>,
    /// The faces given a traced edge (a mate's section on a NURBS face, [`Grow::mated_net`]):
    /// their pcurves have no closed form and are fitted.
    fitted: BTreeSet<FaceId>,
}

impl<'a, 'b> Grow<'a, 'b> {
    fn new(
        body: &'a Brep,
        res: Resolution,
        budget: &'b mut Budget,
        stop: &'b Stop,
        d: f64,
        mating: Option<Surface>,
    ) -> Self {
        Self {
            work: Work {
                body,
                new: BTreeMap::new(),
                res,
                tol: res.xsect().mm(),
                budget,
                stop,
                calls: 0,
                carry: None,
                given: BTreeMap::new(),
                images: BTreeMap::new(),
                wide: BTreeMap::new(),
                no_wide: false,
                owed: Vec::new(),
                feet: crate::feet::Feet::default(),
                sampled: None,
                fits: BTreeMap::new(),
                noded: Vec::new(),
                node_runs: Vec::new(),
                held: crate::delete::Held::WORLD,
                open: BTreeSet::new(),
            },
            d,
            corners: [Point3::ORIGIN; 8],
            lines: BTreeMap::new(),
            through: BTreeMap::new(),
            mating,
            owed: Vec::new(),
        }
    }
}

impl Grow<'_, '_> {
    /// The work box's corners: the body's box grown by its diagonal, twice the distance and
    /// one millimetre.
    fn corners(&self) -> Result<[Point3; 8], LocalError> {
        let b = self.work.body.bounding_box().ok_or(LocalDefect::NoBox)?;
        let (lo, hi) = (b.min(), b.max());
        let m = lo.distance(hi) + 2.0 * self.d + 1.0;
        let (lo, hi) = (
            Point3::new(lo.x - m, lo.y - m, lo.z - m),
            Point3::new(hi.x + m, hi.y + m, hi.z + m),
        );
        let mut out = [lo; 8];
        for (i, c) in out.iter_mut().enumerate() {
            *c = Point3::new(
                if i & 1 == 0 { lo.x } else { hi.x },
                if i & 2 == 0 { lo.y } else { hi.y },
                if i & 4 == 0 { lo.z } else { hi.z },
            );
        }
        Ok(out)
    }

    fn plan(&mut self, mut picked: BTreeSet<EdgeId>) -> Result<Plan, LocalError> {
        let body = self.work.body;
        // The side's closure: at a vertex with a seam, every boundary edge is picked.
        let mut queue: Vec<EdgeId> = picked.iter().copied().collect();
        while let Some(e) = queue.pop() {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            for v in edge.ends() {
                let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
                let mut seam = false;
                let mut boundary = Vec::new();
                for n in vx.edges() {
                    match n.fins().len() {
                        1 => boundary.push(n.id()),
                        2 => seam = true,
                        _ => return Err(ExtendUnsupported::Vertex(v).into()),
                    }
                }
                if seam {
                    for n in boundary {
                        if picked.insert(n) {
                            queue.push(n);
                        }
                    }
                }
            }
        }
        // The surfaces, extended through LO1, and each picked edge's wall and new curve.
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        let mut moved: BTreeMap<EdgeId, Moved> = BTreeMap::new();
        for &e in &picked {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let face = edge
                .fins()
                .next()
                .ok_or(ExtendRefusal::NotBoundary(e))?
                .face;
            if faces.insert(face) {
                self.lo1(face)?;
            }
            let m = match self.mating.clone() {
                Some(mating) => self.mated(e, face, mating)?,
                None => self.wall(e, face)?,
            };
            moved.insert(e, m);
        }
        // The vertices.
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        for &e in &picked {
            ends.extend(body.edge(e).ok_or_else(|| absent(e.into()))?.ends());
        }
        let mut vertices: BTreeMap<VertexId, Point3> = BTreeMap::new();
        let mut added: Vec<Added> = Vec::new();
        for &v in &ends {
            self.work.stop.check().map_err(|_| LocalError::Stopped)?;
            match self.vertex(v, &picked, &moved)? {
                End::Moves(p) => {
                    vertices.insert(v, p);
                }
                End::Adds(a) => added.push(a),
            }
        }
        // The edges: the picked ones on their new curves, and every edge at a moved vertex
        // on its own.
        let mut changed: BTreeSet<EdgeId> = picked.clone();
        for &v in vertices.keys() {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            changed.extend(vx.edges().map(scx_brep::Edge::id));
        }
        let mut edges: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        for &e in &changed {
            let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
            let [v0, v1] = edge.ends();
            let place = |v: VertexId| -> Result<Point3, LocalError> {
                if let Some(a) = added.iter().find(|a| a.edge == e && a.at == v) {
                    return Ok(a.to);
                }
                match vertices.get(&v) {
                    Some(p) => Ok(*p),
                    None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
                }
            };
            let (p0, p1) = (place(v0)?, place(v1)?);
            let new = moved
                .get(&e)
                .map(|m| &m.curve)
                .or_else(|| self.lines.get(&e))
                .cloned();
            edges.insert(e, self.span(e, new.as_ref(), p0, p1, v0 == v1)?);
            faces.extend(edge.fins().map(|f| f.face));
        }
        Ok(Plan {
            vertices,
            added,
            edges,
            faces,
            surfaces: BTreeMap::new(),
            fitted: BTreeSet::new(),
        })
    }

    /// Calls LO1 on the face's surface over the work box: the identity on the kinds built.
    fn lo1(&mut self, face: FaceId) -> Result<(), LocalError> {
        let s = self.work.surface_of(face)?.clone();
        if !matches!(
            s,
            Surface::Plane(_)
                | Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_)
        ) {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        let over = self.work.extent(&s, &self.corners)?;
        let grown = scx_surface::extend(&s, over)?;
        if grown.surface != s || !grown.joints.is_empty() {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        Ok(())
    }

    /// The middle of edge `e` of `face`, the unit direction out of the face across it there,
    /// square to the edge in the face's surface (`o = t x N`), the surface's normal there and
    /// the edge's sense in the face.
    fn outward(&mut self, e: EdgeId, face: FaceId) -> Result<Outward, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let f = body.face(face).ok_or_else(|| absent(face.into()))?;
        let sense = f
            .uses()
            .find(|u| u.record().edge == e)
            .map(scx_brep::Use::sense)
            .ok_or_else(|| absent(e.into()))?;
        let s = f.surface().clone();
        let t = interval.mid();
        let p = curve.point(t);
        let along = curve.jet::<1>(t, Approach::Above).d[0] * sense.sign();
        let (uv, _) = self.work.foot(&s, p)?;
        let n = s
            .normal(uv, [Approach::Above; 2])
            .ok_or(ExtendUnsupported::Curve(e))?;
        let o = along
            .cross(n.as_vec())
            .normalized()
            .ok_or(ExtendUnsupported::Curve(e))?
            .as_vec();
        Ok(Outward { p, o, n, sense })
    }

    /// The picked edge's wall and new curve (module docs).
    fn wall(&mut self, e: EdgeId, face: FaceId) -> Result<Moved, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let s = self.work.surface_of(face)?.clone();
        let Outward { p, o, n, sense } = self.outward(e, face)?;
        let d = self.through.get(&e).copied().unwrap_or(self.d);
        let tol = self.work.tol;
        let frame = |at: Point3, z: Vec3, x: Vec3| Frame::new(at, z, x).ok_or(LocalDefect::NoBox);
        // A NURBS edge on a plane within `tol` of a line moves as that line, exactly (the
        // pin's `trim_extend::is_straight`: a skin's rails and flat sections are such).
        let as_line: Option<Curve> = match (&s, curve) {
            (Surface::Plane(_), Curve::Nurbs(_)) => curve
                .line_within(*interval, tol)
                .map(|(a, dir)| Line::new(a, dir))
                .transpose()?
                .map(Curve::Line),
            _ => None,
        };
        let curve = as_line.as_ref().unwrap_or(curve);
        match (&s, curve) {
            (Surface::Plane(_), Curve::Line(l)) => {
                let new = Line::new(l.origin() + o * d, l.direction())?;
                let wall = Plane::new(frame(p + o * d, o, l.direction())?);
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Plane(wall),
                })
            }
            (Surface::Plane(pl), Curve::Circle(c)) => {
                let z = c.frame().z().as_vec();
                if z.cross(pl.frame().z().as_vec()).length() > SQUARE {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let r = c.radius().mm();
                let radial = (p - c.frame().origin()) * (1.0 / r);
                let r2 = if radial.dot(o) > 0.0 { r + d } else { r - d };
                if r2 <= tol {
                    return Err(ExtendRefusal::PastCentre(e).into());
                }
                let new = Circle::new(*c.frame(), Length::from_mm(r2), c.sense())?;
                let wall = Cylinder::new(*c.frame(), Length::from_mm(r2), Sense::Forward)?;
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Cylinder(wall),
                })
            }
            (Surface::Cylinder(cy), Curve::Circle(c)) => {
                let axis = cy.frame().z().as_vec();
                let z = c.frame().z().as_vec();
                let centre = c.frame().origin();
                let off = centre - cy.frame().origin();
                let off_axis = (off - axis * off.dot(axis)).length();
                if z.cross(axis).length() > SQUARE
                    || off_axis > tol
                    || (c.radius().mm() - cy.radius().mm()).abs() > tol
                {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let up = if o.dot(axis) > 0.0 { axis } else { axis * -1.0 };
                let x = c.frame().x().as_vec();
                let new_frame = frame(centre + up * d, z, x)?;
                let new = Circle::new(new_frame, c.radius(), c.sense())?;
                let wall = Plane::new(frame(centre + up * d, up, x)?);
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Plane(wall),
                })
            }
            (Surface::Cylinder(cy), Curve::Line(l)) => {
                let (axis, base) = (cy.frame().z().as_vec(), cy.frame().origin());
                if l.direction().cross(axis).length() > SQUARE * l.direction().length() {
                    return Err(ExtendUnsupported::Curve(e).into());
                }
                let r = cy.radius().mm();
                let turn = d / r;
                if turn >= TAU {
                    return Err(ExtendRefusal::Wraps(e).into());
                }
                let rel = p - base;
                let radial = (rel - axis * rel.dot(axis)) * (1.0 / r);
                let round = axis.cross(radial);
                let phi = if o.dot(round) > 0.0 { turn } else { -turn };
                let (sin, cos) = (fmath::sin(phi), fmath::cos(phi));
                let radial2 = radial * cos + round * sin;
                let foot = base + axis * (l.origin() - base).dot(axis);
                let new = Line::new(foot + radial2 * r, l.direction())?;
                let wall = Plane::new(frame(base, axis.cross(radial2), axis)?);
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall: Surface::Plane(wall),
                })
            }
            (Surface::Cone(k), Curve::Line(_)) => {
                // A line on a cone is a ruling.
                let fr = k.frame();
                self.turned(
                    e,
                    face,
                    curve,
                    *interval,
                    (fr.origin(), fr.z().as_vec()),
                    p,
                    o,
                    d,
                )
            }
            (Surface::Torus(t), Curve::Circle(c))
                if meridian(t.frame(), t.major().mm(), t.minor().mm(), c, tol) =>
            {
                let fr = t.frame();
                self.turned(
                    e,
                    face,
                    curve,
                    *interval,
                    (fr.origin(), fr.z().as_vec()),
                    p,
                    o,
                    d,
                )
            }
            (Surface::Sphere(sp), Curve::Circle(c))
                if meridian(sp.frame(), 0.0, sp.radius().mm(), c, tol) =>
            {
                let fr = sp.frame();
                self.turned(
                    e,
                    face,
                    curve,
                    *interval,
                    (fr.origin(), fr.z().as_vec()),
                    p,
                    o,
                    d,
                )
            }
            (Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_), Curve::Circle(c)) => {
                let par = parallel(&s, c, p, o, d, tol).ok_or(ExtendUnsupported::Curve(e))?;
                let (centre, radius, wall) = par.map_err(|why| why.of(e))?;
                let new_frame = frame(centre, c.frame().z().as_vec(), c.frame().x().as_vec())?;
                let new = Circle::new(new_frame, Length::from_mm(radius), c.sense())?;
                Ok(Moved {
                    face,
                    curve: new.into(),
                    wall,
                })
            }
            (Surface::Plane(_), Curve::Nurbs(_) | Curve::Ellipse(_)) => {
                // Its offset in the plane over its own interval (the pin's
                // `trim_extend::offset`), to the right of its run seen from the normal the face
                // lies to the left of, within a tenth of the tolerance: the pin's `0.1 * tol`.
                let up = if sense == Sense::Forward { n } else { -n };
                let off = curve
                    .planar_offset(
                        *interval,
                        up,
                        d,
                        0.1 * tol,
                        self.work.budget,
                        self.work.stop,
                    )
                    .map_err(|err| match err {
                        CurveError::Offset(_) => ExtendUnsupported::Offset(e).into(),
                        other => LocalError::from(other),
                    })?;
                // Its wall: the offset raised square to the plane through the work box, as
                // the exact net of that extrusion (a NURBS wall, which the hits search).
                let reach = self.corners[0].distance(self.corners[7]);
                let v = Extent1d::new(-reach, reach).ok_or(LocalDefect::NoBox)?;
                let raised = Extrusion::new(&off.curve, off.over, n.as_vec(), v)
                    .and_then(Procedural::new)
                    .map_err(SurfaceError::Procedural)?;
                Ok(Moved {
                    face,
                    curve: off.curve,
                    wall: Surface::Nurbs(Arc::clone(raised.shared_net())),
                })
            }
            _ => Err(ExtendUnsupported::Curve(e).into()),
        }
    }

    /// A cone's ruling or a torus's or sphere's meridian (`curve` over `interval`) turned about the axis
    /// `(base, axis)` (unit) so that the length across at the edge's middle, along the
    /// parallel there, is `d`: the pin's `one_face` / `surface_grown`, which extends the
    /// surface's box past that side by `Surface::extended_by_distance`, the length across
    /// measured at the side's middle. Its wall is the plane through the axis and the new
    /// curve. `p` and `o` are the edge's point and outward direction ([`Grow::outward`]).
    #[allow(clippy::too_many_arguments)]
    fn turned(
        &self,
        e: EdgeId,
        face: FaceId,
        curve: &Curve,
        interval: Extent1d,
        (base, axis): (Point3, Vec3),
        p: Point3,
        o: Vec3,
        d: f64,
    ) -> Result<Moved, LocalError> {
        let tol = self.work.tol;
        let radial = |q: Point3| {
            let rel = q - base;
            rel - axis * rel.dot(axis)
        };
        let m = curve.point(interval.mid());
        let rm = radial(m);
        let rho = rm.length();
        if rho <= tol {
            return Err(ExtendUnsupported::Curve(e).into());
        }
        let turn = d / rho;
        if turn >= TAU {
            return Err(ExtendRefusal::Wraps(e).into());
        }
        // The way round the axis `o` points, read where it was taken (the middle's radial if
        // `p` is on the axis, a ruling's end at the apex).
        let rp = radial(p);
        let from = if rp.length() > tol { rp } else { rm };
        let phi = if o.dot(axis.cross(from)) > 0.0 {
            turn
        } else {
            -turn
        };
        let rot = Affine::rotation(base, axis, phi).map_err(|_| ExtendUnsupported::Curve(e))?;
        let (new, _) = curve.transformed(&rot)?;
        let r2 = rot.apply_vec(rm);
        let wall = Frame::new(base, axis.cross(r2), axis).ok_or(LocalDefect::NoBox)?;
        Ok(Moved {
            face,
            curve: new,
            wall: Surface::Plane(Plane::new(wall)),
        })
    }

    /// Where the vertex goes (module docs).
    fn vertex(
        &mut self,
        v: VertexId,
        picked: &BTreeSet<EdgeId>,
        moved: &BTreeMap<EdgeId, Moved>,
    ) -> Result<End, LocalError> {
        let body = self.work.body;
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let old = vx.point();
        // A mated corner already on the surface stays.
        if let Some(mating) = self.mating.clone() {
            let (_, dist) = self.work.foot(&mating, old)?;
            if dist <= self.work.tol {
                return Ok(End::Moves(old));
            }
        }
        let (mut mine, mut seams, mut others) = (Vec::new(), Vec::new(), Vec::new());
        for e in vx.edges() {
            let id = e.id();
            if picked.contains(&id) {
                mine.push(id);
            } else if e.fins().len() == 2 {
                seams.push(id);
            } else {
                others.push(id);
            }
        }
        let wall_of = |e: EdgeId| moved.get(&e).ok_or_else(|| absent(e.into()));
        match (mine.as_slice(), seams.as_slice(), others.as_slice()) {
            // A seam runs on to the side's walls.
            (&[first, ..], &[s], &[]) => {
                let (k, out) = self.carried(s, v)?;
                let wall = wall_of(first)?.wall.clone();
                let on = self.filter(wall_of(first)?)?;
                let far = self.far(s, v)?;
                let p = self
                    .reach(&k, old, out, &wall, on.as_ref(), far)?
                    .ok_or(ExtendRefusal::NeverMeets(s))?;
                for &e in &mine {
                    let w = wall_of(e)?.wall.clone();
                    let (_, dist) = self.work.foot(&w, p)?;
                    if dist > self.work.tol {
                        return Err(ExtendRefusal::WallsDisagree(v).into());
                    }
                }
                Ok(End::Moves(p))
            }
            // Two picked edges meet where one's new curve crosses the other's wall.
            (&[a, b], &[], &[]) => {
                let c = wall_of(a)?.curve.clone();
                let w = wall_of(b)?.wall.clone();
                let corners = self.corners;
                let p = self
                    .work
                    .hit(&c, &w, old, &corners)?
                    .ok_or(ExtendRefusal::NeverMeets(b))?;
                if let Some(on) = self.filter(wall_of(b)?)?
                    && !on_curve(&on, p, self.work.tol, self.work.budget, self.work.stop)?
                {
                    return Err(ExtendRefusal::NeverMeets(b).into());
                }
                Ok(End::Moves(p))
            }
            // A closed picked edge alone: its vertex onto its new curve.
            (&[e], &[], &[]) => {
                let c = &wall_of(e)?.curve;
                let at = c
                    .invert_within(old, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                Ok(End::Moves(c.point(at)))
            }
            // A neighbour carried along.
            (&[e], &[], &[n]) => {
                let face = wall_of(e)?.face;
                let wall = wall_of(e)?.wall.clone();
                let nb = body.edge(n).ok_or_else(|| absent(n.into()))?;
                let EdgeShape::Curve { curve, interval } = &nb.geometry().shape else {
                    return Err(ExtendUnsupported::Vertex(v).into());
                };
                let (k, out) = self.carried(n, v)?;
                let on = self.filter(wall_of(e)?)?;
                let far = self.far(n, v)?;
                let plane = matches!(self.work.surface_of(face)?, Surface::Plane(_));
                // A NURBS neighbour on a plane within `tol` of a line is carried as that line
                // and becomes it, lengthened (the pin's `trim_extend::is_straight`).
                if plane
                    && matches!(curve, Curve::Nurbs(_))
                    && let Some((a, dir)) = curve.line_within(*interval, self.work.tol)
                {
                    let line: Curve = Line::new(a, dir)?.into();
                    let p = self
                        .reach(&line, old, out, &wall, on.as_ref(), far)?
                        .ok_or(ExtendRefusal::NeverMeets(n))?;
                    self.lines.insert(n, line);
                    return Ok(End::Moves(p));
                }
                // A line on any face, and a conic on a curved one, is carried on as its own
                // curve: a conic with an arc on an algebraic surface lies on it whole.
                if matches!(curve, Curve::Line(_)) || (!plane && !matches!(curve, Curve::Nurbs(_)))
                {
                    let p = self
                        .reach(&k, old, out, &wall, on.as_ref(), far)?
                        .ok_or(ExtendRefusal::NeverMeets(n))?;
                    return Ok(End::Moves(p));
                }
                if !plane {
                    return Err(ExtendUnsupported::Neighbour(n).into());
                }
                // A mate that trims the face back cuts the curved neighbour on its own curve.
                if far.is_some()
                    && let Some(p) = self.back(&k, old, out, &wall, on.as_ref(), far)?
                {
                    return Ok(End::Moves(p));
                }
                let tangent: Curve = Line::new(old, out)?.into();
                let to = self
                    .reach(&tangent, old, out, &wall, on.as_ref(), None)?
                    .ok_or(ExtendRefusal::NeverMeets(n))?;
                let slot = slot(body, face, n, e, v)?;
                Ok(End::Adds(Added {
                    at: v,
                    to,
                    edge: e,
                    face,
                    slot,
                }))
            }
            _ => Err(ExtendUnsupported::Vertex(v).into()),
        }
    }

    /// The edge's curve and its direction out of the edge at its end `v`.
    fn carried(&self, e: EdgeId, v: VertexId) -> Result<(Curve, Vec3), LocalError> {
        let edge = self.work.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Vertex(v).into());
        };
        let [a, b] = edge.ends();
        let out = if a == b {
            return Err(ExtendUnsupported::Vertex(v).into());
        } else if b == v {
            curve.jet::<1>(interval.max(), Approach::Below).d[0]
        } else {
            curve.jet::<1>(interval.min(), Approach::Above).d[0] * -1.0
        };
        Ok((curve.clone(), out))
    }

    /// The new curve to keep a wall's hits on, where the wall meets the face's surface in
    /// more than that curve: a torus's parallel's plane or cylinder meets it in a second
    /// circle, and a cylinder's ruling's plane through the axis in the opposite ruling.
    /// Elsewhere the wall meets the surface in the new curve alone and no hit is filtered
    /// (research 78, `LO8n` as built).
    fn filter(&self, m: &Moved) -> Result<Option<Curve>, LocalError> {
        // A mating surface may meet the face's surface in several pieces: the chosen one.
        if self.mating.is_some() {
            return Ok(Some(m.curve.clone()));
        }
        let twice = match self.work.surface_of(m.face)? {
            Surface::Torus(_) => true,
            Surface::Cylinder(_) => matches!(m.curve, Curve::Line(_)),
            _ => false,
        };
        Ok(twice.then(|| m.curve.clone()))
    }

    /// Where `k` crosses `wall` (on `on`, when given) going back from `from`, against `out`,
    /// short of the neighbour's other end `far`: the crossing nearest to `from`. `None`
    /// without `far` or without such a crossing.
    fn back(
        &mut self,
        k: &Curve,
        from: Point3,
        out: Vec3,
        wall: &Surface,
        on: Option<&Curve>,
        far: Option<Point3>,
    ) -> Result<Option<Point3>, LocalError> {
        let Some(far) = far else {
            return Ok(None);
        };
        let t = k
            .invert_within(from, None, self.work.budget, self.work.stop)?
            .foot()
            .at;
        let mut tf = k
            .invert_within(far, None, self.work.budget, self.work.stop)?
            .foot()
            .at;
        let vel = k.jet::<1>(t, Approach::Above).d[0];
        let ahead = vel.dot(out) >= 0.0;
        // Back is against `out`: below `t` where `k` runs out, above it otherwise.
        if let Some(per) = k.domain().period() {
            if ahead {
                while tf >= t {
                    tf -= per;
                }
                while tf < t - per {
                    tf += per;
                }
            } else {
                while tf <= t {
                    tf += per;
                }
                while tf > t + per {
                    tf -= per;
                }
            }
        }
        let Some(ce) = Extent1d::new(t.min(tf), t.max(tf)) else {
            return Ok(None);
        };
        let se = self.work.extent(wall, &self.corners)?;
        self.work.calls += 1;
        let hits = intersect_curve(
            k,
            &ce,
            wall,
            &se,
            self.work.res,
            self.work.budget,
            self.work.stop,
        )?;
        let tol = self.work.tol;
        let mut best: Option<(f64, Point3)> = None;
        for h in &hits {
            let CurveSurfaceHit::Point { t: th, point, .. } = h else {
                continue;
            };
            if point.distance(from) <= tol || point.distance(far) <= tol {
                continue;
            }
            if let Some(c) = on
                && !on_curve(c, *point, tol, self.work.budget, self.work.stop)?
            {
                continue;
            }
            let gone = (th - t).abs();
            if best.is_none_or(|(g, _)| gone < g) {
                best = Some((gone, *point));
            }
        }
        Ok(best.map(|(_, p)| p))
    }

    /// The other end of neighbour `n` at `v`, for a mate; `None` for an extension, which
    /// only grows.
    fn far(&self, n: EdgeId, v: VertexId) -> Result<Option<Point3>, LocalError> {
        if self.mating.is_none() {
            return Ok(None);
        }
        let body = self.work.body;
        let edge = body.edge(n).ok_or_else(|| absent(n.into()))?;
        let [a, b] = edge.ends();
        let w = if a == v { b } else { a };
        Ok(Some(
            body.vertex(w).ok_or_else(|| absent(w.into()))?.point(),
        ))
    }

    /// The picked edge's new curve on `mating`: the piece of the face's surface's section
    /// with it nearest the edge's middle (module docs, the mate).
    fn mated(&mut self, e: EdgeId, face: FaceId, mating: Surface) -> Result<Moved, LocalError> {
        let body = self.work.body;
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let mid = curve.point(interval.mid());
        let s = self.work.surface_of(face)?.clone();
        let corners = self.corners;
        let pieces = match self.work.section_of(e, &s, &mating, &corners)? {
            NewCurve::Pieces(pieces, _) => pieces,
            NewCurve::Coincident => return Err(ExtendRefusal::OnMating(e).into()),
            // A section of two surfaces gives pieces or one surface, never these (a kept
            // section is the replacement's own edges').
            NewCurve::Seam(_) | NewCurve::Carried(..) | NewCurve::Given(_) | NewCurve::Kept(_) => {
                Vec::new()
            }
        };
        let curve = nearest_piece(pieces, mid, self.work.budget, self.work.stop)?
            .ok_or(ExtendRefusal::NoSection(e))?;
        Ok(Moved {
            face,
            curve,
            wall: mating,
        })
    }

    /// Where `k`, followed from `from` in the direction `out`, first crosses `wall` past
    /// `from` (on the curve `on`, when given), within the work box, first by `k`'s parameter.
    /// With `far` (a mate: the neighbour's other end), a crossing back between `from` and
    /// `far` is taken first, the nearest to `from` ([`Self::back`]).
    fn reach(
        &mut self,
        k: &Curve,
        from: Point3,
        out: Vec3,
        wall: &Surface,
        on: Option<&Curve>,
        far: Option<Point3>,
    ) -> Result<Option<Point3>, LocalError> {
        if far.is_some()
            && let Some(p) = self.back(k, from, out, wall, on, far)?
        {
            return Ok(Some(p));
        }
        let t = k
            .invert_within(from, None, self.work.budget, self.work.stop)?
            .foot()
            .at;
        let vel = k.jet::<1>(t, Approach::Above).d[0];
        let length = match k.domain().period() {
            Some(p) => p,
            None => self.corners[0].distance(self.corners[7]) / vel.length().max(f64::MIN_POSITIVE),
        };
        let ahead = vel.dot(out) >= 0.0;
        let ce = if ahead {
            Extent1d::new(t, t + length)
        } else {
            Extent1d::new(t - length, t)
        };
        // A bounded curve (a NURBS face's iso, [`Grow::mated_net`]) is followed to its end.
        let ce = match (ce, k.domain()) {
            (Some(ce), ParamDomain::Bounded(d)) => {
                Extent1d::new(ce.min().max(d.min()), ce.max().min(d.max()))
            }
            (ce, _) => ce,
        };
        let Some(ce) = ce else {
            return Ok(None);
        };
        let se = self.work.extent(wall, &self.corners)?;
        self.work.calls += 1;
        let hits = intersect_curve(
            k,
            &ce,
            wall,
            &se,
            self.work.res,
            self.work.budget,
            self.work.stop,
        )?;
        let tol = self.work.tol;
        let least = tol / vel.length().max(f64::MIN_POSITIVE);
        let mut best: Option<(f64, Point3)> = None;
        for h in &hits {
            let CurveSurfaceHit::Point { t: th, point, .. } = h else {
                continue;
            };
            let gone = if ahead { th - t } else { t - th };
            if gone <= least || point.distance(from) <= tol {
                continue;
            }
            if let Some(c) = on
                && !on_curve(c, *point, tol, self.work.budget, self.work.stop)?
            {
                continue;
            }
            if best.is_none_or(|(g, _)| gone < g) {
                best = Some((gone, *point));
            }
        }
        Ok(best.map(|(_, p)| p))
    }

    /// The edge's curve (its new one when given, turned to run as the old one did) over its
    /// new ends; a closed edge takes a full turn.
    fn span(
        &mut self,
        e: EdgeId,
        new: Option<&Curve>,
        p0: Point3,
        p1: Point3,
        closed: bool,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let edge = self.work.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve {
            curve: old,
            interval,
        } = &edge.geometry().shape
        else {
            return Err(ExtendUnsupported::Curve(e).into());
        };
        let tol = self.work.tol;
        if let (None, Some(per), false) = (new, old.domain().period(), closed) {
            // The old curve grown at its ends: unwrap the new ends outward from the old ones.
            let eps = tol
                / old.jet::<1>(interval.min(), Approach::Above).d[0]
                    .length()
                    .max(tol);
            let mut t0 = old
                .invert_within(p0, None, self.work.budget, self.work.stop)?
                .foot()
                .at;
            let mut t1 = old
                .invert_within(p1, None, self.work.budget, self.work.stop)?
                .foot()
                .at;
            // A mate may trim the curve back: ends inside the old interval stay there.
            if self.mating.is_some() {
                let into = |mut t: f64| {
                    while t < interval.min() - eps {
                        t += per;
                    }
                    while t >= interval.min() + per - eps {
                        t -= per;
                    }
                    t
                };
                let (a, b) = (into(t0), into(t1));
                let inside = |t: f64| t <= interval.max() + eps;
                if inside(a) && inside(b) && b > a {
                    return Ok((
                        old.clone(),
                        Extent1d::new(a, b).ok_or(ExtendRefusal::Flips(e))?,
                    ));
                }
            }
            while t0 > interval.min() + eps {
                t0 -= per;
            }
            while t0 + per <= interval.min() + eps {
                t0 += per;
            }
            while t1 < interval.max() - eps {
                t1 += per;
            }
            while t1 - per >= interval.max() - eps {
                t1 -= per;
            }
            if t1 - t0 >= per - eps {
                return Err(ExtendRefusal::Wraps(e).into());
            }
            return match Extent1d::new(t0, t1) {
                Some(ivl) if t1 > t0 => Ok((old.clone(), ivl)),
                _ => Err(ExtendRefusal::Flips(e).into()),
            };
        }
        let mut curve = new.unwrap_or(old).clone();
        let old_dir = old.jet::<1>(interval.min(), Approach::Above).d[0];
        let mut t0 = curve
            .invert_within(p0, None, self.work.budget, self.work.stop)?
            .foot()
            .at;
        if curve.jet::<1>(t0, Approach::Above).d[0].dot(old_dir) < 0.0 {
            curve = curve.reversed();
            t0 = curve
                .invert_within(p0, None, self.work.budget, self.work.stop)?
                .foot()
                .at;
        }
        let t1 = match curve.domain().period() {
            Some(per) if closed => t0 + per,
            Some(per) => {
                let mut t1 = curve
                    .invert_within(p1, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                while t1 <= t0 {
                    t1 += per;
                }
                while t1 > t0 + per {
                    t1 -= per;
                }
                t1
            }
            None => {
                curve
                    .invert_within(p1, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at
            }
        };
        if !closed && p0.distance(p1) <= tol {
            return Err(ExtendRefusal::Flips(e).into());
        }
        match Extent1d::new(t0, t1) {
            Some(ivl) if t1 > t0 => Ok((curve, ivl)),
            _ => Err(ExtendRefusal::Flips(e).into()),
        }
    }
}

/// The pin's `near` (ops `extend.rs`): an edge within ten tolerances of a box side runs along
/// it.
const NEAR: f64 = 10.0;

/// Whether the sheet is one face on a NURBS surface and plane faces beside it: grown by the
/// surface's extension ([`Grow::nurbs`]).
fn nurbs_and_planes(sheet: &Brep) -> bool {
    let mut nurbs = 0;
    for f in sheet.faces() {
        match f.surface() {
            Surface::Nurbs(_) => nurbs += 1,
            Surface::Plane(_) => {}
            _ => return false,
        }
    }
    nurbs == 1
}

/// Whether the sheet is one face on a blend, an offset, a revolution or an extrusion: grown
/// by that surface's extension as the pin's ops `one_face` grows any surface that does not
/// reach past its trims (`surface_grown` over `Surface::extended_by_distance`: a blend by its
/// definition, an offset by its base, a revolution or an extrusion by its exact B-spline
/// form), PF1883.
fn one_procedural(sheet: &Brep) -> bool {
    let mut faces = sheet.faces();
    match (faces.next(), faces.next()) {
        (Some(f), None) => match f.surface() {
            Surface::Procedural(p) => matches!(
                p.definition(),
                Definition::Blend(_)
                    | Definition::Offset(_)
                    | Definition::Revolution(_)
                    | Definition::Extrusion(_)
            ),
            _ => false,
        },
        _ => false,
    }
}

/// The NURBS surface that stands for `s` over its face box `dom` where the extension reads
/// sides, partials and iso curves: a NURBS surface itself; a blend's net (its points
/// exactly); an offset's net (within its certified bound, over its box); a revolution's or an
/// extrusion's exact form over `dom`. `None` for any other kind.
fn net_view(s: &Surface, dom: Extent2d) -> Option<Cow<'_, NurbsSurface<3>>> {
    match s {
        Surface::Nurbs(n) => Some(Cow::Borrowed(&**n)),
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(_) => p.exact_net().map(Cow::Borrowed),
            Definition::Offset(_) => p.net_over(&dom).map(|(n, _)| Cow::Borrowed(&**n)),
            Definition::Revolution(_) | Definition::Extrusion(_) => {
                p.to_nurbs(&dom).ok().map(Cow::Owned)
            }
            _ => None,
        },
        _ => None,
    }
}

/// The box face `f`'s straight pcurves span (a pole's point use adds nothing: its side's
/// corners are its neighbours' ends); `None` where a use is not a straight pcurve or a point.
fn pcurve_box(f: scx_brep::Face<'_>) -> Option<Extent2d> {
    let mut pts: Vec<Point2> = Vec::new();
    for u in f.uses() {
        match u.geom() {
            UseGeom::Point(_) => {}
            UseGeom::Pcurve {
                curve: c @ Curve2::Line(_),
                interval,
            } => {
                pts.push(c.point(interval.min()));
                pts.push(c.point(interval.max()));
            }
            UseGeom::Pcurve { .. } => return None,
        }
    }
    let (first, rest) = pts.split_first()?;
    let (mut lo, mut hi) = (*first, *first);
    for p in rest {
        lo = Point2::new(lo.x.min(p.x), lo.y.min(p.y));
        hi = Point2::new(hi.x.max(p.x), hi.y.max(p.y));
    }
    Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y)
}

/// Whether the sheet is several faces, each on a NURBS surface: grown as the pieces of one
/// surface ([`Grow::pieces`]).
fn several_nurbs(sheet: &Brep) -> bool {
    sheet.faces().count() > 1
        && sheet
            .faces()
            .all(|f| matches!(f.surface(), Surface::Nurbs(_)))
}

/// The NURBS face to grow and its edge on the side, for the one edge `e` picked (the pin's
/// `side_extend::curved_of`): `e`'s own face where that is the NURBS one (or a one-face
/// procedural sheet's, [`one_procedural`]); for a plane's edge,
/// the NURBS face across the seam that meets `e` at a vertex, and its edge there other than
/// the seam.
fn curved_of(body: &Brep, e: EdgeId) -> Result<(FaceId, EdgeId), LocalError> {
    let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
    let f = edge
        .fins()
        .next()
        .ok_or(ExtendRefusal::NotBoundary(e))?
        .face;
    let face = body.face(f).ok_or_else(|| absent(f.into()))?;
    if matches!(face.surface(), Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Ok((f, e));
    }
    let ends = edge.ends();
    let mut found = None;
    for u in face.uses() {
        let seam = u.edge();
        if seam.id() == e || seam.fins().len() != 2 {
            continue;
        }
        let Some(&at) = seam.ends().iter().find(|v| ends.contains(v)) else {
            continue;
        };
        for g in seam.fins().map(|x| x.face).filter(|&g| g != f) {
            let gf = body.face(g).ok_or_else(|| absent(g.into()))?;
            if !matches!(gf.surface(), Surface::Nurbs(_)) {
                continue;
            }
            if found.is_some() {
                return Err(ExtendUnsupported::NotSide(e).into());
            }
            found = Some((g, seam.id(), at));
        }
    }
    let (g, seam, at) = found.ok_or(ExtendUnsupported::NotSide(e))?;
    let gf = body.face(g).ok_or_else(|| absent(g.into()))?;
    let mut side = None;
    for u in gf.uses() {
        let c = u.edge();
        if c.id() != seam && c.ends().contains(&at) {
            if side.is_some() {
                return Err(ExtendUnsupported::Vertex(at).into());
            }
            side = Some(c.id());
        }
    }
    Ok((g, side.ok_or(ExtendUnsupported::NotSide(e))?))
}

/// The one edge picked of a NURBS route (the pin's ops take one edge), refused as not a side
/// for more.
fn one_pick(picked: &BTreeSet<EdgeId>) -> Result<EdgeId, LocalError> {
    let mut it = picked.iter().copied();
    match (it.next(), it.next()) {
        (Some(e), None) => Ok(e),
        (Some(first), Some(_)) => Err(ExtendUnsupported::NotSide(first).into()),
        (None, _) => Err(ExtendRefusal::NoEdges.into()),
    }
}

/// Each use of a face with the side of its box it runs along.
type SideUses = Vec<(EdgeId, Boundary)>;

/// A sheet's faces as the pieces of one NURBS surface ([`one_surface`], the pin's kernel
/// `sheet::Pieces`); a one-face NURBS sheet is the one piece of its own surface.
struct Pieces {
    /// The surface the faces are the pieces of.
    surface: Surface,
    /// Its whole box: the faces' boxes together.
    whole: Extent2d,
    /// Each face and its box, by u interval, then by v interval within it.
    faces: Vec<(FaceId, Extent2d)>,
    /// The u parameters between the pieces, increasing.
    u_cuts: Vec<f64>,
    /// The v parameters between the pieces, increasing.
    v_cuts: Vec<f64>,
}

impl Pieces {
    /// Whether side `side` of a face's box `bx` is on the same side of the whole box.
    fn on_side(&self, bx: Extent2d, side: Boundary) -> bool {
        side_at(bx, side) == side_at(self.whole, side)
    }

    /// The pieces of `surface` cut where the faces were (the pin's kernel `sheet::sheet_of`,
    /// its split): at the u cuts, then each column at the v cuts, in the order of
    /// [`Pieces::faces`].
    fn cut(&self, surface: &NurbsSurface<3>) -> Result<Vec<NurbsSurface<3>>, LocalError> {
        let split = |s: &NurbsSurface<3>, axis: ParamAxis, cuts: &[f64]| {
            let mut out = Vec::with_capacity(cuts.len() + 1);
            let mut rest = s.clone();
            for &t in cuts {
                let (low, high) = rest.split(axis, t).map_err(SurfaceError::Nurbs)?;
                out.push(low);
                rest = high;
            }
            out.push(rest);
            Ok::<_, LocalError>(out)
        };
        let mut out = Vec::with_capacity(self.faces.len());
        for column in split(surface, ParamAxis::U, &self.u_cuts)? {
            out.extend(split(&column, ParamAxis::V, &self.v_cuts)?);
        }
        Ok(out)
    }
}

/// The fixed parameter of side `side` of box `bx`.
fn side_at(bx: Extent2d, side: Boundary) -> f64 {
    match side {
        Boundary::UMin => bx.x_min(),
        Boundary::UMax => bx.x_max(),
        Boundary::VMin => bx.y_min(),
        Boundary::VMax => bx.y_max(),
    }
}

/// Each use of `face` (on `n`, its box `dom`) and the side of the box it runs along
/// ([`box_side`]), a pole's point use left out; `None` where a use is not a straight pcurve
/// on a side.
fn use_sides(
    face: scx_brep::Face<'_>,
    n: &NurbsSurface<3>,
    dom: Extent2d,
    band: f64,
) -> Option<Vec<(EdgeId, Boundary)>> {
    let mut out = Vec::new();
    for u in face.uses() {
        match u.geom() {
            UseGeom::Point(_) => {}
            UseGeom::Pcurve {
                curve: c @ Curve2::Line(_),
                interval,
            } => {
                let ends = [c.point(interval.min()), c.point(interval.max())];
                let (side, _) = box_side(n, dom, ends, band)?;
                out.push((u.record().edge, side));
            }
            UseGeom::Pcurve { .. } => return None,
        }
    }
    Some(out)
}

/// Whether the sides `on` cover every side of `n`'s box `dom` but those collapsed to a point
/// within `band` (a pole): the face is its surface's whole box.
fn whole_box(n: &Surface, dom: Extent2d, on: &[(EdgeId, Boundary)], band: f64) -> bool {
    Boundary::ALL.into_iter().all(|side| {
        on.iter().any(|&(_, s)| s == side)
            || n.point(box_corner(dom, side, 0))
                .distance(n.point(box_corner(dom, side, 1)))
                <= band
    })
}

/// The sheet's faces as the pieces of one NURBS surface, as a split leaves them, or `None`
/// where they are not (the pin's kernel `sheet::one_surface`): each face on a NURBS surface,
/// one loop, its surface's whole box ([`whole_box`]), the boxes tiling one grid of
/// parameters exactly, and each piece continuing its neighbour exactly
/// ([`NurbsSurface::continues`]). The pieces are joined back in v within each u interval,
/// then in u ([`NurbsSurface::joined`] at tolerance 0, which then moves nothing).
fn one_surface(body: &Brep, band: f64) -> Result<Option<Pieces>, LocalError> {
    let mut cells: Vec<(FaceId, Extent2d, &NurbsSurface<3>)> = Vec::new();
    for f in body.faces() {
        let Surface::Nurbs(n) = f.surface() else {
            return Ok(None);
        };
        let dom = n.domain();
        if f.loops().count() != 1 {
            return Ok(None);
        }
        let Some(on) = use_sides(f, n, dom, band) else {
            return Ok(None);
        };
        if !whole_box(f.surface(), dom, &on, band) {
            return Ok(None);
        }
        cells.push((f.id(), dom, n));
    }
    // The grid: every face's box one cell of it, each cell one face's.
    let breaks = |of: &dyn Fn(Extent2d) -> [f64; 2]| -> Vec<f64> {
        let mut x: Vec<f64> = cells.iter().flat_map(|c| of(c.1)).collect();
        x.sort_by(f64::total_cmp);
        x.dedup();
        x
    };
    let us = breaks(&|b| [b.x_min(), b.x_max()]);
    let vs = breaks(&|b| [b.y_min(), b.y_max()]);
    let (columns, rows) = (us.len().saturating_sub(1), vs.len().saturating_sub(1));
    if cells.is_empty() || columns.checked_mul(rows) != Some(cells.len()) {
        return Ok(None);
    }
    let interval = |x: &[f64], a: f64, b: f64| {
        x.windows(2)
            .position(|w| matches!(w, [p, q] if *p == a && *q == b))
    };
    let mut grid: Vec<Option<(FaceId, Extent2d, &NurbsSurface<3>)>> = vec![None; cells.len()];
    for cell in cells {
        let b = cell.1;
        let (Some(i), Some(j)) = (
            interval(&us, b.x_min(), b.x_max()),
            interval(&vs, b.y_min(), b.y_max()),
        ) else {
            return Ok(None);
        };
        let Some(slot) = grid.get_mut(i * rows + j) else {
            return Ok(None);
        };
        if slot.is_some() {
            return Ok(None);
        }
        *slot = Some(cell);
    }
    let grid: Vec<(FaceId, Extent2d, &NurbsSurface<3>)> = grid.into_iter().flatten().collect();
    let joined = |pieces: &[&NurbsSurface<3>],
                  axis: ParamAxis|
     -> Result<Option<NurbsSurface<3>>, LocalError> {
        let Some((&first, rest)) = pieces.split_first() else {
            return Ok(None);
        };
        let mut out = first.clone();
        for &next in rest {
            if !out.continues(next, axis) {
                return Ok(None);
            }
            out = out
                .joined(next, axis, 0.0)
                .map_err(SurfaceError::Nurbs)?
                .surface;
        }
        Ok(Some(out))
    };
    let mut joined_columns = Vec::with_capacity(columns);
    for column in grid.chunks(rows.max(1)) {
        let pieces: Vec<&NurbsSurface<3>> = column.iter().map(|c| c.2).collect();
        let Some(c) = joined(&pieces, ParamAxis::V)? else {
            return Ok(None);
        };
        joined_columns.push(c);
    }
    let Some(whole) = joined(&joined_columns.iter().collect::<Vec<_>>(), ParamAxis::U)? else {
        return Ok(None);
    };
    let inner = |x: &[f64]| {
        x.get(1..x.len().saturating_sub(1))
            .unwrap_or_default()
            .to_vec()
    };
    Ok(Some(Pieces {
        whole: whole.domain(),
        surface: Surface::Nurbs(Arc::new(whole)),
        faces: grid.iter().map(|c| (c.0, c.1)).collect(),
        u_cuts: inner(&us),
        v_cuts: inner(&vs),
    }))
}

impl Grow<'_, '_> {
    /// The one-face NURBS sheet grown past the side of its surface's box that the one picked
    /// edge runs along all of (the pin's ops `surface_grown`, `grown_side` and `collapsed`
    /// over `Surface::extended_by_distance`): the face as the one piece of its own surface
    /// ([`Grow::grown_pieces`]), then the plane legs beside it ([`Grow::legs`]).
    fn nurbs(&mut self, picked: &BTreeSet<EdgeId>, how: Continuation) -> Result<Plan, LocalError> {
        let body = self.work.body;
        let (face, e) = curved_of(body, one_pick(picked)?)?;
        let f = body.face(face).ok_or_else(|| absent(face.into()))?;
        // A NURBS face's box is its net's; another kind's (`one_procedural`) the box its
        // straight pcurves span, which [`Grow::grown_pieces`] checks is its whole box.
        let dom = match f.surface() {
            Surface::Nurbs(n) => n.domain(),
            Surface::Procedural(_) => pcurve_box(f).ok_or(ExtendUnsupported::Surface(face))?,
            _ => return Err(ExtendUnsupported::Surface(face).into()),
        };
        if f.loops().count() != 1 {
            return Err(ExtendUnsupported::Surface(face).into());
        }
        let pieces = Pieces {
            surface: f.surface().clone(),
            whole: dom,
            faces: vec![(face, dom)],
            u_cuts: Vec::new(),
            v_cuts: Vec::new(),
        };
        let mut plan = self.grown_pieces(&pieces, face, e, how)?;
        let edges: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
        self.legs(face, &edges, &mut plan)?;
        Ok(plan)
    }

    /// A sheet of several NURBS faces that are the pieces of one surface (the pin's ops
    /// `pieces_extended` over the kernel's `one_surface`): that surface grown once past the
    /// side of the whole box the one picked edge's face side is on ([`Grow::grown_pieces`]).
    /// A sheet whose faces are not such pieces is [`ExtendUnsupported::NotPieces`].
    fn pieces(&mut self, picked: &BTreeSet<EdgeId>, how: Continuation) -> Result<Plan, LocalError> {
        let body = self.work.body;
        let e = one_pick(picked)?;
        let pieces =
            one_surface(body, NEAR * self.work.tol)?.ok_or(ExtendUnsupported::NotPieces(e))?;
        let face = body
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .fins()
            .next()
            .ok_or(ExtendRefusal::NotBoundary(e))?
            .face;
        self.grown_pieces(&pieces, face, e, how)
    }

    /// The pieces' surface grown past the side of the whole box that edge `e` of `face` runs
    /// all of (the pin's ops `surface_grown` and `pieces_extended`, `grown_side` and
    /// `collapsed`, over `Surface::extended_by_distance_at`): the surface extended by
    /// [`scx_surface::extend_by_distance_at`], the length across measured at `face`'s side;
    /// cut again where the faces were ([`Pieces::cut`]); each face on the side given its new
    /// piece, its edge on the side moved to the new side, and the edges at the side's corners
    /// (the sides beside it and the seams between the faces on it) run on along their iso
    /// curves across to the new corners. Every other face and edge is kept. The box sides are
    /// read exactly from the uses' straight pcurves ([`box_side`]).
    fn grown_pieces(
        &mut self,
        pieces: &Pieces,
        face: FaceId,
        e: EdgeId,
        how: Continuation,
    ) -> Result<Plan, LocalError> {
        let body = self.work.body;
        let band = NEAR * self.work.tol;
        let sides = |f: FaceId| -> Result<(&Surface, Extent2d, SideUses), LocalError> {
            let fv = body.face(f).ok_or_else(|| absent(f.into()))?;
            let dom = match fv.surface() {
                Surface::Nurbs(n) => n.domain(),
                Surface::Procedural(_) => pcurve_box(fv).ok_or(ExtendUnsupported::Surface(f))?,
                _ => return Err(ExtendUnsupported::Surface(f).into()),
            };
            let n = net_view(fv.surface(), dom).ok_or(ExtendUnsupported::Surface(f))?;
            let on = use_sides(fv, &n, dom, band).ok_or(ExtendUnsupported::NotSide(e))?;
            Ok((fv.surface(), dom, on))
        };
        // The face is its surface's whole box: every use runs along a side of it (a pole's
        // use is a point); the grown side is the one the picked edge runs all of.
        let (n, dom, on) = sides(face)?;
        let mut grow = None;
        for &(h, side) in &on {
            if h == e {
                if grow.is_some() {
                    return Err(ExtendUnsupported::NotSide(e).into());
                }
                grow = Some(side);
            }
        }
        let side = grow.ok_or(ExtendUnsupported::NotSide(e))?;
        let beside = match side {
            Boundary::UMin | Boundary::UMax => [Boundary::VMin, Boundary::VMax],
            Boundary::VMin | Boundary::VMax => [Boundary::UMin, Boundary::UMax],
        };
        if beside.iter().any(|b| !on.iter().any(|&(_, s)| s == *b)) {
            return Err(ExtendUnsupported::NotSide(e).into());
        }
        // A side inside the whole box is a seam between two faces.
        if !pieces.on_side(dom, side) {
            return Err(ExtendUnsupported::NotSide(e).into());
        }
        // An offset grows by its base (the pin's `offset_extended`): one face, so the length
        // is measured at the face's own side.
        let is_offset = matches!(&pieces.surface, Surface::Procedural(p)
            if matches!(p.definition(), Definition::Offset(_)));
        let by = if is_offset {
            scx_surface::extend_offset_by_distance(
                &pieces.surface,
                pieces.whole,
                side,
                self.d,
                how.into(),
                self.work.budget,
                self.work.stop,
            )
        } else {
            scx_surface::extend_by_distance_at(
                &pieces.surface,
                pieces.whole,
                dom,
                side,
                self.d,
                how.into(),
            )
        }
        .map_err(|err| grow_error(err, face, e))?;
        if let Some(owed) = by.retried {
            self.owed.push(Owing {
                owed,
                at: Some(Entity::Face(face)),
                basis: Basis::Sampled { owed },
            });
        }
        let far = side_at(by.to, side);
        // Each face on the side and its new piece: the grown surface itself for one face.
        let cut: Vec<Surface> = if pieces.faces.len() == 1 {
            vec![by.extended.surface.clone()]
        } else {
            let Surface::Nurbs(grown) = &by.extended.surface else {
                return Err(ExtendUnsupported::Surface(face).into());
            };
            pieces
                .cut(grown)?
                .into_iter()
                .map(|c| Surface::Nurbs(Arc::new(c)))
                .collect()
        };
        let mut touched: Vec<(FaceId, Surface)> = Vec::new();
        // The old corners of the side, their parameters and where they go.
        let mut corner_uv: BTreeMap<VertexId, Point2> = BTreeMap::new();
        let mut vertices = BTreeMap::new();
        let mut on_sides: Vec<(EdgeId, Boundary)> = Vec::new();
        for (&(f, bx), g) in pieces.faces.iter().zip(cut) {
            if !pieces.on_side(bx, side) {
                continue;
            }
            let (s, sdom, son) = if f == face {
                (n, dom, on.clone())
            } else {
                sides(f)?
            };
            let mut along = son.iter().filter(|&&(_, x)| x == side).map(|&(h, _)| h);
            let (Some(h), None) = (along.next(), along.next()) else {
                return Err(ExtendUnsupported::NotSide(e).into());
            };
            let b = sdom;
            let to = match side {
                Boundary::UMin => Extent2d::from_bounds(far, b.y_min(), b.x_max(), b.y_max()),
                Boundary::UMax => Extent2d::from_bounds(b.x_min(), b.y_min(), far, b.y_max()),
                Boundary::VMin => Extent2d::from_bounds(b.x_min(), far, b.x_max(), b.y_max()),
                Boundary::VMax => Extent2d::from_bounds(b.x_min(), b.y_min(), b.x_max(), far),
            }
            .ok_or(ExtendRefusal::Flips(h))?;
            for v in body.edge(h).ok_or_else(|| absent(h.into()))?.ends() {
                // The side's edge runs all of it: each end at a corner of it, within the
                // pin's ten tolerances.
                let p = body.vertex(v).ok_or_else(|| absent(v.into()))?.point();
                let at = [0, 1]
                    .into_iter()
                    .find(|&i| s.point(box_corner(sdom, side, i)).distance(p) <= band)
                    .ok_or(ExtendUnsupported::NotSide(h))?;
                corner_uv.insert(v, box_corner(sdom, side, at));
                vertices.insert(v, g.point(box_corner(to, side, at)));
            }
            on_sides.extend(son.iter().copied());
            touched.push((f, g));
        }
        // Each edge on the side moved to the new side; each edge at a moved corner along its
        // iso curve across. Their new ends: the moved corners, the other ends where they were.
        let place = |v: VertexId| -> Result<Point3, LocalError> {
            match vertices.get(&v) {
                Some(p) => Ok(*p),
                None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
            }
        };
        let mut new_edges = BTreeMap::new();
        for (f, gs) in &touched {
            // A procedural result's iso curves are its net's: a blend's exactly, an offset's
            // within its certified bound.
            let g = net_view(gs, by.to).ok_or(ExtendUnsupported::Surface(*f))?;
            let fv = body.face(*f).ok_or_else(|| absent((*f).into()))?;
            for u in fv.uses() {
                let h = u.record().edge;
                if new_edges.contains_key(&h) {
                    continue;
                }
                let ends = body.edge(h).ok_or_else(|| absent(h.into()))?.ends();
                let on_side = on_sides.iter().any(|&(x, b)| x == h && b == side);
                if !on_side && !ends.iter().any(|v| vertices.contains_key(v)) {
                    continue;
                }
                let iso = if on_side {
                    match side {
                        Boundary::UMin | Boundary::UMax => g.iso(ParamAxis::U, far),
                        Boundary::VMin | Boundary::VMax => g.iso(ParamAxis::V, far),
                    }
                } else {
                    // The side beside, or the seam, this edge runs along: the one whose
                    // fixed parameter is its moved corner's.
                    let v = ends
                        .iter()
                        .copied()
                        .find(|v| vertices.contains_key(v))
                        .ok_or_else(|| absent(h.into()))?;
                    let fixed = *corner_uv.get(&v).ok_or_else(|| absent(v.into()))?;
                    match side {
                        Boundary::UMin | Boundary::UMax => g.iso(ParamAxis::V, fixed.y),
                        Boundary::VMin | Boundary::VMax => g.iso(ParamAxis::U, fixed.x),
                    }
                }
                .map_err(SurfaceError::Nurbs)?;
                let mut curve = Curve::Nurbs(Arc::new(iso));
                let [a, b] = ends;
                let (pa, pb) = (place(a)?, place(b)?);
                let mut t0 = curve
                    .invert_within(pa, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                let mut t1 = curve
                    .invert_within(pb, None, self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                if t1 < t0 {
                    curve = curve.reversed();
                    (t0, t1) = (-t0, -t1);
                }
                let interval = Extent1d::new(t0, t1)
                    .filter(|_| t1 > t0)
                    .ok_or(ExtendRefusal::Flips(h))?;
                new_edges.insert(h, (curve, interval));
            }
        }
        Ok(Plan {
            vertices,
            added: Vec::new(),
            edges: new_edges,
            faces: touched.iter().map(|(f, _)| *f).collect(),
            surfaces: touched.into_iter().collect(),
            fitted: BTreeSet::new(),
        })
    }

    /// The plane faces beside the grown NURBS face `face` (the pin's `side_extend::
    /// extended_side`): each seam of `edges` at a moved corner has run on, along its straight
    /// iso, to the corner's new place; the plane across it grows until its edge at the old
    /// corner passes through the new one (the pin's `trim_extend` `Move::Through`), that edge
    /// moved parallel in the plane and its far neighbour carried as a picked edge's is. Every
    /// face of the sheet is `face` or such a plane.
    fn legs(&mut self, face: FaceId, edges: &[EdgeId], plan: &mut Plan) -> Result<(), LocalError> {
        let body = self.work.body;
        let mut legs: Vec<FaceId> = Vec::new();
        let mut moved: BTreeMap<EdgeId, Moved> = BTreeMap::new();
        let mut corners: Vec<(EdgeId, VertexId)> = Vec::new();
        for &seam in edges {
            let sv = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
            let others: Vec<FaceId> = sv.fins().map(|x| x.face).filter(|&g| g != face).collect();
            let leg = match others.as_slice() {
                [] => continue,
                [g] => *g,
                _ => return Err(ExtendUnsupported::NotSide(seam).into()),
            };
            let Some(&corner) = sv.ends().iter().find(|v| plan.vertices.contains_key(v)) else {
                return Err(ExtendUnsupported::NotSide(seam).into());
            };
            if !matches!(self.work.surface_of(leg)?, Surface::Plane(_)) || legs.contains(&leg) {
                return Err(ExtendUnsupported::Surface(leg).into());
            }
            legs.push(leg);
            // The leg's edge at the old corner, other than the seam.
            let lf = body.face(leg).ok_or_else(|| absent(leg.into()))?;
            let mut at = None;
            for u in lf.uses() {
                let c = u.edge();
                if c.id() != seam && c.ends().contains(&corner) {
                    if at.is_some() {
                        return Err(ExtendUnsupported::Vertex(corner).into());
                    }
                    at = Some(c.id());
                }
            }
            let le = at.ok_or(ExtendUnsupported::Vertex(corner))?;
            if body.edge(le).ok_or_else(|| absent(le.into()))?.fins().len() != 1 {
                return Err(ExtendUnsupported::Vertex(corner).into());
            }
            let q = *plan
                .vertices
                .get(&corner)
                .ok_or_else(|| absent(corner.into()))?;
            let out = self.outward(le, leg)?;
            let through = (q - out.p).dot(out.o);
            if through <= self.work.tol {
                return Err(ExtendUnsupported::Vertex(corner).into());
            }
            self.through.insert(le, through);
            moved.insert(le, self.wall(le, leg)?);
            corners.push((le, corner));
        }
        if let Some(other) = body
            .faces()
            .map(scx_brep::Face::id)
            .find(|g| *g != face && !legs.contains(g))
        {
            return Err(ExtendUnsupported::Surface(other).into());
        }
        // Each moved leg edge's far end, carried as a picked edge's is; then the edges there.
        let picked: BTreeSet<EdgeId> = moved.keys().copied().collect();
        let mut fresh: BTreeSet<VertexId> = BTreeSet::new();
        for &(le, corner) in &corners {
            let ends = body.edge(le).ok_or_else(|| absent(le.into()))?.ends();
            for v in ends {
                if v == corner || plan.vertices.contains_key(&v) {
                    continue;
                }
                match self.vertex(v, &picked, &moved)? {
                    End::Moves(p) => {
                        plan.vertices.insert(v, p);
                        fresh.insert(v);
                    }
                    End::Adds(a) => plan.added.push(a),
                }
            }
        }
        let mut changed: BTreeSet<EdgeId> = picked.clone();
        for &v in &fresh {
            let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
            changed.extend(vx.edges().map(scx_brep::Edge::id));
        }
        for &h in &changed {
            if plan.edges.contains_key(&h) {
                continue;
            }
            let edge = body.edge(h).ok_or_else(|| absent(h.into()))?;
            let [v0, v1] = edge.ends();
            let place = |v: VertexId| -> Result<Point3, LocalError> {
                if let Some(a) = plan.added.iter().find(|a| a.edge == h && a.at == v) {
                    return Ok(a.to);
                }
                match plan.vertices.get(&v) {
                    Some(p) => Ok(*p),
                    None => Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point()),
                }
            };
            let (p0, p1) = (place(v0)?, place(v1)?);
            let new = moved
                .get(&h)
                .map(|m| &m.curve)
                .or_else(|| self.lines.get(&h))
                .cloned();
            let span = self.span(h, new.as_ref(), p0, p1, v0 == v1)?;
            plan.edges.insert(h, span);
        }
        plan.faces.extend(legs);
        Ok(())
    }
}

/// A surface extension's error, for face `face` grown past its edge `e`.
fn grow_error(err: SurfaceError, face: FaceId, e: EdgeId) -> LocalError {
    match err {
        SurfaceError::SideNotAtFormEnd { .. } => ExtendUnsupported::Continuation(face).into(),
        SurfaceError::BelowLeastStep { .. } => ExtendRefusal::BelowResolution.into(),
        SurfaceError::Across(_) | SurfaceError::AcrossSide(_) | SurfaceError::NotExact { .. } => {
            ExtendUnsupported::NotExact(e).into()
        }
        SurfaceError::NotReached { .. }
        | SurfaceError::WeightVanishes { .. }
        | SurfaceError::OverATurn { .. } => ExtendRefusal::TooFar(e).into(),
        SurfaceError::Nurbs(c) if c.kind() == ErrorKind::Refused => ExtendRefusal::TooFar(e).into(),
        other => LocalError::from(other),
    }
}

/// The corner of box `dom` at the low (`0`) or high (`1`) end of side `side`.
fn box_corner(dom: Extent2d, side: Boundary, end: usize) -> Point2 {
    let (u, v) = (dom.x_interval(), dom.y_interval());
    let pick = |e: Extent1d| if end == 0 { e.min() } else { e.max() };
    match side {
        Boundary::UMin => Point2::new(u.min(), pick(v)),
        Boundary::UMax => Point2::new(u.max(), pick(v)),
        Boundary::VMin => Point2::new(pick(u), v.min()),
        Boundary::VMax => Point2::new(pick(u), v.max()),
    }
}

/// The side of box `dom` of surface `n` that a straight pcurve from `ends[0]` to `ends[1]`
/// runs along within `band` in space (the pin's `grown_side` / `on_edges`, which sample nine
/// points within ten tolerances), and the span of the other parameter it covers, low end
/// first. Decided by an enclosed bound, not samples: the pcurve lies within `δ` in uv of the
/// side over its whole span (it is straight, so its ends' offsets bound it), and the surface
/// moves at most `δ · |S_u|` (or `|S_v|`) across that strip, `|S_u|` enclosed over the strip
/// ([`NurbsSurface::partials_over`]). The nearest side in uv that the bound puts within
/// `band`; `None` for none.
fn box_side(
    n: &NurbsSurface<3>,
    dom: Extent2d,
    ends: [Point2; 2],
    band: f64,
) -> Option<(Boundary, [f64; 2])> {
    let (u, v) = (dom.x_interval(), dom.y_interval());
    let [a, b] = ends;
    let span = |x: f64, y: f64| [x.min(y), x.max(y)];
    let mut best: Option<(f64, Boundary, [f64; 2])> = None;
    for side in Boundary::ALL {
        // The side's fixed parameter, the pcurve's ends there, and the strip's other range.
        let (axis, at, offs, along) = match side {
            Boundary::UMin => (0, u.min(), [a.x, b.x], span(a.y, b.y)),
            Boundary::UMax => (0, u.max(), [a.x, b.x], span(a.y, b.y)),
            Boundary::VMin => (1, v.min(), [a.y, b.y], span(a.x, b.x)),
            Boundary::VMax => (1, v.max(), [a.y, b.y], span(a.x, b.x)),
        };
        let delta = (offs[0] - at).abs().max((offs[1] - at).abs());
        if best.is_some_and(|(d, _, _)| d <= delta) {
            continue;
        }
        if delta > 0.0 {
            let (lo, hi) = (offs[0].min(offs[1]).min(at), offs[0].max(offs[1]).max(at));
            let (across, other) = if axis == 0 { (u, v) } else { (v, u) };
            let strip = Ivl::new(lo.max(across.min()), hi.min(across.max()));
            let wide = Ivl::new(along[0].max(other.min()), along[1].min(other.max()));
            let uv = if axis == 0 {
                [strip, wide]
            } else {
                [wide, strip]
            };
            let Ok(jet) = n.partials_over::<1>(uv, 0, About::Middle) else {
                continue;
            };
            let d = if axis == 0 {
                jet.get(1, 0)
            } else {
                jet.get(0, 1)
            };
            let Some(d) = d else {
                continue;
            };
            let speed = d.iter().map(|c| c.mag() * c.mag()).sum::<f64>().sqrt();
            if speed.is_nan() || delta * speed > band {
                continue;
            }
        }
        best = Some((delta, side, along));
    }
    best.map(|(_, side, along)| (side, along))
}

/// Whether `p` lies on `c` within `tol` (a NURBS curve's foot by a budgeted search).
fn on_curve(
    c: &Curve,
    p: Point3,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    let at = c.invert_within(p, None, budget, stop)?.foot().at;
    Ok(c.point(at).distance(p) <= tol)
}

/// Where a picked edge's end goes.
enum End {
    Moves(Point3),
    Adds(Added),
}

/// Below this sine two axes are taken as parallel.
const SQUARE: f64 = 1.0e-9;

/// Whether `c` is a meridian of the torus (or, with `spine` 0, the sphere) about `fr`'s
/// axis: its plane holds the axis, its centre is `spine` from the axis in the frame's plane
/// and its radius is `tube`, each within `tol`.
fn meridian(fr: &Frame, spine: f64, tube: f64, c: &Circle, tol: f64) -> bool {
    let (o, z) = (fr.origin(), fr.z().as_vec());
    let off = c.frame().origin() - o;
    let h = off.dot(z);
    let ring = (off - z * h).length();
    c.frame().z().as_vec().dot(z).abs() <= SQUARE
        && h.abs() <= tol
        && (ring - spine).abs() <= tol
        && (c.radius().mm() - tube).abs() <= tol
}

/// Why a parallel cannot move as asked.
#[derive(Clone, Copy)]
enum Past {
    /// It would reach the apex, a pole or the axis.
    Centre,
    /// It would turn a whole turn round the tube.
    Wraps,
}

impl Past {
    fn of(self, e: EdgeId) -> LocalError {
        match self {
            Self::Centre => ExtendRefusal::PastCentre(e).into(),
            Self::Wraps => ExtendRefusal::Wraps(e).into(),
        }
    }
}

/// The circle `c` on the cone, sphere or torus `s`, moved `d` along the surface's meridians
/// the way `o` points at its point `p` (a meridian meets every parallel square, and its arc
/// length is the distance on the surface, so the moved circle is the parallel at geodesic
/// distance `d`): its centre, radius and wall. The wall is a plane square to the axis, or
/// for a torus near its top or bottom a coaxial cylinder, which the meridians cross
/// transversally. `None` when `c` is not a parallel of `s` (a torus's meridian, a circle
/// off the cone's or torus's axis): those move by no closed form.
fn parallel(
    s: &Surface,
    c: &Circle,
    p: Point3,
    o: Vec3,
    d: f64,
    tol: f64,
) -> Option<Result<(Point3, f64, Surface), Past>> {
    let centre = c.frame().origin();
    let rho = c.radius().mm();
    let along = |fr: &Frame| -> Option<(Vec3, Point3, f64)> {
        let axis = fr.z().as_vec();
        let off = centre - fr.origin();
        let h = off.dot(axis);
        let square = c.frame().z().as_vec().cross(axis).length() <= SQUARE;
        let on_axis = (off - axis * h).length() <= tol;
        (square && on_axis).then_some((axis, fr.origin(), h))
    };
    let flat = |at: Point3, z: Vec3, x: Vec3| Frame::new(at, z, x).map(Plane::new);
    let x = c.frame().x().as_vec();
    let radial = (p - centre) * (1.0 / rho);
    let out = match s {
        Surface::Cone(k) => {
            let (axis, base, h) = along(k.frame())?;
            let slope = k.slope();
            let speed = (1.0 + slope * slope).sqrt();
            let up = (radial * slope + axis) * (1.0 / speed);
            let dh = if o.dot(up) > 0.0 {
                d / speed
            } else {
                -d / speed
            };
            let r2 = k.radius().mm() + slope * (h + dh);
            if r2 <= tol {
                return Some(Err(Past::Centre));
            }
            let at = base + axis * (h + dh);
            Ok((at, r2, Surface::Plane(flat(at, axis, x)?)))
        }
        Surface::Sphere(sp) => {
            // Every circle on a sphere is a parallel about the line through its centre.
            let (base, big) = (sp.frame().origin(), sp.radius().mm());
            let n = c.frame().z().as_vec();
            let h = (centre - base).dot(n);
            if ((centre - base) - n * h).length() > tol {
                return None;
            }
            let phi = fmath::atan2(rho, h);
            let down = radial * fmath::cos(phi) - n * fmath::sin(phi);
            let phi2 = if o.dot(down) > 0.0 {
                phi + d / big
            } else {
                phi - d / big
            };
            let r2 = big * fmath::sin(phi2);
            if phi2 <= 0.0 || phi2 >= PI || r2 <= tol {
                return Some(Err(Past::Centre));
            }
            let at = base + n * (big * fmath::cos(phi2));
            Ok((at, r2, Surface::Plane(flat(at, n, x)?)))
        }
        Surface::Torus(t) => {
            let (axis, base, h) = along(t.frame())?;
            let (big, small) = (t.major().mm(), t.minor().mm());
            if d / small >= TAU {
                return Some(Err(Past::Wraps));
            }
            let w = fmath::atan2(h, rho - big);
            let round = axis * fmath::cos(w) - radial * fmath::sin(w);
            let w2 = if o.dot(round) > 0.0 {
                w + d / small
            } else {
                w - d / small
            };
            let (sin, cos) = (fmath::sin(w2), fmath::cos(w2));
            let r2 = big + small * cos;
            if r2 <= tol {
                return Some(Err(Past::Centre));
            }
            let at = base + axis * (small * sin);
            let wall = if cos.abs() >= FRAC_1_SQRT_2 {
                Surface::Plane(flat(at, axis, x)?)
            } else {
                let fr = Frame::new(base, axis, x)?;
                Surface::Cylinder(Cylinder::new(fr, Length::from_mm(r2), Sense::Forward).ok()?)
            };
            Ok((at, r2, wall))
        }
        _ => return None,
    };
    Some(out)
}

/// Where an edge added at `v` between the neighbour `n` and the picked edge `e` goes in the
/// face's loops, and its sense: it runs from `v` out to the wall.
fn slot(
    body: &Brep,
    face: FaceId,
    n: EdgeId,
    e: EdgeId,
    v: VertexId,
) -> Result<(usize, usize, Sense), LocalError> {
    let f = body.face(face).ok_or_else(|| absent(face.into()))?;
    for (li, lp) in f.loops().enumerate() {
        let uses: Vec<_> = lp.uses().collect();
        let next = uses.iter().cycle().skip(1);
        for (i, (&a, &b)) in uses.iter().zip(next).enumerate() {
            let (ea, eb) = (a.record().edge, b.record().edge);
            if a.end().id() != v || b.start().id() != v {
                continue;
            }
            if ea == n && eb == e {
                return Ok((li, i + 1, Sense::Forward));
            }
            if ea == e && eb == n {
                return Ok((li, i + 1, Sense::Reversed));
            }
        }
    }
    Err(ExtendUnsupported::Vertex(v).into())
}

/// The draft of the plan, finished.
fn build(
    body: &Brep,
    plan: &Plan,
    cx: &mut Cx<'_>,
) -> Result<(Brep, scx_brep::Changes, Vec<Raise>), LocalError> {
    let mut draft = body.edit();
    for (f, surface) in &plan.surfaces {
        let rec = draft.face_mut(*f).ok_or_else(|| absent((*f).into()))?;
        rec.surface = surface.clone();
    }
    for (v, p) in &plan.vertices {
        let rec = draft.vertex_mut(*v).ok_or_else(|| absent((*v).into()))?;
        rec.point = *p;
        rec.accuracy = None;
    }
    for (e, (curve, interval)) in &plan.edges {
        let geom: &mut EdgeGeom = draft.edge_mut(*e).ok_or_else(|| absent((*e).into()))?;
        geom.shape = EdgeShape::Curve {
            curve: curve.clone(),
            interval: *interval,
        };
        geom.accuracy = None;
    }
    // Added edges, last slot first within a loop so earlier positions hold.
    let mut order: Vec<&Added> = plan.added.iter().collect();
    order.sort_by_key(|a| (a.face, a.slot.0, core::cmp::Reverse(a.slot.1)));
    for a in order {
        let from = body
            .vertex(a.at)
            .ok_or_else(|| absent(a.at.into()))?
            .point();
        let w = draft.add_vertex(VertexRecord::new(a.to))?;
        let line: Curve = Line::through(from, a.to)?.into();
        let unit = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::NoBox)?;
        let g = draft.add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: line,
                interval: unit,
            },
            [a.at, w],
        ))?;
        let geom = draft
            .edge_mut(a.edge)
            .ok_or_else(|| absent(a.edge.into()))?;
        for end in &mut geom.ends {
            if *end == a.at {
                *end = w;
            }
        }
        let (li, at, sense) = a.slot;
        let placed = draft.edit_face(a.face, |rec| {
            rec.loops.get_mut(li).is_some_and(|lp| {
                let fits = at <= lp.uses.len();
                if fits {
                    lp.uses
                        .insert(at, EdgeUse::new(g, sense, UseGeom::Point(Point2::ORIGIN)));
                }
                fits
            })
        });
        if placed != Some(true) {
            return Err(absent(a.face.into()));
        }
    }
    let mut raised = Vec::new();
    for f in &plan.faces {
        if plan.fitted.contains(f) {
            let mut budget = cx.budget();
            let fitted = draft
                .write_pcurves_fitting(*f, cx.doc, cx.settings.proofs, &mut budget, cx.stop)
                .map_err(|e| match cx.stop.check() {
                    Err(_) => LocalError::Stopped,
                    Ok(()) => LocalDefect::Pcurves(e).into(),
                })?;
            raised.extend(fitted.into_iter().filter_map(|u| u.raise));
        } else {
            draft
                .write_pcurves(*f, cx.doc)
                .map_err(LocalDefect::Pcurves)?;
        }
    }
    let (made, changes) = draft
        .finish(cx.doc)
        .map_err(|u| LocalError::from(LocalDefect::Finish(u.cause)))?;
    Ok((made, changes, raised))
}

/// Each plane face's loops, read back from the result in the plane's own coordinates, are a
/// region: no two of their segments cross or touch.
fn check_loops(body: &Brep, faces: &BTreeSet<FaceId>) -> Result<(), LocalError> {
    for &f in faces {
        let face = body.face(f).ok_or_else(|| absent(f.into()))?;
        if !matches!(face.surface(), Surface::Plane(_)) {
            check_uv(body, face)?;
            continue;
        }
        let tol = body.resolution().xsect().mm();
        let mut loops = plane_region_loops(face, tol).ok_or(ExtendUnsupported::Unchecked(f))?;
        if loops.is_empty() {
            continue;
        }
        let outer = loops.remove(0);
        match Region::new(outer, loops, body.resolution()) {
            Ok(_) => {}
            Err(PlanarError::Undecided { .. }) => {
                return Err(ExtendUnsupported::Unchecked(f).into());
            }
            Err(_) => return Err(ExtendRefusal::Crosses(f).into()),
        }
    }
    Ok(())
}

/// A curved face's loops in its uv ([`uv_loops`]: every pcurve straight or a traced cubic, no
/// loop across a seam), checked as a region; any other face is left unchecked here, as
/// before (research 78, `LO8n` as built; traced pcurves since task `CO29b`).
fn check_uv(body: &Brep, face: scx_brep::Face<'_>) -> Result<(), LocalError> {
    let Some(mut loops) = uv_loops(face, body.resolution().zone().mm()) else {
        return Ok(());
    };
    if loops.is_empty() {
        return Ok(());
    }
    let outer = loops.remove(0);
    match Region::new(outer, loops, body.resolution()) {
        Err(
            PlanarError::Crossing { .. }
            | PlanarError::Touching { .. }
            | PlanarError::HoleOutside { .. }
            | PlanarError::HoleInHole { .. },
        ) => Err(ExtendRefusal::Crosses(face.id()).into()),
        _ => Ok(()),
    }
}

/// The curve of the section piece nearest `mid` (the picked edge's middle, for a mate):
/// each piece by its own nearest point over its span, an analytic piece's foot past its span
/// the nearer end's ([`Curve::foot_within`], row `PF1492`), not its curve's run on past the
/// piece; the first of equals. `None` for no pieces.
fn nearest_piece(
    pieces: Vec<scx_ssi::analytic::IntersectionCurve>,
    mid: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Curve>, CurveError> {
    let mut best: Option<(f64, Curve)> = None;
    for piece in pieces {
        let inv = piece
            .curve
            .invert_within(mid, Some(&piece.span), budget, stop)?;
        let dist = piece.curve.foot_within(&piece.span, mid, inv).distance;
        if best.as_ref().is_none_or(|(d, _)| dist < *d) {
            best = Some((dist, piece.curve));
        }
    }
    Ok(best.map(|(_, c)| c))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_ssi::analytic::{Contact, IntersectionCurve};

    use super::*;

    /// Row `PF1492`: the mate takes the section piece nearest the edge's middle by the piece
    /// itself. A line piece far along its line (10 to 20) whose line runs through the middle
    /// is 10 away, farther than a piece 1 away beside it.
    #[test]
    fn the_nearest_piece_is_judged_over_its_span() {
        let piece = |origin: Point3, span: [f64; 2]| {
            IntersectionCurve::new(
                Curve::Line(Line::new(origin, Vec3::X).unwrap()),
                Extent1d::new(span[0], span[1]).unwrap(),
                Contact::Transversal,
            )
        };
        let far = piece(Point3::ORIGIN, [10.0, 20.0]);
        let beside = piece(Point3::new(0.0, 1.0, 0.0), [-1.0, 1.0]);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = nearest_piece(
            vec![far, beside.clone()],
            Point3::ORIGIN,
            &mut budget,
            &stop,
        );
        assert_eq!(got.unwrap(), Some(beside.curve));
    }
}
