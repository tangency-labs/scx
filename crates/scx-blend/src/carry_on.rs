// Written for solidcorex. Apache-2.0.
//! An equal chamfer or a constant round carried on past its edges' ends until it leaves the
//! part (the pin's `blend_running_out` route, tangency-labs/solidcraft#22821 and #12316),
//! for a blend [`crate::blend_with`] refuses at an edge ending on a narrow round or cove the
//! blend is wider than.
//!
//! [`plan`] measures each edge's wedge ([`wedge`]: a straight edge between two planes, no
//! other concave edge at its ends) and lays out the blend's section square to the edge, the
//! prism's extent along the edge's line, and the points the pieces and the made faces are
//! found by. The section is the triangle of the edge's line and the lines the chamfer's
//! distance in along each face, or for a round the region between the edge's line, the two
//! contact lines (the radius over the tangent of half the faces' angle in along each face) and
//! the round's arc, with a strip a tenth of the reach deep behind both faces so that the
//! section does not close in a knife edge where the arc touches each face. Only an edge one of
//! whose ends meets a curved face, along whose own faces the band fits ([`band_fits`]), is planned.
//! Two edges whose lines come within their sections' reaches of each other are planned only
//! where they lie on one line between faces in the same two planes at one size
//! ([`one_prism`]).
//!
//! [`carry_on`] then carries each section along its edge's line as a prism longer than the
//! part each way. On a convex edge the piece of the part's material within the prism that
//! holds the plan's inside point is cut away ([`carried`]); any other piece the prism meets
//! further along the line is kept. On a concave edge the like piece of the air within it is
//! added ([`backed`]), as far as the part, with the faces at the edge's ends carried on, stands
//! behind it: where the part within a slab just behind one of the edge's faces is a uniform
//! prism along that face's normal ([`slab_is_prism`]), that slab moved past the face by its
//! depth ([`slab_fill`]); else each of the edge's faces moved out by the reach, the faces round
//! it extended or trimmed to meet it ([`moved_faces_fill`]).
//!
//! Where the prism's piece reaches another edge on the edge's line that is not picked, past a
//! bore, a rib or a notch, it ends square at its picks' end on that side instead, and that edge
//! stays sharp ([`bound_run`], the pin's #34776, row `PF7422`).
//!
//! Every step that gives nothing (a plan not made, a Boolean, a prism, a move or a piece not
//! found) leaves the blend's own refusal standing; a stop, the budget or a defect of a step
//! ends the route with its own cause. All the geometry is exact: planes, the edge's line, the round's circle
//! and the part's own faces, joined by the Booleans.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_bodyq::{
    PointClass, classify_point_under, classify_witness_under, face_contains, face_straying,
    face_uv, outward_normal, tight_box,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Origin, Origins, RegionId, VertexId,
};
use scx_curve::{Curve, Line, Meeting};
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::units::{Accuracy, coincident};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::blend::{Blend, Section, Side, Size as DefSize, Support};
use scx_surface::{Surface, pcurve_of};

use crate::balance::{on_balance, route_tried};
use crate::insert::{Blended, InsertError, MadeFace, RunOutWhy};
use crate::past_wall::Meets;
use crate::plan::{Character, character};
use crate::pole_fault::unfinished;
use crate::trace::trace_on_rims;
use crate::{BlendAsk, BlendOptions, Chain, Chamfer, Size};

/// The blend a run-out carries on (the pin's `RunOutKind`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Kind {
    /// An equal chamfer: the distance back along both faces.
    Chamfer,
    /// A constant round: its radius.
    Round,
}

/// How a run-out is reached (the pin's `RunOutPlan`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Route {
    /// The pin's own retry after the blend's refusal: each face made owes
    /// [`Owed::PinRetry`] (RD47, PF1234).
    PinRetry,
    /// Chosen from the geometry before the blend is built (the pin's `PastNarrowEnds`,
    /// #29664, #30526): an equal chamfer one of whose edges ends on a flat face narrower than
    /// the chamfer that turns tangentially into a curved wall ([`narrow_into_curve`]). Capped
    NarrowEnd,
    /// Chosen from the geometry before the blend is built (the pin's `PastSwallowedEdges`): picks
    /// whose bands take a strip or a short edge between them whole ([`crate::swallowed`]), their
    /// prisms cut together.
    Swallowed,
    /// Chosen from the geometry before the blend is built: a concave edge in a corner whose side
    /// ends, beside the edge, on a rim that bulges out of it, as where an older round of the part
    /// stops at the corner ([`RunOut::past_bulge`], row `PF12080`). The blend's contact leaves the
    /// side over that rim before the edge's middle, and what ends the blend is the side's outline
    /// carried on ([`backed_by_both`]).
    PastBulge,
}

/// A blend's section square to its edge, in the plan's frame (x along [`RunOut::x`], y along
/// [`RunOut::y`], from the edge's start), counterclockwise (the pin's `RunOutSection`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Cut {
    /// A chamfer's triangle: the edge, then the contact points on the first and second faces.
    Triangle([[f64; 2]; 3]),
    /// A round's section: the arc of `radius` about `centre` from the contact point `t0` on
    /// the first face to `t1` on the second, turning by `sweep` (radians, its sign the arc's
    /// sense), then the lines through the three points of `behind` back to `t0`.
    Round {
        /// The contact point on the first face.
        t0: [f64; 2],
        /// The contact point on the second face.
        t1: [f64; 2],
        /// The arc's centre.
        centre: [f64; 2],
        /// The arc's turn from `t0` to `t1`.
        sweep: f64,
        /// Behind the second face at `t1`, behind both faces at the edge, behind the first
        /// face at `t0`.
        behind: [[f64; 2]; 3],
    },
}

/// One edge's run-out (the pin's `RunOut`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RunOut {
    /// The edge.
    pub(crate) edge: EdgeId,
    /// The section's plane's origin: the edge's start.
    pub(crate) origin: Point3,
    /// Into the first face, square to the edge.
    pub(crate) x: Vec3,
    /// Square to x and the edge, on the second face's side: x × y runs along the edge.
    pub(crate) y: Vec3,
    /// The section.
    pub(crate) section: Cut,
    /// Where the prism starts and ends along x × y from the origin: past the edge's ends by
    /// more than the part's size.
    pub(crate) span: [f64; 2],
    /// A point within the section at the edge's middle, halfway from the edge to the blend's
    /// face: the piece holding it is the blend's.
    pub(crate) inside: Point3,
    /// The middle of the blend's face at the edge's middle: the face the blend makes holds
    /// it.
    pub(crate) face_point: Point3,
    /// Whether the edge is concave: the section is air to add, not material to cut.
    pub(crate) concave: bool,
    /// The edge's faces, first face first.
    pub(crate) faces: [FaceId; 2],
    /// The faces' outward unit normals, first face first.
    pub(crate) normals: [Vec3; 2],
    /// How far the section reaches from the edge along each face.
    pub(crate) reach: f64,
    /// Where the prism ends on each side if it reaches an unpicked edge on the line beyond
    /// ([`bound_run`]).
    pub(crate) stops: [Option<PickEnd>; 2],
    /// For a concave edge, `stops` with the edges of loose solids on the line counted too,
    /// where they differ ([`RunOut::short_of_loose`]).
    loose_stops: Option<[Option<PickEnd>; 2]>,
    /// The pick this prism is for, along x × y from the origin.
    picks: [f64; 2],
    /// Whether an earlier pick's prism can have carried the same section across this edge.
    shared: bool,
    /// The distance the plan's points and lines are read within: a billionth of the part's size.
    tolerance: f64,
    /// Whether every run-out's piece is found in the body as it was, before any is cut: picks that
    /// swallow an edge between them ([`crate::swallowed`]).
    pub(crate) cut_together: bool,
    /// The strip this run-out takes for its two picks ([`crate::swallowed`]).
    pub(crate) strip: Option<Strip>,
    /// Where the definition of a blend that takes no strip for two picks is read.
    pub(crate) definition: Definition,
    /// Where a concave edge's fill ends where either of the parts behind its two faces does, not on one
    /// of them alone ([`backed_by_both`]): which of the two faces, in the order of [`Self::faces`], is cut
    /// at last, the one whose outline bulges.
    both: Option<usize>,
}

/// Where a blend's definition is read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Definition {
    /// Traced along its edge.
    Traced,
    /// Off its edge's line and its contact lines ([`RunOut::blend`]): a chamfer beside a flat it may
    /// be wider than, where a trace's rail runs off the flat ([`crate::swallowed`], row `PF8849`).
    Lines,
}

/// A strip whose two picks are one run-out on the corner of the faces past it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Strip {
    /// The strip.
    pub(crate) face: FaceId,
    /// The smaller round's pick, the radius asked on it and the larger one built.
    pub(crate) smaller: Option<(EdgeId, f64, f64)>,
    /// Where each pick's own line stops the prism, the ends in the run-out's frame.
    pub(crate) stops: [LineStops; 2],
}

/// The stops on one line that a run-out leaves sharp past its picks (the pin's `LineStops`): each
/// stop's range is along this line, its end along the run-out's.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LineStops {
    origin: Point3,
    along: Vec3,
    stops: [Option<PickEnd>; 2],
}

/// The edges past the stops of one line, by their spans on it and their middles, each side with
/// the end it holds the prism to (the pin's `ProtectedLine`).
struct Protected {
    line: LineStops,
    past: [Vec<([f64; 2], Point3)>; 2],
}

/// An end of a run-out at its pick (the pin's `Stop`): the prism ends at `end` where the piece it
/// takes reaches an edge on its line within `range`, one the caller did not pick. Both are along
/// `x × y` from the run-out's origin.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PickEnd {
    pub(crate) end: f64,
    range: [f64; 2],
}

/// A slab of the part behind one of a concave edge's faces, square to that face's outward
/// normal (the pin's `BackingSlab`): the rectangle `rect` in the plane through `origin`
/// spanned by `x` (the edge) and `y`, between `levels` along `x × y` (the face's outward
/// normal), just behind the face. `shift` (the normal times the depth) carries it past the
/// face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Slab {
    /// The edge's start, a thousandth of the reach behind the face.
    pub(crate) origin: Point3,
    /// Along the edge.
    pub(crate) x: Vec3,
    /// Square to the edge and the normal.
    pub(crate) y: Vec3,
    /// The rectangle in `(x, y)`, counterclockwise.
    pub(crate) rect: [[f64; 2]; 4],
    /// The levels along the normal, lower first: twice the reach deep, and 0.
    pub(crate) levels: [f64; 2],
    /// The move past the face.
    pub(crate) shift: Vec3,
}

/// The pin's `straight_wedge::CORNER`: the least sine between the faces' normals for the edge
/// to be a corner a chamfer cuts.
const CORNER: f64 = 1e-6;

/// The pin's `carried_face::SQUARE`: how far from 0 the cosine between the edge and a face's
/// normal may be for the face to hold the edge's line.
const SQUARE: f64 = 1e-9;

/// The pin's `run_out::ONE_PRISM_ANGLE`: the most two unit directions may differ by for
/// [`one_prism`] to take them as one.
pub(crate) const ONE_PRISM_ANGLE: f64 = 1e-9;

/// The pin's `run_out::TANGENT`: the least cosine between the edge's line and another edge
/// leaving its end for [`band_fits`] to take it as going on tangentially (about half a degree).
const TANGENT: f64 = 0.999_96;

/// The pin's `run_out::IN_PLANE`: the greatest sine between a direction and a face's plane for
/// [`narrow_into_curve`] to read the direction in the plane (about a twentieth of a degree).
const IN_PLANE: f64 = 1e-3;

/// A straight edge between two flat faces and the directions into each face square to it
/// (the pin's `StraightWedge`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Wedge {
    pub(crate) edge: EdgeId,
    pub(crate) start: Point3,
    pub(crate) end: Point3,
    pub(crate) along: Vec3,
    pub(crate) into: [Vec3; 2],
    pub(crate) normals: [Vec3; 2],
    pub(crate) faces: [FaceId; 2],
    pub(crate) vertices: [VertexId; 2],
    pub(crate) concave: bool,
}

/// What stops a route with a cause of its own: the budget or the stop.
pub(crate) fn stops(kind: ErrorKind) -> bool {
    matches!(kind, ErrorKind::Exhausted | ErrorKind::Cancelled)
}

/// The run-out kind and the size of each asked edge, in ask order: an equal chamfer on a
/// chord section, or a constant round on a circle section, every ask of one kind, no
/// setbacks asked. `None` otherwise (the pin carries on only its `Blend::Chamfer` and
/// `Blend::Round` without setbacks).
pub(crate) fn asked(asks: &[BlendAsk], opts: &BlendOptions) -> Option<(Kind, Vec<(EdgeId, f64)>)> {
    if !opts.setbacks.is_empty() {
        return None;
    }
    let mut kind = None;
    let mut each = Vec::new();
    for ask in asks {
        let (k, d) = match (&ask.size, ask.section) {
            (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) => (Kind::Chamfer, d.mm()),
            (Size::Radius(r), Section::Circle) => (Kind::Round, r.mm()),
            _ => return None,
        };
        if kind.is_some_and(|x| x != k) {
            return None;
        }
        kind = Some(k);
        each.extend(ask.edges.iter().map(|&e| (e, d)));
    }
    Some((kind?, each))
}

/// The wedge of `e` (the pin's `straight_wedge`), or `None` where the construction does not
/// apply: an edge that is not a straight line between two vertices, a face of it that is not
/// a plane holding the edge's line, or faces that meet (almost) tangentially. Another concave
/// edge at an end, which the pin's wedge also refuses, is [`ends_convex`]'s to read.
pub(crate) fn wedge(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Wedge>, InsertError> {
    let outward = |f, _: &mut Budget| Ok(crate::runout::outward(body, f));
    wedge_read(body, e, size, outward, budget, cx)
}

/// [`wedge`] with the outward normal of a face of the edge read by `outward`, `None` for a face
/// it takes for no plane.
pub(crate) fn wedge_read(
    body: &Brep,
    e: EdgeId,
    size: f64,
    mut outward: impl FnMut(FaceId, &mut Budget) -> Result<Option<Vec3>, InsertError>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Wedge>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some((_, _, [f0, f1])) = straight(body, e, tol) else {
        return Ok(None);
    };
    let Some(concave) = concave_edge(body, e, size, budget, cx)? else {
        return Ok(None);
    };
    let normals = [(f0, outward(f0, budget)?), (f1, outward(f1, budget)?)];
    let of = |f| normals.iter().find(|n| n.0 == f).and_then(|n| n.1);
    Ok(wedge_between(body, e, concave, of, tol))
}

/// `e` where it is a straight line within `tol` between two vertices, its direction and its two
/// faces.
pub(crate) fn straight(
    body: &Brep,
    e: EdgeId,
    tol: f64,
) -> Option<(scx_brep::Edge<'_>, Vec3, [FaceId; 2])> {
    let (edge, along, faces) = between_two(body, e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    crate::flat::line_of(curve, *interval, tol)?;
    Some((edge, along, faces))
}

/// `e` where it runs from one vertex to another between two faces, whatever its curve is in between: the
/// direction from end to end, and the faces.
fn between_two(body: &Brep, e: EdgeId) -> Option<(scx_brep::Edge<'_>, Vec3, [FaceId; 2])> {
    let edge = body.edge(e)?;
    if edge.start().id() == edge.end().id() {
        return None;
    }
    let (_, along) = (edge.end().point() - edge.start().point()).length_and_unit()?;
    let mut fins = edge.fins();
    let faces = [fins.next()?.face, fins.next()?.face];
    let two = fins.next().is_none() && faces[0] != faces[1];
    two.then(|| (edge, Vec3::from(along), faces))
}

/// The wedge of the straight edge `e`, `concave` as said, its faces' outward normals read by
/// `outward`.
pub(crate) fn wedge_between(
    body: &Brep,
    e: EdgeId,
    concave: bool,
    outward: impl Fn(FaceId) -> Option<Vec3>,
    tol: f64,
) -> Option<Wedge> {
    let (edge, along, faces) = straight(body, e, tol)?;
    let ends = [edge.start().point(), edge.end().point()];
    wedge_along(&edge, (ends, along), faces, concave, outward)
}

/// [`wedge`] along the line the edge's curve lies on: its ends are that line's points beside the
/// edge's vertices, which a tolerant vertex leaves up to its tolerance off the line.
pub(crate) fn wedge_on_line(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Wedge>, InsertError> {
    wedge_on_planes(body, e, size, &[], budget, cx)
}

/// [`wedge_on_line`], each face of `with` read as the plane it is proved to be
/// ([`crate::flat::run_on_flats`]). A spline's poles are paid for as they are read, once.
pub(crate) fn wedge_on_planes(
    body: &Brep,
    e: EdgeId,
    size: f64,
    with: &[(FaceId, Surface)],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Wedge>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some((edge, chord, faces)) = between_two(body, e) else {
        return Ok(None);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let line = curve.line_within_paid(*interval, tol, || crate::opening::pay(budget, cx.stop))?;
    let Some((at, dir)) = line else {
        return Ok(None);
    };
    let Some(concave) = concave_edge(body, e, size, budget, cx)? else {
        return Ok(None);
    };
    let along = if dir.dot(chord) < 0.0 { -dir } else { dir };
    let ends = [edge.start(), edge.end()].map(|v| at + along * (v.point() - at).dot(along));
    let outward = |f| match with.iter().find(|(g, _)| *g == f) {
        Some((_, Surface::Plane(p))) => crate::runout::outward_of(body, f, p),
        _ => crate::runout::outward(body, f),
    };
    Ok(wedge_along(&edge, (ends, along), faces, concave, outward))
}

/// The wedge of `edge`, which runs between `ends` along `along`, its faces' outward normals read
/// by `outward`.
fn wedge_along(
    edge: &scx_brep::Edge<'_>,
    ([start, end], along): ([Point3; 2], Vec3),
    faces: [FaceId; 2],
    concave: bool,
    outward: impl Fn(FaceId) -> Option<Vec3>,
) -> Option<Wedge> {
    let (n0, n1) = (outward(faces[0])?, outward(faces[1])?);
    if n0.dot(along).abs() > SQUARE || n1.dot(along).abs() > SQUARE {
        return None;
    }
    let sine = n0.cross(n1).length();
    if sine.is_nan() || sine <= CORNER {
        return None;
    }
    // each face lies, from a convex edge, against the other face's outward normal, and from a
    // concave edge along it
    let into_of = |n: Vec3, other: Vec3| -> Option<Vec3> {
        let (_, across) = n.cross(along).length_and_unit()?;
        let across = Vec3::from(across);
        let lean = across.dot(other);
        if lean.is_nan() || lean.abs() < CORNER {
            return None;
        }
        Some(if (lean < 0.0) == concave {
            -across
        } else {
            across
        })
    };
    Some(Wedge {
        edge: edge.id(),
        start,
        end,
        along,
        into: [into_of(n0, n1)?, into_of(n1, n0)?],
        normals: [n0, n1],
        faces,
        vertices: [edge.start().id(), edge.end().id()],
        concave,
    })
}

/// Whether `e` is concave (the pin's `is_concave_edge`): `Some(true)` concave, `Some(false)`
/// convex or smooth, `None` where its bend is not read.
pub(crate) fn concave_edge(
    body: &Brep,
    e: EdgeId,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    match character(body, e, size, budget, cx.stop) {
        Ok(Character::Sharp(crate::Bend::Concave)) => Ok(Some(true)),
        Ok(_) => Ok(Some(false)),
        Err(cause) if stops(cause.kind()) || cause.kind() == ErrorKind::Defect => {
            Err(InsertError::Plan(cause))
        }
        Err(_) => Ok(None),
    }
}

/// The run-outs of the asked edges `each` (edge and size) of `body` (the pin's
/// `run_out::plan`): `None` where an edge has no [`wedge`], a size is not positive and finite,
/// the faces are too close to flat or folded for the section, no face at an edge's ends is
/// curved or a face of the edge is too narrow for the band ([`band_fits`]), or two edges' lines
/// come within their sections' reaches of each other and they do not carry one prism.
///
/// # Errors
///
/// [`InsertError`] only where the budget runs out or the call is stopped.
pub(crate) fn plan(
    body: &Brep,
    kind: Kind,
    each: &[(EdgeId, f64)],
    route: Route,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<RunOut>>, InsertError> {
    if each.is_empty() {
        return Ok(None);
    }
    let mut wedges = Vec::with_capacity(each.len());
    for &(e, d) in each {
        match wedge(body, e, d, budget, cx)? {
            Some(w) => wedges.push(w),
            None => return Ok(None),
        }
    }
    let mut plans = Vec::with_capacity(each.len());
    let mut narrow = false;
    for (w, &(_, d)) in wedges.iter().zip(each) {
        let Some(p) = one(w, kind, d) else {
            return Ok(None);
        };
        let narrow_here = route == Route::NarrowEnd && narrow_end(body, w, p.reach, budget, cx)?;
        narrow |= narrow_here;
        if !(narrow_here || curved_end(body, w)) || !band_fits(body, w, p.reach, &[], budget, cx)? {
            return Ok(None);
        }
        plans.push(p);
    }
    if route == Route::NarrowEnd && !narrow {
        return Ok(None);
    }
    // the part's size, read only now: its box is the dearest read before the wedges fit
    let Some(bounds) = body.bounding_box() else {
        return Ok(None);
    };
    let size = bounds.size().length();
    if !(size > 0.0 && size.is_finite()) {
        return Ok(None);
    }
    // the pin's tolerance the plan's points are found within: a billionth of the part's size
    let tolerance = (size * 1e-9).max(1e-9);
    // each prism runs on past its edge's ends by the part's size more
    for p in &mut plans {
        p.run_on(size, tolerance);
    }
    for (i, ((a, pa), &(_, da))) in wedges.iter().zip(&plans).zip(each).enumerate() {
        for ((c, pc), &(_, dc)) in wedges.iter().zip(&plans).zip(each).skip(i + 1) {
            let apart = Apart::edges([a, c]);
            if apart.least <= pa.reach + pc.reach + tolerance
                && !one_prism([a, c], [da, dc], apart, tolerance)
            {
                return Ok(None);
            }
        }
    }
    // the bends of the edges at each end, the dearest reads, last
    for (w, &(_, d)) in wedges.iter().zip(each) {
        if !ends_convex(body, w, d, budget, cx)? {
            return Ok(None);
        }
    }
    for (p, w) in plans.iter_mut().zip(&wedges) {
        bound_run(body, &wedges, w, p);
    }
    Ok(Some(plans))
}

/// The run-outs of [`Route::PastBulge`]: every asked edge concave with a [`wedge_on_line`], an outline at each
/// of its ends ([`ends_outlined`]), one at least past a bulging rim of a face of its own
/// ([`RunOut::past_bulge`]) and the band of every other on its faces ([`band_fits`]), no two within
/// reach of each other. `None` for any other asks.
///
/// # Errors
///
/// [`InsertError`] only where the budget runs out or the call is stopped.
fn plan_past_bulge(
    body: &Brep,
    kind: Kind,
    each: &[(EdgeId, f64)],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<RunOut>>, InsertError> {
    let mut wedges = Vec::with_capacity(each.len());
    let mut plans = Vec::with_capacity(each.len());
    let mut found = false;
    for &(e, d) in each {
        // along the line it lies on: a tab a hair past the round's end shares a vertex with it, and
        // the edge's own ends then lean by more than square faces may
        let Some(w) = wedge_on_line(body, e, d, budget, cx)?.filter(|w| w.concave) else {
            return Ok(None);
        };
        let Some(p) = one(&w, kind, d) else {
            return Ok(None);
        };
        let past = p.past_bulge(body, budget, cx)?;
        if past.is_none() && !band_fits(body, &w, p.reach, &[], budget, cx)? {
            return Ok(None);
        }
        found |= past.is_some();
        wedges.push(w);
        plans.push(RunOut {
            definition: Definition::Lines,
            both: Some(past.unwrap_or(0)),
            ..p
        });
    }
    if !found {
        return Ok(None);
    }
    // the boxes not read yet are paid for first
    body.read_boxes_by(|n| {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        let n = u64::try_from(n).unwrap_or(u64::MAX);
        budget.charge(n).map_err(InsertError::Exhausted)
    })?;
    let Some(bounds) = body.bounding_box() else {
        return Ok(None);
    };
    let size = bounds.size().length();
    if !(size > 0.0 && size.is_finite()) {
        return Ok(None);
    }
    let tolerance = (size * 1e-9).max(1e-9);
    for p in &mut plans {
        p.run_on(size, tolerance);
    }
    for (i, (a, pa)) in wedges.iter().zip(&plans).enumerate() {
        for (c, pc) in wedges.iter().zip(&plans).skip(i + 1) {
            crate::opening::pay(budget, cx.stop)?;
            if Apart::edges([a, c]).least <= pa.reach + pc.reach + tolerance {
                return Ok(None);
            }
        }
    }
    for (w, &(_, d)) in wedges.iter().zip(each) {
        if !ends_outlined(body, w, d, budget, cx)? {
            return Ok(None);
        }
    }
    for (p, w) in plans.iter_mut().zip(&wedges) {
        bound_run(body, &wedges, w, p);
    }
    Ok(Some(plans))
}

/// Whether an outline of one of `w`'s two faces ends the edge at each end, so that the fill behind
/// both ([`backed_by_both`]) ends there too: every other edge at the end convex or smooth
/// ([`ends_convex`]), or one of them concave, beside one of the two faces, and a convex one beside the
/// other, as where a tab's underside stands against the side its front stands against. Two concave
/// ones are a floor's: both parts go on through it, and nothing here says where the fill ends.
fn ends_outlined(
    body: &Brep,
    w: &Wedge,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for v in w.vertices {
        let Some(vertex) = body.vertex(v) else {
            return Ok(false);
        };
        // beside each of the two faces, whether a concave edge is at the end, and a convex or smooth one
        let (mut concave, mut ended) = ([false; 2], [false; 2]);
        for other in vertex.edges() {
            crate::opening::pay(budget, cx.stop)?;
            if other.id() == w.edge {
                continue;
            }
            let on = w.faces.map(|f| other.fins().any(|u| u.face == f));
            let Some(bends_in) = concave_edge(body, other.id(), size, budget, cx)? else {
                return Ok(false);
            };
            // a concave edge of neither face is none of the outlines'
            if bends_in && on == [false; 2] {
                return Ok(false);
            }
            for (i, on) in on.into_iter().enumerate() {
                let told = if bends_in { &mut concave } else { &mut ended };
                if let Some(t) = told.get_mut(i) {
                    *t |= on;
                }
            }
        }
        if concave == [true; 2] || (concave[0] && !ended[1]) || (concave[1] && !ended[0]) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether every other edge at `w`'s ends is convex or smooth (the pin's `straight_wedge`
/// refuses another concave edge there), its bend read at the size `size`.
pub(crate) fn ends_convex(
    body: &Brep,
    w: &Wedge,
    size: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for v in w.vertices {
        let Some(vertex) = body.vertex(v) else {
            return Ok(false);
        };
        for other in vertex.edges() {
            if other.id() != w.edge
                && concave_edge(body, other.id(), size, budget, cx)? != Some(false)
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether two wedges blended `d` carry one prism (the pin's `one_prism`): their edges lie on
/// one line (`apart` the edges' distance, all of it), between faces in the same two planes, at
/// one size.
pub(crate) fn one_prism([a, c]: [&Wedge; 2], d: [f64; 2], apart: Apart, tolerance: f64) -> bool {
    let same = |u: Vec3, v: Vec3| (u - v).length() <= ONE_PRISM_ANGLE;
    let [m, n] = [a.normals, c.normals];
    apart.most <= tolerance
        && parallel(a.along, c.along)
        && a.concave == c.concave
        && (d[0] - d[1]).abs() <= tolerance
        && ((same(m[0], n[0]) && same(m[1], n[1])) || (same(m[0], n[1]) && same(m[1], n[0])))
}

/// [`plan`] for one wedge `w` (the pin's `run_out::one`), `d` the distance or radius: its
/// span past the edge's ends by the edge's length and the reach, which [`plan`] runs on by
/// the part's size.
pub(crate) fn one(w: &Wedge, kind: Kind, d: f64) -> Option<RunOut> {
    laid(w, kind, [d; 2])
}

/// [`one`] for a chamfer set back `d` along the wedge's faces, each its own.
pub(crate) fn one_apart(w: &Wedge, d: [f64; 2]) -> Option<RunOut> {
    laid(w, Kind::Chamfer, d)
}

fn laid(w: &Wedge, kind: Kind, sizes: [f64; 2]) -> Option<RunOut> {
    if !sizes.iter().all(|d| *d > 0.0 && d.is_finite()) {
        return None;
    }
    // the frame: x into one face, y square to it on the other face's side, x × y along the
    // edge, so that the section runs counterclockwise in it
    let ([i0, i1], [f0, f1], [n0, n1], [d, e]) = if w.along.dot(w.into[0].cross(w.into[1])) < 0.0 {
        (
            [w.into[1], w.into[0]],
            [w.faces[1], w.faces[0]],
            [w.normals[1], w.normals[0]],
            [sizes[1], sizes[0]],
        )
    } else {
        (w.into, w.faces, w.normals, sizes)
    };
    let y = w.along.cross(i0);
    let (c, s) = (i1.dot(i0), i1.dot(y));
    let (_, bisector) = (i0 + i1).length_and_unit()?;
    let bisector = Vec3::from(bisector);
    let (section, face_at, reach) = match kind {
        Kind::Chamfer => {
            let section = Cut::Triangle([[0.0, 0.0], [d, 0.0], [e * c, e * s]]);
            // where the chamfer's line between the contact points crosses the bisector: at its
            // middle for one size
            (
                section,
                ((i0 + i1) * (d * (e / (d + e)))).length(),
                d.max(e),
            )
        }
        Kind::Round => {
            let half = 0.5 * scx_num::fmath::acos(c.clamp(-1.0, 1.0));
            let (sin_h, tan_h) = (scx_num::fmath::sin(half), scx_num::fmath::tan(half));
            // the pin's floor on the half angle's sine and tangent
            if !(sin_h > 1e-9 && tan_h > 1e-9) {
                return None;
            }
            let t = d / tan_h;
            let centre_at = d / sin_h;
            let centre = [centre_at * bisector.dot(i0), centre_at * bisector.dot(y)];
            let (t0, t1) = ([t, 0.0], [t * c, t * s]);
            let angle = |p: [f64; 2]| scx_num::fmath::atan2(p[1] - centre[1], p[0] - centre[0]);
            // the arc between the contact points that faces the edge: the shorter one
            let mut sweep = angle(t1) - angle(t0);
            if sweep > core::f64::consts::PI {
                sweep -= core::f64::consts::TAU;
            } else if sweep < -core::f64::consts::PI {
                sweep += core::f64::consts::TAU;
            }
            // the strip behind the faces, a tenth of the contact distance deep (the pin's)
            let h = t * 0.1;
            let (m0, m1) = ([0.0, -h], [-s * h, c * h]);
            let behind = [
                [t1[0] + m1[0], t1[1] + m1[1]],
                [m0[0] + m1[0], m0[1] + m1[1]],
                [t0[0] + m0[0], t0[1] + m0[1]],
            ];
            (
                Cut::Round {
                    t0,
                    t1,
                    centre,
                    sweep,
                    behind,
                },
                centre_at - d,
                t,
            )
        }
    };
    if !(reach.is_finite() && face_at.is_finite() && face_at > 0.0) {
        return None;
    }
    let length = (w.end - w.start).length();
    let past = length + reach;
    let mid = w.start + (w.end - w.start) * 0.5;
    Some(RunOut {
        edge: w.edge,
        origin: w.start,
        x: i0,
        y,
        section,
        span: [-past, length + past],
        inside: mid + bisector * (face_at / 2.0),
        face_point: mid + bisector * face_at,
        concave: w.concave,
        faces: [f0, f1],
        normals: [n0, n1],
        reach,
        stops: [None; 2],
        loose_stops: None,
        picks: [0.0, length],
        shared: false,
        tolerance: 0.0,
        cut_together: false,
        strip: None,
        definition: Definition::Traced,
        both: None,
    })
}

/// The span along unit `along` from `origin` of the edge `e` where it lies on that line whole,
/// within `tol` ([`crate::flat::line_of`]; the pin's `line_span`); `None` for any other edge.
fn span_on(body: &Brep, e: EdgeId, origin: Point3, along: Vec3, tol: f64) -> Option<[f64; 2]> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let (u, v) = (edge.start().point() - origin, edge.end().point() - origin);
    if !(u.cross(along).length() <= tol && v.cross(along).length() <= tol) {
        return None;
    }
    crate::flat::line_of(curve, *interval, tol)?;
    let (a, z) = (u.dot(along), v.dot(along));
    (a != z).then(|| [a.min(z), a.max(z)])
}

/// The one solid the edge `e` bounds; `None` where it bounds none or several (the pin's
/// `material`).
fn material(body: &Brep, e: EdgeId) -> Option<RegionId> {
    let mut solid = None;
    for f in body.edge(e)?.fins().filter_map(|f| body.face(f.face)) {
        for side in [FaceSide::Front, FaceSide::Back] {
            let region = f.shell(side).region();
            if region.is_solid() {
                if solid.is_some_and(|s| s != region.id()) {
                    return None;
                }
                solid = Some(region.id());
            }
        }
    }
    solid
}

/// The nearest unpicked edge on a run-out's line on either side of its pick (the pin's
/// `RunEnds`).
#[derive(Clone, Copy)]
struct Beside {
    before: f64,
    after: f64,
    stops: [Option<PickEnd>; 2],
}

impl Beside {
    /// The unpicked edge over `[a, z]` counted, for the pick over `[0, length]` of `p`.
    fn keep(&mut self, p: &RunOut, length: f64, [a, z]: [f64; 2]) {
        // an unpicked edge can begin before the pick ends (a corner carried on virtually): a
        // prism stopped there no longer covers its pick and is not built
        let overlaps = z > p.tolerance && a < length - p.tolerance;
        if z <= p.tolerance && z > self.before {
            self.before = z;
            self.stops[0] = Some(PickEnd {
                end: 0.0,
                range: [p.span[0], z],
            });
        } else if (overlaps || a >= length - p.tolerance) && a < self.after {
            self.after = a;
            self.stops[1] = Some(PickEnd {
                end: if overlaps { a } else { length },
                range: [a, p.span[1]],
            });
        }
    }

    /// The prism carried on over the pick `[a, z]` where it lies between those edges; whether it
    /// does.
    fn include(&mut self, [a, z]: [f64; 2]) -> bool {
        let mid = 0.5 * (a + z);
        if !(self.before < mid && mid < self.after) {
            return false;
        }
        if let Some(stop) = &mut self.stops[0] {
            stop.end = stop.end.min(a);
        }
        if let Some(stop) = &mut self.stops[1] {
            stop.end = stop.end.max(z);
        }
        true
    }
}

/// Where the run-out `p` of `w` ends with its picks (the pin's `bound_run`, #34776): a bore or a
/// rib can split one straight edge into several, and the prism that runs on past the picked one
/// rounds the others too. The first unpicked edge on the line on either side is found, then every
/// pick between them, which carries the same section ([`one_prism`]) in any order. An edge of
/// another solid does not stop it; a fill keeps the shorter ends too, for where it would weld
/// that solid on.
pub(crate) fn bound_run(body: &Brep, wedges: &[Wedge], w: &Wedge, p: &mut RunOut) {
    let length = (w.end - w.start).length();
    let along = p.x.cross(p.y);
    let own = material(body, w.edge);
    let apart = |e| matches!((own, material(body, e)), (Some(l), Some(r)) if l != r);
    let on_line = |e| span_on(body, e, p.origin, along, p.tolerance);
    let mut ends = Beside {
        before: p.span[0],
        after: p.span[1],
        stops: [None; 2],
    };
    let mut short = p.concave.then_some(ends);
    // perf: PF7422: a run-out reads each edge of the part once, its two ends against the line;
    // only one lying on it is read further
    for e in body.edges().map(scx_brep::Edge::id) {
        if e == w.edge {
            continue;
        }
        let Some(span) = on_line(e) else {
            continue;
        };
        if !apart(e) {
            if wedges.iter().any(|q| q.edge == e) {
                continue;
            }
            ends.keep(p, length, span);
        }
        if let Some(short) = &mut short {
            short.keep(p, length, span);
        }
    }
    let mut earlier = true;
    let mut shared = false;
    for q in wedges {
        if q.edge == w.edge {
            earlier = false;
            continue;
        }
        let Some(span) = on_line(q.edge).filter(|_| !apart(q.edge)) else {
            continue;
        };
        shared |= ends.include(span) && earlier;
        if let Some(short) = &mut short {
            short.include(span);
        }
    }
    p.shared = shared;
    p.stops = ends.stops;
    p.loose_stops = short.map(|s| s.stops).filter(|s| *s != p.stops);
}

impl RunOut {
    /// The prism carried on past its edge's ends by the part's `size` more, its points read within
    /// `tolerance`.
    pub(crate) fn run_on(&mut self, size: f64, tolerance: f64) {
        self.span = [self.span[0] - size, self.span[1] + size];
        self.tolerance = tolerance;
    }

    /// The round's centre in its edge's start's plane, and its radius; `None` for a chamfer.
    pub(crate) fn ball(&self) -> Option<(Point3, f64)> {
        let Cut::Round { t0, centre, .. } = self.section else {
            return None;
        };
        let to = [t0[0] - centre[0], t0[1] - centre[1]];
        Some((self.at(centre), scx_num::fmath::hypot(to[0], to[1])))
    }

    fn at(&self, p: [f64; 2]) -> Point3 {
        self.origin + self.x * p[0] + self.y * p[1]
    }

    /// The blend's contact points on its first and second faces.
    fn feet(&self) -> [Point3; 2] {
        match self.section {
            Cut::Triangle([_, a, b]) => [self.at(a), self.at(b)],
            Cut::Round { t0, t1, .. } => [self.at(t0), self.at(t1)],
        }
    }

    /// The blend's contact point on `face`.
    pub(crate) fn foot(&self, face: FaceId) -> Option<Point3> {
        let mut on = self.faces.iter().zip(self.feet());
        on.find(|(f, _)| **f == face).map(|(_, p)| p)
    }

    /// The definition of the blend on its own two faces' planes, along the line where they meet,
    /// over the picks: across a strip, the faces past it, where the trace of either pick would
    /// roll on the strip.
    pub(crate) fn blend(&self, body: &Brep, cx: &Cx<'_>) -> Option<Blend> {
        let along = self.x.cross(self.y);
        let line = |p: Point3| {
            Line::through(p + along * self.picks[0], p + along * self.picks[1])
                .ok()
                .map(Curve::Line)
        };
        let over = Extent1d::new(0.0, 1.0)?;
        let mut supports = Vec::with_capacity(2);
        for (f, foot) in self.faces.into_iter().zip(self.feet()) {
            let face = body.face(f)?;
            let surface = face.surface().clone();
            let rail = pcurve_of(&line(foot)?, &surface, over, cx.doc.resolution()).ok()?;
            // the ball lies in the material: on the front where the front is solid
            let side = if face.shell(FaceSide::Front).region().is_solid() {
                Side::Front
            } else {
                Side::Back
            };
            supports.push(Support::new(Arc::new(surface), side, rail));
        }
        let (size, section) = if let Some((_, r)) = self.ball() {
            (DefSize::Constant(Length::from_mm(r)), Section::Circle)
        } else {
            // how far the point whose feet are the rails stands off each face
            let set = self.feet().map(|p| (p - self.origin).length());
            let [m, n] = self.normals;
            let (q, s) = (m.dot(n), m.cross(n).length());
            let off = [(set[1] + set[0] * q) / s, (set[0] + set[1] * q) / s];
            (DefSize::Offsets(off.map(Length::from_mm)), Section::Chord)
        };
        let supports: [Support; 2] = supports.try_into().ok()?;
        Blend::new(supports, line(self.origin)?, size, section).ok()
    }

    /// The stops on the prism's own line.
    pub(crate) fn line_stops(&self) -> LineStops {
        LineStops {
            origin: self.origin,
            along: self.x.cross(self.y),
            stops: self.stops,
        }
    }

    /// Every line with a stop: the prism's own, then a strip's two.
    fn lines(&self) -> impl Iterator<Item = LineStops> {
        core::iter::once(self.line_stops())
            .chain(self.strip.into_iter().flat_map(|s| s.stops))
            .filter(|l| l.stops.iter().any(Option::is_some))
    }

    /// Whether an unpicked edge lies on one of the prism's lines.
    pub(crate) fn has_stops(&self) -> bool {
        self.lines().next().is_some()
    }

    /// The stops of a strip's two picks (`edges`, planned alone as `runs`) put in this run-out's
    /// frame, which carries both (the pin's `limit_to_strip`): the picks need not run one way, and
    /// an unpicked span past the longer pick stops the prism at that pick's end, whichever line it
    /// is on.
    pub(crate) fn limit_to_strip(&mut self, edges: [&Wedge; 2], runs: [&Self; 2]) {
        let (origin, along, tolerance) = (self.origin, self.x.cross(self.y), self.tolerance);
        let at = |p: Point3| (p - origin).dot(along);
        let [mut from, mut to] = self.picks;
        for t in edges.iter().flat_map(|w| [at(w.start), at(w.end)]) {
            (from, to) = (from.min(t), to.max(t));
        }
        let limited = |mut line: LineStops| {
            let place = |t: f64| at(line.origin) + line.along.dot(along) * t;
            // each stop's end, and the near end of the span it is for
            let [before, after] = line.stops;
            let mut ends = [
                before.map(|s| (s, place(s.end), place(s.range[1]))),
                after.map(|s| (s, place(s.end), place(s.range[0]))),
            ];
            if line.along.dot(along) < 0.0 {
                ends.reverse();
            }
            let [before, after] = ends;
            line.stops = [
                before.map(|(s, end, near)| PickEnd {
                    end: if near <= from + tolerance { from } else { end },
                    ..s
                }),
                after.map(|(s, end, near)| PickEnd {
                    end: if near >= to - tolerance { to } else { end },
                    ..s
                }),
            ];
            line
        };
        self.stops = limited(self.line_stops()).stops;
        self.shared = runs.iter().any(|r| r.shared);
        if let Some(strip) = &mut self.strip {
            strip.stops = runs.map(|r| limited(r.line_stops()));
        }
        self.picks = [from, to];
    }

    /// Whether the prism over `[from, to]` takes the whole pick (the pin's `covers_picks`).
    fn covers_pick(&self, [from, to]: [f64; 2]) -> bool {
        from <= self.picks[0] + self.tolerance && to >= self.picks[1] - self.tolerance
    }

    /// The same run-out with the edges of loose solids on its line as stops too, for a fill
    /// that would weld such a solid on (the pin's `short_of_loose`); `None` where they change
    /// nothing.
    fn short_of_loose(&self) -> Option<Self> {
        self.loose_stops.map(|stops| Self {
            stops,
            loose_stops: None,
            shared: false,
            ..*self
        })
    }

    /// The edges of `body` past the stops of each line (the pin's `limits`). A strip's two lines
    /// are read as its own picks' runs lie, so a side of `past` is the side of the stop there.
    fn protected(&self, body: &Brep) -> Vec<Protected> {
        self.lines()
            .map(|line| {
                let past = line.stops.map(|stop| {
                    let Some(PickEnd { range: [u, v], .. }) = stop else {
                        return Vec::new();
                    };
                    body.edges()
                        .filter_map(|e| {
                            let span =
                                span_on(body, e.id(), line.origin, line.along, self.tolerance)?;
                            let mid = line.origin + line.along * (0.5 * (span[0] + span[1]));
                            (span[0] >= u && span[1] <= v).then_some((span, mid))
                        })
                        .collect()
                });
                Protected { line, past }
            })
            .collect()
    }

    /// Where the prism ends: on each side at its picks' end where `piece`, what the whole prism
    /// takes, reaches one of `past`, else where it ran to (the pin's `extent_for`); over several
    /// lines the nearer end. An opening that parts the material parts the piece too, and what lies
    /// past it is not reached.
    fn extent(
        &self,
        piece: &Brep,
        past: &[Protected],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<[f64; 2]>, InsertError> {
        let [mut from, mut to] = self.span;
        for on in past {
            for (side, (stop, edges)) in on.line.stops.iter().zip(&on.past).enumerate() {
                let Some(stop) = stop else { continue };
                for &(_, probe) in edges {
                    cx.rest_on_nets(piece);
                    let proofs = cx.settings.proofs;
                    match classify_witness_under(piece, probe, proofs, budget, cx.stop) {
                        Ok(PointClass::In(r))
                            if !piece.region(r).is_some_and(scx_brep::Region::is_solid) => {}
                        Ok(_) if side == 0 => {
                            from = from.max(stop.end);
                            break;
                        }
                        Ok(_) => {
                            to = to.min(stop.end);
                            break;
                        }
                        Err(e) => {
                            failed(e, self.edge, cx)?;
                            return Ok(None);
                        }
                    }
                }
            }
        }
        Ok(Some([from, to]))
    }

    /// Whether `out` still holds each edge of `past` whole on its line (the pin's
    /// `preserves_stops`), which `before` held at least as much of: a neighbour's blend can have
    /// taken its end already.
    fn preserves(&self, before: &Brep, out: &Brep, past: &[Protected]) -> bool {
        past.iter().all(|p| self.preserves_on(before, out, p))
    }

    fn preserves_on(
        &self,
        before: &Brep,
        out: &Brep,
        Protected { line, past }: &Protected,
    ) -> bool {
        let spans = |b: &Brep| {
            let mut spans: Vec<[f64; 2]> = b
                .edges()
                .filter_map(|e| span_on(b, e.id(), line.origin, line.along, self.tolerance))
                .collect();
            spans.sort_unstable_by(|a, b| a[0].total_cmp(&b[0]));
            spans
        };
        let left = spans(out);
        let covered = |u: f64, v: f64| {
            let mut through = u;
            for &[a, z] in &left {
                if a > through {
                    break;
                }
                through = through.max(z);
            }
            through >= v
        };
        let had = spans(before);
        past.iter().flatten().all(|&([u, v], _)| {
            had.iter().all(|&[a, z]| {
                if z <= u || a >= v {
                    return true;
                }
                // a piece wholly within an end's tolerance is kept whole too
                let (lo, hi) = (a.max(u + self.tolerance), z.min(v - self.tolerance));
                if lo < hi {
                    covered(lo, hi)
                } else {
                    covered(a.max(u), z.min(v))
                }
            })
        })
    }
}

/// Whether a face at one of `w`'s ends that is not one of its two faces is curved (the pin's
/// `run_out::ends_curved` without its narrow ends).
fn curved_end(body: &Brep, w: &Wedge) -> bool {
    end_faces(body, w)
        .iter()
        .any(|&(f, _)| body.face(f).is_some_and(|f| !is_plane(f.surface())))
}

fn is_plane(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_))
}

/// The faces at `w`'s ends other than its own two, each with the end's point.
fn end_faces(body: &Brep, w: &Wedge) -> Vec<(FaceId, Point3)> {
    let mut out: Vec<(FaceId, Point3)> = Vec::new();
    for (v, at) in w.vertices.into_iter().zip([w.start, w.end]) {
        let faces = body.vertex(v).into_iter().flat_map(|v| {
            v.edges()
                .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
        });
        for f in faces {
            if !w.faces.contains(&f) && !out.contains(&(f, at)) {
                out.push((f, at));
            }
        }
    }
    out
}

/// Whether a flat face at an end of `w` is narrower than its band of `reach` and turns
/// tangentially into a curved wall (the pin's `run_out::narrow_end`).
fn narrow_end(
    body: &Brep,
    w: &Wedge,
    reach: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for (f, at) in end_faces(body, w) {
        if narrow_into_curve(body, w, f, at, reach, budget, cx)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the flat face `f` at the end `at` of `w` is narrower than the blend's band and turns
/// tangentially into a curved face (the pin's `run_out::narrow_end_into_curve`): a contact
/// point, `reach` in from `at` along one of the edge's faces, lies in `f`'s plane (within
/// [`IN_PLANE`], an end drawn square to its sides only to a sketch's precision) but off `f`,
/// and a curved face sharing an edge with `f` continues it there, their outward normals within
/// [`TANGENT`] at the edge's middle: a tab's side running on into the wall it stands out of,
/// not a sharp crease into a boss over it (#30526). A face as wide as the band holds the
/// contact point on its edge and is the blend's own. A point or a normal that is not read is
/// no narrow end.
fn narrow_into_curve(
    body: &Brep,
    w: &Wedge,
    f: FaceId,
    at: Point3,
    reach: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(face) = body.face(f).filter(|f| is_plane(f.surface())) else {
        return Ok(false);
    };
    // the walls first: a read of the topology and the faces' kinds, which settles most ends
    let mut walls: Vec<(FaceId, Point3)> = Vec::new();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for g in e.fins().map(|x| x.face).filter(|&g| g != f) {
            if body.face(g).is_some_and(|g| !is_plane(g.surface())) {
                walls.push((g, curve.point(interval.mid())));
            }
        }
    }
    if walls.is_empty() {
        return Ok(false);
    }
    let Some(n) = crate::runout::outward(body, f) else {
        return Ok(false);
    };
    let mut narrow = false;
    for into in w.into {
        let off = into.dot(n);
        if off.abs() > IN_PLANE {
            continue;
        }
        let p = at + (into - n * off) * reach;
        match face_contains(body, f, p, budget, cx.stop) {
            Ok(on) => narrow |= !on,
            Err(e) => {
                failed(e, w.edge, cx)?;
                return Ok(false);
            }
        }
    }
    if !narrow {
        return Ok(false);
    }
    for (g, mid) in walls {
        let uv = match face_uv(body, g, mid, budget, cx.stop) {
            Ok(foot) => foot.uv,
            Err(e) => {
                failed(e, w.edge, cx)?;
                continue;
            }
        };
        match outward_normal(body, g, uv) {
            Ok(Some(m)) if m.dot(n) >= TANGENT => return Ok(true),
            Ok(_) => {}
            Err(e) => failed(e, w.edge, cx)?,
        }
    }
    Ok(false)
}

/// Whether the band lies on `w`'s own faces (the pin's `run_out::band_on_its_faces`): no other
/// edge goes on from it tangentially, and each of its faces holds the band's contact line,
/// `reach` in from the edge, along the edge from `reach` past its start to `reach` before its
/// end (from its middle on an edge shorter than twice that): exactly ([`band_inside`]). A face of
/// `skip`, one its neighbours' blends take with it, need not hold its line.
pub(crate) fn band_fits(
    body: &Brep,
    w: &Wedge,
    reach: f64,
    skip: &[FaceId],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    // an edge another edge goes on from tangentially (an earlier round's section running out
    // along a face of it) is not one a narrow round or cove cuts across
    for (v, on) in w.vertices.into_iter().zip([-w.along, w.along]) {
        let Some(vertex) = body.vertex(v) else {
            return Ok(false);
        };
        for other in vertex.edges() {
            if other.id() == w.edge {
                continue;
            }
            if crate::runout::leaving(body, other.id(), v).is_some_and(|out| out.dot(on) >= TANGENT)
            {
                return Ok(false);
            }
        }
    }
    let length = (w.end - w.start).length();
    let inset = reach.min(length * 0.5);
    for (&face, &into) in w.faces.iter().zip(&w.into) {
        if skip.contains(&face) {
            continue;
        }
        let a = w.start + w.along * inset + into * reach;
        let b = w.start + w.along * (length - inset) + into * reach;
        if !band_inside(body, w.edge, face, [a, b], into, budget, cx)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the segment from `a` to `b`, in the plane of face `face`, lies on the face: its
/// middle is on the face ([`face_contains`]) and no edge of the face comes within coincidence
/// of it between its ends ([`Curve::meetings`], proved). A segment whose inside meets no edge
/// cannot leave the face, so the answer is exact, as the pin's (`run_out::holds_contact_line`,
/// #25123: the whole line, no samples, at pin 303f928276). Where the meetings are not proved
/// (an edge crossing it at a small angle) or an edge crosses or touches its inside, it is no:
/// the refusal then stands. One exception, the pin's: an edge the segment runs along whose
/// face lies on the side the blended edge is (`into` points from that edge into the face) is
/// the face's far boundary, and a band as wide as its face fits (the pin tests the line its
/// tolerance nearer the edge; here the side the face lies on is read off the edge's use, so
/// no distance is chosen). A segment of no length is its point. `edge` is the blended edge.
pub(crate) fn band_inside(
    body: &Brep,
    edge: EdgeId,
    face: FaceId,
    [a, b]: [Point3; 2],
    into: Vec3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mid = a + (b - a) * 0.5;
    match face_contains(body, face, mid, budget, cx.stop) {
        Ok(true) => {}
        Ok(false) => return Ok(false),
        Err(e) => {
            failed(e, edge, cx)?;
            return Ok(false);
        }
    }
    let (Ok(band), Some(over)) = (Line::through(a, b), Extent1d::new(0.0, 1.0)) else {
        return Ok(true);
    };
    let band = Curve::Line(band);
    let Some(f) = body.face(face) else {
        return Ok(false);
    };
    let face_acc = f.accuracy().unwrap_or(Accuracy::ZERO);
    for u in f.uses() {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let acc = e.accuracy().map_or(Accuracy::ZERO, |r| r.acc);
        let reach = coincident(body.resolution(), acc, face_acc).mm();
        let met = match band.meetings(over, curve, *interval, reach, budget, cx.stop) {
            Ok(met) => met,
            Err(e) => {
                failed(e, edge, cx)?;
                return Ok(false);
            }
        };
        // the face's side of the use, read where it runs along the band: its natural normal
        // crossed with the way the loop runs (loops run counterclockwise about it)
        let normal = match f.surface() {
            Surface::Plane(p) => Some(Vec3::from(p.normal(Point2::ORIGIN))),
            _ => None,
        };
        let face_side = |at: f64| -> Option<Vec3> {
            let d = curve.jet::<1>(at, Approach::Above).d[0];
            let d = if u.sense() == Sense::Forward { d } else { -d };
            Some(normal?.cross(d))
        };
        let inside = met.meets.iter().any(|m| match m {
            Meeting::Point { t, .. } => t[0] > 0.0 && t[0] < 1.0,
            Meeting::Overlap { over, .. } => {
                face_side(over[1].mid()).is_none_or(|side| side.dot(into) >= 0.0)
            }
        });
        // two lines that run together are decided exactly: the distance between them is affine
        // along the stretch, so its greater value at the stretch's ends bounds it all; the one
        // overlap of the band with a straight edge is then proved, whatever the general search
        // says (it does not prove a running together)
        let line_overlap = matches!(curve, Curve::Line(_))
            && matches!(met.meets.as_slice(), [Meeting::Overlap { gap_at_ends, .. }] if *gap_at_ends <= reach);
        // any other overlap, proved or owed (`met.owed`, row PF1082), refuses the band, as an
        // unproved answer does: nothing sampled is used
        if !(met.proved || line_overlap) || inside {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The route's own cause for a stop or a spent budget.
pub(crate) fn stopped(kind: ErrorKind, cx: &Cx<'_>) -> InsertError {
    match kind {
        ErrorKind::Cancelled => InsertError::Stopped,
        _ => InsertError::Exhausted(scx_num::budget::Exhausted {
            limit: cx.budget().limit(),
        }),
    }
}

/// What a step's failure `why` on the run-out of `edge` means: a stop or a spent budget is the
/// route's cause ([`stopped`]), a defect the route's answer
/// ([`InsertError::RunOutDefect`]), never the route not taken: the blend, or the pin's next
/// step, would else answer over a kernel fault. Any other failure is the step giving nothing,
/// `Ok`.
pub(crate) fn failed(
    why: impl Into<RunOutWhy>,
    edge: EdgeId,
    cx: &Cx<'_>,
) -> Result<(), InsertError> {
    let cause = why.into();
    let unread = matches!(&cause, RunOutWhy::Blend(e) if e.end_unread());
    match cause.kind() {
        kind if stops(kind) => Err(stopped(kind, cx)),
        kind if unread || kind == ErrorKind::Defect => Err(InsertError::RunOutDefect {
            edge,
            cause: Box::new(cause),
        }),
        _ => Ok(()),
    }
}

/// `made` as a step on the run-out of `edge`: `None`, owing the pin's carry-on
/// ([`Owed::PinRetry`]), where it failed other than as [`failed`] returns.
fn step<T, E: Into<RunOutWhy>>(
    made: Result<T, E>,
    edge: EdgeId,
    cx: &mut Cx<'_>,
) -> Result<Option<T>, InsertError> {
    let made = made.map_err(Into::into);
    // a failure put in one of this call's steps (the tests)
    #[cfg(test)]
    let made = tests::injected(made, cx.stop);
    match made {
        Ok(made) => Ok(Some(made)),
        Err(e) => {
            failed(e, edge, cx)?;
            cx.scratch.owe(Owed::PinRetry, None);
            Ok(None)
        }
    }
}

/// The square to the units `u` and `v`, as long as the sine between them. It is formed on their
/// difference (their sum where they are opposed), which is exact for near ones: the products of a
/// plain cross round off as much as is left of them there, and turn it.
fn square_to(u: Vec3, v: Vec3) -> Vec3 {
    u.cross(if u.dot(v) < 0.0 { v + u } else { v - u })
}

/// Whether the units `u` and `v` run along one direction, either way, within
/// [`ONE_PRISM_ANGLE`]: the one test of it, for [`Apart`] and for all who ask it. The square
/// taken from each to the other can differ by a rounding, so both must be within it: which pick
/// comes first does not count.
pub(crate) fn parallel(u: Vec3, v: Vec3) -> bool {
    square_to(u, v).length() <= ONE_PRISM_ANGLE && square_to(v, u).length() <= ONE_PRISM_ANGLE
}

/// The distance between two lines or edges, read from each to the other's line: the least and the
/// most read. For lines that turn from each other both are the least distance between them (the
/// pin's `run_out::line_distance`). [`parallel`] ones part by up to a billionth of their length,
/// so a distance depends on where it is read: what two picks share or keep clear of must hold at
/// both, whichever pick comes first and whichever way an edge runs (row `PF10213`).
///
/// The pin reads one distance, and takes lines as parallel only below 1e-12. The square to two
/// lines that near is what rounding left of their directions, and the distance along it is any
/// number up to the true one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Apart {
    pub(crate) least: f64,
    pub(crate) most: f64,
}

impl Apart {
    /// Between the lines through `p` along unit `u` and through `q` along unit `v`, read at `p`
    /// and `q` where they are parallel.
    pub(crate) fn lines(p: Point3, u: Vec3, q: Point3, v: Vec3) -> Self {
        Self::read([(&[p], p, u), (&[q], q, v)])
    }

    /// Between the edges of `a` and `c`, read at all their ends.
    pub(crate) fn edges([a, c]: [&Wedge; 2]) -> Self {
        Self::read([
            (&[a.start, a.end], a.start, a.along),
            (&[c.start, c.end], c.start, c.along),
        ])
    }

    /// Between the edges of `a` and `c` where they lie side by side, read at that span's ends.
    pub(crate) fn side_by_side([a, c]: [&Wedge; 2]) -> Self {
        let shared = |w: &Wedge, o: &Wedge| {
            let long = (w.end - w.start).dot(w.along).max(0.0);
            [o.start, o.end].map(|e| {
                let at = (e - w.start).dot(w.along);
                w.start + w.along * at.max(0.0).min(long)
            })
        };
        Self::read([
            (&shared(a, c), a.start, a.along),
            (&shared(c, a), c.start, c.along),
        ])
    }

    /// Two lines, each by the places it is read at, a point and its unit direction.
    fn read([(ps, p, u), (qs, q, v)]: [(&[Point3], Point3, Vec3); 2]) -> Self {
        let mut out = Self {
            least: f64::INFINITY,
            most: 0.0,
        };
        let mut take = |d: f64| {
            out.least = out.least.min(d);
            out.most = out.most.max(d);
        };
        let across = |from: Point3, at: Point3, along: Vec3| {
            let between = at - from;
            (between - along * between.dot(along)).length()
        };
        if parallel(u, v) {
            for &x in ps {
                take(across(q, x, v));
            }
            for &x in qs {
                take(across(p, x, u));
            }
        } else {
            for normal in [square_to(u, v), square_to(v, u)] {
                take(((q - p).dot(normal) / normal.length()).abs());
            }
        }
        out
    }
}

impl RunOut {
    /// Which of the edge's two faces the blend's contact leaves over a rim that bulges, the first where
    /// both are so: at the edge's middle the contact stands past the face's outline or on it, within twice
    /// the resolution, and a rim of that outline bulges out of the face beside the edge, within the blend's
    /// reach of it, as an older round's section does. `None` where a hollow or a straight rim lies within that reach too: the crease
    /// trim's walls end a blend at a hollow one, and a blend wider than its side is to keep the side's far
    /// edge, a straight one, not its own width.
    ///
    /// Read from the outline alone, whatever surface lies across it, each rim paid for before it is read.
    fn past_bulge(
        &self,
        body: &Brep,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Option<usize>, InsertError> {
        let along = self.x.cross(self.y);
        let length = self.picks[1];
        let res = body.resolution();
        let (tol, zone) = (res.approx().mm(), res.zone().mm());
        for (i, (f, foot)) in self.faces.into_iter().zip(self.feet()).enumerate() {
            let Some(face) = body.face(f) else { continue };
            let Surface::Plane(plane) = face.surface() else {
                continue;
            };
            let normal = Vec3::from(plane.normal(Point2::ORIGIN));
            let into = (foot - self.origin) * (1.0 / self.reach);
            // a point's places along the edge and in from it
            let seen = |p: Point3| {
                let d = p - self.origin;
                [d.dot(along), d.dot(into)]
            };
            // strictly beside the edge and before the contact
            let beside = |p: Point3| {
                let [s, h] = seen(p);
                s > zone && s < length - zone && h > zone && h < self.reach - zone
            };
            let (from, to) = (
                self.origin + along * zone,
                self.origin + along * (length - zone),
            );
            let (near, far) = (into * zone, into * (self.reach - zone));
            // across from the edge's middle to the contact, then the sides of that strip
            let middle = self.origin + along * (0.5 * length);
            let lines = [
                (middle + near, middle + into * self.reach),
                (from + near, from + far),
                (from + far, to + far),
                (to + far, to + near),
            ]
            .map(|(a, b)| Line::through(a, b).map(Curve::Line));
            let [Ok(across), Ok(first), Ok(rail), Ok(last)] = lines else {
                continue;
            };
            let Some(over) = Extent1d::new(0.0, 1.0) else {
                continue;
            };
            let (mut off, mut bulges, mut other) = (false, false, false);
            for u in face.uses() {
                crate::opening::pay(budget, cx.stop)?;
                let e = u.edge();
                if e.id() == self.edge {
                    continue;
                }
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let mut meets = |line: &Curve, tol: f64| match line
                    .meetings(over, curve, *interval, tol, budget, cx.stop)
                {
                    Ok(met) => Ok(!met.meets.is_empty()),
                    Err(e) => failed(e, self.edge, cx).map(|()| false),
                };
                // a strip of the side twice the resolution wide is as good as none: the blend's own
                // rail on it has its ends within reach of the rim's
                off |= meets(&across, 2.0 * tol)?;
                // how far the rim bows out of the face from its own chord
                let [a, b] = [e.start().point(), e.end().point()];
                let mid = curve.point(interval.mid());
                let way = if u.sense() == Sense::Forward {
                    b - a
                } else {
                    a - b
                };
                let bow = (mid - a.midpoint(b)).dot(way.cross(normal));
                let within = [a, b, mid].into_iter().any(beside)
                    || meets(&first, tol)?
                    || meets(&rail, tol)?
                    || meets(&last, tol)?;
                let bulge = bow > tol * way.length();
                bulges |= within && bulge;
                other |= within && !bulge;
            }
            if off && bulges && !other {
                return Ok(Some(i));
            }
        }
        Ok(None)
    }

    /// The slabs behind a concave edge's two faces, the first face's first (the pin's
    /// `RunOut::backing_slabs`); none for a convex edge.
    pub(crate) fn slabs(&self) -> Vec<Slab> {
        if !self.concave {
            return Vec::new();
        }
        let Some((_, along)) = self.x.cross(self.y).length_and_unit() else {
            return Vec::new();
        };
        let along = Vec3::from(along);
        let second = match self.section {
            Cut::Triangle(corners) => corners[2],
            Cut::Round { t1, .. } => t1,
        };
        let Some((_, t2)) = (self.x * second[0] + self.y * second[1]).length_and_unit() else {
            return Vec::new();
        };
        let t2 = Vec3::from(t2);
        // the faces' outward normals, out of the material into the air between them
        let mut normals = vec![self.y];
        if let Some((_, n2)) = (self.x - t2 * self.x.dot(t2)).length_and_unit() {
            normals.push(Vec3::from(n2));
        }
        let depth = 2.0 * self.reach;
        // the pin's gap behind the face: a thousandth of the reach
        let gap = self.reach * 1e-3;
        let [from, to] = self.span;
        let across = (to - from).abs();
        normals
            .into_iter()
            .map(|d| Slab {
                origin: self.origin - d * gap,
                x: along,
                y: d.cross(along),
                rect: [[from, -across], [to, -across], [to, across], [from, across]],
                levels: [-depth, 0.0],
                shift: d * depth,
            })
            .collect()
    }
}

/// Whether `b`, the part within slab `s`, is a uniform prism along the slab's normal within
/// its document's tolerances (the pin's `run_out::slab_is_prism`): each face is a wall that
/// strays across the normal by no more than the approximation tolerance
/// ([`face_straying`]), or a cap: a plane (a NURBS surface proved one,
/// [`crate::flat::Flats::plane`]) whose tilt from square to the normal, over the
/// face's size, is within the zone, every vertex within the zone of the same one of the
/// slab's two levels. `false` for a body with no faces. `edge` is the run-out's.
///
/// # Errors
///
/// [`InsertError`] only where the budget runs out, the call is stopped or a read is a defect.
pub(crate) fn slab_is_prism(
    b: &Brep,
    s: &Slab,
    edge: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let normal = s.x.cross(s.y);
    let caps = s.levels.map(|level| s.origin + normal * level);
    let res = cx.doc.resolution();
    let (zone, approx) = (res.zone().mm(), res.approx().mm());
    if b.faces().len() == 0 {
        return Ok(false);
    }
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        match on_balance(budget, cx, |cx| face_straying(b, f, normal, cx), |_| 0)? {
            Ok(Some(x)) if x <= approx => continue,
            Ok(_) => {}
            Err(e) => {
                failed(e, edge, cx)?;
                // not proved a prism: the pin's next slab (RD5, PF1205)
                cx.scratch.owe(Owed::PinRetry, None);
                return Ok(false);
            }
        }
        // a cap: a plane square to the normal over its size, every vertex at one level
        let Some(face) = b.face(f) else {
            return Ok(false);
        };
        // the pin's `plane_normal`: a plane within the approximation tolerance, a NURBS
        // plane too (row PF1926), proved as the run-out's faces are ([`Flats::plane`])
        // perf: a NURBS face that is not a wall is proved a plane or not (PF1926); a plane
        // face is read as it is
        let plane = crate::flat::Flats::default().plane(b, f, 0, budget, cx);
        let Some(p) = plane? else {
            return Ok(false);
        };
        let n = Vec3::from(p.frame().z());
        let bounds = match on_balance(budget, cx, |cx| tight_box(b, Entity::Face(f), cx), |_| 0)? {
            Ok(x) => x,
            Err(e) => {
                failed(e, edge, cx)?;
                // no box: not a prism, the pin's next slab (RD5, PF1205)
                cx.scratch.owe(Owed::PinRetry, None);
                return Ok(false);
            }
        };
        let tilt = n.cross(normal).length() * bounds.size().length();
        if tilt.is_nan() || tilt > zone {
            return Ok(false);
        }
        let mut off = [0.0_f64; 2];
        for l in face.loops() {
            for u in l.uses() {
                let at = u.start().point();
                for (o, &c) in off.iter_mut().zip(&caps) {
                    *o = o.max((at - c).dot(normal).abs());
                }
            }
        }
        if off.iter().all(|&o| o > zone) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A step's result: the body, or the route not taken (`None`), or a stop or a defect.
type Step = Result<Option<Brep>, InsertError>;

/// [`boolean`] as a step on the run-out of `edge` ([`step`]); where it gives nothing, the pin's
/// next slab or the moved faces' fill (RD6, PF1205).
fn op(
    a: &Brep,
    b: &Brep,
    how: BooleanOp,
    edge: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<scx_boolean::NoItems>>, InsertError> {
    let work = |r: &Result<Done<scx_boolean::NoItems>, _>| r.as_ref().map_or(0, |d| d.report.work);
    let made = on_balance(budget, cx, |cx| boolean(a, b, how, cx), work)?;
    step(made, edge, cx)
}

/// The prism of `section` in the plane through `origin` spanned by `x` and `y`, between
/// `span` along `x × y` (the pin's `Prism::body`, `extrude_planar_regions`), as a step on the
/// run-out of `edge` ([`step`]); where it gives nothing, the pin's next slab or the moved
/// faces' fill (RD7, PF1205).
fn prism(
    origin: Point3,
    x: Vec3,
    y: Vec3,
    outer: Vec<Segment>,
    span: [f64; 2],
    edge: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Step {
    let Some(frame) = Frame::new(origin, x.cross(y), x) else {
        return Ok(None);
    };
    let Ok(region) = Region::new(outer, Vec::new(), cx.doc.resolution()) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    let made = on_balance(
        budget,
        cx,
        |cx| scx_make::extrude(&region, &frame, span, cx),
        |_| 0,
    )?;
    Ok(step(made, edge, cx)?.map(|made| made.body))
}

/// The straight-sided loop through `corners`.
fn polygon(corners: &[[f64; 2]]) -> Vec<Segment> {
    let p = |c: [f64; 2]| Point2::new(c[0], c[1]);
    (0..corners.len())
        .filter_map(|i| {
            let (a, b) = (corners.get(i)?, corners.get((i + 1) % corners.len())?);
            Some(Segment::Line {
                start: p(*a),
                end: p(*b),
            })
        })
        .collect()
}

impl RunOut {
    /// Corners the whole prism lies within: the box of its section about the edge, at both ends of
    /// its span. The arc of a round's section is inside the box of its contact points and the
    /// edge.
    fn corners(&self) -> [Point3; 8] {
        let section = match self.section {
            Cut::Triangle(corners) => self.backed_corners(corners),
            Cut::Round { t0, t1, behind, .. } => vec![t0, t1, behind[0], behind[1], behind[2]],
        };
        let bound = |axis: usize| {
            let of = |c: &[f64; 2]| c.get(axis).copied().unwrap_or(0.0);
            section
                .iter()
                .map(of)
                .fold([0.0_f64; 2], |[lo, hi], x| [lo.min(x), hi.max(x)])
        };
        let ([x0, x1], [y0, y1], [z0, z1]) = (bound(0), bound(1), self.span);
        let along = self.x.cross(self.y);
        [
            (x0, y0, z0),
            (x1, y0, z0),
            (x0, y1, z0),
            (x1, y1, z0),
            (x0, y0, z1),
            (x1, y0, z1),
            (x0, y1, z1),
            (x1, y1, z1),
        ]
        .map(|(x, y, z)| self.origin + self.x * x + self.y * y + along * z)
    }

    /// A chamfer's section `[edge, first contact, second contact]`. One that ends where both parts do
    /// ([`Self::both`]) has a strip behind the two faces in the edge's place, a tenth of the reach deep as
    /// a round's is: a side of the prism on a face stands beside what else ends there, an older round's
    /// seam with the top a hair in front of it, which the Booleans cannot tell apart.
    fn backed_corners(&self, corners: [[f64; 2]; 3]) -> Vec<[f64; 2]> {
        let [edge, a, b] = corners;
        let along = |p: [f64; 2]| {
            let l = scx_num::fmath::hypot(p[0], p[1]);
            (l > 0.0).then(|| [p[0] / l, p[1] / l])
        };
        let (Some(u), Some(w), Some(_)) = (along(a), along(b), self.both) else {
            return corners.to_vec();
        };
        let h = 0.1 * self.reach;
        // out of the air between the two faces: `a` lies clockwise of `b`
        let (m, n) = ([u[1] * h, -u[0] * h], [-w[1] * h, w[0] * h]);
        let add = |p: [f64; 2], q: [f64; 2]| [p[0] + q[0], p[1] + q[1]];
        vec![a, b, add(b, n), add(add(edge, m), n), add(a, m)]
    }

    /// The section's loop (the pin's `Prism::of`).
    pub(crate) fn outline(&self) -> Vec<Segment> {
        let p = |c: [f64; 2]| Point2::new(c[0], c[1]);
        match self.section {
            Cut::Triangle(corners) => polygon(&self.backed_corners(corners)),
            Cut::Round {
                t0,
                t1,
                centre,
                sweep,
                behind,
            } => {
                let line = |a: [f64; 2], b: [f64; 2]| Segment::Line {
                    start: p(a),
                    end: p(b),
                };
                vec![
                    Segment::Arc {
                        centre: p(centre),
                        start: p(t0),
                        end: p(t1),
                        sense: if sweep >= 0.0 {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        },
                    },
                    line(t1, behind[0]),
                    line(behind[0], behind[1]),
                    line(behind[1], behind[2]),
                    line(behind[2], t0),
                ]
            }
        }
    }

    /// The section carried along the edge's line.
    fn prism(&self, budget: &mut Budget, cx: &mut Cx<'_>) -> Step {
        prism(
            self.origin,
            self.x,
            self.y,
            self.outline(),
            self.span,
            self.edge,
            budget,
            cx,
        )
    }
}

/// What stands on the flat ends of a run-out's picks where the prism runs on past them.
enum Standing {
    /// Nothing the prism reaches.
    Nothing,
    /// Something does: a point of each such end's plane and the plane's normal out of the part.
    On(Vec<(Point3, Vec3)>),
    /// Something may, on an end that is not flat.
    NotTold,
}

impl RunOut {
    /// What of `body` the prism of a cut would take that is none of its picks': what stands on the ends
    /// of the picks within `piece`, what the prism takes ([`Self::on_ends`]), or in a round's band
    /// ([`Self::stands_in_band`]). `steps` lead from
    /// `piece` back to `body`, the last first.
    ///
    /// # Errors
    ///
    /// The refusal for what stands on a strip that is taken whole ([`Self::clear_strip`]), a spent
    /// budget and a stop.
    fn standing(
        &self,
        body: &Brep,
        (piece, steps): (&Brep, &[&Changes]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Standing, InsertError> {
        if self.concave {
            return Ok(Standing::Nothing);
        }
        self.clear_strip(body, budget, stop)?;
        if self.stands_in_band(body, budget, stop)? {
            return Ok(Standing::NotTold);
        }
        self.on_ends(body, (piece, steps), budget, stop)
    }

    /// What stands on the ends of the picks, or on a wall beside them ([`crate::past_wall`]), within
    /// `piece`, what the prism takes of `body` (row `PF8065`). The blend of an edge takes its corner off
    /// as far as the edge goes. The prism runs on past the edge, for ends that lean or curve, and so took
    /// a boss on the end face with the corner, or cut into one that stands half over it.
    ///
    /// Something stands on an end where a face rises from it, across a sharp concave edge of the end's,
    /// and the piece has some of that face past the end ([`crate::past_wall::meets`]): a boss beside the
    /// prism changes nothing. The end is that of a pick at the run's own end, past which no other
    /// edge of the body goes on along the pick's line: there the prism runs on through the part, or
    /// ends at its picks ([`bound_run`]). The faces an end is split into in one plane are read as one.
    ///
    /// perf: PF8065: a cut reads the edges at its picks' ends, their faces' edges, and the box of what it
    /// takes; one with something on an end is met with the part once more, its prism cut at that end.
    fn on_ends(
        &self,
        body: &Brep,
        (piece, steps): (&Brep, &[&Changes]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Standing, InsertError> {
        let zone = body.resolution().zone().mm();
        let along = self.x.cross(self.y);
        // the picks' lines: a strip's two
        let mut lines = vec![(self.origin, along)];
        lines.extend(
            (self.strip.iter().flat_map(|s| s.stops)).map(|line| (line.origin, line.along)),
        );
        let at = |p: Point3| (p - self.origin).dot(along);
        stop.check()?;
        budget
            .charge(body.edges().count() as u64)
            .map_err(InsertError::Exhausted)?;
        let on_line: Vec<(EdgeId, [f64; 2])> = body
            .edges()
            .filter(|e| {
                lines
                    .iter()
                    .any(|&(o, u)| span_on(body, e.id(), o, u, zone).is_some())
            })
            .map(|e| {
                let (a, z) = (at(e.start().point()), at(e.end().point()));
                (e.id(), [a.min(z), a.max(z)])
            })
            .collect();
        // the first read of a vertex's edges finds them all
        body.read_stars_by(|n| {
            stop.check()?;
            budget.charge(n as u64).map_err(InsertError::Exhausted)
        })?;
        let mut ends = BTreeSet::new();
        for (side, &end) in self.picks.iter().enumerate() {
            let past = |[a, z]: [f64; 2]| {
                if side == 0 {
                    a < end - zone
                } else {
                    z > end + zone
                }
            };
            if on_line.iter().any(|&(_, span)| past(span)) {
                continue;
            }
            for v in on_line
                .iter()
                .filter_map(|&(e, _)| body.edge(e))
                .flat_map(|e| [e.start(), e.end()])
                .filter(|v| (at(v.point()) - end).abs() <= zone)
            {
                for e in v.edges() {
                    crate::past_wall::pay_edge(e, budget, stop)?;
                    ends.extend(e.fins().map(|f| f.face));
                }
            }
        }
        // the faces along the picks are none of the ends
        let sides: BTreeSet<FaceId> = (on_line.iter())
            .filter_map(|&(e, _)| body.edge(e))
            .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
            .collect();
        let mut todo: Vec<FaceId> = ends.difference(&sides).copied().collect();
        let mut seen: BTreeSet<FaceId> = todo.iter().copied().collect();
        for u in piece.faces().flat_map(scx_brep::Face::uses) {
            crate::past_wall::pay_edge(u.edge(), budget, stop)?;
        }
        let Some(reach) = boxed(piece) else {
            return Ok(Standing::NotTold);
        };
        // a wall beside the picks' faces that the prism comes out through
        let run = crate::past_wall::Run {
            sides: &sides,
            origin: self.origin,
            along,
            picks: self.picks,
            size: self.reach,
        };
        let mut cuts: Vec<(Point3, Vec3)> = Vec::new();
        for wall in crate::past_wall::walls(body, &run, &reach, budget, stop)? {
            let past = (wall.at, wall.out);
            let taken = (piece, steps);
            match crate::past_wall::takes_standing(body, &run, &wall, taken, budget, stop)? {
                Meets::Yes => cuts.push(past),
                Meets::No => {}
                Meets::NotTold => return Ok(Standing::NotTold),
            }
        }
        while let Some(id) = todo.pop() {
            let Some(face) = body.face(id) else { continue };
            let plane = match face.surface() {
                Surface::Plane(p) => {
                    crate::gap_under::out_of(&face, p).map(|n| (p.frame().origin(), n))
                }
                _ => None,
            };
            for e in face.uses().map(scx_brep::Use::edge) {
                crate::past_wall::pay_edge(e, budget, stop)?;
                if e.bounding_box()
                    .is_some_and(|b| b.are_disjoint(&reach, zone))
                {
                    continue;
                }
                match character(body, e.id(), self.reach, budget, stop)
                    .map_err(InsertError::Plan)?
                {
                    Character::Sharp(crate::plan::Bend::Concave) => {
                        if plane.is_some_and(|cut| cuts.contains(&cut)) {
                            continue;
                        }
                        let risers = e.fins().map(|x| x.face).filter(|&f| f != id).collect();
                        let taken = (piece, steps);
                        let met =
                            crate::past_wall::meets(body, taken, &risers, plane, budget, stop)?;
                        match (met, plane) {
                            (Meets::No, _) => {}
                            (Meets::Yes, Some(cut)) => cuts.push(cut),
                            (Meets::Yes, None) | (Meets::NotTold, _) => {
                                return Ok(Standing::NotTold);
                            }
                        }
                    }
                    Character::Sharp(crate::plan::Bend::Convex) => {}
                    Character::Smooth => {
                        let Some((o, n)) = plane else { continue };
                        for f in e.fins().filter_map(|x| body.face(x.face)) {
                            let same = matches!(f.surface(), Surface::Plane(q)
                                if (q.frame().origin() - o).dot(n).abs() <= zone
                                    && crate::gap_under::out_of(&f, q)
                                        .is_some_and(|m| (m - n).length() <= SQUARE));
                            if same && !sides.contains(&f.id()) && seen.insert(f.id()) {
                                todo.push(f.id());
                            }
                        }
                    }
                }
            }
        }
        Ok(if cuts.is_empty() {
            Standing::Nothing
        } else {
            Standing::On(cuts)
        })
    }

    /// The sharp concave edges of `face` that lie over the picks and, in a `band`, less than its width
    /// along its direction from the run-out's line ([`crate::past_wall::range`]: one whose range could not be
    /// enclosed is read by its box, and can be listed though it lies beside them).
    fn rising(
        &self,
        body: &Brep,
        face: FaceId,
        band: Option<(Vec3, f64)>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<EdgeId>, InsertError> {
        let zone = body.resolution().zone().mm();
        let along = self.x.cross(self.y);
        let mut out = Vec::new();
        for e in body
            .face(face)
            .iter()
            .flat_map(|f| f.uses())
            .map(scx_brep::Use::edge)
        {
            crate::past_wall::pay_edge(e, budget, stop)?;
            let mut clear = |d: Vec3, [from, to]: [f64; 2]| {
                let off = |[lo, hi]: [f64; 2]| lo >= to - zone || hi <= from + zone;
                crate::past_wall::range(e, (self.origin, d), off, budget, stop).map(off)
            };
            if clear(along, self.picks)? {
                continue;
            }
            if let Some((into, wide)) = band
                && clear(into, [0.0, wide])?
            {
                continue;
            }
            let bend =
                character(body, e.id(), self.reach, budget, stop).map_err(InsertError::Plan)?;
            if bend == Character::Sharp(crate::plan::Bend::Concave) {
                out.push(e.id());
            }
        }
        Ok(out)
    }

    /// Whether something stands on one of the two faces in the band of a round. The round's section
    /// goes a little behind both ([`Cut::Round`]) and would cut its foot away.
    fn stands_in_band(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, InsertError> {
        if self.ball().is_none() {
            return Ok(false);
        }
        for (f, foot) in self.faces.into_iter().zip(self.feet()) {
            let Some((wide, into)) = (foot - self.origin).length_and_unit() else {
                continue;
            };
            if !self
                .rising(body, f, Some((Vec3::from(into), wide)), budget, stop)?
                .is_empty()
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Refuses the one round or chamfer of a strip's two picks where something stands on the strip: it
    /// takes the strip whole and with it the corner over the strip that is air in the part. A low boss
    /// there went with it, a high one was left as a loose piece.
    ///
    /// One that stands on the strip alone, all its foot over the picks, has nothing left to stand on, and
    /// is said to have lost its support. That is proved by its faces: those reached from its foot
    /// without crossing the strip have no edge on another face. One that reaches a face beside the strip,
    /// as a bridge from it to the part's end or side does, may be held there; so may one whose foot goes
    /// past the picks. The cut would go through it, so it is in the way.
    ///
    /// # Errors
    ///
    /// Those refusals, a spent budget and a stop.
    fn clear_strip(
        &self,
        body: &Brep,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), InsertError> {
        let Some(strip) = self.strip else {
            return Ok(());
        };
        let rim = self.rising(body, strip.face, None, budget, stop)?;
        if rim.is_empty() {
            return Ok(());
        }
        let zone = body.resolution().zone().mm();
        let along = self.x.cross(self.y);
        let mut feature: BTreeSet<FaceId> = BTreeSet::new();
        let mut todo: Vec<FaceId> = Vec::new();
        for e in rim.iter().filter_map(|&e| body.edge(e)) {
            todo.extend(e.fins().map(|x| x.face).filter(|&f| f != strip.face));
        }
        while let Some(f) = todo.pop() {
            if !feature.insert(f) {
                continue;
            }
            stop.check()?;
            budget.charge(1).map_err(InsertError::Exhausted)?;
            if self.faces.contains(&f) {
                return Err(InsertError::InTheWay { edge: self.edge });
            }
            for e in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
                let e = e.edge();
                crate::past_wall::pay_edge(e, budget, stop)?;
                for g in e.fins().map(|x| x.face) {
                    if g != strip.face {
                        if !feature.contains(&g) {
                            todo.push(g);
                        }
                        continue;
                    }
                    let over = |[lo, hi]: [f64; 2]| {
                        lo >= self.picks[0] - zone && hi <= self.picks[1] + zone
                    };
                    let line = (self.origin, along);
                    if !over(crate::past_wall::range(e, line, over, budget, stop)?) {
                        return Err(InsertError::InTheWay { edge: self.edge });
                    }
                }
            }
        }
        Err(InsertError::Kept {
            face: strip.face,
            cause: crate::KeepError::SupportTaken {
                support: Some(strip.face),
                feature: feature.into_iter().collect(),
            },
        })
    }

    /// `prism` less what of it is past each of the planes `ends`, given by a point and the normal out
    /// of the part.
    fn short_of(
        &self,
        prism: Brep,
        ends: &[(Point3, Vec3)],
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Step {
        let mut prism = prism;
        let along = self.x.cross(self.y);
        let long = self.span[1] - self.span[0] + self.reach;
        for &end in ends {
            let Some(past) = beyond(end, (self.origin, along), long, self.edge, budget, cx)? else {
                return Ok(None);
            };
            let Some(cut) = op(&prism, &past, BooleanOp::Subtract, self.edge, budget, cx)? else {
                return Ok(None);
            };
            prism = cut.body;
        }
        Ok(Some(prism))
    }
}

/// A block on the plane through `o` with the normal `n`, on the side `n` points to: wider and higher
/// than all that lies within `long` of the line `(origin, along)` over as much of it, about the line's
/// point on the plane or, for a plane along the line, the plane's point nearest the origin.
pub(crate) fn beyond(
    (o, n): (Point3, Vec3),
    (origin, along): (Point3, Vec3),
    long: f64,
    edge: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Step {
    let (lean, off) = (along.dot(n), (o - origin).dot(n));
    let (foot, wide) = if lean.abs() <= SQUARE {
        (origin + n * off, 4.0 * (long + off.abs()))
    } else {
        (origin + along * (off / lean), 4.0 * long / lean.abs())
    };
    let Some(x) = square_axis(n) else {
        return Ok(None);
    };
    let corners = [[-wide, -wide], [wide, -wide], [wide, wide], [-wide, wide]];
    prism(
        foot,
        x,
        n.cross(x),
        polygon(&corners),
        [0.0, wide],
        edge,
        budget,
        cx,
    )
}

/// A unit square to `n`: along the world axis farthest from it.
fn square_axis(n: Vec3) -> Option<Vec3> {
    let [x, y, z] = [n.x.abs(), n.y.abs(), n.z.abs()];
    let far = if x <= y && x <= z {
        Vec3::X
    } else if y <= z {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let (_, u) = (far - n * far.dot(n)).length_and_unit()?;
    Some(Vec3::from(u))
}

/// The box round all of `b`'s faces; `None` where one has none.
fn boxed(b: &Brep) -> Option<Extent3d> {
    let mut boxes = b.faces().map(scx_brep::Face::bounding_box);
    let first = boxes.next()??;
    boxes.try_fold(first, |w, b| b.map(|b| w.union(b)))
}

/// The piece of `within` that holds `p`, as a body of its own (the pin's `blend_pieces`):
/// `None` where `p` is in no solid region of it or a piece is not parted from the others. The
/// draft less the other pieces is this step's own: not finished, a defect.
pub(crate) fn piece_holding(
    within: &Brep,
    p: Point3,
    edge: EdgeId,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Step {
    cx.rest_on_nets(within);
    let held = match classify_point_under(within, p, cx.settings.proofs, budget, cx.stop) {
        Ok(PointClass::In(r)) => r,
        Ok(_) => return Ok(None),
        Err(e) => {
            failed(e, edge, cx)?;
            return Ok(None);
        }
    };
    piece(within, held, cx)
}

/// The solid region `held` of `within` as a body of its own, its entities' ids kept: `None`
/// where it is not solid or a piece is not parted from the others.
pub(crate) fn piece(within: &Brep, held: RegionId, cx: &mut Cx<'_>) -> Step {
    if !within.region(held).is_some_and(scx_brep::Region::is_solid) {
        return Ok(None);
    }
    let others: Vec<RegionId> = within
        .regions()
        .filter(|r| r.is_solid() && r.id() != held)
        .map(scx_brep::Region::id)
        .collect();
    let stop = cx.stop;
    without(within, &others, &mut |_| Ok(stop.check()?), cx)
}

/// `within` less its solid regions `others`, its entities' ids kept: `None` where one is not parted
/// from the rest. `pay` is told of the slots of the tables the draft is made from and of each shell, face, edge
/// and vertex, before they are read.
pub(crate) fn without(
    within: &Brep,
    others: &[RegionId],
    pay: &mut dyn FnMut(usize) -> Result<(), InsertError>,
    cx: &Cx<'_>,
) -> Step {
    if others.is_empty() {
        return Ok(Some(within.clone()));
    }
    // the tables a shell's faces and a vertex's edges are found by, then the same slots for the draft
    within.read_stars_by(&mut *pay)?;
    pay(within.face_slots() + within.edge_slots() + within.vertex_slots())?;
    pay(within.shell_slots() + within.region_slots())?;
    // each other solid region's shells taken out with the outside's shells facing them
    let mut faces = Vec::new();
    let mut shells = Vec::new();
    let mut facing = BTreeSet::new();
    for &r in others {
        let Some(region) = within.region(r) else {
            return Ok(None);
        };
        for shell in region.shells() {
            pay(1)?;
            shells.push(shell.id());
            facing.insert(shell.id());
            for (face, side) in shell.faces() {
                pay(1)?;
                let other = face.shell(side.other());
                if other.region().is_solid() {
                    // solids that touch: not parted here
                    return Ok(None);
                }
                if facing.insert(other.id()) {
                    shells.push(other.id());
                }
                faces.push(face.id());
            }
        }
    }
    let mut draft = within.edit();
    let mut edges = Vec::new();
    pay(faces.len())?;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    for &f in &faces {
        if let Some(face) = within.face(f) {
            for l in face.loops() {
                pay(1 + l.uses().len())?;
                edges.extend(l.uses().map(|u| u.edge().id()));
            }
        }
        draft.remove_face(f);
    }
    edges.sort_unstable();
    edges.dedup();
    let mut vertices = Vec::new();
    for &e in &edges {
        pay(1 + within.edge(e).map_or(0, |edge| edge.fins().len()))?;
        if let Some(edge) = within.edge(e)
            && edge.fins().all(|fin| gone.contains(&fin.face))
        {
            vertices.extend([edge.start().id(), edge.end().id()]);
            draft.remove_edge(e);
        }
    }
    vertices.sort_unstable();
    vertices.dedup();
    for v in vertices {
        pay(1)?;
        let mut alone = within.vertex(v).is_some();
        for e in within
            .vertex(v)
            .into_iter()
            .flat_map(scx_brep::Vertex::edges)
        {
            pay(1)?;
            alone &= edges.binary_search(&e.id()).is_ok();
        }
        if alone {
            draft.remove_vertex(v);
        }
    }
    // a void shell around solids that touch along an edge faces them all: it stays with the rest
    for &s in &shells {
        pay(1)?;
        let mut rest = false;
        for (f, _) in within.shell(s).into_iter().flat_map(scx_brep::Shell::faces) {
            pay(1)?;
            if !gone.contains(&f.id()) {
                rest = true;
                break;
            }
        }
        if !rest {
            draft.remove_shell(s);
        }
    }
    for &r in others {
        draft.remove_region(r);
    }
    match draft.finish(cx.doc) {
        Ok((piece, _)) => Ok(Some(piece)),
        Err(e) => Err(unfinished(cx.doc.resolution())(e)),
    }
}

/// [`carry_on`]'s cut or fill of one edge: `out` less the piece of `source`'s material within the
/// prism that holds the run-out's inside point, or for a concave edge with the like piece of the
/// air within it added, counted only where the part stands behind it ([`backed`]). Where that
/// piece reaches an unpicked edge on the line beyond, the prism ends square at its pick's end on
/// that side (the pin's `blend_running_out`, #34776). `None` where a step gives nothing, the
/// prism so ended does not cover its pick, or an edge past a stop would not be left as it was.
///
/// `source` is `body`, or `out` with the changes to it from `body`.
///
/// The cut's tool is the prism where the piece is all the material in it ([`cutter`]), the piece
/// where the prism holds others that stay.
fn carried(
    out: &Brep,
    (source, before): (&Brep, Option<&Changes>),
    body: &Brep,
    p: &RunOut,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<scx_boolean::NoItems>>, InsertError> {
    let (within, changes, mut prism) = if p.concave {
        (backed(source, p, budget, cx)?, Changes::default(), None)
    } else {
        let Some(prism) = p.prism(budget, cx)? else {
            return Ok(None);
        };
        let met = op(source, &prism, BooleanOp::Intersect, p.edge, budget, cx)?;
        let (met, changes) =
            met.map_or_else(|| (None, Changes::default()), |d| (Some(d.body), d.changes));
        (met, changes, Some(prism))
    };
    let Some(mut within) = within else {
        return Ok(None);
    };
    let Some(mut piece) = piece_holding(&within, p.inside, p.edge, budget, cx)? else {
        return Ok(None);
    };
    // what stands on the strip, in the band or on the part's end is none of the picks' to take
    // (row `PF8065`)
    let steps: Vec<&Changes> = [Some(&changes), before].into_iter().flatten().collect();
    let standing = p.standing(body, (&piece, &steps), budget, cx.stop)?;
    let ends = match standing {
        Standing::Nothing => Vec::new(),
        Standing::On(ends) => ends,
        Standing::NotTold => return Ok(None),
    };
    if !ends.is_empty() {
        let Some(whole) = prism.take() else {
            return Ok(None);
        };
        let Some(short) = p.short_of(whole, &ends, budget, cx)? else {
            return Ok(None);
        };
        let Some(met) = op(source, &short, BooleanOp::Intersect, p.edge, budget, cx)? else {
            return Ok(None);
        };
        within = met.body;
        prism = Some(short);
        let Some(held) = piece_holding(&within, p.inside, p.edge, budget, cx)? else {
            return Ok(None);
        };
        piece = held;
    }
    let how = if p.concave {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    if !p.has_stops() {
        let tool = cutter(prism.as_ref(), &within, &piece);
        return op(out, tool, how, p.edge, budget, cx);
    }
    let past = p.protected(body);
    let Some(span) = p.extent(&piece, &past, budget, cx)? else {
        return Ok(None);
    };
    if span != p.span {
        if !p.covers_pick(span) {
            return Ok(None);
        }
        let Some(short) = RunOut { span, ..*p }.prism(budget, cx)? else {
            return Ok(None);
        };
        let Some(short) = p.short_of(short, &ends, budget, cx)? else {
            return Ok(None);
        };
        let Some(limited) = op(&within, &short, BooleanOp::Intersect, p.edge, budget, cx)? else {
            return Ok(None);
        };
        let Some(held) = piece_holding(&limited.body, p.inside, p.edge, budget, cx)? else {
            return Ok(None);
        };
        piece = held;
        within = limited.body;
        prism = prism.map(|_| short);
    }
    let tool = cutter(prism.as_ref(), &within, &piece);
    let Some(done) = op(out, tool, how, p.edge, budget, cx)? else {
        return Ok(None);
    };
    Ok(p.preserves(out, &done.body, &past).then_some(done))
}

/// What a cut takes away `piece` with, the piece of the material `within` the `prism`: the prism
/// itself where that is its one solid, else the piece. The two take the same away, as every cut
/// before this one only took material from the part the piece was read on. The piece lies flush on
/// the part's own faces, though, and its rail a hair from another cut's on the same face is a
/// section no Boolean can tell from that face's boundary (row `PF9472`: two chamfers whose planes
/// cross a resolution under the flat they share); the prism passes clear through them.
fn cutter<'a>(prism: Option<&'a Brep>, within: &Brep, piece: &'a Brep) -> &'a Brep {
    prism.filter(|_| solids(within) == 1).unwrap_or(piece)
}

/// Whether `out` already holds the blend of `p`: an earlier pick's prism ran on across its edge
/// (the pin's `RunOut::shared`).
fn built_already(
    out: &Brep,
    p: &RunOut,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    cx.rest_on_nets(out);
    let filled = match classify_witness_under(out, p.inside, cx.settings.proofs, budget, cx.stop) {
        Ok(PointClass::In(r)) => out.region(r).is_some_and(scx_brep::Region::is_solid),
        Ok(_) => return Ok(false),
        Err(e) => {
            failed(e, p.edge, cx)?;
            return Ok(false);
        }
    };
    if filled != p.concave {
        return Ok(false);
    }
    match classify_witness_under(out, p.face_point, cx.settings.proofs, budget, cx.stop) {
        Ok(at) => Ok(matches!(at, PointClass::On(_))),
        Err(e) => {
            failed(e, p.edge, cx)?;
            Ok(false)
        }
    }
}

fn solids(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

/// The air within the prism of `p` where `source`, with the faces at the edge's ends carried on,
/// stands behind it (the pin's `backed_fill`). Where the part behind one of the edge's faces is a
/// uniform prism along its normal ([`backing_slab`]), that slab moved past the face
/// ([`slab_fill`]); else, or where that fill gives nothing, the faces moved out
/// ([`moved_faces_fill`]). Which of the two parts is carried on is [`part_carried`]'s; nothing where
/// it names none.
fn backed(source: &Brep, p: &RunOut, budget: &mut Budget, cx: &mut Cx<'_>) -> Step {
    if p.both.is_some() {
        return backed_by_both(source, p, budget, cx);
    }
    let which = part_carried(source, p, budget, cx)?;
    if which == Carried::Neither {
        return Ok(None);
    }
    if let Some((slab, behind)) = backing_slab(source, p, which, budget, cx)?
        && let Some(fill) = slab_fill(p, &slab, &behind, None, budget, cx)?
    {
        return Ok(Some(fill));
    }
    moved_faces_fill(source, p, which, budget, cx)
}

/// The air within the prism of `p` where the part behind each of the edge's two faces, carried on past
/// that face, holds it ([`Route::PastBulge`]): each side's outline ends the fill where that side ends,
/// the side's over the rim it has beside the edge and the other's where the edge itself ends. Each part
/// is a slab as deep as the blend reaches and a quarter more, moved out past its face by that; `None`
/// where a slab is no uniform prism there ([`slab_is_prism`]): a wall across the side's outline leans,
/// and nothing says where the blend ends.
///
/// The prism is cut by the one and what is left of it by the other, the bulging side's last: a tab a hair
/// past the older round's end leaves a hair of a straight rim on that side, and of two bodies that both
/// have the prism's faces the Booleans cannot tell which corner is which there.
fn backed_by_both(source: &Brep, p: &RunOut, budget: &mut Budget, cx: &mut Cx<'_>) -> Step {
    let depth = 1.25 * p.reach;
    let mut fill: Option<Brep> = None;
    let mut slabs = p.slabs();
    if p.both == Some(0) {
        slabs.reverse();
    }
    for s in slabs {
        let [_, hi] = s.levels;
        let s = Slab {
            levels: [hi - depth, hi],
            shift: s.x.cross(s.y) * depth,
            ..s
        };
        if !shows_ends(source, p, &s, budget, cx)? {
            return Ok(None);
        }
        let Some(slab) = prism(
            s.origin,
            s.x,
            s.y,
            polygon(&s.rect),
            s.levels,
            p.edge,
            budget,
            cx,
        )?
        else {
            return Ok(None);
        };
        let Some(behind) = op(source, &slab, BooleanOp::Intersect, p.edge, budget, cx)? else {
            return Ok(None);
        };
        if !slab_is_prism(&behind.body, &s, p.edge, budget, cx)? {
            return Ok(None);
        }
        fill = slab_fill(p, &s, &behind.body, fill, budget, cx)?;
        if fill.is_none() {
            return Ok(None);
        }
    }
    Ok(fill)
}

/// Which of the parts behind a concave edge's two faces may be carried on past it
/// ([`part_carried`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Carried {
    /// Either, the first that is a prism: each end of the edge is on one face, or on two in one
    /// surface.
    Either,
    /// The part behind this one of the edge's faces alone.
    Behind(usize),
    /// Neither: nothing says where the round ends.
    Neither,
}

impl Carried {
    fn takes(self, k: usize) -> bool {
        match self {
            Self::Either => true,
            Self::Behind(j) => j == k,
            Self::Neither => false,
        }
    }
}

/// The part to carry on, by one fact alone (row PF6974): at an end of the edge on two end faces,
/// the one whose surface holds the other's whole side edge ([`crate::free_cap::holding_ends`])
/// ends the round, and the part behind the edge's face beside it, moved past that face, ends the
/// fill there and on what goes on from it. The part behind the other would end it on the other's,
/// a different body. Two faces in one surface over all the fill may reach
/// ([`crate::free_cap::one_wall`], the prism's corners) end the round alike, and either part is
/// taken. Where neither or both hold, or the edge's two ends name different faces, no part is taken
/// and the blend's own refusal stands.
fn part_carried(
    out: &Brep,
    p: &RunOut,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Carried, InsertError> {
    let Some(edge) = out.edge(p.edge) else {
        return Ok(Carried::Neither);
    };
    let mut found = Carried::Either;
    let reached = p.corners();
    for v in [edge.start(), edge.end()] {
        let mut others: Vec<EdgeId> = v
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| e != p.edge)
            .collect();
        others.sort_unstable();
        others.dedup();
        let ends = crate::corner::end_faces(out, &others, p.faces).map(|(_, ends)| ends);
        if ends.is_none_or(|ends| crate::free_cap::one_wall(out, ends, &reached)) {
            continue;
        }
        let holds = match crate::free_cap::holding_ends(out, &others, p.faces, budget, cx.stop) {
            Ok(h) => h,
            Err(crate::PlanError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(crate::PlanError::Stopped) => return Err(InsertError::Stopped),
            Err(e @ crate::PlanError::HoldUndecided { .. }) => return Err(InsertError::Plan(e)),
            Err(_) => return Ok(Carried::Neither),
        };
        let k = match holds {
            Some([true, false]) => 0,
            Some([false, true]) => 1,
            _ => return Ok(Carried::Neither),
        };
        if matches!(found, Carried::Behind(other) if other != k) {
            return Ok(Carried::Neither);
        }
        found = Carried::Behind(k);
    }
    Ok(found)
}

/// The slab of the part behind the first of the concave edge's faces that is a uniform prism
/// along its outward normal, with the part within it (the pin's `prism_slab`), of those `which`
/// allows: `None` where none is, or a slab, its Boolean or its check gives nothing.
fn backing_slab(
    out: &Brep,
    p: &RunOut,
    which: Carried,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Slab, Brep)>, InsertError> {
    for (k, s) in p.slabs().into_iter().enumerate() {
        // an opening in the face too shallow for the slab to show (#38102)
        if !which.takes(k) || !shows_ends(out, p, &s, budget, cx)? {
            continue;
        }
        let [lo, hi] = s.levels;
        // the slab's plane: the rectangle in (x, y), extruded along the normal
        let Some(slab) = prism(
            s.origin,
            s.x,
            s.y,
            polygon(&s.rect),
            [lo, hi],
            p.edge,
            budget,
            cx,
        )?
        else {
            continue;
        };
        let Some(behind) = op(out, &slab, BooleanOp::Intersect, p.edge, budget, cx)? else {
            continue;
        };
        if slab_is_prism(&behind.body, &s, p.edge, budget, cx)? {
            return Ok(Some((s, behind.body)));
        }
    }
    Ok(None)
}

/// Whether the slab `s` of `out` shows all that the faces at the edge's ends do behind the slab's
/// face (the pin's `RunOut::slab_shows_ends`, #38102). The slab starts a thousandth of the reach
/// behind that face, so an opening let into the face less deep than that is not in it: a hole
/// beside a wall that only nicks the wall. The part within the slab is then a uniform prism, and
/// moved past the face it would fill the opening. `false` where a face at an end of the edge
/// reaches behind the slab's face by more than the zone, and into the slab by no more than that.
/// It chooses the route and proves nothing: the depth is of a point reached on the face, so an
/// opening whose depth is not resolved about the zone is not shown to be absent.
fn shows_ends(
    out: &Brep,
    p: &RunOut,
    s: &Slab,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, InsertError> {
    let Some(edge) = out.edge(p.edge) else {
        return Ok(false);
    };
    let gap = (p.origin - s.origin).dot(s.x.cross(s.y));
    let zone = cx.doc.resolution().zone().mm();
    let mut at_ends: Vec<FaceId> = [edge.start(), edge.end()]
        .into_iter()
        .flat_map(|v| crate::past_opening::faces_at(out, v.id()))
        .collect();
    at_ends.sort_unstable();
    at_ends.dedup();
    // the part turned so that the slab's normal is z, where a tight box reads the depth
    let Ok(turn) = Affine::into_plane_frame(p.origin, s.x, s.y) else {
        return Ok(false);
    };
    let mut draft = out.edit();
    if let Err(e) = draft.transform(&turn, cx.doc) {
        failed(e, p.edge, cx)?;
        return Ok(false);
    }
    let (turned, _) = draft
        .finish(cx.doc)
        .map_err(unfinished(cx.doc.resolution()))?;
    for f in at_ends {
        // the values reached, not the box grown by the zone: a flush face has no depth
        let depth = match on_balance(
            budget,
            cx,
            |cx| scx_bodyq::tight_boxes(&turned, Entity::Face(f), cx),
            |_| 0,
        )? {
            Ok(b) => -b.inner.min().z,
            Err(e) => {
                failed(e, p.edge, cx)?;
                return Ok(false);
            }
        };
        if depth > zone && depth <= gap + zone {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The air within the prism backed by `behind` moved past the face by the slab's depth (the
/// pin's `slab_fill`): the part with the faces at the edge's ends carried on past the face. Of `within`,
/// where a part of the prism is given, in the prism's place.
fn slab_fill(
    p: &RunOut,
    slab: &Slab,
    behind: &Brep,
    within: Option<Brep>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Step {
    let mut draft = behind.edit();
    let shifted = draft.transform(&Affine::translation(slab.shift), cx.doc);
    // where it does not move, the moved faces' fill (RD6, PF1205)
    if step(shifted, p.edge, cx)?.is_none() {
        return Ok(None);
    }
    // the draft is this step's own: not finished, a defect
    let (moved, _) = draft
        .finish(cx.doc)
        .map_err(unfinished(cx.doc.resolution()))?;
    let within = match within {
        Some(within) => within,
        None => match p.prism(budget, cx)? {
            Some(prism) => prism,
            None => return Ok(None),
        },
    };
    Ok(op(&within, &moved, BooleanOp::Intersect, p.edge, budget, cx)?.map(|d| d.body))
}

/// The air within the prism backed by each of the edge's faces moved out by the reach, the
/// faces round it extended or trimmed to meet it, united, of those `which` allows (the pin's
/// `moved_faces_fill` and `offset_face_at`): `None` where neither face moves or a Boolean gives nothing.
fn moved_faces_fill(
    out: &Brep,
    p: &RunOut,
    which: Carried,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Step {
    let mut fill: Option<Brep> = None;
    for (k, (face, n)) in p.faces.into_iter().zip(p.normals).enumerate() {
        if !which.takes(k) {
            continue;
        }
        let motion = scx_local::Motion::Translate(n * p.reach);
        let moved = on_balance(
            budget,
            cx,
            |cx| scx_local::move_faces_unread(out, &[face], motion, cx),
            |r| r.as_ref().map_or(0, |d| d.report.work),
        )?;
        // where it does not move, the pin's next face (RD8, PF1205)
        let Some(moved) = step(moved, p.edge, cx)?.map(|done| done.body) else {
            continue;
        };
        let Some(prism) = p.prism(budget, cx)? else {
            return Ok(None);
        };
        let Some(within) = op(&prism, &moved, BooleanOp::Intersect, p.edge, budget, cx)? else {
            continue;
        };
        fill = match fill {
            None => Some(within.body),
            Some(f) => op(&f, &within.body, BooleanOp::Union, p.edge, budget, cx)?.map(|d| d.body),
        };
    }
    Ok(fill)
}

/// `body` with `asks` carried on past their edges' ends until they leave the part (the
/// module docs; the pin's `blend_running_out`), for a blend refused or failed: `None` where
/// the asks are not equal chamfers or constant rounds of one kind, there is no plan, or a step
/// gives nothing. The changes are the Booleans' composed, the faces the blends made (those
/// holding the middle of a blend's face at its edge's middle) made from their edges.
///
/// Under [`Route::NarrowEnd`] it is chosen before the blend is built; one that a step cannot
/// build leaves the blend to answer, owing [`Owed::PinRetry`]. Under [`Route::PinRetry`] it is the pin's own retry: the blend refused, its blend is tried again as a
/// run-out (insert's `blend`, as the pin's ops `blend` calls `blend_running_out` on the
/// kernel's refusal). Each face it makes is therefore recorded owing [`Owed::PinRetry`] (RD47, PF1234),
/// on one of its edges that owes nothing else ([`settle`]).
///
/// # Errors
///
/// [`InsertError::Exhausted`], [`InsertError::Stopped`], and a step's defect
/// ([`InsertError::RunOutDefect`], or the planning's or the flattening's own).
pub(crate) fn carry_on(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    route: Route,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    route_tried(cx, |budget, cx| {
        carried_on(body, asks, opts, route, budget, cx)
    })
}

/// [`carry_on`], all of it on `budget`.
fn carried_on(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    route: Route,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some((kind, each)) = asked(asks, opts) else {
        return Ok(None);
    };
    // no run-out has an edge that is not straight ([`wedge`]): asked before any face is put on
    // its plane, which such a blend needs nothing of (row PF8667, a bore's rim open at the side)
    let tol = cx.doc.resolution().approx().mm();
    if each.iter().any(|&(e, _)| straight(body, e, tol).is_none()) {
        return Ok(None);
    }
    if route == Route::NarrowEnd && (kind != Kind::Chamfer || !beside_a_curve(body, asks)) {
        return Ok(None);
    }
    if route == Route::Swallowed && !crate::swallowed::may(body, asks, tol) {
        return Ok(None);
    }
    if route == Route::PastBulge && !beside_a_bend(body, asks, budget, cx)? {
        return Ok(None);
    }
    // row PF1926: the pin reads each face of the edges, and each at their ends, as a plane
    // where it is planar within the tolerance (`plane_normal`), a NURBS plane too. The
    // Booleans cannot meet a NURBS face with a plane on it, so such faces are put on their
    // planes first ([`crate::flat::flatten`]), decided from the faces up front, and the
    // run-out stands on that body.
    let edges: BTreeSet<EdgeId> = asks.iter().flat_map(|a| a.edges.iter().copied()).collect();
    // perf: proves each NURBS face about the edges a plane or not, only after the blend
    // refused (PF1926)
    let with = crate::flat::run_on_flats(body, &edges, budget, cx)?;
    if with.is_empty() {
        return run_on(body, asks, opts, route, budget, cx);
    }
    // the first edge's start names a failed replacement, as an edge's end does at a run-out
    let Some(vertex) = edges
        .iter()
        .find_map(|e| body.edge(*e).map(|e| e.start().id()))
    else {
        return Ok(None);
    };
    let (flat, first) = match on_balance(
        budget,
        cx,
        |cx| crate::flat::flatten(body, &with, tol, cx),
        |_| 0,
    )? {
        Ok(flat) => flat,
        // a vertex would move past the tolerance, or an edge that is no line would be met again
        // (`flatten` keeps lines and circles only): the blend's refusal stands
        Err(cause) if matches!(cause.kind(), ErrorKind::Unsupported | ErrorKind::Refused) => {
            return Ok(None);
        }
        Err(cause) => return Err(InsertError::Flatten { vertex, cause }),
    };
    let Some(made) = run_on(&flat, asks, opts, route, budget, cx)? else {
        return Ok(None);
    };
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = made;
    let corners = crate::made_corner::traced(corners, &first);
    let changes = first.then(done.changes, &done.body, |o| o);
    Ok(Some(Blended::new(
        Done::new(done.body, changes, done.report),
        made,
        corners,
    )))
}

/// Whether a face at an end of an asked edge, not a face of that edge, shares an edge with a
/// face that is no plane: without one there is no [`narrow_end`]. A read of the topology and
/// the faces' kinds alone.
fn beside_a_curve(body: &Brep, asks: &[BlendAsk]) -> bool {
    let faces_of = |e: scx_brep::Edge<'_>| e.fins().map(|f| f.face).collect::<Vec<_>>();
    asks.iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e))
        .any(|e| {
            let own = faces_of(e);
            [e.start(), e.end()]
                .into_iter()
                .flat_map(|v| v.edges().flat_map(faces_of).collect::<Vec<_>>())
                .filter(|f| !own.contains(f))
                .filter_map(|f| body.face(f))
                .any(|f| {
                    f.loops()
                        .flat_map(scx_brep::Loop::uses)
                        .flat_map(|u| faces_of(u.edge()))
                        .filter(|&g| g != f.id())
                        .filter_map(|g| body.face(g))
                        .any(|g| !is_plane(g.surface()))
                })
        })
}

/// Whether a face of an asked edge has a rim that is no line as written, or a spline: without one there
/// is no [`RunOut::past_bulge`]. A read of the curves' kinds alone, each rim paid for.
fn beside_a_bend(
    body: &Brep,
    asks: &[BlendAsk],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    for e in asks.iter().flat_map(|a| &a.edges) {
        for f in body.edge(*e).into_iter().flat_map(scx_brep::Edge::fins) {
            for u in body.face(f.face).into_iter().flat_map(scx_brep::Face::uses) {
                crate::opening::pay(budget, cx.stop)?;
                let shape = u.edge().shape();
                if matches!(shape, EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)))
                {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// [`carry_on`] on a body whose faces about the edges are read as they are.
fn run_on(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    route: Route,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some((kind, each)) = asked(asks, opts) else {
        return Ok(None);
    };
    let planned = match route {
        Route::Swallowed => {
            crate::swallowed::plan(body, kind, &each, opts.chamfers_meet, budget, cx)?
        }
        Route::PastBulge => plan_past_bulge(body, kind, &each, budget, cx)?,
        Route::PinRetry | Route::NarrowEnd => plan(body, kind, &each, route, budget, cx)?,
    };
    let Some(plans) = planned else {
        return Ok(None);
    };
    let made = build(body, asks, &plans, route, budget, cx)?;
    // the pin's fall-through: a chosen run-out a step cannot build leaves the blend, capped in
    // the narrow face's plane, to answer (`Ok(None) | Err(_) => blend`), its result owing the
    // retry; past a bulging rim nothing else builds the blend, so its own refusal answers
    if made.is_none() && !matches!(route, Route::PinRetry | Route::PastBulge) {
        cx.scratch.owe(Owed::PinRetry, None);
    }
    Ok(made)
}

/// `body` with each of `plans` cut or filled in turn ([`run_on`]); `None` where a step gives
/// nothing.
fn build(
    body: &Brep,
    asks: &[BlendAsk],
    plans: &[RunOut],
    route: Route,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mark = cx.scratch.owed_mark();
    // each edge's blend definition, as the blend traces it, for the faces it makes
    let tolerance = cx.doc.resolution().approx();
    let mut blends = Vec::with_capacity(plans.len());
    for (i, ask) in asks.iter().enumerate() {
        for &e in &ask.edges {
            let Some(p) = plans.iter().find(|p| p.edge == e) else {
                // answered by the blend of the strip's other pick
                continue;
            };
            if p.strip.is_some() || p.definition == Definition::Lines {
                let Some(blend) = p.blend(body, cx) else {
                    return Ok(None);
                };
                blends.push((e, i, blend));
                continue;
            }
            let chain = match Chain::new(body, &[e]) {
                Ok(chain) => chain,
                Err(why) => {
                    failed(why, e, cx)?;
                    return Ok(None);
                }
            };
            let traced = match trace_on_rims(
                body,
                &chain,
                &ask.size,
                ask.section,
                tolerance,
                &crate::closed::Rims::new(body),
                budget,
                cx.stop,
            ) {
                Ok(t) => t,
                Err(why) => {
                    failed(why, e, cx)?;
                    return Ok(None);
                }
            };
            let Some(run) = traced.runs().first() else {
                return Ok(None);
            };
            blends.push((e, i, run.blend().clone()));
        }
    }
    let mut out = body.clone();
    let mut changes: Option<Changes> = None;
    // the next run-out is last
    let mut runs: Vec<RunOut> = plans.iter().rev().copied().collect();
    while let Some(p) = runs.pop() {
        if p.shared && built_already(&out, &p, budget, cx)? {
            continue;
        }
        // an earlier fill on the same line can have changed what stands behind this one
        let source = if p.cut_together || (p.concave && (p.has_stops() || p.shared)) {
            (body, None)
        } else {
            (&out, changes.as_ref())
        };
        let Some(done) = carried(&out, source, body, &p, budget, cx)? else {
            return Ok(None);
        };
        // a fill never welds a loose solid on: it ends with its picks short of that solid's
        // edge instead, or is not built
        if p.concave && solids(&done.body) < solids(&out) {
            let Some(short) = p.short_of_loose() else {
                return Ok(None);
            };
            // the pin's own retry: the welding fill is built, then built again shorter
            cx.scratch.owe(Owed::PinRetry, None);
            runs.push(short);
            continue;
        }
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, |o| o),
        });
        out = done.body;
    }
    let Some(changes) = changes else {
        return Ok(None);
    };
    // the faces the blends made: those holding the middle of each blend's face
    let mut made = Vec::new();
    let mut found = Vec::new();
    let faces: Vec<FaceId> = out.faces().map(scx_brep::Face::id).collect();
    for f in faces {
        for p in plans {
            match face_contains(&out, f, p.face_point, budget, cx.stop) {
                Ok(true) => {}
                Ok(false) => continue,
                Err(e) => {
                    failed(e, p.edge, cx)?;
                    continue;
                }
            }
            let Some((edge, ask, blend)) = blends.iter().find(|(e, _, _)| *e == p.edge) else {
                continue;
            };
            made.push(MadeFace {
                wedge: None,
                face: f,
                edge: *edge,
                chain: made.len(),
                ask: *ask,
                blend: crate::MadeBlend::Rolled(blend.clone()),
            });
            found.push(p.edge);
            break;
        }
    }
    // a blend whose face has an opening at its middle (a hole through the band): its faces are
    // those the prism left there, on the blend's surface
    for p in plans.iter().filter(|p| !found.contains(&p.edge)) {
        let Some((edge, ask, blend)) = blends.iter().find(|(e, _, _)| *e == p.edge) else {
            continue;
        };
        for f in out.faces().map(scx_brep::Face::id) {
            let new = changes.faces.origins(f).is_some_and(|from| {
                from.iter().next().is_some()
                    && from.iter().all(|o| matches!(o, Origin::Operand(..)))
            });
            if !new || made.iter().any(|m: &MadeFace| m.face == f) {
                continue;
            }
            match face_uv(&out, f, p.face_point, budget, cx.stop) {
                Ok(foot) if foot.gap <= tolerance => made.push(MadeFace {
                    wedge: None,
                    face: f,
                    edge: *edge,
                    chain: made.len(),
                    ask: *ask,
                    blend: crate::MadeBlend::Rolled(blend.clone()),
                }),
                Ok(_) => {}
                Err(e) => failed(e, p.edge, cx)?,
            }
        }
    }
    if made.is_empty() {
        return Ok(None);
    }
    let mut changes = own(changes, &made);
    // a strip taken whole is reported gone, with its record
    let Some(gone) = crate::swallowed::gone(body, plans, &changes, cx.doc.resolution()) else {
        return Ok(None);
    };
    if !gone.is_empty() {
        let mut draft = out.edit();
        for &(_, removed) in &gone {
            draft.note_removed(removed);
        }
        // the draft is this step's own: not finished, a defect
        let (noted, with) = draft
            .finish(cx.doc)
            .map_err(unfinished(cx.doc.resolution()))?;
        changes = changes.then(with, &noted, |o| o);
        out = noted;
    }
    // the pin's run-out, tried after the blend's refusal (RD47, PF1234); chosen up front it
    // owes nothing
    if route == Route::PinRetry {
        for m in &made {
            cx.scratch.owe(Owed::PinRetry, Some(Entity::Face(m.face)));
        }
    }
    let mut warnings = settle(&mut out, cx.scratch, mark);
    warnings.extend(crate::swallowed::warnings(plans, &gone));
    let report = Report::new(warnings, Vec::new(), Vec::new(), budget.charged());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    )))
}

/// The composed Booleans' changes as the blend's own: each made face is made from its edge (from
/// each of them, where it is recorded with several), what came of the prisms and pieces is new,
/// and their coincidences are dropped (the blend has no other operand).
pub(crate) fn own(c: Changes, made: &[MadeFace]) -> Changes {
    match own_by(c, made, |_| Ok::<(), core::convert::Infallible>(())) {
        Ok(c) => c,
        Err(never) => match never {},
    }
}

/// [`own`] for a caller with a budget and a stop: `pay` is told of each entry, each origin and each made face
/// before it is read.
///
/// # Errors
///
/// The one `pay` gives.
pub(crate) fn own_by<E>(
    c: Changes,
    made: &[MadeFace],
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Changes, E> {
    let mut c = c.map_operand_origins_by(|_, _, _| Ok(Vec::new()), &mut pay)?;
    let mut from: BTreeMap<FaceId, Vec<Origin>> = BTreeMap::new();
    for m in made {
        pay(1)?;
        from.entry(m.face).or_default().push(Origin::Edge(m.edge));
    }
    for (f, os) in &mut c.faces.created {
        pay(1)?;
        if let Some(from) = from.remove(f) {
            *os = Origins::new(from);
        }
    }
    Ok(c)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_testkit::bodies::made;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        f(&mut cx)
    }

    /// The edge passing nearest `q`, by points along each edge's curve.
    fn edge_at(body: &Brep, q: Point3) -> EdgeId {
        let mut best: Option<(f64, EdgeId)> = None;
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let (a, b) = (interval.min(), interval.max());
            for i in 0..=64 {
                let d = (curve.point(a + (b - a) * f64::from(i) / 64.0) - q).length();
                if best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, e.id()));
                }
            }
        }
        best.unwrap().1
    }

    /// An edge of `body`, for the reads that only name one in a failure.
    fn an_edge(body: &Brep) -> EdgeId {
        body.edges().next().unwrap().id()
    }

    fn subtract(a: &Brep, b: &Brep) -> Brep {
        with_cx(|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body)
    }

    /// The prism over the polygon `corners` (counter-clockwise) in `frame`'s (x, y) plane,
    /// `span` along its z.
    fn extruded(frame: &Frame, corners: &[[f64; 2]], span: [f64; 2]) -> Brep {
        let doc = Document::default();
        let region = Region::new(polygon(corners), vec![], doc.resolution()).unwrap();
        made::extrude(
            &region,
            frame,
            made::Span::new(mm(span[0]), mm(span[1])),
            &doc,
        )
        .unwrap()
        .body
    }

    /// A block 60 x 25 x 40 at (-30, 0, 0) less a groove of radius 10 about z through the
    /// origin, its top arc and both upright edges chamfered 0.5 (SolidCraft #12316). The top
    /// front edges either side of the groove lie on one line, y = 0, z = 40.
    fn chamfered_groove() -> Brep {
        let doc = Document::default();
        let at = Frame::new(Point3::new(-30.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let b = made::block(&at, [mm(60.0), mm(25.0), mm(40.0)], &doc)
            .unwrap()
            .body;
        let at = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
        let c = made::cylinder(&at, mm(10.0), mm(42.0), &doc).unwrap().body;
        let mut b = subtract(&b, &c);
        for q in [(0.0, 10.0, 40.0), (-10.0, 0.0, 20.0), (10.0, 0.0, 20.0)] {
            let e = edge_at(&b, Point3::new(q.0, q.1, q.2));
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Chamfer(Chamfer::Equal(mm(0.5))),
                section: Section::Chord,
            };
            b = with_cx(|cx| crate::blend(&b, &[ask], cx).unwrap().done.body);
        }
        b
    }

    /// The wedge of an edge from `start` to `end` with the faces' normals `x` and `y`.
    fn edge_wedge(start: Point3, end: Point3, along: Vec3) -> Wedge {
        Wedge {
            edge: an_edge(&leaning_box(0.0)),
            start,
            end,
            along,
            into: [Vec3::X; 2],
            normals: [Vec3::X, Vec3::Z],
            faces: [leaning_box(0.0).faces().next().unwrap().id(); 2],
            vertices: [leaning_box(0.0).vertices().next().unwrap().id(); 2],
            concave: false,
        }
    }

    /// `w` run the other way.
    fn reversed(w: &Wedge) -> Wedge {
        Wedge {
            start: w.end,
            end: w.start,
            along: w.along * -1.0,
            ..*w
        }
    }

    /// Two lines half apart whose directions differ by a rounding are half apart, whichever way the
    /// difference points (row `PF10213`); two that do turn from each other are read as skew.
    #[test]
    fn lines_parallel_but_for_a_rounding_keep_their_distance() {
        let near = |a: Apart, d: f64, within: f64, what: &str| {
            assert!(
                (a.least - d).abs() < within && (a.most - d).abs() < within,
                "{what}: {a:?} for {d}"
            );
        };
        let (p, q) = (Point3::ORIGIN, Point3::new(0.5, 0.0, 0.0));
        let u = Vec3::new(0.0, 1.0, 0.0);
        for tilt in [0.0, 1e-13, 5e-12, 5e-11, 9e-10] {
            for (x, z) in [(1.0, 0.0), (0.0, 1.0), (0.6, 0.8), (-0.8, 0.6)] {
                let v = Vec3::new(tilt * x, 1.0, tilt * z);
                near(Apart::lines(p, u, q, v), 0.5, 1e-12, "in or out of plane");
                near(Apart::lines(p, u, q, v * -1.0), 0.5, 1e-12, "opposed");
            }
        }
        // half apart along the square to both, the second turned by `tilt` and starting far along
        // the first, neither along an axis
        let u = Vec3::new(1.0, 2.0, 3.0) * (1.0 / 14.0_f64.sqrt());
        let m = Vec3::new(3.0, 0.0, -1.0) * (1.0 / 10.0_f64.sqrt());
        for tilt in [
            0.0, 1e-12, 1e-11, 1e-10, 9e-10, 1.1e-9, 2e-9, 1e-8, 1e-7, 1e-6,
        ] {
            let v = u + u.cross(m) * tilt;
            for along in [-1000.0, -70.0, 0.0, 70.0, 1000.0] {
                let q = p + m * 0.5 + u * along;
                near(Apart::lines(p, u, q, v), 0.5, 1e-11, "along the square");
                near(Apart::lines(q, v, p, u), 0.5, 1e-11, "the other first");
            }
        }
        // square to each other, the second 0.3 above the first
        let (y, x) = (Vec3::Y, Vec3::X);
        let q = Point3::new(2.0, 5.0, 0.3);
        near(Apart::lines(p, y, q, x), 0.3, 1e-15, "square");
    }

    /// Just past the angle of parallel lines, the gap lies across the square to both as much as
    /// along it, so the square must not turn: the distance is that of the stored directions at 65
    /// digits, for the lines in either order and either way round (t2's figures).
    #[test]
    fn lines_just_past_parallel_have_the_distance_of_their_directions() {
        let u = Vec3::new(
            -0.612_908_000_359_300_9,
            -0.301_001_940_862_380_1,
            0.730_576_221_001_370_5,
        );
        let v = Vec3::new(
            -0.612_908_000_020_726_4,
            -0.301_001_941_808_064_55,
            0.730_576_220_895_785_7,
        );
        let (p, q) = (Point3::ORIGIN, Point3::new(100.0, 0.0, 0.0));
        assert!(!parallel(u, v) && !parallel(u, v * -1.0));
        for (a, b) in [(u, v), (u * -1.0, v), (u, v * -1.0)] {
            for d in [Apart::lines(p, a, q, b), Apart::lines(q, b, p, a)] {
                for d in [d.least, d.most] {
                    assert!((d - 71.552_064_091_663_11).abs() < 1e-12, "{d}");
                }
            }
        }
    }

    /// `a` and `c` with either first and either run the other way.
    fn every_order(a: &Wedge, c: &Wedge) -> [[Wedge; 2]; 8] {
        let (ra, rc) = (reversed(a), reversed(c));
        [
            [*a, *c],
            [*c, *a],
            [ra, *c],
            [*c, ra],
            [*a, rc],
            [rc, *a],
            [ra, rc],
            [rc, ra],
        ]
    }

    /// Two edges whose angle is the limit's to a rounding: the square from the first to the second
    /// is one step past it, the other way on it. They are skew in every order, 0.835 apart, and so
    /// not clear of each other at reaches of 0.9; read as parallel they would be, 1 apart.
    #[test]
    fn edges_at_the_limit_of_parallel_decide_alike_in_every_order() {
        let straight = |start: Point3, end: Point3| {
            let (_, along) = (end - start).length_and_unit().unwrap();
            edge_wedge(start, end, Vec3::from(along))
        };
        let a = straight(Point3::ORIGIN, Point3::new(60.0, 80.0, 0.0));
        let c = straight(
            Point3::new(-0.8, 0.6, 0.0),
            Point3::new(
                59.199_999_956_000_006,
                80.600_000_033,
                8.351_646_829_468_425e-8,
            ),
        );
        // the case is the rounding: one square is past the limit, the other is not
        assert!(square_to(a.along, c.along).length() > ONE_PRISM_ANGLE);
        assert!(square_to(c.along, a.along).length() <= ONE_PRISM_ANGLE);
        for [m, n] in every_order(&a, &c) {
            assert!(!parallel(m.along, n.along));
            let apart = Apart::edges([&m, &n]);
            for d in [apart.least, apart.most] {
                assert!((d - 0.835_164_682_946_842_5).abs() < 1e-14, "{apart:?}");
            }
            assert!(
                apart.least <= 0.9 + 1.01e-7,
                "clear in one order: {apart:?}"
            );
        }
    }

    /// Two edges parallel within the angle, but parting along their length, are read the same with
    /// either first and either way round, and what they decide holds at all their ends: not clear
    /// of each other and not one prism where only one end says so.
    #[test]
    fn edges_that_part_decide_alike_in_every_order() {
        let v = Vec3::new(9e-10, -1.0, 0.0);
        let a = edge_wedge(Point3::ORIGIN, Point3::new(0.0, 40.0, 0.0), Vec3::Y);
        let tolerance = 1.01e-7;
        for (x, grouped) in [(0.5, false), (6e-8, false), (1e-9, true)] {
            let from = Point3::new(x, 100.0, 0.0);
            let c = edge_wedge(from, from + v * 40.0, v);
            let first = Apart::edges([&a, &c]);
            assert!(first.most - first.least > 1e-9);
            for [m, n] in every_order(&a, &c) {
                let apart = Apart::edges([&m, &n]);
                assert!((apart.least - first.least).abs() < 1e-15);
                assert!((apart.most - first.most).abs() < 1e-15);
                assert_eq!(
                    one_prism([&m, &n], [1.0; 2], apart, tolerance),
                    grouped,
                    "{x}"
                );
            }
        }
        // side by side over 30 of their 40: read there, not at the far ends
        let from = Point3::new(0.5, 50.0, 0.0);
        let c = edge_wedge(from, from + v * 40.0, v);
        for [m, n] in every_order(&a, &c) {
            let apart = Apart::side_by_side([&m, &n]);
            assert!((apart.least - (0.5 + 9e-9)).abs() < 1e-12, "{apart:?}");
            assert!((apart.most - (0.5 + 3.6e-8)).abs() < 1e-12, "{apart:?}");
        }
    }

    /// The pin's `an_opening_across_the_contact_line_between_whole_millimetres_is_found`
    /// (#25123, pin 303f928276): the contact line 1 in from an 18 x 10 x 10 box's top front
    /// edge, from x = 1 to 17, lies on the top face whole; a band as wide as the face (its
    /// line on the face's far edge, 10 in) fits, as on the face; one 0.1 wider does not. With
    /// a 0.2 pocket across the line at x 8.4 to 8.6, between the whole millimetres the pin
    /// once tried it at, the face holds every whole millimetre of the line but not the line.
    #[test]
    fn an_opening_across_the_contact_line_between_whole_millimetres_is_found() {
        let doc = Document::default();
        let b = made::block(&Frame::WORLD, [mm(18.0), mm(10.0), mm(10.0)], &doc)
            .unwrap()
            .body;
        let top = |b: &Brep| {
            b.faces()
                .find(|f| match f.surface() {
                    Surface::Plane(s) => {
                        Vec3::from(s.normal(Point2::ORIGIN)).z.abs() > 0.9
                            && (s.frame().origin().z - 10.0).abs() < 1e-9
                    }
                    _ => false,
                })
                .unwrap()
                .id()
        };
        let into = Vec3::new(0.0, 1.0, 0.0);
        let holds = |b: &Brep, reach: f64| {
            let line = [
                Point3::new(1.0, reach, 10.0),
                Point3::new(17.0, reach, 10.0),
            ];
            with_cx(|cx| {
                let mut budget = cx.budget();
                band_inside(b, an_edge(b), top(b), line, into, &mut budget, cx).unwrap()
            })
        };
        assert!(holds(&b, 1.0));
        assert!(holds(&b, 10.0));
        assert!(!holds(&b, 10.1));
        let at = Frame::new(Point3::new(8.4, 0.5, 9.0), Vec3::Z, Vec3::X).unwrap();
        let pocket = made::block(&at, [mm(0.2), mm(1.0), mm(2.0)], &doc)
            .unwrap()
            .body;
        let cut = subtract(&b, &pocket);
        for x in 1..=17 {
            let p = Point3::new(f64::from(x), 1.0, 10.0);
            let mut budget = Budget::unlimited();
            assert!(
                face_contains(&cut, top(&cut), p, &mut budget, &Stop::new()).unwrap(),
                "{x}"
            );
        }
        assert!(!holds(&cut, 1.0));
    }

    /// The run-out plan of the groove's top front edges (the pin's
    /// `collinear_edges_share_a_run_out_only_as_one_prism`): one prism for the two at one
    /// size; none for two sizes, or where the front face right of the groove's middle is
    /// tilted 30 degrees about their line (the two prisms would cut into each other's band),
    /// though each alone has one.
    #[test]
    fn collinear_edges_share_a_run_out_only_as_one_prism() {
        let flat = chamfered_groove();
        let tan = scx_num::fmath::tan(30.0_f64.to_radians());
        // in x = 0 the plane (y, z), run along x to 31
        let side = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let wedge = extruded(
            &side,
            &[[0.0, 40.0], [-1.0, 40.0], [-1.0, -1.0], [41.0 * tan, -1.0]],
            [0.0, 31.0],
        );
        let tilted = subtract(&chamfered_groove(), &wedge);
        let planned = |b: &Brep, at: &[Point3], each: &[f64]| {
            let asked: Vec<(EdgeId, f64)> = at
                .iter()
                .zip(each)
                .map(|(&q, &d)| (edge_at(b, q), d))
                .collect();
            with_cx(|cx| {
                let mut budget = cx.budget();
                plan(b, Kind::Chamfer, &asked, Route::PinRetry, &mut budget, cx)
                    .unwrap()
                    .map(|p| p.len())
            })
        };
        let (l, r) = (Point3::new(-20.0, 0.0, 40.0), Point3::new(20.0, 0.0, 40.0));
        assert_eq!(planned(&flat, &[l, r], &[0.5, 0.5]), Some(2));
        assert_eq!(planned(&flat, &[l, r], &[0.5, 0.4]), None);
        assert_eq!(planned(&flat, &[r], &[0.4]), Some(1));
        assert_eq!(planned(&tilted, &[l], &[0.5]), Some(1));
        assert_eq!(planned(&tilted, &[r], &[0.5]), Some(1));
        assert_eq!(planned(&tilted, &[l, r], &[0.5, 0.5]), None);
    }

    /// A slab through `origin` along the normal `x × y`, between levels -10 and 0.
    fn slab(origin: Point3, x: Vec3, y: Vec3) -> Slab {
        Slab {
            origin,
            x,
            y,
            rect: [[-50.0, -50.0], [50.0, -50.0], [50.0, 50.0], [-50.0, 50.0]],
            levels: [-10.0, 0.0],
            shift: x.cross(y) * 10.0,
        }
    }

    /// The cube of 10 at the origin turned about x so that its top edge leans `lean` across z.
    fn leaning_box(lean: f64) -> Brep {
        let doc = Document::default();
        let b = made::block(&Frame::WORLD, [mm(10.0); 3], &doc)
            .unwrap()
            .body;
        if lean == 0.0 {
            return b;
        }
        let turn =
            Affine::rotation(Point3::ORIGIN, Vec3::X, scx_num::fmath::asin(lean / 10.0)).unwrap();
        let mut d = b.edit();
        d.transform(&turn, &doc).unwrap();
        d.finish(&doc).unwrap().0
    }

    /// The pin's `a_box_is_a_prism_along_its_edges_and_not_askew`.
    #[test]
    fn a_box_is_a_prism_along_its_edges_and_not_askew() {
        let b = leaning_box(0.0);
        let is = |s: &Slab| {
            with_cx(|cx| slab_is_prism(&b, s, an_edge(&b), &mut cx.budget(), cx).unwrap())
        };
        // along z: four walls straight, the top and bottom at the slab's two levels
        let along_z = slab(Point3::new(0.0, 0.0, 10.0), Vec3::X, Vec3::Y);
        assert!(is(&along_z));
        // tilted between x and z: the walls stray across it, the caps are not square to it
        let h = 0.5_f64.sqrt();
        let askew = slab(Point3::new(10.0, 0.0, 10.0), Vec3::Y, Vec3::new(-h, 0.0, h));
        assert!(!is(&askew));
        // along z, but levels that miss the box's top and bottom: not this slab's prism
        let shifted = slab(Point3::new(0.0, 0.0, 12.0), Vec3::X, Vec3::Y);
        assert!(!is(&shifted));
    }

    /// Row `PF1926` (the pin's `slab_is_prism` reads a cap through `plane_normal`, a face
    /// planar within the approximation tolerance): the cube of 10 with its top and bottom
    /// written as the NURBS images of their planes is a prism along z as the cube is, and
    /// still not along a tilted slab. Main read such caps as not planes.
    #[test]
    fn caps_written_as_nurbs_planes_are_read_as_their_planes() {
        let b = leaning_box(0.0);
        let doc = Document::default();
        let mut draft = b.clone().into_draft();
        let mut n = 0;
        for f in b.faces() {
            let Surface::Plane(p) = f.surface() else {
                continue;
            };
            if Vec3::from(p.frame().z()).z.abs() < 0.5 {
                continue;
            }
            let over = f.uv_box().unwrap();
            let over = scx_num::extent2d::Extent2d::from_bounds(
                over.x_min(),
                over.y_min(),
                over.x_max(),
                over.y_max(),
            )
            .unwrap();
            let image = f.surface().to_nurbs(&over).unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
            n += 1;
        }
        assert_eq!(n, 2);
        let capped = draft.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let is = |s: &Slab| {
            with_cx(|cx| slab_is_prism(&capped, s, an_edge(&capped), &mut cx.budget(), cx).unwrap())
        };
        assert!(is(&slab(Point3::new(0.0, 0.0, 10.0), Vec3::X, Vec3::Y)));
        let h = 0.5_f64.sqrt();
        assert!(!is(&slab(
            Point3::new(10.0, 0.0, 10.0),
            Vec3::Y,
            Vec3::new(-h, 0.0, h)
        )));
    }

    /// The pin's `a_leaning_box_is_a_prism_only_within_its_own_tolerance`: leaning a
    /// thousandth of the zone, its walls moved along z still meet within it; leaning fifty
    /// zones, its walls moved past the face by the slab's depth would open a wider gap.
    #[test]
    fn a_leaning_box_is_a_prism_only_within_its_own_tolerance() {
        let along_z = slab(Point3::new(0.0, 0.0, 10.0), Vec3::X, Vec3::Y);
        let zone = Document::default().resolution().zone().mm();
        assert!(zone > 0.0 && zone < 1e-3, "{zone}");
        let is = |lean: f64| {
            let b = leaning_box(lean);
            with_cx(|cx| slab_is_prism(&b, &along_z, an_edge(&b), &mut cx.budget(), cx).unwrap())
        };
        assert!(is(zone * 1e-3));
        assert!(!is(zone * 50.0));
    }

    /// The failures put in the steps of calls: the call's stop (by address, so the tests beside
    /// it run as they are), the steps to let through first, and the failure.
    static INJECT: std::sync::Mutex<Vec<(usize, usize, RunOutWhy)>> =
        std::sync::Mutex::new(Vec::new());

    /// `made`, or the failure asked for this step of the call `stop` is of ([`INJECT`]).
    pub(crate) fn injected<T>(made: Result<T, RunOutWhy>, stop: &Stop) -> Result<T, RunOutWhy> {
        let mut asked = INJECT.lock().unwrap();
        let key = std::ptr::from_ref(stop) as usize;
        let Some(i) = asked.iter().position(|(k, _, _)| *k == key) else {
            return made;
        };
        if asked[i].1 == 0 {
            return Err(asked.remove(i).2);
        }
        asked[i].1 -= 1;
        made
    }

    /// `f` in a call whose step number `at` fails with `why`, and whether the call owes the
    /// pin's carry-on. The step is reached.
    pub(crate) fn failing<T>(
        at: usize,
        why: RunOutWhy,
        f: impl FnOnce(&mut Cx<'_>) -> T,
    ) -> (T, bool) {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let key = std::ptr::from_ref(&stop) as usize;
        INJECT.lock().unwrap().push((key, at, why));
        let mark = scratch.owed_mark();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = f(&mut cx);
        let left = {
            let mut asked = INJECT.lock().unwrap();
            let n = asked.len();
            asked.retain(|(k, _, _)| *k != key);
            n - asked.len()
        };
        assert_eq!(left, 0, "step {at} was not reached");
        let owes = scratch
            .take_owed(mark)
            .iter()
            .any(|o| o.owed == Owed::PinRetry);
        (out, owes)
    }

    /// A Boolean's, a prism's, a face move's and a draft move's defect, and a refusal of each.
    fn faults() -> [[RunOutWhy; 2]; 4] {
        use scx_boolean::{BooleanDefect, BooleanError, BooleanRefusal};
        use scx_brep::{Operand, TransformError};
        use scx_local::{LocalDefect, LocalError, LocalRefusal};
        let face = made::block(&Frame::WORLD, [mm(1.0); 3], &Document::default())
            .unwrap()
            .body
            .faces()
            .next()
            .unwrap()
            .id();
        [
            [
                BooleanError::Defect(BooleanDefect::NoFaceBox {
                    operand: Operand::from_raw(0),
                    face,
                })
                .into(),
                BooleanError::Refused(BooleanRefusal::OtherDocument {
                    operand: Operand::from_raw(0),
                })
                .into(),
            ],
            [
                scx_make::MakeError::Defect(scx_make::Defect::Interval).into(),
                scx_make::MakeError::Refused(scx_make::Refusal::NoRegions).into(),
            ],
            [
                LocalError::Defect(LocalDefect::Boundary).into(),
                LocalError::Refused(LocalRefusal::NoFaces).into(),
            ],
            // the defect a surface's own, wrapped
            [
                TransformError::Surface {
                    face,
                    cause: scx_surface::SurfaceError::Defect { reason: "injected" },
                }
                .into(),
                TransformError::MapSingular.into(),
            ],
        ]
    }

    fn is_defect<T: core::fmt::Debug>(got: &Result<T, InsertError>, on: EdgeId, why: &RunOutWhy) {
        assert!(
            matches!(got, Err(InsertError::RunOutDefect { edge, cause })
                if *edge == on && **cause == *why),
            "{got:?} for {why:?}"
        );
        assert_eq!(got.as_ref().unwrap_err().kind(), ErrorKind::Defect);
    }

    /// Half a ring (radii 6 and 11, 12 high, x <= 0) with a 3 x 5 tab on its end: the tab's
    /// top end edge chamfered 4 runs on past its narrow side into the inner wall (row `PF4912`).
    fn half_ring_with_tab() -> Brep {
        let doc = Document::default();
        let cylinder = |r: f64| {
            made::cylinder(&Frame::WORLD, mm(r), mm(12.0), &doc)
                .unwrap()
                .body
        };
        let block = |at: [f64; 3], size: [f64; 3]| {
            let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
            made::block(&at, size.map(mm), &doc).unwrap().body
        };
        let ring = subtract(&cylinder(11.0), &cylinder(6.0));
        let half = subtract(&ring, &block([0.0, -12.0, 0.0], [12.0, 24.0, 12.0]));
        let tab = block([0.0, 6.0, 0.0], [3.0, 5.0, 12.0]);
        with_cx(|cx| boolean(&half, &tab, BooleanOp::Union, cx).unwrap().body)
    }

    /// t2's review 1222bM: a defect in the prism or either Boolean of a run-out chosen up front
    /// is the whole call's answer with its cause, never the blend's in its place and never a
    /// spent budget. A refusal of the same step leaves the blend to answer, as the pin, the
    /// call owing the carry-on: the same body, its chamfer run on into the wall by the blend's own
    /// end (row `PF7133`).
    #[test]
    fn a_defect_in_a_step_of_a_run_out_is_the_blends_answer() {
        let b = half_ring_with_tab();
        let edge = edge_at(&b, Point3::new(3.0, 8.5, 12.0));
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Chamfer(Chamfer::Equal(mm(4.0))),
            section: Section::Chord,
        };
        let chamfer = |cx: &mut Cx<'_>| crate::blend(&b, std::slice::from_ref(&ask), cx);
        let volume = |got: Result<Blended, InsertError>| {
            let body = got.unwrap().done.body;
            let accuracy = scx_mass::RelAccuracy::new(1e-12).unwrap();
            with_cx(|cx| {
                scx_mass::volume(
                    &body,
                    accuracy,
                    cx.scratch,
                    &mut Budget::unlimited(),
                    cx.stop,
                )
            })
            .unwrap()
            .value
        };
        let run_out = volume(with_cx(chamfer));
        let [boolean, make, ..] = faults();
        // the prism, its part of the body, the cut
        for (at, [defect, refusal]) in [(0, make), (1, boolean.clone()), (2, boolean)] {
            let (got, _) = failing(at, defect.clone(), chamfer);
            is_defect(&got.map(|_| ()), edge, &defect);
            let (got, owes) = failing(at, refusal, chamfer);
            // a finished body's owings are in its report
            let owes = owes
                || got.as_ref().is_ok_and(|made| {
                    let told = &made.done.report.warnings;
                    told.iter().any(|w| {
                        matches!(
                            w.kind,
                            scx_brep::op::WarningKind::Sampled {
                                owed: Owed::PinRetry
                            }
                        )
                    })
                });
            let blend = volume(got);
            assert!(
                (blend - run_out).abs() < 1e-9 * run_out,
                "step {at}: {blend} against {run_out}"
            );
            assert!(owes, "step {at}");
        }
    }

    /// Row `PF7422`: a step of a swallowed chain's prisms refused leaves the blend to answer, as the
    /// pin (RD110), and the built body says so: it owes [`Owed::PinRetry`]. Built by its own prisms
    /// it owes nothing, and a defect in a step is the answer, with no other route tried.
    #[test]
    fn a_swallowed_chain_a_step_refuses_owes_the_retry() {
        // a cube of 20, one upright cut 0.2 back: its top's front, cut and right edges
        let b = extruded(
            &Frame::WORLD,
            &[
                [0.0, 0.0],
                [19.8, 0.0],
                [20.0, 0.2],
                [20.0, 20.0],
                [0.0, 20.0],
            ],
            [0.0, 20.0],
        );
        let edges: Vec<EdgeId> = [[10.0, 0.0, 20.0], [19.9, 0.1, 20.0], [20.0, 10.0, 20.0]]
            .map(|p| edge_at(&b, Point3::new(p[0], p[1], p[2])))
            .to_vec();
        let ask = BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        };
        let round = |cx: &mut Cx<'_>| crate::blend(&b, std::slice::from_ref(&ask), cx);
        let told = |made: &Blended| {
            made.done.report.warnings.iter().any(|w| {
                matches!(
                    w.kind,
                    scx_brep::op::WarningKind::Sampled {
                        owed: Owed::PinRetry
                    }
                )
            })
        };
        let volume = |body: &Brep| {
            let accuracy = scx_mass::RelAccuracy::new(1e-12).unwrap();
            with_cx(|cx| {
                scx_mass::volume(
                    body,
                    accuracy,
                    cx.scratch,
                    &mut Budget::unlimited(),
                    cx.stop,
                )
            })
            .unwrap()
            .value
        };
        let own = with_cx(round).unwrap();
        assert!(!told(&own), "{:?}", own.done.report.warnings);
        let want = volume(&own.done.body);
        let [boolean, make, ..] = faults();
        // the first pick's prism, its part of the body, the cut
        for (at, [defect, refusal]) in [(0, make), (1, boolean.clone()), (2, boolean)] {
            let (got, _) = failing(at, defect.clone(), round);
            assert!(
                matches!(&got, Err(InsertError::RunOutDefect { edge, cause })
                    if edges.contains(edge) && **cause == defect),
                "step {at}: {:?}",
                got.map(|_| ())
            );
            let (got, _) = failing(at, refusal, round);
            let got = got.unwrap();
            assert!(told(&got), "step {at}: {:?}", got.done.report.warnings);
            let v = volume(&got.done.body);
            assert!(
                (v - want).abs() < 1e-9 * want,
                "step {at}: {v} against {want}"
            );
        }
    }

    /// An L of 10 along y, its concave edge at x 4, z 4, and that edge's chamfer of 1 as a
    /// run-out.
    fn ell_run_out() -> (Brep, RunOut) {
        let doc = Document::default();
        let block = |size: [f64; 3]| made::block(&Frame::WORLD, size.map(mm), &doc).unwrap().body;
        let ell = with_cx(|cx| {
            let (a, b) = (block([20.0, 10.0, 4.0]), block([4.0, 10.0, 20.0]));
            boolean(&a, &b, BooleanOp::Union, cx).unwrap().body
        });
        let e = edge_at(&ell, Point3::new(4.0, 5.0, 4.0));
        let p = with_cx(|cx| {
            let w = wedge(&ell, e, 1.0, &mut cx.budget(), cx).unwrap().unwrap();
            assert!(w.concave);
            one(&w, Kind::Chamfer, 1.0).unwrap()
        });
        (ell, p)
    }

    /// The L of [`ell_run_out`] with each end split from the concave edge to the far side, in two
    /// pieces that hold each other's side edge. As planes, or as one net split, the pieces are of
    /// one surface and either part is carried on. With only the piece round the corner a net, they
    /// are not known for one, nothing says which part to carry, and none is, for either order of the
    /// edge's faces.
    #[test]
    fn where_both_end_faces_hold_the_others_edge_nothing_is_carried() {
        let doc = Document::default();
        // the end faces, across y, that reach the corner at x = 0, written as nets
        let netted = |b: &Brep| {
            let ends: Vec<FaceId> = b
                .faces()
                .filter(|f| {
                    let mut at = f.uses().map(|u| u.start().point());
                    f.inner_point()
                        .is_some_and(|q| q.y < 1e-9 || q.y > 10.0 - 1e-9)
                        && at.any(|q| q.x < 1e-9)
                })
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(ends.len(), 2);
            scx_bodyq::nurbs_twin_of(b, &ends).unwrap().body
        };
        // over x from 4, above the line from (4, 4) through (20, 2)
        let corners = [[4.0, 4.0], [36.0, 0.0], [36.0, 40.0]];
        let region = Region::new(polygon(&corners), Vec::new(), doc.resolution()).unwrap();
        let (down, x) = (Vec3::new(0.0, -1.0, 0.0), Vec3::new(1.0, 0.0, 0.0));
        let frame = Frame::new(Point3::new(0.0, 20.0, 0.0), down, x).unwrap();
        let wedge_of = made::extrude(&region, &frame, made::Span::new(mm(0.0), mm(30.0)), &doc)
            .unwrap()
            .body;
        let split = |b: &Brep| {
            with_cx(|cx| scx_boolean::imprint(b, &wedge_of, scx_boolean::Imprint::Edges, cx))
                .unwrap()
                .body
        };
        let (ell, _) = ell_run_out();
        for (b, want) in [
            (split(&ell), Carried::Either),
            (split(&netted(&ell)), Carried::Either),
            (netted(&split(&ell)), Carried::Neither),
        ] {
            let e = edge_at(&b, Point3::new(4.0, 5.0, 4.0));
            let p = with_cx(|cx| {
                let w = wedge(&b, e, 1.0, &mut cx.budget(), cx).unwrap().unwrap();
                one(&w, Kind::Chamfer, 1.0).unwrap()
            });
            // both pieces hold, on every one of the three
            for v in b.edge(e).unwrap().ends() {
                let mut others: Vec<EdgeId> = b
                    .vertex(v)
                    .unwrap()
                    .edges()
                    .map(scx_brep::Edge::id)
                    .collect();
                others.retain(|&x| x != e);
                others.sort_unstable();
                others.dedup();
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let holds = crate::free_cap::holding_ends(&b, &others, p.faces, &mut budget, &stop);
                assert_eq!(holds.unwrap(), Some([true; 2]), "{want:?}");
            }
            let turned = RunOut {
                faces: [p.faces[1], p.faces[0]],
                normals: [p.normals[1], p.normals[0]],
                ..p
            };
            for p in [&p, &turned] {
                assert_eq!(
                    with_cx(|cx| part_carried(&b, p, &mut cx.budget(), cx)).unwrap(),
                    want
                );
            }
        }
    }

    /// t2's review 1222cZ: the same of a concave edge's fill by the slab behind a face. A defect
    /// making the slab, taking the part within it, moving that part (a surface's own defect,
    /// inside the move's), or making and cutting the prism ends the fill with its cause; a
    /// refusal goes on to the next slab or to the moved faces, owing the carry-on.
    #[test]
    fn a_defect_in_a_step_of_a_slab_fill_is_its_answer() {
        let (ell, p) = ell_run_out();
        let filled = |cx: &mut Cx<'_>| carried(&ell, (&ell, None), &ell, &p, &mut cx.budget(), cx);
        assert!(with_cx(filled).unwrap().is_some());
        let [boolean, make, _, transform] = faults();
        // the slab, the part within it, that part moved, the prism, the prism within it
        for (at, [defect, refusal]) in [
            (0, make.clone()),
            (1, boolean.clone()),
            (2, transform),
            (3, make),
            (4, boolean),
        ] {
            let (got, _) = failing(at, defect.clone(), filled);
            is_defect(&got.map(|_| ()), p.edge, &defect);
            let (got, owes) = failing(at, refusal, filled);
            assert!(got.unwrap().is_some(), "step {at}");
            assert!(owes, "step {at}");
        }
        // the moved part itself: refused, the slab gives nothing, and the moved faces answer
        let (slab, behind) =
            with_cx(|cx| backing_slab(&ell, &p, Carried::Either, &mut cx.budget(), cx))
                .unwrap()
                .unwrap();
        let [.., [defect, refusal]] = faults();
        let slabbed = |cx: &mut Cx<'_>| slab_fill(&p, &slab, &behind, None, &mut cx.budget(), cx);
        assert!(with_cx(slabbed).unwrap().is_some());
        let (got, _) = failing(0, defect.clone(), slabbed);
        is_defect(&got.map(|_| ()), p.edge, &defect);
        let (got, owes) = failing(0, refusal, slabbed);
        assert!(got.unwrap().is_none() && owes);
    }

    /// The same of a concave edge's fill by its faces moved out: a defect moving a face, making
    /// the prism or in a Boolean ends it; a refusal goes on to the next face, or gives nothing,
    /// owing the carry-on.
    #[test]
    fn a_defect_in_a_step_of_a_moved_faces_fill_is_its_answer() {
        let (ell, p) = ell_run_out();
        let e = p.edge;
        let fill =
            |cx: &mut Cx<'_>| moved_faces_fill(&ell, &p, Carried::Either, &mut cx.budget(), cx);
        assert!(with_cx(fill).unwrap().is_some());
        let [boolean, make, moved, _] = faults();
        // each face moved, the prism, the prism within it, the two united
        for (at, [defect, refusal], gives) in [
            (0, moved.clone(), true),
            (1, make.clone(), false),
            (2, boolean.clone(), true),
            (3, moved, true),
            (4, make, false),
            (5, boolean.clone(), true),
            (6, boolean, false),
        ] {
            let (got, _) = failing(at, defect.clone(), fill);
            is_defect(&got.map(|_| ()), e, &defect);
            let (got, owes) = failing(at, refusal, fill);
            assert_eq!(got.unwrap().is_some(), gives, "step {at}");
            assert!(owes, "step {at}");
        }
    }
}
