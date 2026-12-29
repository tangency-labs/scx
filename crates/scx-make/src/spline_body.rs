// Written for solidcorex. Apache-2.0.
//! A body of faces the caller lays out: faces on any surface kinds (B-spline ones among them),
//! bounded by edges on any curve kinds (B-spline ones among them), shared between the faces
//! that meet there, assembled as a solid or a sheet (88 `PT700`).
//!
//! The pin makes such bodies from a STEP file's faces and edges; its make entries
//! (`create_skin_primitive`, `create_skin_from_faces`) loft them. This entry is the
//! constructor form: the caller states the topology (which edges each face's loops run
//! through, in which sense) and the geometry, and nothing is inferred. Unlike the readers'
//! assembly (`scx_step::assemble`: seams added, faces turned, gaps raised), nothing is
//! healed: an input that does not make a valid body is refused.
//!
//! - **Topology as given.** Every point is a vertex, every edge is made once and shared by the
//!   uses that name it. Each loop runs counter-clockwise about its surface's natural normal
//!   (the first loop the outer one), as [`Draft::exact_loops`] takes them. A closed
//!   surface's seam is an edge like any other, used twice by its face.
//! - **Pcurves.** Each use's pcurve is the closed form where there is one; elsewhere (a
//!   B-spline edge or face) it is fitted by the step-5 fitter ([`Draft::fitted_loops`]), with
//!   its certified gap recorded on the use where it is past the zone. No pcurve is sampled.
//!   A use the face states ([`SplineFace::pcurves`]) takes that pcurve instead: an iso line
//!   of a B-spline net the caller built, or the line a collapsed edge
//!   ([`SplineBody::collapsed`]) stands on where the net closes to a point.
//! - **Seams on a B-spline surface.** A B-spline surface whose ends are proved one curve
//!   takes the domain's length as its period there ([`NurbsSurface::with_periods`]), so its
//!   seam's two uses and a rim across its cut are placed by whole periods as on an analytic
//!   kind (88 `PT700c`). A seam on a surface not proved closed has no second copy to go to.
//! - **Sides.** In a solid, each face's [`SplineFace::front`] says which side of the surface
//!   is outside: [`Sense::Forward`] when the natural normal points out. Each connected piece
//!   is one solid. In a sheet each connected piece is one shell with the outside on both sides.
//! - **Radial edges.** An edge more than two uses run along (a solid touching itself along
//!   a line, as [`sew_touching`](crate::sew_touching) lays out) gets its fins listed
//!   counter-clockwise about its direction ([`scx_boolean::order_fins`], as the Boolean's
//!   build does) before `finish` checks that order; any other edge is used twice.
//! - **Checked by `finish`.** The structure and geometry checks of [`Draft::finish`] run on
//!   the result, the certified orientation of each closed shell among them: a refusal there
//!   is the input's ([`SplineBodyFault::Unfinished`]).

use core::fmt;
use std::collections::BTreeSet;
use std::sync::Arc;

use scx_base::union_find;
use scx_bodyq::PointClass;
use scx_boolean::{BooleanError, order_fins};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, FinishCause, Given,
    PcurveWriteError, RegionId, ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2};
use scx_num::budget::Budget;
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;

use crate::Made;
use crate::error::MakeError;

/// An edge of a [`SplineBody`]: `curve` over `interval`, from point `ends[0]` to point
/// `ends[1]` (indices into [`SplineBody::points`]; one index twice for a closed edge).
#[derive(Debug, Clone, PartialEq)]
pub struct SplineEdge {
    /// The curve, of any kind.
    pub curve: Curve,
    /// The piece of it the edge runs over, in the curve's direction.
    pub interval: Extent1d,
    /// The points at its start and end.
    pub ends: [usize; 2],
    /// Its recorded accuracy where it is off a face it bounds past the resolution (a curve
    /// fitted through points on the face); `None` for one on its faces.
    pub accuracy: Option<Arc<Recorded>>,
}

/// A face of a [`SplineBody`].
#[derive(Debug, Clone, PartialEq)]
pub struct SplineFace {
    /// The surface, of any kind.
    pub surface: Surface,
    /// Which side is outside, for a solid: [`Sense::Forward`] when the surface's natural
    /// normal points out. A sheet's faces have the outside on both sides and ignore it.
    pub front: Sense,
    /// Its loops, the outer one first: each a ring of edges (indices into
    /// [`SplineBody::edges`]) and the sense each is run in, counter-clockwise about the
    /// surface's natural normal. A loop names a collapsed edge by `edges.len() + k` for
    /// [`SplineBody::collapsed`]`[k]`.
    pub loops: Vec<Vec<(usize, Sense)>>,
    /// The pcurves of uses the caller states, each within the zone: needed for a collapsed
    /// edge (on a surface with no pole there), and taking the place of a fit for a curve
    /// edge on a B-spline surface. Empty for none.
    pub pcurves: Vec<SplinePcurve>,
}

/// A use's pcurve a [`SplineFace`] states: the use of edge `edge` in `sense` runs over
/// `interval` of `pcurve` (a curve edge's over the edge's own interval).
#[derive(Debug, Clone, PartialEq)]
pub struct SplinePcurve {
    /// The edge, by index as the loops name it.
    pub edge: usize,
    /// The use's sense.
    pub sense: Sense,
    /// The pcurve on the face's surface.
    pub pcurve: Curve2,
    /// The interval it runs over: a collapsed edge's own; a curve edge's interval.
    pub interval: Extent1d,
}

/// What a [`SplineBody`] is made as.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BodyKind {
    /// Each connected piece of faces bounds a solid.
    Solid,
    /// Each connected piece of faces is a sheet, with the outside on both sides.
    Sheet,
}

/// The faces and edges of a body, laid out by the caller ([`spline_body`]).
#[derive(Debug, Clone, PartialEq)]
pub struct SplineBody {
    /// The vertices' points.
    pub points: Vec<Point3>,
    /// The edges.
    pub edges: Vec<SplineEdge>,
    /// The collapsed edges, each at the point it names: where a face's surface closes to a
    /// point along one of its sides (a net's tip). Loops name collapsed edge `k` as
    /// `edges.len() + k`; each use takes the pcurve its face states.
    pub collapsed: Vec<usize>,
    /// The faces.
    pub faces: Vec<SplineFace>,
    /// A solid or a sheet.
    pub kind: BodyKind,
}

/// The faces of a [`spline_body`], in the order given.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SplineBodyFaces {
    /// Face `i` is the one made from [`SplineBody::faces`]`[i]`.
    pub faces: Vec<FaceId>,
}

/// Why a [`SplineBody`] is refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum SplineBodyFault {
    /// Edge `edge` names a point past the end of the points.
    EdgePoint {
        /// The edge, by index.
        edge: usize,
    },
    /// Face `face`'s loop `lp` is empty, or a use names an edge past the end of the edges.
    Loop {
        /// The face, by index.
        face: usize,
        /// The loop, by index in the face.
        lp: usize,
    },
    /// No face is given.
    NoFaces,
    /// Face `face`'s loops have no pcurves on its surface: an edge off it, or loops the
    /// writer cannot place in uv.
    Pcurve {
        /// The face, by index.
        face: usize,
        /// The writer's cause.
        cause: PcurveWriteError,
    },
    /// The faces do not make a valid body: open where a solid must close, a vertex off its
    /// edge, a closed shell inside out, and the other checks of
    /// [`Draft::finish`](scx_brep::Draft::finish).
    Unfinished(FinishCause),
    /// Edge `edge`, which more than two uses run along, has fins that cannot be put in
    /// radial order: the Boolean's cause ([`scx_boolean::order_fins`]).
    Radial {
        /// The edge, by index.
        edge: usize,
        /// Why its fins have no order.
        cause: BooleanError,
    },
    /// The piece of face `face` encloses a negative volume, so it lines a cavity, and lies in
    /// no solid piece of the body.
    Cavity {
        /// A face of the piece, by index.
        face: usize,
        /// Why it has no solid around it.
        cause: CavityCause,
    },
}

/// Why a cavity's lining has no solid piece around it ([`SplineBodyFault::Cavity`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CavityCause {
    /// It lies outside every solid piece, or its corners are not all in one.
    Outside,
    /// A corner of it lies on a solid piece, or is one of its corners: it touches one.
    Touching,
    /// Where a point of it lies was not answered.
    Query(scx_bodyq::BodyqError),
}

impl fmt::Display for CavityCause {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Outside => write!(f, "it does not lie in one solid piece"),
            Self::Touching => write!(f, "it touches a solid piece"),
            Self::Query(e) => write!(f, "where it lies is not answered: {e}"),
        }
    }
}

impl fmt::Display for SplineBodyFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EdgePoint { edge } => write!(f, "edge {edge} names a point that is not given"),
            Self::Loop { face, lp } => write!(
                f,
                "loop {lp} of face {face} is empty or names an edge that is not given"
            ),
            Self::NoFaces => write!(f, "no face is given"),
            Self::Pcurve { face, cause } => {
                write!(f, "face {face}'s loops have no pcurves: {cause}")
            }
            Self::Unfinished(cause) => write!(f, "the faces make no valid body: {cause}"),
            Self::Radial { edge, cause } => {
                write!(f, "edge {edge}'s fins have no radial order: {cause}")
            }
            Self::Cavity { face, cause } => {
                write!(f, "the piece of face {face} lines a cavity, but {cause}")
            }
        }
    }
}

impl core::error::Error for SplineBodyFault {}

/// The shells either side of a piece's faces and the region inside it: the outside's shell
/// and the solid's (one shell, the outside's, on both sides for a sheet).
#[derive(Debug, Clone, Copy)]
struct Side {
    out: ShellId,
    inside: ShellId,
    region: RegionId,
}

/// How a solid's faces were laid out: each face's piece, each piece's sides, and the ids made
/// for the faces and edges.
struct Laid<'a> {
    piece: &'a [usize],
    sides: &'a [Side],
    faces: &'a [FaceId],
    edges: &'a [EdgeId],
    vertices: &'a [VertexId],
}

/// The points edge `e` of `body` runs between (a collapsed edge's point twice).
fn edge_ends(body: &SplineBody, e: usize) -> Option<[usize; 2]> {
    if let Some(edge) = body.edges.get(e) {
        return Some(edge.ends);
    }
    let &v = body.collapsed.get(e.checked_sub(body.edges.len())?)?;
    Some([v, v])
}

/// Each piece of a solid enclosing a negative volume is a cavity's lining (the pin's
/// `assemble` in its sew: the flux sign of each closed shell), put in the solid piece all its
/// corners lie in, the innermost of several (the pin's winding number; here
/// [`scx_bodyq::classify_point`] on each solid piece finished alone). The lining's far side becomes a void region of its own, its near
/// side the solid's region. A piece whose side is not decided is left as laid out, for
/// `finish` to judge.
fn nest_cavities(
    draft: &mut Draft,
    body: &SplineBody,
    laid: &Laid<'_>,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), MakeError> {
    // perf: a solid of several pieces measures each piece's orientation once more here
    // (`finish` measures it again); one with a cavity also finishes each of its solid pieces
    // alone, each from a copy of the draft, and classifies every corner of a cavity against
    // each. A solid of one piece does none of this.
    let inner: Vec<ShellId> = laid.sides.iter().map(|s| s.inside).collect();
    let cavity: Vec<bool> = draft
        .shells_enclose(&inner)
        .iter()
        .map(|s| *s == Some(false))
        .collect();
    if !cavity.contains(&true) {
        return Ok(());
    }
    let in_cavity = |p: usize| cavity.get(p).copied() == Some(true);
    // The points each piece runs through, and its first face.
    let mut points = vec![BTreeSet::new(); cavity.len()];
    let mut first_face = vec![None; cavity.len()];
    for (i, (f, &p)) in body.faces.iter().zip(laid.piece).enumerate() {
        if let Some(slot @ None) = first_face.get_mut(p) {
            *slot = Some(i);
        }
        if let Some(own) = points.get_mut(p) {
            let ends = f.loops.iter().flatten();
            own.extend(ends.flat_map(|&(e, _)| edge_ends(body, e).into_iter().flatten()));
        }
    }
    let on_solid: BTreeSet<usize> = points
        .iter()
        .enumerate()
        .filter(|(o, _)| !in_cavity(*o))
        .flat_map(|(_, own)| own.iter().copied())
        .collect();
    let mut linings = Vec::new();
    for (p, &side) in laid.sides.iter().enumerate() {
        if !in_cavity(p) {
            continue;
        }
        let (Some(face), Some(own)) = (first_face.get(p).copied().flatten(), points.get(p)) else {
            continue;
        };
        // A corner that is a solid piece's own as well is not asked about: it touches there.
        if !own.is_disjoint(&on_solid) {
            return Err(refuse(SplineBodyFault::Cavity {
                face,
                cause: CavityCause::Touching,
            }));
        }
        let corners = own.iter().filter_map(|&v| body.points.get(v).copied());
        linings.push(Lining {
            face,
            side,
            corners: corners.collect(),
            around: None,
        });
    }
    // Each solid piece by itself: one standing in another's cavity lies over it until the
    // cavity is cut, and a point asked of both would be told by whichever a ray meets first.
    // One at a time: each is as large as the draft, whose tables keep the places of what is
    // taken away.
    for (o, side) in laid.sides.iter().enumerate() {
        if in_cavity(o) || linings.is_empty() {
            continue;
        }
        let alone = piece_alone(draft, body, laid, o, cx)?;
        let across = alone
            .bounding_box()
            .map_or(f64::INFINITY, |b| (b.max() - b.min()).length());
        for lining in &mut linings {
            if lining.within(&alone, side.region, budget, cx)?
                && lining.around.is_none_or(|(least, _)| across < least)
            {
                lining.around = Some((across, side.region));
            }
        }
    }
    for lining in linings {
        let (_, region) = lining
            .around
            .ok_or_else(|| lining.refused(CavityCause::Outside))?;
        let void = draft.add_region(false)?;
        if let Some(shell) = draft.shell_mut(lining.side.inside) {
            shell.region = region;
        }
        if let Some(shell) = draft.shell_mut(lining.side.out) {
            shell.region = void;
        }
        draft.remove_region(lining.side.region);
    }
    Ok(())
}

/// A cavity's lining to be put in a solid piece ([`nest_cavities`]).
struct Lining {
    /// Its first face, by which it is refused.
    face: usize,
    side: Side,
    corners: Vec<Point3>,
    /// The smallest solid piece so far that all its corners are in, by the diagonal of its box: of
    /// two around the lining, one is in a cavity of the other.
    around: Option<(f64, RegionId)>,
}

impl Lining {
    fn refused(&self, cause: CavityCause) -> MakeError {
        refuse(SplineBodyFault::Cavity {
            face: self.face,
            cause,
        })
    }

    /// Whether all its corners are in `alone`, a solid piece whose inside is `region`, and not
    /// none of them. A lining partly in a piece bounds no cavity.
    fn within(
        &self,
        alone: &Brep,
        region: RegionId,
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<bool, MakeError> {
        let mut inside = 0;
        for &at in &self.corners {
            match scx_bodyq::classify_point(alone, at, budget, cx.stop) {
                Ok(PointClass::In(r)) => inside += usize::from(r == region),
                // On the boundary (or any later answer): no region to put it in.
                Ok(_) => return Err(self.refused(CavityCause::Touching)),
                Err(e) => {
                    cx.stop.check()?;
                    return Err(self.refused(CavityCause::Query(e)));
                }
            }
        }
        if inside > 0 && inside < self.corners.len() {
            return Err(self.refused(CavityCause::Outside));
        }
        Ok(inside > 0)
    }
}

/// Piece `o` of `draft` finished by itself: every face, edge and point of the others taken away.
fn piece_alone(
    draft: &Draft,
    body: &SplineBody,
    laid: &Laid<'_>,
    o: usize,
    cx: &Cx<'_>,
) -> Result<Brep, MakeError> {
    let mut alone = draft.clone();
    let mut edges = [BTreeSet::new(), BTreeSet::new()];
    for ((f, &p), &id) in body.faces.iter().zip(laid.piece).zip(laid.faces) {
        if p != o {
            alone.remove_face(id);
        }
        let [own, others] = &mut edges;
        let to = if p == o { own } else { others };
        to.extend(f.loops.iter().flatten().map(|&(e, _)| e));
    }
    let [own, others] = edges.map(|of| {
        let ends: BTreeSet<usize> = of
            .iter()
            .flat_map(|&e| edge_ends(body, e).into_iter().flatten())
            .collect();
        (of, ends)
    });
    for &e in others.0.difference(&own.0) {
        if let Some(&id) = laid.edges.get(e) {
            alone.remove_edge(id);
        }
    }
    for &v in others.1.difference(&own.1) {
        if let Some(&id) = laid.vertices.get(v) {
            alone.remove_vertex(id);
        }
    }
    for (p, side) in laid.sides.iter().enumerate() {
        if p != o {
            alone.remove_shell(side.out);
            alone.remove_shell(side.inside);
            alone.remove_region(side.region);
        }
    }
    let (alone, _) = alone
        .finish(cx.doc)
        .map_err(|un| refuse(SplineBodyFault::Unfinished(un.cause)))?;
    Ok(alone)
}

const fn refuse(fault: SplineBodyFault) -> MakeError {
    MakeError::SplineBody(fault)
}

/// The connected pieces of `body`'s faces (faces sharing an edge are one piece), as the
/// piece index of each face.
fn pieces(body: &SplineBody) -> Vec<usize> {
    let n = body.faces.len();
    let mut up: Vec<usize> = (0..n).collect();
    let mut first: Vec<Option<usize>> = vec![None; body.edges.len()];
    for (f, face) in body.faces.iter().enumerate() {
        for &(e, _) in face.loops.iter().flatten() {
            match first.get_mut(e) {
                Some(slot @ None) => *slot = Some(f),
                Some(Some(g)) => {
                    union_find::join(&mut up, f, *g);
                }
                None => {}
            }
        }
    }
    let mut index = vec![usize::MAX; n];
    let mut next = 0;
    (0..n)
        .map(|f| {
            let r = union_find::root(&mut up, f);
            if index.get(r) == Some(&usize::MAX) {
                if let Some(s) = index.get_mut(r) {
                    *s = next;
                }
                next += 1;
            }
            index.get(r).copied().unwrap_or(0)
        })
        .collect()
}

/// The body `body` lays out, in `cx`'s document (the [module](self) says how).
///
/// # Errors
///
/// [`MakeError::SplineBody`] naming the [`SplineBodyFault`]: an index past the end of the
/// points or edges, an empty loop, no faces, loops with no pcurves on their face, or faces
/// that make no valid body ([`Draft::finish`]'s cause); [`MakeError::Full`] if a table runs
/// out of ids.
pub fn spline_body(body: &SplineBody, cx: &Cx<'_>) -> Result<Made<SplineBodyFaces>, MakeError> {
    let doc: Document = *cx.doc;
    if body.faces.is_empty() {
        return Err(refuse(SplineBodyFault::NoFaces));
    }
    for (face, f) in body.faces.iter().enumerate() {
        for (lp, l) in f.loops.iter().enumerate() {
            let count = body.edges.len() + body.collapsed.len();
            if l.is_empty() || l.iter().any(|&(e, _)| e >= count) {
                return Err(refuse(SplineBodyFault::Loop { face, lp }));
            }
        }
    }
    let mut draft = Draft::new();
    let vertices: Vec<VertexId> = body
        .points
        .iter()
        .map(|&p| draft.add_vertex(VertexRecord::new(p)))
        .collect::<Result<_, _>>()?;
    let mut edges: Vec<EdgeId> = Vec::with_capacity(body.edges.len());
    for (i, e) in body.edges.iter().enumerate() {
        let end = |k: usize| {
            e.ends
                .get(k)
                .and_then(|&v| vertices.get(v).copied())
                .ok_or_else(|| refuse(SplineBodyFault::EdgePoint { edge: i }))
        };
        let ends = [end(0)?, end(1)?];
        let shape = EdgeShape::Curve {
            curve: e.curve.clone(),
            interval: e.interval,
        };
        let mut geom = EdgeGeom::new(shape, ends);
        geom.accuracy.clone_from(&e.accuracy);
        edges.push(draft.add_edge(geom)?);
    }
    for (k, &at) in body.collapsed.iter().enumerate() {
        let v = vertices.get(at).copied().ok_or_else(|| {
            refuse(SplineBodyFault::EdgePoint {
                edge: body.edges.len() + k,
            })
        })?;
        edges.push(draft.add_edge(EdgeGeom::new(EdgeShape::Collapsed, [v, v]))?);
    }
    // The shells either side of each piece's faces: (outside, inside) for a solid, one shell
    // on both sides for a sheet.
    let piece = pieces(body);
    let count = piece.iter().max().map_or(0, |&m| m + 1);
    let mut sides: Vec<Side> = Vec::with_capacity(count);
    for _ in 0..count {
        let out = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
        let side = match body.kind {
            BodyKind::Solid => {
                let region = draft.add_region(true)?;
                let inside = draft.add_shell(ShellRecord::new(region))?;
                Side {
                    out,
                    inside,
                    region,
                }
            }
            BodyKind::Sheet => Side {
                out,
                inside: out,
                region: RegionId::OUTSIDE,
            },
        };
        sides.push(side);
    }
    let mut budget = cx.budget();
    let mut faces = Vec::with_capacity(body.faces.len());
    for (i, f) in body.faces.iter().enumerate() {
        let loops: Vec<Vec<(EdgeId, Sense)>> = f
            .loops
            .iter()
            .map(|l| {
                l.iter()
                    .filter_map(|&(e, s)| edges.get(e).map(|&id| (id, s)))
                    .collect()
            })
            .collect();
        let pcurve = |cause| refuse(SplineBodyFault::Pcurve { face: i, cause });
        // A B-spline surface periodic where its ends are proved one curve, so its seams and
        // the rims across its cut take their periods as an analytic kind's do.
        let surface = match &f.surface {
            Surface::Nurbs(n) => Surface::Nurbs(Arc::new(NurbsSurface::clone(n).with_periods())),
            s => s.clone(),
        };
        let given: Vec<Given> = f
            .pcurves
            .iter()
            .filter_map(|p| {
                edges.get(p.edge).map(|&edge| Given {
                    edge,
                    sense: p.sense,
                    pcurve: p.pcurve.clone(),
                    interval: p.interval,
                    bound: None,
                })
            })
            .collect();
        let (records, _fitted) = draft
            .fitted_loops(
                &surface,
                &loops,
                &given,
                &doc,
                cx.settings.proofs,
                &mut budget,
                cx.stop,
            )
            .map_err(pcurve)?;
        let Side { out, inside, .. } = piece
            .get(i)
            .and_then(|&p| sides.get(p))
            .copied()
            .ok_or_else(|| refuse(SplineBodyFault::NoFaces))?;
        let pair = match f.front {
            Sense::Forward => [out, inside],
            Sense::Reversed => [inside, out],
        };
        faces.push(draft.add_face(FaceRecord::new(surface, pair, records))?);
    }
    if body.kind == BodyKind::Solid && count > 1 {
        let laid = Laid {
            piece: &piece,
            sides: &sides,
            faces: &faces,
            edges: &edges,
            vertices: &vertices,
        };
        nest_cavities(&mut draft, body, &laid, &mut budget, cx)?;
    }
    // An edge more than two uses run along, its fins in radial order (a sheet may end there).
    let zone = doc.resolution().zone().mm();
    let free = body.kind == BodyKind::Sheet;
    for (i, &e) in edges.iter().enumerate() {
        if draft.edge(e).is_some_and(|v| v.fins().len() > 2) {
            order_fins(&mut draft, e, free, zone)
                .map_err(|cause| refuse(SplineBodyFault::Radial { edge: i, cause }))?;
        }
    }
    match draft.finish(&doc) {
        Ok((body, _changes)) => Ok(Made {
            body,
            faces: SplineBodyFaces { faces },
        }),
        Err(un) => Err(refuse(SplineBodyFault::Unfinished(un.cause))),
    }
}

impl scx_brep::Located for SplineBodyFault {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Pcurve { cause, .. } => cause.loci(),
            Self::Unfinished(c0) => c0.loci(),
            Self::Radial { cause, .. } => cause.loci(),
            Self::EdgePoint { .. } | Self::Loop { .. } | Self::NoFaces | Self::Cavity { .. } => {
                Vec::new()
            }
        }
    }
}
