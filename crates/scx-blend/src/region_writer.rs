// Written for solidcorex. Apache-2.0.
//! A solid closed from given faces, each a surface and one loop of exact edges (row `PT17`):
//! the region a crease-style Boolean takes away or adds where the region is no sweep (the
//! round on a cone wall; a curved law's region at a cliff).
//!
//! The caller gives every vertex, every edge (an exact curve over its interval between two
//! vertices) and every face's loop, each use with its pcurve where the caller knows it (a
//! rail's own on its support, an iso-line on the round's net) or none, where the exact
//! writer's closed form is asked ([`pcurve_of`]: a line or conic on a plane, a ruling or a
//! curve through an analytic surface's chart). Nothing is fitted here. A loop that runs over its
//! surface's seam is closed in uv by whole periods.
//!
//! The caller need not orient anything: each loop is turned to run counter-clockwise in its
//! surface's uv (the face's front on the side of the normal), read from the signed area of
//! its pcurves, and each face's front is the outside where its normal, at the loop's centroid
//! in uv, points away from a point the caller gives inside the solid. The draft's finish
//! checks the rest (every edge used twice, in opposite turns, every pcurve on its surface and
//! at its vertices).

use std::sync::Arc;

use scx_brep::pcurve::shifted;
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, FinishCause,
    GeometryCause, LoopRecord, RegionId, ShellRecord, TableFull, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2};
use scx_num::cert::Recorded;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_surface::{Surface, pcurve_of};

/// The samples of each use a loop's turn in uv is read at.
const TURN_SAMPLES: usize = 16;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// An edge of a [`closed_region`]: an exact curve over `over`, from vertex `ends[0]` to
/// `ends[1]` (indices into the vertices), with the accuracy it records, if any.
#[derive(Debug, Clone)]
pub(crate) struct RegionEdge {
    pub(crate) curve: Curve,
    pub(crate) over: Extent1d,
    pub(crate) ends: [usize; 2],
    pub(crate) accuracy: Option<Arc<Recorded>>,
}

/// A use of an edge in a face's loop: the edge (an index into the edges), the way the loop
/// runs it, its pcurve on the face's surface over the edge's interval (`None`: the exact
/// writer's closed form, [`pcurve_of`]) and the use's record.
#[derive(Debug, Clone)]
pub(crate) struct RegionUse {
    pub(crate) edge: usize,
    pub(crate) sense: Sense,
    pub(crate) pcurve: Option<Curve2>,
    pub(crate) bound: Option<Arc<Recorded>>,
}

/// A face of a [`closed_region`]: its surface and its one loop, in order (either turn).
#[derive(Debug, Clone)]
pub(crate) struct RegionFace {
    pub(crate) surface: Surface,
    pub(crate) uses: Vec<RegionUse>,
}

/// A use placed in the draft: its edge, the edge's interval, the way the loop runs it, its
/// pcurve and its record.
type Placed = (EdgeId, Extent1d, Sense, Curve2, Option<Arc<Recorded>>);

/// The whole periods that take `start` to the turn `end` stands on, both enclosed: per axis the one
/// `k` with the whole gap less `k` periods strictly within half a period of zero (`0` along an axis
/// with no period). `None` where an axis has none: a gap of half a period and some, to within what
/// the two are known, is on neither turn.
fn whole_turns(
    end: Point2<Ivl>,
    start: Point2<Ivl>,
    periods: [Option<f64>; 2],
) -> Option<[f64; 2]> {
    let axis = |gap: Ivl, period: Option<f64>| {
        let Some(p) = period else {
            return Some(0.0);
        };
        let k = (gap.mid() / p).round();
        let left = gap - Ivl::from(k) * Ivl::from(p);
        // (a gap that is not bounded leaves a NaN or an infinity, below nothing)
        (left.mag() < 0.5 * p).then_some(k)
    };
    let [pu, pv] = periods;
    Some([axis(end.x - start.x, pu)?, axis(end.y - start.y, pv)?])
}

/// The roundings a stored move may leave, as a share of the period: what additions leave that land
/// within a few periods of zero, no more than reading the surface there rounds.
const MOVE_ROUNDINGS: f64 = 16.0 * f64::EPSILON;

/// Whether `now` is `was` moved by `by` whole `periods` all over `over` as it is stored, to
/// [`MOVE_ROUNDINGS`]: far from zero an addition can lose part of a period, or all of it, and the
/// record `was` came with then says nothing of `now`.
fn moved_whole(
    was: &Curve2,
    now: &Curve2,
    by: [f64; 2],
    periods: [Option<f64>; 2],
    over: Extent1d,
) -> bool {
    let off = |a: Ivl, b: Ivl, k: f64, period: Option<f64>| {
        let p = period.unwrap_or(0.0);
        // (an axis with no period does not move at all)
        (b - a - Ivl::from(k) * Ivl::from(p)).mag() <= MOVE_ROUNDINGS * p || (a == b && k == 0.0)
    };
    let [pu, pv] = periods;
    let apart =
        |a: Point2<Ivl>, b: Point2<Ivl>| off(a.x, b.x, by[0], pu) && off(a.y, b.y, by[1], pv);
    let of = |[x, y]: [f64; 2]| Point2::new(Ivl::from(x), Ivl::from(y));
    match (was, now) {
        // one step between them all along
        (Curve2::Line(a), Curve2::Line(b)) => {
            let (p, q) = (a.origin(), b.origin());
            a.direction() == b.direction() && apart(of([p.x, p.y]), of([q.x, q.y]))
        }
        // within the knots each point is a mean of the control points, so its step is one of
        // theirs; past them the end pieces run on, and it is a mean no more
        (Curve2::Nurbs(a), Curve2::Nurbs(b)) => {
            let within = a.domain();
            within.min() <= over.min()
                && over.max() <= within.max()
                && a.knots() == b.knots()
                && a.points().len() == b.points().len()
                && a.points()
                    .iter()
                    .zip(b.points())
                    .all(|(p, q)| apart(of(*p), of(*q)))
                && numerators_moved(a, b, by, periods)
        }
        (Curve2::OnChart(a), Curve2::OnChart(b)) => {
            a.periods_on(b, over.min(), over.max()) == Some(by)
        }
        // the rest step by one amount all along, but for the rounding of reading them
        _ => [(over.min(), Approach::Above), (over.max(), Approach::Below)]
            .into_iter()
            .all(|(t, side)| {
                let at = |c: &Curve2| c.jet_over::<Ivl, 0>(Ivl::from(t), side).point;
                apart(at(was), at(now))
            }),
    }
}

/// Whether the stored numerators `w P` of `now` are those of `was` moved by `by` whole `periods`: a
/// rational curve's points are read from them, and each is rounded by itself, which for a weight
/// near the smallest numbers is part of a period (review 1329J).
///
/// Each may be off by [`MOVE_ROUNDINGS`] of `p w`, its weight's share of the period `p`, whatever
/// its own size. The curve is then off by the sum of `N e` over the sum of `N w`, a mean of the
/// `e / w`, so by no more than that share of `p`, also where large numerators cancel. A share of
/// the numerator itself would say nothing there (review 1329Z): along an axis with no period they
/// have to be the same numbers. A curve with no weights has none.
fn numerators_moved(
    was: &NurbsCurve<2>,
    now: &NurbsCurve<2>,
    by: [f64; 2],
    periods: [Option<f64>; 2],
) -> bool {
    let (from, to) = match (was.weighted_points(), now.weighted_points()) {
        (None, None) => return true,
        (Some(from), Some(to)) => (from, to),
        _ => return false,
    };
    let Some(weights) = was.weights().filter(|w| now.weights() == Some(*w)) else {
        return false;
    };
    from.iter().zip(to).zip(weights).all(|((a, b), &w)| {
        a.iter()
            .zip(b)
            .zip(by.iter().zip(periods))
            .all(|((&a, &b), (&k, period))| {
                let moved = |p: f64| {
                    let step = Ivl::from(k) * Ivl::from(p) * Ivl::from(w);
                    (Ivl::from(b) - Ivl::from(a) - step).mag() <= MOVE_ROUNDINGS * p * w
                };
                (a == b && k == 0.0) || period.is_some_and(moved)
            })
    })
}

/// A loop's uses as placed, and the edge of the first use whose turn is not decided, if any.
type PlacedLoop = (Vec<Placed>, Option<usize>);

/// The uses of one loop, in order, each with its pcurve and record: a given pcurve with its own
/// bound, else the exact writer's form with its gap ([`crate::insert::form_bound`]).
///
/// Each pcurve is asked for by itself, so on a surface that closes in uv each may come back on
/// its own copy of the turn, a given one (a rail's from its trace) included. A use on another turn
/// than the end of the one before it is therefore moved by the whole periods between
/// ([`shifted`]): a loop that runs over its surface's seam closes in uv, and one that already
/// closes keeps every pcurve as it came (row `PF9920`). A net that is closed but not periodic has
/// no other copy to move to, and stays as it is.
///
/// The turn is read from enclosures of the two ends, each on the side its use runs on
/// ([`whole_turns`]), and nothing rests on one that is not decided: a loop is moved only where
/// every one of its joints is, the last back to the first among them, and where each move is
/// stored whole ([`moved_whole`]). A loop with a joint not decided and nothing to move comes back
/// as it came, with that joint's edge: the draft's finish says whether it is closed ([`finished`]).
///
/// # Errors
///
/// [`RegionError::Index`] for a use that names no edge, [`RegionError::Pcurve`] where the curve
/// has no form on the surface or no exact move by a period, [`RegionError::Turns`] where a use
/// has to be moved and the loop's turns are not decided or do not close.
fn placed_loop(
    face: usize,
    surface: &Surface,
    uses: Vec<RegionUse>,
    edges: &[(EdgeId, Extent1d, Curve)],
    res: Resolution,
) -> Result<PlacedLoop, RegionError> {
    let domain = surface.domain();
    let periods = [domain.u.period(), domain.v.period()];
    let mut out: Vec<Placed> = Vec::with_capacity(uses.len());
    // the first use's start and edge, and the last one's end so far
    let mut first: Option<(Point2<Ivl>, usize)> = None;
    let mut end: Option<Point2<Ivl>> = None;
    let (mut moves, mut undecided) = (false, None);
    for u in uses {
        let (id, over, curve) = edges.get(u.edge).ok_or(RegionError::Index)?;
        let (id, over) = (*id, *over);
        let none = RegionError::Pcurve { face, edge: u.edge };
        let given = u.pcurve.is_some();
        let pcurve = match u.pcurve {
            Some(pc) => Some(pc),
            None => pcurve_of(curve, surface, over, res).ok(),
        };
        let Some(mut pcurve) = pcurve else {
            return Err(none);
        };
        let ends = [(over.min(), Approach::Above), (over.max(), Approach::Below)];
        let [from, to] = match u.sense {
            Sense::Forward => ends,
            Sense::Reversed => [ends[1], ends[0]],
        };
        let at = |pc: &Curve2, (t, side): (f64, Approach)| {
            pc.jet_over::<Ivl, 0>(Ivl::from(t), side).point
        };
        if let Some(end) = end {
            match whole_turns(end, at(&pcurve, from), periods) {
                Some([0.0, 0.0]) => {}
                Some(by) => {
                    let Some(moved) = shifted(&pcurve, by, periods) else {
                        return Err(none);
                    };
                    if !moved_whole(&pcurve, &moved, by, periods, over) {
                        return Err(RegionError::Turns { face, edge: u.edge });
                    }
                    pcurve = moved;
                    moves = true;
                }
                None => undecided = undecided.or(Some(u.edge)),
            }
        }
        first = first.or_else(|| Some((at(&pcurve, from), u.edge)));
        end = Some(at(&pcurve, to));
        let bound = if given || u.bound.is_some() {
            u.bound
        } else {
            let Ok(gap) = crate::insert::form_bound(surface, &pcurve, curve, over, res) else {
                return Err(none);
            };
            gap
        };
        out.push((id, over, u.sense, pcurve, bound));
    }
    if let (Some((start, edge)), Some(end)) = (first, end)
        && whole_turns(end, start, periods) != Some([0.0, 0.0])
    {
        undecided = undecided.or(Some(edge));
    }
    match undecided {
        Some(edge) if moves => Err(RegionError::Turns { face, edge }),
        _ => Ok((out, undecided)),
    }
}

/// The finished draft; `undecided` holds each face with a joint whose turn was not decided, and
/// that joint's refusal, given where the finish finds that face's loop open in uv.
///
/// # Errors
///
/// [`RegionError::Finish`], or the refusal of `undecided`.
fn finished(
    draft: Draft,
    undecided: Vec<(FaceId, RegionError)>,
    doc: Document,
) -> Result<Brep, RegionError> {
    match draft.finish(&doc) {
        Ok((body, _)) => Ok(body),
        Err(un) => {
            let open = match &un.cause {
                FinishCause::Geometry(GeometryCause::LoopOpenInUv { face, .. }) => Some(*face),
                _ => None,
            };
            let named = undecided.into_iter().find(|(f, _)| Some(*f) == open);
            Err(named.map_or(RegionError::Finish(un.cause), |(_, e)| e))
        }
    }
}

/// Why a [`closed_region`] is not written: a region valid input can fail to make (a
/// crease's curved-law region, [`crate::CreaseError::Region`]).
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum RegionError {
    /// A use names no edge, or an edge no vertex.
    Index,
    /// The exact writer has no closed form for edge `edge` on face `face` (indices), or the
    /// curve leaves the surface.
    Pcurve {
        /// The face's index.
        face: usize,
        /// The edge's index.
        edge: usize,
    },
    /// The loop of face `face` has no turn in uv (its samples enclose no area), or no normal
    /// where its front is read.
    Turn {
        /// The face's index.
        face: usize,
    },
    /// The turn of its closed surface that edge `edge` takes on face `face` is not decided from
    /// the edge before it (indices), or not stored whole, and the loop is not closed as it came.
    Turns {
        /// The face's index.
        face: usize,
        /// The edge's index.
        edge: usize,
    },
    /// The draft does not finish.
    Finish(FinishCause),
    /// A table is full.
    Full(TableFull),
}

impl RegionError {
    /// [`ErrorKind::Refused`] for a curve or a loop the faces' geometry gives no exact form,
    /// and a draft whose structure or geometry does not finish; [`ErrorKind::Defect`] for a
    /// use naming no edge (the writer's own indices) and a draft's missing curve;
    /// [`ErrorKind::Exhausted`] for a full table.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Index => ErrorKind::Defect,
            Self::Pcurve { .. } | Self::Turn { .. } | Self::Turns { .. } => ErrorKind::Refused,
            Self::Finish(c) => c.kind(),
            Self::Full(e) => e.kind(),
        }
    }
}

impl core::fmt::Display for RegionError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Index => write!(f, "a use names no edge, or an edge no vertex"),
            Self::Pcurve { face, edge } => {
                write!(f, "edge {edge} has no exact curve on face {face}")
            }
            Self::Turn { face } => write!(f, "the loop of face {face} has no turn"),
            Self::Turns { face, edge } => {
                write!(
                    f,
                    "the turn edge {edge} takes round face {face} is not decided"
                )
            }
            Self::Finish(c) => write!(f, "the draft does not finish: {}", c.name()),
            Self::Full(e) => write!(f, "a table is full: {}", e.name()),
        }
    }
}

impl From<TableFull> for RegionError {
    fn from(e: TableFull) -> Self {
        Self::Full(e)
    }
}

/// The solid bounded by `faces` (the module docs), its faces' ids in `faces`' order.
/// `inside` is a point inside the solid, off every face.
///
/// # Errors
///
/// [`RegionError`], each variant as it says.
pub(crate) fn closed_region(
    vertices: &[Point3],
    edges: Vec<RegionEdge>,
    faces: Vec<RegionFace>,
    inside: Point3,
    doc: Document,
) -> Result<(Brep, Vec<FaceId>), RegionError> {
    solid(vertices, edges, faces, Fronts::Off(inside), doc)
}

/// [`closed_region`] with each face's way out given (row `PF6388`: a region that runs round a
/// boss has no one point inside that every face looks away from): `Forward` where the
/// surface's normal points out of the solid, in `faces`' order.
///
/// # Errors
///
/// [`RegionError`], each variant as it says.
pub(crate) fn fronted_region(
    vertices: &[Point3],
    edges: Vec<RegionEdge>,
    faces: Vec<RegionFace>,
    fronts: &[Sense],
    doc: Document,
) -> Result<(Brep, Vec<FaceId>), RegionError> {
    solid(vertices, edges, faces, Fronts::Given(fronts), doc)
}

/// How a region's faces are turned: away from a point inside, or as given.
#[derive(Clone, Copy)]
enum Fronts<'a> {
    Off(Point3),
    Given(&'a [Sense]),
}

fn solid(
    vertices: &[Point3],
    edges: Vec<RegionEdge>,
    faces: Vec<RegionFace>,
    fronts: Fronts<'_>,
    doc: Document,
) -> Result<(Brep, Vec<FaceId>), RegionError> {
    let mut draft = Draft::new();
    let outside = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let region = draft.add_region(true)?;
    let solid = draft.add_shell(ShellRecord::new(region))?;
    let vs: Vec<VertexId> = vertices
        .iter()
        .map(|p| draft.add_vertex(VertexRecord::new(*p)))
        .collect::<Result<_, _>>()?;
    let mut ids: Vec<(EdgeId, Extent1d, Curve)> = Vec::with_capacity(edges.len());
    for e in edges {
        let (Some(&a), Some(&b)) = (vs.get(e.ends[0]), vs.get(e.ends[1])) else {
            return Err(RegionError::Index);
        };
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: e.curve.clone(),
                interval: e.over,
            },
            [a, b],
        );
        g.accuracy = e.accuracy;
        ids.push((draft.add_edge(g)?, e.over, e.curve));
    }
    let res = doc.resolution();
    let mut out = Vec::with_capacity(faces.len());
    let mut undecided = Vec::new();
    for (i, f) in faces.into_iter().enumerate() {
        // each use with its pcurve, given or the exact writer's
        let (uses, open) = placed_loop(i, &f.surface, f.uses, &ids, res)?;
        let turn = RegionError::Turn { face: i };
        let (uses, at) = counter_clockwise(uses).ok_or_else(|| turn.clone())?;
        // the front is the outside where the surface's normal points away from `inside`, read
        // at the loop's middle in uv: on its boundary a face may touch its neighbour
        // tangentially (a round meets its support along the rail), where the side of `inside`
        // says nothing
        let out_front = match fronts {
            Fronts::Off(inside) => {
                let n = Vec3::from(f.surface.normal(at, ABOVE).ok_or(turn)?);
                n.dot(inside - f.surface.point(at)) < 0.0
            }
            Fronts::Given(all) => *all.get(i).ok_or(RegionError::Index)? == Sense::Forward,
        };
        let sides = if out_front {
            [outside, solid]
        } else {
            [solid, outside]
        };
        let records = uses
            .into_iter()
            .map(|(edge, interval, sense, curve, bound)| {
                let mut u = EdgeUse::new(edge, sense, UseGeom::Pcurve { curve, interval });
                u.bound = bound;
                u
            })
            .collect();
        let id = draft.add_face(FaceRecord::new(
            f.surface,
            sides,
            vec![LoopRecord::new(records)],
        ))?;
        undecided.extend(open.map(|edge| (id, RegionError::Turns { face: i, edge })));
        out.push(id);
    }
    Ok((finished(draft, undecided, doc)?, out))
}

/// One open face as a sheet (the round a crease trim sections, row `PF1545`): its surface,
/// one loop of `edges` over `vertices`, both sides outside ([`open_sheet`] of one face).
///
/// # Errors
///
/// [`RegionError`], each variant as it says.
pub(crate) fn open_face(
    vertices: &[Point3],
    edges: Vec<RegionEdge>,
    face: RegionFace,
    doc: Document,
) -> Result<(Brep, FaceId), RegionError> {
    let (body, ids) = open_sheet(vertices, edges, vec![face], doc)?;
    let id = ids.first().copied().ok_or(RegionError::Index)?;
    Ok((body, id))
}

/// Open faces as one sheet (a crease trim's lamina of a round's pieces, row `PF101`): each
/// face its surface and one loop of `edges` over `vertices`, both sides outside, an edge two
/// faces share used by both. Each loop is turned to run counter-clockwise in its surface's
/// uv, so a face's front is the side its surface's normal points to: faces whose normals
/// agree run a shared edge in opposite turns. Their ids in `faces`' order.
///
/// # Errors
///
/// [`RegionError`], each variant as it says.
pub(crate) fn open_sheet(
    vertices: &[Point3],
    edges: Vec<RegionEdge>,
    faces: Vec<RegionFace>,
    doc: Document,
) -> Result<(Brep, Vec<FaceId>), RegionError> {
    let mut draft = Draft::new();
    let outside = draft.add_shell(ShellRecord::new(RegionId::OUTSIDE))?;
    let vs: Vec<VertexId> = vertices
        .iter()
        .map(|p| draft.add_vertex(VertexRecord::new(*p)))
        .collect::<Result<_, _>>()?;
    let mut ids: Vec<(EdgeId, Extent1d, Curve)> = Vec::with_capacity(edges.len());
    for e in edges {
        let (Some(&a), Some(&b)) = (vs.get(e.ends[0]), vs.get(e.ends[1])) else {
            return Err(RegionError::Index);
        };
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: e.curve.clone(),
                interval: e.over,
            },
            [a, b],
        );
        g.accuracy = e.accuracy;
        ids.push((draft.add_edge(g)?, e.over, e.curve));
    }
    let res = doc.resolution();
    let mut out = Vec::with_capacity(faces.len());
    let mut undecided = Vec::new();
    for (i, face) in faces.into_iter().enumerate() {
        let (uses, open) = placed_loop(i, &face.surface, face.uses, &ids, res)?;
        let (uses, _) = counter_clockwise(uses).ok_or(RegionError::Turn { face: i })?;
        let records = uses
            .into_iter()
            .map(|(edge, interval, sense, curve, bound)| {
                let mut u = EdgeUse::new(edge, sense, UseGeom::Pcurve { curve, interval });
                u.bound = bound;
                u
            })
            .collect();
        let id = draft.add_face(FaceRecord::new(
            face.surface,
            [outside, outside],
            vec![LoopRecord::new(records)],
        ))?;
        undecided.extend(open.map(|edge| (id, RegionError::Turns { face: i, edge })));
        out.push(id);
    }
    Ok((finished(draft, undecided, doc)?, out))
}

/// The loop `uses` turned to run counter-clockwise in uv: the signed area of the polygon
/// through its pcurves' samples, the loop reversed where it is negative; and the polygon's
/// centroid, inside a loop of four or fewer sides that does not fold. `None` where the area
/// is zero or not finite.
fn counter_clockwise(uses: Vec<Placed>) -> Option<(Vec<Placed>, Point2)> {
    let mut ring: Vec<Point2> = Vec::with_capacity(uses.len() * TURN_SAMPLES);
    for (_, o, sense, curve, _) in &uses {
        for i in 0..TURN_SAMPLES {
            let s = i as f64 / TURN_SAMPLES as f64;
            let s = if *sense == Sense::Forward { s } else { 1.0 - s };
            ring.push(curve.point(o.min() + (o.max() - o.min()) * s));
        }
    }
    // twice the signed area, and the first moments times six
    let (mut area, mut mx, mut my) = (0.0, 0.0, 0.0);
    for (u, w) in ring.iter().zip(ring.iter().cycle().skip(1)) {
        let c = u.x * w.y - w.x * u.y;
        area += c;
        mx += (u.x + w.x) * c;
        my += (u.y + w.y) * c;
    }
    if !area.is_finite() || area == 0.0 {
        return None;
    }
    let centroid = Point2::new(mx / (3.0 * area), my / (3.0 * area));
    if area > 0.0 {
        return Some((uses, centroid));
    }
    Some((
        uses.into_iter()
            .rev()
            .map(|(e, o, s, c, b)| (e, o, s.reversed(), c, b))
            .collect(),
        centroid,
    ))
}

impl scx_brep::Located for RegionError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Finish(c0) => c0.loci(),
            Self::Index
            | Self::Pcurve { .. }
            | Self::Turn { .. }
            | Self::Turns { .. }
            | Self::Full(..) => Vec::new(),
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use scx_curve::{Circle, Line};
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Vec2;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    use super::*;

    /// The corners of the unit tetrahedron, its six edges (as vertex pairs) and its four
    /// faces (as edge rings, each edge with the way the ring runs it).
    const CORNERS: [[f64; 3]; 4] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    const EDGES: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];

    /// A face's ring: (edge, forward) in order, and three corners for its plane.
    type Ring = ([(usize, bool); 3], [usize; 3]);

    fn plane(a: Point3, b: Point3, c: Point3) -> Surface {
        let z = (b - a).cross(c - a);
        Surface::Plane(Plane::new(Frame::new(a, z, b - a).unwrap()))
    }

    /// The tetrahedron by [`closed_region`], each face's ring given in the turn `turns[i]`
    /// says (true: as listed), every pcurve left to the exact writer.
    fn tetrahedron(turns: [bool; 4]) -> Result<(Brep, Vec<FaceId>), RegionError> {
        let p: Vec<Point3> = CORNERS
            .iter()
            .map(|c| Point3::new(c[0], c[1], c[2]))
            .collect();
        let edges = EDGES
            .iter()
            .map(|&[a, b]| RegionEdge {
                curve: Curve::Line(Line::through(p[a], p[b]).unwrap()),
                over: Extent1d::new(0.0, 1.0).unwrap(),
                ends: [a, b],
                accuracy: None,
            })
            .collect();
        // each ring: (edge, forward) in order, and three corners for its plane
        let rings: [Ring; 4] = [
            ([(0, true), (1, true), (2, true)], [0, 1, 2]),
            ([(0, true), (4, true), (3, false)], [0, 1, 3]),
            ([(1, true), (5, true), (4, false)], [1, 2, 3]),
            ([(2, true), (3, true), (5, false)], [2, 0, 3]),
        ];
        let faces = rings
            .iter()
            .zip(turns)
            .map(|((ring, [a, b, c]), as_listed)| {
                let mut uses: Vec<RegionUse> = ring
                    .iter()
                    .map(|&(edge, forward)| RegionUse {
                        edge,
                        sense: if forward {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        },
                        pcurve: None,
                        bound: None,
                    })
                    .collect();
                if !as_listed {
                    uses.reverse();
                    for u in &mut uses {
                        u.sense = u.sense.reversed();
                    }
                }
                RegionFace {
                    surface: plane(p[*a], p[*b], p[*c]),
                    uses,
                }
            })
            .collect();
        closed_region(
            &p,
            edges,
            faces,
            Point3::new(0.1, 0.1, 0.1),
            Document::default(),
        )
    }

    fn volume(body: &Brep) -> f64 {
        scx_mass::volume(
            body,
            scx_mass::RelAccuracy::new(1e-12).unwrap(),
            &mut scx_brep::op::Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    }

    #[test]
    fn a_tetrahedron_closes_whatever_turn_its_rings_are_given_in() {
        for turns in [[true; 4], [false; 4], [true, false, true, false]] {
            let (body, faces) = tetrahedron(turns).unwrap();
            assert_eq!(faces.len(), 4);
            assert_eq!(body.faces().count(), 4);
            assert_eq!(body.edges().count(), 6);
            let v = volume(&body);
            assert!((v - 1.0 / 6.0).abs() < 1e-12, "{turns:?}: {v}");
        }
    }

    /// A sixth of the solid the profile (0, `z0`), (`x0`, `z0`), the wall, (`x1`, `z1`), (0, `z1`)
    /// turns about z, on either side of `about` degrees; `meridian` is the wall's section at the
    /// angle whose cosine and sine it is given, from the bottom up, over its interval.
    fn sector(
        wall: &Surface,
        [x0, z0, x1, z1]: [f64; 4],
        meridian: impl Fn(Vec3) -> (Curve, Extent1d),
        about: f64,
    ) -> Result<(Brep, Vec<FaceId>), RegionError> {
        let sixth = std::f64::consts::FRAC_PI_3;
        let start = about.to_radians() - 0.5 * sixth;
        let dir = |a: f64| Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.0);
        let out = [dir(start), dir(start + sixth)];
        let on = |z: f64| Point3::new(0.0, 0.0, z);
        // the axis' ends, then the wall's corners: bottom and top at the start, then at the end
        let p = [
            on(z0),
            on(z1),
            on(z0) + out[0] * x0,
            on(z1) + out[0] * x1,
            on(z0) + out[1] * x0,
            on(z1) + out[1] * x1,
        ];
        let edge = |curve: Curve, over: Extent1d, ends: [usize; 2]| RegionEdge {
            curve,
            over,
            ends,
            accuracy: None,
        };
        let line = |a: usize, b: usize| {
            let l = Curve::Line(Line::through(p[a], p[b]).unwrap());
            edge(l, Extent1d::new(0.0, 1.0).unwrap(), [a, b])
        };
        let arc = |z: f64, x: f64, ends: [usize; 2]| {
            let at = Frame::new(on(z), Vec3::Z, out[0]).unwrap();
            let c = Circle::new(at, Length::from_mm(x), Sense::Forward).unwrap();
            edge(Curve::Circle(c), Extent1d::new(0.0, sixth).unwrap(), ends)
        };
        let up = |k: usize| {
            let (curve, over) = meridian(out[k]);
            edge(curve, over, [2 + 2 * k, 3 + 2 * k])
        };
        let edges = vec![
            line(0, 1),
            line(0, 2),
            line(0, 4),
            line(1, 3),
            line(1, 5),
            arc(z0, x0, [2, 4]),
            arc(z1, x1, [3, 5]),
            up(0),
            up(1),
        ];
        let rings: [(Surface, &[(usize, bool)]); 5] = [
            (
                wall.clone(),
                &[(5, true), (8, true), (6, false), (7, false)],
            ),
            (plane(p[0], p[2], p[4]), &[(1, true), (5, true), (2, false)]),
            (plane(p[1], p[3], p[5]), &[(3, true), (6, true), (4, false)]),
            (
                plane(p[0], p[2], p[1]),
                &[(1, true), (7, true), (3, false), (0, false)],
            ),
            (
                plane(p[0], p[4], p[1]),
                &[(2, true), (8, true), (4, false), (0, false)],
            ),
        ];
        let faces = rings
            .into_iter()
            .map(|(surface, ring)| RegionFace {
                surface,
                uses: ring
                    .iter()
                    .map(|&(edge, forward)| RegionUse {
                        edge,
                        sense: if forward {
                            Sense::Forward
                        } else {
                            Sense::Reversed
                        },
                        pcurve: None,
                        bound: None,
                    })
                    .collect(),
            })
            .collect();
        let inside = on(0.5 * (z0 + z1)) + dir(about.to_radians());
        closed_region(&p, edges, faces, inside, Document::default())
    }

    /// Row `PF9920`: a wall whose face lies over its surface's seam (its start line, at 0
    /// degrees) closes in uv as it does elsewhere, on every surface with a turn, the ring's
    /// both ways round at once. The volumes are a sixth of the turned solids', in closed form.
    #[test]
    fn a_wall_over_its_seam_closes_as_anywhere_else() {
        use std::f64::consts::{FRAC_PI_6, PI};
        let mm = Length::from_mm;
        let fw = Sense::Forward;
        // a segment from one corner to the other, and an arc about `c` out along `x`
        let straight = |a: [f64; 2], b: [f64; 2]| {
            move |out: Vec3| {
                let at = |[x, z]: [f64; 2]| Point3::new(0.0, 0.0, z) + out * x;
                (
                    Curve::Line(Line::through(at(a), at(b)).unwrap()),
                    Extent1d::new(0.0, 1.0).unwrap(),
                )
            }
        };
        let bowed = |c: f64, r: f64, half: f64| {
            move |out: Vec3| {
                // turned from `-half` up to `half` past `out`
                let first = out * scx_num::fmath::cos(half) - Vec3::Z * scx_num::fmath::sin(half);
                let f = Frame::new(Point3::ORIGIN + out * c, out.cross(Vec3::Z), first).unwrap();
                (
                    Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap()),
                    Extent1d::new(0.0, 2.0 * half).unwrap(),
                )
            }
        };
        let cylinder = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(5.0), fw).unwrap());
        let lean = scx_num::fmath::atan2(1.0, 2.0);
        let cone = Surface::Cone(Cone::new(Frame::WORLD, mm(4.0), lean, fw).unwrap());
        let sphere = Surface::Sphere(Sphere::new(Frame::WORLD, mm(5.0), fw).unwrap());
        let torus = Surface::Torus(Torus::new(Frame::WORLD, mm(5.0), mm(2.0), fw).unwrap());
        let (s3, s21) = (3.0_f64.sqrt(), 21.0_f64.sqrt());
        for about in [0.0, 10.0, -29.0, 90.0, 180.0] {
            let four = scx_num::fmath::asin(0.4);
            let got = [
                (
                    "cylinder",
                    sector(
                        &cylinder,
                        [5.0, -2.0, 5.0, 2.0],
                        straight([5.0, -2.0], [5.0, 2.0]),
                        about,
                    ),
                    100.0 * PI,
                ),
                (
                    "cone",
                    sector(
                        &cone,
                        [3.0, -2.0, 5.0, 2.0],
                        straight([3.0, -2.0], [5.0, 2.0]),
                        about,
                    ),
                    4.0 * PI * 49.0 / 3.0,
                ),
                (
                    "sphere",
                    sector(&sphere, [s21, -2.0, s21, 2.0], bowed(0.0, 5.0, four), about),
                    PI * (100.0 - 16.0 / 3.0),
                ),
                (
                    "torus",
                    sector(
                        &torus,
                        [5.0 + s3, -1.0, 5.0 + s3, 1.0],
                        bowed(5.0, 2.0, FRAC_PI_6),
                        about,
                    ),
                    PI * (58.0 - 2.0 / 3.0 + 10.0 * (s3 + 2.0 * PI / 3.0)),
                ),
            ];
            for (kind, got, whole) in got {
                let (body, _) = got.unwrap_or_else(|e| panic!("{kind} at {about}: {e:?}"));
                let v = volume(&body);
                assert!((v - whole / 6.0).abs() < 1e-9, "{kind} at {about}: {v}");
            }
        }
    }

    fn at(x: f64, y: f64) -> Point2<Ivl> {
        Point2::new(Ivl::from(x), Ivl::from(y))
    }

    /// Half a period between two uses is on neither turn: at the tie no whole number of periods is
    /// given, beside it only the nearer one ever is, and it is from a few roundings on.
    #[test]
    fn half_a_turn_between_two_uses_is_on_neither() {
        for (p, k) in [
            (1.0, 0.0),
            (1.0, 1.0),
            (1.0, -3.0),
            (10.0 * std::f64::consts::PI, 2.0),
        ] {
            let tie = (k + 0.5) * p;
            let of = |gap: f64| whole_turns(at(gap, 7.0), at(0.0, 0.0), [Some(p), None]);
            assert_eq!(of(tie), None, "{p} {k}");
            let step = |n: i64| tie + (n as f64) * tie.abs().max(p) * f64::EPSILON;
            for n in [1, 2, 8, 64] {
                for (gap, near) in [(step(-n), k), (step(n), k + 1.0)] {
                    let got = of(gap);
                    assert!(
                        got == Some([near, 0.0]) || (n < 8 && got.is_none()),
                        "{p} {k} {n}: {got:?}"
                    );
                }
            }
        }
        // both axes at once, each with its own count, and one that is not decided leaves none
        let both = [Some(1.0), Some(2.0)];
        assert_eq!(
            whole_turns(at(3.2, -4.1), at(0.1, 0.0), both),
            Some([3.0, -2.0])
        );
        assert_eq!(whole_turns(at(3.2, 1.0), at(0.1, 0.0), both), None);
        // an end known only to a period is on no turn, nor is one that is not bounded
        let wide = Point2::new(Ivl::new(2.0, 3.0), Ivl::from(0.0));
        assert_eq!(whole_turns(wide, at(0.0, 0.0), both), None);
        let none = Point2::new(Ivl::new(0.0, f64::INFINITY), Ivl::from(0.0));
        assert_eq!(whole_turns(none, at(0.0, 0.0), both), None);
    }

    /// A given use: its pcurve over its interval, and the way the loop runs it.
    type Given = (Curve2, [f64; 2], Sense);

    fn straight(from: [f64; 2], to: [f64; 2]) -> Curve2 {
        let (a, b) = (Point2::new(from[0], from[1]), Point2::new(to[0], to[1]));
        Curve2::Line(scx_curve::Line2::new(a, b - a).unwrap())
    }

    /// [`placed_loop`] of `uses` on `surface`: the pcurves it gives, and the edge not decided.
    fn placed(
        surface: &Surface,
        uses: &[Given],
    ) -> Result<(Vec<Curve2>, Option<usize>), RegionError> {
        // (no given use reads its edge's curve)
        let curve = Curve::Line(Line::through(Point3::ORIGIN, Point3::new(1.0, 0.0, 0.0)).unwrap());
        let edges: Vec<(EdgeId, Extent1d, Curve)> = uses
            .iter()
            .zip(0..)
            .map(|((_, [a, b], _), k)| {
                (
                    EdgeId::from_raw(k),
                    Extent1d::new(*a, *b).unwrap(),
                    curve.clone(),
                )
            })
            .collect();
        let uses = uses
            .iter()
            .enumerate()
            .map(|(edge, (pc, _, sense))| RegionUse {
                edge,
                sense: *sense,
                pcurve: Some(pc.clone()),
                bound: None,
            })
            .collect();
        placed_loop(4, surface, uses, &edges, Document::default().resolution())
            .map(|(uses, open)| (uses.into_iter().map(|u| u.3).collect(), open))
    }

    fn torus() -> Surface {
        let mm = Length::from_mm;
        Surface::Torus(Torus::new(Frame::WORLD, mm(5.0), mm(2.0), Sense::Forward).unwrap())
    }

    fn cone() -> Surface {
        let mm = Length::from_mm;
        Surface::Cone(Cone::new(Frame::WORLD, mm(4.0), 0.5, Sense::Forward).unwrap())
    }

    /// A square over the corner where a torus's two seams cross, its sides given on four copies of
    /// the turns, run forward and back: each is moved both ways round onto the first one's.
    #[test]
    fn a_loop_over_both_seams_is_moved_round_both() {
        let q = 0.125;
        let c = [[-q, -q], [q, -q], [q, q], [-q, q]];
        let on = |[x, y]: [f64; 2], [i, j]: [f64; 2]| [x + i, y + j];
        let one = [0.0, 1.0];
        for by in [[1.0, -1.0], [-2.0, 1.0], [0.0, 3.0]] {
            let given = [
                (straight(c[0], c[1]), one, Sense::Forward),
                (straight(on(c[2], by), on(c[1], by)), one, Sense::Reversed),
                (
                    straight(on(c[2], [1.0, 0.0]), on(c[3], [1.0, 0.0])),
                    one,
                    Sense::Forward,
                ),
                (straight(on(c[0], by), on(c[3], by)), one, Sense::Reversed),
            ];
            let want = [
                straight(c[0], c[1]),
                straight(c[2], c[1]),
                straight(c[2], c[3]),
                straight(c[0], c[3]),
            ];
            let (got, open) = placed(&torus(), &given).unwrap();
            assert_eq!((got.as_slice(), open), (want.as_slice(), None), "{by:?}");
        }
    }

    /// Review 1328G: a side so far out that its end is known only to a period (it is 3, and reads as
    /// 2) puts nothing on a turn. Alone it leaves the loop as it came, and says which joint is not
    /// decided; where another side has to be moved the loop is refused.
    #[test]
    fn a_side_whose_end_is_not_known_to_half_a_turn_moves_nothing() {
        let far = Curve2::Line(
            scx_curve::Line2::new(
                Point2::new(-9_007_199_456_067_582.0, 0.0),
                Vec2::new(67_108_865.0, 0.0),
            )
            .unwrap(),
        );
        let far = (far, [134_217_728.0, 134_217_729.0], Sense::Forward);
        let one = [0.0, 1.0];
        let up = (straight([0.0, 0.0], [0.0, 1.0]), one, Sense::Forward);
        let back = |u: f64| (straight([u, 1.0], [u - 0.25, 0.0]), one, Sense::Forward);
        let (got, open) = placed(&cone(), &[far.clone(), up.clone(), back(0.0)]).unwrap();
        assert_eq!(open, Some(1));
        assert_eq!(got[1], up.0);
        let refused = RegionError::Turns { face: 4, edge: 1 };
        assert_eq!(placed(&cone(), &[far, up, back(5.0)]).err(), Some(refused));
    }

    /// A side moved by a turn has to be stored moved: here a control point far out would take none of
    /// it. And a loop that comes back a turn on is not closed by moving its sides.
    #[test]
    fn a_move_not_stored_whole_or_not_closing_is_refused() {
        let one = [0.0, 1.0];
        let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let bent = |far: f64| {
            let points = vec![[1.25, 0.0], [far, 0.5], [1.5, 1.0]];
            let c = NurbsCurve::new(knots.clone(), points, None).unwrap();
            (Curve2::Nurbs(Arc::new(c)), one, Sense::Forward)
        };
        let first = (straight([0.5, 1.0], [0.25, 0.0]), one, Sense::Forward);
        let (got, open) = placed(&cone(), &[first.clone(), bent(2.0)]).unwrap();
        assert_eq!(open, None);
        assert_eq!(got[1].point(1.0), Point2::new(0.5, 1.0));
        let refused = |edge| Some(RegionError::Turns { face: 4, edge });
        assert_eq!(placed(&cone(), &[first, bent(1e17)]).err(), refused(1));
        // twice half way round, the second half given a turn back
        let round = [
            (straight([0.0, 0.0], [0.5, 0.0]), one, Sense::Forward),
            (straight([-0.5, 0.0], [0.0, 0.0]), one, Sense::Forward),
        ];
        assert_eq!(placed(&cone(), &round).err(), refused(0));
    }

    /// Review 1329J: a rational side is read from its numerators, so those have to be stored moved
    /// too, both ways round. Far out one takes a period with too many roundings, and is refused; so
    /// is one with a weight of three times the smallest number, where one step is a third of a turn
    /// and no enclosure is finer.
    #[test]
    fn a_weighted_side_has_to_have_its_numerators_moved_whole() {
        let one = [0.0, 1.0];
        let spline = |x: f64, w: Option<f64>| {
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
            let points = vec![[0.0, 0.0], [x, 1.0], [0.0, 2.0]];
            let side = NurbsCurve::new(knots, points, w.map(|w| vec![1.0, w, 1.0])).unwrap();
            Curve2::Nurbs(Arc::new(side))
        };
        let round = |x: f64, w: Option<f64>, over: [f64; 2]| {
            let forward = [
                (straight([0.75, 0.0], [1.0, 0.0]), one, Sense::Forward),
                (spline(x, w), over, Sense::Forward),
                (straight([1.0, 2.0], [0.75, 2.0]), one, Sense::Forward),
                (straight([0.75, 2.0], [0.75, 0.0]), one, Sense::Forward),
            ];
            // the same loop run back, from the side before the weighted one
            let [a, b, c, d] = forward
                .clone()
                .map(|(pc, over, _)| (pc, over, Sense::Reversed));
            [placed(&cone(), &forward), placed(&cone(), &[c, b, a, d])]
        };
        for (x, w) in [
            (0.5, None),
            (0.5, Some(3.0)),
            (0.3, Some(1.3)),
            (-0.7, Some(0.1)),
            (49.4375, None),
            (49.4375, Some(1.3)),
        ] {
            let was = spline(x, w).point(0.5);
            for got in round(x, w, one) {
                let (got, open) = got.unwrap_or_else(|e| panic!("{x} {w:?}: {e:?}"));
                assert_eq!(open, None);
                let now = got[1].point(0.5);
                let off = (now.x - was.x - 1.0).abs();
                let read = 2.0 * f64::EPSILON * now.x.abs();
                assert!(off <= MOVE_ROUNDINGS + read, "{x} {w:?}: {off:e}");
                assert_eq!(was.y.to_bits(), now.y.to_bits(), "{x} {w:?}");
            }
        }
        let refused = Some(RegionError::Turns { face: 4, edge: 1 });
        for (x, w) in [(0.5, f64::from_bits(3)), (1000.0, 1.3)] {
            for got in round(x, Some(w), one) {
                assert_eq!(got.err(), refused, "{x} {w:e}");
            }
        }
        // past its knots a side is no mean of its control points
        for got in round(0.5, None, [0.0, 1.0 + f64::EPSILON]) {
            assert_eq!(got.err(), refused);
        }
        // a numerator that is not its point's product to the last bit, as a cut curve's may be, stays
        // as it is along the axis that does not move
        let by_parts = |v: f64| {
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let h = vec![[0.3, v], [0.4, 2.0 * v]];
            NurbsCurve::from_homogeneous(knots, h, vec![0.7, 1.1]).unwrap()
        };
        let periods = [Some(1.0), None];
        let mut apart = 0;
        for n in 1..200 {
            let c = by_parts(0.01 * f64::from(n));
            let v = |c: &NurbsCurve<2>| c.weighted_points().unwrap()[0][1];
            apart += usize::from(v(&c) != c.points()[0][1] * 0.7);
            let was = Curve2::Nurbs(Arc::new(c));
            let now = shifted(&was, [1.0, 0.0], periods).unwrap();
            let over = Extent1d::new(0.0, 1.0).unwrap();
            assert!(moved_whole(&was, &now, [1.0, 0.0], periods, over), "{n}");
            let (Curve2::Nurbs(a), Curve2::Nurbs(b)) = (&was, &now) else {
                panic!("a spline moves to a spline");
            };
            assert_eq!(v(a).to_bits(), v(b).to_bits(), "{n}");
        }
        assert!(apart > 0);
    }

    /// Review 1329Z: large numerators that cancel on the short part a side uses. Made again from
    /// the points, one of them differs by a rounding and the side's middle rises by 1.7e-5 mm; kept,
    /// the side moves round and nowhere else, run both ways. The same numerators round the turn do
    /// not take a period whole, and are refused.
    #[test]
    fn numerators_that_cancel_do_not_move_a_side_along_its_wall() {
        let (big, half) = (151_182_848_820.300_57, 16_384.0 * f64::EPSILON);
        let one = [0.0, 1.0];
        let over = [0.5 - half, 0.5 + half];
        let spline = |h: Vec<[f64; 2]>| {
            let knots = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let c = NurbsCurve::from_homogeneous(knots, h, vec![0.7, 1.1]).unwrap();
            assert!(
                c.weighted_points()
                    .unwrap()
                    .iter()
                    .zip(c.points())
                    .zip([0.7, 1.1])
                    .any(|((h, p), w)| h[0] != p[0] * w || h[1] != p[1] * w)
            );
            Curve2::Nurbs(Arc::new(c))
        };
        let round = |side: &Curve2| {
            let [a, z] = over.map(|t| side.point(t).y);
            let forward = [
                (straight([0.75, a], [1.0, a]), one, Sense::Forward),
                (side.clone(), over, Sense::Forward),
                (straight([1.0, z], [0.75, z]), one, Sense::Forward),
                (straight([0.75, z], [0.75, a]), one, Sense::Forward),
            ];
            let [a, b, c, d] = forward
                .clone()
                .map(|(pc, over, _)| (pc, over, Sense::Reversed));
            [placed(&cone(), &forward), placed(&cone(), &[c, b, a, d])]
        };
        let side = spline(vec![[0.0, -big], [0.0, big]]);
        for got in round(&side) {
            let (got, open) = got.unwrap();
            assert_eq!(open, None);
            for t in [over[0], 0.5, over[1]] {
                let (was, now) = (side.point(t), got[1].point(t));
                assert_eq!(was.y.to_bits(), now.y.to_bits(), "{t}");
                assert!((now.x - 1.0).abs() < 1e-15, "{t}: {now:?}");
            }
        }
        let side = spline(vec![[-big, -1.0], [big, 1.0]]);
        let periods = [Some(1.0), None];
        let now = shifted(&side, [1.0, 0.0], periods).unwrap();
        let used = Extent1d::new(over[0], over[1]).unwrap();
        assert!(!moved_whole(&side, &now, [1.0, 0.0], periods, used));
    }

    #[test]
    fn a_use_naming_no_edge_is_refused() {
        let p = [Point3::new(0.0, 0.0, 0.0)];
        let faces = vec![RegionFace {
            surface: plane(
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.0, 1.0, 0.0),
            ),
            uses: vec![RegionUse {
                edge: 3,
                sense: Sense::Forward,
                pcurve: None,
                bound: None,
            }],
        }];
        let got = closed_region(&p, Vec::new(), faces, p[0], Document::default());
        assert_eq!(got.err(), Some(RegionError::Index));
    }
}
