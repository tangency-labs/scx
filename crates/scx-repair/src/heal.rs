// Written for solidcorex. Apache-2.0.
//! The certified heal (research 75 §6, RP1): each item a defect the check reports, done only
//! when every edit is certified within the accuracies the body records. No accuracy grows.
//!
//! **Short-edge clusters** ([`Cluster`]). Vertices joined by an edge and within coincidence
//! of each other (the check's `Finding::VerticesWithinCoincidence` for a pair an edge joins) are one
//! point the body records twice. Union-find over such edges gives the clusters; each is
//! merged into its survivor (the vertex of the largest reach, the lowest id on a tie) at the
//! target, the centre of the cluster's box, as the pin does. The edges with both ends in the
//! cluster are squeezed (removed with their uses); the others at the cluster are re-ended at
//! the target.
//!
//! **Certified, lines and planes exactly.** An item is done only when:
//!
//! - every vertex of the cluster is within the survivor's reach of the target ([`Spread`]),
//!   and every squeezed edge's curve is, by interval enclosures over 16 pieces ([`TooLong`]),
//!   so the merged point stands for each point it replaces;
//! - each re-ended edge is a line, rebuilt between its new ends, longer than its reach
//!   ([`NeighbourShort`]) and ending at its vertices within `re + rv` ([`EndOffVertex`]);
//! - each of its faces is a plane, and the use's new pcurve (the projection of the line, an
//!   affine map of the same parameter) lifts within the smaller of the edge's and the use's
//!   reach of the line ([`OffFace`]). The lift's gap is affine in the parameter, so its
//!   largest value is at an end; both ends are enclosed in intervals. That one bound answers
//!   the check's two questions for the use: the edge lies on the face within `re`, the use
//!   follows the edge within `rb`;
//! - the target is clear of every other vertex, by more than the larger reach ([`NotClear`]);
//! - no loop is left with all its uses squeezed or the survivor twice, and none with fewer
//!   than three uses unless it is a sliver collapsed with the item (below). A face whose
//!   one loop the item squeezes whole (a cap the cluster's short edges bound) vanishes with
//!   them, when it is a plane ([`FaceKind`]): its region lies in its boundary's hull, so
//!   within the survivor's reach of the target, as its edges are, and each edge's other use
//!   goes with it.
//!
//! **Slivers** ([`Sliver`], RP3). A face of one loop of two edges between the same two
//! vertices, whose curves' midpoints are within the larger edge reach of each other, is a
//! sliver: the body records one curve twice. It collapses onto the edge it keeps (a line
//! first, then the larger reach, then the lower id): the face goes, the other edge's use on
//! the face across is moved to the kept edge, and the other edge goes. Slivers come last,
//! after the pieces and the clusters. It is done only when:
//!
//! - the kept edge is left with two uses, and the sliver shares no face or edge with an
//!   earlier collapse or edit ([`SliverCause`]): what the pin does in a later round is
//!   refused here, so one pass stays the fixpoint;
//! - the face across is a plane ([`FaceKind`]), the kept edge a line ([`SliverCause`]), and
//!   its pcurve there lifts within the smaller of its reach and the use's ([`OffFace`]);
//! - last, as the one search: the two curves are within the kept edge's reach of each other
//!   both ways ([`NotCoincident`]). Two lines are bounded by their ends (the gap is affine);
//!   a curve's midpoint off a kept line's carrier is a floor that refuses at once; otherwise
//!   the certified curve-to-curve gap both ways.
//!
//! A cluster whose item would leave a loop of two lines it rebuilt collapses that loop the
//! same way, within the item.
//!
//! **Items in order.** Each item is certified against the items before it that were done:
//! their targets, their squeezed uses. A re-ended edge between two clusters is certified by
//! the later one with both new ends. So whether an item fails depends only on the items
//! below it that did not, and one pass is the fixpoint of 01 §5.2's `Skip` mode: every
//! skipped item is round 1.
//!
//! **B-spline ends** (RP2, [`ends`]). A NURBS edge at a cluster is re-ended by moving its
//! end control point to the target, and an edge's empty interior pieces ([`EmptyPieces`])
//! are cut, each certified on the check's own gaps; the pieces come first, as the pin cuts
//! them before it squeezes. A squeezed NURBS edge is also bounded by its control points.
//!
//! [`Spread`]: HealCause::Spread
//! [`TooLong`]: HealCause::TooLong
//! [`NeighbourShort`]: HealCause::NeighbourShort
//! [`EndOffVertex`]: HealCause::EndOffVertex
//! [`OffFace`]: HealCause::OffFace
//! [`NotClear`]: HealCause::NotClear
//! [`NotCoincident`]: HealCause::NotCoincident
//! [`FaceKind`]: HealCause::FaceKind
//! [`SliverCause`]: HealCause::Sliver

mod ends;
mod into;

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report, Skipped};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, UseGeom, VertexId};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Recorded;
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Bracket, Plane, Surface};

pub use self::ends::EmptyPieces;
use self::ends::Reshaped;
pub use self::into::squeezed_into;
use crate::error::{HealCause, RepairCause, RepairDefect, RepairError};
use crate::sliver::{Apart, Collapse, Side, Sliver, apart, keep_first, lift_line, side, slivers};

/// What a heal does with an item that fails (01 §5.2).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum OnItemFailure {
    /// No body: the lowest failing item's cause ([`RepairError::Cause`]).
    #[default]
    Stop,
    /// No body: every failing item's cause ([`RepairError::Items`]).
    Collect,
    /// The body with the failing items left as they were, each in
    /// [`Report::skipped`](scx_brep::op::Report).
    Skip,
}

/// One defect the heal treats as a unit.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum Item {
    /// Vertices within coincidence joined by edges. A loop it would leave as a sliver of
    /// two lines it rebuilt is collapsed with it, as a [`Sliver`] is.
    Cluster(Cluster),
    /// A NURBS edge's empty interior pieces (RP2).
    Pieces(EmptyPieces),
    /// A two-edge face of the body whose curves are within coincidence (RP3).
    Sliver(Sliver),
}

/// Vertices joined by edges and within coincidence of each other, to be one vertex.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Cluster {
    /// The vertices, in id order; at least two.
    pub vertices: Vec<VertexId>,
    /// The edges with both ends among them, in id order: squeezed by the heal.
    pub edges: Vec<EdgeId>,
    /// The vertex kept: of the largest reach, the lowest id on a tie.
    pub survivor: VertexId,
    /// Its reach: the allowance every point of the cluster is held to.
    pub reach: Length,
    /// Where the survivor goes: the centre of the cluster's box.
    pub target: Point3,
}

/// The heal's items for `body`, in order: each edge's empty pieces by edge id, then each
/// cluster by its lowest vertex id, then each sliver away from every cluster by its face id.
#[must_use]
pub fn items(body: &Brep) -> Vec<Item> {
    let clusters = clusters(body);
    let at: BTreeSet<VertexId> = clusters
        .iter()
        .flat_map(|c| c.vertices.iter().copied())
        .collect();
    let slivers = slivers(body, &at);
    ends::empty_pieces(body)
        .into_iter()
        .map(Item::Pieces)
        .chain(clusters.into_iter().map(Item::Cluster))
        .chain(slivers.into_iter().map(Item::Sliver))
        .collect()
}

/// Heals `body`: each [`Item`] done when every edit it makes is certified, in item order.
/// The body's accuracies are kept; an item that would need a larger one fails.
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] when `body` was finished under another resolution;
/// - by `on_failure`: [`RepairError::Cause`] with the lowest failing item's [`HealCause`],
///   or [`RepairError::Items`] with every one; under [`OnItemFailure::Skip`] none;
/// - [`RepairError::Exhausted`] when the budget runs out, [`RepairError::Cancelled`] when
///   `cx.stop` is set;
/// - [`RepairError::Defect`] when the certified edits do not finish: a bug.
pub fn heal(
    body: &Brep,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<HealCause>, RepairError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let mut budget = cx.budget();
    let found = body.vertices().len() + body.edges().len();
    budget
        .charge(found as u64)
        .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
    let items = items(body);
    let mut state = State::new(body, cx.stop);
    let mut failed: Vec<Skipped<HealCause>> = Vec::new();
    for (item, it) in items.iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let before = budget.used();
        match state.step(it, &mut budget) {
            Ok(Some(())) => {}
            Ok(None) => {
                cx.stop.check().map_err(|_| RepairError::Cancelled)?;
                return Err(RepairError::Exhausted { item, work: before });
            }
            Err(cause) => {
                if on_failure == OnItemFailure::Stop {
                    return Err(RepairError::Cause(RepairCause::Heal(cause)));
                }
                failed.push(Skipped {
                    item,
                    round: 1,
                    cause,
                });
            }
        }
    }
    if on_failure == OnItemFailure::Collect && !failed.is_empty() {
        return Err(RepairError::Items(
            failed
                .into_iter()
                .map(|s| Skipped {
                    item: s.item,
                    round: s.round,
                    cause: RepairCause::Heal(s.cause),
                })
                .collect(),
        ));
    }
    let (healed, changes) =
        if state.targets.is_empty() && state.reshaped.is_empty() && state.collapsed.is_empty() {
            (body.clone(), Changes::default())
        } else {
            state.apply(*cx.doc)?
        };
    // Last, as the pin's heal: wide accuracies tightened to what the healed body needs.
    let (healed, changes) = match crate::tighten::tighten_wide(&healed, &mut budget, cx)? {
        Some(t) => {
            let changes = changes.then(t.changes, &t.body, |o| o);
            (t.body, changes)
        }
        None => (healed, changes),
    };
    let work = budget.used();
    Ok(Done::new(
        healed,
        changes,
        Report::new(Vec::new(), failed, Vec::new(), work),
    ))
}

/// The reach of a recorded accuracy: finish's rule, at least the zone.
pub(crate) fn reach(recorded: Option<&Recorded>, res: Resolution) -> f64 {
    let zone = res.zone().mm();
    recorded.map_or(zone, |r| r.acc.reveal_length().mm().max(zone))
}

fn ivl3(p: Point3) -> Point3<Ivl> {
    p.map(Ivl::from)
}

/// The enclosed length of `v`; `None` when it overflows.
fn norm(v: Vec3<Ivl>) -> Option<Bracket> {
    let n = (v.x * v.x + v.y * v.y + v.z * v.z).sqrt();
    if !(n.lo.is_finite() && n.hi.is_finite()) {
        return None;
    }
    Bracket::new(n.lo.max(0.0), n.hi)
}

/// The enclosed distance between two stored points; `None` when it overflows.
fn distance(p: Point3, q: Point3) -> Option<Bracket> {
    norm(ivl3(p) - ivl3(q))
}

/// The clusters of `body`, by lowest vertex id.
fn clusters(body: &Brep) -> Vec<Cluster> {
    let res = body.resolution();
    let ids: Vec<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
    let index: BTreeMap<VertexId, usize> = ids.iter().enumerate().map(|(i, &v)| (v, i)).collect();
    let mut parent: Vec<usize> = (0..ids.len()).collect();
    for e in body.edges() {
        if !matches!(e.shape(), EdgeShape::Curve { .. }) {
            continue;
        }
        let [a, b] = e.ends();
        if a == b {
            continue;
        }
        let (Some(va), Some(vb), Some(&ia), Some(&ib)) =
            (body.vertex(a), body.vertex(b), index.get(&a), index.get(&b))
        else {
            continue;
        };
        let allowed = reach(va.accuracy(), res).max(reach(vb.accuracy(), res));
        let within = distance(va.point(), vb.point()).and_then(|d| d.exceeds(allowed));
        if within != Some(false) {
            continue;
        }
        let (ra, rb) = (root(&mut parent, ia), root(&mut parent, ib));
        // The lower index becomes the root, so a group's root is its lowest vertex.
        if let Some(slot) = parent.get_mut(ra.max(rb)) {
            *slot = ra.min(rb);
        }
    }
    let mut groups: BTreeMap<usize, Vec<VertexId>> = BTreeMap::new();
    for (i, &v) in ids.iter().enumerate() {
        groups.entry(root(&mut parent, i)).or_default().push(v);
    }
    groups
        .into_values()
        .filter(|g| g.len() >= 2)
        .filter_map(|g| cluster(body, g, res))
        .collect()
}

/// The root of `i`'s set, halving the path on the way.
fn root(parent: &mut [usize], mut i: usize) -> usize {
    loop {
        let Some(&p) = parent.get(i) else { return i };
        if p == i {
            return i;
        }
        let up = parent.get(p).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(i) {
            *slot = up;
        }
        i = up;
    }
}

/// The cluster of `vertices` (in id order).
fn cluster(body: &Brep, vertices: Vec<VertexId>, res: Resolution) -> Option<Cluster> {
    let members: BTreeSet<VertexId> = vertices.iter().copied().collect();
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut survivor: Option<(VertexId, f64)> = None;
    let mut edges = BTreeSet::new();
    for &id in &vertices {
        let v = body.vertex(id)?;
        let p = v.point();
        for ((l, h), c) in lo.iter_mut().zip(hi.iter_mut()).zip([p.x, p.y, p.z]) {
            *l = l.min(c);
            *h = h.max(c);
        }
        let r = reach(v.accuracy(), res);
        if survivor.is_none_or(|(_, best)| r > best) {
            survivor = Some((id, r));
        }
        for e in v.edges() {
            let [a, b] = e.ends();
            if members.contains(&a) && members.contains(&b) {
                edges.insert(e.id());
            }
        }
    }
    let (survivor, r) = survivor?;
    let [x, y, z] = [0, 1, 2].map(|k| match (lo.get(k), hi.get(k)) {
        (Some(&l), Some(&h)) => l + 0.5 * (h - l),
        _ => f64::NAN,
    });
    Some(Cluster {
        vertices,
        edges: edges.into_iter().collect(),
        survivor,
        reach: Length::from_mm(r),
        target: Point3::new(x, y, z),
    })
}

/// The largest distance from `p` of `curve` over `interval`, enclosed over [`PIECES`]
/// pieces; `None` when it overflows.
fn enclosed_distance(curve: &Curve, interval: Extent1d, p: Point3) -> Option<Bracket> {
    let (a, b) = (interval.min(), interval.max());
    let n = f64::from(PIECES);
    let mut worst: Option<Bracket> = None;
    for k in 0..PIECES {
        let (s, t) = (f64::from(k) / n, f64::from(k + 1) / n);
        let lo = a + (b - a) * s;
        let hi = if k + 1 == PIECES { b } else { a + (b - a) * t };
        let piece = Ivl::new(lo.min(hi), lo.max(hi));
        let d = norm(curve.point_over(piece) - ivl3(p))?;
        if worst.is_none_or(|w| d.upper() > w.upper()) {
            worst = Some(d);
        }
    }
    worst
}

/// The pcurve of the line from `e0` along `dir` on `plane` (its projection over `[0, 1]`)
/// and the larger of its lift's gaps from the line at its two ends; `None` when it
/// overflows. The gap is affine in the parameter, so the larger end bounds it everywhere.
fn lift(plane: &Plane, e0: Point3, dir: Vec3) -> Option<(Line2, Bracket)> {
    let f = plane.frame();
    let (o, x, y) = (f.origin(), *f.x(), *f.y());
    let uv = |e: Point3| {
        let d = e - o;
        Point2::new(d.dot(x), d.dot(y))
    };
    let e1 = e0 + dir;
    let (uv0, uv1) = (uv(e0), uv(e1));
    let duv = uv1 - uv0;
    let pcurve = Line2::new(uv0, duv).ok()?;
    let near = Point2::new(0.0, 0.0);
    let lift_at = |t: Ivl| {
        let u = Ivl::from(uv0.x) + t * Ivl::from(duv.x);
        let v = Ivl::from(uv0.y) + t * Ivl::from(duv.y);
        let s = plane.eval(u, v, near);
        let c = ivl3(e0) + dir.map(|d| t * Ivl::from(d));
        norm(s - c)
    };
    let (g0, g1) = (lift_at(Ivl::from(0.0))?, lift_at(Ivl::from(1.0))?);
    Some((pcurve, if g1.upper() > g0.upper() { g1 } else { g0 }))
}

/// The target `p` (reach `rc`) against vertex `v` at `q` (reach `rv`): clear past the
/// larger reach.
fn clear(v: VertexId, q: Point3, rv: f64, p: Point3, rc: f64) -> Result<(), HealCause> {
    let allowed = rv.max(rc);
    let distance = distance(p, q).ok_or_else(|| HealCause::NotFinite { at: v.into() })?;
    if distance.lower() > allowed {
        return Ok(());
    }
    Err(HealCause::NotClear {
        vertex: v,
        distance,
        allowed: Length::from_mm(allowed),
    })
}

/// Points binned in cubes of side twice a reach, by index (as `scx-check`'s clearance
/// sweep bins them).
struct Grid {
    side: f64,
    /// `None`: one cube holds every point.
    cells: Option<BTreeMap<[i64; 3], Vec<usize>>>,
    all: Vec<usize>,
}

/// Past this many sides a coordinate's quotient is no longer an exact integer's neighbour.
const EXACT: f64 = 4_503_599_627_370_496.0;

impl Grid {
    fn new(points: impl Iterator<Item = Point3>, reach: f64) -> Self {
        let side = 2.0 * reach;
        let points: Vec<Point3> = points.collect();
        let all: Vec<usize> = (0..points.len()).collect();
        let mut cells: BTreeMap<[i64; 3], Vec<usize>> = BTreeMap::new();
        for (i, &p) in points.iter().enumerate() {
            let Some(key) = cell(p, side) else {
                return Self {
                    side,
                    cells: None,
                    all,
                };
            };
            cells.entry(key).or_default().push(i);
        }
        Self {
            side,
            cells: Some(cells),
            all,
        }
    }

    /// The indices in the cube of `p` and its 26 neighbours: every point within the reach.
    fn near(&self, p: Point3) -> impl Iterator<Item = usize> + '_ {
        let (keys, all): (Vec<[i64; 3]>, &[usize]) = match (&self.cells, cell(p, self.side)) {
            (Some(_), Some([x, y, z])) => {
                let mut keys = Vec::with_capacity(27);
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        for dz in -1..=1 {
                            keys.push([x + dx, y + dy, z + dz]);
                        }
                    }
                }
                (keys, &[])
            }
            _ => (Vec::new(), &self.all),
        };
        let cells = self.cells.as_ref();
        all.iter().copied().chain(
            keys.into_iter()
                .filter_map(move |k| cells.and_then(|c| c.get(&k)))
                .flatten()
                .copied(),
        )
    }
}

/// The cube of `p`; `None` past [`EXACT`] sides or for a zero side.
fn cell(p: Point3, side: f64) -> Option<[i64; 3]> {
    if side <= 0.0 || !side.is_finite() {
        return None;
    }
    let k = |c: f64| {
        let q = (c / side).floor();
        #[expect(
            clippy::cast_possible_truncation,
            reason = "within 2^52, checked just before"
        )]
        (q.is_finite() && q.abs() < EXACT).then_some(q as i64)
    };
    Some([k(p.x)?, k(p.y)?, k(p.z)?])
}

/// A re-ended edge as certified: its new ends, its line and each face's pcurve.
#[derive(Debug, Clone)]
struct Rebuilt {
    ends: [VertexId; 2],
    line: Line,
    pcurves: BTreeMap<FaceId, Line2>,
}

/// What re-ending a cluster's edges found: the lines rebuilt, the NURBS edges re-ended,
/// and the loops they are used in.
struct ReEnded {
    rebuilt: BTreeMap<EdgeId, Rebuilt>,
    reshaped: BTreeMap<EdgeId, Reshaped>,
    faces: BTreeSet<(FaceId, usize)>,
}

/// What an item's certification found to do.
#[derive(Debug)]
struct Plan {
    rebuilt: BTreeMap<EdgeId, Rebuilt>,
    /// The NURBS edges it re-ends.
    reshaped: BTreeMap<EdgeId, Reshaped>,
    /// The item's squeezed uses, by face and loop index.
    squeezed_uses: BTreeMap<(FaceId, usize), usize>,
    /// The slivers it leaves, collapsed.
    collapses: Vec<Collapse>,
    /// The faces whose one loop it squeezes whole.
    vanished: Vec<FaceId>,
}

/// Squeezed uses counted by face and loop index.
type UseCounts = BTreeMap<(FaceId, usize), usize>;

/// The pieces a squeezed curve is enclosed over.
const PIECES: u32 = 16;

/// The items done so far.
struct State<'a> {
    body: &'a Brep,
    res: Resolution,
    /// Each vertex of a done cluster, to its survivor.
    merged: BTreeMap<VertexId, VertexId>,
    /// Each done cluster's survivor, to its target.
    targets: BTreeMap<VertexId, Point3>,
    squeezed: BTreeSet<EdgeId>,
    squeezed_uses: BTreeMap<(FaceId, usize), usize>,
    rebuilt: BTreeMap<EdgeId, Rebuilt>,
    /// Every vertex as `(id, point, reach)`, binned for the clearance test.
    points: Vec<(VertexId, Point3, f64)>,
    grid: Grid,
    stop: &'a Stop,
    /// The NURBS edges re-ended or cut, as they now stand.
    reshaped: BTreeMap<EdgeId, Reshaped>,
    /// The collapses done, in order.
    collapsed: Vec<Collapse>,
    /// Their faces (the slivers and the faces across) and edges (kept and merged): a later
    /// item editing one is refused.
    collapsed_faces: BTreeSet<FaceId>,
    collapsed_edges: BTreeSet<EdgeId>,
    /// The faces done clusters squeezed whole.
    vanished: BTreeSet<FaceId>,
    /// Survivors given a wider accuracy ([`squeezed_into`]); the heal itself grows none.
    widened: BTreeMap<VertexId, Arc<Recorded>>,
}

/// Charges `n` units, or returns `Ok(None)` from the enclosing certification.
macro_rules! charge {
    ($budget:expr, $n:expr) => {
        if $budget
            .charge(u64::try_from($n).unwrap_or(u64::MAX))
            .is_err()
        {
            return Ok(None);
        }
    };
}

impl<'a> State<'a> {
    fn new(body: &'a Brep, stop: &'a Stop) -> Self {
        Self::reaching(body, stop, 0.0)
    }

    /// [`State::new`] with the clearance grid binned for a cluster reach of at least
    /// `floor` (a [`squeezed_into`] cluster's reach is the other operand's vertex's).
    fn reaching(body: &'a Brep, stop: &'a Stop, floor: f64) -> Self {
        let res = body.resolution();
        let points: Vec<(VertexId, Point3, f64)> = body
            .vertices()
            .map(|v| (v.id(), v.point(), reach(v.accuracy(), res)))
            .collect();
        let widest = points.iter().map(|v| v.2).fold(floor, f64::max);
        let grid = Grid::new(points.iter().map(|v| v.1), widest);
        Self {
            body,
            res,
            merged: BTreeMap::new(),
            targets: BTreeMap::new(),
            squeezed: BTreeSet::new(),
            squeezed_uses: BTreeMap::new(),
            rebuilt: BTreeMap::new(),
            points,
            grid,
            stop,
            reshaped: BTreeMap::new(),
            collapsed: Vec::new(),
            collapsed_faces: BTreeSet::new(),
            collapsed_edges: BTreeSet::new(),
            vanished: BTreeSet::new(),
            widened: BTreeMap::new(),
        }
    }

    /// Certifies `item` against the items done and, when it is, does it; `Ok(None)` when
    /// the budget runs out or the caller stops.
    fn step(&mut self, item: &Item, budget: &mut Budget) -> Result<Option<()>, HealCause> {
        match item {
            Item::Cluster(c) => {
                let Some(plan) = self.certify(c, budget)? else {
                    return Ok(None);
                };
                self.accept(c, plan);
            }
            Item::Pieces(p) => {
                let Some(r) = self.cut_pieces(p, budget)? else {
                    return Ok(None);
                };
                self.reshaped.insert(p.edge, r);
            }
            Item::Sliver(s) => {
                let Some(collapse) = self.certify_sliver(s, budget)? else {
                    return Ok(None);
                };
                self.record(collapse);
            }
        }
        Ok(Some(()))
    }

    /// An edge an earlier collapse kept or merged: no later item edits it.
    fn collapsed_edge(&self, e: EdgeId) -> Result<(), HealCause> {
        if self.collapsed_edges.contains(&e) {
            return Err(HealCause::NeighbourKind { edge: e });
        }
        Ok(())
    }

    /// The vertex `v` is now (its survivor, once merged) and where it is.
    fn now(&self, v: VertexId) -> Option<(VertexId, Point3)> {
        match self.merged.get(&v) {
            Some(&s) => Some((s, *self.targets.get(&s)?)),
            None => Some((v, self.body.vertex(v)?.point())),
        }
    }

    /// The reach of vertex `v`; a survivor keeps its own.
    fn vertex_reach(&self, v: VertexId) -> f64 {
        self.body
            .vertex(v)
            .map_or_else(|| self.res.zone().mm(), |x| reach(x.accuracy(), self.res))
    }

    /// Certifies `c` against the items done; `Ok(None)` when the budget runs out.
    fn certify(&self, c: &Cluster, budget: &mut Budget) -> Result<Option<Plan>, HealCause> {
        let members: BTreeSet<VertexId> = c.vertices.iter().copied().collect();
        let rc = c.reach.mm();
        // Every vertex within the survivor's reach of the target.
        charge!(budget, c.vertices.len());
        for &v in &c.vertices {
            let Some(x) = self.body.vertex(v) else {
                continue;
            };
            let d = distance(x.point(), c.target)
                .ok_or_else(|| HealCause::NotFinite { at: v.into() })?;
            if d.upper() > rc {
                return Err(HealCause::Spread {
                    vertex: v,
                    distance: d,
                    allowed: c.reach,
                });
            }
        }
        let Some(squeezed_uses) = self.squeezed(c, budget)? else {
            return Ok(None);
        };
        let Some(ReEnded {
            rebuilt,
            reshaped,
            mut faces,
        }) = self.re_end(c, &members, budget)?
        else {
            return Ok(None);
        };
        faces.extend(squeezed_uses.keys().copied());
        let Some((collapses, vanished)) =
            self.loops(c, &members, &faces, &squeezed_uses, &rebuilt, budget)?
        else {
            return Ok(None);
        };
        if self.clearance(c, &members, budget)?.is_none() {
            return Ok(None);
        }
        let mut rebuilt = rebuilt;
        for x in &collapses {
            rebuilt.remove(&x.gone);
        }
        Ok(Some(Plan {
            rebuilt,
            reshaped,
            squeezed_uses,
            collapses,
            vanished,
        }))
    }

    /// The squeezed edges' uses by face and loop, each edge's curve within the survivor's
    /// reach of the target.
    fn squeezed(&self, c: &Cluster, budget: &mut Budget) -> Result<Option<UseCounts>, HealCause> {
        let mut uses: BTreeMap<(FaceId, usize), usize> = BTreeMap::new();
        for &e in &c.edges {
            self.collapsed_edge(e)?;
            charge!(budget, PIECES);
            let Some(edge) = self.body.edge(e) else {
                continue;
            };
            if let Some((curve, interval)) = self.shape_now(edge) {
                let not_finite = || HealCause::NotFinite { at: e.into() };
                let mut bound =
                    enclosed_distance(&curve, interval, c.target).ok_or_else(not_finite)?;
                // A NURBS curve lies in its control points' hull: often the tighter bound.
                if let Curve::Nurbs(n) = &curve
                    && let Some(hull) = ends::hull_bound(n, c.target)
                    && hull < bound.upper()
                {
                    bound = Bracket::new(bound.lower().min(hull), hull).ok_or_else(not_finite)?;
                }
                if bound.upper() > c.reach.mm() {
                    return Err(HealCause::TooLong {
                        edge: e,
                        bound,
                        allowed: c.reach,
                    });
                }
            }
            for u in edge.uses() {
                *uses.entry((u.face().id(), u.lp().index())).or_default() += 1;
            }
        }
        Ok(Some(uses))
    }

    /// Each edge at the cluster and not squeezed, rebuilt between its new ends (a NURBS
    /// edge re-ended by its control points) and certified; with the loops it is used in.
    fn re_end(
        &self,
        c: &Cluster,
        members: &BTreeSet<VertexId>,
        budget: &mut Budget,
    ) -> Result<Option<ReEnded>, HealCause> {
        let squeezed: BTreeSet<EdgeId> = c.edges.iter().copied().collect();
        let mut rebuilt = BTreeMap::new();
        let mut reshaped = BTreeMap::new();
        let mut faces = BTreeSet::new();
        for &v in &c.vertices {
            let Some(x) = self.body.vertex(v) else {
                continue;
            };
            for e in x.edges() {
                let id = e.id();
                if squeezed.contains(&id) || rebuilt.contains_key(&id) || reshaped.contains_key(&id)
                {
                    continue;
                }
                self.collapsed_edge(id)?;
                charge!(budget, 1 + e.uses().count());
                if let EdgeShape::Curve {
                    curve: Curve::Nurbs(_),
                    ..
                } = e.shape()
                {
                    let Some(r) = self.re_end_nurbs(c, members, e, budget)? else {
                        return Ok(None);
                    };
                    faces.extend(e.uses().map(|u| (u.face().id(), u.lp().index())));
                    reshaped.insert(id, r);
                    continue;
                }
                let EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } = e.shape()
                else {
                    return Err(HealCause::NeighbourKind { edge: id });
                };
                let re = reach(e.accuracy(), self.res);
                let [s, t] = e.ends().map(|end| {
                    if members.contains(&end) {
                        Some((c.survivor, c.target))
                    } else {
                        self.now(end)
                    }
                });
                let (Some((v0, e0)), Some((v1, e1))) = (s, t) else {
                    return Err(HealCause::NeighbourKind { edge: id });
                };
                let dir = e1 - e0;
                let idir = dir.map(Ivl::from);
                let length = norm(idir).ok_or_else(|| HealCause::NotFinite { at: id.into() })?;
                if length.lower() <= re {
                    return Err(HealCause::NeighbourShort {
                        edge: id,
                        length,
                        allowed: Length::from_mm(re),
                    });
                }
                let line =
                    Line::new(e0, dir).map_err(|_| HealCause::NotFinite { at: id.into() })?;
                // The line's end at 1 against its vertex; at 0 it is the vertex's own point.
                let gap = norm(ivl3(e0) + idir - ivl3(e1))
                    .ok_or_else(|| HealCause::NotFinite { at: id.into() })?;
                let allowed = re + self.vertex_reach(v1);
                if gap.upper() > allowed {
                    return Err(HealCause::EndOffVertex {
                        edge: id,
                        gap,
                        allowed: Length::from_mm(allowed),
                    });
                }
                let mut pcurves = BTreeMap::new();
                for u in e.uses() {
                    let face = u.face();
                    let Surface::Plane(plane) = face.surface() else {
                        return Err(HealCause::FaceKind { face: face.id() });
                    };
                    if !matches!(u.geom(), UseGeom::Pcurve { .. }) {
                        return Err(HealCause::FaceKind { face: face.id() });
                    }
                    faces.insert((face.id(), u.lp().index()));
                    if pcurves.contains_key(&face.id()) {
                        continue;
                    }
                    let allowed = re.min(reach(u.bound(), self.res));
                    let (pcurve, gap) = lift(plane, e0, dir)
                        .ok_or_else(|| HealCause::NotFinite { at: id.into() })?;
                    if gap.upper() > allowed {
                        return Err(HealCause::OffFace {
                            edge: id,
                            face: face.id(),
                            gap,
                            allowed: Length::from_mm(allowed),
                        });
                    }
                    pcurves.insert(face.id(), pcurve);
                }
                rebuilt.insert(
                    id,
                    Rebuilt {
                        ends: [v0, v1],
                        line,
                        pcurves,
                    },
                );
            }
        }
        Ok(Some(ReEnded {
            rebuilt,
            reshaped,
            faces,
        }))
    }

    /// Each loop at the cluster keeps a use, three or more if they are all lines, and
    /// passes the survivor once; or it is a sliver of two lines this item rebuilt, and is
    /// collapsed; or it is a plane face's one loop of edges this item squeezes, and the face
    /// vanishes.
    #[allow(clippy::type_complexity)]
    fn loops(
        &self,
        c: &Cluster,
        members: &BTreeSet<VertexId>,
        faces: &BTreeSet<(FaceId, usize)>,
        squeezed_uses: &BTreeMap<(FaceId, usize), usize>,
        rebuilt: &BTreeMap<EdgeId, Rebuilt>,
        budget: &mut Budget,
    ) -> Result<Option<(Vec<Collapse>, Vec<FaceId>)>, HealCause> {
        let squeezed: BTreeSet<EdgeId> = c.edges.iter().copied().collect();
        let mut collapses: Vec<Collapse> = Vec::new();
        let mut vanished: Vec<FaceId> = Vec::new();
        for &(f, l) in faces {
            let Some(lp) = self.body.face(f).and_then(|face| face.loops().nth(l)) else {
                continue;
            };
            charge!(budget, lp.len());
            let gone = squeezed_uses.get(&(f, l)).copied().unwrap_or(0)
                + self.squeezed_uses.get(&(f, l)).copied().unwrap_or(0);
            let kept: Vec<_> = lp
                .uses()
                .filter(|u| {
                    let e = u.edge().id();
                    !squeezed.contains(&e) && !self.squeezed.contains(&e)
                })
                .collect();
            if kept.is_empty() || gone >= lp.len() {
                let Some(face) = self.body.face(f) else {
                    continue;
                };
                // Squeezed whole by this item: the face is a point the cluster records.
                let whole = face.loops().len() == 1
                    && !self.collapsed_faces.contains(&f)
                    && lp.uses().all(|u| squeezed.contains(&u.edge().id()));
                if !whole {
                    return Err(HealCause::LoopVanishes { face: f });
                }
                if !matches!(face.surface(), Surface::Plane(_)) {
                    return Err(HealCause::FaceKind { face: f });
                }
                vanished.push(f);
                continue;
            }
            let lines = kept.iter().all(|u| {
                matches!(
                    u.edge().shape(),
                    EdgeShape::Curve {
                        curve: Curve::Line(_),
                        ..
                    }
                )
            });
            if kept.len() < 3 && lines {
                let one_loop = self.body.face(f).is_some_and(|x| x.loops().len() == 1);
                let (true, [a, b]) = (one_loop, kept.as_slice()) else {
                    return Err(HealCause::Sliver { face: f });
                };
                let Some(x) = self.collapse_rebuilt(
                    f,
                    [a.edge().id(), b.edge().id()],
                    rebuilt,
                    &collapses,
                    budget,
                )?
                else {
                    return Ok(None);
                };
                collapses.push(x);
                continue;
            }
            let at = kept
                .iter()
                .filter(|u| members.contains(&u.start().id()))
                .count();
            if at > 1 {
                return Err(HealCause::Pinch { face: f });
            }
        }
        Ok(Some((collapses, vanished)))
    }

    /// The sliver `f` a cluster leaves, of the two lines `pair` as this item rebuilt them,
    /// certified against the item's collapses so far.
    fn collapse_rebuilt(
        &self,
        f: FaceId,
        pair: [EdgeId; 2],
        rebuilt: &BTreeMap<EdgeId, Rebuilt>,
        pending: &[Collapse],
        budget: &mut Budget,
    ) -> Result<Option<Collapse>, HealCause> {
        let sliver = || HealCause::Sliver { face: f };
        let [a, b] = pair;
        if a == b {
            return Err(sliver());
        }
        let over = unit().ok_or_else(|| HealCause::NotFinite { at: f.into() })?;
        let (Some(ra), Some(rb)) = (rebuilt.get(&a), rebuilt.get(&b)) else {
            return Err(sliver());
        };
        let (ca, cb) = (Curve::Line(ra.line), Curve::Line(rb.line));
        let edge_reach = |e: EdgeId| {
            self.body
                .edge(e)
                .map_or_else(|| self.res.zone().mm(), |x| reach(x.accuracy(), self.res))
        };
        let sa = Side {
            id: a,
            curve: &ca,
            over,
            ends: ra.ends,
            reach: edge_reach(a),
        };
        let sb = Side {
            id: b,
            curve: &cb,
            over,
            ends: rb.ends,
            reach: edge_reach(b),
        };
        let (keep, gone) = keep_first(sa, sb);
        self.collapse(f, keep, gone, pending, budget)
    }

    /// Certifies the input sliver `s` against the items done.
    fn certify_sliver(
        &self,
        s: &Sliver,
        budget: &mut Budget,
    ) -> Result<Option<Collapse>, HealCause> {
        let sliver = HealCause::Sliver { face: s.face };
        for e in [s.keep, s.gone] {
            if self.squeezed.contains(&e)
                || self.rebuilt.contains_key(&e)
                || self.reshaped.contains_key(&e)
            {
                return Err(sliver);
            }
        }
        let (Some(keep), Some(gone)) = (side(self.body, s.keep), side(self.body, s.gone)) else {
            return Err(sliver);
        };
        self.collapse(s.face, keep, gone, &[], budget)
    }

    /// The collapse of the sliver `f` onto `keep`, certified; refused when it shares a face
    /// or an edge with a collapse done or `pending` in this item.
    fn collapse(
        &self,
        f: FaceId,
        keep: Side<'_>,
        gone: Side<'_>,
        pending: &[Collapse],
        budget: &mut Budget,
    ) -> Result<Option<Collapse>, HealCause> {
        let sliver = || HealCause::Sliver { face: f };
        let reversed = crate::sliver::reversed(&keep, &gone).ok_or_else(sliver)?;
        let (Some(ke), Some(ge)) = (self.body.edge(keep.id), self.body.edge(gone.id)) else {
            return Err(sliver());
        };
        charge!(budget, ke.uses().count() + ge.uses().count());
        // The faces across `gone`, and the uses `keep` is left with.
        let across: Vec<_> = ge.uses().filter(|u| u.face().id() != f).collect();
        let kept_uses = ke.uses().filter(|u| u.face().id() != f).count();
        if kept_uses + across.len() > 2
            || ge.uses().filter(|u| u.face().id() == f).count() != 1
            || ke.uses().filter(|u| u.face().id() == f).count() != 1
            || across
                .iter()
                .any(|u| ke.uses().any(|k| k.face().id() == u.face().id()))
        {
            return Err(sliver());
        }
        let mut faces: BTreeSet<FaceId> = self.collapsed_faces.clone();
        let mut edges: BTreeSet<EdgeId> = self.collapsed_edges.clone();
        for x in pending {
            faces.insert(x.face);
            faces.extend(x.pcurves.keys().copied());
            edges.extend([x.keep, x.gone]);
        }
        if faces.contains(&f)
            || edges.contains(&keep.id)
            || edges.contains(&gone.id)
            || across.iter().any(|u| faces.contains(&u.face().id()))
        {
            return Err(sliver());
        }
        let rk = keep.reach;
        let mut pcurves = BTreeMap::new();
        if !across.is_empty() {
            let Curve::Line(line) = keep.curve else {
                return Err(sliver());
            };
            for u in &across {
                charge!(budget, 1);
                let face = u.face();
                let Surface::Plane(plane) = face.surface() else {
                    return Err(HealCause::FaceKind { face: face.id() });
                };
                if !matches!(u.geom(), UseGeom::Pcurve { .. }) {
                    return Err(HealCause::FaceKind { face: face.id() });
                }
                let allowed = rk.min(reach(u.bound(), self.res));
                let (pcurve, gap) = lift_line(plane, line, keep.over)
                    .ok_or_else(|| HealCause::NotFinite { at: keep.id.into() })?;
                if gap.upper() > allowed {
                    return Err(HealCause::OffFace {
                        edge: keep.id,
                        face: face.id(),
                        gap,
                        allowed: Length::from_mm(allowed),
                    });
                }
                pcurves.insert(face.id(), (pcurve, keep.over));
            }
        }
        // The coincidence last: it is the one search; the rest is closed form.
        match apart(&keep, &gone, reversed, rk, budget, self.stop) {
            Apart::Within => {}
            Apart::Beyond(bound) => {
                return Err(HealCause::NotCoincident {
                    face: f,
                    keep: keep.id,
                    gone: gone.id,
                    bound,
                    allowed: Length::from_mm(rk),
                });
            }
            Apart::Short => return Ok(None),
            Apart::NotFinite => return Err(HealCause::NotFinite { at: f.into() }),
        }
        Ok(Some(Collapse {
            face: f,
            keep: keep.id,
            gone: gone.id,
            reversed,
            pcurves,
        }))
    }

    /// Records a certified collapse.
    fn record(&mut self, x: Collapse) {
        self.collapsed_faces.insert(x.face);
        self.collapsed_faces.extend(x.pcurves.keys().copied());
        self.collapsed_edges.extend([x.keep, x.gone]);
        self.rebuilt.remove(&x.gone);
        self.collapsed.push(x);
    }

    /// The target clear of every vertex outside the cluster, as it now stands.
    fn clearance(
        &self,
        c: &Cluster,
        members: &BTreeSet<VertexId>,
        budget: &mut Budget,
    ) -> Result<Option<()>, HealCause> {
        let (p, rc) = (c.target, c.reach.mm());
        // The survivor's reach is a vertex's, so within the grid's: its cubes hold every
        // vertex the target could be within reach of.
        for j in self.grid.near(p) {
            let Some(&(v, q, rv)) = self.points.get(j) else {
                continue;
            };
            if members.contains(&v) || self.merged.contains_key(&v) {
                continue;
            }
            charge!(budget, 1);
            clear(v, q, rv, p, rc)?;
        }
        for (&v, &q) in &self.targets {
            charge!(budget, 1);
            clear(v, q, self.vertex_reach(v), p, rc)?;
        }
        Ok(Some(()))
    }

    fn accept(&mut self, c: &Cluster, plan: Plan) {
        for &v in &c.vertices {
            self.merged.insert(v, c.survivor);
        }
        self.targets.insert(c.survivor, c.target);
        self.squeezed.extend(c.edges.iter().copied());
        for (k, n) in plan.squeezed_uses {
            *self.squeezed_uses.entry(k).or_default() += n;
        }
        self.rebuilt.extend(plan.rebuilt);
        self.reshaped.extend(plan.reshaped);
        self.collapsed_faces.extend(plan.vanished.iter().copied());
        self.vanished.extend(plan.vanished);
        for x in plan.collapses {
            self.record(x);
        }
    }

    /// The body with the done items' edits, finished.
    fn apply(self, doc: scx_brep::Document) -> Result<(Brep, Changes), RepairError> {
        let defect = || RepairError::Defect(RepairDefect::Draft);
        let interval = unit().ok_or_else(defect)?;
        let mut d = self.body.edit();
        for (&v, &p) in &self.targets {
            d.vertex_mut(v).ok_or_else(defect)?.point = p;
        }
        for (&v, acc) in &self.widened {
            d.vertex_mut(v).ok_or_else(defect)?.accuracy = Some(Arc::clone(acc));
        }
        let removed: BTreeSet<FaceId> = self
            .collapsed
            .iter()
            .map(|x| x.face)
            .chain(self.vanished.iter().copied())
            .collect();
        for &f in &removed {
            d.remove_face(f).ok_or_else(defect)?;
        }
        // Each merged edge to its kept one and whether it runs the other way; each kept
        // edge's pcurve on a face across.
        let merged: BTreeMap<EdgeId, (EdgeId, bool)> = self
            .collapsed
            .iter()
            .map(|x| (x.gone, (x.keep, x.reversed)))
            .collect();
        let moved: BTreeMap<(EdgeId, FaceId), (Line2, Extent1d)> = self
            .collapsed
            .iter()
            .flat_map(|x| x.pcurves.iter().map(move |(&g, &p)| ((x.keep, g), p)))
            .collect();
        let mut faces = BTreeSet::new();
        for &e in self
            .squeezed
            .iter()
            .chain(self.rebuilt.keys())
            .chain(merged.keys())
            .chain(self.reshaped.keys())
        {
            let edge = self.body.edge(e).ok_or_else(defect)?;
            faces.extend(edge.uses().map(|u| u.face().id()));
        }
        for &f in faces.difference(&removed) {
            let (squeezed, rebuilt, reshaped) = (&self.squeezed, &self.rebuilt, &self.reshaped);
            let (merged, moved) = (&merged, &moved);
            d.edit_face(f, |rec| {
                for lp in &mut rec.loops {
                    lp.uses.retain(|u| !squeezed.contains(&u.edge));
                    for u in &mut lp.uses {
                        if let Some(&(keep, reversed)) = merged.get(&u.edge) {
                            u.edge = keep;
                            if reversed {
                                u.sense = u.sense.reversed();
                            }
                        }
                        let pcurve = moved.get(&(u.edge, f)).copied().or_else(|| {
                            rebuilt
                                .get(&u.edge)
                                .and_then(|r| r.pcurves.get(&f))
                                .map(|&pc| (pc, interval))
                        });
                        if let Some((pc, over)) = pcurve {
                            u.geom = UseGeom::Pcurve {
                                curve: Curve2::Line(pc),
                                interval: over,
                            };
                        }
                        if let Some(r) = reshaped.get(&u.edge)
                            && let Some(pc) = r.pcurve(f, u.sense)
                        {
                            u.geom = UseGeom::Pcurve {
                                curve: pc.clone(),
                                interval: r.interval(),
                            };
                        }
                    }
                }
            })
            .ok_or_else(defect)?;
        }
        for (&e, r) in &self.rebuilt {
            let g = d.edge_mut(e).ok_or_else(defect)?;
            g.shape = EdgeShape::Curve {
                curve: Curve::Line(r.line),
                interval,
            };
            g.ends = r.ends;
        }
        for (&e, r) in &self.reshaped {
            if self.squeezed.contains(&e) {
                continue;
            }
            let g = d.edge_mut(e).ok_or_else(defect)?;
            g.shape = EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::clone(&r.curve)),
                interval: r.interval(),
            };
            g.ends = r.ends;
        }
        for &e in &self.squeezed {
            d.remove_edge(e).ok_or_else(defect)?;
        }
        for (&gone, &(keep, _)) in &merged {
            d.merge_edge(gone, keep).ok_or_else(defect)?;
        }
        // An edge at a merged vertex that keeps its curve ([`squeezed_into`]) ends at the
        // survivor; the heal's own edges there were all rebuilt, re-ended or squeezed.
        for (&v, &s) in &self.merged {
            let Some(x) = self.body.vertex(v).filter(|_| v != s) else {
                continue;
            };
            for e in x.edges() {
                let id = e.id();
                if self.squeezed.contains(&id)
                    || self.rebuilt.contains_key(&id)
                    || self.reshaped.contains_key(&id)
                    || merged.contains_key(&id)
                {
                    continue;
                }
                let g = d.edge_mut(id).ok_or_else(defect)?;
                g.ends = g.ends.map(|end| if end == v { s } else { end });
            }
        }
        for (&v, &s) in &self.merged {
            if v != s {
                d.merge_vertex(v, s).ok_or_else(defect)?;
            }
        }
        d.finish(&doc)
            .map_err(|u| RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))))
    }
}

/// The unit interval every rebuilt edge and pcurve runs over.
fn unit() -> Option<Extent1d> {
    Extent1d::new(0.0, 1.0)
}
