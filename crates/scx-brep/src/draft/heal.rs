// Written for solidcorex. Apache-2.0.
//! Clean-up after an operation (research 75 §6, BR11): faces on one surface that meet along
//! an edge become one face, and two edges on one curve that meet at a vertex nothing else
//! uses become one edge. SMLib does both (`Brep::merge_faces`,
//! `RemoveTopologicalEdgesAndVertices`) at the end of its Booleans; here they are [`Draft`]
//! methods, called by the Boolean's build stage, by repair and by the local operations.
//!
//! **What is one surface, one curve.** The surfaces' and curves' own `==` (the test the
//! cells and `Changes` already use): the same kind, the same frame, the same numbers. The
//! faces of one operand face cut apart, and the pieces of one cut edge, are equal in this
//! sense; two coplanar faces of different operands are not, and the Boolean's own merge
//! (which tests them with the surface intersection) keeps those.
//!
//! **Protected edges.** A caller's set of edges that mark a split made on purpose. A
//! protected edge is never removed by a face merge, and two faces that share one are never
//! merged. Two edges are joined only when both are protected or neither is; the survivor is
//! the lower id, and the report names the absorbed one so the caller can drop it from its
//! set. An id in the set that is not a live edge is [`Absent`], before anything is written.
//!
//! **Face merge** ([`Draft::merge_faces_across`], [`Draft::merge_faces`]). The faces
//! `a < b` on both sides of an edge with exactly two fins are merged when their surfaces
//! are equal, their sides are the same shells, and every edge only they bound is used in
//! opposite senses. Every such edge goes (the pair's *twins*), and the loops are walked
//! across them; `b` is merged into `a`. A twin whose two uses lie a period apart in uv (the
//! faces meet across a seam of the surface) stays as a seam when another twin is in step.
//! A pair is merged whole or not at all: it is left (and listed, [`Why`]) when a twin is
//! protected, when the walk leaves no loop or two outer ones, or when exact pcurves cannot
//! be written for a pair that meets across a seam only.
//!
//! **Edge join** ([`Draft::join_edges_at`], [`Draft::join_edges`]). Two edges that meet at a
//! vertex nothing else ends at, with equal curves whose parameters run on from one to the
//! other, bound by the same faces the same way, become one: the lower id keeps the curve
//! over the joined interval and the vertex goes. Each face's two uses become one with the
//! joined pcurve, when the two uses' pcurves are equal and run on likewise; where they do
//! not the join is left, so no pcurve is ever written at a guess. The joined edge's accuracy
//! is the larger of the two, kept as a bound no longer proved; where one of them states none,
//! no less than that one is measured to stand off its faces, within the document's resolution.
//!
//! **Atomic.** Each merge or join is planned from the draft as it stands, then written; a
//! refusal writes nothing. The batch methods report each merge made and each near miss, in
//! id order, and are deterministic.

use core::convert::Infallible;
use core::fmt;
use core::ops::ControlFlow;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::Arc;

use scx_base::union_find::Sets;
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Proofs, Reads, Recorded};
use scx_num::consts::ZONE_DEFAULT;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::{Point2, Vec2};
use scx_surface::{
    Aim, Bracket, GapError, Surface, curve_surface_gap, pcurve_edge_gap, pcurve_gap_under,
};

use super::Draft;
use super::curve_join;
use crate::document::Document;
use crate::error::Absent;
use crate::id::{EdgeId, Entity, FaceId, VertexId};
use crate::pcurve::{
    ExactLoop, FitCause, KeptUses, PcurveWriteError, gap_budget, placed, pole_segment, use_ends,
};
use crate::record::{EdgeGeom, EdgeShape, EdgeUse, FaceRecord, Fin, LoopRecord, UseGeom};
use crate::slit::{places, under_half_a_wrap};
use crate::tables::Tables;

/// Two uses of one edge whose middles are this close in uv, and under half a wrap apart, lie in
/// one window of the surface ([`close`]); others only where a short way on it joins them
/// ([`step_between`]). It is a length of the parameters, so it is not independent of their scale:
/// a net that winds more than once in a domain of a few 1e-7 is not told from one that does not.
const SAME_UV: f64 = 1e-7;

/// How far the end of one edge's interval may be from the start of the next's, relative,
/// and still run on: a few units in the last place of the parameter.
pub(super) const RUN_ON: f64 = 1e-12;

/// The most a join of two edges on one curve may move them where the caller names no gap: a
/// joint's share ([`curve_join::JOINT`]) of the default zone. A
/// parameter's few units in the last place are more than this only at a radius or length past 1e3.
const LINK: f64 = curve_join::JOINT * ZONE_DEFAULT;

/// A face merge that was made.
#[derive(Debug, Clone, PartialEq)]
pub struct FaceMerge {
    /// The face merged into `survivor`: gone.
    pub absorbed: FaceId,
    /// The lower of the two ids: holds the loops of both.
    pub survivor: FaceId,
    /// The edges removed, in id order: the edges only the two faces bounded.
    pub removed: Vec<EdgeId>,
}

/// An edge join that was made.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EdgeJoin {
    /// The edge joined onto `survivor`: gone.
    pub absorbed: EdgeId,
    /// The lower of the two ids: runs over both.
    pub survivor: EdgeId,
    /// The vertex between them: gone.
    pub vertex: VertexId,
}

/// Why two faces on one surface, or two edges on one curve, were left as they are.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Why {
    /// An edge the faces share is protected, or the edges are protected one and not the
    /// other.
    Protected,
    /// The faces' sides are not the same shells.
    Sides,
    /// A shared edge is used in one sense by both faces: their loops run against each other.
    Orientation,
    /// Walking the loops across the shared edges gave no loop, or two outer loops.
    Loops,
    /// The faces meet across a seam only, and exact pcurves could not be written for the
    /// merged loops; or a search failed inside the fit of a joined edge's pcurve.
    Pcurves(PcurveWriteError),
    /// The edges' fins differ: not the same faces in the same senses.
    Fins,
    /// The edges' parameters do not run on from one to the other.
    Interval,
    /// A face's loops do not pass the vertex from one edge to the other, or two uses'
    /// pcurves are not equal and running on.
    Uses,
    /// The edges' curves do not join as one: the longer edge's line or conic does not take
    /// the other's curve (a curve that is not straight on the line, or not an arc of the
    /// same conic).
    Curves,
}

impl fmt::Display for Why {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Protected => f.write_str("a protected edge"),
            Self::Sides => f.write_str("the faces' sides are different shells"),
            Self::Orientation => f.write_str("a shared edge is used in one sense by both faces"),
            Self::Loops => f.write_str("the merged loops are not one outer loop and its holes"),
            Self::Pcurves(e) => write!(f, "exact pcurves for the merged loops: {e}"),
            Self::Fins => f.write_str("the edges' fins differ"),
            Self::Interval => f.write_str("the edges' parameters do not run on"),
            Self::Uses => f.write_str("the uses at the vertex are not one pcurve running on"),
            Self::Curves => f.write_str("the edges' curves do not join as one"),
        }
    }
}

/// Why a merge or join asked for by name was not made. Nothing is written.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum Refusal {
    /// The draft holds no such edge or vertex, or a protected id is not a live edge.
    Absent(Absent),
    /// The entity is not a candidate: not an edge of two faces on one surface, or not a
    /// vertex of two edges on one curve.
    NotACandidate,
    /// The candidate was left, for this reason.
    Left(Why),
    /// The budget ran out before two curves were joined or while a face's pcurves were fitted: no
    /// answer about the candidate.
    Exhausted(Exhausted),
    /// The stop flag was set while a face's pcurves were fitted: no answer either.
    Stopped,
}

impl fmt::Display for Refusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Absent(a) => a.fmt(f),
            Self::NotACandidate => {
                f.write_str("not two faces on one surface or two edges on one curve")
            }
            Self::Left(w) => write!(f, "left: {w}"),
            Self::Exhausted(x) => x.fmt(f),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl core::error::Error for Refusal {}

impl From<Absent> for Refusal {
    fn from(a: Absent) -> Self {
        Self::Absent(a)
    }
}

impl From<Skip> for Refusal {
    fn from(s: Skip) -> Self {
        match s {
            Skip::Silent => Self::NotACandidate,
            Skip::Left(w) => Self::Left(w),
        }
    }
}

/// A near miss: faces on one surface or edges on one curve that were left, and why.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Left {
    /// The edge between the faces, or the vertex between the edges.
    pub at: Entity,
    /// Why they were left.
    pub why: Why,
}

/// What a batch merge or join, or [`Draft::heal`], did.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Healed {
    /// The face merges made, in the order made.
    pub faces: Vec<FaceMerge>,
    /// The edge joins made, in the order made.
    pub edges: Vec<EdgeJoin>,
    /// The near misses at the end: candidates that stay as they are.
    pub left: Vec<Left>,
}

/// A candidate that is not merged: silently not a candidate, or left for a reason.
pub(super) enum Skip {
    Silent,
    Left(Why),
}

/// The edges at each vertex, an edge twice at a vertex it starts and ends at.
#[derive(Clone)]
pub(super) struct Stars {
    at: Vec<Vec<EdgeId>>,
    /// The vertices read, sorted, where not all are: `at` has a star for each.
    only: Option<Vec<VertexId>>,
}

impl Stars {
    pub(super) fn of(t: &Tables) -> Self {
        let mut at: Vec<Vec<EdgeId>> = vec![Vec::new(); t.vertices.slots()];
        for (id, geom) in t.edges.iter() {
            for v in geom.ends {
                if v.index() >= at.len() {
                    at.resize(v.index() + 1, Vec::new());
                }
                if let Some(star) = at.get_mut(v.index()) {
                    star.push(id);
                }
            }
        }
        Self { at, only: None }
    }

    /// The stars of `only` alone, for one join or merge: any other vertex has none here.
    fn at(t: &Tables, mut only: Vec<VertexId>) -> Self {
        only.sort_unstable();
        only.dedup();
        let mut at: Vec<Vec<EdgeId>> = vec![Vec::new(); only.len()];
        for (id, geom) in t.edges.iter() {
            for v in geom.ends {
                if let Ok(i) = only.binary_search(&v)
                    && let Some(star) = at.get_mut(i)
                {
                    star.push(id);
                }
            }
        }
        Self {
            at,
            only: Some(only),
        }
    }

    /// Where `v`'s star is in `at`.
    fn slot(&self, v: VertexId) -> Option<usize> {
        match &self.only {
            Some(only) => only.binary_search(&v).ok(),
            None => Some(v.index()),
        }
    }

    pub(super) fn star(&self, v: VertexId) -> &[EdgeId] {
        let star = self.slot(v).and_then(|i| self.at.get(i));
        star.map_or(&[], Vec::as_slice)
    }

    fn star_mut(&mut self, v: VertexId) -> Option<&mut Vec<EdgeId>> {
        self.slot(v).and_then(|i| self.at.get_mut(i))
    }

    /// `edge`, which ran between `ends`, is gone.
    fn drop_edge(&mut self, edge: EdgeId, ends: [VertexId; 2]) {
        for v in ends {
            if let Some(star) = self.star_mut(v)
                && let Some(i) = star.iter().position(|&e| e == edge)
            {
                star.remove(i);
            }
        }
    }

    /// `gone` is `keep` at the vertices `ends`.
    fn rename(&mut self, gone: EdgeId, keep: EdgeId, ends: [VertexId; 2]) {
        for v in ends {
            if let Some(star) = self.star_mut(v) {
                for e in star.iter_mut().filter(|e| **e == gone) {
                    *e = keep;
                }
            }
        }
    }
}

/// A use, by face, loop and position.
type At = (FaceId, usize, usize);

/// A planned face merge.
pub(super) struct FacePlan {
    survivor: FaceId,
    absorbed: FaceId,
    twins: Vec<EdgeId>,
    loops: Vec<LoopRecord>,
    /// The fins of each edge the absorbed face keeps, with it replaced by the survivor in
    /// place, so the radial order is as it was.
    fixes: Vec<(EdgeId, Vec<Fin>)>,
}

/// A planned merge of a group of faces into the lowest.
struct GroupPlan {
    survivor: FaceId,
    absorbed: Vec<FaceId>,
    twins: Vec<EdgeId>,
    loops: Vec<LoopRecord>,
    fixes: Vec<(EdgeId, Vec<Fin>)>,
}

/// A planned edge join.
pub(super) struct JoinPlan {
    keep: EdgeId,
    gone: EdgeId,
    vertex: VertexId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    gone_ends: [VertexId; 2],
    accuracy: Option<Arc<Recorded>>,
    faces: Vec<(FaceId, Vec<LoopRecord>)>,
}

/// Two edges meeting at a free vertex, `first` running into it, `second` out of it, each
/// with its record.
struct Pair<'a> {
    first: (EdgeId, &'a EdgeGeom),
    second: (EdgeId, &'a EdgeGeom),
    /// Whether they are bound by the same faces the same way.
    same_fins: bool,
    /// The faces of `first`'s fins.
    faces: Vec<FaceId>,
}

/// What two edges meeting at a free vertex need to be one.
pub(super) struct Link<'a> {
    first: EdgeId,
    second: EdgeId,
    curve: &'a Curve,
    interval: Extent1d,
    /// How far the joined edge may stand from the two ([`link`]).
    by: f64,
    pub(super) ends: [VertexId; 2],
    pub(super) faces: Vec<FaceId>,
}

/// A maximal run of edges on one curve through free vertices: `verts[j]` is between
/// `edges[j]` and `edges[j + 1]`.
pub(super) struct Chain {
    pub(super) edges: Vec<EdgeId>,
    pub(super) verts: Vec<VertexId>,
}

/// What the joinable pairs through a vertex make.
pub(super) enum Walk {
    Chain(Chain),
    /// A closed ring, with a joinable pair at each of its vertices.
    Ring(Vec<VertexId>),
    /// One join or none.
    One,
}

/// A planned join of a whole chain into its lowest edge.
pub(super) struct ChainPlan {
    keep: EdgeId,
    gone: Vec<(EdgeId, [VertexId; 2])>,
    verts: Vec<VertexId>,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    accuracy: Option<Arc<Recorded>>,
    faces: Vec<(FaceId, Vec<LoopRecord>)>,
}

fn use_mid(g: &UseGeom) -> Point2 {
    match g {
        UseGeom::Pcurve { curve, interval } => curve.point(interval.mid()),
        UseGeom::Point(p) => *p,
    }
}

/// Whether a step `d` between two uses' places on `surface` is none: within [`SAME_UV`], and
/// under half a wrap, which a seam's never is however narrow the surface's domain.
fn close(surface: &Surface, d: Vec2) -> bool {
    d.length() <= SAME_UV && under_half_a_wrap(surface, d)
}

/// The step in uv from the use `y` of an edge to the use `x`, by two faces on `face`'s surface:
/// `None` where they lie in one window of its parameters. Each traces the edge to within its
/// own bound (or `zone`), so two fits of one image can stand farther apart than [`SAME_UV`]
/// (row `PF7262`). They are in one window where, at one parameter of the edge, they are under
/// half the surface's wrap apart (across a seam they are a whole one, however small the
/// surface is there), and
/// - within [`SAME_UV`], or
/// - joined by a way on the surface proved no longer than the two bounds
///   ([`Surface::within_reach`]). A net that winds more than one turn has a wrap wider than a
///   turn, and its turns may lie on each other in space; the way between them is the turn.
///
/// Uses not proved to be in one window are a step apart.
fn step_between(face: &FaceRecord, x: &EdgeUse, y: &EdgeUse, zone: f64) -> Option<Vec2> {
    let bound = |u: &EdgeUse| {
        u.bound
            .as_ref()
            .map_or(zone, |r| r.acc.length().mm().max(zone))
    };
    let shared = places(x, y);
    let [p, q] = shared.unwrap_or_else(|| [use_mid(&x.geom), use_mid(&y.geom)]);
    let d = p - q;
    let one = close(&face.surface, d)
        || (shared.is_some()
            && under_half_a_wrap(&face.surface, d)
            && face.surface.within_reach(p, q, bound(x) + bound(y)));
    (!one).then_some(d)
}

/// `uses` with a pole that two merged faces each passed passed once: where the edge between
/// them ended at the pole, their two uses of its collapsed edge follow each other, and one use
/// runs over both. `None` where two such uses do not run on in uv, or where the loop comes
/// back to the pole later, which no loop of one face may.
fn pole_once(t: &Tables, uses: &[EdgeUse]) -> Option<Vec<EdgeUse>> {
    let pole = |u: &EdgeUse| {
        t.edges
            .get(u.edge)
            .is_some_and(|g| g.shape == EdgeShape::Collapsed)
    };
    let again = |a: &EdgeUse, b: &EdgeUse| a.edge == b.edge && a.sense == b.sense && pole(a);
    let n = uses.len();
    // Start where no run is cut in two.
    let start = (0..n).find(|&i| match (uses.get((i + n - 1) % n), uses.get(i)) {
        (Some(a), Some(b)) => n == 1 || !again(a, b),
        _ => false,
    })?;
    let mut out: Vec<EdgeUse> = Vec::with_capacity(n);
    for u in uses.iter().cycle().skip(start).take(n) {
        match out.last_mut() {
            Some(last) if again(last, u) => last.geom = run_over(last, u)?,
            _ => out.push(u.clone()),
        }
    }
    let mut poles = BTreeSet::new();
    out.iter()
        .filter(|u| pole(u))
        .all(|u| poles.insert(u.edge))
        .then_some(out)
}

/// [`pole_once`] for a loop whose pcurves are written again.
fn poles_once(t: &Tables, seq: &mut Vec<(EdgeId, Sense)>) {
    let again = |a: &(EdgeId, Sense), b: &(EdgeId, Sense)| {
        a == b
            && t.edges
                .get(a.0)
                .is_some_and(|g| g.shape == EdgeShape::Collapsed)
    };
    seq.dedup_by(|b, a| again(a, b));
    if seq.len() > 1 && matches!((seq.first(), seq.last()), (Some(a), Some(b)) if again(a, b)) {
        seq.pop();
    }
}

/// The geometry of one use of a pole over `a` and then `b`, which start where the other ends.
fn run_over(a: &EdgeUse, b: &EdgeUse) -> Option<UseGeom> {
    let ends = |u: &EdgeUse| match &u.geom {
        UseGeom::Pcurve { curve, interval } => use_ends(curve, *interval, u.sense),
        UseGeom::Point(p) => [*p, *p],
    };
    let ([p, q], [r, s]) = (ends(a), ends(b));
    // A pole is one line of the parameters: both uses lie along it, the same way.
    let (a_run, b_run) = (q - p, s - r);
    let flat = |x: f64, y: f64| x.abs() <= RUN_ON && y.abs() <= RUN_ON;
    let along = a_run.dot(b_run) >= 0.0 && (flat(a_run.x, b_run.x) || flat(a_run.y, b_run.y));
    if (r - q).length() > SAME_UV || !along {
        return None;
    }
    if p == s {
        return Some(UseGeom::Point(p));
    }
    pole_segment(p, s, a.sense, a.edge).ok()
}

/// The fins of `edge`, a pole's two that are now one ([`pole_once`]) once.
fn fins_once(t: &Tables, edge: EdgeId, fins: impl Iterator<Item = Fin>) -> Vec<Fin> {
    let pole = t
        .edges
        .get(edge)
        .is_some_and(|g| g.shape == EdgeShape::Collapsed);
    let mut out: Vec<Fin> = Vec::new();
    for f in fins {
        if !(pole && out.contains(&f)) {
            out.push(f);
        }
    }
    out
}

/// `loops` with the outer loop first, the others in their order: each loop's turn in uv
/// proved by its certified signed area ([`LoopRecord::is_outer`]), not a sampled polygon's
/// (research 80, EC2). `None`, the faces left as they are, where a turn does not show or
/// more than one loop runs counter-clockwise.
fn outer_first<T>(
    surface: &Surface,
    loops: Vec<T>,
    record: impl Fn(&T) -> &LoopRecord,
) -> Option<Vec<T>> {
    let mut keyed = Vec::with_capacity(loops.len());
    for l in loops {
        keyed.push((record(&l).is_outer(surface)?, l));
    }
    if keyed.iter().filter(|(outer, _)| *outer).count() > 1 {
        return None;
    }
    keyed.sort_by_key(|(outer, _)| !outer);
    Some(keyed.into_iter().map(|(_, l)| l).collect())
}

/// A closed curve's period.
const fn period(c: &Curve) -> Option<f64> {
    match c {
        Curve::Circle(_) | Curve::Ellipse(_) => Some(core::f64::consts::TAU),
        _ => None,
    }
}

/// The interval of two edges on equal curves, `i0` then `i1`, when `i1` runs on from `i0`
/// (up to a whole period of a closed curve) and the joined edge covers at most one period.
fn run_on(curve: &Curve, i0: Extent1d, i1: Extent1d) -> Option<Extent1d> {
    let shift = i0.max() - i1.min();
    let p = period(curve);
    let scale = 1.0 + i0.max().abs().max(i1.min().abs());
    let fits = shift.abs() <= RUN_ON * scale
        || p.is_some_and(|p| {
            let k = (shift / p).round();
            k != 0.0 && (shift - k * p).abs() <= RUN_ON * (scale + p)
        });
    if !fits {
        return None;
    }
    // no turn between them: both intervals are the one curve's own parameters, and `shift` is
    // the rounding of the joint, which would carry the end past an open curve's domain
    let turns = p.is_some_and(|p| (shift / p).round() != 0.0);
    let end = if turns { i1.max() + shift } else { i1.max() };
    if p.is_some_and(|p| end - i0.min() > p * (1.0 + RUN_ON)) {
        return None;
    }
    Extent1d::new(i0.min(), end)
}

/// The larger of two recorded accuracies, as a bound no longer proved. Equal ones are
/// kept as they are. What either side owes is kept ([`Basis::join`]).
pub(crate) fn larger(
    a: Option<&Arc<Recorded>>,
    b: Option<&Arc<Recorded>>,
) -> Option<Arc<Recorded>> {
    match (a, b) {
        (None, None) => None,
        _ if a == b => a.cloned(),
        (Some(r), None) | (None, Some(r)) => Some(Arc::new(unproved(r))),
        (Some(r), Some(s)) => {
            let (big, small) = if r.acc >= s.acc { (r, s) } else { (s, r) };
            let mut kept = unproved(big);
            kept.basis = kept.basis.join(small.basis);
            Some(Arc::new(kept))
        }
    }
}

/// How far the curve of edge `id`, which bounds the face of `rec`, may lie from its surface: the
/// upper end of its distance from the surface, or from a use's image where that is less (a
/// surface's nearest point is found from a net only slowly, so the image is read first). `zone`
/// where neither search bounds it closer: an edge that states no accuracy is within it. Where
/// the distance is proved to be more than `zone`, its own upper end. A figure at or under
/// `floor` is not made finer.
///
/// The sample site [`BoundSite::PcurveEdgeGap`](scx_num::cert::BoundSite::PcurveEdgeGap)
/// ([`pcurve_gap_under`], row PF8014), for each use. The Prove arm is the searches above. Under
/// [`Proofs::Sample`] a use whose largest distance seen at the pin's samples, twice over, is
/// within `zone` states that twice, and the basis it owes is given with the figure; any other
/// use is searched as under Prove. No width is added to what is seen: the searches read these
/// joins to `1e-13` or so, and the join's own move is counted beside it.
fn off_face(
    proofs: Proofs,
    rec: &FaceRecord,
    id: EdgeId,
    (curve, interval): (&Curve, &Extent1d),
    floor: f64,
    zone: f64,
) -> (f64, Option<Basis>) {
    let surface = &rec.surface;
    let mut least = zone;
    let mut owed = None;
    for u in rec.loops.iter().flat_map(|l| &l.uses) {
        if u.edge != id || least <= floor {
            continue;
        }
        let UseGeom::Pcurve { curve: pc, .. } = &u.geom else {
            continue;
        };
        let known = least;
        let Ok(read) = pcurve_gap_under(
            proofs,
            (surface, pc, curve, interval),
            Length::from_mm(zone),
            || {
                Ok::<_, Infallible>(searched_off(
                    surface,
                    pc,
                    (curve, interval),
                    (known, floor, zone),
                ))
            },
            |twice| ControlFlow::Continue(twice.mm()),
        );
        let (read, stamp) = read.into_parts();
        match read {
            ControlFlow::Break(past) => return (past, None),
            ControlFlow::Continue(g) if g < least => {
                least = g;
                owed = stamp.into_basis();
            }
            ControlFlow::Continue(_) => {}
        }
    }
    (least, owed)
}

/// The Prove arm of [`off_face`] for one use, of image `pc`: the least of `known` and what the
/// searches bound the distance by, or `Break` with its upper end where it is proved to be more
/// than `zone`.
fn searched_off(
    surface: &Surface,
    pc: &Curve2,
    (curve, interval): (&Curve, &Extent1d),
    (known, floor, zone): (f64, f64, f64),
) -> ControlFlow<f64, f64> {
    let aim = Aim::Width(zone / 1024.0);
    let mut budget = gap_budget(surface, pc, curve, interval);
    let image = pcurve_edge_gap(surface, pc, curve, interval, aim, &mut budget, &Stop::new());
    let least = reached(image).map_or(known, |g| known.min(g.upper()));
    if least <= floor {
        return ControlFlow::Continue(least);
    }
    let mut budget = gap_budget(surface, pc, curve, interval);
    let whole = curve_surface_gap(curve, interval, surface, aim, &mut budget, &Stop::new());
    match reached(whole) {
        Some(g) if g.exceeds(zone) == Some(true) => ControlFlow::Break(g.upper()),
        Some(g) => ControlFlow::Continue(least.min(g.upper())),
        None => ControlFlow::Continue(least),
    }
}

/// No bound of a joined use is known to hold ([`joined_bound`]): the pieces stay two.
pub(crate) struct Unbounded;

/// The bound of a use joined from two pieces that run on, whose bounds are `a` and `b`.
///
/// Each is of its own piece's image and edge. Where `same` says that both go on in the joined use
/// as they were, in one parameter, the larger ([`larger`]) holds of the whole, unless one piece
/// states a length under `zone` and the other none ([`Recorded::larger_covers`]). Anywhere else
/// neither says enough of the joined image, which may be the one piece's line carried on beside
/// the other's (review 1266E: `2^-41` aside on a steep net, `2^-11` mm off): how far `pc` lies from
/// `curve` over the whole `interval` is read anew (row PF8402). That is stated where it is more
/// than the pieces state, and never made less. [`Unbounded`] where it is proved to be more than
/// they allow (the larger, or `zone`), no search bounds it, or it is no accuracy.
///
/// The sample site and arms are [`off_face`]'s, of the image alone.
///
/// perf: PF8402: one gap search for each such use.
pub(crate) fn joined_bound(
    [a, b]: [Option<&Arc<Recorded>>; 2],
    same: bool,
    (surface, pc, curve, interval): (&Surface, &Curve2, &Curve, &Extent1d),
    zone: Length,
    proofs: Proofs,
) -> Result<Option<Arc<Recorded>>, Unbounded> {
    let kept = larger(a, b);
    if same && Recorded::larger_covers(a.map(Arc::as_ref), b.map(Arc::as_ref), zone) {
        return Ok(kept);
    }
    let stated = kept.as_deref().and_then(Recorded::stated);
    let allowed = stated.map_or(zone, |s| s.length().max(zone)).mm();
    let read = pcurve_gap_under(
        proofs,
        (surface, pc, curve, interval),
        zone,
        || {
            let aim = Aim::Width(zone.mm() / 1024.0);
            let mut budget = gap_budget(surface, pc, curve, interval);
            let gap = pcurve_edge_gap(surface, pc, curve, interval, aim, &mut budget, &Stop::new());
            // a search that ends short has proved its upper end all the same
            Ok::<_, Infallible>(
                reached(gap)
                    .filter(|g| g.exceeds(allowed) != Some(true))
                    .map(|g| g.upper()),
            )
        },
        |twice| Some(twice.mm()),
    );
    let Ok(read) = read;
    let (off, stamp) = read.into_parts();
    let off = Accuracy::new(Length::from_mm(off.ok_or(Unbounded)?)).ok_or(Unbounded)?;
    let owed = stamp.into_basis();
    // two that state none are within the resolution, and so is the joined one, proved
    let silent = [a, b].into_iter().flatten().all(|r| r.stated().is_none());
    if silent && owed.is_none() && off.length() <= zone {
        return Ok(kept);
    }
    let mut record = match &kept {
        Some(k) => restated(k, if off > k.acc { off } else { k.acc }),
        None => Recorded {
            acc: off,
            basis: Basis::Measured,
        },
    };
    if let Some(owed) = owed {
        record.basis = record.basis.join(owed);
    }
    Ok(Some(Arc::new(record)))
}

/// What two figures owe together, `None` where neither owes.
fn both(a: Option<Basis>, b: Option<Basis>) -> Option<Basis> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.join(b)),
        (a, b) => a.or(b),
    }
}

/// The bracket a gap search gives, met or not: each end is proved either way.
fn reached(gap: Result<Bracket, GapError>) -> Option<Bracket> {
    match gap {
        Ok(g) | Err(GapError::Undecided { reached: g, .. }) => Some(g),
        Err(_) => None,
    }
}

fn unproved(r: &Recorded) -> Recorded {
    Recorded {
        acc: r.acc,
        basis: r.basis.unproven(),
    }
}

/// The record of an edge the join of two moved by up to `by`, `kept` being the larger of theirs:
/// the accuracy grown by it. A certificate proves nothing of a moved curve, so it goes, its
/// bound written anew. A pair with no record takes a move that a method `certified` as its own
/// (PF2139, PF7524), as proof of the claim given with it, which must hold of `off` as well;
/// `None` where none did.
///
/// `off` is how far their uses say the edges stand from their faces, and the basis of those that
/// are not certified ([`Draft::stood_off`]): a blend's rail on its group's one form stands that
/// far from the intersection before it moves (PF7072). The record counts it and owes what they
/// owe, whether the pair had a record or not, and is no certificate where one of them is none.
#[allow(clippy::option_option)] // no answer, and an edge with no record
fn moved(
    kept: Option<Arc<Recorded>>,
    by: f64,
    certified: Option<(Claim, Method)>,
    (off, owed): (f64, Option<Basis>),
) -> Option<Option<Arc<Recorded>>> {
    if by == 0.0 {
        return Some(kept);
    }
    let Some(k) = kept else {
        let (claim, method) = certified?;
        // rounded up
        let sum = if off > 0.0 {
            (by + off) * (1.0 + f64::EPSILON)
        } else {
            by
        };
        let acc = Accuracy::new(Length::from_mm(sum))?;
        let record = match owed {
            Some(basis) => restated(&Recorded { acc, basis }, acc),
            None => Recorded::certified(claim, method, acc.length())?,
        };
        return Some(Some(Arc::new(record)));
    };
    // rounded up
    let sum = (k.acc.length().mm().max(off) + by) * (1.0 + f64::EPSILON);
    let acc = Accuracy::new(Length::from_mm(sum))?;
    let mut record = restated(&k, acc);
    if let Some(owed) = owed {
        record.basis = record.basis.join(owed);
    }
    Some(Some(Arc::new(record)))
}

/// `r` stating `acc` in place of its own accuracy: no longer proved, its bound written anew.
fn restated(r: &Recorded, acc: Accuracy) -> Recorded {
    let anew = |c: Cert| Cert {
        bound: acc.length(),
        ..c
    };
    Recorded {
        acc,
        basis: r.basis.unproven().map_cert(anew),
    }
}

/// [`run_on`] for a join whose caller names no gap: the interval, and how far the joined edge
/// may stand from the two for what they leave between them. `None` past [`LINK`] too.
fn link(curve: &Curve, i0: Extent1d, i1: Extent1d) -> Option<(Extent1d, f64)> {
    let interval = run_on(curve, i0, i1)?;
    let by = curve_join::run_on_gap(curve, i0, i1);
    (by <= LINK).then_some((interval, by))
}

impl Draft {
    /// Merges the faces on both sides of `edge` with the pair's other twins, as the
    /// [module](self) says. `edge` itself always goes: where the pair also meets across a
    /// seam, the twins in step with `edge` go and the others stay as the seam, as in the pin.
    ///
    /// # Errors
    ///
    /// [`Refusal`]: `edge` or a protected id not live, `edge` not between two faces on one
    /// surface, or the pair left for a [`Why`]. The draft is unchanged.
    pub fn merge_faces_across(
        &mut self,
        edge: EdgeId,
        protected: &BTreeSet<EdgeId>,
        doc: &Document,
    ) -> Result<FaceMerge, Refusal> {
        self.live_protected(protected)?;
        if self.t.edges.get(edge).is_none() {
            return Err(Absent {
                entity: edge.into(),
            }
            .into());
        }
        let plan = self.plan_faces(edge, protected, *doc, true)?;
        let ends = plan.twins.iter().filter_map(|&e| self.t.edges.get(e));
        let mut stars = Stars::at(&self.t, ends.flat_map(|g| g.ends).collect());
        Ok(self.apply_faces(plan, &mut stars))
    }

    /// Merges every pair of faces on one surface that [`Draft::merge_faces_across`] would,
    /// in the order of the edges between them, once through.
    ///
    /// # Errors
    ///
    /// [`Absent`] for a protected id that is not a live edge; nothing is written.
    pub fn merge_faces(
        &mut self,
        protected: &BTreeSet<EdgeId>,
        doc: &Document,
    ) -> Result<Healed, Absent> {
        self.live_protected(protected)?;
        let mut stars = Stars::of(&self.t);
        Ok(self.merge_faces_with(protected, *doc, &mut stars))
    }

    /// Every connected group of faces that can merge is merged whole, one loop walk a group
    /// (linear in the group, where pair by pair re-walks a growing loop). A group is the
    /// faces joined by edges that are removable twins; it is merged at once when every twin
    /// lies in one uv window and no protected, other-shell or one-sense edge lies inside it.
    /// Any other group goes pair by pair (`plan_faces`), which keeps seams and refuses
    /// what a group cannot.
    fn merge_faces_with(
        &mut self,
        protected: &BTreeSet<EdgeId>,
        doc: Document,
        stars: &mut Stars,
    ) -> Healed {
        let mut out = Healed::default();
        let mut cands: Vec<(EdgeId, FaceId, FaceId)> = Vec::new();
        let mut blocked: BTreeMap<(FaceId, FaceId), Why> = BTreeMap::new();
        let mut blocked_edges: Vec<(EdgeId, (FaceId, FaceId), Why)> = Vec::new();
        for (e, geom) in self.t.edges.iter() {
            if !matches!(geom.shape, EdgeShape::Curve { .. }) {
                continue;
            }
            let Some([f0, f1]) = self
                .t
                .adjacency
                .get(e)
                .map(|a| a.fins.as_slice())
                .and_then(|f| match f {
                    [a, b] => Some([*a, *b]),
                    _ => None,
                })
            else {
                continue;
            };
            if f0.face == f1.face {
                continue;
            }
            let pair = (f0.face.min(f1.face), f0.face.max(f1.face));
            let (Some(fa), Some(fb)) = (self.t.faces.get(pair.0), self.t.faces.get(pair.1)) else {
                continue;
            };
            if fa.surface != fb.surface {
                continue;
            }
            let why = if protected.contains(&e) {
                Some(Why::Protected)
            } else if fa.sides != fb.sides {
                Some(Why::Sides)
            } else if f0.sense == f1.sense {
                Some(Why::Orientation)
            } else {
                None
            };
            match why {
                Some(w) => {
                    blocked.entry(pair).or_insert(w);
                    blocked_edges.push((e, pair, w));
                }
                None => cands.push((e, pair.0, pair.1)),
            }
        }
        cands.retain(|c| !blocked.contains_key(&(c.1, c.2)));
        // The faces in sets the candidates join.
        let mut sets: Sets<FaceId> = Sets::default();
        for &(_, a, b) in &cands {
            sets.join(a, b);
        }
        let mut twins_of: BTreeMap<FaceId, BTreeSet<EdgeId>> = BTreeMap::new();
        for &(e, a, _) in &cands {
            let r = sets.root(a);
            twins_of.entry(r).or_default().insert(e);
        }
        let mut dirty: BTreeSet<FaceId> = BTreeSet::new();
        for pair in blocked.keys() {
            if sets.contains(pair.0) && sets.contains(pair.1) {
                let (ra, rb) = (sets.root(pair.0), sets.root(pair.1));
                if ra == rb {
                    dirty.insert(ra);
                }
            }
        }
        for faces in sets.groups() {
            // the root of a set is its lowest face
            let Some(root) = faces.first() else {
                continue;
            };
            if dirty.contains(root) {
                continue;
            }
            let twins = twins_of.get(root).cloned().unwrap_or_default();
            match self.plan_group(&faces, &twins) {
                // Written before the next group is planned: groups share edges.
                Ok(p) => out.faces.extend(self.apply_group(p, stars)),
                Err(Skip::Left(why)) => {
                    if let Some(&e) = twins.first() {
                        out.left.push(Left { at: e.into(), why });
                    }
                }
                Err(Skip::Silent) => {
                    dirty.insert(*root);
                }
            }
        }
        // What a group cannot take goes pair by pair.
        let mut fallback: Vec<EdgeId> = Vec::new();
        for &(e, a, _) in &cands {
            if dirty.contains(&sets.root(a)) {
                fallback.push(e);
            }
        }
        for &(e, pair, _) in &blocked_edges {
            let inside = sets.contains(pair.0)
                && sets.contains(pair.1)
                && dirty.contains(&sets.root(pair.0))
                && sets.root(pair.0) == sets.root(pair.1);
            if inside {
                fallback.push(e);
            }
        }
        fallback.sort_unstable();
        for e in fallback {
            if self.t.edges.get(e).is_none() {
                continue;
            }
            match self.plan_faces(e, protected, doc, false) {
                Ok(plan) => out.faces.push(self.apply_faces(plan, stars)),
                Err(Skip::Left(why)) => out.left.push(Left { at: e.into(), why }),
                Err(Skip::Silent) => {}
            }
        }
        // Pairs a protected, other-shell or one-sense edge holds apart, and not in a group
        // that went pair by pair (which listed them itself).
        for &(e, pair, why) in &blocked_edges {
            let held = sets.contains(pair.0)
                && sets.contains(pair.1)
                && dirty.contains(&sets.root(pair.0))
                && sets.root(pair.0) == sets.root(pair.1);
            if !held && self.t.edges.get(e).is_some() {
                out.left.push(Left { at: e.into(), why });
            }
        }
        out.left.dedup();
        out
    }

    /// The merge of the faces of one group across its twins, or why not. `Silent` when a
    /// twin's two uses are in different uv windows: the group needs the pair walk's seams.
    fn plan_group(&self, faces: &[FaceId], twins: &BTreeSet<EdgeId>) -> Result<GroupPlan, Skip> {
        let t = &self.t;
        let mut recs = BTreeMap::new();
        for &f in faces {
            recs.insert(f, t.faces.get(f).ok_or(Skip::Silent)?);
        }
        let mut at: BTreeMap<EdgeId, Vec<At>> = BTreeMap::new();
        let mut lens: BTreeMap<(FaceId, usize), usize> = BTreeMap::new();
        for (&f, rec) in &recs {
            for (l, lp) in rec.loops.iter().enumerate() {
                lens.insert((f, l), lp.uses.len());
                for (p, u) in lp.uses.iter().enumerate() {
                    if twins.contains(&u.edge) {
                        at.entry(u.edge).or_default().push((f, l, p));
                    }
                }
            }
        }
        let use_at = |(f, l, p): At| {
            recs.get(&f)
                .and_then(|r| r.loops.get(l))
                .and_then(|lp| lp.uses.get(p))
        };
        let mut twin: BTreeMap<At, At> = BTreeMap::new();
        for tw in twins {
            let Some([x, y]) = at.get(tw).map(Vec::as_slice).and_then(|v| match v {
                [x, y] => Some([*x, *y]),
                _ => None,
            }) else {
                return Err(Skip::Silent);
            };
            let (Some(ux), Some(uy)) = (use_at(x), use_at(y)) else {
                return Err(Skip::Silent);
            };
            let rec = recs.get(&x.0).ok_or(Skip::Silent)?;
            if !close(&rec.surface, use_mid(&ux.geom) - use_mid(&uy.geom)) {
                return Err(Skip::Silent);
            }
            twin.insert(x, y);
            twin.insert(y, x);
        }
        let next = |(f, l, p): At| -> At {
            let n = lens.get(&(f, l)).copied().unwrap_or(1).max(1);
            (f, l, (p + 1) % n)
        };
        let total: usize = lens.values().sum();
        let mut visited: BTreeSet<At> = BTreeSet::new();
        let mut cycles: Vec<Vec<At>> = Vec::new();
        for (&(f, l), &n) in &lens {
            for p in 0..n {
                let start = (f, l, p);
                if twin.contains_key(&start) || visited.contains(&start) {
                    continue;
                }
                let mut cycle = Vec::new();
                let mut cur = start;
                loop {
                    if !visited.insert(cur) {
                        return Err(Skip::Left(Why::Loops));
                    }
                    cycle.push(cur);
                    let mut nx = next(cur);
                    let mut steps = 0;
                    while let Some(&partner) = twin.get(&nx) {
                        nx = next(partner);
                        steps += 1;
                        if steps > total {
                            return Err(Skip::Left(Why::Loops));
                        }
                    }
                    if nx == start {
                        break;
                    }
                    cur = nx;
                }
                cycles.push(cycle);
            }
        }
        if cycles.is_empty() {
            return Err(Skip::Left(Why::Loops));
        }
        let walked = |c: &Vec<At>| {
            let uses: Vec<EdgeUse> = c.iter().filter_map(|&x| use_at(x)).cloned().collect();
            pole_once(t, &uses)
        };
        let loops: Vec<LoopRecord> = cycles
            .iter()
            .map(|c| walked(c).map(LoopRecord::new))
            .collect::<Option<_>>()
            .ok_or(Skip::Left(Why::Loops))?;
        let survivor = *faces.first().ok_or(Skip::Silent)?;
        let surface = &recs.get(&survivor).ok_or(Skip::Silent)?.surface;
        let loops = outer_first(surface, loops, |l| l).ok_or(Skip::Left(Why::Loops))?;
        let absorbed: Vec<FaceId> = faces.iter().copied().skip(1).collect();
        let mut fixes: Vec<(EdgeId, Vec<Fin>)> = Vec::new();
        let mut done: BTreeSet<EdgeId> = BTreeSet::new();
        for f in &absorbed {
            let Some(rec) = recs.get(f) else { continue };
            for u in rec.loops.iter().flat_map(|l| &l.uses) {
                if twins.contains(&u.edge) || !done.insert(u.edge) {
                    continue;
                }
                let Some(adj) = t.adjacency.get(u.edge) else {
                    continue;
                };
                let fins = adj.fins.iter().map(|x| {
                    if x.face != survivor && recs.contains_key(&x.face) {
                        Fin::new(survivor, x.sense)
                    } else {
                        *x
                    }
                });
                fixes.push((u.edge, fins_once(t, u.edge, fins)));
            }
        }
        Ok(GroupPlan {
            survivor,
            absorbed,
            twins: twins.iter().copied().collect(),
            loops,
            fixes,
        })
    }

    fn apply_group(&mut self, plan: GroupPlan, stars: &mut Stars) -> Vec<FaceMerge> {
        let GroupPlan {
            survivor,
            absorbed,
            twins,
            loops,
            fixes,
        } = plan;
        // The twins each absorbed face's merge reports: those it bounds.
        let mut bounded: BTreeMap<FaceId, Vec<EdgeId>> =
            absorbed.iter().map(|&f| (f, Vec::new())).collect();
        for &e in &twins {
            for x in self.t.adjacency.get(e).iter().flat_map(|a| &a.fins) {
                if let Some(of_face) = bounded.get_mut(&x.face)
                    && of_face.last() != Some(&e)
                {
                    of_face.push(e);
                }
            }
        }
        for &f in &absorbed {
            self.merge_face(f, survivor);
        }
        self.edit_face(survivor, |r| r.loops = loops);
        for (edge, fins) in fixes {
            if let Some(adj) = self.adjacency_mut(edge) {
                adj.fins = fins;
            }
        }
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        for &tw in &twins {
            if let Some((geom, _)) = self.remove_edge(tw) {
                stars.drop_edge(tw, geom.ends);
                ends.extend(geom.ends);
            }
        }
        for v in ends {
            if stars.star(v).is_empty() {
                self.remove_vertex(v);
            }
        }
        absorbed
            .into_iter()
            .map(|absorbed| FaceMerge {
                absorbed,
                survivor,
                removed: bounded.remove(&absorbed).unwrap_or_default(),
            })
            .collect()
    }

    /// Joins the two edges at `vertex`, as the [module](self) says. Where one states an accuracy
    /// and the other none, the other is within `doc`'s resolution and is measured from its faces.
    ///
    /// # Errors
    ///
    /// [`Refusal`]: `vertex` or a protected id not live, `vertex` not the end of exactly
    /// two edges on one curve, or the pair left for a [`Why`]. The draft is unchanged.
    pub fn join_edges_at(
        &mut self,
        vertex: VertexId,
        protected: &BTreeSet<EdgeId>,
        doc: &Document,
    ) -> Result<EdgeJoin, Refusal> {
        self.live_protected(protected)?;
        if self.t.vertices.get(vertex).is_none() {
            return Err(Absent {
                entity: vertex.into(),
            }
            .into());
        }
        let mut stars = Stars::at(&self.t, vec![vertex]);
        let plan = self.plan_join(vertex, protected, &stars, false, *doc)?;
        Ok(self.apply_join(plan, &mut stars))
    }

    /// [`Draft::join_edges_at`] with no edge protected for a caller that writes the faces'
    /// pcurves again: where two uses' pcurves are not one curve running on, the first's
    /// stands in for the joined use. Returns the join, the faces whose pcurves the
    /// caller must write (each face of the two edges) and the draft as it was; on the writer's
    /// refusal the caller puts that back.
    fn join_edges_at_rewriting(
        &mut self,
        vertex: VertexId,
        doc: Document,
    ) -> Result<(EdgeJoin, Vec<FaceId>, Self), Refusal> {
        if self.t.vertices.get(vertex).is_none() {
            return Err(Absent {
                entity: vertex.into(),
            }
            .into());
        }
        let mut stars = Stars::at(&self.t, vec![vertex]);
        let plan = self.plan_join(vertex, &BTreeSet::new(), &stars, true, doc)?;
        let faces = plan.faces.iter().map(|(f, _)| *f).collect();
        let before = self.clone();
        Ok((self.apply_join(plan, &mut stars), faces, before))
    }

    /// [`Draft::join_edges_at`] with no edge protected, where two uses' pcurves need not be
    /// one curve running on: the faces of the two edges then get their exact pcurves anew
    /// ([`Draft::write_pcurves`]), as after a merge that put a seam of the surface between
    /// the pieces.
    ///
    /// # Errors
    ///
    /// As [`Draft::join_edges_at`]; [`Why::Uses`] also where a face has no exact pcurves. The
    /// draft is unchanged.
    pub fn join_edges_at_anew(
        &mut self,
        vertex: VertexId,
        doc: &Document,
    ) -> Result<EdgeJoin, Refusal> {
        let (join, faces, backup) = self.join_edges_at_rewriting(vertex, *doc)?;
        if faces.iter().all(|&f| self.write_pcurves(f, doc).is_ok()) {
            return Ok(join);
        }
        *self = backup;
        Err(Refusal::Left(Why::Uses))
    }

    /// [`Draft::join_edges_at_anew`], a face whose exact writer asks for a fit
    /// ([`PcurveWriteError::NeedsFit`]: a fitted intersection curve of a Boolean's draft)
    /// written by the fitting writer on `budget` instead
    /// ([`Draft::write_pcurves_fitting`]), every fitted use proved with no raise: its gap
    /// certified within D10's sum, its edge's reach, the zone and its certified off-surface
    /// gap, not within the reach alone.
    ///
    /// # Errors
    ///
    /// As [`Draft::join_edges_at_anew`]; [`Why::Uses`] also where a fit is not proved or is
    /// raised (past D10's sum); [`Refusal::Exhausted`] and [`Refusal::Stopped`] where `budget` or
    /// `stop` cut a fit short; [`Why::Pcurves`] where a search inside one failed
    /// ([`FitCause::Defect`]). The draft is unchanged.
    pub fn join_edges_at_fitting(
        &mut self,
        vertex: VertexId,
        doc: &Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<EdgeJoin, Refusal> {
        let (join, faces, backup) = self.join_edges_at_rewriting(vertex, *doc)?;
        for f in faces {
            let written = match self.write_pcurves(f, doc) {
                Err(PcurveWriteError::NeedsFit { .. }) => self
                    .write_pcurves_fitting(f, doc, Proofs::Prove, budget, stop)
                    .map(|fitted| fitted.iter().all(|u| u.proved && u.raise.is_none())),
                exact => exact.map(|()| true),
            };
            let refused = match written {
                Ok(true) => continue,
                Err(PcurveWriteError::Absent(a)) => Refusal::Absent(a),
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Exhausted(x),
                    ..
                }) => Refusal::Exhausted(x),
                Err(PcurveWriteError::Fit {
                    cause: FitCause::Stopped,
                    ..
                }) => Refusal::Stopped,
                Err(
                    e @ PcurveWriteError::Fit {
                        cause: FitCause::Defect { .. },
                        ..
                    },
                ) => Refusal::Left(Why::Pcurves(e)),
                Ok(false) | Err(_) => Refusal::Left(Why::Uses),
            };
            *self = backup;
            return Err(refused);
        }
        Ok(join)
    }

    /// Joins the two edges at `vertex` where their curves are different: the pin's
    /// `DeleteTopologicalVertex` (`p5::delete_topological_vertex_joining`) for edges whose
    /// curves are not coincident. The longer edge's kind picks the route (the `curve_join`
    /// module): a line takes a straight curve collinear with it and runs on over it, a
    /// circle or ellipse takes an arc of the same conic and runs on over it, and any other
    /// kind joins both curves' exact B-spline forms over their intervals end to start,
    /// takes the joint knot out where the two pieces are one span, and reads a straight
    /// result back as a line. Two edges on one curve value run on as
    /// [`Draft::join_edges_at`] does. The lower id keeps the joined curve, and the faces of
    /// the two edges get their exact pcurves anew ([`Draft::write_pcurves`]), as
    /// [`Draft::join_edges_at_anew`] writes them. The joined edge's accuracy is the larger
    /// of the two (one that states none counts its measured distance from its faces, row
    /// PF7512), a bound no longer proved, grown by how far the kept curve may lie from
    /// the curves it replaces; Sampled where either is. The two edges must meet at a vertex
    /// nothing else ends at, bound by the same faces the same way. Where both run into the
    /// vertex or both out of it, the higher id is first turned to run the other way
    /// ([`Draft::turn_edge`]), as the pin joins the copies by the ends at the vertex
    /// whichever way each edge runs (`join_copied_curves`, row PF1819).
    ///
    /// # Errors
    ///
    /// [`Refusal`]: `vertex` not live or not between two such edges,
    /// [`Why::Fins`] for edges bound by different faces, [`Why::Curves`] where the longer
    /// edge's line or conic does not take the other's curve, [`Why::Interval`] where the curves
    /// do not join within the tolerance (or, for edges with no recorded accuracy, the
    /// certified move is past the thousandth of it a joint may take), and [`Why::Uses`]
    /// where a face's loops do not pass the vertex from one edge to the other or a face has
    /// no exact pcurves. The draft is unchanged.
    pub fn join_curves_at(
        &mut self,
        vertex: VertexId,
        doc: &Document,
    ) -> Result<EdgeJoin, Refusal> {
        // no budget to charge: the joint's few enclosures are a fixed number
        let (kept, budget) = (&mut BTreeMap::new(), &mut Budget::unlimited());
        self.join_curves_at_kept(vertex, doc, Proofs::Prove, kept, budget)
    }

    /// [`Draft::join_curves_at`], each face's uses resolved through `kept`
    /// ([`Draft::exact_loops_kept`]), a face new to it under `proofs` ([`KeptUses::under`]):
    /// under [`Proofs::Prove`] the same join and the same records, but a use `kept`
    /// already holds for the face is not resolved again. The two joined edges' uses are taken
    /// out of `kept` for every face they bound before the faces are written, and again when
    /// the join is refused (the draft put back). A caller making several joins on the same
    /// faces passes one `kept`, so each use of an edge that stays as it is is resolved once
    /// (row PF3842); each other change it makes to an edge (its curve, interval or ends) it
    /// takes out of `kept` itself ([`KeptUses::forget`]). Under [`Proofs::Sample`] a joined
    /// curve standing near its face's surface has its gap measured as the pin measures it
    /// with certification off where that is well within the reach (bound site
    /// `PcurveEdgeGap`, recorded Sampled on the use), not searched to a proof; and so has a piece
    /// that states no accuracy, whose distance the joined edge's record counts and then owes.
    /// `budget` pays for the enclosures of two splines' ends at their knots.
    ///
    /// # Errors
    ///
    /// As [`Draft::join_curves_at`]; [`Refusal::Exhausted`] where `budget` does not cover them.
    /// The draft is unchanged.
    pub fn join_curves_at_kept(
        &mut self,
        vertex: VertexId,
        doc: &Document,
        proofs: Proofs,
        kept: &mut BTreeMap<FaceId, KeptUses>,
        budget: &mut Budget,
    ) -> Result<EdgeJoin, Refusal> {
        if self.t.vertices.get(vertex).is_none() {
            return Err(Absent {
                entity: vertex.into(),
            }
            .into());
        }
        let mut stars = Stars::at(&self.t, vec![vertex]);
        // the draft before a turn, put back if the join is refused after it
        let facing = self.facing_at(vertex, &stars);
        let before = facing.map(|_| self.clone());
        if let Some(e) = facing {
            self.turn_edge(e);
        }
        let plan = match self.splice(vertex, &stars, *doc, proofs, budget) {
            Ok(plan) => plan,
            Err(skip) => {
                if let Some(b) = before {
                    *self = b;
                }
                return Err(skip);
            }
        };
        let faces: Vec<FaceId> = plan.faces.iter().map(|(f, _)| *f).collect();
        let backup = before.unwrap_or_else(|| self.clone());
        let join = self.apply_join(plan, &mut stars);
        let changed = |kept: &mut BTreeMap<FaceId, KeptUses>| {
            for f in &faces {
                if let Some(k) = kept.get_mut(f) {
                    k.forget(join.survivor);
                    k.forget(join.absorbed);
                }
            }
        };
        changed(kept);
        if faces.iter().all(|&f| {
            let k = kept.entry(f).or_insert_with(|| KeptUses::under(proofs));
            self.write_pcurves_kept(f, doc, k).is_ok()
        }) {
            return Ok(join);
        }
        *self = backup;
        changed(kept);
        Err(Refusal::Left(Why::Uses))
    }

    /// [`Draft::join_curves_at`] where a face's uses may need fitted pcurves: a face whose
    /// exact writer asks for a fit ([`PcurveWriteError::NeedsFit`], a traced curve on a
    /// spline face) is written by [`Draft::write_pcurves_fitting`] under [`Proofs::Prove`],
    /// taken only where every fit is proved and none raised (as
    /// [`Draft::join_edges_at_fitting`]). The exact writer runs under the caller's `proofs`
    /// ([`Draft::write_pcurves_under`]).
    ///
    /// # Errors
    ///
    /// As [`Draft::join_curves_at`]; [`Why::Uses`] also where a fit is not proved or is
    /// raised; [`Refusal::Exhausted`] and [`Refusal::Stopped`] where `budget` or `stop` cut a
    /// fit short. The draft is unchanged.
    pub fn join_curves_at_fitting(
        &mut self,
        vertex: VertexId,
        doc: &Document,
        proofs: Proofs,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<EdgeJoin, Refusal> {
        if self.t.vertices.get(vertex).is_none() {
            return Err(Absent {
                entity: vertex.into(),
            }
            .into());
        }
        let mut stars = Stars::at(&self.t, vec![vertex]);
        // the draft before a turn, put back if the join is refused after it
        let facing = self.facing_at(vertex, &stars);
        let before = facing.map(|_| self.clone());
        if let Some(e) = facing {
            self.turn_edge(e);
        }
        let plan = match self.splice(vertex, &stars, *doc, proofs, budget) {
            Ok(plan) => plan,
            Err(skip) => {
                if let Some(b) = before {
                    *self = b;
                }
                return Err(skip);
            }
        };
        let faces: Vec<FaceId> = plan.faces.iter().map(|(f, _)| *f).collect();
        let backup = before.unwrap_or_else(|| self.clone());
        let join = self.apply_join(plan, &mut stars);
        for f in faces {
            let refused = match self.write_pcurves_under(f, doc, proofs) {
                Ok(()) => None,
                Err(PcurveWriteError::NeedsFit { .. }) => {
                    match self.write_pcurves_fitting(f, doc, Proofs::Prove, budget, stop) {
                        Ok(fitted) if fitted.iter().all(|u| u.proved && u.raise.is_none()) => None,
                        Err(PcurveWriteError::Fit { cause, .. }) => Some(match cause {
                            FitCause::Exhausted(x) => Refusal::Exhausted(x),
                            FitCause::Stopped => Refusal::Stopped,
                            _ => Refusal::Left(Why::Uses),
                        }),
                        _ => Some(Refusal::Left(Why::Uses)),
                    }
                }
                Err(_) => Some(Refusal::Left(Why::Uses)),
            };
            if let Some(why) = refused {
                *self = backup;
                return Err(why);
            }
        }
        Ok(join)
    }

    /// The higher id of the two edges at `v` where both run into it or both out of it, each
    /// with its other end elsewhere and a curve; `None` otherwise.
    pub(super) fn facing_at(&self, v: VertexId, stars: &Stars) -> Option<EdgeId> {
        let &[e0, e1] = stars.star(v) else {
            return None;
        };
        let (g0, g1) = (self.t.edges.get(e0)?, self.t.edges.get(e1)?);
        let curved = |g: &EdgeGeom| matches!(g.shape, EdgeShape::Curve { .. });
        let at = |g: &EdgeGeom| (g.ends[0] == v) != (g.ends[1] == v);
        (e0 != e1
            && curved(g0)
            && curved(g1)
            && at(g0)
            && at(g1)
            && (g0.ends[0] == v) == (g1.ends[0] == v))
            .then(|| e0.max(e1))
    }

    /// Turns edge `e` to run the other way, every point in place: its curve run back
    /// ([`Curve::reversed`], `C'(t) = C(-t)`) over the negated interval, its ends swapped,
    /// its fins in the other radial order with each sense flipped, and each face's use of it
    /// flipped with its pcurve run back the same way ([`Curve2::reversed`]), so each use
    /// keeps its points, parameter for parameter. Exact: the negations are. Nothing for an
    /// edge that is not live or has no curve.
    pub fn turn_edge(&mut self, e: EdgeId) {
        let Some(EdgeShape::Curve { curve, interval }) = self.t.edges.get(e).map(|g| &g.shape)
        else {
            return;
        };
        let shape = EdgeShape::Curve {
            curve: curve.reversed(),
            interval: interval.negated(),
        };
        if let Some(g) = self.edge_mut(e) {
            g.shape = shape;
            g.ends.reverse();
        }
        // the fins about the turned direction: the other radial order, each sense flipped;
        // written after the faces' edits, which move each fin to the end
        let fins: Vec<Fin> = self.t.adjacency.get(e).map_or_else(Vec::new, |a| {
            a.fins
                .iter()
                .rev()
                .map(|f| Fin::new(f.face, f.sense.reversed()))
                .collect()
        });
        let mut faces: Vec<FaceId> = fins.iter().map(|f| f.face).collect();
        faces.sort_unstable();
        faces.dedup();
        for f in faces {
            self.edit_face(f, |r| {
                for u in r.loops.iter_mut().flat_map(|l| l.uses.iter_mut()) {
                    if u.edge != e {
                        continue;
                    }
                    u.sense = u.sense.reversed();
                    if let UseGeom::Pcurve { curve, interval } = &mut u.geom {
                        *curve = curve.reversed();
                        *interval = interval.negated();
                    }
                }
            });
        }
        if let Some(adj) = self.adjacency_mut(e) {
            adj.fins = fins;
        }
    }

    /// Joins every pair of edges that [`Draft::join_edges_at`] would, in the order of the
    /// vertices between them, once through.
    ///
    /// # Errors
    ///
    /// [`Absent`] for a protected id that is not a live edge; nothing is written.
    pub fn join_edges(
        &mut self,
        protected: &BTreeSet<EdgeId>,
        doc: &Document,
    ) -> Result<Healed, Absent> {
        self.live_protected(protected)?;
        let mut stars = Stars::of(&self.t);
        Ok(self.join_edges_with(protected, &BTreeSet::new(), None, &mut stars, *doc))
    }

    /// [`Draft::join_edges`] at the vertices `at` alone, those no longer live left out: every
    /// other vertex stays, one between two such joins too. A run of them on one curve is
    /// joined at once. A pair that is left is named with its [`Why`].
    pub fn join_edges_among(&mut self, at: &BTreeSet<VertexId>, doc: &Document) -> Healed {
        let mut stars = Stars::of(&self.t);
        let none = BTreeSet::new();
        self.join_edges_with(&none, &BTreeSet::new(), Some(at), &mut stars, *doc)
    }

    /// [`Draft::join_edges_among`], where two uses' pcurves need not be one curve running on
    /// ([`Draft::join_edges_at_anew`]): each face of an edge joined gets its exact pcurves anew,
    /// once, after all the joins. Where one of them has none, only the joins that need no pcurve
    /// anew are made. The edges are read once for all of `at`. `pay` is asked before each step of
    /// that: for all the edges, then for each vertex, each edge met along a run and each loop
    /// with its uses, on the second way through as on the first.
    ///
    /// # Errors
    ///
    /// What `pay` answers. The draft is as it was.
    pub fn join_edges_among_anew<E>(
        &mut self,
        at: &BTreeSet<VertexId>,
        doc: &Document,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Healed, E> {
        pay(self.t.edges.slots())?;
        let before = self.clone();
        let mut made = self.joined_anew(at, true, *doc, &mut pay);
        if matches!(made, Ok(None)) {
            *self = before.clone();
            made = match pay(self.t.edges.slots()) {
                Ok(()) => self.joined_anew(at, false, *doc, &mut pay),
                Err(e) => Err(e),
            };
        }
        if made.is_err() {
            *self = before;
        }
        made.map(Option::unwrap_or_default)
    }

    /// The joins of [`Draft::join_edges_among_anew`] and the faces' pcurves. `None` where a face
    /// has no exact ones; the draft is then to be put back. Without `rewrite`, only the joins
    /// that need no pcurve anew, which leave none to write.
    fn joined_anew<E>(
        &mut self,
        at: &BTreeSet<VertexId>,
        rewrite: bool,
        doc: Document,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<Healed>, E> {
        let none = BTreeSet::new();
        let mut stars = Stars::of(&self.t);
        let mut out = Healed::default();
        let mut faces: BTreeSet<FaceId> = BTreeSet::new();
        let mut done: BTreeSet<VertexId> = BTreeSet::new();
        for &v in at {
            pay(1)?;
            if self.t.vertices.get(v).is_none() || done.contains(&v) {
                continue;
            }
            let on = match self.pair_at(v, &stars) {
                Ok(pair) if pair.same_fins => pair.faces,
                _ => {
                    self.join_one(v, &none, &mut stars, &mut out, rewrite, doc);
                    continue;
                }
            };
            let chain = match self.walk_at(v, &none, Some(at), &stars, pay)? {
                Walk::Chain(chain) => Some(chain),
                // all of a ring but its last vertex, the one the single joins leave
                Walk::Ring(verts) => {
                    pay(verts.len())?;
                    let last = verts.iter().max().copied();
                    let open = verts.into_iter().filter(|&w| Some(w) != last).collect();
                    match self.walk_at(v, &none, Some(&open), &stars, pay)? {
                        Walk::Chain(chain) => Some(chain),
                        Walk::Ring(_) | Walk::One => None,
                    }
                }
                Walk::One => None,
            };
            let mut verts = vec![v];
            if let Some(chain) = chain {
                pay(chain.edges.len())?;
                self.read_loops(&on, pay)?;
                done.extend(chain.verts.iter().copied());
                if let Some(plan) = self.plan_chain(&chain, rewrite, doc) {
                    faces.extend(&on);
                    let joins = self.apply_chain(plan, &chain, &mut stars);
                    out.edges.extend(joins);
                    continue;
                }
                verts = chain.verts;
                verts.sort_unstable();
            }
            for w in verts {
                self.read_loops(&on, pay)?;
                let made = out.edges.len();
                self.join_one(w, &none, &mut stars, &mut out, rewrite, doc);
                if out.edges.len() > made {
                    faces.extend(&on);
                }
            }
        }
        if !rewrite {
            return Ok(Some(out));
        }
        for f in faces {
            self.read_loops(&[f], pay)?;
            if self.write_pcurves(f, &doc).is_err() {
                return Ok(None);
            }
        }
        Ok(Some(out))
    }

    /// Asks `pay` for each loop of `faces` and its uses, one after the other.
    pub(super) fn read_loops<'f, E>(
        &self,
        faces: impl IntoIterator<Item = &'f FaceId>,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        let records = faces.into_iter().filter_map(|&f| self.t.faces.get(f));
        for l in records.flat_map(|rec| &rec.loops) {
            pay(1 + l.uses.len())?;
        }
        Ok(())
    }

    /// [`Self::join_edges`] at every vertex but those `kept`, and at none but `only`.
    fn join_edges_with(
        &mut self,
        protected: &BTreeSet<EdgeId>,
        kept: &BTreeSet<VertexId>,
        only: Option<&BTreeSet<VertexId>>,
        stars: &mut Stars,
        doc: Document,
    ) -> Healed {
        let mut out = Healed::default();
        let ids: Vec<VertexId> = match only {
            Some(only) => only.iter().copied().collect(),
            None => self.t.vertices.iter().map(|(id, _)| id).collect(),
        };
        let mut done: BTreeSet<VertexId> = BTreeSet::new();
        for v in ids {
            if self.t.vertices.get(v).is_none() || done.contains(&v) || kept.contains(&v) {
                continue;
            }
            // a chain could run through a vertex kept: pair by pair beside one
            if !kept.is_empty() {
                self.join_one(v, protected, stars, &mut out, false, doc);
                continue;
            }
            // A chain is joined at once; one that is left for a reason, or a ring, goes pair
            // by pair, in the order of the vertices, which says why.
            let Some(chain) = self.chain_at(v, protected, only, stars) else {
                self.join_one(v, protected, stars, &mut out, false, doc);
                continue;
            };
            done.extend(chain.verts.iter().copied());
            if let Some(plan) = self.plan_chain(&chain, false, doc) {
                let joins = self.apply_chain(plan, &chain, stars);
                out.edges.extend(joins);
            } else {
                let mut verts = chain.verts.clone();
                verts.sort_unstable();
                for w in verts {
                    if self.t.vertices.get(w).is_some() {
                        self.join_one(w, protected, stars, &mut out, false, doc);
                    }
                }
            }
        }
        out
    }

    fn join_one(
        &mut self,
        v: VertexId,
        protected: &BTreeSet<EdgeId>,
        stars: &mut Stars,
        out: &mut Healed,
        rewrite: bool,
        doc: Document,
    ) {
        match self.plan_join(v, protected, stars, rewrite, doc) {
            Ok(plan) => out.edges.push(self.apply_join(plan, stars)),
            Err(Skip::Left(why)) => out.left.push(Left { at: v.into(), why }),
            Err(Skip::Silent) => {}
        }
    }

    /// Merges faces and joins edges, again and again until neither finds more: a face
    /// merge frees the vertices its edges ended at, and an edge join can make two faces'
    /// shared edge one. Terminates: each round that does something removes an entity.
    ///
    /// A protected edge joined onto another protected one leaves the set naming the
    /// survivor only; the report names each absorbed edge.
    ///
    /// # Errors
    ///
    /// [`Absent`] for a protected id that is not a live edge; nothing is written.
    pub fn heal(&mut self, protected: &BTreeSet<EdgeId>, doc: &Document) -> Result<Healed, Absent> {
        self.heal_but_at(protected, &BTreeSet::new(), doc)
    }

    /// [`Self::heal`], with no two edges joined at a vertex of `kept`: one the caller's body has
    /// between two pieces of one curve.
    ///
    /// # Errors
    ///
    /// As [`Self::heal`].
    pub fn heal_but_at(
        &mut self,
        protected: &BTreeSet<EdgeId>,
        kept: &BTreeSet<VertexId>,
        doc: &Document,
    ) -> Result<Healed, Absent> {
        self.live_protected(protected)?;
        let mut protected = protected.clone();
        let mut stars = Stars::of(&self.t);
        let mut all = Healed::default();
        loop {
            let faces = self.merge_faces_with(&protected, *doc, &mut stars);
            let edges = self.join_edges_with(&protected, kept, None, &mut stars, *doc);
            for j in &edges.edges {
                protected.remove(&j.absorbed);
            }
            let done = faces.faces.is_empty() && edges.edges.is_empty();
            all.faces.extend(faces.faces);
            all.edges.extend(edges.edges);
            if done {
                all.left = faces.left;
                all.left.extend(edges.left);
                return Ok(all);
            }
        }
    }

    fn live_protected(&self, protected: &BTreeSet<EdgeId>) -> Result<(), Absent> {
        match protected.iter().find(|e| self.t.edges.get(**e).is_none()) {
            Some(&e) => Err(Absent { entity: e.into() }),
            None => Ok(()),
        }
    }

    // Faces.

    pub(super) fn plan_faces(
        &self,
        e: EdgeId,
        protected: &BTreeSet<EdgeId>,
        doc: Document,
        asked: bool,
    ) -> Result<FacePlan, Skip> {
        let t = &self.t;
        let geom = t.edges.get(e).ok_or(Skip::Silent)?;
        if !matches!(geom.shape, EdgeShape::Curve { .. }) {
            return Err(Skip::Silent);
        }
        let adj = t.adjacency.get(e).ok_or(Skip::Silent)?;
        let [f0, f1] = adj.fins.as_slice() else {
            return Err(Skip::Silent);
        };
        if f0.face == f1.face {
            return Err(Skip::Silent);
        }
        let (a, b) = (f0.face.min(f1.face), f0.face.max(f1.face));
        let (Some(fa), Some(fb)) = (t.faces.get(a), t.faces.get(b)) else {
            return Err(Skip::Silent);
        };
        if fa.surface != fb.surface {
            return Err(Skip::Silent);
        }
        if protected.contains(&e) {
            return Err(Skip::Left(Why::Protected));
        }
        if fa.sides != fb.sides {
            return Err(Skip::Left(Why::Sides));
        }
        // The twins: the edges only these two faces bound.
        let mut seen: BTreeSet<EdgeId> = BTreeSet::new();
        let mut twins: Vec<EdgeId> = Vec::new();
        for u in fa.loops.iter().flat_map(|l| &l.uses) {
            if !seen.insert(u.edge) {
                continue;
            }
            let (Some(g), Some(adj)) = (t.edges.get(u.edge), t.adjacency.get(u.edge)) else {
                continue;
            };
            let [p, q] = adj.fins.as_slice() else {
                continue;
            };
            let pair = (p.face == a && q.face == b) || (p.face == b && q.face == a);
            if !pair || !matches!(g.shape, EdgeShape::Curve { .. }) {
                continue;
            }
            if protected.contains(&u.edge) {
                return Err(Skip::Left(Why::Protected));
            }
            if p.sense == q.sense {
                return Err(Skip::Left(Why::Orientation));
            }
            twins.push(u.edge);
        }
        twins.sort_unstable();
        // Where each twin is used, in each face.
        let mut at: BTreeMap<EdgeId, [Option<At>; 2]> = BTreeMap::new();
        for (slot, (id, rec)) in [(a, fa), (b, fb)].into_iter().enumerate() {
            for (l, lp) in rec.loops.iter().enumerate() {
                for (p, u) in lp.uses.iter().enumerate() {
                    if twins.binary_search(&u.edge).is_ok()
                        && let Some(cell) = at.entry(u.edge).or_default().get_mut(slot)
                    {
                        *cell = Some((id, l, p));
                    }
                }
            }
        }
        let rec = |f: FaceId| if f == a { fa } else { fb };
        let use_at = |(f, l, p): At| rec(f).loops.get(l).and_then(|lp| lp.uses.get(p));
        // Each twin's two uses in uv: `b`'s window against `a`'s. A twin whose uses lie in
        // one window is in step; one a period apart meets across a seam. The twins in step
        // with the first one that is in one window (else with the lowest) go; the others
        // stay as seams.
        let zone = doc.resolution().zone().mm();
        // perf: a twin whose uses are farther apart than SAME_UV and under half a wrap has the
        // way between them enclosed, up to the piece where it is over the two bounds.
        let step = |tw: EdgeId| -> Option<Option<Vec2>> {
            let Some([Some(x), Some(y)]) = at.get(&tw) else {
                return None;
            };
            Some(step_between(fa, use_at(*x)?, use_at(*y)?, zone))
        };
        let steps: Vec<(EdgeId, Option<Vec2>)> = twins
            .iter()
            .filter_map(|&tw| Some((tw, step(tw)?)))
            .collect();
        // An asked edge goes itself, and the twins in step with it; the pin takes the one edge
        // out and keeps the other as the seam.
        let reference = steps
            .iter()
            .find(|(tw, _)| asked && *tw == e)
            .or_else(|| steps.iter().find(|(_, d)| d.is_none()))
            .or_else(|| steps.first())
            .map(|&(_, d)| d);
        let Some(reference) = reference else {
            return Err(Skip::Silent);
        };
        let exact = reference.is_some();
        let removed: Vec<EdgeId> = steps
            .iter()
            .filter(|(_, d)| match (*d, reference) {
                (None, None) => true,
                (Some(d), Some(r)) => close(&fa.surface, d - r),
                _ => false,
            })
            .map(|&(tw, _)| tw)
            .collect();
        let mut twin: BTreeMap<At, At> = BTreeMap::new();
        for tw in &removed {
            let Some([Some(x), Some(y)]) = at.get(tw) else {
                return Err(Skip::Silent);
            };
            twin.insert(*x, *y);
            twin.insert(*y, *x);
        }
        // Walk the loops across the twins.
        let mut lens: BTreeMap<(FaceId, usize), usize> = BTreeMap::new();
        for (id, r) in [(a, fa), (b, fb)] {
            for (l, lp) in r.loops.iter().enumerate() {
                lens.insert((id, l), lp.uses.len());
            }
        }
        let next = |(f, l, p): At| -> At {
            let n = lens.get(&(f, l)).copied().unwrap_or(1).max(1);
            (f, l, (p + 1) % n)
        };
        let total: usize = lens.values().sum();
        let mut visited: BTreeSet<At> = BTreeSet::new();
        let mut cycles: Vec<Vec<At>> = Vec::new();
        for (&(f, l), &n) in &lens {
            for p in 0..n {
                let start = (f, l, p);
                if twin.contains_key(&start) || visited.contains(&start) {
                    continue;
                }
                let mut cycle = Vec::new();
                let mut cur = start;
                loop {
                    if !visited.insert(cur) {
                        return Err(Skip::Left(Why::Loops));
                    }
                    cycle.push(cur);
                    let mut nx = next(cur);
                    let mut steps = 0;
                    while let Some(&partner) = twin.get(&nx) {
                        nx = next(partner);
                        steps += 1;
                        if steps > total {
                            return Err(Skip::Left(Why::Loops));
                        }
                    }
                    if nx == start {
                        break;
                    }
                    cur = nx;
                }
                cycles.push(cycle);
            }
        }
        if cycles.is_empty() {
            return Err(Skip::Left(Why::Loops));
        }
        let walked = |c: &Vec<At>| {
            let uses: Vec<EdgeUse> = c.iter().filter_map(|&x| use_at(x)).cloned().collect();
            pole_once(t, &uses)
        };
        let loops = if exact {
            let mut written: Vec<ExactLoop> = Vec::with_capacity(cycles.len());
            for c in &cycles {
                let mut seq: Vec<(EdgeId, Sense)> = c
                    .iter()
                    .filter_map(|&x| use_at(x))
                    .map(|u| (u.edge, u.sense))
                    .collect();
                poles_once(t, &mut seq);
                let one = self
                    .exact_loop(&fa.surface, &seq, &doc)
                    .map_err(|e| Skip::Left(Why::Pcurves(e)))?;
                written.push(one);
            }
            let written = outer_first(&fa.surface, written, ExactLoop::record)
                .ok_or(Skip::Left(Why::Loops))?;
            placed(&fa.surface, written).map_err(|e| Skip::Left(Why::Pcurves(e)))?
        } else {
            let loops: Vec<LoopRecord> = cycles
                .iter()
                .map(|c| walked(c).map(LoopRecord::new))
                .collect::<Option<_>>()
                .ok_or(Skip::Left(Why::Loops))?;
            outer_first(&fa.surface, loops, |l| l).ok_or(Skip::Left(Why::Loops))?
        };
        // The fins the absorbed face leaves on its edges, with the survivor in its place.
        let gone: BTreeSet<EdgeId> = removed.iter().copied().collect();
        let mut fixes: Vec<(EdgeId, Vec<Fin>)> = Vec::new();
        let mut done: BTreeSet<EdgeId> = BTreeSet::new();
        for u in fb.loops.iter().flat_map(|l| &l.uses) {
            if gone.contains(&u.edge) || !done.insert(u.edge) {
                continue;
            }
            let Some(adj) = t.adjacency.get(u.edge) else {
                continue;
            };
            let fins = adj.fins.iter().map(|f| {
                if f.face == b {
                    Fin::new(a, f.sense)
                } else {
                    *f
                }
            });
            fixes.push((u.edge, fins_once(t, u.edge, fins)));
        }
        Ok(FacePlan {
            survivor: a,
            absorbed: b,
            twins: removed,
            loops,
            fixes,
        })
    }

    pub(super) fn apply_faces(&mut self, plan: FacePlan, stars: &mut Stars) -> FaceMerge {
        let FacePlan {
            survivor,
            absorbed,
            twins,
            loops,
            fixes,
        } = plan;
        // The plan read both faces live, so neither write can miss.
        self.merge_face(absorbed, survivor);
        self.edit_face(survivor, |r| r.loops = loops);
        for (edge, fins) in fixes {
            if let Some(adj) = self.adjacency_mut(edge) {
                adj.fins = fins;
            }
        }
        let mut ends: BTreeSet<VertexId> = BTreeSet::new();
        for &tw in &twins {
            if let Some((geom, _)) = self.remove_edge(tw) {
                stars.drop_edge(tw, geom.ends);
                ends.extend(geom.ends);
            }
        }
        for v in ends {
            if stars.star(v).is_empty() {
                self.remove_vertex(v);
            }
        }
        FaceMerge {
            absorbed,
            survivor,
            removed: twins,
        }
    }

    // Edges.

    /// What joining the two edges at `v` needs of the edges alone: the pair on one curve,
    /// running on, with the same faces on its sides.
    /// The two edges that end at `v`, `first` running into it and `second` out of it, each
    /// with its other end elsewhere, both bound by the same faces the same way (`faces`, of
    /// `first`'s fins). Wire edges are the shell's: left alone.
    fn pair_at(&self, v: VertexId, stars: &Stars) -> Result<Pair<'_>, Skip> {
        let t = &self.t;
        let &[e0, e1] = stars.star(v) else {
            return Err(Skip::Silent);
        };
        if e0 == e1 {
            return Err(Skip::Silent);
        }
        let (Some(g0), Some(g1)) = (t.edges.get(e0), t.edges.get(e1)) else {
            return Err(Skip::Silent);
        };
        // `first` runs into `v`, `second` out of it.
        let (first, second, g_first, g_second) = if g0.ends[1] == v && g1.ends[0] == v {
            (e0, e1, g0, g1)
        } else if g1.ends[1] == v && g0.ends[0] == v {
            (e1, e0, g1, g0)
        } else {
            return Err(Skip::Silent);
        };
        if g_first.ends[0] == v || g_second.ends[1] == v {
            return Err(Skip::Silent);
        }
        let (Some(a0), Some(a1)) = (t.adjacency.get(first), t.adjacency.get(second)) else {
            return Err(Skip::Silent);
        };
        if a0.fins.is_empty() || a1.fins.is_empty() {
            return Err(Skip::Silent);
        }
        let key = |f: &Fin| (f.face, f.sense == Sense::Forward);
        let mut fa: Vec<_> = a0.fins.iter().map(key).collect();
        let mut fb: Vec<_> = a1.fins.iter().map(key).collect();
        fa.sort_unstable();
        fb.sort_unstable();
        Ok(Pair {
            first: (first, g_first),
            second: (second, g_second),
            same_fins: fa == fb,
            faces: a0.fins.iter().map(|f| f.face).collect(),
        })
    }

    pub(super) fn link(
        &self,
        v: VertexId,
        protected: &BTreeSet<EdgeId>,
        stars: &Stars,
    ) -> Result<Link<'_>, Skip> {
        let Pair {
            first: (first, g_first),
            second: (second, g_second),
            same_fins,
            faces,
        } = self.pair_at(v, stars)?;
        let (
            EdgeShape::Curve {
                curve: c0,
                interval: i0,
            },
            EdgeShape::Curve {
                curve: c1,
                interval: i1,
            },
        ) = (&g_first.shape, &g_second.shape)
        else {
            return Err(Skip::Silent);
        };
        if c0 != c1 {
            return Err(Skip::Silent);
        }
        if protected.contains(&first) != protected.contains(&second) {
            return Err(Skip::Left(Why::Protected));
        }
        if !same_fins {
            return Err(Skip::Left(Why::Fins));
        }
        let (interval, by) = link(c0, *i0, *i1).ok_or(Skip::Left(Why::Interval))?;
        Ok(Link {
            first,
            second,
            curve: c0,
            interval,
            by,
            ends: [g_first.ends[0], g_second.ends[1]],
            faces,
        })
    }

    /// The join of two edges on different curves at `v` ([`Draft::join_curves_at`]), within
    /// the largest of the edges' and the vertex's accuracies (the body's resolution where
    /// none is recorded): one curve value runs on, other pairs go by the longer edge's kind
    /// (`curve_join::join`). The joined edge's accuracy is the larger of the two grown by
    /// the route's bound on how far the kept curve lies from the replaced ones. A pair with
    /// no recorded accuracy takes the joint knot's certified removal bound as its record
    /// when that is all that moved (PF2139); one whose join moves it otherwise is left.
    /// A piece that states none stands off its faces too, by its uses' records or measured, and
    /// the joined edge's first record counts that ([`Draft::first_record`], row PF8014).
    ///
    /// perf: PF8014: that measure is the gap searches of [`Draft::unstated_off`], for pairs that
    /// state nothing and are moved. On a blend's long traced rail one takes 0.05 to 0.14 s, up to
    /// 0.7 of a small fillet; under [`Proofs::Sample`] the samples of [`off_face`] take 0.1 ms.
    pub(super) fn splice(
        &self,
        v: VertexId,
        stars: &Stars,
        doc: Document,
        proofs: Proofs,
        budget: &mut Budget,
    ) -> Result<JoinPlan, Refusal> {
        let Pair {
            first: (first, g_first),
            second: (second, g_second),
            same_fins,
            faces,
        } = self.pair_at(v, stars)?;
        if !same_fins {
            return Err(Refusal::Left(Why::Fins));
        }
        let (
            EdgeShape::Curve {
                curve: whole0,
                interval: i0,
            },
            EdgeShape::Curve {
                curve: whole1,
                interval: i1,
            },
        ) = (&g_first.shape, &g_second.shape)
        else {
            return Err(Refusal::NotACandidate);
        };
        let recorded = [
            g_first.accuracy.as_ref(),
            g_second.accuracy.as_ref(),
            self.t.vertices.get(v).and_then(|r| r.accuracy.as_ref()),
        ];
        let gap = recorded
            .iter()
            .flatten()
            .map(|r| r.acc.length().mm())
            .fold(doc.resolution().zone().mm(), f64::max);
        let kept = larger(g_first.accuracy.as_ref(), g_second.accuracy.as_ref());
        // one curve value running on: the pin's coincidence branch, the interval extended
        let joined = if let Some(interval) = (whole0 == whole1)
            .then(|| run_on(whole0, *i0, *i1))
            .flatten()
        {
            let moved = curve_join::run_on_gap(whole0, *i0, *i1);
            if moved > gap || moved.is_nan() {
                return Err(Refusal::Left(Why::Interval));
            }
            curve_join::Joined {
                curve: whole0.clone(),
                interval,
                grown: moved,
                removed: moved,
                method: Method::Interval,
            }
        } else {
            let [one, other] = [(whole0, i0), (whole1, i1)].map(|(curve, i)| curve_join::Piece {
                curve,
                interval: *i,
            });
            let units = curve_join::knot_units(one, other);
            budget.charge(units).map_err(Refusal::Exhausted)?;
            let closes = g_first.ends[0] == g_second.ends[1];
            curve_join::join(one, other, gap, kept.is_some(), closes).map_err(Refusal::Left)?
        };
        // an exact pair may be moved by a certified joint's share of the gap, no more
        if kept.is_none() && joined.grown > curve_join::JOINT * gap {
            return Err(Refusal::Left(Why::Interval));
        }
        // of each face alone, as in a run-on: no search reads where two of them meet
        let certified =
            (joined.grown == joined.removed).then_some((Claim::CurveOnSurfaces, joined.method));
        let zone = doc.resolution().zone().mm();
        let pair = [(first, g_first), (second, g_second)];
        // what the uses said the pieces stood off counts by whichever route the join moved them: a
        // joint knot's removal stated the move alone, `4.2e-13` certified on a cone rib's round for
        // a curve `2.4e-7` off its face (PF7592)
        let off = if joined.grown > 0.0 {
            self.stood_off(&[first, second], &faces)
        } else {
            (0.0, None)
        };
        let accuracy = match kept {
            // a mark alone states no figure, and nothing here gives it one unless the join moves it
            Some(k) if joined.grown > 0.0 || k.stated().is_some() => self
                .over_unstated(k, &pair, &faces, zone, proofs)
                .and_then(|k| moved(Some(k), joined.grown, certified, off)),
            None if joined.grown > 0.0 => self
                .first_record(&pair, joined.grown, certified, off, &faces, (zone, proofs))
                .map(Some),
            k => Some(k),
        }
        .ok_or(Refusal::Left(Why::Interval))?;
        let interval = joined.interval;
        let keep = first.min(second);
        let gone = first.max(second);
        let mut planned: Vec<(FaceId, Vec<LoopRecord>)> = Vec::new();
        for f in faces {
            if planned.iter().any(|(g, _)| *g == f) {
                continue;
            }
            let rec = self.t.faces.get(f).ok_or(Refusal::Left(Why::Uses))?;
            let mut loops = Vec::with_capacity(rec.loops.len());
            for lp in &rec.loops {
                let uses = join_uses(&lp.uses, first, second, keep, interval, true)
                    .ok_or(Refusal::Left(Why::Uses))?;
                loops.push(LoopRecord::new(uses));
            }
            planned.push((f, loops));
        }
        Ok(JoinPlan {
            keep,
            gone,
            vertex: v,
            curve: joined.curve,
            interval,
            ends: [g_first.ends[0], g_second.ends[1]],
            gone_ends: if gone == first {
                g_first.ends
            } else {
                g_second.ends
            },
            accuracy,
            faces: planned,
        })
    }

    /// How far `edges` may stand from `faces` by their uses' records: the largest bound, and the
    /// basis of those that are not certified, if any, which owes what each of them owes, whichever
    /// is the largest and whichever face comes first.
    fn stood_off(&self, edges: &[EdgeId], faces: &[FaceId]) -> (f64, Option<Basis>) {
        let records = faces
            .iter()
            .filter_map(|&f| self.t.faces.get(f))
            .flat_map(|r| &r.loops)
            .flat_map(|l| &l.uses)
            .filter(|u| edges.contains(&u.edge))
            .filter_map(|u| u.bound.as_ref());
        records.fold((0.0, None), |(off, unproved), r| {
            let own = (!matches!(r.basis, Basis::Certified(_))).then_some(r.basis);
            (r.acc.length().mm().max(off), both(unproved, own))
        })
    }

    /// `stated`, the larger of the records of `pieces`, two edges that run on into one, made true
    /// of both (row PF8402): raised to how far a piece that states no accuracy lies from the
    /// surfaces of `faces`, the faces they bound, as a healed pair's is, and then grown by `by`,
    /// how far the joined curve may lie from the piece it was not taken from. A certificate is of
    /// its own piece, so none is kept as proved where either was needed. `None` for a distance
    /// that is no accuracy, or a piece the draft does not hold.
    ///
    /// perf: PF8402: the gap searches of a healed pair's, only where one piece states less than
    /// the resolution and the other nothing.
    #[must_use]
    pub fn joined_record(
        &self,
        stated: Arc<Recorded>,
        pieces: [EdgeId; 2],
        faces: &[FaceId],
        by: Length,
        (zone, proofs): (Length, Proofs),
    ) -> Option<Arc<Recorded>> {
        let [a, b] = pieces;
        let (ga, gb) = (self.t.edges.get(a)?, self.t.edges.get(b)?);
        let covers = Recorded::larger_covers(ga.accuracy.as_deref(), gb.accuracy.as_deref(), zone);
        let record = if covers {
            stated
        } else {
            let of = [(a, ga), (b, gb)];
            self.over_unstated(Arc::new(unproved(&stated)), &of, faces, zone.mm(), proofs)?
        };
        moved(Some(record), by.mm(), None, (0.0, None)).flatten()
    }

    /// The record of an edge joined from two pieces that state no length, `kept` being what they owe
    /// if anything, where the joined `curve` over `interval` may lie `by` from the piece it was not
    /// taken from (row PF8466). Each piece lies within the resolution, its own curve's distance
    /// from `faces` and no other's: the joined curve is read against them. Within the resolution it
    /// states none still. Farther, it states that distance, or the resolution and `by` together
    /// where no search bounds it closer, and is no certificate. `None` for a distance that is no
    /// accuracy, or a face the draft does not hold.
    ///
    /// perf: PF8466: one gap search a face, for two pieces on lines or circles that differ, be it by
    /// a rounding alone.
    #[allow(clippy::option_option)] // no answer, and an edge with no record
    #[must_use]
    pub fn joined_unstated(
        &self,
        kept: Option<Arc<Recorded>>,
        (curve, interval): (&Curve, &Extent1d),
        faces: &[FaceId],
        by: Length,
        zone: Length,
    ) -> Option<Option<Arc<Recorded>>> {
        /// The points a search evaluates at most: a line's or a circle's is bounded in closed form.
        const POINTS: u64 = 4096;
        // rounded up
        let most = (zone + by).mm() * (1.0 + f64::EPSILON);
        let mut far = 0.0_f64;
        for f in faces {
            let surface = &self.t.faces.get(*f)?.surface;
            let aim = Aim::Width(zone.mm() / 1024.0);
            let mut budget = Budget::new(POINTS);
            let gap = curve_surface_gap(curve, interval, surface, aim, &mut budget, &Stop::new());
            far = far.max(reached(gap).map_or(most, |g| g.upper().min(most)));
        }
        if far <= zone.mm() {
            return Some(kept);
        }
        let acc = Accuracy::new(Length::from_mm(far))?;
        let own = Basis::Unproven(Cert {
            claim: Claim::CurveOnSurfaces,
            bound: acc.length(),
            method: Method::Interval,
            reads: Reads::NONE,
        });
        let basis = kept.map_or(own, |k| own.join(k.basis));
        Some(Some(Arc::new(Recorded { acc, basis })))
    }

    /// `kept`, the record of an edge joined from `pieces`, raised to how far each of them that
    /// states no accuracy ([`Recorded::stated`]: no record, or a mark alone) lies from `faces`'
    /// surfaces (row PF7512): stating none says within the resolution, not exact, so the other's
    /// figure does not hold on its piece. A boolean's traced joint `2.3e-6` off its cylinder,
    /// joined to a marched continuation read to `6.4e-9`, recorded the `6.4e-9` over the whole
    /// edge. Each figure is [`off_face`]'s: the zone where no search bounds the piece closer (an
    /// allowance the edge had before the join), more only where more is proved. The basis is
    /// kept. `None` for a distance that is no accuracy.
    ///
    /// perf: PF7512: one or two gap searches a face of each such edge, only where the record
    /// kept states less than the zone. Each search has a budget of its own ([`gap_budget`]), not the
    /// operation's, so many joins in one operation are bounded one by one, not together.
    fn over_unstated(
        &self,
        kept: Arc<Recorded>,
        pieces: &[(EdgeId, &EdgeGeom)],
        faces: &[FaceId],
        zone: f64,
        proofs: Proofs,
    ) -> Option<Arc<Recorded>> {
        let had = kept.acc.length().mm();
        let (most, seen) = self.unstated_off(had, pieces, faces, zone, proofs);
        let mut record = if most <= had {
            kept
        } else {
            Arc::new(restated(&kept, Accuracy::new(Length::from_mm(most))?))
        };
        if let Some(seen) = seen {
            let r = Arc::make_mut(&mut record);
            r.basis = r.basis.join(seen);
        }
        Some(record)
    }

    /// `had`, or how far a piece of `pieces` that states no accuracy lies from `faces`' surfaces
    /// where that is more ([`Draft::over_unstated`]), and what it owes where a distance was read
    /// at samples under `proofs` ([`off_face`]), be it the largest or not.
    fn unstated_off(
        &self,
        had: f64,
        pieces: &[(EdgeId, &EdgeGeom)],
        faces: &[FaceId],
        zone: f64,
        proofs: Proofs,
    ) -> (f64, Option<Basis>) {
        let mut most = had;
        let mut owed: Option<Basis> = None;
        if had >= zone {
            return (most, owed);
        }
        for &(id, g) in pieces {
            let EdgeShape::Curve { curve, interval } = &g.shape else {
                continue;
            };
            if g.accuracy.as_deref().and_then(Recorded::stated).is_some() {
                continue;
            }
            for f in faces {
                let Some(rec) = self.t.faces.get(*f) else {
                    continue;
                };
                let (off, seen) = off_face(proofs, rec, id, (curve, interval), most, zone);
                most = most.max(off);
                owed = both(owed, seen);
            }
        }
        (most, owed)
    }

    /// The record of the edge that `pieces`, on one curve and running on, join into, which may
    /// stand up to `by` from them ([`link`]): the larger of theirs, raised to how far a piece
    /// that states none lies from `faces` ([`Draft::over_unstated`], row PF7873), and grown by
    /// `by` ([`moved`]). A record is of its own piece: at no gap at all it still says nothing of
    /// the next one. Pieces that all state none join into an edge that states none, unless `by`
    /// gives it a figure: that one counts the distance too. It is proved of each face alone
    /// ([`Claim::CurveOnSurfaces`]): from where two faces meet at an angle the edge may stand
    /// farther. It is no certificate where no search bounds the distance within the resolution. [`Why::Interval`] for a distance that is no accuracy.
    ///
    /// perf: PF7873: the gap searches of [`Draft::over_unstated`], each piece's once a join.
    fn run_on_record(
        &self,
        pieces: &[(EdgeId, &EdgeGeom)],
        by: f64,
        faces: &[FaceId],
        zone: f64,
    ) -> Result<Option<Arc<Recorded>>, Why> {
        let mut records = pieces.iter().map(|(_, g)| g.accuracy.clone());
        let first = records.next().flatten();
        let kept = records.fold(first, |k, r| larger(k.as_ref(), r.as_ref()));
        if by == 0.0 && kept.as_deref().and_then(Recorded::stated).is_none() {
            return Ok(kept);
        }
        let (off, owed) = if by > 0.0 {
            let ids: Vec<EdgeId> = pieces.iter().map(|&(e, _)| e).collect();
            self.stood_off(&ids, faces)
        } else {
            (0.0, None)
        };
        if let Some(k) = kept {
            let k = self
                .over_unstated(k, pieces, faces, zone, Proofs::Prove)
                .ok_or(Why::Interval)?;
            return moved(Some(k), by, None, (off, owed)).ok_or(Why::Interval);
        }
        let proved = (Claim::CurveOnSurfaces, Method::Interval);
        self.first_record(
            pieces,
            by,
            Some(proved),
            (off, owed),
            faces,
            (zone, Proofs::Prove),
        )
        .map(Some)
        .ok_or(Why::Interval)
    }

    /// The record of an edge joined from `pieces` that all state none, the join moving it by
    /// `by > 0` ([`moved`]): that, and how far they stand from `faces`, by their uses' records
    /// (`off`) or measured, whichever is more ([`Draft::unstated_off`]). No record, on an edge or
    /// on a use, says within the resolution, not nothing (rows PF7873, PF8014). The distances are
    /// from the faces one by one, which says nothing of where two of them meet, so `certified`
    /// claims no more than [`Claim::CurveOnSurfaces`] (row PF8176). No certificate where no
    /// search bounds the distance within `zone`. `None` for a move that no method `certified`, or
    /// a distance that is no accuracy.
    fn first_record(
        &self,
        pieces: &[(EdgeId, &EdgeGeom)],
        by: f64,
        certified: Option<(Claim, Method)>,
        (off, owed): (f64, Option<Basis>),
        faces: &[FaceId],
        (zone, proofs): (f64, Proofs),
    ) -> Option<Arc<Recorded>> {
        certified?;
        let (most, seen) = self.unstated_off(off, pieces, faces, zone, proofs);
        let owed = both(owed, seen);
        let record = moved(None, by, certified, (most, owed))??;
        // the zone is an allowance, which no search proved
        Some(if most >= zone {
            Arc::new(unproved(&record))
        } else {
            record
        })
    }

    pub(super) fn plan_join(
        &self,
        v: VertexId,
        protected: &BTreeSet<EdgeId>,
        stars: &Stars,
        rewrite: bool,
        doc: Document,
    ) -> Result<JoinPlan, Skip> {
        let t = &self.t;
        let link = self.link(v, protected, stars)?;
        let (first, second) = (link.first, link.second);
        let keep = first.min(second);
        let gone = first.max(second);
        let mut faces: Vec<(FaceId, Vec<LoopRecord>)> = Vec::new();
        let mut done: BTreeSet<FaceId> = BTreeSet::new();
        for &f in &link.faces {
            if !done.insert(f) {
                continue;
            }
            let rec = t.faces.get(f).ok_or(Skip::Left(Why::Uses))?;
            let mut loops = Vec::with_capacity(rec.loops.len());
            for lp in &rec.loops {
                let uses = join_uses(&lp.uses, first, second, keep, link.interval, rewrite)
                    .ok_or(Skip::Left(Why::Uses))?;
                loops.push(LoopRecord::new(uses));
            }
            faces.push((f, loops));
        }
        let gone_ends = t.edges.get(gone).map_or([v, v], |g| g.ends);
        let pieces: Vec<_> = [first, second]
            .into_iter()
            .filter_map(|e| Some((e, t.edges.get(e)?)))
            .collect();
        let zone = doc.resolution().zone().mm();
        let accuracy = self
            .run_on_record(&pieces, link.by, &link.faces, zone)
            .map_err(Skip::Left)?;
        Ok(JoinPlan {
            keep,
            gone,
            vertex: v,
            curve: link.curve.clone(),
            interval: link.interval,
            ends: link.ends,
            gone_ends,
            accuracy,
            faces,
        })
    }

    /// The maximal chain of joinable pairs through `v`, `None` when `v` is not between
    /// joinable edges, the chain is a closed ring or it is one join (the single join does
    /// that). It ends at a vertex that is not among `only`.
    fn chain_at(
        &self,
        v: VertexId,
        protected: &BTreeSet<EdgeId>,
        only: Option<&BTreeSet<VertexId>>,
        stars: &Stars,
    ) -> Option<Chain> {
        let Ok(walk) = self.walk_at(v, protected, only, stars, &mut |_| Ok::<_, Infallible>(()));
        match walk {
            Walk::Chain(chain) => Some(chain),
            Walk::Ring(_) | Walk::One => None,
        }
    }

    /// The joinable pairs met along the edges through `v`, either way ([`Self::chain_at`]), each
    /// paid as it is met.
    pub(super) fn walk_at<E>(
        &self,
        v: VertexId,
        protected: &BTreeSet<EdgeId>,
        only: Option<&BTreeSet<VertexId>>,
        stars: &Stars,
        pay: &mut impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Walk, E> {
        let open = |v: &VertexId| only.is_none_or(|o| o.contains(v));
        let Ok(start) = self.link(v, protected, stars) else {
            return Ok(Walk::One);
        };
        let mut edges: VecDeque<EdgeId> = VecDeque::from([start.first, start.second]);
        let mut verts: VecDeque<VertexId> = VecDeque::from([v]);
        let mut seen: BTreeSet<VertexId> = BTreeSet::from([v]);
        let mut at = start.ends[1];
        let mut last = start.second;
        while open(&at) {
            pay(1)?;
            let Ok(l) = self.link(at, protected, stars) else {
                break;
            };
            if l.first != last {
                break;
            }
            if !seen.insert(at) {
                return Ok(Walk::Ring(verts.into()));
            }
            verts.push_back(at);
            edges.push_back(l.second);
            at = l.ends[1];
            last = l.second;
        }
        let mut at = start.ends[0];
        let mut head = start.first;
        while open(&at) {
            pay(1)?;
            let Ok(l) = self.link(at, protected, stars) else {
                break;
            };
            if l.second != head {
                break;
            }
            if !seen.insert(at) {
                return Ok(Walk::Ring(verts.into()));
            }
            verts.push_front(at);
            edges.push_front(l.first);
            at = l.ends[0];
            head = l.first;
        }
        if verts.len() < 2 {
            return Ok(Walk::One);
        }
        Ok(Walk::Chain(Chain {
            edges: edges.into(),
            verts: verts.into(),
        }))
    }

    /// Plans the join of a whole chain at once: every loop of every face on it is rebuilt
    /// once. `None` when anything is left for a [`Why`]; the pairs are then joined one by
    /// one, which reports it. `rewrite` as in [`Self::plan_join`].
    pub(super) fn plan_chain(
        &self,
        chain: &Chain,
        rewrite: bool,
        doc: Document,
    ) -> Option<ChainPlan> {
        let t = &self.t;
        let first_g = t.edges.get(*chain.edges.first()?)?;
        let EdgeShape::Curve {
            curve,
            interval: first_interval,
        } = &first_g.shape
        else {
            return None;
        };
        // The interval after each edge, and how far the whole may stand from the pieces.
        let mut prefix: Vec<Extent1d> = vec![*first_interval];
        let mut by = 0.0;
        let mut end = first_g.ends[1];
        let mut pieces = vec![(*chain.edges.first()?, first_g)];
        let a = t.adjacency.get(*chain.edges.first()?)?;
        let on: Vec<FaceId> = a.fins.iter().map(|f| f.face).collect();
        for &e in chain.edges.iter().skip(1) {
            let g = t.edges.get(e)?;
            let EdgeShape::Curve { interval, .. } = &g.shape else {
                return None;
            };
            let (run, more) = link(curve, *prefix.last()?, *interval)?;
            if more > 0.0 {
                // rounded up
                by = if by > 0.0 {
                    (by + more) * (1.0 + f64::EPSILON)
                } else {
                    more
                };
            }
            prefix.push(run);
            pieces.push((e, g));
            end = g.ends[1];
        }
        let interval = *prefix.last()?;
        let keep = *chain.edges.iter().min()?;
        let pos: BTreeMap<EdgeId, usize> = chain
            .edges
            .iter()
            .enumerate()
            .map(|(i, &e)| (e, i))
            .collect();
        let mut faces: Vec<(FaceId, Vec<LoopRecord>)> = Vec::new();
        let mut done: BTreeSet<FaceId> = BTreeSet::new();
        for &f in &on {
            if !done.insert(f) {
                continue;
            }
            let rec = t.faces.get(f)?;
            let mut loops = Vec::with_capacity(rec.loops.len());
            for lp in &rec.loops {
                let uses = join_chain_uses(&lp.uses, &pos, chain, &prefix, keep, rewrite)?;
                loops.push(LoopRecord::new(uses));
            }
            faces.push((f, loops));
        }
        let gone: Vec<(EdgeId, [VertexId; 2])> = chain
            .edges
            .iter()
            .filter(|&&e| e != keep)
            .map(|&e| t.edges.get(e).map(|g| (e, g.ends)))
            .collect::<Option<_>>()?;
        let accuracy = self
            .run_on_record(&pieces, by, &on, doc.resolution().zone().mm())
            .ok()?;
        Some(ChainPlan {
            keep,
            gone,
            verts: chain.verts.clone(),
            curve: curve.clone(),
            interval,
            ends: [first_g.ends[0], end],
            accuracy,
            faces,
        })
    }

    pub(super) fn apply_chain(
        &mut self,
        plan: ChainPlan,
        chain: &Chain,
        stars: &mut Stars,
    ) -> Vec<EdgeJoin> {
        let ChainPlan {
            keep,
            gone,
            verts,
            curve,
            interval,
            ends,
            accuracy,
            faces,
        } = plan;
        for &(g, _) in &gone {
            self.merge_edge(g, keep);
        }
        if let Some(g) = self.edge_mut(keep) {
            g.shape = EdgeShape::Curve { curve, interval };
            g.ends = ends;
            g.accuracy = accuracy;
        }
        for (f, loops) in faces {
            self.edit_face(f, |r| r.loops = loops);
        }
        for &v in &verts {
            self.remove_vertex(v);
        }
        for &(g, g_ends) in &gone {
            stars.rename(g, keep, g_ends);
            stars.rename(g, keep, ends);
        }
        for &v in &verts {
            if let Some(star) = stars.at.get_mut(v.index()) {
                star.clear();
            }
        }
        // Pair `j` of the chain is at `verts[j]`: the edge on the far side of it from the
        // survivor is the one that went.
        let at = chain.edges.iter().position(|&e| e == keep).unwrap_or(0);
        verts
            .iter()
            .enumerate()
            .filter_map(|(j, &vertex)| {
                let absorbed = *chain.edges.get(if j < at { j } else { j + 1 })?;
                Some(EdgeJoin {
                    absorbed,
                    survivor: keep,
                    vertex,
                })
            })
            .collect()
    }

    pub(super) fn apply_join(&mut self, plan: JoinPlan, stars: &mut Stars) -> EdgeJoin {
        let JoinPlan {
            keep,
            gone,
            vertex,
            curve,
            interval,
            ends,
            gone_ends,
            accuracy,
            faces,
        } = plan;
        // The plan read both edges live, so none of these writes can miss.
        self.merge_edge(gone, keep);
        if let Some(g) = self.edge_mut(keep) {
            g.shape = EdgeShape::Curve { curve, interval };
            g.ends = ends;
            g.accuracy = accuracy;
        }
        for (f, loops) in faces {
            self.edit_face(f, |r| r.loops = loops);
        }
        self.remove_vertex(vertex);
        stars.rename(gone, keep, gone_ends);
        stars.rename(gone, keep, ends);
        if let Some(star) = stars.star_mut(vertex) {
            star.clear();
        }
        EdgeJoin {
            absorbed: gone,
            survivor: keep,
            vertex,
        }
    }
}

/// A loop's uses with each pass of `first` then `second` (forward) or `second` then `first`
/// (reversed) made one use of `keep` over `interval`. `None` when a use of either is not in
/// such a pair, or a pair's pcurves are not equal and running on (unless `rewrite`: the
/// caller writes the pcurves again, and the pair's first stands in till then).
fn join_uses(
    uses: &[EdgeUse],
    first: EdgeId,
    second: EdgeId,
    keep: EdgeId,
    interval: Extent1d,
    rewrite: bool,
) -> Option<Vec<EdgeUse>> {
    let n = uses.len();
    let mut consumed = vec![false; n];
    let mut replace: Vec<Option<EdgeUse>> = vec![None; n];
    for (i, u) in uses.iter().enumerate() {
        let j = (i + 1) % n;
        let (a, b) = match u.sense {
            Sense::Forward if u.edge == first => (u, uses.get(j)?),
            Sense::Reversed if u.edge == second => (uses.get(j)?, u),
            _ => continue,
        };
        if j == i
            || a.edge != first
            || b.edge != second
            || a.sense != b.sense
            || consumed.get(j) == Some(&true)
        {
            return None;
        }
        // A caller that writes the faces' pcurves again takes the first's for now.
        let geom = match joined_geom(&a.geom, &b.geom, interval) {
            Some(g) => g,
            None if rewrite => a.geom.clone(),
            None => return None,
        };
        let mut merged = EdgeUse::new(keep, u.sense, geom);
        merged.bound = larger(a.bound.as_ref(), b.bound.as_ref());
        *replace.get_mut(i)? = Some(merged);
        *consumed.get_mut(j)? = true;
    }
    let mut out = Vec::with_capacity(n);
    for (i, u) in uses.iter().enumerate() {
        if consumed.get(i) == Some(&true) {
            continue;
        }
        match replace.get_mut(i).and_then(Option::take) {
            Some(m) => out.push(m),
            None if u.edge == first || u.edge == second => return None,
            None => out.push(u.clone()),
        }
    }
    Some(out)
}

/// A loop's uses with each run of the whole chain (forward, in order, or reversed, in the
/// other) made one use of `keep` over the chain's joined interval. `None` when a use of a
/// chain edge is in no whole run, or a pair's pcurves are not equal and running on (unless
/// `rewrite`, as in [`join_uses`]).
fn join_chain_uses(
    uses: &[EdgeUse],
    pos: &BTreeMap<EdgeId, usize>,
    chain: &Chain,
    prefix: &[Extent1d],
    keep: EdgeId,
    rewrite: bool,
) -> Option<Vec<EdgeUse>> {
    let n = uses.len();
    let k = chain.edges.len();
    let at = |i: usize| -> Option<(usize, &EdgeUse)> {
        let u = uses.get(i % n)?;
        Some((*pos.get(&u.edge)?, u))
    };
    // The use after `(j, u)` in the run, if the next one continues it.
    let continues = |i: usize| -> Option<bool> {
        let (j, u) = at(i)?;
        let (p, w) = at(i + n - 1)?;
        Some(
            u.sense == w.sense
                && match u.sense {
                    Sense::Forward => j == p + 1,
                    Sense::Reversed => j + 1 == p,
                },
        )
    };
    let mut consumed = vec![false; n];
    let mut replace: Vec<Option<EdgeUse>> = vec![None; n];
    let mut members = 0;
    for i in 0..n {
        if !pos.contains_key(&uses.get(i)?.edge) || continues(i) == Some(true) && n > 1 {
            continue;
        }
        // A run starts here: at the chain's first edge forward, its last reversed.
        let (j, u) = at(i)?;
        let sense = u.sense;
        if j != if sense == Sense::Forward { 0 } else { k - 1 } || k > n {
            return None;
        }
        let mut run: Vec<&EdgeUse> = Vec::with_capacity(k);
        for m in 0..k {
            let (jm, um) = at(i + m)?;
            let want = if sense == Sense::Forward {
                m
            } else {
                k - 1 - m
            };
            if jm != want || um.sense != sense {
                return None;
            }
            run.push(um);
            if m > 0 {
                *consumed.get_mut((i + m) % n)? = true;
            }
        }
        members += k;
        if sense == Sense::Reversed {
            run.reverse();
        }
        let mut geom = run.first()?.geom.clone();
        let mut bound = run.first()?.bound.clone();
        for (m, w) in run.iter().enumerate().skip(1) {
            match joined_geom(&geom, &w.geom, *prefix.get(m)?) {
                Some(g) => geom = g,
                None if rewrite => {}
                None => return None,
            }
            bound = larger(bound.as_ref(), w.bound.as_ref());
        }
        let mut merged = EdgeUse::new(keep, sense, geom);
        merged.bound = bound;
        *replace.get_mut(i)? = Some(merged);
    }
    let total = uses.iter().filter(|u| pos.contains_key(&u.edge)).count();
    if members != total {
        return None;
    }
    let mut out = Vec::with_capacity(n);
    for (i, u) in uses.iter().enumerate() {
        if consumed.get(i) == Some(&true) {
            continue;
        }
        match replace.get_mut(i).and_then(Option::take) {
            Some(m) => out.push(m),
            None if pos.contains_key(&u.edge) => return None,
            None => out.push(u.clone()),
        }
    }
    Some(out)
}

/// Whether two pcurves are one curve: equal, or two lines with the same direction whose
/// origins differ by rounding only (the two fins of a seam, each written on its own), or two
/// lines in angle and height that differ so in `start` and `other` alone (two arcs of a circle
/// on a wall, written over its seam). Those stay as near all along the joined edge: at the same
/// `sense` and `rate` the angles are `start`'s difference apart at every parameter, the other
/// coordinates `other`'s.
fn same_pcurve(a: &Curve2, b: &Curve2) -> bool {
    if a == b {
        return true;
    }
    match (a, b) {
        (Curve2::Line(l), Curve2::Line(m)) => {
            let (p, q) = (l.origin(), m.origin());
            let scale = 1.0 + p.x.abs().max(p.y.abs()).max(q.x.abs()).max(q.y.abs());
            l.direction() == m.direction()
                && (p.x - q.x).abs() <= RUN_ON * scale
                && (p.y - q.y).abs() <= RUN_ON * scale
        }
        (Curve2::AngleLine(l), Curve2::AngleLine(m)) => {
            // an angle and a uv value: each at its own size
            let near = |x: f64, y: f64| (x - y).abs() <= RUN_ON * (1.0 + x.abs().max(y.abs()));
            l.arcs() == m.arcs()
                && l.axis() == m.axis()
                && l.sense() == m.sense()
                && l.rate() == m.rate()
                && l.offset() == m.offset()
                && near(l.start(), m.start())
                && near(l.other(), m.other())
        }
        _ => false,
    }
}

/// The pcurve of two uses, `a` then `b` along the edge, when they are one curve (or two lifts
/// of one, [`scx_curve::OnChart::joined`]) and `b`
/// starts where `a` ends in parameter (no period between): over the joined interval.
pub(crate) fn joined_geom(a: &UseGeom, b: &UseGeom, interval: Extent1d) -> Option<UseGeom> {
    let (
        UseGeom::Pcurve {
            curve: ca,
            interval: ia,
        },
        UseGeom::Pcurve {
            curve: cb,
            interval: ib,
        },
    ) = (a, b)
    else {
        return None;
    };
    // two lifts of one curve, each over its own piece, are one pcurve where one is lifted over
    // both pieces (rows PF7073, PF7705)
    let one = match (ca, cb) {
        (Curve2::OnChart(p), Curve2::OnChart(q)) => Curve2::from(p.joined(*ia, q, *ib)?),
        _ if same_pcurve(ca, cb) => ca.clone(),
        _ => return None,
    };
    let scale = 1.0 + ia.max().abs().max(ib.min().abs());
    let shift = ia.max() - ib.min();
    let step = shift.abs() <= RUN_ON * scale
        // A circle or ellipse in uv is itself periodic in its parameter: the second use
        // taken a whole turn on is the same uv curve.
        || (matches!(ca, Curve2::Circle(_) | Curve2::Ellipse(_))
            && (shift - (shift / core::f64::consts::TAU).round() * core::f64::consts::TAU).abs()
                <= RUN_ON * (scale + core::f64::consts::TAU));
    let runs = step
        && (ia.min() - interval.min()).abs() <= RUN_ON * scale
        && (ib.max() + shift - interval.max()).abs() <= RUN_ON * (scale + shift.abs());
    runs.then(|| UseGeom::Pcurve {
        curve: one,
        interval,
    })
}

impl crate::Located for Refusal {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Absent(c0) => c0.loci(),
            Self::Left(c0) => c0.loci(),
            Self::NotACandidate | Self::Exhausted(_) | Self::Stopped => Vec::new(),
        }
    }
}

impl crate::Located for Why {
    fn loci(&self) -> Vec<crate::Locus> {
        match self {
            Self::Pcurves(c0) => c0.loci(),
            Self::Protected
            | Self::Sides
            | Self::Orientation
            | Self::Loops
            | Self::Fins
            | Self::Interval
            | Self::Uses
            | Self::Curves => Vec::new(),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use std::sync::Arc;

    use scx_curve::arcs::Arcs;
    use scx_curve::{AngleAxis, AngleLine2, Circle, Curve, Curve2, Line2};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::{Accuracy, Length};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
    use scx_surface::{Cylinder, Surface};

    use super::{RUN_ON, joined_geom, link, run_on, step_between};
    use crate::id::{EdgeId, ShellId};
    use crate::record::{EdgeUse, FaceRecord, UseGeom};

    /// Two pieces of one spline whose joint is stored one rounding apart, the second ending at
    /// the spline's last knot (a rail along a line and an arc, row `PF6656`): the joined
    /// interval ends at that knot too, not the rounding past it, where the curve is not defined.
    #[test]
    fn pieces_of_a_spline_run_on_to_its_last_knot_whichever_way_their_joint_rounds() {
        let (from, joint, to) = (
            3.872_983_346_153_173,
            3.999_999_999_970_917_5,
            5.570_796_239_086_285_5,
        );
        let knots = KnotVector::new(1, vec![from, from, to, to]).unwrap();
        let points = vec![[from, 0.0, 0.0], [to, 0.0, 0.0]];
        let curve = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let up = f64::next_up;
        for (end, start) in [
            (joint, joint),
            (up(up(joint)), joint),
            (joint, up(up(joint))),
        ] {
            let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
            let run = run_on(&curve, over(from, end), over(start, to)).unwrap();
            assert_eq!(
                [run.min().to_bits(), run.max().to_bits()],
                [from, to].map(f64::to_bits)
            );
        }
    }

    /// Two arcs on one circle of radius 100, then of 1e6, 2^-41 of an angle short of meeting: the
    /// joined edge counts the arc between them; at 1e6 that is 4.5e-7 mm, past
    /// what a join without a gap may take. Where they meet it counts nothing.
    #[test]
    fn an_edge_joined_with_no_gap_named_counts_what_it_covers() {
        let step = 2048.0 * f64::EPSILON;
        let circle = |r: f64| {
            Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap())
        };
        let over = |a: f64, b: f64| Extent1d::new(a, b).unwrap();
        let (small, large) = (circle(100.0), circle(1e6));
        let whole = link(&large, over(0.0, 1.0), over(1.0, 2.0)).unwrap();
        assert_eq!(whole.1.to_bits(), 0.0_f64.to_bits());
        let (run, by) = link(&small, over(0.0, 1.0), over(1.0 + step, 2.0)).unwrap();
        assert_eq!(run, over(0.0, 2.0));
        assert!(by >= 100.0 * step && by < 101.0 * step, "{by}");
        assert!(link(&large, over(0.0, 1.0), over(1.0 + step, 2.0)).is_none());
    }

    /// Whether `surface`'s lines `v` at `u` and `u + apart`, two uses of one edge each traced
    /// to within `bound`, are read as in one window.
    fn in_one_window(surface: &Surface, u: f64, apart: f64, bound: f64) -> bool {
        let face = FaceRecord::new(surface.clone(), [ShellId::from_raw(0); 2], Vec::new());
        let at = |u: f64, sense| {
            let line = Line2::new(Point2::new(u, 0.0), Vec2::new(0.0, 1.0)).unwrap();
            EdgeUse {
                bound: Some(Arc::new(Recorded {
                    acc: Accuracy::new(Length::from_mm(bound)).unwrap(),
                    basis: Basis::Stated,
                })),
                ..EdgeUse::new(
                    EdgeId::from_raw(0),
                    sense,
                    UseGeom::Pcurve {
                        curve: Curve2::Line(line),
                        interval: Extent1d::new(0.0, 1.0).unwrap(),
                    },
                )
            }
        };
        let (x, y) = (at(u, Sense::Forward), at(u + apart, Sense::Reversed));
        let one = step_between(&face, &x, &y, 1e-8).is_none();
        assert_eq!(one, step_between(&face, &y, &x, 1e-8).is_none());
        one
    }

    /// The prism over the open path `path`, a knot at each corner: `u` along it, `v` up.
    fn prism(path: &[[f64; 2]]) -> Surface {
        prism_by(path, 1.0)
    }

    /// [`prism`] with its knots `step` apart.
    fn prism_by(path: &[[f64; 2]], step: f64) -> Surface {
        let n = path.len();
        let mut u: Vec<f64> = (0..n).map(|i| i as f64 * step).collect();
        u.insert(0, 0.0);
        u.push((n - 1) as f64 * step);
        let points = path
            .iter()
            .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(
                KnotVector::new(1, u).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(n, 2, points).unwrap(),
                None,
            )
            .unwrap(),
        ))
    }

    /// Two fits of one edge's image, 8.6e-7 apart in the parameters (row `PF7262`), are in one
    /// window where their bounds allow it, by the surface's speed there, and not where they
    /// do not.
    #[test]
    fn two_fits_of_one_image_are_in_one_window() {
        for size in [1.0, 40.0] {
            let net = prism(&[[0.0, 0.0], [size, 0.0], [size, size]]);
            let far = 8.6e-7 * size;
            assert!(in_one_window(&net, 0.4, 8.6e-7, 0.51 * far), "{size}");
            assert!(!in_one_window(&net, 0.4, 8.6e-7, 0.49 * far), "{size}");
        }
    }

    /// A seam crossing stays one however near the whole turn comes to the two bounds: a
    /// cylinder, and a net that closes, whose turn is a hair over the bounds and a hair
    /// under them; and a net that winds two and a half turns, a turn of which is under half
    /// its domain.
    #[test]
    fn a_seam_crossing_is_not_one_window() {
        let turn = 1e-5;
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let radius = Length::from_mm(turn / core::f64::consts::TAU);
        let pipe = Surface::Cylinder(Cylinder::new(frame, radius, Sense::Forward).unwrap());
        let s = turn / 4.0;
        let ring = [[0.0, 0.0], [s, 0.0], [s, s], [0.0, s], [0.0, 0.0]];
        for share in [0.49, 0.51] {
            let bound = share * turn;
            assert!(!in_one_window(&pipe, 0.0, core::f64::consts::TAU, bound));
            assert!(!in_one_window(&prism(&ring), 0.0, 4.0, bound));
        }
        let coil: Vec<[f64; 2]> = ring.iter().take(4).copied().cycle().take(11).collect();
        assert!(!in_one_window(&prism(&coil), 0.5, 4.0, 0.49 * turn));
    }

    /// A net that winds round a unit square with a side of 1e-6 in it, read in that side on
    /// two laps (review 1235A): the two lines are one in space, slow in the parameters, and
    /// under half the domain apart, and a whole square lies between them.
    #[test]
    fn a_turn_between_two_slow_places_is_seen() {
        let lap = [[0.0, 0.0], [1e-6, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let coil: Vec<[f64; 2]> = lap.iter().copied().cycle().take(13).collect();
        assert!(!in_one_window(&prism(&coil), 0.5, 5.0, 1e-5));
        // The side halved: another speed, the same square.
        let halved = [
            [0.0, 0.0],
            [5e-7, 0.0],
            [1e-6, 0.0],
            [1.0, 0.0],
            [1.0, 1.0],
            [0.0, 1.0],
        ];
        let coil: Vec<[f64; 2]> = halved.iter().copied().cycle().take(15).collect();
        assert!(!in_one_window(&prism(&coil), 0.5, 6.0, 1e-5));
        // The short side on the first lap only: slow at one use, not at the other.
        let plain = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        let coil: Vec<[f64; 2]> = lap
            .iter()
            .chain(plain.iter().cycle().take(8))
            .copied()
            .collect();
        assert!(!in_one_window(&prism(&coil), 0.5, 4.5 + 5e-7, 1e-5));
    }

    /// The way between two uses is counted on each piece it passes, not at one end's speed: a
    /// side 1e-6 long in a whole knot, then an ordinary one, by bounds either side of the way.
    #[test]
    fn the_way_between_two_uses_is_counted_piece_by_piece() {
        let net = prism(&[[0.0, 0.0], [1e-6, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]]);
        // Half the short side and 2e-6 of the next.
        let way = 0.5e-6 + 2e-6 * (1.0 - 1e-6);
        assert!(in_one_window(&net, 0.5, 0.5 + 2e-6, 0.501 * way));
        assert!(!in_one_window(&net, 0.5, 0.5 + 2e-6, 0.499 * way));
    }

    /// The prism round a square of side 1 far out, its last corner `gap` short of its first: the
    /// domain is `0..5`, so a net that repeats steps by the gap where its copies meet.
    fn gapped(gap: f64) -> NurbsSurface<3> {
        let y = 1e4;
        let path = [
            [0.0, y],
            [1.0, y],
            [1.0, y + 1.0],
            [-1.0, y + 1.0],
            [-1.0, y],
            [-gap, y],
        ];
        match prism(&path) {
            Surface::Nurbs(n) => NurbsSurface::clone(&n),
            _ => unreachable!(),
        }
    }

    /// The two images joined as the first's curve over both, or not at all.
    fn one_image(a: AngleLine2, b: AngleLine2) -> bool {
        let over = |from, to| Extent1d::new(from, to).unwrap();
        let image = |l, interval| UseGeom::Pcurve {
            curve: Curve2::AngleLine(l),
            interval,
        };
        let (first, then, whole) = (over(0.0, 0.75), over(0.75, 1.5), over(0.0, 1.5));
        let joined = joined_geom(&image(a, first), &image(b, then), whole);
        assert!(joined.as_ref().is_none_or(|g| *g == image(a, whole)));
        // the intervals have to run on all the same
        let apart = image(b, over(0.8, 1.5));
        assert!(joined_geom(&image(a, first), &apart, whole).is_none());
        joined.is_some()
    }

    /// Two images of one circle on a wall, written on either side of its seam, start a last digit
    /// apart: they are one. As for lines, `start` and `other` may each differ by the rounding
    /// [`RUN_ON`] allows at their size, and by no more.
    #[test]
    fn images_on_a_wall_are_one_where_they_differ_by_rounding_only() {
        let arcs = Arcs::turn(5.0 * core::f64::consts::PI);
        let line = |axis, start, sense, other, rate| {
            AngleLine2::new(arcs, axis, start, sense, other, rate).unwrap()
        };
        for axis in [AngleAxis::U, AngleAxis::V] {
            for sense in [Sense::Forward, Sense::Reversed] {
                for rate in [0.0, 2.5] {
                    let at = |start, other| line(axis, start, sense, other, rate);
                    let [a, b] = [-0.392_699_081_698_724_2, -0.392_699_081_698_724_6];
                    assert!(a != b && one_image(at(a, 20.0), at(b, 20.0)));
                    assert!(one_image(at(0.0, 0.0), at(-0.0, -0.0)));
                    for (start, other) in [(0.0, 0.0), (-0.4, 20.0), (300.0, -4000.0)] {
                        let it = at(start, other);
                        for (by, one) in [(0.9, true), (-0.9, true), (1.1, false), (-1.1, false)] {
                            let off = |x: f64| x + by * RUN_ON * (1.0 + x.abs());
                            for moved in [at(off(start), other), at(start, off(other))] {
                                assert_eq!(one_image(it, moved), one, "{it:?} {moved:?}");
                                assert_eq!(one_image(moved, it), one, "{moved:?} {it:?}");
                            }
                        }
                    }
                }
            }
        }
    }

    /// Images on other arcs, along the other axis, turning the other way, climbing at another rate
    /// or about another middle are two, by however little these differ.
    #[test]
    fn images_on_a_wall_that_differ_in_more_than_their_place_are_two() {
        let span = 5.0 * core::f64::consts::PI;
        let (u, v) = (AngleAxis::U, AngleAxis::V);
        let (on, back) = (Sense::Forward, Sense::Reversed);
        let line = |span, axis, sense, rate| {
            AngleLine2::new(Arcs::turn(span), axis, 0.3, sense, 2.0, rate).unwrap()
        };
        let it = line(span, u, on, 2.5);
        assert!(one_image(it, it));
        for other in [
            line(span.next_up(), u, on, 2.5),
            line(span, v, on, 2.5),
            line(span, u, back, 2.5),
            line(span, u, on, 2.5_f64.next_up()),
        ] {
            assert!(!one_image(it, other) && !one_image(other, it), "{other:?}");
        }
        let arc = |middle| {
            let arcs = Arcs::mobius(1.0).unwrap();
            AngleLine2::on_arc(arcs, middle, u, 0.3, on, 2.0).unwrap()
        };
        assert!(one_image(arc(0.5), arc(0.5)));
        assert!(!one_image(arc(0.5), arc(0.5_f64.next_up())));
    }

    /// The gap a period's proof allows where the copies of a net meet is part of the way across
    /// it (review 1237W), whichever way the uses are given: 8e-6 of the parameter on each side
    /// and the gap between, by bounds either side of their sum. The partials alone come to
    /// 1.6e-5. A net closed to the bit has no gap to count, and one whose period is only stated
    /// has the larger one its record allows.
    #[test]
    fn the_gap_where_a_nets_copies_meet_is_part_of_the_way() {
        let own = |n: NurbsSurface<3>| n.with_period(ParamAxis::U).unwrap();
        let stated = |n: NurbsSurface<3>| {
            assert!(n.clone().with_period(ParamAxis::U).is_err());
            n.with_stated_period(ParamAxis::U).unwrap()
        };
        let nets = [
            (0.0, own(gapped(0.0))),
            (5e-6, own(gapped(5e-6))),
            (5e-5, stated(gapped(5e-5))),
        ];
        let half = 8e-6;
        for (gap, net) in nets {
            let net = Surface::Nurbs(Arc::new(net));
            // Across the cut, at each of its copies; then to it from below and from above.
            for (u, apart) in [
                (5.0 - half, 2.0 * half),
                (-half, 2.0 * half),
                (10.0 - half, 2.0 * half),
                (5.0 - half, half),
                (5.0, half),
                (0.0, half),
            ] {
                let way = apart + gap;
                assert!(in_one_window(&net, u, apart, 0.505 * way), "{gap} {u}");
                assert!(!in_one_window(&net, u, apart, 0.495 * way), "{gap} {u}");
            }
            // Clear of the cut the gap is not on the way.
            assert!(in_one_window(&net, 5.0 - 3.0 * half, half, 0.505 * half));
        }
    }

    /// A closed net over a domain narrower than the parameters' own tolerance: its two ends are
    /// a turn apart all the same.
    #[test]
    fn a_seam_of_a_narrow_domain_is_not_one_window() {
        let ring = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, 0.0]];
        for step in [1e-8, 1.0] {
            let net = prism_by(&ring, step);
            assert!(!in_one_window(&net, 0.0, 4.0 * step, 1e-5), "{step}");
        }
    }
}
